#ifndef CCTBX_GEOMETRY_RESTRAINTS_PROXY_REGISTRY_H
#define CCTBX_GEOMETRY_RESTRAINTS_PROXY_REGISTRY_H

#include <cctbx/geometry_restraints/bond.h>
#include <cctbx/geometry_restraints/angle.h>
#include <cctbx/geometry_restraints/dihedral.h>
#include <cctbx/geometry_restraints/chirality.h>
#include <cctbx/geometry_restraints/planarity.h>
#include <cctbx/geometry_restraints/parallelity.h>
#include <cctbx/geometry_restraints/ncs_copy_lookup.h>
#include <scitbx/array_family/selections.h>
#include <boost/cstdint.hpp>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace cctbx { namespace geometry_restraints {

  //! An AssertionError with this message in Python.
  struct registry_assertion_error
  {
    explicit
    registry_assertion_error(std::string const& message_="")
    :
      message(message_)
    {}

    std::string message;
  };

  //! Proxy indices by the i_seqs of the proxies.
  /*! A key is a sequence of i_seqs. Entries keep the order in which they
      were added, and a new value for a key leaves its entry in place, as
      in a Python dict.
   */
  class proxy_table
  {
    public:
      typedef std::vector<unsigned> key_t;

      static std::size_t
      npos() { return std::numeric_limits<std::size_t>::max(); }

      std::size_t
      size() const { return values_.size(); }

      //! Index of the entry with this key; npos() if there is none.
      std::size_t
      find(key_t const& key) const
      {
        if (slots_.size() == 0) return npos();
        std::size_t mask = slots_.size() - 1;
        for(std::size_t i_slot=hash(key)&mask;;i_slot=(i_slot+1)&mask) {
          unsigned slot = slots_[i_slot];
          if (slot == 0) return npos();
          if (has_key(slot-1, key)) return slot-1;
        }
      }

      //! Adds an entry; its key must not be present.
      void
      append(key_t const& key, std::size_t value)
      {
        CCTBX_ASSERT(key.size() != 0);
        CCTBX_ASSERT(size() < std::numeric_limits<unsigned>::max());
        keys_.insert(keys_.end(), key.begin(), key.end());
        key_ends_.push_back(keys_.size());
        values_.push_back(value);
        if (2*size() > slots_.size()) {
          slots_.assign(std::max<std::size_t>(16, 2*slots_.size()), 0);
          for(std::size_t i=0;i+1<size();i++) set_slot(i);
        }
        set_slot(size()-1);
      }

      std::size_t
      value(std::size_t i_entry) const { return values_[i_entry]; }

      void
      set_value(std::size_t i_entry, std::size_t value)
      {
        values_[i_entry] = value;
      }

      const unsigned*
      key_begin(std::size_t i_entry) const
      {
        return keys_.data() + (i_entry == 0 ? 0 : key_ends_[i_entry-1]);
      }

      const unsigned*
      key_end(std::size_t i_entry) const
      {
        return keys_.data() + key_ends_[i_entry];
      }

    private:
      std::vector<unsigned> keys_; // of all entries, one after the other
      std::vector<std::size_t> key_ends_;
      std::vector<std::size_t> values_;
      std::vector<unsigned> slots_; // 1 + entry index; 0: free

      static std::size_t
      hash(key_t const& key)
      {
        boost::uint64_t h = 14695981039346656037ULL;
        for(std::size_t i=0;i<key.size();i++) {
          h ^= key[i];
          h *= 1099511628211ULL;
        }
        return static_cast<std::size_t>(h ^ (h >> 32));
      }

      bool
      has_key(std::size_t i_entry, key_t const& key) const
      {
        const unsigned* b = key_begin(i_entry);
        const unsigned* e = key_end(i_entry);
        return static_cast<std::size_t>(e - b) == key.size()
          && std::equal(b, e, key.begin());
      }

      void
      set_slot(std::size_t i_entry)
      {
        key_t key(key_begin(i_entry), key_end(i_entry));
        std::size_t mask = slots_.size() - 1;
        std::size_t i_slot = hash(key) & mask;
        while (slots_[i_slot] != 0) i_slot = (i_slot+1) & mask;
        slots_[i_slot] = static_cast<unsigned>(i_entry+1);
      }
  };

  //! What process() of a registry reports.
  struct registry_process_result
  {
    registry_process_result() : is_new(false), is_conflicting(false) {}

    bool is_new;
    bool is_conflicting;
    //! If is_conflicting: of the registered proxy and of the new one.
    af::tiny<std::string, 2> conflict_source_labels;
  };

  //! A label and an atom count as the source of proxies.
  /*! Keeps a reference to the label.
   */
  struct registry_source
  {
    registry_source(std::string const& labels, int n_expected_atoms)
    :
      labels_(labels),
      n_expected_atoms_(n_expected_atoms)
    {}

    std::string const&
    labels() const { return labels_; }

    int
    n_expected_atoms() const { return n_expected_atoms_; }

    private:
      std::string const& labels_;
      int n_expected_atoms_;
  };

  namespace detail {

    /* angle_delta_deg() with a periodicity of at least 1, and with the
       error of Python's math.fmod() for an infinite difference. The test
       is on the bits: it has to hold with -ffast-math too.
     */
    inline
    double
    angle_delta_deg_as_python(
      double angle_1,
      double angle_2,
      int periodicity=1)
    {
      double d = angle_2 - angle_1;
      boost::uint64_t bits;
      std::memcpy(&bits, &d, sizeof(bits));
      if ((bits << 1) == 0xffe0000000000000ULL) {
        throw std::invalid_argument("math domain error");
      }
      return angle_delta_deg(angle_1, angle_2, std::max(1, periodicity));
    }

    // libtbx.test_utils.approx_equal(a1, a2, eps) for two numbers
    inline
    bool
    approx_equal_as_test_utils(double a1, double a2, double eps)
    {
      double d = a1 - a2;
      if (!(std::fabs(d) > eps)) return true;
      // volatile: the two subtractions are done as written, also with
      // -ffast-math and where a multiply-add is one instruction
      volatile double am = std::max(a1, a2) * 1.e10;
      volatile double am_minus_d = am - d;
      return am_minus_d - am == 0;
    }

    template <typename FloatArrayType>
    bool
    approx_equal_as_test_utils(
      FloatArrayType const& a1,
      FloatArrayType const& a2,
      double eps)
    {
      if (a1.size() != a2.size()) {
        char buf[128];
        std::snprintf(buf, sizeof(buf),
          "approx_equal ERROR: len(a1) != len(a2): %lu != %lu",
          static_cast<unsigned long>(a1.size()),
          static_cast<unsigned long>(a2.size()));
        throw registry_assertion_error(buf);
      }
      for(std::size_t i=0;i<a1.size();i++) {
        if (!approx_equal_as_test_utils(a1[i], a2[i], eps)) return false;
      }
      return true;
    }

    template <std::size_t N>
    void
    assign_i_seqs(
      af::tiny<unsigned, N>& result,
      std::vector<std::size_t> const& i_seqs)
    {
      for(std::size_t k=0;k<N;k++) {
        result[k] = static_cast<unsigned>(i_seqs[k]);
      }
    }

    inline
    void
    assign_i_seqs(
      af::shared<std::size_t>& result,
      std::vector<std::size_t> const& i_seqs)
    {
      result = af::shared<std::size_t>(
        i_seqs.data(), i_seqs.data()+i_seqs.size());
    }

  } // namespace detail

  /* What differs between the registries. A kind has

       sorted(proxy): the proxy as the registry stores it.
       key(sorted proxy, key): its table key. Its first i_seq is the key
         of the outer dict of registry.table in Python, the others make
         the key of the inner dict (not so for parallelity).
       other_key(sorted proxy, key): true if a proxy is also found by a
         second key, which it gives (parallelity only).
       is_conflicting(registered proxy, sorted proxy, tolerance)
       replace_parameters(registered proxy, sorted proxy): what
         replace_in_place replaces (bond, angle, dihedral only).
       assert_can_process(proxy), assert_can_add(proxy)

     and for the NCS expansion

       copy(i_seqs, source): the sorted proxy with other atoms.
       copies_of_sorted_master(): true if the copies take the parameters
         of the master after its sorted(), false if before.
       copy_key(i_seqs, copy, key): the table key of an NCS copy, given
         its i_seqs in the order of the master's atoms and its proxy;
         empty if a copy gets no table entry.

     registry_kind_base has what most kinds share. Restraints of models
     depend on copy() and copy_key(); copies_of_sorted_master() shows
     only for a master that is stored unsorted, which a registry does not
     make.
   */

  template <typename ProxyType>
  struct registry_kind_base
  {
    typedef ProxyType proxy_t;
    typedef typename ProxyType::i_seqs_type i_seqs_t;

    static void
    assert_can_process(proxy_t const&) {}

    static void
    assert_can_add(proxy_t const&) {}

    static proxy_t
    sorted(proxy_t const& proxy) { return proxy.sort_i_seqs(); }

    static void
    key(proxy_t const& proxy, proxy_table::key_t& result)
    {
      result.assign(proxy.i_seqs.begin(), proxy.i_seqs.end());
    }

    static bool
    other_key(proxy_t const&, proxy_table::key_t&) { return false; }

    static proxy_t
    copy(i_seqs_t const& i_seqs, proxy_t const& source)
    {
      return proxy_t(i_seqs, source).sort_i_seqs();
    }

    static bool
    copies_of_sorted_master() { return true; }

    static void
    copy_key(
      i_seqs_t const&,
      proxy_t const& copy,
      proxy_table::key_t& result)
    {
      key(copy, result);
    }
  };

  struct bond_simple_registry_kind : registry_kind_base<bond_simple_proxy>
  {
    static bool
    is_conflicting(
      proxy_t const& tabulated,
      proxy_t const& proxy,
      double tolerance)
    {
      return std::fabs(tabulated.distance_ideal - proxy.distance_ideal)
               > tolerance
          || std::fabs(tabulated.weight - proxy.weight) > tolerance;
    }

    static void
    replace_parameters(proxy_t& tabulated, proxy_t const& proxy)
    {
      tabulated.distance_ideal = proxy.distance_ideal;
      tabulated.limit = proxy.limit;
      tabulated.slack = proxy.slack;
      tabulated.top_out = proxy.top_out;
      tabulated.weight = proxy.weight;
    }

    // the bond parameters only: no symmetry operation
    static proxy_t
    copy(i_seqs_t const& i_seqs, proxy_t const& source)
    {
      return proxy_t(
        i_seqs, static_cast<bond_params const&>(source)).sort_i_seqs();
    }

    // not sorted
    static void
    copy_key(
      i_seqs_t const& i_seqs,
      proxy_t const&,
      proxy_table::key_t& result)
    {
      result.assign(i_seqs.begin(), i_seqs.end());
    }
  };

  struct angle_registry_kind : registry_kind_base<angle_proxy>
  {
    // the central atom first
    static void
    key(i_seqs_t const& i_seqs, proxy_table::key_t& result)
    {
      result.resize(3);
      result[0] = i_seqs[1];
      result[1] = i_seqs[0];
      result[2] = i_seqs[2];
    }

    static void
    key(proxy_t const& proxy, proxy_table::key_t& result)
    {
      key(proxy.i_seqs, result);
    }

    static bool
    is_conflicting(
      proxy_t const& tabulated,
      proxy_t const& proxy,
      double tolerance)
    {
      return std::fabs(detail::angle_delta_deg_as_python(
               tabulated.angle_ideal, proxy.angle_ideal)) > tolerance
          || std::fabs(tabulated.weight - proxy.weight) > tolerance;
    }

    static void
    replace_parameters(proxy_t& tabulated, proxy_t const& proxy)
    {
      tabulated.angle_ideal = proxy.angle_ideal;
      tabulated.slack = proxy.slack;
      tabulated.weight = proxy.weight;
    }

    static void
    copy_key(
      i_seqs_t const&,
      proxy_t const& copy,
      proxy_table::key_t& result)
    {
      key(copy, result);
    }
  };

  struct dihedral_registry_kind : registry_kind_base<dihedral_proxy>
  {
    static bool
    is_conflicting(
      proxy_t const& tabulated,
      proxy_t const& proxy,
      double tolerance)
    {
      return std::fabs(detail::angle_delta_deg_as_python(
               tabulated.angle_ideal, proxy.angle_ideal, proxy.periodicity))
                 > tolerance
          || std::fabs(tabulated.weight - proxy.weight) > tolerance
          || tabulated.periodicity != proxy.periodicity;
    }

    static void
    replace_parameters(proxy_t& tabulated, proxy_t const& proxy)
    {
      tabulated.alt_angle_ideals = proxy.alt_angle_ideals;
      tabulated.angle_ideal = proxy.angle_ideal;
      tabulated.limit = proxy.limit;
      tabulated.periodicity = proxy.periodicity;
      tabulated.slack = proxy.slack;
      tabulated.top_out = proxy.top_out;
      tabulated.weight = proxy.weight;
    }
  };

  struct chirality_registry_kind : registry_kind_base<chirality_proxy>
  {
    static bool
    is_conflicting(
      proxy_t const& tabulated,
      proxy_t const& proxy,
      double tolerance)
    {
      return std::fabs(tabulated.volume_ideal - proxy.volume_ideal)
               > tolerance
          || std::fabs(tabulated.weight - proxy.weight) > tolerance;
    }

    static bool
    copies_of_sorted_master() { return false; }
  };

  struct planarity_registry_kind : registry_kind_base<planarity_proxy>
  {
    static void
    assert_can_process(proxy_t const& proxy)
    {
      if (!(proxy.i_seqs.size() > 0)) throw registry_assertion_error();
    }

    static void
    assert_can_add(proxy_t const& proxy)
    {
      if (!(proxy.i_seqs.size() > 2)) throw registry_assertion_error();
    }

    static bool
    is_conflicting(
      proxy_t const& tabulated,
      proxy_t const& proxy,
      double tolerance)
    {
      return !detail::approx_equal_as_test_utils(
        tabulated.weights, proxy.weights, tolerance);
    }

    static bool
    copies_of_sorted_master() { return false; }

    /* No entry: when the table was a Python dict, the key of a copy was
       a flex.size_t, which no lookup found.
     */
    static void
    copy_key(i_seqs_t const&, proxy_t const&, proxy_table::key_t& result)
    {
      result.clear();
    }
  };

  // no NCS expansion: copy() and copy_key() of the base are not for it
  struct parallelity_registry_kind : registry_kind_base<parallelity_proxy>
  {
    static void
    assert_can_process(proxy_t const& proxy)
    {
      if (!(proxy.i_seqs.size() > 2)) throw registry_assertion_error();
      if (!(proxy.j_seqs.size() > 2)) throw registry_assertion_error();
    }

    static void
    assert_can_add(proxy_t const& proxy) { assert_can_process(proxy); }

    static proxy_t
    sorted(proxy_t const& proxy) { return proxy.sort_ij_seqs(); }

    // the number of i_seqs, the i_seqs, the j_seqs
    static void
    key(proxy_t const& proxy, proxy_table::key_t& result)
    {
      key(proxy.i_seqs, proxy.j_seqs, result);
    }

    // the two planes exchanged
    static bool
    other_key(proxy_t const& proxy, proxy_table::key_t& result)
    {
      key(proxy.j_seqs, proxy.i_seqs, result);
      return true;
    }

    static bool
    is_conflicting(
      proxy_t const& tabulated,
      proxy_t const& proxy,
      double tolerance)
    {
      return !detail::approx_equal_as_test_utils(
        tabulated.weight, proxy.weight, tolerance);
    }

    private:
      static void
      key(
        af::shared<std::size_t> const& i_seqs,
        af::shared<std::size_t> const& j_seqs,
        proxy_table::key_t& result)
      {
        result.clear();
        result.push_back(static_cast<unsigned>(i_seqs.size()));
        result.insert(result.end(), i_seqs.begin(), i_seqs.end());
        result.insert(result.end(), j_seqs.begin(), j_seqs.end());
      }
  };

  //! Proxies of one type and the table that finds them by their atoms.
  /*! process() adds a proxy unless the table has one for the same
      atoms, and says whether a proxy that is present agrees with it.

      The table is the index that finds the proxy of given atoms. Its
      values are indices into proxies. It exists between
      initialize_table() and discard_table(); source_labels and
      source_n_expected_atoms start empty at each initialize_table(),
      while the proxies stay.
   */
  template <typename KindType>
  class proxy_registry
  {
    public:
      typedef typename KindType::proxy_t proxy_t;
      typedef typename proxy_t::i_seqs_type i_seqs_t;

      explicit
      proxy_registry(
        bool strict_conflict_handling_,
        std::size_t n_seq_=std::numeric_limits<std::size_t>::max())
      :
        strict_conflict_handling(strict_conflict_handling_),
        n_resolved_conflicts(0),
        n_seq(n_seq_),
        proxies_are_none(false),
        has_table_(false)
      {}

      af::shared<proxy_t> proxies;
      bool strict_conflict_handling;
      long n_resolved_conflicts;
      //! The first i_seq of a table key has to be below this (bonds).
      std::size_t n_seq;
      //! True after Python set proxies to None, to free the memory.
      bool proxies_are_none;
      af::shared<std::string> source_labels;
      af::shared<int> source_n_expected_atoms;
      proxy_table table;

      bool
      has_table() const { return has_table_; }

      void
      initialize_table()
      {
        table = proxy_table();
        source_labels = af::shared<std::string>();
        source_n_expected_atoms = af::shared<int>();
        has_table_ = true;
      }

      void
      discard_table()
      {
        initialize_table();
        has_table_ = false;
      }

      //! Index of the table entry of a sorted proxy, or proxy_table::npos().
      /*! Leaves the key of the proxy in key_buffer().
       */
      std::size_t
      find(proxy_t const& sorted_proxy) const
      {
        KindType::key(sorted_proxy, key_);
        std::size_t result = find_key();
        if (   result == proxy_table::npos()
            && KindType::other_key(sorted_proxy, key_)) {
          result = find_key();
          KindType::key(sorted_proxy, key_);
        }
        return result;
      }

      //! Adds a sorted proxy for which find() gives proxy_table::npos().
      template <typename SourceType>
      void
      append_new(proxy_t const& sorted_proxy, SourceType const& source)
      {
        KindType::key(sorted_proxy, key_);
        add_new(sorted_proxy, source);
      }

      //! Adds the proxy, sorted, unless one for its atoms is present.
      /*! If one is present and differs (is_conflicting() of the kind,
          with the tolerance), the two are in conflict. The conflict is
          reported (is_conflicting), unless strict_conflict_handling is
          off and the sources expect different numbers of atoms: then
          the proxy of the source that expects more atoms stays or takes
          the place, and n_resolved_conflicts is incremented.
          SourceType: labels() and n_expected_atoms(), called only for a
          new proxy and for a conflict.
       */
      template <typename SourceType>
      registry_process_result
      process(
        proxy_t const& proxy_,
        SourceType const& source,
        double tolerance=1.e-6)
      {
        registry_process_result result;
        KindType::assert_can_process(proxy_);
        proxy_t proxy = KindType::sorted(proxy_);
        std::size_t i_entry = find(proxy);
        if (i_entry == proxy_table::npos()) {
          add_new(proxy, source);
          result.is_new = true;
          return result;
        }
        std::size_t i_list = table.value(i_entry);
        if (KindType::is_conflicting(
              detail::checked_element(proxies, i_list), proxy, tolerance)) {
          int n_expected_atoms = source.n_expected_atoms();
          if (   strict_conflict_handling
              || detail::checked_element(source_n_expected_atoms, i_list)
                   == n_expected_atoms) {
            result.is_conflicting = true;
            result.conflict_source_labels[0] = detail::checked_element(
              source_labels, i_list);
            result.conflict_source_labels[1] = source.labels();
          }
          else {
            n_resolved_conflicts++;
            if (source_n_expected_atoms[i_list] < n_expected_atoms) {
              proxies[i_list] = proxy;
              std::string& labels = detail::checked_element(
                source_labels, i_list);
              labels += ", " + source.labels();
              source_n_expected_atoms[i_list] = n_expected_atoms;
            }
          }
        }
        return result;
      }

      /*! \brief Adds the proxy, sorted, or gives its parameters to the
          proxy that is present for its atoms.
       */
      template <typename SourceType>
      registry_process_result
      replace_in_place(proxy_t const& proxy_, SourceType const& source)
      {
        registry_process_result result;
        proxy_t proxy = KindType::sorted(proxy_);
        std::size_t i_entry = find(proxy);
        if (i_entry == proxy_table::npos()) {
          add_new(proxy, source);
          result.is_new = true;
        }
        else {
          KindType::replace_parameters(
            detail::checked_element(proxies, table.value(i_entry)), proxy);
        }
        return result;
      }

      /*! \brief Adds the proxy, sorted, unless one for its atoms is
          present; true if it was added. A proxy added here has no source
          label and no number of expected atoms.
       */
      bool
      add_if_not_duplicated(proxy_t const& proxy_)
      {
        KindType::assert_can_add(proxy_);
        proxy_t proxy = KindType::sorted(proxy_);
        if (find(proxy) != proxy_table::npos()) return false;
        table.append(key_, proxies.size());
        proxies.push_back(proxy);
        return true;
      }

      //! Adds the proxies of the NCS copies.
      /*! For a registry of the proxies of the NCS masters and of the
          atoms in no NCS group: gives each proxy its i_seqs in the whole
          model, masters_and_rest_iselection[i_seq], and adds the proxies
          of the NCS copies, with their source labels and numbers of
          expected atoms.

          The table is not a valid index afterwards. The entries present
          before keep their keys, which are i_seqs in the old numbering.
          Each copy gets an entry whose value is the number of proxies
          before the call; it replaces an old entry with the same key.
          Copies of planarity proxies get none.

          After an error the registry is not usable: it is changed in
          part. In Python the errors are an AssertionError
          (not_in_ncs_master) if the first atom of a proxy is in an NCS
          master and another of its atoms is not in that master, and an
          IndexError if an i_seq of a proxy is outside
          masters_and_rest_iselection, a copy selection is shorter than
          its master, or the first atom of a copy of a bond is not below
          n_seq.
       */
      void
      expand_with_ncs(
        af::const_ref<std::size_t> const& masters_and_rest_iselection,
        ncs_copy_lookup const& copy_lookup)
      {
        require_table();
        std::size_t n_proxies = proxies.size();
        af::shared<std::size_t> i_sources;
        af::shared<proxy_t> copies;
        std::vector<std::size_t> i_seqs_buffer;
        std::vector<std::size_t> positions;
        i_seqs_t i_seqs;
        for(std::size_t i=0;i<n_proxies;i++) {
          proxy_t source = proxies[i];
          i_seqs_buffer.clear();
          for(std::size_t k=0;k<source.i_seqs.size();k++) {
            std::size_t i_seq = source.i_seqs[k];
            i_seqs_buffer.push_back(
              detail::checked_element(masters_and_rest_iselection, i_seq));
          }
          detail::assign_i_seqs(i_seqs, i_seqs_buffer);
          proxies[i] = KindType::copy(i_seqs, source);
          ncs_copy_lookup::group const* found = copy_lookup.find(
            i_seqs_buffer, positions);
          if (found == 0) continue;
          if (KindType::copies_of_sorted_master()) source = proxies[i];
          for(std::size_t i_copy=0;
              i_copy<found->copy_iselections.size();
              i_copy++) {
            for(std::size_t k=0;k<positions.size();k++) {
              i_seqs_buffer[k] = detail::checked_element(
                found->copy_iselections[i_copy], positions[k]);
            }
            detail::assign_i_seqs(i_seqs, i_seqs_buffer);
            proxy_t copy = KindType::copy(i_seqs, source);
            KindType::copy_key(i_seqs, copy, key_);
            if (key_.size() != 0) {
              std::size_t i_entry = find_key();
              if (i_entry == proxy_table::npos()) {
                table.append(key_, n_proxies);
              }
              else {
                table.set_value(i_entry, n_proxies);
              }
            }
            copies.push_back(copy);
            i_sources.push_back(i);
          }
        }
        proxies.insert(proxies.end(), copies.begin(), copies.end());
        af::shared<std::string> labels = af::select(
          source_labels.const_ref(), i_sources.const_ref());
        source_labels.insert(
          source_labels.end(), labels.begin(), labels.end());
        af::shared<int> n_expected_atoms = af::select(
          source_n_expected_atoms.const_ref(), i_sources.const_ref());
        source_n_expected_atoms.insert(
          source_n_expected_atoms.end(),
          n_expected_atoms.begin(), n_expected_atoms.end());
      }

      //! Index of the table entry with the key in key_buffer().
      std::size_t
      find_key() const
      {
        require_table();
        if (key_[0] >= n_seq) {
          throw std::out_of_range("list index out of range");
        }
        return table.find(key_);
      }

      proxy_table::key_t&
      key_buffer() const { return key_; }

      void
      require_table() const
      {
        if (!has_table_) {
          throw std::runtime_error(
            "proxy registry without a table: call initialize_table()");
        }
      }

    private:
      bool has_table_;
      mutable proxy_table::key_t key_;

      // the key of the proxy is in key_
      template <typename SourceType>
      void
      add_new(proxy_t const& proxy, SourceType const& source)
      {
        table.append(key_, proxies.size());
        proxies.push_back(proxy);
        source_labels.push_back(source.labels());
        source_n_expected_atoms.push_back(source.n_expected_atoms());
      }
  };

  typedef proxy_registry<bond_simple_registry_kind>
    bond_simple_proxy_registry;
  typedef proxy_registry<angle_registry_kind> angle_proxy_registry;
  typedef proxy_registry<dihedral_registry_kind> dihedral_proxy_registry;
  typedef proxy_registry<chirality_registry_kind> chirality_proxy_registry;
  typedef proxy_registry<planarity_registry_kind> planarity_proxy_registry;
  typedef proxy_registry<parallelity_registry_kind>
    parallelity_proxy_registry;

  //! True if the bond registry has an entry for i_seqs, in this order.
  inline
  bool
  is_proxy_set(
    bond_simple_proxy_registry const& registry,
    std::size_t i_seq,
    std::size_t j_seq)
  {
    proxy_table::key_t& key = registry.key_buffer();
    key.resize(2);
    key[0] = static_cast<unsigned>(i_seq);
    key[1] = static_cast<unsigned>(j_seq);
    return registry.find_key() != proxy_table::npos();
  }

  //! For each atom, whether the table of the bond registry has it.
  inline
  af::shared<bool>
  atoms_in_table(bond_simple_proxy_registry const& registry)
  {
    registry.require_table();
    af::shared<bool> result(registry.n_seq, false);
    proxy_table const& table = registry.table;
    for(std::size_t i=0;i<table.size();i++) {
      const unsigned* key = table.key_begin(i);
      result[key[0]] = true;
      if (key[1] < result.size()) result[key[1]] = true;
    }
    return result;
  }

  /*! \brief Index of the proxy of an angle, given in either direction;
      proxy_table::npos() if there is none.
   */
  inline
  std::size_t
  lookup_i_proxy(
    angle_proxy_registry const& registry,
    af::tiny<unsigned, 3> i_seqs)
  {
    if (i_seqs[0] > i_seqs[2]) std::swap(i_seqs[0], i_seqs[2]);
    angle_registry_kind::key(i_seqs, registry.key_buffer());
    std::size_t i_entry = registry.find_key();
    if (i_entry == proxy_table::npos()) return i_entry;
    return registry.table.value(i_entry);
  }

  /*! \brief Index of the proxy of a dihedral, proxy_table::npos() if there
      is none, and the sign of its angle for the given order of the
      atoms.
   */
  inline
  std::pair<std::size_t, int>
  lookup_i_proxy(
    dihedral_proxy_registry const& registry,
    af::tiny<unsigned, 4> i_seqs)
  {
    int angle_sign = 1;
    if (i_seqs[0] > i_seqs[3]) {
      std::swap(i_seqs[0], i_seqs[3]);
      angle_sign *= -1;
    }
    if (i_seqs[1] > i_seqs[2]) {
      std::swap(i_seqs[1], i_seqs[2]);
      angle_sign *= -1;
    }
    proxy_table::key_t& key = registry.key_buffer();
    key.assign(i_seqs.begin(), i_seqs.end());
    std::size_t i_entry = registry.find_key();
    if (i_entry != proxy_table::npos()) {
      return std::make_pair(registry.table.value(i_entry), angle_sign);
    }
    return std::make_pair(i_entry, angle_sign);
  }

  //! Proxies of a group of atoms, to be made for other groups of atoms.
  /*! Holds the proxies that the registries got for one group of atoms,
      such as a residue, with positions in the group in the place of the
      i_seqs. add_to() gives the registries the same proxies for another
      group: each position stands for the atom at that position there.
      The result is that of process() for each proxy in turn, for the
      case that all of them are new.

      Proxies can depend on where the atoms are: a bond is not made
      between atoms that are too far apart, and a dihedral gets another
      ideal value if its angle in the model is far from the one it has
      here. add_to_at_sites() adds the proxies only if the sites of the
      atoms make no such difference.

      The proxies keep their order and their parameters. Symmetry
      operations of bond proxies are not kept. No two proxies for one
      registry may be for the same atoms.
   */
  class proxy_template
  {
    public:
      /*! i_seqs: the atoms of the group the proxies were made for, each
          once; the proxies have no other atoms.
       */
      proxy_template(
        af::const_ref<std::size_t> const& i_seqs,
        af::const_ref<bond_simple_proxy> const& bond_simple,
        af::const_ref<angle_proxy> const& angle,
        af::const_ref<dihedral_proxy> const& dihedral,
        af::const_ref<dihedral_proxy> const& const_dihedral,
        af::const_ref<chirality_proxy> const& chirality,
        af::const_ref<planarity_proxy> const& planarity)
      :
        n_atoms_(i_seqs.size())
      {
        std::unordered_map<std::size_t, std::size_t> positions;
        for(std::size_t i=0;i<i_seqs.size();i++) {
          CCTBX_ASSERT(positions.insert(std::make_pair(i_seqs[i], i)).second);
        }
        bond_simple_.set(bond_simple, positions);
        angle_.set(angle, positions);
        dihedral_.set(dihedral, positions);
        const_dihedral_.set(const_dihedral, positions);
        chirality_.set(chirality, positions);
        planarity_.set(planarity, positions);
      }

      //! Adds all the proxies for the atoms i_seqs, or none.
      /*! None, and the result is false, if a registry has a proxy for
          the atoms of one of the proxies: then the proxies have to go
          through process() one by one. i_seqs: one atom per position,
          each once. dihedral and const_dihedral must be different
          registry objects.
          The bonds have a source of their own.
       */
      bool
      add_to(
        bond_simple_proxy_registry& bond_simple,
        angle_proxy_registry& angle,
        dihedral_proxy_registry& dihedral,
        dihedral_proxy_registry& const_dihedral,
        chirality_proxy_registry& chirality,
        planarity_proxy_registry& planarity,
        af::const_ref<std::size_t> const& i_seqs,
        std::string const& bond_source_labels,
        int bond_source_n_expected_atoms,
        std::string const& source_labels,
        int source_n_expected_atoms)
      {
        CCTBX_ASSERT(i_seqs.size() == n_atoms_);
        return add_checked(
          bond_simple, angle, dihedral, const_dihedral, chirality,
          planarity, i_seqs, bond_source_labels,
          bond_source_n_expected_atoms, source_labels,
          source_n_expected_atoms);
      }

      //! add_to() if the sites of the atoms leave the proxies as they are.
      /*! All the proxies, bonds too, get the one source. Nothing is
          added either if a bond is longer than bond_distance_max, or if
          the dihedral number i_dihedral, with its atoms in the order it
          was given, has a delta whose absolute value is above
          dihedral_abs_delta_max. i_dihedral: proxy_table::npos() for no
          such test.
       */
      bool
      add_to_at_sites(
        bond_simple_proxy_registry& bond_simple,
        angle_proxy_registry& angle,
        dihedral_proxy_registry& dihedral,
        dihedral_proxy_registry& const_dihedral,
        chirality_proxy_registry& chirality,
        planarity_proxy_registry& planarity,
        af::const_ref<std::size_t> const& i_seqs,
        std::string const& source_labels,
        int source_n_expected_atoms,
        af::const_ref<scitbx::vec3<double> > const& sites_cart,
        double bond_distance_max,
        std::size_t i_dihedral,
        double dihedral_abs_delta_max)
      {
        CCTBX_ASSERT(i_seqs.size() == n_atoms_);
        for(std::size_t i=0;i<bond_simple_.proxies.size();i++) {
          geometry_restraints::bond b(
            sites_cart, bond_simple_.for_atoms(i, i_seqs));
          if (b.distance_model > bond_distance_max) return false;
        }
        if (i_dihedral != proxy_table::npos()) {
          CCTBX_ASSERT(i_dihedral < dihedral_.proxies.size());
          geometry_restraints::dihedral d(
            sites_cart, dihedral_.for_atoms(i_dihedral, i_seqs));
          if (std::fabs(d.delta) > dihedral_abs_delta_max) return false;
        }
        return add_checked(
          bond_simple, angle, dihedral, const_dihedral, chirality,
          planarity, i_seqs, source_labels, source_n_expected_atoms,
          source_labels, source_n_expected_atoms);
      }

    private:
      bool
      add_checked(
        bond_simple_proxy_registry& bond_simple,
        angle_proxy_registry& angle,
        dihedral_proxy_registry& dihedral,
        dihedral_proxy_registry& const_dihedral,
        chirality_proxy_registry& chirality,
        planarity_proxy_registry& planarity,
        af::const_ref<std::size_t> const& i_seqs,
        std::string const& bond_source_labels,
        int bond_source_n_expected_atoms,
        std::string const& source_labels,
        int source_n_expected_atoms)
      {
        CCTBX_ASSERT(&dihedral != &const_dihedral);
        std::vector<std::size_t> atoms(i_seqs.begin(), i_seqs.end());
        std::sort(atoms.begin(), atoms.end());
        CCTBX_ASSERT(
          std::adjacent_find(atoms.begin(), atoms.end()) == atoms.end());
        if (!(   bond_simple_.all_new(bond_simple, i_seqs)
              && angle_.all_new(angle, i_seqs)
              && dihedral_.all_new(dihedral, i_seqs)
              && const_dihedral_.all_new(const_dihedral, i_seqs)
              && chirality_.all_new(chirality, i_seqs)
              && planarity_.all_new(planarity, i_seqs))) {
          return false;
        }
        bond_simple_.add(bond_simple, registry_source(
          bond_source_labels, bond_source_n_expected_atoms));
        registry_source source(source_labels, source_n_expected_atoms);
        angle_.add(angle, source);
        dihedral_.add(dihedral, source);
        const_dihedral_.add(const_dihedral, source);
        chirality_.add(chirality, source);
        planarity_.add(planarity, source);
        return true;
      }

      template <typename KindType>
      struct part
      {
        typedef typename KindType::proxy_t proxy_t;
        typedef typename proxy_t::i_seqs_type i_seqs_t;

        std::vector<proxy_t> proxies; // their i_seqs are positions
        std::vector<proxy_t> sorted; // made by all_new() for add()

        void
        set(
          af::const_ref<proxy_t> const& source,
          std::unordered_map<std::size_t, std::size_t> const& positions)
        {
          std::vector<std::size_t> buffer;
          i_seqs_t i_seqs;
          for(std::size_t i=0;i<source.size();i++) {
            buffer.clear();
            for(std::size_t k=0;k<source[i].i_seqs.size();k++) {
              std::unordered_map<std::size_t, std::size_t>::const_iterator
                p = positions.find(source[i].i_seqs[k]);
              CCTBX_ASSERT(p != positions.end());
              buffer.push_back(p->second);
            }
            detail::assign_i_seqs(i_seqs, buffer);
            proxies.push_back(proxy_t(i_seqs, source[i]));
          }
          proxy_table table;
          proxy_table::key_t key;
          for(std::size_t i=0;i<proxies.size();i++) {
            KindType::key(KindType::sorted(proxies[i]), key);
            CCTBX_ASSERT(table.find(key) == proxy_table::npos());
            table.append(key, i);
          }
        }

        // proxy number i for the atoms i_seqs, not sorted
        proxy_t
        for_atoms(
          std::size_t i,
          af::const_ref<std::size_t> const& i_seqs) const
        {
          proxy_t const& proxy = proxies[i];
          std::vector<std::size_t> buffer;
          for(std::size_t k=0;k<proxy.i_seqs.size();k++) {
            buffer.push_back(i_seqs[proxy.i_seqs[k]]);
          }
          i_seqs_t proxy_i_seqs;
          detail::assign_i_seqs(proxy_i_seqs, buffer);
          return proxy_t(proxy_i_seqs, proxy);
        }

        bool
        all_new(
          proxy_registry<KindType> const& registry,
          af::const_ref<std::size_t> const& i_seqs)
        {
          sorted.clear();
          for(std::size_t i=0;i<proxies.size();i++) {
            sorted.push_back(KindType::sorted(for_atoms(i, i_seqs)));
            if (registry.find(sorted.back()) != proxy_table::npos()) {
              return false;
            }
          }
          return true;
        }

        void
        add(
          proxy_registry<KindType>& registry,
          registry_source const& source) const
        {
          for(std::size_t i=0;i<sorted.size();i++) {
            registry.append_new(sorted[i], source);
          }
        }
      };

      std::size_t n_atoms_;
      part<bond_simple_registry_kind> bond_simple_;
      part<angle_registry_kind> angle_;
      part<dihedral_registry_kind> dihedral_;
      part<dihedral_registry_kind> const_dihedral_;
      part<chirality_registry_kind> chirality_;
      part<planarity_registry_kind> planarity_;
  };

}} // namespace cctbx::geometry_restraints

#endif // GUARD
