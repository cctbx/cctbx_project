#include <cctbx/boost_python/flex_fwd.h>

#include <boost/python/def.hpp>
#include <boost/python/class.hpp>
#include <boost/python/args.hpp>
#include <boost/python/list.hpp>
#include <boost/python/dict.hpp>
#include <boost/python/tuple.hpp>
#include <boost/python/str.hpp>
#include <boost/python/extract.hpp>
#include <boost/python/exception_translator.hpp>
#include <scitbx/boost_python/utils.h>
#include <cctbx/geometry_restraints/ncs_copy_lookup.h>
#include <cctbx/geometry_restraints/bond.h>
#include <cctbx/geometry_restraints/angle.h>
#include <cctbx/geometry_restraints/dihedral.h>
#include <cctbx/geometry_restraints/chirality.h>
#include <cctbx/geometry_restraints/planarity.h>

namespace cctbx { namespace geometry_restraints {
namespace {

  namespace bp = boost::python;

  // AssertionError: "%d, %s" % (i_seq, set(master_iselection))
  void
  translate_not_in_ncs_master(not_in_ncs_master const& e)
  {
    bp::object master_iselection(e.master_iselection);
    bp::object master_set((bp::handle<>(PySet_New(master_iselection.ptr()))));
    bp::object message = bp::str("%d, %s") % bp::make_tuple(
      e.i_seq, master_set);
    PyErr_SetObject(PyExc_AssertionError, message.ptr());
  }

  std::size_t
  copy_i_seq(
    af::shared<std::size_t> const& copy_iselection,
    std::size_t position)
  {
    if (position >= copy_iselection.size()) {
      scitbx::boost_python::raise_index_error();
    }
    return copy_iselection[position];
  }

  // [[i_seqs of copy 0], [i_seqs of copy 1], ...]; [] if i_seqs[0] is in
  // no master.
  bp::list
  copy_i_seqs(ncs_copy_lookup const& self, bp::object const& i_seqs)
  {
    bp::list result;
    if (self.n_groups() == 0) return result;
    std::vector<std::size_t> master_i_seqs;
    // an empty sequence raises its IndexError at i_seqs[0]
    bp::object first = i_seqs[0];
    master_i_seqs.push_back(bp::extract<std::size_t>(first)());
    for(long k=1;k<bp::len(i_seqs);k++) {
      bp::object item = i_seqs[k];
      master_i_seqs.push_back(bp::extract<std::size_t>(item)());
    }
    std::vector<std::size_t> positions;
    ncs_copy_lookup::group const* found = self.find(master_i_seqs, positions);
    if (found == 0) return result;
    for(std::size_t i=0;i<found->copy_iselections.size();i++) {
      bp::list one_copy;
      for(std::size_t k=0;k<positions.size();k++) {
        one_copy.append(copy_i_seq(found->copy_iselections[i], positions[k]));
      }
      result.append(one_copy);
    }
    return result;
  }

  void
  set_item(PyObject* container, PyObject* key, PyObject* value)
  {
    if (PyObject_SetItem(container, key, value) != 0) {
      bp::throw_error_already_set();
    }
  }

  // table.setdefault(i_seq, {}); a borrowed reference
  PyObject*
  sub_table(bp::dict const& table, std::size_t i_seq)
  {
    bp::handle<> key(PyLong_FromSize_t(i_seq));
    PyObject* result = PyDict_GetItemWithError(table.ptr(), key.get());
    if (result == 0) {
      if (PyErr_Occurred()) bp::throw_error_already_set();
      bp::handle<> new_dict(PyDict_New());
      if (PyDict_SetItem(table.ptr(), key.get(), new_dict.get()) != 0) {
        bp::throw_error_already_set();
      }
      result = new_dict.get();
    }
    return result;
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

  void
  assign_i_seqs(
    af::shared<std::size_t>& result,
    std::vector<std::size_t> const& i_seqs)
  {
    result = af::shared<std::size_t>((af::reserve(i_seqs.size())));
    for(std::size_t k=0;k<i_seqs.size();k++) result.push_back(i_seqs[k]);
  }

  /* What differs between the registries: the proxy made for other atoms
     from a given one, the table entry of a copy, and whether the copies
     take the parameters of the master before or after its sort_i_seqs().
     tabulate() gets the i_seqs of the copy in the order of the master's
     atoms and the sorted proxy of the copy.
     Restraints and tables of existing models depend on the first two.
     The third shows only for a master that is stored unsorted, which a
     registry does not make; it is kept so that any input gives what it
     gave before this was C++.
   */

  struct bond_expansion
  {
    typedef bond_simple_proxy proxy_t;
    typedef bp::list table_t;
    static bool copies_of_sorted_master() { return true; }

    // the bond parameters only: no symmetry operation
    static proxy_t
    make(proxy_t::i_seqs_type const& i_seqs, proxy_t const& source)
    {
      return proxy_t(
        i_seqs, static_cast<bond_params const&>(source)).sort_i_seqs();
    }

    // table[i_seqs[0]][i_seqs[1]] = value
    static void
    tabulate(
      table_t const& table,
      proxy_t::i_seqs_type const& i_seqs,
      proxy_t const&,
      PyObject* value)
    {
      PyObject* by_j_seq = PyList_GetItem(table.ptr(), i_seqs[0]);
      if (by_j_seq == 0) bp::throw_error_already_set();
      bp::handle<> key(PyLong_FromSize_t(i_seqs[1]));
      set_item(by_j_seq, key.get(), value);
    }
  };

  struct angle_expansion
  {
    typedef angle_proxy proxy_t;
    typedef bp::dict table_t;
    static bool copies_of_sorted_master() { return true; }

    static proxy_t
    make(proxy_t::i_seqs_type const& i_seqs, proxy_t const& source)
    {
      return proxy_t(i_seqs, source).sort_i_seqs();
    }

    // table[i_seqs[1]][(i_seqs[0], i_seqs[2])] = value
    static void
    tabulate(
      table_t const& table,
      proxy_t::i_seqs_type const&,
      proxy_t const& copy,
      PyObject* value)
    {
      bp::handle<> key(Py_BuildValue("(nn)",
        static_cast<Py_ssize_t>(copy.i_seqs[0]),
        static_cast<Py_ssize_t>(copy.i_seqs[2])));
      set_item(sub_table(table, copy.i_seqs[1]), key.get(), value);
    }
  };

  // dihedral_proxy, chirality_proxy
  template <typename ProxyType, bool CopiesOfSortedMaster>
  struct four_atoms_expansion
  {
    typedef ProxyType proxy_t;
    typedef bp::dict table_t;
    static bool copies_of_sorted_master() { return CopiesOfSortedMaster; }

    static proxy_t
    make(typename proxy_t::i_seqs_type const& i_seqs, proxy_t const& source)
    {
      return proxy_t(i_seqs, source).sort_i_seqs();
    }

    // table[i_seqs[0]][(i_seqs[1], i_seqs[2], i_seqs[3])] = value
    static void
    tabulate(
      table_t const& table,
      typename proxy_t::i_seqs_type const&,
      proxy_t const& copy,
      PyObject* value)
    {
      bp::handle<> key(Py_BuildValue("(nnn)",
        static_cast<Py_ssize_t>(copy.i_seqs[1]),
        static_cast<Py_ssize_t>(copy.i_seqs[2]),
        static_cast<Py_ssize_t>(copy.i_seqs[3])));
      set_item(sub_table(table, copy.i_seqs[0]), key.get(), value);
    }
  };

  struct planarity_expansion
  {
    typedef planarity_proxy proxy_t;
    typedef bp::dict table_t;
    static bool copies_of_sorted_master() { return false; }

    static proxy_t
    make(proxy_t::i_seqs_type const& i_seqs, proxy_t const& source)
    {
      return proxy_t(i_seqs, source).sort_i_seqs();
    }

    /* table[i_seqs[0]][i_seqs[1:]] = value. The key is a flex.size_t, not
       a tuple as in the entries the registry makes for its own proxies:
       a lookup with a tuple does not find a copy.
     */
    static void
    tabulate(
      table_t const& table,
      proxy_t::i_seqs_type const&,
      proxy_t const& copy,
      PyObject* value)
    {
      CCTBX_ASSERT(copy.i_seqs.size() != 0);
      af::shared<std::size_t> i_seqs_1_up(
        copy.i_seqs.begin()+1, copy.i_seqs.end());
      bp::object key(i_seqs_1_up);
      set_item(sub_table(table, copy.i_seqs[0]), key.ptr(), value);
    }
  };

  /* For proxies whose i_seqs count the NCS masters and the atoms outside
     NCS only: gives each proxy its i_seqs in the whole model
     (masters_and_rest_iselection[i_seq]) and appends the proxies of the
     NCS copies, with their table entries. Every new table entry has the
     number of proxies before the call as its value. Returns, for each
     appended proxy, the index of the proxy it is a copy of.
   */
  template <typename ExpansionType>
  af::shared<std::size_t>
  expand_proxies_with_ncs(
    af::shared<typename ExpansionType::proxy_t>& proxies,
    typename ExpansionType::table_t table,
    af::const_ref<std::size_t> const& masters_and_rest_iselection,
    ncs_copy_lookup const& copy_lookup)
  {
    typedef typename ExpansionType::proxy_t proxy_t;
    typedef typename proxy_t::i_seqs_type i_seqs_t;
    std::size_t n_proxies = proxies.size();
    bp::handle<> table_value(PyLong_FromSize_t(n_proxies));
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
        if (i_seq >= masters_and_rest_iselection.size()) {
          scitbx::boost_python::raise_index_error();
        }
        i_seqs_buffer.push_back(masters_and_rest_iselection[i_seq]);
      }
      assign_i_seqs(i_seqs, i_seqs_buffer);
      proxies[i] = ExpansionType::make(i_seqs, source);
      ncs_copy_lookup::group const* found = copy_lookup.find(
        i_seqs_buffer, positions);
      if (found == 0) continue;
      if (ExpansionType::copies_of_sorted_master()) source = proxies[i];
      for(std::size_t i_copy=0;
          i_copy<found->copy_iselections.size();
          i_copy++) {
        for(std::size_t k=0;k<positions.size();k++) {
          i_seqs_buffer[k] = copy_i_seq(
            found->copy_iselections[i_copy], positions[k]);
        }
        assign_i_seqs(i_seqs, i_seqs_buffer);
        proxy_t copy = ExpansionType::make(i_seqs, source);
        ExpansionType::tabulate(table, i_seqs, copy, table_value.get());
        copies.push_back(copy);
        i_sources.push_back(i);
      }
    }
    proxies.insert(proxies.end(), copies.begin(), copies.end());
    return i_sources;
  }

  template <typename ExpansionType>
  void
  def_expand_proxies_with_ncs()
  {
    using namespace boost::python;
    def("expand_proxies_with_ncs",
      expand_proxies_with_ncs<ExpansionType>, (
        arg("proxies"),
        arg("table"),
        arg("masters_and_rest_iselection"),
        arg("copy_lookup")),
      "For the proxies and the table of a proxy registry of the NCS"
      " masters and the atoms in no NCS group: gives the proxies their"
      " i_seqs in the whole model, masters_and_rest_iselection[i_seq],"
      " and appends the proxies of the NCS copies and their table"
      " entries. Returns a flex.size_t: for each appended proxy, the"
      " index of the proxy it is a copy of.");
  }

  void
  wrap_all()
  {
    using namespace boost::python;
    register_exception_translator<not_in_ncs_master>(
      translate_not_in_ncs_master);
    typedef ncs_copy_lookup w_t;
    class_<w_t>("ncs_copy_lookup",
      "Atoms of NCS copies by the atoms of their NCS masters. The atom at"
      " position k of a copy selection is the copy of the atom at"
      " position k of the master selection.")
      .def("add_group", &w_t::add_group, (arg("master_iselection")),
        "Add a group, given the flex.size_t selection of its master.")
      .def("add_copy", &w_t::add_copy, (arg("copy_iselection")),
        "Add the flex.size_t selection of a copy to the group added"
        " last.")
      .def("copy_i_seqs", copy_i_seqs, (arg("i_seqs")),
        "For atoms of one master: a list with, for each copy of that"
        " master, the list of the i_seqs of the copies of the atoms."
        " [] if i_seqs[0] is in no master; AssertionError if it is in"
        " one and another atom is not.")
    ;
    def_expand_proxies_with_ncs<bond_expansion>();
    def_expand_proxies_with_ncs<angle_expansion>();
    def_expand_proxies_with_ncs<
      four_atoms_expansion<dihedral_proxy, true> >();
    def_expand_proxies_with_ncs<
      four_atoms_expansion<chirality_proxy, false> >();
    def_expand_proxies_with_ncs<planarity_expansion>();
  }

} // namespace <anonymous>

namespace boost_python {

  void
  wrap_ncs_copy_lookup() { wrap_all(); }

}}} // namespace cctbx::geometry_restraints::boost_python
