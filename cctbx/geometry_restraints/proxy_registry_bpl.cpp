#include <cctbx/boost_python/flex_fwd.h>

#include <boost/python/class.hpp>
#include <boost/python/args.hpp>
#include <boost/python/list.hpp>
#include <boost/python/dict.hpp>
#include <boost/python/tuple.hpp>
#include <boost/python/extract.hpp>
#include <boost/python/exception_translator.hpp>
#include <boost/python/make_constructor.hpp>
#include <cctbx/geometry_restraints/proxy_registry.h>

namespace cctbx { namespace geometry_restraints {
namespace {

  namespace bp = boost::python;

  void
  translate_registry_assertion_error(registry_assertion_error const& e)
  {
    if (e.message.size() == 0) PyErr_SetNone(PyExc_AssertionError);
    else PyErr_SetString(PyExc_AssertionError, e.message.c_str());
  }

  // source_info of the Python callers
  struct python_source
  {
    explicit
    python_source(bp::object const& source_info_)
    :
      source_info(source_info_)
    {}

    std::string
    labels() const
    {
      return bp::extract<std::string>(source_info.attr("labels")())();
    }

    int
    n_expected_atoms() const
    {
      return bp::extract<int>(source_info.attr("n_expected_atoms")())();
    }

    bp::object const& source_info;
  };

  bp::object
  conflict_source_labels(registry_process_result const& self)
  {
    if (!self.is_conflicting) return bp::object();
    return bp::make_tuple(
      self.conflict_source_labels[0], self.conflict_source_labels[1]);
  }

  void
  set_item(PyObject* container, PyObject* key, std::size_t value)
  {
    bp::handle<> v(PyLong_FromSize_t(value));
    if (PyObject_SetItem(container, key, v.get()) != 0) {
      bp::throw_error_already_set();
    }
  }

  // registry.table for Python: a copy as {i_seq: {(i_seq, ...): i_proxy}}
  // (the atoms in the order of the keys of the kinds); for the bonds,
  // [{j_seq: i_proxy}] with one dict per i_seq.
  template <typename KindType>
  bp::object
  table_as_python(proxy_registry<KindType> const& self)
  {
    if (!self.has_table()) return bp::object();
    proxy_table const& table = self.table;
    bp::dict result;
    for(std::size_t i=0;i<table.size();i++) {
      const unsigned* k = table.key_begin(i);
      const unsigned* k_end = table.key_end(i);
      bp::handle<> first(PyLong_FromSize_t(*k));
      PyObject* inner = PyDict_GetItemWithError(result.ptr(), first.get());
      if (inner == 0) {
        if (PyErr_Occurred()) bp::throw_error_already_set();
        bp::handle<> new_dict(PyDict_New());
        if (PyDict_SetItem(result.ptr(), first.get(), new_dict.get()) != 0) {
          bp::throw_error_already_set();
        }
        inner = new_dict.get();
      }
      k++;
      bp::handle<> key(PyTuple_New(k_end - k));
      for(Py_ssize_t j=0;k!=k_end;j++,k++) {
        PyTuple_SET_ITEM(key.get(), j, PyLong_FromSize_t(*k));
      }
      set_item(inner, key.get(), table.value(i));
    }
    return result;
  }

  // {((i_seq, ...), (j_seq, ...)): i_proxy}
  bp::object
  table_as_python(parallelity_proxy_registry const& self)
  {
    if (!self.has_table()) return bp::object();
    proxy_table const& table = self.table;
    bp::dict result;
    for(std::size_t i=0;i<table.size();i++) {
      const unsigned* k = table.key_begin(i);
      const unsigned* k_end = table.key_end(i);
      const unsigned* j_begin = k + 1 + *k;
      bp::handle<> i_seqs(PyTuple_New(j_begin - (k+1)));
      bp::handle<> j_seqs(PyTuple_New(k_end - j_begin));
      Py_ssize_t n = 0;
      for(k++;k!=j_begin;k++) {
        PyTuple_SET_ITEM(i_seqs.get(), n++, PyLong_FromSize_t(*k));
      }
      n = 0;
      for(;k!=k_end;k++) {
        PyTuple_SET_ITEM(j_seqs.get(), n++, PyLong_FromSize_t(*k));
      }
      bp::tuple key = bp::make_tuple(i_seqs, j_seqs);
      set_item(result.ptr(), key.ptr(), table.value(i));
    }
    return result;
  }

  bp::object
  table_as_python(bond_simple_proxy_registry const& self)
  {
    if (!self.has_table()) return bp::object();
    proxy_table const& table = self.table;
    bp::list result;
    for(std::size_t i=0;i<self.n_seq;i++) result.append(bp::dict());
    for(std::size_t i=0;i<table.size();i++) {
      const unsigned* k = table.key_begin(i);
      bp::handle<> key(PyLong_FromSize_t(k[1]));
      set_item(PyList_GET_ITEM(result.ptr(), k[0]), key.get(), table.value(i));
    }
    return result;
  }

  template <typename KindType>
  bp::tuple
  registry_initargs(proxy_registry<KindType> const& self)
  {
    return bp::make_tuple(self.strict_conflict_handling);
  }

  bp::tuple
  registry_initargs(bond_simple_proxy_registry const& self)
  {
    return bp::make_tuple(self.n_seq, self.strict_conflict_handling);
  }

  template <typename KindType>
  struct registry_wrappers : bp::pickle_suite
  {
    typedef proxy_registry<KindType> w_t;
    typedef typename w_t::proxy_t proxy_t;

    // the AttributeError of the Python classes after registry.proxies = None
    static void
    require_proxies(w_t const& self)
    {
      if (!self.proxies_are_none) return;
      PyErr_SetString(PyExc_AttributeError,
        "'NoneType' object has no attribute 'size'");
      bp::throw_error_already_set();
    }

    static registry_process_result
    process(
      w_t& self,
      bp::object const& source_info,
      proxy_t const& proxy,
      double tolerance)
    {
      self.require_table();
      require_proxies(self);
      return self.process(proxy, python_source(source_info), tolerance);
    }

    static registry_process_result
    process_or_replace(
      w_t& self,
      bp::object const& source_info,
      proxy_t const& proxy,
      double tolerance,
      bool replace_in_place)
    {
      self.require_table();
      require_proxies(self);
      python_source source(source_info);
      if (replace_in_place) return self.replace_in_place(proxy, source);
      return self.process(proxy, source, tolerance);
    }

    static bool
    add_if_not_duplicated(w_t& self, proxy_t const& proxy)
    {
      self.require_table();
      require_proxies(self);
      return self.add_if_not_duplicated(proxy);
    }

    // nrgl: the NCS groups after their setup_sets(), which makes
    // copy_lookup
    static void
    expand_with_ncs(
      w_t& self,
      bp::object const& nrgl,
      af::const_ref<std::size_t> const& masters_and_rest_iselection)
    {
      self.expand_with_ncs(
        masters_and_rest_iselection,
        bp::extract<ncs_copy_lookup const&>(nrgl.attr("copy_lookup"))());
    }

    static bp::object
    get_proxies(w_t const& self)
    {
      if (self.proxies_are_none) return bp::object();
      return bp::object(self.proxies);
    }

    static void
    set_proxies(w_t& self, bp::object const& proxies)
    {
      self.proxies_are_none = proxies.is_none();
      if (self.proxies_are_none) self.proxies = af::shared<proxy_t>();
      else self.proxies = bp::extract<af::shared<proxy_t> >(proxies)();
    }

    static bp::object
    source_labels(w_t const& self)
    {
      if (!self.has_table()) return bp::object();
      return bp::object(self.source_labels);
    }

    static bp::object
    source_n_expected_atoms(w_t const& self)
    {
      if (!self.has_table()) return bp::object();
      return bp::object(self.source_n_expected_atoms);
    }

    static bp::object
    table(w_t const& self) { return table_as_python(self); }

    static bp::tuple
    getinitargs(w_t const& self) { return registry_initargs(self); }

    static bp::tuple
    getstate(bp::object self_obj)
    {
      w_t const& self = bp::extract<w_t const&>(self_obj)();
      proxy_table const& table = self.table;
      af::shared<std::size_t> keys;
      af::shared<std::size_t> key_sizes;
      af::shared<std::size_t> values;
      for(std::size_t i=0;i<table.size();i++) {
        for(const unsigned* k=table.key_begin(i);k!=table.key_end(i);k++) {
          keys.push_back(*k);
        }
        key_sizes.push_back(table.key_end(i) - table.key_begin(i));
        values.push_back(table.value(i));
      }
      return bp::make_tuple(
        self_obj.attr("__dict__"),
        get_proxies(self),
        self.n_resolved_conflicts,
        self.has_table(),
        self.source_labels,
        self.source_n_expected_atoms,
        keys, key_sizes, values);
    }

    static void
    setstate(bp::object self_obj, bp::tuple state)
    {
      CCTBX_ASSERT(bp::len(state) == 9);
      w_t& self = bp::extract<w_t&>(self_obj)();
      bp::extract<bp::dict>(self_obj.attr("__dict__"))().update(state[0]);
      set_proxies(self, state[1]);
      self.n_resolved_conflicts = bp::extract<long>(state[2])();
      if (bp::extract<bool>(state[3])()) self.initialize_table();
      else self.discard_table();
      self.source_labels = bp::extract<af::shared<std::string> >(state[4])();
      self.source_n_expected_atoms = bp::extract<af::shared<int> >(
        state[5])();
      af::shared<std::size_t> keys = bp::extract<af::shared<std::size_t> >(
        state[6])();
      af::shared<std::size_t> key_sizes = bp::extract<
        af::shared<std::size_t> >(state[7])();
      af::shared<std::size_t> values = bp::extract<
        af::shared<std::size_t> >(state[8])();
      CCTBX_ASSERT(values.size() == key_sizes.size());
      proxy_table::key_t key;
      std::size_t k = 0;
      for(std::size_t i=0;i<key_sizes.size();i++) {
        CCTBX_ASSERT(k + key_sizes[i] <= keys.size());
        key.assign(keys.begin()+k, keys.begin()+k+key_sizes[i]);
        k += key_sizes[i];
        self.table.append(key, values[i]);
      }
    }

    static bool
    getstate_manages_dict() { return true; }

    // what all registries have
    static bp::class_<w_t>
    wrap(const char* python_name)
    {
      using namespace boost::python;
      return class_<w_t>(python_name, no_init)
        .def("initialize_table", &w_t::initialize_table)
        .def("discard_table", &w_t::discard_table)
        .add_property("proxies", get_proxies, set_proxies)
        .add_property("table", table)
        .add_property("source_labels", source_labels)
        .add_property("source_n_expected_atoms", source_n_expected_atoms)
        .def_readwrite("strict_conflict_handling",
          &w_t::strict_conflict_handling)
        .def_readwrite("n_resolved_conflicts", &w_t::n_resolved_conflicts)
        .def_pickle(registry_wrappers())
      ;
    }

    template <typename ClassType>
    static void
    def_expand_with_ncs(ClassType& c)
    {
      using namespace boost::python;
      c.def("expand_with_ncs", expand_with_ncs, (
        arg("nrgl"), arg("masters_and_rest_iselection")));
    }

    template <typename ClassType>
    static void
    def_process(ClassType& c)
    {
      using namespace boost::python;
      c.def("process", process, (
        arg("source_info"), arg("proxy"), arg("tolerance")=1.e-6));
    }

    template <typename ClassType>
    static void
    def_process_or_replace(ClassType& c)
    {
      using namespace boost::python;
      c.def("process", process_or_replace, (
        arg("source_info"), arg("proxy"), arg("tolerance")=1.e-6,
        arg("replace_in_place")=false));
    }

    template <typename ClassType>
    static void
    def_add_if_not_duplicated(ClassType& c)
    {
      using namespace boost::python;
      c.def("add_if_not_duplicated", add_if_not_duplicated, (arg("proxy")));
    }
  };

  bond_simple_proxy_registry*
  make_bond_simple_proxy_registry(
    std::size_t n_seq,
    bool strict_conflict_handling)
  {
    return new bond_simple_proxy_registry(strict_conflict_handling, n_seq);
  }

  bool
  bond_is_proxy_set(
    bond_simple_proxy_registry const& self,
    af::tiny<unsigned, 2> const& i_seqs)
  {
    return is_proxy_set(self, i_seqs[0], i_seqs[1]);
  }

  bp::object
  angle_lookup_i_proxy(
    angle_proxy_registry const& self,
    af::tiny<unsigned, 3> const& i_seqs)
  {
    std::size_t result = lookup_i_proxy(self, i_seqs);
    if (result == proxy_table::npos()) return bp::object();
    return bp::object(result);
  }

  // (i_proxy, sign of the angle); (None, sign) if no proxy has these
  // atoms
  bp::tuple
  dihedral_lookup_i_proxy(
    dihedral_proxy_registry const& self,
    af::tiny<unsigned, 4> const& i_seqs)
  {
    std::pair<std::size_t, int> result = lookup_i_proxy(self, i_seqs);
    if (result.first != proxy_table::npos()) {
      return bp::make_tuple(result.first, result.second);
    }
    return bp::make_tuple(bp::object(), result.second);
  }

  // i_dihedral: None for no dihedral to test
  bool
  proxy_template_add_to_at_sites(
    proxy_template& self,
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
    bp::object const& i_dihedral,
    double dihedral_abs_delta_max)
  {
    std::size_t i = proxy_table::npos();
    if (!i_dihedral.is_none()) i = bp::extract<std::size_t>(i_dihedral)();
    return self.add_to_at_sites(
      bond_simple, angle, dihedral, const_dihedral, chirality, planarity,
      i_seqs, source_labels, source_n_expected_atoms, sites_cart,
      bond_distance_max, i, dihedral_abs_delta_max);
  }

  void
  wrap_all()
  {
    using namespace boost::python;
    register_exception_translator<registry_assertion_error>(
      translate_registry_assertion_error);
    class_<registry_process_result>("registry_process_result", no_init)
      .def_readonly("is_new", &registry_process_result::is_new)
      .def_readonly("is_conflicting", &registry_process_result::is_conflicting)
      .add_property("conflict_source_labels", conflict_source_labels)
    ;
    class_<proxy_template>("proxy_template", no_init)
      .def(init<
        af::const_ref<std::size_t> const&,
        af::const_ref<bond_simple_proxy> const&,
        af::const_ref<angle_proxy> const&,
        af::const_ref<dihedral_proxy> const&,
        af::const_ref<dihedral_proxy> const&,
        af::const_ref<chirality_proxy> const&,
        af::const_ref<planarity_proxy> const&>((
          arg("i_seqs"), arg("bond_simple"), arg("angle"), arg("dihedral"),
          arg("const_dihedral"), arg("chirality"), arg("planarity"))))
      .def("add_to", &proxy_template::add_to, (
        arg("bond_simple"), arg("angle"), arg("dihedral"),
        arg("const_dihedral"), arg("chirality"), arg("planarity"),
        arg("i_seqs"), arg("bond_source_labels"),
        arg("bond_source_n_expected_atoms"), arg("source_labels"),
        arg("source_n_expected_atoms")))
      .def("add_to_at_sites", proxy_template_add_to_at_sites, (
        arg("bond_simple"), arg("angle"), arg("dihedral"),
        arg("const_dihedral"), arg("chirality"), arg("planarity"),
        arg("i_seqs"), arg("source_labels"), arg("source_n_expected_atoms"),
        arg("sites_cart"), arg("bond_distance_max"), arg("i_dihedral"),
        arg("dihedral_abs_delta_max")))
    ;
    {
      typedef registry_wrappers<bond_simple_registry_kind> w;
      class_<w::w_t> c = w::wrap("bond_simple_proxy_registry");
      c.def("__init__", make_constructor(
        make_bond_simple_proxy_registry, default_call_policies(), (
          arg("n_seq"), arg("strict_conflict_handling"))));
      w::def_expand_with_ncs(c);
      w::def_process_or_replace(c);
      c.def_readonly("n_seq", &w::w_t::n_seq)
       .def("is_proxy_set", bond_is_proxy_set, (arg("i_seqs")))
       .def("atoms_in_table", atoms_in_table);
    }
    {
      typedef registry_wrappers<angle_registry_kind> w;
      class_<w::w_t> c = w::wrap("angle_proxy_registry");
      c.def(init<bool>((arg("strict_conflict_handling"))));
      w::def_expand_with_ncs(c);
      w::def_process_or_replace(c);
      w::def_add_if_not_duplicated(c);
      c.def("lookup_i_proxy", angle_lookup_i_proxy, (arg("i_seqs")));
    }
    {
      typedef registry_wrappers<dihedral_registry_kind> w;
      class_<w::w_t> c = w::wrap("dihedral_proxy_registry");
      c.def(init<bool>((arg("strict_conflict_handling"))));
      w::def_expand_with_ncs(c);
      w::def_process_or_replace(c);
      w::def_add_if_not_duplicated(c);
      c.def("lookup_i_proxy", dihedral_lookup_i_proxy, (arg("i_seqs")));
    }
    {
      typedef registry_wrappers<chirality_registry_kind> w;
      class_<w::w_t> c = w::wrap("chirality_proxy_registry");
      c.def(init<bool>((arg("strict_conflict_handling"))));
      w::def_expand_with_ncs(c);
      w::def_process(c);
      w::def_add_if_not_duplicated(c);
    }
    {
      typedef registry_wrappers<planarity_registry_kind> w;
      class_<w::w_t> c = w::wrap("planarity_proxy_registry");
      c.def(init<bool>((arg("strict_conflict_handling"))));
      w::def_expand_with_ncs(c);
      w::def_process(c);
      w::def_add_if_not_duplicated(c);
    }
    {
      // its expand_with_ncs() is in Python
      typedef registry_wrappers<parallelity_registry_kind> w;
      class_<w::w_t> c = w::wrap("parallelity_proxy_registry");
      c.def(init<bool>((arg("strict_conflict_handling"))));
      w::def_process(c);
      w::def_add_if_not_duplicated(c);
    }
  }

} // namespace <anonymous>

namespace boost_python {

  void
  wrap_proxy_registry() { wrap_all(); }

}}} // namespace cctbx::geometry_restraints::boost_python
