#include <cctbx/boost_python/flex_fwd.h>

#include <boost/python.hpp>
#include <boost/python/class.hpp>
#include <boost/python/args.hpp>
#include <boost/python/return_value_policy.hpp>
#include <boost/python/copy_const_reference.hpp>
#include <cctbx/geometry_restraints/nonbonded_sorted.h>

namespace cctbx { namespace geometry_restraints {
namespace {

  struct nonbonded_sorted_asu_proxies_base_wrappers : boost::python::pickle_suite
  {
    typedef nonbonded_sorted_asu_proxies_base w_t;

    static boost::python::tuple
      getstate(w_t const& self)
    {
      return boost::python::make_tuple(
        self.asu_mappings(),
        self.simple,
        self.asu
        );
    }

    static void
      setstate(w_t& self, boost::python::tuple state)
    {
      self.asu_mappings_owner_ = boost::python::extract< boost::shared_ptr<direct_space_asu::asu_mappings<> > >(state[0]);
      self.simple = boost::python::extract< af::shared<nonbonded_simple_proxy> >(state[1]);
      self.asu = boost::python::extract< af::shared<nonbonded_asu_proxy> >(state[2]);
      self.asu_mappings_ = self.asu_mappings_owner_.get();
    }

    static void
    wrap()
    {
      using namespace boost::python;
      typedef return_value_policy<copy_const_reference> ccr;
      class_<w_t>("nonbonded_sorted_asu_proxies_base", no_init)
        .def(init<
          boost::shared_ptr<asu_mappings> const&>(
            (arg("asu_mappings"))))
        .def("asu_mappings", &w_t::asu_mappings, ccr())
        .def("process",
          (void(w_t::*)(nonbonded_simple_proxy const&)) &w_t::process,
            (arg("proxy")))
        .def("process",
          (void(w_t::*)(af::const_ref<nonbonded_simple_proxy> const&))
            &w_t::process,
          (arg("proxies")))
        .def("process",
          (void(w_t::*)(nonbonded_asu_proxy const&, bool)) &w_t::process,
            (arg("proxy"), arg("sym_excl_flag")=false))
        .def("process",
          (void(w_t::*)(af::const_ref<nonbonded_asu_proxy> const&))
            &w_t::process,
          (arg("proxies")))
        .def("n_total", &w_t::n_total)
        .def("n_total_excluding", &w_t::n_total_excluding,
          (arg("exclude")))
        .def_readonly("simple", &w_t::simple)
        .def_readonly("asu", &w_t::asu)
        .def_pickle(nonbonded_sorted_asu_proxies_base_wrappers())
        ;
    }
  };

  struct nonbonded_sorted_asu_proxies_wrappers : boost::python::pickle_suite
  {
    typedef nonbonded_sorted_asu_proxies w_t;

    static boost::python::tuple
      getinitargs(w_t const& self)
    {
        return boost::python::make_tuple(self.asu_mappings());
    }

    static void
    wrap()
    {
      using namespace boost::python;
      class_<w_t, bases<nonbonded_sorted_asu_proxies_base> >(
        "nonbonded_sorted_asu_proxies", no_init)
        .def(init<
          boost::shared_ptr<asu_mappings> const&>(
            (arg("asu_mappings"))))
        .def(init<
          af::const_ref<std::size_t> const&,
          af::const_ref<std::size_t> const&,
          af::const_ref<std::size_t> const&,
          af::const_ref<std::size_t> const&,
          nonbonded_params const&,
          af::const_ref<std::string> const&,
          af::const_ref<int> const&,
          double,
          double,
          std::vector<crystal::pair_asu_table<> > const&>((
            arg("model_indices"),
            arg("conformer_indices"),
            arg("sym_excl_indices"),
            arg("donor_acceptor_excl_groups"),
            arg("nonbonded_params"),
            arg("nonbonded_types"),
            arg("nonbonded_charges"),
            arg("nonbonded_distance_cutoff_plus_buffer"),
            arg("min_cubicle_edge"),
            arg("shell_asu_tables"))))
        .def_readonly("n_unknown_nonbonded_type_pairs",
          &w_t::n_unknown_nonbonded_type_pairs)
        .def_readonly("min_vdw_distance", &w_t::min_vdw_distance)
        .def_readonly("max_vdw_distance", &w_t::max_vdw_distance)
        .def_pickle(nonbonded_sorted_asu_proxies_wrappers())
        ;
    }
  };

  void
  wrap_all()
  {
    using namespace boost::python;
    nonbonded_sorted_asu_proxies_base_wrappers::wrap();
    nonbonded_sorted_asu_proxies_wrappers::wrap();
    def("nonbonded_pairs_excluded", nonbonded_pairs_excluded, (
      arg("sorted_asu_proxies"),
      arg("bond_asu_table"),
      arg("excluded_atoms"),
      arg("groups")));
  }

} // namespace <anonymous>

namespace boost_python {

  void
  wrap_nonbonded_sorted() { wrap_all(); }

}}} // namespace cctbx::geometry_restraints::boost_python
