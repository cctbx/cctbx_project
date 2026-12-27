#include <cctbx/boost_python/flex_fwd.h>
#include <cctbx/geometry_restraints/shared_wrapper_pickle.hpp>

#include <boost/python/def.hpp>
#include <boost/python/class.hpp>
#include <boost/python/args.hpp>
#include <boost/python/dict.hpp>
#include <boost/python/extract.hpp>
#include <boost/python/list.hpp>
#include <boost/python/return_value_policy.hpp>
#include <boost/python/return_internal_reference.hpp>
#include <boost/python/return_by_value.hpp>
#include <scitbx/array_family/boost_python/shared_wrapper.h>
#include <cctbx/geometry_restraints/nonbonded.h>


namespace cctbx { namespace geometry_restraints {
namespace {

  struct nonbonded_params_wrappers : boost::python::pickle_suite
  {
    typedef nonbonded_params w_t;

    static boost::python::tuple
      getinitargs(w_t const& self)
    {
      return boost::python::make_tuple(self.factor_1_4_interactions,
        self.const_shrink_1_4_interactions,
        self.default_distance,
        self.minimum_distance,
        self.const_shrink_donor_acceptor
        );
    }

    static boost::python::dict
    as_dict(nonbonded_radius_table const& table)
    {
      boost::python::dict result;
      for(nonbonded_radius_table::const_iterator
            i=table.begin();i!=table.end();i++) {
        result[i->first] = i->second;
      }
      return result;
    }

    static nonbonded_radius_table
    as_table(boost::python::object const& table)
    {
      nonbonded_radius_table result;
      boost::python::list keys(table);
      for(long i=0;i<boost::python::len(keys);i++) {
        result[boost::python::extract<std::string>(keys[i])()] =
          boost::python::extract<double>(table[keys[i]])();
      }
      return result;
    }

    // a dict, not a tuple: versions without setstate can read it
    static boost::python::dict
    getstate(w_t const& self)
    {
      boost::python::dict distances;
      for(nonbonded_distance_table::const_iterator
            i=self.distance_table.begin();i!=self.distance_table.end();i++) {
        distances[i->first] = as_dict(i->second);
      }
      boost::python::dict result;
      result["distance_table"] = distances;
      result["radius_table"] = as_dict(self.radius_table);
      result["ionic_radius_table"] = as_dict(self.ionic_radius_table);
      result["donor_acceptor_table"] = as_dict(self.donor_acceptor_table);
      return result;
    }

    static void
    setstate(w_t& self, boost::python::dict state)
    {
      boost::python::object distances = state["distance_table"];
      boost::python::list keys(distances);
      for(long i=0;i<boost::python::len(keys);i++) {
        self.distance_table[boost::python::extract<std::string>(keys[i])()] =
          as_table(distances[keys[i]]);
      }
      self.radius_table = as_table(state["radius_table"]);
      self.ionic_radius_table = as_table(state["ionic_radius_table"]);
      self.donor_acceptor_table = as_table(state["donor_acceptor_table"]);
    }

    static void
    wrap()
    {
      using namespace boost::python;
      class_<w_t>("nonbonded_params", no_init)
        .def(init<optional<double, double, double, double, double> >(
            (arg("factor_1_4_interactions")=2/3.,
             arg("const_shrink_1_4_interactions")=0,
             arg("default_distance")=0,
             arg("minimum_distance")=0,
             arg("const_shrink_donor_acceptor")=0)))
        .def("find_max_vdw_distance", &w_t::find_max_vdw_distance,
          (arg("nonbonded_types")))
        .def_readonly("distance_table", &w_t::distance_table)
        .def_readonly("radius_table", &w_t::radius_table)
        .def_readonly("ionic_radius_table", &w_t::ionic_radius_table)
        .def_readonly("donor_acceptor_table", &w_t::donor_acceptor_table)
        .def_readwrite("factor_1_4_interactions",
                  &w_t::factor_1_4_interactions)
        .def_readwrite("const_shrink_1_4_interactions",
                  &w_t::const_shrink_1_4_interactions)
        .def_readwrite("default_distance", &w_t::default_distance)
        .def_readwrite("minimum_distance", &w_t::minimum_distance)
        .def_readwrite("const_shrink_donor_acceptor",
                  &w_t::const_shrink_donor_acceptor)
        .def_pickle(nonbonded_params_wrappers())
      ;
    }
  };

  struct nonbonded_simple_proxy_wrappers : boost::python::pickle_suite
  {
    typedef nonbonded_simple_proxy w_t;

    static boost::python::tuple
      getinitargs(w_t const& self)
    {
      return boost::python::make_tuple(self.i_seqs,
        self.vdw_distance
        );
    }

    static void
    wrap()
    {
      using namespace boost::python;
      typedef return_value_policy<return_by_value> rbv;
      class_<w_t>("nonbonded_simple_proxy", no_init)
        .def(init<af::tiny<unsigned, 2> const&, double>((
          arg("i_seqs"), arg("vdw_distance"))))
        .def(init<af::tiny<unsigned, 2> const&, sgtbx::rt_mx const&, double>((
          arg("i_seqs"), arg("rt_mx_ji"), arg("vdw_distance"))))
        .add_property("i_seqs", make_getter(&w_t::i_seqs, rbv()))
        .add_property("rt_mx_ji", make_getter(&w_t::rt_mx_ji, rbv()))
        .def_readwrite("vdw_distance", &w_t::vdw_distance)
        .def_pickle(nonbonded_simple_proxy_wrappers())
      ;
      {
        typedef return_internal_reference<> rir;
        typedef scitbx::af::boost_python::shared_wrapper<nonbonded_simple_proxy, rir> shared_w_t;
        shared_w_t::wrap("shared_nonbonded_simple_proxy")
        .def_pickle(shared_wrapper_pickle_suite< shared_w_t::w_t >())
        ;
      }
    }
  };

  struct nonbonded_asu_proxy_wrappers : boost::python::pickle_suite
  {
    typedef nonbonded_asu_proxy w_t;

    static boost::python::tuple
      getinitargs(w_t const& self)
    {
      return boost::python::make_tuple(self.init_pair,
        self.vdw_distance
        );
    }

    static void
    wrap()
    {
      using namespace boost::python;
      class_<w_t, bases<asu_mapping_index_pair> >(
            "nonbonded_asu_proxy", no_init)
        .def(init<asu_mapping_index_pair const&, double>(
          (arg("pair"), arg("vdw_distance"))))
        .def_readwrite("vdw_distance", &w_t::vdw_distance)
        .def_pickle(nonbonded_asu_proxy_wrappers())
      ;
      {
        typedef return_internal_reference<> rir;
        typedef scitbx::af::boost_python::shared_wrapper<nonbonded_asu_proxy, rir> shared_w_t;
        shared_w_t::wrap(
          "shared_nonbonded_asu_proxy")
        .def_pickle(shared_wrapper_pickle_suite< shared_w_t::w_t >())
        ;
      }
    }
  };

  struct prolsq_repulsion_function_wrappers : boost::python::pickle_suite
  {
    typedef prolsq_repulsion_function w_t;

    static boost::python::tuple
      getinitargs(w_t const& self)
    {
      return boost::python::make_tuple(self.c_rep,
        self.k_rep,
        self.irexp,
        self.rexp
        );
    }

    static void
    wrap()
    {
      using namespace boost::python;
      class_<w_t>("prolsq_repulsion_function", no_init)
        .def(init<optional<double, double, double, double> >(
          (arg("c_rep")=16,
           arg("k_rep")=1,
           arg("irexp")=1,
           arg("rexp")=4)))
        .def_readonly("c_rep", &w_t::c_rep)
        .def_readonly("k_rep", &w_t::k_rep)
        .def_readonly("irexp", &w_t::irexp)
        .def_readonly("rexp", &w_t::rexp)
        .def("residual",
          (double (w_t::*)(double, double) const) &w_t::residual,
            (arg("vdw_distance"), arg("delta")))
        .def_pickle(prolsq_repulsion_function_wrappers())
      ;
    }
  };

  struct inverse_power_repulsion_function_wrappers : boost::python::pickle_suite
  {
    typedef inverse_power_repulsion_function w_t;

    static boost::python::tuple
      getinitargs(w_t const& self)
    {
      return boost::python::make_tuple(self.nonbonded_distance_cutoff,
        self.k_rep,
        self.irexp
        );
    }

    static void
    wrap()
    {
      using namespace boost::python;
      class_<w_t>("inverse_power_repulsion_function", no_init)
        .def(init<double, optional<double, double> >(
          (arg("nonbonded_distance_cutoff"),
           arg("k_rep")=1,
           arg("irexp")=1)))
        .def_readonly("nonbonded_distance_cutoff",
                 &w_t::nonbonded_distance_cutoff)
        .def_readonly("k_rep", &w_t::k_rep)
        .def_readonly("irexp", &w_t::irexp)
        .def("residual",
          (double (w_t::*)(double, double) const) &w_t::residual,
            (arg("vdw_distance"), arg("delta")))
        .def_pickle(prolsq_repulsion_function_wrappers())
      ;
    }
  };

  struct cos_repulsion_function_wrappers : boost::python::pickle_suite
  {
    typedef cos_repulsion_function w_t;

    static boost::python::tuple
      getinitargs(w_t const& self)
    {
      return boost::python::make_tuple(self.max_residual,
        self.exponent
        );
    }

    static void
    wrap()
    {
      using namespace boost::python;
      class_<w_t>("cos_repulsion_function", no_init)
        .def(init<double, optional<double> >(
          (arg("max_residual"),
           arg("exponent")=1)))
        .def_readonly("max_residual", &w_t::max_residual)
        .def_readonly("exponent", &w_t::exponent)
        .def("residual",
          (double (w_t::*)(double, double) const) &w_t::residual,
            (arg("vdw_distance"), arg("delta")))
        .def_pickle(cos_repulsion_function_wrappers())
      ;
    }
  };

  struct gaussian_repulsion_function_wrappers : boost::python::pickle_suite
  {
    typedef gaussian_repulsion_function w_t;

    static boost::python::tuple
      getinitargs(w_t const& self)
    {
      return boost::python::make_tuple(self.max_residual,
        self.norm_height_at_vdw_distance()
        );
    }

    static void
    wrap()
    {
      using namespace boost::python;
      class_<w_t>("gaussian_repulsion_function", no_init)
        .def(init<double, optional<double> >(
          (arg("max_residual"),
           arg("norm_height_at_vdw_distance")=0.1)))
        .def_readonly("max_residual", &w_t::max_residual)
        .def("norm_height_at_vdw_distance", &w_t::norm_height_at_vdw_distance)
        .def("residual",
          (double (w_t::*)(double, double) const) &w_t::residual,
            (arg("vdw_distance"), arg("delta")))
        .def_pickle(gaussian_repulsion_function_wrappers())
      ;
    }
  };

  template <typename NonbondedFunction>
  struct nonbonded_wrappers : boost::python::pickle_suite
  {
    typedef nonbonded<NonbondedFunction> w_t;

    static boost::python::tuple
      getinitargs(w_t const& self)
    {
      return boost::python::make_tuple(self.sites,
        self.vdw_distance,
        self.function
        );
    }

    static void
    wrap(const char* python_name)
    {
      using namespace boost::python;
      typedef return_value_policy<return_by_value> rbv;
      class_<w_t>(python_name, no_init)
        .def(init<af::tiny<scitbx::vec3<double>, 2> const&,
                  double,
                  NonbondedFunction const&>(
          (arg("sites"), arg("vdw_distance"), arg("function"))))
        .def(init<af::const_ref<scitbx::vec3<double> > const&,
                  nonbonded_simple_proxy const&,
                  NonbondedFunction const&>(
          (arg("sites_cart"), arg("proxy"), arg("function"))))
        .def(init<af::const_ref<scitbx::vec3<double> > const&,
                  asu_mappings const&,
                  nonbonded_asu_proxy const&,
                  NonbondedFunction const&>(
          (arg("sites_cart"), arg("asu_mappings"), arg("proxy"),
           arg("function"))))
        .add_property("sites", make_getter(&w_t::sites, rbv()))
        .def_readonly("vdw_distance", &w_t::vdw_distance)
        .def_readonly("function", &w_t::function)
        .add_property("diff_vec", make_getter(&w_t::diff_vec, rbv()))
        .def_readonly("delta", &w_t::delta)
        .def("residual", &w_t::residual)
        .def("gradients", &w_t::gradients)
        .def_pickle(nonbonded_wrappers())
      ;
    }
  };

  template <typename NonbondedFunction>
  void
  wrap_functions(scitbx::type_holder<NonbondedFunction> const&)
  {
    using boost::python::def;
    using boost::python::arg;
    def("nonbonded_deltas",
      (af::shared<double>(*)(
        af::const_ref<scitbx::vec3<double> > const&,
        af::const_ref<nonbonded_simple_proxy> const&)) nonbonded_deltas,
      (arg("sites_cart"), arg("proxies")));
    def("nonbonded_residuals",
      (af::shared<double>(*)(
        af::const_ref<scitbx::vec3<double> > const&,
        af::const_ref<nonbonded_simple_proxy> const&,
        NonbondedFunction const& function)) nonbonded_residuals,
      (arg("sites_cart"), arg("proxies"), arg("function")));
    def("nonbonded_residual_sum",
      (double(*)(
        af::const_ref<scitbx::vec3<double> > const&,
        af::const_ref<nonbonded_simple_proxy> const&,
        af::ref<scitbx::vec3<double> > const&,
        NonbondedFunction const& function)) nonbonded_residual_sum,
      (arg("sites_cart"), arg("proxies"), arg("gradient_array"),
       arg("function")));
    def("nonbonded_deltas",
      (af::shared<double>(*)(
        af::const_ref<scitbx::vec3<double> > const&,
        nonbonded_sorted_asu_proxies_base const&)) nonbonded_deltas,
      (arg("sites_cart"), arg("sorted_asu_proxies")));
    def("nonbonded_residuals",
      (af::shared<double>(*)(
        af::const_ref<scitbx::vec3<double> > const&,
        nonbonded_sorted_asu_proxies_base const&,
        NonbondedFunction const& function)) nonbonded_residuals,
      (arg("sites_cart"), arg("sorted_asu_proxies"), arg("function")));
    def("nonbonded_residual_sum",
      (double(*)(
        af::const_ref<scitbx::vec3<double> > const&,
        nonbonded_sorted_asu_proxies_base const&,
        af::ref<scitbx::vec3<double> > const&,
        NonbondedFunction const&,
        bool)) nonbonded_residual_sum, (
          arg("sites_cart"),
          arg("sorted_asu_proxies"),
          arg("gradient_array"),
          arg("function"),
          arg("disable_cache")=false));
  }

  void
  wrap_all()
  {
    nonbonded_params_wrappers::wrap();
    nonbonded_simple_proxy_wrappers::wrap();
    nonbonded_asu_proxy_wrappers::wrap();
    prolsq_repulsion_function_wrappers::wrap();
    inverse_power_repulsion_function_wrappers::wrap();
    cos_repulsion_function_wrappers::wrap();
    gaussian_repulsion_function_wrappers::wrap();
    nonbonded_wrappers<prolsq_repulsion_function>::wrap(
      "nonbonded_prolsq");
    nonbonded_wrappers<inverse_power_repulsion_function>::wrap(
      "nonbonded_inverse_power");
    nonbonded_wrappers<cos_repulsion_function>::wrap(
      "nonbonded_cos");
    nonbonded_wrappers<gaussian_repulsion_function>::wrap(
      "nonbonded_gaussian");
    wrap_functions(scitbx::type_holder<prolsq_repulsion_function>());
    wrap_functions(scitbx::type_holder<inverse_power_repulsion_function>());
    wrap_functions(scitbx::type_holder<cos_repulsion_function>());
    wrap_functions(scitbx::type_holder<gaussian_repulsion_function>());
  }

} // namespace <anonymous>

namespace boost_python {

  void
  wrap_nonbonded() { wrap_all(); }

}}} // namespace cctbx::geometry_restraints::boost_python
