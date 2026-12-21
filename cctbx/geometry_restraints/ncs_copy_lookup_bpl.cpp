#include <cctbx/boost_python/flex_fwd.h>

#include <boost/python/class.hpp>
#include <boost/python/args.hpp>
#include <boost/python/list.hpp>
#include <boost/python/tuple.hpp>
#include <boost/python/str.hpp>
#include <boost/python/extract.hpp>
#include <boost/python/exception_translator.hpp>
#include <cctbx/geometry_restraints/ncs_copy_lookup.h>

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
        one_copy.append(detail::checked_element(
          found->copy_iselections[i], positions[k]));
      }
      result.append(one_copy);
    }
    return result;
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
  }

} // namespace <anonymous>

namespace boost_python {

  void
  wrap_ncs_copy_lookup() { wrap_all(); }

}}} // namespace cctbx::geometry_restraints::boost_python
