#include <cctbx/boost_python/flex_fwd.h>

#include <boost/python/class.hpp>
#include <boost/python/def.hpp>
#include <boost/python/args.hpp>
#include <boost/python/return_by_value.hpp>
#include <boost/python/return_value_policy.hpp>
#include <iotbx/pdb/mmcif_writer.h>

namespace iotbx { namespace pdb { namespace boost_python {

  void wrap_mmcif_writer()
  {
    using namespace boost::python;
    // The members are af::shared<std::string> (and the memory ids
    // af::shared<std::size_t>), passed by value through the shared <->
    // flex.std_string (flex.size_t) converters (same storage), as
    // atom_site_columns in mmcif_hierarchy_bpl.cpp.
    typedef return_value_policy<return_by_value> rbv;
#define IOTBX_PDB_MMCIF_COLUMN(name) \
      .add_property(#name, \
        make_getter(&w_t::name, rbv()), make_setter(&w_t::name))
    {
      typedef mmcif::atom_site_labels w_t;
      class_<w_t>("atom_site_labels")
        IOTBX_PDB_MMCIF_COLUMN(chain_auth_asym_id)
        IOTBX_PDB_MMCIF_COLUMN(rg_label_asym_id)
        IOTBX_PDB_MMCIF_COLUMN(rg_auth_seq_id)
        IOTBX_PDB_MMCIF_COLUMN(ag_label_seq_id)
      ;
    }
    {
      typedef mmcif::hierarchy_label_ids w_t;
      class_<w_t>("hierarchy_label_ids",
        "The memory_id() and label of every residue group and atom group,"
        " in hierarchy order over all models: the lookups of the getters"
        " get_label_asym_id and get_label_seq_id of"
        " iotbx.pdb.hierarchy.root.")
        IOTBX_PDB_MMCIF_COLUMN(rg_memory_id)
        IOTBX_PDB_MMCIF_COLUMN(ag_memory_id)
        IOTBX_PDB_MMCIF_COLUMN(rg_label_asym_id)
        IOTBX_PDB_MMCIF_COLUMN(ag_label_seq_id)
      ;
    }
    {
      typedef mmcif::atom_site_output w_t;
      class_<w_t>("atom_site_output")
        IOTBX_PDB_MMCIF_COLUMN(group_pdb)
        IOTBX_PDB_MMCIF_COLUMN(id)
        IOTBX_PDB_MMCIF_COLUMN(label_atom_id)
        IOTBX_PDB_MMCIF_COLUMN(auth_atom_id)
        IOTBX_PDB_MMCIF_COLUMN(label_alt_id)
        IOTBX_PDB_MMCIF_COLUMN(label_comp_id)
        IOTBX_PDB_MMCIF_COLUMN(auth_asym_id)
        IOTBX_PDB_MMCIF_COLUMN(auth_seq_id)
        IOTBX_PDB_MMCIF_COLUMN(ins_code)
        IOTBX_PDB_MMCIF_COLUMN(cartn_x)
        IOTBX_PDB_MMCIF_COLUMN(cartn_y)
        IOTBX_PDB_MMCIF_COLUMN(cartn_z)
        IOTBX_PDB_MMCIF_COLUMN(occupancy)
        IOTBX_PDB_MMCIF_COLUMN(b_iso)
        IOTBX_PDB_MMCIF_COLUMN(type_symbol)
        IOTBX_PDB_MMCIF_COLUMN(formal_charge)
        IOTBX_PDB_MMCIF_COLUMN(fp)
        IOTBX_PDB_MMCIF_COLUMN(fdp)
        IOTBX_PDB_MMCIF_COLUMN(resolution)
        IOTBX_PDB_MMCIF_COLUMN(label_asym_id)
        IOTBX_PDB_MMCIF_COLUMN(label_entity_id)
        IOTBX_PDB_MMCIF_COLUMN(label_seq_id)
        IOTBX_PDB_MMCIF_COLUMN(model_num)
        IOTBX_PDB_MMCIF_COLUMN(auth_segid)
        IOTBX_PDB_MMCIF_COLUMN(auth_break)
        IOTBX_PDB_MMCIF_COLUMN(aniso_id)
        IOTBX_PDB_MMCIF_COLUMN(aniso_auth_atom_id)
        IOTBX_PDB_MMCIF_COLUMN(aniso_label_alt_id)
        IOTBX_PDB_MMCIF_COLUMN(aniso_auth_comp_id)
        IOTBX_PDB_MMCIF_COLUMN(aniso_auth_asym_id)
        IOTBX_PDB_MMCIF_COLUMN(aniso_auth_seq_id)
        IOTBX_PDB_MMCIF_COLUMN(aniso_ins_code)
        IOTBX_PDB_MMCIF_COLUMN(aniso_u11)
        IOTBX_PDB_MMCIF_COLUMN(aniso_u22)
        IOTBX_PDB_MMCIF_COLUMN(aniso_u33)
        IOTBX_PDB_MMCIF_COLUMN(aniso_u12)
        IOTBX_PDB_MMCIF_COLUMN(aniso_u13)
        IOTBX_PDB_MMCIF_COLUMN(aniso_u23)
        IOTBX_PDB_MMCIF_COLUMN(chem_comp_ids)
        IOTBX_PDB_MMCIF_COLUMN(struct_asym_ids)
      ;
    }
#undef IOTBX_PDB_MMCIF_COLUMN
    def("label_ids_from_hierarchy",
      mmcif::label_ids_from_hierarchy, (
        arg("root")),
      "The label_asym_id and label_seq_id of the whole hierarchy, as a"
      " hierarchy_label_ids. Raises IndexError for a residue group without"
      " atom groups and for a label_asym_id past the last one.");
    def("auth_asym_id_from_chain",
      mmcif::auth_asym_id_from_chain, (
        arg("chain"),
        arg("segid_as_auth_segid")),
      "The chain id, or the stripped segid of the chain's first atom when it"
      " is longer and segid_as_auth_segid is False (IndexError for a chain"
      " without atoms). '' for a blank chain, in which case the"
      " label_asym_id of the chain's first residue group is the"
      " auth_asym_id (root.get_auth_asym_id does that).");
    def("auth_seq_id_from_residue_group",
      mmcif::auth_seq_id_from_residue_group, (
        arg("residue_group")),
      "The stripped residue number, hybrid-36 decoded when it has four"
      " characters. Raises ValueError when such a number is not hybrid-36.");
    def("_label_asym_id_from_index",
      mmcif::label_asym_id_from_index, (
        arg("index"),
        arg("maximum_length")=4));
    def("atom_site_labels_from_hierarchy",
      mmcif::atom_site_labels_from_hierarchy, (
        arg("root"),
        arg("segid_as_auth_segid")),
      "The label values of root.as_cif_block, as an atom_site_labels. Raises"
      " what the getters of iotbx.pdb.hierarchy.root raise when called in"
      " hierarchy order.");
    def("atom_site_columns_from_hierarchy",
      mmcif::atom_site_columns_from_hierarchy, (
        arg("root"),
        arg("labels"),
        arg("coordinate_precision"),
        arg("occupancy_precision"),
        arg("b_iso_precision"),
        arg("u_aniso_precision"),
        arg("resolution_precision"),
        arg("segid_as_auth_segid"),
        arg("output_break_records")));
  }

}}} // namespace iotbx::pdb::boost_python
