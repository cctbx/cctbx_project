#ifndef IOTBX_PDB_MMCIF_WRITER_H
#define IOTBX_PDB_MMCIF_WRITER_H

#include <iotbx/pdb/hierarchy.h>
#include <scitbx/array_family/shared.h>
#include <string>

namespace iotbx { namespace pdb { namespace mmcif {

  namespace af = scitbx::af;

  //! The label values of the mmCIF writer.
  /*! One value per chain, residue group or atom group, over all models in
      hierarchy order.
   */
  struct atom_site_labels
  {
    af::shared<std::string>
      chain_auth_asym_id, rg_label_asym_id, rg_auth_seq_id, ag_label_seq_id;
  };

  //! memory_id() and label of every residue group and atom group.
  /*! In hierarchy order, over all models: the lookups of the getters
      get_label_asym_id and get_label_seq_id of iotbx.pdb.hierarchy.root.
   */
  struct hierarchy_label_ids
  {
    af::shared<std::size_t> rg_memory_id, ag_memory_id;
    af::shared<std::string> rg_label_asym_id, ag_label_seq_id;
  };

  //! The label_asym_id and label_seq_id of the whole hierarchy.
  /*! Throws std::out_of_range for a residue group without atom groups and
      for a label_asym_id past the last one.
   */
  hierarchy_label_ids
  label_ids_from_hierarchy(hierarchy::root const& root);

  //! The chain id, or the stripped segid of the chain's first atom.
  /*! The segid when it is longer and segid_as_auth_segid is false
      (std::out_of_range without atoms); "" when blank, for the caller to
      take the label_asym_id of the chain's first residue group.
   */
  std::string
  auth_asym_id_from_chain(
    hierarchy::chain const& chain, bool segid_as_auth_segid);

  //! The auth_seq_id of a residue group.
  /*! The stripped residue number, hybrid-36 decoded when it has four
      characters; std::invalid_argument when such a number is not hybrid-36.
   */
  std::string
  auth_seq_id_from_residue_group(
    hierarchy::residue_group const& residue_group);

  //! The label_asym_id at a position in the order A..Z, AA..ZZ, AAA..
  /*! Throws std::out_of_range past the last id of maximum_length letters. */
  std::string
  label_asym_id_from_index(std::size_t index, unsigned maximum_length=4);

  //! The label values of the mmCIF writer, resolved from the hierarchy.
  /*! From the functions above, with the exception types of the getters of
      iotbx.pdb.hierarchy.root called in hierarchy order. Text that is not
      valid UTF-8 is passed on, not rejected.
   */
  atom_site_labels
  atom_site_labels_from_hierarchy(
    hierarchy::root const& root,
    bool segid_as_auth_segid);

  //! The _atom_site and _atom_site_anisotrop columns of a hierarchy.
  /*! The _atom_site members have one value per atom; auth_segid and
      auth_break are empty when not requested. The aniso members have one
      value per atom with U. chem_comp_ids are the residue names, sorted,
      each once; struct_asym_ids the label_asym_ids in order of first
      appearance.
   */
  struct atom_site_output
  {
    af::shared<std::string>
      group_pdb, id, label_atom_id, auth_atom_id, label_alt_id,
      label_comp_id, auth_asym_id, auth_seq_id, ins_code,
      cartn_x, cartn_y, cartn_z, occupancy, b_iso, type_symbol,
      formal_charge, fp, fdp, resolution, label_asym_id, label_entity_id,
      label_seq_id, model_num, auth_segid, auth_break;
    af::shared<std::string>
      aniso_id, aniso_auth_atom_id, aniso_label_alt_id, aniso_auth_comp_id,
      aniso_auth_asym_id, aniso_auth_seq_id, aniso_ins_code,
      aniso_u11, aniso_u22, aniso_u33, aniso_u12, aniso_u13, aniso_u23;
    af::shared<std::string> chem_comp_ids, struct_asym_ids;
  };

  //! The columns of root.as_cif_block, in one pass over the atoms.
  /*! A port of the atom loop of iotbx.pdb.hierarchy.root.
      _as_cif_block_python, which stays as the reference of
      iotbx/regression/tst_mmcif_writer_cpp.py: every value is the same
      string. The caller resolves the per-chain and per-residue values
      (labels, from atom_site_labels_from_hierarchy) and whether the
      hierarchy has break records (output_break_records is used as given).

      One difference: label_alt_id is the altloc of the atom group that
      holds the atom; the reference read the altloc of atom.parent(). The
      two differ when parent() is another atom group or none: atoms added
      with atom_group::append_atom_with_other_parent, the atoms of a
      select() without copy_atoms, whose parents are the original's atom
      groups, and the atoms such a selection shares with its original after
      remove_alt_confs() or remove_hd() on either. Where the reference
      raised AttributeError for a missing parent, this writes the value.

      Text is stripped as Python's str.strip() strips it: the ASCII blanks
      and the Unicode ones, as UTF-8. A double is written as Python's
      "%.<precision>f" % value writes it: snprintf, with "nan", "inf" and
      "-inf" for the values that are not finite, and '.' as the decimal
      point whatever the C locale. On an x86 build with -ffast-math, the
      test of fp and fdp against zero takes a NaN for zero, so an atom
      whose other value is 0 or NaN gets "." in both columns. No CI job
      that runs the iotbx tests, and no released build, uses that flag.
      Throws std::invalid_argument when a
      labels array does not have one value per chain, residue group or
      atom group, when a value is written with a negative precision, and
      when a serial is not a hybrid-36 number in a single-model hierarchy.
   */
  atom_site_output
  atom_site_columns_from_hierarchy(
    hierarchy::root const& root,
    atom_site_labels const& labels,
    int coordinate_precision,
    int occupancy_precision,
    int b_iso_precision,
    int u_aniso_precision,
    int resolution_precision,
    bool segid_as_auth_segid,
    bool output_break_records);

}}} // namespace iotbx::pdb::mmcif

#endif // IOTBX_PDB_MMCIF_WRITER_H
