"""Tests for mmtbx.kinemage.validation"""

from __future__ import absolute_import, division, print_function
import os

# Small PDB with a short helix (3 residues), enough for backbone connections
# and basic validation
pdb_str = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
ATOM      1  N   ALA A   1       1.000   1.000   1.000  1.00 10.00           N
ATOM      2  CA  ALA A   1       2.458   1.000   1.000  1.00 10.00           C
ATOM      3  C   ALA A   1       3.009   2.425   1.000  1.00 10.00           C
ATOM      4  O   ALA A   1       2.249   3.390   1.000  1.00 10.00           O
ATOM      5  CB  ALA A   1       2.982   0.231   2.207  1.00 10.00           C
ATOM      6  N   ALA A   2       4.316   2.498   1.000  1.00 10.00           N
ATOM      7  CA  ALA A   2       4.988   3.798   1.000  1.00 10.00           C
ATOM      8  C   ALA A   2       6.504   3.664   1.000  1.00 10.00           C
ATOM      9  O   ALA A   2       7.054   2.562   1.000  1.00 10.00           O
ATOM     10  CB  ALA A   2       4.538   4.637   2.196  1.00 10.00           C
ATOM     11  N   ALA A   3       7.142   4.835   1.000  1.00 10.00           N
ATOM     12  CA  ALA A   3       8.598   4.893   1.000  1.00 10.00           C
ATOM     13  C   ALA A   3       9.108   6.330   1.000  1.00 10.00           C
ATOM     14  O   ALA A   3       8.330   7.286   1.000  1.00 10.00           O
ATOM     15  CB  ALA A   3       9.137   4.148   2.215  1.00 10.00           C
END
"""

# PDB with altlocs to test the altloc bug fix (line 650 in original)
pdb_altloc_str = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
ATOM      1  N   ALA A   1       1.000   1.000   1.000  1.00 10.00           N
ATOM      2  CA  ALA A   1       2.458   1.000   1.000  1.00 10.00           C
ATOM      3  C   ALA A   1       3.009   2.425   1.000  1.00 10.00           C
ATOM      4  O   ALA A   1       2.249   3.390   1.000  1.00 10.00           O
ATOM      5  CB AALA A   1       2.982   0.231   2.207  0.60 10.00           C
ATOM      6  CB BALA A   1       2.800   0.400   2.100  0.40 10.00           C
END
"""


# Ala plus a ligand no dictionary knows (ZZX), with an explicit H, for the
# probe dots fallback and user-restraints tests
pdb_unknown_ligand_str = pdb_str.replace("END\n", """\
HETATM   16  C1  ZZX A 200       5.000   5.000  10.000  1.00 10.00           C
HETATM   17  O1  ZZX A 200       6.430   5.000  10.000  1.00 10.00           O
HETATM   18  HO1 ZZX A 200       6.700   5.800  10.000  1.00 10.00           H
END
""")

zzx_cif_str = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
ZZX ZZX 'test ligand' ligand 3 2 .
data_comp_ZZX
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.partial_charge
ZZX C1  C CH3  0
ZZX O1  O OH1  0
ZZX HO1 H HOH1 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
ZZX C1 O1  single 1.430 0.020
ZZX O1 HO1 single 0.840 0.020
loop_
_chem_comp_angle.comp_id
_chem_comp_angle.atom_id_1
_chem_comp_angle.atom_id_2
_chem_comp_angle.atom_id_3
_chem_comp_angle.value_angle
_chem_comp_angle.value_angle_esd
ZZX C1 O1 HO1 109.0 3.0
"""


# PDB with hets (SO4 ligand), ions (ZN), waters (HOH + WAT),
# and a single-atom SO4 (like in 1nxb) to test het/ion/water handling
pdb_het_str = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   ALA A   1       1.000   1.000   1.000  1.00 10.00           N
ATOM      2  CA  ALA A   1       2.458   1.000   1.000  1.00 10.00           C
ATOM      3  C   ALA A   1       3.009   2.425   1.000  1.00 10.00           C
ATOM      4  O   ALA A   1       2.249   3.390   1.000  1.00 10.00           O
ATOM      5  CB  ALA A   1       2.982   0.231   2.207  1.00 10.00           C
HETATM    6 ZN    ZN A 100      10.000  10.000  10.000  1.00 15.00          ZN
HETATM    7  S   SO4 A 200      15.000  15.000  15.000  1.00 20.00           S
HETATM    8  O1  SO4 A 200      16.200  15.500  15.200  1.00 20.00           O
HETATM    9  O2  SO4 A 200      14.200  16.000  15.500  1.00 20.00           O
HETATM   10  O3  SO4 A 200      14.800  13.800  15.800  1.00 20.00           O
HETATM   11  O4  SO4 A 200      15.300  15.200  13.600  1.00 20.00           O
HETATM   12  O   HOH A 301      20.000  20.000  20.000  1.00 25.00           O
HETATM   13  O   WAT A 302      22.000  22.000  22.000  1.00 25.00           O
HETATM   14  S   SO4 A 400      25.000  25.000  25.000  1.00 20.00           S
END
"""


def exercise_build_kinemage():
  """Test that _build_kinemage produces valid kinemage output with expected
  sections."""
  from mmtbx.kinemage.validation import (
    build_name_hash, _build_bond_hash, _build_kinemage)
  from mmtbx.monomer_library import pdb_interpretation
  from mmtbx import monomer_library
  from cctbx import geometry_restraints
  from mmtbx.validation.rotalyze import rotalyze
  from mmtbx.validation.ramalyze import ramalyze
  from mmtbx.validation.cbetadev import cbetadev
  from mmtbx.validation.restraints import combined as restraints_combined
  from iotbx import pdb

  pdb_io = pdb.input(source_info=None, lines=pdb_str)
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  processed_pdb_file = pdb_interpretation.process(
    mon_lib_srv=mon_lib_srv,
    ener_lib=ener_lib,
    pdb_inp=pdb_io,
    substitute_non_crystallographic_unit_cell_if_necessary=True)

  hierarchy = processed_pdb_file.all_chain_proxies.pdb_hierarchy
  sites_cart = processed_pdb_file.all_chain_proxies.sites_cart
  geometry = processed_pdb_file.geometry_restraints_manager()
  xray_structure = processed_pdb_file.xray_structure()
  i_seq_name_hash = build_name_hash(pdb_hierarchy=hierarchy)
  flags = geometry_restraints.flags.flags(default=True)
  pair_proxies = geometry.pair_proxies(flags=flags, sites_cart=sites_cart)
  bond_proxies = pair_proxies.bond_proxies
  quick_bond_hash = _build_bond_hash(bond_proxies, i_seq_name_hash)

  rot_outliers = rotalyze(pdb_hierarchy=hierarchy, outliers_only=True)
  cb = cbetadev(pdb_hierarchy=hierarchy, outliers_only=True)
  rama = ramalyze(pdb_hierarchy=hierarchy, outliers_only=True)
  restraints_result = restraints_combined(
    pdb_hierarchy=hierarchy,
    xray_structure=xray_structure,
    geometry_restraints_manager=geometry,
    ignore_hd=True,
    outliers_only=True)

  kin_out = _build_kinemage(
    hierarchy=hierarchy,
    bond_hash=quick_bond_hash,
    i_seq_name_hash=i_seq_name_hash,
    pdbID="test",
    rot_outliers=rot_outliers,
    rama_result=rama,
    cb_result=cb,
    restraints_result=restraints_result,
    keep_hydrogens=False)

  # Check that critical kinemage sections are present
  assert "@kinemage 1" in kin_out, "Missing @kinemage header"
  assert "@group {test}" in kin_out, "Missing @group"
  assert "@subgroup" in kin_out, "Missing @subgroup"
  assert "@vectorlist {mc}" in kin_out, "Missing mainchain vectorlist"
  assert "master= {mainchain}" in kin_out, "Missing mainchain master"
  assert "@vectorlist {Calphas}" in kin_out, "Missing Calphas vectorlist"
  # Check that output is a string (not accidentally iterating chars)
  assert isinstance(kin_out, str)
  print("  exercise_build_kinemage: OK")


def exercise_altloc_handling():
  """Test that the altloc assignment bug (== vs =) is fixed by verifying
  that altloc PDB files produce valid kinemage output without errors."""
  from mmtbx.kinemage.validation import (
    build_name_hash, _build_bond_hash, get_kin_lots)
  from mmtbx.monomer_library import pdb_interpretation
  from mmtbx import monomer_library
  from cctbx import geometry_restraints
  from iotbx import pdb

  pdb_io = pdb.input(source_info=None, lines=pdb_altloc_str)
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  processed_pdb_file = pdb_interpretation.process(
    mon_lib_srv=mon_lib_srv,
    ener_lib=ener_lib,
    pdb_inp=pdb_io,
    substitute_non_crystallographic_unit_cell_if_necessary=True)

  hierarchy = processed_pdb_file.all_chain_proxies.pdb_hierarchy
  sites_cart = processed_pdb_file.all_chain_proxies.sites_cart
  geometry = processed_pdb_file.geometry_restraints_manager()
  i_seq_name_hash = build_name_hash(pdb_hierarchy=hierarchy)
  flags = geometry_restraints.flags.flags(default=True)
  pair_proxies = geometry.pair_proxies(flags=flags, sites_cart=sites_cart)
  bond_proxies = pair_proxies.bond_proxies
  quick_bond_hash = _build_bond_hash(bond_proxies, i_seq_name_hash)

  for model in hierarchy.models():
    for chain in model.chains():
      kin_out = get_kin_lots(
        chain=chain,
        bond_hash=quick_bond_hash,
        i_seq_name_hash=i_seq_name_hash,
        pdbID="altloc_test",
        index=0)
      # Should produce output without errors
      assert isinstance(kin_out, str)
      # With altlocs, we should see altloc controls if present
      assert len(kin_out) > 0, "Empty kinemage output for altloc PDB"
  print("  exercise_altloc_handling: OK")


def exercise_make_multikin():
  """Test the make_multikin entry point end-to-end."""
  from mmtbx.kinemage.validation import make_multikin
  from mmtbx.monomer_library import pdb_interpretation
  from mmtbx import monomer_library
  from iotbx import pdb
  import tempfile

  pdb_io = pdb.input(source_info=None, lines=pdb_str)
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  processed_pdb_file = pdb_interpretation.process(
    mon_lib_srv=mon_lib_srv,
    ener_lib=ener_lib,
    pdb_inp=pdb_io,
    substitute_non_crystallographic_unit_cell_if_necessary=True)

  outfile = tempfile.mktemp(suffix='.kin')
  try:
    result = make_multikin(
      f=outfile,
      processed_pdb_file=processed_pdb_file,
      pdbID="test_kin",
      keep_hydrogens=True)
    assert os.path.exists(result), "Output file not created"
    with open(result, 'r') as f:
      content = f.read()
    assert "@kinemage 1" in content, "Missing kinemage header in output file"
    assert "@group {test_kin}" in content, "Missing group in output file"
    assert len(content) > 100, "Output file too small"
  finally:
    if os.path.exists(outfile):
      os.remove(outfile)
  print("  exercise_make_multikin: OK")


def exercise_build_kinemage_from_model():
  """Test the high-level build_kinemage_from_model helper with an
  mmtbx.model.manager input (no explicit hydrogens)."""
  from mmtbx.kinemage.validation import build_kinemage_from_model
  import mmtbx.model
  from iotbx import pdb

  pdb_io = pdb.input(source_info=None, lines=pdb_str)
  model = mmtbx.model.manager(model_input=pdb_io)

  # probe_dots_kin="" skips the (expensive) probe2 call — we just want to
  # exercise the hash/bond/validator plumbing here.
  kin_out = build_kinemage_from_model(
      model=model, pdbID="model_test", probe_dots_kin="")

  assert "@kinemage 1" in kin_out, "Missing @kinemage header"
  assert "@group {model_test}" in kin_out, "Missing @group"
  assert "@subgroup" in kin_out, "Missing @subgroup"
  assert "@vectorlist {mc}" in kin_out, "Missing mainchain vectorlist"
  assert "master= {mainchain}" in kin_out, "Missing mainchain master"
  assert "@vectorlist {Calphas}" in kin_out, "Missing Calphas vectorlist"
  # Probe dots were suppressed — should not contain probe master
  assert "master= {dots}" not in kin_out, \
      "probe_dots_kin='' should suppress probe dots"
  assert isinstance(kin_out, str)
  print("  exercise_build_kinemage_from_model: OK")


def exercise_build_kinemage_from_model_with_hydrogens():
  """Test that build_kinemage_from_model renders H sticks when the model has
  hydrogens placed. This regression-guards the bug where the non-H hierarchy
  was fed into _build_kinemage and no H were ever drawn."""
  from mmtbx.kinemage.validation import build_kinemage_from_model
  from mmtbx.hydrogens import reduce_hydrogen
  import mmtbx.model
  from iotbx import pdb

  pdb_io = pdb.input(source_info=None, lines=pdb_str)
  model = mmtbx.model.manager(model_input=pdb_io)

  # Place hydrogens with reduce2 so the hierarchy carries H atoms.
  reduce_add_h_obj = reduce_hydrogen.place_hydrogens(
      model=model,
      use_neutron_distances=False,
      n_terminal_charge="residue_one",
      exclude_water=True,
      stop_for_unknowns=False,
      keep_existing_H=False)
  reduce_add_h_obj.run()
  hmodel = reduce_add_h_obj.get_model()

  # Confirm the H model actually has H atoms before testing the kinemage side.
  n_h = sum(1 for atom in hmodel.get_hierarchy().atoms()
            if atom.element.strip() in ("H", "D"))
  assert n_h > 0, \
      "Test setup error: reduce2 did not add hydrogens to the model"

  kin_out = build_kinemage_from_model(
      model=hmodel, pdbID="hmodel_test", probe_dots_kin="")

  # With H in the hierarchy and bond_hash, _build_kinemage should emit
  # H vectorlists via get_kin_lots -> _draw_residue_bonds.
  has_mc_h = "@vectorlist {mc H}" in kin_out
  has_sc_h = "@vectorlist {sc H}" in kin_out
  assert has_mc_h or has_sc_h, (
      "Expected at least one H vectorlist ({mc H} / {sc H}) "
      "in kinemage built from H-added model")
  assert "master= {H's}" in kin_out, \
      "Expected master= {H's} declaration when H sticks are drawn"
  print("  exercise_build_kinemage_from_model_with_hydrogens: OK")


def exercise_build_kinemage_from_model_toggles():
  """Test the include_cablam_wheels and plain_coils toggles on
  build_kinemage_from_model."""
  from mmtbx.kinemage.validation import build_kinemage_from_model
  import mmtbx.model
  from iotbx import pdb

  # --- Cablam wheels toggle ---
  # Use the basic pdb_str fixture. cablam.as_kinemage always emits the
  # cablam_wheels subgroup/trianglelist when include_wheels=True (even if
  # the structure has no outliers), so absence is a clean signal.
  pdb_io = pdb.input(source_info=None, lines=pdb_str)
  model = mmtbx.model.manager(model_input=pdb_io)

  # Default: wheels off.
  kin_default = build_kinemage_from_model(
      model=model, pdbID="toggle_test", probe_dots_kin="")
  assert "@subgroup {cablam_wheels}" not in kin_default, (
      "Default build_kinemage_from_model should suppress cablam wheels "
      "(include_cablam_wheels=False)")
  assert "{cablam_wheels_lines}" not in kin_default, (
      "Default build_kinemage_from_model should suppress "
      "cablam_wheels_lines")
  # Outlier line markup still emitted.
  assert "@subgroup {cablam outlier}" in kin_default, (
      "Default output should still contain cablam outlier line markup")

  # Opt back in: include_cablam_wheels=True restores the wheels subgroup.
  kin_with_wheels = build_kinemage_from_model(
      model=model, pdbID="toggle_test", probe_dots_kin="",
      include_cablam_wheels=True)
  assert "@subgroup {cablam_wheels}" in kin_with_wheels, (
      "include_cablam_wheels=True should restore the cablam_wheels subgroup")
  assert "{cablam_wheels_lines}" in kin_with_wheels, (
      "include_cablam_wheels=True should restore cablam_wheels_lines")

  # --- Plain coils toggle ---
  # Use pdb_ribbon_str so ribbon rendering actually emits coil lists.
  pdb_io_rb = pdb.input(source_info=None, lines=pdb_ribbon_str)
  model_rb = mmtbx.model.manager(model_input=pdb_io_rb)

  # Default: halo (rear deadblack outline) present on coil.
  kin_halo = build_kinemage_from_model(
      model=model_rb, pdbID="halo_test", probe_dots_kin="")
  halo_line = "rear color= deadblack master= {protein ribbon} master= {coil}"
  assert halo_line in kin_halo, (
      "Default ribbon rendering should emit the rear deadblack coil halo")

  # plain_coils=True: halo line suppressed.
  kin_plain = build_kinemage_from_model(
      model=model_rb, pdbID="plain_test", probe_dots_kin="",
      plain_coils=True)
  assert halo_line not in kin_plain, (
      "plain_coils=True should suppress the rear deadblack coil halo")
  # The colored coil list itself should still be there.
  assert "master= {coil}" in kin_plain, (
      "plain_coils=True should still emit the colored coil list")

  print("  exercise_build_kinemage_from_model_toggles: OK")


def exercise_helper_functions():
  """Test the extracted helper functions individually."""
  from mmtbx.kinemage.validation import (
    midpoint, get_chain_color, get_ions, get_default_header, get_footer,
    _get_prev_connection, _draw_rna_virtual_backbone)

  # midpoint
  mid = midpoint([0,0,0], [2,2,2])
  assert mid == [1.0, 1.0, 1.0], "midpoint failed"

  # get_chain_color
  assert get_chain_color(0) == 'white'
  assert get_chain_color(7) == 'white'  # wraps around

  # get_ions
  ions = get_ions("{test} 1.0 2.0 3.0\n")
  assert "@spherelist" in ions

  # header and footer
  assert "@kinemage 1" in get_default_header()
  assert "@master" in get_footer()

  # _get_prev_connection
  prev_key, prev_xyz = _get_prev_connection(
    {'A': 'keyA', ' ': 'key_blank'},
    {'A': (1,2,3), ' ': (4,5,6)},
    'A')
  assert prev_key == 'keyA'
  prev_key, prev_xyz = _get_prev_connection(
    {' ': 'key_blank'},
    {' ': (4,5,6)},
    'A')
  assert prev_key == 'key_blank'
  prev_key, prev_xyz = _get_prev_connection({}, {}, 'A')
  assert prev_key is None

  # _draw_rna_virtual_backbone with missing keys should return empty
  vbb = _draw_rna_virtual_backbone(5, True, {}, {}, {}, {}, {}, {})
  assert vbb == ""

  print("  exercise_helper_functions: OK")


def exercise_deleted_functions():
  """Verify that deleted functions are truly gone from the module."""
  import mmtbx.kinemage.validation as v
  assert not hasattr(v, 'add_fan'), "add_fan should have been deleted"
  assert not hasattr(v, 'add_spring'), "add_spring should have been deleted"
  assert not hasattr(v, 'get_residue_bonds'), "get_residue_bonds should have been deleted"
  assert not hasattr(v, 'get_angle_outliers'), "get_angle_outliers should have been deleted"
  assert not hasattr(v, 'get_bond_outliers'), "get_bond_outliers should have been deleted"
  assert not hasattr(v, 'rotamer_outliers'), "rotamer_outliers should have been deleted"
  assert not hasattr(v, 'rama_outliers'), "rama_outliers should have been deleted"
  assert not hasattr(v, 'pperp_outliers'), "pperp_outliers should have been deleted"
  print("  exercise_deleted_functions: OK")


def exercise_het_ion_water():
  """Test handling of heteroatoms (ligands), ions, and waters."""
  from mmtbx.kinemage.validation import (
    build_name_hash, _build_bond_hash, get_kin_lots)
  from mmtbx.monomer_library import pdb_interpretation
  from mmtbx import monomer_library
  from cctbx import geometry_restraints
  from iotbx import pdb

  pdb_io = pdb.input(source_info=None, lines=pdb_het_str)
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  processed_pdb_file = pdb_interpretation.process(
    mon_lib_srv=mon_lib_srv,
    ener_lib=ener_lib,
    pdb_inp=pdb_io,
    substitute_non_crystallographic_unit_cell_if_necessary=True)

  hierarchy = processed_pdb_file.all_chain_proxies.pdb_hierarchy
  sites_cart = processed_pdb_file.all_chain_proxies.sites_cart
  geometry = processed_pdb_file.geometry_restraints_manager()
  i_seq_name_hash = build_name_hash(pdb_hierarchy=hierarchy)
  flags = geometry_restraints.flags.flags(default=True)
  pair_proxies = geometry.pair_proxies(flags=flags, sites_cart=sites_cart)
  bond_proxies = pair_proxies.bond_proxies
  quick_bond_hash = _build_bond_hash(bond_proxies, i_seq_name_hash)

  for model in hierarchy.models():
    for chain in model.chains():
      kin_out = get_kin_lots(
        chain=chain,
        bond_hash=quick_bond_hash,
        i_seq_name_hash=i_seq_name_hash,
        pdbID="het_test",
        index=0)

      # Ion (ZN) should appear as a spherelist
      assert "@spherelist {het M}" in kin_out, "Missing ion spherelist"
      assert "color= gray" in kin_out, "Ion spherelist should be gray"
      # The ZN key should appear in the ion spherelist
      assert "zn" in kin_out.lower(), "ZN ion not found in output"

      # SO4 ligand should have het bonds drawn (pink vectorlist)
      assert "@vectorlist {het}" in kin_out, "Missing het vectorlist"
      assert "color= pink" in kin_out, "Het bonds should be pink"
      # SO4 has S-O bonds that should be drawn
      assert "so4" in kin_out.lower(), "SO4 ligand not found in output"

      # HOH water should appear as a balllist
      assert "@balllist {water O}" in kin_out, "Missing water balllist"
      assert "peachtint" in kin_out, "Water balllist should be peachtint"

      # WAT water should ALSO appear as a water ball (not as a het)
      # This tests the fix: using res_class == "common_water" instead of
      # resname.lower() == 'hoh'
      water_lines = [l for l in kin_out.splitlines()
                     if "wat" in l.lower() and "water" not in l.lower()
                     and "hoh" not in l.lower()]
      # WAT should NOT appear in the het vectorlist
      het_section = ""
      in_het = False
      for line in kin_out.splitlines():
        if "@vectorlist {het}" in line:
          in_het = True
          continue
        if in_het and line.startswith("@"):
          in_het = False
        if in_het:
          het_section += line + "\n"
      assert "wat" not in het_section.lower(), \
        "WAT should be drawn as water ball, not as het bonds"

      # Single-atom SO4 (res 400) should appear as a sphere in the ion list,
      # not be invisible. This tests the fix for structures like 1nxb where
      # SO4 has only an S atom.
      ion_section = ""
      in_ion = False
      for line in kin_out.splitlines():
        if "@spherelist {het M}" in line:
          in_ion = True
        if in_ion:
          ion_section += line + "\n"
      # The single-atom SO4 should be in the ion spherelist alongside ZN
      assert " s  " in ion_section.lower() or "so4" in ion_section.lower(), \
        "Single-atom SO4 should appear in ion spherelist"

  print("  exercise_het_ion_water: OK")


# Longer PDB with 8 residues and HELIX/SHEET records for ribbon testing.
# Two-stranded beta sheet (res 1-3, 6-8) and a short loop (res 4-5).
# Coordinates are idealized to give proper CA distances (~3.8A).
pdb_ribbon_str = """\
CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1
HELIX    1 H1  ALA A    4  ALA A    5  1                                   2
SHEET    1 S1  2 ALA A   1  ALA A   3  0
SHEET    2 S1  2 ALA A   6  ALA A   8 -1
ATOM      1  N   ALA A   1       1.000   1.000   1.000  1.00 10.00           N
ATOM      2  CA  ALA A   1       2.430   1.000   1.000  1.00 10.00           C
ATOM      3  C   ALA A   1       3.013   2.404   1.000  1.00 10.00           C
ATOM      4  O   ALA A   1       2.253   3.370   1.000  1.00 10.00           O
ATOM      5  CB  ALA A   1       2.930   0.250   2.230  1.00 10.00           C
ATOM      6  N   ALA A   2       4.315   2.500   1.000  1.00 10.00           N
ATOM      7  CA  ALA A   2       4.990   3.800   1.000  1.00 10.00           C
ATOM      8  C   ALA A   2       6.500   3.660   1.000  1.00 10.00           C
ATOM      9  O   ALA A   2       7.050   2.560   1.000  1.00 10.00           O
ATOM     10  CB  ALA A   2       4.540   4.640   2.200  1.00 10.00           C
ATOM     11  N   ALA A   3       7.140   4.840   1.000  1.00 10.00           N
ATOM     12  CA  ALA A   3       8.600   4.900   1.000  1.00 10.00           C
ATOM     13  C   ALA A   3       9.110   6.330   1.000  1.00 10.00           C
ATOM     14  O   ALA A   3       8.330   7.290   1.000  1.00 10.00           O
ATOM     15  CB  ALA A   3       9.140   4.150   2.220  1.00 10.00           C
ATOM     16  N   ALA A   4      10.410   6.400   1.000  1.00 10.00           N
ATOM     17  CA  ALA A   4      11.050   7.700   1.000  1.00 10.00           C
ATOM     18  C   ALA A   4      12.560   7.600   1.000  1.00 10.00           C
ATOM     19  O   ALA A   4      13.110   6.500   1.000  1.00 10.00           O
ATOM     20  CB  ALA A   4      10.550   8.540   2.200  1.00 10.00           C
ATOM     21  N   ALA A   5      13.200   8.770   1.000  1.00 10.00           N
ATOM     22  CA  ALA A   5      14.650   8.830   1.000  1.00 10.00           C
ATOM     23  C   ALA A   5      15.160  10.260   1.000  1.00 10.00           C
ATOM     24  O   ALA A   5      14.380  11.220   1.000  1.00 10.00           O
ATOM     25  CB  ALA A   5      15.190   8.080   2.220  1.00 10.00           C
ATOM     26  N   ALA A   6      16.460  10.340   1.000  1.00 10.00           N
ATOM     27  CA  ALA A   6      17.100  11.640   1.000  1.00 10.00           C
ATOM     28  C   ALA A   6      18.610  11.540   1.000  1.00 10.00           C
ATOM     29  O   ALA A   6      19.160  10.440   1.000  1.00 10.00           O
ATOM     30  CB  ALA A   6      16.600  12.480   2.200  1.00 10.00           C
ATOM     31  N   ALA A   7      19.250  12.710   1.000  1.00 10.00           N
ATOM     32  CA  ALA A   7      20.700  12.770   1.000  1.00 10.00           C
ATOM     33  C   ALA A   7      21.210  14.200   1.000  1.00 10.00           C
ATOM     34  O   ALA A   7      20.430  15.160   1.000  1.00 10.00           O
ATOM     35  CB  ALA A   7      21.240  12.020   2.220  1.00 10.00           C
ATOM     36  N   ALA A   8      22.510  14.270   1.000  1.00 10.00           N
ATOM     37  CA  ALA A   8      23.150  15.570   1.000  1.00 10.00           C
ATOM     38  C   ALA A   8      24.660  15.470   1.000  1.00 10.00           C
ATOM     39  O   ALA A   8      25.210  14.370   1.000  1.00 10.00           O
ATOM     40  CB  ALA A   8      22.650  16.410   2.200  1.00 10.00           C
END
"""

# PDB with two CYS residues forming a disulfide bond (SG-SG ~2.03A)
pdb_disulfide_str = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
SSBOND   1 CYS A    2    CYS A    4                          2.03
ATOM      1  N   ALA A   1       1.000   1.000   1.000  1.00 10.00           N
ATOM      2  CA  ALA A   1       2.458   1.000   1.000  1.00 10.00           C
ATOM      3  C   ALA A   1       3.009   2.425   1.000  1.00 10.00           C
ATOM      4  O   ALA A   1       2.249   3.390   1.000  1.00 10.00           O
ATOM      5  CB  ALA A   1       2.982   0.231   2.207  1.00 10.00           C
ATOM      6  N   CYS A   2       4.316   2.498   1.000  1.00 10.00           N
ATOM      7  CA  CYS A   2       4.988   3.798   1.000  1.00 10.00           C
ATOM      8  C   CYS A   2       6.504   3.664   1.000  1.00 10.00           C
ATOM      9  O   CYS A   2       7.054   2.562   1.000  1.00 10.00           O
ATOM     10  CB  CYS A   2       4.538   4.637   2.196  1.00 10.00           C
ATOM     11  SG  CYS A   2       5.100   6.350   2.100  1.00 10.00           S
ATOM     12  N   ALA A   3       7.142   4.835   1.000  1.00 10.00           N
ATOM     13  CA  ALA A   3       8.598   4.893   1.000  1.00 10.00           C
ATOM     14  C   ALA A   3       9.108   6.330   1.000  1.00 10.00           C
ATOM     15  O   ALA A   3       8.330   7.286   1.000  1.00 10.00           O
ATOM     16  CB  ALA A   3       9.137   4.148   2.215  1.00 10.00           C
ATOM     17  N   CYS A   4      10.410   6.400   1.000  1.00 10.00           N
ATOM     18  CA  CYS A   4      11.050   7.700   1.000  1.00 10.00           C
ATOM     19  C   CYS A   4      12.560   7.600   1.000  1.00 10.00           C
ATOM     20  O   CYS A   4      13.110   6.500   1.000  1.00 10.00           O
ATOM     21  CB  CYS A   4      10.550   8.540   2.200  1.00 10.00           C
ATOM     22  SG  CYS A   4       5.120   8.380   2.100  1.00 10.00           S
END
"""

def exercise_ribbon_rendering():
  """Test the ribbon_rendering module classes and functions."""
  from mmtbx.kinemage.ribbon_rendering import (
      Crayon, Range, RibbonElement,
      build_secondary_structure_map, consolidate_sheets,
      spline_interpolate, generate_chain_ribbons)
  from scitbx.matrix import col
  from iotbx import pdb
  from libtbx.utils import null_out

  # --- Test Range class ---
  r = Range()
  assert r.type == 'COIL'
  assert r.strand == 1
  assert r.previous is None

  r = Range(ss_type='HELIX', chain_id='A', init_seq=10, end_seq=20)
  assert r.type == 'HELIX'
  assert r.initSeqNum == 10
  assert r.endSeqNum == 20

  # --- Test RibbonElement class ---
  re1 = RibbonElement()
  assert re1.type == 'COIL'
  re2 = RibbonElement(set_range=Range(ss_type='HELIX'))
  assert re2.type == 'HELIX'
  re3 = RibbonElement(set_range=Range(ss_type='TURN'))
  assert re3.type == 'COIL'  # TURN maps to COIL
  # same_sse
  assert not re1.same_sse(re2)
  r_shared = Range(ss_type='SHEET')
  re4 = RibbonElement(set_range=r_shared)
  re5 = RibbonElement(set_range=r_shared)
  assert re4.same_sse(re5)
  # sorting by strand
  re4.range.strand = 2
  re5.range = Range(ss_type='SHEET', strand=1)
  assert not re4 < re5  # strand 2 > strand 1

  # --- Test Crayon class ---
  c = Crayon(do_rainbow=False, color="red")
  assert c.get_kin_string() == "red"
  assert c.should_print()
  c2 = Crayon(do_rainbow=False)
  assert c2.get_kin_string() == ""

  # --- Test spline_interpolate ---
  # Straight line: 6 points along x-axis (need >= 4 for one spline segment)
  pts = [col((float(i), 0.0, 0.0)) for i in range(6)]
  result = spline_interpolate(pts, 4)
  assert len(result) > 0
  # All y and z coords should be ~0 for a straight line
  for pt in result:
    assert abs(pt[1]) < 1e-6
    assert abs(pt[2]) < 1e-6

  # --- Test build_secondary_structure_map with annotation ---
  hierarchy = pdb.input(source_info=None, lines=pdb_ribbon_str).construct_hierarchy()
  annotation = pdb.input(source_info=None,
      lines=pdb_ribbon_str).extract_secondary_structure()
  ss_map = build_secondary_structure_map(
      hierarchy, annotation=annotation, log=null_out())
  # Check that the map has entries for all 8 residues
  assert len(ss_map) == 8
  # Residues 1-3 should be SHEET, 4-5 should be HELIX, 6-8 should be SHEET
  assert ss_map[1].type == 'SHEET', "res 1 should be SHEET, got %s" % ss_map[1].type
  assert ss_map[3].type == 'SHEET', "res 3 should be SHEET, got %s" % ss_map[3].type
  assert ss_map[4].type == 'HELIX', "res 4 should be HELIX, got %s" % ss_map[4].type
  assert ss_map[5].type == 'HELIX', "res 5 should be HELIX, got %s" % ss_map[5].type
  assert ss_map[6].type == 'SHEET', "res 6 should be SHEET, got %s" % ss_map[6].type
  assert ss_map[8].type == 'SHEET', "res 8 should be SHEET, got %s" % ss_map[8].type

  # strand IDs should be ints after conversion
  for rng in ss_map.values():
    if rng.type == 'SHEET':
      assert isinstance(rng.strand, int), "strand should be int, got %s" % type(rng.strand)

  # --- Test consolidate_sheets ---
  consolidate_sheets(ss_map)
  # Sheet strands with strand==2 should have previous pointing to strand==1
  for rng in ss_map.values():
    if rng.type == 'SHEET' and rng.strand == 2 and rng.duplicateOf is None:
      assert rng.previous is not None, "strand 2 should have a previous strand"

  # --- Test build_secondary_structure_map without annotation (from_ca fallback) ---
  ss_map_auto = build_secondary_structure_map(
      hierarchy, annotation=None, log=null_out())
  assert len(ss_map_auto) == 8
  # All entries should be valid Range objects
  for rng in ss_map_auto.values():
    assert rng.type in ('COIL', 'HELIX', 'SHEET')

  # --- Test generate_chain_ribbons ---
  for chain in hierarchy.models()[0].chains():
    ribbon_out = generate_chain_ribbons(
        chain=chain, secondary_structure=ss_map,
        chain_id=chain.id, chain_color="white")
    assert len(ribbon_out) > 0, "generate_chain_ribbons produced no output"
    assert "@subgroup" in ribbon_out
    assert "@colorset" in ribbon_out
    # Should contain ribbon list content
    assert "master= {protein ribbon}" in ribbon_out

  print("  exercise_ribbon_rendering: OK")


def exercise_ribbon_in_kinemage():
  """Test that ribbon content appears within the main group in
  _build_kinemage output, not as a separate top-level group."""
  from mmtbx.kinemage.validation import (
      build_name_hash, _build_bond_hash, _build_kinemage,
      get_default_header, get_footer)
  from mmtbx.monomer_library import pdb_interpretation
  from mmtbx import monomer_library
  from cctbx import geometry_restraints
  from mmtbx.validation.rotalyze import rotalyze
  from mmtbx.validation.ramalyze import ramalyze
  from mmtbx.validation.cbetadev import cbetadev
  from mmtbx.validation.restraints import combined as restraints_combined
  from iotbx import pdb
  from libtbx.utils import null_out

  # Check that header and footer have ribbon master controls
  header = get_default_header()
  footer = get_footer()
  assert "@master {protein ribbon} indent" in header, "Missing protein ribbon master in header"
  assert "@master {NA ribbon} indent" in header, "Missing NA ribbon master in header"
  assert "@master {protein ribbon} off" in footer, "Missing protein ribbon master in footer"
  assert "@master {NA ribbon} off" in footer, "Missing NA ribbon master in footer"

  # Build full kinemage from the 8-residue PDB with SS records
  pdb_io = pdb.input(source_info=None, lines=pdb_ribbon_str)
  annotation = pdb_io.extract_secondary_structure()
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  processed_pdb_file = pdb_interpretation.process(
      mon_lib_srv=mon_lib_srv,
      ener_lib=ener_lib,
      pdb_inp=pdb_io,
      substitute_non_crystallographic_unit_cell_if_necessary=True)

  hierarchy = processed_pdb_file.all_chain_proxies.pdb_hierarchy
  sites_cart = processed_pdb_file.all_chain_proxies.sites_cart
  geometry = processed_pdb_file.geometry_restraints_manager()
  xray_structure = processed_pdb_file.xray_structure()
  i_seq_name_hash = build_name_hash(pdb_hierarchy=hierarchy)
  flags = geometry_restraints.flags.flags(default=True)
  pair_proxies = geometry.pair_proxies(flags=flags, sites_cart=sites_cart)
  bond_proxies = pair_proxies.bond_proxies
  quick_bond_hash = _build_bond_hash(bond_proxies, i_seq_name_hash)

  rot_outliers = rotalyze(pdb_hierarchy=hierarchy, outliers_only=True)
  cb = cbetadev(pdb_hierarchy=hierarchy, outliers_only=True)
  rama = ramalyze(pdb_hierarchy=hierarchy, outliers_only=True)
  restraints_result = restraints_combined(
      pdb_hierarchy=hierarchy,
      xray_structure=xray_structure,
      geometry_restraints_manager=geometry,
      ignore_hd=True,
      outliers_only=True)

  kin_out = _build_kinemage(
      hierarchy=hierarchy,
      bond_hash=quick_bond_hash,
      i_seq_name_hash=i_seq_name_hash,
      pdbID="ribbon_test",
      rot_outliers=rot_outliers,
      rama_result=rama,
      cb_result=cb,
      restraints_result=restraints_result,
      keep_hydrogens=False,
      ss_annotation=annotation,
      probe_dots_kin="")  # suppress probe dots so this test isolates ribbon
                          # placement (probe dots emit their own @group {dots})

  # Ribbon content should be present
  assert "master= {protein ribbon}" in kin_out, "No ribbon content in kinemage output"
  assert "@subgroup {ribbon" in kin_out, "Missing ribbon subgroup"
  assert "@colorset" in kin_out, "Missing ribbon colorset"

  # Ribbon should NOT be a separate top-level @group
  assert "@group {ribbon}" not in kin_out, \
      "Ribbon should be a subgroup within the main group, not a separate @group"

  # There should be exactly one top-level @group (the main model group)
  group_lines = [l for l in kin_out.splitlines()
                 if l.startswith("@group")]
  assert len(group_lines) == 1, \
      "Expected 1 @group, got %d: %s" % (len(group_lines), group_lines)
  assert "{ribbon_test}" in group_lines[0]

  print("  exercise_ribbon_in_kinemage: OK")


def exercise_build_name_hash():
  """Test that build_name_hash returns structured dicts (not raw strings)."""
  from mmtbx.kinemage.validation import build_name_hash
  from mmtbx.monomer_library import pdb_interpretation
  from mmtbx import monomer_library
  from iotbx import pdb

  pdb_io = pdb.input(source_info=None, lines=pdb_str)
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  processed_pdb_file = pdb_interpretation.process(
    mon_lib_srv=mon_lib_srv,
    ener_lib=ener_lib,
    pdb_inp=pdb_io,
    substitute_non_crystallographic_unit_cell_if_necessary=True)

  hierarchy = processed_pdb_file.all_chain_proxies.pdb_hierarchy
  name_hash = build_name_hash(pdb_hierarchy=hierarchy)

  # Should have entries for all atoms
  assert len(name_hash) == len(list(hierarchy.atoms()))

  # Each entry should be a dict with the expected keys
  for i_seq, info in name_hash.items():
    assert isinstance(info, dict), "Expected dict, got %s" % type(info)
    for key in ('name', 'altloc', 'resname', 'chain_id', 'resseq', 'icode'):
      assert key in info, "Missing key '%s' in name_hash entry" % key

  # Check specific values for the first atom (N of ALA A 1)
  first_atom = list(hierarchy.atoms())[0]
  info = name_hash[first_atom.i_seq]
  assert info['name'].strip() == 'N', "Expected 'N', got '%s'" % info['name'].strip()
  assert info['resname'].strip() == 'ALA', "Expected 'ALA', got '%s'" % info['resname'].strip()
  assert info['chain_id'].strip() == 'A', "Expected 'A', got '%s'" % info['chain_id'].strip()

  print("  exercise_build_name_hash: OK")


def exercise_same_residue():
  """Test the _same_residue helper function."""
  from mmtbx.kinemage.validation import _same_residue

  info_a = {'chain_id': 'A', 'resseq': '   1', 'icode': ' ',
            'name': ' N  ', 'altloc': ' ', 'resname': 'ALA'}
  info_b = {'chain_id': 'A', 'resseq': '   1', 'icode': ' ',
            'name': ' CA ', 'altloc': ' ', 'resname': 'ALA'}
  info_c = {'chain_id': 'A', 'resseq': '   2', 'icode': ' ',
            'name': ' N  ', 'altloc': ' ', 'resname': 'ALA'}
  info_d = {'chain_id': 'B', 'resseq': '   1', 'icode': ' ',
            'name': ' N  ', 'altloc': ' ', 'resname': 'ALA'}
  info_e = {'chain_id': 'A', 'resseq': '   1', 'icode': 'A',
            'name': ' N  ', 'altloc': ' ', 'resname': 'ALA'}

  # Same residue (different atom names)
  assert _same_residue(info_a, info_b) == True
  # Different resseq
  assert _same_residue(info_a, info_c) == False
  # Different chain
  assert _same_residue(info_a, info_d) == False
  # Different icode
  assert _same_residue(info_a, info_e) == False

  print("  exercise_same_residue: OK")


def exercise_disulfide_bonds():
  """Test _build_ss_bond_list and SS bond drawing in get_kin_lots."""
  from mmtbx.kinemage.validation import (
    build_name_hash, _build_bond_hash, _build_ss_bond_list, get_kin_lots)
  from mmtbx.monomer_library import pdb_interpretation
  from mmtbx import monomer_library
  from cctbx import geometry_restraints
  from iotbx import pdb

  pdb_io = pdb.input(source_info=None, lines=pdb_disulfide_str)
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  processed_pdb_file = pdb_interpretation.process(
    mon_lib_srv=mon_lib_srv,
    ener_lib=ener_lib,
    pdb_inp=pdb_io,
    substitute_non_crystallographic_unit_cell_if_necessary=True)

  hierarchy = processed_pdb_file.all_chain_proxies.pdb_hierarchy
  sites_cart = processed_pdb_file.all_chain_proxies.sites_cart
  geometry = processed_pdb_file.geometry_restraints_manager()
  i_seq_name_hash = build_name_hash(pdb_hierarchy=hierarchy)
  flags = geometry_restraints.flags.flags(default=True)
  pair_proxies = geometry.pair_proxies(flags=flags, sites_cart=sites_cart)
  bond_proxies = pair_proxies.bond_proxies

  # Test _build_ss_bond_list
  ss_bonds = _build_ss_bond_list(bond_proxies, i_seq_name_hash)
  assert len(ss_bonds) >= 1, "Expected at least 1 SS bond, got %d" % len(ss_bonds)
  # Each entry should be a tuple of two i_seqs
  for i_seq_0, i_seq_1 in ss_bonds:
    info_0 = i_seq_name_hash[i_seq_0]
    info_1 = i_seq_name_hash[i_seq_1]
    assert info_0['name'].strip() == 'SG', "Expected SG, got %s" % info_0['name'].strip()
    assert info_1['name'].strip() == 'SG', "Expected SG, got %s" % info_1['name'].strip()
    assert info_0['resname'].strip() == 'CYS'
    assert info_1['resname'].strip() == 'CYS'

  # Test that get_kin_lots includes SS bond vectorlist when ss_bonds provided
  quick_bond_hash = _build_bond_hash(bond_proxies, i_seq_name_hash)
  for model in hierarchy.models():
    for chain in model.chains():
      kin_out = get_kin_lots(
        chain=chain,
        bond_hash=quick_bond_hash,
        i_seq_name_hash=i_seq_name_hash,
        pdbID="ss_test",
        index=0,
        ss_bonds=ss_bonds,
        sites_cart=sites_cart)
      assert "@vectorlist {SS}" in kin_out, "Missing SS vectorlist"
      assert "color= yellow" in kin_out, "SS bonds should be yellow"

  # Test that get_kin_lots without ss_bonds does NOT include SS vectorlist
  for model in hierarchy.models():
    for chain in model.chains():
      kin_out_no_ss = get_kin_lots(
        chain=chain,
        bond_hash=quick_bond_hash,
        i_seq_name_hash=i_seq_name_hash,
        pdbID="ss_test",
        index=0)
      assert "@vectorlist {SS}" not in kin_out_no_ss, \
        "SS vectorlist should not appear without ss_bonds"

  print("  exercise_disulfide_bonds: OK")


def exercise_draw_residue_bonds():
  """Test _draw_residue_bonds sorting into mc/sc/het categories."""
  from mmtbx.kinemage.validation import (
    build_name_hash, _build_bond_hash, _draw_residue_bonds)
  from mmtbx.monomer_library import pdb_interpretation
  from mmtbx import monomer_library
  from cctbx import geometry_restraints
  from iotbx import pdb

  pdb_io = pdb.input(source_info=None, lines=pdb_str)
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  processed_pdb_file = pdb_interpretation.process(
    mon_lib_srv=mon_lib_srv,
    ener_lib=ener_lib,
    pdb_inp=pdb_io,
    substitute_non_crystallographic_unit_cell_if_necessary=True)

  hierarchy = processed_pdb_file.all_chain_proxies.pdb_hierarchy
  sites_cart = processed_pdb_file.all_chain_proxies.sites_cart
  geometry = processed_pdb_file.geometry_restraints_manager()
  i_seq_name_hash = build_name_hash(pdb_hierarchy=hierarchy)
  flags = geometry_restraints.flags.flags(default=True)
  pair_proxies = geometry.pair_proxies(flags=flags, sites_cart=sites_cart)
  bond_proxies = pair_proxies.bond_proxies
  quick_bond_hash = _build_bond_hash(bond_proxies, i_seq_name_hash)

  mc_atoms = ["N", "CA", "C", "O", "OXT",
              "P", "OP1", "OP2", "OP3", "O5'", "C5'", "C4'", "O4'", "C1'",
              "C3'", "O3'", "C2'", "O2'"]

  # Test with the first residue
  for model in hierarchy.models():
    for chain in model.chains():
      for residue_group in chain.residue_groups():
        for conformer in residue_group.conformers():
          for residue in conformer.residues():
            key_hash = {}
            xyz_hash = {}
            het_hash = {}
            iseq_altloc = {}
            for atom in residue.atoms():
              key = "%s %s %s" % (atom.name.lower(), residue.resname.lower(),
                                  chain.id)
              key_hash[atom.name.strip()] = key
              xyz_hash[atom.name.strip()] = atom.xyz
              iseq_altloc[atom.i_seq] = ' '

            drawn_bonds = []
            result = _draw_residue_bonds(
              residue, quick_bond_hash, i_seq_name_hash, key_hash,
              xyz_hash, het_hash, iseq_altloc, ' ',
              mc_atoms, False, drawn_bonds)

            # Result should be a dict with expected keys
            assert isinstance(result, dict)
            for key in ('mc', 'sc', 'mc_h', 'sc_h', 'het', 'het_h'):
              assert key in result, "Missing key '%s' in result" % key

            # For ALA, we should have mainchain bonds (N-CA, CA-C, C-O)
            # and sidechain bonds (CA-CB)
            assert len(result['mc']) > 0, "Expected mainchain bonds for ALA"
            assert len(result['sc']) > 0, "Expected sidechain bonds for ALA (CA-CB)"
            # No hydrogens in input, so no H bonds
            assert result['mc_h'] == ''
            assert result['sc_h'] == ''
            # ALA is not a het
            assert result['het'] == ''
            assert result['het_h'] == ''

            # Only test first residue
            print("  exercise_draw_residue_bonds: OK")
            return

  print("  exercise_draw_residue_bonds: OK")


def exercise_track_amino_acid_atom():
  """Test _track_amino_acid_atom backbone tracking for inter-residue bonds."""
  from mmtbx.kinemage.validation import (
    _track_amino_acid_atom, backbone_linked_pairs)
  from mmtbx.monomer_library import pdb_interpretation
  from mmtbx import monomer_library
  from iotbx import pdb

  pdb_io = pdb.input(source_info=None, lines=pdb_str)
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  processed_pdb_file = pdb_interpretation.process(
    mon_lib_srv=mon_lib_srv,
    ener_lib=ener_lib,
    pdb_inp=pdb_io,
    substitute_non_crystallographic_unit_cell_if_necessary=True)

  hierarchy = processed_pdb_file.all_chain_proxies.pdb_hierarchy
  chain = list(hierarchy.models())[0].chains()[0]
  residue_groups = list(chain.residue_groups())
  assert len(residue_groups) == 3

  # Simulate tracking through the 3 residues
  prev_C_key = {}
  prev_C_xyz = {}
  prev_CA_key = {}
  prev_CA_xyz = {}
  prev_rg = None
  pairs = backbone_linked_pairs(hierarchy)

  for rg in residue_groups:
    linked = prev_rg is not None and (
      chain.memory_id(), prev_rg.resid(), rg.resid()) in pairs
    cur_C_xyz = {}
    cur_C_key = {}
    cur_CA_xyz = {}
    cur_CA_key = {}
    mc_parts = []
    ca_parts = []
    for ag in rg.atom_groups():
      for atom in ag.atoms():
        key = "key_%s_%s" % (atom.name.strip(), rg.resseq_as_int())
        _track_amino_acid_atom(
          atom, key, ' ', linked,
          cur_C_xyz, cur_C_key, cur_CA_xyz, cur_CA_key,
          prev_C_key, prev_C_xyz, prev_CA_key, prev_CA_xyz,
          mc_parts, ca_parts)

    if rg.resseq_as_int() > 1:
      # After processing residue 2 or 3, there should be inter-residue
      # connections if the previous residue had C/CA atoms
      assert len(mc_parts) > 0 or len(ca_parts) > 0, \
        "Expected inter-residue connections for residue %d" % rg.resseq_as_int()

    prev_C_key = cur_C_key
    prev_C_xyz = cur_C_xyz
    prev_CA_key = cur_CA_key
    prev_CA_xyz = cur_CA_xyz
    prev_rg = rg

  print("  exercise_track_amino_acid_atom: OK")


def exercise_track_rna_dna_atom():
  """Test _track_rna_dna_atom with mock RNA-like atoms."""
  from mmtbx.kinemage.validation import _track_rna_dna_atom

  # Create mock atom and residue_group objects
  class MockAtom:
    def __init__(self, name, xyz, i_seq=0):
      self.name = name
      self.xyz = xyz
      self.i_seq = i_seq

  # Track a P atom for residue 2
  cur_O3_xyz = {}
  cur_O3_key = {}
  prev_O3_key = {' ': 'prev_O3_key'}
  prev_O3_xyz = {' ': (1.0, 2.0, 3.0)}
  p_hash_key = {}
  p_hash_xyz = {}
  c1_hash_key = {}
  c1_hash_xyz = {}
  c4_hash_key = {}
  c4_hash_xyz = {}
  mc_parts = []

  p_atom = MockAtom(' P  ', (4.0, 5.0, 6.0))

  _track_rna_dna_atom(
    p_atom, 'p_key_2', ' ', 2, True,
    cur_O3_xyz, cur_O3_key,
    prev_O3_key, prev_O3_xyz,
    p_hash_key, p_hash_xyz,
    c1_hash_key, c1_hash_xyz,
    c4_hash_key, c4_hash_xyz,
    mc_parts)

  # P atom should be stored in p_hash
  assert 2 in p_hash_key, "P atom not stored in p_hash_key"
  assert p_hash_key[2] == 'p_key_2'
  assert p_hash_xyz[2] == (4.0, 5.0, 6.0)
  # Should have generated an O3'-P connection
  assert len(mc_parts) == 1, "Expected 1 O3'-P connection, got %d" % len(mc_parts)

  # Track C1' and C4' atoms
  c1_atom = MockAtom(" C1'", (7.0, 8.0, 9.0))
  c4_atom = MockAtom(" C4'", (10.0, 11.0, 12.0))

  _track_rna_dna_atom(
    c1_atom, 'c1_key_2', ' ', 2, True,
    cur_O3_xyz, cur_O3_key,
    prev_O3_key, prev_O3_xyz,
    p_hash_key, p_hash_xyz,
    c1_hash_key, c1_hash_xyz,
    c4_hash_key, c4_hash_xyz,
    mc_parts)
  _track_rna_dna_atom(
    c4_atom, 'c4_key_2', ' ', 2, True,
    cur_O3_xyz, cur_O3_key,
    prev_O3_key, prev_O3_xyz,
    p_hash_key, p_hash_xyz,
    c1_hash_key, c1_hash_xyz,
    c4_hash_key, c4_hash_xyz,
    mc_parts)

  assert 2 in c1_hash_key
  assert 2 in c4_hash_key

  # Track O3' atom
  o3_atom = MockAtom(" O3'", (13.0, 14.0, 15.0))
  _track_rna_dna_atom(
    o3_atom, 'o3_key_2', ' ', 2, True,
    cur_O3_xyz, cur_O3_key,
    prev_O3_key, prev_O3_xyz,
    p_hash_key, p_hash_xyz,
    c1_hash_key, c1_hash_xyz,
    c4_hash_key, c4_hash_xyz,
    mc_parts)

  assert ' ' in cur_O3_key
  assert cur_O3_key[' '] == 'o3_key_2'

  print("  exercise_track_rna_dna_atom: OK")


def exercise_make_multikin_with_ribbons():
  """Test that make_multikin output includes ribbon content."""
  from mmtbx.kinemage.validation import make_multikin
  from mmtbx.monomer_library import pdb_interpretation
  from mmtbx import monomer_library
  from iotbx import pdb
  import tempfile

  # Use the 8-residue PDB with SS records for reliable ribbon generation
  pdb_io = pdb.input(source_info=None, lines=pdb_ribbon_str)
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  processed_pdb_file = pdb_interpretation.process(
    mon_lib_srv=mon_lib_srv,
    ener_lib=ener_lib,
    pdb_inp=pdb_io,
    substitute_non_crystallographic_unit_cell_if_necessary=True)

  outfile = tempfile.mktemp(suffix='.kin')
  try:
    result = make_multikin(
      f=outfile,
      processed_pdb_file=processed_pdb_file,
      pdbID="ribbon_mk",
      keep_hydrogens=True)
    assert os.path.exists(result), "Output file not created"
    with open(result, 'r') as f:
      content = f.read()

    # Ribbon content should be present in the output
    assert "master= {protein ribbon}" in content, "No ribbon content in make_multikin output"
    assert "@subgroup {ribbon" in content, "Missing ribbon subgroup"

    # Should also have standard kinemage elements
    assert "@kinemage 1" in content
    assert "@group {ribbon_mk}" in content

    # Ribbon master controls
    assert "@master {protein ribbon} indent" in content, "Missing protein ribbon master in header"
    assert "@master {protein ribbon} off" in content, "Missing protein ribbon master off in footer"
  finally:
    if os.path.exists(outfile):
      os.remove(outfile)
  print("  exercise_make_multikin_with_ribbons: OK")


def exercise_make_multikin_with_disulfide():
  """Test that make_multikin includes disulfide bonds."""
  from mmtbx.kinemage.validation import make_multikin
  from mmtbx.monomer_library import pdb_interpretation
  from mmtbx import monomer_library
  from iotbx import pdb
  import tempfile

  pdb_io = pdb.input(source_info=None, lines=pdb_disulfide_str)
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  processed_pdb_file = pdb_interpretation.process(
    mon_lib_srv=mon_lib_srv,
    ener_lib=ener_lib,
    pdb_inp=pdb_io,
    substitute_non_crystallographic_unit_cell_if_necessary=True)

  outfile = tempfile.mktemp(suffix='.kin')
  try:
    result = make_multikin(
      f=outfile,
      processed_pdb_file=processed_pdb_file,
      pdbID="ss_mk",
      keep_hydrogens=True)
    assert os.path.exists(result), "Output file not created"
    with open(result, 'r') as f:
      content = f.read()

    # Disulfide bonds should be drawn
    assert "@vectorlist {SS}" in content, "Missing SS vectorlist in output"
    assert "color= yellow" in content, "SS bonds should be yellow"
  finally:
    if os.path.exists(outfile):
      os.remove(outfile)
  print("  exercise_make_multikin_with_disulfide: OK")


def exercise_probe_dots_unrestrained_ligand():
  """A ligand without restraints is left out of the dots with a note, or
  stops the run when omission is off."""
  from mmtbx.kinemage.validation import make_probe_dots
  from libtbx.utils import Sorry
  from iotbx import pdb
  hierarchy = pdb.input(source_info=None,
    lines=pdb_unknown_ligand_str).construct_hierarchy()
  dots = make_probe_dots(hierarchy, keep_hydrogens=True)
  assert "@caption probe2" in dots, "Probe dots missing for the protein"
  assert "@text" in dots and "ZZX A 200" in dots, "Missing omission note"
  try:
    make_probe_dots(hierarchy, keep_hydrogens=True, omit_unrestrained=False)
  except Sorry as e:
    assert "ZZX A 200" in str(e)
  else:
    raise AssertionError("Expected Sorry with omit_unrestrained=False")
  print("  exercise_probe_dots_unrestrained_ligand: OK")


def exercise_probe_dots_ccd_ligand():
  """A ligand known only from the CCD (TPT) is in the dots, with H added or
  kept: probe2 gets the dictionary reduce2 generates for it."""
  from mmtbx.kinemage.validation import make_probe_dots
  from mmtbx.regression import tst_clashscore2_ccd_ligand as ccd
  from iotbx import pdb
  if not ccd.available(): return
  for keep_hydrogens in (False, True):
    hierarchy = pdb.input(source_info=None,
      lines=ccd.pdb_str).construct_hierarchy()
    dots = make_probe_dots(hierarchy, keep_hydrogens=keep_hydrogens)
    assert "@caption probe2" in dots, keep_hydrogens
    assert "@text" not in dots, (keep_hydrogens, dots[dots.index("@text"):])
    assert " tpt " in dots.lower(), keep_hydrogens
  print("  exercise_probe_dots_ccd_ligand: OK")


def exercise_probe_dots_ccd_ligand_and_dropped_residue():
  """A residue without restraints (UNL) next to TPT: only UNL is left out of
  the dots, with H added or kept."""
  from mmtbx.kinemage.validation import make_probe_dots
  from mmtbx.regression import tst_clashscore2_ccd_ligand as ccd
  from iotbx import pdb
  if not ccd.available(): return
  unl = """\
HETATM   90  C1  UNL B   1      60.000  60.000  60.000  1.00 30.00           C
HETATM   91  C2  UNL B   1      61.500  60.000  60.000  1.00 30.00           C
HETATM   92  O1  UNL B   1      62.200  61.200  60.000  1.00 30.00           O
"""
  for keep_hydrogens in (False, True):
    hierarchy = pdb.input(source_info=None,
      lines=ccd.pdb_str.replace("END\n", unl + "END\n")).construct_hierarchy()
    dots = make_probe_dots(hierarchy, keep_hydrogens=keep_hydrogens)
    note = dots[dots.index("@text"):].splitlines()
    assert len(note) == 2 and note[1].endswith(": UNL B 1"), (
      keep_hydrogens, note)
    assert "@caption probe2" in dots, keep_hydrogens
    assert " tpt " in dots[:dots.index("@text")].lower(), keep_hydrogens
  print("  exercise_probe_dots_ccd_ligand_and_dropped_residue: OK")


def exercise_probe_dots_his_protonation():
  """H added for the dots: the protonation of each His is chosen. His A, B
  and C keep the ring H that have a sulfate O; His D gets no HE2, which
  would clash with the water 2.0 A from its NE2."""
  import re
  from mmtbx.kinemage.validation import make_probe_dots
  from mmtbx.regression.tst_reduce_switch import his_water_str
  from iotbx import pdb
  hierarchy = pdb.input(source_info=None,
    lines=his_water_str()).construct_hierarchy()
  dots = make_probe_dots(hierarchy)
  ring_h = sorted(set(re.findall(r"\{ (HD1|HE2) HIS +1 +([A-D])\}", dots)))
  assert ring_h == [("HD1", "A"), ("HD1", "C"), ("HE2", "B"), ("HE2", "C")], \
    ring_h
  print("  exercise_probe_dots_his_protonation: OK")


def exercise_probe_dots_input_atom_names():
  """H added for the dots: an atom is named as in the input file. The bad
  overlap of Glu 190 with OG1 of Thr 232 is at its OE2 there, which IUPAC
  would call OE1. Without the water, which is at the other O. The same from
  the command line, for one MODEL and for two."""
  import re, tempfile, shutil
  from mmtbx.kinemage.validation import make_probe_dots, run
  from mmtbx.regression.tst_validation_input_atom_names import input_names_str
  from iotbx import pdb
  lines = [l for l in input_names_str().splitlines() if "HOH" not in l]
  atoms = [l for l in lines if l.startswith("ATOM")]
  two = [lines[0]]
  for i_model in (1, 2):
    two += ["MODEL %8d" % i_model] + atoms + ["ENDMDL"]
  two.append("END")
  def names(kin):
    # hotpink: the spikes of a bad overlap
    return set(re.findall(r"\{ (OE[12]) GLU 190 +A\}hotpink", kin))
  dots = make_probe_dots(pdb.input(source_info=None,
    lines=lines).construct_hierarchy())
  assert names(dots) == set(["OE2"]), names(dots)
  tmp = tempfile.mkdtemp()
  try:
    for n_models, text in ((1, lines), (2, two)):
      pdb_file = os.path.join(tmp, "names_%d.pdb" % n_models)
      out = os.path.join(tmp, "names_%d.kin" % n_models)
      with open(pdb_file, "w") as f:
        f.write("\n".join(text) + "\n")
      run([pdb_file, "out_file=%s" % out])
      with open(out) as f:
        found = names(f.read())
      assert found == set(["OE2"]), (n_models, found)
  finally:
    shutil.rmtree(tmp)
  print("  exercise_probe_dots_input_atom_names: OK")


def _input_names_lines():
  """The 5cvr cut without its water: the file has OE2 of Glu A 190 at
  _OE2_SITE, which IUPAC would call OE1; its bad overlap is with OG1 of
  Thr 232."""
  from mmtbx.regression.tst_validation_input_atom_names import input_names_str
  return [l for l in input_names_str().splitlines() if "HOH" not in l]

_OE2_SITE = (-0.259, 7.224, -36.731)

def _spike_names(kin):
  # hotpink: the spikes of a bad overlap
  import re
  return set(re.findall(r"\{ (OE[12]) GLU 190 +A\}hotpink", kin))

def exercise_run_flip_symmetric_amino_acids():
  """run() on one MODEL: the names of the file by default, IUPAC names when
  kinemage.pdb_interpretation.flip_symmetric_amino_acids=True is given, on
  the command line or in a parameter object, which run() does not change."""
  import tempfile, shutil
  from mmtbx.kinemage.validation import run, get_master_phil
  option = "kinemage.pdb_interpretation.flip_symmetric_amino_acids="
  def params(flip):
    p = get_master_phil().extract().kinemage.pdb_interpretation
    if flip is not None:
      p.flip_symmetric_amino_acids = flip
    return p
  assert params(None).flip_symmetric_amino_acids is False
  guard = params(None).clash_guard.nonbonded_distance_threshold
  assert guard is not None
  tmp = tempfile.mkdtemp()
  try:
    pdb_file = os.path.join(tmp, "names.pdb")
    with open(pdb_file, "w") as f:
      f.write("\n".join(_input_names_lines()) + "\n")
    for label, args, flip, expected in (
        ("default", [], None, "OE2"),
        ("on", [option + "True"], None, "OE1"),
        ("off", [option + "False"], None, "OE2"),
        ("object_default", [], "default", "OE2"),
        ("object_on", [], True, "OE1"),
        ("object_off", [], False, "OE2")):
      p = None
      if flip is not None:
        p = params(None if flip == "default" else flip)
        flip = p.flip_symmetric_amino_acids
      out = os.path.join(tmp, label + ".kin")
      run([pdb_file, "out_file=%s" % out] + args, pdb_interpretation_params=p)
      with open(out) as f:
        found = _spike_names(f.read())
      assert found == set([expected]), (label, found)
      if p is not None:
        assert p.flip_symmetric_amino_acids is flip, label
        assert p.clash_guard.nonbonded_distance_threshold == guard, label
  finally:
    shutil.rmtree(tmp)
  print("  exercise_run_flip_symmetric_amino_acids: OK")


def exercise_build_kinemage_from_model_input_atom_names():
  """build_kinemage_from_model() on a model without restraints: the atom at
  a site keeps the name the model came with, in the model, in the drawing
  and on the spikes. With dots made before, and with H added before and the
  dots made by the builder."""
  from mmtbx.kinemage.validation import build_kinemage_from_model
  from mmtbx.kinemage.validation import make_probe_dots
  from mmtbx.hydrogens import add_hydrogens
  from libtbx.utils import null_out
  import mmtbx.model
  from iotbx import pdb
  def model():
    return mmtbx.model.manager(model_input=pdb.input(source_info=None,
      lines=_input_names_lines()), log=null_out())
  def at_site(m):
    return [a.name.strip() for a in m.get_hierarchy().atoms()
      if max(abs(x - y) for x, y in zip(a.xyz, _OE2_SITE)) < 1.e-3]
  def drawn(kin):
    # the bond CD - O at the site, in the drawing of the side chain
    lines = [l for l in kin.splitlines()
      if l.rstrip().endswith("L %.3f %.3f %.3f" % _OE2_SITE) and " cd " in l]
    assert len(lines) == 1, lines
    return lines[0].split("{")[2].split()[0]
  m = model()
  dots = make_probe_dots(m.get_hierarchy())
  assert _spike_names(dots) == set(["OE2"])
  with_h = add_hydrogens(model(), old=False, log=null_out())
  for label, m, dots in (("dots given", m, dots), ("H given", with_h, None)):
    assert m.get_restraints_manager() is None, label
    assert at_site(m) == ["OE2"], (label, at_site(m))
    kin = build_kinemage_from_model(m, probe_dots_kin=dots)
    assert at_site(m) == ["OE2"], (label, at_site(m))
    assert drawn(kin) == "oe2", (label, drawn(kin))
    assert _spike_names(kin) == set(["OE2"]), (label, _spike_names(kin))
  print("  exercise_build_kinemage_from_model_input_atom_names: OK")


def exercise_run_with_ligand_cif():
  """cif= restraints reach the probe dots, so the ligand is not omitted."""
  import tempfile, shutil
  from mmtbx.kinemage.validation import run
  tmp = tempfile.mkdtemp()
  try:
    pdb_file = os.path.join(tmp, "lig.pdb")
    cif_file = os.path.join(tmp, "zzx.cif")
    with open(pdb_file, "w") as f:
      f.write(pdb_unknown_ligand_str)
    with open(cif_file, "w") as f:
      f.write(zzx_cif_str)
    for extra, expect_note in [([], True), (["cif=%s" % cif_file], False)]:
      out = os.path.join(tmp, "lig.kin")
      run([pdb_file, "keep_hydrogens=True", "out_file=%s" % out] + extra)
      with open(out) as f:
        content = f.read()
      assert "@caption probe2" in content
      assert ("@text" in content) == expect_note, extra
  finally:
    shutil.rmtree(tmp)
  print("  exercise_run_with_ligand_cif: OK")


def exercise_run_missing_file():
  from mmtbx.kinemage.validation import run
  from libtbx.utils import Sorry
  for args in (["no_such_file.pdb"], ["pdb=no_such_file.pdb"]):
    try:
      run(args)
    except Sorry as e:
      assert "no_such_file.pdb" in str(e)
    else:
      raise AssertionError("Expected Sorry for %s" % args)
  print("  exercise_run_missing_file: OK")


def _vectorlist_points(kin, name):
  """Point lines of the @vectorlist {name} lists in kin."""
  lines = []
  in_list = False
  for line in kin.splitlines():
    if line.startswith("@"):
      in_list = line.startswith("@vectorlist {%s}" % name)
    elif in_list:
      lines.append(line)
  return lines


def exercise_backbone_links():
  """Backbone links follow geometry, not numbering: insertion codes join,
  a gap between consecutive numbers does not, CA-only models still trace."""
  from mmtbx.kinemage.validation import build_name_hash, get_kin_lots
  from iotbx import pdb

  def links(lines_str, shift_last=None, ca_only=False):
    h = pdb.input(source_info=None, lines=lines_str).construct_hierarchy()
    if ca_only:
      h = h.select(h.atom_selection_cache().selection("name CA"))
    chain = h.models()[0].chains()[0]
    if shift_last is not None:
      for atom in chain.residue_groups()[-1].atoms():
        atom.xyz = tuple(x + d for x, d in zip(atom.xyz, shift_last))
    kin = get_kin_lots(chain=chain, bond_hash={},
                       i_seq_name_hash=build_name_hash(h), pdbID="t")
    return (len(_vectorlist_points(kin, "mc")),
            len(_vectorlist_points(kin, "Calphas")))

  assert links(pdb_str) == (2, 2)
  # A detached chain (no parent hierarchy) links the same way
  h = pdb.input(source_info=None, lines=pdb_str).construct_hierarchy()
  detached = h.models()[0].chains()[0].detached_copy()
  kin = get_kin_lots(chain=detached, bond_hash={},
                     i_seq_name_hash=build_name_hash(h), pdbID="t")
  assert (len(_vectorlist_points(kin, "mc")),
          len(_vectorlist_points(kin, "Calphas"))) == (2, 2)
  icode_str = pdb_str.replace("ALA A   2 ", "ALA A   1A").replace(
    "ALA A   3 ", "ALA A   2 ")
  assert links(icode_str) == (2, 2), links(icode_str)
  assert links(pdb_str, shift_last=(10, 0, 0)) == (1, 1)
  assert links(pdb_str, ca_only=True) == (0, 2)
  print("  exercise_backbone_links: OK")


def exercise_footer_dot_masters():
  """Dot types the footer switches must be masters probe2 emits here: the
  overlaps and H-bonds, with vdW contacts off (report_vdws=False)."""
  import re
  import mmtbx_probe_ext as probeExt
  from mmtbx.kinemage.validation import get_footer
  it = probeExt.InteractionType
  emitted = set(
    probeExt.DotScorer.interaction_type_name(t).replace("_", " ")
    for t in (it.SmallOverlap, it.Bump, it.BadBump, it.StandardHydrogenBond))
  switched = re.findall(r"@master \{([^}]*)\}", get_footer())
  dot_masters = [m for m in switched
                 if "contact" in m or "overlap" in m or "H-bond" in m]
  assert "H-bond" in dot_masters, dot_masters
  assert set(dot_masters) <= emitted, set(dot_masters) - emitted
  assert "{vdw contact}" in get_footer(vdw_dots=True)
  print("  exercise_footer_dot_masters: OK")


def exercise_run_vdw_dots():
  """vdw_dots=True adds vdW contact lists, and the footer switches them off;
  by default neither appears."""
  import tempfile, shutil
  from mmtbx.kinemage.validation import run
  tmp = tempfile.mkdtemp()
  try:
    pdb_file = os.path.join(tmp, "ala.pdb")
    with open(pdb_file, "w") as f:
      f.write(pdb_str)
    for vdw_dots in (False, True):
      out = os.path.join(tmp, "ala.kin")
      run([pdb_file, "keep_hydrogens=True", "out_file=%s" % out,
           "vdw_dots=%s" % vdw_dots])
      with open(out) as f:
        content = f.read()
      assert ("master={vdw contact}" in content) == vdw_dots, vdw_dots
      assert ("@master {vdw contact} off" in content) == vdw_dots, vdw_dots
  finally:
    shutil.rmtree(tmp)
  print("  exercise_run_vdw_dots: OK")


def exercise_run_output_name_and_inputs():
  """The output is named after the whole file name, spaces and extra dots
  included; a second model file is refused instead of silently dropped."""
  import tempfile, shutil
  from mmtbx.kinemage.validation import run
  from libtbx.utils import Sorry
  tmp = tempfile.mkdtemp()
  cwd = os.getcwd()
  try:
    sub = os.path.join(tmp, "dir with space")
    os.mkdir(sub)
    pdb_file = os.path.join(sub, "ala.refined.pdb")
    with open(pdb_file, "w") as f:
      f.write(pdb_str)
    os.chdir(tmp)
    out = run([pdb_file, "keep_hydrogens=True"])
    assert out == "ala.refined.kin", out
    assert os.path.exists(os.path.join(tmp, "ala.refined.kin"))
    second = os.path.join(tmp, "second.pdb")
    shutil.copy(pdb_file, second)
    for args in ([pdb_file, second], ["pdb=%s" % pdb_file, "pdb=%s" % second],
                 ["pdb=%s" % pdb_file, second], [pdb_file, "pdb=%s" % second]):
      try:
        run(args + ["keep_hydrogens=True"])
      except Sorry as e:
        assert "Only one model file" in str(e), str(e)
      else:
        raise AssertionError("Expected Sorry for %s" % args)
  finally:
    os.chdir(cwd)
    shutil.rmtree(tmp)
  print("  exercise_run_output_name_and_inputs: OK")


def exercise_run_multimodel():
  """A multi-model file gets one animatable group per MODEL on the command
  line, each with its own sticks and probe dots."""
  import tempfile, shutil
  from mmtbx.kinemage.validation import run
  atoms = [l for l in pdb_str.splitlines() if l.startswith("ATOM")]
  lines = [pdb_str.splitlines()[0]]
  for i_model in (1, 2):
    lines.append("MODEL %8d" % i_model)
    lines.extend(atoms)
    lines.append("ENDMDL")
  lines.append("END")
  tmp = tempfile.mkdtemp()
  try:
    pdb_file = os.path.join(tmp, "ens.pdb")
    out = os.path.join(tmp, "ens.kin")
    with open(pdb_file, "w") as f:
      f.write("\n".join(lines) + "\n")
    run([pdb_file, "keep_hydrogens=True", "out_file=%s" % out])
    with open(out) as f:
      content = f.read()
    groups = [l for l in content.splitlines() if l.startswith("@group")]
    assert groups == ["@group {m1 ens} dominant animate",
                      "@group {m2 ens} dominant animate"], groups
    assert content.count("@caption probe2") == 2
    assert len(_vectorlist_points(content, "Calphas")) == 4
  finally:
    shutil.rmtree(tmp)
  print("  exercise_run_multimodel: OK")


def run():
  print("Testing mmtbx.kinemage.validation:")
  exercise_helper_functions()
  exercise_footer_dot_masters()
  exercise_deleted_functions()
  exercise_altloc_handling()
  exercise_build_kinemage()
  exercise_make_multikin()
  exercise_het_ion_water()
  exercise_build_name_hash()
  exercise_same_residue()
  exercise_draw_residue_bonds()
  exercise_track_amino_acid_atom()
  exercise_track_rna_dna_atom()
  exercise_backbone_links()
  exercise_disulfide_bonds()
  exercise_make_multikin_with_ribbons()
  exercise_make_multikin_with_disulfide()
  exercise_build_kinemage_from_model()
  exercise_build_kinemage_from_model_with_hydrogens()
  exercise_build_kinemage_from_model_toggles()
  exercise_ribbon_rendering()
  exercise_ribbon_in_kinemage()
  exercise_probe_dots_unrestrained_ligand()
  exercise_probe_dots_ccd_ligand()
  exercise_probe_dots_ccd_ligand_and_dropped_residue()
  exercise_probe_dots_his_protonation()
  exercise_probe_dots_input_atom_names()
  exercise_run_flip_symmetric_amino_acids()
  exercise_build_kinemage_from_model_input_atom_names()
  exercise_run_with_ligand_cif()
  exercise_run_missing_file()
  exercise_run_vdw_dots()
  exercise_run_output_name_and_inputs()
  exercise_run_multimodel()
  print("All tests passed.")


if __name__ == "__main__":
  run()
