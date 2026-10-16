from __future__ import absolute_import, division, print_function
import time
from cctbx.array_family import flex
from libtbx.test_utils import approx_equal
import iotbx.pdb
import mmtbx.model
import mmtbx.solvent.ordered_solvent as ordered_solvent
import mmtbx.f_model
import math
from scitbx import matrix
from libtbx.utils import null_out
import libtbx.log
from libtbx import group_args

pdb_str = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
ATOM      1  N   GLY A   1       5.000   5.000   5.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       6.000   5.000   5.000  1.00 10.00           C
ATOM      3  C   GLY A   1       7.000   5.000   5.000  1.00 10.00           C
ATOM      4  O   GLY A   1       7.500   6.000   5.000  1.00 10.00           O
TER
END
"""

def exercise_added_solvent_atom_name():
  """
  Water added by the ordered-solvent machinery must have the oxygen
  right-justified in the PDB atom-name field, i.e. the element in column 14
  (" O  "), as the PDB spec requires for single-character elements. This calls
  add_solvent_to_model_inplace directly -- the exact call the ordered_solvent
  manager (phenix.refine / ligand pipeline) makes in _add_new_solvent, and
  which model.add_solvent also routes through. Regression test for the oxygen
  ending up in column 13 ("O   "), which coot and other parsers reject.
  """
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(source_info=None, lines=pdb_str.splitlines()))
  model.setup_scattering_dictionaries(scattering_table="wk1995")
  sites_frac = flex.vec3_double([(0.40, 0.40, 0.40), (0.60, 0.60, 0.60)])
  params = ordered_solvent.master_params().extract()
  ordered_solvent.add_solvent_to_model_inplace(
    sites=sites_frac, model=model, params=params)
  # print(model.model_as_pdb())
  water_lines = [l for l in model.model_as_pdb().splitlines()
                 if l.startswith(("ATOM", "HETATM")) and l[17:20] == "HOH"]
  assert len(water_lines) == 2, water_lines
  for line in water_lines:
    # PDB columns 13-16 (0-based 12:16) are the atom-name field; a
    # single-character element must sit in column 14 with a leading blank.
    assert line[12:16] == " O  ", \
      "water oxygen must be in column 14, got name field %r in:\n%s" % (
        line[12:16], line)

pdb_str_with_water = pdb_str.replace("END\n", """\
HETATM    5  O   HOH S   1      10.000  10.000  10.000  1.00 30.00           O
HETATM    6  O   HOH S   2      12.000  10.000  10.000  1.00 30.00           O
HETATM    7  O   HOH S   3      14.000  10.000  10.000  1.00 30.00           O
HETATM    8  O   HOH S   4      16.000  10.000  10.000  1.00 30.00           O
END
""")

def exercise_added_solvent_unique_serials():
  """
  Atom serial numbers must stay unique after the filter-then-add sequence the
  ordered_solvent manager runs every macro-cycle. Removing waters with
  model.select() leaves the survivors with their old serials, so new waters
  must not be numbered from model.size(). Regression test for duplicate
  PDB serials / _atom_site.id on waters in phenix.refine output (UR-16031).
  """
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(
      source_info=None, lines=pdb_str_with_water.splitlines()))
  model.setup_scattering_dictionaries(scattering_table="wk1995")
  # Emulate the "Filter" steps: drop two of the four waters.
  model = model.select(model.selection("not (chain S and resseq 2:3)"))
  # Emulate "Add new water".
  sites_frac = flex.vec3_double([(0.40, 0.40, 0.40), (0.60, 0.60, 0.60)])
  params = ordered_solvent.master_params().extract()
  ordered_solvent.add_solvent_to_model_inplace(
    sites=sites_frac, model=model, params=params)
  serials = [a.serial.strip() for a in model.get_hierarchy().atoms()]
  assert len(set(serials)) == len(serials), \
    "duplicate atom serials after add_solvent_to_model_inplace: %s" % serials
  pdb_serials = [l[6:11] for l in model.model_as_pdb().splitlines()
                 if l.startswith(("ATOM", "HETATM"))]
  assert len(set(pdb_serials)) == len(pdb_serials), \
    "duplicate serials in PDB output: %s" % pdb_serials

def exercise_added_solvent_merges_into_existing_chain():
  """
  New waters added to a model that already has a water chain with the same
  id must join that chain object, not be appended as a second chain object
  with the same id. A second chain object shows up as an extra label_asym_id
  for the same auth_asym_id in mmCIF output (one per solvent round), which
  confuses downstream tools (UR-16031, PDB-REDO).
  """
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(
      source_info=None, lines=pdb_str_with_water.splitlines()))
  model.setup_scattering_dictionaries(scattering_table="wk1995")
  sites_frac = flex.vec3_double([(0.40, 0.40, 0.40), (0.60, 0.60, 0.60)])
  params = ordered_solvent.master_params().extract()
  ordered_solvent.add_solvent_to_model_inplace(
    sites=sites_frac, model=model, params=params)
  chain_ids = [c.id for c in model.get_hierarchy().only_model().chains()]
  assert chain_ids == ["A", "S"], chain_ids
  water_chain = model.get_hierarchy().only_model().chains()[-1]
  assert water_chain.residue_groups_size() == 6, \
    water_chain.residue_groups_size()
  # hierarchy and xray_structure must stay in the same atom order
  assert approx_equal(
    model.get_hierarchy().atoms().extract_xyz(),
    model.get_xray_structure().sites_cart())
  # no chain break inside the merged water chain
  assert "BREAK" not in model.model_as_pdb(), model.model_as_pdb()
  # one label_asym_id for all waters of chain S in mmCIF
  cif_block = model.get_hierarchy().as_cif_block()
  water_label_asym_ids = set(
    la for la, comp in zip(cif_block["_atom_site.label_asym_id"],
                           cif_block["_atom_site.label_comp_id"])
    if comp == "HOH")
  assert len(water_label_asym_ids) == 1, water_label_asym_ids

def exercise_added_solvent_water_chain_not_last():
  """
  When the existing water chain is not the last chain, new waters must still
  land at the end of the atom sequence (as a separate chain object), because
  add_solvent_to_model_inplace extends the xray_structure, the new-solvent
  selection and the refinement flags at the end.
  """
  pdb_str_water_then_ligand = pdb_str_with_water.replace("END\n", """\
HETATM    9 NA    NA L   1      18.000  18.000  18.000  1.00 20.00          NA
END
""")
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(
      source_info=None, lines=pdb_str_water_then_ligand.splitlines()))
  model.setup_scattering_dictionaries(scattering_table="wk1995")
  sites_frac = flex.vec3_double([(0.40, 0.40, 0.40), (0.60, 0.60, 0.60)])
  params = ordered_solvent.master_params().extract()
  new_sel = ordered_solvent.add_solvent_to_model_inplace(
    sites=sites_frac, model=model, params=params)
  atoms = model.get_hierarchy().atoms()
  assert list(new_sel) == [False]*9 + [True]*2, list(new_sel)
  assert [a.parent().resname for a in atoms.select(new_sel)] == ["HOH"]*2
  assert approx_equal(
    atoms.extract_xyz(), model.get_xray_structure().sites_cart())

def exercise_water_maps_from_working_reflections():
  # the water-picking maps (maps._get_real_map) are computed from the working
  # reflections only, so the free set does not guide where waters go; the
  # model map (Fmodel, for the CC filter) from the same reflections
  from cctbx import maptbx, miller
  from mmtbx.regression.llgi_test_utils import build_fmodel
  fmodel = build_fmodel(30, 2.2, seed=3)
  free = fmodel.r_free_flags().data()
  assert 0 < free.count(True) < free.size()
  m = ordered_solvent.maps.__new__(ordered_solvent.maps)
  m.fmodel = fmodel
  m.e_map = fmodel.electron_density_map_for_model_building()
  cs = fmodel.xray_structure.crystal_symmetry()
  m.crystal_gridding = maptbx.crystal_gridding(unit_cell=cs.unit_cell(),
    space_group_info=cs.space_group_info(),
    symmetry_flags=maptbx.use_space_group_symmetry, step=0.6)
  for map_type in ["2mFobs-DFmodel", "mFobs-DFmodel", "Fmodel"]:
    work = m.e_map.map_coefficients(map_type=map_type, fill_missing=False,
      isotropize=True).select(~free)
    ref = miller.fft_map(crystal_gridding=m.crystal_gridding,
      fourier_coefficients=work)
    ref.apply_sigma_scaling()
    assert approx_equal(m._get_real_map(map_type=map_type),
      ref.real_map_unpadded())

def exercise_added_solvent_extends_torsion_flags():
  """
  New solvent must extend the torsion-angle refinement flags (present with
  simulated_annealing_torsion) like the other per-atom flags, otherwise the
  next model.select() fails on the short array.
  """
  from mmtbx.refinement import refinement_flags
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(source_info=None, lines=pdb_str.splitlines()))
  model.setup_scattering_dictionaries(scattering_table="wk1995")
  n = model.size()
  model.set_refinement_flags(refinement_flags.manager(
    individual_sites     = True,
    torsion_angles       = True,
    sites_individual     = flex.bool(n, True),
    sites_torsion_angles = flex.bool(n, True)))
  sites_frac = flex.vec3_double([(0.40, 0.40, 0.40), (0.60, 0.60, 0.60)])
  params = ordered_solvent.master_params().extract()
  ordered_solvent.add_solvent_to_model_inplace(
    sites=sites_frac, model=model, params=params)
  sta = model.refinement_flags.sites_torsion_angles
  assert list(sta) == [True]*model.size(), (list(sta), model.size())
  model.select(flex.bool(model.size(), True))

# Gln-Asn-Tyr with H atoms
peptide_h_str = """\
ATOM      1  N   GLN A   1      17.191   7.640  11.852  1.00 10.38           N
ATOM      2  CA  GLN A   1      18.307   8.180  12.621  1.00 11.39           C
ATOM      3  C   GLN A   1      19.631   7.587  12.153  1.00 11.52           C
ATOM      4  O   GLN A   1      19.805   6.365  12.035  1.00 12.05           O
ATOM      5  CB  GLN A   1      18.093   8.002  14.128  1.00 11.96           C
ATOM      6  CG  GLN A   1      16.866   8.769  14.628  1.00 10.81           C
ATOM      7  CD  GLN A   1      16.381   8.233  15.935  1.00 13.10           C
ATOM      8  OE1 GLN A   1      15.811   7.144  15.983  1.00 10.65           O
ATOM      9  NE2 GLN A   1      16.586   9.006  17.020  1.00 12.30           N
ATOM     10  H1  GLN A   1      17.464   7.449  11.027  1.00 10.38           H
ATOM     11  H2  GLN A   1      16.891   6.900  12.244  1.00 10.38           H
ATOM     12  H3  GLN A   1      16.537   8.242  11.816  1.00 10.38           H
ATOM     13  HA  GLN A   1      18.358   9.137  12.474  1.00 11.39           H
ATOM     14  HB2 GLN A   1      18.872   8.333  14.602  1.00 11.96           H
ATOM     15  HB3 GLN A   1      17.962   7.061  14.322  1.00 11.96           H
ATOM     16  HG2 GLN A   1      17.098   9.703  14.748  1.00 10.81           H
ATOM     17  HG3 GLN A   1      16.150   8.686  13.979  1.00 10.81           H
ATOM     18 HE21 GLN A   1      16.324   8.739  17.794  1.00 12.30           H
ATOM     19 HE22 GLN A   1      16.979   9.767  16.938  1.00 12.30           H
ATOM     20  N   ASN A   2      20.551   8.483  11.837  1.00 11.99           N
ATOM     21  CA  ASN A   2      21.868   8.129  11.299  1.00 12.30           C
ATOM     22  C   ASN A   2      22.891   8.580  12.305  1.00 13.40           C
ATOM     23  O   ASN A   2      23.256   9.762  12.355  1.00 13.92           O
ATOM     24  CB  ASN A   2      22.102   8.835   9.974  1.00 12.13           C
ATOM     25  CG  ASN A   2      20.998   8.554   8.984  1.00 12.77           C
ATOM     26  OD1 ASN A   2      20.835   7.423   8.532  1.00 14.27           O
ATOM     27  ND2 ASN A   2      20.232   9.566   8.660  1.00 10.07           N
ATOM     28  H   ASN A   2      20.440   9.331  11.925  1.00 11.99           H
ATOM     29  HA  ASN A   2      21.943   7.176  11.133  1.00 12.30           H
ATOM     30  HB2 ASN A   2      22.138   9.793  10.124  1.00 12.13           H
ATOM     31  HB3 ASN A   2      22.939   8.527   9.591  1.00 12.13           H
ATOM     32 HD21 ASN A   2      19.589   9.456   8.100  1.00 10.07           H
ATOM     33 HD22 ASN A   2      20.372  10.340   9.008  1.00 10.07           H
ATOM     34  N   TYR A   3      23.329   7.636  13.128  1.00 14.70           N
ATOM     35  CA  TYR A   3      24.196   7.963  14.280  1.00 15.18           C
ATOM     36  C   TYR A   3      25.640   8.150  13.866  1.00 15.91           C
ATOM     37  O   TYR A   3      26.078   7.630  12.836  1.00 15.76           O
ATOM     38  CB  TYR A   3      24.098   6.884  15.350  1.00 15.35           C
ATOM     39  CG  TYR A   3      22.702   6.748  15.883  1.00 14.45           C
ATOM     40  CD1 TYR A   3      22.247   7.575  16.901  1.00 14.80           C
ATOM     41  CD2 TYR A   3      21.808   5.840  15.308  1.00 15.68           C
ATOM     42  CE1 TYR A   3      20.941   7.468  17.397  1.00 14.33           C
ATOM     43  CE2 TYR A   3      20.517   5.725  15.777  1.00 13.46           C
ATOM     44  CZ  TYR A   3      20.084   6.548  16.812  1.00 15.09           C
ATOM     45  OH  TYR A   3      18.803   6.408  17.272  1.00 14.39           O
ATOM     46  OXT TYR A   3      26.395   8.818  14.593  1.00 17.49           O
ATOM     47  H   TYR A   3      23.145   6.799  13.051  1.00 14.70           H
ATOM     48  HA  TYR A   3      23.890   8.801  14.661  1.00 15.18           H
ATOM     49  HB2 TYR A   3      24.684   7.113  16.088  1.00 15.35           H
ATOM     50  HB3 TYR A   3      24.362   6.032  14.969  1.00 15.35           H
ATOM     51  HD1 TYR A   3      22.820   8.213  17.261  1.00 14.80           H
ATOM     52  HD2 TYR A   3      22.088   5.306  14.600  1.00 15.68           H
ATOM     53  HE1 TYR A   3      20.655   8.002  18.103  1.00 14.33           H
ATOM     54  HE2 TYR A   3      19.938   5.100  15.403  1.00 13.46           H
ATOM     55  HH  TYR A   3      18.433   7.160  17.325  1.00 14.39           H
"""

def get_xyz(lines, resname, name):
  for l in lines.splitlines():
    if l[17:20]==resname and l[12:16].strip()==name:
      return matrix.col([float(l[30+8*i:38+8*i]) for i in range(3)])
  raise RuntimeError(name)

def hoh_line(i, xyz, name=" O  ", element="O", chain="S", altloc=" ",
             occ=1.0):
  return "HETATM%5d %s%sHOH %s%4d    %8.3f%8.3f%8.3f%6.2f 20.00          %2s" % (
    900+i, name, altloc, chain, i, xyz[0], xyz[1], xyz[2], occ, element)

def water_with_h(i, o, away_from, chain="S"):
  """ Water O at o with two H pointing away from site away_from """
  u = (o - away_from).normalize()
  ref = matrix.col((0,0,1))
  if abs(u.dot(ref)) > 0.9: ref = matrix.col((1,0,0))
  v = u.cross(ref).normalize()
  a = math.radians(104.5/2)
  h1 = o + 0.96*(u*math.cos(a) + v*math.sin(a))
  h2 = o + 0.96*(u*math.cos(a) - v*math.sin(a))
  return [hoh_line(i, o, chain=chain),
          hoh_line(i, h1, name=" H1 ", element="H", chain=chain),
          hoh_line(i, h2, name=" H2 ", element="H", chain=chain)]

def get_model_h(water_lines, cryst1="CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1"):
  pdb = cryst1 + "\n" + peptide_h_str + "\n".join(water_lines) + "\n"
  return mmtbx.model.manager(
    model_input = iotbx.pdb.input(source_info=None, lines=pdb), log=null_out())

def kept_waters(model):
  return sorted([int(rg.resseq) for rg in model.get_hierarchy().residue_groups()
    if rg.atom_groups()[0].resname=="HOH"])

def exercise_filter_by_distance_h():
  """
  Distance filter with H atoms: water too close to H bonded to carbon is
  clash; polar H can H-bond with water; own H of water are ignored; water too
  close to non-H atom is removed also without altlocs.
  """
  P = peptide_h_str
  g = get_xyz
  def along(a, b, d): return b + (b-a).normalize()*d
  w1 = along(g(P,"TYR","CD1"), g(P,"TYR","HD1"), 1.8)
  lines = [
    # 1: 1.8 A from non-polar HD1 (2.7 A from CD1): removed
    hoh_line(1, w1),
    # 2: only partner is 1 that is removed: removed
    hoh_line(2, along(g(P,"TYR","HD1"), w1, 2.8)),
    # 3: H-bond with polar HD21 (1.8 A), 2.8 A from ND2: kept
    hoh_line(3, along(g(P,"ASN","ND2"), g(P,"ASN","HD21"), 1.8)),
    # 4: 1.3 A from polar HE21: removed
    hoh_line(4, along(g(P,"GLN","NE2"), g(P,"GLN","HE21"), 1.3)),
    # 6: 1.5 A from OE1 (non-H): removed
    hoh_line(6, along(g(P,"GLN","CD"), g(P,"GLN","OE1"), 1.5))]
  # 5: water with own H, H-bond to OD1 (2.8 A): kept
  od1 = g(P,"ASN","OD1")
  lines.extend(water_with_h(5, along(g(P,"ASN","CG"), od1, 2.8),
    away_from=od1))
  m = get_model_h(lines)
  r = ordered_solvent.filter_by_distance(m.deep_copy())
  assert kept_waters(r) == [3, 5], kept_waters(r)
  # thresholds are parameters
  r = ordered_solvent.filter_by_distance(m.deep_copy(),
    dist_min_h_nonpolar=1.8, dist_min_h_polar=1.3, dist_min=1.4)
  assert kept_waters(r) == [1, 2, 3, 4, 5, 6], kept_waters(r)
  # water that must be kept is kept
  fixed = m.selection("resname HOH and resseq 4")
  r = ordered_solvent.filter_by_distance(m.deep_copy(),
    fixed_water_selection=fixed)
  assert kept_waters(r) == [3, 4, 5], kept_waters(r)

def exercise_filter_by_distance_matches_adding():
  """
  Distance filter does not remove what is added: a polar atom in another
  alternative conformation is a partner, and distances shorter than the
  exclusion distance by less than filter_distance_tolerance are accepted.
  """
  P = peptide_h_str
  g = get_xyz
  def along(a, b, d): return b + (b-a).normalize()*d
  od1 = g(P,"ASN","OD1")
  w1 = along(g(P,"ASN","CG"), od1, 2.8) # H-bond to OD1
  w2 = along(od1, w1, 2.8)              # only partner is water 1
  # partner with another label
  m = get_model_h([hoh_line(1, w1, altloc="A", occ=0.5),
                   hoh_line(2, w2, altloc="B", occ=0.5)])
  r = ordered_solvent.filter_by_distance(m.deep_copy())
  assert kept_waters(r) == [1, 2], kept_waters(r)
  # no partner at all
  m = get_model_h([hoh_line(2, w2)])
  r = ordered_solvent.filter_by_distance(m.deep_copy())
  assert kept_waters(r) == [], kept_waters(r)
  # an alternative position of the water is not a partner: two positions
  # 1.2 A apart...
  far = matrix.col((35., 35., 35.))
  m = get_model_h([hoh_line(1, far, altloc="A", occ=0.5),
                   hoh_line(2, far+matrix.col((1.2,0,0)), altloc="B", occ=0.5)])
  r = ordered_solvent.filter_by_distance(m.deep_copy())
  assert kept_waters(r) == [], kept_waters(r)
  # ...water 1 A from its own symmetry copy (two-fold axis along b)
  m = get_model_h([hoh_line(1, matrix.col((0.5, 35., 0.)), occ=0.5)],
    cryst1="CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1 2 1")
  r = ordered_solvent.filter_by_distance(m.deep_copy())
  assert kept_waters(r) == [], kept_waters(r)
  # ...but with a partner (water 2 on the axis) it is an alternative of its
  # copy and stays; at full occupancy it is not
  for occ, expected in [(0.5, [1, 2]), (1.0, [])]:
    m = get_model_h([hoh_line(1, matrix.col((0.5, 35., 0.)), occ=occ),
                     hoh_line(2, matrix.col((0., 37.76, 0.)), occ=0.5)],
      cryst1="CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1 2 1")
    r = ordered_solvent.filter_by_distance(m.deep_copy())
    assert kept_waters(r) == expected, (occ, kept_waters(r))
  # two waters present together: slightly closer than allowed, much closer
  tol = ordered_solvent.filter_distance_tolerance
  alt = ordered_solvent.exclusion_distances(1.8, 2.0, 1.5).alt
  for d, expected in [(alt-tol/2, [1, 2]), (alt-2*tol, [1])]:
    m = get_model_h([hoh_line(1, w1),
                     hoh_line(2, along(od1, w1, d), occ=0.5)])
    r = ordered_solvent.filter_by_distance(m.deep_copy())
    assert kept_waters(r) == expected, (d, kept_waters(r))

def exercise_remove_weak():
  """
  Map filter: water with low map value stays if the difference map computed
  without it has a peak that water is added at.
  """
  cryst1 = "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1"
  P = peptide_h_str
  oe1, cd = get_xyz(P,"GLN","OE1"), get_xyz(P,"GLN","CD")
  oh, cz = get_xyz(P,"TYR","OH"), get_xyz(P,"TYR","CZ")
  real  = hoh_line(1, oe1 + (oe1-cd).normalize()*2.8)
  false = hoh_line(2, oh + (oh-cz).normalize()*2.7)
  model_true = get_model_h([real], cryst1=cryst1)
  model = get_model_h([real, false], cryst1=cryst1)
  fmodel = get_fmodel(model_true, model, d_min=1.5)
  params = ordered_solvent.master_params().extract()
  o = get_manager_stub(model, fmodel, params)
  n = model.size()
  weak = {n-2: flex.size_t([n-2]), n-1: flex.size_t([n-1])}
  selection = flex.bool(n, True)
  o._remove_weak(weak = weak, selection = selection)
  assert selection[n-2] and not selection[n-1]
  assert selection.count(False) == 1
  # water already removed for another reason is not considered
  selection = flex.bool(n, True)
  selection[n-1] = False
  o._remove_weak(weak = weak, selection = selection)
  assert selection[n-2] and selection.count(False) == 1
  # the model in fmodel is as it was
  assert approx_equal(fmodel.xray_structure.scatterers().extract_occupancies(),
    model.get_xray_structure().scatterers().extract_occupancies())

def exercise_score_atom():
  """
  Map test of one water: water that fails it stays a candidate (weak) for
  the check against the difference map computed without it, whichever of
  map correlation and map value it fails, unless the difference map at it
  is strongly negative.
  """
  from cctbx import crystal
  flex.set_random_seed(0)
  cs = crystal.symmetry((10, 10, 10, 90, 90, 90), "P1")
  n_real = (20, 20, 20)
  def get_map(value = None):
    if(value is None): m = flex.random_double(20*20*20) + 2
    else:              m = flex.double(20*20*20, value)
    m.reshape(flex.grid(n_real))
    return m
  o = ordered_solvent.maps.__new__(ordered_solvent.maps)
  o.crystal_symmetry, o.radius = cs, 2.0
  o.difference_map_sigma, o.data_map_sigma = 1., 1.
  o.model_map = get_map()
  atom = group_args(xyz = (5, 5, 5), occ = 1.)
  # good water
  o.data_map, o.difference_map = o.model_map, get_map(0.)
  r = o.score_atom(atom = atom, min_cc = 0.7, min_value = 1.0)
  assert r.result and not r.weak
  # low map value only
  r = o.score_atom(atom = atom, min_cc = 0.7, min_value = 4.0)
  assert not r.result and r.weak
  # low map correlation only
  o.data_map = get_map()
  r = o.score_atom(atom = atom, min_cc = 0.7, min_value = 1.0)
  assert r.cc < 0.5 and r.value_2 > 1.0
  assert not r.result and r.weak
  # negative difference map: not a candidate
  o.difference_map = get_map(-5.)
  r = o.score_atom(atom = atom, min_cc = 0.7, min_value = 1.0)
  assert not r.result and not r.weak
  o.data_map = o.model_map
  r = o.score_atom(atom = atom, min_cc = 0.7, min_value = 1.0)
  assert not r.result and not r.weak
  # negative difference map that is nothing compared to the density (nearly
  # exact model: the rms of the difference map is tiny): good water
  o.difference_map_sigma = 1.e-3
  r = o.score_atom(atom = atom, min_cc = 0.7, min_value = 1.0)
  assert r.result and not r.weak

def exercise_maps_grid():
  """
  Maps for water update: grid step is a third of the resolution (0.6 A at
  most), map value at water is by tricubic interpolation. At 1 A it is the
  value on a much finer grid within 5%. On 0.6 A grid with linear
  interpolation (as it was) it is lower by more than 10% for water between
  grid points.
  """
  cryst1 = "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1"
  P = peptide_h_str
  oe1, cd = get_xyz(P,"GLN","OE1"), get_xyz(P,"GLN","CD")
  model = get_model_h([hoh_line(1, oe1 + (oe1-cd).normalize()*2.8)],
    cryst1 = cryst1)
  uc = model.crystal_symmetry().unit_cell()
  water = model.get_hierarchy().atoms()[model.size()-1]
  def get_maps(fmodel, grid_step = None):
    return ordered_solvent.maps(
      fmodel               = fmodel,
      model                = model,
      mask_atoms_selection = None,
      difference_map_type  = "mFobs-DFmodel",
      model_map_type       = "Fmodel",
      data_map_type        = "2mFobs-DFmodel",
      grid_step            = grid_step)
  assert approx_equal(ordered_solvent.map_grid_step(d_min = 0.9), 0.3)
  assert approx_equal(ordered_solvent.map_grid_step(d_min = 3.0), 0.6)
  fmodel = get_fmodel(model, model, d_min=1.0)
  m = get_maps(fmodel)
  # the resolution of the data set is 1 A within rounding
  assert approx_equal(m.grid_step, fmodel.f_obs().d_min()/3)
  assert abs(m.grid_step-1/3.) < 0.01, m.grid_step
  value = m.score_atom(atom = water, min_cc = 0.7, min_value = 1.0).value_2
  site_frac = uc.fractionalize(water.xyz)
  reference = get_maps(fmodel, grid_step = 0.1).data_map.tricubic_interpolation(
    site_frac)
  assert reference > 3
  assert abs(value/reference-1) < 0.05, value/reference
  coarse = get_maps(fmodel, grid_step = 0.6).data_map.eight_point_interpolation(
    site_frac)
  assert coarse/reference < 0.9, coarse/reference
  #
  fmodel = get_fmodel(model, model, d_min=3.0)
  assert approx_equal(get_maps(fmodel).grid_step, 0.6)

def exercise_filter_map():
  """
  Map filter: water that fails the map correlation test stays only if the
  difference map computed without it has a peak at it, one water per peak.
  All water fails the test here (threshold above 1). Kept: water at its
  density. Removed: half occupied water 0.8 and 1.6 A from true water (on the
  slope of its peak; water is added at the peak instead), two water 0.3 A to
  either side of one true water (one peak: one stays), water with no density.
  The same with the final clean up (filter_only). The filter is on
  whatever R-work is: water with no density is removed from otherwise
  exact model, and nothing is removed from exact model (default thresholds).
  """
  cryst1 = "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1"
  P = peptide_h_str
  oe1, cd = get_xyz(P,"GLN","OE1"), get_xyz(P,"GLN","CD")
  oh, cz = get_xyz(P,"TYR","OH"), get_xyz(P,"TYR","CZ")
  w1 = oe1 + (oe1-cd).normalize()*2.8
  w2 = oh + (oh-cz).normalize()*2.7
  w3, w4 = matrix.col((3, 16, 3)), matrix.col((15, 15, 15))
  x = matrix.col((1, 0, 0))
  perp = (w1-oe1).normalize().cross(matrix.col((0, 0, 1))).normalize()
  model_true = get_model_h(
    [hoh_line(i+1, w) for i, w in enumerate([w1, w2, w3])], cryst1 = cryst1)
  for mode in ["every_macro_cycle", "filter_only"]:
    model = get_model_h([
      hoh_line(1, w1+perp*0.8, altloc="A", occ=0.5),
      hoh_line(1, w1+perp*1.6, altloc="B", occ=0.5),
      hoh_line(2, w2),
      hoh_line(3, w3+x*0.3, altloc="A", occ=0.5),
      hoh_line(3, w3-x*0.3, altloc="B", occ=0.5),
      hoh_line(4, w4)], cryst1 = cryst1)
    fmodel = get_fmodel(model_true, model, d_min=1.0)
    params = ordered_solvent.master_params().extract()
    params.mode = mode
    params.secondary_map_and_map_cc_filter.poor_cc_threshold = 1.01
    o = get_manager_stub(model, fmodel, params)
    o._filter(filter_map = True)
    kept = [(a.parent().parent().resseq_as_int(), a.parent().altloc)
      for a in o.model.get_hierarchy().atoms()
      if a.parent().resname == "HOH" and a.element.strip() == "O"]
    assert len(kept) == 2, kept
    assert kept[0] == (2, ""), kept
    assert kept[1][0] == 3, kept
  #
  model = get_model_h([hoh_line(1, w1), hoh_line(2, w2), hoh_line(3, w3),
    hoh_line(4, w4, occ=0.3)], cryst1 = cryst1)
  fmodel = get_fmodel(model_true, model, d_min=1.0)
  assert fmodel.r_work() < 0.05, fmodel.r_work()
  o = get_manager_stub(model, fmodel, ordered_solvent.master_params().extract())
  o._filter(filter_map = True)
  assert kept_waters(o.model) == [1, 2, 3]
  #
  model = get_model_h([hoh_line(1, w1), hoh_line(2, w2), hoh_line(3, w3)],
    cryst1 = cryst1)
  fmodel = get_fmodel(model_true, model, d_min=1.0)
  assert fmodel.r_work() < 0.01, fmodel.r_work()
  o = get_manager_stub(model, fmodel, ordered_solvent.master_params().extract())
  o._filter(filter_map = True)
  assert kept_waters(o.model) == [1, 2, 3]

def exercise_maps_without_free_reflections():
  """
  Maps of water update (difference map, data map and model map) are
  computed from working reflections only: free reflections decide neither
  where water is added nor which water stays.
  """
  cryst1 = "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1"
  model = get_model_h([hoh_line(1, matrix.col((3,3,3)))], cryst1 = cryst1)
  model_true = get_model_h([hoh_line(1, matrix.col((3,3,3))),
    hoh_line(2, matrix.col((3,16,3)))], cryst1 = cryst1)
  fmodel = get_fmodel(model_true, model, d_min=2.0)
  free = fmodel.r_free_flags().data()
  assert 0 < free.count(True) < free.size()
  o = get_manager_stub(model, fmodel,
    ordered_solvent.master_params().extract())
  m = o._get_maps()
  e_map = fmodel.electron_density_map()
  for map_type in ["mFobs-DFmodel", "2mFobs-DFmodel", "Fmodel"]:
    mc_all = e_map.map_coefficients(map_type = map_type, fill_missing = False,
      isotropize = True, exclude_free_r_reflections = False)
    assert mc_all.indices().all_eq(fmodel.f_obs().indices())
    mc = mc_all.select(~free)
    fft_map = mc.fft_map(crystal_gridding = m.crystal_gridding)
    fft_map.apply_sigma_scaling()
    assert approx_equal(m._get_real_map(map_type = map_type)[0],
      fft_map.real_map_unpadded())
  # anomalous data, flags of Friedel mates differ: neither a free reflection
  # nor its mate is used
  f_obs = abs(model_true.get_xray_structure().structure_factors(d_min = 2.0,
    anomalous_flag = True).f_calc())
  flags = f_obs.customized_copy(data = flex.random_bool(f_obs.size(), 0.1))
  fmodel = mmtbx.f_model.manager(f_obs = f_obs, r_free_flags = flags,
    xray_structure = model.get_xray_structure())
  m = get_manager_stub(model, fmodel,
    ordered_solvent.master_params().extract())._get_maps()
  free = flags.select(flags.data()).as_non_anomalous_set(
    ).unique_under_symmetry()
  for map_type in ["mFobs-DFmodel", "2mFobs-DFmodel", "Fmodel"]:
    mc = m._work_coefficients(map_type = map_type)
    assert 0 < mc.indices().size() < f_obs.indices().size() - \
      flags.data().count(True)
    mc = mc.as_non_anomalous_set().unique_under_symmetry()
    assert mc.common_set(free).indices().size() == 0

def exercise_filter_map_default_thresholds():
  """
  Map filter with default thresholds, true water at two sites, three water
  in the model. Water at true site stays. Water of occupancy 0.2 that is
  0.8 A from true site (on the slope of its peak: low map correlation, no
  negative difference density) goes to the check against the difference map
  computed without it, where the peak is at the true site and not at it:
  removed. Water of occupancy 0.5 that is 1.6 A from true site is in
  negative difference density: removed without that check.
  The outcome is the same for any choice of free reflections (40 random
  choices tried): the values that decide are far from the thresholds (map
  correlation 0.05...0.26 for 0.7; difference map at the first water
  2.0...3.6 rms and at the true one -2.3...1.5 rms with 0.05 of its density
  at most, for -3 rms and 0.1 of the density).
  """
  cryst1 = "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1"
  P = peptide_h_str
  oe1, cd = get_xyz(P,"GLN","OE1"), get_xyz(P,"GLN","CD")
  oh, cz = get_xyz(P,"TYR","OH"), get_xyz(P,"TYR","CZ")
  w1 = oe1 + (oe1-cd).normalize()*2.8
  w2 = oh + (oh-cz).normalize()*2.7
  perp = (w1-oe1).normalize().cross(matrix.col((0, 0, 1))).normalize()
  model_true = get_model_h([hoh_line(1, w1), hoh_line(2, w2)],
    cryst1 = cryst1)
  for mode in ["every_macro_cycle", "filter_only"]:
    model = get_model_h([
      hoh_line(1, w1+perp*0.8, altloc="A", occ=0.2),
      hoh_line(1, w1+perp*1.6, altloc="B", occ=0.5),
      hoh_line(2, w2)], cryst1 = cryst1)
    fmodel = get_fmodel(model_true, model, d_min=1.5)
    params = ordered_solvent.master_params().extract()
    params.mode = mode
    o = get_manager_stub(model, fmodel, params)
    mfp = params.secondary_map_and_map_cc_filter
    weak = []
    for a in model.get_hierarchy().atoms():
      if(a.parent().resname != "HOH"): continue
      r = o._get_maps().score_atom(atom = a, min_cc = mfp.poor_cc_threshold,
        min_value = mfp.poor_map_value_threshold)
      if(a.parent().altloc == ""): assert r.result
      else:
        assert r.cc < mfp.poor_cc_threshold and not r.result, r.cc
        weak.append(r.weak)
    # the nearer one goes to the check against the difference map
    assert weak == [True, False], weak
    o._filter(filter_map = True)
    assert kept_waters(o.model) == [2]

def exercise_filter_map_low_resolution_and_neutron():
  """
  Map filter, exact model, all water sent to the check against the
  difference map computed without it (map value threshold of 100), final
  clean up mode. All water stays: at 2.79 A with X-ray data and H on water
  (the peaks are 0.1...0.4 A from O: further than omit_peak_max_dist, which
  is set to 0.05 A here, and within a third of the resolution), and with
  neutron data, D2O and H2O at 2.5 A (the peak is at the scattering centre
  of the molecule: the map value at O is used).
  Water 3 and 4 are 3 A apart: if they are 2.6 A apart, their two peaks
  merge into one for some choices of free reflections, and one peak keeps
  one water.
  """
  cryst1 = "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1"
  P = peptide_h_str
  oe1, cd = get_xyz(P,"GLN","OE1"), get_xyz(P,"GLN","CD")
  oh, cz = get_xyz(P,"TYR","OH"), get_xyz(P,"TYR","CZ")
  w1 = oe1 + (oe1-cd).normalize()*2.8
  w2 = oh + (oh-cz).normalize()*2.7
  w3 = matrix.col((3, 16, 3))
  w4 = w3 + matrix.col((0, 0, 3.0))
  def water_lines(deuterium):
    result = []
    for i, (w, away) in enumerate([(w1, oe1), (w2, oh),
        (w3, matrix.col((3,16,0))), (w4, matrix.col((3,16,9)))]):
      lines = water_with_h(i+1, w, away)
      if(deuterium):
        lines = [lines[0]] + [l.replace(" H1 ", " D1 ").replace(
          " H2 ", " D2 ")[:76]+" D" for l in lines[1:]]
      result.extend(lines)
    return result
  for table, deuterium, d_min in [("n_gaussian", False, 2.79),
                                  ("neutron",    True,  2.5),
                                  ("neutron",    False, 2.5)]:
    model_true = get_model_h(water_lines(deuterium), cryst1 = cryst1)
    model      = get_model_h(water_lines(deuterium), cryst1 = cryst1)
    for m in [model_true, model]:
      m.setup_scattering_dictionaries(scattering_table = table)
    fmodel = get_fmodel(model_true, model, d_min = d_min)
    params = ordered_solvent.master_params().extract()
    params.mode = "filter_only"
    params.secondary_map_and_map_cc_filter.poor_map_value_threshold = 100
    params.secondary_map_and_map_cc_filter.omit_peak_max_dist = 0.05
    o = get_manager_stub(model, fmodel, params)
    o.is_neutron_scat_table = (table == "neutron")
    o._filter(filter_map = True)
    assert kept_waters(o.model) == [1, 2, 3, 4], (table, deuterium, d_min,
      kept_waters(o.model))

def exercise_no_duplicate_water_h_restraints():
  """ Adding water must not add restraints again for existing water with H """
  P = peptide_h_str
  oe1, cd = get_xyz(P,"GLN","OE1"), get_xyz(P,"GLN","CD")
  m = get_model_h(water_with_h(1, oe1 + (oe1-cd).normalize()*2.8,
    away_from=oe1))
  m.process(make_restraints=True)
  n_angles = m.get_restraints_manager().geometry.angle_proxies.size()
  params = ordered_solvent.master_params().extract()
  for k in range(2):
    ordered_solvent.add_solvent_to_model_inplace(model=m, params=params,
      sites=flex.vec3_double([(0.8+k*0.05, 0.8, 0.8)]))
  assert m.get_restraints_manager().geometry.angle_proxies.size() == n_angles

def get_fmodel(model_true, model, d_min):
  xrs = model_true.get_xray_structure()
  f_obs = abs(xrs.structure_factors(d_min=d_min).f_calc())
  r_free_flags = f_obs.generate_r_free_flags()
  fmodel = mmtbx.f_model.manager(
    f_obs          = f_obs,
    r_free_flags   = r_free_flags,
    xray_structure = model.get_xray_structure())
  fmodel.update_all_scales()
  return fmodel

def get_manager_stub(model, fmodel, params, use_neutron_distances=None):
  """ manager without running the pipeline, to call its steps directly """
  o = ordered_solvent.manager.__new__(ordered_solvent.manager)
  o.model, o.fmodel, o.params, o.log = model, fmodel, params, null_out()
  o._maps, o._model_state, o.n_water = None, None, None
  o.new_solvent_selection = None
  o._labelled_selection = None
  o._saved_occ, o._saved_u_iso = None, None
  o._released_sites = set()
  o.water_state = ordered_solvent.water_state()
  o.model_size_init = model.size()
  o.is_neutron_scat_table = False
  o.use_neutron_distances = use_neutron_distances
  o.ma = libtbx.log.manager(log = o.log)
  return o

def exercise_build_h():
  """
  H atoms are built for water in different chains (used to crash) and for
  water with alternative conformations: each conformer gets its own H; a
  conformer without H peaks gets none.
  """
  cryst1 = "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1"
  w1 = water_with_h(1, matrix.col((5,5,5)), matrix.col((5,5,0)), chain="A")
  w2 = water_with_h(2, matrix.col((5,14,5)), matrix.col((5,14,0)), chain="S")
  w3 = [hoh_line(3, matrix.col((14,4,4)), chain="S", altloc="A", occ=0.5),
        hoh_line(3, matrix.col((14,4.8,4)), chain="S", altloc="B", occ=0.5)]
  # water with alternative conformations 1.5 A apart, both with H
  w4 = []
  for altloc, x in [("A", 13.), ("B", 14.5)]:
    for l in water_with_h(4, matrix.col((x,14,14)), matrix.col((x,14,0)),
                          chain="A"):
      w4.append(l[:16]+altloc+l[17:54]+"  0.50"+l[60:])
  lines_true = w1 + w4 + w3 + w2
  lines = [l for l in lines_true if l[76:78].strip() != "H"]
  model_true = get_model_h(lines_true, cryst1=cryst1)
  model = get_model_h(lines, cryst1=cryst1)
  for m in [model_true, model]:
    m.setup_scattering_dictionaries(scattering_table="n_gaussian")
  fmodel = get_fmodel(model_true, model, d_min=0.9)
  params = ordered_solvent.master_params().extract()
  # at this resolution H peaks are closer to O and H-O-H angle is ~77
  params.add_hydrogens.min_angle = 60
  o = get_manager_stub(model, fmodel, params)
  o._get_maps()
  o._build_h()
  h = o.model.get_hierarchy()
  waters = {}
  for c in h.chains():
    for rg in c.residue_groups():
      if rg.atom_groups()[0].resname != "HOH": continue
      waters.setdefault(c.id, []).append(
        sorted([(ag.altloc, a.name.strip()) for ag in rg.atom_groups()
                for a in ag.atoms()]))
  assert sorted(waters["A"]) == sorted([
    [("", "H1"), ("", "H2"), ("", "O")],
    [("A", "H1"), ("A", "H2"), ("A", "O"),
     ("B", "H1"), ("B", "H2"), ("B", "O")]]), waters
  assert sorted(waters["S"]) == sorted([
    [("", "H1"), ("", "H2"), ("", "O")],
    [("A", "O"), ("B", "O")]]), waters
  assert o.model.size() == model.size() + 8
  # H have altloc and occupancy of their O, O-H is about 1 A
  for rg in h.residue_groups():
    for ag in rg.atom_groups():
      if ag.resname != "HOH": continue
      o_atom = [a for a in ag.atoms() if a.element.strip()=="O"][0]
      for a in ag.atoms():
        if(not a.element_is_hydrogen()): continue
        assert approx_equal(a.occ, o_atom.occ)
        assert 0.5 < a.distance(o_atom) < 1.5, (a.quote(), o_atom.quote())
  assert approx_equal(o.model.get_xray_structure().sites_cart(),
    h.atoms().extract_xyz())

def water_h_geometry(model):
  """
  For each water with two H: O-H distances and H-O-H angle, and their ideal
  values (from restraints).
  """
  g = model.get_restraints_manager().geometry
  angles = {}
  for p in g.angle_proxies: angles[tuple(sorted(p.i_seqs))] = p.angle_ideal
  result = []
  for rg in model.get_hierarchy().residue_groups():
    for ag in rg.atom_groups():
      if ag.resname != "HOH": continue
      h = [a for a in ag.atoms() if a.element_is_hydrogen()]
      if len(h) != 2: continue
      o = [a for a in ag.atoms() if a.element.strip()=="O"][0]
      vs = [matrix.col(a.xyz)-matrix.col(o.xyz) for a in h]
      result.append(group_args(
        distances       = [abs(v) for v in vs],
        angle           = vs[0].angle(vs[1], deg=True),
        distances_ideal = [g.bond_params_table.lookup(
          o.i_seq, a.i_seq).distance_ideal for a in h],
        angle_ideal     = angles[tuple(sorted([o.i_seq]+[a.i_seq for a in h]))]))
  return result

def exercise_ideal_water_h_sites():
  """
  H are placed with given O-H distances and H-O-H angle, in the plane of O
  and the two input sites, symmetrically about the bisector of their
  directions from O.
  """
  o = matrix.col((1,2,3))
  s1 = o + matrix.col((1.4,0.1,0))
  s2 = o + matrix.col((-0.2,0.6,0))
  h1, h2 = [matrix.col(h) for h in ordered_solvent.ideal_water_h_sites(
    o_site = o, h_sites = (s1, s2), distances = (0.85, 0.9), angle = 104.)]
  assert approx_equal(abs(h1-o), 0.85)
  assert approx_equal(abs(h2-o), 0.9)
  assert approx_equal((h1-o).angle(h2-o, deg=True), 104.)
  # in plane
  assert approx_equal(h1[2], 3) and approx_equal(h2[2], 3)
  # same bisector, each H on the side of its input site
  b_in  = ((s1-o).normalize() + (s2-o).normalize()).normalize()
  b_out = ((h1-o).normalize() + (h2-o).normalize()).normalize()
  assert approx_equal(b_in, b_out)
  assert (h1-o).angle(s1-o, deg=True) < (h1-o).angle(s2-o, deg=True)
  assert (h2-o).angle(s2-o, deg=True) < (h2-o).angle(s1-o, deg=True)

def exercise_build_h_ideal():
  """
  H of water are placed at difference map peaks accepted with loose
  tolerances (the peaks are weak and distorted). The built H have ideal
  O-H distances and H-O-H angle, as restraints define them: refinement that
  follows does not have to repair the geometry. No H are built in the final
  clean up (mode=filter_only): nothing refines them after it.
  """
  cryst1 = "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1"
  w1 = water_with_h(1, matrix.col((5,5,5)), matrix.col((5,5,0)), chain="A")
  w2 = water_with_h(2, matrix.col((5,14,5)), matrix.col((5,14,0)), chain="S")
  # water that has H already (in density) is left as it is
  w3 = water_with_h(3, matrix.col((14,5,5)), matrix.col((14,5,0)), chain="S")
  lines_true = w1 + w3 + w2
  lines = [l for l in w1 + w2 if l[76:78].strip() != "H"] + w3
  def get_o(mode):
    model_true = get_model_h(lines_true, cryst1=cryst1)
    model = get_model_h(lines, cryst1=cryst1)
    model.process(make_restraints=True)
    for m in [model_true, model]:
      m.setup_scattering_dictionaries(scattering_table="n_gaussian")
    fmodel = get_fmodel(model_true, model, d_min=0.9)
    params = ordered_solvent.master_params().extract()
    params.add_hydrogens.min_angle = 60
    params.mode = mode
    o = get_manager_stub(model, fmodel, params)
    o._get_maps()
    return o, model.size()
  o, size = get_o(mode = "second_half")
  o._build_h()
  assert o.model.size() == size + 4
  geometry = water_h_geometry(o.model)
  assert len(geometry) == 3
  n_ideal = 0
  for w in geometry:
    if(approx_equal(w.distances, w.distances_ideal, 1.e-4, out=None) and
       approx_equal(w.angle, w.angle_ideal, 1.e-3, out=None)): n_ideal += 1
    else:
      # as in input (coordinates have three decimals there)
      assert approx_equal(w.distances, [0.96, 0.96], 1.e-3)
      assert approx_equal(w.angle, 104.5, 0.2)
  assert n_ideal == 2, n_ideal
  assert approx_equal(o.model.get_xray_structure().sites_cart(),
    o.model.get_hierarchy().atoms().extract_xyz())
  # H point where the true H are
  true_h = [matrix.col(a.xyz) for a in get_model_h(lines_true,
    cryst1=cryst1).get_hierarchy().atoms()
    if a.parent().resname=="HOH" and a.element_is_hydrogen()]
  for a in o.model.get_hierarchy().atoms():
    if a.parent().resname=="HOH" and a.element_is_hydrogen():
      assert min([abs(matrix.col(a.xyz)-t) for t in true_h]) < 0.35
  #
  o, size = get_o(mode = "filter_only")
  o._build_h()
  assert o.model.size() == size

def exercise_build_h_neutron_distances():
  """
  X-ray scattering table and use_neutron_distances=True: H built for water
  get the nuclear O-H distance, positions and restraints. Water with H that
  is added to the model again (chain assignment) keeps it.
  """
  cryst1 = "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1"
  w1 = water_with_h(1, matrix.col((5,5,5)), matrix.col((5,5,0)), chain="A")
  w2 = water_with_h(2, matrix.col((14,5,5)), matrix.col((14,5,0)), chain="S")
  model_true = get_model_h(w1 + w2, cryst1=cryst1)
  model = get_model_h(
    [l for l in w1 if l[76:78].strip() != "H"] + w2, cryst1=cryst1)
  pip = model.get_default_pdb_interpretation_params()
  pip.pdb_interpretation.use_neutron_distances = True
  model.process(make_restraints=True, pdb_interpretation_params=pip)
  for m in [model_true, model]:
    m.setup_scattering_dictionaries(scattering_table="n_gaussian")
  fmodel = get_fmodel(model_true, model, d_min=0.9)
  params = ordered_solvent.master_params().extract()
  params.add_hydrogens.min_angle = 60
  o = get_manager_stub(model, fmodel, params, use_neutron_distances = True)
  o._get_maps()
  size = model.size()
  o._build_h()
  assert o.model.size() == size + 2
  def check():
    geometry = water_h_geometry(o.model)
    assert len(geometry) == 2
    n_built = 0
    for w in geometry:
      assert approx_equal(w.distances_ideal, [0.98, 0.98], 1.e-4)
      if(approx_equal(w.distances, [0.98, 0.98], 1.e-4, out=None)):
        n_built += 1
    assert n_built == 1, n_built
  check()
  o._assign_chains()
  assert o.model.size() == size + 2
  check()

def exercise_build_h_misplaced(with_restraints):
  """
  H of water that are not in density are moved to difference map peaks, and
  get occupancy of their O (they used to stay where they were, and their
  occupancy refined to zero). H that are in density stay as they are.
  H of water 3 are 0.4 A from where they should be (water turned by 30
  degrees about its axis): moved as well.
  """
  cryst1 = "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1"
  o1, o2 = matrix.col((5,5,5)), matrix.col((5,14,5))
  o3 = matrix.col((15,15,15))
  w3_true = water_with_h(3, o3, matrix.col((15,15,10)), chain="S")
  axis = matrix.col((0,0,1))
  w3_turned = [w3_true[0]]
  for l in w3_true[1:]:
    h = matrix.col([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    h = o3 + (h-o3).rotate_around_origin(axis=axis, angle=math.radians(30))
    assert approx_equal(abs(h - matrix.col([float(l[30:38]), float(l[38:46]),
      float(l[46:54])])), 0.39, 0.01)
    w3_turned.append(hoh_line(3, h, name=l[12:16], element="H", chain="S",
      occ=0.7))
  w1_true = water_with_h(1, o1, matrix.col((5,5,0)), chain="A")
  w1_wrong = water_with_h(1, o1, matrix.col((5,5,10)), chain="A")
  w1_wrong = [w1_wrong[0]] + [l[:54]+"  0.30"+l[60:] for l in w1_wrong[1:]]
  w2 = water_with_h(2, o2, matrix.col((5,14,0)), chain="S")
  w2_low = [w2[0]] + [l[:54]+"  0.70"+l[60:] for l in w2[1:]]
  model_true = get_model_h(w1_true + w2 + w3_true, cryst1=cryst1)
  model = get_model_h(w1_wrong + w2_low + w3_turned, cryst1=cryst1)
  if(with_restraints): model.process(make_restraints=True)
  for m in [model_true, model]:
    m.setup_scattering_dictionaries(scattering_table="n_gaussian")
  fmodel = get_fmodel(model_true, model, d_min=0.9)
  params = ordered_solvent.master_params().extract()
  # at this resolution H peaks are closer to O and H-O-H angle is ~77
  params.add_hydrogens.min_angle = 60
  o = get_manager_stub(model, fmodel, params)
  atoms_start = model.get_hierarchy().atoms()
  labels_start = [a.id_str() for a in atoms_start]
  xyz_start = atoms_start.extract_xyz().deep_copy()
  r_start = fmodel.r_work()
  o._get_maps()
  o._build_h()
  o._get_and_set_n_water_and_sync_fmodel_and_model_and_update_maps()
  o._assert_same_model()
  assert o.fmodel.r_work() < r_start
  atoms = o.model.get_hierarchy().atoms()
  assert [a.id_str() for a in atoms] == labels_start
  assert approx_equal(o.model.get_xray_structure().sites_cart(),
    atoms.extract_xyz())
  true_h = {}
  for a in model_true.get_hierarchy().atoms():
    if(a.parent().resname=="HOH" and a.element_is_hydrogen()):
      true_h.setdefault(a.parent().parent().resseq_as_int(), []).append(a.xyz)
  n_checked, n_turned = 0, 0
  for a, xyz in zip(atoms, xyz_start):
    if(a.parent().resname != "HOH"):
      assert approx_equal(a.xyz, xyz)
      continue
    resseq = a.parent().parent().resseq_as_int()
    if(not a.element_is_hydrogen() or resseq == 2):
      # O, and H that are in density: not changed
      assert approx_equal(a.xyz, xyz)
      if(a.element_is_hydrogen()): assert approx_equal(a.occ, 0.7)
    elif(resseq == 3):
      d = min([abs(matrix.col(a.xyz)-matrix.col(t)) for t in true_h[3]])
      assert d < 0.2, d
      assert abs(matrix.col(a.xyz)-matrix.col(xyz)) > 0.25
      assert approx_equal(a.occ, 1.0)
      n_turned += 1
    else:
      d = min([abs(matrix.col(a.xyz)-matrix.col(t)) for t in true_h[1]])
      assert d < 0.4, d # peaks are closer to O than H are
      assert abs(matrix.col(a.xyz)-matrix.col(xyz)) > 1
      assert approx_equal(a.occ, 1.0)
      n_checked += 1
  assert n_checked == 2 and n_turned == 2
  # the two H are at different peaks
  h1, h2 = [a.xyz for a in atoms if a.element_is_hydrogen()
    and a.parent().resname=="HOH" and a.parent().parent().resseq_as_int()==1]
  assert abs(matrix.col(h1)-matrix.col(h2)) > 0.8
  # moved H have ideal geometry (model with restraints)
  if(with_restraints):
    geometry = water_h_geometry(o.model)
    assert len(geometry) == 3
    n_ideal = 0
    for w in geometry:
      if(approx_equal(w.distances, w.distances_ideal, 1.e-4, out=None) and
         approx_equal(w.angle, w.angle_ideal, 1.e-3, out=None)): n_ideal += 1
    assert n_ideal == 2, n_ideal # water 2 was not moved
  # occupancies of scatterers follow
  assert approx_equal(
    o.model.get_xray_structure().scatterers().extract_occupancies(),
    atoms.extract_occ())

def exercise_refine_new_water():
  """ New water is refined even if model size did not change """
  P = peptide_h_str
  m = get_model_h([])
  params = ordered_solvent.master_params().extract()
  o = get_manager_stub(m, None, params)
  calls = []
  o.refine_oat = lambda: calls.append(1)
  o.n_water = 1
  o.new_solvent_selection = flex.bool(m.size(), False)
  o._refine()
  assert calls == []
  o.new_solvent_selection[-1] = True
  o._refine()
  assert calls == [1]*params.n_cycles

def exercise_manager():
  """
  Run whole pipeline (find_peaks_params=None used to crash); maps are computed
  only when needed; no water clashes with H.
  """
  cryst1 = "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1"
  P = peptide_h_str
  oe1, cd = get_xyz(P,"GLN","OE1"), get_xyz(P,"GLN","CD")
  oh, cz = get_xyz(P,"TYR","OH"), get_xyz(P,"TYR","CZ")
  lines_true = [hoh_line(1, oe1 + (oe1-cd).normalize()*2.8),
                hoh_line(2, oh + (oh-cz).normalize()*2.7)]
  model_true = get_model_h(lines_true, cryst1=cryst1)
  model = get_model_h(lines_true[:1], cryst1=cryst1)
  model.process(make_restraints=True)
  fmodel = get_fmodel(model_true, model, d_min=1.5)
  n_maps = []
  init = ordered_solvent.maps.__init__
  def counting_init(self, *args, **kwargs):
    n_maps.append(1)
    init(self, *args, **kwargs)
  ordered_solvent.maps.__init__ = counting_init
  try:
    o = ordered_solvent.manager(fmodel=fmodel, fmodels=None, model=model,
      is_neutron_scat_table=False, find_peaks_params=None, log=null_out())
  finally:
    ordered_solvent.maps.__init__ = init
  assert len(n_maps) <= 3, len(n_maps)
  assert o.n_water >= 1
  # no water closer than allowed to H
  m = o.model
  atoms = m.get_hierarchy().atoms()
  nb = ordered_solvent.get_water_neighbors(m, distance_cutoff=2.2)
  for i, neighbors in nb.items():
    for j, d in neighbors:
      if atoms[j].element_is_hydrogen():
        if ordered_solvent.is_polar_h(atoms[j]): assert d >= 1.6
        else:                                    assert d >= 2.2

def run():
  exercise_added_solvent_atom_name()
  exercise_added_solvent_unique_serials()
  exercise_added_solvent_merges_into_existing_chain()
  exercise_added_solvent_water_chain_not_last()
  exercise_water_maps_from_working_reflections()
  exercise_added_solvent_extends_torsion_flags()
  exercise_filter_by_distance_h()
  exercise_filter_by_distance_matches_adding()
  exercise_remove_weak()
  exercise_score_atom()
  exercise_maps_grid()
  exercise_filter_map()
  exercise_maps_without_free_reflections()
  exercise_filter_map_default_thresholds()
  exercise_filter_map_low_resolution_and_neutron()
  exercise_no_duplicate_water_h_restraints()
  exercise_build_h()
  exercise_ideal_water_h_sites()
  exercise_build_h_ideal()
  exercise_build_h_neutron_distances()
  exercise_build_h_misplaced(with_restraints = False)
  exercise_build_h_misplaced(with_restraints = True)
  exercise_refine_new_water()
  exercise_manager()

if (__name__ == "__main__"):
  t0 = time.time()
  run()
  print("OK. Time: %6.2f" % (time.time() - t0))
