"""
formal_charges.run on models with altlocs or H and D, by each method, with
given charges and multiplicities, on shared or symmetry-related atoms, and
through electrons.run(engine="formal_charges"). The charges of residues
are in tst_formal_charges, the residue template rules in
tst_formal_charges_templates.
"""
import math
from contextlib import redirect_stdout
from io import StringIO
import iotbx.pdb
import mmtbx.model
from cctbx import geometry_restraints
from libtbx.utils import Sorry, null_out
from libtbx import group_args
from mmtbx.ligands import electrons, formal_charges
from mmtbx.model import conformers
from mmtbx.regression.formal_charges_utils import (
  assert_charges, assert_raises, assert_stops, ccd_residue, ccd_residue_with_h,
  charges, chemical_components_present, cif_sulfate, doublet, get_model,
  given_charge, i_seq_of, model_with_h, pdb_act_special, pdb_ala_ala_ala,
  pdb_cys_symmetry, pdb_cys_zn, pdb_sulfate, pdb_unl, restraint_cif, sites_of)

# ASP side chain in A and B, HD2 only in A
pdb_asp_altlocs = """\
CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1
ATOM     20  N   ASP A   5       9.580   7.432   8.699  1.00 37.74           N
ATOM     21  CA  ASP A   5      10.692   8.369   8.630  1.00 38.33           C
ATOM     22  C   ASP A   5      10.828   9.231   9.884  1.00 37.17           C
ATOM     23  O   ASP A   5      11.938   9.511  10.322  1.00 36.50           O
ATOM     24  H1  ASP A   5       9.676   6.724   7.944  1.00 37.74           H
ATOM     25  H2  ASP A   5       9.585   6.956   9.624  1.00 37.74           H
ATOM     26  H3  ASP A   5       8.685   7.947   8.579  1.00 37.74           H
ATOM     27  CB AASP A   5      10.625   9.197   7.354  0.50 39.43           C
ATOM     28  CG AASP A   5      11.281   8.467   6.194  0.50 43.72           C
ATOM     29  OD1AASP A   5      10.549   7.831   5.406  0.50 49.92           O
ATOM     30  OD2AASP A   5      12.531   8.382   6.067  0.50 51.10           O
ATOM     31  HA AASP A   5      11.619   7.797   8.584  0.50 38.33           H
ATOM     32  HB2AASP A   5       9.582   9.385   7.098  0.50 39.43           H
ATOM     33  HB3AASP A   5      11.147  10.141   7.507  0.50 39.43           H
ATOM     34  HD2AASP A   5      12.900   9.200   5.600  0.50 51.10           H
ATOM     35  CB BASP A   5      10.925   9.197   7.354  0.50 39.43           C
ATOM     36  CG BASP A   5      11.581   8.467   6.194  0.50 43.72           C
ATOM     37  OD1BASP A   5      10.849   7.831   5.406  0.50 49.92           O
ATOM     38  OD2BASP A   5      12.831   8.382   6.067  0.50 51.10           O
ATOM     39  HA BASP A   5      11.529   7.674   8.560  0.50 38.33           H
ATOM     40  HB2BASP A   5       9.959   9.558   7.001  0.50 39.43           H
ATOM     41  HB3BASP A   5      11.568  10.040   7.608  0.50 39.43           H
ATOM     42  N   GLY A   6       9.691   9.552  10.506  1.00 36.16           N
ATOM     43  CA  GLY A   6       9.668  10.262  11.762  1.00 35.61           C
ATOM     44  C   GLY A   6      10.374   9.397  12.850  1.00 34.61           C
ATOM     45  O   GLY A   6      11.228   9.895  13.566  1.00 33.43           O
ATOM     46  OXT GLY A   6      10.070   8.212  12.987  1.00 33.43           O
ATOM     47  H   GLY A   6       8.763   9.325  10.150  1.00 36.16           H
ATOM     48  HA2 GLY A   6      10.191  11.213  11.664  1.00 35.61           H
ATOM     49  HA3 GLY A   6       8.639  10.452  12.066  1.00 35.61           H
"""


# LYS 69 of 6NAF (neutron): H and D on the sites of N and NZ, occupancies
# summing to 1 per N, altlocs (H in A, D in B) blanked
pdb_lys_h_d = """\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
ATOM   1176  N   LYS A  69      31.933 -10.551  35.655  1.00 18.82           N
ATOM   1177  CA  LYS A  69      32.975 -10.026  36.528  1.00 25.04           C
ATOM   1178  C   LYS A  69      32.390  -9.402  37.792  1.00 31.26           C
ATOM   1179  O   LYS A  69      32.919  -9.585  38.887  1.00 41.37           O
ATOM   1180  CB  LYS A  69      33.807  -9.014  35.741  1.00 27.61           C
ATOM   1181  CG  LYS A  69      34.544  -9.595  34.621  1.00 25.11           C
ATOM   1182  CD  LYS A  69      35.018  -8.513  33.669  1.00 34.79           C
ATOM   1183  CE  LYS A  69      36.006  -7.610  34.334  1.00 47.75           C
ATOM   1184  NZ  LYS A  69      36.337  -6.550  33.363  1.00 59.91           N
ATOM   1185  H   LYS A  69      31.815 -10.072  34.783  0.42 18.82           H
ATOM   1186  D   LYS A  69      31.831 -10.051  34.778  0.58 18.82           D
ATOM   1187  HA  LYS A  69      33.640 -10.816  36.869  1.00 25.04           H
ATOM   1188  HB2 LYS A  69      33.125  -8.249  35.373  1.00 27.61           H
ATOM   1189  HB3 LYS A  69      34.510  -8.550  36.439  1.00 27.61           H
ATOM   1190  HG2 LYS A  69      35.464 -10.070  34.992  1.00 25.11           H
ATOM   1191  HG3 LYS A  69      33.935 -10.325  34.083  1.00 25.11           H
ATOM   1192  HD2 LYS A  69      35.489  -8.962  32.788  1.00 34.79           H
ATOM   1193  HD3 LYS A  69      34.173  -7.886  33.376  1.00 34.79           H
ATOM   1194  HE2 LYS A  69      35.597  -7.138  35.227  1.00 47.75           H
ATOM   1195  HE3 LYS A  69      36.917  -8.158  34.573  1.00 47.75           H
ATOM   1196  HZ1 LYS A  69      36.658  -5.701  33.871  0.82 59.91           H
ATOM   1197  DZ1 LYS A  69      35.803  -5.685  33.601  0.18 59.91           D
ATOM   1198  HZ2 LYS A  69      37.094  -6.882  32.731  0.19 59.91           H
ATOM   1199  DZ2 LYS A  69      37.361  -6.363  33.356  0.81 59.91           D
ATOM   1200  DZ3 LYS A  69      36.052  -6.906  32.427  1.00 59.91           D
"""


# D+ (D8U) of 3QZA
pdb_d8u = """\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
HETATM 6416  D   D8U A 401     -12.236 -13.695 -42.992  1.00 15.23           D
"""


def test_altlocs():
  """A model with atoms of two altlocs stops, naming them, and so does one
  of two MODELs (acetate twice). The models mmtbx.model.conformers makes of
  its conformers have a charge each: ASP-GLY with HD2 in altloc A only is 0
  in A and -1 in B. A model with atoms of one altloc is taken as it is (that
  of A without the altloc B)."""
  model = get_model(pdb_asp_altlocs)
  assert_stops(model, "altlocs A, B", "mmtbx.model.conformers")
  header, atoms = ccd_residue("ACT").split("\n", 1)
  assert_stops(get_model(header + "\nMODEL        1\n" + atoms + "ENDMDL\n"
    "MODEL        2\n" + atoms + "ENDMDL\n"), "the model has 2 MODELs")
  totals = dict((c.altloc, charges(c.model).total)
                for c in conformers.conformer_models(model))
  assert totals == {"A": 0, "B": -1}, totals
  only_a = "".join(l + "\n" for l in pdb_asp_altlocs.splitlines()
                   if not (l.startswith("ATOM") and l[16] == "B"))
  assert charges(get_model(only_a)).total == 0


def test_lys_h_and_d():
  """NZ is +1 with H and D at its sites and blank altlocs (LYS 69 of 6NAF),
  or with a DZ3 at 0.39 beside two H."""
  model = get_model(pdb_lys_h_d, stop_for_unknowns=False)
  cuts = dict((i_seq_of(model, 69, n), 1) for n in ("N", "C"))
  assert_charges(model, 1, [("NZ", 1)], extra_sigma_bonds=cuts)
  lines = []
  for l in ccd_residue("LYS", ("HXT",)).splitlines():
    if l[12:16].strip() == "HZ3":
      l = l[:12] + " DZ3" + l[16:54] + "  0.39" + l[60:76] + " D" + l[78:]
    lines.append(l)
  assert_charges(get_model("\n".join(lines) + "\n", stop_for_unknowns=False),
    0, [("NZ", 1), ("OXT", -1)])


def test_h_and_d_pairs():
  """Neutral: SER with an H and a D of 0.5 on the site of HG, 1.2 A apart,
  and a cap H beside a D (occupancy 1 or 0.5)."""
  lines = []
  for l in ccd_residue("SER").splitlines():
    if l[12:16].strip() == "HG":
      x = float(l[30:38]) + 1.2
      l = (l[:54] + "  0.50" + l[60:] + "\n" + l[:12] + " DG " + l[16:30] +
           "%8.3f" % x + l[38:54] + "  0.50" + l[60:76] + " D" + l[78:])
    lines.append(l)
  assert_charges(get_model("\n".join(lines) + "\n", stop_for_unknowns=False),
    0, [])
  from scitbx import matrix
  lines = pdb_ala_ala_ala.splitlines()
  sites = {}
  for l in lines[1:]:
    sites[(l[22:26].strip(), l[12:16].strip())] = matrix.col((float(l[30:38]),
      float(l[38:46]), float(l[46:54])))
  n2 = sites[("2", "N")]
  cap = n2 + (sites[("1", "C")] - n2).normalize() * 1.01
  for occupancy in ("1.00", "0.50"):
    text = [lines[0]]
    for l in lines[1:] + ["ATOM     40  H   ALA A   2    %8.3f%8.3f%8.3f  "
                          "1.00  0.00           H" % tuple(cap)]:
      if l[22:26] == "   1": continue
      if l[12:16] == " H  " and l[6:11] != "   40":
        l = l[:12] + " D  " + l[16:76] + " D"
      if l[22:26] == "   2":
        l = l[:54] + "  " + occupancy + l[60:]
      text.append(l)
    assert_charges(get_model("\n".join(text) + "\n", stop_for_unknowns=False),
      0, [])


def test_unbonded_hydrogens():
  """H without a bonded heavy atom stop: a lone H or D, a D8U renamed to a
  residue without a template, glycerol with an H far from all its atoms, a
  hydride that its restraint file bonds to Fe and Ni (EJ2)."""
  for text in (ccd_residue("HOH", ("O", "H2")),
               pdb_d8u.replace(" D   D8U", " H     H").replace(" D\n", " H\n")):
    model = get_model(text, stop_for_unknowns=False)
    assert_stops(model, "H without a bonded heavy atom")
  far = []
  for l in ccd_residue("GOL").splitlines():
    if l[12:16].strip() == "HO1":
      l = l[:12] + " HX " + l[16:30] + "%8.3f" % (float(l[30:38]) + 20) + l[38:]
    far.append(l)
  model = get_model("\n".join(far) + "\n", stop_for_unknowns=False)
  assert_stops(model, "H without a bonded heavy atom")
  for name in ("UNL", "9QX"):
    model = get_model(pdb_d8u.replace("D8U", name), stop_for_unknowns=False)
    assert_stops(model, "H without a bonded heavy atom")
  hydride = ccd_residue("EJ2", charges={"FE": "2+", "NI": "2+"})
  model = get_model(hydride.replace(" EJ2 ", " 9QX "),
    restraint_cif("EJ2", "9QX"), stop_for_unknowns=False)
  assert_stops(model, "H without a bonded heavy atom")


def test_hydrons():
  """D8U is D+, -1 with a charge column or a given charge of -1 (a given
  charge goes before the column), and stops with one of 0. The column of
  the O of a water is not read (0 with its two H)."""
  assert_charges(get_model(pdb_d8u), 1, [("D", 1)])
  assert_charges(get_model(pdb_d8u.replace("           D\n",
    "           D1-\n")), -1, [("D", -1)])
  assert_charges(get_model(pdb_d8u), -1, [("D", -1)],
    specific_atom_charges=given_charge("name D", -1))
  assert_charges(get_model(pdb_d8u.replace("           D\n",
    "           D1-\n")), 1, [("D", 1)],
    specific_atom_charges=given_charge("name D", 1))
  assert_stops(get_model(pdb_d8u), "an H of a residue of H only may have +1",
    specific_atom_charges=given_charge("name D", 0))
  assert_charges(get_model(ccd_residue("HOH", charges={"O": "1-"})), 0, [])


def test_parents_of_hydrogens():
  """An H more than 3 A from the atom its name bonds it to is the H of the
  nearest atom of its residue (the HB2 of ASP on OD2: an acid, 0 with a bond
  given for the H that CB lacks); nearer, it is the H of that atom though
  another one is closer (the H1 of ACT 1.4 A from CH3 and 0.9 A from O: -1);
  bonded to two atoms, it is the H of the nearer one (the HO of methanol
  with a bond to C too: 0). An H the dictionary does not know, 1.34 A from
  the SG of CYS, is its H, as is, of the O of a water, an H the restraint
  file bonds to the other H."""
  model = get_model(ccd_residue_with_h("ASP", ("HD2", "HB2"),
    {"HB2": ("OD2", "CG")}))
  assert_charges(model, 0, [],
    extra_sigma_bonds={i_seq_of(model, 1, "CB"): 1})
  lines = ccd_residue("ACT").splitlines()
  sites = sites_of(ccd_residue("ACT"))
  between = "%8.3f%8.3f%8.3f" % tuple(0.4 * sites["CH3"] + 0.6 * sites["O"])
  lines = [l[:30] + between + l[54:] if l[12:16].strip() == "H1" else l
           for l in lines]
  assert_charges(get_model("\n".join(lines) + "\n"), -1)
  model = get_model(ccd_residue("MOH"), stop_for_unknowns=False)
  proxy = geometry_restraints.bond_simple_proxy(
    i_seqs=(i_seq_of(model, 1, "C"), i_seq_of(model, 1, "HO")),
    distance_ideal=1.9, weight=1, origin_id=0)
  model.get_restraints_manager().geometry.add_new_bond_restraints_in_place(
    proxies=[proxy], sites_cart=model.get_sites_cart())
  assert_charges(model, 0, [])
  rows = [l for l in restraint_cif("HOH", "9QX").splitlines()
          if not l.startswith("9QX O H1 ")]
  rows.append("9QX H1 H2 single 1.400 0.020\n")
  assert_charges(get_model(ccd_residue("HOH").replace("HOH", "9QX"),
    "\n".join(rows), stop_for_unknowns=False), 0, [])
  lines = []
  for l in ccd_residue("CYS").splitlines():
    if l[12:16].strip() == "SG":
      sg = [float(l[k:k + 8]) for k in (30, 38, 46)]
    if l[12:16].strip() == "HG":
      hg = [float(l[k:k + 8]) for k in (30, 38, 46)]
      scale = 1.34 / math.dist(sg, hg)
      xyz = "".join("%8.3f" % (a + (b - a) * scale) for a, b in zip(sg, hg))
      l = l[:12] + " HX " + l[16:30] + xyz + l[54:]
    lines.append(l)
  assert_charges(get_model("\n".join(lines) + "\n", stop_for_unknowns=False),
    0, [])


def test_water_hydrogens():
  """A water is 0 with its H 0.2 A apart, at occupancy 0, and with its O at
  occupancy 0.5 and its H at 1."""
  lines = ccd_residue("HOH").splitlines()
  h1 = [l for l in lines if l[12:16].strip() == "H1"][0]
  lines = [l if l[12:16].strip() != "H2" else
           l[:30] + "%8.3f" % (float(h1[30:38]) + 0.2) + h1[38:54] + l[54:]
           for l in lines]
  assert_charges(get_model("\n".join(lines) + "\n"), 0, [])
  text = "".join(l[:54] + "  0.00" + l[60:] + "\n" for l in
                 ccd_residue("HOH").splitlines()[1:])
  assert_charges(get_model(text), 0, [])
  water = "\n".join(l[:54] + "  0.50" + l[60:]
    if l[12:16].strip() == "O" else l
    for l in ccd_residue("HOH").splitlines()) + "\n"
  assert_charges(get_model(water), 0, [])


def test_consensus_ties():
  """4-iodopyrazole without HN1 (PYZ): its atoms alone tie between -1 and
  1, the templates have -1 for the N that lacks its H, and it is -1; with
  other totals tied in place of these it stops. So does caffeine (CFF)
  without the methyl C of N7. Tetraphenylarsonium (TTA) is exactly its
  template: +1, one of the tied totals, in disagreements; it stops where
  other totals tie."""
  tta = get_model(ccd_residue("TTA"))
  pyz = get_model(ccd_residue("PYZ", ("HN1",)))
  r = charges(pyz)
  assert (r.total, r.result.disagreements) == (-1, []), \
    (r.total, r.charged, r.result.disagreements)
  free = formal_charges._free_charges
  tied = (1, 3)
  def other_totals(*args):
    units = free(*args)
    for unit in units:
      if unit.totals:
        unit.totals = tied
    return units
  formal_charges._free_charges = other_totals
  try:
    assert_stops(pyz, "PYZ A 1 ", "-1 from residue templates")
    tied = (-1, -3)
    assert_stops(tta, "TTA A 1 ", "1 from residue templates")
  finally:
    formal_charges._free_charges = free
  r = assert_charges(tta, 1, [("AS", 1)])
  assert len(r.result.disagreements) == 1 and (
    "1 from residue templates; from its atoms and bonds alone, totals -1 or "
    "1 tie") in r.result.disagreements[0], r.result.disagreements
  cff = get_model(ccd_residue("CFF", ("C14", "H141", "H142", "H143")))
  assert_stops(cff, "CFF A 1 ", "-1 from residue templates; from its atoms "
    "and bonds alone, totals -1 or 1 tie")


def test_consensus_templates_taken():
  """Paraquat (KHJ) has exactly the atoms of its template and only C and N
  in its unit: it takes the templates' +2 where its atoms alone give 0,
  and the result lists the unit in disagreements. Superoxide (2FK), whose
  template could not keep the charges of its CCD entry, stops. So do
  paraquat with the charge of C3 given and phenanthroline (PHN) with a
  bond more on N1, which are not their templates."""
  model = get_model(ccd_residue("KHJ"), stop_for_unknowns=False)
  assert charges(model, method="template_free").total == 0
  r = assert_charges(model, 2, [("N1", 1), ("N2", 1)])
  assert len(r.result.disagreements) == 1 and "KHJ A 1 " in \
    r.result.disagreements[0] and "2 from residue templates, 0 from its " \
    "atoms and bonds alone" in r.result.disagreements[0], \
    r.result.disagreements
  assert_stops(model,
    "2 from residue templates, 0 from its atoms and bonds alone",
    specific_atom_charges=given_charge("name C3", 0))
  model = get_model(ccd_residue("PHN"), stop_for_unknowns=False)
  assert_stops(model, "1 from residue templates", "totals -1 or 1 tie",
    extra_sigma_bonds={i_seq_of(model, 1, "N1"): 1})
  model = get_model(ccd_residue("2FK"), stop_for_unknowns=False)
  assert_stops(model, "2FK A 1 ",
    "-2 from residue templates, 0 from its atoms and bonds alone")


def test_consensus():
  """The consensus (default) against each method alone. SSD (also with Na+ on
  its sulfate O) and PO3 stop naming a unit where templates and atoms
  differ (-3, -1); PO3 is -3 with -1 given to each O, which the templates
  refuse for O1."""
  model = get_model(ccd_residue("SSD"), stop_for_unknowns=False)
  assert charges(model, method="templates").total == -2
  assert charges(model, method="template_free").total == 0
  e = assert_stops(model, "SSD A 1 ",
    "-3 from residue templates, -1 from its atoms and bonds alone")
  for name in ("O9", "O11", "O12", "O13", "S9"):
    assert f" {name}" in str(e), str(e)
  model = get_model(ccd_residue("PO3"), stop_for_unknowns=False)
  assert charges(model, method="templates").total == -3
  assert charges(model, method="template_free").total == -1
  assert_stops(model, "PO3 A 1 ",
    "-3 from residue templates, -1 from its atoms")
  given = given_charge("name O1 or name O2 or name O3", -1)
  assert charges(model, specific_atom_charges=given).total == -3
  assert_stops(model, "O1 has charge -1 in specific_atom_charges",
    method="templates", specific_atom_charges=given)
  lines = ccd_residue("SSD").splitlines()
  sites = sites_of(ccd_residue("SSD"))
  for k, name in enumerate(("O11", "O12", "O13")):
    na = sites[name] + (sites[name] - sites["S9"]).normalize() * 2.4
    lines.append("HETATM%5d NA    NA A%4d    %8.3f%8.3f%8.3f  1.00 20.00"
                 "          NA" % ((90 + k, 2 + k) + tuple(na)))
  model = get_model("\n".join(lines) + "\n", stop_for_unknowns=False)
  assert_stops(model, "SSD A 1 ",
    "-3 from residue templates, -1 from its atoms")


def test_consensus_aromatic_ties():
  """PQQ on Ca2+ takes the templates' total with or without its acid H (by
  its atoms then -3, with O5- and N6-)."""
  for drop in ((), ("HOB2", "HOB7", "HOB9")):
    text = ccd_residue("PQQ", drop) + ("HETATM   99 CA    CA A   2      "
      "15.679  53.662  72.978  1.00 20.00          CA2+\n")
    model = get_model(text, stop_for_unknowns=False)
    templates = charges(model, method="templates").total
    assert charges(model).total == templates == 2 - len(drop), \
      (drop, templates)
    if drop:
      free = charges(model, method="template_free")
      core = dict(free.charged)
      assert (free.total, core["O5"], core["N6"]) == (-3, -1, -1), \
        free.charged


def test_consensus_takes_atoms():
  """NAD with an H on C4N stops by the templates and is NADH by the
  consensus: one less, N1N neutral."""
  nad = charges(get_model(ccd_residue("NAD"), stop_for_unknowns=False)).total
  model = get_model(ccd_residue_with_h("NAD", (), {"H4X": ("C4N", "N1N")}),
                    stop_for_unknowns=False)
  assert_stops(model, "C4N has 1 bond(s) more than its template allows",
    method="templates")
  r = charges(model)
  assert r.total == nad - 1 and "N1N" not in dict(r.charged), \
    (nad, r.total, r.charged)


def test_template_free():
  """method="template_free": heme with its Fe3+ in the residue or apart has
  two N-, -1 in all; CMO and cyanamide (CNN) are 0, CYN -1, HIS without HD1
  and HE2 -1; LYS NZ takes its given charge; phenanthroline with an H on both
  N is 0, and stops with one on N1 only, on a tie. A PHE C without its H stops
  though a Zn is 2 A away. ALA without OXT is taken as it is (an acylium). FMN
  without H6 is +1: a tie is one of the totals with the fewest charges only.
  Of equal structures the first is taken (the OXT- of ACT). An unknown method
  is a ValueError."""
  text = ccd_residue("HEM", ("H2A", "H2D"), {"FE": "3+"})
  separate = "".join((l[:17] + " FE A   2" + l[26:] if l[12:16] == "FE  "
                      else l) + "\n" for l in text.splitlines())
  for text in (text, separate):
    r = assert_charges(get_model(text, stop_for_unknowns=False), -1,
      method="template_free")
    assert sorted(q for n, q in r.charged if n.startswith("N")) == [-1, -1], \
      r.charged
  for code, total, drop in (("CMO", 0, ()), ("CYN", -1, ()),
                            ("HIS", -1, ("HD1", "HE2"))):
    assert_charges(get_model(ccd_residue(code, drop), stop_for_unknowns=False),
      total, method="template_free")
  assert_charges(get_model(ccd_residue("LYS")), 1, [("NZ", 1)],
    method="template_free", specific_atom_charges=given_charge("name NZ", 1))
  for code, drop, total, charged in (
      ("CNN", (), 0, []), ("ALA", ("OXT", "HXT"), 1, [("O", 1)]),
      ("FMN", ("H6",), 1, [("N10", 1)]), ("ACT", (), -1, [("OXT", -1)])):
    assert_charges(get_model(ccd_residue(code, drop), stop_for_unknowns=False),
      total, charged, method="template_free")
  sites = sites_of(ccd_residue("PHE"))
  zn = sites["CZ"] + (sites["HZ"] - sites["CZ"]).normalize() * 2.0
  model = get_model(ccd_residue("PHE", ("HZ",)) + "HETATM   90 ZN    ZN A   2"
    "    %8.3f%8.3f%8.3f  1.00 20.00          ZN\n" % tuple(zn),
    stop_for_unknowns=False)
  assert_stops(model, "no closed shell", method="template_free")
  model = get_model(ccd_residue_with_h("PHN", (), {"HN1": ("N1", "C4")}),
                    stop_for_unknowns=False)
  assert_stops(model, "totals -1 or 1 tie", method="template_free")
  model = get_model(ccd_residue_with_h("PHN", (),
    {"HNA": ("N1", "C4"), "HNB": ("N10", "C7")}), stop_for_unknowns=False)
  assert charges(model, method="template_free").total == 0
  assert_raises(ValueError, lambda: formal_charges.run(model, method="other"),
                "unknown method 'other'")


def test_units_on_metals():
  """Units bonded to a metal, by their atoms: a CO is C-O+ (and has no closed
  shell with 0 given to its C), a phenyl imido N N2-, a benzenedithiolate -2
  in any atom order, a nitrite -1 (its N not N+); totals that tie are those
  that rank first (-1 and 1, not -3)."""
  unit = formal_charges._free_unit(("C", "O"), (0, 0), ((0, 1),),
    (True, False), (None, None), (0, 0))
  assert unit[:3] == ((-1, 1), None, False), unit
  unit = formal_charges._free_unit(("C", "O"), (0, 0), ((0, 1),),
    (True, False), (0, None), (0, 0))
  assert unit[:2] == (None, "no closed shell"), unit
  unit = formal_charges._free_unit(("S", "B", "N"), (0, 0, 1),
    ((0, 1), (0, 2)), (False, True, False), (None,) * 3, (0,) * 3)
  assert unit[2:] == (True, (-1, 1)), unit
  unit = formal_charges._free_unit(("N", "O", "O"), (0, 0, 0),
    ((0, 1), (0, 2)), (True, False, False), (None,) * 3, (0,) * 3)
  assert unit[0] is not None and sum(unit[0]) == -1, unit
  unit = formal_charges._free_unit(("C",) * 6 + ("N",), (0, 1, 1, 1, 1, 1, 0),
    ((0, 1), (0, 5), (0, 6), (1, 2), (2, 3), (3, 4), (4, 5)),
    (False,) * 6 + (True,), (None,) * 7, (0,) * 7)
  assert unit[0] is not None and unit[0][6] == -2 and sum(unit[0]) == -2, \
    unit
  unit = formal_charges._free_unit(
    ("C", "C", "C", "S", "C", "C", "S", "C"), (1, 1, 1, 0, 0, 0, 0, 1),
    ((0, 1), (0, 4), (1, 2), (2, 7), (3, 4), (4, 5), (5, 6), (5, 7)),
    tuple(k in (3, 6) for k in range(8)), (None,) * 8, (0,) * 8)
  assert unit[0] is not None and sum(unit[0]) == -2, unit


def test_element_x():
  """An atom of element X, 2 A from a Zn, stops, by the consensus and by its
  atoms."""
  model = get_model(pdb_ala_ala_ala + "HETATM   40  UNK UNX A   9      "
    "35.000  35.000  35.000  1.00 20.00           X\n"
    "HETATM   41 ZN    ZN A  10      33.000  35.000  35.000  1.00 20.00"
    "          ZN\n", stop_for_unknowns=False)
  assert_stops(model, "UNX A 9", "no element")
  assert_stops(model, "UNK of an unknown element",
    method="template_free")


def test_lone_phosphorus_and_sulfur():
  """A P with four bonds and no template is P+ by its atoms alone, an S with
  four 0 (also where it is the S of a sulfate, which is +2 beside four O-),
  both listed in unchecked by the consensus, an S with two or of a given
  charge not; method="templates" stops."""
  models = {}
  for e in ("P", "S"):
    models[e] = get_model("CRYST1   50.000   50.000   50.000  90.00  90.00"
      f"  90.00 P 1\nHETATM    1  {e}   UNL A   1      10.000  10.000  10.000"
      f"  1.00 20.00           {e}\n", stop_for_unknowns=False)
    assert_stops(models[e], "UNL A 1: no template", extra_sigma_bonds={0: 4},
      method="templates")
  given = given_charge("element S", 2)
  for e, bonds, method, keywords, total, n in (
      ("P", 4, "consensus", {}, 1, 1), ("P", 4, "template_free", {}, 1, 0),
      ("S", 4, "consensus", {}, 0, 1), ("S", 4, "template_free", {}, 0, 0),
      ("S", 2, "consensus", {}, 0, 0),
      ("S", 4, "consensus", {"specific_atom_charges": given}, 2, 0)):
    r = assert_charges(models[e], total, extra_sigma_bonds={0: bonds},
      method=method, **keywords)
    assert len(r.result.unchecked) == n, (e, bonds, method,
      r.result.unchecked)


def test_given_charges():
  """specific_atom_charges. TYR without HH is -1 with -1.0 given to OH, ALA
  with one H on N -1 with -1 given to N; CYS without HB2 and HG is 0 with 0
  given to CB, which then does not stop; catechol without its two H is 0 with
  both O given 0; Zn given +1 is one less. Stops: a charge on an H, on a C
  of four single bonds, none, -0.5 or +9, and one without a selection."""
  tyr = get_model(ccd_residue("TYR", ("HH",)))
  assert_charges(tyr, -1, [("OH", -1)])
  assert_charges(tyr, -1, [("OH", -1)],
    specific_atom_charges=given_charge("name OH", -1.0))
  for selection, charge, text in (("name HA", 1, "give the charge to the atom"),
                                  ("name CB", 1, "no closed shell"),
                                  ("name OH", None, "no charge for"),
                                  ("name OH", -0.5, "not an integer"),
                                  ("name OH", 9, "no closed shell"),
                                  (None, 1, "no atom_selection")):
    assert_stops(tyr, text,
      specific_atom_charges=given_charge(selection, charge))
  assert_charges(get_model(ccd_residue("ALA", ("H2",))), -1, [("N", -1)],
    specific_atom_charges=given_charge("name N", -1))
  assert_charges(get_model(ccd_residue("CYS", ("HB2", "HG"))), 0, [],
    specific_atom_charges=given_charge("name CB", 0))
  catechol = get_model(ccd_residue("CAQ", ("HO3", "HO4")),
                       stop_for_unknowns=False)
  assert_charges(catechol, 0,
    specific_atom_charges=given_charge("name O3 or name O4", 0))
  model = model_with_h(pdb_cys_zn)
  assert_charges(model, charges(model).total - 1,
    specific_atom_charges=given_charge("element ZN", 1))


def test_given_charges_and_templates():
  """Where a given charge is not that of the template. Sulfite, whose
  template charges two O, stops with one O given -1, whichever, and is -2
  with two. FMN with an H on N5, +1 by the templates, stops unless the
  charge of N1 or N5 is given; with one on N1 and N5 it stops unless both
  are. A stop names the first 40 atoms of a unit (60C)."""
  so3 = get_model(ccd_residue("SO3"), stop_for_unknowns=False)
  for name in ("O1", "O2", "O3"):
    assert_stops(so3,
      "-2 from residue templates, 0 from its atoms and bonds alone",
      specific_atom_charges=given_charge(f"name {name}", -1))
  assert_charges(so3, -2,
    specific_atom_charges=given_charge("name O1 or name O2", -1))
  fmn = charges(get_model(ccd_residue("FMN"), stop_for_unknowns=False)).total
  model = get_model(ccd_residue_with_h("FMN", (), {"HN5": ("N5", "C10")}),
                    stop_for_unknowns=False)
  assert_charges(model, fmn + 1, method="templates")
  assert_stops(model, "totals")
  assert_charges(model, fmn - 1,
    specific_atom_charges=given_charge("name N1", -1))
  assert_charges(model, fmn + 1,
    specific_atom_charges=given_charge("name N5", 1))
  model = get_model(ccd_residue_with_h("FMN", (), {"HN5": ("N5", "C10"),
    "HN1": ("N1", "C10")}), stop_for_unknowns=False)
  assert_stops(model, "two protonations")
  assert_charges(model, fmn,
    specific_atom_charges=given_charge("name N1 or name N5", 0))
  c60 = get_model(ccd_residue("60C"), stop_for_unknowns=False)
  assert_stops(c60, "and 20 more atoms",
    specific_atom_charges=given_charge("name C1", 1))


def test_multiplicities():
  """specific_atom_multiplicities. TYR without HH is 0 with a doublet on OH
  (each method) or on the residue, ASP without HD2 and HXT -1 (OXT-) with
  one on the residue and 0 with one on OD2 and one on OXT, or, OXT given 0,
  with one on OXT and one on the residue: an atom of a given charge may also
  be in a selection of several atoms. A doublet stays on the one atom it
  selects where its charge is given (ASP without HD2, OD2 given 0: 0); among
  several, an atom of a given charge does not take it (LYS without HXT, NZ
  given +1: +1), nor a metal (CYS and Zn, SG of the CYS; TYR after a Zn). It
  takes the place of an atom the model lacks (the O of methanol without its
  CH3: 0). The atom that has it is found by the method asked for first
  (paraquat, +2 by the consensus and 0 by its atoms alone: +1, on N1, and a
  stop by its atoms alone, none of them charged). A triplet, a doublet on a
  Zn, one on no atom and one without a selection leave the charges."""
  tyr = get_model(ccd_residue("TYR", ("HH",)))
  for method in formal_charges.methods:
    assert_charges(tyr, 0, [], method=method,
      specific_atom_multiplicities=doublet("name OH"))
  assert_charges(tyr, 0, specific_atom_multiplicities=doublet("resname TYR"))
  triplet = [group_args(atom_selection="name OH", multiplicity=3)]
  assert_charges(tyr, -1, specific_atom_multiplicities=triplet)
  for selection in ("name QQ", None):
    assert_charges(tyr, -1, specific_atom_multiplicities=doublet(selection))
  asp = get_model(ccd_residue("ASP", ("HD2", "HXT")))
  assert_charges(asp, -1, [("OXT", -1)],
    specific_atom_multiplicities=doublet("resname ASP"))
  assert_charges(asp, 0, [],
    specific_atom_multiplicities=doublet("name OD2") + doublet("name OXT"))
  assert_charges(asp, 0, specific_atom_charges=given_charge("name OXT", 0),
    specific_atom_multiplicities=doublet("name OXT") + doublet("resname ASP"))
  assert_charges(get_model(ccd_residue("ASP", ("HD2",))), 0, [],
    specific_atom_charges=given_charge("name OD2", 0),
    specific_atom_multiplicities=doublet("name OD2"))
  assert_charges(get_model(ccd_residue("LYS", ("HXT",))), 1, [("NZ", 1)],
    specific_atom_charges=given_charge("name NZ", 1),
    specific_atom_multiplicities=doublet("resname LYS"))
  model = model_with_h(pdb_cys_zn)
  assert_charges(model, charges(model).total,
    specific_atom_multiplicities=doublet("element ZN"))
  assert_charges(model, 2, [("N", 1), ("OXT", -1), ("ZN", 2)],
    specific_atom_multiplicities=doublet("element ZN or name SG"))
  header, atoms = ccd_residue("TYR", ("HH",)).split("\n", 1)
  zn = ("HETATM   90 ZN    ZN B   2      30.000  30.000  30.000  1.00 20.00"
        "          ZN\n")
  assert_charges(get_model(f"{header}\n{zn}{atoms}"), 2, [("ZN", 2)],
    specific_atom_multiplicities=doublet("all"))
  oh = get_model(ccd_residue("MOH", ("C", "H1", "H2", "H3")),
                 stop_for_unknowns=False)
  assert_charges(oh, 0, [], specific_atom_multiplicities=doublet("name O"))
  khj = get_model(ccd_residue("KHJ"), stop_for_unknowns=False)
  assert_charges(khj, 1, [("N1", 1)],
    specific_atom_multiplicities=doublet("resname KHJ"))
  assert_stops(khj, "none of the 14 atoms", method="template_free",
    specific_atom_multiplicities=doublet("resname KHJ"))


def test_multiplicities_that_stop():
  """A doublet stops on an atom whose given charge leaves it none (OH of TYR
  given -1), on an atom of TYR that lacks no bond (OH, CB), on the atoms of
  TYR, none of them charged (beside a lone H, on that H), on an H only, on
  atoms that all have a given charge, and where two doublets share an atom
  (ASP without HD2 and HXT: the residue twice, the residue and its OXT, the
  OXT twice, also with its charge given)."""
  assert_stops(get_model(ccd_residue("TYR", ("HH",))),
    "OH has charge -1 in specific_atom_charges",
    specific_atom_charges=given_charge("name OH", -1),
    specific_atom_multiplicities=doublet("name OH"))
  tyr = get_model(ccd_residue("TYR"))
  assert_stops(tyr, "OH has an unpaired electron and no bond its template "
    "has for it", method="templates",
    specific_atom_multiplicities=doublet("name OH"))
  assert_stops(tyr, "no closed shell",
    specific_atom_multiplicities=doublet("name CB"))
  whole = doublet("resname TYR")
  assert_stops(tyr, "specific_atom_multiplicities",
    "none of the 13 atoms of 'resname TYR'",
    specific_atom_multiplicities=whole)
  lone_h = ccd_residue("HOH", ("O", "H2")).split("\n", 1)[1].replace(
    " A   1 ", " A   2 ")
  assert_stops(get_model(ccd_residue("TYR") + lone_h),
    "H without a bonded heavy atom", specific_atom_multiplicities=whole)
  for selection, text in (("name HH", "only H"),
                          ("name OH or name N", "a given charge")):
    assert_stops(tyr, "specific_atom_multiplicities", text,
      specific_atom_charges=given_charge("name OH or name N", 0),
      specific_atom_multiplicities=doublet(selection))
  asp = get_model(ccd_residue("ASP", ("HD2", "HXT")))
  for first, second in (("resname ASP", "resname ASP"),
                        ("resname ASP", "name OXT"),
                        ("name OXT", "name OXT")):
    assert_stops(asp, "specific_atom_multiplicities", "both select",
      specific_atom_multiplicities=doublet(first) + doublet(second))
  assert_stops(asp, "specific_atom_multiplicities", "both select",
    specific_atom_charges=given_charge("name OXT", 0),
    specific_atom_multiplicities=2 * doublet("name OXT"))


def test_radicals():
  """Entries of radicals. NO is -1, a closed shell, and listed in unchecked;
  with -1 given to N it is not listed, and with a doublet on N it is 0. The
  nitroxide MTN stops, naming the O of its unpaired electron, and is 0 with a
  doublet."""
  no = get_model(ccd_residue("NO"), stop_for_unknowns=False)
  unchecked = assert_charges(no, -1).result.unchecked
  assert len(unchecked) == 1 and "specific_atom_multiplicities" in \
    unchecked[0], unchecked
  r = assert_charges(no, -1,
    specific_atom_charges=given_charge("name N", -1))
  assert r.result.unchecked == [], r.result.unchecked
  r = assert_charges(no, 0, specific_atom_multiplicities=doublet("name N"))
  assert r.result.unchecked == [], r.result.unchecked
  mtn = get_model(ccd_residue("MTN"), stop_for_unknowns=False)
  assert_stops(mtn, "O1 in specific_atom_multiplicities")
  assert_charges(mtn, 0, specific_atom_multiplicities=doublet("resname MTN"))


def test_text_of_stops():
  """The text of a stop has each problem once (a C short of a bond in ACT and
  cyanamide, the totals of SO3), ten at most and the number of the others
  (ten and eleven ACT)."""
  act = get_model(ccd_residue("ACT", ("H1",)))
  so3 = get_model(ccd_residue("SO3"), stop_for_unknowns=False)
  for model, text in (
      (act, "ACT A 1: CH3 lack(s) a bond (an H or an atom missing from the "
       "model; cap a cut bond or give it in extra_sigma_bonds)"),
      (so3, "SO3 A 1 O1 O2 O3 S: -2 from residue templates, 0 from its atoms "
       "and bonds alone (give its charges in specific_atom_charges)"),
      (get_model(ccd_residue("CNN", ("N2",)), stop_for_unknowns=False),
       "CNN A 1: C lack(s) a bond (an H or an atom missing from the model; "
       "cap a cut bond or give it in extra_sigma_bonds)")):
    found = str(assert_stops(model))
    assert found == f"Formal charges of {text}", found
  header, atoms = ccd_residue("ACT", ("H1",)).split("\n", 1)
  text = header + "\n"
  for k in range(11):
    for l in atoms.splitlines():
      text += l[:22] + "%4d" % (k + 1) + l[26:30] + "%8.3f" % (
        float(l[30:38]) + 8 * k) + l[38:] + "\n"
    if k > 8:
      found = str(assert_stops(get_model(text), "ACT A 10: CH3"))
      assert (" more" in found) == found.endswith(", 1 more") == (k == 10), \
        found
      assert found.count("ACT A ") == 10, found


def test_names_in_stops():
  """A stop names the residue of each atom of a unit (ALA-ALA-ALA without
  the HA of residue 3), the MODEL of a residue where it has a number (ACT in
  MODEL 2), and why there is no template (no entry, an atom not in it)."""
  model = get_model("".join(l + "\n" for l in pdb_ala_ala_ala.splitlines()
                            if l[12:16] != " HA " or l[22:26] != "   3"))
  assert_stops(model, "ALA A 2 C O / ALA A 3 N CA C O OXT: ",
    method="template_free")
  header, atoms = ccd_residue("ACT", ("H1",)).split("\n", 1)
  model = get_model(header + "\nMODEL        2\n" + atoms + "ENDMDL\n")
  assert_stops(model, "Formal charges of model 2 ACT A 1: CH3")
  model = get_model(ccd_residue("ACT").replace("ACT", "9QX"),
                    stop_for_unknowns=False)
  assert_stops(model, "no template (no CCD entry 9QX)")
  model = get_model(ccd_residue("ALA").replace(" CB ", " CX "),
                    stop_for_unknowns=False)
  assert_stops(model, "CX not in the CCD entry ALA")


def test_shared_atoms():
  """A model on hierarchy.select() without copy_atoms, of residues 2 and 3 of
  ALA-ALA-ALA, has its own charges (-1: the N of residue 2), and its source
  keeps its own (+1)."""
  model = get_model(pdb_ala_ala_ala)
  hierarchy = model.get_hierarchy()
  selection = hierarchy.atom_selection_cache().selection("resseq 2:3")
  shared = mmtbx.model.manager(model_input=None,
    pdb_hierarchy=hierarchy.select(selection),
    crystal_symmetry=model.crystal_symmetry(), log=null_out())
  shared.process(make_restraints=True)
  assert_charges(shared, -1, [("N", -1)])
  assert_charges(model, 1, [("N", 1)])


def test_symmetry_copies():
  """Bonds to symmetry copies: CYS SG bonded to its own copy is 0 with HG;
  without, SG is -1, and 0 with the bond given; two CYS bonded through a copy
  are -2; acetate with its C on a special position is -1 from its atoms."""
  assert charges(get_model(pdb_cys_symmetry)).total == 0
  model = get_model("".join(l + "\n" for l in pdb_cys_symmetry.splitlines()
                            if " HG " not in l))
  assert_charges(model, -1, [("SG", -1)])
  assert_charges(model, 0, [],
    extra_sigma_bonds={i_seq_of(model, 1, "SG"): 1})
  lines = pdb_cys_symmetry.splitlines()
  text = [lines[0]]
  for chain, d in (("A", 2), ("B", -2)):
    for l in lines[1:]:
      if " HG " in l: continue
      text.append(l[:21] + chain + l[22:30] + "%8.3f" % (float(l[30:38]) + d)
                  + l[38:46] + "%8.3f" % (float(l[46:54]) + d) + l[54:])
  model = get_model("\n".join(text) + "\n")
  assert charges(model).total == -2
  model = get_model(pdb_act_special)
  assert charges(model, method="template_free").total == -1


def test_electrons_engine():
  """electrons.run(engine="formal_charges") gives the formal_charges total, or
  with return_formal_charges its charges as electrons per i_seq, 0 for an
  uncharged atom and a KeyError for another key (a bond, an i_seq outside
  the model), with get_total_charge, get_charged_atoms (in the order of the
  model: a Zn before a TYR without HH) and show."""
  model = get_model(ccd_residue("ASP", ("HD2",)))
  assert electrons.run(model=model, engine="formal_charges") == -1
  result = electrons.run(model=model, engine="formal_charges",
                         return_formal_charges=True)
  od2 = i_seq_of(model, 1, "OD2")
  assert result.get_total_charge() == -1 and dict(result) == {od2: 1}
  assert [(a.name.strip(), e) for a, e in result.get_charged_atoms()] == \
    [("OD2", 1)], result.get_charged_atoms()
  assert result.hierarchy is model.get_hierarchy()
  cg = i_seq_of(model, 1, "CG")
  assert result[od2] == 1 and result[cg] == 0 and result.get(cg) is None
  for key in ((cg, od2), model.get_number_of_atoms(), -1):
    assert_raises(KeyError, lambda: result[key])
  assert str(result) == result.show(), str(result)
  assert "OD2" in result.show() and "-1" in result.show(), result.show()
  header, atoms = ccd_residue("TYR", ("HH",)).split("\n", 1)
  zn = ("HETATM   90 ZN    ZN B   2      30.000  30.000  30.000  1.00 20.00"
        "          ZN\n")
  result = electrons.run(model=get_model(f"{header}\n{zn}{atoms}"),
                         engine="formal_charges", return_formal_charges=True)
  assert [a.name.strip() for a, e in result.get_charged_atoms()] == \
    ["ZN", "OH"], result.get_charged_atoms()


def test_electrons_engine_lists():
  """show of the electrons.run result lists the units where the templates
  were taken over the atoms and those without a template, or says that no
  atom is charged. A plain total comes with these two lists printed and
  nothing else (paraquat: the one unit its template decides; a sulfate
  without a template: its total); verbose=True prints show instead, and with
  return_formal_charges nothing is printed without it. Both go to log where
  one is given, also where run makes the model from records (NO; ASP without
  HD2)."""
  assert electrons.run(model=get_model(ccd_residue("HOH")),
    engine="formal_charges", return_formal_charges=True).show() == \
    "  no charged atoms\n"
  khj = get_model(ccd_residue("KHJ"), stop_for_unknowns=False)
  result = electrons.run(model=khj, engine="formal_charges",
                         return_formal_charges=True)
  assert "2 from residue templates, 0 from its atoms" in result.show(), \
    result.show()
  shown = electrons.run(model=get_model(pdb_sulfate, cif_sulfate),
                        engine="formal_charges",
                        return_formal_charges=True).show()
  assert "not checked by a template: 9QX A 1 " in shown, shown
  sulfate = get_model(pdb_sulfate, cif_sulfate)
  log, printed = StringIO(), StringIO()
  with redirect_stdout(printed):
    assert electrons.run(model=sulfate, engine="formal_charges") == -2
    assert electrons.run(model=sulfate, engine="formal_charges",
                         log=log) == -2
    assert electrons.run(raw_records=ccd_residue("NO").splitlines(),
                         engine="formal_charges", log=log) == -1
  assert printed.getvalue().startswith(
    "  not checked by a template: 9QX A 1 ") and \
    printed.getvalue().count("\n") == 1, printed.getvalue()
  assert [l[:36] for l in log.getvalue().splitlines()] == [
    "  not checked by a template: 9QX A 1",
    "  not checked by a template: NO A 1 "], log.getvalue()
  taken = ("2 from residue templates, 0 from its atoms and bonds alone: the "
           "templates' charges are taken\n")
  log, printed = StringIO(), StringIO()
  with redirect_stdout(printed):
    assert electrons.run(model=khj, engine="formal_charges") == 2
    assert electrons.run(model=khj, engine="formal_charges", log=log) == 2
    electrons.run(model=khj, engine="formal_charges",
                  return_formal_charges=True)
  for text in (printed.getvalue(), log.getvalue()):
    assert text.count("\n") == 1 and taken in text, text
  printed = StringIO()
  with redirect_stdout(printed):
    assert electrons.run(model=khj, engine="formal_charges",
                         verbose=True) == 2
  assert "2 from residue templates, 0 from its atoms" in \
    printed.getvalue(), printed.getvalue()
  log, printed = StringIO(), StringIO()
  with redirect_stdout(printed):
    assert electrons.run(model=sulfate, engine="formal_charges",
                         verbose=True, log=log) == -2
  assert log.getvalue() == shown, log.getvalue()
  assert printed.getvalue() == "", printed.getvalue()
  records = ccd_residue("ASP", ("HD2",)).splitlines()
  log, printed = StringIO(), StringIO()
  with redirect_stdout(printed):
    assert electrons.run(raw_records=records, engine="formal_charges",
                         verbose=True, log=log) == -1
  assert " OD2 " in log.getvalue() and printed.getvalue() == "", \
    (log.getvalue(), printed.getvalue())
  with redirect_stdout(printed):
    assert electrons.run(raw_records=records, engine="formal_charges",
                         verbose=True) == -1
  assert " OD2 " in printed.getvalue(), printed.getvalue()


def test_electrons_engine_options():
  """electrons.run passes on extra_sigma_bonds, a stop (CYS without HB2 and
  HG) and given charges and multiplicities, all three and the engine also
  where it makes the model from records or a hierarchy (TYR without HH with
  a doublet: 0; a Cu, which stops without a charge, given 2; ALA without
  OXT, which stops without the bond of C: 0). An unknown engine, or given
  charges or multiplicities with the old one, is a ValueError."""
  model = get_model(pdb_unl, stop_for_unknowns=False)
  extra = dict((i_seq_of(model, 1, n), 4) for n in ("C1", "C2", "C3"))
  assert electrons.run(model=model, engine="formal_charges",
                       extra_sigma_bonds=extra) == 0
  cys = get_model(ccd_residue("CYS", ("HB2", "HG")))
  assert_raises(Sorry,
                lambda: electrons.run(model=cys, engine="formal_charges"),
               "CB lack(s) a bond")
  model = model_with_h(pdb_cys_zn)
  zn = given_charge("element ZN", 1)
  assert electrons.run(model=model, engine="formal_charges",
    specific_atom_charges=zn) == charges(model).total - 1
  tyr = get_model(ccd_residue("TYR", ("HH",)))
  unpaired = doublet("name OH")
  assert electrons.run(model=tyr, engine="formal_charges") == -1
  assert electrons.run(model=tyr, engine="formal_charges",
                       specific_atom_multiplicities=unpaired) == 0
  for code, drop, total, keywords in (
      ("TYR", ("HH",), 0, {"specific_atom_multiplicities": unpaired}),
      ("CU", (), 2, {"specific_atom_charges":
                     given_charge("element CU", 2)}),
      ("ALA", ("OXT", "HXT"), 0, {"extra_sigma_bonds": {i_seq_of(get_model(
        ccd_residue("ALA", ("OXT", "HXT"))), 1, "C"): 1}})):
    records = ccd_residue(code, drop).splitlines()
    inp = iotbx.pdb.input(lines=records, source_info=None)
    for source in ({"raw_records": records},
                   {"pdb_hierarchy": inp.construct_hierarchy(),
                    "crystal_symmetry": inp.crystal_symmetry()}):
      assert electrons.run(engine="formal_charges", **source,
                           **keywords) == total, (code, keywords)
  for keywords, text in (
      ({"engine": "other"}, "unknown engine 'other'"),
      ({"specific_atom_charges": zn}, "engine='formal_charges'"),
      ({"specific_atom_multiplicities": unpaired},
       "engine='formal_charges'")):
    assert_raises(ValueError, lambda: electrons.run(model=model, **keywords),
                  text)


if __name__ == "__main__":
  if not chemical_components_present():
    print("chem_data/chemical_components missing, skipping")
  else:
    test_altlocs()
    test_lys_h_and_d()
    test_h_and_d_pairs()
    test_unbonded_hydrogens()
    test_hydrons()
    test_parents_of_hydrogens()
    test_water_hydrogens()
    test_consensus_ties()
    test_consensus_templates_taken()
    test_consensus()
    test_consensus_aromatic_ties()
    test_consensus_takes_atoms()
    test_template_free()
    test_units_on_metals()
    test_element_x()
    test_lone_phosphorus_and_sulfur()
    test_given_charges()
    test_given_charges_and_templates()
    test_multiplicities()
    test_multiplicities_that_stop()
    test_radicals()
    test_text_of_stops()
    test_names_in_stops()
    test_shared_atoms()
    test_symmetry_copies()
    test_electrons_engine()
    test_electrons_engine_lists()
    test_electrons_engine_options()
    print("OK")
