from __future__ import absolute_import, division, print_function
import math, os, re
from libtbx.utils import null_out
from mmtbx.kinemage.tst_validation_names import from_builder, from_run, models
from mmtbx.regression import tst_validation_input_atom_names as names

"""
The kinemage judges a model with IUPAC names and labels it with the names of
the file (tst_validation_names.py). Here: the sticks of the H and D of the
symmetric pairs.
"""

OPTION = "kinemage.pdb_interpretation.flip_symmetric_amino_acids=True"

def sticks(kin, residues):
  """per MODEL group that has some: (heavy atom, H or D, length) of the
  sticks to the H and D of the methyls of Leu and Val and of NH1 and NH2 of
  Arg in residues (as " A  98")"""
  h_name = "[hd][dgh][12][123]$"
  xyz = r" +(-?\d+\.\d+) +(-?\d+\.\d+) +(-?\d+\.\d+)"
  line = re.compile(r"\{(....) [^}]*\} P%s \{(....) [^}]*\} L(?: '.')?%s"
    % (xyz, xyz))
  result = []
  for part in re.split(r"(?m)^(?=@group )", kin):
    found = []
    for l in part.splitlines():
      m = line.match(l)
      if m is None or not any(r in l for r in residues): continue
      ends = [(m.group(1), [float(x) for x in m.group(2, 3, 4)]),
        (m.group(5), [float(x) for x in m.group(6, 7, 8)])]
      ends.sort(key=lambda end: re.match(h_name, end[0]) is not None)
      (heavy, site_1), (h, site_2) = ends
      if re.match(h_name, h) is None: continue
      found.append((heavy.strip(), h, math.dist(site_1, site_2)))
    if found: result.append(found)
  return result

def check_sticks(kin, residues, n_models, n_sticks, case):
  """every H or D is drawn once, with its letter, to the atom it is named
  after; case: (route, "H" or "D")"""
  found = sticks(kin, residues)
  assert len(found) == n_models, (case, len(found))
  for group in found:
    assert len(group) == n_sticks, (case, group)
    assert len(set(h for heavy, h, length in group)) == n_sticks, (case, group)
    for heavy, h, length in group:
      assert h[0] == case[1].lower(), (case, group) # these D are named D
      assert heavy in ("c" + h[1:3], "n" + h[1:3]), (case, group)
      assert 0.8 < length < 1.2, (case, group)

def test_sticks_of_h_and_d():
  """H and D of an exchanged pair (HD11 and DD11 on CD1) are drawn to the
  atom they are named after: Leu 98 and Val 99 with exchanged methyls,
  Arg 189 with exchanged NH1 and NH2. With the names of the file and with
  IUPAC names; for one MODEL and for two.
  A limit, not tested here: H and D named with the digit first (1HD1) are
  drawn to the other atom of the pair."""
  for fixture, select, residues, n in (
      (names.input_names_methyl_str(), lambda resseq, name:
        (resseq == 98 and name.startswith("HD")) or
        (resseq == 99 and name.startswith("HG")), (" A  98", " A  99"), 12),
      (names.input_names_str(), lambda resseq, name:
        resseq == 189 and name.startswith("HH"), (" A 189",), 4)):
    with_h = names.reduce_switch.add_hydrogens(names.model_from_str(fixture),
      old=False, log=null_out()).model_as_pdb()
    for isotope in "HD":
      text = names._input_names_lines(with_h, select,
        lambda l: [names._in_altloc(l, " ", name=isotope + l[13:16],
          element=isotope)])
      for case, kin, n_models in (
          ("run", from_run(text), 1),
          ("run, IUPAC", from_run(text, OPTION), 1),
          ("builder", from_builder(text), 1),
          ("builder, two MODELs", from_builder(models(text, text)), 2)):
        check_sticks(kin, residues, n_models, n, (case, isotope))
  print("test_sticks_of_h_and_d OK")

if __name__ == "__main__":
  import tempfile, shutil
  here = os.getcwd()
  tmp = tempfile.mkdtemp()
  os.chdir(tmp)
  try:
    test_sticks_of_h_and_d()
  finally:
    os.chdir(here)
    shutil.rmtree(tmp)
  print("OK")
