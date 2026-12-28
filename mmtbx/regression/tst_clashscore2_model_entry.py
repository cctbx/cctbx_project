from iotbx.data_manager import DataManager
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out, Sorry
from mmtbx import hydrogens
from mmtbx.monomer_library import server
from mmtbx.rotamer.rotamer_eval import find_rotarama_data_dir
from mmtbx.validation import clashscore
from mmtbx.validation import clashscore2
import mmtbx.validation.molprobity

'''
With mmtbx.hydrogens.USE_OLD_REDUCE = False the clashscore of the model
statistics (geometry_statistics().clash()) and of MolProbity is that of the
new pair: reduce2 places the H and probe2 counts (clashscore2), through
clashscore2.clashscore2_of_model(). Neither old reduce nor old probe is
started, and the Probe file for Coot is probe2's raw output.
The old pair with the flag on, and the list of Asn/Gln/His flips:
tst_clashscore2_model_entry_2.py. MolProbity, the Probe file and pickling:
tst_clashscore2_model_entry_3.py. Restraint files of the user: _4. Failures:
_5. Several MODELs, no unit cell: _6. An H without a bonded atom, the
neutron table: _7. The Sorry of H placement: _8. Two processes: _9. The
order of the atoms: _10. What is left out of the copy: _11. Nothing
printed: _12. What the texts say of the clashes and H left out: _13 to
_16; of the atoms of unknown element: _17, _18. An H without a bonded
heavy atom in any residue:
tst_clashscore2_unbonded_h.py; the command: ..._unbonded_h_program.py
and ..._unbonded_h_command.py; when it was the last H:
..._unbonded_h_placement.py; segids: ..._unbonded_h_segid.py; an H
alone in its residue group: ..._unbonded_h_same_labels.py.
'''

# GLY-SER-ALA of tst_reduce_switch.py: one clash (SER OG, ALA N) with H added
pdb_str = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
ATOM      1  N   GLY A   1       8.000   8.000   8.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       9.000   8.000   8.000  1.00 10.00           C
ATOM      3  C   GLY A   1       9.500   9.400   8.000  1.00 10.00           C
ATOM      4  O   GLY A   1       8.800  10.400   8.000  1.00 10.00           O
ATOM      5  N   SER A   2      10.800   9.500   8.000  1.00 10.00           N
ATOM      6  CA  SER A   2      11.500  10.800   8.000  1.00 10.00           C
ATOM      7  C   SER A   2      13.000  10.600   8.000  1.00 10.00           C
ATOM      8  O   SER A   2      13.500   9.500   8.000  1.00 10.00           O
ATOM      9  CB  SER A   2      11.200  11.700   9.200  1.00 10.00           C
ATOM     10  OG  SER A   2      11.800  12.950   9.000  1.00 10.00           O
ATOM     11  N   ALA A   3      13.700  11.700   8.000  1.00 10.00           N
ATOM     12  CA  ALA A   3      15.150  11.700   8.000  1.00 10.00           C
ATOM     13  C   ALA A   3      15.700  13.100   8.000  1.00 10.00           C
ATOM     14  O   ALA A   3      15.000  14.100   8.000  1.00 10.00           O
ATOM     15  CB  ALA A   3      15.650  10.950   9.230  1.00 10.00           C
TER
"""

cryst1 = pdb_str.splitlines()[0] + "\n"

# no restraints: its bonded atoms are clashes for probe2, and are left out
unl = """\
HETATM   16  C1  UNL B   1      15.000   5.000   5.000  1.00 20.00           C
HETATM   17  C2  UNL B   1      16.400   5.000   5.000  1.00 20.00           C
HETATM   18  O1  UNL B   1      17.100   6.100   5.000  1.00 20.00           O
TER
"""

models = [("peptide", pdb_str + "END\n"),
          ("peptide and UNL", pdb_str + unl + "END\n"),
          ("UNL", cryst1 + unl + "END\n")]

def data_available(validation=False):
  """The monomer library is found; validation: also the rotamer and
  Ramachandran data. Says what is skipped."""
  missing = []
  if not server.find_mon_lib_file(
      relative_path_components=["list", "mon_lib_list.cif"]):
    missing.append("the monomer library")
  if validation and not find_rotarama_data_dir(optional=True):
    missing.append("the rotamer and Ramachandran data")
  if missing:
    print("Skipping: needs " + " and ".join(missing))
  return not missing

def model_from_str(text, process=True):
  dm = DataManager(['model'])
  dm.process_model_str("test.pdb", text)
  model = dm.get_model()
  model.add_crystal_symmetry_if_necessary()
  if process:
    model.set_stop_for_unknowns(False)
    model.set_log(null_out())
    model.process(make_restraints=True)
  return model

class flag_off(object):
  """USE_OLD_REDUCE = False, and no start of old reduce or old probe."""
  def __enter__(self):
    self.saved = (hydrogens.USE_OLD_REDUCE, clashscore.run_reduce_with_timeout,
      clashscore.probe_clashscore_manager.run_probe_clashscore)
    self.calls = []
    def reduce_spy(*args, **kwds):
      self.calls.append(("reduce", kwds.get("parameters")))
      return self.saved[1](*args, **kwds)
    def probe_spy(manager, *args, **kwds):
      self.calls.append(("probe", None))
      return self.saved[2](manager, *args, **kwds)
    hydrogens.USE_OLD_REDUCE = False
    clashscore.run_reduce_with_timeout = reduce_spy
    clashscore.probe_clashscore_manager.run_probe_clashscore = probe_spy
    return self
  def __exit__(self, *args):
    hydrogens.USE_OLD_REDUCE = self.saved[0]
    clashscore.run_reduce_with_timeout = self.saved[1]
    clashscore.probe_clashscore_manager.run_probe_clashscore = self.saved[2]

def atoms_of(model):
  atoms = model.get_hierarchy().atoms()
  return [a.id_str() for a in atoms], atoms.extract_xyz()

def assert_unchanged(model, before, label):
  ids, sites = atoms_of(model)
  assert ids == before[0], label
  assert approx_equal(sites, before[1], eps=1.e-6, out=None), label
  assert not model.has_hd(), label

def clash_list(result):
  return [(c.atoms_info[0].id_str(), c.atoms_info[1].id_str(),
           round(c.overlap, 3)) for c in result.results]

def reference(text, **kwds):
  """clashscore2 as the command runs it, the residues without restraints
  allowed; the data manager is held with the result."""
  dm = DataManager(['model'])
  dm.process_model_str("test.pdb", text)
  result = clashscore2.clashscore2(hydrogens.default_probe_phil(), dm,
    keep_hydrogens=True, ignore_missing_restraints=True, out=null_out(),
    ccd_message_out=null_out(), **kwds)
  return dm, result

def test_statistics_new_pair():
  """clash() with the flag off: no old program, the score and list of
  clashscore2, the model as it was; residues without restraints are named"""
  for label, text in models:
    model = model_from_str(text)
    before = atoms_of(model)
    dm, expected = reference(text)
    with flag_off() as spy:
      stats = model.geometry_statistics(fast_clash=False,
        condensed_probe=False)
      clash = stats.clash()
    assert spy.calls == [], (label, spy.calls)
    assert_unchanged(model, before, label)
    assert isinstance(clash.clashes, clashscore2.clashscore2), label
    assert approx_equal(clash.score, expected.get_clashscore(), eps=1.e-6,
      out=None), (label, clash.score, expected.get_clashscore())
    assert clash_list(clash.clashes) == clash_list(expected), label
    # the Probe file text is made only on request
    assert clash.clashes.probe_clashscore_manager.probe_unformatted is None
    left_out = clash.clashes.residues_without_restraints
    if "UNL" in label:
      assert left_out == expected.residues_without_restraints, label
      assert [(r["resname"], r["chain_id"], r["resseq"].strip(),
               r["num_clashes_left_out"]) for r in left_out[""]] == \
        [("UNL", "B", "1", expected.residues_without_restraints[""][0][
          "num_clashes_left_out"])], (label, left_out)
      assert left_out[""][0]["num_clashes_left_out"] > 0, label
      # the model has atoms that are scored: a number, also when it is 0
      assert clash.score is not None, label
    else:
      assert left_out == {}, label
    if label == "peptide":
      assert len(clash.clashes.results) == 1, clash_list(clash.clashes)
      assert approx_equal(clash.score, 1000. / 30, eps=1.e-3, out=None)
  # the default of the statistics: the number alone
  model = model_from_str(models[0][1])
  with flag_off() as spy:
    clash = model.geometry_statistics().clash()
  assert spy.calls == [], spy.calls
  assert approx_equal(clash.score, 1000. / 30, eps=1.e-3, out=None)

def test_no_score_is_none():
  """reduce2 cannot place the H (Sorry of placement): no score, not 0"""
  model = model_from_str(models[0][1])
  saved = hydrogens.place_and_optimize_hydrogens
  attempts = []
  def stop(*args, **kwds):
    attempts.append(1)
    raise Sorry("no H")
  with flag_off() as spy:
    try:
      hydrogens.place_and_optimize_hydrogens = stop
      stats = model.geometry_statistics()
      clash = stats.clash()
      again = stats.clash()
    finally:
      hydrogens.place_and_optimize_hydrogens = saved
  assert clash.score is None and clash.clashes is None
  assert again.score is None and again.clashes is None
  # not tried again
  assert len(attempts) == 1, attempts
  assert spy.calls == [], spy.calls

def bad_overlaps(text):
  """Per atom pair of the Probe file: the deepest bad overlap (<= -0.4 A),
  without the pairs that have an H-bond; all records have 19 fields."""
  worst, hbonds = {}, set()
  lines = [l for l in text.splitlines() if l.strip()]
  assert len(lines) > 0
  for line in lines:
    fields = line.split(":")
    assert len(fields) == 19, line
    pair = tuple(sorted(fields[3:5]))
    gap = float(fields[6])
    for i in (14, 15, 16, 17, 18):
      float(fields[i])
    if fields[2] == "hb":
      hbonds.add(pair)
    elif fields[2] == "bo" and gap <= -0.4:
      worst[pair] = min(gap, worst.get(pair, 0))
  return sorted(round(gap, 3) for pair, gap in worst.items()
                if pair not in hbonds), lines

def no_flips():
  flags = mmtbx.validation.molprobity.molprobity_flags()
  flags.nqh = False
  return flags

def test_model_after_reset():
  """a model that was processed and then lost its restraints and interpreted
  residues (reset_after_changing_hierarchy()): the result of a fresh model"""
  for label, text in models[1:2]:
    fresh = model_from_str(text)
    expected = clashscore2.clashscore2_of_model(fresh)
    model = model_from_str(text)
    model.reset_after_changing_hierarchy()
    assert model.processed()
    assert model.get_restraints_manager() is None
    before = atoms_of(model)
    with flag_off() as spy:
      result = clashscore2.clashscore2_of_model(model)
    assert spy.calls == [], (label, spy.calls)
    assert_unchanged(model, before, label)
    assert model.get_restraints_manager() is None
    assert approx_equal(result.get_clashscore(), expected.get_clashscore(),
      eps=1.e-6, out=None), label
    assert clash_list(result) == clash_list(expected), label
    assert len(clash_list(result)) == 1, label
    assert result.residues_without_restraints == \
      expected.residues_without_restraints, label

if __name__ == "__main__":
  if data_available():
    test_statistics_new_pair()
    test_no_score_is_none()
    test_model_after_reset()
    print("OK")
