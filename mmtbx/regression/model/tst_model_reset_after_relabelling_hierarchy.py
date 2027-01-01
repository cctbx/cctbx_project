"""mmtbx.model.manager.reset_after_relabelling_hierarchy: a model whose
hierarchy was relabelled in place keeps its restraints, with scatterer
labels and atom selections that follow the new labels; a hierarchy whose
atoms moved is refused."""
import iotbx.pdb
import mmtbx.model
from libtbx.utils import null_out
from scitbx.array_family import flex

pdb_str = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   GLY A   1      10.000  10.000  10.000  1.00 20.00           N
ATOM      2  CA  GLY A   1      11.460  10.000  10.000  1.00 20.00           C
ATOM      3  C   GLY A   1      12.000  11.420  10.000  1.00 20.00           C
ATOM      4  O   GLY A   1      11.300  12.400  10.000  1.00 20.00           O
ATOM      5  N   GLY A   2      13.330  11.500  10.000  1.00 20.00           N
ATOM      6  CA  GLY A   2      14.000  12.800  10.000  1.00 20.00           C
ATOM      7  C   GLY A   2      15.500  12.700  10.000  1.00 20.00           C
ATOM      8  O   GLY A   2      16.100  11.600  10.000  1.00 20.00           O
"""

def get_model():
  """The processed model of pdb_str."""
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(source_info=None, lines=pdb_str),
    log=null_out())
  model.process(make_restraints=True)
  return model

def test_relabelled():
  """Chain A renamed B and GLY 2 renumbered 12, in place: the model keeps
  its restraints and the scale factors of their weights, also in a model
  selected from it, and its scatterer labels and atom selections follow
  the new labels; a model without an X-ray structure (no CRYST1) too."""
  model = get_model()
  assert model.scale_restraints(factor=10.,
    density_rank=flex.double(model.size(), 0.9))
  n_scales = len(model.rsm.bond_scales) + len(model.rsm.angle_scales)
  assert n_scales > 0
  grm = model.get_restraints_manager()
  assert model.selection("chain A").count(True) == 8
  hierarchy = model.get_hierarchy()
  hierarchy.only_chain().id = "B"
  hierarchy.only_chain().residue_groups()[1].resseq = "  12"
  model.reset_after_relabelling_hierarchy()
  assert model.get_restraints_manager() is grm
  n = model.selection("chain B and resseq 12").count(True)
  assert n == 4, n
  labels = list(model.get_site_labels())
  assert labels == [a.id_str() for a in hierarchy.atoms()], labels
  rsm = model.select(flex.bool(model.size(), True)).rsm
  n = len(rsm.bond_scales) + len(rsm.angle_scales)
  assert n == n_scales, (n, n_scales)
  model = mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,
    lines=[l for l in pdb_str.splitlines() if not l.startswith("CRYST1")]),
    log=null_out())
  assert model.get_xray_structure() is None
  model.get_hierarchy().only_chain().id = "B"
  model.reset_after_relabelling_hierarchy()
  assert model.selection("chain B").count(True) == 8

def test_moved_atoms_refused():
  """Two atoms that changed places, or an atom removed, which the
  restraints and scatterers would no longer match: AssertionError."""
  model = get_model()
  atoms = model.get_hierarchy().atoms()
  xyz = atoms[0].xyz
  atoms[0].set_xyz(atoms[1].xyz)
  atoms[1].set_xyz(xyz)
  try:
    model.reset_after_relabelling_hierarchy()
  except AssertionError:
    pass
  else:
    raise AssertionError("moved atoms accepted")
  model = get_model()
  ag = list(model.get_hierarchy().atom_groups())[0]
  ag.remove_atom(ag.atoms()[-1])
  try:
    model.reset_after_relabelling_hierarchy()
  except AssertionError:
    pass
  else:
    raise AssertionError("removed atom accepted")

if __name__ == "__main__":
  test_relabelled()
  test_moved_atoms_refused()
  print("OK")
