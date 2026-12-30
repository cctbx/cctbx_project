from unittest import mock
import mmtbx.model
from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_caller_bonds as b
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2

'''
An ensemble whose MODELs have the same atoms is interpreted once and the
interpretation is shared, with mmtbx.hydrogens.USE_OLD_REDUCE = False.
A bond that only the restraints of the caller's model have, in some of
the MODELs, does not cost a further interpretation: the shared
interpretation stays as it was, and a copy of it takes the bonds. Counted
are the calls of mmtbx.model.manager.process(), not the time. The bond in
the last MODEL and in every other one: tst_clashscore2_caller_bonds_4.py.
Two MODELs: tst_clashscore2_caller_bonds.py.
'''

n_models = 5
# of process(), for five MODELs of ALA and CYS without H and without water
n_process = 7

def ensemble_with_bonds(in_models):
  """five identical MODELs of ALA and CYS, the bond CB-SG added to the
  restraints in the MODELs in_models (from 0); the caller's model, the
  result and the number of process() calls of the scoring"""
  text = b.cryst1 + "".join(["MODEL     %4d\n" % (i + 1) + b.ala + b.cys +
    "ENDMDL\n" for i in range(n_models)]) + "END\n"
  model = t.model_from_str(text)
  n_atoms = model.get_number_of_atoms() // n_models
  for i in in_models:
    b.add_bond(model, i * n_atoms + b.i_cb, i * n_atoms + b.i_sg)
  assert b.bonds_of(model) == (9 * n_models + len(in_models), 0)
  calls = []
  real = mmtbx.model.manager.process
  def counted(self, *args, **kwds):
    calls.append(1)
    return real(self, *args, **kwds)
  with mock.patch.object(mmtbx.model.manager, "process", counted):
    with t.flag_off() as spy:
      result = clashscore2.clashscore2_of_model(model)
  assert spy.calls == [], spy.calls
  assert b.bonds_of(model) == (9 * n_models + len(in_models), 0)
  return model, result, len(calls)

def check(in_models):
  """no clash in a MODEL with the bond, the seven of two unlinked residues
  in the others; the number of interpretations of the ensemble without a
  bond"""
  model, result, n = ensemble_with_bonds(in_models)
  ids = [m.id for m in model.get_hierarchy().models()]
  assert len(ids) == n_models and sorted(result.list_dict) == sorted(ids)
  for i, model_id in enumerate(ids):
    n_clashes = 0 if i in in_models else 7
    assert len(result.list_dict[model_id]) == n_clashes, (in_models, i,
      result.list_dict[model_id])
    assert approx_equal(result.clash_dict[model_id], n_clashes * 1000. / 25,
      eps=1.e-6, out=None), (in_models, i)
  assert n == n_process, (in_models, n)

def test_bond_in_the_first_model():
  """without a bond; the bond in MODEL 1 alone: the same number of
  interpretations"""
  check([])
  check([0])

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_bond_in_the_first_model()
    print("OK")
