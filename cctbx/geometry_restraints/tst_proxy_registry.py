from __future__ import absolute_import, division, print_function
from cctbx import geometry_restraints
from cctbx.array_family import flex
from libtbx import group_args
from libtbx.test_utils import Exception_expected
from six.moves import cStringIO as StringIO
import pickle
import sys

class source_info_server(object):
  def n_expected_atoms(self): return 0
  def labels(self): return "labels"

class source_info(object):
  def __init__(self, labels, n_expected_atoms):
    self._labels = labels
    self._n_expected_atoms = n_expected_atoms
  def n_expected_atoms(self): return self._n_expected_atoms
  def labels(self): return self._labels

def exercise_ncs_copy_lookup():
  "Atoms of NCS copies by atoms of NCS masters."
  lookup = geometry_restraints.ncs_copy_lookup()
  assert lookup.copy_i_seqs([]) == []
  assert lookup.copy_i_seqs([1]) == []
  lookup.add_group(master_iselection=flex.size_t([0,1,2,3]))
  lookup.add_copy(copy_iselection=flex.size_t([4,5,6,7]))
  lookup.add_copy(copy_iselection=flex.size_t([10,12,11,13]))
  lookup.add_group(master_iselection=flex.size_t([15,16]))
  assert lookup.copy_i_seqs([1]) == [[5], [12]]
  assert lookup.copy_i_seqs([1, 3]) == [[5, 7], [12, 13]]
  assert lookup.copy_i_seqs((3, 1, 0)) == [[7, 5, 4], [13, 12, 10]]
  # a master without copies
  assert lookup.copy_i_seqs([16, 15]) == []
  # the first atom is in no master: no copies, the others are not looked at
  assert lookup.copy_i_seqs([8]) == []
  assert lookup.copy_i_seqs([8, 1]) == []
  # the first atom is in a master, another one is not
  try: lookup.copy_i_seqs([1, 8])
  except AssertionError as e: assert str(e) == "8, {0, 1, 2, 3}"
  else: raise Exception_expected
  try: lookup.copy_i_seqs([1, 15])
  except AssertionError as e: assert str(e) == "15, {0, 1, 2, 3}"
  else: raise Exception_expected
  try: lookup.copy_i_seqs([])
  except IndexError: pass
  else: raise Exception_expected
  # a copy shorter than its master
  lookup.add_copy(copy_iselection=flex.size_t([17]))
  assert lookup.copy_i_seqs([15]) == [[17]]
  try: lookup.copy_i_seqs([16])
  except IndexError: pass
  else: raise Exception_expected

def proxy_table(table):
  "dicts as lists, in insertion order"
  if isinstance(table, list):
    return [list(d.items()) for d in table]
  return [(k, list(d.items())) for k, d in table.items()]

def ncs_example():
  """
  15 atoms: master 0-3 with two copies, the second in another atom order;
  8, 9 and 14 are in no NCS group. Proxies made for this example are
  those of the master and the other atoms, numbered 0-6.
  """
  lookup = geometry_restraints.ncs_copy_lookup()
  lookup.add_group(master_iselection=flex.size_t([0,1,2,3]))
  lookup.add_copy(copy_iselection=flex.size_t([4,5,6,7]))
  lookup.add_copy(copy_iselection=flex.size_t([10,12,11,13]))
  return group_args(
    nrgl=group_args(copy_lookup=lookup),
    masters_and_rest_iselection=flex.size_t([0,1,2,3,8,9,14]))

def exercise_expand_with_ncs_bond():
  "expand_with_ncs of the bond registry"
  example = ncs_example()
  r = geometry_restraints.bond_simple_proxy_registry(
    n_seq=15, strict_conflict_handling=False)
  r.initialize_table()
  r.process(source_info("b01", 4), geometry_restraints.bond_simple_proxy(
    i_seqs=(0,1), distance_ideal=1.5, weight=4, slack=0.1, limit=2,
    top_out=True, origin_id=1))
  r.process(source_info("b12", 5), geometry_restraints.bond_simple_proxy(
    i_seqs=(1,2), distance_ideal=1.3, weight=9))
  r.process(source_info("b45", 6), geometry_restraints.bond_simple_proxy(
    i_seqs=(4,5), distance_ideal=1.2, weight=1))
  r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  assert [(p.i_seqs, p.distance_ideal, p.weight, p.slack, p.limit, p.top_out,
           p.origin_id) for p in r.proxies] == [
    ((0, 1), 1.5, 4.0, 0.1, 2.0, True, 1),
    ((1, 2), 1.3, 9.0, 0.0, -1.0, False, 0),
    ((8, 9), 1.2, 1.0, 0.0, -1.0, False, 0),
    ((4, 5), 1.5, 4.0, 0.1, 2.0, True, 1),
    ((10, 12), 1.5, 4.0, 0.1, 2.0, True, 1),
    ((5, 6), 1.3, 9.0, 0.0, -1.0, False, 0),
    ((11, 12), 1.3, 9.0, 0.0, -1.0, False, 0)]
  # Entries of the proxies present before keep their old numbering, but
  # that of b45 (4, 5) is replaced by the first copy of b01, which is 4-5
  # in the new numbering. All entries of copies have the same value. The
  # second copy of bond 1-2 is entered as 12-11, not sorted.
  assert proxy_table(r.table) == [
    [(1, 0)], [(2, 1)], [], [], [(5, 3)], [(6, 3)], [], [], [], [],
    [(12, 3)], [], [(11, 3)], [], []]
  assert list(r.source_labels) == [
    "b01", "b12", "b45", "b01", "b01", "b12", "b12"]
  assert list(r.source_n_expected_atoms) == [4, 5, 6, 4, 4, 5, 5]
  # one atom of a proxy in a master, the other in no NCS group
  r = geometry_restraints.bond_simple_proxy_registry(
    n_seq=15, strict_conflict_handling=False)
  r.initialize_table()
  r.process(source_info("b34", 4), geometry_restraints.bond_simple_proxy(
    i_seqs=(3,4), distance_ideal=1.5, weight=4))
  try: r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  except AssertionError as e: assert str(e) == "8, {0, 1, 2, 3}"
  else: raise Exception_expected

def exercise_expand_with_ncs_angle():
  "expand_with_ncs of the angle registry"
  example = ncs_example()
  r = geometry_restraints.angle_proxy_registry(strict_conflict_handling=False)
  r.initialize_table()
  # no proxies
  r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  assert r.proxies.size() == 0
  assert r.table == {}
  assert r.source_labels.size() == 0
  r.process(source_info("a102", 4), geometry_restraints.angle_proxy(
    i_seqs=(1,0,2), angle_ideal=110, weight=2, slack=1, origin_id=2))
  r.process(source_info("a456", 3), geometry_restraints.angle_proxy(
    i_seqs=(6,4,5), angle_ideal=120, weight=1))
  r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  assert [(p.i_seqs, p.angle_ideal, p.weight, p.slack, p.origin_id)
          for p in r.proxies] == [
    ((1, 0, 2), 110.0, 2.0, 1.0, 2),
    ((9, 8, 14), 120.0, 1.0, 0.0, 0),
    ((5, 4, 6), 110.0, 2.0, 1.0, 2),
    ((11, 10, 12), 110.0, 2.0, 1.0, 2)]
  # The second copy, 12-10-11, is entered sorted. The first copy has the
  # key of a456 in the old numbering and replaces that entry.
  assert proxy_table(r.table) == [
    (0, [((1, 2), 0)]), (4, [((5, 6), 2)]), (10, [((11, 12), 2)])]
  assert list(r.source_labels) == ["a102", "a456", "a102", "a102"]
  assert list(r.source_n_expected_atoms) == [4, 3, 4, 4]
  # a proxy of an atom that masters_and_rest_iselection does not have
  r = geometry_restraints.angle_proxy_registry(strict_conflict_handling=False)
  r.initialize_table()
  r.process(source_info("a456", 3), geometry_restraints.angle_proxy(
    i_seqs=(6,4,5), angle_ideal=120, weight=1))
  try: r.expand_with_ncs(example.nrgl, flex.size_t([0,1,2,3,8,9]))
  except IndexError: pass
  else: raise Exception_expected

def exercise_expand_with_ncs_dihedral_chirality():
  "expand_with_ncs of the dihedral and chirality registries"
  example = ncs_example()
  r = geometry_restraints.dihedral_proxy_registry(
    strict_conflict_handling=False)
  r.initialize_table()
  r.process(source_info("d0123", 4), geometry_restraints.dihedral_proxy(
    i_seqs=(0,1,2,3), angle_ideal=60, weight=3, periodicity=3,
    alt_angle_ideals=[70., -80.], origin_id=1))
  r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  assert [(p.i_seqs, p.angle_ideal, p.weight, p.periodicity,
           p.alt_angle_ideals, p.origin_id) for p in r.proxies] == [
    ((0, 1, 2, 3), 60.0, 3.0, 3, (70.0, -80.0), 1),
    ((4, 5, 6, 7), 60.0, 3.0, 3, (70.0, -80.0), 1),
    ((10, 11, 12, 13), -60.0, 3.0, 3, (-70.0, 80.0), 1)]
  assert proxy_table(r.table) == [
    (0, [((1, 2, 3), 0)]), (4, [((5, 6, 7), 1)]), (10, [((11, 12, 13), 1)])]
  assert list(r.source_labels) == ["d0123", "d0123", "d0123"]
  assert list(r.source_n_expected_atoms) == [4, 4, 4]
  #
  r = geometry_restraints.chirality_proxy_registry(
    strict_conflict_handling=False)
  r.initialize_table()
  r.process(source_info("c0123", 4), geometry_restraints.chirality_proxy(
    i_seqs=(0,1,2,3), volume_ideal=2.5, both_signs=False, weight=5,
    origin_id=0))
  r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  assert [(p.i_seqs, p.volume_ideal, p.both_signs, p.weight, p.origin_id)
          for p in r.proxies] == [
    ((0, 1, 2, 3), 2.5, False, 5.0, 0),
    ((4, 5, 6, 7), 2.5, False, 5.0, 0),
    ((10, 11, 12, 13), -2.5, False, 5.0, 0)]
  assert proxy_table(r.table) == [
    (0, [((1, 2, 3), 0)]), (4, [((5, 6, 7), 1)]), (10, [((11, 12, 13), 1)])]
  assert list(r.source_labels) == ["c0123", "c0123", "c0123"]
  assert list(r.source_n_expected_atoms) == [4, 4, 4]

def exercise_expand_with_ncs_planarity():
  "expand_with_ncs of the planarity registry"
  example = ncs_example()
  r = geometry_restraints.planarity_proxy_registry(
    strict_conflict_handling=False)
  r.initialize_table()
  r.process(source_info("p0123", 4), geometry_restraints.planarity_proxy(
    i_seqs=flex.size_t([0,1,2,3]), weights=flex.double([1,2,3,4]),
    origin_id=1))
  r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  assert [(list(p.i_seqs), list(p.weights), p.origin_id)
          for p in r.proxies] == [
    ([0, 1, 2, 3], [1.0, 2.0, 3.0, 4.0], 1),
    ([4, 5, 6, 7], [1.0, 2.0, 3.0, 4.0], 1),
    ([10, 11, 12, 13], [1.0, 3.0, 2.0, 4.0], 1)]
  # no entries for the copies
  assert proxy_table(r.table) == [(0, [((1, 2, 3), 0)])]
  assert list(r.source_labels) == ["p0123", "p0123", "p0123"]
  assert list(r.source_n_expected_atoms) == [4, 4, 4]

def exercise_expand_with_ncs_unsorted_proxy():
  """
  A proxy that is stored unsorted, which a registry does not do itself.
  Copies of a dihedral take the ideal value of the master after it was
  sorted and are sorted again: the first copy ends with the other sign.
  Copies of a chirality or planarity take the values from before the
  sorting.
  """
  example = ncs_example()
  r = geometry_restraints.dihedral_proxy_registry(
    strict_conflict_handling=False)
  r.initialize_table()
  p = geometry_restraints.dihedral_proxy(
    i_seqs=(3,1,2,0), angle_ideal=60, weight=3)
  r.process(source_info("d3120", 4), p)
  r.proxies[0] = p
  r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  assert [(p.i_seqs, p.angle_ideal) for p in r.proxies] == [
    ((0, 1, 2, 3), -60.0), ((4, 5, 6, 7), 60.0), ((10, 11, 12, 13), -60.0)]
  #
  r = geometry_restraints.chirality_proxy_registry(
    strict_conflict_handling=False)
  r.initialize_table()
  p = geometry_restraints.chirality_proxy(
    i_seqs=(0,3,2,1), volume_ideal=2.5, both_signs=False, weight=5,
    origin_id=0)
  r.process(source_info("c0321", 4), p)
  r.proxies[0] = p
  r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  assert [(p.i_seqs, p.volume_ideal) for p in r.proxies] == [
    ((0, 1, 2, 3), -2.5), ((4, 5, 6, 7), -2.5), ((10, 11, 12, 13), 2.5)]
  #
  r = geometry_restraints.planarity_proxy_registry(
    strict_conflict_handling=False)
  r.initialize_table()
  p = geometry_restraints.planarity_proxy(
    i_seqs=flex.size_t([3,1,2,0]), weights=flex.double([1,2,3,4]))
  r.process(source_info("p3120", 4), p)
  r.proxies[0] = p
  r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  assert [(list(p.i_seqs), list(p.weights)) for p in r.proxies] == [
    ([0, 1, 2, 3], [4.0, 2.0, 3.0, 1.0]),
    ([4, 5, 6, 7], [4.0, 2.0, 3.0, 1.0]),
    ([10, 11, 12, 13], [4.0, 3.0, 2.0, 1.0])]

def result_of(process_result):
  return (process_result.is_new, process_result.is_conflicting,
    process_result.conflict_source_labels)

def exercise_process():
  "process(): a new proxy, the same again, a conflict, a resolved conflict"
  angle_proxy = geometry_restraints.angle_proxy
  r = geometry_restraints.angle_proxy_registry(strict_conflict_handling=False)
  assert r.table is None
  assert r.source_labels is None
  assert r.source_n_expected_atoms is None
  r.initialize_table()
  assert r.table == {}
  res = r.process(source_info("a", 4), angle_proxy(
    i_seqs=(7,2,4), angle_ideal=110, weight=1, slack=3, origin_id=2))
  assert result_of(res) == (True, False, None)
  p = r.proxies[0]
  assert (p.i_seqs, p.angle_ideal, p.weight, p.slack, p.origin_id) == (
    (4,2,7), 110, 1, 3, 2)
  # the central atom is the key of the outer dict
  assert r.table == {2: {(4, 7): 0}}
  # the other direction, the ideal value within the tolerance
  res = r.process(source_info("b", 4), angle_proxy(
    i_seqs=(4,2,7), angle_ideal=110+5e-7, weight=1))
  assert result_of(res) == (False, False, None)
  assert r.proxies.size() == 1
  assert r.proxies[0].angle_ideal == 110
  # a full turn away is the same angle
  res = r.process(source_info("b", 4), angle_proxy(
    i_seqs=(4,2,7), angle_ideal=110-360, weight=1))
  assert result_of(res) == (False, False, None)
  # another ideal value, the same number of expected atoms
  res = r.process(source_info("b", 4), angle_proxy(
    i_seqs=(4,2,7), angle_ideal=111, weight=1))
  assert result_of(res) == (False, True, ("a", "b"))
  assert r.n_resolved_conflicts == 0
  res = r.process(source_info("b", 4), angle_proxy(
    i_seqs=(4,2,7), angle_ideal=110, weight=1.1))
  assert result_of(res) == (False, True, ("a", "b"))
  # not beyond a wider tolerance
  res = r.process(source_info("b", 4), angle_proxy(
    i_seqs=(4,2,7), angle_ideal=111, weight=1), tolerance=2)
  assert result_of(res) == (False, False, None)
  # the source with fewer expected atoms gives way
  res = r.process(source_info("c", 3), angle_proxy(
    i_seqs=(4,2,7), angle_ideal=111, weight=1))
  assert result_of(res) == (False, False, None)
  assert r.n_resolved_conflicts == 1
  assert r.proxies[0].angle_ideal == 110
  assert list(r.source_labels) == ["a"]
  assert list(r.source_n_expected_atoms) == [4]
  # the source with more expected atoms takes the place
  res = r.process(source_info("d", 5), angle_proxy(
    i_seqs=(7,2,4), angle_ideal=111, weight=1))
  assert result_of(res) == (False, False, None)
  assert r.n_resolved_conflicts == 2
  assert r.proxies.size() == 1
  assert (r.proxies[0].i_seqs, r.proxies[0].angle_ideal) == ((4,2,7), 111)
  assert list(r.source_labels) == ["a, d"]
  assert list(r.source_n_expected_atoms) == [5]
  # strict: a conflict whatever the numbers of expected atoms
  r = geometry_restraints.angle_proxy_registry(strict_conflict_handling=True)
  r.initialize_table()
  r.process(source_info("a", 4), angle_proxy(
    i_seqs=(4,2,7), angle_ideal=110, weight=1))
  res = r.process(source_info("d", 5), angle_proxy(
    i_seqs=(4,2,7), angle_ideal=111, weight=1))
  assert result_of(res) == (False, True, ("a", "d"))
  assert r.n_resolved_conflicts == 0
  assert r.proxies[0].angle_ideal == 110
  # replace_in_place: the parameters go to the proxy that is present
  res = r.process(source_info("b", 4), angle_proxy(
    i_seqs=(7,2,4), angle_ideal=120, weight=2, slack=3, origin_id=1),
    replace_in_place=True)
  assert result_of(res) == (False, False, None)
  p = r.proxies[0]
  assert (p.i_seqs, p.angle_ideal, p.weight, p.slack, p.origin_id) == (
    (4,2,7), 120, 2, 3, 0)
  assert list(r.source_labels) == ["a"]

def exercise_many_proxies():
  "many proxies with atoms in common: each one is found as itself"
  n = 300
  r = geometry_restraints.angle_proxy_registry(strict_conflict_handling=False)
  r.initialize_table()
  for k in range(n):
    res = r.process(source_info("s", 3), geometry_restraints.angle_proxy(
      i_seqs=(1+k, 0, 1001+(7*k)%n), angle_ideal=100, weight=1))
    assert res.is_new
  assert r.proxies.size() == n
  for k in range(n):
    assert r.lookup_i_proxy((1001+(7*k)%n, 0, 1+k)) == k
    assert r.lookup_i_proxy((1+k, 0, 2000)) is None
  assert list(r.table.keys()) == [0]
  assert list(r.table[0].values()) == list(range(n))

def exercise_initialize_and_discard_table():
  "the table is made again for each model; the proxies stay"
  angle_proxy = geometry_restraints.angle_proxy
  r = geometry_restraints.angle_proxy_registry(strict_conflict_handling=False)
  r.initialize_table()
  r.process(source_info("a", 4), angle_proxy(
    i_seqs=(4,2,7), angle_ideal=110, weight=1))
  labels = r.source_labels
  r.initialize_table()
  assert r.table == {}
  assert r.source_labels.size() == 0
  assert r.source_n_expected_atoms.size() == 0
  assert list(labels) == ["a"]
  assert r.proxies.size() == 1
  res = r.process(source_info("b", 4), angle_proxy(
    i_seqs=(4,2,7), angle_ideal=120, weight=1))
  assert result_of(res) == (True, False, None)
  assert r.table == {2: {(4, 7): 1}}
  assert list(r.source_labels) == ["b"]
  # a conflict with it: its label is looked up with the index of the
  # proxy (a defect of the Python classes, kept)
  try: r.process(source_info("c", 4), angle_proxy(
    i_seqs=(4,2,7), angle_ideal=130, weight=1))
  except IndexError as e: assert str(e) == "Index out of range."
  else: raise Exception_expected
  r.discard_table()
  assert r.table is None
  assert r.source_labels is None
  assert r.source_n_expected_atoms is None
  assert [p.i_seqs for p in r.proxies] == [(4,2,7), (4,2,7)]

def exercise_table_copy_no_table_and_silent_conflicts():
  """
  registry.table is a copy; calls that need the table raise RuntimeError
  without one; a weight conflict prints nothing.
  """
  angle_proxy = geometry_restraints.angle_proxy
  r = geometry_restraints.angle_proxy_registry(strict_conflict_handling=False)
  p = angle_proxy(i_seqs=(4,2,7), angle_ideal=110, weight=1)
  for call in (
        lambda: r.process(source_info("a", 4), p),
        lambda: r.add_if_not_duplicated(proxy=p),
        lambda: r.lookup_i_proxy((4,2,7))):
    try: call()
    except RuntimeError as e:
      assert str(e) == "proxy registry without a table: call initialize_table()"
    else: raise Exception_expected
  assert r.proxies.size() == 0
  r.initialize_table()
  r.table[5] = {}
  assert r.table == {}
  planarity = geometry_restraints.planarity_proxy_registry(
    strict_conflict_handling=True)
  parallelity = geometry_restraints.parallelity_proxy_registry(
    strict_conflict_handling=True)
  def planarity_proxy(weight):
    return geometry_restraints.planarity_proxy(
      i_seqs=flex.size_t([0,1,2]), weights=flex.double([1,1,weight]))
  def parallelity_proxy(weight):
    return geometry_restraints.parallelity_proxy(
      i_seqs=flex.size_t([0,1,2]), j_seqs=flex.size_t([3,4,5]), weight=weight)
  out = StringIO()
  stdout, sys.stdout = sys.stdout, out
  try:
    for r, proxy in ((planarity, planarity_proxy),
                     (parallelity, parallelity_proxy)):
      r.initialize_table()
      assert r.process(source_info("a", 4), proxy(1)).is_new
      assert r.process(source_info("b", 4), proxy(2)).is_conflicting
  finally:
    sys.stdout = stdout
  assert out.getvalue() == ""

def exercise_add_if_not_duplicated():
  "add_if_not_duplicated(): a proxy without a source"
  r = geometry_restraints.dihedral_proxy_registry(
    strict_conflict_handling=False)
  r.initialize_table()
  p = geometry_restraints.dihedral_proxy(
    i_seqs=(5,1,2,3), angle_ideal=60, weight=1)
  assert r.add_if_not_duplicated(proxy=p)
  assert not r.add_if_not_duplicated(proxy=p)
  assert [(q.i_seqs, q.angle_ideal) for q in r.proxies] == [((3,1,2,5), -60)]
  assert r.table == {3: {(1, 2, 5): 0}}
  assert r.source_labels.size() == 0
  assert r.source_n_expected_atoms.size() == 0
  r = geometry_restraints.chirality_proxy_registry(
    strict_conflict_handling=False)
  r.initialize_table()
  p = geometry_restraints.chirality_proxy(
    i_seqs=(0,3,2,1), volume_ideal=2.5, both_signs=False, weight=1,
    origin_id=0)
  assert r.add_if_not_duplicated(proxy=p)
  assert not r.add_if_not_duplicated(proxy=p)
  assert r.table == {0: {(1, 2, 3): 0}}
  r = geometry_restraints.planarity_proxy_registry(
    strict_conflict_handling=False)
  r.initialize_table()
  p = geometry_restraints.planarity_proxy(
    i_seqs=flex.size_t([6,1,3,2]), weights=flex.double([1,2,3,4]))
  assert r.add_if_not_duplicated(proxy=p)
  assert not r.add_if_not_duplicated(proxy=p)
  assert r.table == {1: {(2, 3, 6): 0}}
  assert list(r.proxies[0].weights) == [2, 4, 3, 1]
  # a plane of the first atoms of that one, and one that starts with it
  for i_seqs in ([1,2,3], [1,2,3,6,7]):
    p = geometry_restraints.planarity_proxy(
      i_seqs=flex.size_t(i_seqs), weights=flex.double([1]*len(i_seqs)))
    assert r.add_if_not_duplicated(proxy=p)
    assert not r.add_if_not_duplicated(proxy=p)
  assert r.table == {1: {(2, 3, 6): 0, (2, 3): 1, (2, 3, 6, 7): 2}}
  try: r.add_if_not_duplicated(proxy=geometry_restraints.planarity_proxy(
    i_seqs=flex.size_t([6,1]), weights=flex.double([1,2])))
  except AssertionError: pass
  else: raise Exception_expected

def exercise_bond_registry():
  "the bond registry: table by first atom, is_proxy_set, replace_in_place"
  bond_simple_proxy = geometry_restraints.bond_simple_proxy
  r = geometry_restraints.bond_simple_proxy_registry(
    n_seq=4, strict_conflict_handling=False)
  assert r.n_seq == 4
  r.initialize_table()
  assert r.table == [{}, {}, {}, {}]
  res = r.process(source_info("a", 4), bond_simple_proxy(
    i_seqs=(3,1), distance_ideal=1.5, weight=4, origin_id=1))
  assert result_of(res) == (True, False, None)
  assert r.table == [{}, {3: 0}, {}, {}]
  res = r.process(source_info("b", 4), bond_simple_proxy(
    i_seqs=(1,3), distance_ideal=1.5+5e-7, weight=4))
  assert result_of(res) == (False, False, None)
  assert r.is_proxy_set(i_seqs=[1,3])
  assert not r.is_proxy_set(i_seqs=[3,1])
  assert not r.is_proxy_set(i_seqs=(1,2))
  res = r.process(source_info("b", 4), bond_simple_proxy(
    i_seqs=(1,3), distance_ideal=1.6, weight=4))
  assert result_of(res) == (False, True, ("a", "b"))
  res = r.process(source_info("b", 4), bond_simple_proxy(
    i_seqs=(1,3), distance_ideal=1.5, weight=5))
  assert result_of(res) == (False, True, ("a", "b"))
  # replace_in_place: the parameters, not the origin; no conflict
  res = r.process(source_info("b", 4), bond_simple_proxy(
    i_seqs=(1,3), distance_ideal=1.6, weight=5, slack=0.1, limit=2,
    top_out=True, origin_id=2), replace_in_place=True)
  assert result_of(res) == (False, False, None)
  p = r.proxies[0]
  assert (p.i_seqs, p.distance_ideal, p.weight, p.slack, p.limit, p.top_out,
          p.origin_id) == ((1,3), 1.6, 5, 0.1, 2, True, 1)
  assert list(r.source_labels) == ["a"]
  res = r.process(source_info("c", 4), bond_simple_proxy(
    i_seqs=(2,0), distance_ideal=1.3, weight=1), replace_in_place=True)
  assert result_of(res) == (True, False, None)
  assert r.table == [{2: 1}, {3: 0}, {}, {}]
  assert list(r.source_labels) == ["a", "c"]
  # an atom outside the table
  for call in (
        lambda: r.process(source_info("d", 4), bond_simple_proxy(
          i_seqs=(4,5), distance_ideal=1.3, weight=1)),
        lambda: r.is_proxy_set(i_seqs=(4,5))):
    try: call()
    except IndexError as e: assert str(e) == "list index out of range"
    else: raise Exception_expected
  assert r.proxies.size() == 2
  # a proxy appended or assigned through registry.proxies is in the registry
  q = bond_simple_proxy(i_seqs=(0,1), distance_ideal=1.2, weight=2)
  r.proxies.append(q)
  assert r.proxies.size() == 3
  r.proxies[0] = q
  assert [p.distance_ideal for p in r.proxies] == [1.2, 1.3, 1.2]
  # pdb_interpretation frees the bond proxies this way
  r.proxies = None
  assert r.proxies is None
  try: r.process(source_info("d", 4), bond_simple_proxy(
    i_seqs=(0,3), distance_ideal=1.3, weight=1))
  except AttributeError as e:
    assert str(e) == "'NoneType' object has no attribute 'size'"
  else: raise Exception_expected

def exercise_atoms_in_table():
  "atoms_in_table() of the bond registry: the atoms of its bonds"
  bond_simple_proxy = geometry_restraints.bond_simple_proxy
  r = geometry_restraints.bond_simple_proxy_registry(
    n_seq=4, strict_conflict_handling=False)
  r.initialize_table()
  assert list(r.atoms_in_table()) == [False, False, False, False]
  r.process(source_info("a", 4), bond_simple_proxy(
    i_seqs=(3,1), distance_ideal=1.5, weight=4))
  assert list(r.atoms_in_table()) == [False, True, False, True]
  r.process(source_info("c", 4), bond_simple_proxy(
    i_seqs=(2,0), distance_ideal=1.3, weight=1))
  assert list(r.atoms_in_table()) == [True, True, True, True]

def exercise_conflict_rules():
  "what counts as a conflict for dihedrals, chiralities and planarities"
  def conflict(registry_type, p1, p2, **kw):
    r = registry_type(strict_conflict_handling=True)
    r.initialize_table()
    r.process(source_info("a", 4), p1)
    return r.process(source_info("b", 4), p2, **kw).is_conflicting
  dihedral_proxy = geometry_restraints.dihedral_proxy
  r = geometry_restraints.dihedral_proxy_registry
  def d(angle_ideal, weight=1, periodicity=0):
    return dihedral_proxy(i_seqs=(0,1,2,3), angle_ideal=angle_ideal,
      weight=weight, periodicity=periodicity)
  assert not conflict(r, d(60), d(60))
  assert conflict(r, d(60), d(61))
  assert conflict(r, d(60), d(60, weight=2))
  assert conflict(r, d(60), d(60, periodicity=1))
  # the period is 360/periodicity, and 360 if the periodicity is negative
  assert not conflict(r, d(60, periodicity=3), d(180, periodicity=3))
  assert conflict(r, d(60, periodicity=-3), d(180, periodicity=-3))
  assert not conflict(r, d(60, periodicity=-3), d(420, periodicity=-3))
  # an infinite difference of the ideal values: the error of math.fmod()
  inf = float("inf")
  for p1, p2 in ((d(60), d(inf)), (d(-inf), d(60)), (d(inf), d(-inf))):
    try: conflict(r, p1, p2)
    except ValueError as e: assert str(e) == "math domain error"
    else: raise Exception_expected
  a = geometry_restraints.angle_proxy
  try: conflict(geometry_restraints.angle_proxy_registry,
    a(i_seqs=(0,1,2), angle_ideal=110, weight=1),
    a(i_seqs=(0,1,2), angle_ideal=inf, weight=1))
  except ValueError as e: assert str(e) == "math domain error"
  else: raise Exception_expected
  # replace_in_place
  r = r(strict_conflict_handling=True)
  r.initialize_table()
  r.process(source_info("a", 4), dihedral_proxy(
    i_seqs=(0,1,2,3), angle_ideal=60, weight=1, origin_id=1))
  r.process(source_info("b", 4), dihedral_proxy(
    i_seqs=(3,2,1,0), angle_ideal=70, weight=2, periodicity=3,
    alt_angle_ideals=[80.], limit=5, top_out=True, slack=4, origin_id=2),
    replace_in_place=True)
  p = r.proxies[0]
  assert (p.i_seqs, p.angle_ideal, p.weight, p.periodicity,
          p.alt_angle_ideals, p.limit, p.top_out, p.slack, p.origin_id) == (
    (0,1,2,3), 70, 2, 3, (80,), 5, True, 4, 1)
  #
  chirality_proxy = geometry_restraints.chirality_proxy
  r = geometry_restraints.chirality_proxy_registry
  def c(volume_ideal, weight=1):
    return chirality_proxy(i_seqs=(0,1,2,3), volume_ideal=volume_ideal,
      both_signs=False, weight=weight, origin_id=0)
  assert not conflict(r, c(2.5), c(2.5))
  assert conflict(r, c(2.5), c(2.6))
  assert conflict(r, c(2.5), c(2.5, weight=2))
  assert not conflict(r, c(2.5), c(2.6), tolerance=0.2)
  #
  planarity_proxy = geometry_restraints.planarity_proxy
  r = geometry_restraints.planarity_proxy_registry
  def p(w):
    return planarity_proxy(
      i_seqs=flex.size_t([0,1,2,3]), weights=flex.double([2500,2500,2500,w]))
  assert not conflict(r, p(2500), p(2500))
  assert conflict(r, p(2500), p(2501))
  # a difference above the tolerance that is lost when it is added to
  # 1e10 times the weight is no conflict
  assert not conflict(r, p(2500), p(2500.001))
  assert conflict(r, p(2500), p(2500.01))
  r = r(strict_conflict_handling=True)
  r.initialize_table()
  try: r.process(source_info("a", 4), planarity_proxy(
    i_seqs=flex.size_t(), weights=flex.double()))
  except AssertionError: pass
  else: raise Exception_expected

def exercise_parallelity_registry():
  "the parallelity registry: two planes in either order"
  parallelity_proxy = geometry_restraints.parallelity_proxy
  def p(i_seqs, j_seqs, weight=0.05):
    return parallelity_proxy(i_seqs=flex.size_t(i_seqs),
      j_seqs=flex.size_t(j_seqs), weight=weight, target_angle_deg=10,
      slack=2, limit=3, top_out=True, origin_id=1)
  r = geometry_restraints.parallelity_proxy_registry(
    strict_conflict_handling=False)
  assert r.table is None
  r.initialize_table()
  assert r.table == {}
  res = r.process(source_info("a", 4), p([3,1,2], [7,5,6,4]))
  assert result_of(res) == (True, False, None)
  q = r.proxies[0]
  assert (list(q.i_seqs), list(q.j_seqs), q.weight, q.target_angle_deg,
          q.slack, q.limit, q.top_out, q.origin_id) == (
    [1,2,3], [4,5,6,7], 0.05, 10, 2, 3, True, 1)
  assert r.table == {((1,2,3), (4,5,6,7)): 0}
  # the same planes, also exchanged
  for i_seqs, j_seqs in (([1,2,3], [4,5,6,7]), ([4,5,6,7], [1,2,3])):
    res = r.process(source_info("b", 4), p(i_seqs, j_seqs))
    assert result_of(res) == (False, False, None)
    res = r.process(source_info("b", 4), p(i_seqs, j_seqs, weight=0.1))
    assert result_of(res) == (False, True, ("a", "b"))
    assert not r.add_if_not_duplicated(proxy=p(i_seqs, j_seqs))
  # other planes with the same atoms in all
  res = r.process(source_info("c", 5), p([1,2,3,4], [5,6,7]))
  assert result_of(res) == (True, False, None)
  # the source with more expected atoms takes the place
  res = r.process(source_info("d", 5), p([4,5,6,7], [1,2,3], weight=0.1))
  assert result_of(res) == (False, False, None)
  assert r.n_resolved_conflicts == 1
  q = r.proxies[0]
  assert (list(q.i_seqs), list(q.j_seqs), q.weight) == (
    [4,5,6,7], [1,2,3], 0.1)
  assert list(r.source_labels) == ["a, d", "c"]
  assert list(r.source_n_expected_atoms) == [5, 5]
  assert r.add_if_not_duplicated(proxy=p([8,9,10], [1,2,3]))
  assert r.table == {((1,2,3), (4,5,6,7)): 0, ((1,2,3,4), (5,6,7)): 1,
    ((8,9,10), (1,2,3)): 2}
  assert list(r.table.values()) == [0, 1, 2]
  assert r.source_labels.size() == 2
  l = pickle.loads(pickle.dumps(r, pickle.HIGHEST_PROTOCOL))
  assert l.table == r.table
  assert not l.add_if_not_duplicated(proxy=p([1,2,3], [10,9,8]))
  # a plane of two atoms, which a proxy can have only if one of its
  # arrays is resized after it was made
  for shrink_j in (False, True):
    i_seqs, j_seqs = flex.size_t([1,2,3]), flex.size_t([4,5,6])
    q = parallelity_proxy(i_seqs=i_seqs, j_seqs=j_seqs, weight=0.05)
    (j_seqs if shrink_j else i_seqs).resize(2)
    for call in (lambda: r.process(source_info("e", 4), q),
                 lambda: r.add_if_not_duplicated(proxy=q)):
      try: call()
      except AssertionError: pass
      else: raise Exception_expected
  assert r.proxies.size() == 3
  # NCS expansion: nothing to do without proxies
  example = ncs_example()
  r = geometry_restraints.parallelity_proxy_registry(
    strict_conflict_handling=False)
  r.initialize_table()
  r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  assert r.proxies.size() == 0
  assert r.table == {}
  # and an error with one (a defect of the Python class, kept)
  r.process(source_info("a", 4), p([3,1,2], [0,5,6]))
  try: r.expand_with_ncs(example.nrgl, example.masters_and_rest_iselection)
  except AttributeError as e: assert "sort_i_seqs" in str(e)
  else: raise Exception_expected

def exercise_pickle():
  "a pickled registry: its attributes, proxies, table and source arrays"
  r = geometry_restraints.bond_simple_proxy_registry(
    n_seq=4, strict_conflict_handling=True)
  r.initialize_table()
  r.process(source_info("a", 4), geometry_restraints.bond_simple_proxy(
    i_seqs=(3,1), distance_ideal=1.5, weight=4))
  r.process(source_info("b", 5), geometry_restraints.bond_simple_proxy(
    i_seqs=(1,2), distance_ideal=1.4, weight=4))
  r.n_resolved_conflicts = 3
  l = pickle.loads(pickle.dumps(r, pickle.HIGHEST_PROTOCOL))
  assert (l.n_seq, l.strict_conflict_handling, l.n_resolved_conflicts) == (
    4, True, 3)
  assert l.table == [{}, {3: 0, 2: 1}, {}, {}]
  assert list(l.table[1].items()) == [(3, 0), (2, 1)]
  assert [(p.i_seqs, p.distance_ideal) for p in l.proxies] == [
    ((1,3), 1.5), ((1,2), 1.4)]
  assert list(l.source_labels) == ["a", "b"]
  assert list(l.source_n_expected_atoms) == [4, 5]
  assert l.is_proxy_set(i_seqs=(1,2))
  res = l.process(source_info("c", 4), geometry_restraints.bond_simple_proxy(
    i_seqs=(1,2), distance_ideal=1.3, weight=4))
  assert result_of(res) == (False, True, ("b", "c"))
  r = geometry_restraints.planarity_proxy_registry(
    strict_conflict_handling=False)
  l = pickle.loads(pickle.dumps(r, pickle.HIGHEST_PROTOCOL))
  assert l.table is None
  assert l.proxies.size() == 0
  assert not l.strict_conflict_handling
  # the proxy of an entry is not the one with the number of the entry
  r = geometry_restraints.angle_proxy_registry(strict_conflict_handling=False)
  for angle_ideal in (110, 120):
    r.initialize_table()
    r.process(source_info("a", 4), geometry_restraints.angle_proxy(
      i_seqs=(4,2,7), angle_ideal=angle_ideal, weight=1))
  l = pickle.loads(pickle.dumps(r, pickle.HIGHEST_PROTOCOL))
  assert l.table == {2: {(4, 7): 1}}
  assert l.lookup_i_proxy((7,2,4)) == 1
  assert [p.angle_ideal for p in l.proxies] == [110, 120]

REGISTRIES = ("bond_simple", "angle", "dihedral", "const_dihedral",
  "chirality", "planarity")

def six_registries():
  gr = geometry_restraints
  result = group_args(
    bond_simple=gr.bond_simple_proxy_registry(
      n_seq=20, strict_conflict_handling=False),
    angle=gr.angle_proxy_registry(strict_conflict_handling=False),
    dihedral=gr.dihedral_proxy_registry(strict_conflict_handling=False),
    const_dihedral=gr.dihedral_proxy_registry(strict_conflict_handling=False),
    chirality=gr.chirality_proxy_registry(strict_conflict_handling=False),
    planarity=gr.planarity_proxy_registry(strict_conflict_handling=False))
  for name in REGISTRIES: getattr(result, name).initialize_table()
  return result

def registries_state(registries):
  "everything the six registries hold, for a comparison"
  def fields(p):
    result = []
    for name in ("i_seqs", "distance_ideal", "angle_ideal", "volume_ideal",
                 "both_signs", "weight", "weights", "periodicity",
                 "alt_angle_ideals", "slack", "limit", "top_out",
                 "origin_id"):
      value = getattr(p, name, None)
      if name in ("i_seqs", "weights") and value is not None:
        value = list(value)
      result.append(value)
    return result
  result = []
  for name in REGISTRIES:
    r = getattr(registries, name)
    result.append((name, [fields(p) for p in r.proxies], proxy_table(r.table)
      if name == "bond_simple" else sorted(proxy_table(r.table)),
      list(r.source_labels), list(r.source_n_expected_atoms)))
  return result

def exercise_proxy_template():
  "proxy_template: the proxies of one group of atoms made for another"
  gr = geometry_restraints
  # as process() got them for the atoms 10, 12, 11, 13; not sorted
  group = [10, 12, 11, 13]
  proxies = group_args(
    bond_simple=[
      gr.bond_simple_proxy(i_seqs=(12,10), distance_ideal=1.5, weight=4,
        slack=0.1, limit=2, top_out=True, origin_id=1),
      gr.bond_simple_proxy(i_seqs=(11,12), distance_ideal=1.3, weight=9)],
    angle=[gr.angle_proxy(
      i_seqs=(11,12,10), angle_ideal=110, weight=2, slack=1, origin_id=2)],
    dihedral=[gr.dihedral_proxy(
      i_seqs=(13,11,12,10), angle_ideal=60, weight=3, periodicity=3,
      alt_angle_ideals=[70., -80.], limit=5, top_out=True, slack=4,
      origin_id=1)],
    const_dihedral=[gr.dihedral_proxy(
      i_seqs=(10,12,11,13), angle_ideal=170, weight=0, periodicity=0)],
    chirality=[gr.chirality_proxy(
      i_seqs=(12,13,11,10), volume_ideal=2.5, both_signs=False, weight=5,
      origin_id=1)],
    planarity=[gr.planarity_proxy(
      i_seqs=flex.size_t([13,10,12,11]), weights=flex.double([1,2,3,4]),
      origin_id=1)])
  def for_atoms(proxy, atoms):
    i_seqs = [atoms[group.index(i)] for i in proxy.i_seqs]
    if isinstance(proxy, gr.bond_simple_proxy):
      return gr.bond_simple_proxy(i_seqs=i_seqs,
        distance_ideal=proxy.distance_ideal, weight=proxy.weight,
        slack=proxy.slack, limit=proxy.limit, top_out=proxy.top_out,
        origin_id=proxy.origin_id)
    if isinstance(proxy, gr.planarity_proxy):
      i_seqs = flex.size_t(i_seqs)
    return type(proxy)(i_seqs=i_seqs, proxy=proxy)
  def process_one_by_one(registries, atoms, labels, n_expected_atoms):
    for name in REGISTRIES:
      source = source_info(labels, n_expected_atoms)
      if name == "bond_simple":
        source = source_info("bond " + labels, 2 * n_expected_atoms)
      for proxy in getattr(proxies, name):
        res = getattr(registries, name).process(
          source, for_atoms(proxy, atoms))
        assert res.is_new
  template = gr.proxy_template(
    i_seqs=flex.size_t(group),
    bond_simple=gr.shared_bond_simple_proxy(proxies.bond_simple),
    angle=gr.shared_angle_proxy(proxies.angle),
    dihedral=gr.shared_dihedral_proxy(proxies.dihedral),
    const_dihedral=gr.shared_dihedral_proxy(proxies.const_dihedral),
    chirality=gr.shared_chirality_proxy(proxies.chirality),
    planarity=gr.shared_planarity_proxy(proxies.planarity))
  def add(registries, atoms, labels, n_expected_atoms):
    return template.add_to(
      bond_simple=registries.bond_simple,
      angle=registries.angle,
      dihedral=registries.dihedral,
      const_dihedral=registries.const_dihedral,
      chirality=registries.chirality,
      planarity=registries.planarity,
      i_seqs=flex.size_t(atoms),
      bond_source_labels="bond " + labels,
      bond_source_n_expected_atoms=2 * n_expected_atoms,
      source_labels=labels,
      source_n_expected_atoms=n_expected_atoms)
  # the own atoms, then atoms in another order of their i_seqs: the
  # sorting of each proxy differs, and with it signs of ideal values
  expected = six_registries()
  made = six_registries()
  for atoms, labels, n in ((group, "a", 4), ([3,2,7,5], "b", 5),
                           ([1,4,0,6], "c", 6)):
    process_one_by_one(expected, atoms, labels, n)
    assert add(made, atoms, labels, n)
    assert registries_state(made) == registries_state(expected)
  assert [p.i_seqs for p in made.dihedral.proxies] == [
    (10,11,12,13), (3,2,7,5), (1,0,4,6)]
  assert [p.angle_ideal for p in made.dihedral.proxies] == [-60, 60, -60]
  assert [p.volume_ideal for p in made.chirality.proxies] == [-2.5, 2.5, 2.5]
  assert list(made.planarity.source_labels) == ["a", "b", "c"]
  assert list(made.planarity.source_n_expected_atoms) == [4, 5, 6]
  assert list(made.bond_simple.source_labels) == [
    "bond a", "bond a", "bond b", "bond b", "bond c", "bond c"]
  assert list(made.bond_simple.source_n_expected_atoms) == [
    8, 8, 10, 10, 12, 12]
  # each proxy has its own weights
  made.planarity.proxies[0].weights[0] = 99
  assert [p.weights[0] for p in made.planarity.proxies] == [99, 3, 4]
  assert list(proxies.planarity[0].weights) == [1, 2, 3, 4]
  # if one proxy is present in a registry nothing is added
  for name in REGISTRIES:
    registries = six_registries()
    getattr(registries, name).process(
      source_info("x", 4), for_atoms(getattr(proxies, name)[-1], [3,2,7,5]))
    before = registries_state(registries)
    assert not add(registries, [3,2,7,5], "b", 5)
    assert registries_state(registries) == before
    assert add(registries, [1,4,0,6], "c", 6)
  # a group of another size, an atom twice
  for atoms in ([3,2,7], [3,2,7,3]):
    try: add(six_registries(), atoms, "b", 5)
    except RuntimeError: pass
    else: raise Exception_expected
  # a proxy with an atom that is not in the group
  try: gr.proxy_template(
    i_seqs=flex.size_t([10,12,11]),
    bond_simple=gr.shared_bond_simple_proxy(proxies.bond_simple),
    angle=gr.shared_angle_proxy(),
    dihedral=gr.shared_dihedral_proxy(proxies.dihedral),
    const_dihedral=gr.shared_dihedral_proxy(),
    chirality=gr.shared_chirality_proxy(),
    planarity=gr.shared_planarity_proxy())
  except RuntimeError: pass
  else: raise Exception_expected
  # an atom twice in the group
  try: gr.proxy_template(
    i_seqs=flex.size_t([10,12,11,10]),
    bond_simple=gr.shared_bond_simple_proxy(),
    angle=gr.shared_angle_proxy(),
    dihedral=gr.shared_dihedral_proxy(),
    const_dihedral=gr.shared_dihedral_proxy(),
    chirality=gr.shared_chirality_proxy(),
    planarity=gr.shared_planarity_proxy())
  except RuntimeError: pass
  else: raise Exception_expected
  # two proxies for the same atoms
  try: gr.proxy_template(
    i_seqs=flex.size_t(group),
    bond_simple=gr.shared_bond_simple_proxy(),
    angle=gr.shared_angle_proxy([proxies.angle[0], gr.angle_proxy(
      i_seqs=(10,12,11), angle_ideal=100, weight=1)]),
    dihedral=gr.shared_dihedral_proxy(),
    const_dihedral=gr.shared_dihedral_proxy(),
    chirality=gr.shared_chirality_proxy(),
    planarity=gr.shared_planarity_proxy())
  except RuntimeError: pass
  else: raise Exception_expected
  # the same dihedral in both dihedral registries is no such pair
  gr.proxy_template(
    i_seqs=flex.size_t(group),
    bond_simple=gr.shared_bond_simple_proxy(),
    angle=gr.shared_angle_proxy(),
    dihedral=gr.shared_dihedral_proxy(proxies.dihedral),
    const_dihedral=gr.shared_dihedral_proxy(proxies.dihedral),
    chirality=gr.shared_chirality_proxy(),
    planarity=gr.shared_planarity_proxy())

def exercise_proxy_template_at_sites():
  "proxy_template.add_to_at_sites(): only if the sites change no proxy"
  gr = geometry_restraints
  # atoms 0-3 in a plane, 0 and 3 on the same side: the dihedral is 0
  sites_cart = flex.vec3_double([
    (1,1,0), (0,1,0), (0,0,0), (1,0,0),
    # the same with atom 7 on the other side: 180
    (1,1,0), (0,1,0), (0,0,0), (-1,0,0)])
  bond = gr.bond_simple_proxy(i_seqs=(2,1), distance_ideal=1.5, weight=4)
  dihedrals = [
    gr.dihedral_proxy(i_seqs=(1,2,3,0), angle_ideal=10, weight=1),
    gr.dihedral_proxy(i_seqs=(3,2,1,0), angle_ideal=170, weight=3,
      periodicity=1)]
  template = gr.proxy_template(
    i_seqs=flex.size_t([0,1,2,3]),
    bond_simple=gr.shared_bond_simple_proxy([bond]),
    angle=gr.shared_angle_proxy(),
    dihedral=gr.shared_dihedral_proxy(dihedrals),
    const_dihedral=gr.shared_dihedral_proxy(),
    chirality=gr.shared_chirality_proxy(),
    planarity=gr.shared_planarity_proxy())
  def add(registries, atoms, bond_distance_max, i_dihedral,
          dihedral_abs_delta_max):
    return template.add_to_at_sites(
      bond_simple=registries.bond_simple,
      angle=registries.angle,
      dihedral=registries.dihedral,
      const_dihedral=registries.const_dihedral,
      chirality=registries.chirality,
      planarity=registries.planarity,
      i_seqs=flex.size_t(atoms),
      source_labels="a + b",
      source_n_expected_atoms=9,
      sites_cart=sites_cart,
      bond_distance_max=bond_distance_max,
      i_dihedral=i_dihedral,
      dihedral_abs_delta_max=dihedral_abs_delta_max)
  def expected(atoms):
    result = six_registries()
    source = source_info("a + b", 9)
    result.bond_simple.process(source, gr.bond_simple_proxy(
      i_seqs=(atoms[2], atoms[1]), distance_ideal=1.5, weight=4))
    for p in dihedrals:
      result.dihedral.process(source, gr.dihedral_proxy(
        i_seqs=[atoms[i] for i in p.i_seqs], proxy=p))
    return registries_state(result)
  empty = registries_state(six_registries())
  # the bond 1-2 has the length 1
  for bond_distance_max, added in ((1, True), (0.99, False)):
    registries = six_registries()
    assert add(registries, [0,1,2,3], bond_distance_max, None, 0) == added
    assert registries_state(registries) == (
      expected([0,1,2,3]) if added else empty)
  # the second dihedral: ideal 170, in the model 0 (atoms 0-3) or 180
  # (atoms 4-7), so delta is 170 or -10; the first one is not looked at
  for atoms, max_delta, added in (([0,1,2,3], 170, True),
                                  ([0,1,2,3], 169.9, False),
                                  ([4,5,6,7], 10, True),
                                  ([4,5,6,7], 9.9, False)):
    registries = six_registries()
    assert add(registries, atoms, 2, 1, max_delta) == added
    assert registries_state(registries) == (
      expected(atoms) if added else empty)
  # the first dihedral: ideal 10, 0 in the model
  registries = six_registries()
  assert not add(registries, [0,1,2,3], 2, 0, 9.9)
  assert add(registries, [0,1,2,3], 2, 0, 10)
  # one source for bonds and the others
  assert list(registries.bond_simple.source_labels) == ["a + b"]
  assert list(registries.bond_simple.source_n_expected_atoms) == [9]
  # a proxy that is present: nothing added, as with add_to()
  assert not add(registries, [0,1,2,3], 2, None, 0)
  try: add(six_registries(), [0,1,2,3], 2, 2, 180)
  except RuntimeError: pass
  else: raise Exception_expected

def run(args):
  assert len(args) == 0
  exercise_ncs_copy_lookup()
  exercise_process()
  exercise_many_proxies()
  exercise_initialize_and_discard_table()
  exercise_table_copy_no_table_and_silent_conflicts()
  exercise_add_if_not_duplicated()
  exercise_bond_registry()
  exercise_atoms_in_table()
  exercise_conflict_rules()
  exercise_parallelity_registry()
  exercise_pickle()
  exercise_proxy_template()
  exercise_proxy_template_at_sites()
  exercise_expand_with_ncs_bond()
  exercise_expand_with_ncs_angle()
  exercise_expand_with_ncs_dihedral_chirality()
  exercise_expand_with_ncs_planarity()
  exercise_expand_with_ncs_unsorted_proxy()
  #
  r = geometry_restraints.angle_proxy_registry(
    strict_conflict_handling=True)
  r.initialize_table()
  r.process(
    source_info=source_info_server(),
    proxy=geometry_restraints.angle_proxy(
      i_seqs=(4,2,7), angle_ideal=0, weight=1))
  r.process(
    source_info=source_info_server(),
    proxy=geometry_restraints.angle_proxy(
      i_seqs=(5,2,3), angle_ideal=0, weight=1))
  assert r.lookup_i_proxy((4,2,7)) == 0
  assert r.lookup_i_proxy((7,2,4)) == 0
  assert r.lookup_i_proxy((2,7,4)) is None
  assert r.lookup_i_proxy((3,2,5)) == 1
  assert r.lookup_i_proxy((5,2,3)) == 1
  assert r.lookup_i_proxy((5,3,2)) is None
  #
  r = geometry_restraints.dihedral_proxy_registry(
    strict_conflict_handling=True)
  r.initialize_table()
  r.process(
    source_info=source_info_server(),
    proxy=geometry_restraints.dihedral_proxy(
      i_seqs=(4,7,2,3), angle_ideal=0, weight=1))
  r.process(
    source_info=source_info_server(),
    proxy=geometry_restraints.dihedral_proxy(
      i_seqs=(8,2,3,5), angle_ideal=0, weight=1))
  r.process(
    source_info=source_info_server(),
    proxy=geometry_restraints.dihedral_proxy(
      i_seqs=(6,3,1,9), angle_ideal=0, weight=1))
  assert r.lookup_i_proxy((3,2,7,4)) == (0, 1)
  assert r.lookup_i_proxy((4,2,7,3)) == (0, -1)
  assert r.lookup_i_proxy((4,7,2,3)) == (0, 1)
  assert r.lookup_i_proxy((3,7,2,4)) == (0, -1)
  assert r.lookup_i_proxy((5,2,3,8)) == (1, 1)
  assert r.lookup_i_proxy((6,3,1,9)) == (2, -1)
  # no proxy for these atoms: (None, sign)
  assert r.lookup_i_proxy((3,2,7,5)) == (None, 1)
  assert r.lookup_i_proxy((5,2,7,3)) == (None, -1)
  assert r.lookup_i_proxy((1,2,7,5)) == (None, 1)
  #
  print("OK")

if (__name__ == "__main__"):
  run(sys.argv[1:])
