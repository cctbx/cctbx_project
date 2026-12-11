from __future__ import absolute_import, division, print_function
from cctbx import geometry_restraints
from cctbx.array_family import flex
from libtbx import group_args
from libtbx.test_utils import Exception_expected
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
  "dicts and their keys as lists; a flex.size_t key as (type name, values)"
  def key(k):
    if isinstance(k, (int, tuple)): return k
    return (type(k).__name__, list(k))
  if isinstance(table, list):
    return [[(key(k), v) for k, v in d.items()] for d in table]
  return [(k, [(key(k2), v) for k2, v in d.items()])
    for k, d in table.items()]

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
  # the entries of the copies have a flex.size_t as key, not a tuple
  assert proxy_table(r.table) == [
    (0, [((1, 2, 3), 0)]), (4, [(("size_t", [5, 6, 7]), 1)]),
    (10, [(("size_t", [11, 12, 13]), 1)])]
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

def run(args):
  assert len(args) == 0
  exercise_ncs_copy_lookup()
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
  #
  print("OK")

if (__name__ == "__main__"):
  run(sys.argv[1:])
