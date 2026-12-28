"""reduce2: the H on the carbon of a Schiff base, with alternate conformations.
The models and helpers are those of tst_reduce2_schiff_base_h.py.
"""
from mmtbx.regression.tst_reduce2_schiff_base_h import (
  ret_str, plp_str, lys_plp_link_objects, o1_line, place, find, bonded_h, names,
  bond_exists, check_planar_h, not_placed_names, with_h_on_c15,
  geostd_is_there)

def in_conformers(text, split, letters='AB', shift=0.28):
  """text with the atoms of split (atom names, or a residue name for all its
  atoms) in the conformers of letters: A at occupancy 0.60, B at 0.40 and
  moved by shift in x. The groups of a residue in the order of letters."""
  rows = [l for l in text.splitlines() if l.startswith(('ATOM', 'HETATM'))]
  resnames = []
  for l in rows:
    if l[17:20] not in resnames: resnames.append(l[17:20])
  out = []
  for resname in resnames:
    for alt in ' ' + letters:
      for l in rows:
        if l[17:20] != resname: continue
        if (l[12:16].strip() in split or resname in split) != (alt != ' '):
          continue
        if alt != ' ':
          x = float(l[30:38]) + (shift if alt == 'B' else 0)
          l = (l[:16] + alt + l[17:30] + '%8.3f' % x + l[38:54] +
            {'A': '  0.60', 'B': '  0.40'}[alt] + l[60:])
        out.append(l[:6] + '%5d' % (len(out) + 1) + l[11:])
  return '\n'.join([text.splitlines()[0]] + out + ['END']) + '\n'

def lys_plp_link_is_there():
  """GeoStd has the link LYS-PLP, with its angle NZ - C4A - H4A"""
  from mmtbx.monomer_library import server
  return "LYS-PLP" in server.server().link_link_id_dict

def test_n_in_two_conformers():
  """The carbon in no conformer, its NZ in A and B (or in A alone, or only A
  near enough for the bond): the H would have to follow the letter of the N.
  It is not placed and is reported. An H15 of the input is removed. PLP only
  without the link LYS-PLP, see test_plp_link_n_in_two_conformers()."""
  for text, resname, c, h in ((ret_str, 'RET', 'C15', 'H15'),
      (plp_str, 'PLP', 'C4A', 'H4A')):
    if resname == 'PLP' and lys_plp_link_is_there(): continue
    cases = [(text, ('NZ',), 'AB', 0.28, {}), (text, ('LYS',), 'BA', 0.28, {}),
      (text, ('NZ',), 'A', 0.28, {}), (text, ('NZ',), 'AB', 3., {})]
    if resname == 'RET':
      cases.append((with_h_on_c15('H15', 'H'), ('NZ',), 'AB', 0.28,
        dict(keep_existing_H=True)))
    for source, split, letters, shift, kw in cases:
      o = place(in_conformers(source, split, letters, shift), **kw)
      m = o.get_model()
      carbon = find(m, resname, c)
      label = (resname, split, letters, shift, kw)
      assert bond_exists(m, carbon, find(m, 'LYS', 'NZ', 'A')), label
      if 'B' in letters:
        assert bond_exists(m, carbon, find(m, 'LYS', 'NZ', 'B')) == (
          shift < 1), label
      assert bonded_h(m, carbon) == [], label
      assert not [a for a in m.get_hierarchy().atoms()
        if a.name.strip() == h], label
      assert [(r.h_name, r.cause) for r in o.not_placed if r.parent == c] == [
        (h, 'missing_neighbour')], label
  print("test_n_in_two_conformers OK")

def test_plp_link_n_in_two_conformers():
  """The same for PLP with the link LYS-PLP, given as a restraints file and, if
  it is there, GeoStd's: an H4A for each conformer of NZ near enough for the
  bond, in the plane of that conformer, and one H on that NZ. NZ in A alone or
  too far in B: no H for the rest, reported."""
  links = [lys_plp_link_objects()]
  if lys_plp_link_is_there(): links.append(None)
  for link in links:
    for split, letters, shift, expected in (
        (('NZ',), 'AB', 0.28, [('A', 0.6), ('B', 0.4)]),
        (('LYS',), 'BA', 0.28, [('A', 0.6), ('B', 0.4)]),
        (('NZ',), 'A', 0.28, []),
        (('NZ',), 'AB', 3., [('A', 0.6)])):
      o = place(in_conformers(plp_str, split, letters, shift),
        restraint_objects=link)
      m = o.get_model()
      label = (link is None, split, letters, shift)
      placed = sorted((a.parent().altloc, a.occ)
        for a in bonded_h(m, find(m, 'PLP', 'C4A')))
      assert placed == expected, (label, placed)
      for altloc, occ in placed:
        check_planar_h(m, 'PLP', 'H4A', 'C4A', 'C4', altloc)
        assert names(bonded_h(m, find(m, 'LYS', 'NZ', altloc))) == ['HZ1'], (
          label, altloc)
      assert ('H4A' in not_placed_names(o, 'PLP')) == (len(expected) < 2), (
        label)
  print("test_plp_link_n_in_two_conformers OK")

def test_plp_link_carbon_in_two_conformers():
  """C4A of PLP in A and B, alone or with NZ, and the other atoms of the link in
  no conformer: the link finds them, so that C4A has its angles and plane, and
  an H4A of the same conformer, in both."""
  for split in (('C4A',), ('C4A', 'NZ')):
    o = place(in_conformers(plp_str, split),
      restraint_objects=lys_plp_link_objects())
    m = o.get_model()
    atoms = m.get_hierarchy().atoms()
    for altloc, occ in (('A', 0.6), ('B', 0.4)):
      c4a = find(m, 'PLP', 'C4A', altloc)
      assert [(a.name.strip(), a.parent().altloc, a.occ)
        for a in bonded_h(m, c4a)] == [('H4A', altloc, occ)], (split, altloc)
      nz = find(m, 'LYS', 'NZ', altloc if 'NZ' in split else '')
      grm = m.get_restraints_manager().geometry
      angles, planes = [sorted([atoms[i].name.strip() for i in p.i_seqs]
        for p in proxies if nz.i_seq in p.i_seqs and c4a.i_seq in p.i_seqs)
        for proxies in (grm.angle_proxies, grm.planarity_proxies)]
      assert angles == [['CE', 'NZ', 'C4A'], ['NZ', 'C4A', 'C4'],
        ['NZ', 'C4A', 'H4A']], (split, altloc, angles)
      assert [sorted(names) for names in planes] == [
        ['C4', 'C4A', 'CE', 'NZ']], (split, altloc, planes)
    assert 'H4A' not in not_placed_names(o, 'PLP'), split
  print("test_plp_link_carbon_in_two_conformers OK")

def test_neighbour_in_two_conformers():
  """The carbon and NZ in no conformer, the other neighbour of the carbon in
  A and B: an H for each, in the plane of its conformer."""
  for text, resname, c, h, neighbour in (
      (ret_str, 'RET', 'C15', 'H15', 'C14'),
      (plp_str, 'PLP', 'C4A', 'H4A', 'C4')):
    o = place(in_conformers(text, (neighbour,)))
    m = o.get_model()
    on_c = bonded_h(m, find(m, resname, c))
    assert [(a.name.strip(), a.parent().altloc, a.occ) for a in on_c] == [
      (h, 'A', 0.6), (h, 'B', 0.4)], resname
    for altloc in 'AB':
      check_planar_h(m, resname, h, c, neighbour, altloc)
    assert h not in not_placed_names(o, resname)
  print("test_neighbour_in_two_conformers OK")

def test_oxygen_in_other_conformer():
  """C15 is linked to NZ in A and has its dictionary oxygen in B."""
  source = ret_str.replace('END', o1_line + '\nEND')
  rows = in_conformers(source, ('NZ', 'C14', 'O1'), shift=0.09).splitlines()
  text = '\n'.join(l for l in rows if (l[12:16].strip(), l[16:17])
    not in (('O1', 'A'), ('NZ', 'B'))) + '\n'
  o = place(text)
  m = o.get_model()
  c = find(m, 'RET', 'C15')
  assert bond_exists(m, c, find(m, 'LYS', 'NZ', 'A'))
  assert bond_exists(m, c, find(m, 'RET', 'O1', 'B'))
  sites = sorted((a.name.strip(), a.parent().altloc, a.occ)
    for a in bonded_h(m, c))
  assert sites == [('H15', 'A', 0.6), ('H15', 'B', 0.4)], sites
  check_planar_h(m, 'RET', 'H15', 'C15', 'C14', 'A')
  check_planar_h(m, 'RET', 'H15', 'C15', 'C14', 'B', partner=('RET', 'O1'))
  assert 'H15' not in not_placed_names(o, 'RET')
  print("test_oxygen_in_other_conformer OK")

if __name__ == "__main__":
  if not geostd_is_there():
    print("chem_data missing, skipping test")
  else:
    test_n_in_two_conformers()
    test_plp_link_n_in_two_conformers()
    test_plp_link_carbon_in_two_conformers()
    test_neighbour_in_two_conformers()
    test_oxygen_in_other_conformer()
  print("OK")
