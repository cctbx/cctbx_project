from __future__ import absolute_import, division, print_function
import time
from mmtbx.refinement.real_space import fit_residues
from mmtbx.secondary_structure.build import ss_idealization as ssb
from cctbx import crystal, sgtbx, uctbx
from scitbx.array_family import flex

"""
fit_residues.neighbors: atoms within a distance of the atoms of a residue.
It is called twice for every residue that is fitted. Done with the pair
generator over all atoms (unit cell and symmetry accounted for) it took 22 %
of side-chain fitting of a 113,000-atom model and more than a third of it in
a crystal structure of 8,500 atoms. Plain distances from the atoms of the
residue and their symmetry and periodic images give the same atoms much
faster, unless parts of the model are many unit cells apart: the pair
generator is used then.
"""

def get_sites(buffer_layer):
  ph = ssb.secondary_structure_from_sequence(
    ssb.alpha_helix_str, "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY")
  box = uctbx.non_crystallographic_unit_cell_with_the_sites_in_its_center(
    sites_cart = ph.atoms().extract_xyz(), buffer_layer = buffer_layer)
  ph.atoms().set_xyz(box.sites_cart)
  ph.atoms().reset_i_seq()
  return ph, box.crystal_symmetry()

def check(ph, crystal_symmetry, sites_cart, max_images = 1000,
          expect_with_images = True):
  """
  The same atoms from images and from the pair generator, for every residue.
  Returns the number of residues with atoms in reach that plain distances
  between the atoms of the model do not give.
  """
  sps = crystal.special_position_settings(crystal_symmetry = crystal_symmetry)
  result = 0
  for radius in [1.5, 5, 10]:
    for rg in ph.residue_groups():
      i_selection = rg.atoms().extract_i_seq()
      general = fit_residues.neighbors_general(
        special_position_settings = sps, sites_cart = sites_cart,
        i_selection = i_selection, radius = radius)
      with_images = fit_residues.neighbors_with_images(
        special_position_settings = sps, sites_cart = sites_cart,
        i_selection = i_selection, radius = radius, max_images = max_images)
      both = fit_residues.neighbors(
        special_position_settings = sps, sites_cart = sites_cart,
        i_selection = i_selection, radius = radius)
      assert list(both) == list(general)
      assert both.size() > i_selection.size()
      if(expect_with_images): assert list(with_images) == list(general)
      else:                   assert with_images is None
      no_images = flex.bool(sites_cart.size(), i_selection)
      for i in i_selection:
        no_images = no_images | (
          (sites_cart - sites_cart[i]).dot() <= radius**2)
      if(general.size() > no_images.count(True)): result += 1
  return result

def exercise():
  # box much larger than the model: no images within reach
  ph, cs = get_sites(buffer_layer = 12)
  assert check(ph, cs, ph.atoms().extract_xyz()) == 0
  # box that is just the model
  for buffer_layer in [3, 0.5]:
    ph, cs = get_sites(buffer_layer = buffer_layer)
    check(ph, cs, ph.atoms().extract_xyz())
  # symmetry, tight cells so that every residue has symmetry mates in reach,
  # model in and out of the unit cell (all images gone through, however many)
  for symbol in ["P 21 21 21", "C 2 2 21", "P 43 21 2", "R 3 :H", "I 2 3"]:
    ph, cs = get_sites(buffer_layer = 2)
    a = max(cs.unit_cell().parameters()[:3])
    sgi = sgtbx.space_group_info(symbol = symbol)
    cs = sgi.any_compatible_crystal_symmetry(volume = (a/2)**3)
    for shift in [(0,0,0), (-70,35,120)]:
      n = check(ph, cs, ph.atoms().extract_xyz() + shift, max_images = 1.e9)
      assert n > 50, n
  # empty selection
  sps = crystal.special_position_settings(crystal_symmetry = cs)
  for function in [fit_residues.neighbors_general,
                   fit_residues.neighbors_with_images]:
    assert function(special_position_settings = sps,
      sites_cart = ph.atoms().extract_xyz(), i_selection = flex.size_t(),
      radius = 5).size() == 0

def exercise_near_axis():
  # Known answer. P 2, atom A 0.2 A from the two-fold axis (along b), selected
  # atom B 3.1 A from the axis on the other side: 3.3 A from A, 2.9 A from
  # the symmetry mate of A. A is taken where it is (on the axis it would be
  # 3.1 A from B), so within 3 A of B there are B and A.
  cs = crystal.symmetry((30,30,30,90,100,90), "P 1 2 1")
  sps = crystal.special_position_settings(crystal_symmetry = cs)
  sites_cart = flex.vec3_double([(0.2,5,0), (-3.1,5,0), (-3.1,5,8)])
  for function in [fit_residues.neighbors_general,
                   fit_residues.neighbors_with_images, fit_residues.neighbors]:
    for radius, expected in [(3, [0,1]), (2.8, [1]), (3.4, [0,1])]:
      assert list(function(special_position_settings = sps,
        sites_cart = sites_cart, i_selection = flex.size_t([1]),
        radius = radius)) == expected

def exercise_parts_far_apart():
  # Two halves of the model many unit cells apart: too many images to go
  # through, the pair generator is used.
  ph, cs = get_sites(buffer_layer = 2)
  cs = crystal.symmetry(
    unit_cell = cs.unit_cell(), space_group_symbol = "P 2 2 2")
  sites_cart = ph.atoms().extract_xyz()
  shift = cs.unit_cell().orthogonalize((8,9,10))
  half = flex.size_t(range(sites_cart.size()//2))
  sites_cart.set_selected(half, sites_cart.select(half) + shift)
  check(ph, cs, sites_cart, expect_with_images = False)

def exercise_time():
  """
  Many atoms: images are much faster than the pair generator.
  """
  # 30000 atoms on a grid in a large box
  sites = flex.vec3_double()
  for i in range(30):
    for j in range(30):
      for k in range(34): sites.append((20+i*2., 20+j*2., 20+k*2.))
  i_selection = flex.size_t(range(15000, 15010))
  for symbol in ["P1", "P 21 21 21"]:
    cs = crystal.symmetry((100,100,110,90,90,90), symbol)
    sps = crystal.special_position_settings(crystal_symmetry = cs)
    t0 = time.time()
    for it in range(3):
      r1 = fit_residues.neighbors_general(special_position_settings = sps,
        sites_cart = sites, i_selection = i_selection, radius = 7)
    t1 = time.time() - t0
    t0 = time.time()
    for it in range(3):
      r2 = fit_residues.neighbors(special_position_settings = sps,
        sites_cart = sites, i_selection = i_selection, radius = 7)
    t2 = time.time() - t0
    assert list(r1) == list(r2) and r1.size() > 100
    print("%s: pair generator %6.4f images %6.4f s"%(symbol, t1, t2))
    assert t2 < t1/3, [t1, t2]

if(__name__ == "__main__"):
  t0 = time.time()
  exercise()
  exercise_near_axis()
  exercise_parts_far_apart()
  exercise_time()
  print("Time: %6.4f"%(time.time()-t0))
  print("OK")
