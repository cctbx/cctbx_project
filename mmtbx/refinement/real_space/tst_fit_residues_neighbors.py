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
residue give the same atoms much faster: from the atoms themselves if no
periodic or symmetry image can be within the distance (P1, the atoms in
question far enough from the faces of the cell: model in a box cut out of a
cryo-EM map), from their images as well otherwise.
"""

def neighbors_reference(special_position_settings, sites_cart, i_selection,
                        radius):
  # The pair generator over all atoms. Atoms are taken where they are: by
  # default it moves those near a symmetry element onto it first.
  site_symmetry_table = special_position_settings.site_symmetry_table(
    sites_cart = sites_cart,
    unconditional_general_position_flags = flex.bool(sites_cart.size(), True))
  return special_position_settings.pair_generator(
    sites_cart          = sites_cart,
    site_symmetry_table = site_symmetry_table,
    distance_cutoff     = radius).neighbors_of(
      primary_selection = flex.bool(sites_cart.size(), i_selection)
        ).iselection()

def get_sites(buffer_layer):
  ph = ssb.secondary_structure_from_sequence(
    ssb.alpha_helix_str, "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY")
  box = uctbx.non_crystallographic_unit_cell_with_the_sites_in_its_center(
    sites_cart = ph.atoms().extract_xyz(), buffer_layer = buffer_layer)
  ph.atoms().set_xyz(box.sites_cart)
  ph.atoms().reset_i_seq()
  return ph, box.crystal_symmetry()

def check(ph, crystal_symmetry, expect_fast):
  sps = crystal.special_position_settings(crystal_symmetry = crystal_symmetry)
  sites_cart = ph.atoms().extract_xyz()
  n_fast, n_all = 0, 0
  for radius in [1.5, 5, 10]:
    for rg in ph.residue_groups():
      i_selection = rg.atoms().extract_i_seq()
      general = neighbors_reference(
        special_position_settings = sps, sites_cart = sites_cart,
        i_selection = i_selection, radius = radius)
      fast = fit_residues.neighbors_no_images(
        special_position_settings = sps, sites_cart = sites_cart,
        i_selection = i_selection, radius = radius)
      with_images = fit_residues.neighbors_with_images(
        special_position_settings = sps, sites_cart = sites_cart,
        i_selection = i_selection, radius = radius)
      assert list(with_images) == list(general)
      result = fit_residues.neighbors(
        special_position_settings = sps, sites_cart = sites_cart,
        i_selection = i_selection, radius = radius)
      assert list(result) == list(general)
      assert result.size() > i_selection.size()
      n_all += 1
      if(fast is not None):
        assert list(fast) == list(general)
        n_fast += 1
  print("fast way used: %d of %d"%(n_fast, n_all))
  if(expect_fast == "all"):    assert n_fast == n_all
  elif(expect_fast == "none"): assert n_fast == 0
  else:                        assert 0 < n_fast < n_all
  return n_fast

def exercise():
  # box much larger than the model: no images within reach
  ph, cs = get_sites(buffer_layer = 12)
  check(ph, cs, expect_fast = "all")
  # box that is just the model: images are within reach of atoms near faces,
  # they are found (images are used there)
  ph, cs = get_sites(buffer_layer = 3)
  check(ph, cs, expect_fast = "some")
  ph, cs = get_sites(buffer_layer = 0.5)
  check(ph, cs, expect_fast = "some")
  # symmetry: always with images
  ph, cs = get_sites(buffer_layer = 12)
  cs = crystal.symmetry(unit_cell = cs.unit_cell(), space_group_symbol = "P 2 2 2")
  check(ph, cs, expect_fast = "none")
  # atoms outside of the unit cell: with images
  ph, cs = get_sites(buffer_layer = 12)
  ph.atoms().set_xyz(ph.atoms().extract_xyz() + (200,0,0))
  check(ph, cs, expect_fast = "none")

def exercise_symmetry():
  # images found the same as by the pair generator: tight cells so that
  # every residue has symmetry mates in reach, model in and out of the cell
  for symbol in ["P 21 21 21", "C 2 2 21", "P 43 21 2", "R 3 :H", "I 2 3"]:
    ph, cs = get_sites(buffer_layer = 2)
    a = max(cs.unit_cell().parameters()[:3])
    cs = sgtbx.space_group_info(symbol = symbol).any_compatible_crystal_symmetry(
      volume = (a/2)**3)
    sps = crystal.special_position_settings(crystal_symmetry = cs)
    for shift in [(0,0,0), (-70,35,120)]:
      sites_cart = ph.atoms().extract_xyz() + shift
      n_with_mates = 0
      for radius in [1.5, 6]:
        for rg in ph.residue_groups():
          i_selection = rg.atoms().extract_i_seq()
          reference = neighbors_reference(
            special_position_settings = sps, sites_cart = sites_cart,
            i_selection = i_selection, radius = radius)
          result = fit_residues.neighbors(
            special_position_settings = sps, sites_cart = sites_cart,
            i_selection = i_selection, radius = radius)
          assert list(result) == list(reference)
          no_mates = flex.bool(sites_cart.size(), i_selection)
          for i in i_selection:
            no_mates = no_mates | (
              (sites_cart - sites_cart[i]).dot() <= radius**2)
          if(result.size() > no_mates.count(True)): n_with_mates += 1
      print(symbol, shift, "residues with mates in reach:", n_with_mates)
      assert n_with_mates > 10, n_with_mates

def exercise_time():
  """
  Many atoms: the fast way is much faster.
  """
  ph, cs = get_sites(buffer_layer = 12)
  sps = crystal.special_position_settings(crystal_symmetry = cs)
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
      r1 = neighbors_reference(special_position_settings = sps,
        sites_cart = sites, i_selection = i_selection, radius = 7)
    t1 = time.time() - t0
    t0 = time.time()
    for it in range(3):
      r2 = fit_residues.neighbors(special_position_settings = sps,
        sites_cart = sites, i_selection = i_selection, radius = 7)
    t2 = time.time() - t0
    assert list(r1) == list(r2) and r1.size() > 100
    print("%s: pair generator %6.4f plain distances %6.4f s"%(symbol, t1, t2))
    assert t2 < t1/3, [t1, t2]

if(__name__ == "__main__"):
  t0 = time.time()
  exercise()
  exercise_symmetry()
  exercise_time()
  print("Time: %6.4f"%(time.time()-t0))
  print("OK")
