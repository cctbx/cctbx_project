from __future__ import division
from math import pi, sin, cos, atan2, sqrt, radians, degrees

from mmtbx.conformation_dependent_library.cdl_utils import round_to_ten
from mmtbx.validation import mean_devs_PRO_phi_psi
from mmtbx.validation import mean_devs_VAL_THR_ILE_phi_psi
from mmtbx.validation import mean_devs_others_phi_psi
from mmtbx.validation import mean_devs_VAL_THR_ILE_pre_PRO_phi_psi
from mmtbx.validation import mean_devs_others_pre_PRO_phi_psi

# (phi, psi) -> (r in Angstrom, t in radians) of the mean C-beta deviation
tables = {
  'PRO'                 : mean_devs_PRO_phi_psi.mean_devs,
  'VAL_THR_ILE'         : mean_devs_VAL_THR_ILE_phi_psi.mean_devs,
  'others'              : mean_devs_others_phi_psi.mean_devs,
  'VAL_THR_ILE_pre_PRO' : mean_devs_VAL_THR_ILE_pre_PRO_phi_psi.mean_devs,
  'others_pre_PRO'      : mean_devs_others_pre_PRO_phi_psi.mean_devs,
  }

class radial_deviation:
  def __init__(self, r, t, input_in_radians=False, input_in_cartesian=False):
    if input_in_cartesian:
      # r, t are x, y
      r, t = sqrt(r*r + t*t), atan2(t, r)
      input_in_radians=True
    self.r = r
    self.t = t
    if not input_in_radians: self.t *= pi/180

  def __repr__(self):
    #return u'%0.2f \u2220 %6.1f' % (self.r, self.t/pi*180)
    return "'%4.1f/_%6.1f'" % (self.r*100, self.t/pi*180)

def get_table_resname(resname, use_parent_for_modified_residues=False):
  """Residue name used to choose the phi/psi table: the name itself for
  standard amino acids and, if use_parent_for_modified_residues, the parent
  amino acid from iotbx.pdb.modified_aa_names for other residues. None if
  the residue isn't corrected, which includes the D-amino acids."""
  from iotbx.pdb import common_residue_names_get_class
  if common_residue_names_get_class(resname) == 'common_amino_acid':
    return resname
  if not use_parent_for_modified_residues: return None
  from iotbx.pdb.aa_utils import get_aa_parent
  return get_aa_parent(resname)

def get_correction_table(table_resname, next_resname):
  """Choose the mean deviation table for a residue.

  PRO has one table whatever follows; other residues use the VAL/THR/ILE or
  the others table, each split by whether the next residue is PRO.

  Parameters
  ----------
  table_resname : str
    Residue name from get_table_resname.
  next_resname : str or None
    Name of the following residue.

  Returns
  -------
  dict
    {(phi, psi): (r in Angstrom, t in radians)} for 10 degree bins.
  """
  if table_resname == 'PRO': return tables['PRO']
  if table_resname in ['VAL', 'THR', 'ILE']: name = 'VAL_THR_ILE'
  else: name = 'others'
  if next_resname == 'PRO': name += '_pre_PRO'
  return tables[name]

def get_correction_vector(resname,
                          next_resname,
                          phi_psi,
                          use_parent_for_modified_residues=False):
  """Look up the mean C-beta deviation for a residue's (phi, psi) bin.

  Parameters
  ----------
  resname : str
    Residue name.
  next_resname : str or None
    Name of the following residue, which selects the pre-PRO tables.
  phi_psi : tuple of float
    (phi, psi) in degrees.
  use_parent_for_modified_residues : bool
    Use the parent amino acid's table for a modified residue.

  Returns
  -------
  tuple of float or None
    Mean deviation (x, y) in Angstrom in the (deviation, dihedral_NABB)
    polar plane, or None if the residue isn't corrected or its bin has no
    entry.
  """
  resname = get_table_resname(resname,
    use_parent_for_modified_residues=use_parent_for_modified_residues)
  if resname is None: return None
  table = get_correction_table(resname, next_resname)
  entry = table.get((round_to_ten(phi_psi[0]), round_to_ten(phi_psi[1])), None)
  if entry is None: return None
  return (entry[0]*cos(entry[1]), entry[0]*sin(entry[1]))

# the fitted strength is pulled toward prior_strength as if prior_weight more
# residues agreed with it
prior_strength = 0.5
prior_weight = 100
# deviations this large (inverted CA, misplaced CB) aren't phi/psi offsets and
# would dominate the fit, so they are left out of the fit and the check
max_fit_deviation = 2.
# phi_psi_correction_region = positive: table bins with phi from 0 to 150, where
# the mean deviations are large and share a direction. A model has few of these
# residues, so its fit gets a lighter prior.
positive_phi_bins = (0, 150)
positive_prior_weight = 10

def in_positive_phi_region(phi):
  """Test whether phi falls in a table bin of the positive phi region.

  Parameters
  ----------
  phi : float
    Phi in degrees.

  Returns
  -------
  bool
    True for the bins from positive_phi_bins[0] to positive_phi_bins[1].
  """
  return positive_phi_bins[0] <= round_to_ten(phi) <= positive_phi_bins[1]

def apply_correction(deviation, dihedral, correction, strength):
  """Subtract a scaled correction from a C-beta deviation vector.

  Parameters
  ----------
  deviation : float
    Deviation in Angstrom.
  dihedral : float
    dihedral_NABB in degrees.
  correction : tuple of float
    Correction (x, y) in Angstrom, from get_correction_vector.
  strength : float
    Scale applied to the correction.

  Returns
  -------
  tuple of float
    (deviation in Angstrom, dihedral in degrees) of v - strength*c, where v
    is the deviation vector and c the correction.
  """
  t = radians(dihedral)
  x = deviation*cos(t) - strength*correction[0]
  y = deviation*sin(t) - strength*correction[1]
  return sqrt(x*x + y*y), degrees(atan2(y, x))

def choose_strength(deviations, dihedrals, corrections, user_strength=None,
                    prior_weight=prior_weight):
  """Fit the correction strength for one model.

  fitted is the least-squares strength sum(v.c)/sum(|c|**2), and pulled the
  same with the prior. applied is pulled limited to 0..1, or 0 if that would
  raise the mean deviation, or user_strength if given. Residues with a
  deviation of max_fit_deviation or more are left out of the fit and the
  check.

  Parameters
  ----------
  deviations : list of float
    Deviations in Angstrom of the model's residues that have a correction.
  dihedrals : list of float
    Their dihedral_NABB in degrees.
  corrections : list of tuple of float
    Their corrections (x, y) in Angstrom.
  user_strength : float or None
    Strength to apply instead of the fitted one.
  prior_weight : float
    Number of residues the prior counts as.

  Returns
  -------
  libtbx.group_args
    n (residues corrected), n_fit (residues fitted), fitted, pulled,
    applied, user_set, check_failed, mean_uncorrected and mean_corrected
    (over the fitted residues, in Angstrom).
  """
  from libtbx import group_args
  n_corrected = len(corrections)
  keep = [i for i, d in enumerate(deviations) if d < max_fit_deviation]
  deviations = [deviations[i] for i in keep]
  dihedrals = [dihedrals[i] for i in keep]
  corrections = [corrections[i] for i in keep]
  n = len(corrections)
  svc = scc = 0.
  for d, t, c in zip(deviations, dihedrals, corrections):
    t = radians(t)
    svc += d*cos(t)*c[0] + d*sin(t)*c[1]
    scc += c[0]*c[0] + c[1]*c[1]
  fitted = pulled = None
  if n and scc:
    fitted = svc/scc
    m = scc/n
    pulled = (svc + prior_weight*prior_strength*m)/(scc + prior_weight*m)
  rc = group_args(n=n_corrected,
                  n_fit=n,
                  fitted=fitted,
                  pulled=pulled,
                  applied=0.,
                  user_set=(user_strength is not None),
                  check_failed=False,
                  mean_uncorrected=None,
                  mean_corrected=None)
  if user_strength is not None:
    rc.applied = user_strength
  elif pulled is not None:
    rc.applied = min(1., max(0., pulled))
  if not n: return rc
  rc.mean_uncorrected = sum(deviations)/n
  rc.mean_corrected = sum(apply_correction(d, t, c, rc.applied)[0]
    for d, t, c in zip(deviations, dihedrals, corrections))/n
  if not rc.user_set and rc.mean_corrected > rc.mean_uncorrected:
    rc.check_failed = True
    rc.applied = 0.
  return rc

def show_phi_psi_correction(residue, phi_psi, current, correction, rc, units=100):
  import matplotlib.pyplot as plt

  xs = [current.t, correction.t, rc.t]
  ys = [current.r, correction.r, rc.r]
  labels = ['default', 'correction', 'result']

  for i, (x, y) in enumerate(zip(xs, ys)):
      y*=units
      plt.polar(x, y, 'ro')
      plt.text(x, y,
               '%s' % (labels[i]),
               )
  key = (round_to_ten(phi_psi[0]), round_to_ten(phi_psi[1]))
  plt.title('%s (%5.1f, %5.1f) (%4.0f, %4.0f)\n%s minus %s equals %s' %(
    residue.id_str(),
    phi_psi[0],
    phi_psi[1],
    key[0],
    key[1],
    current,
    correction,
    rc,
   )
  )
  plt.show()
