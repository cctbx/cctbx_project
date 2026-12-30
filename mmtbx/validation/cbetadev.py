
"""
Validation of protein geometry by analysis of the positions of C-beta sidechain
atoms.  Significant deviations from ideality often indicate misfit rotamers
and/or necessity of mainchain movement, especially alternate conformations.

Reference:

Lovell SC, Davis IW, Arendall WB 3rd, de Bakker PI, Word JM, Prisant MG,
Richardson JS, Richardson DC.  Structure validation by Calpha geometry: phi,psi
and Cbeta deviation.  Proteins. 2003 Feb 15;50(3):437-50.
http://www.ncbi.nlm.nih.gov/pubmed/12557186
"""

from __future__ import absolute_import, division, print_function
from mmtbx.validation import residue, validation
from scitbx.matrix import col, dihedral_angle, rotate_point_around_axis
import sys
from scitbx.array_family import flex
from libtbx import group_args
from libtbx.utils import Sorry

from mmtbx.conformation_dependent_library import generate_protein_threes
from mmtbx.validation import cbd_utils
from mmtbx.validation import cbd_mahalanobis
import json
import math

relevant_atom_names = {
  " CA ": None, " N  ": None, " C  ": None, " CB ": None} # FUTURE: set

def project_onto_x(length, angle, degrees=False):
  """Project a vector given by (length, angle) onto the x-axis.

  Returns the signed scalar projection (the x component).
  """
  if degrees:
    angle = math.radians(angle)
  return length * math.cos(angle)

_cb_in_main_chain_cache = {}

def cb_in_main_chain(resname):
  """True if CB is part of the N-C main chain, as in beta- and gamma-amino
  acids (BAL: N-CB-CA-C, B3A: N-CA-CB-C). Alpha-amino acids have both N-CA
  and CA-C bonds in the chemical components. Residues without a chemical
  components entry are assumed to be alpha-amino acids.
  """
  rc = _cb_in_main_chain_cache.get(resname, None)
  if rc is not None: return rc
  rc = False
  from iotbx.pdb import common_residue_names_get_class
  if common_residue_names_get_class(resname) != "common_amino_acid":
    from mmtbx.chemical_components import is_code, get_bond_pairs
    if is_code(resname):
      bonds = get_bond_pairs(resname, use_tuple=True)
      rc = not (("CA", "N") in bonds and ("C", "CA") in bonds)
  _cb_in_main_chain_cache[resname] = rc
  return rc

ca_flat_volume = 1.0 # Angstrom**3

def classify_ca_chirality(resname, chiral_volume):
  """'flat' if CB is close to the N-CA-C plane, 'inverted' if CA has the
  wrong hand for the residue name, otherwise None. The chiral volume
  (CA, N, CB, C) is about -2.5 A**3 for L-amino acids. The hand of other
  nonstandard residues isn't known, so they can only be flat.
  """
  if chiral_volume is None: return None
  if abs(chiral_volume) < ca_flat_volume: return "flat"
  from iotbx.pdb import common_residue_names_get_class
  res_class = common_residue_names_get_class(resname)
  if res_class == "common_amino_acid" and chiral_volume > 0: return "inverted"
  if res_class == "d_amino_acid" and chiral_volume < 0: return "inverted"
  return None

def get_phi_psi_next_dict(pdb_hierarchy):
  """Collect phi/psi and the next residue name for each protein residue.

  Modified and D-amino acids are included so their neighbours get phi/psi.
  A residue without altlocs next to a split one takes the first conformer.

  Parameters
  ----------
  pdb_hierarchy : iotbx.pdb.hierarchy.root
    Model to analyse.

  Returns
  -------
  dict
    {'|<residue id_str>:<altloc or blank>|': (phi_psi, next_resname)}; the
    next residue name picks the pre-PRO correction tables.
  """
  rc = {}
  # include modified and D-amino acids so their neighbours get phi/psi;
  # modified residues are only corrected themselves with
  # use_parent_for_modified_residues and D-amino acids never are
  for i, three in enumerate(generate_protein_threes(hierarchy=pdb_hierarchy,
                                                    geometry=None,
                                                    include_non_standard_peptides=True,
                                                    include_d_amino_acids=True)):
    phi_psi_angles = three.get_phi_psi_angles()
    is_alt_conf = ' '
    relevant_atoms = {}
    for atom in three[1].atoms():
      if (atom.name in relevant_atom_names):
        if (len(atom.parent().altloc) != 0):
          is_alt_conf = atom.parent().altloc
          break
    id_str = '|%s:%s|' % (three[1].id_str(), is_alt_conf)
    # a residue without altlocs next to a split one is in a three for each
    # conformer; keep the first, the conformer its deviation comes from
    if id_str in rc: continue
    rc[id_str] = (phi_psi_angles, three[2].resname)
  return rc

class cbeta(residue):
  """
  Result class for protein C-beta deviation analysis (phenix.cbetadev).
  """
  __cbeta_attr__ = [
    "deviation",
    "dihedral_NABB",
    "ideal_xyz",
    "model_id",
    "mahalanobis_d",
  ]
  __slots__ = residue.__slots__ + __cbeta_attr__

  @staticmethod
  def header():
    return "%-20s  %5s" % ("Residue", "Dev.")

  def as_string(self):
    return "%-20s  %5.2f" % (self.id_str(), self.deviation)

  # Backwards compatibility
  def format_old(self, show_mahalanobis=False):
    outl = "%s:%s:%2s:%4s%1s:%7.3f:%7.2f:%7.2f:%s:" % (self.altloc,
      self.resname.lower(), self.chain_id, self.resseq, self.icode,
      self.deviation, self.dihedral_NABB, self.occupancy, self.altloc)
    if show_mahalanobis:
      if self.mahalanobis_d is None: outl += "%7s:" % "n/a"
      else: outl += "%7.2f:" % self.mahalanobis_d
    return outl

  def as_kinemage(self):
    key = "cb %3s%2s%4s%1s  %.3f %.2f" % (self.resname.lower(),
      self.chain_id, self.resseq, self.icode, self.deviation,
      self.dihedral_NABB)
    return "{%s} r=%.3f %s %.3f, %.3f, %.3f" % (key,
      self.deviation, '', #The blank char is a placeholder for optional color
      self.ideal_xyz[0], self.ideal_xyz[1], self.ideal_xyz[2])

  def as_bullseye_point(self):
    #print a point in kinemage format for the "bulleye" plot of cbdev distribution
    import numpy as np
    #original point id format: {4hum  trp A 427; dev=0.090}
    key = "%s%3s%2s%4s%1s;  dev=%.3f" % (self.altloc.strip(), self.resname.lower(),
      self.chain_id, self.resseq, self.icode, self.deviation)
    #convert polar position to cartesian
    angle = np.radians(self.dihedral_NABB)
    x = self.deviation * np.cos(angle)
    y = self.deviation * np.sin(angle)
    return "{%s} %.3f %.3f 0" % (key,x,y)

  def as_bullseye_label(self):
    #label a point in the cbdev bulleye, intended for outliers
    import numpy as np
    #expected label format: { 4hum  trp A 427}
    #shorter than full point id, leading space to offset from point
    key = "  %s%3s%2s%4s%1s" % (self.altloc.strip(), self.resname.lower(),
      self.chain_id, self.resseq, self.icode)
    #convert polar position to cartesian
    angle = np.radians(self.dihedral_NABB)
    x = self.deviation * np.cos(angle)
    y = self.deviation * np.sin(angle)
    return "{%s} %.3f %.3f 0" % (key,x,y)

  def as_JSON(self):
    serializable_slots = [s for s in self.__slots__ if hasattr(self, s)]
    slots_as_dict = ({s: getattr(self, s) for s in serializable_slots})
    return json.dumps(slots_as_dict, indent=2)

  def as_hierarchical_JSON(self):
    hierarchical_dict = {}
    hierarchy_nest_list = ['model_id', 'chain_id', 'resid', 'altloc']
    return json.dumps(self.nest_dict(hierarchy_nest_list, hierarchical_dict), indent=2)

  def as_table_row_phenix(self):
    return [ self.chain_id, "%1s%s %s" % (self.altloc,self.resname, self.resid),
             self.deviation, self.dihedral_NABB ]

class cbetadev(validation):
  __slots__ = validation.__slots__ + ["beta_ideal","_outlier_i_seqs","stats",
                                      'percent_outliers', 'new_outliers', 'outliers_removed',
                                      'deviations', 'mahalanobis',
                                      'ca_chirality', 'phi_psi_correction',
                                      'phi_psi_correction_region']
  program_description = "Analyze protein sidechain C-beta deviation"
  output_header = "pdb:alt:res:chainID:resnum:dev:dihedralNABB:Occ:ALT:"
  gui_list_headers = ["Chain", "Residue","Deviation","Angle"]
  gui_formats = ["%s", "%s", "%.3f", "%.2f"]
  wx_column_widths = [75, 125, 100, 100]

  def get_result_class(self) : return cbeta

  def __init__(self, pdb_hierarchy,
      outliers_only=False,
      out=sys.stdout,
      collect_ideal=False,
      apply_phi_psi_correction=False,
      phi_psi_correction_strength=None,
      display_phi_psi_correction=False,
      use_parent_for_modified_residues=False,
      exclude_d_peptides=False,
      mahalanobis_z_score=False,
      mahalanobis_cutoff=4.,
      show_deviation_stats=False,
      plot_deviation_histogram=False,
      quiet=False,
      phi_psi_correction_region='all'):
    validation.__init__(self)
    if phi_psi_correction_region not in ('all', 'positive'):
      raise Sorry('phi_psi_correction_region must be all or positive, not %s'
                  % phi_psi_correction_region)
    if not apply_phi_psi_correction:
      if phi_psi_correction_strength is not None:
        raise Sorry('phi_psi_correction_strength requires '
                    'apply_phi_psi_correction')
      if phi_psi_correction_region != 'all':
        raise Sorry('phi_psi_correction_region requires '
                    'apply_phi_psi_correction')
    if (phi_psi_correction_strength is not None and
        not 0 <= phi_psi_correction_strength <= 1):
      raise Sorry('phi_psi_correction_strength must be between 0 and 1, '
                  'not %s' % phi_psi_correction_strength)
    self.phi_psi_correction_region = phi_psi_correction_region
    positive_only = (phi_psi_correction_region == 'positive')
    self._outlier_i_seqs = flex.size_t()
    self.beta_ideal = {}
    output_list = []
    self.stats = group_args(n_results=0,
                            n_weighted_results = 0,
                            n_weighted_outliers = 0)
    total_residues = 0
    new_outliers=[]
    outliers_removed=[]
    self.deviations = []
    histogram_deviations = []
    self.mahalanobis = None
    # [model id, chain id, resname, resid, altloc, chiral volume, kind, dev]
    self.ca_chirality = []
    mahalanobis_pending = [] # [result, residual, model id, include]
    if apply_phi_psi_correction or mahalanobis_z_score:
      phi_psi_next = get_phi_psi_next_dict(pdb_hierarchy)
    from mmtbx.validation import utils
    use_segids = utils.use_segids_in_place_of_chainids(
      hierarchy=pdb_hierarchy)
    self.phi_psi_correction = None
    if apply_phi_psi_correction:
      self.phi_psi_correction = {}
    multi_model = (pdb_hierarchy.models_size() > 1)
    for model in pdb_hierarchy.models():
      if model.id not in self.n_total_by_model:
        self.n_total_by_model[model.id] = 0
        self.n_outliers_by_model[model.id] = 0
      # first pass: uncorrected deviations and the residues' table vectors
      records = []
      for chain in model.chains():
        if use_segids:
          chain_id = utils.get_segid_as_chainid(chain=chain)
        else:
          chain_id = chain.id
        for rg in chain.residue_groups():
          for i_cf,cf in enumerate(rg.conformers()):
            for i_residue,residue in enumerate(cf.residues()):
              if (residue.resname == "GLY"):
                continue
              if cb_in_main_chain(residue.resname):
                continue
              is_first = (i_cf == 0)
              is_alt_conf = False
              relevant_atoms = {}
              for atom in residue.atoms():
                if (atom.name in relevant_atom_names):
                  relevant_atoms[atom.name] = atom
                  if (len(atom.parent().altloc) != 0):
                    is_alt_conf = True
              if ((is_first or is_alt_conf) and len(relevant_atoms) == 4):
                result = calculate_ideal_and_deviation(
                  relevant_atoms=relevant_atoms,
                  resname=residue.resname)
                dev = result.deviation
                dihedralNABB = result.dihedral
                if (dev is None) : continue
                if show_deviation_stats:
                  self.deviations.append(project_onto_x(dev, dihedralNABB-45, degrees=True))
                  assert abs(self.deviations[-1])<=dev, print(dev,dihedralNABB,self.deviations[-1])
                resCB = relevant_atoms[" CB "]
                self.stats.n_results += 1
                self.n_total_by_model[model.id] += 1
                self.stats.n_weighted_results += resCB.occ
                if (is_alt_conf):
                  altchar = cf.altloc
                else:
                  altchar = " "
                total_residues+=1
                kind = classify_ca_chirality(residue.resname,
                                             result.chiral_volume)
                if kind:
                  self.ca_chirality.append([model.id, chain_id,
                    residue.resname, residue.resid(), altchar,
                    result.chiral_volume, kind, dev])
                phi_psi = residual = correction = None
                if apply_phi_psi_correction or mahalanobis_z_score:
                  id_str = '|%s:%s|' % (residue.id_str(), altchar)
                  phi_psi, next_resname = phi_psi_next.get(id_str, (None, None))
                if mahalanobis_z_score:
                  # scored on the uncorrected deviation
                  residual = cbd_mahalanobis.get_bin_residual(
                    cbd_utils.get_table_resname(residue.resname,
                      use_parent_for_modified_residues=
                        use_parent_for_modified_residues),
                    phi_psi, dev, dihedralNABB)
                if (apply_phi_psi_correction and phi_psi and
                    result.has_direction and
                    (not positive_only or
                     cbd_utils.in_positive_phi_region(phi_psi[0]))):
                  correction = cbd_utils.get_correction_vector(
                    residue.resname, next_resname, phi_psi,
                    use_parent_for_modified_residues=
                      use_parent_for_modified_residues)
                records.append(group_args(chain_id=chain_id,
                                          rg=rg,
                                          residue=residue,
                                          relevant_atoms=relevant_atoms,
                                          resCB=resCB,
                                          i_seq=resCB.i_seq,
                                          altchar=altchar,
                                          result=result,
                                          phi_psi=phi_psi,
                                          residual=residual,
                                          correction=correction))
      strength = 0.
      if apply_phi_psi_correction:
        corrected = [r for r in records if r.correction]
        fit_kwds = {}
        if positive_only:
          fit_kwds['prior_weight'] = cbd_utils.positive_prior_weight
        s = cbd_utils.choose_strength(
          [r.result.deviation for r in corrected],
          [r.result.dihedral for r in corrected],
          [r.correction for r in corrected],
          user_strength=phi_psi_correction_strength,
          **fit_kwds)
        self.phi_psi_correction[model.id] = s
        strength = s.applied
      # second pass: apply the model's correction strength
      for r in records:
        residue = r.residue
        resCB = r.resCB
        altchar = r.altchar
        result = r.result
        dev = result.deviation
        dihedralNABB = result.dihedral
        betaxyz = result.ideal
        if r.correction and strength:
          dev, dihedralNABB = cbd_utils.apply_correction(
            result.deviation, result.dihedral, r.correction, strength)
          betaxyz = corrected_ideal_xyz(r.relevant_atoms, betaxyz,
            result.deviation, result.dihedral, dev, dihedralNABB)
          start = (result.deviation >= 0.25)
          finish = (dev >= 0.25)
          # one entry per conformer, as in the number of outliers, so the
          # altloc tells conformers of the same residue apart
          conformer_id = r.rg.id_str()
          if altchar.strip():
            conformer_id = '%s %s' % (conformer_id.rstrip(), altchar)
          # named as in flat_results
          ids = dict(model_id=model.id, chain_id=r.chain_id,
                     resname=residue.resname, resseq=residue.resseq,
                     icode=residue.icode, altloc=altchar)
          if start and not finish:
            outliers_removed.append([conformer_id, r.phi_psi, ids])
          elif not start and finish:
            new_outliers.append([conformer_id, r.phi_psi, ids])
          if display_phi_psi_correction and (start or finish):
            c = r.correction
            cbd_utils.show_phi_psi_correction(residue, r.phi_psi,
              cbd_utils.radial_deviation(result.deviation, result.dihedral),
              cbd_utils.radial_deviation(strength*c[0], strength*c[1],
                                         input_in_cartesian=True),
              cbd_utils.radial_deviation(dev, dihedralNABB))
        if plot_deviation_histogram and not (exclude_d_peptides and dev>=2.):
          histogram_deviations.append(dev)
        if(exclude_d_peptides and dev>=2.):
          pass
        elif(dev >=0.25 or outliers_only==False or mahalanobis_z_score):
          if(dev >=0.25):
            self.n_outliers+=1
            self.n_outliers_by_model[model.id]+=1
            self.stats.n_weighted_outliers += resCB.occ
            self._outlier_i_seqs.append(r.i_seq)
          result = cbeta(
            model_id=model.id,
            chain_id=r.chain_id,
            resname=residue.resname,
            resseq=residue.resseq,
            icode=residue.icode,
            altloc=altchar,
            xyz=resCB.xyz,
            occupancy=resCB.occ,
            deviation=dev,
            dihedral_NABB=dihedralNABB,
            ideal_xyz=betaxyz,
            outlier=(dev >= 0.25))
          if mahalanobis_z_score:
            # appended once the model error has been fitted
            mahalanobis_pending.append([result, r.residual, model.id,
              (dev >= 0.25 or outliers_only==False), betaxyz])
            continue
          self.results.append(result)
          key = result.id_str()
          if (collect_ideal):
            self.beta_ideal[key] = betaxyz
    if apply_phi_psi_correction and not quiet:
      def outlier_list(entries):
        rc = '  '
        for conformer_id, phi_psi, ids in entries:
          if multi_model: rc += 'model "%s" ' % ids['model_id'].strip()
          rc += '%s, ' % conformer_id.strip()
        return rc[:-2]
      print('''
  Outliers removed : %5d %s
  New outliers     : %5d %s
  Num. of outliers : %5d
  Num. of residues : %5d
  ''' % (len(outliers_removed), outlier_list(outliers_removed),
         len(new_outliers), outlier_list(new_outliers),
         self.n_outliers,
         total_residues,
        ), file=out)
      for model_id, s in self.phi_psi_correction.items():
        model_label = ''
        if multi_model: model_label = ' model "%s"' % model_id.strip()
        if positive_only: model_label += ' (positive phi only)'
        for line in format_correction_summary(model_label, s):
          print(line, file=out)
    if mahalanobis_z_score:
      self.mahalanobis = group_args(cutoff=mahalanobis_cutoff,
                                    model_error_by_model={},
                                    n_scored_by_model={},
                                    n_outliers_by_model={})
      m = self.mahalanobis
      for model_id in self.n_total_by_model:
        pending = [p for p in mahalanobis_pending if p[2]==model_id]
        s, ds = cbd_mahalanobis.score([p[1] for p in pending])
        m.model_error_by_model[model_id] = s
        m.n_scored_by_model[model_id] = len([d for d in ds if d is not None])
        m.n_outliers_by_model[model_id] = 0
        for p, d in zip(pending, ds):
          p[0].mahalanobis_d = d
          if d is not None and d >= mahalanobis_cutoff:
            m.n_outliers_by_model[model_id] += 1
      for result, residual, model_id, include, betaxyz in mahalanobis_pending:
        d = result.mahalanobis_d
        if include or (d is not None and d >= mahalanobis_cutoff):
          self.results.append(result)
          if (collect_ideal):
            self.beta_ideal[result.id_str()] = betaxyz
    self.new_outliers=new_outliers
    self.outliers_removed=outliers_removed
    if total_residues:
      self.percent_outliers=self.n_outliers/total_residues*100
    else:
      self.percent_outliers = None

    if show_deviation_stats and not self.deviations:
      if not quiet:
        print('\n  No C-beta deviations for statistics\n', file=out)
    elif show_deviation_stats:
      from mmtbx.validation.describe import describe, print_stats
      print('\n  Projected C-beta deviation statistics (Angstrom)\n', file=out)
      print_stats(describe(self.deviations), out=out)
      print(f'\nAverage deviation : {sum(self.deviations)/len(self.deviations):0.3f}\n',
            file=out)
    if plot_deviation_histogram:
      # the deviations as reported (after any correction) or, if scored,
      # the Mahalanobis distances
      if mahalanobis_z_score:
        values = [p[0].mahalanobis_d for p in mahalanobis_pending
                  if p[0].mahalanobis_d is not None]
        title = 'C-beta deviation Mahalanobis distances'
        xlabel = 'd'
      else:
        values = histogram_deviations
        title = 'C-beta deviations'
        xlabel = 'Deviation (Angstrom)'
      if not values:
        if not quiet:
          print('\n  No values for the histogram\n', file=out)
      else:
        from mmtbx.validation.describe import plot_histogram
        plot_histogram(values, bins=20, title=title, xlabel=xlabel)

  def show_old_output(self, out, verbose=False, prefix="pdb"):
    show_mahalanobis = (self.mahalanobis is not None)
    if (verbose):
      header = self.output_header
      if show_mahalanobis: header += "mahalanobis_d:"
      print(header, file=out)
    for result in self.results :
      print(prefix + " :" + result.format_old(show_mahalanobis=show_mahalanobis),
            file=out)
    if (verbose):
      self.show_ca_chirality(out)
      self.show_summary(out)

  def show_ca_chirality(self, out):
    """List residues with an inverted or flat C-alpha. These aren't part of
    the summary."""
    ca_chirality = getattr(self, "ca_chirality", [])
    if not ca_chirality: return
    print('C-alpha chirality: %d inverted, %d flat (|chiral volume| < %.1f '
          'Angstrom**3)' % (
      len([c for c in ca_chirality if c[6]=="inverted"]),
      len([c for c in ca_chirality if c[6]=="flat"]),
      ca_flat_volume), file=out)
    multi_model = (len(self.n_total_by_model)>1)
    for model_id, chain_id, resname, resid, altloc, volume, kind, dev in \
        ca_chirality:
      model_str = ''
      if multi_model: model_str = 'model "%s" ' % model_id
      print('  %-8s %s%2s %s %s%s  chiral volume %6.2f  dev %.3f' % (
        kind, model_str, chain_id, resid, altloc, resname, volume, dev),
        file=out)

  def show_summary(self, out, prefix=""):
    print(prefix + \
      'SUMMARY: %d C-beta deviations >= 0.25 Angstrom (Goal: 0)' % \
      self.n_outliers, file=out)
    if self.mahalanobis is not None:
      m = self.mahalanobis
      for model_id in sorted(m.n_scored_by_model):
        s = m.model_error_by_model[model_id]
        if s is None: s_str = 'not calibrated, too few residues'
        else: s_str = 'model error s = %.3f Angstrom' % s
        model_str = ''
        if len(m.n_scored_by_model)>1: model_str = ' model "%s":' % model_id
        print(prefix + \
          'SUMMARY:%s %d C-beta Mahalanobis outliers, d >= %.1f '
          '(%d residues scored, %s)' % (model_str,
          m.n_outliers_by_model[model_id], m.cutoff,
          m.n_scored_by_model[model_id], s_str), file=out)

  def get_mahalanobis_outlier_count(self):
    if self.mahalanobis is None: return None
    return sum(self.mahalanobis.n_outliers_by_model.values())

  #functions for internal access of summary statistics
  def get_outlier_count(self):
    return self.n_outliers

  def get_weighted_outlier_count(self):
    return self.stats.n_weighted_outliers

  def get_result_count(self):
    return self.stats.n_results

  def get_weighted_result_count(self):
    return self.stats.n_weighted_results

  def get_outlier_percent(self):
    if self.stats.n_results == 0:
      return 0
    return self.n_outliers/self.stats.n_results*100

  def get_weighted_outlier_percent(self):
    weighted_result_count = self.get_weighted_result_count()
    if weighted_result_count == 0:
      return 0
    return self.get_weighted_outlier_count()/weighted_result_count*100

  def get_expected_count(self):
    return 0

  def get_beta_ideal(self):
    return self.beta_ideal

  def as_kinemage(self, chain_id=None):
    cbeta_out = "@subgroup {CB dev} dominant\n"
    cbeta_out += "@balllist {CB dev Ball} color= magenta master= {Cbeta dev}\n"
    for result in self.results :
      if result.is_outlier():
        if (chain_id is None) or (chain_id == result.chain_id):
          cbeta_out += result.as_kinemage() + "\n"
    return cbeta_out

  def as_bullseye_kinemage(self, pdbid=""):
    from mmtbx.validation.molprobity import kinemage_templates
    header = []
    header.append(kinemage_templates.cbetadev_bullseye(pdbid=pdbid))
    header.append("@group {Cbeta dev}")
    cbeta_main = ["@dotlist {Cb scatter} color= white"]
    cbeta_main_labels = ["@labellist {outlier labels} color= white"]
    cbeta_alt = ["@dotlist {alt conf Cb scatter} color= pink"]
    cbeta_alt_labels = ["@labellist {alt conf outlier labels} color= pinktint"]

    #cbeta_main.append("@dotlist {Cb scatter} color= white")
    for result in self.results:
      if result.altloc in ['',' ','A']:
        cbeta_main.append(result.as_bullseye_point())
        if result.is_outlier():
          cbeta_main_labels.append(result.as_bullseye_label())
      else:
        cbeta_alt.append(result.as_bullseye_point())
        if result.is_outlier():
          cbeta_alt_labels.append(result.as_bullseye_label())
    #if no residues were added to any of the extra lists, also empty the header for that list
    if len(cbeta_main_labels) == 1: cbeta_main_labels = []
    if len(cbeta_alt) == 1: cbeta_alt = []
    if len(cbeta_alt_labels) == 1: cbeta_alt_labels = []
    return "\n".join(header + cbeta_main + cbeta_main_labels + cbeta_alt + cbeta_alt_labels)

  def as_JSON(self, addon_json={}):
    if not addon_json:
      addon_json = {}
    addon_json["validation_type"] = "cbetadev"
    data = addon_json
    flat_results = []
    hierarchical_results = {}
    summary_results = {}
    for result in self.results:
      flat_results.append(json.loads(result.as_JSON()))
      hier_result = json.loads(result.as_hierarchical_JSON())
      hierarchical_results = self.merge_dict(hierarchical_results, hier_result)

    data['flat_results'] = flat_results
    data['hierarchical_results'] = hierarchical_results
    data['summary_results'] = summary_results
    for model_id in self.n_total_by_model.keys():
      if self.n_total_by_model[model_id]:
        summary_results[model_id] = {
          "num_outliers" : self.n_outliers_by_model[model_id],
          "num_cbeta_residues" : self.n_total_by_model[model_id],
          "outlier_percentage" : self.n_outliers_by_model[model_id]/self.n_total_by_model[model_id]*100,
          "outlier_goal" : 0,
        }
        if self.mahalanobis is not None:
          m = self.mahalanobis
          summary_results[model_id].update({
            "mahalanobis_cutoff" : m.cutoff,
            "mahalanobis_model_error" : m.model_error_by_model[model_id],
            "num_mahalanobis_scored" : m.n_scored_by_model[model_id],
            "num_mahalanobis_outliers" : m.n_outliers_by_model[model_id],
          })
        s = (getattr(self, 'phi_psi_correction', None) or {}).get(model_id)
        if s is not None:
          # results pickled before n_fit counted only the fitted residues
          summary_results[model_id].update({
            "phi_psi_correction_residues" : s.n,
            "phi_psi_correction_fit_residues" : getattr(s, 'n_fit', s.n),
            "phi_psi_correction_fitted_strength" : s.fitted,
            "phi_psi_correction_applied_strength" : s.applied,
            "phi_psi_correction_user_set" : s.user_set,
            "phi_psi_correction_check_failed" : s.check_failed,
            "phi_psi_correction_region" :
              getattr(self, 'phi_psi_correction_region', 'all'),
          })
          for key, entries in [
              ("phi_psi_correction_outliers_removed", self.outliers_removed),
              ("phi_psi_correction_new_outliers", self.new_outliers)]:
            # older pickles have entries without the residue
            if all(len(e) == 3 for e in entries):
              summary_results[model_id][key] = [
                e[2] for e in entries if e[2]["model_id"] == model_id]
    data['summary_results'] = summary_results
    return json.dumps(data, indent=2)

  def as_coot_data(self):
    data = []
    for result in self.results :
      if result.is_outlier():
        data.append((result.chain_id, result.resid, result.resname,
          result.altloc, result.deviation, result.xyz))
    return data

class calculate_ideal_and_deviation(object):
  __slots__ = ["deviation", "ideal", "dihedral", "chiral_volume",
               "has_direction"]
  def __init__(self, relevant_atoms, resname):
    assert (resname != "GLY")
    from cctbx.geometry_restraints import chirality
    self.deviation = None
    self.has_direction = True
    self.ideal = None
    self.dihedral = None
    self.chiral_volume = None
    if cb_in_main_chain(resname) : return
    resCA = relevant_atoms[" CA "]
    resN  = relevant_atoms[" N  "]
    resC  = relevant_atoms[" C  "]
    resCB = relevant_atoms[" CB "]
    if None not in [resCA, resN, resCB, resC]:
      chiral_volume = chirality([resCA.xyz, resN.xyz, resCB.xyz, resC.xyz],
                               volume_ideal=0.,
                               both_signs=True,
                               weight=1.,
                               ).volume_model
    else:
      chiral_volume = None
    self.chiral_volume = chiral_volume
    dist, angleCAB, dihedralNCAB, angleNAB, dihedralCNAB, angleideal= \
      idealized_calpha_angles(resname, chiral_volume)
    betaNCAB = construct_fourth(resN,
                                resCA,
                                resC,
                                dist,
                                angleCAB,
                                dihedralNCAB,
                                method="NCAB")
    betaCNAB = construct_fourth(resN,
                                resCA,
                                resC,
                                dist,
                                angleNAB,
                                dihedralCNAB,
                                method="CNAB")
    if (not None in [betaNCAB, betaCNAB]):
      betaxyz = (col(betaNCAB) + col(betaCNAB)) / 2
      betadist = abs(col(resCA.xyz) - betaxyz)
      if betadist != 0:
        if(betadist != dist):
          distTemp = betaxyz - col(resCA.xyz)
          betaxyz = col(resCA.xyz) + distTemp * dist/betadist
        self.deviation = abs(col(resCB.xyz) - betaxyz)
        self.dihedral = dihedral_angle(
          sites=[resN.xyz,resCA.xyz,betaxyz.elems,resCB.xyz], deg=True)
        # undefined for a CB on its ideal site or on the CA; with rounding the
        # cross product of parallel vectors may be small instead of zero
        axis = betaxyz - col(resCA.xyz)
        off_axis = abs(axis.cross(betaxyz - col(resCB.xyz))) / abs(axis)
        if self.dihedral is None or off_axis < 1e-6:
          self.dihedral = 0.
          # on the ideal site the deviation is a zero vector, otherwise its
          # direction is unknown
          self.has_direction = (self.deviation < 1e-6)
        self.ideal = betaxyz.elems

def format_correction_summary(model_label, s):
  """Format the phi/psi correction strength of one model for the summary.

  Parameters
  ----------
  model_label : str
    Text after "Correction strength", such as ' model "2"', or ''.
  s : libtbx.group_args
    Strength record from cbd_utils.choose_strength.

  Returns
  -------
  list of str
    The strength line, then any warning or not-applied lines.
  """
  head = '  Correction strength%s : ' % model_label
  if not s.n:
    return [head + 'no residues with a correction']
  user = ''
  if s.user_set: user = ' (user set)'
  if s.fitted is None: fitted = 'n/a'
  else: fitted = '%.2f' % s.fitted
  not_fitted = ''
  # records pickled before n_fit counted only the fitted residues
  n_fit = getattr(s, 'n_fit', s.n)
  if n_fit < s.n:
    not_fitted = (', %d with a deviation of %g Angstrom or more not in the fit'
                  % (s.n - n_fit, cbd_utils.max_fit_deviation))
  rc = [head + 'fitted %s, applied %.2f%s (%d residues%s)' % (
    fitted, s.applied, user, s.n, not_fitted)]
  if s.fitted is not None and s.fitted < 0:
    rc.append('  WARNING%s: fitted strength %.2f is below 0; the C-beta '
              'offsets in this model run against the high-resolution '
              'phi/psi pattern' % (model_label, s.fitted))
  if s.check_failed:
    rc.append('  Correction not applied%s: it would raise the mean deviation '
              'from %.3f to %.3f Angstrom' % (model_label, s.mean_uncorrected,
                                              s.mean_corrected))
  return rc

def deviation_frame(N, CA, ideal):
  """Unit vectors (e1, e2) of the plane perpendicular to CA->ideal in which
  the (deviation, dihedral_NABB) polar coordinates are measured: a point at
  angle t in this plane is at dihedral N-CA-ideal-point t."""
  u = (ideal - CA).normalize()
  n = N - CA
  e1 = (n - u*n.dot(u)).normalize()
  return e1, u.cross(e1)

def corrected_ideal_xyz(relevant_atoms, ideal, deviation, dihedral,
                        corrected_deviation, corrected_dihedral):
  """Ideal CB moved by the phi/psi correction vector, the difference between
  the uncorrected and corrected (deviation, dihedral) in the polar plane,
  then placed so the modelled CB is corrected_deviation from it."""
  N  = col(relevant_atoms[" N  "].xyz)
  CA = col(relevant_atoms[" CA "].xyz)
  CB = col(relevant_atoms[" CB "].xyz)
  ideal = col(ideal)
  e1, e2 = deviation_frame(N, CA, ideal)
  def in_plane(r, t):
    t = math.radians(t)
    return (e1*math.cos(t) + e2*math.sin(t))*r
  correction = in_plane(deviation, dihedral) - in_plane(corrected_deviation,
                                                        corrected_dihedral)
  offset = CB - (ideal + correction)
  if abs(offset) == 0: return CB.elems
  return (CB - offset*(corrected_deviation/abs(offset))).elems

def idealized_calpha_angles(resname, chiral_volume=None):
  from iotbx.pdb import common_residue_names_get_class
  if (resname in ["ALA", "DAL"]):
    #target values are for L-aminao acids.
    #D-amino acids will require the signs of the dihedrals to be flipped
    #This will be performed just before the return
    dist = 1.536
    angleCAB = 110.1
    dihedralNCAB = 122.9
    angleNAB = 110.6
    dihedralCNAB = -122.6
    angleideal = 111.2
  elif (resname in ["PRO", "DPR"]):
    dist = 1.530
    angleCAB = 112.2
    dihedralNCAB = 115.1
    angleNAB = 103.0
    dihedralCNAB = -120.7
    angleideal = 111.8
  elif (resname in ["VAL", "THR", "ILE",
                    "DVA", "DTH", "DIL"]):
    dist = 1.540
    angleCAB = 109.1
    dihedralNCAB = 123.4
    angleNAB = 111.5
    dihedralCNAB = -122.0
    angleideal = 111.2
  elif (resname == "GLY"):
    dist = 1.10
    angleCAB = 109.3
    dihedralNCAB = 121.6
    angleNAB = 109.3
    dihedralCNAB = -121.6
    angleideal = 112.5
  else:
    dist = 1.530
    angleCAB = 110.1
    dihedralNCAB = 122.8
    angleNAB = 110.5
    dihedralCNAB = -122.6
    angleideal = 111.2
  #check if dihedral signs should be flipped becasue residue has D chirality
  #rely on residue names first, so that mis-named residues gat marked as outliers
  #if the residue name is nonstandard, use the chiral volume for best guess about target
  res_class = common_residue_names_get_class(resname)
  if res_class == "common_amino_acid" or chiral_volume is None:
    pass
  elif res_class == "d_amino_acid" or chiral_volume > 0:
    dihedralNCAB = dihedralNCAB * -1
    dihedralCNAB = dihedralCNAB * -1
  return dist, angleCAB, dihedralNCAB, angleNAB, dihedralCNAB, angleideal

def construct_fourth(resN,resCA,resC,dist,angle,dihedral,method="NCAB"):
  if (not None in [resN, resCA, resC]):
    if (method == "NCAB"):
      res0 = resN
      res1 = resC
      res2 = resCA
    elif (method == "CNAB"):
      res0 = resC
      res1 = resN
      res2 = resCA
    a = col(res2.xyz) - col(res1.xyz)
    b = col(res0.xyz) - col(res1.xyz)
    c = a.cross(b)
    cmag = abs(c)
    if(cmag > 0.000001):
      c *= dist/cmag
    c += col(res2.xyz)
    d = c
    angledhdrl = dihedral - 90
    a = col(res1.xyz)
    b = col(res2.xyz)
    # XXX is there an equivalent method for 'col'?
    newD = col(rotate_point_around_axis(
      axis_point_1=res1.xyz,
      axis_point_2=res2.xyz,
      point=d.elems,
      angle=angledhdrl,
      deg=True))
    a = newD - col(res2.xyz)
    b = col(res1.xyz) - col(res2.xyz)
    c = a.cross(b)
    cmag = abs(c)
    if(cmag > 0.000001):
      c *= dist/cmag
    angledhdrl = 90 - angle;
    a = col(res2.xyz)
    c += a
    b = c
    if a == b: return newD.elems
    return rotate_point_around_axis(
      axis_point_1=a.elems,
      axis_point_2=b.elems,
      point=newD.elems,
      angle=angledhdrl,
      deg=True)
  return None

def extract_atoms_from_residue_group(residue_group):
  """
  Given a residue_group object, which may or may not have multiple
  conformations, extract the relevant atoms for each conformer, taking into
  account any atoms shared between conformers.  This is implemented
  separately from the main validation routine, which accesses the hierarchy
  object via the chain->conformer->residue API.  Returns a list of hashes,
  each suitable for calling calculate_ideal_and_deviation.
  """
  atom_groups = residue_group.atom_groups()
  if (len(atom_groups) == 1):
    relevant_atoms = {}
    for atom in atom_groups[0].atoms():
      relevant_atoms[atom.name] = atom
    return [ relevant_atoms ]
  else :
    all_relevant_atoms = []
    expected_names = [" CA ", " N  ", " CB ", " C  "]
    main_conf = {}
    for atom_group in atom_groups :
      if (atom_group.altloc.strip() == ''):
        for atom in atom_group.atoms():
          if (atom.name in expected_names):
            main_conf[atom.name] = atom
      else :
        relevant_atoms = {}
        for atom in atom_group.atoms():
          if (atom.name in expected_names):
            relevant_atoms[atom.name] = atom
        if (len(relevant_atoms) == 0) : continue
        for atom_name in main_conf.keys():
          if (not atom_name in relevant_atoms):
            relevant_atoms[atom_name] = main_conf[atom_name]
        if (len(relevant_atoms) != 0):
          all_relevant_atoms.append(relevant_atoms)
    if (len(main_conf) == 4):
      all_relevant_atoms.insert(0, main_conf)
    return all_relevant_atoms
