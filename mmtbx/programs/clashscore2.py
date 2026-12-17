"""
All-atom contact analysis.
This is a rewrite of the original clashscore.  This version uses mmtbx.reduce and
mmtbx.probe to generate the contact information rather than stand-alone programs.
It take the same parameters as the original clashscore (except for time_limit).
It accepts mmtbx.probe parameters for existing scripts, but does not use them.
"""

from __future__ import absolute_import, division, print_function

import os
from mmtbx.validation.clashscore2 import clashscore2
from libtbx.program_template import ProgramTemplate
from datetime import datetime
from mmtbx.probe import Helpers

try:
  from phenix.program_template import ProgramTemplate
except ImportError:
  pass
#from libtbx.utils import Sorry

class Program(ProgramTemplate):
  prog = os.getenv('LIBTBX_DISPATCHER_NAME')
  description="""
%(prog)s file.pdb [params.eff] [options ...]

Options:

  model=input_file          input PDB file
  fast = False              Produce only clashscore number, without anything else
  condensed_probe=False     Run probe with -CON parameter
  keep_hydrogens=False      keep input hydrogen atoms if True, regenerate if False
  nuclear=False             use nuclear x-H distances and vdW radii
  json=False                Outputs results as JSON compatible dictionary
  verbose=True              verbose text output
  b_factor_cutoff=40        B factor cutoff for clash analysis
  do_flips=False            Do flips when adding Hs, overides keep_hydrogens
  optimize_his_protonation=True  Choose His protonation when not flipping
  ignore_missing_restraints=False  Continue if restraints for a residue are missing
  count_symmetry_clashes=False  Also count the clashes with symmetry mates
  clash_overlap=*dots line_dot  The dots that decide which pairs are clashes
  short_hydrogen_bonds=*none through_h heavy_atoms  Which too short hydrogen
                            bonds are clashes, with clash_overlap=line_dot

Example:

  %(prog)s model=1ubq.pdb keep_hydrogens=True
""" % locals()

  master_phil_str = """
    model = None
    .type = path
    .optional = False
    .help = '''input PDB file'''

  fast = False
    .type = bool
    .help = ''' Produce only clashscore number, without anything else'''

  condensed_probe = False
    .type = bool
    .help = ''' Run probe with -CON parameter '''

  json = False
    .type = bool
    .help = "Prints results as JSON format dictionary"

  verbose = True
    .type = bool

  keep_hydrogens = False
    .type = bool
    .help = '''Keep hydrogens in input file'''

  do_flips = False
    .type = bool
    .help = '''Do flips when adding Hsi, overides keep_hydrogens=True'''

  optimize_his_protonation = True
    .type = bool
    .help = With do_flips=False, choose each His protonation (HD1, HE2 or \
            both) in its deposited orientation, as mmtbx.reduce2 does. \
            False restores the previous His placement, including metal \
            coordination. No effect with do_flips=True.

  nuclear = False
    .type = bool
    .help = '''Use nuclear hydrogen positions'''

  b_factor_cutoff = None
    .type = int
    .help = '''B factor cutoff for use with MolProbity'''

  save_probe_output = False
    .type = bool
    .help = '''Save full non-condensed probe output with VDW contacts \
               (for Coot). Roughly doubles runtime.'''

  ignore_missing_restraints = False
    .type = bool
    .short_caption = Don't stop if restraints for a residue are missing.
    .help = Don't stop if restraints for a residue are missing. Those residues \
            get no hydrogens added, but their heavy atoms still take part in \
            the contact analysis.

  count_symmetry_clashes = False
    .type = bool
    .short_caption = Count clashes with symmetry mates
    .help = Also count the clashes with symmetry mates, one per contact in \
            the crystal. They are listed with the other clashes, each with \
            the symmetry operation of its second atom after the overlap. A \
            contact of an atom with its own image under an \
            operation that is its own inverse (a twofold axis, a mirror, an \
            inversion centre) is shared by two asymmetric units and counts \
            one half. Its line in the list is marked [weight 0.5]. A \
            contact with a mate is left out when the occupancies of the two \
            atoms sum to 1 or less, whatever their altlocs. The \
            clashscore then includes them, and the score \
            of the clashes inside the model, as they are seen in the \
            crystal, is given as well. H that are added are placed with \
            the mates in view. Without a unit cell no mates are counted. \
            Not with fast or condensed_probe. The mates are the copies of residues \
            with an atom within 3.6 A of the model, as mmtbx.reduce2 takes \
            them. Not seen: two atoms with radii above about 2.0 A (Xe, Kr) \
            that are 3.6 to 3.9 A apart across a contact, with nothing else \
            of their residues within 3.6 A.

  clash_overlap = *dots line_dot
    .type = choice
    .short_caption = Dots that decide which pairs are clashes
    .help = The overlap of two atoms is sampled on a fixed pattern of dots, \
            so the clash list can change when the model is rotated. The line \
            dot is one dot more per pair of atoms, on the line between their \
            centres, where the overlap is deepest. "dots" uses the pattern \
            alone. With "line_dot" only the line dot decides, and a pair \
            whose line dot is masked by a bonded atom or by a nearer atom is \
            no clash. The overlap there is the sum of the radii minus the \
            distance. When two heavy atoms are closer than the smaller of \
            their two radii, nothing masks the pair. It is a clash if the \
            overlap is 0.4 A or more after the allowance for a hydrogen \
            bond, where there is one, but not where the two are bonded or \
            their altlocs or occupancies rule a clash out. An H and its \
            acceptor are no clash when they have hydrogen-bond dots, and \
            with "line_dot" never, except with \
            short_hydrogen_bonds=through_h. A pair with water is judged from \
            the other atom. With count_symmetry_clashes a contact with a \
            symmetry mate has a line dot by the same rules. "line_dot" cannot \
            be combined with fast or condensed_probe.

  short_hydrogen_bonds = *none through_h heavy_atoms
    .type = choice
    .short_caption = Too short hydrogen bonds that are clashes
    .help = Only with clash_overlap=line_dot. With "none" they have no rule \
            of their own: an H and its acceptor are no clash, and the H \
            masks the overlap of the two heavy atoms. With "through_h" the H \
            and its acceptor are a clash when they overlap by 0.4 A or more \
            after the overlap that probe2 allows for a hydrogen bond. That \
            is probe.uncharged_hydrogen_cutoff, or \
            probe.charged_hydrogen_cutoff when both atoms have a charge. A \
            smaller value gives more clashes. With "heavy_atoms" the two \
            heavy atoms are a clash when they overlap by 0.4 A or more on the \
            line between them. The H between them does not mask that overlap, \
            any other atom does. This includes waters without H.

  clash_cutoff = -0.4
    .type = float
    .help = '''dummy variable for MolProbity, will be removed after MP update'''
""" + Helpers.probe_phil_parameters

# Removed time_limit from the phil parameters
#  time_limit = 120
#    .type = int
#    .help = '''Time limit (sec) for Reduce optimization'''

  datatypes = ['model','phil']
  data_manager_options = ['model_skip_expand_with_mtrix']
  known_article_ids = ['molprobity']

  def validate(self):
    self.data_manager.has_models(raise_sorry=True)

  def run(self, quiet=None): #preserved how quiet was passed to the old run, not sure why
    """
  Calculates nonbonded clashscore using MolProbity (PROBE)

  Returns:
    When verbose=True the function print detailed results to log
    When verbose=False it will print clashscore
  """
    # if do_flips, make keep_hydrogens false
    if self.params.do_flips : self.params.keep_hydrogens = False
    self.info_json = {"model_name":self.data_manager.get_default_model_name(),
                      "time_analyzed": str(datetime.now())}
    self.results = clashscore2(
      self.params.probe,
      data_manager=self.data_manager,
      fast = self.params.fast,
      condensed_probe = self.params.condensed_probe,
      keep_hydrogens=self.params.keep_hydrogens,
      nuclear=self.params.nuclear,
      out=self.logger,
      verbose=self.params.verbose and not quiet,
      b_factor_cutoff=self.params.b_factor_cutoff,
      do_flips=self.params.do_flips,
      save_probe_output=self.params.save_probe_output,
      ignore_missing_restraints=self.params.ignore_missing_restraints,
      optimize_his_protonation=self.params.optimize_his_protonation,
      count_symmetry_clashes=self.params.count_symmetry_clashes,
      clash_overlap=self.params.clash_overlap,
      # phil reads a typed "none" as None
      short_hydrogen_bonds=self.params.short_hydrogen_bonds or "none")
    if self.params.json:
      print(self.results.as_JSON(self.info_json))
    elif self.params.verbose:
      self.results.show_old_output(out=self.logger)
    else:
      print(round(self.results.get_clashscore(),2), file=self.logger)

  def get_results(self):
    return self.results

  def get_results_as_JSON(self):
    return self.results.as_JSON(self.info_json)
