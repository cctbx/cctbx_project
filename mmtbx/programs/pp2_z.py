"""(phi,psi)2-Z score: validation of the (phi,psi) of consecutive residues"""

from libtbx.program_template import ProgramTemplate
from libtbx.utils import null_out, Sorry

from mmtbx.validation import pp2_z
from mmtbx.validation import rama_z

# =============================================================================

class Program(ProgramTemplate):

  description = '''
phenix.phi_psi_2_Z: Tool to calculate the (phi,psi)2-Z score, a whole-model
validation of the joint distribution of (phi,psi) of consecutive residue pairs.

The score to look at is (phi,psi)2-Z in the box at the end, with a verdict:
  GOOD        between -2 and 2
  SUSPICIOUS  -2 or below
  POOR        -3 or below
  UNUSUAL     2 or above
A low score is seen in poorly built models as well as in over-restrained ones,
where Rama-Z is high. A protein made of short sequence repeats can score far
above 3 without being poorly built. The verdict is about the whole model: a good
score does not exclude local errors.

The score measures the coupling of neighbouring residues: how well their
conformations fit together, given each on its own. It is adjusted for secondary
structure and model size. Other values are secondary: the joint score (how
common the pairs are as a whole) and the coupling score on a fixed scale (one
divisor for all models, as in Rama-Z, for comparison).

Where a chain has alternate conformations, only its first one is scored,
whatever its occupancy.

If two different chains share a chain id and residue numbers, this score tells
them apart when it finds helix and strand, but Rama-Z does not, so the Rama-Z
value can be off; give such chains different ids.

Usage examples:
  phenix.phi_psi_2_Z model1.pdb
  phenix.phi_psi_2_Z model1.pdb json=True
  '''

  datatypes = ['model', 'phil']
  data_manager_options = ['model_skip_expand_with_mtrix']

  master_phil_str = """\
  json = False
    .type = bool
    .help = Print the result as JSON instead of text, below the program \
            header (the option --json writes a file with the JSON alone)
  show_rama_z = True
    .type = bool
    .help = Print the Rama-Z whole-model value, which also helps to explain \
            the verdict, in text mode only (not included in json=True output)
  n_worst = 10
    .type = int(value_min=0)
    .help = Number of lowest-scoring pairs to list, with their share of the \
            whole-model coupling Z (0: none)
  histogram = True
    .type = bool
    .help = Show a histogram of the per-residue coupling scores
"""

  def validate(self):
    print('Validating inputs', file=self.logger)
    self.data_manager.has_models(raise_sorry=True)
    if len(self.data_manager.get_model_names()) > 1:
      raise Sorry("(phi,psi)2-Z scores one model file at a time.")
    print('Inputs OK', file=self.logger)

  def run(self):
    self.result = None
    model = self.data_manager.get_model()
    if model.get_hierarchy().models_size() > 1:
      print('Only the first model is scored', file=self.logger)
    self.pp2_z = pp2_z.pp2_z(models=[model])
    self.result = self.pp2_z.get_result()
    if self.params.json:
      print(self.get_results_as_JSON(), file=self.logger)
      return
    rama = None
    if self.params.show_rama_z:
      rama = rama_z.rama_z(models=[model], log=null_out()).get_result().whole
    details = self.result.details_as_string(
      n_worst=self.params.n_worst or 0, histogram=self.params.histogram)
    if details:
      print("\n" + details, file=self.logger)
    print("\n" + self.result.as_string(rama_z=rama), file=self.logger)

  def get_results(self):
    return self.result

  def get_results_as_JSON(self):
    return self.result.as_json(n_worst=self.params.n_worst or 0,
                               histogram=self.params.histogram)
