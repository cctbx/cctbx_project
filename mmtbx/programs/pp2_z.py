"""(phi,psi)2-Z score: validation of the (phi,psi) of consecutive residues"""

from libtbx.program_template import ProgramTemplate
from libtbx.utils import null_out, Sorry
from scitbx.array_family import flex

from mmtbx.validation import pp2_z
from mmtbx.validation import rama_z

# =============================================================================

def first_model_only(model):
  """
  Restrict a model to its first MODEL.

  Parameters
  ----------
  model : mmtbx.model.manager
      Model; not changed.

  Returns
  -------
  tuple of (mmtbx.model.manager, bool)
      The model, and True if there were more.
  """
  h = model.get_hierarchy()
  if h.models_size() <= 1:
    return model, False
  n_first = h.models()[0].atoms_size()
  sel = flex.bool(h.atoms_size(), False)
  for i in range(n_first):
    sel[i] = True
  return model.select(sel), True

class Program(ProgramTemplate):

  description = '''
phenix.phi_psi_2_Z: Tool to calculate the (phi,psi)2-Z score, a whole-model
validation of the joint distribution of (phi,psi) of consecutive residue pairs.
The coupling score is the headline value; the joint score is secondary.

Negative coupling: neighbouring conformations less coupled than in
reference structures; seen in poorly built and in over-restrained models
(compare the sign of Rama-Z).

(phi,psi)2-Z is adjusted for secondary structure and model size; the
[fixed scale] value uses one Rama-Z-style divisor, for comparison.

Where a chain has alternate conformations, only its first one is scored,
whatever its occupancy.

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
    .help = Print the Rama-Z whole-model value above the (phi,psi)2-Z values, \
            in text mode only (not included in json=True output)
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
    self.rama_result = None
    model = self.data_manager.get_model()
    model, multi = first_model_only(model)
    if multi:
      print('Only the first model is scored', file=self.logger)
    self.pp2_z = pp2_z.pp2_z(models=[model])
    self.result = self.pp2_z.get_result()
    if self.params.json:
      print(self.get_results_as_JSON(), file=self.logger)
      return
    if self.params.show_rama_z:
      self.rama_result = rama_z.rama_z(
        models=[model], log=null_out()).get_result()
      w = self.rama_result.whole
      f = rama_z.format_value
      print("\nRama-Z whole-model value with (uncertainty):", file=self.logger)
      print("  whole: %s (%s), residues: %s" % (
        f("%5.2f", w.value), f("%5.2f", w.std).strip(), f("%d", w.n)),
        file=self.logger)
    print(self.result.as_string(prefix=""), file=self.logger)
    details = self.result.details_as_string(
      n_worst=self.params.n_worst or 0, histogram=self.params.histogram)
    if details:
      print("\n" + details, file=self.logger)

  def get_results(self):
    return self.result

  def get_results_as_JSON(self):
    return self.result.as_json(n_worst=self.params.n_worst or 0,
                               histogram=self.params.histogram)
