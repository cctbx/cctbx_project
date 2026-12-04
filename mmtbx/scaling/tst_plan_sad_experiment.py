
from __future__ import absolute_import, division, print_function
from mmtbx.command_line import plan_sad_experiment
from libtbx.test_utils import approx_equal, Exception_expected
from libtbx.utils import null_out, Sorry

def exercise_large_i_over_sigma():
  # An I/sigma of 999 or more, given or from max_i_over_sigma, gives predictions
  base_args = [
    "resolution=2.2",
    "atom_type=Se",
    "residues=300",
    "wavelength=0.9794",
    "include_weak_anomalous_scattering=False",
    "sites=12",
  ]
  for extra_args in (["i_over_sigma=999"], ["i_over_sigma=1000"],
      ["max_i_over_sigma=2000", "min_cc_ano=0.99"]):
    result = plan_sad_experiment.run(args=base_args+extra_args, out=null_out())
    assert len(result.table_rows) == len(result.dmin_ranges) > 0, extra_args

def exercise_missed_target_note():
  # The note on a missed target names a given I/sigma, and works without
  # max_i_over_sigma
  from six.moves import cStringIO as StringIO
  base_args = [
    "resolution=2.2",
    "atom_type=Se",
    "residues=300",
    "wavelength=0.9794",
    "include_weak_anomalous_scattering=False",
    ]
  for extra_args, expected in (
      (["sites=12", "i_over_sigma=2"],
        "not achievable with I/sigma of 2\nfor resolutions of  2.20 A and lower.\n"),
      (["sites=12", "i_over_sigma=2", "max_i_over_sigma=None"],
        "not achievable with I/sigma of 2\n"),
      (["sites=1", "max_i_over_sigma=None"],
        "not achievable with tested I/sigma\nfor resolutions of  5.00 A and"
        " lower. I/sigma shown achieves about  95% of \nmaximum anomalous"
        " signal.\n"),
      (["sites=12"],
        "not achievable with tested I/sigma (up to 100 )\nfor resolutions of"
        "  2.20 A and lower. I/sigma shown is value of max_i_over_sigma.\n"),
      ):
    out = StringIO()
    result = plan_sad_experiment.run(args=base_args + extra_args, out=out)
    assert result.missed_target_resolutions, extra_args
    text = out.getvalue()
    assert text.find(expected) > -1, (extra_args, text)
    if "i_over_sigma=2" in extra_args:
      assert text.find("shown is value of max_i_over_sigma") < 0, extra_args

def exercise():
  # Generic SeMet protein (actually Rv0577)
  args = [
    "resolution=2.2",
    "atom_type=Se",
    "residues=300",
    "wavelength=0.9794",
    "include_weak_anomalous_scattering=False",
    "sites=12",
  ]
  result = plan_sad_experiment.run(args=args, out=null_out()).show(null_out())
  #print result.representative_values[:-1]
  assert approx_equal(result.representative_values[:-1],
   [2.5, 12, 10880.374304954881, 3.8438000679016113, 97.77777777777779, 0.009, 0.9467311684652722, 0.9467311684652722, 0.7396676207890701, 0.7396676207890701, 20.9016001033, 98.3151904665], eps=0.01)
  assert (95 < result.representative_values[-2] < 100)
  # Insulin S-SAD
  with open("tst_plan_sad_experiment.fa", "w") as f:
    f.write("""
>1ZNI:A|PDBID|CHAIN|SEQUENCE
GIVEQCCTSICSLYQLENYCN
>1ZNI:B|PDBID|CHAIN|SEQUENCE
FVNQHLCGSHLVEALYLVCGERGFFYTPKA
>1ZNI:C|PDBID|CHAIN|SEQUENCE
GIVEQCCTSICSLYQLENYCN
>1ZNI:D|PDBID|CHAIN|SEQUENCE
FVNQHLCGSHLVEALYLVCGERGFFYTPKA
""")
  args = [
    "seq_file=tst_plan_sad_experiment.fa",
    "atom_type=S",
    "resolution=1.2",
    "wavelength=1.54"
  ]
  result = plan_sad_experiment.run(args=args, out=null_out())
  #print result.representative_values[:-1]
  assert approx_equal(result.representative_values[:-1],
  [1.5, 12, 17126.515109651198, 0.5562999844551086, 97.77777777777779, 0.009, 0.5095890245676317, 0.5095890245676317, 0.616249995680551, 0.616249995680551, 17.36855053251538, 89.82473404335383], eps=0.01)
#  [2, 12, 7225.2485618841, 0.5562999844551086, 97.77777777777779, 0.009, 0.5095890245676317, 0.5095890245676317, 0.616249995680551, 0.616249995680551, 13.5861823956, 82.6264245311 ], eps=0.01)
  assert (86 < result.representative_values[-2] < 92)
  # now with worse resolution
  args = [
    "seq_file=tst_plan_sad_experiment.fa",
    "atom_type=S",
    "resolution=3.0",
    "wavelength=1.54"
  ]
  result = plan_sad_experiment.run(args=args, out=null_out())
  #print result.representative_values[:-1]
  assert approx_equal(result.representative_values[:-1],
  [5, 12, 462.41590796058244, 0.5562999844551086, 97.77777777777779, 0.009, 0.5095890245676317, 0.5095890245676317, 0.616249995680551, 0.616249995680551, 3.55312435872, 16.8013009611], eps=0.01)

  # Error handling
  args = [
    "resolution=2.2",
    "atom_type=Se",
    "wavelength=0.9794",
    "sites=12",
  ]
  try :
    result = plan_sad_experiment.run(args=args, out=null_out())
  except Sorry :
    pass
  else :
    raise Exception_expected

def exercise_nucleic_acid_nrefl():
  # Without data, the number of reflections uses the volume of the chain type
  from mmtbx.scaling.plan_sad_experiment import get_nrefl
  nrefl = {}
  for chain_type in ("PROTEIN", "RNA", "DNA"):
    result = plan_sad_experiment.run(args=[
      "chain_type=%s" % chain_type,
      "residues=200",
      "solvent_fraction=0.5",
      "atom_type=Se",
      "wavelength=0.979",
      "sites=5",
      "resolution=2.5",
      "fixed_resolution=True",
      "i_over_sigma=10",
      ], out=null_out())
    assert approx_equal(result.representative_nrefl(),
      get_nrefl(residues=200, dmin=2.5, solvent_fraction=0.5,
        chain_type=chain_type)), chain_type
    nrefl[chain_type] = result.representative_nrefl()
  # 379.5 A**3 per nucleotide, 135.3 A**3 per amino acid
  for chain_type in ("RNA", "DNA"):
    ratio = nrefl[chain_type] / nrefl["PROTEIN"]
    assert approx_equal(ratio, 379.5 / 135.3), (chain_type, ratio)

def exercise_ideal_cc_anom_range():
  # ideal_cc_anom outside (0, 1] gives a Sorry; None and 1 mean no disorder
  from mmtbx.scaling.plan_sad_experiment import get_disorder_parameter
  for ideal_cc_anom in (0, -0.5, 1.01):
    try:
      get_disorder_parameter(ideal_cc_anom=ideal_cc_anom)
    except Sorry as e:
      assert str(e).find("must be greater than 0 and at most 1") > -1, str(e)
    else:
      raise Exception_expected
  for ideal_cc_anom, expected in ((None, 0), (1, 0), (0.05, 399)):
    value = get_disorder_parameter(ideal_cc_anom=ideal_cc_anom)
    assert approx_equal(value, expected), (ideal_cc_anom, value)

if (__name__ == "__main__"):
  exercise_large_i_over_sigma()
  exercise_missed_target_note()
  exercise()
  exercise_nucleic_acid_nrefl()
  exercise_ideal_cc_anom_range()
  print("OK")
