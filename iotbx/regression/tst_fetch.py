from __future__ import absolute_import, division, print_function

from libtbx.utils import format_cpu_times
import requests
from iotbx.cli_parser import run_program
from iotbx.pdb.fetch import fetch, get_link
from libtbx.test_utils import assert_lines_in_text
from mmtbx.command_line.fetch_pdb import custom_args_proc
from mmtbx.programs.fetch import Program
from urllib.error import URLError
import sys, os

def exercise_1():
  string_1yjp = fetch(id = "1yjp").read().decode()
  # print("%s" % string_1yjp)
  assert_lines_in_text(string_1yjp, """\
ATOM      1  N   GLY A   1      -9.009   4.612   6.102  1.00 16.77           N
ATOM      2  CA  GLY A   1      -9.052   4.207   4.651  1.00 16.57           C
ATOM      3  C   GLY A   1      -8.015   3.140   4.419  1.00 16.16           C
""")

def exercise_2():
  string_1yjp_sf = fetch(id = "1yjp", entity='sf').read().decode()
  print("%s" % string_1yjp_sf)
  assert_lines_in_text(string_1yjp_sf, """\
loop_
_refln.crystal_id
_refln.wavelength_id
_refln.scale_group_code
_refln.index_h
_refln.index_k
_refln.index_l
_refln.status
_refln.F_meas_au
_refln.F_meas_sigma_au
1 1 1  -12    0    2 o     3.49   2.34
1 1 1  -12    0    3 o     3.31   2.43
1 1 1  -12    0    4 o     7.32   4.25 """)

def exercise_3():
  """
  pdb: 6yvd
  EMD-10944
  maps are only 2.8 Mb and has half-maps
  """
  result = run_program(program_class=Program,
                       custom_process_arguments=custom_args_proc,
                       args=["6yvd", "action=all"])
  for i in range(len(result[0])):
    result[0][i] = os.path.basename(result[0][i])
  for fn in [ "6yvd.pdb",
              "6yvd.cif",
              "emd_10944.map.gz",
              "emd_10944_half_map_1.map.gz",
              "emd_10944_half_map_2.map.gz",
              "emd_10944_msk_1.map",
              "6yvd.fa",
              ]:
    assert os.path.isfile(fn), "File %s not found" % fn
    assert fn in result[0]

def exercise_4():
    """
    pdb: 6yvd
    EMD-10944
    Testing with action=model
    """
    # Remove relevant files before running the command
    files_to_remove = [
        "6yvd.pdb",
        "6yvd.cif",
        "emd_10944.map.gz",
        "emd_10944_half_map_1.map.gz",
        "emd_10944_half_map_2.map.gz",
        "emd_10944_msk_1.map",
        "6yvd.fa",
    ]
    for file in files_to_remove:
        if os.path.exists(file):
            os.remove(file)
    result = run_program(program_class=Program,
                         custom_process_arguments=custom_args_proc,
                         args=["6yvd", "action=model"])
    for i in range(len(result[0])):
      result[0][i] = os.path.basename(result[0][i])
    # Files that should be present with action=model
    expected_files = [
        "6yvd.pdb",
        "6yvd.cif",
    ]
    # Files that should not be present with action=model
    unexpected_files = [
        "emd_10944.map.gz",
        "emd_10944_half_map_1.map.gz",
        "emd_10944_half_map_2.map.gz",
        "emd_10944_msk_1.map",
        "6yvd.fa",
    ]
    for fn in expected_files:
      assert os.path.isfile(fn), "File {0} not found, but it should be present with action=model".format(fn)
      assert fn in result[0], "File {0} not found, but it should be present with action=model".format(fn)
    for fn in unexpected_files:
      assert not os.path.isfile(fn), "File {0} found, but it should not be present with action=model".format(fn)
      assert fn not in result[0], "File {0} found, but it should not be present with action=model".format(fn)

def exercise_5():
    """
    Testing all possible actions in fetch_pdb
    """
    actions = ['model', 'data', 'half_maps', 'masks', 'sequence', 'all']
    pdb_id = '6yvd'
    files_to_remove = [
        "%s.pdb" % pdb_id,
        "%s.cif" % pdb_id,
        "emd_10944.map.gz",
        "emd_10944_half_map_1.map.gz",
        "emd_10944_half_map_2.map.gz",
        "emd_10944_msk_1.map",
        "%s.fa" % pdb_id,
    ]
    for action in actions:
      # Remove relevant files before running the command
      for file in files_to_remove:
        if os.path.exists(file):
          os.remove(file)
      result = run_program(program_class=Program,
                           custom_process_arguments=custom_args_proc,
                           args=[pdb_id, "action=%s" % action])
      for i in range(len(result[0])):
        result[0][i] = os.path.basename(result[0][i])
      if action == 'model':
        assert os.path.isfile("%s.pdb" % pdb_id)
        assert "%s.pdb" % pdb_id in result[0]
        assert os.path.isfile("%s.cif" % pdb_id)
        assert "%s.cif" % pdb_id in result[0]
        assert not os.path.isfile("emd_10944.map.gz")
        assert "emd_10944.map.gz" not in result[0]
        assert not os.path.isfile("%s.fa" % pdb_id)
        assert "%s.fa" % pdb_id not in result[0]
        assert not os.path.isfile("emd_10944_half_map_1.map.gz")
        assert "emd_10944_half_map_1.map.gz" not in result[0]
        assert not os.path.isfile("emd_10944_half_map_2.map.gz")
        assert "emd_10944_half_map_2.map.gz" not in result[0]
        assert not os.path.isfile("emd_10944_msk_1.map")
        assert "emd_10944_msk_1.map" not in result[0]
      elif action == 'data':
        assert os.path.isfile("emd_10944.map.gz")
        assert "emd_10944.map.gz" in result[0]
        assert not os.path.isfile("%s.pdb" % pdb_id)
        assert "%s.pdb" % pdb_id not in result[0]
        assert not os.path.isfile("%s.cif" % pdb_id)
        assert "%s.cif" % pdb_id not in result[0]
        assert not os.path.isfile("emd_10944_half_map_1.map.gz")
        assert "emd_10944_half_map_1.map.gz" not in result[0]
        assert not os.path.isfile("emd_10944_half_map_2.map.gz")
        assert "emd_10944_half_map_2.map.gz" not in result[0]
        assert not os.path.isfile("emd_10944_msk_1.map")
        assert "emd_10944_msk_1.map" not in result[0]
      elif action == 'masks':
        assert result[0] == ["emd_10944_msk_1.map"], result[0]
        for fn in files_to_remove:
          assert os.path.isfile(fn) == (fn == "emd_10944_msk_1.map"), fn
      elif action == 'sequence':
        assert os.path.isfile("%s.fa" % pdb_id)
        assert "%s.fa" % pdb_id in result[0]
        assert not os.path.isfile("%s.pdb" % pdb_id)
        assert "%s.pdb" % pdb_id not in result[0]
        assert not os.path.isfile("%s.cif" % pdb_id)
        assert "%s.cif" % pdb_id not in result[0]
        assert not os.path.isfile("emd_10944.map.gz")
        assert "emd_10944.map.gz" not in result[0]
        assert not os.path.isfile("emd_10944_half_map_1.map.gz")
        assert "emd_10944_half_map_1.map.gz" not in result[0]
        assert not os.path.isfile("emd_10944_half_map_2.map.gz")
        assert "emd_10944_half_map_2.map.gz" not in result[0]
        assert not os.path.isfile("emd_10944_msk_1.map")
        assert "emd_10944_msk_1.map" not in result[0]
      elif action == 'all':
        assert os.path.isfile("%s.pdb" % pdb_id)
        assert "%s.pdb" % pdb_id in result[0]
        assert os.path.isfile("%s.cif" % pdb_id)
        assert "%s.cif" % pdb_id in result[0]
        assert os.path.isfile("emd_10944.map.gz")
        assert "emd_10944.map.gz" in result[0]
        assert os.path.isfile("emd_10944_half_map_1.map.gz")
        assert "emd_10944_half_map_1.map.gz" in result [0]
        assert os.path.isfile("emd_10944_half_map_2.map.gz")
        assert "emd_10944_half_map_2.map.gz" in result[0]
        assert os.path.isfile("emd_10944_msk_1.map")
        assert "emd_10944_msk_1.map" in result[0]
        assert os.path.isfile("%s.fa" % pdb_id)
        assert "%s.fa" % pdb_id in result[0]

def exercise_6():
  """
  No masks is not an error.
  1yjp: X-ray
  6vsb: EMD-21375, no masks deposited
  """
  for pdb_id in ["1yjp", "6vsb"]:
    result = run_program(program_class=Program,
                         custom_process_arguments=custom_args_proc,
                         args=[pdb_id, "action=masks"])
    assert result == ([], []), result

def exercise_7():
  """
  pdb: 6yyt
  EMD-11007
  has two masks, 64 and 53 Mb. Too big to download, so only make sure
  they are available.
  """
  for mask_number in [1, 2]:
    data = fetch(id="6yyt", entity='em_mask', emdb_number="11007", mask_number=mask_number)
    data.close()
  try:
    fetch(id="6yyt", entity='em_mask', emdb_number="11007", mask_number=3)
  except RuntimeError as e:
    assert str(e).find("emd_11007_msk_3.map") > 0, str(e)
  else:
    raise AssertionError("Third mask is not expected for EMD-11007")

def exercise_8():
  """
  Everything is available from PDBj mirror
  """
  expected = {
      "6yvd": ["6yvd.pdb",
               "6yvd.cif",
               "6yvd.fa",
               "emd_10944.map.gz",
               "emd_10944_half_map_1.map.gz",
               "emd_10944_half_map_2.map.gz",
               "emd_10944_msk_1.map"],
      "1yjp": ["1yjp.pdb",
               "1yjp.cif",
               "1yjp.fa",
               "1yjp-sf.cif"],
      }
  for pdb_id in sorted(expected.keys()):
    for fn in expected[pdb_id]:
      if os.path.exists(fn):
        os.remove(fn)
    result = run_program(program_class=Program,
                         custom_process_arguments=custom_args_proc,
                         args=[pdb_id, "action=all", "mirror=pdbj"])
    fnames = [os.path.basename(fn) for fn in result[0]]
    assert fnames == expected[pdb_id], fnames
    for fn in fnames:
      assert os.path.getsize(fn) > 0, fn
    assert result[1] == [], result[1]

def exercise_get_link():
  r = []
  for ft in ['model_pdb', 'model_cif', 'sequence', 'sf', 'em_map']:
    r.append(get_link('rcsb', ft, '1ab2', emdb_number="1111"))
  # print (r)
  assert r == ['https://files.rcsb.org/download/1ab2.pdb.gz',
               'https://files.rcsb.org/download/1ab2.cif.gz',
               'https://www.rcsb.org/fasta/entry/1ab2',
               'https://files.rcsb.org/download/1ab2-sf.cif.gz',
               'https://files.rcsb.org/pub/emdb/structures/EMD-1111/map/emd_1111.map.gz'], r

  # assert r == ['https://files.rcsb.org/pub/pdb/data/structures/divided/pdb/ab/pdb1ab2.ent.gz',
  #              'https://files.rcsb.org/pub/pdb/data/structures/divided/mmCIF/ab/1ab2.cif.gz',
  #              'https://www.rcsb.org/fasta/entry/1ab2',
  #              'https://files.rcsb.org/download/1ab2-sf.cif.gz',
  #              'https://files.rcsb.org/pub/emdb/structures/EMD-1111/map/emd_1111.map.gz'], r

def exercise_get_link_mask():
  """
  Masks are not compressed and numbered from 1, there may be several of them.
  """
  r = get_link('rcsb', 'em_mask', '1ab2', emdb_number="1111")
  assert r == 'https://files.rcsb.org/pub/emdb/structures/EMD-1111/masks/emd_1111_msk_1.map', r
  r = get_link('rcsb', 'em_mask', '1ab2', emdb_number="1111", mask_number=2)
  assert r == 'https://files.rcsb.org/pub/emdb/structures/EMD-1111/masks/emd_1111_msk_2.map', r
  r = get_link('pdbe', 'em_mask', '1ab2', emdb_number="1111", mask_number=2)
  assert r == 'https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-1111/masks/emd_1111_msk_2.map', r
  for mirror in ['rcsb', 'pdbe', 'pdbj']:
    r = get_link(mirror, 'em_mask', '1ab2', emdb_number="1111", mask_number=3)
    assert r.endswith('/emdb/structures/EMD-1111/masks/emd_1111_msk_3.map'), r

if (__name__ == "__main__"):
  exercise_get_link()
  exercise_get_link_mask()
  if sys.version_info.major >= 3:
    exception_occured = False
    try:
      r = requests.get('https://search.rcsb.org/')
    except Exception:
      print("OK but exception.")
      exception_occured = True
    if not exception_occured and r.ok and len(r.text) > 100:
      try:
        exercise_1()
        exercise_2()
        exercise_3()
        exercise_4()
        exercise_5()
        exercise_6()
        exercise_7()
        exercise_8()
        print("OK")
      except URLError as e:
        # the check above passed, then a download server failed
        print("OK but skipped: %s: %s" % (type(e).__name__, e))
    else:
      print("OK but skipped.")
  print(format_cpu_times())
