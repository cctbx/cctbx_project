from __future__ import absolute_import, division, print_function
from mmtbx.wwpdb import rcsb_web_services
import requests
import sys

def thorough_exercise():
  """
  This exercises all currently available options, so makes 64 requests.
  Took 20 minutes, therefore disabled from the general testing.
  """
  lysozyme = """KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL"""
  n_good = 0
  for po in [True, False]:
    for do in [True, False]:
      for sbr in [True, False]:
        for xro in [True, False]:
          for d_max in [None, 3.0]:
            for d_min in [None, 1.0]:
              print ("ARGUMENTS:", po, do, sbr, xro, d_max, d_min)
              homologs = rcsb_web_services.sequence_search(
                  lysozyme,
                  xray_only=xro,
                  d_max=d_max,
                  d_min=d_min,
                  protein_only=po,
                  data_only=do,
                  sort_by_resolution=sbr)
              if len(homologs) > 200:
                n_good += 1
                print ("GOOD:", n_good)
  print (n_good)
  assert n_good == 64

def exercise():
  # lysozyme = """KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL"""
  lysozyme = """KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSR"""
  homologs = rcsb_web_services.sequence_search(lysozyme, d_max=2.0)
  assert (len(homologs) > 500)
  report = rcsb_web_services.get_r_work_rfree_for_structures(['1ucs', '1yjp'])
  expected = [['1UCS', 0.133, 0.155], ['1YJP', 0.18086, 0.19014]]
  for item in report:
    assert item in expected, f"{item=} not in {expected=}"

  ligand_info = rcsb_web_services.get_ligand_info_for_structures(['1mru'])
  # print (ligand_info)
  reference_ligand_info = [
    ['1MRU', 'A', 'MG', 24.305, 'Mg', 'MAGNESIUM ION', '[Mg+2]'],
    ['1MRU', 'B', 'MG', 24.305, 'Mg', 'MAGNESIUM ION', '[Mg+2]'],
    ['1MRU', 'A', 'AGS', 523.247, 'C10 H16 N5 O12 P3 S', 'PHOSPHOTHIOPHOSPHORIC ACID-ADENYLATE ESTER',
        'c1nc(c2c(n1)n(cn2)C3C(C(C(O3)COP(=O)(O)OP(=O)(O)OP(=S)(O)O)O)O)N'],
    ['1MRU', 'B', 'AGS', 523.247, 'C10 H16 N5 O12 P3 S', 'PHOSPHOTHIOPHOSPHORIC ACID-ADENYLATE ESTER',
        'c1nc(c2c(n1)n(cn2)C3C(C(C(O3)COP(=O)(O)OP(=O)(O)OP(=S)(O)O)O)O)N']]
  for answer in reference_ligand_info:
    assert answer in ligand_info, "%s\n%s" % (answer, ligand_info)

def exercise_chemical_id_search():
  atp_binding = rcsb_web_services.chemical_id_search("ATP", protein_only=True)
  # print("len(atp_binding)", len(atp_binding), atp_binding) # 1389
  assert (len(atp_binding) > 1000), len(atp_binding)
  atp_binding = rcsb_web_services.chemical_id_search("ATP", xray_only=True, protein_only=True)
  # print("len(atp_binding)", len(atp_binding)) # 1389
  assert (len(atp_binding) > 1000), len(atp_binding)
  report = rcsb_web_services.get_high_resolution_for_structures(atp_binding)
  assert (len(report) == len(atp_binding)) and (len(report[0]) == 2), report
  # print (report)
  report = rcsb_web_services.get_high_resolution_and_residue_count_for_structures(atp_binding)
  assert (len(report) == len(atp_binding)) and (len(report[0]) == 3), report
  # print (report)

  hyp_search = rcsb_web_services.chemical_id_search("HYP", xray_only=False)
  # print("len(hyp_search)", len(hyp_search), hyp_search) # 383
  assert len(hyp_search) >= 383, len(hyp_search)
  hyp_search = rcsb_web_services.chemical_id_search("HYP", protein_only=True)
  # print("len(hyp_search)", len(hyp_search), hyp_search)
  assert len(hyp_search) >= 217, len(hyp_search)

def exercise_post_report_query_chunking():
  """ RCSB GraphQL caps `entries(entry_ids: [...])` at 1000 ids per request,
  so post_report_query_with_pdb_list must split larger payloads.  Drive the
  helper directly with a 1500-id list of synthetic codes (leading "0" — never
  assigned by the PDB) and seed one real id into each of the expected chunks.
  Both seeds must come back, proving every chunk was dispatched and merged.
  """
  query = """
  {{
    entries(entry_ids: {pdb_list} )
    {{
      rcsb_id
    }}
  }}"""
  fake = ['0%03X' % i for i in range(1498)]
  pdb_ids = list(fake)
  pdb_ids.insert(100,  '1ucs')   # lands inside the first 1000-id chunk
  pdb_ids.insert(1100, '8wcc')   # lands inside the second chunk
  assert len(pdb_ids) == 1500

  r_json = rcsb_web_services.post_report_query_with_pdb_list(query, pdb_ids)
  returned = {e['rcsb_id'].upper() for e in r_json['data']['entries']}
  assert '1UCS' in returned, returned
  assert '8WCC' in returned, returned

def exercise_2():
  fes_binding = rcsb_web_services.chemical_id_search(
      "FES",
      xray_only=False,
      # log=sys.stdout
      )
  assert len(fes_binding) > 765, len(fes_binding)
  # checking correct work when no results found
  di1_examples = rcsb_web_services.chemical_id_search(
      'Di2',
      data_only=True,
      sort_by_resolution=True,
      # log=sys.stdout,
      )
  assert len(di1_examples) == 0, len(di1_examples)

def exercise_3():
  # Direct test of post_query
  r = rcsb_web_services.post_query(xray_only=False)
  assert len(r) > 1, len(r)
  r = rcsb_web_services.post_query()
  assert len(r) > 1, len(r)
  r = rcsb_web_services.post_query(data_only=True)
  assert len(r) > 1, len(r)
  r = rcsb_web_services.post_query(d_max=1)
  assert len(r) > 1, len(r)
  r = rcsb_web_services.post_query(d_min=5)
  assert len(r) > 1, len(r)
  r = rcsb_web_services.post_query(sort_by_resolution=True)
  assert len(r) > 180000, len(r)
  r = rcsb_web_services.post_query(clashscore_range=(1,5))
  print('n clashscore filter:', len(r))
  assert len(r) > 80000, len(r)
  r = rcsb_web_services.post_query(rama_outliers_range=(1,2))
  print('n rama filter:', len(r))
  assert len(r) > 10000, len(r)
  r = rcsb_web_services.post_query(rota_outliers_range=(0,5))
  print('n rota filter:', len(r))
  assert len(r) > 130000, len(r)

def exercise_get_emdb_id():
  emdb_ids = rcsb_web_services.get_emdb_id_for_pdb_id('8wcc')
  assert emdb_ids == ['EMD-37438'], emdb_ids
  emdb_ids = rcsb_web_services.get_emdb_id_for_pdb_id('1yjp')
  assert emdb_ids == None, emdb_ids
  # EM structure without an associated EMDB id: emdb_ids field is null
  emdb_ids = rcsb_web_services.get_emdb_id_for_pdb_id('1uon')
  assert emdb_ids == None, emdb_ids
  # Integrative (IHM) structure: no exptl block at all, exptl field is null
  emdb_ids = rcsb_web_services.get_emdb_id_for_pdb_id('9a1n')
  assert emdb_ids == None, emdb_ids

def exercise_sequence_search():
  lysozyme = """KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSR"""
  r = rcsb_web_services.sequence_search(sequence=lysozyme)
  print(len(r))
  assert len(r) > 1200, len(r)
  # The PDB grows every week, so a filtered search is compared with the
  # unfiltered one instead of a fixed upper limit.
  n_all = len(r)
  r = rcsb_web_services.sequence_search(sequence=lysozyme, clashscore_range=(0,20))
  print(len(r))
  assert len(r) > 1100, len(r)
  assert len(r) < n_all, (len(r), n_all)
  r = rcsb_web_services.sequence_search(sequence=lysozyme, rama_outliers_range=(0,1))
  print(len(r))
  assert len(r) > 100, len(r)
  assert len(r) < n_all - 1000, (len(r), n_all)

def exercise_reference_chain_search():
  lysozyme = """KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSR"""
  r = rcsb_web_services.reference_chain_search(sequence=lysozyme, log=sys.stdout)
  # print(len(r))

  # This is not going to work at all:
  # probably because geometry filters are not applicable when we request
  # "return_type": "polymer_instance", instead of "polymer_entity" in sequence_search.
  r = rcsb_web_services.reference_chain_search(sequence=lysozyme, clashscore_range=(0,20), log=sys.stdout)
  # print(len(r))
  assert len(r) == 0, len(r)
  r = rcsb_web_services.reference_chain_search(sequence=lysozyme, d_max=2, log=sys.stdout)
  # print(len(r))
  assert len(r) == 0, len(r)

def exercise_similar_ligands_via_smiles():
  smiles = 'c1nc(c2c(n1)n(cn2)C3C(C(C(O3)COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O)O)N'
  print(f'setting SMILES to {smiles}')
  rc = rcsb_web_services.get_similar_ligands_via_smiles(smiles)
  # print(rc)
  assert len(rc) > 1
  assert 'score' in rc[0].keys()
  assert 'identifier' in rc[0].keys()

def exercise_post_query_server_error():
  """ A 5xx answer that is still there after the retries is a server failure,
  not an empty search result: post_query must raise instead of returning [].
  No network is used, Session.post is replaced by one that always answers 500.
  """
  class fake_retries(object):
    history = ()
  class fake_raw(object):
    retries = fake_retries()
  def post_500(self, url, **kwds):
    r = requests.Response()
    r.status_code = 500
    r.url = url
    r.raw = fake_raw()
    return r
  original_post = requests.Session.post
  requests.Session.post = post_500
  raised = False
  try:
    rcsb_web_services.post_query(xray_only=False)
  except requests.exceptions.HTTPError as e:
    raised = True
    assert e.response.status_code == 500, e.response.status_code
  finally:
    requests.Session.post = original_post
  assert raised

if (__name__ == "__main__"):
  # thorough_exercise()
  exercise_post_query_server_error()
  # check if internet and rcsb are available
  exception_occured = False
  try:
    r = requests.get('https://search.rcsb.org/')
  except Exception:
    print("OK but exception.")
    exception_occured = True
  if not exception_occured and r.ok and len(r.text) > 100:
    try:
      exercise()
      exercise_2()
      exercise_3()
      exercise_get_emdb_id()
      exercise_sequence_search()
      exercise_reference_chain_search()
      exercise_chemical_id_search()
      exercise_post_report_query_chunking()
      exercise_similar_ligands_via_smiles()
      print("OK")
    except requests.exceptions.RequestException as e:
      # RCSB passed the check above, then did not answer or sent no JSON
      print("OK but skipped: %s: %s" % (type(e).__name__, e))
  else:
    print("OK but skipped.")
