"""
chain_comparison with unique_target_pdb_in: the reference model must choose
the unique query copy with and without test_unique_part_of_target_only.
"""
from io import StringIO
import iotbx.pdb
from mmtbx.validation import chain_comparison

def hierarchy(chains):
  lines=[]
  for chain_id,offset in chains:
    for i,resname in enumerate(["ALA","GLY","SER"]):
      lines.append("ATOM  %5d  CA  %3s %1s%4d    %8.3f   1.000   1.000"
        "  1.00 20.00           C" %(
        len(lines)+1,resname,chain_id,i+1,offset+3.8*i))
  return iotbx.pdb.input(source_info=None,lines=lines).construct_hierarchy()

def same_sequence(seq=None,unique_sequences=None,min_similarity=1.0,
    allow_extensions=False):
  """Stands in for seq_it_is_similar_to, which needs phenix.loop_lib.

  All chains here have the same sequence, so exact identity gives the same
  answer as the sequence similarity at the default min_similarity (0.99).
  """
  for s in unique_sequences:
    if seq==s:
      return s
  return None

def exercise_reference_in_trials():
  """Query copies A (x=0), C (x=10), B (x=100); targets B and A.

  The reference must select the query copy next to it, with
  test_unique_part_of_target_only False and True: target B with reference B
  and target A with reference A give 100% close. Controls: target B with
  reference A gives 0% (copy A is far from B).
  """
  for file_name,chains in (("tst_ccr_target_B.pdb",[("B",100)]),
      ("tst_ccr_target_A.pdb",[("A",0)]),
      ("tst_ccr_query.pdb",[("A",0),("C",10),("B",100)]),
      ("tst_ccr_reference_B.pdb",[("B",100)]),
      ("tst_ccr_reference_A.pdb",[("A",0)])):
    with open(file_name,"w") as f:
      f.write(hierarchy(chains).as_pdb_string())
  saved=chain_comparison.seq_it_is_similar_to
  chain_comparison.seq_it_is_similar_to=same_sequence
  try:
    for target,reference,expected in (
        ("tst_ccr_target_B.pdb","tst_ccr_reference_B.pdb",100),
        ("tst_ccr_target_A.pdb","tst_ccr_reference_A.pdb",100),
        ("tst_ccr_target_B.pdb","tst_ccr_reference_A.pdb",0)): # control
      for test_unique in (False,True):
        rv=chain_comparison.run(args=[target,
          "tst_ccr_query.pdb","unique_query_only=True",
          "unique_target_pdb_in=%s" %(reference),
          "test_unique_part_of_target_only=%s" %(test_unique),
          "use_crystal_symmetry=False"],out=StringIO())
        percent_close=rv.get_close_to_target_percent("close")
        label="%s %s test_unique_part_of_target_only=%s" %(
          target,reference,test_unique)
        print("%s: %.1f %% close" %(label,percent_close))
        assert percent_close==expected, \
          "%s: %.1f %% close, expected %s" %(label,percent_close,expected)
  finally:
    chain_comparison.seq_it_is_similar_to=saved

def exercise_reference_without_unique_query_only():
  """Target copies A and B, query at B, reference at A, default settings.

  Without unique_query_only the trials run without the reference, as they
  did before it was kept for the trials: the unique part of the target
  (copy B, next to the query) is found and all of it is matched.
  """
  for file_name,chains in (("tst_ccr_target_AB.pdb",[("A",0),("B",100)]),
      ("tst_ccr_query_B.pdb",[("B",100)]),
      ("tst_ccr_reference_A.pdb",[("A",0)])):
    with open(file_name,"w") as f:
      f.write(hierarchy(chains).as_pdb_string())
  saved=chain_comparison.seq_it_is_similar_to
  chain_comparison.seq_it_is_similar_to=same_sequence
  try:
    rv=chain_comparison.run(args=["tst_ccr_target_AB.pdb",
      "tst_ccr_query_B.pdb",
      "unique_target_pdb_in=tst_ccr_reference_A.pdb",
      "use_crystal_symmetry=False"],out=StringIO())
    percent_close=rv.get_close_to_target_percent("close")
    print("reference without unique_query_only: %.1f %% close" %(
      percent_close))
    assert percent_close==100, \
      "reference without unique_query_only: %.1f %% close, expected 100" %(
       percent_close)
  finally:
    chain_comparison.seq_it_is_similar_to=saved

if __name__=="__main__":
  exercise_reference_in_trials()
  exercise_reference_without_unique_query_only()
  print("OK")
