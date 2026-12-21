
import os
import libtbx.load_env
from iotbx import pdb

#The test data, a trimmed version of PDB ID 4WB3, lists one chain with chain.id=D,
#with _entity_poly.type=="polydeoxyribonucleotide/polyribonucleotide hybrid".
#is_na() should report True for this chain.

filename=os.path.join(libtbx.env.dist_path("iotbx"),"regression/data/modified_residues.cif")
pdb_in=pdb.input(filename)

hierarchy=pdb_in.construct_hierarchy()

found_chain_d=False
for ichain,chain in enumerate(hierarchy.chains()):
  if chain.id=="D":
    assert chain.is_na()
    found_chain_d=True

assert found_chain_d

print("OK")
