"""(phi,psi)2-Z score: validation of the (phi,psi) of consecutive residues"""
from __future__ import absolute_import, division, print_function

# LIBTBX_SET_DISPATCHER_NAME phenix.phi_psi_2_Z

from mmtbx.programs import pp2_z
from iotbx.cli_parser import run_program

if __name__ == "__main__":
  result = run_program(pp2_z.Program)
