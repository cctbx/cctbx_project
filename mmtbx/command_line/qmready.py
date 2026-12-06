"""Prepare a model for QM"""
# LIBTBX_SET_DISPATCHER_NAME phenix.qmready
# LIBTBX_SET_DISPATCHER_NAME mmtbx.qmready

from iotbx.cli_parser import run_program
from mmtbx.programs import qmready

if __name__ == "__main__":
  run_program(qmready.Program)
