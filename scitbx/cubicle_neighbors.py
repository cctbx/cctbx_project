from __future__ import absolute_import, division, print_function
import scitbx.array_family.flex # import dependency
import scitbx.stl.map # import dependency

import boost_adaptbx.boost.python as bp
ext = bp.import_ext("scitbx_cubicle_neighbors_ext")
from scitbx_cubicle_neighbors_ext import *

def __cubicles_max_memory_allocation_set():
  from libtbx.introspection import machine_memory_info
  m = machine_memory_info().memory_total()
  if (m is None): m = 1000000000
  m //= 2
  l = 2**(8*bp.c_sizeof("long"))-1 # C unsigned long: 4 bytes on Windows
  if (m > l): m = l
  cubicles_max_memory_allocation_set(number_of_bytes=m)
__cubicles_max_memory_allocation_set()
