"""reduce2 placement at thiols bound to metals (A4).
A thiol bound to a metal is taken as a thiolate: reduce2 does not build its
H. The verdict comes from metal-coordination proxies and from contacts within
the window of the cctbx covalent radii (S-M sum -0.55/+0.25 A), per H site:
compatible conformer, metal sites (alternate positions of one metal atom)
summed, the largest compared with the population the H site represents.
Unresolved sites keep the H and are reported; supplied H are kept with a
note; O-H on a metal keeps its H.
Models: 1BRF (Fe(Cys)4, no proxy), excerpts of 1IU5 (neutron Fe(Cys)4),
1R27 (MGD dithiolene on Mo), 7PRG (fucose OH on Ca), 3CP5 (heme His), 5DKA
(Zn(Cys)4, mcl proxies), the Zn-Cys model of tst_add_hydrogen_1 and cases
built from it, qrefine's Cu capping model (Cu 0.40 on SG 1.00) and 7YL8
(SF4 A 101 at Fe occupancy 0.88-0.93 and its four Cys).
A selenol bound to a metal is a selenolate by the same rule: 1AA6 Sec A 140
on Mo (Se-Mo 2.54 A).
"""
from __future__ import absolute_import, division, print_function
import os, itertools
import iotbx.pdb
import libtbx.load_env
from libtbx.utils import null_out
from iotbx.cli_parser import run_program
from mmtbx.programs import qmready, reduce2
from cctbx import geometry_restraints
from cctbx.geometry_restraints.linking_class import linking_class
from mmtbx.conformation_dependent_library import mcl

NOT_PLACED = 'Thiol H not placed: the S is bound to a metal, taken as thiolate'
UNRESOLVED = 'Thiol H placed at metal sites with unresolved protonation'
SUPPLIED = ('Supplied thiol H at metal sites: kept as supplied; thiols bound '
  'to metals are usually deprotonated')
PROXY = '; metal-coordination proxy'
NO_PROXY = '; no metal-coordination proxy'
SE_NOT_PLACED = ('Selenol H not placed: the Se is bound to a metal, taken as '
  'selenolate')
SE_UNRESOLVED = 'Selenol H placed at metal sites with unresolved protonation'
SE_SUPPLIED = ('Supplied selenol H at metal sites: kept as supplied; selenols '
  'bound to metals are usually deprotonated')

m_zn_fixture = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   12 ZN    ZN A 102     -44.322 -17.446   8.351  1.00 98.67          Zn
"""

m_zn_fixture_H = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     11  HG  CYS A  48     -42.903 -15.160   8.769  1.00101.00           H
TER
HETATM   12 ZN    ZN A 102     -44.322 -17.446   8.351  1.00 98.67          Zn
"""

m_zn_fixture_H_charge = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     11  HG  CYS A  48     -42.903 -15.160   8.769  1.00101.00           H
TER
HETATM   12 ZN    ZN A 102     -44.322 -17.446   8.351  1.00 98.67          Zn2+
"""

m_zn_fixture_D = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     11  DG  CYS A  48     -42.903 -15.160   8.769  1.00101.00           D
TER
HETATM   12 ZN    ZN A 102     -44.322 -17.446   8.351  1.00 98.67          Zn
"""

m_free_cys = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
"""

m_zn_occ0 = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   12 ZN    ZN A 102     -44.322 -17.446   8.351  0.00 98.67          Zn
"""

m_c2_sharedSG = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      5  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      6  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      7  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      8  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM      9  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     10  O  ACYS A  48     -40.407 -13.794   8.283  0.50104.56           O
ATOM     11  O  BCYS A  48     -40.107 -13.794   8.283  0.50104.56           O
TER
HETATM   12 ZN  A ZN A 102     -44.322 -17.446   8.351  0.50 98.67          Zn
"""

m_c2b_splitSG = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      7  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      8  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM      9  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     10  SG BCYS A  48     -43.707 -15.186   7.879  0.50101.00           S
ATOM     11  SG ACYS A  48     -43.803 -14.220   5.206  0.50101.00           S
TER
HETATM   12 ZN  B ZN A 102     -44.322 -17.446   8.351  0.50 98.67          Zn
"""

m_c3_altmetal = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   11 ZN  A ZN A 102     -44.322 -17.446   8.351  0.50 98.67          Zn
HETATM   12 ZN  B ZN A 102     -43.832 -17.469   8.329  0.50 98.67          Zn
"""

m_c3b_altmetal_low = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   11 ZN  A ZN A 102     -44.322 -17.446   8.351  0.30 98.67          Zn
HETATM   12 ZN  B ZN A 102     -43.832 -17.469   8.329  0.30 98.67          Zn
"""

m_c4_two_sites = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   11 ZN    ZN A 102     -44.322 -17.446   8.351  0.60 98.67          Zn
BREAK
HETATM   12 ZN    ZN A 103     -42.671 -13.976   9.607  0.40 98.67          Zn
"""

m_c4b_bridging = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   11 ZN    ZN A 102     -44.322 -17.446   8.351  1.00 98.67          Zn
BREAK
HETATM   12 ZN    ZN A 103     -42.671 -13.976   9.607  1.00 98.67          Zn
"""

m_c5_partial = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   11 ZN    ZN A 102     -44.322 -17.446   8.351  0.50 98.67          Zn
"""

m_c3_cell = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   11 ZN  A ZN A 102     -44.322 -17.446   8.351  0.50 98.67          Zn
HETATM   12 ZN  B ZN A 102     -43.832 -17.469   8.329  0.50 98.67          Zn
"""

m_c3_cell_shift = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   11 ZN  A ZN A 102     -44.322 -17.446   8.351  0.50 98.67          Zn
HETATM   12 ZN  B ZN A 102     -13.832 -17.469   8.329  0.50 98.67          Zn
"""

m_pop_sg_altloc = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB ACYS A  48     -42.835 -15.275   6.303  0.50105.79           C
ATOM      5  CB BCYS A  48     -42.835 -15.275   6.303  0.50105.79           C
ATOM      6  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      7  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      8  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM      9  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     10  SG BCYS A  48     -43.707 -15.186   7.879  0.30101.00           S
ATOM     11  SG ACYS A  48     -43.803 -14.220   5.206  0.50101.00           S
TER
HETATM   12 ZN  B ZN A 102     -44.322 -17.446   8.351  0.30 98.67          Zn
"""

m_pop_mixed = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C  ACYS A  48     -41.146 -13.719   7.305  0.40104.36           C
ATOM      3  C  BCYS A  48     -41.146 -13.719   7.305  0.60104.36           C
ATOM      4  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      5  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      6  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      7  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      8  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM      9  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     10  O  ACYS A  48     -40.407 -13.794   8.283  0.50104.56           O
ATOM     11  O  BCYS A  48     -40.107 -13.794   8.283  0.50104.56           O
TER
HETATM   12 ZN  A ZN A 102     -44.322 -17.446   8.351  0.50 98.67          Zn
"""

m_reviewer_cu = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      5  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      6  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      7  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      8  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM      9  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     10  O  ACYS A  48     -40.407 -13.794   8.283  0.50104.56           O
ATOM     11  O  BCYS A  48     -40.107 -13.794   8.283  0.50104.56           O
ATOM     11  HG ACYS A  48     -43.635 -14.066   8.303  0.50101.00           H
ATOM     17  HG BCYS A  48     -43.635 -14.066   8.303  0.50101.00           H
TER
HETATM   12 CU  ACU  A 102     -44.322 -17.446   8.351  0.50 98.67          Cu
"""

m_two_cb = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     11  HG  CYS A  48     -42.903 -15.160   8.769  1.00101.00           H
ATOM      1  N   ALA A  60     -41.769 -14.489   9.411  1.00 99.72           N
ATOM      2  CA  ALA A  60     -42.559 -13.347   8.961  1.00106.82           C
ATOM      3  C   ALA A  60     -42.354 -12.151   9.886  1.00104.36           C
ATOM      4  O   ALA A  60     -41.615 -12.226  10.864  1.00104.56           O
ATOM      5  CB  ALA A  60     -44.043 -13.707   8.884  1.00105.79           C
TER
HETATM   12 ZN    ZN A 102     -44.322 -17.446   8.351  1.00 98.67          Zn
"""

m_test_cu_cys_capping = """\
CRYST1   81.798   80.030   79.804  90.00  90.00  90.00 P 1
ATOM      1  N   CYS A  78      11.141  13.078  17.954  1.00  8.15           N
ATOM      2  CA  CYS A  78      10.932  12.280  19.167  1.00  8.14           C
ATOM      3  C   CYS A  78      12.067  11.265  19.234  1.00  7.84           C
ATOM      4  O   CYS A  78      12.293  10.604  18.236  1.00 10.09           O
ATOM      5  CB  CYS A  78       9.596  11.643  19.135  1.00  9.23           C
ATOM      6  SG  CYS A  78       9.430  10.394  20.434  1.00  9.81           S
ATOM      7  H   CYS A  78      10.663  12.707  17.133  0.00  8.15           H
ATOM      8  H2  CYS A  78      10.801  14.007  18.103  0.00  8.15           H
ATOM      9  HA  CYS A  78      10.991  12.924  20.044  0.00  8.14           H
ATOM     10  HB2 CYS A  78       8.830  12.403  19.291  0.00  9.23           H
ATOM     11  HB3 CYS A  78       9.453  11.155  18.172  0.00  9.23           H
ATOM     12  HC  CYS A  78      12.595  11.161  20.077  0.00  7.84           H
TER
HETATM   13 CU    CU A 201       7.545   9.241  20.314  0.40  8.15          CU
"""

m_cell_in = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   12 ZN    ZN A 102     -44.322 -17.446   8.351  1.00 98.67          Zn
"""

m_cell_across = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   12 ZN    ZN A 102     -14.322 -17.446   8.351  1.00 98.67          Zn
"""

m_cell_in_H = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     11  HG  CYS A  48     -42.903 -15.160   8.769  1.00101.00           H
TER
HETATM   12 ZN    ZN A 102     -44.322 -17.446   8.351  1.00 98.67          Zn
"""

m_cell_across_H = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   CYS A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  CYS A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   CYS A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   CYS A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  CYS A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  SG  CYS A  48     -43.707 -15.186   7.879  1.00101.00           S
ATOM      7  H   CYS A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  CYS A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 CYS A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 CYS A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     11  HG  CYS A  48     -42.903 -15.160   8.769  1.00101.00           H
TER
HETATM   12 ZN    ZN A 102     -14.322 -17.446   8.351  1.00 98.67          Zn
"""

m_ser_zn = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   SER A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  SER A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   SER A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   SER A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  SER A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  OG  SER A  48     -43.522 -15.205   7.544  1.00101.00           O
ATOM      7  H   SER A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  SER A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 SER A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 SER A  48     -42.916 -16.184   5.974  1.00105.79           H
TER
HETATM   11 ZN    ZN A 102     -44.049 -17.144   7.949  1.00 98.67          Zn
"""

m_ser_zn_H = """\
CRYST1  108.910  108.910  108.910  90.00  90.00  90.00 I 4 3 2
ATOM      1  N   SER A  48     -40.561 -16.057   6.830  1.00 99.72           N
ATOM      2  CA  SER A  48     -41.351 -14.915   6.380  1.00106.82           C
ATOM      3  C   SER A  48     -41.146 -13.719   7.305  1.00104.36           C
ATOM      4  O   SER A  48     -40.407 -13.794   8.283  1.00104.56           O
ATOM      5  CB  SER A  48     -42.835 -15.275   6.303  1.00105.79           C
ATOM      6  OG  SER A  48     -43.522 -15.205   7.544  1.00101.00           O
ATOM      7  H   SER A  48     -39.952 -15.857   7.403  1.00 99.72           H
ATOM      8  HA  SER A  48     -41.063 -14.664   5.488  1.00106.82           H
ATOM      9  HB2 SER A  48     -43.271 -14.661   5.692  1.00105.79           H
ATOM     10  HB3 SER A  48     -42.916 -16.184   5.974  1.00105.79           H
ATOM     11  HG  SER A  48     -42.994 -15.377   8.175  1.00101.00           H
TER
HETATM   11 ZN    ZN A 102     -44.049 -17.144   7.949  1.00 98.67          Zn
"""

m_1iu5 = """\
CRYST1   34.480   35.700   43.160  90.00  90.00  90.00 P 21 21 21
ATOM      1  N   CYS A   5      14.331   7.911   1.138  1.00  4.15           N
ATOM      2  CA  CYS A   5      13.021   8.503   0.833  1.00  4.50           C
ATOM      3  C   CYS A   5      13.207   9.669  -0.158  1.00  4.95           C
ATOM      4  O   CYS A   5      13.858  10.680   0.186  1.00  8.67           O
ATOM      5  CB  CYS A   5      12.385   8.988   2.143  1.00  4.59           C
ATOM      6  SG  CYS A   5      10.772   9.729   1.840  1.00  6.51           S
ATOM      7  N   CYS A   8      11.854  13.241   1.358  1.00  8.51           N
ATOM      8  CA  CYS A   8      12.426  14.022   2.466  1.00  8.94           C
ATOM      9  C   CYS A   8      13.876  13.819   2.759  1.00  8.17           C
ATOM     10  O   CYS A   8      14.488  14.593   3.548  1.00  9.59           O
ATOM     11  CB  CYS A   8      11.681  13.812   3.785  1.00  8.81           C
ATOM     12  SG  CYS A   8      11.963  12.199   4.522  1.00  7.43           S
ATOM     13  N   CYS A  38       7.520   6.230   5.674  1.00  5.25           N
ATOM     14  CA  CYS A  38       8.677   7.008   6.082  1.00  5.75           C
ATOM     15  C   CYS A  38       8.386   7.678   7.446  1.00  6.95           C
ATOM     16  O   CYS A  38       7.368   8.408   7.601  1.00  6.91           O
ATOM     17  CB  CYS A  38       8.980   8.088   5.026  1.00  6.35           C
ATOM     18  SG  CYS A  38      10.354   9.148   5.543  1.00  6.36           S
ATOM     19  N   CYS A  41       8.316  11.827   6.941  1.00  8.34           N
ATOM     20  CA  CYS A  41       7.339  12.556   6.088  1.00  7.62           C
ATOM     21  C   CYS A  41       6.017  11.843   5.805  1.00  6.70           C
ATOM     22  O   CYS A  41       5.097  12.468   5.288  1.00  9.85           O
ATOM     23  CB  CYS A  41       7.982  12.990   4.766  1.00  7.88           C
ATOM     24  SG  CYS A  41       8.255  11.623   3.570  1.00  7.33           S
TER
HETATM   25 FE    FE A 153      10.332  10.713   3.868  1.00  7.60          Fe
HETATM   26  O   HOH S   5      10.190  -6.130  14.704  1.00 25.46           O
HETATM   27  O   HOH S   8      23.096   1.685  -6.766  1.00 34.63           O
HETATM   28  O   HOH S  38      -0.491   0.571  -2.929  1.00 29.57           O
HETATM   29  O   HOH S  41       4.652   1.367  11.520  1.00 37.11           O
"""

m_1iu5_hd = """\
CRYST1   34.480   35.700   43.160  90.00  90.00  90.00 P 21 21 21
ATOM      1  N   CYS A   5      14.331   7.911   1.138  1.00  4.15           N
ATOM      2  CA  CYS A   5      13.021   8.503   0.833  1.00  4.50           C
ATOM      3  C   CYS A   5      13.207   9.669  -0.158  1.00  4.95           C
ATOM      4  O   CYS A   5      13.858  10.680   0.186  1.00  8.67           O
ATOM      5  CB  CYS A   5      12.385   8.988   2.143  1.00  4.59           C
ATOM      6  SG  CYS A   5      10.772   9.729   1.840  1.00  6.51           S
ATOM      7  HA  CYS A   5      12.442   7.825   0.427  1.00 28.61           H
ATOM      8  HB2 CYS A   5      12.277   8.236   2.756  1.00 13.62           H
ATOM      9  HB3 CYS A   5      12.971   9.658   2.541  1.00 12.57           H
ATOM     10  H  ACYS A   5      14.622   8.059   1.927  1.00 11.93           H
ATOM     11  D  BCYS A   5      14.622   8.059   1.927  0.00 19.82           D
ATOM     12  N   CYS A   8      11.854  13.241   1.358  1.00  8.51           N
ATOM     13  CA  CYS A   8      12.426  14.022   2.466  1.00  8.94           C
ATOM     14  C   CYS A   8      13.876  13.819   2.759  1.00  8.17           C
ATOM     15  O   CYS A   8      14.488  14.593   3.548  1.00  9.59           O
ATOM     16  CB  CYS A   8      11.681  13.812   3.785  1.00  8.81           C
ATOM     17  SG  CYS A   8      11.963  12.199   4.522  1.00  7.43           S
ATOM     18  HA  CYS A   8      12.325  14.968   2.236  1.00 14.60           H
ATOM     19  HB2 CYS A   8      11.979  14.490   4.425  1.00 18.28           H
ATOM     20  HB3 CYS A   8      10.740  13.919   3.602  1.00 17.72           H
ATOM     21  H  ACYS A   8      11.892  12.393   1.458  0.19 19.68           H
ATOM     22  D  BCYS A   8      11.892  12.393   1.458  0.81 14.24           D
ATOM     23  N   CYS A  38       7.520   6.230   5.674  1.00  5.25           N
ATOM     24  CA  CYS A  38       8.677   7.008   6.082  1.00  5.75           C
ATOM     25  C   CYS A  38       8.386   7.678   7.446  1.00  6.95           C
ATOM     26  O   CYS A  38       7.368   8.408   7.601  1.00  6.91           O
ATOM     27  CB  CYS A  38       8.980   8.088   5.026  1.00  6.35           C
ATOM     28  SG  CYS A  38      10.354   9.148   5.543  1.00  6.36           S
ATOM     29  HA  CYS A  38       9.472   6.433   6.179  1.00  8.82           H
ATOM     30  HB2 CYS A  38       9.235   7.653   4.194  1.00 12.30           H
ATOM     31  HB3 CYS A  38       8.195   8.653   4.897  1.00 22.70           H
ATOM     32  H  ACYS A  38       7.247   6.400   4.878  1.00  7.12           H
ATOM     33  D  BCYS A  38       7.247   6.400   4.878  0.00 21.39           D
ATOM     34  N   CYS A  41       8.316  11.827   6.941  1.00  8.34           N
ATOM     35  CA  CYS A  41       7.339  12.556   6.088  1.00  7.62           C
ATOM     36  C   CYS A  41       6.017  11.843   5.805  1.00  6.70           C
ATOM     37  O   CYS A  41       5.097  12.468   5.288  1.00  9.85           O
ATOM     38  CB  CYS A  41       7.982  12.990   4.766  1.00  7.88           C
ATOM     39  SG  CYS A  41       8.255  11.623   3.570  1.00  7.33           S
ATOM     40  HA  CYS A  41       7.100  13.389   6.559  1.00 11.16           H
ATOM     41  HB2 CYS A  41       7.385  13.621   4.338  1.00  7.08           H
ATOM     42  HB3 CYS A  41       8.834  13.428   4.958  1.00 18.04           H
ATOM     43  H  ACYS A  41       8.694  11.129   6.594  0.19 21.45           H
ATOM     44  D  BCYS A  41       8.694  11.129   6.594  0.81 21.04           D
TER
HETATM   45 FE    FE A 153      10.332  10.713   3.868  1.00  7.60          Fe
HETATM   46  O   HOH S   5      10.190  -6.130  14.704  1.00 25.46           O
HETATM   47  O   HOH S   8      23.096   1.685  -6.766  1.00 34.63           O
HETATM   48  O   HOH S  38      -0.491   0.571  -2.929  1.00 29.57           O
HETATM   49  O   HOH S  41       4.652   1.367  11.520  1.00 37.11           O
"""

m_1r27 = """\
CRYST1  127.401  298.300  296.853  90.00  90.00  90.00 I 2 2 2
HETATM    1 MO    MO A5803       9.547  96.738  82.493  1.00 49.89          MO
HETATM    2  C1' MGD A5801       3.471 108.980  77.923  1.00 20.92           C
HETATM    3  C10 MGD A5801       9.306 100.851  78.904  1.00 29.02           C
HETATM    4  C11 MGD A5801      10.101  99.601  78.464  1.00 30.49           C
HETATM    5  C12 MGD A5801      10.212  98.516  79.637  1.00 31.64           C
HETATM    6  C13 MGD A5801      11.295  97.741  79.797  1.00 32.31           C
HETATM    7  C14 MGD A5801      12.504  97.801  78.877  1.00 29.09           C
HETATM    8  C16 MGD A5801      14.870  98.279  78.914  1.00 26.27           C
HETATM    9  C17 MGD A5801      16.132  98.010  79.515  1.00 25.60           C
HETATM   10  C19 MGD A5801      17.168  98.619  77.353  1.00 26.82           C
HETATM   11  C2  MGD A5801      -0.777 108.939  76.648  1.00 21.67           C
HETATM   12  C2' MGD A5801       4.706 109.561  78.643  1.00 20.20           C
HETATM   13  C21 MGD A5801      14.818  98.703  77.561  1.00 26.32           C
HETATM   14  C23 MGD A5801      12.242  98.743  77.654  1.00 28.68           C
HETATM   15  C3' MGD A5801       5.903 108.819  77.933  1.00 21.34           C
HETATM   16  C4  MGD A5801       0.918 108.833  78.166  1.00 20.84           C
HETATM   17  C4' MGD A5801       5.262 107.496  77.365  1.00 21.08           C
HETATM   18  C5  MGD A5801       0.088 108.626  79.277  1.00 20.14           C
HETATM   19  C5' MGD A5801       5.592 106.239  78.158  1.00 20.54           C
HETATM   20  C6  MGD A5801      -1.342 108.571  79.048  1.00 21.69           C
HETATM   21  C8  MGD A5801       2.100 108.623  80.080  1.00 19.52           C
HETATM   22  N1  MGD A5801      -1.714 108.735  77.684  1.00 20.87           N
HETATM   23  N15 MGD A5801      13.667  98.229  79.727  1.00 24.91           N
HETATM   24  N18 MGD A5801      17.270  98.201  78.669  1.00 25.26           N
HETATM   25  N19 MGD A5801      18.329  98.765  76.635  1.00 27.39           N
HETATM   26  N2  MGD A5801      -1.302 109.072  75.378  1.00 18.55           N
HETATM   27  N20 MGD A5801      15.960  98.886  76.754  1.00 26.76           N
HETATM   28  N22 MGD A5801      13.568  98.964  76.925  1.00 25.89           N
HETATM   29  N3  MGD A5801       0.575 108.999  76.834  1.00 18.94           N
HETATM   30  N7  MGD A5801       0.834 108.503  80.453  1.00 20.98           N
HETATM   31  N9  MGD A5801       2.239 108.829  78.691  1.00 20.36           N
HETATM   32  O11 MGD A5801      11.519  99.997  78.052  1.00 32.38           O
HETATM   33  O17 MGD A5801      16.333  97.629  80.718  1.00 28.02           O
HETATM   34  O1A MGD A5801       8.306 103.592  76.254  1.00 27.12           O
HETATM   35  O1B MGD A5801       7.561 105.683  80.388  1.00 27.62           O
HETATM   36  O2' MGD A5801       4.787 110.984  78.647  1.00 22.63           O
HETATM   37  O2A MGD A5801       6.647 102.191  77.656  1.00 26.24           O
HETATM   38  O2B MGD A5801       9.418 105.945  78.569  1.00 28.03           O
HETATM   39  O3' MGD A5801       6.537 109.611  76.908  1.00 22.98           O
HETATM   40  O3A MGD A5801       9.225 101.795  77.731  1.00 27.96           O
HETATM   41  O3B MGD A5801       8.273 103.838  78.801  1.00 27.14           O
HETATM   42  O4' MGD A5801       3.865 107.616  77.728  1.00 20.83           O
HETATM   43  O5' MGD A5801       6.982 105.796  77.873  1.00 23.58           O
HETATM   44  O6  MGD A5801      -2.262 108.387  79.905  1.00 21.16           O
HETATM   45  PA  MGD A5801       7.994 102.838  77.519  1.00 25.63           P
HETATM   46  PB  MGD A5801       8.084 105.409  79.006  1.00 26.05           P
HETATM   47  S12 MGD A5801       8.844  98.324  80.767  1.00 37.47           S
HETATM   48  S13 MGD A5801      11.458  96.598  81.036  1.00 30.12           S
HETATM   49  C1' MGD A5802      22.358  94.710  89.556  1.00 31.07           C
HETATM   50  C10 MGD A5802      13.342  96.747  86.517  1.00 25.28           C
HETATM   51  C11 MGD A5802      11.935  97.154  86.802  1.00 26.91           C
HETATM   52  C12 MGD A5802      11.009  97.249  85.525  1.00 27.77           C
HETATM   53  C13 MGD A5802      10.161  98.325  85.365  1.00 28.18           C
HETATM   54  C14 MGD A5802      10.219  99.469  86.450  1.00 27.62           C
HETATM   55  C16 MGD A5802      11.635 101.502  86.867  1.00 25.18           C
HETATM   56  C17 MGD A5802      12.172 102.734  86.436  1.00 23.09           C
HETATM   57  C19 MGD A5802      12.313 103.373  88.838  1.00 24.91           C
HETATM   58  C2  MGD A5802      23.006  90.459  89.231  1.00 23.17           C
HETATM   59  C2' MGD A5802      22.359  96.237  89.462  1.00 32.13           C
HETATM   60  C21 MGD A5802      11.473 101.296  88.273  1.00 24.29           C
HETATM   61  C23 MGD A5802      10.705  98.988  87.821  1.00 26.78           C
HETATM   62  C3' MGD A5802      20.855  96.642  89.352  1.00 33.46           C
HETATM   63  C4  MGD A5802      22.871  92.551  88.371  1.00 24.47           C
HETATM   64  C4' MGD A5802      20.052  95.334  89.685  1.00 29.56           C
HETATM   65  C5  MGD A5802      23.176  92.205  87.063  1.00 25.13           C
HETATM   66  C5' MGD A5802      19.294  94.791  88.516  1.00 33.47           C
HETATM   67  C6  MGD A5802      23.438  90.798  86.796  1.00 25.13           C
HETATM   68  C8  MGD A5802      22.876  94.356  87.028  1.00 24.68           C
HETATM   69  N1  MGD A5802      23.335  89.963  87.949  1.00 23.43           N
HETATM   70  N15 MGD A5802      11.308 100.409  85.901  1.00 25.90           N
HETATM   71  N18 MGD A5802      12.502 103.653  87.490  1.00 25.68           N
HETATM   72  N19 MGD A5802      12.676 104.308  89.757  1.00 26.94           N
HETATM   73  N2  MGD A5802      22.934  89.546  90.262  1.00 21.03           N
HETATM   74  N20 MGD A5802      11.798 102.207  89.273  1.00 24.05           N
HETATM   75  N22 MGD A5802      10.993 100.095  88.759  1.00 27.43           N
HETATM   76  N3  MGD A5802      22.764  91.761  89.495  1.00 22.78           N
HETATM   77  N7  MGD A5802      23.174  93.336  86.226  1.00 25.48           N
HETATM   78  N9  MGD A5802      22.681  93.938  88.360  1.00 27.19           N
HETATM   79  O11 MGD A5802      12.031  98.469  87.498  1.00 25.72           O
HETATM   80  O17 MGD A5802      12.398 103.085  85.238  1.00 24.87           O
HETATM   81  O1A MGD A5802      15.555  96.336  89.590  1.00 22.47           O
HETATM   82  O1B MGD A5802      18.198  95.723  85.768  1.00 32.08           O
HETATM   83  O2' MGD A5802      23.029  96.853  90.564  1.00 36.20           O
HETATM   84  O2A MGD A5802      14.132  94.499  88.486  1.00 25.24           O
HETATM   85  O2B MGD A5802      17.312  97.721  87.139  1.00 24.51           O
HETATM   86  O3' MGD A5802      20.514  97.779  90.159  1.00 36.76           O
HETATM   87  O3A MGD A5802      14.102  96.962  87.750  1.00 23.51           O
HETATM   88  O3B MGD A5802      16.054  95.619  87.175  1.00 27.03           O
HETATM   89  O4' MGD A5802      21.046  94.317  89.920  1.00 30.73           O
HETATM   90  O5' MGD A5802      18.192  95.727  88.345  1.00 28.32           O
HETATM   91  O6  MGD A5802      23.739  90.262  85.687  1.00 27.02           O
HETATM   92  PA  MGD A5802      14.937  95.753  88.379  1.00 21.95           P
HETATM   93  PB  MGD A5802      17.519  96.239  86.985  1.00 26.02           P
HETATM   94  S12 MGD A5802      11.102  95.913  84.349  1.00 30.03           S
HETATM   95  S13 MGD A5802       9.092  98.499  84.073  1.00 33.34           S
"""

m_7prg = """\
CRYST1   52.900   73.870   55.003  90.00  94.58  90.00 P 1 21 1
ATOM      1  N   ASN A  21      32.119  20.515  53.277  1.00 11.27           N
ATOM      2  CA  ASN A  21      31.916  21.253  54.508  1.00 11.28           C
ATOM      3  C   ASN A  21      31.317  20.327  55.563  1.00 12.41           C
ATOM      4  O   ASN A  21      30.166  20.510  55.948  1.00 13.56           O
ATOM      5  CB  ASN A  21      31.001  22.468  54.351  1.00 12.02           C
ATOM      6  CG  ASN A  21      31.628  23.599  53.524  1.00 12.72           C
ATOM      7  OD1 ASN A  21      32.400  24.418  54.007  1.00 14.22           O
ATOM      8  ND2 ASN A  21      31.253  23.640  52.268  1.00 17.28           N
ATOM      9  N   GLU A  95      22.924  17.094  52.603  1.00 15.51           N
ATOM     10  CA  GLU A  95      22.949  16.979  54.060  1.00 11.34           C
ATOM     11  C   GLU A  95      23.246  15.543  54.492  1.00 13.20           C
ATOM     12  O   GLU A  95      22.497  14.625  54.170  1.00 13.18           O
ATOM     13  CB  GLU A  95      21.630  17.457  54.646  1.00  9.87           C
ATOM     14  CG  GLU A  95      21.556  17.380  56.166  1.00 14.98           C
ATOM     15  CD  GLU A  95      22.683  18.064  56.853  1.00 17.67           C
ATOM     16  OE1 GLU A  95      22.940  19.233  56.541  1.00 16.81           O
ATOM     17  OE2 GLU A  95      23.348  17.425  57.702  1.00 15.59           O
ATOM     18  N   ASP A  99      22.049  18.680  61.261  1.00 16.76           N
ATOM     19  CA  ASP A  99      21.978  20.115  61.480  1.00 14.41           C
ATOM     20  C   ASP A  99      21.317  20.878  60.319  1.00 17.31           C
ATOM     21  O   ASP A  99      21.015  22.066  60.468  1.00 17.75           O
ATOM     22  CB  ASP A  99      23.371  20.687  61.785  1.00 21.61           C
ATOM     23  CG  ASP A  99      24.320  20.651  60.599  1.00 21.79           C
ATOM     24  OD1 ASP A  99      24.052  19.932  59.642  1.00 16.80           O
ATOM     25  OD2 ASP A  99      25.364  21.297  60.670  1.00 16.89           O
ATOM     26  N   ASP A 101      22.362  22.111  57.488  1.00 19.68           N
ATOM     27  CA  ASP A 101      23.010  23.234  56.791  1.00 15.52           C
ATOM     28  C   ASP A 101      23.118  22.977  55.281  1.00 19.73           C
ATOM     29  O   ASP A 101      23.294  23.927  54.520  1.00 15.79           O
ATOM     30  CB  ASP A 101      24.377  23.612  57.413  1.00 13.41           C
ATOM     31  CG  ASP A 101      25.417  22.500  57.391  1.00 10.61           C
ATOM     32  OD1 ASP A 101      25.104  21.342  57.003  1.00 13.37           O
ATOM     33  OD2 ASP A 101      26.552  22.826  57.774  1.00 14.83           O
ATOM     34  N   ASN A 103      25.248  21.969  53.265  1.00 14.96           N
ATOM     35  CA  ASN A 103      26.469  22.363  52.592  1.00 11.94           C
ATOM     36  C   ASN A 103      27.540  21.269  52.645  1.00 14.17           C
ATOM     37  O   ASN A 103      28.699  21.518  52.343  1.00 12.33           O
ATOM     38  CB  ASN A 103      27.003  23.643  53.240  1.00 13.00           C
ATOM     39  CG  ASN A 103      27.607  23.386  54.617  1.00 16.25           C
ATOM     40  OD1 ASN A 103      27.597  22.268  55.102  1.00 15.19           O
ATOM     41  ND2 ASN A 103      28.145  24.394  55.224  1.00 16.14           N
ATOM     42  N   ASP A 104      27.179  20.071  53.066  1.00 14.09           N
ATOM     43  CA  ASP A 104      28.190  19.107  53.439  1.00 12.05           C
ATOM     44  C   ASP A 104      28.983  18.669  52.223  1.00 11.65           C
ATOM     45  O   ASP A 104      30.216  18.554  52.282  1.00 12.49           O
ATOM     46  CB  ASP A 104      27.518  17.942  54.163  1.00 12.29           C
ATOM     47  CG  ASP A 104      26.834  18.398  55.472  1.00 12.48           C
ATOM     48  OD1 ASP A 104      27.363  19.322  56.161  1.00 15.88           O
ATOM     49  OD2 ASP A 104      25.759  17.851  55.748  1.00 12.48           O
TER
ATOM     50  N   GLY B 114      31.365  25.232  56.738  1.00 16.78           N
ATOM     51  CA  GLY B 114      31.585  24.498  57.962  1.00 17.57           C
ATOM     52  C   GLY B 114      30.686  23.303  58.135  1.00 18.46           C
ATOM     53  O   GLY B 114      29.634  23.118  57.479  1.00 15.73           O
ATOM     54  OXT GLY B 114      31.046  22.486  58.995  1.00 19.44           O
TER
HETATM   55 CA    CA A 201      25.177  19.096  57.681  1.00 15.05          CA
HETATM   56 CA    CA A 202      28.204  21.197  57.073  1.00 13.66          CA
HETATM   57  C1  FUC A 203      28.806  17.074  59.972  1.00 13.89           C
HETATM   58  C2  FUC A 203      27.962  18.021  59.116  1.00 11.73           C
HETATM   59  C3  FUC A 203      27.746  19.309  59.807  1.00 14.66           C
HETATM   60  C4  FUC A 203      29.025  19.990  60.179  1.00 15.20           C
HETATM   61  C5  FUC A 203      29.912  19.006  60.970  1.00 14.32           C
HETATM   62  C6  FUC A 203      31.307  19.533  61.159  1.00 14.25           C
HETATM   63  O1  FUC A 203      28.177  16.809  61.181  1.00 18.99           O
HETATM   64  O2  FUC A 203      26.677  17.445  58.898  1.00 12.84           O
HETATM   65  O3  FUC A 203      26.909  20.162  58.970  1.00 15.03           O
HETATM   66  O4  FUC A 203      29.631  20.343  58.941  1.00 13.21           O
HETATM   67  O5  FUC A 203      30.071  17.728  60.293  1.00 14.70           O
"""

m_3cp5 = """\
CRYST1   39.592   32.644   42.064  90.00  94.56  90.00 P 1 21 1
ATOM      1  N   HIS A  49       4.319  22.964  32.442  1.00  8.73           N
ATOM      2  CA  HIS A  49       4.370  22.316  31.150  1.00  8.36           C
ATOM      3  C   HIS A  49       3.419  22.958  30.149  1.00  8.68           C
ATOM      4  O   HIS A  49       2.300  23.307  30.535  1.00 12.86           O
ATOM      5  CB  HIS A  49       3.992  20.845  31.273  1.00  7.86           C
ATOM      6  CG  HIS A  49       4.911  19.895  31.969  1.00  7.38           C
ATOM      7  ND1 HIS A  49       6.038  19.347  31.377  1.00  7.80           N
ATOM      8  CD2 HIS A  49       4.828  19.352  33.228  1.00  7.93           C
ATOM      9  CE1 HIS A  49       6.623  18.515  32.267  1.00  8.80           C
ATOM     10  NE2 HIS A  49       5.908  18.517  33.403  1.00  7.14           N
TER
HETATM   11  NB  HEC A 202       4.288  16.965  35.080  1.00  7.32           N
HETATM   12  ND  HEC A 202       8.192  17.770  34.815  1.00  8.27           N
HETATM   13  C1A HEC A 202       7.746  15.292  33.267  1.00  7.66           C
HETATM   14  C1B HEC A 202       3.620  16.065  34.272  1.00  7.10           C
HETATM   15  C1C HEC A 202       4.813  19.244  36.905  1.00  7.58           C
HETATM   16  C1D HEC A 202       8.804  18.917  35.307  1.00  8.63           C
HETATM   17  C2A HEC A 202       7.488  14.082  32.525  1.00  7.06           C
HETATM   18  C2B HEC A 202       2.213  16.119  34.571  1.00  7.86           C
HETATM   19  C2C HEC A 202       5.037  20.447  37.681  1.00  9.35           C
HETATM   20  C2D HEC A 202      10.220  18.902  34.934  1.00  7.92           C
HETATM   21  C3A HEC A 202       6.165  13.872  32.487  1.00  6.76           C
HETATM   22  C3B HEC A 202       2.014  17.045  35.553  1.00  6.72           C
HETATM   23  C3C HEC A 202       6.308  20.829  37.482  1.00  9.05           C
HETATM   24  C3D HEC A 202      10.446  17.726  34.337  1.00  7.84           C
HETATM   25  C4A HEC A 202       5.575  14.941  33.281  1.00  6.59           C
HETATM   26  C4B HEC A 202       3.328  17.570  35.865  1.00  6.32           C
HETATM   27  C4C HEC A 202       6.873  19.897  36.534  1.00  8.40           C
HETATM   28  C4D HEC A 202       9.164  17.066  34.193  1.00  8.59           C
HETATM   29  CAA HEC A 202       8.527  13.260  31.725  1.00  8.18           C
HETATM   30  CAB HEC A 202       0.716  17.348  36.328  1.00  7.94           C
HETATM   31  CAC HEC A 202       6.994  22.171  37.879  1.00  9.45           C
HETATM   32  CAD HEC A 202      11.773  17.108  33.859  1.00  9.08           C
HETATM   33  CBA HEC A 202       8.650  13.701  30.265  1.00  7.98           C
HETATM   34  CBB HEC A 202       0.152  16.225  36.976  1.00  9.00           C
HETATM   35  CBC HEC A 202       6.993  22.408  39.281  1.00 12.15           C
HETATM   36  CBD HEC A 202      12.355  16.202  34.972  1.00  9.79           C
HETATM   37  CGA HEC A 202       9.483  12.763  29.424  1.00  9.63           C
HETATM   38  CGD HEC A 202      12.662  17.040  36.192  1.00  9.60           C
HETATM   39  CHA HEC A 202       8.978  15.876  33.524  1.00  7.63           C
HETATM   40  CHB HEC A 202       4.201  15.060  33.485  1.00  6.66           C
HETATM   41  CHC HEC A 202       3.602  18.589  36.769  1.00  7.17           C
HETATM   42  CHD HEC A 202       8.181  19.906  36.032  1.00  8.14           C
HETATM   43  CMA HEC A 202       5.388  12.737  31.784  1.00  8.64           C
HETATM   44  CMB HEC A 202       1.169  15.249  33.827  1.00  9.84           C
HETATM   45  CMC HEC A 202       3.902  21.209  38.353  1.00  9.16           C
HETATM   46  CMD HEC A 202      11.174  20.054  35.352  1.00  9.36           C
HETATM   47  NA  HEC A 202       6.539  15.807  33.745  1.00  8.23           N
HETATM   48  NC  HEC A 202       5.970  18.877  36.219  1.00  7.11           N
HETATM   49  O1A HEC A 202       9.843  13.176  28.273  1.00 10.99           O
HETATM   50  O1D HEC A 202      12.063  16.791  37.278  1.00 10.88           O
HETATM   51  O2A HEC A 202       9.736  11.609  29.861  1.00  9.59           O
HETATM   52  O2D HEC A 202      13.523  17.981  36.007  1.00 11.49           O
HETATM   53 FE   HEC A 202       6.253  17.322  34.997  1.00  7.67          FE
"""

m_5dka = """\
CRYST1   51.670   52.320   73.970  90.00  90.00  90.00 P 21 21 21
ATOM      1  N   CYS A  37      13.716  -7.070 -14.788  1.00 25.98           N
ATOM      2  CA  CYS A  37      14.875  -6.645 -14.030  1.00 25.34           C
ATOM      3  C   CYS A  37      16.015  -6.212 -14.852  1.00 26.83           C
ATOM      4  O   CYS A  37      16.371  -6.883 -15.784  1.00 26.01           O
ATOM      5  CB  CYS A  37      15.357  -7.814 -13.208  1.00 24.33           C
ATOM      6  SG  CYS A  37      16.980  -7.675 -12.321  1.00 23.08           S
ATOM      7  N   CYS A  40      19.150  -9.167 -14.614  1.00 26.30           N
ATOM      8  CA  CYS A  40      18.882 -10.540 -15.191  1.00 26.06           C
ATOM      9  C   CYS A  40      17.924 -10.608 -16.372  1.00 27.13           C
ATOM     10  O   CYS A  40      17.998 -11.592 -17.130  1.00 28.18           O
ATOM     11  CB  CYS A  40      18.438 -11.501 -14.108  1.00 25.12           C
ATOM     12  SG  CYS A  40      16.813 -11.254 -13.488  1.00 23.35           S
ATOM     13  N   CYS A  57      15.457  -7.251  -9.266  1.00 17.69           N
ATOM     14  CA  CYS A  57      15.154  -8.283  -8.251  1.00 18.10           C
ATOM     15  C   CYS A  57      15.957  -8.037  -6.964  1.00 18.05           C
ATOM     16  O   CYS A  57      17.152  -7.733  -7.019  1.00 17.33           O
ATOM     17  CB  CYS A  57      15.544  -9.701  -8.695  1.00 17.95           C
ATOM     18  SG  CYS A  57      14.869 -10.102 -10.366  1.00 18.14           S
ATOM     19  N   CYS A  60      19.209  -9.872  -7.148  1.00 19.11           N
ATOM     20  CA  CYS A  60      20.088  -9.344  -8.200  1.00 20.12           C
ATOM     21  C   CYS A  60      20.905  -8.103  -7.776  1.00 19.22           C
ATOM     22  O   CYS A  60      22.066  -7.998  -7.971  1.00 20.72           O
ATOM     23  CB  CYS A  60      19.291  -9.023  -9.465  1.00 20.51           C
ATOM     24  SG  CYS A  60      18.755 -10.541 -10.303  1.00 21.88           S
TER
HETATM   25 ZN    ZN A 301      16.905  -9.935 -11.633  1.00 19.20          ZN
"""

# 1AA6: Sec A 140 and the Mo of its active site (Se-Mo 2.54 A, no proxy)
m_1aa6_sec = """\
CRYST1  146.400  146.400   82.700  90.00  90.00  90.00 P 41 21 2
ATOM   1086  N   SEC A 140      85.657  38.047  28.232  1.00 47.65           N
ATOM   1087  CA  SEC A 140      84.611  37.715  29.202  1.00 47.80           C
ATOM   1088  CB  SEC A 140      84.753  36.266  29.631  1.00 47.70           C
ATOM   1089 SE   SEC A 140      83.466  35.104  29.018  1.00 20.00          SE
ATOM   1090  C   SEC A 140      85.021  38.548  30.381  1.00 48.78           C
ATOM   1091  O   SEC A 140      84.297  38.661  31.368  1.00 49.47           O
TER
HETATM 5564 MO   4MO A 803      81.460  36.208  27.915  1.00 28.69          MO
"""

# the same with the Mo moved along Se-Mo to 3.20 A, outside the Se-Mo window
# (2.19-2.99 A)
m_1aa6_sec_far = m_1aa6_sec.replace(
  '81.460  36.208  27.915', '80.941  36.494  27.629')
# and with the Mo at 3.75 A
m_1aa6_sec_far_375 = m_1aa6_sec.replace(
  '81.460  36.208  27.915', '80.506  36.733  27.391')

# 7YL8: SF4 A 101 (Fe occupancy 0.88-0.93) and its four Cys (SG 1.00)
m_7yl8_sf4 = """\
CRYST1   70.430   37.910   33.010  90.00 105.96  90.00 C 1 2 1
ATOM    212  N   CYS A  11      46.204  27.630   0.586  1.00 19.43           N
ATOM    213  CA  CYS A  11      46.899  28.371  -0.458  1.00 18.52           C
ATOM    214  C   CYS A  11      46.891  29.859  -0.143  1.00 22.77           C
ATOM    215  O   CYS A  11      45.855  30.408   0.235  1.00 23.86           O
ATOM    216  CB  CYS A  11      46.221  28.083  -1.801  1.00 18.29           C
ATOM    217  SG  CYS A  11      46.809  29.079  -3.193  1.00 20.34           S
ATOM    254  N   CYS A  14      50.338  32.827  -3.969  1.00 26.04           N
ATOM    255  CA  CYS A  14      51.682  33.350  -4.191  1.00 28.50           C
ATOM    256  C   CYS A  14      52.131  33.341  -5.646  1.00 34.23           C
ATOM    257  O   CYS A  14      53.109  34.022  -5.965  1.00 31.68           O
ATOM    258  CB  CYS A  14      52.691  32.575  -3.348  1.00 26.69           C
ATOM    259  SG  CYS A  14      53.159  30.979  -3.983  1.00 23.51           S
ATOM    284  N   CYS A  17      53.278  28.222  -8.343  1.00 20.19           N
ATOM    285  CA  CYS A  17      53.040  26.919  -8.966  1.00 20.95           C
ATOM    286  C   CYS A  17      52.661  27.043 -10.430  1.00 20.88           C
ATOM    287  O   CYS A  17      53.021  26.179 -11.237  1.00 20.52           O
ATOM    288  CB  CYS A  17      51.975  26.164  -8.188  1.00 16.84           C
ATOM    289  SG  CYS A  17      50.438  27.038  -7.920  1.00 18.60           S
ATOM    994  N   CYS A  61      56.011  24.956  -3.145  1.00 17.83           N
ATOM    995  CA  CYS A  61      54.869  25.647  -2.573  1.00 18.23           C
ATOM    996  C   CYS A  61      55.195  26.024  -1.125  1.00 18.22           C
ATOM    997  O   CYS A  61      55.474  25.136  -0.326  1.00 19.78           O
ATOM    998  CB  CYS A  61      53.652  24.741  -2.626  1.00 17.87           C
ATOM    999  SG  CYS A  61      52.209  25.436  -1.762  1.00 18.53           S
TER
HETATM 1375  S1  SF4 A 101      49.678  29.699  -5.347  1.00 19.44           S
HETATM 1376  S2  SF4 A 101      52.521  27.619  -4.828  0.94 16.93           S
HETATM 1377  S3  SF4 A 101      50.555  28.777  -2.052  0.91 18.00           S
HETATM 1378  S4  SF4 A 101      49.293  26.315  -4.236  0.94 16.83           S
HETATM 1379 FE1  SF4 A 101      51.158  26.908  -3.179  0.90 17.06          FE
HETATM 1380 FE2  SF4 A 101      48.981  28.449  -3.584  0.93 17.82          FE
HETATM 1381 FE3  SF4 A 101      50.440  27.558  -5.708  0.89 16.99          FE
HETATM 1382 FE4  SF4 A 101      51.473  29.469  -3.998  0.88 19.34          FE
END
"""

def run(model_text, prefix, extra_args=(), program_class=reduce2.Program):
  fn_in = prefix + ".pdb"
  fn_out = prefix + "_out.pdb"
  fn_desc = prefix + "_out.txt"
  with open(fn_in, "w") as f:
    f.write(model_text)
  for fn in (fn_out, fn_desc):
    if os.path.exists(fn): os.remove(fn)
  args = [fn_in, "output.filename=" + fn_out,
    "output.description_file_name=" + fn_desc, "overwrite=True"]
  run_program(program_class=program_class, logger=null_out(),
    args=args + list(extra_args))
  with open(fn_out) as f:
    model_out = f.read()
  with open(fn_desc) as f:
    return model_out, f.read()

def h_sites(model_text):
  '''{(name, altloc, resname, resseq)} of the H/D'''
  h = iotbx.pdb.input(source_info=None, lines=model_text).construct_hierarchy()
  return set((a.name.strip(), a.parent().altloc, a.parent().resname.strip(),
              a.parent().parent().resseq.strip())
             for a in h.atoms() if a.element.strip().upper() in ('H', 'D'))

def has(model_text, name, resseq, altloc=None):
  return any(n == name and r == resseq and (altloc is None or alt == altloc)
             for n, alt, rn, r in h_sites(model_text))

def section(desc, title):
  '''the lines of a report section of the description'''
  lines = desc.split('\n')
  if title not in desc: return []
  i = [k for k, l in enumerate(lines) if l.startswith(title)][0]
  out = []
  for l in lines[i+1:]:
    if not l.startswith('  ') or l.startswith('  Time'): break
    if l.startswith('  to drop it: '): break
    out.append(l)
  return out

def drop_hint(desc):
  '''the rebuild hint after the supplied-H list'''
  hints = [l[len('  to drop it: '):] for l in desc.split('\n')
           if l.startswith('  to drop it: ')]
  return hints[0] if len(hints) == 1 else hints

def without_hd(model_text):
  return '\n'.join(l for l in model_text.split('\n')
    if not (l.startswith(('ATOM', 'HETATM')) and l[76:78].strip() in ('H', 'D')))

def test_1brf():
  '''Fe(Cys)4, no proxy (mcl has no Fe(Cys)4 hook): no HG, listed; supplied
  HG kept, with the note; no metal-coordination proxy'''
  fn = libtbx.env.find_in_repositories(
    relative_path="mmtbx/regression/pdbs/Fe_1brf_snip_reduced.pdb",
    test=os.path.isfile)
  with open(fn) as f: model = without_hd(f.read())
  cys = ('5', '8', '38', '41')
  for approach in ('add', 'place'):
    out, desc = run(model, 'tst_reduce2_metal_thiol_1brf_' + approach,
      ['approach=' + approach])
    for r in cys: assert not has(out, 'HG', r), r
    listed = section(desc, NOT_PLACED)
    assert sorted(l.split()[3] for l in listed) == sorted(cys), listed
  # supplied: HG built without the Fe, then the Fe put back
  fe = [l for l in model.split('\n') if l[17:20] == ' FE']
  out, desc = run('\n'.join(l for l in model.split('\n') if l not in fe),
    'tst_reduce2_metal_thiol_1brf_nofe', ['approach=place'])
  supplied = '\n'.join([l for l in out.split('\n') if not l.startswith('END')]
    + fe)
  out, desc = run(supplied, 'tst_reduce2_metal_thiol_1brf_supplied',
    ['approach=add', 'keep_existing_H=True'])
  for r in cys: assert has(out, 'HG', r), r
  listed = section(desc, SUPPLIED)
  assert len(listed) == 4 and all(l.endswith(NO_PROXY) for l in listed), listed
  assert drop_hint(desc) == 'keep_existing_H=False', desc

def test_1iu5():
  '''second Fe(Cys)4 (neutron model, no H/D on SG): no HG; with its H/D kept
  and hd_and_h, the H/D-only altlocs are merged first, so the S's occupancy
  applies and no HG/DG is built'''
  out, desc = run(m_1iu5, 'tst_reduce2_metal_thiol_1iu5', ['approach=add'])
  for r in ('5', '8', '38', '41'): assert not has(out, 'HG', r), r
  assert len(section(desc, NOT_PLACED)) == 4, desc
  out, desc = run(m_1iu5_hd, 'tst_reduce2_metal_thiol_1iu5_hd',
    ['approach=add', 'keep_existing_H=True', 'neutron_option=hd_and_h'])
  for r in ('5', '8', '38', '41'):
    assert not has(out, 'HG', r) and not has(out, 'DG', r), r

def test_1r27_mgd():
  '''a ligand thiol on a metal: MGD S12/S13 on Mo, no H'''
  out, desc = run(m_1r27, 'tst_reduce2_metal_thiol_1r27', ['approach=add'])
  for r in ('5801', '5802'):
    assert not has(out, 'H12', r) and not has(out, 'H13', r), r
  assert len(section(desc, NOT_PLACED)) == 4, desc

def test_zn_supplied():
  '''supplied HG and DG at a Zn site with an mcl proxy are kept and listed
  with the note, the proxy and how to drop them: with add
  keep_existing_H=True, optimize and phenix.qmready'''
  out, desc = run(m_zn_fixture_H, 'tst_reduce2_metal_thiol_zn_h',
    ['approach=add', 'keep_existing_H=True'])
  assert has(out, 'HG', '48')
  listed = section(desc, SUPPLIED)
  assert len(listed) == 1 and listed[0].endswith(PROXY), listed
  assert drop_hint(desc) == 'keep_existing_H=False', desc
  out, desc = run(m_zn_fixture_D, 'tst_reduce2_metal_thiol_zn_d',
    ['approach=add', 'keep_existing_H=True', 'neutron_option=hd_and_h'])
  assert has(out, 'DG', '48'), out
  assert len(section(desc, SUPPLIED)) == 1, desc
  out, desc = run(m_zn_fixture_H, 'tst_reduce2_metal_thiol_zn_h_opt',
    ['approach=optimize'])
  assert has(out, 'HG', '48')
  listed = section(desc, SUPPLIED)
  assert len(listed) == 1 and listed[0].endswith(PROXY), listed
  assert drop_hint(desc) == 'approach=add keep_existing_H=False', desc
  out, desc = run(m_zn_fixture_D, 'tst_reduce2_metal_thiol_zn_d_opt',
    ['approach=optimize', 'neutron_option=hd_and_h'])
  assert has(out, 'DG', '48'), out
  assert len(section(desc, SUPPLIED)) == 1, desc
  # phenix.qmready keeps the input H (Zn with a formal charge for the charge
  # step)
  out, desc = run(m_zn_fixture_H_charge, 'tst_reduce2_metal_thiol_zn_qm',
    program_class=qmready.Program)
  assert len(section(desc, SUPPLIED)) == 1, desc
  assert drop_hint(desc) == 'keep_existing_H=False', desc
  # built H at the same site: not placed (as on HEAD)
  out, desc = run(m_zn_fixture, 'tst_reduce2_metal_thiol_zn', ['approach=add'])
  assert not has(out, 'HG', '48')

def test_free_cys():
  '''no metal: HG placed (passes on HEAD too)'''
  out, desc = run(m_free_cys, 'tst_reduce2_metal_thiol_free', ['approach=add'])
  assert has(out, 'HG', '48')
  assert NOT_PLACED not in desc and UNRESOLVED not in desc

def test_as():
  '''As(III) (ARS) in place of the Zn of m_zn_fixture, 2.39 A from SG: no HG,
  listed'''
  model = m_zn_fixture.replace(
    "HETATM   12 ZN    ZN A 102     -44.322 -17.446   8.351  1.00 98.67"
    "          Zn",
    "HETATM   12 AS   ARS A 102     -44.322 -17.446   8.351  1.00 98.67"
    "          As")
  assert "AS   ARS" in model
  out, desc = run(model, 'tst_reduce2_metal_thiol_as', ['approach=add'])
  assert not has(out, 'HG', '48'), out
  assert len(section(desc, NOT_PLACED)) == 1, desc

def test_linked_as():
  '''As (ARS) 2.15 A from SG, linked to it by automatic linking (Misc. bond):
  the link rule removes the HG that the thiol rule keeps, so it is listed
  neither as placed (As at occupancy 0.40) nor as a supplied HG kept'''
  zn = ("HETATM   12 ZN    ZN A 102     -44.322 -17.446   8.351  1.00 98.67"
    "          Zn")
  for base, occ, args, title in (
      (m_zn_fixture, "0.40", [], UNRESOLVED),
      (m_zn_fixture_H, "1.00", ["keep_existing_H=True"], SUPPLIED)):
    assert zn in base
    model = base.replace(zn,
      "HETATM   12 AS   ARS A 102     -44.260 -17.219   8.304  " + occ +
      " 98.67          As")
    out, desc = run(model, 'tst_reduce2_metal_thiol_linked_as',
      ['approach=add'] + args)
    assert not has(out, 'HG', '48'), out
    assert 'CYS A 48: HG on SG (Misc. bond)' in desc, desc
    assert len(section(desc, title)) == 0, desc

def test_occupancy_and_altlocs():
  '''constructed from the Zn-Cys model; per case the expected HG sites and
  report. On HEAD the HG sites of c2, c2b, c3 and c4b are the same (mcl
  proxies, valence count per conformer), but there is no report; c3b, c4,
  c5 and occupancy 0 lose their HG there. An HG kept at an unresolved site
  is turned at least 2.0 A from each Zn'''
  cases = [
    # blank SG; O split A/B 0.5; Zn in A 0.5: HG/A covered, HG/B no metal
    (m_c2_sharedSG, 'c2', [('A', False), ('B', True)], 1, 0),
    # SG split A/B 0.5; Zn in B 0.5 near SG B only
    (m_c2b_splitSG, 'c2b', [('B', False), ('A', True)], 1, 0),
    # one Zn site, alternates A/B 0.5 + 0.5 = 1.0
    (m_c3_altmetal, 'c3', [('', False)], 1, 0),
    # 0.3 + 0.3 = 0.6 < 1.0
    (m_c3b_altmetal_low, 'c3b', [('', True)], 0, 1),
    # two Zn sites 0.6 and 0.4: the largest, 0.6, < 1.0
    (m_c4_two_sites, 'c4', [('', True)], 0, 1),
    # bridging, two Zn at 1.0
    (m_c4b_bridging, 'c4b', [('', False)], 1, 0),
    # Zn 0.5 on SG 1.0
    (m_c5_partial, 'c5', [('', True)], 0, 1),
    # Zn at occupancy 0 does not count, nothing reported
    (m_zn_occ0, 'occ0', [('', True)], 0, 0),
    ]
  descs = {}
  for model, name, expected, n_not_placed, n_unresolved in cases:
    out, desc = run(model, 'tst_reduce2_metal_thiol_' + name, ['approach=add'])
    descs[name] = desc
    for altloc, present in expected:
      assert has(out, 'HG', '48', altloc) == present, (name, altloc, out)
    assert len(section(desc, NOT_PLACED)) == n_not_placed, (name, desc)
    assert len(section(desc, UNRESOLVED)) == n_unresolved, (name, desc)
    if n_unresolved > 0:
      hierarchy = iotbx.pdb.input(source_info=None, lines=out
        ).construct_hierarchy()
      zn = [a for a in hierarchy.atoms() if a.element.strip().upper() == 'ZN']
      for a in hierarchy.atoms():
        if a.name.strip() == 'HG':
          for z in zn:
            assert a.distance(z) >= 2.0, (name, a.distance(z))
  desc = descs['c4']
  assert ('SG occupancy 1.00 exceeds coordinating ZN occupancy 0.60. '
    'Protonation may differ between bound and unbound populations. HG was '
    'added using the default thiol state; review this site.') in desc, desc

def test_cu_capping():
  '''qrefine's Cu capping model: Cu 0.40 on SG 1.00, HG placed, unresolved'''
  out, desc = run(m_test_cu_cys_capping, 'tst_reduce2_metal_thiol_cu',
    ['approach=add'])
  assert has(out, 'HG', '78')
  listed = section(desc, UNRESOLVED)
  assert len(listed) == 1 and 'CU occupancy 0.40' in listed[0], listed

def test_7yl8_sf4_partial():
  '''7YL8 SF4 A 101, whose Fe (occupancy 0.88-0.93) are below their Cys:
  the four HG are kept and listed as unresolved, each turned at least 2.0 A
  from every Fe'''
  out, desc = run(m_7yl8_sf4, 'tst_reduce2_metal_thiol_7yl8', ['approach=add'])
  listed = section(desc, UNRESOLVED)
  assert len(listed) == 4, desc
  hierarchy = iotbx.pdb.input(source_info=None, lines=out).construct_hierarchy()
  fe = [a for a in hierarchy.atoms() if a.element.strip().upper() == 'FE']
  hg = [a for a in hierarchy.atoms() if a.name.strip() == 'HG']
  assert len(fe) == 4 and len(hg) == 4, (len(fe), len(hg))
  for a in hg:
    for f in fe:
      assert a.distance(f) >= 2.0, (a.parent().parent().resseq, a.distance(f))

def test_cell_boundary():
  '''the same S-Zn contact inside the model and across a cell face (asu
  proxy): the same decisions, for built and supplied H (on HEAD the built HG
  is removed in both, unreported; the supplied HG too)'''
  for model, name in ((m_cell_in, 'in'), (m_cell_across, 'across')):
    out, desc = run(model, 'tst_reduce2_metal_thiol_cell_' + name,
      ['approach=add'])
    assert not has(out, 'HG', '48'), name
    assert len(section(desc, NOT_PLACED)) == 1, (name, desc)
  for model, name in ((m_cell_in_H, 'in'), (m_cell_across_H, 'across')):
    out, desc = run(model, 'tst_reduce2_metal_thiol_cell_h_' + name,
      ['approach=add', 'keep_existing_H=True'])
    assert has(out, 'HG', '48'), name
    assert len(section(desc, SUPPLIED)) == 1, (name, desc)
  assert 'sym x-1,y,z' in desc, desc

_pop_sg_altloc = []
def pop_sg_altloc_added():
  """the approach=add run of m_pop_sg_altloc, shared by
  test_thiol_two_residues and test_population (read only)"""
  if not _pop_sg_altloc:
    _pop_sg_altloc.append(run(m_pop_sg_altloc,
      'tst_reduce2_metal_thiol_pop_alt', ['approach=add']))
  return _pop_sg_altloc[0]

def test_thiol_two_residues():
  '''an S bonded to the CB of two residues is not a thiol, even with an H and
  a metal in the window; altloc copies of one atom count once (c2b)'''
  from mmtbx.hydrogens import reduce_hydrogen
  import mmtbx.model
  def sites(bond):
    m = mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,
      lines=m_two_cb), log=null_out())
    m.process(make_restraints=True, pdb_interpretation_params=
      reduce_hydrogen.get_reduce_pdb_interpretation_params(False))
    if bond:
      cache = m.get_hierarchy().atom_selection_cache()
      i = cache.selection('resname CYS and name SG').iselection()[0]
      j = cache.selection('resname ALA and name CB').iselection()[0]
      m.get_restraints_manager().geometry.add_new_bond_restraints_in_place(
        proxies=[geometry_restraints.bond_simple_proxy(i_seqs=[i, j],
          distance_ideal=1.82, weight=1, origin_id=0)],
        sites_cart=m.get_sites_cart())
    return reduce_hydrogen.thiol_metal_sites(m).h_sites
  control = sites(False)
  assert [s.verdict for s in control] == ['thiolate'], control
  assert sites(True) == []
  out, desc = pop_sg_altloc_added()
  assert len(section(desc, NOT_PLACED)) == 1, desc

def test_metal_site_images():
  '''one metal site = images of one metal atom within 2.0 A, whatever the
  operator: c3 in a 30 A P1 cell, Zn B in the cell or translated by one cell
  (0.49 A from Zn A either way), gives a thiolate'''
  for model, name in ((m_c3_cell, 'in'), (m_c3_cell_shift, 'shift')):
    out, desc = run(model, 'tst_reduce2_metal_thiol_c3_' + name,
      ['approach=add'])
    assert not has(out, 'HG', '48'), name
    assert len(section(desc, NOT_PLACED)) == 1, (name, desc)
  assert 'sym x-1,y,z' in desc, desc

def test_metal_site_components():
  '''one Zn site with three alternates (0.34/0.33/0.33), each 2.40 A from
  SG, neighbours 1.80 A apart, the outer two 3.34 A: one connected
  component, coverage 1.0, thiolate, for every assignment of A/B/C to the
  three positions (a first-match grouping splits it for some)'''
  positions = ((-42.709, -17.041, 9.030), (-44.325, -17.456, 8.353),
               (-45.593, -16.595, 7.410))
  occ = {'A': 0.34, 'B': 0.33, 'C': 0.33}
  base = [l for l in m_zn_fixture.split('\n')
          if l and not l.startswith('HETATM')]
  for perm in itertools.permutations('ABC'):
    het = ['HETATM   %2d ZN  %s ZN A 102    %8.3f%8.3f%8.3f  %.2f 98.67'
           '          Zn' % (12 + k, alt, x, y, z, occ[alt])
           for k, (alt, (x, y, z)) in enumerate(sorted(zip(perm, positions)))]
    name = ''.join(perm)
    out, desc = run('\n'.join(base + het) + '\n',
      'tst_reduce2_metal_thiol_three_' + name, ['approach=place'])
    assert not has(out, 'HG', '48'), name
    assert len(section(desc, NOT_PLACED)) == 1, (name, desc)

def test_no_cell_symmetry():
  '''input without a cell: thiol_metal_sites() gets no crystal symmetry (not
  the working box) in add, place and optimize'''
  from mmtbx.hydrogens import reduce_hydrogen
  seen = []
  orig = reduce_hydrogen.thiol_metal_sites
  class spy(orig):
    def __init__(self, model, crystal_symmetry=None):
      seen.append(crystal_symmetry)
      orig.__init__(self, model, crystal_symmetry)
  no_cell = lambda t: '\n'.join(l for l in t.split('\n')
                                if not l.startswith('CRYST1'))
  reduce_hydrogen.thiol_metal_sites = spy
  try:
    for approach, model in (('add', m_zn_fixture), ('place', m_zn_fixture),
                            ('optimize', m_zn_fixture_H)):
      del seen[:]
      run(no_cell(model), 'tst_reduce2_metal_thiol_nocell_' + approach,
        ['approach=' + approach])
      assert seen and all(cs is None for cs in seen), (approach, seen)
  finally:
    reduce_hydrogen.thiol_metal_sites = orig

def test_population():
  '''the population an H site represents: an S in the H's altloc gives its
  own occupancy (SG/B 0.30 with CB/B 0.50: Zn/B 0.30 covers it); a blank S
  and an H in altloc A whose conformer-A heavy atoms differ (C/A 0.40, O/A
  0.50): unresolved'''
  out, desc = pop_sg_altloc_added()
  assert not has(out, 'HG', '48', 'B') and has(out, 'HG', '48', 'A'), out
  out, desc = run(m_pop_mixed, 'tst_reduce2_metal_thiol_pop_mixed',
    ['approach=add'])
  assert has(out, 'HG', '48', 'A'), out
  listed = section(desc, UNRESOLVED)
  assert len(listed) == 1 and ('heavy atoms of conformer A differ in '
    'occupancy') in listed[0], listed

def test_supplied_no_proxy():
  '''shared SG, supplied HG/A and HG/B, Cu/A without a proxy: HG/A listed
  with "no metal-coordination proxy", HG/B (no metal in B) not listed'''
  out, desc = run(m_reviewer_cu, 'tst_reduce2_metal_thiol_cu_a',
    ['approach=add', 'keep_existing_H=True'])
  assert has(out, 'HG', '48', 'A') and has(out, 'HG', '48', 'B'), out
  listed = section(desc, SUPPLIED)
  assert len(listed) == 1 and listed[0].endswith(NO_PROXY), listed
  assert 'HG ACYS' in listed[0], listed

def test_7prg_ca():
  '''fucose OH on Ca (geometric contacts, no proxy): all OH H kept (passes on
  HEAD too)'''
  out, desc = run(m_7prg, 'tst_reduce2_metal_thiol_7prg', ['approach=add'])
  for name in ('HO2', 'HO3', 'HO4'): assert has(out, name, '203'), name

def _inject_og_zn():
  '''mcl.update plus a metal-coordination proxy SER OG - ZN'''
  orig = mcl.update
  def update(grm, pdb_hierarchy, *args, **kwds):
    orig(grm, pdb_hierarchy, *args, **kwds)
    cache = pdb_hierarchy.atom_selection_cache()
    i = cache.selection('resname SER and name OG').iselection()
    j = cache.selection('resname ZN').iselection()
    if i.size() != 1 or j.size() != 1: return
    grm.add_new_bond_restraints_in_place(
      proxies=[geometry_restraints.bond_simple_proxy(
        i_seqs=[i[0], j[0]], distance_ideal=2.05, weight=400, slack=0,
        top_out=False, limit=1,
        origin_id=linking_class().get_origin_id('metal coordination'))],
      sites_cart=pdb_hierarchy.atoms().extract_xyz())
  return orig, update

def test_ser_og_coordination_proxy():
  '''Ser OG with a metal-coordination proxy to Zn: the OH H stays through
  the whole placement, built and supplied'''
  orig, update = _inject_og_zn()
  mcl.update = update
  try:
    out, desc = run(m_ser_zn, 'tst_reduce2_metal_thiol_ser', ['approach=add'])
    assert has(out, 'HG', '48'), out
    out, desc = run(m_ser_zn_H, 'tst_reduce2_metal_thiol_ser_h',
      ['approach=add', 'keep_existing_H=True'])
    assert has(out, 'HG', '48'), out
  finally:
    mcl.update = orig

def test_3cp5_heme_his():
  '''heme Fe - His NE2 ("Misc. bond"): HE2 still removed, with add and
  place (passes on HEAD too)'''
  for approach in ('add', 'place'):
    out, desc = run(m_3cp5, 'tst_reduce2_metal_thiol_3cp5_' + approach,
      ['approach=' + approach])
    assert not has(out, 'HE2', '49') and has(out, 'HD1', '49'), approach

def test_5dka_place():
  '''Zn(Cys)4 with mcl proxies: no HG, as on HEAD; new is the list'''
  out, desc = run(m_5dka, 'tst_reduce2_metal_thiol_5dka', ['approach=place'])
  for r in ('37', '40', '57', '60'): assert not has(out, 'HG', r), r
  assert len(section(desc, NOT_PLACED)) == 4, desc

def test_1aa6_selenolate():
  '''1AA6 Sec A 140 on Mo (2.54 A, no proxy): no HE, with add and place;
  the selenol section names the site, the thiol section is not used'''
  for approach in ('add', 'place'):
    out, desc = run(m_1aa6_sec, 'tst_reduce2_metal_thiol_1aa6_' + approach,
      ['approach=' + approach])
    assert not has(out, 'HE', '140'), (approach, out)
    assert section(desc, SE_NOT_PLACED) == ['  HE  SEC A 140  (SE   SEC A 140 '
      '- MO   4MO A 803 2.54 A (geometric))'], (approach, desc)
    assert NOT_PLACED not in desc and SE_UNRESOLVED not in desc, desc
    lines = desc.split('\n')
    assert ('Selenol Se bound to a metal, taken as selenolate: 1 H, 1 '
      'residue') in lines, desc
    assert "  Listed in full under '%s'." % SE_NOT_PLACED in lines, desc

def test_1aa6_selenol_far():
  '''the Mo at 3.20 A, outside the window: HE placed, no report, and turned
  off the Mo, at least 2.7 A from it (Movers.MetalRepulsionDistance; 2.16 A
  without the rule); the same with the Mo at 3.75 A, which HE can come within
  2.7 A of on its 1.44 A bond (2.43 A without the rule)'''
  for model, prefix in ((m_1aa6_sec_far, 'tst_reduce2_metal_thiol_1aa6_far'),
      (m_1aa6_sec_far_375, 'tst_reduce2_metal_thiol_1aa6_far_375')):
    out, desc = run(model, prefix, ['approach=add'])
    assert has(out, 'HE', '140'), out
    assert 'Selenol' not in desc and NOT_PLACED not in desc, desc
    h = iotbx.pdb.input(source_info=None, lines=out).construct_hierarchy()
    atoms = dict((a.name.strip(), a) for a in h.atoms())
    d = atoms['HE'].distance(atoms['MO'])
    assert d >= 2.7, (prefix, d)

def test_1aa6_supplied_he():
  '''a supplied HE on the Mo-bound Se is kept and listed, with add
  keep_existing_H=True and with optimize, as a supplied HG is'''
  mo = [l for l in m_1aa6_sec.split('\n') if l[17:20] == '4MO']
  out, desc = run('\n'.join(l for l in m_1aa6_sec.split('\n') if l not in mo),
    'tst_reduce2_metal_thiol_1aa6_nomo', ['approach=place'])
  assert has(out, 'HE', '140'), out
  supplied = '\n'.join([l for l in out.split('\n') if not l.startswith('END')]
    + mo)
  for args, hint in ((['approach=add', 'keep_existing_H=True'],
                      'keep_existing_H=False'),
                     (['approach=optimize'],
                      'approach=add keep_existing_H=False')):
    out, desc = run(supplied, 'tst_reduce2_metal_thiol_1aa6_supplied_' +
      args[0][len('approach='):], args)
    assert has(out, 'HE', '140'), (args, out)
    listed = section(desc, SE_SUPPLIED)
    assert len(listed) == 1 and listed[0].startswith('  HE  SEC A 140  (SE   '
      'SEC A 140 - MO   4MO A 803 2.54 A (geometric))') and \
      listed[0].endswith(NO_PROXY), (args, listed)
    assert drop_hint(desc) == hint, (args, desc)
    assert SE_NOT_PLACED not in desc and SUPPLIED not in desc, (args, desc)

def as_d(model_text, name, resseq):
  '''the H name of residue resseq renamed to D (name and element)'''
  out = []
  for l in model_text.split('\n'):
    if l.startswith(('ATOM', 'HETATM')) and l[12:16].strip() == name and \
       l[22:26].strip() == resseq:
      l = l[:12] + l[12:16].replace('H', 'D', 1) + l[16:76] + ' D' + l[78:]
    out.append(l)
  return '\n'.join(out)

def test_supplied_d_names():
  '''a supplied D at a metal site is listed under the name or names it has
  in the written model (the lists were made from the H-only working model:
  HE for DE, HG for DG): one D, and an H/D pair in two altloc groups'''
  mo = [l for l in m_1aa6_sec.split('\n') if l[17:20] == '4MO']
  out, desc = run('\n'.join(l for l in m_1aa6_sec.split('\n') if l not in mo),
    'tst_reduce2_metal_thiol_1aa6_nomo_d', ['approach=place'])
  supplied = as_d('\n'.join([l for l in out.split('\n')
    if not l.startswith('END')] + mo), 'HE', '140')
  assert ' DE  SEC A 140' in supplied, supplied
  for args in (['approach=add', 'keep_existing_H=True'], ['approach=optimize']):
    out, desc = run(supplied, 'tst_reduce2_metal_thiol_1aa6_supplied_d_' +
      args[0][len('approach='):], args + ['neutron_option=all_d'])
    assert has(out, 'DE', '140') and not has(out, 'HE', '140'), (args, out)
    listed = section(desc, SE_SUPPLIED)
    assert len(listed) == 1 and listed[0].startswith('  DE  SEC A 140  (SE   '
      'SEC A 140 - MO   4MO A 803 2.54 A (geometric))'), (args, listed)
  for args in (['approach=add', 'keep_existing_H=True'], ['approach=optimize']):
    prefix = 'tst_reduce2_metal_thiol_zn_d_names_' + args[0][len('approach='):]
    # all_d: one D
    out, desc = run(m_zn_fixture_D, prefix, args + ['neutron_option=all_d'])
    assert has(out, 'DG', '48') and not has(out, 'HG', '48'), (args, out)
    listed = section(desc, SUPPLIED)
    assert len(listed) == 1 and listed[0].startswith('  DG  CYS A  48  (SG  '
      'CYS A  48 - ZN ') and listed[0].endswith(PROXY), (args, listed)
    # hd_and_h: the exchangeable HG is written as an H/D pair, both listed
    out, desc = run(m_zn_fixture_D, prefix, args + ['neutron_option=hd_and_h'])
    assert has(out, 'HG', '48', 'A') and has(out, 'DG', '48', 'B'), (args, out)
    listed = section(desc, SUPPLIED)
    assert len(listed) == 1 and listed[0].startswith('  HG ACYS A  48 and '
      'DG BCYS A  48  (SG  CYS A  48 - ZN ') and listed[0].endswith(PROXY), \
      (args, listed)
    # H input, no neutron option: as before
    out, desc = run(m_zn_fixture_H, prefix, args)
    listed = section(desc, SUPPLIED)
    assert len(listed) == 1 and listed[0].startswith('  HG  CYS A  48  (SG  '
      'CYS A  48 - ZN '), (args, listed)

if __name__ == "__main__":
  test_1brf()
  test_1iu5()
  test_1r27_mgd()
  test_zn_supplied()
  test_free_cys()
  test_as()
  test_linked_as()
  test_occupancy_and_altlocs()
  test_cu_capping()
  test_7yl8_sf4_partial()
  test_cell_boundary()
  test_thiol_two_residues()
  test_metal_site_images()
  test_metal_site_components()
  test_no_cell_symmetry()
  test_population()
  test_supplied_no_proxy()
  test_7prg_ca()
  test_ser_og_coordination_proxy()
  test_3cp5_heme_his()
  test_5dka_place()
  test_1aa6_selenolate()
  test_1aa6_selenol_far()
  test_1aa6_supplied_he()
  test_supplied_d_names()
  print("OK")
