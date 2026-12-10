from __future__ import absolute_import, division, print_function

from libtbx.utils import null_out
from six.moves import cStringIO as StringIO
from mmtbx.secondary_structure.regularize_from_pdb import \
   replace_with_segments_from_pdb

def remove_blank(text):
  return text.replace(" ","").replace("\n","")

text="""
ATOM      1  CA  GLY U 111       6.802  13.378  -2.270  1.00 52.86           C
ATOM      2  CA  GLY U 112       4.244  15.964  -0.444  1.00 52.86           C
ATOM      3  CA  GLY U 113       1.213  15.704  -1.022  1.00 52.86           C
ATOM      4  CA  GLY U 114      -0.519  14.243  -3.109  1.00 52.86           C
ATOM      5  CA  GLY U 115      -2.874  13.497  -4.987  1.00 52.86           C
ATOM      6  CA  GLY U 116      -0.713  13.888  -7.199  1.00 52.86           C
ATOM      7  CA  GLY U 117       1.212  11.376  -6.966  1.00 52.86           C
ATOM      8  CA  GLY U 118      -1.819  10.012  -8.645  1.00 52.86           C
ATOM      9  CA  GLY U 119       0.375   9.344 -10.927  1.00 52.86           C
ATOM     10  CA  GLY U 120       2.317   5.692 -10.865  1.00 52.86           C
ATOM     11  CA  GLY U 121       4.732   3.967 -11.502  1.00 52.86           C
ATOM     12  CA  GLY U 122       8.166   5.698 -10.793  1.00 42.55           C
ATOM     13  CA  GLY U 123       6.434   6.101  -6.390  1.00 52.86           C
ATOM     14  CA  GLY U 124       9.700   6.022  -5.333  1.00 52.86           C
ATOM     15  CA  GLY U 125       8.739   8.281  -3.579  1.00 52.86           C
ATOM     16  CA  GLY U 126       6.548   8.326  -1.298  1.00 52.86           C
ATOM     17  CA  GLY U 127       4.110   9.670  -0.100  1.00 52.86           C
ATOM     18  CA  GLY U 128       3.406  11.974   2.546  1.00 52.86           C
ATOM     19  CA  GLY U 129       0.747  12.768   3.800  1.00 52.86           C
ATOM     20  CA  GLY U 130      -1.068  13.851   6.552  1.00 52.86           C
ATOM     21  CA  GLY U 131      -3.058  16.387   5.476  1.00 52.86           C
ATOM     22  CA  GLY U 132      -4.637  14.251   3.493  1.00 52.86           C
ATOM     23  CA  GLY U 133      -4.850  12.995   0.227  1.00 52.86           C
ATOM     24  CA  GLY U 134      -7.881  13.254  -1.451  1.00 52.86           C
ATOM     25  CA  GLY U 135     -10.306  12.656  -3.983  1.00 52.86           C
TER
END
"""
def tst_01():
  print("Regularizing allowing insertions...", end=' ')
  import iotbx.pdb
  from cctbx.array_family import flex
  hierarchy=iotbx.pdb.input(source_info='text',
       lines=flex.split_lines(text)).construct_hierarchy()
  r=replace_with_segments_from_pdb(args=[],pdb_hierarchy=hierarchy,
    out=null_out())

  expected_text="""
ID: 1 ChainID: 'U'  RMSD:  1.31 A  (n=22) Junction RMSD:  0.68 A (n=7)
Complete: True  Insertions/deletions: True
Input model start: 111  end: 135  length: 25
Replacement start: 111  end: 136  length: 26
"""
  f=StringIO()
  for rss in r.model_replacement_segment_summaries:
    rss.show_summary(out=f)

  found_text=f.getvalue()
  if remove_blank(found_text)!=remove_blank(expected_text):
    print("Expected: \n%s \nFound: \n%s" %(expected_text,found_text))
    raise AssertionError("FAILED")
  print("OK")

def tst_02():
  print("Regularizing not allowing insertions...", end=' ')
  import iotbx.pdb
  from cctbx.array_family import flex
  hierarchy=iotbx.pdb.input(source_info='text',
       lines=flex.split_lines(text)).construct_hierarchy()
  r=replace_with_segments_from_pdb(args=['alpha.allow_insertions=false'],
   pdb_hierarchy=hierarchy,
    out=null_out())

  expected_text="""
ID: 1 ChainID: 'U'  RMSD:  1.28 A  (n=25) Junction RMSD:  0.68 A (n=8)
Complete: True  Insertions/deletions: False
Input model start: 111  end: 135  length: 25
Replacement start: 111  end: 135  length: 25
"""
  f=StringIO()
  for rss in r.model_replacement_segment_summaries:
    rss.show_summary(out=f)

  found_text=f.getvalue()
  if remove_blank(found_text)!=remove_blank(expected_text):
    print("Expected: \n%s \nFound: \n%s" %(expected_text,found_text))
    raise AssertionError("FAILED")
  print("OK")

# Chain A, residues 1-10: an ideal alpha helix.
# Chain B, residues 21-28: an ideal beta strand, far from the helix.
helix_and_strand_text="""
ATOM      1  N   ALA A   1      -5.606  -2.251 -12.878  1.00  0.00           N
ATOM      2  CA  ALA A   1      -5.850  -1.194 -13.852  1.00  0.00           C
ATOM      3  C   ALA A   1      -5.186  -1.524 -15.184  1.00  0.00           C
ATOM      4  O   ALA A   1      -5.744  -1.260 -16.249  1.00  0.00           O
ATOM      5  N   ALA A   2      -3.992  -2.102 -15.115  1.00  0.00           N
ATOM      6  CA  ALA A   2      -3.261  -2.499 -16.313  1.00  0.00           C
ATOM      7  C   ALA A   2      -3.961  -3.660 -17.011  1.00  0.00           C
ATOM      8  O   ALA A   2      -4.016  -3.716 -18.240  1.00  0.00           O
ATOM      9  N   ALA A   3      -4.492  -4.585 -16.219  1.00  0.00           N
ATOM     10  CA  ALA A   3      -5.216  -5.731 -16.755  1.00  0.00           C
ATOM     11  C   ALA A   3      -6.531  -5.289 -17.389  1.00  0.00           C
ATOM     12  O   ALA A   3      -6.939  -5.814 -18.425  1.00  0.00           O
ATOM     13  N   ALA A   4      -7.189  -4.323 -16.758  1.00  0.00           N
ATOM     14  CA  ALA A   4      -8.442  -3.785 -17.273  1.00  0.00           C
ATOM     15  C   ALA A   4      -8.205  -3.003 -18.561  1.00  0.00           C
ATOM     16  O   ALA A   4      -9.007  -3.065 -19.492  1.00  0.00           O
ATOM     17  N   ALA A   5      -7.099  -2.269 -18.604  1.00  0.00           N
ATOM     18  CA  ALA A   5      -6.735  -1.498 -19.787  1.00  0.00           C
ATOM     19  C   ALA A   5      -6.358  -2.423 -20.939  1.00  0.00           C
ATOM     20  O   ALA A   5      -6.687  -2.157 -22.094  1.00  0.00           O
ATOM     21  N   ALA A   6      -5.665  -3.509 -20.614  1.00  0.00           N
ATOM     22  CA  ALA A   6      -5.268  -4.493 -21.614  1.00  0.00           C
ATOM     23  C   ALA A   6      -6.485  -5.236 -22.153  1.00  0.00           C
ATOM     24  O   ALA A   6      -6.565  -5.533 -23.345  1.00  0.00           O
ATOM     25  N   ALA A   7      -7.430  -5.532 -21.267  1.00  0.00           N
ATOM     26  CA  ALA A   7      -8.660  -6.212 -21.655  1.00  0.00           C
ATOM     27  C   ALA A   7      -9.529  -5.303 -22.518  1.00  0.00           C
ATOM     28  O   ALA A   7     -10.158  -5.756 -23.474  1.00  0.00           O
ATOM     29  N   ALA A   8      -9.559  -4.021 -22.172  1.00  0.00           N
ATOM     30  CA  ALA A   8     -10.324  -3.039 -22.930  1.00  0.00           C
ATOM     31  C   ALA A   8      -9.706  -2.819 -24.306  1.00  0.00           C
ATOM     32  O   ALA A   8     -10.416  -2.660 -25.299  1.00  0.00           O
ATOM     33  N   ALA A   9      -8.378  -2.810 -24.356  1.00  0.00           N
ATOM     34  CA  ALA A   9      -7.658  -2.641 -25.613  1.00  0.00           C
ATOM     35  C   ALA A   9      -7.843  -3.861 -26.508  1.00  0.00           C
ATOM     36  O   ALA A   9      -7.980  -3.734 -27.725  1.00  0.00           O
ATOM     37  N   ALA A  10      -7.846  -5.040 -25.897  1.00  0.00           N
ATOM     38  CA  ALA A  10      -8.046  -6.284 -26.631  1.00  0.00           C
ATOM     39  C   ALA A  10      -9.473  -6.375 -27.160  1.00  0.00           C
ATOM     40  O   ALA A  10      -9.704  -6.850 -28.272  1.00  0.00           O
TER
ATOM     41  N   ALA B  21      27.961   0.504   1.988  1.00  0.00           N
ATOM     42  CA  ALA B  21      29.153   0.205   2.773  1.00  0.00           C
ATOM     43  C   ALA B  21      30.420   0.562   2.003  1.00  0.00           C
ATOM     44  O   ALA B  21      30.753  -0.077   1.005  1.00  0.00           O
ATOM     45  N   ALA B  22      31.123   1.587   2.474  1.00  0.00           N
ATOM     46  CA  ALA B  22      32.355   2.031   1.832  1.00  0.00           C
ATOM     47  C   ALA B  22      33.552   1.851   2.758  1.00  0.00           C
ATOM     48  O   ALA B  22      33.675   2.539   3.772  1.00  0.00           O
ATOM     49  N   ALA B  23      34.434   0.922   2.403  1.00  0.00           N
ATOM     50  CA  ALA B  23      35.624   0.650   3.202  1.00  0.00           C
ATOM     51  C   ALA B  23      36.893   0.975   2.422  1.00  0.00           C
ATOM     52  O   ALA B  23      37.227   0.298   1.450  1.00  0.00           O
ATOM     53  N   ALA B  24      37.598   2.015   2.856  1.00  0.00           N
ATOM     54  CA  ALA B  24      38.832   2.432   2.201  1.00  0.00           C
ATOM     55  C   ALA B  24      40.027   2.284   3.136  1.00  0.00           C
ATOM     56  O   ALA B  24      40.148   3.009   4.124  1.00  0.00           O
ATOM     57  N   ALA B  25      40.907   1.340   2.818  1.00  0.00           N
ATOM     58  CA  ALA B  25      42.094   1.095   3.630  1.00  0.00           C
ATOM     59  C   ALA B  25      43.367   1.388   2.841  1.00  0.00           C
ATOM     60  O   ALA B  25      43.701   0.675   1.896  1.00  0.00           O
ATOM     61  N   ALA B  26      44.072   2.443   3.238  1.00  0.00           N
ATOM     62  CA  ALA B  26      45.309   2.832   2.570  1.00  0.00           C
ATOM     63  C   ALA B  26      46.501   2.716   3.514  1.00  0.00           C
ATOM     64  O   ALA B  26      46.622   3.477   4.474  1.00  0.00           O
ATOM     65  N   ALA B  27      47.380   1.759   3.234  1.00  0.00           N
ATOM     66  CA  ALA B  27      48.565   1.542   4.057  1.00  0.00           C
ATOM     67  C   ALA B  27      49.840   1.802   3.261  1.00  0.00           C
ATOM     68  O   ALA B  27      50.175   1.053   2.344  1.00  0.00           O
ATOM     69  N   ALA B  28      50.547   2.869   3.620  1.00  0.00           N
ATOM     70  CA  ALA B  28      51.786   3.230   2.941  1.00  0.00           C
ATOM     71  C   ALA B  28      52.976   3.148   3.892  1.00  0.00           C
ATOM     72  O   ALA B  28      53.096   3.944   4.823  1.00  0.00           O
TER
END
"""

def tst_03():
  """
  extract_segments_from_pdb.extract=alpha, beta and other each return
  segments of the input model: the helix, the strand, and (as "other" takes
  every residue with default settings) windows covering every residue.
  """
  print("Extracting helix, strand and other segments...", end=' ')
  import iotbx.pdb
  from cctbx.array_family import flex
  helix=[("A",i) for i in range(1,11)]
  strand=[("B",i) for i in range(21,29)]
  for choice,expected in (
      ("alpha",helix),("beta",strand),("other",helix+strand)):
    hierarchy=iotbx.pdb.input(source_info='text',
       lines=flex.split_lines(helix_and_strand_text)).construct_hierarchy()
    r=replace_with_segments_from_pdb(pdb_hierarchy=hierarchy,
      args=['extract_segments_from_pdb.extract=%s' %(choice),'pdb_out=None'],
      out=null_out())
    found=set()
    for chain in r.replacement_hierarchy().chains():
      for rg in chain.residue_groups():
        found.add((chain.id,rg.resseq_as_int()))
    assert sorted(found)==expected, (choice,sorted(found),expected)
  print("OK")

if __name__=="__main__":
  tst_01()
  tst_02()
  tst_03()
