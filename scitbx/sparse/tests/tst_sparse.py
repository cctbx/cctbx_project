from __future__ import absolute_import, division, print_function
from scitbx.array_family import flex
from scitbx import sparse
import libtbx
from libtbx.test_utils import approx_equal, Exception_expected
import random
import scitbx.random
import itertools
from six.moves import cPickle as pickle
from six.moves import range

def exercise_vector():
  v = sparse.vector(5)
  assert v.size == 5
  assert v.is_structurally_zero()
  v[1] = 2
  v[2] = 0
  v[3] = 6
  assert list(v) == [(1,2.), (2,0.), (3,6.)]
  assert list(v.compact()) == [(1,2.), (2,0.), (3,6.)]
  assert [ v[i] for i in range(5) ] == [0, 2, 0, 6, 0]
  p = flex.size_t([1,2,3,4,0])
  assert list(v.permute(p)) == [(2,2.), (3,0.), (4,6.)]
  assert v.non_zeroes == 3

  v = sparse.vector(10)
  v[7] = -5
  v[1] = -1
  v[4] = 0
  v[1] = 2
  v[9] = 9.
  v[7] = 6
  v[4] = 1
  v[1] = 3
  v[4] = 0
  assert list(v.compact()) == [(1,3.), (4,0.), (7,6.), (9,9.)]
  assert ([ v.is_structural_zero(i) for i in range(10) ]
          ==
          [ True, False, True, True, False, True, True, False, True, False ])

  v = sparse.vector(10)
  v[4] += 1
  v[5] += 2
  v[4] += 2
  v[5] = 1
  v[3] = 2
  v[5] += 3
  assert list(v.compact()) == [ (3,2.), (4,3.), (5,4.) ]
  assert v.non_zeroes == 3

  v = sparse.vector(10)
  v.set_selected(flex.size_t((0, 2, 12)), flex.double((1, 2, 3)))
  assert list(v.compact()) == [ (0,1.), (2,2.) ]

  v = sparse.vector(5)
  v.set_selected(flex.size_t((0, 2, 4)), flex.double((1, 2, 3)))
  assert list(v.compact()) == [ (0,1.), (2,2.), (4,3.) ]
  v[2] += 1
  assert list(v.compact()) == [ (0,1.), (2,3.), (4,3.) ]

  v = sparse.vector(6)
  v.set_selected(flex.size_t((1, 3, 3, 5)), flex.double((1, 2, 3, 4)))
  compacted = list(v.compact())
  assert compacted == [ (1,1.), (3,3.), (5,4.) ], compacted

  v = sparse.vector(6)
  v[3] = 1
  v[2] = 1
  v[5] = 1
  assert v.size == 6
  v[7] = 1
  assert v[7] == 0
  assert v.size == 6

  u = flex.double((1, -1, 2, 0, -2))
  v = sparse.vector(5)
  v[0] = 10
  v[3] = 4
  v[4] = 5
  assert u*v == 0

  u = sparse.vector(10, {1:1, 3:3, 7:7})
  v = sparse.vector(10, {0:-1, 1:2, 7:-1, 8:2})
  assert u*v == -5
  assert sparse.weighted_dot(u, flex.double_range(10), v) == -47
  a = flex.double()
  for i in range(10):
    for j in range(i,10):
      a.append(1/(i+j+1))
  assert approx_equal(sparse.quadratic_form(u, a, v), 4003/1980,
                      eps=1e-15)
  assert approx_equal(sparse.quadratic_form(a, u),
                      sparse.quadratic_form(u, a, u),
                      eps=1e-15)

  sparse_approx_equal = sparse.approx_equal(tolerance=0.1)

  u = sparse.vector(4)
  u[0] = 1.01
  v = sparse.vector(4)
  v[0] = 1.02
  v[3] = 0.001
  assert sparse_approx_equal(u,v)

  u = sparse.vector(4)
  v = sparse.vector(4)
  v[3] = 0.001
  assert sparse_approx_equal(u,v)

  u = sparse.vector(5, {3: 0.3, 1: 0.1})
  assert list(u.as_dense_vector()) == [ 0, 0.1, 0, 0.3, 0 ]

  try:
    sparse.vector(4, [1, 2, 3, 4])
    raise Exception_expected
  except Exception as e:
    assert e.__class__.__module__ == 'Boost.Python'
    assert e.__class__.__name__ == 'ArgumentError'

  u = sparse.vector(4, {1: 1, 3: 3})
  v = flex.double([1, 2, 3, 4])
  assert u*v == 14

  u = sparse.vector(5)
  s = flex.bool((True, False, False, True, True))
  v = flex.double((1, 2, 3, 4, 5))
  u.set_selected(s, v)
  assert u == sparse.vector(5, {0:1, 3:4, 4:5})

  u = sparse.vector(7)
  i = flex.size_t((2, 4, 5))
  v = flex.double((-2.0, -4.0, -5.0))
  u.set_selected(i, v)
  assert u == sparse.vector(7, {2:-2.0, 4:-4.0, 5:-5.0})

  sparse_approx_equal = sparse.approx_equal(tolerance=1e-15)

  def linear_combination_trial_vectors():
    u = sparse.vector(8, {1: 1.1, 3: 1.3})
    v = sparse.vector(8, {0: 2.0, 2: 2.2, 3: 2.3, 4: 2.4})
    w = list(-2*u.as_dense_vector() + 3*v.as_dense_vector())
    yield u, v, w
    random_vectors = scitbx.random.variate(
      sparse.vector_distribution(
        8, density=0.4,
        elements=scitbx.random.uniform_distribution(min=-2, max=2)))
    u = next(random_vectors)
    v = next(random_vectors)
    w = list(-2*u.as_dense_vector() + 3*v.as_dense_vector())
    yield u, v, w
  for u, v, w in itertools.islice(linear_combination_trial_vectors(), 50):
    w1 = -2*u + 3*v
    w2 =  3*v - 2*u
    assert sparse_approx_equal(w1, w2)
    assert approx_equal(list(w1.as_dense_vector()), w, eps=1e-15)
    w1 += 2*u
    w1 /= 3
    assert sparse_approx_equal(w1, v)
    w2 -= 3*v
    w2 /= -2
    assert sparse_approx_equal(w2, u)

  u = sparse.vector(3, {1:2})
  v = u/2
  assert v == sparse.vector(3, {1:1})

def exercise_matrix():
  a = sparse.matrix(10,7)
  assert a.n_rows == 10 and a.n_cols == 7
  for c in a.cols():
    assert c.is_structurally_zero()
  a[0,1] = 1.
  a[9,5] = 2.
  assert a.non_zeroes == 2
  for i in range(10):
    for j in range(7):
      if (i,j) == (0,1): assert a[i,j] == 1.
      elif (i,j) == (9,5): assert a[i,j] == 2.
      else: assert a[i,j] == 0, (i, j, a[i,j])

  a = sparse.matrix(6, 3)
  assert a.n_rows == 6
  a[1,1] = 1.
  a[3,2] = 2.
  a[5,1] = 2.
  a[4,0] = 1.
  assert a.non_zeroes == 4
  assert a.n_rows == 6
  a[7,0] = 1.
  assert a[7,0] == 0
  assert a.n_rows == 6

  a = sparse.matrix(4,3)
  a[0,1] = 1.01
  b = sparse.matrix(4,3)
  b[0,1] = 1.02
  b[3,2] = 0.001
  approx_equal = sparse.approx_equal(tolerance=0.1)
  assert approx_equal(a,b)

  m = 10
  a = sparse.matrix(m, 2)
  columns = ( sparse.matrix_column(m, {1:0.1, 2:0.2}),
              sparse.matrix_column(m, {4:0.4, 8:0.8}) )
  a[:,0] = columns[0]
  a[:,1] = columns[1]
  assert a[:,0], a[:,1] == columns

  try:
    a[1,:] = sparse.vector(2, {1:1})
    raise Exception_expected
  except RuntimeError as e:
    assert str(e)

  a = sparse.matrix(10, 3,
                    elements_by_columns=[ { 1: 1, 4: 4, },
                                          { 0: -1, 8:8, },
                                          { 6: 6, 9: 9, } ])
  assert "\n%s" % a == """
{
{ 0, -1, 0 },
{ 1, 0, 0 },
{ 0, 0, 0 },
{ 0, 0, 0 },
{ 4, 0, 0 },
{ 0, 0, 0 },
{ 0, 0, 6 },
{ 0, 0, 0 },
{ 0, 8, 0 },
{ 0, 0, 9 }
}
"""
  assert "\n%r" % a == """
sparse.matrix(rows=10, columns=3,
              elements_by_columns=[ { 1: 1, 4: 4 },
                                    { 0: -1, 8: 8 },
                                    { 6: 6, 9: 9 }, ])"""

def exercise_random():
  from scitbx.random import variate, uniform_distribution

  g = random_matrices = variate(
      sparse.matrix_distribution(
        5, 3, density=0.4,
        elements=uniform_distribution(min=-1, max=0.5)))
  for a in itertools.islice(g, 10):
    assert a.n_rows== 5 and a.n_cols == 3
    assert approx_equal(a.non_zeroes, a.n_rows*a.n_cols*0.4, eps=1)
    for j in range(a.n_cols):
      for i,x in a.col(j):
        assert -1 <= x < 0.5, (i,j, x)

  g = random_vectors = variate(
      sparse.vector_distribution(
        6, density=0.3,
        elements=uniform_distribution(min=-2, max=2)))
  for v in itertools.islice(g, 10):
    assert v.size == 6
    assert approx_equal(v.non_zeroes, v.size*0.3, eps=1)
    for i,x in v:
      assert -2 <= x < 2, (i,j, x)

def exercise_matrix_x_vector():
  from scitbx.random import variate, uniform_distribution
  for m,n in [(5,5), (3,5), (5,3)]:
    random_vectors = variate(
      sparse.vector_distribution(
        n, density=0.4,
        elements=uniform_distribution(min=-2, max=2)))
    random_matrices = variate(
      sparse.matrix_distribution(
        m, n, density=0.3,
        elements=uniform_distribution(min=-2, max=2)))
    for n_test in range(50):
      a = next(random_matrices)
      x = next(random_vectors)
      y = a*x
      aa = a.as_dense_matrix()
      xx = x.as_dense_vector()
      yy1 = y.as_dense_vector()
      yy2 = aa.matrix_multiply(xx)
      assert approx_equal(yy1,yy2)

  for m,n in [(5,5), (3,5), (5,3)]:
    random_matrices = variate(
      sparse.matrix_distribution(
        m, n, density=0.4,
        elements=uniform_distribution(min=-2, max=2)))
    for n_test in range(50):
      a = next(random_matrices)
      x = flex.random_double(n)
      y = a*x
      aa = a.as_dense_matrix()
      yy = aa.matrix_multiply(x)
      assert approx_equal(y, yy)

def exercise_matrix_x_matrix():
  from scitbx.random import variate, uniform_distribution
  mat = lambda m,n: variate(
    sparse.matrix_distribution(
      m, n, density=0.4,
      elements=uniform_distribution(min=-10, max=10)))()
  a,b = mat(3,4), mat(4,2)
  c = a*b
  aa, bb, cc = [ m.as_dense_matrix() for m in (a,b,c) ]
  cc1 = aa.matrix_multiply(bb)
  assert approx_equal(cc, cc1)

def exercise_a_tr_b_a():
  from scitbx.random import variate, uniform_distribution
  for m,n in [(5,5), (3,5), (5,3)]:
    random_matrices = variate(
      sparse.matrix_distribution(
        m, n, density=0.6,
        elements=uniform_distribution(min=-3, max=10)))
    for n_test in range(50):
      b = flex.random_double(m*(m+1)//2)
      a = next(random_matrices)
      c = a.self_transpose_times_symmetric_times_self(b)
      aa = a.as_dense_matrix()
      bb = b.matrix_packed_u_as_symmetric()
      cc = c.matrix_packed_u_as_symmetric()
      assert approx_equal(
        cc,
        aa.matrix_transpose().matrix_multiply(bb.matrix_multiply(aa)))

def exercise_a_b_a_tr():
  from scitbx.random import variate, uniform_distribution
  for m,n in [(5,5), (3,5), (5,3)]:
    random_matrices = variate(
      sparse.matrix_distribution(
        m, n, density=0.6,
        elements=uniform_distribution(min=-3, max=10)))
    for n_test in range(50):
      b = flex.random_double(n*(n+1)//2)
      a = next(random_matrices)
      c = a.self_times_symmetric_times_self_transpose(b)
      aa = a.as_dense_matrix()
      bb = b.matrix_packed_u_as_symmetric()
      cc = c.matrix_packed_u_as_symmetric()
      assert approx_equal(
        cc,
        aa.matrix_multiply(bb.matrix_multiply(aa.matrix_transpose())))

def exercise_row_vector_x_matrix():
  u = flex.double((1,2,3))
  a = sparse.matrix(3,5)
  a[1,0] = 1
  a[2,1] = 1
  a[0,2] = 1
  a[-1,3] = 1
  a[-2,4] = 1
  v = u*a
  assert list(v) == [ 2, 3, 1, -2, -6 ]

def exercise_dot_product():
  u = sparse.vector(8, {0:1, 3:2, 6:3})
  v = sparse.vector(8, {1:1, 3:2, 5:6})
  assert u*v == 4

def exercise_a_tr_a():
  a = sparse.matrix(6, 3,
                    elements_by_columns = [ { 0: 1, 3:2, 5:3 },
                                            { 1:-1, 3:3, 4:-2 },
                                            { 2:1, } ])
  aa = a.as_dense_matrix()
  b = a.self_transpose_times_self()
  bb = b.as_dense_matrix()
  assert bb.all_eq(aa.matrix_transpose().matrix_multiply(aa))

def exercise_a_tr_diag_a_and_a_diag_a_tr():
  from scitbx.random import variate, uniform_distribution
  for m,n in [(5,5), (3,5), (5,3)]:
    random_matrices = variate(
      sparse.matrix_distribution(
        m, n, density=0.6,
        elements=uniform_distribution(min=-3, max=10)))
    w = flex.double_range(0, m)
    ww = flex.double(m*m)
    ww.resize(flex.grid(m,m))
    ww.matrix_diagonal_set_in_place(diagonal=w)
    for n_test in range(50):
      a = next(random_matrices)
      b = a.self_transpose_times_diagonal_times_self(w)
      aa = a.as_dense_matrix()
      bb = b.as_dense_matrix()
      assert approx_equal(
        bb,
        aa.matrix_transpose().matrix_multiply(ww).matrix_multiply(aa)
      )
      c = a.transpose().self_times_diagonal_times_self_transpose(w)
      cc = c.as_dense_matrix()
      assert approx_equal(cc, bb)

def exercise_column_selection():
  columns = [ { 0:1, 3:3 },
              { 1:-1, 5:-2 },
              { 2:3, 4:1 },
              { 3:4, 5:1 } ]
  a = sparse.matrix(6, 4, columns)
  p = flex.size_t((1, 3))
  b = a.select_columns(p)
  b1 = sparse.matrix(6, len(p), [ columns[k] for k in p ])
  assert b == b1
  q= flex.size_t((3, 0, 2, 1))
  c = a.select_columns(q)
  c1 = sparse.matrix(6, len(q), [ columns[k] for k in q ])
  assert c == c1

def exercise_compact_runs():
  """compact() must keep, for each index below the size, the value assigned
  last, in increasing index order, whether the elements arrive in one run
  or several, and whether the runs cover the indices densely or sparsely;
  set_selected must leave the same elements whether it is called once or in
  batches; and assign_block must stack blocks whose columns hold several
  runs."""
  import struct
  def bits(elements):
    return [(i, struct.pack("d", x)) for i, x in elements]
  def reference(n, assigned):
    last = {}
    for i, x in assigned:
      if i < n: last[i] = x
    return sorted(last.items())
  rng = random.Random(0)
  for n, n_runs, density in ((1000, 1, 0.5), (1000, 7, 0.5), (1000, 7, 0.9),
                             (100000, 5, 0.001), (5000, 30, 0.2),
                             (50, 3, 1)):
    for trial in range(5):
      assigned = []
      for r in range(n_runs):
        rows = [i for i in range(n + 10) if rng.random() < density]
        assigned.extend((i, rng.choice((-0., 0., float("nan"), rng.random())))
                        for i in rows)
      if trial % 2:
        assigned[1:1] = assigned[-3:]
      v = sparse.matrix_column(n)
      for k in range(0, len(assigned), 17):
        batch = assigned[k:k + 17]
        v.set_selected(flex.size_t([i for i, _ in batch]),
                       flex.double([x for _, x in batch]))
      u = sparse.matrix_column(n)
      u.set_selected(flex.size_t([i for i, _ in assigned]),
                     flex.double([x for _, x in assigned]))
      expected = bits(reference(n, assigned))
      assert bits(v.compact()) == expected, (n, n_runs, density, trial)
      assert bits(u.compact()) == expected, (n, n_runs, density, trial)

  v = sparse.vector(20)
  v.set_selected(flex.size_t((1, 4, 6)), flex.double((1, 2, 3)))
  v.set_selected(flex.size_t((9, 7, 8)), flex.double((4, 5, 6)))
  assert list(v.compact()) == [(1,1.), (4,2.), (6,3.), (7,5.), (8,6.), (9,4.)]
  v.set_selected(flex.size_t((15, 4, 25)), flex.double((7, 8, 9)))
  assert list(v.compact()) == [(1,1.), (4,8.), (6,3.), (7,5.), (8,6.), (9,4.),
                               (15,7.)]

  m, n = 300, 4
  a = sparse.matrix(3*m, n)
  dense = flex.double(flex.grid(3*m, n), 0)
  for d in range(3):
    b = sparse.matrix(m, n)
    for j in range(n):
      col = sparse.matrix_column(m)
      for r in range(5):
        rows = flex.size_t([i for i in range(r, m, 5) if rng.random() < 0.6])
        values = flex.random_double(len(rows))
        col.set_selected(rows, values)
        for i, x in zip(rows, values):
          dense[d*m + i, j] = x
      b[:, j] = col
    a.assign_block(b, d*m, 0)
  assert list(a.as_dense_matrix()) == list(dense)
  for j in range(n):
    rows = [i for i, _ in a.col(j)]
    assert rows == sorted(set(rows)), j

def exercise_block_assignment():
  a = sparse.matrix(4, 6)
  a[1, 2] = 3
  a[3, 3] = 6
  a[0, 5] = 5
  a[2, 0] = 2
  b = sparse.matrix(2, 3)
  b[0, 0] = 1
  b[0, 1] = 2
  b[1, 2] = 3
  a.assign_block(b, 1, 2)
  assert list(a.as_dense_matrix()) == [ 0, 0, 0, 0, 0, 5,
                                        0, 0, 1, 2, 0, 0,
                                        2, 0, 0, 0, 3, 0,
                                        0, 0, 0, 6, 0, 0 ]
  assert a.is_structural_zero(1, 4)
  assert a.is_structural_zero(2, 2)
  assert a.is_structural_zero(2, 3)

  try:
    a.assign_block(b, 3, 3)
    raise Exception_expected
  except RuntimeError:
    pass
  try:
    a.assign_block(b, 1, 4)
    raise Exception_expected
  except RuntimeError:
    pass

  c = flex.double(( 1,  2,
                    0, -1,
                    1,  0 ))
  c.reshape(flex.grid(3, 2))
  a.assign_block(c, 1, 1)
  assert list(a.as_dense_matrix()) == [ 0, 0,  0, 0, 0, 5,
                                        0, 1,  2, 2, 0, 0,
                                        2, 0, -1, 0, 3, 0,
                                        0, 1,  0, 6, 0, 0 ]
  assert a.is_structural_zero(2, 1)
  assert a.is_structural_zero(3, 2)

def exercise_python_pickle():
  m = sparse.matrix(6, 3,
      elements_by_columns = [ { 0: 1, 3:2, 5:3 },
                              { 1:-1, 3:3, 4:-2 },
                              { 2:1, } ])
  p = pickle.dumps(m)
  b = pickle.loads(p)
  assert m.non_zeroes == b.non_zeroes
  assert list(b.as_dense_matrix()) == list(m.as_dense_matrix())


def run():
  libtbx.utils.show_times_at_exit()
  exercise_block_assignment()
  exercise_compact_runs()
  exercise_column_selection()
  exercise_a_tr_a()
  exercise_a_tr_diag_a_and_a_diag_a_tr()
  exercise_dot_product()
  exercise_vector()
  exercise_matrix()
  exercise_random()
  exercise_matrix_x_vector()
  exercise_matrix_x_matrix()
  exercise_a_tr_b_a()
  exercise_a_b_a_tr()
  exercise_python_pickle()

if __name__ == '__main__':
  run()
