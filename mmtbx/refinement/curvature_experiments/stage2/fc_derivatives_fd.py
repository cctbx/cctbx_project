# Stage 2, step 1: first and second derivatives of one atom's contribution
# F_j(h) to the structure factor with respect to its Cartesian position x,
# isotropic B and occupancy q, written out from the formula
#   F_j = sum_m G_m,  G_m = q f(s) exp(-B s^2/4) exp(2 pi i h.(R_m x_frac + t_m)),
# and checked against (i) cctbx direct summation for F_c and (ii) central
# finite differences of F_c in x, B and q, on 1yjp. The formulas are coded
# here independently of cctbx's gradient code (numpy only; cctbx supplies
# the symmetry, cell and scattering factors). Run with build/bin/libtbx.python.
import os
import numpy as np
import libtbx.load_env
import iotbx.pdb
import mmtbx.model
from cctbx import adptbx

pdb_file = libtbx.env.find_in_repositories(
  relative_path=os.path.join("iotbx", "regression", "data", "1yjp.pdb"),
  test=os.path.isfile)
model = mmtbx.model.manager(model_input=iotbx.pdb.input(file_name=pdb_file))
xrs = model.get_xray_structure()
d_min = 1.5

def f_calc(xrs):
  fc = xrs.structure_factors(d_min=d_min, algorithm="direct").f_calc()
  return fc.indices(), np.array(fc.data())

indices, fc0 = f_calc(xrs)
H = np.array([list(h) for h in indices], dtype=float)          # (n_refl, 3)
uc = xrs.unit_cell()
O = np.array(uc.orthogonalization_matrix()).reshape(3, 3)
Fm = np.array(uc.fractionalization_matrix()).reshape(3, 3)
sg = xrs.space_group()
ops = [(np.array(op.r().as_double()).reshape(3, 3), np.array(op.t().as_double()))
       for op in sg]
d_star_sq = np.array([uc.d_star_sq(h) for h in indices])
s2 = d_star_sq                                                    # s^2 = 1/d^2
reg = xrs.scattering_type_registry()
sstab = xrs.site_symmetry_table()
assert sstab.special_position_indices().size() == 0

def atom_terms(i):
  """G_m for every symmetry copy m of atom i: array (n_ops, n_refl), and
  the Cartesian scattering vectors s_m (n_ops, n_refl, 3)."""
  sc = xrs.scatterers()[i]
  f0 = np.array(reg.gaussian_not_optional(sc.scattering_type).at_d_star_sq(
    xrs.unit_cell().d_star_sq(indices)))  # f(s) per reflection
  b = adptbx.u_as_b(sc.u_iso)
  q = sc.occupancy
  xf = np.array(sc.site)
  G = np.empty((len(ops), len(indices)), dtype=complex)
  S = np.empty((len(ops), len(indices), 3))
  for m, (R, t) in enumerate(ops):
    alpha = 2 * np.pi * (H @ (R @ xf + t))
    G[m] = q * f0 * np.exp(-b * s2 / 4) * np.exp(1j * alpha)
    S[m] = (H @ R) @ Fm                       # s_m^T = h^T R F  (Cartesian, 1/A)
  return G, S, b, q

# (i) the formula reproduces cctbx's F_c
fc_formula = sum(atom_terms(i)[0].sum(axis=0) for i in range(xrs.scatterers().size()))
print("max |F_c(formula) - F_c(cctbx)| / max|F_c| = %.2e" % (
  np.abs(fc_formula - fc0).max() / np.abs(fc0).max()))

def perturbed(i, dx=None, dB=0.0, dq=0.0):
  x = xrs.deep_copy_scatterers()
  sc = x.scatterers()[i]
  if dx is not None:
    sites = x.sites_cart()
    sites[i] = tuple(np.array(sites[i]) + dx)
    x.set_sites_cart(sites)
  if dB:
    sc.u_iso = adptbx.b_as_u(adptbx.u_as_b(sc.u_iso) + dB)
  if dq:
    sc.occupancy += dq
  return f_calc(x)[1]

def rel(a, b):
  return np.abs(a - b).max() / max(np.abs(b).max(), 1e-300)

print("%4s %-4s | %9s %9s %9s | %9s %9s %9s %9s %9s %9s" % (
  "atom", "type", "dF/dx", "dF/dB", "dF/dq", "d2F/dx2", "d2F/dB2", "d2F/dq2", "d2F/dxdB", "d2F/dxdq", "d2F/dBdq"))
hx, hB, hq = 1e-4, 1e-2, 1e-3
for i in (0, 10, 30, 58, 62):   # N GLY1, CG ASN2, CA GLN5, OH TYR7, water O
  G, S, b, q = atom_terms(i)
  Fj = G.sum(axis=0)
  dF_dx = (2j * np.pi * S * G[:, :, None]).sum(axis=0)              # (n_refl, 3)
  dF_dB = -s2 / 4 * Fj
  dF_dq = Fj / q
  d2F_dx2 = (-4 * np.pi**2 * S[:, :, :, None] * S[:, :, None, :] * G[:, :, None, None]).sum(axis=0)
  d2F_dB2 = (s2 / 4)**2 * Fj
  d2F_dxdB = -s2[:, None] / 4 * dF_dx
  d2F_dxdq = dF_dx / q
  d2F_dBdq = -s2 / 4 * Fj / q
  errs = []
  # first derivatives
  fd_x = np.stack([(perturbed(i, dx=hx * e) - perturbed(i, dx=-hx * e)) / (2 * hx)
                   for e in np.eye(3)], axis=1)
  errs.append(rel(fd_x, dF_dx))
  errs.append(rel((perturbed(i, dB=hB) - perturbed(i, dB=-hB)) / (2 * hB), dF_dB))
  errs.append(rel((perturbed(i, dq=hq) - perturbed(i, dq=-hq)) / (2 * hq), dF_dq))
  # second derivatives: diagonal xx by second differences, xy by mixed
  fd_xx = np.empty_like(d2F_dx2)
  for a_ in range(3):
    for b_ in range(3):
      ea, eb = np.eye(3)[a_], np.eye(3)[b_]
      fd_xx[:, a_, b_] = (perturbed(i, dx=hx * (ea + eb)) - perturbed(i, dx=hx * (ea - eb))
                          - perturbed(i, dx=hx * (eb - ea)) + perturbed(i, dx=-hx * (ea + eb))) / (4 * hx * hx)
  errs.append(rel(fd_xx, d2F_dx2))
  errs.append(rel((perturbed(i, dB=hB) - 2 * fc0 + perturbed(i, dB=-hB)) / hB**2, d2F_dB2))
  errs.append(np.abs((perturbed(i, dq=hq) - 2 * fc0 + perturbed(i, dq=-hq)) / hq**2).max()
              / np.abs(dF_dq).max())
  fd_xB = np.stack([(perturbed(i, dx=hx * e, dB=hB) - perturbed(i, dx=hx * e, dB=-hB)
                     - perturbed(i, dx=-hx * e, dB=hB) + perturbed(i, dx=-hx * e, dB=-hB)) / (4 * hx * hB)
                    for e in np.eye(3)], axis=1)
  errs.append(rel(fd_xB, d2F_dxdB))
  fd_xq = np.stack([(perturbed(i, dx=hx * e, dq=hq) - perturbed(i, dx=hx * e, dq=-hq)
                     - perturbed(i, dx=-hx * e, dq=hq) + perturbed(i, dx=-hx * e, dq=-hq)) / (4 * hx * hq)
                    for e in np.eye(3)], axis=1)
  errs.append(rel(fd_xq, d2F_dxdq))
  fd_Bq = (perturbed(i, dB=hB, dq=hq) - perturbed(i, dB=hB, dq=-hq)
           - perturbed(i, dB=-hB, dq=hq) + perturbed(i, dB=-hB, dq=-hq)) / (4 * hB * hq)
  errs.append(rel(fd_Bq, d2F_dBdq))
  print("%4d %-4s | " % (i, xrs.scatterers()[i].scattering_type) + " ".join("%9.1e" % e for e in errs))
print("entries: max |finite difference - formula| / max |formula|; d2F/dq2 column is |fd| / max|dF/dq| (formula is 0)")
