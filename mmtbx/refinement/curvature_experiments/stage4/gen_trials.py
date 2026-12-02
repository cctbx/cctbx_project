# LaTeX rows and a plain summary from restrained_trials.json (stage 4
# refinement trials). Run with build/bin/libtbx.python gen_trials.py
# [restrained_trials.json]; prints the rows for tab:trials-final,
# tab:trials-budget and the numbers quoted in the text.
import os, sys, json, math
import numpy as np

VARIANTS = ["lbfgsb", "lbfgs_jacobi", "lbfgs_sparse", "newton_full",
            "serval_phenix_w", "serval_serval_w", "serval_full"]
LABEL = {"lbfgsb": "1 L-BFGS-B (Phenix today)",
         "lbfgs_jacobi": "2 L-BFGS, Jacobi scaled",
         "lbfgs_sparse": "3 L-BFGS, sparse-form scaled",
         "newton_full": "4 damped GN, full matrix",
         "serval_phenix_w": "5 servalcat step, Phenix weight",
         "serval_serval_w": "5 servalcat step, servalcat weight",
         "serval_full": "5$'$ servalcat step, full data matrix"}
BUDGETS = (10, 30, 60, 150)


def load(paths):
  """Results of several files; a later file replaces earlier runs of the
  same (structure, variant, start)."""
  runs = {}
  for path in paths:
    with open(path) as f:
      for r in json.load(f):
        runs[(r["name"], r["variant"], r["seed"])] = r
  return list(runs.values())


def by_case(results):
  names = []
  for r in results:
    if r["name"] not in names: names.append(r["name"])
  out = {}
  for name in names:
    for v in VARIANTS:
      sel = [r for r in results if r["name"] == name and r["variant"] == v
             and "mc_rows" in r]
      if sel: out[(name, v)] = sel
      failed = [r for r in results if r["name"] == name and r["variant"] == v
                and "failed" in r]
      if failed:
        print("%% %s %s: %d failed run(s): %s" % (
          name, v, len(failed), failed[0]["failed"].splitlines()[0]))
  return names, out


def at_budget(rows, n_eval, key):
  """Value of key at the last evaluation <= n_eval (the start row if the
  run has not begun)."""
  val = rows[0][key]
  for row in rows:
    if row["n_eval"] <= n_eval: val = row[key]
    else: break
  return val


def class_counts():
  """Atoms per class (mc, sc, wat) of each structure, as small_set
  classifies them."""
  import iotbx.pdb
  from mmtbx.refinement.curvature_experiments.stage4 import small_set as S
  out = {}
  for name, pdb, mtz in S.CASES:
    h = iotbx.pdb.input(file_name=os.path.join(S.R, pdb)).construct_hierarchy()
    c = {"mc": 0, "sc": 0, "wat": 0}
    for a in h.atoms():
      if a.parent().resname == "HOH": c["wat"] += 1
      elif a.name.strip() in S.BACKBONE: c["mc"] += 1
      else: c["sc"] += 1
    out[name] = c
  return out


def no_water_rmsd(row, counts):
  n_mc, n_sc = counts["mc"], counts["sc"]
  return math.sqrt((n_mc * row["rmsd_mc"] ** 2 + n_sc * row["rmsd_sc"] ** 2) /
                   (n_mc + n_sc))


def final_rows(names, cases, counts):
  print("% tab:trials-final rows")
  for name in names:
    first = True
    for v in VARIANTS:
      if (name, v) not in cases: continue
      runs = cases[(name, v)]
      last = [r["mc_rows"][-1] for r in runs]
      m = lambda k: np.mean([l[k] for l in last])
      nw = np.mean([no_water_rmsd(l, counts[name]) for l in last])
      wat = np.mean([l.get("rmsd_wat", float("nan")) for l in last])
      lab = name if first else ""
      first = False
      times = [l["t"] for l in last]
      # a start timed under concurrent load (max/min > 3): give the
      # fastest start, flagged
      tcol = "%.0f" % np.mean(times)
      if max(times) > 3 * min(times):
        tcol = "%.0f$^\\dagger$" % min(times)
      print("%s & %s & %.4f & %.4f & %.3f & %s & %.2f & %.4f & %.0f & %.0f & %s \\\\" % (
        lab, LABEL[v], m("r_work"), m("r_free"), nw,
        "--" if math.isnan(wat) else "%.2f" % wat, m("err_b"),
        m("bond_rmsd"), m("n_eval"), m("n_matrix"), tcol))
    starts = [r["start"] for r in cases[(name, VARIANTS[0])]]
    print("%% %s start: r_work %.4f r_free %.4f rmsd_c %.3f err_B %.2f" % (
      name, np.mean([x["r_work"] for x in starts]),
      np.mean([x["r_free"] for x in starts]),
      np.mean([x["rmsd_c"] for x in starts]),
      np.mean([x["err_b"] for x in starts])))
    print("\\addlinespace")


def budget_rows(names, cases, key="rmsd_c", fmt="%.3f"):
  print("%% tab:trials-budget rows: %s at n_eval = %s" % (key, BUDGETS))
  for name in names:
    first = True
    for v in VARIANTS:
      if (name, v) not in cases: continue
      runs = cases[(name, v)]
      vals = [np.mean([at_budget(r["rows"], b, key) for r in runs]) for b in BUDGETS]
      tmax = np.mean([r["rows"][-1]["t"] for r in runs])
      lab = name if first else ""
      first = False
      print("%s & %s & %s & %.0f \\\\" % (
        lab, LABEL[v], " & ".join(fmt % x for x in vals), tmax))
    print("\\addlinespace")


def time_rows(names, cases, key="rmsd_c"):
  """Value at equal wall time: the baseline's total time of the first
  macro-cycle and of the whole run."""
  print("%% equal wall time: %s at the baseline's time after mc 1 and at its end" % key)
  for name in names:
    base = cases[(name, "lbfgsb")]
    t1 = np.mean([r["mc_rows"][0]["t"] for r in base])
    t3 = np.mean([r["mc_rows"][-1]["t"] for r in base])
    for v in VARIANTS:
      if (name, v) not in cases: continue
      vals = []
      for t in (t1, t3):
        vv = []
        for r in cases[(name, v)]:
          val = r["rows"][0][key]
          for row in r["rows"]:
            if row["t"] <= t: val = row[key]
            else: break
          vv.append(val)
        vals.append(np.mean(vv))
      print("%% %s %-16s t=%.0fs %.3f  t=%.0fs %.3f" % (name, v, t1, vals[0], t3, vals[1]))


def per_class(names, cases):
  print("% per-class RMSD (mc, sc, wat) and B error at the end, mean over starts")
  for name in names:
    for v in VARIANTS:
      if (name, v) not in cases: continue
      last = [r["mc_rows"][-1] for r in cases[(name, v)]]
      parts = []
      for c in ("mc", "sc", "wat"):
        k = "rmsd_" + c
        if k in last[0]:
          parts.append("%s %.3f/%.2f" % (c, np.mean([l[k] for l in last]),
                                         np.mean([l["err_b_" + c] for l in last])))
      print("%% %s %-16s %s" % (name, v, "  ".join(parts)))


def main(argv):
  paths = argv or ["restrained_trials.json",
                   "restrained_trials_scaled.json"]
  results = load([p for p in paths if os.path.exists(p)])
  names, cases = by_case(results)
  counts = class_counts()
  final_rows(names, cases, counts)
  print()
  budget_rows(names, cases, "rmsd_c")
  print()
  budget_rows(names, cases, "r_work", "%.4f")
  print()
  time_rows(names, cases)
  print()
  per_class(names, cases)


if __name__ == "__main__":
  main(sys.argv[1:])
