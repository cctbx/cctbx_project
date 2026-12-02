# Rate report from h0_xyz.py json traces.  Per target and variant, means
# over the stored starts of: evaluations to reach RMSD-to-truth (mean
# shift removed) and r_work thresholds; RMSD and r_work at fixed
# evaluation budgets; the e-folding rate of the RMSD per evaluation over
# the last macro-cycle (least-squares slope of -log RMSD); wall time; and
# the final RMSD per B class where recorded.
# Run with <root>/build/bin/libtbx.python rate_report.py <json> [<json>...]
import sys, json
import numpy as np

RMSD_THR = (0.2, 0.1, 0.05, 0.02)
R_THR = (0.10, 0.05, 0.02, 0.01)
BUDGETS = (5, 10, 26, 52, 78)

def split_starts(rows):
  starts = []
  for r in rows:
    if r["n_eval"] == 0:
      starts.append([])
    starts[-1].append(r)
  return starts

def first_at(rows, key, thr):
  for r in rows:
    if r[key] <= thr:
      return r["n_eval"]
  return None

def value_at(rows, n):
  best = rows[0]
  for r in rows:
    if r["n_eval"] <= n:
      best = r
  return best

def efold_rate(rows):
  """-d log(rmsd_c)/d n_eval over the last macro-cycle (per evaluation)."""
  last_mc = rows[-1]["mc"]
  sel = [r for r in rows if r["mc"] == last_mc and r["rmsd_c"] > 0]
  if len(sel) < 3:
    return float("nan")
  x = np.array([r["n_eval"] for r in sel], dtype=float)
  y = np.log(np.array([r["rmsd_c"] for r in sel]))
  return -np.polyfit(x, y, 1)[0]

def mean_reach(values):
  """Mean over starts of evaluations to reach, with the count reached."""
  got = [v for v in values if v is not None]
  if not got:
    return "   -(0/%d)" % len(values)
  return "%5.1f(%d/%d)" % (np.mean(got), len(got), len(values))

def report(path):
  d = json.load(open(path))
  print("=" * 100)
  print(path)
  print("=" * 100)
  for target in d["results"]:
    runs = d["results"][target]
    variants = [v for v in d["variants"] if v in runs]
    n_starts = len(split_starts(runs[variants[0]]["rows"]))
    print("\ntarget %s, %d starts; evaluations to reach (mean over starts"
          " that reached it, count reached)" % (target, n_starts))
    print("  %-22s | %s | %s" % ("variant",
      " ".join("rmsd<=%-5g" % t for t in RMSD_THR),
      " ".join("r<=%-7g" % t for t in R_THR)))
    for v in variants:
      starts = split_starts(runs[v]["rows"])
      c1 = [mean_reach([first_at(s, "rmsd_c", t) for s in starts])
            for t in RMSD_THR]
      c2 = [mean_reach([first_at(s, "r_work", t) for s in starts])
            for t in R_THR]
      print("  %-22s | %s | %s" % (v, " ".join(c1), " ".join(c2)))
    print("\n  mean RMSD (A) and r_work at evaluation budgets, e-folding"
          " rate of RMSD per evaluation in the last macro-cycle, wall time (s)")
    print("  %-22s | %s | %s | %6s | %5s" % ("variant",
      " ".join("rmsd@%-3d" % b for b in BUDGETS),
      " ".join("r@%-5d" % b for b in BUDGETS), "rate", "time"))
    for v in variants:
      starts = split_starts(runs[v]["rows"])
      rm = [np.mean([value_at(s, b)["rmsd_c"] for s in starts]) for b in BUDGETS]
      rr = [np.mean([value_at(s, b)["r_work"] for s in starts]) for b in BUDGETS]
      rate = np.nanmean([efold_rate(s) for s in starts])
      print("  %-22s | %s | %s | %6.3f | %5.1f" % (v,
        " ".join("%8.3f" % x for x in rm), " ".join("%7.4f" % x for x in rr),
        rate, runs[v]["time"]))
    classes = [k[5:] for k in runs[variants[0]]["rows"][0] if k.startswith("rmsd_")
               and k != "rmsd_c"]
    if classes:
      print("\n  final RMSD per B class (mean over starts) and final evaluation count")
      print("  %-22s | %s | %6s" % ("variant", " ".join("%6s" % c for c in classes),
                                   "n_eval"))
      for v in variants:
        starts = split_starts(runs[v]["rows"])
        cells = [np.mean([s[-1]["rmsd_" + c] for s in starts]) for c in classes]
        print("  %-22s | %s | %6.0f" % (v, " ".join("%6.3f" % x for x in cells),
                                        np.mean([s[-1]["n_eval"] for s in starts])))

def main():
  for path in sys.argv[1:]:
    report(path)

if __name__ == "__main__":
  main()
