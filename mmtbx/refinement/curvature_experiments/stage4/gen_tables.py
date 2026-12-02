# Prints the LaTeX rows of the measurement tables from wideb.json and
# small_set.json (no numbers transcribed by hand). Plain python3.
import json, re
def f(x):
  if x >= 1000:
    s = "%.1e" % x; m, e = s.split("e"); return "%s\\,e%d" % (m, int(e))
  if x >= 10: return "%.0f" % x
  return "%.1f" % x
def g(x): return "%.2f" % x
def beta(tag, out):
  txt = open(out).read()
  i = txt.index(tag); m = re.search(r"beta ([0-9.]+)", txt[i:]); return float(m.group(1))
def neg(tag, out):
  txt = open(out).read()
  i = txt.index(tag); m = re.search(r"xyz \((\d+) of (\d+) directions\): exact null \d+ neg (\d+)", txt[i:]); return m.groups()
for name, js, out, labels in (
  ("wideb", "wideb.json", "wideb.out",
   {"uniform20, d_min 1.5 A": "uniform 20", "deposited, d_min 1.5 A": "deposited",
    "wide, d_min 1.5 A": "classes", "wider, d_min 1.5 A": "wider", "wide, d_min 3.0 A": "classes, 3.0\\,\\AA"}),
  ("small", "small_set.json", "small_set.out",
   {"1yjo": "1yjo", "1akg": "1akg", "3jqh": "3jqh", "1d56": "1d56"})):
  r = json.load(open(js))
  print("%% ===== %s: kappa table" % name)
  last = None
  for tag, d in r.items():
    key = [k for k in labels if tag.startswith(k)][0]
    lab = labels[key] if key != last else ""; last = key
    model = "true" if "true" in tag else ("deposited" if "deposited model" in tag else "shaken")
    k = d["xyz_kappa"]; it = d["xyz_pcg"]; ku = d["u_kappa"]; ij = d["joint_pcg"]
    print("%s & %s & %s & %s & %s & %s & %d & %d & %d & %s & %s & %d & %d & %d \\\\" % (
      lab, model, f(k["raw"]), f(k["jacobi"]), f(k["block"]), f(k["sparse"]),
      it["jacobi"], it["block"], it["sparse"], f(ku["raw"]), f(ku["jacobi"]),
      ij["jacobi"], ij["block"], ij["sparse"]))
  print("%% ===== %s: balance table" % name)
  last = None
  for tag, d in r.items():
    key = [k for k in labels if tag.startswith(k)][0]
    lab = labels[key] if key != last else ""; last = key
    model = "true" if "true" in tag else ("deposited" if "deposited model" in tag else "shaken")
    rb = d["ratio_by_class"]
    b = beta(tag, out)
    print("%s & %s & %s & %s & %s & %s & %s & %s \\\\" % (
      lab, model, f(d["data_trace_spread"]), g(rb["mc"]), g(rb["sc"]),
      (("%.4f" % rb["wat"]) if rb["wat"] < 0.01 else g(rb["wat"])) if "wat" in rb else "--",
      f(d["wxc"]), f(b)))
  print("%% ===== %s: negatives / cross share / r_work" % name)
  for tag, d in r.items():
    print("%% %-50s neg %s cross %.3f r_work %.3f" % (tag, neg(tag, out), d["joint_cross_share"], d["r_work"]))
