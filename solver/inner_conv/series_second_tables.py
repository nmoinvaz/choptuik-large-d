"""Markdown tables of the #361 second-implementation runs, from the csv files that series_second.py wrote.

    python3 series_second_tables.py RUNDIR [--mutate]

RUNDIR is solver/inner_conv/data, with the csv files of series_second.py (the commands that write them are in its docstring):
series_second_build46.csv, _jtable.csv, _exc2.csv, _exc3.csv, _basin_M3.csv, _basin_M5.csv, _finite_hi.csv, _finite_down.csv,
_finite_deep*.csv, _finite_scaled_J*.csv.
Reference values are read from the repository, not typed: Delta_inf = 1.643893745125357 (README, one constant below),
START and HIER of solver/proof/certify_M.py, solver/proof/data/excited_echo_zeros_M3.csv, hp/data/delta_all.csv (D =
1000, 250, 100 as direct rows; D between 15 and 110 by a cubic spline through its dd, qd, pinned, direct rows,
whose leave-one-out error is printed).
--mutate shifts Delta_inf by 1e-9: the M = 21 difference is then 1e-9 instead of 3e-14, the check that it is below 1e-12
fails and the script exits 1.
"""
import ast
import collections
import csv
import glob
import os
import re
import sys

import numpy as np
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
DELTA_INF = 1.643893745125357
MUT = "--mutate" in sys.argv
if MUT:
    DELTA_INF += 1e-9


def literal(text, name):
    i = text.index(name + " = {")
    j = text.index("{", i)
    depth = 0
    for k in range(j, len(text)):
        depth += text[k] == "{"
        depth -= text[k] == "}"
        if depth == 0:
            return ast.literal_eval(re.sub(r"#[^\n]*", "", text[j:k + 1]))


def stored_rows():
    pts = {}
    with open(os.path.join(ROOT, "hp", "data", "delta_all.csv")) as f:
        for r in csv.DictReader(f):
            try:
                D = float(r["D"])
            except ValueError:
                continue
            if 14 <= D <= 1100 and r["kind"] in ("dd", "qd", "pinned", "direct", "chain") and r["Delta"]:
                pts[D] = float(r["Delta"][:22])
    return pts


def rd(path):
    path = os.path.join(os.path.dirname(path), "series_second_" + os.path.basename(path))
    return list(csv.DictReader(open(path))) if os.path.exists(path) else []


def main(d):
    cm = open(os.path.join(ROOT, "solver", "proof", "certify_M.py")).read()
    START, HIER, FPM = literal(cm, "START"), literal(cm, "HIER"), literal(cm, "FPM_ZEROS")
    bad = 0
    print("### D = infinity: the zeros against the stored ones\n")
    print("| M | A | ω/ω∞ | A − stored | ω/ω∞ − stored | stored from |")
    print("|---|---|---|---|---|---|")
    b = {int(r["M"]): r for r in rd(os.path.join(d, "build46.csv"))}
    for M in (1, 3, 5, 7):
        A, w = float(b[M]["A"]), float(b[M]["wf"])
        ref = [float(q) for q in HIER[M][-1][:2]] if M in HIER else [float(q) for q in FPM[M][:2]]
        print(f"| {M} | {A:.13f} | {w:.13f} | {A - ref[0]:.1e} | {w - ref[1]:.1e} | "
              f"{'HIER (hier.py, second solve)' if M in HIER else 'FPM_ZEROS (multiprecision zero)'} |")
    print("\n### Delta(M) at D = infinity, J = 46\n")
    print(f"Delta_inf = {DELTA_INF:.15f}. The difference changes sign with M and falls by 20 to 40 per step of 2 until the float64 floor (about 3e-14).\n")
    print("| M | Delta(M, J=46) | Delta(M) − Delta_inf | ratio to the previous M |")
    print("|---|---|---|---|")
    prev = None
    for M in sorted(b):
        dl = float(b[M]["Delta"])
        diff = dl - DELTA_INF
        print(f"| {M} | {dl:.14f} | {diff:+.1e} | {'' if prev is None else '%.2g' % abs(prev / diff)} |")
        prev = diff
    print("\n### Delta(M, J) − Delta_inf, J raised (blank: Newton did not return to the zero)\n")
    rows = rd(os.path.join(d, "jtable.csv"))
    Ms = sorted({int(r["M"]) for r in rows})
    Js = sorted({int(r["J"]) for r in rows})
    tab = {(int(r["M"]), int(r["J"])): float(r["Delta"]) for r in rows}
    print("| M | " + " | ".join(f"J={J}" for J in Js) + " |")
    print("|---|" + "---|" * len(Js))
    for M in Ms:
        print(f"| {M} | " + " | ".join("" if (M, J) not in tab else "%.1e" % (tab[(M, J)] - DELTA_INF) for J in Js) + " |")
    print("\n### The excited zeros at M = 3 (solver/proof/data/excited_echo_zeros_M3.csv)\n")
    ex = {r["tag"]: r for r in csv.DictReader(open(os.path.join(ROOT, "solver", "proof", "data", "excited_echo_zeros_M3.csv")))}
    print("| zero | J range | A (mean ± spread over J) | A stored | w/winf (mean ± spread) | w stored |")
    print("|---|---|---|---|---|---|")
    for name, tag in (("second", "e2b"), ("third", "ez1b")):
        rr = [r for r in rd(os.path.join(d, "exc2.csv" if name == "second" else "exc3.csv")) if int(r["J"]) >= 66]
        A = np.array([float(r["A"]) for r in rr]); W = np.array([float(r["wf"]) for r in rr])
        print(f"| {name} | {rr[0]['J']}–{rr[-1]['J']} | {A.mean():.10f} ± {A.max() - A.min():.0e} | {float(ex[tag]['A']):.10f} | "
              f"{W.mean():.10f} ± {W.max() - W.min():.0e} | {float(ex[tag]['w']):.10f} |")
    print("\n### Starts 10% away\n")
    for M in (3, 5):
        rr = rd(os.path.join(d, f"basin_M{M}.csv"))
        same = sum(r["same"] == "1" for r in rr)
        others = collections.Counter(("%.3f" % float(r["wf"])) for r in rr if r["same"] != "1" and r["wf"])
        print(f"* M = {M}: {same} of {len(rr)} starts return to the same zero; the others end at w/winf = " +
              ", ".join(f"{k} ({v})" for k, v in sorted(others.items(), key=lambda kv: -kv[1])) +
              f", {sum(not r['wf'] for r in rr)} failed.")
    # ---- finite D
    pts = stored_rows()
    Ds = np.array(sorted(pts))
    cs = CubicSpline(Ds, [pts[x] for x in Ds])
    loo = []
    for k in range(5, len(Ds) - 5, 31):
        m = np.ones(len(Ds), bool); m[k] = False
        loo.append(abs(CubicSpline(Ds[m], [pts[x] for x in Ds[m]])(Ds[k]) - pts[Ds[k]]))
    print("\n### Delta(D) at D = 1000, 250, 100: difference to the stored direct rows\n")
    t2 = collections.defaultdict(dict)
    for r in csv.reader(open(os.path.join(d, "series_second_finite_hi.csv"))):
        try:
            D = float(r[0])
        except ValueError:
            continue
        if D in (1000.0, 250.0, 100.0):
            t2[(int(r[1]), int(r[2]))][D] = float(r[3]) - pts[D]
    print("| M | J | D=1000 | D=250 | D=100 |")
    print("|---|---|---|---|---|")
    for (M, J), v in sorted(t2.items()):
        print(f"| {M} | {J} | " + " | ".join("%+.1e" % v[D] if D in v else "" for D in (1000.0, 250.0, 100.0)) + " |")
    # ---- down scan
    print("\n### Delta(D) down to D = 15: Delta(M, J) − stored (spline; leave-one-out error %.0e)\n" % max(loo))
    by = collections.defaultdict(dict)
    for f in sorted(glob.glob(os.path.join(d, "series_second_finite_down.csv")) + glob.glob(os.path.join(d, "series_second_finite_deep*.csv")) + glob.glob(os.path.join(d, "series_second_finite_scaled_J*.csv"))):
        for r in csv.reader(open(f)):
            try:
                D = float(r[0])
            except ValueError:
                continue
            by[round(D, 6)][(int(r[1]), int(r[2]))] = (float(r[3]), float(r[7]), r[4])
    keys = sorted({k for v in by.values() for k in v if (k[0] == 15 and k[1] in (46, 62, 80, 120, 160)) or (k[0] == 21 and k[1] in (46, 80))})
    print("| D | " + " | ".join(f"M={M} J={J}" for M, J in keys) + " | ε/R² |")
    print("|---|" + "---|" * (len(keys) + 1))
    for D in sorted(by, reverse=True):
        if D == 100.0 or D < 15:
            continue
        cells = []
        for k in keys:
            cells.append("" if k not in by[D] else "%+.0e" % (by[D][k][0] - float(cs(D))))
        e2 = by[D][(15, 80)][1] if (15, 80) in by[D] else [v[1] for v in by[D].values()][0]
        print(f"| {D:g} | " + " | ".join(cells) + f" | {e2:.2f} |")
    print("\n### Smallest D with Delta(M = 15, J) within a tolerance of the stored value, every larger D of the scan within it too\n")
    print("| J | 1e-10 | 1e-8 | 1e-6 | scan ends at |")
    print("|---|---|---|---|---|")
    for J in (46, 62, 80, 120, 160):
        ds = sorted((D for D in by if (15, J) in by[D] and D < 100), reverse=True)
        cells = []
        for tol in (1e-10, 1e-8, 1e-6):
            ok = [D for D in ds]
            lowest = None
            for D in ds:
                if abs(by[D][(15, J)][0] - float(cs(D))) < tol:
                    lowest = D
                else:
                    break
            cells.append("" if lowest is None else f"{lowest:g}")
        print(f"| {J} | " + " | ".join(cells) + f" | last row computed: D = {min(ds):g} |")
    f9 = os.path.join(d, "series_second_finite_scaledM9_J160.csv")
    if os.path.exists(f9):
        print("\n### M = 9, J = 160 (scaled units, chord steps): the same scan to lower D; M = 9 itself is off by 1e-6 to 1e-4 here\n")
        print("| D | Delta(M=9, J=160) | minus stored (spline) | ε/R² | Newton step at the end |")
        print("|---|---|---|---|---|")
        for r in csv.reader(open(f9)):
            try:
                D = float(r[0])
            except ValueError:
                continue
            if D < 15 or D == 100:
                continue
            print(f"| {D:g} | {float(r[3]):.10f} | {float(r[3]) - float(cs(D)):+.1e} | {float(r[7]):.2f} | {float(r[8]):.0e} |")
    # the check: Delta(M = 21, J = 46) is within 1e-12 of Delta_inf (the sum of the M and J errors is 3e-14)
    d21 = float(b[21]["Delta"]) - DELTA_INF
    if abs(d21) > 1e-12:
        print(f"\nFAIL: Delta(21, 46) - Delta_inf = {d21:.1e}")
        bad = 1
    return bad


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
