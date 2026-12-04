#!/usr/bin/env python3
"""The ratio estimator of singularity_type.py (the lstsq of #1182) in float64, through la.lstsq and in exact rational arithmetic,
on the series behind the quoted numbers of notes/LARGE_D_WALL.md "The gauge rate's own series fold at the same point".

    cd hp && python3 ratio_fit_exact.py RAWDIR [--mutate=mu|planted]       exit 0 iff every criterion below holds

RAWDIR is a clone of the raw-data repository (I603-win2/chain_nsr, as lam_singularity.py). The series are those of the 42 bases
of data/lam_singularity.json (jets that the raw repository gained later are left out). Each route runs lam_singularity.py's
`real` and `planted` commands with ratio_fit's solver replaced:
  f64    np.linalg.lstsq on the float64 design (columns 1, 1/k, 1/k^2) and ratios, the site of the float64 audit (#1175)
  la     la.lstsq: double-double QR, rounded once (the route of singularity_type.ratio_fit)
  exact  the normal equations in Fractions on the same float64 inputs
  prod   singularity_type.ratio_fit as it is, which must equal la bit for bit
The estimator keeps a0 and a1 (s = 1/a0, mu = -1 - a1/a0) and drops a2, which is 0 for a pure power law and is the component the
audit found wrong at 3e-3 relative; this script measures the quoted s and mu, not a2.

Criteria (fixed before the first run). Pass when
  1. the planted problem (y = 2 - 3/k + 1/k^2 at k = 2, 4, 8, 16, 32, 64: exact dyadic, zero residual) returns (2, -3, 1) exactly in the
     exact route (rational equality) and to 1e-12 in la and f64;
  2. in every route the base set that meets the criterion (real: "hits", and the verdict) and the bases that discriminate (planted) equal
     the stored ones;
  3. in every route the eight ratio items of the check lam_singularity (the ends of D* = D0 + s at 1e-4 and of mu at 1e-3, for lam_g and
     for Delta, over the hits) lie within half a unit of the quoted values;
  4. the margin of each of those eight items, unit / |route's item - exact route's item|, is at least 10 for f64 and for la (the bar of
     solver/proof/float64_audit.py: OK from 10, WATCH from 1, BAD below 1);
  5. prod equals la in every number of both JSON outputs.
Controls: --mutate=mu moves a1 of every f64 solution by 2e-3 a0 (mu by -2e-3: criteria 3 and 4 must fail); --mutate=planted moves one
planted value by 1e-9 (criterion 1 must fail). Each exits 1."""
import contextlib
import io
import json
import math
import os
import sys
import tempfile
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
RAW = next((a for a in sys.argv[1:] if not a.startswith("--")), None)
MUTATE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
if RAW is None:
    print(__doc__)
    sys.exit(2)
STORED_REAL = os.path.join(HERE, "data", "lam_singularity.json")
STORED_PLANTED = os.path.join(HERE, "data", "lam_singularity_planted.json")
sys.argv = [sys.argv[0], "real", RAW]                       # lam_singularity.py reads sys.argv[2:] when imported
import lam_singularity as LS  # noqa: E402

ST = LS.ST
# the quoted ends (notes/LARGE_D_WALL.md): lam_g and Delta, estimator "ratio": D* low, high (1e-4), mu low, high (1e-3)
QUOTED = {("lam", "D*"): (259.9028, 259.9033, 1e-4), ("lam", "mu"): (0.508, 0.551, 1e-3),
          ("delta", "D*"): (259.9029, 259.9033, 1e-4), ("delta", "mu"): (0.504, 0.541, 1e-3)}
BAR_OK = 10.0


def solve_f64(A, y):
    x = np.linalg.lstsq(A, y, rcond=None)[0]
    if MUTATE == "mu":
        x = x.copy()
        x[1] += 2e-3 * x[0]
    return x


def solve_exact(A, y):
    """the minimiser of |A x - y|^2 over the float64 inputs, in Fractions (normal equations, Gauss-Jordan), rounded once"""
    R = [[Fraction(float(v)) for v in row] for row in A]
    Y = [Fraction(float(v)) for v in y]
    n = len(R[0])
    S = [[sum(r[j] * r[k] for r in R) for k in range(n)] for j in range(n)]
    b = [sum(r[j] * yy for r, yy in zip(R, Y)) for j in range(n)]
    for j in range(n):
        p = next(i for i in range(j, n) if S[i][j] != 0)
        S[j], S[p], b[j], b[p] = S[p], S[j], b[p], b[j]
        for i in range(n):
            if i != j and S[i][j] != 0:
                f = S[i][j] / S[j][j]
                S[i] = [u - f * v for u, v in zip(S[i], S[j])]
                b[i] -= f * b[j]
    return np.array([float(b[j] / S[j][j]) for j in range(n)]), [b[j] / S[j][j] for j in range(n)]


class Meter:
    """wraps a solver: counts the windows and keeps the largest relative differences of a0, a1, a2 from the exact route"""

    def __init__(self, solve):
        self.solve, self.n, self.worst = solve, 0, np.zeros(3)

    def __call__(self, A, y):
        x = np.asarray(self.solve(A, y), dtype=float)
        e = solve_exact(A, y)[0]
        self.n += 1
        self.worst = np.maximum(self.worst, np.abs(x - e) / np.maximum(np.abs(e), 1e-300))
        return x


ORIG_RATIO, ORIG_DLOG, ORIG_JETS = ST.ratio_fit, ST.dlog_fit, LS.jets
_cache = {}


def dlog_cached(c):
    """dlog_fit does not use lstsq: its result for a series is computed once for the three routes"""
    k = tuple(str(x) for x in c)
    if k not in _cache:
        _cache[k] = ORIG_DLOG(c)
    return _cache[k]


def run(solve):
    """lam_singularity.py's real and planted commands on the 42 stored bases with ratio_fit solving by `solve` (None: as it is)"""
    keep = {round(float(k), 4) for k in json.load(open(STORED_REAL))["bases"]}
    LS.jets = lambda raw: [f for f in ORIG_JETS(raw) if round(float(f.rsplit("_D", 1)[1][:-4]), 4) in keep]
    ST.dlog_fit = dlog_cached
    meter = None
    if solve is None:
        ST.ratio_fit = ORIG_RATIO
    else:
        meter = Meter(solve)
        ST.ratio_fit = lambda c: ORIG_RATIO(c, solve=meter)
    out = []
    with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
        for cmd, name in ((LS.cmd_planted, "planted"), (LS.cmd_real, "real")):
            LS.args.clear()
            LS.args["json"] = os.path.join(d, name + ".json")
            if name == "real":
                LS.args["planted"] = os.path.join(d, "planted.json")
            cmd(RAW)
            out.append(json.load(open(LS.args["json"])))
    return out, meter


def items(real):
    """the eight ratio items: (series, quantity) -> (low, high) over the hits"""
    hits = set(real["hits"])
    H = [(float(k), v) for k, v in real["bases"].items() if float(k) in hits]
    res = {}
    for ser in ("lam", "delta"):
        ds = [D + v[ser]["ratio"][0] for D, v in H]
        mu = [v[ser]["ratio"][1] for D, v in H]
        res[(ser, "D*")], res[(ser, "mu")] = (min(ds), max(ds)), (min(mu), max(mu))
    return res


def planted_problem():
    k = np.array([2.0, 4.0, 8.0, 16.0, 32.0, 64.0])
    A = np.column_stack([np.ones_like(k), 1 / k, 1 / k ** 2])
    y = 2 - 3 / k + 1 / k ** 2
    if MUTATE == "planted":
        y = y.copy()
        y[2] += 1e-9
    xe, fe = solve_exact(A, y)
    xl = ST.ratio_solve(A, y)
    xf = np.linalg.lstsq(A, y, rcond=None)[0]
    exact = fe == [Fraction(2), Fraction(-3), Fraction(1)]
    dl, df = float(np.max(np.abs(xl - [2, -3, 1]))), float(np.max(np.abs(xf - [2, -3, 1])))
    print(f"planted problem (2, -3, 1 on k = 2..64): exact route returns it {'exactly' if exact else 'NOT exactly'}; la off by {dl:.1e}, f64 by {df:.1e}")
    return exact and dl < 1e-12 and df < 1e-12


def plants():
    """the plants of singularity_type.py planted (S and P, clean and contaminated, and the near plant), where a2 is 0 up to the noise"""
    import mpmath as mp
    mp.mp.dps = ST.DPS
    cs = [ST.plant(mu, ST.S1, cont) for mu in (0.5, -1.0) for cont in (False, True)]
    s1, s2, s3, a3 = ST.NEAR
    return cs + [ST.plant(mu, s1, True, s2=s2, s3=s3, arg3=a3) for mu in (0.5, -1.0)]


def plant_report():
    """not a criterion: the same three routes on those plants, the size of the errors of s, mu and of the dropped a2"""
    cs = plants()
    ref = [ORIG_RATIO(c, solve=lambda A, y: solve_exact(A, y)[0]) for c in cs]
    for name, solve in (("la", ST.ratio_solve), ("f64", solve_f64)):
        m = Meter(solve)
        got = [ORIG_RATIO(c, solve=m) for c in cs]
        ds = max(abs(g[0] - r[0]) / abs(r[0]) for g, r in zip(got, ref))
        dm = max(abs(g[1] - r[1]) for g, r in zip(got, ref))
        print(f"plants of singularity_type.py planted ({len(cs)} series, {m.n} windows), {name:3s}: relative difference of a0, a1, a2 from exact "
              f"{m.worst[0]:.1e}, {m.worst[1]:.1e}, {m.worst[2]:.1e}; of s {ds:.1e}, of mu (absolute) {dm:.1e}")


def same(a, b):
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    return a == b


def main():
    st_real, st_pl = json.load(open(STORED_REAL)), json.load(open(STORED_PLANTED))
    res, meters = {}, {}
    for name, solve in (("exact", lambda A, y: solve_exact(A, y)[0]), ("la", ST.ratio_solve), ("f64", solve_f64), ("prod", None)):
        out, meters[name] = run(solve)
        res[name] = out
        print(f"route {name:5s}: real {len(out[1]['bases'])} bases, {len(out[1]['hits'])} meet; planted {len(out[0]['discriminating'])} discriminate"
              + (f"; {meters[name].n} windows, largest relative difference of a0, a1, a2 from exact: {meters[name].worst[0]:.1e}, "
                 f"{meters[name].worst[1]:.1e}, {meters[name].worst[2]:.1e}" if meters[name] else ""))
    ex_items = items(res["exact"][1])
    st_items = items(st_real)
    sets_ok, items_ok, margin_ok = True, True, True
    print("\nratio items (low, high)            quoted            exact route             la                      f64                     stored (other platform)")
    for key, (qlo, qhi, unit) in QUOTED.items():
        row = f"{key[0] + ' ' + key[1]:12s}"
        cells = {}
        for name in ("exact", "la", "f64"):
            lo, hi = items(res[name][1])[key]
            cells[name] = (lo, hi)
            items_ok &= abs(lo - qlo) <= unit / 2 and abs(hi - qhi) <= unit / 2
        for name in ("la", "f64"):
            for i in (0, 1):
                d = abs(cells[name][i] - cells["exact"][i])
                margin_ok &= (unit / d if d else math.inf) >= BAR_OK
        print(f"{row:34s} {qlo:.4f} {qhi:.4f}   " + "   ".join(f"{c[0]:.7f} {c[1]:.7f}" for c in (cells['exact'], cells['la'], cells['f64'], st_items[key])))
    for name in ("exact", "la", "f64"):
        p, r = res[name]                                    # run() returns [planted, real]
        r6 = lambda v: [round(x, 6) for x in v]          # noqa: E731     the bases' D are read back from files: compare to 1e-6
        sets_ok &= (r6(r["hits"]) == r6(st_real["hits"]) and r["verdict"] == st_real["verdict"]
                    and r6(p["discriminating"]) == r6(st_pl["discriminating"]))
    worst = {nm: max(abs(items(res[nm][1])[k][i] - ex_items[k][i]) / u for k, (_, _, u) in QUOTED.items() for i in (0, 1)) for nm in ("la", "f64")}
    print(f"\nlargest |item - exact item| in units of the item: la {worst['la']:.1e}, f64 {worst['f64']:.1e} (margin = 1 / that)")
    crit = {"1 planted problem": planted_problem(), "2 hits, verdict and discriminating bases equal the stored": sets_ok,
            "3 the eight ratio items round to the quoted": items_ok, "4 margins of those items >= 10": margin_ok,
            "5 prod equals la bit for bit": same(res["prod"], res["la"])}
    plant_report()
    for k, v in crit.items():
        print(f"  criterion {k}: {'PASS' if v else 'FAIL'}")
    good = all(crit.values())
    print("PASS: every criterion holds" if good else "FAIL: a criterion does not hold")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
