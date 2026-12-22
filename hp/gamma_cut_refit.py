#!/usr/bin/env python3
"""#1207: gamma(D) on the cut formula's variable zeta over every gamma in main, #1203's grid and the large-D values, and
the score of hp/gamma_cut_fit.py's posted predictions.

    gamma(D) = sum_{k=0}^{K} c_k T_k(2 zeta - 1),   zeta and u of hp/gamma_cut_fit.py,   gamma(infinity) = 1/2 imposed.

    cd hp && python3 gamma_cut_refit.py table --raw CLONE [--largeD FILE] [--verify]   data/gamma_cut_inputs.csv
    cd hp && python3 gamma_cut_refit.py score [--mutate=swap]             the posted predictions
    cd hp && python3 gamma_cut_refit.py plants [--mutate=truth]           planted truths (run before any real fit)
    cd hp && python3 gamma_cut_refit.py register                          held-out predictions, no measured value read
    cd hp && python3 gamma_cut_refit.py heldout [--mutate=shift]          the registered predictions scored
    cd hp && python3 gamma_cut_refit.py real [--mutate=row|limit]         the refit, D = 3, the 1/n coefficients
    cd hp && python3 gamma_cut_refit.py structure [--mutate=cut|agree]    gamma against Delta: cut end, terms
    cd hp && python3 gamma_cut_refit.py frontier                          predictions below the lowest D, on the plants too
    cd hp && python3 gamma_cut_refit.py frontier-score [--mutate=shift]   them against data/gamma_all.csv
    cd hp && python3 gamma_cut_refit.py verify [--mutate=cell]            every part recomputed against the CSV (5 min)
Each command but table and verify writes its rows of data/gamma_cut_refit.csv (column part). Each exits 1 when one of its
rules fails, and each --mutate must make it exit 1. The fits are weighted least squares by the normal equations at 640 bits
(python-flint, midpoints), as hp/formula_cut_refit.py. frontier-score runs again when the reading at D 3.00696875 is in.

Data. One row per D, the one of smallest sigma: data/gamma_all.csv at main ad96b298, #1203's grid (raw
I1203-mm5/grid/grid_gamma.csv, tau-mapped grid at M' 128) and the values at D 250 to 2000 (raw I1207-mac/gamma_largeD.jsonl).
sigma is a stated size of the row's error, not a bound:
  own         |gamma(M) - gamma(next lower M)| where the row has it, at least 1e-12
  tilted      one M only: the M 320 to 384 changes measured at six D, interpolated log-linearly in D
  stretched   one M' only: 2e-9 (the measured M' 256 to 320 changes are 1.3e-9 to 1.7e-9)
  M48         one M, D 4.25 to 8.2: ten times Delta's change from M 48 to 64 at that D (measured pairs put gamma's change
              at 0.4 to 10 times Delta's), at least 1e-14
  M96         D 3.6: 1e-8 (the neighbours' changes are 3.8e-9 and 8.4e-8)
  dd          D 8.25 to 61: 3e-15 below D 56.5 and 6e-14 above, the rows' scatter about a joint fit in 1/n
  floor       D 250 up: 1e-20, the scatter of the values about their own series in 1/n. A floor, not their error
D is read as the double of its string (the solves' D); at sigma >= 3e-15 the reading does not matter, and D 250 up are
integers.

Fit choices: n_s in {-14, -16, -18.2, -22} x sigma in {A, B} x K in {K* - 1, K*, K* + 1}. A is the sigma above; B is A
floored at 1e-10, which stops the large-D rows from setting the low-D fit. K* is the K in 6..44 of smallest leave-one-out rms
of r / sigma (from the hat matrix, exact for a linear fit). The value is the median of the 24 fits, +- half their range: a
spread over fit choices, not an error bar. n_s -9 and -11 are not used: the ratios of the large-D rows' own 1/n coefficients,
seen before this was written, already exceed 15.

Rules, written before any fit of this script to real data:
  PLANTS  Four truths sampled at the rows' D with gaussian noise of sigma A:
            T1  the series of hp/gamma_cut_fit.py's central posted fit (n_s -9 or -11): a square root at D = 3
            T2  the rational gamma formula: analytic at D = 3
            T3  (1/2) ((n - 1) / (n + 18.2))^(1/4): zero at D = 3, by a power
            T4  (1/2) / (1 + 0.47 log(1 + 19.2 / (n - 1))): zero at D = 3, by a logarithm
          (a) interior: at each target inside the data's range and for lambda_1 and lambda_2, the recovered value lies within
              the plant run's own half range (floored at 1e-9, for the coefficients at 1e-6) or within 3 times the largest
              sigma of the two rows around the target. A plant that fails stops the refit from being quoted there.
          (b) D = 3: gamma(3) is quoted as determined only if all four plants recover it within their half range (floored at
              1e-9). Otherwise the real run's value is a spread over fit choices and nothing more.
          --mutate=truth compares T3's recovered values with T4's truth: (a) must fail.
  REAL    max |r| / sigma of the median fit at most 3.5. --mutate=row moves the D 3.7 row by 20 sigma and --mutate=limit
          imposes gamma(infinity) = 0.5 + 1e-6: each must exceed 3.5.
  COEFFICIENTS  lambda = 1/gamma = 2 + l1/n + l2/n^2 + ...: "reproduced" when the refit's median lies within its half range
          (at least 1e-6) of the value from the large-D rows' own series. The run without those rows is scored too.
  HELD OUT  Fits of the rows with D >= 3.02 predict gamma at the eight D of LOWEST; `register` writes them without reading a
          measured value, and `heldout` scores them. The form extrapolates below its fitted range only if all eight are within
          the half range and every half range is at most 0.01. Forecast (2026-12-22): it does not, more than half of the eight
          miss. The same run on the four plants says what a hit or a miss means.
  FRONTIER  Written 2026-12-22 03:14 UTC, before main past ad96b298 was fetched. The 24 fits of all rows predict gamma at D
          3.00703125 and 3.00696875, below the lowest row, 3.00759375. Inside when the miss is at most the half range; since
          the reading's own error is about 2e-9, a miss of at most 3 times that is "inside the reading's error" when the half
          range is smaller. Forecast: both inside. The same two D on the four plants say how often a truth of each kind passes.
  STRUCTURE  (cut end) the same reading for gamma, lambda and Delta at the same D with the same sigma: a series in 1/n on
          D >= 24, the ratios r_k = a_k / a_(k-1) of its readable orders, a line in 1/k over their upper half, its intercept
          n_s (the ratio method, C. Domb and M. F. Sykes, Proc. R. Soc. Lond. A 240, 214 (1957)). Plants sqrt(1 - n_s/n) with
          n_s -13, -18.2 and -24, 40 noise draws each. "Same cut end" if gamma's reading minus Delta's is smaller than half
          the distance between neighbouring plants' readings; --mutate=cut replaces gamma by the -13 plant and must fail.
          Amendment A1 (2026-12-22, after a first run on the real rows read Delta at -26.4): an order is readable only if it
          agrees between the fits K and K + 1 to 1% and its formal standard error is at most 1% of it. Without the second
          condition the rule took orders whose error exceeds 100%, since two over-long neighbouring fits carry the same noise
          (--mutate=agree is that first rule: Delta's reading must then miss #1205's -18.0 by more than half the plants'
          distance, and the run exits 1).
          (terms) the smallest K whose fit has max |r| / sigma <= 3.5, for gamma and for Delta at the same D >= 3.044375,
          sigma and n_s. "Same count" if the two differ by at most 2. Post hoc: Delta again with sigma times the ratio of the
          two curves' ranges over those D, and gamma on all its D.
"""
import ast
import csv
import io
import json
import math
import os
import random
import subprocess
import sys
from decimal import Decimal

_argv, sys.argv = sys.argv, sys.argv[:1]                 # gamma_cut_fit reads its options from sys.argv at import
import gamma_cut_fit as G                                # noqa: E402
sys.argv = _argv
from flint import arb, arb_mat, arb_series, ctx         # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
INPUTS = os.path.join(HERE, "data", "gamma_cut_inputs.csv")
OUT = os.path.join(HERE, "data", "gamma_cut_refit.csv")
BITS = 640
ctx.prec = BITS
NSS = ["-14", "-16", "-18.2", "-22"]
MODES = ("A", "B")
KS = range(6, 45)
FLOOR_B = 1e-10
MAXR = 3.5
DATA_REV = "ad96b298"                                    # main, before the reading at D 3.00703125
GRID = "I1203-mm5/grid/grid_gamma.csv"
GRID_REV = "3cd85afb0"
LARGE = "I1207-mac/gamma_largeD.jsonl"
LOW_CUT = 3.02
LOWEST = ["3.015", "3.011", "3.01", "3.00915625", "3.00884375", "3.00784375", "3.00771875", "3.00759375"]
FRONTIER = ["3.00703125", "3.00696875", "3.00646875", "3.00621875"]
TARGETS = ["3.0", "3.002", "3.005", "3.013", "3.0175", "3.0325", "3.0475", "3.0875", "3.25", "3.55", "3.85", "4.1", "100"]
COEF = ("l1", "l2")
POSTED = [("3.05", "0.163266", 4.0e-4), ("3.1", "0.200477", 8.2e-4), ("3.2", "0.248606", 2.0e-4), ("3.3", "0.280712", 4.0e-5),
          ("3", "0.07", 0.13)]                         # comment 7441207844 of #1207, 2026-12-05, not to be adjusted
COLS = ["part", "item", "value", "half", "reference", "miss", "miss_over_half", "verdict", "note"]
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)


def arg(name, default=None):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


# ---------------------------------------------------------------- inputs

def git_show(repo, rev, path):
    return subprocess.run(["git", "-C", repo, "show", f"{rev}:{path}"], capture_output=True, text=True, check=True).stdout


def rows_of(name, rev=None):
    text = git_show(HERE, rev, f"hp/data/{name}") if rev else open(os.path.join(HERE, "data", name)).read()
    return list(csv.DictReader(ln for ln in text.splitlines() if not ln.startswith("#")))


def tilted_law():
    """sigma of a one-M tilted row: the measured |gamma(384) - gamma(320)|, log-linear in D, continued at its ends"""
    pts = sorted((float(r["D"]), math.log(abs(float(r["gamma_change_from_lower_M"]))))
                 for r in rows_of("gamma_tilted_lowD.csv", DATA_REV) if r["gamma_change_from_lower_M"])

    def law(D):
        i = max(0, min(len(pts) - 2, sum(p[0] <= D for p in pts) - 1))
        (x0, y0), (x1, y1) = pts[i], pts[i + 1]
        return math.exp(y0 + (y1 - y0) * (D - x0) / (x1 - x0))
    return law


def make_table(raw, large):
    law = tilted_law()
    low = rows_of("delta_dd_lowD.csv", DATA_REV)
    d48 = {}
    for r in low:
        d48.setdefault(float(r["D"]), {})[int(r["M"])] = (float(r["Delta_hi"]), float(r["Delta_lo"] or 0))
    cand = []

    def put(D, M, g, sigma, rule, kind, source):
        cand.append(dict(D=D, M=M, gamma=g, sigma=f"{sigma:.2e}", sigma_rule=rule, kind=kind, source=source))
    for r in rows_of("gamma_all.csv", DATA_REV):
        D, own = float(r["D"]), None
        if "gamma dM:cross-check" in r["err_terms"]:
            own = float(r["err_terms"].split("gamma dM:cross-check:")[1].split(";")[0])
        k = r["kind"]
        if k == "dd":
            put(r["D"], r["M"], r["gamma"], 3e-15 if D < 56.5 else 6e-14, "dd", k, r["source"])
        elif own is not None:
            put(r["D"], r["M"], r["gamma"], max(own, 1e-12), "own", k, r["source"])
        elif k == "tilted":
            put(r["D"], r["M"], r["gamma"], law(D), "tilted", k, r["source"])
        elif k == "stretched":
            put(r["D"], r["M"], r["gamma"], 2e-9, "stretched", k, r["source"])
        elif k == "lowD" and r["M"] == "48" and D > 4:
            (a, b), (c, d) = d48[D][64], d48[D][48]
            put(r["D"], r["M"], r["gamma"], max(10 * abs((a - c) + (b - d)), 1e-14), "M48", k, r["source"])
        elif k == "lowD" and r["D"] == "3.6":
            put(r["D"], r["M"], r["gamma"], 1e-8, "M96", k, r["source"])
    for r in csv.DictReader(io.StringIO(git_show(raw, GRID_REV, GRID))):
        if r["Mprime"] == "128":
            put(r["D"], "128", r["gamma"], max(abs(float(r["gamma_change"])), 1e-12), "own", "grid", GRID + ":" + r["source"].split("/", 1)[1])
    lines = open(large).read().splitlines() if large else git_show(raw, "origin/main", LARGE).splitlines()
    for i, ln in enumerate(lines, 1):
        r = json.loads(ln)
        assert r["mutate"] == "none", f"line {i} is a control run"
        put(r["D"], str(r["M"]), r["gamma"], 1e-20, "floor", "large", f"{LARGE}:{i}")
    best = {}
    for c in cand:
        D = round(float(c["D"]), 9)
        if D not in best or float(c["sigma"]) < float(best[D]["sigma"]):
            best[D] = c
    delta = {round(float(r["D"]), 9): r["Delta"] for r in rows_of("delta_all.csv", DATA_REV)}
    out = []
    for D in sorted(best):
        out.append({**best[D], "Delta": delta.get(D, "") if D >= 3.044 else ""})
    return out


def cmd_table():
    cols = ["D", "M", "gamma", "sigma", "sigma_rule", "kind", "source", "Delta"]
    t = make_table(arg("--raw", os.path.join(HERE, "..", "..", "choptuik-large-d-raw")), arg("--largeD"))
    buf = io.StringIO()
    w = csv.DictWriter(buf, cols, lineterminator="\n")
    w.writeheader()
    w.writerows(t)
    if "--verify" in sys.argv:
        same = buf.getvalue() == open(INPUTS).read()
        print(f"table: {len(t)} rows, {'equal to' if same else 'DIFFERENT from'} data/gamma_cut_inputs.csv")
        return same
    open(INPUTS, "w").write(buf.getvalue())
    rules = {}
    for r in t:
        rules.setdefault(r["sigma_rule"], []).append(r)
    print(f"wrote {INPUTS}: {len(t)} D from {t[0]['D']} to {t[-1]['D']}")
    for k, v in rules.items():
        s = [float(r["sigma"]) for r in v]
        print(f"  {k:9s} {len(v):3d} rows, D {v[0]['D']} to {v[-1]['D']}, sigma {min(s):.1e} to {max(s):.1e}")
    return True


class Row:
    def __init__(self, D, y, sigma, tag="", delta=None):
        self.D, self.y, self.sigma, self.tag, self.delta = D, y, sigma, tag, delta
        self.d = float(D)


def load():
    out = []
    for r in csv.DictReader(open(INPUTS)):
        y = arb(float(r["gamma"])) if r["kind"] in ("dd", "lowD", "highM", "tau", "grid") else arb(r["gamma"])
        out.append(Row(r["D"], y.mid(), float(r["sigma"]), r["kind"], arb(r["Delta"]).mid() if r["Delta"] else None))
    return out


# ---------------------------------------------------------------- the fit

def zeta(D, ns):
    n = arb(float(D)) - 2
    u = (2 * n - (1 + ns)) / (1 - ns)
    return 1 / (u + (u * u - 1).sqrt())


def ns_of(s):
    return arb(s).mid()


def cheb(x, k):
    T = [arb(1), x]
    for _ in range(k - 1):
        T.append(2 * x * T[-1] - T[-2])
    return T[:k + 1]


def mids(M):
    return arb_mat([[M[i, j].mid() for j in range(M.ncols())] for i in range(M.nrows())])


class Fits:
    """every K at one n_s and one set of sigmas: gamma = limit + sum_{k>=1} c_k (T_k - (-1)^k), so gamma(infinity) = limit exactly.
    limit None leaves c_0 free (the terms fit of Delta)"""

    def __init__(self, rows, ns, sig, limit="0.5", kmax=max(KS), values=None):
        self.rows, self.ns, self.limit = rows, ns, None if limit is None else arb(limit)
        ys = values if values is not None else [r.y for r in rows]
        A = []
        for r, s in zip(rows, sig):
            T = cheb(2 * zeta(r.D, ns) - 1, kmax)
            col = T if limit is None else [T[k] - (1 if k % 2 == 0 else -1) for k in range(1, kmax + 1)]
            A.append([c / arb(s) for c in col])
        self.A = mids(arb_mat(A))
        self.b = mids(arb_mat([[(y if limit is None else y - self.limit) / arb(s)] for y, s in zip(ys, sig)]))
        At = self.A.transpose()
        self.N, self.g = mids(At * self.A), mids(At * self.b)

    def width(self, K):
        return K + 1 if self.limit is None else K

    def solve(self, K, loo=False):
        """(coefficients c_0..c_K, r / sigma, leave-one-out r / sigma or None)"""
        m = self.width(K)
        N = arb_mat([[self.N[i, j] for j in range(m)] for i in range(m)])
        A = arb_mat([[self.A[i, j] for j in range(m)] for i in range(self.A.nrows())])
        g = arb_mat([[self.g[i, 0]] for i in range(m)])
        c = N.solve(g)
        assert all(float(c[i, 0].rad()) < 1e-25 * max(1.0, abs(float(c[i, 0].mid()))) for i in range(m)), f"{BITS} bits are too few at K {K}"
        c = mids(c)
        r = A * c - self.b
        res = [float(r[i, 0]) for i in range(r.nrows())]
        lo = None
        if loo:
            H = N.solve(A.transpose())
            lo = [x / float(1 - sum((A[i, j] * H[j, i] for j in range(m)), arb(0))) for i, x in enumerate(res)]
        cc = [c[i, 0] for i in range(m)]
        if self.limit is not None:
            cc = [(self.limit - sum(((1 if k % 2 == 0 else -1) * cc[k - 1] for k in range(1, K + 1)), arb(0))).mid()] + cc
        return cc, res, lo


def ev(c, D, ns):
    return sum((ci * t for ci, t in zip(c, cheb(2 * zeta(D, ns) - 1, len(c) - 1))), arb(0))


def coefficients(c, ns, order=3):
    """l1, l2 of lambda = 1/gamma = 2 + l1/n + l2/n^2 + ..., from the series of the fit in e = 1/n"""
    old, ctx.cap = ctx.cap, order + 1
    e = arb_series([0, 1])
    v = e * (1 - ns) / (2 - (1 + ns) * e)                      # 1/u
    z = v / (1 + (1 - v * v).sqrt())
    x = 2 * z - 1
    T0, T1 = arb_series([1]), x
    s = c[0] * T0 + c[1] * T1
    for ck in c[2:]:
        T0, T1 = T1, 2 * x * T1 - T0
        s = s + ck * T1
    lam = 1 / s
    out = [lam[k] for k in range(order + 1)]
    ctx.cap = old
    return out


def sigmas(rows, mode):
    return [r.sigma if mode == "A" else max(r.sigma, FLOOR_B) for r in rows]


def choices(rows, values=None, limit="0.5"):
    """the 24 fits: [(n_s string, mode, K, coefficients, max |r|/sigma, loo rms)]"""
    out = []
    ks = [k for k in KS if k < len(rows) - 6]
    for s in NSS:
        ns = ns_of(s)
        for mode in MODES:
            F = Fits(rows, ns, sigmas(rows, mode), limit=limit, kmax=max(ks) + 1, values=values)
            rms = {}
            for K in ks:
                _c, _r, lo = F.solve(K, loo=True)
                rms[K] = math.sqrt(sum(x * x for x in lo) / len(lo))
            Ks = min(ks, key=rms.get)
            for K in (Ks - 1, Ks, Ks + 1):
                c, r, _ = F.solve(K)
                out.append((s, mode, K, c, max(abs(x) for x in r), rms.get(K)))
    return out


def median_half(vals):
    v = sorted(vals)
    return v[(len(v) - 1) // 2], (v[-1] - v[0]) / 2


def predict(ch, targets):
    out = {t: median_half([ev(c, t, ns_of(s)).mid() for s, _m, _k, c, *_ in ch]) for t in targets}
    co = [coefficients(c, ns_of(s)) for s, _m, _k, c, *_ in ch]
    for i, name in enumerate(COEF, 1):
        out[name] = median_half([x[i].mid() for x in co])
    return out


# ---------------------------------------------------------------- truths

def truths():
    """{name: (function of the D string, (l1, l2))}"""
    posted_raw = G.data()
    ctx.prec = BITS
    ch, _p = G.run(posted_raw)
    cen = sorted(ch, key=lambda x: float(G.ev(x[3], 3.05, x[0])))[(len(ch) - 1) // 2]
    ns0, c0 = arb(cen[0]), cen[3]
    J = json.load(open(os.path.join(HERE, "..", "solver", "data", "formula_coefficients.json")))
    e_, f_ = ([arb(v) for v in (ast.literal_eval(J[k]) if isinstance(J[k], str) else J[k])] for k in ("e", "f"))

    def rational(x):
        num = sum((ek * x ** k for k, ek in enumerate(e_)), 0 * x)
        return num / (1 + sum((fk * x ** (k + 1) for k, fk in enumerate(f_)), 0 * x))

    def power(x):                                              # x = 1/n: ((1 - x) / (1 + 18.2 x))^(1/4) / 2
        return ((1 - x) / (1 + arb("18.2") * x)).sqrt().sqrt() / 2

    def logarithm(x):
        return 1 / (2 * (1 + arb("0.47") * (1 + arb("19.2") * x / (1 - x)).log()))

    def pack(f):
        old, ctx.cap = ctx.cap, 4
        lam = 1 / f(arb_series([0, 1]))
        co = [lam[1], lam[2]]
        ctx.cap = old

        def at(D):
            n = arb(float(D)) - 2
            return f(1 / n) if n != 1 else (arb(0) if f in (power, logarithm) else f(arb(1)))
        return at, co
    out = {"T1 posted fit's series": (lambda D: ev(c0, D, ns0), coefficients(c0, ns0)[1:3])}
    for name, f in (("T2 rational formula", rational), ("T3 power to zero", power), ("T4 logarithm to zero", logarithm)):
        out[name] = pack(f)
    return out


def planted_rows(rows, at, rng):
    return [Row(r.D, (at(r.D) + arb(rng.gauss(0, 1)) * arb(r.sigma)).mid(), r.sigma, r.tag) for r in rows]


# ---------------------------------------------------------------- output

def g10(x, n=12):
    return x if isinstance(x, str) else (arb(x).mid().str(n, radius=False) if isinstance(x, arb) else f"{x:.3g}")


def write(part, new):
    old = list(csv.DictReader(open(OUT))) if os.path.exists(OUT) else []
    order = ["score", "plants", "register", "heldout", "real", "coefficients", "structure", "frontier", "frontier-score"]
    keep = [r for r in old if r["part"] not in {n["part"] for n in new} and r["part"] != part] + new
    keep.sort(key=lambda r: order.index(r["part"]))
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(keep)
    print(f"wrote {len(new)} rows of {OUT}")


def rec(part, item, value, half, reference=None, verdict="", note="", digits=12):
    """value: an arb, or a decimal string kept as it is written"""
    miss = None if reference is None else arb(value) - reference
    h = float(half)
    return dict(part=part, item=item, value=g10(value, digits), half=f"{h:.2e}",
                reference="" if reference is None else g10(reference, digits),
                miss="" if miss is None else f"{float(miss):.2e}", miss_over_half="" if miss is None else f"{float(miss) / h:.3g}",
                verdict=verdict, note=note)


def finish(part, new):
    """write the part's rows; under `verify`, hand them back instead; a mutated run writes nothing"""
    if VERIFYING is not None:
        VERIFYING.extend(new)
    elif MUT is None:
        write(part, new)
    else:
        print(f"--mutate={MUT}: nothing written")


VERIFYING = None


# ---------------------------------------------------------------- commands

def cmd_score():
    """the posted predictions against #1203's grid at M' 128 (and, at D 3.3, #1070's uniform-grid M 160)"""
    meas = {r["D"]: r for r in csv.DictReader(open(INPUTS)) if r["kind"] == "grid"}
    if MUT == "swap":                                          # each D scored against the next one's measurement
        ds = sorted(meas, key=float)
        meas = {a: meas[b] for a, b in zip(ds, ds[1:] + ds[:1])}
    out, ok = [], True
    for D, v, h in POSTED:
        if D not in meas:
            out.append(rec("score", f"gamma({D})", v, h, verdict="not measured", note="posted 2026-12-05; no gamma is computed at D = 3"))
            continue
        m = meas[D]
        ref = arb(float(m["gamma"]))
        inside = abs(float(arb(v) - ref)) <= h
        ok &= inside
        out.append(rec("score", f"gamma({D})", v, h, ref, "inside" if inside else "missed",
                       f"tau-mapped grid M' 128, change from M' 96 {m['sigma']}; {m['source']}"))
    x = next(r for r in rows_of("gamma_highM_lowD.csv") if r["D"] == "3.3" and r["M"] == "160")
    ref = arb(float(x["gamma"]))
    inside = abs(float(arb(POSTED[3][1]) - ref)) <= POSTED[3][2]
    ok &= inside
    out.append(rec("score", "gamma(3.3), second code", POSTED[3][1], POSTED[3][2], ref, "inside" if inside else "missed",
                   f"uniform grid M 160 (data/gamma_highM_lowD.csv); {x['source']}"))
    for r in out:
        print(f"  {r['item']:26s} posted {r['value']:>9s} +- {r['half']}  measured {r['reference'] or '-':>16s}  miss {r['miss'] or '-':>9s}"
              f"  = {r['miss_over_half'] or '-'} of the +-  {r['verdict']}")
    finish("score", out)
    return ok


def neighbours_sigma(rows, t):
    lo = [r for r in rows if r.d <= float(t)]
    hi = [r for r in rows if r.d >= float(t)]
    return max(r.sigma for r in (lo[-1:] + hi[:1]))


def cmd_plants():
    rows = load()
    rng = random.Random(1207)
    T = truths()
    ok, d3, out = True, [], []
    names = list(T)
    for name in names:
        at, co = T[name]
        ch = choices(planted_rows(rows, at, rng))
        p = predict(ch, TARGETS)
        if MUT == "truth":
            if not name.startswith("T3"):
                continue
            at, co = T[names[3]]
        tr = {t: at(t) for t in TARGETS} | dict(zip(COEF, co))
        bad, lines = [], []
        for t, (v, h) in p.items():
            e = abs(float(v - tr[t]))
            h = float(h)
            if t in COEF:
                good = e <= max(h, 1e-6)
            elif float(t) < rows[0].d:
                good = None
            else:
                good = e <= max(h, 1e-9, 3 * neighbours_sigma(rows, t))
            if good is False:
                bad.append(t)
            lines.append(f"{t}: off {e:.1e}, half {h:.1e}{'' if good is None else ' ok' if good else ' FAIL'}")
        e3, h3 = abs(float(p['3.0'][0] - tr['3.0'])), max(float(p['3.0'][1]), 1e-9)
        d3.append(e3 <= h3)
        short = name.split()[0]
        out.append(rec("plants", f"{short} gamma(3.0)", p["3.0"][0], h3, tr["3.0"], "recovered" if d3[-1] else "NOT recovered", name[3:]))
        ok &= not bad
        print(f"{name}: interior {'PASS' if not bad else 'FAIL at ' + ', '.join(bad)}; gamma(3) truth {g10(tr['3.0'], 6)}, recovered "
              f"{g10(p['3.0'][0], 6)} +- {h3:.1e}: {'inside' if d3[-1] else 'outside'}")
        print("    K", [(s, m, K, round(mr, 2)) for s, m, K, _c, mr, _l in ch if K is not None][1::3])
        print("    " + "; ".join(lines))
        low = [r for r in planted_rows(rows, at, random.Random(1)) if r.d >= LOW_CUT] if MUT in (None, "cell") else None
        if low:
            q = predict(choices(low), LOWEST)
            hits = [abs(float(q[t][0] - tr_)) <= float(q[t][1]) for t in LOWEST for tr_ in [at(t)]]
            w = max(LOWEST, key=lambda t: abs(float(q[t][0] - at(t))))
            out.append(rec("plants", f"{short} gamma({w}), held out", *q[w], at(w), f"{sum(hits)} of 8 inside",
                           "the largest miss of the fit without the rows below 3.02; " + ("interior rule passes" if not bad else "interior rule FAILS")))
            print("    held out below 3.02:", "; ".join(f"{t}: off {abs(float(q[t][0] - at(t))):.1e}, half {float(q[t][1]):.1e}" for t in LOWEST),
                  f"-> {sum(hits)} of 8 inside")
    print(f"(a) interior: {'PASS' if ok else 'FAIL'}; (b) gamma(3) recovered by {sum(d3)} of {len(d3)} plants: "
          f"{'determined' if all(d3) else 'NOT determined by such data'}")
    finish("plants", out)
    return ok


def cmd_register():
    rows = [r for r in load() if r.d >= LOW_CUT]
    p = predict(choices(rows), LOWEST)
    out = [rec("register", f"gamma({t})", *p[t], note="predicted from the rows with D >= 3.02") for t in LOWEST]
    high = [r for r in load() if r.d < 250]
    q = predict(choices(high), ["250", "2000"])
    out += [rec("register", f"gamma({t})", *q[t], note="predicted from the rows with D < 62") for t in ("250", "2000")]
    out += [rec("register", {"l1": "lambda_1", "l2": "lambda_2"}[t], *q[t], note="predicted from the rows with D < 62") for t in COEF]
    for r in out:
        print(f"  {r['item']:18s} {r['value']:>16s} +- {r['half']}  {r['note']}")
    finish("register", out)
    return True


def large_series(rows, K=9):
    """l1, l2 and the free limit from the rows of D >= 250 alone: lambda in powers of 1/n, and the change to K - 1 as the size"""
    big = [r for r in rows if r.d >= 250]

    def fit(k, free):
        A = arb_mat([[(arb(r.d) - 2) ** (-j) for j in range(0 if free else 1, k + 1)] for r in big])
        b = arb_mat([[1 / r.y - 2] for r in big])
        At = A.transpose()
        c = mids(At * A).solve(mids(At * b))
        return [c[i, 0].mid() for i in range(c.nrows())]
    a, b = fit(K, False), fit(K - 1, False)
    f, h = fit(K - 1, True), fit(K - 2, True)
    return {"l1": (a[0], abs(a[0] - b[0])), "l2": (a[1], abs(a[1] - b[1])), "limit": (2 + f[0], abs(f[0] - h[0]))}


def cmd_heldout():
    rows = load()
    reg = [r for r in csv.DictReader(open(OUT)) if r["part"] == "register"]
    assert len(reg) == len(LOWEST) + 4, "no registered predictions: run register first"
    meas = {f"gamma({r.D})": r.y for r in rows}
    meas |= {f"gamma({r.D[:-2]})": r.y for r in rows if r.D.endswith(".0")}
    big = large_series(rows)
    meas |= {"lambda_1": big["l1"][0], "lambda_2": big["l2"][0]}
    out, inside, small = [], [], []
    for r in reg:
        v, h = arb(r["value"]), float(r["half"])
        if MUT == "shift":
            v = v + 3 * h
        ref = meas[r["item"]]
        hit = abs(float(v - ref)) <= h
        out.append(rec("heldout", r["item"], v, h, ref, "inside" if hit else "missed", r["note"]))
        if r["item"].strip("gamma()") in LOWEST:
            inside.append(hit)
            small.append(h <= 0.01)
        print(f"  {r['item']:18s} predicted {g10(v)} +- {h:.1e}  measured {g10(ref)}  miss {out[-1]['miss']} = {out[-1]['miss_over_half']} half ranges"
              f"  {out[-1]['verdict']}")
    ok = all(inside) and all(small)
    print(f"below its fitted range (D < {LOW_CUT}): {sum(inside)} of {len(inside)} inside, half range at most "
          f"{max(float(r['half']) for r in reg[:len(LOWEST)]):.1e}: the form {'extrapolates' if ok else 'DOES NOT extrapolate by the registered rule'}")
    finish("heldout", out)
    return ok if MUT else True


def cmd_frontier():
    rows = load()
    p = predict(choices(rows), FRONTIER)
    out = [rec("frontier", f"gamma({t})", *p[t], note=f"predicted from all {len(rows)} rows, the lowest at D {rows[0].D}") for t in FRONTIER]
    rng = random.Random(1207)
    for name, (at, _co) in truths().items():
        q = predict(choices(planted_rows(rows, at, rng)), FRONTIER)
        out += [rec("frontier", f"{name.split()[0]} gamma({t})", *q[t], at(t), "inside" if abs(float(q[t][0] - at(t))) <= float(q[t][1])
                    else "outside", name[3:] + ", all rows planted") for t in FRONTIER]
    for r in out:
        print(f"  {r['item']:18s} {r['value']:>16s} +- {r['half']}  {r['note']}")
    finish("frontier", out)
    return True


def cmd_frontier_score():
    reg = [r for r in csv.DictReader(open(OUT)) if r["part"] == "frontier" and r["item"].startswith("gamma")]
    out, ok = [], True
    for r in reg:
        D = r["item"][6:-1]
        meas = [m for m in rows_of("gamma_all.csv") if m["D"] == D]
        if not meas:
            print(f"  {r['item']}: no reading in data/gamma_all.csv")
            continue
        m = max(meas, key=lambda x: int(x["M"]))
        v, h = arb(r["value"]) + (3 * max(float(r["half"]), 6e-9) if MUT == "shift" else 0), float(r["half"])
        miss = abs(float(v - arb(m["gamma"])))
        verdict = "inside" if miss <= h else "inside the reading's error" if miss <= 6e-9 else "missed"
        ok &= verdict != "missed"
        out.append(rec("frontier-score", r["item"], v, h, arb(m["gamma"]), verdict, f"{m['kind']} grid M {m['M']}, err {m['err'] or 'none'}; {m['source']}"))
        x = out[-1]
        print(f"  {r['item']:18s} predicted {g10(v)} +- {h:.1e}  measured {x['reference']}  miss {x['miss']} = {x['miss_over_half']} half ranges  {verdict}")
    finish("frontier-score", out)
    return ok and bool(out)


def cmd_real():
    rows = load()
    if MUT == "row":
        for r in rows:
            if r.D == "3.7":
                r.y = r.y + 20 * arb(r.sigma)
    ch = choices(rows, limit="0.500001" if MUT == "limit" else "0.5")
    p = predict(ch, TARGETS)
    cen = sorted((c for c in ch if c[1] == "A"), key=lambda c: c[4])
    med = cen[(len(cen) - 1) // 2]
    ok = med[4] <= MAXR
    print(f"{len(rows)} rows; fits (n_s, sigma, K, max |r|/sigma):", [(s, m, K, float(f"{mr:.3g}")) for s, m, K, _c, mr, _l in ch])
    print(f"median fit of sigma A: n_s {med[0]}, K {med[2]}, max |r|/sigma {med[4]:.3g} against {MAXR}: {'PASS' if ok else 'FAIL'}")
    out = [rec("real", f"gamma({t})", *p[t], note="inside the data" if float(t) >= rows[0].d else "below the data: extrapolated") for t in TARGETS]
    big = large_series(rows)
    for name, key in (("lambda_1", "l1"), ("lambda_2", "l2")):
        v, h = p[key]
        good = abs(float(v - big[key][0])) <= max(float(h), 1e-6)
        ok &= good
        out.append(rec("coefficients", name, v, h, big[key][0], "reproduced" if good else "not reproduced",
                       f"reference: the D >= 250 rows' own series of 9 powers of 1/n (the change from 8 powers is {float(big[key][1]):.1e})", 15))
    v, h = big["limit"]
    out.append(rec("coefficients", "lambda_infinity, free", v, h, arb(2), "", "8 powers of 1/n on the D >= 250 rows; half: the change from 7 powers", 18))
    for s in NSS:
        x = [c for c in ch if c[0] == s]
        out.append(rec("real", f"gamma(3.0), n_s {s}", *median_half([ev(c[3], "3.0", ns_of(s)).mid() for c in x]), note=f"K {[c[2] for c in x]}"))
    for r in out:
        print(f"  {r['item']:24s} {r['value']:>18s} +- {r['half']}  {r['reference']} {r['miss']} {r['verdict']} {r['note']}")
    finish("real", out)
    return ok


def ratio_reading(pts, kmax=26):
    """(n_s read, orders used): pts [(n, value, sigma)], the limit free; the readable orders of the series in 1/n"""
    best = None
    for K in range(8, kmax):
        fits = []
        for k in (K, K + 1):
            A = mids(arb_mat([[n ** (-j) / arb(s) for j in range(k + 1)] for n, _y, s in pts]))
            b = mids(arb_mat([[y / arb(s)] for _n, y, s in pts]))
            At = A.transpose()
            c = mids(mids(At * A).solve(mids(At * b)))
            r = A * c - b
            I = mids(At * A).inv()
            fits.append(([c[i, 0] for i in range(k + 1)], max(abs(float(r[i, 0])) for i in range(r.nrows())),
                         [float(I[i, i].mid().sqrt()) for i in range(k + 1)]))
        if fits[0][1] <= MAXR:
            a, b, sd = fits[0][0], fits[1][0], fits[1][2]
            N = 0
            while N + 1 < K and abs(float((a[N + 1] - b[N + 1]) / b[N + 1])) <= 0.01 and \
                    (MUT == "agree" or sd[N + 1] <= 0.01 * abs(float(b[N + 1]))):
                N += 1
            if best is None or N > best[0]:
                best = (N, b)
    if best is None or best[0] < 6:
        return None, 0
    N, a = best
    ks = list(range(max(3, N // 2 + 1), N + 1))
    x, y = [1 / k for k in ks], [float(a[k] / a[k - 1]) for k in ks]
    mx, my = sum(x) / len(x), sum(y) / len(y)
    slope = sum((p - mx) * (q - my) for p, q in zip(x, y)) / sum((p - mx) ** 2 for p in x)
    return my - slope * mx, N


def kmin(rows, ns, values, limit, scale=1.0):
    F = Fits(rows, ns, [r.sigma * scale for r in rows], limit=limit, values=values, kmax=60)
    for K in range(4, 60):
        if max(abs(x) for x in F.solve(K)[1]) <= MAXR:
            return K
    return None


def cmd_structure():
    rows = [r for r in load() if r.delta is not None]
    far = [r for r in rows if r.d >= 24]
    rng = random.Random(1205)
    out = []

    def plant(s, noise):
        x = arb(s)
        return [((arb(r.d) - 2), ((1 - x / (arb(r.d) - 2)).sqrt() / 2 + arb(rng.gauss(0, 1) * noise) * arb(r.sigma)).mid(), r.sigma) for r in far]
    bands = {}
    for s in ("-13", "-18.2", "-24"):
        reads = sorted(x for x, n in (ratio_reading(plant(s, 1)) for _ in range(40)) if x is not None)
        bands[s] = (reads[1], reads[-2]) if len(reads) >= 20 else None
        mid = reads[len(reads) // 2] if reads else float("nan")
        out.append(rec("structure", f"cut end read, plant n_s {s}", arb(mid), (reads[-1] - reads[0]) / 2, arb(s), "", f"{len(reads)} of 40 draws readable"))
    mids_ = [float(arb(r["value"])) for r in out]
    step = min(abs(a - b) for a, b in zip(mids_, mids_[1:])) / 2
    read = {}
    for name, f in (("gamma", lambda r: r.y), ("lambda", lambda r: (1 / r.y).mid()), ("Delta", lambda r: r.delta)):
        pts = plant("-13", 1) if MUT == "cut" and name == "gamma" else \
            [((arb(r.d) - 2), f(r), r.sigma * (4 if name == "lambda" else 1)) for r in far]
        read[name], N = ratio_reading(pts)
        out.append(rec("structure", f"cut end read, {name}", arb(read[name]), step, None, "", f"n_s; the ratios of the 1/n series, {N} orders readable; "
                       "half: half the distance between neighbouring plants' readings"))
    same = abs(read["gamma"] - read["Delta"]) <= step
    out.append(rec("structure", "cut end, gamma minus Delta", arb(read["gamma"] - read["Delta"]), step, None,
                   "same cut end" if same else "different cut ends", "same D >= 24, same sigma"))
    for s in NSS:
        kg, kd = kmin(rows, ns_of(s), None, "0.5"), kmin(rows, ns_of(s), [r.delta for r in rows], None)
        # constants fitted: gamma K (its limit is imposed), Delta K + 1
        out.append(dict(part="structure", item=f"terms at n_s {s}", value=str(kg), half="", reference=str(kd), miss=str(kg - kd), miss_over_half="",
                        verdict="same count" if abs(kg - kd) <= 2 else "different counts",
                        note=f"smallest K with max |r|/sigma <= 3.5, gamma against Delta, {len(rows)} D from {rows[0].D}, gamma's sigma"))
    span = [max(v) - min(v) for v in ([float(r.y) for r in rows], [float(r.delta) for r in rows])]
    everything = load()
    for s in NSS:
        kd = kmin(rows, ns_of(s), [r.delta for r in rows], None, span[1] / span[0])
        kg = kmin(everything, ns_of(s), None, "0.5")
        out.append(dict(part="structure", item=f"terms at n_s {s}, post hoc", value=str(kg), half="", reference=str(kd), miss="", miss_over_half="",
                        verdict="", note=f"value: gamma on all {len(everything)} D; reference: Delta with sigma times {span[1] / span[0]:.2f}, the ratio of the ranges"))
    if MUT == "agree":
        same = abs(read["Delta"] + 18.0) <= step
    for r in out:
        print(f"  {r['item']:32s} {r['value']:>18s} {r['half']:>9s} {r['reference']:>8s} {r['miss']:>9s} {r['verdict']}  {r['note']}")
    finish("structure", out)
    return same


def cmd_verify():
    global VERIFYING
    stored = list(csv.DictReader(open(OUT)))
    VERIFYING = []
    for f in (cmd_score, cmd_plants, cmd_register, cmd_heldout, cmd_real, cmd_structure, cmd_frontier, cmd_frontier_score):
        f()
    new = [{k: str(v) for k, v in r.items()} for r in VERIFYING]
    VERIFYING = None
    if MUT == "cell":
        stored[0]["value"] += "1"
    key = lambda r: (r["part"], r["item"])  # noqa: E731
    a, b = {key(r): r for r in stored}, {key(r): r for r in new}
    diff = [k for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)]
    print(f"verify: {len(stored)} stored rows, {len(diff)} differ", diff[:5])
    return not diff


def main():
    cmds = dict(table=cmd_table, score=cmd_score, plants=cmd_plants, register=cmd_register, real=cmd_real, heldout=cmd_heldout,
                structure=cmd_structure, frontier=cmd_frontier,
                verify=cmd_verify)
    cmds["frontier-score"] = cmd_frontier_score
    name = next((a for a in sys.argv[1:] if a in cmds), None)
    if name is None:
        sys.exit(__doc__)
    sys.exit(0 if cmds[name]() else 1)


if __name__ == "__main__":
    main()
