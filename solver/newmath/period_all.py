#!/usr/bin/env python3
"""period_all.py: one formula for the period of every echoing solution at every D (#1326, notes/PERIOD_ALL.md)

n = D - 2, x = k/n, u = 2x or, with a constant c, u = x/(x + c) (0.5 + c)/0.5 (0 to 1 on x = 0 to 0.5), v = (3/k)^(1/p) with p = 1 or 2.  Two forms,
both a polynomial in u times a polynomial in v:

  A  the corrected law:  Delta = Delta_law(k, D) exp(-m),   m = sum a_ij u^i v^j, i >= 1   (m = 0 at D = infinity, so no jump)
  B  explicit:           Delta = c0 k^(-1/2) exp(y),        y = sum b_ij u^i v^j, i >= 0   (c0 = 2 pi/sqrt(1.89506); the i = 0 terms are the D = infinity row)

A needs limit_next.py's law (a root search, 0.1 s) and the solution's state at D = infinity (solutions 1 to 50 and 55 to 100 in steps of 5).
B needs nothing else.  The terms j <= J run over i <= I - stair j.  Weights 1/max(error, FLOOR); every fit goes through la.lstsq.

    period_all.py K D                   the period (A when K has a state, else B), its error estimate, "outside its range" where that holds; D = inf allowed
    period_all.py fit [--out=FILE]      refit the stored structures from the tables: period_all_coef.csv
    period_all.py scan [--out=FILE]     every structure of the grid against the left-out solutions: period_all_scan.csv, and the shortest at each bar
    period_all.py scanc [--out=FILE]    the same grid with u = x/(x + c) rescaled to 0 to 1 (c = 0.35 to 1): period_all_scan_rational.csv
    period_all.py folds [--out=FILE]    the left-out values of the stored forms: period_all_folds.csv
    period_all.py limit [--out=FILE]    the miss at k -> infinity over the admissible fits, and the solve that decides it: period_all_limit.csv, period_all_decide.csv
    period_all.py suspects [--out=FILE] rows that stand off their neighbors: period_all_suspects.csv
    period_all.py range [--out=FILE]    values outside the fitted range (solutions 1 and 2, x above 0.5 and below 0.02): period_all_range.csv
    period_all.py forecast [--out=FILE] the values asked for, before they are solved: period_all_forecast.csv
    period_all.py est [--out=FILE]      the error estimate by region: period_all_est.csv (from folds, range and limit)
    period_all.py shortest              the fewest numbers that reach each bar on all 18 folds, from the two scan tables
    period_all.py table                 the coefficients of A and B01 as markdown tables
    period_all.py plant                 a planted table (a known formula and the rows' own errors) must be recovered
    period_all.py svg [--out=FILE]      period_all.svg
    period_all.py check [--mutate=NAME] refit, compare with the stored coefficients, left-out tests, planted table.  NAME: move (one solution's
                                        periods moved by 0.05%), labels (the labels of two solutions exchanged), coef (one stored coefficient changed),
                                        plant (a term the family cannot hold planted)

Error bars here are the worst miss over left-out solutions (not a fit error and not an enclosure) and the tables' own errors.  Needs only float64 and
python-flint-free numpy: no 80-bit longdouble."""

import csv
import math
import os
import sys

import numpy as np

OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "solver", "proof"), os.path.join(ROOT, "hp")]
import la  # noqa: E402

MUT = OPT.get("mutate", "")
np.seterr(over="ignore", divide="ignore", invalid="ignore")
STEP = 1.89506
C0 = 2 * math.pi / math.sqrt(STEP)
FLOOR = 3e-6
COEF = "solver/newmath/period_all_coef.csv"
# the stored structures: name -> (form, p, stair, I, J, J0, bar in %), chosen by `scan` as the shortest to pass the bar on the scan folds
STRUCT = {"A": ("A", 2, 0.5, 6, 4, 4, 0, 0.35), "B01": ("B", 2, 1, 5, 4, 4, 0, 1.0), "B003": ("B", 2, 0.5, 7, 3, 6, 0, 0.35)}
BAR = {"A": 0.01, "B01": 0.1, "B003": 0.03}
INBAR = {"A": 0.02, "B01": 0.13, "B003": 0.03}
CONF = {"A": 0.01, "B01": 0.1, "B003": 0.03}


def path(p):
    return os.path.join(ROOT, p)


def rd(p):
    return list(csv.DictReader(open(path(p))))


def num(s, d=float("nan")):
    try:
        return float(s)
    except (TypeError, ValueError):
        return d


class Data:
    """k, D, x, solved Delta, the law's Delta (rows of the miss table only), relative error; D = infinity rows have x = 0 and are `inf`"""

    def __init__(self, move=None, swap=None):
        t = [r for r in rd("solver/inner_conv/data/limit_miss_table.csv") if r["suspect"] != "1"]
        st = {int(r["solution"]): num(r["Delta"]) for r in rd("solver/inner_conv/data/ladder_law_states.csv")}
        self.states_all = dict(st)
        st = {k: v for k, v in st.items() if k >= 3}
        se = {int(r["solution"]): max(abs(num(r["Delta_change_at_last_M"], 0)), abs(num(r["Delta_change_at_higher_J"], 0))) / num(r["Delta"]) for r in rd("solver/inner_conv/data/ladder_law_solutions.csv")}
        self.states = st
        k = [int(r["solution"]) for r in t] + list(st)
        self.k = np.array(k, float)
        self.D = np.array([num(r["D"]) for r in t] + [np.inf] * len(st))
        self.x = np.array([num(r["x"]) for r in t] + [0.0] * len(st))
        self.d = np.array([num(r["Delta_solved"]) for r in t] + list(st.values()))
        self.law = np.array([num(r["Delta_law"]) for r in t] + list(st.values()))
        self.err = np.array([num(r["error_percent"]) / 100 for r in t] + [se.get(s, 0.0) for s in st])
        self.inf = np.isinf(self.D)
        if move:
            m = self.k == move
            self.d = np.where(m & ~self.inf, self.d * 1.0005, self.d)
        if swap:
            a, b = swap
            self.k = np.where(self.k == a, b, np.where(self.k == b, a, self.k))


def cof(st):
    return st[7] if len(st) > 7 else None


def terms(st):
    form, p, stair, I, J, J0 = st[:6]
    jmin = st[6] if len(st) > 6 else 0
    i0 = 1 if form == "A" else 0
    t = [(i, j) for j in range(jmin, J + 1) for i in range(i0, int(I - stair * j + 1e-9) + 1)]
    return t + [(0, j) for j in range(J + 1, J0 + 1)] if form == "B" else t


def basis(k, x, tm, p, c=None):
    x = np.asarray(x, float)
    u, v = 2 * x if c is None else x / (x + c) * (0.5 + c) / 0.5, (3 / np.asarray(k, float)) ** (1.0 / p)
    return np.array([u ** i * v ** j for i, j in tm]).T.reshape(len(u), len(tm))


def target(form, k, d, law):
    return np.log(law / d) if form == "A" else np.log(d * np.sqrt(k) / C0)


def predict(form, k, law, y):
    return law * np.exp(-y) if form == "A" else C0 / np.sqrt(k) * np.exp(y)


def fit(D, st, mask, floor=FLOOR):
    form, p = st[0], st[1]
    m = mask & (~D.inf if form == "A" else True)
    tm = terms(st)
    w = 1 / np.maximum(D.err[m], floor)
    A = basis(D.k[m], D.x[m], tm, p, cof(st)) * w[:, None]
    return la.lstsq(A, target(form, D.k[m], D.d[m], D.law[m]) * w, cov=False).x


def evaluate(D, st, c, mask):
    form, p = st[0], st[1]
    m = mask & ~D.inf if form == "A" else mask
    y = basis(D.k[m], D.x[m], terms(st), p, cof(st)) @ c
    return m, np.log(predict(form, D.k[m], D.law[m], y) / D.d[m])


def fold_list(which):
    take = lambda *s: [s]
    if which == "scan":
        return [("t1", [5, 6, 7, 8, 9, 10, 11, 15, 20, 30], [40, 50]), ("t2", None, [20]), ("t3", None, [6, 7])] + [(f"loo{k}", None, [k]) for k in (4, 5, 8, 9, 10, 11, 15, 30, 40)]
    if which == "edge":
        return [("loo3", None, [3]), ("down", [7, 8, 9, 10, 11, 15, 20, 30, 40, 50], [3, 4, 5, 6])]
    return [("loo6", None, [6]), ("loo7", None, [7]), ("loo10+11", None, [10, 11]), ("loo50", None, [50]), ("up", [3, 4, 5, 6, 7, 8, 9, 10, 11, 15], [20, 30, 40, 50]), ("far", [3, 4, 5, 6, 7, 8, 9, 10, 11, 15, 20], [30, 40, 50])]


def run_fold(D, st, fold, floor=FLOOR):
    name, tr, te = fold
    test = np.isin(D.k, te)
    train = np.isin(D.k, tr) if tr else ~test
    c = fit(D, st, train, floor)
    m, r = evaluate(D, st, c, test)
    return m, r


def fold_worst(D, st, folds, floor=FLOOR):
    out = {}
    for f in folds:
        try:
            m, r = run_fold(D, st, f, floor)
            out[f[0]] = float(np.abs(r).max()) * 100
        except (la.IllConditioned, ValueError, np.linalg.LinAlgError):
            out[f[0]] = float("inf")
    return out


def numbers(st):
    return len(terms(st))


def grid():
    for form in "AB":
        for p in (1, 2):
            for stair in (0, 0.5, 1, 2):
                for I in range(2, 10):
                    for J in range(1, 9 if p == 2 else 7):
                        for J0 in ((J,) if form == "A" else sorted({J, 6, 8} if p == 2 else {J, 4, 6})):
                            st = (form, p, stair, I, J, J0)
                            if 4 <= numbers(st) <= 60 and J0 >= J:
                                yield st


def _scan_one(st):
    D = _D()
    s = fold_worst(D, st, fold_list("scan"))
    c = fold_worst(D, st, fold_list("confirm"))
    ws, wc = max(s.values()), max(c.values())
    return [st[0], st[1], st[2], st[3], st[4], st[5], numbers(st), f"{ws:.5f}", f"{wc:.5f}", max(s, key=s.get)] + ([st[7]] if len(st) > 7 else [])


def _worst_both(st):
    D = _D()
    return max(fold_worst(D, st, fold_list("scan")).values()), max(fold_worst(D, st, fold_list("confirm")).values())


def grid_rational():
    for c in (0.35, 0.5, 0.7, 1.0):
        for form in "AB":
            for p in ((1, 2) if form == "A" else (2,)):
                for stair in (0, 0.5, 1, 2):
                    for I in range(3, 9):
                        for J in range(2, 6):
                            for J0 in sorted({J, 6}) if form == "B" else (J,):
                                st = (form, p, stair, I, J, J0, 0, c)
                                if 8 <= numbers(st) <= 45:
                                    yield st


def cmd_scanc(out):
    from multiprocessing import Pool
    with Pool(int(OPT.get("procs", 4))) as pool:
        rows = pool.map(_scan_one, list(grid_rational()), chunksize=8)
    write(out, ["form", "p", "stair", "I", "J", "J0", "numbers", "worst_scan_pct", "worst_confirm_pct", "worst_fold", "c"], rows)
    for form in "AB":
        for bar in (0.1, 0.03, 0.01):
            ok = sorted([r for r in rows if r[0] == form and float(r[7]) <= bar], key=lambda r: (r[6], float(r[7])))
            print(form, "bar", bar, "shortest", ok[:2])


_DATA = None


def _D():
    global _DATA
    if _DATA is None:
        _DATA = Data()
    return _DATA


def write(out, head, rows):
    f = open(path(out), "w", newline="") if out else sys.stdout
    c = csv.writer(f, lineterminator="\n")
    c.writerow(head)
    c.writerows(rows)
    if out:
        f.close()


def cmd_scan(out):
    from multiprocessing import Pool
    sts = list(grid())
    with Pool(int(OPT.get("procs", 4))) as p:
        rows = p.map(_scan_one, sts, chunksize=8)
    write(out, ["form", "p", "stair", "I", "J", "J0", "numbers", "worst_scan_pct", "worst_confirm_pct", "worst_fold"], rows)
    for form in "AB":
        for bar in (0.1, 0.03, 0.01):
            ok = sorted([r for r in rows if r[0] == form and float(r[7]) <= bar], key=lambda r: (r[6], float(r[7])))
            print(form, "bar", bar, "shortest", ok[:3])
        ok = sorted([r for r in rows if r[0] == form and r[6] < 30], key=lambda r: float(r[7]))
        print(form, "best with fewer than 30 numbers", ok[:2])


def xof(k, D):
    return 0.0 if math.isinf(D) else k / (D - 2)


def cmd_fit(out):
    D = _D()
    rows = []
    for name, st in STRUCT.items():
        c = fit(D, st, np.ones(len(D.k), bool))
        rows += [[name, *st[:6], "" if cof(st) is None else cof(st), i, j, repr(float(v))] for (i, j), v in zip(terms(st), c)]
    write(out, ["name", "form", "p", "stair", "I", "J", "J0", "c", "i", "j", "coefficient"], rows)


def load_coef(tweak=False):
    by = {}
    for r in rd(COEF):
        by.setdefault(r["name"], []).append(r)
    out = {}
    for name, rs in by.items():
        st = (rs[0]["form"], int(rs[0]["p"]), float(rs[0]["stair"]), int(rs[0]["I"]), int(rs[0]["J"]), int(rs[0]["J0"]))
        if rs[0]["c"]:
            st += (0, float(rs[0]["c"]))
        out[name] = (st, [(int(r["i"]), int(r["j"])) for r in rs], np.array([float(r["coefficient"]) for r in rs]))
    if tweak:
        st, tm, c = out["A"]
        c = c.copy()
        c[3] *= 1.001
        out["A"] = (st, tm, c)
    return out


def form_value(coefs, name, k, x, lawv=None):
    st, tm, c = coefs[name]
    y = float((basis([k], [x], tm, st[1], cof(st)) @ c)[0])
    return float(predict(st[0], k, lawv, y))


_LAW = None


def law_mod():
    global _LAW
    if _LAW is None:
        sys.path.insert(0, path("solver/inner_conv"))
        import limit_next as N
        _LAW = N
    return _LAW


def law_values(k, Ds):
    N = law_mod()
    Ds = sorted({d for d in Ds if not math.isinf(d)})
    return N.periods(k, Ds) if k in N.STATES and Ds else {}


def est_table():
    return [(r["form"], r["region"], int(r["k_lo"]), int(r["k_hi"]), float(r["x_lo"]), float(r["x_hi"]), float(r["est_pct"])) for r in rd("solver/newmath/period_all_est.csv")]


def est_for(form, k, x):
    best = None
    tab = [t for t in est_table() if t[0] == form]
    if x == 0 and any(t[1] == "inf" for t in tab):
        tab = [t for t in tab if t[1] in ("inf", "k3")]
    for f, reg, k0, k1, x0, x1, e in tab:
        if k0 <= k <= k1 and x0 <= x <= x1:
            best = e if best is None else max(best, e)
    return best


def period(k, Dv, coefs):
    """a dict of the values at (k, D) and the notes"""
    x = xof(k, Dv)
    D = _D()
    note = []
    out = {"x": x}
    if k < 3 or k > 100 or x > 0.5 or (not math.isinf(Dv) and Dv <= 2):
        note.append("outside its range (" + ("k below 3" if k < 3 else "k above 100" if k > 100 else "x above 0.5, extrapolated") + ")")
    lawv = D.states_all.get(k) if math.isinf(Dv) else law_values(k, [Dv]).get(Dv)
    out["law"] = lawv
    if lawv is not None:
        out["A"] = form_value(coefs, "A", k, x, lawv)
        out["est_A"] = 0.0 if math.isinf(Dv) else est_for("A", k, x)
    elif k in law_mod().STATES:
        note.append("law failed here")
    else:
        note.append(f"no state for solution {k}: form A not available")
    for nm in ("B01", "B003"):
        out[nm] = form_value(coefs, nm, k, x)
        out["est_" + nm] = est_for("B01" if nm == "B01" else "B003", k, x)
    out["note"] = "; ".join(note)
    return out


def cmd_period(k, Dv, coefs=None):
    coefs = coefs or load_coef()
    o = period(k, Dv, coefs)
    head = o["A"] if o.get("A") is not None else o["B003"]
    est = o.get("est_A") if o.get("A") is not None else o["est_B003"]
    which = "A" if o.get("A") is not None else "B003"
    if not 0.01 < head < 100:
        print(f"solution {k} D {Dv:g} x {o['x']:.5f}: no value, " + o["note"])
        return o
    print(f"solution {k} D {Dv:g} x {o['x']:.5f}: Delta {head:.6f} (form {which}), error estimate " + (f"{est:.3g}%" if est is not None else "none") + (f", {o['note']}" if o["note"] else ""))
    if "--all" in sys.argv or OPT.get("all"):
        print(f"  law {o['law']}, A {o.get('A')}, B01 {o['B01']:.6f} (est {o['est_B01']}%), B003 {o['B003']:.6f} (est {o['est_B003']}%)")
    return o


def cmd_folds(out):
    D = _D()
    allm = np.ones(len(D.k), bool)
    rows = []
    for name, st in STRUCT.items():
        def add(fold, m, r):
            for i in range(len(r)):
                rows.append([name, fold, int(D.k[m][i]), f"{D.D[m][i]:g}", f"{D.x[m][i]:.5f}", f"{D.d[m][i]:.10f}", f"{D.d[m][i] * math.exp(r[i]):.10f}", f"{100 * r[i]:+.5f}", f"{100 * D.err[m][i]:.2g}"])
        for f in fold_list("scan") + fold_list("confirm") + fold_list("edge"):
            add(f[0], *run_fold(D, st, f))
        test = (D.k >= 15) & (D.x > 0.07) & ~D.inf
        add("hix", *evaluate(D, st, fit(D, st, ~test), test))
        add("in", *evaluate(D, st, fit(D, st, allm), allm))
    write(out, ["form", "fold", "solution", "D", "x", "Delta_solved", "Delta_predicted", "miss_pct", "error_pct"], rows)


def cmd_range(out):
    D = _D()
    coefs = load_coef()
    src = {}
    for r in rd("hp/data/solutions_all_D.csv"):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] not in ("inf", "") and int(r["solution"]) <= 11:
            d = num(r["D"])
            if d > 2:
                src.setdefault(int(r["solution"]), []).append((d, num(r["Delta"])))
    rows = []
    for k in sorted(src):
        todo = []
        for d, v in sorted(src[k]):
            x = k / (d - 2)
            band = "x<0.02" if x < 0.02 else "0.02<=x<=0.5" if x <= 0.5 else "0.5<x<=0.6" if x <= 0.6 else "0.6<x<=0.8" if x <= 0.8 else "0.8<x<=1" if x <= 1 else "1<x<=2" if x <= 2 else "x>2"
            if k >= 3 and band == "0.02<=x<=0.5":
                continue
            todo.append((d, v, x, band))
        law = law_values(k, [t[0] for t in todo])
        for d, v, x, band in todo:
            lw = law.get(d)
            vals = [form_value(coefs, n, k, x, lw) if (n != "A" or lw is not None) else float("nan") for n in ("A", "B01", "B003")]
            rows.append([k, band, f"{d:.10g}", f"{x:.5f}", f"{v:.10f}", "" if lw is None else f"{lw:.10f}"] + [f"{100 * math.log(p / v):+.4f}" if p == p and p > 0 else "nan" for p in vals])
    write(out, ["solution", "band", "D", "x", "Delta_solved", "Delta_law", "miss_A_pct", "miss_B01_pct", "miss_B003_pct"], rows)
    by = {}
    for r in rows:
        for j, n in enumerate(("A", "B01", "B003")):
            v = num(r[6 + j])
            if v == v:
                by.setdefault((r[0] if r[0] <= 2 else "3-11", r[1], n), []).append(abs(v))
    for key in sorted(by, key=str):
        print(key, f"n {len(by[key])} worst {max(by[key]):.4f}% median {np.median(by[key]):.4f}%")


def cmd_est(out):
    folds = rd("solver/newmath/period_all_folds.csv")
    rng = rd("solver/newmath/period_all_range.csv")
    D = _D()
    xmax = {int(k): D.x[(D.k == k) & ~D.inf].max() for k in set(D.k[~D.inf])}
    est = []
    for name in STRUCT:
        F = [r for r in folds if r["form"] == name]
        w = lambda sel: max([abs(float(r["miss_pct"])) for r in F if sel(r)] + [0.0])
        k_ = lambda r: int(r["solution"])
        x_ = lambda r: float(r["x"])
        interior = lambda r: r["fold"] not in ("in", "hix", "up", "far", "loo3", "down")
        reg = {
            "k3": (3, 3, 0, 0.5, w(lambda r: r["fold"] == "in" and k_(r) == 3), "in-sample worst over the rows of solution 3 (left out alone, loo3, it is far worse)"),
            "k4-11": (4, 11, 0, 0.5, w(lambda r: interior(r) and 4 <= k_(r) <= 11), "worst over the left-out values of solutions 4 to 11"),
            "k15-50": (15, 50, 0, 0.5, w(lambda r: interior(r) and 15 <= k_(r) <= 50 and x_(r) <= xmax[k_(r)] + 1e-9), "worst over the left-out values of solutions 15 to 50 inside the table's x"),
            "k15-50 beyond": (15, 50, 0, 0.5, w(lambda r: r["fold"] == "hix"), "worst when every row of solutions 15 to 50 above x = 0.07 is left out"),
            "k51-100": (51, 100, 0, 0.5, w(lambda r: r["fold"] in ("up", "far") and k_(r) >= 30), "worst of the extrapolations from solutions up to 11, 15 or 20 to 30, 40 and 50"),
            "inf": (4, 100, 0, 0, w(lambda r: x_(r) == 0 and (interior(r) or (r["fold"] == "in" and k_(r) >= 4))), "worst over the D = infinity rows of solutions 4 to 100: left out inside the range, or in the fit"),
        }
        reg["k12-14"] = (12, 14, 0, 0.5, max(reg["k4-11"][4], reg["k15-50"][4]), "the larger of the two neighbors")
        if name == "A":
            sp = [50 * (num(r["H1_highest"]) - num(r["H1_lowest"])) / num(r["Delta_H1_best"]) for r in rd("solver/newmath/period_all_decide.csv") if r["Delta_H1_best"] and 55 <= int(r["solution"]) <= 100 and num(r["x"]) <= 0.2]
            reg["k51-100"] = (51, 100, 0, 0.5, max(reg["k51-100"][4], max(sp)), "the larger of the extrapolation folds and half the spread of the 36 admissible fits at solutions 55 to 100, x up to 0.2")
        v = [abs(float(r["miss_" + name + "_pct"])) for r in rng if r["solution"] != "" and 3 <= int(r["solution"]) <= 11 and r["band"] == "x<0.02" and num(r["miss_" + ("A" if name == "A" else name) + "_pct"]) == num(r["miss_" + ("A" if name == "A" else name) + "_pct"])]
        reg["x<0.02"] = (3, 11, 0, 0.02, max(v) if v else float("nan"), "worst over solved rows of solutions 3 to 11 below x = 0.02 (period_all_range.csv)")
        col = "miss_" + name + "_pct"

        def rw(sel):
            v = [abs(num(r[col])) for r in rng if r["solution"] != "" and sel(r) and num(r[col]) == num(r[col])]
            return max(v) if v else float("nan")
        for lo, hi, band in ((0.5, 0.6, "0.5<x<=0.6"), (0.6, 0.8, "0.6<x<=0.8"), (0.8, 1.0, "0.8<x<=1")):
            reg[f"x {lo}-{hi}"] = (3, 11, lo, hi, rw(lambda r: 3 <= int(r["solution"]) <= 11 and r["band"] == band), "worst over solved rows of solutions 3 to 11 beyond the fitted x (period_all_range.csv)")
        for kk in (1, 2):
            reg[f"k{kk}"] = (kk, kk, 0, 0.5, rw(lambda r: int(r["solution"]) == kk and r["band"] in ("x<0.02", "0.02<=x<=0.5")), f"worst over solved rows of solution {kk} at x up to 0.5 (period_all_range.csv)")
        for rn, (k0, k1, x0, x1, wv, why) in reg.items():
            if wv != wv:
                continue
            if name == "A" and rn == "inf":
                continue
            q = 10 ** (math.floor(math.log10(wv)) - 1) if wv > 0 else 1e-3
            e = math.ceil(wv / q - 1e-9) * q
            est.append([name, rn, k0, k1, x0, x1, f"{e:g}", why])
    write(out, ["form", "region", "k_lo", "k_hi", "x_lo", "x_hi", "est_pct", "basis"], est)

def F_limit():
    from scipy.interpolate import CubicSpline
    T = sorted((num(r["k_over_n"]), num(r["F"])) for r in rd("solver/inner_conv/data/limit_curve.csv"))
    sp = CubicSpline(np.log([t[0] for t in T]), np.log([t[1] for t in T]))
    return lambda x: float(np.exp(sp(math.log(x))))


def cmd_limit(out, dec):
    D = _D()
    allm = np.ones(len(D.k), bool)
    scan = [r for r in rd("solver/newmath/period_all_scan.csv")]
    F = F_limit()
    xs = (0.05, 0.1, 0.2)
    rows, fits = [], []
    scanc = rd("solver/newmath/period_all_scan_rational.csv")
    todo = [(("A", int(r["p"]), float(r["stair"]), int(r["I"]), int(r["J"]), int(r["J"]), 0), float(r["worst_scan_pct"]), float(r["worst_confirm_pct"])) for r in scan if r["form"] == "A"]
    todo += [(("A", int(r["p"]), float(r["stair"]), int(r["I"]), int(r["J"]), int(r["J"]), 0, float(r["c"])), float(r["worst_scan_pct"]), float(r["worst_confirm_pct"])) for r in scanc if r["form"] == "A"]
    h0 = [("A", p, stair, I, J, J, 1) for (_, p, stair, I, J, J0) in grid() if _ == "A"] + [st[:6] + (1, st[7]) for st in grid_rational() if st[0] == "A"]
    from multiprocessing import Pool
    with Pool(int(OPT.get("procs", 4))) as pool:
        todo += [(st, ws, wc) for st, (ws, wc) in zip(h0, pool.map(_worst_both, h0, chunksize=8))]
    for st, ws, wc in todo:
        if numbers(st) < 4 or max(ws, wc) > 0.05:
            continue
        w = max(ws, wc)
        cc = cof(st)
        c = fit(D, st, allm)
        tm = terms(st)
        uu = lambda x: 2 * x if cc is None else x / (x + cc) * (0.5 + cc) / 0.5
        m_inf = [float(np.sum([c[n] * uu(x) ** i for n, (i, j) in enumerate(tm) if j == 0])) * 100 for x in xs]
        rows.append(["A", "H0" if st[6] else "H1", st[1], st[2], st[3], st[4], numbers(st), f"{w:.5f}"] + [f"{v:+.4f}" for v in m_inf] + ["" if cc is None else cc])
        fits.append((st, w, c, m_inf))
    for r in scan:
        if r["form"] != "B" or max(float(r["worst_scan_pct"]), float(r["worst_confirm_pct"])) > 0.05:
            continue
        st = ("B", int(r["p"]), float(r["stair"]), int(r["I"]), int(r["J"]), int(r["J0"]))
        c = fit(D, st, allm)
        tm = terms(st)
        m_inf = [100 * (math.log(F(x) * math.sqrt(x) / C0) - float(np.sum([c[n] * (2 * x) ** i for n, (i, j) in enumerate(tm) if j == 0]))) for x in xs]
        rows.append(["B", "free", st[1], st[2], st[3], st[4], numbers(st), f"{max(float(r['worst_scan_pct']), float(r['worst_confirm_pct'])):.5f}"] + [f"{v:+.4f}" for v in m_inf])
    rows = [r + [""] * (12 - len(r)) for r in rows]
    write(out, ["form", "hypothesis", "p", "stair", "I", "J", "numbers", "worst_all_folds_pct", "limit_miss_x0.05_pct", "limit_miss_x0.1_pct", "limit_miss_x0.2_pct", "c"], rows)
    for form, hyp in (("A", "H1"), ("A", "H0"), ("B", "free")):
        for lim in (0.02, 0.05):
            sel = [r for r in rows if r[0] == form and r[1] == hyp and float(r[7]) <= lim]
            if sel:
                for j, x in enumerate(xs):
                    v = [float(r[8 + j]) for r in sel]
                    print(form, hyp, f"worst on all folds <= {lim}%:", len(sel), "fits, x", x, f"limit miss {min(v):+.4f} .. {max(v):+.4f} %")
            else:
                print(form, hyp, f"worst on all folds <= {lim}%: no fit")
    best = {h: min([f for f in fits if (f[0][6] == 1) == (h == "H0")], key=lambda f: f[1]) for h in ("H0", "H1")}
    print("best H1", best["H1"][0], f"{best['H1'][1]:.4f}%; best H0", best["H0"][0], f"{best['H0'][1]:.4f}%")
    adm1 = [f for f in fits if f[0][6] == 0 and f[1] <= 0.02]
    adm0 = [f for f in fits if f[0][6] == 1 and f[1] <= 0.02]
    drows = []
    for k in sorted(k for k in D.states_all if k >= 55):
        for x in (0.05, 0.1, 0.2, 0.3, 0.4, 0.5):
            Dv = k / x + 2
            lw = law_values(k, [Dv]).get(Dv)
            if lw is None:
                continue

            def fc(f):
                st, w, c, _ = f
                return lw * math.exp(-float((basis([k], [x], terms(st), st[1], cof(st)) @ c)[0]))
            v1, v0 = [fc(f) for f in adm1], [fc(f) for f in adm0]
            h1, h0 = fc(best["H1"]), fc(best["H0"])
            lo1, hi1, lo0, hi0 = min(v1), max(v1), min(v0), max(v0)
            gap = max(lo1 - hi0, lo0 - hi1)
            sep = abs(np.mean(v1) - np.mean(v0)) / ((hi1 - lo1) / 2 + (hi0 - lo0) / 2)
            drows.append([k, f"{Dv:g}", x, f"{lw:.6f}", f"{h1:.6f}", f"{h0:.6f}", f"{lo1:.6f}", f"{hi1:.6f}", f"{lo0:.6f}", f"{hi0:.6f}", f"{100 * gap / lw:+.4f}", f"{sep:.2f}"])
    drows.sort(key=lambda r: -float(r[11]))
    far = []
    for k in (150, 200, 300, 500, 1000):
        for x in (0.05, 0.1, 0.2):
            m1 = [100 * (math.exp(-float((basis([k], [x], terms(f[0]), f[0][1], cof(f[0])) @ f[2])[0])) - 1) for f in adm1]
            m0 = [100 * (math.exp(-float((basis([k], [x], terms(f[0]), f[0][1], cof(f[0])) @ f[2])[0])) - 1) for f in adm0]
            gap = max(min(m1) - max(m0), min(m0) - max(m1))
            sep = abs(np.mean(m1) - np.mean(m0)) / ((max(m1) - min(m1)) / 2 + (max(m0) - min(m0)) / 2)
            far.append([k, f"{k / x + 2:g}", x, "", "", "", f"{min(m1):+.4f}", f"{max(m1):+.4f}", f"{min(m0):+.4f}", f"{max(m0):+.4f}", f"{gap:+.4f}", f"{sep:.2f}"])
    write(dec, ["solution", "D", "x", "Delta_law", "Delta_H1_best", "Delta_H0_best", "H1_lowest", "H1_highest", "H0_lowest", "H0_highest", "gap_between_ranges_pct_of_law", "separation_of_means_over_half_widths"], drows + far)
    print(len(adm1), "admissible H1 fits and", len(adm0), "H0 fits (worst on all folds <= 0.02%)")
    for r in drows[:3] + far:
        print(r)


def cmd_suspects(out):
    D = _D()
    t_all = rd("solver/inner_conv/data/limit_miss_table_all.csv")
    rows = []
    for name in ("A", "B003"):
        st = STRUCT[name]
        m = (~D.inf) if st[0] == "A" else np.ones(len(D.k), bool)
        m = m & ~D.inf
        tm = terms(st)
        w = 1 / np.maximum(D.err[m], FLOOR)
        A = basis(D.k[m], D.x[m], tm, st[1], cof(st)) * w[:, None]
        y = target(st[0], D.k[m], D.d[m], D.law[m]) * w
        r = la.lstsq(A, y, cov=True)
        res = (y - A @ r.x) / w
        h = np.einsum("ij,jk,ik->i", A, r.cov, A)
        loo = res / (1 - h)
        for i in range(len(loo)):
            rows.append([name, int(D.k[m][i]), f"{D.D[m][i]:g}", f"{D.x[m][i]:.5f}", loo[i], h[i], D.err[m][i]])
    out_rows, flagged = [], {}
    for name in ("A", "B003"):
        R = [r for r in rows if r[0] == name]
        by = {}
        for r in R:
            by.setdefault(r[1], []).append(abs(r[4]))
        for r in R:
            scale = max(1.4826 * float(np.median(by[r[1]])), 1e-5)
            z = abs(r[4]) / math.sqrt(scale ** 2 + r[6] ** 2)
            if z > 5 and abs(r[4]) > 4e-5:
                flagged.setdefault((r[1], r[2]), {})[name] = (100 * r[4], z)
            out_rows.append([name, r[1], r[2], r[3], f"{100 * r[4]:+.5f}", f"{r[5]:.2f}", f"{100 * r[6]:.2g}", f"{z:.1f}", "flag" if (r[1], r[2]) in flagged and name in flagged[(r[1], r[2])] else ""])
    write(out, ["form", "solution", "D", "x", "leave_one_row_out_miss_pct", "leverage", "error_pct", "robust_z", "flag"], out_rows)
    print("flagged rows (leave-one-row-out miss in % and robust z; the table's own 4 known suspects are not in the fit):")
    for key, v in sorted(flagged.items()):
        print(" ", key, {n: (round(a, 4), round(z, 1)) for n, (a, z) in v.items()})
    both = [k for k, v in flagged.items() if len(v) == 2]
    print(len(flagged), "flagged by one form,", len(both), "by both")
    known = [r for r in t_all if r["suspect"] == "1"]
    coefs = load_coef()
    for r in known:
        k, Dv = int(r["solution"]), float(r["D"])
        x = k / (Dv - 2)
        a = form_value(coefs, "A", k, x, num(r["Delta_law"]))
        print("known suspect", k, Dv, f"table miss {r['miss_percent']}%, A against the solved value {100 * math.log(a / num(r['Delta_solved'])):+.4f}%, error {r['error_percent']}%")

FORECAST = [(15, 39.5), (20, 60), (20, 75), (50, 502), (50, 664.252), (60, 602), (80, 802), (100, 1002)] + [(k, k / x + 2) for k in (12, 13, 14) for x in (0.05, 0.1, 0.2, 0.4)] + [(k, math.inf) for k in (12, 13, 14)]


def cmd_forecast(out):
    coefs = load_coef()
    rows = []
    for k, Dv in FORECAST:
        o = period(k, Dv, coefs)
        f = lambda v: "" if v is None else f"{v:.6f}"
        head = "A" if o.get("A") is not None else "B003"
        rows.append([k, f"{Dv:g}", f"{o['x']:.5f}", f(o["law"]), f(o.get("A")), f(o["B01"]), f(o["B003"]), head, f"{(o.get('est_A') if head == 'A' else o['est_B003']):g}", f"{o['est_B01']:g}", f"{o['est_B003']:g}", o["note"]])
    write(out, ["solution", "D", "x", "Delta_law", "Delta_A", "Delta_B01", "Delta_B003", "headline", "error_estimate_pct", "est_B01_pct", "est_B003_pct", "note"], rows)


def planted(D, name, seed=0, mutate=False):
    import copy
    st = STRUCT[name]
    c0 = load_coef()[name][2]
    rng = np.random.default_rng(seed)
    P = copy.copy(D)
    m = ~D.inf if st[0] == "A" else np.ones(len(D.k), bool)
    y = basis(D.k, D.x, terms(st), st[1], cof(st)) @ c0
    if mutate:
        y = y + 1e-3 * np.sin(25 * D.x) * (3 / D.k) ** 0.5
    eps = rng.normal(0, 1, len(D.k)) * D.err
    P.d = D.d.copy()
    P.d[m] = predict(st[0], D.k, D.law, y)[m] * (1 + eps[m])
    allm = np.ones(len(D.k), bool)
    mm = allm & ~D.inf if st[0] == "A" else allm
    w = 1 / np.maximum(D.err[mm], FLOOR)
    Aw = basis(D.k[mm], D.x[mm], terms(st), st[1], cof(st)) * w[:, None]
    r = la.lstsq(Aw, target(st[0], P.k[mm], P.d[mm], P.law[mm]) * w, cov=True)
    c1 = r.x
    g = np.array([(k, x) for k in (3, 4, 6, 9, 11, 15, 20, 30, 40, 50) for x in np.linspace(0, 0.5, 11)])
    B = basis(g[:, 0], g[:, 1], terms(st), st[1], cof(st))
    sig = np.sqrt(np.einsum("ij,jk,ik->i", B, r.cov, B))
    grid_diff = float(np.abs(B @ (c1 - c0) / np.maximum(sig, 1e-12)).max())
    A_ = basis(P.k[m], P.x[m], terms(st), st[1], cof(st))
    z = np.abs(target(st[0], P.k[m], P.d[m], P.law[m]) - A_ @ c1) / np.maximum(P.err[m], FLOOR)
    return grid_diff, float(z.max())


def cmd_plant():
    D = _D()
    bad = 0
    for name in STRUCT:
        gd, z = planted(D, name, mutate=MUT == "plant")
        ok = gd <= 4 and z <= 5
        bad += not ok
        print(("ok   " if ok else "FAIL ") + f"planted table of {name}: refit within {gd:.2f} propagated sigmas of the planted formula on a grid (bar 4), worst row {z:.1f} sigma (bar 5)")
    return bad


def second_value(coefs, name, k, x, lawv):
    st, tm, c = coefs[name]
    cc = cof(st)
    u, v = 2 * x if cc is None else x / (x + cc) * (0.5 + cc) / 0.5, (3.0 / k) ** (1.0 / st[1])
    y = math.fsum(cj * u ** i * v ** j for (i, j), cj in zip(tm, c))
    return lawv * math.exp(-y) if st[0] == "A" else 2 * math.pi / math.sqrt(STEP) / math.sqrt(k) * math.exp(y)


def cmd_check():
    bad = 0

    def say(ok, text):
        nonlocal bad
        bad += not ok
        print(("ok   " if ok else "FAIL ") + text, flush=True)
    D = Data(move=8 if MUT == "move" else None, swap=(6, 7) if MUT == "labels" else None)
    coefs = load_coef(tweak=MUT == "coef")
    allm = np.ones(len(D.k), bool)
    for name, st in STRUCT.items():
        c = fit(D, st, allm)
        d = float(np.abs(c - coefs[name][2]).max())
        say(d <= 1e-8, f"{name}: the refit from the tables equals the stored {len(c)} coefficients to {d:.1e} (bar 1e-8)")
        form, p = st[0], st[1]
        m = allm & ~D.inf if form == "A" else allm
        y = basis(D.k[m], D.x[m], coefs[name][1], p, cof(coefs[name][0])) @ coefs[name][2]
        w = np.abs(np.log(predict(form, D.k[m], D.law[m], y) / D.d[m])).max() * 100
        say(w <= INBAR[name], f"{name}: the stored coefficients reproduce every row to {w:.4f}% (bar {INBAR[name]}%)")
        s = fold_worst(D, st, fold_list("scan"))
        say(max(s.values()) <= BAR[name], f"{name}: worst left-out miss {max(s.values()):.5f}% on the scan folds ({max(s, key=s.get)}), bar {BAR[name]}%")
        c_ = fold_worst(D, st, fold_list("confirm"))
        say(max(c_.values()) <= CONF[name], f"{name}: worst on the confirmation folds {max(c_.values()):.5f}% ({max(c_, key=c_.get)}), bar {CONF[name]}%")
    bad += cmd_plant()
    src = {}
    for r in rd("hp/data/solutions_all_D.csv"):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] not in ("inf", ""):
            src.setdefault(int(r["solution"]), []).append((num(r["D"]), num(r["Delta"])))
    t = [r for r in rd("solver/inner_conv/data/limit_miss_table.csv") if r["suspect"] != "1" and r["source"].endswith("solutions_all_D.csv")]

    def source_value(r):
        d = num(r["D"])
        near = min(src.get(int(r["solution"]), [(1e9, 0.0)]), key=lambda p: abs(p[0] / d - 1))
        return near[1] if abs(near[0] / d - 1) < 1e-5 else float("nan")
    n = sum(not abs(source_value(r) / num(r["Delta_solved"]) - 1) <= 1e-9 for r in t)
    say(n == 0, f"{len(t)} table rows from solutions_all_D.csv equal their source: {n} differ")
    fc = rd("solver/newmath/period_all_forecast.csv")
    worst = 0.0
    for r in fc[:int(OPT.get("rows", 99))]:
        o = period(int(r["solution"]), num(r["D"], math.inf) if r["D"] != "inf" else math.inf, coefs)
        for col, key in (("Delta_A", "A"), ("Delta_B01", "B01"), ("Delta_B003", "B003")):
            if r[col]:
                worst = max(worst, abs(o[key] / float(r[col]) - 1))
    say(worst <= 2e-6, f"the stored forecasts equal the code's values to {worst:.1e} (bar 2e-6, the CSV's 6 digits)")
    w2 = 0.0
    for r in fc:
        k, Dv = int(r["solution"]), (math.inf if r["D"] == "inf" else float(r["D"]))
        for col, name in (("Delta_A", "A"), ("Delta_B01", "B01"), ("Delta_B003", "B003")):
            if r[col]:
                v = second_value(coefs, name, k, xof(k, Dv), num(r["Delta_law"]))
                w2 = max(w2, abs(v / float(r[col]) - 1))
    say(w2 <= 2e-6, f"a second evaluation (plain lists and math, no numpy) of the stored coefficients equals the forecasts to {w2:.1e} (bar 2e-6)")
    known = [r for r in rd("solver/inner_conv/data/limit_miss_table_all.csv") if r["suspect"] == "1"]
    ms = [abs(100 * math.log(form_value(coefs, "A", int(r["solution"]), num(r["x"]), num(r["Delta_law"])) / num(r["Delta_solved"]))) for r in known]
    say(min(ms) > 5 * BAR["A"], f"the {len(known)} rows the table marks suspect miss by {min(ms):.3f}% or more (bar: above 5 times {BAR['A']}%)")
    print("PASS" if not bad else f"{bad} FAILED")
    return bad

def ramp(i, n):
    import colorsys
    r, g, b = colorsys.hls_to_rgb(0.72 * (1 - i / max(n - 1, 1)), 0.45, 0.8)
    return "#%02x%02x%02x" % (int(r * 255), int(g * 255), int(b * 255))


def cmd_svg(out):
    import data_graphs as G
    D = _D()
    coefs = load_coef()
    ks = [k for k in sorted(set(D.k[~D.inf]))]
    svg = G.Svg(860)
    y0 = G.caption(svg, 16, 26, "One formula for the period of every echoing solution at every D", "Top: period against D, lines the corrected law (form A), dots solved values. Bottom: miss of form A on each solution left out of its own fit, in %. Color: solution 3 (blue) to 50 (red); labels at the right end.") + 14
    h1, h2 = 300, 230
    xm, ym = G.axes(svg, 70, y0, 740, h1, (3.5, 3000, "log"), (0.4, 3.2, "log"), "D", "period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for n, k in enumerate(ks):
        col = ramp(n, len(ks))
        Ds = list(np.geomspace(k / 0.5 + 2, 3000, 50))
        law = law_values(k, Ds)
        pts = [(d, form_value(coefs, "A", k, k / (d - 2), law[d])) for d in Ds if d in law]
        if pts:
            svg.add('<polyline fill="none" stroke="%s" stroke-width="1.4" points="%s"/>' % (col, " ".join(f"{xm(d):.1f},{ym(v):.1f}" for d, v in pts)))
        s = (D.k == k) & ~D.inf
        for d, v in zip(D.D[s], D.d[s]):
            svg.add(f'<circle cx="{xm(d):.1f}" cy="{ym(v):.1f}" r="1.6" fill="{col}"><title>solution {k}, D {d:g}: {v:.6f}</title></circle>')
        if pts and k in (3, 5, 8, 11, 15, 20, 30, 40, 50):
            svg.text(xm(pts[-1][0]) + 3, ym(pts[-1][1]) + 3, str(k), size=9, fill=col)
    y1 = y0 + h1 + 70
    lim = 0.03
    xm2, ym2 = G.axes(svg, 70, y1, 740, h2, (3.5, 3000, "log"), (-lim, lim), "D", "left-out miss of form A (%)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for v, lab in ((0.01, "+0.01%"), (-0.01, "-0.01%")):
        svg.add(f'<line x1="{xm2(3.5):.1f}" y1="{ym2(v):.1f}" x2="{xm2(3000):.1f}" y2="{ym2(v):.1f}" stroke="{G.WARN}" stroke-width="1.2" stroke-dasharray="5 3"/>')
        svg.text(xm2(3000) + 4, ym2(v) + 4, lab, size=10, fill=G.WARN)
    st = STRUCT["A"]
    off = []
    for n, k in enumerate(ks):
        col = ramp(n, len(ks))
        test = D.k == k
        m, r = evaluate(D, st, fit(D, st, ~test), test)
        if np.abs(r).max() * 100 > lim:
            off.append((k, np.abs(r).max() * 100))
        for d, v in zip(D.D[m], r):
            svg.add(f'<circle cx="{xm2(d):.1f}" cy="{ym2(max(-lim, min(lim, 100 * v))):.1f}" r="2" fill="{col}"><title>solution {k}, D {d:g}: {100 * v:+.4f}%</title></circle>')
    if off:
        svg.text(70, y1 + h2 + 50, "off the scale: " + ", ".join(f"solution {k} left out alone: {w:.2f}%" for k, w in off), size=11)
    hh = G.footnote(svg, ["solver/newmath/period_all.py svg; coefficients period_all_coef.csv; solved values limit_miss_table.csv"], None, [], y1 + h2 + 70, "https://github.com/nmoinvaz/choptuik-large-d")
    open(path(out), "w").write(svg.finish(hh))


def cmd_shortest():
    P = [dict(r, c="") for r in rd("solver/newmath/period_all_scan.csv")]
    R = rd("solver/newmath/period_all_scan_rational.csv")
    allf = lambda r: max(float(r["worst_scan_pct"]), float(r["worst_confirm_pct"]))
    for form in "AB":
        for name, rows in (("u = 2x", P), ("rational", R)):
            S = [r for r in rows if r["form"] == form]
            line = []
            for bar in (0.1, 0.03, 0.01):
                ok = sorted([r for r in S if allf(r) <= bar], key=lambda r: (int(r["numbers"]), allf(r)))
                line.append(f"{bar}%: " + (f"{ok[0]['numbers']} numbers (worst {allf(ok[0]):.4f}, c {ok[0]['c'] or '-'})" if ok else "none"))
            b = min(S, key=allf)
            u30 = min([r for r in S if int(r["numbers"]) < 30], key=allf)
            print(f"{form} {name}: " + "; ".join(line) + f"; best {allf(b):.4f}% at {b['numbers']} numbers; under 30 numbers {allf(u30):.4f}% at {u30['numbers']}")


def cmd_table():
    for name, (st, tm, c) in load_coef().items():
        if name == "B003":
            continue
        js = sorted({j for i, j in tm})
        cc = cof(st)
        print(f"{name}: rows i (power of u = " + ("2k/(D-2)" if cc is None else f"x/(x+{cc:g}) * {(0.5 + cc) / 0.5:g}, x = k/(D-2)") + "), columns j (power of v = (3/k)" + ("" if st[1] == 1 else f"^(1/{st[1]})") + ")")
        print("| i \\ j | " + " | ".join(map(str, js)) + " |")
        print("|---|" + "---|" * len(js))
        for i in sorted({i for i, j in tm}):
            print(f"| {i} | " + " | ".join(f"{c[tm.index((i, j))]:+.5g}" if (i, j) in tm else "" for j in js) + " |")


def main():
    cmd = ARGS[:1]
    out = OPT.get("out", "")
    if cmd == ["scan"]:
        cmd_scan(out)
    elif cmd == ["scanc"]:
        cmd_scanc(out)
    elif cmd == ["fit"]:
        cmd_fit(out)
    elif cmd == ["folds"]:
        cmd_folds(out)
    elif cmd == ["range"]:
        cmd_range(out)
    elif cmd == ["est"]:
        cmd_est(out)
    elif cmd == ["limit"]:
        cmd_limit(out, OPT.get("decide", ""))
    elif cmd == ["suspects"]:
        cmd_suspects(out)
    elif cmd == ["forecast"]:
        cmd_forecast(out)
    elif cmd == ["plant"]:
        sys.exit(1 if cmd_plant() else 0)
    elif cmd == ["shortest"]:
        cmd_shortest()
    elif cmd == ["table"]:
        cmd_table()
    elif cmd == ["svg"]:
        cmd_svg(out)
    elif cmd == ["check"]:
        sys.exit(1 if cmd_check() else 0)
    elif len(ARGS) == 2:
        cmd_period(int(ARGS[0]), math.inf if ARGS[1] in ("inf", "infinity") else float(ARGS[1]))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
