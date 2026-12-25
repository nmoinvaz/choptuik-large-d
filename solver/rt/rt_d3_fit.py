"""Fits of Delta(eps) from solver/rt/data/rt_d3.csv (the walk in W = eps w and eps, issue #1195, #1328), their planted-truth control
and the local exponents.

    python3 solver/rt/rt_d3_fit.py planted [--mutate=shift]       fits of known functions on the same eps; exit 1 when one is missed
    python3 solver/rt/rt_d3_fit.py fit CSV [--emax=0.02] [--M=128]  the fits of the rows with eps <= emax (the highest M per eps)
    python3 solver/rt/rt_d3_fit.py at CSV D1 [D2 ...] [--mutate=shift]  Delta at D by a cubic through the 6 nearest rows, and its held-out miss
    python3 solver/rt/rt_d3_fit.py fold CSV [--emax=0.004] [--M=128] [--emin=0] [--col=Delta|mu] [--mutate=shift]  the turning point's fit, with its planted control first

Families (each linear in its coefficients, a fit by la.lstsq: double-double, rounded once to float64):
  pow    Delta = a + b eps^-p, p on a grid of 0.02 to 2 (the p with the least rms)
  log    Delta = a + b ln(1/eps) + c ln(1/eps)^2
  poly3  Delta = polynomial of degree 3 in eps / emax
  poly4  degree 4
  fold   Delta = a + b sqrt(eps - e) + c (eps - e) (e on a grid below the smallest eps; a turning point of the branch at eps = e,
         where Delta = a), run by `fold`
Every number printed is a spread over fit choices (the rms of a family's misfit of the rows and the range over families), not an
enclosure. The planted check fits each family to a function of its own kind and to the others' with noise 1e-12 on 14 values
of eps from 0.006 to 0.02, and needs the true family's recovery of its Delta at eps = 0.004 (outside the rows) to 1e-6 relative.
--mutate=shift adds 1e-3 to the planted rows' values at the three smallest eps; the check then fails (exit 1).
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
import la

PS = np.round(np.arange(0.02, 2.0001, 0.02), 4)


def design(kind, eps, p=None, emax=0.02):
    e = np.asarray(eps, float)
    L = np.log(1.0 / e)
    if kind == "pow":
        return np.column_stack([np.ones_like(e), np.array(la.fpow_columns(e, [-p])[0])])
    if kind == "log":
        return np.column_stack([np.ones_like(e), L, L * L])
    k = int(kind[-1])
    return np.vander(e / emax, k + 1, increasing=True)


def fit(kind, eps, y, emax):
    """(coefficients, rms misfit, p) of one family"""
    if kind == "pow":
        best = None
        for p in PS:
            try:
                r = la.lstsq(design(kind, eps, p), y, cov=False)
            except la.IllConditioned:
                continue
            rms = float(np.sqrt(np.mean((design(kind, eps, p) @ r.x - y) ** 2)))
            if best is None or rms < best[1]:
                best = (r.x, rms, float(p))
        return best
    A = design(kind, eps, emax=emax)
    r = la.lstsq(A, y, cov=False)
    return r.x, float(np.sqrt(np.mean((A @ r.x - y) ** 2))), None


def predict(kind, c, p, eps, emax):
    return float((design(kind, np.array([eps]), p, emax) @ c)[0])


KINDS = ("pow", "log", "poly3", "poly4")


def fold_fit(eps, y):
    """[(e, a, b, c, rms)] over the grid of e, best first"""
    out = []
    for g in np.geomspace(1e-8, eps.min(), 3000):
        e = eps.min() - g
        A = np.column_stack([np.ones_like(eps), np.sqrt(eps - e), eps - e])
        try:
            r = la.lstsq(A, y, cov=False)
        except la.IllConditioned:
            continue
        out.append((e, *map(float, r.x), float(np.sqrt(np.mean((A @ r.x - y) ** 2)))))
    return sorted(out, key=lambda t: t[-1])


def fold_planted(mutate=None):
    eps = np.geomspace(0.00295, 0.0042, 24)
    rng = np.random.default_rng(1328)
    bad = 0
    for e0, a0 in ((0.0027, 2.3), (0.0022, 2.6)):
        y = a0 - 3.0 * np.sqrt(eps - e0) + 2.0 * (eps - e0) + 1e-12 * rng.standard_normal(len(eps))
        if mutate == "shift":
            y[:3] += 1e-3
        f = fold_fit(eps, y)
        ok = abs(f[0][0] - e0) < 2e-5 and abs(f[0][1] - a0) < 1e-3
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} fold: planted e {e0}, a {a0}; found e {f[0][0]:.6f}, a {f[0][1]:.5f}, rms {f[0][-1]:.1e}")
    return 1 if bad else 0


def run_fold(path, emax, M, col="Delta", emin=0.0):
    eps, y = load(path, emax, M, col, emin)
    f = fold_fit(eps, y)
    best = f[0]
    near = [t for t in f if t[-1] < 3 * best[-1] + 1e-12]
    print(f"{len(eps)} rows, eps {eps.min():.6f} to {eps.max():.6f}")
    print(f"best: e {best[0]:.6f}, Delta at the turning point a {best[1]:.4f}, b {best[2]:.4f}, c {best[3]:.4f}, rms {best[4]:.1e}")
    print(f"fits with rms within 3 times the best: e {min(t[0] for t in near):.6f} to {max(t[0] for t in near):.6f}, a {min(t[1] for t in near):.4f} to {max(t[1] for t in near):.4f}")


def at_d(path, ds, mutate=None):
    """Delta at each D (D > 3) by la.polyfit of degree 3 in eps through the 6 nearest rows of any M (the highest per eps); the miss is of the same
    fit with the row nearest to D left out, at that row; exit 1 when it is above 1e-4 (--mutate=shift moves the nearest row by 1e-3)"""
    eps, y0 = load(path, 1.0, 1)
    bad = 0
    for D in ds:
        e0 = float(np.sqrt(D - 3))
        near = np.argsort(np.abs(eps - e0))[:6]
        y = y0.copy()
        if mutate == "shift":
            y[near[0]] += 1e-3
        x, v = eps[near] - e0, y[near]
        c = la.polyfit(x, v, 3)
        keep = near[1:]
        xo, vo = eps[keep] - e0, y[keep]
        co = la.polyfit(xo, vo, 3)
        miss = float(np.polyval(co, eps[near[0]] - e0) - y[near[0]])
        bad += abs(miss) > 1e-4
        print(f"D {D}: eps {e0:.6f}, Delta {c[-1]:.6f}, dDelta/deps {c[-2]:.3f}, held-out miss {miss:.1e} (rows from eps {eps[near].min():.5f} to {eps[near].max():.5f})")
    return bad


def load(path, emax, M, col="Delta", emin=0.0):
    rows = {}
    for r in csv.DictReader(open(path)):
        if r["solved"] != "yes" or float(r["eps"]) > emax or float(r["eps"]) <= emin:
            continue
        if r["eps"] not in rows or int(r["M"]) > int(rows[r["eps"]]["M"]):
            rows[r["eps"]] = r
    rows = sorted((r for r in rows.values() if int(r["M"]) >= M), key=lambda r: float(r["eps"]))
    return np.array([float(r["eps"]) for r in rows]), np.array([float(r[col]) for r in rows])


def planted(mutate=None):
    eps = np.geomspace(0.006, 0.02, 14)
    rng = np.random.default_rng(1195)
    truth = {"pow": lambda e: 1.2 + 0.05 * e ** -0.5, "log": lambda e: 1.5 + 0.03 * np.log(1 / e) + 0.004 * np.log(1 / e) ** 2,
             "poly3": lambda e: 1.9 - 5 * e + 300 * e**2 - 6000 * e**3, "poly4": lambda e: 1.9 - 5 * e + 300 * e**2 - 6000 * e**3 + 4e4 * e**4}
    bad = 0
    for k0 in KINDS:
        y = truth[k0](eps) + 1e-12 * rng.standard_normal(len(eps))
        if mutate == "shift":
            y[np.argsort(eps)[:3]] += 1e-3
        c, rms, p = fit(k0, eps, y, 0.02)
        got, want = predict(k0, c, p, 0.004, 0.02), float(truth[k0](0.004))
        ok = abs(got / want - 1) < 1e-6
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {k0}: Delta(0.004) {got:.9f} for {want:.9f}, rms {rms:.1e}" + (f", p {p}" if p else ""))
        others = {k: fit(k, eps, y, 0.02)[1] for k in KINDS if k != k0}
        print("     rms of the other families on it: " + ", ".join(f"{k} {v:.1e}" for k, v in others.items()))
    return 1 if bad else 0


def run_fit(path, emax, M):
    eps, y = load(path, emax, M)
    print(f"{len(eps)} rows, eps {eps.min():.5f} to {eps.max():.5f}, Delta {y[-1]:.6f} to {y[0]:.6f}")
    for k in KINDS:
        c, rms, p = fit(k, eps, y, emax)
        print(f"{k:6s} rms {rms:.2e}" + (f", p {p:.2f}" if p else "") + f", coefficients {np.array2string(c, precision=5)}; Delta at eps 0.004 {predict(k, c, p, 0.004, emax):.4f}, at 0.001 {predict(k, c, p, 0.001, emax):.4f}, at 0 {'diverges' if k in ('pow', 'log') else format(c[0], '.4f')}")
    slope = np.diff(y) / np.diff(np.log(eps))
    mid = np.sqrt(eps[1:] * eps[:-1])
    print("local d Delta / d ln eps between neighbours: " + ", ".join(f"{m:.4f}:{s:.4f}" for m, s in zip(mid[::2], slope[::2])))


if __name__ == "__main__":
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    if pos[0] == "planted":
        sys.exit(planted(kw.get("mutate")))
    if pos[0] == "at":
        sys.exit(1 if at_d(pos[1], [float(v) for v in pos[2:]], kw.get("mutate")) else 0)
    if pos[0] == "fold":
        bad = fold_planted(kw.get("mutate"))
        run_fold(pos[1], float(kw.get("emax", 0.004)), int(kw.get("M", 128)), kw.get("col", "Delta"), float(kw.get("emin", 0.0)))
        sys.exit(bad)
    run_fit(pos[1], float(kw.get("emax", 0.02)), int(kw.get("M", 128)))
