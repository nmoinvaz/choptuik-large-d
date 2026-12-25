"""Fits of Delta(eps) from solver/rt/data/rt_d3.csv (the walk in W = eps w and eps, issue #1195, #1328), their planted-truth control
and the local exponents.

    python3 solver/rt/rt_d3_fit.py planted [--mutate=shift]       fits of known functions on the same eps; exit 1 when one is missed
    python3 solver/rt/rt_d3_fit.py fit CSV [--emax=0.02] [--M=128]  the fits of the rows with eps <= emax (the highest M per eps)

Families (each linear in its coefficients, a fit by la.lstsq: double-double, rounded once to float64):
  pow    Delta = a + b eps^-p, p on a grid of 0.02 to 2 (the p with the least rms)
  log    Delta = a + b ln(1/eps) + c ln(1/eps)^2
  poly3  Delta = polynomial of degree 3 in eps / emax
  poly4  degree 4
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
    rows = {}
    for r in csv.DictReader(open(path)):
        if r["solved"] != "yes" or float(r["eps"]) > emax or float(r["eps"]) <= 0:
            continue
        key = r["eps"]
        if key not in rows or int(r["M"]) > int(rows[key]["M"]):
            rows[key] = r
    rows = [r for r in rows.values() if int(r["M"]) >= M]
    rows.sort(key=lambda r: float(r["eps"]))
    eps = np.array([float(r["eps"]) for r in rows])
    y = np.array([float(r["Delta"]) for r in rows])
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
    run_fit(pos[1], float(kw.get("emax", 0.02)), int(kw.get("M", 128)))
