"""Enclosures for the change-of-T part of K2 (notes/SECOND_EXISTENCE_PROOF_STEPS.md section 7): b, the sup norm of DN along the orbit
on E_(eta_m), and X2, the l1 norm of x_bar_tt for the third term. Then the table of exgaps_tpart.py with them.

    python3 exrig_tpart.py PROFILES.npz,MORE.npz,... [--orbit data/exist2_orbit.json] [--mutate=NAME]      exits 1 on a miss

b. `cone_tail.Bbar` (upward rounding, the certified profiles of `cone_defect.py verify --profiles`) maps a bound P(x) of |v| on the
sets x E to a bound of |DN v| on the same sets. With P = (1, 1) for every x, its value at x = 1 is a bound b_j of sup_E |DN(x_bar(t)) v|
for every v with |v| <= 1 on E, t in part j of the half echo; b = the largest over the 560 parts, times (1 + infl) for the profiles'
inflation. E_(eta_m) is inside E (eta_m < 0.22) and the profiles bound the coefficient functions on the bigger set, so b is also a bound
of the sup norm of DN on E_(eta_m) -> sup norm on E_(eta_m) (the rays from 0 to a point of E_(eta_m) lie in it). The grid is that of
`cone_tail.run`.

X2. On each window x_bar is a polynomial in u of degree K and in t = (s - s_c)/h of degree N (integers scaled by 2^P, from `walk`).
The third term of K2, dT dT' d/dt f(Phi_t(x_bar)) = dT dT' x_bar_tt up to the residual of `verify` (at most 1.1e-22 in the run of exrig_h1.py), is bounded in
l1_(eta*) (sum of cosh(n eta*) |c_n|, q plus W) by (Nw / T)^2 sum_n cosh(n eta*) sum_k k (k - 1) |F_kn| / 2^P, largest over the windows,
upward rounded by 1 + 1e-9 (a sum of nonnegative terms). It is the value at the stored orbit, not over the tube.

Control. `--float ORBIT.npz` (the float64 orbit of solution 2, raw I1326-exist2/s2_n100_h2.npz) gives a lower bound b_lo of the same
operator norm: the largest sup_E |DN(x_j) v| / sup_E |v| over the stored times x_j and random polynomials v. The run exits 1 when b < b_lo.

Mutations (each must exit 1): coef (profiles times 0.001: b falls below b_lo), nocosh (weight 1 in place of cosh(n eta)) and notau (1 / tau in
place of 1 / tau^2): X2 falls below second differences of the window polynomials in u at random points of E_(eta*). `--every N` takes every
N-th part for the controls.
"""
import argparse
import csv
import json
import os
import sys

import numpy as np
from flint import arb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cone_defect as cd  # noqa: E402
import cone_tail as ct  # noqa: E402
import exgaps_tpart as et  # noqa: E402

MUT = None
ETA_STAR = et.ETA_STAR


def load_profiles(files):
    ds = [np.load(f) for f in files.split(",")]
    at = 0
    for d in ds:
        if int(d["first"]) != at or tuple(d["names"]) != cd.PROFILE or float(d["T"]) != float(ds[0]["T"]):
            ct.fail("the files of profiles do not follow each other")
        at = int(d["last"])
    prof, xi, T = np.concatenate([d["prof"] for d in ds]), ds[0]["xi"], float(ds[0]["T"]) * (1 + 1e-15)
    if at != int(ds[0]["Nw"]) or prof.shape[0] != at * int(ds[0]["parts"]):
        ct.fail("the profiles do not cover the half echo")
    return prof, xi, T, int(ds[0]["parts"])


def b_of(prof, xi, T, infl=1e-6, cells=40, per=10, every=1):
    """The grid of `cone_tail.run` for the first step, and B-bar (1, 1) in every part."""
    prof = prof * (1 + infl) * (0.001 if MUT == "coef" else 1.0)
    eta0 = ct.schedule(T)
    steps = prof.shape[0] * per
    h = T / steps * (1 + 1e-14)
    sbar = float(cd.up(arb(cd.SC.numerator) / cd.SC.denominator + arb(cd.H.numerator) / cd.H.denominator * (arb(cd.ETA.numerator) / cd.ETA.denominator).cosh())) * (1 + 1e-14)
    g1 = 1 / (float(cd.SC) + float(cd.H) * np.cosh(eta0)) * (1 + 1e-14)
    eps = -np.expm1(-h) * g1 * (1 + 1e-14)
    top = 1e-7
    n = int(np.ceil(np.log(1 / top) / (cells * -np.log1p(-eps)))) + 2
    dl = top * np.exp(np.arange(n) * cells * -np.log1p(-eps))[::-1]
    dl = np.r_[dl[dl < 1 - 1e-4], 0.0]
    B = ct.Bbar(prof, xi, sbar)
    B.grid(dl)
    one = np.ones((2, len(dl)))
    use = range(0, prof.shape[0], every)
    last, allc = np.zeros(len(use)), np.zeros(len(use))
    for i, j in enumerate(use):
        B.at(j)
        out = B(one)
        last[i], allc[i] = out[:, -1].max(), out.max()
    return last, allc, len(dl)


_WINDOWS = {}


def windows(orbit):
    if orbit not in _WINDOWS:
        with open(orbit) as fh:
            st = json.load(fh)
        P, Nw, T = st["P"], st["Nw"], int(st["T"], 16)
        _WINDOWS[orbit] = (P, Nw, T / 2.0 ** P / Nw, list(cd.walk(st, Nw)))
    return _WINDOWS[orbit]


def x2_of(orbit, eta):
    """Bound of the l1_(eta) norm (sum of cosh(n eta) |c_n|, q plus W) of x_bar_tt over all windows and u in [0, 1]."""
    P, Nw, tau, wins = windows(orbit)
    best = 0.0
    for j, _, _, _, Fq, FW in wins:
        tot = 0.0
        for F in (Fq, FW):
            rows = np.array([[float(abs(v)) / 2.0 ** P * k * (k - 1) for v in row] for k, row in enumerate(F)])
            tot += (rows.sum(axis=0) @ (np.ones(rows.shape[1]) if MUT == "nocosh" else np.cosh(eta * np.arange(rows.shape[1])))) / (tau if MUT == "notau" else tau ** 2)
        best = max(best, tot * (1 + 1e-9))
    return best


def x2_sample(orbit, eta, n=3000):
    """Second central differences in u of the window polynomials at random (window, u, s on the boundary of E_(eta)): their largest
    sup-norm (q and W summed) is below the l1 norm, so it is a lower bound of x2_of."""
    P, Nw, tau, wins = windows(orbit)
    rng = np.random.default_rng(11)
    z = np.cosh(eta + 1j * rng.uniform(0, np.pi, n))
    idx, us = rng.integers(0, len(wins), n), rng.uniform(0.1, 0.9, n)
    tot, e = np.zeros(n), 2e-3
    for j, (_, _, _, _, Fq, FW) in enumerate(wins):
        m = idx == j
        if not m.any():
            continue
        for F in (Fq, FW):
            F = np.array([[float(v) / 2.0 ** P for v in row] for row in F])
            val = lambda u: np.array([np.polynomial.chebyshev.chebval(zz, np.polynomial.polynomial.polyval(uu, F)) for zz, uu in zip(z[m], u)])
            tot[m] += np.abs(val(us[m] + e) - 2 * val(us[m]) + val(us[m] - e)) / (e * tau) ** 2
    return tot.max()


def b_lower(npz, n=60):
    """Largest sup_E |DN(x_j) v| / sup_E |v| over the stored times of the float64 orbit and random polynomials v (numerical)."""
    from cone_closing import cheb_coef_matrix
    from cone_core import Cone
    d = np.load(npz)
    C = Cone(4.0, int(d["n"]), float(d["sa"]), float(d["sb"]))
    Cm = cheb_coef_matrix(C.n)
    n1 = C.n1
    sc, h = (C.sa + C.sb) / 2, (C.sb - C.sa) / 2
    z = np.cosh(float(cd.ETA) + 1j * np.linspace(0, np.pi, 181))
    V = np.cosh(np.arange(C.n + 1)[:, None] * np.arccosh(z + 0j)[None])
    sup = lambda v: np.array([np.abs(np.tensordot(Cm @ v[i * n1:(i + 1) * n1], V, axes=(0, 0))).max() for i in (0, 1)])
    rng = np.random.default_rng(3)
    best = 0.0
    for j in range(d["X"].shape[0]):
        J = C.DN(d["X"][j])[1]
        for k in range(n):
            c = rng.normal(size=(2, C.n + 1)) * np.exp(-rng.uniform(0.25, 1.5) * np.arange(C.n + 1))
            if k % 2:
                c[:] = 0
                c[rng.integers(2), rng.integers(12)] = 1
            v = np.r_[np.linalg.solve(Cm, c[0]), np.linalg.solve(Cm, c[1])]
            best = max(best, sup(J @ v).max() / sup(v).max())
    return best


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("profiles")
    ap.add_argument("--orbit", default=os.path.join(HERE, "data", "exist2_orbit.json"))
    ap.add_argument("--float", dest="flt", help="float64 orbit npz for the lower bound of b")
    ap.add_argument("--mutate")
    ap.add_argument("--every", type=int, default=1, help="use every N-th part only (the controls; the plain run uses all 560)")
    a = ap.parse_args()
    MUT = a.mutate
    bad = []
    prof, xi, T, parts = load_profiles(a.profiles)
    last, allc, ncell = b_of(prof, xi, T, every=a.every)
    j = int(last.argmax()) * a.every
    b = float(last.max())
    print(f"B-bar(1, 1) on {ncell} cells, {len(last)} parts{'' if a.every == 1 else ' (a subset: controls only)'}: at x = 1 largest {b:.6e} (part {j}, window {j // parts + 1}), "
          f"smallest {last.min():.3e}; over all cells largest {allc.max():.6e}")
    if a.flt:
        lo = b_lower(a.flt)
        print(f"lower bound of the same norm from random v on the float64 orbit: {lo:.6e}; b / lower bound = {b / lo:.2f}")
        if not b >= lo:
            bad.append("b below the float lower bound")
    x2 = x2_of(a.orbit, ETA_STAR)
    low = x2_sample(a.orbit, ETA_STAR)
    print(f"X2 = sup over the orbit of |x_bar_tt|_(l1, eta*) (q + W) <= {x2:.6e}; second differences at random points give at least {low:.6e}")
    if not x2 >= low:
        bad.append("X2 below a sampled value")
    ball = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", "exist2_ball.csv"))):
        if r["solution"] == "2":
            ball[int(r["groups"])] = (float(r["rho"]), float(r["L"]), float(r["K2"]))
    SE = {140: (2.6e5, 3.4e-24), 280: (5.1e5, 3.0e-25)}
    print("| groups | b (enclosed) | c_D | c_conv | c_T | 2L/rho | 2 c_T L | X2 | K2 total | K2 allowed | allowed / total | largest b allowed |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    verdicts = []
    for G in (140, 280):
        eta_m = ETA_STAR + et.growth(G)[0]
        cdv, cc, _ = et.check_B(eta_m)
        cT = cdv + b * cc
        rho, L, K2 = ball[G]
        S, eps = SE[G]
        tot = K2 + 2 * cT * L + x2
        allowed = 1 / (4 * S * S * eps)
        bmax = ((allowed - K2 - x2) / (2 * L) - cdv) / cc
        if tot * 4 * S * S * eps > 1:
            verdicts.append(f"the closing test 4 S^2 K2 eps <= 1 FAILS at {G} groups: {tot * 4 * S * S * eps:.3g}")
        print(f"| {G} | {b:.4e} | {cdv:.4e} | {cc:.4e} | {cT:.4e} | {K2:.2e} | {2 * cT * L:.2e} | {x2:.2e} | {tot:.2e} | {allowed:.2e} | {allowed / tot:.2f} | {bmax:.3e} |")
    print("\n".join(verdicts) or "the closing test holds at both")
    bad += et.bad
    print("FAIL: " + ", ".join(bad) if bad else "PASS")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
