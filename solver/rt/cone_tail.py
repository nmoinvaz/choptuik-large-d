"""An upper bound, with all roundings upward, of what the linearized light-ray flow does over half an echo to data of high
degree: the part that a reduction to polynomials leaves out. D = 4.

    python3 cone_tail.py PROFILES.npz[,MORE.npz,...] --m 350,400,450 [--bar 1e-6] [--csv OUT.csv] [--label 2] [--mutate=NAME]
    python3 cone_tail.py --float ORBIT.npz --m 300 [--label 1]        (profiles of a float64 orbit: numerical evidence only)
    python3 cone_tail.py --selftest ORBIT.npz                         (B-bar against DN on random data; exit 1 on a miss)

`data/exist2_tail.csv` holds the bounds for solution 2 (certified) and, as kind float, for solutions 1 and 2.

PROFILES.npz comes from `cone_defect.py verify --profiles`: upper bounds of the coefficient functions of DN(x_bar) on the sets
xi E, E the ellipse eta_a = 0.22. Claim proved when the program exits 0, for every degree k > m and for v(0) = (T_k, 0) /
cosh(k eta_star) or (0, T_k) / cosh(k eta_star), eta_star = 0.215: the solution of v' = d_s((1 - s) v) + DN(x(t)) v with
any coefficient functions bounded by (1 + infl) times the profiles satisfies sup |v(T)| <= bound < bar on E, in both components.
It uses Lemma 2 and Lemma 3 of notes/SECOND_EXISTENCE_D4.md (Hernanz's Lemmas 19 and 20) and IEEE double precision.

Profiles are step functions on cells of gauges, the value of a cell being a bound on all of it. The grid is carried with the
transport, so that its main term needs no interpolation. One evaluation of B-bar chains fewer than 200 operations on
nonnegative numbers, among them sums of at most 2500 terms, whose relative error stays below 1e-10; each is raised by 1e-9.

Mutations (each must exit 1): coef (profiles times 1.3), trial (the enclosure of a step not iterated), rate (the ellipses
grow 5 % faster than the transport allows), degree (data of degree m / 2); for --selftest: small (profiles times 0.6).
"""
import argparse
import csv
import os
import sys
import time

import numpy as np
from flint import arb, ctx

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cone_defect import ETA, H, PROFILE, SC, up

UP = 1 + 1e-9


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


def rate_below(e0, e1, n=3000):
    """A lower bound, in balls, of the rate at which the transport enlarges the ellipse, over eta in [e0, e1]."""
    h, sc = arb(H.numerator) / H.denominator, arb(SC.numerator) / SC.denominator
    e = arb((e0 + e1) / 2, (e1 - e0) / 2 * (1 + 1e-12))
    sh, ch = e.sinh(), e.cosh()
    lo = None
    for j in range(n):
        th = arb.pi() * arb((j + 0.5) / n, 0.5 / n * (1 + 1e-12))
        v = ((h * sh * ch - (1 - sc) * sh * th.cos()) / (h * (sh * sh + th.sin() ** 2))).lower()
        lo = v if lo is None or v < lo else lo
    return lo


def schedule(T, pieces=200, factor=0.985, mutate=None):
    """eta_0 and a check, in balls, that piecewise linear eta(t) from eta_0 to eta_a grows no faster than the transport allows."""
    ea = float(ETA)
    h, sc = float(H), float(SC)
    th = np.linspace(0, np.pi, 2001)
    sp = lambda e: ((h * np.sinh(e) * np.cosh(e) - (1 - sc) * np.sinh(e) * np.cos(th)) / (h * (np.sinh(e) ** 2 + np.sin(th) ** 2))).min()
    dt = T / pieces
    es = [ea]
    for _ in range(pieces):
        e = es[-1]
        for _ in range(3):
            e = es[-1] - dt * factor * (1.05 / factor if mutate == "rate" else 1.0) * min(sp(e), sp(es[-1]))
        es.append(e)
    ctx.prec = 80
    for a, b in zip(es, es[1:]):
        need = (arb(a) - arb(b)) / arb(dt) * (1 + 1e-12)
        if not need < rate_below(b, a):
            fail(f"the ellipse grows too fast between eta {b:.4f} and {a:.4f}")
    return es[-1]


class Bbar:
    """B-bar on cells of gauges: arrays (cells, columns), the cells' right ends x, rounding upward by the factor UP at the end."""

    def __init__(self, prof, xi, sbar):
        self.prof, self.xi, self.sbar = prof, xi, sbar

    def grid(self, dl):
        """dl: 1 - x at the right ends, decreasing to 0."""
        self.x = 1 - dl
        d = np.empty_like(dl)
        d[1:] = dl[:-1] - dl[1:]
        d[0] = self.x[0]
        x0 = np.r_[0.0, self.x[:-1]]
        x, c = self.x, np.newaxis
        self.w = [d[:, c], (d * (x + x0) / 2)[:, c], (d * (x * x + x * x0 + x0 * x0) / 3)[:, c]]
        self.pw = [x[:, c], (x * x)[:, c], (x ** 3)[:, c]]
        self.i = np.minimum(np.searchsorted(self.xi * (1 - 1e-12), x), len(self.xi) - 1)        # the next set outward

    def at(self, part):
        p = self.prof[part][:, self.i]
        self.c = {k: p[j][:, None] for j, k in enumerate(PROFILE)}

    def A(self, k, p):
        return np.cumsum(self.w[k] * p, axis=0) / self.pw[k]

    def volterra(self, k, f, g):
        """The least step function y with y >= x^-(k+1) int t^k (f + g y)."""
        X, w = self.pw[k], self.w[k]
        ab = w * g / X
        if not (ab < 0.5).all():
            fail("a cell is too wide for the Volterra bound")
        r = 1 / (1 - ab)
        L = np.cumprod(r, axis=0)
        S = L * np.cumsum(w * f * r / L, axis=0)
        return S / X

    def __call__(self, P):
        nq, nw = terms(self.c, P[0], P[1], self.A, self.volterra, lambda f: self.sbar * np.cumsum(self.w[0] * f, axis=0), 1)
        return np.maximum.accumulate(np.array([nq, nw]), axis=1) * UP


def terms(c, q, W, A, V, I, sg):
    """DN applied to (q, W) (Hernanz's Appendix A) from its coefficient functions c, the averages A(k, f), the solution V(k, f, g) of
    y = A_k[f + g y] and the integral I from s = 0. sg = -1 is DN; sg = 1, with profiles for the functions, is B-bar."""
    dPsi = A(1, q)
    dch = V(1, c["c1"] * W + sg * 2 * c["sPsi"] * dPsi, c["skap"])
    dchi = c["chi"] * I(W + sg * 2 * dch)
    db = V(0, dchi + sg * 2 * c["sbeta"] * dch, sg * 2 * c["c"])
    y = c["Psi"] * db + c["beta"] * dPsi + sg * c["sZ"] * dch
    dZ = V(0, y, sg * c["c"])
    dF = 2 * c["PboX"] * dPsi + c["P2oX"] * db + sg * c["P2boX2"] * dchi
    dM = V(2, dF + sg * c["sM"] * dch, sg * c["c"])
    dchih = A(0, c["kap"] * dchi + c["chi"] * (W + sg * 2 * dch))
    two = 2 * c["ch"] * db + 2 * c["beta"] * dch
    dbh = A(1, dchih + sg * two)
    dbp = dchih + sg * dbh + sg * two
    dcp = c["c1"] * (W + sg * dch) + c["sWc"] * dch + sg * 2 * c["sPsi"] * dPsi
    nq = (c["Psi"] * dbp + c["bp"] * dPsi + c["q2P"] * dbh + c["bh"] * (q + sg * 2 * dPsi) + sg * c["Z"] * dcp + sg * c["cp"] * dZ
          + sg * c["bPcZ"] * dch + sg * c["ch"] * (y + sg * c["c1"] * dZ))
    nw = sg * 2 * c["Psi"] * dZ + sg * 2 * c["Z"] * dPsi + 2 * c["M"] * dchi + 2 * c["chi"] * dM
    return nq, nw


def edge(dl, ms, eta0, eta_star, n=30000):
    """Bounds of |T_k| / cosh(k eta_star), k > m, on the sets x E_(eta_0), x = 1 - dl."""
    th = np.pi * (2 * np.arange(n) + 1) / (2 * n)
    s = float(SC) + float(H) * np.cosh(eta0 + 1j * th)
    out = []
    for x in 1 - dl:
        t = (x * s - float(SC)) / float(H)
        rho = x * np.cosh(eta0) * np.pi / (2 * n)
        c = ((np.abs(t - 1) + np.abs(t + 1)).max() / 2 + rho) * (1 + 1e-12)
        out.append(np.log(c + np.sqrt(c * c - 1)) * (1 + 1e-12))
    e = np.maximum.accumulate(np.array(out))
    p = np.array([np.minimum(1.0, 2 * np.exp(-(m + 1) * (eta_star - e))) for m in ms]).T * UP
    return np.array([p, p])


def run(prof, xi, T, ms, eta_star=0.215, per=10, cells=40, infl=1e-6, mutate=None, log=True):
    prof = prof * (1 + infl) * (1.3 if mutate == "coef" else 1.0)
    if mutate == "degree":
        ms = [m // 2 for m in ms]
    eta0 = schedule(T, mutate=mutate)
    steps = prof.shape[0] * per
    h = T / steps * (1 + 1e-14)
    sbar = float(up(arb(SC.numerator) / SC.denominator + arb(H.numerator) / H.denominator * (arb(ETA.numerator) / ETA.denominator).cosh())) * (1 + 1e-14)
    g1 = 1 / (float(SC) + float(H) * np.cosh(eta0)) * (1 + 1e-14)
    eps = -np.expm1(-h) * g1 * (1 + 1e-14)
    fac = (1 + 1e-14) / (1 - eps)
    top = 1e-7
    n = int(np.ceil(np.log(1 / top) / (cells * -np.log1p(-eps)))) + 2
    dl = top * np.exp(np.arange(n) * cells * -np.log1p(-eps))[::-1]
    dl = np.r_[dl[dl < 1 - 1e-4], 0.0]
    P = edge(dl, ms, eta0, eta_star)
    start = P.max(axis=(0, 1))
    B = Bbar(prof, xi, sbar)
    em = np.exp(-h) * (1 + 1e-14)
    if log:
        print(f"eta from {eta0:.5f} to {float(ETA)}; {steps} steps, {len(dl)} cells, {len(ms)} starts of size " + " ".join(f"{v:.2e}" for v in start))
    nx = lambda Q: np.concatenate([Q[:, 1:], Q[:, -1:]], axis=1)               # values at the old cells' right ends
    t0, hist = time.time(), []
    for j in range(steps):
        B.grid(dl)                                                            # the operators act before the transport, on the old cells
        B.at(j // per)
        b0 = B(nx(P))                                                         # B-bar T P, T P read on the old cells
        R = P + h * b0
        Q = R * (1.0 if mutate == "trial" else 1 + 1e-3)
        for it in range(60):
            bQ = B(nx(Q))
            need = (P + h * bQ) * UP
            if (Q >= need).all():
                break
            if mutate == "trial":
                fail(f"step {j + 1}: the enclosure does not hold")
            Q = np.maximum(Q, need * (1 + 1e-3))
        else:
            fail(f"step {j + 1}: no enclosure after 60 trials")
        P = (em * P + h * b0 + 0.5 * h * h * B(nx(bQ))) * UP
        P = np.maximum.accumulate(P, axis=1)
        dl = dl * fac
        keep = dl < 1 - 1e-6
        dl, P = dl[keep], P[:, keep]
        if (j + 1) % cells == 0:
            dl = np.r_[dl[:-1], top, 0.0]
            P = np.concatenate([P, P[:, -1:]], axis=1)
        hist.append(P.max(axis=(0, 1)))
        if log and (j + 1) % (steps // 8) == 0:
            print(f"  {(j + 1) / steps:.3f} of the half echo: " + " ".join(f"{v:.2e}" for v in hist[-1]) + f"   {time.time() - t0:.0f} s", flush=True)
    return start, P.max(axis=(0, 1)), eta0


def float_profiles(orbit, parts=560):
    """Profiles of a float64 orbit on the 40 sets, by cone_majorant.py (no rounding bounds)."""
    import cone_majorant as cm
    M = cm.Majorant(orbit, float(ETA), 140, shells=40)
    xi = np.arange(1, 41) * 0.025
    pr = np.array([[np.interp(xi, M.shells, p) for p in row] for row in M.prof])
    return pr[:, [cm.NAMES.index(k) for k in PROFILE]], xi, M.T


def selftest(orbit, mutate=None):
    """(1) `terms` with the true signs is the derivative of the flow's N (cone_core.py), and is not with any one of the 23 functions
    set to 0. (2) |DN v| <= B-bar |v| on the 40 sets, for random polynomials v."""
    import cone_majorant as cm
    from cone_closing import cheb_coef_matrix
    from cone_core import Cone
    M = cm.Majorant(orbit, float(ETA), 70, shells=40)
    d = np.load(orbit)
    C = Cone(4.0, int(d["n"]), float(d["sa"]), float(d["sb"]))
    Cm, n1 = cheb_coef_matrix(C.n), C.n1
    rng = np.random.default_rng(7)
    As = [C.A0, C.A1, C.A2]
    solve = lambda k, f, g: np.linalg.solve(np.eye(n1) - As[k] @ np.diag(g[:, 0]), As[k] @ f)
    x = d["X"][9]
    J = C.DN(x)[1]
    f = {k: cm.coefficients(C, x)[cm.NAMES.index(k)][:, None] for k in PROFILE}
    v = np.array([rng.normal(size=(C.n + 1, 5)) * np.exp(-0.8 * np.arange(C.n + 1))[:, None] for _ in range(2)])
    v = np.linalg.solve(Cm, v)
    true = J @ np.vstack([v[0], v[1]])
    miss = lambda c: np.abs(np.vstack(terms(c, v[0], v[1], lambda k, g: As[k] @ g, solve, lambda g: C.SA0 @ g, -1)) - true).max() / np.abs(true).max()
    e = miss(f)
    drop = {k: miss({**f, k: 0 * f[k]}) for k in PROFILE}
    low = min(drop, key=drop.get)
    print(f"the 23 terms with their signs against DN: {e:.1e}; with one function left out at least {drop[low]:.1e} ({low})")
    bad = []
    if not e < 1e-9:
        bad.append("the terms are not DN")
    if not drop[low] > 1e-6:
        bad.append(f"leaving out {low} goes unnoticed")
    xi = np.arange(1, 41) * 0.025
    z = (xi[:, None] * M.E.edge[None, :] - M.E.sc) / M.E.h
    V = np.cosh(np.arange(C.n + 1)[:, None, None] * np.arccosh(z + 0j)[None])
    sup = lambda v: np.array([np.maximum.accumulate(np.abs(np.tensordot(Cm @ v[i * n1:(i + 1) * n1], V, axes=(0, 0))).max(axis=1)) for i in (0, 1)])
    worst = 0.0
    dl = np.r_[1 - np.linspace(0.005, 0.995, 199), 0.0]
    for j in (0, 9, 20, 33):
        x = d["X"][j]
        J = C.DN(x)[1]
        f = cm.coefficients(C, x) @ Cm.T
        f[np.abs(f) < 1e-11] = 0
        pr = np.array([np.maximum.accumulate(np.abs(np.tensordot(r, V, axes=(0, 0))).max(axis=1)) for r in f])
        pr = pr[[cm.NAMES.index(k) for k in PROFILE]] * (1 + 1e-6)
        if mutate == "small":
            pr = pr * 0.6
        B = Bbar(pr[None], xi, M.E.sbar)
        B.grid(dl)
        B.at(0)
        for k in range(40):
            c = rng.normal(size=(2, C.n + 1)) * np.exp(-rng.uniform(0.25, 1.5) * np.arange(C.n + 1))
            if k % 2:
                c[:] = 0
                c[rng.integers(2), rng.integers(12)] = 1
            v = np.r_[np.linalg.solve(Cm, c[0]), np.linalg.solve(Cm, c[1])]
            pv, pw = sup(v), sup(J @ v)
            i = np.minimum(np.searchsorted(xi, 1 - dl - 1e-12), 39)
            b = B(pv[:, i][:, :, None])[:, :, 0]
            g = np.searchsorted(1 - dl, xi - 1e-9)
            worst = max(worst, (pw / b[:, g]).max())
    print(f"largest |DN v| over its bound: {worst:.3f}")
    if not worst <= 1:
        bad.append("B-bar does not bound DN")
    if bad:
        fail("; ".join(bad))
    print("PASS")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("profiles")
    ap.add_argument("--float", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--m", default="350,400,450")
    ap.add_argument("--bar", type=float, default=1e-6)
    ap.add_argument("--per", type=int, default=10)
    ap.add_argument("--infl", type=float, default=1e-6)
    ap.add_argument("--label", default="")
    ap.add_argument("--csv")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    if a.selftest:
        return selftest(a.profiles, a.mutate)
    if a.float:
        prof, xi, T = float_profiles(a.profiles)
    else:
        ds = [np.load(f) for f in a.profiles.split(",")]
        at = 0
        for d in ds:
            if int(d["first"]) != at or tuple(d["names"]) != PROFILE or float(d["T"]) != float(ds[0]["T"]):
                fail("the files of profiles do not follow each other")
            at = int(d["last"])
        prof, xi, T = np.concatenate([d["prof"] for d in ds]), ds[0]["xi"], float(ds[0]["T"]) * (1 + 1e-15)
        if at != int(ds[0]["Nw"]) or prof.shape[0] != at * int(ds[0]["parts"]):
            fail("the profiles do not cover the half echo")
    ms = [int(v) for v in a.m.split(",")]
    st, en, eta0 = run(prof, xi, T, ms, per=a.per, infl=a.infl, mutate=a.mutate)
    for m, u, v in zip(ms, st, en):
        print(f"degrees above {m}: at most {v:.3e} on E after half an echo (start {u:.2e}, ln growth {np.log(v / u):.2f})")
    if a.csv:
        new = not os.path.exists(a.csv)
        with open(a.csv, "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new:
                w.writerow("solution,kind,T,eta_0,steps,infl,m,start,bound".split(","))
            for m, u, v in zip(ms, st, en):
                w.writerow([a.label, "float" if a.float else "certified", repr(T), f"{eta0:.6f}", prof.shape[0] * a.per, a.infl, m, f"{u:.4e}", f"{v:.4e}"])
    if not (en < a.bar).all():
        fail(f"a bound exceeds {a.bar}")
    print("PASS")


if __name__ == "__main__":
    main()
