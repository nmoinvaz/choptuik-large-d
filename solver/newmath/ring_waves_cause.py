#!/usr/bin/env python3
"""ring_waves_cause.py: what feeds the growth of waves on solution 1 at D = 3.5, where no light can circle (#1335, notes/RING_WAVES_CAUSE.md).

Three tests on the solver of ring_waves.py (imported, not copied), each with a forecast written before its run (forecast.md of the run folder):
  frozen   (b) c and a replaced by the first harmonics of their echo series: --kmax=0 keeps the echo average only, --kmax=10 the first six even harmonics.
           The rates are those of `ring_waves.py rates` on the changed background.
  energy   (c) the energy of the leading wave, e = x^n c G with G = (|Pi|^2 + |W_x|^2 + q |W|^2) / 2, q = a^2 Lam / x^2, E = int_0^1 e dx, obeys
               dE/dtau = int x^n [(n - 1) c + D c] G dx + int x^(n-2) c Lam (D a^2) W^2 / 2 dx - e(1) + c^2 Pi W_x (1),   D = d/dtau + x d/dx
           (the Pi W_x terms cancel by x c_x = (n - 1) c (a^2 - 1)).  For the leading mode E grows as exp(2 Re lambda tau), so the four terms, each divided by E and
           averaged over a half echo, add up to 2 Re lambda.  The sum is true by construction; what the split says is the sign and the place of each term.
  leak     (a) K, the decay rate of the number of rays still inside (light_rays_check.py caught), and lambda = n/2 - K/2.
  flat     planted truth: the exact flat-space solutions (rate -l - k) and the same with a constant c = 1.3 (x -> x / 1.3) must sum to 2 lambda; the static background
           of D = 3.4 (echo average) gives the same rates from the time-domain solver and from the eigenvalues of its operator (ring_waves.py monodromy)
  avgV     the rings of a static metric built from each state by an average over tau, as the extrema in x of V = alpha^2 / x^2 - a^2 (alpha = c a): A means of a and c, B means of
           a and alpha, C means of a^2 and alpha^2, D means of ln a and ln alpha, F means of ln c and a^2; E the stationary points of the tau mean of the ray energy
           h = p + (c / x) sqrt(p^2 + a^2) in (x, p).  Planted: c = 1.3, a = 1 + 6 x^2 (roots of a polynomial).  The answer depends on the average
  consist  the residual of x c_x = (n - 1) c (a^2 - 1) for the stored series, for (i) c = exp(<ln c>), a^2 = <a^2> and (ii) the means of c and a
  frozen   with --kmax=i or ii: the rates on the backgrounds (i) and (ii) of `consist`; (ii) takes the coefficient of W_x / x as n + x c_x / c from the derivative of the mean c
  identity the energy identity on an exact, time-dependent test background with fields that do not solve the equations (the equations' residual enters as a term)
Controls (each must exit 1): --mutate=novol|nodc|noda|noflux|signflux|notrans on `identity` and `energy` (and the first four on `flat`); --mutate=novterm on `avgV` (drops the a term of V; exit 1 from the planted check); --mutate=nolog on `consist` (builds (i) from the mean of c); --mutate=nocx on `frozen --kmax=i,ii` (the old coefficient; exit 1 from the coefficient check); --mutate=noharm on `frozen` (ignores --kmax; exit 1 when a row keeps more than 2 kmax + 1 harmonics); --mutate=nonorm on `leak`.

    ring_waves_cause.py flat [--mutate=...]
    ring_waves_cause.py identity [--mutate=...]
    ring_waves_cause.py energy BG.npz L ... [--csv=ring_waves_cause_energy.csv --prof=ring_waves_cause_profile.csv --S=48 --series=ring_waves_pulse_series.csv]; --ps=0,2,one,xn adds the energies int x^n G dx and int G dx (--series keeps the terms of every moment)
    ring_waves_cause.py frozen BG.npz L --kmax=0,2,4,10,all [--nochecks] [--csv=ring_waves_cause_frozen.csv]
    ring_waves_cause.py avgV STATE.npz ... [--csv=ring_waves_cause_avgV.csv]
    ring_waves_cause.py consist STATE.npz ... [--csv=ring_waves_cause_consist.csv]    bars: real 1e-3 (set after the first run, which gave 3.1e-4 at D 3.2), (i) 1e-5, (ii) must be above 1e-3, all of the scale |x c_x|
    ring_waves_cause.py leak STATE.npz ... [--rays=20000] [--csv=ring_waves_cause_leak.csv]
    ring_waves_cause.py merge ring_waves_cause_rates.csv scan_*.csv
    ring_waves_cause.py merge_rings ring_waves_cause_birth.csv light_rays_rings.csv rings_*.csv     the rows of `light_rays.py rings` below D 3.5
    ring_waves_cause.py tables [--dir=.]          the markdown tables of notes/RING_WAVES_CAUSE.md from the csv files; exit 1 if a file's own bar fails (sum rule 1e-3, second method 1e-2,
                                                  harmonic counts 1e-2, half-echo trace of the rings 1e-5); --mutate=gap adds 0.01 to 2 Re lambda and to the stable ring at nq 240, and must exit 1

Files in this folder: ring_waves_cause_rates.csv (merge), ring_waves_cause_energy.csv, ring_waves_cause_profile.csv (energy), ring_waves_cause_frozen.csv (frozen),
ring_waves_cause_leak.csv (leak), ring_waves_cause_avgV.csv (avgV), ring_waves_cause_consist.csv (consist), ring_waves_cause_birth.csv (merge_rings), ring_waves_cause_second.csv (the rows of `ring_waves.py second` for D 3.55 and 3.7, l = 2).

Float64 only; no 80-bit longdouble."""
import csv
import os
import sys

import numpy as np
from scipy.integrate import simpson

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
mutate = OPTS.get("mutate")
assert mutate in (None, "novol", "nodc", "noda", "noflux", "signflux", "noharm", "nonorm", "notrans", "novterm", "nolog", "nocx", "gap", "nowt", "noinner"), mutate
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]
import ring_waves as rw
import light_rays as lr
import light_rays_check as lrc
sys.argv = _argv

ENERGY_HEAD = ["D", "l", "p", "re", "im", "res", "xmin", "dxi", "S", "vol", "dc_t", "dc_x", "da_t", "da_x", "transport", "flux", "sum", "two_re", "gap", "vol_x_above_0.7", "dc_x_above_0.7", "c_at_1", "c1_miss", "mutate"]
PROF_HEAD = ["D", "l", "x", "vol", "dc_t", "dc_x", "da_t", "da_x", "energy"]
FROZEN_HEAD = ["D", "l", "kmax", "nk", "rank", "re", "im", "residual", "dre_grid", "dre_dt", "dre_xmin", "converged", "N", "dxi", "xmin", "mutate"]
LEAK_HEAD = ["state", "D", "n", "T_half", "rays", "after_1", "after_2", "after_3", "after_5", "K_1_2", "K_2_3", "K_3_5", "K_3_5_is_bound", "n_over_2_minus_K_3_5_over_2", "mutate"]
RATES_HEAD = rw.RATE_HEAD


class VBg(rw.Bg):
    """a Bg with only some harmonics of c and a (kmax), the x-derivatives of their coefficients, and a constant background for planted tests"""

    def __init__(s, path=None, kmax=None, **kws):
        super().__init__(path, **kws)
        if path is not None and kmax is not None:
            m = s.kk <= kmax; s.kk, s.ww, s.Ck = s.kk[m], s.ww[m], s.Ck[:, :, m]

    @classmethod
    def static(cls, n, om, c0, a0=1.0):
        s = cls.__new__(cls); s.flat = False; s.n = n; s.om = om; s.Delta = 2 * np.pi / om; s.D = n + 2; s.Nq1 = 1; s.half = 0.0
        s.kk = np.array([0]); s.ww = np.array([1.0]); s.Ck = np.array([[[a0]], [[c0]]]); return s

    @classmethod
    def logmean(cls, path):
        """the static background c = exp(<ln c>), a^2 = <a^2> (means over tau of the stored series): x c_x = (n - 1) c (a^2 - 1) holds for it since the equation is linear in ln c"""
        s = cls(path); z = np.load(path); a, c = z["F"][2], z["F"][3]; u = np.cos(np.pi * np.arange(s.Nq1) / (s.Nq1 - 1)); V = np.polynomial.chebyshev.chebvander(u, s.Nq1 - 1)
        s.kk = np.array([0]); s.ww = np.array([1.0]); s.Ck = np.stack([np.linalg.solve(V, np.sqrt((a * a).mean(1))), np.linalg.solve(V, np.exp(np.log(c).mean(1)))])[:, :, None]; return s

    def at_nodes_x(s, xs):
        """harmonic coefficients of x d/dx of c and a at the points xs"""
        if s.Nq1 == 1: z = np.zeros((len(xs), len(s.kk))); return z, z
        dC = np.polynomial.chebyshev.chebder(s.Ck, axis=1); V = np.polynomial.chebyshev.chebvander(1 - 2 * xs ** 2, s.Nq1 - 2)
        return (-4 * xs ** 2)[:, None] * (V @ dC[1]), (-4 * xs ** 2)[:, None] * (V @ dC[0])

    def fields(s, Hs, tau):
        """c, its tau and x d/dx derivatives, a^2 and its two derivatives at the nodes of Hs = (Hc, Ha, Hcx, Hax) and the time tau; D = tau + x d/dx derivatives added"""
        Hc, Ha, Hcx, Hax = Hs; E = s.ww * np.exp(1j * s.om * s.kk * tau); dE = 1j * s.om * s.kk * E
        c = (Hc @ E).real; a = (Ha @ E).real; return c, (Hc @ dE).real, (Hcx @ E).real, a * a, 2 * a * (Ha @ dE).real, 2 * a * (Hax @ E).real


def terms(g, bg, Hs, W, P, tau, p=0):
    """the integrands and the flux of the energy identity for the (complex, as columns re, im) fields W, P (N, B) of the grid g at tau:
    returns the integrals of the terms (vol, dc_t, dc_x, da_t, da_x, transport, and the energy E), the flux, the densities over x and c(1).  The energy is weighted by x^p;
    the terms of the identity carry the weight, the transport term -p x^(p-1) F(x) is added (F = -x e + c^2 x^n Pi W_x is the flux density), the flux through x = 1 is F(1).  The energy does not vanish at the inner edge x_min, so every weight also has the term -u F at x_min (key `inner`)"""
    x, n = g.x, g.n; c, dct, dcx, a2, dat, dax = bg.fields(Hs, tau); Wx = (g.D1 @ W) / x[:, None]; q = (a2 * g.Lam / x ** 2)[:, None]
    G = 0.5 * (P ** 2 + Wx ** 2 + q * W ** 2).sum(1); xn = x ** n
    w2 = 0.5 * xn / x ** 2 * c * g.Lam * (W ** 2).sum(1)
    dens = dict(energy=xn * c * G, vol=xn * (n - 1) * c * G, dc_t=xn * dct * G, dc_x=xn * dcx * G, da_t=w2 * dat, da_x=w2 * dax)
    if mutate == "novol": dens["vol"] = 0 * dens["vol"]
    if mutate == "nodc": dens["dc_t"], dens["dc_x"] = 0 * dens["dc_t"], 0 * dens["dc_x"]
    if mutate == "noda": dens["da_t"], dens["da_x"] = 0 * dens["da_t"], 0 * dens["da_x"]
    Fd = -x * dens["energy"] + c ** 2 * xn * (P * Wx).sum(1); dens["transport"] = -p * Fd / x if p and not isinstance(p, str) else 0 * Fd
    if mutate == "notrans": dens["transport"] = 0 * dens["transport"]
    if isinstance(p, str):
        u, ux, ut = ulike(p, x, n, c, dct, dcx)
        for k in ("vol", "dc_t", "dc_x", "da_t", "da_x"): dens[k] = dens[k] * u
        dens["transport"] = -ux * Fd; dens["dw_t"] = ut * dens["energy"]; dens["energy"] = u * dens["energy"]
        if mutate == "notrans": dens["transport"] = 0 * dens["transport"]
        if mutate == "nowt": dens["dw_t"] = 0 * dens["dw_t"]
        I = {k: float(simpson(v * x, x=g.xi)) for k, v in dens.items()}; flux = float(u[-1] * Fd[-1]); I["inner"] = 0.0 if mutate == "noinner" else -float(u[0] * Fd[0])
        if mutate == "noflux": flux = 0.0
        if mutate == "signflux": flux = -flux
        return I, flux, dens, c[-1]
    I = {k: float(simpson(v * x ** (p + 1), x=g.xi)) for k, v in dens.items()}; I["inner"] = 0.0 if mutate == "noinner" else -float(x[0] ** p * Fd[0])
    flux = float(Fd[-1])
    if mutate == "noflux": flux = 0.0
    if mutate == "signflux": flux = -flux
    return I, flux, dens, c[-1]


def ulike(name, x, n, c, dct, dcx):
    """the weight u(x, tau) that multiplies the energy density e = x^n c G for the energies of the pulse study, with its x and tau derivatives: `one` is E = int x^n G dx (u = 1 / c),
    `xn` is E = int G dx (u = x^-n / c); dcx is x d(c)/dx"""
    cx = dcx / x
    if name == "one": return 1 / c, -cx / c ** 2, -dct / c ** 2
    if name == "xn": return x ** -n / c, -n * x ** (-n - 1) / c - x ** -n * cx / c ** 2, -x ** -n * dct / c ** 2
    raise ValueError(name)


def tsum(I): return I["vol"] + I["dc_t"] + I["dc_x"] + I["da_t"] + I["da_x"] + I["transport"] + I.get("dw_t", 0.0) + I.get("inner", 0.0)


def hs_of(bg, x): Hc, Ha = bg.at_nodes(x); Hcx, Hax = bg.at_nodes_x(x); return Hc, Ha, Hcx, Hax


def flat():
    """planted truth: flat space and a constant c (x -> x / c0), k = 0..3, n = 1.2, 2, 3, l = 2, 3.  At tau = 0 the four terms over E add up to 2 lambda = -2 (l + k), to --bar (1e-4 relative);
    the same after the exact solution is evolved one half echo by the solver (the second bar, 1e-3: the dissipation of the solver; c = 1 only, since with c(1) > 1 the edge x = 1 takes waves in)"""
    bad = 0; bar = float(OPTS.get("bar", 1e-4)); bar2 = 1e-3
    for c0 in (1.0, 1.3):
        for n in (1.2, 2.0, 3.0):
            for l in (2, 3):
                bg = VBg.static(n, 2.0, c0); g = rw.Grid(bg, l, 0.01, 0.01, diss=0.5); Hs = hs_of(bg, g.x)
                for k in range(4):
                    lam = -l - k; w, xw = rw.flat_eigfun(n, l, k, g.x / c0); W = w[:, None]; P = ((lam * w + xw) / c0)[:, None]
                    I, fl, _, _ = terms(g, bg, Hs, W, P, 0.0); s = (tsum(I) + fl) / I["energy"]; err = abs(s - 2 * lam) / abs(2 * lam)
                    if c0 == 1.0: W1, P1 = g.evolve(W.copy(), P.copy(), 0.0); I1, fl1, _, _ = terms(g, bg, Hs, W1, P1, g.T); s1 = (tsum(I1) + fl1) / I1["energy"]
                    else: s1 = np.nan
                    err1 = 0.0 if np.isnan(s1) else abs(s1 - 2 * lam) / abs(2 * lam)
                    ok = err <= bar and err1 <= bar2; bad += not ok
                    rw.say(f"  [{'ok' if ok else 'FAIL'}] c0 {c0} n {n} l {l} k {k}: terms/E {s:+.6f}, after one half echo {s1:+.6f}, 2 lambda {2 * lam:+.1f}; relative {err:.1e} (bar {bar:g}), {err1:.1e} (bar {bar2:g})")
    bad += static_rates()
    rw.say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


def static_rates():
    """the echo average of the D = 3.4 state, which is static: its rates from the time-domain solver against the eigenvalues of the operator (the monodromy of ring_waves.py with
    its two-grid rule): leading Re lambda within 0.01 of an eigenvalue of both grids"""
    path = OPTS.get("bg", "")
    if not os.path.exists(path): rw.say("  [skip] no --bg=STATE.npz given for the static-background test"); return 0
    bad = 0
    for l in (4, 8):
        bg = VBg(path, kmax=0); out, g, _ = rw.rates(bg, l, 0.0015, min(0.02, 0.38 / l), B=16, iters=60, tol=1e-6, diss=5.0, nkeep=4, verbose=False); z = complex(out[0]["re"], out[0]["im"])
        eig = [rw.monodromy(bg, l, N, d)[0] for N, d in ((160, 0.04), (200, 0.1))]; near = [float(np.abs(e - z).min()) for e in eig]; ok = max(near) <= 0.01; bad += not ok
        rw.say(f"  [{'ok' if ok else 'FAIL'}] static D {bg.D:.2f} l {l}: time domain {z.real:+.5f} {z.imag:.4f}i, nearest operator eigenvalue off by {near[0]:.1e}, {near[1]:.1e} on two grids (bar 0.01)")
    return bad


def identity():
    """the identity on a time-dependent test background (a^2 = 1 + s(tau) x^2, c = exp((n - 1) s (x^2 - 1) / 2), c(1) = 1) and fields that are not solutions, for the energy weighted by x^p, p = 0, 1, 2:
    dE_p/dtau against the terms (vol, dc, da, each times x^p), the transport term -p x^(p - 1) F, the flux F(1) and int x^p x^n c Pi S dx (S the residual of the Pi equation), F = -x e + c^2 x^n Pi W_x,
    at two times, to 1e-9 relative, by Gauss-Legendre in x and a symbolic derivative"""
    import sympy as sp
    t, x = sp.symbols("tau x", positive=True); n = sp.Rational(3, 2); Lam = 7; s = 1 + sp.Rational(1, 3) * sp.sin(2 * t)
    a2 = 1 + x ** 2 * s; c = sp.exp((n - 1) * s * (x ** 2 - 1) / 2)
    W = x ** 2 * (1 + x * sp.cos(t) + x ** 2 * sp.sin(2 * t)); P = (sp.diff(W, t) + x * sp.diff(W, x)) / c
    L = sp.diff(W, x, 2) + (1 + (n - 1) * a2) * sp.diff(W, x) / x - a2 * Lam * W / x ** 2; S = sp.diff(P, t) - (-x * sp.diff(P, x) - P + c * L)
    G = (P ** 2 + sp.diff(W, x) ** 2 + a2 * Lam / x ** 2 * W ** 2) / 2; e = x ** n * c * G; Dr = lambda f: sp.diff(f, t) + x * sp.diff(f, x)
    Fd = -x * e + c ** 2 * x ** n * P * sp.diff(W, x)
    pieces = dict(dct=sp.diff(c, t), dcx=x * sp.diff(c, x), cc=c, de1=sp.diff(e / c, t), de2=sp.diff(e * x ** -n / c, t), de=sp.diff(e, t), vol=x ** n * (n - 1) * c * G, dc=x ** n * Dr(c) * G, da=sp.Rational(1, 2) * x ** (n - 2) * c * Lam * Dr(a2) * W ** 2, extra=x ** n * c * P * S, F=Fd, e=e)
    u, wt = np.polynomial.legendre.leggauss(80); xq = 0.5 * (u + 1); wq = 0.5 * wt; bad = 0; fn = {k: sp.lambdify((t, x), v, "numpy") for k, v in pieces.items()}
    x0 = 0.05; xs = x0 + (1 - x0) * xq; ws = (1 - x0) * wq
    for tv in (0.3, 1.1):
        for p in (0, 1, 2):
            wx = xs ** p; I = {k: float((f(tv, xs) * wx * ws).sum()) for k, f in fn.items() if k != "F"}; flux = float(fn["F"](tv, 1.0)); tr = float((-p * xs ** (p - 1.0) * fn["F"](tv, xs) * ws).sum()) if p else 0.0
            inner = 0.0 if mutate == "noinner" else -float(x0 ** p * fn["F"](tv, x0))
            if mutate == "novol": I["vol"] = 0.0
            if mutate == "nodc": I["dc"] = 0.0
            if mutate == "noda": I["da"] = 0.0
            if mutate == "noflux": flux = 0.0
            if mutate == "signflux": flux = -flux
            if mutate == "notrans": tr = 0.0
            miss = abs(I["de"] - (I["vol"] + I["dc"] + I["da"] + tr + flux + inner + I["extra"])) / abs(I["de"]); ok = miss <= 1e-9; bad += not ok
            rw.say(f"  [{'ok' if ok else 'FAIL'}] tau {tv} p {p}: dE/dtau {I['de']:+.8e}, terms {I['vol']:+.4e} {I['dc']:+.4e} {I['da']:+.4e} transport {tr:+.4e} inner {inner:+.4e} flux {flux:+.4e} residual {I['extra']:+.4e}; relative miss {miss:.1e} (bar 1e-9)")
    for tv in (0.3, 1.1):
        for name, key in (("one", "de1"), ("xn", "de2")):
            cn, dct, dcx = fn["cc"](tv, xs), fn["dct"](tv, xs), fn["dcx"](tv, xs); uu, ux, ut = ulike(name, xs, float(n), cn, dct, dcx); F = fn["F"](tv, xs)
            I = {k: float((f(tv, xs) * uu * ws).sum()) for k, f in fn.items() if k in ("vol", "dc", "da", "extra")}; de = float((fn[key](tv, xs) * ws).sum())
            flux = float(fn["F"](tv, 1.0) * ulike(name, np.array([1.0]), float(n), fn["cc"](tv, np.array([1.0])), 0.0, 0.0)[0][0]); tr = float((-ux * F * ws).sum()); wt = float((ut * fn["e"](tv, xs) * ws).sum())
            u0 = ulike(name, np.array([x0]), float(n), fn["cc"](tv, np.array([x0])), 0.0, 0.0)[0][0]; inner = -float(fn["F"](tv, x0) * u0)
            if mutate == "noinner": inner = 0.0
            if mutate == "novol": I["vol"] = 0.0
            if mutate == "nodc": I["dc"] = 0.0
            if mutate == "noda": I["da"] = 0.0
            if mutate == "noflux": flux = 0.0
            if mutate == "signflux": flux = -flux
            if mutate == "notrans": tr = 0.0
            if mutate == "nowt": wt = 0.0
            miss = abs(de - (I["vol"] + I["dc"] + I["da"] + tr + flux + wt + inner + I["extra"])) / abs(de); ok = miss <= 1e-9; bad += not ok
            rw.say(f"  [{'ok' if ok else 'FAIL'}] tau {tv} weight {name}: dE/dtau {de:+.8e}, terms {I['vol']:+.4e} {I['dc']:+.4e} {I['da']:+.4e} transport {tr:+.4e} dw_t {wt:+.4e} inner {inner:+.4e} flux {flux:+.4e} residual {I['extra']:+.4e}; relative miss {miss:.1e} (bar 1e-9)")
    rw.say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


def run_opts(l, D):
    xmin = float(OPTS["xmin"]) if "xmin" in OPTS else rw.default_xmin(D, l); dxi = float(OPTS["dxi"]) if "dxi" in OPTS else min(0.02, 0.38 / l)
    return xmin, dxi, dict(order=6, B=int(OPTS.get("B", 16)), iters=60, tol=1e-5, seed=1, nkeep=4, diss=5.0, xs=None, sig0=50.0)


def energy(path, l):
    """the terms of the identity for the leading mode at (path, l), averaged over a half echo, for the weights x^p of --ps=0,1,2; rows for the energy file (one per p) and, for p = 0, the profile file"""
    bg = VBg(path); xmin, dxi, opt = run_opts(l, bg.D); out, g, _ = rw.rates(bg, l, xmin, dxi, cfl=0.8, verbose=False, **opt); r = out[0]; lam = complex(r["re"], r["im"]); N = g.N
    v = r["vec"]; W = np.stack([v[:N].real, v[:N].imag], 1); P = np.stack([v[N:].real, v[N:].imag], 1); Hs = hs_of(bg, g.x); S = int(OPTS.get("S", 48)); marks = np.round(np.arange(S + 1) * g.nsteps / S).astype(int)
    PS = [int(v) if v.lstrip("-").isdigit() else v for v in str(OPTS.get("ps", "0")).split(",")]; KEYS = ("vol", "dc_t", "dc_x", "da_t", "da_x", "transport", "dw_t"); ser = []
    tot = {p: dict.fromkeys(KEYS + ("flux", "inner"), 0.0) for p in PS}; prof = {k: np.zeros(N) for k in KEYS[:-1] + ("energy",)}; E0 = None; c1 = 0.0; keep = g.nsteps; E_end = None
    for j in range(S + 1):
        tau = marks[j] * g.dt; res = {p: terms(g, bg, Hs, W, P, tau, p) for p in PS}
        ser.append((j, tau, {p: ({k: I.get(k, 0.0) / I["energy"] for k in KEYS + ("inner",)}, fl / I["energy"], I["energy"]) for p, (I, fl, _, _) in res.items()}))
        if j == S: E_end = res[PS[0]][0]["energy"]; break
        for p in PS:
            I, fl, dens, cc = res[p]; E = I["energy"]
            for k in KEYS + ("inner",): tot[p][k] += I.get(k, 0.0) / E / S
            tot[p]["flux"] += fl / E / S
            if p == 0:
                for k in prof: prof[k] += dens[k] / E / S
                c1 = cc
        if E0 is None: E0 = res[PS[0]][0]["energy"]
        g.nsteps = marks[j + 1] - marks[j]; W, P = g.evolve(W, P, tau0=tau); g.nsteps = keep
    two = 2 * lam.real; rows = []; prows = []; gaps = []
    for p in PS:
        t = tot[p]; s = sum(t.values()); gap = two - s; gaps.append(gap)
        if isinstance(p, str): rw.say(f"  D {bg.D:.3f} l {l} weight {p}: 2 Re lambda {two:+.5f}, terms " + " ".join(f"{k} {t[k]:+.4f}" for k in KEYS) + f" flux {t['flux']:+.4f} inner {t['inner']:+.4f}, sum {s:+.5f}, gap {gap:+.1e}"); continue
        if p == 0:
            xa = g.x > 0.7; w = g.x; sh = lambda a: float(simpson((a * w)[xa], x=g.xi[xa]) / simpson(a * w, x=g.xi)); grow = np.log(E_end / E0) / g.T; shv, shc = sh(prof["vol"]), sh(prof["dc_x"])
        else: shv = shc = float("nan")
        rw.say(f"  D {bg.D:.3f} l {l} p {p}: 2 Re lambda {two:+.5f}, terms vol {t['vol']:+.4f} dc_t {t['dc_t']:+.4f} dc_x {t['dc_x']:+.4f} da_t {t['da_t']:+.4f} da_x {t['da_x']:+.4f} transport {t['transport']:+.4f} flux {t['flux']:+.4f}, sum {s:+.5f}, gap {gap:+.1e}")
        rows.append([f"{bg.D:.4g}", l, p, f"{lam.real:.6f}", f"{lam.imag:.6f}", f"{r['res']:.1e}", f"{g.x[0]:.4f}", f"{g.h:.5f}", S, *(f"{t[k]:.6f}" for k in KEYS + ("flux",)), f"{s:.6f}", f"{two:.6f}", f"{gap:.2e}",
                     "" if p else f"{shv:.4f}", "" if p else f"{shc:.4f}", f"{c1:.6f}", f"{abs(c1 - 1):.1e}", mutate or ""])
    xs = np.unique(np.round(np.geomspace(0.02, 1.0, 60), 4))
    if 0 in PS:
        for xv in xs: i = int(np.argmin(np.abs(g.x - xv))); prows.append([f"{bg.D:.4g}", l, f"{g.x[i]:.4f}", *(f"{prof[k][i] * g.x[i]:.5e}" for k in KEYS[:-1] + ("energy",))])
    SERIES[:] = [(bg.D, l, g.T, lam, ser)]
    return rows, prows, gaps


SERIES = []
SERIES_HEAD = ["D", "l", "T", "re", "im", "weight", "j", "tau", "E", "vol", "dc_t", "dc_x", "da_t", "da_x", "transport", "dw_t", "inner", "flux", "mutate"]


def series_rows():
    """one row per weight and moment of the last `energy` call: each term over the energy at that moment, the energy of the moment (its first value is 1 only by the normalization of the mode)"""
    D, l, T, lam, ser = SERIES[0]
    return [[f"{D:.4g}", l, f"{T:.8f}", f"{lam.real:.6f}", f"{lam.imag:.6f}", p, j, f"{tau:.8f}", f"{E:.10e}", *(f"{t[k]:.8e}" for k in ("vol", "dc_t", "dc_x", "da_t", "da_x", "transport", "dw_t", "inner")), f"{fl:.8e}", mutate or ""]
            for j, tau, res in ser for p, (t, fl, E) in res.items()]


COEFFS0 = rw.Grid.coeffs


def coeffs_cx(s, taus):
    """Grid.coeffs with the coefficient of W_xi in E (W_xi,xi + E1 / E W_xi) taken as (n - 1) + x c_x / c, the general form of (n - 1) a^2, from the derivative of the background's c"""
    if mutate == "nocx": return COEFFS0(s, taus)
    c, a2 = s.bg.series(s.Hc, s.Ha, taus); Hcx, _ = s.bg.at_nodes_x(s.x); taus = np.asarray(taus); Ex = s.bg.ww[None, :] * np.exp(1j * s.bg.om * s.bg.kk[None, :] * taus[:, None])
    cx = Ex.real @ Hcx.real.T - Ex.imag @ Hcx.imag.T; c = np.broadcast_to(c, (len(taus), s.N)); a2 = np.broadcast_to(a2, c.shape); E = c * s.e2
    return c, E, E * ((s.n - 1) + cx / c), E * s.Lam * a2


def coeff_check(path, l=2, bar_same=1e-6, bar_differ=1e-3):
    """coeffs_cx must equal Grid.coeffs on the log-mean background (consistent: relative difference of E1 below bar_same) and differ from it on the background of the means (above bar_differ)"""
    bad = 0
    for name, mk, want in (("i", VBg.logmean, "same"), ("ii", lambda p: VBg(p, kmax=0), "differ")):
        g = rw.Grid(mk(path), l, xmin=0.05, dxi=0.1); t = np.array([0.0, 0.5]); e0 = COEFFS0(g, t)[2]; e1 = coeffs_cx(g, t)[2]; rel = float(np.abs(e1 - e0).max() / np.abs(e0).max())
        ok = rel < bar_same if want == "same" else rel > bar_differ; bad += not ok
        rw.say(f"  [{'ok' if ok else 'FAIL'}] ({name}) relative difference of E1, coefficient from c_x against (n - 1) a^2: {rel:.2e} (must be {'below ' + format(bar_same, 'g') if want == 'same' else 'above ' + format(bar_differ, 'g')})")
    return bad


def frozen(path, l):
    """rates on the background cut to the harmonics --kmax (a list, `all` = no cut): rank 1 and 2 rows, with the convergence checks of ring_waves.py unless --nochecks"""
    rows = []; D = VBg(path).D
    for kv in OPTS.get("kmax", "all").split(","):
        km = None if kv in ("all", "i", "ii") or mutate == "noharm" else int(kv)
        rw.Bg = (VBg.logmean if kv == "i" else (lambda p: VBg(p, kmax=0)) if kv == "ii" else lambda p, km=km: VBg(p, kmax=km)); rw.kw.clear(); rw.kw.update({k: v for k, v in OPTS.items() if k in ("xmin", "dxi", "nochecks", "B", "iters", "tol", "seed", "nkeep", "cfl", "order", "diss", "sig0", "xs")})
        rw.Grid.coeffs = coeffs_cx if kv == "ii" else COEFFS0
        try:
            for r in rw.run_rates(path, l)[:2]:
                rows.append([r[0], l, kv, len(rw.Bg(path).kk), r[2], r[3], r[4], r[5], r[6], r[7], r[8], r[9], r[13], r[14], r[15], mutate or ""])
        finally: rw.Grid.coeffs = COEFFS0
    return rows


def decay(a, b, ka, kb, T):
    return float(np.log(max(a, 1) / max(b, 1)) / ((kb - ka) * T)) * (2.0 if mutate == "nonorm" else 1.0)


def leak_planted(K0=0.7, T=1.7, bar=1e-3):
    """counts that fall as exp(-K0 tau) at the half echoes 1, 2, 3, 5 give back K0 through the same formula"""
    N = [round(4e6 * np.exp(-K0 * k * T)) for k in (1, 2, 3, 5)]; ks = (1, 2, 3, 5); bad = 0
    for i, j in ((0, 1), (1, 2), (2, 3)):
        K = decay(N[i], N[j], ks[i], ks[j], T); ok = abs(K / K0 - 1) <= bar; bad += not ok
        rw.say(f"  [{'ok' if ok else 'FAIL'}] planted K0 {K0}: K_{ks[i]}_{ks[j]} {K:.5f}, relative miss {abs(K / K0 - 1):.1e} (bar {bar:g})")
    return bad


def leak(path):
    """K from the count of rays still inside after 1, 2, 3 and 5 half echoes (light_rays_check.py caught, --rays of them): K_a_b = ln(N_a / N_b) / ((b - a) T_half), T_half = pi / omega;
    lambda_pred = n / 2 - K_3_5 / 2.  K_3_5 is a lower bound when N_5 < 20 (then N_5 is set to 20)"""
    z = np.load(path); om, n = float(z["om"]), float(z["n"]); T = np.pi / om; num = int(OPTS.get("rays", 20000)); lrc.KW.update(halves="5", steps="200")
    _, row = lrc.caught(path, num); N = [int(v) for v in row[4:8]]; K = lambda a, b, ka, kb: decay(a, b, ka, kb, T)
    bound = N[3] < 20; N5 = max(N[3], 20); K35 = K(N[2], N5, 3, 5)
    return [os.path.basename(path)[:-4], f"{n + 2:g}", f"{n:g}", f"{T:.5f}", num, *N, f"{K(N[0], N[1], 1, 2):.4f}", f"{K(N[1], N[2], 2, 3):.4f}", f"{K35:.4f}", int(bound), f"{n / 2 - K35 / 2:.4f}", mutate or ""]


def write(rows, path, head): rw.write_rows(rows, path, head)


AVGV_HEAD = ["state", "D", "average", "kind", "x", "V", "Vxx", "mutate"]
AVERAGES = {"A": "means of a and c", "B": "means of a and alpha", "C": "means of a^2 and alpha^2", "D": "means of ln a and ln alpha", "E": "mean of the ray energy p + (c/x) sqrt(p^2 + a^2)", "F": "means of ln c and a^2"}
CONS_HEAD = ["state", "D", "background", "residual", "scale", "mutate"]


def cheb_nodes(N):
    """u_j = cos(pi j / (N - 1)), x_j = sqrt((1 - u_j) / 2) (increasing from 0 to 1) and the matrix of d/du"""
    k = N - 1; u = np.cos(np.pi * np.arange(N) / k); c = np.ones(N); c[0] = c[-1] = 2; c = c * (-1.0) ** np.arange(N)
    dX = u[:, None] - u[None, :]; D = np.outer(c, 1 / c) / (dX + np.eye(N)); D -= np.diag(D.sum(1)); return np.sqrt((1 - u) / 2), D


def ddx(x, D, f):
    """d/dx of f(x^2) on the Chebyshev nodes x: -4 x d/du with u = 1 - 2 x^2, D the matrix of d/du from cheb_nodes"""
    return -4 * x[:, None] * (D @ f) if f.ndim == 2 else -4 * x * (D @ f)


def extrema(x, g, m=8):
    """sign changes in 0 < x < 1 of g(x) (a function of s = x^2 on Chebyshev nodes), refined by brentq on the polynomial through the m nearest nodes in s; kind is the sign of the change: - to + is a minimum of V"""
    from scipy.interpolate import BarycentricInterpolator
    from scipy.optimize import brentq
    s = x * x; out = []
    for j in range(len(s) - 1):
        if s[j] > 0 and g[j] * g[j + 1] < 0:
            lo = min(max(j - m // 2 + 1, 0), len(s) - m); P = BarycentricInterpolator(s[lo:lo + m], g[lo:lo + m])
            r = brentq(P, s[j], s[j + 1], xtol=1e-15); out.append((float(np.sqrt(r)), "min" if g[j] < 0 else "max"))
    return out


def vgrad(x, D, a, al):
    """x^3 V_x / 2 = x al al_x - al^2 - x^3 a a_x for V = al^2 / x^2 - a^2, on the nodes (a, al: nodal arrays, functions of x^2); --mutate=novterm drops the a term"""
    a_x, al_x = ddx(x, D, a), ddx(x, D, al); return x * al * al_x - al ** 2 - (0.0 if mutate == "novterm" else 1.0) * x ** 3 * a * a_x


def energy_grad(x, D, a, c):
    """for the ray energy h = p + (c / x) sqrt(p^2 + a^2) averaged over tau (a, c: (nodes, taus)): p(x) from <dh/dp> = 0, then x^2 <dh/dx> at fixed p there; the zeros of this are the stationary points of <h> (the node x = 1 is left out: there p goes to -infinity)"""
    from scipy.optimize import brentq
    cx, ax = ddx(x, D, c), ddx(x, D, a); g = np.zeros(len(x) - 1)
    for j in range(len(x) - 1):
        if x[j] == 0.0: g[j] = -np.mean(c[j] * a[j]); continue
        f = lambda p: 1 + np.mean(c[j] * p / np.sqrt(p * p + a[j] ** 2)) / x[j]
        p = brentq(f, -1e4, 0.0, xtol=1e-15); S = np.sqrt(p * p + a[j] ** 2)
        g[j] = np.mean((x[j] * cx[j] - c[j]) * S + (0.0 if mutate == "novterm" else 1.0) * c[j] * x[j] * a[j] * ax[j] / S)
    return g


def average_extrema(a, c, which):
    """the extrema in x of the static V (A to D, F) or the stationary points of the averaged ray energy (E) for the series a, c at the Chebyshev nodes: arrays (nodes, taus)"""
    N = a.shape[0]; x, D = cheb_nodes(N); al = a * c; m = lambda f: f.mean(1)
    if which == "E": g = energy_grad(x, D, a, c); return x[:-1], D, g, None
    if which == "A": av, alv = m(a), m(c) * m(a)
    elif which == "B": av, alv = m(a), m(al)
    elif which == "C": av, alv = np.sqrt(m(a * a)), np.sqrt(m(al * al))
    elif which == "D": av, alv = np.exp(m(np.log(a))), np.exp(m(np.log(al)))
    else: av, alv = np.sqrt(m(a * a)), np.exp(m(np.log(c))) * np.sqrt(m(a * a))
    g = vgrad(x, D, av, alv); V = alv ** 2 / np.where(x > 0, x, 1) ** 2 - av ** 2; return x, D, g, V


def avgV_planted(c0=1.3, beta=6.0, bar=1e-9):
    """planted truth: c = 1.3 and a = 1 + 6 x^2 give V = (1 + b s)^2 (c^2 - s) / s with s = x^2, whose extrema are the roots of 2 b s^2 - b c^2 s + c^2 = 0 (x 0.4779 and 0.7855); every average of a series constant in tau, and the ray energy, must return them"""
    N = 121; x, _ = cheb_nodes(N); a = np.tile((1 + beta * x ** 2)[:, None], (1, 4)); c = np.full_like(a, c0); truth = sorted(np.sqrt(np.roots([2 * beta, -beta * c0 ** 2, c0 ** 2]).real)); bad = 0
    for w in "ABCDEF":
        xx, D, g, _ = average_extrema(a, c, w); got = sorted(r for r, _ in extrema(xx, g)); ok = len(got) == 2 and max(abs(np.array(got) - truth)) < bar; bad += not ok
        rw.say(f"  [{'ok' if ok else 'FAIL'}] planted c 1.3, a 1 + 6 x^2, average {w}: found {[round(v, 9) for v in got]}, roots {[round(float(v), 9) for v in truth]} (bar {bar:g})")
    return bad


def state_series(path):
    z = np.load(path); F = z["F"]; return float(z["n"]), F[2], F[3]


def avgV(paths):
    """the extrema of V (and for E the stationary points of the averaged ray energy) of each average of each state; rows for the avgV file"""
    bad = avgV_planted(); rows = []
    if bad: rw.say("planted check FAILED"); return 1
    for path in paths:
        n, a, c = state_series(path); name = os.path.basename(path)[:-4]; D = n + 2; line = f"  D {D:.4f}:"
        for w in "ABCDEF":
            x, Dm, g, V = average_extrema(a, c, w); ex = extrema(x, g)
            for xv, kind in ex: rows.append([name, f"{D:.6g}", w, kind, f"{xv:.9f}", "" if V is None else f"{float(np.interp(xv, x, V)):.9e}", "", mutate or ""])
            if not ex: rows.append([name, f"{D:.6g}", w, "none", "", "", "", mutate or ""])
            line += f" {w} " + (", ".join(f"{k} {xv:.4f}" for xv, k in ex) if ex else "none") + ";"
        rw.say(line)
    if "csv" in OPTS: write(rows, OPTS["csv"], AVGV_HEAD)
    return 0


def consist_rows(path):
    """residual of x c_x = (n - 1) c (a^2 - 1) for the real background (the worst of 6 times), (i) c = exp(<ln c>), a^2 = <a^2>, (ii) means of a and c; --mutate=nolog builds (i) from the means of c and a^2"""
    n, a, c = state_series(path); N = a.shape[0]; x, D = cheb_nodes(N); name = os.path.basename(path)[:-4]; m = (x > 0.05) & (x < 0.95); rows = []
    def res(cc, a2):
        r = x * ddx(x, D, cc) - (n - 1) * cc * (a2 - 1); return float(np.abs(r[m]).max()), float(np.abs(x * ddx(x, D, cc))[m].max())
    ks = np.linspace(0, a.shape[1], 7, dtype=int)[:-1]; worst = max((res(c[:, k], a[:, k] ** 2) for k in ks), key=lambda t: t[0])
    ci = np.exp(np.log(c).mean(1)) if mutate != "nolog" else c.mean(1); a2i = (a * a).mean(1)
    for label, (r, s) in (("real", worst), ("i", res(ci, a2i)), ("ii", res(c.mean(1), a.mean(1) ** 2))): rows.append([name, f"{n + 2:.6g}", label, f"{r:.4e}", f"{s:.4e}", mutate or ""])
    return rows


def load(name):
    d = OPTS.get("dir", HERE); return [r for r in csv.DictReader(open(os.path.join(d, f"ring_waves_cause_{name}.csv"))) if not r.get("mutate")]


def tables():
    """the tables of the note, from the files only; returns the number of failed file bars"""
    bad = 0; f = float
    rates = [r for r in csv.DictReader(open(os.path.join(OPTS.get("dir", HERE), "ring_waves_cause_rates.csv"))) if r["rank"] == "1" and not r["mutate"]]; by = {(f(r["D"]), int(r["l"])): r for r in rates}
    Ds = sorted({d for d, _ in by}); ls = sorted({l for _, l in by})
    print("### Leading Re lambda by D and l\n\n| l | " + " | ".join(f"D {d:g}" for d in Ds) + " |\n|---|" + "---|" * len(Ds))
    for l in ls: print(f"| {l} | " + " | ".join((f"{f(by[(d, l)]['re']):+.3f}" + ("" if by[(d, l)]["converged"] == "1" else " \\*") if (d, l) in by else "") for d in Ds) + " |")
    print("\n\\* moved by more than 0.01 in one of the three checks of ring_waves.py.")
    print("\n### Largest rate and where it crosses 0\n\n| D | best l | largest Re lambda |\n|---|---|---|")
    for d in Ds:
        b = max((r for (dd, l), r in by.items() if dd == d), key=lambda r: f(r["re"])); print(f"| {d:g} | {b['l']} | {f(b['re']):+.4f} |")
    E = sorted(load("energy"), key=lambda r: (f(r["D"]), int(r["l"])))
    for pv in sorted({int(r["p"]) for r in E}):
        print(f"\n### Energy x^{pv}: terms over E, averaged over a half echo, l = 4 (feed = vol + dc + da, work = flux + transport)\n\n| D | 2 Re lambda | feed | vol | dc | da | transport | flux | work | sum | gap |\n|---|---|---|---|---|---|---|---|---|---|---|")
        for r in E:
            if int(r["p"]) != pv or int(r["l"]) != 4: continue
            two = f(r["two_re"]) + (0.01 if mutate == "gap" else 0.0); dc = f(r["dc_t"]) + f(r["dc_x"]); da = f(r["da_t"]) + f(r["da_x"]); feed = f(r["vol"]) + dc + da; work = f(r["flux"]) + f(r["transport"]); gap = two - f(r["sum"])
            bad += abs(gap) > 1e-3; print(f"| {r['D']} | {two:+.4f} | {feed:+.4f} | {f(r['vol']):+.4f} | {dc:+.4f} | {da:+.4f} | {f(r['transport']):+.4f} | {f(r['flux']):+.4f} | {work:+.4f} | {f(r['sum']):+.4f} | {gap:+.1e} |")
    for r in E:
        if int(r["l"]) == 4: continue
        two = f(r["two_re"]) + (0.01 if mutate == "gap" else 0.0); bad += abs(two - f(r["sum"])) > 1e-3
    print("\n### Change of each part from D 3.4 to 3.8, l = 4, as a share of the change of 2 Re lambda\n\n| weight | change of 2 Re lambda | change of feed | share | change of work | share |\n|---|---|---|---|---|---|")
    for pv in sorted({int(r["p"]) for r in E}):
        e = {f(r["D"]): r for r in E if int(r["p"]) == pv and int(r["l"]) == 4}
        if 3.4 in e and 3.8 in e:
            g = lambda r: (f(r["two_re"]), f(r["vol"]) + f(r["dc_t"]) + f(r["dc_x"]) + f(r["da_t"]) + f(r["da_x"]), f(r["flux"]) + f(r["transport"]))
            (t0, f0, w0), (t1, f1, w1) = g(e[3.4]), g(e[3.8]); print(f"| x^{pv} | {t1 - t0:+.4f} | {f1 - f0:+.4f} | {(f1 - f0) / (t1 - t0):.3f} | {w1 - w0:+.4f} | {(w1 - w0) / (t1 - t0):.3f} |")
    Fz = load("frozen"); t = {}
    for r in Fz:
        if r["rank"] == "1": t[(f(r["D"]), int(r["l"]), r["kmax"])] = f(r["re"])
    print("\n### Frozen background: leading Re lambda by the harmonics kept (kmax 0 = means of c and a with the coefficient 1 + (n - 1) a^2, which is not a wave on an averaged metric; real = ring_waves_cause_rates.csv)\n\n| D | l | kmax 0 | kmax 2 | kmax 4 | kmax 10 | all (real) |\n|---|---|---|---|---|---|---|")
    for d, l in sorted({(k[0], k[1]) for k in t if k[2] in ("0", "2", "4", "10")}):
        cells = [f"{t[(d, l, k)]:+.3f}" if (d, l, k) in t else "" for k in ("0", "2", "4", "10")]; real = f"{f(by[(d, l)]['re']):+.3f}" if (d, l) in by else ""; print(f"| {d:g} | {l} | " + " | ".join(cells) + f" | {real} |")
    for d, l in sorted({(k[0], k[1]) for k in t}):
        if (d, l, "10") in t and (d, l) in by: bad += abs(t[(d, l, "10")] - f(by[(d, l)]["re"])) > 1e-2 and (d, l, "all") in t
    base = {(f(r["D"]), int(r["l"])): f(r["re"]) for r in csv.DictReader(open(os.path.join(OPTS.get("dir", HERE), "ring_waves_rates.csv"))) if r["rank"] == "1" and not r["mutate"]}
    realv = {k: f(v["re"]) for k, v in by.items()}; realv.update(base)
    cons = sorted({(k[0], k[1]) for k in t if k[2] in ("i", "ii")})
    if cons:
        print("\n### Frozen background with a consistent pair: leading Re lambda (i) c = exp(mean ln c), a^2 = mean a^2; (ii) means of a and c, coefficient n + x c_x / c from the derivative of the mean c\n\n| D | l | (i) | (ii) | real | (i) - real | (ii) - real | kmax 0 (inconsistent) |\n|---|---|---|---|---|---|---|---|")
        for d, l in cons:
            vi, vii = t.get((d, l, "i")), t.get((d, l, "ii")); rv = realv.get((d, l)); fm = lambda v: "" if v is None else f"{v:+.3f}"; df = lambda v: "" if v is None or rv is None else f"{v - rv:+.3f}"
            print(f"| {d:g} | {l} | {fm(vi)} | {fm(vii)} | {fm(rv)} | {df(vi)} | {df(vii)} | {fm(t.get((d, l, '0')))} |")
    def cross(vals):
        pts = sorted(vals.items())
        for (d0, v0), (d1, v1) in zip(pts[:-1], pts[1:]):
            if v0 > 0 >= v1: return d0 + v0 * (d1 - d0) / (v0 - v1)
        return None
    print("\n### D where the leading Re lambda crosses 0 (linear between the two D around it; a blank is no crossing in the range)\n\n| l | frozen kmax 0 | frozen kmax 10 | frozen (i) | frozen (ii) | real |\n|---|---|---|---|---|---|")
    for l in sorted({k[1] for k in t}):
        cells = []
        for src in ({d: v for (d, ll, k), v in t.items() if ll == l and k == "0"}, {d: v for (d, ll, k), v in t.items() if ll == l and k == "10"}, {d: v for (d, ll, k), v in t.items() if ll == l and k == "i"}, {d: v for (d, ll, k), v in t.items() if ll == l and k == "ii"}, {d: v for (d, ll), v in realv.items() if ll == l}):
            c = cross(src); cells.append("" if c is None else f"{c:.3f}")
        print(f"| {l} | " + " | ".join(cells) + " |")
    sec = load("second"); print("\n### Second method (monodromy on Chebyshev nodes) against the time-domain solver, l = 2\n\n| D | N | delta | monodromy Re | time-domain Re | distance |\n|---|---|---|---|---|---|")
    for r in sec: bad += f(r["distance"]) > 1e-2; print(f"| {r['D']} | {r['N']} | {r['delta']} | {f(r['re']):+.6f} | {f(r['re_time_domain']):+.6f} | {f(r['distance']):.1e} |")
    V = load("avgV"); print("\n### Extrema in x of V = alpha^2 / x^2 - a^2 for static metrics built from the series by each average (E: stationary points of the averaged ray energy); min x / max x, none = no extremum in 0 < x < 1\n\n| D | " + " | ".join(f"{k}" for k in AVERAGES) + " |\n|---|" + "---|" * len(AVERAGES))
    byD = {}
    for r in V: byD.setdefault((f(r["D"]), r["state"].rsplit("nq", 1)[-1]), {}).setdefault(r["average"], []).append(r)
    for d in sorted({k[0] for k in byD}):
        use = "240" if (d, "240") in byD else "400"; cells = []
        for w in AVERAGES:
            rr = byD[(d, use)][w]; cells.append("none" if rr[0]["kind"] == "none" else " / ".join(f"{f(r['x']):.4f}" for r in sorted(rr, key=lambda r: f(r["x"] or 0))))
            if (d, "240") in byD and (d, "400") in byD:
                o = byD[(d, "400")][w]; bad += (len(o) != len(rr)) or any(abs(f(p["x"]) - f(q["x"])) > 1e-4 for p, q in zip(sorted(rr, key=lambda r: f(r["x"] or 0)), sorted(o, key=lambda r: f(r["x"] or 0))) if p["x"] and q["x"])
        print(f"| {d:g} | " + " | ".join(cells) + " |")
    print("\n" + "; ".join(f"{k} {v}" for k, v in AVERAGES.items()) + ".")
    C = load("consist"); print("\n### Does the series satisfy x c_x = (n - 1) c (a^2 - 1)? Largest residual over 0.05 < x < 0.95 and the largest |x c_x|\n\n| D | real (worst of 6 times) | (i) | (ii) | scale |\n|---|---|---|---|---|")
    for st in sorted({r["state"] for r in C}, key=lambda n: (f([r for r in C if r["state"] == n][0]["D"]), n)):
        rr = {r["background"]: r for r in C if r["state"] == st}
        for k, lim in (("real", 1e-3), ("i", 1e-5)): bad += f(rr[k]["residual"]) >= lim * f(rr[k]["scale"])
        bad += f(rr["ii"]["residual"]) <= 1e-3 * f(rr["ii"]["scale"])
        print(f"| {f(rr['real']['D']):g} ({st.rsplit('nq', 1)[-1]}) | {f(rr['real']['residual']):.1e} | {f(rr['i']['residual']):.1e} | {f(rr['ii']['residual']):.1e} | {f(rr['i']['scale']):.2f} |")
    B = load("birth"); print("\n### Rings of the real background near their end (light_rays.py rings, one half echo)\n\n| D | nq | x stable | x unstable | distance | distance^2 | trace (stable) | slope_miss |\n|---|---|---|---|---|---|---|---|")
    pairs = {}
    for r in B:
        nq = r["state"].rsplit("nq", 1)[-1]; pairs.setdefault((f(r["D"]), nq), []).append(r)
    dist = {}
    for (d, nq), rr in sorted(pairs.items()):
        st = [r for r in rr if r["kind"] == "stable"]; un = [r for r in rr if r["kind"] == "unstable"]
        if st and un:
            xs = f(st[0]["x"]) + (0.01 if mutate == "gap" and nq == "240" else 0.0); dd = f(un[0]["x"]) - xs; dist[(d, nq)] = (dd, xs, f(un[0]["x"]))
            print(f"| {d:g} | {nq} | {xs:.5f} | {f(un[0]['x']):.5f} | {dd:.5f} | {dd * dd:.3e} | {f(st[0]['trace']):+.4f} | {rr[0]['slope_miss']} |")
        else: print(f"| {d:g} | {nq} | none | none | | | | {rr[0]['slope_miss']} |")
    for d in sorted({k[0] for k in dist}):
        if (d, "240") in dist and (d, "400") in dist: bad += abs(dist[(d, "240")][1] - dist[(d, "400")][1]) > 1e-4
    for d in sorted({k[0] for k in pairs}):
        if ((d, "240") in pairs and (d, "400") in pairs): bad += (((d, "240") in dist) != ((d, "400") in dist))
    last = sorted(d for (d, nq) in dist if nq == "400")
    if len(last) >= 3:
        print("\n| fit of distance^2 linear in D through two consecutive D, zero at | D |\n|---|---|")
        for a, b in zip(last[:-1], last[1:]):
            da, db = dist[(a, "400")][0] ** 2, dist[(b, "400")][0] ** 2; print(f"| consecutive D {a:g}, {b:g} | {b - db * (b - a) / (db - da):.4f} |")
    L = load("leak"); print("\n### Rays inside after k half echoes (20000 rays) and the leak rates\n\n| D | after 1 | after 2 | after 3 | after 5 | K_1_2 | K_2_3 | K_3_5 | n/2 - K_2_3/2 |\n|---|---|---|---|---|---|---|---|---|")
    for r in sorted(L, key=lambda r: f(r["D"])): print(f"| {f(r['D']):g} | {r['after_1']} | {r['after_2']} | {r['after_3']} | {r['after_5']} | {f(r['K_1_2']):.4f} | {f(r['K_2_3']):.4f} | {f(r['K_3_5']):.4f}{' (bound)' if r['K_3_5_is_bound'] == '1' else ''} | {f(r['n']) / 2 - f(r['K_2_3']) / 2:+.4f} |")
    kb = {f(r["D"]): f(r["K_2_3"]) for r in L}
    print("\n### Explanation (a): lambda = n / 2 - K_2_3 / 2 against the largest measured Re lambda over the l run\n\n| D | n / 2 - K_2_3 / 2 | largest measured Re lambda | at l | prediction - measured |\n|---|---|---|---|---|")
    for r in sorted(L, key=lambda r: f(r["D"])):
        d = f(r["D"]); ms = [(v, l) for (dd, l), v in realv.items() if dd == d]
        if not ms: continue
        v, l = max(ms); pr = f(r["n"]) / 2 - f(r["K_2_3"]) / 2; print(f"| {d:g} | {pr:+.4f} | {v:+.4f} | {l} | {pr - v:+.4f} |")
    pa = sorted((f(r["D"]), f(r["n"]) / 2 - f(r["K_2_3"]) / 2) for r in L); print(f"\nThe prediction crosses 0 at D {cross(dict(pa)):.3f}.")
    print("\n### The window: the flux through x = 1 against the leak of light, l = 4, energy x^0 (the choice of K_2_3 was made after seeing the table)\n\n| D | 2 Re lambda | feed | -flux | K_2_3 | -flux / K_2_3 |\n|---|---|---|---|---|---|")
    for r in E:
        if int(r["p"]) != 0 or int(r["l"]) != 4: continue
        d = f(r["D"]); feed = f(r["vol"]) + f(r["dc_t"]) + f(r["dc_x"]) + f(r["da_t"]) + f(r["da_x"]); fl = -f(r["flux"]) * (-1 if mutate == "signflux" else 1); print(f"| {d:g} | {f(r['two_re']):+.4f} | {feed:+.4f} | {fl:.4f} | {kb[d]:.4f} | {fl / kb[d]:.3f} |" if d in kb else f"| {d:g} | {f(r['two_re']):+.4f} | {feed:+.4f} | {fl:.4f} | | |")
    rw.say("tables: PASS" if not bad else f"tables: {bad} file bars failed"); return int(bad > 0)


RING_HEAD = ["state", "D", "half_echoes", "x", "y", "turns", "trace", "det", "kind", "slope_miss"]


def merge_rings(out, ins):
    rows = []
    for p in ins: rows += [[r[h] for h in RING_HEAD] for r in csv.DictReader(open(p)) if r["state"].split("_D")[0] in ("lowDmac15", "lift1231") and float(r["D"]) < 3.5]
    rows.sort(key=lambda r: (float(r[1]), r[0].rsplit("nq", 1)[-1], r[8]))
    with open(out, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(RING_HEAD); w.writerows(rows)


def merge(out, ins):
    seen = {}
    for p in ins:
        for r in csv.DictReader(open(p)): seen[(float(r["D"]), int(r["l"]), int(r["rank"]))] = [r[h] for h in RATES_HEAD]
    with open(out, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(RATES_HEAD); w.writerows(seen[k] for k in sorted(seen))


if __name__ == "__main__":
    if not ARGS: sys.exit(__doc__)
    cmd, a = ARGS[0], ARGS[1:]
    if cmd == "flat": sys.exit(flat())
    if cmd == "identity": sys.exit(identity())
    if cmd == "merge": merge(a[0], a[1:]); sys.exit(0)
    if cmd == "merge_rings": merge_rings(a[0], a[1:]); sys.exit(0)
    if cmd == "avgV": sys.exit(avgV(a))
    if cmd == "consist":
        rows = [r for p in a for r in consist_rows(p)]; bad = 0; bars = {"real": 1e-3, "i": 1e-5, "ii": 1e-3}
        for r in rows:
            ok = float(r[3]) > bars["ii"] * float(r[4]) if r[2] == "ii" else float(r[3]) < bars[r[2]] * float(r[4]); bad += not ok
            rw.say(f"  [{'ok' if ok else 'FAIL'}] {r[0]} {r[2]}: residual {r[3]}, scale {r[4]} (bar {'above' if r[2] == 'ii' else 'below'} {bars[r[2]]:g} of the scale)")
        if "csv" in OPTS: write(rows, OPTS["csv"], CONS_HEAD)
        sys.exit(int(bad > 0))
    if cmd == "tables": sys.exit(tables())
    if cmd == "leak":
        bad = leak_planted()
        if bad: sys.exit(1)
        rows = [leak(p) for p in a]
        if "csv" in OPTS: write(rows, OPTS["csv"], LEAK_HEAD)
        for r in rows: rw.say("  " + ", ".join(f"{h} {v}" for h, v in zip(LEAK_HEAD, r)))
        sys.exit(0)
    path = a[0]; bad = 0
    if cmd == "energy":
        for l in [int(v) for v in a[1:]]:
            rows, prows, gaps = energy(path, l); bad += sum(abs(gp) > float(OPTS.get("bar", 1e-3)) for gp in gaps)
            if "csv" in OPTS: write(rows, OPTS["csv"], ENERGY_HEAD)
            if "prof" in OPTS: write(prows, OPTS["prof"], PROF_HEAD)
            if "series" in OPTS: write(series_rows(), OPTS["series"], SERIES_HEAD)
        rw.say("PASS" if not bad else f"{bad} FAILED (the terms miss 2 Re lambda by more than the bar)"); sys.exit(int(bad > 0))
    if cmd == "frozen":
        bad = coeff_check(path) if set(OPTS.get("kmax", "").split(",")) & {"i", "ii"} else 0
        if bad: rw.say("coefficient check FAILED"); sys.exit(1)
        for l in [int(v) for v in a[1:]]:
            rows = frozen(path, l); bad += sum(r[2] != "all" and int(r[3]) > 2 * (int(r[2]) if r[2].isdigit() else 0) + 1 for r in rows)
            if "csv" in OPTS: write(rows, OPTS["csv"], FROZEN_HEAD)
        rw.say("PASS" if not bad else f"{bad} rows kept more harmonics than --kmax"); sys.exit(int(bad > 0))
    sys.exit(__doc__)
