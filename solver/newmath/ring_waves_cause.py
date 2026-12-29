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
  avgring  the rings of the echo average: the points (x, y = x pi) where the ray flow of light_rays.py is at rest in the background with c and a replaced by their echo mean
           (x' = y' = 0, a ring of every period), by Newton from a grid of starts, with the eigenvalues of the flow's Jacobian there (a stable ring: purely imaginary)
  identity the energy identity on an exact, time-dependent test background with fields that do not solve the equations (the equations' residual enters as a term)
Controls (each must exit 1): --mutate=novol|nodc|noda|noflux|signflux|notrans on `identity` and `energy` (and the first four on `flat`); --mutate=sh0 on `avgring`; --mutate=noharm on `frozen` (ignores --kmax; exit 1 when a row keeps more than 2 kmax + 1 harmonics); --mutate=nonorm on `leak`.

    ring_waves_cause.py flat [--mutate=...]
    ring_waves_cause.py identity [--mutate=...]
    ring_waves_cause.py energy BG.npz L ... [--csv=ring_waves_cause_energy.csv --prof=ring_waves_cause_profile.csv --S=48]
    ring_waves_cause.py frozen BG.npz L --kmax=0,2,4,10,all [--nochecks] [--csv=ring_waves_cause_frozen.csv]
    ring_waves_cause.py avgring STATE.npz ... [--csv=ring_waves_cause_avgring.csv]
    ring_waves_cause.py leak STATE.npz ... [--rays=20000] [--csv=ring_waves_cause_leak.csv]
    ring_waves_cause.py merge ring_waves_cause_rates.csv scan_*.csv
    ring_waves_cause.py merge_rings ring_waves_cause_birth.csv light_rays_rings.csv rings_*.csv     the rows of `light_rays.py rings` below D 3.5
    ring_waves_cause.py tables [--dir=.]          the markdown tables of notes/RING_WAVES_CAUSE.md from the csv files; exit 1 if a file's own bar fails (sum rule 1e-3, second method 1e-2,
                                                  harmonic counts 1e-2, half-echo trace of the rings 1e-5); --mutate=gap adds 0.01 to 2 Re lambda and to the stable ring at nq 240, and must exit 1

Files in this folder: ring_waves_cause_rates.csv (merge), ring_waves_cause_energy.csv, ring_waves_cause_profile.csv (energy), ring_waves_cause_frozen.csv (frozen),
ring_waves_cause_leak.csv (leak), ring_waves_cause_avgring.csv (avgring), ring_waves_cause_birth.csv (merge_rings), ring_waves_cause_second.csv (the rows of `ring_waves.py second` for D 3.55 and 3.7, l = 2).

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
assert mutate in (None, "novol", "nodc", "noda", "noflux", "signflux", "noharm", "nonorm", "notrans", "sh0", "gap"), mutate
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
    the terms of the identity carry the weight, the transport term -p x^(p-1) F(x) is added (F = -x e + c^2 x^n Pi W_x is the flux density), the flux through x = 1 is F(1)"""
    x, n = g.x, g.n; c, dct, dcx, a2, dat, dax = bg.fields(Hs, tau); Wx = (g.D1 @ W) / x[:, None]; q = (a2 * g.Lam / x ** 2)[:, None]
    G = 0.5 * (P ** 2 + Wx ** 2 + q * W ** 2).sum(1); xn = x ** n
    w2 = 0.5 * xn / x ** 2 * c * g.Lam * (W ** 2).sum(1)
    dens = dict(energy=xn * c * G, vol=xn * (n - 1) * c * G, dc_t=xn * dct * G, dc_x=xn * dcx * G, da_t=w2 * dat, da_x=w2 * dax)
    if mutate == "novol": dens["vol"] = 0 * dens["vol"]
    if mutate == "nodc": dens["dc_t"], dens["dc_x"] = 0 * dens["dc_t"], 0 * dens["dc_x"]
    if mutate == "noda": dens["da_t"], dens["da_x"] = 0 * dens["da_t"], 0 * dens["da_x"]
    Fd = -x * dens["energy"] + c ** 2 * xn * (P * Wx).sum(1); dens["transport"] = -p * Fd / x if p else 0 * Fd
    if mutate == "notrans": dens["transport"] = 0 * dens["transport"]
    I = {k: float(simpson(v * x ** (p + 1), x=g.xi)) for k, v in dens.items()}
    flux = float(Fd[-1])
    if mutate == "noflux": flux = 0.0
    if mutate == "signflux": flux = -flux
    return I, flux, dens, c[-1]


def tsum(I): return I["vol"] + I["dc_t"] + I["dc_x"] + I["da_t"] + I["da_x"] + I["transport"]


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
    pieces = dict(de=sp.diff(e, t), vol=x ** n * (n - 1) * c * G, dc=x ** n * Dr(c) * G, da=sp.Rational(1, 2) * x ** (n - 2) * c * Lam * Dr(a2) * W ** 2, extra=x ** n * c * P * S, F=Fd)
    u, wt = np.polynomial.legendre.leggauss(80); xq = 0.5 * (u + 1); wq = 0.5 * wt; bad = 0; fn = {k: sp.lambdify((t, x), v, "numpy") for k, v in pieces.items()}
    for tv in (0.3, 1.1):
        for p in (0, 1, 2):
            wx = xq ** p; I = {k: float((f(tv, xq) * wx * wq).sum()) for k, f in fn.items() if k != "F"}; flux = float(fn["F"](tv, 1.0)); tr = float((-p * xq ** (p - 1.0) * fn["F"](tv, xq) * wq).sum()) if p else 0.0
            if mutate == "novol": I["vol"] = 0.0
            if mutate == "nodc": I["dc"] = 0.0
            if mutate == "noda": I["da"] = 0.0
            if mutate == "noflux": flux = 0.0
            if mutate == "signflux": flux = -flux
            if mutate == "notrans": tr = 0.0
            miss = abs(I["de"] - (I["vol"] + I["dc"] + I["da"] + tr + flux + I["extra"])) / abs(I["de"]); ok = miss <= 1e-9; bad += not ok
            rw.say(f"  [{'ok' if ok else 'FAIL'}] tau {tv} p {p}: dE/dtau {I['de']:+.8e}, terms {I['vol']:+.4e} {I['dc']:+.4e} {I['da']:+.4e} transport {tr:+.4e} flux {flux:+.4e} residual {I['extra']:+.4e}; relative miss {miss:.1e} (bar 1e-9)")
    rw.say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


def run_opts(l, D):
    xmin = float(OPTS["xmin"]) if "xmin" in OPTS else rw.default_xmin(D, l); dxi = float(OPTS["dxi"]) if "dxi" in OPTS else min(0.02, 0.38 / l)
    return xmin, dxi, dict(order=6, B=int(OPTS.get("B", 16)), iters=60, tol=1e-5, seed=1, nkeep=4, diss=5.0, xs=None, sig0=50.0)


def energy(path, l):
    """the terms of the identity for the leading mode at (path, l), averaged over a half echo, for the weights x^p of --ps=0,1,2; rows for the energy file (one per p) and, for p = 0, the profile file"""
    bg = VBg(path); xmin, dxi, opt = run_opts(l, bg.D); out, g, _ = rw.rates(bg, l, xmin, dxi, cfl=0.8, verbose=False, **opt); r = out[0]; lam = complex(r["re"], r["im"]); N = g.N
    v = r["vec"]; W = np.stack([v[:N].real, v[:N].imag], 1); P = np.stack([v[N:].real, v[N:].imag], 1); Hs = hs_of(bg, g.x); S = int(OPTS.get("S", 48)); marks = np.round(np.arange(S + 1) * g.nsteps / S).astype(int)
    PS = [int(v) for v in str(OPTS.get("ps", "0")).split(",")]; KEYS = ("vol", "dc_t", "dc_x", "da_t", "da_x", "transport")
    tot = {p: dict.fromkeys(KEYS + ("flux",), 0.0) for p in PS}; prof = {k: np.zeros(N) for k in KEYS[:-1] + ("energy",)}; E0 = None; c1 = 0.0; keep = g.nsteps; E_end = None
    for j in range(S + 1):
        tau = marks[j] * g.dt; res = {p: terms(g, bg, Hs, W, P, tau, p) for p in PS}
        if j == S: E_end = res[PS[0]][0]["energy"]; break
        for p in PS:
            I, fl, dens, cc = res[p]; E = I["energy"]
            for k in KEYS: tot[p][k] += I[k] / E / S
            tot[p]["flux"] += fl / E / S
            if p == 0:
                for k in prof: prof[k] += dens[k] / E / S
                c1 = cc
        if E0 is None: E0 = res[PS[0]][0]["energy"]
        g.nsteps = marks[j + 1] - marks[j]; W, P = g.evolve(W, P, tau0=tau); g.nsteps = keep
    two = 2 * lam.real; rows = []; prows = []; gaps = []
    for p in PS:
        t = tot[p]; s = sum(t.values()); gap = two - s; gaps.append(gap)
        if p == 0:
            xa = g.x > 0.7; w = g.x; sh = lambda a: float(simpson((a * w)[xa], x=g.xi[xa]) / simpson(a * w, x=g.xi)); grow = np.log(E_end / E0) / g.T; shv, shc = sh(prof["vol"]), sh(prof["dc_x"])
        else: shv = shc = float("nan")
        rw.say(f"  D {bg.D:.3f} l {l} p {p}: 2 Re lambda {two:+.5f}, terms vol {t['vol']:+.4f} dc_t {t['dc_t']:+.4f} dc_x {t['dc_x']:+.4f} da_t {t['da_t']:+.4f} da_x {t['da_x']:+.4f} transport {t['transport']:+.4f} flux {t['flux']:+.4f}, sum {s:+.5f}, gap {gap:+.1e}")
        rows.append([f"{bg.D:.4g}", l, p, f"{lam.real:.6f}", f"{lam.imag:.6f}", f"{r['res']:.1e}", f"{g.x[0]:.4f}", f"{g.h:.5f}", S, *(f"{t[k]:.6f}" for k in KEYS + ("flux",)), f"{s:.6f}", f"{two:.6f}", f"{gap:.2e}",
                     "" if p else f"{shv:.4f}", "" if p else f"{shc:.4f}", f"{c1:.6f}", f"{abs(c1 - 1):.1e}", mutate or ""])
    xs = np.unique(np.round(np.geomspace(0.02, 1.0, 60), 4))
    if 0 in PS:
        for xv in xs: i = int(np.argmin(np.abs(g.x - xv))); prows.append([f"{bg.D:.4g}", l, f"{g.x[i]:.4f}", *(f"{prof[k][i] * g.x[i]:.5e}" for k in KEYS[:-1] + ("energy",))])
    return rows, prows, gaps


def frozen(path, l):
    """rates on the background cut to the harmonics --kmax (a list, `all` = no cut): rank 1 and 2 rows, with the convergence checks of ring_waves.py unless --nochecks"""
    rows = []; D = VBg(path).D
    for kv in OPTS.get("kmax", "all").split(","):
        km = None if kv == "all" or mutate == "noharm" else int(kv)
        rw.Bg = lambda p, km=km: VBg(p, kmax=km); rw.kw.clear(); rw.kw.update({k: v for k, v in OPTS.items() if k in ("xmin", "dxi", "nochecks", "B", "iters", "tol", "seed", "nkeep", "cfl", "order", "diss", "sig0", "xs")})
        for r in rw.run_rates(path, l)[:2]:
            rows.append([r[0], l, kv, len(VBg(path, kmax=km).kk), r[2], r[3], r[4], r[5], r[6], r[7], r[8], r[9], r[13], r[14], r[15], mutate or ""])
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


AVG_HEAD = ["state", "D", "x", "y", "re", "im", "det", "trace_half", "trace_half_integrated", "kind", "mutate"]


def equilibria(bg, xs, ss, tol=1e-12, iters=80):
    """the points (x, y) where the ray flow of the background bg is at rest, by damped Newton from the grid xs x ss (ss: s = direction cosine), with the Jacobian of the flow there"""
    X, Sg = np.meshgrid(xs, ss); x, sg = X.ravel(), Sg.ravel(); a0 = bg.eval(0.0, x)[0]; z = np.stack([x, a0 * sg / np.sqrt(1 - sg ** 2)])
    def F(z): Xd, Yd, _, J = lr.field_y(bg, 0.0, z[0], z[1]); return np.stack([Xd, Yd]), J
    f, J = F(z); nr = np.abs(f).max(0)
    for _ in range(iters):
        det = J[0, 0] * J[1, 1] - J[0, 1] * J[1, 0]; det = np.where(np.abs(det) < 1e-14, 1e-14, det)
        dz = -np.stack([(J[1, 1] * f[0] - J[0, 1] * f[1]) / det, (-J[1, 0] * f[0] + J[0, 0] * f[1]) / det])
        lim = np.minimum(1.0, 0.25 * (0.2 + np.abs(z)) / np.maximum(np.abs(dz), 1e-300)); zn = z + lim * dz; zn[0] = np.clip(zn[0], 1e-3, 1.0)
        fn, Jn = F(zn); nn = np.abs(fn).max(0); ok = np.isfinite(nn) & (nn < nr)
        z = np.where(ok, zn, z); f = np.where(ok, fn, f); J = np.where(ok, Jn, J); nr = np.where(ok, nn, nr)
        if (nr < tol).all(): break
    found = []
    for j in np.flatnonzero((nr < tol) & (z[0] >= lr.State.XLO) & (z[0] <= 1.0)):
        if all(abs(z[0, j] - o[0]) > 1e-6 or abs(z[1, j] - o[1]) > 1e-5 for o in found): found.append((z[0, j], z[1, j], J[:, :, j]))
    found.sort(key=lambda o: o[0]); return found, float(nr[nr >= tol].min()) if (nr >= tol).any() else float("nan")


def ring_row(bg, name, D, o, T):
    """one equilibrium: eigenvalues of the Jacobian, det, the trace of the half-echo map from the matrix exponential and from the integrated variational equation"""
    from scipy.linalg import expm
    x, y, J = o; ev = np.linalg.eigvals(J); i = int(np.argmax(ev.imag)); stable = abs(ev.real).max() < 1e-7 and abs(ev.imag).max() > 0
    _, Phi, _ = lr.flow_ivp(bg, 0.0, T, np.array([x, y])); tr = float(np.trace(expm(J * T))); tri = float(Phi[0, 0] + Phi[1, 1])
    return [name, f"{D:.6g}", f"{x:.9f}", f"{y:.9f}", f"{ev[i].real:.6e}", f"{ev[i].imag:.9f}", f"{np.linalg.det(J):.9e}", f"{tr:.9f}", f"{tri:.9f}", "stable" if stable else "unstable", mutate or ""]


def avgring_planted():
    """planted truth: light_rays.py's Planted background has a ray at rest at x0 = 0.6, built by hand; flat space has none.  The finder must return x0 to 1e-9 and nothing on flat space"""
    bg = lr.Planted(); bg.sh = 0 if mutate == "sh0" else 1; xs = np.linspace(0.1, 0.95, 18); ss = np.linspace(-0.95, 0.95, 15); fo, _ = equilibria(bg, xs, ss); fl = lr.Flat(); fl.n = 0.0; fl.sh = 1
    ff, _ = equilibria(fl, xs, ss); ok = any(abs(o[0] - bg.x0) < 1e-9 and abs(o[1] - bg.pi0 * bg.x0) < 1e-9 for o in fo) and len(ff) == 0
    rw.say(f"  [{'ok' if ok else 'FAIL'}] planted ring at x0 {bg.x0}: found {[(round(float(o[0]), 9), round(float(o[1]), 9)) for o in fo]}, planted ({bg.x0}, {bg.pi0 * bg.x0:.9f}); flat space: {len(ff)} rings (must be 0)"); return int(not ok)


def avgring(paths):
    """the rings of the echo average of each state (c and a replaced by their mean over tau), and the rings of the full echo when --full=1 is not used.  Rows for the avgring file"""
    bad = avgring_planted(); rows = []
    if bad: rw.say("planted check FAILED"); return 1
    for path in paths:
        b = lr.State(path); name = os.path.basename(path)[:-4]; D = b.n + 2; T = b.Delta / 2; m = b.kk == 0; b.Ck = b.Ck[:, :, m]; b.kk = b.kk[m]; b.ww = b.ww[m]
        if mutate == "sh0": b.sh = 0
        found, best = equilibria(b, np.geomspace(0.012, 0.99, 60), np.linspace(-0.97, 0.97, 41))
        for o in found: rows.append(ring_row(b, name, D, o, T))
        if not found: rows.append([name, f"{D:.6g}", "", "", "", "", "", "", "", "none", mutate or ""])
        rw.say(f"  D {D:.4f}: {len(found)} rings at rest" + "".join(f"; x {o[0]:.6f} y {o[1]:+.5f} " + rows[len(rows) - len(found) + k][9] for k, o in enumerate(found)) + (f"; best residual of the other starts {best:.1e}" if not found else ""))
        bad += any(abs(float(r[7]) - float(r[8])) > 1e-5 * max(1, abs(float(r[7]))) for r in rows if r[0] == name and r[2])
    if "csv" in OPTS: write(rows, OPTS["csv"], AVG_HEAD)
    return int(bad > 0)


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
    print("\n### Frozen background: leading Re lambda by the harmonics kept (0 = echo average, real = ring_waves_cause_rates.csv)\n\n| D | l | kmax 0 | kmax 2 | kmax 4 | kmax 10 | all (real) |\n|---|---|---|---|---|---|---|")
    for d, l in sorted({(k[0], k[1]) for k in t}):
        cells = [f"{t[(d, l, k)]:+.3f}" if (d, l, k) in t else "" for k in ("0", "2", "4", "10")]; real = f"{f(by[(d, l)]['re']):+.3f}" if (d, l) in by else ""; print(f"| {d:g} | {l} | " + " | ".join(cells) + f" | {real} |")
    for d, l in sorted({(k[0], k[1]) for k in t}):
        if (d, l, "10") in t and (d, l) in by: bad += abs(t[(d, l, "10")] - f(by[(d, l)]["re"])) > 1e-2 and (d, l, "all") in t
    base = {(f(r["D"]), int(r["l"])): f(r["re"]) for r in csv.DictReader(open(os.path.join(OPTS.get("dir", HERE), "ring_waves_rates.csv"))) if r["rank"] == "1" and not r["mutate"]}
    realv = {k: f(v["re"]) for k, v in by.items()}; realv.update(base)
    def cross(vals):
        pts = sorted(vals.items())
        for (d0, v0), (d1, v1) in zip(pts[:-1], pts[1:]):
            if v0 > 0 >= v1: return d0 + v0 * (d1 - d0) / (v0 - v1)
        return None
    print("\n### D where the leading Re lambda crosses 0 (linear between the two D around it; a blank is no crossing in the range)\n\n| l | frozen kmax 0 | frozen kmax 10 | real |\n|---|---|---|---|")
    for l in sorted({k[1] for k in t}):
        cells = []
        for src in ({d: v for (d, ll, k), v in t.items() if ll == l and k == "0"}, {d: v for (d, ll, k), v in t.items() if ll == l and k == "10"}, {d: v for (d, ll), v in realv.items() if ll == l}):
            c = cross(src); cells.append("" if c is None else f"{c:.3f}")
        print(f"| {l} | " + " | ".join(cells) + " |")
    sec = load("second"); print("\n### Second method (monodromy on Chebyshev nodes) against the time-domain solver, l = 2\n\n| D | N | delta | monodromy Re | time-domain Re | distance |\n|---|---|---|---|---|---|")
    for r in sec: bad += f(r["distance"]) > 1e-2; print(f"| {r['D']} | {r['N']} | {r['delta']} | {f(r['re']):+.6f} | {f(r['re_time_domain']):+.6f} | {f(r['distance']):.1e} |")
    print("\n### Rings of the echo average (c, a replaced by their mean over tau)\n\n| D | x stable | x unstable | distance | trace of the half echo (stable) |\n|---|---|---|---|---|")
    A = load("avgring"); ds = sorted({f(r["D"]) for r in A})
    for d in ds:
        rr = [r for r in A if f(r["D"]) == d and r["x"]]; st = [r for r in rr if r["kind"] == "stable"]; un = [r for r in rr if r["kind"] == "unstable"]
        bad += any(abs(f(r["trace_half"]) - f(r["trace_half_integrated"])) > 1e-5 * max(1, abs(f(r["trace_half"]))) for r in rr)
        print(f"| {d:g} | " + (f"{f(st[0]['x']):.5f} | {f(un[0]['x']):.5f} | {f(un[0]['x']) - f(st[0]['x']):.5f} | {f(st[0]['trace_half']):+.4f} |" if st and un else "none | none | | |"))
    dd = [(d, f([r for r in A if f(r["D"]) == d and r["kind"] == "unstable"][0]["x"]) - f([r for r in A if f(r["D"]) == d and r["kind"] == "stable"][0]["x"])) for d in ds if any(f(r["D"]) == d and r["kind"] == "stable" for r in A)]
    if len(dd) >= 2:
        (da, xa), (db, xb) = dd[-2:]; print(f"\nDistance^2 linear in D through the last two D with a ring ({da:g}, {db:g}) reaches 0 at D {db - xb * xb * (db - da) / (xb * xb - xa * xa):.4f}.")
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
    if cmd == "avgring": sys.exit(avgring(a))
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
        rw.say("PASS" if not bad else f"{bad} FAILED (the terms miss 2 Re lambda by more than the bar)"); sys.exit(int(bad > 0))
    if cmd == "frozen":
        bad = 0
        for l in [int(v) for v in a[1:]]:
            rows = frozen(path, l); bad += sum(r[2] != "all" and int(r[3]) > 2 * int(r[2]) + 1 for r in rows)
            if "csv" in OPTS: write(rows, OPTS["csv"], FROZEN_HEAD)
        rw.say("PASS" if not bad else f"{bad} rows kept more harmonics than --kmax"); sys.exit(int(bad > 0))
    sys.exit(__doc__)
