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
  identity the energy identity on an exact, time-dependent test background with fields that do not solve the equations (the equations' residual enters as a term)
Controls (each must exit 1): --mutate=novol|nodc|noda|noflux|signflux on `flat`, `identity` and `energy`; --mutate=noharm on `frozen` (ignores --kmax); --mutate=nonorm on `leak`.

    ring_waves_cause.py flat [--mutate=...]
    ring_waves_cause.py identity [--mutate=...]
    ring_waves_cause.py energy BG.npz L ... [--csv=ring_waves_cause_energy.csv --prof=ring_waves_cause_profile.csv --S=48]
    ring_waves_cause.py frozen BG.npz L --kmax=0,2,4,10,all [--nochecks] [--csv=ring_waves_cause_frozen.csv]
    ring_waves_cause.py leak STATE.npz ... [--rays=20000] [--csv=ring_waves_cause_leak.csv]
    ring_waves_cause.py merge ring_waves_cause_rates.csv scan_*.csv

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
assert mutate in (None, "novol", "nodc", "noda", "noflux", "signflux", "noharm", "nonorm"), mutate
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]
import ring_waves as rw
import light_rays_check as lrc
sys.argv = _argv

ENERGY_HEAD = ["D", "l", "re", "im", "res", "xmin", "dxi", "S", "vol", "dc_t", "dc_x", "da_t", "da_x", "flux", "sum", "two_re", "gap", "vol_x_above_0.7", "dc_x_above_0.7", "c_at_1", "c1_miss", "mutate"]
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


def terms(g, bg, Hs, W, P, tau):
    """the integrands and the flux of the energy identity for the (complex, as columns re, im) fields W, P (N, B) of the grid g at tau:
    returns the integrals of the terms (vol, dc_t, dc_x, da_t, da_x, and the energy E), the flux, the densities over x and c(1)"""
    x, n = g.x, g.n; c, dct, dcx, a2, dat, dax = bg.fields(Hs, tau); Wx = (g.D1 @ W) / x[:, None]; q = (a2 * g.Lam / x ** 2)[:, None]
    G = 0.5 * (P ** 2 + Wx ** 2 + q * W ** 2).sum(1); xn = x ** n
    w2 = 0.5 * xn / x ** 2 * c * g.Lam * (W ** 2).sum(1)
    dens = dict(energy=xn * c * G, vol=xn * (n - 1) * c * G, dc_t=xn * dct * G, dc_x=xn * dcx * G, da_t=w2 * dat, da_x=w2 * dax)
    if mutate == "novol": dens["vol"] = 0 * dens["vol"]
    if mutate == "nodc": dens["dc_t"], dens["dc_x"] = 0 * dens["dc_t"], 0 * dens["dc_x"]
    if mutate == "noda": dens["da_t"], dens["da_x"] = 0 * dens["da_t"], 0 * dens["da_x"]
    I = {k: float(simpson(v * x, x=g.xi)) for k, v in dens.items()}
    flux = -c[-1] * G[-1] + c[-1] ** 2 * float((P[-1] * Wx[-1]).sum())
    if mutate == "noflux": flux = 0.0
    if mutate == "signflux": flux = -flux
    return I, flux, dens, c[-1]


def tsum(I): return I["vol"] + I["dc_t"] + I["dc_x"] + I["da_t"] + I["da_x"]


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
    """the identity on a time-dependent test background (a^2 = 1 + s(tau) x^2, c = exp((n - 1) s (x^2 - 1) / 2), c(1) = 1) and fields that are not solutions: dE/dtau against the four terms plus
    int x^n c Pi S dx, S the residual of the Pi equation, at two times, to 1e-9 relative, by Gauss-Legendre in x and a symbolic derivative"""
    import sympy as sp
    t, x = sp.symbols("tau x", positive=True); n = sp.Rational(3, 2); Lam = 7; s = 1 + sp.Rational(1, 3) * sp.sin(2 * t)
    a2 = 1 + x ** 2 * s; c = sp.exp((n - 1) * s * (x ** 2 - 1) / 2)
    W = x ** 2 * (1 + x * sp.cos(t) + x ** 2 * sp.sin(2 * t)); P = (sp.diff(W, t) + x * sp.diff(W, x)) / c
    L = sp.diff(W, x, 2) + (1 + (n - 1) * a2) * sp.diff(W, x) / x - a2 * Lam * W / x ** 2; S = sp.diff(P, t) - (-x * sp.diff(P, x) - P + c * L)
    G = (P ** 2 + sp.diff(W, x) ** 2 + a2 * Lam / x ** 2 * W ** 2) / 2; e = x ** n * c * G; Dr = lambda f: sp.diff(f, t) + x * sp.diff(f, x)
    pieces = dict(de=sp.diff(e, t), vol=x ** n * (n - 1) * c * G, dc=x ** n * Dr(c) * G, da=sp.Rational(1, 2) * x ** (n - 2) * c * Lam * Dr(a2) * W ** 2, extra=x ** n * c * P * S)
    fl = -e + c ** 2 * P * sp.diff(W, x); u, wt = np.polynomial.legendre.leggauss(80); xq = 0.5 * (u + 1); wq = 0.5 * wt; bad = 0; fn = {k: sp.lambdify((t, x), v, "numpy") for k, v in pieces.items()}
    ff = sp.lambdify((t, x), fl, "numpy")
    for tv in (0.3, 1.1):
        I = {k: float((f(tv, xq) * wq).sum()) for k, f in fn.items()}; flux = float(ff(tv, 1.0))
        if mutate == "novol": I["vol"] = 0.0
        if mutate == "nodc": I["dc"] = 0.0
        if mutate == "noda": I["da"] = 0.0
        if mutate == "noflux": flux = 0.0
        if mutate == "signflux": flux = -flux
        miss = abs(I["de"] - (tsum(I) + flux + I["extra"])) / abs(I["de"]); ok = miss <= 1e-9; bad += not ok
        rw.say(f"  [{'ok' if ok else 'FAIL'}] tau {tv}: dE/dtau {I['de']:+.8e}, terms {I['vol']:+.4e} {I['dc']:+.4e} {I['da']:+.4e} flux {flux:+.4e} residual {I['extra']:+.4e}; relative miss {miss:.1e} (bar 1e-9)")
    rw.say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


def run_opts(l, D):
    xmin = float(OPTS["xmin"]) if "xmin" in OPTS else rw.default_xmin(D, l); dxi = float(OPTS["dxi"]) if "dxi" in OPTS else min(0.02, 0.38 / l)
    return xmin, dxi, dict(order=6, B=int(OPTS.get("B", 16)), iters=60, tol=1e-5, seed=1, nkeep=4, diss=5.0, xs=None, sig0=50.0)


def energy(path, l):
    """the terms of the identity for the leading mode at (path, l), averaged over a half echo; rows for the energy and profile files"""
    bg = VBg(path); xmin, dxi, opt = run_opts(l, bg.D); out, g, _ = rw.rates(bg, l, xmin, dxi, cfl=0.8, verbose=False, **opt); r = out[0]; lam = complex(r["re"], r["im"]); N = g.N
    v = r["vec"]; W = np.stack([v[:N].real, v[:N].imag], 1); P = np.stack([v[N:].real, v[N:].imag], 1); Hs = hs_of(bg, g.x); S = int(OPTS.get("S", 48)); marks = np.round(np.arange(S + 1) * g.nsteps / S).astype(int)
    KEYS = ("vol", "dc_t", "dc_x", "da_t", "da_x"); tot = dict.fromkeys(KEYS + ("flux",), 0.0); prof = {k: np.zeros(N) for k in KEYS + ("energy",)}; E0 = None; c1 = 0.0; keep = g.nsteps; E_end = None
    for j in range(S + 1):
        tau = marks[j] * g.dt; I, fl, dens, cc = terms(g, bg, Hs, W, P, tau); E = I["energy"]; E0 = E if E0 is None else E0
        if j == S: E_end = E; break
        for k in KEYS: tot[k] += I[k] / E / S
        tot["flux"] += fl / E / S; c1 = cc
        for k in prof: prof[k] += dens[k] / E / S
        g.nsteps = marks[j + 1] - marks[j]; W, P = g.evolve(W, P, tau0=tau); g.nsteps = keep
    s = sum(tot.values()); two = 2 * lam.real; xa = g.x > 0.7; w = g.x
    sh = lambda a: float(simpson((a * w)[xa], x=g.xi[xa]) / simpson(a * w, x=g.xi))
    gap = two - s; grow = np.log(E_end / E0) / g.T
    rw.say(f"  D {bg.D:.3f} l {l}: 2 Re lambda {two:+.5f} (log E over the half echo {grow:+.5f}), terms vol {tot['vol']:+.4f} dc_t {tot['dc_t']:+.4f} dc_x {tot['dc_x']:+.4f} da_t {tot['da_t']:+.4f} da_x {tot['da_x']:+.4f} flux {tot['flux']:+.4f}, sum {s:+.5f}, gap {gap:+.1e}")
    row = [f"{bg.D:.4g}", l, f"{lam.real:.6f}", f"{lam.imag:.6f}", f"{r['res']:.1e}", f"{g.x[0]:.4f}", f"{g.h:.5f}", S, *(f"{tot[k]:.6f}" for k in KEYS + ("flux",)), f"{s:.6f}", f"{two:.6f}", f"{gap:.2e}",
           f"{sh(prof['vol']):.4f}", f"{sh(prof['dc_x']):.4f}", f"{c1:.6f}", f"{abs(c1 - 1):.1e}", mutate or ""]
    xs = np.unique(np.round(np.geomspace(0.02, 1.0, 60), 4)); prows = []
    for xv in xs: i = int(np.argmin(np.abs(g.x - xv))); prows.append([f"{bg.D:.4g}", l, f"{g.x[i]:.4f}", *(f"{prof[k][i] * g.x[i]:.5e}" for k in KEYS + ("energy",))])
    return row, prows, gap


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
            row, prows, gap = energy(path, l); bad += abs(gap) > float(OPTS.get("bar", 1e-3))
            if "csv" in OPTS: write([row], OPTS["csv"], ENERGY_HEAD)
            if "prof" in OPTS: write(prows, OPTS["prof"], PROF_HEAD)
        rw.say("PASS" if not bad else f"{bad} FAILED (the terms miss 2 Re lambda by more than the bar)"); sys.exit(int(bad > 0))
    if cmd == "frozen":
        for l in [int(v) for v in a[1:]]:
            rows = frozen(path, l)
            if "csv" in OPTS: write(rows, OPTS["csv"], FROZEN_HEAD)
        sys.exit(0)
    sys.exit(__doc__)
