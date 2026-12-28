#!/usr/bin/env python3
"""drift_core.py: the plateau of an echoing solution at one D, solution against solution, and against a drifting self-similar core (#1326, notes/STEP_FIXED_D.md)

    python3 solver/cauchy/drift_core.py orbit STATE_DIR [--level=0.2] [--cache=DIR] [--out=FILE]   step 2: the solutions of one D on a common clock (the zero of m on the
                                    cone, forward for the start of the plateau and backward for its end; also with the clock at the plateau's edge): the largest
                                    difference of m(t) and of Y(0, t) between solution k and k + 1 on each side (data/drift_core_orbit.csv)
    python3 solver/cauchy/drift_core.py measure STATE_DIR [--out=FILE]   step 3: kappa_c = |Y(0)|/(2 sqrt n), kappa(x) = (c Y - u Z)/(2 sqrt n) across the core, the drift of
                                    kappa_c, and the shape errors of three candidates (a) static ball, (b) self-similar with kappa = kappa_c, (c) self-similar with
                                    kappa = 1/sqrt 2, over the middle third of each plateau (data/drift_core_measure.csv)
    python3 solver/cauchy/drift_core.py rates STATE_DIR [--cache=DIR] [--out=FILE]   step 4: state k + 1 minus state k on the plateau (clock at the arrival edge), fitted by
                                    4, 5 and 6 exponentials (matrix pencil): complex pairs, against 2 pi/s, pi/s, 4 pi/s (data/drift_core_rates.csv)
    python3 solver/cauchy/drift_core.py selftest [--mutate=clock|sample|ode]   planted orbit families with known trends, planted exponentials with and without a complex pair,
                                    and the self-similar ODE against the exact stiff-fluid Friedmann solution at n = 2 and 8; each mutation exits 1
STATE_DIR holds the states of the task (read only): file names s<k>_D<D>_..., t<k>..., x<k>..., y<k>..., c<k>..., k<k>... as text series (.txt.gz) or npz, also the pieces
of log_chain.py.  Run it with OPENBLAS_NUM_THREADS=2: the default threads over-subscribe the cores.
Exit 1 when a check fails.  Needs numpy, scipy; the states are read through ball_slice.py."""
import csv
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE); sys.path.insert(0, f"{ROOT}/solver/inner_conv")
mutate = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
LEVEL = float(next((a[8:] for a in sys.argv[1:] if a.startswith('--level=')), 0.2))


class Orbit:
    """m(t) on the cone and Y(0, t) at the center of one state over a half echo on the clock of the up-zero of m (t = 0)"""

    def __init__(self, G, w, m_lines, y_lines):
        self.w, self.Delta, self.G = w, 2 * math.pi / w, len(m_lines)
        self.cm, self.cy = self._coef(m_lines), self._coef(y_lines)
        t = np.linspace(-math.pi / 2, 3 * math.pi / 2, 80 * self.G, endpoint=False)
        v = self._eval(self.cm, t); i = np.nonzero((v[:-1] < 0) & (v[1:] >= 0))[0]
        a, b = t[i[0]], t[i[0] + 1]
        for _ in range(60):
            c = (a + b) / 2
            a, b = (c, b) if self._eval(self.cm, np.array([c]))[0] < 0 else (a, c)
        self.th0 = (a + b) / 2

    def _coef(self, f):
        G = len(f); ext = np.concatenate([f, -f]); c = np.fft.fft(ext) / (2 * G); j = np.fft.fftfreq(2 * G, 1 / (2 * G))
        return c, j

    def _eval(self, cj, th):
        c, j = cj; return (np.exp(1j * np.outer(th, j)) @ c).real

    def m(self, t): return self._eval(self.cm, self.th0 + self.w * np.asarray(t, float))
    def y0(self, t): return self._eval(self.cy, self.th0 + self.w * np.asarray(t, float))

    def arrival_leave(self):
        """times from the zero at which d = 1 - 2 m^2 first falls to LEVEL and last rises through it, on the half echo"""
        t = np.linspace(0, self.Delta / 2, 4000); d = 1 - 2 * self.m(t) ** 2; i = np.nonzero(d < LEVEL)[0]
        return (t[i[0]], t[i[-1]], float(d.min())) if len(i) else (float("nan"), float("nan"), float(d.min()))


def local(u, f, x, deg=12):
    """f at x by the Lagrange polynomial through the deg + 1 nodes nearest to x (u increasing)"""
    i = int(np.searchsorted(u, x)); lo = min(max(i - deg // 2 - 1, 0), len(u) - deg - 1); xs, fs = u[lo:lo + deg + 1], f[lo:lo + deg + 1]
    w = np.ones(deg + 1)
    for a in range(deg + 1):
        for b in range(deg + 1):
            if a != b: w[a] *= (x - xs[b]) / (xs[a] - xs[b])
    return float(w @ fs)


class State:
    """the lines of a stored state, node values only: u[g], Y, Z, E, c on the radial nodes of line g = 0..G-1 over a half echo, the cone's x_h[g], Y(0)[g]; at(g, u, name)
    by local interpolation (works for the pieces of log_chain.py, where the nodes are not one Chebyshev set)"""

    def __init__(self, path, D):
        import log_colloc as LC
        import ball_slice as BS
        orig = LC.load

        def load(p, make=None):
            q = np.load(p)
            if "degrees" in q and "+" in str(q["degrees"]):
                import log_chain as CH
                return orig(p, make=CH.Pieces)
            return orig(p, make=make) if make else orig(p)
        LC.load = load
        try:
            L = BS.open_state(path, D)
        finally:
            LC.load = orig
        if not path.endswith(".npz"): L.cone(); L.derived()
        self.L, self.D, self.n, self.G, self.w, self.Delta = L, float(D), float(D) - 2, L.G, L.w, L.Delta
        uu = np.asarray(L.u, float); uu = np.broadcast_to(uu, (L.G, uu.shape[-1])); order = np.argsort(uu, axis=1)
        self.u, self.Y, self.Z, self.E, self.c = (np.take_along_axis(np.asarray(uu if k == "u" else getattr(L, k), float), order, 1) for k in ("u", "Y", "Z", "E", "c"))
        self.xh, self.Y0 = np.asarray(L.xh, float), np.asarray(L.Y0, float)
        self.name = os.path.basename(path)

    def at(self, g, u, name):
        return local(self.u[g], getattr(self, name)[g], u)

    def cone_values(self, g):
        """m, Y(x_h), Z(x_h), E, c at the cone of line g; m = (sigma/sqrt n - y)/2 with sigma = u Z, y = sqrt(u) Y"""
        u = self.xh[g] ** 2 / self.n; Y, Z, E, c = (self.at(g, u, k) for k in ("Y", "Z", "E", "c"))
        return dict(u=u, Y=Y, Z=Z, E=E, c=c, m=(u * Z / math.sqrt(self.n) - math.sqrt(u) * Y) / 2)


CACHE = next((a[8:] for a in sys.argv[1:] if a.startswith("--cache=")), None)


def from_state(path, D):
    """(Orbit, State or None): with --cache=DIR the lines of m and Y(0) are kept in DIR and the state is not read again"""
    f = os.path.join(CACHE, os.path.basename(path) + ".orbit.npz") if CACHE else None
    if f and os.path.exists(f):
        q = np.load(f); return Orbit(int(q["G"]), float(q["w"]), q["m"], q["y0"]), None
    S = State(path, D); m = np.array([S.cone_values(g)["m"] for g in range(S.G)])
    if f: np.savez(f, G=S.G, w=S.w, m=m, y0=np.asarray(S.Y0, float))
    return Orbit(S.G, S.w, m, S.Y0), S


def css_rhs(s, v, n):
    """d/d ln u of (Y, Z, E, c) for the self-similar solution (no theta dependence) of the equations of conv_v.py, u = x^2/n, e = 1/n, e1 = 1/(n - 1)"""
    Y, Z, E, c = v; u = math.exp(s); e, e1 = 1 / n, 1 / (n - 1); Q = Y * Y + e * u * Z * Z
    b1 = c * Z * (1 + e + e * u * E) - Y; b2 = c * E * Y - 2 * Z
    if mutate == "ode": b1 = c * Z * (1 + e) - Y
    P, R = np.linalg.solve(np.array([[2.0, -2 * c * e], [-2 * c / u, 2.0]]), [b1, b2])
    dE = (Q / 2 + e1 * u * E * (Q / 2 - E) - E * (1 + 2 * e1)) / (2 * e1)
    return [P, R, dE, u * c * E / 2]


def css_solve(n, kappa, u0=1e-9, stop=1e-5, rtol=1e-12, uend=None):
    """integrate from the regular center (Y0 = 2 sqrt(n) kappa) outward in ln u until the cone u = c^2/n is closer than `stop` in det.  Returns the dense solution
    and the cone defect R = b1 + c e b2 at the stopping point (zero for a solution smooth at the cone) and the stopping u"""
    from scipy.integrate import solve_ivp
    e, e1 = 1 / n, 1 / (n - 1); Y0 = 2 * math.sqrt(n) * kappa; Z0 = Y0 / (1 + e); E0 = Y0 ** 2 / (2 * (1 + 2 * e1)); v0 = [Y0, Z0, E0, 1.0]
    cone = lambda s, v, n: (math.exp(s) - e * v[3] ** 2) / math.exp(s) + stop; cone.terminal = True; cone.direction = 1
    ev = [cone] if uend is None else []
    sol = solve_ivp(css_rhs, (math.log(u0), math.log(uend if uend else 50.0)), v0, args=(n,), method="DOP853", rtol=rtol, atol=1e-14, events=ev, dense_output=True)
    Y, Z, E, c = sol.y[:, -1]; u = math.exp(sol.t[-1])
    b1 = c * Z * (1 + e + e * u * E) - Y; b2 = c * E * Y - 2 * Z
    return sol, (b1 + c * e * b2), u


def kappa_x(n, Y, Z, c, u):
    """phi_tau at fixed x: (c Y - u Z)/(2 sqrt n)"""
    return (c * Y - u * Z) / (2 * math.sqrt(n))


def plateau_lines(S, level=0.1):
    """line numbers of the contiguous stretch with d = 1 - 2 m^2 < level on the cone around the least d, and its middle third; m from State.cone_values"""
    m = np.array([S.cone_values(g)["m"] for g in range(S.G)]); d = 1 - 2 * m * m; g0 = int(np.argmin(d))
    if d[g0] >= level: return None
    a = b = g0
    while a > 0 and d[a - 1] < level: a -= 1
    while b < S.G - 1 and d[b + 1] < level: b += 1
    k = (b - a + 1) // 3
    return (a, b), (a + k, max(b - k, a + k)), d, m


def shape_errors(S, g, cand, smax=5.0, count=200):
    """errors of the line g's psi = Y/Y(0) and mass function h = 1 - 1/a^2 against a candidate given as functions of s = sqrt(u)|Y(0)|/2: cand(s) -> (psi, h) or None
    beyond its reach; the range is 0.02 <= s <= min(smax, s_cone of the state)"""
    n = S.n; Y0 = float(S.Y0[g]); uh = S.xh[g] ** 2 / n; top = min(smax, math.sqrt(uh) * abs(Y0) / 2)
    s = np.geomspace(0.02, top, count); u = (2 * s / abs(Y0)) ** 2
    psi = np.array([S.at(g, x, "Y") for x in u]) / Y0; h = 1 - 1 / (1 + u * np.array([S.at(g, x, "E") for x in u]) / (n - 1))
    zz = np.array([S.at(g, x, "Z") for x in u]) / Y0
    pb, hb, zb, ok = cand(s)
    if not ok.all(): s, psi, h, zz, pb, hb, zb = s[ok], psi[ok], h[ok], zz[ok], pb[ok], hb[ok], zb[ok]
    return float(np.abs(psi / pb - 1).max()), float(np.abs(h / hb - 1).max()), float(np.abs(zz - zb).max() / np.abs(zz).max()), float(s.max())


def ball_candidate(n):
    import ball_slice as BS
    def f(s):
        a, p = BS.ball_curves(n, s); return p, 1 - 1 / a ** 2, 0 * s, np.ones(len(s), bool)
    return f


def css_candidate(n, kappa, uend=4.0):
    """psi(s) and h(s) of the regular-center self-similar solution of drift (css_solve) with the given kappa; s = sqrt(u) Y0/2 with its own Y0 = 2 sqrt(n) kappa"""
    Y0 = 2 * math.sqrt(n) * kappa
    sol, _, ustop = css_solve(n, kappa, stop=1e-3, uend=uend)
    def f(s):
        u = (2 * s / Y0) ** 2; ok = u < ustop; u = np.where(ok, u, ustop); Y, Z, E, c = sol.sol(np.log(u))
        return Y / Y0, 1 - 1 / (1 + u * E / (n - 1)), Z / Y0, ok
    return f


def measure(S, solution, log=print):
    """step 3 on one state: the drift at the center, kappa_c = |Y(0)|/(2 sqrt n), and on the cone, kappa_h = |m|; the spread of kappa(x) = (c Y - u Z)/(2 sqrt n) across
    x <= x_h; and the shape errors of the three candidates over the plateau's middle third"""
    w = plateau_lines(S)
    if w is None: log(f"solution {solution} D {S.D}: no plateau (d never below 0.1)"); return None
    (a, b), (m0, m1), d, m = w; n = S.n; rows = []
    cs = {"(a) static ball": ball_candidate(n), "(c) kappa = 0.7071": css_candidate(n, 1 / math.sqrt(2))}
    for g in range(m0, m1 + 1):
        Y0 = abs(float(S.Y0[g])); kc = Y0 / (2 * math.sqrt(n)); kh = abs(float(m[g])); uh = S.xh[g] ** 2 / n; sign = 1.0 if S.Y0[g] > 0 else -1.0
        us = np.geomspace(1e-3 * uh, uh, 40); kx = np.array([sign * (S.at(g, u, "c") * S.at(g, u, "Y") - u * S.at(g, u, "Z")) / (2 * math.sqrt(n)) for u in us])
        r = dict(g=g, kc=kc, kh=kh, xh=float(S.xh[g]), spread=float(np.abs(kx / kc - 1).max()), d=float(d[g]))
        cb = css_candidate(n, kc)
        for name, c in {**cs, "(b) kappa = kappa_c": cb}.items():
            ep, eh, ez, smax = shape_errors(S, g, c); r[name] = (ep, eh, ez)
        rows.append(r)
    out = dict(solution=solution, D=S.D, window=(a, b), mid=(m0, m1), d_min=float(d.min()))
    for k in ("kc", "kh", "xh", "spread"): out[k] = (float(np.mean([r[k] for r in rows])), min(r[k] for r in rows), max(r[k] for r in rows))
    for name in ("(a) static ball", "(b) kappa = kappa_c", "(c) kappa = 0.7071"): out[name] = tuple(max(r[name][i] for r in rows) for i in range(3))
    tt = np.array([math.pi * r["g"] / S.G / S.w for r in rows]); out["dlnkc"] = float(np.polyfit(tt, np.log([r["kc"] for r in rows]), 1)[0]) if len(rows) > 2 else float("nan")
    out["dlnxh"] = float(np.polyfit(tt, np.log([r["xh"] for r in rows]), 1)[0]) if len(rows) > 2 else float("nan")
    log(f"solution {solution} D {S.D:g}: d_min {out['d_min']:.4f}, plateau lines {a}..{b}, middle {m0}..{m1}; kappa_c {out['kc'][0]:.4f} ({out['kc'][1]:.4f}..{out['kc'][2]:.4f}), kappa_h {out['kh'][0]:.4f}, "
        f"spread of kappa(x) {out['spread'][0]:.3f}, x_h {out['xh'][0]:.3f}, dln kappa_c/dtau {out['dlnkc']:+.3f}, dln x_h/dtau {out['dlnxh']:+.3f}")
    for name in ("(a) static ball", "(b) kappa = kappa_c", "(c) kappa = 0.7071"): log(f"    {name:22} worst eps_psi {out[name][0]:.4f}  eps_h {out[name][1]:.4f}  eps_Z {out[name][2]:.4f}")
    return out


def pair_difference(a, b, npts=400):
    """largest |m_a - m_b| and |Y_a - Y_b| on the forward side [0, T_f] (clock of the up-zero of m) and the backward side (the time before the end of the half echo, which is
    the next up-zero), T_f the shorter arrival time of the two and T_b the shorter time from the last d = LEVEL to the end; also with the clock set at the plateau's
    edge instead (forward: backward in time from the arrival, backward: forward in time from the leaving)"""
    ta, la, _ = a.arrival_leave(); tb, lb, _ = b.arrival_leave()
    Tf = min(ta, tb); Tb = min(a.Delta / 2 - la, b.Delta / 2 - lb); out = {}
    for side, T in (("fwd", Tf), ("bwd", Tb)):
        s = np.linspace(0, T, npts)
        ca = s if side == "fwd" else a.Delta / 2 - s; cb = s if side == "fwd" else b.Delta / 2 - s
        if mutate == "clock": cb = cb + 0.05
        ea = ta - s if side == "fwd" else la + s; eb = tb - s if side == "fwd" else lb + s
        out[side] = dict(T=T, m=float(np.abs(a.m(ca) - b.m(cb)).max()), y=float(np.abs(a.y0(ca) - b.y0(cb)).max()),
                         me=float(np.abs(a.m(ea) - b.m(eb)).max()), ye=float(np.abs(a.y0(ea) - b.y0(eb)).max()),
                         ypeak=float(max(np.abs(a.y0(ca)).max(), np.abs(b.y0(cb)).max())))
    return out


def trend(diffs):
    """'falls' when every difference is smaller than the one before and the last is under 0.9 of the first, 'rises' for the opposite, else 'flat'"""
    r = [y / x for x, y in zip(diffs, diffs[1:])]
    if all(q < 1 for q in r) and diffs[-1] < 0.9 * diffs[0]: return "falls"
    if all(q > 1 for q in r) and diffs[-1] > 1.1 * diffs[0]: return "rises"
    return "flat"


def planted(ks, kind):
    """orbits of half echo H_k = 1.5 + 0.4 k with m = q tanh(t/tau_k) tanh((H_k - t)/tau_k) (an antiperiodic wave whose two sides are the same curve, plateau growing) and
    Y(0) = 5 cos(pi t/H_k).  kind 'converge': tau_k = 0.15 (1 + 0.3 * 0.5^k), the sides tend to one curve; 'constant': tau_k = 0.15 (1 + 0.02 k), the difference between
    neighbors stays the same; 'rise': tau_k = 0.15 (1 + 0.002 k^3)"""
    q = 1 / math.sqrt(2); G = 128; out = []
    for k in ks:
        H = 1.5 + 0.4 * k
        tau = 0.15 * (1 + {"converge": 0.3 * 0.5 ** k, "constant": 0.02 * k, "rise": 0.002 * k ** 3}[kind])
        t = H * np.arange(G) / G
        out.append(Orbit(G, math.pi / H, q * np.tanh(t / tau) * np.tanh((H - t) / tau), 5 * np.cos(math.pi * t / H)))
    return out


def selftest():
    bad = 0
    for kind, want in (("converge", "falls"), ("constant", "flat"), ("rise", "rises")):
        os_ = planted(range(3, 9), kind)
        for side in ("fwd", "bwd"):
            diffs = [pair_difference(os_[i], os_[i + 1])[side]["m"] for i in range(5)]
            got = trend(diffs); ok = got == want
            print("ok  " if ok else "FAIL", f"planted {kind:9} {side}: differences {[f'{x:.1e}' for x in diffs]} -> {got}, expected {want}")
            bad += not ok
    return bad


def pencil(y, h, p):
    """matrix pencil: the p rates lam (in 1/time) and amplitudes c of y_j = sum c_i exp(lam_i j h), from the SVD of the Hankel matrix of y"""
    N = len(y); L = N // 2; H = np.array([y[i:i + N - L + 1] for i in range(L)])
    U, sv, Vt = np.linalg.svd(H, full_matrices=False); U = U[:, :p]
    z = np.linalg.eigvals(np.linalg.pinv(U[:-1]) @ U[1:]); lam = np.log(z.astype(complex)) / (h * (0.5 if mutate == "sample" else 1.0))
    A = np.exp(np.outer(np.arange(N) * h, lam)); c, *_ = np.linalg.lstsq(A, y.astype(complex), rcond=None)
    return lam, c, float(np.abs(A @ c - y).max())


def pairs_found(y, h, ps=(4, 5, 6), tol=0.05, amp=1e-3):
    """complex pairs a +- ib (b > 0) of the pencil rates, kept when the pair has a component above `amp` of the largest in the fit with every p in ps, and b is the same
    within `tol` for them all.  Returns a list of (a, b) from the middle p"""
    fits = [pencil(y, h, p) for p in ps]; out = []
    def cands(lam, c):
        big = np.abs(c) * 1 > amp * np.abs(c).max()
        return [(l.real, l.imag) for l, k in zip(lam, big) if k and l.imag > 1e-9]
    base = cands(*fits[len(ps) // 2][:2])
    for a, b in base:
        if all(any(abs(b2 - b) < tol * b for _, b2 in cands(*f[:2])) for f in fits): out.append((a, b))
    return out


def frw_check():
    """the self-similar ODE against the exact stiff-fluid Friedmann solution in D = n + 2: kappa^2 = 1/(2(n + 1)) (r^2 = 2 n kappa^2 = n/(n + 1), the echo-free number 1 of
    solver/newmath/no_echo_list_by_D.csv).  There a^-2 = 1 - (H r)^2 with H = 1/((n + 1) T) and T = (-t) exp(-f/kappa), f' = x Z/(2 n^1.5): h = 1 - 1/a^2 must equal
    (x e^(f/kappa)/(n + 1))^2, and phi_tau at fixed x must be kappa everywhere"""
    from scipy.integrate import cumulative_trapezoid
    bad = 0
    for n in (2, 8):
        k = 1 / math.sqrt(2 * (n + 1)); sol, _, _ = css_solve(n, k, uend=0.1)
        us = np.geomspace(1e-9, 0.1, 4001); Y, Z, E, c = sol.sol(np.log(us)); x = np.sqrt(n * us)
        f = np.concatenate([[0], cumulative_trapezoid(x * Z / (2 * n ** 1.5), x)]) + x[0] * x[0] * Z[0] / (4 * n ** 1.5)
        h = 1 - 1 / (1 + us * E / (n - 1)); hf = (x * np.exp(f / k) / (n + 1)) ** 2
        e1 = float(np.abs(h / hf - 1).max()); e2 = float(np.abs((c * Y - us * Z) / (2 * math.sqrt(n)) / k - 1).max())
        ok = e1 < 1e-5 and e2 < 1e-8; bad += not ok
        print("ok  " if ok else "FAIL", f"n = {n}: self-similar ODE at kappa = {k:.5f} against the exact Friedmann solution: h off by {e1:.1e}, phi_tau off by {e2:.1e}")
    return bad


def planted_rates():
    """a difference signal made of two real exponentials (-6, +3) and, in the second case, a complex pair -1 +- 6.8 i of a tenth of the size; sampled as the plateau of 0.5
    in 80 points with noise 1e-9: the pair must be found at 6.8 within 5% in the second and not found in the first"""
    rng = np.random.default_rng(1); h = 0.5 / 80; t = np.arange(80) * h; bad = 0; base = 0.05 * np.exp(-6 * t) - 0.02 * np.exp(3 * t)
    for name, y, want in (("two real rates", base, None), ("with pair -1 +- 6.8i", base + 0.005 * np.exp(-1 * t) * np.cos(6.8 * t + 0.7), 6.8), ("with pair -1 +- 3.4i", base + 0.005 * np.exp(-1 * t) * np.cos(3.4 * t + 0.7), 3.4)):
        y = y + 1e-9 * rng.standard_normal(80); f = pairs_found(y, h); ok = (not f) if want is None else any(abs(b - want) < 0.05 * want for _, b in f)
        print("ok  " if ok else "FAIL", f"planted {name}: pairs found {[(round(a, 2), round(b, 2)) for a, b in f]}"); bad += not ok
    return bad


def rates_all(folder, out):
    """step 4: state k + 1 minus state k on the plateau, clock at the arrival edge, for m on the cone and Y(0): the complex pairs of the fit, against b = 2 pi/s, pi/s, 4 pi/s"""
    rows = []
    for D, ks in sorted(all_states(folder).items()):
        orb = {}
        for k in sorted(ks): orb[k] = from_state(os.path.join(folder, ks[k]), D)[0]
        for k in sorted(orb):
            if k + 1 not in orb: continue
            a, b = orb[k], orb[k + 1]; ta, la, _ = a.arrival_leave(); tb, lb, _ = b.arrival_leave()
            if not (ta == ta and tb == tb): continue
            T = min(la - ta, lb - tb); step = b.Delta - a.Delta; h = T / 80; t = np.arange(81) * h
            for name, f in (("m", lambda o, t0: o.m(t0 + t)), ("Y0", lambda o, t0: o.y0(t0 + t))):
                y = f(b, tb) - f(a, ta); y = y[:80]
                
                found = pairs_found(y / np.abs(y).max(), h)
                cand = {"2pi/s": 2 * math.pi / step, "pi/s": math.pi / step, "4pi/s": 4 * math.pi / step}
                lam, c, res = pencil(y / np.abs(y).max(), h, 4)
                rows.append(dict(D=D, k=k, signal=name, step=f"{step:.4f}", plateau=f"{T:.3f}", pairs=";".join(f"{x:.2f}+-{y2:.2f}i" for x, y2 in found), rates4=";".join(f"{l.real:+.2f}{l.imag:+.2f}i" for l in lam),
                                 cand=";".join(f"{k2}={v:.2f}" for k2, v in cand.items()), fit_resid=f"{res:.1e}"))
                print(rows[-1], flush=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
    print("wrote", out)


def all_states(folder):
    states = {}
    for name in sorted(os.listdir(folder)):
        mt = re.match(r"([a-z])(\d+)[_m]*_?D([\d.]+)", name)
        if not mt or not (name.endswith(".npz") or name.endswith(".txt.gz")): continue
        states.setdefault(float(mt.group(3).rstrip("_.")), {})[int(mt.group(2))] = name
    return states


def measure_all(folder, out):
    rows = []
    for D, ks in sorted(all_states(folder).items()):
        for k in sorted(ks):
            S = State(os.path.join(folder, ks[k]), D); r = measure(S, k)
            if r is None: continue
            row = dict(D=D, k=k, d_min=f"{r['d_min']:.4f}", kappa_c=f"{r['kc'][0]:.4f}", kappa_h_abs_m=f"{r['kh'][0]:.4f}", spread=f"{r['spread'][0]:.4f}", x_h=f"{r['xh'][0]:.3f}",
                       dlnkc=f"{r['dlnkc']:+.4f}", dlnxh=f"{r['dlnxh']:+.4f}")
            for tag, name in (("a", "(a) static ball"), ("b", "(b) kappa = kappa_c"), ("c", "(c) kappa = 0.7071")):
                for i, q in enumerate(("psi", "h", "Z")): row[f"{tag}_{q}"] = f"{r[name][i]:.4f}"
            rows.append(row)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
    print("wrote", out)


def orbit(folder, out):
    states = {}
    for name in sorted(os.listdir(folder)):
        mt = re.match(r"([a-z])(\d+)[_m]*_?D([\d.]+)", name)
        if not mt or not (name.endswith(".npz") or name.endswith(".txt.gz")): continue
        letter, k, D = mt.group(1), int(mt.group(2)), mt.group(3).rstrip("_")
        if name.startswith("s5_D10_n112") or name.startswith("s5_D9.5m65"): pass
        states.setdefault(float(D), {})[k if letter != "c" and letter != "k" else k] = name
    rows = []
    for D in sorted(states):
        ks = sorted(states[D])
        if len(ks) < 2: continue
        orb = {}
        for k in ks:
            orb[k], L = from_state(os.path.join(folder, states[D][k]), D)
            ta, la, dmin = orb[k].arrival_leave()
            print(f"D {D} solution {k} Delta {orb[k].Delta:.6f} arrival {ta:.3f} leave {la:.3f} (half echo {orb[k].Delta / 2:.3f}) least d {dmin:.4f}", flush=True)
        for k, k2 in zip(ks, ks[1:]):
            if k2 != k + 1: continue
            r = pair_difference(orb[k], orb[k2])
            for side in ("fwd", "bwd"):
                rows.append(dict(D=D, k=k, side=side, level=LEVEL, T=f"{r[side]['T']:.4f}", dm=f"{r[side]['m']:.5f}", dy=f"{r[side]['y']:.5f}", dm_edge=f"{r[side]['me']:.5f}", dy_edge=f"{r[side]['ye']:.5f}", ypeak=f"{r[side]['ypeak']:.4f}"))
                print(f"  D {D} {k}->{k2} {side}: window {r[side]['T']:.3f}  max|dm| {r[side]['m']:.5f}  max|dY0| {r[side]['y']:.5f} (peak {r[side]['ypeak']:.3f}); edge clock {r[side]['me']:.5f} {r[side]['ye']:.5f}", flush=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["D", "k", "side", "level", "T", "dm", "dy", "dm_edge", "dy_edge", "ypeak"]); w.writeheader(); w.writerows(rows)
    print("wrote", out)


if __name__ == "__main__":
    o = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if "selftest" in sys.argv: sys.exit(1 if (selftest() + planted_rates() + frw_check()) else 0)
    if "rates" in sys.argv:
        rates_all([a for a in sys.argv[2:] if not a.startswith("--")][0], o.get("out", f"{HERE}/data/drift_core_rates.csv")); sys.exit(0)
    if "measure" in sys.argv:
        measure_all([a for a in sys.argv[2:] if not a.startswith("--")][0], o.get("out", f"{HERE}/data/drift_core_measure.csv")); sys.exit(0)
    if "orbit" in sys.argv:
        orbit([a for a in sys.argv[2:] if not a.startswith("--")][0], o.get("out", f"{HERE}/data/drift_core_orbit.csv")); sys.exit(0)
    print(__doc__); sys.exit(2)
