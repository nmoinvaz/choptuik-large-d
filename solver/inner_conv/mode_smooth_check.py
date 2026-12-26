#!/usr/bin/env python3
"""mode_smooth_check.py: do smooth growing modes have to be analytic? The checks behind proof/A_all_modes_smooth.md (#361, P13).

The note writes the linearized equations on the segment [-X, X] as one transport equation for W = Y - e x Z (x = sqrt(u/e)), W_tau + (x + c) W_x
= -(1 + c_x) W + c Z, Z = (W(-x) - W(x)) / (2 e x), and asks for the monodromy M over half a period (with the sign of the odd harmonics) on a smooth
space F and on the analytic space E of the disc |x| < R, R^2 = r/e. Nothing here proves a bound: float64 states of conv.py, and a planted operator.

    mode_smooth_check.py transport [STATE]       sympy: the equation for R = Y - sqrt(e u) Z from the two evolution equations; with STATE also its residual
                                                 on the state's fields (--mutate=sign: exit 1)
    mode_smooth_check.py cone STATE... --out=CSV the cone orbit, lambda_g, the amplitude exponent n/2 - lambda_g, the slope q of the backward flow over
                                                 half a period (the flow itself, and the variational formula), k0 = floor((n/2 + 0.1)/lambda_g),
                                                 the disc (data/mode_smooth.csv; --mutate=slope: exit 1)
    mode_smooth_check.py disc STATE... [--mutate=small]  e sup|c|^2 < r on |u| = r, the backward flow moves the circle |x| = R inside, and the
                                                 contraction of the closed disc over half a period (--mutate=small takes r below e m^2: exit 1)
    mode_smooth_check.py lemma [--k=K] [--mutate=smallk|nodense]   planted operator (T f)(x) = a f(q x) + f'(0): the spectrum on analytic functions, the
                                                 eigenfunctions |x|^s on C^k, and the lemma of the note (exit 1 for smallk: k below k0; nodense: even
                                                 polynomials in place of all polynomials)
    mode_smooth_check.py center [--mutate=dim]   radial waves in N = 2m + 3 dimensions: the value at the center and the loss of (N - 1)/2 derivatives of a focusing
                                                 singularity, which is why M is not bounded on C^k of the segment (sympy; --mutate=dim: exit 1)
    mode_smooth_check.py all STATE_DIR --out=DIR    everything above on st_17_46_D.npz, D = 200, 1000, 2002, 10000, and the mutations with their exit codes

STATE_DIR holds st_17_46_D.npz from conv.py (`conv.py zero first 46 0.05 3,7,13,17 --out=inf17.npz`, then `conv.py go inf17.npz 17:46:0.05:D --out=st` for each
D). float64 only (no np.longdouble). Needs scipy, numpy, sympy."""
import csv
import math
import os
import subprocess
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate", "")
SIGMA = -0.1
BAD = []
XSEG = 1.6                            # the segment is [-X, X]; every ray leaves through +-X when c(e X^2, theta) < X


def say(*a): print(*a, flush=True)


def check(name, ok, detail=""):
    BAD.extend([] if ok else [name]); say(f"  [{'ok' if ok else 'FAIL'}] {name} {detail}")


# ---- the state's fields -------------------------------------------------------------------------------------------------------------

class State:
    """Y, Z, E, c of a conv.py state as f(u, theta) = sum f[j, mu] (u / rho)^j e^(i mu theta); x = sqrt(u / e), tau = theta / omega"""

    def __init__(s, path):
        sys.path.insert(0, HERE)
        import conv
        import mode_pilot as mp
        q, x = conv.load(path); Dc, w = q.unpack(x); s.e, s.rho, s.om = q.e, q.rho, float(w); L = q.L
        Y = np.zeros((q.J + 2, 2 * 4 * L + 1), complex); Y[:q.J + 1, 4 * L - L:4 * L + L + 1] = Dc[:q.J + 1, :-1]
        E, c, Z, mu = mp.fields(Y, s.om, s.e, s.rho); n = len(c); Y = Y[:n]
        s.n, s.D, s.nn = n, 2 + 1 / s.e, 1 / s.e; s.mu = mu; s.f = {}
        for k, a in (("Y", Y), ("Z", Z), ("E", E), ("c", c)):
            cols = np.nonzero(np.abs(a).max(axis=0) > 0)[0]; s.f[k] = (a[:, cols], mu[cols].astype(float))
        s.path = path

    def ev(s, k, u, th, d=0):
        """field k, its d-th u derivative, at u (complex array) and theta (real, scalar or array of the same shape)"""
        a, mu = s.f[k]; u = np.asarray(u, complex); th = np.asarray(th, float); z = u / s.rho
        cj = np.tensordot(np.exp(1j * mu * th[..., None]), a, axes=([-1], [1]))                    # (..., n): the power series in z at each theta
        j = np.arange(s.n)
        if d:
            for _ in range(d): cj = cj[..., 1:] * j[1:] / s.rho
        out = np.zeros(np.broadcast(z, th).shape, complex)
        for i in range(cj.shape[-1] - 1, -1, -1): out = out * z + cj[..., i]
        return out

    def c_x(s, x, th):
        """d/dx of c(e x^2, theta), x complex"""
        return 2 * s.e * x * s.ev("c", s.e * x * x, th, 1)


def cone_orbit(st, periods=30):
    """x_h(theta): the periodic solution of omega x' = x - c(e x^2, theta), found backward in theta; returns a dense function on [0, 2 pi]"""
    cf = lambda th, y: [(y[0] - st.ev("c", st.e * y[0] ** 2, th).real) / st.om]
    sol = solve_ivp(cf, [0, -periods * 2 * np.pi], [1.5], rtol=1e-12, atol=1e-14, dense_output=True)
    return lambda th: sol.sol(th - periods * 2 * np.pi)[0] if np.ndim(th) == 0 else np.array([sol.sol(t - periods * 2 * np.pi)[0] for t in th])


# ---- transport -------------------------------------------------------------------------------------------------------------------------

def cmd_transport(path=None):
    """R = Y - s Z, s = sqrt(e u): R_t + (2u + 2 c s) R_u = -(1 + 2 s c_u) R + c Z, from  Y_t + 2uY_u + Y = (1+e) c Z + 2 e u (cZ)_u,  Z_t + 2uZ_u + 2Z = 2 (cY)_u"""
    import sympy as sp
    t, u = sp.symbols("t u", positive=True); e = sp.symbols("e", positive=True)
    Y, Z, c = (sp.Function(n)(t, u) for n in "YZc")
    Yt = -2 * u * Y.diff(u) - Y + (1 + e) * c * Z + 2 * e * u * (c * Z).diff(u)
    Zt = -2 * u * Z.diff(u) - 2 * Z + 2 * (c * Y).diff(u)
    s = sp.sqrt(e * u); R = Y - s * Z; Rt = Yt - s * Zt
    sg = -1 if MUT == "sign" else 1
    res = Rt + (2 * u + 2 * c * s) * R.diff(u) + (1 + sg * 2 * s * c.diff(u)) * R - c * Z
    res = sp.simplify(sp.expand(res.subs(Y.diff(t), Yt).subs(Z.diff(t), Zt)))
    check("R = Y - sqrt(e u) Z obeys R_t + (2u + 2cs) R_u = -(1 + 2 s c_u) R + c Z (sympy)", res == 0, f"residual {res}")
    if path is None: return
    st = State(path); rng = np.random.default_rng(7); worst = 0.0; ref = 0.0
    for _ in range(40):
        xx = rng.uniform(0.05, 2.0); th = rng.uniform(0, 2 * np.pi); uu = st.e * xx * xx; h = 1e-6
        Rf = lambda th_, u_: st.ev("Y", u_, th_).real - np.sqrt(st.e * u_) * st.ev("Z", u_, th_).real
        Rth = st.om * (Rf(th + h, uu) - Rf(th - h, uu)) / (2 * h); Ru = (Rf(th, uu + h * uu) - Rf(th, uu - h * uu)) / (2 * h * uu); Rx = 2 * st.e * xx * Ru
        cc = st.ev("c", uu, th).real; cx = 2 * st.e * xx * st.ev("c", uu, th, 1).real; Zv = st.ev("Z", uu, th).real
        r = Rth + (xx + cc) * Rx + (1 + (-cx if MUT == "sign" else cx)) * Rf(th, uu) - cc * Zv
        worst = max(worst, abs(r)); ref = max(ref, abs(Rth), abs((xx + cc) * Rx), abs(cc * Zv))
    check(f"D {st.D:.6g}: residual of the x-form on the state's fields at 40 points", worst < 1e-5 * max(ref, 1), f"largest {worst:.2e} of terms up to {ref:.2e}")


# ---- the cone ------------------------------------------------------------------------------------------------------------------------

def backward_flow(st, x0, th_end, span, rtol=1e-12):
    """the point at theta = th_end - span of the backward ray ending at x0 at theta = th_end (the ray: omega dx/dtheta = x + c(e x^2, theta); x may be complex)"""
    f = lambda th, y: (y + st.ev("c", st.e * y * y, th)) / st.om
    return solve_ivp(f, [th_end, th_end - span], np.asarray(x0, complex), rtol=rtol, atol=1e-14).y[:, -1]


def cmd_cone(path):
    st = State(path); n, e, om = st.nn, st.e, st.om; Th = np.pi / om; xh = cone_orbit(st)
    th = np.linspace(0, 2 * np.pi, 4001)[:-1]; x = xh(th); cc = st.ev("c", e * x * x, th).real; cx = st.c_x(x + 0j, th).real
    lam_g = float(np.mean(1 - cx)); alpha = -1 + cx + cc / (2 * e * x); a_mean = float(np.mean(alpha)); per = float(np.max(np.abs(xh(np.array([0.3 + 2 * np.pi])) - xh(np.array([0.3])))))
    check(f"D {st.D:.6g}: the cone orbit is 2 pi periodic and half-period periodic", per < 1e-10 and abs(xh(np.array([0.2]))[0] - xh(np.array([0.2 + np.pi]))[0]) < 1e-9)
    check(f"D {st.D:.6g}: amplitude exponent <alpha> = n/2 - lambda_g", abs(a_mean - (n / 2 - lam_g)) < 1e-7 * n, f"{a_mean:.9f} against {n / 2 - lam_g:.9f}")
    # the flow's own slope: two nearby rays at the cone, theta_end over the period, backward over half a period (x < 0 side: the repelling orbit is -x_h)
    q_meas = []
    for te in np.linspace(0.1, 3.0, 5):
        x0 = -xh(np.array([te]))[0]; d = 1e-7; y = backward_flow(st, np.array([x0 - d, x0 + d]), te, np.pi).real
        q_meas.append((y[1] - y[0]) / (2 * d))
    q_pred = math.exp(-lam_g * Th * (1.2 if MUT == "slope" else 1.0))
    qm = float(np.mean(q_meas))
    check(f"D {st.D:.6g}: slope of the backward flow at the cone over half a period, exp(-lambda_g pi/omega)", abs(qm - q_pred) < 1e-6 * q_pred, f"flow {qm:.9f} (spread {np.ptp(q_meas):.1e}), formula {q_pred:.9f}")
    # the largest slope of the backward flow anywhere on [-X, X], X = 2
    X = XSEG; xs = np.linspace(-X, X, 161); d = 1e-7; qq = []
    for te in (0.1, 1.2, 2.4):
        yp = np.array([backward_flow(st, np.array([xx - d, xx + d]), te, np.pi).real for xx in xs]); qq.append(((yp[:, 1] - yp[:, 0]) / (2 * d)).max())
    cmax = float(np.max(st.ev("c", e * np.linspace(0, X, 200) ** 2, 0.0).real)); cxm = max(float(np.max(st.c_x(np.linspace(0, X, 200) + 0j, t).real)) for t in th[::200])
    check(f"D {st.D:.6g}: backward flow contracts everywhere on [-X, X], X = {X:g}", max(qq) <= math.exp(-(1 - cxm) * Th) * (1 + 1e-6) and max(qq) < 1, f"largest slope {max(qq):.6f}, exp(-(1 - max c_x) pi/omega) = {math.exp(-(1 - cxm) * Th):.6f}")
    k0 = math.floor((n / 2 - SIGMA) / lam_g); r_ess_log = Th * (n / 2 - (k0 + 1) * lam_g)
    check(f"D {st.D:.6g}: k0 = floor((n/2 + 0.1)/lambda_g) puts the cone's essential radius under exp(-0.1 pi/omega), and k0 - 1 does not",
          r_ess_log < SIGMA * Th and Th * (n / 2 - k0 * lam_g) >= SIGMA * Th, f"k0 {k0}, log radius {r_ess_log:.3f} against {SIGMA * Th:.3f}")
    cX = float(np.max([st.ev("c", e * X * X, t).real for t in th[::100]])); X_ok = (cX < X) and (e * X * X < st.rho)
    check(f"D {st.D:.6g}: every ray leaves through +-X (c(e X^2, theta) < X), and u(X) = e X^2 is inside the series", X_ok, f"max c(e X^2) {cX:.5f}, e X^2 = {e * X * X:.3g}")
    return dict(D=round(st.D, 6), n=n, e=e, omega=om, half_period=Th, lambda_g=lam_g, alpha_mean=a_mean, n_half_minus_lambda_g=n / 2 - lam_g, q_flow=qm, q_formula=q_pred,
                q_max_on_segment=max(qq), x_h_min=float(x.min()), x_h_max=float(x.max()), c_max_cone=float(cc.max()), k0=k0, log_ress_at_k0=r_ess_log, log_thr=SIGMA * Th,
                k0_over_n=k0 / n, k_sobolev=math.floor((n / 2 - SIGMA) / lam_g + 0.5))


# ---- the disc ---------------------------------------------------------------------------------------------------------------------------

def cmd_disc(path, rs=None):
    st = State(path); e = st.e; out = []; th = np.linspace(0, 2 * np.pi, 97)[:-1]; Th = np.pi / st.om
    mc = float(np.max(st.ev("c", np.linspace(0, e * 4.0, 400), 0.0).real)); em2 = e * mc * mc
    for fac in ([0.5, 2.0, 8.0] if MUT == "small" else [4.0, 8.0, 16.0]):
        r = fac * 1.05 * em2 if not rs else rs
        if r > 0.04: continue
        R = math.sqrt(r / e); ph = np.linspace(0, 2 * np.pi, 193)[:-1]; uu = r * np.exp(1j * ph)
        csup = max(np.abs(st.ev("c", uu, t)).max() for t in th); cond = e * csup ** 2 / r
        flux = min(float(np.min((np.conj(R * np.exp(1j * ph)) * (R * np.exp(1j * ph) + st.ev("c", e * (R * np.exp(1j * ph)) ** 2, t))).real)) for t in th) / R ** 2
        ratio = 0.0
        for te in (0.0, 1.0, 2.0, 3.0):
            y = backward_flow(st, R * np.exp(1j * ph[::4]), te, np.pi, 1e-10); ratio = max(ratio, float(np.abs(y).max()) / R)
        ok = cond < 1 and flux > 0 and ratio < 1
        check(f"D {st.D:.6g}, r = {r:.4g} (R = {R:.3f}): e sup|c|^2 / r < 1, backward flow enters the disc, contracts it over half a period", ok, f"e sup|c|^2/r {cond:.4f}, min Re(conj(x)(x + c))/R^2 {flux:.4f}, max |psi(x)|/R {ratio:.4f}")
        out.append(dict(D=round(st.D, 6), r=r, R=R, e_c2_over_r=cond, flux=flux, disc_ratio=ratio, e_m2=em2))
    return out


# ---- the planted lemma -------------------------------------------------------------------------------------------------------------------

A_, Q_, THR_ = 1.7, 0.45, 0.1       # (T f)(x) = A f(Q x) + f'(0): eigenvalues A Q^j on polynomials, A Q^s on |x|^s


def planted_spectrum(N=30, even_only=False):
    """eigenvalues of T on the polynomials of degree <= N (T x^0 = A, T x = A Q x + 1, T x^j = A Q^j x^j); even_only: on the even ones (T keeps them)"""
    idx = list(range(0, N + 1, 2)) if even_only else list(range(N + 1)); M = np.zeros((len(idx), len(idx)))
    for a, j in enumerate(idx):
        M[a, a] = A_ * Q_ ** j
        if j == 1: M[idx.index(0), a] += 1.0
    return np.sort(np.linalg.eigvals(M).real)[::-1]


def smooth_k0(a=A_, q=Q_, thr=THR_): return int(math.floor(math.log(thr / a) / math.log(q))) + 1        # least k with a q^k < thr


def cmd_lemma():
    k0 = smooth_k0(); k = int(KW["k"]) if "k" in KW else (k0 - 1 if MUT == "smallk" else k0)
    full = planted_spectrum(); expect = np.array([A_ * Q_ ** j for j in range(len(full))])
    check("analytic spectrum of T: A q^j (j <= 30), by the matrix on polynomials", np.allclose(full, expect, rtol=1e-12, atol=1e-300), f"largest relative difference {np.max(np.abs(full - expect) / expect):.1e}")
    check("k0 = least k with A q^k < threshold, by hand", A_ * Q_ ** k0 < THR_ <= A_ * Q_ ** (k0 - 1), f"k0 {k0}, A q^k0 {A_ * Q_ ** k0:.4f}, A q^(k0-1) {A_ * Q_ ** (k0 - 1):.4f}")
    # the eigenfunction |x|^s, s = k + 1/2, on C^k: residual, class, size of its eigenvalue
    s = k + 0.5; xs = np.linspace(-1, 1, 2001); fn = lambda x: np.abs(x) ** s; h = 1e-5
    Tf = A_ * fn(Q_ * xs) + (fn(h) - fn(-h)) / (2 * h); res = np.abs(Tf - A_ * Q_ ** s * fn(xs)).max()      # T f = A f(q x) + f'(0) by a central difference
    dk = lambda x: np.prod([s - i for i in range(k)]) * abs(x) ** (s - k) if k else abs(x) ** s
    in_Ck = dk(1e-12) < 1e-3 and (k == 0 or math.isfinite(dk(1e-12)))
    mu = A_ * Q_ ** s
    check(f"|x|^s, s = {s:g}, is an eigenfunction of T with eigenvalue A q^s = {mu:.4f} and lies in C^{k} (its {k}-th derivative is 0 at 0)", res < 1e-14 and in_Ck, f"residual {res:.1e}")
    extra = mu > THR_
    check(f"lemma at k = {k}: no eigenvalue above the threshold {THR_} on C^k that is not an analytic one (needs A q^k < threshold)", not extra, f"A q^(k+1/2) = {mu:.4f}")
    E = planted_spectrum(even_only=(MUT == "nodense"))
    above_E = E[E > THR_]; above_F = full[full > THR_]
    check("eigenvalues above the threshold on E and on F agree, with multiplicity (E = polynomials dense in C^k)", len(above_E) == len(above_F) and np.allclose(above_E, above_F, rtol=1e-12), f"E {len(above_E)} (even only: {MUT == 'nodense'}), F {len(above_F)}")


# ---- the center ----------------------------------------------------------------------------------------------------------------------------

def cmd_center(ms=(0, 1, 2, 3)):
    """radial waves in N = 2m + 3 space dimensions: phi = (1/r d/dr)^m [(f(t + r) - f(t - r))/r] solves phi_tt = phi_rr + (N - 1)/r phi_r (sympy); the value at the center is
    2^(m+1) m!/(2m+1)! f^(2m+1)(t); data with the singularity (r - 1)^sigma at r = 1 (f = (r - 1)^sigma) have it with exponent sigma - m, and the center value has sigma - 2m - 1:
    the loss is m + 1 = (N - 1)/2 derivatives. N = D - 1 is the dimension of space, so (N - 1)/2 = n/2."""
    import sympy as sp
    t, r, sg = sp.symbols("t r sigma", positive=True); f = sp.Function("f")
    for m in ms:
        N = 2 * m + 3 + (1 if MUT == "dim" else 0); g = (f(t + r) - f(t - r)) / r; ph = g
        for _ in range(m): ph = sp.diff(ph, r) / r
        res = sp.simplify(ph.diff(t, 2) - ph.diff(r, 2) - (N - 1) / r * ph.diff(r))
        check(f"N = {N}: (1/r d/dr)^{m} [(f(t+r) - f(t-r))/r] solves the radial wave equation (sympy)", res == 0, f"residual {sp.simplify(res)}" if res != 0 else "")
        if MUT == "dim": continue
        fj = sp.symbols(f"f0:{2 * m + 4}"); P = sum(fj[j] * ((r ** j) - (-r) ** j) / sp.factorial(j) for j in range(2 * m + 4)) / r      # Taylor of the bracket at fixed t
        ph = sp.expand(P)
        for _ in range(m): ph = sp.expand(sp.diff(ph, r) / r)
        v0 = ph.subs(r, 0); want = 2 ** (m + 1) * sp.factorial(m) / sp.factorial(2 * m + 1) * fj[2 * m + 1]
        check(f"N = {N}: phi(t, 0) = 2^(m+1) m!/(2m+1)! f^({2 * m + 1})(t)", sp.simplify(v0 - want) == 0)
        h = sp.symbols("h", positive=True); q = (h ** sg / (1 + h))
        for _ in range(m): q = sp.diff(q, h) / (1 + h)                                       # r = 1 + h; the data's bracket (r - 1)^sigma / r
        lead = sp.simplify(sp.limit(sp.simplify(q / h ** (sg - m)), h, 0)); want_c = sp.prod([sg - i for i in range(m)]) if m else 1
        check(f"N = {N}: data with (r - 1)^sigma have the exponent sigma - {m} at r = 1 (leading coefficient sigma(sigma-1)...)", sp.simplify(lead - want_c) == 0, f"{lead}")
        say(f"      exponent at the center: sigma - {2 * m + 1}; data: sigma - {m}; loss {m + 1} = (N - 1)/2 derivatives")


# ---- all -------------------------------------------------------------------------------------------------------------------------------

def write_csv(path, rows):
    keys = list(rows[0]); new = not os.path.exists(path) or True
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, keys); w.writeheader(); [w.writerow(r) for r in rows]
    say("wrote", path)


def cmd_all(sdir, out):
    me = os.path.abspath(__file__); rows = []; disc = []; Ds = (200, 1000, 2002, 10000)
    cmd_transport(os.path.join(sdir, "st_17_46_2002.npz")); cmd_lemma(); cmd_center()
    for D in Ds:
        p = os.path.join(sdir, f"st_17_46_{D}.npz"); rows.append(cmd_cone(p)); disc += cmd_disc(p)
    os.makedirs(out, exist_ok=True); write_csv(os.path.join(out, "mode_smooth.csv"), rows); write_csv(os.path.join(out, "mode_smooth_disc.csv"), disc)
    st2 = os.path.join(sdir, "st_17_46_2002.npz")
    ctl = [(["transport", st2, "--mutate=sign"], 1), (["cone", os.path.join(sdir, "st_17_46_1000.npz"), "--mutate=slope"], 1), (["disc", st2, "--mutate=small"], 1),
           (["lemma", "--mutate=smallk"], 1), (["center", "--mutate=dim"], 1), (["lemma", "--mutate=nodense"], 1), (["lemma"], 0)]
    for a, want in ctl:
        got = subprocess.run([sys.executable, me] + a, capture_output=True, text=True).returncode
        check(f"control {' '.join(os.path.basename(x) for x in a)}: exit {got}, wanted {want}", got == want)
    return 1 if BAD else 0


def main():
    cmd = ARGS[0]
    if cmd == "transport": cmd_transport(ARGS[1] if len(ARGS) > 1 else None)
    elif cmd == "cone":
        rows = [cmd_cone(p) for p in ARGS[1:]]
        if "out" in KW: write_csv(KW["out"], rows)
    elif cmd == "disc": [cmd_disc(p) for p in ARGS[1:]]
    elif cmd == "lemma": cmd_lemma()
    elif cmd == "center": cmd_center()
    elif cmd == "all": return cmd_all(ARGS[1], KW["out"])
    return 1 if BAD else 0


if __name__ == "__main__": sys.exit(main())
