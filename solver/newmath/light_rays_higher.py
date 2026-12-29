#!/usr/bin/env python3
"""light_rays_higher.py: do the echoing solutions 2, 3 and 4 have light rings, and at which D do they appear? (#1335; notes/LIGHT_RAYS_HIGHER.md)

The states of solutions 2 to 4 are in the gauge of Reiterer and Trubowitz (.rts files of solver/rt/rt_shoot.py): t, xi with u^s = -(1 + s xi) e^(-mu t) the two null
coordinates, and the fields omega_i of Ecker, Ecker and Grumiller.  With r the areal radius, the metric of solver/rt/gg_to_rt.py (its docstring, e^(-zeta) = rho r / xi) is
    g = e^(-2 zeta) [ d xi^2 / mu^2 - (2 xi / mu) d xi dt - (1 - xi^2) dt^2 ] + r^2 dOmega_n,    rho = mu + xi (omega_1 - omega_2^+ - omega_2^-) / 2.
Null geodesics are conformally invariant, so they are those of the metric over r^2 = (rho / xi)^2 [..] + dOmega_n.  With T = mu t the ray with angular momentum L = 1 is the flow
of h = xi pi + a sqrt(pi^2 / a^2 + 1 / xi^2) with a = alpha = rho / mu: the Hamiltonian of light_rays.py with c = alpha / a = 1, the shift term on, and period 2 pi mu in T for half an
echo (t -> t + 2 pi is tau -> tau + Delta / 2).  So the rays of solution k need no map to the polar time and radius of the other gauge.  The turns around the center, the multipliers of the
return map and the existence of a closed ray do not depend on the gauge; the place x of a ring does (here xi).

    light_rays_higher.py inputs STATE.rts ... [--out=CSV] [--mutate=D|delta]    period and D of each state against the best stored row of hp/data/solutions_all_D.csv
    light_rays_higher.py sample STATE.rts ... --out=DIR [--Nq=160]        rho on Chebyshev nodes in xi^2 and on the t points of the state, as `light_rays.py sample` writes (F (5, Nq + 1, 2 M): rows 2
                                                                          and 3 are a = alpha = rho / mu and c = 1; 0, 1, 4 are zero), with rho_xi from the equations of the solver as a check
    light_rays_higher.py rings SAMPLE.npz ... --out=CSV [--mutate=x]      the closed rays over a half echo by Newton (light_rays.py's newton_scan on these samples)
    light_rays_higher.py selftest SAMPLE.npz ... [--mutate=x]              solution 1 samples against the stored rings of light_rays_rings.csv (found in the other gauge); --mutate=x must exit 1
    light_rays_higher.py samplelog STATE.npz ... --out=DIR [--Nq=160] [--over=2] [--cache=DIR]   a state of the log-radius solver (one block or Chebyshev pieces, solver/inner_conv/
                                                                          log_colloc.py, log_chain.py) in the same frame; the columns are 2 G over for G lines.  Below D = 6 use --Nq=640
    light_rays_higher.py polish SAMPLE.npz [--out=CSV] [--mutate=step]    the most turns of a ray, refined by Nelder-Mead from the best ray of `light_rays_check.py turns` at 200, 400 and
                                                                          800 steps; exit 1 when the three differ by more than 2e-4 (--mutate=step uses 25, 50 and 100 steps, which must exit 1)
    light_rays_higher.py interp S1.rts S2.rts S3.rts --D=D --out=START.rts   the quadratic in D through three states, a start for `rtshoot newton`
    light_rays_higher.py merge CHUNK.csv ... --out=light_rays_higher_rings.csv   the rings CSVs of several scans, a ring found twice kept once
    light_rays_higher.py mergeturns CHUNK.csv ... --out=light_rays_higher_turns.csv   the CSVs of `light_rays_check.py turns` with a solution column; the same with the CSVs of
                                                                          `caught` and --out=light_rays_higher_caught.csv
    light_rays_higher.py table CSV [--out=light_rays_higher.csv] [--mutate=flip]   the D interval where a pair appears, from rings CSVs

SAMPLE.npz are the files of `sample`.  `light_rays_check.py turns|caught|rings` runs unchanged on them (it reads only rows 2 and 3, a and alpha = a c).  Float64 only; no 80-bit
longdouble.  Needs numpy, scipy.  Exit 1 when a check fails; `--mutate=` makes the check of its command fail.
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "rt"))
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
XCONE = 0.95
BAR_DELTA = 1e-5


def load_rays():
    """light_rays.py parses sys.argv when imported: give it none"""
    keep = sys.argv; sys.argv = sys.argv[:1]
    sys.path.insert(0, HERE)
    try:
        import light_rays as L
    finally:
        sys.argv = keep
    return L


FAILS = []


def check(name, ok, detail):
    print(("PASS " if ok else "FAIL ") + f"{name}: {detail}", flush=True)
    if not ok:
        FAILS.append(name)


def finish():
    print("FAILED: " + ", ".join(FAILS) if FAILS else "all checks passed")
    sys.exit(1 if FAILS else 0)


# ---------------------------------------------------------------------------------------------- the states
def best_row(solution, D, rows):
    """the rows of solutions_all_D.csv for this solution within 1e-9 of D, and the one flagged best (best = 1)"""
    m = [r for r in rows if r["solution"] == str(solution) and abs(float(r["D"]) - D) < 1e-9]
    return m, [r for r in m if r["best"] == "1"]


def cmd_inputs():
    """period and D of each state against hp/data/solutions_all_D.csv.  The solution number is read from the folder's name (s2rt, s3rt, s4rt) or given as --solution=.  Passes when a row of that
    solution at the same D (1e-9) exists, it is the best stored one, and its Delta agrees to 1e-5 (relative; the states are M 64 to 96, which the stored rows, solved at higher M, beat by 1e-8 to 1e-6)"""
    from rt_shoot import read
    rows = list(csv.DictReader(open(os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv"))))
    out = []
    for f in ARGS[1:]:
        h, z = read(f)
        s = z.sum(axis=0); M = h["M"]; mu = float(s[-1]); Delta = 4 * np.pi * mu + 2 * np.pi * s[M:2 * M].mean(); D = float(h["D"]) + float(h.get("D_lo", 0.0))
        sol = int(KW.get("solution") or [c for c in os.path.dirname(os.path.abspath(f)).split(os.sep)[-1] if c.isdigit()][0])
        if MUT == "D": D += 1e-6
        if MUT == "delta": Delta *= 1 + 1e-4
        m, b = best_row(sol, D, rows)
        ref = float(b[0]["Delta"]) if b else float("nan"); rel = abs(Delta - ref) / ref if b else float("nan")
        ok = bool(b) and rel < BAR_DELTA
        out.append([os.path.basename(f), sol, f"{D!r}", h["M"], len(h["nodes"]), f"{Delta:.15g}", f"{ref:.15g}" if b else "", f"{rel:.1e}" if b else "", b[0]["method"] if b else "", b[0]["error"] if b else "", "yes" if ok else "no"])
        check(f"{os.path.basename(f)}", ok, f"solution {sol} D {D:.10g} M {h['M']}: Delta {Delta:.12f}; best stored row {'Delta %.12f (%s, err %s), relative %.1e' % (ref, b[0]['method'], b[0]['error'], rel) if b else 'none at this D'}")
    if "out" in KW:
        with open(KW["out"], "w", newline="") as hh:
            w = csv.writer(hh, lineterminator="\n"); w.writerow(["state", "solution", "D", "M", "nodes", "Delta_state", "Delta_best_row", "relative", "method", "row_error", "agrees"]); w.writerows(out)
    finish()


# ---------------------------------------------------------------------------------------------- the sampler
def rts_rho(path, Nq, rtol=1e-13):
    """rho(t_j, xi_i) on the t points of the state (j = 0..M-1) and the Chebyshev nodes xi_i^2 = (1 - cos(pi i / Nq)) / 2, with xi-derivative rho_xi from the solver's own right-hand side.
    The solution at a node comes from the series at the center (below the first node of the state), from the series at the light cone (above the last), and from DOP853 between nodes."""
    from rt_shoot_check import Eqs, unpack
    from scipy.integrate import solve_ivp
    D, mu, M, nodes, cen, st, cone = unpack(path)
    q = Eqs(D, mu, M)
    xc = max(nodes[-1], XCONE)
    yc, fc = q.centre(cen, nodes[0])
    ye, fe = q.cone(cone, xc)
    xi = np.sqrt((1 - np.cos(np.pi * np.arange(Nq + 1) / Nq)) / 2)
    pv = np.polynomial.polynomial.polyval
    nodes = list(nodes); st = list(st)
    if xc > nodes[-1]:
        nodes.append(xc); st.append(None)
    sol, start = [], st[0]
    for k in range(len(nodes) - 1):
        s = solve_ivp(q.rhs, (nodes[k], nodes[k + 1]), (st[k] if st[k] is not None else start).ravel(), method="DOP853", rtol=rtol, atol=rtol, dense_output=True)
        sol.append(s); start = s.y[:, -1].reshape(7, M)
    join = float(np.abs(start - ye).max())
    Y = np.zeros((Nq + 1, 7, M)); dY = np.full((Nq + 1, 7, M), np.nan)
    for i, x in enumerate(xi):
        if x <= nodes[0]:
            Y[i] = np.array([pv(x, fc[j, :, 0]) for j in range(7)])
        elif x >= xc:
            Y[i] = np.array([pv(1 - x, fe[j, :-1, 0]) for j in range(7)])
        else:
            k = max(j for j in range(len(nodes) - 1) if nodes[j] <= x)
            Y[i] = sol[k].sol(x).reshape(7, M)
        if 0.02 <= x <= 0.98:
            dY[i] = q.rhs(x, Y[i].ravel()).reshape(7, M)
    rho = mu + xi[:, None] * (Y[:, 0] - Y[:, 1] - Y[:, 2]) / 2
    rho_x = (Y[:, 0] - Y[:, 1] - Y[:, 2]) / 2 + xi[:, None] * (dY[:, 0] - dY[:, 1] - dY[:, 2]) / 2
    return D, mu, M, xi, rho, rho_x, join


def cmd_sample():
    """light_rays_higher.py sample STATE.rts ... --out=DIR [--Nq=160] [--harm=K]: DIR/NAME_nqNN.npz with F (5, Nq + 1, 2 M), om, n and rho_x (Nq + 1, M), nan outside xi 0.02..0.98.  One period of the state is
    2 pi in t and 2 pi mu in T, and F holds two of them (a full echo): om = 1 / (2 mu), so that Delta = 2 pi / om = 4 pi mu is two periods of the metric.  --harm=K drops the harmonics of t above K from rho and rho_x (the file name gets `_hK`)"""
    nq = int(KW.get("Nq", 160)); os.makedirs(KW["out"], exist_ok=True)
    for f in ARGS[1:]:
        D, mu, M, xi, rho, rho_x, join = rts_rho(f, nq)
        if "harm" in KW:
            def cut(v):
                g = np.fft.rfft(v, axis=1); g[:, int(KW["harm"]) + 1:] = 0; return np.fft.irfft(g, M, axis=1)
            rho, rho_x = cut(rho), cut(rho_x)
        F = np.zeros((5, nq + 1, 2 * M)); F[2] = np.tile(rho / mu, 2); F[3] = 1.0
        o = os.path.join(KW["out"], f"{os.path.basename(f)[:-4]}{'_h' + KW['harm'] if 'harm' in KW else ''}_nq{nq}.npz")
        np.savez(o, F=F, om=1 / (2 * mu), n=D - 2, rho_x=rho_x, mu=mu, gauge="rt")
        print(o, f"D {D:g} M {M} mu {mu:.9g} rho/mu in {rho.min() / mu:.4f} .. {rho.max() / mu:.4f}, series and integration meet within {join:.1e}", flush=True)


def load_check():
    """light_rays_check.py parses sys.argv when imported"""
    keep = sys.argv; sys.argv = sys.argv[:1]
    sys.path.insert(0, HERE)
    try:
        import light_rays_check as K
    finally:
        sys.argv = keep
    return K


def cmd_polish():
    """light_rays_higher.py polish SAMPLE.npz ... [--out=CSV] [--mutate=step]: the most turns of a ray, to 1e-4.  light_rays_check.py's `turns` takes the best ray of a grid zoomed in seven times and
    reports it at the steps of its levels, which moves by 1e-3 from level to level; here that ray is the start of Nelder-Mead on (log aim, phase) at 200 and then at 400 steps per half echo, from the
    ray's aim and phase, and the value at 800 steps is the answer (the three must agree within 2e-4: the step has converged).  --mutate=step uses 25, 50 and 100 steps, and the
    check of the three must exit 1"""
    from scipy.optimize import minimize
    K = load_check(); rows = []; bad = False; S3 = (25, 50, 100) if MUT == "step" else (200, 400, 800)
    for f in ARGS[1:]:
        b = K.state(f); name = os.path.basename(f)[:-4]
        row = K.most_turns(f)[1]; aim0, ph0 = float(row[-2]), float(row[-1]); x0 = 0.995
        def val(v, steps):
            q, ph = v; aim = np.exp(q)
            if not (1e-6 <= aim <= np.pi / 2):
                return 0.0
            return float(K.turns(b, np.array([x0]), np.array([np.pi - aim]), np.array([ph * 2 * b["T"]]), steps)[0])
        v = np.array([np.log(aim0), ph0])
        for st in S3[:2]:
            v = minimize(lambda w: -val(w, st), v, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-10, maxiter=400)).x
        vals = [val(v, st) for st in S3]; spread = max(vals) - min(vals); ans = vals[2]
        ok = spread < 2e-4; bad |= not ok
        print(f"{'ok  ' if ok else 'FAIL'} {name}: most turns {ans:.5f} at aim {np.exp(v[0]):.3e} phase {v[1] % 1:.4f}; at {S3[0]}, {S3[1]}, {S3[2]} steps {vals[0]:.5f} {vals[1]:.5f} {vals[2]:.5f}, spread {spread:.1e} (bar 2e-4)", flush=True)
        rows.append([name, f"{b['D']:g}", f"{ans:.6f}", f"{vals[0]:.6f}", f"{vals[1]:.6f}", f"{vals[2]:.6f}", f"{np.exp(v[0]):.6e}", f"{v[1] % 1:.5f}"])
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["state", "D", "most_turns", "steps_200", "steps_400", "steps_800", "aim_rad", "phase"]); w.writerows(rows)
    sys.exit(1 if bad else 0)


# ---------------------------------------------------------------------------------------------- the log-radius sampler
def log_lines(path, cache=None):
    """D, n, w, the cone's x_h(theta_g), and E, c, u on the G lines of an npz of log_colloc.py (read with solver/cauchy/ball_slice.py's LogLines, 50 s a state, kept in CACHE/NAME.npz)"""
    c = os.path.join(cache, os.path.basename(path)) if cache else None
    if c and os.path.exists(c):
        z = np.load(c)
        if "degs" in z.files:
            return {k: z[k] for k in z.files}
    keep = sys.argv; sys.argv = sys.argv[:1]
    sys.path[:0] = [os.path.join(HERE, "..", "cauchy"), os.path.join(HERE, "..", "inner_conv")]
    try:
        import log_colloc as LC
        import ball_slice as BS
    finally:
        sys.argv = keep
    orig = LC.load

    def load(p, make=None):
        q = np.load(p)
        if "degrees" in q and "+" in str(q["degrees"]):
            import log_chain as CH
            return orig(p, make=CH.Pieces)
        return orig(p, make=make) if make else orig(p)
    LC.load = load
    try:
        q = np.load(path); D = float(q["D"]); Ln = BS.LogLines(path, D); degs = LC.split(str(q["degrees"]) if "degrees" in q else int(q["N"]))
    finally:
        LC.load = orig
    d = dict(D=D, n=Ln.n, w=Ln.w, xh=Ln.xh, u=Ln.u, E=Ln.E, c=Ln.c, degs=np.array(degs))
    if c:
        os.makedirs(cache, exist_ok=True); np.savez(c, **d)
    return d


def cheb_coef(f):
    """Chebyshev coefficients of the values f[0..N] at y_k = -cos(pi k / N) (increasing, along the last axis), exact interpolation"""
    from scipy.fft import dct
    N = f.shape[-1] - 1; c = dct(f[..., ::-1], type=1, axis=-1) / N; c[..., 0] /= 2; c[..., N] /= 2
    return c


def trig_eval(P, th):
    """sum over the harmonics of period pi of P (..., G) = fft over the lines g (theta_g = pi g / G) at the angles th (J,): (..., J) real, and the derivative in theta"""
    G = P.shape[-1]; k = np.fft.fftfreq(G, 1.0 / G); E = np.exp(2j * np.outer(k, th))
    nyq = np.abs(k) == G // 2
    if G % 2 == 0:
        E[nyq] = np.cos(G * th)[None, :]
    dE = 1j * 2 * k[:, None] * E
    if G % 2 == 0:
        dE[nyq] = -G * np.sin(G * th)[None, :]
    return (P @ E).real, (P @ dE).real


def cmd_samplelog():
    """light_rays_higher.py samplelog STATE.npz ... --out=DIR [--Nq=160] [--over=2] [--cache=DIR] [--mutate=nq]: exit 1 when the slope miss of a sample is not below 0.005 (--mutate=nq takes an eighth of the nodes in x, which must exit 1): the background of a state of log_colloc.py in the frame of light_rays.py (cone at x = 1), as `light_rays.py sample`
    writes it: F (5, Nq + 1, 2 G) with rows 2 and 3 = a and c = alpha / a, om, n, rho_x = d a / d x at the nodes.
    The state's gauge has c = 1 at the center, t the proper time of the central observer, tau = -ln(-t), theta = w tau and x = r e^tau, with the cone at x_h(theta) = sqrt(n h(theta)).  The
    time t' = -x_h e^(-tau) has the cone at r = -t' (a function of t only, so the polar gauge stays); with tau' = -ln(-t') = tau - ln x_h, x' = x / x_h(theta) and
        a'(x', tau') = a(x' x_h, tau),   alpha' = alpha / (x_h - dx_h/dtau),   c' = c / (x_h - dx_h/dtau),   a^2 = 1 + u E / (n - 1),   u = x^2 / n.
    On each line E and c are Chebyshev series in the line's own radial points; they are evaluated at u = x'^2 h(theta_g) (the nodes of the sample in x'), and theta is interpolated by the harmonics of\n    period pi.  tau' is solved for each column by Newton (the map must be monotone: x_h - dx_h/dtau > 0, checked)"""
    from numpy.polynomial import chebyshev as C
    nq = int(KW.get("Nq", 160)) // (8 if MUT == "nq" else 1); os.makedirs(KW["out"], exist_ok=True); bad = False
    for f in ARGS[1:]:
        d = log_lines(f, KW.get("cache")); n, w, xh, u, E, c = (d[k] for k in ("n", "w", "xh", "u", "E", "c")); G, N1 = u.shape; n = float(n); w = float(w); h = xh ** 2 / n
        degs = [int(v) for v in d["degs"]]; assert sum(degs) + 1 == N1, "the pieces do not add up to the nodes"; org = np.cumsum([0] + degs[:-1])
        assert (u[:, -1] >= h * (1 + 1e-12)).all(), f"a line ends before its cone (u_end {u[:, -1].min():.4g}, h {h.max():.4g})"
        xs = np.sqrt((1 - np.cos(np.pi * np.arange(nq + 1) / nq)) / 2); Ex, Cx, dEx = (np.zeros((nq + 1, G)) for _ in range(3))
        pc = []
        for o, k in zip(org, degs):
            sl = slice(o, o + k + 1); pc.append((o, k, -np.cos(np.pi * np.arange(k + 1) / k), cheb_coef(u[:, sl]), cheb_coef(E[:, sl]), cheb_coef(c[:, sl])))
        for g in range(G):
            ut = xs ** 2 * h[g]; j = np.clip(np.searchsorted(u[g, org], ut, side="right") - 1, 0, len(degs) - 1)
            for q, (o, k, yk, cu, cE, cC) in enumerate(pc):
                m = j == q
                if not m.any():
                    continue
                y = np.interp(ut[m], u[g, o:o + k + 1], yk); du = C.chebder(cu[g])
                for _ in range(8):
                    y = np.clip(y - (C.chebval(y, cu[g]) - ut[m]) / C.chebval(y, du), -1, 1)
                assert np.abs(C.chebval(y, cu[g]) - ut[m]).max() < 1e-13 * max(1.0, ut.max()), f"line {g}, piece {q}: the radial map is not inverted"
                Ex[m, g], Cx[m, g] = C.chebval(y, cE[g]), C.chebval(y, cC[g]); dEx[m, g] = C.chebval(y, C.chebder(cE[g])) / C.chebval(y, du) * 2 * xs[m] * h[g]
        PE, PC, PD, PX = (np.fft.fft(v, axis=-1) / G for v in (Ex, Cx, dEx, xh[None, :]))
        over = int(KW.get("over", 2)); th_hp = np.pi * np.arange(G * over) / (G * over); th = th_hp.copy()
        for _ in range(60):
            xv, dxv = (v[0] for v in trig_eval(PX, th)); r = th - w * np.log(xv) - th_hp; th = th - r / (1 - w * dxv / xv)
            if np.abs(r).max() < 1e-14:
                break
        xv, dxv = (v[0] for v in trig_eval(PX, th)); den = xv - w * dxv
        assert den.min() > 0.05 * xv.min(), f"time map not monotone: x_h - dx_h/dtau down to {den.min():.3g}"
        Ev, Cv, dEv = (trig_eval(P, th)[0] for P in (PE, PC, PD)); hv = xv ** 2 / n
        uu = xs[:, None] ** 2 * hv[None, :]; a = np.sqrt(1 + uu * Ev / (n - 1))
        a_x = (2 * xs[:, None] * hv[None, :] * Ev + uu * dEv) / (n - 1) / (2 * a)
        F = np.zeros((5, nq + 1, 2 * G * over)); F[2] = np.tile(a, 2); F[3] = np.tile(Cv / den[None, :], 2)
        o = os.path.join(KW["out"], f"{os.path.basename(f)[:-4]}_nq{nq}{'_o%d' % over if over > 1 else ''}.npz")
        np.savez(o, F=F, om=w, n=n, rho_x=np.tile(a_x, 2), gauge="log", D=n + 2, mu=0.0, den_min=den.min(), xh_min=xv.min(), xh_max=xv.max())
        print(o, f"D {n + 2:g} G {G} w {w:.9g} Delta {2 * np.pi / w:.9g} x_h {xv.min():.3f}..{xv.max():.3f} x_h - dx_h/dtau >= {den.min():.3f} a in {a.min():.4f}..{a.max():.4f}", flush=True)
        L = load_rays(); z = np.load(o); miss = slope_miss(L.State(o), z); bad |= not miss < BAR_MISS
        print(f"{'ok  ' if miss < BAR_MISS else 'FAIL'} slope miss {miss:.2e} (bar {BAR_MISS})", flush=True)
    sys.exit(1 if bad else 0)


# ---------------------------------------------------------------------------------------------- the rays
def rt_state_class(L):
    class RTState(L.State):
        """a = alpha = rho / mu, c = 1 (so c_x = 0), with the Chebyshev and Fourier coefficients of State; T = mu t, period 2 pi mu for a half echo"""
        def eval(s, tau, x):
            C = s.C; x = np.clip(np.asarray(x, float), 0.5 * s.XLO, 1.0); a_ = s.coef(tau)[0]; u = 1 - 2 * x ** 2
            dq = lambda c: -2 * C.chebder(c)
            a = C.chebval(u, a_); aq = C.chebval(u, dq(a_)); aqq = C.chebval(u, dq(dq(a_)))
            ax = 2 * x * aq; axx = 2 * aq + 4 * x ** 2 * aqq
            return a, ax, axx, a, ax, axx
    return RTState


def slope_miss(b, z):
    """worst relative miss of the interpolant's d rho / d xi (d a / d x of a log sample) against the solver's own, at the nodes xi from 0.02 to 0.98 and the t points of the state"""
    F = z["F"]; m, N = F.shape[1], F.shape[2] // 2; xi = np.sqrt((1 - np.cos(np.pi * np.arange(m) / (m - 1))) / 2); sel = (xi > 0.02) & (xi < 0.98); worst = 0.0
    for j in range(0, N, max(1, N // 12)):
        log = str(z["gauge"]) == "log"; mu = 1.0 if log else float(z["mu"])
        ax = b.eval(j * b.Delta / 2 / N if log else j * 2 * np.pi * mu / N, xi[sel])[1]; ref = z["rho_x"][sel, j] / mu
        worst = max(worst, float((np.abs(ax - ref) / (np.abs(ref) + 1e-3)).max()))
    return worst


def cmd_rings():
    """light_rays_higher.py rings SAMPLE.npz ... --out=CSV [--mult=1] [--nsteps=200] [--mutate=x]: every ray that comes back to the same xi and direction after --mult half echoes, found by Newton from
    a grid of 26 xi and 21 direction starts, as light_rays.py rings does.  --mutate=x scales xi in the sample by 1.01: a ring must then change by more than 1 % in turns or trace (see `selftest`)"""
    L = load_rays(); S = rt_state_class(L); mult, rows, sol = int(KW.get("mult", 1)), [], KW.get("solution", "")
    for f in ARGS[1:]:
        found, miss, resid = found_rings(f, S, L, mult, int(KW.get("nsteps", 200))); name = os.path.basename(f)[:-4]; D = float(np.load(f)["n"]) + 2
        print(f"{name}: {len(found)} closed rays, best residual of the other starts {resid:.1e}, slope miss {miss:.1e}", *(f"\n    xi {o[0]:.6f} turns {o[2]:.4f} trace {o[3]:+.4f} {'stable' if abs(o[3]) < 2 else 'unstable'}" for o in found), flush=True)
        rows += [[sol, name, f"{D:.6g}", mult, *(f"{v:.9g}" for v in o), "stable" if abs(o[3]) < 2 else "unstable", f"{miss:.1e}"] for o in found] or [[sol, name, f"{D:.6g}", mult, "", "", "", "", "", "none", f"{miss:.1e}"]]
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["solution", "state", "D", "half_echoes", "x", "y", "turns", "trace", "det", "kind", "slope_miss"]); w.writerows(rows)


def found_rings(f, S, L, mult=1, nsteps=200):
    """(x, y, turns, trace, det, slope_miss) of the closed rays of one sample, sorted by xi"""
    z = np.load(f); b = (L.State if str(z["gauge"]) == "log" else S)(f); found = []
    if MUT == "x":
        b0 = b.eval
        b.eval = lambda tau, x: b0(tau, np.asarray(x, float) * 1.01)
    zz, Phi, ang, nr = L.newton_scan(b, 0.0, b.Delta / 2, np.geomspace(0.004, 0.9, int(KW.get("gx", 26))), np.linspace(-0.96, 0.96, int(KW.get("gy", 21))), nsteps=nsteps, xlim=(b.XLO, 1.0), mult=mult, iters=30)
    for j in np.flatnonzero(nr < 1e-9):
        if all(abs(zz[0, j] - o[0]) > 1e-5 or abs(zz[1, j] - o[1]) > 1e-4 for o in found):
            P = Phi[:, :, j]; found.append((zz[0, j], zz[1, j], abs(ang[j]) / 2 / np.pi, P[0, 0] + P[1, 1], P[0, 0] * P[1, 1] - P[0, 1] * P[1, 0]))
    return sorted(found), slope_miss(b, z), float(nr[nr >= 1e-9].min()) if (nr >= 1e-9).any() else 0.0


def cmd_selftest():
    """light_rays_higher.py selftest SAMPLE.npz ... [--mutate=x]: the samples of solution 1 (D 3.2, 3.3, 3.5 here) give the rings that light_rays_rings.csv stores for the same D, which were found
    in the polar gauge of light_rays.py: the same number of rings and kinds, turns within 1 %, trace within 1 % + 0.02, slope miss below 0.005.  --mutate=x moves xi by 1 % and must exit 1"""
    L = load_rays(); S = rt_state_class(L); stored = list(csv.DictReader(open(os.path.join(HERE, "light_rays_rings.csv"))))
    for f in ARGS[1:]:
        found, miss, _ = found_rings(f, S, L); D = float(np.load(f)["n"]) + 2
        names = sorted({r["state"] for r in stored if abs(float(r["D"]) - D) < 1e-9 and r["half_echoes"] == "1"}, key=lambda n: int(n.rsplit("nq", 1)[1]))
        ref = [r for r in stored if r["state"] == names[-1] and r["x"]] if names else []
        ok = len(found) == len(ref) and miss < 0.005
        for o, r in zip(found, ref):
            ok &= abs(o[2] / float(r["turns"]) - 1) < 0.01 and abs(o[3] - float(r["trace"])) < 0.01 * abs(float(r["trace"])) + 0.02
        check(os.path.basename(f), ok, f"D {D:g}: {len(found)} rings against {len(ref)} stored ({names[-1] if names else 'no state'}); turns " + ", ".join(f"{o[2]:.4f} / {r['turns'][:6]}" for o, r in zip(found, ref)) + "; trace " + ", ".join(f"{o[3]:+.3f} / {float(r['trace']):+.3f}" for o, r in zip(found, ref)) + f"; slope miss {miss:.1e}")
    finish()


# ---------------------------------------------------------------------------------------------- the table
RINGS_COLS = ["solution", "state", "D", "half_echoes", "x", "y", "turns", "trace", "det", "kind", "slope_miss"]
BAR_MISS = 0.005


def cmd_merge():
    """light_rays_higher.py merge CHUNK.csv ... --out=light_rays_higher_rings.csv: the CSVs of `rings`, one or more scans per state, sorted by solution and D.  A ring found by two scans
    (same xi to 1e-5 and y to 1e-4) is kept once, and a state's empty row is dropped when any scan of it found a ring"""
    rows = []
    for f in ARGS[1:]:
        rows += list(csv.DictReader(open(f)))
    keep = []
    for r in rows:
        if r["x"] and any(o["state"] == r["state"] and o["x"] and abs(float(o["x"]) - float(r["x"])) < 1e-5 and abs(float(o["y"]) - float(r["y"])) < 1e-4 for o in keep):
            continue
        keep.append(r)
    has = {r["state"] for r in keep if r["x"]}; seen = set(); rows = []
    for r in keep:
        if not r["x"] and (r["state"] in has or r["state"] in seen):
            continue
        seen.add(r["state"]) if not r["x"] else None; rows.append(r)
    rows.sort(key=lambda r: (int(r["solution"]), float(r["D"]), r["state"], r["kind"], float(r["x"] or 0)))
    with open(KW["out"], "w", newline="") as h:
        w = csv.DictWriter(h, RINGS_COLS, lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} rows of {len({r['state'] for r in rows})} states in {KW['out']}")


def cmd_mergeturns():
    """light_rays_higher.py mergeturns CHUNK.csv ... --out=light_rays_higher_turns.csv: the CSVs of `light_rays_check.py turns` of the samples named sK_..., with a solution column K in front"""
    rows = []
    for f in ARGS[1:]:
        for r in csv.DictReader(open(f)):
            rows.append({"solution": r["state"][1], **r})
    rows = [r for r in rows if r["state"] not in ("flat", "ring")]; rows.sort(key=lambda r: (int(r["solution"]), float(r["D"])))
    with open(KW["out"], "w", newline="") as h:
        w = csv.DictWriter(h, list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} rows in {KW['out']}")


def cmd_interp():
    """light_rays_higher.py interp S1.rts S2.rts S3.rts --D=D --out=START.rts: the state at D by the quadratic through three states of the same M and nodes, every number of
    the state in the parameter D.  It is a start for `rtshoot newton`, not a solution; --mutate=D moves the target D by 0.01 (its start then misses the solve's Delta by more)"""
    sys.path.insert(0, os.path.join(HERE, "..", "rt")); import rt_shoot as R
    st = [R.read(f) for f in ARGS[1:]]; Ds = [h["D"] + h["D_lo"] for h, _ in st]; D = float(KW["D"]) + (0.01 if MUT == "D" else 0.0)
    assert all(h["M"] == st[0][0]["M"] and h["nodes"] == st[0][0]["nodes"] and z.shape == st[0][1].shape for h, z in st), "states differ in M or nodes"
    w = [np.prod([(D - Ds[j]) / (Ds[i] - Ds[j]) for j in range(3) if j != i]) for i in range(3)]
    z = sum(wi * zi for wi, (_, zi) in zip(w, st))
    R.write(KW["out"], float(KW["D"]), st[0][0]["M"], st[0][0]["nodes"], list(z))
    print(f"{KW['out']}: D {KW['D']} from D {Ds}, weights {[round(float(v), 4) for v in w]}")


def onsets(rows, flip=False):
    """{solution: (largest scanned D with a ring, the next scanned D above it, scanned D below it with no ring, all scanned D)} from the rows of rings.  Rows from a state whose slope
    miss is not under the bar count as no state.  flip reverses which D have a ring (the control of `table`)"""
    out = {}
    for sol in sorted({int(r["solution"]) for r in rows}):
        by = {}
        for r in rows:
            if int(r["solution"]) == sol and float(r["slope_miss"]) < BAR_MISS:
                by.setdefault(float(r["D"]), []).append(r)
        Ds = sorted(by); ring = {D: bool(any(r["x"] for r in by[D])) != flip for D in Ds}
        top = max((D for D in Ds if ring[D]), default=None)
        out[sol] = (top, min((D for D in Ds if top is not None and D > top), default=None), [D for D in Ds if top is not None and D < top and not ring[D]], Ds)
    return out


def x_cone(sol, D):
    """x of solver/newmath/cone_law_J.csv at D for this solution: linear in D between its two nearest rows (None outside its range)"""
    r = sorted((float(a["D"]), float(a["x"])) for a in csv.DictReader(open(os.path.join(HERE, "cone_law_J.csv"))) if a["solution"] == str(sol) and a["D"] != "inf")
    lo = [a for a in r if a[0] <= D]; hi = [a for a in r if a[0] >= D]
    if not lo or not hi:
        return None
    (d0, x0), (d1, x1) = lo[-1], hi[0]
    return x0 if d1 == d0 else x0 + (x1 - x0) * (D - d0) / (d1 - d0)


def cmd_table():
    """light_rays_higher.py table RINGS.csv [--out=light_rays_higher.csv] [--mutate=flip]: for each solution the interval in which rings stop: the largest scanned D with a ring and the next one above
    it with none, k / (D - 2) at both ends, x_cone (cone_law_J.csv) at both ends, and the scanned D below the top with no ring found (`holes`: a scan misses rings, so these are not proofs of none).
    A solution with no ring at any scanned D gets the lowest scanned D as the end with none.  Fails when a solution's top ring has no scanned D above it.  --mutate=flip reverses which D have a ring and must fail"""
    rows = list(csv.DictReader(open(ARGS[1]))); res = onsets(rows, flip=MUT == "flip"); out = []
    for sol, (top, above, holes, Ds) in res.items():
        ok = top is None or above is not None
        xs = [x_cone(sol, D) if D is not None else None for D in (top, above if top is not None else Ds[0])] if ok else [None, None]
        check(f"solution {sol}", ok, f"scanned D {Ds[0]:g} to {Ds[-1]:g}: last ring at D {top if top is None else format(top, 'g')}, none from D {above if above is None else format(above, 'g')}; {len(holes)} holes below")
        if ok:
            lo = above if top is not None else Ds[0]
            out.append([sol, "" if top is None else f"{top:g}", f"{lo:g}", "" if top is None else f"{sol / (top - 2):.4f}", f"{sol / (lo - 2):.4f}", *("" if v is None else f"{v:.4f}" for v in xs), " ".join(f"{d:g}" for d in holes)])
    if "out" in KW and not FAILS:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["solution", "D_ring", "D_none", "k_over_n_ring", "k_over_n_none", "x_cone_ring", "x_cone_none", "holes"]); w.writerows(out)
    finish()


if __name__ == "__main__":
    if not ARGS:
        sys.exit(__doc__)
    {"inputs": cmd_inputs, "sample": cmd_sample, "rings": cmd_rings, "selftest": cmd_selftest, "merge": cmd_merge, "samplelog": cmd_samplelog, "polish": cmd_polish, "interp": cmd_interp, "mergeturns": cmd_mergeturns, "table": cmd_table}.get(ARGS[0], lambda: sys.exit(__doc__))()
