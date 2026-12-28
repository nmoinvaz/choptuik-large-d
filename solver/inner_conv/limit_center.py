#!/usr/bin/env python3
"""limit_center.py: the first correction of the echoing wave's center, and what it does to the period law (#1326, notes/LIMIT_CURVE_CENTER.md).

n = D - 2, e = 1/n, omega = 2 pi/Delta, nu = omega^2/n, eps = 1/omega, S = omega^2 u/2, T = S d/dS, hats: Y = omega y, Z = omega^2 z, E = omega^2 ee.  The exact center equations of series_state_check.py are

    (1 + nu eps^2 (2T+1)) (c z) = y_th + eps (2T+1) y,        (c y)_S = z_th + eps (2T+2) z,
    (1 + e1 (2T+2)) ee = p + 2 S e1 ee (p - ee),  p = (y^2 + 2 nu eps^2 S z^2)/2,  e1 = nu eps^2/(1 - nu eps^2),     c_S = c ee.

The S-derivatives on the right are replaced, order by order in eps, by the equations themselves (`derive`), which gives an explicit pair y_S = P0 + eps P1 + eps^2 P2, c_S = Q0 + eps^2 Q2 in
y, c and their theta-derivatives, with P0 = (y_th/c)_th/c - y^3/2 (curve shortening) and Q0 = c y^2/2.  Terms of group A (the "1" and "2" of (2T+1), (2T+2)) are in P1, P2; terms of group B
(e, e1: the powers of nu) in P2 and Q2 only.  `hier` integrates the hierarchy y = y0 + eps y1 + eps^2 y2 (the same for c) from the closed-form data at S = 0 (limit_curve's center, a pendulum
phi'' = -B sinh 2 phi) and gives r(S) = (C^2 - closed)/(closed - 1) = eps^2 (a(S) + nu b(S)) with C = <c>.  The data at S = 0 is the closed form of theta_0 with <y^2> = G'(theta_0): nothing in it is fitted.
The hierarchy is formal for S >= 0 and not used for S < 0 (the zigzag at S = -S_0 is where the expansion fails).

    limit_center.py derive [--write]               rebuild the generated block with sympy and compare it with the one in this file
    limit_center.py check [--mutate=NAME] STATE... audits (STATE: text states of the series solver, see the note for where they are); NAME = p1, p2, nu, A, B each exit 1; derive --mutate=dA|dB exit 1
    limit_center.py hier --csv=OUT [--theta0=a,b,..] [--smax=8]   a(S), b(S) as C0^2 and 2 C0 C2 for nu = 0 and 1 (about 15 minutes per theta_0 on one core; run in parts)
    limit_center.py hier --merge=OUT PART...       the parts into one table
    limit_center.py compare [--csv=OUT] STATE...   each state's C^2 against the hierarchy, S = 0.02 to 3
    limit_center.py zigzag [--csv=OUT] STATE...    the state's C^2 against the closed form for S < 0
    limit_center.py law table|leftover|gaps|delta|measured|start|forecasts3 [--csv=OUT] [--tail] [STATE...]   the period law with the center's terms, beside limit_next.py's; --tail adds limit_left.py's tail term

Data in data/, made by (P1, P2, P3 are the parts):
    limit_center_hier.csv       hier --theta0=0.008,0.02,0.07 --csv=P1; hier --theta0=0.012,0.03,0.1 --csv=P2; hier --theta0=0.016,0.045,0.15 --csv=P3; hier --theta0=0.25 --csv=P4; hier --merge=data/limit_center_hier.csv P1 P2 P3 P4
    limit_center_compare.csv    compare --csv=data/limit_center_compare.csv STATE...  (solutions 8, 12, 16, 24, 47 at D = infinity; 15, 15, 20 at D 152, 302, 402)
    limit_center_zigzag.csv     zigzag --csv=data/limit_center_zigzag.csv STATE...  (solutions 12, 24, 47 at D = infinity)
    limit_center_table.csv      law table --csv=data/limit_center_table.csv
    limit_center_left.csv       law leftover --csv=data/limit_center_left.csv
    limit_center_delta.csv      law delta --csv=data/limit_center_delta.csv
    limit_center_measured.csv   law measured --csv=data/limit_center_measured.csv STATE...  (the full states of solutions 4, 5, 5, 9, 15, 15, 20, 30 at finite D)
    limit_center_start.csv      law start --csv=data/limit_center_start.csv  (the hierarchy started at S < 0 from the closed form)
    limit_curve_forecast3.csv   law forecasts3 --csv=data/limit_curve_forecast3.csv
Needs scipy and numpy, no long double; `derive` needs sympy (run it under ulimit -v).
"""
import csv
import math
import os
import re
import sys
import time

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import ellipkm1, loggamma

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
MUT = next((a.split("=")[1] for a in sys.argv if a.startswith("--mutate=")), "")

# BEGIN GENERATED (derive --write)
def _pde(S, nu, Y0, Y1, Y2, Y3, Y4, C0, C1, C2, C3):
    x0 = Y0**3
    x1 = C0**(-2)
    x2 = C0**(-3)
    x3 = C1*x2
    x4 = x3*Y1
    x5 = 1/C0
    x6 = Y0**2
    x7 = S*Y1
    x8 = S*Y2
    x9 = 4*C2
    x10 = C0**(-4)
    x11 = C1**2
    x12 = 2*Y0
    x13 = x1*x12
    x14 = Y0**5
    x15 = S*nu
    x16 = x1*Y2
    x17 = C0**(-5)
    x18 = C1*x17
    x19 = S*Y0
    x20 = 2*x15
    x21 = C0**(-6)
    x22 = S**2
    x23 = 20*x22
    x24 = C1*Y3
    x25 = x15*x17
    x26 = C2*Y2
    x27 = C3*Y1
    x28 = 14*x11*x21
    x29 = C0**(-7)
    x30 = x22*x29
    x31 = C1*C2
    x32 = 4*x22
    x33 = C1**3*Y1
    x34 = 30*x15
    x35 = x11*Y2
    x36 = Y1**2
    x37 = x36*Y0
    x38 = 5*x15
    x39 = x38*x6
    x40 = C0**(-8)
    x41 = x22*Y1
    x42 = 424*x22
    x43 = x10*x22
    x44 = C0*x6
    x45 = S*x5
    return (-1/2*x0 + x1*Y2 - x4, x1*(S*C1*x0*x5 + 4*S*x1*Y3 + 14*S*x10*x11*Y1 - C1*x5*Y0 - x2*x7*x9 - 14*x3*x8 - 7*x6*x7 + 3*Y1), -6*S*x0*x1 + C2*x0*x17*x32 + nu*x0 - nu*x16 + nu*x4 - x0*x22*x28 + x1*x14*x32 + x1*x37*x38 - x10*x20*Y4 + 22*x10*x8 + x13 - x14*x15 - 20*x15*x21*x31*Y1 + x16*x39 - x17*x19*x9 + x17*x20*x27 + 100*x18*x41*x6 - 44*x18*x7 + x19*x28 + x21*x23*Y4 - x21*x34*x35 - x23*x27*x29 + 12*x24*x25 - 152*x24*x30 + 8*x25*x26 - 88*x26*x30 + x29*x33*x34 + 240*x31*x40*x41 + x35*x40*x42 - 72*x37*x43 - x39*x4 - 46*x43*x6*Y2 - x33*x42/C0**9), ((1/2)*x44, 0, nu*(S*C0*Y0**4 + C1*x13*x7 - x12*x45*Y2 + x36*x45 - x44))
# END GENERATED

ORD = 3


class Jet:
    """polynomial in eps truncated at eps^2; a has shape (3, ...)"""
    __array_priority__ = 1000

    def __init__(s, a): s.a = a

    def __add__(s, o):
        if isinstance(o, Jet): return Jet(s.a + o.a)
        a = s.a.copy(); a[0] = a[0] + o; return Jet(a)
    __radd__ = __add__
    def __neg__(s): return Jet(-s.a)
    def __sub__(s, o): return s + (-o)
    def __rsub__(s, o): return (-s) + o

    def __mul__(s, o):
        if not isinstance(o, Jet): return Jet(s.a * o)
        out = np.zeros_like(s.a)
        for i in range(ORD):
            for j in range(ORD - i): out[i + j] += s.a[i] * o.a[j]
        return Jet(out)
    __rmul__ = __mul__

    def inv(s):
        a = s.a; out = np.zeros_like(a); out[0] = 1 / a[0]
        for k in range(1, ORD): out[k] = -sum(a[j] * out[k - j] for j in range(1, k + 1)) / a[0]
        return Jet(out)
    def __truediv__(s, o): return s * o.inv() if isinstance(o, Jet) else Jet(s.a / o)
    def __rtruediv__(s, o): return s.inv() * o

    def __pow__(s, n):
        if n < 0: return (s ** -n).inv()
        r = Jet(np.concatenate([np.ones((1,) + s.a.shape[1:]), np.zeros((ORD - 1,) + s.a.shape[1:])]))
        for _ in range(n): r = r * s
        return r


def pde(S, nu, Y, C, eps=None, drop=""):
    """y_S and c_S from the generated block.  eps None: the jets' orders are summed into a Jet (the hierarchy); a number: y and c are arrays and the series is summed at eps."""
    py, pc = _pde(S, nu, *Y, *C)
    if "p1" in drop: py = (py[0], 0 * py[1], py[2])
    if "p2" in drop: py = (py[0], py[1], 0 * py[2])
    if "nu" in drop: pc = (pc[0], pc[1], 0 * pc[2])
    if eps is not None: return sum(eps ** k * py[k] for k in range(3)), sum(eps ** k * pc[k] for k in range(3))
    return py, pc


def G(t):
    p = -np.expm1(-2 * t); return (4 / math.pi ** 2) * p * ellipkm1(p) ** 2


def Gs(t, h=1e-6): return (G(t * (1 + h)) - G(t * (1 - h))) / (2 * t * h)


def pendulum(th0, N):
    """B, a0 and y(theta) = sqrt(2) phi' on N points of [0, 2 pi) for the center of limit_curve at S = 0, c = 1: phi'' = -B sinh 2 phi, phi(0) = 0, period 2 pi, a0 = B coth th0"""
    ph = 0.5 * np.arccosh(1 / math.tanh(th0)); sh = math.sinh(ph)
    I = quad(lambda t: 1 / (math.sqrt(2) * math.sqrt(1 + sh * sh * math.sin(t) ** 2)), 0, math.pi / 2, epsabs=1e-14, epsrel=1e-14)[0]
    B = (2 * I / math.pi) ** 2; a0 = B / math.tanh(th0); th = np.arange(N) * 2 * math.pi / N
    sol = solve_ivp(lambda t, v: [v[1], -B * math.sinh(2 * v[0])], [0, 2 * math.pi], [0, math.sqrt(a0 - B)], t_eval=th, rtol=1e-13, atol=1e-15, method="DOP853")
    return B, a0, math.sqrt(2) * sol.y[1], sol.y[0]


class Hier:
    """the hierarchy by jets; y and c are (3, N) arrays of the orders eps^0..eps^2.  N = 96 harmonics up to 32 (theta_0 >= 0.02), 128 below"""
    def __init__(s, N=96, drop=""):
        s.N = N; s.k = np.fft.fftfreq(N, 1 / N); s.mask = np.abs(s.k) <= 0.66 * N / 2; s.nu = 0.0; s.drop = drop

    def D(s, F, n): return np.real(np.fft.ifft(((1j * s.k) ** n * s.mask) * np.fft.fft(F, axis=-1), axis=-1))

    def rhs(s, S, U):
        N = s.N; y = U[:ORD * N].reshape(ORD, N); c = U[ORD * N:].reshape(ORD, N)
        py, pc = pde(S, s.nu, [Jet(y)] + [Jet(s.D(y, k)) for k in range(1, 5)], [Jet(c)] + [Jet(s.D(c, k)) for k in range(1, 4)], drop=s.drop)
        dy = np.zeros_like(y); dc = np.zeros_like(c)
        for k in range(3):
            fy = py[k] if isinstance(py[k], Jet) else Jet(np.concatenate([np.full((1, N), py[k]), np.zeros((2, N))])); fc = pc[k] if isinstance(pc[k], Jet) else Jet(np.concatenate([np.full((1, N), pc[k]), np.zeros((2, N))]))
            for j in range(k, ORD): dy[j] += fy.a[j - k]; dc[j] += fc.a[j - k]
        return np.concatenate([dy.ravel(), dc.ravel()])

    def run(s, th0, Sout, nu):
        s.nu = nu; N = s.N; _, _, y0, _ = pendulum(th0, N); U0 = np.zeros((2, ORD, N)); U0[0, 0] = y0; U0[1, 0] = 1.0
        sol = solve_ivp(s.rhs, [0, max(Sout)], U0.ravel(), method="DOP853", t_eval=Sout, rtol=1e-9, atol=1e-12)
        if sol.status != 0: raise RuntimeError(sol.message)
        return sol.y.reshape(2, ORD, N, -1)


SGRID = [.005, .01, .02, .035, .05, .075, .1, .15, .2, .3, .45, .6, .8, 1., 1.5, 2., 3., 4., 6., 8.]
TH0S = [.008, .012, .016, .02, .03, .045, .07, .1, .15, .25]


def hier_rows(th0, smax=8.0):
    Sout = np.array([v for v in SGRID if v <= smax]); N = 128 if th0 < .02 else 96; H = Hier(N, drop=MUT); rows = []
    for nu in (0.0, 1.0):
        U = H.run(th0, Sout, nu); c = U[1]; C0, C1, C2 = c[0].mean(0), c[1].mean(0), c[2].mean(0); g0 = float(G(th0)); closed = G(th0 + g0 * Sout) / g0
        for i, S in enumerate(Sout): rows.append([f"{th0:g}", f"{nu:g}", f"{S:g}", f"{C0[i] ** 2:.12f}", f"{closed[i]:.12f}", f"{2 * C0[i] * C2[i]:.10f}", f"{C1[i]:.1e}"])
    return rows


def hier(out, th0s, smax):
    f = open(out, "w", newline="") if out else sys.stdout; w = csv.writer(f, lineterminator="\n"); w.writerow(["theta0", "nu", "S", "C0_sq", "closed_sq", "two_C0_C2", "C1_mean"])
    for th0 in th0s: w.writerows(hier_rows(th0, smax)); f.flush(); print("theta0", th0, time.strftime("%H:%M:%S"), file=sys.stderr)


class Limit:
    """the closed-form limit fields at any S > -S_0 in the label theta: tanh phi(S, theta) = tanh phi(0, theta) e^(-2BS), q = a(S) - B cosh 2 phi with a = B coth 2B(S + S_0), c = exp int q dS along the label"""
    def __init__(s, th0, N):
        s.B, s.a0, s.y0, s.phi0 = pendulum(th0, N); s.S0 = th0 / (2 * s.B); s.sg = np.where(s.y0 >= 0, 1.0, -1.0)

    def at(s, S, nq=64):
        x, w = np.polynomial.legendre.leggauss(nq); q = lambda S_, ph: s.B / math.tanh(2 * s.B * (S_ + s.S0)) - s.B * np.cosh(2 * ph)
        ph = lambda S_: np.arctanh(np.tanh(s.phi0) * math.exp(-2 * s.B * S_)); c = np.exp(sum(wi * q(S / 2 * (xi + 1), ph(S / 2 * (xi + 1))) for wi, xi in zip(w, x)) * S / 2)
        return s.sg * np.sqrt(np.maximum(2 * q(S, ph(S)), 0)), c


def start_rows(th0, fracs, Sout, N=128):
    """a(S) when the hierarchy starts at S_a = -frac S_0 from the closed form with no correction (c from the label flow), the slope at S = 0 matched again by moving theta_0"""
    rows = []
    for fr in fracs:
        Lm = Limit(th0, N); Sa = -fr * Lm.S0; y0, c0 = Lm.at(Sa) if fr else (Lm.y0, np.ones(N)); H = Hier(N); H.nu = 0.0; U0 = np.zeros((2, ORD, N)); U0[0, 0] = y0; U0[1, 0] = c0
        Sv = sorted(set([0.0] + list(Sout))); sol = solve_ivp(H.rhs, [Sa, max(Sv)], U0.ravel(), method="DOP853", t_eval=np.array(Sv), rtol=1e-9, atol=1e-12); U = sol.y.reshape(2, ORD, N, -1); c, y = U[1], U[0]
        d2 = np.mean(2 * y[0, :, 0] * y[2, :, 0]); h = 1e-5 * th0; dth = d2 / ((float(Gs(th0 + h)) - float(Gs(th0 - h))) / (2 * h)); cl = lambda t, S: float(G(t + float(G(t)) * S)) / float(G(t))
        for i, S in enumerate(Sv):
            if S > 0: rows.append([f"{th0:g}", f"{fr:g}", f"{S:g}", f"{(2 * c[0, :, i].mean() * c[2, :, i].mean() - dth * (cl(th0 + h, S) - cl(th0 - h, S)) / (2 * h)) / (c[0, :, i].mean() ** 2 - 1):+.4f}", f"{dth:+.4f}"])
    return rows


def derive(write):
    import sympy as sp
    from sympy.printing.pycode import pycode
    S, th, eps, nu = sp.symbols("S theta epsilon nu"); y = sp.Function("y")(S, th); c = sp.Function("c")(S, th)
    ys = [sp.Symbol(f"Y{k}") for k in range(5)]; cs = [sp.Symbol(f"C{k}") for k in range(4)]

    def trunc(e): e = sp.expand(e); return sum(e.coeff(eps, k) * eps ** k for k in range(3))

    def reduce(expr, Py, Pc):
        for _ in range(6):
            reps = {}
            for d in expr.atoms(sp.Derivative):
                if d.expr not in (y, c): continue
                vc = {}
                for v, n in d.variable_count: vc[v] = vc.get(v, 0) + n
                nS = vc.get(S, 0)
                if not nS: continue
                e = Py if d.expr == y else Pc
                for _ in range(nS - 1): e = sp.diff(e, S)
                if vc.get(th, 0): e = sp.diff(e, th, vc[th])
                reps[d] = e
            if not reps: break
            expr = expr.xreplace(reps)
        return expr
    Py = sp.diff(sp.diff(y, th) / c, th) / c - y ** 3 / 2; Pc = c * y ** 2 / 2
    for _ in range(3):
        yth = sp.diff(y, th); A_y = 2 * S * Py + y; A_yth = 2 * S * sp.diff(Py, th) + yth
        kA, kB = (0 if MUT == "dA" else 1), (0 if MUT == "dB" else 1)
        z = (yth + kA * eps * A_y - kB * nu * eps ** 2 * A_yth) / c; p = y ** 2 / 2 + kB * nu * eps ** 2 * S * (yth / c) ** 2
        ee = p - kB * nu * eps ** 2 * (2 * S * y * Py + y ** 2); zS = reduce(sp.diff(z, S), Py, Pc)
        Pc_new = trunc(c * ee); Py = trunc(sp.series(sp.expand((sp.diff(z, th) + kA * eps * (2 * S * zS + 2 * z)) / c - y * ee), eps, 0, 3).removeO()); Pc = Pc_new
        if any(d.expr in (y, c) and S in [v for v, _ in d.variable_count] for d in Py.atoms(sp.Derivative)): Py = trunc(reduce(Py, Py, Pc))
    assert not any(S in [v for v, _ in d.variable_count] for E in (Py, Pc) for d in E.atoms(sp.Derivative)), "an S-derivative is left"

    def sym(E):
        rep = {d: (ys if d.expr == y else cs)[dict(d.variable_count)[th]] for d in E.atoms(sp.Derivative)}
        return E.xreplace(rep).xreplace({y: ys[0], c: cs[0]})
    ex = [sym(sp.expand(E).coeff(eps, k)) for E in (Py, Pc) for k in range(3)]
    reps, red = sp.cse(ex, optimizations="basic")
    lines = [f"    {s} = {pycode(e)}" for s, e in reps] + ["    return (" + ", ".join(pycode(e) for e in red[:3]) + "), (" + ", ".join(pycode(e) for e in red[3:]) + ")"]
    new = "def _pde(S, nu, Y0, Y1, Y2, Y3, Y4, C0, C1, C2, C3):\n" + "\n".join(lines) + "\n"
    old = open(HERE + "limit_center.py").read().split("# BEGIN GENERATED (derive --write)\n")[1].split("# END GENERATED")[0]
    rng = np.random.default_rng(1); ns_old, ns_new = {}, {}; exec(old, ns_old); exec(new, ns_new); d = 0.0
    for _ in range(5):
        a = [0.37, 0.9] + list(rng.normal(size=5)) + [1.3] + list(rng.normal(size=3)); (po, qo), (pn, qn) = ns_old["_pde"](*a), ns_new["_pde"](*a); d = max(d, *(abs(u - v) for u, v in zip(po + qo, pn + qn)))
    print(f"generated block against the one in the file at random jets: {d:.1e}")
    if write and new != old: open(HERE + "limit_center.py", "w").write(open(HERE + "limit_center.py").read().replace(old, new)); print("block rewritten")
    return 0 if d < 1e-12 else 1


SCAP = 3.0


def load_hier(path=None):
    """a(S; th0) and b(S; th0) from the CSV of `hier`: r = a/omega^2 + b/n, as splines in S through (0, a = 0, b = -2) and, across the theta_0 grid, PCHIP in ln theta_0.  Beyond S = 3 r is held: the
    hierarchy is an expansion in eps S times the decay rate of the tail (2B), and at S = 4 to 8 it turns away from the states (a at theta_0 = 0.045: -0.745 at S = 3 and 4, -0.50 at 6, -0.09 at 8)"""
    from scipy.interpolate import CubicSpline, PchipInterpolator
    rows = list(csv.DictReader(open(path or HERE + "data/limit_center_hier.csv"))); by = {}
    for r in rows:
        if float(r["S"]) <= SCAP: by.setdefault(float(r["theta0"]), {}).setdefault(float(r["nu"]), []).append((float(r["S"]), float(r["two_C0_C2"]) / (float(r["C0_sq"]) - 1)))
    ths = sorted(by); S = np.array([0.0] + [p[0] for p in sorted(by[ths[0]][0.0])]); A = []; B = []
    for t in ths:
        a = np.array([p[1] for p in sorted(by[t][0.0])]); b1 = np.array([p[1] for p in sorted(by[t][1.0])]); A.append(np.concatenate([[0.0], a])); B.append(np.concatenate([[-2.0], b1 - a]))
    pa = PchipInterpolator(np.log(ths), np.array(A), axis=0, extrapolate=True); pb = PchipInterpolator(np.log(ths), np.array(B), axis=0, extrapolate=True)

    def curves(th0):
        lt = min(max(math.log(th0), math.log(ths[0])), math.log(ths[-1]))
        return CubicSpline(S, pa(lt)), CubicSpline(S, pb(lt)), S[-1]
    return curves


class Bal:
    """limit_next.balance with the corrected center G_c(theta) = G0 + (G(theta) - G0)(1 + r(S)), S = (theta - th0)/G0, r = 0 for S < 0, on the real theta axis: principal values, and -i pi times the
    residues for a path above the center's pole and the cone's.  r(S) = amp (a(S)/w^2 + b(S)/n)."""
    X, W = np.polynomial.legendre.leggauss(14)

    def __init__(s, th0, curves=None, amp=1.0):
        s.th0 = th0; s.G0 = float(G(th0)); s.amp = amp if isinstance(amp, tuple) else (amp, amp); s.a, s.b, s.smax = curves(th0) if curves else (None, None, 0)

    def r(s, S, w, n):
        if s.a is None: return 0.0 * S
        Sc = np.clip(S, 0, s.smax); return np.where(S > 0, s.amp[0] * s.a(Sc) / w ** 2 + s.amp[1] * s.b(Sc) / n, 0.0)

    def Gc(s, t, w, n):
        g = G(t); return s.G0 + (g - s.G0) * (1 + s.r((t - s.th0) / s.G0, w, n))

    def dGc(s, t, w, n, h=1e-5): return (s.Gc(t * (1 + h), w, n) - s.Gc(t * (1 - h), w, n)) / (2 * t * h)

    def L(s, w, n):
        nu = w * w / n; th0 = s.th0; cone = lambda t: 2 * (t - th0) - nu * s.Gc(t, w, n)
        tc = brentq(cone, th0 * (1 + 1e-9), th0 + nu + 1.0, xtol=1e-15, rtol=1e-14)
        r0 = -1 / (2 * nu); rc = 1 / (nu * (2 - nu * float(s.dGc(tc, w, n)))); r1 = 2 / (2 - nu * float(s.dGc(tc, w, n)))
        edges = np.unique(np.concatenate([np.arange(-40.0, 40.1, 2.0), [math.log(th0), math.log(tc)]])); lo, hi = edges[:-1], edges[1:]
        x = ((hi - lo)[:, None] * s.X[None, :] + (hi + lo)[:, None]) / 2; wt = (hi - lo)[:, None] / 2 * s.W[None, :]; t = np.exp(x)
        K = lambda p: 1 / (t - p) - 1 / (t + 1); c = cone(t)
        i0 = np.sum(wt * t * (s.Gc(t, w, n) / (2 * (t - th0) * c) - r0 * K(th0) - rc * K(tc))) + r0 * (-math.log(th0)) + rc * (-math.log(tc))
        i1 = np.sum(wt * t * (2 / c - r1 * K(tc) - 1 / (t + 1))) + r1 * (-math.log(tc)) + math.log(nu / 2)
        i0 = -i0 + 1j * math.pi * (r0 + rc); i1 = i1 - 1j * math.pi * r1
        a = (loggamma(n / 2 + 0j) - loggamma(n / 2 + .5 + 1j * w)).imag - w * math.log(2) if n < 1e6 else -w * math.log(n)
        return w * w * i0 - 1j * w * i1 + 1j * (a - loggamma(-1j * w).imag) + math.pi * w / 2


class State:
    """a text state of the series solver: M J a omega, then per power the Re, Im of the odd harmonics 1, 3, .. of Y and Z (field = 2 Re sum), in v = u/(u + a).  Fields on N theta points."""
    N = 512

    def __init__(s, path, D=None):
        t = open(path).read().split(); M, J = int(t[0]), int(t[1]); K = (M + 1) // 2; s.a = float(t[2]); s.w = float(t[3])
        if len(t) < 4 + (J + 1) * 4 * K: raise ValueError("state of the wrong length")
        x = np.array([float(v) for v in t[4:4 + (J + 1) * 4 * K]]).reshape(J + 1, 2, K, 2); Em = np.exp(1j * np.outer(np.arange(1, 2 * K, 2), np.arange(s.N) * 2 * np.pi / s.N)); s.J = J
        s.D = D if D is not None else (math.inf if os.path.basename(path).startswith("n") else float(re.search(r"_D([\d.]+)_", os.path.basename(path)).group(1)))
        s.e = 0.0 if s.D == math.inf else 1 / (s.D - 2); s.nu = s.w ** 2 * s.e; s.Y = 2 * np.real((x[:, 0, :, 0] + 1j * x[:, 0, :, 1]) @ Em); s.Z = 2 * np.real((x[:, 1, :, 0] + 1j * x[:, 1, :, 1]) @ Em)
        s.build()

    def build(s):
        """E and c by the recursion in v (conv_v.py), products on the theta grid"""
        J1, a, e = s.J + 1, s.a, s.e; e1 = e / (1 - e); Y, Z = s.Y, s.Z; cv = lambda A, B, k: np.einsum("ln,ln->n", A[:k + 1], B[k::-1][:k + 1])
        YY = np.array([cv(Y, Y, k) for k in range(J1)]); Z2 = np.array([cv(Z, Z, k) for k in range(J1)]); uZZ = np.zeros_like(Z2); uZZ[1:] = a * np.cumsum(Z2, 0)[:-1]; Q2 = (YY + e * uZZ) / 2
        E = np.zeros((J1, s.N)); X = np.zeros((J1, s.N)); uE = np.zeros((J1, s.N)); cum = np.zeros(s.N)
        for k in range(J1):
            uE[k] = a * cum; h = Q2[k].copy()
            if e and k: h += e1 * np.einsum("ln,ln->n", uE[1:k + 1], X[k - 1::-1][:k]) + 2 * e1 * (k - 1) * E[k - 1]
            E[k] = h / (1 + 2 * e1 * (1 + k)); X[k] = Q2[k] - E[k]; cum = cum + E[k]
        c = np.zeros((J1, s.N)); c[0] = 1
        for k in range(J1 - 1):
            g = a * cv(c, E, k) / 2 + 2 * k * c[k] - ((k - 1) * c[k - 1] if k > 1 else 0); c[k + 1] = g / (k + 1)
        s.E, s.c = E, c

    def at(s, S):
        u = 2 * S / s.w ** 2; v = u / (u + s.a); P = np.polynomial.polynomial.polyval; return dict(v=v, u=u, Y=P(v, s.Y), Z=P(v, s.Z), E=P(v, s.E), c=P(v, s.c))

    def delta(s, F, v):
        j = np.arange(F.shape[0])[:, None]; return v * (1 - v) * np.polynomial.polynomial.polyval(v, (F * j)[1:])

    def residuals(s, S):
        """the four exact equations on the state at S: largest residual of each, over its largest term"""
        f = s.at(S); v, u, w, e = f["v"], f["u"], s.w, s.e; e1 = e / (1 - e); Y, Z, E, c = f["Y"], f["Z"], f["E"], f["c"]; dY, dZ, dE, dc = (s.delta(F, v) for F in (s.Y, s.Z, s.E, s.c))
        k = np.fft.fftfreq(s.N, 1 / s.N); L = lambda g: np.real(np.fft.ifft(1j * k * np.fft.fft(g))); cZ = c * Z; d_cZ = dc * Z + c * dZ
        r1 = (2 * dY + Y + w * L(Y)) - (cZ + e * (2 * d_cZ + cZ)); r2 = u * (2 * dZ + 2 * Z + w * L(Z)) - 2 * (dc * Y + c * dY); r4 = 2 * dc - c * u * E
        P = (Y ** 2 + e * u * Z ** 2) / 2; r3 = (E + e1 * (2 * dE + 2 * E)) - (P + e1 * u * E * (P - E))
        return [np.abs(r).max() / max(np.abs(t).max(), 1e-300) for r, t in ((r1, w * L(Y)), (r2, u * w * L(Z)), (r3, E), (r4, dc))]

    def center(s):
        """the theta of the state's even point of y at S = 0 (mod pi): where the odd part of y is least"""
        F = np.fft.fft(s.Y[0]) / s.N; k = np.fft.fftfreq(s.N, 1 / s.N); xs = np.linspace(0, math.pi, 90)
        yv = lambda t: np.real(np.exp(1j * np.outer(np.atleast_1d(t), k)) @ F); odd = lambda tc: float(np.sum((yv(tc + xs) - yv(tc - xs)) ** 2))
        g = np.linspace(0, math.pi, 200, endpoint=False); t0 = g[np.argmin([odd(t) for t in g])]
        from scipy.optimize import minimize_scalar
        return float(minimize_scalar(odd, bracket=(t0 - .02, t0, t0 + .02)).x)

    def theta0(s):
        """the shape number: <y^2> = G'(theta_0) at S = 0 (y = Y/omega)"""
        return brentq(lambda t: float(Gs(t)) - np.mean((s.Y[0] / s.w) ** 2), 1e-6, 3)

    def dev(s, S):
        """(C^2 - closed)/(closed - 1) times omega^2 at S, closed = G(th0 + G0 S)/G0 with th0 from <y^2> at S = 0"""
        th = s.theta0(); g0 = float(G(th)); c = s.at(S)["c"].mean(); cl = float(G(th + g0 * S)) / g0
        return (c * c - cl) / (cl - 1) * s.w ** 2


class Evolver:
    """the explicit PDE of the generated block, at eps = 1/omega and the given orders, integrated from S = 0 with the state's own data (harmonics beyond 0.15/(eps S) cut: the
    order-2 terms grow like eps^2 S^2 mu^4 there)"""
    def __init__(s, N=256, kfac=0.15, drop=""):
        s.N = N; s.k = np.fft.fftfreq(N, 1 / N); s.kfac = kfac; s.drop = drop

    def rhs(s, S, U, eps, nu, order):
        N = s.N; kc = min(0.33 * N, s.kfac / (eps * max(S, 1e-9))) if order >= 2 else 0.33 * N; m = np.abs(s.k) <= kc; f = lambda g: np.real(np.fft.ifft(np.fft.fft(g) * m))
        d = lambda g, n: np.real(np.fft.ifft((1j * s.k) ** n * np.fft.fft(g) * m)); y, c = f(U[:N]), f(U[N:])
        py, pc = pde(S, nu, [y] + [d(y, k) for k in range(1, 5)], [c] + [d(c, k) for k in range(1, 4)], drop=s.drop)
        return np.concatenate([sum(eps ** k * py[k] for k in range(order + 1)), sum(eps ** k * pc[k] for k in range(order + 1))])

    def run(s, st, order, Sout):
        N = s.N; eps = 1 / st.w; U0 = np.concatenate([(st.Y[0] / st.w)[::st.N // N], np.ones(N)])
        sol = solve_ivp(lambda S, U: s.rhs(S, U, eps, st.nu, order), [0, max(Sout)], U0, method="Radau", t_eval=Sout, rtol=1e-9, atol=1e-11)
        if sol.status != 0: raise RuntimeError(sol.message)
        return sol.y[N:].mean(0)


def contour_L(w, n, th0, rfun, height=0.5, step=0.05):
    """limit_next.balance with G_c = G0 + (G - G0)(1 + r(S)), S = (theta - th0)/G0 and r analytic, on its path above the poles: the independent evaluation of Bal.L"""
    import limit_next as N
    nu = w * w / n; g0 = float(G(th0)); x = np.arange(math.log(th0) - 38, 34, step); t = np.exp(x + 1j * height)
    g = g0 + (N.G(t) - g0) * (1 + rfun((t - th0) / g0)); d = t - th0; c = 2 * d - nu * g
    i0 = -step * np.sum(t * g / (2 * d * c)); i1 = step * np.sum(2 * t / c - t / (t + 1)) + math.log(nu / 2)
    a = (loggamma(n / 2 + 0j) - loggamma(n / 2 + .5 + 1j * w)).imag - w * math.log(2)
    return w * w * i0 - 1j * w * i1 + 1j * (a - loggamma(-1j * w).imag) + math.pi * w / 2


_CURVES = None


def curves():
    global _CURVES
    if _CURVES is None: _CURVES = load_hier()
    return _CURVES


def balance_c(w, n, th, base=None):
    """limit_next.balance plus what the derived center correction (groups A and B, S >= 0) does to it"""
    import limit_next as N
    if base is None and "--tail" in sys.argv: base = sys.modules["limit_left"].balance
    base = base or N.BASE_BALANCE; amp = (0.0 if MUT == "A" else 1.0, 0.0 if MUT == "B" else 1.0)
    return base(w, n, th) + Bal(th, curves(), amp).L(w, n) - Bal(th).L(w, n)


FARC = 1e5


def setup():
    """limit_next with the center's terms: the D = infinity leftovers (size, phase) with the A part subtracted"""
    import limit_next as N
    from scipy.interpolate import CubicSpline
    if "--tail" in sys.argv: import limit_left
    N.BASE_BALANCE = N.balance; ks = sorted(N.STATES); size, ph = {}, {}
    for k in ks:
        w, th = N.STATES[k]; l = N.LEFT[k] + (Bal(th, curves()).L(w, FARC * w * w) - Bal(th).L(w, FARC * w * w)); size[k] = 0.0 if MUT == "corner" else l.real; ph[k] = l.imag / 2 / math.pi - k
    ws = [N.STATES[k][0] for k in ks]; sp = CubicSpline(ws, [ph[k] for k in ks]); slope = (ph[ks[4]] - ph[ks[0]]) / (ws[4] - ws[0])
    pc = lambda w: 0.0 if MUT == "corner" else float(sp(w)) if w >= ws[0] else ph[ks[0]] + slope * (w - ws[0])
    return N, size, ph, pc


def periods_c(N, size, pc, k, Ds):
    N.balance = balance_c
    try: return N.periods(k, Ds, size=size[k], phase=pc)
    finally: N.balance = N.BASE_BALANCE


def state_k(p): return int(re.search(r"s(\d+)_D", os.path.basename(p)).group(1))


def light(path):
    """(k, D, omega, theta_0) of a state file from its first numbers only (limit_meas.py's reading: <y^2> = 2 sum |Y_0mu|^2/omega^2 = G'(theta_0))"""
    t = open(path).read(60000).split(); M = int(t[0]); w = float(t[3]); sm = sum(float(v) ** 2 for v in t[4:4 + 2 * ((M + 1) // 2)])
    return state_k(path), float(re.search(r"_D([\d.]+)_", os.path.basename(path)).group(1)), w, brentq(lambda x: float(Gs(x)) - 2 * sm / w ** 2, 1e-7, 3)


def law_leftover(out):
    N, size, ph, pc = setup(); f = open(out, "w", newline="") if out else sys.stdout; w_ = csv.writer(f, lineterminator="\n")
    w_.writerow(["solution", "omega", "theta0", "a_k_next", "a_k_center", "delta_size", "b_next", "b_center", "delta_phase_turns"])
    for k in sorted(N.STATES):
        w, th = N.STATES[k]; b0 = N.LEFT[k].imag / 2 / math.pi - k; w_.writerow([k, f"{w:.4f}", f"{th:.5f}", f"{N.LEFT[k].real:.4f}", f"{size[k]:.4f}", f"{size[k] - N.LEFT[k].real:+.4f}", f"{b0:.4f}", f"{ph[k]:.4f}", f"{ph[k] - b0:+.5f}"])


def law_table(out, summary=True):
    N, size, ph, pc = setup(); rows = N.solved(); lines = []
    for k in range(1, 12):
        Ds = N.near(rows, k, (.005, .01, .02, .05, .1, .15, .2, .3, .4, .5, .6, .8, 1.0)); T0 = N.periods(k, Ds); T1 = periods_c(N, size, pc, k, Ds)
        lines += [[k, f"{D:g}", f"{k / (D - 2):.4f}", f"{rows[k][D]:.10f}", f"{T0[D]:.6f}", f"{T1[D]:.6f}", f"{100 * (T0[D] / rows[k][D] - 1):+.3f}", f"{100 * (T1[D] / rows[k][D] - 1):+.3f}"] for D in reversed(Ds) if D in T0 and D in T1]
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(["solution", "D", "k_over_n", "Delta_solved", "Delta_next", "Delta_center", "miss_next_percent", "miss_center_percent"]); c.writerows(lines)
    if out: f.close()
    if summary:
        for lo, hi, nm in ((0, .15, "k/n up to 0.15"), (.15, .4, "0.15 to 0.4"), (.4, 9, "above 0.4"), (0, 9, "all")):
            r = [(abs(float(x[6])), abs(float(x[7]))) for x in lines if lo < float(x[2]) <= hi and int(x[0]) >= 3]
            if r: print(f"solutions 3 to 11, {nm:15s} {len(r):3d} rows: mean abs miss {np.mean([a for a, _ in r]):.3f}% (limit_next) -> {np.mean([b for _, b in r]):.3f}% (center), better in {sum(b < a for a, b in r)}")


def law_gaps(paths):
    N, size, ph, pc = setup(); print("solution D n omega nu theta0 | gap of limit_next: size, phase (turns) | gap with the center terms: size, phase | delta of the terms: size, phase")
    for k, D, w, th in sorted(light(p) for p in paths):
        n = D - 2; l0 = N.BASE_BALANCE(w, n, th); l1 = balance_c(w, n, th)
        print(f"{k:3d} {D:8g} {n:7.1f} {w:6.3f} {w * w / n:5.3f} {th:.4f} | {l0.real - N.SIZE[k]:+.3f} {l0.imag / 2 / math.pi - k - N.phase_left(w):+.4f} | {l1.real - size[k]:+.3f} {l1.imag / 2 / math.pi - k - pc(w):+.4f} | {l1.real - l0.real:+.3f} {(l1 - l0).imag / 2 / math.pi:+.4f}", flush=True)


def law_delta(out):
    """the change of L by the center's terms as a function of (theta_0, nu): the part of order omega^0 (omega^2 times the change of the size integral, by Richardson in 1/omega from omega = 40 and 80) for the groups A, B and both"""
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(["theta0", "nu", "dsize_A", "dsize_B", "dsize_AB", "dphase_turns_A", "dphase_turns_B", "dphase_turns_AB"]); cv = curves()
    for th in (.01, .015, .02, .03, .045, .07, .1, .15):
        for nu in (.02, .05, .1, .15, .2):
            res = {}
            for lab, amp in (("A", (1, 0)), ("B", (0, 1)), ("AB", (1, 1))):
                d = [(Bal(th, cv, amp).L(w, w * w / nu) - Bal(th).L(w, w * w / nu)) for w in (40.0, 80.0)]; res[lab] = 2 * d[1] - d[0]
            c.writerow([f"{th:g}", f"{nu:g}"] + [f"{res[k].real:+.4f}" for k in ("A", "B", "AB")] + [f"{res[k].imag / 2 / math.pi:+.5f}" for k in ("A", "B", "AB")])


def law_measured(paths, out):
    """the same integrals with the state's own C^2(S) for S > 0 (r = (C^2 - closed)/(closed - 1), S = 0 .. 3, held beyond; r(0) is the slope law) in the place of the hierarchy's: what the center alone does to the gaps"""
    from scipy.interpolate import CubicSpline
    N, size, ph, pc = setup(); cv = curves(); f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n")
    c.writerow(["solution", "D", "omega", "theta0", "nu", "size_gap_next", "phase_gap_next", "dsize_hierarchy", "dphase_hierarchy", "dsize_state", "dphase_state", "size_gap_hierarchy", "phase_gap_hierarchy", "size_gap_state", "phase_gap_state", "dsize_state_to_-0.5S0", "dphase_state_to_-0.5S0"])
    for p in sorted(paths, key=lambda p: (state_k(p), State(p).D)):
        st = State(p); k = state_k(p); n = st.D - 2; th = st.theta0(); g0 = float(G(th)); Sn = np.array([0.0005, 0.005, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.45, 0.6, 0.8, 1, 1.5, 2, 3.0]); Sn = Sn[[abs(np.polynomial.polynomial.polyval(st.at(S)["v"], st.c[:-30]).mean() / st.at(S)["c"].mean() - 1) < 1e-6 for S in Sn]]
        rel = lambda S: (st.at(S)["c"].mean() ** 2 - float(G(th + g0 * S)) / g0) / (float(G(th + g0 * S)) / g0 - 1)
        r = np.array([rel(S) for S in Sn]); sp = CubicSpline(np.concatenate([[0.0], Sn]), np.concatenate([[r[0]], r])); B0 = Bal(th); L0 = B0.L(st.w, n); Bm = Bal(th); Bm.r = lambda S, w_, n_: np.where(S > 0, sp(np.clip(S, 0, Sn[-1])), 0.0)
        S0 = th / g0; Sneg = -S0 * np.array([0.5, 0.4, 0.3, 0.2, 0.1]); csn = CubicSpline(np.concatenate([Sneg, [0.0], Sn]), np.concatenate([[rel(S) for S in Sneg], [r[0]], r])); Bn = Bal(th)
        Bn.r = lambda S, w_, n_: np.where(S >= Sneg[0], csn(np.clip(S, Sneg[0], Sn[-1])), 0.0); dn = Bn.L(st.w, n) - L0
        dm = Bm.L(st.w, n) - L0; dh = Bal(th, cv).L(st.w, n) - L0; l0 = N.BASE_BALANCE(st.w, n, th); g_s, g_p = l0.real - N.SIZE[k], l0.imag / 2 / math.pi - k - N.phase_left(st.w)
        c.writerow([k, f"{st.D:g}", f"{st.w:.4f}", f"{th:.5f}", f"{st.nu:.4f}", f"{g_s:+.3f}", f"{g_p:+.4f}", f"{dh.real:+.3f}", f"{dh.imag / 2 / math.pi:+.4f}", f"{dm.real:+.3f}", f"{dm.imag / 2 / math.pi:+.4f}",
                    f"{g_s + dh.real - (size[k] - N.SIZE[k]):+.3f}", f"{g_p + dh.imag / 2 / math.pi - (pc(st.w) - N.phase_left(st.w)):+.4f}", f"{g_s + dm.real - (size[k] - N.SIZE[k]):+.3f}", f"{g_p + dm.imag / 2 / math.pi - (pc(st.w) - N.phase_left(st.w)):+.4f}", f"{dn.real:+.3f}", f"{dn.imag / 2 / math.pi:+.4f}"])


def law_start(out):
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(["theta0", "start_frac_of_S0", "S", "a", "dtheta0_omega2"]); c.writerows(start_rows(0.0454, (0.0, 0.1, 0.2, 0.3), (0.02, 0.05, 0.12, 0.3, 1.0, 2.0, 3.0)))


def forecasts3(out):
    N, size, ph, pc = setup(); src = list(csv.DictReader(open(HERE + "data/limit_curve_forecast2.csv"))); f = open(out, "w", newline="") if out else sys.stdout
    print("solution,D,k_over_n,two_orders,center", file=f)
    for k in (30, 40, 50):
        rows = [r for r in src if int(r["solution"]) == k]; Ds = [float(r["D"]) for r in rows]; T0 = N.periods(k, Ds); T1 = periods_c(N, size, pc, k, Ds)
        for r in rows: print(f"{k},{r['D']},{r['k_over_n']},{T0[float(r['D'])]:.5f},{T1[float(r['D'])]:.5f}", file=f)


def check(paths):
    import limit_next as N
    bad = 0

    def say(ok, text):
        nonlocal bad; bad += not ok; print(("ok   " if ok else "FAIL ") + text, flush=True)
    d = max(abs(Bal(th).L(w, n) - N.balance(w, n, th)) for w, n, th in ((4.0, 100.0, .03), (6.0, 300.0, .02), (3.5, 55.0, .04), (5.0, 1000.0, .01)))
    say(d < 1e-6, f"Bal with no correction against limit_next.balance (complex path): {d:.1e} (bar 1e-6)")
    rf = lambda S: 0.6 * S / (1 + 2 * S) ** 2; d = 0.0
    for w, n, th in ((4.0, 100.0, .03), (6.0, 300.0, .02)):
        b = Bal(th); b.r = lambda S, w, n: rf(S); d = max(d, abs(b.L(w, n) - contour_L(w, n, th, rf)))
    say(d < 1e-6, f"an analytic center G0 + (G - G0)(1 + 0.6 S/(1 + 2S)^2): real-axis principal values and residues against the path above the poles: {d:.1e} (bar 1e-6)")
    w, n, th = 4.5, 120.0, .02; c = curves(); l = [Bal(th, c, amp).L(w, n) for amp in (0.0, 0.01, 0.02, 1.0)]; s1 = (l[1] - l[0]) / .01; s2 = (l[2] - l[0]) / .02; nl = abs(l[3] - l[0] - s1) / abs(l[3] - l[0])
    say(abs(s2 - s1) < 0.02 * abs(s1) and nl < 0.5, f"finite steps: the change of L per unit amplitude at 0.01 and 0.02: {s1:.4f} and {s2:.4f}; the full step is {abs(l[3] - l[0]):.3f}, of which {100 * nl:.0f}% is not linear (bars 2%, 50%)")
    sts = [State(p) for p in paths]
    if not sts: print("PASS" if not bad else f"{bad} FAILED"); return bad
    r = max(max(s.residuals(S)) for s in sts for S in (0.05, 0.5)); say(r < 1e-8, f"the four exact equations on {len(sts)} states at S = 0.05 and 0.5: largest relative residual {r:.1e} (bar 1e-8)")
    Ss = np.array([0.02, 0.05, 0.12]); inf = [s for s in sts if s.D == math.inf]; fin = [s for s in sts if s.D != math.inf]; Ev = Evolver(drop=MUT if MUT in ("p1", "p2", "nu") else ""); err = {}
    for s in sts:
        ref = np.array([s.at(S)["c"].mean() for S in Ss]); err[id(s)] = [np.abs(Ev.run(s, o, Ss) / ref - 1) for o in (0, 1, 2)]
        print(f"     state w {s.w:.3f} D {s.D:g}: error of <c> at S = 0.02, 0.05, 0.12 by order 0, 1, 2:", " | ".join(" ".join(f"{x:.1e}" for x in e) for e in err[id(s)]), flush=True)
    if len(inf) >= 3:
        eps = np.array([1 / s.w for s in inf]); sl = [np.polyfit(np.log(eps), np.log([err[id(s)][o][1] for s in inf]), 1)[0] for o in (0, 2)]
        say(1.6 < sl[0] < 2.4 and 3.4 < sl[1] < 4.6, f"{len(inf)} states at D = infinity, error of <c> at S = 0.05 against eps: slope {sl[0]:.2f} for order 0 (bar 1.6 to 2.4) and {sl[1]:.2f} for order 2 (bar 3.4 to 4.6)")
    if fin:
        e2 = max(err[id(s)][2][1] / err[id(s)][0][1] for s in fin); say(e2 < 0.2, f"{len(fin)} states at finite D, error of <c> at S = 0.05, order 2 over order 0: largest {e2:.2f} (bar 0.2)")
    worst = -1.0; big = 0.0; Sd = np.array([0.05, 0.12])
    for s in sts:
        c1 = Hier(128, drop=MUT if MUT in ("p1", "p2") else "").run(s.theta0(), Sd, 0.0)[1]; k = np.fft.fftfreq(128, 1 / 128)
        ev = lambda f, t: float(np.real(np.sum(np.fft.fft(f) / 128 * np.exp(1j * k * t))))
        tc = s.center()
        for i, S in enumerate(Sd):
            c = s.at(S)["c"]; ec = lambda t: float(np.real(np.sum(np.fft.fft(c) / s.N * np.exp(1j * np.fft.fftfreq(s.N, 1 / s.N) * (t + tc)))))
            meas = (ec(.7) - ec(-.7)) / 2 / ((ec(.8) - ec(.6)) / .2); co = c1[0, :, i]; pred = (ev(c1[1, :, i], .7) - ev(c1[1, :, i], -.7)) / 2 / ((ev(co, .8) - ev(co, .6)) / .2) / s.w
            worst = max(worst, abs(pred - meas) - 0.12 * abs(meas)); big = max(big, abs(pred - meas))
    say(worst < 0.007, f"the theta-odd drift of c at theta = 0.7 (odd part over the theta-slope) at S = 0.05 and 0.12, eps c1 of the hierarchy against the {len(sts)} states: largest miss {big:.4f}, beyond 12% of the drift {max(worst, 0):.4f} (bar 0.007: the odd part of the state's own data at S = 0, which the hierarchy does not have)")
    cv = curves(); worst = 0.0
    for s in sts:
        a, b, sm = cv(s.theta0())
        for S in (0.05, 0.12, 0.3, 1.0, 2.0): worst = max(worst, abs(s.dev(S) - (0.0 if MUT == "A" else float(a(S))) / 1 - (0.0 if MUT == "B" else float(b(S))) * s.nu))
    say(worst < 0.12, f"hierarchy table, a(S) + nu b(S) at the state's theta_0 against (C^2 - closed)/(closed - 1) omega^2 of the {len(sts)} states at S = 0.05 to 2: largest miss {worst:.3f} (bar 0.12)")
    print("PASS" if not bad else f"{bad} FAILED"); return bad


def compare(paths, out):
    """(C^2 - closed)/(closed - 1) omega^2 of each state (closed: theta_0 from <y^2> at S = 0) beside the hierarchy's a(S) + nu b(S) at the same theta_0, and at S = 0.02 the relative change of C^2 - 1 itself"""
    cv = curves(); f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(["D", "omega", "theta0", "nu", "S", "state", "hierarchy", "a", "b", "rel_change_state", "rel_change_hierarchy"])
    for p in sorted(paths):
        st = State(p); th = st.theta0(); a, b, sm = cv(th)
        for S in (0.02, 0.05, 0.12, 0.3, 0.6, 1.0, 2.0, 3.0):
            m = float(a(S)) + st.nu * float(b(S)); d = st.dev(S); c.writerow([f"{st.D:g}", f"{st.w:.4f}", f"{th:.5f}", f"{st.nu:.4f}", f"{S:g}", f"{d:.4f}", f"{m:.4f}", f"{float(a(S)):.4f}", f"{float(b(S)):.4f}", f"{d / st.w ** 2:+.5f}", f"{m / st.w ** 2:+.5f}"])


def zigzag(paths, out):
    """the state's C^2 against the closed form for S < 0, at fractions of S_0 = theta_0/G(theta_0) where the series converge: (C^2 - closed) omega^2, and the shift of S_0 that would account for it, -(C^2 - closed)/closed' omega^2"""
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(["D", "omega", "theta0", "S0", "S_over_S0", "dC2_omega2", "shift_S0_omega2"])
    for p in sorted(paths):
        st = State(p); th = st.theta0(); g0 = float(G(th)); S0 = th / g0
        for fr in (-0.7, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1):
            S = fr * S0; v = st.at(S)["v"]
            if abs(v) >= 0.995: continue
            d = (st.at(S)["c"].mean() ** 2 - float(G(th + g0 * S)) / g0) * st.w ** 2; h = 1e-4 * S0; dc = (float(G(th + g0 * (S + h))) - float(G(th + g0 * (S - h)))) / (2 * h * g0)
            c.writerow([f"{st.D:g}", f"{st.w:.4f}", f"{th:.5f}", f"{S0:.4f}", f"{fr:g}", f"{d:+.4f}", f"{-d / dc:+.4f}"])


def merge(out, parts):
    rows = []
    for p in parts: rows += list(csv.reader(open(p)))[1:]
    rows.sort(key=lambda r: (float(r[0]), float(r[1]), float(r[2])))
    with open(out, "w", newline="") as f: c = csv.writer(f, lineterminator="\n"); c.writerow(["theta0", "nu", "S", "C0_sq", "closed_sq", "two_C0_C2", "C1_mean"]); c.writerows(rows)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v)
    if a[:1] == ["derive"]: sys.exit(derive("--write" in sys.argv))
    elif a[:1] == ["check"]: sys.exit(1 if check(a[1:]) else 0)
    elif a[:1] == ["zigzag"]: zigzag(a[1:], kw.get("csv", ""))
    elif a[:1] == ["compare"]: compare(a[1:], kw.get("csv", ""))
    elif a[:1] == ["hier"] and "merge" in kw: merge(kw["merge"], a[1:])
    elif a[:1] == ["hier"]: hier(kw.get("csv", ""), [float(v) for v in kw["theta0"].split(",")] if "theta0" in kw else TH0S, float(kw.get("smax", 8)))
    elif a[:2] == ["law", "table"]: law_table(kw.get("csv", ""))
    elif a[:2] == ["law", "leftover"]: law_leftover(kw.get("csv", ""))
    elif a[:2] == ["law", "gaps"]: law_gaps(a[2:])
    elif a[:2] == ["law", "start"]: law_start(kw.get("csv", ""))
    elif a[:2] == ["law", "measured"]: law_measured(a[2:], kw.get("csv", ""))
    elif a[:2] == ["law", "delta"]: law_delta(kw.get("csv", ""))
    elif a[:2] == ["law", "forecasts3"]: forecasts3(kw.get("csv", ""))
    else: sys.exit(__doc__)
