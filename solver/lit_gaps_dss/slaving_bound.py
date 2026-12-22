"""D-uniform bounds for form S's slaving solve, measured beside the proved ones (notes/SLAVING_BOUND.md, #1128).

Form S slaves B = 1/a^2 at each x to p, m, c by the periodic linear solve in theta (n = D - 2, omega = 2 pi/Delta)
    L (B - 1) = q,   L = omega d/dtheta - (n - 1) - q,   q = ((x - c) p^2 + (x + c) m^2)/x,   q = 2 m_h^2 at the horizon.
For each state this builds L at every node and at the horizon by the state's own collocation (the folded even-sector
d/dtheta of hp/form_s.py, float64), and prints the measured norms beside the bounds of the note:
  L2    1/rms(mu) <= ||L^-1||_2 <= 1/mu_min, mu = n - 1 + q      (exact on the grid: the collocation derivative is skew)
  l1_s  ||L^-1||_s <= 1/(mu_mean - ||q - mean q||_s), the weighted Fourier norm sum |f_k| e^(s|k|) (exact on the grid:
        the weight is subadditive under the grid's wrap-around)
  sup   continuous operator: ||L^-1||_inf = max B/(n - 1) and (n-1)/(n-1+q_max) <= B <= (n-1)/(n-1+q_min); the
        slaved B is solved again by integrating omega u' = mu u + q backward in theta on q's trigonometric interpolant
        (scipy Radau, independent of the matrix), and the bounds are checked on that B. The collocation's own
        infinity norm is printed, not bounded (the maximum principle is a property of the continuous operator).
  d1    dB/d(p, m, c) = L^-1 diag(B w), w = (2(x-c)p/x, 2(x+c)m/x, -(p^2-m^2)/x): L2 norm against lambda ||B w||_inf
  d2    d2B[a, b] = L^-1 (B d2q[a, b] + dq[a] dB[b] + dq[b] dB[a]) in random directions: L2 against the closed bound
  reg   q >= -(1/2)(c^2 - x^2)_+ (p + m)^2/x^2 pointwise (the form that needs only p + m = O(x^2) at the centre)
  cnode ln c(x_i) + int_{x_i}^1 f dx = 0 with f = -(n-1)(B-1)/(B x) (the c equation x c_x = (n-1) c (1/B - 1), c(1) = 1),
        the state's own p, m, c at the nodes and the horizon: ties q's sign of the c term to the state
  derive the derivation of B's equation from the two constraints (sympy), against the code's; the linearization identities
  plant  q constant and q = qbar + a cos 2 theta, with known inverses (closed form and quadrature)

Usage (from the repository root; states from ~/states, form S, eight-part numbers):
  python3 solver/lit_gaps_dss/slaving_bound.py ~/states/release_ls_h*_D*.npz [--sigma=0,0.1,0.25] [--rows=1] [--no_derive=1]
      [--einstein=1] [--mutate=flux|nm1|bound|planted] [--seed=1] [--fast=1]
  flux: q's (x - c) and (x + c) swapped (also in the symbolic comparison); nm1: 1 for n - 1; bound: the bounds use mu_max
  in place of mu_min; planted: the planted cases' exact answers moved by 1e-6. Each must exit 1.
Exits 1 if any check fails, 0 otherwise. Written by t5's agent for #1128; checks that need scipy and sympy only.
"""
import glob
import json
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
TOL = 1e-12           # slack on every proved inequality (float64 rounding of L2 and l1 norms)
CNODE_BAR = 1e-5      # cnode: relative to max |ln c|; the controls' (--mutate=flux) is 1e-3 to 1e-1 of it
CONT_BAR = 1e-6       # collocation B against the continuous B, relative to max |B - 1|
FD_BAR = 1e-5         # second-derivative formula against central differences of the slaving solve


def opts(argv):
    o = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    return [a for a in argv if not a.startswith("--")], o


# ---------------------------------------------------------------------------------------------------------- state I/O
def load(f):
    z = np.load(f, allow_pickle=False)
    meta = json.loads(str(z["meta"]))
    parts = [k for k in ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7") if k in z.files]
    return meta, sum(z[k].astype(float) for k in parts)


def dmat_even(M):
    """folded d/dtheta of the even sector on the half grid of N = 2M points, float64 (hp/form_s.py's dmat_even)"""
    N = 2 * M
    D = np.zeros((M, M))
    for i in range(M):
        for j in range(M):
            for jj in (j, j + M):
                if jj != i:
                    D[i, j] += 0.5 * (-1) ** (i - jj) / np.tan((i - jj) * np.pi / N)
    return D


def q_of(x, p, m, c, mutate=""):
    if mutate == "flux":
        return ((x + c) * p * p + (x - c) * m * m) / x
    return ((x - c) * p * p + (x + c) * m * m) / x


def fields(meta, y, mutate=""):
    """[(name, x, p, m, c, q)] for each node and the horizon (x = c = 1, q = 2 m_h^2)"""
    M, nodes = meta["M"], meta["nodes"]
    K = len(nodes)
    out = []
    for i, x in enumerate(nodes):
        o = 2 * M + 3 * M * i
        p, m, c = (y[o + j * M:o + (j + 1) * M] for j in range(3))
        out.append(("x%.3f" % x, x, p, m, c, q_of(x, p, m, c, mutate)))
    o = 2 * M + 3 * M * K
    mh = y[o:o + M]
    out.append(("SSH", 1.0, np.zeros(M), mh, np.ones(M), 2.0 * mh * mh))
    return out


# --------------------------------------------------------------------------------------------- Fourier tools (grid)
def dft_mats(M):
    """F (grid -> coefficients, l = fftfreq order) and its inverse, for the M-point half grid (theta_j = pi j/M)"""
    j = np.arange(M)
    F = np.exp(-2j * np.pi * np.outer(j, j) / M) / M
    Fi = np.exp(2j * np.pi * np.outer(j, j) / M)
    ell = np.fft.fftfreq(M, d=1.0 / M)
    ell = np.where(np.abs(ell) == M / 2, M / 2, ell)       # the Nyquist index counts as |l| = M/2
    return F, Fi, ell


def weights(M, sigma):
    """e^(sigma |k|) with k = 2 l, the theta-frequency of the l-th coefficient of a pi-periodic field"""
    ell = dft_mats(M)[2]
    return np.exp(sigma * 2.0 * np.abs(ell))


def l1norm(f, M, sigma):
    return float(np.sum(np.abs(np.fft.fft(f) / M) * weights(M, sigma)))


def l1opnorm(A, M, sigma):
    """operator norm of the grid matrix A on the weighted l1 coefficient space"""
    F, Fi, _ = dft_mats(M)
    Ah = F @ A @ Fi
    w = weights(M, sigma)
    return float(np.max((w[:, None] * np.abs(Ah)).sum(axis=0) / w))


def deriv_symbol_err(De, M):
    """the folded derivative is diagonal in the DFT basis with the symbol 2 i l (Nyquist 0): max deviation"""
    F, Fi, _ = dft_mats(M)
    sym = 2j * np.fft.fftfreq(M, d=1.0 / M)
    sym[np.abs(np.fft.fftfreq(M, d=1.0 / M)) == M / 2] = 0.0
    return float(np.abs(F @ De @ Fi - np.diag(sym)).max())


# ------------------------------------------------------------------------------ the continuous operator on a state's q
class Trig:
    """the trigonometric interpolant of the pi-periodic grid values qg (M points, theta_j = pi j/M), vectorized"""

    def __init__(self, qg):
        M = len(qg)
        self.c = np.fft.fft(qg) / M
        l = np.fft.fftfreq(M, d=1.0 / M)
        self.nyq = np.abs(l) == M / 2
        self.l = np.where(self.nyq, 0.0, l)
        self.cn = self.c[self.nyq].real.sum()
        self.c = np.where(self.nyq, 0.0, self.c)
        self.M = M

    def __call__(self, th):
        th = np.atleast_1d(np.asarray(th))
        e = np.exp(2j * np.outer(th, self.l))
        return ((e @ self.c) + self.cn * np.cos(self.M * th)).real


def trig_eval(qg, th):
    return Trig(qg)(th)


def trig_range(qg, nfine=1 << 12):
    """min and max of the interpolant over theta, refined after the fine grid"""
    T = Trig(qg)
    th = np.linspace(0.0, np.pi, nfine, endpoint=False)
    v = T(th)
    h = np.pi / nfine
    res = []
    for sgn, k in ((1.0, int(np.argmin(v))), (-1.0, int(np.argmax(v)))):
        r = minimize_scalar(lambda t: sgn * float(T(t)[0]), bounds=(th[k] - h, th[k] + h),
                            method="bounded", options=dict(xatol=1e-14))
        res.append(sgn * r.fun)
    return res[0], res[1]


def sup_of(fun, a, b, n=4096):
    """max of a smooth scalar function on [a, b]: a grid, then a bounded search about the best point"""
    th = np.linspace(a, b, n, endpoint=False)
    v = np.asarray(fun(th))
    k = int(np.argmax(v))
    h = (b - a) / n
    r = minimize_scalar(lambda t: -float(np.asarray(fun(np.array([t])))[0]), bounds=(th[k] - h, th[k] + h),
                        method="bounded", options=dict(xatol=1e-14))
    return max(float(v[k]), -float(r.fun))


def solve_cont(qg, n1, om, rhs=None, th_eval=None):
    """u = L^-1 f on the continuous operator, L = om d/dtheta - (n1 + q(theta)) with q the interpolant of qg: integrate
    om u' = mu u + f backward in theta from pi + 40 om/n1 to 0 (the backward flow contracts by e^-(n1/om) per unit theta)"""
    T = Trig(qg)
    mu = lambda t: n1 + T(t)[0]
    fq = rhs if rhs is not None else (lambda t: T(t)[0])
    ext = np.pi + 40.0 * om / n1          # the backward flow contracts by e^-40 over the extra length
    sol = solve_ivp(lambda t, u: (mu(t) * u + fq(t)) / om, (ext, 0.0), [0.0], method="Radau", rtol=1e-12, atol=1e-30,
                    dense_output=True, jac=lambda t, u: np.array([[mu(t) / om]]))
    return sol.sol, sol


def cont_B(qg, n1, om, M):
    """B on the grid and on a fine grid, from the continuous operator (B = 1 + u, L u = q)"""
    sol, _ = solve_cont(qg, n1, om)
    th = np.pi * np.arange(M) / M
    fine = np.linspace(0.0, np.pi, 2049)
    return 1.0 + sol(th)[0], 1.0 + sol(fine)[0]


def sup_norm_checks(qg, n1, om, M, rng, nrand=1):
    """for random continuous f with max |f| = 1: max |L^-1 f| <= max B/(n-1) = ||L^-1||_inf (kernel of one sign)"""
    Bg, Bf = cont_B(qg, n1, om, M)
    top = Bf.max() / n1
    worst = 0.0
    fine = np.linspace(0.0, np.pi, 1025)
    for _ in range(nrand):
        a = rng.standard_normal(6)
        f = lambda t, a=a: sum(a[2 * k] * np.cos(2 * (k + 1) * t) + a[2 * k + 1] * np.sin(2 * (k + 1) * t) for k in range(3))
        fm = max(sup_of(lambda t: f(t), 0.0, np.pi, 4096), sup_of(lambda t: -f(t), 0.0, np.pi, 4096))
        sol, _ = solve_cont(qg, n1, om, rhs=lambda t, f=f, fm=fm: f(t) / fm)
        worst = max(worst, sup_of(lambda t: np.abs(sol(t)[0]), 0.0, np.pi, 1024))
    return top, worst


def strip_check(qg, n1, om, sig):
    """lemma 2: on the line Im theta = sig the continued equation om u' = mu u + q has Re mu >= m_sig = n1 + min Re q over
    the strip; sup |u| <= sup |q| / m_sig on that line (the maximum of |u|^2 along the line). Re q is harmonic, so its
    minimum over the strip is on the boundary lines Im = 0, +-sig (Re q(theta - i y) = Re q(theta + i y))"""
    T = Trig(qg)
    th = np.linspace(0.0, np.pi, 2048, endpoint=False)
    mins = []
    for y in (0.0, sig):
        v = T(th + 1j * y)
        k = int(np.argmin(v))
        h = np.pi / 2048
        r = minimize_scalar(lambda t: float(T(np.array([t + 1j * y]))[0]), bounds=(th[k] - h, th[k] + h), method="bounded",
                            options=dict(xatol=1e-14))
        mins.append(r.fun)
    msig = n1 + min(mins)
    def qy(t):
        e = np.exp(2j * np.outer(np.atleast_1d(t + 1j * sig), T.l))
        return ((e @ T.c) + T.cn * np.cos(T.M * (t + 1j * sig)))[0]       # complex q on the line
    mu = lambda t: n1 + qy(t)
    ext = np.pi + 40.0 * om / n1

    def rhs(t, v):                      # u = v[0] + i v[1]: Radau has no complex state
        u = (mu(t) * (v[0] + 1j * v[1]) + qy(t)) / om
        return [u.real, u.imag]

    def jac(t, v):
        w = mu(t) / om
        return np.array([[w.real, -w.imag], [w.imag, w.real]])
    sol = solve_ivp(rhs, (ext, 0.0), [0.0, 0.0], method="Radau", rtol=1e-12, atol=1e-30, dense_output=True, jac=jac)
    fine = np.linspace(0.0, np.pi, 513)
    meas = sup_of(lambda t: np.array([np.hypot(*sol.sol(float(tt))) for tt in np.atleast_1d(t)]), 0.0, np.pi, 1024)
    def absq(th):
        th = np.asarray(th, dtype=float)
        e = np.exp(2j * np.outer(th + 1j * sig, T.l))
        return np.abs((e @ T.c) + T.cn * np.cos(T.M * (th + 1j * sig)))
    sq = sup_of(absq, 0.0, np.pi)
    return dict(sigma=sig, meas=meas, bound=sq / msig, msig=msig, n1_msig=n1 / msig)


# ---------------------------------------------------------------------------------------------------------------- core
def analyze(name, x, p, m, c, q, n1, om, M, De, sigmas, rng, mutate, cont=True, strip=0.25):
    """all measured and bounded quantities of one slaving solve; returns (row dict, list of failures)"""
    fails = []
    mu = n1 + q
    mumin, mumax = mu.min(), mu.max()
    if mutate == "bound":
        mumin_b = mumax
    else:
        mumin_b = mumin
    r = dict(name=name, x=x, qmin=q.min(), qmax=q.max())
    if mumin <= 0:
        return r, ["%s: mu_min = %.3g <= 0, the lemma's hypothesis fails" % (name, mumin)]
    L = om * De - np.diag(mu)
    Li = np.linalg.inv(L)
    u = Li @ q                            # B - 1, with no cancellation against 1
    B = 1.0 + u
    r["Bmin"], r["Bmax"] = u.min(), u.max()       # of B - 1
    r["umax"] = np.abs(u).max()
    r["u"] = u
    # L2: exact on the grid
    s2 = np.linalg.svd(L, compute_uv=False)
    n2 = 1.0 / s2.min()
    r["cond"] = s2.max() / s2.min()
    b2 = 1.0 / mumin_b
    lb2 = 1.0 / np.sqrt(np.mean(mu * mu))
    r["L2"] = n1 * n2
    r["L2_hi"] = n1 * b2
    r["L2_lo"] = n1 * lb2
    if not (lb2 * (1 - TOL) <= n2 <= b2 * (1 + TOL)):
        fails.append("%s: L2 norm %.15g outside [%.15g, %.15g]" % (name, n1 * n2, n1 * lb2, n1 * b2))
    # weighted l1, Neumann about the mean
    r["l1"] = []
    mbar = q.mean()
    mubar = n1 + mbar
    qt = q - mbar
    for s in sigmas:
        qs = l1norm(qt, M, s)
        meas = l1opnorm(Li, M, s)
        if qs < mubar:
            bnd = 1.0 / (mubar - qs)
            # the weighted norm of a float64 matrix carries rounding noise times e^(sigma M): allowed for
            noise = 8 * np.finfo(float).eps * M * np.exp(s * M) * np.abs(Li).max()
            if noise > 1e-6 * bnd:
                fails.append("%s: l1 sigma %g: float64 noise %.2e of the weighted norm is above 1e-6 of its bound; use a smaller sigma"
                             % (name, s, n1 * noise))
            ok = meas <= bnd * (1 + TOL) + noise
            if not ok:
                fails.append("%s: l1 sigma %g: %.15g > bound %.15g" % (name, s, n1 * meas, n1 * bnd))
        else:
            bnd = np.inf
        r["l1"].append((s, n1 * meas, n1 * bnd, qs))
    # first derivatives (L2): dB/dp, dB/dm, dB/dc, dB/dm_h at the horizon
    lam = 1.0 / mumin_b
    Bw = {}
    if name == "SSH":
        Bw["mh"] = B * 4.0 * m
    else:
        Bw["p"] = B * 2.0 * (x - c) * p / x
        Bw["m"] = B * 2.0 * (x + c) * m / x
        Bw["c"] = -B * (p * p - m * m) / x
    r["d1"] = {}
    for k, w in list(Bw.items()):
        meas = np.linalg.norm(Li * w[None, :], 2)
        bnd = lam * np.abs(w).max()
        r["d1"][k] = (meas, bnd)
        if meas > bnd * (1 + TOL) + 1e-300:
            fails.append("%s: dB/d%s L2 norm %.6g > bound %.6g" % (name, k, meas, bnd))
        # the c equation's slaved factor, x c_x/c = -(n-1)(B-1)/B: its derivative is -(n-1) (1/B^2) dB
        meas_c = np.linalg.norm((n1 / B ** 2)[:, None] * Li * w[None, :], 2)
        bnd_c = n1 * lam * np.abs(w).max() / B.min() ** 2
        r["d1"]["cx_" + k] = (meas_c, bnd_c)
        if meas_c > bnd_c * (1 + TOL) + 1e-300:
            fails.append("%s: d(x c_x/c)/d%s L2 norm %.6g > bound %.6g" % (name, k, meas_c, bnd_c))
    # second derivatives (L2), random directions; the formula against central differences of the slaving solve
    def dq(dp, dm, dc):
        if name == "SSH":
            return 4.0 * m * dm
        return (2 * (x - c) * p * dp + 2 * (x + c) * m * dm - (p * p - m * m) * dc) / x

    def d2q(a, b):
        if name == "SSH":
            return 4.0 * a[1] * b[1]
        return (2 * (x - c) * a[0] * b[0] + 2 * (x + c) * a[1] * b[1] - 2 * p * (a[0] * b[2] + a[2] * b[0])
                + 2 * m * (a[1] * b[2] + a[2] * b[1])) / x

    def slave(pp, mm, cc):
        qq = (2 * mm * mm) if name == "SSH" else q_of(x, pp, mm, cc, mutate)
        return 1.0 + np.linalg.solve(om * De - np.diag(n1 + qq), qq)

    worst_ratio, worst_fd = 0.0, 0.0
    for _ in range(4):
        a = [rng.standard_normal(M) for _ in range(3)]
        b = [rng.standard_normal(M) for _ in range(3)]
        for v in (a, b):
            mx = max(np.abs(t).max() for t in v)
            for t in v:
                t /= mx
        dqa, dqb = dq(*a), dq(*b)
        dBa, dBb = Li @ (B * dqa), Li @ (B * dqb)
        d2B = Li @ (B * d2q(a, b) + dqa * dBb + dqb * dBa)
        # central difference of d/de1 (d/de2 B) in two random directions, h = 1e-3 of the direction
        h = 1e-3
        def Bat(e1, e2):
            return slave(p + e1 * a[0] + e2 * b[0], m + e1 * a[1] + e2 * b[1], c + e1 * a[2] + e2 * b[2])
        fd = (Bat(h, h) - Bat(h, -h) - Bat(-h, h) + Bat(-h, -h)) / (4 * h * h)
        scale = max(np.linalg.norm(d2B), 1e-300)
        worst_fd = max(worst_fd, np.linalg.norm(fd - d2B) / scale)
        Binf = np.abs(B).max()
        bnd = lam * Binf * (np.linalg.norm(d2q(a, b)) + lam * (np.abs(dqa).max() * np.linalg.norm(dqb)
                                                                + np.abs(dqb).max() * np.linalg.norm(dqa)))
        worst_ratio = max(worst_ratio, np.linalg.norm(d2B) / bnd)
    r["d2_ratio"], r["d2_fd"] = worst_ratio, worst_fd
    if worst_ratio > 1 + TOL:
        fails.append("%s: second derivative L2 norm exceeds its bound (ratio %.6g)" % (name, worst_ratio))
    if worst_fd > FD_BAR:
        fails.append("%s: second-derivative formula differs from central differences by %.3g" % (name, worst_fd))
    # regularity form of q's lower bound
    if name != "SSH":
        qlb = -0.5 * np.maximum(c * c - x * x, 0.0) * (p + m) ** 2 / (x * x)
        r["qlb"] = qlb.min()
        r["reg_gap"] = (q - qlb).min()
        if (q - qlb).min() < -1e-14 * max(np.abs(q).max(), 1e-300) - 1e-300:
            fails.append("%s: q below its regularity lower bound by %.3g" % (name, (q - qlb).min()))
    # continuous operator
    if cont:
        qlo, qhi = trig_range(q)
        Bg, Bf = cont_B(q, n1, om, M)
        lo, hi = n1 / (n1 + qhi), n1 / (n1 + qlo)
        if mutate == "bound":
            hi = n1 / (n1 + qhi)
        r["cont"] = dict(qlo=qlo, qhi=qhi, Bmin=Bf.min(), Bmax=Bf.max(), lo=lo, hi=hi,
                         dcoll=np.abs(Bg - B).max() / max(np.abs(B - 1).max(), 1e-300))
        if not (lo * (1 - TOL) <= Bf.min() and Bf.max() <= hi * (1 + TOL)):
            fails.append("%s: continuous B [%.15g, %.15g] outside [%.15g, %.15g]" % (name, Bf.min(), Bf.max(), lo, hi))
        if Bf.min() <= 0:
            fails.append("%s: continuous B not positive" % name)
        if r["cont"]["dcoll"] > CONT_BAR:
            fails.append("%s: collocation B differs from the continuous B by %.3g" % (name, r["cont"]["dcoll"]))
        top, worst = sup_norm_checks(q, n1, om, M, rng)
        r["cont"]["supnorm"] = n1 * top
        r["cont"]["sup_random"] = n1 * worst
        r["cont"]["sup_hi"] = n1 / (n1 + qlo)
        if worst > top * (1 + 1e-9):
            fails.append("%s: a random f gives max|L^-1 f| = %.15g > max B/(n-1) = %.15g" % (name, n1 * worst, n1 * top))
    if cont and strip > 0:
        r["strip"] = strip_check(q, n1, om, strip)
        if r["strip"]["meas"] > r["strip"]["bound"] * (1 + 1e-9) + 1e-300:
            fails.append("%s: strip sigma %g: max|u| = %.6g > bound %.6g" % (name, strip, r["strip"]["meas"], r["strip"]["bound"]))
    r["sup_grid"] = n1 * np.abs(Li).sum(axis=1).max()
    r["Li"] = Li
    r["B"] = B
    return r, fails


def cnode_check(rows, xs, c_list, n1, M, mutate):
    """ln c(x_i) + int_{x_i}^1 f dx per theta, f = -(n-1) u/((1 + u) x) with u = B - 1: the integral of the Lagrange
    interpolant of f through the nodes and the horizon (weights from the basis polynomials, no Vandermonde solve);
    relative to max |ln c(x_i)|"""
    F = np.array([-n1 * r["u"] / (1.0 + r["u"]) / x for r, x in zip(rows, xs)])
    P = np.polynomial.polynomial
    out = []
    for i, c in enumerate(c_list):
        wts = []
        for j in range(len(xs)):
            others = [xs[k] for k in range(len(xs)) if k != j]
            poly = P.polyfromroots(others) / np.prod([xs[j] - o for o in others])
            I = P.polyint(poly)
            wts.append(P.polyval(1.0, I) - P.polyval(xs[i], I))
        res = np.array(wts) @ F
        lc = np.log(c)
        out.append(np.abs(lc + res).max() / np.abs(lc).max())
    return out


# ------------------------------------------------------------------------------------------------------ planted cases
def planted(mutate, M=32, n1=247.0, om=3.7):
    """q = q0 (constant) and q = qbar + a cos 2 theta, with answers that need no matrix: for a constant, L is diagonal in
    Fourier with symbol i om k - mu, so ||L^-1||_2 = ||L^-1||_s = 1/mu and B = (n-1)/mu; for the cosine, the Green formula
    B(th) = ((n-1)/om) int_0^inf exp(-(Mf(th+s) - Mf(th))) ds, Mf = (mubar th + (a/2) sin 2 th)/om, by quadrature"""
    from scipy.integrate import quad
    fails = []
    De = dmat_even(M)
    th = np.pi * np.arange(M) / M
    bump = 1e-6 if mutate == "planted" else 0.0
    q0 = 0.37
    L = om * De - (n1 + q0) * np.eye(M)
    Li = np.linalg.inv(L)
    exact = 1.0 / (n1 + q0) * (1 + bump)
    got2 = 1.0 / np.linalg.svd(L, compute_uv=False).min()
    gots = l1opnorm(Li, M, 0.25)
    gotB = 1.0 + (Li @ (q0 * np.ones(M)))
    if abs(got2 - exact) > 1e-13 * exact:
        fails.append("planted constant: ||L^-1||_2 = %.16g, exact %.16g" % (got2, exact))
    if abs(gots - exact) > 1e-9 * exact:
        fails.append("planted constant: l1 (sigma 0.25) norm = %.16g, exact %.16g" % (gots, exact))
    if np.abs(gotB - n1 / (n1 + q0) * (1 + bump)).max() > 1e-13:
        fails.append("planted constant: B = %.16g, exact %.16g" % (gotB[0], n1 / (n1 + q0)))
    qbar, a = 0.2, 0.9
    q = qbar + a * np.cos(2 * th)
    L = om * De - np.diag(n1 + q)
    Bc = 1.0 + np.linalg.solve(L, q)
    mubar = n1 + qbar
    Mf = lambda t: (mubar * t + 0.5 * a * np.sin(2 * t)) / om
    Bq = np.empty(M)
    for i, t in enumerate(th):
        # int_0^inf exp(-(Mf(t+s) - Mf(t))) ds, the tail beyond 60 om/mubar below e^-60
        v, _ = quad(lambda s: np.exp(-(Mf(t + s) - Mf(t))), 0.0, 60.0 * om / mubar, epsabs=1e-14, epsrel=1e-13, limit=400)
        Bq[i] = n1 / om * v * (1 + bump)
    err = np.abs(Bc - Bq).max()
    if err > 1e-10:
        fails.append("planted cosine: collocation B against the Green quadrature differs by %.3g" % err)
    sol_B = Bq.max() / n1
    sup_cont = n1 * sol_B
    if not (n1 / (n1 + qbar + a) <= Bq.min() * (1 + 1e-9) and Bq.max() <= n1 / (n1 + qbar - a) * (1 + 1e-9)):
        fails.append("planted cosine: B outside the max-principle bounds")
    return fails, dict(const_L2=n1 * got2, const_exact=n1 * exact, cos_err=err, cos_Bmax=Bq.max(),
                       cos_hi=n1 / (n1 + qbar - a), cos_supnorm=sup_cont)


# ---------------------------------------------------------------------------------------------------- symbolic checks
def derive(mutate):
    """B's equation from the two constraints, against the code's, and the linearization identities, in sympy"""
    import sympy as sp
    fails = []
    n, x, c, p, m, Aa, At, Ax, s = sp.symbols("n x c p m A A_tau A_x s", positive=True)
    # polar-areal metric -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega_n^2, scalar with G_ab = 2n (d_a phi d_b phi - ...):
    # a_t/a = 2 r phi_t phi_r (momentum, G_tr = n a_t/(r a)), r a_r/a = r^2 (Phi^2 + Pi^2) + (n-1)(1-a^2)/2 (G^t_t),
    # Phi = phi_r, Pi = a phi_t/alpha, c = alpha/a, so phi_t = c Pi; p = r(Phi+Pi), m = r(Phi-Pi); s = -t, r = x s,
    # d_t = (d_tau + x d_x)/s, r d_r = x d_x
    r = x * s
    Phi, Pi = (p + m) / (2 * r), (p - m) / (2 * r)
    mom = 2 * r * (c * Pi) * Phi                  # a_t/a
    ham = r ** 2 * (Phi ** 2 + Pi ** 2) + (n - 1) * (1 - Aa ** 2) / 2          # r a_r/a
    # (-t) a_t / a = (a_tau + x a_x)/a ,  x a_x / a = ham  =>  a_tau/a = s*mom - ham
    a_tau_over_a = sp.simplify(s * mom - ham)
    Bt = sp.simplify(-2 * a_tau_over_a / Aa ** 2)                              # B = a^-2, B_tau = -2 a_tau / a^3
    B = sp.symbols("B", positive=True)
    q = ((x - c) * p ** 2 + (x + c) * m ** 2) / x
    if mutate == "flux":
        q = ((x + c) * p ** 2 + (x - c) * m ** 2) / x
    code = ((n - 1) + q) * B - (n - 1)
    res = sp.simplify(sp.together(Bt.subs(Aa, 1 / sp.sqrt(B)) - code))
    print("derive: B_tau (from the constraints) - [(n-1) + q] B + (n-1) =", res)
    if res != 0:
        fails.append("derive: B's equation from the constraints differs from the code's")
    # linearization: d_e of  om B' = (n1 + q) B - n1  gives  L dB = B dq,  second:  L d2B = B d2q + dq1 dB2 + dq2 dB1
    th, e1, e2, om, n1 = sp.symbols("theta e1 e2 omega n1")
    Bf = sp.Function("B")(th, e1, e2)
    qf = sp.Function("q")(th, e1, e2)
    E = om * sp.diff(Bf, th) - (n1 + qf) * Bf + n1                        # = om B' - (n1 + q) B + n1 = 0
    Lop = lambda u: om * sp.diff(u, th) - (n1 + qf) * u
    d1 = sp.diff(E, e1)
    claim1 = Lop(sp.diff(Bf, e1)) - Bf * sp.diff(qf, e1)
    r1 = sp.simplify(sp.expand(d1 - claim1))
    d2 = sp.diff(E, e1, e2)
    claim2 = (Lop(sp.diff(Bf, e1, e2)) - Bf * sp.diff(qf, e1, e2) - sp.diff(qf, e1) * sp.diff(Bf, e2)
              - sp.diff(qf, e2) * sp.diff(Bf, e1))
    r2 = sp.simplify(sp.expand(d2 - claim2))
    print("derive: d_e1 E - [L dB - B dq] =", r1, "; d_e1 d_e2 E - [L d2B - B d2q - dq1 dB2 - dq2 dB1] =", r2)
    if r1 != 0 or r2 != 0:
        fails.append("derive: a linearization identity fails")
    # q and its derivatives in p, m, c; the regularity form of q
    P, Mm, C, X = sp.symbols("P M C X", real=True)
    qq = ((X - C) * P ** 2 + (X + C) * Mm ** 2) / X
    w_p, w_m, w_c = sp.diff(qq, P), sp.diff(qq, Mm), sp.diff(qq, C)
    ok_w = sp.simplify(w_p - 2 * (X - C) * P / X) == 0 and sp.simplify(w_m - 2 * (X + C) * Mm / X) == 0 \
        and sp.simplify(w_c + (P ** 2 - Mm ** 2) / X) == 0
    form = sp.Rational(1, 2) * ((P - Mm - C / X * (P + Mm)) ** 2 + (1 - C ** 2 / X ** 2) * (P + Mm) ** 2)
    ok_form = sp.simplify(qq - form) == 0
    print("derive: dq/d(p, m, c) = (2(x-c)p/x, 2(x+c)m/x, -(p^2-m^2)/x):", ok_w, "; q = 1/2[(p-m-(c/x)(p+m))^2 + (1-c^2/x^2)(p+m)^2]:", ok_form)
    if not (ok_w and ok_form):
        fails.append("derive: q's derivatives or its factored form do not match")
    # second derivatives of q
    d2pp, d2mm = sp.diff(qq, P, 2), sp.diff(qq, Mm, 2)
    d2pc, d2mc, d2cc = sp.diff(qq, P, C), sp.diff(qq, Mm, C), sp.diff(qq, C, 2)
    ok2 = (sp.simplify(d2pp - 2 * (X - C) / X) == 0 and sp.simplify(d2mm - 2 * (X + C) / X) == 0
           and sp.simplify(d2pc + 2 * P / X) == 0 and sp.simplify(d2mc - 2 * Mm / X) == 0 and d2cc == 0
           and sp.diff(qq, P, Mm) == 0)
    print("derive: second derivatives of q as in the note:", ok2)
    if not ok2:
        fails.append("derive: second derivatives of q do not match")
    # the centre: p = x p1 + x^2 p2, m = -x p1 + x^2 m2, c = c0 + c1 x (solver/dss.py's p and m equations, regular at 0)
    x_, nn = sp.symbols("x n", positive=True)
    c0, c1, p2, m2 = sp.symbols("c0 c1 p2 m2")
    P1f = sp.Function("P1")(sp.Symbol("tau"))
    tau = sp.Symbol("tau")
    pp = x_ * P1f + x_ ** 2 * p2
    mm = -x_ * P1f + x_ ** 2 * m2
    cc = c0 + c1 * x_
    cx = c1
    e_p = sp.diff(pp, tau) + (x_ - cc) * sp.diff(pp, x_) - (cx * pp - cc * pp / x_ + nn * cc * (pp + mm) / (2 * x_))
    e_m = sp.diff(mm, tau) + (x_ + cc) * sp.diff(mm, x_) - (-cx * mm + cc * mm / x_ - nn * cc * (pp + mm) / (2 * x_))
    ser = lambda e: sp.series(sp.expand(e), x_, 0, 2).removeO()
    sp_, sm_ = ser(e_p), ser(e_m)
    ok0 = sp.simplify(sp_.coeff(x_, 0)) == 0 and sp.simplify(sm_.coeff(x_, 0)) == 0
    # the order-x^0 term forces m1 = -p1: with m = x m1 + ..., the p equation's x^0 coefficient is -(n/2) c0 (p1 + m1)
    m1 = sp.Symbol("m1")
    pq = x_ * P1f + x_ ** 2 * p2
    mq = x_ * m1 + x_ ** 2 * m2
    e_p1 = sp.diff(pq, tau) + (x_ - cc) * sp.diff(pq, x_) - (cx * pq - cc * pq / x_ + nn * cc * (pq + mq) / (2 * x_))
    forced = sp.simplify(sp.expand(e_p1).subs(x_, 0) + nn * c0 * (P1f + m1) / 2) == 0
    ok0 = ok0 and forced
    sol = sp.solve([sp_.coeff(x_, 1), sm_.coeff(x_, 1)], [p2, m2], dict=True)[0]
    s2 = sp.simplify((sol[p2] + sol[m2]))
    P1d = sp.diff(P1f, tau)
    ok_s2 = sp.simplify(s2 - 2 * (P1f + P1d) / ((nn + 1) * c0)) == 0
    qser = sp.series(sp.expand((pp ** 2 + mm ** 2 - cc * (pp ** 2 - mm ** 2) / x_).subs(sol)), x_, 0, 3).removeO()
    q0_, q1_, q2_ = (sp.simplify(qser.coeff(x_, k)) for k in range(3))
    claim = 2 * (nn - 1) / (nn + 1) * (P1f - P1d / (nn - 1)) ** 2 - 2 * P1d ** 2 / ((nn - 1) * (nn + 1))
    ok_q = q0_ == 0 and q1_ == 0 and sp.simplify(q2_ - claim) == 0
    print("derive: centre: orders x^0 of both equations hold (and force m1 = -p1):", ok0, "; p2 + m2 = 2(p1 + p1')/((n+1) c0):", ok_s2,
          "; q = x^2 [2(n-1)/(n+1) (p1 - p1'/(n-1))^2 - 2 p1'^2/(n^2-1)] + O(x^3):", ok_q)
    if not (ok0 and ok_s2 and ok_q):
        fails.append("derive: the centre expansion of q differs from the note's")
    return fails


def einstein_check():
    """the two constraints against the brute-force Einstein tensor of solver/matter/struct_common.py, n = 2 and 3"""
    sys.path.insert(0, os.path.join(HERE, "..", "matter"))
    import sympy as sp
    import struct_common as sc
    fails = []
    for n in (2, 3):
        X, g, al, a, th, nv = sc.polar_areal(n)
        G = sc.einstein_diag(X, g)
        Gtt, Grr, Gtr = sc.einstein_formulas(n, al, a)
        # mixed components G^t_t = G_tt/g_tt, G^r_r = G_rr/g_rr
        r1 = sp.simplify(G[0, 0] / g[0] - Gtt)
        r2 = sp.simplify(G[1, 1] / g[1] - Grr)
        r3 = sp.simplify(G[0, 1] - Gtr)
        print("einstein n = %d: G^t_t, G^r_r, G_tr residuals:" % n, r1, r2, r3)
        if (r1, r2, r3) != (0, 0, 0):
            fails.append("einstein n = %d: formula differs from the brute-force Einstein tensor" % n)
    return fails


# ------------------------------------------------------------------------------------------------------------- driver
def cmax(res, key, fn=max):
    v = [r["cont"][key] for r in res if "cont" in r]
    return fn(v) if v else float("nan")


def main():
    files, o = opts(sys.argv[1:])
    mutate = o.get("mutate", "")
    sigmas = [float(s) for s in o.get("sigma", "0,0.1,0.25").split(",")]
    strip = float(o.get("strip", "0.25"))
    rows_out = o.get("rows", "0") == "1"
    fast = o.get("fast", "0") == "1"      # no continuous-operator solves (the controls)
    rng = np.random.default_rng(int(o.get("seed", "1")))
    allfail = []
    if o.get("no_derive", "0") != "1":
        allfail += derive(mutate)
    if o.get("einstein", "0") == "1":
        allfail += einstein_check()
    pf, pinfo = planted(mutate)
    print("planted: constant q: (n-1)||L^-1||_2 = %.15g (exact %.15g); cosine q: collocation vs Green quadrature %.2e, "
          "max B %.12g <= %.12g, (n-1)||L^-1||_inf = %.12g" % (pinfo["const_L2"], pinfo["const_exact"], pinfo["cos_err"],
                                                              pinfo["cos_Bmax"], pinfo["cos_hi"], pinfo["cos_supnorm"]))
    allfail += pf
    files = files or glob.glob(os.path.expanduser("~/states/release_ls_h*_D*.npz"))
    files = sorted(files, key=lambda f: json.loads(str(np.load(f)["meta"]))["D"])
    summary = []
    for f in files:
        meta, y = load(f)
        M, D = meta["M"], meta["D"]
        n = D - 2.0
        n1 = 1.0 if mutate == "nm1" else n - 1.0
        om = 2 * np.pi / y[-1]
        De = dmat_even(M)
        sym_err = deriv_symbol_err(De, M)
        if sym_err > 1e-10:
            allfail.append("D %g: the folded derivative is not diagonal in the DFT basis (%.3g)" % (D, sym_err))
        fl = fields(meta, y, mutate)
        res, xs = [], []
        print("\nD %.4f  M %d  Delta %.12f  omega %.9f  n-1 %.4f  file %s" % (D, M, y[-1], om, n - 1, os.path.basename(f)),
              flush=True)
        for (name, x, p, m, c, q) in fl:
            r, fl_ = analyze(name, x, p, m, c, q, n1, om, M, De, sigmas, rng, mutate, cont=not fast, strip=0.0 if fast else strip)
            allfail += ["D %g: %s" % (D, t) for t in fl_]
            res.append(r)
            xs.append(x)
            if rows_out:
                print("  %-7s q [%+.3e, %+.3e]  1-(n-1)||L^-1||_2 %.3e (bounds %.3e, %.3e)  B-1 [%+.3e, %+.3e]  cont B max %.12f"
                      "  grid inf-norm %.6f" % (name, r["qmin"], r["qmax"], 1 - r["L2"], 1 - r["L2_hi"], 1 - r["L2_lo"],
                                                r["Bmin"], r["Bmax"], r["cont"]["Bmax"] if "cont" in r else float("nan"),
                                                r["sup_grid"]), flush=True)
        # centre: q = x^2 q2 + O(x^3), q2 from p1 = lim p/x (the state's first M numbers, odd in the half period)
        N = 2 * M
        pf = np.concatenate([y[:M], -y[:M]])
        kk = np.fft.fftfreq(N, d=1.0 / N)
        kk[N // 2] = 0.0
        p1d = om * np.fft.ifft(1j * kk * np.fft.fft(pf)).real
        nn_ = n1 + 1.0
        q2 = 2 * (nn_ - 1) / (nn_ + 1) * (pf - p1d / (nn_ - 1)) ** 2 - 2 * p1d ** 2 / (nn_ ** 2 - 1)
        qc_lb = -2 * np.abs(p1d).max() ** 2 / (nn_ ** 2 - 1)
        centre = dict(q2min=q2.min(), q2max=q2.max(), lb=qc_lb, p1max=np.abs(pf).max(), p1dmax=np.abs(p1d).max(),
                      ratio=fl[0][5].max() / (fl[0][1] ** 2 * q2.max()))
        if q2.min() < qc_lb * (1 + 1e-12) - 1e-300:
            allfail.append("D %g: centre q2 below -2 max|p1'|^2/(n^2-1)" % D)
        cn = cnode_check(res, np.array(xs), [fl[i][4] for i in range(len(fl) - 1)], n1, M, mutate)
        if max(cn) > CNODE_BAR:
            allfail.append("D %g: cnode residual %.3g (relative to |ln c|) above %.0e" % (D, max(cn), CNODE_BAR))
        w = dict(D=D, n1=n - 1, qmin=min(r["qmin"] for r in res), qmax=max(r["qmax"] for r in res),
                 L2=max(r["L2"] for r in res), L2min=min(r["L2"] for r in res), L2hi=max(r["L2_hi"] for r in res),
                 L2lo=min(r["L2_lo"] for r in res), ratio2=max(r["L2"] / r["L2_hi"] for r in res), cnode=max(cn),
                 sup=cmax(res, "supnorm"), supB=cmax(res, "Bmax"),
                 supbound=cmax(res, "hi"), Bmin=cmax(res, "Bmin", min), Blo=cmax(res, "lo", min),
                 supratio=cmax(res, "Bmax") / cmax(res, "hi"),
                 uamax=max(r["umax"] for r in res), dcoll=cmax(res, "dcoll"),
                 sup_grid=max(r["sup_grid"] for r in res), d2=max(r["d2_ratio"] for r in res),
                 d2fd=max(r["d2_fd"] for r in res), cond=max(r["cond"] for r in res), delta_gain=meta.get("delta_gain"),
                 regmin=min(r["reg_gap"] for r in res if "reg_gap" in r),
                 strip=max([r["strip"]["meas"] / r["strip"]["bound"] for r in res if "strip" in r] or [np.nan]),
                 strip_m=max([r["strip"]["n1_msig"] for r in res if "strip" in r] or [np.nan]))
        w["l1"] = [(s, max(r["l1"][k][1] for r in res), max(r["l1"][k][2] for r in res),
                    max(r["l1"][k][1] / r["l1"][k][2] for r in res), max(r["l1"][k][3] for r in res))
                   for k, s in enumerate(sigmas)]
        d1 = {}
        for r in res:
            for k, (a, b) in r["d1"].items():
                d1.setdefault(k, [0.0, 0.0, 0.0])
                d1[k][0] = max(d1[k][0], a)
                d1[k][1] = max(d1[k][1], b)
                d1[k][2] = max(d1[k][2], a / b if b > 0 else 0.0)
        w["d1"] = d1
        w["centre"] = centre
        summary.append(w)
    print("\n== worst over the nodes and the horizon, per D (n1 = n - 1) ==")
    print("\nsize of q and of B - 1")
    print("%9s %9s %12s %12s %11s %13s" % ("D", "n-1", "q_min", "q_max", "(n-1) q_max", "(n-1)^2 |B-1|"))
    for w in summary:
        print("%9.2f %9.1f %+12.3e %12.3e %11.4f %13.4f" % (w["D"], w["n1"], w["qmin"], w["qmax"], w["n1"] * w["qmax"],
                                                           w["n1"] ** 2 * w["uamax"]))
    print("\nL2: (n-1)||L^-1||_2 over the nodes and the horizon: smallest measured, largest measured, lower bound "
          "(n-1)/rms(mu) (smallest), upper bound (n-1)/mu_min (largest), worst measured/bound")
    for w in summary:
        print("%9.2f  %.12f  %.12f  %.12f  %.12f  %.12f   cond(L) max %.4f" % (w["D"], w["L2min"], w["L2"], w["L2lo"], w["L2hi"],
                                                                         w["ratio2"], w["cond"]))
    print("\nweighted l1: (n-1)||L^-1||_s worst measured, its bound (worst), worst measured/bound, max ||q - mean q||_s")
    for w in summary:
        print("%9.2f  " % w["D"] + "   ".join("s=%g: %.9f %.9f %.6f (%.1e)" % t for t in w["l1"]))
    print("\ncontinuous sup norm and B: max B (= (n-1)||L^-1||_inf), its bound (n-1)/(n-1+q_min), min B, its bound "
          "(n-1)/(n-1+q_max); collocation (n-1)||L^-1||_inf; collocation B vs continuous B")
    for w in summary:
        print("%9.2f  %.12f  %.12f  %.12f  %.12f   grid %.6f   dcoll %.1e" % (
            w["D"], w["supB"], w["supbound"], w["Bmin"], w["Blo"], w["sup_grid"], w["dcoll"]))
    print("\nstrip sigma = %g: worst max|u|/bound on the line Im theta = sigma, worst (n-1)/m_sigma" % strip)
    for w in summary:
        print("%9.2f  %.9f  %.12f" % (w["D"], w["strip"], w["strip_m"]))
    print("\nfirst derivatives, worst over nodes: ||dB/dfield||_2 measured, bound, ratio; second-derivative ratio; "
          "formula against differences; regularity gap min(q - q_lb)")
    for w in summary:
        print("%9.2f  " % w["D"] + "   ".join("d%s: %.3e %.3e %.3f" % (k, v[0], v[1], v[2]) for k, v in sorted(w["d1"].items())),
              "  d2 ratio %.3f  fd %.1e  reg %.2e" % (w["d2"], w["d2fd"], w["regmin"]))
    print("\ncentre, q = x^2 q2 + O(x^3): max|p1|, max|p1'|, q2 min, q2 max, bound -2 max|p1'|^2/(n^2-1), "
          "first node's max q / (x^2 q2 max)")
    for w in summary:
        c_ = w["centre"]
        print("%9.2f  %.4f  %.4f  %+.3e  %.4e  %.3e  %.3f" % (w["D"], c_["p1max"], c_["p1dmax"], c_["q2min"], c_["q2max"],
                                                             c_["lb"], c_["ratio"]))
    print("\nc-equation check (cnode), relative residual; the state's delta_gain (meta)")
    for w in summary:
        print("%9.2f  %.2e   delta_gain %s" % (w["D"], w["cnode"], "%.3g" % w["delta_gain"] if w["delta_gain"] else "-"))
    if allfail:
        print("\nFAIL: %d checks" % len(allfail))
        for t in allfail[:40]:
            print("  -", t)
        return 1
    print("\nall checks pass (%d states)" % len(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
