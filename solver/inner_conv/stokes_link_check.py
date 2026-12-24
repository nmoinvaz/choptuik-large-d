#!/usr/bin/env python3
"""stokes_link_check.py: an independent check of proof/A_stokes_link.md at M = 1 (#364 review).

It shares no code with stokes_link.py, conv.py, conv_mp.py, lateral_np.py or inner_np.py. It shares the model's equations
(C_selection.md 4.1: L y = c sigma, L sigma = c xi y_xi + c (y^2/2 - 1) y, xi c_xi = c y^2 / 2, every product projected on its
result's harmonics: odd |mu| <= M for y and sigma, even |nu| <= M + 1 for c), which are re-derived here in u = xi^2:

    y = xi Y(u), sigma = xi^2 S(u), c = C(u), s_mu = i mu omega, G = [C S] - (1 + s) Y, E = [Y Y]/2
    2 u Y_u = G,   2 u S_u + (2 + s) S = 2 [C Y_u] + [[C E] Y],   2 C_u = [C E]
    i.e.  u^2 Z' = H(u, Z)  with  H_Y = u G / 2,  H_S = ([C G] + u (-(2 + s) S + [[C E] Y])) / 2,  H_C = u^2 [C E] / 2.

What it does, with its own recursion for the formal series (python-flint, 1200 bits), its own Newton for the zero of the
closed system (first harmonic of the coefficient of u^(J+1) = 0), its own ODE integration of the lateral sums (scipy DOP853
in double precision from the truncated series on arg u = +-3 pi/4, then the arc to the real axis) and its own linearization:

  K0  the recursion's series solves u^2 Z' = H to the truncation order (so the recursion and H are one system).
  K1  the zero agrees with the stored zero of data/stokes_link.csv (omega, A) to 1e-25 and its log10 |D_(j,1)| (j = 40..140) to 1e-5.
  K2  the linearization at the center: eigenvalues 0 (2M + 3 times) and 1/2 (M + 1 times), A_0 diagonalizable, the slow rows O(u).
  K3  at the zero the coefficients have radius about 0.104 (ratio of consecutive ones at most 40 for j 60..120).
  K4  at two points off the zero (omega and A moved by 1e-3) the coefficients grow like 2^j Gamma(j + gamma_k), gamma_k = -(b_k + 1),
      b_k from the linearization (K2), +1 because Y_1 of the fast eigenvectors is zero, fitted with corrections; the fit's amplitudes do not change between two windows.
  K5  the lateral jump Delta = Z+ - Z- at real u1 = r1^2, integrated from both sides without the symmetry Z- = reflection of Z+,
      equals 2 pi i e^(-1/(2 u1)) sum_k sum_m a_(k,m) (2 u1)^(-gamma_k + m) (no fitted constant). The limit is the m sum, cut at its
      smallest term (about 1/(4 u1) terms): the difference is 6e-4 at u1 = 0.04, 1e-4 at 0.0324, 2e-2 at 0.0625 (runs in the review). At the zero Delta is zero to the integrator's accuracy.

  K6  (mode --vacuity=data/stokes_link.csv) the criterion C3 of stokes_link.py is no test of the link at M = 1: the leave-one-out
      misfit of JD_1 = sum_k kappa_k a_k passes for a made-up function of the two parameters that vanishes at the zero. The six points
      per delta lie in a two-dimensional parameter plane, a(p) is, to first order, a real-linear map R^2 -> C^2 and kappa has two
      complex unknowns, so any first-order JD is matched exactly and only second-order terms are left (misfit of order delta).

    stokes_link_check.py [--M=1] [--r1=0.2] [--delta=1e-3] [--mutate=gamma|norm|zero|series] ; exit 1 when a check fails
    stokes_link_check.py --gamma_eps=1e-6    every exponent off by 1e-6: how far the window criterion of K4 sees it
    stokes_link_check.py --vacuity=data/stokes_link.csv [--mutate=rough]   exit 1 when the made-up function does NOT pass C3
Mutations (each must exit 1; for K6 only rough): gamma  (gamma_k = +b_k, K4 and K5),  norm  (factor pi instead of 2 pi, K5),
zero  (K3 and K5 at a point 1e-3 off the zero),  series  (the recursion's Y_(5,1) multiplied by 1 + 1e-6, K0),
rough  (K6: the made-up function is not smooth at the zero, |dp|^(1/2)).
Needs no 80-bit longdouble. About 10 min on one process."""
import csv
import math
import os
import sys
import time

import mpmath as mp
import numpy as np
from flint import acb, arb, arb_mat, ctx
from scipy.integrate import solve_ivp

here = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(here, "data", "stokes_link.csv")


class Model:
    def __init__(self, M):
        self.M = M
        self.odd = list(range(-M, M + 1, 2)); self.even = list(range(-M - 1, M + 2, 2))
        self.n = 2 * len(self.odd) + len(self.even)

    def unpack(self, Z):
        no = len(self.odd)
        return ({m: Z[i] for i, m in enumerate(self.odd)}, {m: Z[no + i] for i, m in enumerate(self.odd)},
                {n: Z[2 * no + i] for i, n in enumerate(self.even)})

    def pack(self, Y, S, C):
        return [Y[m] for m in self.odd] + [S[m] for m in self.odd] + [C[n] for n in self.even]

    def codd(self, C, X):
        """[C X] on the odd harmonics: C even, X odd"""
        return {m: sum((C[n] * X[m - n] for n in self.even if (m - n) in X), 0 * C[0]) for m in self.odd}

    def ceven(self, C, E):
        return {m: sum((C[n] * E[m - n] for n in self.even if (m - n) in E), 0 * C[0]) for m in self.even}

    def half_sq(self, Y):
        return {m: sum((Y[a] * Y[m - a] for a in self.odd if (m - a) in Y), 0 * Y[self.odd[0]]) / 2 for m in self.even}

    def H(self, u, Z, w):
        """right-hand side of u^2 Z' = H(u, Z); numbers may be float complex or mpmath"""
        Y, S, C = self.unpack(Z)
        s = {m: 1j * m * w for m in self.odd}
        CS = self.codd(C, S); G = {m: CS[m] - (1 + s[m]) * Y[m] for m in self.odd}
        CE = self.ceven(C, self.half_sq(Y)); CEY = self.codd(CE, Y); CG = self.codd(C, G)
        HY = {m: u * G[m] / 2 for m in self.odd}
        HS = {m: (CG[m] + u * (-(2 + s[m]) * S[m] + CEY[m])) / 2 for m in self.odd}
        HC = {n: u * u * CE[n] / 2 for n in self.even}
        return self.pack(HY, HS, HC)


def series(mod, A, w, J, prec):
    """coefficients Z_0 .. Z_J (lists of (Y, S, C) dicts) of the formal solution with Y_0 = (-i A, +i A), C_0 = 1.
    Order m+1 from order <= m: C_(m+1) = [C E]_m / (2 (m+1)); the S equation at order m+1 gives Y_(m+1); the Y equation gives S_(m+1)."""
    ctx.prec = prec; M = mod.M; odd, even = mod.odd, mod.even
    z = acb(0); A = arb(A) if not isinstance(A, arb) else A
    s = {m: acb(0, arb(m) * w) for m in odd}
    Y = [{m: acb(0, -A) if m == 1 else (acb(0, A) if m == -1 else z) for m in odd}]
    for m in odd:
        if abs(m) > 1: Y[0][m] = z                     # the higher harmonics of F are not given here: M = 1 only
    C = [{n: (acb(1) if n == 0 else z) for n in even}]
    Sg = [{m: (1 + s[m]) * Y[0][m] for m in odd}]
    G = [{m: z for m in odd}]; E = []; CE = []; T = []
    def conv(dst_keys, X, Yv, ka, kb):
        return {m: sum((X[a] * Yv[m - a] for a in ka if (m - a) in Yv), z) for m in dst_keys}
    for m in range(J):
        # order m of E = [Y Y]/2, [C E], [[C E] Y], T
        E.append({n: sum((sum((Y[a][p] * Y[m - a][n - p] for p in odd if (n - p) in Y[0]), z) for a in range(m + 1)), z) / 2 for n in even})
        CE.append({n: sum((sum((C[i][k] * E[m - i][n - k] for k in even if (n - k) in E[0]), z) for i in range(m + 1)), z) for n in even})
        CEY = {mu: sum((sum((CE[i][n] * Y[m - i][mu - n] for n in even if (mu - n) in Y[0]), z) for i in range(m + 1)), z) for mu in odd}
        Tm = {mu: -(2 + s[mu]) * Sg[m][mu] + CEY[mu] for mu in odd}
        # Y_(m+1) = [ m S_m - 1/2 sum_(i=1..m) [C_i G_(m+1-i)] - T_m / 2 ] / (m + 1), with G_k = 2 k Y_k
        acc = {mu: z for mu in odd}
        for i in range(1, m + 1):
            for mu in odd:
                acc[mu] += sum((C[i][n] * (2 * (m + 1 - i)) * Y[m + 1 - i][mu - n] for n in even if (mu - n) in Y[0]), z)
        Yn = {mu: (m * Sg[m][mu] - acc[mu] / 2 - Tm[mu] / 2) / (m + 1) for mu in odd}
        Y.append(Yn)
        C.append({n: CE[m][n] / (2 * (m + 1)) for n in even})
        # S_(m+1) = (2 (m+1) + 1 + s) Y_(m+1) - [C_(m+1) S_0] - sum_(i=1..m) [C_i S_(m+1-i)]
        Sn = {}
        for mu in odd:
            v = (2 * (m + 1) + 1 + s[mu]) * Yn[mu]
            v -= sum((C[m + 1][n] * Sg[0][mu - n] for n in even if (mu - n) in Y[0]), z)
            for i in range(1, m + 1):
                v -= sum((C[i][n] * Sg[m + 1 - i][mu - n] for n in even if (mu - n) in Y[0]), z)
            Sn[mu] = v
        Sg.append(Sn)
    return Y, Sg, C


def y1(Y, j): return Y[j][1]


def find_zero(mod, A0, w0, depths, prec, log):
    """Newton on (A, omega) for  Y_(J+1, 1) = 0 (one complex equation, two real unknowns), J from the list, at increasing depth"""
    ctx.prec = prec; A = arb(A0); w = arb(w0)
    h = arb(2) ** (-(prec // 3))
    def F(A_, w_):
        Y, _, _ = series(mod, A_, w_, J + 1, prec); v = Y[J + 1][1]
        return v.real, v.imag
    for J in depths:
        for it in range(12):
            f0 = F(A, w); fa = F(A + h, w); fw = F(A, w + h)
            Jm = arb_mat(2, 2, [(fa[0] - f0[0]) / h, (fw[0] - f0[0]) / h, (fa[1] - f0[1]) / h, (fw[1] - f0[1]) / h])
            Jm = arb_mat(2, 2, [x.mid() for x in (Jm[0, 0], Jm[0, 1], Jm[1, 0], Jm[1, 1])])
            d = Jm.solve(arb_mat(2, 1, [-f0[0].mid(), -f0[1].mid()]))
            A = (A + d[0, 0]).mid(); w = (w + d[1, 0]).mid()      # midpoints: balls would grow with the steps, nothing is enclosed here
            step = max(abs(d[0, 0]), abs(d[1, 0]))
            log(f"   zero J={J} it {it}: step {float(step.mid()):.2e}")
            if step < arb(2) ** (-int(0.8 * prec)) or (it > 0 and step < arb(2) ** (-int(0.5 * prec)) and J != depths[-1]):
                break
    return A, w


def tomp(z): return mp.mpc(mp.mpf(z.real.str(60, radius=False)), mp.mpf(z.imag.str(60, radius=False)))


def to_Z(mod, Y, Sg, C, j):
    return [tomp(x) for x in mod.pack(Y[j], Sg[j], C[j])]


def eval_series(mod, Y, Sg, C, u, N):
    """Z(u) = sum_(j < N) Z_j u^j in complex128 (the terms are tiny where this is used)"""
    out = np.zeros(mod.n, dtype=complex)
    for j in range(N):
        zj = mod.pack(Y[j], Sg[j], C[j]); out += np.array([complex(float(x.real.mid()), float(x.imag.mid())) for x in zj]) * u ** j
    return out


def lateral_path(mod, Z0, u0, w, r1, sgn):
    """integrate u^2 Z' = H from u0 = |u0| e^(i sgn 3 pi/4) along the ray to |u| = r1^2, then the arc to real u = r1^2"""
    phi = sgn * 3 * np.pi / 4
    def f_ray(t, z):                                           # u = t e^(i phi)
        u = t * np.exp(1j * phi); zc = z[:mod.n] + 1j * z[mod.n:]
        d = np.array(mod.H(u, list(zc), w)) / (u * u) * np.exp(1j * phi)
        return np.concatenate([d.real, d.imag])
    def f_arc(t, z):                                           # u = r1^2 e^(i t)
        u = r1 ** 2 * np.exp(1j * t); zc = z[:mod.n] + 1j * z[mod.n:]
        d = np.array(mod.H(u, list(zc), w)) / (u * u) * 1j * u
        return np.concatenate([d.real, d.imag])
    z = np.concatenate([Z0.real, Z0.imag])
    s1 = solve_ivp(f_ray, (abs(u0), r1 ** 2), z, method="DOP853", rtol=1e-13, atol=1e-18)
    assert s1.success, s1.message
    s2 = solve_ivp(f_arc, (phi, 0.0), s1.y[:, -1], method="DOP853", rtol=1e-13, atol=1e-18)
    assert s2.success, s2.message
    zz = s2.y[:, -1]; return zz[:mod.n] + 1j * zz[mod.n:]


def jump(mod, Y, Sg, C, w, r1, u0abs=0.01, N=80):
    """Delta = Z+ - Z- at u = r1^2, component Y_1; the two sides are integrated separately from the series, nothing is reflected"""
    out = []
    for sgn in (1, -1):
        u0 = u0abs * np.exp(1j * sgn * 3 * np.pi / 4)
        out.append(lateral_path(mod, eval_series(mod, Y, Sg, C, u0, N), u0, w, r1, sgn))
    k = mod.odd.index(1)
    return out[0][k] - out[1][k], out[0], out[1]


def linearization(mod, Y, Sg, C, w):
    """eigenvalues of A_0 = dH/dZ (0, a), the fast exponents b_k of the solutions e^(-1/(2u)) u^b_k, and the rank data"""
    mp.mp.dps = 60; n = mod.n
    Zs = lambda u: sum((mp.matrix(to_Z(mod, Y, Sg, C, j)) * u ** j for j in range(6)), mp.zeros(n, 1))
    wm = mp.mpf(w.str(60, radius=False))
    def Jac(u):
        Z = Zs(u); eps = mp.mpf(10) ** -25; Jm = mp.zeros(n, n)
        for c in range(n):
            Zp = list(Z); Zm = list(Z); Zp[c] += eps; Zm[c] -= eps
            hp = mod.H(u, Zp, wm); hm = mod.H(u, Zm, wm)
            for r in range(n): Jm[r, c] = (hp[r] - hm[r]) / (2 * eps)
        return Jm
    A0 = Jac(mp.mpf(0)); u1 = mp.mpf(10) ** -14; R1 = (Jac(u1) - A0) / u1
    E, VL, VR = mp.eig(A0, left=True, right=True)
    order = sorted(range(n), key=lambda i: float(mp.re(E[i])))
    E = [E[i] for i in order]; VL = mp.matrix([[VL[i, c] for c in range(n)] for i in order]); VR = mp.matrix([[VR[r, i] for i in order] for r in range(n)])
    slow = [i for i in range(n) if abs(E[i]) < 1e-20]; fast = [i for i in range(n) if abs(E[i] - 0.5) < 1e-20]
    ok = len(fast) == mod.M + 1 and len(slow) == 2 * mod.M + 3
    # fast exponents: b = eigenvalues of (l_i R1 v_j)(l_i v_j)^(-1) over the eigenspace of 1/2
    k = len(fast); L = mp.matrix([[VL[i, c] for c in range(n)] for i in fast]); V = mp.matrix([[VR[r, i] for i in fast] for r in range(n)])
    Bm = (L * V) ** -1 * (L * R1 * V)
    b = mp.eig(Bm, left=False, right=False)
    # rank of A_0 and of A_0 - 1/2: diagonalizable when rank A_0 = M + 1 and rank (A_0 - 1/2) = n - (M + 1)
    rk = lambda X: sum(1 for x in mp.svd_c(X, compute_uv=False) if x > 1e-20)
    r0 = rk(A0); rh = rk(A0 - mp.eye(n) / 2)
    # slow rows of J(u) = O(u): rows Y and C
    rows = [i for i in range(n) if i < len(mod.odd) or i >= 2 * len(mod.odd)]
    mp.mp.dps = 60; u2 = mp.mpf(10) ** -8
    slow_rows = max(abs(x) for i in rows for x in (Jac(u2)[i, :]))
    yrow = mod.odd.index(1); ycomp = max(abs(V[yrow, c]) for c in range(k))      # Y_1 of the fast eigenvectors: zero, so Y_1 carries u^(b + 1)
    return dict(ycomp=float(ycomp), eig=E, ok=ok, b=sorted(b, key=lambda x: (float(mp.im(x)), float(mp.re(x)))), rank0=r0, rankh=rh, slow_row_over_u=float(slow_rows / u2), A0=A0)


def fit_gamma(seq, gam, j0, j1, nc, prec=400):
    """least squares  seq_j / 2^j = sum_k sum_(m <= nc) a_(k,m) Gamma(j + gam_k - m),  j0 <= j <= j1; returns a[(k, m)] and the relative residual"""
    mp.mp.dps = 400
    cols = [(k, m) for k in range(len(gam)) for m in range(nc + 1)]; ref = lambda j: mp.gamma(j + mp.re(gam[0]))
    rows, rhs = [], []
    for j in range(j0, j1 + 1):
        sc = 1 / ref(j); rows.append([mp.gamma(j + gam[k] - m) * sc for k, m in cols]); rhs.append(seq[j] / mp.mpf(2) ** j * sc)
    Am = mp.matrix(rows); bm = mp.matrix(rhs); x = mp.qr_solve(Am, bm)[0]
    r = Am * x - bm; res = max(abs(r[i]) / abs(bm[i]) for i in range(len(rhs)))
    return {c: x[i] for i, c in enumerate(cols)}, float(res)


def predicted_jump(a, gam, u, nc, norm):
    """norm * i * e^(-1/(2u)) sum_k sum_(m <= nc) a_(k,m) (2u)^(-gam_k + m), the sum cut at its smallest term"""
    tot = 0
    for k in range(len(gam)):
        terms = [a[(k, m)] * (2 * u) ** (-gam[k] + m) for m in range(nc + 1)]
        mags = [abs(t) for t in terms]; mm = min(range(1, nc + 1), key=lambda i: mags[i]) if nc > 0 else 0
        tot += sum(terms[:mm + 1])
    return norm * 1j * mp.exp(-1 / (2 * mp.mpf(u))) * tot


def vacuity(path, mut, M=1):
    """K6: C3's leave-one-out misfit with the stored a_k and (i) the stored JD_1, (ii) a made-up smooth function of the parameters"""
    rows = [r for r in csv.DictReader(open(path)) if r["M"] == str(M) and r["kind"] == "point"]
    names = ["w", "D0im"] + (["D1re", "D1im"] if M == 3 else []); nq = len(names)
    off = {}
    for i, nm in enumerate(names):
        for sg in (1, -1): off[f"{nm}{'+' if sg > 0 else '-'}"] = tuple(sg if k == i else 0 for k in range(nq))
    off["w+2"] = tuple(2 if k == 0 else 0 for k in range(nq)); off["w+D0im+"] = tuple(1 if k < 2 else 0 for k in range(nq))    # in units of delta
    out = []
    for d in sorted({r["delta"] for r in rows}, key=float):
        pts = {}
        for r in rows:
            if r["delta"] == d: pts.setdefault(r["point"].split("@")[0], {})[r["quantity"]] = r["value"]
        tags = [t for t in off if t in pts]; dv = float(d)
        nk = M + 1; a = np.array([[complex(pts[t][f"a{k}"]) for k in range(nk)] for t in tags])
        jd = np.array([complex(pts[t]["JD1"]) for t in tags])
        x = np.array([off[t] for t in tags], float) * dv
        rng = np.random.default_rng(5); g = rng.normal(size=nq) + 1j * rng.normal(size=nq); q = rng.normal(size=(nq, nq)) + 1j * rng.normal(size=(nq, nq))
        fake = (x @ g) + np.einsum("pi,ij,pj->p", x, q, x)
        if mut == "rough": fake = (x @ g) * np.sqrt(np.abs(x).sum(1) / dv) * np.sign(x[:, 0] + 0.3)
        def loo(b):
            m = []
            for i in range(len(tags)):
                k = np.arange(len(tags)) != i
                kap, *_ = np.linalg.lstsq(a[k] / np.abs(b[k])[:, None], b[k] / np.abs(b[k]), rcond=None); m.append(abs(a[i] @ kap - b[i]) / abs(b[i]))
            return max(m)
        out.append((dv, loo(jd), loo(fake)))
        print(f"   delta {dv:g}: leave-one-out misfit {out[-1][1]:.1e} for the stored JD_1, {out[-1][2]:.1e} for a made-up smooth function of the two parameters")
    ok = all(m[2] < 5 * m[1] for m in out) and len(out) > 1 and 5 < out[1][2] / out[0][2] < 20     # within a factor 5 of the stored JD_1, and O(delta)
    print(("ok   " if ok else "FAIL ") + f"K6 (M = {M}) C3 cannot tell the stored JD_1 from a made-up smooth function: misfit stored / made-up " + ", ".join(f"{m[1]:.1e} / {m[2]:.1e} at {m[0]:g}" for m in out))
    sys.exit(0 if ok else 1)


def main():
    kw = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--"))
    if "vacuity" in kw: vacuity(kw["vacuity"], kw.get("mutate"), int(kw.get("M", 1)))
    M = int(kw.get("M", 1)); r1 = float(kw.get("r1", 0.2)); delta = float(kw.get("delta", 1e-3)); mut = kw.get("mutate"); prec = int(kw.get("prec", 1200))
    geps = float(kw.get("gamma_eps", 0)); J = int(kw.get("J", 260)); nc = int(kw.get("nc", 7)); fails = []; t0 = time.time()
    assert M == 1, "only M = 1 is written"
    def log(s): print(s, flush=True)
    def check(name, ok, text):
        log(("ok   " if ok else "FAIL ") + name + ": " + text)
        if not ok: fails.append(name)
    mod = Model(M); ctx.prec = prec; mp.mp.dps = 60
    with open(CSV) as f: rows = [r for r in csv.DictReader(f) if r["M"] == str(M) and r["kind"] == "zero"]
    ref = {r["quantity"]: r["value"] for r in rows}
    # ---- the zero
    A, w = find_zero(mod, ref["A"][:16], ref["omega"][:16], [20, 40, 60, 80, 100, 130, 160, 200], prec, log)
    dA = abs(A - arb(ref["A"])); dw = abs(w - arb(ref["omega"]))
    check("K1 zero", float(dA.mid()) < 1e-25 and float(dw.mid()) < 1e-25,
          f"A - A_stored = {float(dA.mid()):.1e}, omega - omega_stored = {float(dw.mid()):.1e} ({time.time() - t0:.0f} s)")
    Yz, Sz, Cz = series(mod, A, w, J, prec)
    top = lambda j: float(abs(Yz[j][1]).mid().log() / arb(10).log())
    dtop = max(abs(top(j) - float(ref[f"log10_top_j{j}"])) for j in (40, 60, 80, 100, 120, 140))
    check("K1b coefficients", dtop < 1e-5, f"log10 |D_(j,1)|, j = 40..140, against the stored values: largest difference {dtop:.1e}")
    # ---- K0: the series solves the equation
    if mut == "series": Yz[5][1] = Yz[5][1] * (1 + arb("1e-6"))
    mp.mp.dps = 80; u = mp.mpf("0.0007"); N = 70
    Zu = sum((mp.matrix(to_Z(mod, Yz, Sz, Cz, j)) * u ** j for j in range(N)), mp.zeros(mod.n, 1))
    dZ = sum((mp.matrix(to_Z(mod, Yz, Sz, Cz, j)) * (j * u ** (j - 1)) for j in range(1, N)), mp.zeros(mod.n, 1))
    wm = mp.mpf(w.str(80, radius=False)); Hv = mod.H(u, list(Zu), wm)
    res0 = max(abs(u * u * dZ[i] - Hv[i]) for i in range(mod.n)); scale = max(abs(x) for x in Hv)
    check("K0 series solves the system", res0 / scale < 1e-30, f"|u^2 Z' - H(u, Z)| / |H| = {float(res0 / scale):.1e} at u = 7e-4, Z cut at 70 terms (the last term is {float(abs(u) ** N):.0e} of Z_0 times Gamma growth)")
    # ---- K2: linearization
    lin = linearization(mod, Yz, Sz, Cz, w)
    eigs = ", ".join(f"{float(mp.re(e)):.1e}" for e in lin["eig"])
    check("K2 eigenvalues", lin["ok"] and lin["rank0"] == M + 1 and lin["rankh"] == mod.n - (M + 1) and lin["slow_row_over_u"] < 50,
          f"A_0 eigenvalues (real parts) {eigs}; rank A_0 = {lin['rank0']} (= M + 1: 0 has {mod.n - lin['rank0']} eigenvectors), rank (A_0 - 1/2) = {lin['rankh']} (= {mod.n - (M + 1)}: 1/2 has {mod.n - lin['rankh']}); the Y and C rows of dH/dZ at u = 1e-8 divided by u: {lin['slow_row_over_u']:.2f}")
    shift = 1 if lin["ycomp"] < 1e-20 else 0
    gb = [x + shift for x in lin["b"]]; gam = [-x for x in gb] if mut != "gamma" else list(gb)
    log(f"   Y_1 of the fast eigenvectors {lin['ycomp']:.1e}; exponents of Y_1: u^(b_k + {shift}), b_k + {shift} = " + ", ".join(mp.nstr(x, 12) for x in gb))
    # ---- K3 at the zero (or off it with --mutate=zero)
    if mut == "zero":
        Yq, Sq, Cq = series(mod, A * (1 + arb(delta)), w, J, prec)
    else: Yq = Yz
    ratios = [float(abs(Yq[j + 1][1] / Yq[j][1]).mid()) for j in range(60, 120)]
    rho = 1 / math.exp(sum(math.log(x) for x in ratios) / len(ratios))
    check("K3 radius at the zero", max(ratios) < 40, f"ratio of consecutive coefficients at most {max(ratios):.1f} for j 60..120 (2j would be 120..240), radius {rho:.4f}")
    # ---- K4, K5 off the zero
    pts = [("A", A * (1 + arb(delta)), w), ("w", A, w * (1 + arb(delta)))]
    norm = math.pi if mut == "norm" else 2 * math.pi
    worst_shift = 0; worst_res = 0; worst_jump = 0
    for tag, A1, w1 in pts:
        Y, Sg, C = series(mod, A1, w1, J, prec)
        lp = linearization(mod, Y, Sg, C, w1)                # the exponents belong to the point
        gb = [x + shift for x in lp["b"]]; gam = [-x + geps for x in gb] if mut != "gamma" else list(gb)     # geps: exponents wrong by a small amount (sensitivity, not a mutation)
        seq = [tomp(Y[j][1]) for j in range(J + 1)]
        a1, r_1 = fit_gamma(seq, gam, J - 70, J, nc); a2, r_2 = fit_gamma(seq, gam, J - 100, J - 30, nc)
        sh = max(float(abs(a1[(k, 0)] - a2[(k, 0)]) / max(abs(a1[(q, 0)]) for q in range(len(gam)))) for k in range(len(gam)))
        worst_shift = max(worst_shift, sh); worst_res = max(worst_res, r_1)
        gr = float(abs(Y[250][1] / Y[249][1]).mid()) / 250
        wf = float(w1.mid()); D, Zp, Zm = jump(mod, Y, Sg, C, wf, r1)
        pj = predicted_jump(a1, gam, r1 ** 2, nc, norm)
        rel = float(abs(complex(D) - complex(pj)) / abs(complex(D)))
        worst_jump = max(worst_jump, rel)
        log(f"   point {tag}+{delta:g}: ratio/j at 250 {gr:.3f}; fit residual {r_1:.1e}; amplitude change between windows {sh:.1e}; "
            f"gamma {[mp.nstr(g, 8) for g in gam]}; |a_k,0| {[float(abs(a1[(k, 0)])) for k in range(len(gam))]}; jump by integration {complex(D):.6e}, predicted {complex(pj):.6e}, relative difference {rel:.2e}  {time.time() - t0:.0f} s")
    check("K4 growth of the coefficients", worst_res < 1e-6 and worst_shift < 1e-6 and gr > 1.9,
          f"2^j Gamma(j + gamma_k) with the exponents of the linearization: residual {worst_res:.1e}, amplitude change between windows {worst_shift:.1e}, ratio/j at j = 250 {gr:.3f}")
    check("K5 jump", worst_jump < 5e-3, f"Delta (integrated on both sides) against 2 pi i e^(-1/(2u)) sum a (2u)^(-gamma + m): worst relative difference {worst_jump:.2e} at u = {r1 ** 2:g}, delta {delta:g}")
    # ---- at the zero (or one point off it) the integrated jump is zero
    pz = (A * (1 + arb(delta)), w) if mut == "zero" else (A, w)
    Yp, Sp, Cp = series(mod, pz[0], pz[1], J, prec)
    Dz, _, _ = jump(mod, Yp, Sp, Cp, float(pz[1].mid()), r1)
    Doff = abs(complex(D)); ratio = abs(complex(Dz)) / Doff
    check("K5b jump at the zero", ratio < 1e-3, f"|Delta| at the zero over |Delta| at the last point off it: {ratio:.1e} (|Delta| at the zero {abs(complex(Dz)):.1e})")
    log(f"done {time.time() - t0:.0f} s; " + ("FAILED: " + ", ".join(fails) if fails else "all checks pass"))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
