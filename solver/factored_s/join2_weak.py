"""The weak block of the projected two-series join against Theorem A(M)'s zero (#1128).

exponents   the fast mode's exponent matrix G = [F^2 .] - 3/2 - w d/dtheta of the inner system at z -> 0
            (z = x^2/n, F = half of y/xi at z = 0), its eigenvalues at Theorem A(M)'s zeros for M = 1, 3, 5,
            and each eigenvalue measured on a numerically integrated fast mode of the linearized inner system,
            whose background is inner_np's formal series. --mutate=coupling flips the sign of c - 1 in the
            linearized system and must fail.

block       the scaled Jacobian J of the join at every point of join2_proj.csv, and its Schur complement S on the
            U = (p + m)/sqrt 2 rows and the columns (sqrt n p1 without the phase harmonic, Delta); the other rows
            (W = (p - m)/sqrt 2, c, phase) are solved for the other unknowns. Checks: J's singular values split
            after the M + 1 smallest; their left vectors have at least half their weight on the U rows; and
            sigma_i(S) / sigma_i(J) lies in [1, |X| |Y|], the norms of the elimination factors
            [I; J_ll^-1 J_ls] and [I, J_sl J_ll^-1]. --mutate=rows takes the W
            rows as the small ones and must fail. One JSON per point into --out.

compare     S(n) = E n^-1 W n^-G K, K = Dk Cmap: E = E(x_l) = ((1 - x_l^2) / x_l^2)^(n/2), W the outer
            transport from the inner region to x_l (not computed), Dk = M^-1 DJ the Stokes constant's derivative
            (DJ from inner_np's jumps at xi1, M the linearized fast solutions there), Cmap = dp/d(columns). Then
            W cancels in Y(n1)^-1 Y(n2) = K^-1 (n1/n2)^G K with Y = n S / E, which has no fitted constant.
            --planted puts a made-up S = E n^-1 Q n^-G (1 + R / n) K at the same D through the same code (Q and R
            seeded random): it is to pass, with the determinant's power within 0.02 and the extrapolated row under 1e-3.
            It passes the first and misses the second at M = 3 (1.2e-3 on D 300 to 500, 5e-2 and more on windows
            holding D 200 to 300, where two modes' phases alias), so it exits 1; --mutate=lambda must miss it too.
            Also reported: the slower mode's row extrapolated in 1 / n, the local power of sigma_min / E of J and S
            against max Re lambda + 1, and the points with a gap under 10 (not counted). --mutate=second takes DJ at the second zero, --mutate=jumps takes
            the rows of DJ itself (the Jacobian of Theorem A(M)'s g) without M^-1, --mutate=lambda shifts one
            eigenvalue's real part of G by 0.5, --mutate=grid compares the grid join's S (M = 3); each must fail.

radii       the rows of V^-1 Dk Cmap at M = 3 for several radii xi1, against xi1 = 0.2.

    python3 join2_weak.py exponents
    python3 join2_weak.py block --records=I1128-proj-mm5 --out=DIR --procs=6
    python3 join2_weak.py compare --blocks=DIR --csv=join2_weak.csv
    python3 join2_weak.py compare --blocks=DIR --planted
    python3 join2_weak.py radii
"""
import argparse
import itertools
import csv
import json
import multiprocessing as mp
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "solver", "inner_stokes"))
from inner_np import Inner  # noqa: E402

GAP = 10  # a point counts when J's singular values split by this factor after the M + 1 smallest
W_INF = 2 * np.pi / 1.64389375
BOXES = {3: "A_M_box_M3_1e-10.json", 5: "A_M_box_M5_1e-13.json"}
ZERO_M1 = [2.54214804761, 0.77699401361]  # proof/A_certify.md 11.7
B_CHAIN_M1 = 1.7313 + 2.4918j  # proof/B_chain.md 2.1


def zero(M):
    """p = (A, wf, B3, C3, ...) of Theorem A(M)'s zero"""
    if M == 1:
        return ZERO_M1
    with open(os.path.join(ROOT, "solver", "proof", "data", BOXES[M])) as fh:
        return [float(x) for x in json.load(fh)["p"]]


def harmonics(p, M):
    """F = A sin t + sum B_nu sin nu t + C_nu cos nu t as coefficients of e^(i mu t)"""
    F = {1: p[0] / 2j, -1: -p[0] / 2j}
    for i, nu in enumerate(range(3, M + 1, 2)):
        B, C = p[2 + 2 * i], p[3 + 2 * i]
        F[nu], F[-nu] = (C - 1j * B) / 2, (C + 1j * B) / 2
    return F


def inner_of(p, M):
    return Inner(M, p[1] * W_INF, harmonics(p, M))


def generator(p, M):
    F, w = harmonics(p, M), p[1] * W_INF
    F2 = {}
    for a in F:
        for b in F:
            if abs(a + b) <= M + 1:
                F2[a + b] = F2.get(a + b, 0) + F[a] * F[b]
    odd = list(range(-M, M + 1, 2))
    return np.array([[F2.get(m - k, 0) - (1.5 + 1j * m * w) * (m == k) for k in odd] for m in odd]), odd


class Linear:
    """the inner system linearized in (P, Q, C), y = xi P, sigma = z Q, about inner_np's series"""

    def __init__(self, inner, J=45, mutate=None):
        self.x, self.mut, self.J, self.seen, self.mats = inner, mutate, J, {}, {}
        self.no, self.ne = int(inner.odd.sum()), int(inner.even.sum())
        self.io, self.ie = np.flatnonzero(inner.odd), np.flatnonzero(inner.even)
        self.s = 1j * inner.k * inner.w

    def background(self, z):
        if z not in self.seen:
            xi = np.sqrt(z)
            P, Q, C = self.x.unpack(self.x.series_at(xi + 0j, self.J)[0])
            if self.mut == "coupling":
                C = 2 * (self.x.k == 0) - C
            self.seen[z] = P / xi, Q / z, C
        return self.seen[z]

    def full(self, u):
        L, no = len(self.x.k), self.no
        dP, dQ, dC = np.zeros(L, complex), np.zeros(L, complex), np.zeros(L, complex)
        dP[self.io], dQ[self.io], dC[self.ie] = u[:no], u[no:2 * no], u[2 * no:]
        return dP, dQ, dC

    def phi(self, z, u):
        x, o, s = self.x, self.x.odd, self.s
        P, Q, C = self.background(z)
        dP, dQ, dC = self.full(u)
        return (x.mul(dC, Q, o) + x.mul(C, dQ, o) - (1 + s) * dP)[self.io]

    def apply(self, z, u):
        o, e, s, m = self.x.odd, self.x.even, self.s, self.x.mul
        P, Q, C = self.background(z)
        dP, dQ, dC = self.full(u)
        Phi = m(C, Q, o) - (1 + s) * P * o
        dCQ = m(dC, Q, o) + m(C, dQ, o)
        dPhi = dCQ - (1 + s) * dP
        E0, dE0 = m(P, P, e) / 2, m(P, dP, e)
        CE, dCE = m(C, E0, e), m(dC, E0, e) + m(C, dE0, e)
        a = dPhi / (2 * z)
        b = (m(dC, Phi, o) + m(C, dPhi, o) + z * (m(dCE, P, o) + m(CE, dP, o) - (2 + s) * dQ)) / (2 * z * z)
        c = dCE / 2
        return np.concatenate([a[self.io], b[self.io], c[self.ie]])

    def matrix(self, z):
        """d/dz of e^(1/(2z)) (dP, dQ, dC)"""
        if z not in self.mats:
            n = 2 * self.no + self.ne
            A = np.array([self.apply(z, col) for col in np.eye(n, dtype=complex)]).T
            self.mats[z] = A - np.eye(n) / (2 * z * z)
        return self.mats[z]


def measured(lin, lam, v, w, z, ratio=1.12):
    """ln(w.Phi(ratio z) / w.Phi(z)) / ln ratio along the fast mode started at z/2 on the eigenvector v"""
    y0 = np.concatenate([z / 2 * v, v, np.zeros(lin.ne)])
    n = len(y0)

    def real_matrix(t, y=None):  # Radau takes real systems only
        A = lin.matrix(t)
        return np.block([[A.real, -A.imag], [A.imag, A.real]])

    sol = solve_ivp(lambda t, y: real_matrix(t) @ y, (z / 2, ratio * z), np.concatenate([y0.real, y0.imag]),
                    method="Radau", jac=real_matrix, t_eval=[z, ratio * z], rtol=1e-11, atol=1e-30)
    if not sol.success:
        raise RuntimeError(sol.message)
    a, b = (w @ lin.phi(t, sol.y[:n, i] + 1j * sol.y[n:, i]) for i, t in enumerate(sol.t))
    return np.log(b / a) / np.log(ratio)


def cmd_exponents(o):
    ok, out = True, []
    for M in (1, 3, 5):
        p = zero(M)
        G, odd = generator(p, M)
        ev, vr = np.linalg.eig(G)
        vl = np.linalg.inv(vr)
        lin = Linear(inner_of(p, M), mutate=o.mutate)
        for i in sorted(range(len(ev)), key=lambda i: (ev[i].imag, ev[i].real)):
            if ev[i].imag < 0:
                continue
            zs = [0.002, 0.001, 0.0005]
            vals = [measured(lin, ev[i], vr[:, i], vl[i], z) for z in zs]
            lim = (vals[0] - 6 * vals[1] + 8 * vals[2]) / 3  # Richardson to z = 0
            err = abs(lim - ev[i])
            good = err < 1e-3
            ok &= bool(good)
            print(f"M = {M}: lambda = {ev[i].real:.6f} +- {ev[i].imag:.6f} i; integrated fast mode "
                  f"{lim.real:.6f} {lim.imag:+.6f} i, off by {err:.1e} ({'ok' if good else 'MISS'})")
            out.append(dict(M=M, re=ev[i].real, im=ev[i].imag, ode_re=lim.real, ode_im=lim.imag, err=err))
            if o.mutate and not good:
                print("EXPONENTS FAILED")
                return 1
        if M == 1:
            d = min(abs(e - B_CHAIN_M1) for e in ev)
            print(f"M = 1: distance to B_chain's 1.7313 + 2.4918 i: {d:.1e}")
            ok &= bool(d < 1e-4)
    print("EXPONENTS OK" if ok else "EXPONENTS FAILED")
    if o.json:
        with open(o.json, "w") as fh:
            json.dump(out, fh, indent=1)
    return 0 if ok else 1


# ---------------------------------------------------------------- the weak block of the join

def table():
    with open(os.path.join(HERE, "join2_proj.csv")) as fh:
        return [r for r in csv.DictReader(fh) if r["converged"] == "1"]


def small_cols(sp):
    """indices into the unknowns (p1, c0, m_h, Delta) of the small columns, in the order (1c, Delta, 3c, 3s, ...)"""
    phase = sp.o.index(1, "s")
    p1 = [i for i in range(sp.o.dim) if i != phase]
    return [p1[0], 2 * sp.o.dim + sp.e.dim] + p1[1:]


def block_point(a):
    """one record: J scaled as join2_proj's, S, singular values of both and the weak vectors' shares"""
    path, out, mutate = a
    import gmpy2
    from gmpy2 import mpfr
    import join2_mp as jm
    import join2_proj as jp
    with open(path) as fh:
        d = json.load(fh)
    jm.setprec(int(d.get("bits", 420)))
    kind = d.get("set", "theorem")
    y, D, M = jp.load_point(path, kind=kind)
    jn = jp.Join(d["D"], M, d["xl"], int(d["ks"]), int(d["K"]), kind=kind)
    no, ne = jn.no, jn.ne
    R, C = jp.scale_vectors(jn.n, no, ne)
    F, J = jn.rows(jp.from_scaled(y, jn.n, no, ne))
    Js = J * R[:, None] * C[None, :]
    half = 1 / gmpy2.sqrt(mpfr(2))
    U = (Js[:no] + Js[no:2 * no]) * half
    W = (Js[:no] - Js[no:2 * no]) * half
    rest = Js[2 * no:]
    small, large = (W, U) if mutate == "rows" else (U, W)
    A = np.concatenate([small, large, rest])
    cs = small_cols(jn.sp)
    cl = [i for i in range(jn.n_z) if i not in cs]
    Ass, Asl = A[:no][:, cs], A[:no][:, cl]
    Als, All = A[no:][:, cs], A[no:][:, cl]
    S = Ass - Asl @ jm.solve_mat(All, Als)

    # J = [I 0..]-factors: sigma_i(S) / sigma_i(J) lies in [1, |X| |Y|] for the weak values, to leading order
    X = jm.solve_mat(All, Als)
    Y = jm.solve_mat(All.T, Asl.T)
    one = np.full((no, no), mpfr(0), dtype=object)
    np.fill_diagonal(one, mpfr(1))
    normX = float(mpfr(str(jm.svd(np.concatenate([one, X]))[0][0])))
    normY = float(mpfr(str(jm.svd(np.concatenate([one, Y]))[0][0])))
    Jsv, Vt, Ul = jm.svd(A)
    Ssv = jm.svd(S)[0]
    Lsv = jm.svd(All)[0]
    L = jn.n_z
    weak = range(L - no, L)  # the no smallest, singular values descending
    right = [float(sum(mpfr(str(Vt[i, j])) ** 2 for j in cs)) for i in weak]
    left = [float(sum(mpfr(str(Ul[j, i])) ** 2 for j in range(no))) for i in weak]
    od, ed = jn.sp.o.dim, jn.sp.e.dim
    groups = dict(p1=range(od), c0=range(od, od + ed), mh=range(od + ed, 2 * od + ed), Delta=[2 * od + ed])
    carriers = [{g: float(sum(mpfr(str(Vt[i, j])) ** 2 for j in r)) for g, r in groups.items()} for i in weak]
    srt = sorted((mpfr(str(v)) for v in Jsv), reverse=True)
    ssv = sorted((mpfr(str(v)) for v in Ssv), reverse=True)
    lsv = sorted((mpfr(str(v)) for v in Lsv), reverse=True)
    name = os.path.basename(path)
    res = dict(file=name, set=kind, M=M, D=d["D"], xl=d["xl"], ks=int(d["ks"]), K=int(d["K"]), mutate=mutate,
               max_F=float(jm.maxabs(F)), J_sv=[str(v) for v in srt], S_sv=[str(v) for v in ssv],
               Jll_sv=[float(lsv[0]), float(lsv[-1])], normX=normX, normY=normY, ratio=[float(a / b) for a, b in zip(ssv, srt[-no:])],
               gap=float(srt[-no - 1] / srt[-no]), right_share=right, left_share=left, carriers=carriers,
               S=[[str(v) for v in row] for row in S], basis=[f"{k}{f}" for k, f in jn.sp.o.basis])
    with open(os.path.join(out, name), "w") as fh:
        json.dump(res, fh)
    return res


def cmd_block(o):
    os.makedirs(o.out, exist_ok=True)
    jobs = [(os.path.join(o.records, r["file"]), o.out, o.mutate) for r in table()
            if o.only is None or r["file"] in o.only.split(",")]
    with mp.get_context("spawn").Pool(o.procs) as pool:
        counted, unseparated, ok = 0, [], True
        for res in pool.imap_unordered(block_point, jobs):
            bound = res["normX"] * res["normY"]
            separated = res["gap"] >= GAP
            good = min(res["left_share"]) >= 0.5 and all(0.99 <= r <= bound for r in res["ratio"])
            if separated:
                counted, ok = counted + 1, ok and good
            else:
                unseparated.append(res["file"])
            print(f"{res['file']}: max|F| {res['max_F']:.1e}, gap {res['gap']:.1e}, sigma(S)/sigma(J) "
                  f"{min(res['ratio']):.3f} to {max(res['ratio']):.3f}, J_ll {res['Jll_sv'][1]:.2e} to "
                  f"{res['Jll_sv'][0]:.2e}, |X||Y| {res['normX']:.2f} x {res['normY']:.2f}, weak vectors' share on the small "
                  f"columns {min(res['right_share']):.3f}, rows {min(res['left_share']):.3f} "
                  + (("ok" if good else "MISS") if separated else "not separated"), flush=True)
            print("    weak right vectors on the unknowns: " + "; ".join(
                " ".join(f"{g} {v:.3f}" for g, v in c.items()) for c in res["carriers"]), flush=True)
    ok &= counted > 0
    print(f"{counted} separated points; {len(unseparated)} with a gap under {GAP}, not counted: "
          + " ".join(sorted(unseparated)))
    print("BLOCK OK" if ok else "BLOCK FAILED")
    return 0 if ok else 1


# ---------------------------------------------------------------- against Theorem A(M)'s Jacobian

# the rule's second zero: raw I1272-mac/m3_zero2.log (hier.py) and I1272-mac-mp/m5/zero.json (m7_zero_mp.py)
SECOND = {3: [3.770594553, 1.128592497, 0.280366544, 0.010353517],
          5: [3.661910241, 1.102974183, 0.280635197, 0.019459801, 0.022433980, 0.002798245]}


def jump(p, M, xi1):
    """J_mu = D+_mu(xi1) - conj D+_-mu(xi1) on the odd |mu| <= M, ascending"""
    x = inner_of(p, M)
    J = x.jumps(r1s=(xi1,), rtol=1e-13)[0][xi1]
    return J[x.odd]


def jump_jacobian(p, M, xi1, h=1e-7):
    cols = []
    for i in range(M + 1):
        d = lambda s: jump([v + s * (j == i) for j, v in enumerate(p)], M, xi1)
        cols.append((8 * (d(h) - d(-h)) - (d(2 * h) - d(-2 * h))) / (12 * h))
    return np.array(cols).T


def frobenius(lin, order=6, rho=1e-2, npts=16):
    """the fast solutions u = e^(1/(2z)) (dP, dQ, dC) = z^lam sum c_j z^j of z^2 u' = B(z) u, B a polynomial
    read off a circle: the indicial exponents and the c_j"""
    ts = rho * np.exp(2j * np.pi * np.arange(npts) / npts)
    Bs = np.array([t * t * lin.matrix(t) for t in ts])
    B = [sum(b * (rho / t) ** m for b, t in zip(Bs, ts)) / (npts * rho ** m) for m in range(order + 2)]
    no = lin.no
    U, sv, Vh = np.linalg.svd(B[0])
    if not (sv[-no] < 1e-10 * sv[0] < sv[-no - 1]):
        raise RuntimeError(f"B(0) has singular values {sv}: its kernel is not the {no} fast directions")
    ker, L = Vh[-no:].conj().T, U[:, -no:].conj().T
    pinv = Vh[:-no].conj().T @ np.diag(1 / sv[:-no]) @ U[:, :-no].conj().T
    lams, alphas = np.linalg.eig(np.linalg.solve(L @ ker, L @ B[1] @ ker))
    sols = []
    for lam, al in zip(lams, alphas.T):
        c = [ker @ al]
        for j in range(1, order + 1):
            part = pinv @ ((lam + j - 1) * c[j - 1] - sum(B[m] @ c[j - m] for m in range(1, j + 1)))
            Lj = L @ ((lam + j) * np.eye(len(part)) - B[1])
            rest = L @ sum((B[m] @ c[j + 1 - m] for m in range(2, j + 2)), np.zeros(len(part), complex))
            c.append(part + ker @ np.linalg.solve(Lj @ ker, rest - Lj @ part))
        sols.append(c)
    return lams, sols


def fast_matrix(p, M, xi1, mutate=None, z0=1e-3, order=6):
    """M(xi1): the D jump at xi1 of the fast solution with (d Phi) e^(1/(2z)) -> z^G k as z -> 0, as a matrix on k"""
    G, odd = generator(p, M)
    ev, V = np.linalg.eig(G)
    lin = Linear(inner_of(p, M), mutate=mutate)
    lams, sols = frobenius(lin, order)
    z1, n = xi1 ** 2, 2 * lin.no + lin.ne
    y0 = np.empty((n, lin.no), complex)
    for i in range(lin.no):  # in G's order, the leading Phi equal to G's eigenvector
        j = int(np.argmin(abs(lams - ev[i])))
        if abs(lams[j] - ev[i]) > 1e-6:
            raise RuntimeError(f"indicial exponent {lams[j]} against G's {ev[i]}")
        phi0 = lin.phi(1e-14, sols[j][0])
        scale = np.vdot(phi0, V[:, i]) / np.vdot(phi0, phi0)
        if np.linalg.norm(scale * phi0 - V[:, i]) > 1e-6:
            raise RuntimeError("the leading Phi is not G's eigenvector")
        y0[:, i] = scale * z0 ** ev[i] * sum(c * z0 ** m for m, c in enumerate(sols[j]))
    sol = solve_ivp(lambda t, y: (lin.matrix(t) @ y.reshape(n, lin.no)).ravel(), (z0, z1), y0.ravel(),
                    method="DOP853", t_eval=[z1], rtol=1e-11, atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    dP = sol.y[:, 0].reshape(n, lin.no)[:lin.no]
    return xi1 * np.exp(-1 / (2 * z1)) * np.linalg.solve(V.T, dP.T).T


def column_map(p, M):
    """dp / d(columns): the columns are (sqrt n p1 at 1c, Delta, then p1 at 3c, 3s, ...); the join's time is
    Theorem A's shifted by a quarter period, and wf = 1.64389375 / Delta"""
    d = [1.0, -p[1] ** 2 / 1.64389375]
    for nu in range(3, M + 1, 2):
        d += [(-1.0) ** ((nu - 1) // 2), (-1.0) ** ((nu + 1) // 2)]
    return np.diag(d)


def stokes(p, M, xi1, mutate=None):
    """Dk = M^-1 DJ"""
    return np.linalg.solve(fast_matrix(p, M, xi1, mutate), jump_jacobian(p, M, xi1))


XI1, XI2 = 0.2, 0.18  # the radii of Dk and of its check
CSV = ["file", "set", "M", "D", "gap", "separated", "ratio_max", "left_share_min", "Jll_smin", "S_sv",
       "det_power_from_previous", "low_row_sine_from_previous", "low_row_sine_times_n", "exponent_error_from_previous"]
DET_BASIS = ["1", "ln n", "ln n / n", "1 / n", "ln n / n^2", "1 / n^2"]


def mpm():
    import mpmath as mm
    mm.mp.dps = 60
    return mm


def load_blocks(folder, M, kind):
    """(n, Y = n S / E, record) by D"""
    mm, out = mpm(), []
    for name in sorted(os.listdir(folder)):
        with open(os.path.join(folder, name)) as fh:
            d = json.load(fh)
        if d["M"] != M or d["set"] != kind or d["mutate"]:
            continue
        n, xl = mm.mpf(str(d["D"])) - 2, mm.mpf(d["xl"])
        E = ((1 - xl ** 2) / xl ** 2) ** (n / 2)
        out.append((n, mm.matrix([[n * mm.mpf(v) / E for v in row] for row in d["S"]]), d))
    return sorted(out, key=lambda t: t[0])


def rows_angle(a, b):
    """the largest sine of the angle between matching rows"""
    return max(sine(u, v) for u, v in zip(a, b))


def local_power(v1, v2, n1, n2):
    mm = mpm()
    return float(mm.log(v1 / v2) / mm.log(mm.mpf(n2) / n1))


def det_power(data, terms=len(DET_BASIS)):
    """P in log |det(S / E)| = c - P log n + (corrections in ln n / n and 1 / n), by least squares"""
    mm = mpm()
    basis = [lambda n: mm.mpf(1), mm.log, lambda n: mm.log(n) / n, lambda n: 1 / n,
             lambda n: mm.log(n) / n ** 2, lambda n: 1 / n ** 2][:terms]
    X = mm.matrix([[f(n) for f in basis] for n, _, _ in data])
    y = mm.matrix([mm.log(abs(mm.det(Y / n))) for n, Y, _ in data])
    c, res = mm.qr_solve(X, y)
    return float(-c[1]), float(res)


def sine(a, b):
    return float(np.sqrt(max(0.0, 1 - abs(np.vdot(a, b)) ** 2 / np.vdot(a, a).real / np.vdot(b, b).real)))


def transfer(a, b, ev, A):
    """per mode, paired one to one by the rows: the exponent and the sine of the left eigenvector of Y1^-1 Y2
    against the mode's row of A; Im of the exponent is the branch nearest the predicted one"""
    mm = mpm()
    (n1, Y1, _), (n2, Y2, _) = a, b
    vals, R = mm.eig(mm.inverse(Y1) * Y2)
    L = mm.inverse(R)
    ratio = mm.log(n1 / n2)
    rows = [np.array([complex(L[k, i]) for i in range(L.cols)]) for k in range(len(vals))]
    sines = [[sine(A[j], row) for row in rows] for j in range(len(ev))]
    best = min(itertools.permutations(range(len(ev))), key=lambda q: sum(sines[j][k] for j, k in enumerate(q)))
    out = []
    for j, (e, k) in enumerate(zip(ev, best)):
        lam = complex(mm.log(vals[k]) / ratio)
        step = 2 * np.pi / float(abs(ratio))  # the log gives Im lambda only up to this
        lam += 1j * step * np.round((e.imag - lam.imag) / step)
        out.append((lam, sines[j][k]))
    return out


def smin_power(M, data, ev, say):
    """the local power of the smallest singular value of J / E and of S / E, on every point, against max Re lambda + 1"""
    pred = float(max(ev.real) + 1)
    vals = []
    for n, Y, d in data:
        xl = float(d["xl"])
        E = ((1 - xl ** 2) / xl ** 2) ** (float(n) / 2)
        S = np.array([[float(Y[i, j] / n) for j in range(Y.cols)] for i in range(Y.rows)])
        vals.append((float(n), float(d["J_sv"][-1]) / E, np.linalg.svd(S, compute_uv=False)[-1]))
    out = []
    say(f"M = {M}: local power of sigma_min / E, predicted {pred:.3f}")
    for (n1, j1, s1), (n2, j2, s2) in zip(vals, vals[1:]):
        pj, ps, nm = local_power(j1, j2, n1, n2), local_power(s1, s2, n1, n2), np.sqrt(n1 * n2)
        out.append(dict(D=n2 + 2, J=pj, S=ps))
        say(f"  D {n1 + 2:g} -> {n2 + 2:g}: J {pj:.3f}, S {ps:.3f}; excess x n: J {(pj - pred) * nm:.0f}, S {(ps - pred) * nm:.0f}")
    return out


def transfer_point(a, b, ev, A):
    n1, n2 = float(a[0]), float(b[0])
    modes = transfer(a, b, ev, A)
    nm = np.sqrt(n1 * n2)
    pt = dict(D=n2 + 2, n=n2, n_mid=nm, det_power=local_power(abs(mpm().det(a[1] / n1)), abs(mpm().det(b[1] / n2)), n1, n2),
              exponents=[[m[0].real, m[0].imag] for m in modes], sines=[m[1] for m in modes],
              exponent_error=[abs(m[0] - e) for m, e in zip(modes, ev)])
    line = f"  D {n1 + 2:g} -> {n2 + 2:g}: " + "; ".join(
        f"Im {ev[i].imag:.2f}: exponent {modes[i][0].real:.3f}{modes[i][0].imag:+.3f}i, row sine "
        f"{modes[i][1]:.4f}, sine x n {modes[i][1] * nm:.2f}" for i in range(len(ev)) if ev[i].imag > 0)
    return pt, line


def planted(data, ev, V, K, seed=1128):
    """a real S of the law's own form at the points' D: Y = n S / E = Q T n^-G (1 + R / n) K, where T turns the
    harmonics e^(i mu theta) (mu ascending) into cos and sin, Q and R are seeded random real in that basis, and R
    mixes the modes by amounts relative to each mode's row"""
    mm = mpm()
    rng = np.random.default_rng(seed)
    size = len(ev)
    half = size // 2
    T = np.zeros((size, size), complex)
    for j in range(half):
        minus, plus = half - 1 - j, half + j
        T[2 * j, [minus, plus]] = 1, 1
        T[2 * j + 1, [minus, plus]] = -1j, 1j
    to = lambda m: mm.matrix([[mm.mpc(complex(v)) for v in row] for row in m])
    K = (K - K[::-1].conj()) / 2  # DJ is i times a real function's harmonics, to rounding
    V_, T_, K_ = to(V), to(T), to(1j * K)
    Vi, Ti = mm.inverse(V_), mm.inverse(T_)
    A_ = Vi * K_
    norms = [mm.norm(mm.matrix([A_[i, j] for j in range(size)])) for i in range(size)]
    Q = to(rng.standard_normal((size, size)))
    R0 = Vi * (Ti * to(3 * rng.standard_normal((size, size))) * T_) * V_
    R = mm.matrix([[R0[i, j] * norms[i] / norms[j] for j in range(size)] for i in range(size)])
    out = []
    for n, _, d in data:
        N = mm.diag([mm.power(n, -mm.mpc(complex(e))) for e in ev])
        Y = Q * T_ * V_ * N * (mm.eye(size) + R / n) * A_
        big = max(abs(Y[i, j]) for i in range(size) for j in range(size))
        assert all(abs(Y[i, j].imag) < 1e-9 * big for i in range(size) for j in range(size)), "planted S not real"
        out.append((n, mm.matrix([[Y[i, j].real for j in range(size)] for i in range(size)]), d))
    return out


def extrapolate_row(data, A, low, say):
    """one mode's row, scaled to 1 at its largest entry, taken to n = infinity linearly in 1 / n from two neighboring
    transfers, for the last three such windows"""
    mm = mpm()
    k0 = int(np.argmax(abs(A[low])))
    target = A[low] / A[low][k0]
    pts = []
    for (n1, Y1, _), (n2, Y2, _) in zip(data, data[1:]):
        L = mm.inverse(mm.eig(mm.inverse(Y1) * Y2)[1])
        rows = [np.array([complex(L[k, i]) for i in range(L.cols)]) for k in range(L.rows)]
        v = min(rows, key=lambda r: sine(A[low], r))
        pts.append((float(mm.sqrt(n1 * n2)), float(n1) + 2, float(n2) + 2, v / v[k0]))
    out = []
    for (na, first, _, va), (nb, _, last, vb) in list(zip(pts, pts[1:]))[-3:]:
        v = (nb * vb - na * va) / (nb - na)
        out.append(dict(D=[first, last], sine=sine(target, v), entry_error=float(max(abs(v - target)))))
        say(f"  row extrapolated in 1 / n, D {first:g} to {last:g}: sine {out[-1]['sine']:.2e}, "
            f"largest entry error {out[-1]['entry_error']:.2e}")
    return out


def compare_one(M, data, ev, A, say, resolved):
    """the determinant power and the transfer test; A = V^-1 K, the Stokes rows of the modes"""
    sep = [t for t in data if t[2]["gap"] >= GAP]
    pred = float(sum(ev.real + 1))
    fits = [det_power(sep[drop:]) for drop in (0, 1, 2)] + [det_power(sep, terms=4)]
    P, spread = fits[0][0], max(abs(f[0] - fits[0][0]) for f in fits[1:])
    say(f"M = {M}: det(S/E) on {len(sep)} separated points, D {float(sep[0][0]) + 2:g} to {float(sep[-1][0]) + 2:g}: "
        f"power {P:.4f} (predicted {pred:.4f}); fits without the first one or two points and with four terms: "
        + ", ".join(f"{f[0]:.4f}" for f in fits[1:]) + f"; largest residual norm {max(f[1] for f in fits):.1e}")
    res = dict(M=M, det_power=P, det_power_predicted=pred, det_power_spread=spread,
               det_fits=[list(f) for f in fits], points=[])
    failed = [] if abs(P - pred) < 0.1 else ["det"]
    low = int(min((i for i in range(len(ev)) if ev[i].imag > 0), key=lambda i: ev[i].imag))
    for k in range(1, len(sep)):
        pt, line = transfer_point(sep[k - 1], sep[k], ev, A)
        res["points"].append(pt)
        if resolved:
            say(line)
    for k in range(1, len(data)):
        if resolved and min(data[k - 1][2]["gap"], data[k][2]["gap"]) < GAP and data[k][0] > sep[-1][0]:
            say(transfer_point(data[k - 1], data[k], ev, A)[1] + "  (not separated, not counted)")
    if resolved:
        res["row_extrapolated"] = extrapolate_row(sep, A, low, say)
    res["smin"] = smin_power(M, data, ev, say)
    res["low_mode"] = low
    return res, failed


def rows_verdict(res, ev):
    """the slow-harmonic row: its sine falls like 1/n; every exponent closes in on the predicted one"""
    low, pts = res["low_mode"], res["points"]
    last = pts[-4:]
    xn = [pt["sines"][low] * pt["n_mid"] for pt in last]
    failed = []
    if not (last[-1]["sines"][low] < 0.03 and max(xn) < 1.25 * min(xn)):
        failed.append("row")
    early = min(pts, key=lambda pt: abs(pt["n_mid"] - 150))
    if not all(b < 0.3 and b < a for a, b in zip(early["exponent_error"], pts[-1]["exponent_error"])):
        failed.append("exponents")
    return failed, xn


def write_csv(path, blocks, results):
    rows = []
    for res in results:
        low = res["low_mode"]
        for kind in ("theorem", "grid"):
            pts = {round(pt["D"], 6): pt for pt in res["points"]} if kind == "theorem" else {}
            for n, Y, d in load_blocks(blocks, res["M"], kind):
                pt = pts.get(round(float(n) + 2, 6))
                sv = np.linalg.svd(np.array([[float(Y[i, j] / n) for j in range(Y.cols)] for i in range(Y.rows)]),
                                   compute_uv=False)
                rows.append([d["file"], kind, res["M"], d["D"], f"{d['gap']:.3g}", int(d["gap"] >= GAP),
                             f"{max(d['ratio']):.4g}", f"{min(d['left_share']):.3g}", f"{d['Jll_sv'][-1]:.4g}",
                             " ".join(f"{v:.6e}" for v in sv)]
                            + ([f"{pt['det_power']:.6g}"] if pt else [""])
                            + ([f"{pt['sines'][low]:.4g}", f"{pt['sines'][low] * pt['n_mid']:.4g}",
                                f"{max(pt['exponent_error']):.4g}"] if pt and res["Dk_rows_angle"] < 1e-2 else [""] * 3))
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(CSV)
        w.writerows(rows)


def cmd_radii(o):
    """the two modes' rows of V^-1 Dk Cmap (Im lambda > 0) at several radii xi1 against XI1; Dk does not depend
    on xi1, so what differs is the error of double precision"""
    p = zero(3)
    G, _ = generator(p, 3)
    ev, V = np.linalg.eig(G)
    low, high = sorted((i for i in range(len(ev)) if ev[i].imag > 0), key=lambda i: ev[i].imag)
    ref = None
    for xi1 in (XI1, 0.18, 0.19, 0.21, 0.22, 0.24):
        rows = np.linalg.solve(V, stokes(p, 3, xi1) @ column_map(p, 3))[[low, high]]
        ref = rows if ref is None else ref
        print(f"M = 3, xi1 {xi1}: sine against xi1 {XI1}: Im {ev[low].imag:.2f} {sine(ref[0], rows[0]):.2e}, "
              f"Im {ev[high].imag:.2f} {sine(ref[1], rows[1]):.2e}", flush=True)
    return 0


def cmd_compare(o):
    mutate, results, failures = o.mutate, [], []
    say = lambda line: print(line, flush=True)
    for M in (3, 5):
        p = zero(M)
        G, odd = generator(p, M)
        ev, V = np.linalg.eig(G)
        M1 = fast_matrix(p, M, XI1)
        dJ = jump_jacobian(p, M, XI1)
        A = np.linalg.solve(V, np.linalg.solve(M1, dJ) @ column_map(p, M))
        ang = rows_angle(A, np.linalg.solve(V, stokes(p, M, XI2) @ column_map(p, M)))
        resolved = bool(ang < 1e-2)
        say(f"M = {M}: the rows of the Stokes derivative at xi1 = {XI1} and {XI2} differ in direction by {ang:.1e}: "
            f"{'resolved' if resolved else 'NOT RESOLVED in double precision, no row test'}")
        truth = ev, V, np.linalg.solve(M1, dJ) @ column_map(p, M)  # for --planted, before any mutation
        if mutate == "second":
            A = np.linalg.solve(V, np.linalg.solve(M1, jump_jacobian(SECOND[M], M, XI1)) @ column_map(SECOND[M], M))
        if mutate == "jumps":
            A = np.linalg.solve(V, dJ @ column_map(p, M))
        if mutate == "lambda":
            i = int(np.argmax(ev.imag))
            j = int(np.argmin(abs(ev - ev[i].conj())))
            ev = ev.copy()
            ev[[i, j]] += 0.5
        data = load_blocks(o.blocks, M, "grid" if mutate == "grid" else "theorem")
        if not data:
            continue
        if data[0][1].rows != len(ev):
            say(f"M = {M}: these points have {data[0][1].rows} weak directions, not {len(ev)}: MISS")
            failures.append(f"M{M} size")
            continue
        if o.planted:
            data = planted(data, *truth)
        res, failed = compare_one(M, data, ev, A, say, resolved)
        if o.planted:
            if abs(res["det_power"] - res["det_power_predicted"]) >= 0.02:
                failed.append("planted det")
            if resolved and res["row_extrapolated"][-1]["sine"] >= 1e-3:
                failed.append("planted extrapolation")
        res["Dk_rows_angle"] = float(ang)
        if M == 3:
            bad, xn = rows_verdict(res, ev)
            failed += bad
            res["low_row_sine_times_n"] = xn
        failures += [f"M{M} {f}" for f in failed]
        results.append(res)
        say(f"M = {M}: " + (("ok" if resolved else "ok (determinant only)") if not failed else "MISS " + " ".join(failed)))
    ok = bool(results) and not failures
    print("COMPARE OK" if ok else "COMPARE FAILED: " + ", ".join(failures))
    if o.json:
        with open(o.json, "w") as fh:
            json.dump(results, fh, indent=1)
    if o.csv and not mutate and not o.planted:
        write_csv(o.csv, o.blocks, results)
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["exponents", "block", "compare", "radii"])
    ap.add_argument("--mutate", choices=["coupling", "rows", "second", "jumps", "lambda", "grid"])
    ap.add_argument("--planted", action="store_true", help="compare: a made-up S with known answer")
    ap.add_argument("--json")
    ap.add_argument("--csv", help="compare: write the table of points")
    ap.add_argument("--records", help="the point records of join2_proj.csv (raw data, folder I1128-proj-mm5)")
    ap.add_argument("--out", help="folder for one JSON per point")
    ap.add_argument("--blocks", help="compare: the folder block wrote")
    ap.add_argument("--only", help="comma-separated record names")
    ap.add_argument("--procs", type=int, default=1)
    o = ap.parse_args()
    return dict(exponents=cmd_exponents, block=cmd_block, compare=cmd_compare, radii=cmd_radii)[o.cmd](o)


if __name__ == "__main__":
    sys.exit(main())
