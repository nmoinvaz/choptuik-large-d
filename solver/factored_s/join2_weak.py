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
            --mutate=second takes DJ at the second zero, --mutate=lambda shifts one eigenvalue's real part of G
            by 0.5, --mutate=grid compares the grid join's S (M = 3); each must fail.

    python3 join2_weak.py exponents
    python3 join2_weak.py compare --blocks=DIR
    python3 join2_weak.py block --records=I1128-proj-mm5 --out=DIR --procs=6
"""
import argparse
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
        L, no, ne = len(self.x.k), self.no, self.ne
        dP, dQ, dC = np.zeros(L, complex), np.zeros(L, complex), np.zeros(L, complex)
        dP[self.io], dQ[self.io], dC[self.ie] = u[:no], u[no:2 * no], u[2 * no:]
        return dP, dQ, dC

    def phi(self, z, u):
        x, o, s = self.x, self.x.odd, self.s
        P, Q, C = self.background(z)
        dP, dQ, dC = self.full(u)
        return (x.mul(dC, Q, o) + x.mul(C, dQ, o) - (1 + s) * dP)[self.io]

    def apply(self, z, u):
        x, o, e, s, m = self.x, self.x.odd, self.x.even, self.s, self.x.mul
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
            lim = np.polyfit(zs, vals, 2)[-1]  # extrapolation in z, not a quoted fit of data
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
    srt = sorted((mpfr(str(v)) for v in Jsv), reverse=True)
    ssv = sorted((mpfr(str(v)) for v in Ssv), reverse=True)
    lsv = sorted((mpfr(str(v)) for v in Lsv), reverse=True)
    name = os.path.basename(path)
    res = dict(file=name, set=kind, M=M, D=d["D"], xl=d["xl"], ks=int(d["ks"]), K=int(d["K"]), mutate=mutate,
               max_F=float(jm.maxabs(F)), J_sv=[str(v) for v in srt], S_sv=[str(v) for v in ssv],
               Jll_sv=[float(lsv[0]), float(lsv[-1])], normX=normX, normY=normY, ratio=[float(a / b) for a, b in zip(ssv, srt[-no:])],
               gap=float(srt[-no - 1] / srt[-no]), right_share=right, left_share=left,
               S=[[str(v) for v in row] for row in S], basis=[f"{k}{f}" for k, f in jn.sp.o.basis])
    with open(os.path.join(out, name), "w") as fh:
        json.dump(res, fh)
    return res


def cmd_block(o):
    os.makedirs(o.out, exist_ok=True)
    jobs = [(os.path.join(o.records, r["file"]), o.out, o.mutate) for r in table()
            if o.only is None or r["file"] in o.only.split(",")]
    with mp.get_context("spawn").Pool(o.procs) as pool:
        ok = bool(jobs)
        for res in pool.imap_unordered(block_point, jobs):
            bound = res["normX"] * res["normY"]
            good = (res["gap"] >= 10 and min(res["left_share"]) >= 0.5
                    and all(0.99 <= r <= bound for r in res["ratio"]))
            ok &= good
            print(f"{res['file']}: max|F| {res['max_F']:.1e}, gap {res['gap']:.1e}, sigma(S)/sigma(J) "
                  f"{min(res['ratio']):.3f} to {max(res['ratio']):.3f}, J_ll {res['Jll_sv'][1]:.2e} to "
                  f"{res['Jll_sv'][0]:.2e}, |X||Y| {res['normX']:.2f} x {res['normY']:.2f}, weak vectors' share on the small "
                  f"columns {min(res['right_share']):.3f}, rows {min(res['left_share']):.3f} "
                  f"{'ok' if good else 'MISS'}", flush=True)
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


XI1, XI2 = 0.2, 0.22  # the radii of Dk and of its check
CSV = ["file", "set", "M", "D", "gap", "separated", "ratio_max", "left_share_min", "Jll_smin", "S_sv",
       "det_power_from_previous", "R_change_from_previous", "R_error", "transfer_error_from_previous"]


def neville(xs, ys):
    """the polynomial through (xs, ys) at 0"""
    ys = list(ys)
    for m in range(1, len(xs)):
        ys = [(xs[i + m] * ys[i] - xs[i] * ys[i + 1]) / (xs[i + m] - xs[i]) for i in range(len(xs) - m)]
    return ys[0]


def load_blocks(folder, M, kind):
    import mpmath as mm
    mm.mp.dps = 60
    out = []
    for name in sorted(os.listdir(folder)):
        with open(os.path.join(folder, name)) as fh:
            d = json.load(fh)
        if d["M"] != M or d["set"] != kind or d["mutate"]:
            continue
        n, xl = mm.mpf(str(d["D"])) - 2, mm.mpf(d["xl"])
        E = ((1 - xl ** 2) / xl ** 2) ** (n / 2)
        S = np.array([[float(n * mm.mpf(v) / E) for v in row] for row in d["S"]])
        out.append((float(n), S, d))
    return sorted(out, key=lambda t: t[0])


def rows_angle(a, b):
    """the largest sine of the angle between matching rows"""
    return max(np.sqrt(max(0.0, 1 - abs(np.vdot(u, v)) ** 2 / np.vdot(u, u).real / np.vdot(v, v).real))
               for u, v in zip(a, b))


def local_power(v1, v2, n1, n2):
    return float(np.log(v1 / v2) / np.log(n2 / n1))


def compare_one(M, data, K, ev, V, say):
    """the three tests of Y(n) = n S/E = R diag(n^-lambda) V^-1 K; K in the columns of S"""
    A = np.linalg.solve(V, K)
    ns = np.array([n for n, _, _ in data])
    R = [Y @ np.linalg.solve(A, np.diag(n ** ev)) for n, Y, _ in data]
    Rinf = neville(list(1 / ns[-3:]), R[-3:])
    Rbefore = neville(list(1 / ns[-4:-1]), R[-4:-1])
    model = lambda n: (Rinf @ np.diag(n ** -ev) @ A).real / n
    size = np.linalg.norm(Rinf)
    det_pred = float(sum(ev.real + 1))
    pts = []
    for k, (n, Y, d) in enumerate(data):
        pt = dict(D=n + 2, n=n, sv=(np.linalg.svd(Y / n, compute_uv=False)).tolist(),
                  R_error=float(np.linalg.norm(R[k] - Rinf) / size),
                  R_entry_error=float(abs(R[k] / Rinf - 1).max()))
        if k:
            n1, Y1 = data[k - 1][0], data[k - 1][1]
            T = np.linalg.solve(Y1, Y)
            pred = np.linalg.solve(A, np.diag((n1 / n) ** ev) @ A)
            pt["transfer_error"] = float(np.linalg.norm(T - pred.real) / np.linalg.norm(pred.real))
            pt["transfer_imag_of_pred"] = float(np.linalg.norm(pred.imag) / np.linalg.norm(pred))
            lam = np.log(np.linalg.eigvals(T).astype(complex)) / np.log(n1 / n)
            step = 2 * np.pi / np.log(n / n1)  # log eig gives Im lambda only up to this: take the nearest
            near = [min((v + 1j * step * m for m in range(-3, 4)), key=lambda w: min(abs(w - e) for e in ev))
                    for v in lam]
            pt["exponents"] = [[float(v.real), float(v.imag)] for v in sorted(near, key=lambda v: (v.imag, v.real))]
            pt["R_change"] = float(np.linalg.norm(R[k] - R[k - 1]) / size)
            pt["det_power"] = local_power(abs(np.linalg.det(Y1 / n1)), abs(np.linalg.det(Y / n)), n1, n)
            sm = lambda Z: np.linalg.svd(Z, compute_uv=False)[-1]
            pt["smin_power"] = local_power(sm(Y1 / n1), sm(Y / n), n1, n)
            pt["smin_power_model"] = local_power(sm(model(n1)), sm(model(n)), n1, n)
            say(f"  D {n1 + 2:g} -> {n + 2:g}: transfer {pt['transfer_error']:.2e}, R change {pt['R_change']:.2e}; "
                f"det power {pt['det_power']:.4f} (predicted {det_pred:.4f}); smin power {pt['smin_power']:.3f} "
                f"(model {pt['smin_power_model']:.3f}); exponents "
                + " ".join(f"{a:.3f}{b:+.3f}i" for a, b in pt["exponents"] if b > 0))
        pts.append(pt)
    res = dict(M=M, det_power_predicted=det_pred, Rinf_cond=float(np.linalg.cond(Rinf)),
               Rinf_change=float(np.linalg.norm(Rinf - Rbefore) / size),
               Rinf=[[[float(v.real), float(v.imag)] for v in row] for row in Rinf], points=pts)
    say(f"  R limit from the last 3 points: moves by {res['Rinf_change']:.2e} if the last point is left out, "
        f"condition number {res['Rinf_cond']:.3g}")
    for pt in pts:
        if pt["D"] in (200, 500, 1000):
            say(f"  D {pt['D']:g}: |R - limit|/|limit| = {pt['R_error']:.2e}, times n {pt['n'] * pt['R_error']:.2f}; "
                f"largest entry ratio off 1 by {pt['R_entry_error']:.2e}, times n {pt['n'] * pt['R_entry_error']:.2f}")
    # each measure must fall with n: at the last pair below 3 percent and below a quarter of the first
    bad = [key for key in ("transfer_error", "R_change")
           if not (pts[-1][key] < 0.03 and pts[-1][key] < pts[1][key] / 4)]
    res["failed"] = bad
    say(f"M = {M}: transfer {pts[1]['transfer_error']:.2e} at the first pair, {pts[-1]['transfer_error']:.2e} at the "
        f"last; R change {pts[1]['R_change']:.2e}, {pts[-1]['R_change']:.2e} {'MISS' if bad else 'ok'}")
    return res


def write_csv(path, blocks, results):
    rows = []
    for res in results:
        for kind in ("theorem", "grid"):
            pts = {round(pt["D"], 6): pt for pt in res["points"]} if kind == "theorem" else {}
            for n, Y, d in load_blocks(blocks, res["M"], kind):
                pt = pts.get(round(n + 2, 6), {})
                sv = np.linalg.svd(Y / n, compute_uv=False)
                rows.append([d["file"], kind, res["M"], d["D"], f"{d['gap']:.3g}", int(d["gap"] >= 10),
                             f"{max(d['ratio']):.4g}", f"{min(d['left_share']):.3g}", f"{d['Jll_sv'][-1]:.4g}",
                             " ".join(f"{v:.6e}" for v in sv)]
                            + [f"{pt[k]:.6g}" if k in pt else ""
                               for k in ("det_power", "R_change", "R_error", "transfer_error")])
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(CSV)
        w.writerows(rows)


def cmd_compare(o):
    mutate, results = o.mutate, []
    ok = True
    say = lambda line: print(line, flush=True)
    for M in (3, 5):
        p = zero(M)
        G, odd = generator(p, M)
        ev, V = np.linalg.eig(G)
        M1 = fast_matrix(p, M, XI1)
        K = np.linalg.solve(M1, jump_jacobian(p, M, XI1))
        K2 = stokes(p, M, XI2)
        ang = rows_angle(np.linalg.solve(V, K), np.linalg.solve(V, K2))
        good = bool(ang < 1e-2)
        ok &= good
        say(f"M = {M}: the rows of Dk at xi1 = {XI1} and {XI2} differ in direction by {ang:.1e} "
            f"{'ok' if good else 'MISS'}")
        if mutate == "second":
            K = np.linalg.solve(M1, jump_jacobian(SECOND[M], M, XI1))
        K = K @ column_map(p, M)
        if mutate == "lambda":
            i = int(np.argmax(ev.imag))
            j = int(np.argmin(abs(ev - ev[i].conj())))
            ev = ev.copy()
            ev[[i, j]] += 0.5
        data = load_blocks(o.blocks, M, "grid" if mutate == "grid" else "theorem")
        if not data:
            say(f"M = {M}: no points")
            continue
        res = compare_one(M, data, K, ev, V, say)
        res["Dk_rows_angle"] = float(ang)
        ok &= not res["failed"]
        results.append(res)
    ok &= bool(results)
    print("COMPARE OK" if ok else "COMPARE FAILED")
    if o.json:
        with open(o.json, "w") as fh:
            json.dump(results, fh, indent=1)
    if o.csv and not mutate:
        write_csv(o.csv, o.blocks, results)
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["exponents", "block", "compare"])
    ap.add_argument("--mutate", choices=["coupling", "rows", "second", "lambda", "grid"])
    ap.add_argument("--json")
    ap.add_argument("--csv", help="compare: write the table of points")
    ap.add_argument("--records", help="the point records of join2_proj.csv (raw data, folder I1128-proj-mm5)")
    ap.add_argument("--out", help="folder for one JSON per point")
    ap.add_argument("--blocks", help="compare: the folder block wrote")
    ap.add_argument("--only", help="comma-separated record names")
    ap.add_argument("--procs", type=int, default=1)
    o = ap.parse_args()
    return dict(exponents=cmd_exponents, block=cmd_block, compare=cmd_compare)[o.cmd](o)


if __name__ == "__main__":
    sys.exit(main())
