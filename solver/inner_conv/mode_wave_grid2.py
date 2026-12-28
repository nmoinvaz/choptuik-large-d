#!/usr/bin/env python3
"""mode_wave_grid2.py: tensor-type and vector-type modes of the echoing solution 1 on a grid in x, D = 4 to 10 (#1335, proof/A_all_modes_wave_grid.md).

The method of mode_scalar_grid.py (the background on the nodes of dss.py's state, its x-derivatives from the field equations, the map z = s / (s + beta), s = x^2, shift-and-invert, stability under two other grids)
for the two wave equations of mode_tensor.py and mode_vector.py. Both are R_T1 = 0 with the metric functions c = alpha / a and a of the background (mode_tensor.py `eqs` check 2, mode_vector.py `eqs` check 4):
    x^(-p) d_x(x^p c d_x psi) - (d_tau + x d_x + 1) Pi - c a^2 Lam psi / x^2 = 0,        Pi = (d_tau psi + x d_x psi) / c.
    tensor: psi = e^(lam tau) x^l f(tau, s), p = n, Lam = l (l + n - 1), s0 = l, shift 0.        vector: psi = Omega = e^((lam - n) tau) x^(n + l) f(tau, s), p = -n, Lam = (l - 1)(l + n), s0 = n + l, shift n.
With T = s0 + 2 Theta (x d_x on x^s0 f; Theta = s d_s), x^2 R_T1 / x^s0 is, on f with the harmonics of one parity class,
    c (4 Theta^2 + 2 (2 s0 - 1 + p) Theta) f - c (a^2 - 1) Lam f + (x c_x) T f - s [ g (lam + aA) + h ] (lam + bA) f,    g = 1 / c,  h = d_tau g + x g_x,  bA = d_tau + s0 - shift + 2 Theta,  aA = bA + 1,
so the pencil is E0 + lam E1 + lam^2 E2, E2 = -s g. s0 (s0 - 1 + p) = Lam is used exactly, so the x^0 terms of the equation cancel in the operator and not in rounding. x c_x = (n - 1) c (a^2 - 1) comes from the background's
field equations (as in mode_scalar_grid.py), g_x from it; no x-derivative of a nodal product is taken. Unknowns f: polynomials of degree Nx - 1 in z; no condition at x = 1 (the speed x - c vanishes there).

    mode_wave_grid2.py flat [--type=tensor|vector --Nx= --mutate=parity|angular]                       flat background: -l - k, k = 0..3, each once, both types, n = 8, 6, 3
    mode_wave_grid2.py bgcheck STATE [--Nx= --beta=]                                                       c_x from the field equations against the spectral derivative of c on twice the nodes
    mode_wave_grid2.py opcheck STATE --type= --l= [--Nx= --M= --beta= --mutate=a1|angular]                   the assembled pencil against a direct evaluation of R_T1 on a random polynomial (assembly check)
    mode_wave_grid2.py zero STATE [--Nx= --M= --beta= --mutate=parity|a1]                                   tensor l = 0: lam = 0 in both classes (psi = 1; psi = the background's field); vector l = 1: lam = 0 (its dual potential)
    mode_wave_grid2.py modes TYPE L STATE --Nx= --M= [--beta= --dNx= --dM= --shifts='a;b+cj' --nev= --stab= --csv=]    the rightmost eigenvalues of each class at (Nx, M), (Nx - dNx, M), (Nx, M - dM), with the off-grid residual
    (any command) --spectral=1    x c_x and g_x by differentiating the nodal values instead of the field equations (flat: no effect)
    mode_wave_grid2.py static STATE [--Nx= --M= --beta=]                                                   vector: Omega = r^(n + l) is an exact static solution when l = n (and for no other l)
    mode_wave_grid2.py md data/mode_wave_grid2.csv                                                         the tables of the note
    mode_wave_grid2.py merge --grid=A.csv,B.csv --cluster=C.csv,D.csv [--cluster_b=E.csv --cluster_c=F.csv] --csv=data/mode_wave_grid2.csv
Mutations (exit 1): parity (wrong class), angular (Lam = l^2 in the angular term), a1 (a = 1 in the angular coefficient). States: dss.py files. Float64 only; no 80-bit longdouble."""
import os
import sys
import time

mutate = None
for v in list(sys.argv[1:]):
    if v.startswith("--mutate="): mutate = v[9:]; sys.argv.remove(v)
assert mutate in (None, "parity", "angular", "a1"), mutate

import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mode_scalar_grid as sg  # noqa: E402

kw = sg.kw
say = sg.say
ms = sg.ms
TOL_OFF = 3e-3


# ------------------------------------------------------------------------------------------------ 1. the operator
def params(typ, l, n):
    """(s0, p, Lam, shift): the exponent of the regular solution, the sign of the friction, the angular eigenvalue and the shift of lam in the time derivative"""
    if typ == "tensor": return float(l), float(n), l * (l + n - 1.0), 0.0
    return n + l, -float(n), (l - 1.0) * (l + n), float(n)


def mul(h, mu, Nt, Nx):
    """multiplication by the periodic function h (Nx, Nt) as a matrix on (harmonics mu, nodes): block (m, k) is diag(h_(m - k))"""
    Hc = np.fft.fft(h, axis=1) / Nt; d = mu[:, None] - mu[None, :]; ok = np.abs(d) < Nt // 2; gi = np.where(ok, d % Nt, 0)
    arr = np.where(ok[None, :, :], Hc[:, gi], 0)
    M4 = np.zeros((len(mu), Nx, len(mu), Nx), complex); ii = np.arange(Nx); M4[:, ii, :, ii] = arr
    return M4.reshape(len(mu) * Nx, len(mu) * Nx)


class Wave:
    """the pencil of one type, l, harmonics |m| <= M of a parity class, on the nodes of bg"""

    def __init__(s, bg, typ, l, M, parity):
        s.B, s.typ, s.l, s.M, s.parity, s.nd = bg, typ, l, M, parity, bg.nd; nd = bg.nd; Nx = nd.N; Nt = bg.Nt; w = bg.bg_w; n = bg.n; s.n = n; s.Nx = Nx
        s0, p, Lam, sh = params(typ, l, n); s.s0, s.p, s.Lam, s.sh = s0, p, Lam, sh
        s.mu = ms.mt.grid(M, "odd" if (parity == "even") == (mutate == "parity") else "even"); mu = s.mu; Nm = len(mu); s.N = NN = Nm * Nx; x = nd.x[:, None]; sq = nd.s[:, None]
        c, a = bg.c, bg.a; xcx = (n - 1) * c * (a * a - 1) if not bg.flat else 0 * c
        g = 1 / c; gx = -xcx / c ** 2
        if "spectral" in kw: xcx = 2 * sq * (nd.Ds @ c); gx = 2 * sq * (nd.Ds @ g)
        h = bg.dtau(g) + gx
        Id = np.eye(NN); Th = np.kron(np.eye(Nm), nd.Th); Dt = np.kron(np.diag(1j * mu * w), np.eye(Nx)); Sm = np.kron(np.eye(Nm), np.diag(nd.s))
        bA = Dt + (s0 - sh) * Id + 2 * Th; aA = bA + Id; Tm = s0 * Id + 2 * Th
        Lu = l * l if mutate == "angular" else Lam
        op1 = 4 * Th @ Th + 2 * (2 * s0 - 1 + p) * Th + (Lam - Lu) * Id
        a2 = np.ones_like(a) if mutate == "a1" else a
        Cm = mul(c, mu, Nt, Nx); Gm = mul(g, mu, Nt, Nx); Hm = mul(h, mu, Nt, Nx)
        s.E = [Cm @ op1 - mul(c * (a2 * a2 - 1) * Lu, mu, Nt, Nx) + mul(xcx, mu, Nt, Nx) @ Tm - Sm @ (Gm @ aA @ bA + Hm @ bA),
               -Sm @ (Gm @ (aA + bA) + Hm), -Sm @ Gm]

    def apply(s, lam, f): return s.E[0] @ f + lam * (s.E[1] @ f) + lam ** 2 * (s.E[2] @ f)

    def size(s, lam, f): return (np.abs(s.E[0]) @ np.abs(f) + abs(lam) * (np.abs(s.E[1]) @ np.abs(f)) + abs(lam) ** 2 * (np.abs(s.E[2]) @ np.abs(f))).real

    def companion(s):
        N = s.N; G = np.zeros((2 * N, 2 * N), complex); Bm = np.zeros_like(G)
        G[:N, :N] = s.E[0]; G[:N, N:] = s.E[1]; G[N:, N:] = np.eye(N); Bm[:N, N:] = -s.E[2]; Bm[N:, :N] = np.eye(N)
        rs = np.maximum(np.abs(G).max(1), np.abs(Bm).max(1)); rs[rs == 0] = 1; G /= rs[:, None]; Bm /= rs[:, None]
        cs = np.maximum(np.abs(G).max(0), np.abs(Bm).max(0)); cs[cs == 0] = 1; G /= cs[None, :]; Bm /= cs[None, :]
        return G, Bm, cs

    def eig_dense(s):
        import scipy.linalg as sl
        G, Bm, cs = s.companion(); w, V = sl.eig(G, Bm); fin = np.isfinite(w) & (np.abs(w) < 1e6); V = V[:, fin] / cs[:, None]
        return w[fin], V[:s.N]

    def eig_shift(s, shifts, nev=8, tol=1e-12):
        import scipy.linalg as sl
        import scipy.sparse.linalg as sla
        G, Bm, cs = s.companion(); n = G.shape[0]; out_w, out_v = [], []
        for sh in shifts:
            M_ = G - sh * Bm; lu = sl.lu_factor(M_, overwrite_a=True, check_finite=False); del M_
            op = sla.LinearOperator((n, n), matvec=lambda x, lu=lu: sl.lu_solve(lu, Bm @ x, check_finite=False), dtype=complex)
            mu_, V = sla.eigs(op, k=nev, which="LM", tol=tol, ncv=max(3 * nev, 24), v0=np.random.default_rng(1).normal(size=n) + 0j)
            out_w.append(sh + 1 / mu_); out_v.append(V / cs[:, None])
        w = np.concatenate(out_w); V = np.concatenate(out_v, axis=1)[:s.N]; keep = []
        for i in np.argsort(-w.real):
            if all(abs(w[i] - w[j]) > 1e-8 for j in keep): keep.append(i)
        return w[keep], V[:, keep]


def interp_matrix(nd, nd2):
    """values at the nodes of nd2 of the polynomial (in z) that takes the given values at the nodes of nd"""
    z, z2, w = nd.z, nd2.z, nd.w; d = z2[:, None] - z[None, :]; hit = np.abs(d) < 1e-14; d[hit] = 1.0
    L = (w[None, :] / d); L = L / L.sum(1, keepdims=True)
    for i, j in zip(*np.where(hit)): L[i] = 0; L[i, j] = 1
    return L


class OffGrid:
    """the pencil on a grid with Nx + extra nodes and the interpolation to it, for the residual of an eigenfunction between the collocation nodes"""

    def __init__(s, Wv, extra=4):
        nd2 = sg.Nodes(Wv.Nx + extra, float(kw.get("beta", 0))); B2 = make_bg(nd2, Wv.B.path, Wv.B.flat, Wv.n, Wv.B.bg_w); s.W2 = Wave(B2, Wv.typ, Wv.l, Wv.M, Wv.parity)
        s.Im = np.kron(np.eye(len(Wv.mu)), interp_matrix(Wv.nd, nd2))

    def residual(s, lam, f):
        """max over the rows |E f| / (sum of the sizes of the terms of the row), rows with size below 1e-12 of the largest dropped"""
        f2 = s.Im @ f; r = np.abs(s.W2.apply(lam, f2)); sz = s.W2.size(lam, f2)
        return float((r / np.maximum(sz, 1e-12 * sz.max())).max())


def make_bg(nd, path, flat=False, n=None, w=1.0):
    if flat: B = sg.BgG(nd, flat=True, n=n, w=w, Nt=16)
    else: B = sg.BgG(nd, path=path)
    B.path = path; B.flat = flat; B.n = B.n if not flat else n
    return B


# ------------------------------------------------------------------------------------------------ 2. flat
def flat():
    """flat background: c = a = 1. The rates -l - k of both types, each once, k = 0..4, in the even class (m = 0), for n = 8, 6, 3 (D = 10, 8, 5), l = 2, 3"""
    bad = 0; Nx = int(kw.get("Nx", 4)); typs = ("tensor", "vector") if kw.get("type", "both") == "both" else (kw["type"],)
    for typ in typs:
        for l in (2, 3):
            for n in (8, 6, 3):
                nd = sg.Nodes(Nx, 0.0); B = make_bg(nd, None, True, float(n), 1.0); Wv = Wave(B, typ, l, 2, "even"); w, V = Wv.eig_dense()
                real = np.sort(np.array([z.real for z in w if abs(z.imag) < 1e-6 and -l - 3.5 < z.real < 0.5]))[::-1]
                want = -l - np.arange(4.0); got = np.array([real[np.argmin(abs(real - v))] if len(real) else np.nan for v in want]); err = np.nanmax(abs(got - want)) if len(real) else np.inf
                ok = err < 1e-5 and len(real) == 4; bad += not ok
                say(f"  [{'ok' if ok else 'FAIL'}] flat {typ} l {l} n {n} (Nx {Nx}): rightmost real {np.round(real[:4], 6)}, -l - k found to {err:.1e}")
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


# ------------------------------------------------------------------------------------------------ 3. checks of the background and of the assembly
def bgcheck(path, Nx):
    """x c_x of the field equations ((n - 1) c (a^2 - 1)) against the spectral derivative of c on the nodes"""
    beta = float(kw.get("beta", 0)); nd = sg.Nodes(Nx, beta); B = make_bg(nd, path); n = B.n; x = nd.x[:, None]
    ex = (n - 1) * B.c * (B.a ** 2 - 1); sp_ = 2 * nd.s[:, None] * (nd.Ds @ B.c); sel = nd.x > 0.1
    d = np.abs(ex - sp_)[sel].max() / np.abs(B.c)[sel].max(); ok = d < 1e-5
    say(f"  [{'ok' if ok else 'FAIL'}] D {B.D:.4f} Nx {Nx}: x c_x from the field equations against the spectral derivative of c, largest difference at x > 0.1 {d:.1e} of max c"); return int(not ok)


def direct_rt1(Wv, F, lam):
    """R_T1 x^2 / x^s0 (the same normalization as the pencil) of psi = e^(lam tau) x^s0 F on the nodes and the Nt points of a period, by the products form: F is (Nx, Nt) values at the nodes (a polynomial in z of degree Nx - 1,
    so Theta F is exact) and its harmonics; derivatives in tau by the harmonics, in x by Theta, c_x from the field equations"""
    B = Wv.B; nd = Wv.nd; n = Wv.n; s0, p, Lam, sh = Wv.s0, Wv.p, Wv.Lam, Wv.sh; c, a = B.c, B.a; sq = nd.s[:, None]; w = B.bg_w; Nt = B.Nt
    Lu = Lam; a2 = a
    dtl = lambda f: B.dtau(f.real) + 1j * B.dtau(f.imag)
    Thf = lambda f: nd.Th @ f
    xcx = (n - 1) * c * (a * a - 1) if not B.flat else 0 * c; ctau = B.dtau(c)
    Tf = lambda f: s0 * f + 2 * Thf(f)
    psi = F; lt = lam - sh
    Nn = lt * psi + dtl(psi) + Tf(psi)                                 # (d_tau + x d_x) of x^s0 F e^(lt tau), x^s0 divided out
    NN_ = lt * Nn + dtl(Nn) + Tf(Nn)
    t2 = c * (Tf(Tf(psi)) - Tf(psi) + p * Tf(psi)) + xcx * Tf(psi) - c * a2 * a2 * Lu * psi
    pi_term = (NN_ + Nn) / c - Nn * (ctau + xcx) / c ** 2
    return t2 - sq * pi_term


def opcheck(path, typ, l, Nx, M):
    """the pencil applied to a random polynomial (harmonics |m| <= 4 of the class) against direct_rt1 on the time grid, rows |m| <= M"""
    beta = float(kw.get("beta", 0)); nd = sg.Nodes(Nx, beta); B = make_bg(nd, path); Wv = Wave(B, typ, l, M, "even"); Nt = B.Nt; rng = np.random.default_rng(3); lam = 0.37 + 0.21j
    f = np.zeros((len(Wv.mu), Nx), complex)
    for i, m in enumerate(Wv.mu):
        if abs(m) <= 4: f[i] = (rng.normal(size=Nx) + 1j * rng.normal(size=Nx)) * 0.3 ** abs(m)
    F = np.zeros((Nx, Nt), complex)
    for i, m in enumerate(Wv.mu): F += f[i][:, None] * np.exp(1j * m * B.bg_w * np.arange(Nt) * (2 * np.pi / B.bg_w / Nt))[None, :]
    R = direct_rt1(Wv, F, lam); Rc = np.fft.fft(R, axis=1) / Nt; direct = np.array([Rc[:, m % Nt] for m in Wv.mu])
    mat = Wv.apply(lam, f.ravel()).reshape(len(Wv.mu), Nx); sel = np.abs(Wv.mu) <= M - 4
    d = np.abs(mat - direct)[sel].max() / np.abs(direct)[sel].max(); ok = d < 1e-6
    say(f"  [{'ok' if ok else 'FAIL'}] D {B.D:.4f} {typ} l {l} (Nx {Nx}, M {M}): the assembled pencil against R_T1 evaluated directly, largest difference {d:.1e} of the largest entry"); return int(not ok)


# ------------------------------------------------------------------------------------------------ 4. the known modes
def integrate_x(nd, pr):
    """int_0^x pr dx' for pr = x g(s) odd in x: F(s) = int g ds / 2 with F(0) = 0, on the nodes; pr (Nx, Nt)"""
    g = pr / nd.x[:, None]; A = np.vstack([nd.Ds, nd.e0[None, :]]); rhs = np.vstack([g / 2, np.zeros((1, g.shape[1]))])
    return np.linalg.lstsq(A, rhs, rcond=None)[0]


def field_nodes(B):
    """phi (kappa = 1 normalized, as pr, pt) on the nodes: phi = h(tau) + int_0^x pr, h' = pt(tau, 0) (N = phi_tau + x phi_x = pt at x = 0); returns phi and the mismatch of N = pt along x"""
    nd = B.nd; I = integrate_x(nd, B.pr); h = np.fft.ifft(np.fft.fft(nd.e0 @ B.pt) / (1j * np.fft.fftfreq(B.Nt, 1 / B.Nt) * B.bg_w + 1e-300) * (np.fft.fftfreq(B.Nt, 1 / B.Nt) != 0)).real
    phi = I + h[None, :]; N_ = B.dtau(phi) + nd.x[:, None] * B.pr; return phi, np.abs(N_ - B.pt).max() / np.abs(B.pt).max()


def harmonics(f, mu, Nt):
    """(Nm, Nx) harmonic coefficients of f (Nx, Nt) at the harmonics mu"""
    return np.array([(np.fft.fft(f, axis=1)[:, m % Nt]) / Nt for m in mu])


def zero(path):
    """tensor l = 0: lam = 0 in the even class (psi = 1) and in the odd class (psi = the background's field, psi_x = phi_x); vector l = 1: lam = 0 in the odd class, whose Omega is the dual potential of the field
    (Omega_x = x^n N / c, N = phi_tau + x phi_x; the Omega equation with Lam = 0 is the integrability condition of the dual pair, so lam of Omega is lam of the field). For each: the eigenvalue nearest 0 and 1 - cos
    of the eigenfunction against the exact one. The other class has no exact zero; its nearest eigenvalue is printed"""
    Nx, M = int(kw.get("Nx", 14)), int(kw.get("M", 10)); beta = float(kw.get("beta", 0)); tol = float(kw.get("tol", 2e-3)); bad = 0
    nd = sg.Nodes(Nx, beta); B = make_bg(nd, path); phi, mis = field_nodes(B); say(f"  background: N = phi_tau + x phi_x against pt: largest difference {mis:.1e} of max |pt|")
    for typ, l in (("tensor", 0), ("vector", 1)):
        for par in ("even", "odd"):
            Wv = Wave(B, typ, l, M, par); w, V = Wv.eig_shift([0.01 + 0.01j], nev=6); k = int(np.argmin(abs(w))); lam0 = w[k]; v = V[:, k].reshape(len(Wv.mu), Nx); want = typ == "tensor" or par == "odd"
            cos = f1 = 1.0
            if want:
                if typ == "tensor" and par == "even": ref, got = _const(Wv, Nx).reshape(v.shape), v
                elif typ == "tensor": ref, got = harmonics(B.pr, Wv.mu, B.Nt), (v @ nd.Ds.T) * 2 * nd.x[None, :]
                else: ref, got = harmonics(B.pt / B.c, Wv.mu, B.Nt), Wv.s0 * v + 2 * (v @ nd.Th.T)
                cos = abs(np.vdot(ref.ravel(), got.ravel())) / np.linalg.norm(ref) / np.linalg.norm(got)
            ok = (abs(lam0) < tol and 1 - cos < 5e-2) if want else True; bad += not ok
            say(f"  [{'ok' if ok else 'FAIL'}] D {B.D:.4f} {typ} l {l} {par} (Nx {Nx}, M {M}): eigenvalue nearest 0: {lam0:.3e}" + (f"; 1 - cos of its eigenfunction against the exact one {1 - cos:.1e}" if want else " (no exact zero expected in this class)"))
    return int(bad > 0)


def _const(Wv, Nx):
    """psi = 1 as a vector: f = 1 at every node of the harmonic 0"""
    v = np.zeros((len(Wv.mu), Nx), complex)
    for i, m in enumerate(Wv.mu):
        if m == 0: v[i] = 1.0
    return v.ravel()


# ------------------------------------------------------------------------------------------------ 5. the rates
DENSE_MAX = 1600        # companion size up to which all eigenvalues are computed (dense QZ); above, shift-invert Arnoldi


def case(path, typ, l, Nx, M, par):
    nd = sg.Nodes(Nx, float(kw.get("beta", 0))); B = make_bg(nd, path); return B, Wave(B, typ, l, M, par)


def candidates(Wv, shifts=None, nev=20, tol=TOL_OFF, wantvec=False):
    """eigenvalues with |Im| <= omega and Re > -(l + 2.5), each with its off-grid residual: a list (lam, residual, physical) sorted by Re"""
    om = Wv.B.bg_w
    if "shifts" in kw: shifts = [complex(z) for z in kw["shifts"].split(";")]
    if 2 * Wv.N <= DENSE_MAX: w, V = Wv.eig_dense()
    else: w, V = Wv.eig_shift(shifts or [0.5, 0.5 + 0.9j * om, -1.0 + 0.5j * om], nev=int(kw.get("nev", nev)))
    og = OffGrid(Wv); out = []
    for k in np.argsort(-w.real):
        if abs(w[k].imag) > om + 1e-3 or w[k].real < -Wv.l - 2.5: continue
        v = V[:, k] / np.abs(V[:, k]).max(); r = og.residual(w[k], v); out.append((w[k], r, r <= tol))
    return out


def distinct(cands, n=60):
    out = []
    for lam, r, ok in cands:
        if not ok: continue
        z = complex(lam.real, abs(lam.imag))
        if all(abs(z - y[0]) > 1e-4 for y in out): out.append((z, r))
        if len(out) == n: break
    return out


HEAD = ["type", "D", "Delta", "l", "class", "rank", "lambda_re", "lambda_im", "kappa_Delta", "Nx", "M", "beta", "change_Nx", "change_M", "offgrid_max"]


def modes(typ, l, path):
    """the rightmost physical eigenvalues of each class at (Nx, M), (Nx - dNx, M) and (Nx, M - dM); `stable` when each of the other two has one within --stab (default 2e-3). Rows of the stable ones (--all: of every
    physical one) up to --show per class go to --csv"""
    import csv
    Nx, M = int(kw.get("Nx", 20)), int(kw.get("M", 16)); dNx, dM = int(kw.get("dNx", 2)), int(kw.get("dM", 4)); pars = ("even", "odd") if kw.get("parity", "even") == "both" else (kw.get("parity", "even"),)
    stab = float(kw.get("stab", 2e-3)); rows = []
    for par in pars:
        res = {}; t0 = time.time()
        for tag, Nx_, M_ in (("base", Nx, M), ("Nx", Nx - dNx, M), ("M", Nx, M - dM)):
            B, Wv = case(path, typ, l, Nx_, M_, par); cs = candidates(Wv); res[tag] = distinct(cs); del Wv
            if tag == "base": rej = [(x[0], x[1]) for x in cs if not x[2]][:3]; Dl = 2 * np.pi / B.bg_w
        dist = lambda tag, z0: min((abs(y[0] - z0) for y in res[tag]), default=np.inf)
        st = [(z0, c, dist("Nx", z0), dist("M", z0)) for z0, c in res["base"] if dist("Nx", z0) < stab and dist("M", z0) < stab]
        say(f"D {B.D:.4f} {typ} l {l} {par}: {len(res['base'])} physical eigenvalues at (Nx {Nx}, M {M}, beta {kw.get('beta', 0)}), {len(st)} stable to {stab:.0e} under Nx - {dNx} and M - {dM}   [{time.time() - t0:.0f} s]")
        allr = [(z0, c, dist("Nx", z0), dist("M", z0)) for z0, c in res["base"]] if "all" in kw else st
        for i, (z0, c, dN, dm) in enumerate(allr[:int(kw.get("show", 6))]):
            rows.append([typ, f"{B.D:.6g}", f"{Dl:.9f}", l, par, i + 1, f"{z0.real:.9f}", f"{z0.imag:.9f}", f"{z0.real * Dl:.6f}", Nx, M, kw.get("beta", 0), f"{dN:.2e}", f"{dm:.2e}", f"{c:.1e}"])
            say(f"   #{i + 1}: lam {z0.real:+.7f} {z0.imag:+.6f}i  kappa Delta {z0.real * Dl:+.5f}  change Nx-{dNx}: {dN:.1e}  change M-{dM}: {dm:.1e}  off-grid {c:.0e}")
        say("   unstable (largest Re; the change under Nx - dNx and M - dM): " + "; ".join([f"{z0.real:+.4f}{z0.imag:+.3f}i ({dist('Nx', z0):.0e}, {dist('M', z0):.0e})" for z0, c in res["base"] if dist("Nx", z0) >= stab or dist("M", z0) >= stab][:6]) + "; rejected by the off-grid residual: " + "; ".join(f"{z.real:+.4f}{z.imag:+.3f}i ({c:.0e})" for z, c in rej))
    if "csv" in kw:
        new = not os.path.exists(kw["csv"])
        with open(kw["csv"], "a", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            if new: w.writerow(HEAD)
            w.writerows(rows)
    return 0


MERGED = ["method", "type", "D", "Delta", "l", "class", "rank", "lambda_re", "lambda_im", "kappa_Delta", "size_a", "size_b", "change_a", "change_b", "constraint_max", "stable"]


def merge():
    """data/mode_wave_grid2.csv: the columns of mode_scalar_grid.csv with the type after the method. Rows of method `pair` come from `modes` (--grid=FILE,FILE: size_a = Nx, size_b = M, change_a and change_b = the change
    under Nx - 2 and M - 4; stable yes when both are at most --stab = 2e-3, loose up to 5 --stab, else no). Rows of method `cluster` come from `cluster` (--cluster=FILE,FILE: size_a = grids with a member, size_b =
    grids in all, change_a and change_b = the interquartile range of Re and of Im over the members (lambda_re, lambda_im are their medians); stable yes when the members are in at least 75% of the grids and the IQR of Re is at most 0.01, loose at 50% and 0.05, else no).
    The method has the suffix _M<M> of the harmonics |m| <= M. Rows of method `cluster_b` (--cluster_b=FILE,FILE) are the same for the family of grids Nx 22 to 28, beta 0.05 to 0.15 and `cluster_c` for Nx 28 to 36, beta 0.05, 0.1 (D = 5 and 4)"""
    import csv
    stab = float(kw.get("stab", 2e-3)); tier = lambda ch: "yes" if ch <= stab else "loose" if ch <= 5 * stab else "no"; out = []; seen = set()
    for r in (r_ for f_ in kw.get("grid", "").split(",") if f_ for r_ in csv.DictReader(open(f_))):
        k = ("pair", r["type"], r["D"], r["l"], r["class"], r["lambda_re"], r["lambda_im"], r["Nx"], r["M"], r["beta"])
        if k in seen: continue
        seen.add(k); out.append(["pair", r["type"], r["D"], r["Delta"], r["l"], r["class"], r["rank"], r["lambda_re"], r["lambda_im"], r["kappa_Delta"], r["Nx"], r["M"], r["change_Nx"], r["change_M"], r["offgrid_max"], tier(max(float(r["change_Nx"]), float(r["change_M"])))])
    for meth, files in (("cluster", kw.get("cluster", "")), ("cluster_b", kw.get("cluster_b", "")), ("cluster_c", kw.get("cluster_c", ""))):
      for r in (r_ for f_ in files.split(",") if f_ for r_ in csv.DictReader(open(f_))):
        n_, tot = int(r["grids"]), int(r["of"]); sr = float(r["iqr_re"]); st = "yes" if n_ >= 0.75 * tot and sr <= 0.01 else "loose" if n_ >= 0.5 * tot and sr <= 0.05 else "no"
        out.append([meth + "_M" + r["M"], r["type"], r["D"], r["Delta"], r["l"], r["class"], r["rank"], r["lambda_re"], r["lambda_im"], r["kappa_Delta"], n_, tot, r["iqr_re"], r["iqr_im"], r["offgrid_max"], st])
    with open(kw["csv"], "w", newline="") as h: w = csv.writer(h, lineterminator="\n"); w.writerow(MERGED); w.writerows(out)
    say(f"{len(out)} rows to {kw['csv']}"); return 0


def scan(typ, l, path):
    """the eigenvalues nearest --target (default -l) at each (Nx, beta) of --Nxs and --betas, at --M: convergence of one rate under the grid"""
    M = int(kw.get("M", 10)); par = kw.get("parity", "even"); tgt = complex(kw.get("target", -l + 0.02j)); out = []
    for beta in [float(b) for b in kw.get("betas", "0.4").split(",")]:
        for Nx in [int(v) for v in kw.get("Nxs", "14,18,22").split(",")]:
            kw["beta"] = str(beta); t0 = time.time(); B, Wv = case(path, typ, l, Nx, M, par); w, V = Wv.eig_shift([tgt], nev=int(kw.get("nev", 6))); og = OffGrid(Wv)
            ks = np.argsort(abs(w - tgt))[:3]; say(f"beta {beta} Nx {Nx} M {M}: " + "; ".join(f"{w[k].real:+.6f}{w[k].imag:+.4f}i (off {og.residual(w[k], V[:, k] / np.abs(V[:, k]).max()):.0e})" for k in ks) + f"   [{time.time() - t0:.0f} s]")
    return 0


CLHEAD = ["type", "D", "Delta", "l", "class", "rank", "lambda_re", "lambda_im", "kappa_Delta", "grids", "of", "spread_re", "spread_im", "offgrid_max", "M", "iqr_re", "iqr_im"]


def cluster(typ, l, path):
    """the eigenvalues of every grid of --Nxs x --betas at --M (class even, physical by the off-grid residual, |Im| <= omega, Re > -(l + 2.5), Im folded to >= 0), grouped greedily from the right: a cluster is the
    eigenvalues within --radius (0.06) of the rightmost one left over, one per grid at most. A reproduced eigenvalue has members in most grids; pollution is a cluster of one or two. Rows: the mean of the members,
    the number of grids with a member, the spread (max - min) of Re and of Im. The all-grid lists go to --dump"""
    import csv
    Nxs = [int(v) for v in kw.get("Nxs", "18,20,22,24").split(",")]; betas = [float(v) for v in kw.get("betas", "0.1,0.2,0.3,0.4").split(",")]; M = int(kw.get("M", 12)); par = kw.get("parity", "even"); rad = float(kw.get("radius", 0.06))
    allz = []; ng = 0; kw0 = kw.get("beta"); t0 = time.time()
    for beta in betas:
        for Nx in Nxs:
            kw["beta"] = str(beta); B, Wv = case(path, typ, l, Nx, M, par); cs = candidates(Wv); ng += 1; Dl = 2 * np.pi / B.bg_w
            for lam, r, ok in cs:
                if ok: allz.append((ng, complex(lam.real, abs(lam.imag)), r, Nx, beta))
            del Wv
    say(f"D {B.D:.4f} {typ} l {l} {par}: {ng} grids, {len(allz)} physical eigenvalues   [{time.time() - t0:.0f} s]")
    if "dump" in kw:
        with open(kw["dump"], "a") as h:
            for g, z, r, Nx, beta in allz: h.write(f"{typ},{B.D:.6g},{l},{M},{g},{Nx},{beta},{z.real:.9f},{z.imag:.9f},{r:.1e}\n")
    left = sorted(allz, key=lambda z: -z[1].real); out = []
    while left:
        z0 = left[0][1]; mem = {}; 
        for g, z, r, Nx, beta in left:
            if abs(z - z0) < rad and (g not in mem or abs(z - z0) < abs(mem[g][0] - z0)): mem[g] = (z, r)
        zs = np.array([v[0] for v in mem.values()]); zm = zs.mean(); mem2 = {}
        for g, z, r, Nx, beta in left:
            if abs(z - zm) < rad and (g not in mem2 or abs(z - zm) < abs(mem2[g][0] - zm)): mem2[g] = (z, r)
        zs = np.array([v[0] for v in mem2.values()]); q = lambda a: np.subtract(*np.percentile(a, [75, 25])); out.append((complex(np.median(zs.real), np.median(zs.imag)), len(mem2), np.ptp(zs.real), np.ptp(zs.imag), max(v[1] for v in mem2.values()), q(zs.real), q(zs.imag)))
        used = set((g, z) for g, z in ((g, mem2[g][0]) for g in mem2)); left = [e for e in left if (e[0], e[1]) not in used and abs(e[1] - zm) >= rad]
    nmin = max(2, int(np.ceil(float(kw.get("minfrac", 0.2)) * ng))); keep = [e for e in out if e[1] >= nmin]; one = [e for e in out if e[1] < nmin]
    for i, (z, n_, sr, si, rm, qr, qi) in enumerate(keep[:int(kw.get("show", 10))]):
        say(f"   #{i + 1}: lam {z.real:+.5f} {z.imag:+.5f}i (median)  kappa Delta {z.real * Dl:+.4f}  in {n_} of {ng} grids  range Re {sr:.1e} Im {si:.1e}  IQR Re {qr:.1e} Im {qi:.1e}  off-grid {rm:.0e}")
    if one: top = max(one, key=lambda e: e[0].real); say(f"   not reproduced (in fewer than {nmin} grids): {len(one)} eigenvalues, the largest Re {top[0].real:+.4f} {top[0].imag:+.4f}i (in {top[1]} grid)")
    say(f"   largest Re of any physical eigenvalue of any grid: {max(z[1].real for z in allz):+.5f}")
    if "csv" in kw:
        new = not os.path.exists(kw["csv"])
        with open(kw["csv"], "a", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            if new: w.writerow(CLHEAD)
            for i, (z, n_, sr, si, rm, qr, qi) in enumerate(keep[:int(kw.get("show", 10))]): w.writerow([typ, f"{B.D:.6g}", f"{Dl:.9f}", l, par, i + 1, f"{z.real:.9f}", f"{z.imag:.9f}", f"{z.real * Dl:.6f}", n_, ng, f"{sr:.2e}", f"{si:.2e}", f"{rm:.1e}", M, f"{qr:.2e}", f"{qi:.2e}"])
    return 0


def md(path):
    """the tables of proof/A_all_modes_wave_grid.md from the CSV. Per D, type, l: the rightmost row of the primary family (method cluster_M12 for D >= 6, cluster_c_M24 for D = 5, 4) with members in at least half of the grids, as
    median Re, median Im (members / grids, IQR of Re; the same eigenvalue in the M = 16 family); then the rightmost real one"""
    import csv
    rows = list(csv.DictReader(open(path))); Ds = [10, 8, 6, 5, 4]; cols = [("tensor", 2), ("tensor", 3), ("vector", 2), ("vector", 3)]
    prim = lambda D: "cluster_M12" if D >= 6 else "cluster_c_M24"; part = lambda D: "cluster_M16" if D >= 6 else "cluster_c_M32"; z = lambda r: complex(float(r["lambda_re"]), float(r["lambda_im"]))

    def cell(D, typ, l, real=False):
        c = [r for r in rows if r["method"] == prim(D) and r["type"] == typ and int(r["l"]) == l and float(r["D"]) == D and int(r["size_a"]) * 2 >= int(r["size_b"]) and (not real or abs(float(r["lambda_im"])) < 1e-3)]
        if not c: return "none"
        r = max(c, key=lambda r: float(r["lambda_re"])); m = [x for x in rows if x["method"] == part(D) and x["type"] == typ and int(x["l"]) == l and float(x["D"]) == D and abs(z(x) - z(r)) < 0.06]
        return f"{z(r).real:+.4f}" + ("" if real else f" ± {z(r).imag:.3f}i") + f" ({r['size_a']}/{r['size_b']}, {float(r['change_a']):.0e}" + (f"; M16 {z(m[0]).real:+.4f})" if m else ")")
    for real in (False, True):
        print(("rightmost real" if real else "rightmost") + "\n\n| D | " + " | ".join(f"{t} l = {l}" for t, l in cols) + " |\n|---|" + "---|" * len(cols))
        for D in Ds: print(f"| {D} | " + " | ".join(cell(D, t, l, real) if not (t == "tensor" and D == 4) else "no tensor type" for t, l in cols) + " |")
        print()
    return 0


def static(path):
    """vector type: Omega = r^(n + l) (lam = -l, f = 1, harmonic 0) puts the pencil to zero exactly when l = n, since then x c_x (n + l) - c (a^2 - 1) Lam = c (a^2 - 1) (l + n) (n - l) vanishes; for l != n it must not (control).
    Prints |E(-l) f| / size for l = 1..5; exit 1 when the residual is not at rounding for l = n or is at rounding for some l != n"""
    Nx, M = int(kw.get("Nx", 14)), int(kw.get("M", 8)); nd = sg.Nodes(Nx, float(kw.get("beta", 0))); B = make_bg(nd, path); n = int(round(B.n)); bad = 0
    for l in range(1, 6):
        Wv = Wave(B, "vector", l, M, "even"); f = _const(Wv, Nx); lam = -float(l); r = np.abs(Wv.apply(lam, f)); sz = Wv.size(lam, f); rel = float((r / np.maximum(sz, 1e-12 * sz.max())).max())
        ok = (rel < 1e-10) == (l == n); bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] D {B.D:.4f} n {n} vector l {l}: |E(-l) 1| / size = {rel:.1e}" + ("   (l = n: exact solution expected)" if l == n else ""))
    return int(bad > 0)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "flat": sys.exit(flat())
    if a[0] == "bgcheck": sys.exit(bgcheck(a[1], int(kw.get("Nx", 24))))
    if a[0] == "opcheck": sys.exit(opcheck(a[1], kw.get("type", "tensor"), int(kw.get("l", 2)), int(kw.get("Nx", 12)), int(kw.get("M", 12))))
    if a[0] == "zero": sys.exit(zero(a[1]))
    if a[0] == "modes": sys.exit(modes(a[1], int(a[2]), a[3]))
    if a[0] == "merge": sys.exit(merge())
    if a[0] == "md": sys.exit(md(a[1]))
    if a[0] == "static": sys.exit(static(a[1]))
    if a[0] == "cluster": sys.exit(cluster(a[1], int(a[2]), a[3]))
    if a[0] == "scan": sys.exit(scan(a[1], int(a[2]), a[3]))
