#!/usr/bin/env python3
"""far_box_fft.py: the section's convolution products by a 2-D FFT, with a bound of their rounding (#89, proof/A_far_box.md section 2).

    far_box_fft.py estimate --fields=F.pkl [--N1=140 --Lm=216 --M2=158 --J=90 --M=29 --J0=90 --mu=2 --kernel=exact|fft --out=OUT.json]
        what the rounding bound adds to a and b_N at the sizes of a case, from the fields alone (a priori norms of the chain, no section built)
    far_box_fft.py check --fields=F.pkl [--mutate=nobound|nopad|nokernel]
        the FFT section against nk_point.Matrices on the small case (J 8, M 5, M2 11, Lm 40, N1 20, J0 45), the same in complex64, the transform's own error against an exact DFT
    far_box_fft.py chunk --fields=F.pkl [--nc=96]
        the time of one product at full size, FFT against matmul

The products of the section, out[d, a] = sum_{l <= d, b} f[l][a - b] x[d - l, b] (nk_point.Matrices.mul), are done as ifft2(F * fft2(x)) on a grid of P powers and Q harmonics large enough
for no wrap-around into the kept rows. F, the kernel's transform, is computed once in balls (python-flint) and rounded once, so the kernel adds no transform error. The rounding of the
rest is normwise, not entrywise: Lemma F of the note.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_weighted_block as fb  # noqa: E402
sys.argv = _argv
from flint import acb, acb_mat, arb, ctx  # noqa: E402

UNF = 1e-300        # absolute error of one column of the sweep from underflow, covering the own transform's (note section 2, Lemma F2 (e)); not applied to numpy's transform
GE = 16.0          # relative rounding of one elementwise stage (an operand array's entry, one product, one sum), in units of u


def gam(n, u):
    return n * u / (1 - n * u)


def fast_size(m, pow2=False):
    while True:
        k = m
        for p in ((2,) if pow2 else (2, 3, 5)):
            while k % p == 0: k //= p
        if k == 1: return m
        m += 1


def fft_eps(P, Q, mu_u, u):
    """eps of the 2-D transform, relative to the 2-norm of its result: theta_P + theta_Q + theta_P theta_Q, theta_N = L eta/(1 - L eta), L = ceil(log2 N), eta = mu + gamma_4 (sqrt 2 + mu),
    mu = mu_u u the error of the twiddle factors (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., Theorem 24.2 for the radix-2 transform (*unverified*: stated from memory,
    the book was not read); numpy's mixed-radix transform of these sizes is assumed to obey it, which `check` tests against an exact DFT)"""
    mu = mu_u * u; eta = mu + gam(4, u) * (np.sqrt(2.0) + mu)
    th = lambda N: (lambda x: x / (1 - x))(np.ceil(np.log2(N)) * eta)
    return th(P) + th(Q) + th(P) * th(Q)


def grid(P0, Q0, u, fft, cap, pow2=False, mu_u=2.0):
    """(P, Q, radices of P, radices of Q, eps of the 2-D transform): the own transform takes the cheapest sizes at least P0 and Q0 whose radix plans have each axis's eps below cap, numpy's the 2,3,5-smooth ones"""
    if fft == "numpy":
        P, Q = fast_size(P0, pow2), fast_size(Q0, pow2); return P, Q, None, None, fft_eps(P, Q, mu_u, u)
    bP, bQ = plan_axis(P0, u, cap), plan_axis(Q0, u, cap); assert bP and bQ, "no radix plan under the cap"
    return bP[1], bQ[1], bP[2], bQ[2], own_eps(bP[2], bQ[2], u)


def conv_factor(Phi, d, eps, u):
    """the bound of the rounding of one FFT convolution, per unit of the 2-norm of its input (Lemma F): Phi the largest modulus of the stored kernel transform, d the largest distance of the
    stored transform to the exact one, eps the transform's relative error, kappa = sqrt2 gamma_2 the complex product's"""
    kap = np.sqrt(2.0) * gam(2, u) * (1 + np.sqrt(2.0) * u)
    return ((eps * (1 + kap) * (1 + eps) + kap * (1 + eps) + eps) * Phi + d) * (1 + 2 * u) * 1.001


def kernel_transform(f, P, Q, u, prec=120, scale=False):
    """the 2-D DFT (numpy's forward sign) of the array f[l][k], powers l, harmonics k = -h..h (index k + h), on a grid P x Q, in balls, rounded once to the working precision:
    (F as a complex array, the largest modulus of the rounded entries (rounded up), the largest distance of an entry to the exact value, rounded up). With scale, the entries are divided by P Q
    in the balls before the one rounding (the inverse transform of the own FFT is unscaled), and the two numbers are returned multiplied by P Q, in the units of the unscaled transform"""
    old = ctx.prec; ctx.prec = prec
    try:
        nF, w = f.shape; h = w // 2; pi = arb.pi()
        tP = [(acb(0, -2) * pi * k / P).exp() for k in range(P)]; tQ = [(acb(0, -2) * pi * k / Q).exp() for k in range(Q)]
        A = acb_mat(P, nF, [tP[(p * l) % P] for p in range(P) for l in range(nF)])
        B = acb_mat(w, Q, [tQ[(q * k) % Q] for k in range(-h, h + 1) for q in range(Q)])
        Fm = acb_mat(nF, w, [acb(float(z.real), float(z.imag)) for z in f.ravel()])
        ent = (A * Fm * B).entries()
        if scale: sc = arb(1) / (P * Q); ent = [z * sc for z in ent]
        re = np.array([float(z.real.mid()) for z in ent]); im = np.array([float(z.imag.mid()) for z in ent])
        rr = np.array([float(z.real.rad()) for z in ent]); ri = np.array([float(z.imag.rad()) for z in ent])
    finally: ctx.prec = old
    dt = np.complex64 if u > 1e-10 else np.complex128; F = (re + 1j * im).astype(dt); Fre, Fim = F.real.astype(float), F.imag.astype(float)
    err = np.hypot(np.abs(Fre - re) + rr * 1.01, np.abs(Fim - im) + ri * 1.01)
    k = float(P * Q) * (1 + 1e-15) if scale else 1.0
    return F.reshape(P, Q), float(np.abs(F.astype(complex)).max()) * (1 + 1e-15) * 1.001 * k, float(err.max()) * 1.001 * k


# ---------------------------------------------------------------- the transform written out (Lemma F2 of the note): stages of one dense DFT matrix product each
TWIST = [False]
_cache = {}


def twiddles(n, sign):
    """exp(sign 2 pi i k/n), k < n, from balls at 120 bits and rounded once: each part is within u of the true value (round to nearest)"""
    old = ctx.prec; ctx.prec = 120
    try:
        out = np.empty(n, complex)
        for k in range(n):
            z = (acb(0, sign * 2) * arb.pi() * k / n).exp(); out[k] = complex(float(z.real.mid()), float(z.imag.mid()))
    finally: ctx.prec = old
    return out


def dft_stage_matrix(r, sign):
    key = ("F", r, sign, TWIST[0])
    if key not in _cache:
        w = twiddles(r, sign); k = np.arange(r); W = w[np.outer(k, k) % r]; _cache[key] = np.ascontiguousarray(np.block([[W.real, -W.imag], [W.imag, W.real]]))
    return _cache[key]


def twiddle_table(nrem, r, sign):
    key = ("T", nrem, r, sign, TWIST[0])
    if key not in _cache:
        m = nrem // r; w = twiddles(nrem, sign); W = w[(np.arange(r)[:, None] * np.arange(m)[None, :]) % nrem].copy()
        if TWIST[0] and m > 1: W[1 % r, 1 % m] += 1e-12
        _cache[key] = (np.ascontiguousarray(W.real[:, :, None]), np.ascontiguousarray(W.imag[:, :, None]))
    return _cache[key]


def dft_axis(Z, radices, sign):
    """the DFT (exp(sign 2 pi i n k / N), unscaled) along axis 1 of Z (2, N, B), Z[0] real and Z[1] imaginary parts, N = prod(radices), in float64 and natural order.
    Cooley-Tukey: n = m n1 + n2, k = k1 + r k2. Each stage is one real matrix product of the (2r x 2r) matrix [[Fr, -Fi], [Fi, Fr]] with the array (the DFT matrix of the radix, entries
    rounded once), then the elementwise multiplication by the twiddles W_nrem^(k1 n2) (four real products and two sums per entry); the new digit k1 becomes the more significant one of the
    done digits. The permutations are copies and add no rounding"""
    _, n, B = Z.shape; S = Z; nrem = n; D = 1; assert int(np.prod(radices)) == n
    for r in radices:
        m = nrem // r; G = np.matmul(dft_stage_matrix(r, sign), S.reshape(2 * r, m * D * B)).reshape(2, r, m, D * B)
        if m == 1: S = G.reshape(2, 1, r, D * B); nrem = 1; D *= r; continue
        wr, wi = twiddle_table(nrem, r, sign); N = np.empty((2, m, r, D * B)); a = np.empty((r, m, D * B)); n0, n1 = N[0].transpose(1, 0, 2), N[1].transpose(1, 0, 2)
        np.multiply(G[0], wr, out=n0); np.multiply(G[1], wi, out=a); n0 -= a
        np.multiply(G[0], wi, out=n1); np.multiply(G[1], wr, out=a); n1 += a
        S = N; nrem = m; D *= r
    return S.reshape(2, n, B)


def stage_eta(r, u, last=False):
    """the relative error of one stage in the Euclidean norm of the whole array, relative to the exact stage output's norm sqrt(r)|x| (the proof is Lemma F2 of the note): y = fl(T^ fl(F^ x)),
    F^ the stored DFT matrix and T^ the stored twiddles, each part within u of the true value, so each entry within sqrt2 u.
    (a) |F^ - F|_F <= sqrt2 u r, relative to |F x| = sqrt(r)|x|: sqrt2 u sqrt(r).
    (b) the matrix product: each part is a dot product of 2r products, error <= gamma_2r sum_j |F^_ij||x_j| (Cauchy-Schwarz pairs the two parts of a term), the entry's modulus sqrt2 times that, and
        |F^_ij| <= 1 + sqrt2 u: relative sqrt2 gamma_2r (1 + sqrt2 u) sqrt(r).
    (c) the twiddle product: fl(fl(ac) - fl(bd)) is within gamma_2 (|ac| + |bd|) <= gamma_2 |z||w^| per part, sqrt2 gamma_2 (1 + sqrt2 u) |z| for the entry; and |w^ - w| <= sqrt2 u.
    The last stage of a transform has no twiddle product (m = 1)"""
    s2 = np.sqrt(2.0); eF = s2 * np.sqrt(r) * (u + gam(2 * r, u) * (1 + s2 * u))
    if last: return eF
    tau = s2 * (u + gam(2, u) * (1 + s2 * u)); return eF + tau * (1 + eF)


def own_eps_dim(radices, u):
    """relative error of the transform of one axis: the stages' normalized exact operators are isometries, so 1 + eps = prod(1 + eta_s)"""
    e = 1.0
    for i, r in enumerate(radices): e *= 1 + stage_eta(r, u, last=(i == len(radices) - 1))
    return e - 1


def own_eps(radP, radQ, u):
    a, b = own_eps_dim(radP, u), own_eps_dim(radQ, u); return a + b + a * b


def radix_plans(n, rmax=40, stages=3):
    """every factorization of n into at most `stages` factors of 2..rmax (each in non-increasing order)"""
    out = []
    def go(m, cur):
        if m == 1: out.append(tuple(cur)); return
        if len(cur) >= stages: return
        for r in range(min(m, rmax), 1, -1):
            if m % r == 0 and (not cur or r <= cur[-1]): go(m // r, cur + [r])
    go(n, []); return out


STAGE_COST = 80.0       # measured: time of a stage ~ (80 + r) units (a full-array pass costs about as much as 80 products of the matrix)


def plan_axis(n0, u, cap, slack=0.10):
    """the size n in [n0, n0 (1 + slack)] and its radices with the smallest modeled time (n times the sum of (STAGE_COST + r)) among those whose own_eps_dim is at most cap"""
    best = None
    for n in range(n0, int(n0 * (1 + slack)) + 1):
        for pl in radix_plans(n):
            e = own_eps_dim(pl, u)
            if e > cap: continue
            t = n * sum(STAGE_COST + r for r in pl)
            if best is None or t < best[0]: best = (t, n, pl, e)
    return best


class FFTMats(fb.fwh.Mats):
    """far_weighted_whole.Mats with the products of `mul` by a 2-D FFT over (power, harmonic). unit stays the exact copies; propagate (the --cut path) is refused.
    Class settings: dt (complex or complex64), u (the unit roundoff of dt), mu_u, group (columns per transform), pow2 (grid sizes powers of two), mut (a mutation)"""
    u = 2.0 ** -53; mu_u = 2.0; group = 24; pow2 = False; mut = None; fft = "own"; cap = 3e-14
    def _setup(s):
        N1 = s.N1; nF = min(N1 + 2, min(len(f) for f in s.f.values())); h = max(f.shape[1] // 2 for f in s.f.values())
        P0, Q0 = N1 + 2 + nF - 1, int(np.abs(s.o).max()) + h + int(np.abs(s.v).max()) + 1
        if s.mut == "nopad": P0 = N1 + 2
        s.P, s.Q, s.radP, s.radQ, s.eps = grid(P0, Q0, s.u, s.fft, s.cap, s.pow2, s.mu_u)
        s.K, s.Phi, s.dk, s.log = {}, {}, {}, []
    def _kernel(s, name):
        if name not in s.K:
            f = s.f[name]; nF = min(s.N1 + 2, len(f)); F, Phi, d = kernel_transform(f[:nF], s.P, s.Q, s.u, scale=(s.fft == "own")); s.K[name], s.Phi[name], s.dk[name] = F, Phi, d * (0.0 if s.mut == "nokernel" else 1.0)
        return s.K[name]
    def propagate(s, d): raise NotImplementedError("the FFT section does not take --cut")
    def mul(s, name, ra, rb, X):
        if not hasattr(s, "P"): s._setup()
        P, Q = s.P, s.Q; K = s._kernel(name); n, nb, nc = X.shape; dt = np.dtype(s.dt); out = np.zeros((n, len(ra), nc), dt); bi, ai = rb % Q, ra % Q; mx = 0.0
        for c0 in range(0, nc, s.group):
            Xg = X[:, :, c0:c0 + s.group].astype(dt, copy=False); g = Xg.shape[2]; mx = max(mx, float(np.sqrt((np.abs(Xg.astype(complex)) ** 2).sum((0, 1))).max())); assert mx < 1e100, "input norm too large: overflow is not excluded"
            if s.fft == "own": out[:, :, c0:c0 + g] = s._conv_own(K, Xg, n, bi, ai, g)
            else:
                Xp = np.zeros((g, P, Q), dt); Xp[:, :n, bi] = Xg.transpose(2, 0, 1); Y = np.fft.fft2(Xp, axes=(1, 2)); Y *= K; Y = np.fft.ifft2(Y, axes=(1, 2))
                out[:, :, c0:c0 + g] = Y[:, :n, ai].transpose(1, 2, 0)
        s.log.append((name, mx * (1 + 1e-9), nc)); return out
    def _conv_own(s, K, Xg, n, bi, ai, g):
        """ifft2(K * fft2(x)) by dft_axis: the two forward axes, the product with the stored scaled kernel transform (four real products, two sums), the two inverse axes, unscaled"""
        P, Q = s.P, s.Q; Z = np.zeros((2, P, Q, g)); Z[0][:n, bi, :] = Xg.real; Z[1][:n, bi, :] = Xg.imag
        A = dft_axis(Z.reshape(2, P, Q * g), s.radP, -1).reshape(2, P, Q, g); A = np.ascontiguousarray(A.transpose(0, 2, 1, 3)).reshape(2, Q, P * g)
        A = dft_axis(A, s.radQ, -1).reshape(2, Q, P, g); kr = np.ascontiguousarray(K.real.T)[:, :, None]; ki = np.ascontiguousarray(K.imag.T)[:, :, None]
        B = np.empty_like(A); B[0] = A[0] * kr - A[1] * ki; B[1] = A[0] * ki + A[1] * kr
        C = dft_axis(B.reshape(2, Q, P * g), s.radQ, 1).reshape(2, Q, P, g); C = np.ascontiguousarray(C.transpose(0, 2, 1, 3)).reshape(2, P, Q * g)
        C = dft_axis(C, s.radP, 1).reshape(2, P, Q, g); return C[0][:n][:, ai, :] + 1j * C[1][:n][:, ai, :]
    def rounding(s, wrow, wcol, in_cols):
        """a bound of the weighted Frobenius norm of the rounding of V's columns (both signs counted): the rows weighted by at most wrow, column i by 1/wcol[i], only the columns with in_cols[i].
        Each piece of columns has one bound per column, from the recursion of the sweep with the logged norms of the products' inputs (Lemma F and its use, section 2)"""
        u, eps = s.u, s.eps; gE = GE * u * 1.01 * (0.0 if s.mut == "nobound" else 1.0); Phi, dk = s.Phi, s.dk; cf = {k: conv_factor(Phi[k], dk[k], eps, u) * (0.0 if s.mut == "nobound" else 1.0) for k in Phi}
        bmax = float(np.abs(s.b).max()); amax = float(np.abs(s.a).max()); hmax = float(np.abs(s.h).max()); iota = s.rf / 2
        nrm = lambda k: float(np.sqrt((np.abs(s.f[k][:s.N1 + 2]) ** 2).sum())); sY = hmax * nrm("Y1"); sZ = bmax * nrm("c")
        pieces, cur = [], []
        for e in s.log:
            cur.append(e)
            if e[0] == "c": pieces.append(cur); cur = []
        assert not cur, "a product is left over after the last piece"
        res, c0, tot = [], 0, 0.0
        for pc in pieces:
            nk = pc[0][2]; it = (len(pc) - 3) // 3; assert len(pc) == 3 * it + 3 and all(x[2] == nk for x in pc)
            ed = gE * sY
            for t in range(it):
                nkk, ndz, nd = pc[3 * t][1], pc[3 * t + 1][1], pc[3 * t + 2][1]
                ek = iota * ed + gE * nkk; edz = gE * sZ + bmax * (Phi["W"] * ek + cf["W"] * nkk) + gE * bmax * Phi["W"] * nkk
                ed = hmax * (Phi["Z1"] * edz + cf["Z1"] * ndz + Phi["R1"] * ed + cf["R1"] * nd) + gE * hmax * (sY + Phi["Z1"] * ndz + Phi["R1"] * nd)
            nkk, ndz = pc[-3][1], pc[-1][1]; assert (pc[-3][0], pc[-2][0], pc[-1][0]) == ("W", "G", "c")
            ek = iota * ed + gE * nkk; edz = gE * sZ + bmax * (Phi["W"] * ek + cf["W"] * nkk) + gE * bmax * Phi["W"] * nkk
            eP = amax * (Phi["G"] * ek + cf["G"] * nkk + Phi["c"] * edz + cf["c"] * ndz) + 2 * gE * amax * (Phi["G"] * nkk + Phi["c"] * ndz) + UNF
            sw = float((2.0 / wcol[c0:c0 + nk][in_cols[c0:c0 + nk]] ** 2).sum()); tot += wrow ** 2 * eP ** 2 * sw; res.append(dict(cols=nk, it=it, e_col=eP, sum_inv_w2=sw)); c0 += nk
        return float(np.sqrt(tot)) * 1.001, res


def weights(mt, J, M, J0):
    wf = fb.fwh.wfun("H", 2.0, float(J0)); cq, cn = mt.cols; wc = np.append(wf(cq, cn), 1.0); inb = np.append((cq <= J) & (cn <= M), True)
    return wf, wc, inb


def estimate():
    fl = fb.load_fields(KW["fields"]); N1 = int(KW.get("N1", 140)); Lm = int(KW.get("Lm", 216)); M2 = int(KW.get("M2", 158)); J = int(KW.get("J", 90)); M = int(KW.get("M", 29)); J0 = float(KW.get("J0", 90))
    mit = int(KW.get("mit", 12)); mu_u = float(KW.get("mu", 2.0)); u = 2.0 ** -53; nF = N1 + 2
    h = max(v.shape[1] // 2 for v in fl.arr.values()); P, Q, radP, radQ, eps = grid(N1 + 2 + nF - 1, 2 * Lm + h + 1, u, KW.get("fft", "own"), float(KW.get("cap", 3e-14)), False, mu_u); e = float(fl.e); r = float(fl.r); w = float(fl.omega)
    j = np.arange(N1 + 2)[:, None]; o = np.arange(-Lm + 1, Lm + 1, 2); bmax = float(np.abs(2 * (j + 1) / (2 * j + 2 + 1j * o[None] * w) / r).max()); amax = float(np.abs((1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * o[None] * w)).max())
    nm = {}
    for k in ("W", "Z1", "R1", "G", "c"):
        A = fl.arr[k][:N1 + 2]; F = np.fft.fft2(A, s=(P, Q), axes=(0, 1)); nm[k] = dict(l2=float(np.sqrt((np.abs(A) ** 2).sum())), Phi=float(np.abs(F).max()))
    d = lambda k: u * nm[k]["Phi"] * 1.01 if KW.get("kernel", "exact") == "exact" else eps * np.sqrt(P * Q) * nm[k]["l2"]
    cf = {k: conv_factor(nm[k]["Phi"], d(k), eps, u) for k in nm}; hmax = 1.0; iota = r / 2
    sY = float(np.sqrt((np.abs(fl.arr["Y1"][:N1 + 2]) ** 2).sum())); sZ = bmax * nm["c"]["l2"]; q2 = nm["Z1"]["Phi"] * bmax * nm["W"]["Phi"] * iota + nm["R1"]["Phi"]
    D = (sY + nm["Z1"]["Phi"] * sZ) / (1 - q2); kn = iota * D; dZn = sZ + bmax * nm["W"]["Phi"] * kn; ed = 0.0; gE = GE * u * 1.01
    for _ in range(mit): ed = q2 * ed + hmax * (cf["Z1"] * dZn + cf["R1"] * D + cf["W"] * bmax * nm["Z1"]["Phi"] * kn + gE * (sY + nm["Z1"]["Phi"] * dZn + nm["R1"]["Phi"] * D))
    ek = iota * ed; edz = bmax * (nm["W"]["Phi"] * ek + cf["W"] * kn)
    eP = amax * (nm["G"]["Phi"] * ek + cf["G"] * kn + nm["c"]["Phi"] * edz + cf["c"] * dZn) + 2 * gE * amax * (nm["G"]["Phi"] * kn + nm["c"]["Phi"] * dZn)
    wf = fb.fwh.wfun("H", 2.0, J0); wrow = float(wf(J, M)); mi = np.arange(1, M2 + 1, 2); jj, mm = np.repeat(np.arange(J + 2), len(mi)), np.tile(mi, J + 2); S = float(np.sqrt(2.0 * (1.0 / wf(jj, mm) ** 2).sum() + 2.0))
    out = dict(N1=N1, Lm=Lm, M2=M2, J=J, M=M, P=P, Q=Q, eps=eps, mu_u=mu_u, mit=mit, norms=nm, conv_factor=cf, bmax=bmax, amax=amax, q2=q2, D=D, kn=kn, dZn=dZn, e_P_col=eP, wrow=wrow, S=S,
               err_weighted=wrow * eP * S, a_dag=8.9002e7, adds=wrow * eP * S * 8.9002e7)
    print(json.dumps(out, indent=1, default=float))
    if "out" in KW: json.dump(out, open(KW["out"], "w"), indent=1, default=float)
    return 0


def dft2_own(x, radP, radQ, sign):
    """the unscaled 2-D DFT of a complex (P, Q) array by dft_axis along both axes"""
    P, Q = x.shape; Z = np.stack([x.real, x.imag]); A = dft_axis(Z, radP, sign)
    B = dft_axis(np.ascontiguousarray(A.transpose(0, 2, 1)), radQ, sign).transpose(0, 2, 1); return B[0] + 1j * B[1]


def exact_dft2(x):
    """the 2-D DFT of an array in balls, rounded to double: for the transform's own error"""
    old = ctx.prec; ctx.prec = 120
    try:
        P, Q = x.shape; pi = arb.pi(); tP = [(acb(0, -2) * pi * k / P).exp() for k in range(P)]; tQ = [(acb(0, -2) * pi * k / Q).exp() for k in range(Q)]
        A = acb_mat(P, P, [tP[(p * l) % P] for p in range(P) for l in range(P)]); B = acb_mat(Q, Q, [tQ[(q * k) % Q] for k in range(Q) for q in range(Q)])
        ent = (A * acb_mat(P, Q, [acb(float(z.real), float(z.imag)) for z in x.ravel()]) * B).entries()
        return np.array([complex(float(z.real.mid()), float(z.imag.mid())) for z in ent]).reshape(P, Q)
    finally: ctx.prec = old


def check():
    bad = []

    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True)
        if not cond: bad.append(name)
    print("numpy", np.__version__, "mutate", MUTATE, flush=True)
    fl = fb.load_fields(KW["fields"]); J, M, M2, Lm, N1, J0 = 8, 5, 11, 40, 20, 45
    TWIST[0] = MUTATE == "twist"; FFTMats.fft = KW.get("fft", "own"); FFTMats.cap = float(KW.get("cap", 3e-14))
    FFTMats.mut = None if MUTATE == "twist" else MUTATE; FFTMats.dt = complex; FFTMats.u = 2.0 ** -53; FFTMats.group = 7
    ref = fb.section(fl, J, M, M2, Lm, N1, 1e-15); t0 = time.time(); fm = FFTMats(fb.FloatFields(fl, N1), J, M2, Lm, N1, tol=1e-15); tf = time.time() - t0
    wf, wc, inb = weights(fm, J, M, J0); wr = wf(fm.jr, fm.mr); keep = np.ones(fm.nc, bool); wrow = float(wr.max())
    diff = lambda A, B: float(np.linalg.norm((A.V - B.V) * wr[:, None] / wc[None, :]) * np.sqrt(2.0))
    err = diff(fm, ref); bound, res = fm.rounding(wrow, wc, keep)
    ok("small case: the FFT section's difference to the matmul section (weighted Frobenius, both signs) is below the bound", err <= bound, (err, bound, f"P {fm.P} Q {fm.Q} pieces {len(res)} m_it {fm.m_it} {tf:.1f} s"))
    ok("small case: the bound is within 1e5 of the observed difference", bound <= 1e5 * max(err, 1e-300), bound / max(err, 1e-300))
    rng = np.random.default_rng(5)
    u = 2.0 ** -53; mk = lambda P, Q: rng.standard_normal((P, Q)) + 1j * rng.standard_normal((P, Q))
    for P, Q, rp, rq in ((36, 40, (6, 6), (4, 10)), (32, 36, (4, 8), (6, 6)), (30, 30, (30,), (5, 6)), (288, 600, grid(288, 600, u, "own", FFTMats.cap)[2], grid(288, 600, u, "own", FFTMats.cap)[3])):
        x = mk(P, Q); xe = np.conj(exact_dft2(np.conj(x))); Xe = exact_dft2(x); e = own_eps(rp, rq, u)
        ro = np.linalg.norm(dft2_own(x, rp, rq, -1) - Xe) / np.linalg.norm(Xe); ri = np.linalg.norm(dft2_own(x, rp, rq, 1) - xe) / np.linalg.norm(xe)
        ok(f"own transform {P} x {Q}, radices {rp} {rq}: relative 2-norm error against an exact DFT (forward, inverse) is below own_eps", max(ro, ri) <= e, (ro, ri, e))
        if (P, Q) == (288, 600):
            Xn = np.fft.fft2(x); rn = np.linalg.norm(dft2_own(x, rp, rq, -1) - Xn) / np.linalg.norm(Xn); ok("own and numpy's transforms of 288 x 600 agree within the sum of the two bounds", rn <= e + fft_eps(P, Q, 2.0, u), (rn, e, fft_eps(P, Q, 2.0, u)))
    x = rng.standard_normal((32, 36)) + 1j * rng.standard_normal((32, 36)); X = np.fft.fft2(x); Xe = exact_dft2(x)
    ot = np.linalg.norm(X - Xe) / np.linalg.norm(Xe); e2 = fft_eps(32, 36, 2.0, 2.0 ** -53)
    ok("numpy's 2-D transform of 32 x 36 against an exact DFT: relative 2-norm error is below eps", ot <= e2, (ot, e2))
    x = np.zeros((288, 600), complex); x[0, 0] = 1; x[1::2, 1::3] = 1.0; x += rng.standard_normal(x.shape) * 1e-3
    X = np.fft.fft2(x); Xe = exact_dft2(x); ot = np.linalg.norm(X - Xe) / np.linalg.norm(Xe); e2 = fft_eps(288, 600, 2.0, 2.0 ** -53)
    ok("numpy's 2-D transform of 288 x 600 against an exact DFT: relative 2-norm error is below eps", ot <= e2, (ot, e2))
    FFTMats.fft = "numpy"; FFTMats.dt = np.complex64; FFTMats.u = 2.0 ** -24; fm32 = FFTMats(fb.FloatFields(fl, N1), J, M2, Lm, N1, tol=1e-15); err32 = diff(fm32, ref); b32, _ = fm32.rounding(wrow, wc, keep)
    ok("small case in complex64: the difference to the complex128 matmul section is below the bound", err32 <= b32 and fm32.V.dtype == np.complex64, (err32, b32))
    ok("small case in complex64: the bound is within 1e5 of the observed difference", b32 <= 1e5 * max(err32, 1e-300), b32 / max(err32, 1e-300))
    def padded(f):
        h = f.shape[1] // 2; G = np.zeros((fm32.P, fm32.Q), complex); G[:min(N1 + 2, len(f)), np.arange(-h, h + 1) % fm32.Q] = f[:N1 + 2]; return G
    dev = max(float(np.abs(fm32.K[k].astype(complex) - np.fft.fft2(padded(fm32.f[k]))).max()) for k in fm32.K); dk = max(fm32.dk.values())
    ok("complex64 kernel transforms: the stored ones are within d of numpy's double transforms (1e-12 of the largest entry allowed for numpy's own error)", dev <= dk + 1e-12 * max(fm32.Phi.values()), (dev, dk))
    ok("complex64 kernel transforms: d is within 4 of the observed distance", dk <= 4 * dev, dk / max(dev, 1e-300))
    print(json.dumps(dict(err=err, bound=bound, err32=err32, bound32=b32, kernel_dev=dev, kernel_d=dk)))
    if bad: print("FAILED:", bad); return 1
    return 0


def chunk():
    fl = fb.load_fields(KW["fields"]); N1 = int(KW.get("N1", 140)); Lm = int(KW.get("Lm", 216)); nc = int(KW.get("nc", 96)); n = N1 + 1

    class Stub(FFTMats):
        def __init__(s):
            s.N1, s.f, s.Lm = N1, fb.FloatFields(fl, N1).f, Lm; s.o = np.arange(-Lm + 1, Lm + 1, 2); s.v = np.arange(-Lm, Lm + 1, 2)
    st = Stub(); rng = np.random.default_rng(2); X = rng.standard_normal((n, len(st.v), nc)) + 1j * rng.standard_normal((n, len(st.v), nc))
    t0 = time.time(); st.mul("W", st.o, st.v, X); tk = time.time() - t0; t0 = time.time(); Y = st.mul("W", st.o, st.v, X); tf = time.time() - t0
    t0 = time.time(); Z = fb.fwh.Mats.mul(st, "W", st.o, st.v, X); tm = time.time() - t0
    print(json.dumps(dict(nc=nc, P=st.P, Q=st.Q, t_fft_first=tk, t_fft=tf, t_matmul=tm, diff=float(np.abs(Y - Z).max()), fft_over_matmul=tf / tm)))
    return 0


def compare():
    fl = fb.load_fields(KW["fields"]); J, M, M2, Lm, N1, J0 = (int(KW[k]) for k in ("J", "M", "M2", "Lm", "N1", "J0")); FFTMats.group = int(KW.get("group", 24)); FFTMats.pow2 = KW.get("pow2") == "1"
    t0 = time.time(); ref = fb.section(fl, J, M, M2, Lm, N1, 1e-15); t_ref = time.time() - t0; t0 = time.time(); fm = FFTMats(fb.FloatFields(fl, N1), J, M2, Lm, N1, tol=1e-15); t_fft = time.time() - t0
    wf, wc, inb = weights(fm, J, M, J0); wr = wf(fm.jr, fm.mr); keep = np.ones(fm.nc, bool); wrow = float(wr.max()); wrow_blk = float(wr[(fm.jr <= J) & (np.abs(fm.mr) <= M)].max())
    err = float(np.linalg.norm((fm.V - ref.V) * wr[:, None] / wc[None, :]) * np.sqrt(2.0)); bound, res = fm.rounding(wrow, wc, keep); bblk, _ = fm.rounding(wrow_blk, wc, keep)
    out = dict(J=J, M=M, M2=M2, Lm=Lm, N1=N1, P=fm.P, Q=fm.Q, nc=fm.nc, t_matmul=t_ref, t_fft=t_fft, fft_over_matmul=t_fft / t_ref, err=err, bound_allrows=bound, bound_blockrows=bblk, m_it=fm.m_it)
    print(json.dumps(out)); return 0


def piece():
    """the FFT sweep of the first columns only (J small), at the sizes of a case: the time and the rounding bound from the logged norms, and what the bound adds to a and b_N if every piece's columns had the
    first piece's per-column bound (the pieces' norms differ little: they start from unit columns of the same fields)"""
    fl = fb.load_fields(KW["fields"]); J, M2, Lm, N1, J0 = (int(KW[k]) for k in ("J", "M2", "Lm", "N1", "J0")); FFTMats.group = int(KW.get("group", 24)); JF = int(KW.get("JF", 90))
    t0 = time.time(); fm = FFTMats(fb.FloatFields(fl, N1), J, M2, Lm, N1, tol=1e-15); t_fft = time.time() - t0
    wf = fb.fwh.wfun("H", 2.0, float(J0)); wrow = float(wf(JF, 29)); mi = np.arange(1, M2 + 1, 2); jj, mm = np.repeat(np.arange(JF + 2), len(mi)), np.tile(mi, JF + 2); S = float(np.sqrt(2.0 * (1.0 / wf(jj, mm) ** 2).sum() + 2.0))
    wc = np.append(wf(*fm.cols), 1.0); bound, res = fm.rounding(wrow, wc, np.ones(fm.nc, bool)); e_col = max(r["e_col"] for r in res); full = wrow * e_col * S
    print(json.dumps(dict(J=J, M2=M2, Lm=Lm, N1=N1, P=fm.P, Q=fm.Q, nc=fm.nc, t_fft=t_fft, m_it=fm.m_it, e_col=[r["e_col"] for r in res], err_weighted_full=full, adds_to_a_and_bN=full * float(KW.get("a_dag", 8.9002e7)), rem=fm.rem)))
    return 0


def table():
    """the CSV of the step 2 numbers from the JSON files of the commands (--rate, --chunk, --compare, --est, --piece, --out)"""
    import csv
    rows = []
    for l in open(KW["rate"]):
        d = json.loads(l)
        for k in ("dgemm_gflops", "section_mul_gflops", "regrouped_gflops"): rows.append(dict(source="rate", case=f"threads {d['threads']}", quantity=k, value=d[k]["mean"], note=f"best {d[k]['best']:.4g} worst {d[k]['worst']:.4g}; n {d['n']} nc {d['nc']}"))
    c = json.load(open(KW["chunk"])); rows += [dict(source="chunk", case=f"nc {c['nc']} one thread", quantity=k, value=c[k], note="D 100 fields, P 288 Q 600") for k in ("t_fft", "t_matmul", "fft_over_matmul", "diff")]
    c = json.load(open(KW["compare"])); rows += [dict(source="compare", case="J 24 M 9 M2 21", quantity=k, value=c[k], note="whole section, one thread") for k in ("t_matmul", "t_fft", "fft_over_matmul", "err", "bound_allrows", "bound_blockrows")]
    c = json.load(open(KW["est"])); rows += [dict(source="estimate", case="D 100 a priori", quantity=k, value=c[k], note="from the fields' norms, mu 2u") for k in ("e_P_col", "err_weighted", "adds")]
    c = json.load(open(KW["piece"])); rows += [dict(source="piece", case="D 100 J 11 columns", quantity=k, value=c[k], note="logged norms, one thread, extended to the other powers by the largest per-column bound") for k in ("t_fft", "nc", "err_weighted_full", "adds_to_a_and_bN")]
    if "chunk_own" in KW:
        c = json.load(open(KW["chunk_own"])); rows += [dict(source="chunk_own", case=f"nc {c['nc']} one thread", quantity=k, value=c[k], note="own transform, D 100 fields, P 288 Q 594") for k in ("t_fft_first", "t_fft", "t_matmul", "fft_over_matmul", "diff")]
        c = json.load(open(KW["est_own"])); rows += [dict(source="estimate_own", case="D 100 a priori", quantity=k, value=c[k], note="own transform, from the fields' norms, mu 2u; extrapolated") for k in ("eps", "e_P_col", "err_weighted", "adds")]
        c = json.load(open(KW["piece_own"])); rows += [dict(source="piece_own", case="D 100 J 11 columns", quantity=k, value=c[k], note="own transform, logged norms, one thread") for k in ("t_fft", "err_weighted_full", "adds_to_a_and_bN", "rem")]
        rows.append(dict(source="piece_own", case="D 100 J 11 columns", quantity="e_col_max", value=max(c["e_col"]), note="own transform, logged norms, one thread"))
    with open(KW["out"], "w", newline="") as fh:
        w = csv.DictWriter(fh, ["source", "case", "quantity", "value", "note"], lineterminator="\n"); w.writeheader(); [w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()}) for r in rows]
    print("wrote", KW["out"], len(rows), "rows"); return 0


def main():
    FFTMats.fft = KW.get("fft", "own"); FFTMats.cap = float(KW.get("cap", 3e-14))
    cmd = POS[0] if POS else ""
    if cmd == "estimate": return estimate()
    if cmd == "check": return check()
    if cmd == "chunk": return chunk()
    if cmd == "compare": return compare()
    if cmd == "piece": return piece()
    if cmd == "table": return table()
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main())
