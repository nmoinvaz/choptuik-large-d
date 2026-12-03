"""Condition number of the RT prototype's Jacobian in Reiterer and Trubowitz's weighted l1 norm (issue #373).

    python3 solver/rt/rt_cond_w1.py --selftest [--mutate=noweights|rowsums|sensnoop]      (planted checks; exit 1 on failure)
    python3 solver/rt/rt_cond_w1.py OUT.jsonl STATE.npz ... [--grid=NtxN] [--perturb=1.1e-16]    (f64; rt_run.py states)
    python3 solver/rt/rt_cond_w1.py OUT.jsonl --profile PROF.npz --grid=NtxN [--perturb=1.1e-16]  (f64; hp state mapped)
    python3 solver/rt/rt_cond_w1.py OUT.jsonl --profile PROF.npz --grid=NtxN --arb=256           (arb; hp state mapped)
    python3 solver/rt/rt_cond_w1.py OUT.jsonl --state STATE.npz --grid=NtxN --arb=256            (arb; RT state resampled)
    --allow_unraw (scratch output), --no_guard (skip the planted check that guards a run; for --mutate demonstrations)

Norm. RT (arXiv:1203.3766, Sec. 5, "Weighted l1 norms"): for v = sum v_mn e^{i m tau / 2} e^{i n theta}, xi = cos theta,
tau of period 4 pi, m, n in Z (the Chebyshev series is the 2 pi Fourier series in theta, even in theta),
    |z|_C = |Re z| + |Im z|,  |v|_V = sum_{m,n in Z} k1^|m| k2^|n| |v_mn|_C = sum_{m,n >= 0} (2 - d_m0)(2 - d_n0) k1^m k2^n
    |v_mn|_C,  |v_1..4|_V = sum of the four,  |lambda + v| = kstar |lambda| + |v|_V,  k1 = 65/64, k2 = 5/4, kstar = 1,
    and |O|_{Y<-X} = sup |Ox|_Y / |x|_X (the sup of the inversely weighted column sums). In the real basis
    cos(m tau / 2) T_n(xi), sin(m tau / 2) T_n(xi) with coefficients A_mn, B_mn this is sum k1^m k2^n (|A_mn| + |B_mn|)
    (checked below against the literal formula). Our t is RT's tau (period 2 pi, Theta: t -> t + 2 pi): m = 2k for the
    periodic fields (k the harmonic), m = 2k + 1 for omega_4 (e^{i (k + 1/2) t}). The even-N_t Nyquist cosine of a
    periodic field is the coefficient at m = N_t.

Operator. J is the matrix Newton factors (rt_model.RT.jacobian: rows the residual (E1 on xi > 0, E2, E3, E4, phase row),
columns the unknowns (omega_1 on xi > 0, omega_2, omega_3, omega_4, mu)). J_c = T_r J T_u^-1 with T the grid-to-
coefficient maps (a DCT in xi, a real Fourier map in t, each field's own parity: omega_1 and E1 are odd in xi, so
odd n only). The residual rows are measured in the same norm as the unknowns (each E_i a function of (t, xi), as RT's
S Omega in V); the phase row is scaled to the coefficient A_{1,0} of cos(t/2) T_0 in omega_4, weight k1; mu has weight
kstar. kappa_w = |J_c|_w |J_c^-1|_w, from the full inverse.

What the numbers are: computed values of this finite matrix (the collocation Jacobian at the stated state and grid),
in f64 (with its sensitivity to a 1.1e-16 relative entrywise perturbation) or in arb at two precisions, from an
approximate inverse. They are not rigorous bounds, and not RT's constants (those are for the infinite-dimensional
operator with its high-frequency identity block).

Selftest (each check can fail; written before the runs):
  maps       T_an T_syn = I for every field kind; the odd-xi analysis equals extension + full analysis; the arb maps equal
             the f64 maps to 1e-14.
  literal    for random z (rt.unpack's fields) the production norm of z equals RT's formula evaluated literally from
             complex FFT coefficients over all of Z^2, and equals its folded form (2 - d)(2 - d); the phase row equals
             A_{1,0} of the residual's own phase entry.
  operators  planted physical operators through the production path, closed forms from k1, k2 only: multiplication by
             xi (k2, from the constant column), by cos t (k1^2 periodic, (k1^2 + 1)/2 for omega_4), by both (their
             product), d_t of rt.dt (N_t/2 - 1, N_t/2 - 1/2), d_xi of rt.Dx (the sum over T_n' = 2n sum T_k).
  planted    A_c = W_r^-1 (P B Q) W_u with B = D (I + a e_0 1^T) (signed permutations P, Q mixing all fields): both
             |A|_w = max column sum of B and |A^-1|_w = max column sum of B^-1 are closed forms. Mapped to the grid
             (J = T_r^-1 A_c T_u) and run through the production code: |J|_w, |J^-1|_w, kappa_w to 1e-6; in f64 at a = 1e6
             and in arb at a = 1e30 (kappa_w about 8e31, beyond f64).
--mutate=noweights drops all weights (the planted, operator and literal checks must fail and the run's numbers change).
--mutate=rowsums uses row sums (the wrong, l-infinity-type, norm); the planted and operator checks must fail.
--mutate=sensnoop leaves the mu and phase weights unscaled in the sensitivity variants; the planted sens check must fail.
--mutate=xcscale drops the phase-scale correction of the inverse in the arb path; the arb path check must fail.
"""
import os
for _v in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "2")
import sys
import json
import time
import argparse
import numpy as np
import scipy.linalg as sl

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))

K1, K2, KSTAR = 65 / 64, 5 / 4, 1.0
MUT = None
for _a in sys.argv[1:]:
    if _a.startswith("--mutate="):
        MUT = _a.split("=", 1)[1]
assert MUT in (None, "noweights", "rowsums", "sensnoop", "xcscale"), f"unknown mutation {MUT}"


# ------------------------------------------------------------------ number back ends (exact rational arguments)
class F64:
    @staticmethod
    def cos(p, q):
        return float(np.cos(np.pi * p / q))

    @staticmethod
    def sin(p, q):
        return float(np.sin(np.pi * p / q))

    @staticmethod
    def q(c, d):
        return c / d


class ARB:
    @staticmethod
    def cos(p, q):
        import flint
        return (flint.arb(p) / q).cos_pi()

    @staticmethod
    def sin(p, q):
        import flint
        return (flint.arb(p) / q).sin_pi()

    @staticmethod
    def q(c, d):
        import flint
        return flint.arb(c) / d


# ------------------------------------------------------------------ the grid-to-coefficient maps
def trig_dofs(Nt, anti):
    """(m, kind) of the real trigonometric dofs on N_t points: kind 0 cos(m t / 2), kind 1 sin(m t / 2)."""
    d = []
    if anti:
        for j in range(Nt // 2):
            d += [(2 * j + 1, 0), (2 * j + 1, 1)]
    else:
        d.append((0, 0))
        for k in range(1, Nt // 2):
            d += [(2 * k, 0), (2 * k, 1)]
        d.append((Nt, 0))
    return d


def cheb_ns(N, odd):
    return [n for n in range(N + 1) if (n % 2 == 1 or not odd)]


def trig_lists(Nt, anti, ops):
    """Synthesis S[i][a] (grid <- coefficients) and analysis A[a][i] (their inverse, by orthogonality)."""
    dofs = trig_dofs(Nt, anti)
    S = [[(ops.cos if kd == 0 else ops.sin)((m * i) % (2 * Nt), Nt) for (m, kd) in dofs] for i in range(Nt)]
    c = [1 if (not anti and m in (0, Nt)) else 2 for (m, kd) in dofs]
    A = [[S[i][a] * ops.q(c[a], Nt) for i in range(Nt)] for a in range(len(dofs))]
    return S, A


def cheb_lists(N, odd, ops):
    """Synthesis S[j][v] = T_n(xi_j) and analysis A[v][j] on the Lobatto points xi_j = cos(pi j / N); odd: only the
    points j < (N + 1) / 2 (xi > 0) and the odd n, for a function odd in xi (stored on xi > 0)."""
    ns = cheb_ns(N, odd)
    js = range((N + 1) // 2) if odd else range(N + 1)
    S = [[ops.cos((j * n) % (2 * N), N) for n in ns] for j in js]
    A = []
    for n in ns:
        row = []
        for j in js:
            hj = 0.5 if j in (0, N) else 1
            v = ops.cos((j * n) % (2 * N), N) * ops.q((2 - (n == 0) - (n == N)) * (2 if odd else 1) * hj, N)
            row.append(v)
        A.append(row)
    return S, A


def maps64(Nt, N):
    out = {}
    for anti in (False, True):
        St, At = (np.array(x) for x in trig_lists(Nt, anti, F64))
        for odd in (False, True):
            if anti and odd:
                continue
            Sx, Ax = (np.array(x) for x in cheb_lists(N, odd, F64))
            out[(anti, odd)] = (At, St, Ax, Sx)
    return out


class Layout:
    """Blocks of the unknown z = [omega_1 (xi > 0), omega_2, omega_3, omega_4, mu] and of the residual F = [E1 (xi > 0),
    E2, E3, E4, phase], in rt_model.RT's order; key = (t antiperiodic, odd in xi)."""

    def __init__(self, Nt, N):
        assert Nt % 2 == 0 and N % 2 == 1
        self.Nt, self.N, self.h = Nt, N, (N + 1) // 2
        keys = [(False, True), (False, False), (False, False), (True, False)]
        names = [("w1", "E1"), ("w2", "E2"), ("w3", "E3"), ("w4", "E4")]
        self.blocks, off = [], 0
        for (nu, nr), key in zip(names, keys):
            size = Nt * (self.h if key[1] else N + 1)
            self.blocks.append((nu, nr, off, size, key))
            off += size
        self.L, self.imu = off + 1, off
        self.s_ph = 2 / (np.pi * Nt)          # phase row (pi Nt / 2) A_{1,0} of omega_4 -> A_{1,0}

    def nx(self, key):
        return self.h if key[1] else self.N + 1

    def weights(self, honor_mut=True):
        """(w_u, w_r): weights of the unknown and of the residual coefficient dofs, in the layout's order."""
        wu, wr = np.empty(self.L), np.empty(self.L)
        for nu, nr, off, size, (anti, odd) in self.blocks:
            m = np.array([d[0] for d in trig_dofs(self.Nt, anti)], float)
            n = np.array(cheb_ns(self.N, odd), float)
            w = (K1 ** m[:, None] * K2 ** n[None, :]).ravel()
            wu[off:off + size] = wr[off:off + size] = w
        wu[self.imu], wr[self.imu] = KSTAR, K1
        if honor_mut and MUT == "noweights":
            wu[:] = wr[:] = 1.0
        return wu, wr

    def label(self, side, idx):
        """name, kind, m, n of coefficient dof idx (side 'u' unknowns, 'r' residual)."""
        if idx == self.imu:
            return "mu" if side == "u" else "phase"
        for nu, nr, off, size, (anti, odd) in self.blocks:
            if off <= idx < off + size:
                a, v = divmod(idx - off, self.nx((anti, odd)))
                m, kd = trig_dofs(self.Nt, anti)[a]
                return f"{nu if side == 'u' else nr} {'cos' if kd == 0 else 'sin'} m={m} n={cheb_ns(self.N, odd)[v]}"


def _left(Tt, Tx, M):
    """(Tt kron Tx) M for M with row index (a, j) row-major."""
    nt, nx = Tt.shape[1], Tx.shape[1]
    M3 = np.ascontiguousarray(M).reshape(nt, nx, -1)
    M3 = np.tensordot(Tt, M3, axes=(1, 0))
    M3 = np.tensordot(Tx, M3, axes=(1, 1))
    return M3.transpose(1, 0, 2).reshape(Tt.shape[0] * Tx.shape[0], -1)


def transform64(lay, M, left, right, maps):
    """Blockwise T_left M T_right of an L x L matrix. left 'an' = T_r, 'syn' = T_r^-1 (rows); right 'syn' = T_u^-1,
    'an' = T_u (columns). The phase row carries the scale s_ph, mu the identity."""
    L = lay.L
    out = np.empty((L, L))
    sp = lay.s_ph if left == "an" else 1 / lay.s_ph
    for (_, _, r0, rs, rkey) in lay.blocks:
        At, St, Ax, Sx = maps[rkey]
        Lt, Lx = (At, Ax) if left == "an" else (St, Sx)
        for (_, _, c0, cs, ckey) in lay.blocks:
            At2, St2, Ax2, Sx2 = maps[ckey]
            Rt, Rx = (St2, Sx2) if right == "syn" else (At2, Ax2)
            blk = _left(Lt, Lx, M[r0:r0 + rs, c0:c0 + cs])
            out[r0:r0 + rs, c0:c0 + cs] = _left(Rt.T, Rx.T, blk.T).T
        out[r0:r0 + rs, L - 1] = _left(Lt, Lx, M[r0:r0 + rs, L - 1:L])[:, 0]       # the mu column
    for (_, _, c0, cs, ckey) in lay.blocks:                                       # the phase row
        At2, St2, Ax2, Sx2 = maps[ckey]
        Rt, Rx = (St2, Sx2) if right == "syn" else (At2, Ax2)
        out[L - 1, c0:c0 + cs] = sp * _left(Rt.T, Rx.T, M[L - 1:L, c0:c0 + cs].T)[:, 0]
    out[L - 1, L - 1] = sp * M[L - 1, L - 1]
    return out


# ------------------------------------------------------------------ norms
def opnorm(A, w_to, w_from, chunk=1024):
    """sup |Ax|_{w_to} / |x|_{w_from}: the largest inversely weighted column sum, and its column. --mutate=rowsums
    returns the largest row sum instead (the norm of the l-infinity-type dual, which is wrong here)."""
    n = A.shape[1]
    if MUT == "rowsums":
        s = np.zeros(A.shape[0])
        for c in range(0, n, chunk):
            s += np.abs(A[:, c:c + chunk]) @ w_from[c:c + chunk]
        s /= w_to
    else:
        s = np.empty(n)
        for c in range(0, n, chunk):
            s[c:c + chunk] = w_to @ np.abs(A[:, c:c + chunk])
        s /= w_from
    j = int(np.argmax(s))
    return float(s[j]), j


def vec_norm(lay, zc):
    """|z|_w of a coefficient vector in the unknown layout."""
    return float(lay.weights()[0] @ np.abs(zc))


SENS = (("mu x0.1", 0.1, 1.0), ("mu x10", 10.0, 1.0), ("phase x0.1", 1.0, 0.1), ("phase x10", 1.0, 10.0))


def kappa_w64(lay, J, maps, perturb=None, keep=False, sens=False):
    """Weighted norms of J and J^-1 from the full f64 inverse of J_c. perturb: relative entrywise N(0, eps^2) noise on
    J_c first (the f64 rounding scale; the inverse then shows whether f64 resolves it). sens: kappa_w again with the
    weight of mu (kappa*) and of the phase row scaled by 0.1 and 10, which are conventions of this code, not RT's."""
    Jc = transform64(lay, J, "an", "syn", maps)
    if perturb:
        rng = np.random.default_rng(12345)
        for c in range(0, Jc.shape[1], 512):
            Jc[:, c:c + 512] *= 1 + perturb * rng.normal(size=Jc[:, c:c + 512].shape)
    wu, wr = lay.weights()
    one = np.ones(lay.L)
    variants = [("base", 1.0, 1.0)] + list(SENS) if sens else []
    wv = []
    for _, fu, fr in variants:
        if MUT == "sensnoop":
            fu = fr = 1.0
        wu2, wr2 = wu.copy(), wr.copy()
        wu2[lay.imu] *= fu
        wr2[lay.imu] *= fr
        wv.append((wu2, wr2))
    nJv = [opnorm(Jc, wr2, wu2)[0] for wu2, wr2 in wv]
    nJ, jJ = opnorm(Jc, wr, wu)
    nJ1, _ = opnorm(Jc, one, one)
    X = sl.inv(Jc, overwrite_a=True, check_finite=False)
    nX, jX = opnorm(X, wu, wr)
    nX1, _ = opnorm(X, one, one)
    rec = dict(norm_J=nJ, norm_inv=nX, kappa_w=nJ * nX, norm_J_unweighted=nJ1, norm_inv_unweighted=nX1,
               kappa_1=nJ1 * nX1, argmax_J=lay.label("u", jJ), argmax_inv=lay.label("r", jX))
    if sens:
        k = {name: nj * opnorm(X, wu2, wr2)[0] for (name, _, _), nj, (wu2, wr2) in zip(variants, nJv, wv)}
        rec["kappa_w_sens"] = k
        rec["sens_base_err"] = abs(k["base"] / rec["kappa_w"] - 1)       # the unscaled variant must be the base value
    return rec


# ------------------------------------------------------------------ arb path
def kron_arb(A, B):
    import flint
    ra, ca, rb, cb = A.nrows(), A.ncols(), B.nrows(), B.ncols()
    ent = [A[i, k] * B[j, l] for i in range(ra) for j in range(rb) for k in range(ca) for l in range(cb)]
    return flint.arb_mat(ra * rb, ca * cb, ent)


def maps_arb(lay):
    import flint
    out = {}
    mk = lambda x: flint.arb_mat(len(x), len(x[0]), [v for r in x for v in r])
    for anti in (False, True):
        St, At = (mk(x) for x in trig_lists(lay.Nt, anti, ARB))
        for odd in (False, True):
            if anti and odd:
                continue
            Sx, Ax = (mk(x) for x in cheb_lists(lay.N, odd, ARB))
            out[(anti, odd)] = dict(an=kron_arb(At, Ax), syn=kron_arb(St, Sx))
    return out


def transform_arb(lay, Mo, left, right, maps):
    """transform64 in arb; Mo and the result are L x L object arrays."""
    import flint
    L = lay.L
    out = np.empty((L, L), dtype=object)
    sp = flint.arb(2) / (flint.arb.pi() * lay.Nt)
    sp = sp if left == "an" else 1 / sp
    for (_, _, r0, rs, rkey) in lay.blocks:
        Kl = maps[rkey][left]
        for (_, _, c0, cs, ckey) in lay.blocks:
            Kr = maps[ckey]["syn" if right == "syn" else "an"]
            blk = flint.arb_mat(rs, cs, Mo[r0:r0 + rs, c0:c0 + cs].ravel().tolist())
            res = Kl * blk * Kr
            out[r0:r0 + rs, c0:c0 + cs] = np.array(res.entries(), dtype=object).reshape(rs, cs)
        col = flint.arb_mat(rs, 1, Mo[r0:r0 + rs, L - 1].tolist())
        out[r0:r0 + rs, L - 1] = np.array((Kl * col).entries(), dtype=object)
    for (_, _, c0, cs, ckey) in lay.blocks:
        Kr = maps[ckey]["syn" if right == "syn" else "an"]
        row = flint.arb_mat(1, cs, Mo[L - 1, c0:c0 + cs].tolist())
        out[L - 1, c0:c0 + cs] = np.array((row * Kr).entries(), dtype=object) * sp
    out[L - 1, L - 1] = Mo[L - 1, L - 1] * sp
    return out


def to_f64(entries, shape):
    return np.array([float(e.mid()) for e in entries]).reshape(shape)


def kappa_w_arb_dense(lay, Jo, prec):
    """Weighted norms of J_c = T_r J T_u^-1 and of its approximate inverse, all in arb at prec bits (J_c's entries
    are read at f64 only for the norm sums, which have no cancellation). Dense transforms: for small L, the check of
    kappa_w_arb."""
    import flint
    flint.ctx.prec = prec
    L = lay.L
    Jc = transform_arb(lay, Jo, "an", "syn", maps_arb(lay))
    A = flint.arb_mat(L, L, Jc.ravel().tolist())
    I = flint.arb_mat(L, L, [1 if i == j else 0 for i in range(L) for j in range(L)])
    X = A.solve(I, algorithm="approx")
    Jf, Xf = to_f64(A.entries(), (L, L)), to_f64(X.entries(), (L, L))
    wu, wr = lay.weights()
    one = np.ones(L)
    nJ, jJ = opnorm(Jf, wr, wu)
    nX, jX = opnorm(Xf, wu, wr)
    nJ1, _ = opnorm(Jf, one, one)
    nX1, _ = opnorm(Xf, one, one)
    return dict(norm_J=nJ, norm_inv=nX, kappa_w=nJ * nX, norm_J_unweighted=nJ1, norm_inv_unweighted=nX1,
                kappa_1=nJ1 * nX1, argmax_J=lay.label("u", jJ), argmax_inv=lay.label("r", jX))


def kappa_w_arb(lay, Jo, prec):
    """Weighted norms of J_c and J_c^-1 with the inverse X of J (grid basis, L x L object array of arb) formed in arb at
    prec bits. J, X and the residual R = I - J X (a ball product: bounds the error of X) are then read at f64 midpoints
    and moved to coefficient space in f64: J_c = T_r J T_u^-1, X_c = T_u X T_r^-1, R_c = T_r R T_r^-1. The transforms are
    well conditioned and the norm sums have no cancellation, so this agrees with kappa_w_arb_dense (check_arb_paths)
    at 1e-13, at a fraction of the memory. delta = |R_c|_w bounds the relative error of |J^-1|_w by delta / (1 - delta)."""
    import flint
    flint.ctx.prec = prec
    L = lay.L
    A = flint.arb_mat(L, L, Jo.ravel().tolist())
    I = flint.arb_mat(L, L, [1 if i == j else 0 for i in range(L) for j in range(L)])
    X = A.solve(I, algorithm="approx")
    R = I - A * X
    Jf, Xf, Rf = (to_f64(M.entries(), (L, L)) for M in (A, X, R))
    del A, X, R, I
    maps = maps64(lay.Nt, lay.N)
    Jc = transform64(lay, Jf, "an", "syn", maps)
    sp = lay.s_ph
    Xc = transform64(lay, Xf, "an", "syn", maps)            # row mu and column phase carry T_r's scale: put them right
    if MUT != "xcscale":
        Xc[L - 1, :] /= sp
        Xc[:, L - 1] /= sp
    Rc = transform64(lay, Rf, "an", "syn", maps)
    Rc[:, L - 1] /= sp
    wu, wr = lay.weights()
    one = np.ones(L)
    nJ, jJ = opnorm(Jc, wr, wu)
    nX, jX = opnorm(Xc, wu, wr)
    nJ1, _ = opnorm(Jc, one, one)
    nX1, _ = opnorm(Xc, one, one)
    delta, _ = opnorm(Rc, wr, wr)
    return dict(norm_J=nJ, norm_inv=nX, kappa_w=nJ * nX, norm_J_unweighted=nJ1, norm_inv_unweighted=nX1,
                kappa_1=nJ1 * nX1, argmax_J=lay.label("u", jJ), argmax_inv=lay.label("r", jX), residual_w=delta,
                kappa_w_err_bound=nJ * nX * delta / (1 - delta) if delta < 1 else None)


# ------------------------------------------------------------------ selftest
def literal_norm(f, anti, Nt, N):
    """RT's formula evaluated literally for a real field f (Nt, N + 1) on the grid: complex coefficients v_mn of
    e^{i m t / 2} e^{i n theta} (an FFT in t, an FFT in theta over the evenly extended Lobatto values; the Nyquist
    bins of the truncated series are split between +-), then sum over Z^2 of k1^|m| k2^|n| (|Re v| + |Im v|), and the
    folded form (2 - d_m0)(2 - d_n0) over m, n >= 0. Returns both."""
    t = 2 * np.pi * np.arange(Nt) / Nt
    g = f * (np.exp(-0.5j * t)[:, None] if anti else 1)
    G = np.fft.fft(g, axis=0) / Nt
    k = np.fft.fftfreq(Nt, 1.0 / Nt).astype(int)
    ms = {}
    for kk, row in zip(k, G):
        if anti:
            ms[2 * kk + 1] = row
        elif kk == -Nt // 2:                                       # Nyquist: e^{+-i (Nt/2) t} coincide on the grid
            ms[Nt] = ms[-Nt] = row / 2
        else:
            ms[2 * kk] = row
    out = {}
    for m, row in ms.items():
        ext = np.concatenate([row, row[N - 1:0:-1]])               # theta_j = pi j / N, j = 0 .. 2N - 1, even in theta
        V = np.fft.fft(ext) / (2 * N)
        for n in range(-N + 1, N + 1):
            if n == N:
                out[(m, N)] = out[(m, -N)] = V[N] / 2
            else:
                out[(m, n)] = V[n % (2 * N)]
    full = sum(K1 ** abs(m) * K2 ** abs(n) * (abs(v.real) + abs(v.imag)) for (m, n), v in out.items())
    fold = sum((2 - (m == 0)) * (2 - (n == 0)) * K1 ** m * K2 ** n * (abs(v.real) + abs(v.imag))
               for (m, n), v in out.items() if m >= 0 and n >= 0)
    return float(full), float(fold)


def check_maps(Nt, N):
    ok, worst = True, 0.0
    maps = maps64(Nt, N)
    for key, (At, St, Ax, Sx) in maps.items():
        e = max(np.abs(At @ St - np.eye(At.shape[0])).max(), np.abs(Ax @ Sx - np.eye(Ax.shape[0])).max())
        worst = max(worst, e)
    # odd-xi analysis = extension + full analysis
    Ax_full = maps[(False, False)][2]
    Ext = np.zeros((N + 1, (N + 1) // 2))
    for j in range((N + 1) // 2):
        Ext[j, j], Ext[N - j, j] = 1, -1
    alt = Ax_full[1::2] @ Ext
    e2 = np.abs(alt - maps[(False, True)][2]).max()
    ok &= worst < 1e-13 and e2 < 1e-13
    msg = f"maps {Nt}x{N}: |An Syn - I| {worst:.1e}, odd analysis vs extension {e2:.1e}"
    import flint
    flint.ctx.prec = 160
    lay = Layout(Nt, N)
    ma = maps_arb(lay)
    e3 = 0.0
    for key, d in ma.items():
        At, St, Ax, Sx = maps[key]
        for nm, M in (("an", np.kron(At, Ax)), ("syn", np.kron(St, Sx))):
            K = d[nm]
            e3 = max(e3, max(abs(float(K[i, j].mid()) - M[i, j]) for i in range(M.shape[0]) for j in range(M.shape[1])))
    ok &= e3 < 1e-14
    return bool(ok), msg + f", arb vs f64 {e3:.1e}"


def check_literal(Nt, N, seed=7):
    from rt_model import RT
    rt = RT(5.0, Nt, N)
    lay = Layout(Nt, N)
    maps = maps64(Nt, N)
    rng = np.random.default_rng(seed)
    z = rng.normal(size=lay.L) / (1 + 0.3 * rng.uniform(size=lay.L) * 30)
    w1, w2, w3, w4, mu = rt.unpack(z)
    wu = lay.weights(honor_mut=True)[0]
    prod, lit, fold = 0.0, 0.0, 0.0
    for (nu, _, off, size, key), f in zip(lay.blocks, (w1[0], w2[0], w3[0], w4[0])):
        At, St, Ax, Sx = maps[key]
        zb = z[off:off + size]
        c = _left(At, Ax, zb[:, None])[:, 0]
        prod += float(wu[off:off + size] @ np.abs(c))
        a, b = literal_norm(f, key[0], Nt, N)
        lit += a
        fold += b
    prod += KSTAR * abs(z[lay.imu])
    lit += KSTAR * abs(z[lay.imu])
    fold += KSTAR * abs(z[lay.imu])
    e = max(abs(prod / lit - 1), abs(fold / lit - 1))
    # the phase row of the production residual is pi Nt / 2 times A_{1,0} of omega_4
    c4 = _left(maps[(True, False)][0], maps[(True, False)][2], z[lay.blocks[3][2]:lay.blocks[3][2] + lay.blocks[3][3], None])[:, 0]
    ph = rt.residual(z)[0][-1]
    e_ph = abs(ph / (np.pi * Nt / 2) - c4[0 * (N + 1) + 0]) / max(abs(ph), 1e-300)
    ok = e < 1e-12 and e_ph < 1e-12
    return ok, f"literal {Nt}x{N}: production {prod:.9e} literal {lit:.9e} folded {fold:.9e} (rel {e:.1e}), phase row {e_ph:.1e}"


def fwd_norm(lay, J, maps):
    Jc = transform64(lay, J, "an", "syn", maps)
    wu, wr = lay.weights()
    return opnorm(Jc, wr, wu)[0]


def cheb_deriv_norm(N):
    best = 0.0
    for n in range(N + 1):
        s = sum((0.5 if k == 0 else 1.0) * K2 ** k for k in range(n - 1, -1, -2))
        best = max(best, 2 * n * s / K2 ** n)
    return best


def check_operators(Nt, N):
    from rt_model import RT
    rt = RT(5.0, Nt, N)
    lay = Layout(Nt, N)
    maps = maps64(Nt, N)
    Ct = np.diag(np.cos(rt.t))
    ident_t = np.eye(Nt)
    dtm = {}
    for anti in (False, True):
        cols = []
        for i in range(Nt):
            e = np.zeros((1, Nt, 1))
            e[0, i, 0] = 1
            cols.append(rt.dt(e, anti)[0, :, 0])
        dtm[anti] = np.array(cols).T
    ok, lines = True, []
    for bi, (nu, _, off, size, key) in enumerate(lay.blocks):
        anti, odd = key
        nx = lay.nx(key)
        Ix = np.eye(nx)
        ops = []
        c = (K1 ** 2 + 1) / 2 if anti else K1 ** 2
        ops.append(("cos t", np.kron(Ct, Ix), c))
        ops.append(("d_t", np.kron(dtm[anti], Ix), Nt / 2 - (0.5 if anti else 1.0)))
        if not odd:
            ops.append(("xi", np.kron(ident_t, np.diag(rt.xi)), K2))
            ops.append(("cos t xi", np.kron(Ct, np.diag(rt.xi)), c * K2))
            ops.append(("d_xi", np.kron(ident_t, rt.Dx), cheb_deriv_norm(N)))
        for name, O, want in ops:
            J = np.zeros((lay.L, lay.L))
            J[off:off + size, off:off + size] = O
            got = fwd_norm(lay, J, maps)
            e = abs(got / want - 1)
            ok &= e < 1e-9
            lines.append(f"  {nu} {name}: {got:.10g} vs closed form {want:.10g} (rel {e:.1e})")
    return ok, f"operators {Nt}x{N}:\n" + "\n".join(lines)


def planted_full(L, alpha, seed, pin=None):
    """B = P D (I + alpha e_0 1^T) Q with random signed permutations: B, B^-1 (assembled from the closed form, no inverse
    computed) and the closed-form column-sum norms of both. pin: the index that the permutations send the dominant row
    of B and of B^-1 to (so that the weight conventions of that index decide the norms)."""
    rng = np.random.default_rng(seed)
    d = np.exp(rng.uniform(np.log(0.1), np.log(10.0), size=L)) * rng.choice([-1, 1], size=L)
    B0 = np.diag(d)
    B0[0, :] += d[0] * alpha
    inv0 = np.eye(L) - alpha / (1 + alpha) * np.outer(np.eye(L)[0], np.ones(L))
    inv0 = inv0 / d[None, :]
    n_B = max(np.abs(B0).sum(0))
    n_I = max(np.abs(inv0).sum(0))
    P, Q = rng.permutation(L), rng.permutation(L)
    sg, sh = rng.choice([-1, 1], size=L), rng.choice([-1, 1], size=L)
    if pin is not None:
        for perm in (P, Q):
            i = int(np.flatnonzero(perm == 0)[0])
            perm[i], perm[pin] = perm[pin], perm[i]
    B = (sg[:, None] * B0[P][:, Q]) * sh[None, :]
    Binv = (sh[:, None] * inv0[Q][:, P]) * sg[None, :]               # M^-1[j, i] = inv0[Q[j], P[i]]
    return B, Binv, float(n_B), float(n_I)


def planted_B(L, alpha, seed):
    B, _, n_B, n_I = planted_full(L, alpha, seed)
    return B, n_B, n_I


def check_planted_sens(Nt, N, alpha=1e4, seed=6):
    """kappa_w under scaled mu and phase weights: the dominant row of B is the phase row and that of B^-1 the mu row,
    so the scaled conventions change the closed-form column sums, which are formed from B and B^-1 directly."""
    lay = Layout(Nt, N)
    maps = maps64(Nt, N)
    B, Binv, nB, nI = planted_full(lay.L, alpha, seed, pin=lay.imu)
    assert abs(B @ Binv - np.eye(lay.L)).max() < 1e-9 * (1 + alpha)
    wu, wr = lay.weights(honor_mut=False)
    Ac = B * wu[None, :] / wr[:, None]
    J = transform64(lay, Ac, "syn", "an", maps)
    rec = kappa_w64(lay, J, maps, sens=True)
    err, parts = [], []
    for name, fu, fr in (("base", 1.0, 1.0),) + SENS:
        wu2, wr2 = wu.copy(), wr.copy()
        wu2[lay.imu] *= fu
        wr2[lay.imu] *= fr
        nb = max((np.abs(B) * (wr2 / wr)[:, None] * (wu / wu2)[None, :]).sum(0))
        ni = max((np.abs(Binv) * (wu2 / wu)[:, None] * (wr / wr2)[None, :]).sum(0))
        err.append(abs(rec["kappa_w_sens"][name] / (nb * ni) - 1))
        parts.append(f"{name} {rec['kappa_w_sens'][name]:.4e} vs {nb * ni:.4e}")
    return max(err) < 1e-6, f"planted sens {Nt}x{N} (a = {alpha:.0e}): " + ", ".join(parts) + f" (rel {max(err):.1e})"


def check_planted(Nt, N, alpha, seed=3):
    lay = Layout(Nt, N)
    maps = maps64(Nt, N)
    B, nB, nI = planted_B(lay.L, alpha, seed)
    wu, wr = lay.weights(honor_mut=False)
    Ac = B * wu[None, :] / wr[:, None]
    J = transform64(lay, Ac, "syn", "an", maps)
    rec = kappa_w64(lay, J, maps)
    e = [abs(rec["norm_J"] / nB - 1), abs(rec["norm_inv"] / nI - 1), abs(rec["kappa_w"] / (nB * nI) - 1)]
    return max(e) < 1e-6, (f"planted f64 {Nt}x{N} (a = {alpha:.0e}): |J| {rec['norm_J']:.8e} vs {nB:.8e}, |J^-1| "
                           f"{rec['norm_inv']:.8e} vs {nI:.8e}, kappa_w {rec['kappa_w']:.6e} vs {nB * nI:.6e} "
                           f"(rel {max(e):.1e})")


def check_planted_arb(Nt, N, alpha_exp=30, seed=5, prec=256):
    import flint
    flint.ctx.prec = prec
    arb = flint.arb
    lay = Layout(Nt, N)
    L = lay.L
    rng = np.random.default_rng(seed)
    alpha = arb(10) ** alpha_exp
    dm = np.exp(rng.uniform(np.log(0.1), np.log(10.0), size=L)) * rng.choice([-1, 1], size=L)
    d = [arb(float(x)) for x in dm]
    P, Q = rng.permutation(L), rng.permutation(L)
    sg, sh = rng.choice([-1, 1], size=L), rng.choice([-1, 1], size=L)
    B0 = np.empty((L, L), dtype=object)
    for i in range(L):
        for j in range(L):
            B0[i, j] = d[i] * ((1 if i == j else 0) + (alpha if i == 0 else 0))
    nB = max(sum((abs(B0[i, j]) for i in range(L)), arb(0)) for j in range(L))
    r = alpha / (1 + alpha)
    nI = max(sum((abs(((1 if i == j else 0) - (r if i == 0 else 0)) / d[j]) for i in range(L)), arb(0)) for j in range(L))
    B = np.empty((L, L), dtype=object)
    for i in range(L):
        for j in range(L):
            B[i, j] = B0[P[i], Q[j]] * int(sg[i] * sh[j])
    # weights in arb (exact rationals)
    wu_a, wr_a = [], []
    for nu, nr, off, size, (anti, odd) in lay.blocks:
        m = [d_[0] for d_ in trig_dofs(Nt, anti)]
        n = cheb_ns(N, odd)
        w = [(arb(65) / 64) ** mm * (arb(5) / 4) ** nn for mm in m for nn in n]
        wu_a += w
        wr_a += w
    wu_a.append(arb(1))
    wr_a.append(arb(65) / 64)
    Ac = np.empty((L, L), dtype=object)
    for i in range(L):
        for j in range(L):
            Ac[i, j] = B[i, j] * wu_a[j] / wr_a[i]
    maps = maps_arb(lay)
    J = transform_arb(lay, Ac, "syn", "an", maps)
    rec = kappa_w_arb(lay, J, prec)
    tB, tI = float(nB.mid()), float(nI.mid())
    e = [abs(rec["norm_J"] / tB - 1), abs(rec["norm_inv"] / tI - 1), abs(rec["kappa_w"] / (tB * tI) - 1)]
    return max(e) < 1e-6, (f"planted arb {Nt}x{N} at {prec} bits (a = 1e{alpha_exp}): |J| {rec['norm_J']:.8e} vs "
                           f"{tB:.8e}, |J^-1| {rec['norm_inv']:.8e} vs {tI:.8e}, kappa_w {rec['kappa_w']:.6e} vs "
                           f"{tB * tI:.6e} (rel {max(e):.1e})")


def check_arb_paths(Nt, N, alpha=1e4, seed=9, prec=256):
    """kappa_w_arb (f64 transforms of J, X, R) against kappa_w_arb_dense (arb transforms, J_c inverted in arb) and the
    closed forms, on a planted matrix whose dominant rows are the phase row and the mu row, where the scale of the
    phase row decides the norms."""
    import flint
    lay = Layout(Nt, N)
    L = lay.L
    maps = maps64(Nt, N)
    B, Binv, nB, nI = planted_full(L, alpha, seed, pin=lay.imu)
    wu, wr = lay.weights(honor_mut=False)
    J = transform64(lay, B * wu[None, :] / wr[:, None], "syn", "an", maps)
    flint.ctx.prec = prec
    Jo = np.array([flint.arb(float(v)) for v in J.ravel()], dtype=object).reshape(L, L)
    r1 = kappa_w_arb(lay, Jo, prec)
    r2 = kappa_w_arb_dense(lay, Jo, prec)
    e = [abs(r1[k] / r2[k] - 1) for k in ("norm_J", "norm_inv", "kappa_w")]
    e += [abs(r1["kappa_w"] / (nB * nI) - 1)]
    ok = max(e) < 1e-9 and r1["residual_w"] < 1e-30
    return ok, (f"arb paths {Nt}x{N} (a = {alpha:.0e}, {prec} bits): kappa_w {r1['kappa_w']:.8e} vs dense "
                f"{r2['kappa_w']:.8e} vs closed form {nB * nI:.8e} (rel {max(e):.1e}), residual {r1['residual_w']:.1e}")


def run_checks(quick=False):
    res = []
    steps = [lambda: check_maps(6, 7), lambda: check_literal(6, 7), lambda: check_literal(8, 9),
             lambda: check_operators(6, 7), lambda: check_operators(8, 9),
             lambda: check_planted(6, 7, 1e6), lambda: check_planted(8, 9, 1e4, seed=4),
             lambda: check_planted_sens(6, 7), lambda: check_planted_sens(8, 9, seed=8)]
    if not quick:
        steps.append(lambda: check_planted_arb(4, 5))
        steps.append(lambda: check_arb_paths(4, 5))
        steps.append(lambda: check_arb_paths(6, 7, seed=10))
    else:
        steps = [lambda: check_literal(6, 7), lambda: check_planted(6, 7, 1e6)]
    for s in steps:
        try:
            ok, msg = s()
        except Exception as ex:                         # an exception is a failed check
            ok, msg = False, f"exception {type(ex).__name__}: {ex}"
        print(("ok   " if ok else "FAIL ") + msg, flush=True)
        res.append(ok)
    return all(res)


# ------------------------------------------------------------------ real states
def record_common(lay, rt_kind, **kw):
    import flint
    return dict(D=kw.pop("D"), grid=[lay.Nt, lay.N], L=lay.L, mutate=MUT, kind=rt_kind,
                python_flint=flint.__version__, flint=getattr(flint, "__FLINT_VERSION__", None),
                weights=dict(k1=K1, k2=K2, kstar=KSTAR), **kw)


def load_state(f, grid, profile):
    """(D, rt, z, name): an rt_run.py state (resampled to grid if given) or an hp profile mapped onto grid."""
    from rt_model import RT
    if profile:
        from gg_to_rt import GGMap
        g = GGMap(f, verbose=False)
        rt = RT(g.D, *grid)
        z, _, _ = g.to_rt_phased(rt)
        return g.D, rt, z, os.path.basename(f)
    d = np.load(f)
    D = float(d["D"])
    rt = RT(D, int(d["Nt"]), int(d["N"]))
    z = d["z"]
    if grid:
        new = RT(D, *grid)
        z = rt.resample_to(z, new)
        rt = new
    return D, rt, z, os.path.basename(f)


def run_f64(out, files, grid, perturb, profile=False, sens=False):
    from rt_cond import extremes
    for f in files:
        t0 = time.time()
        D, rt, z, name = load_state(f, grid, profile)
        lay = Layout(rt.Nt, rt.N)
        assert lay.L == rt.L
        maps = maps64(rt.Nt, rt.N)
        F = float(np.abs(rt.residual(z)[0]).max())
        zc = np.concatenate([_left(maps[k][0], maps[k][2], z[o:o + sz, None])[:, 0] for _, _, o, sz, k in lay.blocks]
                            + [z[lay.imu:]])
        zw = float(lay.weights()[0] @ np.abs(zc))                  # |z|_w: high-n noise in z shows up here
        J = rt.jacobian(z)
        smax, smin, _, _ = extremes(J)
        t1 = time.time()
        rec = kappa_w64(lay, J, maps, sens=sens)
        del J
        rec = record_common(lay, "f64", D=D, state=name, resampled=bool(grid and not profile), mapped=bool(profile),
                            F=F, z_norm_w=zw, sigma_max=float(smax), sigma_min=float(smin), kappa_2=float(smax / smin),
                            resolved_2norm=bool(smin > 1e-14 * smax), **rec)
        if perturb:
            J = rt.jacobian(z)
            rp = kappa_w64(lay, J, maps, perturb=perturb)
            del J
            rec["perturb"] = perturb
            rec["kappa_w_perturbed"] = rp["kappa_w"]
            rec["kappa_w_change"] = rp["kappa_w"] / rec["kappa_w"] - 1
            rec["kappa_1_change"] = rp["kappa_1"] / rec["kappa_1"] - 1
            rec["resolved"] = bool(abs(rec["kappa_w_change"]) < 1e-2)       # f64 resolves kappa_w (criterion 3, #373)
        rec["secs"] = round(time.time() - t0, 1)
        write(out, rec)


def run_arb(out, profile, state, grid, prec, prec2=0):
    """kappa_w of the arb Jacobian (exact central differences of the arb residual at the f64 state) from the arb inverse
    at prec bits, and at prec2 if given (then the two must agree to 1e-6). resolved: the inverse's residual delta
    is below 1e-6, and the two precisions agree when both are run."""
    from rt_model import RT
    from rt_mp import RTmp
    from rt_cond_mp import jac_arb
    t0 = time.time()
    D, rt, z, src = load_state(profile or state, grid, bool(profile))
    lay = Layout(rt.Nt, rt.N)
    assert lay.L == rt.L
    F = float(np.abs(rt.residual(z)[0]).max())
    rm = RTmp(D, rt.Nt, rt.N, prec=max(prec, prec2) + 128)
    Jo = jac_arb(rm, z)
    t1 = time.time()
    r1 = kappa_w_arb(lay, Jo, prec)
    r2 = kappa_w_arb(lay, Jo, prec2) if prec2 else None
    agree = abs(r1["kappa_w"] / r2["kappa_w"] - 1) if r2 else None
    resolved = bool(r1["residual_w"] < 1e-6 and (agree is None or agree < 1e-6))
    rec = record_common(lay, "arb", D=D, state=src, mapped=bool(profile), F_f64=F, prec=[p for p in (prec, prec2) if p],
                        resolved=resolved, precision_agreement=agree, **r1)
    if r2:
        rec["at_prec2"] = {k: r2[k] for k in ("kappa_w", "norm_J", "norm_inv", "residual_w")}
    rec["secs"] = round(time.time() - t0, 1)
    rec["secs_norms"] = round(time.time() - t1, 1)
    write(out, rec)


def write(out, rec):
    with open(out, "a") as fo:
        fo.write(json.dumps(rec) + "\n")
    print(f"D {rec['D']} grid {rec['grid']} {rec.get('state', '')} {rec['kind']} L {rec['L']} |J|_w {rec['norm_J']:.4e} "
          f"|J^-1|_w {rec['norm_inv']:.4e} kappa_w {rec['kappa_w']:.4e} kappa_1 {rec['kappa_1']:.3e} "
          f"{'kappa_2 %.3e ' % rec['kappa_2'] if 'kappa_2' in rec else ''}"
          f"{'resolved ' + str(rec['resolved']) + ' ' if 'resolved' in rec else ''}"
          f"{'perturb change %.1e ' % rec['kappa_w_change'] if 'kappa_w_change' in rec else ''}"
          f"{'residual %.1e ' % rec['residual_w'] if 'residual_w' in rec else ''}"
          f"argmax J {rec['argmax_J']} / J^-1 {rec['argmax_inv']} {rec['secs']} s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out", nargs="?")
    ap.add_argument("files", nargs="*")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--mutate", default="")
    ap.add_argument("--grid", default="")
    ap.add_argument("--perturb", type=float, default=0.0)
    ap.add_argument("--sens", action="store_true")
    ap.add_argument("--arb", type=int, default=0)
    ap.add_argument("--arb2", type=int, default=0)
    ap.add_argument("--profile")
    ap.add_argument("--state")
    ap.add_argument("--allow_unraw", action="store_true")
    ap.add_argument("--no_guard", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        ok = run_checks()
        print("selftest " + ("passed" if ok else "FAILED"))
        sys.exit(0 if ok else 1)
    from raw_out import require_raw
    require_raw(a.out, allow=a.allow_unraw)
    if not a.no_guard and not run_checks(quick=True):
        print("planted guard FAILED: no run")
        sys.exit(1)
    grid = tuple(int(v) for v in a.grid.split("x")) if a.grid else None
    if a.arb:
        run_arb(a.out, a.profile, a.state or (a.files[0] if a.files and not a.profile else None), grid, a.arb, a.arb2)
    else:
        run_f64(a.out, [a.profile] if a.profile else a.files, grid, a.perturb, bool(a.profile), a.sens)


if __name__ == "__main__":
    main()
