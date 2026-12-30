"""Newton-Kantorovich test of the Fourier x Chebyshev (Reiterer-Trubowitz) formulation of rt_model.py, at D = 4 and below.
Numerical evidence in float64, not a proof.

    python3 rt_nk_test.py planted [--mutate=normF]
    python3 rt_nk_test.py walk  --start STATE.npz --D_to 3.5 --dD 0.1 --out DIR            (continue a state down in D)
    python3 rt_nk_test.py refine STATE.npz --grid NTxN --out FILE.npz                     (resample a state to a finer grid, Newton)
    python3 rt_nk_test.py decay STATE.npz [STATE.npz ...] [--csv solver/rt/data/rt_nk_decay.csv]
    python3 rt_nk_test.py nk    STATE.npz --blocks K:N,K:N,... [--kappa K1,K2] [--csv solver/rt/data/rt_nk_blocks.csv] [--profile solver/rt/data/rt_nk_profile.csv] [--mutate=NAME]

The closing condition. For F(x) = 0 with F exactly quadratic, x0 the stored solution and X an approximate inverse of DF(x0)
(row space to unknown space), T(x) = x - X F(x) maps the ball |x - x0| <= r into itself when Y + Z r + C r^2 <= r, with
    Y = |X F(x0)|,   Z = |I - X DF(x0)|,   C = sup |X B(a, b)| / (|a| |b|)   (D^2 F = 2 B),
so a root lies within r_- = ((1 - Z) - sqrt((1 - Z)^2 - 4 C Y)) / (2 C) of x0 when (1 - Z)^2 >= 4 C Y. Y is a norm of X F, in
the unknown space; |F| alone is not Y. `planted` checks this on a small quadratic problem whose root is known and whose
DF has singular values from 1 to 1e-3: the root must lie within r_-, and --mutate=normF (Y = |F|) must fail that (exit 1).

The norm. Coefficients a_{k,n} of e^{i k t} T_n(xi) (k + 1/2 for omega_4; the odd T_n only for omega_1, whose equation row is
odd as well), weights W = exp(kappa1 |k| + kappa2 n), |a| = sum |a_{k,n}| W (the same weights on the rows), |mu| and the
phase row with weight 1; an operator's norm is the largest weighted column sum. The Jacobian J of the collocation (exact:
the residual is quadratic) is carried to this basis by the Fourier and Chebyshev transforms of the fine grid of STATE.npz.
The space is that fine grid's coefficients; beyond it nothing is measured.

The block B = {|k| <= K, n <= Nb} (all fields, mu). X is the inverse of [[J_BB, J_Bc], [0, P_cc]]: J_BB^-1 on B, P_cc^-1
off B, and -J_BB^-1 J_Bc P_cc^-1 between (the tail columns' coupling into the block rows), with the principal part
P = i k + mu ((1 + xi) d_xi + 1) (omega_1: 2 (i k + mu (xi d_xi + 1))), upper triangular in n with diagonal i k + mu (n + 1);
Z is reported whole and as Z_leak (columns in B: P^-1 J_cB) and Z_tail (columns
off B: I - P^-1 J_cc, and J_Bc to B). C is the largest of |X B(e_a, e_b)| over the low modes (all pairs with |k| <= 1, n <= 3) and --npairs (1000)
random pairs, a lower bound of the supremum (a measured maximum over a sample, not an enclosure).
Y is that of x0 = the stored solution with the coefficients off B set to zero. The columns |k| = Nt/2 of omega_1..3 alias with
-k on the grid and have no principal part there: they are put in B at every n, so Z does not measure them.

--ytol T (both commands) fails when Y > T. In `planted`, --dist sets the distance of x0 from the root (3e-4; 0 puts x0 on it).

--mutate (each exits 1 with a FAIL line): coef scales the coefficient of Omega_3 by 1.01 in the residual (the quadratic
term), move changes one coefficient of x0 by 1e-6 (an absolute error of that size in the stored solution), small takes
the block K:N = 1:3 so that Z fails (leak or tail, not Y). The final check fails when (1 - Z)^2 < 4 C Y at the largest block.
`planted` takes normF (Y = |F|), quad (the quadratic term x 1.01 in F) and move (--move, default 1e-6, in one coefficient of x0;
with --dist=0 --ytol=1e-9 it fires through Y; with the default distance 3e-4 it does not, since Y is dominated by the distance).
"""
import argparse
import csv
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
import la
from rt_model import RT


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


def r_minus(Y, Z, C):
    disc = (1 - Z) ** 2 - 4 * C * Y
    if Z >= 1 or disc < 0:
        return None
    return ((1 - Z) - np.sqrt(disc)) / (2 * C)


# ------------------------------------------------------------------------------------------------ planted problem
def planted(mutate=None, move=1e-6, dist=3e-4, ytol=None, seed=3):
    """F(x) = A x + B(x, x) - c, root x*, DF(x0) with singular values from 1 to 1e-3, X the inverse of DF(x0) off by 1e-3."""
    rng = np.random.default_rng(seed)
    n = 12
    w = 1.3 ** np.arange(n)
    U, _ = np.linalg.qr(rng.normal(size=(n, n)))
    V, _ = np.linalg.qr(rng.normal(size=(n, n)))
    A = U @ np.diag(np.logspace(0, -3, n)) @ V.T
    Bt = 0.05 * rng.normal(size=(n, n, n))
    Bt = (Bt + Bt.transpose(0, 2, 1)) / 2

    def B(a, b):
        return np.einsum("ijk,j,k->i", Bt, a, b)

    xs = rng.normal(size=n) * 0.3
    c = A @ xs + B(xs, xs)
    F = lambda x: A @ x + B(x, x) - c
    DF = lambda x: A + 2 * np.einsum("ijk,k->ij", Bt, x)
    wn = lambda v: (np.abs(v) * w).sum()
    opn = lambda M: (np.abs(M) * w[:, None] / w[None, :]).sum(0).max()
    # x0 = x* displaced along the weakest right singular vector of DF(x*): |F| is 1e-3 |XF|
    u, s, vt = np.linalg.svd(DF(xs))
    x0 = xs + dist * vt[-1] / wn(vt[-1])
    X = np.linalg.inv(DF(x0)) @ (np.eye(n) + 1e-3 * rng.normal(size=(n, n)))
    if mutate == "quad":
        F = lambda x: A @ x + 1.01 * B(x, x) - c
    if mutate == "move":
        x0 = x0 + move * np.eye(n)[3] / w[3]
    Y = wn(X @ F(x0)) if mutate != "normF" else wn(F(x0))
    Z = opn(np.eye(n) - X @ DF(x0))
    C = max(wn(X @ B(np.eye(n)[a] / w[a], np.eye(n)[b] / w[b])) for a in range(n) for b in range(n))
    dist = wn(xs - x0)
    rm = r_minus(Y, Z, C)
    print(f"planted: |XF| {wn(X @ F(x0)):.3e}  |F| {wn(F(x0)):.3e}  Y {Y:.3e}  Z {Z:.3e}  C {C:.3e}  r_- "
          f"{'none' if rm is None else format(rm, '.3e')}  true distance {dist:.3e}")
    if ytol is not None and Y > ytol:
        fail(f"Y = {Y:.3e} above the stored-solution tolerance {ytol:g}")
    if rm is None:
        fail("the closing condition does not hold on the planted problem")
    if dist > rm * (1 + 1e-9):
        fail(f"the root is outside r_-: distance {dist:.3e} > {rm:.3e}")
    print("PASS: the root lies within r_-")


# ------------------------------------------------------------------------------------------------ coefficient space
class Coef:
    """The collocation grid of an RT model as a coefficient space, and the weights and the principal part on it."""

    def __init__(self, m, kappa):
        self.m = m
        Nt, N1, h = m.Nt, m.N + 1, len(m.pos)
        self.Nt, self.N1, self.h, self.L = Nt, N1, h, m.L
        i = np.arange(N1)
        self.Cm = np.cos(np.pi * np.outer(i, i) / m.N)
        self.Cinv = np.linalg.inv(self.Cm)
        self.odd = np.arange(1, N1, 2)
        self.Cp = self.Cm[np.ix_(m.pos, self.odd)]
        self.Cpi = np.linalg.inv(self.Cp)
        kint = np.fft.fftfreq(Nt, 1.0 / Nt)
        self.kint = kint
        self.E = np.exp(1j * np.outer(m.t, kint))
        self.Einv = np.conj(self.E.T) / Nt
        self.E4 = np.exp(1j * np.outer(m.t, kint + 0.5))
        self.E4inv = np.linalg.inv(self.E4)
        # index layout: segment s (0: omega_1 on xi > 0, 1..3: omega_2..4), (k, n) with k major; then mu
        self.nI = [h, N1, N1, N1]
        self.off = np.cumsum([0] + [Nt * q for q in self.nI])
        kf = np.zeros(self.L)
        nf = np.zeros(self.L)
        kv = np.zeros(self.L)
        for s in range(4):
            kk = kint + (0.5 if s == 3 else 0.0)
            nn = self.odd if s == 0 else np.arange(N1)
            sl = slice(self.off[s], self.off[s + 1])
            kf[sl] = np.repeat(np.abs(kk), self.nI[s])
            kv[sl] = np.repeat(kk, self.nI[s])
            nf[sl] = np.tile(nn, Nt)
        kf[-1] = nf[-1] = 0.0
        self.kabs, self.kval, self.nidx = kf, kv, nf
        self.set_kappa(kappa)

    def set_kappa(self, kappa):
        self.kappa = kappa
        W = np.exp(kappa[0] * self.kabs + kappa[1] * self.nidx)
        W[-1] = 1.0
        self.W = W

    def mask(self, K, Nb):
        B = (np.floor(self.kabs) <= K) & (self.nidx <= Nb)
        B[-1] = True
        return B

    # --- values <-> coefficients
    def to_coef(self, z):
        out = np.zeros(self.L, complex)
        Nt, N1, h = self.Nt, self.N1, self.h
        for s in range(4):
            v = z[self.off[s]:self.off[s + 1]].reshape(Nt, self.nI[s])
            Ci = self.Cpi if s == 0 else self.Cinv
            Ei = self.E4inv if s == 3 else self.Einv
            out[self.off[s]:self.off[s + 1]] = (Ei @ v @ Ci.T).ravel()
        out[-1] = z[-1]
        return out

    def to_val(self, a):
        z = np.zeros(self.L)
        Nt = self.Nt
        for s in range(4):
            c = a[self.off[s]:self.off[s + 1]].reshape(Nt, self.nI[s])
            Cs = self.Cp if s == 0 else self.Cm
            Es = self.E4 if s == 3 else self.E
            z[self.off[s]:self.off[s + 1]] = (Es @ c @ Cs.T).real.ravel()
        z[-1] = a[-1].real
        return z

    def row_coef(self, F):
        """Residual rows (values) -> coefficients, same layout (rows E1 odd on xi > 0, E2..E4, phase)."""
        return self.to_coef(F)

    def jac_coef(self, Jv):
        """J (values) -> complex Jacobian in the coefficient bases."""
        L, Nt = self.L, self.Nt
        Jc = np.zeros((L, L), complex)
        tmp = np.zeros((L, L), complex)
        for s in range(4):
            sl = slice(self.off[s], self.off[s + 1])
            A = Jv[:, sl].reshape(L, Nt, self.nI[s])
            Es = self.E4 if s == 3 else self.E
            Cs = self.Cp if s == 0 else self.Cm
            T1 = np.einsum("rji,jk->rki", A, Es, optimize=True)
            tmp[:, sl] = np.einsum("rki,in->rkn", T1, Cs, optimize=True).reshape(L, -1)
        tmp[:, -1] = Jv[:, -1]
        for s in range(4):
            sl = slice(self.off[s], self.off[s + 1])
            A = tmp[sl, :].reshape(Nt, self.nI[s], L)
            Ei = self.E4inv if s == 3 else self.Einv
            Ci = self.Cpi if s == 0 else self.Cinv
            T1 = np.einsum("kj,jic->kic", Ei, A, optimize=True)
            Jc[sl, :] = np.einsum("ni,kic->knc", Ci, T1, optimize=True).reshape(-1, L)
        Jc[-1, :] = tmp[-1, :]
        return Jc

    def principal_inverse(self, mu):
        """Block diagonal P^-1 as a sparse matrix: blocks (field, k) of size nI, upper triangular in n."""
        m = self.m
        xi = m.xi
        P_all = self.Cinv @ (np.diag(1 + xi) @ m.Dx + np.eye(self.N1)) @ self.Cm
        P_one = self.Cinv @ (np.diag(xi) @ m.Dx + np.eye(self.N1)) @ self.Cm
        blocks = []
        for s in range(4):
            for k in self.kint:
                kk = k + (0.5 if s == 3 else 0.0)
                if s != 3 and abs(k) == self.Nt // 2:
                    kk = 0.0
                if s == 0:
                    Pm = 2 * (1j * kk * np.eye(self.h) + mu * P_one[np.ix_(self.odd, self.odd)])
                else:
                    Pm = 1j * kk * np.eye(self.N1) + mu * P_all
                blocks.append(np.linalg.inv(Pm))
        blocks.append(np.eye(1))
        return sps.block_diag(blocks, format="csr")


def planes(rt, z):
    return rt.residual(z[None, :])[0]


def pad_state(zs, rt_from, rt_to):
    return rt_from.resample_to(zs, rt_to)


def load(path, coef_mut=1.0):
    d = np.load(path)
    rt = RT(float(d["D"]), int(d["Nt"]), int(d["N"]), coef_mut=coef_mut)
    return rt, d["z"].copy()


# ------------------------------------------------------------------------------------------------ walk
def walk(a):
    rt0, z0 = load(a.start)
    D = rt0.D
    zs = [(D, z0)]
    os.makedirs(a.out, exist_ok=True)
    while D > a.D_to + 1e-9:
        D = round(D - a.dD, 6)
        if len(zs) >= 2:
            (Da, za), (Db, zb) = zs[-2], zs[-1]
            guess = zb + (zb - za) * (D - Db) / (Db - Da)
        else:
            guess = zs[-1][1]
        rt = RT(D, rt0.Nt, rt0.N)
        t0 = time.time()
        z, ok, hist = rt.newton(guess, tol=1e-12, it_max=12, verbose=False)
        print(f"D {D}: converged {ok}  max|F| {hist[-1]:.2e}  Delta {rt.delta(z)[0]:.12f}  mu {z[-1]:.9f}  "
              f"{time.time() - t0:.0f}s", flush=True)
        if not ok:
            fail(f"Newton stalled at D = {D}")
        zs.append((D, z))
        np.savez(os.path.join(a.out, f"rt_D{D:.4f}_{rt.Nt}x{rt.N}.npz"), z=z, D=D, Nt=rt.Nt, N=rt.N)


def refine(a):
    rt0, z0 = load(a.states[0])
    Nt, N = (int(v) for v in a.grid.split("x"))
    rt = RT(rt0.D, Nt, N)
    z = rt0.resample_to(z0, rt)
    t0 = time.time()
    z, ok, hist = rt.newton(z, tol=1e-12, it_max=10, verbose=False)
    print(f"D {rt.D}  {rt0.Nt}x{rt0.N} -> {Nt}x{N}: max|F| {', '.join(f'{h:.1e}' for h in hist)}  Delta {rt.delta(z)[0]:.12f}  "
          f"mu {z[-1]:.9f}  {time.time() - t0:.0f}s", flush=True)
    if not ok:
        fail("Newton did not reach 1e-12 on the finer grid")
    np.savez(a.out, z=z, D=rt.D, Nt=Nt, N=N)


# ------------------------------------------------------------------------------------------------ decay
def rate(vals, floor_rel=1e-11):
    """Exponential rate r of max-coefficient sequence v_j ~ exp(-r j), by a la.polyfit line over the entries between
    1e-3 and floor_rel * max (the line's slope, fit spread not an error bar)."""
    v = np.asarray(vals, float)
    j = np.arange(len(v))
    top = v.max()
    sel = (v < 1e-3 * top) & (v > floor_rel * top)
    if sel.sum() < 4:
        return float("nan")
    return -la.polyfit(j[sel] - j[sel].mean(), np.log(v[sel]), 1)[0]


def decay_row(path):
    rt, z = load(path)
    co = Coef(rt, (0.0, 0.0))
    a = co.to_coef(z)
    rows = {}
    for s, name in enumerate(("w1", "w2", "w3", "w4")):
        c = np.abs(a[co.off[s]:co.off[s + 1]].reshape(co.Nt, co.nI[s]))
        # combine +k and -k: k index i and its mirror; use |k| classes
        kk = np.abs(co.kint + (0.5 if s == 3 else 0.0))
        kc = np.floor(kk).astype(int)
        by_k = np.array([c[kc == q].max(0).max() for q in range(kc.max() + 1)])
        by_n = c.max(0)
        rows[name] = (rate(by_k), rate(by_n), by_k, by_n)
    return rt.D, rt.Nt, rt.N, rows, z[-1]


def decay(a):
    out = []
    for p in a.states:
        D, Nt, N, rows, mu = decay_row(p)
        rk = min(r[0] for r in rows.values() if np.isfinite(r[0]))
        rn = min(r[1] for r in rows.values() if np.isfinite(r[1]))
        print(f"D {D}  grid {Nt}x{N}  mu {mu:.8f}  rate in k {', '.join(f'{n} {r[0]:.3f}' for n, r in rows.items())}  "
              f"rate in n {', '.join(f'{n} {r[1]:.3f}' for n, r in rows.items())}  min k {rk:.3f} min n {rn:.3f}")
        out.append([D, Nt, N, mu] + [rows[n][i] for n in rows for i in (0, 1)] + [rk, rn])
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["D", "Nt", "N", "mu"] + [f"{n}_rate_{x}" for n in ("w1", "w2", "w3", "w4") for x in ("k", "n")]
                       + ["min_rate_k", "min_rate_n"])
            for r in out:
                w.writerow([f"{x:.6g}" if isinstance(x, float) else x for x in r])


# ------------------------------------------------------------------------------------------------ nk
def pair_products(co, rt, rng, npairs):
    """B(e_a, e_b) in coefficients for the low modes (|k| <= 1, n <= 3, all pairs) and npairs random pairs, as columns.
    The unit vectors are the real parts of the weighted coefficient vectors, so every argument has weighted norm <= 1."""
    W = co.W
    low = np.where((np.floor(co.kabs) <= 1) & (co.nidx <= 3) & (np.arange(co.L) < co.L - 1))[0]
    pairs = [(p, q) for i, p in enumerate(low) for q in low[i:]]
    pairs += [(int(p), int(q)) for p, q in rng.integers(0, co.L - 1, size=(npairs, 2))]
    Fz = rt.residual(np.zeros((1, co.L)))[0]
    cols = np.zeros((co.L, len(pairs)), complex)
    for s0 in range(0, len(pairs), 128):
        chunk = pairs[s0:s0 + 128]
        va, vb = np.zeros((len(chunk), co.L)), np.zeros((len(chunk), co.L))
        for r, (p, q) in enumerate(chunk):
            ea, eb = np.zeros(co.L, complex), np.zeros(co.L, complex)
            ea[p] = 1.0 / W[p]
            eb[q] = 1.0 / W[q]
            va[r], vb[r] = co.to_val(ea), co.to_val(eb)
        Bab = (rt.residual(va + vb) - rt.residual(va) - rt.residual(vb) + Fz[None, :]) / 2
        for r in range(len(chunk)):
            cols[:, s0 + r] = co.row_coef(Bab[r])
    return cols


def nk(a):
    mut = a.mutate
    rt, z = load(a.states[0], coef_mut=1.01 if mut == "coef" else 1.0)
    rt_ok = RT(rt.D, rt.Nt, rt.N)
    kappa = tuple(float(x) for x in a.kappa.split(","))
    co = Coef(rt_ok, kappa)
    t0 = time.time()
    Jv = rt_ok.jacobian(z)
    Jc = co.jac_coef(Jv)
    del Jv
    Pinv = co.principal_inverse(z[-1])
    W = co.W
    a_sol = co.to_coef(z)
    nyq = np.zeros(co.L, bool)
    for s in range(3):
        nyq[co.off[s]:co.off[s + 1]] = (co.kabs[co.off[s]:co.off[s + 1]] == co.Nt // 2)
    print(f"D {rt.D}  grid {rt.Nt}x{rt.N}  L {co.L}  kappa {kappa}  Jacobian in coefficients {time.time() - t0:.0f}s", flush=True)
    rng = np.random.default_rng(1)
    t0 = time.time()
    Bcols = pair_products(co, rt, rng, a.npairs)
    print(f"  {Bcols.shape[1]} products B(e_a, e_b) in {time.time() - t0:.0f}s", flush=True)
    blocks = [tuple(int(v) for v in b.split(":")) for b in a.blocks.split(",")]
    if mut == "small":
        blocks = [(1, 3)]
    rows = []
    for K, Nb in blocks:
        t1 = time.time()
        Bm = co.mask(K, Nb) | nyq
        ib, ic = np.where(Bm)[0], np.where(~Bm)[0]
        XBB = np.linalg.inv(Jc[np.ix_(ib, ib)])
        Pcc = Pinv[ic][:, ic]
        Xm = np.zeros((co.L, co.L), complex)
        Xm[np.ix_(ib, ib)] = XBB
        Xm[np.ix_(ic, ic)] = Pcc.toarray()
        Xm[np.ix_(ib, ic)] = -XBB @ (Pcc.T @ Jc[np.ix_(ib, ic)].T).T
        t2 = time.time()
        M = -(Xm @ Jc)
        M[np.arange(co.L), np.arange(co.L)] += 1.0
        colw = (np.abs(M) * W[:, None]).sum(0) / W
        Z, Zleak, Ztail = colw.max(), colw[ib].max(), (colw[ic].max() if len(ic) else 0.0)
        Zup = ((np.abs(M[ib][:, ic]) * W[ib, None]).sum(0) / W[ic]).max() if len(ic) else 0.0
        Zcc = ((np.abs(M[ic][:, ic]) * W[ic, None]).sum(0) / W[ic]).max() if len(ic) else 0.0
        if a.profile:
            prof = np.where(Bm, 0.0, colw)
            new = not os.path.exists(a.profile)
            with open(a.profile, "a", newline="") as f:
                w = csv.writer(f, lineterminator="\n")
                if new:
                    w.writerow(["D", "Nt", "N", "K", "Nb", "axis", "index", "column_sum_off_block"])
                head = [rt.D, rt.Nt, rt.N, K, Nb]
                for n in range(int(co.nidx.max()) + 1):
                    sel = (co.nidx == n) & ~Bm
                    w.writerow(head + ["n", n, f"{prof[sel].max():.6g}" if sel.any() else ""])
                for k in range(int(np.floor(co.kabs.max())) + 1):
                    sel = (np.floor(co.kabs) == k) & ~Bm
                    w.writerow(head + ["k", k, f"{prof[sel].max():.6g}" if sel.any() else ""])
        a0 = np.where(Bm & ~nyq, a_sol, 0.0)
        if mut == "move":
            j = ib[len(ib) // 2]
            a0[j] += a.move / W[j]
        z0 = co.to_val(a0)
        F = co.row_coef(rt.residual(z0[None, :])[0])
        Y = (np.abs(Xm @ F) * W).sum()
        Fnorm = (np.abs(F) * W).sum()
        Cmax = (np.abs(Xm @ Bcols) * W[:, None]).sum(0).max()
        del M
        rm = r_minus(Y, Z, Cmax)
        print(f"  K {K:2d} Nb {Nb:3d} |B| {len(ib):5d}  Z {Z:.3e} (leak {Zleak:.3e}, tail {Ztail:.3e} = block rows {Zup:.2e}, "
              f"tail rows {Zcc:.2e})  Y {Y:.3e} (|F| {Fnorm:.3e})  C {Cmax:.3e}  r_- "
              f"{'none' if rm is None else format(rm, '.3e')}  {time.time() - t1:.0f}s (X {t2 - t1:.0f}s)", flush=True)
        rows.append([rt.D, rt.Nt, rt.N, kappa[0], kappa[1], K, Nb, len(ib), Z, Zleak, Ztail, Zup, Zcc, Y, Fnorm, Cmax,
                     rm if rm is not None else float("nan")])
        del Xm
        if a.csv:
            new = not os.path.exists(a.csv)
            with open(a.csv, "a", newline="") as f:
                w = csv.writer(f)
                if new:
                    w.writerow(["D", "Nt", "N", "kappa1", "kappa2", "K", "Nb", "size", "Z", "Z_leak", "Z_tail", "Z_tail_blockrows",
                                "Z_tail_tailrows", "Y", "F_norm", "C", "r_minus"])
                w.writerow([f"{x:.6g}" if isinstance(x, float) else x for x in rows[-1]])
    last = rows[-1]
    Z, Y, Cc = last[8], last[13], last[15]
    if a.ytol is not None and Y > a.ytol:
        fail(f"Y = {Y:.3e} above the stored-solution tolerance {a.ytol:g}")
    if Z >= 1:
        fail(f"Z = {Z:.3e} >= 1 at the block K {blocks[-1][0]} Nb {blocks[-1][1]} (leak {last[9]:.2e}, tail {last[10]:.2e})")
    if (1 - Z) ** 2 < 4 * Cc * Y:
        fail(f"(1 - Z)^2 = {(1 - Z) ** 2:.3e} < 4 C Y = {4 * Cc * Y:.3e}")
    print("PASS: the closing condition holds at the largest block of this grid")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["planted", "walk", "refine", "decay", "nk"])
    ap.add_argument("states", nargs="*")
    ap.add_argument("--start")
    ap.add_argument("--D_to", type=float)
    ap.add_argument("--dD", type=float, default=0.1)
    ap.add_argument("--out", default=".")
    ap.add_argument("--blocks", default="4:9,8:17,12:25")
    ap.add_argument("--kappa", default="0.2,0.2")
    ap.add_argument("--grid")
    ap.add_argument("--csv")
    ap.add_argument("--profile")
    ap.add_argument("--npairs", type=int, default=1000)
    ap.add_argument("--move", type=float, default=1e-6)
    ap.add_argument("--dist", type=float, default=3e-4)
    ap.add_argument("--ytol", type=float)
    ap.add_argument("--mutate")
    a = ap.parse_args()
    if a.cmd == "planted":
        planted(a.mutate, a.move, a.dist, a.ytol)
    elif a.cmd == "walk":
        walk(a)
    elif a.cmd == "refine":
        refine(a)
    elif a.cmd == "decay":
        decay(a)
    else:
        nk(a)


if __name__ == "__main__":
    main()
