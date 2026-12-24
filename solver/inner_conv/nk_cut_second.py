#!/usr/bin/env python3
"""nk_cut_second.py: a Newton-Kantorovich proof that the M-harmonic system at D = infinity has a solution with a
convergent center series (#360).  The method and its bounds are proof/A_cut_second.md, sections 2 to 8.

The unknowns are the scaled coefficients Y[j, mu] = Y_(j,mu) rho^j (odd |mu| <= M), c[p, nu] = c_(p,nu) rho^p (even
|nu| <= M + 1) and omega.  [.] cuts a product to the harmonics of its result:
    F_Y = Y - A[c B[cY]],   F_c = c - 1 - C[c[YY]]/4,   F_w = Y[0,1] + Y[0,-1]
    A: 1/(2j+1+i mu w),   B: row j from row j+1 by 2(j+1)/(2j+2+i mu w)/rho,   C: row p from row p-1 by rho/p.

From this directory (the centers go into DIR and are reused):
    python3 nk_cut_second.py table --Ms 1,3,5,7,9,11,13,15,17,19,21,23,25 --dir DIR --csv data/nk_cut_second.csv
    python3 nk_cut_second.py verify --centre DIR/centre_M9.json --probe 3
    python3 nk_cut_second.py verify --centre DIR/centre_M9.json --mutate wshift   # exit 1; also ainv, drop, early, late
    python3 nk_cut_second.py verify --centre DIR/centre_M9.json --probe 3 --mutate tabs                        # exit 1; also farj
"""
import argparse, hashlib, json, os, sys, time
from decimal import ROUND_CEILING, ROUND_FLOOR, Context

import numpy as np
from scipy.signal import convolve2d, fftconvolve

RHO = (5, 128)
S = 128                                                  # the center lives on the grid 2^-S
PREC = 700
U = 2.0 ** -53
INF = 1 + 1e-9                                           # covers the float rounding of sums of nonnegative terms
W_INF = 2 * np.pi / 1.64389375
# start values only, with no weight in the proof: A, omega / W_INF, [(B_nu, C_nu)] of conv.py's ZEROS
START = {1: (2.5421480475, 0.7769940136, []), 3: (2.7264758856, 1.0156030948, [(0.14441947847, 0.01108742589)])}


def gam(n): return 4 * n * U / (1 - 4 * n * U)


# ---- arrays: rows are powers, columns are centered harmonics ----

def hw(a): return (a.shape[1] - 1) // 2


def cut(a, H):
    """the harmonics |m| <= H of a"""
    out = np.zeros((a.shape[0], 2 * H + 1), a.dtype)
    if a.dtype == object: out[:] = 0
    k = min(H, hw(a)); out[:, H - k:H + k + 1] = a[:, hw(a) - k:hw(a) + k + 1]; return out


def rows(a, J):
    out = np.zeros((J, a.shape[1]), a.dtype)
    if a.dtype == object: out[:] = 0
    n = min(J, a.shape[0]); out[:n] = a[:n]; return out


def add(*arrs):
    J = max(a.shape[0] for a in arrs); H = max(hw(a) for a in arrs)
    return sum(rows(cut(a, H), J) for a in arrs)


def mus(a): return np.arange(-hw(a), hw(a) + 1)[None, :]


def powers(a): return np.arange(a.shape[0])[:, None]


def opA(f, w): return f / (2 * powers(f) + 1 + 1j * mus(f) * w)


def beta(f, w, rho):
    """the factor that takes row t of f to row t - 1 (0 at t = 0)"""
    d = 2 * powers(f) + 1j * mus(f) * w
    return 2 * powers(f) / np.where(d == 0, 1, d) / rho


def opB(f, w, rho): return (beta(f, w, rho) * f)[1:]


def opC(f, rho):
    out = np.zeros((f.shape[0] + 1, f.shape[1]), complex); out[1:] = rho * f / (powers(f) + 1); return out


def products(Y, c, w, rho, M, conv=fftconvolve):
    """the products of a center in float: P = [cY], Z = BP, P2 = [cZ], Y2 = [YY], Y2c = [c[YY]], Gw = the w column"""
    mul = lambda a, b, H: cut(conv(a, b), H)
    P = mul(c, Y, M); Z = opB(P, w, rho); P2 = mul(c, Z, M); Y2 = mul(Y, Y, M + 1); Y2c = mul(Y2, c, M + 1)
    d = 2 * powers(P) + 1j * mus(P) * w
    Zp = (-1j * mus(P) * beta(P, w, rho) / np.where(d == 0, 1, d) * P)[1:]
    Gw = add(-1j * mus(P2) * P2 / (2 * powers(P2) + 1 + 1j * mus(P2) * w) ** 2, opA(mul(c, Zp, M), w))
    return dict(P=P, Z=Z, P2=P2, Y2=Y2, Y2c=Y2c, Gw=Gw)


# ---- index sets and matrices ----

def grid(jlo, jhi, H, parity):
    """the indices (power, harmonic) with jlo <= power <= jhi, |harmonic| <= H, harmonic = parity mod 2"""
    m = np.arange(-H, H + 1); m = m[m % 2 == parity]
    return np.repeat(np.arange(jlo, jhi + 1), len(m)), np.tile(m, jhi + 1 - jlo)


def mulmat(f, rset, cset):
    """the matrix of multiplication by f from the indices cset to the indices rset: f[rj - cj, rm - cm]"""
    (rj, rm), (cj, cm) = rset, cset; H = hw(f)
    dj = rj[:, None] - cj[None, :]; dm = rm[:, None] - cm[None, :]
    ok = (dj >= 0) & (dj < f.shape[0]) & (np.abs(dm) <= H)
    np.clip(dj, 0, f.shape[0] - 1, out=dj); np.clip(dm + H, 0, 2 * H, out=dm)
    out = f[dj, dm]; out[~ok] = 0; return out


class Operands:
    """the factors of DG between given row and column indices; with ab every entry is replaced by its modulus"""

    def __init__(s, M, rho, w, c, Y, Z, Y2, rY, rC, cY, cC, ab=False):
        f = np.abs if ab else (lambda x: x)
        c, Y, Z, Y2 = f(c), f(Y), f(Z), f(Y2)
        I = grid(1, rY[0].max() + 1, M, 1); E = grid(0, max(rC[0].max() - 1, 0), M + 1, 0)
        low = (I[0] - 1, I[1]); rCs = (rC[0] - 1, rC[1])
        s.al = f(1 / (2 * rY[0] + 1 + 1j * rY[1] * w)); s.be = f(2 * I[0] / (2 * I[0] + 1j * I[1] * w) / rho)
        s.pw = np.where(rC[0] >= 1, rho / np.maximum(rC[0], 1), 0)
        s.T1 = mulmat(c, I, cY); s.T2 = mulmat(c, rY, low); s.T3 = mulmat(c, rCs, E); s.T4 = mulmat(Y, E, cY)
        s.TZ = mulmat(Z, rY, cC); s.TY = mulmat(Y, I, cC); s.TY2 = mulmat(Y2, rCs, cC)
        s.nI, s.nE = len(I[0]), len(E[0])

    def matrix(s):
        """DG: rows (rY, rC), columns (cY, cC)"""
        al, be, pw = s.al[:, None], s.be[:, None], s.pw[:, None]
        return np.block([[al * (s.T2 @ (be * s.T1)), al * (s.TZ + s.T2 @ (be * s.TY))],
                         [0.5 * pw * (s.T3 @ s.T4), 0.25 * pw * s.TY2]])

    def colsums(s, WY, Wc):
        """(WY, Wc) times DG: the weighted column sums over the rows, as two vectors over cY and cC"""
        uY = WY * s.al; uc = Wc * s.pw; v = (uY @ s.T2) * s.be
        return v @ s.T1 + 0.5 * ((uc @ s.T3) @ s.T4), uY @ s.TZ + v @ s.TY + 0.25 * (uc @ s.TY2)


class Block:
    """every harmonic at powers <= JB, and omega"""

    def __init__(s, M, JB):
        s.M, s.JB = M, JB
        s.Y = grid(0, JB, M, 1); s.C = grid(0, JB, M + 1, 0)
        s.nY, s.nC = len(s.Y[0]), len(s.C[0]); s.n = s.nY + s.nC + 1

    def yi(s, j, m): return j * (s.M + 1) + (m + s.M) // 2

    def ci(s, p, n): return s.nY + p * (s.M + 2) + (n + s.M + 1) // 2

    def vec(s, Y, c, w):
        """the block's coordinates of arrays of any shape"""
        get = lambda a, J, H: cut(rows(a, s.JB + 1), H)[J[0], H + J[1]]
        return np.concatenate([get(Y, s.Y, s.M), get(c, s.C, s.M + 1), [w]])

    def DF(s, rho, w, c, Y, Z, Y2, Gw, ab=False):
        """DF = I - DG on the block; with ab the matrix |DG| with the omega row left at 0"""
        o = Operands(s.M, rho, w, c, Y, Z, Y2, s.Y, s.C, s.Y, s.C, ab)
        G = np.zeros((s.n, s.n), float if ab else complex); G[:-1, :-1] = o.matrix()
        g = cut(rows(Gw, s.JB + 1), s.M)[s.Y[0], s.M + s.Y[1]]
        G[:s.nY, -1] = np.abs(g) if ab else g
        if ab: return G, max(o.nI, o.nE)
        D = -G; D[np.arange(s.n - 1), np.arange(s.n - 1)] += 1
        D[-1, s.yi(0, 1)] = D[-1, s.yi(0, -1)] = 1
        return D

    def weights(s, kappa): return np.concatenate([np.ones(s.nY), np.full(s.nC, kappa), [1.0]])


# ---- the center: float Newton, then exact polishing ----

def series_start(M, JB, A, w, H, rho):
    """the formal series at the center from the data, up to its smallest term"""
    mu = np.arange(-M, M + 1); nu = np.arange(-M - 1, M + 2)
    Y = np.zeros((JB + 1, 2 * M + 1), complex); Z = np.zeros_like(Y); c = np.zeros((JB + 1, 2 * M + 3), complex)
    c[0, M + 1] = 1; Y[0, M - 1] = 1j * A; Y[0, M + 1] = -1j * A
    for i, (B, C) in enumerate(H): m = 2 * i + 3; Y[0, M + m] = C - 1j * B; Y[0, M - m] = C + 1j * B
    E = np.zeros_like(c)
    conv = lambda a, b, K: cut(np.convolve(a, b)[None, :], K)[0]
    last = np.inf
    for j in range(JB):
        Z[j] = (2 * j + 1 + 1j * mu * w) * Y[j] - sum((conv(c[i], Z[j - i], M) for i in range(1, j + 1)), 0 * Y[0])
        E[j] = 0.5 * sum(conv(Y[i], Y[j - i], M + 1) for i in range(j + 1))
        c[j + 1] = rho / (2 * (j + 1)) * sum(conv(c[i], E[j - i], M + 1) for i in range(j + 1))
        new = (2 * j + 2 + 1j * mu * w) * rho * Z[j] / (2 * (j + 1)) - sum(conv(c[i], Y[j + 1 - i], M) for i in range(1, j + 2))
        size = np.abs(new).max()
        if j > 3 and size > max(2 * last, 1e-3 * A): c[j + 1] = 0; break
        Y[j + 1] = new; last = size
    return Y, c


def newton(M, JB, Y, c, w, rho, kappa, show=True, maxit=40):
    """damped Newton on the block rows in float"""
    B = Block(M, JB); d = B.weights(kappa); mask = (np.arange(-M, M + 1) % 2 == 1)

    def res(Y, c, w):
        q = products(Y, c, w, rho, M)
        cc = np.zeros((q["Y2c"].shape[0] + 1, 2 * M + 3), complex); cc[0, M + 1] = 1
        Gc = add(cc, opC(q["Y2c"], rho) / 4)
        FY = add(Y, -opA(q["P2"], w)); Fc = add(c, -Gc)
        return B.vec(FY, Fc, Y[0, M + 1] + Y[0, M - 1]), q

    def step(Y, c, w, dx):
        Y = Y.copy(); c = c.copy()
        Y[B.Y[0], M + B.Y[1]] += dx[:B.nY]; c[B.C[0], M + 1 + B.C[1]] += dx[B.nY:-1]
        return Y * mask, c, w + dx[-1].real

    F, q = res(Y, c, w); size = np.abs(d * F).sum()
    for it in range(maxit):
        J = B.DF(rho, w, c, Y, q["Z"], q["Y2"], q["Gw"]); dx = -np.linalg.solve(J, F); lam = 1.0
        while True:
            Y1, c1, w1 = step(Y, c, w, lam * dx); F1, q1 = res(Y1, c1, w1); new = np.abs(d * F1).sum()
            if new < (1 - 0.1 * lam) * size or lam < 1e-3: break
            lam /= 2
        small = np.abs(dx).max() < 1e-9
        if show: print(f"  it {it}: |F| {size:.2e}  step {np.abs(dx).max():.1e}  damping {lam:.2g}  w/w0 {w1 / W_INF:.10f}", flush=True)
        if new < size or small: Y, c, w, F, q, size = Y1, c1, w1, F1, q1, new
        if small or lam < 1e-3: break
    if not small or size > 1e-6: raise SystemExit(f"Newton did not converge: |F| {size:.2e}")
    return Y, c, w


def _flat(a, W):
    J, w1 = a.shape; out = [0] * ((J - 1) * W + w1)
    for j in range(J): out[j * W:j * W + w1] = a[j].tolist()
    return out


def _unflat(coeffs, J, W):
    out = np.empty((J, W), dtype=object); coeffs = list(coeffs) + [0] * (J * W - len(coeffs))
    for j in range(J): out[j] = coeffs[j * W:(j + 1) * W]
    return out


def conv_int(a, b):
    """the 2D product of two complex integer arrays given as (re, im), exactly"""
    from flint import fmpz_poly
    (ar, ai), (br, bi) = a, b; J = ar.shape[0] + br.shape[0] - 1; W = ar.shape[1] + br.shape[1] - 1
    p, q, r, t = (fmpz_poly(_flat(x, W)) for x in (ar, ai, br, bi))
    return _unflat((p * r - q * t).coeffs(), J, W), _unflat((p * t + q * r).coeffs(), J, W)


def conv_acb(a, b):
    from flint import acb_poly
    J = a.shape[0] + b.shape[0] - 1; W = a.shape[1] + b.shape[1] - 1
    return _unflat((acb_poly(_flat(a, W)) * acb_poly(_flat(b, W))).coeffs(), J, W)


def to_acb(ints, sc):
    from flint import acb, arb
    q = arb(2) ** (-sc); re, im = ints; out = np.empty(re.shape, dtype=object)
    for i in np.ndindex(*re.shape): out[i] = acb(arb(int(re[i])) * q, arb(int(im[i])) * q)
    return out


class Centre:
    """integers on the grid 2^-S: Y and c as (re, im) with rows 0..JB, omega; symmetric under mu -> -mu"""

    def __init__(s, M, Y, c, w): s.M, s.Y, s.c, s.wi, s.JB = M, Y, c, w, Y[0].shape[0] - 1

    @staticmethod
    def from_float(M, Y, c, w):
        Y = Y.copy(); c = c.copy(); Y[0, M + 1] = 1j * Y[0, M + 1].imag
        for a in (Y, c): H = hw(a); a[:, :H] = np.conj(a[:, H + 1:][:, ::-1]); a[:, H] = a[:, H].real
        Y[:, M] = 0
        f = np.vectorize(lambda x: int(round(float(x) * 2.0 ** S)), otypes=[object])
        return Centre(M, (f(Y.real), f(Y.imag)), (f(c.real), f(c.imag)), int(round(w * 2.0 ** S)))

    def floats(s):
        f = lambda p: (np.array(p[0], dtype=float) + 1j * np.array(p[1], dtype=float)) * 2.0 ** -S
        return f(s.Y), f(s.c), s.wi * 2.0 ** -S

    def exact(s, mutate=None):
        """F and the products of the center as balls.  Every array is finitely supported, so nothing is truncated."""
        from flint import acb, arb, ctx
        ctx.prec = PREC
        M = s.M; rho = arb(RHO[0]) / RHO[1]; w = arb(s.wi) * arb(2) ** (-S)
        cutc = lambda p, H: (cut(p[0], H), cut(p[1], H))
        P1i = cutc(conv_int(s.c, s.Y), M + 2 if mutate == "late" else M)
        Y2i = cutc(conv_int(s.Y, s.Y), M - 1 if mutate == "early" else M + 1)
        Y2ci = cutc(conv_int(Y2i, s.c), M + 1)
        P1 = to_acb(P1i, 2 * S); Y2 = to_acb(Y2i, 2 * S); Y2c = to_acb(Y2ci, 3 * S)
        Y = to_acb(s.Y, S); c = to_acb(s.c, S)
        J1, W1 = P1.shape; m1 = (W1 - 1) // 2
        Z = np.empty((J1 - 1, W1), dtype=object); Zp = np.empty((J1 - 1, W1), dtype=object)
        for t in range(1, J1):
            for i in range(W1):
                m = i - m1; d = acb(2 * t, arb(m) * w); b = acb(2 * t) / d / rho
                Z[t - 1, i] = b * P1[t, i]; Zp[t - 1, i] = -acb(0, 1) * m * b / d * P1[t, i]
        cZ = c
        if mutate == "drop": cZ = c.copy(); cZ[:, 0] = 0; cZ[:, -1] = 0
        P2 = cut(conv_acb(cZ, Z), M); cZp = cut(conv_acb(c, Zp), M)
        al = np.empty(P2.shape, dtype=object); dal = np.empty(P2.shape, dtype=object)
        for j, i in np.ndindex(*P2.shape):
            m = i - M; al[j, i] = 1 / acb(2 * j + 1, arb(m) * w); dal[j, i] = -acb(0, 1) * m * al[j, i] ** 2
        GY = al * P2; Gw = dal * P2 + al * cZp
        FY = add(Y, -GY)
        Gc = np.empty((Y2c.shape[0] + 1, Y2c.shape[1]), dtype=object); Gc[:] = acb(0)
        for p in range(1, Gc.shape[0]): Gc[p] = Y2c[p - 1] * rho / p / 4
        Gc[0, M + 1] = acb(1)
        Fc = add(c, -Gc)
        Fw = Y[0, M + 1] + Y[0, M - 1]
        return dict(Y=Y, c=c, P=P1, Z=Z, Y2=Y2, Gw=Gw, FY=FY, Fc=Fc, Fw=Fw)


def mids(a):
    from flint import acb
    f = lambda z: complex(float((z := acb(z)).real.mid()), float(z.imag.mid()))
    return np.vectorize(f, otypes=[complex])(a)


def upper(a):
    """float upper bounds of |z|"""
    from flint import acb

    def f(z):
        z = acb(z)
        m = np.hypot(float(z.real.mid()), float(z.imag.mid())) * (1 + 1e-15)
        return m + float(z.real.rad()) + float(z.imag.rad())
    return np.vectorize(f, otypes=[float])(a) * INF


def float_DF(cen, e, B):
    Yf, cf, wf = cen.floats()
    return B.DF(RHO[0] / RHO[1], wf, cf, Yf, mids(e["Z"]), mids(e["Y2"]), mids(e["Gw"]))


def polish(cen, kappa, steps, show=True):
    """Newton steps with the exact residual and a float inverse; the symmetry mu -> -mu is kept exactly"""
    M = cen.M; B = Block(M, cen.JB); d = B.weights(kappa); e = cen.exact()
    Aw = np.linalg.inv(d[:, None] * float_DF(cen, e, B) / d[None, :])
    f = lambda x: int(round(float(x) * 2.0 ** S))
    for it in range(steps):
        r = B.vec(mids(e["FY"]), mids(e["Fc"]), complex(float(e["Fw"].real.mid()), 0))
        if show: print(f"  polish {it}: block |F| {np.abs(d * r).sum():.3e}", flush=True)
        dl = (Aw @ (d * r)) / d
        Y = [a.copy() for a in cen.Y]; c = [a.copy() for a in cen.c]
        for X, idx, H, part in ((Y, B.Y, M, dl[:B.nY]), (c, B.C, M + 1, dl[B.nY:-1])):
            for j, m, v in zip(idx[0], idx[1], part):
                if m > 0:
                    re, im = f(v.real), f(v.imag)
                    X[0][j, H + m] -= re; X[1][j, H + m] -= im; X[0][j, H - m] -= re; X[1][j, H - m] += im
                elif m == 0: X[0][j, H] -= f(v.real)
        cen = Centre(M, tuple(Y), tuple(c), cen.wi - f(dl[-1].real)); e = cen.exact()
    return cen


def make_centre(M, JB, kappa, lower=None, show=True):
    """a center at M from the start values (M = 1, 3) or from a center with two harmonics fewer"""
    rho = RHO[0] / RHO[1]
    if lower is None:
        A, wr, H = START[M]; w = wr * W_INF; Y, c = series_start(M, JB, A, w, H, rho)
    else:
        Y, c, w = lower.floats(); Y = cut(rows(Y, JB + 1), M); c = cut(rows(c, JB + 1), M + 1)
    Y, c, w = newton(M, JB, Y, c, w, rho, kappa, show)
    return polish(Centre.from_float(M, Y, c, w), kappa, 3, show)


def save(cen, path):
    f = lambda a: [[str(int(x)) for x in row] for row in a]
    with open(path, "w") as h:
        json.dump(dict(M=cen.M, S=S, rho=list(RHO), Yre=f(cen.Y[0]), Yim=f(cen.Y[1]), cre=f(cen.c[0]), cim=f(cen.c[1]), w=str(int(cen.wi))), h)


def load(path):
    with open(path) as h: d = json.load(h)
    assert d["S"] == S and tuple(d["rho"]) == RHO
    g = lambda k: np.array([[int(x) for x in row] for row in d[k]], dtype=object)
    return Centre(d["M"], (g("Yre"), g("Yim")), (g("cre"), g("cim")), int(d["w"]))


# ---- bounds ----

class Bounds:
    def __init__(s, cen, kin, kfar, Jw, mutate=None):
        s.cen, s.M, s.JB, s.kin, s.kfar, s.Jw, s.mut = cen, cen.M, cen.JB, float(kin), float(kfar), Jw, mutate
        assert Jw >= s.JB + 2
        M = s.M; s.rho = RHO[0] / RHO[1]; s.e = cen.exact(mutate if mutate in ("drop", "early", "late") else None)
        Yf, cf, s.w = cen.floats(); s.B = Block(M, s.JB); s.d = s.B.weights(s.kin)
        s.DFw = s.d[:, None] * float_DF(cen, s.e, s.B) / s.d[None, :]
        s.Aw = np.linalg.inv(s.DFw)
        if mutate == "ainv": s.Aw = 2.1 * s.Aw
        s.v = np.abs(s.Aw).sum(0) * INF
        s.cA, s.YA = upper(s.e["c"]), upper(s.e["Y"])
        s.ZA, s.Y2A = upper(s.e["Z"]), upper(s.e["Y2"])
        s.nc, s.nY_, s.nZ, s.nY2 = (a.sum() * INF for a in (s.cA, s.YA, s.ZA, s.Y2A))

    def block_part(s):
        """per block column: |I - A_B DF_BB|, and the rounding of that product and of DF"""
        B = s.B; colR = np.abs(np.eye(B.n) - s.Aw @ s.DFw).sum(0) * INF
        e = s.e; Yf, cf, wf = s.cen.floats()
        Gab, m = B.DF(s.rho, wf, cf, Yf, mids(e["Z"]), mids(e["Y2"]), mids(e["Gw"]), ab=True)
        Gabw = s.d[:, None] * Gab / s.d[None, :]
        err = gam(B.n + 4) * (s.v @ np.abs(s.DFw)) + (32 * U + gam(m + 4)) * (s.v @ Gabw)
        return colR, err * INF

    def columns(s):
        """the column sums of |DG| for the columns at powers <= Jw: the tail of the block columns, the window columns"""
        M, B, Jw = s.M, s.B, s.Jw; R = Jw + 2 * s.JB + 1
        rY = grid(0, R, M, 1); rC = grid(0, R, M + 1, 0); cY = grid(0, Jw, M, 1); cC = grid(0, Jw, M + 1, 0)
        o = Operands(M, s.rho, s.w, s.cA, s.YA, s.ZA, s.Y2A, rY, rC, cY, cC, ab=True)
        o.al = o.al * INF; o.be = o.be * INF
        inY, inC = rY[0] <= s.JB, rC[0] <= s.JB
        # outside the block: weight 1 (Y) and kfar (c); block rows: 0 for block columns, v d for the others
        tail_Y, tail_c = o.colsums(np.where(inY, 0.0, 1.0), np.where(inC, 0.0, s.kfar))
        WY = np.ones(len(rY[0])); Wc = np.full(len(rC[0]), s.kfar)
        WY[inY] = s.v[:B.nY]; Wc[inC] = s.kin * s.v[B.nY:-1]
        win_Y, win_c = o.colsums(WY, Wc)
        half = 0.5 if s.mut == "tabs" else 1.0
        dC = np.where(cC[0] <= s.JB, s.kin, s.kfar)
        return dict(tail_Y=half * INF * tail_Y[cY[0] <= s.JB], tail_c=half * INF * tail_c[cC[0] <= s.JB] / s.kin,
                    win_Y=half * INF * np.where(cY[0] > s.JB, win_Y, 0), win_c=half * INF * np.where(cC[0] > s.JB, win_c / dC, 0),
                    cY=cY, cC=cC)

    def bounds_Z(s):
        B, rho, Jw, kf = s.B, s.rho, s.Jw, s.kfar
        colR, err = s.block_part(); col = s.columns()
        Gw = upper(s.e["Gw"]); inB = np.zeros(Gw.shape, bool); inB[:s.JB + 1] = True
        tailw = Gw[~inB].sum() * INF
        tot = colR + err; tot[:B.nY] += col["tail_Y"]; tot[B.nY:-1] += col["tail_c"]; tot[-1] += tailw
        nc, nY, nZ, nY2 = s.nc, s.nY_, s.nZ, s.nY2
        farj_Y = (nc * nc / (rho * (2 * Jw + 1)) + 0.5 * rho * kf * nc * nY / (Jw + 2)) * INF
        farj_c = (nZ / (2 * Jw + 3) + nc * nY / (rho * (2 * Jw + 1)) + 0.25 * rho * kf * nY2 / (Jw + 2)) / kf * INF
        if s.mut == "farj": farj_Y, farj_c = farj_Y / 2, farj_c / 2
        o = dict(block=tot.max(), win_Y=col["win_Y"].max(), win_c=col["win_c"].max(), farj_Y=farj_Y, farj_c=farj_c)
        o["Z"] = max(o.values()); o.update(tot=tot, col=col, tailw=tailw)
        return o

    def y0(s):
        """sum_r w_r |F(x)_r|"""
        B = s.B; FY, Fc = upper(s.e["FY"]), upper(s.e["Fc"])
        inY = cut(FY[:s.JB + 1], s.M)[B.Y[0], s.M + B.Y[1]]; inC = cut(Fc[:s.JB + 1], s.M + 1)[B.C[0], s.M + 1 + B.C[1]]
        tot = (s.v[:B.nY] * inY).sum() + (s.v[B.nY:-1] * s.kin * inC).sum() + FY[s.JB + 1:].sum() + s.kfar * Fc[s.JB + 1:].sum()
        return (tot + s.v[-1] * upper(np.array([s.e["Fw"]], dtype=object))[0]) * INF

    def Aop(s): return max(s.v.max(), 1.0)

    def K(s, r):
        kmin, kmax = min(s.kin, s.kfar), max(s.kin, s.kfar); rho, w = s.rho, s.w; g = 1 / (1 - r / w)
        a, b = g, g / rho; a1, b1 = g * g / w, g * g / (rho * w); a2, b2 = 2 * g ** 3 / w ** 2, 2 * g ** 3 / (rho * w ** 2)
        Ym = s.nY_ + r; cm = s.nc + r / kmin
        pairs = [kmax * rho * cm / 2,                                                        # Y, Y
                 2 * a * b * cm / kmin + kmax * rho * Ym / (2 * kmin),                        # Y, c
                 2 * a * b * Ym / kmin ** 2,                                                  # c, c
                 (a1 * b + a * b1) * cm ** 2,                                                 # Y, w
                 2 * (a1 * b + a * b1) * cm * Ym / kmin,                                      # c, w
                 (a2 * b + 2 * a1 * b1 + a * b2) * cm ** 2 * Ym]                              # w, w
        return max(pairs) * INF

    def radii(s, Z, Y0):
        """the smallest and largest r of the grid with p(r) < 0"""
        if not Z < 1: return None
        good = [r for r in (10.0 ** (-k / 40) for k in range(80, 1600)) if r < s.w / 2 and s.Aop() * s.K(r) * r * r - (1 - Z) * r + Y0 < 0]
        return (min(good), max(good)) if good else None

    def original(s, rmax):
        """the largest x with every solution of |Y - Ybar| + |w - wbar| <= x inside the ball of radius rmax"""
        km = max(s.kin, s.kfar); rho = s.rho; Fc = upper(s.e["Fc"]).sum() * INF
        ok = lambda x: x + km * np.exp(rho * (s.nY_ + x) ** 2 / 4) * (rho / 4 * x * (2 * s.nY_ + x) * s.nc + Fc) * INF <= rmax
        lo, hi = 0.0, rmax
        for _ in range(200):
            mid = (lo + hi) / 2
            if ok(mid): lo = mid
            else: hi = mid
        return lo


# ---- the probe: the derivative at unit columns with its own operators ----

class Probe:
    def __init__(s, b):
        s.b = b; s.M = b.M; s.Y, s.c, s.w = b.cen.floats(); s.rho = b.rho
        s.q = products(s.Y, s.c, s.w, s.rho, s.M, conv=convolve2d)

    def dG(s, kind, j0, m0):
        M, w, rho = s.M, s.w, s.rho; mul = lambda a, b, H: cut(convolve2d(a, b), H)
        e = np.zeros((j0 + 1, 2 * abs(m0) + 1), complex); e[j0, abs(m0) + m0] = 1
        if kind == "Y":
            dY = opA(mul(s.c, opB(mul(s.c, e, M), w, rho), M), w)
            dc = opC(0.5 * mul(s.c, mul(s.Y, e, M + 1), M + 1), rho)
        else:
            dY = opA(add(mul(e, s.q["Z"], M), mul(s.c, opB(mul(e, s.Y, M), w, rho), M)), w)
            dc = opC(0.25 * mul(e, s.q["Y2"], M + 1), rho)
        return dY, dc

    def measure(s, kind, j0, m0):
        """the weighted norm of (I - A DF) of the unit column, over the column's weight"""
        b, B = s.b, s.b.B; dY, dc = s.dG(kind, j0, m0); inblk = j0 <= B.JB
        dk = 1.0 if kind == "Y" else (b.kin if inblk else b.kfar)
        u = -B.vec(dY, dc, 0).astype(complex); ek = np.zeros(B.n, complex)
        if inblk:
            i = B.yi(j0, m0) if kind == "Y" else B.ci(j0, m0); ek[i] = 1; u = ek + u
            if kind == "Y" and j0 == 0 and abs(m0) == 1: u[-1] = 1
        tot = np.abs(b.d * ek / dk - b.Aw @ (b.d * u / dk)).sum()
        return tot + (np.abs(dY[B.JB + 1:]).sum() + b.kfar * np.abs(dc[B.JB + 1:]).sum()) / dk

    def bound(s, o, kind, j0, m0):
        b, B = s.b, s.b.B
        if j0 <= B.JB: return o["tot"][B.yi(j0, m0) if kind == "Y" else B.ci(j0, m0)], "block"
        if j0 > b.Jw: return (o["farj_Y"] if kind == "Y" else o["farj_c"]), "far power"
        col = o["col"]; j, m = col["cY" if kind == "Y" else "cC"]
        return col["win_Y" if kind == "Y" else "win_c"][np.where((j == j0) & (m == m0))[0][0]], "window"

    def omega_column(s, k=40):
        """the omega column by a central difference of the exact residual: its tail rows and its block rows"""
        b, B, cen = s.b, s.b.B, s.b.cen; hi = 1 << (S - k)
        Fp, Fm = (Centre(cen.M, cen.Y, cen.c, cen.wi + sg * hi).exact()["FY"] for sg in (1, -1))
        col = mids(Fm - Fp) * 2.0 ** (k - 1)
        tail = np.abs(col[B.JB + 1:]).sum(); blk = col[B.Y[0], s.M + B.Y[1]]
        dev = np.abs(blk + b.DFw[:B.nY, -1]).max() / max(np.abs(blk).max(), 1e-300)
        return tail, dev

    def run(s, o, count, seed=1):
        b, B, M, Jw = s.b, s.b.B, s.M, s.b.Jw; rng = np.random.default_rng(seed); cases = []
        for kind, H, par in (("Y", M, 1), ("c", M + 1, 0)):
            hs = [m for m in range(-H, H + 1) if m % 2 == par]
            for lo, hi in ((0, 2), (0, B.JB), (B.JB - 2, B.JB), (B.JB + 1, B.JB + 6), (B.JB + 1, Jw), (Jw + 1, Jw + 40)):
                cases += [(kind, int(rng.integers(lo, hi + 1)), int(rng.choice(hs))) for _ in range(count)]
            cases += [(kind, j, m) for j in (B.JB + 1, Jw, Jw + 1) for m in (hs[0], hs[-1])]
        i = int(np.argmax(o["tot"]))
        if i < B.nY: cases.append(("Y", int(B.Y[0][i]), int(B.Y[1][i])))
        elif i < B.n - 1: cases.append(("c", int(B.C[0][i - B.nY]), int(B.C[1][i - B.nY])))
        for kind, key, win in (("Y", "cY", "win_Y"), ("c", "cC", "win_c")):
            k = int(np.argmax(o["col"][win])); cases.append((kind, int(o["col"][key][0][k]), int(o["col"][key][1][k])))
        kinds = {}; bad = 0
        for kind, j0, m0 in cases:
            got = s.measure(kind, j0, m0); bd, where = s.bound(o, kind, j0, m0); kinds.setdefault(where, []).append(got / bd)
            if not got <= bd * (1 + 1e-6) + 1e-12:
                bad += 1
                if bad <= 5: print(f"  PROBE FAIL {kind} power {j0} harmonic {m0} ({where}): measured {got:.6g} > bound {bd:.6g}")
        tail, dev = s.omega_column()
        if not (tail <= o["tailw"] * (1 + 1e-6) and dev <= 1e-9):
            bad += 1; print(f"  PROBE FAIL omega column: tail {tail:.6g} against {o['tailw']:.6g}, block rows differ by {dev:.1e}")
        kinds["omega column"] = [tail / o["tailw"]]
        for k, v in kinds.items(): print(f"  probe {k}: {len(v)} columns, measured/bound in [{min(v):.3f}, {max(v):.3f}]")
        if bad: print(f"  probe: {bad} failures")
        return bad == 0, {k: (len(v), float(min(v)), float(max(v))) for k, v in kinds.items()}


# ---- driver ----

def sig(x, rounding):
    """x to 4 significant digits, rounded the stated way."""
    return f"{Context(prec=4, rounding=rounding).create_decimal_from_float(x):.3e}"


def printed(b, digits):
    """A decimal midpoint and a radius whose ball contains the arb ball b."""
    from flint import arb
    mid = b.str(digits, radius=True).split(" +/-")[0].lstrip("[").rstrip("]")
    return mid, sig(float((b - arb(mid)).abs_upper()) * (1 + 1e-12), ROUND_CEILING)


def verify(cen, kin=4.0, kfar=16.0, Jw=110, mutate=None, probe=0, out=None):
    import flint
    from flint import arb, ctx
    t0 = time.time(); Jw = max(Jw, cen.JB + 2)
    if mutate == "wshift": cen = Centre(cen.M, cen.Y, cen.c, cen.wi + int(round(1e-6 * 2.0 ** S)))
    b = Bounds(cen, kin, kfar, Jw, mutate)
    o = b.bounds_Z(); Y0 = b.y0(); rr = b.radii(o["Z"], Y0)
    print(f"M {cen.M}: python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}, block powers <= {cen.JB} (n = {b.B.n}), Jw {Jw}, "
          f"rho {RHO[0]}/{RHO[1]}, kappa {kin:g} {kfar:g}, mutate {mutate}")
    for k in ("block", "win_Y", "win_c", "farj_Y", "farj_c", "Z"): print(f"  {k:7s} {o[k]:.6f}")
    print(f"  Y0 {Y0:.4e}  |A| {b.Aop():.4e}")
    res = dict(M=cen.M, ok=rr is not None, mutate=mutate, JB=cen.JB, Jw=Jw, n=b.B.n, kappa=[kin, kfar],
               Z={k: float(o[k]) for k in ("block", "win_Y", "win_c", "farj_Y", "farj_c", "Z")}, Y0=float(Y0), Aop=float(b.Aop()),
               python_flint=flint.__version__, FLINT=flint.__FLINT_VERSION__)
    if rr:
        rmin, rmax = rr; ctx.prec = 200
        wl = arb(cen.wi) * arb(2) ** (-S); wb = wl + arb(0, rmin); D = 2 * arb.pi() / wb; ratio = wb / (2 * arb.pi() / arb("1.64389375"))
        Yf = cen.floats()[0]
        res.update(rmin=rmin, rmax=rmax, r_original=b.original(rmax), omega=wb.str(40, radius=True), ratio=ratio.str(30, radius=True),
                   Delta=D.str(30, radius=True), Delta_csv=printed(D, 25), ratio_csv=printed(ratio, 25), A=float(-Yf[0, cen.M + 1].imag))
        print(f"  CLOSES: one zero within {rmin:.3e} of the center, and no other within {rmax:.3e}")
        print(f"  without c: unique within |Y - Ybar|_1 + |omega - wbar| <= {res['r_original']:.3e}")
        print(f"  Delta = 2 pi / omega in {D.str(25, radius=True)}")
        print(f"  omega / omega_inf in {ratio.str(20, radius=True)},  A = {res['A']:.12f}")
    else: print(f"  does NOT close: {'Z >= 1' if not o['Z'] < 1 else 'Z < 1, but p(r) >= 0 for every r: Y0 is too large'}")
    good = True
    if probe:
        good, res["probe"] = Probe(b).run(o, probe); print(f"  probe {'passes' if good else 'FAILS'}")
    res["probe_ok"] = good; res["seconds"] = time.time() - t0
    print(f"  {res['seconds']:.1f} s")
    if out:
        with open(out, "w") as h: json.dump(res, h, indent=1)
    res["ok_all"] = bool(rr) and good
    return res


def sha256():
    with open(__file__, "rb") as h: return hashlib.sha256(h.read()).hexdigest()


def centre_for(M, dirname, JB, kappa):
    """the stored center at M, made from the one at M - 2 if it is not there"""
    path = os.path.join(dirname, f"centre_M{M}.json")
    if os.path.exists(path): return load(path)
    lower = None if M in START else centre_for(M - 2, dirname, JB, kappa)
    t0 = time.time(); cen = make_centre(M, JB, kappa, lower, show=True); save(cen, path)
    print(f"  center M {M} written to {path} in {time.time() - t0:.1f} s", flush=True)
    return cen


def table(Ms, dirname, JB, csv, kin, kfar, Jw, probe):
    os.makedirs(dirname, exist_ok=True); lines = []; bad = 0
    for M in Ms:
        cen = centre_for(M, dirname, JB, kin)
        r = verify(cen, kin, kfar, Jw, probe=probe, out=os.path.join(dirname, f"verify_M{M}.json"))
        if not r["ok_all"]: bad += 1; continue
        up, down = ROUND_CEILING, ROUND_FLOOR
        lines.append(",".join(map(str, [M, *r["Delta_csv"], *r["ratio_csv"], f"{r['A']:.15f}", sig(r["rmin"], up), sig(r["rmax"], down),
                                        sig(r["r_original"], down), sig(r["Z"]["Z"], up), sig(r["Y0"], up), r["n"], r["JB"], r["Jw"], sha256()])))
        with open(csv, "w") as h:
            h.write("M,Delta,Delta_radius,omega_over_omega_inf,omega_radius,A_center,radius_zero,radius_unique,radius_unique_without_c,Z,Y0,"
                    "block_size,block_powers,window_powers,program_sha256\n" + "\n".join(lines) + "\n")
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("table"); t.add_argument("--Ms", required=True); t.add_argument("--dir", required=True); t.add_argument("--csv", required=True)
    v = sub.add_parser("verify"); v.add_argument("--centre", required=True); v.add_argument("--out", default=None)
    v.add_argument("--mutate", default=None, choices=["wshift", "ainv", "drop", "early", "late", "tabs", "farj"])
    for p in (t, v):
        p.add_argument("--kin", type=float, default=4.0); p.add_argument("--kfar", type=float, default=16.0)
        p.add_argument("--Jw", type=int, default=110); p.add_argument("--probe", type=int, default=0)
    t.add_argument("--JB", type=int, default=60)
    a = ap.parse_args()
    if a.cmd == "table": return 1 if table([int(x) for x in a.Ms.split(",")], a.dir, a.JB, a.csv, a.kin, a.kfar, a.Jw, a.probe) else 0
    return 0 if verify(load(a.centre), a.kin, a.kfar, a.Jw, a.mutate, a.probe, a.out)["ok_all"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
