#!/usr/bin/env python3
"""mode_dd.py: the eigenvalues of mode_second.py's block in double-double (#361, #1326, proof/A_all_modes_second.md). Run through

    mode_second.py CENTER.json spectrum --prec=dd --J=60 --M=31 --tj=0.7 --claim=7 --out=DIR [--from=FLOAT64.json] [--seeds=SMALLER_dd.json] [--plant=Z] [--full=Z] [--tj_count=T] [--compare] [--mutate=...]

The entries: the center's Y (each coefficient the sum of the two floats stored for its real and imaginary part), omega (its decimal string) and rho (the fraction) are
taken as exact numbers, and the fields c, W, Z, G and the block's entries are formed from them in 192-bit fixed point (FLINT integer polynomials, one power
at a time, cut at the powers 130 and harmonics 215 of mode_second.py's fields). Each entry of the scaled block is then rounded once to double-double.

--entries=f64 rounds them to float64 and leaves the rest as it is, to measure what the rounding of the entries alone costs.

The solves: k = Q h/(D2 + z) eliminates the diagonal k-block, and a float64 LU of the remaining system of order N + 1 preconditions a chord Newton iteration
on the eigenpair (h, k, z) whose residual is formed in double-double from the whole block. The limit is the eigenpair of the double-double block; the float64
LU only sets the rate. --full=Z checks this once against multidouble's dd_solve of the unreduced real system of order 4N (about 2 GB at J 60, M 31).

Each float64 eigenvalue with Re >= -1.5 (from --from, or from np.linalg.eigvals here) is refined. A count of the block's eigenvalues with Re >= line and
|Im| <= omega that uses neither list is made by the winding of det(z - L)/det(z + D) along a rectangle that holds every eigenvalue of the block on its right
(float64 LU at each point, at the radial scaling --tj_count, default --tj; the determinant does not depend on it, the rounding does, and it is compared at
--tj_count - 0.05 where the matrix is worst). The command exits 1 unless the refinements from float64 values right of the line converge, the winding count,
the number of distinct refined eigenvalues there, the float64 count and --claim agree, and 0, 1, 2 are within --tol (1e-6) of an eigenvalue.
--lu=block takes the float64 LU by the block's structure in the power (mode_hlu.py): the pivots of a dense LU of L - z at a fraction of its cost, for large J. It
changes the preconditioner and the winding's arithmetic, not the double-double residual. --starts=DD.json refines from the eigenvalues of another block of
the same center instead of a float64 list: the winding comes first, then 0, 1, 2 and that block's values right of the line are refined, and if the refined list is
still short of the winding's count, Arnoldi values at ten shifts, until it is not.  The exponents repeat with period 2 i omega, so the rectangle's half
height is the lowest of omega times 1, 1.02, ... 1.08 that no Arnoldi value is near (or --top=F), and two eigenvalues 2 i omega apart are counted once.
From about J = 76 the float64 determinant is rounding left of Re 1 (the same determinant at two radial scalings differs by more than 1 in its logarithm), and
no count comes from the walk there.  --no_walk then refines 0, 1, 2, the starting values right of the line, --also=a+bj,... and with --arnoldi=x the
Arnoldi values with Re >= x, and states no count; --step_tol sets where a refinement stops (1e-24), --max_lu the factorizations it may take (30).  --shifts=a+bj,...
then runs inverse iteration at each shift (--inner residual corrections a solve, 4) and refines: the eigenvalue reached is the nearest one, so that none lies
closer to the shift.  This is how the region that no walk covers is searched; it is not a count.
--factor=dd (with --lu=block --no_walk) takes that LU in complex double-double (multidouble's HessenbergCLu), for blocks whose condition float64 cannot precondition.
--walk_only --line=x (with --lu=block) walks alone, along Re = x, where the two scalings still agree.  A conjugate is taken from its partner (the fields are real).  --left also
refines that block's values left of the line.

--mutate=coarse (the sides of the contour start in 4 pieces), f64 (entries rounded to float64 and the residual formed in float64), lost (one refined eigenvalue above the line is left out before the counts are compared), plant (with
--plant: the rank-one change left out), omega, scale, drop, line (as in mode_second.py). Numerical evidence, not a certificate.

    mode_dd.py walk [--lu=block] [--mutate=coarse]

is the walk's planted check: a matrix with 16 known eigenvalues right of the line, which the count must give. --mutate=coarse, 4 pieces a side, must exit 1."""
import os
import hashlib
import json
import sys
import time
from fractions import Fraction

import numpy as np
import scipy.linalg as sl
from flint import fmpz, fmpz_poly
from scipy.linalg.blas import ztrmm

import multidouble as md

import mode_hlu as hlu

P = 192
ONE = fmpz(1) << P
JN, MF = 130, 215          # the powers and harmonics of mode_second.py's fields


def say(*a):
    print(*a, flush=True)


def fx(x):
    """the float x as an integer times 2^-P, exactly"""
    f = Fraction(x); return fmpz((f.numerator << P) // f.denominator)


class Row:
    """one power's harmonics mu = -MF..MF as a pair of integer polynomials (re, im) times 2^-P"""
    __slots__ = ("re", "im")

    def __init__(s, re, im): s.re, s.im = re, im

    @staticmethod
    def zero(): return Row(fmpz_poly([]), fmpz_poly([]))
    def __add__(s, t): return Row(s.re + t.re, s.im + t.im)

    def __mul__(s, t):
        """the product, harmonics |mu| <= MF kept, each coefficient floored to 2^-P"""
        x, y = s.re * t.re, s.im * t.im; z = (s.re + s.im) * (t.re + t.im) - x - y
        return Row(cut(x - y), cut(z))

    def times(s, num, den=1):
        """the exact rational num/den times the row, floored"""
        num, den = fmpz(num), fmpz(den); return Row(fmpz_poly([(a * num) // den for a in s.re.coeffs()]), fmpz_poly([(a * num) // den for a in s.im.coeffs()]))

    def coeffs(s):
        n = 2 * MF + 1; a, b = s.re.coeffs(), s.im.coeffs(); return a + [fmpz(0)] * (n - len(a)), b + [fmpz(0)] * (n - len(b))


def cut(p):
    """harmonics [-MF, MF] of a product of two rows (indices MF..3MF), times 2^-P"""
    c = p.coeffs()[MF:3 * MF + 1]; return fmpz_poly([a >> P for a in c])


def conv(f, g, j):
    """sum_a f[a] g[j-a]"""
    out = Row.zero()
    for a in range(j + 1):
        if f[a] is not None and g[j - a] is not None:
            out = out + f[a] * g[j - a]
    return out


class Center:
    def __init__(s, path, mutate):
        d = json.load(open(path)); s.rho = Fraction(d["rho"]); om = Fraction(d["omega"])
        if mutate == "omega": om += Fraction(1, 1000)
        s.om = om; s.Om = fmpz((om.numerator << P) // om.denominator)
        re = [[fmpz(0)] * (2 * MF + 1) for _ in range(JN + 1)]; im = [[fmpz(0)] * (2 * MF + 1) for _ in range(JN + 1)]
        for r in d["Y"]:
            if r[0] <= JN and abs(r[1]) <= MF:
                re[r[0]][r[1] + MF] += fx(r[2]) + fx(r[4]); im[r[0]][r[1] + MF] += fx(r[3]) + fx(r[5])
        s.Y = [Row(fmpz_poly(a), fmpz_poly(b)) for a, b in zip(re, im)]
        s.sha = hashlib.sha256(open(path, "rb").read()).hexdigest()


def fields(C, top, mutate):
    """c = exp(1/4 int Y^2) from 2 j c_j = rho sum_m E_(m-1) c_(j-m), E = Y^2/2; W = cY; Z = B W; G = cZ, for powers <= top (Z and G: < top)"""
    p, q = C.rho.numerator, C.rho.denominator; Y = C.Y
    E = [conv(Y, Y, m).times(1, 2) for m in range(top)]
    c = [Row(fmpz_poly([fmpz(0)] * MF + [ONE]), fmpz_poly([]))]
    for j in range(1, top + 1):
        acc = Row.zero()
        for m in range(1, j + 1): acc = acc + E[m - 1] * c[j - m]
        c.append(acc.times(p, 2 * j * q))
    W = [conv(c, Y, j) for j in range(top + 1)]
    Z = []
    for j in range(top):
        re, im = W[j + 1].coeffs(); A = fmpz(2 * j + 2) << P; zr, zi = [], []
        for i, (a, b) in enumerate(zip(re, im)):
            w = fmpz(i - MF) * C.Om; den = A * A + w * w
            zr.append((((a * A + b * w) << P) // den) * (2 * (j + 1) * q) // p)
            zi.append((((b * A - a * w) << P) // den) * (2 * (j + 1) * q) // p)
        Z.append(Row(fmpz_poly(zr), fmpz_poly(zi)))
    G = [conv(c, Z, j) for j in range(top)]
    if mutate == "scale": G = [g.times(1001, 1000) for g in G]
    return c, W, G


def to_dd(v):
    """a list of integers times 2^-P as (hi, lo) float64 arrays, the pair rounded from the integer"""
    hi = np.empty(len(v)); lo = np.empty(len(v)); scale = 2.0 ** -P
    for i, a in enumerate(v):
        h = float(int(a)); hi[i] = h * scale; lo[i] = float(int(a) - int(h)) * scale
    return hi, lo


class Block:
    """the scaled block of mode_second.py with the k-block kept diagonal: L = [[A, C], [Q, -diag(d2)]], A, C, Q as (re_hi, re_lo, im_hi, im_lo), and d1, d2 = d1 + 1 as
    (re_hi, re_lo, im_hi, im_lo)"""

    def __init__(s, C, J, M, tj, mutate, say_=say, entries=""):
        t0 = time.time(); c, W, G = fields(C, J + 2, mutate)
        say_(f"fields in {P}-bit fixed point to power {J + 2} in {time.time() - t0:.0f} s"); t0 = time.time()
        Y = C.Y; rho = C.rho; s.J, s.M, s.om = J, M, C.om; n = s.n = M + 1; N = s.N = (J + 1) * n
        t = [Fraction(float(tj) ** j) for j in range(J + 1)]                             # the radial scaling h_j -> t_j h_j, and s_j t_j for k_j, with exact floats
        sj = [Fraction(float(np.sqrt(2 * (j + 1) / float(rho)))) for j in range(J + 1)]
        GY = [[G[a] * Y[b] if a + b <= J - 1 else None for b in range(J + 1)] for a in range(J + 1)]
        WY = [[W[a] * Y[b] if a + b <= J else None for b in range(J + 1)] for a in range(J + 1)]
        A_, C_, Q_ = [[None] * (J + 1) for _ in range(J + 1)], [[None] * (J + 1) for _ in range(J + 1)], [[None] * (J + 1) for _ in range(J + 1)]
        p, q = rho.numerator, rho.denominator
        for j in range(J + 1):
            for jp in range(J + 1):
                if jp < j:
                    d = j - 1 - jp; acc = Row.zero()
                    for a in range(d + 1): acc = acc + GY[a][d - a].times(p, 2 * (j - a) * q)
                    A_[j][jp] = acc.times((t[jp] / t[j]).numerator, (t[jp] / t[j]).denominator)
                if jp <= j:
                    f = sj[jp] * t[jp] / t[j]; C_[j][jp] = c[j - jp].times(f.numerator, f.denominator)
                if jp <= j + 1:
                    acc = Row.zero()
                    if mutate != "drop": acc = c[j + 1 - jp].times(2 * (j + 1) * q, p)
                    for a in range(j - jp + 1): acc = acc + WY[a][j - jp - a].times(j + 1, j + 1 - a)
                    f = t[jp] / (sj[j] * t[j]); Q_[j][jp] = acc.times(f.numerator, f.denominator)
        say_(f"block entries in {time.time() - t0:.0f} s"); t0 = time.time()
        nu = np.arange(-2 * M, 2 * M + 1, 2); index = (np.arange(n)[:, None] - np.arange(n)[None, :]) + M
        offsets = [int(v) + MF for v in nu]

        def assemble(blocks):
            out = [np.zeros((N, N)) for _ in range(4)]
            for j in range(J + 1):
                for jp in range(J + 1):
                    r = blocks[j][jp]
                    if r is None: continue
                    re, im = r.coeffs()
                    rh, rl = to_dd([re[o] for o in offsets]); ih, il = to_dd([im[o] for o in offsets])
                    for a, v in zip(out, (rh, rl, ih, il)): a[j * n:(j + 1) * n, jp * n:(jp + 1) * n] = v[index]
            return out

        s.A = assemble(A_); s.C = assemble(C_); s.Q = assemble(Q_)
        mu = list(range(-M, M + 1, 2)); re1, im1 = [], []
        for j in range(J + 1):
            for m in mu: re1.append(fmpz(2 * j + 1) << P); im1.append(fmpz(m) * C.Om)
        r1 = to_dd(re1); r2 = to_dd([v + ONE for v in re1]); i1 = to_dd(im1)
        s.d1 = [r1[0], r1[1], i1[0], i1[1]]; s.d2 = [r2[0], r2[1], i1[0], i1[1]]
        d = np.arange(N)
        for k in range(4):                                                             # A = G I(Y .) - diag(d1)
            s.A[k][d, d] = -s.d1[k]
        s.float64 = None
        if mutate == "f64" or entries == "f64":
            for blk in (s.A, s.C, s.Q, s.d1, s.d2):
                blk[1][:] = 0; blk[3][:] = 0
        if mutate == "f64": s.float64 = s.floats()                                     # the residual is formed from these too
        say_(f"block assembled in {time.time() - t0:.0f} s: N = {N}, complex order {2 * N}")

    def floats(s):
        f = lambda B: B[0] + 1j * B[2]
        return f(s.A), f(s.C), f(s.Q), s.d1[0] + 1j * s.d1[2], s.d2[0] + 1j * s.d2[2]

    def full_float(s):
        A, C, Q, _, d2 = s.floats(); N = s.N; L = np.zeros((2 * N, 2 * N), complex)
        L[:N, :N] = A; L[:N, N:] = C; L[N:, :N] = Q; L[N:, N:] = -np.diag(d2); return L

    def norm_inf(s):
        """the largest row sum of moduli: every eigenvalue lies within it"""
        A, C, Q, _, d2 = s.floats()
        return float(max((np.abs(A).sum(1) + np.abs(C).sum(1)).max(), (np.abs(Q).sum(1) + np.abs(d2)).max()))


# ---- double-double complex vectors as [re_hi, re_lo, im_hi, im_lo] ------------------------------------------------------------------------

def mv_hessenberg(B, x, n, chunk=8, extra=1):
    """mv() for a matrix that is zero right of the first block (of n) above the diagonal: each chunk of rows takes the columns up to there, about half the work"""
    rows = len(B[0]); parts = []
    for r0 in range(0, rows, chunk * n):
        r1 = min(r0 + chunk * n, rows); c = min(r1 + extra * n, rows)
        parts.append(mv([np.ascontiguousarray(m[r0:r1, :c]) for m in B], [v[:c] for v in x]))
    return [np.concatenate([q[i] for q in parts]) for i in range(4)]


def hessenberg(M, n):
    """whether every entry right of the first block above the diagonal is zero"""
    return all(not m[r:r + n, r + 2 * n:].any() for m in M for r in range(0, len(m), n))


def mv(B, x):
    """B x for a complex double-double matrix and vector"""
    a1 = md.dd_matvec(B[0], B[1], x[0], x[1]); a2 = md.dd_matvec(B[2], B[3], x[2], x[3])
    b1 = md.dd_matvec(B[0], B[1], x[2], x[3]); b2 = md.dd_matvec(B[2], B[3], x[0], x[1])
    re = md.sub(a1[0], a1[1], a2[0], a2[1]); im = md.add(b1[0], b1[1], b2[0], b2[1])
    return [re[0], re[1], im[0], im[1]]


def cadd(a, b, sign=1):
    f = md.add if sign > 0 else md.sub
    re = f(a[0], a[1], b[0], b[1]); im = f(a[2], a[3], b[2], b[3]); return [re[0], re[1], im[0], im[1]]


def cmul(a, b):
    """elementwise complex product"""
    p1 = md.mul(a[0], a[1], b[0], b[1]); p2 = md.mul(a[2], a[3], b[2], b[3]); p3 = md.mul(a[0], a[1], b[2], b[3]); p4 = md.mul(a[2], a[3], b[0], b[1])
    re = md.sub(p1[0], p1[1], p2[0], p2[1]); im = md.add(p3[0], p3[1], p4[0], p4[1]); return [re[0], re[1], im[0], im[1]]


def cfrom(v):
    """a complex128 vector as a double-double one"""
    return [v.real.copy(), np.zeros(len(v)), v.imag.copy(), np.zeros(len(v))]


def ctop(a):
    return a[0] + 1j * a[2]


def full_z(z, n):
    return [np.full(n, z[0]), np.full(n, z[1]), np.full(n, z[2]), np.full(n, z[3])]


def residual(B, h, k, z):
    """(L - z)(h, k) in double-double"""
    if B.float64 is not None:
        A, C, Q, _, d2 = B.float64; x, y, w = ctop(h), ctop(k), z[0] + 1j * z[2]
        return cfrom(A @ x + C @ y - w * x), cfrom(Q @ x - (d2 + w) * y)
    Z = full_z(z, B.N)
    times = (lambda M, x: mv_hessenberg(M, x, B.n)) if getattr(B, "banded", False) else mv
    rh = cadd(cadd(times(B.A, h), times(B.C, k)), cmul(Z, h), -1)
    rk = cadd(cadd(times(B.Q, h), cmul(B.d2, k), -1), cmul(Z, k), -1)
    return rh, rk


def product(C, d, Q):
    """C diag(d) Q for the lower triangular C (its diagonal blocks are multiples of the identity), at half the cost of a full product"""
    return ztrmm(1.0, np.asfortranarray(C * d[None, :]), Q, side=0, lower=1)


def schur(B64, z):
    """S = A - z - C (-d2 - z)^-1 Q, and p = -d2 - z"""
    A, C, Q, _, d2 = B64; p = -d2 - z
    S = A - product(C, 1 / p, Q); S[np.diag_indices_from(S)] -= z
    return S, p


class Blocks(tuple):
    """the float64 blocks (A, C, Q, d1, d2), with --lu=block also their structured form"""
    s = None


def blocks(b64, n):
    """b64 with the structured LU of mode_hlu.py"""
    out = Blocks(b64)
    out.s = hlu.Structured(b64, n)
    return out


def blocks_dd(B):
    """the blocks for --factor=dd: the two diagonals, and the block's double-double entries as mode_hlu.py's StructuredDD; no float64 A, C, Q"""
    out = Blocks((None, None, None, B.d1[0] + 1j * B.d1[2], B.d2[0] + 1j * B.d2[2]))
    out.s = hlu.StructuredDD([a.T for a in B.A], [a.T for a in B.C], [a.T for a in B.Q], B.d2, B.n)
    return out


def slim(B64):
    """B64 with its structured LU and the two diagonals alone: what the block LU's refinements and walk read"""
    out = Blocks((None, None, None, B64[3], B64[4])); out.s = B64.s
    return out


def start(B, B64, z0):
    """an eigenvector (h, k) of the block near z0 by inverse iteration on the eliminated system, and the left one, with the condition number |l||x|/|l.x|"""
    A, C, Q, _, d2 = B64
    rng = np.random.default_rng(1); h = rng.normal(size=B.N) + 1j * rng.normal(size=B.N); l = rng.normal(size=B.N) + 1j * rng.normal(size=B.N)
    if getattr(B64, "s", None) is not None:
        f = B64.s.lu(z0); x, y = (h, l[::-1].copy()), (l, h[::-1].copy())
        for _ in range(3):
            x = f.solve(*x); size = np.sqrt(np.linalg.norm(x[0]) ** 2 + np.linalg.norm(x[1]) ** 2); x = (x[0] / size, x[1] / size)
            y = f.solve_h(*y); size = np.sqrt(np.linalg.norm(y[0]) ** 2 + np.linalg.norm(y[1]) ** 2); y = (y[0] / size, y[1] / size)
        return x[0], x[1], float(1 / abs(np.vdot(y[0], x[0]) + np.vdot(y[1], x[1])))
    S, p = schur(B64, z0); lu = sl.lu_factor(S, check_finite=False); del S
    for _ in range(3):
        h = sl.lu_solve(lu, h, check_finite=False); h /= np.linalg.norm(h)
        l = sl.lu_solve(lu, l, trans=2, check_finite=False); l /= np.linalg.norm(l)
    k = -(Q @ h) / p; lk = -(C.conj().T @ l) / np.conj(p)
    cond = float(np.sqrt(np.vdot(l, l).real + np.vdot(lk, lk).real) * np.sqrt(np.vdot(h, h).real + np.vdot(k, k).real) / abs(np.vdot(l, h) + np.vdot(lk, k)))
    return h, k, cond


def factor(B64, z, h, k):
    """the LU of the bordered matrix [[S, -x_h + C p^-1 x_k], [w^H, 0]] with w = h/|h|^2; with --lu=block, of [[L - z, -x], [w^H, 0]] itself"""
    w = h / np.vdot(h, h).real
    if getattr(B64, "s", None) is not None:
        return B64.s.lu(z, column=(h, k), row=w.conj()), None, w
    A, C, Q, _, d2 = B64; S, p = schur(B64, z)
    M = np.zeros((len(h) + 1, len(h) + 1), complex); M[:-1, :-1] = S; del S
    M[:-1, -1] = -h + C @ (k / p); M[-1, :-1] = w.conj()
    return sl.lu_factor(M, overwrite_a=True, check_finite=False), p, w


def inverse_iteration(B, B64, z0, max_it=30, inner=4):
    """inverse iteration at the fixed shift z0, each solve of (L - z0) y = x refined with the residual in double-double: the float64 block has eigenvalues of its
    own near z0 where the double-double one has none, so plain float64 solves would not leave them. It only has to reach refine's region of convergence, so it stops
    at three digits. Returns the eigenvector (h, k), its eigenvalue's estimate and the steps"""
    A, C, Q, _, d2 = B64; N = B.N; z = [z0.real, 0.0, z0.imag, 0.0]
    if getattr(B64, "s", None) is not None:
        solve = B64.s.lu(z0).solve
    else:
        S, p = schur(B64, z0); lu = sl.lu_factor(S, check_finite=False); del S

        def solve(a, b):
            h = sl.lu_solve(lu, a - C @ (b / p), check_finite=False); return h, (b - Q @ h) / p
    rng = np.random.default_rng(5); x = rng.normal(size=2 * N) + 1j * rng.normal(size=2 * N); x /= np.linalg.norm(x); est = None
    for it in range(max_it):
        h, k = solve(x[:N], x[N:]); h, k = cfrom(h), cfrom(k)
        for _ in range(inner):
            rh, rk = residual(B, h, k, z); dh, dk = solve(x[:N] - ctop(rh), x[N:] - ctop(rk)); h = cadd(h, cfrom(dh)); k = cadd(k, cfrom(dk))
            if np.linalg.norm(dh) < 1e-4 * np.linalg.norm(ctop(h)): break
        y = np.concatenate([ctop(h), ctop(k)]); old, est = est, z0 + 1 / complex(np.vdot(x, y)); x = y / np.linalg.norm(y)
        if old is not None and abs(est - old) < 1e-3: break
    return x[:N], x[N:], est, it + 1


def refine(B, B64, z0, max_factor=30, max_it=120, shift=False, step_tol=1e-24, inner=4):
    """chord Newton on (L - z) x = 0, w^H h = 1: the residual in double-double, the correction from a float64 LU that is formed again when the steps stop falling.
    Returns z (four floats), h, k (double-double), and what it saw"""
    A, C, Q, _, d2 = B64; z0 = complex(z0); h0, k0, cond = start(B, B64, z0); zs, its_shift = z0, 0
    if shift:
        h0, k0, zs, its_shift = inverse_iteration(B, B64, z0, inner=inner)
    m = np.argmax(np.abs(h0)); scale = np.abs(h0[m]) / h0[m] / np.linalg.norm(h0); h0 = h0 * scale; k0 = k0 * scale
    h, k = cfrom(h0), cfrom(k0); z = [zs.real, 0.0, zs.imag, 0.0]
    lu = None; nf = 0; steps = []; w = None; its = 0
    for its in range(max_it):
        if lu is None:
            hf, kf, zf = ctop(h), ctop(k), z[0] + 1j * z[2]
            lu, p, w0 = factor(B64, zf, hf, kf); nf += 1
            if w is None: w = w0                                                                    # the normalization stays that of the first factorization
            fresh = True
        rh, rk = residual(B, h, k, z)
        g = complex(np.vdot(w, ctop(h)) - 1)
        rhf, rkf = ctop(rh), ctop(rk)
        if p is None:                                                                               # --lu=block: the whole bordered system
            dh, dk, dz = lu.solve(-rhf, -rkf, -g); dz = complex(dz)
            if abs(dz) > 0.1: t = 0.1 / abs(dz); dh, dk, dz = dh * t, dk * t, dz * t
        else:
            rhs = np.concatenate([-rhf + C @ (rkf / p), [-g]])
            sol = sl.lu_solve(lu, rhs, check_finite=False)
            if abs(sol[-1]) > 0.1: sol = sol * (0.1 / abs(sol[-1]))                                 # a step that long is not yet in the region of convergence
            dh, dz = sol[:-1], complex(sol[-1])
            dk = (-rkf - Q @ dh + ctop(k) * dz) / p
        h = cadd(h, cfrom(dh)); k = cadd(k, cfrom(dk))
        zr = md.add(np.array([z[0]]), np.array([z[1]]), np.array([dz.real]), np.zeros(1)); zi = md.add(np.array([z[2]]), np.array([z[3]]), np.array([dz.imag]), np.zeros(1))
        z = [float(zr[0][0]), float(zr[1][0]), float(zi[0][0]), float(zi[1][0])]
        size = max(abs(dz) / (1 + abs(z[0] + 1j * z[2])), float(np.linalg.norm(dh) / np.linalg.norm(ctop(h))))
        steps.append(size)
        if not np.isfinite(size): break
        if size < step_tol or (len(steps) > 3 and size < 1e-13 and size > 0.3 * steps[-3]): break       # converged, or at the floor of the double-double residual
        if not fresh and len(steps) > 2 and size > 0.1 * steps[-2]:
            if nf >= max_factor: break
            lu = None
        fresh = False
    rh, rk = residual(B, h, k, z)
    rel = float(np.sqrt(np.linalg.norm(ctop(rh)) ** 2 + np.linalg.norm(ctop(rk)) ** 2) / np.sqrt(np.linalg.norm(ctop(h)) ** 2 + np.linalg.norm(ctop(k)) ** 2))
    zf = z[0] + 1j * z[2]
    if not np.isfinite(zf):                                                                 # the iteration ran away: the start stands, marked
        z, zf, steps = [z0.real, 0.0, z0.imag, 0.0], z0, steps + [float("inf")]
    info = dict(re=z[0], im=z[2], re_lo=z[1], im_lo=z[3], start_re=z0.real, start_im=z0.imag, moved=abs(zf - z0), step=steps[-1], steps=len(steps),
                factorizations=nf, inverse_steps=its_shift, residual=rel, cond=cond, converged=bool(steps[-1] < 1e-10))
    return z, h, k, info


def full_check(B, z, h, k):
    """one step of inverse iteration with multidouble's dd_solve on the unreduced real form of (L - sigma), sigma = z + 1e-7 (1 + i): sigma + (w.x)/(w.y) is
    the eigenvalue again, by a solve that shares neither the elimination nor the float64 LU"""
    N = B.N; n = 2 * N; sig = [z[0] + 1e-7, z[1], z[2] + 1e-7, z[3]]
    def full(i_hi, i_lo):
        M = [np.zeros((n, n)), np.zeros((n, n))]
        for m, part in zip(M, (i_hi, i_lo)):
            m[:N, :N] = B.A[part]; m[:N, N:] = B.C[part]; m[N:, :N] = B.Q[part]
        return M
    Lr = full(0, 1); Li = full(2, 3)
    d = np.arange(N); dg = [B.d2[0], B.d2[1], B.d2[2], B.d2[3]]
    Lr[0][N + d, N + d] = -dg[0]; Lr[1][N + d, N + d] = -dg[1]; Li[0][N + d, N + d] = -dg[2]; Li[1][N + d, N + d] = -dg[3]
    for M, hi, lo in ((Lr, sig[0], sig[1]), (Li, sig[2], sig[3])):
        dd = np.arange(n); s = md.sub(M[0][dd, dd], M[1][dd, dd], np.full(n, hi), np.full(n, lo)); M[0][dd, dd] = s[0]; M[1][dd, dd] = s[1]
    R = [np.zeros((2 * n, 2 * n)), np.zeros((2 * n, 2 * n))]
    for part in (0, 1):
        R[part][:n, :n] = Lr[part]; R[part][n:, n:] = Lr[part]; R[part][:n, n:] = -Li[part]; R[part][n:, :n] = Li[part]
    del Lr, Li
    x = [np.concatenate([h[0], k[0], h[2], k[2]]), np.concatenate([h[1], k[1], h[3], k[3]])]
    say(f"full double-double solve: real order {2 * n}"); t = time.time()
    yh, yl = md.dd_solve(R[0], R[1], x[0], x[1], max_steps=0)
    del R; say(f"  solved in {time.time() - t:.0f} s")
    y = yh[:n] + 1j * yh[n:]; xc = x[0][:n] + 1j * x[0][n:]
    ylo = yl[:n] + 1j * yl[n:]; xlo = x[1][:n] + 1j * x[1][n:]
    w = xc / np.vdot(xc, xc).real
    mu = (np.vdot(w, y) + np.vdot(w, ylo)) / (np.vdot(w, xc) + np.vdot(w, xlo))               # y = x / (lambda - sigma)
    lam = (z[0] + 1e-7 + 1j * (z[2] + 1e-7)) + 1 / mu
    d = abs(lam - (z[0] + 1j * z[2]))
    say(f"  eigenvalue from the full solve differs from the refined one by {d:.1e}")
    return d


# ---- the count by the winding of the determinant, float64 ----------------------------------------------------------------------------------

def log_f(B64, z):
    """log of det(z - L)/det((z + D1)(z + D2)) = det(z - A - C (d2 + z)^-1 Q)/det(z + d1), and an estimate of the norm of the inverse of the eliminated matrix"""
    A, C, Q, d1, d2 = B64
    if getattr(B64, "s", None) is not None:
        f = B64.s.lu(z); val = f.logdet() - np.sum(np.log(z + d1)) - np.sum(np.log(z + d2))
        rng = np.random.default_rng(1); v = [rng.normal(size=len(d1)) + 1j * rng.normal(size=len(d1)) for _ in range(2)]; g = g2 = 0.0
        size = lambda x: float(np.sqrt(np.linalg.norm(x[0]) ** 2 + np.linalg.norm(x[1]) ** 2))
        v = [x / size(v) for x in v]
        for _ in range(2):
            v = f.solve(*v); g = size(v); v = [x / g for x in v]
            v = f.solve_h(*v); g2 = size(v); v = [x / g2 for x in v]
        return val, float(np.sqrt(g * g2))
    Mz = -A - product(C, 1 / (d2 + z), Q); Mz[np.diag_indices_from(Mz)] += z
    lu, piv = sl.lu_factor(Mz, overwrite_a=True, check_finite=False)
    swaps = int(np.sum(piv != np.arange(len(piv))))
    val = np.sum(np.log(np.diag(lu))) + 1j * np.pi * swaps - np.sum(np.log(z + d1))
    rng = np.random.default_rng(1); v = rng.normal(size=len(piv)) + 1j * rng.normal(size=len(piv)); v /= np.linalg.norm(v); g = 0.0
    for _ in range(2):
        v = sl.lu_solve((lu, piv), v, check_finite=False); g = float(np.linalg.norm(v)); v /= g
        v = sl.lu_solve((lu, piv), v, trans=2, check_finite=False); g2 = float(np.linalg.norm(v)); v /= g2
    return val, float(np.sqrt(g * g2))


class Unsettled(Exception):
    """the determinant's argument moves too fast somewhere on the contour: an eigenvalue on it, or rounding"""


def rescaled(B64, r, n):
    """the float64 blocks at another radial scaling (the similarity h_j -> r^j h_j, k_j -> r^j k_j): the same determinant in exact arithmetic, other roundings"""
    A, C, Q, d1, d2 = B64; rj = r ** (np.arange(len(d1)) // n); f = rj[None, :] / rj[:, None]
    out = (A * f, C * f, Q * f, d1, d2)
    return out if getattr(B64, "s", None) is None else blocks(out, n)


def winding(B64, line, om, right, other=None, symmetric=True, say_=say, pieces=48):
    """the number of eigenvalues of the block in line <= Re <= right, |Im| <= om: the winding of log_f along the rectangle. symmetric: the block is real in cos and
    sin of theta, so f(conj z) = conj f(z) and the upper half is walked and doubled. A segment is halved until the argument moves by less than 0.7 along it and
    by the same along its two halves. That test cannot see a turn of 4 pi across one step, so the sides start cut in many pieces (with 4 on the line side, a
    block with 16 eigenvalues right of it read 4). other: makes the same block at another scaling, compared at the eight points where the eliminated matrix is
    worst"""
    top = om * (1 + 1e-9)
    xs = [float(v) for v in line + np.geomspace(right - line, 0.5, pieces)]; xs[0] = right               # the top side: geometric steps toward the eigenvalues
    ys = [top * i / 4 for i in range(5)]; yl = [top * i / pieces for i in range(pieces + 1)]            # the right side, and the line side
    up = [complex(right, y) for y in ys] + [complex(x, top) for x in xs[1:]] + [complex(line, y) for y in yl[::-1]]
    pts = up if symmetric else up + [complex(line, -y) for y in yl[1:]] + [complex(x, -top) for x in xs[::-1]] + [complex(right, -y) for y in ys[::-1][1:]]
    cache = {}

    def f(z):
        if z not in cache:
            t = time.time(); cache[z] = log_f(B64, z)
            if len(cache) % 20 == 1: say_(f"    point {len(cache)}: z = {z.real:.6g}{z.imag:+.6g}i  ({time.time() - t:.1f} s a point)")
        return cache[z]

    def turn(a, b): return float(np.angle(np.exp(1j * (f(b)[0].imag - f(a)[0].imag))))
    total = 0.0; stack = list(zip(pts, pts[1:]))[::-1]
    while stack:
        a, b = stack.pop(); d = turn(a, b); m = (a + b) / 2
        if abs(d) < 0.7 and abs((f(b)[0] - f(a)[0]).real) < 1.5:
            d1, d2 = turn(a, m), turn(m, b)
            if abs(d1) < 0.7 and abs(d2) < 0.7 and abs(d1 + d2 - d) < 1e-6:
                total += d; continue
        if abs(b - a) < 1e-4: raise Unsettled(f"winding: the argument does not settle near {a}")
        stack.append((m, b)); stack.append((a, m))
    w = total / (np.pi if symmetric else 2 * np.pi)
    noise = 0.0; worst = sorted(cache, key=lambda z: -cache[z][1])[:8]
    if getattr(B64, "s", None) is not None: B64.s.T0 = None                        # the walk is done; free it before the second scaling is built
    if other is not None:
        again = other()
        for z in worst:
            d = log_f(again, z)[0] - cache[z][0]
            noise = max(noise, abs(d.real) + abs(float(np.angle(np.exp(1j * d.imag)))))
    return dict(count=int(round(w)), winding=float(w), points=len(cache), noise=float(noise), inverse_norm=float(cache[worst[0]][1]), worst=repr(complex(worst[0])),
                line=line, right=right, symmetric=symmetric)


def arnoldi_starts(B64, om, line, k=24, say_=say):
    """starts for the refinements where no float64 list is made (large blocks): Arnoldi on (L - s)^-1 with the block LU at shifts s right of the line. These
    are float64 values that only start the iteration; the count rests on the refined eigenvalues and the winding"""
    from scipy.sparse.linalg import LinearOperator, eigs, ArpackNoConvergence
    N = len(B64[3]); found = []
    def op_of(f):
        def op(v):
            h, k_ = f.solve(v[:N], v[N:]); return np.concatenate([h, k_])
        return LinearOperator((2 * N, 2 * N), matvec=op, dtype=complex)
    for shift in [complex(re, im) for re in (0.45, 2.3) for im in (0.13, om / 2, -om / 2, 0.93 * om, -0.93 * om)]:
        t = time.time(); f = B64.s.lu(shift)
        try:
            v = eigs(op_of(f), k=k, which="LM", tol=1e-7, v0=np.random.default_rng(7).normal(size=2 * N) + 0j, return_eigenvectors=False, maxiter=30)
        except ArpackNoConvergence as e:
            v = e.eigenvalues
        new = 0
        for z in shift + 1 / v:
            if abs(z.imag) <= om * 1.1 and z.real >= -1.5 and all(abs(z - w) > 2e-3 for w in found):
                found.append(complex(z)); new += 1
        say_(f"  Arnoldi at {shift.real:+.2f}{shift.imag:+.2f}i: {len(v)} values, {new} new in the strip  ({time.time() - t:.0f} s)")
    return found


# ---- the command --------------------------------------------------------------------------------------------------------------------------

def plant(B, B64, z_new, target):
    """Brauer's rank-one change on the h columns, L + x q^H with q = 0 on k and q^H x = z_new - lambda: moves the eigenvalue lambda near target to z_new and no other"""
    z, h, k, info = refine(B, B64, target)
    lam = z[0] + 1j * z[2]; hf, kf = ctop(h), ctop(k); q = hf / np.vdot(hf, hf).real * np.conj(z_new - lam)
    qc = cfrom(q.conj())
    def add_outer(M, x):
        for i in range(B.N):
            row = cmul(full_z([x[0][i], x[1][i], x[2][i], x[3][i]], B.N), qc)
            new = cadd([M[0][i], M[1][i], M[2][i], M[3][i]], row)
            for a, v in zip(M, new): a[i] = v
    add_outer(B.A, h); add_outer(B.Q, k)
    return lam, info


def match(a, b):
    """the largest distance from a member of a to the nearest of b"""
    return max((min((abs(x - y) for y in b), default=float("inf")) for x in a), default=0.0)


def spectrum(path, kw, finish, float_block):
    mutate = kw.get("mutate", "")
    J, M = int(kw.get("J", 60)), int(kw.get("M", 31)); tj = float(kw.get("tj", 1)); claim = int(kw.get("claim", 3))
    line = float(kw.get("line", 0.5 if mutate == "line" else -0.1)); tol = float(kw.get("tol", 1e-6)); t0 = time.time()
    C = Center(path, mutate); om = float(C.om)
    entries = kw.get("entries", "")
    B = Block(C, J, M, tj, mutate, entries=entries)
    lam_planted = None; z_new = None
    if "plant" in kw:
        z_new = complex(kw["plant"]); target = complex(kw.get("from_eig", -1.270058 + 3.415809j))
    block_lu = kw.get("lu", "dense") == "block"
    if block_lu and "plant" in kw: raise SystemExit("--plant adds a full rank-one block: it goes with the dense LU only")
    B64 = B.floats()
    if "out" in kw: os.makedirs(kw["out"], exist_ok=True)
    if "walk_only" in kw:
        if not block_lu: raise SystemExit("--walk_only goes with --lu=block")
        tc = float(kw.get("tj_count", tj)); n = B.n; right = B.norm_inf() + 1; top = float(kw.get("top", 1))
        del B.A, B.C, B.Q
        say(f"winding count along Re {line} and {right:.0f}, |Im| <= {top * om:.6f}, at the radial scaling {tc}, checked against {tc - 0.05:.2f}; no refinements")
        res = dict(precision="f64 determinant of the dd block", J=J, M=M, n=2 * B.N, omega=om, line=line, tj=tj, top=top, center_sha256=C.sha, mutate=mutate, lu="block")
        try:
            wn = winding(slim(blocks(rescaled(B64, tc / tj, n), n)), line, top * om, right, other=lambda: slim(blocks(rescaled(B64, (tc - 0.05) / tj, n), n)),
                         pieces=4 if mutate == "coarse" else 48)
        except Unsettled as e:
            say(str(e)); res["winding"] = None; return finish(False, f"walk_J{J}_M{M}_line{line:g}", res)
        wn["tj_count"] = tc; res["winding"] = wn
        say(f"winding {wn['winding']:.4f} from {wn['points']} points: {wn['count']} eigenvalues of the block with Re >= {line}; the two scalings differ by {wn['noise']:.1e} in log f at the eight worst points")
        say(f"total {time.time() - t0:.0f} s")
        ok = abs(wn["winding"] - wn["count"]) < 1e-2 and wn["noise"] < 0.5 and ("claim" not in kw or wn["count"] == claim)
        return finish(bool(ok), f"walk_J{J}_M{M}_line{line:g}", res)
    if block_lu:
        B64 = blocks(B64, B.n)
        B.banded = all(hessenberg(M_, B.n) for M_ in (B.A, B.C, B.Q))                      # the residual may then skip the zeros
        if not B.banded: raise SystemExit("the block has entries above the first block superdiagonal: the block LU does not hold it")
    if "compare" in kw:                                                                        # against mode_second.py's float64 block, built by other code
        t = time.time(); Lf = float_block(path, J, M, tj); Ld = B.full_float(); row = np.abs(Lf).max(1); worst = float((np.abs(Ld - Lf).max(1) / row).max()); del Lf, Ld
        say(f"assembly: the double-double block against the float64 block, largest difference in a row over the row's largest entry {worst:.1e} ({time.time() - t:.0f} s)")
        compared = worst
    else:
        compared = None
    if "plant" in kw and mutate != "plant":
        lam_planted, pinfo = plant(B, B64, z_new, target)
        B64 = B.floats()
        say(f"planted {z_new.real:+.4f}{z_new.imag:+.4f}i in place of {lam_planted.real:+.6f}{lam_planted.imag:+.6f}i by a rank-one change of the double-double block")
    res = dict(precision="dd", J=J, M=M, n=2 * B.N, omega=om, line=line, tj=tj, center_sha256=C.sha, mutate=mutate, entries=entries or "dd", direct=True, assembly_difference=compared)
    if block_lu: res["lu"] = "block"
    if kw.get("factor", "f64") == "dd":                                          # the LU in double-double too: the preconditioner stays good where float64's is not
        if not (block_lu and "no_walk" in kw): raise SystemExit("--factor=dd goes with --lu=block --no_walk (mode_walk_dd.py walks)")
        B64 = blocks_dd(B); res["factor"] = "dd"

    counted = block_lu and ("starts" in kw or "no_walk" in kw)                                      # walk first, then refine until the refined list reaches the walk's count
    if counted:
        floats = []
        if "starts" in kw:
            old = json.load(open(kw["starts"]))
            if old.get("center_sha256") != C.sha: say(f"--starts: {kw['starts']} is of another center; its values only start the refinements")
            floats = [complex(z) for z in old["strip"]]; res["starts_from"] = dict(path=kw["starts"].replace("\\", "/"), J=old["J"], M=old["M"], sha256=hashlib.sha256(open(kw["starts"], "rb").read()).hexdigest())
    elif "starts" in kw:
        raise SystemExit("--starts goes with --lu=block")
    elif "from" in kw and "plant" not in kw:
        old = json.load(open(kw["from"]))
        if old["center_sha256"] != C.sha: raise SystemExit(f"--from: {kw['from']} is of another center")
        if (old["J"], old["M"]) != (J, M): raise SystemExit("--from: another block")
        floats = [complex(z) for z in old["strip"]]; res["float64_from"] = dict(path=kw["from"].replace("\\", "/"), sha256=hashlib.sha256(open(kw["from"], "rb").read()).hexdigest())
    else:
        t = time.time(); ev = np.linalg.eigvals(B.full_float()); say(f"float64 eigvals in {time.time() - t:.0f} s")
        floats = [complex(z) for z in ev[(np.abs(ev.imag) <= om * (1 + 1e-9)) & (ev.real >= -1.5)]]
    floats.sort(key=lambda z: (-z.real, -z.imag))
    tc = float(kw.get("tj_count", tj)); n = B.n
    wn = None

    right = B.norm_inf() + 1

    top = 1.0                                                                          # the rectangle's half height over omega

    def walk(B64w, other=None):
        say(f"winding count along Re {line} and {right:.0f} (the largest row sum of moduli plus 1), |Im| <= {top * om:.6f}, at the radial scaling {tc}, checked against {tc - 0.05:.2f}")
        return winding(B64w, line, top * om, right, other=other or (lambda: rescaled(B64w, (tc - 0.05) / tc, n)), symmetric="plant" not in kw, pieces=4 if mutate == "coarse" else 48)

    seeds = []
    if "seeds" in kw:                                                                  # the smaller block's refined values, as starts for the float64 values left of the line
        seeds = [complex(z) for z in json.load(open(kw["seeds"]))["strip"]]
    pairs = []

    def value(p):
        return p["re"] + 1j * p["im"]

    def one(z0, z_start, shift, seeded):
        """refine from z_start (z0 is the value of the list it came from) and keep what comes out"""
        t = time.time(); z, h, k, info = refine(B, B64, z_start, shift=shift, step_tol=float(kw.get("step_tol", 1e-24)), max_factor=int(kw.get("max_lu", 30)),
                                                inner=int(kw.get("inner", 4)))
        if seeded: info.update(seed_re=z_start.real, seed_im=z_start.imag, start_re=z0.real, start_im=z0.imag, moved=abs(value(info) - z0))
        pairs.append(info); zf = value(info)
        say(f"  {z0.real:+.6f}{z0.imag:+.6f}i -> {zf.real:+.15f}{zf.imag:+.15f}i  moved {info['moved']:.1e}  step {info['step']:.1e}  residual {info['residual']:.1e}  "
            f"condition {info['cond']:.1e}  {info['factorizations']} LU, {time.time() - t:.0f} s{'' if info['converged'] else '  NOT CONVERGED'}")
        if "full" in kw and abs(zf - complex(kw["full"])) < 1e-2:
            res["full_solve_difference"] = full_check(B, z, h, k); res["full_solve_of"] = [info["re"], info["im"]]
        return info

    def mirror(info):
        """the conjugate of a converged pair: the fields are real, so the block has it too (not refined a second time)"""
        out = dict(info, im=-info["im"], im_lo=-info["im_lo"], start_im=-info["start_im"], mirrored=True, factorizations=0)
        if any(abs(value(out) - value(q)) < 1e-6 for q in pairs): return
        pairs.append(out)

    def found():
        """the distinct converged eigenvalues on or right of the line, inside the strip"""
        out = []
        for p in pairs:
            z = value(p)
            if p["converged"] and z.real >= line and abs(z.imag) <= top * om * (1 + 1e-9) and all(abs(z - w) > 1e-6 for w in out): out.append(z)
        return out

    if not counted:
        for z0 in floats:
            near = min((v for v in seeds if v.real < line), key=lambda v: abs(v - z0), default=None) if z0.real < line else None
            seeded = near is not None and abs(near - z0) < 1.5
            one(z0, near if seeded else z0, z0.real < line and not seeded, seeded)
    else:
        B64 = slim(B64)

        def take(z0):
            info = one(z0, z0, False, False)
            if info["converged"] and abs(info["im"]) > 1e-6: mirror(info)

        for i in (0, 1, 2): take(complex(i))
        say("errors of the modes 0, 1, 2: " + ", ".join(f"{min(abs(complex((p['re'] - i) + p['re_lo'], p['im'] + p['im_lo'])) for p in pairs):.2e}" for i in (0, 1, 2)))
        if "no_walk" in kw:                                                             # what the starts reach, for a block whose determinant float64 cannot give
            starts = floats + [complex(v) for v in kw.get("also", "").split(",") if v]
            if "arnoldi" in kw:                                                          # Arnoldi values where the float64 block can still be trusted
                for z in sorted(arnoldi_starts(B64, om, line), key=lambda z: -z.real):
                    if z.real >= float(kw["arnoldi"]) and z.imag > -1e-9 and all(abs(z - w) > 0.1 for w in starts): starts.append(z)
                say(f"starts: {len(starts)}")
            for z0 in starts:
                if z0.real >= line and z0.imag > -1e-9 and all(abs(z0 - value(p)) > 1e-2 for p in pairs):
                    take(z0)
                    res.update(pairs=pairs, winding=None, strip=[repr(value(p)) for p in pairs])
                    if "out" in kw:                                                     # what is reached so far, in case the run is cut short
                        json.dump(res, open(f"{kw['out']}/spectrum_J{J}_M{M}_dd_part.json", "w"), indent=1, default=lambda x: complex(x).__repr__() if np.iscomplexobj(x) else float(x))
            discs = []
            for sigma in (complex(v) for v in kw.get("shifts", "").split(",") if v):          # the eigenvalue nearest a shift, so none is closer than it
                info = one(sigma, sigma, True, False)
                discs.append(dict(shift=repr(sigma), nearest=repr(value(info)), radius=abs(value(info) - sigma), converged=info["converged"]))
                say(f"  shift {sigma.real:+.3f}{sigma.imag:+.3f}i: nearest reached at distance {abs(value(info) - sigma):.3f}{'' if info['converged'] else '  NOT CONVERGED'}")
                if info["converged"] and abs(info["im"]) > 1e-6: mirror(info)
            res["discs"] = discs
            good = []
            for z in (value(p) for p in pairs if p["converged"]):
                if all(abs(z - w) > 1e-6 for w in good): good.append(z)
            errs = [min(abs(complex((p["re"] - i) + p["re_lo"], p["im"] + p["im_lo"])) for p in pairs) for i in (0, 1, 2)]
            res.update(pairs=pairs, winding=None, strip=[repr(complex(z)) for z in good], above=[repr(complex(z)) for z in good if z.real >= line], errors=errs,
                       count=None, unconverged=[repr(value(p)) for p in pairs if not p["converged"]])
            say(f"no walk: {sum(z.real >= line for z in good)} distinct converged eigenvalues with Re >= {line} were reached, a list and not a count; total {time.time() - t0:.0f} s")
            return finish(all(e < tol for e in errs), f"spectrum_J{J}_M{M}_dd", res)
        extra = arnoldi_starts(B64, om, line)
        near = [abs(z.imag) / om for z in extra + floats if z.real >= line - 0.3]
        clear = {f: min((abs(v - f) for v in near), default=1.0) for f in (1.0, 1.02, 1.04, 1.06, 1.08)}
        order = [float(kw["top"])] if "top" in kw else sorted(clear, key=lambda f: (-min(clear[f], 0.008), f))    # the lowest top with room, else the roomiest
        for top in order[:3]:
            t = time.time()
            B64 = None                                                                 # one structured copy at a time: built again after the walk
            try:
                wn = walk(slim(blocks(rescaled(B.floats(), tc / tj, n), n)), lambda: slim(blocks(rescaled(B.floats(), (tc - 0.05) / tj, n), n)))
            except Unsettled as e:
                say(str(e))
            B64 = slim(blocks(B.floats(), n))
            if wn is not None: break
        if wn is None:
            res.update(pairs=pairs, winding=None); say(f"total {time.time() - t0:.0f} s")
            return finish(False, f"spectrum_J{J}_M{M}_dd", res)
        res["top"] = top
        say(f"winding {wn['winding']:.4f} from {wn['points']} points in {time.time() - t:.0f} s: {wn['count']} eigenvalues of the block with Re >= {line}, |Im| <= {top} omega")

        for z0 in floats:                                                              # the other block's values right of the line, the upper half
            if z0.real >= line and z0.imag > -1e-9 and len(found()) < wn["count"] and all(abs(z0 - value(p)) > 1e-2 for p in pairs): take(z0)
        extra = [complex(z.real, abs(z.imag)) for z in extra if z.real >= line and abs(z.imag) <= top * om]
        while extra and len(found()) < wn["count"]:                                     # the candidate farthest from everything found so far comes first
            extra = [z for z in extra if all(abs(z - value(p)) > 0.15 for p in pairs)]
            if not extra: break
            z0 = max(extra, key=lambda z: min(abs(z - value(p)) for p in pairs))
            extra.remove(z0); take(z0)
        for z0 in floats:                                                              # the next ones left of the line, for the margin
            if -1.5 <= z0.real < line and z0.imag >= 0 and "left" in kw and all(abs(z0 - value(p)) > 1e-2 for p in pairs): take(z0)
        floats = [value(p) for p in pairs]
    say(f"{'starts' if counted else 'float64 list'}: {len(floats)} eigenvalues with Re >= -1.5, |Im| <= {om:.6f}, {sum(z.real >= line for z in floats)} of them with Re >= {line}")

    refined = [p["re"] + 1j * p["im"] for p in pairs]
    if mutate == "lost":                                                                       # the one farthest right leaves the count; the errors of 0, 1, 2 keep it
        del refined[max(range(len(refined)), key=lambda i: refined[i].real)]
    same = [i for i, a in enumerate(refined) if any(abs(a - b) < 1e-6 for b in refined[:i])]
    refined = [z for i, z in enumerate(refined) if i not in same]
    close = min((abs(a - b) for i, a in enumerate(refined) for b in refined[i + 1:]), default=float("inf"))
    unconverged = [p["start_re"] + 1j * p["start_im"] for p in pairs if not p["converged"]]
    inside = [z for z in refined if abs(z.imag) <= top * om * (1 + 1e-9) and z.real >= -1.5]
    block_above = [z for z in inside if z.real >= line]
    above = []                                                                              # one of each class modulo 2 i omega (the exponents' period)
    for z in sorted(block_above, key=lambda z: (abs(z.imag), -z.imag)):
        if all(min(abs(z - w - 2j * om), abs(z - w + 2j * om)) > 0.05 for w in above): above.append(z)
    copies = len(block_above) - len(above)
    errs = [min((abs(complex((p["re"] - i) + p["re_lo"], p["im"] + p["im_lo"])) for p in pairs), default=float("inf")) for i in (0, 1, 2)]
    res.update(pairs=pairs, strip=[repr(complex(z)) for z in inside], count=len(above), copies=copies, above=[repr(complex(z)) for z in above], errors=errs,
               distinct=close, merged=len(same), unconverged=[repr(complex(z)) for z in unconverged], float64_count=sum(z.real >= line for z in floats), float64_strip=[repr(complex(z)) for z in floats],
               matched=match([z for z in floats if z.real >= line], block_above))
    say(f"refined: {len(inside)} in the strip with Re >= -1.5, {len(block_above)} with Re >= {line}, {copies} of them copies at 2 i omega: {len(above)} exponents; closest two {close:.1e} apart; {len(same)} starts reached an eigenvalue already found, {len(unconverged)} did not converge")
    say("errors of the modes 0, 1, 2: " + ", ".join(f"{e:.2e}" for e in errs))
    if wn is None:
        del B.A, B.C, B.Q                                                         # the refinements are done: the walk needs the float64 blocks alone
        t = time.time(); B64 = rescaled(B64, tc / tj, n)
    try:
        if wn is None: wn = walk(B64)
    except Unsettled as e:
        say(str(e)); res["winding"] = None; say(f"total {time.time() - t0:.0f} s")
        return finish(False, f"spectrum_J{J}_M{M}_dd" + ("_plant" if "plant" in kw else ""), res)
    wn["tj_count"] = tc; res["winding"] = wn
    say(f"winding {wn['winding']:.4f} from {wn['points']} points{'' if counted else f' in {time.time() - t:.0f} s'}: {wn['count']} eigenvalues with Re >= {line}; largest |M^-1| on the contour {wn['inverse_norm']:.1e} "
        f"at {wn['worst']}; the two scalings differ by {wn['noise']:.1e} in log f at the eight worst points")
    claimed = [p for p in pairs if p["re"] >= line or p["start_re"] >= line]
    ok = all(p["converged"] for p in claimed) and abs(wn["winding"] - wn["count"]) < 1e-2 and wn["noise"] < 0.5
    ok &= wn["count"] == len(block_above) and len(above) == claim and (counted or res["float64_count"] == claim)
    ok &= all(e < tol for e in errs) and (compared is None or compared < 1e-10)
    if "plant" in kw:
        found = min((abs(z - z_new) for z in refined), default=float("inf")); res["planted"] = dict(at=repr(z_new), moved_from=None if lam_planted is None else repr(complex(lam_planted)), found=found)
        say(f"planted value: nearest refined eigenvalue {found:.1e} away")
        ok = all(p["converged"] for p in claimed) and wn["noise"] < 0.5 and found < 1e-10 and wn["count"] == len(block_above) == len(above) == res["float64_count"] == claim
    say(f"total {time.time() - t0:.0f} s")
    name = f"spectrum_J{J}_M{M}_dd" + ("_plant" if "plant" in kw else "") + (f"_entries_{entries}" if entries else "")
    return finish(bool(ok), name, res)


def walk_check(coarse, block_lu=False):
    """winding() on a diagonal block whose argument turns by 2 pi in each half of every one of 4 equal steps of the line side, with |f| level there: an
    eigenvalue 0.02 right of the line at the middle of each half step, a zero of det(z + D1) at its mirror image in the line, and both conjugates"""
    om = 4.8; step = om / 4
    upper = [-0.08 + 1j * (k + f) * step for k in range(4) for f in (0.25, 0.75)]; eig = np.array(upper + [z.conjugate() for z in upper])
    pole = 0.2 + eig.conj()                                                          # det(z + d1) = 0 at -0.2 - conj(eig), its mirror image in Re = -0.1
    zero = np.zeros((len(eig), len(eig)), complex)
    b64 = (np.diag(eig), zero, zero, pole, pole)
    if block_lu: b64 = blocks(b64, 4)                                               # a diagonal block has the structure at any n that divides 16
    w = winding(b64, -0.1, om, 3.0, pieces=4 if coarse else 48, say_=lambda *a: None)
    print(f"walk: {w['count']} eigenvalues right of the line from {w['points']} points, {len(eig)} planted")
    print("PASS" if w["count"] == len(eig) else "FAIL")
    return 0 if w["count"] == len(eig) else 1


def banded_check(short):
    """mv_hessenberg() against mv() on a random double-double matrix that is zero right of the first block above the diagonal; short leaves that block out"""
    rng = np.random.default_rng(3); n, blocks_ = 5, 37; N = n * blocks_
    B = [rng.normal(size=(N, N)), 1e-17 * rng.normal(size=(N, N)), rng.normal(size=(N, N)), 1e-17 * rng.normal(size=(N, N))]
    for m in B:
        for r in range(0, N, n): m[r:r + n, r + 2 * n:] = 0
    x = [rng.normal(size=N), 1e-17 * rng.normal(size=N), rng.normal(size=N), 1e-17 * rng.normal(size=N)]
    a, b = mv(B, x), mv_hessenberg(B, x, n, extra=0 if short else 1)
    worst = max(float(np.abs((a[i] - b[i]) + (a[i + 1] - b[i + 1])).max()) for i in (0, 2))
    ok = worst < 1e-25 and hessenberg(B, n)
    print(("PASS" if ok else "FAIL") + f": largest difference from the full product {worst:.1e}")
    return 0 if ok else 1


if __name__ == "__main__":
    if sys.argv[1:2] == ["banded"]:
        sys.exit(banded_check("--mutate=short" in sys.argv))
    if sys.argv[1:2] != ["walk"]:
        print(__doc__); sys.exit(2)
    sys.exit(walk_check("--mutate=coarse" in sys.argv, "--lu=block" in sys.argv))
