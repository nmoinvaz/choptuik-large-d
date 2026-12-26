"""The linearized equations of the echoing solutions at D = infinity, solved power by power in double-double (for paper_review_phys_limits.py and
paper_review_phys_modes.py).

Unknowns y_j (j <= J) and z_j (j < J), odd harmonics to M, with g = 1/2 int Y y du and c = exp(1/4 int Y^2 du):
  (2j + 1 + lam + i m omega) y_j = [c z + c Z g]_j + b1_j,   (2j + 2 + lam + i m omega) z_j = 2 (j + 1)/rho [c y + c Y g]_(j+1) + b2_j.
A field is stored as (Re, Im) of its harmonics m > 0 (Re only for m = 0), since that of -m is the conjugate; for complex lam such a vector has a real and
an imaginary part, one below the other. The powers are eliminated from the highest down to the lowest: solutions that grow with the power decay in this
direction. Pairs (hi, lo) of arrays are double-double numbers; the products and inverses are multidouble's (github.com/nmoinvaz/multidouble)."""
from fractions import Fraction

import multidouble as md
import numpy as np

A = np.ascontiguousarray


def pair(x): h = float(x); return h, float(x - Fraction(h))


def add(a, b, sign=1): h, l = md.dd_op(0 if sign > 0 else 3, A(a[0]).ravel(), A(a[1]).ravel(), A(b[0]).ravel(), A(b[1]).ravel()); return h.reshape(a[0].shape), l.reshape(a[0].shape)


def times(a, c): h, l = md.dd_op(1, A(a[0]).ravel(), A(a[1]).ravel(), np.full(a[0].size, c[0]), np.full(a[0].size, c[1])); return h.reshape(a[0].shape), l.reshape(a[0].shape)


def mm(a, b): return md.dd_matmul(A(a[0]), A(a[1]), A(b[0]), A(b[1])) if b[0].shape[1] and b[0].shape[0] else (np.zeros((a[0].shape[0], b[0].shape[1])),) * 2


def cols(a, i, j=None): return a[0][:, i:j], a[1][:, i:j]


def side(*a): return tuple(np.concatenate([x[i] for x in a], 1) for i in (0, 1))


def inverse(a): return tuple(md.dd_inv((A(a[0]), A(a[1]))).x)


class Powers:
    open = 0

    def __init__(s, f, J, M, rho, w, lam=0, lam2=None, factor=1, keep=True):
        """f: Y, c, c Y, c Z, each four arrays (Re hi, Re lo, Im hi, Im lo) by power and harmonic 0 to L; w: omega as a Fraction; lam2 replaces lam in the
        second equation; factor multiplies g (controls); keep=False: only s.small, the matrix left for y_0, and s.phase, that of the other pivots' determinants
        over the product of all n + lam + i m omega"""
        s.J, s.M = J, M; odd, even = np.arange(1, M + 1, 2), np.arange(0, M + 2, 2); h = len(odd); s.k, s.q = k, q = 2 * h, 2 * len(even) - 1; s.odd = np.r_[odd, odd] * 1.0; s.two = two = isinstance(lam, complex); s.r = r = k * (1 + two)
        s.rho, s.half = Fraction(rho), Fraction(rho) * Fraction(factor) / 2; lam2 = lam if lam2 is None else lam2; stack = lambda a: tuple(np.concatenate([x, 0 * x]) for x in a) if two else a; mw = [pair(int(m) * w) for m in odd]; a = np.arange(h); s.phase = 0.0

        def table(F, out, inn):    # the product with the field F as a real matrix, for all powers: columns J, J - 1, ..., 0
            i, j = out[:, None], inn[None]; d = i - j; g = np.sign(d); part = lambda a, n, u=1: (F[a][: J + 1, n] * u, F[a + 1][: J + 1, n] * u); pr, pi = part(0, abs(d)), part(2, abs(d), g); mr, mi = part(0, i + j, j > 0), part(2, i + j, j > 0)
            rr, ri, ir, ii = add(pr, mr), add(mi, pi, -1), add(pi, mi), add(pr, mr, -1); rows = np.r_[np.arange(len(out)), len(out) + np.flatnonzero(out)]; co = np.r_[np.arange(len(inn)), len(inn) + np.flatnonzero(inn)]
            return tuple(np.concatenate(list(np.concatenate([np.concatenate([rr[n], ri[n]], 2), np.concatenate([ir[n], ii[n]], 2)], 1)[:, rows][:, :, co][::-1]), 1) for n in (0, 1))

        def diagonal(n, lam):      # n + lam + i m omega on (Re, Im)
            D = np.zeros((2, k, k)); v = pair(n + Fraction(lam.real)); D[0] += v[0] * np.eye(k); D[1] += v[1] * np.eye(k); D[0, a, a + h] = [-x[0] for x in mw]; D[1, a, a + h] = [-x[1] for x in mw]; D[0, a + h, a] = [x[0] for x in mw]; D[1, a + h, a] = [x[1] for x in mw]
            return (D[0], D[1]) if not two else (np.block([[D[0], -lam.imag * np.eye(k)], [lam.imag * np.eye(k), D[0]]]), np.kron(np.eye(2), D[1]))

        def pivot(n, lam, a):      # diagonal less the block a, whose columns are complex numbers [Re; Im]
            P = add(diagonal(n, lam), a if not two else tuple(np.concatenate([x, np.concatenate([-x[k:], x[:k]])], 1) for x in a), -1)
            if two: s.phase += (np.angle(np.linalg.slogdet(P[0][:k, :k] + 1j * P[0][k:, :k])[0]) if n > 1 else 0) - sum(np.angle(n + lam + 1j * x[0]) + np.angle(n + lam - 1j * x[0]) for x in mw)
            return P
        fC, fW, fG, s.fY = stack(table(f[1], odd, odd)), stack(table(f[2], odd, even)), stack(table(f[3], odd, even)), table(f[0], even, odd); s.D1 = lambda j: diagonal(2 * j + 1, lam); s.up, s.lo = [None] * (J + 1), [None] * (J + 1); row = s.row; prev = None
        for j in range(J, -1, -1):
            # y_j = Ay y_(<=j) + Az z_(<j) + Ae g_(<=j); z_j is gone, by the second equation (z_J = 0)
            n = j * k; Az = cols(row(fC, j, k), 0, n); Ae = row(fG, j, q); Ay = (np.zeros((r, n + k)),) * 2
            if prev: Ay, Az, Ae = prev[0], add(Az, prev[1]) if j else Az, add(Ae, prev[2])
            if j == 0: s.small = pivot(1, lam, Ay); return
            Ay, last = add(cols(Ay, 0, n), mm(cols(Ae, j * q), s.g(j))), cols(Ay, n); I1 = inverse(pivot(2 * j + 1, lam, last)); X = mm(I1, side(Ay, Az, cols(Ae, 0, j * q))); Xy, Xz, Xe = cols(X, 0, n), cols(X, n, 2 * n), cols(X, 2 * n)
            b = pair(2 * j / s.rho); We = row(fW, j, q); By = add(add(cols(row(fC, j, k), 0, n), Xy), mm(cols(We, j * q), s.g(j))); I2 = inverse(pivot(2 * j, lam2, times(cols(Xz, n - k), b)))
            X2 = mm(I2, times(side(By, cols(Xz, 0, n - k), add(cols(We, 0, j * q), Xe)), b)); prev = cols(X2, 0, n), cols(X2, n, 2 * n - k), cols(X2, 2 * n - k)
            if keep: s.up[j] = I1, X; s.lo[j - 1] = I2, X2

    def row(s, a, n, k): return cols(a, (s.J - n) * k)

    def g(s, j): return times(s.row(s.fY, j - 1, s.k), pair(s.half / j))

    def down(s, b1, b2):
        """b1, b2: lists by power of double-double arrays (r, number of right sides)"""
        et, ze = [None] * (s.J + 1), [None] * (s.J + 1)
        for j in range(s.J, 0, -1): et[j] = mm(s.up[j][0], add(b1[j], ze[j]) if ze[j] else b1[j]); ze[j - 1] = mm(s.lo[j - 1][0], add(times(et[j], pair(2 * j / s.rho)), b2[j - 1]))
        return add(b1[0], ze[0]), et, ze

    def rise(s, y0, et, ze):
        """all y_j and z_j from y_0; a complex vector is kept as two columns, real and imaginary part"""
        J, k, q = s.J, s.k, s.q; c = 1 + s.two; y, z, g = np.zeros((2, (J + 1) * k, c)), np.zeros((2, (J + 1) * k, c)), np.zeros((2, (J + 1) * q, c)); wide = lambda v: np.stack([np.stack([x[i * k: (i + 1) * k, 0] for i in range(c)], 1) for x in v])

        def apply(X, *v): p = mm(X, tuple(np.concatenate([x[n] for x in v]) for n in (0, 1))); return p if c == 1 else add(cols(p, 0, 1), tuple(np.concatenate([-x[k:, 1:], x[:k, 1:]]) for x in p))
        y[:, :k] = wide(y0)
        for j in range(J + 1):
            n = j * k
            if j: g[:, j * q: (j + 1) * q] = np.stack(mm(s.g(j), (y[0, :n], y[1, :n]))); y[:, n: n + k] = wide(add(apply(s.up[j][1], y[:, :n], z[:, :n], g[:, : j * q]), et[j]))
            if j < J: z[:, n: n + k] = wide(add(apply(s.lo[j][1], y[:, : n + k], z[:, :n], g[:, : (j + 1) * q]), ze[j]))
        return y, z

    def solve(s, b1, b2):
        """for complex vectors (J + 1, k) of the real unknowns, double precision in and out"""
        split = lambda b: [(np.concatenate([v.real, v.imag] if s.two else [v.real])[:, None], np.zeros((s.r, 1))) for v in b]; b, et, ze = s.down(split(b1), split(b2)); y, z = s.rise(mm(inverse(s.small), b), et, ze)
        out = lambda v: (v[0] @ [1, 1j] if s.two else v[0][:, 0]).reshape(s.J + 1, s.k); return out(y), out(z)

    def newton(s, r, Y, Z):
        """the step (x, d omega) for the defect r of Y = A(c Z) at lam = 0, with Re Y_(0,1) = 0 kept. r, Y, Z: pairs of arrays (J + 1, k)"""
        o = np.zeros((s.k, 1)); one = lambda a, j: (a[0][j][:, None], a[1][j][:, None]); t1, t2 = s.turn(Y), s.turn(Z); return s.close([side(mm(s.D1(j), one(r, j)), one(t1, j)) for j in range(s.J + 1)], [side((o, o), one(t2, j)) for j in range(s.J + 1)], 0)

    def held(s, r):
        """the step at fixed (A, omega): Y_(0,1) is kept, and the two equations at power J, harmonic 2 s.open + 1 are left open"""
        k = s.k; e = np.zeros((k, 2)); e[s.open, 0] = e[k // 2 + s.open, 1] = 1; return s.close([side(mm(s.D1(j), (r[0][j][:, None], r[1][j][:, None])), (e * (j == s.J), 0 * e)) for j in range(s.J + 1)], [(np.zeros((k, 3)),) * 2] * (s.J + 1), 1)[0], 0.0

    def turn(s, Y): h = s.k // 2; m = np.tile(s.odd * np.r_[np.ones(h), -np.ones(h)], s.J + 1); a, b = (A(np.concatenate([x[:, h:], x[:, :h]], 1)) for x in Y); p, q = md.dd_op(1, a.ravel(), b.ravel(), m, 0 * m); return p.reshape(a.shape), q.reshape(a.shape)          # -i m Y

    def close(s, b1, b2, held):
        """the unknown factors of the right sides after the first take the places of Re Y_(0,1) (and of Im Y_(0,1) if held)"""
        b, et, ze = s.down(b1, b2); k = s.k; at = [0, k // 2][: 1 + held]; P = [x.copy() for x in s.small]
        for n in (0, 1): P[n][:, at] = -b[n][:, 1:]
        v = np.stack(mm(inverse(P), cols(b, 0, 1))); t = np.concatenate([np.array([[[1.0]], [[0.0]]]), v[:, at]], 1); v[:, at] = 0; mix = lambda e: mm(e, (t[0], t[1])) if e else None
        return s.rise((v[0], v[1]), [mix(e) for e in et], [mix(e) for e in ze])[0][0, :, 0].reshape(s.J + 1, k), t[0, 1, 0]
