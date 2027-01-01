"""The shooting residual of an outside solver (shoot2.Shoot2, grid of cone4d) in double-double, for restart_harmonics.py.

Same discrete equations as theirs: Chebyshev grid, its derivative and integral matrices, fixed RK4 steps per segment. Every constant
is built here in 40 digits, so that only the state carries rounding. Needs multidouble (pip install multidouble) and mpmath.
"""
import math
import numpy as np
import mpmath as mp
import multidouble as md

BROKEN = []  # "exp": drop terms of the exponential, the control of check()


def dd(values, shape):
    h, l = md.dd_from_mp(values)
    return h.reshape(shape), l.reshape(shape)


def add(a, b):
    ah, al, bh, bl = np.broadcast_arrays(*a, *b)
    h, l = md.add(ah.ravel(), al.ravel(), bh.ravel(), bl.ravel())
    return h.reshape(ah.shape), l.reshape(ah.shape)


def mul(a, b):
    ah, al, bh, bl = np.broadcast_arrays(*a, *b)
    h, l = md.mul(ah.ravel(), al.ravel(), bh.ravel(), bl.ravel())
    return h.reshape(ah.shape), l.reshape(ah.shape)


def neg(a):
    return -a[0], -a[1]


def dot(A, B):
    return md.dd_matmul(*[np.ascontiguousarray(v) for v in (*A, *B)], fast=True)


def exp(x):
    k = np.rint(x[0] / math.log(2))
    r = add(x, neg(mul((k, 0 * k), LN2)))
    r = (r[0] / 64, r[1] / 64)
    top = 1 if "exp" in BROKEN else 11
    s = INVFACT[top]
    for i in range(top - 1, 0, -1):
        s = add(mul(s, r), INVFACT[i])
    t = mul(s, r)
    for _ in range(6):
        t = mul(t, add(t, (2.0, 0.0)))
    y = add(t, (1.0, 0.0))
    return np.ldexp(y[0], k.astype(int)), np.ldexp(y[1], k.astype(int))


with mp.workdps(40):
    LN2 = dd([mp.log(2)], ())
    INVFACT = {i: dd([1 / mp.factorial(i)], ()) for i in range(1, 12)}


class Grid:
    """cone4d.Cone(N, .)'s matrices in double-double; y = Y v/(1 + beta(1 - v)), v Chebyshev on [0, 1]"""

    def __init__(s, N, Y, beta):
        n = N + 1
        with mp.workdps(40):
            Y, b = mp.mpf(Y), mp.mpf(beta)
            cos = [mp.cos(mp.pi * j / N) for j in range(2 * N)]
            t = [-cos[k] for k in range(n)]
            T = [[(-1) ** m * cos[(m * i) % (2 * N)] for i in range(n)] for m in range(N + 2)]  # T_m(t_i)
            c = [2 if k in (0, N) else 1 for k in range(n)]
            V = [[T[m][i] for m in range(n)] for i in range(n)]
            Vi = [[2 * T[m][i] / (N * c[m] * c[i]) for i in range(n)] for m in range(n)]
            I = [[mp.mpf(0)] * n for _ in range(N + 2)]
            for m in range(n):
                if m == 0:
                    I[1][0] += 1
                elif m == 1:
                    I[2][1] += mp.mpf(1) / 4
                    I[0][1] += mp.mpf(1) / 4
                else:
                    I[m + 1][m] += mp.mpf(1) / (2 * (m + 1))
                    I[m - 1][m] -= mp.mpf(1) / (2 * (m - 1))
            I[0] = [I[0][k] - mp.fsum((-1) ** m * I[m][k] for m in range(N + 2)) for k in range(n)]
            v = [(x + 1) / 2 for x in t]
            q = [1 + b * (1 - x) for x in v]
            y = [Y * v[i] / q[i] for i in range(n)]
            dy = [Y * (1 + b) / q[i] ** 2 for i in range(n)]
            sign = [c[i] * (-1) ** i for i in range(n)]
            D = [[(sign[i] / sign[j]) / (t[i] - t[j]) if i != j else mp.mpf(0) for j in range(n)] for i in range(n)]
            for i in range(n):
                D[i][i] = -mp.fsum(D[i])
            D = [[2 * D[i][j] / dy[i] for j in range(n)] for i in range(n)]
            w = (1 / Y) * (1 + b) / (1 + b / Y)
            theta = mp.acos(2 * w - 1)
            cheb1 = [mp.cos(m * theta) for m in range(n)]
            s.e1 = dd([mp.fdot(cheb1, [Vi[m][i] for m in range(n)]) for i in range(n)], (1, n))
            flat = lambda M: [x for row in M for x in row]
            s.V = dd(flat(V), (n, n))
            s.Vi = dd(flat(Vi), (n, n))
            s.D = dd(flat(D), (n, n))
            s.iy = dd([0 if i == 0 else 1 / y[i] for i in range(n)], (n, 1))
            s.y = dd(y, (n, 1))
            V2 = dd([T[m][i] for i in range(n) for m in range(N + 2)], (n, N + 2))
            W = dot(dot(V2, dd(flat(I), (N + 2, n))), s.Vi)
            Q = mul((W[0] / 2, W[1] / 2), dd(dy, (1, n)))
            s.Q = Q
            A = mul(Q, s.iy)
            A[0][0], A[1][0] = 0.0, 0.0
            A[0][0, 0] = 1.0
            s.A = A
            s.n = n

    def rhs(s, h, l):
        """h (n, K) and l (1, K) -> dh/dtau, dl/dtau"""
        d = add(h, neg(dot(s.A, h)))
        g = exp(dot(s.Q, mul(mul(d, d), s.iy)))
        gb = dot(s.A, g)
        g1 = dot(s.e1, gb)
        e = exp(neg(l))
        ix = (e[0] / 2, e[1] / 2)
        w = add(gb, neg(mul(s.y, g1)))
        f = add(mul(w, dot(s.D, h)), mul(mul(add(g, neg(gb)), d), s.iy))
        return mul(f, ix), add((1.0, 0.0), neg(mul(g1, ix)))


def residual(grid, z, K, nst):
    """z = (hi, lo) of K*(n+1) mode coefficients and T; returns the residual rounded to float64"""
    n, m = grid.n, grid.n + 1
    u = tuple(v[:-1].reshape(K, m).T.copy() for v in z)
    T = (z[0][-1], z[1][-1])
    h = dot(grid.V, (u[0][:n], u[1][:n]))
    l = (u[0][n:], u[1][n:])
    with mp.workdps(40):
        t = (mp.mpf(float(T[0])) + float(T[1])) / K / nst
        dt, half, sixth = dd([t], ()), dd([t / 2], ()), dd([t / 6], ())
    for _ in range(nst):
        a = grid.rhs(h, l)
        b = grid.rhs(add(h, mul(half, a[0])), add(l, mul(half, a[1])))
        c = grid.rhs(add(h, mul(half, b[0])), add(l, mul(half, b[1])))
        d = grid.rhs(add(h, mul(dt, c[0])), add(l, mul(dt, c[1])))
        h, l = (add(v, mul(sixth, add(add(a[i], d[i]), mul((2.0, 0.0), add(b[i], c[i]))))) for i, v in enumerate((h, l)))
    end = dot(grid.Vi, h)
    nxt = np.roll(np.arange(K), -1)
    sign = np.where(np.arange(K) == K - 1, -1.0, 1.0)
    Rh = add(end, neg((u[0][:n][:, nxt] * sign, u[1][:n][:, nxt] * sign)))
    Rl = add(l, neg((u[0][n:][:, nxt], u[1][n:][:, nxt])))
    R = np.vstack([Rh[0], Rl[0]]).T.ravel()
    phase = dot((grid.V[0][:1], grid.V[1][:1]), (u[0][:n, :1], u[1][:n, :1]))
    return np.append(R, phase[0][0, 0])


def start(N, Y, beta, K, nst):
    """for a process that evaluates residuals"""
    global _SHARED
    _SHARED = Grid(N, Y, beta), K, nst


def shifted(args):
    z, v = args
    g, K, nst = _SHARED
    return residual(g, add(z, (v, 0 * v)), K, nst)


def refine(J, z, V, pool, eps=1e-10):
    """J with J V replaced by central differences of the residual, V orthonormal columns; also the largest change of a column"""
    R = pool.map(shifted, [(z, s * eps * v) for v in V.T for s in (1, -1)])
    new = np.array([(R[i] - R[i + 1]) / (2 * eps) for i in range(0, len(R), 2)]).T
    change = new - J @ V
    return J + change @ V.T, np.linalg.norm(change, axis=0).max()
