"""High-precision formal series of the finite-n inner problem (python-flint midpoints).

The upward recursion gives every Y_{j,mu}, Z, P, E, g = c - 1 from Y_0 (all harmonics) and omega. It grows like 35^j unless
Y_0 is right to a precision that grows with j, so it runs at 256 bits; `nk_finite_second.py start` solves
Y_{J,mu} = 0 (mu = 3..M) for a given |Y_{0,1}| with Newton on this function and uses the series as the start of the
float64 Newton iteration of nk_finite_second_core.py. Nothing here is a proof: the arithmetic is on midpoints.
"""
from flint import acb, arb, acb_poly

DELTA = "1.65424085414589171645655842384388151905073884530552946821427018769834"


def make(M, e_num=998):
    K = 2 * M + 1
    zero = acb(0)

    def pm(a, b):
        c = (acb_poly(a) * acb_poly(b)).coeffs()
        c = c + [zero] * (3 * M + 1 - len(c))
        return c[M:3 * M + 1]

    return K, pm


def addl(a, b):
    return [x + y for x, y in zip(a, b)]


def subl(a, b):
    return [x - y for x, y in zip(a, b)]


def scal(a, s):
    return [x * s for x in a]


def formal_hp(J, M, e, om, a1, fs):
    """Rows Y, Z, P, E, g (lists of lists of acb, index mu + M), orders 0..J. e, om, a1 arb; fs list of acb (mu = 3, 5, ...)."""
    K, pm = make(M)
    e1 = e / (1 - e)
    mu = [arb(m) for m in range(-M, M + 1)]
    z0 = [acb(0)] * K
    Y = [[acb(0)] * K for _ in range(J + 1)]
    Z = [list(z0) for _ in range(J + 1)]
    P = [list(z0) for _ in range(J + 1)]
    E = [list(z0) for _ in range(J + 1)]
    g = [list(z0) for _ in range(J + 1)]
    Y[0][M + 1] = acb(0, -a1)
    Y[0][M - 1] = acb(0, a1)
    for k, c in enumerate(fs):
        Y[0][M + 3 + 2 * k] = c
        Y[0][M - 3 - 2 * k] = c.conjugate()
    iw = [acb(0, m * om) for m in mu]
    for j in range(J + 1):
        yy = z0
        for a in range(j + 1):
            yy = addl(yy, pm(Y[a], Y[j - a]))
        zz = z0
        for a in range(j):
            zz = addl(zz, pm(Z[a], Z[j - 1 - a]))
        P[j] = addl(scal(yy, arb(1) / 2), scal(zz, e / 2))
        q = z0
        for a in range(j):
            q = addl(q, pm(E[a], subl(P[j - 1 - a], E[j - 1 - a])))
        E[j] = scal(addl(P[j], scal(q, e1)), 1 / (1 + e1 * (2 * j + 2)))
        gz = z0
        for k in range(1, j + 1):
            gz = addl(gz, pm(g[k], Z[j - k]))
        Z[j] = subl([(2 * j + 1 + iw[i]) * Y[j][i] / (1 + e * (2 * j + 1)) for i in range(K)], gz)
        Z[j] = [Z[j][i] if (i - M) % 2 else acb(0) for i in range(K)]
        if j < J:
            eg = E[j]
            for a in range(j):
                eg = addl(eg, pm(E[a], g[j - a]))
            g[j + 1] = scal(eg, 1 / arb(2 * (j + 1)))
            gy = z0
            for k in range(1, j + 2):
                gy = addl(gy, pm(g[k], Y[j + 1 - k]))
            Y[j + 1] = subl([(2 * j + 2 + iw[i]) * Z[j][i] / (2 * (j + 1)) for i in range(K)], gy)
            Y[j + 1] = [Y[j + 1][i] if (i - M) % 2 else acb(0) for i in range(K)]
    return Y, Z, P, E, g
