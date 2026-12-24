"""High-precision formal series of the finite-n inner problem and a shooting solve for its data (python-flint midpoints).

The upward recursion gives every Y_{j,mu} from Y_0 (all harmonics) and omega. For the one-parameter-free data (omega
given) the late orders are small only if Y_0 is right to a precision that grows with j, so the recursion runs at 256 bits.
This is a start for the Newton iteration of nk_finite_second_core.py; nothing here is a proof.

  python3 nk_finite_second_hp.py M Jend out.npy      shoot at harmonics 1..M odd, orders 0..Jend, omega = 2 pi / Delta(1000)
"""
import sys
import numpy as np
from flint import acb, arb, acb_poly, arb_mat, ctx, fmpq

import os
DROP = os.environ.get("DROP", "none")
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


def shoot(M, Jend, prec=256, q0=None, iters=12, verbose=True, rs=0.03, om=None):
    """Newton, omega fixed: unknowns a1, f_3..f_M (complex); conditions Y_{Jend,mu} = 0, mu = 1..M odd, without Re mu = 1."""
    ctx.prec = prec
    e = arb(1) / 998
    nh = (M + 1) // 2
    q = [x if isinstance(x, arb) else arb(x) for x in q0] + [arb(0)] * (1 + 2 * (nh - 1) - len(q0))
    sc = arb(rs) ** Jend

    def cond(q):
        Y = formal_hp(Jend, M, e, om, q[0], [acb(q[1 + 2 * k], q[2 + 2 * k]) for k in range(nh - 1)])[0]
        out = []
        for m in range(1, M + 1, 2):
            c = Y[Jend][M + m]
            if m > 1 or DROP != "re":
                out.append((c.real * sc).mid())
            if m > 1 or DROP != "im":
                out.append((c.imag * sc).mid())
        return out

    n = len(q)
    mid = lambda M_: arb_mat(M_.nrows(), M_.ncols(), [x.mid() for x in M_.entries()])
    nrm = lambda r: max(abs(float(x)) for x in r)
    r = cond(q)
    for it in range(iters):
        nr = nrm(r)
        if verbose:
            print(f"  it {it}: max|cond| = {nr:.3e}  a1 = {q[0].str(20)}", flush=True)
        if nr < 1e-45:
            break
        A = arb_mat(len(r), n)
        for c in range(n):
            h = arb(10) ** (-prec // 6) * (abs(q[c]) + arb("1e-3"))
            qq = list(q)
            qq[c] = qq[c] + h
            rr = cond(qq)
            for i in range(len(r)):
                A[i, c] = (rr[i] - r[i]) / h
        At = A.transpose()
        d = mid(At * A).solve(mid(At * arb_mat(len(r), 1, r)))
        t = arb(1)
        while True:
            qn = [(q[i] - t * d[i, 0]).mid() for i in range(n)]
            rn = cond(qn)
            if nrm(rn) < nr or t < 1e-6:
                break
            t = t / 2
        q, r = qn, rn
    return q, r


if __name__ == "__main__":
    out = sys.argv[1]
    stages = [tuple(int(y) for y in x.split(",")) for x in sys.argv[2:]]   # M,J
    ctx.prec = 256
    om0 = 2 * arb.pi() / arb(DELTA)
    q = [1.668104853017, 0.010324608306, 0.068272296630]
    for si, (M, Jend) in enumerate(stages):
        q, r = shoot(M, Jend, q0=q, iters=14, verbose=True, om=om0)
        print("M", M, "Jend", Jend, "final max|cond|", max(abs(float(x)) for x in r), "a1", q[0].str(25), flush=True)
        np.save(out, np.array([float(x) for x in q]))
        with open(out + ".txt", "w") as fh:
            for x in q:
                fh.write(x.str(70) + "\n")
