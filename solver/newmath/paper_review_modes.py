#!/usr/bin/env python3
"""Referee's own count of the growing spherical modes and the apparent horizon behind the cone (paper/echofree, Section 4).

The time-dependent equations are written for p, m = R(phihat_R +- phihat_t/c), c and q = (n-1)(a^2-1) (paper_review_fields.py
derives them for a self-similar field; here with d/dtau kept):
  x c' = c q,  x q' = (n-1+q)(p^2+m^2-q),
  x(p_tau + (x-c)p') = c(qp - p + n(p+m)/2),  x(m_tau + (x+c)m') = c(m - qm - n(p+m)/2).
A mode exp(lam tau) from the centre is matched at an inner point to the three-parameter family that is analytic at the cone: a
4 x 4 determinant Delta(lam).  Its real zeros and its winding number over 0.03 < Re lam < 6, |Im lam| < 8 are printed.  lam = 1 is the
shift of t.  Double precision, no proof.

  python3 solver/newmath/paper_review_modes.py [D:rows ...]     e.g. 4:0,1,2,3
  python3 solver/newmath/paper_review_modes.py 4:1,2 --horizon   the horizon only, from two starts
  python3 solver/newmath/paper_review_modes.py 4:1 --mutate      drops lam in the p equation: must exit 1
"""
import math
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import paper_review_members as M

MUT = "--mutate" in sys.argv
KJ = 26
XI = 0.012
RT = 1e-10
bad = 0


def mul(a, b):
    return np.convolve(a, b)[: len(a)]


def background(n, N):
    k2 = 1 - n / (2 * N)
    b = math.sqrt(k2 / 2)

    def rhs(l, u):                                    # l = ln x
        x = math.exp(l)
        c, q, p, m = u
        g = n * (p + m) / 2
        return [c * q, (n - 1 + q) * (p * p + m * m - q), c * (q * p - p + g) / (x - c), c * (m - q * m - g) / (x + c)]
    # centre: phihat_tau = b sigma; p = x b + ..., m = -x b + ..., p + m = 2 x^2 phi2, phi2 = -+; second order in x
    x0 = 1e-3
    # p + m = 2 x F', F' = f1 x: from the wave equation at the centre (n+1) F'' = K (1) with K = phihat_tau -> F' = K x/(n+1)
    K = -b
    pp = (x0) * (K + 0) + x0 * x0 * K / (n + 1)
    # p = (x/c)(K + (x + c)F'), m = -(x/c)(K + (x - c)F')
    F1 = K * x0 / (n + 1)
    p0 = x0 * (K + (x0 + 1) * F1)
    m0 = -x0 * (K + (x0 - 1) * F1)
    q0 = ((x0 - 1) * p0**2 + (x0 + 1) * m0**2) / x0
    return k2, b, rhs, [1 + q0 / 2, q0, p0, m0], x0


def cone_series(n, N, xc, K):
    """series in xi = x/xc - 1 of c/xc, q, p, m analytic at the cone. K = phihat_tau"""
    k2 = 1 - n / (2 * N)
    J = KJ + 1
    c, q, p, m = (np.zeros(J) for _ in range(4))
    X = np.zeros(J)
    X[0], X[1] = 1, 1                                  # x/xc
    c[0], q[0], m[0] = 1, k2, -K
    p[0] = -((n / 2) * m[0]) / (k2 - 1 + n / 2)
    for j in range(1, J):
        # x u' with x = 1 + xi : (x u')_{j-1} = j u_j + (j-1) u_{j-1}
        t = mul(c, q)
        c[j] = (t[j - 1] - (j - 1) * c[j - 1]) / j
        s = mul(q + np.eye(J)[0] * (n - 1), mul(p, p) + mul(m, m) - q)
        q[j] = (s[j - 1] - (j - 1) * q[j - 1]) / j
        # m: (x+c) x m' = c(m - qm - n(p+m)/2)
        A = mul(X + c, X)
        r = mul(c, m - mul(q, m) - n * (p + m) / 2)
        dm = np.arange(1, J) * m[1:]
        dm = np.append(dm, 0)
        conv = mul(A, dm)
        m[j] = (r[j - 1] - conv[j - 1]) / (j * A[0])
        # p at order j: (x-c) x p' - c(qp - p + n(p+m)/2) = 0
        def res(v):
            p[j] = v
            dp = np.append(np.arange(1, J) * p[1:], 0)
            return mul(mul(X - c, X), dp)[j] - mul(c, mul(q, p) - p + n * (p + m) / 2)[j]
        p[j] = -res(0.0) / (j * (1 - k2) - (k2 - 1 + n / 2))
    return c, q, p, m


def solve(n, N):
    k2, b, rhs, u0, x0 = background(n, N)
    ev = lambda l, u: u[0] / math.exp(l) - 1 - XI
    ev.terminal = True
    s = solve_ivp(rhs, (math.log(x0), 5), u0, method="DOP853", rtol=1e-13, atol=1e-17, events=ev, dense_output=True)
    lm = s.t[-1]
    cm, qm, pm, mm = s.y[:, -1]
    # locate the cone: x_c such that the series evaluated at xm gives c(xm)
    def miss(xc):
        c, q, p, m = cone_series(n, N, xc, -b)
        xi = math.exp(lm) / xc - 1
        return xc * np.polyval(c[::-1], xi) - cm
    xm = math.exp(lm)
    xc = brentq(miss, xm * 1.0001, xm * 1.6, xtol=1e-14)
    ser = cone_series(n, N, xc, -b)
    xi = xm / xc - 1
    err = max(abs(np.polyval(a[::-1], xi) - v) for a, v in zip(ser[1:], (qm, pm, mm)))
    return s, lm, xm, xc, ser, err, x0, b


def det_factory(n, N, S):
    s, lm, xm, xc, (c, q, p, m), err, x0, b = S
    J = KJ + 1
    X = np.zeros(J)
    X[0], X[1] = 1, 1
    xi = xm / xc - 1
    dser = lambda a: np.append(np.arange(1, J) * a[1:], 0)

    def lin(l, u, lam):
        x = math.exp(l)
        C, Q, P, Mm = s.sol(l)
        dc, dq, dp, dm = u
        g, dg = n * (P + Mm) / 2, n * (dp + dm) / 2
        rp, rm = Q * P - P + g, Mm - Q * Mm - g
        Pl, Ml = C * rp / (x - C), C * rm / (x + C)          # x P', x M'
        lp = 0 if MUT else lam
        return [dc * Q + C * dq, dq * (P * P + Mm * Mm - Q) + (n - 1 + Q) * (2 * P * dp + 2 * Mm * dm - dq),
                (dc * rp + C * (dq * P + Q * dp - dp + dg) + dc * Pl - x * lp * dp) / (x - C),
                (dc * rm + C * (dm - dq * Mm - Q * dm - dg) - dc * Ml - x * lam * dm) / (x + C)]

    def centre(lam):
        # dF = x^0: phihat -> e^{lam tau}(1 + f2 x^2): dphi_tau-part lam, (n+1) 2 f2 = lam(lam+1)
        f2 = lam * (lam + 1) / (2 * (n + 1))
        C, Q, P, Mm = s.sol(math.log(x0))
        x = x0
        # R phihat_R = 2 f2 x^2, R phihat_t = x (lam + x d/dx) phihat = x lam
        dp = 2 * f2 * x * x + x * lam
        dm = 2 * f2 * x * x - x * lam
        # dq from x dq' = (n-1)(2 P dp + 2 M dm - dq), P dp + M dm ~ x^2: dq = (n-1)(2PdP+2MdM)/(n+1)
        dq = (n - 1) * (2 * P * dp + 2 * Mm * dm) / (n + 1)
        r = solve_ivp(lin, (math.log(x0), lm), np.array([dq / 2, dq, dp, dm], complex), args=(lam,), method="DOP853", rtol=RT, atol=1e-20)
        return r.y[:, -1]

    def cone(lam):
        out = []
        for i in range(3):
            dc, dq, dm, dp = (np.zeros(J, complex) for _ in range(4))
            (dc, dq, dm)[i][0] = 1
            gp = mul(q, p) - p + n * (p + m) / 2
            gm = m - mul(q, m) - n * (p + m) / 2
            Pd, Md = dser(p), dser(m)
            lp = 0 if MUT else lam
            for j in range(0, J):
                if j:
                    t = mul(dc, q) + mul(c, dq)
                    dc[j] = (t[j - 1] - (j - 1) * dc[j - 1]) / j
                    t = mul(dq, mul(p, p) + mul(m, m) - q) + mul(q + np.eye(J)[0] * (n - 1), 2 * mul(p, dp) + 2 * mul(m, dm) - dq)
                    dq[j] = (t[j - 1] - (j - 1) * dq[j - 1]) / j
                    # x(lam dm + (x+c) dm' + dc m') = dc gm + c(dm - dq m - q dm - n(dp+dm)/2)
                    r = mul(dc, gm) + mul(c, dm - mul(dq, m) - mul(q, dm) - n * (dp + dm) / 2) - lam * mul(X, dm) - mul(X, mul(dc, Md))
                    A = mul(X, X + c)
                    dm[j] = (r[j - 1] - mul(A, dser(dm))[j - 1]) / (j * A[0])
                def res(v):
                    dp[j] = v
                    return (mul(mul(X, X - c), dser(dp)) + lp * mul(X, dp) - mul(X, mul(dc, Pd)) - mul(dc, gp)
                            - mul(c, mul(dq, p) + mul(q, dp) - dp + n * (dp + dm) / 2))[j]
                dp[j] = -res(0.0) / (j * (1 - q[0]) + lp - (q[0] - 1 + n / 2))
            out.append([np.polyval(a[::-1], xi) for a in (dc * xc, dq, dp, dm)])
        return out

    def D(lam):
        v = [centre(lam)] + [np.array(z) for z in cone(lam)]
        v = [z / np.linalg.norm(z) if i == 0 else z for i, z in enumerate(v)]
        # the free coefficient dp_j has poles in lam where (1-q0) j + lam = q0 - 1 + n/2; multiply them out
        k2 = q[0]
        pole = np.prod([((1 - k2) * j + lam - (k2 - 1 + n / 2)) / (1 + j) for j in range(0, J)])
        return np.linalg.det(np.array(v)), pole
    return D


def count(n, N, S):
    D = det_factory(n, N, S)
    # real zeros: sign changes of Re Delta that are not poles
    ls = np.arange(0.05, 6.0, 0.06) + 0.0037
    val = []
    for l in ls:
        d, pl = D(l)
        val.append((d * np.sign(pl.real)).real)
    zs = []
    for a, b_, f0, f1 in zip(ls, ls[1:], val, val[1:]):
        if f0 * f1 < 0:
            g = lambda l: (lambda t: (t[0] * np.sign(t[1].real)).real)(D(l))
            zs.append(brentq(g, a, b_, xtol=1e-9))
    # winding with the centre vector unnormalised in phase: normalisation is by a positive factor, no phase
    pts = []
    x0, x1, h = 0.03, 6.0, 8.0
    for a, b_, k in ((complex(x0, -h), complex(x1, -h), 60), (complex(x1, -h), complex(x1, h), 120), (complex(x1, h), complex(x0, h), 60), (complex(x0, h), complex(x0, -h), 240)):
        pts += [a + (b_ - a) * i / k for i in range(k)]
    w, prev, first, mx = 0.0, None, None, 0
    vals = []
    for z in pts:
        d, pl = D(z)
        vals.append(d * pl / abs(pl))
    for i in range(len(vals)):
        dphi = np.angle(vals[(i + 1) % len(vals)] / vals[i])
        mx = max(mx, abs(dphi))
        w += dphi
    return zs, w / (2 * math.pi), mx


def horizon(n, N, S, part=1.0):
    """continue past the cone in l = ln x with u = a^-2 = (n-1)/(n-1+q) and G = ln c; a trapped surface is u -> 0"""
    s, lm, xm, xc, ser, err, x0, b = S
    c, q, p, m = ser
    xi = part * XI                                                # an error at the start grows like xi^-(about N)
    v0 = [math.log(xc * np.polyval(c[::-1], xi)), (n - 1) / (n - 1 + np.polyval(q[::-1], xi)), np.polyval(p[::-1], xi), np.polyval(m[::-1], xi)]

    def rhs(l, v):
        G, u, p, m = v
        q = (n - 1) * (1 / u - 1)
        r = math.exp(l - G)                                       # x/c
        g = n * (p + m) / 2
        return [q, -u * (p * p + m * m - q), (q * p - p + g) / (r - 1), (m - q * m - g) / (r + 1)]
    ev = lambda l, v: v[1] - 1e-4
    ev.terminal = True
    l0 = math.log(xc * (1 + xi))
    r = solve_ivp(rhs, (l0, l0 + 30), v0, method="LSODA", rtol=1e-11, atol=1e-13, events=ev, max_step=0.02)
    return math.exp(r.t[-1]) / xc, r.y[1, -1], len(r.t_events[0]) > 0


if __name__ == "__main__":
    rows = {4: "2.359224906275988 3.299012625304048 4.266021826808142", 5: "", 7: "3.824486832359757 4.735218694667017 5.681475728140030",
            12: "6.318565798020296 7.222239710507076 8.162174202896017", 16: "", 22: "11.31689644690184 12.21815187341409 13.15554240487618"}
    todo = [a for a in sys.argv[1:] if ":" in a] or ["4:0,1,2,3", "5:1,2", "7:1,2,3", "12:1,2,3", "16:1,2", "22:1,2"]
    for t in todo:
        D, js = t.split(":")
        D = float(D)
        n = D - 2
        # the part that is not analytic is (x/x_cone - 1)^(about N): match further out when N is large
        XI, KJ, RT = (0.012, 26, 1e-10) if n < 4 else (0.06, 40, 1e-11) if n < 8 else (0.2, 70, 1e-12)
        for j in map(int, js.split(",")) if js else ():
            if j == 0:
                N = (n + 1) / 2
            else:
                L = j - 1 + 1.25
                for _ in range(60):
                    k = math.sqrt(L / (L + n / 2))
                    L = j - 1 + 0.75 + 0.91026 * (1 - k * k / 2) / (k * math.sqrt(n))
                fl = math.floor(L + n / 2)
                N = float(M.root(M.arb(n), max(L + n / 2 - 0.08, fl + 1e-3), min(L + n / 2 + 0.1, fl + 1 - 1e-3)))
            S = solve(n, N)
            hz = horizon(n, N, S) if j else None
            if j and "--horizon" in sys.argv:
                h2 = horizon(n, N, S, 0.7)
                ok = hz[2] and h2[2] and abs(hz[0] / h2[0] - 1) < 1e-3
                bad += not ok
                print(f"{'ok   ' if ok else 'FAIL '} D = {D:g} row {j}: a^-2 = 1e-4 at x/x_cone = {hz[0]:.5f}, from another start {h2[0]:.5f}", flush=True)
                continue
            zs, w, mx = count(n, N, S)
            grow = [z for z in zs if abs(z - 1) > 1e-3]
            ok = len(grow) == j and abs(w - (j + 1)) < 0.02 and any(abs(z - 1) < 1e-4 for z in zs)
            bad += not ok
            print(("ok    " if ok else "FAIL  ") + f"D = {D:g} row {j}: N = {N:.6f}, cone residue {S[5]:.1e}, growing rates {[round(z, 5) for z in grow]}, "
                  f"gauge {[round(z, 6) for z in zs if abs(z - 1) <= 1e-3]}, winding {w:.3f} (largest step {mx:.2f})" +
                  ("" if hz is None else f"; a^2 {'blows up' if hz[2] else 'stays finite'} at x/x_cone = {hz[0]:.4f}"), flush=True)
    print(f"{bad} failures")
    sys.exit(1 if bad else 0)
