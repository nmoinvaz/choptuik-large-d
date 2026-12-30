#!/usr/bin/env python3
"""The stored background of cone_match.py, rebuilt from the state's raw unknowns with code of its own.

A state npz holds, at N/2 = M equally spaced tau of half a period: the centre data p1, c0, the four fields p, m, a, c at
the interior nodes, the light-cone data m, a at x = 1, and the period Delta.  p and m change sign after half a period,
a and c do not.  With x = r / (-t), tau = -ln(-t), n = D - 2 and the light cone at x = c = 1 the equations are

    (x - c) p_x = -p_tau + c_x p - c p / x + n c (p + m) / (2 x)
    (x + c) m_x = -m_tau - c_x m + c m / x - n c (p + m) / (2 x)
    a_x = a [(p^2 + m^2) + (n - 1)(1 - a^2)] / (2 x),      c_x = c (n - 1)(a^2 - 1) / x.

The fields come from a power series in x at the centre, a power series in u = 1 - x at the light cone, and RK4 in x from
the stored node between them.  Scalar field, sqrt(2 n) included:  phi_x = g (p + m) / (2 x),
(d_tau + x d_x) phi = g c (p - m) / (2 x).  All arrays carry one full period, 2 M points.
"""
import json

import numpy as np


def mul(A, B, k, lo=0):
    """order k of the product of two series held as arrays (order, tau)"""
    return np.sum(A[lo:k + 1] * B[k - lo::-1], axis=0) if k >= lo else np.zeros(A.shape[1], A.dtype)


class Background:
    def __init__(s, path, kc=24, ku=160, h=5e-4):
        d = np.load(path)
        meta = json.loads(str(d["meta"]))
        z = d["zh"]
        s.path, s.D, s.M, s.nodes = path, float(meta["D"]), int(meta["M"]), [float(v) for v in meta["nodes"]]
        s.n, s.h = s.D - 2.0, h
        H, K = s.M, len(s.nodes)
        assert len(z) == 48 * H + 1 if K == 11 else len(z) == 2 * H + 4 * H * K + 2 * H + 1, "unexpected state layout"
        odd = lambda v: np.concatenate([v, -v])
        even = lambda v: np.concatenate([v, v])
        p1, c0 = odd(z[:H]), even(z[H:2 * H])
        o = 2 * H
        s.states = []
        for _ in range(K):
            s.states.append(np.stack([odd(z[o:o + H]), odd(z[o + H:o + 2 * H]), even(z[o + 2 * H:o + 3 * H]), even(z[o + 3 * H:o + 4 * H])]))
            o += 4 * H
        mS, aS = odd(z[o:o + H]), even(z[o + H:o + 2 * H])
        s.Delta = float(z[-1])
        s.om = 2 * np.pi / s.Delta
        s.Nt = 2 * H
        k = np.fft.fftfreq(s.Nt, 1.0 / s.Nt)
        k[H] = 0
        s.ik = 1j * s.om * k
        F = np.exp(2j * np.pi * np.outer(np.arange(s.Nt), k) / s.Nt)
        s.Dm = ((F * (1j * s.om * k)) @ F.conj().T).real / s.Nt      # d/dtau as a matrix
        s.centre = s._centre(p1, c0, kc)
        s.cone = s._cone(mS, aS, ku)

    def dt(s, f):
        r = np.fft.ifft(np.fft.fft(f, axis=-1) * s.ik, axis=-1)
        return r if np.iscomplexobj(f) else r.real

    # ---------------------------------------------------------------- series at x = 0
    def _centre(s, p1, c0, K):
        n, Nt = s.n, s.Nt
        P, M, A, C = (np.zeros((K + 1, Nt)) for _ in range(4))
        A[0] = 1
        C[0] = c0
        P[1], M[1] = p1, -p1
        for k in range(2, K + 1):
            Q = np.stack([mul(P, P, j) + mul(M, M, j) - (n - 1) * mul(A, A, j) for j in range(k + 1)])
            Q[0] += n - 1                                            # Q = p^2 + m^2 + (n - 1)(1 - a^2), a_k still zero
            A[k] = mul(A, Q, k) / 2 / (k + n - 1)                    # k a_k = (a Q)_k / 2, a_k sits in it as -(n - 1) a_k
            A2m1 = np.stack([mul(A, A, j) for j in range(k + 1)])
            A2m1[0] -= 1
            C[k] = (n - 1) * mul(C, A2m1, k) / k
            # x (x - c) p_x = -x p_tau + c p F + (n/2) c m,  x (x + c) m_x = -x m_tau - c G m - (n/2) c p
            F = (n - 1) * A2m1[:k + 1].copy()
            F[0] += n / 2 - 1
            cF = np.stack([mul(C[:k + 1], F, j) for j in range(k + 1)])
            G = (n - 1) * A2m1[:k + 1].copy()
            G[0] += n / 2 - 1
            cG = np.stack([mul(C[:k + 1], G, j) for j in range(k + 1)])
            W = -C[:k + 1].copy()                                    # x - c
            W[1] += 1
            Z = C[:k + 1].copy()                                     # x + c
            Z[1] += 1
            xp = np.arange(k + 1)[:, None] * P[:k + 1]
            xm = np.arange(k + 1)[:, None] * M[:k + 1]
            # the known parts, P[k] = M[k] = 0 so far
            rp = mul(W, xp, k) + s.dt(P[k - 1]) - mul(cF, P, k) - n / 2 * mul(C, M, k)
            rm = mul(Z, xm, k) + s.dt(M[k - 1]) + mul(cG, M, k) + n / 2 * mul(C, P, k)
            c = C[0]
            m11, m12 = -c * k - c * (n / 2 - 1), -c * n / 2
            m21, m22 = c * n / 2, c * k + c * (n / 2 - 1)
            det = m11 * m22 - m12 * m21
            P[k] = (-rp * m22 + rm * m12) / det
            M[k] = (-rm * m11 + rp * m21) / det
        return P, M, A, C

    # ---------------------------------------------------------------- series at x = 1, u = 1 - x
    def _cone(s, m0, a0, K):
        n, Nt = s.n, s.Nt
        P, M, A, C = (np.zeros((K + 2, Nt)) for _ in range(4))
        M[0], A[0], C[0] = m0, a0, 1
        for k in range(K + 1):
            A2 = np.stack([mul(A, A, j) for j in range(k + 1)])
            A2m1 = A2.copy()
            A2m1[0] -= 1
            C[k + 1] = (k * C[k] - (n - 1) * mul(C, A2m1, k)) / (k + 1)
            # x (x - c) p_x = -x p_tau + c p F + (n/2) c m
            F = (n - 1) * A2m1.copy()
            F[0] += n / 2 - 1
            cF = np.stack([mul(C, F, j) for j in range(k + 1)])
            W = -C[:k + 2].copy()                                    # x - c = -u - (c - 1)
            W[0] += 1
            W[1] -= 1
            W[0] = 0
            sp = np.stack([-(j + 1) * P[j + 1] + j * P[j] for j in range(k)]) if k else np.zeros((0, Nt))   # s = x p_x = -(1 - u) p_u; P[k] is still 0
            lhs = sum((W[j] * sp[k - j] for j in range(1, k + 1)), np.zeros(Nt))
            # -x p_tau at order k is -(p_tau)_k + (p_tau)_{k-1}; the (p_tau)_k stays on the left with p_k
            rhs = (s.dt(P[k - 1]) if k else 0.0) + mul(cF, P, k) + n / 2 * mul(C, M, k) - lhs
            F0 = (n - 1) * (a0 * a0 - 1) + n / 2 - 1
            P[k] = np.linalg.solve(s.Dm + np.diag(-W[1] * k - F0), rhs)
            if k == K:
                break
            Q = np.stack([mul(P, P, j) + mul(M, M, j) - (n - 1) * A2[j] for j in range(k + 1)])
            Q[0] += n - 1
            A[k + 1] = (k * A[k] - mul(A, Q, k) / 2) / (k + 1)
            # x (x + c) m_x = -x m_tau - c G m - (n/2) c p,  x = 1 - u
            A2m1[0] = A2[0] - 1
            G = (n - 1) * A2m1.copy()
            G[0] += n / 2 - 1
            cG = np.stack([mul(C, G, j) for j in range(k + 1)])
            Z = C[:k + 2].copy()                                     # x + c
            Z[0] += 1
            Z[1] -= 1
            sm = np.stack([-(j + 1) * M[j + 1] + j * M[j] for j in range(k + 1)])     # M[k + 1] is still 0
            lhs = sum(Z[j] * sm[k - j] for j in range(k + 1))
            rhs = -s.dt(M[k]) + (s.dt(M[k - 1]) if k else 0.0) - mul(cG, M, k) - n / 2 * mul(C, P, k)
            M[k + 1] = (rhs - lhs) / (-(k + 1) * Z[0])
        return P[:K + 1], M[:K + 1], A[:K + 1], C[:K + 1]

    # ---------------------------------------------------------------- evaluation
    @staticmethod
    def series(S, x, der=0):
        """S (order, tau) and its x derivative at the scalar x (real or complex)"""
        k = np.arange(len(S))
        if der == 0:
            return (x ** k) @ S
        return (k[1:] * x ** (k[1:] - 1)) @ S[1:]

    def rhs(s, x, y):
        p, m, a, c = y
        n = s.n
        a2 = a * a
        cx = c * (n - 1) * (a2 - 1) / x
        ax = a * (p * p + m * m + (n - 1) * (1 - a2)) / (2 * x)
        pc = n * c * (p + m) / (2 * x)
        px = (-s.dt(p) + cx * p - c * p / x + pc) / (x - c)
        mx = (-s.dt(m) - cx * m + c * m / x - pc) / (x + c)
        return np.stack([px, mx, ax, cx])

    def at_points(s, xs):
        """{x: (4, Nt) fields} at the increasing real points xs between the two series regions, RK4 from the node below"""
        out, node, x, y = {}, -1, None, None
        for t in xs:
            j = max(i for i, v in enumerate(s.nodes) if v <= t + 1e-14)
            if j != node:
                node, x, y = j, s.nodes[j], s.states[j].copy()
            steps = int(np.ceil((t - x) / s.h - 1e-9))
            if steps > 0:
                h = (t - x) / steps
                for _ in range(steps):
                    k1 = s.rhs(x, y)
                    k2 = s.rhs(x + h / 2, y + h / 2 * k1)
                    k3 = s.rhs(x + h / 2, y + h / 2 * k2)
                    k4 = s.rhs(x + h, y + h * k3)
                    y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
                    x += h
            x = t
            out[t] = y.copy()
        return out

    XC, UC = 0.0101, 0.3000001

    def fields(s, xs):
        """{x: (values, x derivatives)}, each (4, Nt), for increasing real xs in (0, 1) or one complex point near 1"""
        out, mid = {}, []
        for x in xs:
            if np.iscomplexobj(x) or 1 - x <= s.UC:
                u = 1 - x
                v = np.stack([s.series(S, u) for S in s.cone])
                out[x] = (v, -np.stack([s.series(S, u, 1) for S in s.cone]))
            elif x <= s.XC:
                out[x] = (np.stack([s.series(S, x) for S in s.centre]), np.stack([s.series(S, x, 1) for S in s.centre]))
            else:
                mid.append(x)
        for x, y in s.at_points(mid).items():
            out[x] = (y, s.rhs(x, y))
        return out

    def derivatives(s, x, v, vx):
        """the background quantities of the perturbation equations at x, the factors e^tau removed:
        f_ij = d_t^i d_r^j of al = a c, a and phi"""
        n = s.n
        p, m, a, c = v
        px, mx, ax, cx = vx
        dt = s.dt
        Q = p * p + m * m + (n - 1) * (1 - a * a)
        Qx = 2 * p * px + 2 * m * mx - 2 * (n - 1) * a * ax
        axx = ax * Q / (2 * x) + a * Qx / (2 * x) - a * Q / (2 * x * x)
        cxx = (n - 1) * (cx * (a * a - 1) / x + c * 2 * a * ax / x - c * (a * a - 1) / (x * x))
        out = {}
        for name, f, fx, fxx in (("al", a * c, ax * c + a * cx, axx * c + 2 * ax * cx + a * cxx), ("a", a, ax, axx)):
            ft = dt(f) + x * fx
            ftx = dt(fx) + fx + x * fxx
            out[name] = {(0, 0): f, (1, 0): ft, (0, 1): fx, (2, 0): ft + dt(ft) + x * ftx, (1, 1): ftx, (0, 2): fxx}
        g = np.sqrt(2 * n)
        pr = g * (p + m) / (2 * x)                                   # phi_x
        prx = g * (px + mx) / (2 * x) - pr / x
        pt = g * c * (p - m) / (2 * x)                               # (d_tau + x d_x) phi
        ptx = g * (cx * (p - m) + c * (px - mx)) / (2 * x) - pt / x
        out["ph"] = {(1, 0): pt, (0, 1): pr, (2, 0): pt + dt(pt) + x * ptx, (1, 1): ptx, (0, 2): prx}
        return out

    def check(s, xs=(0.005, 0.03, 0.2, 0.45, 0.65, 0.72, 0.85, 0.99)):
        """two relations the reconstruction does not use: (d_tau + x d_x) a = a c (p^2 - m^2) / (2 x), and the two ways
        to phi_tr agree; max over xs of residual / size"""
        worst = [0.0, 0.0]
        for x, (v, vx) in s.fields(list(xs)).items():
            p, m, a, c = v
            d = s.derivatives(x, v, vx)
            lhs, rhs = d["a"][(1, 0)], a * c * (p * p - m * m) / (2 * x)
            worst[0] = max(worst[0], float(np.abs(lhs - rhs).max() / max(np.abs(rhs).max(), 1e-30)))
            pr = d["ph"][(0, 1)]
            other = pr + s.dt(pr) + x * d["ph"][(0, 2)]
            worst[1] = max(worst[1], float(np.abs(other - d["ph"][(1, 1)]).max() / max(np.abs(other).max(), 1e-30)))
        return worst


if __name__ == "__main__":
    import sys
    for f in sys.argv[1:]:
        bg = Background(f)
        w = bg.check()
        print(f"{f.split('/')[-1]}: D {bg.D} M {bg.M} Delta {bg.Delta:.12f}  momentum constraint {w[0]:.1e}  phi_tr {w[1]:.1e}")
