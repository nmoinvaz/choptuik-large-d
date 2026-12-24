#!/usr/bin/env python3
"""conv_v.py: the convergent center series of conv.py in the variable v = u/(u + a), for low D (#361).

The nearest singularities of the solution in u = x^2/n lie off the real axis (about 127 degrees from it). v = u/(u + a) maps the real path
0 <= u < infinity onto 0 <= v < 1 and, for a = -2 Re(u_*), those singularities onto |v| = 1, so the light cone is always inside.
With y = xi Y, sigma = u Z, eta = u E, delta = u d/du = v (1 - v) d/dv, e = 1/n, e1 = e/(1 - e):
    (1 + 2 delta + w d_theta) Y = c (Z + e [(1 + 2 delta) Z + u E Z]),    (2 + 2 delta + w d_theta) Z = c [2 (1 - v)^2 Y_v / a + E Y],
    E + 2 e1 (1 + delta) E = Q/2 + e1 u E (Q/2 - E),   Q = Y^2 + e u Z^2,    2 (1 - v)^2 c_v = a c E,    c(0) = 1.
Unknowns: the coefficients of Y and Z in v^j, j <= J, odd harmonics to M, and w; rows j = 0..J of the two equations, closed by Y_(J+1) = 0.

    conv_v.py go STATE M:J:A:D,... [--from=conv] --out=PREFIX     continue a state (of this program, or of conv.py) through (M, J, a, D)
    conv_v.py check [--mutate=quasi|jac]     the exact Jacobian, conv.py at the same truncation, and a stored full solve; exit 1 when one fails"""
import sys
import time

import numpy as np

from conv import DIRECT, W0, ZEROS, Conv


class ConvV:
    def __init__(s, M, J, a, e, r=1.0, mutate=None):
        s.mutate = mutate; s.M, s.J, s.a, s.e, s.r, s.L = M, J, a, e, r, M + 1; s.mu = np.arange(-s.L, s.L + 1); s.o, s.v = np.where(s.mu % 2 == 1)[0], np.where(s.mu % 2 == 0)[0]
        s.p = np.where(s.mu[s.o] > 0)[0]; s.q = len(s.o) - 1 - s.p; s.K = len(s.p); s.n = 4 * s.K * (J + 1)
        k = s.mu[:, None] - s.mu[None, :]; s.idx = np.where(np.abs(k) <= s.L, k + s.L, 2 * s.L + 1)

    def unpack(s, x):
        z = x[:s.n].reshape(2, s.J + 1, s.K, 2); A = np.zeros((2, s.J + 1, 2 * s.L + 2), complex)
        A[:, :, s.o[s.p]] = z[..., 0] + 1j * z[..., 1]; A[:, :, s.o[s.q]] = z[..., 0] - 1j * z[..., 1]
        return A[0], A[1], x[s.n]

    def pack(s, Y, Z, w):
        x = np.empty(s.n + 1); h = np.stack([Y, Z]); x[:s.n:2], x[1:s.n:2], x[s.n] = h.real.ravel(), h.imag.ravel(), w
        return x

    def res(s, x, tangent=False):
        Y, Z, w = s.unpack(x); J, a, e, o, v, T = s.J, s.a, s.e, s.o, s.v, tangent; e1 = e / (1 - e); N = 2 * s.L + 2; n = s.n + 1
        def seed(part):
            d = np.zeros((J + 1, len(o), n), complex)
            for j in range(J + 1):
                c = 2 * ((part * (J + 1) + j) * s.K + np.arange(s.K)); d[j, s.p, c] = d[j, s.q, c] = 1; d[j, s.p, c + 1] = 1j; d[j, s.q, c + 1] = -1j
            return d
        val = lambda: np.zeros((J + 1, N), complex); tan = lambda rows: np.zeros((J + 1, len(rows), n), complex) if T else None
        dY, dZ = (seed(0), seed(1)) if T else (None, None)

        def mul(A, dA, ca, B, dB, cb, rows, k, l0=0, l1=None):     # coefficient k of A B, A_l B_(k - l), l0 <= l < l1
            la = np.arange(l0, k + 1 if l1 is None else l1); lb = k - la; tb = B[lb][:, s.idx[np.ix_(rows, ca)]]; out = np.einsum("lrc,lc->r", tb, A[la][:, ca]); d = None
            if T:
                ta = A[la][:, s.idx[np.ix_(rows, cb)]][::-1]; m = len(la)
                d = tb.transpose(1, 0, 2).reshape(len(rows), -1) @ dA[la[0]:la[0] + m].reshape(-1, n) + ta.transpose(1, 0, 2).reshape(len(rows), -1) @ dB[lb[-1]:lb[-1] + m].reshape(-1, n)
            return out, d
        def put(F, dF, k, rows, z, d):
            F[k, rows] = z
            if T: dF[k] = d
        def up(F, dF):                                              # u F = a (v + v^2 + ...) F
            g = np.zeros_like(F); g[1:] = a * np.cumsum(F, 0)[:-1]; d = None
            if T: d = np.zeros_like(dF); d[1:] = a * np.cumsum(dF, 0)[:-1]
            return g, d
        full = lambda f, rows, c=None: tuple(np.array(q) for q in zip(*f)) if T else (np.array([q[0] for q in f]), None)
        ZZ, dZZ = val(), tan(v)
        if e:
            for k in range(J + 1): put(ZZ, dZZ, k, v, *mul(Z, dZ, o, Z, dZ, o, v, k))
        uZZ, duZZ = up(ZZ, dZZ); Q, dQ, E, dE, uE, duE, X, dX, c, dc = val(), tan(v), val(), tan(v), val(), tan(v), val(), tan(v), val(), tan(v); c[0, s.L] = 1
        cum, dcum = np.zeros(N, complex), np.zeros((len(v), n), complex) if T else None
        for k in range(J + 1):
            q, dq = mul(Y, dY, o, Y, dY, o, v, k); q = (q + e * uZZ[k, v]) / 2; dq = (dq + e * duZZ[k]) / 2 if T else None; put(Q, dQ, k, v, q, dq)     # Q/2
            uE[k] = a * cum
            if T: duE[k] = a * dcum
            h, dh = q, dq
            if e:
                if k: g, dg = mul(uE, duE, v, X, dX, v, v, k, 1); h = h + e1 * g; dh = dh + e1 * dg if T else None      # uE_0 = 0; X = Q/2 - E below k
                if k: h = h + 2 * e1 * (k - 1) * E[k - 1, v]; dh = dh + 2 * e1 * (k - 1) * dE[k - 1] if T else None
            f = 1 / (1 + 2 * e1 * (1 + k)); put(E, dE, k, v, h * f, dh * f if T else None); put(X, dX, k, v, q - h * f, dq - dh * f if T else None); cum = cum + E[k]
            if T: dcum = dcum + dE[k]
            if k < J:                                               # 2 [(k+1) c_(k+1) - 2 k c_k + (k-1) c_(k-1)] = a (c E)_k
                g, dg = mul(c, dc, v, E, dE, v, v, k); g = a * g / 2 + 2 * k * c[k, v]; dg = a * dg / 2 + 2 * k * dc[k] if T else None
                if k > 1: g = g - (k - 1) * c[k - 1, v]; dg = dg - (k - 1) * dc[k - 1] if T else None
                put(c, dc, k + 1, v, g / (k + 1), dg / (k + 1) if T else None)
        W, dW, B, dB = val(), tan(o), val(), tan(o); jj = np.arange(J + 1)
        for k in range(J + 1):                                      # W = Z + e [(1 + 2 delta) Z + u E Z],  B = 2 (1 - v)^2 Y_v / a + E Y
            z = Z[k, o] * (1 + e * (1 + 2 * k)); d = dZ[k] * (1 + e * (1 + 2 * k)) if T else None
            if e and k: g, dg = mul(uE, duE, v, Z, dZ, o, o, k, 1); q = s.mutate != "quasi"; z = z + e * (g * q - 2 * (k - 1) * Z[k - 1, o]); d = d + e * (dg * q - 2 * (k - 1) * dZ[k - 1]) if T else None
            put(W, dW, k, o, z, d); g, dg = mul(E, dE, v, Y, dY, o, o, k); z = g - 4 * k / a * Y[k, o]; d = dg - 4 * k / a * dY[k] if T else None
            if k < J: z = z + 2 * (k + 1) / a * Y[k + 1, o]; d = d + 2 * (k + 1) / a * dY[k + 1] if T else None
            if k > 1: z = z + 2 * (k - 1) / a * Y[k - 1, o]; d = d + 2 * (k - 1) / a * dY[k - 1] if T else None
            put(B, dB, k, o, z, d)
        R = np.zeros((2, J + 1, s.K), complex); Jm = np.zeros((n, n)) if T else None; m = o[s.p]; im = 1j * s.mu[m]
        for k in range(J + 1):
            for part, (A, dA, F, dF) in enumerate(((Y, dY, W, dW), (Z, dZ, B, dB))):
                g, dg = mul(c, dc, v, F, dF, o, o, k); la = part + 1 + 2 * k + im * w; z = la * A[k, m] - g[s.p]
                if k: z = z - 2 * (k - 1) * A[k - 1, m]
                R[part, k] = z / la
                if T:
                    d = la[:, None] * dA[k, s.p] - dg[s.p]; d[:, -1] += im * A[k, m]
                    if k: d = d - 2 * (k - 1) * dA[k - 1, s.p]
                    d = d / la[:, None]; d[:, -1] -= R[part, k] * im / la; i = 2 * ((part * (J + 1) + k) * s.K + np.arange(s.K)); Jm[i], Jm[i + 1] = d.real, d.imag
        f = s.pack(R[0], R[1], Y[0, s.L + 1].real)
        if not T: return f
        Jm[s.n, 0] = 0 if s.mutate == "jac" else 1
        return f, Jm

    def lift(s, t, x):
        """the state x of t (this class) re-expanded in this a, J, M"""
        Y, Z, w = t.unpack(x); q = min(s.K, t.K); out = []
        for F in (Y, Z):
            P = np.zeros((s.J + 1, s.K), complex); P[:, :q] = revar(F[:, t.o[t.p]][:, :q], t.a, s.a, s.J); out.append(P)
        return s.pack(out[0], out[1], w)

    newton = None

    def report(s, x):
        Y, Z, w = s.unpack(x); m = np.maximum(np.abs(Y).max(1), 1e-300); h = s.J - 1; k = s.J // 2
        return dict(A=abs(Y[0, s.L + 1]), w=w / W0, Delta=2 * np.pi / w, radius=(m[k] / m[h]) ** (1 / (h - k)), tail_j=m[h] / m[0], tail_mu=np.abs(Y[:, s.o[s.p][-1]]).max() / m.max())


def revar(F, a, b, J):
    """a series in v = u/(u + a) (a = inf: in u) as a series in u/(u + b) up to power J"""
    out = np.zeros((J + 1, F.shape[1]), complex); p = np.zeros(J + 1); p[0] = 1      # powers of the old variable as series in the new: v_a = b t/(a + (b - a) t), u = b t/(1 - t)
    g = np.array([0.0] + ([b] * J if np.isinf(a) else [b / a * ((a - b) / a) ** i for i in range(J)]))[:J + 1]
    for j in range(min(len(F), J + 1)):
        out += np.outer(p, F[j]); p = np.convolve(p, g)[:J + 1]
    return out


def from_conv(s, t, x):
    """a state of conv.py (series in u, scaled by rho^j) in this variable"""
    D, w = t.unpack(x); f, S = t.series_S(x); q = min(s.K, t.K); sc = t.rho ** -np.arange(t.J + 1.0); c = t.o[t.p][:q]; out = []
    for F in (D[:-1][:, c] * sc[:, None], S[:t.J + 1][:, c] * sc[:, None]): P = np.zeros((s.J + 1, s.K), complex); P[:, :q] = revar(F, np.inf, s.a, s.J); out.append(P)
    return s.pack(out[0], out[1], w)


def newton(s, x, it=14, show=False):
    f, Jm = s.res(x, True); f0 = np.linalg.norm(f)
    for k in range(it):
        d = np.linalg.solve(Jm, -f); lam = 1.0
        while True:
            y = x + lam * d; g = np.linalg.norm(s.res(y))
            if g < (1 - 0.1 * lam) * f0 or lam < 1e-3: break
            lam /= 2
        step = np.abs(d[-1]); floor = step < 1e-10
        if show: print(f"    it {k}: |R| {g:.1e}  step {np.abs(d).max():.1e}, in omega {step:.1e}  damping {lam:.2g}", flush=True)
        if g < f0 or floor: x, f0 = y, g
        if floor or lam < 1e-3: break
        f, Jm = s.res(x, True)
    return x, f0, step


def first(D, M, J, a, mutate=None):
    """the first solution at D from the stored M = 3 zero: conv.py at D = infinity, then this program at D 100 and D; also conv.py's state at D 100"""
    s = Conv(3, 30, 0.06); _, A, w, H = ZEROS["first"]; x = s.newton(s.forward(A, w * W0, H))[0]
    for m, j, rho, e in ((9, 32, 0.05, 0.0), (9, 44, 0.045, 1 / 98), (13, 44, 0.045, 1 / 98)): t = Conv(m, j, rho, e); x = t.newton(t.lift(s, x))[0]; s = t
    u = 2 * np.pi / x[s.n]; q = ConvV(13, 44, a, 1 / 98, mutate=mutate); y = newton(q, from_conv(q, s, x))[0]; at100 = 2 * np.pi / y[q.n]
    for m, j, d in ((9, 50, 60), (M, J, D)): t = ConvV(m, j, a, 1 / (d - 2), mutate=mutate); y, r, st = newton(t, t.lift(q, y)); q = t
    return q, y, r, u, at100


AT46 = (46.001135, 1.8580687456603628)                                   # hp/data/delta_all.csv


def check(mutate):
    bad = 0; rng = np.random.default_rng(2); s = ConvV(5, 6, 0.09, 0.02, mutate=mutate if mutate == "jac" else None); x = np.concatenate([rng.normal(size=s.n) * 0.3, [3.8]]); f, Jm = s.res(x, True); h = 1e-5
    num = np.array([(s.res(x + h * v) - s.res(x - h * v)) / (2 * h) for v in np.eye(s.n + 1)]).T; d = np.abs(num - Jm).max(); ok = d < 1e-6; bad += not ok
    print(("ok  " if ok else "FAIL"), f"Jacobian: largest difference from central differences {d:.1e}")
    q, y, r, u, at100 = first(AT46[0], 13, 60, 0.09, mutate if mutate == "quasi" else None); ok = abs(at100 - u) < 1e-8; bad += not ok
    print(("ok  " if ok else "FAIL"), f"D 100, 13 harmonics: Delta {at100:.12f}, minus conv.py's {at100 - u:+.1e} (they cut the products differently; minus the direct solve {at100 - float(DIRECT['100']):+.1e})")
    d = 2 * np.pi / y[q.n] - AT46[1]; ok = r < 1e-9 and abs(d) < 2e-8; bad += not ok; print(("ok  " if ok else "FAIL"), f"D {AT46[0]}, 13 harmonics: |R| {r:.0e}, Delta minus the stored solve {d:+.1e}")
    return bad


if __name__ == "__main__":
    import conv
    if sys.argv[1] == "check": bad = check(dict(v[2:].split("=", 1) for v in sys.argv[2:]).get("mutate")); print("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); s = None
    for v in a[2].split(","):
        M, J, A, D = v.split(":"); t = ConvV(int(M), int(J), float(A), 0.0 if D == "inf" else 1 / (float(D) - 2))
        if s is None and kw.get("from") == "conv": q, z = conv.load(a[1]); x = from_conv(t, q, z)
        elif s is None: z = np.load(a[1]); q = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); x = t.lift(q, z["x"])
        else: x = t.lift(s, x)
        s = t; t0 = time.time(); r0 = np.linalg.norm(s.res(x)); x, r, st = newton(s, x, show="show" in kw); q = s.report(x)
        print(f"D {D} M {M} J {J} a {A}: |R| {r0:.0e} -> {r:.0e} step {st:.0e}  Delta {q['Delta']:.12f}  A {q['A']:.9f}  radius in v {q['radius']:.3f}  tails {q['tail_j']:.0e} {q['tail_mu']:.0e}  {time.time()-t0:.0f} s", flush=True)
        if r > 1e-7: sys.exit(1)
        np.savez(f"{kw['out']}_{M}_{J}_{D}.npz", M=s.M, J=s.J, a=s.a, e=s.e, x=x)
