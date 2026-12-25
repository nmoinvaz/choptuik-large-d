#!/usr/bin/env python3
"""conv_fast.py: conv_v.py's residual and exact Jacobian, the Jacobian several times faster at J of 100 and above (#1326).

The same equations and truncation. The tangents are held with the unknowns of one power of v side by side, so coefficient k depends on the first k + 2 blocks of
columns only, and the products skip the zeros; the tangents of Y and Z themselves are one block each.

    conv_fast.py weak2 ARGS                            weak2.py with this Jacobian
    conv_fast.py check [STATE.npz] [--mutate=clip]     the residual and Jacobian against conv_v.py's, at a random state and at STATE; exit 1 when they differ.
        --mutate=clip: the products drop the newest block of columns, so the check must fail"""
import sys
import time

import numpy as np

from conv_v import ConvV


class ConvF(ConvV):
    clip = 0

    def res(s, x, tangent=False):
        if not tangent: return ConvV.res(s, x)
        Y, Z, w = s.unpack(x); J, a, e, o, v, K = s.J, s.a, s.e, s.o, s.v, s.K; e1 = e / (1 - e); N = 2 * s.L + 2; B4 = 4 * K; n = B4 * (J + 1) + 1
        seeds = []
        for part in (0, 1):
            S = np.zeros((len(o), B4), complex); c = 2 * (part * K + np.arange(K)); S[s.p, c] = S[s.q, c] = 1; S[s.p, c + 1] = 1j; S[s.q, c + 1] = -1j; seeds.append(S)
        cols = lambda k: min(B4 * (k + 2), n - 1) - s.clip * 2 * B4          # columns that coefficient k can depend on: B_k holds Y_(k+1)
        val = lambda: np.zeros((J + 1, N), complex); tan = lambda rows: np.zeros((J + 1, len(rows), n), complex)
        dY, dZ = seeds

        def full(S, k):                                                           # a seed tangent written out
            d = np.zeros((len(o), n), complex); d[:, B4 * k:B4 * (k + 1)] = S; return d

        def part_of(d, T, dT, l0, m, top):
            """d += sum over i < m of T[i] . dT[l0 + i] (dT a seed block or a dense tangent); T (m, rows, c)"""
            if dT.ndim == 2:
                d[:, B4 * l0:B4 * (l0 + m)] += (T @ dT).transpose(1, 0, 2).reshape(len(d), -1); return
            for i0 in range(0, m, 12):
                i1 = min(i0 + 12, m); c = cols(l0 + i1 - 1)
                if c > 0: d[:, :c] += T[i0:i1].transpose(1, 0, 2).reshape(len(d), -1) @ dT[l0 + i0:l0 + i1, :, :c].reshape(-1, c)

        def mul(A, dA, ca, B, dB, cb, rows, k, l0=0, l1=None):
            la = np.arange(l0, k + 1 if l1 is None else l1); lb = k - la; m = len(la); tb = B[lb][:, s.idx[np.ix_(rows, ca)]]; out = np.einsum("lrc,lc->r", tb, A[la][:, ca])
            d = np.zeros((len(rows), n), complex); ta = A[la][:, s.idx[np.ix_(rows, cb)]][::-1]
            part_of(d, tb, dA, int(la[0]), m, k); part_of(d, ta, dB, int(lb[-1]), m, k)
            return out, d

        def put(F, dF, k, rows, z, d): F[k, rows] = z; dF[k] = d
        ZZ, dZZ = val(), tan(v)
        if e:
            for k in range(J + 1): put(ZZ, dZZ, k, v, *mul(Z, dZ, o, Z, dZ, o, v, k))
        uZZ, duZZ = np.zeros_like(ZZ), np.zeros_like(dZZ); uZZ[1:] = a * np.cumsum(ZZ, 0)[:-1]; duZZ[1:] = a * np.cumsum(dZZ, 0)[:-1]
        Q, dQ, E, dE, uE, duE, X, dX, c, dc = val(), tan(v), val(), tan(v), val(), tan(v), val(), tan(v), val(), tan(v); c[0, s.L] = 1
        cum, dcum = np.zeros(N, complex), np.zeros((len(v), n), complex)
        for k in range(J + 1):
            q, dq = mul(Y, dY, o, Y, dY, o, v, k); q = (q + e * uZZ[k, v]) / 2; dq = (dq + e * duZZ[k]) / 2; put(Q, dQ, k, v, q, dq)
            uE[k] = a * cum; duE[k] = a * dcum
            h, dh = q, dq
            if e:
                if k: g, dg = mul(uE, duE, v, X, dX, v, v, k, 1); h = h + e1 * g; dh = dh + e1 * dg; h = h + 2 * e1 * (k - 1) * E[k - 1, v]; dh = dh + 2 * e1 * (k - 1) * dE[k - 1]
            f = 1 / (1 + 2 * e1 * (1 + k)); put(E, dE, k, v, h * f, dh * f); put(X, dX, k, v, q - h * f, dq - dh * f); cum = cum + E[k]; dcum = dcum + dE[k]
            if k < J:
                g, dg = mul(c, dc, v, E, dE, v, v, k); g = a * g / 2 + 2 * k * c[k, v]; dg = a * dg / 2 + 2 * k * dc[k]
                if k > 1: g = g - (k - 1) * c[k - 1, v]; dg = dg - (k - 1) * dc[k - 1]
                put(c, dc, k + 1, v, g / (k + 1), dg / (k + 1))
        W, dW, Bv, dB = val(), tan(o), val(), tan(o)
        for k in range(J + 1):
            z = Z[k, o] * (1 + e * (1 + 2 * k)); d = full(seeds[1], k) * (1 + e * (1 + 2 * k))
            if e and k:
                g, dg = mul(uE, duE, v, Z, dZ, o, o, k, 1); z = z + e * (g - 2 * (k - 1) * Z[k - 1, o]); d = d + e * (dg - 2 * (k - 1) * full(seeds[1], k - 1))
            put(W, dW, k, o, z, d); g, dg = mul(E, dE, v, Y, dY, o, o, k); z = g - 4 * k / a * Y[k, o]; d = dg - 4 * k / a * full(seeds[0], k)
            if k < J: z = z + 2 * (k + 1) / a * Y[k + 1, o]; d = d + 2 * (k + 1) / a * full(seeds[0], k + 1)
            if k > 1: z = z + 2 * (k - 1) / a * Y[k - 1, o]; d = d + 2 * (k - 1) / a * full(seeds[0], k - 1)
            put(Bv, dB, k, o, z, d)
        R = np.zeros((2, J + 1, K), complex); Jm = np.zeros((n, n)); m = o[s.p]; im = 1j * s.mu[m]
        # column of the block order -> column of conv_v.py's order
        perm = np.empty(n, int); perm[-1] = n - 1; j, part, i = np.meshgrid(np.arange(J + 1), np.arange(2), np.arange(2 * K), indexing="ij"); perm[:-1] = (2 * K * (part * (J + 1) + j) + i).ravel()
        for k in range(J + 1):
            for part, (A, F, dF) in enumerate(((Y, W, dW), (Z, Bv, dB))):
                g, dg = mul(c, dc, v, F, dF, o, o, k); la = part + 1 + 2 * k + im * w; z = la * A[k, m] - g[s.p]
                if k: z = z - 2 * (k - 1) * A[k - 1, m]
                R[part, k] = z / la
                d = la[:, None] * full(seeds[part], k)[s.p] - dg[s.p]; d[:, -1] += im * A[k, m]
                if k: d = d - 2 * (k - 1) * full(seeds[part], k - 1)[s.p]
                d = d / la[:, None]; d[:, -1] -= R[part, k] * im / la; i = 2 * ((part * (J + 1) + k) * K + np.arange(K))
                row = np.empty_like(d); row[:, perm] = d; Jm[i], Jm[i + 1] = row.real, row.imag
        Jm[s.n, 0] = 1
        return s.pack(R[0], R[1], Y[0, s.L + 1].real), Jm


def check(path, mutate=None):
    bad = 0; rng = np.random.default_rng(2)
    cases = [(5, 30, 0.09, 0.02, np.concatenate([rng.normal(size=4 * 3 * 31) * 0.3, [3.8]]))]
    if path: z = np.load(path); cases.append((int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"]), z["x"]))
    for M, J, a, e, x in cases:
        s, t = ConvV(M, J, a, e), ConvF(M, J, a, e); t.clip = 1 if mutate == "clip" else 0
        t0 = time.time(); f, A = s.res(x, True); t1 = time.time(); g, B = t.res(x, True); t2 = time.time()
        scale = np.maximum(np.abs(A).max(1, keepdims=True), 1.0); d = (np.abs(A - B) / scale).max(); df = np.abs(f - g).max() / max(np.abs(f).max(), 1.0); ok = d < 1e-11 and df < 1e-11; bad += not ok
        print("ok  " if ok else "FAIL", f"M {M} J {J}: Jacobian differs by {d:.1e} of its row's largest entry, residual by {df:.1e}; {t1 - t0:.1f} s against {t2 - t1:.1f} s")
    return bad


if __name__ == "__main__":
    if sys.argv[1] == "weak2":
        import weak2; weak2.ConvV = ConvF; sys.exit(weak2.main(sys.argv[2:]))
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); a = [v for v in sys.argv[1:] if not v.startswith("--")]
    bad = check(a[1] if len(a) > 1 else None, kw.get("mutate")); print("PASS" if not bad else "FAILED"); sys.exit(1 if bad else 0)
