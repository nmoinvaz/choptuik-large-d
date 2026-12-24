#!/usr/bin/env python3
"""mode_count.py: how many growing modes the D = infinity solution has, by a contour in the growth rate lam (#361, proof/A_all_spacetime_review.md 5).

A perturbation e^(lam tau) h of Y is a mode when h = K(lam) h, with (e = 0)
    K(lam) = A (R0 + c B R1),   R0 h = G I(Y h),   R1 h = W I(Y h) + c h,   I f = (1/2) int_0^u f,
    A = 1/(2j + 1 + lam + i mu w),   B: u^(j+1) -> 2(j + 1)/(2j + 2 + lam + i mu w) u^j.
R0 and R1 do not contain lam, so on a disc |lam - l| <= r all of K is a power series in t = lam - l whose terms are products with powers of two diagonals.
P is the block j <= J, |mu| <= M; F0 = 1 - P K P there and X(t) = sum X_m t^m its inverse. If every column of 1 - (X + 1 - P)(1 - K(lam)) is below 1 on the contour, then
1 - K and F0 have equally many singular points inside (the homotopy 1 - PKP - s(K - PKP) stays invertible there), and F0's number is the integral of tr(X F0')/(2 pi i).
lam and its conjugate go together, and lam + 2 i w is the same mode, so the half contour a -> b on the real side, height w, serves.

    mode_count.py CENTER.json J M [--M2= --Lm= --N1=] [--a=-0.1 --b=6] [--want=3] [--deg=10] [--mutate=half]       half: lam left out of B, must not give the known count
"""
import sys
import time
from fractions import Fraction

import numpy as np
from flint import arb

import nk_point
from nk_point import Point, kw

mutate = kw.get("mutate")


class Count:
    def __init__(s, name, J, M, say):
        nk_point.kw.setdefault("Jc", str(J + 20)); nk_point.kw.setdefault("Mc", str(M + 14)); p = Point(arb(0), Fraction(kw.get("rho", "41/1024")), J, M); full, w, _ = p.load(name)
        p.defect([[v.mid() for v in r] for r in p.real(full)], w, None, True); st = p.st; s.J, s.M, s.say = J, M, say; s.M2, s.Lm, s.N1 = int(kw.get("M2", M + 24)) // 2 * 2 + 1, int(kw.get("Lm", M + 44)), int(kw.get("N1", J + 16)); s.rf, s.w = float(p.rf), float(w)
        s.f = {k: getattr(st, k).floats()[0] for k in ("Y", "c", "W", "G")}; odd = lambda l: (lambda v: v[v % 2 != 0])(np.arange(-l, l + 1)); s.o = odd(s.Lm); s.v = np.arange(-s.Lm, s.Lm + 1); s.v = s.v[s.v % 2 == 0]; s.mi = odd(s.M2); R = s.N1 + 2
        s.jc, s.mc = np.repeat(np.arange(J + 2), len(s.mi)), np.tile(s.mi, J + 2); s.nc = len(s.jc); j = np.arange(R)[:, None]; s.den = 2 * j + 1j * s.o[None] * s.w
        k = s.unit("Y", s.v); k[1:] = k[:-1] * (s.rf / 2 / np.arange(1, R))[:, None, None]; k[0] = 0; s.R0 = s.mul("G", s.o, s.v, k); s.R1 = s.mul("W", s.o, s.v, k) + s.unit("c", s.o); s.lift = 2 * (j + 1) / s.rf
        s.jr, s.mr = np.repeat(np.arange(s.N1 + 1), len(s.o)), np.tile(s.o, s.N1 + 1); s.inr = (s.jr <= J) & (abs(s.mr) <= M); s.inc = (s.jc <= J) & (abs(s.mc) <= M); s.n = int(s.inc.sum()); say(f"fields and matrices: block {s.n}, {s.nc} columns, {len(s.jr)} rows, w {s.w:.12f}")

    def toep(s, name, ra, rb):
        f = s.f[name]; h = f.shape[1] // 2; m = ra[:, None] - rb[None]; ok = abs(m) <= h; return [np.where(ok, f[d][np.clip(m + h, 0, 2 * h)], 0) for d in range(min(s.N1 + 2, len(f)))]
    def unit(s, name, ra):
        T = s.toep(name, ra, s.mi); out = np.zeros((s.N1 + 2, len(ra), s.J + 2, len(s.mi)), complex)
        for j in range(s.J + 2):
            for d in range(min(len(T), s.N1 + 2 - j)): out[j + d, :, j] = T[d]
        return out.reshape(s.N1 + 2, len(ra), -1)
    def mul(s, name, ra, rb, X):
        """the product with a field: block Toeplitz in the power, so one product of two matrices"""
        T = s.toep(name, ra, rb); R = s.N1 + 2; big = np.zeros((R * len(ra), R * len(rb)), complex)
        for a in range(R):
            for b in range(max(0, a - len(T) + 1), a + 1): big[a * len(ra):(a + 1) * len(ra), b * len(rb):(b + 1) * len(rb)] = T[a - b]
        return (big @ X.reshape(R * len(rb), -1)).reshape(R, len(ra), -1)

    def series(s, l, d, dfar):
        """K's coefficients in t = lam - l: the block's to degree d, all rows and columns to degree dfar"""
        a = 1 / (s.den + 1 + l); b = 1 / (s.den + 2 + (0 if mutate == "half" else l)); C = s.C if hasattr(s, "C") else None; R = s.N1 + 2; q = len(s.o)
        if C is None:
            T = s.toep("c", s.o, s.o); C = np.zeros((R * q, R * q), complex)
            for x in range(R):
                for y in range(max(0, x - len(T) + 1), x + 1): C[x * q:(x + 1) * q, y * q:(y + 1) * q] = T[x - y]
            s.C = C; s.Cin = C[:(s.N1 + 1) * q][s.inr]; s.R1f = s.R1.reshape(R * q, -1)
        far, block, CB, CBin = [], [], [], []; low = np.zeros((R * q, s.nc), complex); low[:-q] = s.R1f[q:] * np.repeat(s.lift[:-1, 0], q)[:, None]; bf, af = b.ravel(), a.ravel()[:(s.N1 + 1) * q]; R0 = s.R0.reshape(R * q, -1)[:(s.N1 + 1) * q]; ai = af[s.inr]; R0in = R0[s.inr][:, s.inc]; lowin = low[:, s.inc]
        for m in range(d + 1):
            sg = (-1.0) ** m; bm = bf ** (m + 1) if mutate != "half" or m == 0 else 0 * bf
            if m <= dfar: CB.append((C @ (bm[:, None] * low))[:(s.N1 + 1) * q]); far.append(sg * (af[:, None] ** (m + 1) * R0 + sum(af[:, None] ** (m - i + 1) * CB[i] for i in range(m + 1))))
            CBin.append(s.Cin @ (bm[:, None] * lowin)); block.append(sg * (ai[:, None] ** (m + 1) * R0in + sum(ai[:, None] ** (m - i + 1) * CBin[i] for i in range(m + 1))))
        return far, block

    def arc(s, l, u, d, dfar, rmax, goal):
        """the largest r <= rmax for which the columns stay below goal on |lam - l| <= r, their bound there, and the integral of tr(X F0') over l + u [-r, r]"""
        far, blk = s.series(l, d, dfar); n = s.n; F = [np.eye(n) - blk[0]] + [-v for v in blk[1:]]; X = [np.linalg.inv(F[0])]
        for m in range(1, d + 1): X.append(-X[0] @ sum(F[i] @ X[m - i] for i in range(1, m + 1)))
        size = [np.abs(x).sum(0).max() for x in X]; tr = [sum((i + 1) * np.sum(X[m - i].T * F[i + 1]) for i in range(min(m, d - 1) + 1)) for m in range(d + 1)]
        out = [np.abs(v[~s.inr]).sum(0) for v in far]; back = [np.abs(sum(X[i] @ far[m - i][s.inr][:, ~s.inc] for i in range(m + 1) if m - i <= dfar)).sum(0) for m in range(dfar + 1)]
        def bound(r):
            z = sum(o * r ** m for m, o in enumerate(out)); z[~s.inc] += sum(b * r ** m for m, b in enumerate(back)); return z.max(), int(z.argmax())
        left = lambda r: size[d] * r ** (d + 1) * (size[d] / max(size[d - 1], 1e-300))                                             # the next term of X, a guess of what the cut leaves
        r = rmax
        while r > 1e-4 and (bound(r)[0] > goal or left(r) > 1e-3 * size[0]): r *= 0.9
        z, at = bound(r); whole = sum(v * (u * r) ** (m + 1) * (1 - (-1) ** (m + 1)) / (m + 1) for m, v in enumerate(tr)); return r, z, (int(s.jc[at]), int(s.mc[at])), whole, size, bound(0)[0], np.linalg.slogdet(F[0])


def main():
    t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True); arg = [v for v in sys.argv[1:] if not v.startswith("--")]; s = Count(arg[0], int(arg[1]), int(arg[2]), say); a, b, d, dfar = float(kw.get("a", -0.1)), float(kw.get("b", 6)), int(kw.get("deg", 10)), int(kw.get("dfar", 2))
    tot, arcs, worst = 0.0, 0, 0.0
    for p, q in ((b, b + 1j * s.w), (b + 1j * s.w, a + 1j * s.w), (a + 1j * s.w, a)):                                            # the upper half, counterclockwise; the lower one is its mirror image
        L = abs(q - p); u = (q - p) / L; t, r = 0.0, float(kw.get("r", 0.2))
        while t < L - 1e-12:
            while True:                                                                                                         # the piece [t, t + 2r] about its middle; a shorter one if the disc does not reach
                h = min(r, (L - t) / 2); got, z, at, whole, size, z0, _ = s.arc(p + u * (t + h), u, d, dfar, h, float(kw.get("goal", 0.9)))
                if got >= h * (1 - 1e-9): break
                r = got * 0.95; say(f"  shorter: {r:.4f} at {p + u * (t + h):.4f} (columns {z0:.4f} at the middle)"); assert r > 1e-3
            tot += whole.imag; arcs += 1; worst = max(worst, z); say(f"{p + u * t:.4f} to {p + u * (t + 2 * h):.4f}: columns {z0:.4f}, on the disc {z:.4f} at {at}; |X_m| " + " ".join(f"{v:.0e}" for v in size[:4]) + f" .. {size[-1]:.0e}; {whole.imag / np.pi:+.5f}"); t += 2 * h; r = h * 1.5
    k = tot / np.pi; print(f"{arcs} pieces, columns at most {worst:.4f}; singular points of the block with Re lam from {a:g} to {b:g}: {k:.6f}"); return int("want" in kw and abs(k - float(kw["want"])) > 1e-3)


if __name__ == "__main__": sys.exit(main())
