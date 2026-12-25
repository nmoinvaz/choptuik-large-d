#!/usr/bin/env python3
"""review_points_89.py: a second look at the certificates at D 175 and D 150 (#89, proof/A_points_review.md).

    review_points_89.py check CENTER.json LOG D J M M2 [--dump=COLS.npz] [--csv=FILE.csv] [--mutate=...]
        CENTER.json the center the certificate saved, LOG the certificate's log, COLS.npz the columns recorded by `dump`
    review_points_89.py dump OUT.npz START D J M [nk_point.py's options]
        runs nk_point.py's own main() unchanged and records its bound of every column in OUT.npz
    review_points_89.py delta CENTER.json LOG TABLE.csv [--mutate=shift]
        the full solver's row of hp/data/delta_all.csv at the center's D against the certified Delta, in exact decimals
    review_points_89.py estimate CENTER.json M D:J [D:J ...] [--csv=FILE.csv]
        the column (J+1, 1) next to the block at another D and J, with the Y and omega of the saved center, which need not
        solve the equations there: an estimate of its growth, no bound of a certificate

data/review_points_89.csv holds the sample columns at D 175 and 150, written with
    review_points_89.py check CENTER.json LOG 175 76 31 141 --dump=COLS.npz --csv=data/review_points_89.csv
    review_points_89.py check CENTER.json LOG 150 84 31 171 --csv=data/review_points_89.csv
with the centers and logs of the folder I361-box4-win2 of the raw-data repository.

data/review_points_89_estimate.csv holds the estimates of the column next to the block, written with
    review_points_89.py estimate d150.json 31 175:76 140:84 140:100 130:84 130:100 130:116 --csv=data/review_points_89_estimate.csv
    review_points_89.py estimate d175.json 31 150:84 --csv=data/review_points_89_estimate.csv

`check` shares no code with nk_point.py, nk_fixed.py or nk_cert.py. It writes the equations of proof/A_all.md section 1
as recursions in the power of u, which are triangular, so every coefficient up to a chosen power is found in balls
without a fixed-point iteration:
    c_p = rho/(2p) (E c)_(p-1),  W = c Y,  Z_(p-1) = 2p/(2p + i mu w) W_p / rho,  P = Y^2/2 + e u Z^2/2,
    E_p = (P + e1 u E (P - E))_p / (1 + e1 (2p + 2)).
Coefficients are stored multiplied by rho^p. A column of DF is found by the same recursion for the derivative.
The powers left out are bounded by weighted norms; the approximate inverse X of the block is its own, a float64
inverse of a block matrix built here, and its use on a ball vector carries a rounding bound.
Exit status 1 if a check fails; a mutated run stops at its first failure. Mutations: no_euZ2 (the 1/n term e u Z^2/2 dropped from P), no_Ae (the 1/n term of
A_e dropped from the residual), shift (one center coefficient moved by 1e-10), drop_column (the largest column next to the block taken
out of the recorded columns). No 80-bit long double is used."""
import csv
import json
import math
import os
import re
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))


def dump(out, argv):
    """nk_point reads sys.argv when imported; nothing it computes is changed here"""
    sys.argv = ["nk_point.py", *argv]; sys.path.insert(0, HERE)
    import numpy as np
    import nk_point
    keep, bounds, curvature = {}, nk_point.Point.bounds, nk_point.Point.curvature

    def record_bounds(s, *a, **k):
        o = bounds(s, *a, **k); jj, mc = s.mt.cols
        keep.update(jj=jj, mc=mc, z=o["z"], inside=s.inside, zw=o["zw"], high=o["high"], wide=o["wide"], R=o["R"], out=o["out"], XA=o["XA"], Xn=o["Xn"], cut_max=o["cut"], err=o["err"],
                    errV=o["errV"], beyond=np.array([[k, o["beyond"](k)] for k in range(4, s.M2 + 2 - s.M)]), omega=s.w.str(45, radius=False))
        return o

    def record_curvature(s, r, *a):
        C, r2 = curvature(s, r, *a); keep.update(r=r, C=C, r2=r2); return C, r2

    nk_point.Point.bounds, nk_point.Point.curvature = record_bounds, record_curvature
    status = nk_point.main(); np.savez_compressed(out, **keep); return status


if __name__ == "__main__" and sys.argv[1] == "dump":
    sys.exit(dump(sys.argv[2], sys.argv[3:]))

import numpy as np
from flint import acb, acb_poly, arb, ctx

ctx.prec = 128
L = 180          # harmonics kept in the fields
N = 150          # powers kept in the fields
T = 70           # powers kept in a column beyond its own
WIN = 150        # harmonics kept in a column on each side of its own
I = acb(0, 1)
T0 = time.time()
MUTATE = None


def say(*v):
    print(f"[{time.time() - T0:5.0f} s]", *v, flush=True)


def up(x):
    return float(x.abs_upper() if isinstance(x, acb) else abs(x).upper()) * (1 + 1e-12)


def norm(cs):
    return math.fsum(up(c) for c in cs if not c == 0) * (1 + 1e-12)


def cut(poly, lo, n):
    """the coefficients lo .. lo+n-1 of poly as a new polynomial, their norm, and the norm of what is left out"""
    cs = poly.coeffs(); kept = cs[lo:lo + n]
    return acb_poly(kept), norm(kept), norm(cs[:lo]) + norm(cs[lo + n:])


class Field:
    """a series in u and theta: per power a polynomial in the harmonic (index mu + L), its norm, and a bound of what was left out"""
    def __init__(s):
        s.p, s.n, s.r = [], [], []

    def push(s, poly, nrm, rem):
        s.p.append(poly); s.n.append(nrm); s.r.append(rem)

    def at(s, x):
        return math.fsum((a + b) * x ** k for k, (a, b) in enumerate(zip(s.n, s.r))) * (1 + 1e-12)


def pairs(f, g, total, a_from=0):
    """sum over a + b = total of f_a g_b, and the bound of the error from the parts left out of f and g"""
    S, rem = acb_poly(), 0.0
    for a in range(a_from, total + 1):
        b = total - a
        if a < len(f.p) and b < len(g.p) and (f.n[a] or f.r[a]) and (g.n[b] or g.r[b]):
            S += f.p[a] * g.p[b]; rem += f.n[a] * g.r[b] + f.r[a] * g.n[b] + f.r[a] * g.r[b]
    return S, rem


def diag(poly, lo, factor):
    """each coefficient times factor(mu), mu = lo + index"""
    return [c * factor(lo + i) if not c == 0 else c for i, c in enumerate(poly.coeffs())]


class Fields:
    def __init__(s, Y, w, e, rho):
        s.w, s.e, s.rho = w, e, rho; e1 = s.e1 = e / (1 - e); n2 = 2 * L + 1
        s.Y = Field()
        for p in range(len(Y)):
            row = [acb(0)] * n2
            for mu, v in Y[p].items(): row[mu + L] = v
            s.Y.push(acb_poly(row), norm(row), 0.0)
        c, W, Z, P, E, PE, E_PE = Field(), Field(), Field(), Field(), Field(), Field(), Field(); s.c, s.W, s.Z, s.P, s.E = c, W, Z, P, E
        Y2 = Field()
        for p in range(N + 2):
            if p == 0:
                one = [acb(0)] * n2; one[L] = acb(1); c.push(acb_poly(one), 1.0, 0.0)
            else:
                S, rem = pairs(E, c, p - 1); poly, nrm, lost = cut(S * acb_poly([rho / (2 * p)]), L, n2); c.push(poly, nrm, (rem * up(rho) / (2 * p) + lost) * (1 + 1e-12))
            S, rem = pairs(c, s.Y, p); poly, nrm, lost = cut(S, L, n2); W.push(poly, nrm, rem + lost)
            if p >= 1:
                row = diag(W.p[p], -L, lambda mu: 2 * p / (2 * p + I * mu * w) / rho); Z.push(acb_poly(row), norm(row), W.r[p] / up_low(rho))
            if p > N: break
            S, rem = pairs(s.Y, s.Y, p); Yp, ny, ly = cut(S, L, n2); Y2.push(Yp, ny, rem + ly)
            if p >= 1:
                S, rem2 = pairs(Z, Z, p - 1); Zp, nz, lz = cut(S, L, n2)
            else:
                Zp, rem2, lz = acb_poly(), 0.0, 0.0
            eu = acb_poly([0]) if MUTATE == "no_euZ2" else acb_poly([e * rho / 2])
            poly, nrm, lost = cut(Yp * acb_poly([arb(1) / 2]) + Zp * eu, 0, n2); P.push(poly, nrm, (Y2.r[p] / 2 + up(e * rho / 2) * (rem2 + lz) + lost) * (1 + 1e-12))
            if p >= 1:
                S, rem3 = pairs(E, PE, p - 1); Q, nq, lq = cut(S, L, n2)
            else:
                Q, rem3, lq = acb_poly(), 0.0, 0.0
            h = 1 / (1 + e1 * (2 * p + 2))
            poly, nrm, lost = cut((P.p[p] + Q * acb_poly([e1 * rho])) * acb_poly([h]), 0, n2); E.push(poly, nrm, up(h) * (P.r[p] + up(e1 * rho) * (rem3 + lq) + lost) * (1 + 1e-12))
            d, nd, ld = cut(P.p[p] - E.p[p], 0, n2); PE.push(d, nd, P.r[p] + E.r[p] + ld)
            if p % 30 == 0: say(f"  power {p}: |E_p| {E.n[p]:.1e}, left out {E.r[p]:.1e}")
        s.G, s.Y1, s.Z1, s.R1 = Field(), Field(), Field(), Field(); EY, EZ = Field(), Field()
        for p in range(N + 1):
            S, rem = pairs(c, Z, p); poly, nrm, lost = cut(S, L, n2); s.G.push(poly, nrm, rem + lost)
            S, rem = pairs(E, s.Y, p); poly, nrm, lost = cut(S, L, n2); EY.push(poly, nrm, rem + lost)
            S, rem = pairs(E, Z, p); poly, nrm, lost = cut(S, L, n2); EZ.push(poly, nrm, rem + lost)
            Yp = s.Y.p[p] if p < len(s.Y.p) else acb_poly()
            poly, nrm, lost = cut(Yp + (EY.p[p - 1] * acb_poly([e1 * rho]) if p else acb_poly()), 0, n2); s.Y1.push(poly, nrm, (up(e1 * rho) * EY.r[p - 1] if p else 0.0) + lost)
            poly, nrm, lost = acb_poly(), 0.0, 0.0
            if p: poly, nrm, lost = cut((Z.p[p - 1] + (EZ.p[p - 2] * acb_poly([e1 * rho]) if p > 1 else acb_poly())) * acb_poly([e * rho]), 0, n2)
            s.Z1.push(poly, nrm, up(e * rho) * ((Z.r[p - 1] if p else 0.0) + (up(e1 * rho) * EZ.r[p - 2] if p > 1 else 0.0)) + lost)
            poly, nrm, lost = acb_poly(), 0.0, 0.0
            if p: poly, nrm, lost = cut((P.p[p - 1] - E.p[p - 1] * acb_poly([2])) * acb_poly([e1 * rho]), 0, n2)
            s.R1.push(poly, nrm, up(e1 * rho) * ((P.r[p - 1] + 2 * E.r[p - 1]) if p else 0.0) + lost)
        s.tails()

    def tails(s):
        """bounds at a radius X1 rho of the exact fields, every power. The residual's tail is the smallest over the radii that close;
        the columns' X1 makes Op X1^-(T + 1) smallest"""
        best, restail = None, math.inf
        for X1 in np.arange(1.0, 1.41, 0.02):
            for X2 in np.arange(X1 + 0.04, 1.63, 0.02):
                try:
                    v = s.radii(float(X1), float(X2))
                except OverflowError:
                    continue
                if not v: continue
                restail = min(restail, v["restail"])
                if best is None or v["score"] < best["score"]: best = v
        assert best, "no pair of radii closes"
        s.big, s.X1, s.restail = best, best["X1"], restail
        say("  columns at {X1:.2f} rho: |E| {E:.1f} |c| {c:.3f} |Y| {Y:.2f}, q {q:.3f}, E within {eps:.1e} of its first powers (bound from {X2:.2f} rho, |E| {E2:.0f} there)".format(**best))
        say(f"  G past power {N} at rho: {restail:.1e}")

    def radii(s, X1, X2):
        """E is the only solution of E = Phi(E) near the powers kept, at the radius X1 rho; None where that is not shown"""
        e, e1, rho = up(s.e), up(s.e1), up(s.rho); r2 = X2 * rho; r = X1 * rho; tau = (X1 / X2) ** (N + 1)
        E2, Y2 = s.E.at(X2), s.Y.at(X2); cm = math.exp(r2 * E2 / 2); Zm = cm * Y2 / r2; Pm = Y2 ** 2 / 2 + e * r2 * Zm ** 2 / 2; Phim = Pm + e1 * r2 * E2 * (Pm + E2)
        defect = tau * Phim + 2 * math.fsum(v * X1 ** k for k, v in enumerate(s.E.r))
        c0, Z0, P0, E0, Y = s.c.at(X1), s.Z.at(X1), s.P.at(X1), s.E.at(X1), s.Y.at(X1)
        eps = 2 * defect + 1e-30
        if not eps < 1e-3: return None
        g1 = math.expm1(r * eps / 2); c = (c0 + tau * cm) * (1 + g1); W = c * Y; dZ = (c0 + tau * cm) * g1 * Y / r
        Z = Z0 + tau * Zm + dZ; P = P0 + tau * Pm + e * r * dZ * (Z0 + tau * Zm + dZ); E = E0 + eps
        q = e * r * (1 + e1 * r * E) * Z * W / 2 + e1 * r * (P + 2 * E)
        if not (q < 0.9 and defect / (1 - q) <= eps): return None
        G = c * Z; cN = c0 + tau * cm; ZN = Z0 + tau * Zm
        # powers past N of G at rho: those of c(E_N) Z(E_N), from the radius X2, and the change from E_N to E
        restail = X2 ** -(N + 1) * cm * Zm + cN * g1 * (ZN + dZ) + cN * dZ; Y1 = (1 + e1 * r * E) * Y; Z1 = e * r * (1 + e1 * r * E) * Z; d0 = (Y1 + Z1 * c / r) / (1 - q); beta = (c * W + r * G) / 2
        w = up_low(s.w); dw = Z1 * Z / w / (1 - q)
        Op = (1 + e) * (c * c / r + d0 * beta)
        return dict(X1=X1, X2=X2, E=E, E2=E2, c=c, Y=Y, q=q, eps=eps, restail=restail, score=Op * X1 ** -(T + 1), Op=Op, Opw=(1 + e) * (G * r / 2 * dw + c * (Z / w + W / 2 * dw) + G / w))

    def residual(s, J, M, Yrows):
        """F = Y - A_e(G): the block as a list in the order (j, mu), and the norm of everything outside it, with every power"""
        w, e = s.w, s.e; blk = {}; out = 0.0
        for p in range(N + 1):
            row = diag(s.G.p[p], -L, lambda mu: ((1 + e * (2 * p + 1)) if MUTATE != "no_Ae" else 1) / (2 * p + 1 + I * mu * w))
            row += [acb(0)] * (2 * L + 1 - len(row)); v = [-x for x in row]
            if p < len(Yrows):
                for mu, y in Yrows[p].items(): v[mu + L] = v[mu + L] + y
            out += s.G.r[p] * (1 + up(e))
            for i, x in enumerate(v):
                mu = i - L
                if p <= J and abs(mu) <= M and mu % 2: blk[p, mu] = x
                elif not x == 0: out += up(x)
        tail = (1 / (2 * N + 3) + up(e)) * s.restail
        return [blk[p, mu] for p in range(J + 1) for mu in range(-M, M + 1, 2)], out + tail, tail


def up_low(x):
    """a float at most |x|"""
    return float(abs(x).lower()) * (1 - 1e-12)


class Column:
    """K h = A_e(G I dE + c dZ) for the unit column h = u^j e^(i mu theta) / rho^j, or for omega (mu None), power by power in balls"""
    def __init__(s, F, j, mu, powers=None):
        w, e, rho, e1 = F.w, F.e, F.rho, F.e1
        omega = mu is None; j = 0 if omega else j; m0 = 0 if omega else mu
        lo = -L if omega else min(-35, m0 - WIN); hi = L if omega else max(35, m0 + WIN); n = hi - lo + 1; s.lo = lo
        last = min(j + T, 10 ** 9) if powers is None else powers
        h = Field()
        if not omega:
            row = [acb(0)] * (m0 - lo) + [acb(1)]; h.push(acb_poly(row), 1.0, 0.0)
        d, Id, dZ, K = {}, {}, {}, {}

        def terms(f, g, p, a_from, a_to):
            """sum_a f_a g_(p-a) over the powers a kept in f, g a dict power -> (poly, norm, rem)"""
            S, rem = acb_poly(), 0.0
            for a in range(a_from, a_to + 1):
                v = g.get(p - a)
                if v is None or a >= len(f.p) or not (f.n[a] or f.r[a]): continue
                S += f.p[a] * v[0]; rem += f.n[a] * v[2] + f.r[a] * (v[1] + v[2])
            return S, rem

        def shifted(f, a):
            """the field's power a times e^(i m0 theta), on the window"""
            if a < 0 or a >= len(f.p): return acb_poly(), 0.0
            return f.p[a] * h.p[0], f.r[a]

        start = 0 if omega else max(j - 1, 0)
        for p in range(start, last + 1):
            S1, r1 = terms(F.Z1, dZ, p, 1, p - start); S2, r2 = terms(F.R1, d, p, 1, p - start)
            S3, r3 = (acb_poly(), 0.0) if omega else shifted(F.Y1, p - j)
            h_p = 1 / (1 + e1 * (2 * p + 2))
            poly, nrm, lost = cut(S1 + S2 + S3, L, n); poly = poly * acb_poly([h_p]); d[p] = (poly, nrm * up(h_p), up(h_p) * (r1 + r2 + r3 + lost) * (1 + 1e-12))
            f = rho / (2 * p + 2); Id[p + 1] = (d[p][0] * acb_poly([f]), d[p][1] * up(f), d[p][2] * up(f))
            S1, r1 = terms(F.W, Id, p + 1, 0, p + 1 - start)
            S2, r2 = (acb_poly(), 0.0) if omega else shifted(F.c, p + 1 - j)
            poly, nrm, lost = cut(S1 + S2, L, n)
            row = diag(poly, lo, lambda v: 2 * (p + 1) / (2 * p + 2 + I * v * w) / rho); rem = (r1 + r2 + lost) / up_low(rho) * (1 + 1e-12)
            if omega:
                z = diag(F.Z.p[p], -L, lambda v: -I * v / (2 * p + 2 + I * v * w))
                z += [acb(0)] * (n - len(z)); row += [acb(0)] * (n - len(row)); row = [a + b for a, b in zip(row, z)]; rem += F.Z.r[p] / up_low(w)
            dZ[p] = (acb_poly(row), norm(row), rem)
            S1, r1 = terms(F.G, Id, p, 0, p - start); S2, r2 = terms(F.c, dZ, p, 0, p - start)
            poly, nrm, lost = cut(S1 + S2, L, n)
            A = lambda v: (1 + e * (2 * p + 1)) / (2 * p + 1 + I * v * w)
            row = diag(poly, lo, A); rem = (r1 + r2 + lost) * (1 + up(e))
            if omega:
                g = diag(F.G.p[p], -L, lambda v: -I * v / (2 * p + 1 + I * v * w) * A(v))
                g += [acb(0)] * (n - len(g)); row += [acb(0)] * (n - len(row)); row = [a + b for a, b in zip(row, g)]; rem += F.G.r[p] * (1 + up(e)) / up_low(w)
            K[p] = (row, rem)
        # the rows past `last` carry A_e's factor at most 1/(2 last + 3) + e in place of 1 + e
        s.K = K; s.tail = F.big["Opw" if omega else "Op"] / (1 + up(e)) * (1 / (2 * last + 3) + up(e)) * (1 + 1e-9) * F.X1 ** -(last + 1 - j)

    def split(s, J, M):
        """the block entries in the order (j, mu), the norm outside the block, and the bound of the errors in the block"""
        blk = [acb(0)] * ((J + 1) * (M + 1)); out, rem = s.tail, 0.0
        for p, (row, r) in s.K.items():
            out += r
            if p <= J: rem += r
            for i, v in enumerate(row):
                mu = i + s.lo
                if p <= J and abs(mu) <= M and mu % 2: blk[p * (M + 1) + (mu + M) // 2] = v
                elif not v == 0: out += up(v)
        return blk, out, rem


def block_matrix(F, J, M):
    """K on the block in float64, every unit column at once, by the recursion of Column"""
    w, e, rho, e1 = float(F.w), float(F.e), float(F.rho), float(F.e1)
    lf = 150; ev = np.arange(-lf, lf + 1, 2); od = np.arange(-lf - 1, lf + 2, 2); mus = np.arange(-M, M + 1, 2); ob = (od >= -M) & (od <= M)

    def arr(f):
        out = np.zeros((J + 3, 2 * L + 1), complex)
        for p in range(J + 3):
            cs = f.p[p].coeffs()
            out[p, :len(cs)] = [complex(float(c.real.mid()), float(c.imag.mid())) for c in cs]
        return out

    c, W, G, Y1, Z1, R1 = (arr(f) for f in (F.c, F.W, F.G, F.Y1, F.Z1, F.R1))

    def toep(a, rows, cols):
        k = rows[:, None] - cols[None] + L; return np.where((k >= 0) & (k <= 2 * L), a[np.clip(k, 0, 2 * L)], 0)

    nm = len(mus); n = (J + 1) * nm
    d = np.zeros((J + 1, len(ev), n), complex); dZ = np.zeros((J + 1, len(od), n), complex); Id = np.zeros((J + 2, len(ev), n), complex); K = np.zeros((n, n), complex)
    ccol = [toep(c[a], od, mus) for a in range(J + 2)]; ycol = [toep(Y1[a], ev, mus) for a in range(J + 1)]
    Tz = [toep(Z1[a], ev, od) for a in range(J + 1)]; Tr = [toep(R1[a], ev, ev) for a in range(J + 1)]; Tw = [toep(W[a], od, ev) for a in range(J + 2)]
    Tg = [toep(G[a], od[ob], ev) for a in range(J + 1)]; Tc = [toep(c[a], od[ob], od) for a in range(J + 1)]
    for p in range(J + 1):
        m = min(p + 2, J + 1) * nm                      # the columns of higher powers are still zero
        m0 = (p + 1) * nm
        for a in range(1, p + 1):
            d[p][:, :m0] += Tz[a] @ dZ[p - a][:, :m0]; d[p][:, :m0] += Tr[a] @ d[p - a][:, :m0]
        for j in range(p + 1): d[p][:, j * nm:(j + 1) * nm] += ycol[p - j]
        d[p][:, :m0] *= 1 / (1 + e1 * (2 * p + 2))
        Id[p + 1] = d[p] * (rho / (2 * p + 2))
        S = np.zeros((len(od), n), complex)
        for a in range(p + 1): S[:, :m] += Tw[a] @ Id[p + 1 - a][:, :m]
        for j in range(min(p + 1, J) + 1): S[:, j * nm:(j + 1) * nm] += ccol[p + 1 - j]
        dZ[p] = S * (2 * (p + 1) / (2 * p + 2 + 1j * od * w) / rho)[:, None]
        T_ = np.zeros((int(ob.sum()), n), complex)
        for a in range(p):
            T_[:, :m] += Tg[a] @ Id[p - a][:, :m]
        for a in range(p + 1):
            T_[:, :m] += Tc[a] @ dZ[p - a][:, :m]
        K[p * nm:(p + 1) * nm] = T_ * ((1 + e * (2 * p + 1)) / (2 * p + 1 + 1j * mus * w))[:, None]
        if p % 20 == 0: say(f"  block matrix: power {p} of {J}")
    return K


def as_floats(v):
    """mid and radius of a list of balls"""
    mid = np.array([complex(float(z.real.mid()), float(z.imag.mid())) for z in v])
    rad = np.array([float(z.real.rad()) + float(z.imag.rad()) for z in v]) * (1 + 1e-9) + np.abs(mid) * 2.3e-16
    return mid, rad


class Inverse:
    """X: float64 inverse of the block and omega, commuting with the reflection mu -> -mu; apply() bounds |X v| for a ball vector v"""
    def __init__(s, K, Kw, J, M):
        nm = M + 1; n = (J + 1) * nm; s.J, s.M, s.n = J, M, n
        full = np.zeros((n + 1, n + 1), complex); full[:n, :n] = -K; full[np.arange(n), np.arange(n)] += 1; full[:n, n] = -Kw
        s.gauge = [(M - 1) // 2, (M + 1) // 2]; full[n, s.gauge] = 1
        s.full = full; X = np.linalg.inv(full); g = np.append(np.arange(n).reshape(J + 1, nm)[:, ::-1].ravel(), n)
        s.X = (X + X[np.ix_(g, g)].conj()) / 2; s.A = np.abs(s.X); s.col = s.A.sum(0).max()

    def apply(s, mid, rad, gauge, unit=None):
        """|unit - X (v, gauge)|_1 bounded from above"""
        v = np.append(mid, gauge); r = np.append(rad, 0.0); y = s.X @ v
        if unit is not None: y = -y; y[unit] += 1
        err = (s.A @ r).sum() + 4 * (s.n + 5) * 2.0 ** -53 * ((s.A @ np.abs(v)).sum() + (unit is not None))   # the 1: unit minus the product
        return float(np.abs(y).sum() * (1 + 1e-10) + err), float(err)


def printed(path):
    t = open(path).read()
    f = lambda pat: [float(x) for x in re.search(pat, t).groups()]
    R, = f(r"; R ([0-9.e+-]+)\n")
    block, nxt, high, wide, zw, Z = f(r"columns: block ([0-9.]+) at .*?next to it ([0-9.]+) at .*?: ([0-9.]+); \|mu\| > \d+: ([0-9.]+); w: ([0-9.e+-]+)\s+Z = ([0-9.]+)")
    C, r = f(r"\|X' F''\| <= ([0-9.e+-]+) \(r2 [0-9.]+\); r ([0-9.e+-]+):")
    D0, dD = re.search(r"Delta = \[([0-9.]+) \+/- ([0-9.e+-]+)\]", t).groups()
    return dict(R=R, block=block, next=nxt, high=high, wide=wide, w=zw, Z=Z, C=C, r=r, D0=D0, dD=dD)


def delta(argv, kw):
    """2 pi / omega of the saved center against the table's row: they must differ by at most the certified radius"""
    ctx.prec = 200
    o = json.load(open(argv[0])); pr = printed(argv[1]); D = o["D"]
    with open(argv[2], newline="") as fh:
        row, = [v for v in csv.DictReader(fh) if Fraction(v["D"]) == Fraction(D)]
    w = arb(o["omega"]).mid()
    if kw.get("mutate") == "shift": w += arb("1e-10")
    r = arb(pr["r"] * 1.005)
    mid = 2 * arb.pi() / w; rad = float((2 * arb.pi() * r / (w * (w - r))).abs_upper())
    diff = arb(row["Delta"]) - mid
    ok = bool(abs(diff) < arb(rad)) and bool(abs(arb(pr["D0"]) - arb(row["Delta"])) < arb(pr["dD"]) * arb("1.02"))
    say(f"D {D}: row Delta {row['Delta'][:32]} (err {row['err']}, {row['kind']}), 2 pi/omega of the center {mid.str(32, radius=False)}")
    say(f"{'ok  ' if ok else 'FAIL'} row - center = {float(diff.mid()):.3e}, the radius allows {rad:.3e}; row - printed {pr['D0']} = {float((arb(row['Delta']) - arb(pr['D0'])).mid()):.3e} within {pr['dD']}")
    return 0 if ok else 1


def estimate(argv, kw):
    center, M = argv[0], int(argv[1])
    o = json.load(open(center))
    rn, rd = (int(v) for v in o["rho"].split("/")); rho = arb(rn) / rd; w = arb(o["omega"]).mid()
    Y = load_Y(o)
    for D, J in (tuple(int(v) for v in a.split(":")) for a in argv[2:]):
        F = Fields(Y, w, arb(1) / (D - 2), rho)
        Kw = Column(F, 0, None, powers=J).split(J, M)[0]
        X = Inverse(block_matrix(F, J, M), as_floats(Kw)[0], J, M)
        row = dict(center_D=o["D"], D=D, J=J, M=M)
        for mu in (1, 3):
            blk, out, rem = Column(F, J + 1, mu).split(J, M); bm, br = as_floats(blk); row[f"next_mu{mu}"] = f"{X.apply(bm, br, 0.0)[0] + out + X.col * rem:.6f}"
        say("estimate:", ", ".join(f"{k} {v}" for k, v in row.items()))
        if "csv" in kw: append(kw["csv"], [row])
    return 0


def append(path, rows):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as fh:
        wr = csv.DictWriter(fh, list(rows[0]), lineterminator="\n")
        if new: wr.writeheader()
        wr.writerows(rows)


def load_Y(o):
    """per power a dict mu -> coefficient, scaled by rho^p"""
    Y = []
    for j, mu, a, b, at, bt in o["Y"]:
        while len(Y) <= j: Y.append({})
        Y[j][int(mu)] = acb(arb(a) + at, arb(b) + bt).mid()
    return Y


def sample(J, M, M2):
    """40 columns: 10 of the block, 10 next to it, 10 more that the matrices hold, 10 past them"""
    return ([(J, 1), (0, 1), (0, M), (J, M), (J // 2, 1), (J // 2, 15), (10, 5), (2 * J // 3, 25), (1, 3), (J - 16, 9)],
            [(J + 1, 1), (J + 1, 3), (J + 1, 15), (J + 1, M), (J + 1, M + 2), (0, M + 2), (1, M + 2), (10, M + 2), (J // 2, M + 2), (J, M + 2)],
            [(0, 41), (0, 63), (20, 49), (J // 2, 71), (J, 45), (J + 1, 71), (0, 101), (0, M2), (J // 2, M2), (J + 1, M2)],
            [(J + 2, 1), (J + 2, M), (J + 14, 1), (2 * J, 3), (200, 1), (0, M2 + 2), (0, M2 + 60), (J // 2, M2 + 2), (J + 1, M2 + 20), (0, 401)])


def check(argv, kw):
    global MUTATE
    MUTATE = kw.get("mutate")
    center, log = argv[0], argv[1]; D, J, M, M2 = (int(v) for v in argv[2:6])
    o = json.load(open(center)); assert int(o["D"]) == D
    rn, rd = (int(v) for v in o["rho"].split("/")); rho = arb(rn) / rd; w = arb(o["omega"]).mid(); e = arb(1) / (D - 2)
    Y = load_Y(o)
    fails = []

    def test(name, ok, text):
        say(f"{'ok  ' if ok else 'FAIL'} {name}: {text}")
        if not ok: fails.append(name)
        if not ok and MUTATE: say(f"D {D}: stopped at the first failure of a mutated run"); sys.exit(1)

    odd = all(mu % 2 for row in Y for mu in row)
    asym = max((up(v - Y[j].get(-mu, acb(0)).conjugate()) for j, row in enumerate(Y) for mu, v in row.items()), default=0.0)
    gauge = Y[0].get(1, acb(0)) + Y[0].get(-1, acb(0))
    test("center", odd and asym < 1e-30 and up(gauge) < 1e-30, f"odd harmonics {odd}, |Y(-mu) - conj Y(mu)| {asym:.1e}, gauge {up(gauge):.1e}")
    if MUTATE == "shift": Y[3][1] = Y[3][1] + arb("1e-10"); Y[3][-1] = Y[3][-1] + arb("1e-10")
    pr = printed(log)
    dmp = np.load(kw["dump"]) if "dump" in kw else None
    if dmp is not None:
        jj, mc, z, inside = (dmp[k] for k in ("jj", "mc", "z", "inside"))
        if MUTATE == "drop_column":
            i = np.nonzero(~inside)[0][np.argmax(z[~inside])]; say(f"mutation: column j {jj[i]}, mu {mc[i]} taken out")
            keep = np.arange(len(z)) != i; jj, mc, z, inside = jj[keep], mc[keep], z[keep], inside[keep]
        have = set(zip(jj.tolist(), mc.tolist())); want = {(j, mu) for j in range(J + 2) for mu in range(1, M2 + 1, 2)}
        test("recorded columns", have == want, f"{len(have)} columns j <= {J + 1}, 0 < mu <= {M2}; missing {sorted(want - have)[:3]}")
        maxima = dict(block=z[inside].max(), next=z[~inside].max(), high=float(dmp["high"]), wide=float(dmp["wide"]))
        for k, v in maxima.items():
            test(f"printed {k}", abs(v - pr[k]) <= 5.1e-5, f"largest recorded {v:.6f}, printed {pr[k]:.4f}")
        each = {(int(a), int(b)): float(v) for a, b, v in zip(jj, mc, z)}

    say(f"D {D} J {J} M {M} M2 {M2}, center to power {len(Y) - 1}; fields to power {N}, harmonics {L}")
    F = Fields(Y, w, e, rho)

    Fblk, Fout, Ftail = F.residual(J, M, Y)
    # X is the identity outside the block, so |X F| is at least the residual there
    test("residual outside the block", Fout <= pr["R"] * 1.005, f"<= {Fout:.3e}; printed R {pr['R']:.2e}")
    say("residual done; omega's column")
    om = Column(F, 0, None, powers=N); Kw, om_out, om_rem = om.split(J, M)
    say("block matrix")
    K = block_matrix(F, J, M)
    Kwm, Kwr = as_floats(Kw)
    X = Inverse(K, Kwm, J, M); say(f"inverse of the block: {X.n + 1}, largest column of |X| {X.col:.2e}")
    Fm, Fr = as_floats(Fblk); R_blk, R_err = X.apply(Fm, Fr, float(gauge.real.mid()) + 1j * float(gauge.imag.mid()))
    R = R_blk + Fout
    test("residual", R <= pr["R"] * 1.005, f"|X F| <= {R:.3e} (block {R_blk:.3e} of which its error {R_err:.1e}, outside {Fout:.3e}, powers past {N} {Ftail:.1e}); printed R {pr['R']:.2e}")

    rows = []
    groups = sample(J, M, M2)
    chosen = [(g, j, mu) for g, cols in zip(("block", "next", "matrices", "far"), groups) for j, mu in cols] + [("omega", 0, None)]
    for i, (group, j, mu) in enumerate(chosen):
        if mu is None:
            blk, out, rem = Kw, om_out, om_rem; bm, br = as_floats(blk); val, err = X.apply(-bm, br, 0.0, unit=X.n); cls = "w"
        else:
            blk, out, rem = Column(F, j, mu).split(J, M); bm, br = as_floats(blk)
            if j <= J and mu <= M:
                unit = j * (M + 1) + (mu + M) // 2; v = -bm; v[unit] += 1; br[unit] += 2.3e-16
                val, err = X.apply(v, br, 1.0 if j == 0 and mu == 1 else 0.0, unit=unit); cls = "block"
            else:
                val, err = X.apply(bm, br, 0.0); cls = "high" if j >= J + 2 else "wide" if mu > M2 else "next"
        val += out + X.col * rem
        bound = pr[cls] * 1.05 if cls == "w" else pr[cls] + 5e-5
        own = each.get((j, mu)) if dmp is not None and mu is not None else (float(dmp["zw"]) if dmp is not None and mu is None else None)
        ok = val <= bound and (own is None or val <= own + 1e-12)
        test(f"column {group} j {j} mu {mu}", ok, f"<= {val:.6f}; class {cls} {pr[cls]:g}" + (f", its own recorded bound {own:.6f}" if own is not None else ""))
        rows.append(dict(D=D, group=group, j=j, mu="omega" if mu is None else mu, value=f"{val:.8g}", error_in_X=f"{err:.2e}", outside_block=f"{out:.8g}", cls=cls, printed_bound=f"{pr[cls]:g}",
                         recorded_bound="" if own is None else f"{own:.8g}", below="yes" if ok else "NO"))

    Z = max(pr[k] for k in ("block", "next", "high", "wide", "w", "Z")) + 5e-5
    if dmp is not None: Z = float(max(z.max(), dmp["high"], dmp["wide"], dmp["zw"])) * (1 + 1e-12)
    C = float(dmp["C"]) if dmp is not None else pr["C"] * 1.005
    Rp = float(dmp["R"]) if dmp is not None else pr["R"] * 1.005
    r = 2 * Rp / (1 - Z); left = Rp + (Z - 1) * r + C * r * r / 2
    test("closing", left < 0 and Z + C * r < 1 and r <= pr["r"] * 1.02, f"with R {Rp:.3e}, Z {Z:.6f}, C {C:.3e}: r {r:.3e}, R + (Z-1) r + C r^2/2 = {left:.2e}, Z + C r = {Z + C * r:.4f}")
    left2 = R + (Z - 1) * r + C * r * r / 2
    test("closing with this program's residual", left2 < 0, f"R {R:.3e}: {left2:.2e}")
    Dl = 2 * arb.pi() / arb(w, r); claim = arb(pr["D0"], arb(pr["dD"]))
    test("Delta", claim.contains(Dl) or (abs(Dl - arb(pr["D0"])) < arb(pr["dD"]) * arb("1.02")), f"2 pi/(w +- r) = {Dl.str(20)}, printed {pr['D0']} +- {pr['dD']}")
    if "csv" in kw: append(kw["csv"], rows)
    say(f"D {D}: {'every check passed' if not fails else 'FAILED: ' + ', '.join(fails)}")
    return 1 if fails else 0


if __name__ == "__main__":
    args = [v for v in sys.argv[2:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[2:] if v.startswith("--"))
    sys.exit(dict(check=check, delta=delta, estimate=estimate)[sys.argv[1]](args, kw))
