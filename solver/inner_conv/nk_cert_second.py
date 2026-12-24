#!/usr/bin/env python3
"""nk_cert_second.py: nk_cert.py with the changes listed below, for the second and third solutions (#361). A Newton-Kantorovich certificate of the echoing solution at D = infinity with every harmonic (#361).

Unknown x = (Y, w), Y = sum Y_(j,mu) u^j e^(i mu theta), mu odd, in the algebra with the norm sum |f_(j,mu)| rho^j; |x| = |Y| + KAPPA |w|.
    F(x) = (Y - A(c B(cY)), Y_(0,1) + Y_(0,-1)),   c = exp((1/4) int_0^u Y^2),   A = 1/(2j + 1 + i mu w),   B: u^(j+1) -> 2(j+1)/(2j + 2 + i mu w) u^j.
The approximate inverse is X (float64) on the block j <= J, |mu| <= M and w, and the identity elsewhere. With Z >= |1 - X' F'(x0)|, R >= |X' F(x0)| and
C2 >= |X' F''| on the ball, C2 r^2/2 + (Z - 1) r + R < 0 gives exactly one zero of F with |x - x0| <= r. It is real, since F and the ball are symmetric.

Fields are python-flint balls times rho^j with a remainder bound; the matrix products are float64 with the bound gamma_n |A||B| on their rounding.

Changes against nk_cert.py (the bounds are the same):
    1. The block's matrix X is built from the whole centre (Jc, Mc) with --margin=48 more middle harmonics, and again at the final centre. nk_cert.py built it at the
       float64 start from the block part of the centre, which is 6e-9 per entry off at the second solution, times |X| = 1e10.
    2. The near columns are formed in chunks of rows (--rr powers) and columns (--cc): the memory is a fraction, the rounding bounds are sums over the same terms.
    3. It prints the columns' largest Z by band of harmonics beyond the block, and --stop=centre ends after the centre is saved.

    nk_cert_second.py START.npz J M [--rho=41/1024] [--Jc=J --Mc=M] [--M2=...] [--mutate=square|shift|inverse]     START from conv.py or --save=FILE.json; exit 0 when it closes"""
import json
import sys
import time
from fractions import Fraction

import numpy as np
from flint import acb, acb_poly, arb, ctx

import conv
import nk_pilot as P

ctx.prec = 160; U = 2.0 ** -53
kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); mutate = kw.get("mutate")
up = lambda x: float(arb(x).abs_upper()) * (1 + 1e-15)
conv2 = P.conv2


def tg(f, pa, ha, pb, hb):
    """the matrix with entry (r, c) = f[pa[r] - pb[c], ha[r] - hb[c]] (zero outside f): f is (power, harmonic + centre)"""
    nf, k = f.shape[0], f.shape[1] // 2; fp = np.zeros((nf + 1, 2 * k + 2), complex); fp[:nf, :2 * k + 1] = f
    d = pa.astype(np.int32)[:, None] - pb.astype(np.int32)[None]; d[(d < 0) | (d >= nf)] = nf
    h = ha.astype(np.int32)[:, None] - hb.astype(np.int32)[None] + k; h[(h < 0) | (h > 2 * k)] = 2 * k + 1
    return fp[d, h]


class Inner2(P.Inner):
    def Kn(s, Y, w, fields, N1, L1, N0, L0, margin):
        """P.Inner.K with the middle harmonics up to max(L1, L0) + margin"""
        c, Wf, Z = fields; Ni, Li = N1 + 1, max(L1, L0) + margin; odd = np.arange(-Li, Li + 1); odd = odd[odd % 2 == 1]; ev = np.arange(-Li, Li + 1); ev = ev[ev % 2 == 0]
        cl = s.toep(c, N1, L1, 1, Ni - 1, Li, 1); j = np.arange(Ni)[:, None]; b = (2 * (j + 1) / (2 * j + 2 + 1j * odd[None] * w) / s.rho).ravel(); r = len(odd)
        T = s.toep(c, Ni, Li, 1, N0, L0, 1); I = s.toep(Y, Ni, Li, 0, N0, L0, 1); k = np.zeros_like(I); q = len(ev); i = np.arange(1, Ni + 1)[:, None] * np.ones(q)[None]; k[q:] = I[:-q] * (s.rho / 2 / i.ravel())[:, None]
        T = T + s.toep(Wf, Ni, Li, 1, Ni, Li, 0) @ k; out = cl @ (b[:, None] * T[r:]) + s.toep(conv2(c, Z, s.N, s.L), N1, L1, 1, Ni, Li, 0) @ k
        m = np.arange(-L1, L1 + 1); m = m[m % 2 == 1]; return (1 / (2 * np.arange(N1 + 1)[:, None] + 1 + 1j * m[None] * w)).ravel()[:, None] * out


class Fld:
    """sum f_(j,mu) with |mu| <= L, j <= N as one acb_poly in t^(j S + mu + L), and a bound e of the norm of what is left out"""
    S = 2 * 640 + 1

    def __init__(s, p, N, L, e=0.0): s.p, s.N, s.L, s.e = p, N, L, e

    @staticmethod
    def of(a, L, e=0.0):
        """from a list of rows of length 2 L + 1"""
        c = []
        for r in a: c += list(r) + [acb(0)] * (Fld.S - len(r))
        return Fld(acb_poly(c), len(a) - 1, L, e)

    def rows(s): c = s.p.coeffs(); c += [acb(0)] * ((s.N + 1) * s.S - len(c)); return [c[j * s.S:j * s.S + 2 * s.L + 1] for j in range(s.N + 1)]

    def norm(s): return up(sum((abs(x) for x in s.p.coeffs()), arb(0))) + s.e

    def cut(s, N, L):
        """drop powers above N and harmonics above L into the remainder"""
        if N >= s.N and L >= s.L: return s
        r = s.rows(); out = arb(0); d = max(0, s.L - L); keep = []
        for j, q in enumerate(r):
            if j > N: out += sum((abs(x) for x in q), arb(0)); continue
            if d: out += sum((abs(x) for x in q[:d] + q[len(q) - d:]), arb(0)); q = q[d:len(q) - d]
            keep.append(q)
        return Fld.of(keep, min(L, s.L), s.e + up(out))

    def __mul__(s, t):
        assert 2 * (s.L + t.L) < s.S; e = s.e * t.norm() + t.e * s.norm(); return Fld(s.p * t.p, s.N + t.N, s.L + t.L, e * (1 + 1e-12))

    def floats(s):
        """float64 midpoints (power, harmonic) and the norm of what they miss"""
        r = s.rows(); a = np.array([[complex(x.mid()) for x in q] for q in r]); d = arb(0)
        for q, b in zip(r, a):
            for x, y in zip(q, b): d += abs(x - acb(float(y.real), float(y.imag)))
        return a, up(d) + s.e

    def tail(s, l):
        """the norm of the harmonics above l"""
        return up(sum((abs(x) for q in s.rows() for i, x in enumerate(q) if abs(i - s.L) > l), arb(0))) + s.e


def integral(f, rho): r = f.rows(); L = f.L; return Fld.of([[acb(0)] * (2 * L + 1)] + [[x * rho / (j + 1) for x in q] for j, q in enumerate(r)], L, f.e * float(rho) * (1 + 1e-12))
def scale(f, a): return Fld(f.p * a, f.N, f.L, f.e * up(abs(a)) * (1 + 1e-12))


def exponential(q, N, L, s=5, d=4, blocks=5):
    """exp(q) kept to N, L: the Taylor polynomial of exp(q / 2^s) of degree d * blocks - 1, grouped by powers of q^d, then s squarings"""
    q = scale(q, acb(1) / 2 ** s); wide = lambda f: Fld.of([[acb(0)] * (L - f.L) + list(r) + [acb(0)] * (L - f.L) for r in f.rows()], L, f.e) if f.L < L else f; q = wide(q).cut(N, L)
    pw = [Fld(acb_poly([0] * L + [1]), 0, L), q]                                        # the constant 1 sits at harmonic 0, index L
    while len(pw) <= d: pw.append((pw[-1] * q).cut(N, L))
    n = q.norm(); f = [arb(1)]
    for k in range(1, d * blocks + 1): f.append(f[-1] * k)
    def group(b): c = [1 / f[b * d + k] for k in range(d)]; return Fld(sum((pw[k].p * acb(c[k]) for k in range(1, d)), pw[0].p * acb(c[0])), N, L, sum(pw[k].e * up(c[k]) for k in range(d)) * (1 + 1e-12))
    out = group(blocks - 1)
    for b in range(blocks - 2, -1, -1): m = (out * pw[d]).cut(N, L); g = group(b); out = Fld(m.p + g.p, N, L, m.e + g.e)
    out.e += n ** (d * blocks) / up(f[d * blocks]) * np.exp(n) * 1.01
    for _ in range(s): out = (out * out).cut(N, L)
    return out


def apply_A(f, w): r = f.rows(); return Fld.of([[x / acb(2 * j + 1, (i - f.L) * w) if x != 0 else x for i, x in enumerate(q)] for j, q in enumerate(r)], f.L, f.e)
def apply_B(f, w, rho): r = f.rows(); return Fld.of([[x * 2 * (j + 1) / acb(2 * j + 2, (i - f.L) * w) / rho if x != 0 else x for i, x in enumerate(q)] for j, q in enumerate(r[1:])], f.L, f.e / float(rho) * (1 + 1e-12))


def fields(Y, w, rho, N, L):
    q = scale(integral(Y * Y, rho), acb(1) / 4 if mutate != "square" else acb(1) / 8); c = exponential(q, N, L); W = (c * Y).cut(N, L); Z = apply_B(W, w, rho); return c, W, Z, (c * Z).cut(N, L)


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; J, M = int(a[1]), int(a[2]); fr = Fraction(kw.get("rho", "41/1024")); rho = arb(fr.numerator) / fr.denominator; rf = float(fr); t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True)
    Jc, Mc = int(kw.get("Jc", J)), int(kw.get("Mc", M)); assert Jc >= J and Mc >= M and (Mc - M) % 2 == 0
    N, L = Jc + int(kw.get("dN", 40)), Mc + int(kw.get("dL", 60)); M2 = int(kw.get("M2", M + 48)) // 2 * 2 + 1; Fld.S = 4 * max(L, 2 * Mc) + 3; KAPPA = float(kw.get("kappa", 1)); assert J < N
    s = Inner2(J, M, rf, N, L); full = np.zeros((Jc + 1, 2 * Mc + 1), complex)
    if a[0].endswith(".json"):
        o = json.load(open(a[0])); w = float(o["omega"]); g = rf / float(Fraction(o["rho"]))
        for j, m, x, y in o["Y"]:
            if j <= Jc and abs(m) <= Mc: full[j, m + Mc] = (x + 1j * y) * g ** j
    else:
        q, x = conv.load(a[0]); D, w = q.unpack(x); i, l = min(J, q.J) + 1, min(M, q.L); y = np.zeros((J + 1, 2 * M + 1), complex); y[:i, M - l:M + l + 1] = D[:i, q.L - l:q.L + l + 1] * ((rf / q.rho) ** np.arange(i))[:, None]
        y, w, _ = P.newton(s, y, w, it=3); full[:J + 1, Mc - M:Mc + M + 1] = y
    y = full[:J + 1, Mc - M:Mc + M + 1].copy(); m = np.arange(-M, M + 1); odd = m % 2 == 1; mo = m[odd]; n = (J + 1) * len(mo)
    # the centre: real, refined with the float inverse until the residual on the block is far below its norm's inverse
    k0 = [int(np.nonzero(mo == v)[0][0]) for v in (-1, 1)]; g = np.concatenate([np.arange(n).reshape(J + 1, -1)[:, ::-1].ravel(), [n]]); margin = int(kw.get("margin", 48))
    def mkX(Yc, wv):
        """the inverse of the block's Jacobian at the centre Yc (float64, all its powers and harmonics), made symmetric under the reflection"""
        f, fl = s.F(Yc, wv, True); Jm = np.zeros((n + 1, n + 1), complex); Jm[:n, :n] = np.eye(n) - s.Kn(Yc, wv, fl, J, M, J, M, margin); Jm[:n, n] = P.block(s.dw(wv, fl, J, M), M); Jm[n, k0] = 1
        X = np.linalg.inv(Jm); X = (X + X[np.ix_(g, g)].conj()) / 2; return X * 2.1 if mutate == "inverse" else X
    s = Inner2(J, M, rf, N, L); X = mkX(full, w); say("inverse of the block:", n + 1)
    dm = Mc - M; o1 = (Mc + 1) % 2; Ya = [[acb(float(v.real), float(v.imag)) for v in p] for p in full]; w = arb(float(w))
    def defect(): Y = Fld.of(Ya, Mc); f = fields(Y, w, rho, N, L); AG = apply_A(f[3], w); r = AG.rows(); return Y, f, AG, r, [[(Y0 - v) for Y0, v in zip(p, q[L - Mc:L + Mc + 1])] for p, q in zip(Ya, r)]
    inblock = lambda big: [z for p in big[:J + 1] for z in p[dm:dm + 2 * M + 1][(M + 1) % 2::2]]
    last = np.inf
    for it in range(int(kw.get("its", 60))):
        Ya = [[((r[i] + r[2 * Mc - i].conjugate()) / 2).mid() if (i - Mc) % 2 else acb(0) for i in range(2 * Mc + 1)] for r in Ya]; Ya[0][Mc + 1] = acb(0, Ya[0][Mc + 1].imag); Ya[0][Mc - 1] = -Ya[0][Mc + 1]
        Y, (c, W, Z, G), AG, r, big = defect(); size = up(sum((abs(v) for p in big for v in p), arb(0))); say(f"centre {it}: |F| {size:.1e}")
        if size < float(kw.get("goal", 1e-26)) or it > 6 and size > last / 1.5: break
        if it == int(kw.get("refresh", 3)): X = mkX(np.array([[complex(z.mid()) for z in p] for p in Ya]), float(w)); say("inverse of the block again")
        last = size; d = X @ np.array([complex(z.mid()) for z in inblock(big)] + [0]); k = 0
        for j in range(Jc + 1):
            for i in range(o1, 2 * Mc + 1, 2):
                if j <= J and dm <= i <= dm + 2 * M: Ya[j][i] = Ya[j][i] - acb(float(d[k].real), float(d[k].imag)); k += 1
                else: Ya[j][i] = Ya[j][i] - big[j][i]
        w = (w - arb(float(d[n].real))).mid()
    X = mkX(np.array([[complex(z.mid()) for z in p] for p in Ya]), float(w)); say("inverse of the block at the final centre")
    if mutate == "shift": w = w + arb(1e-6); Y, (c, W, Z, G), AG, r, big = defect()
    if "save" in kw: json.dump(dict(rho=str(fr), omega=w.str(60, radius=False), Y=[[j, i - Mc, float(z.real), float(z.imag)] for j, p in enumerate(Ya) for i, z in enumerate(p) if (i - Mc) % 2 and abs(complex(z)) > 1e-40]), open(kw["save"], "w"))
    if kw.get("stop") == "centre": say("centre saved"); return 0
    # R = |X' F(x0)|: the block through X, the rest as it is
    out = up(sum((abs(v) for j, p in enumerate(r) for i, v in enumerate(p) if j > Jc or abs(i - L) > Mc), arb(0)) + sum((abs(v) for j, p in enumerate(big) for i, v in enumerate(p) if j > J or abs(i - Mc) > M), arb(0))); wx = np.abs(X).copy(); wx[n] *= KAPPA; col = wx.sum(0) * (1 + 1e-10); Xn = max(1.0, col.max()); wf = up(w)
    R = float((col[:n] * np.array([up(abs(z)) for z in inblock(big)])).sum()) * 1.001 + out + AG.e * Xn
    nY, nc, nW, nG = Y.norm(), c.norm(), W.norm(), G.norm(); say(f"rho {rf:.6f} J {J} M {M}: |Y| {nY:.3f}, |c| {nc:.4f}, |cY| {nW:.3f}, |cZ| {nG:.3f}, |X| {Xn:.2e}; left out: c {c.e:.0e}, cZ {G.e:.0e}; defect outside the block {out:.2e}; R {R:.2e}")
    # Z, the columns: j <= J + 1 and 0 < mu <= M2 (mu < 0 by symmetry) from float matrices, with the cuts bounded by the fields' tails
    cf, ec = c.floats(); Wf_, eW = W.floats(); Gf, eG = G.floats(); yf, eY = Y.floats(); w0 = float(w); ew = up(w - arb(w0)); Lm = M2 + int(kw.get("dm", 34)); N1 = J + int(kw.get("d1", 24)); g4 = lambda k: 4 * (k + 4) * U * 1.01; J1 = J + 1
    mu = lambda l, p: (lambda v: v[v % 2 == p])(np.arange(-l, l + 1)); mm, me = mu(Lm, 1), mu(Lm, 0); mi = mu(M2, 1); mi = mi[mi > 0]; q1, q0 = len(mm), len(me)
    # the near columns, in chunks: V = A (GG k + cl T), T = b (T0 + TW k)[powers 1..], as in nk_cert.py, without ever holding a whole matrix
    nr, nk_ = (N1 + 1) * q1, (N1 + 2) * q0; jj, mj = np.repeat(np.arange(N1 + 1), q1), np.tile(mm, N1 + 1); b = 2 * (jj + 1) / (2 * jj + 2 + 1j * mj * w0) / rf
    inb = (jj <= J) & (abs(mj) <= M); A = 1 / (2 * jj + 1 + 1j * mj * w0); wt = np.ones(len(jj)); wt[inb] = col[:n]; wa = wt * abs(A)
    ji, mc = np.repeat(np.arange(J1 + 1), len(mi)), np.tile(mi, J1 + 1); inside = (ji <= J) & (mc <= M); pos = {(j, v): i for i, (j, v) in enumerate(zip(np.repeat(np.arange(J + 1), len(mo)), np.tile(mo, J + 1)))}
    pe, he = np.repeat(np.arange(N1 + 2), q0), np.tile(me, N1 + 2); rp = max(1, int(kw.get("rr", 1500)) // q1); chunks = [(a0, min(a0 + rp, N1 + 1)) for a0 in range(0, N1 + 1, rp)]; rows = lambda a0, a1: slice(a0 * q1, a1 * q1)
    r1 = np.zeros(nr); uG = np.zeros(nk_); uW = np.zeros(nk_)
    for a0, a1 in chunks:                                                                                        # r1 = wa |cl|, uG = wa |GG|
        r_ = rows(a0, a1); r1 += wa[r_] @ np.abs(tg(cf, jj[r_], mj[r_], jj, mj)); uG += wa[r_] @ np.abs(tg(Gf, jj[r_], mj[r_], pe, he))
    for a0, a1 in chunks:                                                                                        # uW = (r1 |b|) |TW[q1:]|
        r_ = rows(a0, a1); uW += (r1 * abs(b))[r_] @ np.abs(tg(Wf_, jj[r_] + 1, mj[r_], pe, he))
    ncol = len(ji); cc = int(kw.get("cc", 1600)); Zc = np.zeros(ncol); rnd = np.zeros(ncol); t_ = time.time()
    for c0 in range(0, ncol, cc):
        c1 = min(c0 + cc, ncol); pb, hb = ji[c0:c1], mc[c0:c1]; k = np.zeros((nk_, c1 - c0), complex)
        k[q0:] = tg(yf, pe[:nk_ - q0], he[:nk_ - q0], pb, hb) * np.repeat(rf / 2 / np.arange(1, N1 + 2), q0)[:, None]; ak = np.abs(k)
        T = np.zeros((nr, c1 - c0), complex)
        for a0, a1 in chunks: r_ = rows(a0, a1); T[r_] = b[r_, None] * (tg(cf, jj[r_] + 1, mj[r_], pb, hb) + tg(Wf_, jj[r_] + 1, mj[r_], pe, he) @ k)
        Vin = np.zeros((n, c1 - c0), complex); out = np.zeros(c1 - c0); bi = np.nonzero(inb)[0]
        for a0, a1 in chunks:
            r_ = rows(a0, a1); V = tg(Gf, jj[r_], mj[r_], pe, he) @ k + tg(cf, jj[r_], mj[r_], jj, mj) @ T; V *= A[r_, None]; m_ = inb[r_]
            Vin[np.searchsorted(bi, np.arange(r_.start, r_.stop)[m_])] = -V[m_]; out += np.abs(V[~m_]).sum(0)
        rnd[c0:c1] = g4(nk_) * (uG @ ak) + (g4(nr) + 1e-14) * (r1 @ np.abs(T)) + g4(nk_) * (uW @ ak); del k, ak, T
        ins = inside[c0:c1]; loc = np.nonzero(ins)[0]; idx = np.array([pos[a] for a in zip(pb[ins], hb[ins])], dtype=int); Vin[idx, loc] += 1; H = X[:, :n] @ Vin; ph = np.isin(pb * 1000 + hb, [1]); H[:, ph] += X[:, n:n + 1]; H[idx, loc] -= 1
        H[:, ~ins] = X[:, :n] @ Vin[:, ~ins]; aH = np.abs(H); aH[n] *= KAPPA; Zc[c0:c1] = aH.sum(0) + out + g4(n + 2) * ((col[:n] @ np.abs(Vin)) + col[n]) + 1e-14; say(f"columns {c0}-{c1} of {ncol}: {time.time() - t_:.0f} s")
    Zc = Zc + rnd * 1.01; say("matrices", nr, nk_, ncol)
    # what moves far: every entry of K is at most (|c|*|c|/rho + |c|*|W|*|Y|/2 + (rho/2) |cZ|*|Y|) at its shift, times |A|, * the convolution of the profiles by harmonic (or power)
    def profile(f, axis):
        if axis == 0: return np.abs(f).sum(1)
        return np.abs(f).sum(0)
    def spread(axis, parts):
        """tail(s): the sum of the profile of sum (factor times convolution) over the shifts beyond s"""
        size = max(sum((len(profile(f, axis)) - 1) // (2 if axis else 1) for f in g) for _, g in parts); tot = np.zeros(size + 1)
        for x, g in parts:
            v = np.ones(1)
            for f in g: v = np.convolve(v, profile(f, axis))
            if axis: h = len(v) // 2; v = np.concatenate([v[h:h + 1], v[h + 1:] + v[h - 1::-1]]) if h else v
            tot[:len(v)] += x * v
        w_ = np.concatenate([tot[::-1].cumsum()[::-1][1:], [0.0]]) * (1 + 1e-9) + 1e-30; return lambda s: w_[min(int(s), len(w_) - 1)] if s >= 0 else np.inf
    allk = [(1 / rf, (cf, cf)), (0.5, (cf, Wf_, yf)), (rf / 2, (Gf, yf))]; far, farj = spread(1, allk), spread(0, allk); first, onec = spread(1, [(1, (cf,)), (rf / 2, (Wf_, yf))]), spread(1, [(1, (cf,))]); tY, home = spread(1, [(1, (yf,))]), spread(1, [(1 / rf, (cf, Wf_)), (1, (Gf,))]); A0 = 1 / np.sqrt(1 + (w0 * (1 - 1e-12)) ** 2); XA = max(A0, (wt * abs(A)).max()) * (1 + 1e-12)
    cut = np.array([far(Lm - v) / (Lm * w0) + farj(N1 - j - 1) / (2 * N1 + 3) for j, v in zip(ji, mc)])                   # out of the box, so out of the block; the shift in the power is N1 - j or more
    back = np.tile(np.array([first(Lm - v) / rf * (XA * onec(Lm - M) + nc) + rf / 2 * tY(Lm - v) * (XA * home(Lm - M) + nc * nW / rf + nG) for v in mi]), J1 + 1)                                  # through a middle harmonic above Lm and back: into the block, or beside it; and through an even one
    op = nc * nc / rf + nc * nW * nY / 2 + rf / 2 * nG * nY; err = 1.01 * Xn * (2 * nc * ec / rf + (ec * nW * nY + nc * eW * nY + nc * nW * eY) / 2 + rf / 2 * (eG * nY + nG * eY) + 3 * op * (ew / w0 + 1e-14)); Zc = Zc + cut + back + err; z1, z2 = Zc[inside], Zc[~inside]
    a1, a2 = z1.argmax(), z2.argmax(); say(f"columns of the block: {z1.max():.4f} at j {ji[inside][a1]}, mu {mc[inside][a1]}; next to it (mu <= {M2}): {z2.max():.4f} at j {ji[~inside][a2]}, mu {mc[~inside][a2]}; of these rounding {rnd.max():.1e}, cuts {cut.max():.1e}, back {back.max():.1e}, the fields' errors {err:.1e}")
    for lo, hi in ((M + 1, M + 10), (M + 11, M + 30), (M + 31, M + 60), (M + 61, M2)):
        sel = ~inside & (mc >= lo) & (mc <= hi); say(f"    columns with mu in {lo}..{hi}: largest {Zc[sel].max():.4f}") if sel.any() else None
    high = nc * nc / rf / (2 * J + 3) + rf / 2 * nY / (J + 3) * (nc * nW / rf + nG) / (2 * J + 5)                                                        # j >= J + 2, every mu
    def beyond(s): a = (M2 + 2 - s) * w0; return nc * nc / rf * (1 / (2 * a) + 1 / a ** 2) + nc * nW * nY / 2 * (1 / (2 * a) + 1 / a ** 2) + rf / 2 * nY * nG / a + far(s) + first(s) * nc / rf / a + XA * far(M2 + 1 - M)
    wide = min(beyond(s) for s in range(4, M2 + 2 - M)) + err; high += err; say(f"what moves by more than 20, 40, 60, 80 harmonics: " + ", ".join(f"{far(s):.0e}" for s in (20, 40, 60, 80)))                         # |mu| > M2, j <= J + 1
    # the column of w: F_w = i mu A^2 (cZ) - A (c dB/dw W)
    im = lambda f, d: Fld.of([[x * acb(0, i - f.L) / acb(2 * j + d, (i - f.L) * w) if x != 0 else x for i, x in enumerate(q)] for j, q in enumerate(f.rows())], f.L, f.e / w0 * 1.01)
    f1, f2 = apply_A(im(G, 1), w).rows(), apply_A((c * im(Z, 2)).cut(N, L), w); eo = f2.e + G.e; f2 = f2.rows(); Fw = [[(x + y) for x, y in zip(p, q)] for p, q in zip(f1, f2)]; v = np.array([complex(z.mid()) for p in Fw[:J + 1] for z in p[L - M:L + M + 1][(M + 1) % 2::2]]); h = X[:, :n] @ v; h[n] -= 1; h = abs(h); h[n] *= KAPPA
    zw = (h.sum() + g4(n) * float(col[:n] @ abs(v)) + eo * Xn + 1e-13 * Xn + up(sum((abs(x) for j, p in enumerate(Fw) for i, x in enumerate(p) if j > J or abs(i - L) > M), arb(0)))) / KAPPA
    Z_ = max(z1.max(), z2.max(), high, wide, zw) * (1 + 1e-12); say(f"beyond j {J1}: {high:.4f}; beyond mu {M2}: {wide:.4f}; the column of w: {zw:.2e}   Z = {Z_:.4f}")
    # the second derivative on the ball, from the majorant |X' A| (1/rho) h(s) g(t), g = |c|^2 exp(rho(|Y| t + t^2/2)) (|Y| + t), h = (1 - s/w)^-2
    r = float(kw.get("r", 0)) or 2 * R / max(1e-3, 1 - Z_); y1 = nY + r; g = nc * nc * np.exp(rf * (nY * r + r * r / 2)) * y1; q = rf * y1 + 1 / y1; s0 = 1 / (1 - r / KAPPA / w0); C2 = XA / rf * max(g * (q * q + rf - 1 / y1 ** 2) * s0 ** 2, g * q * 2 / w0 * s0 ** 3 / KAPPA, g * 6 / w0 ** 2 * s0 ** 4 / KAPPA ** 2) * 1.0001
    left = R + (Z_ - 1) * r + C2 * r * r / 2; ok = left < 0 and Z_ + C2 * r < 1; Dl = 2 * arb.pi() / arb(w, r / KAPPA); say(f"|X' F''| {C2:.2e}; r {r:.2e}: R + (Z - 1) r + C r^2/2 = {left:.2e}, Z + C r = {Z_ + C2 * r:.4f}")
    print(f"{'CLOSES' if ok else 'DOES NOT CLOSE'}: J {J} M {M} rho {fr}: one solution within {r:.1e} of the centre; Delta = {Dl.str(25)}", flush=True); return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
