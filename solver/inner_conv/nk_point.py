#!/usr/bin/env python3
"""nk_point.py: the certificate of nk_cert.py at one finite dimension D = n + 2 (or D = infinity), every harmonic (#361, proof/A_all.md).

With e = 1/n, e1 = e/(1 - e), I f = (1/2) int_0^u f, and Z = B(cY):
    F(Y, w) = (Y - A_e(c B(cY)), Y_(0,1) + Y_(0,-1)),  c = exp(I E),  E = H (P + e1 u E (P - E)),  P = (Y^2 + e u Z^2)/2,
    A_e = (1 + e(2j + 1))/(2j + 1 + i mu w),  B: u^(j+1) -> 2(j + 1)/(2j + 2 + i mu w) u^j,  H = 1/(1 + e1(2j + 2)).
Derivative along h:  d = H(Y1 h + Z1 dZ + R1 d),  dZ = B(W I d + c h),  dK = A_e(G I d + c dZ),
    Y1 = (1 + e1 u E) Y,  Z1 = e u (1 + e1 u E) Z,  R1 = e1 u (P - 2E),  W = cY,  G = cZ.
What the matrices leave out is bounded with weighted norms: a path that moves the harmonic by s in all costs exp(-sigma s) times the operator's bound
Op = |c|^2/rho + d0 (|c||W| + rho|G|)/2, d0 = (|Y1| + |Z1||c|/rho)/(1 - q), q = |Z1||W|/2 + |R1|, taken with the weights exp(sigma|mu|); powers likewise with x^j.

    nk_point.py START D J M [--rho=41/1024] [--Jc=J --Mc=M] [--M2=...] [--save=FILE.json] [--centre] [--mutate=...]      START: conv.py state or saved centre; D = inf allowed; --centre stops once the centre is saved"""
import json
import sys
import time
from fractions import Fraction

import numpy as np
from flint import acb, acb_poly, arb, ctx

import conv
from nk_cert import Fld, U, apply_B, exponential, integral, scale, up

ctx.prec = 128; Z0 = acb(0)
kw = dict((v[2:] + "=1").split("=")[:2] for v in sys.argv[1:] if v.startswith("--")); mutate = kw.get("mutate")
g4 = lambda k: 4 * (k + 4) * U * 1.01


def add(f, g, a=1, b=1):
    """a f + b g on the larger of the two boxes"""
    L, N = max(f.L, g.L), max(f.N, g.N); z = [Z0] * (2 * L + 1); pad = lambda r, l: r if l == L else [[Z0] * (L - l) + list(q) + [Z0] * (L - l) for q in r]; x, y = pad(f.rows(), f.L), pad(g.rows(), g.L); x += [z] * (N + 1 - len(x)); y += [z] * (N + 1 - len(y))
    return Fld.of([[p * a + q * b for p, q in zip(r, s)] for r, s in zip(x, y)], L, (f.e * up(arb(abs(a))) + g.e * up(arb(abs(b)))) * (1 + 1e-12))
def times_u(f, rho): return Fld.of([[Z0] * (2 * f.L + 1)] + [[x * rho for x in q] for q in f.rows()], f.L, f.e * up(rho))
def mid(f): return Fld.of([[x.mid() for x in q] for q in f.rows()], f.L)
def diagonal(f, d, bound=1.0): return Fld.of([[x * d(j, i - f.L) if x != 0 else x for i, x in enumerate(q)] for j, q in enumerate(f.rows())], f.L, f.e * bound * (1 + 1e-12))


class State:
    """the fields at (Y, w), all enclosures; E is solved by iteration and enclosed by its contraction"""
    def __init__(s, Y, w, e, rho, N, L, Eh=None, its=1, rigorous=False):
        s.Y, s.w, s.e, s.rho, s.N, s.L = Y, w, e, rho, N, L; e1 = s.e1 = e / (1 - e); YY = scale((Y * Y).cut(N, L), acb(1) / 2); s.YY = YY
        E = mid(add(YY, Eh)) if Eh is not None and e != 0 else mid(YY)                      # Eh = E - Y^2/2, of order e, is what a step may lag
        for _ in range(its if e != 0 else 0): E = mid(s.phi(E)[0])
        new, c, W, Z, P = s.phi(E); s.E, eps = E, 0.0; s.Eh = mid(add(new, YY, 1, -1)) if e != 0 else None
        if e == 0: s.E = YY; c = exponential(scale(integral(YY, rho), acb(1) / 2), N, L); W = (c * Y).cut(N, L); Z = apply_B(W, w, rho); P = YY
        elif rigorous:
            d = add(new, E, 1, -1).norm(); r = up(rho); q = 1.02 * up(e1) * r * (add(P, E, 1, -2).norm() + E.norm() * up(e) * r * Z.norm() * W.norm() / 2) + 1.02 * up(e) * r * Z.norm() * W.norm() / 2; eps = d / (1 - q); assert q < 0.9 and eps < 1e-9, (q, eps)
            s.eps, s.q = eps, q; s.E = Fld(E.p, E.N, E.L, eps); dc = c.norm() * np.expm1(r / 2 * eps) * 1.01; c.e += dc; W.e += dc * Y.norm() * 1.01; Z.e += dc * Y.norm() / r * 1.01; P.e += up(e) * r * (Z.norm() + 1) * dc * Y.norm() / r * 1.02
        s.c, s.W, s.Z, s.P = c, W, Z, P; s.G = (c * Z).cut(N, L); s.AG = diagonal(s.G, s.Ae, 1 + up(e))
    def Ae(s, j, m): return (1 + s.e * (2 * j + 1)) / acb(2 * j + 1, m * s.w)
    def phi(s, E):
        c = exponential(scale(integral(E, s.rho), acb(1) / 2), s.N, s.L); W = (c * s.Y).cut(s.N, s.L); Z = apply_B(W, s.w, s.rho)
        if s.e == 0: return s.YY, c, W, Z, s.YY
        P = add(s.YY, times_u((Z * Z).cut(s.N, s.L), s.rho), 1, s.e / 2).cut(s.N, s.L); X = add(P, times_u((E * add(P, E, 1, -1)).cut(s.N, s.L), s.rho), 1, s.e1).cut(s.N, s.L)
        return diagonal(X, lambda j, m: 1 / (1 + s.e1 * (2 * j + 2))), c, W, Z, P
    def derivative_fields(s):
        N, L = s.N, s.L; one = lambda f: add(f, times_u((s.E * f).cut(N, L), s.rho), 1, s.e1).cut(N, L) if s.e != 0 else f
        z = Fld.of([[Z0] * (2 * L + 1)], L); s.Y1 = one(s.Y); s.Z1 = scale(times_u(one(s.Z), s.rho), acb(s.e)).cut(N, L) if s.e != 0 else z; s.R1 = scale(times_u(add(s.P, s.E, 1, -2), s.rho), acb(s.e1)).cut(N, L) if s.e != 0 else z


class Matrices:
    """the derivative dK on the box j <= N1 + 1, |mu| <= Lm for the unit columns j <= J + 1, 0 < mu <= M2 and for w, by float64 products"""
    def __init__(s, st, J, M2, Lm, N1, tol):
        s.st, s.N1, s.Lm = st, N1, Lm; mu = lambda l, p: (lambda v: v[v % 2 == p])(np.arange(-l, l + 1)); s.o, s.v = mu(Lm, 1), mu(Lm, 0); s.mi = mu(M2, 1); s.mi = s.mi[s.mi > 0]; s.J1 = J + 1
        s.f, s.err = {}, {}
        for k in ("c", "W", "G", "Y1", "Z1", "R1", "Z"): s.f[k], s.err[k] = getattr(st, k).floats()
        w, e = float(st.w), float(st.e); s.w0, s.e0 = w, e; s.rf = r = float(st.rho); j = np.arange(N1 + 2)[:, None]; e1 = e / (1 - e)
        s.b = 2 * (j + 1) / (2 * j + 2 + 1j * s.o[None] * w) / r; s.a = (1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * s.o[None] * w); s.h = 1 / (1 + e1 * (2 * j + 2)); nc = (J + 2) * len(s.mi) + 1; s.nc = nc
        s.cols = (np.repeat(np.arange(J + 2), len(s.mi)), np.tile(s.mi, J + 2)); S_Z = np.zeros((N1 + 2, len(s.o), nc), complex); S_Y = np.zeros((N1 + 2, len(s.v), nc), complex)
        S_Z[:, :, :-1] = s.unit("c", s.o); S_Z = s.B(S_Z); S_Y[:, :, :-1] = s.unit("Y1", s.v)
        zf = s.box(s.f["Z"], s.o); S_Z[:, :, -1] = zf * (-1j * s.o[None] / (2 * j + 2 + 1j * s.o[None] * w)); S_Z[N1 + 1] = 0; H = s.h[:, :, None]; d = H * S_Y; s.m_it, s.rem = 0, 0.0; q = Norms(s, extra=True).q if e else 0
        def rest(d): k = s.I(d); return k, S_Z + s.B(s.mul("W", s.o, s.v, k))
        while e:                                                                             # what is left after the last step is at most q/(1 - q) times that step
            k, dZ = rest(d); new = H * (S_Y + s.mul("Z1", s.v, s.o, dZ) + s.mul("R1", s.v, s.v, d)); s.rem = float(np.abs(new - d).sum((0, 1)).max()) * q / (1 - q) * 1.001 if q < 1 else np.inf; d = new; s.m_it += 1
            if s.rem < tol or s.m_it >= 12: break
        k, dZ = rest(d); V = s.mul("G", s.o, s.v, k) + s.mul("c", s.o, s.o, dZ); V *= s.a[:, :, None]; gf = s.box(s.f["G"], s.o); V[:, :, -1] += -1j * s.o[None] / (2 * j + 1 + 1j * s.o[None] * w) * s.a * gf; s.V = V[:N1 + 1].reshape((N1 + 1) * len(s.o), nc)
        s.jr, s.mr = np.repeat(np.arange(N1 + 1), len(s.o)), np.tile(s.o, N1 + 1); s.ar = np.abs(s.a[:N1 + 1]).ravel()
    def box(s, f, r):
        h = f.shape[1] // 2; out = np.zeros((s.N1 + 2, len(r)), complex); n = min(s.N1 + 2, len(f)); ok = abs(r) <= h; out[:n, ok] = f[:n][:, r[ok] + h]; return out
    def toep(s, name, ra, rb):
        f = s.f[name]; h = f.shape[1] // 2; m = ra[:, None] - rb[None]; ok = abs(m) <= h; n = min(s.N1 + 2, len(f)); return [np.where(ok, f[d][np.clip(m + h, 0, 2 * h)], 0) for d in range(n)]
    def unit(s, name, ra):
        """the products with the unit columns"""
        T = s.toep(name, ra, s.mi); out = np.zeros((s.N1 + 2, len(ra), s.J1 + 1, len(s.mi)), complex)
        for j in range(s.J1 + 1):
            for d in range(min(len(T), s.N1 + 2 - j)): out[j + d, :, j] = T[d]
        return out.reshape(s.N1 + 2, len(ra), -1)
    def mul(s, name, ra, rb, X):
        T = s.toep(name, ra, rb); out = np.zeros((s.N1 + 2, len(ra), X.shape[2]), complex)
        for d, t in enumerate(T):
            if t.any(): out[d:] += np.matmul(t, X[:s.N1 + 2 - d])
        return out
    def B(s, X): out = np.zeros_like(X); out[:-1] = s.b[:-1, :, None] * X[1:]; return out
    def I(s, X): out = np.zeros_like(X); out[1:] = X[:-1] * (s.rf / 2 / np.arange(1, s.N1 + 2))[:, None, None]; return out


class Norms:
    """the scalars q, d0, Op of the docstring from weighted norms of the float fields"""
    def __init__(s, mt, sigma=0.0, x=1.0, extra=False):
        n = {k: float((np.abs(f) * (x ** np.arange(len(f)))[:, None] * np.exp(sigma * abs(np.arange(f.shape[1]) - f.shape[1] // 2))[None]).sum()) * (1 + 1e-9) + (mt.err[k] if extra else 0) for k, f in mt.f.items()}
        r = mt.rf * x; s.n, s.r = n, r; s.q = n["Z1"] * n["W"] / 2 + n["R1"]; s.d0 = (n["Y1"] + n["Z1"] * n["c"] / r) / (1 - s.q) if s.q < 1 else np.inf; s.back = (n["c"] * n["W"] + r * n["G"]) / 2; s.op = n["c"] ** 2 / r + s.d0 * s.back
        s.opz = n["c"] + n["Z1"] / (1 - s.q) * s.back if s.q < 1 else np.inf


def pack(f): return [[j, i - f.L, float(z.real), float(z.imag)] for j, p in enumerate(f.rows()) for i, z in enumerate(p) if abs(complex(z)) > 1e-40]


def main():
    t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True); a = [v for v in sys.argv[1:] if not v.startswith("--")]; J, M = int(a[2]), int(a[3]); fr = Fraction(kw.get("rho", "41/1024")); rho = arb(fr.numerator) / fr.denominator; rf = float(fr)
    ef = Fraction(0) if a[1] == "inf" else 1 / (Fraction(a[1]) - 2); e = arb(ef.numerator) / ef.denominator; Jc, Mc = int(kw.get("Jc", J)), int(kw.get("Mc", M)); N, L = Jc + int(kw.get("dN", 30)), Mc + int(kw.get("dL", 44)); Fld.S = 4 * max(L, 2 * Mc) + 3
    M2 = int(kw.get("M2", M + 58)) // 2 * 2 + 1; Lm = M2 + int(kw.get("dm", 30)); N1 = J + int(kw.get("d1", 24)); tol = float(kw.get("tol", 2e-9))
    full = np.zeros((Jc + 1, 2 * Mc + 1), complex); Eh = None
    if a[0].endswith(".json"):
        o = json.load(open(a[0])); w = float(o["omega"]); g = rf / float(Fraction(o["rho"]))
        for j, m, x, y in o["Y"]:
            if j <= Jc and abs(m) <= Mc: full[j, m + Mc] = (x + 1j * y) * g ** j
        if o.get("Eh") and e != 0:
            k = float(e) * (float(Fraction(o["D"])) - 2); h = [[Z0] * (2 * L + 1) for _ in range(N + 1)]                    # E - Y^2/2 is close to linear in e
            for j, m, x, y in o["Eh"]:
                if j <= N and abs(m) <= L: h[j][m + L] = acb(x, y) * (g ** j * k)
            Eh = Fld.of(h, L)
    else:
        q, x = conv.load(a[0]); D, w = q.unpack(x); i, l = min(Jc, q.J) + 1, min(Mc, q.L); full[:i, Mc - l:Mc + l + 1] = D[:i, q.L - l:q.L + l + 1] * ((rf / q.rho) ** np.arange(i))[:, None]
    Ya = [[acb(float(v.real), float(v.imag)) for v in p] for p in full]; w = arb(float(w)); mo = np.arange(-M, M + 1); mo = mo[mo % 2 == 1]; n = (J + 1) * len(mo); dm = Mc - M; o1 = (Mc + 1) % 2
    def real(Ya): Ya = [[((r[i] + r[2 * Mc - i].conjugate()) / 2).mid() if (i - Mc) % 2 else Z0 for i in range(2 * Mc + 1)] for r in Ya]; Ya[0][Mc + 1] = acb(0, Ya[0][Mc + 1].imag); Ya[0][Mc - 1] = -Ya[0][Mc + 1]; return Ya
    def defect(Eh, rig=False): st = State(Fld.of(Ya, Mc), w, e, rho, N, L, Eh, rigorous=rig, its=2 if rig else 0); r = st.AG.rows(); return st, r, [[(y - v) for y, v in zip(p, q[L - Mc:L + Mc + 1])] for p, q in zip(Ya, r)]
    inblock = lambda big: [z for p in big[:J + 1] for z in p[dm:dm + 2 * M + 1][(M + 1) % 2::2]]; Ya = real(Ya); st, r, big = defect(Eh); st.derivative_fields()
    # the approximate inverse, from the matrices at the start
    def inverse(mt):
        jj, m = mt.cols; inside = (jj <= J) & (m <= M); inb = (mt.jr <= J) & (abs(mt.mr) <= M); K = mt.V[inb]; p = np.nonzero(inside)[0]; full = np.zeros((n + 1, n + 1), complex); half = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(np.repeat(np.arange(J + 1), len(mo)), np.tile(mo, J + 1)))}
        g = np.arange(n).reshape(J + 1, -1)[:, ::-1].ravel()                                # the reflection mu -> -mu of the rows
        for i in p: k = half[(int(jj[i]), int(m[i]))]; k2 = half[(int(jj[i]), -int(m[i]))]; full[:n, k] = -K[:, i]; full[:n, k2] = -K[g, i].conj()
        full[:n, n] = -K[:, -1]; full[np.arange(n), np.arange(n)] += 1; full[n, [half[(0, 1)], half[(0, -1)]]] = 1; X = np.linalg.inv(full); g = np.append(g, n); return (X + X[np.ix_(g, g)].conj()) / 2, inb, inside, half
    X, inb, inside, half = inverse(Matrices(st, J, M, max(M + 14, 41), J + 6, 1e-3)); say("inverse of the block:", n + 1)
    past = [np.inf] * 3                                                                      # the lag of E makes the steps gain in pairs
    for it in range(int(kw.get("its", 60))):
        size = up(sum((abs(v) for p in big for v in p), arb(0))); say(f"centre {it}: |F| {size:.1e}  Delta {float(2 * arb.pi() / w):.17g}")
        if size < float(kw.get("goal", 1e-14)) or it > 8 and size > past[-3] / 1.3: break
        past.append(size); d = X @ np.array([complex(z.mid()) for z in inblock(big)] + [0]); k = 0
        for j in range(Jc + 1):
            for i in range(o1, 2 * Mc + 1, 2):
                if j <= J and dm <= i <= dm + 2 * M: Ya[j][i] = Ya[j][i] - acb(float(d[k].real), float(d[k].imag)); k += 1
                else: Ya[j][i] = Ya[j][i] - big[j][i]
        w = (w - arb(float(d[n].real))).mid(); Ya = real(Ya); st, r, big = defect(st.Eh)
    if mutate == "shift": w = w + arb(1e-6)
    st, r, big = defect(st.Eh, True); st.derivative_fields()
    if "save" in kw: json.dump(dict(rho=str(fr), D=a[1], omega=w.str(50, radius=False), Eh=pack(st.Eh) if e != 0 else [], Y=[[j, i - Mc, float(z.real), float(z.imag)] for j, p in enumerate(Ya) for i, z in enumerate(p) if (i - Mc) % 2 and abs(complex(z)) > 1e-40]), open(kw["save"], "w"))
    if "centre" in kw: return 0
    out = up(sum((abs(v) for j, p in enumerate(r) for i, v in enumerate(p) if j > Jc or abs(i - L) > Mc), arb(0)) + sum((abs(v) for j, p in enumerate(big) for i, v in enumerate(p) if j > J or abs(i - Mc) > M), arb(0)))
    mt = Matrices(st, J, M2, Lm, N1, tol); X, inb, inside, half = inverse(mt); jj, mc = mt.cols; X = X * 2.1 if mutate == "inverse" else X                     # the inverse at the final centre
    col = np.abs(X).sum(0) * (1 + 1e-10); Xn = max(1.0, col.max()); R = float((col[:n] * np.array([up(abs(z)) for z in inblock(big)])).sum()) * 1.001 + out + st.AG.e * Xn
    wt = np.ones(len(mt.jr)); wt[inb] = col[:n]; w0, e0 = mt.w0, mt.e0; Amax = 1 / np.sqrt(1 + (w0 * 0.999999) ** 2) + e0; XA = max(Amax, (wt * mt.ar).max()) * (1 + 1e-12)
    b0 = Norms(mt); say(f"D {a[1]} rho {rf:.6f} J {J} M {M}, centre {Jc}, {Mc}: |Y| {st.Y.norm():.3f} |c| {b0.n['c']:.4f} |E| {st.E.norm():.2f} |X'| {Xn:.2e} |X'A| {XA:.2e}; q {b0.q:.2e} ({mt.m_it} steps, {mt.rem:.0e} left), E within {getattr(st, 'eps', 0):.0e}; Op {b0.op:.1f}; defect outside the block {out:.2e}; R {R:.2e}")
    V = mt.V; Vin = -V[inb]; idx = np.array([half[(int(x), int(y))] for x, y in zip(jj[inside], mc[inside])]); ci = np.nonzero(inside)[0]; Vin[idx, ci] += 1; H = X[:, :n] @ Vin; H[:, np.nonzero((jj == 0) & (mc == 1))[0]] += X[:, n:n + 1]; H[idx, ci] -= 1; H[n, -1] -= 1
    Zc = np.abs(H).sum(0) + np.abs(V[~inb]).sum(0) + g4(n + 2) * ((col[:n] @ np.abs(Vin)) + col[n]) + 1e-14; big_ = Norms(mt, extra=True); rel = lambda A, B, d: (A - B) + 1e-13 * A + d
    err = XA * (abs(big_.op - b0.op) + b0.op * (1e-13 + 2 * up(w - arb(w0)) / w0 + g4(len(mt.jr)) * (2 * mt.m_it + 6)) + mt.rem * b0.back)
    sig = [Norms(mt, sigma=s) for s in np.arange(0.05, 0.9, 0.05)]; sg = np.arange(0.05, 0.9, 0.05); xs = np.arange(1.05, 1.75, 0.05); pw = [Norms(mt, x=x) for x in xs]
    moved = lambda s, what="op": min(getattr(b, what) * np.exp(-g * s) if b.q < 1 else np.inf for g, b in zip(sg, sig)); raised = lambda k, what="op": min(getattr(b, what) * x ** -float(k) if b.q < 1 else np.inf for x, b in zip(xs, pw)); aN = 1 / (2 * N1 + 3) + e0
    cut = np.array([Amax * moved(Lm + 1 - m) + XA * moved(2 * Lm + 2 - m - M) + aN * raised(N1 + 1 - j) for j, m in zip(jj, mc)]); Zc[:-1] += cut + err; z1, z2 = Zc[:-1][inside], Zc[:-1][~inside]; a1, a2 = z1.argmax(), z2.argmax()
    # the column of w: its source is Z' = -i mu/(2j + 2 + i mu w) Z, of modulus at most |Z|/w; what of it and of G lies outside the box
    zf, gf = mt.f["Z"], mt.f["G"]; lost = lambda f: float(np.abs(f).sum() - np.abs(mt.box(f, mt.o)[:N1 + 1]).sum()) + 1e-13 * float(np.abs(f).sum()); hz = lambda g: float((np.abs(zf) * np.exp(g * abs(np.arange(zf.shape[1]) - zf.shape[1] // 2))[None]).sum()) / w0; xz = lambda x: float((np.abs(zf) * (x ** np.arange(len(zf)))[:, None]).sum()) / w0
    zw = Zc[-1] + XA * b0.opz * lost(zf) / w0 + Amax * lost(gf) / w0 + min((Amax * np.exp(-g * (Lm + 1)) + XA * np.exp(-g * (2 * Lm + 2 - M))) * hz(g) * b.opz if b.q < 1 else np.inf for g, b in zip(sg, sig)) + aN * min(x ** -float(N1 + 1) * xz(x) * b.opz if b.q < 1 else np.inf for x, b in zip(xs, pw))
    zw += XA * ((big_.opz - b0.opz) * b0.n["Z"] / w0 + b0.opz * (mt.err["Z"] + mt.err["G"]) / w0 + (b0.opz * b0.n["Z"] + b0.n["G"]) / w0 * (1e-13 + 3 * up(w - arb(w0)) / w0 + g4(len(mt.jr)) * (2 * mt.m_it + 6)) + mt.rem * b0.back)
    high = (1 / (2 * J + 3) + e0) * (big_.n["c"] ** 2 / rf + big_.d0 * big_.back / (J + 3)) + err
    def beyond(s): x = (M2 + 2 - s) * w0; g = 1 / (2 * x) + 1 / x ** 2 + e0; return g * (big_.n["c"] ** 2 / rf + big_.d0 * big_.n["c"] * big_.n["W"] / 2) + (1 / x + e0) * big_.d0 * rf * big_.n["G"] / 2 + Amax * moved(s) + XA * moved(M2 + 2 - M)
    wide = min(beyond(s) for s in range(4, M2 + 2 - M)) + err; Z_ = max(z1.max(), z2.max(), high, wide, zw) * (1 + 1e-12)
    say(f"columns: block {z1.max():.4f} at j {jj[inside][a1]}, mu {mc[inside][a1]}; next to it {z2.max():.4f} at j {jj[~inside][a2]}, mu {mc[~inside][a2]} (cuts {cut.max():.1e}, errors {err:.1e}); j > {J + 1}: {high:.4f}; |mu| > {M2}: {wide:.4f}; w: {zw:.1e}   Z = {Z_:.4f}")
    # X' F''(x)(h, k) by Cauchy's estimate in s and t of x + s h + t k, each on a circle of radius (r2 - r)/2
    nY, nc, nZ, nE, ee, e1 = st.Y.norm(), st.c.norm(), st.Z.norm(), st.E.norm(), e0 * (1 + 1e-12), e0 / (1 - e0) * (1 + 1e-12)
    def sup(r2):
        y, k = nY + r2, 1 / (1 - r2 / w0); p = lambda y, z: y * y / 2 + ee * rf * z * z / 2; maj = lambda y, z, E: p(y, z) + e1 * rf * E * (p(y, z) + E); base = maj(nY, nZ, nE); step = lambda d: maj(y, nc * np.exp(rf * d / 2) * y / rf * k, nE + d) - base; d = 0.0
        for _ in range(200):
            d = step(d)
            if not d < 200: return np.inf
        d *= 1 + 1e-6; return XA * k * k * (nc * np.exp(rf * d / 2)) ** 2 / rf * y if step(d) <= d and (step(1.01 * d + 1e-9) - step(d)) < 0.0099 * d + 1e-9 else np.inf
    r = 2 * R / max(1e-3, 1 - Z_); C, r2 = min((4 * sup(x) / (x - r) ** 2 if x > 2 * r else np.inf, x) for x in np.geomspace(0.02, 2.5, 50)); left = R + (Z_ - 1) * r + C * r * r / 2; ok = left < 0 and Z_ + C * r < 1; Dl = 2 * arb.pi() / arb(w, r)
    say(f"|X' F''| <= {C:.2e} (r2 {r2:.2f}); r {r:.2e}: R + (Z - 1) r + C r^2/2 = {left:.2e}, Z + C r = {Z_ + C * r:.4f}")
    print(f"{'CLOSES' if ok else 'DOES NOT CLOSE'}: D {a[1]} J {J} M {M} rho {fr}: one solution within {r:.1e} of the centre; Delta = {Dl.str(25)}", flush=True); return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
