#!/usr/bin/env python3
"""q_ball.py: the contraction constant of E on its whole ball against the constant at its center (#361, proof/A_all_q_ball.md).

Fields of proof/A_all.md section 1 in float64, at a real e, written from the equations of nk_point.py's State alone. Norm of a field: the sum of
|f_(j,mu)| x^j exp(sigma|mu|) over the scaled coefficients, r = rho x. With t = e1 r, a = e r, X = |P - 2E|, Em = |E|, z = |Z|, m = |W|:
    q(E) = t X + (1 + t Em) a z m / 2                       what nk_point.py takes at the center E (times 1.02)
    Q(eps) = t (X + 2 eps + a (z1 - z)(z1 + z)/2) + (1 + t (Em + eps)) a z1 m g / 2,  g = exp(r eps/2),  z1 = z + m (g - 1)/r        (nk_point.py's s.q1)
    Lemma: q(E') <= Q(eps) for |E' - E| <= eps, and Q(eps)/q(E) <= 1 + max(2 eps/X, A),
           A = g (1 + phi) - 1 + t eps g (2 + 1.5 phi)/(1 + t Em),  phi = (m/z) eps g/2.

    q_ball.py check [--mutate=NAME]               random centers, weights and balls: the sampled rise never above the lemma's bound (exit 1 if it is)
    q_ball.py model POLY NODEFILE                 the fields at a node of a stored center against the norms the program stored (validation)
    q_ball.py rows POLY BOX N OUT.csv [--eps=...] the lemma's bound at every node, between them, and every weight (see main)
mutations of check: noadd (the additive term of Z left out), eps10 (the sampled ball ten times larger than the bound's), zw (the bound of W used for Z)
"""
import csv
import json
import os
import sys
from fractions import Fraction

import numpy as np

RHO = 41 / 1024
kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
SIGMAS = [round(v, 2) for v in np.arange(0.05, 0.9, 0.05)]
XS = [round(v, 2) for v in np.arange(1.05, 1.75, 0.05)]
WEIGHTS = [(0.0, 1.0)] + [(s, 1.0) for s in SIGMAS] + [(0.0, x) for x in XS]


class Ser:
    """series in u with coefficients in the harmonics |mu| <= L, scaled (a stored coefficient is f_j rho^j); products on a theta grid"""
    def __init__(s, N, L, rho=RHO):
        s.N, s.L, s.rho = N, L, rho; s.G = 1 << int(np.ceil(np.log2(4 * L + 4)))
        s.mu = np.arange(-L, L + 1); s.idx = s.mu % s.G

    def grid(s, F):
        a = np.zeros((F.shape[0], s.G), complex); a[:, s.idx] = F[:, :2 * s.L + 1]; return np.fft.ifft(a, axis=1) * s.G

    def coef(s, g):
        return np.fft.fft(g, axis=1)[:, s.idx] / s.G

    def mul(s, f, g):
        """Cauchy product in the power, the harmonics cut to L (the program's cut)"""
        a, b = s.grid(f), s.grid(g); h = np.zeros_like(a)
        for j in range(s.N + 1): h[j] = (a[:j + 1] * b[j::-1][:j + 1]).sum(0) if j else a[0] * b[0]
        return s.coef(h)

    def up(s, f):
        out = np.zeros_like(f); out[1:] = f[:-1] * s.rho; return out

    def expI(s, E):
        """c = exp(I E), I f = (1/2) int_0^u f: c_j = rho/(2j) sum_a E_a c_(j-1-a)"""
        a = s.grid(E); c = np.zeros_like(a); c[0] = 1.0
        for j in range(1, s.N + 1):
            c[j] = s.rho / (2 * j) * (a[:j] * c[j - 1::-1][:j]).sum(0); c[j] = s.grid(s.coef(c[j:j + 1]))[0]
        return s.coef(c)

    def B(s, W, w):
        j = np.arange(s.N + 1)[:, None]; b = 2 * (j + 1) / (2 * j + 2 + 1j * s.mu[None] * w) / s.rho; Z = np.zeros_like(W); Z[:-1] = b[:-1] * W[1:]; return Z

    def fields(s, Y, w, e, its=14):
        e1 = e / (1 - e); H = (1 / (1 + e1 * (2 * np.arange(s.N + 1) + 2)))[:, None]; YY = s.mul(Y, Y) / 2; E = YY.copy()
        for _ in range(its):
            c = s.expI(E); W = s.mul(c, Y); Z = s.B(W, w); P = YY + e / 2 * s.up(s.mul(Z, Z)); new = H * (P + e1 * s.up(s.mul(E, P - E)))
            if np.abs(new - E).sum() < 1e-15: E = new; break
            E = new
        c = s.expI(E); W = s.mul(c, Y); Z = s.B(W, w); P = YY + e / 2 * s.up(s.mul(Z, Z))
        return dict(Y=Y, c=c, W=W, Z=Z, G=s.mul(c, Z), E=E, P=P, e=e, e1=e1, w=w, defect=np.abs(H * (P + e1 * s.up(s.mul(E, P - E))) - E).sum())

    def norm(s, F, sigma=0.0, x=1.0, signed=True):
        """sum of |f_(j,mu)| x^j exp(sigma mu): the norm nk_point.py's State takes of the fields at the moved Y (signed), or exp(sigma |mu|) (the norm of Exact's table)"""
        w = (x ** np.arange(s.N + 1))[:, None] * np.exp(sigma * (s.mu if signed else np.abs(s.mu)))[None]; return float((np.abs(F) * w).sum())


def lemma(X, Em, z, m, t, a, r, eps, mut=None):
    """the bound of the lemma: Q(eps)/q at the center <= 1 + max(2 eps/X, A)"""
    g = np.exp(r * eps / 2); phi = m / z * eps * g / 2
    if mut == "zw": phi = (g - 1)                                    # Z grows by the factor of W
    A = g * (1 + phi) - 1 + t * eps * g * (2 + 1.5 * phi) / (1 + t * Em)
    if mut == "noadd": A = g - 1 + t * eps * g * 2 / (1 + t * Em)   # no additive term in Z
    return 1 + max(2 * eps / X, A)


def exactQ(X, Em, z, m, t, a, r, eps):
    """nk_point.py's s.q1 over the constant at the center, without the factors 1.02 and 1 + 1e-9"""
    g = np.exp(r * eps / 2); z1 = z + m * (g - 1) / r
    return (t * (X + 2 * eps + a * (z1 - z) * (z1 + z) / 2) + (1 + t * (Em + eps)) * a * z1 * m * g / 2) / (t * X + (1 + t * Em) * a * z * m / 2)


def cheb(s, K):
    t = [1.0, s]
    while len(t) < K: t.append(2 * s * t[-1] - t[-2])
    return t[:K]


class Center:
    """a stored center polynomial (rho, w, Y, Eh as Chebyshev series in s) on the box [a, b], as dense float64 arrays"""
    def __init__(s, path, a, b):
        o = json.load(open(path)); s.rho = float(Fraction(o["rho"])); s.a, s.b = Fraction(a), Fraction(b); s.w = [float(v) for v in o["w"]]
        s.Jc = max(v[0] for y in o["Y"] for v in y); s.Mc = max(abs(v[1]) for y in o["Y"] for v in y); s.N, s.L = s.Jc + 30, s.Mc + 44
        s.Y = np.zeros((len(o["Y"]), s.N + 1, 2 * s.L + 1), complex)
        for k, y in enumerate(o["Y"]):
            for v in y: s.Y[k, v[0], v[1] + s.L] = complex(v[2] + v[4], v[3] + v[5])
        s.K = len(s.w); s.ser = Ser(s.N, s.L, s.rho)

    def at(s, e):
        """(Y, w) at e"""
        c, h = (s.a + s.b) / 2, (s.b - s.a) / 2; x = float((Fraction(e) - c) / h); T = cheb(x, s.K)
        return np.tensordot(np.array(T), s.Y, 1), sum(t * v for t, v in zip(T, s.w)), x


def node(i, N):
    return Fraction(round(np.cos(np.pi * (2 * i + 1) / (2 * N)) * 2 ** 30), 2 ** 30)


def model(poly, a, b, N, i, keep):
    """the fields at node i against the norms the program stored for it"""
    C = Center(poly, a, b); e = (C.a + C.b) / 2 + (C.b - C.a) / 2 * node(i, N); Y, w, x = C.at(e); F = C.ser.fields(Y, w, float(e))
    n = json.load(open(keep))["row"]["n"]; sr = C.ser; out = []
    F["Y1"] = F["Y"] + F["e1"] * sr.up(sr.mul(F["E"], F["Y"])); F["Z1"] = F["e"] * sr.up(F["Z"] + F["e1"] * sr.up(sr.mul(F["E"], F["Z"]))); F["R1"] = F["e1"] * sr.up(F["P"] - 2 * F["E"])
    for k in ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1"):
        mine, theirs = sr.norm(F[k]), float(n[k]); out.append((k, mine, theirs, mine / theirs - 1))
        print(f"{k:3s} mine {mine:.8g}  stored {theirs:.8g}  ratio-1 {mine / theirs - 1:+.2e}")
    print("defect of E", F["defect"], "e", float(e), "w", w); return out


if __name__ == "__main__" and sys.argv[1] == "model":
    a = [v for v in sys.argv[2:] if not v.startswith("--")]; model(a[0], a[1], a[2], int(a[3]), int(a[4]), a[5])


def eps_max(f, cap=1.02):
    """the largest eps with f(eps) <= cap (f increasing), by bisection on a log scale"""
    lo, hi = 1e-16, 1e3
    if f(hi) <= cap: return hi
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if f(mid) <= cap: lo = mid
        else: hi = mid
    return lo


def point(job):
    """one e: the fields once, then the lemma at every weight"""
    poly, a, b, e, tag = job; C = Center(poly, a, b); Y, w, x = C.at(e); sr = C.ser; ef = float(e); F = sr.fields(Y, w, ef); e1 = F["e1"]; rho = C.rho; out = []
    D = sr.mul(F["P"] - 2 * F["E"], np.eye(1, 2 * sr.L + 1, sr.L, dtype=complex).repeat(sr.N + 1, 0) * 0 + 0) if False else F["P"] - 2 * F["E"]
    for sg, xx in WEIGHTS:
        X, Em, z, m = (sr.norm(v, sg, xx) for v in (D, F["E"], F["Z"], F["W"])); r = rho * xx; t = e1 * r; aa = ef * r; q0 = t * X + (1 + t * Em) * aa * z * m / 2
        eps = 1e-9 if (sg, xx) == (0.0, 1.0) else 1e-2; eps = eps * (100 if mutate == "eps100" else 1)
        L = lemma(X, Em, z, m, t, aa, r, eps); Q = exactQ(X, Em, z, m, t, aa, r, eps)
        out.append(dict(sigma=sg, x=xx, X=X, Em=Em, z=z, m=m, q0=q0, eps=eps, lemma=L, exact=Q, eps_max=eps_max(lambda v: lemma(X, Em, z, m, t, aa, r, v)), eps_max_exact=eps_max(lambda v: exactQ(X, Em, z, m, t, aa, r, v)), theta=m / z))
    return tag, ef, x, out
