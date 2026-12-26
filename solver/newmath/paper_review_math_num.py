#!/usr/bin/env python3
"""Referee's own numbers for paper/math, in double precision (numerical evidence, no bounds): the map F and the operator K(lam) of its
Appendices A and E written again from Eqs. (5) to (8), as arrays [power, harmonic] with products by FFT.

  python3 paper_review_math_num.py CENTER.json [--second=FILE] [--mutate=half|energy]
 1 Newton from the stored center at e = 0, then at e = 1/2000, 1/998, 1/298 and 1/198: the periods of Tables I and II
 2 sup of c, e m^2 and |Y(0,1)| of Appendix D, the slope of Eq. (1)
 3 1 - K(lam) at lam = 0, 1, 2 (e = 0) and the winding number of det(1 - K(lam)) on the paper's rectangle; the third rate at e > 0
 4 the residual of h = Y_u - q (2T + 1 + omega d) Y and its first coefficient (38.2)
 5 with --second: the period of the second solution, the size of Y(0,1), the number of its growing modes, and Newton at small e
Controls, exit 1: half (lam left out of B), energy (the factor 1/4 of c = exp(1/4 int Y^2) taken as 1/8 through P)."""
import json
import sys

import numpy as np

opt = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--"))
arg = [v for v in sys.argv[1:] if not v.startswith("--")]
mut = opt.get("mutate", "")
bad = 0


def say(ok, t):
    global bad
    bad += not ok
    print(("ok    " if ok else "FAIL  ") + t, flush=True)


class Sys:
    """series with powers 0..J and harmonics -L..L, coefficients scaled by rho^j; unknown harmonics odd, |mu| <= M"""

    def __init__(s, J, M, L, rho, e):
        s.J, s.M, s.L, s.rho, s.e, s.e1 = J, M, L, rho, e, e / (1 - e)
        s.n1, s.n2 = 2 * (J + 1), 4 * L
        s.j = np.arange(J + 1)[:, None]
        s.mu = np.arange(-L, L + 1)[None]
        s.odd = [m for m in range(-M, M + 1) if m % 2]
        s.H = 1 / (1 + s.e1 * (2 * s.j + 2))

    def f(s, a): return np.fft.fft2(a, (s.n1, s.n2))
    def g(s, A): return np.fft.ifft2(A)[..., : s.J + 1, s.pick]

    @property
    def pick(s):                       # the harmonic m sits at column m + L of each factor, so m + 2L of a product
        return slice(s.L, 3 * s.L + 1)

    def mul(s, a, b): return s.g(s.f(a) * s.f(b))
    def I(s, a):                       # 1/2 int_0^u
        o = np.zeros_like(a); o[..., 1:, :] = a[..., :-1, :] * (s.rho / 2 / (s.j[:-1] + 1)); return o
    def up(s, a): o = np.zeros_like(a); o[..., 1:, :] = a[..., :-1, :] * s.rho; return o           # times u
    def A(s, w, lam=0): return (1 + s.e * (2 * s.j + 1)) / (2 * s.j + 1 + lam + 1j * s.mu * w)
    def B(s, a, w, lam=0):
        lam = 0 if mut == "half" else lam
        o = np.zeros_like(a, dtype=complex); o[..., :-1, :] = a[..., 1:, :] / s.rho; return o * 2 * (s.j + 1) / (2 * s.j + 2 + lam + 1j * s.mu * w)

    def exp(s, a):                     # exp of a series without constant term, by its ODE: c' = a' c
        c = np.zeros_like(a, dtype=complex); c[0, s.L] = 1; da = a * s.j
        for k in range(1, s.J + 1):
            t = np.zeros(2 * s.L + 1, complex)
            for i in range(1, k + 1): t += np.convolve(da[i], c[k - i])[s.L: 3 * s.L + 1]
            c[k] = t / k
        return c

    def fields(s, Y, w):
        E = s.mul(Y, Y) / 2 * s.H * (0.5 if mut == "energy" else 1)
        for _ in range(60 if s.e else 1):
            c = s.exp(s.I(E)); W = s.mul(c, Y); Z = s.B(W, w); P = (s.mul(Y, Y) * (0.5 if mut == "energy" else 1) + s.e * s.up(s.mul(Z, Z))) / 2
            N = s.H * (P + s.e1 * s.up(s.mul(E, P - E))); step = abs(N - E).sum(); E = N
            if step < 1e-15 * abs(E).sum(): break
        c = s.exp(s.I(E)); W = s.mul(c, Y); Z = s.B(W, w)
        return dict(Y=Y, w=w, E=E, c=c, W=W, Z=Z, P=P, G=s.mul(c, Z))

    def K(s, F, h, lam=0, dz0=None):
        """K(lam) h for a stack of h; dz0: a source in dZ (the column of omega)"""
        fc, fW, fG, fY, fE, fZ = (s.f(F[k]) for k in ("c", "W", "G", "Y", "E", "Z")); fPE = s.f(F["P"] - F["E"]); ch = s.g(fc * s.f(h)); Yh = s.g(fY * s.f(h)) * (0.5 if mut == "energy" else 1); d = s.H * Yh
        for _ in range(40):
            z = s.B(s.g(fW * s.f(s.I(d))) + ch, F["w"], lam) + (0 if dz0 is None else dz0)
            if not s.e: break
            dP = Yh + s.e * s.up(s.g(fZ * s.f(z))); n = s.H * (dP + s.e1 * s.up(s.g(fPE * s.f(d)) + s.g(fE * s.f(dP - d)))); step = abs(n - d).max(); d = n
            if step < 1e-15: break
        return s.A(F["w"], lam) * (s.g(fG * s.f(s.I(d))) + s.g(fc * s.f(z)))

    def basis(s):
        o = []
        for j in range(s.J + 1):
            for m in s.odd: o.append((j, m + s.L))
        return o

    def matrix(s, F, lam=0, chunk=128):
        b = s.basis(); r = np.array([v[0] for v in b]); q = np.array([v[1] for v in b]); out = np.empty((len(b), len(b)), complex)
        for a in range(0, len(b), chunk):
            k = min(chunk, len(b) - a); h = np.zeros((k, s.J + 1, 2 * s.L + 1), complex); h[np.arange(k), r[a: a + k], q[a: a + k]] = 1; out[:, a: a + k] = s.K(F, h, lam)[:, r, q].T
        return out

    def newton(s, Y, w, steps=8):
        b = s.basis(); r = np.array([v[0] for v in b]); q = np.array([v[1] for v in b]); i1, i2 = b.index((0, s.L + 1)), b.index((0, s.L - 1)); keep = np.zeros_like(Y, dtype=bool); keep[r, q] = True; Y = np.where(keep, Y, 0)
        for it in range(steps):
            F = s.fields(Y, w); res = (Y - s.A(w) * F["G"])[r, q]; M = np.eye(len(b)) - s.matrix(F); a = 1j * s.mu / (2 * s.j + 1 + 1j * s.mu * w)
            dz0 = -1j * s.mu / (2 * s.j + 2 + 1j * s.mu * w) * F["Z"]; col = (-a * s.A(w) * F["G"] + s.K(F, np.zeros((1,) + Y.shape, complex), 0, dz0)[0])[r, q]
            big = np.zeros((len(b) + 1,) * 2, complex); big[:-1, :-1] = M; big[:-1, -1] = -col; big[-1, i1] = big[-1, i2] = 1; dx = np.linalg.solve(big, np.append(res, Y[0, s.L + 1] + Y[0, s.L - 1])); Y = Y.copy(); Y[r, q] -= dx[:-1]; w = w - dx[-1].real
            if abs(dx).max() < 1e-13: break
        return s.fields(Y, w), abs(dx).max()


def load(name, S):
    o = json.load(open(name)); Y = np.zeros((S.J + 1, 2 * S.L + 1), complex); fr = o["rho"].split("/"); r0 = float(fr[0]) / float(fr[1])
    for v in o["Y"]:
        if v[0] <= S.J and abs(v[1]) <= S.M: Y[v[0], v[1] + S.L] = (float(v[2]) + 1j * float(v[3])) * (S.rho / r0) ** v[0]
    return Y, float(o["omega"])


def movesto(F, S, e):
    T = Sys(S.J, S.M, S.L, S.rho, e); G, d = T.newton(F["Y"], F["w"]); return G, T, d


def sup_c(F, S):
    x = np.exp(1j * np.arange(-S.L, S.L + 1)[None] * np.linspace(0, 2 * np.pi, 721)[:, None]); u = np.linspace(0, 1, 41)[:, None] ** np.arange(S.J + 1)[None]; return (u @ F["c"] @ x.T).real.max(), abs(F["c"]).sum()


def third(F, S, lam):
    """a zero of the smallest eigenvalue of 1 - K(lam) near lam, by the secant method"""
    f = lambda l: (lambda v: v[np.argmin(abs(v))])(np.linalg.eigvals(np.eye(len(S.basis())) - S.matrix(F, l))); a, b = lam, lam + 1e-3; fa, fb = f(a), f(b)
    for _ in range(12):
        if fa == fb: break
        a, b, fa = b, b - fb * (b - a) / (fb - fa), fb; fb = f(b)
        if abs(a - b) < 1e-11: break
    return b, abs(fb)


def winding(F, S, lo, hi, n):
    """the winding number of det(1 - K) on the rectangle lo < Re < hi, |Im| < omega (shifted up a little so that no edge meets a mode)"""
    w = F["w"]; sh = 0.37 * w; c = [complex(lo, sh - w), complex(hi, sh - w), complex(hi, sh + w), complex(lo, sh + w)]; tot = 0.0; top = 0.0; last = None; I = np.eye(len(S.basis()))
    pts = []
    for k in range(4):
        a, b = c[k], c[(k + 1) % 4]; t = np.linspace(0, 1, n[k % 2], endpoint=False); t = t ** 3 if k == 0 else 1 - (1 - t) ** 3 if k == 2 else t; pts += list(a + (b - a) * t)
    pts.append(pts[0]); 
    for z in pts:
        g = np.linalg.slogdet(I - S.matrix(F, z))[0]
        if last is not None: d = np.angle(g / last); tot += d; top = max(top, abs(d))
        last = g
    return tot / 2 / np.pi, top


rho = 41 / 1024
S = Sys(44, 19, 40, rho, 0.0); Y, w = load(arg[0], S); F0, d = S.newton(Y, w); D0 = 2 * np.pi / F0["w"]
say(abs(D0 - 1.643893745125357514) < 1e-11, f"D = infinity: Delta {D0:.14f}, last step {d:.1e}")
table = {2002: 1.649069145382, 1000: 1.6542408541458917, 300: 1.6781710154008715, 200: 1.695088752462}; F, T, got, Fs = F0, S, {}, {}
for D in table:
    F, T, d = movesto(F, T, 1 / (D - 2)); Fs[D] = (F, T); got[D] = 2 * np.pi / F["w"]; m, nc = sup_c(F, T); y = abs(F["Y"][0, T.L + 1])
    say(abs(got[D] - table[D]) < 2e-10, f"D = {D}: Delta {got[D]:.13f} (table {table[D]}), last step {d:.1e}; sup c {m:.6f}, |c| {nc:.6f}, e|c|^2 {nc**2 / (D - 2):.6f}, |Y01| {y:.6f}")
m, nc = sup_c(F0, S); y = abs(F0["Y"][0, S.L + 1]); say(nc <= 1.5376 and y >= 2.719 and nc > 1.535, f"D = infinity: sup c {m:.6f}, |c| {nc:.6f}, |Y01| {y:.6f}, |c|^2/rho {nc**2 / rho:.2f}")
h = 1e-5; G, T, d = movesto(F0, S, h); G2, T2, d2 = movesto(F0, S, 2 * h); s1, s2 = (2 * np.pi / G["w"] - D0) / h, (2 * np.pi / G2["w"] - D0) / 2 / h; slope = 2 * s1 - s2; say(abs(slope - 10.3753) < 1e-3, f"slope of Delta in e at 0: {slope:.5f} (paper 10.3753); at e = 1/2000 the chord is {(got[2002] - D0) * 2000:.5f}")
# modes
I = np.eye(len(S.basis())); sm = lambda F, S, l: np.linalg.svd(np.eye(len(S.basis())) - S.matrix(F, l), compute_uv=False)[-1]
v = [sm(F0, S, l) for l in (0, 1, 2, 0.5, 1.5, 3)]; say(max(v[:3]) < 1e-12 and min(v[3:]) > 1e-8, "smallest singular value of 1 - K at lambda = 0, 1, 2 and at 0.5, 1.5, 3: " + ", ".join(f"{x:.1e}" for x in v))
if "nowind" not in opt:
    for what, F, T in (("D = infinity", F0, S), ("D = 2002", *Fs[2002]), ("D = 200", *Fs[200])):
        W, top = winding(F, T, -0.1, 73 if T.e == 0 else 40, (60, 24)); say(abs(W - 3) < 1e-6, f"{what}: winding number of det(1 - K) on the rectangle {W:.6f}, largest step {top:.2f} rad")
for D in (2002, 1000, 300, 200):
    l, r = third(*Fs[D], 2.0 + 0j); say(l.real > 1.5 and abs(l.imag) < 1e-6, f"D = {D}: third rate {l.real:.9f} {l.imag:+.0e}i, (rate - 2) D {(l.real - 2) * D:.4f}, 1/rate {1 / l.real:.6f}")
Y0 = F0["Y"][0]; q = np.convolve(Y0, Y0)[S.L: 3 * S.L + 1] / 4 / (1 + 1j * S.mu[0] * F0["w"]); Yu = np.zeros_like(F0["Y"]); Yu[:-1] = F0["Y"][1:] * (S.j[:-1] + 1) / rho; qq = np.zeros_like(Yu); qq[0] = q; hm = Yu - S.mul(qq, (2 * S.j + 1 + 1j * S.mu * F0["w"]) * F0["Y"])
b = S.basis(); r_, q_ = np.array([v[0] for v in b]), np.array([v[1] for v in b]); res = hm - S.K(F0, hm[None], 2)[0]; low = (r_ < S.J - 12) & (abs(q_ - S.L) <= S.M - 8); say(abs(res[r_, q_][low]).max() < 1e-7 * abs(hm).max() and abs(abs(hm[0, S.L + 1]) - 38.247) < 1e-2, f"third mode: residual {abs(res[r_, q_][low]).max() / abs(hm).max():.1e} relative, first coefficient {abs(hm[0, S.L + 1]):.4f} (paper 38.2)")
if "second" in opt:
    S2 = Sys(56, 21, 44, 1 / 36, 0.0); Y, w = load(opt["second"], S2); F2, d = S2.newton(Y, w); D2 = 2 * np.pi / F2["w"]; say(abs(D2 - 1.496022781007737) < 1e-9, f"second solution: Delta {D2:.13f}, last step {d:.1e}, |Y01| {abs(F2['Y'][0, S2.L + 1]):.4f}, |c| {abs(F2['c']).sum():.4f}, omega - omega_1 {F2['w'] - F0['w']:.4f}")
    if "nowind" not in opt: W, top = winding(F2, S2, -0.1, 73, (72, 28)); say(abs(W - round(W)) < 1e-6, f"second solution: winding number {W:.6f}, so {round(W) - 2} growing modes besides the two shifts, largest step {top:.2f}")
    G, T, d = movesto(F2, S2, 1 / 7998); say(d < 1e-9, f"second solution at D = 8000: Delta {2 * np.pi / G['w']:.10f}, last step {d:.1e}")
print(f"{bad} failures"); sys.exit(1 if bad else 0)
