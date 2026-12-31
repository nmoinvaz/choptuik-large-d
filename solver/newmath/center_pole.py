#!/usr/bin/env python3
"""The pole of the field at the center, beside each reversal, at complex time (notes/CENTER_POLE.md, #1326).

T is the proper time left at the center, F = sqrt2 dphi/dln T the field's rate there, h half the echoing period, s = sqrt(D - 1),
n = D - 2. Beside each reversal F has a pole at ln T = u0 +- i delta. "Strength" is the size of its residue times s, 1 if derived.

Run from the repository's root as `python3 solver/newmath/center_pole.py CMD`. Each CMD exits 1 when a bar is missed, and each
--mutate= must exit 1.

  exact   [--mutate=sqrtn|source|gamma]            sympy: strength 1/s, the exponents beside the pole, the logarithm, the harmonics of a cut
  planted [--mutate=strength|noise|cut]            poles with a known cut, read back by both methods
  read    DIR... [--solutions=1,2]                 both methods on every state under DIR; writes center_pole.csv
  program FILE.npz [--mutate=clock]                the pole from a state of the other program (hp, polar slices) against center_pole.csv
  strength [--mutate=sqrtn|raw|weak]               the strength of all states against 1, and the two methods against each other
  exponent [--mutate=flat|third]                   the exponent of the cut against 2(D-2)/(D-1)
  peaks   [--mutate=one]                           delta x sqrt(rate after x rate before): one curve of D for solutions 2 to 5?
  limit   [DIR] [--mutate=shape|sum|field]         K at D = infinity: closed form for high solution numbers against the solved ones; DIR rewrites
                                                   center_pole_infinity.csv
  shape   DIR                                      F through the reversal for ten states, for the figures; writes center_pole_shape.csv
  plot    [--check]                                center_pole_poles.svg, _peaks.svg and _limit.svg, from the CSV files

`harmonics` reads the pole from the fall of F's Fourier coefficients in ln T, `fraction` from a rational fit of F on the real axis.
They share only F(ln T) from the state. The first uses the derived form of the cut, the second nothing of the derivation. Float64. Needs numpy, scipy, sympy, and for `read`,
`program` and `shape` also mpmath, gmpy2 and multidouble (the state readers). Where the states are: notes/CENTER_POLE.md, last section.
"""
import csv
import glob
import math
import os
import sys

import numpy as np
from scipy.linalg import eigvals
from scipy.optimize import brentq, least_squares
from scipy.special import digamma, rgamma

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CSV = os.path.join(HERE, "center_pole.csv")
SHAPE = os.path.join(HERE, "center_pole_shape.csv")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
COLUMNS = ("solution", "D", "M", "half_period", "delta", "delta_error", "strength", "strength_error", "strength_files", "reach", "delta_files", "files",
           "delta_fraction", "strength_fraction", "nodes", "pole_minus_zero", "C_re", "C_im", "E_re", "E_im",
           "p_effective", "rate_after", "rate_before", "K_s", "state")
REACH = 14.0  # K delta up to which a state's harmonics must be clean before its strength counts


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def power(D):
    """the exponent p of the cut's term beside the pole, relative to the pole"""
    return 2 * (D - 2) / (D - 1)


# exact

def exact():
    import mpmath as mp
    import sympy as sp
    ok = True
    t, r, n = sp.symbols("t r n", positive=True)

    def ricci(g, x):
        gi = g.inv()
        N = range(len(x))
        G = [[[sum(gi[a, d] * (g[d, b].diff(x[c]) + g[d, c].diff(x[b]) - g[b, c].diff(x[d])) for d in N) / 2 for c in N] for b in N] for a in N]
        ric = lambda b, c: sum(G[a][b][c].diff(x[a]) - G[a][b][a].diff(x[c]) + sum(G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a] for d in N) for a in N)
        box = lambda f: sum(gi[a, b] * (f.diff(x[a], x[b]) - sum(G[c][a][b] * f.diff(x[c]) for c in N)) for a in N for b in N)
        return ric, box

    a, alpha, beta, f0, f2 = (sp.Function(k)(t) for k in ("a", "alpha", "beta", "f0", "f2"))
    for m in (2, 3):
        ang = sp.symbols(f"w0:{m}")
        x = (t, r) + ang

        def metric(rr, ww):
            g = sp.diag(-1, rr, *([0] * m))
            for i in range(m):
                g[i + 2, i + 2] = ww
                ww = ww * sp.sin(ang[i])**2
            return g

        # uniform collapse of the massless field
        s = sp.sqrt(m if MUT == "sqrtn" else m + 1)
        a_ = t**sp.Rational(1, m + 1)
        p_ = sp.log(t) / (sp.sqrt(2) * s)
        ric, box = ricci(metric(a_**2, a_**2 * r**2), x)
        left = [sp.simplify(ric(i, i) - 2 * m * p_.diff(x[i])**2) for i in range(3)] + [sp.simplify(box(p_))]
        ok &= verdict(left == [0] * 4, f"n = {m}: a = t^(1/{m + 1}), sqrt2 phi = ln t/{s} solves R_ab = 2n phi_a phi_b: remainders {left}")

        # any regular center, in the time of the observers that start there orthogonal to a slice
        ric, box = ricci(metric(a**2 * (1 + alpha * r**2), a**2 * r**2 * (1 + beta * r**2)), x)
        e = sp.simplify(sp.limit(ric(0, 0), r, 0) + (m + 1) * a.diff(t, 2) / a)
        w = sp.simplify(sp.limit(box(f0 + f2 * r**2 / 2), r, 0) + f0.diff(t, 2) + (m + 1) * a.diff(t) / a * f0.diff(t) - (m + 1) * f2 / a**2)
        ok &= verdict(e == 0 and w == 0, f"n = {m}: at a regular center (n+1) a''/a = -2n phi'^2 and phi'' + (n+1)(a'/a) phi' = (n+1) phi_2/a^2: remainders {e}, {w}")

    # small departures f, g:  sqrt2 phi' = (1 + f)/(s t),  a'/a = (1 + g)/((n+1) t),  a source q t^p from phi_2
    lam, q, A, B, L = sp.symbols("lambda q A B L")
    sig = 1 / (n + 1)
    p = 2 * n / (n + 1)
    M = sp.Matrix([[0, -1], [-2 * n * sig, 1 - 2 * sig]])  # t d/dt (f, g)
    roots = sp.solve(M.charpoly(lam).as_expr(), lam)
    ok &= verdict({sp.simplify(v) for v in roots} == {-1, sp.simplify(p)}, f"free exponents beside the pole: {[sp.factor(v) for v in roots]} (a shift of t, and the curvature of space)")
    power_of = p - 2 * sig if MUT == "source" else p
    f = (A + B * L) * t**power_of  # L = ln t
    td = lambda e: sp.expand(t * e.diff(t) + e.diff(L))
    g = q * t**p - td(f)
    rest = sp.simplify((td(g) - (1 - 2 * sig) * g + 2 * n * sig * f) / t**p)
    log = sp.solve(sp.simplify(rest.coeff(L, 0)) if MUT is None else rest, B)
    good = bool(log) and sp.simplify(rest.subs(B, q / (p + 1))) == 0 and sp.simplify(log[0] - q / (p + 1)) == 0
    ok &= verdict(good, f"the source has the same power p = 2n/(n+1), so sqrt2 phi' = (1/(s t)) [1 + (A + B ln t) t^p] with B = q/(p+1), A free: remainder {sp.simplify(rest.subs(B, q / (p + 1)))}")

    # the Fourier transform of x^q (A + B ln x) with the cut on x = -iy, y > 0
    worst = 0
    for pp, k in ((1.2, 3.0), (4 / 3, 2.0), (1.6, 5.0)):
        e = pp - 1
        for A_, B_ in ((1, 0), (0, 1), (0.3 - 0.7j, -0.2)):
            side = lambda y, arg: mp.mpf(y)**e * mp.expj(e * arg) * (A_ + B_ * (mp.log(y) + 1j * arg))
            jump = mp.quad(lambda y: (side(y, -mp.pi / 2) - side(y, 3 * mp.pi / 2)) * mp.exp(-k * y), [0, 1 / k, 40 / k]) * -1j
            z = -1j * k
            form = -2j * mp.pi * z**(-pp) * mp.rgamma((2 - pp) if MUT == "gamma" else (1 - pp)) * (A_ + B_ * (mp.digamma(1 - pp) - mp.log(z)))
            worst = max(worst, abs(jump - form) / abs(form))
    ok &= verdict(worst < 1e-8, f"harmonics of the cut x^(p-1) (A + B ln x): -2 pi i (-iK)^(-p)/Gamma(1-p) [A + B(psi(1-p) - ln(-iK))] against the integral along the cut: {float(worst):.0e}")

    # D = 3: ds^2 = e^(2g) (dx^2 - dt^2) + x^2 dw^2
    x, w0, d = sp.symbols("x w0 d", positive=True)
    ph, ga = sp.Function("ph")(t, x), sp.Function("ga")(t, x)
    wave = sp.solve(ph.diff(t, 2) - ph.diff(x, 2) - ph.diff(x) / x, ph.diff(t, 2))[0]
    ric, box = ricci(sp.diag(-sp.exp(2 * ga), sp.exp(2 * ga), x**2), (t, x, w0))
    gx, gt = x * (ph.diff(t)**2 + ph.diff(x)**2), 2 * x * ph.diff(t) * ph.diff(x)
    low = {ga.diff(t, 2): gt.diff(t), ga.diff(x, 2): gx.diff(x), ga.diff(t, x): gt.diff(x), ga.diff(x): gx, ga.diff(t): gt}
    tidy = lambda e: sp.simplify(sp.expand(e.subs(low).doit().subs(ph.diff(t, 2), wave)))
    left = [tidy(ric(0, 0) - 2 * ph.diff(t)**2), tidy(ric(1, 1) - 2 * ph.diff(x)**2), tidy(ric(0, 1) - 2 * ph.diff(t) * ph.diff(x)), tidy(ric(2, 2)), tidy(box(ph))]
    W = t + sp.I * d
    psi = sp.log(W + sp.sqrt(W**2 - x**2))
    free = sp.simplify(psi.diff(t, 2) - psi.diff(x, 2) - psi.diff(x) / x)
    ok &= verdict(left == [0] * 5 and free == 0, f"D = 3: with r = x any solution of the flat wave equation in 2 + 1 dimensions solves the field equations: remainders {left}; "
                  f"Re ln(w + sqrt(w^2 - r^2)), w = t + i d, is one ({free}): at the center sqrt2 phi' = sqrt2 t/(t^2 + d^2), a pole pair of strength 1/s and nothing else")
    return 0 if ok else 1


# states

def readers():
    import reversal_core
    return reversal_core.readers()


def center(path, fine=None):
    """D, h, F, ln T over half a period (ln T falls), and the state's header"""
    Q, rt_limit, _, _ = readers()
    st = rt_limit.load_state(path)
    D = float(st["D"])
    Q.NQ = fine or (65536 if D < 3.03 else 8192)
    c = Q.center_rt(st)
    return D, st["Delta"] / 2, math.sqrt(2) * np.asarray(c.V), np.asarray(c.u), st


def zero_of(F, u, h):
    G, U = np.r_[F, -F[:1]], np.r_[u, u[0] - h]
    i = np.where(np.sign(G[:-1]) != np.sign(G[1:]))[0][0]
    return U[i] + (U[i + 1] - U[i]) * G[i] / (G[i] - G[i + 1])


# method 1: the fall of the harmonics

def harmonics(F, u, h, K):
    """Fourier coefficients of F in ln T at the odd numbers K, by the trapezoid rule in the state's own time"""
    N = len(F)
    w = u + h * np.arange(N) / N
    k = np.fft.fftfreq(N, 1 / N)
    slope = np.fft.ifft(2j * np.pi * k * np.fft.fft(w)).real - h
    g = F * np.abs(slope) / h
    return np.array([np.mean(g * np.exp(-1j * np.pi * j / h * u)) for j in K])


def odd(top, m, low=1.0):
    return np.unique(2 * np.round((np.geomspace(low, top, m) - 1) / 2).astype(int) + 1)


def groups(F, u, h, d, top=32.0, m=90):
    """harmonics up to K delta = top, five neighbors at a time, and their relative scatter from fourth differences of ln c"""
    kmax = min(top * h / np.pi / d, 40000)
    K = np.array([k + 2 * j for k in odd(kmax, m, max(1.0, 0.02 * kmax)) for j in range(5)])
    every, back = np.unique(K, return_inverse=True)
    c = harmonics(F, u, h, every)[back].reshape(-1, 5)
    K = K.reshape(-1, 5)
    ln = np.log(np.abs(c)) + 1j * np.unwrap(np.angle(c), axis=1)
    r = np.abs(ln @ np.array([1, -4, 6, -4, 1.0])) / math.sqrt(70)
    return K[:, 2], c[:, 2], np.array([r[max(0, i - 2):i + 3].max() for i in range(len(r))])


def cut_terms(z, p, d, order):
    """what the cut adds to the strength at z = -iK delta: C z^-p - E z^-p ln z with the known terms z^(-p-1), then z^(-2p)"""
    L = np.log(z)
    a, b, q = z**-p, z**(-p - 1) * d, (1 + p) / 2
    return [a - p * q * b, -a * L - p * b * (-q * L + (1 + 2 * p) / (2 * p))] + ([z**(-2 * p)] if order > 1 else [])


def fit(K, c, rel, h, p, d0, order=2, low=4.0, strength=None, only_power=False):
    """pole from the harmonics with K delta > low. The weights are the scatter and the first order left out."""
    kk = np.pi * K / h
    x = kk * d0
    bad = np.where((rel > 0.03) & (x > low + 2))[0]
    top = x[bad[0]] if len(bad) else x[-1] + 1
    m = (x >= low) & (x < top)
    kk, x, c, rel = kk[m], x[m], c[m], rel[m]
    sig = np.hypot(0.3 * x**(-p * (order + 1)), rel)
    y = c * h / (-2j * np.pi)
    ang = np.polyfit(kk, np.unwrap(np.angle(y)), 1)
    sign = np.sign(np.cos(ang[1]))
    terms = [] if MUT == "cut" and strength is None else cut_terms(-1j * x, p, d0, order)[:1 if only_power else None]

    def solve(v):
        Y = y * np.exp(kk * d0 * (1 + v[0] + 1j * v[1]))
        A = [w for b in terms for w in (b, 1j * b)]
        one = np.ones_like(x) + 0j
        A, T = ([one] + A, Y) if strength is None else (A, Y - strength * sign * one)
        A = (np.array(A) / sig).T
        A, b = np.r_[A.real, A.imag], np.r_[(T / sig).real, (T / sig).imag]
        scale = np.linalg.norm(A, axis=0)
        w = np.linalg.lstsq(A / scale, b, rcond=None)[0] / scale
        return w, b - A @ w, A

    o = least_squares(lambda v: solve(v)[1], [0.0, -ang[0] / d0], x_scale=1e-3, jac="3-point", xtol=1e-14, ftol=1e-14, gtol=1e-14)
    w, res, A = solve(o.x)
    size = w[0] * sign if strength is None else strength
    q = np.r_[w[1:] if strength is None else w, 0, 0, 0, 0] / (sign * size)
    # errors of delta and strength from all unknowns together, at one weight
    full = np.c_[A, o.jac]
    scale = np.linalg.norm(full, axis=0)
    err = np.sqrt(np.diag(np.linalg.pinv((full / scale).T @ (full / scale)))) / scale
    return {"size": size, "delta": d0 * (1 + o.x[0]), "u0": d0 * o.x[1], "C": complex(q[0], q[1]), "E": complex(q[2], q[3]), "rms": math.sqrt(np.mean(res**2)), "reach": x[-1],
            "delta_error": d0 * err[-2], "size_error": err[0]}


def by_harmonics(D, h, F, u, p=None, least=12):
    """The pole; the noise of the state is raised from the last harmonics' size until the fit's misfit is 0.03 of a weight"""
    p, s = p or power(D), math.sqrt(D - 1)
    uf = zero_of(F, u, h)
    v = u - uf
    d = 1 / np.abs(F).max()
    K = odd(40 * h / np.pi / d, 60)
    a = np.abs(harmonics(F, v, h, K))
    m = (a < 3e-2 * a.max()) & (a > 1e-5 * a.max())
    if m.sum() < 4:
        return None
    d = -np.polyfit(np.pi * K[m] / h, np.log(a[m]), 1)[0]
    if not 0 < d < 1:
        return None
    K, c, rel = groups(F, v, h, d)
    x = np.pi * K / h * d
    floor = np.median(np.abs(c[-8:]))
    for step in range(20):
        noise = np.hypot(rel, floor * 3.0**step / np.abs(c))
        if ((noise < 0.03) & (x > 4)).sum() < least:
            return None
        try:
            w = fit(K, c, noise, h, p, d)
        except (ValueError, TypeError, np.linalg.LinAlgError):
            continue
        if w["rms"] < 0.03 and abs(s * w["size"] - 1) < 0.5:
            break
    else:
        return None
    one, held = fit(K, c, noise, h, p, d, order=1), fit(K, c, noise, h, p, d, strength=1 / s)
    out = {"delta": held["delta"], "delta_error": max(0.1 * held["delta_error"], abs(held["delta"] - fit(K, c, noise, h, p, d, order=1, strength=1 / s)["delta"])),
           "strength": s * w["size"], "strength_error": max(0.1 * s * w["size_error"], abs(s * (one["size"] - w["size"]))), "reach": w["reach"], "shift": held["u0"] / held["delta"],
           "C": held["C"], "E": held["E"], "raw": s * fit_plain(K, c, h, d)}
    if w["reach"] > 20 and MUT != "cut":
        g = lambda q: s * fit(K, c, noise, h, q, d, order=1, low=12.0, only_power=True)["size"] - 1
        try:
            out["p_effective"] = brentq(g, 0.4, 2.9, xtol=1e-3)
        except (ValueError, np.linalg.LinAlgError):
            pass
    return out


def fit_plain(K, c, h, d):
    """strength without any cut, from K delta 8 to 16"""
    x = np.pi * K / h * d
    m = (x > 8) & (x < 16)
    return math.exp(np.polyfit(np.pi * K[m] / h, np.log(np.abs(c[m]) * h / 2 / np.pi), 1)[1])


# method 2: a rational fit on the real axis

def aaa(z, f, tol, most=60):
    """rational fit by the AAA method of Nakatsukasa, Sete and Trefethen (2018)"""
    J = np.arange(len(z))
    zz, ff, r = [], [], np.full(len(z), f.mean(), complex)
    for _ in range(most):
        j = int(np.argmax(np.abs(f - r)))
        zz.append(z[j])
        ff.append(f[j])
        J = J[J != j]
        C = 1 / (z[J, None] - np.array(zz))
        w = np.linalg.svd((f[J, None] - np.array(ff)) * C, full_matrices=False)[2][-1].conj()
        r = f.astype(complex).copy()
        r[J] = (C @ (w * np.array(ff))) / (C @ w)
        if np.abs(f - r).max() < tol * np.abs(f).max():
            break
    zz, ff = np.array(zz), np.array(ff)
    N = len(zz)
    E, B = np.zeros((N + 1, N + 1), complex), np.eye(N + 1)
    E[0, 1:], E[1:, 0], E[1:, 1:], B[0, 0] = w, 1, np.diag(zz), 0
    p = eigvals(E, B)
    p = p[np.isfinite(p)]

    def value(v):
        C = 1 / (v.ravel()[:, None] - zz)
        return ((C @ (w * ff)) / (C @ w)).reshape(v.shape)

    return p[np.abs(p) < 1e6], value, N


def by_fraction(D, h, F, u, samples=2000):
    """The pole of the finest fit before poles of the state's noise stand nearer to the real axis. It uses nothing of the derivation."""
    s = math.sqrt(D - 1)
    G, U = np.r_[F, -F], np.r_[u, u - h]
    o = np.linspace(0, len(F), samples, endpoint=False).astype(int)
    z = np.exp(1j * np.pi * U[o] / h)
    best = None
    for tol in (1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11):
        P, value, nodes = aaa(z**2, G[o] / z, tol)
        f = lambda v, value=value: value(np.exp(2j * np.pi * v / h)) * np.exp(1j * np.pi * v / h)
        around = np.exp(2j * np.pi * np.arange(8) / 8)
        real = [(v, np.mean(f(v + around * 1e-4 * abs(v.imag)) * around * 1e-4 * abs(v.imag))) for v in np.log(P) * h / (2j * np.pi) if 1e-9 < -v.imag < h]
        real = [(v, res) for v, res in real if 0.7 < s * abs(res) < 1.4]
        if nodes >= 60 or not real:
            break
        near = max(real, key=lambda a: a[0].imag)
        nearer = [v for v in np.log(P) * h / (2j * np.pi) if 1e-9 < -v.imag < -0.97 * near[0].imag]  # poles of the noise
        if nearer and best:
            break
        best = near + (nodes,)
    if best is None:
        return None
    return {"delta": -best[0].imag, "strength": s * abs(best[1]), "nodes": best[2]}


# planted

def planted():
    """F with one pole pair per half period and a cut of known exponent, given on an uneven clock like a state's"""
    ok, rng = True, np.random.default_rng(1326)
    # half echo, distance and the cut's A and B as solved states have them
    truths = ((3.01, 1.03, 0.0136, 0.1 + 0.3j, -0.08), (3.5, 8.9, 0.101, -0.06 + 0.44j, 0.115 - 0.04j), (4.0, 7.5, 0.169, 0.06 + 0.39j, 0.124 - 0.066j), (4.0, 1.72, 0.218, 0.12 + 0.35j, 0.123 - 0.061j),
              (6.0, 4.3, 0.281, 0.3 + 0.27j, 0.1 - 0.16j), (8.5, 2.45, 0.311, 0.45 + 0.15j, 0.064 - 0.2j))
    for D, h, d, A, B in truths:
        s, p, u0 = math.sqrt(D - 1), power(D), -0.3 * h
        t = np.arange(16384) / 16384
        clock = -h * t + 0.04 * h * np.sin(2 * np.pi * t) + 0.02 * h * np.cos(4 * np.pi * t)
        size = (1.01 if MUT == "strength" else 1.0) / s

        clean = 2 * (size * np.pi / h / np.sin(np.pi * (clock - u0 + 1j * d) / h)).real
        for j in range(-3, 4):  # the cut's term dies out like a Gaussian, 4 delta wide, so that its images add up
            x = (clock - u0 - j * h) / d + 1j
            L = np.log(x)
            clean += 2 * (-1)**j * (size / d * x**(p - 1) * np.exp(-x**2 / 16) * (A + B * L + d * x * ((1 + p) / 2 * (A + B * L) + B / 2))).real
        for noise in ((1e-3,) if MUT == "noise" else (0.0, 1e-9)):
            k = np.arange(1, 400)
            bump = (rng.normal(size=(len(k), 2)) * np.exp(-k / 150)[:, None] @ np.array([1, 1j]))
            F = clean + noise * np.abs(clean).max() * (np.exp(1j * np.pi * np.outer(t, 2 * k - 1)) @ bump).real / 10
            w, r = by_harmonics(D, h, F, clock), by_fraction(D, h, F, clock)
            if w is None or r is None:
                ok &= verdict(False, f"D {D}: h {h}, noise {noise:.0e}: no reading by {'harmonics' if w is None else 'fraction'}")
                continue
            good = abs(w["strength"] - 1) < max(3e-4, 2 * w["strength_error"]) and w["strength_error"] < 0.03 and abs(w["delta"] / d - 1) < max(2e-5, 2 * w["delta_error"] / d)
            good &= abs(r["delta"] / d - 1) < 1e-3 and abs(r["strength"] - 1) < 0.02
            ok &= verdict(good, f"D {D}, h {h}, noise {noise:.0e}: harmonics to {w['reach']:.0f}: strength {w['strength']:.5f} +- {w['strength_error']:.0e} (no cut in the fit {w['raw']:.4f}), delta off by {w['delta'] / d - 1:+.1e}"
                          f" +- {w['delta_error'] / d:.0e}; fraction: strength {r['strength']:.4f}, delta off by {r['delta'] / d - 1:+.1e}")
    return 0 if ok else 1


# read

def peaks(F, u, h):
    """largest |F| in the half echo after the reversal and in the one before it"""
    G, U = np.r_[F, -F, F], np.r_[u, u - h, u - 2 * h]
    N = len(F)
    i = N // 2 + np.where(np.sign(G[N // 2:-1]) != np.sign(G[N // 2 + 1:]))[0][0]
    out = []
    for lo, hi in ((i + 1, np.searchsorted(-U, -(U[i] - h / 2))), (np.searchsorted(-U, -(U[i] + h / 2)), i + 1)):
        j = lo + int(np.argmax(np.abs(G[lo:hi])))
        c = np.polyfit([-1, 0, 1], np.abs(G[j - 1:j + 2]), 2)
        out.append(float(np.polyval(c, -c[1] / 2 / c[0])))
    return out


def known():
    return [(int(r["solution"]), float(r["D"]), float(r["Delta"])) for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/solutions_all_D.csv"))) if r["D"] != "inf" and float(r["D"]) < 13 and r["best"] == "1"]


def files(dirs):
    """{(solution, D): [state files]}, the solution from the period in hp/data/solutions_all_D.csv"""
    rt_limit = readers()[1]
    table, out = known(), {}
    for path in sorted(f for d in dirs for f in glob.glob(d + "/**/*.rts", recursive=True)):
        if os.path.basename(path).startswith(("start", "pre", "rough")) or any(w in path for w in ("void", "coarse", "controls")):
            continue
        try:
            st = rt_limit.load_state(path)
        except Exception:
            continue
        D = float(st["D"])
        near = [(abs(De / st["Delta"] - 1), k) for k, Dk, De in table if abs(Dk - D) < max(0.03 * (D - 3), 1e-9)]
        if near and min(near)[0] < 0.03:
            out.setdefault((min(near)[1], round(D, 13)), []).append(path)
    return out


def read(dirs):
    want = {int(k) for k in KW.get("solutions", "1,2,3,4,5").split(",")}
    rows = [r for r in csv.DictReader(open(CSV)) if int(r["solution"]) not in want] if os.path.exists(CSV) else []
    for (k, D), paths in sorted(files(dirs).items()):
        if k not in want:
            continue
        got = []
        for path in paths:
            try:
                D_, h, F, u, st = center(path)
                w = by_harmonics(D_, h, F, u)
            except (ValueError, IndexError, np.linalg.LinAlgError):
                w = None
            if w:
                got.append((w["reach"], int(st["M"]), path, w, h, F, u))
        if not got:
            print(f"solution {k} D {D:.10g}: no reading in {len(paths)} files")
            continue
        _, M, path, w, h, F, u = max(got, key=lambda g: g[:3])
        if w["delta_error"] > 0.01 * w["delta"]:
            print(f"solution {k} D {D:.10g}: refused, delta {w['delta']:.4f} +- {w['delta_error']:.0e}")
            continue
        r = by_fraction(D, h, F, u) or dict.fromkeys(("delta", "strength", "nodes"), float("nan"))
        after, before = peaks(F, u, h)
        others = [abs(g[3]["delta"] / w["delta"] - 1) for g in got if g[0] > 10 and g[2] != path]
        clean = [abs(g[3]["strength"] - w["strength"]) for g in got if g[0] >= REACH and g[2] != path]
        short = "/".join(path.split("/")[-4:] if "I1" not in path else path[path.index("I1"):].split("/"))
        values = (k, repr(D), M, h, w["delta"], w["delta_error"], w["strength"], w["strength_error"], max(clean) if clean else "", w["reach"], max(others) if others else "", len(got), r["delta"], r["strength"], r["nodes"], w["shift"],
                  w["C"].real, w["C"].imag, w["E"].real, w["E"].imag, w.get("p_effective", ""), after, before, w["delta"] * math.sqrt(after * before * (D - 1)), short)
        rows.append(dict(zip(COLUMNS, (f"{v:.8g}" if isinstance(v, float) else v for v in values))))
        print(f"solution {k} D {D:.10g}: delta {w['delta']:.7f} strength {w['strength']:.5f} +- {w['strength_error']:.0e} to K delta {w['reach']:.0f}; fraction {r['delta']:.7f} {r['strength']:.4f}; K s {rows[-1]['K_s']}", flush=True)
    rows.sort(key=lambda r: (int(r["solution"]), float(r["D"])))
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows in {os.path.relpath(CSV, ROOT)}")
    return 0


def program(path):
    """solution 1 at the same D from hp's state, with another form of the equations, other coordinates and another grid"""
    Q = readers()[0]
    st = Q.load_polar(path)
    Q.NQ = 8192
    c = Q.center_polar(st)
    D, h, F, u = float(st["D"]), st["Delta"] / 2, math.sqrt(2) * np.asarray(c.V), np.asarray(c.u)
    if MUT == "clock":  # the slices' own time in place of the proper time at the center
        u = -h * np.arange(Q.NQ) / Q.NQ
    w, r = by_harmonics(D, h, F, u), next(r for r in table() if r["solution"] == 1 and r["D"] == D)
    if w is None:
        return 0 if verdict(False, "no reading") else 1
    off = w["delta"] / r["delta"] - 1
    return 0 if verdict(abs(off) < 1e-5 and abs(w["strength"] - 1) < 1e-3, f"D {D}: delta {w['delta']:.7f} against {r['delta']:.7f} ({off:+.0e}), strength {w['strength']:.5f}, period {2 * h:.10f} against {2 * r['half_period']:.8f}") else 1


def table():
    return [{c: (v if c == "state" else float(v) if v not in ("", "nan") else float("nan")) for c, v in r.items()} for r in csv.DictReader(open(CSV))]


# strength

def strength():
    rows, ok = table(), True
    clean = [r for r in rows if r["reach"] >= REACH and r["strength_error"] < 0.01]
    scale = (lambda D: math.sqrt((D - 2) / (D - 1))) if MUT == "sqrtn" else (lambda D: 1.01) if MUT == "weak" else (lambda D: 1.0)
    col = "strength_fraction" if MUT == "raw" else "strength"
    off = np.array([r[col] * scale(r["D"]) - 1 for r in clean])
    err = np.array([np.nanmax([3e-4, 2 * r["strength_error"], r["strength_files"]]) for r in clean])
    inside = float(np.mean(np.abs(off) < err))
    raw = np.array([r["strength_fraction"] - 1 for r in clean])
    ok &= verdict(len(clean) > 150 and inside > 0.95, f"strength 1/sqrt(D-1): {len(clean)} of {len(rows)} states have harmonics clean to K delta {REACH:.0f}. Median |off| {np.median(np.abs(off)):.1e}, largest {np.abs(off).max():.1e}; "
                  f"{100 * inside:.0f} % are within 3e-4, twice their error, or the difference between the state's files")
    print(f"     the rational fit, which knows nothing of the cut, is off by {np.nanmedian(np.abs(raw)):.1e} (median) and up to {np.nanmax(np.abs(raw)):.1e}")
    for lo, hi in ((3, 3.03), (3.03, 3.9), (3.9, 6), (6, 13)):
        q = [abs(r["strength"] - 1) for r in clean if lo <= r["D"] < hi]
        if q:
            print(f"     D {lo} to {hi}: {len(q)} states, median {np.median(q):.1e}, largest {max(q):.1e}")
    two = np.array([r["delta_fraction"] / r["delta"] - 1 for r in clean if r["delta_fraction"] == r["delta_fraction"]])
    ok &= verdict(np.median(np.abs(two)) < 5e-4 and np.mean(np.abs(two) < 3e-3) > 0.95, f"delta by the two methods: median difference {np.median(np.abs(two)):.1e}, {100 * np.mean(np.abs(two) < 3e-3):.0f} % of {len(two)} within 3e-3")
    return 0 if ok else 1


def exponent():
    rows = [r for r in table() if r["reach"] > 20 and r["D"] >= 3.95 and r["p_effective"] == r["p_effective"]]
    want = (lambda D: 1.5) if MUT == "flat" else (lambda D: power(D) - 1 / 3) if MUT == "third" else power
    off = [r["p_effective"] - want(r["D"]) for r in rows]
    for r, o in zip(rows, off):
        print(f"     solution {r['solution']:.0f} D {r['D']:.5g}: exponent {r['p_effective']:.3f}, derived {want(r['D']):.3f}")
    near = float(np.mean(np.abs(off) < 0.1))
    slope = np.polyfit([want(r["D"]) for r in rows], [r["p_effective"] for r in rows], 1)[0] if MUT != "flat" else 0.0
    return 0 if verdict(near > 0.9 and 0.7 < slope < 1.6, f"one power, the exponent at which the strength is 1/s: {len(rows)} states from D {min(r['D'] for r in rows):.4g} to {max(r['D'] for r in rows):.4g}, "
                        f"{100 * near:.0f} % within 0.1 of 2(D-2)/(D-1), slope against it {slope:.2f}") else 1


def curve(rows, D, col):
    """cubic through the four nearest D"""
    q = sorted(rows, key=lambda r: abs(r["D"] - D))[:4]
    return sum(r[col] * np.prod([(D - o["D"]) / (r["D"] - o["D"]) for o in q if o is not r]) for r in q)


def product():
    rows = [r for r in table() if r["delta_error"] < 2e-3 * r["delta"]]
    for r in rows:
        r["K"] = r["delta"] * math.sqrt(r["D"] - 1) * (r["rate_after"] if MUT == "one" else math.sqrt(r["rate_after"] * r["rate_before"]))
    base = [r for r in rows if r["solution"] == 3]
    lo, hi = min(r["D"] for r in base), max(r["D"] for r in base)
    ok = True
    for k in (1, 2, 4, 5):
        mine = [r for r in rows if r["solution"] == k and lo <= r["D"] <= hi]
        off = [(r["D"], 100 * (r["K"] / curve(base, r["D"], "K") - 1)) for r in mine]
        if not off:
            continue
        line = f"solution {k} against 3, {len(off)} states, D {off[0][0]:.4g} to {off[-1][0]:.4g}: median {np.median([o for _, o in off]):+.2f} %, from {min(o for _, o in off):+.2f} to {max(o for _, o in off):+.2f} %"
        if k == 1:
            print("     " + line)
        else:
            ok &= verdict(max(abs(o) for _, o in off) < 0.7, line)
    print("     K s of solution 3: " + ", ".join(f"{r['K']:.4f} (D {r['D']:.4g})" for r in base[::5]))
    small = [r for r in rows if r["solution"] == 1 and r["D"] < 3.03]
    if small:
        print("     K s of solution 1 next to D = 3: " + ", ".join(f"{r['K']:.4f} ({r['D'] - 3:.1e})" for r in small[::max(1, len(small) // 8)]))
    return 0 if ok else 1


# D = infinity

INFINITY = os.path.join(HERE, "center_pole_infinity.csv")
LADDER = {1: "I1326-dseries-dh610/states/n1.txt", **{k: f"I1326-tones-dh170/states/n{k}.txt" for k in (*range(2, 13), 15)}, 20: "I1326-tones-dh170/states/n20_m81.txt", 50: "I1326-k500-mm5/floor/s50_4.txt.gz",
          75: "I1326-k500-mm5/floor/s75_8.txt.gz", 100: "I1326-k500-mm5/floor/s100_8.txt.gz", 110: "I1326-k500-mm5/s110/n110_Jup.txt.gz", 125: "I1326-k500-mm5/s125/n125_Jup.txt.gz"}


def closed_form():
    """a of the curve sin y = a sin x at the center for high solution numbers, from the first matching condition of paper/family (app:law)
    at k/n -> 0: the finite part of the integral of C^2/S^2 from the curve's start to infinity is zero, C^2 ~ (1 - m) K(m)^2, m = exp(-q)"""
    from scipy.integrate import quad
    from scipy.special import ellipkm1
    size = lambda q: -math.expm1(-q) * ellipkm1(-math.expm1(-q))**2

    def finite_part(q0):
        g0, e = size(q0), q0 / 2
        g1 = (size(q0 + 1e-4) - size(q0 - 1e-4)) / 2e-4
        near = lambda q: (size(q0 + q) + size(q0 - q) - 2 * g0) / q**2
        inner = quad(near, 1e-3 * e, e, limit=200)[0] + 1e-3 * e * near(1e-3 * e) - (0 if MUT == "sum" else 2 * g0 / e)
        return inner + quad(lambda q: size(q0 + q) / q**2, -q0, -e, limit=200)[0] + quad(lambda q: size(q0 + q) / q**2, e, np.inf, limit=400)[0], g1

    try:
        q0 = brentq(lambda q: finite_part(q)[0], 0.02, 0.3)
    except ValueError:
        return None
    m = math.exp(-q0)
    k, k_other = ellipkm1(1 - m), ellipkm1(m)
    return math.sqrt(m), (1.0 if MUT == "shape" else math.sqrt(m)) * k_other, k_other / 2 / k, math.pi**2 / finite_part(q0)[1]


def ladder_state(path):
    """omega and the odd harmonics of Y at the center (layout of solver/inner_conv/ladder_climb.py)"""
    import gzip
    words = (gzip.open if path.endswith(".gz") else open)(path, "rt").read().split()
    M, omega = int(words[0]), float(words[3])
    x = np.array(words[4:4 + 2 * ((M + 1) // 2)], float).reshape(-1, 2)
    return M, omega, x[:, 0] + 1j * x[:, 1]


def limit(dirs):
    names = ("solution", "M", "omega", "delta", "delta_error", "strength", "strength_error", "reach", "rate_after", "rate_before", "K_s", "delta_over_h")
    if dirs:
        out = []
        for k, name in LADDER.items():
            M, omega, y = ladder_state(os.path.join(dirs[0], name))
            h, th = math.pi / omega, np.pi * np.arange(8192) / 8192
            sF = math.sqrt(2) * (np.exp(1j * np.outer(th, 2 * np.arange(len(y)) + 1)) @ y).real  # s F = Y/sqrt2, ln T = -theta/omega
            w, r = by_harmonics(2.0, h, sF, -th / omega, p=2.0, least=6), by_fraction(2.0, h, sF, -th / omega)
            after, before = peaks(sF, -th / omega, h)
            w = w or {"delta": r["delta"], "delta_error": float("nan"), "strength": r["strength"], "strength_error": float("nan"), "reach": 0.0}
            out.append((k, M, omega, w["delta"], w["delta_error"], w["strength"], w["strength_error"], w["reach"], after, before, w["delta"] * math.sqrt(after * before), w["delta"] / h))
        with open(INFINITY, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(names)
            w.writerows([f"{v:.9g}" if isinstance(v, float) else v for v in q] for q in out)
    rows = [{c: float(v) for c, v in r.items()} for r in csv.DictReader(open(INFINITY))]
    form = closed_form()
    if form is None:
        return 0 if verdict(False, "the matching condition has no solution") else 1
    a, K, ratio, step = form
    ok = verdict(abs(step - 1.89506) < 1e-5, f"a = {a:.6f}; the same condition gives the step of omega^2 per solution {step:.5f}, 1.89506 in paper/family")
    from scipy.special import ellipj
    v = np.linspace(0.1, 5.0, 60)
    turn = lambda v: np.arctanh(a * np.cos(ellipj(v, a * a)[3]) / np.sqrt(1 - a * a * np.sin(ellipj(v, a * a)[3])**2))  # direction at the length sqrt(1-a^2) v
    rate = (turn(v + 1e-4) - turn(v - 1e-4)) / 2e-4 / math.sqrt(1 - a * a)
    miss = np.abs(rate + a / math.sqrt(1 - a * a) * ellipj(v, a * a)[0]).max()
    ok &= verdict(miss < 1e-5, f"along sin y = a sin x the direction turns at the rate -(a/a') sn(length/a', a): largest difference {miss:.0e}")
    for r in rows:
        print(f"     solution {r['solution']:.0f}: strength {r['strength']:.5f}, peaks after/before {r['rate_after'] / r['rate_before']:.4f}, K s {r['K_s']:.5f} ({100 * (r['K_s'] / K - 1):+.2f} %), delta/h {r['delta_over_h']:.5f}")
    read_ = [r for r in rows if r["reach"] > 0]
    ok &= verdict(max(abs(r["strength"] - (1.01 if MUT == "field" else 1)) for r in read_) < 3e-4, f"strength 1/s for the {len(read_)} solutions from {read_[0]['solution']:.0f} up")
    high = [r for r in rows if r["solution"] >= 20]
    k, w = np.array([r["solution"] for r in high]), np.array([r["omega"] for r in high])
    for name, want in (("K_s", K), ("delta_over_h", ratio)):
        y = np.array([r[name] for r in high])
        ends = []
        for B in ((1 / w, 1 / w**2), (1 / w, np.log(w) / w), (1 / w, np.log(w) / w, 1 / w**2), (1 / w, 1 / w**2, 1 / w**3), (k**-0.5, 1 / k), (k**-0.5, k**-0.5 * np.log(k))):
            ends.append(np.linalg.lstsq(np.array([np.ones_like(w), *B]).T, y, rcond=None)[0][0])
        ok &= verdict(min(ends) < want < max(ends) and max(ends) - min(ends) < 0.08 * want, f"{name}: closed form {want:.6f}; six fits to solutions 20 to {k[-1]:.0f} give {min(ends):.4f} to {max(ends):.4f} for infinite k")
    return 0 if ok else 1


# figures

STATES = {(1, 4.0): "I1326-quiet-mm5/s1_D4_M48.rts", (2, 4.0): "I1326-quiet-mm5/s2_D4_M96.rts", (3, 4.0): "I1326-quiet-mm5/s3_D4_M128.rts", (4, 4.0): "I1326-quiet-mm5/s4_D4_M192.rts",
          (3, 3.5): "I1326-lowd-mm5/rt/rtwalk/s3/nodes128/3.5.rts", (4, 3.5): "I1326-s4low-win2/walk/nodes160/3.5.rts", (3, 5.0): "I1326-lowd-mm5/rt/rtwalk/s3/M64/5.rts", (4, 5.0): "I1326-low4-mm5/solves/5.rts",
          (3, 6.0): "I1326-lowd-mm5/rt/rtwalk/s3/M64/6.rts", (4, 6.0): "I1326-low4-mm5/s4walk/nodes96/6.rts"}


def shape(directory):
    """F over one echo and the poles of its rational fit for solution 4 at D = 4; F through the reversal in units of delta for ten states"""
    rows, ok = [], True
    stored = {(int(r["solution"]), r["D"]): r for r in table()}
    for (k, D), name in STATES.items():
        D, h, F, u, _ = center(os.path.join(directory, name))
        r = stored[k, D]
        d = r["delta"]
        G, U = np.r_[F, -F, F, -F], np.r_[u, u - h, u - 2 * h, u - 3 * h]
        N = len(F)
        i = N + np.where(np.sign(G[N:-1]) != np.sign(G[N + 1:]))[0][0]
        at = U[i] + (U[i + 1] - U[i]) * G[i] / (G[i] - G[i + 1]) + r["pole_minus_zero"] * d
        rate = lambda tau, sign=np.sign(G[i + 3]): sign * np.interp(tau, at - U, G)
        rows += [("scaled", k, D, f"{z:.3f}", f"{math.sqrt(D - 1) * d * rate(z * d):.6f}") for z in np.linspace(-6, 6, 241)]
        if (k, D) == (4, 4.0):
            rows += [("echo", k, D, f"{x:.4f}", f"{rate(x):.6f}") for x in np.unique(np.r_[np.linspace(-h / 2, 3 * h / 2, 601), np.linspace(-8 * d, 8 * d, 161), h + np.linspace(-8 * d, 8 * d, 161)])]
            o = np.linspace(0, N, 2000, endpoint=False).astype(int)
            z = np.exp(1j * np.pi * U[o] / h)
            P, value, _ = aaa(z**2, G[o] / z, 1e-11)
            around = 1e-4 * np.exp(2j * np.pi * np.arange(8) / 8)
            for v in np.log(P) * h / (2j * np.pi):
                res = np.mean(value(np.exp(2j * np.pi * (v + around) / h)) * np.exp(1j * np.pi * (v + around) / h) * around)
                if 1e-3 < -v.imag < 0.8 and abs(res) > 1e-4:
                    tau = (at - v.real + h / 2) % h - h / 2
                    rows.append(("fit_pole", k, D, f"{tau:.5f}", f"{-v.imag:.5f}", f"{math.sqrt(D - 1) * abs(res):.5f}"))
            first = min((float(q[4]), float(q[5])) for q in rows if q[0] == "fit_pole")
            ok &= verdict(abs(first[0] - d) < 1e-3 and abs(first[1] - 1) < 0.01, f"the fit's first pole at {first[0]} against {d:.5f}, strength {first[1]}")
    with open(SHAPE, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("kind", "solution", "D", "x", "y", "strength"))
        w.writerows(tuple(q) + ("",) * (6 - len(q)) for q in rows)
    print(f"{len(rows)} rows in {os.path.relpath(SHAPE, ROOT)}")
    return 0 if ok else 1


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    from solution_colors import ramp
    col = ramp([1, 2, 3, 4, 5])
    tick = lambda v: f"{v:g}".replace("-", "\u2212")
    data = list(csv.DictReader(open(SHAPE)))
    get = lambda kind, k, D: [(float(r["x"]), float(r["y"]), float(r["strength"] or 0)) for r in data if r["kind"] == kind and int(r["solution"]) == k and float(r["D"]) == D]
    rows = table()
    line = lambda s, p, c, w=1.6, dash="": s.add(f'<polyline fill="none" stroke="{c}" stroke-width="{w}"{dash} points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in p) + '"/>')
    dot = lambda s, x, y, c, r=2.8: s.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{c}" stroke="{G.SURFACE}" stroke-width="0.6"/>')
    X, W = 54, 294

    def key(s, y, ks):
        x = X
        for k in ks:
            dot(s, x + 4, y - 4, col[k], 3.6)
            s.text(x + 11, y, f"solution {k}" if k == ks[0] else str(k), 11, G.INK)
            x += 72 if k == ks[0] else 26

    out = {}
    # the poles
    s = G.Svg(360, surface="#ffffff")
    echo = get("echo", 4, 4.0)
    lo, hi = echo[0][0], echo[-1][0]
    s.text(X, 13, "rate of the field at the center, solution 4, D = 4", 11, G.INK)
    xm, ym = G.axes(s, X, 22, W, 104, (lo, hi), (-5.2, 5.2), "\u2212ln T, from the reversal", "rate F", xfmt=tick, yfmt=tick)
    s.line(X, ym(0), X + W, ym(0), G.INK_SOFT, 1)
    line(s, [(xm(x), ym(y)) for x, y, _ in echo], col[4], 1.6)
    top = 186
    s.text(X, top - 8, "the same at complex T", 11, G.INK)
    xm, ym = G.axes(s, X, top, W, 104, (lo, hi), (-0.46, 0.46), "\u2212ln T, real part", "imaginary part", xfmt=tick, yfmt=tick)
    s.line(X, ym(0), X + W, ym(0), col[4], 1.6)
    poles = sorted(get("fit_pole", 4, 4.0), key=lambda q: q[1])
    half = (hi - lo) / 2
    for j, sign in ((0, "+"), (1, "\u2212")):
        for side in (1, -1):
            chain = [(xm(x + j * half), ym(side * y)) for x, y, w in poles if y < 0.45]
            line(s, [chain[0], (chain[0][0], ym(side * 0.46))], G.INK_SOFT, 1, ' stroke-dasharray="3 3"')
            for (x, y), q in list(zip(chain, poles))[1:]:
                dot(s, x, y, G.INK_SOFT, 1.6)
            dot(s, *chain[0], G.INK, 5.5)
            s.text(chain[0][0], chain[0][1] + 3.8, sign, 11, G.SURFACE, anchor="middle", weight="bold")
    s.text(xm(0.45), ym(0.17) + 4, "pole", 11, G.INK)
    s.text(xm(0.45), ym(0.36) + 4, "cut", 11, G.INK)
    top = 352
    s.text(X, top - 8, "strength of the pole", 11, G.INK)
    xm, ym = G.axes(s, X, top, W, 130, (2.8, 12), (0.25, 0.75), "dimension D", "size of the residue", xfmt=tick, yfmt=tick)
    line(s, [(xm(D), ym(1 / math.sqrt(D - 1))) for D in np.linspace(3, 12, 200)], G.INK, 1.2)
    s.text(xm(5.6), ym(0.50), "line: 1/\u221a(D \u2212 1), derived", 11, G.INK)
    seen = {}
    for r in rows:
        if r["reach"] < REACH or abs(r["D"] - seen.get(r["solution"], 0)) < 0.12:
            continue
        seen[r["solution"]] = r["D"]
        dot(s, xm(r["D"]), ym(r["strength"] / math.sqrt(r["D"] - 1)), col[int(r["solution"])], 2.8)
    key(s, top + 130 + 52, [1, 2, 3, 4, 5])
    out["center_pole_poles.svg"] = s.finish(top + 130 + 62)

    # the two peaks
    s = G.Svg(360, surface="#ffffff")
    s.text(X, 13, "through the reversal, solution 4, D = 4", 11, G.INK)
    xm, ym = G.axes(s, X, 22, W, 170, (-6, 6), (-1.3, 1.5), "\u2212ln T from the pole's place, in units of its distance \u03b4", "\u03b4 \u221a(D \u2212 1) \u00d7 rate F", xfmt=tick, yfmt=tick)
    s.line(X, ym(0), X + W, ym(0), G.INK_SOFT, 1)
    z = np.linspace(-6, 6, 241)
    line(s, [(xm(v), ym(2 * v / (1 + v * v))) for v in z], G.INK_SOFT, 1.2, ' stroke-dasharray="4 3"')
    curve4 = get("scaled", 4, 4.0)
    line(s, [(xm(x), ym(y)) for x, y, _ in curve4], col[4], 1.8)
    best, least = max(curve4, key=lambda q: q[1]), min(curve4, key=lambda q: q[1])
    for x, y, _ in (best, least):
        s.line(xm(x), ym(0), xm(x), ym(y), G.INK, 1.2)
        dot(s, xm(x), ym(y), G.INK, 4)
    s.text(xm(best[0]) + 8, ym(best[1]) - 1, "largest rate after, F\u208a", 11, G.INK)
    s.text(xm(least[0]) + 9, ym(least[1]) + 5, "largest rate before, F\u208b", 11, G.INK)
    s.text(xm(6) - 4, ym(-0.22), "dashed: a pole pair alone", 11, G.INK_SOFT, anchor="end")
    top = 266
    s.text(X, top - 8, "the two peaks give the distance of the pole", 11, G.INK)
    xm, ym = G.axes(s, X, top, W, 170, (2.8, 12), (0.95, 1.4), "dimension D", "\u03b4 \u221a(D \u2212 1) \u221a(F\u208a F\u208b)", xfmt=tick, yfmt=tick)
    line(s, [(X, ym(1)), (X + W, ym(1))], G.INK_SOFT, 1.2, ' stroke-dasharray="4 3"')
    s.text(X + W - 4, ym(1) - 5, "a pole pair alone", 11, G.INK_SOFT, anchor="end")
    seen = {}
    for k in (3, 4, 2, 5, 1):
        for r in (r for r in rows if r["solution"] == k and r["delta_error"] < 2e-3 * r["delta"]):
            if abs(r["D"] - seen.get(k, 0)) < 0.1:
                continue
            seen[k] = r["D"]
            dot(s, xm(r["D"]), ym(r["K_s"]), col[k], 2.8)
    key(s, top + 170 + 52, [1, 2, 3, 4, 5])
    out["center_pole_peaks.svg"] = s.finish(top + 170 + 62)

    # D = infinity
    K = closed_form()[1]
    s = G.Svg(360, surface="#ffffff")
    s.text(X, 13, "D = \u221e: the same product, solutions 1 to 125", 11, G.INK)
    xm, ym = G.axes(s, X, 22, W, 170, (0.8, 160, "log"), (1.34, 1.58), "solution number", "\u03b4 \u221a(D \u2212 1) \u221a(F\u208a F\u208b)", xfmt=tick, yfmt=tick)
    line(s, [(X, ym(K)), (X + W, ym(K))], G.INK, 1.2, ' stroke-dasharray="4 3"')
    s.text(X + 6, ym(K) - 6, f"derived limit {K:.4f}", 11, G.INK)
    for r in csv.DictReader(open(INFINITY)):
        dot(s, xm(float(r["solution"])), ym(float(r["K_s"])), col.get(int(r["solution"]), G.INK_SOFT), 3.2)
    key(s, 22 + 170 + 52, [1, 2, 3, 4, 5])
    s.text(X + 72 + 4 * 26 + 6, 22 + 170 + 52, "gray: higher ones", 11, G.INK_SOFT)
    out["center_pole_limit.svg"] = s.finish(22 + 170 + 62)
    ok = True
    for name, text in out.items():
        path = os.path.join(HERE, name)
        if "check" in KW:
            ok &= verdict(os.path.exists(path) and open(path, encoding="utf-8").read() == text, f"{name} is what the CSV files give")
        else:
            open(path, "w", encoding="utf-8").write(text)
            print("wrote", os.path.relpath(path, ROOT))
    return 0 if ok else 1


if __name__ == "__main__":
    if not ARGS:
        sys.exit(__doc__)
    cmd, rest = ARGS[0], ARGS[1:]
    run = {"exact": exact, "planted": planted, "read": lambda: read(rest), "program": lambda: program(rest[0]), "strength": strength, "exponent": exponent, "peaks": product, "limit": lambda: limit(rest), "shape": lambda: shape(rest[0]), "plot": plot}
    sys.exit(run[cmd]())
