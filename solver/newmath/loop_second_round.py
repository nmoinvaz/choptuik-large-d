#!/usr/bin/env python3
"""The loop with every passage and every reflection at the reversals, in linear theory, D 4 unless said (notes/LOOP_SECOND_ROUND.md, #1326).

The weight of a wave at the light cone is the wave phi = v^(-lam) (1 + O(U v)), U = T - X, v = -X - T, that obeys the master equation of notes/REST_WAVE.md section 1 and takes
the factor -e^d per rest. On a point act the two reversals next to it. It is marched from the cone as phi = v^(-lam) G(ln U, U v), G periodic in ln U. Nothing is fitted.
  k_all  the calculated gain of rest_gain_held.py with phi in place of (Bessel function) x (factor of the passages at the momentary rate)
  kappa  the tails' part over its closed form 8 Theta e^(-2d + lam (theta + w0/2)): the flux of (tail of the next reversal - tail of the last one) through the line half way
         between the two, T = d/cosh(w0/2), from the core to the cone, finite part at the cone. It depends on h and n alone

Run from the repository's root as `python3 solver/newmath/loop_second_round.py CMD`.

  plane                              one reflection of the core's wave as a single plane wave, for D and a steady rate F
  write                              loop_second_round.csv: both for the 28 fields of rest_gain_held.csv, also with the mutations of check. Some minutes on three processes
  check [--mutate=mass|sign|none]    phi without reversals against the Bessel function, passage and reflection against an integration, and three rows again within 3e-3.
                                     Exits 1 on a miss. mass: mass 2. sign: the reversals' potential reversed. none: no reversals
  power                              1 - kappa against h for n = 1.5 to 3
  forecast                           a and b of loop_gaps.py, k - measured = e^(-L) (a + b k), from k_all and kappa alone: k - (1 - kappa + k_all) in the place of k - measured
  compare [--use=mass|sign|none]     the same a and b against the fit to the measured gain, and 1 - kappa + k_all against the measured gain at the 28 fields. Exits 1 when a or b is
                                     off by 30 % or 0.05 of a turn
Float64."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "loop_second_round.csv")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import rest_gain_held as held  # noqa: E402
import rest_length as rl  # noqa: E402
import rest_wave as rw  # noqa: E402
sys.argv = argv
CASES = {"all": {}, "mass": {"m2": 2.0}, "sign": {"on": -1.0}, "none": {"on": 0.0}}


def well(x):
    """the potential of one reversal at the distance x, complex too"""
    x = np.where(np.real(x) < 0, -x, x)
    far = np.real(x) > 30
    x = np.where(far, 30, x)
    ch, sh = np.cosh(x), np.sinh(x)
    A = np.arctan(sh)
    g, g1, g2 = 1 + sh * A, ch * A + sh / ch, sh * A + 1 + 1 / ch**2
    return np.where(far, 0, 1 / (4 * ch * ch) - 2 * (0.5 / ch**2 + g2 / g - (g1 / g)**2))


def rise(u):
    return 1 / (1 + np.exp(-(np.clip(np.real(u), -600, 600) + 1j * np.imag(u))))


class Dual:
    """phi and its slopes inside the light cone up to U v = top"""

    def __init__(q, n, h, top, on=1.0, m2=None, N=96, width=0.3, part=0.45, order=36, rtol=1e-11, lam=None, V=None):
        """lam: another index; 0 gives a wave that is smooth at the cone. V: another potential"""
        q.V = V or well
        import mpmath as mp
        from scipy.integrate import solve_ivp
        q.d, q.a, q.N, q.on, q.width = n * h / 2, math.atanh(1 / math.sqrt(n + 1)), N, on, width
        q.m2, w0 = 2 - n / 4 if m2 is None else m2, 2 * q.a
        q.lam, q.z0 = complex(q.d, math.pi) / w0 if lam is None else lam, math.log(2 * q.d) - q.a
        q.z, j = q.z0 + w0 * np.arange(N) / N, np.fft.fftfreq(N, 1 / N)
        q.ik, cut = 2j * np.pi * j / w0, np.abs(j) < N / 3
        far = math.exp(-2 * w0)
        q.R0 = part * min(3.94 * q.d, 4 * q.d**2 * far * (1 - far))             # inside the nearest pole of the potentials
        r, K = 1.4 * q.R0, 128
        M = np.array([q.mass(x, range(-1, 3)) for x in r * np.exp(2j * np.pi * np.arange(K) / K)])
        M = (np.fft.fft(M, axis=0) / K).real / r**np.arange(K)[:, None]
        q.C, c = [np.where(np.arange(N) == 0, 1 + 0j, 0)], [np.ones(N, complex)]
        for p in range(1, order + 1):                                             # power series in R = U v at the cone
            q.C.append(-0.25 * cut * np.fft.fft(sum(M[p - 1 - i] * c[i] for i in range(p))) / N / (q.ik + p) / (p - q.lam))
            c.append(np.fft.ifft(q.C[-1] * N))
        q.C = np.array(q.C)
        R0 = q.R0**np.arange(order + 1)

        def f(y, u):
            R = math.exp(y)
            return np.concatenate([u[N:] + q.lam * u[:N], -q.ik * u[N:] - R / 4 * cut * np.fft.fft(q.mass(R, range(-3, 3)) * np.fft.ifft(u[:N]))])
        start = np.concatenate([R0 @ q.C, (R0 * (np.arange(order + 1) - q.lam)) @ q.C])
        q.sol = solve_ivp(f, (math.log(q.R0), math.log(top)), start, method="DOP853", rtol=rtol, atol=1e-16, dense_output=True).sol
        q.norm = complex(mp.mpf(math.sqrt(q.m2) / 2)**(-mp.mpc(q.lam)) / mp.gamma(1 - mp.mpc(q.lam)))

    def mass(q, R, lines):
        def to(j):                                                                # distance still to go to line j
            c = math.exp(-(2 * j - 1) * q.a)
            return q.d - (np.exp(q.z) * c - R / np.exp(q.z) / c) / 2
        if not q.on:
            return q.m2 + 0 * q.z
        return q.m2 + q.on * sum(q.V(to(j)) * rise(to(j + 1) / q.width) * rise(-to(j - 1) / q.width) for j in lines)

    def parts(q, U, v):
        """G, H = R G_R - lam G, and the slope of G in ln U"""
        R, E = U * v, np.exp(np.outer(np.log(U) - q.z0, q.ik))
        g, h, i = np.empty((R.size, q.N), complex), np.empty((R.size, q.N), complex), R < q.R0
        p = np.arange(len(q.C))
        g[i], h[i] = R[i][:, None]**p @ q.C, (R[i][:, None]**p * (p - q.lam)) @ q.C
        if (~i).any():
            u = q.sol(np.log(R[~i])).T
            g[~i], h[~i] = u[:, :q.N], u[:, q.N:]
        return (E * g).sum(1), (E * h).sum(1), (E * q.ik * g).sum(1)

    def at(q, X, T):
        """phi, d phi/dX, d phi/dT"""
        U, v = T - X, -X - T
        G, H, Gz = q.parts(U, v)
        p = q.norm * np.exp(-q.lam * np.log(np.maximum(v, 1e-300)))
        dv, dU = p * H / v, p * (Gz + H + q.lam * G) / U
        return p * G, -dU - dv, dU - dv


def flux(X, T, P, PX, f):
    """rest_length.flux with another wave"""
    dT, dX = np.gradient(T), np.gradient(X)
    PT = (np.gradient(P) - PX * dX) / dT
    return -np.sum((P * f[1] - f[0] * PX) * dT + (P * f[2] - f[0] * PT) * dX)


def target(n, h):
    return rl.target(n + 2, h)


def finite(q, smooth, v1, out=12.0, K=18):
    """finite part at v = 0 of the integral of v^(-1-lam) smooth(v) up to `out`, smooth a power series up to v1"""
    x = (1 - np.cos(np.pi * (np.arange(K) + 0.5) / K)) / 2
    c = np.linalg.solve(np.vander(x, K, increasing=True), smooth(x * v1))
    s = np.sum(c / (np.arange(K) - q.lam)) * v1**(-q.lam)
    g, w = np.polynomial.legendre.leggauss(14)
    ed = np.geomspace(v1, out, 20)
    for a, b in zip(ed, ed[1:]):
        v = (a + b) / 2 + (b - a) / 2 * g
        s += (b - a) / 2 * np.sum(w * v**(-q.lam - 1) * smooth(v))
    return s


def kappa(q, n, h, move=0.0, second=True):
    """the tails' part over its closed form. move: another dividing line T = const, which must not matter"""
    T0, ca, sa, rn = q.d / math.cosh(q.a) + move, math.cosh(q.a), math.sinh(q.a), math.sqrt(n)

    def Y(c):
        """y - 1 of one exact reversal at the distance c, and two derivatives"""
        x, u = np.tanh(c), 1 / np.cosh(c)**2
        D = n + u
        return -n * u / D, 2 * n * n * x * u / D**2, 2 * n * n * (u * u - 2 * x * x * u) / D**2 + 8 * n * n * (x * u)**2 / D**3

    def line(j, v, T):
        return q.d - T * ca + (T + v) * sa if j else T * ca + (T + v) * sa - q.d

    def smooth(v):
        """(P phi_T - phi P_T) v^(1+lam) / norm, P the next reversal's tail less the last one's"""
        (y1, d1, _), (y0, d0, _), E = Y(line(1, v, T0)), Y(line(0, v, T0)), np.exp(-rn * (T0 + v) / 2)
        G, H, Gz = q.parts(2 * T0 + v, v)
        return E * ((y1 - y0) * (v * (Gz + H + q.lam * G) / (2 * T0 + v) - H) + v * G * ca * (d1 + d0))
    s = finite(q, smooth, q.R0 / (2 * T0 + 1) * 0.98)
    if second:                                                                    # a reversal's tail does not act on itself as `well` does on another wave
        g, w = np.polynomial.legendre.leggauss(8)
        for j, sign in ((0, 1), (1, -1)):                                         # beyond the dividing line the last one's tail, before it the next one's
            far = 1.1
            for x, y in zip(g, w):
                T = T0 + sign * far * (1 + x) / 2

                def own(v, T=T, j=j):
                    c = line(j, v, T)
                    u, u1, u2 = Y(c)
                    return v * q.parts(2 * T + v, v)[0] * (q.on * well(c) * u - (u2 + u1 - 2 * u)) * np.exp(-rn * (T + v) / 2)
                s -= far / 2 * y * finite(q, own, q.R0 / (2 * T + 1) * 0.98)
    return complex(q.norm * s / target(n, h))


def reach(h, n=2.0, out=12.0):
    return (2 * n * h / 2 / math.cosh(math.atanh(1 / math.sqrt(n + 1))) + out) * out * 1.01


def core_wave(h, c):
    """the curves ln(r/T) = 0.6 and 1 and the core's wave on them, as in rest_gain_held.gain"""
    from scipy.interpolate import CubicSpline
    tail, change, _ = held.tools()
    x = np.linspace(0.04, 0.7, 400)
    f, L, F = (CubicSpline(held.SHARE, v)(x) for v in c)
    slope = np.gradient(F, -L)
    for z in (0.6, 1.0):
        X, T = math.sqrt(2) * (L + z), math.sqrt(2) * f + h * rl.S4 / math.sqrt(2)
        i = (X < 0) & (X * X > 1.02 * T * T + 1)
        Q, E = np.clip(F[i], 1.2, 7.9), np.exp(X[i] / math.sqrt(2))
        y, y1 = tail.ev(Q, z) + slope[i] * change.ev(Q, z), tail.ev(Q, z, dy=1) + slope[i] * change.ev(Q, z, dy=1)
        yield X[i], T[i], y * E, (y1 + y) * E / math.sqrt(2)


def courses():
    C = {}
    for r in csv.DictReader(open(held.COURSE)):
        C.setdefault(r["field"], []).append([float(r[k]) for k in ("f", "ln_time_left", "rate")])
    return {k: np.array(v).T for k, v in C.items()}


def field(job):
    """k_all and kappa of one field"""
    h, c, case = job
    W = list(core_wave(h, c))
    q = Dual(2.0, h, max(reach(h), max((X * X - T * T).max() for X, T, _, _ in W) * 1.01), **CASES[case])
    return complex(np.mean([flux(X, T, P, PX, q.at(X, T)) for X, T, P, PX in W]) / target(2.0, h)), kappa(q, 2.0, h)


def write():
    from concurrent.futures import ProcessPoolExecutor
    C, rows = courses(), [dict(field=r["field"], h=r["h"]) for r in held.rows()]
    with ProcessPoolExecutor(3) as pool:
        for case in CASES:
            for r, v in zip(rows, pool.map(field, [(float(r["h"]), C[r["field"]], case) for r in rows])):
                for name, z in zip(("gain", "kappa"), v):
                    r[f"{name}_{case}_size"], r[f"{name}_{case}_turns"] = held.parts(z)
                print(case, r["field"], *map(rl.show, v), flush=True)
            with open(CSV, "w", newline="") as f:
                w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
    return 0


def value(r, name):
    return float(r[name + "_size"]) * np.exp(2j * math.pi * float(r[name + "_turns"]))


def scattered(k, L=14.0):
    from scipy.integrate import solve_ivp
    f = solve_ivp(lambda x, y: [y[1], (k * k + float(np.real(well(x)))) * y[0]], [-L, L], [1 + 0j, k], rtol=1e-11, atol=1e-14)
    a, b = f.y[0, -1], f.y[1, -1] / k
    return (a + b) / 2 * np.exp(-2 * k * L), (a - b) / 2


def passes(k):
    import mpmath as mp
    return complex(mp.gamma(1 + k) * mp.gamma(k) / mp.gamma(0.5 + k)**2 * (k - 1.5) / (k + 1.5))


def check():
    import mpmath as mp
    off = 0.0
    for k in (0.05 + 0.8j, -0.05 + 0.6j, 0.1 + 1.2j):
        t, r = scattered(k)
        off = max(off, abs(t / passes(k) - 1), abs(r * np.sin(math.pi * k) - 1))
    ok = rl.verdict(off < 1e-6, f"passage and reflection 1/sin(pi k) against an integration, within {off:.0e}")
    X, T, h = np.array([-6.0, -7.0, -5.0]), np.array([1.0, -1.0, 0.5]), 4.5
    q = Dual(2.0, h, 60.0, on=0.0)
    want = [complex(mp.exp(q.lam * math.atanh(-t / x)) * mp.besselj(-q.lam, math.sqrt(1.5 * (x * x - t * t)))) for x, t in zip(X, T)]
    off = np.abs(q.at(X, T)[0] / want - 1).max()
    ok &= rl.verdict(off < 1e-6, f"phi without reversals against the Bessel function, within {off:.0e}")
    C, off = courses(), 0.0
    for r in csv.DictReader(open(CSV)):
        if r["field"] in ("solution 2", "3.848_4.766", "4.505_4.811"):
            k, t = field((float(r["h"]), C[r["field"]], KW.get("mutate", "all")))
            off = max(off, abs(k - value(r, "gain_all")), abs(t - value(r, "kappa_all")))
            print(f"{r['field']}: gain {rl.show(k)}, kappa {rl.show(t)}")
    return 0 if rl.verdict(off < 3e-3, f"three rows again within {off:.1e} (bar 3e-3)") and ok else 1


def plane():
    import rest_length_review as review
    print("| D | F | growth at the reversal | 1/sin | second over first, C e^(z h): z | C |\n|---|---|---|---|---|---|")
    for D in (3.5, 4.0, 4.5, 5.0):
        for F in (3.0, 2.5, 2.0, 1.6):
            n, a, m = D - 2, math.atanh(1 / math.sqrt(D - 1)), math.sqrt(2 - (D - 2) / 4)
            q = complex(review.core_rapidity(D, F)[1])
            k, p = m * np.cosh(q - a), 1j * math.pi - q
            p = complex(p.real, (p.imag + math.pi) % (2 * math.pi) - math.pi)

            def weight(t):
                out = 1
                for i in range(8):
                    g = m * np.cosh(t + a + 2 * a * i)
                    out /= passes(g) if abs(g) < 60 else (g - 1.5) / (g + 1.5) * (1 + 1 / (4 * g))
                return out
            z, c = n / 2 * (1 + 2 * k + (p - q) / 2 / a), -np.exp(1j * math.pi * (p - q) / 2 / a) / np.sin(math.pi * k) * weight(p) / weight(q)
            print(f"| {D:g} | {F:g} | {k.real:.2f} {k.imag:+.2f} i | {rl.show(1 / np.sin(math.pi * k))} | {z.real:.2f} {z.imag:+.2f} i | {rl.show(c)} |")
    return 0


def power():
    for n in (1.5, 2.0, 2.5, 3.0):
        H = [v * 2 / n for v in (4.0, 4.5, 5.0, 5.5, 6.0)]
        K = [kappa(Dual(n, h, reach(h, n)), n, h) - 1 for h in H]
        p = np.polyfit([n * h / 2 for h in H], np.log(np.abs(K)), 1)
        print(f"n {n:g}: " + ", ".join(f"h {h:.2f} {rl.show(k)}" for h, k in zip(H, K)) + f"; size {math.exp(p[1]):.2f} e^({p[0]:.3f} nh/2)", flush=True)
    return 0


def table(use):
    """for every field: k, measured, 1 - kappa + k_all, e^(-L), and whether it lies between solutions 2 and 3, from solution 3 on"""
    H = held.rows()
    S = {r["field"]: r for r in csv.DictReader(open(CSV))}
    k, u = (np.array([held.value(r, w) for r in H]) for w in ("calculated", "measured"))
    new = np.array([1 - value(S[r["field"]], "kappa_" + use) + value(S[r["field"]], "gain_" + use) for r in H])
    h = np.array([float(r["h"]) for r in H])
    return k, u, new, np.exp(-np.array([float(r["wait"]) for r in H])), np.array([not r["field"].startswith("solution") for r in H]) & (h < 5.66), h > 5.66, H


def line(k, e, left, i):
    return np.linalg.lstsq(np.c_[e, e * k][i], left[i], rcond=None)[0]


def forecast():
    k, _, new, e, low, _, _ = table("all")
    a, b = line(k, e, k - new, low)
    print(f"a {rl.show(a)}, b {rl.show(b)} of a turn; k less the new gain: rms {np.sqrt(np.mean(abs(k - new)[low]**2)):.3f} on the 20 fields between solutions 2 and 3")
    return 0


def compare():
    use = KW.get("use", "all")
    k, u, new, e, low, high, H = table(use)
    found, want, turns = line(k, e, k - new, low), line(k, e, k - u, low), lambda v: np.angle(v) / 2 / math.pi
    ok = True
    for name, x, y in zip("ab", found, want):
        good = abs(abs(x / y) - 1) < 0.3 and abs(turns(x / y)) < 0.05
        ok &= good
        print(f"{name}: calculated {rl.show(x)}, fitted {rl.show(y)}, over each other {rl.show(x / y)}: {'found' if good else 'NOT found'}")
    rms, met = lambda v: np.sqrt(np.mean(np.abs(v)**2)), lambda q: int(((abs(abs(q) - 1) < 0.1) & (abs(turns(q)) < 0.05)).sum())
    for text, i in (("20 fields between solutions 2 and 3", low), ("7 rows from solution 3 on", high)):
        print(f"{text}: rms of gain less measured {rms((k - u)[i]):.3f} -> {rms((new - u)[i]):.3f}; within 10 % and 0.05 of a turn {met(k[i] / u[i])} -> {met(new[i] / u[i])}")
    for r, x, y, z in zip(H, u, k, new):
        print(f"  {r['field']:12s} measured {rl.show(x)}, calculated {rl.show(y)}, with all rounds {rl.show(z)}")
    return 0 if rl.verdict(ok, "a and b within 30 % and 0.05 of a turn") else 1


if __name__ == "__main__":
    todo = {"forecast": forecast, "compare": compare, "plane": plane, "write": write, "check": check, "power": power}
    sys.exit(todo[ARGS[0]]() if len(ARGS) == 1 and ARGS[0] in todo else __doc__)
