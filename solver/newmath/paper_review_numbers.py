#!/usr/bin/env python3
"""Referee's own values of the other printed numbers of paper/echofree: the rule against every dot of Figure 1, the
members at D = infinity, the zeros and signs of S(n), the constant b = 0.91026 and the phase -0.0452 at n = 1000, the zeros of S(n)
against the finite set of Theorem 3(b) (except) and the curve of Figure 2 (rough).

  python3 solver/newmath/paper_review_numbers.py [rule] [inf] [zeros] [phase] [except] [rough] [seventeen]   exit 0 when all printed digits are right
  python3 solver/newmath/paper_review_numbers.py phase --mutate eps               must exit 1
"""
import cmath
import math
import sys

import mpmath as mp
from flint import acb, arb, ctx

import paper_review_members as M

ctx.prec = 300
B = 0.91026
MUT = "eps" if "--mutate" in sys.argv else ""
what = [a for a in sys.argv[1:] if a in ("rule", "inf", "zeros", "phase", "except", "rough", "seventeen")] or ["rule", "inf", "zeros", "phase", "except", "rough"]
fails = []


def say(ok, t):
    print(("ok    " if ok else "FAIL  ") + t, flush=True)
    if not ok:
        fails.append(t)


# ---------------------------------------------------------------- D = infinity
# 2 F_g = F/g + lam (F-1) g/(F^2-g), g = 1 - 1/zeta; formal series of F - 1 = f at zeta = 0
def inf_series(lam, J):
    """f = sum f_i zeta^i. zeta^2 f_zeta = F_g ; g = (zeta-1)/zeta."""
    # multiply: 2 z^2 f' (z F^2 - (z-1)) (z-1) = F z (zF^2-(z-1)) + lam (F-1) (z-1)^2
    f = [mp.mpf(0)] * (J + 1)
    F = [mp.mpf(1)] + [mp.mpf(0)] * J
    F2 = [mp.mpf(0)] * (J + 1)
    G = [mp.mpf(0)] * (J + 1)       # G = zF^2 - z + 1
    G[0] = mp.mpf(1)
    F2[0] = mp.mpf(1)
    df = lambda i: (i - 1) * F[i - 1] if i >= 2 else mp.mpf(0)      # [z^2 f']_i
    for i in range(1, J + 1):
        G[i] = F2[i - 1] - (1 if i == 1 else 0)
        # lam f_i = 2 [z^2 f' G (z-1)]_i - [zFG]_i - lam(-2 f_{i-1} + f_{i-2})
        def gc(k):
            return mp.fdot((df(a), G[k - a]) for a in range(k + 1)) if k >= 0 else mp.mpf(0)
        v = 2 * (gc(i - 1) - gc(i)) - mp.fdot((F[a], G[i - 1 - a]) for a in range(i))
        f[i] = (v + lam * (2 * f[i - 1] - (f[i - 2] if i >= 2 else 0))) / lam
        F[i] = f[i]
        F2[i] = mp.fdot((F[a], F[i - a]) for a in range(i + 1))
    return f


def inf_im(lam):
    """Im F at zeta = -r for the solution that is real on 0 < zeta < 1 (DOP853, double precision)."""
    from scipy.integrate import solve_ivp
    lam = float(lam)
    z0 = lam / 2 / 40
    f = inf_series(mp.mpf(lam), 36)
    F0 = float(1 + sum(f[i] * mp.mpf(z0) ** i for i in range(36, 0, -1)))
    rhs = lambda z, F: ((F / (1 - 1 / z) + lam * (F - 1) * (1 - 1 / z) / (F * F - (1 - 1 / z))) / 2) / z**2
    r = 0.2 if lam < 1.3 else 0.6                    # inside the first singular point on zeta < 0 (at -1/3 for lam = 1)
    a = solve_ivp(lambda t, y: rhs(math.exp(t), y) * math.exp(t), (math.log(z0), math.log(r)), [F0], method="LSODA",
                  rtol=1e-13, atol=1e-15).y[0, -1]
    b = solve_ivp(lambda t, y: rhs(r * cmath.exp(1j * t), y) * 1j * r * cmath.exp(1j * t), (0, math.pi), [complex(a)],
                  method="DOP853", rtol=1e-13, atol=1e-15).y[0, -1]
    return b.imag


if "inf" in what or "rule" in what:
    mp.mp.dps = 25
    infm = []
    print("D = infinity: lam/2 = n k^2/2 at the members")
    for g in (0.5, 1.31, 2.22, 3.16, 4.10, 5.07):
        lo, hi = mp.mpf(2 * g - 0.08), mp.mpf(2 * g + 0.08)
        from scipy.optimize import brentq
        L = mp.mpf(brentq(inf_im, float(lo), float(hi), xtol=1e-13, rtol=1e-14))
        infm.append(L / 2)
        print("      ", mp.nstr(L / 2, 13), " Im F there", mp.nstr(inf_im(L), 3))
    say(abs(infm[0] - mp.mpf("0.5")) < 1e-9, "row 0 of D = infinity is 1/2")

# ---------------------------------------------------------------- Figure 1
if "rule" in what:
    print("The rule against the members: k^2 N - (m + 3/4 + b (1 - k^2/2)/(k sqrt n))")
    worst = 0
    for D in (4, 4.5, 5, 6, 7, 8, 10, 12, 16, 22, 42):
        n = D - 2
        row = []
        for m in range(5):
            # bracket from the rule itself
            L = m + 1.3
            for _ in range(50):
                k = math.sqrt(L / (L + n / 2))
                L = m + 0.75 + B * (1 - k * k / 2) / (k * math.sqrt(n))
            r = None
            for w in (0.004, 0.01, 0.03, 0.05, 0.08, 0.12):
                a, b = L + n / 2 - w, L + n / 2 + w
                fl = math.floor(L + n / 2)
                a, b = max(a, fl + 1e-3), min(b, fl + 1 - 1e-3)
                try:
                    r = M.root(M.arb(n), a, b)
                except ArithmeticError as e:
                    r = None
                if r is not None:
                    break
            if r is None:
                row.append("none")
                continue
            d = float(r) - n / 2 - L
            worst = max(worst, abs(d))
            row.append(f"{d:+.4f}")
        print(f"      D = {D}: {row}", flush=True)
    dd = [float(infm[m + 1]) - (m + 0.75 + B / math.sqrt(2 * float(infm[m + 1]))) for m in range(5)]
    print("      D = infinity:", [f"{x:+.4f}" for x in dd])
    worst = max([worst] + [abs(x) for x in dd])
    say(worst < 0.08, f"largest distance {worst:.4f}, printed: within 0.08")

# ---------------------------------------------------------------- zeros of S(n)
if "zeros" in what:
    mp.mp.dps = 60

    def Sn(n, J=260):
        """a_j n^{..}/Gamma at two j with one Richardson step: S(n) c_n up to O(1/J^2)."""
        n = mp.mpf(n)
        ctx.prec = 200
        an = arb(str(n))
        t = [arb(0), arb(2), 4 / an - 1]
        s2 = [arb(0), arb(0), arb(4)]
        for j in range(3, J + 1):
            s2.append(M.dot(t[1:j], t[j - 1:0:-1]))
            cub = M.dot(t[1:j], s2[j:1:-1]) * (j + 1) / 3 - s2[j]
            t.append(M.mid(-t[j - 1] + cub / an))
        def q(j):
            return mp.mpf(t[j].str(50, radius=False)) / ((4 / n) ** j * mp.gamma(j + 2 - n / 2))
        # Neville in 1/j
        js = [J - 10 * i for i in range(8)]
        v = [q(j) for j in js]
        for k in range(1, 8):
            for i in range(8 - k):
                v[i] = (js[i] * v[i] - js[i + k] * v[i + 1]) / (js[i] - js[i + k])
        return v[0]
    print("S(n) c_n from the growth of a_j")
    grid = [mp.mpf(x) / 10 for x in range(11, 125)]
    vals = [Sn(x) for x in grid]
    zs = []
    for x0, x1, f0, f1 in zip(grid, grid[1:], vals, vals[1:]):
        if f0 * f1 <= 0 and f1 != 0:
            z = mp.findroot(Sn, (x0, x1), solver="anderson", tol=1e-22, verify=False) if f0 != 0 else x0
            zs.append(z)
    print("      zeros between 1.1 and 12.4:", [mp.nstr(z, 12) for z in zs])
    for z, w in zip(zs, ("4", "6.109774", "8.167782", "10.205442")):
        say(abs(z - mp.mpf(w)) < mp.mpf("5.1e-7"), f"zero {mp.nstr(z, 10)}, printed {w}")
    say(all(v > 0 for x, v in zip(grid, vals) if x < 4), "S > 0 for 1 < n < 4")
    sg = "".join("+" if Sn(n) > 0 else "-" for n in range(5, 13))
    say(sg == "--++--++", f"signs at n = 5 .. 12: {sg}")

# ---------------------------------------------------------------- phase in the tip variables
if "phase" in what:
    import numpy as np
    from scipy.integrate import solve_ivp

    def tip_value(eps):
        """y1(0): real solution with h -> -1 on the upper side of the slit, from s = S0 by the formal series in h."""
        S0 = 4.2                  # below 1/sqrt(eps) = 5.6, where 1 + eps s^2 = 0 for the mirrored sign
        def A(s):
            return (1 + eps * s * s) / s**4
        # start: slow curve h = -1 + ..., found by iterating h = -(1 + (5A-B)h - h_om) (1+Ah)^2 ; two terms suffice at S0 with
        # contraction towards the slit solution when integrating inwards
        a, b = A(S0), eps / S0**2
        h = -1.0
        for _ in range(200):
            h = -(1 + (5 * a - b) * h) * (1 + a * h) ** 2
        y0 = S0 / (1 + a * h)
        f = lambda s, y: y * (y - s) * (y * y + eps) / (1 + eps * s * s)
        r = solve_ivp(f, (S0, 0), [y0], method="DOP853", rtol=1e-13, atol=1e-15)
        return r.y[0, -1]

    def phase(eps, eps2=None):
        """Theta - pi/4 at the end of the bottom line and its largest size on the ray |s| <= 4.5."""
        y1 = complex(tip_value(eps))
        yc = 1j * tip_value(-eps if eps2 is None else eps2)
        e = eps
        def Q(a, b, s):                       # (g(a) - g(b))/(a - b) for g = y (y - s)(y^2 + e), written out: no cancellation
            return ((a + b) * (a * a + b * b) - s * (a * a + a * b + b * b) + e * (a + b) - e * s) / (1 + e * s * s)
        def rhs(t, u, path, dpath):
            s = path(t)
            y1, yc, L = u
            d = dpath(t)
            g = lambda y: y * (y - s) * (y * y + e) / (1 + e * s * s)
            return [g(y1) * d, g(yc) * d, Q(yc, y1, s) * d]
        # L = ln(yc - y1)
        L0 = cmath.log(yc - y1)
        def theta(s, u, zeta_arg, z_arg, om):
            y1, yc, L = u
            # h_c - h_1 = -(s/A)(yc-y1)/(yc y1)
            A = (1 + e * s * s) / s**4
            w = cmath.phase(-(s / A) / (yc * y1)) + L.imag
            return w - om.imag - 4.5 * z_arg + 0.5 * zeta_arg
        def om_at(s, zeta_arg):
            z = e * s * s
            if abs(z) < 1e-3:
                ser = z * z / 2 - z**3 / 3 + z**4 / 4 - z**5 / 5 + z**6 / 6
                return ser / (2 * e * e)
            ln = math.log(abs(1 + z)) + 1j * zeta_arg
            return (z - ln) / (2 * e * e)
        ray = cmath.exp(1j * math.pi / 4)
        r = solve_ivp(rhs, (0, 4.5), [y1, yc, L0], args=(lambda t: t * ray, lambda t: ray), method="DOP853", rtol=1e-12,
                      atol=1e-14, dense_output=True)
        best = 0
        def red(x):
            return (x - math.pi / 4 + math.pi) % (2 * math.pi) - math.pi
        for t in np.linspace(0.05, 4.5, 90):
            u = r.sol(t)
            s = t * ray
            za = cmath.phase(1 + e * s * s)
            th = red(theta(s, u, za, math.pi / 2, om_at(s, za)))
            best = max(best, abs(th))
        u = r.y[:, -1]
        s0 = 4.5 * ray
        # path in z = eps s^2: z0 = i eps 20.25 ; go to the bottom line z = -X, X > 1, by a circle arc then outwards
        if e == 0:
            return red(theta(s0, u, 0, math.pi / 2, s0**4 / 4)), best
        z0 = e * s0**2
        rr = abs(z0)
        # outwards on the imaginary axis to |z| = 2, then the arc to z = -2, then out to -30/... with steps in ln z
        lz = lambda z: cmath.sqrt(z / e)
        X = 2.0
        path = lambda t: cmath.exp((math.log(rr) + t * (math.log(X / rr)) + 1j * math.pi / 2 - math.log(e)) / 2)
        dpath = lambda t: path(t) * math.log(X / rr) / 2
        r = solve_ivp(rhs, (0, 1), list(u), args=(path, dpath), method="DOP853", rtol=1e-12, atol=1e-14)
        path = lambda t: cmath.exp((math.log(X / e) + 1j * t) / 2)
        dpath = lambda t: path(t) * 0.5j
        r = solve_ivp(rhs, (math.pi / 2, math.pi), list(r.y[:, -1]), args=(path, dpath), method="DOP853", rtol=1e-12, atol=1e-14)
        s = path(math.pi)
        u = r.y[:, -1]
        return red(theta(s, u, math.pi, math.pi, om_at(s, math.pi))), best

    e = 1000 ** -0.5
    v, b = phase(e, None if not MUT else e)
    say(abs(v + 0.0452) < 6e-5, f"n = 1000: Theta - pi/4 = {v:.6f}, printed -0.0452; largest on the ray {b:.6f}")
    v2, b2 = phase(996 ** -0.5)
    print(f"      n = 996: {v2:.6f}, on the ray at most {b2:.6f}")
    say(f"{-math.pi/2*B/math.sqrt(1000):.4f}" == "-0.0452", f"-(pi/2) b/sqrt(1000) = {-math.pi/2*B/math.sqrt(1000):.6f}")
    # slope at eps = 0: Theta - pi/4 is odd in eps, so Theta/eps is extrapolated in eps^2
    es = [0.006, 0.012, 0.024]
    sl = [-(2 / math.pi) * phase(x)[0] / x for x in es]
    r1 = [(4 * sl[0] - sl[1]) / 3, (4 * sl[1] - sl[2]) / 3]
    b0 = (16 * r1[0] - r1[1]) / 15
    print(f"      b = -(2/pi) Theta'(0): {r1[1]:.7f}, {r1[0]:.7f} -> {b0:.7f}")
    say(abs(b0 - B) < 2e-5, f"b = {b0:.6f}, printed 0.91026: the last printed digit {'is right' if abs(b0 - B) < 5e-6 else 'is NOT right (a finding)'}")

# ---------------------------------------------------------------- is a zero of S(n) an exception of Theorem 3(b)?
if "except" in what:
    from scipy.integrate import solve_ivp
    print("k = 1: the solution from the center minus the series at the cone, over w^(n/2-2) exp(-n/(4w)); 0 would make n an exception")
    for ns in ("4", "6.109773852", "8.167782495", "10.205442178"):
        n = float(ns)
        ctx.prec = 200
        an = arb(ns)
        t = [arb(0), arb(2), 4 / an - 1]
        s2 = [arb(0), arb(0), arb(4)]
        for j in range(3, 61):
            s2.append(M.dot(t[1:j], t[j - 1:0:-1]))
            t.append(M.mid(-t[j - 1] + (M.dot(t[1:j], s2[j:1:-1]) * (j + 1) / 3 - s2[j]) / an))
        a = [0.0, 1.0] + [float(x) for x in t[2:]]
        # chi_y = n (y chi - 1)/(y - chi)^2, chi = n/((n+1) y) + ... ; errors at the start die like (y/y0)^n
        ws = [0.4, 0.3, 0.25, 0.2]
        r = solve_ivp(lambda y, c: n * (y * c - 1) / (y - c) ** 2, (400, 1 + ws[-1]), [n / (n + 1) / 400], method="LSODA", rtol=1e-13, atol=1e-15,
                      t_eval=[1 + w for w in ws])
        out = []
        for w, c in zip(ws, r.y[0]):
            term = [a[j] * w**j for j in range(1, 61)]
            k = min(range(6, 60), key=lambda j: max(abs(term[j]), abs(term[j - 1])))
            e = w ** (n / 2 - 2) * math.exp(-n / (4 * w))
            out.append(((1 - c - sum(term[:k])) / e, max(abs(term[k]), abs(term[k - 1])) / e))
        print(f"      n = {ns}: " + ", ".join(f"w = {w}: {v:+.4f} (series error {q:.0e})" for w, (v, q) in zip(ws, out)))
        good = [(v, q) for v, q in out if q < 0.05 * abs(v)]
        say(len(good) >= 2 and len({v > 0 for v, _ in good}) == 1, f"n = {ns}: the two solutions differ")

# ---------------------------------------------------------------- Figure 2
if "rough" in what:
    print("D = 4: C(N)/(R_l/2), C = limit of (solution - analytic curve)/w^N for w -> 0, and what Figure 2 plots, the same at a finite w")
    for N, l, fig in ((2.02, 2, -45.0761), (2.1, 2, -8.5821), (2.6, 2, 9.7843), (3.2, 3, -2.6915), (3.7, 3, 27.3288), (4.5, 4, 8.5403), (5.05, 5, -11.9373)):
        R = float(M.R_exact(2, l)) / 2
        c = []
        for w in (2e-4, 1e-4):
            M.W0 = arb(w)
            c.append(float(M.mismatch(2, arb(N)) / arb(w) ** arb(N)) / R)
        M.W0 = arb("0.015")
        c0 = 2 * c[1] - c[0]
        print(f"      N = {N}: C = {c0:+.3f}, plotted {fig:+.3f} ({100 * (fig / c0 - 1):+.0f}%), pole alone {-1 / (N - l):+.1f}")
        say((c0 > 0) == (fig > 0), f"N = {N}: same sign")

# ---------------------------------------------------------------- every zero of S(n) with 4 < n <= 40
if "seventeen" in what:
    from scipy.integrate import solve_ivp
    ctx.prec = 500
    mp.mp.dps = 60

    def late(n, J):
        """a_1 .. a_J of (3.3)"""
        an = arb(mp.nstr(n, 50))
        t, s2 = [arb(0), arb(2), 4 / an - 1], [arb(0), arb(0), arb(4)]
        for j in range(3, J + 1):
            s2.append(M.dot(t[1:j], t[j - 1:0:-1]))
            t.append(M.mid(-t[j - 1] + (M.dot(t[1:j], s2[j:1:-1]) * (j + 1) / 3 - s2[j]) / an))
        return t

    def Sv(n, J=560):
        t = late(n, J)
        js = [J - 30 * i for i in range(10)]
        v = [mp.mpf(t[j].str(60, radius=False)) / ((4 / n) ** j * mp.gamma(j + 2 - n / 2)) for j in js]
        for k in range(1, 10):
            for i in range(10 - k):
                v[i] = (js[i] * v[i] - js[i + k] * v[i + 1]) / (js[i] - js[i + k])
        return v[0]
    grid = [mp.mpf("4.3") + mp.mpf("0.42") * i for i in range(86)]
    grid = [x for x in grid if x < 40] + [mp.mpf(40)]
    vals = [Sv(x) for x in grid]
    zs = []
    for a, b, fa, fb in zip(grid, grid[1:], vals, vals[1:]):
        if fa * fb < 0:
            zs.append(mp.findroot(Sv, (a, b), solver="anderson", tol=1e-24, verify=False))
    print(f"      zeros of S(n) for 4.3 < n <= 40: {[mp.nstr(z, 9) for z in zs]}")
    say(len(zs) == 17, f"{len(zs)} zeros between n = 4 and n = 40, printed 17")
    good = 0
    for z in zs:
        n = float(z)
        a = [0.0, 1.0] + [float(x) for x in late(z, 150)[2:]]
        ws = [n / d for d in (20, 28, 36, 46, 58, 72)]              # exp(-n/(4w)) from 7e-3 to 2e-8
        r = solve_ivp(lambda y, c: n * (y * c - 1) / (y - c) ** 2, (2000, 1 + ws[-1]), [n / (n + 1) / 2000], method="DOP853", rtol=3e-14, atol=1e-18,
                      t_eval=[1 + w for w in ws])
        out = []
        for w, c in zip(ws, r.y[0]):
            term = [a[j] * w**j for j in range(1, 151)]
            k = min(range(4, 149), key=lambda j: max(abs(term[j]), abs(term[j - 1])))
            out.append((1 - c - sum(term[:k]), 3 * max(abs(term[k]), abs(term[k - 1])) + 1e-12))
        w, (v, q) = max(zip(ws, out), key=lambda t: abs(t[1][0]) / t[1][1])
        ok = abs(v) > 10 * q
        good += ok
        print(f"      n = {n:.6f}: at w = {w:.3f} the solution minus the series is {v:+.2e} (error {q:.0e}){'' if ok else '  too close'}", flush=True)
    say(good == len(zs), f"the two solutions differ at {good} of {len(zs)} zeros")

print(f"\n{len(fails)} failures")
sys.exit(1 if fails else 0)
