#!/usr/bin/env python3
"""Numerical checks of the statements of the #1329 leanstrip library (proof/FORMAL.md rows 79 to 81).

Shares only the statements with the Lean files (DSS/StripMap.lean, StripBoundary.lean, StripLemma1.lean, StripStep2.lean):
the map, its inverse, the boundary values and the bounds are recomputed with numpy and mpmath, by Newton's method from
many starting points, not by the Lean proof (levels of Im omega, monotone pieces). From lean/:

    ~/venv/bin/python review/check_leanstrip.py                # exit 0
    ~/venv/bin/python review/check_leanstrip.py --mutate=NAME  # exit 1; NAME in slit, sign, constant, branch, side,
                                                                #         tip, fixed, real, interval, interval

M = n/2, L = n kappa/2, kappa = L/M, N = M + L; omega(zeta) = N ln((zeta + kappa)/(1 + kappa)) - M ln zeta.
"""
import sys
import numpy as np
import mpmath as mp

mp.mp.dps = 25
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
bad = []
rng = np.random.default_rng(1329)


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (("  " + detail) if detail else ""))
    if not ok:
        bad.append(name)


def params():
    n = float(np.exp(rng.uniform(np.log(0.4), np.log(30))))
    k = float(np.exp(rng.uniform(np.log(0.05), np.log(20))))
    return n, k


def omega(z, n, k):
    """the note's formula with principal logarithms (arguments in [0, pi] on the closed upper half plane)"""
    M, L = n / 2, n * k / 2
    N = M + L
    zc = np.asarray(z, dtype=complex)
    if MUT == "branch":      # the other branch of ln zeta: a plausible slip
        return N * (np.log(zc + k) - np.log(1 + k)) - M * (np.log(zc) - 2j * np.pi)
    return N * (np.log(zc + k) - np.log(1 + k)) - M * np.log(zc)


def domega(z, n, k):
    L = n * k / 2
    return L * (z - 1) / (z * (z + k))


def newton(w, n, k, starts, iters=80):
    """solutions of omega(z) = w in the open upper half plane, by Newton's method in s = ln z from many starting points"""
    s = np.log(starts.astype(complex))
    for _ in range(iters):
        z = np.exp(s)
        with np.errstate(all="ignore"):
            f = omega(z, n, k) - w
            d = domega(z, n, k) * z
            step = f / d
            mag = np.abs(step)
            step = np.where(mag > 1.0, step / mag, step)             # at most 1 in the logarithm
        s = s - step
        s = np.where(s.imag <= 1e-9, s.real + 1e-9j + 1e-6j, s)     # stay in the upper half plane
        s = np.where(s.imag >= np.pi, s.real + (np.pi - 1e-6) * 1j, s)
    z = np.exp(s)
    with np.errstate(all="ignore"):
        res = np.abs(omega(z, n, k) - w)
    ok = (res < 1e-9 * (1 + abs(w))) & (z.imag > 1e-12) & np.isfinite(z)
    return z[ok]


def starts_for(n, k):
    """starting points: spread over scales, and clustered at the three singular points 0, -kappa, infinity"""
    t = rng.uniform(0.01, np.pi - 0.01, 600)
    r = np.exp(rng.uniform(np.log(1e-3), np.log(1e3), 600))
    s = r * np.exp(1j * t)
    r2 = np.exp(rng.uniform(np.log(1e-13), np.log(1.0), 300))
    s2 = -k + r2 * np.exp(1j * t[:300])                      # near the cone
    s3 = r2 * np.exp(1j * t[300:])                           # near the center
    s4 = np.exp(rng.uniform(np.log(1.0), np.log(1e8), 200)) * np.exp(1j * rng.uniform(0.01, np.pi - 0.01, 200))
    return np.concatenate([s, s2, s3, s4])


# -------------------------------------------------- 1. the formula against mpmath's principal logarithms (planted)
n0, k0 = 3.0, 0.7
for z in [0.3 + 0.2j, -2 + 0.5j, 4 + 0.01j, -0.4 + 2j, 1 + 1e-3j]:
    zm = mp.mpc(z)
    M, L = mp.mpf(n0) / 2, mp.mpf(n0) * mp.mpf(k0) / 2
    ref = (M + L) * mp.log((zm + k0) / (1 + k0)) - M * mp.log(zm)
    check(f"omega formula at {z}", abs(complex(ref) - omega(z, n0, k0)) < 1e-12)

# -------------------------------------------------- 2. omega is one to one onto the slit strip (Newton, many starts)
n_ok = n_levels = 0
worst_gap = 0.0
for trial in range(120):
    n, k = params()
    M, L = n / 2, n * k / 2
    for _ in range(12):
        c = float(rng.uniform(-M * np.pi, L * np.pi))
        x = float(rng.uniform(-8 * (M + L), 8 * M))            # zeta + kappa ~ e^(x/N), zeta ~ e^(-x/M) stay resolvable
        if rng.random() < 0.08:
            c = 0.0
        w = complex(x, c)
        sols = newton(w, n, k, starts_for(n, k))
        n_levels += 1
        on_slit = (c == 0.0 and x >= 0.0)
        if MUT == "slit":
            on_slit = False                     # claim: the slit is in the image
        if on_slit:
            check_ok = len(sols) == 0
        else:
            check_ok = len(sols) >= 1
            if check_ok and len(sols) > 1:
                gap = np.max(np.abs(sols - sols[0]) / (1 + np.abs(sols[0])))
                worst_gap = max(worst_gap, gap)
                check_ok = gap < 1e-6
        if check_ok:
            n_ok += 1
        elif n_levels - n_ok < 4:
            print("   level fails: n=%.3g kappa=%.3g w=%s sols=%s" % (n, k, w, sols[:3]))
check("one to one and onto the slit strip: %d random levels, none on the slit has a preimage" % n_levels,
      n_ok == n_levels, f"{n_ok}/{n_levels}, worst spread of the Newton solutions {worst_gap:.2e}")

# the image of H lies in the strip and avoids the slit (the other inclusion), also very near the real axis
viol = 0
for _ in range(20000):
    n, k = params()
    M, L = n / 2, n * k / 2
    z = complex(np.exp(rng.uniform(-6, 6)) * rng.choice([-1, 1]), np.exp(rng.uniform(-14, 3)))
    if abs(z) < 1e-4 or abs(z + k) < 1e-4 or abs(z) > 1e5:
        continue
    w = omega(z, n, k)
    if not (-M * np.pi < w.imag < L * np.pi):
        viol += 1
    if abs(w.imag) < 1e-13 * max(1, abs(w)) and w.real >= 1e-9 and MUT != "slit":
        viol += 1
check("omega(H) avoids the slit and lies in -M pi < Im < L pi (20000 points)", viol == 0, f"{viol} violations")

# -------------------------------------------------- 3. boundary values on the real axis
n, k = 2.6, 1.3
M, L = n / 2, n * k / 2
bv = []
for x in [-9.0, -3.0, -k - 1e-3]:
    w = omega(x + 0j * 1e-30, n, k)           # arg = pi on both logs
    bv.append(abs(w.imag - L * np.pi) < 1e-9)
for x in [-k + 1e-3, -0.5, -1e-3]:
    w = omega(complex(x, 1e-300), n, k)
    bv.append(abs(w.imag + M * np.pi) < 1e-9)
for x in [1e-3, 0.4, 1.0, 2.5, 50.0]:
    w = omega(complex(x, 1e-300), n, k)
    bv.append(abs(w.imag) < 1e-9 and w.real > -1e-9)
check("Im omega = L pi (zeta < -kappa), -M pi (-kappa < zeta < 0), 0 (zeta > 0); Re omega >= 0 on zeta > 0", all(bv))


def Fre(x, n, k):
    M, L = n / 2, n * k / 2
    return (M + L) * np.log(abs(x + k)) - M * np.log(abs(x)) - (M + L) * np.log(1 + k)


mono = []
for _ in range(60):
    n, k = params()
    xs = np.linspace(1e-3, 0.999, 400)
    mono.append(np.all(np.diff(Fre(xs, n, k)) < 0))           # strictly decreasing on (0, 1)
    if MUT == "side":
        xs = np.linspace(1.001, 60, 400)
        mono[-1] = np.all(np.diff(Fre(xs, n, k)) < 0)       # wrong side
    else:
        xs = np.linspace(1.001, 60, 400)
        mono.append(np.all(np.diff(Fre(xs, n, k)) > 0))      # strictly increasing on (1, infinity)
    xs = np.linspace(-k + 1e-3, -1e-3, 400)
    mono.append(np.all(np.diff(Fre(xs, n, k)) > 0))          # increasing on (-kappa, 0)
    xs = np.linspace(-80, -k - 1e-3, 400)
    mono.append(np.all(np.diff(Fre(xs, n, k)) < 0))          # decreasing on (-infinity, -kappa)
    mono.append(abs(Fre(1.0, n, k)) < 1e-12 and Fre(0.5, n, k) > 0 and Fre(2.0, n, k) > 0)
check("Fre: decreasing on (0,1), increasing on (1,oo), (-kappa,0); decreasing on (-oo,-kappa); Fre(1)=0 minimum",
      all(mono))

# -------------------------------------------------- 4. the sign of Im omega near the slit, from above
sg = []
for _ in range(400):
    n, k = params()
    x = float(np.exp(rng.uniform(-3, 4)))
    if abs(x - 1) < 1e-2:
        continue
    y = 1e-6 * x
    w = omega(complex(x, y), n, k)
    want = -1 if x < 1 else 1
    if MUT == "sign":
        want = -want
    sg.append(np.sign(w.imag) == want)
check("Im omega(x + i0) has the sign of x - 1 (x > 0), 400 points", all(sg))

# -------------------------------------------------- 5. the tip and the omitted value 1
tip = []
for _ in range(50):
    n, k = params()
    w = omega(1.0 + 0j, n, k)
    tip.append(abs(w) < 1e-12)
    if MUT == "tip":
        tip[-1] = abs(omega(1.0 + 0.5j, n, k)) < 1e-12
check("omega(1) = 0 (the tip), so zeta omits 1 away from omega = 0", all(tip))

# -------------------------------------------------- 6. Lemma 1 on the strip: |zeta (zeta + kappa) / (L (zeta - 1)(zeta - c0))| <= 4/d
worst = 0.0
cnt = 0
for trial in range(250):
    n, k = params()
    M, L = n / 2, n * k / 2
    for fam in ("up", "lo", "st"):
        for _ in range(8):
            if fam == "up":
                w = complex(rng.normal(0, 4 * (1 + M + L)), rng.uniform(0, L * np.pi))
            elif fam == "lo":
                w = complex(rng.normal(0, 4 * (1 + M + L)), rng.uniform(-M * np.pi, 0))
            else:
                w = complex(-abs(rng.normal(0, 4 * (1 + M + L))), rng.uniform(-M * np.pi, L * np.pi))
            if abs(w) < 1e-6 or abs(w.imag) < 1e-9 or w.imag > L * np.pi - 1e-9 or w.imag < -M * np.pi + 1e-9:
                continue
            if fam == "up" and w.imag <= 0 or fam == "lo" and w.imag >= 0:
                continue
            d = min(abs(w), L * np.pi / 2, M * np.pi / 2) if fam != "st" else min(abs(w), (M + L) * np.pi / 2)
            sols = newton(w, n, k, starts_for(n, k))
            if len(sols) == 0:
                continue
            z = sols[0]
            cnt += 1
            for c0 in (0.0, -k, 1.0):
                a = z * (z + k) / (L * (z - 1) * (z - c0))
                worst = max(worst, abs(a) * d / 4)
lim = 1.0 if MUT != "constant" else 0.5
check("Lemma 1: |a_i| d / 4 <= 1 over %d random points (max %.3f)" % (cnt, worst), worst <= lim)
check("Lemma 1: the bound is not trivial (max >= 0.05)", worst >= 0.05)

# -------------------------------------------------- 7. the contraction constants of step 2: (17/64) sqrt2 and (15/64) sqrt2 < 1/2
check("(17/64) sqrt 2 < 1/2 and (15/64) sqrt 2 < 1/2", 17 / 64 * 2 ** 0.5 < 0.5 and 15 / 64 * 2 ** 0.5 < 0.5)

# -------------------------------------------------- 7b. the boundary values lie in the intervals of the note
iv = []
for _ in range(60):
    n, k = params()
    M, L = n / 2, n * k / 2
    x = float(rng.uniform(0.3, 6) * min(M, 1.0))
    eps = 1e-7
    for name, w in (("up", complex(x, eps)), ("lo", complex(x, -eps)),
                    ("top", complex(-x, L * np.pi - eps)), ("bot", complex(-x, -M * np.pi + eps))):
        sols = newton(w, n, k, starts_for(n, k))
        if len(sols) == 0:
            continue
        z = sols[0]
        if abs(z.imag) > 1e-3 * (1 + abs(z)):
            continue                                                     # not yet close to the real axis: skip
        if name == "up":
            iv.append(z.real > 1 - 1e-6 if MUT != "interval" else z.real < 1)
        elif name == "lo":
            iv.append(0 < z.real < 1 + 1e-6)
        elif name == "top":
            iv.append(z.real < -k + 1e-6)
        else:
            iv.append(-k - 1e-6 < z.real < 1e-6)
check("boundary values: zeta >= 1 above the slit, 0 < zeta <= 1 below, zeta < -kappa top, -kappa < zeta < 0 bottom "
      "(%d points)" % len(iv), len(iv) > 40 and all(iv))

# -------------------------------------------------- 8. step 2 on a right invariant region: the fixed point of the horizontal operator
# e(w) = -int_0^oo exp(-t) b(a(w + t), e(w + t)) dt on a model: a_i(w) = c_i / (1 + w^2) on the real line, solved by iteration
# on a grid, and checked against the ODE e' = e + b by finite differences.
def bfun(a1, a2, a3, e):
    return (e - 1) * (1 / (1 + (a1 * (e - 1) + a1 * (a1 - a3) / 4 * (e - 1) ** 2)) - 1 + ((5 * a1 - a2) / 2 - a3))


xs = np.linspace(0, 60, 24001)
h = xs[1] - xs[0]
A1 = 0.03 / (1 + 0.01 * xs ** 2) * (1 + 0.2j)
A2 = 0.025 / (1 + 0.02 * xs ** 2)
A3 = 0.02 / (1 + 0.01 * xs ** 2) * (1 - 0.3j)
e = np.zeros_like(xs, dtype=complex)
for it in range(200):
    B = bfun(A1, A2, A3, e)
    # Te(x_j) = -int_{x_j}^oo exp(x_j - s) B(s) ds, by backward recursion with the trapezoid rule
    T = np.zeros_like(e)
    for j in range(len(xs) - 2, -1, -1):
        T[j] = np.exp(-h) * T[j + 1] - 0.5 * h * (B[j] + np.exp(-h) * B[j + 1])
    err = np.max(np.abs(T - e))
    e = T
    if err < 1e-14:
        break
resid = np.max(np.abs(np.gradient(e, h)[10:-10] - (e + bfun(A1, A2, A3, e))[10:-10]))
sup = np.max(np.abs(e))
okfix = sup <= 17 / 64 * 2 ** 0.5 and resid < 1e-5
if MUT == "fixed":
    okfix = resid < 1e-12
check("step 2, horizontal operator: |e| <= 17/64 sqrt2 and e' = e + b (sup %.4f, ODE residual %.1e, %d iterations)"
      % (sup, resid, it + 1), okfix)

# the other solutions of the ODE are not bounded: an initial value off by 1e-6 at x = 0 grows like e^x
def rhs(x, ev):
    j = min(int(round(x / h)), len(xs) - 1)
    return ev + bfun(A1[j], A2[j], A3[j], ev)


ev = e[0] + 1e-6
ee = e[0]
dx = h
xcur = 0.0
for j in range(0, 20000):
    k1 = rhs(xcur, ev); k2 = rhs(xcur + dx / 2, ev + dx / 2 * k1); k3 = rhs(xcur + dx / 2, ev + dx / 2 * k2)
    k4 = rhs(xcur + dx, ev + dx * k3)
    ev = ev + dx / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    xcur += dx
grow = abs(ev - e[20000])
okgrow = grow > 1.0
if MUT == "fixed":
    okgrow = grow < 1e-3
check("step 2: a solution of the ODE with another value at x = 0 leaves the ball (difference at x = 20: %.3g)" % grow,
      okgrow)

# reality: real a_i give a real fixed point
A1r, A2r, A3r = A1.real, A2.real, A3.real
e = np.zeros_like(xs, dtype=complex)
for it in range(200):
    B = bfun(A1r, A2r, A3r, e)
    T = np.zeros_like(e)
    for j in range(len(xs) - 2, -1, -1):
        T[j] = np.exp(-h) * T[j + 1] - 0.5 * h * (B[j] + np.exp(-h) * B[j + 1])
    if np.max(np.abs(T - e)) < 1e-14:
        e = T
        break
    e = T
okreal = np.max(np.abs(e.imag)) < 1e-14
if MUT == "real":
    okreal = np.max(np.abs(bfun(A1, A2, A3, e).imag)) < 1e-14
check("step 2: real data give a real solution", okreal)

print("FAILED: " + ", ".join(bad) if bad else "all checks passed")
sys.exit(1 if bad else 0)
