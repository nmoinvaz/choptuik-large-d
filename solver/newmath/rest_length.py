#!/usr/bin/env python3
"""What sets the length of a rest: the core's wave against the tails of the later reversals (notes/REST_LENGTH.md, #1326).

n = D - 2, s = sqrt(D-1), w0 = 2 arcoth s, h half the period, d = n h/2, m^2 = 2 - n/4, mu = d/w0, nu = pi/w0, lam = mu + i nu. A rest is a wedge of the flat plane
X = sqrt(n) ln r, T = sqrt(2n)|phi| with the boost's fixed point as origin, X = -rho cosh eta, T = rho sinh eta (notes/REST_WAVE.md section 1). Psi = r^(n/2) dy.

    I Theta_c = 8 Theta exp(-2d + lam (theta + w0/2)),   I = integral over a rest of (Psi d_n phi - phi d_n Psi) ds,   phi = exp(lam eta) J_(-lam)(m rho)

Run from the repository's root as `python3 solver/newmath/rest_length.py CMD`. A CMD exits 1 when a bar is missed, and each --mutate= must exit 1.

  steps   [--mutate=tail|sum|flux]          each step of the derivation that is an identity, by numbers
  sum     [--mutate=mass|period|bare|rate]  the relation at D 4 from the center's field alone, solutions 2 to 6 (solution_harmonics.csv). rate does not exit 1, see the note
  solved  DIR                               the relation over the solved leftover field of states, D 3.5 to 6. DIR as in rest_wave.py. Exits 1: D 5 and 6 miss
  periods                                   h and A at D 4 from the relation and the shape of one solution. Exits 1: the bar of 1 % is missed
  index   [--mutate=index]                  turns added by one solution with a complex index, a repair that failed. Exits 1
  power   [--mutate=boost]                  the growing part as a power of the core's size: states against the geometry of the chain
  pair                                      leading exponents only: the ratio of the two parts is not one number. Exits 1

--held reads also what was kept unused. Float64, mpmath for the Bessel functions. `solved` needs multidouble 6.7 or newer (requirements-dd.txt)."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
HELD = {4.5, 5.6, 6.5, 7.5}
SHOWN = (3.4, 3.5, 3.6, 3.7, 3.8, 3.9, 4.0, 4.3, 4.8, 5.0, 5.4, 6.0, 7.0)

argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import period_closure as pc  # noqa: E402
import rest_wave as rw  # noqa: E402
import reversal_chain as chain  # noqa: E402
sys.argv = argv


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def solved():
    """(D, solution): half period and size at the center, without the states kept back"""
    S = {}
    for r in csv.DictReader(open(os.path.join(HERE, "center_size.csv"))):
        if r["D"] != "inf" and float(r["miss"] or 0) < 1e-7 and float(r["tail"] or 0) < 1e-7:
            S[float(r["D"]), int(r["solution"])] = float(r["h"]), float(r["A"])
    for r in csv.DictReader(open(os.path.join(HERE, "rest_least.csv"))):
        S.setdefault((float(r["D"]), int(r["solution"])), (float(r["half_period"]), float(r["half_period"]) * float(r["mean_rate"]) / 2))
    if "held" not in KW:
        S = {k: v for k, v in S.items() if k[0] not in HELD and k[1] < 7}
    return S


def complex_turns(D, h, A):
    """turns from the light cone to the core for a wave with the index mu + i nu, nu = pi/w0: half the phase of T_0 of REST_RETURN.md, unwrapped from the real index"""
    import mpmath as mp
    mp.mp.dps = 40
    n, s, w0, m2 = pc.patch(D)
    mu, z, nu = n * h / 2 / w0, mp.mpf(math.sqrt(m2) * chain.distance(A, 2 * h, D)), math.pi / w0 * (1.1 if MUT == "index" else 1)
    a = pc.argument(mu, float(z))
    up = dn = a
    for t in np.linspace(0, nu, 25)[1:]:
        for sign in (1, -1):
            v = float(mp.arg(mp.hankel1(mp.mpc(mu, sign * t), z)))
            old = up if sign == 1 else dn
            v += 2 * math.pi * round((old - v) / 2 / math.pi)
            if sign == 1:
                up = v
            else:
                dn = v
    return ((up + dn) / 2 + math.pi * mu) / 2 / math.pi


def index():
    S, ok, worst = solved(), True, {}
    print("   D  pair  real index  complex index")
    for D in sorted({d for d, _ in S}):
        ks = sorted(k for d, k in S if d == D)
        if D not in SHOWN and "held" not in KW:
            continue
        for k in ks:
            if k >= 2 and k + 1 in ks:
                a = pc.turns(D, *S[D, k + 1]) - pc.turns(D, *S[D, k])
                c = complex_turns(D, *S[D, k + 1]) - complex_turns(D, *S[D, k])
                worst[D, k] = c - 1
                print(f"{D:6g}  {k}-{k + 1}   {a:.4f}      {c:.4f}")
    at4 = [abs(v) for (D, k), v in worst.items() if D == 4 and k >= 4]
    ok &= verdict(at4 and max(at4) < 0.005, f"D 4, solutions 4 to 6: one turn within {max(at4):.4f} with the complex index (bar 0.005)")
    rest = [abs(v) for (D, k), v in worst.items() if 4.5 <= D <= 7 and k >= 4]
    ok &= verdict(max(rest) < 0.01, f"D 4.5 to 7, solutions 4 and up: within {max(rest):.4f} (bar 0.01)")
    return 0 if ok else 1


def power():
    """ln G = -2(s-1) h + const on the exact reversal, ln X_c = -h (f-1)(s+1)/4 + const on the chain: the power is 8 (s-1)/((s+1)(f-1))"""
    S, X = solved(), {}
    for r in csv.DictReader(open(os.path.join(HERE, "flow_shell_states.csv"))):
        D, k = float(r["D"]), int(r["solution"])
        if D not in HELD or "held" in KW:
            X[D, k] = float(r["h"]), math.log(float(r["X_core"]))
    ok, far = True, []
    print("   D  pair  core / cone  power, states  rate f  power, geometry   off")
    for D, k in sorted(X):
        if (D, k + 1) in X and (D, k) in S and (D, k + 1) in S:
            s = math.sqrt(D - 1) * (1.05 if MUT == "boost" else 1)
            solved_power = 2 * (math.sqrt(D - 1) - 1) * (X[D, k + 1][0] - X[D, k][0]) / (X[D, k][1] - X[D, k + 1][1])
            f = 2 * (S[D, k + 1][1] - S[D, k][1]) / (S[D, k + 1][0] - S[D, k][0])
            p = 8 * (s - 1) / (s + 1) / (f - 1)
            off = p / solved_power - 1
            far.append((D, off))
            print(f"{D:5g}  {k}-{k + 1}   {math.exp(X[D, k + 1][1]):.4f}      {solved_power:7.3f}       {f:.4f}    {p:7.3f}        {100 * off:+.1f} %")
    low = max(abs(o) for D, o in far if D <= 6)
    ok &= verdict(low < 0.04, f"up to D 6 the power is that of the geometry within {100 * low:.1f} % (bar 4 %)")
    high = [abs(o) for D, o in far if D >= 7]
    ok &= verdict(high and min(high) > 0.2, f"at D 7, where the core fills the cone, it is not: off by {100 * min(high):.0f} % or more (bar 20 %)")
    return 0 if ok else 1


def pair():
    """(1) ln of the size of the later reversals' tails over that of the core's wave, both as parts that are not smooth at the light cone (by hand, leading order):
    s sqrt(b^2+d^2)/2 - 3 d/2 - (d/w0)(artanh(d/sqrt(b^2+d^2)) - artanh(s/3)). One number per D would be a second relation. (2) equal sizes for long rests are f = 3/s"""
    S, ok, rise, over = solved(), True, [], []
    print("   D  pair   ln(tails/core)   rise    rate f   3/s")
    for D in sorted({d for d, _ in S}):
        n, s, w0, _ = pc.patch(D)
        if (D not in SHOWN and "held" not in KW) or s >= 3:
            continue
        E = {}
        for k in sorted(k for d, k in S if d == D and k >= 2):
            h, A = S[D, k]
            d = n * h / 2
            x = math.hypot(chain.distance(A, 2 * h, D), d)
            E[k] = s * x / 2 - 1.5 * d - d / w0 * (math.atanh(d / x) - math.atanh(s / 3))
        for k in E:
            if k + 1 in E:
                f = 2 * (S[D, k + 1][1] - S[D, k][1]) / (S[D, k + 1][0] - S[D, k][0])
                over.append((D, k, f - 3 / s))
                if k >= 3:
                    rise.append(E[k + 1] - E[k])
                print(f"{D:5g}  {k}-{k + 1}  {E[k]:6.2f} {E[k + 1]:6.2f}   {E[k + 1] - E[k]:+.3f}   {f:.4f}  {3 / s:.4f}")
    ok &= verdict(max(abs(r) for r in rise) < 0.3, f"the ratio is one number per D: it moves by {min(rise):+.2f} to {max(rise):+.2f} per solution (bar 0.3)")
    ok &= verdict(min(v for _, _, v in over) > 0, f"every rate lies above 3/s, the nearest by {min(v for _, _, v in over):.3f}")
    fall = all(b < a for (D, k, a), (E_, j, b) in zip(over, over[1:]) if D == E_ and j == k + 1)
    ok &= verdict(fall, "and it falls toward it with the solution's number at every D")
    return 0 if ok else 1


# the relation

def through(M):
    """the factor T(Omega) of PERIOD_CLOSURE.md section 3 for a wave e^(M chi), M = -i Omega"""
    import mpmath as mp
    if abs(M) > 1e5:
        return (1 + 1 / (4 * M)) * (1.5 - M) / (1.5 + M)
    return mp.exp(mp.loggamma(1 + M) + mp.loggamma(M) - 2 * mp.loggamma(0.5 + M)) * (1.5 - M) / (1.5 + M)


def between(D, theta):
    """prod over i >= 1 of -1/T(m cosh(theta + i w0)): a wave of rapidity theta against the next reversal, through the reversals in between"""
    import mpmath as mp
    _, _, w0, m2 = pc.patch(D)
    out = mp.mpf(1)
    for i in range(1, 40):
        out *= -1 / through(math.sqrt(m2) * mp.cosh(theta + i * w0))
    return complex(out)


def core_theta(D, F):
    """complex rapidity of the steady core's tail of rate F against the next reversal: dy falls like exp(g ln r) at a fixed field"""
    import mpmath as mp
    n, _, w0, m2 = pc.patch(D)
    a, b, m = F * F - 1, n * F * F, math.sqrt(m2)
    g = complex(-b, -math.sqrt(8 * a * b - b * b)) / (2 * a)
    return complex(mp.log(g / (math.sqrt(n) * F * m) + (math.sqrt(n) / 2 + g / math.sqrt(n)) / m)) - w0 / 2


def target(D, h):
    n, s, w0, _ = pc.patch(D)
    d, th = n * h / 2, math.atanh(s / 3)
    return 8 * between(D, th).real * np.exp(-2 * d + complex(d / w0, math.pi / w0) * (th + w0 / 2))


def flux(D, h, X, T, P, PX, mass=None):
    """running integral of Psi d_n phi - phi d_n Psi along a curve X(T) on which Psi = P and d_X Psi = PX"""
    import mpmath as mp
    _, _, w0, m2 = pc.patch(D)
    m, lam = math.sqrt(mass or m2), mp.mpc((D - 2) * h / 2 / w0, math.pi / w0)
    rho, eta = np.sqrt(X * X - T * T), np.arctanh(-T / X)
    J = np.array([complex(mp.exp(lam * e) * mp.besselj(-lam, m * r)) for e, r in zip(eta, rho)])
    J1 = np.array([complex(mp.exp(lam * e) * (mp.besselj(-lam - 1, m * r) - mp.besselj(-lam + 1, m * r)) / 2 * m) for e, r in zip(eta, rho)])
    ch, sh = np.cosh(eta), np.sinh(eta)
    JT, JX = -sh * J1 + ch / rho * complex(lam) * J, -ch * J1 + sh / rho * complex(lam) * J
    dT, dX = np.gradient(T), np.gradient(X)
    PT = (np.gradient(P) - PX * dX) / dT
    return -np.cumsum((P * JX - J * PX) * dT + (P * JT - J * PT) * dX)


def center(k):
    """a rest of solution k at D 4: the field f = sqrt2 |phi|, rising, L = ln(time left) on the plane and F = df/d(-ln T), from solution_harmonics.csv"""
    R = [r for r in csv.DictReader(v for v in open(os.path.join(HERE, "solution_harmonics.csv")) if v[0] != "#") if r["solution"] == str(k)]
    h, w = float(R[0]["period"]) / 2, 2 * math.pi / float(R[0]["period"])
    C = {u: np.array([(int(r["n"]), float(r["cos_part"]), float(r["sin_part"])) for r in R if r["function"] == u]).T for u in ("center", "cone", "radius")}

    def at(u, t, slope=False):
        j, a, b = C[u]
        x = np.outer(t, j * w)
        return np.cos(x) @ (b * j * w) - np.sin(x) @ (a * j * w) if slope else np.cos(x) @ a + np.sin(x) @ b
    t = np.linspace(-3 * h, 5 * h, 120001)
    lnr, cone = np.log(at("radius", t)) - t, math.sqrt(2) * at("cone", t)
    g = np.gradient(cone, -lnr)
    i = np.where((t > 0.4 * h) & (t < 1.6 * h))[0]
    i = i[np.argmax(np.abs(g[i]))]
    up = np.sign(g[i])
    fixed = lnr[i] + up * cone[i] + h * S4 / 2                      # on the cone X = -T
    f, F, L = up * math.sqrt(2) * at("center", t), up * math.sqrt(2) * at("center", t, True), -t - fixed
    ends = np.where(np.diff(np.sign(F)) != 0)[0]
    a, b = min(((a + 1, b) for a, b in zip(ends, ends[1:]) if f[b] > f[a]), key=lambda v: abs(L[v[0]] + S4 * f[v[1]] - h / 2))
    return dict(h=h, A=f[b], f=f[a:b + 1], L=L[a:b + 1], F=F[a:b + 1])


S4, TAIL = math.sqrt(3), {}


def tail(F, z):
    """y - 1 of the steady self-similar core of rate F at ln(r/T) = z, and its slope in z, D 4"""
    from scipy.interpolate import RectBivariateSpline
    if not TAIL:
        a, b = np.round(np.arange(1.1, 8, 0.02), 2), np.linspace(-0.6, 4, 231)
        TAIL[0] = RectBivariateSpline(a, b, np.array([rw.phi_tail(2.0, np.full(b.size, v), b) for v in a]))
    F = np.clip(F, 1.1, 7.9)
    return TAIL[0].ev(F, z), TAIL[0].ev(F, z, dy=1)


def ratio(c, z, last=0.7, N=160, rate=1.0, mass=None):
    """left over right side for a center c; the integral runs along ln(r/T) = z from 0.04 to `last` of the rest. Emission at F = 2"""
    share, x = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1]), np.linspace(0.04, last, N)
    L, f, F = (np.interp(x, share, c[u]) for u in "LfF")
    X, T = math.sqrt(2) * (L + z), math.sqrt(2) * f + c["h"] * S4 / math.sqrt(2)
    ok = (X < 0) & (X * X > 1.02 * T * T + 1)
    X, T, F = X[ok], T[ok], F[ok]
    y, y1 = tail(F * rate, np.full(X.size, z))
    E = np.exp(X / math.sqrt(2))
    return flux(4.0, c["h"], X, T, y * E, (y1 + y) * E / math.sqrt(2), mass)[-1] * (1 if MUT == "bare" else between(4.0, core_theta(4.0, 2.0))) / target(4.0, c["h"])


def show(v):
    return f"{abs(v):.3f} at {np.angle(v) / 2 / math.pi:+.3f}"


def both(c, **k):
    return np.mean([ratio(c, z, **k) for z in (0.6, 1.0)])


def rescale(c, h, A):
    """the same shape of the field against the share of the rest, with another half period and size"""
    share, v = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1]), c["L"][0] + S4 * c["A"] - c["h"] / 2
    return dict(h=h, A=A, f=c["f"] * A / c["A"], F=c["F"] * A / c["A"] * c["h"] / h, L=v - S4 * A + h / 2 - h * share)


def sum_rule():
    kw = dict(mass={"mass": 2.0}, rate={"rate": 1.1}).get(MUT, {})
    R = {}
    for k in range(2, 7):
        c = center(k)
        if MUT == "period":
            c = rescale(c, 1.05 * c["h"], c["A"])
        R[k] = both(c, **kw)
        print(f"solution {k}: h {c['h']:.4f}, right side {abs(target(4.0, c['h'])):.2e}, left over right {show(R[k])} of a turn")
    size = [abs(R[k]) for k in (3, 4, 5, 6)]
    a = verdict(max(size) / min(size) < 1.05, f"solutions 3 to 6: one size within {100 * (max(size) / min(size) - 1):.1f} % (bar 5 %)")
    b = verdict(max(abs(np.angle(R[k])) for k in (3, 4, 5, 6)) / 2 / math.pi < 0.06, "its phase lies within 0.06 of a turn of 0")
    return 0 if a and b else 1


def periods():
    from scipy.optimize import fsolve
    C, ok = {k: center(k) for k in range(3, 7)}, True
    own = {k: both(c) for k, c in C.items()}
    for j in (3, 4, 5):
        for name, t in ((f"ratio of {j}", own[j]), ("ratio 1", 1.0)):
            line = []
            for k, c in C.items():
                if k == j and t != 1.0:
                    continue

                def miss(u, j=j, t=t):
                    v = np.log(both(rescale(C[j], *u)) / t)
                    return v.real, v.imag
                u, _, flag, _ = fsolve(miss, (c["h"], c["A"]), full_output=True, xtol=1e-5, epsfcn=1e-6)
                off = 100 * (u[0] / c["h"] - 1)
                ok &= abs(off) < 1 or k == j
                line.append(f"{k}: {u[0]:.3f} ({off:+.1f} %)" + ("" if flag == 1 else " not solved"))
            print(f"shape of {j}, {name}: h of " + "; ".join(line))
    return 0 if verdict(ok, "every half period within 1 %") else 1


def solved_field(directory):
    """the same integral over y - 1 less the exact tails of the last and the next reversal, along curves of fixed depth of a state"""
    paths = dict(rw.STATES) | rw.BLIND | {(4, 3.5): "I1326-s4low-win2/walk/nodes160/3.5.rts"}
    ok, curves = True, (0.3, 0.4, 0.5)
    for key in ((3, 4.0), (4, 4.0), (3, 3.5), (4, 3.5), (3, 5.0), (4, 5.0), (5, 6.0)):
        R = rw.Rest(directory, key, paths[key])
        f, L, F = R.path
        fac = between(R.D, core_theta(R.D, float(np.interp(0.3, (L[0] - L) / (L[0] - L[-1]), F)))) / target(R.D, R.h)
        line = []
        for depth in curves:
            near, t, got = [min(R.nodes, key=lambda v, q=q: abs(v - depth - q)) for q in (-0.02, 0, 0.02)], np.linspace(-2 * np.pi, 4 * np.pi, 6001), []
            for x in near:
                X, T, y, g = R.line(x, t)
                a, b = R.dist(X, T)
                i = (a > 1) & (b > 1) & (X < 0) & (X * X > T * T) & (np.gradient(g) > 0)
                got.append((X[i], T[i], R.left(y[i], a[i], b[i]) * np.exp(math.sqrt(R.n) * X[i] / 2)))
            T = np.linspace(max(g[1].min() for g in got) + 0.05, min(g[1].max() for g in got) - 0.05, 500)
            X, P = (np.array([np.interp(T, g[1], g[i]) for g in got]) for i in (0, 2))
            line.append(flux(R.D, R.h, X[1], T, P[1], (P[2] - P[0]) / (X[2] - X[0]))[-1] * fac)
        good = all(0.5 < abs(v) < 2 and abs(np.angle(v)) < 2 * math.pi * 0.12 for v in line)
        ok &= good
        print(f"solution {key[0]} D {key[1]:g}: " + "; ".join(f"depth {x} {show(v)}" for x, v in zip(curves, line)) + ("" if good else "   MISSED"), flush=True)
    return 0 if verdict(ok, "size within a factor 2 and phase within 0.12 of a turn on every curve") else 1


def steps():
    import mpmath as mp
    ok = True
    for D in (3.5, 4.0, 5.0, 6.0):
        n, s, w0, m2 = pc.patch(D)
        m, th = math.sqrt(m2), math.atanh(s / 3) * (1.1 if MUT == "tail" else 1)
        h = 5.0
        d = n * h / 2
        # 1. the next reversal's tail is one plane wave of Psi
        X, T = -9.0, 2.0
        chi = d - T * math.cosh(w0 / 2) - X * math.sinh(w0 / 2)
        rho, eta = math.sqrt(X * X - T * T), math.atanh(-T / X)
        a, b = -4 * math.exp(-2 * chi + math.sqrt(n) * X / 2), -4 * math.exp(-2 * d + m * rho * math.sinh(eta - th - w0 / 2))
        ok &= verdict(abs(a / b - 1) < 1e-9, f"D {D}: step 1, tail {a:.6e}, plane wave {b:.6e}")
        # 3. the alternating sum has the part -pi/(w0 sin pi lam) (v)^lam / Gamma(1 + lam) for lam = mu + i nu (2q + 1)
        mu = d / w0
        v = 1e-3

        def gap(v):
            """the sum over all whole J of (-1)^J e^(-J d) (e^(-v e^(J w0)) less its Taylor part that diverges): the part that is not smooth"""
            K, out = math.floor(mu) + 1, mp.mpf(0)
            for J in range(-400, 60):
                x = v * mp.exp(J * w0)
                small = x < 0.1
                part = sum((-x)**i / mp.factorial(i) for i in (range(K, K + 30) if small else range(K)))
                out += (-1)**J * mp.exp(-J * d) * (part if small else mp.exp(-x) - part)
            return out
        mp.mp.dps = 50
        series = sum(mp.gamma(-mp.mpc(mu, math.pi * (2 * q + 1) / w0)) * mp.mpf(v)**mp.mpc(mu, math.pi * (2 * q + 1) / w0) for q in range(-6, 6)) / w0 * (1.1 if MUT == "sum" else 1)
        got = gap(mp.mpf(v))
        mp.mp.dps = 15
        ok &= verdict(abs(got / series.real - 1) < 1e-6, f"D {D}: step 3, alternating sum {float(got):.6e}, powers {float(series.real):.6e}")
        # 4. the flux of e^(-lam eta) J_lam over one period
        lam, r = mp.mpc(mu, math.pi / w0), 11.0
        W = mp.besselj(lam, r) * mp.diff(lambda x: mp.besselj(-lam, x), r) - mp.diff(lambda x: mp.besselj(lam, x), r) * mp.besselj(-lam, r)
        want = -2 * mp.sin(mp.pi * lam) / (mp.pi * r) * (1.1 if MUT == "flux" else 1)
        ok &= verdict(abs(W / want - 1) < 1e-8, f"D {D}: step 4, flux of J_lam {complex(W):.6g}, closed form {complex(want):.6g}")
    return 0 if ok else 1



if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sys.exit({"index": index, "power": power, "pair": pair, "sum": sum_rule, "periods": periods, "solved": solved_field, "steps": steps}[args[0]](*args[1:]))
