#!/usr/bin/env python3
"""What sets the length of a rest: the core's wave against the tails of the later reversals (notes/REST_LENGTH.md, #1326).

n = D - 2, s = sqrt(D-1), w0 = 2 arcoth s, h half the period, d = n h/2, m^2 = 2 - n/4, mu = d/w0, nu = pi/w0, lam = mu + i nu. A rest is a wedge of the flat plane
X = sqrt(n) ln r, T = sqrt(2n)|phi| with the boost's fixed point as origin, X = -rho cosh eta, T = rho sinh eta (notes/REST_WAVE.md section 1). Psi = r^(n/2) dy.

    I = C * 8 Theta exp(-2d + lam (theta + w0/2)),   I = integral over a rest of (Psi d_n phi - phi d_n Psi) ds,   phi = exp(lam eta) J_(-lam)(m rho)

Run from the repository's root as `python3 solver/newmath/rest_length.py CMD`. A CMD exits 1 when a bar is missed, and each --mutate= must exit 1.

  steps   [--mutate=tail|sum|flux]     each step of the derivation that is an identity, by numbers
  sum     [--mutate=mass|period|rate]  C at D 4 from the center's field alone, solutions 2 to 6 (solution_harmonics.csv). rate does not exit 1, see the note
  table                                C at D 4, 4.5 and 5 from the tabulated rate (rest_shape.csv), and h of the next solutions from the lowest one. Exits 1: D 5 misses
  periods                              h at D 4 from the relation with shape and C of one solution. Exits 1: the bar of 1 % is missed
  modes                                the next two modes of the same sum. Exits 1: they are not steady-core quantities
  limit                                step of p = mu and rate f from the two relations at D 4, shape of one solution kept, up to long rests
  solved  DIR                          C over the solved leftover field of states, D 3.5 to 6. DIR as in rest_wave.py. Exits 1: D 5 and 6 depend on the curve
  respond DIR [--points=20]            h and A against one push (r/R)^p at the center's reversal, rows `respond` of rest_length.csv. Minutes per state.
                                       With --points another grid, printed only
  next    [--mutate=mass]              the misfit at one solution: size of the tails' part, and the next solution from that one alone. D 6 is not determined
  planted                              the reading of `next` on planted misfits
  index   [--mutate=index]             turns added by one solution with a complex index, a repair that failed. Exits 1
  power   [--mutate=boost]             the growing part as a power of the core's size: states against the geometry of the chain
  pair                                 leading exponents only: the ratio of the two parts is not one number. Exits 1
  readings DIR [--mutate=edge|offset]  OFFSET and EDGE read again from states. DIR holds the data clones, as in rest_gain.py, whose flow_period binary it
                                       needs. A state missing from a clone is kept in /tmp/rest_length_states (--cache=)
  plot    [--check]                    rest_length.svg

--held reads also what was kept unused. Float64, mpmath for the Bessel functions. `solved` and `respond` need the packages of the state readers."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
CSV, FIELDS, TABLES = os.path.join(HERE, "rest_length.csv"), ["table", "D", "solution", "at", "name", "value"], ("sum", "table", "periods", "modes", "limit", "solved", "respond", "next")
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


def save(name, rows):
    if MUT:
        return
    old = [r for r in csv.DictReader(open(CSV)) if r["table"] != name] if os.path.exists(CSV) else []
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(old + [dict(zip(FIELDS, (name,) + tuple(map(str, r)))) for r in rows], key=lambda r: TABLES.index(r["table"])))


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


def target(D, h):
    n, s, w0, _ = pc.patch(D)
    d, th = n * h / 2, math.atanh(s / 3)
    return 8 * between(D, th).real * np.exp(-2 * d + complex(d / w0, math.pi / w0) * (th + w0 / 2))


def flux(D, h, X, T, P, PX, mass=None, q=0):
    """running integral of Psi d_n phi - phi d_n Psi along a curve X(T) on which Psi = P and d_X Psi = PX"""
    import mpmath as mp
    _, _, w0, m2 = pc.patch(D)
    m, lam = math.sqrt(mass or m2), mp.mpc((D - 2) * h / 2 / w0, math.pi * (2 * q + 1) / w0)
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


def tail(F, z, n=2.0):
    """y - 1 of the steady self-similar core of rate F at ln(r/T) = z, and its slope in z, in n = D - 2 dimensions"""
    from scipy.interpolate import RectBivariateSpline
    if n not in TAIL:
        a, b = np.round(np.arange(1.1, 8, 0.02), 2), np.linspace(-0.6, 4, 231)
        TAIL[n] = RectBivariateSpline(a, b, np.array([rw.phi_tail(n, np.full(b.size, v), b) for v in a]))
    F = np.clip(F, 1.1, 7.9)
    return TAIL[n].ev(F, z), TAIL[n].ev(F, z, dy=1)


def ratio(c, z, last=0.7, N=160, rate=1.0, mass=None, D=4.0):
    """left over right side for a center c; the integral runs along ln(r/T) = z from 0.04 to `last` of the rest"""
    n, s = D - 2, math.sqrt(D - 1)
    share, x = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1]), np.linspace(0.04, last, N)
    L, f, F = (np.interp(x, share, c[u]) for u in "LfF")
    X, T = math.sqrt(n) * (L + z), math.sqrt(n) * f + c["h"] * s / math.sqrt(n)
    ok = (X < 0) & (X * X > 1.02 * T * T + 1)
    X, T, F = X[ok], T[ok], F[ok]
    y, y1 = tail(F * rate, np.full(X.size, z), n)
    E = np.exp(X / math.sqrt(n))
    return flux(D, c["h"], X, T, y * E, (y1 + y * n / 2) * E / math.sqrt(n), mass)[-1] / target(D, c["h"])


def show(v):
    return f"{abs(v):.3f} at {np.angle(v) / 2 / math.pi:+.3f}"


def both(c, **k):
    return np.mean([ratio(c, z, **k) for z in (0.6, 1.0)])


def rescale(c, h, A, D=4.0):
    """the same shape of the field against the share of the rest, with another half period and size"""
    s = math.sqrt(D - 1)
    share, v = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1]), c["L"][0] + s * c["A"] - c["h"] / 2
    return dict(h=h, A=A, f=c["f"] * A / c["A"], F=c["F"] * A / c["A"] * c["h"] / h, L=v - s * A + h / 2 - h * share)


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
    turn = np.unwrap([np.angle(R[k]) for k in (3, 4, 5, 6)]) / 2 / math.pi
    b = verdict(np.ptp(turn) < 0.05, f"and one phase within {np.ptp(turn):.3f} of a turn (bar 0.05)")
    save("sum", [("4", k, "", "C", show(v)) for k, v in R.items()])
    return 0 if a and b else 1


def periods():
    from scipy.optimize import fsolve
    C, ok, rows = {k: center(k) for k in range(3, 7)}, True, []
    for j in (3, 4, 5):
        own, line = both(C[j]), []
        for k, c in C.items():
            if k != j:
                u = fsolve(lambda u, j=j, own=own: (lambda v: (v.real, v.imag))(np.log(both(rescale(C[j], *u)) / own)), (c["h"], c["A"]), xtol=1e-5, epsfcn=1e-6)
                off = 100 * (u[0] / c["h"] - 1)
                ok &= abs(off) < 1
                line.append(f"{k}: {u[0]:.3f} ({off:+.2f} %)")
                rows.append(("4", k, j, "h_off_percent", f"{off:+.2f}"))
        print(f"shape and C of {j}: h of " + "; ".join(line), flush=True)
    save("periods", rows)
    return 0 if verdict(ok, "every half period within 1 %") else 1


# the same from the tabulated rate

OFFSET = {(4.0, 4): 1.1825, (4.0, 5): 1.1997, (4.0, 6): 1.2029, (4.5, 4): 0.7894, (4.5, 5): 0.8089, (4.5, 6): 0.8130, (5.0, 4): 0.5488, (5.0, 5): 0.5655,
          (5.0, 6): 0.5740, (5.0, 7): 0.5761}      # ln(time left) on the plane at the start of the rest, + s A - h/2: read at each D (`readings`)
EDGE = {3.5: (1.2419, 1.4225), 4.0: (0.939, 1.0051), 5.0: (0.6892, 0.7164), 6.0: (0.6457, 0.6613)}   # integral of F over the first and last 1/20 over its value there:
# states of solution 4 at D 3.5, 4 and 5 and of solution 5 at D 6 (`readings`); D 4.5 is interpolated in ln


def readings(directory):
    from scipy.interpolate import CubicSpline
    argv, sys.argv = sys.argv, sys.argv[:1]
    import rest_gain as rg
    sys.argv = argv
    low, quiet, fl, fl6 = rg.S4LOW, rg.QUIET, rg.FL, rg.FL6
    place = {(4.0, 4): quiet + "s4_D4_M192.rts", (4.0, 5): fl + "s5_4_G2.txt", (4.0, 6): fl6 + "sol/s6_4_G2.txt",
             (4.5, 4): fl + "w4_4.5.txt", (4.5, 5): fl + "s5_4.5_G2.txt", (4.5, 6): fl6 + "sol/s6_4.5_G2.txt",
             (5.0, 4): "raw2:I1326-flow-mm5/sol/s4_5_G2.txt", (5.0, 5): fl + "s5_5_G2.txt", (5.0, 6): fl6 + "sol/s6_5_G2.txt",
             (5.0, 7): "raw2:I1326-flow7-mm5/sol/s7_5_G2_up.txt"}
    ends = {3.5: (4, low + "M160/3.5.rts"), 4.0: (4, quiet + "s4_D4_M192.rts"), 5.0: (4, rg.LOW4 + "M128/5.rts"), 6.0: (5, "I1326-low5-mm5/two128/6.a.rts")}

    def state(k, D, path):
        full = rg.resolve(directory, path, KW.get("cache", "/tmp/rest_length_states"))
        return rg.FlowRest(full) if full.endswith(".txt") else rw.Rest(directory, (k, D), full)
    ok, width = True, 0.1 if MUT == "edge" else 0.05
    for (D, k), path in place.items():
        R = state(k, D, path)
        f, L, _ = R.path
        v = L[0] + R.s * f[-1] - R.h * (1 if MUT == "offset" else 0.5)
        good = abs(v - OFFSET[D, k]) < 0.003
        ok &= good
        print(f"OFFSET D {D:g}, solution {k}: read {v:.4f}, table {OFFSET[D, k]:.4f}" + ("" if good else "   MISSED"), flush=True)
    for D, (k, path) in ends.items():
        _, L, F = state(k, D, path).path
        rate = CubicSpline((L[0] - L) / (L[0] - L[-1]), F)
        whole = rate.antiderivative()
        e = (whole(width) - whole(0)) / width / rate(width), (whole(1) - whole(1 - width)) / width / rate(1 - width)
        good = max(abs(a - b) for a, b in zip(e, EDGE[D])) < 0.0005
        ok &= good
        print(f"EDGE D {D:g}, solution {k}: read {e[0]:.4f} {e[1]:.4f}, table {EDGE[D][0]:.4f} {EDGE[D][1]:.4f}" + ("" if good else "   MISSED"), flush=True)
    return 0 if verdict(ok, "OFFSET within 0.003 and EDGE within 0.0005 of the states") else 1


def table():
    from scipy.interpolate import CubicSpline, RectBivariateSpline
    from scipy.optimize import fsolve
    shape, low, ok, rows = {}, {}, True, []
    for r in csv.DictReader(open(os.path.join(HERE, "rest_shape.csv"))):
        shape.setdefault((float(r["D"]), int(r["solution"])), []).append((float(r["share"]), float(r["rate"])))
    for r in csv.DictReader(open(os.path.join(HERE, "rest_least.csv"))):
        low[float(r["D"]), int(r["solution"])] = float(r["half_period"]), float(r["mean_rate"])
    for D, ks in ((4.0, (4, 5, 6)), (4.5, (4, 5, 6)), (5.0, (4, 5, 6, 7))):
        n, s, _, _ = pc.patch(D)
        a, b = np.round(np.arange(1.1, 8, 0.02), 2), np.linspace(-0.6, 4, 231)
        tails, x, got = RectBivariateSpline(a, b, np.array([rw.phi_tail(n, np.full(b.size, v), b) for v in a])), np.linspace(0.05, 0.7, 160), {}

        def both_(h, A, g, G, v, n=n, s=s, D=D, tails=tails, x=x):
            f, F, L, out = A * g, np.clip(A * G / h, 1.1, 7.9), v - s * A + h / 2 - h * x, []
            for z in (0.6, 1.0):
                X, T = math.sqrt(n) * (L + z), math.sqrt(n) * f + h * math.sqrt(n) / 2 * s
                i = (X < 0) & (X * X > 1.02 * T * T + 1)
                E = np.exp(math.sqrt(n) * X[i] / 2)
                y, y1 = tails.ev(F[i], z), tails.ev(F[i], z, dy=1)
                out.append(flux(D, h, X[i], T[i], y * E, (y1 / math.sqrt(n) + y * math.sqrt(n) / 2) * E)[-1] / target(D, h))
            return np.mean(out)
        for k in ks:
            share, F = np.array(shape[D, k]).T
            h, mean = low[D, k]
            A, spline = h * mean / 2, CubicSpline(share, F)
            whole = spline.antiderivative()
            e = [h * 0.05 * F[i] * math.exp(np.interp(D, sorted(EDGE), [math.log(EDGE[q][i]) for q in sorted(EDGE)])) for i in (0, -1)]
            start = (2 * A - h * (whole(0.95) - whole(0.05))) / sum(e) * e[0] - A      # the two ends, scaled together so that the field runs from -A to A
            got[k] = h, A, (start + h * (whole(x) - whole(0.05))) / A, spline(x) * h / A
        C = {k: both_(*got[k], OFFSET[D, k]) for k in ks}
        size, turn = [abs(v) for v in C.values()], np.unwrap([np.angle(v) for v in C.values()]) / 2 / math.pi
        good = max(size) / min(size) < 1.05 and np.ptp(turn) < 0.05
        ok &= good
        j = ks[0]
        line = []
        for k in ks[1:]:
            u = fsolve(lambda u: (lambda q: (q.real, q.imag))(np.log(both_(u[0], u[1], *got[j][2:], OFFSET[D, j]) / C[j])), got[k][:2], xtol=1e-5, epsfcn=1e-6)  # noqa: B023
            line.append(f"{k} {100 * (u[0] / got[k][0] - 1):+.2f} %")
            rows.append((f"{D:g}", k, j, "h_off_percent", f"{100 * (u[0] / got[k][0] - 1):+.2f}"))
        rows += [(f"{D:g}", k, "", "C", show(v)) for k, v in C.items()]
        print(f"D {D:g}: C of " + "; ".join(f"{k} {show(v)}" for k, v in C.items()) + f". h from the shape and C of {j}: " + ", ".join(line) + ("" if good else "   MISSED"), flush=True)
    save("table", rows)
    return 0 if verdict(ok, "one C at each D, within 5 % and 0.05 of a turn") else 1


def modes():
    import mpmath as mp
    ok, rows, w0, m = True, [], 2 * math.atanh(1 / S4), math.sqrt(1.5)
    for q in (0, 1, 2):
        for k in (3, 4, 5, 6):
            c, line = center(k), []
            for last in (0.5, 0.7):
                share, x = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1]), np.linspace(0.04, last, 300)
                L, f, F = (np.interp(x, share, c[u]) for u in "LfF")
                X, T = math.sqrt(2) * (L + 0.6), math.sqrt(2) * f + c["h"] * S4 / math.sqrt(2)
                y, y1 = tail(F, np.full(x.size, 0.6))
                E = np.exp(X / math.sqrt(2))
                right = 8 * between(4.0, w0 / 2).real * np.exp(-2 * c["h"]) * complex(mp.exp(mp.mpc(c["h"], math.pi * (2 * q + 1))))
                line.append(flux(4.0, c["h"], X, T, y * E, (y1 + y) * E / math.sqrt(2), q=q)[-1] / right)
            ok &= 0.5 < abs(line[1]) < 2
            rows.append(("4", k, q, "C_to_half_and_0.7", f"{abs(line[0]):.3g} {abs(line[1]):.3g}"))
            print(f"mode {q}, solution {k}: to 0.5 of the rest {abs(line[0]):.3g} at {np.angle(line[0]) / 2 / math.pi:+.3f}, to 0.7 {abs(line[1]):.3g} at {np.angle(line[1]) / 2 / math.pi:+.3f}")
    save("modes", rows)
    return 0 if verdict(ok, "every mode of the steady core is of the size of its right side") else 1


def solved_field(directory):
    """the same integral over y - 1 less the exact tails of the last and the next reversal, along curves of fixed depth of a state"""
    paths = dict(rw.STATES) | rw.BLIND | {(4, 3.5): "I1326-s4low-win2/walk/nodes160/3.5.rts"}
    ok, curves, rows = True, (0.3, 0.4, 0.5), []
    for key in ((3, 4.0), (4, 4.0), (3, 3.5), (4, 3.5), (3, 5.0), (4, 5.0), (5, 6.0)):
        R = rw.Rest(directory, key, paths[key])
        fac = 1 / target(R.D, R.h)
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
        good = max(map(abs, line)) / min(map(abs, line)) < 1.5 and np.ptp(np.unwrap([np.angle(v) for v in line])) < 2 * math.pi * 0.1
        ok &= good
        rows += [(f"{key[1]:g}", key[0], x, "C", show(v)) for x, v in zip(curves, line)]
        print(f"solution {key[0]} D {key[1]:g}: " + "; ".join(f"depth {x} {show(v)}" for x, v in zip(curves, line)) + ("" if good else "   MISSED"), flush=True)
    save("solved", rows)
    return 0 if verdict(ok, "C does not depend on the curve: within a factor 1.5 and 0.1 of a turn") else 1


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
            for J in range(-400, 160):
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



def limit():
    """the next solution from the two relations with the shape of one solution kept, at its own h and scaled to longer rests: step of p = mu and the rate f"""
    w0, rows = 2 * math.atanh(1 / S4), []
    for k in (4, 5, 6):
        c = center(k)
        line = []
        for times in (1, 2, 4):
            h, A = c["h"] * times, c["A"] * times
            f = 2 * A / h
            for _ in range(6):                                 # on the ray A = f h/2 that the two relations keep
                e = 1e-3
                v = {(i, j): np.log(both(rescale(c, h + i * e, f * h / 2 + j * e))) for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1))}
                gh, gA = (v[1, 0] - v[-1, 0]) / 2 / e, (v[0, 1] - v[0, -1]) / 2 / e
                new = -2 * gh.real / gA.real
                if times == 1 or abs(new - f) < 1e-3:
                    break
                f = new
            step = 2 * math.pi / abs(gh.imag + gA.imag * new / 2)
            line.append(f"h {h:.1f}: step of p {step / w0:.3f}, rate {new:.3f}")
            rows.append(("4", k, f"{h:.2f}", "step_p_rate", f"{step / w0:.4f} {new:.4f}"))
        print(f"shape of solution {k}: " + "; ".join(line), flush=True)
    save("limit", rows)
    return 0


# the misfit at one solution

SHARP = [4, 6, 8, 11, 15, 20, 27, 36, 48, 64, 85, 113, 150, 200]
AT = ((2, 4.0, 14), (3, 4.0, 20), (3, 5.0, 20), (3, 6.0, 20))


def respond(directory):
    """dh and dA per unit of a push mu (r/R)^p of H at the center's reversal, for a field that closes after half a period; and the time on the light cone from the
    ray of the center's reversal to the middle (chi = 0) of the next reversal"""
    import center_flip as cf
    from center_flow import flow
    from scipy.interpolate import CubicSpline
    rows = []
    for k, D, S in AT:
        o = cf.solution(directory, (k, D), pieces=max(8, 6 * k - 6))
        p = cf.Pushed(o, S, N=int(KW.get("points", 24)), rtol=1e-10)
        last = 0.0
        for turn in range(4):                       # Newton's method for the pieces and h, without a push
            A, b, T, dh = p.matrix()
            A[:T, T], A[T, T] = dh[:T], 0
            left = abs(b[:T]).max()
            if turn == 3:
                break
            x, at = np.linalg.solve(A, b), 0
            for j, H in enumerate(p.H):
                p.H[j] = H + x[at:at + len(H)]
                at += len(H)
            p.h, last = p.h + x[T], x[T]
            print(f"   misfit {left:.1e}, step in h {x[T]:+.1e}", flush=True)
        R, X = np.zeros((T + 1, len(SHARP))), p.f[0].g.X
        for i, q in enumerate(SHARP):
            R[:p.f[0].M, i] = X**q
        x = np.linalg.solve(A, R)
        sign, size = np.sign(p.H[0][0]), abs(p.H[0][0]) * math.sqrt(2)
        t, g = [], []
        for j, f in enumerate(p.f):
            for i in range(4):
                H = f.evolve(p.H[j], p.h / S * i / 4, 1e-9)[0] if i else p.H[j]
                t.append((j + i / 4) * p.h / S)
                g.append(-math.sqrt(2) * (f.g.P[-1] @ f.rhs(H)))
        t, g = np.array(t), np.array(g)
        u = np.linspace(0, 1.6 * p.h, 20001)
        v = CubicSpline(np.r_[t, t + p.h, t + 2 * p.h], np.r_[g, -g, g])(u) * np.sign(g[0])
        wait = u[np.argmax((v < 1 / math.sqrt(D - 1)) & (u > 0.05 * p.h))]
        rows += [(f"{D:g}", k, "", "h_A_wait_laststep", f"{p.h:.9f} {size:.9f} {wait:.5f} {last:.1e}")] + [(f"{D:g}", k, q, "dh_dA", f"{a:.6e} {b:.6e}") for q, a, b in zip(SHARP, x[T], x[0] * sign * math.sqrt(2))]
        print(f"solution {k} D {D:g}: h {p.h:.6f}, A {size:.6f}, misfit {left:.1e}, wait {wait:.4f}", flush=True)
    if "points" in KW:
        print("\n".join(" ".join(map(str, r)) for r in rows))
        return 0
    save("respond", rows)
    return 0


def read_misfit(D, h, p, Kh, KA):
    """c_h and c_A of the misfit c = sum mu_i p_i^(lam-1), from K = Re[kappa g(p)], g = p^(lam-1) (1 + a/p + b/p^2) the same for h and A; and the fit's rms"""
    from scipy.optimize import least_squares
    n, _, w0, _ = pc.patch(D)
    N, nu, i = n * h / 2 / w0, math.pi / w0, (p >= 11) & (p <= 90)
    p, Y = p[i], (np.stack([Kh, KA])[:, i] / p[i]**(N - 1)).T

    def parts(x):
        g = p**(1j * nu) * (1 + 10 * complex(x[0], x[1]) / p + 100 * complex(x[2], x[3]) / p**2)
        M = np.stack([g.real, -g.imag], 1)
        c = np.linalg.lstsq(M, Y, rcond=None)[0]
        return c, ((M @ c - Y) / np.abs(Y).max(0)).ravel()
    best = min((least_squares(lambda x: parts(x)[1], np.random.default_rng(j).normal(0, 0.5, 4)) for j in range(12)), key=lambda o: o.cost)
    c, off = parts(best.x)
    kh, kA = c[0] + 1j * c[1]
    return 1j / kA * (-1 / (kh * 1j / kA).real), 1j / kh * (-1 / (kA * 1j / kh).real), math.sqrt(np.mean(off**2))


def parts_ratio(D, h, A, mass=None):
    """ln of the core's part over the tails' part, leading order, up to a constant: the core's field turns over at the rapidity artanh(d/x), x = sqrt(b^2 + d^2)"""
    import mpmath as mp
    n, s, w0, m2 = pc.patch(D)
    d, nu, mu, z = n * h / 2, math.pi / w0, n * h / 2 / w0, math.sqrt(mass or m2) * chain.distance(A, 2 * h, D)
    x = math.hypot(z / math.sqrt(mass or m2), d)
    a = pc.argument(mu, z)
    for t in np.linspace(0, nu, 13)[1:]:
        v = float(mp.arg(mp.hankel1(mp.mpc(mu, -t), z)))
        a = v + 2 * math.pi * round((a - v) / 2 / math.pi)
    e = math.atanh(d / x) - math.atanh(s / 3)
    return complex(float(mp.log(abs(mp.hankel2(mp.mpc(mu, nu), z)))) + mu * e - s * x / 2 + 1.5 * d + math.log(z), nu * e - math.pi * mu - a)


def slopes(D, h, A, mass=None, e=1e-3):
    g = lambda u, v: parts_ratio(D, u, v, mass)  # noqa: E731
    return (g(h + e, A) - g(h - e, A)) / 2 / e, (g(h, A + e) - g(h, A - e)) / 2 / e


def tails_size(D, h, wait, mass=None):
    """size of the tails' part of c = sum mu_i p_i^(lam-1), closed form"""
    n, s, w0, m2 = pc.patch(D)
    d, th = n * h / 2, math.atanh(s / 3)
    ray = 2 * d - 2 * (n * wait + math.log(2)) / (s + 1)              # T - X of the ray where the push stands on the light cone
    return 4 * between(D, th).real / math.sqrt(2) / n**2 * math.exp(-2 * d + (s + 1) * ray / 4 + d / w0 * math.log(math.sqrt(mass or m2) * n * math.exp(th) / (s - 1)))


def following(D, h, A, ch, cA, mass=None):
    """the next zero of c = P (1 - e^G), where the phase of G has the slopes of the closed form and c_h/c_A gives those of its size"""
    Gh, GA = slopes(D, h, A, mass)
    r, bh, bA = ch / cA, -Gh.imag, -GA.imag
    aA = (bh - r.real * bA) / r.imag
    ah = r.real * aA - r.imag * bA
    return (*np.linalg.solve([[ah, aA], [bh, bA]], [0, 2 * math.pi]), abs(cA / complex(aA, bA)))


def next_one():
    rows, data, ok, S = [], {}, True, solved()
    for r in csv.DictReader(open(CSV)):
        if r["table"] == "respond":
            data.setdefault((float(r["D"]), int(r["solution"])), []).append((r["at"], r["value"].split()))
    mass = 2.0 if MUT == "mass" else None
    for (D, k), v in data.items():
        h, A, wait, last = map(float, v[0][1])
        if abs(last) > 1e-4:
            print(f"D {D:g}, from solution {k}: not determined in double precision, Newton's method still moves h by {last:.1e}")
            continue
        p, Kh, KA = np.array([(float(a), float(b[0]), float(b[1])) for a, b in v[1:]]).T
        ch, cA, rms = read_misfit(D, h, p, Kh, KA)
        dh, dA, _ = following(D, h, A, ch, cA, mass)
        Gh, GA = slopes(D, h, A, mass)
        size = abs(cA / GA) / tails_size(D, h, wait, mass)
        want = S[D, k + 1][0] - h, S[D, k + 1][1] - A
        good = 0.7 < size < 1.3 and abs(dh / want[0] - 1) < 0.05 and abs(dA / dh / (want[1] / want[0]) - 1) < 0.1
        ok &= good or k == 2
        rows.append((f"{D:g}", k, "", "size_step_h_rate", f"{size:.3f} {dh:.4f} {2 * dA / dh:.4f}"))
        print(f"D {D:g}, from solution {k} alone (fit {rms:.1e}): c_h/c_A {ch / cA:.3f}, closed form {Gh / GA:.3f}; size over closed form {size:.3f}; step of h to {k + 1}"
              f" {dh:.4f}, solved {want[0]:.4f} ({100 * (dh / want[0] - 1):+.1f} %); rate {2 * dA / dh:.3f}, solved {2 * want[1] / want[0]:.3f}" + ("" if good else "   over the bar" + (", shown only" if k == 2 else "")))
    save("next", rows)
    return 0 if verdict(ok, "from solution 3: size within 30 %, step of h within 5 %, rate within 10 %") else 1


def planted():
    rng, worst, p = np.random.default_rng(1), 0.0, np.array(SHARP, float)
    for D, h, A, aA in ((4.0, 5.6, 5.8, 1.9), (5.0, 5.5, 4.7, 1.8), (3.5, 6.6, 8.1, 2.1)):
        n, _, w0, _ = pc.patch(D)
        Gh, GA = slopes(D, h, A)
        f = (1.95, 1.6, 2.2)[(4.0, 5.0, 3.5).index(D)]
        gh, gA = complex(-aA * f / 2, -Gh.imag), complex(aA, -GA.imag)
        ch, cA = 2.5 * np.exp(0.7j) * gh, 2.5 * np.exp(0.7j) * gA
        g = p**complex(n * h / 2 / w0 - 1, math.pi / w0) * (1 + complex(1.5, -2) / p + complex(-6, 4) / p**2)
        K = np.array([np.linalg.solve([[ch.real, cA.real], [ch.imag, cA.imag]], [-v.real, -v.imag]) for v in g]).T * (1 + 2e-3 * rng.normal(size=(2, p.size)))
        a, b, rms = read_misfit(D, h, p, *K)
        dh, dA, size = following(D, h, A, a, b)
        step = 2 * math.pi / (gh.imag + gA.imag * f / 2)
        worst = max(worst, abs(size / 2.5 - 1), abs(2 * dA / dh / f - 1), abs(dh / step - 1))
        print(f"D {D:g}: planted size 2.5, rate {f}, step {step:.3f}; read {size:.3f}, {2 * dA / dh:.3f}, {dh:.3f} (fit {rms:.1e})")
    return 0 if verdict(worst < 0.03, f"planted misfits come back within {100 * worst:.1f} % (bar 3 %)") else 1


def plot():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
    import data_graphs as G
    import solution_colors as colors
    ramp = colors.ramp(range(1, 12))
    ramp = ramp if isinstance(ramp, dict) else dict(zip(range(1, 12), ramp))
    hue = {k: v if isinstance(v, str) else v[0] for k, v in ramp.items()}
    C = {int(r["solution"]): float(r["value"].split()[0]) for r in csv.DictReader(open(CSV)) if r["table"] == "sum"}
    H = {k: center(k)["h"] for k in C}
    svg = G.Svg(760)
    top = G.caption(svg, 16, 26, "The wave that the center sends out cancels the tails of all later reversals",
                    "Four dimensions, solutions 2 to 6. Up: the size of each. Both must be equal for a field that is smooth on the light cone.") + 34
    x0, w, tall = 92, 430, 330
    X, Y = lambda h: x0 + w * (h - 3) / 9, lambda v: top + tall * (0 - math.log10(v)) / 4.2
    for e, name in ((0, "1"), (-1, "1/10"), (-2, "1/100"), (-3, "1/1,000"), (-4, "1/10,000")):
        svg.line(x0, Y(10**e), x0 + w, Y(10**e), G.GRID, 1)
        svg.text(x0 - 8, Y(10**e) + 4, name, size=13, anchor="end")
    for h in range(4, 13, 2):
        svg.text(X(h), top + tall + 20, str(h), size=13, anchor="middle")
    svg.line(x0, top + tall, x0 + w, top + tall, G.INK_SOFT, 1)
    svg.text(x0 + w / 2, top + tall + 44, "half period, the length of a rest", size=14, fill=G.INK, anchor="middle")
    line = " ".join(f"{X(h):.1f},{Y(abs(target(4.0, h))):.1f}" for h in np.linspace(3.1, 12, 60))
    svg.add(f'<polyline fill="none" stroke="{G.INK_SOFT}" stroke-width="2.5" points="{line}"/>')
    for k in sorted(C):
        x, y = X(H[k]), Y(C[k] * abs(target(4.0, H[k])))
        svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="8" fill="{hue[k]}" stroke="{G.SURFACE}" stroke-width="1.5"/>')
        svg.text(x + 13, y - 8, str(k), size=17, fill=hue[k])
    for i, (v, c) in enumerate((("line: the tails of all later", G.INK), ("reversals, in closed form", G.INK_SOFT), ("", G.INK), ("dots: the center's wave,", G.INK), ("from its own field, one", G.INK_SOFT),
                                ("color for each solution", G.INK_SOFT), ("", G.INK), ("dots over line: 0.99 to 0.95", G.INK), ("while both fall 1,600 times", G.INK_SOFT))):
        svg.text(x0 + w + 20, top + 30 + 22 * i, v, size=14, fill=c)
    low = G.footnote(svg, ["rest_length.csv, table sum; notes/REST_LENGTH.md section 2"], None, ["sizes only. The directions differ by a quarter of a turn that is not derived"], top + tall + 74)
    out = svg.finish(low)
    path = os.path.join(HERE, "rest_length.svg")
    if "check" in KW:
        return 0 if verdict(open(path, encoding="utf-8").read() == out, "the picture is that of the table") else 1
    open(path, "w", encoding="utf-8").write(out)
    return 0


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sys.exit({"index": index, "power": power, "pair": pair, "sum": sum_rule, "periods": periods, "solved": solved_field, "steps": steps, "table": table, "modes": modes, "limit": limit,
              "respond": respond, "next": next_one, "planted": planted, "readings": readings, "plot": plot}[args[0]](*args[1:]))
