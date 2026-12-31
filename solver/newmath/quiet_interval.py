#!/usr/bin/env python3
"""quiet_interval.py: the reversals of the scalar in solutions 2, 3 and 4 at low D, and the quiet interval after them
(#1326; notes/QUIET_INTERVAL.md).

At the center u = ln T, T the proper time left there, and F = dphi/du; on the past light cone of the singularity u = ln r,
r the areal radius, and G = dphi/du.  phi has this repository's normalization Ric = 2n dphi dphi, so the static
scale-invariant solution has |G| = 1/sqrt 2.

    RT state (rtshoot, notes/RT_FORMULATION.md):
        center   N = e^(-zeta(t, 0)),  dln N/dt = -(mu + d3/2),  T = int_t^inf N dt,  F = -(d4 / (2 sqrt 2)) T / N.
        cone     ln r = -zeta - ln rho at xi = 1,  dzeta/dt = mu - omega3^-,  rho = mu + (w - omega2^+ - omega2^-)/2,
                 dphi/dt = -omega4^- / sqrt 2.
    polar state (hp):
        center   dtau_proper = c0 e^(-tau) dtau,  dphi/dtau_proper = e^tau p1,  so F = -Q p1,
                 Q = e^tau int_tau^inf c0 e^(-tau') dtau'.
        cone     x = 1 (c = 1, r = e^(-tau)):  G = m(tau, 1), the horizon datum m_h.

F and G have period Delta in u and change sign after Delta/2.  The overall sign of phi and the origin of u are free.

    quiet_interval.py clock RT.rts HP.npz [--out=CSV] [--mutate=sign|norm|rho]
        F(ln T) and G(ln r) of one solution from the two programs; exit 1 if either differs by more than 1e-6.
        sign: the oscillating part of dln N/dt with the opposite sign (the mean, and so Delta, unchanged).
        norm: F without the sqrt 2 between the RT scalar and this repository's.  rho: ln r = -zeta on the cone, without
        the ln rho term.  sign and norm mutate F only, rho mutates G only.
    quiet_interval.py overlay S1.rts S2.rts S3.rts S4.rts [--out=CSV] [--mutate=max|swap]
        solutions 1 to 4 at one D, F and G each aligned at its zero (dphi/du = 0, rising in u).  At the center and on the
        cone: the largest difference of neighbors over -1.5 <= u - u0 <= 1.5 must fall from (2, 3) to (3, 4) by a factor 2
        or more; exit 1 if it does not at either place.
        max: align at the largest value instead of the zero.  swap: exchange solutions 2 and 4.
    quiet_interval.py quiet S2.rts S3.rts S4.rts [--out=CSV] [--mutate=value|gamma]
        the interval between two reversals, over one half period.  On the cone, delta = |G| - 1/sqrt 2.
        Checks (exit 1 if one fails): the least |delta| falls from solution 2 to 3 to 4 and is below 1e-3 at 4; Delta/2
        minus the length with |delta| < 0.05 is the same for the three to 0.05; a planted
        static mode r^gamma, gamma^2 + n gamma + 2 n = 0, satisfies delta'' + n delta' + 2 n delta = 0 to 1e-3 of the sum
        of the three sizes, through the same differences as the data.  Reported, not checked: that ratio for the data, the
        local rates d ln|delta|/dtau (tau = -ln r) after one reversal and before the next, and F at the center.
        value: compare |G| with 1/2 instead.  gamma: the operator with n + 1 (the planted mode must then fail).
    quiet_interval.py plot [--check] [--mutate=move]
        quiet_interval.svg from quiet_interval.csv.  --check compares with the file on disk; move changes one value first.

The commands that write quiet_interval.csv and quiet_interval.svg (from the repository root; RAW and RAW2 = the raw-data
repositories choptuik-large-d-raw and choptuik-large-d-raw2, Q = RAW2/I1326-quiet-mm5):
    quiet_interval.py clock RAW/I1328-modes-dh170/got/d4_M48.rts \\
        RAW/T45-win/hp/data/lowD_states/d4hm15_D4.0000_M192.npz --out=solver/newmath/quiet_interval.csv
    quiet_interval.py overlay Q/s1_D4_M48.rts Q/s2_D4_M96.rts Q/s3_D4_M96.rts Q/s4_D4_M128.rts \\
        --out=solver/newmath/quiet_interval.csv
    quiet_interval.py quiet Q/s2_D4_M96.rts Q/s3_D4_M96.rts Q/s4_D4_M128.rts --out=solver/newmath/quiet_interval.csv
    quiet_interval.py plot
Float64 only; no 80-bit longdouble.  Needs numpy.
"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "rt"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
TABLE = os.path.join(HERE, "quiet_interval.csv")
SVG = os.path.join(HERE, "quiet_interval.svg")

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
MUT = kw.get("mutate")
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
NQ = 4096
WINDOW = 1.5
STATIC = 1 / np.sqrt(2.0)


def trig(f, x, period, anti=False):
    """values at x of the trigonometric interpolant of f, given on len(f) uniform points of one period (anti: f(x + period) = -f)"""
    M = len(f)
    tg = 2 * np.pi * np.arange(M) / M
    G = np.fft.fft(f * np.exp(-0.5j * tg) if anti else f.astype(complex)) / M
    k = np.fft.fftfreq(M, 1.0 / M) + (0.5 if anti else 0.0)
    if M % 2 == 0 and not anti:
        G[M // 2] = 0.0
    return (np.exp(2j * np.pi * np.outer(x / period, k)) @ G).real


def antiderivative(f):
    """zero-mean antiderivative of f - mean(f), f on uniform points of [0, 2 pi)"""
    M = len(f)
    k = np.fft.fftfreq(M, 1.0 / M)
    A = np.fft.fft(f - f.mean()) / M
    A[1:] /= 1j * k[1:]
    A[0] = 0.0
    if M % 2 == 0:
        A[M // 2] = 0.0
    return (np.fft.ifft(A) * M).real


class Curve:
    """an antiperiodic quantity V against a log u that falls along a parameter s: on NQ uniform points of one half period
    [0, L) of s, V(s + L) = -V(s), u(s + L) = u(s) - Delta/2, w = -du/ds > 0"""

    def __init__(c, V, u, w, L, Delta):
        assert w.min() > 0
        c.V, c.u, c.w, c.L, c.Delta = V, u, w, L, Delta
        c.s = L * np.arange(len(V)) / len(V)
        c.flat = u + Delta / 2 * c.s / L                    # the periodic part of u

    def harmonics(c, k):
        """(1/Delta) int_Delta V e^(-2 pi i k u / Delta) du"""
        V = np.concatenate([c.V, -c.V])
        u = np.concatenate([c.u, c.u - c.Delta / 2])
        w = np.tile(c.w, 2)
        return np.exp(-2j * np.pi * np.outer(k, u) / c.Delta) @ (V * w) * (c.L / len(c.V)) / c.Delta

    def at(c, x):
        """V at u = x, from the trigonometric interpolants (Newton for the parameter)"""
        h = c.Delta / 2
        n = np.ceil((c.u[0] - x) / h) - 1                   # half periods after s = 0
        y = x + n * h
        y = np.where(y > c.u[0], y - h, y)
        n = np.round((y - x) / h)
        uu = np.concatenate([c.u + h, c.u, c.u - h])
        ss = np.concatenate([c.s - c.L, c.s, c.s + c.L])
        s = np.interp(-y, -uu, ss)
        for _ in range(3):
            us = trig(c.flat, s, c.L) - h * s / c.L
            s = s + (us - y) / trig(c.w, s, c.L)
        assert np.abs(trig(c.flat, s, c.L) - h * s / c.L - y).max() < 1e-9
        return trig(c.V, s, c.L, anti=True) * (-1.0) ** n

    def zero_up(c):
        """a u where V = 0 and rises with u; there is one per period"""
        V = np.concatenate([c.V, -c.V])
        u = np.concatenate([c.u, c.u - c.Delta / 2])
        i = np.where((V > 0) & (np.roll(V, -1) <= 0))[0]    # falls along s, so rises along u
        assert len(i) == 1, f"{len(i)} rising zeros in a period"
        i = i[0]
        lo, hi = u[i], u[i + 1] if i + 1 < len(u) else u[0] - c.Delta
        for _ in range(50):
            mid = (lo + hi) / 2
            if c.at(np.array([mid]))[0] > 0:
                lo = mid
            else:
                hi = mid
        return lo

    def largest(c):
        """a u where V is largest"""
        V = np.concatenate([c.V, -c.V])
        u = np.concatenate([c.u, c.u - c.Delta / 2])
        return u[V.argmax()]


def center_rt(st, mutate=None):
    """F = dphi/dln T at the center of an RT state, against t"""
    a = st["Delta"] / (4 * np.pi)
    t = 2 * np.pi * np.arange(NQ) / NQ
    d3 = st["f"]["d3"][0.0]
    sg = 0.5 if mutate == "sign" else -0.5
    p = np.exp(sg * trig(antiderivative(d3), t, 2 * np.pi))     # N = e^(-a t) p
    k = np.fft.fftfreq(NQ, 1.0 / NQ)
    q = np.fft.ifft(np.fft.fft(p) / (a - 1j * k)).real          # T = e^(-a t) q
    norm = 2.0 if mutate == "norm" else 2 * np.sqrt(2.0)
    F = -(trig(st["f"]["d4"][0.0], t, 2 * np.pi, anti=True) / norm) * q / p
    return Curve(F, -a * t + np.log(q), p / q, 2 * np.pi, st["Delta"])


def cone_rt(st, mutate=None):
    """G = dphi/dln r on the past light cone of an RT state, against t"""
    t = 2 * np.pi * np.arange(NQ) / NQ
    mu, Delta = st["mu"], st["Delta"]
    per = lambda f: trig(f, t, 2 * np.pi)
    rho = mu + (per(st["w1"]) - per(st["p"] + st["m"])) / 2
    k = np.fft.fftfreq(NQ, 1.0 / NQ)
    lnrho = np.zeros(NQ) if mutate == "rho" else np.log(rho)
    w = mu - per(st["o3m"]) + np.fft.ifft(1j * k * np.fft.fft(lnrho)).real          # -dln r/dt
    assert abs(w.mean() - Delta / (4 * np.pi)) < 1e-9, (w.mean(), Delta / (4 * np.pi))
    u = -w.mean() * t - antiderivative(w)
    G = trig(st["o4m"], t, 2 * np.pi, anti=True) / np.sqrt(2.0) / w
    return Curve(G, u, w, 2 * np.pi, Delta)


def load_polar(path):
    z = np.load(path, allow_pickle=True)
    meta = json.loads(str(z["meta"]))
    M = meta["M"]
    v = z["zh"] + z["zl"]
    return dict(M=M, D=meta["D"], p1=v[:M], c0=v[M:2 * M], mh=v[-2 * M - 1:-M - 1], Delta=float(v[-1]))


def center_polar(st):
    """F at the center of a polar state, against tau on [0, Delta/2) (p1 odd, c0 even)"""
    Delta = st["Delta"]
    half = Delta / 2 * np.arange(NQ) / NQ
    c0 = trig(st["c0"], half, Delta / 2)
    M = len(st["c0"])
    k = np.fft.fftfreq(M, 1.0 / M)
    C = np.fft.fft(st["c0"]) / M
    C[M // 2] = 0.0
    om = 2 * np.pi / (Delta / 2)
    Q = (np.exp(1j * om * np.outer(half, k)) @ (C / (1 - 1j * om * k))).real
    F = -Q * trig(st["p1"], half, Delta / 2, anti=True)
    return Curve(F, -half + np.log(Q), c0 / Q, Delta / 2, Delta)


def cone_polar(st):
    """G = m(tau, 1) against tau on [0, Delta/2)"""
    Delta = st["Delta"]
    half = Delta / 2 * np.arange(NQ) / NQ
    return Curve(trig(st["mh"], half, Delta / 2, anti=True), -half, np.ones(NQ), Delta / 2, Delta)


def aligned(curve, kmax):
    """harmonics -kmax..kmax with the origin of u chosen so that the first one is real and positive"""
    k = np.arange(-kmax, kmax + 1)
    G = curve.harmonics(k)
    return k, G * np.exp(-1j * k * np.angle(G[kmax + 1]))


def clock(rt_path, hp_path, out=None, mutate=None):
    from rt_limit import load_state
    rt, hp = load_state(rt_path), load_polar(hp_path)
    assert rt["D"] == hp["D"], (rt["D"], hp["D"])
    kmax = 4 * min(rt["M"], 48)
    D, ok, rows = rt["D"], True, []
    print(f"D {D}: Delta RT {rt['Delta']:.14f}, polar {hp['Delta']:.14f}, difference {abs(rt['Delta'] - hp['Delta']):.1e}")
    u = np.linspace(0, 1, 2000, endpoint=False)
    for name, a, b in (("F", center_rt(rt, mutate), center_polar(hp)), ("G", cone_rt(rt, mutate), cone_polar(hp))):
        k, Gr = aligned(a, kmax)
        _, Gh = aligned(b, kmax)
        E = np.exp(2j * np.pi * np.outer(u, k))
        Vr, Vh = (E @ Gr).real, (E @ Gh).real
        diff = np.abs(Vr - Vh).max()
        good = diff <= 1e-6
        ok &= good
        print(f"{'PASS' if good else 'FAIL'} clock {name}: max |RT - polar| = {diff:.2e} (bar 1e-6), "
              f"max |{name}| RT {np.abs(Vr).max():.10f}, polar {np.abs(Vh).max():.10f}"
              + (f"  [mutate={mutate}]" if mutate else ""))
        rows += [("clock", 1, D, f"max_{name}_rt", np.abs(Vr).max()), ("clock", 1, D, f"max_{name}_polar", np.abs(Vh).max()),
                 ("clock", 1, D, f"max_diff_{name}", diff)]
        for j in (1, 3, 5, 7):
            rows += [("clock", 1, D, f"abs_{name}{j}_rt", abs(Gr[kmax + j])), ("clock", 1, D, f"abs_{name}{j}_polar", abs(Gh[kmax + j]))]
    rows += [("clock", 1, D, "Delta_rt", rt["Delta"]), ("clock", 1, D, "Delta_polar", hp["Delta"])]
    if out and not mutate:
        write(out, rows)
    return 0 if ok else 1


def overlay(paths, out=None, mutate=None):
    from rt_limit import load_state
    st = [load_state(p) for p in paths]
    D = st[0]["D"]
    assert all(s["D"] == D for s in st), [s["D"] for s in st]
    order = (1, 4, 3, 2) if mutate == "swap" else (1, 2, 3, 4)
    rows, ok = [], True
    x = np.linspace(-WINDOW, WINDOW, 1201)
    fine = np.linspace(-0.6, 0.6, 24001)
    for place, build in (("center", center_rt), ("cone", cone_rt)):
        curves = [build(s) for s in st]
        u0 = [c.largest() if mutate == "max" else c.zero_up() for c in curves]
        ys = [c.at(x + z) for c, z in zip(curves, u0)]
        d = {}
        for i, j in ((1, 2), (2, 3), (3, 4)):
            diff = np.abs(ys[order[i - 1] - 1] - ys[order[j - 1] - 1])
            d[i] = diff.max()
            rows.append(("overlay", f"{i}-{j}", D, f"{place}_max_diff", d[i]))
            rows.append(("overlay", f"{i}-{j}", D, f"{place}_max_diff_at", x[diff.argmax()]))
        fall = d[2] / d[3]
        good = fall >= 2
        ok &= good
        print(f"{'PASS' if good else 'FAIL'} overlay {place}: largest differences (1,2) {d[1]:.4f}  (2,3) {d[2]:.4f}  "
              f"(3,4) {d[3]:.4f}, fall {fall:.2f} (bar 2)" + (f"  [mutate={mutate}]" if mutate else ""))
        rows.append(("overlay", "2-3-4", D, f"{place}_fall", fall))
        for n, (c, z) in enumerate(zip(curves, u0), 1):
            v = c.at(fine + z)
            du = fine[1] - fine[0]
            slope = (v[12001] - v[11999]) / (2 * du)
            near = [("slope", slope), ("max", v.max()), ("max_at", fine[v.argmax()]), ("min", v.min()), ("min_at", fine[v.argmin()])]
            rows += [("shape", n, D, f"{place}_{k}", val) for k, val in near]
            for xv, yv in zip(x[::4], ys[n - 1][::4]):
                rows.append((f"curve_{place}", n, D, f"{xv:+.3f}", yv))
        if not mutate:
            for n, c in enumerate(curves, 1):
                s = next(r[4] for r in rows if r[:2] == ("shape", n) and r[3] == f"{place}_slope")
                print(f"    solution {n}: Delta {c.Delta:.12f}, slope at the zero {s:+.3f}")
    if out and not mutate:
        write(out, rows)
    return 0 if ok else 1


def static_ratio(f, u, n, mutate=None, e=0.02):
    """|f'' + n f' + 2 n f| / (|f''| + n |f'| + 2 n |f|) at u, by central differences"""
    lo, mid, hi = f(np.array([u - e, u, u + e]))
    d1, d2 = (hi - lo) / (2 * e), (hi - 2 * mid + lo) / e**2
    m = n + 1 if mutate == "gamma" else n
    return abs(d2 + m * d1 + 2 * m * mid) / (abs(d2) + m * abs(d1) + 2 * m * abs(mid))


def quiet(paths, out=None, mutate=None):
    from rt_limit import load_state
    st = [load_state(p) for p in paths]
    D = st[0]["D"]
    assert all(s["D"] == D for s in st), [s["D"] for s in st]
    n = D - 2
    value = 0.5 if mutate == "value" else STATIC
    rows, least, rest = [], [], []
    tag = f"  [mutate={mutate}]" if mutate else ""
    gam = -n / 2 + 1j * np.sqrt(complex(2 * n - n**2 / 4))
    planted = max(static_ratio(lambda x: np.exp(gam * x).real, u, n, mutate) for u in (-1.3, -0.4, 0.7, 1.9))
    ok = planted < 1e-3
    print(f"{'PASS' if ok else 'FAIL'} quiet planted: static mode gamma = {gam:.4f}, ratio {planted:.2e} (bar 1e-3){tag}")
    rows.append(("quiet", 0, D, "planted_static_ratio", planted))
    for k, s in enumerate(st, 2):
        G, F = cone_rt(s), center_rt(s)
        h = s["Delta"] / 2
        x = np.linspace(-h, 0, 8001)                        # from the next reversal (-h) to this one (0), in ln r
        u0 = G.zero_up()
        delta = lambda y: np.abs(G.at(y + u0)) - value
        d = np.abs(delta(x))
        least.append(d.min())
        r = [("half_period", h), ("cone_least_dev", d.min()), ("cone_least_dev_at", -x[d.argmin()]),
             ("cone_length_dev_0.05", (d < 0.05).sum() * (x[1] - x[0])),
             ("cone_length_dev_0.01", (d < 0.01).sum() * (x[1] - x[0]))]
        rest.append(h - (d < 0.05).sum() * (x[1] - x[0]))
        r.append(("half_period_minus_length_0.05", rest[-1]))
        rate = lambda y, e=0.02: -np.diff(np.log(np.abs(delta(np.array([y - e, y + e])))))[0] / (2 * e)
        for t in (1.0, 1.2):                                # after the reversal at 0
            r += [(f"arrive_rate_{t}", rate(-t)), (f"arrive_static_ratio_{t}", static_ratio(delta, -t, n, mutate)),
                  (f"arrive_dev_{t}", delta(np.array([-t]))[0])]
        for t in (2.0, 3.0):                                # before the reversal at -h
            if t < h - 1:
                r += [(f"leave_rate_{t}", rate(-h + t)), (f"leave_static_ratio_{t}", static_ratio(delta, -h + t, n, mutate)),
                      (f"leave_dev_{t}", delta(np.array([-h + t]))[0])]
        mid = np.abs(F.at(np.linspace(-2 * h / 3, -h / 3, 2001) + F.zero_up()))
        whole = np.abs(F.at(np.linspace(-0.85 * h, -0.15 * h, 4001) + F.zero_up()))
        r += [("center_least_absF", whole.min()), ("center_middle_third_min", mid.min()), ("center_middle_third_max", mid.max())]
        rows += [("quiet", k, D, name, v) for name, v in r]
        print(f"  solution {k}: " + ", ".join(f"{name} {v:.4g}" for name, v in r))
    good = least[0] > least[1] > least[2] and least[2] < 1e-3
    ok &= good
    print(f"{'PASS' if good else 'FAIL'} quiet cone: least ||G| - {value:.6f}| = " + ", ".join(f"{v:.2e}" for v in least)
          + f" for solutions 2, 3, 4 (bar: falling, below 1e-3){tag}")
    good = np.ptp(rest) <= 0.05
    ok &= good
    print(f"{'PASS' if good else 'FAIL'} quiet length: Delta/2 minus the length with ||G| - {value:.6f}| < 0.05 = "
          + ", ".join(f"{v:.3f}" for v in rest) + f", spread {np.ptp(rest):.3f} (bar 0.05){tag}")
    if out and not mutate:
        write(out, rows)
    return 0 if ok else 1


def write(out, rows):
    """replace the rows of the sections in `rows`, keep the others"""
    head = "section,solution,D,name,value\n"
    old = open(out).readlines()[1:] if os.path.exists(out) else []
    new = {r[0] for r in rows}
    with open(out, "w") as f:
        f.write(head)
        f.writelines(l for l in old if l.split(",")[0] not in new)
        f.writelines(f"{s},{n},{D},{name},{float(v):.12g}\n" for s, n, D, name, v in rows)
    print("wrote", out)


def figure(move):
    import data_graphs as G

    T = list(csv.DictReader(open(TABLE)))
    if move:
        next(r for r in T if r["section"] == "curve_cone" and r["solution"] == "3")["value"] = "0.5"
    val = lambda sec, sol, name: float(next(r["value"] for r in T if (r["section"], r["solution"], r["name"]) == (sec, sol, name)))
    colors = {1: G.SERIES[-1], 2: G.SERIES[0], 3: G.SERIES[1], 4: G.SERIES[2]}
    svg = G.Svg(900, surface="#ffffff")
    y = 26
    panels = (("cone", "On the past light cone: one reversal, then a quiet interval near the static value",
               "dphi/dln r", (-0.9, 0.9, )),
              ("center", "At the center: the pulse keeps sharpening from solution 2 to 4, and no interval is flat",
               "dphi/dln T", (-3.5, 2.7)))
    for place, title, ylabel, lim in panels:
        what = "ln r" if place == "cone" else "ln T"
        d23, d34 = val("overlay", "2-3", f"{place}_max_diff"), val("overlay", "3-4", f"{place}_max_diff")
        y = G.caption(svg, 16, y, title,
                      f"D = 4, each solution shifted so its rising zero is at 0. Largest difference shown: 2 to 3, {d23:.4f}; "
                      f"3 to 4, {d34:.4f}. The later time is to the left.")
        X, Y = G.axes(svg, 70, y, 800, 250, (-WINDOW, WINDOW), lim, f"{what} - {what} at the reversal", ylabel,
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        if place == "cone":
            for s in (STATIC, -STATIC):
                svg.add(f'<line x1="{X(-WINDOW):.1f}" y1="{Y(s):.1f}" x2="{X(WINDOW):.1f}" y2="{Y(s):.1f}" '
                        f'stroke="{G.INK}" stroke-width="1" stroke-dasharray="5 4"/>')
            svg.text(X(0.05), Y(-STATIC) - 6, "static scale-invariant solution: -1/sqrt 2", size=11, fill=G.INK)
            svg.text(X(-0.05), Y(STATIC) - 6, "+1/sqrt 2", size=11, fill=G.INK, anchor="end")
        for n in (1, 2, 3, 4):
            pts = [(float(r["name"]), float(r["value"])) for r in T if r["section"] == f"curve_{place}" and r["solution"] == str(n)]
            path = "M" + " L".join(f"{X(a):.1f} {Y(b):.1f}" for a, b in pts)
            dash = ' stroke-dasharray="7 5"' if n == 4 else ""
            svg.add(f'<path d="{path}" fill="none" stroke="{colors[n]}" stroke-width="2"{dash}><title>solution {n}</title></path>')
        G.legend(svg, 870, y - 6, [(f"solution {n}" + (" (dashed)" if n == 4 else ""), colors[n]) for n in (1, 2, 3, 4)])
        y += 250 + 70
    h = G.footnote(svg, ["quiet_interval.py; table quiet_interval.csv; rtshoot states at D 4"], None, [], y - 16,
                   "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


def plot():
    text = figure(MUT == "move")
    if "check" in kw:
        with open(SVG, encoding="utf-8") as f:
            same = f.read() == text
        print(os.path.basename(SVG), "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(SVG, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    print("wrote", SVG)
    return 0


if __name__ == "__main__":
    if ARGS[:1] == ["clock"] and len(ARGS) == 3:
        assert MUT in (None, "sign", "norm", "rho"), MUT
        sys.exit(clock(ARGS[1], ARGS[2], kw.get("out"), MUT))
    if ARGS[:1] == ["overlay"] and len(ARGS) == 5:
        assert MUT in (None, "max", "swap"), MUT
        sys.exit(overlay(ARGS[1:], kw.get("out"), MUT))
    if ARGS[:1] == ["quiet"] and len(ARGS) == 4:
        assert MUT in (None, "value", "gamma"), MUT
        sys.exit(quiet(ARGS[1:], kw.get("out"), MUT))
    if ARGS == ["plot"]:
        assert MUT in (None, "move"), MUT
        sys.exit(plot())
    sys.exit(__doc__)
