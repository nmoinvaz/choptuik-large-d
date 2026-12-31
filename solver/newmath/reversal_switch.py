"""reversal_switch.py: the reversal as the switching of a magnet, what a rest costs in gravity, and solution 1 toward D = 3 (#1326; notes/REVERSAL_SWITCH.md).
    reversal_switch.py exact [--mutate=axis|static]           sympy: the magnet's law, the static solution's 2m/r^(n-1), and its equation along the cone
    reversal_switch.py swing RAWDIR... [--mutate=sqrt_n]      the largest rate |g| on the light cone against a magnet in a field that switches sides
    reversal_switch.py high [--mutate=sqrt_n]                 the same for solution 1 at D 8 to 54 (hp/data/states)
    reversal_switch.py rest RAWDIR... [--mutate=static]       2m/r^(n-1) on the light cone at rest against 1/(D - 2)
    reversal_switch.py hump RAWDIR... [--mutate=label]        the humps of solution 1's rate from D 4 to 3.00001
    reversal_switch.py plot [--check]
RAWDIR holds .rts states: I1335-lightpage/states, I1335-hidring-macm3/states/pairs, I1328-rt-low-grids (its states*.tar.xz unpacked), I1326-split-mm5, I1326-low4-mm5, I1326-low5-mm5,
I1326-third96-mm5 and I1326-quiet-mm5 of choptuik-large-d-raw2, I1326-lowd-mm5 of choptuik-large-d-raw.  Each command writes its table reversal_switch_*.csv
unless a mutation is on, and exits 1 when a bar is missed."""
import csv
import glob
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
SWING, HIGH, REST, HUMP, LINES, SVG = (os.path.join(HERE, f) for f in (
    "reversal_switch_swing.csv", "reversal_switch_high.csv", "reversal_switch_rest.csv", "reversal_switch_hump.csv", "reversal_switch_lines.csv", "reversal_switch.svg"))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
NQ = 4096
SWING_BAR, REST_BAR = 0.06, 0.02
SHOWN = (4, 3.5, 3.2, 3.14, 3.08, 3.0475, 3.01, 3.003, 3.00085, 3.000224168442, 3.000009748481)


def modules():
    """the state readers; their files parse sys.argv on import"""
    sys.path[:0] = [HERE, os.path.join(ROOT, "solver", "rt"), os.path.join(ROOT, "solver", "rt", "shoot"), os.path.join(ROOT, "hp")]
    argv, sys.argv = sys.argv, sys.argv[:1]
    import quiet_interval as Q
    import rt_limit
    sys.argv = argv
    Q.NQ = NQ
    return Q, rt_limit


def states(dirs, low=False):
    """{(solution, D): state} at the largest number of harmonics; low: solution 1 only"""
    Q, rt_limit = modules()
    known = [(int(r["solution"]), float(r["D"]), float(r["Delta"])) for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))) if float(r["D"]) < 12]
    best = {}
    for d in dirs:
        for path in sorted(glob.glob(os.path.join(d, "**", "*.rts"), recursive=True)):
            if os.path.basename(path).startswith(("start", "pre")):
                continue
            try:
                st = rt_limit.load_state(path)
            except (AssertionError, ValueError, IndexError, KeyError):
                continue
            D = float(st["D"])
            near = [(abs(De / st["Delta"] - 1), k) for k, d_, De in known if abs(d_ - D) < max(0.1 * (D - 3), 1e-4)]
            if not near or min(near)[0] > 0.06 or low and min(near)[1] != 1:
                continue
            key = (min(near)[1], round(D, 12))
            if key not in best or best[key]["M"] < st["M"]:
                best[key] = st
    return Q, best


def cone(Q, st):
    """g = sqrt2 dphi/dln r, tau = -ln r and dtau/dt on the light cone over half a period, on NQ points of t"""
    t = 2 * np.pi * np.arange(NQ) / NQ
    k = np.fft.fftfreq(NQ, 1.0 / NQ)
    per = lambda f: Q.trig(f, t, 2 * np.pi)
    rho = st["mu"] + (per(st["w1"]) - per(st["p"] + st["m"])) / 2
    w = st["mu"] - per(st["o3m"]) + np.fft.ifft(1j * k * np.fft.fft(np.log(rho))).real
    F = np.fft.fft(w)
    F[0] = 0
    F[1:] /= 1j * k[1:]
    tau = w.mean() * t + np.fft.ifft(F).real
    return Q.trig(st["o4m"], t, 2 * np.pi, anti=True) / w, tau - tau[0], w


def gravity(g, w, n):
    """C = 2m/r^(n-1) on the light cone, the periodic solution of dC/dtau = C (n - 1 + g^2) - g^2"""
    m = n if MUT == "static" else n - 1
    dtau = w * 2 * np.pi / NQ
    rate = (m + g * g) * dtau
    a, keep = 0.0, np.zeros(NQ)
    for _ in range(int(40 / rate.sum()) + 2):
        for j in range(NQ - 1, -1, -1):
            e = math.exp(-rate[j])
            a = a * e + m * dtau[j] * (1 - e) / rate[j]
            keep[j] = a
    return 1 - keep


def magnet(h, s):
    """the largest direction of a magnet with g' = (1 - g^2)(g + s) for a time h, then with -s: from -g1 to g1 in the time h"""
    F = lambda g: math.log1p(g) / (2 * (s - 1)) - math.log1p(-g) / (2 * (s + 1)) - math.log(s + g) / (s * s - 1)
    lo, hi = 0.0, 18.0
    for _ in range(200):
        z = (lo + hi) / 2
        g = math.tanh(z)
        lo, hi = (z, hi) if F(g) - F(-g) < h else (lo, z)
    return math.tanh(lo)


def strength(D):
    return math.sqrt(D - (2 if MUT == "sqrt_n" else 1))


def write(path, rows):
    if MUT:
        return
    with open(path, "w", newline="") as o:
        w = csv.DictWriter(o, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def swing(dirs):
    Q, S = states(dirs)
    rows, bad = [], []
    for (k, D), st in sorted(S.items()):
        g, _, w = cone(Q, st)
        h = st["Delta"] / 2
        G, x = float(np.abs(g).max()), magnet(h, strength(D))
        still = float(w[np.abs(np.abs(g) - 1) < 0.1].sum() / w.sum())
        rows.append(dict(solution=k, D=f"{D:.12g}", M=st["M"], half_period=f"{h:.8g}", largest_rate=f"{G:.5f}", magnet=f"{x:.5f}", difference=f"{G - x:+.5f}", share_at_rest=f"{still:.3f}"))
        if k == 1 and 3.2 <= D <= 4 and abs(G - x) > SWING_BAR or k > 2 and 3.2 <= D <= 6 and abs(G - x) > 0.005:
            bad.append((k, D, round(G - x, 4)))
    for r in rows:
        if float(r["D"]) in (3.2, 3.5, 4.0, 5.0, 6.0):
            print("  ".join(f"{a} {b}" for a, b in r.items()))
    write(SWING, rows)
    print(f"{len(rows)} states; missed: {bad[:6] or 'none'} (bars {SWING_BAR:g} for solution 1 from D 3.2 to 4, 0.005 for solutions 3 and up from D 3.2 to 6)")
    return 1 if bad or not rows else 0


def high():
    Q, _ = modules()
    rows = []
    for path in glob.glob(os.path.join(ROOT, "hp", "data", "states", "*.npz")):
        try:
            st = Q.load_polar(path)
        except (KeyError, ValueError):
            continue
        G, h, D = math.sqrt(2) * float(np.abs(Q.cone_polar(st).V).max()), st["Delta"] / 2, float(st["D"])
        rows.append(dict(D=f"{D:.12g}", half_period=f"{h:.8g}", largest_rate=f"{G:.5f}", magnet=f"{magnet(h, strength(D)):.5f}", rate_times_sqrt_n=f"{G * math.sqrt(D - 2):.4f}"))
    rows.sort(key=lambda r: float(r["D"]))
    for r in rows[::6] + rows[-1:]:
        print("  ".join(f"{a} {b}" for a, b in r.items()))
    miss = [float(r["magnet"]) - float(r["largest_rate"]) for r in rows]
    ok = all(m > 0.1 for m in miss) and miss[-1] > 0.5 and MUT is None
    write(HIGH, rows)
    print(f"{len(rows)} states: solution 1 falls below the magnet by {miss[0]:.2f} at D {rows[0]['D']} and {miss[-1]:.2f} at D {rows[-1]['D']}" + ("" if ok else "; not the stored statement"))
    return 0 if ok else 1


def rest(dirs):
    Q, S = states(dirs)
    rows, bad = [], []
    for (k, D), st in sorted(S.items()):
        if k < 3:
            continue
        g, _, w = cone(Q, st)
        C = gravity(g, w, D - 2)
        near = np.abs(np.abs(g) - 1) < 0.02
        if near.sum() < 50:
            continue
        got, static = float(np.median(C[near])), 1 / (D - 2)
        rows.append(dict(solution=k, D=f"{D:.12g}", static=f"{static:.5f}", at_rest=f"{got:.5f}", largest=f"{C.max():.5f}"))
        if D <= 6 and abs(got / static - 1) > REST_BAR:
            bad.append((k, D, round(got / static - 1, 3)))
    for r in rows:
        if float(r["D"]) in (3.0017, 3.02, 3.1, 3.5, 4.0, 5.0, 6.0):
            print("  ".join(f"{a} {b}" for a, b in r.items()))
    write(REST, rows)
    print(f"{len(rows)} states; missed: {bad[:6] or 'none'} (bar {REST_BAR:g} of 1/(D - 2), solutions 3 and up to D 6)")
    return 1 if bad or not rows else 0


def one_swing(g, tau, h, N=2001):
    """the rate over half a period from its steepest upward sign change"""
    G = np.concatenate([(-1) ** j * g for j in range(4)])
    T = np.concatenate([tau + j * h for j in range(4)])
    up = [i for i in np.where((G[:-1] < 0) & (G[1:] >= 0))[0] if T[i] < 2 * h]
    i = max(up, key=lambda a: (G[a + 1] - G[a]) / (T[a + 1] - T[a]))
    t0 = T[i] - G[i] * (T[i + 1] - T[i]) / (G[i + 1] - G[i])
    x = np.linspace(0, 1, N)
    return x, np.interp(t0 + x * h, T, G)


def magnet_swing(h, s):
    """(part of the half period, direction) of the magnet from its upward sign change"""
    q = np.tanh(np.linspace(-1, 1, 801) * math.atanh(magnet(h, s)))
    F = np.log1p(q) / (2 * (s - 1)) - np.log1p(-q) / (2 * (s + 1)) - np.log(s + q) / (s * s - 1)
    F = (F - np.interp(0, q, F)) / h
    return np.concatenate([F, F + 1]), np.concatenate([q, -q])


def hump(dirs):
    Q, S = states(dirs, low=True)
    rows, lines, bad = [], [], []
    for (_, D), st in sorted(S.items(), reverse=True):
        if D < 3.0000097:                       # the last states of the walk carry a thin spike
            continue
        g, tau, w = cone(Q, st)
        h = st["Delta"] / 2
        x, y = one_swing(g, tau, h)
        if MUT == "label":
            y = y[::-1] * (1 - x) + y * x
        C = gravity(g, w, D - 2)
        top = [i for i in range(1, len(x) - 1) if y[i - 1] < y[i] >= y[i + 1] and y[i] > 0.1]
        two = len(top) > 1
        dip = float(y[top[0]:top[-1] + 1].min()) if two else math.nan
        flat = float(np.gradient(y, x)[(x > 0.2) & (x < 0.55)].min())
        rows.append(dict(D=f"{D:.12g}", M=st["M"], Delta=f"{st['Delta']:.12g}", humps=len(top), first=f"{y[top[0]]:.4f}", dip=f"{dip:.4f}" if two else "", last=f"{y[top[-1]]:.4f}",
                         least_slope=f"{flat:.4f}", gravity_least=f"{C.min():.6f}", gravity_most=f"{C.max():.6f}"))
        if two != (D < 3.199) or MUT == "label" and abs(dip - float(np.interp(0.5, x, one_swing(g, tau, h)[1]))) > 0.05:
            bad.append((D, len(top)))
        if any(abs(D - d) < 1e-9 for d in SHOWN):
            lines += [dict(D=f"{D:.12g}", part=f"{x[i]:.3f}", rate=f"{y[i]:.4f}") for i in range(0, len(x), 20)]
        if abs(D - 4) < 1e-9:
            a, b = magnet_swing(h, math.sqrt(3))
            lines += [dict(D="magnet", part=f"{c:.3f}", rate=f"{np.interp(c, a, b):.4f}") for c in np.linspace(0, 1, 201)]
            print(f"D 4: mean difference from the magnet over half a period {np.abs(np.interp(x, a, b) - y).mean():.4f}")
    for r in rows:
        if not 3.0045 < float(r["D"]) < 3.0095:
            print("  ".join(f"{a} {b}" for a, b in r.items() if b != ""))
    near = sorted((float(r["D"]), float(r["least_slope"])) for r in rows if 3.15 < float(r["D"]) < 3.21)
    born = float(np.interp(0, [b for _, b in near], [a for a, _ in near])) if len(near) > 1 else math.nan
    print(f"the second hump is born at D {born:.4f}")
    write(HUMP, rows)
    write(LINES, lines)
    print(f"{len(rows)} states; " + (f"the humps miss at {bad[:5]}" if bad else "one hump at D 3.2 and above, two below"))
    return 1 if bad or not rows else 0


def exact():
    import sympy as sp
    ok = []
    a, h, x, y, z, n, g, r = sp.symbols("alpha h x y z n g r", positive=True)
    m = sp.Matrix([x, y, z])
    H = sp.Matrix([h, 0, z]) if MUT == "axis" else sp.Matrix([0, 0, h + z])         # the field along the easy axis, in units of the anisotropy field
    rate = (-m.cross(H) - a * m.cross(m.cross(H)))[2]
    ok.append(("m_z' = alpha (1 - m_z^2)(h + m_z) on |m| = 1, precession included",
               sp.simplify(sp.expand(sp.expand(rate - a * (1 - z**2) * (h + z)).subs(x**2, 1 - y**2 - z**2)))))
    C = 1 / (n + 1) if MUT == "static" else 1 / n
    ok.append(("a rest, g^2 = 1, keeps 2m/r^(n-1) = 1/n: dC/dtau", sp.simplify(C * n - 1)))
    Y = sp.Function("Y")(r)                                                        # y = (n - 1)(1/(1 - C) - 1), dy/dtau = (n - 1 + y)(y - g^2)
    Cy = Y / (n - 1 + Y)
    ok.append(("dC/dtau = C (n - 1 + g^2) - g^2 from the equation of y",
               sp.simplify(sp.diff(Cy, r).subs(sp.diff(Y, r), (n - 1 + Y) * (Y - g**2)) - (Cy * (n - 1 + g**2) - g**2))))
    for name, rem in ok:
        print("ok  " if rem == 0 else "FAIL", name, "" if rem == 0 else f"remainder {rem}")
    return 0 if all(rem == 0 for _, rem in ok) else 1


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from data_graphs import INK, SERIES, SURFACE, Svg, axes, caption, footnote
    from solution_colors import ramp
    pts = list(csv.DictReader(open(LINES)))
    curve = lambda D: [(float(p["part"]), float(p["rate"])) for p in pts if p["D"] == D]
    Ds = sorted({p["D"] for p in pts if p["D"] != "magnet"}, key=float, reverse=True)
    color = dict(zip(Ds, ramp(range(1, len(Ds) + 1)).values()))
    svg = Svg(1000)
    top = caption(svg, 16, 26, "Choptuik's solution: close to a switching magnet in four dimensions, two separate bursts next to three",
                  "The rate of the field on the light cone over half a period, from one sign change to the next. The other half is the same, upside down.") + 34

    def path(X, Y, line, c, width):
        svg.add('<path d="M' + " L".join(f"{X(a):.1f} {Y(b):.1f}" for a, b in line) + f'" fill="none" stroke="{c}" stroke-width="{width}"/>')

    number = lambda v: f"{v:g}"
    svg.text(70, top - 12, "Four dimensions", size=13, fill=INK, weight="bold")
    X, Y = axes(svg, 70, top, 330, 420, (0, 1), (0, 1.1), "part of the half period", "rate of the field, √2 dφ/d ln r", xfmt=number, yfmt=number)
    path(X, Y, curve("magnet"), SERIES[0], 3)
    for a, b in curve("4")[::4]:
        svg.add(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="4.6" fill="{SERIES[1]}" stroke="{SURFACE}" stroke-width="1"><title>{a:.2f}: {b:.3f}</title></circle>')
    svg.line(90, top + 22, 114, top + 22, SERIES[0], 3)
    svg.text(122, top + 26, "magnet in a field that switches sides", size=12, fill=INK)
    svg.add(f'<circle cx="102" cy="{top + 44}" r="4.6" fill="{SERIES[1]}"/>')
    svg.text(122, top + 48, "Choptuik's solution at D = 4", size=12, fill=INK)
    svg.text(480, top - 12, "Toward three dimensions", size=13, fill=INK, weight="bold")
    X, Y = axes(svg, 480, top, 340, 420, (0, 1), (0, 1.1), "part of the half period", "rate of the field, √2 dφ/d ln r", xfmt=number, yfmt=number)
    for i, D in enumerate(Ds):
        path(X, Y, curve(D), color[D], 2.4)
        svg.line(840, top + 10 + 28 * i, 862, top + 10 + 28 * i, color[D], 3)
        svg.text(869, top + 14 + 28 * i, f"D = {float(D):.7g}", size=12, fill=INK)
    end = footnote(svg, ["solver/newmath/reversal_switch_lines.csv, #1326"], None, ["numerical evidence", "nothing is fitted: the magnet's field is √(D − 1), its period the solution's"],
                   top + 480, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    if "check" in KW:
        same = open(SVG).read() == text
        print("reversal_switch.svg matches the CSV" if same else "reversal_switch.svg is out of date")
        return 0 if same else 1
    open(SVG, "w").write(text)
    return 0


if __name__ == "__main__":
    assert MUT in (None, "axis", "static", "sqrt_n", "label"), MUT
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sys.exit({"exact": exact, "swing": lambda: swing(args[1:]), "high": high, "rest": lambda: rest(args[1:]), "hump": lambda: hump(args[1:]), "plot": plot}[args[0]]())
