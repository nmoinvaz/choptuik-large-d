"""reversal_chain.py: the inside of the light cone of the higher echoing solutions as a chain of exact reversals (#1326; notes/REVERSAL_FORMULA.md, section 9).
    reversal_chain.py cone RAWDIR... [--mutate=sqrt_n|period]    the field's size on the past light cone against the period alone
    reversal_chain.py depth STATE.rts [--mutate=sqrt_n|period]   solution 4 at D 4: the reversal at each depth, and the turns of light along it
    reversal_chain.py plot [--check]
Both write reversal_chain*.csv unless a mutation is on, and exit 1 when a bar below is missed.
RT's null derivatives: D^s = s d_t + mu (1 + s xi) d_xi, so (sqrt2 phi)_t = (d4 - xi s4)/2 and (ln r)_t = -mu - d2/2 + xi s2/2."""
import csv
import glob
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CONE, DEPTH, LINES, SVG = (os.path.join(HERE, f) for f in ("reversal_chain.csv", "reversal_chain_depth.csv", "reversal_chain_lines.csv", "reversal_chain.svg"))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
CONE_BAR, FLIP_BAR, TURN_BAR = 1e-3, 0.02, 0.04
NQ = 4096


def modules():
    """the state reader and the cone's fields; their files parse sys.argv on import"""
    sys.path[:0] = [HERE, os.path.join(ROOT, "solver", "rt"), os.path.join(ROOT, "solver", "rt", "shoot"), os.path.join(ROOT, "hp")]
    argv, sys.argv = sys.argv, sys.argv[:1]
    import quiet_interval as Q
    import rt_limit
    import rt_shoot as rs
    sys.argv = argv
    Q.NQ = NQ
    return Q, rt_limit, rs


def constants(D):
    n = D - 2
    s = math.sqrt(n if MUT == "sqrt_n" else n + 1)
    return n, s, 2 * math.atanh(1 / s)


def size(b, Delta, D):
    """max of |sqrt2 phi| on the line at distance b from the boost's fixed point; b = 0 is the light cone"""
    n, s, _ = constants(D)
    d = n * Delta * (1.01 if MUT == "period" else 1) / 4
    v = d / math.hypot(b, d)
    return (math.hypot(b, d) - s * math.log(2) + v * math.atanh(v / s) + s / 2 * math.log(1 - v * v / s / s)) / n


def distance(A, Delta, D):
    """b from the size A"""
    lo, hi = 0.0, 50 * Delta
    if A <= size(0, Delta, D):
        return 0.0
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if size(mid, Delta, D) < A else (lo, mid)
    return lo


def anti(f):
    """the antiperiodic integral of an antiperiodic f"""
    t, k = 2 * np.pi * np.arange(NQ) / NQ, np.fft.fftfreq(NQ, 1 / NQ)
    return (np.fft.ifft(np.fft.fft(f * np.exp(-0.5j * t)) / (1j * (k + 0.5))) * np.exp(0.5j * t)).real


def periodic(f):
    k = np.fft.fftfreq(NQ, 1 / NQ)
    F = np.fft.fft(f)
    F[0] = 0
    F[1:] /= 1j * k[1:]
    return np.fft.ifft(F).real


def on_cone(Q, st):
    c = Q.cone_rt(st)
    return anti(-math.sqrt(2) * c.V * c.w), c.u - c.u.mean(), math.sqrt(2) * c.V


def cone(dirs):
    Q, rt_limit, rs = modules()
    known = []
    for f in glob.glob(os.path.join(ROOT, "hp", "data", "points_rt_*.csv")):
        known += [(int(r["solution"]), float(r["D"]), float(r["Delta"])) for r in csv.DictReader(open(f))]
    best = {}
    for d in dirs:
        for path in sorted(glob.glob(os.path.join(d, "**", "*.rts"), recursive=True)):
            if os.path.basename(path).startswith("start"):
                continue
            try:
                st = rt_limit.load_state(path)
            except (AssertionError, ValueError, IndexError, KeyError):
                continue
            ks = [k for k, D, De in known if abs(D - st["D"]) < 1e-9 and abs(De - st["Delta"]) < 1e-5]
            key = (ks[0], round(st["D"], 6)) if ks else None
            if key and (key not in best or best[key]["M"] < st["M"]):
                best[key] = st
    rows, bad = [], []
    for (k, D), st in sorted(best.items()):
        A, p = float(np.abs(on_cone(Q, st)[0]).max()), size(0, st["Delta"], D)
        middle = float(np.abs(anti(rs.fourier(st["f"]["d4"][0.0], 2 * np.pi * np.arange(NQ) / NQ, True) / 2)).max())
        rows.append(dict(solution=k, D=f"{D:.10g}", M=st["M"], period=f"{st['Delta']:.10g}", size_on_cone=f"{A:.6f}", from_period=f"{p:.6f}", miss=f"{A / p - 1:.2e}",
                         size_at_center=f"{middle:.6f}", center_b_over_d=f"{distance(middle, st['Delta'], D) / ((D - 2) * st['Delta'] / 4):.4f}"))
        if k >= 3 and D <= 5.3 and abs(A / p - 1) > CONE_BAR:
            bad.append((k, D))
    for k in sorted({r["solution"] for r in rows}):
        print(f"solution {k}: " + "  ".join(f"{r['D']} {100 * float(r['miss']):+.3f}%" for r in rows if r["solution"] == k))
    tested = sum(1 for r in rows if r["solution"] >= 3 and float(r["D"]) <= 5.3)
    if not MUT:
        write(CONE, rows)
    print(f"{len(rows)} states; solutions 3 and up to D 5.3: {len(bad)} of {tested} miss the bar {CONE_BAR:g}")
    return 1 if bad or not tested else 0


def crossing(phi, lnr, g, q, s, lam):
    """(ln r, sqrt2 phi, g) where both null rates agree (on the cone: where |g| = 1/s) in the reversal, over three half echoes"""
    turn = lambda a: np.concatenate([a, -a, a])
    P, G = turn(phi), turn(g)
    L = np.concatenate([lnr - 2 * np.pi * lam * j for j in range(3)])
    a = np.abs(G) - 1 / s if q is None else G - turn(q)
    out = []
    for j in np.where(a[:-1] * a[1:] < 0)[0]:
        w = a[j] / (a[j] - a[j + 1])
        at = [float(v[j] + w * (v[j + 1] - v[j])) for v in (L, P, G)]
        if at[1] * at[2] < 0 and abs(at[2]) < 0.9 and abs(at[1]) > 0.8 * np.abs(phi).max():
            out.append(at)
    return out


def depth(path):
    Q, rt_limit, rs = modules()
    st = rt_limit.load_state(path)
    D, mu, Delta = st["D"], st["mu"], st["Delta"]
    n, s, w = constants(D)
    lam, t = Delta / 4 / math.pi, 2 * np.pi * np.arange(NQ) / NQ
    xs = np.array(st["nodes"])
    means = [rs.fourier(st["f"]["s2"][x], t, False).mean() / x for x in xs] + [(st["p"] + st["m"]).mean()]
    c = np.polynomial.polynomial.polyfit(np.append(xs, 1.0) ** 2, means, min(7, len(xs) - 1))
    level = lambda x: math.log(x) - sum(a * x ** (2 * i + 2) / (2 * i + 2) for i, a in enumerate(c)) / 2 / mu       # mean of ln r at xi
    ph, lr, g = on_cone(Q, st)
    lr = lr + level(1.0)
    curves = {1.0: (ph, lr)}
    start = [f for f in crossing(ph, lr, g, None, s, lam) if f[1] > 0][0]
    rows, bad = [], []
    for x in xs:
        s2, d2, s4, d4, om = (rs.fourier(st["f"][k][x], t, k in ("s4", "d4")) for k in ("s2", "d2", "s4", "d4", "w"))
        rate = -mu - d2 / 2 + x * s2 / 2
        phi, lnr = anti((d4 - x * s4) / 2), -lam * (t - t.mean()) + periodic(rate) + level(x)
        plus, minus = mu - x * (s2 + d2) / 2, mu - x * (s2 - d2) / 2
        curves[float(x)] = (phi, lnr)
        found = [f for f in crossing(phi, lnr, x * (s4 - d4) / 2 / minus, x * (s4 + d4) / 2 / plus, s, lam) if f[1] > 0]
        f = min(found, key=lambda f: abs(f[1] - start[1] + (f[0] - start[0]) / s))
        line = start[1] - (f[0] - start[0]) / s
        b = distance(float(np.abs(phi).max()), Delta, D)
        turns = math.sqrt(1 - x * x) / x * float((mu + x * (om - s2) / 2).mean())
        chain = b * w / 2 / math.pi / math.sqrt(n - 1)
        rows.append(dict(xi=f"{x:g}", ln_r=f"{f[0]:.4f}", field=f"{f[1]:.4f}", line=f"{line:.4f}", miss=f"{f[1] - line:.4f}", null_rate=f"{abs(f[2]):.4f}",
                         b_over_d=f"{b / (n * Delta / 4):.4f}", turns=f"{turns:.4f}", turns_chain=f"{chain:.4f}"))
        if x > 0.2 and abs(f[1] - line) > FLIP_BAR:
            bad.append(("flip", float(x)))
        if x > 0.3 and abs(turns / chain - 1) > TURN_BAR:
            bad.append(("turns", float(x)))
        print("  ".join(f"{k} {v}" for k, v in rows[-1].items()))
    if not MUT:
        write(DEPTH, rows)
        keep = [1.0] + [float(x) for x in xs[::2]][::-1]
        pts = []
        for x in keep:
            phi, lnr = curves[x]
            for j in range(-2, 3):
                pts += [dict(xi=f"{x:g}", ln_r=f"{lnr[i] - 2 * np.pi * lam * j:.4f}", field=f"{(-1) ** j * phi[i]:.4f}") for i in range(0, NQ, 32)]
        write(LINES, pts)
    print(f"reversal on the light cone at ln r {start[0]:.4f}, field {start[1]:.4f}; missed: {bad or 'none'} (bars {FLIP_BAR:g} in the field from xi 0.2, {TURN_BAR:g} in the turns from xi 0.3)")
    return 1 if bad else 0


def write(path, rows):
    with open(path, "w", newline="") as o:
        w = csv.DictWriter(o, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from data_graphs import INK, INK_SOFT, SERIES, SURFACE, Svg, axes, caption, footnote
    rows, pts, s = list(csv.DictReader(open(DEPTH))), list(csv.DictReader(open(LINES))), math.sqrt(3)
    svg = Svg(1000)
    top = caption(svg, 16, 26, "Every flip of the field lies on one straight line, from the light cone almost to the center",
                  "Solution 4 in four dimensions. Each curve follows one depth inside the light cone while the solution shrinks, so time runs from right to left.")
    key = [("cone", "the light cone"), ("depth", "a fixed depth inside it (five of the ten)"), ("dot", "the flip at each of the ten depths"),
           ("dash", "straight line of slope 1/√(D − 1) through the flip on the light cone")]
    for i, (kind, text) in enumerate(key):
        x, y = (22, 330)[i % 2], top + 20 + 24 * (i // 2)
        if kind == "dot":
            svg.add(f'<circle cx="{x + 11}" cy="{y - 4}" r="6" fill="{SERIES[1]}"/>')
        else:
            style = {"cone": (SERIES[0], 3, ""), "depth": (INK_SOFT, 1.4, ""), "dash": (INK, 1.6, ' stroke-dasharray="7 5"')}[kind]
            svg.add(f'<line x1="{x}" y1="{y - 4}" x2="{x + 22}" y2="{y - 4}" stroke="{style[0]}" stroke-width="{style[1]}"{style[2]}/>')
        svg.text(x + 30, y, text, size=13, fill=INK)
    xr, yr, t, W, H = (-13.0, 8.0), (-9.0, 9.0), top + 74, 880, 540
    X, Y = axes(svg, 80, t, W, H, xr, yr, "size: ln of the radius r", "field, √2 φ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for xi in sorted({p["xi"] for p in pts}, key=float):
        line = [(float(p["ln_r"]), float(p["field"])) for p in pts if p["xi"] == xi]
        d, on = "", False
        for a, b in line:
            on, d = (True, d + ("L" if on else "M") + f"{X(a):.1f} {Y(b):.1f}") if xr[0] <= a <= xr[1] else (False, d)
        svg.add(f'<path d="{d}" fill="none" stroke="{SERIES[0] if xi == "1" else INK_SOFT}" stroke-width="{3 if xi == "1" else 1.4}" stroke-linejoin="round"/>')
    half = float(next(r for r in csv.DictReader(open(CONE)) if r["solution"] == "4" and r["D"] == "4")["period"]) / 2
    r0 = rows[-1]
    c0 = float(r0["line"]) + float(r0["ln_r"]) / s
    for sign, shift in ((1, 0), (-1, half), (-1, -half)):
        far, near = float(rows[0]["ln_r"]) - 1.2, float(r0["ln_r"]) + 1.9
        ends = [(a + shift, sign * (c0 - a / s)) for a in (max(far, xr[0] - shift), min(near, xr[1] - shift))]
        svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.6" stroke-dasharray="7 5"/>' % (X(ends[0][0]), Y(ends[0][1]), X(ends[1][0]), Y(ends[1][1]), INK))
        for r in rows:
            a, b = float(r["ln_r"]) + shift, sign * float(r["field"])
            if not xr[0] <= a <= xr[1]:
                continue
            svg.add(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="6" fill="{SERIES[1]}" stroke="{SURFACE}" stroke-width="1.3"><title>depth {r["xi"]}: field {b:.3f}, line {sign * float(r["line"]):.3f}</title></circle>')
    a, b = float(rows[0]["ln_r"]), float(rows[0]["field"])
    svg.text(X(a) + 14, Y(b) - 10, "close to the center", size=13, fill=INK, weight=700)
    svg.text(X(float(r0["ln_r"])) + 26, Y(float(r0["field"])) - 8, "on the light cone", size=13, fill=INK, weight=700)
    end = footnote(svg, ["solver/newmath/reversal_chain_depth.csv, reversal_chain_lines.csv, #1326"], None,
                   ["numerical evidence; the line is not fitted: D gives its slope, the flip on the light cone its place"], t + H + 60, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    if "check" in KW:
        same = open(SVG).read() == text
        print("reversal_chain.svg matches the CSV" if same else "reversal_chain.svg is out of date")
        return 0 if same else 1
    open(SVG, "w").write(text)
    return 0


if __name__ == "__main__":
    assert MUT in (None, "sqrt_n", "period"), MUT
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sys.exit({"cone": lambda: cone(args[1:]), "depth": lambda: depth(args[1]), "plot": plot}[args[0]]())
