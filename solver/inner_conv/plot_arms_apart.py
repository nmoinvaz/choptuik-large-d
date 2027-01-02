#!/usr/bin/env python3
"""plot_arms_apart.py [--check] [--mutate=drop]: data/ladder_arms_apart.svg from data/ladder_arms_zero.csv and data/ladder_arms_apart.csv
(notes/ARMS_APART.md; arms_apart.py zero --write and arms_apart.py N STATE --write make the tables).
Top: ln of the size of the far part (the tail factor tau) and of the source K against the solution number, both taken to S/S0 = 0 with the mode factor A.
Middle: the angle of each in turns. Bottom: ln|tau| read at several J of solutions 8 and 16, less the mode factor A and less 0.9055 sqrt(S/S0), against S/S0.
--check compares the stored picture with a new one, exit 1 when they differ (--mutate=drop leaves the last solution out). Standard library only; no extended precision."""
import csv, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data"); sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G
W, REPO = 960, "https://github.com/nmoinvaz/choptuik-large-d"
LAW = {8: 0.9055, 16: 0.895}


def table(name):
    return list(csv.DictReader(open(os.path.join(DATA, name))))


def path(pts, X, Y, color, dash=None, width=2.0):
    d = " ".join(("M" if i == 0 else "L") + f"{X(x):.1f},{Y(y):.1f}" for i, (x, y) in enumerate(pts))
    return f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"' + (f' stroke-dasharray="{dash}"' if dash else "") + "/>"


def line(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return b, my - b * mx


def draw(drop=False):
    z = table("ladder_arms_zero.csv"); ap = table("ladder_arms_apart.csv")
    if drop: z = z[:-1]
    sols = [int(r["solution"]) for r in z]; n = len(z)
    s = G.Svg(W); y0 = G.caption(s, 60, 34, "The two parts of the misfit apart, at each high echoing solution at D = infinity",
                                 "Tail factor tau (from S = infinity) and source K (from the zigzag at S = -S0), read by one tangent run, taken to S/S0 = 0 with the mode factor A. Hover a point for its value.")
    lo, hi = min(int(r["solution"]) for r in z) - 3, max(sols) + 3
    X, Y = G.axes(s, 90, y0 + 14, 800, 190, (lo, hi), (-5, 7), "solution number", "ln of the size", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for col, key, name, shape in ((G.SERIES[0], "ln_tau_0", "tail factor tau", "circle"), (G.SERIES[1], "ln_K_0", "source K", "square")):
        s.add(path([(int(r["solution"]), float(r[key])) for r in z], X, Y, col, width=1.5))
        for r in z: G.marker(s, shape, X(int(r["solution"])), Y(float(r[key])), col, f"solution {r['solution']}: ln|{name.split()[-1]}| at S/S0 = 0 is {float(r[key]):.4f}, read at S/S0 = {float(r['S_over_S0']):.3f}")
    r28 = next(r for r in z if int(r["solution"]) == 28); G.callout(s, X(28), Y(float(r28["ln_tau_0"])), "flat minimum, 20 to 28", dx=30, dy=-30)
    s.text(X(lo + 1), Y(-3.4), "tail factor tau", size=12, fill=G.SERIES[0], weight="bold"); s.text(X(lo + 1), Y(5.6), "source K", size=12, fill=G.SERIES[1], weight="bold")
    y1 = G.caption(s, 60, y0 + 270, "Angle of each part", "In turns, as the tangent gives it at the stored J (flat in S/S0 at solutions 8 and 16).")
    X, Y = G.axes(s, 90, y1 + 14, 800, 190, (lo, hi), (-0.4, 0.1), "solution number", "angle (turns)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v + 0:g}")
    for col, key, name, shape in ((G.SERIES[0], "turns_tau", "tail factor tau", "circle"), (G.SERIES[1], "turns_K", "source K", "square")):
        s.add(path([(int(r["solution"]), float(r[key])) for r in z], X, Y, col, width=1.5))
        for r in z: G.marker(s, shape, X(int(r["solution"])), Y(float(r[key])), col, f"solution {r['solution']}: angle of {name} {float(r[key]):.4f} turns")
    s.text(X(lo + 8), Y(0.01), "tail factor tau", size=12, fill=G.SERIES[0], weight="bold"); s.text(X(lo + 8), Y(-0.30), "source K", size=12, fill=G.SERIES[1], weight="bold")
    y2 = G.caption(s, 60, y1 + 270, "ln of the tail factor less a correction, against S/S0",
                   "Solutions 8 and 16 at several J. Circles: the reading less the mode factor A(S), diamonds: less 0.9055 sqrt(S/S0). A flat row is a correction that works.")
    A = {(int(r["solution"]), int(r["J"])): float(r["A"]) for r in table("ladder_arms_a.csv")}
    rows = {k: [r for r in ap if int(r["solution"]) == k] for k in LAW}
    X, Y = G.axes(s, 90, y2 + 14, 800, 190, (0, 1.4), (-4.4, -3.6), "S/S0 of the reading", "ln of the tail factor tau", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for k, col in ((8, G.SERIES[2]), (16, G.SERIES[3])):
        for shape, name, fix in (("circle", "less A", lambda r: A[k, int(r["J"])]), ("diamond", "less 0.9055 sqrt(S/S0)", lambda r: LAW[8] * math.sqrt(float(r["S_over_S0"])))):
            pts = sorted((float(r["S_over_S0"]), float(r["ln_factor"]) - fix(r)) for r in rows[k])
            s.add(path(pts, X, Y, col, dash=None if shape == "circle" else "5 4", width=1.2))
            for r in rows[k]: G.marker(s, shape, X(float(r["S_over_S0"])), Y(float(r["ln_factor"]) - fix(r)), col, f"solution {k}, J {r['J']}: S/S0 {float(r['S_over_S0']):.4f}, ln|tau| {name} {float(r['ln_factor']) - fix(r):.4f}")
        s.text(X(0.02 if k == 8 else 0.7), Y(-3.66 if k == 8 else -4.35), f"solution {k}", size=11, fill=col, weight="bold")
    h = G.footnote(s, ["arms_apart.py zero --law=A --write: ladder_arms_zero.csv", "arms_apart.py N STATE --write: ladder_arms_apart.csv", "arms_apart.py amode: ladder_arms_a.csv"], "fixed-point tangent of ladder (Rust), mode factor A from the series of the state",
                   ["each point is a reading at its own S/S0; the mean of the l and n readings is good to about 0.02 once taken to zero, their spread is larger"], y2 + 270, REPO)
    return s.finish(h), n


if __name__ == "__main__":
    out = os.path.join(DATA, "ladder_arms_apart.svg"); text, n = draw("--mutate=drop" in sys.argv)
    if "--check" in sys.argv or "--mutate=drop" in sys.argv:
        ok = open(out).read() == text; print(("PASS" if ok else "FAIL") + f": {n} solutions in the zero table, the stored picture is {'the same' if ok else 'another one'}"); sys.exit(int(not ok))
    open(out, "w").write(text); print(f"{out}: {n} solutions")
    for r in table("ladder_arms_zero.csv"): print(f"{int(r['solution']):>4} ln|tau|_0 {float(r['ln_tau_0']):8.4f} ln|K|_0 {float(r['ln_K_0']):8.4f} turns tau {float(r['turns_tau']):8.4f} turns K {float(r['turns_K']):8.4f}")
