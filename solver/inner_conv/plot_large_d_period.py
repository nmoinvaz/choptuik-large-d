#!/usr/bin/env python3
"""plot_large_d_period.py [--check] [--mutate=drop]: data/large_d_period.svg, the derived periods (large_d_period.py) against the solved points of data/large_d_period_test.csv.
Top: one line per solution, drawn where its spread is below 1 %, and the solved points thinned to 40 per solution.  Bottom: the relative difference at the same points; an open dot is below 3 times
the stored error.  --check compares the stored picture with a new one, exit 1 when they differ (--mutate=drop leaves one point out)."""
import csv, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G
from solution_colors import ramp
from large_d_period import DATA, Period, number
W, LO, HI, FLOOR = 960, 3.04, 1000.0, 1e-20


def draw(drop=False):
    rows = {}
    for r in csv.DictReader(open(os.path.join(DATA, "large_d_period_test.csv"))): rows.setdefault(int(r["solution"]), []).append(r)
    low = {k: min(float(x["D"]) for x in v) for k, v in rows.items()}
    for r in csv.DictReader(open(os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv"))):       # the solved points where no line is drawn
        k = int(r["solution"])
        if k in rows and r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and LO <= float(r["D"]) < low[k]: rows[k].append({"D": r["D"], "solved": r["Delta"], "off": ""})
    ks = sorted(rows); C = ramp(ks); keep = {}
    for k in ks:
        want = [2 + 1.04 * (998 / 1.04) ** (i / 40) for i in range(41)]; near = {min(range(len(rows[k])), key=lambda j: abs(math.log((float(rows[k][j]["D"]) - 2) / (d - 2)))) for d in want}
        keep[k] = sorted((rows[k][j] for j in near if LO <= float(rows[k][j]["D"]) <= HI), key=lambda r: float(r["D"]))
    if drop: keep[ks[0]].pop()
    s = G.Svg(W, surface="#ffffff"); y0 = G.caption(s, 60, 34, "Echo length by dimension: derived from the equations, checked against solved points",
                                                    "The lines are derived at infinite dimension only. Each line stops where its terms no longer agree to 1 %.")
    X, Y = G.axes(s, 90, y0 + 16, 800, 350, (3, HI, "log"), (1, 12), "dimension D", "echo length (period) Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}"); n = 0
    for k in ks:
        for r in keep[k]:
            if float(r["solved"]) <= 12: G.marker(s, "circle", X(float(r["D"])), Y(float(r["solved"])), C[k], f"solution {k}, D {r['D']}: {float(r['solved']):.8f}"); n += 1
        P, path = Period(k), []
        for i in reversed(range(241)):
            D = 2 + (LO - 2) * ((HI - 2) / (LO - 2)) ** (i / 240); v, sp = P(D)
            if sp > 0.01: break
            if v <= 12: path.append(f"{X(D):.1f},{Y(float(v)):.1f}")
        s.add(f'<path d="M{" L".join(path)}" fill="none" stroke="{G.INK}" stroke-width="1.5"/>')
    s.text(X(60), Y(9.4), "dots: solved one dimension at a time", size=14, fill=G.INK); s.text(X(60), Y(8.4), "lines: the derived functions", size=14, fill=G.INK)
    for i, k in enumerate(ks): s.text(X(60) + 92 * (i % 4), Y(7.4 - i // 4), f"solution {k}", size=14, fill=C[k], weight=600)
    y2 = G.caption(s, 60, y0 + 444, "Difference between the derived and the solved echo length", "1e-4 is 0.01 %. Open dots: the difference is below 3 times the solved point's own error. Dots on the lower edge are at 1e-20 or less.")
    X, Y = G.axes(s, 90, y2 + 16, 800, 360, (3, HI, "log"), (-20, 0), "dimension D", "relative difference", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "1" if v == 0 else f"1e{round(v)}")
    for k in ks:
        for r in keep[k]:
            if r["off"] == "": continue
            m = max(float(r["off"]), FLOOR); x, y = X(float(r["D"])), Y(math.log10(m)); tip = f"solution {k}, D {r['D']}: {r['off']}"; n += 1
            if float(r["off"]) <= 3 * number(r["stored_error"]) / float(r["solved"]) or m == FLOOR: s.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.2" fill="{G.SURFACE}" stroke="{C[k]}" stroke-width="1.8"><title>{tip}</title></circle>')
            else: G.marker(s, "circle", x, y, C[k], tip)
    h = G.footnote(s, ["Lines: large_d_period.py. Dots: hp/data/solutions_all_D.csv, compared in large_d_period_test.csv."], "derived with 45 and 49 harmonics", [], y2 + 426, "https://github.com/nmoinvaz/choptuik-large-d")
    return s.finish(h), n


if __name__ == "__main__":
    out = os.path.join(DATA, "large_d_period.svg"); text, n = draw("--mutate=drop" in sys.argv)
    if "--check" in sys.argv or "--mutate=drop" in sys.argv:
        ok = open(out).read() == text; print(("PASS" if ok else "FAIL") + f": {n} dots, the stored picture is {'the same' if ok else 'another one'}"); sys.exit(int(not ok))
    open(out, "w").write(text); print(f"{out}: {n} dots")
