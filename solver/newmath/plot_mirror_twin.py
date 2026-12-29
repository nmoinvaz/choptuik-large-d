#!/usr/bin/env python3
"""mirror_twin.svg: why a growing rate L of an echoing solution has a twin at swing 2 omega - Im L (#1326; notes/CONNECTION_LAWS.md 8).

    python3 solver/newmath/plot_mirror_twin.py [--mutate=shift]

A disturbance is e^(L tau) times a function that repeats with the solution, so its swing is seen only once per half echo (Im L is fixed mod 2 omega, and its sign
is free).  The waves of swing s and 2 omega - s agree at every half echo.  Rates: pairs 4 and 7 of solution 15 in chain_high.csv.  --mutate=shift moves the twin
by 1% and must fail, exit 1."""
import csv, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G


def main():
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, "chain_high.csv"))) if r["solution"] == "15"]; w = float(rows[0]["omega"])
    s = next(float(r["swing"]) for r in rows if r["pair"] == "4"); m = next(float(r["swing"]) for r in rows if r["pair"] == "7")
    twin = (2 * w - s) * (1.01 if "--mutate=shift" in sys.argv else 1); wave = lambda q, t: math.cos(2 * math.pi * q / w * t); halves = [i / 2 for i in range(7)]
    gap = max(abs(wave(s, t) - wave(twin, t)) for t in halves); mid = max(abs(wave(s, t / 40) - wave(twin, t / 40)) for t in range(121)); own = abs(2 * w - m - m)
    print(f"solution 15, echo swing {w:.4f}: dot {s:.4f}, twin {twin:.4f}; at the half echoes they differ by {gap:.1e}, in between by up to {mid:.2f}; dot 7 is {own:.1e} from its twin")
    if gap > 1e-9 or mid < 0.5 or own > 1e-4: print("FAIL"); return 1
    svg = G.Svg(1000, surface="#ffffff"); BLUE, RED, INK, SOFT = G.SERIES[0], G.SERIES[1], G.INK, G.INK_SOFT
    y = G.caption(svg, 16, 26, "A dot and its mirror twin are one disturbance, written two ways", "The solution repeats itself. A disturbance on it can only be compared once per half echo: at the round dots.") + 22

    def row(top, title, low, high, notes):
        svg.text(16, top, title, size=15, weight="bold"); a, h = top + 22, 230
        X, Y = G.axes(svg, 64, a, 170, h, (0, 1), (0, 2 * w), "\u200b", "how fast it swings", xfmt=lambda v: "", yfmt=lambda v: f"{v:g}")
        svg.line(64, Y(w), 234, Y(w), INK, 1.4); svg.text(70, Y(w) - 7, "the mirror", size=12, fill=SOFT)
        if high is None: G.marker(svg, "circle", X(0.62), Y(low), BLUE, f"{low:.3f}")
        else:
            svg.add(f'<line x1="{X(0.62):.1f}" y1="{Y(low):.1f}" x2="{X(0.62):.1f}" y2="{Y(high):.1f}" stroke="{SOFT}" stroke-width="1" stroke-dasharray="3 4"/>')
            G.marker(svg, "circle", X(0.62), Y(high), RED, f"{high:.3f}"); G.marker(svg, "circle", X(0.62), Y(low), BLUE, f"{low:.3f}")
            svg.text(X(0.62) + 12, Y(high) + 4, "twin", size=12, fill=RED); svg.text(X(0.62) + 12, Y(low) + 4, "dot", size=12, fill=BLUE)
        U, V = G.axes(svg, 320, a, 650, h, (0, 3), (-1.25, 1.25), "time, in echoes of the solution", "\u200b", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "")
        for q, c, wd in ([(high, RED, 1.8)] if high else []) + [(low, BLUE, 2.4)]:
            svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="{wd}" points="' + " ".join(f"{U(t / 200):.1f},{V(wave(q, t / 200)):.1f}" for t in range(601)) + '"/>')
        for t in halves: svg.add(f'<circle cx="{U(t):.1f}" cy="{V(wave(low, t)):.1f}" r="6" fill="{INK}" stroke="{G.SURFACE}" stroke-width="2"/>')
        for i, n in enumerate(notes): svg.text(320, a + h + 58 + 20 * i, n, size=13)
        return a + h + 58 + 20 * len(notes) + 26

    y = row(y, "Dot 4 of solution 15 and its twin", s, twin, ["The slow blue wave and the fast orange one meet at every round dot, so there they look the same.",
                                                                "In between, the solution's own echo makes up the difference. So both dots stand for the same disturbance."])
    y = row(y, "Dot 7: a dot on the mirror is its own twin", m, None, ["It swings exactly in step with the echo, up and down once per echo. There is only one way to write it."])
    h = G.footnote(svg, ["Growth left out; solver/newmath/plot_mirror_twin.py; chain_high.csv"], None, [], y - 6, "https://github.com/nmoinvaz/choptuik-large-d")
    print("PASS"); open(os.path.join(HERE, "mirror_twin.svg"), "w").write(svg.finish(h)); print("wrote mirror_twin.svg, height", h); return 0


sys.exit(main())
