#!/usr/bin/env python3
"""The D at which each pair of light rings ends, for solutions 1 to 4.

    ring_map_ends_plot.py --out=ring_map_ends.svg [--fourth=ring_map_fourth_ends.csv] [--check] [--mutate=shift]

One row per solution, D on the x axis, one mark for the end of each pair, coloured by the pair's rank (last, second, ...).
Solutions 1 to 3: `ring_map_merger.csv`.  Solution 4: its last pair is the `real3` column of the row `stored` of
`ring_map_fourth_ends.csv` (written by `ring_map_fourth.py ends`), its further pairs are the end rows (s = 1) of
`ring_resonance_further.csv`, `_m2` and `_m3` (m = 1, 2, 3), ranked by D below the last one.  Prints the table that is drawn.

--check compares every drawn D with its source file, once as drawn and once from the SVG's own titles, and exits 1 on a miss.
--mutate=shift moves solution 4's last end by 0.01 in the drawing only, which --check must catch (exit 1); it writes nothing.  Standard library only."""
import csv, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G

KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
RANK = ["last", "second", "third", "fourth"]
FURTHER = ["ring_resonance_further.csv", "ring_resonance_further_m2.csv", "ring_resonance_further_m3.csv"]


def read():
    """rows (solution, rank, D) from the source files"""
    rows = []
    with open(os.path.join(HERE, "ring_map_merger.csv")) as h:
        for r in csv.DictReader(h):
            rows.append((int(r["solution"]), RANK.index(r["pair"]), float(r["D_meet"])))
    with open(os.path.join(HERE, KW.get("fourth", "ring_map_fourth_ends.csv"))) as h:
        rows.append((4, 0, float(next(r for r in csv.DictReader(h) if r["set"] == "stored")["real3"])))
    for i, f in enumerate(FURTHER):
        with open(os.path.join(HERE, f)) as h:
            rows.append((4, i + 1, float(next(r for r in csv.DictReader(h) if r["row"] == "end" and float(r["s"]) == 1)["D"])))
    return sorted(rows)


def draw(rows):
    shift = 0.01 if KW.get("mutate") == "shift" else 0.0
    svg = G.Svg(900, surface="#ffffff")
    y = G.caption(svg, 16, 26, "Where each pair of light rings ends",
                  "One mark per pair, at the D where its two rings meet. Solution 4's second to fourth pairs are the resonances m = 1, 2, 3. Pairs that end below D = 3.1 are left out.")
    x0, w, h = 90, 760, 230
    X, Y = G.axes(svg, x0, y + 10, w, h, (3.1, 4.0), (0.5, 4.5), "D of the end of the pair", "solution",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}" if abs(v - round(v)) < 1e-9 else "")
    last = [(s, d + (shift if s == 4 else 0.0)) for s, k, d in rows if k == 0]
    svg.add('<polyline fill="none" stroke="' + G.INK_SOFT + '" stroke-width="1.2" stroke-dasharray="4 3" points="' + " ".join(f"{X(d):.1f},{Y(s):.1f}" for s, d in last) + '"/>')
    for s, k, d in rows:
        dd = d + (shift if (s == 4 and k == 0) else 0.0)
        G.marker(svg, "circle", X(dd), Y(s), G.SERIES[k], f"solution {s}, {RANK[k]} pair: D {d:.5f}")
    G.legend(svg, x0 + w, y - 8, [(f"{RANK[k]} pair", G.SERIES[k]) for k in range(4)])
    dl = [d for _, d in last]
    for (s, d), step in zip(last[1:], [b - a for a, b in zip(dl, dl[1:])]):
        svg.text(X(d) + 10, Y(s) - 9, f"step {step:.4f}", size=10, fill=G.INK_SOFT, tabular=True)
    G.callout(svg, X(last[-1][1]), Y(4), f"D {rows[[r[:2] for r in rows].index((4, 0))][2]:.4f}", dx=-30, dy=-26)
    hgt = G.footnote(svg, ["ring_map_merger.csv", "ring_map_fourth_ends.csv", "ring_resonance_further*.csv"], None, [], y + 10 + h + 50,
                     "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(hgt)


def check(rows, text):
    """the drawn titles against the source files: same set, same D to the digits shown"""
    got = {(int(a), RANK.index(b)): float(c) for a, b, c in re.findall(r"solution (\d), (\w+) pair: D ([0-9.]+)", text)}
    want = {(s, k): d for s, k, d in rows}
    bad = [(k, want[k], got.get(k)) for k in want if k not in got or abs(got[k] - want[k]) > 6e-6]
    print(f"check: {len(want)} pairs, {len(got)} drawn, {len(bad)} off" + "".join(f"\n  {b}" for b in bad))
    # the marks themselves: read the circle centres back from the SVG and compare with the D of the title
    pts = re.findall(r'<circle cx="([0-9.]+)" cy="[0-9.]+" r="5.5" fill="#[0-9a-f]+" stroke="#ffffff" stroke-width="2"/><title>solution (\d), (\w+) pair: D ([0-9.]+)', text)
    if len(pts) != len(want):
        print(f"check: {len(pts)} marks found for {len(want)} pairs"); return False
    if pts:
        xa = [(float(cx), float(d)) for cx, _, _, d in pts]; (c0, d0), (c1, d1) = min(xa, key=lambda t: t[1]), max(xa, key=lambda t: t[1])
        scale = (c1 - c0) / (d1 - d0); off = [(s, k, abs((float(cx) - c0) / scale + d0 - float(d))) for cx, s, k, d in pts]
        far = [o for o in off if o[2] > 2e-3]
        print(f"check: marks at the D of their titles to {max(o[2] for o in off):.1e}; {len(far)} off by more than 2e-3")
        bad = bad + far
    return not bad


def main():
    rows = read()
    print("solution rank   D_end")
    for s, k, d in rows:
        print(f"{s:8d} {RANK[k]:6s} {d:.5f}")
    text = draw(rows)
    if "out" in KW:
        if KW.get("mutate") is None:
            with open(KW["out"], "w") as h:
                h.write(text)
            print("wrote", KW["out"])
    if KW.get("check"):
        sys.exit(0 if check(rows, text) else 1)


main()
