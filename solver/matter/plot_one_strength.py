#!/usr/bin/env python3
"""plot_one_strength.py [--check] [--mutate=drop]: data/one_strength_peaks.svg, the peak of every half echo against its number,
one line per tuned family (one_strength_table.py; #1331), with the levels of solutions 1 and 2.  --check compares the stored picture with a new
one, keeping the stored picture's machine line, and exits 1 when they differ (--mutate=drop leaves one point out).  Stdlib only."""
import csv
import html
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402

DATA = os.path.join(HERE, "data")
REPO = "https://github.com/nmoinvaz/choptuik-large-d"


def load(drop=False):
    fam = {}
    for r in csv.DictReader(open(os.path.join(DATA, "one_strength_peaks.csv"))):
        if r["end"] == "lo" and r["tag"] != "long":
            fam.setdefault((r["family"], r["tag"]), []).append((int(r["k"]), float(r["peak"])))
    if drop:
        fam[sorted(fam)[0]].pop()
    return fam


SOURCE = "one_strength.py J 80"


def stored_machine(svg):
    """the machine line of a stored picture: the first footnote line, unless that line is already the sources"""
    m = re.search(r'<text x="16.0" [^>]*font-size="10"[^>]*>([^<]*)</text>', svg)
    line = html.unescape(m[1]) if m else ""
    return "" if line.startswith(SOURCE) else line


def draw(drop=False, machine=None):
    fam = load(drop)
    keys = sorted(fam)
    lv1 = next(p for k, p in fam[next(k for k in keys if k[0].startswith("s1"))] if k == 1)
    lv2 = next(p for k, p in fam[next(k for k in keys if k[0].startswith("s2"))] if k == 1)
    s = G.Svg(900)
    y0 = G.caption(s, 60, 30, "Peak of every half echo, one line per tuned family",
                   "Data of solution 1 (one family) and of solution 2 (three families) tuned in double-double; a plain pulse tuned in float64. Lower end of the final bracket.")
    kmax = max(k for v in fam.values() for k, _ in v)
    X, Y = G.axes(s, 90, y0 + 10, 640, 330, (1, kmax + 1), (0, .5), "number of the half echo", "peak of 1 - g",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for lv, name in ((lv1, "solution 1"), (lv2, "solution 2")):
        s.add(f'<line x1="{X(1):.1f}" y1="{Y(lv):.1f}" x2="{X(kmax + 1):.1f}" y2="{Y(lv):.1f}" stroke="{G.INK_SOFT}" stroke-dasharray="5 4"/>')
        s.text(X(kmax + 1) + 6, Y(lv) + 4, f"{name}: {lv:g}", size=11)
    n = 0
    k1 = next(k for k in keys if k[0].startswith("s1"))
    for i, key in enumerate(keys):
        pts = [(k, min(p, .5)) for k, p in fam[key]]
        path = " ".join(f"{'M' if j == 0 else 'L'}{X(k):.1f} {Y(p):.1f}" for j, (k, p) in enumerate(pts))
        s.add(f'<path d="{path}" fill="none" stroke="{G.SERIES[i]}" stroke-width="1.5"/>')
        for k, p in pts:
            G.marker(s, "circle", X(k), Y(p), G.SERIES[i], f"{key[0]} {key[1]}, half echo {k}: peak {p:g}")
            n += 1
    G.legend(s, 890, y0 + 14, [(f"{k[0]} {k[1]}", G.SERIES[i]) for i, k in enumerate(keys)])
    G.callout(s, X(5), Y(dict(fam[k1]).get(5, .05)), "tuning stops helping", dx=40, dy=-40)
    h = G.footnote(s, [SOURCE + ", c .25, d .05: s1, s2 fix --dd=1 (past light cone edge); plain_pulse ray, float64 (light-ray edge, collapse at 1 - g > .7); data/one_strength_peaks.csv"],
                   G.host_specs() if machine is None else machine, ["peaks above .5 are drawn at .5", "plain_pulse: bracket width 2.8e-11 is below the float64 noise (1e-8 in p)"], y0 + 400, REPO)
    return s.finish(h), n, keys


if __name__ == "__main__":
    out = os.path.join(DATA, "one_strength_peaks.svg")
    check = "--check" in sys.argv or "--mutate=drop" in sys.argv
    text, n, keys = draw("--mutate=drop" in sys.argv, stored_machine(open(out).read()) if check else None)
    for k in keys:
        print(k, [f"{p:g}" for _, p in load()[k]])
    if check:
        ok = open(out).read() == text
        print(("PASS" if ok else "FAIL") + f": {n} points, the stored picture is {'the same' if ok else 'another one'}")
        sys.exit(int(not ok))
    open(out, "w").write(text)
    print(f"{out}: {n} points")
