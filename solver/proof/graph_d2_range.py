#!/usr/bin/env python3
"""The midpoint form of the control D2 against the box size, on the clean C^2 runs (proof/A_M2.md section 6.3, #300).

Reads the worst midpoint ratio |FD - mid| / (3 err + 1e-10 |FD|) from logs/A_M2_d2check_M<M>_<h>*.log (the first line of
`certify_M2.py d2check`), one point per clean box, and draws it against the box's outer half-width h, one line per M, with
the pass line at 1. The form compares the midpoint of the enclosure over the box with the finite differences at the
centre, so it passes only on small boxes. Stdlib only, the primitives of hp/data_graphs.py.

    python3 graph_d2_range.py [--out=f.svg] [--commit=HASH]      prints the table, writes the SVG
"""
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import INK, SERIES, Svg, axes, better_hint, callout, footnote, host_specs, legend, marker  # noqa: E402

# (M, h, log) of the clean boxes
BOXES = [(1, 1e-9, "A_M2_d2check_M1_1e-9_none.log"), (1, 1e-6, "A_M2_d2check_M1_1e-6.log"),
         (1, 1e-4, "A_M2_d2check_M1_1e-4.log"), (3, 1e-8, "A_M2_d2check_M3_1e-8.log"),
         (3, 1e-6, "A_M2_d2check_M3_1e-6.log"), (5, 1e-11, "A_M2_d2check_M5_1e-11.log"),
         (5, 1e-10, "A_M2_d2check_M5_1e-10.log"), (5, 1e-9, "A_M2_d2check_M5_1e-9.log")]


def pow10(v, kind):
    """tick label for a power of ten, empty for the 2 and 5 gridlines between them"""
    e = round(math.log10(v))
    if abs(v - 10.0 ** e) > 1e-9 * v:
        return ""
    return f"1e{e}" if kind == "e" else f"{v:g}"


def ratio(log):
    first = open(os.path.join(HERE, "logs", log), encoding="utf-8").readline()
    return float(re.search(r"worst midpoint ratio ([0-9.e+-]+),", first).group(1))


def main():
    opts = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    rows = [(M, h, ratio(log), log) for M, h, log in BOXES]
    print(f"{'M':>2} {'h':>8} {'midpoint ratio':>15}  passes (<= 1)  log")
    for M, h, r, log in rows:
        print(f"{M:2d} {h:8.0e} {r:15.3g}  {'yes' if r <= 1 else 'NO ':>13}  logs/{log}")
    svg = Svg(780)
    W, X0, Y0, PH = 560, 90, 70, 300
    svg.text(16, 24, "D2's midpoint form passes only on small boxes", size=14, fill=INK, weight="bold")
    svg.text(16, 42, "worst |FD - midpoint| / (3 err + 1e-10 |FD|) of the clean C² runs, against the box's outer half-width",
             size=11)
    xmap, ymap = axes(svg, X0, Y0, W, PH, (1e-11, 1e-3, "log"), (1e-3, 1e3, "log"), "outer half-width h of the box (parameter units)",
                      "midpoint ratio (lower is closer to the finite differences)",
                      xfmt=lambda v: pow10(v, "e"), yfmt=lambda v: pow10(v, "g"))
    # the pass line at 1
    svg.line(X0, ymap(1.0), X0 + W, ymap(1.0), INK, 1.5)
    svg.text(X0 + W - 4, ymap(1.0) - 6, "must be ≤ 1", size=11, fill=INK, anchor="end", weight="bold")
    items = []
    for slot, M in enumerate((1, 3, 5)):
        pts = [(h, r) for m, h, r, _ in rows if m == M]
        color = SERIES[slot]
        path = " ".join(f"{'M' if i == 0 else 'L'}{xmap(h):.1f} {ymap(r):.1f}" for i, (h, r) in enumerate(pts))
        svg.add(f'<path d="{path}" fill="none" stroke="{color}" stroke-width="1.5"/>')
        for h, r in pts:
            marker(svg, "circle", xmap(h), ymap(r), color, f"M = {M}, h = {h:.0e}: ratio {r:.3g}")
        items.append((f"M = {M}", color))
    legend(svg, X0 + W, Y0 - 14, items)
    for M, h, r, _ in rows:
        if (M, h) == (5, 1e-10):
            callout(svg, xmap(h), ymap(r), f"certified box: {r:.3g}", dx=14, dy=-70)
        if (M, h) == (3, 1e-6):
            callout(svg, xmap(h), ymap(r), f"M = 3, h = 1e-6 fails: {r:.3g}", dx=-34, dy=-28)
    better_hint(svg, X0, Y0, W, PH, "right", label="closer", reverse=True)
    body = Y0 + PH + 44
    height = footnote(svg, ["certify_M2.py d2check, logs/A_M2_d2check_M*.log" + (f" at {opts['commit']}" if "commit" in opts else ""),
                            "python-flint 0.9.0, FLINT 3.6.0", "box half-widths from the log names"],
                      host_specs(), ["dh370 was shared with other jobs while the boxes were built (load about 9)"], body,
                      repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    out = opts.get("out", os.path.join(HERE, "d2_midpoint_range.svg"))
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(svg.finish(height))
    print("wrote", out)


if __name__ == "__main__":
    main()
