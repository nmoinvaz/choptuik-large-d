"""
The echoing solutions at D = infinity by number, with the forecast to solution 100, and the scalar field at the center
of three of them (#1326).

    plot_ladder_inf.py forecast            data/ladder_inf_forecast.csv: omega of solutions 17 to 100 by four forms
        fitted to solutions 2 to 14 (runs ladder_law_tail.py)
    plot_ladder_inf.py center N.txt ...    data/ladder_inf_center.csv: the center's harmonics of the states nN.txt of
        ladder_climb.py
    plot_ladder_inf.py                     data/ladder_inf.svg, and the plotted numbers
"""

import csv
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
D = f"{HERE}/data"
sys.path.insert(0, f"{HERE}/../../hp")
import data_graphs as G

FORMS = ("zigzag, 6", "tail, 6", "plain, 6", "plain, 8")
FIRST, LAST = 17, 100


def forecast():
    t = subprocess.run(
        [sys.executable, f"{HERE}/ladder_law_tail.py", "forms", "--first=2", "--last=14", f"--to={LAST}"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    F = {}
    for n, f, w in re.findall(r"^ *(\d+)  (\w+, \d) +omega ([\d.]+)", t, re.M):
        F.setdefault(int(n), {})[f] = w
    rows = [[n] + [F[n][f] for f in FORMS] for n in range(FIRST, LAST + 1)]
    with open(f"{D}/ladder_inf_forecast.csv", "w", newline="") as o:
        csv.writer(o, lineterminator="\n").writerows(
            [["solution"] + ["omega_" + f.replace(", ", "_") for f in FORMS]] + rows
        )


def center(paths):
    import ladder_climb as c

    rows = [["solution", "M", "J", "omega", "harmonic", "re", "im"]]
    for p in paths:
        n = re.search(r"n(\d+)\.txt$", p)[1]
        M, J, a, w, Y, Z = c.read(p)
        s = math.sqrt(2) / w * abs(Y[0, 0]) / Y[0, 0]
        rows += [
            [n, M, J, f"{w:.12f}", 2 * i + 1, f"{(y * s).real:.10f}", f"{(y * s).imag:.10f}"]
            for i, y in enumerate(Y[0])
            if abs(y * s) > 1e-9
        ]
    with open(f"{D}/ladder_inf_center.csv", "w", newline="") as o:
        csv.writer(o, lineterminator="\n").writerows(rows)


def draw():
    S = {int(r["solution"]): float(r["Delta"]) for r in csv.DictReader(open(f"{D}/ladder_law_states.csv"))}
    R = list(csv.reader(open(f"{D}/ladder_inf_forecast.csv")))[1:]
    svg = G.Svg(860)
    x, w = 70, 760
    y = G.caption(
        svg,
        16,
        26,
        "The echoing solutions at infinite dimension",
        "Dots are solved. The line is the forecast of the form that misses least so far; the band runs over the four "
        "forms tried, all fitted to solutions 2 to 14.",
    )
    xm, ym = G.axes(
        svg,
        x,
        y,
        w,
        330,
        (0, 100),
        (0, 1.8),
        "number of the solution",
        "echo period Δ at D = ∞",
        xfmt=lambda v: f"{v:g}",
        yfmt=lambda v: f"{v:.1f}",
    )
    P = [(int(r[0]), [2 * math.pi / float(q) for q in r[1:]]) for r in R]
    band = [(xm(n), ym(max(v))) for n, v in P] + [(xm(n), ym(min(v))) for n, v in reversed(P)]
    svg.add(
        '<polygon points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in band) + f'" fill="{G.SERIES[1]}" opacity="0.3"/>'
    )
    svg.add(
        '<polyline points="'
        + " ".join(f"{xm(n):.1f},{ym(v[0]):.1f}" for n, v in P)
        + f'" fill="none" stroke="{G.SERIES[1]}" stroke-width="2"/>'
    )
    for n, d in sorted(S.items()):
        G.marker(svg, "circle", xm(n), ym(d), G.SERIES[0], f"solution {n}: Δ {d:.6f}")
    G.legend(svg, x + w, 26, [("solved", G.SERIES[0]), ("forecast", G.SERIES[1])])
    m = max(S)
    G.callout(svg, xm(m), ym(S[m]), f"solution {m}: {S[m]:.4f}", 30, -60)
    e = P[-1][1]
    svg.text(xm(100) - 4, ym(max(e)) - 26, f"solution 100: {min(e):.3f} to {max(e):.3f}", 11, G.INK, "end", "bold")
    C = {}
    for r in csv.DictReader(open(f"{D}/ladder_inf_center.csv")):
        C.setdefault(int(r["solution"]), []).append(
            (float(r["omega"]), int(r["harmonic"]), complex(float(r["re"]), float(r["im"])))
        )
    y = G.caption(
        svg,
        16,
        y + 330 + 74,
        "The scalar field at the center, for three of them",
        "Later solutions swing faster and wider, and toward a zigzag. The span is one echo of solution 1. Time runs "
        "to the right, toward the collapse at t = 0.",
    )
    span = S[1]
    xm, ym = G.axes(
        svg,
        x,
        y,
        w,
        260,
        (0, span),
        (-2, 2),
        "log time before the collapse, −ln|t|",
        "scaled scalar field φ",
        xfmt=lambda v: f"{v:g}",
        yfmt=lambda v: f"{v:g}",
    )

    def f(H, s):
        return sum((c * complex(math.cos(h * o * s), math.sin(h * o * s))).imag / h for o, h, c in H)

    col = [G.SERIES[0], G.SERIES[2], G.SERIES[1]]
    for (n, H), k in zip(sorted(C.items()), col):
        svg.add(
            '<polyline points="'
            + " ".join(f"{xm(span * i / 600):.1f},{ym(f(H, span * i / 600)):.1f}" for i in range(601))
            + f'" fill="none" stroke="{k}" stroke-width="2"/>'
        )
    G.legend(svg, x + w, y - 46, [(f"solution {n}", k) for n, k in zip(sorted(C), col)])
    h = G.footnote(
        svg,
        ["solver/inner_conv/data/ladder_law_states.csv, ladder_inf_forecast.csv, ladder_inf_center.csv"],
        None,
        ["Solutions 1 to 11 have 6 decimals of \u0394 or more, 12 to 17 have 3 or 4; no forecast is proved"],
        y + 260 + 40,
        "https://github.com/nmoinvaz/choptuik-large-d",
    )
    open(f"{D}/ladder_inf.svg", "w").write(svg.finish(h))
    print("solution  Delta")
    [print(f"{n:8d}  {d:.6f}") for n, d in sorted(S.items())]
    [print(f"{n:8d}  {v[0]:.4f}   forecast, range {min(v):.4f} to {max(v):.4f}") for n, v in P if n % 10 == 0]


if __name__ == "__main__":
    v = sys.argv[1:]
    sys.argv = sys.argv[:1]
    if v[:1] == ["forecast"]:
        forecast()
    elif v[:1] == ["center"]:
        center(v[1:])
    else:
        draw()
