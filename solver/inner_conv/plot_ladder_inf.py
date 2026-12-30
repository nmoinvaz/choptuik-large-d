"""
The echoing solutions at D = infinity by number, with the forecasts to solution 125, and the scalar field at the center
of three of them (#1326).

    plot_ladder_inf.py forecast            data/ladder_inf_forecast.csv: omega of solutions 51 to 100 by eight forms
        fitted to solutions 15 to 50, committed before 51 was solved (from ladder_law_next_forecast_15_50.csv)
    plot_ladder_inf.py center N.txt ...    data/ladder_inf_center.csv: the center's harmonics of the states nN.txt of
        ladder_climb.py
    plot_ladder_inf.py beyond [--mutate]   data/ladder_inf_beyond.csv: the period from 100 to 100,000 by
        omega^2 = STEP n + b sqrt(n) + c, b and c fitted to solutions 50 to 100. First the same fit to 25 to 50 must
        give 55 to 100 to 2e-4, else exit 1 and no table (--mutate: a STEP 10% higher must fail)
    plot_ladder_inf.py                     data/ladder_inf.svg, and the plotted numbers
"""

import csv
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
D = f"{HERE}/data"
sys.path.insert(0, f"{HERE}/../../hp")
import data_graphs as G

STEP = 1.89506  # growth of omega^2 per solution in the derived law, notes/LIMIT_CURVE_SECOND.md


def forecast():
    F = {}
    for r in list(csv.reader(open(f"{D}/ladder_law_next_forecast_15_50.csv")))[1:]:
        F.setdefault(int(r[0]), {})[r[1]] = r[2]
    forms = list(F[min(F)])
    rows = [["solution"] + ["omega_" + f.replace(" ", "_") for f in forms]]
    with open(f"{D}/ladder_inf_forecast.csv", "w", newline="") as o:
        csv.writer(o, lineterminator="\n").writerows(rows + [[n] + [F[n][f] for f in forms] for n in sorted(F)])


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


def growth(S, ns, step=STEP):
    """omega^2 = step n + b sqrt(n) + c by least squares over the solutions ns, as a function that gives the period"""
    y = [(2 * math.pi / S[n]) ** 2 - step * n for n in ns]
    q = [math.sqrt(n) for n in ns]
    mq, my = sum(q) / len(q), sum(y) / len(y)
    b = sum((u - mq) * (v - my) for u, v in zip(q, y)) / sum((u - mq) ** 2 for u in q)
    return b, my - b * mq, lambda n: 2 * math.pi / math.sqrt(step * n + b * math.sqrt(n) + my - b * mq)


def beyond(bad):
    S = {int(r["solution"]): float(r["Delta"]) for r in csv.DictReader(open(f"{D}/ladder_law_states.csv"))}
    step = STEP * (1.1 if bad else 1)
    _, _, f = growth(S, [n for n in S if 25 <= n <= 50], step)
    miss = max(abs(f(n) - S[n]) for n in S if 50 < n <= 100)
    print(f"{'ok  ' if miss < 2e-4 else 'FAIL'} fitted to 25 to 50, the period of 55 to 100 is off by at most {miss:.1e}")
    if miss >= 2e-4:
        sys.exit(1)
    b, c, f = growth(S, [n for n in S if 50 <= n <= 100], step)
    print(f"omega^2 = {step} n + {b:.4f} sqrt(n) + {c:.4f}, fitted to 50 to 100")
    N = sorted({round(10 ** (2 + i / 20)) for i in range(61)} | {110, 125, 150, 175, 200, 250, 300, 400, 500, 1000, 2000, 5000})
    with open(f"{D}/ladder_inf_beyond.csv", "w", newline="") as o:
        csv.writer(o, lineterminator="\n").writerows([["solution", "Delta"]] + [[n, f"{f(n):.6f}"] for n in N])
    [print(f"{n:8d}  {f(n):.4f}") for n in (200, 500, 2000, 100000)]


def draw():
    S = {int(r["solution"]): float(r["Delta"]) for f in ("ladder_law_states.csv", "ladder_inf_high.csv") for r in csv.DictReader(open(f"{D}/{f}"))}
    B = {int(r["solution"]): float(r["Delta"]) for r in csv.DictReader(open(f"{D}/ladder_inf_beyond.csv"))}
    R = list(csv.reader(open(f"{D}/ladder_inf_forecast.csv")))[1:]
    svg = G.Svg(860)
    x, w = 70, 760
    y = G.caption(
        svg,
        16,
        26,
        "The echoing solutions at infinite dimension",
        "Dots are solved: 1 to 50, every fifth to 100, then 110 and 125. The line is a forecast, fixed before 51 was "
        "solved, and from 100 on before 110 was.",
    )
    xm, ym = G.axes(
        svg,
        x,
        y,
        w,
        330,
        (0, 130),
        (0, 1.8),
        "number of the solution",
        "echo period Δ at D = ∞",
        xfmt=lambda v: f"{v:g}",
        yfmt=lambda v: f"{v:.1f}",
    )
    P = [(int(r[0]), [2 * math.pi / float(q) for q in r[1:]]) for r in R] + [(n, [B[n]]) for n in sorted(S) if n > 100]
    svg.add(
        '<polyline points="'
        + " ".join(f"{xm(n):.1f},{ym(v[0]):.1f}" for n, v in P)
        + f'" fill="none" stroke="{G.SERIES[1]}" stroke-width="2"/>'
    )
    for n, d in sorted(S.items()):
        G.marker(svg, "circle", xm(n), ym(d), G.SERIES[0], f"solution {n}: Δ {d:.6f}")
    G.legend(svg, x + w, 26, [("solved", G.SERIES[0]), ("forecast", G.SERIES[1])])
    m = max(S)
    f0 = dict(P)[m][0]
    G.callout(svg, xm(m), ym(S[m]), f"solution {m}: {S[m]:.4f}, forecast {f0:.4f}", -70, -60)
    y = G.caption(
        svg,
        16,
        y + 330 + 74,
        "The limit is zero, by our law",
        "The same dots on a wider scale. Dashed: an estimate. Far out, (2π/Δ)² grows by the same 1.895 for each solution, by "
        "our law.",
    )
    xm, ym = G.axes(
        svg,
        x,
        y,
        w,
        260,
        (1, 100000, "log"),
        (0, 1.8),
        "number of the solution",
        "echo period Δ at D = ∞",
        xfmt=lambda v: f"{v:,.0f}" if f"{v:.0f}"[0] == "1" else "",
        yfmt=lambda v: f"{v:.1f}",
    )
    svg.add(
        '<polyline points="'
        + " ".join(f"{xm(n):.1f},{ym(d):.1f}" for n, d in sorted(B.items()))
        + f'" fill="none" stroke="{G.SERIES[1]}" stroke-width="2" stroke-dasharray="6 5"/>'
    )
    for n, d in sorted(S.items()):
        svg.add(
            f'<circle cx="{xm(n):.1f}" cy="{ym(d):.1f}" r="4" fill="{G.SERIES[0]}"><title>solution {n}: Δ {d:.6f}</title></circle>'
        )
    G.legend(svg, x + w, y - 46, [("solved", G.SERIES[0]), ("estimate, not solved", G.SERIES[1])])
    G.callout(svg, xm(2000), ym(B[2000]), f"solution 2,000: about {B[2000]:.1f}", -40, -60)
    y -= 70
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
        ["solver/inner_conv/data/ladder_law_states.csv, ladder_inf_high.csv, _forecast.csv, _beyond.csv, _center.csv"],
        None,
        ["Every solved \u0394 stands to 5 decimals or more when harmonics or powers are added; no forecast or limit is proved"],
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
    elif v[:1] == ["beyond"]:
        beyond("--mutate" in v)
    else:
        draw()
