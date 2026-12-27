#!/usr/bin/env python3
"""The list of echoing solutions at D = infinity and its law, in four panels (notes/LADDER_LAW.md).

    python3 plot_ladder_law.py [--out=FILE]
draws data/ladder_law.svg from data/ladder_law_states.csv, data/ladder_law_shapes.csv and
data/ladder_law_forms_forecast_2_20.csv.
"""

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import ladder_law as law  # noqa: E402
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, caption, footnote, host_specs, marker, text_width  # noqa: E402

OUT = next((a[6:] for a in sys.argv if a.startswith("--out=")), f"{HERE}/data/ladder_law.svg")
rows = lambda n: list(csv.DictReader(open(f"{HERE}/data/{n}.csv")))
S = {
    int(r["solution"]): {q: float(r[q]) for q in ("omega", "A", "k", "half_mean_F2", "M")}
    for r in rows("ladder_law_states")
}
H = {}
for r in rows("ladder_law_shapes"):
    H.setdefault(int(r["solution"]), []).append((int(r["harmonic"]), float(r["kappa_t_over_omega_cosine_coefficient"])))
F = {}
for r in list(csv.reader(open(f"{HERE}/data/ladder_law_forms_forecast_2_20.csv")))[1:]:
    F.setdefault(r[1], {})[int(r[0])] = (float(r[2]), float(r[3]))
KINF, last = law.brentq(lambda k: law.action(k)[0].real, 0.02, 0.04, xtol=1e-10), max(S)
W, PW, PH, X0, X1 = 1000, 370, 250, 80, 580
svg = Svg(W)
svg.text(
    24,
    34,
    "The list of echoing solutions at D = \u221e, and two forms of a law that both failed",
    size=18,
    fill=INK,
    weight=600,
)


def line(xm, ym, pts, color, dash=False, w=2):
    for i, ((a, b), (c, d)) in enumerate(zip(pts, pts[1:])):
        if not dash or i % 4 < 2:
            svg.line(xm(a), ym(b), xm(c), ym(d), color, w)


def key(right, y, items):
    """marks and labels in one row that ends at `right`"""
    x = right - sum(text_width(t, 11) * 0.88 + 30 for t, _, _ in items) + 14
    for label, color, form in items:
        marker(svg, form, x, y - 4, color, label)
        svg.text(x + 10, y, label, size=11, fill=INK)
        x += text_width(label, 11) * 0.88 + 30


def shape(k, N=200):
    """kappa |t|/omega of the separable solution over half a period from its largest value: g'' = -B sinh 2 phi, g = "
    "phi'"""
    a, B = map(float, law.shape(k))
    s = law.solve_ivp(
        lambda t, y: [y[1], -B * math.sinh(2 * y[0])],
        [0, math.pi],
        [0, math.sqrt(a - B)],
        rtol=1e-11,
        atol=1e-12,
        t_eval=[i * math.pi / N for i in range(N + 1)],
    )
    return [(i / N / 2, v) for i, v in enumerate(s.y[1])]


y = 96
caption(
    svg,
    X0 - 56,
    y - 22,
    f"1  Frequency of the solutions 1 to {last}",
    "all to 50, every fifth above; the period of the echo is \u0394 = 2\u03c0/\u03c9",
)
xm, ym = axes(
    svg,
    X0,
    y,
    PW,
    PH,
    (0, last + 1),
    (3, math.ceil(S[last]["omega"]) + 1),
    "number n of the solution",
    "frequency \u03c9",
)
for n, s in sorted(S.items()):
    marker(svg, "circle", xm(n), ym(s["omega"]), SERIES[0], f"solution {n}: omega {s['omega']:.5f}, M {s['M']:.0f}")
key(
    X0 + PW,
    y + PH - 14,
    [("solved", SERIES[0], "circle")],
)

caption(
    svg,
    X1 - 56,
    y - 22,
    "2  Shape of the center over half a period",
    "\u03ba|t|/\u03c9 on the slice s = 0; the shape tends to the curve k = 0.0273",
)
xm, ym = axes(svg, X1, y, PW, PH, (0, 0.5), (-2.6, 2.6), "phase \u03d1/2\u03c0", "\u03ba|t|/\u03c9")
for c, n in zip(SERIES, [q for q in (1, 4, 14, last) if q in H][:3]):
    line(xm, ym, [(i / 200, sum(v * math.cos(m * math.pi * i / 100) for m, v in H[n])) for i in range(101)], c)
line(xm, ym, shape(KINF), INK_SOFT, dash=True, w=1.5)
shown = [(f"n = {n}", c, "circle") for c, n in zip(SERIES, [q for q in (1, 4, 14, last) if q in H][:3])]
key(X1 + PW, y + 14, shown + [("n \u2192 \u221e (dashed)", INK_SOFT, "circle")])

y = 96 + PH + 110
caption(
    svg,
    X0 - 56,
    y - 22,
    "3  Forecast minus solved frequency",
    "form and number of its constants, fitted to 2 to 20 before 21 was solved",
)
D = {
    f: {n: v[0] - S[n]["omega"] for n, v in p.items() if n in S}
    for f, p in F.items()
    if f in ("zigzag 6", "tail 6", "plain 6", "plain 8")
}
top = max(abs(v) for p in D.values() for v in p.values()) * 1.25
xm, ym = axes(
    svg, X0, y, PW, PH, (20, last + 1), (-top, top), "number n of the solution", "forecast \u2212 solved \u03c9"
)
svg.line(X0, ym(0), X0 + PW, ym(0), INK_SOFT, 1.5)
FORMS = [
    ("zigzag 6", "zigzag 6", "circle"),
    ("tail 6", "tail 6", "square"),
    ("plain 6", "quadratics 6", "diamond"),
    ("plain 8", "cubics 8", "triangle"),
]
for c, (f, name, form) in zip(SERIES, FORMS):
    line(xm, ym, sorted(D[f].items()), c, w=1.5)
    for n, v in sorted(D[f].items()):
        marker(svg, form, xm(n), ym(v), c, f"{name}, solution {n}: {v:+.5f}")
key(X0 + PW, y + 14, [(name, c, form) for c, (_, name, form) in zip(SERIES, FORMS)])

G = {n: law.conditions(s["k"], s["omega"])[1] for n, s in S.items()}
before = {b: a for a, b in zip(sorted(S), sorted(S)[1:]) if a > 1}
st = {b: (G[b] - G[a]) / (b - a) - 2 * math.pi for b, a in before.items()}
caption(
    svg,
    X1 - 56,
    y - 22,
    "4  Phase between neighbors, minus 2\u03c0",
    "zigzag form, nothing fitted, mean over the gap above 50; the law says it tends to 0",
)
xm, ym = axes(
    svg, X1, y, PW, PH, (0, last + 1), (0, 0.2), "number n of the solution", "phase step \u2212 2\u03c0 (radians)"
)
line(xm, ym, [((n + before[n]) / 2, v) for n, v in sorted(st.items())], SERIES[0], w=1.5)
for n, v in sorted(st.items()):
    marker(svg, "circle", xm((n + before[n]) / 2), ym(v), SERIES[0], f"from {before[n]} to {n}: {v:+.4f}")
MS = " to ".join(f"{f(S[n]['M'] for n in S):.0f}" for f in (min, max))
bot = footnote(
    svg,
    [
        f"States: ladder_newton.cpp of 645e0ec79, the convergent center series at D = \u221e ({MS} harmonics). Law: "
        "ladder_law.py, ladder_law_tail.py, notes/LADDER_LAW.md"
    ],
    host_specs(),
    [],
    y + PH + 50,
    "https://github.com/nmoinvaz/choptuik-large-d",
)
open(OUT, "w").write(svg.finish(bot))
print("  n   omega     zigzag 6  tail 6    plain 6   plain 8   phase step - 2 pi")
for n in sorted(S):
    print(
        f"{n:3d}  {S[n]['omega']:.5f}  "
        + "  ".join(
            f"{D[f][n]:+.5f}" if n in D[f] else "       -" for f in ("zigzag 6", "tail 6", "plain 6", "plain 8")
        )
        + (f"  {st[n]:+.4f}" if n in st else "")
    )
