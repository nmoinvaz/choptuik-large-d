#!/usr/bin/env python3
"""no_echo_lower.py: the growing modes of a solution without an echo at D = infinity from the solutions below it (notes/NO_ECHO_LOWER.md, #1326).

    growth = 2 + r_m (r_j - r_m),   one mode for each lower solution m, r the drift rates, indexes from 0 as in no_echo_modes.csv; index 0 (r = 1) gives none

    no_echo_lower.py check [--mutate=root|shift]   the closed form behind it, by quadrature, and the formula on no_echo_lower_modes.csv; writes no_echo_lower.csv; exit 1 on a miss
    no_echo_lower.py pair                          the complex pairs of indexes 7 and 10 by Newton on the late coefficient, at two cuts of the series (about 1 minute)
    no_echo_lower.py draw [--check]                no_echo_lower.svg

The argument behind it takes the center as the line c^2 = 1 + r^2 u, which fails past r^2 u = -1 (section 6 of the note), so the formula is close and not the leading order.  With the line the two solutions of the mode equation differ by the exponent whose integral between its two turning points, over 2 pi i, is
N(lam) = [r^2 - 2 lam + r sqrt(r^2 - 4 lam)]/4, growth 2 + lam.  A mode sits where N takes one of a fixed list of values, whatever r is.  The solution's own field is a mode with
lam = 0, so the list is N = r_m^2/2, and lam = sqrt(2 N) (r - sqrt(2 N)).  --mutate=root takes the other sign of the root, shift the wrong lower solution."""
import cmath
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); ARGV, sys.argv = sys.argv, sys.argv[:1]; sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
MUT = next((v[9:] for v in ARGV if v.startswith("--mutate=")), ""); CMD = next((v for v in ARGV[1:] if not v.startswith("--")), "check")
path = lambda n: os.path.join(HERE, n)
R = {int(q["number"]) - 1: float(q["r"]) for q in csv.DictReader(open(path("no_echo_phase.csv")))}


def modes():
    d = {}
    for q in csv.DictReader(open(path("no_echo_lower_modes.csv"))): d.setdefault(int(q["index"]), []).append(complex(float(q["growth"]), float(q["im"])))
    return d


def formula(j): return sorted((2 + R[m] * (R[j] - R[m]), m) for m in range(1, j + 1))


def level(r, lam, sign=1): return (r * r - 2 * lam + sign * r * math.sqrt(r * r - 4 * lam)) / 4


def by_quadrature(r, lam, n=4000):
    """N by the integral of c sqrt(c^2 - 4 lam u)/(2 u^2) over a loop: along a circle in z = 1/u about both turning points z = -r^2 and 4 lam - r^2, and the pole z = 0"""
    c, a = -(r * r - 2 * lam) / 2, max(r * r, 4 * lam) + 1; tot, prev = 0, None
    for i in range(n):
        z = c + a * cmath.exp(2j * math.pi * i / n); w = cmath.sqrt((z + r * r) * (z + r * r - 4 * lam)); w = -w if prev is not None and abs(w - prev) > abs(w + prev) else w
        if prev is None and (w / z).real < 0: w = -w
        prev = w; tot += w / z * (z - c) * 2j * math.pi / n
    return tot / (2j * math.pi) / 4


def check():
    bad = []; w = 0.0
    for r, lam in ((3.0, 0.7), (4.2, 1.9), (5.5, 6.0)):                 # the loop holds the cut and the pole at 0: residue at 0 is r sqrt(r^2 - 4 lam), at infinity r^2 - 2 lam
        loop = by_quadrature(r, lam); want = (r * r - 2 * lam) / 4; w = max(w, abs(loop - want)); cut = loop - r * math.sqrt(r * r - 4 * lam) / 4 * (1 if MUT != "root" else -1); w = max(w, abs(cut - level(r, lam, -1)))
    ok = w < 1e-9; bad += [] if ok else ["closed form"]; print("ok  " if ok else "FAIL", f"closed form against the loop integral, three cases: {w:.1e}")
    e = max(abs(level(R[j], R[m] * (R[j] - R[m]), 1 if 2 * R[m] > R[j] else -1) - R[m] ** 2 / 2) for j in range(2, 21) for m in range(1, j)); ok = e < 1e-9; bad += [] if ok else ["inverse"]
    print("ok  " if ok else "FAIL", f"lam = r_m (r_j - r_m) puts N at r_m^2/2, indexes 2 to 20: {e:.1e}"); rows = []
    for j, c in sorted(modes().items()):
        f = formula(j)
        if MUT == "shift": f = sorted((2 + R[m - 1] * (R[j] - R[m - 1]), m) for m in range(1, j + 1))
        top = 9.0 if j == 15 else 99; g = [v for v in f if v[0] < max(z.real for z in c) + 0.2 or j != 15]
        if j != 15 and len(f) != len(c): bad.append(f"count {j}")
        for (a, m), z in zip(g, sorted(c, key=lambda z: z.real)): rows.append((j, m, f"{a:.6f}", f"{z.real:.6f}", f"{z.imag:.6f}", f"{a - z.real:+.6f}"))
        q = [abs(float(v[5])) for v in rows if v[0] == j and v[1] != j]; spread = R[j] ** 2 / 4
        if q: ok = max(q) < 0.0125 * spread; bad += [] if ok else [f"index {j}"]; print("ok  " if ok else "FAIL", f"index {j:2d}: {len(q)} modes, largest miss {max(q):.4f}, {100 * max(q) / spread:.2f} % of the range r^2/4 of the rates")
    if not MUT:
        with open(path("no_echo_lower.csv"), "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([("index", "lower", "formula", "computed", "im", "miss")] + rows)
    print("PASS" if not bad else "FAIL: " + ", ".join(bad)); return 1 if bad else 0


def pair():
    sys.argv = ["x", "--prec=600"]; import no_echo_modes as M; from flint import acb, arb
    text = {int(q["number"]) - 1: q["r"] for q in csv.DictReader(open(path("no_echo_phase.csv")))}; bad = 0
    for j, (K1, K2) in ((7, (130, 170)), (10, (150, 190))):
        want = [z for z in modes()[j] if z.imag > 0][0]; out = []
        for K in (K1, K2):
            B = M.back_inf(arb(text[j]), K); z = acb(want.real + 0.02, want.imag + 0.03)
            for _ in range(40):
                h = acb(1e-8); s = M.mode_inf(B, z, K) / ((M.mode_inf(B, z + h, K) - M.mode_inf(B, z - h, K)) / (2 * h)); z = acb((z - s).real.mid(), (z - s).imag.mid())
                if abs(complex(s)) < 1e-13: break
            out.append(complex(z))
        d = max(abs(out[0] - out[1]), abs(out[1] - want)); bad += d > 2e-6; print("ok  " if d <= 2e-6 else "FAIL", f"index {j}: {out[1].real:.6f} +- {out[1].imag:.6f}i, change between K = {K1} and {K2} {abs(out[0] - out[1]):.1e}")
    print("PASS" if not bad else "FAIL"); return 1 if bad else 0


def draw():
    import data_graphs as G; import solution_colors
    svg = G.Svg(1000, surface="#ffffff"); d = modes(); lo = list(range(1, 11)); col = solution_colors.ramp(lo)
    y0 = G.caption(svg, 16, 26, "Without an echo, each solution supplies one growing mode to every solution above it", "D = ∞. A solution is a value of its drift rate r. Line: 2 + r_m (r − r_m), from lower solution m, nothing fitted. Dots: computed modes.")
    L, W, H, t = 78, 800, 560, y0 + 44; X, Y = G.axes(svg, L, t, W, H, (1.4, 4.75), (1.8, 7.3), "drift rate r of the solution", "growth rate of the mode", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for j in lo: svg.line(X(R[j]), t, X(R[j]), t + H, G.GRID, 1); svg.text(X(R[j]), t - 8, str(j), size=12, fill=G.INK_SOFT, anchor="middle")
    svg.text(L - 6, t - 8, "index", size=12, fill=G.INK_SOFT, anchor="end")
    for m in lo[:-1]: r1 = 4.55; svg.line(X(R[m]), Y(2), X(r1), Y(2 + R[m] * (r1 - R[m])), col[m], 2.2)
    ends = sorted((2 + R[m] * (4.55 - R[m]), m) for m in lo[:-1]); last = -9
    for v, m in ends: yy = max(v, last + 0.17); last = yy; svg.text(X(4.55) + 8, Y(yy) + 4, f"from {m}", size=12, fill=col[m], weight=600)
    for j in lo:
        for z in d[j]:
            if z.imag: svg.add(f'<circle cx="{X(R[j]):.1f}" cy="{Y(z.real):.1f}" r="8" fill="none" stroke="{G.INK}" stroke-width="2"><title>index {j}: {z.real:.4f} +- {z.imag:.4f}i</title></circle>')
            svg.add(f'<circle cx="{X(R[j]):.1f}" cy="{Y(z.real):.1f}" r="4.6" fill="{G.INK}" stroke="{G.SURFACE}" stroke-width="1.2"><title>index {j}: {z.real:.4f}</title></circle>')
    svg.add(f'<circle cx="{L + 14}" cy="{t + 20}" r="4.6" fill="{G.INK}"/>'); svg.text(L + 28, t + 24, "computed mode, real", size=13, fill=G.INK)
    svg.add(f'<circle cx="{L + 14}" cy="{t + 44}" r="8" fill="none" stroke="{G.INK}" stroke-width="2"/><circle cx="{L + 14}" cy="{t + 44}" r="4.6" fill="{G.INK}"/>'); svg.text(L + 28, t + 48, "two modes that form an oscillating pair, where two lines cross", size=13, fill=G.INK)
    h = G.footnote(svg, ["no_echo_lower_modes.csv and no_echo_phase.csv in solver/newmath, #1326"], None, ["the formula is close and not exact (NO_ECHO_LOWER.md, section 6); the modes are numerical evidence"], t + H + 58, "https://github.com/nmoinvaz/choptuik-large-d"); text = svg.finish(h)
    if "--check" in ARGV: same = open(path("no_echo_lower.svg"), encoding="utf-8").read() == text; print("no_echo_lower.svg", "is current" if same else "DIFFERS"); return int(not same)
    open(path("no_echo_lower.svg"), "w", encoding="utf-8", newline="\n").write(text); return 0


if __name__ == "__main__":
    sys.exit(dict(check=check, pair=pair, draw=draw)[CMD]())
