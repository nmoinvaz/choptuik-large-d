#!/usr/bin/env python3
"""mode_copies.py: how much each neighboring copy of the ring of growth dots moves each dot, at D = infinity (#1326).

    mode_copies.py table STATEDIR --out=mode_copies.csv [--k=2,3,4,5,6 --J=100 --s=0.5 --d=3 --mutate=sign]
                                       the second-order shift of each averaged tone, split by the copy it comes from; exit 1 unless the sum over the
                                       copies gives the corrected tone of mode_tones_table.csv (another program, python-flint) to 1e-3
    mode_copies.py svg mode_copies.csv --out=mode_copies.svg [--solution=5]       the ring, its two nearest copies and their pulls
    mode_copies.py vectors mode_tones_table.csv --out=mode_copies_vectors.svg     the whole miss of each averaged tone as a vector, by place from the top

The echo carries the harmonic 2d of c, which couples a tone to the copy of the ring shifted by 2 d i omega.  With H0 the averaged equation (mode_tones.py) and
V_d the coupling, the copy d moves the tone lam' by  <l| V_-d (lam' - H0 + 2 i d omega)^-1 V_d |r> / <l|r>.  Nothing is fitted.  Float64.
STATEDIR holds n2.txt, n3.txt, ... in mode_finite.py's format.  Columns re_d, im_d: the pull of the copy d = -3 ... 3."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
A = sys.argv[1:]
KW = dict(v[2:].split("=", 1) for v in A if v.startswith("--"))
ARGS = [v for v in A if not v.startswith("--")]
TONES = os.path.join(HERE, "mode_tones_table.csv")


def table(statedir, out):
    import numpy as np
    import scipy.linalg as sl
    sys.argv = sys.argv[:1]
    sys.path.insert(0, os.path.join(ROOT, "solver", "inner_conv"))
    import mode_finite as F
    D, J, s = int(KW.get("d", 3)), int(KW.get("J", 100)), float(KW.get("s", 0.5))
    sign = -1 if KW.get("mutate") == "sign" else 1
    rows = list(csv.DictReader(open(TONES)))
    j = np.arange(J + 1)
    DL, I = np.diag(j * 1.0) - np.diag((j[1:] - 1) * s, -1), np.eye(J + 1)
    shifts = [d for d in range(-D, D + 1) if d]
    worst, lines = 0.0, []
    for k in map(int, KW.get("k", "2,3,4,5,6").split(",")):
        st = F.State(os.path.join(statedir, f"n{k}.txt"), D="inf")
        L, a, w, c = st.L, st.a, st.w, st.series(J)["c"]
        DV = (np.diag(-2.0 * j) + np.diag(j[1:] / s, 1) + np.diag((j[1:] - 1) * s, -1)) / a

        def lower(x):
            return sum(np.diag(np.full(J + 1 - d, x[d] * s ** d), -d) for d in range(J + 1))
        C0, E, Z = lower(c[:, L].real), np.eye(2 * J + 2), np.zeros((J + 1, J + 1))
        H = np.block([[-2 * DL, C0], [2 * C0 @ DV, -2 * DL - I]])
        V = {}
        for d in shifts:
            x = lower(c[:, L + 2 * d])
            V[d] = np.block([[Z, x], [2 * x @ DV, Z]])
        for r in (r for r in rows if int(r["solution"]) == k):
            lu = sl.lu_factor(H - (complex(float(r["growth_averaged"]) - 2, float(r["freq_averaged"])) + 1e-6) * E)
            x = y = np.random.default_rng(1).standard_normal(2 * J + 2) + 0j
            for _ in range(4):
                x = sl.lu_solve(lu, x)
                x /= np.linalg.norm(x)
                y = sl.lu_solve(lu, y, trans=1)
                y /= np.linalg.norm(y)
            z = (y @ H @ x) / (y @ x)
            pull = {d: (y @ (sign * V[-d] @ np.linalg.solve(z * E - (H - 2j * d * w * E), V[d] @ x))) / (y @ x) for d in V}
            need = complex(float(r["growth_solved"]) - 2, float(r["freq_solved"])) - z
            miss = abs(z + sum(pull.values()) - complex(float(r["growth_corrected"]) - 2, float(r["freq_corrected"])))
            worst = max(worst, miss)
            near = pull[1] + pull[-1]
            print(f"solution {k} dot {r['dot']}: needed {need:.4f}, two nearest copies {near:.4f}, all {sum(pull.values()):.4f}; explained by the two "
                  f"{100 * (1 - abs(need - near) / abs(need)):.0f}%, by all {100 * (1 - abs(need - sum(pull.values())) / abs(need)):.0f}%; mode_tones.py differs by {miss:.1e}")
            lines.append([k, r["dot"], f"{w:.12f}", f"{z.real + 2:.6f}", f"{z.imag:.6f}", f"{need.real:.6f}", f"{need.imag:.6f}"]
                         + [f"{v:.6f}" for d in shifts for v in (pull[d].real, pull[d].imag)])
    with open(out, "w", newline="") as f:
        W = csv.writer(f, lineterminator="\n")
        W.writerow("solution,dot,omega,growth_averaged,freq_averaged,need_re,need_im".split(",") + [f"{q}_{d}" for d in shifts for q in ("re", "im")])
        W.writerows(lines)
    ok = worst < 1e-3
    print(f"{'PASS' if ok else 'FAIL'}: the copies add up to mode_tones.py's corrected tones within {worst:.1e} (bar 1e-3)")
    return 0 if ok else 1


def drawing():
    sys.argv = sys.argv[:1]
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    from solution_colors import ramp
    return G, ramp


def arrow(svg, x0, y0, x1, y1, c, wd=2.4):
    a, n = math.atan2(y1 - y0, x1 - x0), 8
    svg.add(f'<path d="M{x0:.1f} {y0:.1f}L{x1:.1f} {y1:.1f}M{x1 - n * math.cos(a - 0.42):.1f} {y1 - n * math.sin(a - 0.42):.1f}L{x1:.1f} {y1:.1f}'
            f'L{x1 - n * math.cos(a + 0.42):.1f} {y1 - n * math.sin(a + 0.42):.1f}" fill="none" stroke="{c}" stroke-width="{wd}" stroke-linejoin="round"/>')


def svg_copies(path, out):
    G, ramp = drawing()
    K = KW.get("solution", "5")
    rows = [{k: (float(v) if k not in ("solution", "dot") else v) for k, v in r.items()} for r in csv.DictReader(open(path)) if r["solution"] == K]
    w, hot = rows[0]["omega"], G.SERIES[0]
    col = ramp([2, 3, 4, 5, 6])[int(K)]
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "The neighboring copies of the ring move each growth dot",
                  f"Solution {K} at infinite D. The echo repeats the ring above and below itself; each copy pulls or pushes the dots.")
    top, H, T = y + 30, 520, 2 * w + 5.4
    svg.text(235, y + 16, "The ring and its two nearest copies", size=15, fill=G.INK, anchor="middle", weight=700)
    X, Y = G.axes(svg, 70, top, 330, H, (1, 4.6), (-T, T), "growth rate", "swing rate", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")

    def ring(shift, c, op, r):
        pts = [(q["growth_averaged"], q["freq_averaged"] - w) for q in rows]
        full = [(a, -b) for a, b in reversed(pts)] + [(2.0, 0.0)] + pts
        svg.add(f'<polyline fill="none" stroke="{c}" stroke-opacity="{op}" stroke-width="2" points="' + " ".join(f"{X(a):.1f},{Y(b + shift):.1f}" for a, b in full) + '"/>')
        for a, b in full:
            svg.add(f'<circle cx="{X(a):.1f}" cy="{Y(b + shift):.1f}" r="{r}" fill="{c}" fill-opacity="{op}" stroke="{G.SURFACE}" stroke-width="1"/>')
    for shift, c, op, r in ((2 * w, G.INK_SOFT, 0.75, 4), (-2 * w, G.INK_SOFT, 0.75, 4), (0, col, 1, 5)):
        ring(shift, c, op, r)
        if shift:
            svg.text(X(1.2), Y(shift) + 4, "copy", size=12.5, fill=G.INK_SOFT, anchor="start")
    for q in rows:
        a, b = q["growth_averaged"], q["freq_averaged"] - w
        for d in ("-1", "1"):
            arrow(svg, X(a), Y(b), X(a + q["re_" + d]), Y(b + q["im_" + d]), hot)
    svg.text(745, y + 16, "What is left after the two pulls cancel", size=15, fill=G.INK, anchor="middle", weight=700)
    S, span = 205, 0.17
    u = S / (2 * span)

    def cross(cx, cy, r):
        svg.add(f'<path d="M{cx - r:.1f} {cy - r:.1f}L{cx + r:.1f} {cy + r:.1f}M{cx - r:.1f} {cy + r:.1f}L{cx + r:.1f} {cy - r:.1f}" stroke="{G.INK}" stroke-width="2.4"/>')
    for i, q in enumerate(rows[-4:]):
        x0, y0 = 520 + (i % 2) * (S + 45), top + 22 + (i // 2) * (S + 62)
        cx, cy = x0 + S * 0.33, y0 + S * 0.28
        svg.add(f'<rect x="{x0}" y="{y0}" width="{S}" height="{S}" fill="none" stroke="{G.GRID}" stroke-width="1.5"/>')
        svg.text(x0, y0 - 7, f"dot {q['dot']}", size=13, fill=G.INK, weight=700)
        cross(cx, cy, 7)
        arrow(svg, cx, cy, cx + u * (q["re_1"] + q["re_-1"]), cy - u * (q["im_1"] + q["im_-1"]), hot, 3)
        svg.add(f'<circle cx="{cx + u * q["need_re"]:.1f}" cy="{cy - u * q["need_im"]:.1f}" r="7" fill="{col}" stroke="{G.SURFACE}" stroke-width="1.5"/>')
    ly, bx = top + 22 + 2 * (S + 62) - 36, 520
    cross(bx + 6, ly - 4, 6)
    svg.text(bx + 20, ly + 1, "averaged tone, without the copies", size=13, fill=G.INK)
    arrow(svg, bx - 2, ly + 18, bx + 16, ly + 18, hot, 3)
    svg.text(bx + 24, ly + 23, "pull of the two nearest copies, added up", size=13, fill=G.INK)
    svg.add(f'<circle cx="{bx + 6}" cy="{ly + 40}" r="7" fill="{col}"/>')
    svg.text(bx + 20, ly + 45, "solved dot", size=13, fill=G.INK)
    svg.text(bx + S * 2 + 45, ly + 45, f"each box is {2 * span:g} wide", size=12, fill=G.INK_SOFT, anchor="end")
    h = G.footnote(svg, ["mode_copies.csv (second order in the echo, nothing fitted)"], None, [], ly + 76, "https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(h))


def svg_vectors(path, out):
    G, ramp = drawing()
    V = {(int(r["solution"]), int(r["dot"])): (float(r["growth_solved"]) - float(r["growth_averaged"]), float(r["freq_solved"]) - float(r["freq_averaged"]))
         for r in csv.DictReader(open(path))}
    ks = sorted({k for k, _ in V if k >= 3})
    top = {k: max(d for q, d in V if q == k) for k in ks}
    col = ramp(ks)
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "The pull on each dot is a vector that turns down the ring", "Each arrow: from the averaged tone to the solved dot. One color per solution, places counted from the top.")
    S, H = 300, 215
    u = S / 0.20
    for q, name in enumerate(["top dot", "2nd from the top", "3rd from the top", "4th from the top", "5th from the top", "6th from the top"]):
        x0, y0 = 25 + (q % 3) * (S + 25), y + 30 + (q // 3) * (H + 48)
        svg.text(x0, y0 - 8, name, size=14, fill=G.INK, weight=700)
        svg.add(f'<rect x="{x0}" y="{y0}" width="{S}" height="{H}" fill="none" stroke="{G.GRID}" stroke-width="1.5"/>')
        cx, cy = x0 + 0.085 * u, y0 + 0.012 * u
        for k in ks:
            v = V.get((k, top[k] - q))
            if v:
                arrow(svg, cx, cy, cx + u * v[0], cy - u * v[1], col[k])
        svg.add(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.5" fill="{G.INK}"/>')
    ly, x = y + 30 + 2 * (H + 48) - 14, 91
    svg.text(25, ly + 4, "solution", size=13, fill=G.INK)
    for k in ks:
        svg.add(f'<circle cx="{x}" cy="{ly}" r="6" fill="{col[k]}"/>')
        svg.text(x + 11, ly + 4, str(k), size=13, fill=G.INK)
        x += 46 if k < 10 else 52
    svg.add(f'<path d="M{975 - 0.05 * u:.1f} {ly}H975" stroke="{G.INK}" stroke-width="2"/>')
    svg.text(975 - 0.05 * u - 8, ly + 4, "length 0.05", size=12, fill=G.INK_SOFT, anchor="end")
    h = G.footnote(svg, ["mode_tones_table.csv"], None, [], ly + 34, "https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(h))


if __name__ == "__main__":
    if len(ARGS) != 2 or ARGS[0] not in ("table", "svg", "vectors") or "out" not in KW:
        print(__doc__)
        sys.exit(2)
    sys.exit({"table": table, "svg": svg_copies, "vectors": svg_vectors}[ARGS[0]](ARGS[1], KW["out"]) or 0)
