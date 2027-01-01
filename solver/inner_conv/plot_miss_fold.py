#!/usr/bin/env python3
"""data/miss_fold.svg: where the first branch of the map miss_map.py reaches, and where a second choice of the higher harmonics starts

Top: the plane of omega and A.  Color: the smallest singular value (Bauer's, free of scaling) of the equations for the higher harmonics on
the branch that starts at A = 0, data/miss_fold_grid.csv; a fold would be a place where it is 0.  Outline: the map, data/miss_map.csv.
Orange: the computed part of a second branch, data/miss_fold_tongues.csv, and the frequencies omega_n/3 where others start, from
data/ladder_law_states.csv.  Below: the third harmonic on both branches, and the misfit on the second."""

import base64
import csv
import math
import os
import struct
import sys
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

BLUE, ORANGE, GREEN = G.SERIES[0], G.SERIES[1], G.SERIES[2]
RAMP = ["#0d2444", "#123a6b", "#1a5496", "#2a78d6", "#5f9ee6", "#97c1f0", "#cfe2f8"]
LEVELS = [-4.5, -4, -3.5, -3, -2.5, -2, -1.5]  # lower ends of the colors, in powers of ten


def rows(name):
    return list(csv.DictReader(open(f"{HERE}/data/{name}")))


def grid():
    """{omega: [(A, smallest)]} as far as the branch is followed without a doubt: |d a/dA| below 1 and no jump"""
    out = {}
    for r in rows("miss_fold_grid.csv"):
        out.setdefault(float(r["omega"]), []).append(r)
    good = {}
    for w, q in sorted(out.items()):
        good[w] = []
        for r in q:
            if not r["det"] or r["det"] != "1" or float(r["dcenter_dA"]) > 1 or float(r["smallest"]) < 10 ** LEVELS[0]:
                break
            good[w].append((float(r["A"]), float(r["smallest"])))
    return good


def picture(good, lo, hi, top, W, H):
    ws = np.array(sorted(good))
    px = np.zeros((H, W), np.uint8)
    for i, w in enumerate(np.linspace(lo, hi, W)):
        q = good[ws[np.argmin(abs(ws - w))]]
        A, s = np.array(q).T
        y = np.linspace(top, 0, H)
        k = np.searchsorted(LEVELS, np.interp(y, A, np.log10(s)), "right")
        px[:, i] = np.where(y <= A[-1] + 0.05, np.clip(k, 1, len(RAMP)), 0)
    part = lambda t, d: struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d))
    pal = b"\0\0\0" + b"".join(bytes.fromhex(c[1:]) for c in RAMP)
    png = b"\x89PNG\r\n\x1a\n" + part(b"IHDR", struct.pack(">IIBBBBB", W, H, 8, 3, 0, 0, 0)) + part(b"PLTE", pal) + part(b"tRNS", b"\0")
    return png + part(b"IDAT", zlib.compress(b"".join(b"\0" + r.tobytes() for r in px), 9)) + part(b"IEND", b"")


def path(svg, pts, color, width=2, dash="", fill="none", opacity=1):
    d = "M" + "L".join(f"{x:.1f} {y:.1f}" for x, y in pts)
    svg.add(f'<path d="{d}" fill="{fill}" fill-opacity="{opacity}" stroke="{color}" stroke-width="{width}"' + (f' stroke-dasharray="{dash}"' if dash else "") + "/>")


def outline():
    """the edge of the map: its first and last column and the two ends of every column"""
    col = {}
    for r in rows("miss_map.csv"):
        col.setdefault(float(r["number"]), []).append((float(r["ln_size"]), float(r["omega"]), float(r["A"])))
    col = [[p[1:] for p in sorted(col[x])] for x in sorted(col)]
    return col[0] + [c[-1] for c in col[1:-1]] + col[-1][::-1] + [c[0] for c in col[-2:0:-1]]


def tongue(k):
    """the rows of solution k over three periods by phase, as far as the phase is a good coordinate"""
    end = {1: 1.46, 2: 1.1, 3: 0.78}[k]
    R = [{k: float(v) for k, v in r.items()} for r in rows("miss_fold_tongues.csv")]
    R = [r for r in R if r["solution"] == k and r["m"] == 3 and r["J"] == 44 and r["M"] == 17]
    out = {}
    for r in R:
        out.setdefault(r["phase"], []).append(r)
    return {p: [r for r in sorted(q, key=lambda r: r["A"]) if r["A"] < end] for p, q in out.items()}


def main():
    svg, x, w = G.Svg(900), 74, 790
    y = G.caption(svg, 16, 26, "The map's choice of the higher harmonics has no fold near it, but it is not the only choice",
                  "D = ∞. Color: the smallest singular value of the equations for the higher harmonics, on the branch that starts at A = 0. At a fold it is 0.") + 16
    lo, hi, top, h = 1.0, 6.0, 7.0, 400
    good = grid()
    svg.add(f'<image x="{x}" y="{y}" width="{w}" height="{h}" preserveAspectRatio="none" href="data:image/png;base64,{base64.b64encode(picture(good, lo, hi, top, 1000, 700)).decode()}"/>')
    ax, ay = G.axes(svg, x, y, w, h, (lo, hi), (0, top), "frequency ω = 2π/Δ", "amplitude A of the first harmonic at the center", lambda v: f"{v:g}", lambda v: f"{v:g}")
    path(svg, [(ax(a), ay(b)) for a, b in outline() + outline()[:1]], "#ffffff", 1.6)
    for r in rows("ladder_law_solutions.csv")[:5]:
        a, b = ax(float(r["omega"])), ay(float(r["A"]))
        svg.add(f'<circle cx="{a:.1f}" cy="{b:.1f}" r="9" fill="#ffffff" stroke="#000000" stroke-width="1.5"/>')
        svg.add(f'<text x="{a:.1f}" y="{b + 4:.1f}" font-size="12" font-weight="bold" fill="#000000" text-anchor="middle">{r["solution"]}</text>')
    for k in (3, 2, 1):
        T = tongue(k)
        As = np.linspace(0.02, min(q[-1]["A"] for q in T.values()), 40)
        W = np.array([np.interp(As, [r["A"] for r in q], [r["omega"] for r in q]) for q in T.values()])
        apex = T[0.0][0]["omega_apex"]
        edge = [(apex, 0)] + [(a, b) for a, b in zip(W.min(0), As)] + [(a, b) for a, b in zip(W.max(0)[::-1], As[::-1])] + [(apex, 0)]
        path(svg, [(ax(a), ay(b)) for a, b in edge], ORANGE, 2, fill=ORANGE, opacity=0.9)
    done = {int(r["solution"]): float(r["omega"]) / 3 for r in rows("ladder_law_rungs.csv")}
    for n, v in sorted(done.items()):
        if lo < v < hi:
            svg.line(ax(v), y + h - (16 if n % 10 == 0 or n < 4 else 10), ax(v), y + h, ORANGE, 2)
            if n in (1, 2, 3, 10, 20, 30, 50, 100):
                svg.add(f'<text x="{ax(v):.1f}" y="{y + h - 20:.1f}" font-size="11" font-weight="bold" fill="#0a0a0a" text-anchor="middle">{n}</text>')
    note = lambda a, b, t, c: svg.add(f'<text x="{ax(a):.1f}" y="{ay(b):.1f}" font-size="12" fill="{c}">{t}</text>')
    note(1.62, 1.5, "orange: a second choice, computed for solutions 1 to 3", "#0a0a0a")
    note(1.62, 1.23, "marks: solution k (numbers), read over three periods, starts another one", "#0a0a0a")
    note(4.3, 1.7, "white outline: the map, solutions 1 to 5", "#0a0a0a")
    y += h + 50
    lx = x
    svg.text(lx, y + 10, "smallest singular value", size=12)
    lx += 140
    for c, e in zip(RAMP, LEVELS):
        svg.add(f'<rect x="{lx}" y="{y}" width="30" height="12" fill="{c}"/>')
        svg.text(lx, y + 26, f"{float('%.0g' % 10**e):.5f}".rstrip("0"), size=10)
        lx += 46
    svg.text(lx + 8, y + 10, "blank: past a fold, or not followed", size=12)
    y += 62
    pw = 340
    q = T[0.0] if 0.0 in T else next(iter(T.values()))
    yb = G.caption(svg, 16, y, "Two choices at the same ω and A", "Size of the third harmonic at the center, along the strip of solution 1") + 14
    a1 = max(r["A"] for r in q)
    px, py = G.axes(svg, x, yb, pw, 210, (0, 1.5), (0, 3), "amplitude A", "|a₃| at the center", lambda v: f"{v:g}", lambda v: f"{v:g}")
    path(svg, [(px(r["A"]), py(r["am"])) for r in q], ORANGE, 2.5)
    G0 = {}
    for r in rows("miss_fold_grid.csv"):
        if r["det"]:
            G0.setdefault(float(r["omega"]), []).append((float(r["A"]), math.hypot(float(r["a3_re"]), float(r["a3_im"]))))
    near = [(r["A"], np.interp(r["A"], *np.array(G0[min(G0, key=lambda v: abs(v - r["omega"]))]).T)) for r in q]
    path(svg, [(px(a), py(b)) for a, b in near], BLUE, 2.5)
    svg.text(px(0.5), py(2.78), "second branch", fill=ORANGE)
    svg.text(px(0.5), py(0.35), "branch of the map", fill=BLUE)
    x2 = x + pw + 110
    G.caption(svg, x2 - 50, y, "The misfit on the second branch", "Solution 1, eight phases of the third harmonic. A solution needs 0")
    big = max(math.hypot(r["g_over_LA_re"], r["g_over_LA_im"]) for v in T.values() for r in v)
    px, py = G.axes(svg, x2, yb, pw, 210, (0, 1.5), (0, 1.1), "amplitude A", "|g|/A, relative to small A", lambda v: f"{v:g}", lambda v: f"{v:g}")
    for v in T.values():
        path(svg, [(px(r["A"]), py(math.hypot(r["g_over_LA_re"], r["g_over_LA_im"]) / big)) for r in v], ORANGE, 1.8)
    open(f"{HERE}/data/miss_fold.svg", "w").write(svg.finish(yb + 260))


if __name__ == "__main__":
    main()
