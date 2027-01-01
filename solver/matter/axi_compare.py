"""The l = 2 parts of a slightly out-of-round near-critical run against the figures of paper II (#1335).

    python3 solver/matter/axi_compare.py solver/matter/data/axi_eps0.01_envelope.csv eps0.01_per60 0.01 solver/matter/data/axi_compare.svg --check
        (the last flag left off draws the picture; also --mutate=scale|rate)

The envelope (axi_families.py) is scaled as Gundlach, Baumgarte and Hilditch scale theirs (arXiv:2404.15839),
eps^-1 e^(0.03 tau).  solver/matter/data/axi_paper2_extrema.csv holds extrema of their eps = 1e-2 curves of psi2 and
f2, read by eye from the figures.  Each must be matched within 15 % by the largest (or smallest) scaled value within
0.25 in tau, for every one that lies inside the run.  OUT.svg draws both envelopes and the published points; the
last flag of the command above compares it with the stored picture.  --mutate=scale doubles the factor eps^-1 and --mutate=rate takes e^(0.3 tau);
both must fail.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PUBLISHED = os.path.join(HERE, "data", "axi_paper2_extrema.csv")
WIDTH, HEIGHT, LEFT, TOP, PANEL = 900, 640, 60, 40, 260


def rows_of(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def picture(curves, points, tau_max):
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{HEIGHT}" font-family="sans-serif" '
             f'font-size="12">', f'<rect width="{WIDTH}" height="{HEIGHT}" fill="white"/>',
             f'<text x="{LEFT}" y="20" font-size="14">l = 2 envelope over 0 &lt; x &le; 1, scaled by '
             f'e^(0.03 tau) / eps: line here, circles paper II</text>']
    for k, field in enumerate(("psi2", "f2")):
        y0 = TOP + k * (PANEL + 40) + PANEL / 2
        size = max([abs(v) for c in curves[field] for v in c[1:]] + [abs(v) for _, v in points[field]]) * 1.1

        def px(t):
            return LEFT + (WIDTH - LEFT - 20) * t / tau_max

        def py(v):
            return y0 - PANEL / 2 * v / size

        parts.append(f'<line x1="{LEFT}" y1="{y0:.1f}" x2="{WIDTH - 20}" y2="{y0:.1f}" stroke="#999"/>')
        parts.append(f'<line x1="{LEFT}" y1="{y0 - PANEL / 2:.1f}" x2="{LEFT}" y2="{y0 + PANEL / 2:.1f}" '
                     f'stroke="#999"/>')
        parts.append(f'<text x="8" y="{y0 - PANEL / 2 + 10:.1f}">{field}</text>')
        for v in (-0.05, 0.05):
            if abs(v) < size:
                parts.append(f'<text x="14" y="{py(v) + 4:.1f}">{v:+.2f}</text>')
        for t in range(0, int(tau_max) + 1, 2):
            parts.append(f'<text x="{px(t) - 3:.1f}" y="{y0 + PANEL / 2 + 14:.1f}">{t}</text>')
        for side, colour in ((1, "#1f4fd8"), (2, "#1f4fd8")):
            path = " ".join(f"{px(c[0]):.1f},{py(c[side]):.1f}" for c in curves[field] if 0 <= c[0] <= tau_max)
            parts.append(f'<polyline fill="none" stroke="{colour}" stroke-width="1.2" points="{path}"/>')
        for t, v in points[field]:
            if t <= tau_max:
                parts.append(f'<circle cx="{px(t):.1f}" cy="{py(v):.1f}" r="4" fill="none" stroke="#c0392b" '
                             f'stroke-width="1.5"/>')
    parts.append(f'<text x="{WIDTH / 2:.0f}" y="{HEIGHT - 8}">tau = -ln(u* - u)</text>')
    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    assert mutate in ("", "scale", "rate"), mutate
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(argv) != 4:
        sys.exit(__doc__)
    table, family, eps, out = argv[0], argv[1], float(argv[2]), argv[3]
    rate = 0.3 if mutate == "rate" else 0.03
    factor = (2.0 if mutate == "scale" else 1.0) / eps
    curves = {}
    for r in rows_of(table):
        if r["family"] == family and r["field"] in ("psi2", "f2"):
            t = float(r["tau"])
            s = factor * math.exp(rate * t)
            curves.setdefault(r["field"], []).append((t, s * float(r["min"]), s * float(r["max"])))
    if not curves:
        print(f"FAIL no rows of family {family} in {table}")
        return 1
    points = {"psi2": [], "f2": []}
    for r in rows_of(PUBLISHED):
        points[r["field"]].append((float(r["tau"]), float(r["value"])))
    end = max(c[0] for c in curves["psi2"])
    failed = 0
    for field in ("psi2", "f2"):
        worst, used, bad = 0.0, 0, []
        for t, v in points[field]:
            if t > end - 0.3:
                continue
            near = [c for c in curves[field] if abs(c[0] - t) <= 0.25]
            mine = max(c[2] for c in near) if v > 0 else min(c[1] for c in near)
            off = mine / v - 1
            used += 1
            worst = max(worst, abs(off))
            if abs(off) > 0.15:
                bad.append(f"tau {t}: {mine:+.4f} against {v:+.3f}")
        ok = used >= 6 and not bad
        failed += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {field}: {used - len(bad)} of {used} published extrema within 15 %, "
              f"largest difference {100 * worst:.0f} %" + ("; " + "; ".join(bad[:4]) if bad else ""))
    svg = picture(curves, points, math.floor(end))
    if "--check" in sys.argv:
        with open(out, encoding="utf-8") as fh:
            same = fh.read() == svg
        failed += not same
        print(f"{'ok  ' if same else 'FAIL'} stored picture")
    elif not mutate:
        with open(out, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(svg)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
