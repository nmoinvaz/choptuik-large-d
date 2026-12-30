"""Read two published size-against-time plots from their figures' vector paths.

    python3 size_curves.py --b18=1807.10342.pdf --gbh=2404.15839.pdf            # writes the two CSVs beside this file
    python3 size_curves.py --b18=1807.10342.pdf --gbh=2404.15839.pdf --check    # exit 1 unless both checks pass

size_curves.csv: Baumgarte's Figure 12 (arXiv:1807.10342), the largest pole-equator difference of the field over eps^2.
size_curves_gbh.csv: Figures 14 and 15 of Gundlach, Baumgarte and Hilditch (arXiv:2404.15839), min and max over x of
psi_2 and f_2, each divided by eps^2 exp(kappa tau), sampled every 0.05 in tau.

Needs pypdf. The PDFs are the reader's own downloads; they are not in the repository.
Checks: Figure 12 draws exp(kappa T0) with kappa = -0.07/Delta, so the slope read from that line must be that number.
In Figures 14 and 15 the two smallest families are both linear, so their read widths must agree to 10 per cent.
`--mutate=axis` takes the wrong pair of gridlines as one decade, `--mutate=colour` takes the largest family for the
second smallest; each must fail its check.
"""
import math
import os
import sys

from pypdf import PdfReader
from pypdf.generic import ContentStream

HERE = os.path.dirname(os.path.abspath(__file__))
DELTA = 3.445452402                                     # the paper's Table I, quasi-analytical Delta
KAPPA = -0.07 / DELTA
CURVES = {(0.839, 0.153, 0.157): 0.75, (0.173, 0.627, 0.173): 0.5, (1.0, 0.498, 0.055): 0.01}   # stroke colour: eps^2
LINE = (0.58, 0.404, 0.741)                             # the drawn exp(kappa T0)
GRID = (0.69,)
FAMILIES = {1e-4: (0.753, 0.502, 1.0), 1e-2: (0.0, 0.0, 1.0), 0.1: (0.0, 1.0, 1.0),                # eps^2: stroke colour
            0.5: (0.565, 0.933, 0.565), 0.75: (0.0, 0.392, 0.0)}


def multiply(a, b):
    return [a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3],
            a[4] * b[0] + a[5] * b[2] + b[4], a[4] * b[1] + a[5] * b[3] + b[5]]


def walk(stream, resources, matrix, out, reader):
    """append (colour, points) for every stroked path of a content stream, in page coordinates"""
    ctm, colour, stack, paths = matrix, None, [], []
    for args, op in ContentStream(stream, reader).operations:
        o = op.decode()
        if o == "q":
            stack.append((ctm, colour))
        elif o == "Q":
            ctm, colour = stack.pop()
        elif o == "cm":
            ctm = multiply([float(v) for v in args], ctm)
        elif o in ("RG", "G", "K", "SC", "SCN"):
            colour = tuple(round(float(v), 3) for v in args if not str(v).startswith("/"))
        elif o in ("m", "l", "c", "v", "y"):
            x, y = (float(v) for v in args[-2:])
            point = (x * ctm[0] + y * ctm[2] + ctm[4], x * ctm[1] + y * ctm[3] + ctm[5])
            if o == "m":
                paths.append([point])
            else:
                paths[-1].append(point)
        elif o in ("S", "s", "B", "b"):
            out += [(colour, p) for p in paths if len(p) > 1]
            paths = []
        elif o in ("n", "f", "f*"):
            paths = []
        elif o == "Do":
            form = resources["/XObject"][args[0]].get_object()
            if form["/Subtype"] == "/Form":
                inner = [float(v) for v in form.get("/Matrix", [1, 0, 0, 1, 0, 0])]
                walk(form, form.get("/Resources", resources).get_object(), multiply(inner, ctm), out, reader)


def strokes(pdf, number):
    reader = PdfReader(pdf)
    page = reader.pages[number - 1]
    out = []
    walk(page.get_contents(), page["/Resources"].get_object(), [1, 0, 0, 1, 0, 0], out, reader)
    return out


def read_b18(pdf, mutate=None):
    """{eps2: [(T0, Dphi/eps2), ...]}, and the drawn line's points"""
    out = strokes(pdf, 10)
    grid = [p for c, p in out if c == GRID and max(x for x, _ in p) < 300]          # left panel only
    xs = sorted(p[0][0] for p in grid if abs(p[0][0] - p[-1][0]) < 1e-6)            # T0 = 0, 2, 4, 6, 8
    ys = sorted(p[0][1] for p in grid if abs(p[0][1] - p[-1][1]) < 1e-6)            # Dphi/eps2 = 0.1, 1
    assert len(xs) == 5 and len(ys) == 2, (xs, ys)
    steps = [b - a for a, b in zip(xs, xs[1:])]
    assert max(steps) - min(steps) < 0.05, steps
    decade = steps[0] if mutate == "axis" else ys[1] - ys[0]
    data = lambda p: [(8 * (x - xs[0]) / (xs[4] - xs[0]), 10 ** (-1 + (y - ys[0]) / decade)) for x, y in p]
    left = [(c, p) for c, p in out if max(x for x, _ in p) < 300]
    curves = {eps2: data(max((p for c, p in left if c == colour), key=len)) for colour, eps2 in CURVES.items()}
    line = data(max((p for c, p in left if c == LINE), key=len))
    return curves, line


def interpolate(points, x):
    for (a, va), (b, vb) in zip(points, points[1:]):
        if a <= x <= b and b > a:
            return va + (vb - va) * (x - a) / (b - a)
    return None


def read_gbh(pdf, mutate=None):
    """[(figure, eps2, tau, min, max), ...] of the two left panels of page 12"""
    left = [(c, p) for c, p in strokes(pdf, 12) if max(x for x, _ in p) < 300]
    ticks = [p for c, p in left if c == (0.0, 0.0, 0.0) and len(p) == 2]
    rows = []
    colours = dict(FAMILIES)
    if mutate == "colour":
        colours[1e-2] = FAMILIES[0.75]
    for figure, low, high in ((14, 640, 790), (15, 430, 580)):
        here = [p for p in ticks if low < p[0][1] < high]
        xs = sorted({round(p[0][0], 2) for p in here if abs(p[0][0] - p[1][0]) < 1e-6})          # tau = -2, 0, ..., 14
        ys = sorted({round(p[0][1], 2) for p in here if abs(p[0][1] - p[1][1]) < 1e-6})          # -0.1, -0.05, 0, 0.05, 0.1
        assert len(xs) == 9 and len(ys) == 5, (xs, ys)
        unit, zero = (xs[-1] - xs[0]) / 16, ys[2]
        per = (ys[4] - ys[0]) / 0.2
        for eps2, colour in colours.items():
            curves = [p for c, p in left if c == colour and len(p) > 20 and low < p[len(p) // 2][1] < high]
            assert len(curves) == 2, (figure, eps2, len(curves))
            curves = [[(-2 + (x - xs[0]) / unit, (y - zero) / per) for x, y in p]
                      for p in sorted(curves, key=lambda p: sum(y for _, y in p))]
            for i in range(251):
                tau = -1.5 + 0.05 * i
                pair = [interpolate(c, tau) for c in curves]
                if None not in pair:
                    rows.append((figure, eps2, round(tau, 2), *pair))
    return rows


def width_ratio(rows, figure, top, bottom, window=(1.0, 9.0)):
    pick = lambda e: sum(hi - lo for f, k, t, lo, hi in rows if f == figure and k == e and window[0] <= t <= window[1])
    return pick(top) / pick(bottom)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) if "=" in a else (a[2:], True) for a in sys.argv[1:] if a.startswith("--"))
    if args or "b18" not in kw or "gbh" not in kw:
        sys.exit(__doc__)
    curves, line = read_b18(kw["b18"], kw.get("mutate"))
    (t0, v0), (t1, v1) = line[0], line[-1]
    slope = math.log(v1 / v0) / (t1 - t0)
    good = abs(slope / KAPPA - 1) < 0.01
    print(f"Figure 12 line: slope {slope:.6f} per unit T0, kappa = -0.07/Delta = {KAPPA:.6f}: {'ok' if good else 'FAIL'}")
    rows = read_gbh(kw["gbh"], kw.get("mutate"))
    for figure in (14, 15):
        r = width_ratio(rows, figure, 1e-2, 1e-4)
        agree = abs(r - 1) < 0.1
        good = good and agree
        print(f"Figure {figure}: width of eps^2 = 1e-2 over that of 1e-4, tau 1 to 9: {r:.3f}: {'ok' if agree else 'FAIL'}")
    if "check" in kw or not good:
        sys.exit(0 if good else 1)
    with open(os.path.join(HERE, "size_curves.csv"), "w") as f:
        f.write("eps2,T0,dphi_over_eps2\n")
        for eps2 in sorted(curves):
            f.writelines(f"{eps2},{t:.4f},{v:.6f}\n" for t, v in curves[eps2])
    with open(os.path.join(HERE, "size_curves_gbh.csv"), "w") as f:
        f.write("figure,eps2,tau,min,max\n")
        f.writelines(f"{g},{e:g},{t:.2f},{lo:.6f},{hi:.6f}\n" for g, e, t, lo, hi in rows)
