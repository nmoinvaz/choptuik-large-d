#!/usr/bin/env python3
"""What sets the cost of #1153's tilted walk (data/walk_cost.csv, data/jacobian_profile.csv; hp/export_walk_cost.py):
the seconds of each Newton call against D, the valley segment's steps against the converged state's own plan there
(pilot.py's bar 5 needs the own plan at most the steps used), the seconds and Newton calls of each walk point by how its
start was made (built by march_rn.py --build --keep_chart, or copied from an earlier point's state), the kept chart's
model margin at each build against check B1's bar with the quadratic through the margins taken to zero, the Taylor
steps of each segment at the lowest point, and where two profiled windows of the f64 Jacobian spent their time. Prints
the tables, what the copy starts cost against the built-start rate, and the margin's zero over fit windows.

The fits go through solver/proof/la.py's double-double least squares, so the python needs multidouble 6.7 or later and
python-flint (requirements-dd.txt).
    cd hp && python3 plot_walk_cost.py [-o walk_cost.svg]
    cd hp && python3 plot_walk_cost.py --planted [--mutate=linear]

--planted runs the margin fit on margins with a known zero before it is trusted on the logs': the quadratic PLANTED at
the n of every build margin in data/walk_cost.csv, each rounded to the 5 digits the build logs print. Pass, written
before the first run: the quadratic over all puts the zero within 0.05 of a point of the planted one, and the zeros
over the fit windows bracket it. Exit 0 on a pass, 1 otherwise. --mutate=linear fits straight lines instead, the
control: it must fail.
"""
import csv
import math
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "solver", "proof"))
from data_graphs import (INK, INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, callout, caption,  # noqa: E402
                         fmt_pct, footnote, marker, segment)
import la  # noqa: E402     double-double least squares (multidouble 6.7.0, requirements-dd.txt)

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
MACHINES = "walk on an M5 Pro Mac mini (mm5, 18 cores, two lanes at once); profiles on an M5 MacBook Air (10 cores)"
WHITE = "#ffffff"
# points run on main 55e8acb2's kernel (raw h22/run_W41.out.venv, run_W42.out.venv), and points around them on venv-1274
# (h22/lane_a4.sh, lane_b4.sh; W43 to W52 after the lanes went back to it), same lanes and threads
MAIN_BUILD = ["W41", "W42"]
BEFORE = [f"W{n}" for n in range(33, 41)] + [f"W{n}" for n in range(43, 53)]
EPS0 = 5e-4  # march_rn.py's eps0; check B1 needs the model margin at least 0.8 eps0 and min x_xi at least 0.2
B1_BAR = 0.8 * EPS0
H, D_TOP = 3.125e-5, 3.0109375  # the walk's step and the D above W0: point n is at D_TOP - (n + 1) H
KIND = {"built": (0, 1), "copy": (1, 0), "re-noded": (-1, 3)}  # start kind: SERIES slot, SHAPES index
MIN_WINDOW = 12  # the fewest margins a window of the quadratic fit holds
PLANTED = (-6.4e-9, -7.15e-6, 5.65e-4)  # a n^2 + b n + c, near the logs' own margins
DEG = 2  # the degree of the margin fits; --mutate=linear makes it 1


def spans(points):
    """points named W<n> as runs of consecutive numbers: W33-W40, W43-W46"""
    nums, runs = sorted(int(p[1:]) for p in points), []
    for n in nums:
        if runs and n == runs[-1][1] + 1:
            runs[-1][1] = n
        else:
            runs.append([n, n])
    return ", ".join(f"W{a}" if a == b else f"W{a}-W{b}" for a, b in runs)


def load(name):
    return list(csv.DictReader(open(os.path.join(HERE, "data", name))))


def zero_of(c, after):
    """the least zero above `after` of the polynomial c (highest power first, degree 1 or 2), None if it has none"""
    if len(c) == 2:
        z = [-c[1] / c[0]]
    else:
        a, b, k = c
        disc = b * b - 4 * a * k
        if disc < 0:
            return None
        q = -0.5 * (b + math.copysign(math.sqrt(disc), b))  # the two roots without cancellation
        z = [q / a, k / q]
    z = [v for v in z if v > after]
    return min(z) if z else None


def polyval(c, x):
    return sum(ck * x ** (len(c) - 1 - k) for k, ck in enumerate(c))


def margin_fits(ms):
    """the quadratic through every build margin and its zero, and the zeros of the fits over windows: every run of at
    least MIN_WINDOW consecutive margins that starts at the first or ends at the last, as quadratics; the linear fit over
    all as the slope's mean. ms: [(n, margin)] in order"""
    x, y = [float(n) for n, _ in ms], [m for _, m in ms]
    quad = la.polyfit(x, y, DEG)
    lin = la.polyfit(x, y, 1)
    wins = []
    for k in range(MIN_WINDOW, len(ms) + 1):
        for sl in {(0, k), (len(ms) - k, len(ms))}:
            sl = slice(*sl)
            c = la.polyfit(x[sl], y[sl], DEG)
            wins.append((ms[sl][0][0], ms[sl][-1][0], zero_of(c, x[-1]), max(abs(v - polyval(c, u))
                                                                              for u, v in zip(x[sl], y[sl]))))
    return dict(quad=quad, zero=zero_of(quad, x[-1]), lin=lin, lin_zero=zero_of(lin, x[-1]),
                lin_resid=max(abs(v - polyval(lin, u)) for u, v in zip(x, y)),
                quad_resid=max(abs(v - polyval(quad, u)) for u, v in zip(x, y)), wins=wins)


def copy_cost(rec):
    """the copy starts from the first B1 failure to the newest point against the same points at the built-start rate,
    two ways: the built points' mean seconds (spread: their sd and range), and each copy's own mean seconds per Newton
    call times the built points' seconds per first call (which follows the kernel and plan each copy ran on)"""
    first = min(r["n"] for r in rec if r["b1"] == "FAIL")
    built = [r for r in rec if r["start"] == "built"]
    cop = [r for r in rec if r["n"] >= first]
    if any(r["start"] != "copy" for r in cop):
        sys.exit("plot_walk_cost: a point after the first B1 failure did not start from a copy")
    walls = [r["wall"] for r in built]
    tc = sum(r["wall"] for r in cop)
    tcb = sum(r["wall"] + float(r["build_s"] or 0) for r in cop)
    per_call = [r["wall"] / r["calls"][0] for r in built]
    scaled = statistics.mean(per_call) * sum(statistics.mean(r["calls"]) for r in cop)
    rates = dict(mean=statistics.mean(walls), sd=statistics.stdev(walls), lo=min(walls), hi=max(walls))
    with_build = statistics.mean(r["wall"] + float(r["build_s"]) for r in built)
    return dict(first=first, built=built, copies=cop, tc=tc, tcb=tcb, rates=rates, per_call=per_call,
                scaled=scaled, with_build=with_build)


def pct_of(new, old):
    return fmt_pct(100 * (new / old - 1))


def point_axis(svg, x, y, w, h, yaxis, ylabel, yfmt):
    return axes(svg, x, y, w, h, (-2, 80), yaxis, "walk point n (D = 3.0109375 - (n + 1) 3.125e-5)", ylabel,
                xfmt=lambda v: f"W{v:g}", yfmt=yfmt)


def kind_marker(svg, r, xm, ym, v, title):
    slot, shape = KIND[r["start"]]
    marker(svg, SHAPES[shape], xm(r["n"]), ym(v), SERIES[slot], title)


def b1_rule(svg, xm, y, h, first):
    """a dashed rule between the last build that passed B1 and the first that failed"""
    px = xm(first - 0.5)
    svg.add(f'<line x1="{px:.1f}" y1="{y:.1f}" x2="{px:.1f}" y2="{y + h:.1f}" stroke="{INK_SOFT}" '
            f'stroke-width="1" stroke-dasharray="4 3"/>')
    svg.text(px + 5, y + 12, f"B1 fails from W{first} on", size=10, fill=INK_SOFT)


def planted():
    """the margin fit on the planted quadratic, rounded as the logs print: exit 0 if it finds the planted zero"""
    ns = [int(r["point"][1:]) for r in load("walk_cost.csv") if r["model_margin"]]
    ms = [(n, float(f"{polyval(PLANTED, n):.4e}")) for n in ns]
    true = zero_of(PLANTED, ns[-1])
    fit = margin_fits(ms)
    zs = [w[2] for w in fit["wins"] if w[2] is not None]
    ok = abs(fit["zero"] - true) <= 0.05 and min(zs) <= true <= max(zs)
    print(f"planted zero W{true:.4f}; fit (degree {DEG}) over all W{fit['zero']:.4f}, windows W{min(zs):.4f} to "
          f"W{max(zs):.4f}: {'pass' if ok else 'FAIL'} (bar 0.05 and a bracket)")
    return 0 if ok else 1


def main():
    if "--planted" in sys.argv:
        global DEG
        DEG = 1 if "--mutate=linear" in sys.argv else 2
        sys.exit(planted())
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else os.path.join(HERE, "walk_cost.svg")
    rows = load("walk_cost.csv")
    for r in rows:
        r["n"] = int(r["point"][1:])
        r["d"] = float(r["D"])
    pts = [r for r in rows if r["wall_s"]]  # the points with a solve record
    for r in pts:
        r["calls"] = [float(t) for t in r["call_s"].split()]
        r["wall"] = float(r["wall_s"])
    prof = load("jacobian_profile.csv")
    W, X, PW, PH = 900, 100, 640, 200
    svg = Svg(W)
    hi, lo = max(pts, key=lambda r: r["d"]), min(pts, key=lambda r: r["d"])
    # D's range in whole steps of 1e-4, with at least a quarter step beyond the points at both ends
    xr = (math.floor(lo["d"] * 1e4 - 0.25) / 1e4, math.ceil(hi["d"] * 1e4 + 0.25) / 1e4)
    xf = lambda v: f"{v:.4f}"  # noqa: E731

    # 1. seconds per Newton call
    y0 = caption(svg, 16, 22, f"Seconds per Newton call, walk points {hi['point']} to {lo['point']} (D {hi['D']} down to "
                 f"{lo['D']}), M 320, 22 nodes", "each call forms one f64 Jacobian; color is the lane's thread count")
    xm, ym = axes(svg, X, y0, PW, PH, xr, (1000, 3000), "dimension D", "seconds per call (lower is better)",
                  xfmt=xf, yfmt=lambda v: f"{v:,.0f}")
    thr = sorted({r["threads"] for r in pts}, key=int, reverse=True)
    for r in pts:
        c = SERIES[thr.index(r["threads"])]
        for k, t in enumerate(r["calls"]):
            marker(svg, SHAPES[0], xm(r["d"]), ym(t), c, f"{r['point']} D {r['D']} call {k + 1}: {t:,.0f} s, "
                   f"{r['threads']} threads")
    # each thread count named in the empty corner nearest its points: the 10-thread lane holds the low D, the
    # 8-thread points sit at the highest D
    for i, t in enumerate(thr):
        own = [q for q in pts if q["threads"] == t]
        if statistics.mean(q["d"] for q in own) < statistics.mean(q["d"] for q in pts):
            svg.text(xm(xr[0]) + 8, ym(2900), f"{t} threads", size=11, fill=SERIES[i])
        else:
            svg.text(xm(xr[1]) - 8, ym(1150), f"{t} threads: {spans([q['point'] for q in own])}", size=11,
                     fill=SERIES[i], anchor="end")
    new = [r for r in pts if r["point"] in MAIN_BUILD]
    old = [r for r in pts if r["point"] in BEFORE]
    mean = lambda rs: sum(t for r in rs for t in r["calls"]) / sum(len(r["calls"]) for r in rs)  # noqa: E731
    jump = 100 * (mean(new) / mean(old) - 1)
    top = max(new, key=lambda r: r["calls"][0])
    callout(svg, xm(top["d"]), ym(top["calls"][0]), f"{', '.join(MAIN_BUILD)} on main's build (venv-1294): "
            f"{jump:+.1f}% against {spans(BEFORE)}", dx=40, dy=10)
    better_hint(svg, X, y0, PW, PH, where="right", label="faster", reverse=True)

    # 2. the valley segment's steps against the state's own plan
    y1 = y0 + PH + 64
    y1 = caption(svg, 16, y1, "The tilted valley segment: steps used against the converged state's own plan there",
                 "the walk keeps one plan, replanned from W53 on (raw R4); pilot.py's bar 5 fails once the own plan needs "
                 "more steps than are used")
    steps = [int(r[k]) for r in pts for k in ("own_valley_steps", "valley_steps")]
    # the range in whole hundreds, with a hundred spare above the highest so its marker stays inside
    vlo, vhi = 100 * (min(steps) // 100), 100 * (max(steps) // 100 + 2)
    xm2, ym2 = axes(svg, X, y1, PW, PH, xr, (vlo, vhi), "dimension D", "Taylor steps in the valley segment",
                    xfmt=xf, yfmt=lambda v: f"{v:,.0f}")
    gray = SERIES[-1]
    for r in pts:
        marker(svg, SHAPES[1], xm2(r["d"]), ym2(int(r["valley_steps"])), gray,
               f"{r['point']} D {r['D']}: {r['valley_steps']} steps used")
        marker(svg, SHAPES[0], xm2(r["d"]), ym2(int(r["own_valley_steps"])), SERIES[0],
               f"{r['point']} D {r['D']}: own plan {r['own_valley_steps']}, headroom {r['valley_headroom']}")
    svg.text(xm2(hi["d"]), ym2(int(hi["valley_steps"])) - 12, "steps used", size=11, fill=INK_SOFT, anchor="end")
    mid = min(pts, key=lambda r: abs(r["d"] - (xr[0] + 0.7 * (xr[1] - xr[0]))))  # a point 70% of the way along D
    svg.text(xm2(mid["d"]), ym2(int(mid["own_valley_steps"])) - 20, "the state's own plan", size=11, fill=SERIES[0],
             anchor="middle")
    over = int(lo["valley_headroom"]) < 0
    callout(svg, xm2(lo["d"]), ym2(int(lo["own_valley_steps"])),
            f"{lo['point']}: own plan {lo['own_valley_steps']}, {-int(lo['valley_headroom'])} over the steps used" if over
            else f"{lo['point']}: {lo['valley_headroom']} steps left", dx=24, dy=150)
    better_hint(svg, X, y1, PW, PH, where="right", label="more room", reverse=True)

    # 3. seconds per walk point, by how its start was made
    cost = copy_cost(pts)
    first, rt = cost["first"], cost["rates"]
    newest = max(pts, key=lambda r: r["n"])
    y2 = y1 + PH + 64
    y2 = caption(svg, 16, y2, "Seconds per walk point, by how its start was made",
                 "built: march_rn.py --build --keep_chart, gated by check B1; copy: an earlier point's state; two lanes "
                 "run side by side; the build's own seconds are not counted")
    xm3, ym3 = point_axis(svg, X, y2, PW, PH, (0, 14000), "seconds per walk point (lower is better)",
                          lambda v: f"{v:,.0f}")
    b1_rule(svg, xm3, y2, PH, first)
    for r in pts:
        kind_marker(svg, r, xm3, ym3, r["wall"], f"{r['point']} D {r['D']}: {r['wall']:,.0f} s, {r['start']} start, "
                    f"{r['newton_calls']} Newton calls")
    c0, c1 = cost["copies"][0]["n"], cost["copies"][-1]["n"]
    svg.add(f'<line x1="{xm3(c0):.1f}" y1="{ym3(rt["mean"]):.1f}" x2="{xm3(c1):.1f}" y2="{ym3(rt["mean"]):.1f}" '
            f'stroke="{SERIES[0]}" stroke-width="1.5" stroke-dasharray="5 4"/>')
    saved = pct_of(len(cost["copies"]) * rt["mean"], cost["tc"])
    svg.text(xm3(c0 + 1), ym3(rt["mean"]) + 24, f"at the built rate: {saved} of W{c0}-W{c1}'s time, "
             f"{(cost['tc'] - len(cost['copies']) * rt['mean']) / 3600:.1f} lane hours fewer", size=11, fill=SERIES[0])
    bl = [r["n"] for r in cost["built"]]
    svg.text(xm3(first - 0.5) - 6, ym3(rt["mean"]) + 24, "built: 1 call each", size=11, fill=SERIES[0], anchor="end")
    other = {}                                          # the copy starts that did not take 3 calls, by their count
    for r in pts:
        if r["n"] >= first and r["newton_calls"] != "3":
            other.setdefault(int(r["newton_calls"]), []).append(r["point"])
    other_s = ", ".join(f"{spans(v)}: {k}" for k, v in sorted(other.items())) or "none"
    svg.text(xm3(first + 2), ym3(11600), f"copy starts W{first}-W{newest['n']}: 3 calls ({other_s})",
             size=11, fill=SERIES[1])
    w0 = min(pts, key=lambda r: r["n"])
    callout(svg, xm3(w0["n"]), ym3(w0["wall"]), f"W{w0['n']}: re-noded, {w0['newton_calls']} calls", dx=30,
            dy=ym3(4300) - ym3(w0["wall"]))
    better_hint(svg, X, y2, PW, PH, where="right", label="faster", reverse=True)

    # 4. Newton calls per walk point
    y3 = y2 + PH + 64
    y3 = caption(svg, 16, y3, "Newton calls per walk point, by how its start was made",
                 f"a built start begins near max|F| {statistics.median(float(r['F_start']) for r in cost['built']):.0e}, a "
                 f"copy near {statistics.median(float(r['F_start']) for r in cost['copies']):.0e}; chord steps finish "
                 f"each point (W1-W8 ran without them)")
    PH4 = 140
    xm4, ym4 = point_axis(svg, X, y3, PW, PH4, (0, 6), "Newton calls (lower is better)", lambda v: f"{v:g}")
    for r in pts:
        kind_marker(svg, r, xm4, ym4, int(r["newton_calls"]), f"{r['point']} D {r['D']}: {r['newton_calls']} Newton "
                    f"calls, {r['chord_steps']} chord steps, start max|F| {float(r['F_start']):.2e}")
    five = [r for r in pts if r["newton_calls"] == "5"]
    if five:
        svg.text(xm4(max(r["n"] for r in five)) + 12, ym4(5) + 4, f"copy starts {spans([r['point'] for r in five])}: "
                 f"5 calls, no chord steps (pilot dd3c394b)", size=11, fill=SERIES[1])
    svg.text(xm4(first + 2), ym4(3) - 12, "copy starts: 3 calls", size=11, fill=SERIES[1])
    svg.text(xm4(min(bl)), ym4(1) - 12, "built starts: 1 call", size=11, fill=SERIES[0])
    svg.text(xm4(w0["n"]) + 10, ym4(int(w0["newton_calls"])) + 4, f"W{w0['n']}: re-noded start", size=11,
             fill=INK_SOFT)
    four = [r for r in pts if r["n"] >= first and r["newton_calls"] == "4"]
    for r in four:
        svg.text(xm4(r["n"]) + 10, ym4(4) + 4, f"W{r['n']}: 4 calls", size=11, fill=SERIES[1])
    better_hint(svg, X, y3, PW, PH4, where="right", label="fewer", reverse=True)

    # 5. the kept chart's model margin at each build, against B1's bar, and its quadratic taken to zero
    ms = [(r["n"], float(r["model_margin"])) for r in rows if r["model_margin"]]
    fit = margin_fits(ms)
    zs = [w[2] for w in fit["wins"]]
    z, dz = fit["zero"], D_TOP - (fit["zero"] + 1) * H
    y4 = y3 + PH4 + 64
    y4 = caption(svg, 16, y4, "The kept chart's model margin min(c - x + omega x_theta) at each build, against check "
                 "B1's bar", f"the kernel divides every Taylor coefficient of p by x (x - c - omega x_theta), minus x "
                 f"times this margin; dashed: the quadratic through the {len(ms)} build margins (la.polyfit)")
    xm5, ym5 = point_axis(svg, X, y4, PW, PH, (-1.6e-4, 7e-4), "model margin (1e-4, higher is better)",
                          lambda v: f"{v * 1e4:g}")
    svg.line(X, ym5(0), X + PW, ym5(0), INK_SOFT)
    svg.add(f'<line x1="{X:.1f}" y1="{ym5(B1_BAR):.1f}" x2="{X + PW:.1f}" y2="{ym5(B1_BAR):.1f}" stroke="{INK_SOFT}" '
            f'stroke-width="1" stroke-dasharray="6 3"/>')
    svg.text(X + PW - 4, ym5(B1_BAR) - 6, f"B1 bar {B1_BAR:.1e} (0.8 eps0)", size=11, fill=INK_SOFT, anchor="end")
    curve = [(n, polyval(fit["quad"], n)) for n in [ms[0][0] + 0.5 * k for k in range(int(2 * (z - ms[0][0])) + 1)]]
    curve.append((z, 0.0))
    svg.add('<polyline points="' + " ".join(f"{xm5(n):.1f},{ym5(v):.1f}" for n, v in curve) + f'" fill="none" '
            f'stroke="{INK_SOFT}" stroke-width="1.5" stroke-dasharray="5 4"/>')
    for r in rows:
        if r["model_margin"]:
            ok = r["b1"] == "pass"
            marker(svg, SHAPES[1 if ok else 0], xm5(r["n"]), ym5(float(r["model_margin"])), SERIES[0 if ok else 1],
                   f"{r['point']} D {r['D']}: model margin {r['model_margin']}, min x_xi {r['min_xxi']}, B1 {r['b1']}")
        elif r["margin_min"]:
            marker(svg, SHAPES[2], xm5(r["n"]), ym5(float(r["margin_min"])), SERIES[-1],
                   f"{r['point']} D {r['D']}: no build; the solve's least margin {float(r['margin_min']):.4e}")
    nb = [r["n"] for r in rows if not r["model_margin"]]
    svg.text(xm5(0), ym5(6.4e-4), f"no build ({spans(['W%d' % n for n in nb])}): the converged state's margin",
             size=11, fill=INK_SOFT)
    ps = [n for n, _ in ms if n < first]
    svg.text(xm5(min(ps) + 1), ym5(5.6e-4), f"B1 passed, W{min(ps)}-W{max(ps)}: built starts", size=11,
             fill=SERIES[0])
    svg.text(xm5(first), ym5(0.9e-4), f"B1 failed, W{first}-W{ms[-1][0]}: copy starts", size=11, fill=SERIES[1])
    m23 = dict(ms)[first]
    callout(svg, xm5(first), ym5(m23), f"W{first}: {m23:.4e}, the first below the bar", dx=40, dy=-22)
    callout(svg, xm5(z), ym5(0), f"zero at W{z:.1f} (D {dz:.5f}); fit windows W{min(zs):.2f}-W{max(zs):.2f}",
            dx=-24, dy=18)
    better_hint(svg, X, y4, PW, PH, where="right", label="more room")

    # 6. steps per segment at the lowest point
    y5 = y4 + PH + 64
    seg = [int(s) for s in lo["seg_steps"].split()]
    y5 = caption(svg, 16, y5, f"Taylor steps per segment at {lo['point']} (D {lo['D']}): {sum(seg):,} in all",
                 "segments in order outward from the centre; the Jacobian's time grows with each segment's steps")
    xm6, ym6 = axes(svg, X, y5, PW, PH, (0.5, len(seg) + 0.5, ), (1, 10000, "log"), "segment, outward",
                    "Taylor steps (log)", xfmt=lambda v: f"{v:g}" if v == int(v) else "",
                    yfmt=lambda v: f"{v:,.0f}")
    big = max(range(len(seg)), key=lambda i: seg[i])
    for i, s in enumerate(seg):
        marker(svg, SHAPES[0], xm6(i + 1), ym6(s), SERIES[0] if i != big else SERIES[1],
               f"segment {i + 1}: {s} steps ({100 * s / sum(seg):.1f}%)")
    callout(svg, xm6(big + 1), ym6(seg[big]), f"the tilted valley: {seg[big]:,} ({100 * seg[big] / sum(seg):.0f}%)",
            dx=40, dy=-20)
    better_hint(svg, X, y5, PW, PH, where="right", label="cheaper", reverse=True)

    # 7. where the f64 Jacobian's time goes, two profiled windows
    y6 = y5 + PH + 64
    y6 = caption(svg, 16, y6, "Where two profiled windows of the f64 Jacobian spent their time (innermost frame)",
                 "macOS sample at 1 ms; each window is seconds long and shows the segment its threads were in, "
                 "not the whole Jacobian; * a shorter part is less time there")
    groups = list(dict.fromkeys(r["group"] for r in prof))
    names = list(dict.fromkeys(r["profile"] for r in prof))
    label = {n: (f"M {next(r['M'] for r in prof if r['profile'] == n)}, "
                 f"{next(r['form'] for r in prof if r['profile'] == n)} D products") for n in names}
    BH, gap = 30, 22
    xm7, _ = axes(svg, X + 120, y6, PW - 120, len(names) * (BH + gap) + gap, (0, 100), (0, 1),
                  "share of the busy samples (%)", "window", xfmt=lambda v: f"{v:g}%", yfmt=lambda v: "")
    for j, n in enumerate(names):
        yb = y6 + gap + j * (BH + gap)
        svg.text(X + 88, yb + BH / 2 + 4, label[n], size=11, fill=INK, anchor="end")
        x0 = 0.0
        for i, g in enumerate(groups):
            r = next(r for r in prof if r["profile"] == n and r["group"] == g)
            s = 100 * float(r["share"])
            col = SERIES[-1] if g == "other" else SERIES[i]
            segment(svg, xm7(x0), xm7(x0 + s), yb, BH, col, f"{label[n]}: {g} {s:.1f}% ({r['self_samples']} samples)",
                    label=[f"{s:.0f}%"] if s >= 4 else None, ink=WHITE)
            x0 += s
    ph = len(names) * (BH + gap) + gap
    ly = y6 + ph + 52
    items = [(g, SERIES[-1] if g == "other" else SERIES[i]) for i, g in enumerate(groups)]
    for k, (g, col) in enumerate(items):  # a key on a fixed grid: each dot at its column's left edge, its name after it
        kx, ky = X + 120 + (k % 3) * 180, ly + 16 * (k // 3)
        svg.add(f'<circle cx="{kx:.1f}" cy="{ky - 4}" r="4.5" fill="{col}"/>')
        svg.text(kx + 9, ky, g, size=11, fill=INK)
    ly += 16 * ((len(items) - 1) // 3)
    better_hint(svg, X + 120, y6, PW - 120, ph, where="axis", label="less time*", reverse=True)
    warn = ["the profiles ran on the loaded MacBook Air; the M 320 window shows the valley segment only"]
    srcs = ["hp/data/walk_cost.csv and hp/data/jacobian_profile.csv (hp/export_walk_cost.py); fits by solver/proof/la.py"]
    height = footnote(svg, srcs, MACHINES, warn, ly + 30, REPO)
    open(out, "w").write(svg.finish(height))
    print("wrote", out)
    print("| point | D | threads | start | calls (s) | wall (s) | chord steps | start max|F| | valley used | own plan | "
          "headroom | build | model margin | B1 |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        if r["wall_s"]:
            print(f"| {r['point']} | {r['D']} | {r['threads']} | {r['start']} | {' '.join(f'{t:.0f}' for t in r['calls'])} "
                  f"| {r['wall']:,.1f} | {r['chord_steps']} | {float(r['F_start']):.2e} | {r['valley_steps']} | "
                  f"{r['own_valley_steps']} | {r['valley_headroom']} | {r['build'] or '-'} | {r['model_margin'] or '-'} | "
                  f"{r['b1'] or '-'} |")
        else:
            print(f"| {r['point']} | {r['D']} | | | running | | | | | | | {r['build']} | {r['model_margin']} | {r['b1']} |")
    tb = len(cost["copies"]) * rt["mean"]
    print(f"\nWhat the copy starts cost, W{c0}-W{c1} ({len(cost['copies'])} points, lane seconds; the built rate from "
          f"{spans([r['point'] for r in cost['built']])})")
    print("| estimate of the built-start seconds | per point | W%d-W%d at that rate (s) | copies' time (s) | "
          "built against copies |" % (c0, c1))
    print("|---|---|---|---|---|")
    for name, v in [("built points' mean", rt["mean"]), ("mean - sd", rt["mean"] - rt["sd"]),
                    ("mean + sd", rt["mean"] + rt["sd"]), ("fastest built point", rt["lo"]),
                    ("slowest built point", rt["hi"])]:
        print(f"| {name} | {v:,.1f} | {len(cost['copies']) * v:,.0f} | {cost['tc']:,.1f} | "
              f"{pct_of(len(cost['copies']) * v, cost['tc'])} |")
    print(f"| each copy's seconds per call x the built points' {statistics.mean(cost['per_call']):.4f} "
          f"(sd {statistics.stdev(cost['per_call']):.4f}) | | {cost['scaled']:,.0f} | {cost['tc']:,.1f} | "
          f"{pct_of(cost['scaled'], cost['tc'])} |")
    print(f"| with each build's seconds (built mean {cost['with_build']:,.1f}) | | "
          f"{len(cost['copies']) * cost['with_build']:,.0f} | {cost['tcb']:,.1f} | "
          f"{pct_of(len(cost['copies']) * cost['with_build'], cost['tcb'])} |")
    print(f"copies against the built mean: {pct_of(cost['tc'], tb)}; lane hours lost {(cost['tc'] - tb) / 3600:.1f} of "
          f"{cost['tc'] / 3600:.1f}")
    a, b, c = fit["quad"]
    print(f"\nThe kept chart's model margin, {len(ms)} builds W{ms[0][0]}-W{ms[-1][0]} (la.polyfit)")
    print(f"linear over all: {fit['lin'][0]:.4e} per point, zero at W{fit['lin_zero']:.2f}, largest residual "
          f"{fit['lin_resid']:.2e}")
    print(f"quadratic over all: {a:.4e} n^2 + {b:.4e} n + {c:.4e}, slope {b + 2 * a * ms[0][0]:.4e} at W{ms[0][0]} and "
          f"{b + 2 * a * ms[-1][0]:.4e} at W{ms[-1][0]}, largest residual {fit['quad_resid']:.2e} (the logs print "
          f"5 digits, a step of 1e-8)")
    print(f"zero at W{z:.3f}, D {dz:.7f}; quadratics over the {len(fit['wins'])} windows of at least {MIN_WINDOW} "
          f"margins that start at W{ms[0][0]} or end at W{ms[-1][0]}: W{min(zs):.3f} to W{max(zs):.3f} "
          f"(D {D_TOP - (max(zs) + 1) * H:.7f} to {D_TOP - (min(zs) + 1) * H:.7f})")
    print("| window | margins | zero | largest residual |")
    print("|---|---|---|---|")
    for w in sorted(fit["wins"], key=lambda w: (w[0] != ms[0][0], w[1] - w[0])):
        k = sum(1 for n, _ in ms if w[0] <= n <= w[1])
        if k % 8 == 4 or k == len(ms):
            print(f"| W{w[0]}-W{w[1]} | {k} | W{w[2]:.3f} | {w[3]:.2e} |")
    print("\n| profile | " + " | ".join(groups) + " |")
    print("|---|" + "---|" * len(groups))
    for n in names:
        print(f"| {label[n]} | " + " | ".join(f"{100 * float(next(r['share'] for r in prof if r['profile'] == n and r['group'] == g)):.1f}%"
                                              for g in groups) + " |")


if __name__ == "__main__":
    main()
