#!/usr/bin/env python3
"""reversal_panels.py: the reversal of the field on the past light cone in solutions 1 to 6 against the exact one,
dg/dtau = (1 - g^2)(sqrt(D-1) + g), with g = sqrt 2 dphi/dln r and tau = -ln r (#1326; notes/CENTER_POLE_SIXTH.md).

The states are those of the raw-data repositories choptuik-large-d-raw (RAW) and choptuik-large-d-raw2 (RAW2), as
clones or as the files taken out of them with git archive, and solver/cauchy/data/cone_data.csv.  The flow program's
states (solutions 5 and 6 where the other program has none) need its tracker to print phi on the cone:

    cp -R solver/newmath/flow_period /tmp/flowcone/solver/newmath/  (keep that path)
    (cd /tmp/flowcone && git apply .../center_pole_sixth_cone.patch)
    cargo build --release --manifest-path /tmp/flowcone/solver/newmath/flow_period/Cargo.toml

    reversal_panels.py states RAW RAW2 FLOWCONE [--procs=5] [--mutate=dim]
        reversal_panels.csv: the rising reversal of each solution at D = 3.5, 4, 5 and 6, for the panels.
        reversal_departure.csv: every state at D 3.2 to 8.  speed is the largest |dg/dtau - exact at the same g| on the
        rising reversal, as a percent of the largest exact speed; curve is the largest |g - exact g| within a quarter
        period of the zero of g.  identity is the largest |g^2 - (y - y'/(D-3+y))| of a flow state, g from its phi and
        y = (D-3)(g_mass/gbar - 1) from its metric.  FLOWCONE is the patched tracker.  Exits 1 when an identity
        exceeds 1e-6.  dim takes D-2 for D-3 there and must exit 1.  A mutation writes nothing.
    reversal_panels.py check [--mutate=shift|swap]
        the CSV against what it must repeat.  The states of reversal_speed.csv give its miss again within 2e-4, and a
        flow state gives the other program's speed departure within 0.05 of a percent at the same solution and D.
        shift adds 1e-3 to the departures, swap takes the flow state of the next solution.  Each must exit 1.
    reversal_panels.py table
        the departures by solution and the states that pass 1, 3 and 10 percent.
    reversal_panels.py plot [--check] [--mutate=stale]
        reversal_panels.svg and reversal_departure.svg from the two CSV files.  --check exits 1 when either is not what
        the CSV files give.  stale, with --check, takes the first state out of the CSV files as read and must exit 1.
"""
import csv
import math
import os
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.interpolate import make_interp_spline

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CURVES = os.path.join(HERE, "reversal_panels.csv")
TABLE = os.path.join(HERE, "reversal_departure.csv")
PANELS = (3.5, 4, 5, 6)
BAR = (3.2, 8.0)
LEVELS = (1, 3, 10)
FOLDERS = ("I1326-flow-low-mm5/sol", "I1326-flow-mm5/sol", "I1326-flow6-mm5/sol", "I1326-growthdd/states", "I1326-flowperiods-mm5/sol")
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")

sys.path.insert(0, HERE)


def modules():
    """reversal.py with the modules that read the other program's states"""
    argv, sys.argv = sys.argv, sys.argv[:1]
    import reversal as R
    _, cone_law, Q = R.best_states([])
    import rt_limit
    sys.argv = argv
    return R, cone_law, Q, rt_limit


def exact_top(s):
    x = np.linspace(-1, 1, 200001)
    return float(((1 - x * x) * (s + x)).max())


def measure(S, D):
    """speed departure in percent, curve departure, and the rising reversal as (g, dg/dtau)"""
    s, e = math.sqrt(D - 1), 1e-4
    t = S.tau0 + S.off
    v, d = S.v, (S.g(t - 2 * e) - 8 * S.g(t - e) + 8 * S.g(t + e) - S.g(t + 2 * e)) / (12 * e)
    use = (np.abs(v) < 0.999) & (d > 0)
    miss = float(np.abs(d - (1 - v * v) * (s + v))[use].max())
    i = j = int(np.argmin(np.abs(S.off)))
    while i > 0 and d[i - 1] > 0:
        i -= 1
    while j < len(d) - 1 and d[j + 1] > 0:
        j += 1
    g, rate = v[i:j + 1], d[i:j + 1]
    assert np.all(np.diff(g) > 0), "g is not monotone on the rising reversal"
    grid = np.linspace(-0.96, 0.96, 97)
    grid = grid[(grid >= g[0]) & (grid <= g[-1])]
    return miss, 100 * miss / exact_top(s), S.curve(D), list(zip(grid, np.interp(grid, g, rate)))


def flow_state(R, path, D, binary):
    """(State, identity, half period) of a flow state, from the patched tracker's s, dphi/dX, g1, y, phi"""
    h = float(open(path).read().split("\n")[2].split()[0])
    out = subprocess.run([binary, "track", path, "rtol=1e-15"], capture_output=True, text=True, check=True).stdout
    t = np.array([[float(v) for v in line.split()] for line in out.split("\n") if line], ndmin=2)
    assert t.shape[1] == 5, "the tracker does not print phi on the cone: build it with center_pole_sixth_cone.patch"
    s, y, phi = t[:, 0], t[:, 3], t[:, 4]
    ext = np.r_[s - h, s, s + h]
    dphi = make_interp_spline(ext, np.r_[-phi, phi, -phi], k=5).derivative()
    dy = make_interp_spline(ext, np.r_[y, y, y], k=5).derivative()

    def g(tau):
        tau = np.asarray(tau, float)
        m = np.floor(tau / h)
        return -math.sqrt(2) * np.where(m % 2, -1.0, 1.0) * dphi(tau - m * h)

    n = D - 2 + (1 if MUT == "dim" else 0)
    identity = float(np.abs(g(s) ** 2 - (y - dy(s) / (n - 1 + y))).max())
    fine = g(h * np.arange(1024) / 1024)
    return R.State(g, h, float(np.mean(fine * fine))), identity, h


def read_one(job):
    kind, k, D, path, binary = job
    R, cone_law, Q, rt_limit = modules()
    identity = None
    if kind == "rt":
        st = rt_limit.load_state(path)
        assert abs(st["D"] - D) < 1e-9, (path, st["D"], D)
        S = R.from_rt(Q, st)
    elif kind == "polar":
        found = {(k_, float(D_)): v for (k_, D_), v in cone_law.cone_rows().items()}[k, D]
        M, Delta, m = found[0]
        S = R.from_samples(Q, m, Delta)
    else:
        S, identity, _ = flow_state(R, path, D, binary)
    miss, percent, curve, points = measure(S, D)
    return kind, k, D, float(S.H), miss, percent, curve, identity, points


def flow_files(raw2):
    """{(solution, D): path}: the finest grid's file of each accepted state of flow_period.csv"""
    out = {}
    for r in csv.DictReader(open(os.path.join(HERE, "flow_period.csv"))):
        k, D, half = int(r["solution"]), float(r["D"]), float(r["period"]) / 2
        found = []
        for i, folder in enumerate(FOLDERS):
            d = os.path.join(raw2, folder)
            for name in sorted(os.listdir(d)) if os.path.isdir(d) else []:
                m = re.fullmatch(rf"s{k}_{r['D']}(?:_G(\d))?\.txt", name)
                if m and abs(float(open(os.path.join(d, name)).read().split("\n")[2].split()[0]) - half) < 1e-5:
                    found.append((int(m[1] or 1), -i, os.path.join(d, name)))
        if found:
            out[k, D] = max(found)[2]
    return out


def states(raw, raw2, binary):
    R, cone_law, _, _ = modules()

    def find(source):
        return next(p for p in (os.path.join(raw2, source), os.path.join(raw, source)) if os.path.exists(p))

    jobs, source = {}, {}
    rows = list(csv.DictReader(open(os.path.join(HERE, "reversal.csv"))))
    listed = [(int(r["solution"]), float(r["D"]), r["source"]) for r in rows if r["kind"] == "rt" and BAR[0] <= float(r["D"]) <= BAR[1]]
    for k, D, src in listed + [(1, 3.5, "I1274-countlow-dh610/states/s1_D3.5_M32n.rts")]:
        jobs["rt", k, D], source["rt", k, D] = find(src), src
    for k, D in sorted((k, float(D)) for k, D in cone_law.cone_rows()):
        if BAR[0] <= D <= BAR[1] and ("rt", k, D) not in jobs:
            jobs["polar", k, D], source["polar", k, D] = "", "solver/cauchy/data/cone_data.csv"
    flow = flow_files(raw2)
    for (k, D), path in sorted(flow.items()):
        jobs["flow", k, D], source["flow", k, D] = path, os.path.relpath(path, raw2)
    with ProcessPoolExecutor(int(KW.get("procs", 5))) as pool:
        got = list(pool.map(read_one, [(*key, path, binary) for key, path in sorted(jobs.items())]))
    table, curves, worst = [], [], 0.0
    for kind, k, D, H, miss, percent, curve, identity, points in sorted(got, key=lambda a: (a[1], a[2], a[0])):
        table.append(dict(solution=k, D=f"{D:.10g}", kind=kind, half_period=f"{H:.6f}", miss=f"{miss:.6f}", speed=f"{percent:.4f}",
                          curve=f"{curve:.3e}", identity="" if identity is None else f"{identity:.1e}", source=source[kind, k, D]))
        worst = max(worst, identity or 0.0)
        flown = kind == "flow" and (("rt", k, D) in jobs or k < 5)
        if D in PANELS and not flown:
            curves += [dict(D=f"{D:g}", solution=k, kind=kind, g=f"{g:.2f}", dg_dtau=f"{d:.5f}") for g, d in points]
        print(f"solution {k} D {D:<8g} {kind:5s} speed {percent:8.4f} %  curve {curve:.3e}" + (f"  identity {identity:.1e}" if identity is not None else ""), flush=True)
    ok = worst < 1e-6
    print(("PASS" if ok else "FAIL") + f" g^2 from phi and from the metric differ by at most {worst:.1e} on {sum(r['kind'] == 'flow' for r in table)} flow states")
    if MUT is None:
        for path, data in ((TABLE, table), (CURVES, curves)):
            with open(path, "w", newline="") as f:
                w = csv.DictWriter(f, list(data[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(data)
        print(f"{len(table)} states in reversal_departure.csv, {len(curves)} points in reversal_panels.csv")
    return 0 if ok else 1


def departures():
    return [dict(r, solution=int(r["solution"]), D=float(r["D"]), miss=float(r["miss"]), speed=float(r["speed"]), curve=float(r["curve"])) for r in csv.DictReader(open(TABLE))]


def best():
    """one row per solution and D: the other program's state, then the polar samples, then the flow state"""
    out = {}
    for r in departures():
        key = r["solution"], r["D"]
        if key not in out or ("rt", "polar", "flow").index(r["kind"]) < ("rt", "polar", "flow").index(out[key]["kind"]):
            out[key] = r
    return out


def check():
    assert MUT in (None, "shift", "swap"), MUT
    rows = {(r["kind"], r["solution"], r["D"]): r for r in departures()}
    ok = True

    def say(good, text):
        print(("PASS " if good else "FAIL ") + text)
        return good

    off = []
    for r in csv.DictReader(open(os.path.join(HERE, "reversal_speed.csv"))):
        k, D = int(r["solution"]), float(r["D"])
        off.append((abs(rows["rt", k, D]["miss"] + (1e-3 if MUT == "shift" else 0) - float(r["miss"])), k, D))
    ok &= say(max(off)[0] < 2e-4, f"{len(off)} states of reversal_speed.csv: the miss again within {max(off)[0]:.1e} (solution {max(off)[1]}, D {max(off)[2]:g})")
    pairs = []
    for (kind, k, D), r in rows.items():
        if kind != "flow":
            continue
        other = rows.get(("rt", k, D))
        if MUT == "swap":
            r = rows.get(("flow", k + 1, D), r)
        if other:
            pairs.append((abs(r["speed"] + (0.1 if MUT == "shift" else 0) - other["speed"]), k, D, r["speed"], other["speed"]))
    for p in sorted(pairs, key=lambda p: (p[1], p[2])):
        print(f"  solution {p[1]} D {p[2]:g}: flow {p[3]:.4f} %, other program {p[4]:.4f} %")
    ok &= say(len(pairs) > 5 and max(pairs)[0] < 0.05, f"{len(pairs)} states of both programs: speed departures within {max(pairs)[0]:.3f} of a percent")
    return 0 if ok else 1


def table():
    rows = best()
    print("| solution | states | D | largest speed departure | largest curve departure |" + "".join(f" over {v} % at D |" for v in LEVELS))
    print("|" + "---|" * (5 + len(LEVELS)))
    for k in range(1, 7):
        mine = sorted((D, r) for (k_, D), r in rows.items() if k_ == k)
        top = max(mine, key=lambda a: a[1]["speed"])
        cur = max(mine, key=lambda a: a[1]["curve"])
        over = []
        for level in LEVELS:
            hit = [D for D, r in mine if r["speed"] > level]
            over.append("none" if not hit else "all" if len(hit) == len(mine) else f"{len(hit)}: {min(hit):g} to {max(hit):g}")
        print(f"| {k} | {len(mine)} | {mine[0][0]:g} to {mine[-1][0]:g} | {top[1]['speed']:.2f} % at D {top[0]:g} | {cur[1]['curve']:.3f} at D {cur[0]:g} | " + " | ".join(over) + " |")
    for k in range(1, 7):
        print(f"solution {k}: " + " ".join(f"{D:g}:{r['speed']:.2f}" for (k_, D), r in sorted(rows.items()) if k_ == k))
    return 0


def draw():
    """the two figures as text"""
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    from solution_colors import ramp
    color = ramp([1, 2, 3, 4, 5, 6])
    points, rows = list(csv.DictReader(open(CURVES))), best()
    if MUT == "stale":
        points = points[1:]
        del rows[min(rows)]
    plain = lambda v: f"{v:g}".replace("-", "\u2212")
    url = "https://github.com/nmoinvaz/choptuik-large-d"

    def key(svg, y, extra=None):
        x = 22
        if extra:
            svg.line(x, y, x + 26, y, G.INK, 5)
            svg.text(x + 34, y + 5, extra, size=13.5, fill=G.INK)
            x += 190
        for k in range(1, 7):
            svg.line(x, y, x + 20, y, color[k], 2.4)
            svg.add(f'<circle cx="{x + 10}" cy="{y}" r="4.5" fill="{color[k]}"/>')
            svg.text(x + 27, y + 5, f"solution {k}", size=13.5, fill=G.INK)
            x += 112

    svg = G.Svg(1000)
    y0 = G.caption(svg, 16, 26, "Between its rests the field reverses along one exact curve in the higher solutions",
                   "g = \u221a2 d\u03c6/d ln r on the past light cone, \u03c4 = \u2212ln r. Thick line: dg/d\u03c4 = (1 \u2212 g\u00b2)(\u221a(D \u2212 1) + g), nothing fitted. Thin lines and dots: the solutions.")
    key(svg, y0 + 16, "exact reversal")
    top, high = y0 + 66, 270
    for a, D in enumerate(PANELS):
        px, py, s = 72 + 490 * (a % 2), top + (a // 2) * (high + 88), math.sqrt(D - 1)
        have = sorted({int(r["solution"]) for r in points if float(r["D"]) == D})
        svg.text(px, py - 12, f"D = {D:g}: solutions " + ", ".join(map(str, have)), size=14.5, fill=G.INK, weight=700)
        X, Y = G.axes(svg, px, py, 400, high, (-1, 1), (0, 2.8), "g, the field's rate on the cone", "dg/d\u03c4", xfmt=plain, yfmt=plain)
        path = lambda p: " L".join(f"{X(g):.1f},{Y(d):.1f}" for g, d in p)
        exact = [(g, (1 - g * g) * (s + g)) for g in np.linspace(-1, 1, 161)]
        svg.add(f'<path d="M{path(exact)}" fill="none" stroke="{G.INK}" stroke-width="5" opacity="0.45"/>')
        for k in have:
            mine = [(float(r["g"]), float(r["dg_dtau"])) for r in points if float(r["D"]) == D and int(r["solution"]) == k]
            svg.add(f'<path d="M{path(mine)}" fill="none" stroke="{color[k]}" stroke-width="1.6"/>')
        for k in have:
            for r in points:
                g = float(r["g"])
                if float(r["D"]) == D and int(r["solution"]) == k and round((g + 0.96) / 0.02) % 16 == 2 * (k - 1):
                    svg.add(f'<circle cx="{X(g):.1f}" cy="{Y(float(r["dg_dtau"])):.1f}" r="4.5" fill="{color[k]}" stroke="{G.SURFACE}" stroke-width="1">'
                            f'<title>solution {k}, D {D:g}: g {r["g"]}, rate {r["dg_dtau"]}</title></circle>')
    h = G.footnote(svg, ["reversal_panels.csv (reversal_panels.py states)", "solutions 1 to 4, and 5 at D 6, one program; 5 at D 4 and 5 and 6 at every D, the flow program"], None,
                   ["numerical evidence; no state of solution 2 at D 3.5, 5 or 6, nor of 5 and 6 at D 3.5"], top + 2 * (high + 88) + 4, url)
    panels = svg.finish(h)

    svg = G.Svg(1000)
    y0 = G.caption(svg, 16, 26, "How far each solution's reversal is from the exact one",
                   "Largest |dg/d\u03c4 \u2212 exact| on the reversal, in percent of the largest exact rate. Lower is better. Lines join the states of one solution.")
    key(svg, y0 + 16)
    top = y0 + 62
    X, Y = G.axes(svg, 72, top, 870, 420, (3.1, 8.1), (0.008, 100, "log"), "dimension D", "departure (% of the largest exact rate)", xfmt=plain, yfmt=plain)
    for level in LEVELS:
        svg.line(72, Y(level), 942, Y(level), G.INK_SOFT, 1.2)
        svg.text(946, Y(level) + 4, f"{level} %", size=12.5, fill=G.INK)
    for k in range(1, 7):
        mine = sorted((D, r) for (k_, D), r in rows.items() if k_ == k)
        svg.add(f'<path d="M' + " L".join(f"{X(D):.1f},{Y(r['speed']):.1f}" for D, r in mine) + f'" fill="none" stroke="{color[k]}" stroke-width="1.6"/>')
        for D, r in mine:
            svg.add(f'<circle cx="{X(D):.1f}" cy="{Y(r["speed"]):.1f}" r="3.6" fill="{color[k]}" stroke="{G.SURFACE}" stroke-width="0.8">'
                    f'<title>solution {k}, D {D:g}: {r["speed"]:.3f} % ({r["kind"]})</title></circle>')
    h = G.footnote(svg, ["reversal_departure.csv (reversal_panels.py states)"], None, ["numerical evidence; only solved states are drawn"], top + 420 + 64, url)
    return panels, svg.finish(h)


def plot():
    assert MUT in (None, "stale") and (MUT is None or "check" in KW), "stale goes with --check"
    same = True
    for name, text in zip(("reversal_panels.svg", "reversal_departure.svg"), draw()):
        path = os.path.join(HERE, name)
        if "check" in KW:
            good = os.path.exists(path) and open(path).read() == text
            print(f"{name} " + ("matches the CSV files" if good else "is out of date"))
            same &= good
        else:
            open(path, "w").write(text)
            print(f"wrote {name}")
    return 0 if same else 1


if __name__ == "__main__":
    what = ARGS[0] if ARGS else ""
    sys.exit(states(*ARGS[1:4]) if what == "states" else check() if what == "check" else table() if what == "table" else plot() if what == "plot" else __doc__)
