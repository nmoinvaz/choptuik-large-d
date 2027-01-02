#!/usr/bin/env python3
"""modes_offset.py: the half turns of room less the number of growing modes of solutions 3 to 6, D = 4 to 9 (notes/MODES_OFFSET.md, #1326)

  modes_offset.py table RAW [--bin=PROGRAM] [--write] [--procs=N]  modes_offset.csv from RAW/states/sK_D_GRID.txt and RAW/rates/sK_D_GRID.out (folder
                       I1326-modes69-surface of the third raw-data repository, program/ has the rate program); PROGRAM makes RAW/tracks
  modes_offset.py check [--mutate=NAME]                 the statements of the note against their bars; exit 1 on a miss. NAME plants a fault: count,
                       jump, grid, cone, period, closure, other, pairs, missing, extra, decay, fast, second or conelag
  modes_offset.py plot [--check]                        modes_offset.svg

Room: the half turns by which the phase of story_gravity.py's wave lags from the rate 0 to the rate at which it stops oscillating. Offset: room
less the number of growing modes. lag(rate): the same lag up to that rate (growth_low_d.Wave.turns).
"""
import csv
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
CSV = os.path.join(HERE, "modes_offset.csv")
SVG = os.path.join(HERE, "modes_offset.svg")
FIELDS = ["solution", "D", "grid", "period", "size", "cone_track", "closure", "rank", "rate", "phase"]
KS, GRIDS = (3, 4, 5, 6), ("G1", "G2")
MAIN = (6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0)
DS = (4.0, 5.0) + MAIN
SAME = 1e-5  # two grids give the same rate, relative above 1
NOT_SOLVED = ((6, 8.5), (6, 9.0))  # no flow state: the solve did not converge
THIRD = (4, 6.0)  # the state that has a third grid, G3: n0 32, nn 36, nf 26, k 70


def growth():
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, HERE)
    import growth_low_d
    sys.argv = argv
    return growth_low_d


def read(*path):
    with open(os.path.join(*path), newline="") as f:
        return list(csv.DictReader(f))


# the table


def cone_track(state, program, out):
    """kappa / h with kappa = int (1 - q^2) ds over the half period on the light cone, from the program's `track`"""
    if not os.path.exists(out):
        text = subprocess.run([program, "track", state], capture_output=True, text=True, check=True).stdout
        with open(out, "w", newline="\n") as f:
            f.write(text)
    t = [list(map(float, r.split())) for r in open(out).read().split("\n") if r.strip()]
    with open(state) as f:
        h = float(f.read().split("\n")[2].split()[0])
    s, q = [r[0] for r in t] + [h], [r[3] for r in t] + [t[0][3]]
    return sum(((1 - q[i + 1]) + (1 - q[i])) * (s[i + 1] - s[i]) / 2 for i in range(len(t))) / h


def one(job):
    raw, name, program = job
    state = os.path.join(raw, "states", name + ".txt")
    D, period, size = growth().size_period(state)
    cone = cone_track(state, program, os.path.join(raw, "tracks", name + ".track"))
    k, d, grid = name[1:].split("_")
    assert abs(D - float(d)) < 1e-9, name
    rows, lines = [], open(os.path.join(raw, "rates", name + ".out")).read().split("\n")
    closure = float(lines[0].split("off by Some(")[1].split(")")[0])  # how far the multiplier of a shift in time is from 1
    for line in lines[1:]:
        w = line.split()
        if w and w[0] == "rate" and float(w[1]) > -1:
            rows.append([k, d, grid, f"{period:.12g}", f"{size:.10g}", f"{cone:.6f}", f"{closure:.1e}", len(rows) + 1, f"{float(w[1]):.9f}", f"{float(w[3]):.6f}"])
    return rows


def table(raw):
    from multiprocessing import Pool
    names = [f"s{k}_{D:g}_{g}" for k in KS for D in DS for g in GRIDS] + ["s%d_%g_G3" % THIRD]
    names = [n for n in names if os.path.exists(os.path.join(raw, "rates", n + ".out"))]
    os.makedirs(os.path.join(raw, "tracks"), exist_ok=True)
    with Pool(int(KW.get("procs", 6))) as pool:
        rows = [r for part in pool.map(one, [(raw, n, KW.get("bin", "flow_period")) for n in names], chunksize=1) for r in part]
    print(f"{len(names)} states, {len(rows)} rates down to -1")
    if "write" in KW:
        with open(CSV, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(FIELDS)
            w.writerows(rows)
    return 0


# what follows from the table


def states():
    out = {}
    for r in read(CSV):
        s = out.setdefault((int(r["solution"]), float(r["D"]), r["grid"]), dict(period=float(r["period"]), size=float(r["size"]),
                                                                               cone_track=float(r["cone_track"]), closure=float(r["closure"]), rates=[]))
        s["rates"].append((float(r["rate"]), abs(float(r["phase"]))))
    return out


def match(a, b):
    """the rates of a that b has too, with their largest difference"""
    both = []
    for v, p in a:
        near = [abs(v - u) for u, q in b if abs(p - q) < 1e-4 and abs(v - u) < SAME * max(1, abs(v))]
        if near:
            both.append((v, p, min(near)))
    return both


def solve():
    """(solution, D) -> what both grids give: modes, the cone's rate, other settled rates, and per grid the room, offset and lags"""
    gl, S, out = growth(), states(), {}
    for k in KS:
        for D in DS:
            if any((k, D, g) not in S for g in GRIDS) or (MUT == "missing" and (k, D) == (3, 9.0)):
                continue
            a, b = (dict(S[k, D, g]) for g in GRIDS)
            if MUT == "period":
                a["period"] *= 1.0001
            if MUT == "cone":
                a["cone_track"] *= 1.01
            if MUT == "grid" and (k, D) == (5, 7.5):
                top = max(range(len(b["rates"])), key=lambda i: b["rates"][i][0])
                b["rates"] = [(v + 3e-6 * (i == top), p) for i, (v, p) in enumerate(b["rates"])]
            if MUT in ("extra", "decay") and (k, D) == (3, 7.0):
                for x in (a, b):
                    x["rates"] = x["rates"] + [(0.5, 1.0) if MUT == "extra" else (-0.05, 0.0)]
            both = match(a["rates"], b["rates"])
            zero = [x for x in both if abs(x[0]) < 1e-7]
            real = sorted(v for v, p, _ in both if p < 1e-6 and v > 1e-7)
            cone = min(real, key=lambda v: abs(v / a["cone_track"] - 1))
            modes = [v for v in real if v > cone + 1e-9]
            if MUT == "count" and (k, D) == (6, 8.0):
                modes = modes[:-1]
            if MUT == "jump" and D >= 8:
                modes = modes[1:]
            r = dict(period=a["period"], size=a["size"], cone=cone, cone_track=a["cone_track"], modes=modes, zero=len(zero),
                     below=[v for v in real if v < cone - 1e-9], other=[(v, p) for v, p, _ in both if v > 1e-7 and p >= 1e-6],
                     decaying=sorted((v for v, p, _ in both if p < 1e-6 and v < -1e-7), reverse=True),
                     pairs=sorted((v for v, p, _ in both if 1e-6 <= p < math.pi - 1e-5 and v < -1e-7), reverse=True),
                     one_grid=[sum(v > 1e-7 and p >= 1e-6 for v, p in x["rates"]) - sum(v > 1e-7 and p >= 1e-6 for v, p, _ in both) for x in (a, b)],
                     apart=max(d for v, p, d in both if p < 1e-6 and v > cone - 1e-9), closure=max(a["closure"], b["closure"]) + (MUT == "closure") * (k == 3) * 1e-3, grids={})
            for g, s in zip(GRIDS, (a, b)):
                w = gl.Wave(D, s["period"], s["size"])
                room = (w.at0 - gl.phase(-w.z, w.z)) / math.pi
                L = [w.turns(v) for v in modes]
                if MUT == "fast" and D == 6.0:
                    L[-1] += 0.3
                if MUT == "second" and D == 6.0:
                    L[-2] += 0.5
                r["grids"][g] = dict(room=room, offset=room - len(modes), lags=L, cone_lag=w.turns(cone) + (MUT == "conelag" and D == 8.0), own=w.at0 / math.pi, mu=w.mu, z=w.z,
                                     bottom=L[0] - 1, spacing=L[-2] - L[0] - (len(L) - 2), top=L[-1] - L[-2] - 1, head=room - L[-1],
                                     limit=(D - 2) / 2 + w.w0 * w.z / w.h)
            out[k, D] = r
    return out


def show(R):
    print("solution  D    modes  room    offset   two grids  | lag of cone, slowest | parts: slowest-1  spacing  top step-1  above top")
    for (k, D), r in sorted(R.items()):
        x, y = r["grids"]["G1"], r["grids"]["G2"]
        print(f"{k}  {D:<4g} {len(r['modes']):>6} {x['room']:8.4f} {x['offset']:7.4f}  {abs(x['offset'] - y['offset']):.1e}  | {x['cone_lag']:.4f} {x['lags'][0]:.4f} | "
              f"{x['bottom']:+.4f} {x['spacing']:+.4f} {x['top']:+.4f} {x['head']:+.4f}")
    print("\nnext to zero and next to the top: solution D  cone's rate, slowest mode, fastest mode, rate where the wave stops, first decaying real rate, first decaying pair")
    for (k, D), r in sorted(R.items()):
        print(f"{k} {D:<4g} {r['cone']:.6f} {r['modes'][0]:.6f} {r['modes'][-1]:.6f} {r['grids']['G1']['limit']:.4f} "
              + " ".join(f"{v[0]:+.6f}" if v else "none" for v in (r["decaying"], r["pairs"])))


def ranges(R):
    """smallest and largest over the solutions, at a few D"""
    q = (("offset", lambda x: x["offset"]), ("offset less the cone's lag", lambda x: x["offset"] - x["cone_lag"]), ("room above the fastest mode", lambda x: x["head"]),
         ("last step between modes", lambda x: x["top"] + 1), ("lag less j, below the fastest", lambda x: [v - j for j, v in enumerate(x["lags"][:-1], 1)]),
         ("lag less j, the fastest", lambda x: x["lags"][-1] - len(x["lags"])))
    print("\nsmallest to largest over the solutions, half turns, at D = 4, 6, 8, 9:")
    for name, f in q:
        cells = []
        for D in (4.0, 6.0, 8.0, 9.0):
            v = [f(r["grids"]["G1"]) for (k, d), r in R.items() if d == D]
            v = [y for x in v for y in (x if isinstance(x, list) else [x])]
            cells.append(f"{min(v):.3f} to {max(v):.3f}")
        print(f"   {name:<32}" + "   ".join(cells))


def series(R, k, f, over=DS):
    """[(D, value)] at the D that have a state"""
    return [(D, f(R[k, D]["grids"]["G1"])) for D in over if (k, D) in R]


def changes(R, a, b):
    """for each quantity and solution: the change from D = a to D = b"""
    q = dict(offset=lambda x: x["offset"], below_top=lambda x: x["bottom"] + x["spacing"], at_top=lambda x: x["top"] + x["head"],
             bottom=lambda x: x["bottom"], spacing=lambda x: x["spacing"], top=lambda x: x["top"], head=lambda x: x["head"],
             cone_lag=lambda x: x["cone_lag"], from_cone=lambda x: x["offset"] - x["cone_lag"], with_cone=lambda x: x["offset"] - 1)
    return {(name, k): f(R[k, b]["grids"]["G1"]) - f(R[k, a]["grids"]["G1"]) for name, f in q.items() for k in KS if (k, a) in R and (k, b) in R}


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def check():
    R, ok = solve(), []
    want = {(k, D) for k in KS for D in DS} - set(NOT_SOLVED)
    ok.append(verdict(set(R) >= want, f"both grids for {len(R)} pairs of solution and D; not solved: {sorted(NOT_SOLVED)}; missing otherwise: {sorted(want - set(R))}"))
    if not ok[-1]:
        return 1
    show(R)
    ranges(R)
    print()
    short = [(k, D, len(r["modes"])) for (k, D), r in R.items() if len(r["modes"]) != 2 * k - 1]
    ok.append(verdict(not short, f"2k - 1 real growing modes above the cone's rate, on both grids, at every state; other: {short}"))
    extra = {at: (r["below"], r["other"]) for at, r in R.items() if r["below"] or r["other"] or r["zero"] != 2}
    ok.append(verdict(not extra, f"nothing else that both grids give grows, and the rate 0 comes twice: other at {extra}"))
    lone = [n for r in R.values() for n in r["one_grid"]]
    print(f"not counted: complex growing rates that only one grid gives, {min(lone)} to {max(lone)} per state and grid, {sum(lone)} in all")
    third = states()[(*THIRD, "G3")]["rates"]
    if MUT == "pairs":
        third = third + [x for x in states()[(*THIRD, "G1")]["rates"] if x[0] > 0 and 1e-6 <= x[1] < math.pi - 1e-5]
    seen = [x for x in third if x[0] > 1e-7]
    gone = [v for v in [R[THIRD]["cone"]] + R[THIRD]["modes"] if not match([(v, 0.0)], seen)]
    back = [x for g in GRIDS for x in states()[(*THIRD, g)]["rates"] if x[0] > 1e-7 and x[1] >= 1e-6 and match([x], seen)]
    ok.append(verdict(not gone and not back, f"third grid at solution {THIRD[0]} D {THIRD[1]:g}: modes it lacks {gone}; complex growing pairs of G1 or G2 that it has {len(back)}"))
    worst = max(r["apart"] for r in R.values())
    ok.append(verdict(worst < 1e-6, f"the modes and the cone's rate on the two grids: largest difference {worst:.1e} (bar 1e-6)"))
    worst = max(r["closure"] for r in R.values())
    ok.append(verdict(worst < 1e-8, f"every state closes: the multiplier of a shift in time is 1 within {worst:.1e} (bar 1e-8)"))
    worst = max(abs(r["cone"] / r["cone_track"] - 1) for r in R.values())
    ok.append(verdict(worst < 1e-3, f"the lowest rate is the light cone's rate read off the solution: largest miss {worst:.1e} (bar 1e-3)"))
    P = {(int(r["solution"]), float(r["D"])): float(r["Delta"]) for r in read(ROOT, "hp", "data", "solutions_all_D.csv")
         if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and r["source"] != "solver/newmath/flow_period.csv"}
    miss = [(abs(R[at]["period"] / P[at] - 1), at) for at in R if at in P]
    ok.append(verdict(len(miss) >= 8 and max(miss)[0] < 1e-5, f"periods against other programs at {len(miss)} states: largest miss {max(miss)[0]:.1e} at {max(miss)[1]} (bar 1e-5)"))
    two = max(abs(r["grids"]["G1"]["offset"] - r["grids"]["G2"]["offset"]) for r in R.values())
    ok.append(verdict(two < 1e-3, f"offset on the two grids: largest difference {two:.1e} (bar 1e-3)"))
    stored = {(int(r["solution"]), float(r["D"])): float(r["value"]) for r in read(HERE, "story_gravity.csv") if r["table"] == "modes" and r["name"] == "room_less_count"}
    miss = [abs(R[at]["grids"]["G1"]["offset"] - v) for at, v in stored.items() if at in R]
    ok.append(verdict(len(miss) >= 4 and max(miss) < 0.01, f"offsets of story_gravity.csv, from other states, at {len(miss)} points: largest miss {max(miss):.1e} (bar 0.01)"))
    other = {}
    for r in read(HERE, "growth_low_d.csv"):
        at = int(r["solution"]), float(r["D"])
        if at in R:
            other.setdefault(at, {}).setdefault(r["grid"], []).append(float(r["rate"]) + (0.01 if MUT == "other" else 0))
    miss = []
    for at, grids in other.items():
        if len(grids) > 1:
            top = R[at]["modes"][-3:]
            miss += [min(abs(v - u) for u in g) / v for g in grids.values() for v in top]
    ok.append(verdict(len(miss) >= 20 and max(miss) < 2e-3, f"the three fastest modes against growth_low_d.csv (double precision, stored states): {len(miss)} values, largest miss {max(miss):.1e} (bar 2e-3)"))

    # drift or jump: a mode that leaves moves the offset by 1 between neighbors, so a second difference of about 1
    second, step = 0.0, []
    for k in KS:
        v = [q for _, q in series(R, k, lambda x: x["offset"], MAIN)]
        d = [b - a for a, b in zip(v, v[1:])]
        step += d
        second = max([second] + [abs(b - a) for a, b in zip(d, d[1:])])
    ok.append(verdict(second < 0.3 and min(step) > 0, f"drift: from D 6 up the offset rises at every step of 0.5, by {min(step):.3f} to {max(step):.3f}; largest second difference {second:.3f} (bar 0.3)"))

    # where the rise sits (bars set after the table)
    for a, b in ((4.0, 6.0), (6.0, 8.0), (6.0, 9.0)):
        C = changes(R, a, b)
        print(f"change from D {a:g} to {b:g}, solutions {' '.join(str(k) for k in KS if ('offset', k) in C)}:")
        for name, text in (("offset", "offset"), ("bottom", "slowest mode's lag - 1"), ("spacing", "spacing below the top"), ("top", "top step - 1"), ("head", "room above the top"),
                           ("cone_lag", "lag of the cone's rate"), ("from_cone", "offset less the cone's lag"), ("with_cone", "room less 2k")):
            print(f"   {text:<28}" + " ".join(f"{C[name, k]:+.3f}" for k in KS if (name, k) in C))
    print("\nlag of mode j less j, slowest mode first:")
    for (k, D), r in sorted(R.items()):
        print(f"   {k} {D:<4g}" + " ".join(f"{v - j:.3f}" for j, v in enumerate(r["grids"]["G1"]["lags"], 1)))
    C = changes(R, 4.0, 6.0)
    share = [C["head", k] / C["offset", k] for k in KS]
    slow = max(abs(C["bottom", k]) for k in KS)
    ok.append(verdict(min(share) > 0.9 and slow < 0.15, f"from D 4 to 6 the room above the top carries {min(share):.2f} to {max(share):.2f} of the rise (bar: above 0.9), the slowest mode's lag {slow:.3f} at most (bar 0.15)"))
    C = changes(R, 6.0, 8.0)
    share = [C["at_top", k] / C["offset", k] for k in KS]
    ok.append(verdict(max(share) < 0.3, f"the top step and the room above it carry {min(share):.2f} to {max(share):.2f} of the rise from D 6 to 8 (bar: below 0.3)"))
    top = [q for k in KS for D, q in series(R, k, lambda x: x["top"] + x["head"], MAIN) if D == 6.0]
    whole = [q for k in KS for D, q in series(R, k, lambda x: x["offset"], MAIN) if D == 6.0]
    ok.append(verdict(min(a / b for a, b in zip(top, whole)) > 0.65, f"at D 6 they are {min(a / b for a, b in zip(top, whole)):.2f} to {max(a / b for a, b in zip(top, whole)):.2f} of the offset itself (bar: above 0.65)"))
    low = min(C["from_cone", k] for k in KS)
    ok.append(verdict(low > 0.5, f"counted from the cone's rate the offset is no fixed number: from D 6 to 8 it rises by {low:.2f} or more (bar 0.5)"))
    near = [(k, D, r["decaying"][0]) for (k, D), r in R.items() if r["decaying"]]
    closest = max(near, key=lambda q: q[2])
    ok.append(verdict(closest[2] < -0.15, f"no real decaying rate comes near zero: the closest is {closest[2]:+.3f} (solution {closest[0]} D {closest[1]:g}; bar -0.15)"))
    return 0 if all(ok) else 1


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    from solution_colors import ramp
    R, color = solve(), ramp(list(KS))
    svg = G.Svg(1180)
    y = G.caption(svg, 16, 26, "Solutions 3 to 6 keep all 2k − 1 growing modes from D = 4 to 9: the room left over drifts up, with no jump",
                  "Room: half turns of the wave from the growth rate 0 to the rate where the wave stops. Every point is computed on two grids, which differ by less than a dot. Not solved: solution 6 at D 8.5 and 9.")
    for i, k in enumerate(KS):
        svg.add(f'<circle cx="{28 + 110 * i}" cy="{y + 6}" r="6" fill="{color[k]}" stroke="{G.SURFACE}"/>')
        svg.text(40 + 110 * i, y + 10, f"solution {k}", size=13, fill=G.INK)
    top, H = y + 72, 380
    svg.text(70, top - 34, "Room less the number of modes", size=14, fill=G.INK, weight=700)
    svg.text(70, top - 16, "a mode that left the list would show as a step of 1 half turn", size=12)
    svg.text(660, top - 34, "Where it sits", size=14, fill=G.INK, weight=700)
    svg.text(660, top - 16, "solid: room above the second-fastest mode, less 1. Dashed: that mode's lag less its number", size=12)
    X1, Y1 = G.axes(svg, 70, top, 480, H, (3.8, 9.2), (0, 6), "dimension D", "half turns", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    X2, Y2 = G.axes(svg, 660, top, 480, H, (3.8, 9.2), (0, 4), "dimension D", "half turns", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    def line(X, Y, v, k, what, dash=""):
        svg.add(f'<polyline fill="none" stroke="{color[k]}" stroke-width="2"{dash} points="' + " ".join(f"{X(D):.1f},{Y(q):.1f}" for D, q in v) + '"/>')
        for D, q in v:
            svg.add(f'<circle cx="{X(D):.1f}" cy="{Y(q):.1f}" r="4.5" fill="{color[k]}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}, D {D:g}, {what}: {q:.3f}</title></circle>')
    for k in KS:
        line(X1, Y1, series(R, k, lambda x: x["offset"]), k, "offset")
        line(X2, Y2, series(R, k, lambda x: x["top"] + x["head"]), k, "at the fastest mode")
        line(X2, Y2, series(R, k, lambda x: x["bottom"] + x["spacing"]), k, "the rest", ' stroke-dasharray="7 5"')
    G.callout(svg, X1(4), Y1(R[3, 4.0]["grids"]["G1"]["offset"]), "1.9 to 2.0 at D 4", 24, -36)
    G.callout(svg, X1(8), Y1(R[3, 8.0]["grids"]["G1"]["offset"]), "3.8 to 3.9 at D 8", -30, -36)
    G.callout(svg, X2(6), Y2(R[5, 6.0]["grids"]["G1"]["bottom"] + R[5, 6.0]["grids"]["G1"]["spacing"]), "the lower part rises from about D 6", 30, 40)
    end = G.footnote(svg, ["solver/newmath/modes_offset.csv, #1326", "rates: flow_period on multishoot 16.0.0, double-double"], None, None, top + H + 60,
                     "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    for k in KS:
        for name, f in (("offset", lambda x: x["offset"]), ("top", lambda x: x["top"] + x["head"]), ("rest", lambda x: x["bottom"] + x["spacing"])):
            print(f"{k} {name:<6}" + "  ".join(f"D {D:g}: {v:.3f}" for D, v in series(R, k, f)))
    if "check" in KW:
        with open(SVG, encoding="utf-8") as f:
            same = f.read() == text
        print("modes_offset.svg", "matches the CSV" if same else "is out of date")
        return 0 if same else 1
    with open(SVG, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    if ARGS[:1] == ["table"]:
        sys.exit(table(ARGS[1]))
    if ARGS[:1] == ["check"]:
        sys.exit(check())
    if ARGS[:1] == ["plot"]:
        sys.exit(plot())
    sys.exit(__doc__)
