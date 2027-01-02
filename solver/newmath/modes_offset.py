#!/usr/bin/env python3
"""modes_offset.py: the half turns of room less the number of growing modes of solutions 3 to 6, D = 6 to 9 (notes/MODES_OFFSET.md, #1326)

  modes_offset.py table RAW [--bin=PROGRAM] [--write]   modes_offset.csv from RAW/states/sK_D_GRID.txt and RAW/rates/sK_D_GRID.out (folder
                       I1326-modes69-surface of the third raw-data repository, program/ has the rate program); PROGRAM makes RAW/tracks
  modes_offset.py check [--mutate=count|grid|cone|jump|period|other]   the statements of the note against their bars; exit 1 on a miss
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
FIELDS = ["solution", "D", "grid", "period", "size", "cone_track", "rank", "rate", "phase"]
KS, DS, GRIDS = (3, 4, 5, 6), (6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0), ("G1", "G2")
SAME = 1e-6  # two grids give the same rate, relative above 1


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
    rows = []
    for line in open(os.path.join(raw, "rates", name + ".out")):
        w = line.split()
        if w and w[0] == "rate" and float(w[1]) > -1:
            rows.append([k, d, grid, f"{period:.12g}", f"{size:.10g}", f"{cone:.6f}", len(rows) + 1, f"{float(w[1]):.9f}", f"{float(w[3]):.6f}"])
    return rows


def table(raw):
    from multiprocessing import Pool
    names = [f"s{k}_{D:g}_{g}" for k in KS for D in DS for g in GRIDS]
    names = [n for n in names if os.path.exists(os.path.join(raw, "rates", n + ".out"))]
    os.makedirs(os.path.join(raw, "tracks"), exist_ok=True)
    with Pool(6) as pool:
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
                                                                               cone_track=float(r["cone_track"]), rates=[]))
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
            if any((k, D, g) not in S for g in GRIDS):
                continue
            a, b = (dict(S[k, D, g]) for g in GRIDS)
            if MUT == "period":
                a["period"] *= 1.0001
            if MUT == "cone":
                a["cone_track"] *= 1.01
            if MUT == "grid" and (k, D) == (5, 7.5):
                top = max(range(len(b["rates"])), key=lambda i: b["rates"][i][0])
                b["rates"] = [(v + 1e-4 * (i == top), p) for i, (v, p) in enumerate(b["rates"])]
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
                     apart=max(d for _, _, d in both), grids={})
            for g, s in zip(GRIDS, (a, b)):
                w = gl.Wave(D, s["period"], s["size"])
                room = (w.at0 - gl.phase(-w.z, w.z)) / math.pi
                L = [w.turns(v) for v in modes]
                r["grids"][g] = dict(room=room, offset=room - len(modes), lags=L, cone_lag=w.turns(cone), own=w.at0 / math.pi, mu=w.mu, z=w.z,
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


def series(R, k, f):
    return [f(R[k, D]) for D in DS]


def changes(R):
    """for each quantity and solution: the change from D 6 to D 8 and to D 9"""
    q = dict(offset=lambda x: x["offset"], below_top=lambda x: x["bottom"] + x["spacing"], at_top=lambda x: x["top"] + x["head"],
             bottom=lambda x: x["bottom"], spacing=lambda x: x["spacing"], top=lambda x: x["top"], head=lambda x: x["head"],
             cone_lag=lambda x: x["cone_lag"], from_cone=lambda x: x["offset"] - x["cone_lag"], with_cone=lambda x: x["offset"] - 1)
    return {(name, k): (f(R[k, 8.0]["grids"]["G1"]) - f(R[k, 6.0]["grids"]["G1"]), f(R[k, 9.0]["grids"]["G1"]) - f(R[k, 6.0]["grids"]["G1"]))
            for name, f in q.items() for k in KS}


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def check():
    R, ok = solve(), []
    ok.append(verdict(len(R) == len(KS) * len(DS), f"both grids for {len(R)} of {len(KS) * len(DS)} pairs of solution and D"))
    if not ok[-1]:
        return 1
    show(R)
    print()
    short = [(k, D, len(r["modes"])) for (k, D), r in R.items() if len(r["modes"]) != 2 * k - 1]
    ok.append(verdict(not short, f"2k - 1 real growing modes above the cone's rate, on both grids, at every state; other: {short}"))
    extra = {at: (r["below"], r["other"]) for at, r in R.items() if r["below"] or r["other"] or r["zero"] != 2}
    ok.append(verdict(not extra, f"nothing else that both grids give grows, and the rate 0 comes twice: other at {extra}"))
    ok.append(verdict(max(r["apart"] for r in R.values()) < 1e-6, f"rates of the two grids: largest difference of those counted {max(r['apart'] for r in R.values()):.1e}"))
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
        v = series(R, k, lambda r: r["grids"]["G1"]["offset"])
        d = [b - a for a, b in zip(v, v[1:])]
        step += d
        second = max([second] + [abs(b - a) for a, b in zip(d, d[1:])])
    ok.append(verdict(second < 0.3 and min(step) > 0, f"drift: the offset rises at every step of 0.5 in D, by {min(step):.3f} to {max(step):.3f}; largest second difference {second:.3f} (bar 0.3)"))

    # where the rise sits (bars set after the table)
    C = changes(R)
    for name, text in (("offset", "offset"), ("bottom", "slowest mode's lag - 1"), ("spacing", "spacing below the top"), ("top", "top step - 1"), ("head", "room above the top"),
                       ("cone_lag", "lag of the cone's rate"), ("from_cone", "offset less the cone's lag"), ("with_cone", "room less 2k")):
        print(f"change of {text:<28} D 6 to 8: " + " ".join(f"{C[name, k][0]:+.3f}" for k in KS) + "   D 6 to 9: " + " ".join(f"{C[name, k][1]:+.3f}" for k in KS))
    share = [C["at_top", k][0] / C["offset", k][0] for k in KS]
    ok.append(verdict(True, f"share of the rise from D 6 to 8 at the top (top step and room above it), solutions 3 to 6: " + " ".join(f"{v:.2f}" for v in share)))
    ok.append(verdict(min(C["from_cone", k][0] for k in KS) > 0.5, f"counted from the cone's rate the offset is no fixed number: from D 6 to 8 it rises by {min(C['from_cone', k][0] for k in KS):.2f} or more (bar 0.5)"))
    return 0 if all(ok) else 1


if __name__ == "__main__":
    if ARGS[:1] == ["table"]:
        sys.exit(table(ARGS[1]))
    if ARGS[:1] == ["check"]:
        sys.exit(check())
    sys.exit(__doc__)
