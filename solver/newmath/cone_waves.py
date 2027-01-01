#!/usr/bin/env python3
"""cone_waves.py: dphi/dln r along the past light cone over one half period, for the figures of paper/family and paper/lowd

    cone_waves.py flow K=TRACK.txt ...     solutions at D = 4 from `flow_period track` (columns s = -ln r on the cone, phi_X, g, q^2).  q^2 is the
                                           compactness, C = 2m/r^(D-3) = q^2/(q^2 + D - 3), and dC/ds = C (D - 3 + g^2) - g^2 gives g = sqrt2 dphi/dln r
    cone_waves.py rt K=STATE.rts ...       states of solver/rt/shoot (quiet_interval.py cone_rt)
    cone_waves.py polar D ...              solution 1 from solver/cauchy/data/cone_data.csv
    cone_waves.py check [--mutate=size]    the rows of solutions 1 and 3 at D = 4 against solver/cauchy/data/cone_data.csv, another program; exit 1 on a miss

`flow`, `rt` and `polar` replace their own rows in cone_waves.csv.  Each half period starts at the zero that the larger positive part follows; the next one is its negative.
"""
import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "cone_waves.csv")
ARGV, sys.argv = sys.argv, sys.argv[:1]
MUT = next((a[9:] for a in ARGV if a.startswith("--mutate=")), "")
POINTS = 240


def table():
    return [r for r in csv.DictReader(open(CSV, newline=""))] if os.path.exists(CSV) else []


def half(s, v, period):
    """v (period 2 x period, odd under a shift by period) on POINTS equal steps from its rise through zero"""
    f = CubicSpline(np.r_[s - period, s, s + period], np.r_[-v, v, -v])
    x = np.linspace(0, 2 * period, 20001)[:-1]
    g = lambda t: np.where((t // period) % 2 == 0, 1, -1) * f(t % period)
    y = g(x)
    m = len(x) // 2
    area = lambda j: np.take(y, np.arange(j, j + m), mode="wrap").sum()
    i = max((j for j in range(1, len(x)) if y[j - 1] <= 0 < y[j]), key=area)    # near D = 3 the quiet part crosses zero too
    z = x[i - 1] - y[i - 1] * (x[i] - x[i - 1]) / (y[i] - y[i - 1])
    t = np.arange(POINTS) * period / POINTS
    return t, g(z + t)


def put(source, out):
    keep = [r for r in table() if r["source"] != source]
    rows = keep + [dict(solution=k, D=D, source=source, half_period=f"{h:.12g}", s=f"{a:.8g}", rate=f"{b:.8g}") for (k, D), (h, t, v) in out.items() for a, b in zip(t, v)]
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, ["solution", "D", "source", "half_period", "s", "rate"], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows in cone_waves.csv")


def cmd_flow(args):
    out = {}
    for a in args:
        k, path = a.split("=")
        T = np.loadtxt(path)
        head = open(path.replace("/t", "/s").replace(".txt", "_4.txt")).read(200).split("\n")
        D, h = float(head[1].split()[0]) + 2, float(head[2].split()[0])
        s = T[:, 0]
        if s[-1] < 0.995 * h or np.diff(s).max() > 0.02:
            sys.exit(f"{path}: covers {s[-1]:.3f} of {h:.3f}, largest step {np.diff(s).max():.3f}: the file is cut off")
        keep = s < h * (1 - 1e-9)
        s, C = s[keep], (T[:, 3] / (T[:, 3] + D - 3))[keep]
        apart = [0]                                                 # a piece ends with a step that can be tiny
        for i in range(1, len(s)):
            if s[i] - s[apart[-1]] > 1e-4:
                apart.append(i)
        s, C = s[apart], C[apart]
        rate = CubicSpline(np.r_[s, h], np.r_[C, C[0]], bc_type="periodic")(s, 1)
        q = np.sqrt(np.maximum((C * (D - 3) - rate) / (1 - C), 0) / 2)
        low = [i for i in range(len(q)) if q[i] <= q[i - 1] and q[i] < q[(i + 1) % len(q)] and q[i] < 0.1]
        assert len(low) == 1, (path, low)
        i = low[0]
        slope = lambda a, b: (q[b] - q[a]) / (s[b] - s[a])
        zero = s[i + 2] - q[i + 2] / slope(i + 2, i + 4)            # from the far side, where sqrt has not rounded the corner
        v = np.where(s < zero, -q, q)
        out[int(k), f"{D:g}"] = (h, *half(s, v, h))
        print(f"solution {k} D {D:g}: half period {h:.10f}, largest |dphi/dln r| {q.max():.6f}, zero at s = {zero:.4f}")
    put("flow", out)


def cmd_rt(args):
    sys.path[:0] = [HERE, os.path.join(HERE, "..", "rt"), os.path.join(HERE, "..", "..", "hp")]
    import quiet_interval as Q
    from rt_limit import load_state
    out = {}
    for a in args:
        k, path = a.split("=")
        st = load_state(path)
        c, h = Q.cone_rt(st), st["Delta"] / 2
        s = np.arange(4096) * h / 4096
        out[int(k), f"{st['D']:.8g}"] = (h, *half(s, np.asarray(c.at(-s)), h))
        print(f"solution {k} D {st['D']:.8g}: half period {h:.10f}, largest |dphi/dln r| {np.abs(c.V).max():.6f}")
    put("rt", out)


def cmd_polar(args):
    """solution 1 at the given D from cone_data.csv"""
    out = {}
    for D in args:
        p = [(int(r["k"]), float(r["m"]), float(r["Delta"]), int(r["M"])) for r in csv.DictReader(x for x in open(os.path.join(HERE, "..", "cauchy", "data", "cone_data.csv")) if x[0] != "#") if (r["solution"], r["D"]) == ("1", D)]
        M = max(q[3] for q in p)
        v, h = np.array([q[1] for q in sorted(p) if q[3] == M]), p[0][2] / 2
        out[1, D] = (h, *half(np.arange(len(v)) * h / len(v), v, h))
        print(f"solution 1 D {D}: {M} harmonics, half period {h:.10f}, largest |dphi/dln r| {np.abs(v).max():.6f}")
    put("polar", out)


def cmd_check():
    bad = 0
    top = {k: max(abs(float(r["rate"])) for r in table() if (r["solution"], r["source"]) == (k, "flow")) for k in "12345"}
    rise = list(top.values()) + [math.sqrt(0.5) * (0.999 if MUT == "size" else 1)]
    good = all(a < b for a, b in zip(rise, rise[1:])) and rise[4] > 0.9999 * math.sqrt(0.5)
    bad += not good
    print(f"{'PASS' if good else 'FAIL'} the largest rate rises from solution to solution and stays below 1/sqrt2: {' '.join(f'{v:.6f}' for v in rise)}")
    polar = [r for r in csv.DictReader(x for x in open(os.path.join(HERE, "..", "cauchy", "data", "cone_data.csv")) if x[0] != "#")]
    for k, D, M in (("1", "4", "192"), ("3", "4", "96")):
        p = sorted((int(r["k"]), float(r["m"]), float(r["Delta"])) for r in polar if (r["solution"], r["D"], r["M"]) == (k, D, M))
        n, h = len(p), p[0][2] / 2
        v = np.array([m for _, m, _ in p])
        t, y = half(np.arange(n) * h / n, v, h)
        mine = sorted((float(r["s"]), float(r["rate"]), float(r["half_period"])) for r in table() if (r["solution"], r["D"], r["source"]) == (k, D, "flow"))
        a = np.array([b for _, b, _ in mine]) * (1.001 if MUT == "size" else 1)
        miss = np.abs(a - y).max()
        ok = miss < 2e-4 and abs(mine[0][2] - h) < 1e-7
        bad += not ok
        print(f"{'PASS' if ok else 'FAIL'} solution {k} at D {D}: largest difference {miss:.1e}, half periods {mine[0][2]:.9f} {h:.9f}")
    return bad


if __name__ == "__main__":
    cmd, args = ARGV[1] if len(ARGV) > 1 else "", [a for a in ARGV[2:] if not a.startswith("--")]
    if cmd == "flow":
        cmd_flow(args)
    elif cmd == "rt":
        cmd_rt(args)
    elif cmd == "polar":
        cmd_polar(args)
    elif cmd == "check":
        sys.exit(bool(cmd_check()))
    else:
        sys.exit(__doc__)
