#!/usr/bin/env python3
"""center_pole_sixth.py: center_pole.py's two readings of the singularity at complex time, for states of the flow
program (#1326; notes/CENTER_POLE_SIXTH.md).  Solution 6 exists only as such states.

flow_period.center gives F = sqrt 2 dphi/dln T at the center against ln T, T the proper time left at the center, and
center_pole.py reads half a period of it.  The state files are those of the raw-data repository
choptuik-large-d-raw2; RAW2 is a clone of it, or the files taken out of it with git archive.  tails also reads the
other program's two states at D = 4 under the same folder: I1326-quiet-mm5 of that repository and I1326-lowd-mm5 of
choptuik-large-d-raw.  The program is built with `cargo build --release` in solver/newmath/flow_period.  Run with
OPENBLAS_NUM_THREADS=1.

    center_pole_sixth.py read RAW2 [--procs=5] [--rtol=1e-15] [--mutate=clock]
        center_pole_sixth.csv: one row per state file.  delta and strength (residue times sqrt(D-1)) from the harmonics
        of F (delta with the residue held at 1/sqrt(D-1), strength with it free) and from a rational fit; K_s =
        delta sqrt(F+ F-) sqrt(D-1); area = the integral of 1 - g^2 over half a period on the past light cone, from the
        program's y = (D-3)(g/gbar - 1) on the cone, whose mean is that of g^2.  A mutation writes nothing.
        clock: a wrong clock at the center.
    center_pole_sixth.py known RAW2 [--mutate=clock]
    center_pole_sixth.py residue RAW2 [--mutate=clock]
        solutions 3 and 4 at D = 4 and 5 at D = 6.25 and 7, which both programs have: the reading of the flow state
        against center_pole.csv's of the other program's state.  known exits 1 when delta differs by 1e-4 of itself,
        residue when the residue differs by 1e-4.  residue exits 1: the flow grids at D = 4 miss by up to 1.2e-2, the coarsest most (tails).
        clock must make known exit 1.
    center_pole_sixth.py tails RAW2 [--mutate=clock]
        the cause: the harmonics of each flow grid's F at D = 4 against those of the other program's state, at K delta
        = 4 to 20.  Exits 1 unless every grid agrees to 1e-4 at K delta = 4 and each finer grid is closer at 16 and 20.
    center_pole_sixth.py score [--mutate=dim|s_n|k]
        the forecasts for solution 6, from the CSV files.  F1: |residue - 1/sqrt(D-1)| < 1e-3 at D = 4, 4.5, 5, 6, 7,
        on the finest grid of each D.  F2: K within 0.6 % of that of each of solutions 2 to 5 at the same D.  F3: area = 2 arcoth sqrt(D-1) within
        1e-5 at D = 4.  Exits 1 when one fails.  dim: the residue against 1/sqrt(D); s_n: the area formula with
        sqrt(D-2); k: K of solution 6 1 % higher.  Each must exit 1.
"""
import csv
import math
import os
import subprocess
import sys
import types
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.interpolate import make_interp_spline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import center_pole as CP
import flow_period as FP

CSV = os.path.join(HERE, "center_pole_sixth.csv")
MUT = CP.MUT
RTOL = CP.KW.get("rtol", "1e-15")  # track's own 1e-12 leaves noise in the harmonics from K delta 16 on
RUN = subprocess.run
FP.subprocess = types.SimpleNamespace(run=lambda a, **kw: RUN(a + [f"rtol={RTOL}"], **kw))  # flow_period.center calls `track FILE`
LOW, FLOW, SIX, DD = "I1326-flow-low-mm5/sol/", "I1326-flow-mm5/sol/", "I1326-flow6-mm5/sol/", "I1326-growthdd/states/"
# (solution, D): {grid: file}; grid 1 is 20/20/24/18 points, grid 2 is 20/26/30/22, grid 3 is 24/28/36/26
SIXTH = {(6, 4): {1: DD + "s6_4_G1", 2: SIX + "s6_4_G2", 3: SIX + "s6_4_G3"},
         (6, 4.5): {2: SIX + "s6_4.5_G2", 3: SIX + "s6_4.5_G3"},
         (6, 5): {1: SIX + "s6_5", 2: SIX + "s6_5_G2", 3: SIX + "s6_5_G3"},
         (6, 6): {1: SIX + "s6_6", 2: SIX + "s6_6_G2"},
         (6, 7): {1: SIX + "s6_7", 2: SIX + "s6_7_G2"}}
KNOWN = {(3, 4): {2: LOW + "s3_4_G2", 3: LOW + "s3_4_G3"},
         (4, 4): {1: FLOW + "s4_4_G1", 2: FLOW + "s4_4_G2"},
         (5, 6.25): {2: FLOW + "s5_6.25_G2", 3: FLOW + "s5_6.25_G3"},
         (5, 7): {2: FLOW + "s5_7_G2", 3: FLOW + "s5_7_G3"}}
# solution 5 below D 6 has states of this program only
FIFTH = {(5, 4): {2: LOW + "s5_4_G2", 3: LOW + "s5_4_G3"},
         (5, 4.5): {2: LOW + "s5_4.5_G2"},
         (5, 6): {2: FLOW + "s5_6_G2", 3: FLOW + "s5_6_G3"}}


REF = {3: "I1326-lowd-mm5/rt/rtwalk/s3/nodes128/4.rts", 4: "I1326-quiet-mm5/s4_D4_M192.rts"}


def formula(D, shift=0):
    s = math.sqrt(D - 1 + shift)
    return math.log((s + 1) / (s - 1))


def area(h, t):
    """int (1 - y) over half a period on the cone"""
    s, y = t[:, 0], t[:, 3]
    return h - float(make_interp_spline(np.r_[s - h, s, s + h], np.r_[y, y, y], k=5).integrate(0, h))


def read_one(job):
    (k, D), grid, name, root = job
    D_, h, u, F, t = FP.center(os.path.join(root, name + ".txt"))
    assert abs(D_ - D) < 1e-12, (D_, D, name)
    N = len(u) // 2  # u covers a whole period
    u, F = u[:N], F[:N]
    w = CP.by_harmonics(D_, h, F, u)
    r = CP.by_fraction(D_, h, F, u) or dict.fromkeys(("delta", "strength"), float("nan"))
    after, before = CP.peaks(F, u, h)
    a = area(h, t)
    row = dict(solution=k, D=f"{D:g}", grid=grid, half_period=f"{h:.10f}")
    for key, v in (("delta", w and w["delta"]), ("delta_error", w and w["delta_error"]), ("strength", w and w["strength"]),
                   ("strength_error", w and w["strength_error"]), ("reach", w and w["reach"]), ("delta_fraction", r["delta"]),
                   ("strength_fraction", r["strength"]), ("rate_after", after), ("rate_before", before),
                   ("K_s", w and w["delta"] * math.sqrt(after * before * (D - 1))), ("area", a)):
        row[key] = "" if v is None else f"{v:.8g}"
    row["area_miss"] = f"{a - formula(D):.3g}"
    row["file"] = name + ".txt"
    return row


def run(sets, root):
    jobs = [(key, g, name, root) for table in sets for key, grids in table.items() for g, name in grids.items()]
    with ProcessPoolExecutor(int(CP.KW.get("procs", 5))) as pool:
        rows = []
        for r in pool.map(read_one, jobs):
            print(" ".join(f"{k}={v}" for k, v in r.items() if k != "file"), flush=True)
            rows.append(r)
    return rows


def read(root):
    rows = run((SIXTH, KNOWN, FIFTH), root)
    if MUT is None:
        with open(CSV, "w", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"{len(rows)} rows in {os.path.basename(CSV)}")
    return 0


def other():
    return {(int(r["solution"]), float(r["D"])): r for r in CP.table()}


def known(root, what):
    ref, ok = other(), True
    for r in run((KNOWN,), root):
        D, head = float(r["D"]), f"solution {r['solution']} D {r['D']} grid {r['grid']}:"
        o = ref[int(r["solution"]), D]
        if not r["delta"]:
            ok = CP.verdict(False, f"{head} no reading")
        elif what == "known":
            d = float(r["delta"]) / o["delta"] - 1
            ok &= CP.verdict(abs(d) < 1e-4, f"{head} delta {float(r['delta']):.8f} against {o['delta']:.8f} ({d:+.1e}), K_s {float(r['K_s']):.6f} against {o['K_s']:.6f}")
        else:
            res = (float(r["strength"]) - o["strength"]) / math.sqrt(D - 1)
            ok &= CP.verdict(abs(res) < 1e-4, f"{head} residue {float(r['strength']) / math.sqrt(D - 1):.6f} against {o['strength'] / math.sqrt(D - 1):.6f} ({res:+.1e})")
    return 0 if ok else 1


def tails(root):
    ref, ok, at = other(), True, (4, 8, 12, 16, 20)
    for (k, D), grids in KNOWN.items():
        if D != 4:
            continue
        d = ref[k, D]["delta"]

        def spectrum(F, u, h):
            K = 2 * np.round((np.array(at) * h / math.pi / d - 1) / 2).astype(int) + 1
            return CP.harmonics(F, u - CP.zero_of(F, u, h), h, K)

        _, h, F, u, _ = CP.center(os.path.join(root, REF[k]))
        c0, last = spectrum(F, u, h), None
        for g, name in grids.items():
            _, h_, u_, F_, _ = FP.center(os.path.join(root, name + ".txt"))
            c = spectrum(F_[:len(u_) // 2], u_[:len(u_) // 2], h_)
            miss = np.minimum(np.abs(c - c0), np.abs(c + c0)) / np.abs(c0)
            good = miss[0] < 1e-4 and (last is None or (miss[3:] < last[3:]).all())
            ok &= CP.verdict(good, f"solution {k} D 4 grid {g}: harmonics off by " + ", ".join(f"{m:.1e} at K delta {x}" for x, m in zip(at, miss)))
            last = miss
    return 0 if ok else 1


def score():
    rows = [r for r in csv.DictReader(open(CSV)) if r["solution"] == "6"]
    ref, ok = other(), True
    miss, fine = {}, {}
    for r in sorted(rows, key=lambda r: (float(r["D"]), int(r["grid"]))):
        D = float(r["D"])
        miss[D, r["grid"]] = abs(float(r["strength"]) / math.sqrt(D - 1) - 1 / math.sqrt(D if MUT == "dim" else D - 1))
        fine[D] = r["grid"]
    for D, g in fine.items():
        print(f"  D {D:g}: |residue - 1/sqrt(D-1)| " + ", ".join(f"{v:.1e} on grid {grid}" for (d, grid), v in miss.items() if d == D))
    worst = max(fine.items(), key=miss.get)
    ok &= CP.verdict(len(fine) == 5 and miss[worst] < 1e-3, f"F1: largest |residue - 1/sqrt(D-1)| on the finest grid {miss[worst]:.1e}, at D {worst[0]:g} grid {worst[1]}, {len(rows)} states")
    off = []
    for r in rows:
        D, K = float(r["D"]), float(r["K_s"]) * (1.01 if MUT == "k" else 1)
        off += [(abs(K / o["K_s"] - 1), D, k, r["grid"]) for (k, D_), o in ref.items() if D_ == D and 2 <= k <= 5]
    for D in sorted({d for _, d, _, _ in off}):
        top = max(x for x in off if x[1] == D)
        print(f"  D {D:g}: largest |K6/Kk - 1| {100 * top[0]:.2f} % (solution {top[2]}, grid {top[3]}), against solutions {sorted({k for _, d, k, _ in off if d == D})}")
    top = max(off)
    ok &= CP.verdict(top[0] < 0.006, f"F2: largest |K6/Kk - 1| {100 * top[0]:.2f} %, at D {top[1]:g} against solution {top[2]}")
    area_miss = {r["grid"]: float(r["area"]) - formula(float(r["D"]), -1 if MUT == "s_n" else 0) for r in rows if r["D"] == "4"}
    ok &= CP.verdict(len(area_miss) == 3 and max(map(abs, area_miss.values())) < 1e-5, "F3: area - 2 arcoth sqrt(3) at D 4: " + ", ".join(f"grid {g} {v:+.2e}" for g, v in area_miss.items()))
    return 0 if ok else 1


if __name__ == "__main__":
    ARGS = CP.ARGS
    what = ARGS[0]
    sys.exit(read(ARGS[1]) if what == "read" else known(ARGS[1], what) if what in ("known", "residue") else tails(ARGS[1]) if what == "tails" else score() if what == "score" else __doc__)
