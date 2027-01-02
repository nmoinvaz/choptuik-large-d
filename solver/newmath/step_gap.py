#!/usr/bin/env python3
"""step_gap.py: the step of the half period from one solution to the next against the formula, and the swing of the center
after a reversal in solution 7 (notes/STEP_GAP.md, #1326)

  step_gap.py table RAW [--write]   step_gap.csv, one row per solve, from the logs and drifts in RAW/logs (folder I1326-gap55-surface
                                    of the third raw-data repository), as written by flow_period solve and flow_period drift
  step_gap.py swing RAW [--write]   step_gap_swing.csv, one row per state and grid: the swings of d artanh(1/F)/dtau after a reversal,
                                    read from RAW/track/*.track (`center_timing.py track`) as center_ringing.py reads them
  step_gap.py check [--mutate=NAME] the statements of the note; exit 1 on a miss. NAME plants a fault: 16 (16n in the formula in place
                                    of 17n), grid, moved, drift, setup, plant (the planted swing), swing (solution 7's at D 5.65 lost)

A period is the program's: twice the half period h. The step is (period of solution k+1 - period of solution k)/2.
"""
import csv
import glob
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
CSV = os.path.join(HERE, "step_gap.csv")
FIELDS = ["solution", "D", "grid", "n0", "nn", "nf", "k", "start_period", "moved", "period", "error", "residual", "last_step", "newton_steps",
          "period_per_unit_residual", "drift"]
DS, D7 = ("5.3", "5.5"), ("5.3", "5.5", "5.65", "5.75", "5.7925")
CASES = [(k, D) for k in (3, 4, 5, 6) for D in DS] + [(7, D) for D in D7]
MOVED, FLOOR = 1e-3, 1e-12


def read(*path):
    with open(os.path.join(*path), newline="") as f:
        return list(csv.DictReader(f))


def flow_period():
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, HERE)
    import flow_period
    sys.argv = argv
    return flow_period


def table(raw):
    fp, rows = flow_period(), []
    for k, D in CASES:
        q = [r for r in (fp.read_log(p) for p in sorted(glob.glob(os.path.join(raw, "logs", f"s{k}_{D}_*.log")))) if r]
        top = max(q, key=lambda r: int(r["nn"]))
        p = [float(r["period"]) for r in q]
        with open(os.path.join(raw, "logs", f"drift_s{k}_{D}.txt")) as f:
            t = f.read()
        per = re.search(r"period per unit residual .*?: most (\S+)", t)[1]
        drift = re.search(r"drift of this residual: (\S+) in the period", t)[1]
        for r in sorted(q, key=lambda r: int(r["nn"])):
            rows.append([k, D, r["start"][:2], r["n0"], r["nn"], r["nf"], r["k"], f"{float(r['start_period']):.9f}",
                         f"{float(r['start_period']) - float(top['period']):+.1e}", f"{float(r['period']):.14f}", f"{max(max(p) - min(p), FLOOR):.1e}",
                         r["residual"], r["last_step"], r["steps"], per if r is top else "", drift if r is top else ""])
    print(f"{len(rows)} solves")
    if "write" in KW:
        with open(CSV, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(FIELDS)
            w.writerows(rows)
    return 0


# the swings after a reversal


def reversal(R):
    """the reversal next to tau = 0 (center_ringing.start, without the length)"""
    z = 0.0
    for _ in range(8):
        z -= R(z)[0] / R(z, 1)[0]
    return z


def turns(R, lo=0.3):
    """center_ringing.turns: taus in lo to 0.62 h after the reversal where eta' = -F'/(F^2 - 1) stops rising or falling, and eta' there"""
    import numpy as np
    z = reversal(R)
    t = np.arange(lo, 0.62 * R.h, 0.002)
    f, g, g2 = (R(z + t, d) for d in (0, 1, 2))
    N = g2 * (f * f - 1) - 2 * f * g * g
    out = []
    for i in np.flatnonzero(np.sign(N[:-1]) * np.sign(N[1:]) < 0):
        a, b = t[i], t[i + 1]
        for _ in range(50):
            m = (a + b) / 2
            fm, gm, g2m = (R(z + m, d)[0] for d in (0, 1, 2))
            a, b = (m, b) if (g2m * (fm * fm - 1) - 2 * fm * gm * gm) * N[i] > 0 else (a, m)
        m = (a + b) / 2
        fm, gm = R(z + m)[0], R(z + m, 1)[0]
        out.append((float(m), float(-gm / (fm * fm - 1))))
    return out


class Planted:
    """F = tanh(a tau + b sin(w tau)/w): d artanh(F)/dtau = a + b cos(w tau), so it turns at the multiples of pi/w and swings by 2b"""

    def __init__(self, b, a=0.3, w=3.0, h=8.0):
        self.b, self.a, self.w, self.h = b, a, w, h

    def __call__(self, t, d=0):
        import numpy as np
        t = np.atleast_1d(t)
        f = np.tanh(self.a * t + self.b * np.sin(self.w * t) / self.w)
        e1, e2 = self.a + self.b * np.cos(self.w * t), -self.b * self.w * np.sin(self.w * t)
        return f if d == 0 else (1 - f * f) * (e1 if d == 1 else e2 - 2 * f * e1 * e1)


def center_data():
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, HERE)
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import center_data
    sys.argv = argv
    return center_data


SWING = os.path.join(HERE, "step_gap_swing.csv")
SWING_FIELDS = ["solution", "D", "grid", "half_period", "harmonics", "turns", "turn_1", "turn_2", "turn_3", "swing_1", "swing_2", "swing_3"]


def swing(raw):
    CD, rows = center_data(), []
    for path in sorted(glob.glob(os.path.join(raw, "track", "*.track"))):
        k, D, grid = os.path.basename(path)[1:-6].split("_")
        R = CD.read(path)
        T = turns(R)
        t = [f"{a:.4f}" for a, _ in T[:3]]
        w = [f"{T[i + 1][1] - T[i][1]:+.3e}" for i in range(min(3, len(T) - 1))]
        rows.append([k, D, grid, f"{R.h:.9f}", len(R.c), len(T)] + t + [""] * (3 - len(t)) + w + [""] * (3 - len(w)))
    rows.sort(key=lambda r: (int(r[0]), float(r[1]), r[2]))
    for r in rows:
        at, by = " ".join(x for x in r[6:9] if x), " ".join(x for x in r[9:] if x)
        print(f"solution {r[0]} D {r[1]:<6} {r[2]:<2}  h {float(r[3]):.4f}  harmonics {r[4]:>3}  turns {r[5]} at {at:<22} swings {by}")
    if "write" in KW:
        with open(SWING, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(SWING_FIELDS)
            w.writerows(rows)
    return 0


def formula(D):
    n, c = D - 2, 16 if MUT == "16" else 17
    w0 = 2 * math.atanh(1 / math.sqrt(D - 1))
    return 2 * math.pi / (math.sqrt(n * (64 - c * n)) / 4 + n / (2 * w0) * math.acos(-math.sqrt(n * (n + 1)) / (8 - n)))


def solution2(D):
    """the period of solution 2 at D from the polynomials through the 6 and the 4 nearest stored values, which are 0.1 apart"""
    P = {float(r["D"]): float(r["Delta"]) for r in read(ROOT, "hp", "data", "solutions_all_D.csv")
         if r["solution"] == "2" and r["best"] == "1" and r["grade"] == "solved" and r["source"] == "solver/rt/data/rt_values.csv" and r["D"] != "inf"}
    out = []
    for m in (6, 4):
        x = sorted(sorted(P, key=lambda d: abs(d - D))[:m])
        out.append(sum(P[a] * math.prod((D - b) / (a - b) for b in x if b != a) for a in x))
    return out[0], abs(out[0] - out[1])


def walk6(D):
    """the period of solution 6 at D from the polynomials through the 4 and the 5 nearest one-grid walk states"""
    P = {float(r["D"]): float(r["period"]) for r in read(HERE, "flow_period_walk6.csv") if r["solution"] == "6"}
    out = []
    for m in (4, 5):
        x = sorted(sorted(P, key=lambda d: abs(d - D))[:m])
        out.append(sum(P[a] * math.prod((D - b) / (a - b) for b in x if b != a) for a in x))
    return out[0], abs(out[0] - out[1])


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def check():
    rows, ok = read(CSV), []
    if MUT == "moved":
        rows = [r for r in rows if not (r["solution"] == "5" and r["D"] == "5.5" and float(r["moved"]) > 0)]
    S = {(int(r["solution"]), r["D"]): [x for x in rows if x["solution"] == r["solution"] and x["D"] == r["D"]] for r in rows}
    bare = [at for at, q in S.items() if len({x["nn"] for x in q}) < 2 or not all(any(s * float(x["moved"]) >= MOVED for x in q) for s in (1, -1))]
    ok.append(verdict(sorted(S) == sorted(CASES) and not bare, f"{len(S)} periods, each on two grids with starts {MOVED:g} or more to both sides; without: {bare}"))
    P = {at: float(max(q, key=lambda x: int(x["nn"]))["period"]) for at, q in S.items()}
    spread = {at: max(float(x["period"]) for x in q) - min(float(x["period"]) for x in q) for at, q in S.items()}
    if MUT == "grid":
        spread[3, "5.3"] += 2e-5
    ok.append(verdict(max(spread.values()) < 1e-5, f"the two grids and starts: largest difference of a period {max(spread.values()):.1e} (bar 1e-5)"))
    drift = [abs(float(x["drift"])) + (1e-4 if MUT == "drift" else 0) for x in rows if x["drift"]]
    per = [float(x["period_per_unit_residual"]) for x in rows if x["drift"]]
    ok.append(verdict(len(drift) == len(S) and max(drift) < 1e-5, f"the residual left moves a period by {max(drift):.1e} at most (bar 1e-5); per unit of residual {min(per):.1e} to {max(per):.1e}"))

    # the setup, against solution 4 as stored
    rt = [float(r["Delta"]) for r in read(ROOT, "hp", "data", "solutions_all_D.csv") if r["solution"] == "4" and r["D"] == "5.3" and r["best"] == "1"][0]
    own = [float(r["period"]) for r in read(HERE, "flow_period.csv") if r["solution"] == "4" and r["D"] == "5.5"][0]
    miss = (abs(P[4, "5.3"] + (1e-6 if MUT == "setup" else 0) - rt), abs(P[4, "5.5"] - own))
    ok.append(verdict(max(miss) < 1e-7, f"solution 4 against the table: at D 5.3 (solver/rt) {miss[0]:.1e} apart, at D 5.5 (flow_period.csv) {miss[1]:.1e} (bar 1e-7)"))

    if MUT != "16":
        ok.append(verdict(abs(formula(5.3) - 1.2085) < 5e-5 and abs(formula(5.5) - 1.1376) < 5e-5, f"the formula gives the forecast's numbers: {formula(5.3):.4f} and {formula(5.5):.4f}"))
    print("\nD    step    solved     formula    formula less solved, %")
    misses = {}
    for D in DS:
        p2, err = solution2(float(D))
        print(f"{D}  2 to 3  {(P[3, D] - p2) / 2:.6f}   {formula(float(D)):.4f}     {100 * (formula(float(D)) / ((P[3, D] - p2) / 2) - 1):+.2f}   (solution 2 interpolated, to {err:.0e}; not in the forecast)")
        for k in (3, 4, 5):
            step = (P[k + 1, D] - P[k, D]) / 2
            misses[D, k] = 100 * (formula(float(D)) / step - 1)
            print(f"{D}  {k} to {k + 1}  {step:.6f}   {formula(float(D)):.4f}     {misses[D, k]:+.2f}")
    second = {}
    for D in D7[:4]:
        p6, err = (P[6, D], 0.0) if D in DS else walk6(float(D))
        step = (P[7, D] - p6) / 2
        second[D] = 100 * (formula(float(D)) / step - 1)
        print(f"{D}  6 to 7  {step:.6f}   {formula(float(D)):.4f}     {second[D]:+.2f}" + (f"   (solution 6 from the walk, to {err:.0e})" if err else ""))
    inside = [at for at, m in misses.items() if 0 <= m <= 2]
    closest = [D for D in DS if min((3, 4, 5), key=lambda k: abs(misses[D, k])) == 5]
    print(f"\nforecast: the solved steps 0 to 2 % below the formula: {len(inside)} of 6 ({min(misses.values()):+.2f} to {max(misses.values()):+.2f} %)")
    print(f"forecast: the step 5 to 6 closest to the formula: at D {closest} of {list(DS)}")
    print("statements of the note:")
    ok.extend(statements(misses, second, inside, closest))
    ok.extend(swings() + recorded())
    return 0 if all(ok) else 1


def statements(misses, second, inside, closest):
    out = sorted(at for at in misses if at not in inside)
    return [verdict(max(map(abs, misses.values())) < 2.2, f"the six forecast steps are within 2.2 % of the formula: {max(map(abs, misses.values())):.2f} at most"),
            verdict(out == [("5.3", 5), ("5.5", 3)], "four of the six lie in the forecast 0 to 2 %; outside: " + ", ".join(f"{k} to {k + 1} at D {D} ({misses[D, k]:+.2f})" for D, k in out)),
            verdict(closest == list(DS), f"the step 5 to 6 is the closest of the three at D {closest}"),
            verdict(all(misses[D, 3] > misses[D, 4] > misses[D, 5] > second[D] for D in DS), "at D 5.3 and 5.5 the miss falls from each step to the next, 3 to 4 through 6 to 7"),
            verdict(max(map(abs, second.values())) < 1.1 and second["5.3"] < 0 < second["5.5"],
                    "the step 6 to 7 is within 1.1 % of the formula, above it at D 5.3 and below it from D 5.5 on: " + ", ".join(f"{D} {m:+.2f}" for D, m in second.items()))]


def recorded():
    """the second swing in step_gap_swing.csv: where it is, how large, and where it is gone"""
    R = {(int(r["solution"]), r["D"], r["grid"]): float(r["swing_2"]) if r["swing_2"] else None for r in read(SWING)}
    if MUT == "swing":
        R[7, "5.65", "G3"] = None
    at = {D: [R[7, D, g] for g in ("G2", "G3")] for D in ("5.3", "5.5", "5.65", "5.75", "5.7925")}
    held = all(None not in v and abs(v[0] / v[1] - 1) < 0.02 for v in at.values())
    ok = [verdict(held, "solution 7 has a second swing on G2 and on G3, within 2 % of each other: " + ", ".join(f"D {D} {v[1] or 0:.2e}" for D, v in at.items()))]
    ok.append(verdict(held and at["5.65"][1] > 1e-3 and at["5.7925"][1] > 1e-4, "it is above 1e-3 at D 5.65 and is there at D 5.7925, above 98/17 = 5.765"))
    for k, yes, no, grid in ((4, "4.5", "5", "G2"), (5, "5.225", "5.3", "G2"), (6, "5.55", "5.6", "G1"), (7, "5.8085", "5.856", "W")):
        ok.append(verdict(R[k, yes, grid] is not None and R[k, no, grid] is None,
                          f"solution {k} has it at D {yes} and not at D {no}"))
    return ok


def swings():
    import numpy as np
    T = turns(Planted(1e-4 if MUT == "plant" else 5e-5))
    got = [abs(T[i + 1][1] - T[i][1]) for i in range(len(T) - 1)]
    off = [a - k * math.pi / 3 for k, (a, _) in enumerate(T, 1)]
    ok = [verdict(len(T) == 4 and np.allclose(got, 1e-4, rtol=1e-4) and max(map(abs, off)) < 1e-6,
                  f"planted swing of 1.0e-4: {len(T)} turns, swings {got[0]:.4e} to {got[-1]:.4e}")]
    S = center_data().solved()
    for at, want in (((4.0, 6), [-0.211, 0.070, -0.013]), ((4.0, 5), [-0.200, 0.065, -0.014]), ((3.8, 6), [-0.222, 0.089, -0.020])):
        got = np.diff([b for _, b in turns(S[at])])[:3]
        ok.append(verdict(len(got) == 3 and np.abs(got - want).max() < 0.002, f"D {at[0]:g} solution {at[1]}: swings {np.round(got, 3).tolist()}, center_ringing.py has {want}"))
    return ok


if __name__ == "__main__":
    if ARGS[:1] == ["table"]:
        sys.exit(table(ARGS[1]))
    if ARGS[:1] == ["swing"]:
        sys.exit(swing(ARGS[1]))
    if ARGS[:1] == ["check"]:
        sys.exit(check())
    sys.exit(__doc__)
