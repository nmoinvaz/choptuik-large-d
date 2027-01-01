#!/usr/bin/env python3
"""All growth rates of the solutions of flow_period, in double-double (notes/GROWTH_LOW_D.md section 9, #1326).

The rates come from the multipliers of the closed orbit in the crate multishoot (commit babe110, ClosedOrbit::multipliers), on the
stored solutions and with flow_period's equations and grids. The adapter, the states and the outputs are raw I1326-growthdd.

  growth_flow.py table DIR... [--write]   growth_flow.csv from the outputs sK_D[_GRID].out of the folders; a later folder replaces an earlier one
  growth_flow.py check [--mutate=count|grid|cone|zero]   exits 1 unless at every state (1) the number of settled real rates above the light
                       cone's is 2k - 1, (2) the next one is the cone's rate kappa/h of flow_period_cone.csv, where that has the state,
                       (3) the rate 0 comes out twice, as the shift of the clock and as the constant added to phi, (4) two grids agree on
                       every settled rate within 1e-6, and (5) they share no complex rate
  growth_flow.py forecast [--mutate=shift]   the eleven rates of solution 6 at D = 4 from those of solutions 3 to 5, period 22.3911 and size
                       11.2377 as forecast (growth_flow_forecast.csv, written before the solution existed), against the solved ones; exits 1
                       when one is off by more than 1 % or when the stored forecast does not come out again
  growth_flow.py clock [--mutate=boost]   the cone's rate times half the period against w = 2 artanh(1/sqrt(D - 1)), the area of one exact reversal (F1358);
                       exits 1 unless the distance falls with k at D = 4, 5 and 6 from solution 2 on, in size, and is below 1e-5 for solution 6 at D = 4
  growth_flow.py plot [--check]   growth_flow.svg
"""
import csv
import glob
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
FIELDS = ["solution", "D", "state", "rank", "rate", "phase", "residual", "change"]
SETTLED = 1e-10
LINE = re.compile(r"\s+rate (\S+) phase (\S+) residual (\S+) change (\S+)")


def path(name):
    return os.path.join(HERE, name)


def table():
    found = {}
    for folder in ARGS[1:]:
        for p in glob.glob(os.path.join(folder, "s*_*.out")):
            if os.path.getsize(p):
                found[os.path.basename(p)[:-4]] = p
    rows = []
    for name, p in sorted(found.items(), key=lambda x: (int(x[0][1]), float(x[0].split("_")[1]), x[0])):
        k, D = int(name[1]), name.split("_")[1]
        L = [m.groups() for m in map(LINE.match, open(p)) if m]
        for rank, (rate, phase, res, change) in enumerate((v for v in L if float(v[0]) > -0.05), 1):
            rows.append([k, D, name, rank, f"{float(rate):.9f}", f"{float(phase):.6f}", res, change])
    print(len(found), "states,", len(rows), "rates")
    if "write" in KW:
        with open(path("growth_flow.csv"), "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(FIELDS)
            w.writerows(rows)
    return True


def states():
    out = {}
    for r in csv.DictReader(open(path("growth_flow.csv"))):
        out.setdefault((int(r["solution"]), r["D"], r["state"]), []).append((float(r["rate"]), float(r["phase"]), float(r["residual"]), float(r["change"])))
    return out


def real(L):
    """settled rates with the symmetry of the solution, largest first, without the rate 0"""
    return [v for v, p, a, b in L if abs(p) < 1e-6 and v > 1e-7 and max(a, b) < SETTLED]


def check():
    ok, S, pairs = True, states(), {}
    cone = {(int(r["solution"]), r["D"]): float(r["kappa"]) for r in csv.DictReader(open(path("flow_period_cone.csv")))}
    period = {(int(r["solution"]), r["D"]): float(r["period"]) for r in csv.DictReader(open(path("flow_period.csv")))}
    if MUT == "count":
        S[6, "4", "s6_4_G3"].pop(3)
    if MUT == "grid":
        v = S[6, "4", "s6_4_G3"]
        v[3] = (v[3][0] + 1e-5, *v[3][1:])
    if MUT == "zero":
        S[6, "4", "s6_4_G3"] = [v for v in S[6, "4", "s6_4_G3"] if abs(v[0]) > 1e-7]

    def say(good, text):
        nonlocal ok
        ok &= good
        if not good:
            print("FAIL", text)
    compared = 0
    for (k, D, name), L in S.items():
        r = real(L)
        say(len(r) == 2 * k, f"{name}: {len(r) - 1} modes above the cone's rate, not {2 * k - 1}")
        zero = [p for v, p, _, _ in L if abs(v) < 1e-8]
        say(any(abs(p) < 1e-6 for p in zero) and any(abs(abs(p) - math.pi) < 1e-5 for p in zero), f"{name}: the rate 0 does not come out twice")
        if (k, D) in cone and (k, D) in period:
            kappa = cone[k, D] * (1.001 if MUT == "cone" else 1)
            compared += 1
            say(abs(r[-1] * period[k, D] / 2 - kappa) < 2e-4, f"{name}: {r[-1]} x h is not the cone's {kappa}")
        pairs.setdefault((k, D), []).append((name, r, [(v, abs(p)) for v, p, _, _ in L if 1e-6 < abs(p) < math.pi - 1e-5 and v > 0.05]))
    worst = 0
    for key, P in pairs.items():
        for (a, ra, ca), (b, rb, cb) in zip(P, P[1:]):
            d = max((abs(x - y) for x, y in zip(ra, rb)), default=9)
            worst = max(worst, d)
            say(d < 1e-6, f"{a} and {b}: a rate differs by {d:.1e}")
            say(all(abs(x[0] - y[0]) + abs(x[1] - y[1]) > 0.01 for x in ca for y in cb), f"{a} and {b} share a complex rate")
    two = sum(len(P) > 1 for P in pairs.values())
    print(f"{len(S)} states, {len(pairs)} pairs of solution and D, {two} with two grids (largest difference {worst:.1e}), {compared} compared with the cone")
    for k in range(1, 7):
        D = sorted(float(d) for q, d in pairs if q == k)
        print(f"  solution {k}: {2 * k - 1} at {len(D)} D from {D[0]:g} to {D[-1]:g}")
    print("PASS" if ok else "FAIL")
    return ok


def forecast():
    """each mode j lags the solution's own wave by j half turns and a part that depends on its rate alone: one parabola for odd j, one for even j and a line for
    the fastest, through the modes of solutions 3 to 5 at D = 4"""
    sys.argv = sys.argv[:1]
    import numpy as np
    import growth_low_d as low
    S, size = states(), {}
    for r in csv.DictReader(open(path("growth_low_d.csv"))):
        if r["D"] == "4":
            size[int(r["solution"])] = (float(r["period"]), float(r["size"]))
    odd, even, top = [], [], []
    for k, name in ((3, "s3_4"), (4, "s4_4_G2"), (5, "s5_4_G2")):
        w, r = low.Wave(4, *size[k]), sorted(real(S[k, "4", name]))[1:]
        for j, v in enumerate(r, 1):
            (top if j == 2 * k - 1 else odd if j % 2 else even).append((v, w.turns(v) - j))
    fit = [np.polyfit(*zip(*p), d) for p, d in ((odd, 2), (even, 2), (top, 1))]
    w = low.Wave(4, 22.3911, 11.2377)
    made = [w.rate(lambda v, j=j: j + np.polyval(fit[2] if j == 11 else fit[0] if j % 2 else fit[1], v)) for j in range(1, 12)]
    stored = [float(r["forecast"]) + (0.02 if MUT == "shift" else 0) for r in csv.DictReader(open(path("growth_flow_forecast.csv")))]
    solved = sorted(real(S[6, "4", "s6_4_G3"]))[1:]
    print("made again", " ".join(f"{v:.4f}" for v in made))
    print("stored    ", " ".join(f"{v:.4f}" for v in stored))
    print("solved    ", " ".join(f"{v:.4f}" for v in solved))
    miss = [100 * (a / b - 1) for a, b in zip(stored, solved)]
    print("miss in % ", " ".join(f"{v:+.2f}" for v in miss))
    ok = len(solved) == 11 and max(map(abs, miss)) < 1 and max(abs(a - b) for a, b in zip(made, stored)) < 3e-3
    print("PASS" if ok else "FAIL")
    return ok


def clock():
    period = {(int(r["solution"]), r["D"]): float(r["period"]) for r in csv.DictReader(open(path("flow_period.csv")))}
    for r in csv.DictReader(open(path("growth_low_d.csv"))):
        period.setdefault((int(r["solution"]), r["D"]), float(r["period"]))
    off = {}
    for (k, D, name), L in sorted(states().items()):
        if (k, D) in period:
            w = 2 * math.atanh(1 / math.sqrt(float(D) - (0 if MUT == "boost" else 1)))
            off.setdefault(D, {})[k] = real(L)[-1] * period[k, D] / 2 - w
    for D, q in off.items():
        print(f"D {D}: " + "  ".join(f"{k}: {v:+.1e}" for k, v in sorted(q.items())))
    falls = all(abs(off[D][a]) > abs(off[D][b]) for D in ("4", "5", "6") for a, b in zip(sorted(off[D]), sorted(off[D])[1:]))
    ok = falls and abs(off["4"][6]) < 1e-5
    print("PASS" if ok else "FAIL")
    return ok


def plot():
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G
    import solution_colors
    S, col = states(), solution_colors.ramp([1, 2, 3, 4, 5]) | {6: G.SERIES[4]}
    F = [float(r["forecast"]) for r in csv.DictReader(open(path("growth_flow_forecast.csv")))]
    svg = G.Svg(960)
    y = G.caption(svg, 16, 26, "Growing modes of solutions 1 to 6 at D = 4, and the forecast for solution 6",
                  "Every growing mode found has a real growth rate. The forecast was made from solutions 3, 4 and 5 before solution 6 was solved at D = 4.")
    top, hh = y + 74, 470
    X, Y = G.axes(svg, 76, top, 850, hh, (0.5, 6.9), (0, 3.6), "solution number", "growth rate", xfmt=lambda v: "", yfmt=lambda v: f"{v:g}")
    svg.text(76, top - 42, "Number of growing modes", size=14, fill=G.INK)
    for k, name in ((1, "s1_4"), (2, "s2_4"), (3, "s3_4"), (4, "s4_4_G2"), (5, "s5_4_G3"), (6, "s6_4_G3")):
        r = sorted(real(S[k, "4", name]))
        svg.text(X(k), top + hh + 16, str(k), size=12, fill=G.INK, anchor="middle")
        svg.text(X(k), top - 12, str(len(r) - 1), size=20, fill=G.INK, anchor="middle", weight=700)
        for v in F if k == 6 else []:
            svg.add(f'<line x1="{X(k) - 30:.1f}" x2="{X(k) + 30:.1f}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="{G.INK}" stroke-width="2"/>')
        for v in r[1:]:
            svg.add(f'<circle cx="{X(k):.1f}" cy="{Y(v):.1f}" r="7.5" fill="{col[k]}" stroke="{G.SURFACE}" stroke-width="2"><title>solution {k}: {v:.6f}</title></circle>')
        svg.add(f'<circle cx="{X(k):.1f}" cy="{Y(r[0]):.1f}" r="5" fill="{G.SURFACE}" stroke="{G.INK}" stroke-width="2"/>')
    ly = top + hh + 66
    svg.add(f'<circle cx="90" cy="{ly - 5}" r="7.5" fill="{col[6]}" stroke="{G.SURFACE}" stroke-width="2"/>')
    svg.text(106, ly, "growing mode, in the color of its solution", size=13, fill=G.INK)
    svg.add(f'<line x1="466" x2="502" y1="{ly - 5}" y2="{ly - 5}" stroke="{G.INK}" stroke-width="2"/>')
    svg.text(512, ly, "forecast for solution 6", size=13, fill=G.INK)
    svg.add(f'<circle cx="90" cy="{ly + 19}" r="5" fill="{G.SURFACE}" stroke="{G.INK}" stroke-width="2"/>')
    svg.text(106, ly + 24, "rate at which light rays leave the past light cone: no mode", size=13, fill=G.INK)
    h = G.footnote(svg, ["solver/newmath/growth_flow.csv"], None, ["numerical evidence; the largest miss of the forecast is 0.4 %"], ly + 62, "https://github.com/nmoinvaz/choptuik-large-d")
    new, out = svg.finish(h), path("growth_flow.svg")
    if "check" in KW:
        same = open(out).read() == new
        print("growth_flow.svg", "matches the table" if same else "DIFFERS")
        return same
    open(out, "w").write(new)
    return True


if __name__ == "__main__":
    do = {"table": table, "check": check, "forecast": forecast, "clock": clock, "plot": plot}
    if not ARGS or ARGS[0] not in do:
        sys.exit(__doc__)
    sys.exit(0 if do[ARGS[0]]() else 1)
