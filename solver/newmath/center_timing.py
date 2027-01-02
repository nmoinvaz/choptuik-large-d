#!/usr/bin/env python3
"""When the reversal reaches the center, counted from the time it passes the core (notes/REVERSAL_FORMULA.md, #1326).

    center_timing.py track SOL.txt OUT.track --k=SOLUTION --grid=G1 [--bin=FLOW_PERIOD]
        `flow_period track` of a flow solution: s, dphi/dX at the center, g1 on the cone, q^2 on the cone, over half a period
    center_timing.py write RAW      center_timing.csv from RAW/track/*.track and RAW/rows/*.txt (`flow_shell.py row` of the same solutions,
        with `flow_rings.py table --w0=-10` and the name *w10.txt where the core is inside ln X = -7.5)
    center_timing.py check [RAW] [--mutate=before|after|cores|exact|plant]
        a planted track and shell read back to 1e-6; with RAW, the CSV against a new reading; the D = 4 times of the task within 0.002;
        two grids of a solution within 0.001; the D at which solutions 3 on are within 1 % (at least three); the core size
        above which a solution is more than 1 % off; the guess against the other D;
        the center paired with the cone's reversal before or after must move by half a period and break the 1 %.  Exit 1 on a miss.
        RAW is the folder I1326-timing-rpi5 of choptuik-large-d-raw3.

The clock is s = -ln R, R the radius of the past light cone.  s0 is the reversal on the cone (least q^2 there), s_c the reversal at the
center (the zero of dphi/dX there), and s_a the clock at which the shell of the reversal, read on each outgoing ray as the place of the
least 2m/r (flow_shell.py), is at 1.6 X_core, X_core the place of the largest 2m/r of the state.  time = s_c - s_a.  time_exact has the
exact shell of flip_shell.curve in place of the measured one, and time_tau = tau(s_c) - tau(s_a), tau = -ln(proper time left at the center)."""
import csv
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import flip_shell as fs  # noqa: E402

KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
CORES = 1.6
MUT = KW.get("mutate", "")
WIDE = 0.15  # forecast: a core above this part of the cone puts a solution more than 1 % off the highest one
WIDE_MISS = [(5, 4)]  # the (D, solution) that break that forecast
CSV = HERE / "center_timing.csv"
COLS = ["solution", "D", "grid", "h", "X_core", "s0", "center", "shell", "time", "time_linear", "shell_exact", "time_exact", "time_tau"]
TASK = {2: 1.126, 3: 1.097, 4: 1.095, 5: 1.097, 6: 1.097}  # D = 4, as the task states them
HELD = [3.5, 4]  # the D at which solutions 3 on are within 1 %
GUESS = ("sqrt3 s/(s+1), s = sqrt(D-1)", lambda D: math.sqrt(3 * (D - 1)) / (math.sqrt(D - 1) + 1))  # made from D = 4 and 5
GUESS_HOLDS = [4.5]  # the D of 3.5, 4.5, 5.5, 6 where the highest solution is within 1 % of it


def shell_clock(lnx, n):
    lo, hi = 0.0, 200.0
    for _ in range(90):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if fs.curve(m, n) > lnx else (lo, m)
    return (lo + hi) / 2


def read_track(path):
    """(header dict, array of rows) of a track file; its first line is `# D h solution grid`"""
    lines = Path(path).read_text().split("\n")
    D, h, k, grid = lines[0][1:].split()
    return dict(D=float(D), h=float(h), k=int(k), grid=grid), np.array([[float(v) for v in l.split()] for l in lines[1:] if l])


def read_row(path):
    """(X_core, [(clock, ln X)]) of the output of `flow_shell.py row`"""
    lines = [l.split(",") for l in Path(path).read_text().split("\n") if l]
    assert lines[0][0] == "S" and lines[0][7] == "1", f"{path}: no core seen"
    return float(lines[0][6]), [(float(l[4]), math.log(float(l[5]))) for l in lines[1:]]


def ray_clock(rays, lnx):
    """the clock at which the measured shell is at ln X = lnx: cubic through four rays on each side, and linear"""
    i = next(i for i in range(len(rays) - 1) if rays[i][1] >= lnx > rays[i + 1][1])
    t, x = np.array(rays[max(i - 3, 0):i + 5]).T
    assert (np.diff(x) < 0).all(), "the shell does not move inward there"
    cubic = brentq(lambda c: float(make_interp_spline(t, x, k=3)(c)) - lnx, rays[i][0], rays[i + 1][0], xtol=1e-13)
    (a, u), (b, v) = rays[i], rays[i + 1]
    return cubic, a + (b - a) * (lnx - u) / (v - u)


def splines(head, t):
    """dphi/dX at the center (changes sign after h), g1 and q^2 over three half periods as quintic splines of s"""
    h = head["h"]
    s, phi, g1, q2 = t.T
    ext = np.r_[s - h, s, s + h]
    return (make_interp_spline(ext, np.r_[-phi, phi, -phi], k=5), make_interp_spline(ext, np.tile(g1, 3), k=5),
            make_interp_spline(ext, np.tile(q2, 3), k=5))


def reading(head, t, xcore, rays, cores=CORES):
    h, n = head["h"], head["D"] - 2
    phi, g1, q2 = splines(head, t)
    ss = np.linspace(0, h, 4001)
    dss = ss[1]
    i = int(q2(ss[:-1]).argmin())
    r = minimize_scalar(lambda s: float(q2(s % h)), bounds=(ss[i] - dss, ss[i] + dss), method="bounded", options=dict(xatol=1e-11))
    s0 = r.x % h
    v = phi(s0 + ss)
    idx = np.flatnonzero(v[:-1] * v[1:] < 0)
    assert len(idx) == 1, f"{len(idx)} reversals at the center in one half period"
    sc = (brentq(lambda s: float(phi(s)), s0 + ss[idx[0]], s0 + ss[idx[0] + 1], xtol=1e-13) - s0) % h

    def lnT(s):
        """ln of the proper time left at the center, from du/ds = 2 exp(-s) / g1 with g1 of period h"""
        u = np.linspace(0, h, 4001)
        f = 2 * np.exp(-u) / g1((s + u) % h)
        integral = (f[0] + f[-1] + 4 * f[1:-1:2].sum() + 2 * f[2:-1:2].sum()) * (u[1] - u[0]) / 3
        return -s + math.log(integral / (1 - math.exp(-h)))

    lnx = math.log(cores * xcore)
    shell, linear = ray_clock(rays, lnx)
    exact = shell_clock(lnx, n)
    return dict(solution=head["k"], D=head["D"], grid=head["grid"], h=h, X_core=xcore, s0=s0, center=sc, shell=shell, time=sc - shell,
                time_linear=sc - linear, shell_exact=exact, time_exact=sc - exact, time_tau=lnT(s0 + shell) - lnT(s0 + sc))


def readings(raw, cores=CORES):
    out = []
    for path in sorted(Path(raw, "track").glob("*.track")):
        head, t = read_track(path)
        wide = Path(raw, "rows", path.stem + "w10.txt")  # a table reaching ln X = -10, where the core is too small for -7.5
        out.append(reading(head, t, *read_row(wide if wide.exists() else Path(raw, "rows", path.stem + ".txt")), cores))
    return sorted(out, key=lambda r: (r["D"], r["solution"], r["grid"]))


def text(r):
    return [str(r["solution"]), f"{r['D']:g}", r["grid"], f"{r['h']:.10f}", f"{r['X_core']:.6e}"] + [f"{r[c]:.5f}" for c in COLS[5:]]


def write():
    rows = readings(ARGS[1])
    with open(CSV, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(COLS)
        w.writerows(text(r) for r in rows)
    print(f"{CSV.name}: {len(rows)} states")


def planted():
    """a track and rays with a known time: the center's reversal A after the cone's, the shell the exact one delayed by late"""
    D, h, s0, A, late, xc = 5.0, 5.0, 1.2, 2.9, 0.3, 0.01
    s = np.linspace(0, h, 1500, endpoint=False)
    t = np.c_[s, np.sin(math.pi * (s - s0 - A) / h), np.full_like(s, 2.0), 1 - 0.5 * np.cos(2 * math.pi * (s - s0) / h)]
    rays = [(c, fs.curve(c - late, D - 2)) for c in np.arange(0.02, 4.0, 0.02)]
    r = reading(dict(D=D, h=h, k=0, grid="G0"), t, xc, rays)
    want = A - shell_clock(math.log(CORES * xc), D - 2) - late - (0.01 if MUT == "plant" else 0.0)
    return r["time"] - want, r["time_tau"] - r["time"]


def check():
    bad = 0

    def say(name, ok, what):
        nonlocal bad
        bad += not ok
        print(f"{'pass' if ok else 'FAIL'}  {name}: {what}")

    a, b = planted()
    say("planted", abs(a) < 1e-6 and abs(b) < 1e-6, f"time off by {a:.1e}, tau less s by {b:.1e}")
    stored = list(csv.DictReader(open(CSV)))
    if len(ARGS) > 1:
        new = [dict(zip(COLS, text(r))) for r in readings(ARGS[1])]
        worst = max(abs(float(x[c]) - float(y[c])) for x, y in zip(stored, new) for c in COLS[5:]) if len(new) == len(stored) else math.inf
        say("csv", worst < 2e-5, f"{len(new)} states read again, largest difference {worst:.1e}")
    rows = [{c: (v if c == "grid" else float(v)) for c, v in r.items()} for r in stored]
    key = "time_exact" if MUT == "exact" else "time"
    shift = {"before": 1, "after": -1}.get(MUT, 0)
    for r in rows:
        r["t"] = r[key] + shift * r["h"]
        if MUT == "cores":  # 1.5 core radii for 1.6: the exact shell's move
            r["t"] += shell_clock(math.log(1.6 * r["X_core"]), r["D"] - 2) - shell_clock(math.log(1.5 * r["X_core"]), r["D"] - 2)
    best = {(r["D"], int(r["solution"])): r for r in sorted(rows, key=lambda r: r["grid"])}
    for k, want in TASK.items():
        if (4, k) in best:
            say(f"D 4 solution {k}", abs(best[4, k]["t"] - want) <= 0.002, f"{best[4, k]['t']:.4f} against {want}")
    pairs = [(r, best[r["D"], int(r["solution"])]) for r in rows if r is not best[r["D"], int(r["solution"])]]
    if pairs:
        w = max(abs(x["t"] - y["t"]) for x, y in pairs)
        say("grids", w <= 0.001, f"{len(pairs)} second grids, largest difference {w:.5f}")
    held, top = [], {}
    for D in sorted({D for D, _ in best}):
        v = {k: r["t"] for (d, k), r in best.items() if d == D and k >= 3}
        if not v:
            continue
        x = np.array(list(v.values()))
        spread, top[D] = float((x.max() - x.min()) / abs(x.mean())), v[max(v)]
        ok = len(v) >= 3 and spread <= 0.01
        held += [D] if ok else []
        two = best.get((D, 2))
        print(f"      D {D:g}: solutions {sorted(v)} mean {x.mean():.4f} spread {100 * spread:.2f} %" + (f", solution 2 {two['t']:.4f}" if two else ""))
        # paired one reversal off, each time moves by its own h
        off = x + np.array([best[D, k]["h"] for k in v])
        if len(v) >= 2:
            say(f"control D {D:g}", (off.max() - off.min()) / off.mean() > 0.01,
                f"paired with the reversal before, spread {100 * (off.max() - off.min()) / off.mean():.0f} %")
    # the solutions off the highest one by more than 1 % are those with a core above WIDE of the cone
    off = [(r, r["t"] / best[r["D"], max(k for d, k in best if d == r["D"])]["t"] - 1) for r in best.values() if r["solution"] < max(k for d, k in best if d == r["D"])]
    for r, o in sorted(off, key=lambda p: p[0]["X_core"]):
        print(f"      core {r['X_core']:.4f}  D {r['D']:g} solution {int(r['solution'])}: {100 * o:+.2f} % of the highest")
    wrong = [(r["D"], int(r["solution"])) for r, o in off if (abs(o) > 0.01) != (r["X_core"] > WIDE)]
    if WIDE_MISS is not None:
        say("core", wrong == WIDE_MISS, f"off by more than 1 % against core above {WIDE}: exceptions {wrong}, stated {WIDE_MISS}")
    if HELD is not None:
        say("held", held == HELD, f"within 1 % at D {held}, stated {HELD}")
    if GUESS is not None:
        test = [D for D in (3.5, 4.5, 5.5, 6) if D in top]
        miss = {D: top[D] / GUESS[1](D) - 1 for D in test}
        print("      guess " + GUESS[0] + ": " + ", ".join(f"D {D:g} {GUESS[1](D):.4f} ({100 * miss[D]:+.1f} %)" for D in test))
        holds = [D for D in test if abs(miss[D]) <= 0.01]
        say("guess", holds == GUESS_HOLDS, f"within 1 % at D {holds}, stated {GUESS_HOLDS}")
    print(f"{bad} failed")
    sys.exit(1 if bad else 0)


def track():
    sol, out = ARGS[1], ARGS[2]
    lines = open(sol).read(200).split("\n")
    D = float(lines[1].split()[0]) + 2
    h = float(lines[2].split()[0])
    binary = KW.get("bin", str(HERE / "flow_period" / "target" / "release" / "flow_period"))
    body = subprocess.run([binary, "track", sol], capture_output=True, text=True, check=True).stdout
    Path(out).write_text(f"# {D:.10g} {h!r} {KW['k']} {KW['grid']}\n{body}")


if __name__ == "__main__":
    {"track": track, "write": write, "check": check}.get(ARGS[0] if ARGS else "", lambda: print(__doc__))()
