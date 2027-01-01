#!/usr/bin/env python3
"""Growing spherical modes of Choptuik's solution below D = 4 (notes/LOW_COUNT.md, #1326).

The solutions are flow_period's (H as a function of X = r/R, double-double, notes/FLOW_PERIOD.md), and the rates are the multipliers of
the closed orbit (its command `rates`, raw I1326-growthdd/program; PROGRAM is that build). A grid resolves the solution when its period
is the stored one of hp/data/solutions_all_D.csv within BARS["period"]; only such grids are compared. Run from the
repository's root as `python3 solver/newmath/low_count.py CMD`. Every command but table, check and plot works in a folder DIR.

  starts DIR --bin=PROGRAM --raw=CLONE --raw2=CLONE   DIR/starts/D.txt from stored states of the raw-data repositories (SOURCES)
  walk DIR --bin=PROGRAM    DIR/starts/3.2.txt, which has no stored state that loads: solves D = 3.5 and 3.4 from their starts,
                            then 3.3, 3.25 and 3.225, each from the polynomial in D through the nearest solutions above
                            (three at most), and predicts 3.2 the same way
  fine STATE OUT --bin=PROGRAM   one stored state on the narrow-domain grid FINE (what starts does below D = 3.1)
  run DIR --bin=PROGRAM [--jobs=5] [--only=D,D]       every solve and every rate that is missing, --jobs at a time on one thread each
  table DIR [--write]       low_count.csv (one row per D and grid) and low_count_rates.csv (every listed rate) from DIR, and the stored
                            gamma of hp/data/gamma_all.csv, hp/data/gamma_cut_refit.csv or solver/rt/data/rt_modes.csv; where
                            rt_modes.csv has the rate of the shooting method at D, that too
  check [--mutate=extra|grid|cone|zero|gamma|shooting|period|tail]   exits 1 unless at every D of SETTLED two grids resolve the solution and agree
                            on the growing mode within 1e-4, and on every resolving grid there is exactly one growing mode, the cone's rate
                            the rate 0 (twice) are there and the listed rates reach a decaying one, 1/rate is the stored gamma within its bar (BARS) and, where there is one, the
                            rate is the shooting method's within its bar; other grids are printed and not counted
  plot [--check]            low_count.svg from the tables
"""
import concurrent.futures
import csv
import glob
import math
import os
import re
import subprocess
import sys
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
GRIDS = {"G1": [], "G2": ["n0=26", "nn=30", "nf=22", "k=60"], "G3": ["nf=28"], "H1": ["wf=0.2", "nf=20"], "H2": ["wf=0.2", "nf=24"], "H3": ["wf=0.2", "nf=28"]}
# toward D = 3 a sharp feature of H moves toward the center, and it needs narrower domains in ln X (H) than the default ones (G)
PLAN = {"4": ("G1", "G2"), "3.5": ("G1", "G2"), "3.4": ("G1", "G2"), "3.3": ("G1", "G2"), "3.2": ("G3", "G2"), "3.1": ("G3", "H2"),
        "3.05": ("H1", "H2"), "3.02": ("H1", "H2", "H3"), "3.01": ("H1",)}
# the D with two resolving grids
SETTLED = ("4", "3.5", "3.4", "3.3", "3.2", "3.1", "3.05")
# the converter's starts at these D are made on this grid, over the 24 domains that reach ln X = -5.4
FINE = ["j=24", "wf=0.2", "nf=24"]
# D -> (clone, path, kind): a state of solver/rt (rts), one in W = eps w (rtsW), or a saved flow solution (txt)
SOURCES = {"4": ("raw2", "I1326-growthdd/states/s1_4.txt", "txt"),
           "3.5": ("raw2", "I1335-lightpage/states/s1_3.49.rts", "rts"),
           "3.4": ("raw2", "I1335-lightpage/states/s1_3.39970703125.rts", "rts"),
           "3.1": ("raw2", "I1326-split-mm5/down/D3.1.rts", "rts"),
           "3.05": ("raw", "I1328-modes-dh610/sol/moved_D3.05_M96.rts", "rts"),
           "3.02": ("raw", "I1328-modes-dh610/low/D3.02_M96.rts", "rts"),
           "3.01": ("raw", "I1195-d3-sprites/d3/states/solved_3.01.rts", "rtsW"),
           "3.003": ("raw", "I1195-d3-sprites/d3/states/solved_3.003.rts", "rtsW"),
           "3.00125": ("raw", "I1274-dh370/rtgam/cut64/in_lowG_D3.00125.rts", "rts")}
WALK = ["3.4", "3.3", "3.25", "3.225"]
SOLVED = re.compile(r"^SOLVED D \S+ period (\S+)", re.M)
RATE = re.compile(r"^ +rate (\S+) phase (\S+) residual (\S+) change (\S+)", re.M)
ROWS = os.path.join(HERE, "low_count.csv")
MODES = os.path.join(HERE, "low_count_rates.csv")
PICTURE = os.path.join(HERE, "low_count.svg")
ROW = ["D", "grid", "period", "period_minus_stored", "growing", "rate", "inverse_rate", "stored_gamma", "gamma_from", "inverse_rate_minus_gamma", "shooting_rate", "rate_minus_shooting", "cone_rate", "cone_kappa_over_h", "zeros", "first_decaying", "turns"]
MODE = ["D", "grid", "n", "rate", "phase", "kind"]
ALL = "hp/data/gamma_all.csv"
REFIT = "hp/data/gamma_cut_refit.csv"
RT = "solver/rt/data/rt_modes.csv"
PERIODS = "hp/data/solutions_all_D.csv"
GAMMA = {"4": ALL, "3.5": ALL, "3.4": ALL, "3.3": ALL, "3.2": REFIT, "3.1": REFIT, "3.05": RT, "3.02": ALL, "3.01": ALL}
# zero: |rate| below it; cone: distance from kappa/h; grid: growing rate between the two grids; gamma: |1/rate - stored gamma|;
# shooting: distance from the rate of the shooting method; period: distance from the stored period on a grid that resolves the solution
BARS = {"zero": 1e-6, "cone": 1e-5, "grid": 1e-4, "gamma": 1e-6, "shooting": 1e-6, "period": 1e-7}


def env():
    return dict(os.environ, RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")


def run_program(args, log):
    with open(log, "w") as f:
        p = subprocess.run(["nice", "-n", "10", KW["bin"], *args], env=env(), stdout=f, stderr=subprocess.STDOUT)
    return p.returncode, open(log).read()


def period(path):
    return 2 * float(open(path).read(300).split("\n")[2].split()[0])


def unw(source, out):
    """a state in W = eps w written with w and D = 3 + eps^2"""
    sys.path.insert(0, os.path.join(ROOT, "solver", "rt"))
    import rt_shoot as rs
    getcontext().prec = 60
    head, parts = rs.read(source, W=True)
    z, M, K = parts.sum(axis=0), head["M"], len(head["nodes"])
    eps = Decimal(head["eps"]) + Decimal(head["eps_lo"])
    for i in range(K):
        a = 3 * M + 7 * M * i
        z[a:a + M] /= float(eps)
    D, lo = rs.split_decimal(str(3 + eps * eps))
    rs.write(out, D, M, head["nodes"], [z], lo=lo)


def fine(source, out):
    """flow_period.py start with the grid FINE instead of its 14 domains"""
    sys.path.insert(0, HERE)
    import flow_period
    real = subprocess.run
    subprocess.run = lambda a, **kw: real([*a[:3], *FINE] if a[1:2] == ["grid"] else a, **kw)
    flow_period.start(source, out)
    subprocess.run = real
    return True


def starts(folder):
    out = os.path.join(folder, "starts")
    os.makedirs(out, exist_ok=True)
    for D, (clone, path, kind) in SOURCES.items():
        got = os.path.join(out, f"{D}.{'txt' if kind == 'txt' else 'rts'}")
        with open(got, "wb") as f:
            subprocess.run(["git", "-C", os.path.expanduser(KW[clone]), "show", f"origin/main:{path}"], stdout=f, check=True)
        if kind == "rtsW":
            unw(got, got)
        if kind != "txt":
            script = [os.path.abspath(__file__), "fine"] if PLAN.get(D, ("H1",))[0] == "H1" else [os.path.join(HERE, "flow_period.py"), "start"]
            p = subprocess.run([sys.executable, *script, got, os.path.join(out, f"{D}.txt"), f"--bin={KW['bin']}"], env=env(), capture_output=True, text=True)
            print(D, "exit", p.returncode, (p.stdout + p.stderr).strip().split("\n")[-1], flush=True)
    return True


def solve(start, out, D, grid, log):
    code, text = run_program(["solve", start, out, f"d={D}", "it=8", "tol=1e-8", "freeze=1e-2", *GRIDS[grid]], log)
    m = SOLVED.search(text)
    if code or not m:
        if os.path.exists(out):
            os.replace(out, out + ".failed")
        return None
    return float(m.group(1))


def walk(folder):
    os.makedirs(os.path.join(folder, "walk"), exist_ok=True)
    os.makedirs(os.path.join(folder, "logs"), exist_ok=True)
    have = {}
    for D in ["3.5", *WALK, "3.2"]:
        out = os.path.join(folder, "walk", f"s1_{D}.txt")
        start = os.path.join(folder, "starts", f"{D}.txt")
        if D not in ("3.5", "3.4"):
            above = sorted(have, key=float)[:3]
            subprocess.run([KW["bin"], "predict", start, *[have[d] for d in above], f"d={D}"], env=env(), check=True, capture_output=True)
        if D == "3.2":
            return True
        if not os.path.exists(out) and solve(start, out, D, "G1", os.path.join(folder, "logs", f"walk_{D}.log")) is None:
            return False
        have[D] = out
        print(D, period(out), flush=True)


def run(folder):
    for sub in ("states", "rates", "logs"):
        os.makedirs(os.path.join(folder, sub), exist_ok=True)
    state = lambda D, g: os.path.join(folder, "states", f"s1_{D}_{g}.txt")
    rate = lambda D, g: os.path.join(folder, "rates", f"s1_{D}_{g}.out")
    only = KW["only"].split(",") if "only" in KW else list(PLAN)

    def solve_job(D, g, start):
        t = time.time()
        got = solve(start, state(D, g), D, g, os.path.join(folder, "logs", f"solve_{D}_{g}.log"))
        print(f"solve {D} {g} period {got} {time.time() - t:.0f} s", flush=True)

    def rate_job(D, g):
        t = time.time()
        code, _ = run_program(["rates", state(D, g), "cfl=5", "count=" + KW.get("count", "10")], rate(D, g) + ".part")
        run_program(["track", state(D, g)], rate(D, g)[:-4] + ".track")
        if code == 0:
            os.replace(rate(D, g) + ".part", rate(D, g))
        print(f"rates {D} {g} exit {code} {time.time() - t:.0f} s", flush=True)

    jobs, busy, done = int(KW.get("jobs", 5)), {}, set()
    with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
        while True:
            ready = []
            for D in only:
                grids = PLAN[D]
                for i, g in enumerate(grids):
                    before = grids[i - 1] if i else None
                    source = state(D, before) if i else os.path.join(folder, "starts", f"{D}.txt")
                    # a solution counts only when its solve has ended
                    solving = ("solve", D, g) in busy.values()
                    if not os.path.exists(state(D, g)):
                        if os.path.exists(source) and ("solve", D, before) not in busy.values() and ("solve", D, g) not in done:
                            ready.append((1, ("solve", D, g), solve_job, (D, g, source)))
                    elif not solving and not os.path.exists(rate(D, g)) and ("rates", D, g) not in done:
                        ready.append((0, ("rates", D, g), rate_job, (D, g)))
            for _, key, job, args in sorted(ready, key=lambda x: x[0]):
                if len(busy) < jobs and key not in busy.values():
                    busy[pool.submit(job, *args)] = key
            if not busy:
                return True
            for f in concurrent.futures.wait(busy, timeout=5, return_when=concurrent.futures.FIRST_COMPLETED).done:
                f.result()
                done.add(busy.pop(f))


def read_csv(path):
    return list(csv.DictReader(open(path)))


def write_csv(path, head, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, head, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def stored_gamma(D):
    """the gamma on record at D: the entry of the finest M in the file"""
    name = GAMMA[D]
    rows = read_csv(os.path.join(ROOT, name))
    if name == ALL:
        got = [r for r in rows if float(r["D"]) == float(D)]
        return float(max(got, key=lambda r: int(r["M"]))["gamma"])
    if name == REFIT:
        got = [r for r in rows if r["part"] == "score" and r["item"] == f"gamma({D})"]
        return float(got[0]["reference"])
    got = [r for r in rows if r["solution"] == "1" and abs(float(r["D"]) - float(D)) < 1e-9 and r["kind"] == "physical" and r["gamma"]]
    return float(max(got, key=lambda r: int(r["M"]))["gamma"])


def shooting(D):
    """the growing rate of solver/rt's shooting method at D from the finest M, or None"""
    got = [r for r in read_csv(os.path.join(ROOT, RT)) if r["solution"] == "1" and abs(float(r["D"]) - float(D)) < 1e-9 and r["kind"] == "physical" and r["lambda"]]
    return float(max(got, key=lambda r: int(r["M"]))["lambda"]) if got else None


def stored_period(D):
    got = [r for r in read_csv(os.path.join(ROOT, PERIODS)) if r["solution"] == "1" and r["best"] == "1" and abs(float(r["D"]) - float(D)) < 1e-9]
    return float(got[0]["Delta"])


def cone_rate(track, state):
    """kappa / h with kappa = int (1 - q^2) ds over half a period h on the cone"""
    t = [[float(v) for v in r.split()] for r in open(track).read().split("\n") if r]
    h = period(state) / 2
    s = [r[0] for r in t] + [h]
    v = [1 - r[3] for r in t] + [1 - t[0][3]]
    return sum((v[i] + v[i + 1]) * (s[i + 1] - s[i]) / 2 for i in range(len(t))) / h


def kind(rate, phase, cone):
    if abs(rate) < BARS["zero"]:
        return "zero"
    if abs(rate - cone) < BARS["cone"] and abs(phase) < 1e-3:
        return "cone"
    return "growing" if rate > 0 else "decaying"


def table(folder):
    rows, modes = [], []
    for D, grids in PLAN.items():
        for g in grids:
            state, rates = os.path.join(folder, "states", f"s1_{D}_{g}.txt"), os.path.join(folder, "rates", f"s1_{D}_{g}.out")
            if not os.path.exists(rates):
                print("missing", D, g)
                continue
            text = open(rates).read()
            assert text.startswith("converged true"), rates
            cone = cone_rate(rates[:-4] + ".track", state)
            got = [(float(a), float(b)) for a, b, _, _ in RATE.findall(text)]
            kinds = [kind(a, b, cone) for a, b in got]
            for n, ((a, b), k) in enumerate(zip(got, kinds)):
                modes.append(dict(zip(MODE, (D, g, n, f"{a:.9f}", f"{b:.6f}", k))))
            top = [a for (a, _), k in zip(got, kinds) if k == "growing"]
            rate = max(top) if top else math.nan
            gamma, shot = stored_gamma(D), shooting(D)
            rows.append(dict(zip(ROW, (D, g, f"{period(state):.12f}", f"{period(state) - stored_period(D):.2e}", len(top), f"{rate:.9f}", f"{1 / rate:.12f}", f"{gamma:.12f}", GAMMA[D], f"{1 / rate - gamma:.2e}",
                                       "" if shot is None else f"{shot:.9f}", "" if shot is None else f"{rate - shot:.2e}",
                                       ";".join(f"{a:.9f}" for (a, _), k in zip(got, kinds) if k == "cone"), f"{cone:.9f}", kinds.count("zero"),
                                       f"{max((a for (a, _), k in zip(got, kinds) if k == 'decaying'), default=math.nan):.9f}", text.split()[3]))))
    for r in rows:
        print(" ".join(f"{k}={r[k]}" for k in ("D", "grid", "period", "growing", "rate", "inverse_rate_minus_gamma", "cone_rate", "zeros")))
    if "write" in KW:
        write_csv(ROWS, ROW, rows)
        write_csv(MODES, MODE, modes)
    return len(rows) == sum(map(len, PLAN.values()))


def resolves(row):
    return abs(float(row["period_minus_stored"])) < BARS["period"]


def settled(modes, D, grids):
    """(rates of each of two grids, how many of them from the top agree between the grids within BARS['grid'])"""
    a, b = [sorted((complex(float(m["rate"]), abs(float(m["phase"]))) for m in modes if m["D"] == D and m["grid"] == g), key=lambda z: (-z.real, z.imag)) for g in grids]
    n = 0
    while n < min(len(a), len(b)) and abs(a[n] - b[n]) < BARS["grid"]:
        n += 1
    return a, b, n


def check():
    rows, modes = read_csv(ROWS), read_csv(MODES)
    mutate = KW.get("mutate")
    if mutate == "extra":
        rows[0]["growing"] = "2"
    elif mutate == "grid":
        rows[0]["rate"] = str(float(rows[0]["rate"]) + 2 * BARS["grid"])
    elif mutate == "cone":
        rows[0]["cone_rate"] = ""
    elif mutate == "zero":
        rows[0]["zeros"] = "1"
    elif mutate == "gamma":
        rows[0]["stored_gamma"] = str(float(rows[0]["stored_gamma"]) + 2 * BARS["gamma"])
    elif mutate == "shooting":
        rows[0]["shooting_rate"] = str(float(rows[0]["rate"]) + 2 * BARS["shooting"])
    elif mutate == "period":
        rows[0]["period_minus_stored"] = str(2 * BARS["period"])
    elif mutate == "tail":
        modes = [m for m in modes if (m["D"], m["grid"]) != (rows[0]["D"], rows[0]["grid"]) or float(m["rate"]) > -1e-3]
    elif mutate:
        sys.exit("unknown mutation " + mutate)
    bad = []
    for D, grids in PLAN.items():
        here = [r for r in rows if r["D"] == D]
        if [r["grid"] for r in here] != list(grids):
            bad.append(f"D {D}: grids {[r['grid'] for r in here]}, not {list(grids)}")
            continue
        for r in here:
            name = f"D {D} {r['grid']}"
            listed = [float(m["rate"]) for m in modes if (m["D"], m["grid"]) == (D, r["grid"])]
            if not min(listed, default=0) < -0.1:
                bad.append(f"{name}: the listed rates do not reach a decaying one")
            off = 1 / float(r["rate"]) - float(r["stored_gamma"])
            if not resolves(r):
                near = min((v - float(r["cone_kappa_over_h"]) for v in listed), key=abs)
                print(f"{name}: not resolved, period off the stored one by {float(r['period_minus_stored']):.2e}; {r['growing']} positive rates",
                      f"that are neither a zero nor within 1e-5 of kappa/h, largest {r['rate']}, 1/rate - gamma = {off:.1e}, rate nearest kappa/h off it by {near:.1e}")
                continue
            if r["growing"] != "1":
                bad.append(f"{name}: {r['growing']} growing modes")
            if not r["cone_rate"] or abs(float(r["cone_rate"]) - float(r["cone_kappa_over_h"])) > BARS["cone"]:
                bad.append(f"{name}: no rate at the cone's kappa/h")
            if r["zeros"] != "2":
                bad.append(f"{name}: {r['zeros']} zero rates, not 2")
            if not abs(off) < BARS["gamma"]:
                bad.append(f"{name}: 1/rate - gamma = {off:.2e}")
            if r["shooting_rate"] and not abs(float(r["rate"]) - float(r["shooting_rate"])) < BARS["shooting"]:
                bad.append(f"{name}: rate - shooting = {float(r['rate']) - float(r['shooting_rate']):.2e}")
        good = [r for r in here if resolves(r)]
        if D not in SETTLED:
            differ = f"; the largest rates of the last two grids differ by {float(here[-1]['rate']) - float(here[-2]['rate']):.1e}" if len(here) > 1 else ""
            print(f"D {D}: not settled, {len(good)} resolving grids{differ}")
            continue
        if len(good) < 2:
            bad.append(f"D {D}: {len(good)} resolving grids, not 2")
            continue
        pair = good[-2:]
        d = float(pair[0]["rate"]) - float(pair[1]["rate"])
        if not abs(d) < BARS["grid"]:
            bad.append(f"D {D}: the grids differ by {d:.2e} in the growing rate")
        a, b, n = settled(modes, D, [r["grid"] for r in pair])
        print(f"D {D}: rate {pair[0]['rate']} / {pair[1]['rate']}, {n} of {min(len(a), len(b))} listed rates agree between the grids, lowest {a[n - 1].real if n else math.nan:+.4f}")
    for x in bad:
        print("FAIL", x)
    print("check", "failed" if bad else "passed", f"({len(rows)} rows)")
    return not bad


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as dg
    rows, modes = read_csv(ROWS), read_csv(MODES)
    W, X, Y, w, h = 900, 74, 92, 780, 430
    svg = dg.Svg(W)
    svg.text(16, 24, f"Choptuik's solution below D = 4: one growing spherical mode down to D = {min(SETTLED, key=float)}", size=15, fill=dg.INK, weight="bold")
    svg.text(16, 44, "Each mark is a rate of a perturbation, per unit of -ln(time left); above zero it grows. Filled and ring: two grids that reach the stored period.", size=11)
    svg.text(16, 60, "Dashed ring: a grid that misses the stored period. Cross: the growing rate from the shooting method.", size=11)
    xa, ya = dg.axes(svg, X, Y, w, h, (0.006, 1.3, "log"), (-5, 12), "D - 3 (log scale)", "growth rate (per unit of -ln T)", lambda v: f"{v:g}", lambda v: f"{v:g}")
    svg.line(X, ya(0), X + w, ya(0), dg.INK, 1.5)
    colors = {"growing": dg.SERIES[1], "cone": dg.SERIES[-1], "zero": dg.SERIES[3], "decaying": dg.SERIES[0]}
    good = {(r["D"], r["grid"]) for r in rows if resolves(r)}
    filled = {}
    for r in rows:
        if (r["D"], r["grid"]) in good:
            filled.setdefault(r["D"], r["grid"])
    for m in modes:
        v = float(m["rate"])
        if v < -5:
            continue
        x, y, c = xa(float(m["D"]) - 3), ya(v), colors[m["kind"]]
        tip = f"<title>D {m['D']} {m['grid']}: {v:+.6f}, phase {float(m['phase']):+.3f}, {m['kind']}</title>"
        if (m["D"], m["grid"]) not in good:
            svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="10" fill="none" stroke="{dg.INK}" stroke-width="1" stroke-dasharray="3,3">{tip}</circle>')
        elif m["grid"] == filled[m["D"]]:
            svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{c}">{tip}</circle>')
        else:
            svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7" fill="none" stroke="{c}" stroke-width="1.5">{tip}</circle>')
    for r in rows:
        if r["shooting_rate"] and r["grid"] == filled.get(r["D"]):
            x, y = xa(float(r["D"]) - 3), ya(float(r["shooting_rate"]))
            svg.line(x - 9, y - 9, x + 9, y + 9, dg.INK, 1.2)
            svg.line(x - 9, y + 9, x + 9, y - 9, dg.INK, 1.2)
    for i, (label, name) in enumerate([("the growing mode", "growing"), ("light cone's own rate (no mode)", "cone"),
                                       ("zero, twice (no mode)", "zero"), ("decaying", "decaying")]):
        y = Y + 20 + 18 * i
        svg.add(f'<circle cx="{X + 330}" cy="{y - 4}" r="4.5" fill="{colors[name]}"/>')
        svg.text(X + 342, y, label, size=11, fill=dg.INK)
    height = dg.footnote(svg, ["solver/newmath/low_count.py, flow_period at the commit of low_count.csv", "rates below -5 are not drawn"], "", [], Y + h + 34,
                         "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(height)
    if "check" in KW:
        have = open(PICTURE).read()
        print("plot", "matches" if have == text else "differs", PICTURE)
        return have == text
    open(PICTURE, "w").write(text)
    return True


if __name__ == "__main__":
    do = {"starts": starts, "fine": fine, "walk": walk, "run": run, "table": table, "check": check, "plot": plot}
    if not ARGS or ARGS[0] not in do:
        sys.exit(__doc__)
    sys.exit(0 if do[ARGS[0]](*ARGS[1:]) else 1)
