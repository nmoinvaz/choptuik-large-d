#!/usr/bin/env python3
"""Growing spherical modes of Choptuik's solution below D = 4 (notes/LOW_COUNT.md, #1326).

The solutions are flow_period's (H as a function of X = r/R, double-double, notes/FLOW_PERIOD.md), and the rates are the multipliers of
the closed orbit (its command `rates`, raw I1326-growthdd/program; PROGRAM is that build). Each D is solved on two grids. Run from the
repository's root as `python3 solver/newmath/low_count.py CMD`. Every command but table, check and plot works in a folder DIR.

  starts DIR --bin=PROGRAM --raw=CLONE --raw2=CLONE   DIR/starts/D.txt from stored states of the raw-data repositories (SOURCES)
  walk DIR --bin=PROGRAM    DIR/starts/3.2.txt, which has no stored state that loads: solves D = 3.4, 3.3, 3.25, 3.225 in turn, each from
                            the polynomial in D through the three solutions above, starting at DIR/starts/3.5.txt and 3.4.txt
  run DIR --bin=PROGRAM [--jobs=5] [--only=D,D]       every solve and every rate that is missing, --jobs at a time on one thread each
  table DIR [--write]       low_count.csv (one row per D and grid) and low_count_rates.csv (every listed rate) from DIR
  check [--mutate=extra|grid|cone|zero|gamma]   exits 1 unless at every D and grid there is exactly one growing mode, the cone's rate and
                            the rate 0 (twice) are there, the two grids agree on the growing mode within 1e-4 and 1/rate is the stored
                            gamma within its bar (BARS)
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
GRIDS = {"G1": [], "G2": ["n0=26", "nn=30", "nf=22", "k=60"], "G3": ["nf=28"]}
# the outer domains (nf points each) set the error below D = 3.3, so the two grids move with D
PLAN = {"4": ("G1", "G2"), "3.5": ("G1", "G2"), "3.4": ("G1", "G2"), "3.3": ("G1", "G2"), "3.2": ("G3", "G2"), "3.1": ("G3", "G2"),
        "3.05": ("G3", "G2"), "3.02": ("G3", "G2"), "3.01": ("G3", "G2"), "3.003": ("G3", "G2"), "3.00125": ("G3", "G2")}
# D -> (clone, path, kind): a state of solver/rt (rts), one in W = eps w (rtsW), or a saved flow solution (txt)
SOURCES = {"4": ("raw2", "I1326-growthdd/states/s1_4.txt", "txt"),
           "3.5": ("raw2", "I1335-lightpage/states/s1_3.49.rts", "rts"),
           "3.4": ("raw2", "I1335-lightpage/states/s1_3.39970703125.rts", "rts"),
           "3.1": ("raw2", "I1335-lightpage/states/s1_3.1.rts", "rts"),
           "3.05": ("raw", "I1326-rtspeed-dh370/states/s48_3.05.rts", "rts"),
           "3.02": ("raw2", "I1335-lightpage/states/s1_3.02.rts", "rts"),
           "3.01": ("raw", "I1195-d3-sprites/d3/states/solved_3.01.rts", "rtsW"),
           "3.003": ("raw", "I1195-d3-sprites/d3/states/solved_3.003.rts", "rtsW"),
           "3.00125": ("raw2", "I1335-lightpage/states/s1_3.00125.rts", "rts")}
WALK = ["3.4", "3.3", "3.25", "3.225"]
SOLVED = re.compile(r"^SOLVED D \S+ period (\S+)", re.M)


def env(threads=1):
    return dict(os.environ, RAYON_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")


def run_program(args, log, threads=1):
    p = subprocess.run(["nice", "-n", "10", KW["bin"], *args], env=env(threads), capture_output=True, text=True)
    open(log, "w").write(p.stdout + p.stderr)
    return p.returncode, p.stdout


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
            p = subprocess.run([sys.executable, os.path.join(HERE, "flow_period.py"), "start", got, os.path.join(out, f"{D}.txt"), f"--bin={KW['bin']}"], env=env(), capture_output=True, text=True)
            print(D, "exit", p.returncode, (p.stdout + p.stderr).strip().split("\n")[-1], flush=True)
    return True


def solve(start, out, D, grid, log, threads=1):
    code, text = run_program(["solve", start, out, f"d={D}", "it=8", *GRIDS[grid]], log, threads)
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
        if not os.path.exists(out) and solve(start, out, D, "G1", os.path.join(folder, "logs", f"walk_{D}.log"), 4) is None:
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
        code, _ = run_program(["rates", state(D, g), "count=" + KW.get("count", "10")], rate(D, g) + ".part")
        run_program(["track", state(D, g)], rate(D, g)[:-4] + ".track")
        if code == 0:
            os.replace(rate(D, g) + ".part", rate(D, g))
        print(f"rates {D} {g} exit {code} {time.time() - t:.0f} s", flush=True)

    jobs, busy, done = int(KW.get("jobs", 5)), {}, set()
    with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
        while True:
            ready = []
            for D in only:
                first, second = PLAN[D]
                start = os.path.join(folder, "starts", f"{D}.txt")
                for g, source in ((first, start), (second, state(D, first))):
                    # a solution counts only when its solve has ended
                    solving = ("solve", D, g) in busy.values()
                    if not os.path.exists(state(D, g)):
                        if os.path.exists(source) and ("solve", D, first) not in busy.values() and ("solve", D, g) not in done:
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


if __name__ == "__main__":
    do = {"starts": starts, "walk": walk, "run": run}
    if not ARGS or ARGS[0] not in do:
        sys.exit(__doc__)
    sys.exit(0 if do[ARGS[0]](*ARGS[1:]) else 1)
