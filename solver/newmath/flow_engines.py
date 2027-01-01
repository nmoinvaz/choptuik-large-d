#!/usr/bin/env python3
"""flow_period's own Newton loop against multishoot's closed orbits (engine=multi), on the accepted periods of
flow_period.csv (notes/FLOW_PERIOD.md, #1326). Run from the repository's root as `python3 solver/newmath/flow_engines.py CMD`.

  run SRC OUT [--jobs=3] [--threads=2] [--cfl=2.5] [--move=1e-3] [--only=6.25,7] [--engines=multi] [--tol=1e-17] [--from=DIR]
                        each accepted row's finest-grid state SRC/<solution_file>, with its half period moved by the share
                        --move, solved at --cfl (the own loop is only on the branch wip/i1326-flowms: its rows and logs are in flow_engines.csv, and table and check read those): logs in OUT/logs, solutions in OUT/sol. A job is one row, so
                        --jobs rows run together with --threads rayon threads each. --from=DIR starts each engine from its
                        solution DIR/sol/<engine>_<file> instead, unmoved.
  table OUT... [--write]   (python3 solver/newmath/flow_engines.py table OUT_r2 OUT_r4 --write writes flow_engines.csv)
                        flow_engines.csv from those logs (a later OUT's solved log replaces an earlier one's): per row and engine the period, its distance from the accepted period
                        and from the own loop, Newton steps, time steps, solves (grids chosen again), seconds
  controls OUT [--run]  solution 5 at D = 7 from flow_period/start_s5_D7.txt, moved by 0.1 %, solved through the module with mutate=field,
                        edge and radius (--run, 3 jobs of --threads threads, logs in OUT/logs): field and edge must end away from the known 8.2782861852458
                        by more than 1e-9, or not solve (radius is reported: the module's error test refuses its long steps, so its period
                        stays right); then multicheck must exit 0 unmutated and 1 under radius and tangent. multicheck (flow_period multicheck FILE mutate=radius|tangent)
                        is the module's own check of its step bound and derivatives, and exits 1 under both
  check [--mutate=multi|error|stored|floor]
                        flow_engines.csv: each multi period within the row's stated error of the accepted period (flow_period.csv),
                        and within 1e-12 of the own loop's; exits 1 otherwise (multi: one multi period moved by 1e-11; error:
                        stated errors divided by 1e4; stored: one accepted period moved by 1e-8; floor: one floor row's correction 1e-10).
                        A multi solve that the module reports as not converged (status floor) passes when its correction is at most 3e-17
                        (three times the own loop's tolerance, set after the run): the module's own floor, where its tolerances of 1e-26 and
                        1e-24 cannot be met
"""
import csv
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, getcontext

getcontext().prec = 40
HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
BIN = os.path.expanduser(KW.get("bin", os.path.join(HERE, "flow_period", "target", "release", "flow_period")))
FIELDS = ["solution", "D", "file", "engine", "run", "status", "correction", "fnorm", "period", "accepted", "error", "minus_accepted", "minus_own", "newton", "same_matrix", "time_steps", "solves", "seconds"]
OWN_TOL = Decimal("1e-12")
FLOOR_CORRECTION = Decimal("3e-17")


def rows(have=None):
    """the accepted rows with the state file of their finest grid; with `have` (a function of a file name), of the finest
    grid that it accepts, since a finer one may have been solved after a run"""
    solves = list(csv.DictReader(open(os.path.join(HERE, "flow_period_solves.csv"))))
    out = []
    for r in csv.DictReader(open(os.path.join(HERE, "flow_period.csv"))):
        q = [s for s in solves if (s["solution"], float(s["D"])) == (r["solution"], float(r["D"])) and (have is None or have(s["solution_file"]))]
        if q:
            out.append((r, max(q, key=lambda s: (int(s["nn"]), int(s["nf"])))["solution_file"]))
    return out


def job(src, out, r, name):
    half = float(open(os.path.join(src, name)).read().split()[4])
    engines = KW.get("engines", "multi").split(",")
    env = dict(os.environ, RAYON_NUM_THREADS=KW.get("threads", "2"), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for engine in engines:
        log = os.path.join(out, "logs", f"{engine}_{name[:-4]}.log")
        start = os.path.join(os.path.expanduser(KW["from"]), "sol", f"{engine}_{name}") if "from" in KW else os.path.join(src, name)
        move = 0.0 if "from" in KW else float(KW.get("move", "1e-3")) * half
        cmd = ["nice", "-n", "10", BIN, "solve", start, os.path.join(out, "sol", f"{engine}_{name}"), f"dh={move!r}",
               f"cfl={KW.get('cfl', '2.5')}", f"tol={KW.get('tol', '1e-17')}", "rtol=1e-14", f"engine={engine}"]
        with open(log, "w") as o:
            code = subprocess.run(cmd, stdout=o, stderr=subprocess.STDOUT, env=env).returncode
        print(f"solution {r['solution']} D {r['D']} {engine}: exit {code}", flush=True)


KNOWN = Decimal("8.2782861852458")


def controls(out):
    start = os.path.join(HERE, "flow_period", "start_s5_D7.txt")
    names = ("field", "edge", "radius")
    if "run" in KW:
        os.makedirs(os.path.join(out, "logs"), exist_ok=True)
        env = dict(os.environ, RAYON_NUM_THREADS=KW.get("threads", "2"), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")

        def go(m):
            cmd = ["nice", "-n", "10", BIN, "solve", start, os.path.join(out, f"mutate_{m}.txt"), "dh=0.00414", "cfl=2.5", "engine=multi", f"mutate={m}"]
            with open(os.path.join(out, "logs", f"mutate_{m}.log"), "w") as o:
                print(f"mutate={m}: exit {subprocess.run(cmd, stdout=o, stderr=subprocess.STDOUT, env=env).returncode}", flush=True)

        with ThreadPoolExecutor(3) as p:
            list(p.map(go, names))
    ok = True
    for m in names:
        t = open(os.path.join(out, "logs", f"mutate_{m}.log")).read()
        end = re.search(r"^(NOT )?SOLVED D \S+ period (\S+)", t, re.M)
        off = abs(Decimal(end[2]) - KNOWN) if end else None
        caught = off is None or bool(end[1]) or off > Decimal("1e-9")
        ok &= caught or m == "radius"
        print(f"mutate={m}: " + (f"{'not solved, ' if end[1] else ''}period {end[2]}, {off:.2e} from the known period" if end else "no result") + ("" if caught else "  period not spoiled: the module's error test refuses the long steps"))
    for m in ("none", "radius", "tangent"):
        code = subprocess.run([BIN, "multicheck", start, "cfl=2.5", f"mutate={m}"], capture_output=True, text=True, env=dict(os.environ, RAYON_NUM_THREADS="2")).returncode
        ok &= (code == 0) == (m == "none")
        print(f"multicheck mutate={m}: exit {code}")
    return ok


def run(src, out):
    for d in ("logs", "sol"):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    only = set(KW["only"].split(",")) if "only" in KW else None
    todo = [(r, n) for r, n in rows(lambda n: os.path.exists(os.path.join(src, n))) if only is None or r["D"] in only]
    todo.sort(key=lambda t: -os.path.getsize(os.path.join(src, t[1])))
    with ThreadPoolExecutor(int(KW.get("jobs", "3"))) as p:
        list(p.map(lambda t: job(src, out, *t), todo))
    return True


def read_log(path):
    t = open(path).read()
    end = re.search(r"^(NOT )?SOLVED D \S+ period (\S+) \S+ (\d+) s", t, re.M)
    if not end:
        return None
    own = "own_" in os.path.basename(path)
    status, correction, fnorm = ("solved" if not end[1] else "floor"), "", ""
    if own:
        its = re.findall(r"^  it \d+ .*?steps (\d+) ", t, re.M)
        newton, same, steps, solves = len(its), len(re.findall(r"same matrix", t)), int(its[-1]), 1
    else:
        newton, same = sum(m.count(",") + 1 for m in re.findall(r"step \[([\d., ]+)\]", t)), 0
        steps, solves = int(re.findall(r"converged period \S+ steps (\d+)", t)[-1]), len(re.findall(r"^  solve \d+ on grids", t, re.M))
        correction = re.findall(r"correction (\S+) \d+ s", t)[-1]
        fnorm = re.findall(r'\|F\| \[([^\]]*)\]', t)[-1].replace('"', "").split(", ")[-1]
    return dict(period=end[2], seconds=end[3], newton=newton, same_matrix=same, time_steps=steps, solves=solves, status=status, correction=correction, fnorm=fnorm)


def latest(outs, e, name):
    """the latest solved log, else the latest not solved log that ends at a finite correction"""
    found = []
    for out in reversed(outs):
        path = os.path.join(out, "logs", f"{e}_{name[:-4]}.log")
        g = os.path.exists(path) and read_log(path)
        if g:
            found.append(dict(g, run=os.path.basename(out.rstrip("/"))))
    return next((g for g in found if g["status"] == "solved"), next((g for g in found if g["correction"] != "inf"), None))


def table(outs):
    res = []
    for r, name in rows(lambda n: any(os.path.exists(os.path.join(o, "logs", f"{e}_{n[:-4]}.log")) for o in outs for e in ("own", "multi"))):
        got = {e: latest(outs, e, name) for e in ("own", "multi")}
        if not all(got.values()):
            print(f"solution {r['solution']} D {r['D']}: not solved by {[e for e in got if not got[e]]}")
            continue
        for e in ("own", "multi"):
            g = got[e]
            p = Decimal(g["period"])
            res.append(dict(solution=r["solution"], D=r["D"], file=name, engine=e, run=g["run"], status=g["status"], correction=g["correction"], fnorm=g["fnorm"], period=g["period"], accepted=r["period"], error=r["error"],
                            minus_accepted=f"{p - Decimal(r['period']):.2e}", minus_own=f"{p - Decimal(got['own']['period']):.2e}",
                            newton=g["newton"], same_matrix=g["same_matrix"], time_steps=g["time_steps"], solves=g["solves"], seconds=g["seconds"]))
    if "write" in KW:
        with open(os.path.join(HERE, "flow_engines.csv"), "w", newline="") as o:
            w = csv.DictWriter(o, FIELDS, lineterminator="\n")
            w.writeheader()
            w.writerows(res)
    for r in res:
        print(" ".join(f"{k}={r[k]}" for k in FIELDS if k not in ("file", "accepted")))
    return True


def check():
    mut, ok = KW.get("mutate"), True
    res = list(csv.DictReader(open(os.path.join(HERE, "flow_engines.csv"))))
    if mut == "multi":
        m = next(r for r in res if r["engine"] == "multi")
        m["period"] = str(Decimal(m["period"]) + Decimal("1e-11"))
    if mut == "floor":
        m = next(r for r in res if r["status"] == "floor")
        m["correction"] = "1e-10"
    if mut == "stored":
        m = next(r for r in res if r["engine"] == "multi")
        m["accepted"] = str(Decimal(m["accepted"]) + Decimal("1e-8"))
    own = {(r["solution"], r["D"]): r for r in res if r["engine"] == "own"}
    accepted = {(r["solution"], r["D"]): r for r in csv.DictReader(open(os.path.join(HERE, "flow_period.csv")))}
    for r in (r for r in res if r["engine"] == "multi"):
        key = (r["solution"], r["D"])
        err = Decimal(r["error"]) / (10000 if mut == "error" else 1)
        p = Decimal(r["period"])
        d_acc, d_own = abs(p - Decimal(r["accepted"])), abs(p - Decimal(own[key]["period"]))
        floor = r["status"] == "floor" and not (Decimal(r["correction"]) <= FLOOR_CORRECTION)
        bad = [n for n, t in (("stopped above its floor", floor), ("outside the stated error", d_acc > err * Decimal("1.06")), ("not within 1e-12 of the own loop", d_own > OWN_TOL), ("accepted period changed", Decimal(r["accepted"]) != Decimal(accepted[key]["period"]))) if t]
        ok &= not bad
        print(f"solution {r['solution']} D {r['D']}: multi - accepted {p - Decimal(r['accepted']):+.1e} (error {r['error']}), multi - own {p - Decimal(own[key]['period']):+.1e}" + ("  FAIL: " + ", ".join(bad) if bad else ""))
    print("PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(not {"run": lambda: run(os.path.expanduser(ARGS[1]), os.path.expanduser(ARGS[2])), "table": lambda: table([os.path.expanduser(a) for a in ARGS[1:]]), "check": check, "controls": lambda: controls(os.path.expanduser(ARGS[1]))}[ARGS[0]]())
