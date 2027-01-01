#!/usr/bin/env python3
"""flow_period's own Newton loop against multishoot's closed orbits (engine=multi), on the accepted periods of
flow_period.csv (notes/FLOW_PERIOD.md, #1326). Run from the repository's root as `python3 solver/newmath/flow_engines.py CMD`.

  run SRC OUT [--jobs=3] [--threads=2] [--cfl=2.5] [--move=1e-3] [--only=6.25,7]
                        each accepted row's finest-grid state SRC/<solution_file>, with its half period moved by the share
                        --move, solved by both engines at --cfl: logs in OUT/logs, solutions in OUT/sol. A job is one row, so
                        --jobs rows run together with --threads rayon threads each.
  table OUT [--write]   flow_engines.csv from those logs: per row and engine the period, its distance from the accepted period
                        and from the own loop, Newton steps, time steps, solves (grids chosen again), seconds
  check [--mutate=multi|error|stored]
                        flow_engines.csv: each multi period within the row's stated error of the accepted period (flow_period.csv),
                        and within 1e-12 of the own loop's; exits 1 otherwise (multi: one multi period moved by 1e-11; error:
                        stated errors divided by 1e4; stored: one accepted period moved by 1e-8)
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
FIELDS = ["solution", "D", "file", "engine", "period", "accepted", "error", "minus_accepted", "minus_own", "newton", "same_matrix", "time_steps", "solves", "seconds"]
OWN_TOL = Decimal("1e-12")


def rows():
    """the accepted rows with the state file of their finest grid"""
    solves = list(csv.DictReader(open(os.path.join(HERE, "flow_period_solves.csv"))))
    out = []
    for r in csv.DictReader(open(os.path.join(HERE, "flow_period.csv"))):
        q = [s for s in solves if (s["solution"], float(s["D"])) == (r["solution"], float(r["D"]))]
        top = max(q, key=lambda s: (int(s["nn"]), int(s["nf"])))
        out.append((r, top["solution_file"]))
    return out


def job(src, out, r, name):
    half = float(open(os.path.join(src, name)).read().split()[4])
    env = dict(os.environ, RAYON_NUM_THREADS=KW.get("threads", "2"), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for engine in ("own", "multi"):
        log = os.path.join(out, "logs", f"{engine}_{name[:-4]}.log")
        cmd = ["nice", "-n", "10", BIN, "solve", os.path.join(src, name), os.path.join(out, "sol", f"{engine}_{name}"),
               f"dh={float(KW.get('move', '1e-3')) * half!r}", f"cfl={KW.get('cfl', '2.5')}", "rtol=1e-14", f"engine={engine}"]
        with open(log, "w") as o:
            code = subprocess.run(cmd, stdout=o, stderr=subprocess.STDOUT, env=env).returncode
        print(f"solution {r['solution']} D {r['D']} {engine}: exit {code}", flush=True)


def run(src, out):
    for d in ("logs", "sol"):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    only = set(KW["only"].split(",")) if "only" in KW else None
    todo = [(r, n) for r, n in rows() if only is None or r["D"] in only]
    todo.sort(key=lambda t: -os.path.getsize(os.path.join(src, t[1])))
    with ThreadPoolExecutor(int(KW.get("jobs", "3"))) as p:
        list(p.map(lambda t: job(src, out, *t), todo))
    return True


def read_log(path):
    t = open(path).read()
    end = re.search(r"^SOLVED D \S+ period (\S+) \S+ (\d+) s", t, re.M)
    if not end:
        return None
    own = "own_" in os.path.basename(path)
    if own:
        its = re.findall(r"^  it \d+ .*?steps (\d+) ", t, re.M)
        newton, same, steps, solves = len(its), len(re.findall(r"same matrix", t)), int(its[-1]), 1
    else:
        newton, same = sum(m.count(",") + 1 for m in re.findall(r"step \[([\d., ]+)\]", t)), 0
        steps, solves = int(re.findall(r"converged period \S+ steps (\d+)", t)[-1]), len(re.findall(r"^  solve \d+ on grids", t, re.M))
    return dict(period=end[1], seconds=end[2], newton=newton, same_matrix=same, time_steps=steps, solves=solves)


def table(out):
    res = []
    for r, name in rows():
        got = {e: read_log(os.path.join(out, "logs", f"{e}_{name[:-4]}.log")) for e in ("own", "multi")}
        if not all(got.values()):
            print(f"solution {r['solution']} D {r['D']}: not solved by {[e for e in got if not got[e]]}")
            continue
        for e in ("own", "multi"):
            g = got[e]
            p = Decimal(g["period"])
            res.append(dict(solution=r["solution"], D=r["D"], file=name, engine=e, period=g["period"], accepted=r["period"], error=r["error"],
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
        bad = [n for n, t in (("outside the stated error", d_acc > err * Decimal("1.06")), ("not within 1e-12 of the own loop", d_own > OWN_TOL), ("accepted period changed", Decimal(r["accepted"]) != Decimal(accepted[key]["period"]))) if t]
        ok &= not bad
        print(f"solution {r['solution']} D {r['D']}: multi - accepted {p - Decimal(r['accepted']):+.1e} (error {r['error']}), multi - own {p - Decimal(own[key]['period']):+.1e}" + ("  FAIL: " + ", ".join(bad) if bad else ""))
    print("PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(not {"run": lambda: run(os.path.expanduser(ARGS[1]), os.path.expanduser(ARGS[2])), "table": lambda: table(os.path.expanduser(ARGS[1])), "check": check}[ARGS[0]]())
