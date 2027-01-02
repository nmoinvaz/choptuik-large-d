#!/usr/bin/env python3
"""wall_reasons.py [--out=CSV] [--check] [--mutate=floor] LOG...: why each solve of a flow-state walk ended (#1326)

LOG is a walk log of midcount_walk.py or wall_walk.py. One row per solve: the step in D from the highest state of the
start, the start's residual split into the cone series and the points, the iterations, the end and the reason:
  solved                  the solve printed SOLVED
  floor                   the residual reached 1e-22, the floor of the arithmetic (a state the walkers accept)
  killed by the walker    the walker stopped a solve that fell by under 20 % over three steps
  iteration cap           the solve used its iterations (10 unless the solve has it=), the residual ending above 1e-22
  newton stopped          fewer iterations than the cap: the line search found no decrease
--floor=X sets the floor (default 1e-22). wall_reasons.csv is the walks of this task, from the root of choptuik-large-d-raw2:
`python3 <code>/solver/newmath/wall_reasons.py --floor=1e-19 --out=<code>/solver/newmath/wall_reasons.csv I1326-wall-dh170/walk*/s*/walk_*.log`;
wall_reasons_old.csv is the walks of the growing-mode task, which accepted 1e-22:
`python3 <code>/solver/newmath/wall_reasons.py --out=<code>/solver/newmath/wall_reasons_old.csv I1326-midcount-dh170/chain/*/walk_*.log`.
--check compares the rows with the CSV and exits 1 on a difference; --mutate=floor counts 1e-15 as the floor, so that
--check must exit 1 on the logs that have a solve ending between the floor and 1e-15.
"""
import os
import re
import sys

IT = re.compile(r"\s+it (\d+) residual (\S+) \(points (\S+) series (\S+)\) -> (\S+) step (\S+) of (\S+) dh")
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
FLOOR = 1e-15 if KW.get("mutate") == "floor" else float(KW.get("floor", "1e-22"))
HEAD = "log,D,step,states,R0,R0_series,R0_points,iters,final,last_lam,why"


def rows(f):
    out, states = [], None
    for b in open(f).read().split("\n$ "):
        L = b.split("\n")
        cmd = L[0].split()
        if "predict" in cmd:
            st = [c for c in cmd[cmd.index("predict") + 2:] if "=" not in c]
            d = float(next(c for c in cmd if c.startswith("d="))[2:])
            states = d, [float(re.search(r"_([0-9.]+)_G", s)[1]) for s in st]
        if "solve" in cmd:
            its = [m.groups() for m in map(IT.match, L) if m]
            if not its:
                continue
            cap = next((int(c[3:]) for c in cmd if c.startswith("it=")), 10)
            res, fin = [float(i[1]) for i in its], float(its[-1][4])
            end = next((ln for ln in L if ln.startswith(("SOLVED", "NOT SOLVED"))), "")
            if end.startswith("SOLVED"):
                why = "solved"
            elif min(res + [fin]) < FLOOR:
                why = "floor"
            elif any("killed" in ln for ln in L if ln.startswith("#")):
                why = "killed by the walker"
            elif len(its) >= cap:
                why = "iteration cap"
            else:
                why = "newton stopped"
            d, ds = states or (0, [])
            out.append((os.path.join(os.path.basename(os.path.dirname(f)), os.path.basename(f)), d, d - ds[-1] if ds else 0, len(ds), res[0], float(its[0][3]), float(its[0][2]), len(its), fin, float(its[-1][5]), why))
    return out


def text():
    lines = [HEAD]
    for f in ARGS:
        lines += ["%s,%g,%.4f,%d,%.2e,%.1e,%.1e,%d,%.2e,%.3f,%s" % o for o in rows(f)]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    t = text()
    if "check" in KW:
        cur = open(KW["out"]).read() if os.path.exists(KW.get("out", "")) else None
        print("CSV is current" if cur == t else "CSV DIFFERS")
        sys.exit(0 if cur == t else 1)
    if "out" in KW:
        open(KW["out"], "w").write(t)
    print(t, end="")
