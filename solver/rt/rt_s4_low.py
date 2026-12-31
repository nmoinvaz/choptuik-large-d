#!/usr/bin/env python3
"""rt_s4_low.py: solution 4 below D 3.9 with rtshoot, on 128 to 224 harmonics, over states that rt_low.py and itself have solved (#1326).

    rt_s4_low.py predict OUT D... --M=128 --old=DIR --exe=PATH [--threads=6] [--above=D] [--order=6] [--by=1/D|eps] [--noise=...] [--pass=...]   solve D from a start predicted through solved states
    rt_s4_low.py raise   OUT D... --M=160 --old=DIR --exe=PATH [--threads=6] [--from=STATE]            solve D again on M, from its solved state on most harmonics
    rt_s4_low.py nodes   OUT D... --M=160 --old=DIR --exe=PATH [--threads=6]                           the second setting: other nodes, orders and weight

DIR is a walk folder that rt_low.py wrote (several with commas); its records and OUT/walk.jsonl say which states are solved.  A start is predicted by
`rtshoot predict` through the --order nearest D solved on 128 harmonics or more, each taken on its most harmonics and regridded to M and M's nodes, in 1/D from D 3.5 up
and in sqrt(D - 3) below, or in --by.  --above=D leaves out the states below D, for the control that solves a known point again.  Each solve is rt_low.newton:
the noise stages 1e-12, 1e-16, 1e-19 (--noise; a first stage of 1e-10 damps more of the weak directions), the last with exact factors, in up to --iter
Jacobians (16; a predicted start on D 3.6 and down takes more, and 24 is used).  A stage before the last ends at a step below --pass (1e-4).  One line of OUT/walk.jsonl a solve, in rt_low.py's form, so that
`rt_low.py table OLD... OUT` judges the points; a solve is taken when it ends SOLVED and Delta is within 1e-3 of the prediction, of itself.
Exit 1 if a solve is not taken.
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_low                                                           # noqa: E402

# nodes farther out than the end series of each number of harmonics can carry are refused by rt_low.fits
MAIN = {128: "0.048,0.165,0.28,0.385,0.49,0.595,0.7,0.8,0.91", 160: "0.048,0.165,0.28,0.385,0.49,0.595,0.7,0.8,0.91",
        192: "0.04,0.165,0.28,0.385,0.49,0.595,0.705,0.81,0.92", 224: "0.034,0.165,0.28,0.385,0.49,0.595,0.71,0.82,0.931"}
OTHER = {128: "0.05,0.14,0.24,0.34,0.44,0.54,0.64,0.74,0.84,0.92", 160: "0.044,0.15,0.255,0.365,0.47,0.58,0.69,0.8,0.92",
         192: "0.037,0.15,0.255,0.365,0.47,0.58,0.69,0.805,0.928", 224: "0.031,0.15,0.255,0.365,0.47,0.58,0.695,0.81,0.937"}


def solved(dirs, least=128):
    """D as written -> (M, state path) of the solved state on most harmonics, at least `least`, the latest among equals"""
    best = {}
    for d in dirs:
        if not os.path.exists(f"{d}/walk.jsonl"): continue
        with open(f"{d}/walk.jsonl") as f:
            for r in map(json.loads, f):
                if r["solution"] != 4 or not r["taken"] or r["tag"]: continue
                path = f"{d}/{r['log'][:-4]}.rts"
                if os.path.exists(path) and r["M"] >= max(least, best.get(r["D"], (0, ""))[0]): best[r["D"]] = r["M"], path
    return best


def predicted(kw, out, D, M, known):
    by = kw.get("by") or ("eps" if float(D) < 3.5 else "1/D")
    var = rt_low.VAR[by]
    near = sorted((d for d in known if float(d) != float(D) and float(d) >= float(kw.get("above", 3))), key=lambda d: abs(var(float(d)) - var(float(D))))[:int(kw.get("order", 6))]
    if len(near) < 3: raise SystemExit(f"{len(near)} solved states: too few to start from")
    os.makedirs(f"{out}/pred/M{M}", exist_ok=True)
    paths = []
    for d in sorted(near, key=float):
        p = f"{out}/pred/M{M}/{d}.rts"
        rt_low.regrid(kw, known[d][1], p, M, MAIN[M])
        paths.append(p)
    start = f"{out}/M{M}/start_{D}.rts"
    code, text, _ = rt_low.run([kw["exe"], "predict", start, *paths, f"--to={D}", f"--by={by}"], start[:-4] + ".predict.log", kw["threads"])
    if code: raise SystemExit(f"predict to D {D} fails: {text[-300:]}")
    print(f"D {D} M {M}: start through D {', '.join(sorted(near, key=float))} in {by}", flush=True)
    return start, dict(order=len(near), by=by)


def one(kind, kw, out, D):
    M, known = int(kw["M"]), solved(kw["old"].split(",") + [out])
    folder = f"{out}/{'nodes' if kind == 'nodes' else 'M'}{M}"
    os.makedirs(folder, exist_ok=True)
    os.makedirs(f"{out}/M{M}", exist_ok=True)
    nodes, extra, opts = OTHER[M] if kind == "nodes" else MAIN[M], {}, dict(kw)
    opts.update(noise=kw.get("noise", "1e-12,1e-16,1e-19"), full="1", iter=kw.get("iter", "16"))
    # the second setting must share neither order of the end series with any other solve of its point
    opts.update(dict(kc=5 * M // 2, ks=280, tau_c="1e-8") if kind == "nodes" else dict(kc=2 * M + 8, ks=240))
    if kind == "predict":
        start, extra = predicted(kw, out, D, M, known)
    else:
        src = kw.get("from") or known[D][1]
        start = f"{folder}/start_{D}.rts"
        rt_low.regrid(kw, src, start, M, nodes)
        extra = dict(source=os.path.relpath(src, out).replace("\\", "/"))
    rec = dict(solution=4, D=D, nodes=nodes, **extra, **rt_low.newton(opts, start, f"{folder}/{D}.rts", M, tag="nodes" if kind == "nodes" else ""))
    rec["log"] = rec["log"].replace("\\", "/")
    miss = float(rec["Delta"]) - float(rec["start"]) if "Delta" in rec else None
    good = miss is not None and abs(miss) < 1e-3 * float(rec["Delta"])
    rt_low.note(out, dict(rec, miss=miss, taken=good))
    if not good:
        print(f"D {D} {kind} M {M}: not taken, " + ("no solve" if miss is None else f"{miss:.1e} from the start") + f"  {rec['seconds']:.0f} s", flush=True)
        return 1
    print(f"D {D} {kind} M {M}: Delta {rec['Delta'][:16]}  from the start {miss:+.1e}  rows {rec['rows']:.0e}  constraint {rec['constraint']:.1e}  top {rec['top']:.1e}  ends {rec['ends']:.0e}  {rec['seconds']:.0f} s", flush=True)
    return 0


def main():
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if len(args) < 3 or args[0] not in ("predict", "raise", "nodes") or not {"M", "old", "exe"} <= set(kw): sys.exit(__doc__)
    out = os.path.abspath(args[1]).replace("\\", "/")
    kw.update(out=out, exe=os.path.abspath(kw["exe"]), threads=int(kw.get("threads", 6)), old=",".join(os.path.abspath(d).replace("\\", "/") for d in kw["old"].split(",")))
    for d in kw["old"].split(","):
        if not os.path.exists(f"{d}/walk.jsonl"): raise SystemExit(f"--old: {d} has no walk.jsonl")
    os.makedirs(out, exist_ok=True)
    for D in args[2:]:
        if one(args[0], kw, out, D): return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
