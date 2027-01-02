#!/usr/bin/env python3
"""wall_probe.py [--n=2,3,4] [--cmin=-1.5] [--self] [--mutate=shift] OUTDIR FLOWBIN TARGET_D STATE... -- KEYS (#1326)

Predicts a start at TARGET_D from the last N of the STATE files (N = 2 to 5; a start of one state stays at its own D),
runs `solve KEYS it=1` on it and prints one row per N: N, the states' D, the iteration-0 residual with its points and
series parts, and the size of the first correction. The start residual is what the walk's Newton solve begins from.
--self checks the method: the target is the D of the last state, which must come back at a residual under 1e-3 (the
resampling of predict leaves 5e-5 at D 19.76). --cmin is the predict's cmin. --mutate=shift moves the target by 1e-3, so
that --self must exit 1.
"""
import os
import re
import subprocess
import sys

KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--") and a != "--")
ARGS = [a for a in sys.argv[1:] if a == "--" or not a.startswith("--")]
IT = re.compile(r"\s+it 0 residual (\S+) \(points (\S+) series (\S+)\) -> (\S+) step (\S+) of (\S+) dh")


def dof(path):
    return float(open(path).read().split("\n")[1].split()[0]) + 2


def probe(out, binary, d, states, keys, tag):
    pre, dst = f"{out}/{tag}.pre", f"{out}/{tag}.txt"
    cmd = [binary, "predict", pre] + states + [f"d={d!r}", "cmin=" + KW.get("cmin", "-1.5")]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode:
        return None, p.stderr.strip().split("\n")[-1]
    if abs(dof(pre) - d) > 1e-9:
        return None, f"the start is at D {dof(pre):g}, not the target (one state cannot move D)"
    s = subprocess.run([binary, "solve", pre, dst, "it=1"] + keys, capture_output=True, text=True)
    m = next((m for m in map(IT.match, s.stdout.split("\n")) if m), None)
    return (tuple(map(float, m.groups())) if m else None), ""


def main():
    out, binary, d = ARGS[0], ARGS[1], float(ARGS[2])
    i = ARGS.index("--")
    states, keys = sorted(ARGS[3:i], key=dof), ARGS[i + 1:]
    os.makedirs(out, exist_ok=True)
    if "self" in KW:
        own = dof(states[-1])
        r, why = probe(out, binary, own + (1e-3 if KW.get("mutate") == "shift" else 0), states[-3:], keys, "self")
        ok = r is not None and r[0] < 1e-3
        print(f"self: target {own}, start residual {r[0] if r else why}", "PASS" if ok else "FAIL")
        return ok
    print("n,states,R0,R0_points,R0_series,first_correction")
    for n in map(int, KW.get("n", "2,3,4").split(",")):
        use = states[-n:]
        r, why = probe(out, binary, d, use, keys, f"n{n}")
        ds = " ".join(f"{dof(s):g}" for s in use)
        print(f"{n},{ds}," + (f"{r[0]:.2e},{r[1]:.1e},{r[2]:.1e},{r[5]:.2e}" if r else f",,,{why}"), flush=True)
    return True


sys.exit(not main())
