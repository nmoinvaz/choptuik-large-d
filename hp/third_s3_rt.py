#!/usr/bin/env python3
"""The third echoing solution (#1326) in the Reiterer-Trubowitz form, from a solved form-S state (third_s3.py) or an RT state.

    python3 third_s3_rt.py OUTDIR --rtshoot=PATH --state=S.npz|S.rts [--M=64 --threads=2 --args="--cut=1e-14 --weak=200"
        --name=NAME --mutate=none|coef] [--allow_unraw]

A form-S state is written as form A (a slaved in float64), mapped by solver/rt/rt_shoot_map.py to --M points of t, with the
end nodes placed as rtshoot places them, and solved by `rtshoot newton` with --args. An RT state is solved as it is, on the
M it has, or regridded to --M first. The light cone's series tail and the constraint come from rtshoot's own line.

One record per solve in OUTDIR/rt.jsonl (D, M, Delta, solved, constraint, the tails, seconds, left out), the states in
OUTDIR/<NAME>.rts and the log in OUTDIR/<NAME>.log. --mutate=coef passes rtshoot's --mutate=coef (a wrong coefficient of
the equations), which must move Delta.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

from raw_out import FLAG, HELP, require_raw  # noqa: E402

MAP = os.path.join(HERE, "..", "solver", "rt", "rt_shoot_map.py")
NODES = [0.1 * i for i in range(1, 9)]


def placed(M, mu):
    """main.rs's `placed`: the end nodes where the end series' growth is small enough"""
    a, b = NODES[0], NODES[-1]
    growth = max(0.5 * M * a / mu, 0.5 * M * 0.5 * (1 - b) / mu)
    if growth <= 18.0:
        return NODES
    h = 15.0 * mu / (0.5 * M)
    first, last = min(a, h), max(b, 1 - 2 * h)
    if max(y - x for x, y in zip(NODES, NODES[1:])) * (last - first) / (b - a) <= 0.15:
        return [first + (x - a) * (last - first) / (b - a) for x in NODES]
    k = int(np.ceil((last - first) / 0.15))
    return [last if i == k else first + (last - first) * i / k for i in range(k + 1)]


def form_a(path, out):
    from form_s import s_to_a
    from octo_corrector import load_o
    z8, meta = load_o(path)
    M, K = int(meta["M"]), len(meta["nodes"])
    z = sum(np.asarray(q) for q in z8[::-1])
    a = s_to_a(z, float(meta["D_str"]), M, K, meta["nodes"])
    m = {k: meta[k] for k in ("M", "nodes", "kc", "ks", "D", "D_str", "kt") if k in meta}
    np.savez(out, zh=a, zl=np.zeros_like(a), meta=json.dumps(m))


def run(cmd, log, env):
    with open(log, "a") as f:
        f.write("$ " + " ".join(cmd) + "\n")
        f.flush()
        return subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=env).returncode


def mapped(a, name, D_str):
    """the state in the RT form at a.M; its path"""
    out, log = os.path.join(a.outdir, name + ".start.rts"), os.path.join(a.outdir, name + ".log")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    npz = os.path.join(a.outdir, name + ".A.npz")
    form_a(a.state, npz)
    probe = os.path.join(a.outdir, name + ".probe.rts")
    rc = run([sys.executable, MAP, npz, probe, f"--M={a.M}"], log, env)
    text = open(log).read()
    mu = float(re.findall(r"mu ([0-9.]+)", text)[-1])
    nodes = placed(a.M, mu)
    rc = run([sys.executable, MAP, npz, out, f"--M={a.M}", "--nodes=" + ",".join(f"{x:.17g}" for x in nodes)], log, env)
    if rc:
        raise SystemExit(f"the map failed, exit {rc}: see {log}")
    os.remove(probe)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--rtshoot", required=True)
    ap.add_argument("--state", required=True)
    ap.add_argument("--M", type=int, default=0)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--args", default="")
    ap.add_argument("--name", default="")
    ap.add_argument("--mutate", default="none", choices=["none", "coef"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    log_j = os.path.join(a.outdir, "rt.jsonl")
    require_raw(log_j, allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    name = a.name or os.path.splitext(os.path.basename(a.state))[0]
    log = os.path.join(a.outdir, name + ".log")
    t0 = time.time()
    env = dict(os.environ, RAYON_NUM_THREADS=str(a.threads))
    if a.state.endswith(".npz"):
        from octo_corrector import load_o
        start = mapped(a, name, load_o(a.state)[1]["D_str"])
    else:
        start = a.state
        have = int(re.search(r"^M (\d+)", open(a.state).read(), re.M).group(1))
        if a.M and a.M != have:
            start = os.path.join(a.outdir, name + ".start.rts")
            if run([a.rtshoot, "regrid", a.state, start, f"--M={a.M}"], log, env):
                raise SystemExit(f"regrid failed: see {log}")
    out = os.path.join(a.outdir, name + ".rts")
    extra = a.args.split() + (["--mutate=coef"] if a.mutate == "coef" else [])
    rc = run([a.rtshoot, "newton", start, out, *extra], log, env)
    text = open(log).read()
    end = re.findall(r"^(SOLVED|NOT SOLVED)(.*?) (D|eps) (\S+) Delta (\S+) M (\d+); constraint (\S+), top quarter of harmonics (\S+), "
                     r"series ends: centre (\S+), light cone (\S+);", text, re.M)
    if not end:
        raise SystemExit(f"rtshoot gave no result, exit {rc}: see {log}")
    s, left, _, D, Delta, M, con, top, centre, cone = end[-1]
    row = dict(D=D, M=int(M), Delta=Delta, solved=s == "SOLVED", constraint=float(con.rstrip(",")), top=float(top.rstrip(",")),
               centre=float(centre.rstrip(",")), cone=float(cone.rstrip(";")), left=left.strip(), state=name + ".rts",
               start=os.path.basename(a.state), args=a.args, mutate=a.mutate, seconds=round(time.time() - t0),
               utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
    with open(log_j, "a") as f:
        f.write(json.dumps(row) + "\n")
    print(json.dumps(row), flush=True)
    return 0 if row["solved"] else 1


if __name__ == "__main__":
    sys.exit(main())
