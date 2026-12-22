#!/usr/bin/env python3
"""All flows of a stored lemma 6b1(M) covering with capd_flow: the ray in one process, each row's arc from the ray's
saved set as soon as it exists, and the comparison with the stored enclosures at the end.

    python3 run_cover.py <ray.json> <rows dir> <outdir> [--procs=N] [--rows=0-21] [--prec=128] [--order=N] [--tol=x]
                         [--num=mp|double] [--mutate=...]

<rows dir> holds the stored row_JJ_inputs.json. A leg or row whose log ends in DONE is not run again, so the same
command resumes a stopped run (a ray leg is resumed from the last saved set). Writes ray<jj>.log, row<jj>.log, the sets
and compare_<jj>.json; exit 0 if every comparison passes.
"""
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flow_io as F  # noqa: E402

BIN = os.environ.get("CAPD_FLOW", os.path.join(HERE, "build", "capd_flow"))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in sys.argv[1:] if a.startswith("--"))}
    if len(args) != 3:
        print(__doc__)
        return 2
    ray, rowdir, out = args
    d = F.load(ray)
    M, rho = d["M"], d["rho"]
    a, _, b = opt.get("rows", f"0-{len(rho) - 1}").partition("-")
    rows = range(int(a), int(b or a) + 1)
    flags = [f"--{k}={opt.get(k, v)}" for k, v in (("num", "mp"), ("prec", "128"), ("order", "24"), ("tol", "1e-20"))]
    flags += [f"--mutate={opt['mutate']}"] if "mutate" in opt else []
    os.makedirs(out, exist_ok=True)

    def at(name):
        return os.path.join(out, name)

    def done(log):
        if not os.path.exists(log):
            return False
        with open(log) as fh:
            return any(ln.startswith("DONE") for ln in fh)

    def flow(start, path, name, prefix):
        log = at(f"{name}.log")
        if done(log):
            return True
        t = time.time()
        with open(log, "w") as fh:
            rc = subprocess.run([BIN, str(M), "c0", start, path, *flags, f"--save={at(prefix)}"], stdout=fh).returncode
        now = time.strftime("%Y-%m-%d %H:%M", time.gmtime())
        print(f"{now} {name}: exit {rc}, {time.time() - t:.0f} s", flush=True)
        return rc == 0

    F.start6b1(ray, at("start.txt"), {})

    def start_of(j):
        return at("start.txt") if j == 0 else at(f"set_ray{j}.set")

    def row(j):
        name, inputs = f"row{j:02d}", os.path.join(rowdir, f"row_{j:02d}_inputs.json")
        F.path6b1(ray, inputs, at(f"{name}.txt"), {"from": str(j)})
        if not flow(start_of(j), at(f"{name}.txt"), name, "set"):
            return False
        logs = [at(f"{name}.log")] + ([at(f"ray{j:02d}.log")] if j else [])
        return F.compare_b1(ray, inputs, logs, {"json": at(f"compare_{j:02d}.json"),
                                                "expect": "miss" if "mutate" in opt else "overlap"}) == 0
    ok, jobs = True, []
    with ThreadPoolExecutor(int(opt.get("procs", "2")) - 1) as pool:
        if 0 in rows:
            jobs.append(pool.submit(row, 0))
        for j in range(1, max(rows) + 1):
            F.path6b1(ray, "-", at(f"ray{j:02d}.txt"), {"from": str(j - 1), "rayonly": str(j)})
            if not flow(start_of(j - 1), at(f"ray{j:02d}.txt"), f"ray{j:02d}", "set"):
                ok = False
                break
            if j in rows:
                jobs.append(pool.submit(row, j))
        ok = all([job.result() for job in jobs]) and ok
    print(f"COVERING FLOWS: rows {rows[0]} to {rows[-1]}: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
