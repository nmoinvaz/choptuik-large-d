"""Map an hp profile onto an RT grid and store the state (issue #373).

    python3 solver/rt/rt_map_dump.py OUT.npz PROF.npz NtxN [--log LOG.jsonl] [--allow_unraw]
    python3 solver/rt/rt_map_dump.py --compare A.npz B.npz      (max |dz| and the F of each; prints one line)

gg_to_rt.GGMap solves a dense least-squares system (2112 x 2080 at M 32, Ng 64) and an LU system whose rounding
depends on the BLAS kernel and thread count. At D 20.0437 the mapped state moves by 5e-8 between builds of the same
code and profile, its RT residual by a factor of 5 and sigma_min of its Jacobian by a factor of 50. The stored file
makes every later number a function of the file: keys D, Nt, N, z (rt_run.py's), F (max |residual|), shift (the t
origin of the phase row) and blas (the environment that made it). Writes the same record to LOG.jsonl if given.
"""
import os
import sys
import json
import argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
sys.path.insert(0, os.path.join(HERE, ".."))


def blas_env():
    keys = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_CORETYPE")
    return {k: os.environ.get(k, "default") for k in keys} | {"numpy": np.__version__}


def dump(out, prof, grid):
    from rt_model import RT
    from gg_to_rt import GGMap
    g = GGMap(prof, verbose=False)
    rt = RT(g.D, *grid)
    z, err, s = g.to_rt_phased(rt)
    F = float(np.abs(rt.residual(z)[0]).max())
    env = blas_env()
    np.savez(out, D=g.D, Nt=rt.Nt, N=rt.N, z=z, F=F, shift=s, map_err=err, blas=json.dumps(env), profile=prof)
    return dict(out=os.path.basename(out), profile=os.path.basename(prof), D=g.D, grid=list(grid), F=F, shift=s,
                map_err=float(err), blas=env)


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        a, b = (np.load(f) for f in sys.argv[2:4])
        print(f"max|dz| {float(np.abs(a['z'] - b['z']).max()):.3e} F {float(a['F']):.4e} {float(b['F']):.4e}")
        sys.exit(0)
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("profile")
    ap.add_argument("grid")
    ap.add_argument("--log")
    ap.add_argument("--allow_unraw", action="store_true")
    a = ap.parse_args()
    from raw_out import require_raw
    require_raw(a.out, allow=a.allow_unraw)
    rec = dump(a.out, a.profile, tuple(int(v) for v in a.grid.split("x")))
    print(json.dumps(rec))
    if a.log:
        with open(a.log, "a") as f:
            f.write(json.dumps(rec) + "\n")
