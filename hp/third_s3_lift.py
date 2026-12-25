#!/usr/bin/env python3
"""A walk's state of the third echoing solution (#1326) solved on a finer grid with more free harmonics: its last node moved to
--node (third_s3.renode_last), then ladder_reduce.py with --approach=held at the state's own D, and third_s3's
double-double Jacobian in place of ladder_solve's quad columns (below D 20 the residual's quad-double decides the root).

    python3 third_s3_lift.py STATE.npz OUTDIR [--M=48 --kf=17,21 --node=0.8 --ks=704 --kc=400 --threads=3 --D=...]
        [--allow_unraw]

OUTDIR gets D<D>.npz and ladder_reduce's records (D<D>.npz.jsonl and, for the earlier stages, D<D>_h<kf>.npz.jsonl).
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.update(HP_EXACT_RECIP="1", HP_EXACT_DMAT="1", HP_HORIZON_RELAXED="1")
import ladder_reduce  # noqa: E402
import ladder_solve  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402
from third_s3 import Lean, renode_last  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("outdir")
    ap.add_argument("--M", type=int, default=48)
    ap.add_argument("--kf", default="17,21")
    ap.add_argument("--node", type=float, default=0.8)
    ap.add_argument("--ks", type=int, default=704)
    ap.add_argument("--kc", type=int, default=400)
    ap.add_argument("--threads", type=int, default=3)
    ap.add_argument("--D", default="")
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    z8, meta = load_o(a.state)
    D = a.D or meta["D_str"]
    D = D.rstrip("0").rstrip(".") if "." in D else D
    require_raw(os.path.join(a.outdir, "x"), allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    start = os.path.join(a.outdir, f"start_D{D}.npz")
    z8, meta = renode_last(z8, dict(meta, kc=a.kc, ks=a.ks), a.node, a.threads)
    save_o(start, z8, dict(meta, solved=False, source="third_s3_lift.py"))
    ladder_solve.System.jacobian, ladder_solve.System.hq = Lean.jacobian, 0
    argv = [start, os.path.join(a.outdir, f"D{D}.npz"), f"--D={D}", f"--M={a.M}", f"--kf={a.kf}", "--approach=held", f"--ks={a.ks}",
            f"--kc={a.kc}", f"--threads={a.threads}"]
    return ladder_reduce.main(argv)


if __name__ == "__main__":
    sys.exit(main())
