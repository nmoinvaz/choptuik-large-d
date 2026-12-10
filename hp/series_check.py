#!/usr/bin/env python3
"""anm_run.coefficients on multisolver (engine "rust": Solver.branch_series, anm::series_with) against its Python loop
(engine "py"), bit for bit, on a stored converged state.

    cd hp && python3 series_check.py [--states=a.npz] [--N=8] [--cases=plain,norefine,held,given] [--threads=4]
                                     [--mutate=kappa]

The check is bits: both form order k's right-hand side from the same jet call (Solver.residual_jet on z_0..z_(k-1),
nout k + 1), solve with the same stored LU (Solver.newton at the state) and refine by the same exact products J v
(Solver.jvp, cut off) and double-double sums (multidouble's, in Rust and in its Python package), so every z_k's hi and
lo parts must be equal. A case passes when they are, for k = 1..N. The refine records differ by design (the Python loop
keeps every refinement's absolute residual, anm::Branch the last one relative to the right-hand side) and are printed,
not compared.
Cases (a state stored without its plan is planned from itself, Solver.plan(z, 1e-32, 0.05)):
  plain     refine 1 (anm_run's default)
  norefine  refine 0
  held      refine 1 with a held field on the 40 rows before Delta's: order k's field is (0.01 k) z_0 there, hi and
            lo, added to the right-hand side
  given     refine 1 with z_1 given (anm_run's fix1 path; anm::series_given on the rust side): 1.25 times the z_1 that
            the Python loop solves, hi and lo, so that the orders from 2 on follow a z_1 that is not the solve's
The two engines share the Solver (jet, LU, products); the order loop, the right-hand sides, the solves' bookkeeping
and the refinement are each their own. Control (--mutate=kappa, must make the check fail): the rust engine's jets run
with model::JET_MUT_KAPPA (kappa's n frozen in the horizon block), so every order's right-hand side differs there.
"""
import argparse
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from anm_run import coefficients  # noqa: E402
from hpkernel import driver as drv  # noqa: E402

STATES = "data/lowD_states/lowD_D4.0000_M48.npz"
CASES = ("plain", "norefine", "held", "given")
JET_MUT_KAPPA = 22


def solver(meta, zh, zl, threads):
    s = drv.make_solver(meta["D"], meta["M"], nodes=list(meta["nodes"]), kt=meta["kt"], kc=meta["kc"], ks=meta["ks"],
                        segs=meta.get("segs"), threads=threads, kfreeze=meta.get("kfreeze"))
    if not meta.get("segs"):
        s.set_segs(s.plan(zh, zl, 1e-32, 0.05))
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--states", default=STATES)
    ap.add_argument("--N", type=int, default=8)
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mutate", default="", choices=["", "kappa"])
    a = ap.parse_args()
    bad = 0
    for path in a.states.split(","):
        zh, zl, meta = drv.load(path)
        s = solver(meta, zh, zl, a.threads)
        if not hasattr(s, "branch_series"):
            sys.exit("series_check: this hpkernel has no Solver.branch_series")
        s.newton(zh, zl)
        for name in a.cases.split(","):
            if name not in CASES:
                sys.exit(f"series_check: no case {name!r}")
            refine = 0 if name == "norefine" else 1
            held = None
            if name == "held":
                rows = slice(len(zh) - 41, len(zh) - 1)
                held = (lambda k: (0.01 * k * zh[rows], 0.01 * k * zl[rows]), rows)
            z1 = None
            if name == "given":
                one = coefficients(s, zh, zl, 1, refine_it=1, engine="py")
                z1 = (1.25 * one[0][1], 1.25 * one[1][1])
            t0 = time.time()
            py = coefficients(s, zh, zl, a.N, held=held, refine_it=refine, z1=z1, engine="py")
            t1 = time.time()
            rs = coefficients(s, zh, zl, a.N, held=held, refine_it=refine, z1=z1, engine="rust",
                              mutate=JET_MUT_KAPPA if a.mutate == "kappa" else 0)
            t2 = time.time()
            diff = []
            for k in range(1, a.N + 1):
                n_h = int(np.sum(py[0][k].view(np.uint64) != rs[0][k].view(np.uint64)))
                n_l = int(np.sum(py[1][k].view(np.uint64) != rs[1][k].view(np.uint64)))
                if n_h or n_l:
                    diff.append(f"z_{k}: {n_h} hi and {n_l} lo words of {len(zh)} differ, max |difference| "
                                f"{float(np.abs((py[0][k] - rs[0][k]) + (py[1][k] - rs[1][k])).max()):.1e}")
            verdict = "bit for bit" if not diff else "DIFFERS"
            print(f"{path.split('/')[-1]} {name:8s}: N {a.N}, |z_N| {py[2][-1]:.3e}, refine py {py[3][-1]} rust "
                  f"{rs[3][-1]}: {verdict}  (py {t1 - t0:.0f} s, rust {t2 - t1:.0f} s)", flush=True)
            for x in diff[:8]:
                print("    " + x)
            bad += bool(diff)
    if bad:
        print(f"FAIL: {bad} case(s) differ" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: every case bit for bit" + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
