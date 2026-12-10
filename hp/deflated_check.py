#!/usr/bin/env python3
"""deflated_newton on multisolver (engine "rust": each phase's steps on Solver.newton_loop with the phase's directions
as its basis) against its Python loop (engine "py"): both from the same starts on a stored state, to the same end.

    cd hp && python3 deflated_check.py [--states=a.npz] [--cases=all,junk,far] [--threads=4] [--mutate=delta]

The check is sized, not bit for bit: multisolver removes the phase's directions from the double-double correction
(subspace::Deflated, Gram-Schmidt in double-double), and the Python loop from the correction rounded to f64, so the
steps differ in their last bits and the two runs part by the solve's tolerance. A case passes when:
  - both runs end the same way: converged (a record with accepted True and no failure), or the same failure;
  - both visit the same phases in the same order;
  - the final Deltas differ by at most twice the larger |dDelta_est| of the two last records (the linearised Delta
    correction at the end, the error the run leaves in Delta) plus 1e-28 |Delta|.
Cases on each state (a state stored without its plan is planned from itself, Solver.plan(z, 1e-32, 0.05)), w = 24,
tol 1e-27:
  all   Delta moved by 1e-6: phase 'all', then 'full' if it stalls
  junk  the same start with junk_only (phases 'all' and 'sel', delta_max 1e-9, delta_tol 1e-14)
  far   Delta moved by 1e-3: phase 'all', then 'full'
The two engines share the solver (residual, Jacobian, LU), newton_step and the weak subspaces; the damped steps, the
removal of the directions and the line search are each engine's own. Control (--mutate=delta, must make the check
fail; run it on junk): the rust engine's bases also hold Delta's direction, so its steps never move Delta and its
junk phase cannot accept.
"""
import argparse
import sys
import time

import numpy as np

from hpkernel import driver as drv

STATES = "data/lowD_states/lowD_D4.0000_M48.npz"
CASES = {"all": (1e-6, False), "junk": (1e-6, True), "far": (1e-3, False)}
TOL, W = 1e-27, 24


def solver(meta, zh, zl, threads):
    s = drv.make_solver(meta["D"], meta["M"], nodes=list(meta["nodes"]), kt=meta["kt"], kc=meta["kc"], ks=meta["ks"],
                        segs=meta.get("segs"), threads=threads, kfreeze=meta.get("kfreeze"))
    if not meta.get("segs"):
        s.set_segs(s.plan(zh, zl, 1e-32, 0.05))
    return s


def run(meta, z, threads, start, junk, engine, mutate):
    s = solver(meta, *z, threads)
    try:
        zh, zl, h = drv.deflated_newton(s, np.array(start[0]), np.array(start[1]), tol=TOL, it_max=20, w=W,
                                        verbose=False, junk_only=junk, engine=engine,
                                        _mutate=mutate if engine == "rust" else None)
    except (ValueError, RuntimeError) as e:
        return f"{type(e).__name__}: {e}"
    return np.asarray(zh), np.asarray(zl), h


def end_of(h):
    """converged, accepted (junk frozen), a failure's kind, or steps (the iterations ran out)"""
    if not h:
        return "no record"
    last = h[-1]
    if last.get("failed"):
        return f"failed {last['failed']}"
    if "accepted" in last and "lam" not in last:
        if not last["accepted"]:
            return "not accepted"
        # a junk phase accepted at its stall ends above tol
        return "converged" if last["F"] < TOL else "accepted"
    return "steps"


def phases(h):
    out = []
    for r in h:
        if r.get("mode") and (not out or out[-1] != r["mode"]):
            out.append(r["mode"])
    return out


def compare(a, b):
    if isinstance(a, str) or isinstance(b, str):
        return ([] if a == b else [f"outcome: {str(a)[:100]!r} against {str(b)[:100]!r}"]), ""
    out = []
    ends = [end_of(x[2]) for x in (a, b)]
    if ends[0] != ends[1]:
        out.append(f"end: {ends[0]} against {ends[1]}")
    ph = [phases(x[2]) for x in (a, b)]
    if ph[0] != ph[1]:
        out.append(f"phases: {ph[0]} against {ph[1]}")
    D = [float(x[0][-1]) + float(x[1][-1]) for x in (a, b)]
    est = [abs(x[2][-1].get("dDelta_est") or 0.0) for x in (a, b) if x[2]]
    bound = 2 * max(est or [0.0]) + 1e-28 * abs(D[0])
    if not abs(D[0] - D[1]) <= bound:
        out.append(f"Delta: {D[0]!r} against {D[1]!r}, {D[0] - D[1]:+.2e} above the bound {bound:.2e}")
    steps = [sum(1 for r in x[2] if "lam" in r) for x in (a, b)]
    line = (f"steps {steps[0]}/{steps[1]}, phases {'>'.join(ph[0])}/{'>'.join(ph[1])}, end {ends[0]}/{ends[1]}, "
            f"dDelta {D[0] - D[1]:+.1e} (bound {bound:.1e})")
    return out, line


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--states", default=STATES)
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mutate", default="", choices=["", "delta"])
    a = ap.parse_args()
    s0 = drv.make_solver(4.0, 8, threads=1)
    if "basis=" not in (getattr(s0.newton_loop, "__text_signature__", None) or ""):
        sys.exit("deflated_check: this hpkernel's newton_loop takes no basis")
    bad = 0
    for path in a.states.split(","):
        zh, zl, meta = drv.load(path)
        for name in a.cases.split(","):
            if name not in CASES:
                sys.exit(f"deflated_check: no case {name!r}")
            dD, junk = CASES[name]
            d = zh.copy()
            d[-1] += dD
            t0 = time.time()
            py = run(meta, (zh, zl), a.threads, (d, zl), junk, "py", None)
            t1 = time.time()
            rs = run(meta, (zh, zl), a.threads, (d, zl), junk, "rust", a.mutate or None)
            t2 = time.time()
            diff, line = compare(py, rs)
            print(f"{path.split('/')[-1]} {name:4s}: {line}: {'within the bound' if not diff else 'DIFFERS'}  "
                  f"(py {t1 - t0:.0f} s, rust {t2 - t1:.0f} s)", flush=True)
            for x in diff:
                print("    " + x)
            bad += bool(diff)
    if bad:
        print(f"FAIL: {bad} case(s) differ" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: every case within its bound" + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
