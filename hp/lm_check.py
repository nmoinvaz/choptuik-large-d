#!/usr/bin/env python3
"""lm_solve's Levenberg-Marquardt steps on multisolver (engine "rust", Solver.lm_loop) and its Python loop (engine
"py"), each from the same starts on a stored state, judged against the state's own root.

    cd hp && python3 lm_check.py [--states=a.npz] [--cases=delta,far] [--threads=4] [--mutate=jac|state]

The check is sized, not bit for bit: the Python loop tries every mu of its list at each step and keeps the step with the
smallest |F|_2, and multisolver's method adapts a single mu by the gain ratio (Nielsen's rule), from driver.LM_TAU, so
their LM steps differ by design. Both hand over to the same newton_solve once max |F| (rust) or |F|_2 (py) falls below
newton_after. The reference is the root: newton_solve (engine "py") from the stored state on the case's solver, to tol.
An engine reaches the root when:
  - its LM phase hands over (records with lm, then Newton's) and its run ends converged to tol;
  - its final Delta is within twice the larger of its own last |dz| and the root's (each Newton run's error along the
    weak directions is about its last step) of the root's Delta, or 1e-28 |Delta| where that is larger.
A case passes when the rust engine reaches the root, the Python engine reaches it too unless the case lists a known
defect of the Python loop (then its result is printed with the defect, and is not a criterion), and Solver.lm_loop run
alone from the start returns a state whose max |F| (of Solver.residual's hi parts) is the last max |F| it reports, bit
for bit (the binding returns the state it measured).
The cases on each state (a state stored without its plan is planned from itself, Solver.plan(z, 1e-32, 0.05)):
  delta  Delta moved by 1e-6 from the stored solution
  far    Delta moved by 1e-2; known defect: from step 4 the Python loop takes mu 1e-2 every step and |F|_2 falls only
         from 4.9e-8 to 3.3e-8 in 40 steps, so it never hands over (raw I1239-mac/pr4/far_diag.log)
The two engines share the solver (residual, Jacobian, LU) and the handover's Newton loop; the LM iterations, their
damping and their stop rules are each engine's own. Controls (--mutate, each must make the check fail): jac runs the
rust engine with lm_loop's mutate 1, the Jacobian's Delta column zeroed, so that its LM steps never move Delta and it
cannot reach the handover; state moves the Delta of lm_loop's returned state by one ulp before its residual is measured.
"""
import argparse
import sys
import time

import numpy as np

from hpkernel import driver as drv

STATES = "data/lowD_states/lowD_D4.0000_M48.npz"
CASES = {"delta": 1e-6, "far": 1e-2}
# known defects of the Python loop, by case: its result there is printed, not judged
PY_DEFECT = {"far": "Python LM stalls (mu 1e-2 every step from step 4, |F|_2 4.9e-8 -> 3.3e-8 in 40 steps)"}
TOL, NEWTON_AFTER = 1e-27, 1e-22


def solver(meta, zh, zl, threads):
    """the state's solver, on its stored plan or on one planned from the state"""
    s = drv.make_solver(meta["D"], meta["M"], nodes=list(meta["nodes"]), kt=meta["kt"], kc=meta["kc"], ks=meta["ks"],
                        segs=meta.get("segs"), threads=threads, kfreeze=meta.get("kfreeze"))
    if not meta.get("segs"):
        s.set_segs(s.plan(zh, zl, 1e-32, 0.05))
    return s


def run(meta, plan_z, threads, start, engine, mutate):
    """one engine of lm_solve from start: (zh, zl, records) or the error it raised"""
    s = solver(meta, *plan_z, threads)
    try:
        zh, zl, h = drv.lm_solve(s, np.array(start[0]), np.array(start[1]), tol=TOL, it_max=20, verbose=False,
                                 newton_after=NEWTON_AFTER, engine=engine, mutate=mutate)
    except (ValueError, RuntimeError) as e:
        return f"{type(e).__name__}: {e}"
    return np.asarray(zh), np.asarray(zl), h


def end_of(h):
    """how a run ended: converged, a failure's name, or lm (no handover)"""
    if not h:
        return "no record"
    last = h[-1]
    if last.get("failed"):
        return last["failed"]
    if last.get("lm"):
        return "lm"
    return "converged" if "lam" not in last and last["F"] < TOL else "steps"


def root(meta, plan_z, threads):
    """the reference: newton_solve's Python loop from the stored state on the case's solver, (Delta, last |dz|)"""
    s = solver(meta, *plan_z, threads)
    zh, zl, h = drv.newton_solve(s, np.array(plan_z[0]), np.array(plan_z[1]), tol=TOL, it_max=8, verbose=False,
                                 engine="py")
    if end_of(h) != "converged":
        sys.exit(f"lm_check: no root from the stored state (newton_solve ended {end_of(h)})")
    return float(zh[-1]) + float(zl[-1]), h[-1].get("dz", 0.0)


def judge(name, x, ref):
    """the ways run x misses the root ref = (Delta, last |dz|), none when it reaches it, and a line"""
    if isinstance(x, str):
        return [f"{name}: {x[:120]}"], f"{name} raised"
    out = []
    end = end_of(x[2])
    k = sum(1 for r in x[2] if r.get("lm"))
    m = sum(1 for r in x[2] if not r.get("lm"))
    if not (k and m):
        out.append(f"{name}: no handover ({k} LM records, {m} Newton records)")
    if end != "converged":
        out.append(f"{name}: ended {end}, not converged")
    D = float(x[0][-1]) + float(x[1][-1])
    bound = max(2 * max(x[2][-1].get("dz", 0.0) if x[2] else 0.0, ref[1]), 1e-28 * abs(ref[0]))
    if not abs(D - ref[0]) <= bound:
        out.append(f"{name}: Delta {D!r} against the root's {ref[0]!r}, {D - ref[0]:+.2e} above the bound {bound:.2e}")
    return out, f"{name} LM {k}, Newton {m}, end {end}, Delta - root {D - ref[0]:+.1e} (bound {bound:.1e})"


def report_check(meta, plan_z, threads, start, mutate):
    """lm_loop alone from start to newton_after: the differences between the max |F| it reports last and that of the
    state it returns (none: the same bits), and a line"""
    s = solver(meta, *plan_z, threads)
    zh, zl, conv, fn, mus, nfac = s.lm_loop(np.array(start[0]), np.array(start[1]), NEWTON_AFTER, 20,
                                            tau=drv.LM_TAU)
    zh = np.array(zh)
    if mutate == "state":
        zh[-1] = np.nextafter(zh[-1], np.inf)
    Fh, _ = s.residual(zh, np.asarray(zl))
    # multisolver's max |F| is that of the residual's hi parts
    got = float(np.abs(np.asarray(Fh)).max())
    line = f"lm_loop alone: {len(mus)} steps, {nfac} factorizations, converged {conv}, last max |F| {fn[-1]:.3e}"
    if np.float64(got).view(np.uint64) != np.float64(fn[-1]).view(np.uint64):
        return [f"lm_loop reports max |F| {fn[-1]!r}, its state has {got!r}"], line
    return [], line


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--states", default=STATES)
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mutate", default="", choices=["", "jac", "state"])
    a = ap.parse_args()
    s0 = drv.make_solver(4.0, 8, threads=1)
    if not hasattr(s0, "lm_loop"):
        sys.exit("lm_check: this hpkernel has no Solver.lm_loop")
    bad = 0
    for path in a.states.split(","):
        zh, zl, meta = drv.load(path)
        for name in a.cases.split(","):
            if name not in CASES:
                sys.exit(f"lm_check: no case {name!r}")
            d = zh.copy()
            d[-1] += CASES[name]
            ref = root(meta, (zh, zl), a.threads)
            t0 = time.time()
            py = run(meta, (zh, zl), a.threads, (d, zl), "py", 0)
            t1 = time.time()
            rs = run(meta, (zh, zl), a.threads, (d, zl), "rust", 1 if a.mutate == "jac" else 0)
            t2 = time.time()
            diff, rsline = judge("rust", rs, ref)
            pdiff, pyline = judge("py", py, ref)
            note = []
            if name in PY_DEFECT:
                note = [f"reference's known defect: {PY_DEFECT[name]}; py " + ("misses the root as expected: " +
                        "; ".join(pdiff) if pdiff else "reached the root this time")]
            else:
                diff += pdiff
            rdiff, rline = report_check(meta, (zh, zl), a.threads, (d, zl), a.mutate)
            diff += rdiff
            print(f"{path.split('/')[-1]} {name:5s}: root Delta {ref[0]!r}; {rsline}; {pyline}; {rline}; "
                  f"{'reaches the root' if not diff else 'DIFFERS'}  (py {t1 - t0:.0f} s, rust {t2 - t1:.0f} s)",
                  flush=True)
            for x in diff + note:
                print("    " + x)
            bad += bool(diff)
    if bad:
        print(f"FAIL: {bad} case(s) differ" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: every case reaches its root" + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
