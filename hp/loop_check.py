#!/usr/bin/env python3
"""newton_solve's loop on multisolver (engine "rust", Solver.newton_loop) against its Python loop (engine "py"), for
the exact Jacobian and the f64 ones: the same steps, records and bits on stored states, and for the refined f64 steps
(jac f64g, f64hg) the same solution to the loop's tolerance.

    cd hp && python3 loop_check.py [--states=a.npz,b.npz] [--cases=delta,far,...] [--threads=6] [--mutate=ulp|armijo|jvp]
    cd hp && python3 loop_check.py --limit [--threads=6]

Each case runs both engines on fresh solvers from the same start and compares, bit for bit, the final state's two
parts, every record's numbers and flags but its times (KEYS), and one solve with the LU each leaves (lu_solve of a fixed
right-hand side), or the error both raised. The cases on each state:
  delta   Delta moved by 1e-6 from the stored solution: full steps to tol
  far     Delta moved by 0.1: more full steps, from |F| 4e-2 on the default state
  stall   the delta start with tol 1e-40, past the floor, and stall=2: steps with lam < 1, then the stall rule
  calls   the stall case one step per call (it_max=1), each call given the records so far as prior (as lowD_dd does)
  refuse  the stall case with max_halvings=0: the full step at the floor is refused (line search)
  f64     the delta start with jac f64: linear steps to tol, then the last step taken (polished)
  f64h    the same with jac f64h (the horizon block in double-double)
  f64floor  jac f64h past the floor (tol 1e-40, stall=2): every step is accepted at lam 1, none is retried, and the
            stall rule ends the run
  f64hcut   the same with the stall rule off: steps past the floor are cut, and the run goes on with exact steps
            (switch_dd)
  f64retry  jac f64 past the floor: retries that stay with the f64 Jacobian
  dd4     jac f64 in block storage with DENSE_M_MAX taken as 64: retries with the dd4 Jacobian
  retry   the delta start with jac f64 in block storage and its tau derivative dropped (jac_mutate 1): no trial of
          the f64 step decreases |F|, and the step is retried with the exact Jacobian (retry_dd)
  dd4retry  the retry case with DENSE_M_MAX taken as 64: the step is retried with the dd4 Jacobian
  f64g    the delta start with jac f64g: each f64 step refined by the correction loop (gcr on exact products J v)
  f64hg   the same with jac f64hg
  f64gblock  jac f64g in block storage
  f64gfar    the far start with jac f64hg: more steps, and the refinement steering them
The f64g cases are sized, not bit for bit: the Python loop's correction loop (gmres_refine, multidouble's Python gcr)
sums its f64 dot products and norms by BLAS, whose order depends on the library and the machine, and multisolver's
gcr in a fixed order. They pass when both engines end the same way (converged, or the same failure), take the same
number of steps along the same path (each step's retry_dd, switch_dd and gmres_converged flags equal, its products
within one of each other), and end at Deltas that differ by at most twice the larger last |dz| (each one's error along
the weak directions is about its last step), or 1e-28 |Delta| where that is larger. A Newton loop recovers from bad
steps, so the path is compared, not only where it ends.
(A start with every unknown moved by a relative 1e-6 or more has a residual that is not finite on the default state,
and Newton takes full steps from Delta moved by 0.1, so steps with lam < 1 and refused steps are reached at the floor.)
The two engines share the solver (residual, Jacobian, LU) and the double-double arithmetic; the loops, the line
search's norm and the stop rules are each engine's own. Controls (--mutate, each must make the check fail): ulp starts
the rust engine one ulp of Delta off; armijo runs it with armijo 0.5; jvp (with the f64g cases) drops the horizon
block's state tangent from its correction loop's products J v (model.rs JVP_MUT_HORIZON), so that its refined steps
solve with a wrong Jacobian. A run of every case also fails when no case took
a step with lam < 1, ended at the stall rule, refused a step, retried one, switched to exact steps or took the last
step, since those paths would go untested.
Every run prints the paths its cases reached and did not reach.
--limit checks the dense limit instead, in a child process with HP_DENSE_M_MAX 64 below the state's M (the kernel reads
it once): in block storage a refused f64 step (the retry case) retried without retry_dd4 must raise the dense limit's
error, not form newton's dense LU, and with retry_dd4 the same run must go through. A build without that limit fails it.
"""
import argparse
import os
import struct
import subprocess
import sys
import time

import numpy as np

from hpkernel import driver as drv

STATES = "data/lowD_states/highm15_D3.7000_M80.npz"
CASES = ("delta", "far", "stall", "calls", "refuse", "f64", "f64h", "f64floor", "f64hcut", "f64retry", "dd4", "retry",
         "dd4retry", "f64g", "f64hg", "f64gblock", "f64gfar")
SIZED = ("f64g", "f64hg", "f64gblock", "f64gfar")
KEYS = ("it", "F", "dz", "lam", "dDelta", "Delta", "piv", "failed", "F_from", "steps", "jac", "retry_dd", "switch_dd",
        "polished", "F_polished", "exact_last", "F_last", "exact_last_rejected", "dDelta_est")


def bits(v):
    """a record value as comparable bits: floats by their 64 bits, tuples elementwise, the rest as they are"""
    if isinstance(v, (tuple, list)):
        return tuple(bits(x) for x in v)
    if isinstance(v, (float, np.floating)):
        return struct.unpack("<Q", struct.pack("<d", float(v)))[0]
    return v


def solver(meta, threads):
    """the state's solver; its plan (segs) is required: a state solved on another plan is no root of this one"""
    if not meta.get("segs"):
        raise SystemExit("loop_check: the state's meta has no segs (its plan)")
    return drv.make_solver(meta["D"], meta["M"], nodes=list(meta["nodes"]), kt=meta["kt"], kc=meta["kc"],
                           ks=meta["ks"], segs=meta["segs"], threads=threads)


class Dd4Count:
    """the solver, counting its newton_mixed calls with dd_base (the dd4 retries, which leave no flag in the records)"""

    def __init__(self, s):
        self._s, self.dd4 = s, 0

    def __getattr__(self, k):
        return getattr(self._s, k)

    def newton_mixed(self, *a, **kw):
        self.dd4 += bool(kw.get("dd_base"))
        return self._s.newton_mixed(*a, **kw)


def run(meta, threads, start, engine, kw, calls=1):
    """one engine from start: (zh, zl, records, the LU's solve of a fixed right-hand side, the dd4 retries), or the
    error it raised. kw's "dense_max" stands in for the driver's DENSE_M_MAX during the run. The Python engine runs on
    Dd4Count, which counts its dd4 retries (the rust engine's count is 0: its retries happen in Rust)."""
    s = Dd4Count(solver(meta, threads)) if engine == "py" else solver(meta, threads)
    zh, zl = (np.array(p) for p in start)
    hist = []
    kw = dict(kw)
    dense, saved = kw.pop("dense_max", None), drv.DENSE_M_MAX
    for _ in range(calls):
        try:
            if dense is not None:
                drv.DENSE_M_MAX = dense
            zh, zl, h = drv.newton_solve(s, zh, zl, verbose=False, engine=engine, prior=hist if calls > 1 else None,
                                         **kw)
        except ValueError as e:
            return f"{type(e).__name__}: {e}"
        finally:
            drv.DENSE_M_MAX = saved
        hist += h
        if h and ("failed" in h[-1] or "lam" not in h[-1]):
            break
    n = len(zh)
    b = np.cos(np.arange(n) * 0.37)
    xh, xl = s.lu_solve(b, np.zeros(n))
    return zh, zl, hist, (np.asarray(xh), np.asarray(xl)), getattr(s, "dd4", 0)


def compare(a, b):
    """the differences between the two runs, as short strings (none: bit for bit, or the same error)"""
    if isinstance(a, str) or isinstance(b, str):
        return [] if a == b else [f"outcome: {str(a)[:100]!r} against {str(b)[:100]!r}"]
    out = []
    for name, x, y in (("zh", a[0], b[0]), ("zl", a[1], b[1]), ("lu_solve hi", a[3][0], b[3][0]),
                       ("lu_solve lo", a[3][1], b[3][1])):
        d = int(np.sum(np.asarray(x).view(np.uint64) != np.asarray(y).view(np.uint64)))
        if d:
            out.append(f"{name}: {d} of {len(x)} differ")
    if len(a[2]) != len(b[2]):
        out.append(f"records: {len(a[2])} against {len(b[2])}")
    for k, (r, q) in enumerate(zip(a[2], b[2])):
        for key in KEYS:
            if bits(r.get(key)) != bits(q.get(key)):
                out.append(f"record {k} {key}: {r.get(key)!r} against {q.get(key)!r}")
    return out


def compare_sized(a, b):
    """the differences between two runs of a sized case (the module's documentation), and a line of what each did"""
    if isinstance(a, str) or isinstance(b, str):
        return ([] if a == b else [f"outcome: {str(a)[:100]!r} against {str(b)[:100]!r}"]), ""
    out = []
    ends = [(h[-1].get("failed") or ("converged" if "lam" not in h[-1] else "steps")) if h else "no record"
            for h in (a[2], b[2])]
    if ends[0] != ends[1]:
        out.append(f"end: {ends[0]} against {ends[1]}")
    steps = [[r for r in h if "lam" in r] for h in (a[2], b[2])]
    if len(steps[0]) != len(steps[1]):
        out.append(f"steps: {len(steps[0])} against {len(steps[1])}")
    for k, (r, q) in enumerate(zip(*steps)):
        for key in ("retry_dd", "switch_dd", "gmres_converged"):
            if r.get(key) != q.get(key):
                out.append(f"step {k} {key}: {r.get(key)!r} against {q.get(key)!r}")
        if abs(r.get("products", 0) - q.get("products", 0)) > 1:
            out.append(f"step {k} products: {r.get('products', 0)} against {q.get('products', 0)}")
    steps = [len(x) for x in steps]
    D = [float(x[0][-1]) + float(x[1][-1]) for x in (a, b)]
    bound = max(2 * max([h[-1].get("dz", 0.0) for h in (a[2], b[2]) if h] or [0.0]), 1e-28 * abs(D[0]))
    if not abs(D[0] - D[1]) <= bound:
        out.append(f"Delta: {D[0]!r} against {D[1]!r}, {D[0] - D[1]:.2e} above the bound {bound:.2e}")
    prods = [[r.get("products", 0) for r in h if "lam" in r] for h in (a[2], b[2])]
    return out, f"steps {steps[0]}/{steps[1]}, products {prods[0]}/{prods[1]}, dDelta {D[0] - D[1]:+.1e} (bound {bound:.1e})"


def cases(zh, zl):
    """(name, start, newton_solve options, calls) for a stored solution (zh, zl)"""
    d, far = zh.copy(), zh.copy()
    d[-1] += 1e-6
    far[-1] += 0.1
    stall = dict(tol=1e-40, it_max=12, stall=2, stall_factor=0.5)
    return [("delta", (d, zl), dict(tol=1e-27, it_max=12), 1),
            ("far", (far, zl), dict(tol=1e-27, it_max=12), 1),
            ("stall", (d, zl), stall, 1),
            ("calls", (d, zl), dict(stall, it_max=1), 8),
            ("refuse", (d, zl), dict(stall, max_halvings=0), 1),
            ("f64", (d, zl), dict(tol=1e-27, it_max=20, jac="f64"), 1),
            ("f64h", (d, zl), dict(tol=1e-27, it_max=20, jac="f64h"), 1),
            ("f64floor", (d, zl), dict(stall, it_max=16, jac="f64h"), 1),
            ("f64hcut", (d, zl), dict(tol=1e-40, it_max=16, jac="f64h"), 1),
            ("f64retry", (d, zl), dict(stall, it_max=16, jac="f64"), 1),
            ("dd4", (d, zl), dict(stall, it_max=16, jac="f64", mixed=dict(block=True), dense_max=64), 1),
            ("retry", (d, zl), dict(tol=1e-27, it_max=12, jac="f64", mixed=dict(block=True, jac_mutate=1)), 1),
            ("dd4retry", (d, zl), dict(tol=1e-27, it_max=12, jac="f64", mixed=dict(block=True, jac_mutate=1),
                                      dense_max=64), 1),
            ("f64g", (d, zl), dict(tol=1e-27, it_max=20, jac="f64g"), 1),
            ("f64hg", (d, zl), dict(tol=1e-27, it_max=20, jac="f64hg"), 1),
            ("f64gblock", (d, zl), dict(tol=1e-27, it_max=20, jac="f64g", mixed=dict(block=True)), 1),
            ("f64gfar", (far, zl), dict(tol=1e-27, it_max=20, jac="f64hg"), 1)]


def limit_check(path, threads):
    """--limit (the module's documentation): 0 when both runs behave, else 1"""
    if os.environ.get("HP_DENSE_M_MAX") != "64":
        env = dict(os.environ, HP_DENSE_M_MAX="64")
        return subprocess.run([sys.executable, os.path.abspath(__file__), "--limit", f"--states={path}",
                               f"--threads={threads}"], env=env).returncode
    zh, zl, meta = drv.load(path)
    d = zh.copy()
    d[-1] += 1e-6
    ok = True
    for dd4 in (False, True):
        s = solver(meta, threads)
        try:
            out = s.newton_loop(d, zl, 1e-27, 12, mixed=True, block=True, jac_mutate=1, retry_dd4=dd4)
            got = f"ran, stop {out[2]!r} after {out[3]} steps"
            good = dd4
        except ValueError as e:
            got = f"raised: {str(e)[:150]}"
            good = not dd4 and "dense LU is limited" in str(e)
        ok &= good
        print(f"M {meta['M']} above HP_DENSE_M_MAX 64, retry_dd4={dd4}: {got}  {'as it must' if good else 'WRONG'}",
              flush=True)
    print("PASS: the dense limit holds in newton_loop" if ok else "FAIL: the dense limit does not hold in newton_loop")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--states", default=STATES)
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--mutate", default="", choices=["", "ulp", "armijo", "jvp"])
    ap.add_argument("--limit", action="store_true", help="check the dense limit instead (the module's documentation)")
    a = ap.parse_args()
    if a.limit:
        sys.exit(limit_check(a.states.split(",")[0], a.threads))
    s0 = drv.make_solver(4.0, 8, threads=1)
    sig = getattr(getattr(s0, "newton_loop", None), "__text_signature__", None) or ""
    if "mixed=" not in sig:
        sys.exit("loop_check: this hpkernel has no Solver.newton_loop with mixed steps")
    if "gcr=" not in sig and set(a.cases.split(",")) & set(SIZED):
        sys.exit("loop_check: this hpkernel's Solver.newton_loop has no correction loop (gcr) for the f64g cases")
    bad, seen = 0, set()
    for path in a.states.split(","):
        zh, zl, meta = drv.load(path)
        for name, start, kw, calls in cases(zh, zl):
            if name not in a.cases.split(","):
                continue
            t0 = time.time()
            py = run(meta, a.threads, start, "py", kw, calls)
            rs_start, rs_kw = start, dict(kw)
            if a.mutate == "ulp":
                rs_start = (start[0].copy(), start[1])
                rs_start[0][-1] = np.nextafter(rs_start[0][-1], np.inf)
            elif a.mutate == "armijo":
                rs_kw["armijo"] = 0.5
            elif a.mutate == "jvp" and name in SIZED:
                rs_kw["gmres"] = dict(jvp_mutate=2)
            rs = run(meta, a.threads, rs_start, "rust", rs_kw, calls)
            if name in SIZED:
                diff, line = compare_sized(py, rs)
                if not isinstance(rs, str) and any(r.get("products") for r in rs[2]):
                    seen.add("products")
                print(f"{path.split('/')[-1]} {name:6s}: {line or py[:90]}, {'within the bound' if not diff else 'DIFFERS'}"
                      f"  ({time.time() - t0:.0f} s)", flush=True)
                for d_ in diff:
                    print("    " + d_)
                bad += bool(diff)
                continue
            diff = compare(py, rs)
            if isinstance(py, str):
                print(f"{path.split('/')[-1]} {name:6s}: raised {py[:90]}, "
                      f"{'the same' if not diff else 'DIFFERS'}  ({time.time() - t0:.0f} s)", flush=True)
                for line in diff:
                    print("    " + line)
                bad += bool(diff)
                continue
            h = py[2]
            if any(r.get("lam", 1.0) < 1.0 for r in h):
                seen.add("lam < 1")
            for r in h:
                if r.get("failed"):
                    seen.add(r["failed"])
                seen.update(k for k in ("retry_dd", "switch_dd", "polished") if r.get(k))
            if py[4]:
                seen.add("dd4 retry")
            last = h[-1] if h else {}
            end = last.get("failed") or ("converged" if "lam" not in last else "steps")
            lams = [r["lam"] for r in h if "lam" in r]
            marks = "".join(f" {k} at {i}," for k in ("retry_dd", "switch_dd")
                            for i, r in enumerate(r for r in h if "lam" in r) if r.get(k))
            print(f"{path.split('/')[-1]} {name:6s}: {len(lams)} steps, lam {lams},{marks} end {end}, "
                  f"{'bit for bit' if not diff else 'DIFFERS'}  ({time.time() - t0:.0f} s)", flush=True)
            for line in diff[:6]:
                print("    " + line)
            bad += bool(diff)
    need = {"lam < 1", "stall", "line search", "retry_dd", "switch_dd", "polished", "dd4 retry", "products"}
    print(f"reached {sorted(seen)}, not reached {sorted(need - seen)}")
    if set(a.cases.split(",")) >= set(CASES) and need - seen:
        print(f"FAIL: the cases did not reach {sorted(need - seen)}")
        sys.exit(1)
    if bad:
        print(f"FAIL: {bad} case(s) differ" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: every case bit for bit, the f64g cases within their bound"
          + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
