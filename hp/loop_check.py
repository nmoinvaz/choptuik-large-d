#!/usr/bin/env python3
"""newton_solve's loop on multisolver (engine "rust", Solver.newton_loop) against its Python loop (engine "py"), for
the exact Jacobian and the f64 ones: the same steps, records and bits on stored states.

    cd hp && python3 loop_check.py [--states=a.npz,b.npz] [--cases=delta,far,...] [--threads=6] [--mutate=ulp|armijo]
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
  f64floor  jac f64h past the floor (tol 1e-40, stall=2): steps retried with the exact Jacobian, then exact (switch_dd)
  f64retry  jac f64 past the floor: retries that stay with the f64 Jacobian
  dd4     jac f64 in block storage with DENSE_M_MAX taken as 64: retries with the dd4 Jacobian
  retry   the delta start with jac f64 in block storage and its tau derivative dropped (jac_mutate 1): no trial of
          the f64 step decreases |F|, and the step is retried with the exact Jacobian (retry_dd)
  dd4retry  the retry case with DENSE_M_MAX taken as 64: the step is retried with the dd4 Jacobian
(A start with every unknown moved by a relative 1e-6 or more has a residual that is not finite on the default state,
and Newton takes full steps from Delta moved by 0.1, so steps with lam < 1 and refused steps are reached at the floor.)
The two engines share the solver (residual, Jacobian, LU) and the double-double arithmetic; the loops, the line
search's norm and the stop rules are each engine's own. Controls (--mutate, each must make the check fail): ulp starts
the rust engine one ulp of Delta off; armijo runs it with armijo 0.5. A run of every case also fails when no case took
a step with lam < 1, ended at the stall rule, refused a step, retried one, switched to exact steps or took the last
step, since those paths would go untested.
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
CASES = ("delta", "far", "stall", "calls", "refuse", "f64", "f64h", "f64floor", "f64retry", "dd4", "retry", "dd4retry")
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
            ("f64retry", (d, zl), dict(stall, it_max=16, jac="f64"), 1),
            ("dd4", (d, zl), dict(stall, it_max=16, jac="f64", mixed=dict(block=True), dense_max=64), 1),
            ("retry", (d, zl), dict(tol=1e-27, it_max=12, jac="f64", mixed=dict(block=True, jac_mutate=1)), 1),
            ("dd4retry", (d, zl), dict(tol=1e-27, it_max=12, jac="f64", mixed=dict(block=True, jac_mutate=1),
                                      dense_max=64), 1)]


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
    ap.add_argument("--mutate", default="", choices=["", "ulp", "armijo"])
    ap.add_argument("--limit", action="store_true", help="check the dense limit instead (the module's documentation)")
    a = ap.parse_args()
    if a.limit:
        sys.exit(limit_check(a.states.split(",")[0], a.threads))
    s0 = drv.make_solver(4.0, 8, threads=1)
    if "mixed=" not in (getattr(getattr(s0, "newton_loop", None), "__text_signature__", None) or ""):
        sys.exit("loop_check: this hpkernel has no Solver.newton_loop with mixed steps")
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
            rs = run(meta, a.threads, rs_start, "rust", rs_kw, calls)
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
            print(f"{path.split('/')[-1]} {name:6s}: {len(lams)} steps, lam {lams}, end {end}, "
                  f"{'bit for bit' if not diff else 'DIFFERS'}  ({time.time() - t0:.0f} s)", flush=True)
            for line in diff[:6]:
                print("    " + line)
            bad += bool(diff)
    need = {"lam < 1", "stall", "line search", "retry_dd", "switch_dd", "polished", "dd4 retry"}
    if set(a.cases.split(",")) >= set(CASES) and need - seen:
        print(f"FAIL: the cases did not reach {sorted(need - seen)}")
        sys.exit(1)
    if bad:
        print(f"FAIL: {bad} case(s) differ" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: every case bit for bit" + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
