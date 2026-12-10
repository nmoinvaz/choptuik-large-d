#!/usr/bin/env python3
"""newton_solve's exact-Jacobian loop on multisolver (engine "rust", Solver.newton_loop) against its Python loop (engine
"py"): the same steps, records and bits on stored states.

    cd hp && python3 loop_check.py [--states=a.npz,b.npz] [--cases=delta,far,...] [--threads=6] [--mutate=ulp|armijo]

Each case runs both engines on fresh solvers from the same start and compares, bit for bit, the final state's two
parts, every record's numbers but its times (it, F, dz, lam, dDelta, Delta, piv, failed, F_from, steps), and one solve
with the LU each leaves (lu_solve of a fixed right-hand side), or the error both raised. The cases on each state:
  delta   Delta moved by 1e-6 from the stored solution: full steps to tol
  far     Delta moved by 0.1: more full steps, from |F| 4e-2 on the default state
  stall   the delta start with tol 1e-40, past the floor, and stall=2: steps with lam < 1, then the stall rule
  calls   the stall case one step per call (it_max=1), each call given the records so far as prior (as lowD_dd does)
  refuse  the stall case with max_halvings=0: the full step at the floor is refused (line search)
(A start with every unknown moved by a relative 1e-6 or more has a residual that is not finite on the default state,
and Newton takes full steps from Delta moved by 0.1, so steps with lam < 1 and refused steps are reached at the floor.)
The two engines share the solver (residual, Jacobian, LU) and the double-double arithmetic; the loops, the line
search's norm and the stop rules are each engine's own. Controls (--mutate, each must make the check fail): ulp starts
the rust engine one ulp of Delta off; armijo runs it with armijo 0.5. A run of every case also fails when no case took
a step with lam < 1, ended at the stall rule or refused a step, since those paths would go untested.
"""
import argparse
import struct
import sys
import time

import numpy as np

from hpkernel import driver as drv

STATES = "data/lowD_states/highm15_D3.7000_M80.npz"
CASES = ("delta", "far", "stall", "calls", "refuse")
KEYS = ("it", "F", "dz", "lam", "dDelta", "Delta", "piv", "failed", "F_from", "steps")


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


def run(meta, threads, start, engine, kw, calls=1):
    """one engine from start: (zh, zl, records, the LU's solve of a fixed right-hand side), or the error it raised"""
    s = solver(meta, threads)
    zh, zl = (np.array(p) for p in start)
    hist = []
    for _ in range(calls):
        try:
            zh, zl, h = drv.newton_solve(s, zh, zl, verbose=False, engine=engine, prior=hist if calls > 1 else None,
                                         **kw)
        except ValueError as e:
            return f"{type(e).__name__}: {e}"
        hist += h
        if h and ("failed" in h[-1] or "lam" not in h[-1]):
            break
    n = len(zh)
    b = np.cos(np.arange(n) * 0.37)
    xh, xl = s.lu_solve(b, np.zeros(n))
    return zh, zl, hist, (np.asarray(xh), np.asarray(xl))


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
            ("refuse", (d, zl), dict(stall, max_halvings=0), 1)]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--states", default=STATES)
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--mutate", default="", choices=["", "ulp", "armijo"])
    a = ap.parse_args()
    if not hasattr(drv.make_solver(4.0, 8, threads=1), "newton_loop"):
        sys.exit("loop_check: this hpkernel has no Solver.newton_loop")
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
            last = h[-1] if h else {}
            end = last.get("failed") or ("converged" if "lam" not in last else "steps")
            lams = [r["lam"] for r in h if "lam" in r]
            print(f"{path.split('/')[-1]} {name:6s}: {len(lams)} steps, lam {lams}, end {end}, "
                  f"{'bit for bit' if not diff else 'DIFFERS'}  ({time.time() - t0:.0f} s)", flush=True)
            for line in diff[:6]:
                print("    " + line)
            bad += bool(diff)
    need = {"lam < 1", "stall", "line search"}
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
