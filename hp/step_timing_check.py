#!/usr/bin/env python3
"""What Solver.step_timing's four entries hold, and the Jacobian read from the Newton call's wall clock (#1040).

    cd hp && python3 step_timing_check.py [--state=STATE.npz] [--reps=5] [--threads=2] [--tol=0.05]
        [--driver=checkout|installed] [--mutate=drop|fill]

At one stored state (default data/lowD_states/highm15_D3.7000_M80.npz, on its own plan): one block and one dense call
untimed (a solver's first calls set up its threads' work), then --reps pairs of calls: one f64 Newton call in block
storage through driver.newton_step (jac "f64", block=True) and one in dense storage (Solver.newton_mixed(block=False)),
in the order block, dense / dense, block, each timed by the wall clock. Both form the same columns (multishoot's
f64_columns, f64x4 lanes). The dense call's second entry times them and their writing into the dense matrix: it is C,
the work that no entry of the block call holds, and each block call is compared with the C of its own pair, the call
next to it in time. A Newton call frees the LU it replaces after its timers stop, outside every entry, so before each
timed call the stored LU is freed by a call of its own (Solver.set_horizon_alpha(0), which drops the stored LU and at
the default 0 changes nothing else), and that release is measured by check 7. Checks, each of which fails the run
(exit 1):
  1. dense closure: in every dense call the four entries sum to the call's wall time within 0.5%;
  2. block closure: a block call's four entries plus its pair's C equal its wall time within --tol (5%; the median
     over the pairs);
  3. the old reading falls short: the block call's second entry, which scripts read as the Jacobian before #1040, is
     under a tenth of C in every pair;
  4. the fixed reading: newton_step's t_jac (the call's wall time less the residual, factorization and solve) is within
     --tol of its pair's C (the median over the pairs), its t_fill is step_timing's second entry, and its t_call holds
     the call: at least 99.5% of the wall time around newton_step;
  5. the control can fire: the dense call's factorization entry is over twice check 1's bar;
  6. the loop's reading: one step of newton_solve's loop (jac "f64", block storage), from the state moved off its
     solution by 1e-9, records a t_jac that differs from the dense calls' median C by at most --tol of its t_call,
     and a t_call of at least 1 - --tol of the wall time around newton_solve;
  7. the release: a dense call made with the previous dense LU still stored holds that LU's release outside its
     entries: its four entries plus the release of an LU of the same size, timed on its own, sum to its wall time
     within check 1's bar.
Checks 2, 4 and 6 compare calls made at different moments, so they hold only as well as the same work takes the same
time from call to call. The dense calls' second entries are the same work each time, and their spread (the largest
over the smallest, less 1) bounds what the comparison can resolve: where it is within --tol, checks 2, 4 and 6 judge
by --tol; where it is not, a difference over --tol plus the spread still fails, and a smaller one is not judged, and
the run exits 2 unless a check failed. On win2 (raw I1040-win2) those entries spread by 65% on a quiet machine, and
their CPU seconds by 60%, so a call's CPU seconds do not carry its work to another call either; the check uses neither.
Controls: --mutate=drop drops the factorization entry from the sums of checks 1, 2 and 7; checks 1 and 7 must then
fail (exit 1). --mutate=fill reads newton_step's and the loop's t_jac as their t_fill, the reading before #1040;
checks 4 and 6 must then fail (exit 1), unless the calls spread by more than about 90% (exit 2). On a build before
#523 the block call's second entry held the Jacobian, so checks 2 and 3 fail there and check 4 passes. A driver whose
loop records step_timing's second entry as t_jac fails check 6 (--driver=installed with a build of 13 Dec 2026 or
older).
--driver=checkout (the default) loads hpkernel/driver.py from this checkout into the installed hpkernel package, so a
build made before #1040 runs the fixed reading; --driver=installed uses the installed driver. The state must have
M <= 128 (the dense path).
"""
import argparse
import glob
import importlib.util
import json
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STATE = os.path.join(HERE, "data", "lowD_states", "highm15_D3.7000_M80.npz")
DENSE_BAR = 0.005      # checks 1 and 7: the dense call's time outside its entries, relative to the call
SHORT = 0.1            # check 3: the block call's second entry against C
CALL_BAR = 0.005       # check 4: the wall time around newton_step outside its t_call, relative to that wall time


def load_driver(which):
    """the driver under test: this checkout's hpkernel/driver.py in the installed package, or the installed one"""
    import hpkernel
    if which == "installed":
        import hpkernel.driver as drv
        return drv
    path = os.path.join(HERE, "python", "hpkernel", "driver.py")
    spec = importlib.util.spec_from_file_location("hpkernel.driver", path)
    drv = importlib.util.module_from_spec(spec)
    sys.modules["hpkernel.driver"] = drv
    hpkernel.driver = drv
    spec.loader.exec_module(drv)
    return drv


def kernel_info():
    """the hpkernel in use: its folder and the crate versions in its binary"""
    import hpkernel
    d = os.path.dirname(hpkernel.__file__)
    vers = set()
    for so in glob.glob(os.path.join(d, "_hpkernel*")):
        with open(so, "rb") as f:
            vers |= {m.decode() for m in re.findall(rb"(multi(?:double|shoot|solver)-\d+\.\d+\.\d+)", f.read())}
    return d, sorted(vers)


def timed(fn):
    """fn's result and wall seconds"""
    t0 = time.perf_counter()
    out = fn()
    return out, time.perf_counter() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--state", default=STATE)
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--tol", type=float, default=0.05)
    ap.add_argument("--driver", choices=("checkout", "installed"), default="checkout")
    ap.add_argument("--mutate", choices=("drop", "fill"))
    a = ap.parse_args()
    drv = load_driver(a.driver)
    kdir, crates = kernel_info()
    print(f"hpkernel {kdir} ({', '.join(crates) or 'no crate versions found'}); driver {drv.__file__}", flush=True)
    d = np.load(a.state, allow_pickle=False)
    meta = json.loads(str(d["meta"]))
    zh, zl = np.asarray(d["zh"], float), np.asarray(d["zl"], float)
    M = int(meta["M"])
    if M > 128:
        raise SystemExit(f"{a.state}: M {M} > 128 has no dense path to measure the remainder with")
    s = drv.make_solver(meta["D"], M, nodes=list(meta["nodes"]), kt=meta["kt"], kc=meta["kc"], ks=meta["ks"],
                        threads=a.threads, segs=meta["segs"])
    if not hasattr(s, "set_horizon_alpha"):
        raise SystemExit("this hpkernel has no Solver.set_horizon_alpha to free the stored LU with")
    steps = sum(len(g) - 1 for g in meta["segs"])
    print(f"{os.path.basename(a.state)}: D {meta['D']} M {M} N {len(zh)}, {steps} plan steps, {a.threads} threads, "
          f"{a.reps} reps" + (f"; --mutate={a.mutate}" if a.mutate else ""), flush=True)
    # the entries a sum adds: all four, or under --mutate=drop all but the factorization's
    keep = (0, 1, 3) if a.mutate == "drop" else (0, 1, 2, 3)

    def total(e):
        return sum(e[i] for i in keep)

    def release():
        """free the stored LU by a call of its own; its wall seconds"""
        return timed(lambda: s.set_horizon_alpha(0))[1]

    def call(kind):
        """one Newton call in block or dense storage: wall seconds, step_timing's entries, newton_step's info"""
        if kind == "block":
            out, w = timed(lambda: drv.newton_step(s, zh, zl, "f64", dict(block=True)))
            return dict(wall=w, e=s.step_timing(), info=out[-1])
        _, w = timed(lambda: s.newton_mixed(zh, zl, block=False))
        return dict(wall=w, e=s.step_timing())

    def show(label, q):
        print(f"  {label}: wall {q['wall']:8.3f} s; entries (residual, Jacobian, factorization, solve) "
              + " ".join(f"{v:.4f}" for v in q["e"]) + f"; wall - entries {q['wall'] - sum(q['e']):.4f} s"
              + (f"; {q['freed']} LU freed before in {q['rel']:.4f} s" if "rel" in q else ""), flush=True)

    prev = None  # the storage of the LU the solver holds
    for kind in ("block", "dense"):
        release()
        show(f"warm-up {kind}", call(kind))
        prev = kind
    blk, den = [], []
    for r in range(a.reps):
        order = ("block", "dense") if r % 2 == 0 else ("dense", "block")
        for kind in order:
            rel = release()
            q = dict(call(kind), rel=rel, freed=prev)
            prev = kind
            (blk if kind == "block" else den).append(q)
            show(f"rep {r} {kind:5s}", q)
    for p, q in zip(blk, den):
        p["C"] = q["e"][1]
    fails, unjudged = [], []

    def verdict(n, ok, text, judged=True):
        word = "PASS" if ok and judged else "FAIL" if judged else "NOT JUDGED"
        print(f"{n}. {word}: {text}", flush=True)
        if word == "FAIL":
            fails.append(n)
        elif word == "NOT JUDGED":
            unjudged.append(n)

    cs = [q["e"][1] for q in den]
    spread = max(cs) / min(cs) - 1
    steady = spread <= a.tol

    def compare(n, x, text, also=True):
        """a comparison of calls made at different moments: judged by --tol where the calls repeat within it, else
        failed only past --tol plus their spread; `also`, a part that compares no calls, fails it in every case"""
        if not also:
            verdict(n, False, text)
        elif steady:
            verdict(n, abs(x) <= a.tol, text)
        else:
            verdict(n, False, text, abs(x) > a.tol + spread)

    print(f"repeatability: the dense calls' second entries (the same columns each time) spread by {spread:.2%} "
          f"({min(cs):.3f} to {max(cs):.3f} s; bar {a.tol:.0%}): checks 2, 4 and 6 judge by "
          + (f"{a.tol:.0%}" if steady else f"{a.tol:.0%} only within {a.tol + spread:.0%}"), flush=True)
    gap = max(abs(q["wall"] - total(q["e"])) / q["wall"] for q in den)
    verdict(1, gap <= DENSE_BAR, f"dense closure: the four entries miss at most {gap:.2%} of a dense call "
            f"(bar {DENSE_BAR:.1%})")
    clo = [(total(p["e"]) + p["C"] - p["wall"]) / p["wall"] for p in blk]
    mc = float(np.median(clo))
    compare(2, mc, f"block closure: (entries + C - wall) / wall is {mc:+.2%}, the median over the pairs ("
            + ", ".join(f"{v:+.1%}" for v in clo) + f"; bar {a.tol:.0%})")
    old = max(p["e"][1] / p["C"] for p in blk)
    verdict(3, old < SHORT, f"the old reading falls short: the block call's second entry is at most {old:.2e} of C "
            f"(bar {SHORT:g}); it misses {1 - old:.2%} of the Jacobian")
    info = [p["info"] for p in blk]
    if not all("t_call" in i and "t_fill" in i for i in info):
        verdict(4, False, f"the fixed reading: {drv.__file__} predates #1040 (newton_step's info has no t_call, "
                f"t_fill)")
    else:
        jac = [i["t_fill"] if a.mutate == "fill" else i["t_jac"] for i in info]
        rel = [(j - p["C"]) / p["wall"] for j, p in zip(jac, blk)]
        mr = float(np.median(rel))
        same = all(i["t_fill"] == p["e"][1] for i, p in zip(info, blk))
        held = min(i["t_call"] / p["wall"] for i, p in zip(info, blk))
        compare(4, mr, f"the fixed reading: (newton_step's t_jac - C) / wall is {mr:+.2%}, the median over the pairs ("
                + ", ".join(f"{v:+.1%}" for v in rel) + f"; bar {a.tol:.0%}); t_fill is step_timing's second entry in "
                f"every call: {same}; t_call holds at least {held:.2%} of the call (bar {1 - CALL_BAR:.1%})"
                + ("; --mutate=fill reads t_fill as t_jac" if a.mutate == "fill" else ""),
                same and held >= 1 - CALL_BAR)
    f2 = min(q["e"][2] / q["wall"] for q in den)
    verdict(5, f2 > 2 * DENSE_BAR, f"the control can fire: the dense factorization is at least {f2:.2%} of the call "
            f"(over twice {DENSE_BAR:.1%})")
    # one step of newton_solve's loop from the state moved off its solution, so that the step is taken
    release()
    yh = zh * (1 + 1e-9)
    (_, _, hist), w = timed(lambda: drv.newton_solve(s, yh, zl, tol=0.0, it_max=1, verbose=False, jac="f64",
                                                     mixed=dict(block=True), dd_finish=False))
    rec = next((h for h in hist if "lam" in h), None)
    if rec is None or "t_fill" not in rec:
        verdict(6, False, "the loop's reading: newton_solve took no step" if rec is None else
                f"the loop's reading: {drv.__file__}'s records have no t_fill")
    else:
        cm = float(np.median(cs))
        tj = rec["t_fill"] if a.mutate == "fill" else rec["t_jac"]
        rl = (tj - cm) / rec["t_call"]
        held = rec["t_call"] / w
        compare(6, rl, f"the loop's reading: (the loop record's t_jac - C) / t_call is {rl:+.2%} (bar {a.tol:.0%}; "
                f"t_jac {tj:.3f} s, C {cm:.3f} s, the median over the dense calls, t_fill {rec['t_fill']:.4f} s); its "
                f"t_call {rec['t_call']:.3f} s holds {held:.2%} of the {w:.3f} s call (bar {1 - a.tol:.0%})",
                held >= 1 - a.tol)
    # two dense calls in a row, the second with the first's LU still stored, then that LU's twin freed on its own
    release()
    show("release dense 1", call("dense"))
    q = call("dense")
    show("release dense 2", q)
    rel = release()
    out = q["wall"] - sum(q["e"])
    g7 = (q["wall"] - total(q["e"]) - rel) / q["wall"]
    verdict(7, abs(g7) <= DENSE_BAR, f"the release: a dense call that frees a dense LU spends {out:.4f} s outside its "
            f"entries ({out / q['wall']:.2%} of it), and freeing that LU's twin on its own takes {rel:.4f} s; the call "
            f"less its entries and the release is {g7:+.2%} of it (bar {DENSE_BAR:.1%})")
    for kind in ("dense", "block"):
        r = [q["rel"] for q in blk + den if q["freed"] == kind]
        if r:
            print(f"information: freeing a {kind} LU before a timed call took {min(r):.4f} to {max(r):.4f} s; inside "
                  f"a Newton call it is in no entry, and newton_step's t_jac holds it", flush=True)
    if fails:
        word = "FAIL (checks " + ", ".join(map(str, fails)) + ")"
    elif unjudged:
        word = ("NOT JUDGED (checks " + ", ".join(map(str, unjudged)) + f": the same work's time spread by "
                f"{spread:.0%} between calls)")
    else:
        word = "PASS"
    print(f"step_timing_check: {word}", flush=True)
    return 1 if fails else 2 if unjudged else 0


if __name__ == "__main__":
    sys.exit(main())
