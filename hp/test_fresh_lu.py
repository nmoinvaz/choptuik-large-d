#!/usr/bin/env python3
"""The LU behind lowD_dd.solve_point's sensitivities when the solve ends on the driver's last step (#947): at a point
below tol a mixed-precision Newton takes the step it formed there (driver._converged, "last step taken"), so the LU of
the last Newton call is one step old at the returned z, and solve_point refreshes it there.
The converged M = 48 state at D 4 (data/lowD_states/lowD_D4.0000_M48.npz), perturbed as test_chord.py does (Delta +
1e-6, every unknown + 1e-8 N(0, 1), seed 1), is solved at D 4 with jac f64 to --tol (1e-14, the first pass of a
lowD_highM.py move up), twice through solve_point: with the refresh and with it skipped (lu_mutate "stale", the code
before #947). plan_floor.py --delta_corr then factors the Jacobian at the saved state in its own process, with the same
build and threads. Checks:
(1) the solve ended on the last-step path: its last Newton record is "polished" (otherwise the test proves nothing);
(2) the record's dDelta_est, sens_max and sens equal plan_floor's delta_corr, max of its sens and its sens rounded as
    the record rounds them, bit for bit;
(3) the run with the refresh skipped gives a dDelta_est other than plan_floor's (the stale value; (2) has power here);
(4) Delta and the saved state of the two runs are equal bit for bit (the refresh does not move the solution).
At --tol 1e-28 the last step is |dz| 2.8e-26, which leaves the f64 LU's bits as they were, so (3) fails there: the
stale and the fresh LU are the same. At 1e-14 the last step is |dz| 2.7e-13 and the stale dDelta_est is 1.4e-9 off.

    cd hp && python3 test_fresh_lu.py [--threads 2] [--tol 1e-14]   exit 0 when every check passes
    python3 test_fresh_lu.py --mutate=stale   both runs without the refresh: (2) fails, exit 1
    python3 test_fresh_lu.py --mutate=delta   the refreshed run's start moved (Delta + 1e-9): (4) fails, exit 1
    python3 test_fresh_lu.py --mutate=dd      jac dd, whose converged point takes no step: (1) fails, exit 1 (and
                                              (2), since plan_floor reads the f64 LU and the record the exact one)
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
from hpkernel.driver import load  # noqa: E402
import lowD_dd  # noqa: E402

NEWTON = lowD_dd.newton_solve
LAST = []  # the last record of each Newton call


def recording(*a, **k):
    zh, zl, h = NEWTON(*a, **k)
    if h:
        LAST.append(h[-1])
    return zh, zl, h


lowD_dd.newton_solve = recording


def run(zh, zl, meta, outdir, tag, threads, tol, jac, lu_mutate):
    a = argparse.Namespace(out=os.path.join(outdir, f"{tag}.jsonl"), tag=tag, resume=False, kt=meta["kt"],
                           kcs=meta["kc"], ks=meta["ks"], tol_step=1e-32, hmax=0.05, solver="newton", it_max=20,
                           tol=tol, accept=tol, lm=0, jac=jac, threads=threads, svd=0, dn_its=2, w=24, stop_lam=0.0,
                           floor_ratio=0, lu_mutate=lu_mutate)
    del LAST[:]
    lines = []
    ok, h, l = lowD_dd.solve_point(4.0, meta["M"], zh.copy(), zl.copy(), "test", a, meta["nodes"], outdir, lines.append)
    print("\n".join(lines[-1:]), flush=True)
    rec = [json.loads(ln) for ln in open(a.out)][-1]
    state = os.path.join(outdir, f"{tag}_D{lowD_dd.dname(4.0)}_M{meta['M']}.npz")
    return ok, rec, (LAST[-1] if LAST else {}), state


def plan_floor(state, outdir, threads):
    """plan_floor.py --delta_corr on a saved state, in its own process: (delta_corr, sens)"""
    out = os.path.join(outdir, "plan_floor.jsonl")
    subprocess.run([sys.executable, os.path.join(HERE, "plan_floor.py"), out, state, "--skip_plans", "--delta_corr",
                    "--threads", str(threads), "--allow_unraw"], check=True, cwd=HERE)
    r = [json.loads(ln) for ln in open(out)][-1]
    return r["delta_corr"], r["sens"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--tol", type=float, default=1e-14)
    ap.add_argument("--mutate", choices=["stale", "delta", "dd"], default=None)
    a = ap.parse_args()
    zh, zl, meta = load(os.path.join(HERE, "data", "lowD_states", "lowD_D4.0000_M48.npz"))
    zh = zh + 1e-8 * np.random.default_rng(1).standard_normal(len(zh))
    zh[-1] += 1e-6
    zf = zh.copy()
    if a.mutate == "delta":
        zf[-1] += 1e-9
    jac = "dd" if a.mutate == "dd" else "f64"
    fails = []
    with tempfile.TemporaryDirectory() as d:
        mut = "stale" if a.mutate == "stale" else ""
        ok1, r1, last1, st1 = run(zf, zl, meta, d, "fresh", a.threads, a.tol, jac, mut)
        ok2, r2, last2, st2 = run(zh, zl, meta, d, "stale", a.threads, a.tol, jac, "stale")
        if not (ok1 and ok2):
            sys.exit("a solve did not converge")
        corr, sens = plan_floor(st1, d, a.threads)
        z1, z2 = load(st1)[:2], load(st2)[:2]
    pol = bool(last1.get("polished"))
    print(f"(1) last Newton record: |F| {last1.get('F', float('nan')):.3e}, polished {pol}, "
          f"|F| after the step {last1.get('F_polished', float('nan')):.3e}; record |F| {r1['F']:.3e}")
    if not pol:
        fails.append("(1) the solve did not end on the last-step path")
    same = (r1["dDelta_est"] == corr, r1["sens_max"] == max(sens), r1["sens"] == [float(f"{v:.2e}") for v in sens])
    print(f"(2) dDelta_est {r1['dDelta_est']!r}, plan_floor {corr!r}; sens_max {r1['sens_max']!r}, plan_floor "
          f"{max(sens)!r}; equal {same}")
    if not all(same):
        fails.append("(2) the record's sensitivities differ from plan_floor's at the state")
    rel = abs(r2["dDelta_est"] - corr) / abs(corr) if corr else float("inf")
    print(f"(3) refresh skipped: dDelta_est {r2['dDelta_est']!r}, sens_max {r2['sens_max']!r}; "
          f"relative difference from plan_floor's {rel:.2e}")
    if r2["dDelta_est"] == corr:
        fails.append("(3) the stale LU gives plan_floor's value: the state does not tell the two apart")
    zsame = all(np.array_equal(np.asarray(x), np.asarray(y)) for x, y in zip(z1, z2))
    dsame = (r1["Delta"], r1["Delta_lo"]) == (r2["Delta"], r2["Delta_lo"])
    print(f"(4) Delta {r1['Delta']!r} {r1['Delta_lo']!r} against {r2['Delta']!r} {r2['Delta_lo']!r}; "
          f"Delta equal {dsame}, states equal {zsame}")
    if not (zsame and dsame):
        fails.append("(4) the refresh changed the solution")
    print("; ".join(fails) if fails else "all checks pass")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
