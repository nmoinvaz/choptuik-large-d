#!/usr/bin/env python3
"""The second echoing solution (#1326) walked in D by full solves in form S: at each D the guess is the nearest stored
states fitted in 1/n (form_s.py jump), and Newton frees p1's harmonics 1 to --kfreeze at once (quad-double Jacobian and
LU, octo-double residual, a step accepted by its own next correction: jump --own 1). No held solve and no releases.

    python3 second_full.py OUTDIR --D 36,33,30 --states 'GLOB[,GLOB]' [--near 9 --deg 8 --kfreeze 13 --ks 504 --kc 220]
        [--mob 8 --threads 4 --it_max 14 --bar 1e-12 --spread 30 --mutate none|ks160] [--jac dd --res qd --tol 1e-26]

--jac dd --res qd --tol 1e-26 is the faster arithmetic for low D, where Delta's gain is below about 1e12: use it at a D only
after it gave that D's quad-double and octo-double Delta to --bar.

Each D's solve goes to OUTDIR/D<D>/ and joins the states the next guess is fitted to. One row per D in OUTDIR/walk.jsonl.
A point passes when
- the solve converged;
- Delta's gain times the residual's change under kc + 20, ks + 200 and halved Taylor steps (jump's discretization report)
  is at most --bar;
- Delta lies within --spread times the fit's own uncertainty (the difference of the last two Lagrange orders) of its
  forecast from the states' Deltas, and never closer than 1e-9 is asked;
- A = sqrt(n) |p1's first harmonic| moves by less than 5% per state (a change of solution).
The run stops at the first failure, exit 1. --mutate=ks160 cuts the horizon series to 160 terms: at D 43.5 from the states at
D 44 to 80 the solve then converges to another Delta (1.8730559 for 1.8730427), and the checks must refuse it.
"""
import argparse
import glob
import json
import os
import subprocess
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402

from octo_corrector import load_o  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

ENV = dict(HP_EXACT_RECIP="1", HP_EXACT_DMAT="1", HP_HORIZON_RELAXED="1", OPENBLAS_NUM_THREADS="1")


def read(path):
    """(D, Delta, A, path, meta) of a form-S state, D from its decimal string"""
    z, m = load_o(path)
    M = int(m["M"])
    with mp.workdps(60):
        D = mp.mpf(m["D_str"])
        Delta = mp.fsum(mp.mpf(float(p[-1])) for p in z)
        c = mp.fsum((mp.mpf(float(z[0][j])) + mp.mpf(float(z[1][j]))) * mp.expjpi(-mp.mpf(j) / M) for j in range(M))
        A = float(abs(c) * 2 / M * mp.sqrt(D - 2))
    return dict(D=D, Delta=Delta, A=A, path=path, meta=m)


def lagrange(pts, D):
    """Delta at D from the states pts, a polynomial in 1/(D - 2)"""
    with mp.workdps(60):
        t = [1 / (p["D"] - 2) for p in pts]
        x = 1 / (D - 2)
        return mp.fsum(p["Delta"] * mp.fprod((x - t[j]) / (t[i] - t[j]) for j in range(len(t)) if j != i)
                       for i, p in enumerate(pts))


def step(D, states, a):
    """one solve at D; returns (row, state or None)"""
    with mp.workdps(60):
        x = mp.mpf(D)
        near = sorted(states, key=lambda p: abs(1 / (p["D"] - 2) - 1 / (x - 2)))[:a.near]
        cast, prev = lagrange(near, x), lagrange(near[:-1], x)
        unc = max(abs(cast - prev), mp.mpf("1e-9") / a.spread)
    out = os.path.join(a.outdir, f"D{D}" + ("" if a.mutate == "none" else "_" + a.mutate))
    os.makedirs(out)
    ks = 160 if a.mutate == "ks160" else a.ks
    cmd = [sys.executable, "-u", os.path.join(HERE, "form_s.py"), "jump", out, "--D", D, "--states_s", ",".join(p["path"] for p in near),
           "--deg", str(min(a.deg, len(near) - 1)), "--held", "0", "--kfreeze", a.kfreeze, "--mob", a.mob, "--ks", str(ks),
           "--kc", str(a.kc), "--delta", "fit", "--jac", a.jac, "--res", a.res, "--own", "1", "--tol", a.tol, "--it_max", str(a.it_max),
           "--threads", str(a.threads), "--disc", "1", "--ham", "0"] + (["--allow_unraw"] if a.allow_unraw else [])
    t0 = time.time()
    with open(os.path.join(out, "jump.log"), "w") as f:
        rc = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=dict(os.environ, **ENV)).returncode
    row = dict(D=D, rc=rc, seconds=round(time.time() - t0), states=[mp.nstr(p["D"], 8) for p in near], ks=ks, kc=a.kc, kfreeze=a.kfreeze,
               jac=a.jac, res=a.res, tol=a.tol,
               forecast=mp.nstr(cast, 20), uncertainty=mp.nstr(unc, 3), mutate=a.mutate)
    npz = glob.glob(os.path.join(out, "jump_s_D*.npz"))
    if not npz:
        return dict(row, passed=False, why=["no state"]), None
    p = read(npz[0])
    m = p["meta"]
    disc = m.get("disc") or {}
    trunc = {k: disc[k]["dDelta_bound"] for k in ("kc+20", "ks+200", "steps halved") if k in disc}
    why = []
    if rc or not m.get("solved"):
        why.append("not converged")
    if len(trunc) < 3 or not max(trunc.values()) <= a.bar:
        why.append("truncation")
    miss = p["Delta"] - cast
    if abs(miss) > a.spread * unc:
        why.append("Delta off its forecast")
    if abs(p["A"] / near[0]["A"] - 1) > 0.05:
        why.append("A jumped")
    row.update(Delta=mp.nstr(p["Delta"], 36), miss=mp.nstr(miss, 3), A=p["A"], F=m.get("F"), gain=m.get("delta_gain"),
               bound=m.get("delta_bound_first_order"), truncation=trunc, top_harmonic=disc.get("top_harmonic_rel_max"), state=npz[0],
               passed=not why, why=why)
    return row, p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--D", required=True)
    ap.add_argument("--states", required=True)
    ap.add_argument("--near", type=int, default=9)
    ap.add_argument("--deg", type=int, default=8)
    ap.add_argument("--kfreeze", default="13")
    ap.add_argument("--ks", type=int, default=504)
    ap.add_argument("--kc", type=int, default=220)
    ap.add_argument("--mob", default="8")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--it_max", type=int, default=14)
    ap.add_argument("--jac", default="qq")
    ap.add_argument("--res", default="od")
    ap.add_argument("--tol", default="1e-44")
    ap.add_argument("--bar", type=float, default=1e-12)
    ap.add_argument("--spread", type=float, default=30)
    ap.add_argument("--mutate", default="none", choices=["none", "ks160"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    log = os.path.join(a.outdir, "walk.jsonl")
    require_raw(log, allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    states = [read(p) for g in a.states.split(",") for p in sorted(glob.glob(os.path.expanduser(g)))]
    for D in a.D.split(","):
        row, p = step(D, states, a)
        with open(log, "a") as f:
            f.write(json.dumps(row) + "\n")
        print(f"D {D}: {'PASS' if row['passed'] else 'FAIL (' + ', '.join(row['why']) + ')'} Delta {row.get('Delta')} forecast {row['forecast']} "
              f"+- {row['uncertainty']} miss {row.get('miss')} A {row.get('A')} |F| {row.get('F')} gain {row.get('gain')} "
              f"truncation {row.get('truncation')} {row['seconds']} s", flush=True)
        if not row["passed"]:
            return 1
        states.append(p)
    return 0


if __name__ == "__main__":
    sys.exit(main())
