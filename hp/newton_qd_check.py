#!/usr/bin/env python3
"""newton_qd on multisolver's ladder (engine "rust", Solver.newton_ladder) against its Python loop (engine "py"), from
stored converged states.

    cd hp && python3 newton_qd_check.py [--cases=far,F,all,sel] [--threads=4] [--mutate=state] [--verbose]

Starts:
  far          T75/pin5_D73.0000.npz of the raw-data repository (--start), T75's double-double state at D 73.0, which
               T81's scan_qd.py converged in quad-double (T81/conv_pin5_D73.0000.log): its first full step raises
               max |F| from 2.9e-28 to 3.5e-15, the case the trial's own correction rule exists for. scan_qd.py's
               solver: kfreeze 13, the Taylor steps planned from the start at tol 1e-32, hmax 0.05.
  F, all, sel  data/lowD_states/lowD_D4.0000_M48.npz (--lowd), the double-double state at D 4.0 that
               deflated_check.py uses, with Delta moved by 1e-6, its solver as stored and the Taylor steps
               planned from the state as above. From the D 73 start the Armijo rule refuses the first step and the
               removed directions stop both engines before they converge, so a run there could not tell a broken
               engine from a good one.
tol 1e-50, it_max 12.
Cases:
  far  ls "dz", no directions removed: bit for bit. Both engines run the quad-double Newton step of the same residual
       and Jacobian (multishoot's newton_step, multisolver's FactorsIn<Quad>, the same LU), form the trial z + lam dz
       with an exact lam and multidouble's quad-double sum, and accept it by the same test on the leading parts, so
       the end state, each step's max |F| before and after, its lam and max |dz| must be the same bits.
  F    ls "F" (multisolver's Armijo rule against the Python loop's backtracking on |F|_2), sized.
  all  w 4: weak_subspace_q's 4 directions removed until a step leaves max |F| above 0.3 of its value, then plain
       Newton, sized.
  sel  w 4, junk: junk_subspace_q's directions removed for the whole run, ending at a correction below tol_dz, sized.
       tol_dz is 1e-45 for multisolver and PY_SEL_TOL_DZ for the Python loop, which removes the directions in f64 and
       so leaves about 2e-15 of the junk correction in every step: from the shifted D 4 start, whose junk correction
       is 7.5e-11, its projected correction stops at 1.4e-25 after three steps (9.6e-40 from the stored state), and
       its trials are refused there.
Both engines take their directions from weak_subspace_q and junk_subspace_q with their default engine.
Every case must converge in both engines (the check fails otherwise, so that the control can fire in every case).
Sized: multisolver removes the directions in quad-double, the Python loop in f64, and the Armijo rules measure the
2-norm differently, so the steps differ, and the two ends must be within
    |Delta_rust - Delta_py| <= 10 max(dz_rust, dz_py, 1e-48)
of each other, dz each run's last finite correction (its error estimate; tol_dz in sel). The records must carry the
rust engine's mark, so that a fallback to Python is not taken for a pass.
Control (--mutate=state, must make every case fail): the rust run's residual reads the state rounded to double-double
(Ctx::mutate QD_MUT_STATE_DD), so it cannot converge below about 1e-32.
"""
import argparse
import os
import sys
import time

import numpy as np

from hpkernel import driver as drv

START = "../../choptuik-large-d-raw/T75/pin5_D73.0000.npz"
LOWD = "data/lowD_states/lowD_D4.0000_M48.npz"
LOWD_DELTA = 1e-6
VERBOSE = False           # --verbose: print each step of both loops as it ends
PY_SEL_TOL_DZ = 1e-23      # the Python loop's own floor in sel (1.4e-25 from the shifted start) with room; multisolver
                           # keeps 1e-45
QD_MUT_STATE_DD = 9
CASES = {
    "far": ("far", dict(ls="dz")),
    "F": ("lowd", dict(ls="F")),
    "all": ("lowd", dict(w=4)),
    "sel": ("lowd", dict(w=4, junk=True)),
}


def solver(meta, z, threads, kfreeze):
    """a solver at the state's D, its Taylor steps planned from the state z"""
    s = drv.make_solver(meta["D"], meta["M"], nodes=list(meta["nodes"]), kt=meta.get("kt", 36), kc=meta.get("kc", 146),
                        ks=meta.get("ks", 130), threads=threads, kfreeze=kfreeze)
    s.set_segs(s.plan(z[0], z[1], 1e-32, 0.05))
    return s


def starts(a):
    """each start's (stored state, its start, meta, kfreeze)"""
    if not os.path.exists(a.start):
        sys.exit(f"newton_qd_check: no start {a.start}; clone the raw-data repository beside this checkout")
    z, meta = drv.load_q(a.start)
    out = {"far": (z, z, meta, 13)}
    z, meta = drv.load_q(a.lowd)
    d = [np.array(p) for p in z]
    d[0][-1] += LOWD_DELTA          # Delta, the last unknown, as deflated_check.py's case all
    out["lowd"] = (z, d, meta, meta.get("kfreeze"))
    return out


def run(s, z, engine, mutate, kw):
    t0 = time.time()
    if VERBOSE:
        print(f"  {engine} loop starts {time.strftime('%H:%M:%S', time.gmtime())} UTC", flush=True)
    zq, hist, conv = drv.newton_qd(s, [np.array(p) for p in z], tol=1e-50, it_max=12, verbose=VERBOSE, engine=engine,
                                   mutate=mutate, **kw)
    return [np.asarray(p) for p in zq], hist, conv, round(time.time() - t0, 1)


def last_dz(hist):
    """the run's last correction: the converged record's dz, else the last step's dz_new"""
    for r in reversed(hist):
        for k in ("dz_new", "dz"):
            if k in r and np.isfinite(r[k]):
                return float(r[k])
    return 0.0


def bits(z, hist):
    """the end state's bits and each step's max |F| before and after, lam and max |dz|"""
    words = [v.tobytes() for v in z]
    for r in hist:
        words.append(np.array([r.get(k, np.nan) for k in ("F", "F_new", "lam", "dz")]).tobytes())
    return words


def case(name, st, threads, mutate):
    """the differences of one case (none: within its bounds) and a line"""
    zs, z, meta, kfreeze = st[CASES[name][0]]
    kw = CASES[name][1]
    s = solver(meta, zs, threads, kfreeze)
    zp, hp, cp, tp = run(s, z, "py", 0, dict(kw, tol_dz=PY_SEL_TOL_DZ) if name == "sel" else kw)
    s = solver(meta, zs, threads, kfreeze)
    zr, hr, cr, tr = run(s, z, "rust", QD_MUT_STATE_DD if mutate == "state" else 0, kw)
    diff = []
    if not any(r.get("engine") == "rust" for r in hr):
        diff.append("the rust run's records carry no rust mark")
    Dp = zp[0][-1] + zp[1][-1]
    dDelta = float((zr[0][-1] - zp[0][-1]) + (zr[1][-1] - zp[1][-1]))
    steps = lambda h: sum(1 for r in h if "lam" in r and r["lam"] > 0)  # noqa: E731
    line = (f"{name:4}: py {steps(hp)} steps, conv {cp}, Delta {Dp:.17f}, last dz {last_dz(hp):.1e} ({tp} s); rust "
            f"{steps(hr)} steps, conv {cr}, last dz {last_dz(hr):.1e} ({tr} s); Delta_rust - Delta_py {dDelta:+.1e}")
    if not (cp and cr):
        diff.append(f"converged: py {cp}, rust {cr}")
    if name == "far":
        same = bits(zp, hp) == bits(zr, hr)
        line += f"; bit for bit {same}"
        if not same:
            nz = sum(int(np.any(a != b)) for a, b in zip(zp, zr))
            diff.append(f"bits differ: {nz} of 4 parts of the end state; lam py {[r.get('lam') for r in hp]}, rust "
                        f"{[r.get('lam') for r in hr]}")
    else:
        bound = 10 * max(last_dz(hp), last_dz(hr), 1e-48)
        line += f" (bound {bound:.1e})"
        if not abs(dDelta) <= bound:
            diff.append(f"|Delta_rust - Delta_py| {abs(dDelta):.1e} above the bound {bound:.1e}")
    line += f"\n    py lam {[r.get('lam') for r in hp]}\n    rust lam {[r.get('lam') for r in hr]}"
    line += f"\n    py modes {[r.get('mode') for r in hp]}, rust modes {[r.get('mode') for r in hr]}"
    return diff, line


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cases", default="far,F,all,sel")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--start", default=START)
    ap.add_argument("--lowd", default=LOWD)
    ap.add_argument("--mutate", default="", choices=["", "state"])
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()
    global VERBOSE
    VERBOSE = a.verbose
    for name in a.cases.split(","):
        if name not in CASES:
            sys.exit(f"newton_qd_check: no case {name!r}")
    st = starts(a)
    s0 = drv.make_solver(4.0, 8, threads=1)
    if not drv._ladder_own(s0):
        sys.exit("newton_qd_check: this hpkernel has no Solver.newton_ladder with the own rule")
    bad = 0
    for name in a.cases.split(","):
        diff, line = case(name, st, a.threads, a.mutate)
        head, _, rest = line.partition("\n")
        print(f"{head}: {'within the bounds' if not diff else 'DIFFERS'}" + ("\n" + rest if rest else ""), flush=True)
        for x in diff:
            print("    " + x)
        bad += bool(diff)
    if bad:
        print(f"FAIL: {bad} case(s) differ" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: every case within its bounds" + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
