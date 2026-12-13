#!/usr/bin/env python3
"""newton_solve on a PinnedSolver takes the Python loop, which solves the pinned equations F(z) = c.

A PinnedSolver forwards every attribute it lacks to the solver it wraps, newton_loop included, and that loop solves the
wrapped equations F(z) = 0. newton_solve must therefore run its Rust loop on a bare Solver only. From a stored root of
F with an offset c of 1e-12 on the horizon block's p rows, engine "auto" and engine "py" must both reach the pinned
residual max |F(z) - c| <= 1e-26 and the same state to 1e-20, and engine "rust" must refuse the wrapper.

    cd hp && python3 pinned_route_check.py [STATE] [--mutate=route]

It runs the repository's driver.py over the installed kernel, which needs Solver.newton_loop. --mutate=route lets the
wrapper pass the bare-Solver test, as the routing did before, so "auto" solves F = 0 and the check must exit 1.
"""
import argparse
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STATE = os.path.join(HERE, "data", "lowD_states", "lowD_D4.0000_M48.npz")
PIN_TOL = 1e-26
STATE_TOL = 1e-20


def load_driver():
    import hpkernel
    path = os.path.join(HERE, "python", "hpkernel", "driver.py")
    spec = importlib.util.spec_from_file_location("hpkernel.driver", path)
    drv = importlib.util.module_from_spec(spec)
    sys.modules["hpkernel.driver"] = drv
    hpkernel.driver = drv
    spec.loader.exec_module(drv)
    return drv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state", nargs="?", default=STATE)
    ap.add_argument("--mutate", choices=["route"])
    a = ap.parse_args()
    drv = load_driver()
    sys.path.insert(0, HERE)
    from pinning import PinnedSolver
    if not hasattr(drv.Solver, "newton_loop"):
        print("FAIL: this hpkernel has no Solver.newton_loop, so the routing cannot be tested; rebuild hp")
        return 1
    zh, zl, meta = drv.load(a.state)
    M = meta["M"]
    s = drv.make_solver(meta["D"], M, nodes=list(meta["nodes"]), kt=meta["kt"], kc=meta["kc"], ks=meta["ks"],
                        segs=meta.get("segs"), threads=4, kfreeze=meta.get("kfreeze"))
    if not meta.get("segs"):
        s.set_segs(s.plan(zh, zl, 1e-32, 0.05))
    ps = PinnedSolver(s, M, np.full(M, 1e-12), np.zeros(M))
    if a.mutate == "route":
        drv.Solver = (drv.Solver, PinnedSolver)
    ok = True
    out = {}
    for eng in ("py", "auto"):
        bh, bl, hist = drv.newton_solve(ps, zh.copy(), zl.copy(), tol=1e-27, it_max=8, verbose=False, engine=eng)
        bh, bl = np.asarray(bh), np.asarray(bl)
        Fh, Fl = ps.residual(bh, bl)
        Gh, Gl = s.residual(bh, bl)
        pin = float(np.abs(np.asarray(Fh) + np.asarray(Fl)).max())
        bare = float(np.abs(np.asarray(Gh) + np.asarray(Gl)).max())
        out[eng] = (bh, bl)
        good = pin <= PIN_TOL
        ok &= good
        print(f"engine {eng}: {len(hist)} records, pinned max|F - c| {pin:.2e}, bare max|F| {bare:.2e}: "
              f"{'ok' if good else 'FAIL'} (pinned <= {PIN_TOL:g})")
    d = float(np.abs((out["py"][0] - out["auto"][0]) + (out["py"][1] - out["auto"][1])).max())
    good = d <= STATE_TOL
    ok &= good
    print(f"max |z_py - z_auto| {d:.2e}: {'ok' if good else 'FAIL'} (<= {STATE_TOL:g})")
    try:
        drv.newton_solve(ps, zh.copy(), zl.copy(), tol=1e-27, it_max=1, verbose=False, engine="rust")
        print("engine rust on the wrapper: ran: FAIL (must refuse)")
        ok = False
    except ValueError as e:
        print(f"engine rust on the wrapper: refused ({e}): ok")
    print("pinned route: PASS" if ok else "FAIL: newton_solve did not solve the pinned equations on every route")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
