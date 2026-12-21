#!/usr/bin/env python3
"""One mixed Newton step (Solver.newton_mixed, as i1274/rii.py --newton runs it) on a state, timed, with the step's
parts saved, so that two builds can be timed and their steps compared bit for bit.

    cd hp   (of the build's worktree, or a newer one, with that build's venv)
    python <path>/bench_step.py step OUT STATE [--threads=6] [--match=valley|out|N] [--plan=stored|own] [--no_tilt]
    python <path>/bench_step.py compare OUT1 OUT2 [...]

step builds the solver of STATE as rii.py does with --tilt (its chart, match node and plan; rii.build), takes one step
from the state and writes OUT.npz (dh, dl: the step as newton_mixed returns it) and OUT.json (seconds of the call, of
its Jacobian and of its LU, the state's |F| before and after, the kernel's path, the worktree's commit, HP_FFT_DMAT
and HP_COLS_FORM). It imports rii, mode_matched and hpkernel from the working directory and its venv, so the same
script serves every build. A build whose hp/ has no rii.build (before 63f23238, as c898bc3b and 65bdff00) runs from
a newer worktree's hp/ with its own venv; the commit recorded is then that worktree's, and the kernel's path names
the build. A kernel whose set_tilt takes no tau-map grid (c898bc3b) gets the state's chart without one (NoGridTilt).

compare passes when every OUT's dh and dl are the first OUT's bit for bit. The step is J^-1 F, so a change of any bit
of the f64 Jacobian J moves its last bits; the stepped state (rii.py --save) does not show that, as z + dz rounds the
step's last bits away. Control, always run: the first OUT's step with one ulp added to its largest entry must
compare unequal. Exit 0 on a pass, 1 on a failure, the control's included.
"""
import argparse
import json
import os
import subprocess
import sys
import time

import numpy as np


class NoGridTilt:
    """a kernel's solver whose set_tilt may take no tau-map grid (c898bc3b's takes 7 arguments, rii.build passes 8):
    a grid of None, as rii.build passes on a chart without a map, dropped where that set_tilt refuses 8 arguments"""

    def __init__(self, s, known):
        self._s = s
        self._known = known

    def __getattr__(self, name):
        return getattr(self._s, name)

    def set_tilt(self, *args):
        if len(args) == 8 and args[7] is None:
            if self._known:
                return self._s.set_tilt(*args[:7])
            try:
                return self._s.set_tilt(*args)
            except TypeError as e:
                if "argument" not in str(e):
                    raise
                print(f"bench_step: set_tilt without its grid ({e})", flush=True)
                return self._s.set_tilt(*args[:7])
        return self._s.set_tilt(*args)


def no_grid_tilt(s):
    """s, wrapped in NoGridTilt unless its set_tilt's signature names the grid gp"""
    sig = getattr(s.set_tilt, "__text_signature__", None) or ""
    return s if "gp" in sig else NoGridTilt(s, known=bool(sig))


def step(a):
    sys.path.insert(0, os.getcwd())
    sys.path.insert(0, os.path.join(os.getcwd(), "i1274"))
    import mode_matched as MMD
    import mpmath as mp
    import rii
    mp.mp.dps = getattr(rii, "DPS", mp.mp.dps)  # a build whose rii sets 40 at import has no DPS
    from raw_out import require_raw

    for p in (a.out + ".npz", a.out + ".json"):
        require_raw(p, allow=a.allow_unraw)
    t0 = time.time()

    def log(msg):
        print(f"[{time.time() - t0:6.0f} s] {msg}", flush=True)

    ra = argparse.Namespace(state=a.state, tilt=not a.no_tilt, match=a.match, threads=a.threads, mutate="", A=1.45e-3,
                            kappa=5.5, plan=a.plan, hmax=0.05, sigma="", tol=0.0)
    make = MMD.make
    MMD.make = lambda *args, **kw: no_grid_tilt(make(*args, **kw))
    s, zh, zl, meta, info, used, m = rii.build(ra, log)
    t1 = time.time()
    dh, dl, *_ = s.newton_mixed(zh, zl)
    tc = time.time() - t1
    tr, _, tf, ts = s.step_timing()
    dh, dl = np.asarray(dh, dtype=float), np.asarray(dl, dtype=float)
    import multidouble as md
    nh, nl = (np.asarray(v) for v in md.dd_add(zh, zl, dh, dl))
    F1 = MMD.residual_max(s, nh, nl)
    commit = subprocess.run(["git", "rev-parse", "--short=9", "HEAD"], capture_output=True, text=True).stdout.strip()
    row = dict(info, threads=a.threads, plan=a.plan, F_after=F1, t_call=round(tc, 1),
               t_jac=round(tc - tr - tf - ts, 1), t_lu=round(tf, 1), commit=commit,
               fft=os.environ.get("HP_FFT_DMAT", ""), cols=os.environ.get("HP_COLS_FORM", ""),
               start=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime(t1)))
    np.savez(a.out + ".npz", dh=dh, dl=dl)
    with open(a.out + ".json", "w") as fh:
        json.dump(row, fh, indent=1)
    log(f"newton 1: |F| {info['F']:.3e} -> {F1:.3e}; call {tc:.1f} s, Jacobian {row['t_jac']:.1f} s, LU {tf:.1f} s;"
        f" commit {commit}, HP_FFT_DMAT '{row['fft']}', HP_COLS_FORM '{row['cols']}'")
    return True


def same(x, y):
    return x.shape == y.shape and np.array_equal(x.view(np.uint64), y.view(np.uint64))


def compare(a):
    steps = [np.load(o + ".npz") for o in a.outs]
    ok = True
    for o, d in zip(a.outs[1:], steps[1:]):
        eq = same(d["dh"], steps[0]["dh"]) and same(d["dl"], steps[0]["dl"])
        if eq:
            print(f"OK   {o}: the same bits as {a.outs[0]}")
        else:
            for part in ("dh", "dl"):
                x, y = d[part], steps[0][part]
                if x.shape != y.shape:
                    print(f"FAIL {o}: {part} has {x.size} entries, {a.outs[0]} {y.size}")
                else:
                    nd = int(np.sum(x.view(np.uint64) != y.view(np.uint64)))
                    print(f"{'FAIL' if nd else 'OK  '} {o}: {nd} entries of {part} differ from {a.outs[0]}")
        ok &= eq
    # control: one ulp on the first step's largest entry
    dh = steps[0]["dh"].copy()
    k = int(np.argmax(np.abs(dh)))
    dh[k] = np.nextafter(dh[k], np.inf)
    fired = not same(dh, steps[0]["dh"])
    print(f"{'OK  ' if fired else 'FAIL'} control: one ulp on dh[{k}] compares unequal")
    return ok and fired


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("step")
    p.add_argument("out")
    p.add_argument("state")
    p.add_argument("--threads", type=int, default=6)
    p.add_argument("--match", default="valley")
    p.add_argument("--plan", default="stored", choices=["stored", "own"])
    p.add_argument("--no_tilt", action="store_true", help="the state's plain chart (tests of this script)")
    p.add_argument("--allow_unraw", action="store_true", help="tests and scratch only")
    c = sub.add_parser("compare")
    c.add_argument("outs", nargs="+")
    a = ap.parse_args()
    sys.exit(0 if (step(a) if a.cmd == "step" else compare(a)) else 1)


if __name__ == "__main__":
    main()
