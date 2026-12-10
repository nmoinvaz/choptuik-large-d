#!/usr/bin/env python3
"""Solver.newton_loop with an empty basis, an (L, 0) array (deflated_newton's phase 'full'), against the same loop with
no basis on a kernel that has none: bit for bit.

    cd hp && python3 deflated_basis_check.py --out=a.json [--state=a.npz] [--threads=4] [--plain] [--mutate=basis]
    cd hp && python3 deflated_basis_check.py --compare=a.json [--state=a.npz] [--threads=4] [--plain] [--mutate=basis]

Each run passes newton_loop an (L, 0) basis where the kernel's newton_loop takes one, and no basis where it does not
(or with --plain); --out writes the run's record, --compare checks the run against a record. So a record from a kernel
without a basis compared on one with it, or the other way round, or --plain against the default on one kernel, are
the comparison. Every run is the same loop from a stored state with Delta moved by 1e-3 (deflated_check's far start),
tol 1e-27, 12 steps, max_halvings 10, armijo 1e-4, and record every observer call (step, max |F| before and after,
lam, max |dz|, dz's last entry in two parts, Delta, the LU's pivot range, products, converged, changes) and the end
(zh, zl, stop, steps, max |F|) as the exact hex of each double. A pass is the same record, call for call and word for
word; the timings are left out. With a basis the observer's last tuple has a fifth value, the merit, which is
checked to be present and dropped.
Bits, not sized: removing no directions leaves each correction as the factors give it (multisolver's
subspace::remove loops over the basis' columns), so the steps are the same arithmetic.
Control (--mutate=basis, must make the check fail): on a kernel with a basis, the basis is Delta's unit vector instead
of no column, so no step moves Delta; a record made so, or a run so, differs from the plain one.
"""
import argparse
import hashlib
import json
import sys

import numpy as np

from hpkernel import driver as drv

STATE = "data/lowD_states/lowD_D4.0000_M48.npz"


def hx(v):
    return float(v).hex()


def words(a):
    """an f64 array as the sha256 of its bytes and its length"""
    a = np.ascontiguousarray(np.asarray(a, dtype=np.float64))
    return [hashlib.sha256(a.tobytes()).hexdigest(), len(a)]


def run(path, threads, basis_cols):
    """the loop's record; basis_cols None: no basis argument, else an (L, k) basis"""
    zh, zl, meta = drv.load(path)
    s = drv.make_solver(meta["D"], meta["M"], nodes=list(meta["nodes"]), kt=meta["kt"], kc=meta["kc"], ks=meta["ks"],
                        segs=meta.get("segs"), threads=threads, kfreeze=meta.get("kfreeze"))
    if not meta.get("segs"):
        s.set_segs(s.plan(zh, zl, 1e-32, 0.05))
    zh = np.array(zh)
    zh[-1] += 1e-3
    zl = np.array(zl)
    calls = []

    def observe(it, F, F1, lam, dz, dzh, dzl, Delta, piv, tm, fresh, g):
        if basis_cols is not None and len(g) != 5:
            raise RuntimeError(f"with a basis the observer's last tuple has {len(g)} values, not 5")
        products, converged, changes = g[0], g[1], g[2]
        calls.append([it, hx(F), hx(F1), hx(lam), hx(dz), hx(dzh), hx(dzl), hx(Delta), hx(piv[0]), hx(piv[1]),
                      int(products), bool(converged), [hx(c) for c in changes], bool(fresh)])
        return True

    kw = {} if basis_cols is None else {"basis": np.ascontiguousarray(basis_cols)}
    oh, ol, stop, steps, fend = s.newton_loop(zh, zl, 1e-27, 12, 10, 1e-4, observe, **kw)
    return dict(state=path, calls=calls, end=[words(oh), words(ol), stop, int(steps), hx(fend)])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--state", default=STATE)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out", default="")
    ap.add_argument("--compare", default="")
    ap.add_argument("--plain", action="store_true", help="no basis argument, on any kernel")
    ap.add_argument("--mutate", default="", choices=["", "basis"])
    a = ap.parse_args()
    if bool(a.out) == bool(a.compare):
        sys.exit("deflated_basis_check: give one of --out and --compare")
    has_basis = "basis=" in (getattr(drv.Solver.newton_loop, "__text_signature__", None) or "")
    cols = None
    if has_basis and not a.plain:
        zh, _, _ = drv.load(a.state)
        cols = np.zeros((len(zh), 0))
        if a.mutate == "basis":
            cols = np.zeros((len(zh), 1))
            cols[-1, 0] = 1.0
    elif a.mutate:
        sys.exit("deflated_basis_check: --mutate=basis needs a kernel whose newton_loop takes a basis, without --plain")
    rec = run(a.state, a.threads, cols)
    rec["basis"] = None if cols is None else cols.shape[1]
    line = (f"{len(rec['calls'])} steps, stop {rec['end'][2]}, max |F| {float.fromhex(rec['end'][4]):.3e}, basis "
            f"{'none' if cols is None else f'{cols.shape[1]} columns'}")
    if a.out:
        with open(a.out, "w") as f:
            json.dump(rec, f, indent=1)
        print(f"{line}: written to {a.out}")
        return
    with open(a.compare) as f:
        ref = json.load(f)
    print(f"{line}; reference {len(ref['calls'])} steps, stop {ref['end'][2]}, basis "
          f"{'none' if ref.get('basis') is None else str(ref['basis']) + ' columns'}")
    bad = []
    if (rec["basis"] is None) == (ref.get("basis") is None):
        print("    note: both runs had " + ("no basis" if rec["basis"] is None else "a basis"))
    if rec["state"] != ref["state"]:
        bad.append(f"state {rec['state']} against {ref['state']}")
    if len(rec["calls"]) != len(ref["calls"]):
        bad.append(f"{len(rec['calls'])} steps against {len(ref['calls'])}")
    for k, (x, y) in enumerate(zip(rec["calls"], ref["calls"])):
        if x != y:
            bad.append(f"step {k}: {x[:8]} against {y[:8]}")
            break
    if rec["end"] != ref["end"]:
        same = "same" if rec["end"][0] == ref["end"][0] else "differs"
        bad.append(f"end {rec['end'][2:]} against {ref['end'][2:]}, zh {same}")
    for x in bad:
        print("    " + x)
    mut = a.mutate or ("basis" if ref.get("basis") else "")
    if bad:
        print("FAIL: the runs differ" + (f" (control {mut}: fires)" if mut else ""))
        sys.exit(1)
    print("PASS: the same steps and end, bit for bit" + (f" (control {mut} did NOT fire)" if mut else ""))


if __name__ == "__main__":
    main()
