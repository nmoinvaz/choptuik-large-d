#!/usr/bin/env python3
"""Count the zeros of the M = 3 selection multiplier on one continuous sheet of S_3's roots (#1076).

At fixed (A, wf) the inner condition S_3 = 0 can have two roots F_3, so R_1 on the solution surface is two-valued
there, and argcount's nearest-stored-root seed rule jumps between the roots along a boundary. This driver keeps
argcount.py unchanged and follows one sheet by continuation: the seed of a point is the F_3 of its neighbours on the
same sheet, a piece of an edge is bisected while F_3 changes by more than DELTA between its ends, and a solved point
that did not stay on the sheet is stored without value (design: raw-data repository, I1021-dh610/fu022mp_sheet_design).

    python3 sheetcount.py diag --out=DIR [--rows=0.23154321,0.24404321] [--procs=2] [--allow_unraw]
        det J_3, its smallest singular value and max |Y| along the L root of A = 3.7873456 to both ends
    python3 sheetcount.py --selftest [--mutate=nearest|nocontinuity|noaccept|sheetmix|noclosure|nodetj]
(DIR is a task folder of the raw-data repository, or --allow_unraw)
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import argcount as AC                                                     # noqa: E402

R1 = 0.249                                  # xi1 of the continuation's end (start 0.25, one step of 0.001; #1076)
BOUNDS = dict(rhs=2.4e6, wall=3600.0, noise3=1e7)
A0 = 3.7873456                              # the edge where S_3 has two roots (the map, #1076)
KNOWN_ZERO = (2.7264758856, 1.0156)


# ------------------------------------------------------------------------------------------- diagnostic
def solve(A, wf, seed, r1=R1, bounds=BOUNDS):
    """argcount's f_M3 at one point from a given F_3 seed, as a cache record (or None without a value)"""
    r = AC.f_M3(((A, wf), tuple(seed), r1, True, bounds))
    rec = dict(A=A, wf=wf, re=r[0], im=r[1], info=r[2], r1=r1, F3re=r[3], F3im=r[4], ymax=r[5], sig=r[6])
    if len(r) > 7:
        rec["fix"] = r[7]
    return rec


def jac3(A, wf, F3, r1=R1, hrel=1e-4):
    """J_3 = d r_3 / d v at v = (-2 Im F_3, 2 Re F_3) by central differences at the step hrel |v| (the step of
    argcount's _refine3), the 2 x 2 block of the residual's last two rows; max |Y| of the path of the residual at v"""
    I = AC._probe_inner_np()
    v = np.array([-2 * F3.imag, 2 * F3.real])
    h = hrel * max(float(np.abs(v).max()), 1e-3)
    J = np.column_stack([(AC._res3(I, A, wf, v + h * e, r1) - AC._res3(I, A, wf, v - h * e, r1))[2:] / (2 * h)
                         for e in np.eye(2)])
    r = AC._res3(I, A, wf, v, r1)
    return J, float(np.abs(r[2:]).max()), float(AC._PATH.get("ymax", float("nan")))


def jac_stats(A, wf, F3, r1=R1):
    """det J_3, singular values of J_3 (at two difference steps, as a check of the noise), |r_3|, max |Y|"""
    J, r3, ym = jac3(A, wf, F3, r1)
    J2, _, _ = jac3(A, wf, F3, r1, hrel=1e-3)
    sv = np.linalg.svd(J, compute_uv=False)
    sv2 = np.linalg.svd(J2, compute_uv=False)
    return dict(det=float(np.linalg.det(J)), det_h1e3=float(np.linalg.det(J2)), smin=float(sv[1]), smax=float(sv[0]),
                smin_h1e3=float(sv2[1]), smax_h1e3=float(sv2[0]), r3=r3, ymax_path=ym)


def follow_row(A_start, wf, F3_start, direction, h0, hmin, amax, dF3, log, r1=R1):
    """follow the root of S_3 from (A_start, wf) in A (direction +-1): the step h is halved while the solve has no
    value or lands more than dF3 from the previous root; ends at the first step below hmin, or at amax from the start.
    Returns the list of points (valued, with jac_stats), and the end cause"""
    pts, A, F3, h = [], A_start, F3_start, h0
    while True:
        An = round(A + direction * h, 7)
        if abs(An - A_start) > amax + 1e-9:
            return pts, "amax"
        rec = solve(An, wf, (F3.real, F3.imag), r1)
        ok = AC.Multiplier.valued3(rec) and math.isfinite(rec["F3re"])
        F3n = complex(rec["F3re"], rec["F3im"]) if ok else None
        jump = abs(F3n - F3) if ok else float("nan")
        if ok and jump <= dF3:
            st = jac_stats(An, wf, F3n, r1)
            rec.update(st, step=h, jump=jump)
            pts.append(rec)
            log(f"  wf {wf:.8f} A {An:.7f}: F3 {F3n:.6f}, |dF3| {jump:.4f}, det J_3 {st['det']:.4g}, smin {st['smin']:.4g},"
                f" smax {st['smax']:.4g}, max|Y| {st['ymax_path']:.4g}, |r3| {st['r3']:.2g}")
            A, F3 = An, F3n
            h = min(h0, 2 * h)
            continue
        cause = "no value" if not ok else f"left the root by {jump:.4f}"
        log(f"  wf {wf:.8f} A {An:.7f}: {cause} (step {h:.5f}); " + AC.Multiplier(3, None, 1).note(rec))
        pts.append(dict(A=An, wf=wf, valued=False, cause=cause, step=h, rec=rec))
        h /= 2
        if h < hmin:
            return pts, cause


def edge_root(path, w, A=A0):
    rows = [json.loads(l) for l in open(path) if l.strip()]
    r = [x for x in rows if abs(x["A"] - A) < 1e-9 and abs(x["wf"] - w) < 1e-9][-1]
    assert AC.Multiplier.valued3(r), (path, w)
    return complex(r["F3re"], r["F3im"])


def diag_one(job):
    """one row, both directions, from the L root of the map at (A0, wf)"""
    wf, Lpath, h0, hmin, amax, dF3 = job
    out = []
    F3 = edge_root(Lpath, wf)
    t = time.time()
    msgs = []
    log = lambda s: (msgs.append(s), print(s, flush=True))
    st = jac_stats(A0, wf, F3)
    log(f"  wf {wf:.8f} A {A0:.7f}: start, F3 {F3:.6f}, det J_3 {st['det']:.4g}, smin {st['smin']:.4g}, max|Y| {st['ymax_path']:.4g}")
    out.append(dict(A=A0, wf=wf, F3re=F3.real, F3im=F3.imag, dir=0, **st))
    ends = {}
    for d in (-1, +1):
        pts, why = follow_row(A0, wf, F3, d, h0, hmin, amax, dF3, log)
        for p in pts:
            p["dir"] = d
            out.append(p)
        ends[d] = why
    return dict(wf=wf, points=out, ends=ends, cpu=time.time() - t)


def diag(a):
    from raw_out import require_raw
    out = os.path.join(a.out, "diag_detj3.jsonl")
    require_raw(out, allow=a.allow_unraw)
    os.makedirs(a.out, exist_ok=True)
    rows = [float(x) for x in a.rows.split(",")]
    jobs = [(w, os.path.join(a.maps, "m3", "points_M3_r0.249_L.jsonl"), a.h0, a.hmin, a.amax, a.dF3)
            for w in rows]
    if a.procs > 1:
        import multiprocessing as mp_
        with mp_.get_context("spawn").Pool(min(a.procs, len(jobs))) as pool:
            res = pool.map(diag_one, jobs)
    else:
        res = list(map(diag_one, jobs))
    with open(out, "w") as fh:
        for r in res:
            fh.write(json.dumps(r) + "\n")
    for r in res:
        print(f"row wf {r['wf']:.8f}: {len(r['points'])} points, ends {r['ends']}, {r['cpu']:.0f} s")
    return 0


def main():
    sys.path.append(os.path.join(HERE, "..", "..", "hp"))
    from raw_out import FLAG, HELP
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", nargs="?", choices=["diag"])
    ap.add_argument("--out", default=None)
    ap.add_argument("--maps", default=None, help="the jump_width folder (its m3/ holds the L and R roots at A0)")
    ap.add_argument("--rows", default="0.23154321,0.24404321")
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--h0", type=float, default=0.008)
    ap.add_argument("--hmin", type=float, default=2e-4)
    ap.add_argument("--amax", type=float, default=0.1)
    ap.add_argument("--dF3", type=float, default=0.02)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument(FLAG, action="store_true", help=HELP)
    ap.add_argument("--mutate", default=None)
    a = ap.parse_args()
    if a.mode == "diag":
        return diag(a)
    ap.error("a mode or --selftest")


if __name__ == "__main__":
    sys.exit(main())
