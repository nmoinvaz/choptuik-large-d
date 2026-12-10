#!/usr/bin/env python3
"""The doubled complex system on the staircase storage (#1236 S9): the f64 staircase LU of `Solver.factor_block_c`,
refined by double-double residuals, against the dense double-double LU of `Solver.factor_c`.

    python3 hp/s9_check.py [--M=32] [--tests=A,B,C] [--out=DIR] [--res=DIR] [--eta=0.01]

  A  one solve: the staircase solve of b = -dF/dD (and of i b, rotated) against the dense double-double solve, whole
     vector and per 8M block, lanes Dtn<4> (dd base) and Fu; controls S1 (Delta copies untied), S2 (a phase row dropped,
     refused by multishoot), S3 (the second phase row on the wrong indices), S4 (one pivot scaled by 1 + 1e-6)
  B  refined: x_k = x_{k-1} + staircase_solve(b - J x_{k-1}), J x in double-double from the dense matrix, against the dense
     solve; the number of refinements to 3x the dense solve's own forward error (solve(i b) against i solve(b))
  C  Newton on the staircase (f64 J rebuilt each step, double-double residual) from the lifted real state to Im D = eta,
     against the dense double-double Newton's stored state and history

The thresholds are those of the stage's criteria.md (S9), written before the first run.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("DSS_SOLVER_DIR", os.path.normpath(os.path.join(HERE, "..", "solver")))
from multidouble import dd_add, dd_matvec, dd_norm  # noqa: E402

import complexd as cd  # noqa: E402
import complexd_check as cc  # noqa: E402

LANES = {"Dtn4": dict(tangents=4, dd_base=True), "Fu": dict(tangents=1, dd_base=False)}
BOUND_A = {"Dtn4": 1e-5, "Fu": 3e-4}
MUT = {"S1": 2, "S2": 3, "S3": 4, "S4": 1}  # model::MUT_LINK, BMUT_DROP_ROW, BMUT_PHASE_INDEX, MUT_PIVOT
OUT, RES, ETA = ".", ".", 0.01
LOG = {}


def rel(ah, al, bh, bl):
    return cc.rel(ah, al, bh, bl)


def blk(s, ch, cl, eta, lane="Dtn4", mut=0):
    """factor in block storage; the seconds of the call and of its parts (the columns are formed in the call, untimed
    by the fill and the factorization)"""
    t0 = time.time()
    fill, fact, nbytes, pmin, pmax = s.factor_block_c(ch, cl, eta, 0.0, block_mutate=mut, **LANES[lane])
    wall = time.time() - t0
    return dict(wall=wall, fill=fill, factor=fact, cols=wall - fill - fact, bytes=nbytes, pmin=pmin, pmax=pmax)


def rhs(s, ch, cl, eta):
    """-dF/dD along the real direction at the state: the order-1 right-hand side of the series"""
    Hs, Ls = s.residual_jet_c([ch], [cl], 2, eta, 0.0, 0, 0)
    return -np.asarray(Hs[1]), -np.asarray(Ls[1])


def block_rel(s, M, xh, xl, rh, rl):
    """the worst per-block relative difference, the blocks of the doubled state (the tail pair included)"""
    bl, tail = cd.blocks(s, M)
    worst = 0.0
    for a, b in bl + [(tail, tail + 2)]:
        worst = max(worst, rel(xh[a:b], xl[a:b], rh[a:b], rl[a:b]))
    return worst


def newton_blk(s, ch, cl, eta, lane="Dtn4", mut=0, max_it=10):
    """Newton on the staircase: each step the f64 staircase solve of the double-double residual, J rebuilt at the
    state; stops at the floor (a step cutting |dz| by less than 10x, with |dz|/|z| <= 1e-12) or at max_it"""
    zh, zl = np.array(ch, dtype=float), np.array(cl, dtype=float)
    hist, times = [], []
    for _ in range(max_it):
        try:
            t = blk(s, zh, zl, eta, lane, mut)
        except ValueError as err:  # a control's wrong system can make the factorization itself fail: recorded, not hidden
            print(f"    step {len(hist) + 1}: factorization refused: {err}", flush=True)
            return zh, zl, hist, float("nan"), times
        fh, fl = s.residual_c(zh, zl, eta, 0.0)
        t0 = time.time()
        dh, dl = s.lu_solve(-np.asarray(fh), -np.asarray(fl))
        t["solve"] = time.time() - t0
        r = float(dd_norm(dh, dl) / dd_norm(zh, zl))
        hist.append((float(dd_norm(fh, fl)), r))
        times.append(t)
        zh, zl = dd_add(zh, zl, dh, dl)
        if len(hist) > 1 and r > hist[-2][1] / 10 and r <= 1e-12:
            break
    fh, fl = s.residual_c(zh, zl, eta, 0.0)
    return zh, zl, hist, float(dd_norm(fh, fl)), times


def dense_ref(s, M, ch, cl, eta):
    """the dense double-double solves of b and i b at the state, the dense matrix, and the dense solve's forward error"""
    if "dense" in LOG:
        return LOG["dense"]
    t0 = time.time()
    Jh, Jl = s.jacobian_c(ch, cl, eta, 0.0)
    t_jac = time.time() - t0
    t0 = time.time()
    t_parts = s.factor_c(ch, cl, eta, 0.0)
    t_fact = time.time() - t0
    bh, bl = rhs(s, ch, cl, eta)
    # i b is the order-1 right-hand side of the imaginary direction (rows are in the residual layout, not the unknowns')
    Hs, Ls = s.residual_jet_c([ch], [cl], 2, eta, 0.0, 1, 0)
    ih, il = -np.asarray(Hs[1]), -np.asarray(Ls[1])
    t0 = time.time()
    xh, xl = s.lu_solve(bh, bl)
    t_solve = time.time() - t0
    yh, yl = s.lu_solve(ih, il)
    zh, zl = cd.rotate(xh, xl, s, M)
    cr = rel(yh, yl, zh, zl)
    print(f"  dense: jacobian {t_jac:.1f} s, factor_c (jacobian again + LU) {t_fact:.1f} s (returned {t_parts}), one solve {t_solve:.4f} s; forward error cr {cr:.3e}", flush=True)
    LOG["dense"] = dict(Jh=Jh, Jl=Jl, b=(bh, bl), bi=(ih, il), x=(np.asarray(xh), np.asarray(xl)), xi=(np.asarray(yh), np.asarray(yl)), cr=cr)
    LOG["time_dense"] = dict(jacobian=t_jac, factor_c=t_fact, solve=t_solve)
    return LOG["dense"]


def t_A(s, M, ch, cl):
    d = dense_ref(s, M, ch, cl, ETA)
    ok = True
    res = {}
    for lane in LANES:
        t = blk(s, ch, cl, ETA, lane)
        t0 = time.time()
        x = s.lu_solve(*d["b"])
        t["solve"] = time.time() - t0
        xi = s.lu_solve(*d["bi"])
        e = rel(*x, *d["x"])
        ei = rel(*xi, *d["xi"])
        eb = max(block_rel(s, M, *x, *d["x"]), block_rel(s, M, *xi, *d["xi"]))
        res[lane] = dict(whole=e, whole_i=ei, block=eb, timing=t)
        good = max(e, ei, eb) < BOUND_A[lane]
        ok &= good
        print(f"  A {lane}: whole {e:.3e}, i b {ei:.3e}, worst block {eb:.3e} (bound {BOUND_A[lane]:.0e}); fill {t['fill']:.4f} s, factor {t['factor']:.4f} s, columns {t['cols']:.2f} s, solve {t['solve']:.4f} s, {t['bytes'] / 2**30:.4f} GiB, pivots {t['pmin']:.2e}..{t['pmax']:.2e}", flush=True)
    LOG["A"] = res
    clean = res["Dtn4"]["whole"]
    for name in ("S1", "S3", "S4"):
        t = blk(s, ch, cl, ETA, "Dtn4", MUT[name])
        x = s.lu_solve(*d["b"])
        e = rel(*x, *d["x"])
        res[name] = e
        fires = e > 1e-3 if name != "S4" else e > 1e-5
        print(f"  A control {name} (block_mutate {MUT[name]}): {e:.3e} (fires above {'1e-3' if name != 'S4' else '1e-5'}: {fires})", flush=True)
        ok &= fires
    try:
        blk(s, ch, cl, ETA, "Dtn4", MUT["S2"])
        print("  A control S2: NOT refused", flush=True)
        res["S2"] = "not refused"
        ok = False
    except ValueError as err:
        res["S2"] = str(err)
        refused = "2 globals and 1 rows" in str(err)
        print(f"  A control S2: refused: {err} (names 2 globals and 1 rows: {refused})", flush=True)
        ok &= refused
    return cc.check("A", ok, f"clean Dtn4 {clean:.3e}, bounds {BOUND_A}, controls S1-S4 fire")


def t_B(s, M, ch, cl, kmax=8):
    d = dense_ref(s, M, ch, cl, ETA)
    bound = 3 * d["cr"]
    ok = True
    res = {}
    for lane in LANES:
        blk(s, ch, cl, ETA, lane)
        x = s.lu_solve(*d["b"])
        diffs = [rel(*x, *d["x"])]
        for _ in range(kmax):
            yh, yl = dd_matvec(d["Jh"], d["Jl"], x[0], x[1])
            rh, rl = dd_add(d["b"][0], d["b"][1], -np.asarray(yh), -np.asarray(yl))
            dx = s.lu_solve(rh, rl)
            x = dd_add(x[0], x[1], dx[0], dx[1])
            diffs.append(rel(*x, *d["x"]))
            if diffs[-1] <= bound:
                break
        k = next((i for i, v in enumerate(diffs) if v <= bound), None)
        res[lane] = dict(diffs=diffs, steps=k, bound=bound)
        print(f"  B {lane}: differences after 0..{len(diffs) - 1} refinements {['%.2e' % v for v in diffs]}; bound {bound:.2e} (3 x cr {d['cr']:.2e}); refinements to the bound: {k}", flush=True)
        ok &= k is not None and k <= 5
    blk(s, ch, cl, ETA, "Dtn4", MUT["S4"])
    x = s.lu_solve(*d["b"])
    diffs = [rel(*x, *d["x"])]
    for _ in range(kmax):
        yh, yl = dd_matvec(d["Jh"], d["Jl"], x[0], x[1])
        rh, rl = dd_add(d["b"][0], d["b"][1], -np.asarray(yh), -np.asarray(yl))
        dx = s.lu_solve(rh, rl)
        x = dd_add(x[0], x[1], dx[0], dx[1])
        diffs.append(rel(*x, *d["x"]))
        if diffs[-1] <= bound:
            break
    res["S4"] = dict(diffs=diffs, steps=next((i for i, v in enumerate(diffs) if v <= bound), None))
    print(f"  B control S4 (not in the written B rule; added after A's S4): differences {['%.2e' % v for v in diffs]}; refinements to the bound: {res['S4']['steps']} (clean {[res[x_]['steps'] for x_ in LANES]})", flush=True)
    LOG["B"] = res
    return cc.check("B", ok, f"refinements to the bound {[res[x]['steps'] for x in res]} (<= 5)")


def t_C(s, M, zh, zl):
    path = os.path.join(OUT, f"complexd_cstate_M{M}_eta{ETA}.npz")
    dense = np.load(path) if os.path.exists(path) else None
    ch, cl = cd.lift(s, zh, zl)
    t0 = time.time()
    zh1, zl1, hist, f_end, times = newton_blk(s, ch, cl, ETA)
    print(f"  C Dtn4: {len(hist)} steps, {time.time() - t0:.0f} s; |F| {['%.1e' % h[0] for h in hist]}; |dz|/|z| {['%.2e' % h[1] for h in hist]}; final |F| {f_end:.2e}", flush=True)
    ok = len(hist) <= 10 and f_end <= 1e-29
    res = dict(hist=hist, f_end=f_end, times=times)
    if dense is not None:
        dh = [tuple(h) for h in dense["hist"]]
        e = rel(zh1, zl1, dense["zh"], dense["zl"])
        print(f"  C dense sequence |dz|/|z| {['%.2e' % h[1] for h in dh]}; final state against the dense one {e:.3e} (bound 1e-26)", flush=True)
        agree = [abs(a[1] / b[1] - 1) for a, b in zip(hist, dh) if b[1] > 1e-18]
        print(f"  C early |dz| agreement with the dense one: {['%.1e' % v for v in agree]} (bound 1e-4)", flush=True)
        ok &= e <= 1e-26 and all(v <= 1e-4 for v in agree)
        res["final_vs_dense"] = e
        res["early"] = agree
    LOG["C"] = res
    for name in ("S3", "S4"):
        t0 = time.time()
        _, _, mh, mf, _ = newton_blk(s, ch, cl, ETA, "Dtn4", MUT[name])
        conv = bool(mf <= 1e-29) and len(mh) < 10
        print(f"  C control {name}: {len(mh)} steps, final |F| {mf:.2e}, converged {conv}, {time.time() - t0:.0f} s", flush=True)
        res[name] = dict(steps=len(mh), f_end=mf)
        ok &= (not conv) if name == "S3" else len(mh) > len(hist)
    return cc.check("C", ok, f"{len(hist)} steps, final |F| {f_end:.2e}")


def main():
    global OUT, RES, ETA
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    M = int(opts.get("M", 32))
    tests = opts.get("tests", "A,B,C").split(",")
    OUT = opts.get("out", ".")
    RES = opts.get("res", ".")
    ETA = float(opts.get("eta", ETA))
    cc.OUT = OUT
    s, zh, zl = cc.fixture(M, OUT)
    print(f"complex_len {s.complex_len()}, M {M}, eta {ETA}", flush=True)
    path = os.path.join(OUT, f"complexd_cstate_M{M}_eta{ETA}.npz")
    if os.path.exists(path):
        d = np.load(path)
        ch, cl = d["zh"], d["zl"]
    else:
        # no dense state at this size: the staircase Newton makes it (its own end state is then the reference of A and B)
        lh, ll = cd.lift(s, zh, zl)
        ch, cl, hist, f_end, _ = newton_blk(s, lh, ll, ETA)
        print(f"  state by the staircase Newton: {len(hist)} steps, final |F| {f_end:.2e}", flush=True)
        np.savez(path, zh=ch, zl=cl, hist=np.array(hist))
    res = {}
    for t in tests:
        t0 = time.time()
        res[t] = {"A": t_A, "B": t_B}[t](s, M, ch, cl) if t in "AB" else t_C(s, M, zh, zl)
        print(f"  ({t}: {time.time() - t0:.0f} s)", flush=True)
    LOG.pop("dense", None)
    json.dump(LOG, open(os.path.join(RES, f"s9_M{M}.json"), "w"), indent=1, default=float)
    sys.exit(0 if all(res.values()) else 1)


if __name__ == "__main__":
    main()
