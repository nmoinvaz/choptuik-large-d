#!/usr/bin/env python3
"""The doubled complex system on the staircase storage (#1236 S9): the f64 staircase LU of `Solver.factor_block_c`,
refined by double-double residuals, against the dense double-double LU of `Solver.factor_c`.

    python3 hp/s9_check.py [--M=32] [--tests=R,A,B,C,D] [--out=DIR] [--res=DIR] [--eta=0.01] [--state=NPZ] [--threads=8]

  A  one solve: the staircase solve of b = -dF/dD (and of i b, rotated) against the dense double-double solve, whole
     vector and per 8M block, lanes Dtn<4> (dd base) and Fu; controls S1 (Delta copies untied), S2 (a phase row dropped,
     refused by multishoot), S3 (the second phase row on the wrong indices), S4 (one pivot scaled by 1 + 1e-6)
  B  refined: x_k = x_{k-1} + staircase_solve(b - J x_{k-1}), J x in double-double from the dense matrix, against the dense
     solve; the number of refinements to 3x the dense solve's own forward error (solve(i b) against i solve(b))
  C  Newton on the staircase (f64 J rebuilt each step, double-double residual) from the lifted real state to Im D = eta,
     against the dense double-double Newton's stored state and history

  R  (stored states) the doubled residual of the lifted real state at Im D = 0 is the real residual
  D  the dense double-double Newton step at C's state is at the floor, and the same LU sees a planted offset of the state
  KS (stored states, S13) K and C1 on one saved set of columns (--kfile, keyed by the plan's and the state's hashes), for each
     factor in --kvars (f64; the eqN scaling variants need a build with the scaled solve); --kref checks the f64 variant
     against an earlier run's json
  KD2 (S16 step 2) the double-double staircase factor (`factor_dd_c`) of the dd blocks against a dense dd solve, with the
     controls gdefect and lo (--gdefect=1 or --lo=1 makes the factor under test the control: the run must exit 1)
  ND (S16 step 6, stored states) Newton at complex D with the dd staircase solve from the stored real state, against the
     forecast --fc_re --fc_im --fc_err of Delta; --legs=e1,e2 (Im D), --nterms, --conj=1, --mutate=1 (the forecast moved by 3
     errors) or 2 (the eta = 0 comparison fed 1e-20): the run must exit 1
  KD (stored states, after S13) the f64 factor of the saved K refined with b - K x, K x formed from the same f64 columns in
     double-double (--kfile, --kref the S13 json for the jet path's numbers); then |K dx - J_jet dx| / |J_jet dx| for the
     first correction dx (and for x0 with --jetvecs=2); --kdense=1 (small M) plants the dd matvec against the dense matrix

The thresholds are those of the stage's criteria.md (S9), written before the first run.
"""
import hashlib
import json
import os
import resource
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("DSS_SOLVER_DIR", os.path.normpath(os.path.join(HERE, "..", "solver")))
from multidouble import dd_add, dd_axpy, dd_dot, dd_matvec, dd_norm, dd_scale, dd_solve  # noqa: E402

import complexd as cd  # noqa: E402
import complexd_check as cc  # noqa: E402

LANES = {"Dtn4": dict(tangents=4, dd_base=True), "Fu": dict(tangents=1, dd_base=False)}
BOUND_A = {"Dtn4": 1e-5, "Fu": 3e-4}
# model::MUT_LINK, BMUT_DROP_ROW, BMUT_PHASE_INDEX, BMUT_ROW_SCALE. S4 is an input fault: one row of the middle block
# times 1 + S4_SCALE before the factorization (it was multidouble's StaircaseControl::Pivot, 1 + 1e-6 on one pivot, which
# the clean factor's own error hides at M 96)
MUT = {"S1": 2, "S2": 3, "S3": 4, "S4": 5}
PLAN_HASH = "none"  # the plan of the state `stored` read, hashed (the key of a saved K)
OUT, RES, ETA, CPART, S4_SCALE, CMAX = ".", ".", 0.01, "all", 1e-2, 10
DMUT = 1.0  # D's control: the state is offset by DMUT e while the step is compared with e (--dmut=1.05)
LOG = {}


def rel(ah, al, bh, bl):
    return cc.rel(ah, al, bh, bl)


def blk(s, ch, cl, eta, lane="Dtn4", mut=0):
    """factor in block storage; the seconds of the call and of its parts (the columns are formed in the call, untimed
    by the fill and the factorization)"""
    t0 = time.time()
    fill, fact, nbytes, pmin, pmax = s.factor_block_c(ch, cl, eta, 0.0, block_mutate=mut, fault=S4_SCALE, **LANES[lane])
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


def newton_blk(s, ch, cl, eta, lane="Dtn4", mut=0, max_it=10, fault_unused=None):
    """Newton on the staircase: each step the f64 staircase solve of the double-double residual, J rebuilt at the
    state; stops at the floor (a step cutting |dz| by less than 10x, with |dz|/|z| <= 1e-12) or at max_it"""
    zh, zl = np.array(ch, dtype=float), np.array(cl, dtype=float)
    hist, times = [], []
    for _ in range(max_it):
        if os.environ.get("S9_DUMP"):  # the state entering each step, kept for a refused factorization
            np.savez(os.path.join(os.environ["S9_DUMP"], f"newton_{lane}_{mut}_step{len(hist) + 1}.npz"), zh=zh, zl=zl)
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
        fn = float(dd_norm(fh, fl))
        hist.append((fn, r))
        times.append(t)
        # a full step can land where a segment's integration overflows (M 96: NaN residual): halve it until the residual
        # is finite and smaller, except at the floor where the residual only fluctuates
        lam = 1.0
        while True:
            nh, nl = dd_add(zh, zl, lam * np.asarray(dh), lam * np.asarray(dl))
            gn = float(dd_norm(*s.residual_c(nh, nl, eta, 0.0)))
            if (np.isfinite(gn) and (gn < fn or fn <= 1e-25)) or lam <= 1 / 32:
                break
            lam /= 2
        t["lam"] = lam
        if lam != 1.0:
            print(f"    step {len(hist)}: full step rejected, scaled by {lam} (|F| there {gn:.2e}, before {fn:.2e})", flush=True)
        zh, zl = nh, nl
        if len(hist) > 1 and r > hist[-2][1] / 10 and r <= 1e-12:
            break
    fh, fl = s.residual_c(zh, zl, eta, 0.0)
    return zh, zl, hist, float(dd_norm(fh, fl)), times


def dense_ref(s, M, ch, cl, eta, need_J=False):
    """the dense double-double solves of b and i b at the state, the dense forward error, and with need_J the dense
    matrix. The solves are cached in OUT (`s9_dense_M<M>_eta<eta>.npz`) so that a later run needs no dense LU;
    D is the dense Newton step at the state and, as its control, the same LU applied at the state offset by 1e-10"""
    cache = os.path.join(OUT, f"s9_dense_M{M}_eta{eta}.npz")
    if "dense" not in LOG:
        if os.path.exists(cache):
            c = np.load(cache)
            LOG["dense"] = dict(b=(c["bh"], c["bl"]), bi=(c["ih"], c["il"]), x=(c["xh"], c["xl"]), xi=(c["yh"], c["yl"]),
                                cr=float(c["cr"]), dz=float(c["dz"]), dz_off=float(c["dz_off"]), off=float(c["off"]))
            LOG["time_dense"] = json.loads(str(c["times"]))
            print(f"  dense solves from {cache}: cr {LOG['dense']['cr']:.3e}", flush=True)
        else:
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
            fh, fl = s.residual_c(ch, cl, eta, 0.0)
            gh, gl = s.lu_solve(-np.asarray(fh), -np.asarray(fl))
            dz = float(dd_norm(gh, gl) / dd_norm(ch, cl))
            e = np.random.default_rng(1236).uniform(-1, 1, len(ch)) * 1e-10 * float(dd_norm(ch, cl)) / np.sqrt(len(ch))
            oh, ol = dd_add(ch, cl, DMUT * e, np.zeros_like(e))
            fh, fl = s.residual_c(oh, ol, eta, 0.0)
            gh, gl = s.lu_solve(-np.asarray(fh), -np.asarray(fl))
            # the step at the offset state, against the offset: -e exactly when J is the Jacobian there
            sh, sl = dd_add(gh, gl, e, np.zeros_like(e))
            dz_off = float(dd_norm(gh, gl) / np.abs(e).max())
            off = float(dd_norm(sh, sl) / np.abs(e).max())
            print(f"  dense: factor_c (jacobian + LU) {t_fact:.1f} s (returned {t_parts}), one solve {t_solve:.4f} s; forward error cr {cr:.3e}", flush=True)
            LOG["dense"] = dict(b=(bh, bl), bi=(ih, il), x=(np.asarray(xh), np.asarray(xl)), xi=(np.asarray(yh), np.asarray(yl)), cr=cr, dz=dz, dz_off=dz_off, off=off)
            LOG["time_dense"] = dict(factor_c=t_fact, solve=t_solve)
            np.savez(cache, bh=bh, bl=bl, ih=ih, il=il, xh=xh, xl=xl, yh=yh, yl=yl, cr=cr, dz=dz, dz_off=dz_off, off=off,
                     times=json.dumps(LOG["time_dense"]))
    d = LOG["dense"]
    if need_J and "Jh" not in d:
        t0 = time.time()
        d["Jh"], d["Jl"] = s.jacobian_c(ch, cl, eta, 0.0)
        LOG["time_dense"]["jacobian"] = time.time() - t0
        print(f"  dense: jacobian {LOG['time_dense']['jacobian']:.1f} s", flush=True)
    return d


def t_D(s, M, ch, cl):
    """the dense Newton step at the state of C is at the floor (|dz|/|z| <= 1e-25), and the same LU applied at the state
    offset by e (|e| = 1e-10 |z| / sqrt(n)) returns -e to 1e-6: |dz|/|e| within 1% of 1 (the control: a step that cannot see e)"""
    d = dense_ref(s, M, ch, cl, ETA)
    ok = d["dz"] <= 1e-25 and abs(d["dz_off"] - 1) < 1e-2
    print(f"  D: dense step at the state |dz|/|z| {d['dz']:.3e} (bound 1e-25); at the offset state |dz|/|e| {d['dz_off']:.6f}, |dz + e|/|e| {d['off']:.2e}", flush=True)
    return cc.check("D", ok, f"|dz|/|z| {d['dz']:.3e} <= 1e-25; control |dz|/|e| {d['dz_off']:.4f} within 1% of 1")


def t_D2(s, M, ch, cl):
    """the dense LU at the state applied at the state offset by e (|e| = r |z| / sqrt(n), seeded random direction) must
    return -e to O(|e|): D's offset at r = 1e-10 was not in the linear range at M 96 (the quadratic term of F times the
    inverse of J is of order 1), so r = 1e-12, 1e-13, 1e-14: |dz + e| / |e| must fall with r and be below 1e-2 at the last"""
    from multidouble import dd_add as add
    s.factor_c(ch, cl, ETA, 0.0)
    u = np.random.default_rng(1236).uniform(-1, 1, len(ch))
    out, ok = [], True
    for r in (1e-10, 1e-12, 1e-13, 1e-14):
        e = u * r * float(dd_norm(ch, cl)) / np.sqrt(len(ch))
        oh, ol = add(ch, cl, e, np.zeros_like(e))
        fh, fl = s.residual_c(oh, ol, ETA, 0.0)
        gh, gl = s.lu_solve(-np.asarray(fh), -np.asarray(fl))
        sh, sl = add(gh, gl, e, np.zeros_like(e))
        out.append((r, float(dd_norm(gh, gl) / np.abs(e).max()), float(dd_norm(sh, sl) / np.abs(e).max())))
        print(f"  D2 r {r:.0e}: |dz|/|e| {out[-1][1]:.6f}, |dz + e|/|e| {out[-1][2]:.3e}", flush=True)
    errs = [o[2] for o in out]
    ok = all(b < a for a, b in zip(errs, errs[1:])) and errs[-1] < 1e-2
    LOG["D2"] = out
    return cc.check("D2", ok, f"|dz + e|/|e| {['%.1e' % v for v in errs]} falls with r, last below 1e-2")


def t_R(s, M, zh, zl):
    """at real D the doubled residual of the lifted state is the real residual: its [re | im] blocks are (F_real block, 0)
    with the two extra rows (F_real extra, 0); the norms agree, and the control (Im D = eta) differs"""
    Fh, Fl = (np.asarray(v) for v in s.residual(zh, zl))
    ch, cl = cd.lift(s, zh, zl)
    Gh, Gl = (np.asarray(v) for v in s.residual_c(ch, cl, 0.0, 0.0))
    nb = (len(Fh) - 1) // (4 * M)
    Eh, El = np.zeros(len(Gh)), np.zeros(len(Gl))
    for i in range(nb):
        Eh[8 * M * i:8 * M * i + 4 * M], El[8 * M * i:8 * M * i + 4 * M] = Fh[4 * M * i:4 * M * (i + 1)], Fl[4 * M * i:4 * M * (i + 1)]
    Eh[8 * M * nb], El[8 * M * nb] = Fh[-1], Fl[-1]
    dh, dl = dd_add(Gh, Gl, -Eh, -El)
    nF, nG, diff = float(dd_norm(Fh, Fl)), float(dd_norm(Gh, Gl)), float(dd_norm(dh, dl))
    Hh, Hl = (np.asarray(v) for v in s.residual_c(ch, cl, ETA, 0.0))
    kh, kl = dd_add(Hh, Hl, -Eh, -El)
    ctl = float(dd_norm(kh, kl))
    print(f"  R: real |F| {nF:.3e}, doubled |F| {nG:.3e}, |F_c - lift(F)| {diff:.3e} (bound 1e-3 |F| = {1e-3 * nF:.1e}); control Im D = {ETA}: {ctl:.3e} (> 1e-6)", flush=True)
    LOG["R"] = dict(F_real=nF, F_c=nG, diff=diff, control=ctl, real_len=len(Fh), complex_len=len(Gh))
    return cc.check("R", diff <= 1e-3 * nF and ctl > 1e-6, f"|F_c - lift(F)| {diff:.3e} <= 1e-3 |F| {nF:.3e}; control {ctl:.3e}")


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
        line = 1e-3 if name != "S4" else 10 * clean  # S4: visible against the clean factor's own error
        fires = e > line
        print(f"  A control {name} (block_mutate {MUT[name]}): {e:.3e} (fires above {line:.1e}: {fires})", flush=True)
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
    d = dense_ref(s, M, ch, cl, ETA, need_J=True)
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
    """cpart: all (the default), main (the Newton, which saves the state when no dense one is stored), S3 or S4 (that
    control alone, against the step count of the saved main run): the parts only split a long run under a time cap"""
    path = os.path.join(OUT, f"complexd_cstate_M{M}_eta{ETA}.npz")
    dense = np.load(path) if os.path.exists(path) and "by" not in np.load(path).files else None
    ch, cl = cd.lift(s, zh, zl)
    ok, res = True, {}
    if CPART in ("all", "main"):
        t0 = time.time()
        zh1, zl1, hist, f_end, times = newton_blk(s, ch, cl, ETA)
        print(f"  C Dtn4: {len(hist)} steps, {time.time() - t0:.0f} s; |F| {['%.1e' % h[0] for h in hist]}; |dz|/|z| {['%.2e' % h[1] for h in hist]}; final |F| {f_end:.2e}; step scales {[t.get('lam') for t in times]}", flush=True)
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
        else:
            np.savez(path, zh=zh1, zl=zl1, hist=np.array(hist), by="staircase")
    else:
        hist = [tuple(h) for h in np.load(path)["hist"]]
        f_end = float("nan")
    LOG["C" if CPART in ("all", "main") else "C_" + CPART] = res
    for name in ("S3", "S4"):
        if CPART not in ("all", name):
            continue
        t0 = time.time()
        _, _, mh, mf, _ = newton_blk(s, ch, cl, ETA, "Dtn4", MUT[name], max_it=CMAX)
        conv = bool(mf <= 1e-29) and len(mh) < 10
        print(f"  C control {name}: {len(mh)} steps (main run {len(hist)}), final |F| {mf:.2e}, converged {conv}, {time.time() - t0:.0f} s", flush=True)
        res[name] = dict(steps=len(mh), f_end=mf)
        # S4: more steps than the clean run, or not at the floor after the clean run's count
        ok &= (not conv) if name == "S3" else (len(mh) > len(hist) or not (mf <= 1e-29))
    return cc.check(f"C[{CPART}]", ok, f"{len(hist)} steps, final |F| {f_end:.2e}")


def jx_residual(s, ch, cl, eta, xh, xl):
    """r = b - J x in double-double without a dense matrix, b = -dF/dD: the order-1 coefficient of F along z + t x
    is J x + dF/dD, so r is minus it"""
    Hs, Ls = s.residual_jet_c([ch, xh], [cl, xl], 2, eta, 0.0, 0, 0)
    return -np.asarray(Hs[1]), -np.asarray(Ls[1])


KFLOOR, KMAX, KCUT = 1e-22, 5, 10.0


def t_K(s, M, zh, zl, kmut="none", kclean=None, kdense=False, kpost=0.0):
    """Contraction of the f64 staircase factor refined against the double-double residual, no dense matrix (t5's
    ruling of 2026-12-10 21:00 UTC). At the lift (Im D = ETA): factor once, x0 = solve(b), then x += solve(b - J x)
    with J x from the order-1 jet. Pass: every refinement cuts |r|/|b| by at least KCUT until |r|/|b| <= KFLOOR, which
    is reached within KMAX refinements. The same factor gives the Newton step of C at the lift (C1): dz = solve(-F),
    halved down to 1/32 until |F| is finite and smaller; pass: |F1| <= |F0|/2 at a scale of at least 1/4.
    kmut: none, S3 or S4 (a control: it must make the clean pass rule fail or contract at least 10x worse than the
    clean run, kclean being the clean run's json). kpost > 0 (with kmut none) adds two controls that act after the
    factor, on its solves, so that they share it: refinement corrections times 1 - kpost (the contraction becomes
    kpost), and the Newton step of C1 times -1 (the residual rises). They test K's and C1's rules, not the factor."""
    ch, cl = cd.lift(s, zh, zl)
    t = blk(s, ch, cl, ETA, "Dtn4", 0 if kmut == "none" else MUT[kmut])
    print(f"  K factor: wall {t['wall']:.1f} s (fill {t['fill']:.2f}, columns {t['cols']:.1f}, factor {t['factor']:.2f}), {t['bytes'] / 2**30:.3f} GiB", flush=True)
    return k_after(s, ch, cl, t, kmut, kclean, kdense, kpost)


def k_after(s, ch, cl, t, kmut, kclean, kdense, kpost, lab=""):
    """what t_K does with the stored factor: the refinements (K) and the Newton step (C1). lab names the variant of a
    saved-columns run (t_KS) in the log, the json and the check"""
    bh, bl = rhs(s, ch, cl, ETA)
    nb = float(dd_norm(bh, bl))
    x = s.lu_solve(bh, bl)
    if kdense:  # planted check of the matrix-free residual against the dense matrix (small M only)
        Jh, Jl = s.jacobian_c(ch, cl, ETA, 0.0)
        yh, yl = dd_matvec(Jh, Jl, x[0], x[1])
        rh, rl = dd_add(bh, bl, -np.asarray(yh), -np.asarray(yl))
        mh, ml = jx_residual(s, ch, cl, ETA, x[0], x[1])
        d_ok = float(dd_norm(*dd_add(rh, rl, -mh, -ml)) / nb)
        xp = np.array(x[0]); xp[len(xp) // 3] *= 1 + 1e-9
        qh, ql = jx_residual(s, ch, cl, ETA, xp, x[1])
        d_bad = float(dd_norm(*dd_add(qh, ql, -mh, -ml)) / nb)
        print(f"  K planted: |r_jet - r_dense|/|b| {d_ok:.2e}; control (x[{len(xp) // 3}] x (1 + 1e-9)) moves r by {d_bad:.2e}", flush=True)
        if not (d_ok <= 1e-26 and d_bad > 1e-14):
            return cc.check("K", False, f"the jet residual disagrees with the dense one ({d_ok:.2e}) or the control is blind ({d_bad:.2e})")
    x0 = x

    def refine(gain):
        x, rn = x0, []
        for k in range(KMAX + 3):
            rh, rl = jx_residual(s, ch, cl, ETA, x[0], x[1])
            rn.append(float(dd_norm(rh, rl)) / nb)
            if rn[-1] <= KFLOOR:
                break
            dx = s.lu_solve(rh, rl)
            x = dd_add(x[0], x[1], gain * np.asarray(dx[0]), gain * np.asarray(dx[1]))
        cuts = [a / b if b > 0 else float("inf") for a, b in zip(rn, rn[1:])]
        nref = len(rn) - 1
        con = float(np.exp(np.mean(np.log([max(b / a, 1e-300) for a, b in zip(rn, rn[1:])])))) if len(rn) > 1 else float("nan")
        return rn, cuts, nref, con, bool(rn[-1] <= KFLOOR and nref <= KMAX and all(c >= KCUT for c in cuts))

    fh, fl = s.residual_c(ch, cl, ETA, 0.0)
    fn = float(dd_norm(fh, fl))
    dh0, dl0 = s.lu_solve(-np.asarray(fh), -np.asarray(fl))

    def c1step(sign):
        dh, dl = sign * np.asarray(dh0), sign * np.asarray(dl0)
        lam = 1.0
        while True:
            nh, nl = dd_add(ch, cl, lam * dh, lam * dl)
            gn = float(dd_norm(*s.residual_c(nh, nl, ETA, 0.0)))
            if (np.isfinite(gn) and gn < fn) or lam <= 1 / 32:
                break
            lam /= 2
        return gn, lam, bool(np.isfinite(gn) and gn <= fn / 2 and lam >= 0.25), float(dd_norm(dh, dl) / dd_norm(ch, cl))

    rn, cuts, nref, contraction, rule = refine(1.0)
    reached = rn[-1] <= KFLOOR
    print(f"  K {kmut}: |r|/|b| after 0..{nref} refinements {['%.2e' % v for v in rn]}; cut per refinement {['%.1e' % (1 / c) for c in cuts]}x; "
          f"contraction (geometric mean) {contraction:.2e}; floor {KFLOOR:.0e} reached: {reached} in {nref}; factor {t['factor']:.2f} s, columns {t['cols']:.1f} s, {t['bytes'] / 2**30:.3f} GiB", flush=True)
    gn, lam, c1, dz = c1step(1.0)
    print(f"  K C1: |F| {fn:.2e} -> {gn:.2e} at step scale {lam} (ratio {gn / fn:.2e}); |dz|/|z| {dz:.2e}; pass {c1}", flush=True)
    if kmut == "none" and kpost > 0:
        prn, pcuts, pnref, pcon, prule = refine(1.0 - kpost)
        print(f"  K post-factor control (corrections x {1.0 - kpost}): |r|/|b| {['%.2e' % v for v in prn]}; contraction {pcon:.2e} against clean {contraction:.2e} ({pcon / contraction:.1f}x); pass rule met: {prule}", flush=True)
        qn, qlam, qc1, _ = c1step(-1.0)
        print(f"  K post-factor control (C1 step x -1): |F| {fn:.2e} -> {qn:.2e} at step scale {qlam}; pass {qc1}", flush=True)
        LOG[f"K_post{lab}"] = dict(rn=prn, contraction=pcon, rule=prule, c1=dict(f1=qn, lam=qlam, pass_=qc1))
        post_ok = bool((pcon >= 10 * contraction or not prule) and not qc1)
        print(f"  K post-factor controls fire: {post_ok}", flush=True)
        if not post_ok:
            return cc.check("K[post]", False, "a post-factor control did not fire")
    LOG["K_" + (lab or kmut)] = dict(rn=rn, contraction=contraction, nref=nref, rule=bool(rule), c1=dict(f0=fn, f1=gn, lam=lam), time=t)
    if kmut == "none":
        return cc.check("K" + lab, bool(rule and c1), f"{nref} refinements, contraction {contraction:.2e}; C1 {fn:.2e} -> {gn:.2e}")
    clean = json.load(open(kclean))["K_none"] if kclean else None
    if kmut == "S3":
        fires = (not c1) or (not rule)
        return cc.check(f"K[S3]", fires, f"control fires: C1 pass {c1}, rule pass {rule}")
    worse = clean is not None and contraction >= 10 * clean["contraction"]
    print(f"  K control S4 (scale {S4_SCALE}): contraction {contraction:.2e} against clean {clean['contraction'] if clean else float('nan'):.2e}: {contraction / clean['contraction'] if clean else float('nan'):.1f}x; pass rule met: {rule}", flush=True)
    return cc.check("K[S4]", bool(worse or not rule), f"fires: contraction >= 10x clean {worse}, rule violated {not rule}")


def k_state_hash(ch, cl):
    return hashlib.sha256(np.ascontiguousarray(ch).tobytes() + np.ascontiguousarray(cl).tobytes()).hexdigest()


def k_refuse(have, want):
    """the reason a saved K is not the wanted one, or None: its plan, state, eta, lane and size must all be equal"""
    for key in ("M", "eta", "lane", "plan", "state"):
        if have.get(key) != want.get(key):
            return f"{key}: saved {have.get(key)}, wanted {want.get(key)}"
    return None


def k_save(path, blocks, meta):
    """K (the columns: one array per block, from `Solver.columns_c`) with the hashes that key it, uncompressed"""
    tmp = path + ".part.npz"
    np.savez(tmp, meta=np.array(json.dumps(dict(meta, nblocks=len(blocks)))), **{f"b{i}": b for i, b in enumerate(blocks)})
    os.replace(tmp, path)


def k_load(path, want):
    """the blocks of a saved K, or SystemExit when its hashes are not the wanted ones"""
    d = np.load(path)
    have = json.loads(str(d["meta"]))
    why = k_refuse(have, want)
    if why:
        sys.exit(f"{path} is not this run's K: {why}")
    return [d[f"b{i}"] for i in range(have["nblocks"])], have


def t_KS(s, M, zh, zl, kfile, kvars, kref=None):
    """K and C1 on one saved set of columns (S13): the columns are formed once and saved, or loaded when the file is
    this state's on this plan (a refusal control runs on every file), then each variant of the factor in turn:
    f64 (the factor of t_K), eqN (N passes of power-of-two row and column scaling before it, `Solver.factor_cols_c`).
    kref: the json of a run of t_K on the same state and plan; the f64 variant must reproduce its pivots and contraction
    to 1% (a check on the save and the load)."""
    ch, cl = cd.lift(s, zh, zl)
    want = dict(M=M, eta=ETA, lane="Dtn4", plan=PLAN_HASH, state=k_state_hash(ch, cl))
    cols_t = 0.0
    if kfile and os.path.exists(kfile):
        t0 = time.time()
        blocks, have = k_load(kfile, want)
        print(f"  KS: loaded {len(blocks)} blocks, {sum(b.nbytes for b in blocks) / 2**30:.3f} GiB, from {kfile} in {time.time() - t0:.0f} s", flush=True)
    else:
        t0 = time.time()
        blocks = s.columns_c(ch, cl, ETA, 0.0, **LANES["Dtn4"])
        cols_t = time.time() - t0
        print(f"  KS: columns {cols_t:.1f} s, {len(blocks)} blocks, {sum(b.nbytes for b in blocks) / 2**30:.3f} GiB", flush=True)
        if kfile:
            t0 = time.time()
            k_save(kfile, blocks, want)
            print(f"  KS: saved to {kfile} in {time.time() - t0:.0f} s", flush=True)
        have = dict(want, nblocks=len(blocks))
    # a K of another plan or another state must be refused
    for key in ("plan", "state"):
        why = k_refuse(have, dict(want, **{key: "0" * 64}))
        print(f"  KS control: a {key} that differs is refused: {why}", flush=True)
        if why is None:
            return cc.check("KS", False, f"a K with another {key} was not refused")
    ref = json.load(open(kref))["K_none"] if kref else None
    ok = True
    for v in kvars:
        eq = 0 if v == "f64" else int(v[2:])
        t0 = time.time()
        fill, fact, nbytes, pmin, pmax, r0, r1, c0, c1 = s.factor_cols_c(blocks, ETA, 0.0, equil=eq)
        t = dict(wall=time.time() - t0, fill=fill, factor=fact, cols=cols_t, bytes=nbytes, pmin=pmin, pmax=pmax, equil=eq,
                 ratio=pmax / pmin, row_exp=[r0, r1], col_exp=[c0, c1])
        print(f"  KS {v}: factor wall {t['wall']:.1f} s (fill {fill:.2f}, factor {fact:.2f}); pivots pmin {pmin:.3e}, pmax {pmax:.3e}, "
              f"ratio {pmax / pmin:.3e}; scale exponents rows {r0}..{r1}, columns {c0}..{c1}", flush=True)
        ok = bool(k_after(s, ch, cl, t, "none", None, False, 0.0, lab=v)) and ok
        if v == "f64" and ref:
            k = LOG["K_f64"]
            dp = [abs(t[x] / ref["time"][x] - 1) for x in ("pmin", "pmax")]
            dc = abs(k["contraction"] / ref["contraction"] - 1)
            same = bool(max(dp + [dc]) <= 0.01)
            print(f"  KS reload check: pivots differ by {dp[0]:.1e}, {dp[1]:.1e}, contraction by {dc:.1e} from {kref}: {'within 1%' if same else 'NOT within 1%'}", flush=True)
            LOG["KS_reload"] = dict(dpmin=dp[0], dpmax=dp[1], dcontraction=dc, ok=same)
            if not same:
                return cc.check("KS", False, "the f64 variant on the saved K does not reproduce the earlier run's pivots and contraction")
    return cc.check("KS", ok, f"variants {kvars}")


def t_KD(s, M, zh, zl, kfile, kref=None, kdense=False, jet_vecs=1, budget=1500.0):
    """Where the plateau of the jet refinement comes from (t5's order of 2026-12-11, after S13). The f64 factor of the
    saved K, refined with the residual b - K x formed from the same f64 columns in double-double
    (`Solver.matvec_cols_c`) instead of the jet's J x, for up to KMAX + 3 residuals: if it goes to the floor while the
    jet path (the json kref of t_KS) stalls, the f64 columns are the cause; if it stalls at the same level, the factor.
    Then |K dx - J dx| / |J dx| for dx the first correction of the K path (J dx from the jet, b minus its residual), and
    for x0 too while the elapsed time is under `budget`. kdense (small M): the dd matvec is planted against the dense
    matrix, and a control (one entry of K times 1 + 1e-6) must move it."""
    ch, cl = cd.lift(s, zh, zl)
    want = dict(M=M, eta=ETA, lane="Dtn4", plan=PLAN_HASH, state=k_state_hash(ch, cl))
    t_start = time.time()
    blocks, _ = k_load(kfile, want)
    fill, fact, nbytes, pmin, pmax, *_ = s.factor_cols_c(blocks, ETA, 0.0, equil=0)
    print(f"  KD: loaded {len(blocks)} blocks, factor {fill + fact:.1f} s, pivots pmin {pmin:.3e}, pmax {pmax:.3e}, ratio {pmax / pmin:.3e}", flush=True)
    bh, bl = rhs(s, ch, cl, ETA)
    nb = float(dd_norm(bh, bl))
    x0 = s.lu_solve(bh, bl)
    if kdense:
        Jh, Jl = s.jacobian_c(ch, cl, ETA, 0.0)
        yh, yl = dd_matvec(Jh, Jl, x0[0], x0[1])
        kh, kl = s.matvec_cols_c(blocks, x0[0], x0[1], ETA, 0.0)
        d_ok = float(dd_norm(*dd_add(kh, kl, -np.asarray(yh), -np.asarray(yl))) / dd_norm(yh, yl))
        bad = [np.array(b) for b in blocks]
        mid = bad[len(bad) // 2]
        mid[int(np.argmax(np.abs(mid)))] *= 1 + 1e-6
        qh, ql = s.matvec_cols_c(bad, x0[0], x0[1], ETA, 0.0)
        d_bad = float(dd_norm(*dd_add(qh, ql, -np.asarray(kh), -np.asarray(kl))) / dd_norm(kh, kl))
        print(f"  KD planted: |K x - J_dense x|/|J x| {d_ok:.2e} (f64 entries: expect about 1e-16 times a condition factor); "
              f"control (largest entry of a block x (1 + 1e-6)) moves K x by {d_bad:.2e}", flush=True)
        if not (d_ok <= 1e-11 and d_bad > 1e-12):
            return cc.check("KD", False, f"the dd matvec disagrees with the dense matrix ({d_ok:.2e}) or its control is blind ({d_bad:.2e})")
    x, rn, dx1, tt = x0, [], None, []
    for k in range(KMAX + 3):
        t0 = time.time()
        kh, kl = s.matvec_cols_c(blocks, x[0], x[1], ETA, 0.0)
        rh, rl = dd_add(bh, bl, -np.asarray(kh), -np.asarray(kl))
        rn.append(float(dd_norm(rh, rl)) / nb)
        print(f"  KD refinement {k}: |r|/|b| {rn[-1]:.3e} ({time.time() - t0:.0f} s)", flush=True)
        if rn[-1] <= KFLOOR:
            break
        dx = s.lu_solve(rh, rl)
        if dx1 is None:
            dx1 = (np.asarray(dx[0]), np.asarray(dx[1]))
        x = dd_add(x[0], x[1], np.asarray(dx[0]), np.asarray(dx[1]))
    con = float(np.exp(np.mean(np.log([max(b / a, 1e-300) for a, b in zip(rn, rn[1:])])))) if len(rn) > 1 else float("nan")
    ref = json.load(open(kref))["K_f64"] if kref else None
    print(f"  KD K path: |r|/|b| after 0..{len(rn) - 1} refinements {['%.2e' % v for v in rn]}; contraction (geometric mean) {con:.2e}; floor {KFLOOR:.0e} reached: {rn[-1] <= KFLOOR}", flush=True)
    if ref:
        print(f"  KD jet path (S13 f64, {kref}): {['%.2e' % v for v in ref['rn']]}; contraction {ref['contraction']:.2e}", flush=True)
    LOG["KD"] = dict(rn_K=rn, contraction_K=con, rn_jet=ref and ref["rn"], contraction_jet=ref and ref["contraction"],
                     pmin=pmin, pmax=pmax)
    # how far the f64 columns are from the dd jet, on the first correction of the K path and on x0
    for name, v in [("first correction", dx1), ("x0", (np.asarray(x0[0]), np.asarray(x0[1])))][:1 + (jet_vecs > 1)]:
        if v is None or (name == "x0" and time.time() - t_start > budget):
            continue
        t0 = time.time()
        kh, kl = s.matvec_cols_c(blocks, v[0], v[1], ETA, 0.0)
        rh, rl = jx_residual(s, ch, cl, ETA, v[0], v[1])
        jh, jl = dd_add(bh, bl, -rh, -rl)
        d = float(dd_norm(*dd_add(kh, kl, -np.asarray(jh), -np.asarray(jl))) / dd_norm(jh, jl))
        print(f"  KD |K x - J_jet x|/|J_jet x| for x = {name}: {d:.3e} (|x| {float(dd_norm(*v)):.3e}, |Jx| {float(dd_norm(jh, jl)):.3e}; jet {time.time() - t0:.0f} s)", flush=True)
        LOG["KD"]["kj_" + name.replace(" ", "_")] = d
    return cc.check("KD", True, f"K path {rn[0]:.2e} to {rn[-1]:.2e} in {len(rn) - 1} refinements, contraction {con:.2e}")


def t_KG(s, M, zh, zl, kfile, kdense=False, gdefect=False, gmut=0, resume=False, gdir=".", gmax=10):
    """GMRES on the jet operator J, right-preconditioned by the saved f64 factor of K (t5's order of 2026-12-11, after
    S14, where K's f64 columns were found to cap the jet refinement): A = J K^-1, J z = b - jx_residual(z), K^-1 =
    `Solver.lu_solve`. Start: x of the K path (b - K x, K's columns in dd, until |r|/|b| <= 1e-19). Arnoldi in dd (vectors
    of 2-norm |r0|, modified Gram-Schmidt twice, h in f64 from dd_dot), the least squares in f64, and after each iteration
    the residual V (e1 - H y) formed in dd without a jet. Stop: max-norm |r|/|b| <= 1e-12, gmax matvecs of J, or two
    iterations in a row that cut it by less than 2x. One more jet checks the final x against the estimate (a check, not
    a matvec). The state is saved after each iteration in gdir/gm_state.npz; resume continues from it.
    gdefect (a control, small M): the factor is of K with the largest entry of a middle block doubled, a rank-one defect
    that the refinement must not repair within 6 steps; the start is then x0 = K^-1 b. gmut=1 (a control): the matvec of
    the Arnoldi has its first eighth sign-flipped, so the final jet check must disagree with the estimate."""
    ch, cl = cd.lift(s, zh, zl)
    want = dict(M=M, eta=ETA, lane="Dtn4", plan=PLAN_HASH, state=k_state_hash(ch, cl))
    t_start = time.time()
    blocks, _ = k_load(kfile, want)
    fblocks = [np.array(b) for b in blocks] if gdefect else blocks
    if gdefect:
        mid = fblocks[len(fblocks) // 2]
        mid[int(np.argmax(np.abs(mid)))] *= 2.0
    fill, fact, nbytes, pmin, pmax, *_ = s.factor_cols_c(fblocks, ETA, 0.0, equil=0)
    print(f"  KG: loaded {len(blocks)} blocks, factor {fill + fact:.1f} s, pivots pmin {pmin:.3e}, pmax {pmax:.3e}, ratio {pmax / pmin:.3e}"
          f"{' (defect: a block entry x 2)' if gdefect else ''}", flush=True)
    meta = dict(M=M, eta=ETA, plan=PLAN_HASH, state=want["state"], gdefect=bool(gdefect), gmut=int(gmut))
    path = os.path.join(gdir, "gm_state.npz")
    st = None
    if resume and os.path.exists(path):
        d = np.load(path)
        if json.loads(str(d["meta"])) != meta:
            sys.exit(f"{path} is not this run's state")
        st = d

    def solve(vh, vl):
        r = s.lu_solve(vh, vl)
        return np.asarray(r[0]), np.asarray(r[1])

    def jv(vh, vl):
        rh, rl = jx_residual(s, ch, cl, ETA, vh, vl)
        yh, yl = dd_add(bh, bl, -rh, -rl)
        if gmut:
            yh, yl = yh.copy(), yl.copy()
            yh[:len(yh) // 8] *= -1
            yl[:len(yl) // 8] *= -1
        return yh, yl

    def nrm2(vh, vl):
        return float(np.sqrt(dd_dot(vh, vl, vh, vl)[0]))

    if st is None:
        bh, bl = rhs(s, ch, cl, ETA)
        bh, bl = np.asarray(bh), np.asarray(bl)
        x = x0 = solve(bh, bl)
        rnk = []
        for k in range(7 if gdefect else 6):
            kh, kl = s.matvec_cols_c(blocks, x[0], x[1], ETA, 0.0)
            rh, rl = dd_add(bh, bl, -np.asarray(kh), -np.asarray(kl))
            rnk.append(float(dd_norm(rh, rl)) / float(dd_norm(bh, bl)))
            if rnk[-1] <= 1e-19 or k == (6 if gdefect else 5):
                break
            dx = solve(rh, rl)
            x = dd_add(x[0], x[1], dx[0], dx[1])
        if gdefect:
            x = x0
        print(f"  KG K path against the factor (x0 = K^-1 b is the start in a control): |r|/|b| {['%.2e' % v for v in rnk]}", flush=True)
        xs = (np.asarray(x[0]), np.asarray(x[1]))
        rh, rl = jx_residual(s, ch, cl, ETA, xs[0], xs[1])
        V, Z, H, y_log, it_log = [(np.asarray(rh), np.asarray(rl))], [], np.zeros((gmax + 1, gmax)), None, []
    else:
        bh, bl, xs = d["bh"], d["bl"], (d["xsh"], d["xsl"])
        nv, nz = int(d["nv"]), int(d["nz"])
        V = [(d["Vh"][i], d["Vl"][i]) for i in range(nv)]
        Z = [(d["Zh"][i], d["Zl"][i]) for i in range(nz)]
        H, rnk, it_log = d["H"], list(d["rnk"]), json.loads(str(d["it_log"]))
        print(f"  KG resumed with {nz} iterations done", flush=True)
    nb, nb2 = float(dd_norm(bh, bl)), nrm2(bh, bl)
    rho = nrm2(*V[0])
    rn0 = float(dd_norm(*V[0])) / nb
    print(f"  KG start: |r0|/|b| {rn0:.3e} (max norm), {rho / nb2:.3e} (2-norm); b {nb:.3e}", flush=True)
    stop, rn_prev, slow = "gmax matvecs", rn0, 0
    y = np.zeros(0)
    for j in range(len(Z), gmax):
        t0 = time.time()
        z = solve(*V[j])
        t_solve = time.time() - t0
        t0 = time.time()
        w = jv(*z)
        t_jet = time.time() - t0
        Z.append(z)
        for _ in range(2):
            for i in range(j + 1):
                hh = sum(dd_dot(w[0], w[1], V[i][0], V[i][1])) / rho ** 2
                H[i, j] += hh
                w = dd_axpy(-hh, V[i][0], V[i][1], w[0], w[1])
        hn = nrm2(*w) / rho
        H[j + 1, j] = hn
        V.append(dd_scale(w[0], w[1], 1.0 / hn) if hn > 1e-30 else (w[0], w[1]))
        Hb = H[:j + 2, :j + 1]
        e1 = np.zeros(j + 2)
        e1[0] = 1.0
        y = np.linalg.lstsq(Hb, e1, rcond=None)[0]
        c = e1 - Hb @ y
        r = (np.zeros_like(V[0][0]), np.zeros_like(V[0][0]))
        for i in range(j + 2):
            r = dd_axpy(float(c[i]), V[i][0], V[i][1], r[0], r[1])
        rn = float(dd_norm(*r)) / nb
        sv = np.linalg.svd(Hb, compute_uv=False)
        bad, bad9 = int(np.sum(sv < 0.5)), int(np.sum(sv < 0.9))
        it_log.append(dict(it=j + 1, rn_max=rn, rn_2=float(np.linalg.norm(c)) * rho / nb2, sv_min=float(sv[-1]), bad=bad, bad_below_0p9=bad9,
                           jet_s=t_jet, solve_s=t_solve, h_next=float(hn)))
        print(f"  KG iteration {j + 1}: |r|/|b| {rn:.3e} (max), {it_log[-1]['rn_2']:.3e} (2-norm); H singular values below 0.5: {bad} (below 0.9: {bad9}), "
              f"smallest {['%.2e' % v for v in sv[::-1][:4]]}; jet {t_jet:.0f} s, solve {t_solve:.1f} s, h {hn:.2e}", flush=True)
        os.makedirs(gdir, exist_ok=True)
        np.savez(path + ".part.npz", meta=np.array(json.dumps(meta)), bh=bh, bl=bl, xsh=xs[0], xsl=xs[1], nv=len(V), nz=len(Z),
                 Vh=np.array([v[0] for v in V]), Vl=np.array([v[1] for v in V]), Zh=np.array([v[0] for v in Z]),
                 Zl=np.array([v[1] for v in Z]), H=H, rnk=np.array(rnk), it_log=np.array(json.dumps(it_log)))
        os.replace(path + ".part.npz", path)
        if rn <= 1e-12:
            stop = "under 1e-12"
            break
        slow = slow + 1 if rn > 0.5 * rn_prev else 0
        rn_prev = rn
        if slow >= 2:
            stop = "two iterations cut |r| by less than 2x"
            break
        if hn <= 1e-30:
            stop = "breakdown"
            break
    k = len(Z)
    x = xs
    for i in range(len(y)):
        x = dd_axpy(float(y[i]), Z[i][0], Z[i][1], x[0], x[1])
    t0 = time.time()
    rh, rl = jx_residual(s, ch, cl, ETA, x[0], x[1])
    rn_true = float(dd_norm(rh, rl)) / nb
    est = it_log[-1]["rn_max"] if it_log else rn0
    agree = abs(rn_true - est) <= max(0.1 * est, 1e-15)
    print(f"  KG stop: {stop} after {k} matvecs; estimate {est:.3e}, true jet residual of x {rn_true:.3e} ({time.time() - t0:.0f} s): "
          f"{'agree' if agree else 'DISAGREE'}", flush=True)
    LOG["KG"] = dict(rn_K=list(rnk), rn0=rn0, iters=it_log, stop=stop, rn_true=rn_true, estimate=est, agree=bool(agree), pmin=pmin,
                     pmax=pmax, gdefect=bool(gdefect), gmut=int(gmut), elapsed=time.time() - t_start)
    ok = agree
    if gmut:
        return cc.check("KG[gmut]", not agree, f"control fires: the check disagrees with the estimate ({est:.2e} against {rn_true:.2e})")
    if gdefect and kdense:
        Jh, Jl = s.jacobian_c(ch, cl, ETA, 0.0)
        xh, xl = dd_solve(Jh, Jl, bh, bl)
        dd_ = float(dd_norm(*dd_add(x[0], x[1], -np.asarray(xh), -np.asarray(xl))) / dd_norm(np.asarray(xh), np.asarray(xl)))
        print(f"  KG planted: |x_GMRES - x_dense|/|x| {dd_:.2e} (rule 1e-20)", flush=True)
        LOG["KG"]["dense_diff"] = dd_
        ok = ok and dd_ <= 1e-20
    if gdefect:
        ok = ok and rnk[-1] > 1e-12 and est <= 1e-12 and k <= 6
        print(f"  KG control: refinement against the defect reached {rnk[-1]:.2e} (must stay above 1e-12), GMRES {est:.2e} in {k} (must be at most 6)", flush=True)
    return cc.check("KG", ok, f"{stop}, {k} matvecs, estimate {est:.2e}, true {rn_true:.2e}")


def dd_dense_diff(bh, bl, maps, Jh, Jl):
    """Every entry of the double-double staircase blocks against the dense double-double Jacobian: the largest
    |block - dense| over the entries that the layout places (maps: `Solver.stair_map_c`), the largest entry that must be
    zero in a block (a copy of the globals in the first group, a row slot of b > 0 without a system row), the largest
    dense entry that no block holds, and the count of entries placed."""
    cover = np.zeros(Jh.shape, bool)
    d_max = z_max = 0.0
    placed = 0
    for b, (rows, cols) in enumerate(maps):
        rows, cols = np.asarray(rows), np.asarray(cols)
        H = np.asarray(bh[b]).reshape(len(cols), len(rows))
        L = np.asarray(bl[b]).reshape(len(cols), len(rows))
        ri = rows >= 0
        r = rows[ri]
        for c, z in enumerate(cols):
            z_max = max(z_max, float(np.abs(H[c, ~ri]).max(initial=0.0)), float(np.abs(L[c, ~ri]).max(initial=0.0)))
            if z < 0:
                z_max = max(z_max, float(np.abs(H[c]).max(initial=0.0)), float(np.abs(L[c]).max(initial=0.0)))
                continue
            d = np.abs(H[c, ri] - Jh[r, z]) + np.abs(L[c, ri] - Jl[r, z])
            d_max = max(d_max, float(d.max(initial=0.0)))
            cover[r, z] = True
            placed += len(r)
    miss = float(np.abs(Jh)[~cover].max(initial=0.0)) + float(np.abs(Jl)[~cover].max(initial=0.0))
    return d_max, z_max, miss, placed


def t_DB(s, M, zh, zl, ddir, kdense=False, dbmut=False):
    """The double-double staircase blocks (t5's order of 2026-12-11, S16): block b of the matrix of `columns_c` with the
    columns of `jac_column::<Double>` (one dd tangent per column, the evaluation of the dense `jacobian_c`), formed one
    block at a time and saved at once as ddir/dd_block_BB.npz (hi, lo, the hashes that key them); a block already saved
    is not formed again, so that a killed run resumes. kdense (small M): every entry against the dense dd Jacobian,
    bit for bit (rule: max |block - dense| <= 1e-30 max|J|, nothing outside the layout, no dense entry left out), and
    the controls that must fail: one lo entry of the middle block x (1 + 1e-22), one hi entry's sign flipped."""
    ch, cl = cd.lift(s, zh, zl)
    want = dict(M=M, eta=ETA, lane="dd1", plan=PLAN_HASH, state=k_state_hash(ch, cl))
    os.makedirs(ddir, exist_ok=True)
    maps = s.stair_map_c(ETA, 0.0)
    bh, bl, t_blk = [], [], []
    t0 = time.time()
    for b in range(len(maps)):
        path = os.path.join(ddir, f"dd_block_{b:02d}.npz")
        if os.path.exists(path):
            d = np.load(path)
            have = json.loads(str(d["meta"]))
            why = k_refuse(have, want)
            if why or have.get("b") != b:
                sys.exit(f"{path} is not this run's block: {why or 'block number'}")
            if kdense:
                bh.append(d["hi"]), bl.append(d["lo"])
            print(f"  DB: block {b} loaded", flush=True)
            continue
        t = time.time()
        h, l = s.block_dd_c(ch, cl, b, ETA, 0.0)
        h, l = np.asarray(h), np.asarray(l)
        tmp = path + ".part.npz"
        np.savez(tmp, meta=np.array(json.dumps(dict(want, b=b, nblocks=len(maps)))), hi=h, lo=l)
        os.replace(tmp, path)
        if kdense:
            bh.append(h), bl.append(l)
        t_blk.append(time.time() - t)
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
        print(f"  DB: block {b}/{len(maps) - 1} {t_blk[-1]:.1f} s (elapsed {time.time() - t0:.0f} s), peak RSS {rss:.2f} GB, "
              f"{h.nbytes * 2 / 1e6:.0f} MB", flush=True)
    LOG["DB"] = dict(blocks=len(maps), t_blocks=t_blk, t_total=time.time() - t0)
    if not kdense:
        return cc.check("DB", True, f"{len(maps)} blocks saved in {ddir}, {sum(t_blk):.0f} s of columns")
    Jh, Jl = s.jacobian_c(ch, cl, ETA, 0.0)
    Jh, Jl = np.asarray(Jh), np.asarray(Jl)
    jmax = float(np.abs(Jh).max())
    d_ok, z_ok, miss, placed = dd_dense_diff(bh, bl, maps, Jh, Jl)
    tol = 1e-30 * jmax
    ok = d_ok <= tol and z_ok == 0.0 and miss == 0.0
    print(f"  DB dense: {placed} entries placed, max |block - dense| {d_ok:.2e} (bound {tol:.2e}), zero slots {z_ok:.2e}, "
          f"dense entries in no block {miss:.2e}", flush=True)
    mid = len(bh) // 2
    ctl = []
    for name in ("lo x (1 + 1e-22)", "hi sign flipped"):
        H2, L2 = [np.array(x) for x in bh], [np.array(x) for x in bl]
        i = np.unravel_index(np.argmax(np.abs(H2[mid])), H2[mid].shape)
        if name.startswith("lo"):
            L2[mid][i] += 1e-22 * H2[mid][i]
        else:
            H2[mid][i] = -H2[mid][i]
        d_bad = dd_dense_diff(H2, L2, maps, Jh, Jl)[0]
        ctl.append((name, d_bad))
        print(f"  DB control ({name}, middle block's largest entry): max difference {d_bad:.2e}, must exceed {100 * tol:.2e}", flush=True)
        ok = ok and d_bad > 100 * tol
    LOG["DB"].update(d_ok=d_ok, z_ok=z_ok, miss=miss, placed=placed, tol=tol, controls=ctl)
    return cc.check("DB", ok, f"{placed} entries, max difference {d_ok:.2e} (bound {tol:.2e}), controls {[f'{d:.1e}' for _, d in ctl]}")


def cond_est(s, Jh, iters=30):
    """a lower bound of ||J||_2, ||J^-1||_2 and their product by power iteration (J^-1 from the dense dd LU stored in `s`)"""
    n = Jh.shape[0]
    rng = np.random.default_rng(1236)
    v = rng.standard_normal(n)
    v /= np.linalg.norm(v)
    for _ in range(iters):
        w = Jh.T @ (Jh @ v)
        nw = np.linalg.norm(w)
        v = w / nw
    nj = float(np.sqrt(nw))
    v = rng.standard_normal(n)
    v /= np.linalg.norm(v)
    z = np.zeros(n)
    for _ in range(iters):
        yh, yl = s.lu_solve(v, z)
        wh, _ = s.lu_solve_t(yh, yl)
        wh = np.asarray(wh)
        nw = np.linalg.norm(wh)
        v = wh / nw
    ni = float(np.sqrt(nw))
    return nj, ni, nj * ni


RHO_DD = 1e-30


def t_KD2(s, M, zh, zl, gdefect=False, lo=False):
    """The double-double staircase factor against a dense double-double solve (S16 step 2). The blocks are
    `block_dd_c`'s, factored by `factor_dd_c`; for two right-hand sides (the series' order-1 b and a seeded random
    vector) x_a (staircase) and x_d (dense LU of `jacobian_c`) must agree: |x_a - x_d| / |x_d| <= 10 kappa max(rho_a,
    rho_d), rho = |J x - b| / (||J|| |x|) in dd, kappa = ||J|| ||J^-1|| from `cond_est`, a lower bound. The controls
    must fail: the largest entry of a middle block doubled (error > 100 x the clean one), and the factor with its low
    parts dropped (`control=3`: error > 1e3 x the clean one and a backward error rho_a at f64 roundoff, between
    1e-19 and 1e-14; the f64 path's own error is printed, but it also rounds the blocks, so it sits higher).
    The bound scales with the factor's own residual, so a defective factor would pass it alone: the check also needs
    rho_a <= RHO_DD (1e-30, 100 dd roundoffs). gdefect / lo make the factor under test the control itself, so that the
    run must exit 1."""
    ch, cl = cd.lift(s, zh, zl)
    n = len(ch)
    maps = s.stair_map_c(ETA, 0.0)
    t0 = time.time()
    bh, bl = [], []
    for b in range(len(maps)):
        h, l = s.block_dd_c(ch, cl, b, ETA, 0.0)
        bh.append(np.asarray(h))
        bl.append(np.asarray(l))
    t_cols = time.time() - t0
    t0 = time.time()
    s.factor_c(ch, cl, ETA, 0.0)
    t_dense = time.time() - t0
    Jh, Jl = s.jacobian_c(ch, cl, ETA, 0.0)
    Jh, Jl = np.asarray(Jh), np.asarray(Jl)
    nj, ni, kappa = cond_est(s, Jh)
    rng = np.random.default_rng(1237)
    bs = [rhs(s, ch, cl, ETA), (rng.standard_normal(n) * float(dd_norm(*rhs(s, ch, cl, ETA))) / np.sqrt(n), np.zeros(n))]
    xd = [tuple(np.asarray(v) for v in s.lu_solve(*b)) for b in bs]

    def resid(x, b):
        yh, yl = dd_matvec(Jh, Jl, x[0], x[1])
        dh, dl = dd_add(yh, yl, -b[0], -b[1])
        return float(dd_norm(dh, dl) / (nj * dd_norm(*x)))

    def err(label, factor):
        t = time.time()
        fill, fact, nbytes, pmin, pmax = factor()
        t_f = time.time() - t
        out = []
        for b, d in zip(bs, xd):
            x = tuple(np.asarray(v) for v in s.lu_solve(*b))
            dh, dl = dd_add(x[0], x[1], -d[0], -d[1])
            e = float(dd_norm(dh, dl) / dd_norm(*d))
            out.append((e, 10 * kappa * max(resid(x, b), resid(d, b)), resid(x, b)))
        print(f"  KD2 {label}: factor {t_f:.2f} s (fill {fill:.2f}, factor {fact:.2f}), pivots {pmin:.3e}..{pmax:.3e}; |x_a - x_d|/|x| "
              f"{out[0][0]:.2e} {out[1][0]:.2e}, bound {out[0][1]:.2e} {out[1][1]:.2e}, rho_a {out[0][2]:.2e} {out[1][2]:.2e}", flush=True)
        return out

    print(f"  KD2: n {n}, columns {t_cols:.1f} s, dense factor {t_dense:.1f} s, ||J|| >= {nj:.3e}, ||J^-1|| >= {ni:.3e}, kappa >= {kappa:.3e}", flush=True)

    def defect():
        h2 = [np.array(x) for x in bh]
        l2 = [np.array(x) for x in bl]
        mid = len(h2) // 2
        i = np.unravel_index(np.argmax(np.abs(h2[mid])), h2[mid].shape)
        h2[mid][i] *= 2.0
        l2[mid][i] *= 2.0
        return h2, l2

    if gdefect or lo:
        h2, l2 = defect() if gdefect else (bh, bl)
        res = err("gdefect" if gdefect else "lo", lambda: s.factor_dd_c(h2, l2, ETA, 0.0, 0 if gdefect else 3))
        ok = all(e <= bd and r <= RHO_DD for e, bd, r in res)
        LOG["KD2_mut"] = dict(gdefect=gdefect, lo=lo, res=res)
        return cc.check("KD2", ok, f"mutated factor (gdefect {gdefect}, lo {lo}): errors {[f'{e:.1e}' for e, _, _ in res]}")
    clean = err("clean", lambda: s.factor_dd_c(bh, bl, ETA, 0.0, 0))
    ok = all(e <= bd and r <= RHO_DD for e, bd, r in clean)
    e_clean = max(e for e, _, _ in clean)
    h2, l2 = defect()
    bad = err("control gdefect", lambda: s.factor_dd_c(h2, l2, ETA, 0.0, 0))
    e_bad = min(e for e, _, _ in bad)
    lo_res = err("control lo", lambda: s.factor_dd_c(bh, bl, ETA, 0.0, 3))
    e_lo = max(e for e, _, _ in lo_res)
    f64_res = err("f64 plateau", lambda: s.factor_block_c(ch, cl, ETA, 0.0, **LANES["Dtn4"]))
    e_f64 = max(e for e, _, _ in f64_res)
    ok_def = e_bad > 100 * e_clean
    rho_lo = max(r for _, _, r in lo_res)
    ok_lo = e_lo > 1e3 * e_clean and 1e-19 <= rho_lo <= 1e-14
    print(f"  KD2 controls: gdefect error {e_bad:.2e} vs clean {e_clean:.2e} (x{e_bad / e_clean:.1e}, must exceed 100): "
          f"{'ok' if ok_def else 'FAIL'}; lo error {e_lo:.2e} (x{e_lo / e_clean:.1e} of clean), backward error {rho_lo:.1e} (f64 roundoff 1.1e-16, window 1e-19..1e-14; "
          f"the f64 path's error {e_f64:.2e} also rounds the blocks): "
          f"{'ok' if ok_lo else 'FAIL'}", flush=True)
    LOG["KD2"] = dict(n=n, kappa=kappa, nj=nj, ni=ni, clean=clean, gdefect=bad, lo=lo_res, f64=f64_res, t_cols=t_cols, t_dense=t_dense)
    return cc.check("KD2", ok and ok_def and ok_lo, f"clean {e_clean:.2e} within the bound {[f'{b:.1e}' for _, b, _ in clean]}; controls gdefect x{e_bad / e_clean:.1e}, lo x{e_lo / e_clean:.1e}")


def dd_max(h, l):
    """max |entry| of a double-double vector"""
    return float(np.abs(np.asarray(h) + np.asarray(l)).max())


QUAD_FLOOR = 1e-18
QUAD_C = 1e3


def t_ND(s, M, zh, zl, legs, nterms, fc, conj_ctl=False, mutate=0):
    """Newton at complex D with the double-double staircase solve, from the stored real state (S16 step 6). legs: the
    Im D of each leg's end (0.0625, or 0.03,0.0625); each leg takes the series along D + i h at the previous state (the
    first at the lifted real state, Im D = 0) of nterms terms, predicts the state, and runs `cd.newton_dd_c` from it. fc =
    (Re, Im, error) is the forecast of Delta at the last Im D, written before the run (forecast.md). Pass: |F|_max <=
    1e-26 at the end; every Newton step that starts above QUAD_FLOOR has |F_{k+1}| <= QUAD_C |F_k|^2,
    and at least one such step exists; |Re - fc_re| and |Im - fc_im| <= error. Controls: at Im D = 0 the first Newton step from the lifted state leaves Delta within 1e-25 of the stored one
    (the comparison fires on Delta + 1e-20: mutate=2); conj_ctl runs Newton again from the conjugate of the first
    leg's prediction at minus that leg's Im D and Delta must be the conjugate of that leg's Delta; mutate=1 compares with
    the forecast moved by 3 errors; mutate=3 scales every |F_{k+1}| of the quadratic check by 1e9."""
    from mpmath import mp, mpf
    mp.dps = 40
    ch, cl = cd.lift(s, zh, zl)
    _, tail = cd.blocks(s, M)
    log = lambda m: print(m, flush=True)
    st = dict(ch=ch, cl=cl)
    t00 = time.time()
    out = dict(legs=[])
    e0 = 0.0
    ok = True
    for li, e1 in enumerate(legs):
        t0 = time.time()
        tb, tf, tfa, pr = cd.factor_dd(s, st["ch"], st["cl"], (e0, 0.0))
        print(f"  ND leg {e0} -> {e1}: factor at the base: blocks {tb:.0f} s, fill {tf:.1f} s, factor {tfa:.1f} s, pivots {pr[0]:.2e}..{pr[1]:.2e}", flush=True)
        if li == 0:
            fh, fl = s.residual_c(st["ch"], st["cl"], 0.0, 0.0)
            dh, dl = s.lu_solve(-np.asarray(fh), -np.asarray(fl))
            rel0 = float(dd_norm(dh, dl) / dd_norm(ch, cl))
            nh, nl = dd_add(ch, cl, np.asarray(dh), np.asarray(dl))
            dd_ = abs((nh[tail] + nl[tail]) - (ch[tail] + cl[tail])) + (1e-20 if mutate == 2 else 0.0)
            ok0 = rel0 <= 1e-25 and dd_ <= 1e-25
            print(f"  ND control eta = 0: |F| {dd_max(fh, fl):.2e}, first step |dz|/|z| {rel0:.2e}, Delta moved by {dd_:.2e} (bound 1e-25): {'ok' if ok0 else 'FAIL'}", flush=True)
            out["eta0"] = dict(F=dd_max(fh, fl), rel=rel0, dDelta=dd_)
            ok = ok and ok0
        Zh, Zl, norms = cd.coefficients_c(s, st["ch"], st["cl"], (e0, 0.0), nterms, 1)
        a = e1 - e0
        r = norms[nterms] / norms[nterms - 1]
        pred = r * norms[nterms] * a ** (nterms + 1) / (norms[0] * (1 - a * r)) if a * r < 1 else float("nan")
        print(f"  ND series: norms {['%.2e' % x for x in norms]}, ratio of the last two {r:.3f}, a r {a * r:.3f}, predicted first |dz|/|z| {pred:.2e}", flush=True)
        ph, pl = cd.predict(Zh, Zl, a)
        zh1, zl1, hist = cd.newton_dd_c(s, ph, pl, (e1, 0.0), log=log)
        for k, h in enumerate(hist):
            print(f"  ND leg {e1} step {k + 1}: |F| {h[0]:.2e}, |dz|/|z| {h[1]:.2e}, {h[2]:.0f} s", flush=True)
        out["legs"].append(dict(e0=e0, e1=e1, norms=norms, pred=pred, hist=hist, seconds=time.time() - t0))
        if li == 0:
            first_pred = (ph, pl, e1)
            first_delta = (mpf(float(zh1[tail])) + mpf(float(zl1[tail])), mpf(float(zh1[tail + 1])) + mpf(float(zl1[tail + 1])))
        st = dict(ch=zh1, cl=zl1)
        e0 = e1
    fh, fl = s.residual_c(st["ch"], st["cl"], e0, 0.0)
    fmax = dd_max(fh, fl)
    quad = []
    for leg in out["legs"]:
        fs = [h[0] for h in leg["hist"]]
        for a, b in zip(fs, fs[1:]):
            if a > QUAD_FLOOR:
                quad.append(b * (1e9 if mutate == 3 else 1.0) / a ** 2)
    order = quad
    ok_q = len(quad) >= 1 and max(quad) <= QUAD_C
    re = mpf(float(st["ch"][tail])) + mpf(float(st["cl"][tail]))
    im = mpf(float(st["ch"][tail + 1])) + mpf(float(st["cl"][tail + 1]))
    fre, fim, ferr = fc
    shift = 3 * ferr if mutate == 1 else 0.0
    ok_fc = abs(re - mpf(fre) - shift) <= ferr and abs(im - mpf(fim) - shift) <= ferr
    print(f"  ND end: |F|max {fmax:.2e} (bound 1e-26), |F_k+1|/|F_k|^2 of the steps above {QUAD_FLOOR:.0e} {['%.2g' % o for o in order]} (<= {QUAD_C:g}), "
          f"Delta = {mp.nstr(re, 20)} + {mp.nstr(im, 20)} i, forecast {fre:.10f} + {fim:.10f} i ± {ferr:.1e}: "
          f"dRe {float(re - mpf(fre)):.2e}, dIm {float(im - mpf(fim)):.2e}", flush=True)
    ok = ok and fmax <= 1e-26 and ok_q and ok_fc
    out.update(fmax=fmax, order=order, Re=str(re), Im=str(im), fc=fc, seconds=time.time() - t00, ok_fc=bool(ok_fc), ok_q=bool(ok_q))
    if conj_ctl:
        eta = first_pred[2]
        r1, i1 = first_delta
        ch2, cl2 = cd.conj(s, first_pred[0], first_pred[1], M)
        zh2, zl2, hist2 = cd.newton_dd_c(s, ch2, cl2, (-eta, 0.0), log=log)
        re2 = mpf(float(zh2[tail])) + mpf(float(zl2[tail]))
        im2 = mpf(float(zh2[tail + 1])) + mpf(float(zl2[tail + 1]))
        dc = max(abs(re2 - r1), abs(im2 + i1))
        ok_c = dc <= 1e-24
        print(f"  ND control conjugate: start conj(prediction) at Im D = -{eta}: {len(hist2)} steps, Delta = {mp.nstr(re2, 20)} + {mp.nstr(im2, 20)} i, "
              f"|Delta' - conj Delta| {float(dc):.2e} (bound 1e-24): {'ok' if ok_c else 'FAIL'}", flush=True)
        out["conj"] = dict(re=str(re2), im=str(im2), diff=float(dc))
        ok = ok and ok_c
    LOG["ND"] = out
    return cc.check("ND", ok, f"|F| {fmax:.1e}, quad {['%.2g' % o for o in order]}, dRe {float(re - mpf(fre)):.1e}, dIm {float(im - mpf(fim)):.1e} (forecast ± {ferr:.1e})")


def stored(path, threads):
    """solver, state and size of a stored real state (data/lowD_states): its own nodes, orders and plan"""
    from hpkernel.driver import load, make_solver
    zh, zl, m = load(path)
    s = make_solver(m["D"], m["M"], nodes=m["nodes"], kt=m["kt"], kc=m["kc"], ks=m["ks"], threads=threads)
    s.set_segs(m["segs"])
    global PLAN_HASH
    h = hashlib.sha256()
    for seg in m["segs"]:
        a = np.asarray(seg, dtype=np.float64)
        h.update(np.int64(a.size).tobytes() + a.tobytes())
    PLAN_HASH = h.hexdigest()
    return s, np.asarray(zh), np.asarray(zl), m["M"]


def main():
    global OUT, RES, ETA, CPART, S4_SCALE, CMAX, DMUT
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    M = int(opts.get("M", 32))
    tests = opts.get("tests", "A,B,C").split(",")
    OUT = opts.get("out", ".")
    RES = opts.get("res", ".")
    ETA = float(opts.get("eta", ETA))
    CPART = opts.get("cpart", CPART)
    S4_SCALE = float(opts.get("s4_scale", S4_SCALE))
    DMUT = float(opts.get("dmut", DMUT))
    CMAX = int(opts.get("cmax", CMAX))
    cc.OUT = OUT
    if "state" in opts:
        s, zh, zl, M = stored(opts["state"], int(opts.get("threads", 8)))
    else:
        s, zh, zl = cc.fixture(M, OUT)
    print(f"complex_len {s.complex_len()}, M {M}, eta {ETA}, tests {tests}", flush=True)
    path = os.path.join(OUT, f"complexd_cstate_M{M}_eta{ETA}.npz")
    ch = cl = None
    if os.path.exists(path):
        d = np.load(path)
        ch, cl = d["zh"], d["zl"]
    elif "state" not in opts:
        # no dense state at this size: the staircase Newton makes it (its own end state is then the reference of A and B)
        lh, ll = cd.lift(s, zh, zl)
        ch, cl, hist, f_end, _ = newton_blk(s, lh, ll, ETA)
        print(f"  state by the staircase Newton: {len(hist)} steps, final |F| {f_end:.2e}", flush=True)
        np.savez(path, zh=ch, zl=cl, hist=np.array(hist))
    elif any(t in ("A", "B", "D", "D2") for t in tests):
        sys.exit(f"{path} is missing: run C first (it makes the state)")
    res = {}
    for t in tests:
        t0 = time.time()
        f = {"A": lambda: t_A(s, M, ch, cl), "B": lambda: t_B(s, M, ch, cl), "D": lambda: t_D(s, M, ch, cl), "D2": lambda: t_D2(s, M, ch, cl),
             "C": lambda: t_C(s, M, zh, zl), "R": lambda: t_R(s, M, zh, zl),
             "KD": lambda: t_KD(s, M, zh, zl, opts.get("kfile"), opts.get("kref"), opts.get("kdense", "0") == "1", int(opts.get("jetvecs", 1))),
             "KG": lambda: t_KG(s, M, zh, zl, opts.get("kfile"), opts.get("kdense", "0") == "1", opts.get("gdefect", "0") == "1",
                                int(opts.get("gmut", 0)), "gresume" in opts, opts.get("gdir", RES), int(opts.get("gmax", 10))),
             "KD2": lambda: t_KD2(s, M, zh, zl, opts.get("gdefect", "0") == "1", opts.get("lo", "0") == "1"),
             "ND": lambda: t_ND(s, M, zh, zl, [float(x) for x in opts.get("legs", "0.0625").split(",")], int(opts.get("nterms", 8)),
                                tuple(float(opts[k]) for k in ("fc_re", "fc_im", "fc_err")), "conj" in opts, int(opts.get("mutate", 0))),
             "DB": lambda: t_DB(s, M, zh, zl, opts.get("ddir", RES), opts.get("kdense", "0") == "1"),
             "KS": lambda: t_KS(s, M, zh, zl, opts.get("kfile"), opts.get("kvars", "f64").split(","), opts.get("kref")),
             "K": lambda: t_K(s, M, zh, zl, opts.get("kmut", "none"), opts.get("kclean"), "kdense" in opts, float(opts.get("kpost", 0.0)))}[t]
        res[t] = f()
        print(f"  ({t}: {time.time() - t0:.0f} s)", flush=True)
    LOG.pop("dense", None)
    json.dump(LOG, open(os.path.join(RES, f"s9_M{M}{opts.get('tag', '')}.json"), "w"), indent=1, default=float)
    sys.exit(0 if all(res.values()) else 1)


if __name__ == "__main__":
    main()
