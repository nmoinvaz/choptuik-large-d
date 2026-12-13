#!/usr/bin/env python3
"""Checks and measurements for the kernel's larger tau resolutions (M = 160, 192, 256, 320, 384) and the block
storage of the mixed-precision Newton system (notes/HIGH_M.md).

    cd hp && python3 highm_check.py ref --save=REF.json [--Ms=8,16,48,64,80,96,128]    (with a build of main)
    cd hp && python3 highm_check.py ref --compare=REF.json [--Ms=...]                   (with this branch's build)
    cd hp && python3 highm_check.py ref --compare=REF.json --resample=numpy              (the control: numpy's resample)
    cd hp && python3 highm_check.py jets --save=F.json | --compare=F.json [--Ms=32,48,64] [--mutate=kappa]
    cd hp && python3 highm_check.py lu --inputs=J.json --save=F.json | --compare=F.json [--Ms=32,48] [--mutate=norefine] [--arrays=A.npz] [--skip=jacobian_o,newton_o]
    cd hp && python3 highm_check.py block [--Ms=16,48,80,128] [--variants=f64x4,f64x1,dd4] [--mutate=pivot|link] [--expect_fail] [--json=F]
    cd hp && python3 highm_check.py controls
    cd hp && python3 highm_check.py converge [--M=80] [--json=F]
    cd hp && python3 highm_check.py lift --M=160 [--start=STATE.npz] [--nodes=x0,x1,...] [--plan=start|source] [--tol1=1e-14] [--no_replan] [--tol=1e-28] [--accept=1e-25] [--floor_ratio=0.1] [--kc=N] [--ks=N] [--jac=f64] [--out=F.jsonl] [--tag=highm]
    cd hp && python3 highm_check.py profile --M=256 [--start=STATE.npz] [--reps=2] [--out=F.jsonl] [--plan_tol=1e-30]
        [--hmax=0.05] [--no_dtau_split] [--steps_per_seg=n]
    cd hp && python3 highm_check.py scaled --save=F.json [--Ms=192,256]     (with a build before the scaled series)
    cd hp && python3 highm_check.py scaled --compare=F.json [--Ms=192,256]  (with the scaled build)

scaled: bit-identity of the power-of-two scaled centre and horizon series (model::series_scale) at the D = 3.15 states
  (18 nodes, first node 0.000625, kc 100, ks 250; their own plans) at M = 192 and 256: the series in x, the residual and
  one newton_mixed step in block storage, as SHA-256 hashes; the control, Ctx::mutate 6 (the scale wrong at one order
  of the f64 Jacobian's centre series), must change the step.
ref: bit-identity at M <= 128 of everything the kernel computes there (residual, the dense double-double Newton step
  and its pivots, chord and lu_solve_t after it, the dense f64 Jacobian, newton_mixed's step, pivots, lu_solve_t
  and chord, the centre and horizon series, the Taylor plan) at the D = 3.7 state resampled to each M (from M = 48
  for M <= 48, the M = 64 and 80 states at their own M, M = 96 and 128 from M = 80). Each output is stored as the
  sha256 of its float64 bytes (so M = 128, where a dense Jacobian is 400-800 MB, costs no disk); --compare exits 1
  on any differing hash. Uses only methods that the parent commit's kernel has, so --save runs on a build of main.
  The resample is driver.resample_z's exact path, the same bits on every platform; --resample=numpy takes numpy's rfft
  and exp instead (the control: its hashes differ between platforms at the M that are resampled, 8, 16, 32, 96, 128).
jets: the same for the jet residuals, which ref does not run: Solver.residual_jet at M 32, 48, 64 and
  Solver.residual_jet_q at M 32, 48 on a state jet at the D = 3.7 state, at nout 8 and 20 (so every lane size the
  bindings choose); --mutate=kappa (model.rs JET_MUT_KAPPA) must make --compare fail.
lu: the same for the quad-double and octo-double Newton paths, which ref and jets do not run: at M 32 and 48
  residual_q, jacobian_q, newton_q (dz, F, pivots) and qlu_solve with the factors it kept, at M 32 also residual_o,
  jacobian_o, newton_o and olu_solve, at the stored state z_0 of the jets reference J (--inputs=J.json: its plans and
  its inputs file J_inputs.npz are used as they are, so no numpy resampling enters); each solve J x = b and J^T x = b
  for b = e_Delta and a seeded direction. --mutate=norefine (model.rs QD_MUT_NOREFINE) must make --compare fail.
block: at M <= 128, newton_mixed in block storage (block=True) against the dense path (block=False) at the state
  and at a perturbed state (Delta + 1e-6, fields + 1e-8, seed 1): the residuals must be bit-identical (same code);
  the steps dz, the sensitivities y = J^-T e_Delta (lu_solve_t) and a chord step after are compared relative to
  their max. The yardstick is the rounding floor of the dense f64 LU itself: the same step solved with the dense
  double-double LU of the same f64 Jacobian (lu_factor(Jf) against lu_factor(Jf, f64=True)). Pass: every
  block-vs-dense difference <= max(100 x floor, 1e-12). --mutate (pivot: one pivot of the middle step scaled by
  1 + 1e-6; link: the Delta copies untied) must make it fail (--expect_fail inverts the exit code).
controls: block --mutate=pivot and --mutate=link at M = 48, each must fail; exit 0 if both fire.
converge: driver.newton_solve with jac="f64" from the perturbed state with the dense and with the block path, and a
  control (dense, a second start: Delta - 1e-6, seed 2); pass: Delta and max|z| differences <= max(1e-27, 10 x the
  control's), relative.
lift: a converged state (--start, default hp/data/lowD_states/lowDv_D3.7000_M80.npz; its meta has the nodes, kc 100,
  ks 250) resampled to --M and solved with the f64-Jacobian Newton (block storage above M = 128), in two passes. Pass
  1 on the Taylor plan (tol_step 1e-30, hmax 0.05) of the resampled start (--plan=start; --plan=source, the plan of the
  start state at its own M, blows up on the resampled state, |F| NaN at M = 128 from 80) to |F| <= --tol1 (1e-14).
  Pass 2 on the plan of the pass-1 state, which needs 2-4 times fewer steps (the resampled state's new top harmonics
  are aliasing products that the tau-derivative amplifies; near the solution they are small), to |F| <= --tol (1e-28);
  if the re-planned residual is not small, pass 1 continues instead. --no_replan: one pass on the start's plan to --tol.
  The final pass also stops at its residual floor: once |F| is below --accept (1e-25, the export's bar) and a step cuts
  it by less than 1/--floor_ratio (10x), the solve ends converged (lowD_dd.floor_stop). --floor_ratio=0 turns that off,
  and a --tol below the floor then runs every one of --it_max Newton calls (14), the control.
  --kc, --ks: the centre and horizon series orders of the lifted solves (default the start's; a re-node uses the start's).
  --jac: newton_solve's Jacobian in both passes (driver.JACS; default f64). dd takes exact steps where the f64 Jacobian's
  linear convergence stalls (D 5.0 at M 128 stalled near 1e-11), dense, so only up to the dense limit (M 128).
  --nodes: re-node the start at its own M first (driver.renode with Taylor steps of 0.001; the default 0.004 blows up
  toward a node at 0.9 at M = 160). Both passes run through lowD_dd.solve_point (records in <out>_points.jsonl; states
  hp/data/lowD_states/<tag>_p1_D<D>_M<M>.npz and <tag>_D<D>_M<M>.npz with their plans; every accepted Newton step
  checkpointed, so a rerun of the same command resumes). Then one Newton step at the solution is timed by part
  (residual, Jacobian, block factorization, and the Jacobian without the tau derivative). The record in --out
  (default hp/data/lowD_highM/lift_D3.7.jsonl): Delta (hi, lo), |F|, iterations and seconds of each, the plans' step
  counts, the series tails (lowD_dd.tails), the timings, the stored LU's bytes, the load average and the peak RSS of
  the process (run one M per process). A rerun skips an M already in --out.
profile: at a state (--start, default the D = 3.7 state resampled to --M): seconds of a residual, of newton_mixed in
  block storage (residual + Jacobian + LU + solve), of its Jacobian build (the call less step_timing's residual, LU and
  solve; lu_info's fill, a copy of the columns, is recorded apart, #1040) and of the block factorization
  (Solver.lu_info), and of the Jacobian build without the tau derivative (jac_mutate=1; the difference is the tau
  derivative's time; not with --no_dtau_split), --reps times, 2 threads; the LU's MB, the load and the peak RSS.
  --plan_tol / --hmax: a coarser Taylor plan for timing and memory at large M (the Jacobian's time is about proportional
  to the Taylor steps, recorded; the LU's time and memory do not depend on them). --steps_per_seg=n: n equal
  Taylor steps per segment (an inaccurate residual; for the memory at large M).
"""
import hashlib
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from hpkernel.driver import dd_add, dd_norm, load, make_solver, newton_solve, resample_z, save  # noqa: E402
import lowD_dd  # noqa: E402

STATES = os.path.join(HERE, "data", "lowD_states")
STATE = lambda M: os.path.join(STATES, f"lowDv_D3.7000_M{M}.npz")  # noqa: E731
MUT = {"pivot": 1, "link": 2}


def opts_of(argv):
    pos = [a for a in argv if not a.startswith("--")]
    opts = {}
    for a in argv:
        if a.startswith("--"):
            k, _, v = a[2:].partition("=")
            opts[k] = v if v else True
    return pos, opts


RESAMPLE = "exact"  # --resample=numpy: the control


def peak_rss_mb():
    return lowD_dd.peak_rss_mb()


def jacobian_seconds(s, wall):
    """the Jacobian's seconds in the last newton_mixed call, which took `wall` seconds: the wall less step_timing's
    residual, factorization and solve. In block storage lu_info's fill (step_timing's second entry) is only the copy
    of the columns that multishoot forms before the staircase LU (#1040, step_timing_check.py)."""
    tr, _, tf, ts = s.step_timing()
    return wall - tr - tf - ts


def source_for(M):
    """the D = 3.7 state to resample to M: M = 48 for M <= 48, the state itself for 64 and 80, M = 80 above"""
    if M in (64, 80):
        return STATE(M)
    return STATE(48) if M <= 48 else STATE(80)


def solver_at(M, threads=2, path=None, plan=(1e-30, 0.05), segs=None):
    """solver and z at the D = 3.7 state resampled to M, with the state's meta settings and a plan for z: segs when
    given, else the state's stored plan at its own M, else one computed for z (it follows z, notes/HIGH_M.md 9.5);
    the plan used is the result's segs_used"""
    path = path or source_for(M)
    zh, zl, m = load(path)
    if M != m["M"]:
        zh, zl = resample_z(zh + zl, m["M"], M, len(m["nodes"]), method=RESAMPLE)
    s = make_solver(m["D"], M, nodes=m["nodes"], kt=m["kt"], kc=m["kc"], ks=m["ks"], threads=threads)
    if segs is None:
        segs = m.get("segs") if M == m["M"] and m.get("segs") else s.plan(zh, zl, *plan)
    s.set_segs(segs)
    return s, np.asarray(zh), np.asarray(zl), dict(m, M=M, source=os.path.basename(path), segs_used=segs)


def perturb(zh, zl, dDelta, dz, seed):
    u = np.random.default_rng(seed).uniform(-1, 1, len(zh))
    u[-1] = 0.0
    e = dz * u
    e[-1] = dDelta
    return dd_add(zh, zl, e, np.zeros_like(e))


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=np.float64)).tobytes()).hexdigest()


# ------------------------------------------------------------------ ref
def ref_hashes(M, threads):
    s, zh, zl, m = solver_at(M, threads)
    out = {}
    t0 = time.time()

    def put(name, *arrs):
        if len(arrs) == 1:
            out[name] = sha(arrs[0])
        else:
            out[name + "_hi"], out[name + "_lo"] = sha(arrs[0]), sha(arrs[1])

    put("residual", *s.residual(zh, zl))
    put("segs", np.concatenate([np.asarray(g) for g in s.get_segs()]))
    put("series_centre", *s.series(zh, zl, 0))
    put("series_horizon", *s.series(zh, zl, 1))
    e = np.zeros(s.size)
    e[-1] = 1.0
    # dense double-double Newton step, then chord and lu_solve_t with its LU
    dh, dl, Fh, Fl, pmin, pmax = s.newton(zh, zl)
    put("newton_dz", dh, dl)
    put("newton_piv", np.array([pmin, pmax]))
    th, tl = dd_add(zh, zl, np.asarray(dh), np.asarray(dl))
    ch, cl, _, _ = s.chord(th, tl)
    put("newton_chord", ch, cl)
    put("newton_solve_t", *s.lu_solve_t(e, np.zeros(s.size)))
    # dense f64 Jacobian, mixed Newton step (default: f64x4, f64 LU), chord and lu_solve_t with its LU
    put("jacobian_f64", s.jacobian_f64(zh, zl))
    dh, dl, Fh, Fl, pmin, pmax = s.newton_mixed(zh, zl)
    put("mixed_dz", dh, dl)
    put("mixed_F", Fh, Fl)
    put("mixed_piv", np.array([pmin, pmax]))
    th, tl = dd_add(zh, zl, np.asarray(dh), np.asarray(dl))
    ch, cl, _, _ = s.chord(th, tl)
    put("mixed_chord", ch, cl)
    put("mixed_solve_t", *s.lu_solve_t(e, np.zeros(s.size)))
    print(f"  M = {M} (N = {s.size}, from {m['source']}): {len(out)} outputs in {time.time() - t0:.0f} s", flush=True)
    return out


def ref(opts):
    Ms = [int(v) for v in str(opts.get("Ms", "8,16,48,64,80,96,128")).split(",")]
    threads = int(opts.get("threads", 2))
    allh = {}
    print(f"resample: {RESAMPLE}, hpkernel.driver {hashlib.sha256(open(sys.modules['hpkernel.driver'].__file__, 'rb').read()).hexdigest()[:12]}"
          f" ({sys.modules['hpkernel.driver'].__file__})", flush=True)
    if "save" in opts:
        # incremental: one M at a time, so an interrupted run keeps what it has (M already in the file are skipped)
        if os.path.exists(opts["save"]):
            allh = json.load(open(opts["save"]))
        for M in Ms:
            if str(M) in allh:
                print(f"  M = {M}: already saved")
                continue
            allh[str(M)] = ref_hashes(M, threads)
            json.dump(allh, open(opts["save"] + ".tmp", "w"), indent=1)
            os.replace(opts["save"] + ".tmp", opts["save"])
        print(f"saved {sum(len(v) for v in allh.values())} hashes to {opts['save']}")
        return 0
    for M in Ms:
        allh[str(M)] = ref_hashes(M, threads)
    want = json.load(open(opts["compare"]))
    bad = 0
    n = 0
    for M, h in allh.items():
        if M not in want:
            print(f"  M = {M}: not in the reference")
            bad += 1
            continue
        for k, v in h.items():
            n += 1
            same = want[M].get(k) == v
            bad += not same
            print(f"  M = {M:>3} {k:24s} {v[:16]} {'bit-identical' if same else 'DIFFERS from ' + str(want[M].get(k))[:16]}")
    print(f"PASS: {n} outputs bit-identical" if not bad else f"FAIL: {bad} of {n} outputs differ")
    return 1 if bad else 0


# ------------------------------------------------------------------ jets
JET_MUT_KAPPA = 22


def jet_hashes(M, threads, mutate=0, segs=None, inp=None):
    """the residual's Taylor coefficients on the state jet z_0 + h v at the D = 3.7 state resampled to M (v a fixed
    seeded direction of size 1e-3, Delta excluded): Solver.residual_jet at nout 8 and 20 (its N 8 and 32 lanes), and at
    M 32 and 48 Solver.residual_jet_q at nout 8 and 20 (its N 8 and 24 lanes), as SHA-256 hashes, the plan used
    (segs when given) and the input z (inp = (zh, zl) when given; at M 32 it is the M 48 state resampled by resample_z, whose
    exact path gives the same bits on every machine; the stored jets_inputs.npz holds the Mac's numpy resample)"""
    s, zh, zl, m = solver_at(M, threads, segs=segs)
    own = sha(np.concatenate([zh, zl]))
    if inp is not None:
        zh, zl = np.ascontiguousarray(inp[0]), np.ascontiguousarray(inp[1])
    v = 1e-3 * np.random.default_rng(7).uniform(-1, 1, len(zh))
    v[-1] = 0.0
    z = np.zeros(len(zh))
    out = {}
    t0 = time.time()
    for nout in (8, 20):
        Hs, Ls = s.residual_jet([zh, v], [zl, z], nout, mutate)
        out[f"jet_dd_n{nout}_hi"], out[f"jet_dd_n{nout}_lo"] = sha(np.concatenate(Hs)), sha(np.concatenate(Ls))
        if M in (32, 48):
            F = s.residual_jet_q([(zh, zl, z, z), (v, z, z, z)], nout, mutate)
            for q in range(4):
                out[f"jet_qd_n{nout}_{q}"] = sha(np.concatenate([np.asarray(f[q]) for f in F]))
    plan = [list(map(float, g)) for g in m["segs_used"]]
    print(f"  M = {M} (N = {s.size}, from {m['source']}, plan {'given' if segs is not None else 'own'}, sha "
          f"{sha(np.concatenate([np.asarray(g) for g in plan]))[:16]}; input {'given' if inp is not None else 'own'}, "
          f"this machine's input sha {own[:16]}): {len(out)} jet outputs in {time.time() - t0:.0f} s", flush=True)
    return out, plan, (zh, zl, own)


def jets(opts):
    """bit-identity of the jet residuals (the dd jet and the qd jet), as ref for the solver: --save=F with one build,
    --compare=F with another; --mutate=kappa runs the jets with model.rs JET_MUT_KAPPA, which must make --compare fail.
    --save stores each M's plan with its hashes (key "plans"), and --compare runs on those plans, so the comparison
    holds across operating systems at the M whose plan is computed (M 32, whose input is resampled);
    a reference without plans is compared on this machine's own plans."""
    Ms = [int(v) for v in str(opts.get("Ms", "32,48,64")).split(",")]
    threads = int(opts.get("threads", 2))
    mutate = JET_MUT_KAPPA if opts.get("mutate") == "kappa" else 0
    want = json.load(open(opts["compare"])) if "compare" in opts else {}
    plans = want.get("plans", {})
    # the inputs beside the reference (F_inputs.npz), so that a resampled input (M 32) is the same on every machine
    fin = opts["compare"][:-5] + "_inputs.npz" if "compare" in opts else None
    inputs = np.load(fin) if fin and os.path.exists(fin) else {}
    runs = {str(M): jet_hashes(M, threads, mutate, plans.get(str(M)),
                               (inputs[f"zh_{M}"], inputs[f"zl_{M}"]) if f"zh_{M}" in inputs else None) for M in Ms}
    allh = {M: r[0] for M, r in runs.items()}
    for M, r in runs.items():
        if M in want.get("inputs", {}):
            print(f"  M = {M:>3} input: this machine's {r[2][2][:16]}, the reference's {want['inputs'][M][:16]}"
                  f" ({'the same' if r[2][2] == want['inputs'][M] else 'DIFFERENT'})")
    if "save" in opts:
        json.dump(dict(allh, plans={M: r[1] for M, r in runs.items()}, inputs={M: r[2][2] for M, r in runs.items()}),
                  open(opts["save"], "w"), indent=1)
        np.savez(opts["save"][:-5] + "_inputs.npz", **{f"{q}_{M}": r[2][i] for M, r in runs.items() for i, q in enumerate(("zh", "zl"))})
        print(f"saved {sum(len(v) for v in allh.values())} hashes, {len(runs)} plans and inputs to {opts['save']}")
        return 0
    bad = n = 0
    for M, h in allh.items():
        for k, v in h.items():
            n += 1
            same = want.get(M, {}).get(k) == v
            bad += not same
            print(f"  M = {M:>3} {k:18s} {v[:16]} {'bit-identical' if same else 'DIFFERS from ' + str(want.get(M, {}).get(k))[:16]}")
    print(f"PASS: {n} outputs bit-identical" if not bad else f"FAIL: {bad} of {n} outputs differ")
    return 1 if bad else 0


# ------------------------------------------------------------------ lu
LU_MUT_NOREFINE = 7  # model.rs QD_MUT_NOREFINE: the horizon solves without their refinement


def sha_parts(parts):
    """sha(np.concatenate(parts)) of float64 arrays, without the concatenation (a Jacobian's parts are 60-250 MB)"""
    h = hashlib.sha256()
    for p in parts:
        h.update(np.ascontiguousarray(np.asarray(p, dtype=np.float64)).tobytes())
    return h.hexdigest()


def lu_rhs(n, q):
    """the right-hand sides of the LU solves, q parts: the unit vector of Delta, and a fixed seeded direction whose
    each part is 1e-17 times the one before, so that every part of the quad- and octo-double LU's solve is read"""
    e = [np.zeros(n) for _ in range(q)]
    e[0][-1] = 1.0
    rng = np.random.default_rng(11)
    return {"delta": e, "dir": [1e-17 ** p * rng.uniform(-1, 1, n) for p in range(q)]}


def lu_hashes(M, threads, mutate=0, segs=None, inp=None, keep=None, skip=()):
    """the quad-double paths at M 32 and 48 (residual_q, jacobian_q, newton_q and qlu_solve with the factors it
    kept) and the octo-double paths at M 32 (residual_o, jacobian_o, newton_o and olu_solve), at the state z_0 itself,
    as SHA-256 hashes of every output's parts: the solves are by b = e_Delta and by a seeded direction, J x = b and
    J^T x = b; the plan (segs when given) and the input (inp = (zh, zl) when given) are hashed as outputs. keep, a
    dict, receives each output's parts as arrays (the arrays option of lu, for sizing the differences between builds);
    skip names octo-double work left out: jacobian_o (newton_o forms the same Jacobian again), newton_o (and with it
    olu_solve, which reads its LU)"""
    s, zh, zl, m = solver_at(M, threads, segs=segs)
    own = sha(np.concatenate([zh, zl]))
    if inp is not None:
        zh, zl = np.ascontiguousarray(inp[0]), np.ascontiguousarray(inp[1])
    n = len(zh)
    z = np.zeros(n)
    plan = [list(map(float, g)) for g in m["segs_used"]]
    out = {"input": sha(np.concatenate([zh, zl])), "plan": sha(np.concatenate([np.asarray(g) for g in plan]))}
    t0 = time.time()

    def put(name, parts):
        out[name] = sha_parts(parts)
        if keep is not None:
            keep[name] = [np.array(p, dtype=np.float64) for p in parts]
        print(f"    M = {M} {name:20s} {out[name][:16]} at {time.time() - t0:.0f} s", flush=True)

    def solves(name, solve, q):
        for tag, b in lu_rhs(n, q).items():
            for tr in (False, True):
                put(f"{name}_{tag}{'_t' if tr else ''}", solve(*b, tr) if q == 4 else solve(b, tr))

    put("residual_q", s.residual_q(zh, zl, z, z, mutate))
    put("jacobian_q", s.jacobian_q(zh, zl, z, z, mutate))
    r = s.newton_q(zh, zl, z, z, mutate)
    put("newton_q_dz", r[0:4])
    put("newton_q_F", r[4:6])
    put("newton_q_piv", [np.array(r[6:8])])
    solves("qlu", s.qlu_solve, 4)
    if M == 32:
        o = [zh, zl] + [z] * 6
        put("residual_o", s.residual_o(o, mutate))
        if "jacobian_o" not in skip:
            put("jacobian_o", s.jacobian_o(o, mutate))
        if "newton_o" not in skip:
            r = s.newton_o(o, mutate)
            put("newton_o_dz", r[0])
            put("newton_o_F", r[1:3])
            put("newton_o_piv", [np.array(r[3:5])])
            solves("olu", s.olu_solve, 8)
    print(f"  M = {M} (N = {n}, from {m['source']}, plan sha {out['plan'][:16]}, input sha {out['input'][:16]}, this "
          f"machine's own input {own[:16]}): {len(out)} outputs in {time.time() - t0:.0f} s", flush=True)
    return out


def lu(opts):
    """bit-identity of the quad-double and octo-double Newton paths and their LU solves, as jets for the jet residuals:
    --save=F with one build, --compare=F with another (--arrays=A.npz also saves every output's parts, keys
    M/output/part, for sizing a difference; the Jacobians are 60-250 MB each); --inputs=J is the jets reference (J.json
    with its plans, and J_inputs.npz), whose plans and inputs both runs use, so that no resampling enters;
    --mutate=norefine (model.rs QD_MUT_NOREFINE) must make --compare fail. Ms: 32 (quad and octo) and 48 (quad);
    the octo kernel is M 32 only.
    --skip=jacobian_o,newton_o leaves out the octo Jacobian (about half of the octo time) and the octo step; a compare
    then covers the outputs it computed"""
    Ms = [int(v) for v in str(opts.get("Ms", "32,48")).split(",")]
    threads = int(opts.get("threads", 2))
    mutate = LU_MUT_NOREFINE if opts.get("mutate") == "norefine" else 0
    skip = set(str(opts.get("skip", "")).split(",")) - {""}
    if "save" in opts and (skip or mutate):
        raise SystemExit("lu: --save with --skip or --mutate would store a reference that is not the full, unmutated one")
    fin = opts["inputs"]
    plans = json.load(open(fin))["plans"]
    inputs = np.load(fin[:-5] + "_inputs.npz")
    want = json.load(open(opts["compare"])) if "compare" in opts else {}
    keep = {str(M): {} for M in Ms}
    allh = {str(M): lu_hashes(M, threads, mutate, plans[str(M)], (inputs[f"zh_{M}"], inputs[f"zl_{M}"]),
                              keep[str(M)] if "arrays" in opts else None, skip)
            for M in Ms}
    if "arrays" in opts:
        np.savez(opts["arrays"], **{f"{M}/{k}/{i}": p for M, kp in keep.items() for k, parts in kp.items()
                                    for i, p in enumerate(parts)})
        print(f"saved the outputs' arrays to {opts['arrays']}")
    if "save" in opts:
        json.dump(allh, open(opts["save"], "w"), indent=1)
        print(f"saved {sum(len(v) for v in allh.values())} hashes to {opts['save']}")
        return 0
    bad = n = 0
    for M, h in allh.items():
        for k, v in h.items():
            n += 1
            same = want.get(M, {}).get(k) == v
            bad += not same
            print(f"  M = {M:>3} {k:20s} {v[:16]} {'bit-identical' if same else 'DIFFERS from ' + str(want.get(M, {}).get(k))[:16]}")
    left = f" (left out: {','.join(sorted(skip))})" if skip else ""
    print((f"PASS: {n} outputs bit-identical" if not bad else f"FAIL: {bad} of {n} outputs differ") + left)
    return 1 if bad else 0


# ------------------------------------------------------------------ block vs dense
def relmax(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.abs(a - b).max() / max(np.abs(b).max(), 1e-300))


VARIANTS = {"f64x4": dict(tangents=4), "f64x1": dict(tangents=1), "dd4": dict(tangents=4, dd_base=True)}


def block_vs_dense(M, threads, mutate=0, quiet=False, variant="f64x4"):
    kw = VARIANTS[variant]
    s, zh0, zl0, m = solver_at(M, threads)
    e = np.zeros(s.size)
    e[-1] = 1.0
    r = dict(M=M, N=s.size, mutate=mutate, variant=variant, points={})
    for label, (zh, zl) in (("state", (zh0, zl0)), ("perturbed", perturb(zh0, zl0, 1e-6, 1e-8, 1))):
        t = time.time()
        dh, dl, Fh, Fl, p0, p1 = s.newton_mixed(zh, zl, block=False, **kw)
        td = time.time() - t
        dz_d = np.asarray(dh) + np.asarray(dl)
        y_d = np.add(*s.lu_solve_t(e, np.zeros(s.size)))
        th, tl = dd_add(zh, zl, np.asarray(dh), np.asarray(dl))
        c_d = np.add(*s.chord(th, tl)[:2])
        t = time.time()
        bh, bl, Gh, Gl, q0, q1 = s.newton_mixed(zh, zl, block=True, block_mutate=mutate, **kw)
        tb = time.time() - t
        nbytes, isblock, _, _ = s.lu_info()
        dz_b = np.asarray(bh) + np.asarray(bl)
        y_b = np.add(*s.lu_solve_t(e, np.zeros(s.size)))
        c_b = np.add(*s.chord(th, tl)[:2])
        same_F = bool(np.array_equal(np.asarray(Fh).view(np.uint64), np.asarray(Gh).view(np.uint64))
                      and np.array_equal(np.asarray(Fl).view(np.uint64), np.asarray(Gl).view(np.uint64)))
        # rounding floor of the dense f64 LU: the same right-hand side with the dense double-double LU of Jf
        Jf = np.asarray(s.jacobian_f64(zh, zl, **kw))
        s.lu_factor(Jf)
        nF = (-np.asarray(Fh), -np.asarray(Fl))
        dz_dd = np.add(*s.lu_solve(*nF))
        y_dd = np.add(*s.lu_solve_t(e, np.zeros(s.size)))
        floor = max(relmax(dz_d, dz_dd), relmax(y_d, y_dd))
        p = dict(F=dd_norm(Fh, Fl), residual_bit_identical=same_F, dz=relmax(dz_b, dz_d), sens=relmax(y_b, y_d),
                 chord=relmax(c_b, c_d), floor_dz=relmax(dz_d, dz_dd), floor_sens=relmax(y_d, y_dd),
                 dDelta_dense=float(dz_d[-1]), dDelta_block=float(dz_b[-1]), piv_dense=[p0, p1], piv_block=[q0, q1],
                 t_dense=round(td, 2), t_block=round(tb, 2), lu_mb_block=round(nbytes / 2 ** 20, 1),
                 lu_mb_dense=round(16 * (8 * ((s.size + 7) // 8)) * s.size / 2 ** 20, 1))
        lim = max(100 * floor, 1e-12)
        p["limit"] = lim
        p["passed"] = bool(same_F and p["dz"] <= lim and p["sens"] <= lim and p["chord"] <= lim)
        r["points"][label] = p
        if not quiet:
            print(f"  M = {M} (N = {s.size}) {variant} {label:9s}: |F| {p['F']:.1e}, residual bit-identical {same_F}; block vs dense: "
                  f"dz {p['dz']:.1e}, dDelta/dF {p['sens']:.1e}, chord {p['chord']:.1e}; floor (dense f64 vs dd LU) "
                  f"{p['floor_dz']:.1e} / {p['floor_sens']:.1e}; limit {lim:.0e} -> {'pass' if p['passed'] else 'FAIL'}; "
                  f"{td:.1f} s dense, {tb:.1f} s block; LU {p['lu_mb_block']} MB block vs {p['lu_mb_dense']} MB dense",
                  flush=True)
    r["passed"] = all(p["passed"] for p in r["points"].values())
    return r


def block(opts):
    Ms = [int(v) for v in str(opts.get("Ms", "16,48,80,128")).split(",")]
    threads = int(opts.get("threads", 2))
    mut = MUT[opts["mutate"]] if opts.get("mutate") else 0
    rs = [block_vs_dense(M, threads, mut, variant=v) for M in Ms for v in str(opts.get("variants", "f64x4")).split(",")]
    ok = all(r["passed"] for r in rs)
    print(("MUTATED (" + opts["mutate"] + "): " if mut else "") + ("PASS" if ok else "FAIL"))
    if "json" in opts:
        json.dump(rs, open(opts["json"], "w"), indent=1)
    if opts.get("expect_fail"):
        print("  expected to fail:", "it did (the control fires)" if not ok else "it PASSED: the control does not fire")
        return 0 if not ok else 1
    return 0 if ok else 1


def controls(opts):
    fired = []
    for mname in MUT:
        r = block_vs_dense(48, int(opts.get("threads", 2)), MUT[mname], quiet=False)
        fired.append(not r["passed"])
        print(f"  control {mname}: {'fires' if not r['passed'] else 'DOES NOT FIRE'}")
    print(f"controls: {sum(fired)} of {len(fired)} fire", "PASS" if all(fired) else "FAIL")
    return 0 if all(fired) else 1


def zdiff(a, b):
    dh, dl = dd_add(a[0], a[1], -b[0], -b[1])
    d = dh + dl
    return abs(float(d[-1])) / abs(float(a[0][-1])), float(np.abs(d[:-1]).max() / np.abs(a[0][:-1]).max())


def converge(opts):
    M = int(opts.get("M", 80))
    threads = int(opts.get("threads", 2))
    tol = float(opts.get("tol", 1e-28))
    s, zh0, zl0, m = solver_at(M, threads)
    zh, zl = perturb(zh0, zl0, 1e-6, 1e-8, 1)
    out = dict(M=M, N=s.size, tol=tol, runs={})
    sols = {}
    for name, blk, start in (("dense", False, (zh, zl)), ("block", True, (zh, zl)),
                             ("control", False, perturb(zh0, zl0, -1e-6, 1e-8, 2))):
        print(f" {name}:", flush=True)
        t = time.time()
        a, b, hist = newton_solve(s, *start, tol=tol, it_max=12, verbose=True, jac="f64", mixed=dict(block=blk))
        a, b = np.asarray(a), np.asarray(b)
        sols[name] = (a, b)
        out["runs"][name] = dict(newton_calls=len(hist), F=dd_norm(*s.residual(a, b)), seconds=round(time.time() - t, 1),
                                 Delta=float(a[-1]), Delta_lo=float(b[-1]))
    ctl = zdiff(sols["dense"], sols["control"])
    dD, dZ = zdiff(sols["dense"], sols["block"])
    lim = (max(1e-27, 10 * ctl[0]), max(1e-27, 10 * ctl[1]))
    ok = all(r["F"] <= tol for r in out["runs"].values()) and dD <= lim[0] and dZ <= lim[1]
    out.update(block_vs_dense_Delta=dD, block_vs_dense_z=dZ, control_Delta=ctl[0], control_z=ctl[1], passed=ok)
    for k, r in out["runs"].items():
        print(f"  {k:8s}: {r['newton_calls']} Newton calls, |F| {r['F']:.1e}, {r['seconds']} s, Delta {r['Delta']!r} {r['Delta_lo']:+.3e}")
    print(f"  block vs dense: Delta {dD:.1e}, max|dz|/max|z| {dZ:.1e}; control (dense, two starts) {ctl[0]:.1e}, {ctl[1]:.1e}"
          f" -> {'PASS' if ok else 'FAIL'}")
    if "json" in opts:
        json.dump(out, open(opts["json"], "w"), indent=1)
    return 0 if ok else 1


# ------------------------------------------------------------------ lift and profile at large M
class Timed:
    """a Solver proxy that times newton_mixed and residual calls"""

    def __init__(self, s):
        self.s = s
        self.t = {"newton_mixed": [], "residual": []}

    def __getattr__(self, k):
        f = getattr(self.s, k)
        if k in self.t:
            def g(*a, **kw):
                t = time.time()
                r = f(*a, **kw)
                self.t[k].append(time.time() - t)
                return r
            return g
        return f


def lift(opts):
    """two-pass lift through lowD_dd.solve_point (every accepted Newton step checkpointed; a rerun resumes, and skips a
    pass whose converged state exists), then a timing of one Newton step at the solution (prof)"""
    import argparse
    import lowD_dd
    M = int(opts["M"])
    threads = int(opts.get("threads", 2))
    tol = float(opts.get("tol", 1e-28))
    tol1 = float(opts.get("tol1", 1e-14))
    accept = max(tol, float(opts.get("accept", 1e-25)))   # the final pass converges below this at its floor
    floor = float(opts.get("floor_ratio", 0.1))           # its floor: a step that cuts |F| by less than 10x
    tag = opts.get("tag", "highm")
    jac = opts.get("jac", "f64")
    from hpkernel.driver import JACS
    if jac not in JACS:
        raise SystemExit(f"lift: --jac must be one of {JACS}, not {jac!r}")
    start = opts.get("start", STATE(80))
    outp = opts.get("out", os.path.join(HERE, "data", "lowD_highM", "lift_D3.7.jsonl"))
    points = outp.replace(".jsonl", "_points.jsonl")
    os.makedirs(os.path.dirname(outp), exist_ok=True)
    # the kernel decides the step plan, and a checkpoint resumes only under the plan it was made with
    import hpkernel
    so = next((os.path.join(os.path.dirname(hpkernel.__file__), f) for f in os.listdir(os.path.dirname(hpkernel.__file__))
               if f.endswith((".so", ".pyd"))), hpkernel.__file__)
    print(f"hpkernel {so}, built {time.strftime('%Y-%m-%d %H:%M', time.gmtime(os.path.getmtime(so)))} UTC", flush=True)
    zh, zl, m = load(start)
    D, Mo, nodes = m["D"], m["M"], list(m["nodes"])
    renoded = None
    if opts.get("nodes"):
        new = [float(v) for v in str(opts["nodes"]).split(",")]
        if new != nodes:
            # re-node the start at its own M (driver.renode: the new node states from the old solution by Taylor
            # integration from the nearest old node below, or the centre series); h = 0.001: the default 0.004 blows up
            # toward a node at 0.9 at M = 160 (|F| 8e9)
            from hpkernel.driver import renode
            s0 = make_solver(D, Mo, nodes=nodes, kt=m["kt"], kc=m["kc"], ks=m["ks"], threads=threads)
            s0.set_segs(m.get("segs") or s0.plan(zh, zl, 1e-30, 0.05))
            zh, zl = renode(s0, zh, zl, nodes, new, Mo, h=float(opts.get("renode_h", 0.001)))
            zh, zl = np.asarray(zh), np.asarray(zl)
            renoded = f"{nodes[0]}..{nodes[-1]} ({len(nodes)}) -> {new[0]}..{new[-1]} ({len(new)})"
            nodes = new
    m = dict(m, **{k: int(opts[k]) for k in ("kc", "ks") if opts.get(k)})   # the lifted solves' series orders
    if os.path.exists(outp) and any(json.loads(ln).get("M") == M and json.loads(ln).get("tag", "highm") == tag
                                    for ln in open(outp) if ln.strip()):
        print(f"D {D} M {M}: already in {outp}")
        return 0
    kw = dict(nodes=nodes, kt=m["kt"], kc=m["kc"], ks=m["ks"], threads=threads)
    log = lambda t: print(t, flush=True)  # noqa: E731

    def ns(tg, tl, acc=None, fr=0.0):
        return argparse.Namespace(out=points, tag=tg, resume=True, kt=m["kt"], kcs=m["kc"], ks=m["ks"], tol_step=1e-30,
                                  hmax=0.05, solver="newton", it_max=int(opts.get("it_max", 14)), tol=tl,
                                  accept=acc or tl, floor_ratio=fr, lm=0, jac=jac, threads=threads, svd=0, dn_its=2, w=24)

    def last_rec(tg_tol):
        r = None
        for ln in open(points):
            x = json.loads(ln)
            if x["M"] == M and abs(x["D"] - D) < 1e-9 and x.get("converged") and (x["F"] <= tg_tol):
                r = x
        return r

    t0 = time.time()
    if M != Mo:
        zh, zl = resample_z(zh + zl, Mo, M, len(nodes))
    s = make_solver(D, M, **kw)
    if opts.get("no_replan"):
        ok, zh, zl = lowD_dd.solve_point(D, M, zh, zl, f"lift from {os.path.basename(start)}, start plan",
                                         ns(tag, tol, accept, floor), nodes, STATES, log, segs=s.plan(zh, zl, 1e-30, 0.05))
        passes = [last_rec(accept)] if ok else []
    else:
        # pass 1 on the resampled start's own plan, to tol1; pass 2 on the plan of the pass-1 state, to tol
        ok, zh, zl = lowD_dd.solve_point(D, M, zh, zl, f"lift from {os.path.basename(start)}, pass 1", ns(tag + "_p1", tol1),
                                         nodes, STATES, log, segs=s.plan(zh, zl, 1e-30, 0.05))
        passes = [last_rec(tol1)] if ok else []
        if ok:
            segs2 = s.plan(zh, zl, 1e-30, 0.05)
            s.set_segs(segs2)
            F2 = dd_norm(*s.residual(zh, zl))
            if not (np.isfinite(F2) and F2 <= 1e-12):
                print(f" re-planned residual {F2:.1e}: pass 2 on the pass-1 plan instead", flush=True)
                segs2 = load(os.path.join(STATES, f"{tag}_p1_D{lowD_dd.dname(D)}_M{M}.npz"))[2]["segs"]
            ok, zh, zl = lowD_dd.solve_point(D, M, zh, zl, "pass 2 (re-planned)", ns(tag, tol, accept, floor), nodes, STATES,
                                             log, segs=segs2)
            if ok:
                passes.append(last_rec(accept))
    if not ok:
        print(f"D {D} M {M}: NOT converged", flush=True)
        return 1
    fin = passes[-1]
    # one Newton step at the solution, timed by part (the same Jacobian without the tau derivative for its share)
    zh, zl, mm = load(os.path.join(STATES, f"{tag}_D{lowD_dd.dname(D)}_M{M}.npz"))
    s.set_segs(mm["segs"])
    t = time.time(); s.residual(zh, zl); t_res = time.time() - t
    t = time.time(); s.newton_mixed(zh, zl); t_nm = time.time() - t
    nbytes, isblock, t_fill, t_fac = s.lu_info()
    t_jac = None if t_fill is None else jacobian_seconds(s, t_nm)
    t_nodtau = None
    if isblock and not opts.get("no_dtau_timing"):
        t = time.time(); s.newton_mixed(zh, zl, jac_mutate=1); t_nodtau = jacobian_seconds(s, time.time() - t)
    rec = dict(D=D, M=M, N=s.size, tag=tag, Delta=fin["Delta"], Delta_lo=fin["Delta_lo"], F=fin["F"], converged=True,
               start=os.path.basename(start), start_M=Mo, renoded=renoded, nodes=nodes, kt=m["kt"], kc=m["kc"], ks=m["ks"], tol_step=1e-30,
               hmax=0.05, steps=fin["steps"], steps_pass1=passes[0]["steps"] if len(passes) > 1 else None,
               its=[p["its"] for p in passes], tail_c=fin["tail_c"], tail_h=fin["tail_h"],
               t_its=[p.get("t_its") for p in passes], s_residual=round(t_res, 2), s_newton_step=round(t_nm, 2),
               s_jacobian=None if t_jac is None else round(t_jac, 2), s_factor=None if t_fac is None else round(t_fac, 2),
               s_fill=None if t_fill is None else round(t_fill, 2),
               s_jacobian_no_dtau=None if t_nodtau is None else round(t_nodtau, 2), lu_mb=round(nbytes / 2 ** 20, 1),
               lu_block=isblock, load=lowD_dd.load_avg(), peak_rss_mb=peak_rss_mb(), threads=threads,
               wall=round(time.time() - t0, 1), jac=jac)
    with open(outp, "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(f"D {D} M {M}: Delta {rec['Delta']:.16f} ({rec['Delta_lo']:+.2e}) |F| {rec['F']:.1e}; steps {rec['steps_pass1']} -> "
          f"{rec['steps']}; tails {rec['tail_c']:.0e} {rec['tail_h']:.0e}; Newton step {rec['s_newton_step']} s (residual "
          f"{rec['s_residual']} s, Jacobian {rec['s_jacobian']} s, factor {rec['s_factor']} s, Jacobian without d/dtau "
          f"{rec['s_jacobian_no_dtau']} s); LU {rec['lu_mb']} MB; peak RSS {rec['peak_rss_mb']} MB; load {rec['load']}", flush=True)
    return 0


def profile(opts):
    M = int(opts["M"])
    threads = int(opts.get("threads", 2))
    reps = int(opts.get("reps", 2))
    path = opts.get("start")
    # --plan_tol / --hmax: a coarser Taylor plan than the solves' (1e-30, 0.05) for timing and memory at large M; the
    # Jacobian's time is about proportional to the steps, the LU's and its memory do not depend on them
    plan = (float(opts.get("plan_tol", 1e-30)), float(opts.get("hmax", 0.05)))
    s, zh, zl, m = solver_at(M, threads, path=path, plan=plan)
    if opts.get("steps_per_seg"):
        # n equal Taylor steps per segment: the residual is inaccurate, but the Jacobian's structure and the block LU (and
        # so the memory) are those of any plan, and its time is the per-step cost times the number of steps (with one
        # step per segment the Taylor values overflow at M = 384: a non-finite pivot)
        nodes, n = m["nodes"], int(opts["steps_per_seg"])
        s.set_segs([[nodes[b - 1] + (nodes[b] - nodes[b - 1]) * k / n for k in range(n + 1)] for b in range(1, len(nodes))])
    out = dict(M=M, N=s.size, threads=threads, state=m["source"], plan=list(plan),
               steps=sum(len(g) - 1 for g in s.get_segs()), residual=[], newton_mixed=[], jac=[], factor=[])
    for _ in range(reps):
        t = time.time(); s.residual(zh, zl); out["residual"].append(round(time.time() - t, 2))
        t = time.time(); s.newton_mixed(zh, zl, block=True); tw = time.time() - t
        out["newton_mixed"].append(round(tw, 2))
        _, _, tfill, tf = s.lu_info()
        out["jac"].append(round(jacobian_seconds(s, tw), 2))
        out.setdefault("fill", []).append(round(tfill, 2))
        out["factor"].append(round(tf, 2))
        # the same Jacobian without the tau derivative (Ctx::mutate 1): its time difference is the tau derivative's
        if not opts.get("no_dtau_split"):
            t = time.time(); s.newton_mixed(zh, zl, block=True, jac_mutate=1)
            out.setdefault("jac_no_dtau", []).append(round(jacobian_seconds(s, time.time() - t), 2))
    out["lu_mb"] = round(s.lu_info()[0] / 2 ** 20, 1)
    out["load"] = lowD_dd.load_avg()
    out["peak_rss_mb"] = peak_rss_mb()
    print(json.dumps(out), flush=True)
    if "out" in opts:
        with open(opts["out"], "a") as f:
            f.write(json.dumps(out) + "\n")
    return 0


# ------------------------------------------------------------------ scaled series
SCALED_STATES = {192: "lowDhm_x0.000625-0.95_D3.1500_M192.npz", 256: "lowDhm_x0.000625-0.95_D3.1500_M256.npz"}


def scaled_hashes(M, threads, jac_mutate=0):
    """hashes of the D = 3.15 state's outputs at M (its own kc 100, ks 250 and plan): the centre and horizon series in x
    (Solver.series, unscaled), the residual, and one newton_mixed step in block storage (step, residual, pivots)"""
    zh, zl, m = load(os.path.join(HERE, "data", "lowD_states", SCALED_STATES[M]))
    s = make_solver(m["D"], M, nodes=m["nodes"], kt=m["kt"], kc=m["kc"], ks=m["ks"], threads=threads)
    s.set_segs(m["segs"])
    out = {}
    for which, name in ((0, "centre"), (1, "horizon")):
        h, l = s.series(zh, zl, which)
        out[name + "_hi"], out[name + "_lo"] = sha(h), sha(l)
        out[name + "_finite"] = bool(np.isfinite(np.asarray(h)).all())
    fh, fl = s.residual(zh, zl)
    out["residual_hi"], out["residual_lo"] = sha(fh), sha(fl)
    dh, dl, Fh, Fl, p0, p1 = s.newton_mixed(zh, zl, block=True, jac_mutate=jac_mutate)
    out["step_hi"], out["step_lo"], out["piv"] = sha(dh), sha(dl), sha(np.array([p0, p1]))
    return out


def scaled(opts):
    """bit-identity of the power-of-two scaled series (notes/HIGH_M.md 9.5) at D = 3.15, M = 192 and 256, kc 100:
    --save=F with a build before the scaling, --compare=F with the scaled build; the control (Ctx::mutate 6, the scale
    wrong at one order in the f64 Jacobian's centre series) must change the Newton step."""
    threads = int(opts.get("threads", 2))
    Ms = [int(v) for v in str(opts.get("Ms", "192,256")).split(",")]
    if "save" in opts:
        allh = {str(M): scaled_hashes(M, threads) for M in Ms}
        json.dump(allh, open(opts["save"], "w"), indent=1)
        print(f"saved {sum(len(v) for v in allh.values())} hashes to {opts['save']}")
        return 0
    want = json.load(open(opts["compare"]))
    bad = 0
    for M in Ms:
        got = scaled_hashes(M, threads)
        for k, v in got.items():
            same = want[str(M)].get(k) == v
            bad += not same
            print(f"  M = {M} {k:16s} {'bit-identical' if same else 'DIFFERS'}", flush=True)
    Mc = Ms[0]
    ctl = scaled_hashes(Mc, threads, jac_mutate=6)
    fired = ctl["step_hi"] != want[str(Mc)]["step_hi"]
    print(f"control (scale wrong at order 7, M = {Mc}): Newton step {'differs: fires' if fired else 'unchanged: DOES NOT FIRE'}")
    ok = bad == 0 and fired
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    global RESAMPLE
    pos, opts = opts_of(sys.argv[1:])
    RESAMPLE = opts.get("resample", RESAMPLE)
    cmd = pos[0] if pos else "block"
    return {"ref": ref, "jets": jets, "lu": lu, "block": block, "controls": controls, "converge": converge, "lift": lift, "profile": profile,
            "scaled": scaled}[cmd](opts)


if __name__ == "__main__":
    sys.exit(main())
