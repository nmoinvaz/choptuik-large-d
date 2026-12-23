#!/usr/bin/env python3
"""The double-double solver below D = 5: Delta at one D for a list of tau resolutions M, from an f64 seed or a saved
double-double state, with what is needed to judge convergence (notes/LOW_D.md).

    python3 lowD_dd.py OUT.jsonl --seed F64.npy [--kc_seed 47] --Ms 64,96 [options]
    python3 lowD_dd.py OUT.jsonl --start STATE.npz [--D D_new] [--history a.npz,b.npz,...] --Ms 96 [options]

--seed: a converged f64 solution (solver/data/neB_kc47_rk2_D*.npy: x_K = 0.6 layout, kc --kc_seed), resampled to the
first M (the recipe of hp/compare/dd_D5.py); several comma-separated f64 solutions with --D: Lagrange interpolation
of them to D. --start: a double-double state (hpkernel.driver.save format), resampled if its M differs and re-noded
(driver.renode) if --nodes differs; with --D the solve is at D_new (a continuation step; with --history, Lagrange
extrapolation through the given states and the start, oldest first, all at the same M and nodes).
A solve that does not reach |F| < --accept (1e-24) is recorded with converged false and saved as *_fail.npz, and the
remaining M are skipped. --Dlist d1,d2,...: after the start point, continuation at the last M through these D
(predictor through the last <= 4 converged states; a failed D gets the midpoint inserted, down to --min_step); with
--auto_nodes each converged point's series tails are checked and the nodes extended (first node halved, a node 0.1
further out) when a tail exceeds --tail_max (1e-30), the point being re-solved on the new nodes. Every Newton step is
checkpointed (--resume continues an interrupted run and skips converged (D, M)). Plain Newton from an f64 seed resampled straight to M = 64 fails at D = 4 (|F| 4e-2: the
seed lacks harmonics 49-63); go through M = 48 first, with --solver dn.
Options: --nodes (default 0.02,0.05,0.1,0.16,0.23,0.3,0.4,0.5,0.6), --kt 36 (Taylor order in x), --kcs 60 (centre
series terms), --ks 100 (horizon series terms), --tol_step 1e-32 (Taylor step tolerance), --hmax 0.05, --tol 1e-29,
--it_max 14, --threads 2, --tag (state file prefix), --solver newton|dn (dn: deflated Newton, driver.deflated_newton),
--w 24 (dn: weak directions frozen in its first phase), --svd N (also the N weakest singular values of the Jacobian at
the solution, by inverse subspace iteration with the stored LU), --lm N (Levenberg-Marquardt iterations if Newton
stalls), --jac dd|f64 (f64: the plain Newton steps use the f64 Jacobian, Solver.newton_mixed; the residual and so
the solution stay double-double; the LU kept for the sensitivities is then the f64 Jacobian's, which changes them by
about 1e-7 relative; notes/MIXED_PRECISION.md).
Each M appends one record to OUT.jsonl: Delta (hi, lo), |F|, iterations, seconds, the steps of the Taylor plan,
max |dDelta/dF| per block, the series tails, the linearised Delta correction, and the centre slope's odd harmonics
|F_k| (k = 1, 3, ..., M - 1; F = sqrt(D - 2) dp/dx at x = 0, normalised as amplitudes of cos/sin pairs). The state is saved
as <tag>_D<D>_M<M>.npz in --states (default: OUT's folder). OUT and --states must be in a task folder of the raw-data
repository (raw_out.py; --allow_unraw writes anyway).
"""
import argparse
import hashlib
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("DSS_SOLVER_DIR", os.path.normpath(os.path.join(HERE, "..", "solver")))
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402

sys.path.insert(0, HERE)
from raw_out import FLAG, HELP, require_raw  # noqa: E402
from hpkernel.driver import (dd_add, deflated_newton, delta_correction, load, lm_solve, make_solver, newton_solve, predict,  # noqa: E402
                             renode, resample_z, save, seed_from_f64, weak_subspace, _normal_solve)

NL = [0.02, 0.05, 0.1, 0.16, 0.23, 0.3, 0.4, 0.5, 0.6]


def harmonics(f):
    """odd harmonics |c_k| (k = 1, 3, ...) of an antiperiodic field given on the half grid (M points)"""
    M = len(f)
    c = np.fft.rfft(np.r_[f, -f]) / M          # amplitude of cos/sin pair: |2 c_k / N| with N = 2M
    return np.abs(c[1::2])


def fill_tail(z, M, K, kc, klo=None):
    """Seed improvement: the f64 seed has no harmonics above kc; extend every field's harmonics k = kc+2, ..., < M by
    the geometric trend (modulus and phase linear in k) fitted on its harmonics klo..kc-2 of the same parity (the top
    one, kc, is depressed by the truncation). A field whose fitted modulus grows is left alone."""
    klo = klo if klo is not None else kc - 16
    pars = ["odd", "even"] + ["odd", "odd", "even", "even"] * K + ["odd", "even"]
    z = np.array(z, float)
    for j, p in enumerate(pars):
        f = z[j * M:(j + 1) * M]
        full = np.r_[f, -f] if p == "odd" else np.r_[f, f]
        c = np.fft.rfft(full)
        par = 1 if p == "odd" else 0
        kf = np.array([k for k in range(klo, kc - 1) if k % 2 == par])
        if len(kf) < 4 or np.any(np.abs(c[kf]) == 0):
            continue
        sl, ic = np.polyfit(kf, np.log(np.abs(c[kf])), 1)
        ph = np.unwrap(np.angle(c[kf]))
        ps, pc = np.polyfit(kf, ph, 1)
        if sl >= 0:
            continue
        kn = np.array([k for k in range(kc + 1, M) if k % 2 == par])
        c[kn] = np.exp(ic + sl * kn) * np.exp(1j * (pc + ps * kn))
        full2 = np.fft.irfft(c, n=2 * M)
        z[j * M:(j + 1) * M] = full2[:M]
    return z


def reintegrate(s, zh, zl, nodes, M, h=0.002):
    """Seed improvement: every node state recomputed from the seed's centre data, by the centre series at nodes[0]
    and the double-double Taylor integrator outward from node to node (as driver.renode), so that all centre-side
    blocks are consistent at this M and the mismatch sits in the horizon block."""
    zh = np.array(zh, float)
    zl = np.array(zl, float)
    ch, cl = s.series(zh, zl, 0)
    ch = (np.asarray(ch) + np.asarray(cl)).reshape(-1, 4, M)
    v = np.zeros((4, M))
    for k in range(ch.shape[0] - 1, -1, -1):
        v = v * nodes[0] + ch[k]
    sh, sl = v.ravel(), np.zeros(4 * M)
    zh[2 * M:2 * M + 4 * M] = sh
    zl[2 * M:2 * M + 4 * M] = 0.0
    for i in range(1, len(nodes)):
        nst = max(2, int(np.ceil((nodes[i] - nodes[i - 1]) / h)))
        xs = list(np.linspace(nodes[i - 1], nodes[i], nst + 1))
        xs[-1] = nodes[i]
        sh, sl = s.integrate(zh, zl, sh, sl, xs)
        sh, sl = np.asarray(sh), np.asarray(sl)
        zh[2 * M + 4 * M * i:2 * M + 4 * M * (i + 1)] = sh
        zl[2 * M + 4 * M * i:2 * M + 4 * M * (i + 1)] = sl
    return zh, zl


def tails(s, zh, zl, nodes, M):
    """max_k |c_n(k)| x^n over the last 3 orders n of the centre (x = first node) and horizon (x = 1 - last node)
    series; from the scaled coefficients c_n sigma^n where the kernel has them (no overflow; notes/HIGH_M.md 9.5)"""
    out = []
    for which, x in ((0, nodes[0]), (1, 1 - nodes[-1])):
        try:
            h, l = s.series(zh, zl, which, True)
            sig = s.series_scale(which)
        except TypeError:           # a kernel before the scaled series
            h, l = s.series(zh, zl, which)
            sig = 1.0
        c = np.abs((h + l).reshape(-1, 4, M)).max(axis=(1, 2))
        k = np.arange(len(c))
        out.append(float((c * (x / sig) ** k)[-3:].max()))
    return out


def sensitivity(s, M):
    L = s.size
    e = np.zeros(L)
    e[-1] = 1.0
    yh, yl = s.lu_solve_t(e, np.zeros(L))
    nb = (L - 1) // (4 * M)
    return [float(np.abs(yh[b * 4 * M:(b + 1) * 4 * M]).max()) for b in range(nb)]


def weakest(s, w, iters=10):
    """w weakest singular values (and the Delta component of their right vectors) by inverse subspace iteration on
    (J^T J)^-1 with the stored LU (f64 directions; Rayleigh-Ritz at the end)"""
    V = weak_subspace(s, w, iters=iters)
    W = _normal_solve(s, V)
    H = V.T @ W
    ev, U = np.linalg.eigh((H + H.T) / 2)
    X = V @ U
    X /= np.linalg.norm(X, axis=0)
    sig = 1 / np.sqrt(np.maximum(ev, 1e-300))
    o = np.argsort(sig)
    return [float(f"{sig[i]:.3e}") for i in o], [float(f"{abs(X[-1, i]):.2e}") for i in o]


def peak_rss_mb():
    """the process's peak resident memory in MB: the resource module on Unix (ru_maxrss is in kB on Linux and in bytes
    on macOS); on Windows psutil's peak working set if psutil is installed, else None"""
    try:
        import resource
    except ImportError:
        try:
            import psutil
            return round(psutil.Process().memory_info().peak_wset / 2**20, 1)
        except (ImportError, AttributeError):
            return None
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2**20 if sys.platform == "darwin" else 1024), 1)


def load_avg():
    """the 1-minute load average (None where the OS has none, e.g. Windows)"""
    try:
        return round(os.getloadavg()[0], 2)
    except (AttributeError, OSError):
        return None


def start_fingerprint(zh, zl, segs=None):
    """sha256 of a solve's start (both words of the state, and the step plan handed in, if any): a checkpoint is resumed
    only by the solve that wrote it, never by a later attempt at the same (D, M) from another start (notes/LOW_D.md 12)"""
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(zh, dtype=np.float64).tobytes())
    h.update(np.ascontiguousarray(zl, dtype=np.float64).tobytes())
    h.update(json.dumps(segs, default=float).encode() if segs is not None else b"own plan")
    return h.hexdigest()[:16]


def resume_checkpoint(ckpt, fp, log, mutate=False):
    """(zh, zl, meta) of the checkpoint ckpt if it was written from the start with fingerprint fp, else None; a
    checkpoint from another start (or from before fingerprints) is renamed to *_stale.npz and kept. mutate: the former
    rule, any checkpoint resumed (the control of test_ckpt_resume.py)"""
    if not os.path.exists(ckpt):
        return None
    zh, zl, mc = load(ckpt)
    if mutate or mc.get("start") == fp:
        return zh, zl, mc
    stale = ckpt[:-len(".npz")] + "_stale.npz"
    os.replace(ckpt, stale)
    log(f"checkpoint {ckpt} is from another start (its start {mc.get('start')}, this one {fp}): set aside as {stale}; "
        "solving from this start")
    return None


def chord_phase(s, zh, zl, tol, start_below, max_steps, log, mutate=0, *, newton_F=None):
    """Chord steps with the LU stored in s (the last Newton call's): one residual and one block solve each (s.chord), no
    Jacobian. Starts only when max |F| at z is below start_below; a trial z + dz is taken when its max |F| is at most half
    the current one, and the phase ends converged (max |F| < tol), at the first rejected trial, or after max_steps.
    With newton_F, the max |F| the last Newton step started from, the phase starts when max |F| at z is at most a tenth
    of it instead of below start_below, and it also ends at the residual floor: a taken step of max |dz| at most 1e-12
    that cuts max |F| by less than 10x.
    mutate (the controls of test_chord.py): 1, the step's sign flipped (every trial must be rejected); 2, flipped and
    taken without the test (the guard removed). Returns zh, zl, records, converged.
    After a Newton call this is Shamanskii's method with m set by the halving test (V. E. Shamanskii, Ukrain. Mat. Zh. 19
    (1967) 118-122, as cited in arXiv:1609.03328; C. T. Kelley, Solving Nonlinear Equations with Newton's Method, SIAM
    2003, Sec. 2.4)."""
    ch, cl, Fh, Fl = s.chord(zh, zl)
    F = float(np.abs(np.asarray(Fh) + np.asarray(Fl)).max())
    recs = []
    if not (F <= 0.1 * newton_F if newton_F is not None else F < start_below):  # a NaN fails both
        return zh, zl, recs, False
    for c in range(max_steps):
        if F < tol:
            return zh, zl, recs, True
        if mutate:
            ch, cl = -np.asarray(ch), -np.asarray(cl)
        th, tl = dd_add(zh, zl, ch, cl)
        ch2, cl2, Fh2, Fl2 = s.chord(th, tl)
        F2 = float(np.abs(np.asarray(Fh2) + np.asarray(Fl2)).max())
        ok = F2 <= 0.5 * F or mutate == 2
        recs.append(dict(chord=c, F=F, F_trial=F2, dz=float(np.abs(np.asarray(ch) + np.asarray(cl)).max()), accepted=ok))
        log(f"    chord {c}: max|F| {F:.2e} -> {F2:.2e} {'taken' if ok else 'rejected'}")
        if not ok:
            break
        at_floor = newton_F is not None and recs[-1]["dz"] <= 1e-12 and F2 > 0.1 * F
        zh, zl, ch, cl, F = th, tl, ch2, cl2, F2
        if at_floor and F >= tol:  # the floor rule of AGENTS.md: a fresh Jacobian goes on from here
            log(f"    reuse stopped at max|F| {F:.2e}, max|dz| {recs[-1]['dz']:.2e}, refreshing Jacobian")
            break
    return zh, zl, recs, F < tol


STALL_NOTICE = []


def stall_in_driver():
    """True when the installed driver.newton_solve has the stall rule (its option stall, #925). An hpkernel built before
    it has not, and solve_point then applies the same rule itself, with one residual evaluation per step."""
    import inspect
    return "stall" in inspect.signature(newton_solve).parameters


def dname(D):
    """D in a state's file name: 4 decimals when D has at most 4, else 6. Steps below 1e-4 give D with 5 decimals, and
    at 4 those round onto a neighbour's name, whose converged state a resume would then take as this D's (#343)"""
    return f"{D:.4f}" if abs(D * 1e4 - round(D * 1e4)) < 1e-6 else f"{D:.6f}"


def last_step_taken(rec):
    """whether a converged Newton record moved z after its LU was formed: the step taken at a point below tol
    (driver._converged, "polished") or dd_last's exact step taken (exact_last without exact_last_rejected)"""
    return bool(rec.get("polished") or (rec.get("exact_last") and not rec.get("exact_last_rejected")))


def floor_stop(hist, accept, ratio):
    """the residual-floor rule: (F_before, F_now) when |F| is below accept and the last full step (with its chord phase)
    cut it by less than ratio, else None. A full step's record carries the |F| at its start, so without chords the rule
    compares two starts and lags one step; a chord phase's record carries the |F| after it, so with chords it compares
    the last full step's start with the state after its chords and fires one full step earlier (#945: 3.10e-24 ->
    1.97e-24 after M 384's fourth step, which the starts-only rule saw only after the fifth)."""
    Fs = [h["F"] for h in hist if "lam" in h]
    if hist and "chords" in hist[-1] and Fs:
        F0, F1 = Fs[-1], hist[-1]["F"]
    elif len(Fs) >= 2:
        F0, F1 = Fs[-2], Fs[-1]
    else:
        return None
    return (F0, F1) if F1 < accept and F1 > ratio * F0 else None


# --plan_w's default: the weight w of the step cost k^2 + w k for the f64 Jacobian's Fun<4> lanes at M 320-384, which
# are 99.5% of a low-D Newton call (notes/LOW_D_SPEEDUP.md, "The Taylor order by the cost of planned steps")
PLAN_W = 20


def choose_kt(D, M, zh, zl, a, nodes, log, kc=None, ks=None):
    """--plan_auto 1: the run's Taylor order, chosen once by the cost of the planned steps (Solver.plan_auto, multishoot's
    plan_segments_auto; hp/src/plan_auto.rs) from the state z at its own M and D: the candidates around the order of
    least cost per unit length at --tol_step, then every order near the first choice, with the step cost k^2 + w k, w
    --plan_w. The run then plans with Solver.plan at that order as it would at --kt. A kernel without plan_auto keeps
    --kt, with a notice."""
    s0 = make_solver(D, M, nodes=nodes, kt=a.kt, kc=kc or a.kcs, ks=ks or a.ks, threads=a.threads)
    if not hasattr(s0, "plan_auto"):
        log(f"--plan_auto 1: this hpkernel has no Solver.plan_auto (built before it); the run keeps --kt {a.kt}")
        return a.kt
    t0 = time.time()
    kt, segs, passes, dropped = s0.plan_auto(np.asarray(zh, float), np.asarray(zl, float), a.tol_step, a.hmax, w=a.plan_w)
    steps = sum(len(g) - 1 for g in segs)
    cands = "; ".join(" ".join(f"{k}:{'-' if st is None else sum(st)}" for k, st, _ in p) for p in passes)
    log(f"--plan_auto 1: Taylor order {kt} ({steps} steps at --tol_step {a.tol_step:g}, step cost k^2 + {a.plan_w} k) "
        f"instead of --kt {a.kt}; candidates (order:steps) {cands}" + (f"; dropped (overflow) {dropped}" if dropped else "")
        + f"; {time.time() - t0:.1f} s")
    return kt


def solve_point(D, M, zh, zl, src, a, nodes, outdir, log, segs=None):
    """one (D, M) solve with checkpoints; returns (converged, zh, zl). segs: the Taylor step points to use (default:
    planned from the start z with --tol_step, --hmax; a checkpoint's own plan takes precedence on resume)"""
    t0 = time.time()
    done = os.path.join(outdir, f"{a.tag}_D{dname(D)}_M{M}.npz")
    if a.resume and os.path.exists(done):
        zh, zl, _ = load(done)
        log(f"D {D} M {M}: already converged ({done}); skipped")
        return True, zh, zl
    ckpt = os.path.join(outdir, f"{a.tag}_D{dname(D)}_M{M}_ckpt.npz")
    fp = start_fingerprint(zh, zl, segs)
    meta_c = dict(D=D, M=M, nodes=nodes, kt=a.kt, kc=a.kcs, ks=a.ks, start=fp)
    res = resume_checkpoint(ckpt, fp, log) if a.resume else None
    if res is not None:
        zh, zl, mc = res
        log(f"resuming from checkpoint {ckpt} (iteration {mc.get('it')})")
    s = make_solver(D, M, nodes=nodes, kt=a.kt, kc=a.kcs, ks=a.ks, threads=a.threads)
    if res is not None and mc.get("segs"):
        segs = mc["segs"]             # keep the step plan of the interrupted run (the residual depends on it)
    s.set_segs(segs or s.plan(zh, zl, a.tol_step, a.hmax))
    meta_c["segs"] = s.get_segs()
    fh, fl = s.residual(zh, zl)
    F0 = float(np.abs(np.asarray(fh) + np.asarray(fl)).max())
    log(f"D {D} M {M}: L {s.size}, steps {sum(len(g) - 1 for g in s.get_segs())}, start |F| {F0:.1e}")
    hist = []
    if a.solver == "dn" and res is None:
        # deflated phase only (the weakest w directions removed from the step), then plain Newton below
        zh, zl, hist = deflated_newton(s, zh, zl, tol=a.tol, it_max=a.dn_its, w=a.w, verbose=True, jac=a.jac)
        save(ckpt, np.asarray(zh), np.asarray(zl), dict(meta_c, it=len(hist)))
    # optional (a.stall, default off): the stall rule, driver.newton_solve(stall=...): a.stall accepted steps that together
    # do not bring max |F| below a.stall_factor of its value before them fail the solve (#925). Its window counts the
    # steps of this call of solve_point, so a resumed solve starts a new one.
    stall, stall_factor = getattr(a, "stall", 0), getattr(a, "stall_factor", 0.5)
    in_driver = bool(stall) and stall_in_driver()
    if stall and not in_driver and not STALL_NOTICE:
        STALL_NOTICE.append(True)
        log("  newton_solve: this hpkernel has no stall option (built before #925); solve_point applies the stall rule "
            "itself, one residual per step")
    # plain Newton with backtracking, one iteration per call so that every accepted step is checkpointed
    adaptive = getattr(a, "adaptive_chord", False)
    reuse = adaptive or getattr(a, "chord_from", 0)
    reuse_seconds = 0.0
    for it in range(a.it_max):
        if hist and (hist[-1].get("accepted") or ("lam" not in hist[-1] and "piv" in hist[-1] and hist[-1]["F"] < a.tol)
                     or "failed" in hist[-1] or hist[-1].get("chord_converged")):
            break
        kw = dict(stall=stall, stall_factor=stall_factor, prior=hist) if in_driver else {}
        log(f"D {D} M {M}: Newton call {it + 1} of at most {a.it_max}")  # the driver numbers each call's step 0
        zh, zl, h1 = newton_solve(s, zh, zl, tol=a.tol, it_max=1, verbose=True, jac=a.jac, **kw)
        hist += h1
        if any("lam" in h for h in h1):
            save(ckpt, np.asarray(zh), np.asarray(zl), dict(meta_c, it=len(hist)))
        Fb = [h["F"] for h in hist if "lam" in h]
        if stall and not in_driver and h1 and "lam" in h1[-1] and len(Fb) >= stall:
            # the driver's rule at script level: max |F| at the accepted point, the residual its line search evaluated
            fh, fl = s.residual(zh, zl)
            F1 = float(np.abs(np.asarray(fh) + np.asarray(fl)).max())
            if not F1 < a.tol and not F1 <= stall_factor * Fb[-stall]:
                hist.append(dict(it=0, F=F1, failed="stall", F_from=Fb[-stall], steps=stall, Delta=float(zh[-1]),
                                 script=True))
        if hist and hist[-1].get("failed") == "stall":
            log(f"D {D} M {M}: |F| {hist[-1]['F_from']:.2e} -> {hist[-1]['F']:.2e} over {stall} accepted steps, not "
                f"below {stall_factor:g} of it (a stall); giving up")
            break
        # optional (a.chord_from or a.adaptive_chord, default off): after a full step, chord steps with that step's LU
        # while |F| halves each step (notes/LOW_D_SPEEDUP.md, step 3); the final LU refresh below then serves the
        # sensitivities
        if reuse and h1 and h1[-1].get("lam") == 1.0:
            started = time.perf_counter()
            # the chords aim at a.chord_tol, the run's final tol, while a.tol still ends this solve: in a first pass to
            # 1e-14 they go on to the floor, as Newton's last step does, so the second pass is planned on that state
            zh, zl, recs, conv = chord_phase(
                s, zh, zl, min(a.tol, getattr(a, "chord_tol", a.tol)), getattr(a, "chord_from", 0),
                getattr(a, "chord_max", 20), log, getattr(a, "chord_mutate", 0),
                newton_F=h1[-1]["F"] if adaptive else None)
            reuse_seconds += time.perf_counter() - started
            if recs and not conv:
                conv = (recs[-1]["F_trial"] if recs[-1]["accepted"] else recs[-1]["F"]) < a.tol
            if recs:
                hist.append(dict(chords=recs, chord_converged=conv, F=recs[-1]["F_trial"] if recs[-1]["accepted"] else recs[-1]["F"]))
                save(ckpt, np.asarray(zh), np.asarray(zl), dict(meta_c, it=len(hist)))
        # optional fail-fast (a.stop_lam, default off): two damped steps in a row with line-search factor <= stop_lam
        # mean Newton is wandering in the weak directions (hp/lowD_highM.py; notes/HIGH_M.md section 5.4)
        lams = [h.get("lam") for h in hist if "lam" in h]
        if getattr(a, "stop_lam", 0) and len(lams) >= 2 and max(lams[-2:]) <= a.stop_lam:
            log(f"D {D} M {M}: two steps with line-search factors {lams[-2]:g}, {lams[-1]:g} <= {a.stop_lam:g}; giving up")
            break
        # optional (a.floor_ratio, default off): stop at the residual floor, when |F| is below a.accept and the last
        # step reduced it by less than this factor (at M = 256 the floor is 2-4e-28, above a tolerance of 1e-28)
        fl = floor_stop(hist, a.accept, a.floor_ratio) if getattr(a, "floor_ratio", 0) else None
        if fl:
            log(f"D {D} M {M}: |F| {fl[0]:.1e} -> {fl[1]:.1e}: below {a.accept:g} and no longer falling (the residual "
                f"floor); stopping")
            break
    Fh, Fl = s.residual(zh, zl)
    F = float(np.abs(np.asarray(Fh) + np.asarray(Fl)).max())
    if a.lm and not F < a.accept:
        log("  Newton stalled; Levenberg-Marquardt")
        zh, zl, h2 = lm_solve(s, zh, zl, tol=a.tol, it_max=a.lm, verbose=True, newton_after=1e-22)
        hist = hist + h2
        Fh, Fl = s.residual(zh, zl)
        F = float(np.abs(np.asarray(Fh) + np.asarray(Fl)).max())
    zh, zl = np.asarray(zh), np.asarray(zl)
    reuse_stats = {}
    if reuse:
        trials = [r for step in hist for r in step.get("chords", [])]
        reuse_stats.update(adaptive_chord=adaptive, chord_trials=len(trials), chord_taken=sum(r["accepted"] for r in trials),
                           chord_seconds=round(reuse_seconds, 3))
    if not F < a.accept:
        # not converged: record it, keep the state under a _fail name (a start for a retry), no sensitivities
        dt = time.time() - t0
        rec = dict(D=D, M=M, Delta=float(zh[-1]), Delta_lo=float(zl[-1]), F=F, its=len(hist), seconds=round(dt, 1),
                   nodes=nodes, kt=a.kt, kcs=a.kcs, ks=a.ks, tol_step=a.tol_step, hmax=a.hmax, solver=a.solver,
                   source=src, threads=a.threads, converged=False, **reuse_stats)
        if hist and "failed" in hist[-1]:
            rec["failed"] = hist[-1]["failed"]      # why Newton stopped: "line search" or "stall"
        with open(a.out, "a") as f:
            f.write(json.dumps(rec) + "\n")
        save(os.path.join(outdir, f"{a.tag}_D{dname(D)}_M{M}_fail.npz"), zh, zl,
             dict(D=D, M=M, nodes=nodes, kt=a.kt, kc=a.kcs, ks=a.ks))
        log(f"D {D} M {M}: NOT converged, |F| {F:.1e} after {len(hist)} iterations ({dt:.0f}s); stopping")
        return False, zh, zl
    # the LU stored in s must be at the final z for the sensitivities: the solvers' last s.newton call is at the
    # returned z when they stopped on tol (last record without a step taken); otherwise refresh it (one Jacobian).
    # A converged record whose step was then taken (the driver's last step, "polished", or dd_last's exact step) has
    # the LU of the point before that step (#947); lu_mutate "stale" skips its refresh (test_fresh_lu.py's control)
    last = hist[-1] if hist else {}
    moved = last_step_taken(last) and getattr(a, "lu_mutate", "") != "stale"
    if "piv" in last and not moved and ("lam" not in last or last.get("accepted") or "failed" in last):
        pmin, pmax = last["piv"]
    else:
        _, _, Fh, Fl, pmin, pmax = s.newton_mixed(zh, zl) if a.jac == "f64" else s.newton(zh, zl)
    dt = time.time() - t0
    sens = sensitivity(s, M)
    tc, th = tails(s, zh, zl, nodes, M)
    p1 = zh[:M] + zl[:M]
    hk = harmonics(np.sqrt(D - 2) * p1)
    rec = dict(D=D, M=M, Delta=float(zh[-1]), Delta_lo=float(zl[-1]), F=F, its=len(hist), seconds=round(dt, 1),
               nodes=nodes, kt=a.kt, kcs=a.kcs, ks=a.ks, tol_step=a.tol_step, hmax=a.hmax,
               steps=sum(len(g) - 1 for g in s.get_segs()), piv=(pmin, pmax), sens_max=max(sens),
               sens=[float(f"{v:.2e}") for v in sens], tail_c=tc, tail_h=th,
               dDelta_est=delta_correction(s, Fh, Fl), F_harm=[float(f"{v:.4e}") for v in hk],
               solver=a.solver, source=src, threads=a.threads, converged=True, **reuse_stats)
    if a.jac != "dd":
        rec.update(jac=a.jac)
    if peak_rss_mb() is not None:
        rec.update(peak_rss_mb=peak_rss_mb())
    # seconds of each Newton iteration of this run (Newton step plus its line search; resumed iterations not included)
    rec.update(t_its=[h["t"] for h in hist if "t" in h and h.get("lm") is None])
    # the Newton steps' seconds by part, through newton_solve's records (driver.newton_step): the call's wall clock,
    # its residual, Jacobian, factorization and solve; which part a faster Jacobian would cut (#945, notes/LOW_D.md
    # 17). t_jac is the call less the other three (#1040); in records without t_call_its it is Solver.step_timing's
    # second entry, which in block storage is only the staircase blocks' copy
    for part in ("t_call", "t_res", "t_jac", "t_lu", "t_solve"):
        v = [h[part] for h in hist if part in h and h.get("lm") is None]
        if v:
            rec[part + "_its"] = [round(float(x), 1) for x in v]
    if a.svd:
        t1 = time.time()
        sv, dc = weakest(s, a.svd)
        rec.update(weak_sv=sv, weak_delta=dc, svd_seconds=round(time.time() - t1, 1))
    with open(a.out, "a") as f:
        f.write(json.dumps(rec) + "\n")
    save(done, zh, zl, dict(D=D, M=M, nodes=nodes, kt=a.kt, kc=a.kcs, ks=a.ks, segs=s.get_segs()))
    if os.path.exists(ckpt):
        os.remove(ckpt)
    log(f"D {D} M {M}: Delta {zh[-1]:.16f} ({zl[-1]:+.2e}) |F| {F:.1e} its {len(hist)} {dt:.0f}s "
        f"dDelta/dF max {max(sens):.1e} tails {tc:.0e} {th:.0e} dDelta_est {rec['dDelta_est']:+.1e}")

    return True, zh, zl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--seed")
    ap.add_argument("--kc_seed", type=int, default=47)
    ap.add_argument("--start")
    ap.add_argument("--D", type=float, default=None)
    ap.add_argument("--history", default="")
    ap.add_argument("--Ms", default="64")
    ap.add_argument("--nodes", default=None)
    ap.add_argument("--seed_nodes", default=None, help="nodes of the f64 seed's layout (default the x_K = 0.6 set); the "
                    "seed is re-noded to --nodes when they differ")
    ap.add_argument("--kt", type=int, default=36)
    ap.add_argument("--plan_auto", type=int, default=0, choices=[0, 1], help="1: the Taylor order chosen once by the "
                    "cost of the planned steps from the start (choose_kt; 0, the default: --kt)")
    ap.add_argument("--plan_w", type=int, default=PLAN_W, help="--plan_auto 1: the weight w of the step cost k^2 + w k")
    ap.add_argument("--kcs", type=int, default=60)
    ap.add_argument("--ks", type=int, default=100)
    ap.add_argument("--tol_step", type=float, default=1e-32)
    ap.add_argument("--hmax", type=float, default=0.05)
    ap.add_argument("--tol", type=float, default=1e-29)
    ap.add_argument("--accept", type=float, default=1e-24, help="a solve counts as converged below this |F|")
    ap.add_argument("--it_max", type=int, default=14)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--tag", default="lowD")
    ap.add_argument("--solver", default="newton", choices=["newton", "dn"])
    ap.add_argument("--w", type=int, default=24)
    ap.add_argument("--dn_its", type=int, default=2, help="dn: iterations of the deflated phase before plain Newton")
    ap.add_argument("--resume", action="store_true", help="start each (D, M) from its checkpoint if there is one, and "
                    "skip a (D, M) whose converged state exists")
    ap.add_argument("--Dlist", default="", help="after the start point: continue at the last M through these D "
                    "(comma list), predictor through the last <= 4 converged states; a failed D gets a midpoint inserted")
    ap.add_argument("--min_step", type=float, default=0.005, help="--Dlist: stop when the inserted step is below this")
    ap.add_argument("--auto_nodes", action="store_true", help="--Dlist: after each point, check the series tails and "
                    "re-node (first node halved / a node 0.1 further out) and re-solve if a tail exceeds --tail_max")
    ap.add_argument("--tail_max", type=float, default=1e-30)
    ap.add_argument("--fill_tail", action="store_true", help="--seed: extend the seed's harmonics above kc_seed by "
                    "each field's geometric trend (fill_tail)")
    ap.add_argument("--start_residual_only", action="store_true", help="print the start residual per block and exit")
    ap.add_argument("--reintegrate", action="store_true", help="recompute every node state of the start from its centre "
                    "data (reintegrate)")
    ap.add_argument("--svd", type=int, default=0)
    ap.add_argument("--lm", type=int, default=0)
    ap.add_argument("--states", default="", help="folder of the state files (default: OUT's folder)")
    ap.add_argument(FLAG, action="store_true", help=HELP)
    ap.add_argument("--jac", default="dd", choices=["dd", "f64"], help="f64: mixed-precision Newton (Solver.newton_mixed)")
    a = ap.parse_args()
    nodes = [float(v) for v in a.nodes.split(",")] if a.nodes else NL
    Ms = [int(m) for m in a.Ms.split(",")]
    outdir = a.states or os.path.dirname(os.path.abspath(a.out))
    require_raw(a.out, os.path.join(outdir, "x"), allow=a.allow_unraw)
    os.makedirs(outdir, exist_ok=True)
    log = lambda m: print(m, flush=True)

    seed_nodes = [float(v) for v in a.seed_nodes.split(",")] if a.seed_nodes else NL
    if a.seed and "," in a.seed:
        # several f64 solutions at one kc: Lagrange interpolation in D to --D (a seed between computed points)
        pts = [seed_from_f64(f, Ms[0], kc=a.kc_seed, nodes=seed_nodes) for f in a.seed.split(",")]
        if a.D is None:
            raise SystemExit("--seed with several files needs --D")
        D = a.D
        zh = predict([(p[0], p[1]) for p in pts], D)
        zl = np.zeros_like(zh)
        Mo, src = Ms[0], "interp:" + ",".join(os.path.basename(f) for f in a.seed.split(","))
        log(f"seed interpolated from D {[p[0] for p in pts]} to D {D}: Delta {zh[-1]:.12f}")
    elif a.seed:
        D, zh, zl = seed_from_f64(a.seed, Ms[0], kc=a.kc_seed, nodes=seed_nodes)
        Mo, src = Ms[0], os.path.basename(a.seed)
        log(f"seed {a.seed}: D {D}, f64 Delta {zh[-1]:.12f}")
    else:
        zh, zl, meta = load(a.start)
        D, Mo, src = meta["D"], meta["M"], os.path.basename(a.start)
        if list(meta["nodes"]) != nodes:
            # re-node: every new node's state from the old solution (driver.renode: Taylor integration from the
            # nearest old node below, or the centre series)
            s0 = make_solver(D, Mo, nodes=list(meta["nodes"]), kt=a.kt, kc=a.kcs, ks=a.ks, threads=a.threads)
            s0.set_segs(s0.plan(zh, zl, a.tol_step, a.hmax))
            zh, zl = renode(s0, zh, zl, list(meta["nodes"]), nodes, Mo)
            log(f"re-noded {meta['nodes']} -> {nodes}")
            src += " (re-noded)"
        if a.D is not None and abs(a.D - D) > 1e-12:
            hist = []
            for f in filter(None, a.history.split(",")):
                hh, hl, hm = load(f)
                if hm["M"] != Mo or list(hm["nodes"]) != nodes:
                    raise SystemExit(f"{f}: M/nodes differ from the start")
                hist.append((hm["D"], hh + hl))
            hist.append((D, zh + zl))
            if len(hist) > 1:
                zh = predict(hist, a.D)
                zl = np.zeros_like(zh)
            log(f"start {a.start} (D {D}, M {Mo}); predictor through {len(hist)} point(s) to D {a.D}: Delta {zh[-1]:.12f}")
            D = a.D
    if a.seed and a.fill_tail and Ms[0] > a.kc_seed + 1:
        zh = fill_tail(zh, Ms[0], len(seed_nodes), a.kc_seed)
        src += " (tail filled)"
        log(f"harmonics above {a.kc_seed} filled by the geometric trend of each field")
    if a.seed and seed_nodes != nodes:
        s0 = make_solver(D, Mo, nodes=seed_nodes, kt=a.kt, kc=a.kcs, ks=a.ks, threads=a.threads)
        s0.set_segs(s0.plan(zh, zl, a.tol_step, a.hmax))
        zh, zl = renode(s0, zh, zl, seed_nodes, nodes, Mo)
        log(f"seed re-noded {seed_nodes} -> {nodes}")
        src += " (re-noded)"
    if a.reintegrate:
        s0 = make_solver(D, Mo, nodes=nodes, kt=a.kt, kc=a.kcs, ks=a.ks, threads=a.threads)
        zh, zl = reintegrate(s0, zh, zl, nodes, Mo)
        src += " (node states re-integrated from the centre)"
        log("node states re-integrated from the centre data")
    if a.start_residual_only:
        for M in Ms:
            zz = resample_z(np.asarray(zh) + np.asarray(zl), Mo, M, len(nodes))[0] if M != Mo else np.asarray(zh) + np.asarray(zl)
            s = make_solver(D, M, nodes=nodes, kt=a.kt, kc=a.kcs, ks=a.ks, threads=a.threads)
            s.set_segs(s.plan(zz, np.zeros_like(zz), a.tol_step, a.hmax))
            fh, fl = s.residual(zz, np.zeros_like(zz))
            F = np.abs(np.asarray(fh) + np.asarray(fl))
            nb = (len(F) - 1) // (4 * M)
            log(f"D {D} M {M}: start |F| {F.max():.2e}; per block " + " ".join(f"{F[b * 4 * M:(b + 1) * 4 * M].max():.1e}" for b in range(nb)))
        return
    if a.plan_auto:
        a.kt = choose_kt(D, Mo, zh, zl, a, nodes, log)
    for M in Ms:
        if M != Mo:
            zh, zl = resample_z(np.asarray(zh) + np.asarray(zl), Mo, M, len(nodes))
            Mo = M
        ok, zh, zl = solve_point(D, M, zh, zl, src, a, nodes, outdir, log)
        if not ok:
            return
    if not a.Dlist:
        return
    # continuation at the last M through the listed D: predictor = Lagrange through the last <= 4 converged states
    M = Ms[-1]
    hist = [(D, np.asarray(zh) + np.asarray(zl))]
    targets = [float(v) for v in a.Dlist.split(",")]
    while targets:
        Dn = targets[0]
        zp = predict(hist[-4:], Dn)
        ok, zh2, zl2 = solve_point(Dn, M, zp, np.zeros_like(zp), f"continuation from D {hist[-1][0]}", a, nodes, outdir, log)
        if ok and a.auto_nodes:
            # series check at the converged point: a centre-series tail above tail_max at the first node halves it
            # (a new first node); a horizon tail above it adds a node 0.1 further out (u0 smaller). The point is
            # re-solved on the new nodes (a separate record and state) and the predictor restarts from it.
            s_ = make_solver(Dn, M, nodes=nodes, kt=a.kt, kc=a.kcs, ks=a.ks, threads=a.threads)
            tc, th = tails(s_, zh2, zl2, nodes, M)
            new = list(nodes)
            if tc > a.tail_max:
                new = [round(nodes[0] / 2, 6)] + new
            if th > a.tail_max and nodes[-1] < 0.85:
                new = new + [round(nodes[-1] + 0.1, 6)]
            if new != nodes:
                log(f"D {Dn}: series tails {tc:.0e} (centre) {th:.0e} (horizon) above {a.tail_max:.0e}: nodes {nodes} -> {new}")
                s_.set_segs(s_.plan(zh2, zl2, a.tol_step, a.hmax))
                zr, zrl = renode(s_, zh2, zl2, nodes, new, M)
                nodes = new
                a.tag = a.tag.split("_x")[0] + f"_x{nodes[0]:g}-{nodes[-1]:g}"    # states on the new nodes get their own names
                ok, zh2, zl2 = solve_point(Dn, M, zr, zrl, f"re-noded at D {Dn}", a, nodes, outdir, log)
                hist = []
        if ok:
            hist.append((Dn, np.asarray(zh2) + np.asarray(zl2)))
            targets.pop(0)
            continue
        Dm = round(0.5 * (hist[-1][0] + Dn), 6)
        if abs(Dm - hist[-1][0]) < a.min_step:
            log(f"continuation stops before D {Dn}: step below {a.min_step}")
            return
        log(f"D {Dn} failed; inserting D {Dm}")
        targets.insert(0, Dm)

if __name__ == "__main__":
    main()
