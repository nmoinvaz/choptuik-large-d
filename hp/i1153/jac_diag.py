#!/usr/bin/env python3
"""#1153: what limits the first Newton step at a state of the tilted chart; no Newton run.

    python3 jac_diag.py STATE.npz OUT_DIR [--A 2.5e-3] [--threads 10] [--tag diag] [--w 8] [--gmres 12]
                        [--perturb 1e-7 [--seed 1153]] [--allow_unraw]

At the state (the plan and valley angle are the state's own; A comes from the command line, as in pilot.py):
- F by residual block, field and harmonic (blocks: 0 the centre series, b the Taylor step node b-1 -> b, K the horizon series,
  then the phase row), with the tilted segment's block and the theta indices of min(c - x) and of the margin beside them;
- the weakest right singular directions of the Jacobian whose f64 LU the step uses (inverse subspace iteration on
  (J^T J)^-1, hpkernel.driver.weak_subspace): sigma, the share of each direction in the unknowns' sections, the three
  largest harmonics of its centre data (odd for p1, even for c0, on the half grid, near_null.harmonics), the iteration's
  stability (8 and 16 iterations); the directions are saved in OUT_DIR/<tag>_weak.npz (sigma, X);
- the linear model of the f64 step dz = -J_f64^-1 F: |F + lam J dz| (J dz exact, double-double, Solver.jvp) against the
  measured |F(z + lam dz)|, lam 0.5, 1, 1.5;
- the step of the exact Jacobian by GMRES preconditioned with that LU (gmres_refine, --gmres products, 0 skips): its |F + J x|
  and |F(z + x)|, and its distance to dz.
--perturb d makes the state z + d N(0, 1) on every unknown but Delta first (a state with a known answer, the control): the
linear model of the f64 step must hold there (|F + J dz| and |F(z + dz)| at most 1e-2 |F|), and the same test with the step
scaled by 1.5 must fail it (|F + 1.5 J dz| is 0.5 |F|). Exit 0 when the control passes, 1 when it does not or its mutation
passes; without --perturb the exit is 0.
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import pilot  # noqa: E402  (puts hp/ on the path)
import lowD_dd  # noqa: E402
from near_null import harmonics  # noqa: E402
from hpkernel.driver import (_normal_solve, dd_add, dd_axpy, dd_norm, gmres_refine, load, newton_step,  # noqa: E402
                             weak_subspace)
from raw_out import FLAG, HELP, require_raw  # noqa: E402


def blocks(F, M, K, b_valley):
    """per residual block: its name, max |F|, per field (p, m, a, c) the max and the theta index of it, and the harmonics of the
    grid values (rfft over the M theta points): the share of the squared norm at k <= 8, 8 < k <= M/4 and above"""
    nb = (len(F) - 1) // (4 * M)
    out = []
    for b in range(nb):
        blk = F[b * 4 * M:(b + 1) * 4 * M].reshape(4, M)
        name = "centre" if b == 0 else "horizon" if b == K else f"node {b - 1} -> {b}"
        sp = np.abs(np.fft.rfft(blk, axis=1)) ** 2
        tot = sp.sum(axis=1)
        share = lambda lo, hi: [float(x) for x in (sp[:, lo:hi].sum(axis=1) / np.where(tot > 0, tot, 1))]  # noqa: E731
        out.append(dict(block=b, name=name, valley=b == b_valley + 1, max=float(np.abs(blk).max()),
                        field_max=[float(np.abs(f).max()) for f in blk], theta_index=[int(np.abs(f).argmax()) for f in blk],
                        k_max=[int(s.argmax()) for s in sp], share_k_le_8=share(0, 9), share_8_to_M4=share(9, M // 4 + 1),
                        share_above=share(M // 4 + 1, None)))
    out.append(dict(block=nb, name="phase row", valley=False, max=float(abs(F[-1]))))
    return out


def sections(M, K):
    """the unknowns' sections, name -> slice: centre p1 c0, the K nodes, horizon m_h a_h, Delta"""
    s = {"centre": slice(0, 2 * M)}
    for k in range(K):
        s[f"node {k}"] = slice(2 * M + 4 * M * k, 2 * M + 4 * M * (k + 1))
    s["horizon"] = slice(2 * M + 4 * M * K, 4 * M * (K + 1))
    s["Delta"] = slice(4 * M * (K + 1), 4 * M * (K + 1) + 1)
    return s


def centre_harmonics(x, M, n=3):
    """the n largest harmonics of a direction's centre data: (field, k, |coefficient|), p1's odd and c0's even"""
    hs = [(f, k, c) for f, lo, par in (("p1", 0, 1), ("c0", M, 0)) for k, c in harmonics(x[lo:lo + M], par).items()]
    return [(f, int(k), float(c)) for f, k, c in sorted(hs, key=lambda t: -t[2])[:n]]


def singular(s, w, M, K, save=None):
    """the w smallest singular values of the Jacobian of the stored LU (Rayleigh-Ritz on the weak subspace), each with the
    share of its direction's squared norm per section of the unknowns, its centre data's largest harmonics and its Delta
    component; save, a path, keeps sigma and the directions"""
    out = {}
    for iters in (8, 16):
        V = weak_subspace(s, w, iters=iters)
        W = _normal_solve(s, V)
        H = V.T @ W
        ev, U = np.linalg.eigh((H + H.T) / 2)
        X = V @ U
        X /= np.linalg.norm(X, axis=0)
        sig = 1 / np.sqrt(np.maximum(ev, 1e-300))
        order = np.argsort(sig)
        out[iters] = (sig[order], X[:, order])
    sec = sections(M, K)
    sig, X = out[16]
    if save:
        np.savez(save, sigma=sig, X=X)
    rows = []
    for j in range(len(sig)):
        mass = {k: float((X[v, j] ** 2).sum()) for k, v in sec.items()}
        top = sorted(mass.items(), key=lambda kv: -kv[1])[:3]
        rows.append(dict(sigma=float(sig[j]), sigma_8_iters=float(out[8][0][j]), delta_component=float(X[-1, j]),
                         top_sections=[(k, round(v, 4)) for k, v in top], centre_harmonics=centre_harmonics(X[:, j], M)))
    return rows


def lin(s, zh, zl, Fh, Fl, dh, dl, Jh, Jl, lam):
    """|F + lam J dz| and |F(z + lam dz)|, max norms"""
    gh, gl = dd_axpy(lam, Jh, Jl, Fh, Fl)
    th, tl = dd_axpy(lam, dh, dl, zh, zl)
    Th, Tl = s.residual(th, tl)
    return dd_norm(gh, gl), dd_norm(Th, Tl)


def dump(base, out):
    tmp = base + ".json.new"
    with open(tmp, "w") as f:
        json.dump(out, f, indent=1)
    os.replace(tmp, base + ".json")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("state")
    ap.add_argument("out_dir")
    ap.add_argument("--A", type=float, default=1.45e-3)
    ap.add_argument("--kappa", type=float, default=5.5)
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--tag", default="diag")
    ap.add_argument("--w", type=int, default=8)
    ap.add_argument("--gmres", type=int, default=12)
    ap.add_argument("--perturb", type=float, default=0.0)
    ap.add_argument("--blocks_only", action="store_true", help="stop after the residual's blocks (no Jacobian)")
    ap.add_argument("--replan_all", action="store_true", help="first replan every segment at the state (pilot.py --replan keeps "
                    "the plans of all but the valley segment), and report F on both plans")
    ap.add_argument("--seed", type=int, default=1153)
    ap.add_argument("--tol_step", type=float, default=1e-30)
    ap.add_argument("--hmax", type=float, default=0.05)
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    require_raw(os.path.join(a.out_dir, "x"), allow=a.allow_unraw)
    zh, zl, meta, segs_t, iv = pilot.start_state(*load(a.state))
    M, D = int(meta["M"]), float(meta["D"])
    base = os.path.join(a.out_dir, f"{a.tag}_D{lowD_dd.dname(D)}_M{M}")
    os.makedirs(a.out_dir, exist_ok=True)
    logf = open(base + ".log", "a")

    def log(msg):
        line = f"{time.strftime('%H:%M:%S', time.gmtime())} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    t0 = time.time()
    log(f"{os.path.basename(base)}: {a.state}, A {a.A:g}, threads {a.threads}, perturb {a.perturb:g}, hp rev {pilot.git_rev()}")
    if a.perturb:
        r = np.random.default_rng(a.seed).standard_normal(len(zh))
        r[-1] = 0.0
        zh, zl = (np.asarray(x) for x in dd_axpy(a.perturb, r, np.zeros_like(r), zh, zl))
    ch = pilot.Chart(zh, zl, meta, a.threads, a.A, a.kappa, 0, a.tol_step, a.hmax, segs_t, iv, log)
    s, K = ch.s, len(ch.nodes)
    pr = ch.profile(zh, zl)
    log(f"state: {len(ch.segs[ch.b]) - 1} tilted steps, margin {pr['margin_min']:.3e} at xi {pr['margin_xi']:.6f} theta index "
        f"{pr['margin_theta_index']}, min(c-x) {pr['gap_min']:.3e} at xi {pr['gap_xi']:.6f} theta index {pr['gap_theta_index']}")
    if a.blocks_only:
        Fh, Fl = (np.asarray(x) for x in s.residual(zh, zl))
        dh = dl = np.zeros_like(Fh)
        pmin = pmax = float("nan")
    else:
        dh, dl, Fh, Fl, pmin, pmax, info = newton_step(s, zh, zl, "f64")
        dh, dl, Fh, Fl = (np.asarray(x) for x in (dh, dl, Fh, Fl))
        log(f"f64 step: |F| {dd_norm(Fh, Fl):.4e}, |dz| {dd_norm(dh, dl):.4e}, pivots {pmin:.2e}..{pmax:.2e} "
            f"({time.time() - t0:.0f} s)")
    F = Fh + Fl
    out = dict(state=os.path.basename(a.state), D=D, M=M, A=a.A, perturb=a.perturb, nodes=ch.nodes, valley_segment=ch.b,
               steps=len(ch.segs[ch.b]) - 1, F=dd_norm(Fh, Fl), dz=dd_norm(dh, dl), pivots=[pmin, pmax],
               margin_min=pr["margin_min"], margin_xi=pr["margin_xi"], margin_theta_index=pr["margin_theta_index"],
               gap_min=pr["gap_min"], gap_xi=pr["gap_xi"], gap_theta_index=pr["gap_theta_index"], rev=pilot.git_rev())
    # (5) where F sits
    bl = blocks(F, M, K, ch.b)
    out["blocks"] = bl
    for b in sorted(bl, key=lambda b: -b["max"])[:6]:
        extra = "" if "field_max" not in b else (f"; p m a c max {', '.join(f'{x:.2e}' for x in b['field_max'])} at theta index "
                                                 f"{b['theta_index']}, k of max {b['k_max']}, share k<=8 "
                                                 f"{', '.join(f'{x:.2f}' for x in b['share_k_le_8'])}, k>M/4 "
                                                 f"{', '.join(f'{x:.2f}' for x in b['share_above'])}")
        log(f"F block {b['block']} ({b['name']}{', the valley segment' if b['valley'] else ''}): max {b['max']:.3e}{extra}")
    np.savez(base + "_F.npz", Fh=Fh, Fl=Fl)
    if a.replan_all:
        old = [len(g) - 1 for g in ch.segs]
        plan = [list(g) for g in s.plan(zh, zl, a.tol_step, a.hmax)]
        new = [len(g) - 1 for g in plan]
        s.set_segs(plan)
        Gh, Gl = (np.asarray(x) for x in s.residual(zh, zl))
        out["plan_steps_old"], out["plan_steps_new"] = old, new
        out["F_replanned"], out["blocks_replanned"] = dd_norm(Gh, Gl), blocks(Gh + Gl, M, K, ch.b)
        log(f"all segments replanned: steps {old} -> {new}")
        log(f"|F| on the new plan {out['F_replanned']:.4e} (on the stored plan {out['F']:.4e})")
        for b in sorted(out["blocks_replanned"], key=lambda b: -b["max"])[:4]:
            log(f"new plan, F block {b['block']} ({b['name']}{', the valley segment' if b['valley'] else ''}): max {b['max']:.3e}"
                + ("" if "field_max" not in b else f"; p m a c max {', '.join(f'{x:.2e}' for x in b['field_max'])}"))
        if a.blocks_only:
            np.savez(base + "_Fnew.npz", Fh=Gh, Fl=Gl, plan_old=np.array(old), plan_new=np.array(new))
    dump(base, out)
    if a.blocks_only:
        log(f"done, blocks only ({time.time() - t0:.0f} s)")
        return 0
    # (3) the weakest singular directions
    try:
        sv = singular(s, a.w, M, K, base + "_weak.npz")
        out["singular"] = sv
        for j, r in enumerate(sv):
            log(f"sigma {j}: {r['sigma']:.4e} (8 iterations {r['sigma_8_iters']:.4e}), Delta component {r['delta_component']:.2e}, "
                f"mass in {r['top_sections']}, centre harmonics {[(f, k, f'{c:.2e}') for f, k, c in r['centre_harmonics']]}")
    except Exception as e:  # a failed stage leaves the others their results
        log(f"singular values raised {type(e).__name__}: {e}")
        out["singular_error"] = repr(e)
    dump(base, out)
    # (4) the linear model of the f64 step
    ok = True
    try:
        Jh, Jl = (np.asarray(x) for x in s.jvp(zh, zl, dh, dl, cut=True)[:2])
        out["linear"] = []
        for lam in (0.5, 1.0, 1.5):
            model, actual = lin(s, zh, zl, Fh, Fl, dh, dl, Jh, Jl, lam)
            out["linear"].append(dict(lam=lam, model=model, actual=actual, model_over_F=model / out["F"],
                                      actual_over_F=actual / out["F"]))
            log(f"linear model, lam {lam}: |F + lam J dz| {model:.3e} ({model / out['F']:.3e} |F|), |F(z + lam dz)| {actual:.3e} "
                f"({actual / out['F']:.3e} |F|)")
        if a.perturb:
            one = next(r for r in out["linear"] if r["lam"] == 1.0)
            mut = next(r for r in out["linear"] if r["lam"] == 1.5)
            passed = one["model_over_F"] <= 1e-2 and one["actual_over_F"] <= 1e-2
            fires = mut["model_over_F"] > 1e-2
            out["control"] = dict(passed=bool(passed), mutation_fires=bool(fires), bar=1e-2)
            ok = passed and fires
            log(f"control (perturb {a.perturb:g}): the f64 step {'passes' if passed else 'FAILS'} its bar 1e-2; the step scaled by "
                f"1.5 {'fails it as it must' if fires else 'PASSES it (the check cannot fail)'}")
    except Exception as e:
        log(f"linear model raised {type(e).__name__}: {e}")
        out["linear_error"] = repr(e)
        ok = not a.perturb
    dump(base, out)
    # (4b) the exact step by GMRES on the f64 LU
    if a.gmres:
        try:
            xh, xl, gi = gmres_refine(s, zh, zl, -Fh, -Fl, max_products=a.gmres, step_tol=1e-10, confirm=1, verbose=True)
            xh, xl = np.asarray(xh), np.asarray(xl)
            Xh, Xl = (np.asarray(v) for v in s.jvp(zh, zl, xh, xl, cut=True)[:2])
            model, actual = lin(s, zh, zl, Fh, Fl, xh, xl, Xh, Xl, 1.0)
            ddh, ddl = dd_add(xh, xl, -dh, -dl)
            out["exact_step"] = dict(products=gi["products"], converged=bool(gi["converged"]),
                                     changes=[float(c) for c in gi["changes"]], dz=dd_norm(xh, xl),
                                     diff_from_f64_step=dd_norm(ddh, ddl), model=model, actual=actual)
            log(f"exact step (GMRES, {gi['products']} products, converged {gi['converged']}): |x| {dd_norm(xh, xl):.4e}, |x - dz| "
                f"{dd_norm(ddh, ddl):.3e}, |F + J x| {model:.3e}, |F(z + x)| {actual:.3e}"
                + (f" (the f64 step: {out['linear'][1]['actual']:.3e})" if "linear" in out else ""))
        except Exception as e:
            log(f"the exact step raised {type(e).__name__}: {e}")
            out["exact_step_error"] = repr(e)
    out["wall_s"] = round(time.time() - t0, 1)
    dump(base, out)
    log(f"done ({out['wall_s']} s)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
