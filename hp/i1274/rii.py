#!/usr/bin/env python3
"""A mode's growth rate lam (gamma = 1 / lam) by residual inverse iteration on the mode matrix M(lam) (Neumaier, SIAM J.
Numer. Anal. 22, 914 (1985)): one factorization of M(sigma) at a shift sigma near the root, then per step the products
M(lam) x without the matrix (Solver.mode_jvp) and solves with the stored factors (mode_lu_solve). A determinant root
search forms and factors M(lam) at every one of its 7 to 15 evaluations.

    python3 i1274/rii.py OUT.jsonl STATE.npz --sigma=S [--tol=1e-13] [--max_it=8] [--match=valley|out|N] [--tilt]
                         [--A=1.45e-3] [--kappa=5.5] [--threads=6] [--hmax=0.05] [--seed=1] [--mutate=shift|chart]
                         [--storage=dense|block] [--plan=own|stored] [--newton=K [--compare] [--save=STATE.npz]] [--check_only] [--allow_unraw]
    python3 i1274/rii.py planted [--mutate=shift]

Each step k: lam_(k+1) is the root of f(lam) = w^T M(sigma)^-1 M(lam) x_k (secant method in lam, f is near linear
there), and x_(k+1) = x_k - M(sigma)^-1 M(lam_(k+1)) x_k, normalized to w^T x = 1 with w fixed by the start. The start
x_0 is two inverse-iteration steps at sigma from a fixed random vector. A fixed point has M(lam) x = 0 whatever the
factors are, so the factors set only the rate of convergence, about |sigma - lam*| / (the distance to the next
eigenvalue) per step. The run ends when lam moves by at most tol |lam| and the correction max|M(sigma)^-1 M(lam) x| by
at most tol max|x|, or at max_it. --storage=block factors M(sigma) in block storage (Solver.mode_lu's "block": f64
entries, no dense matrix and no M limit); the products stay exact, so only the rate of convergence changes.

planted: a 60 x 60 matrix function M(lam) = U diag(lam_i - lam + 0.05 (lam - lam_i)^2) V with U, V fixed and well
conditioned, whose eigenvalues lam_i are known exactly; from sigma = lam_3 + 1e-3 the run must return lam_3 within
1e-12 relative (bar written before the first run). --mutate=shift applies M(lam + 1e-9) in the products (on a state
and in planted), and planted must then fail.

On a state: the solver is mode_matched.py's (uniform or tau-mapped), on the matched layout of --match (the valley's
inner node by default) and, with --tilt, the valley segment on tilt_det.py's chart: the one stored in the state's meta
by tilt_newton.py when it has one; for a designed chart (i1153/renode.py, march_rn.py: the meta's valley segment, h and
h'), those as stored; for a state of i1153/pilot.py, that script's f64 chart from the state's iv, A and kappa (its
stored h_x and hp_x when present, else rebuilt by its code); else built from --A, --kappa and the state's valley angle.
--check_only stops after the state's |F| on that chart (and the --newton steps); its control --mutate=chart builds a pilot state's chart with A
1% larger (a designed chart: h and h' times 1.01), and the state's |F| must rise far above its rounding. The plan is
the state's own (tol 1e-32, --hmax), or with --plan=stored the steps the state was solved on (meta segs), and the
segments from the match node on run inward. A state solved outward on its stored plan solves the inward layout only to
their difference of discretization (3.5e-14 at D 3.0202, M 384), and a fresh plan can differ from the stored one by far
more (6.4e-7 at D 3.011, M 320, against 8.8e-28 on its stored plan). --newton=K takes K
mixed Newton steps there (Solver.newton_mixed) before the factorization, each logged with its |F|; with --compare
the iteration is rerun with the products at the state before them (the same factors) and lam's change is reported;
with --save the state is saved after each step, with the plan, match node and steps' |F| and dDelta in its meta. Rows: the factorization (sign and
ln|det M(sigma)|, pivots, seconds), then one per step (lam, its change, the correction's size, the secant's evaluations,
seconds).
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

DPS = 40  # set in main(), so that an import leaves the caller's precision alone
with mp.workdps(DPS):
    SHIFT = mp.mpf("1e-9")


def split1(x):
    x = mp.mpf(x)
    hi = float(x)
    return hi, float(x - hi)


def dd_sub(a, b):
    import multidouble as md
    return md.dd_add(a[0], a[1], -b[0], -b[1])


def dd_scale(a, s):
    import multidouble as md
    z = np.zeros_like(a[0])
    return md.dd_axpy(z, z, float(s), a[0], a[1])


def rii(apply, solve, sigma, x0, tol=1e-13, max_it=8, log=print, mutate=""):
    """residual inverse iteration: apply(lam, x) = M(lam) x and solve(b) = M(sigma)^-1 b, each on (hi, lo) arrays and
    returning (hi, lo); lam an mpf. Returns (lam, x, rows)."""
    w = x0[0] / float(np.dot(x0[0], x0[0]))
    x = dd_scale(x0, 1.0 / float(np.dot(w, x0[0]) + np.dot(w, x0[1])))
    lam = mp.mpf(sigma)
    rows = []

    def f(l, x):
        r = apply(l + SHIFT if mutate == "shift" else l, x)
        d = solve(r)
        return mp.mpf(float(np.dot(w, d[0]))) + mp.mpf(float(np.dot(w, d[1]))), d

    for k in range(max_it):
        t0 = time.time()
        # secant on f from lam_k and a point beside it; f is near linear about the root
        h = max(abs(lam) * mp.mpf("1e-7"), mp.mpf("1e-12"))
        la, (fa, da) = lam, f(lam, x)
        lb, (fb, db) = lam + h, f(lam + h, x)
        evals = 2
        while True:
            if fb == fa:
                break
            lc = lb - fb * (lb - la) / (fb - fa)
            la, fa, da = lb, fb, db
            lb, (fb, db) = lc, f(lc, x)
            evals += 1
            if abs(lb - la) <= mp.mpf("1e-3") * tol * abs(lb) or fb == 0 or evals >= 14:
                break
        lam_new, d = lb, db
        x = dd_sub(x, d)
        s = float(np.dot(w, x[0]) + np.dot(w, x[1]))
        x = dd_scale(x, 1.0 / s)
        corr = float(np.abs(d[0] + d[1]).max()) / float(np.abs(x[0] + x[1]).max())
        dl = lam_new - lam
        lam = lam_new
        row = dict(step=k + 1, lam=mp.nstr(lam, 25), dlam=float(dl), corr=corr, evals=evals,
                   sec=round(time.time() - t0, 1))
        rows.append(row)
        log(f"step {k + 1}: lam {mp.nstr(lam, 20)} (change {float(dl):+.3e}), correction {corr:.3e}, {evals} "
            f"evaluations ({row['sec']} s)")
        if abs(dl) <= tol * abs(lam) and corr <= tol:
            break
    return lam, x, rows


def planted(mutate):
    rng = np.random.default_rng(7)
    n = 60
    U = np.linalg.qr(rng.standard_normal((n, n)))[0] + 0.5 * np.eye(n)
    V = np.linalg.qr(rng.standard_normal((n, n)))[0] + 0.5 * np.eye(n)
    lam_i = np.sort(rng.uniform(1.0, 8.0, n))
    target = 3
    lam_star = mp.mpf(float(lam_i[target]))
    li = [mp.mpf(float(v)) for v in lam_i]

    def apply(l, x):
        xv = x[0] + x[1]
        y = V @ xv
        dg = np.array([float(a - l + mp.mpf("0.05") * (l - a) ** 2) for a in li])
        out = U @ (dg * y)
        return out, np.zeros(n)

    sigma = lam_star + mp.mpf("1e-3")
    dg_s = np.array([float(a - sigma + mp.mpf("0.05") * (sigma - a) ** 2) for a in li])
    Ms = U @ np.diag(dg_s) @ V

    def solve(b):
        return np.linalg.solve(Ms, b[0] + b[1]), np.zeros(n)

    b = (np.random.default_rng(1).standard_normal(n), np.zeros(n))
    x0 = solve(solve(b))
    lam, _, rows = rii(apply, solve, sigma, x0, tol=1e-14, max_it=12, mutate=mutate)
    err = float(abs(lam - lam_star) / lam_star)
    ok = err <= 1e-12
    print(f"planted: lam* {mp.nstr(lam_star, 17)}, returned {mp.nstr(lam, 17)}, relative error {err:.2e} after "
          f"{len(rows)} steps; bar 1e-12: {'pass' if ok else 'FAIL'} (mutate {mutate or 'none'})")
    return 0 if ok else 1


def build(a, log):
    """the solver of a.state as main sets it up (match node, tilt chart, plan), and the state: (s, zh, zl, meta,
    info, used, m), used the plan and m the match node"""
    import hpkernel
    import mode_matched as MMD
    import tilt_det as TD
    from hpkernel.driver import load
    zh, zl, meta = load(a.state)
    zh, zl = np.asarray(zh, dtype=float), np.asarray(zl, dtype=float)
    M, nodes, grid = int(meta["M"]), list(meta["nodes"]), meta.get("map")
    # a designed chart (i1153/renode.py, march_rn.py) carries its valley segment and its h, h' in the meta
    designed = a.tilt and not meta.get("tilt") and meta.get("h") is not None
    valley = tuple(float(v) for v in meta["valley"]) if designed else TD.VALLEY
    b = next((i for i in range(len(nodes) - 1) if (nodes[i], nodes[i + 1]) == valley), None)
    if b is None:
        sys.exit(f"nodes {nodes} have no segment {list(valley)}")
    m = b if a.match == "valley" else None if a.match == "out" else int(a.match)
    s = MMD.make(meta, a.threads, match_node=m)
    info = dict(state=os.path.basename(a.state), D=meta["D"], M=M, K=len(nodes), map=grid, match=m, tilt=a.tilt,
                sigma=a.sigma, tol=a.tol, mutate=a.mutate, kernel=hpkernel.__file__)
    if a.tilt:
        th, gp = TD.angles(M, grid)
        st = meta.get("tilt")
        if st:
            # the chart the state was solved on (tilt_newton.py), bit for bit
            iv, A, kappa = int(st["iv"]), float(st["A"]), float(st["kappa"])
            hh, hl, qh, ql = st["h_hi"], st["h_lo"], st["hp_hi"], st["hp_lo"]
            how = "stored"
        elif designed:
            # the designed chart as stored (f64); the control scales h and h' by 1.01
            f = 1.01 if a.mutate == "chart" else 1.0
            iv, A, kappa = None, float(meta.get("A", a.A)), float(meta.get("kappa", a.kappa))
            hh, hl = [f * float(v) for v in meta["h"]], [0.0] * M
            qh, ql = [f * float(v) for v in meta["hp"]], [0.0] * M
            how = "designed"
        elif grid is None and "iv" in meta and "A" in meta:
            # a state of i1153/pilot.py: its f64 chart, stored (h_x, hp_x) or rebuilt by its own numpy code
            iv, A, kappa = int(meta["iv"]), float(meta["A"]), float(meta["kappa"])
            if a.mutate == "chart":
                A *= 1.01
            if meta.get("h_x") is not None and a.mutate != "chart":
                h, hp, how = np.array(meta["h_x"], float), np.array(meta["hp_x"], float), "pilot stored"
            else:
                sys.path.insert(0, os.path.join(HP, "i1153"))
                from pilot import tilt_chart
                h, hp, _ = tilt_chart(None, M, TD.VALLEY[0], A, kappa, iv)
                how = "pilot rebuilt"
            hh, hl, qh, ql = list(h), [0.0] * M, list(hp), [0.0] * M
        else:
            o = 2 * M + 4 * M * b
            c_a = zh[o + 3 * M:o + 4 * M] + zl[o + 3 * M:o + 4 * M]
            iv, A, kappa = int(np.argmin(c_a - TD.VALLEY[0])), a.A, a.kappa
            h, hp, _ = TD.chart(th, th[iv], A, kappa)
            (hh, hl), (qh, ql) = TD.split(h), TD.split(hp)
            how = "built"
        s.set_tilt(valley[0], valley[1], hh, hl, qh, ql, 0, None if grid is None else [float(g) for g in gp])
        info.update(A=A, kappa=kappa, iv=iv, chart=how, valley=list(valley))
    if a.plan == "stored":
        # the steps the state was solved on; the segments from the match node on run inward, so their steps reversed
        if not meta.get("segs"):
            sys.exit("the state stores no plan (meta segs)")
        used = [list(g) if m is None or i < m else list(g)[::-1] for i, g in enumerate(meta["segs"])]
        s.set_segs(used)
    else:
        used = MMD.planned(s, zh, zl, a.hmax)
    info.update(plan=a.plan, F=MMD.residual_max(s, zh, zl))
    log(f"{info['state']}: D {meta['D']} M {M} map {grid} match {m} tilt {a.tilt} chart {info.get('chart')} plan "
        f"{a.plan}; |F| {info['F']:.3e}")
    return s, zh, zl, meta, info, used, m


def main():
    mp.mp.dps = DPS
    if len(sys.argv) > 1 and sys.argv[1] == "planted":
        ap = argparse.ArgumentParser()
        ap.add_argument("which")
        ap.add_argument("--mutate", default="")
        a = ap.parse_args()
        sys.exit(planted(a.mutate))
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("state")
    ap.add_argument("--sigma", required=True)
    ap.add_argument("--tol", type=float, default=1e-13)
    ap.add_argument("--max_it", type=int, default=8)
    ap.add_argument("--match", default="valley")
    ap.add_argument("--tilt", action="store_true")
    ap.add_argument("--A", type=float, default=1.45e-3)
    ap.add_argument("--kappa", type=float, default=5.5)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--hmax", type=float, default=0.05)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--mutate", default="")
    ap.add_argument("--check_only", action="store_true")
    ap.add_argument("--storage", default="dense", choices=["dense", "block"])
    ap.add_argument("--newton", type=int, default=0)
    ap.add_argument("--plan", default="own", choices=["own", "stored"])
    ap.add_argument("--compare", action="store_true")
    ap.add_argument("--save", default="")
    from raw_out import FLAG, HELP, require_raw
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    require_raw(a.out, allow=a.allow_unraw)
    if a.save:
        require_raw(a.save, allow=a.allow_unraw)
    t0 = time.time()

    def log(msg):
        print(f"[{time.time() - t0:6.0f} s] {msg}", flush=True)

    def write(row):
        with open(a.out, "a") as fh:
            fh.write(json.dumps(row) + "\n")

    import mode_matched as MMD
    s, zh, zl, meta, info, used, m = build(a, log)
    # a state solved on its stored outward plan solves this layout and plan only to their difference of discretization
    # (inward steps over the valley): --newton steps of the mixed Newton (f64 Jacobian, double-double residual and
    # update) make it a solution of the discretization the mode matrix linearizes
    z0 = (zh.copy(), zl.copy())
    if a.newton:
        import multidouble as md
        from hpkernel.driver import save
        Fs, dD = [info["F"]], []
        for k in range(a.newton):
            t1 = time.time()
            dh, dl, _, _, _, _ = s.newton_mixed(zh, zl)
            zh, zl = (np.asarray(v) for v in md.dd_add(zh, zl, np.asarray(dh), np.asarray(dl)))
            Fs.append(MMD.residual_max(s, zh, zl))
            dD.append(float(dh[-1]) + float(dl[-1]))
            log(f"newton {k + 1}: |F| {Fs[-2]:.3e} -> {Fs[-1]:.3e}, dDelta {dD[-1]:+.3e} ({time.time() - t1:.0f} s)")
            if a.save:
                # the state after each step, on the layout and plan it now solves (segments in outward order)
                out = dict(meta, Delta=float(zh[-1]), match_node=m,
                           segs=[list(g) if g[0] <= g[-1] else list(g)[::-1] for g in (list(v) for v in used)],
                           rii=dict(source=os.path.basename(a.state), plan=a.plan, hmax=a.hmax, match_node=m,
                                    F_newton=Fs, dDelta=dD, chart=info.get("chart")))
                save(a.save, zh, zl, out)
        info.update(F_newton=Fs, F=Fs[-1])
    if a.check_only:
        return
    sigma = mp.mpf(a.sigma)
    t1 = time.time()
    sg, la, pmin, pmax = s.mode_lu(zh, zl, *split1(sigma), storage=a.storage)
    write(dict(info, kind="factor", storage=a.storage, sign=sg, ln=la, pmin=pmin, pmax=pmax,
               sec=round(time.time() - t1, 1)))
    log(f"M(sigma) at {a.sigma} ({a.storage}): sign {sg:+.0f} ln|det| {la:.9f} pivots {pmin:.2e}..{pmax:.2e} "
        f"({time.time() - t1:.0f} s)")
    n = len(zh) - 1
    pad = np.zeros(1)

    def apply(lam, x):
        return s.mode_jvp(zh, zl, np.concatenate([x[0], pad]), np.concatenate([x[1], pad]), *split1(lam))

    def solve(r):
        return s.mode_lu_solve(np.asarray(r[0]), np.asarray(r[1]))

    bv = (np.random.default_rng(a.seed).standard_normal(n), np.zeros(n))
    x0 = solve(solve(bv))
    lam, x, rows = rii(apply, solve, sigma, x0, tol=a.tol, max_it=a.max_it, log=log, mutate=a.mutate)
    for r in rows:
        write(dict(info, kind="step", **r))
    r = apply(lam, x)
    res = float(np.abs(r[0] + r[1]).max()) / float(np.abs(x[0] + x[1]).max())
    write(dict(info, kind="result", lam=mp.nstr(lam, 25), gamma=mp.nstr(1 / lam, 25), residual=res, steps=len(rows),
               sec=round(time.time() - t0, 1)))
    log(f"lam {mp.nstr(lam, 20)}, gamma {mp.nstr(1 / lam, 20)}; max|M(lam) x| / max|x| {res:.3e}")
    if a.compare and a.newton:
        # the same iteration with the products at the state before the Newton steps (the factors only set the rate)
        def apply0(lam, x):
            return s.mode_jvp(z0[0], z0[1], np.concatenate([x[0], pad]), np.concatenate([x[1], pad]), *split1(lam))

        lam0, _, rows0 = rii(apply0, solve, lam, x, tol=a.tol, max_it=a.max_it, log=log, mutate=a.mutate)
        d = lam - lam0
        write(dict(info, kind="compare", lam_before=mp.nstr(lam0, 25), lam_after=mp.nstr(lam, 25), dlam=float(d),
                   dgamma=float(1 / lam - 1 / lam0), steps=len(rows0)))
        log(f"before the Newton steps: lam {mp.nstr(lam0, 20)}; lam(after) - lam(before) {float(d):+.3e} "
            f"(gamma {float(1 / lam - 1 / lam0):+.3e})")


if __name__ == "__main__":
    main()
