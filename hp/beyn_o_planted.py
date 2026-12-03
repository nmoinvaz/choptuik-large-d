#!/usr/bin/env python3
"""#542's planted pre-check of Beyn's residue vector, in octo-double (#1157): the contour sum of a pencil with one known
zero, built on the octo-double mode matrix S0 = S(lam) of a stored state at a real rate:

    python3 hp/beyn_o_planted.py STATE OUTDIR [--kf 23] [--threads 15] [--workers 15] [--lam 1.7] [--nodes 67]

Pencil. S_pl(tau) is S0 with its column k replaced by tau y: #542's S0 (I - x x^H) + tau y x^H at x = e_k, exact in
octo-double (tau y as exact products of f64 values). det S_pl is linear in tau, so tau = 0 is its only zero, and by
Cramer's rule S_pl(tau)^-1 b = r e_k / tau + c with r = det S0[k: b] / det S0[k: y] and c real, independent of tau, c_k
= 0. So x_k tau = r at every node and the other components are the same at every node: their spread over the nodes is
the solves' error. k is the component of S0^-1 b of least magnitude, so that the replaced column leaves S0's near-null
directions (#542's weak ladder) in S_pl. y and b are f64 unit vectors (normal, seed 542).

Contour sum. x_est = sum_j w_j S_pl(tau_j)^-1 b over N nodes tau_j = c + rho e^{i theta_j}, theta_j = 2 pi (j + 1/2) / N,
rounded to f64 with tau_{N-1-j} = conj tau_j exactly and the node at theta = pi real (N odd). The weights are exact on
1/(tau - c) and (tau - c)^m, m = 0..N-2, at the rounded nodes (a Vandermonde system in 600-bit arithmetic): the
trapezoid's (tau_j - c)/N leaks the analytic part at the nodes' rounding, about 1e-17 of max |S^-1 b|. S_pl, y, b and c
are real, so the solution and the weight at conj tau are the conjugates: the (N + 1)/2 nodes with Im tau >= 0 are solved
(multidouble.od_solve on the real form [[Re, -Im], [Im, Re]], one solve per worker thread, the GIL released) and x_est =
sum 2 Re(w_j x_j) + w_mid x_mid, summed exactly at 600 bits.

Checks (#542's floor, 1e-12 of the signal; the script exits 1 when a check fails or a control passes):
  regime  max |S_pl^-1 b| over the nodes at least 1e20, the regime of the real matrix (#542: 2.5e28 at lam 1.7): below
          it the sum would not test the cancellation.
  c0      circle |tau - 0.3| = 1 around the zero: |x_est_k - r| and max_{i != k} |x_est_i| at most 1e-12 |r|.
  c1      circle |tau - 3| = 1 without a zero: max |x_est| at most 1e-12 |r|.
  Controls, on the same node solutions, each must fail c0 or c1:
    trapezoid  w_j = (tau_j - c) / N at the rounded nodes
    weight     w_j = 1 / N (#542's mutant BMUT)
    dd         the nodes solved in double-double (multidouble.dd_solve, S0 cut to its first two parts), #542's route:
               its floor is about 1e-32 (max |S^-1 b|)^2
Logged: r and its spread over the nodes, the spread of c, and each floor against #542's law eps (max |S^-1 b|)^2, eps
the unit roundoff of the solves (octo-double 2^-418, double-double 2^-106). The record goes to OUTDIR/beyn_o_planted.json and the node solutions to
OUTDIR/beyn_o_planted_nodes.npz; OUTDIR is a task folder of the raw-data repository (hp/raw_out.py; --allow_unraw for
scratch).
"""
import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from raw_out import require_raw  # noqa: E402

EPS = {"od": 2.0**-418, "dd": 2.0**-106}  # multidouble's OD::EPS and DD::EPS
FLOOR = 1e-12  # #542's floor, relative to the signal
REGIME = 1e20
CONTOURS = (("c0", 0.3, 1.0), ("c1", 3.0, 1.0))


def log(*a):
    print(time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), *a, flush=True)


def nodes(c, rho, n):
    """the n nodes c + rho e^{i theta_j} rounded to f64, conjugate pairs exact and the node at theta = pi real"""
    assert n % 2 == 1
    half = (n - 1) // 2
    t = [0j] * n
    for j in range(half):
        th = 2 * math.pi * (j + 0.5) / n
        z = complex(c + rho * math.cos(th), rho * math.sin(th))
        t[j], t[n - 1 - j] = z, z.conjugate()
    t[half] = complex(c - rho, 0.0)
    return t


def weights(mp, taus, c, kind):
    """(weights, defect): kind matched solves sum_j w_j (tau_j - c)^m = [m = -1] for m = -1..N-2 at 600 bits, its
    defect the largest error of those N sums; trapezoid and weight are the controls"""
    t = [mp.mpc(z.real, z.imag) - c for z in taus]
    n = len(t)
    if kind == "trapezoid":
        return [x / n for x in t], None
    if kind == "weight":
        return [mp.mpc(1) / n] * n, None
    v = mp.lu_solve(mp.matrix([[x**m for x in t] for m in range(n)]), mp.matrix([1] + [0] * (n - 1)))
    w = [v[j] * t[j] for j in range(n)]
    sums = [mp.fsum(wj / tj for wj, tj in zip(w, t)) - 1] + [mp.fsum(wj * tj**m for wj, tj in zip(w, t)) for m in range(n - 1)]
    return w, float(max(abs(s) for s in sums))


def two_prod(a, y):
    """a y as exact (hi, lo) f64 arrays"""
    hi = a * y
    return hi, np.array([math.fma(a, float(v), -float(h)) for v, h in zip(y, hi)])


def node_solve(md, s0, k, y, b2, tau, prec):
    """the parts of S_pl(tau)^-1 b, (x_re, x_im) of length 2n, on the real form: eight by multidouble.od_solve (prec
    od), or two by multidouble.dd_solve from S0's first two parts (prec dd)"""
    n = s0.shape[1]
    parts = 8 if prec == "od" else 2
    a = np.zeros((parts, 2 * n, 2 * n))
    s0 = s0[:parts]
    a[:, :n, :n] = s0
    a[:, n:, n:] = s0
    re, im = two_prod(tau.real, y), two_prod(tau.imag, y)
    for rows, col, (hi, lo) in ((slice(0, n), k, re), (slice(n, 2 * n), n + k, re), (slice(n, 2 * n), k, im),
                                (slice(0, n), n + k, (-im[0], -im[1]))):
        a[:, rows, col] = 0.0
        a[0, rows, col], a[1, rows, col] = hi, lo
    x = md.od_solve(*a, *b2) if prec == "od" else md.dd_solve(a[0], a[1], b2[0], b2[1])
    return np.array([np.asarray(p) for p in x])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("state")
    ap.add_argument("outdir")
    ap.add_argument("--kf", type=int, default=23)
    ap.add_argument("--threads", type=int, default=15)
    ap.add_argument("--workers", type=int, default=15)
    ap.add_argument("--lam", type=float, default=1.7)
    ap.add_argument("--nodes", type=int, default=67)
    ap.add_argument("--allow_unraw", action="store_true", help="write outside the raw-data repository (scratch)")
    a = ap.parse_args()
    out = os.path.join(a.outdir, "beyn_o_planted.json")
    require_raw(out, allow=a.allow_unraw)
    import mpmath as mp
    import multidouble as md
    from hpkernel.driver import load
    from modecount_common import build_solver, resid
    mp.mp.prec = 600
    t_all = time.time()
    zh, zl, meta = load(a.state)
    M = meta["M"]
    s = build_solver(meta, zh, zl, M, a.kf, a.threads)
    F = resid(s, zh, zl)
    log(f"state {os.path.basename(a.state)}: D {meta['D']}, M {M}, L {len(zh)}, |F| {F:.2e}")
    zh, zl = np.ascontiguousarray(zh), np.ascontiguousarray(zl)
    z8 = [zh, zl] + [np.zeros_like(zh)] * 6
    rec = dict(state=a.state, D=meta["D"], M=M, kf=a.kf, lam=a.lam, F=F, threads=a.threads, workers=a.workers,
               nodes=a.nodes, floor=FLOOR, regime=REGIME)

    t = time.time()
    re, im = s.mode_matrix_o(z8, (a.lam, 0.0), (0.0, 0.0), 0)
    s0 = np.array([np.asarray(p) for p in re])
    n = s0.shape[1]
    im_max = max(float(np.abs(np.asarray(p)).max()) for p in im)
    log(f"S0 = S({a.lam}) in octo-double, order {n}: {time.time() - t:.1f} s, max |Im| {im_max:.1e}")
    if im_max != 0.0:
        sys.exit("S0 is not real at a real rate")
    rng = np.random.default_rng(542)
    y, b = rng.standard_normal(n), rng.standard_normal(n)
    y, b = y / np.linalg.norm(y), b / np.linalg.norm(b)
    t = time.time()
    x0 = md.od_solve(*s0, *([b] + [np.zeros(n)] * 7))
    x0 = np.array([math.fsum(float(p[i]) for p in x0) for i in range(n)])
    k = int(np.argmin(np.abs(x0)))
    log(f"S0^-1 b: {time.time() - t:.1f} s, max {np.abs(x0).max():.3e}, k = {k} with |x0_k| {abs(x0[k]):.3e}")
    rec.update(n=n, k=k, x0_max=float(np.abs(x0).max()), x0_k=float(x0[k]))

    half = (a.nodes - 1) // 2
    taus = {name: nodes(c, rho, a.nodes) for name, c, rho in CONTOURS}
    jobs = [(prec, name, j) for prec in ("od", "dd") for name, _, _ in CONTOURS for j in range(half + 1)]
    b2 = [np.concatenate([b, np.zeros(n)])] + [np.zeros(2 * n)] * 7
    sols, secs = {}, {}

    def run(job):
        t = time.time()
        x = node_solve(md, s0, k, y, b2, taus[job[1]][job[2]], job[0])
        secs[job] = time.time() - t
        return job, x

    t = time.time()
    with ThreadPoolExecutor(a.workers) as ex:
        for job, x in ex.map(run, jobs):
            sols[job] = x
            log(f"  node {job[0]} {job[1]} {job[2]} at {taus[job[1]][job[2]]}: {secs[job]:.1f} s")
    log(f"{len(jobs)} node solves on {a.workers} workers: {time.time() - t:.1f} s")
    rec["node_seconds"] = [secs[j] for j in jobs]
    np.savez_compressed(os.path.join(a.outdir, "beyn_o_planted_nodes.npz"), k=k, y=y, b=b, lam=a.lam,
                        **{f"tau_{nm}": np.array(taus[nm][:half + 1]) for nm, _, _ in CONTOURS},
                        **{f"x_{p}_{nm}_{j}": sols[(p, nm, j)] for p, nm, j in jobs})

    def exact(x):
        """x_re + i x_im of a node solution at 600 bits from its parts"""
        v = [mp.fsum(mp.mpf(float(p[i])) for p in x) for i in range(2 * n)]
        return [mp.mpc(v[i], v[n + i]) for i in range(n)]

    t = time.time()
    X = {p: {(nm, j): exact(sols[(p, nm, j)]) for q, nm, j in jobs if q == p} for p in ("od", "dd")}
    zmax = float(max(abs(v) for xs in X["od"].values() for v in xs))
    od = list(X["od"])
    rs = [X["od"][(nm, j)][k] * mp.mpc(taus[nm][j].real, taus[nm][j].imag) for nm, j in od]
    r = mp.fsum(rs) / len(rs)
    r_spread = float(max(abs(v - r) for v in rs) / abs(r))
    cbar = [mp.fsum(X["od"][job][i] for job in od) / len(od) for i in range(n)]
    c_spread = float(max(abs(X["od"][job][i] - cbar[i]) for job in od for i in range(n) if i != k))
    c_max = float(max(abs(v) for i, v in enumerate(cbar) if i != k))
    law = EPS["od"] * zmax**2
    log(f"node solutions: max |S^-1 b| {zmax:.3e}; r {float(r.real):.15e} + i {float(r.imag):.1e}, spread over the nodes "
        f"{r_spread:.3e} of |r|; max |c| {c_max:.3e}, spread {c_spread:.3e} ({c_spread / law:.3g} times eps zmax^2 "
        f"{law:.3e}); {time.time() - t:.1f} s")
    rec.update(zmax=zmax, r=[float(r.real), float(r.imag)], r_spread=r_spread, c_max=c_max, c_spread=c_spread, law=law)

    def contour_sum(nm, w, prec):
        xs = [X[prec][(nm, j)] for j in range(half + 1)]
        return [mp.fsum([2 * (w[j] * xs[j][i]).real for j in range(half)] + [(w[half] * xs[half][i]).real])
                for i in range(n)]

    variants = (("matched", "matched", "od"), ("trapezoid", "trapezoid", "od"), ("weight", "weight", "od"),
                ("dd", "matched", "dd"))
    W = {}
    for nm, c, _ in CONTOURS:
        for kind in ("matched", "trapezoid", "weight"):
            W[(nm, kind)], defect = weights(mp, taus[nm], c, kind)
            if defect is not None:
                log(f"weights {nm}: moment defect {defect:.1e}")
                rec[f"weights_{nm}_defect"] = defect
    ok = zmax >= REGIME
    log(f"regime: max |S^-1 b| {zmax:.3e} against {REGIME:.0e}: {'pass' if ok else 'FAIL'}")
    rec["variants"] = {}
    for name, kind, prec in variants:
        e0 = contour_sum("c0", W[("c0", kind)], prec)
        e1 = contour_sum("c1", W[("c1", kind)], prec)
        sig = float(abs(e0[k] - r) / abs(r))
        f0 = float(max(abs(v) for i, v in enumerate(e0) if i != k) / abs(r))
        f1 = float(max(abs(v) for v in e1) / abs(r))
        cos = float(1 - abs(e0[k]) / mp.sqrt(mp.fsum(v * v for v in e0)))
        alias = float(abs(mp.fsum(wj / mp.mpc(z.real, z.imag) for wj, z in zip(W[("c1", kind)], taus["c1"]))))
        p = sig <= FLOOR and f0 <= FLOOR and f1 <= FLOOR
        law_p = f0 * float(abs(r)) / (EPS[prec] * zmax**2)
        log(f"{name:9s} c0: |x_k - r| {sig:.3e}, floor {f0:.3e} ({law_p:.3g} times eps zmax^2), 1 - |cos| "
            f"{cos:.3e}; c1: max |x| {f1:.3e} (the pole's aliasing {alias:.1e}), all of |r|: "
            + (("pass" if p else "FAIL") if name == "matched" else ("passes: DOES NOT FIRE" if p else "fails: fires")))
        rec["variants"][name] = dict(c0_signal=sig, c0_floor=f0, c0_law=law_p, c0_cos=cos, c1_max=f1, c1_alias=alias,
                                     passed=p)
        ok &= p if name == "matched" else not p
    rec["ok"] = bool(ok)
    rec["seconds"] = time.time() - t_all
    with open(out, "w") as f:
        json.dump(rec, f, indent=1, default=lambda v: v.item())
    log(f"{'all checks pass and every control fires' if ok else 'FAILED'}; {rec['seconds']:.0f} s")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
