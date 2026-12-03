#!/usr/bin/env python3
"""#542's Beyn residue vector at a control zero of det M(lam), in octo-double (#1157): x = (1/2 pi i) oint S(lam)^-1 b
dlam around one known zero, S the octo-double mode matrix (Solver.mode_matrix_o) of a stored state:

    python3 hp/beyn_o_controls.py STATE OUTDIR NAME --inst542 DIR [--fine 40=STATE40,64=STATE64] [--kf 23]
        [--threads 15] [--nodes 67] [--centre C] [--radius R]

NAME is zero (tau translation, centre 0, radius 0.1), gauge (lam_g = 1 + <c1> of the state, radius 0.2) or phys
(2.04768412771239, #238's circle, radius 0.2). The radii keep the nearest other zero of the D 55, M 48, kf 23 count
(raw I238-macm3/D55: 0.1996 +- 0.2548i, then lam_g and lam_phys; the poles lie on Im lam = +-omega) at least 3 radii
away, so that N = 67 nodes leave the analytic part's term (rho/R)^N max |S^-1 b| under 1e-3 of the signal (#542).

Contour sum: the nodes, weights and conjugate halving of hp/beyn_o_planted.py (moment-matched weights at the
f64-rounded nodes, (N + 1)/2 nodes solved). Each node is one octo-double build S(tau_j) and multidouble.od_solve of its
real form for two probes b1, b2 (f64 unit vectors, normal, seed 542), on a thread of its own while the next node
builds; the same matrix cut to double-double is solved by multidouble.dd_solve for the dd control. Node solutions go to OUTDIR/beyn_o_NAME_nodes/ as they finish, and a rerun
skips the nodes found there. Beyn's moments give x = A0 b and lam* = c + (x . A1) / (x . x), A1 the first moment about
the centre c; all sums at 600 bits.

Checks (#542's gates; exit 1 when a check fails or a control passes):
  probes  1 - |cos(x(b1), x(b2))| <= 1e-6: one zero inside, its residue of rank one (#542's two-start gate)
  lam     |lam* - lam_known| <= 1e-3 (#542's gate on a control's position)
  sigma   sigma_true = |S(lam*) y| / |y| <= 1e-18 in the Ruiz-scaled unknowns y = Dc^-1 x of #542 (S = Dr A Dc, the
          scalings those of |A(1.7)|), S(lam*) built in octo-double and the product at 600 bits
  dtheta  zero only: 1 - |cos(x, d/dtheta z)| <= 1e-6, the known null vector at lam = 0 (inst542.dtheta)
  Controls, on the same nodes, each must fail probes or lam:
    trapezoid  w_j = (tau_j - c) / N at the rounded nodes
    weight     w_j = 1 / N (#542's mutant BMUT)
    dd         the double-double solves
Logged: #542's measures of x (inst542.measures: m1, m2, k*, in the Ruiz-scaled, block-scaled and plain unknowns) and
r(M') at the states of --fine (inst542.r_at), and the floor of each sum against eps (max |S^-1 b|)^2. The record goes to
OUTDIR/beyn_o_NAME.json and x to OUTDIR/beyn_o_NAME_x.npz; OUTDIR is a task folder of the raw-data repository
(hp/raw_out.py; --allow_unraw for scratch).
"""
import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from raw_out import require_raw  # noqa: E402
from beyn_o_planted import EPS, nodes, weights  # noqa: E402

GATE_PROBES, GATE_LAM, GATE_SIGMA, GATE_DTHETA = 1e-6, 1e-3, 1e-18, 1e-6
LAM_PHYS = 2.04768412771239
RADIUS = {"zero": 0.1, "gauge": 0.2, "phys": 0.2}
FMAX = 1e-15  # #542's state gate on |F|


def log(*a):
    print(time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), *a, flush=True)


def lam_g(zh, zl, meta):
    """1 + <c1>, c1 = (n - 1)(1 - a_h^2), n = D - 2 (modecount_common.setup)"""
    M, K = meta["M"], len(meta["nodes"])
    i = 3 * M + 4 * M * K
    ah = np.asarray(zh[i:i + M]) + np.asarray(zl[i:i + M])
    return 1 + float(np.mean((meta["D"] - 3) * (1 - ah**2)))


def dd_split(v):
    """an mpf as a normalized (hi, lo) pair of floats"""
    hi = float(v)
    return hi, float(v - hi)


class Fine:
    """a stored state at M' for inst542.r_at: its real-rate double-double mode matrix A(lam) and the row scaling Dr of
    |A(1.7)|"""

    def __init__(self, path, kf, threads, ruiz, fmax):
        from hpkernel.driver import load
        from modecount_common import build_solver, resid
        self.zh, self.zl, meta = load(path)
        self.M = meta["M"]
        self.s = build_solver(meta, self.zh, self.zl, self.M, kf, threads)
        self.F = resid(self.s, self.zh, self.zl)
        log(f"fine state {os.path.basename(path)}: M {self.M}, |F| {self.F:.2e}")
        if self.F > fmax:
            raise RuntimeError(f"|F| {self.F:.1e} above {fmax:.0e} at M {self.M}")
        r, _ = ruiz(self.A(1.7).real)
        self.Dr = np.exp2(r)

    def A(self, lam):
        h, l = self.s.mode_matrix(self.zh, self.zl, *dd_split(lam.real if isinstance(lam, complex) else lam))
        return (np.asarray(h) + np.asarray(l)).astype(complex)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("state")
    ap.add_argument("outdir")
    ap.add_argument("name", choices=sorted(RADIUS))
    ap.add_argument("--inst542", required=True, help="the folder of #542's inst542.py (raw I542-dh170/code)")
    ap.add_argument("--fine", default="", help="M'=STATE,... for r(M')")
    ap.add_argument("--kf", type=int, default=23)
    ap.add_argument("--threads", type=int, default=15)
    ap.add_argument("--nodes", type=int, default=67)
    ap.add_argument("--centre", type=float)
    ap.add_argument("--radius", type=float)
    ap.add_argument("--fmax", type=float, default=FMAX, help="the state gate on |F|")
    ap.add_argument("--allow_unraw", action="store_true", help="write outside the raw-data repository (scratch)")
    a = ap.parse_args()
    out = os.path.join(a.outdir, f"beyn_o_{a.name}.json")
    require_raw(out, allow=a.allow_unraw)
    os.environ["HP_DIR"] = HERE  # inst542 puts the first hp folder it finds first on sys.path
    sys.path.insert(0, a.inst542)
    import inst542 as I
    import mpmath as mp
    import multidouble as md
    from hpkernel.driver import load
    from mode_scale import ruiz
    from modecount_common import build_solver, resid
    mp.mp.prec = 600
    t_all = time.time()

    zh, zl, meta = load(a.state)
    M = meta["M"]
    s = build_solver(meta, zh, zl, M, a.kf, a.threads)
    F = resid(s, zh, zl)
    lg = lam_g(zh, zl, meta)
    log(f"state {os.path.basename(a.state)}: D {meta['D']}, M {M}, L {len(zh)}, |F| {F:.2e}, lam_g {lg:.10f}")
    if F > a.fmax:
        sys.exit(f"|F| {F:.1e} above {a.fmax:.0e}")
    zh, zl = np.ascontiguousarray(zh), np.ascontiguousarray(zl)
    z8 = [zh, zl] + [np.zeros_like(zh)] * 6
    known = {"zero": 0.0, "gauge": lg, "phys": LAM_PHYS}[a.name]
    c = known if a.centre is None else a.centre
    rho = RADIUS[a.name] if a.radius is None else a.radius
    taus = nodes(c, rho, a.nodes)
    half = (a.nodes - 1) // 2
    rec = dict(state=a.state, D=meta["D"], M=M, kf=a.kf, F=F, lam_g=lg, name=a.name, known=known, centre=c, radius=rho,
               nodes=a.nodes, threads=a.threads, gates=dict(probes=GATE_PROBES, lam=GATE_LAM, sigma=GATE_SIGMA,
                                                             dtheta=GATE_DTHETA))
    log(f"{a.name}: known lam {known!r}, contour |lam - {c!r}| = {rho}, {a.nodes} nodes, {half + 1} solved")

    n = len(zh) - 1
    rng = np.random.default_rng(542)
    b = rng.standard_normal((n, 2))
    b /= np.linalg.norm(b, axis=0)
    B = [np.zeros((2 * n, 2)) for _ in range(8)]
    B[0][:n] = b
    ndir = os.path.join(a.outdir, f"beyn_o_{a.name}_nodes")
    os.makedirs(ndir, exist_ok=True)
    sols = {}

    def solve(j, tau, A, tb):
        """node j's octo-double and double-double solves, on a thread of their own while the next node builds
        (mode_matrix_o releases the GIL)"""
        t = time.time()
        x_od = np.array([np.asarray(p) for p in md.od_solve(*A, *B)])
        to = time.time() - t
        t = time.time()
        x_dd = np.array([[np.asarray(v) for v in md.dd_solve(A[0], A[1], np.ascontiguousarray(B[0][:, p]),
                                                             np.zeros(2 * n))] for p in range(2)])
        x_dd = x_dd.transpose(1, 2, 0)  # (parts, 2n, probes), as x_od
        td = time.time() - t
        np.savez_compressed(os.path.join(ndir, f"node_{j:02d}.npz"), tau=tau, x_od=x_od, x_dd=x_dd, seconds=[tb, to, td])
        log(f"  node {j} at {tau}: build {tb:.1f} s, octo solve {to:.1f} s, dd solves {td:.1f} s, max |x| "
            f"{np.abs(x_od[0]).max():.3e}")
        return j, x_od, x_dd

    t_nodes = time.time()
    pending = []
    with ThreadPoolExecutor(1) as ex:
        for j in range(half + 1):
            tau = taus[j]
            f = os.path.join(ndir, f"node_{j:02d}.npz")
            if os.path.exists(f):
                d = np.load(f)
                if complex(d["tau"]) != tau:
                    sys.exit(f"{f} holds tau {complex(d['tau'])}, not {tau}")
                sols[j] = (d["x_od"], d["x_dd"])
                log(f"  node {j} at {tau}: from {os.path.basename(f)}")
                continue
            t = time.time()
            re, im = s.mode_matrix_o(z8, (tau.real, 0.0), (tau.imag, 0.0), 0)
            tb = time.time() - t
            re, im = np.array([np.asarray(p) for p in re]), np.array([np.asarray(p) for p in im])
            A = np.empty((8, 2 * n, 2 * n))
            A[:, :n, :n], A[:, :n, n:], A[:, n:, :n], A[:, n:, n:] = re, -im, im, re
            del re, im
            while sum(not p.done() for p in pending) >= 2:  # at most one node queued behind the one solving
                wait([p for p in pending if not p.done()], return_when=FIRST_COMPLETED)
            pending.append(ex.submit(solve, j, tau, A, tb))
            del A
        for p in pending:
            j, x_od, x_dd = p.result()
            sols[j] = (x_od, x_dd)
    log(f"{half + 1} nodes: {time.time() - t_nodes:.0f} s")

    t = time.time()

    def exact(x, p):
        v = [mp.fsum(mp.mpf(float(q[i, p])) for q in x) for i in range(2 * n)]
        return [mp.mpc(v[i], v[n + i]) for i in range(n)]

    X = {prec: {j: [exact(sols[j][k], p) for p in range(2)] for j in range(half + 1)} for k, prec in enumerate(("od", "dd"))}
    zmax = float(max(abs(v) for xs in X["od"].values() for x in xs for v in x))
    log(f"node solutions summed at 600 bits: {time.time() - t:.1f} s; max |S^-1 b| {zmax:.3e}")
    rec["zmax"] = zmax

    def moments(w, prec, p):
        """(A0 b, A1 b) over the full contour, A1 about the centre: real vectors at 600 bits"""
        xs = [X[prec][j][p] for j in range(half + 1)]
        t = [mp.mpc(z.real, z.imag) - c for z in taus]
        a0 = [mp.fsum([2 * (w[j] * xs[j][i]).real for j in range(half)] + [(w[half] * xs[half][i]).real])
              for i in range(n)]
        a1 = [mp.fsum([2 * (w[j] * t[j] * xs[j][i]).real for j in range(half)]
                      + [(w[half] * t[half] * xs[half][i]).real]) for i in range(n)]
        return a0, a1

    dot = lambda u, v: mp.fsum(x * y for x, y in zip(u, v))  # noqa: E731
    W = {}
    for kind in ("matched", "trapezoid", "weight"):
        W[kind], defect = weights(mp, taus, c, kind)
        if defect is not None:
            log(f"weights: moment defect {defect:.1e}")
            rec["weights_defect"] = defect
    ok = True
    rec["variants"] = {}
    res = {}
    for name, kind, prec in (("matched", "matched", "od"), ("trapezoid", "trapezoid", "od"), ("weight", "weight", "od"),
                             ("dd", "matched", "dd")):
        (x1, m1), (x2, _) = moments(W[kind], prec, 0), moments(W[kind], prec, 1)
        n1, n2 = mp.sqrt(dot(x1, x1)), mp.sqrt(dot(x2, x2))
        cos = float(1 - abs(dot(x1, x2)) / (n1 * n2))
        lam = c + dot(x1, m1) / dot(x1, x1)
        dl = float(abs(lam - known))
        p = cos <= GATE_PROBES and dl <= GATE_LAM
        law = float(n1) / (EPS[prec] * zmax**2)
        log(f"{name:9s} |x| {float(n1):.3e} ({law:.3g} times eps zmax^2); probes 1 - |cos| {cos:.3e}; lam* "
            f"{mp.nstr(lam, 20)}, off by {dl:.3e}: "
            + (("pass" if p else "FAIL") if name == "matched" else ("passes: DOES NOT FIRE" if p else "fails: fires")))
        rec["variants"][name] = dict(norm=float(n1), law=law, probes=cos, lam=float(lam), lam_off=dl, passed=p)
        ok &= p if name == "matched" else not p
        res[name] = (x1, lam)

    x, lam = res["matched"]
    nx = mp.sqrt(dot(x, x))
    x = [v / nx for v in x]
    big = max(range(n), key=lambda i: abs(x[i]))
    if x[big] < 0:
        x = [-v for v in x]
    xf = np.array([float(v) for v in x])
    xl = np.array([float(v - float(v)) for v in x])
    np.savez_compressed(os.path.join(a.outdir, f"beyn_o_{a.name}_x.npz"), x_hi=xf, x_lo=xl, lam=dd_split(lam),
                        b=b, taus=np.array(taus))

    h, l = s.mode_matrix(zh, zl, 1.7, 0.0)
    r, cs = ruiz(np.asarray(h) + np.asarray(l))
    Dr, Dc = np.exp2(r), np.exp2(cs)
    t = time.time()
    re, im = s.mode_matrix_o(z8, dd_split(lam), (0.0, 0.0), 0)
    log(f"S(lam*) in octo-double: {time.time() - t:.1f} s")
    re = [np.asarray(q) for q in re]
    t = time.time()
    sx = []
    for i in range(n):
        js = np.flatnonzero(re[0][i])
        sx.append(mp.fsum(mp.fsum(mp.mpf(float(q[i, j])) for q in re) * x[j] for j in js))
    sig = float(mp.sqrt(mp.fsum((float(Dr[i]) * v) ** 2 for i, v in enumerate(sx)))
                / mp.sqrt(mp.fsum((v / float(Dc[i])) ** 2 for i, v in enumerate(x))))
    p = sig <= GATE_SIGMA
    log(f"sigma_true |S(lam*) y| / |y|, Ruiz-scaled: {sig:.3e} ({time.time() - t:.1f} s): {'pass' if p else 'FAIL'}")
    rec["sigma_true"] = sig
    ok &= p

    if a.name == "zero":
        d = I.dtheta(zh[:n] + zl[:n], M)
        cd = float(1 - abs(xf @ d) / (np.linalg.norm(xf) * np.linalg.norm(d)))
        p = cd <= GATE_DTHETA
        log(f"dtheta: 1 - |cos(x, d/dtheta z)| {cd:.3e}: {'pass' if p else 'FAIL'}")
        rec["dtheta"] = cd
        ok &= p

    y = xf / Dc
    Dcb = I.block_scaling(Dc, M)
    ms = I.measures(y.astype(complex), M, a.kf)
    ms.update({k + "_blk": v for k, v in I.measures((xf / Dcb).astype(complex), M, a.kf).items()})
    ms.update({k + "_phys": v for k, v in I.measures(xf.astype(complex), M, a.kf).items()})
    for item in filter(None, a.fine.split(",")):
        Mp, path = item.split("=", 1)
        fine = Fine(path, a.kf, a.threads, ruiz, a.fmax)
        rr, rs, rb, keep = I.r_at(fine, float(lam), xf.astype(complex), M, np.random.default_rng(542))
        ms.update({f"r{Mp}": rr, f"res{Mp}": rs, f"rbase{Mp}": rb, f"keep{Mp}": keep})
    log("measures: " + ", ".join(f"{k} {v:.4g}" if isinstance(v, float) else f"{k} {v}" for k, v in ms.items()))
    rec["measures"] = ms
    rec["ok"] = bool(ok)
    rec["seconds"] = time.time() - t_all
    with open(out, "w") as f:
        json.dump(rec, f, indent=1, default=lambda v: v.item())
    log(f"{'all checks pass and every control fires' if ok else 'FAILED'}; {rec['seconds']:.0f} s")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
