#!/usr/bin/env python3
"""#668 step 2: the noise floor of the plants' own family, an oracle for the far end (PADE_FAR_END.md, #668's plan).

An unbiased estimator that knows a plant's family (the density's Chebyshev coefficients c_m, free, on the plant's own
path and weights, and the end R) cannot shift less under the measured per-order errors than the weighted least-squares fit
of that family. This script is that fit. It bounds unbiased estimators that know the family; it says nothing of a biased one
(E6's C1 bar allows 0.02), and its noise is the largest shift of the fitted end over the same 10 draws that C3 uses
(pade_farend_w.noise_shift), taken from the planted end instead of from the noise-free estimate (the oracle's bias is 0).

    python3 pade_far_floor.py floor OUTDIR [--plants NAME,NAME,...] [--procs N] [--mutate=...] [--allow_unraw]
    python3 pade_far_floor.py controls OUTDIR [--procs N] [--mutate=...] [--allow_unraw]

Model. sigma_k(c, R) is pade_farend.FarPlant's series (the plant's tanh-sinh nodes, path through D_entire 7.1's poles and the
end P1 = kappa_* moved radially to modulus R, density (1-s)^ex sum c_m T_m(2s-1) with the plant's piecewise weights),
normalized to sigma_0 = 1. A scale of c is a symmetry, so the c_m of largest modulus is pinned at its plant value. The fit
minimizes the sum over k = 1..22 of |sigma_k(c, R) - data_k|^2 / (eps_k |sigma_k|^2 / 2), eps_k the measured per-order
relative errors (pade_geometry.noise_eps), which is the draws' own noise law (pade_geometry.noisy: relative complex Gaussian
noise, unit variance per mode). Gauss-Newton from the plant's own (c, R), exact derivatives in c, a forward difference in R.
The Gauss-Newton standard deviation is sqrt of the (R, R) element of (J^T J)^-1 at the plant's values.

Controls (each can fail; `controls` runs them, a mutation breaks one and the run must then exit 1):
  (i)   noise-free plants D1 and D2 recover R to 1e-12 from R + 0.05.             --mutate=start_off  (no iterations)
  (ii)  on D1 the Gauss-Newton standard deviation is within 25% of the scatter of 200 refits.  --mutate=err_x10
  (iii) c_m fixed at the plant's gives a noise at least 5 times below the free fit's (D1, D2).  --mutate=free_pinned
  (iv)  a toy a_k = r^k with relative errors eps_k reproduces the analytic standard deviation to 1e-6.  --mutate=toy_eps
  (v)   the model at the plant's (c, R) equals FarPlant's series to 1e-30 (the family is the plant's).  --mutate=family_offset
"""
import csv
import json
import math
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
import pade_farend as pf                                               # noqa: E402
import pade_farend_w as pw                                             # noqa: E402
import pade_geometry as pg                                             # noqa: E402

pp = pf.pp
K1, K2 = 1, 22                      # orders in the fit: sigma_1..sigma_22 (sigma_0 = 1 by normalization)
DPS_FIT = 100                       # the least-squares algebra; the basis is built at pg.DPS_PLANT (60)
H_FD = mp.mpf("1e-12")              # forward difference in R
TOL_R = mp.mpf("1e-13")             # a Gauss-Newton step in R below this ends the run
MAX_IT = 40
JUDGED = ("D2 arcjump", "V arcjump wf0.99", "V arcjump wf1.01", "V arcjump R-0.05", "V arcjump R+0.05")
SEED_SCATTER = 202000               # control (ii): 200 draws that no other check uses
C_BARS = {"C3": 0.01}


# ---------------------------------------------------------------- the family
class Basis(pf.FarPlant):
    """FarPlant's moments at the end P1, for M Chebyshev terms, without fitting c (no real series needed)"""

    def __init__(self, wf, kind, P1, M, dex=0):
        mp.mp.dps = pg.DPS_PLANT
        self.wf, self.kind = wf, kind
        self.arc = pf.FarArc(wf, "chord" if kind == "chord2" else "arc", P1)
        self.P0, self.P1 = self.arc.P0, self.arc.P1
        self.ex = pp.mpc(pp.BETA[wf]) - 1 + dex
        self.pieces = pf.PIECES[kind]
        self.nodes = []
        for a, b, w in self.pieces:
            a, b = mp.mpf(a), mp.mpf(b)
            for x, omx, wt in pg.ts_rule():
                self.nodes.append((a + (b - a) * x, (1 - b) + (b - a) * omx, (b - a) * wt * w))
        self.pref = pp.factor([pp.x0_planted(wf, "1.0000")])
        self.M = M
        self.mom = self.moments(M)
        self.cols = [pp.polymul(self.pref, self.mom[m], pg.KM + 1) for m in range(M)]


def end_point(wf, R):
    k = pf.kstar(wf)
    return k * mp.mpf(R) / abs(k)


class Truth:
    """a plant's noise-free data and its family"""

    def __init__(self, name):
        kind, wf, R, dex, stretch, st = pf.PLANTS[name]
        if stretch:
            raise SystemExit(f"{name}: a stretch plant has no free-c family here")
        real = pg.load_scan(pg.REAL["J1250"])
        self.name, self.kind, self.wf, self.dex = name, kind, wf, dex
        self.plant = pf.FarPlant(wf, kind, real[wf], R, dex, stretch)
        mp.mp.dps = DPS_FIT
        self.M, self.c = self.plant.M, [mp.mpc(z) for z in self.plant.c]
        self.R = abs(mp.mpc(self.plant.P1))
        self.sig = [mp.mpc(z) for z in self.plant.sigma()[:pw.N_COEF]]
        self.eps = [mp.mpf(x) for x in pw.eps_of(wf)[:pw.N_COEF]]
        if not all(self.eps[k] > 0 for k in range(K1, K2 + 1)):
            raise SystemExit(f"{name}: a measured error is zero")
        self.w = [mp.sqrt(2) / (self.eps[k] * abs(self.sig[k])) for k in range(K1, K2 + 1)]
        self.pin = max(range(self.M), key=lambda m: abs(self.c[m]))
        self.basis_cache = {}

    def basis(self, R):
        key = mp.nstr(R, 40)
        if key not in self.basis_cache:
            if len(self.basis_cache) > 4:
                self.basis_cache.clear()
            self.basis_cache[key] = Basis(self.wf, self.kind, end_point(self.wf, R), self.M, self.dex)
        return self.basis_cache[key]


def series(b, c):
    """sigma_1..sigma_22 and s_0 of the basis b with coefficients c (sigma_0 = 1 by normalization)"""
    mp.mp.dps = DPS_FIT
    s = [sum(c[m] * b.cols[m][k] for m in range(b.M)) for k in range(K2 + 1)]
    return [s[k] / s[0] for k in range(K1, K2 + 1)], s[0]


def model(T, theta, free_c):
    """sigma_1..sigma_22 and their derivatives with respect to theta = [R] + [Re c_j] + [Im c_j] over the unpinned j"""
    mp.mp.dps = DPS_FIT
    R = theta[0]
    idx = [m for m in range(T.M) if m != T.pin]
    c = list(T.c)
    if free_c:
        for q, m in enumerate(idx):
            c[m] = mp.mpc(theta[1 + q], theta[1 + len(idx) + q])
    b = T.basis(R)
    sig, s0 = series(b, c)
    bh = T.basis(R + H_FD)
    sigh, _ = series(bh, c)
    cols = [[(sigh[i] - sig[i]) / H_FD for i in range(len(sig))]]
    if free_c:
        g = {}
        for m in idx:
            g[m] = [(b.cols[m][k] - sig[k - K1] * b.cols[m][0]) / s0 for k in range(K1, K2 + 1)]
        cols += [g[m] for m in idx] + [[1j * z for z in g[m]] for m in idx]
    return sig, cols


def theta0(T, R, free_c, c=None):
    idx = [m for m in range(T.M) if m != T.pin]
    c = c or T.c
    return [mp.mpf(R)] + ([mp.mpf(c[m].real) for m in idx] + [mp.mpf(c[m].imag) for m in idx] if free_c else [])


def linear_start(T, R, data):
    """c at a given R from the homogeneous linear system sum_m c_m (col_m[k] - data_k col_m[0]) = 0, the pin held"""
    mp.mp.dps = DPS_FIT
    b = T.basis(R)
    idx = [m for m in range(T.M) if m != T.pin]
    n = len(idx)
    A = mp.zeros(2 * (K2 - K1 + 1), 2 * n)
    rhs = mp.zeros(2 * (K2 - K1 + 1), 1)
    for r, k in enumerate(range(K1, K2 + 1)):
        for q, m in enumerate(idx):
            z = (b.cols[m][k] - data[k] * b.cols[m][0]) * T.w[r]
            A[2 * r, q], A[2 * r + 1, q] = z.real, z.imag
            A[2 * r, n + q], A[2 * r + 1, n + q] = -z.imag, z.real
        z = T.c[T.pin] * (b.cols[T.pin][k] - data[k] * b.cols[T.pin][0]) * T.w[r]
        rhs[2 * r], rhs[2 * r + 1] = -z.real, -z.imag
    x, _ = mp.qr_solve(A, rhs)
    c = list(T.c)
    for q, m in enumerate(idx):
        c[m] = mp.mpc(x[q], x[n + q])
    return c


def resid(sig, data, w):
    r = []
    for s, d, wk in zip(sig, data, w):
        r += [wk * (s.real - d.real), wk * (s.imag - d.imag)]
    return r


def jmatrix(cols, w):
    J = mp.zeros(2 * len(w), len(cols))
    for j, col in enumerate(cols):
        for k, z in enumerate(col):
            z = mp.mpc(z)
            J[2 * k, j], J[2 * k + 1, j] = w[k] * z.real, w[k] * z.imag
    return J


def gauss_newton(evalf, theta, data, w, max_it=MAX_IT, tol=TOL_R):
    """minimize sum |sigma(theta) - data|^2 weighted by w^2 (real and imaginary parts), halving a step that raises it.
    evalf(theta) -> (sigma_k, [d sigma_k / d theta_j]). Stops when the step in theta[0] is below tol; fails after max_it."""
    mp.mp.dps = DPS_FIT
    sig, cols = evalf(theta)
    r = resid(sig, data, w)
    chi = sum(x * x for x in r)
    for it in range(1, max_it + 1):
        J = jmatrix(cols, w)
        d, _ = mp.qr_solve(J, mp.matrix([-x for x in r]))
        lam = mp.mpf(1)
        for _ in range(12):
            th = [theta[j] + lam * d[j] for j in range(len(theta))]
            sn, cn = evalf(th)
            rn = resid(sn, data, w)
            chin = sum(x * x for x in rn)
            if chin <= chi * (1 + mp.mpf("1e-12")):
                break
            lam /= 2
        else:                       # no lower chi2 at any damping: at the arithmetic's floor if the step is below tol
            conv = abs(d[0]) < tol
            return dict(theta=theta, chi2=float(chi), iters=it, converged=conv, why="" if conv else "no descent", sig=sig, cols=cols)
        step = abs(lam * d[0])
        theta, sig, cols, r, chi = th, sn, cn, rn, chin
        if step < tol:
            return dict(theta=theta, chi2=float(chi), iters=it, converged=True, sig=sig, cols=cols)
    return dict(theta=theta, chi2=float(chi), iters=max_it, converged=False, why="iteration cap")


def gauss_newton_floor(evalf, theta, data, sig_true, eps, w, f0=mp.mpf("1e-2")):
    """gauss_newton from a start far from the minimum. The measured errors reach 1e-26, so the weighted problem is curved
    on a scale of 1e-7 of the Newton step and a damped step from R + 0.05 finds no descent. The errors are floored at f0 and
    the floor is lowered by decades to the measured errors; the last stage is gauss_newton at the true weights w."""
    stages, f = [], f0
    while f > min(eps[K1:K2 + 1]):
        stages.append(f)
        f /= 10
    out = None
    for f in stages:
        ws = [mp.sqrt(2) / (max(eps[k], f) * abs(sig_true[k])) for k in range(K1, K2 + 1)]
        out = gauss_newton(evalf, theta, data, ws, max_it=25, tol=mp.mpf("1e-9") * f)
        if not out["converged"]:
            out["why"] = f"floor {mp.nstr(f, 3)}: " + out.get("why", "")
            return out
        theta = out["theta"]
    res = gauss_newton(evalf, theta, data, w, max_it=MAX_IT, tol=TOL_R)
    res["stages"] = len(stages)
    return res


def gn_std(cols, w, j=0):
    """sqrt of the (j, j) element of (J^T J)^-1: the standard deviation of parameter j at unit-variance weights"""
    mp.mp.dps = DPS_FIT
    J = jmatrix(cols, w)
    C = mp.inverse(J.T * J)
    return mp.sqrt(C[j, j])


# ---------------------------------------------------------------- one plant
_TRUTH = {}


def truth(name):
    if name not in _TRUTH:
        _TRUTH[name] = Truth(name)
    return _TRUTH[name]


def noisy_data(T, seed):
    mp.mp.dps = pw.DPS
    return [mp.mpc(z) for z in pg.noisy(T.sig, seed, [float(x) for x in T.eps])][K1:K2 + 1]


def refit(args):
    """one noisy draw: the fitted end's shift from the planted end (free c, or c fixed at the plant's)"""
    name, seed, free_c, wscale = args
    T = truth(name)
    data = noisy_data(T, seed)
    w = [x / wscale for x in T.w]
    t0 = time.time()
    ev = lambda th: model(T, th, free_c)  # noqa: E731
    res = gauss_newton(ev, theta0(T, T.R, free_c), data, w)
    out = dict(name=name, seed=seed, free_c=free_c, converged=res["converged"], iters=res["iters"], chi2=res["chi2"],
               seconds=time.time() - t0)
    out["R_fit"] = float(res["theta"][0])
    out["shift"] = float(abs(res["theta"][0] - T.R))
    out["why"] = res.get("why", "")
    return out


def pool_map(fn, tasks, procs):
    if procs <= 1:
        return [fn(t) for t in tasks]
    import multiprocessing as mpr
    with mpr.get_context("spawn").Pool(procs, initializer=_worker_init) as p:
        return p.map(fn, tasks, chunksize=1)


def _worker_init():
    os.nice(10)


def plant_floor(name, procs, free_c=True, wscale=1, sets=(("547", pw.SEED_547), ("668", pw.SEED_FRESH))):
    """the oracle's noise on one plant: for each seed set the largest shift of the fitted end over pw.NSEED draws"""
    T = truth(name)
    mp.mp.dps = DPS_FIT
    ev = lambda th: model(T, th, free_c)  # noqa: E731
    sig, cols = ev(theta0(T, T.R, free_c))
    w = [x / wscale for x in T.w]
    std = float(gn_std(cols, w))
    tasks = [(name, seed0 + i, free_c, wscale) for _, seed0 in sets for i in range(pw.NSEED)]
    out = pool_map(refit, tasks, procs)
    rec = dict(name=name, kind=T.kind, wf=T.wf, R=float(T.R), M=T.M, free_c=free_c, gn_std=std,
               all_converged=all(o["converged"] for o in out), draws=out)
    for q, (lab, seed0) in enumerate(sets):
        sh = [o["shift"] for o in out[q * pw.NSEED:(q + 1) * pw.NSEED]]
        rec[f"noise_{lab}"] = max(sh)
        rec[f"rms_{lab}"] = math.sqrt(sum(x * x for x in sh) / len(sh))
    return rec


# ---------------------------------------------------------------- controls
def family_check(T, offset=0):
    """(v) the model at the plant's (c, R) against FarPlant's own series"""
    mp.mp.dps = DPS_FIT
    sig, _ = series(T.basis(T.R + offset), T.c)
    return max(abs(sig[k - K1] - T.sig[k]) / abs(T.sig[k]) for k in range(K1, K2 + 1))


def control_i(name, mut):
    """(i) noise-free data from R + 0.05"""
    T = truth(name)
    mp.mp.dps = DPS_FIT
    data = T.sig[K1:K2 + 1]
    R0 = T.R + mp.mpf("0.05")
    c0 = linear_start(T, R0, T.sig)
    ev = lambda th: model(T, th, True)  # noqa: E731
    t0 = time.time()
    if mut == "start_off":
        got = R0
        it, ok = 0, False
    else:
        res = gauss_newton_floor(ev, theta0(T, R0, True, c0), data, T.sig, T.eps, T.w)
        got, it, ok = res["theta"][0], res["iters"], res["converged"]
    err = abs(got - T.R)
    return dict(plant=name, start_error=0.05, R_err=float(err), iters=it, converged=bool(ok), seconds=round(time.time() - t0, 1),
                passed=bool(err < mp.mpf("1e-12")))


def control_ii(procs, mut):
    """(ii) D1: the GN standard deviation against the scatter of 200 refits"""
    name = "D1 chord2"
    T = truth(name)
    wscale = 10 if mut == "err_x10" else 1          # the covariance at 10 x the errors, the draws at the measured ones
    mp.mp.dps = DPS_FIT
    sig, cols = model(T, theta0(T, T.R, True), True)
    std = float(gn_std(cols, [x / wscale for x in T.w]))
    out = pool_map(refit, [(name, SEED_SCATTER + i, True, 1) for i in range(200)], procs)
    sh = [o["shift"] for o in out]
    rms = math.sqrt(sum(x * x for x in sh) / len(sh))
    ratio = std / rms
    return dict(plant=name, gn_std=std, scatter_rms=rms, ratio=ratio, draws=len(sh), all_converged=all(o["converged"] for o in out),
                passed=bool(abs(ratio - 1) <= 0.25 and all(o["converged"] for o in out)))


def control_iii(name, procs, mut):
    """(iii) c fixed against free c, on the plant's 10 C3 draws"""
    free = plant_floor(name, procs, True, 1, sets=(("547", pw.SEED_547),))
    fixed = plant_floor(name, procs, False, 1, sets=(("547", pw.SEED_547),))
    if mut == "free_pinned":
        free = fixed
    ratio = free["noise_547"] / fixed["noise_547"]
    return dict(plant=name, free_noise=free["noise_547"], fixed_noise=fixed["noise_547"], ratio=ratio,
                passed=bool(ratio >= 5))


def control_iv(mut):
    """(iv) toy sigma_k = r^k, r = rho e^{i phi}, rho free: the closed form std = rho / sqrt(2 sum k^2 / eps_k^2)"""
    mp.mp.dps = DPS_FIT
    rho, phi, K = mp.mpf("1.7"), mp.mpf("0.6"), K2
    eps = [mp.mpf("1e-12") * (1 + mp.mpf(k) / 3) for k in range(K + 1)]
    ph = mp.expjpi(phi / mp.pi)
    sig = [(rho * ph) ** k for k in range(1, K + 1)]
    w = [mp.sqrt(2) / (eps[k] * (1.01 if mut == "toy_eps" else 1) * abs(sig[k - 1])) for k in range(1, K + 1)]

    def ev(th):
        r = th[0] * ph
        return [r ** k for k in range(1, K + 1)], [[k * th[0] ** (k - 1) * ph ** k for k in range(1, K + 1)]]
    s, cols = ev([rho])
    got = gn_std(cols, w)
    want = rho / mp.sqrt(2 * sum(mp.mpf(k) ** 2 / eps[k] ** 2 for k in range(1, K + 1)))
    err = abs(got / want - 1)
    fit = gauss_newton(ev, [rho + mp.mpf("0.05")], sig, w)
    return dict(gn_std=float(got), closed_form=float(want), rel_diff=float(err), refit_err=float(abs(fit["theta"][0] - rho)),
                refit_converged=bool(fit["converged"]), passed=bool(err < 1e-6 and fit["converged"] and abs(fit["theta"][0] - rho) < 1e-12))


MUT_CONTROL = {"start_off": "i", "err_x10": "ii", "free_pinned": "iii", "toy_eps": "iv", "family_offset": "v"}


def run_controls(outdir, procs, mut):
    rows = []
    if mut and mut not in MUT_CONTROL:
        raise SystemExit(f"unknown mutation {mut}")
    want = lambda label: not mut or MUT_CONTROL[mut] == label  # noqa: E731

    def add(label, text, d):
        d = dict(d)
        d["control"], d["what"] = label, text
        rows.append(d)
        print(f"({label}) {text}: {'pass' if d['passed'] else 'FAIL'}  " + "  ".join(
            f"{k} {v:.3g}" if isinstance(v, float) else f"{k} {v}" for k, v in d.items() if k not in ("control", "what", "passed")))
        sys.stdout.flush()
    mp.mp.dps = DPS_FIT
    for name in ("D1 chord2", "D2 arcjump"):
        if want("v"):
            T = truth(name)
            e = family_check(T, offset=mp.mpf("1e-3") if mut == "family_offset" else 0)
            add("v", f"{name}: the model at the plant's (c, R) equals FarPlant's series to 1e-30",
                dict(plant=name, max_rel_diff=float(e), passed=bool(e < 1e-30)))
    for name in ("D1 chord2", "D2 arcjump"):
        if want("i"):
            add("i", f"{name}: noise-free fit recovers R to 1e-12 from R + 0.05", control_i(name, mut))
    if want("iv"):
        add("iv", "toy a_k = r^k: GN standard deviation equals the closed form to 1e-6", control_iv(mut))
    if want("ii"):
        add("ii", "D1: GN standard deviation within 25% of the scatter of 200 refits", control_ii(procs, mut))
    for name in ("D1 chord2", "D2 arcjump"):
        if want("iii"):
            add("iii", f"{name}: c fixed gives a noise at least 5 times below the free fit's", control_iii(name, procs, mut))
    name = "controls" + (f"_mutate_{mut}" if mut else "")
    json.dump(rows, open(os.path.join(outdir, name + ".json"), "w"), indent=1, default=str)
    keys = sorted({k for r in rows for k in r})
    first = ["control", "what", "passed"]
    with open(os.path.join(outdir, name + ".csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=first + [k for k in keys if k not in first])
        wr.writeheader()
        wr.writerows(rows)
    bad = [r["control"] + " " + r["what"] for r in rows if not r["passed"]]
    if mut:
        fired = bool(bad)
        print(f"mutation {mut}: {'FIRED' if fired else 'DID NOT FIRE'} ({len(bad)} checks failed)")
        return 1 if fired else 2
    print("controls: all pass" if not bad else f"controls: {len(bad)} FAIL: {bad}")
    return 1 if bad else 0


# ---------------------------------------------------------------- the judged run
def run_floor(outdir, names, procs):
    rec = {}
    for name in names:
        t0 = time.time()
        r = plant_floor(name, procs)
        r["seconds"] = time.time() - t0
        rec[name] = r
        print(f"{name:22s} R {r['R']:.4f} M {r['M']}  oracle noise {r['noise_547']:.4f} (fresh {r['noise_668']:.4f})  rms {r['rms_547']:.4f}"
              f"  GN std {r['gn_std']:.4f}  converged {r['all_converged']}  {r['seconds']:.0f} s")
        sys.stdout.flush()
        json.dump(rec, open(os.path.join(outdir, "oracle_floor.json"), "w"), indent=1)
    rows = [{k: v for k, v in r.items() if k != "draws"} for r in rec.values()]
    with open(os.path.join(outdir, "oracle_floor.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    with open(os.path.join(outdir, "oracle_draws.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=["name", "seed", "R_fit", "shift", "converged", "iters", "chi2", "seconds", "why"])
        wr.writeheader()
        for r in rec.values():
            for o in r["draws"]:
                wr.writerow({k: o[k] for k in wr.fieldnames})
    judged = [n for n in JUDGED if n in rec]
    if len(judged) == len(JUDGED):
        over = [n for n in judged if rec[n]["noise_547"] > C_BARS["C3"]]
        print(f"decision rule on the five: oracle noise > 0.01 on {len(over)}: {over}" if over else
              "decision rule on the five: oracle noise <= 0.01 on all five")
    return 0 if all(r["all_converged"] for r in rec.values()) else 1


def main():
    argv = sys.argv[1:]
    from raw_out import pop_allow, require_raw
    allow = pop_allow(argv)
    mut = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    procs = int(next((a.split("=", 1)[1] for a in argv if a.startswith("--procs=")), 1))
    names = next((a.split("=", 1)[1].split(",") for a in argv if a.startswith("--plants=")), ["D1 chord2"] + list(JUDGED))
    argv = [a for a in argv if not a.startswith(("--mutate=", "--procs=", "--plants="))]
    pg.NOISE_MODE = "measured"
    if not argv or argv[0] not in ("floor", "controls", "toy"):
        raise SystemExit(__doc__)
    if argv[0] == "toy":
        d = control_iv(mut)
        print(d)
        sys.exit(0 if d["passed"] else 1)
    outdir = argv[1]
    require_raw(os.path.join(outdir, "x.json"), allow=allow)
    os.makedirs(outdir, exist_ok=True)
    if argv[0] == "controls":
        sys.exit(run_controls(outdir, procs, mut))
    sys.exit(run_floor(outdir, names, procs))


if __name__ == "__main__":
    main()
