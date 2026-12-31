#!/usr/bin/env python3
"""The candidate orbit of the cone flow at high precision (proof/EXISTENCE_CONE.md, stage 4).

G = 35 nodes X_i (Chebyshev coefficients of q and W, arb midpoints) and the half period T. A pass runs every group (two windows of
length T/70, the series sweep of cone_cert_series.py at degree n and order K) from its node, in parallel, and gives the residuals
R_i = Phi_i(X_i) - X_{i+1}, R_{G-1} = Phi_{G-1}(X_{G-1}) - J X_0, J (q, W) = (-q, W). A step corrects the nodes by the chord of the
bordered block system with float64 monodromies of the degree nJ cone (cone_core.py), the phase row of cone_orbit.py, and, above
degree nJ, by delta_{i+1} = R_i. Every state is saved as exact (mantissa, exponent) pairs.

From solver/proof:
  python3 cone_cert_orbit.py jac --npz=ORB.npz --out=JAC.npz [--nJ=80 --h=0.0005]
  python3 cone_cert_orbit.py jacst --state=STATE.pkl --out=JAC.npz [--nJ=140 --h=0.0005]   (monodromies at a state's nodes)
  python3 cone_cert_orbit.py delta --dir=WINDIR [--out=DELTA.json]   (T and Delta from the window series, against the published intervals)
  python3 cone_cert_orbit.py start --npz=ORB.npz --n=96 --K=14 --out=STATE.pkl
  python3 cone_cert_orbit.py run --state=STATE.pkl --jac=JAC.npz --n=160 --K=24 --prec=192 --iters=3 --procs=12 --out=NEW.pkl
  python3 cone_cert_orbit.py run ... --final=DIR   (also encloses every window and saves its series in DIR)
  python3 cone_cert_orbit.py run ... --groups=LO:HI   (a pass over those groups only, at this run's n and K: no step, no state; writes
                                    OUT.R as {group: (rq, rW)} and, with --final, their windows)
  python3 cone_cert_orbit.py run ... --r0=R.pkl    (the first step uses the stored residuals of this state, no first pass)
Stops when a step cuts max|R| by less than 10 (the floor of the level) or max|R| is below --tol.
Controls: --mutate=nojump closes the orbit with the identity instead of J (the residual stays near 2 and the run exits 1);
--mutate=nochord drops the Jacobian from the step (max|R| must not fall by 10: exit 1).
"""
import multiprocessing as mp
import os
import pickle
import sys
import time

import numpy as np
from flint import arb, ctx, fmpq
import flint

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "rt"))
import cone_cert_window as cw  # noqa: E402
import cone_cert_series as cs  # noqa: E402
from cone_cert_window import Space, arg, fail, frac  # noqa: E402

G = 35


def pack(v):
    out = []
    for x in v:
        m, e = x.mid().man_exp()
        out.append((int(m), int(e)))
    return out


def unpack(p):
    return [arb(m) * arb(2) ** e if m else arb(0) for m, e in p]


def pad(v, n1):
    return list(v) + [arb(0)] * (n1 - len(v))


def tdec(T):
    return T.mid().str(60, radius=False)


# ------------------------------------------------------------------------------------------------ workers
_cache = {}


def _space(D, n, sa, sb, prec):
    key = (D, n, sa, sb, prec)
    if key not in _cache:
        ctx.prec = prec
        S = Space(frac(D), n, frac(sa), frac(sb))
        _cache.clear()
        _cache[key] = (S, cs.Ops(S))
    ctx.prec = prec
    return _cache[key]


def run_group(job):
    """Two windows from the node; returns the end data and, with job['dir'], saves each window's series."""
    os.nice(10)
    D, n, K, prec = job["D"], job["n"], job["K"], job["prec"]
    S, ops = _space(D, n, job["sa"], job["sb"], prec)
    n1 = n + 1
    w = arb(job["T"]) / 70
    q, W, ch = pad(unpack(job["q"]), n1), pad(unpack(job["W"]), n1), pad(unpack(job["chat"]), n1)
    t0 = time.time()
    reps = []
    for half in range(2):
        sw = cs.sweep(S, ops, q, W, K, ch)
        if job.get("dir"):
            enc, rep = cs.enclose(S, ops, w, sw)
            reps.append({k: (float(v) if not isinstance(v, list) else v) for k, v in rep.items()})
            with open(os.path.join(job["dir"], f"win_{2 * job['i'] + half:02d}.pkl"), "wb") as f:
                pickle.dump(dict(i=2 * job["i"] + half, n=n, K=K, prec=prec, T=job["T"], D=D,
                                 sw={k: ([pack(v) for v in vals] if k != "time" else vals) for k, vals in sw.items()},
                                 rep=reps[-1]), f)
        q = cs.eval_poly_tau(sw["q"], w)
        W = cs.eval_poly_tau(sw["W"], w)
        ch = cs.eval_poly_tau(sw["ch"], w)
    return dict(i=job["i"], q=pack(q), W=pack(W), chat=pack(ch), time=time.time() - t0, reps=reps)


# ------------------------------------------------------------------------------------------------ passes and steps
def jmat_apply(n1, v):
    """J (q, W) on coefficient vectors given as (list q, list W)."""
    return [-x for x in v[0]], list(v[1])


def residuals(st, res, mutate=None, only=None):
    """R_i as float64 arrays of coefficients [q | W] (length 2 n1) and their max; a dict by group when only is given."""
    n1 = st["n"] + 1
    ends = {r["i"]: (unpack(r["q"]), unpack(r["W"])) for r in res}
    R = []
    for i in range(G) if only is None else sorted(only):
        eq, eW = ends[i]
        if i < G - 1:
            nq, nW = pad(unpack(st["X"][i + 1][0]), n1), pad(unpack(st["X"][i + 1][1]), n1)
        else:
            q0, W0 = pad(unpack(st["X"][0][0]), n1), pad(unpack(st["X"][0][1]), n1)
            nq, nW = (q0, W0) if mutate == "nojump" else jmat_apply(n1, (q0, W0))
        R.append(([a - b for a, b in zip(eq, nq)], [a - b for a, b in zip(eW, nW)]))
    return R if only is None else dict(zip(sorted(only), R))


def fl(v):
    return np.array([float(x) for x in v])


def newton_step(st, R, jac, mutate=None):
    """Chord step: returns list of (dq, dW) as arb coefficient lists (n1 each) and dT (float)."""
    nJ = int(jac["nJ"])
    n = st["n"]
    n1 = n + 1
    m1 = nJ + 1
    m = 2 * m1
    Us, fs, psi = jac["Us"], jac["fs"], jac["psi"]
    from cone_core import Cone
    C = Cone(float(jac["D"]), nJ, float(jac["sa"]), float(jac["sb"]))
    xs = (C.s - 0.5 * (float(jac["sa"]) + float(jac["sb"]))) / (0.5 * (float(jac["sb"]) - float(jac["sa"])))
    ch = np.polynomial.chebyshev

    def nodal(cq, cW):
        a, b = fl(cq)[:m1], fl(cW)[:m1]
        return np.r_[ch.chebval(xs, a), ch.chebval(xs, b)]

    def coefs(v):
        return ch.chebfit(xs, v[:m1], nJ), ch.chebfit(xs, v[m1:], nJ)

    Jm = np.diag(np.r_[-np.ones(m1), np.ones(m1)]) if mutate != "nojump" else np.eye(m)
    N = G * m + 1
    A = np.zeros((N, N))
    for j in range(G):
        if mutate != "nochord":
            A[j * m:(j + 1) * m, j * m:(j + 1) * m] = Us[j]
        else:
            A[j * m:(j + 1) * m, j * m:(j + 1) * m] = 0.0
        if j < G - 1:
            A[j * m:(j + 1) * m, (j + 1) * m:(j + 2) * m] = -np.eye(m)
        A[j * m:(j + 1) * m, -1] = fs[j] / G
    A[(G - 1) * m:G * m, 0:m] = -Jm
    A[-1, 0:m] = psi
    x0n = nodal(unpack(st["X"][0][0]), unpack(st["X"][0][1]))
    ph = psi @ (x0n - jac["x0g"])
    rhs = -np.r_[np.concatenate([nodal(*R[j]) for j in range(G)]), ph]
    d = np.linalg.solve(A, rhs)
    dX = d[:-1].reshape(G, m)
    dT = float(d[-1])
    out = []
    for i in range(G):
        cq, cW = coefs(dX[i])
        dq = [arb(float(x)) for x in cq] + [arb(0)] * (n1 - m1)
        dW = [arb(float(x)) for x in cW] + [arb(0)] * (n1 - m1)
        if i > 0:
            Rq, RW = R[i - 1]
            for k in range(m1, n1):
                dq[k], dW[k] = Rq[k], RW[k]
        else:
            Rq, RW = R[G - 1]
            for k in range(m1, n1):
                dq[k], dW[k] = -Rq[k], RW[k]
        out.append((dq, dW))
    return out, dT


def apply_step(st, steps, dT):
    n1 = st["n"] + 1
    X = []
    for i in range(G):
        q, W = pad(unpack(st["X"][i][0]), n1), pad(unpack(st["X"][i][1]), n1)
        X.append((pack([a + b for a, b in zip(q, steps[i][0])]), pack([a + b for a, b in zip(W, steps[i][1])])))
    T = arb(st["T"]) + arb(dT)
    return dict(st, X=X, T=tdec(T))


def do_pass(st, procs, n, K, prec, final=None, groups=range(G)):
    jobs = [dict(i=i, D=st["D"], n=n, K=K, prec=prec, sa=st["sa"], sb=st["sb"], T=st["T"], q=st["X"][i][0], W=st["X"][i][1],
                 chat=st["chat"][i], dir=final) for i in groups]
    t0 = time.time()
    res = []
    with mp.get_context("spawn").Pool(procs) as pool:
        for r in pool.imap_unordered(run_group, jobs):
            res.append(r)
            print(f"    group {r['i']:2d} done {r['time']:7.1f} s ({len(res)}/{len(jobs)}, {time.time() - t0:.0f} s)", flush=True)
    return sorted(res, key=lambda r: r["i"]), time.time() - t0


def cmd_start(npz, n, K, out):
    import cone_core as cc
    z = np.load(npz)
    D, fn, sa, sb = float(z["D"]), int(z["n"]), float(z["sa"]), float(z["sb"])
    cone = cc.Cone(D, fn, sa, sb)
    S0 = Space(frac(D), fn, frac(sa), frac(sb))
    ctx.prec = 192
    X, chat = [], []
    for x in z["X"]:
        q = cw.from_nodal(S0, x[: fn + 1], cone.s)
        W = cw.from_nodal(S0, x[fn + 1:], cone.s)
        xs = (cone.s - float(S0.sc)) / float(S0.h)
        qn = np.polynomial.chebyshev.chebval(xs, [float(a) for a in q])
        Wn = np.polynomial.chebyshev.chebval(xs, [float(a) for a in W])
        c0 = cw.from_nodal(S0, cone.cone_funcs(qn, Wn)["chat"].v, cone.s)
        X.append((pack(pad(q, n + 1)), pack(pad(W, n + 1))))
        chat.append(pack(pad(c0, n + 1)))
    st = dict(D=str(arg("D", "4")), n=n, K=K, sa=sa, sb=sb, T=tdec(arb(float(z["T"]))), X=X, chat=chat)
    with open(out, "wb") as f:
        pickle.dump(st, f)
    print(f"start {out}: D {st['D']} n {n} K {K} T {st['T']}")


def cmd_jac(npz, out, nJ, h):
    import cone_core as cc
    z = np.load(npz)
    D, fn, sa, sb = float(z["D"]), int(z["n"]), float(z["sa"]), float(z["sb"])
    C = cc.Cone(D, nJ, sa, sb)
    from cone_orbit import resample
    Cs = cc.Cone(D, fn, sa, sb)
    X = np.array([resample(Cs, C, x) for x in z["X"]])
    T = float(z["T"])
    m = X.shape[1]
    Us, fs = np.zeros((G, m, m)), np.zeros_like(X)
    t0 = time.time()
    for j in range(G):
        e, U = C.flow_tan(X[j], T / G, h)
        Us[j], fs[j] = U, C.rhs(e)
    psi = C.rhs(X[0])
    psi = psi / np.linalg.norm(psi)
    np.savez(out, D=D, nJ=nJ, sa=sa, sb=sb, Us=Us, fs=fs, psi=psi, x0g=X[0], T=T, h=h)
    print(f"jac {out}: nJ {nJ} h {h} {time.time() - t0:.0f} s")


def cmd_jac_state(state, out, nJ, h):
    """Monodromies at the nodes of a saved state (the chord's Jacobian at the orbit it has reached)."""
    import cone_core as cc
    with open(state, "rb") as f:
        st = pickle.load(f)
    D, sa, sb = float(st["D"]), st["sa"], st["sb"]
    C = cc.Cone(D, nJ, sa, sb)
    m1 = nJ + 1
    xs = (C.s - 0.5 * (sa + sb)) / (0.5 * (sb - sa))
    ch = np.polynomial.chebyshev
    X = np.array([np.r_[ch.chebval(xs, fl(unpack(q))[:m1]), ch.chebval(xs, fl(unpack(W))[:m1])] for q, W in st["X"]])
    T = float(arb(st["T"]))
    m = X.shape[1]
    Us, fs = np.zeros((G, m, m)), np.zeros_like(X)
    t0 = time.time()
    for j in range(G):
        e, U = C.flow_tan(X[j], T / G, h)
        Us[j], fs[j] = U, C.rhs(e)
    psi = C.rhs(X[0])
    psi = psi / np.linalg.norm(psi)
    np.savez(out, D=D, nJ=nJ, sa=sa, sb=sb, Us=Us, fs=fs, psi=psi, x0g=X[0], T=T, h=h)
    print(f"jac {out}: nJ {nJ} h {h} from {state} {time.time() - t0:.0f} s")


def cmd_delta(windir, out):
    """T and the echoing period Delta = 2T - 2 int_0^T W(sigma, 0) d sigma from the 70 window series (midpoints, 256 bits),
    against the published intervals of T and Delta at D = 4. --mutate=nointegral drops the integral term (exit 1)."""
    import glob
    import json
    ctx.prec = 256
    wins = sorted(glob.glob(os.path.join(windir, "win_*.pkl")))
    ints = arb(0)
    T = None
    for wf in wins:
        with open(wf, "rb") as f:
            win = pickle.load(f)
        T = arb(win["T"])
        w = T / 70
        x = arb(0) - arb(3) / 8
        x = x / (arb(5) / 8)
        Tm = [arb(1), x]
        n1 = len(unpack(win["sw"]["W"][0]))
        for m in range(2, n1):
            Tm.append(2 * x * Tm[-1] - Tm[-2])
        wk = arb(1)
        for j, vec in enumerate(win["sw"]["W"]):
            wk = wk * w
            v0 = sum((c * t for c, t in zip(unpack(vec), Tm)), arb(0))
            ints += v0 * wk / (j + 1)
    mut = arg("mutate", None)
    Delta = 2 * T - (arb(0) if mut == "nointegral" else 2 * ints)
    Tlo, Thi = arb("1.05750456563746331"), arb("1.05750456563746332")
    Dlo, Dhi = arb("3.445452402227821"), arb("3.445452402227822")
    inT = T > Tlo and T < Thi
    inD = Delta > Dlo and Delta < Dhi
    import csv
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "hp", "data", "delta_all.csv")) as f:
        rows = [r for r in csv.reader(f) if r and r[0] == "4.0"]
    stored, serr = arb(rows[0][1]), float(rows[0][5])
    dif = abs(float(Delta - stored))
    inS = dif <= 3 * serr
    res = dict(T=T.mid().str(40, radius=False), Delta=Delta.mid().str(40, radius=False), n_windows=len(wins),
               T_in_published_interval=bool(inT), Delta_in_published_interval=bool(inD),
               Delta_minus_stored_hp_data=dif, stored_err_hp_data=serr, T_within_1e16_of_task_value=bool(abs(float(T - arb("1.0575045656374633"))) < 1e-16))
    print(json.dumps(res, indent=1))
    if out:
        with open(out, "w") as f:
            json.dump(res, f, indent=1)
    if not (inT and inD and inS and res["T_within_1e16_of_task_value"]):
        fail("delta", "T or Delta outside the published interval or the stored value")


def main():
    cmd = sys.argv[1]
    if cmd == "delta":
        cmd_delta(arg("dir", ""), arg("out", ""))
        return
    if cmd == "jacst":
        cmd_jac_state(arg("state", ""), arg("out", ""), int(arg("nJ", "140")), float(arg("h", "0.0005")))
        return
    if cmd == "jac":
        cmd_jac(arg("npz", ""), arg("out", ""), int(arg("nJ", "80")), float(arg("h", "0.0005")))
        return
    if cmd == "start":
        cmd_start(arg("npz", ""), int(arg("n", "96")), int(arg("K", "14")), arg("out", ""))
        return
    mutate = arg("mutate", None)
    n, K, prec = int(arg("n", "96")), int(arg("K", "14")), int(arg("prec", "192"))
    procs, iters, tol = int(arg("procs", "12")), int(arg("iters", "3")), float(arg("tol", "1e-32"))
    print(f"python-flint {flint.__version__}, FLINT {getattr(flint, '__FLINT_VERSION__', '?')}, numpy {np.__version__}, "
          f"level (n {n}, K {K}, prec {prec})")
    with open(arg("state", ""), "rb") as f:
        st = pickle.load(f)
    jac = dict(np.load(arg("jac", "")))
    ctx.prec = prec
    n1 = n + 1
    st["X"] = [(pack(pad(unpack(q), n1)), pack(pad(unpack(W), n1))) for q, W in st["X"]]
    st["chat"] = [pack(pad(unpack(c), n1)) for c in st["chat"]]
    st["n"], st["K"] = n, K
    final = arg("final", None)
    if final:
        os.makedirs(final, exist_ok=True)
    if arg("groups", None):
        lo, hi = (int(x) for x in arg("groups", "").split(":"))
        res, dt = do_pass(st, procs, n, K, prec, final, range(lo, hi))
        R = residuals(st, res, mutate, {r["i"] for r in res})
        with open(arg("out", "") + ".R", "wb") as f:
            pickle.dump({i: (pack(rq), pack(rW)) for i, (rq, rW) in R.items()}, f)
        rmax = max(max(abs(float(x)) for x in rq + rW) for rq, rW in R.values())
        print(f"  groups {lo}:{hi}: pass {dt:.0f} s, max|R| {rmax:.3e}", flush=True)
        print("DONE", f"max|R| {rmax:.3e}")
        return
    prev = None
    last = None
    for it in range(iters + 1):
        is_last = it == iters
        if it == 0 and arg("r0", None):
            with open(arg("r0", ""), "rb") as f:
                R = [(unpack(rq), unpack(rW)) for rq, rW in pickle.load(f)]
            res, dt = None, 0.0
        else:
            res, dt = do_pass(st, procs, n, K, prec, final)
            R = residuals(st, res, mutate)
            with open(arg("out", "") + ".R", "wb") as f:
                pickle.dump([(pack(rq), pack(rW)) for rq, rW in R], f)
        rmax = max(max(abs(float(x)) for x in rq + rW) for rq, rW in R)
        rj = [max(max(abs(float(x)) for x in rq + rW) for rq, rW in R)]
        print(f"  iteration {it}: pass {dt:.0f} s, max|R| {rmax:.3e}, T {st['T'][:40]}", flush=True)
        if res is not None:
            st["chat"] = [r["chat"] for r in res]
        with open(arg("out", ""), "wb") as f:
            pickle.dump(dict(st, rmax=rmax), f)
        if rmax < tol:
            print(f"  below tol {tol:.0e}")
            break
        if prev is not None and rmax > prev / 10:
            print(f"  floor of the level: step cut max|R| by {prev / rmax:.2f}")
            last = rmax
            break
        prev = rmax
        if is_last:
            break
        steps, dT = newton_step(st, R, jac, mutate)
        st = apply_step(st, steps, dT)
        print(f"  step: dT {dT:.3e}", flush=True)
    if mutate and not (prev is not None and rmax < prev / 10):
        fail("control", f"max|R| {rmax:.3e} did not fall by 10 under --mutate={mutate}")
    print("DONE", f"max|R| {rmax:.3e}")


if __name__ == "__main__":
    main()
