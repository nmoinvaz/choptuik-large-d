"""Where the n^-3 of the two-series join comes from (#1128, notes/FACTORED_FORM_S.md section 14).

Stages (each writes its own output; the later ones read the earlier ones):
  dump   : form the raw Jacobian J of join2_mp's M = 3 join (a = 0, the band kept) and the band's part Jb at a stored solution
           (a json of join2_band.py's sweep or fine scan), at x_l = 1/sqrt 2 (E = 1); writes one json per point.

    python3 join2_power.py dump --out=DIR [--xl=0.7071067811865475244] [--procs=4] FILE.json ...
  homotopy : Newton homotopy F(z) = (1 - s) F(z0) of the M = 5 join, pseudo-arclength in (y, s) (y hp's scaled unknowns), from the
           stored M = 3 solution embedded at M = 5; a turning point of s is recorded with the null vector of J there.

    python3 join2_power.py homotopy --M=5 --from=M3SOLUTION.json --out=PREFIX [--D=50] [--xl=0.7] [--K=300] [--h0=1e-2]
"""
import concurrent.futures as cf
import json
import os
import sys
import time

import gmpy2
import mpmath as mp
import numpy as np
from gmpy2 import mpfr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

XL_E1 = "0.7071067811865475244"
DIGITS = 70


def opts(argv):
    o, pos = {}, []
    for a in argv:
        if a.startswith("--"):
            k, eq, v = a[2:].partition("=")
            o[k] = v if eq else "1"
        else:
            pos.append(a)
    return o, pos


def _dump_one(args):
    """J and Jb (raw, 3M + 1 square) at the stored solution of one json, x_l as given; returns the output path"""
    f, out, xl = args
    import join2_band as jb
    import join2_mp as jm
    d = json.load(open(f))
    jm.setprec(int(d.get("bits", 420)))
    M, D = d["M"], d["D"]
    name = "%s/D%g_M%d.json" % (out, D, M)
    if os.path.exists(name):
        return name
    t0 = time.time()
    z = np.array([mpfr(x) for x in d["z"]], dtype=object)
    Jn = jm.Join(D, M, xl=xl, ks=d["ks"], K=d["K"], a=0)
    F, J, Jb, J1, bval, b1val, N = jb.evaluate(Jn, z)
    fmt = lambda A: [[mp.nstr(jm.to_mp(x), DIGITS) for x in row] for row in A]
    rec = dict(D=D, n=D - 2, M=M, xl=xl, ks=d["ks"], K=d["K"], N=N, F=float(jm.maxabs(F)), src=os.path.basename(f),
               z=d["z"], J=fmt(J), Jb=fmt(Jb), J1=fmt(J1), seconds=time.time() - t0)
    json.dump(rec, open(name + ".tmp", "w"))
    os.replace(name + ".tmp", name)
    print("D %g: F %.2e  %.0f s" % (D, rec["F"], rec["seconds"]), flush=True)
    return name


def dump(o, files):
    os.makedirs(o["out"], exist_ok=True)
    xl = o.get("xl", XL_E1)
    jobs = [(f, o["out"], xl) for f in files]
    procs = int(o.get("procs", 1))
    if procs <= 1:
        for j in jobs:
            _dump_one(j)
    else:
        with cf.ProcessPoolExecutor(procs, mp_context=__import__("multiprocessing").get_context("spawn")) as ex:
            list(ex.map(_dump_one, jobs))


# ---------------------------------------------------------------- the homotopy

def homotopy(o):
    """Newton homotopy H(y, s) = R F(z(y)) - (1 - s) R F(z0), s: 0 -> 1, followed by pseudo-arclength continuation (Keller's bordered
    tangent and corrector) in x = (y, s). Every accepted point is logged; a sign change of ds along the path is a turning point of
    s, recorded with sigma_min of R J C there and its right singular vector. At s >= 1 the run ends with Newton on F = 0."""
    import join2_band as jb
    import join2_mp as jm
    bits = int(o.get("bits", 420))
    jm.setprec(bits)
    M = int(o.get("M", 5))
    d = json.load(open(o["from"]))
    D = float(o.get("D", d["D"]))
    xl = o.get("xl", "0.7")
    K = int(o.get("K", d["K"]))
    ks = jb.order_ks(D)
    out = o["out"]
    logf = open(out + ".log", "a")

    def log(*a):
        t = " ".join(str(x) for x in a)
        print(t, flush=True)
        logf.write(t + "\n")
        logf.flush()

    Jn = jm.Join(D, M, xl=xl, ks=ks, K=K, a=0)
    n = Jn.n
    L = 3 * M + 1
    R, C = jm.scale_vectors(n, M)
    z3 = np.array([mpfr(x) for x in d["z"]], dtype=object)
    if "resume" in o:
        r = json.load(open(o["resume"]))
        y = np.array([mpfr(x) for x in r["y"]], dtype=object)
        s = mpfr(r["s"])
        tau = np.array([mpfr(x) for x in r["tau"]], dtype=object)
        y0 = np.array([mpfr(x) for x in r["y0"]], dtype=object)
        F0 = np.array([mpfr(x) for x in r["F0s"]], dtype=object)
        h = mpfr(r["h"])
        step0 = r["step"]
    else:
        z0 = jm.start_from_state((z3, d["M"]), M)
        y0 = jm.to_scaled(z0, n, M)
        Fz, _ = Jn.rows(jm.from_scaled(y0, n, M), jac=False)
        F0 = np.array([R[i] * Fz[i] for i in range(L)], dtype=object)
        y, s, tau, h, step0 = y0.copy(), mpfr(0), None, mpfr(o.get("h0", "1e-2")), 0
    log("homotopy D %g M %d xl %s ks %d K %d: |F0s| max %.3e  %s" % (D, M, xl, ks, K, float(jm.maxabs(F0)), time.strftime("%H:%M:%S", time.gmtime())))
    tolc = mpfr(o.get("tolc", "1e-40"))

    def eval_(yv, jac=True):
        z = jm.from_scaled(yv, n, M)
        F, J = Jn.rows(z, jac=jac)
        G = np.array([R[i] * F[i] for i in range(L)], dtype=object)
        if not jac:
            return G, None
        Jy = np.array([[R[i] * J[i, j] * C[j] for j in range(L)] for i in range(L)], dtype=object)
        return G, Jy

    def bordered(Jy, t):
        A = jm.zeros(L + 1, L + 1)
        A[:L, :L] = Jy
        A[:L, L] = F0
        A[L, :] = t
        return A

    def tangent(Jy, tprev):
        A = bordered(Jy, tprev)
        rhs = jm.zeros(L + 1, 1)
        rhs[L, 0] = mpfr(1)
        v = jm.solve_mat(A, rhs)[:, 0]
        return v / gmpy2.sqrt(sum(x * x for x in v))

    G, Jy = eval_(y)
    if tau is None:
        # start: ds > 0, dy = -Jy^-1 F0 ds (the natural direction)
        tprev = jm.zeros(L + 1)
        tprev[L] = mpfr(1)
        tau = tangent(Jy, tprev)
    step, nfail, ds_prev = step0, 0, tau[L]
    t00 = time.time()
    events = []
    best_s = mpfr(0)
    while step < int(o.get("maxsteps", 4000)):
        # predictor
        xp = np.concatenate([y, [s]]) + h * tau
        x = xp.copy()
        ok, its = False, 0
        for it in range(7):
            yv, sv = x[:L], x[L]
            G, Jy = eval_(yv)
            H = G - (1 - sv) * F0
            nH = jm.maxabs(H)
            cons = sum(tau[i] * (x[i] - xp[i]) for i in range(L + 1))
            if nH < tolc and abs(cons) < tolc:
                ok = True
                break
            A = bordered(Jy, tau)
            rhs = jm.zeros(L + 1, 1)
            rhs[:L, 0] = -H
            rhs[L, 0] = -cons
            dx = jm.solve_mat(A, rhs)[:, 0]
            x = x + dx
            its += 1
            if jm.maxabs(dx[:L]) > 10 * (1 + h):
                break
        if not ok:
            h = h / 2
            nfail += 1
            log("  corrector failed (|H| %.2e): h -> %.3e" % (float(nH), float(h)))
            if h < mpfr("1e-12"):
                log("STALLED: h below 1e-12 at s = %s" % mp.nstr(jm.to_mp(s), 15))
                break
            continue
        y, s = x[:L], x[L]
        step += 1
        tnew = tangent(Jy, tau)
        turning = bool(tnew[L] * ds_prev < 0)
        rec = dict(step=step, s=mp.nstr(jm.to_mp(s), 20), arc=float(h), its=its, ds=float(tnew[L]), ymax=float(jm.maxabs(y)),
                   H=float(nH), seconds=time.time() - t00)
        if turning:
            S, Vt, U = jm.svd(Jy)
            rec["sigma_min_Jy"] = mp.nstr(S[L - 1], 8)
            rec["null_vec"] = [mp.nstr(Vt[L - 1, j], 6) for j in range(L)]
            events.append(rec)
            log("  TURNING POINT of s at s = %s: sigma_min(J_y) %s" % (rec["s"], rec["sigma_min_Jy"]))
        log("step %d: s %s  h %.2e  ds %.3e  max|y| %.3e  its %d  |H| %.1e  %.0f s" % (
            step, rec["s"], float(h), float(tnew[L]), rec["ymax"], its, float(nH), rec["seconds"]))
        tau, ds_prev = tnew, tnew[L]
        h = h * (mpfr("1.6") if its <= 3 else (mpfr("0.7") if its >= 5 else 1))
        if h > mpfr(o.get("hmax", "1e6")):
            h = mpfr(o.get("hmax", "1e6"))
        if step % 5 == 0:
            json.dump(dict(y=[mp.nstr(jm.to_mp(v), 100) for v in y], s=mp.nstr(jm.to_mp(s), 100), tau=[mp.nstr(jm.to_mp(v), 100) for v in tau],
                           y0=[mp.nstr(jm.to_mp(v), 100) for v in y0], F0s=[mp.nstr(jm.to_mp(v), 100) for v in F0], h=mp.nstr(jm.to_mp(h), 20),
                           step=step), open(out + "_ckpt.json", "w"))
        if s > 1 or (s > mpfr("0.999") and h > 0):
            # try Newton on F = 0 from here
            z, st, rr = jm.newton(Jn, jm.from_scaled(y, n, M), mpfr(o.get("tol", "1e-70")), it_max=14, log=log)
            F, _ = Jn.rows(z, jac=False)
            if jm.maxabs(F) < mpfr("1e-60"):
                log("CONVERGED: max|F| %.3e after %d Newton steps" % (float(jm.maxabs(F)), st))
                json.dump(dict(D=D, M=M, xl=xl, ks=ks, K=K, bits=bits, z=[mp.nstr(jm.to_mp(v), 80) for v in z], F=float(jm.maxabs(F)), steps=step),
                          open(out + "_solution.json", "w"))
                break
            log("  Newton at s = %s did not converge (max|F| %.3e)" % (mp.nstr(jm.to_mp(s), 12), float(jm.maxabs(F))))
    json.dump(dict(events=events, steps=step), open(out + "_events.json", "w"))
    log("done %s" % time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))


def main():
    o, pos = opts(sys.argv[1:])
    cmd = pos[0] if pos else ""
    if cmd == "dump":
        dump(o, pos[1:])
    elif cmd == "homotopy":
        homotopy(o)
    else:
        sys.exit("usage: see the module docstring")


if __name__ == "__main__":
    main()
