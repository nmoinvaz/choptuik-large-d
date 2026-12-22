"""The two-series join with the horizon band E^1 A_1 against D (#1128): does sigma_min level off as D grows?

The join of join2_mp.py with a = 0 and ks = 3.4 N (N = n/2), so the horizon series carries every order >= N, as hp's does.
Each point (D, M, x_l) is a Newton solve by continuation from the solution at a neighbouring point, then the Jacobian's
spectrum in three scalings, the band's size and the left vector of sigma_min, then Newton from two perturbed starts.

  python3 join2_band.py sweep --M=3 --Ds=300,200,120 [--xl=0.7] [--start=STATE.npz | --from=PREV.json] --out=PREFIX
  python3 join2_band.py pilot --Ds=250,300,519 --state_dir=~/states        # band size at the stored states' low harmonics
  python3 join2_band.py xscan --xls=0.5,0.7071067811865476 PREFIX_D200_M3_xl0.7.json --out=X.json   # J at z* with x_l moved
  python3 join2_band.py table PREFIX*.json --csv=join2_band.csv            # the sweep's CSV (solves and moved-x_l rows)
  python3 join2_band.py fit --csv=join2_band.csv [--M=3] [--mutate=sign]   # exponential and power fits of sigma_min against D
  python3 join2_band.py osc --csv=join2_band_fine.csv --with=join2_band.csv   # sigma_min n^3/E over single periods in D (a table of the fine scan)
  python3 join2_band.py --selftest [--start=STATE.npz] [--mutate=rowscale|bandcut|nullcount|left|urows|sign|phase|drift]   # exit 0; each mutation exits 1

Scalings of J (rows F_i, columns z_j), the same rule at every D:
  hp     : hp's scale_s: unknowns sqrt(n) p1, n (c0 - 1), sqrt(n) m_h, Delta; rows sqrt(n) (p, m), n c, 1 (join2_mp.scale_vectors)
  raw    : J as formed (unknowns p1, c0, m_h, Delta; rows p, m, c, phase)
  equil  : hp's scaling, then every column and every row divided by its 2-norm, three passes (no D enters but through J)
The band is the horizon series' orders >= N summed at t_l (a = 0, where A0 is the polynomial of degree < N), with its tangents.
"""
import csv
import json
import math
import os
import sys
import time

import gmpy2
import mpmath as mp
import numpy as np
from gmpy2 import mpfr

import join2_mp as jm

STORE = {}
_orig_horizon = jm.horizon


def _horizon_keep(*a, **k):
    r = _orig_horizon(*a, **k)
    STORE["H"] = r
    return r


jm.horizon = _horizon_keep

STATE300 = os.path.expanduser("~/states/release_ls_h31_D300.0000.npz")


def sum_range(S, x, lo, hi):
    """sum_{k=lo}^{hi} S_k x^k as a pair (value (M,), tangent (M, nt))"""
    pw = np.empty(hi + 1, dtype=object)
    pw[0] = mpfr(1)
    for k in range(1, hi + 1):
        pw[k] = pw[k - 1] * x
    return (np.einsum("j,jm->m", pw[lo:hi + 1], S.v[lo:hi + 1]), np.einsum("j,jmt->mt", pw[lo:hi + 1], S.t[lo:hi + 1]))


def order_ks(D, fac=3.4):
    return int(math.ceil(fac * (D - 2) / 2))


def band_rows(Jn, z, cut=None):
    """F, J, and the band: the horizon series' orders >= N (N = n/2, rounded up) summed at t_l, in the rows p, m, c, with its
    tangent columns (m_h's M and Delta's, already times dw/dD). Needs Jn.rows(z) just run. Returns dict"""
    M = Jn.M
    N = int(math.ceil(float(Jn.n) / 2)) if cut is None else cut
    U, V, c = STORE["H"]
    tl, xl = Jn.tl, Jn.xl
    Ub, Vb, cb = (sum_range(S, tl, N, Jn.ks) for S in (U, V, c))
    # first term: order N only
    U1, V1, c1 = (sum_range(S, tl, N, N) for S in (U, V, c))
    pb = jm.pscl(jm.padd(Ub, jm.pscl(Vb, xl)), mpfr(1) / 2)
    mb = jm.pscl(jm.psub(Ub, jm.pscl(Vb, xl)), mpfr(1) / 2)
    p1 = jm.pscl(jm.padd(U1, jm.pscl(V1, xl)), mpfr(1) / 2)
    m1 = jm.pscl(jm.psub(U1, jm.pscl(V1, xl)), mpfr(1) / 2)
    om_v = Jn.tp / Jn.z_last[3 * M]
    dwdD = -om_v / Jn.z_last[3 * M]
    out = dict(N=N, blocks=[pb, mb, cb], first=[p1, m1, c1], dwdD=dwdD)
    return out


def jac_cols(blocks, M, dwdD, sel="band"):
    """the band's (3M, 2M?) contribution to J: a (3M + 1, 3M + 1) matrix with the horizon columns (m_h block 2M:3M, Delta 3M)"""
    L = 3 * M + 1
    Jb = jm.zeros(L, L)
    for blk, h in enumerate(blocks):
        r0 = blk * M
        Jb[r0:r0 + M, 2 * M:3 * M] = h[1][:, 0:M]
        Jb[r0:r0 + M, 3 * M] = h[1][:, M] * dwdD
    return Jb


def evaluate(Jn, z, cut=None):
    """F, J, J without the band (A0 alone), the band's value vector and Jacobian"""
    M = Jn.M
    Jn.z_last = z
    F, J = Jn.rows(z)
    bd = band_rows(Jn, z, cut)
    Jb = jac_cols(bd["blocks"], M, bd["dwdD"])
    J1 = jac_cols(bd["first"], M, bd["dwdD"])
    bval = np.concatenate([bd["blocks"][0][0], bd["blocks"][1][0], bd["blocks"][2][0]])
    b1val = np.concatenate([bd["first"][0][0], bd["first"][1][0], bd["first"][2][0]])
    return F, J, Jb, J1, bval, b1val, bd["N"]


def scaled(J, n, M, how):
    L = 3 * M + 1
    R, C = jm.scale_vectors(n, M)
    if how == "raw":
        return J
    Js = np.array([[R[i] * J[i, j] * C[j] for j in range(L)] for i in range(L)], dtype=object)
    if how == "hp":
        return Js
    for _ in range(3):
        for j in range(L):
            nr = gmpy2.sqrt(sum(Js[i, j] ** 2 for i in range(L)))
            if nr != 0:
                Js[:, j] = Js[:, j] / nr
        for i in range(L):
            nr = gmpy2.sqrt(sum(Js[i, j] ** 2 for j in range(L)))
            if nr != 0:
                Js[i, :] = Js[i, :] / nr
    return Js


def fro(A, rows=None, cols=None):
    r = range(A.shape[0]) if rows is None else rows
    c = range(A.shape[1]) if cols is None else cols
    return float(gmpy2.sqrt(sum(A[i, j] ** 2 for i in r for j in c)))


def count_small(S, thr, mut=""):
    """number of singular values below thr (the mutation counts those above)"""
    return sum(1 for x in S if (x > thr if mut == "nullcount" else x < thr))


def left_share(u, M, mut=""):
    """squared norm of the p + m combination (u_p + u_m)/sqrt(2) of a left vector u (the mutation takes p - m)"""
    sg = -1 if mut == "left" else 1
    return float(sum((u[i] + sg * u[M + i]) ** 2 for i in range(M)) / 2)


def urows_T(M, E, mut="", num=mpfr):
    """the row map (p, m, c, phase) -> (U/E, W, c, phase) with U = (p + m)/sqrt 2, W = (p - m)/sqrt 2 (the mutation leaves U alone)"""
    L = 3 * M + 1
    T = np.full((L, L), num(0), dtype=object)
    r2 = num(2) ** 0.5
    e = num(1) if mut == "urows" else E
    for i in range(M):
        T[i, i], T[i, M + i] = 1 / r2 / e, 1 / r2 / e
        T[M + i, i], T[M + i, M + i] = 1 / r2, -1 / r2
    for i in range(2 * M, L):
        T[i, i] = num(1)
    return T


def analyse(Jn, z, mut=""):
    """the spectrum, left vector and band size at z"""
    M, n = Jn.M, Jn.n
    L = 3 * M + 1
    F, J, Jb, J1, bval, b1val, N = evaluate(Jn, z, cut=(Jn.ks + 1 if mut == "bandcut" else None))
    res = dict(F=float(jm.maxabs(F)), tails=[float(max(Jn.last["tail"])), float(max(Jn.last["tailc"]))], N=N)
    spec = {}
    for how in ("hp", "raw", "equil"):
        Js = scaled(J, n, M, how)
        S, Vt, U = jm.svd(Js)
        spec[how] = [mp.nstr(x, 12) for x in S]
        if how == "hp":
            Shp, Vthp, Uhp = S, Vt, U
    # the p + m rows (the combination U) divided by E(x_l), the band's own size, on hp's scaling: the rows that carry the band
    zl = Jn.xl ** 2
    lnE = (Jn.n / 2) * gmpy2.log((1 - zl) / zl)
    Js = scaled(J, n, M, "hp")
    Tm = urows_T(M, gmpy2.exp(lnE), mut)
    Ju = np.dot(Tm, Js)
    Su, _, _ = jm.svd(Ju)
    spec["Uresc"] = [mp.nstr(x, 12) for x in Su]
    res["sigma"] = spec
    # small ones: below 0.1 of sigma_max (hp scaling); mutation nullcount counts above instead
    smax = Shp[0]
    thr = 0.1 * smax
    nsmall = count_small(Shp, thr, mut)
    res["nsmall"] = nsmall
    # left vector of sigma_min: share in the p and m rows, and the p + m combination's share
    u = [Uhp[i, L - 1] for i in range(L)]
    sp = float(sum(u[i] ** 2 for i in range(M)))
    sm = float(sum(u[M + i] ** 2 for i in range(M)))
    sc = float(sum(u[2 * M + i] ** 2 for i in range(M)))
    sU = left_share(u, M, mut)
    res["left"] = dict(p=sp, m=sm, c=sc, phase=float(u[3 * M] ** 2), pm_sum=sp + sm, U_combination=sU)
    # right vector: Delta share and block shares
    v = [Vthp[L - 1, j] for j in range(L)]
    res["right"] = dict(p1=float(sum(v[i] ** 2 for i in range(M))), c0=float(sum(v[M + i] ** 2 for i in range(M))),
                        m_h=float(sum(v[2 * M + i] ** 2 for i in range(M))), Delta=float(v[3 * M] ** 2))
    # the band: value at z (A0 meets the centre at a solution, so the band is the whole mismatch), its derivative
    # columns in the hp-scaled rows and columns, and the same for its first term (order N)
    R, C = jm.scale_vectors(n, M)
    nb = dict()
    nb["value_rows_p"] = float(max(abs(b) for b in bval[:M]))
    nb["value_rows_m"] = float(max(abs(b) for b in bval[M:2 * M]))
    nb["value_rows_c"] = float(max(abs(b) for b in bval[2 * M:3 * M]))
    nb["first_value"] = float(max(abs(b) for b in b1val))
    Jbs = np.array([[R[i] * Jb[i, j] * C[j] for j in range(L)] for i in range(L)], dtype=object)
    J1s = np.array([[R[i] * J1[i, j] * C[j] for j in range(L)] for i in range(L)], dtype=object)
    nb["dDelta_scaled"] = fro(Jbs, cols=[3 * M])
    nb["dmh_scaled"] = fro(Jbs, cols=range(2 * M, 3 * M))
    nb["dDelta_first"] = fro(J1s, cols=[3 * M])
    nb["dmh_first"] = fro(J1s, cols=range(2 * M, 3 * M))
    nb["dDelta_pm_rows"] = fro(Jbs, rows=range(2 * M), cols=[3 * M])
    nb["dDelta_raw"] = fro(Jb, cols=[3 * M])
    # E at x_l, the fast factor ((1 - z)/z)^(n/2): its log
    zl = Jn.xl ** 2
    nb["lnE_xl"] = float((Jn.n / 2) * gmpy2.log((1 - zl) / zl))
    res["band"] = nb
    # J without the band: its weakest singular values (A0 alone, orders < N of the a = 0 series)
    Jlow = J - Jb
    S0, _, _ = jm.svd(scaled(Jlow, n, M, "hp"))
    res["sigma_A0"] = [mp.nstr(x, 12) for x in S0]
    # weak directions seen by the band: the M x M matrix  Ul^T Jb_s Vr over the M weakest singular directions of J_low
    return res


def to_float_list(xs):
    return [float(mp.mpf(x)) for x in xs]


def perturbed(Jn, ystar, eps, tol, log):
    M, n = Jn.M, Jn.n
    rng = np.random.RandomState(1128)
    u = np.array([mpfr(float(x)) for x in rng.uniform(-1, 1, 3 * M + 1)], dtype=object)
    zp = jm.from_scaled(ystar + mpfr(eps) * u, n, M)
    start = jm.maxabs(jm.to_scaled(zp, n, M) - ystar)
    zq, st, rr = jm.newton(Jn, zp, tol, it_max=16, log=log)
    dist = jm.maxabs(jm.to_scaled(zq, n, M) - ystar)
    Fq, _ = Jn.rows(zq, jac=False)
    return dict(eps=eps, start_dist=float(start), dist=float(dist), steps=st, F=float(jm.maxabs(Fq)),
                returned=bool(dist < mpfr("1e-50")))


def point(D, M, xl, y0, Dl0, bits, tol, log, pert="1e-3,1e-6", fac=3.4, ks=None, K=300, mut="", lm=0):
    """solve at (D, M, xl) from the scaled start y0 (3M + 1) and Delta Dl0; returns (record, y, Delta)"""
    t0 = time.time()
    ks = order_ks(D, fac) if ks is None else ks
    Jn = jm.Join(D, M, xl=str(xl), ks=ks, K=K, a=0)
    n = Jn.n
    z0 = jm.from_scaled(y0, n, M)
    z0[3 * M] = Dl0
    log("point D %g M %d xl %s ks %d K %d bits %d  %s" % (D, M, xl, ks, K, jm.BITS, time.strftime("%H:%M:%S", time.gmtime())))
    F0, _ = Jn.rows(z0, jac=False)
    log("  start max|F| %.3e" % jm.maxabs(F0))
    if lm:
        z, steps, rec = jm.newton_lm(Jn, z0, tol, it_max=lm, mu0=mpfr("1e-5"), log=log)
        Fm, _ = Jn.rows(z, jac=False)
        if jm.maxabs(Fm) < mpfr("1e-9"):
            z, st2, rec2 = jm.newton(Jn, z, tol, it_max=24, log=log)
            steps, rec = steps + st2, rec + rec2
    else:
        z, steps, rec = jm.newton(Jn, z0, tol, it_max=24, log=log)
    F, _ = Jn.rows(z, jac=False)
    conv = bool(jm.maxabs(F) < mpfr("1e-60"))
    log("  solution: max|F| %.3e after %d steps (converged %s), tails %.1e %.1e" % (
        jm.maxabs(F), steps, conv, max(Jn.last["tail"]), max(Jn.last["tailc"])))
    out = dict(D=D, M=M, xl=str(xl), ks=ks, K=K, bits=jm.BITS, steps=steps, converged=conv, newton=rec,
               Delta_M=mp.nstr(jm.to_mp(z[3 * M]), 50), z=[mp.nstr(jm.to_mp(x), 80) for x in z])
    if conv:
        out.update(analyse(Jn, z, mut))
        ystar = jm.to_scaled(z, n, M)
        out["perturbed"] = {}
        for eps in [e for e in pert.split(",") if e]:
            pr = perturbed(Jn, ystar, eps, tol, log)
            out["perturbed"][eps] = pr
            log("  perturbed %s: start %.3e away, ends %.3e from its solution after %d steps (returned %s)" % (
                eps, pr["start_dist"], pr["dist"], pr["steps"], pr["returned"]))
        s = out["sigma"]["hp"]
        log("  sigma_min (hp) %s, raw %s, equil %s; small count %d; left p+m share %.4f; band dDelta %.3e" % (
            s[-1], out["sigma"]["raw"][-1], out["sigma"]["equil"][-1], out["nsmall"], out["left"]["pm_sum"],
            out["band"]["dDelta_scaled"]))
    try:
        Dref, row = jm.ladder_delta(D)
        out["Delta_ladder"] = mp.nstr(jm.to_mp(Dref), 40)
        out["dDelta_ladder"] = float(z[3 * M] - Dref)
    except KeyError:
        out["Delta_ladder"] = ""
        out["dDelta_ladder"] = ""
    out["seconds"] = time.time() - t0
    return out, jm.to_scaled(z, n, M), z[3 * M]


def go(D_from, D, M, xl, y, Dl, bits, tol, log, depth=0, **kw):
    """point at D, by bisection in ln D from D_from when Newton does not converge"""
    rec, y1, Dl1 = point(D, M, xl, y, Dl, bits, tol, log, **kw)
    if rec["converged"] or depth >= 3:
        return [rec], y1 if rec["converged"] else y, Dl1 if rec["converged"] else Dl
    Dm = math.exp((math.log(D_from) + math.log(D)) / 2)
    Dm = round(Dm, 3)
    log("  not converged: intermediate D %g" % Dm)
    r1, y2, Dl2 = go(D_from, Dm, M, xl, y, Dl, bits, tol, log, depth + 1, **kw)
    if not r1[-1]["converged"]:
        return r1, y, Dl
    r2, y3, Dl3 = go(Dm, D, M, xl, y2, Dl2, bits, tol, log, depth + 1, **kw)
    return r1 + r2, y3, Dl3


def opts(argv):
    o, pos = {}, []
    for a in argv:
        if a.startswith("--"):
            k, eq, v = a[2:].partition("=")
            o[k] = v if eq else "1"
        else:
            pos.append(a)
    return o, pos


def sweep(o):
    M = int(o.get("M", 3))
    Ds = [float(x) for x in o["Ds"].split(",")]
    xl = o.get("xl", "0.7")
    bits = int(o.get("bits", 420))
    jm.setprec(bits)
    tol = mpfr(o.get("tol", "1e-70"))
    out = o["out"]
    logf = open(out + ".log", "a")

    def log(*a):
        t = " ".join(str(x) for x in a)
        print(t, flush=True)
        logf.write(t + "\n")
        logf.flush()

    pert = o.get("pert", "1e-3,1e-6")
    fac = float(o.get("fac", 3.4))
    if "from" in o:
        d = json.load(open(o["from"]))
        D_from = d["D"]
        M0 = d["M"]
        z = np.array([mpfr(x) for x in d["z"]], dtype=object)
        if M0 != M:
            y = jm.start_from_state((z, M0), M)
            Dl = y[3 * M]
            n = mpfr(D_from) - 2
            y = jm.to_scaled(y, n, M)
        else:
            n = mpfr(D_from) - 2
            y = jm.to_scaled(z, n, M)
            Dl = z[3 * M]
    else:
        mt, zs, full = jm.load_state(o.get("start", STATE300))
        D_from = float(o.get("startD", 300))
        z0 = jm.start_from_state((zs, int(mt["M"])), M)
        Dl = z0[3 * M]
        y = jm.to_scaled(z0, mpfr(D_from) - 2, M)
    ks_override = int(o["ks"]) if "ks" in o else None
    for D in Ds:
        recs, y, Dl = go(D_from, D, M, xl, y, Dl, bits, tol, log, depth=3 if "nobisect" in o else 0, pert=pert, fac=fac, ks=ks_override, K=int(o.get("K", 300)),
                         mut=o.get("mutate", ""), lm=int(o.get("lm", 0)))
        for r in recs:
            json.dump(r, open("%s_D%g_M%d_xl%s.json" % (out, r["D"], M, xl), "w"), indent=1)
        if not recs[-1]["converged"]:
            log("stopped at D %g: not converged" % D)
            break
        D_from = D
    log("done %s" % time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))


def xscan(o, files):
    """spectra of J at each file's solution z* with the join moved to other x_l (z* joins at every x_l where both series
    converge, so no solve: max |F| there is the check), at the file's ks and K; writes o['out'] as a json list"""
    jm.setprec(int(o.get("bits", 420)))
    xls = [x for x in o["xls"].split(",") if x]
    outs = []
    for f in files:
        d = json.load(open(f))
        M, D = d["M"], d["D"]
        z = np.array([mpfr(x) for x in d["z"]], dtype=object)
        for xl in xls:
            t0 = time.time()
            Jn = jm.Join(D, M, xl=xl, ks=int(o.get("ks", d["ks"])), K=int(o.get("K", d["K"])), a=0)
            r = analyse(Jn, z, o.get("mutate", ""))
            r.update(D=D, M=M, xl=xl, ks=Jn.ks, K=Jn.K, seconds=time.time() - t0)
            print("D %g M %d xl %s: F %.2e sigma_min %s (hp) %s (raw) %s (equil), small %d, lnE %.2f, tails %.1e %.1e, band dDelta %.3e" % (
                D, M, xl, r["F"], r["sigma"]["hp"][-1], r["sigma"]["raw"][-1], r["sigma"]["equil"][-1], r["nsmall"],
                r["band"]["lnE_xl"], r["tails"][0], r["tails"][1], r["band"]["dDelta_scaled"]), flush=True)
            outs.append(r)
    if "out" in o:
        json.dump(outs, open(o["out"], "w"), indent=1)


def pilot(o):
    """band size at the start from a stored state's low harmonics (no solve), M = 3"""
    jm.setprec(int(o.get("bits", 420)))
    M = int(o.get("M", 3))
    Ds = [float(x) for x in o["Ds"].split(",")]
    sd = os.path.expanduser(o.get("state_dir", "~/states"))
    names = {250: "release_ls_h31_D250.0000.npz", 300: "release_ls_h31_D300.0000.npz", 519: "release_ls_h23_D519.0000.npz",
             1000: "release_ls_h31_D1000.0000.npz", 2000: "release_ls_h25_D2000.0000.npz"}
    rows = []
    for D in Ds:
        mt, zs, full = jm.load_state(os.path.join(sd, names[int(D)]))
        z0 = jm.start_from_state((zs, int(mt["M"])), M)
        ks = order_ks(D)
        t0 = time.time()
        Jn = jm.Join(D, M, xl="0.7", ks=ks, K=300, a=0)
        F, J, Jb, J1, bval, b1val, N = evaluate(Jn, z0)
        n = Jn.n
        R, C = jm.scale_vectors(n, M)
        L = 3 * M + 1
        Jbs = np.array([[R[i] * Jb[i, j] * C[j] for j in range(L)] for i in range(L)], dtype=object)
        J1s = np.array([[R[i] * J1[i, j] * C[j] for j in range(L)] for i in range(L)], dtype=object)
        r = dict(D=D, N=N, ks=ks, F=float(jm.maxabs(F)), lnE=float((n / 2) * gmpy2.log((1 - Jn.xl ** 2) / Jn.xl ** 2)),
                 dDelta_band=fro(Jbs, cols=[3 * M]), dmh_band=fro(Jbs, cols=range(2 * M, 3 * M)),
                 dDelta_first=fro(J1s, cols=[3 * M]), dmh_first=fro(J1s, cols=range(2 * M, 3 * M)),
                 band_value=float(max(abs(b) for b in bval)), tail=float(max(Jn.last["tail"])), seconds=time.time() - t0)
        print(json.dumps(r), flush=True)
        rows.append(r)
    if "out" in o:
        json.dump(rows, open(o["out"], "w"), indent=1)


def table(o, files):
    """one row per converged solve (kind solve), per moved-x_l evaluation at a stored solution (kind moved) and per evaluation
    at a point that is not a solution (kind unconverged, max |F| above 1e-20); of two evaluations of one point the later is kept"""
    recs = []
    for f in files:
        d = json.load(open(f))
        if isinstance(d, list):
            for r in d:
                r["kind"] = "moved" if r["F"] < 1e-20 else "unconverged"
                recs.append(r)
        elif d.get("converged"):
            d["kind"] = "solve"
            recs.append(d)
    recs = list({(d["kind"], d["M"], str(d["xl"]), d["D"]): d for d in recs}.values())
    recs.sort(key=lambda d: (d["M"], d["kind"], str(d["xl"]), d["D"]))
    cols = ["kind", "D", "n", "M", "xl", "ks", "K", "bits", "steps", "F", "Delta_M", "sigma_min_hp", "sigma_2_hp", "sigma_3_hp",
            "sigma_4_hp", "sigma_min_raw", "sigma_min_equil", "sigma_min_Uresc", "sigma_min_n3_over_E", "n_small", "sigma_A0_min", "ret_1e-3", "ret_1e-6", "steps_1e-3",
            "steps_1e-6", "left_pm_share", "left_U_share", "right_Delta_share", "lnE_xl", "band_dDelta_hp", "band_dmh_hp",
            "band_first_dDelta_hp", "band_value_max", "tail_horizon", "tail_centre", "Delta_M_minus_ladder"]
    w = csv.writer(open(o["csv"], "w"), lineterminator="\n")
    w.writerow(cols)
    for d in recs:
        s = d["sigma"]["hp"]
        L = len(s)
        p = d.get("perturbed", {})
        w.writerow([d["kind"], d["D"], d["D"] - 2, d["M"], str(d["xl"])[:8], d["ks"], d["K"], d.get("bits", 420), d.get("steps", ""),
                    "%.3e" % d["F"], d.get("Delta_M", "")[:30], s[-1], s[-2], s[-3], s[-4] if L > 3 else "", d["sigma"]["raw"][-1],
                    d["sigma"]["equil"][-1], d["sigma"].get("Uresc", [""])[-1],
                    "%.3f" % (float(mp.mpf(s[-1])) * (d["D"] - 2) ** 3 / math.exp(d["band"]["lnE_xl"])), d["nsmall"], d["sigma_A0"][-1], p.get("1e-3", {}).get("returned", ""),
                    p.get("1e-6", {}).get("returned", ""), p.get("1e-3", {}).get("steps", ""), p.get("1e-6", {}).get("steps", ""),
                    "%.4f" % d["left"]["pm_sum"], "%.4f" % d["left"]["U_combination"], "%.3e" % d["right"]["Delta"],
                    "%.3f" % d["band"]["lnE_xl"], "%.3e" % d["band"]["dDelta_scaled"], "%.3e" % d["band"]["dmh_scaled"],
                    "%.3e" % d["band"]["dDelta_first"], "%.3e" % d["band"]["value_rows_p"], "%.1e" % d["tails"][0],
                    "%.1e" % d["tails"][1],
                    ("%.4e" % d["dDelta_ladder"]) if d.get("dDelta_ladder", "") != "" else ""])
    print("wrote %s: %d rows" % (o["csv"], len(recs)))


def fit_laws(D, y):
    """ln sigma = a - r D (exp) and = a - p ln n (pow) over all points and over every window of >= 4 points whose largest D is at least 3 times its smallest: the rate, the spread
    over windows and the rms of the residual (all points)"""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
    import la
    res = {}
    n = D - 2
    for law, xs in (("exp", D), ("pow", np.log(n))):
        bs = []
        for i, j in windows(len(D)):
            if D[j - 1] < 3 * D[i]:
                continue
            c = la.polyfit(xs[i:j], y[i:j], 1)
            bs.append((float(-c[0]), D[i], D[j - 1]))
        c = la.polyfit(xs, y, 1)
        rms = float(np.sqrt(np.mean((y - (c[0] * xs + c[1])) ** 2)))
        res[law] = dict(all=float(-c[0]), lo=min(b[0] for b in bs), hi=max(b[0] for b in bs), windows=len(bs), rms_ln=rms)
    return res


def osc_fit(n, y, mut=""):
    """ln y = a + b/n + two harmonics of the phase pi n - k ln n, least squares, k on a grid of 0.05 in 0..16: (k, rms of the
    residual, rms at k = 0). The mutation takes + k ln n."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
    import la

    def rms(k):
        p = math.pi * n + (k if mut == "phase" else -k) * np.log(n)
        A = np.column_stack([np.ones(len(n)), 1 / n, np.cos(p), np.sin(p), np.cos(2 * p), np.sin(2 * p)])
        c = np.asarray(la.lstsq(A, y)[0], float)
        return float(np.sqrt(np.mean((A @ c - y) ** 2)))

    ks = np.arange(1, 321) * 0.05
    rs = [rms(k) for k in ks]
    i = int(np.argmin(rs))
    return float(ks[i]), rs[i], rms(0.0)


def least_of_period(n, y, k=6.2):
    """the least and largest value of exp of the fit ln y = a + two harmonics of the phase pi n - k ln n (k = 6.2 fits D 50 to 108
    together), over the period that starts at n[0]; sin(2 pi n) = 0 on a grid of half-integers, so k = 0 is singular there"""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
    import la
    H = lambda m: np.column_stack([np.ones(len(m)), *(f(j * (math.pi * m - k * np.log(m))) for j in (1, 2) for f in (np.cos, np.sin))])
    f = np.exp(H(np.linspace(n[0], n[0] + 2, 2001)) @ np.asarray(la.lstsq(H(n), y)[0], float))
    return float(f.min()), float(f.max())


def drift_fit(n, y, mut=""):
    """ln y = a + b ln n + two harmonics of the phase pi n - k ln n, k on osc_fit's grid: (b, k, rms). The mutation returns -b."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
    import la
    best = None
    for k in np.arange(1, 321) * 0.05:
        p = math.pi * n - k * np.log(n)
        A = np.column_stack([np.ones(len(n)), np.log(n), np.cos(p), np.sin(p), np.cos(2 * p), np.sin(2 * p)])
        c = np.asarray(la.lstsq(A, y)[0], float)
        s = float(np.sqrt(np.mean((A @ c - y) ** 2)))
        if best is None or s < best[2]:
            best = (-float(c[1]) if mut == "drift" else float(c[1]), float(k), s)
    return best


def osc(o):
    """for each run of D closer than 10 % together: the least and largest sigma_min n^3/E, the spread of the product of the two
    smallest singular values, osc_fit where there are 12 points or more, and least_of_period where there are 5 or more. Over all
    the points: drift_fit. --with adds the M = 3 rows of another table at the same x_l."""
    src = [r for f in (o["csv"], o.get("with")) if f for r in csv.DictReader(open(f))]
    src = [r for r in src if r["M"] == "3" and r["kind"] != "unconverged" and abs(float(r["xl"]) - math.sqrt(0.5)) < 1e-5]
    rows = sorted((float(r["n"]), float(r["sigma_min_hp"]), float(r["sigma_2_hp"]), float(r["lnE_xl"])) for r in src)
    groups = [[rows[0]]]
    for r in rows[1:]:
        groups[-1].append(r) if r[0] < 1.1 * groups[-1][-1][0] else groups.append([r])
    for g in groups:
        n, s1, s2, lnE = (np.array(c) for c in zip(*g))
        q, pr = s1 * n ** 3 / np.exp(lnE), s1 * s2 * n ** 6 / np.exp(2 * lnE)
        line = "D %g..%g (%d D): sigma_min n^3/E %.3f to %.3f; sigma_min sigma_2 n^6/E^2 %.3f to %.3f" % (
            n[0] + 2, n[-1] + 2, len(n), q.min(), q.max(), pr.min(), pr.max())
        if len(n) >= 12:
            line += "; phase pi n - k ln n: k %.2f, rms of ln %.4f (k = 0: %.4f; no oscillation: %.4f)" % (
                *osc_fit(n, np.log(q)), float(np.std(np.log(q))))
        if len(n) >= 5:
            line += "; least and largest of the fitted period %.3f, %.3f" % least_of_period(n, np.log(q))
        print(line)
    n = np.array([r[0] for r in rows])
    q = np.array([r[1] * r[0] ** 3 / math.exp(r[3]) for r in rows])
    print("all %d D: least %.3f at D %g; sigma_min n^3/E ~ n^b, b %+.3f (k %.2f, rms of ln %.4f)" % (
        len(n), q.min(), n[q.argmin()] + 2, *drift_fit(n, np.log(q))))


def windows(n, lo=4):
    """every run of consecutive indices of length >= lo in range(n)"""
    return [(i, j) for i in range(n) for j in range(i + lo, n + 1)]


def fit(o):
    """sigma_min (hp) against D from the CSV: ln sigma = a - r D (exponential) and ln sigma = a - p ln n (power), over every
    window of at least 4 consecutive D spanning a factor 3 or more. The spread is over windows (fit choices), not a confidence interval."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
    import la
    rows = list(csv.DictReader(open(o["csv"])))
    sets = {}
    for r in rows:
        if r["M"] != o.get("M", "3"):
            continue
        key = (r["kind"], "%.3f" % float(r["xl"]) if r["kind"] == "solve" else "E=1")
        if r["kind"] == "moved" and abs(float(r["xl"]) - 0.7071) > 1e-3:
            continue
        sets.setdefault(key, []).append(r)
    out = {}
    for key, rs in sorted(sets.items()):
        rs.sort(key=lambda r: float(r["D"]))
        if len(rs) < 4:
            continue
        D = np.array([float(r["D"]) for r in rs])
        n = D - 2
        for qname, qcol, divE in (("sigma_min", "sigma_min_hp", False), ("sigma_min/E", "sigma_min_hp", True),
                                  ("sigma_min equil", "sigma_min_equil", False), ("sigma_min raw", "sigma_min_raw", False)):
            y = np.array([math.log(float(r[qcol])) - (float(r["lnE_xl"]) if divE else 0.0) for r in rs])
            if o.get("mutate") == "sign":
                y = -y
            res = fit_laws(D, y)
            out["%s | %s %s" % (key[0], key[1], qname)] = dict(D=list(D), **res)
            print("%-10s %-6s %-16s D %g..%g (%d pts): exp rate/D all %.4f (windows %.4f..%.4f);  power p all %.2f (windows %.2f..%.2f); rms of ln sigma about the fit: exp %.3f, power %.3f" % (
                key[0], key[1], qname, D[0], D[-1], len(D), res["exp"]["all"], res["exp"]["lo"], res["exp"]["hi"], res["pow"]["all"],
                res["pow"]["lo"], res["pow"]["hi"], res["exp"]["rms_ln"], res["pow"]["rms_ln"]))
    if "out" in o:
        json.dump(out, open(o["out"], "w"), indent=1)


def main():
    o, pos = opts(sys.argv[1:])
    if "selftest" in o:
        sys.exit(selftest(o.get("mutate", ""), o.get("start", STATE300)))
    cmd = pos[0] if pos else ""
    if cmd == "sweep":
        sweep(o)
    elif cmd == "fit":
        fit(o)
    elif cmd == "osc":
        osc(o)
    elif cmd == "xscan":
        xscan(o, pos[1:])
    elif cmd == "pilot":
        pilot(o)
    elif cmd == "table":
        table(o, pos[1:])
    else:
        sys.exit("usage: see the module docstring")


def selftest(mut, state):
    """checks on the machinery with a known answer, at M 3, D 60, 126 digits, no solve: (1) the band split: the orders below N
    and from N add to the full horizon sum, in value and tangent; (2) J's columns of the band against a central difference of
    the band sum; (3) the rows' scaling: J_hp = R J C with R, C of scale_vectors, against the rows' scaled by hand;
    (4) the null count of a matrix with a planted spectrum (4 singular values at 1e-9, 7 at 1); (5) the left vector of a planted
    matrix whose weakest direction lies in the p + m rows (U = p + m) has share 1 there; (6) to (8) the rescaled U rows, the power
    law's fit and the oscillation's fit on planted data."""
    jm.setprec(420)
    M, D = 3, 60.0
    ok = True
    Jn = jm.Join(D, M, xl="0.7", ks=order_ks(D), K=200, a=0)
    mt, zs, full = jm.load_state(state)
    z0 = jm.start_from_state((zs, int(mt["M"])), M)
    F, J, Jb, J1, bval, b1val, N = evaluate(Jn, z0, cut=(Jn.ks + 1 if mut == "bandcut" else None))
    U, V, c = STORE["H"]
    Uf = jm.sum_series(U, Jn.tl, Jn.ks)
    Ul = jm.sum_series(U, Jn.tl, N - 1)
    Ub = sum_range(U, Jn.tl, N, Jn.ks)
    d = max(abs(Uf[0][i] - Ul[0][i] - Ub[0][i]) for i in range(M))
    dt = max(abs(Uf[1][i, j] - Ul[1][i, j] - Ub[1][i, j]) for i in range(M) for j in range(M + 1))
    r1 = max(d, dt)
    nb = float(max(abs(b) for b in bval))
    print("1 split: low + band - full: %.2e (value), %.2e (tangent); band size %.3e" % (d, dt, nb))
    ok &= bool(r1 < mpfr("1e-100")) and nb > 1e-30
    # 2 the band's Delta column against a central difference of the band's value (rows p, m, c)
    h = mpfr("1e-30")
    zp, zm = z0.copy(), z0.copy()
    zp[3 * M] += h
    zm[3 * M] -= h
    bs = []
    for zz in (zp, zm):
        Jn.z_last = zz
        Jn.rows(zz, jac=False)
        bd = band_rows(Jn, zz, cut=N)
        bs.append(np.concatenate([bd["blocks"][k][0] for k in range(3)]))
    fd = (bs[0] - bs[1]) / (2 * h)
    an = np.array([Jb[i, 3 * M] for i in range(3 * M)], dtype=object)
    e2 = max(abs(fd[i] - an[i]) for i in range(3 * M)) / max(abs(an[i]) for i in range(3 * M))
    print("2 band's Delta column against a central difference: relative %.2e" % e2)
    ok &= bool(e2 < mpfr("1e-20"))
    # 3 the scaling by hand
    n = Jn.n
    Js = scaled(J, n, M, "hp")
    sn = gmpy2.sqrt(n)
    f = [sn] * (2 * M) + [n] * M + [mpfr(1)]
    g = [1 / sn] * M + [1 / n] * M + [1 / sn] * M + [mpfr(1)]
    if mut == "rowscale":
        f[0] = f[0] * 2
    e3 = max(abs(Js[i, j] - f[i] * J[i, j] * g[j]) for i in range(3 * M + 1) for j in range(3 * M + 1))
    print("3 hp scaling against the formula by hand: %.2e" % e3)
    ok &= bool(e3 < mpfr("1e-100"))
    # 4 and 5: a planted matrix, through the same analyse() path would need a Join; use the same formulas on a planted SVD
    rng = np.random.RandomState(5)
    L = 3 * M + 1
    Q1, _ = np.linalg.qr(rng.randn(L, L))
    Q2, _ = np.linalg.qr(rng.randn(L, L))
    sv = np.array([1.0] * (L - 4) + [1e-9] * 4)
    A = Q1 @ np.diag(sv) @ Q2.T
    S = np.linalg.svd(A, compute_uv=False)
    nsm = count_small(S, 0.1 * S[0], mut)
    print("4 planted count of small singular values: %d (planted 4)" % nsm)
    ok &= nsm == 4
    # 5 planted left vector in the p + m rows: u = (a, a, 0, 0) / norm in the rows p, m of a matrix with smallest sigma there
    u = np.zeros(L)
    u[:M] = 1.0
    u[M:2 * M] = 1.0
    u /= np.linalg.norm(u)
    share = left_share(u, M, mut)
    print("5 planted left vector's p + m share: %.4f (planted 1)" % share)
    ok &= abs(share - 1) < 1e-12
    # 6 the U-rows rescale: a planted matrix B (singular values 1 x 7, 1e-3 x 3) whose U rows were multiplied by E = 1e3 comes back
    Tinv = np.linalg.inv(np.array(urows_T(M, 1.0, "", float), dtype=float))
    # the planted J: the rotation back of diag(E on U, 1 elsewhere) B
    Bm = Q1 @ np.diag(np.array([1.0] * 7 + [1e-3] * 3)) @ Q2.T
    Dg = np.ones(L)
    Dg[:M] = 1e3
    Jplant = Tinv @ (Dg[:, None] * Bm)
    Sres = np.linalg.svd(np.array(urows_T(M, 1e3, mut, float), dtype=float) @ Jplant, compute_uv=False)
    err6 = abs(Sres[-1] - 1e-3) / 1e-3
    print("6 U rows divided by E: weakest planted 1e-3 comes back with relative error %.2e" % err6)
    ok &= bool(err6 < 1e-8)
    # 7 the fit on planted data sigma = 0.95 E n^-3 with E = 1: the power law is recovered to 1e-9 and fits better than the exponential
    Dg = np.array([80., 100., 130., 200., 300., 500., 700., 1000.])
    yg = np.log(0.95) - 3 * np.log(Dg - 2)
    if mut == "sign":
        yg = -yg
    fl = fit_laws(Dg, yg)
    print("7 planted power law n^-3: fitted p %.10f (rms %.2e), exponential rms %.3f" % (fl["pow"]["all"], fl["pow"]["rms_ln"], fl["exp"]["rms_ln"]))
    ok &= bool(abs(fl["pow"]["all"] - 3) < 1e-9 and fl["pow"]["rms_ln"] < 1e-9 and fl["exp"]["rms_ln"] > 0.1)
    # 8 the oscillation's fit on planted data: ln y = 0.2 cos(pi n - 6.2 ln n) + 0.3/n on the fine scan's kind of grid
    ng = np.arange(87.0, 106.0, 0.5)
    k8, r8, _ = osc_fit(ng, 0.2 * np.cos(math.pi * ng - 6.2 * np.log(ng)) + 0.3 / ng, mut)
    print("8 planted phase pi n - 6.2 ln n: fitted k %.2f (rms %.2e)" % (k8, r8))
    ok &= bool(abs(k8 - 6.2) < 0.026 and r8 < 1e-9)
    # 9 the drift's fit and a period's least value on planted data: ln y = -0.1 ln n + 0.2 cos(pi n - 6.2 ln n), and 0.2 cos(pi n)
    b9, _, r9 = drift_fit(ng, -0.1 * np.log(ng) + 0.2 * np.cos(math.pi * ng - 6.2 * np.log(ng)), mut)
    g9 = np.arange(498.0, 500.0, 0.4)
    lo9, hi9 = least_of_period(g9, 0.2 * np.cos(math.pi * g9 - 6.2 * np.log(g9)))
    print("9 planted drift n^-0.1: fitted b %.6f (rms %.2e); planted period e^+-0.2: %.6f, %.6f" % (b9, r9, lo9, hi9))
    ok &= bool(abs(b9 + 0.1) < 1e-6 and r9 < 1e-9 and abs(lo9 - math.exp(-0.2)) < 1e-5 and abs(hi9 - math.exp(0.2)) < 1e-5)
    print("selftest: %s mutate=%s" % ("PASS" if ok else "FAIL", mut or "none"))
    return 0 if ok else 1


if __name__ == "__main__":
    main()
