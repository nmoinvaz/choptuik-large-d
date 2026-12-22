"""Radii of the M = 3 truncated join at D 50 in the weighted l1 space (#89), companion of join2_krawczyk.py.

    python3 join2_radii.py --fd --state=Z.json --out=fd.csv --seed=1 --dirs=4 --mags=1e-3,1e-6,1e-10 [--ks=320 --K=520 --bits=1700]

--fd: how far the join's Jacobian moves. At z0 + C h (h a random scaled direction with max-norm 1, C the scaling of
join2_krawczyk.scale_vectors) it forms J_s with the series at a point (balls of rounding size only) and writes
|| Y (J_s(z0 + C h r) - J_s(z0)) ||_inf / r for each magnitude r, and || I - Y J_s ||_inf. This is a measurement at points, not a bound.
"""
import csv
import os
import sys
import time

import numpy as np
from flint import arb, arb_mat

import join2_krawczyk as K


def opts(argv):
    return K.opts(argv)


def point_J(Jn, z):
    """F_s, J_s at the point z (midpoints), as arb matrices"""
    Fs, Js, R, C = K.scaled_FJ(Jn, z)
    return Fs, Js, R, C


def mid_mat(A):
    return arb_mat([[x.mid() for x in r] for r in A])


def inf_norm(M, L):
    return max(sum((abs(M[i, j]).upper() for j in range(L)), arb(0)) for i in range(L))


def run_fd(o):
    K.setprec(int(o.get("bits", 1700)))
    z0, _ = K.load_z(o["state"])
    Jn = K.make_join(o, "", tail=False)
    L = len(z0)
    t0 = time.time()
    F0, J0, R, C = point_J(Jn, z0)
    J0m = mid_mat(J0)
    Y = J0m.inv()
    Y = arb_mat([[Y[i, j].mid() for j in range(L)] for i in range(L)])
    print("J_s(z0) formed (%.0f s), ||Y||_inf %s" % (time.time() - t0, inf_norm(Y, L).str(4, radius=False)), flush=True)
    rng = np.random.default_rng(int(o.get("seed", 1)))
    mags = [arb(x) for x in o.get("mags", "1e-3,1e-6,1e-10").split(",")]
    out = o["out"]
    new = not os.path.exists(out)
    for d in range(int(o.get("dirs", 1))):
        h = rng.uniform(-1, 1, L)
        h = h / np.abs(h).max()
        for r in mags:
            zp = np.array([z0[j] + C[j] * arb(float(h[j])) * r for j in range(L)], dtype=object)
            zp = K.mids(zp)
            t1 = time.time()
            _, Jp, _, _ = point_J(Jn, zp)
            D = mid_mat(Jp) - J0m
            YD = Y * D
            row = dict(seed=o.get("seed", 1), dir=d, r=r.str(3, radius=False), dJ_over_r=(inf_norm(YD, L) / r).str(4, radius=False),
                       I_YJ=inf_norm(YD, L).str(4, radius=False), ks=Jn.ks, K=Jn.K, seconds="%.0f" % (time.time() - t1),
                       h=" ".join("%.3f" % x for x in h))
            print(row, flush=True)
            with open(out, "a", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(row))
                if new:
                    w.writeheader()
                    new = False
                w.writerow(row)
    return 0


def tail_probe(which, L, par_args, K0, M, R, R2_first, digits, prec, rvs, log=print):
    """The tail theorem's image of the stored series at weight R (nt = 0, values only), against the error radius: for every
    radius in rvs, Yv(r) = the largest norm, over the outputs, of the image's orders > K0 when the input carries an error of norm r
    on those orders. Yv(0) is the point's own defect. Returns dict(R2, P, Y0, rows=[(r, Yv)]) with the largest weight R2 <= R2_first
    (steps of 0.05) at which every inverse passes its Neumann condition."""
    R2 = float(arb(R2_first))
    last = None
    while R2 > float(arb(R)) + 0.009:
        P = K.th_pmax(R, str(R2), digits)
        old = K.ctx.prec
        K.ctx.prec = prec
        try:
            K.b_setcfg(R, str(R2), P, track=True, nt=0)
            if which == "h":
                n, mh, _, om = par_args
                par = K.b_make_hp(n, mh, om, M)
                Tfun, mk = K.b_T_h, K.th_state_h
            else:
                n, p1, c0, om = par_args
                par = K.b_make_cp(n, p1, c0, om, M)
                Tfun, mk = K.b_T_c, K.th_state_c
            rows = []
            for r in rvs:
                st = mk(L, M, K0, 0, arb(r), arb(0))
                try:
                    Yv, _, low = K.th_selfmap(Tfun, par, st, K0, M, 0)
                except ValueError as ex:
                    if "error element too large" not in str(ex):
                        raise
                    rows.append((arb(r), arb("inf")))
                    log("    %s weight %s: r %s -> the image cannot be formed (an inverse needs a smaller error)" % (which, arb(R).str(4, radius=False), arb(r).str(3, radius=False)))
                    continue
                if low != 0:
                    raise ValueError("T(series) differs from the series on an order <= K0 (%s)" % low.str(3))
                rows.append((arb(r), Yv))
                log("    %s weight %s R2 %.2f P %d: r %s -> Yv %s" % (which, arb(R).str(4, radius=False), R2, P, arb(r).str(3, radius=False), Yv.str(4, radius=False)))
            return dict(R2=R2, P=P, Y0=rows[0][1], rows=rows)
        except ValueError as ex:
            if "Neumann" not in str(ex):
                raise
            last = ex
            R2 -= 0.01 if which == "c" else 0.05
        finally:
            K.ctx.prec = old
    raise ValueError("no weight R2 passes the Neumann conditions: %s" % last)


def col_map(which, M, om_v, Dl):
    """for every scaled-unknown index j (0..3M): the list of (tangent column, factor) of the series' tangents that d z_j reaches"""
    dwd = -om_v / Dl
    cm = []
    for j in range(3 * M + 1):
        if which == "h":
            cm.append([(j - 2 * M, arb(1))] if 2 * M <= j < 3 * M else ([(M, dwd)] if j == 3 * M else []))
        else:
            cm.append([(j, arb(1))] if j < 2 * M else ([(2 * M, dwd)] if j == 3 * M else []))
    return cm


def fields_of(which, L):
    return (L["U"], L["V"], L["c"], L["X"]) if which == "h" else (L["pp"], L["mm"], L["cc"], L["bb"])


def wnorm(vals, rho):
    """sum_k |a_k| rho^k of a list of arb coefficients"""
    s = arb(0)
    p = arb(1)
    for a in vals:
        s += abs(a).upper() * p
        p *= rho
    return s.upper()


def tangent_norms(which, L, M, K0, rho, Y, C, cm):
    """max over fields and samples of the weighted l1 norm of (a) the tangent series of each scaled unknown and (b) the series
    sum_j S_j Y_jr for each row r. Returns (list of (a), max of (b) summed over r)"""
    rho = arb(rho)
    Lr = 3 * M + 1
    flds = fields_of(which, L)
    a_norm = [arb(0)] * Lr
    b_norm = [arb(0)] * Lr
    for F in flds:
        for i in range(M):
            def S(j, k):
                return sum((f * F.t[k, i, c] for c, f in cm[j]), arb(0)) * C[j]
            for j in range(Lr):
                a_norm[j] = max(a_norm[j], wnorm([S(j, k) for k in range(K0 + 1)], rho))
            for r in range(Lr):
                v = []
                for k in range(K0 + 1):
                    v.append(sum((S(j, k) * Y[j, r] for j in range(Lr)), arb(0)))
                b_norm[r] = max(b_norm[r], wnorm(v, rho))
    return a_norm, b_norm


def run_gate(o):
    """The point's data of the radii polynomial: ||Y||, ||Y F_s||, the weighted tangent norms (the rows part of A), and for every
    weight rho the tail block (Y0 of the tail, its Lipschitz factor, its curvature). One CSV row per series and weight."""
    K.setprec(int(o.get("bits", 1700)))
    mut = o.get("mutate", "")
    z0, _ = K.load_z(o["state"])
    Jn = K.make_join(o, "tsign" if mut == "tsign" else "", tail=False)
    M, n = Jn.M, Jn.n
    L_ = 3 * M + 1
    if mut == "box":
        Cs = K.scale_vectors(n, M)[1]
        z0 = np.array([z0[j] + Cs[j] * arb("1e-3") for j in range(L_)], dtype=object)
    t0 = time.time()
    Fs, Js, R, Cs = K.scaled_FJ(Jn, z0)
    Y = K.to_mat(mids_mat(Js)).inv()
    Ym = np.array([[Y[i, j].mid() for j in range(L_)] for i in range(L_)], dtype=object)
    normY = max(sum((abs(Ym[i, j]).upper() for j in range(L_)), arb(0)) for i in range(L_))
    YF = [sum((Ym[i, j] * Fs[j] for j in range(L_)), arb(0)) for i in range(L_)]
    nYF = max(abs(x).upper() for x in YF)
    print("series with tangents to ks %d, K %d (%.0f s): ||Y||_inf %s, ||Y F_s||_inf %s" % (
        Jn.ks, Jn.K, time.time() - t0, normY.str(4, radius=False), nYF.str(4, radius=False)), flush=True)
    L = Jn.last
    om_v = Jn.tp / z0[3 * M]
    Dl = z0[3 * M]
    p1, c0, mh = list(z0[:M]), list(z0[M:2 * M]), list(z0[2 * M:3 * M])
    rvs = o.get("rvs", "0,1e-40,1e-20,1e-10,1e-6,1e-3,1e-2,1e-1").split(",")
    out = []
    K.bcfg.mut = "tsign" if mut == "tsign" else ""
    for which, rhos in (("h", o.get("rho_h", "0.51,0.53").split(",")), ("c", o.get("rho_c", "0.7,0.72").split(","))):
        K0 = Jn.ks if which == "h" else Jn.K
        Rj = Jn.tl if which == "h" else Jn.xl
        cm = col_map(which, M, om_v, Dl)
        for rho in rhos:
            t1 = time.time()
            digits = int(o.get("digits_h" if which == "h" else "digits_c", 120))
            pa = (n, mh, None, om_v) if which == "h" else (n, p1, c0, om_v)
            R2f = o.get("R2h", "0.9") if which == "h" else o.get("R2c", "0.76")
            res = tail_probe(which, L, pa, K0, M, rho, R2f, digits, max(600, int(digits * 3.33) + 250), rvs)
            Y0 = res["rows"][0][1]
            lam0 = max(((Yv - Y0) / r for r, Yv in res["rows"] if r > 0 and r <= arb("1e-20")), default=arb(0))
            # curvature: the extra image at the largest radius that still closes, over r^2
            rmax, mu = None, arb(0)
            for r, Yv in res["rows"]:
                if r > 0 and Yv < r:
                    rmax = r
                    mu = max(mu, (Yv - Y0 - lam0 * r) / (r * r))
            a_norm, b_norm = tangent_norms(which, L, M, K0, rho, Ym, Cs, cm)
            BA = max(normY, sum(b_norm, arb(0)))
            coup = arb(Rj) / arb(rho)
            coup = coup ** (K0 + 1)
            row = dict(series=which, rho=rho, R=Rj.str(4, radius=False), K0=K0, R2=res["R2"], P=res["P"], Y0_tail=Y0.str(4, radius=False),
                       lam=lam0.str(4, radius=False), mu=mu.str(3, radius=False),
                       rmax_tail=(rmax.str(3, radius=False) if rmax is not None else "none"),
                       normY=normY.str(4, radius=False), YF=nYF.str(4, radius=False), norm_S=max(a_norm).str(4, radius=False),
                       B_A=BA.str(4, radius=False), coupling=(BA * coup).str(4, radius=False), mutate=mut, digits=digits,
                       seconds="%.0f" % (time.time() - t1))
            print(row, flush=True)
            out.append(row)
    import csv as _csv
    if "csv" in o:
        new = not os.path.exists(o["csv"])
        with open(o["csv"], "a", newline="") as fh:
            w = _csv.DictWriter(fh, fieldnames=list(out[0]))
            if new:
                w.writeheader()
            w.writerows(out)
    return 0 if out else 1


def read_rows(path):
    import csv as _csv
    with open(path, newline="") as fh:
        return list(_csv.DictReader(fh))


def fnum(x):
    """a float from a csv field written by arb.str (no radius)"""
    return float(x)


def run_assemble(o):
    """The radii polynomial P(r) = Y0 + (Z1 - 1) r + Z2 r^2 from the gate rows (one weight per series) and the stated finite-block
    curvature Z2fin (hypothesis H2: sup over the ball of ||A (DH(x) - DH(x0))||_fin / r, taken here as `--z2fin`), and the check of
    Z2fin against every finite-difference row of --fd (max ||Y dJ||/r over the rows with r <= 1e-3). Exit 0 iff both hold and
    P has a negative value; prints r_min, r_max. Mutations: notail (A's tail part dropped: Z1 = 1), z2div (Z2fin / 1e6)."""
    mut = o.get("mutate", "")
    rows = read_rows(o["gate"])
    rh = [r for r in rows if r["series"] == "h" and r["rho"] == o["rho_h"] and r["mutate"] == o.get("gate_mutate", "")]
    rc = [r for r in rows if r["series"] == "c" and r["rho"] == o["rho_c"] and r["mutate"] == o.get("gate_mutate", "")]
    if not rh or not rc:
        print("no gate row for these weights")
        return 1
    rh, rc = rh[-1], rc[-1]
    z2fin = fnum(o["z2fin"]) / (1e6 if mut == "z2div" else 1)
    Y0 = max(fnum(rh["YF"]), fnum(rh["norm_S"]) * fnum(rh["YF"]), fnum(rh["Y0_tail"]), fnum(rc["Y0_tail"]))
    lam = max(fnum(rh["lam"]), fnum(rc["lam"]))
    coup = max(fnum(rh["coupling"]), fnum(rc["coupling"]))
    Z1 = 1.0 if mut == "notail" else lam + coup
    Z2 = fnum(rh["mu"]) + fnum(rc["mu"]) + z2fin
    fd = read_rows(o["fd"])
    fdmax = max(fnum(r["dJ_over_r"]) for r in fd if fnum(r["r"]) <= 1e-3)
    print("Y0 %.3e  lambda %.4f  coupling %.3e  Z1 %.4f  Z2 (tail %.2f + finite, stated %.3e) %.3e" % (
        Y0, lam, coup, Z1, fnum(rh["mu"]) + fnum(rc["mu"]), z2fin, Z2))
    print("finite differences: largest ||Y dJ||/r over %d rows with r <= 1e-3: %.3e against Z2fin %.3e: %s" % (
        len([r for r in fd if fnum(r["r"]) <= 1e-3]), fdmax, z2fin, "ok" if fdmax <= z2fin else "FAIL"))
    ok = fdmax <= z2fin
    if Z1 >= 1:
        print("Z1 >= 1: no radius")
        return 1
    disc = (1 - Z1) ** 2 - 4 * Z2 * Y0
    if disc <= 0:
        print("the radii polynomial has no negative value (discriminant %.3e)" % disc)
        return 1
    import math
    rmin = ((1 - Z1) - math.sqrt(disc)) / (2 * Z2)
    rmax = ((1 - Z1) + math.sqrt(disc)) / (2 * Z2)
    print("P(r) < 0 for r in (%.3e, %.3e)" % (rmin, rmax))
    if "csv" in o:
        import csv as _csv
        new = not os.path.exists(o["csv"])
        row = dict(rho_h=o["rho_h"], rho_c=o["rho_c"], Y0="%.4e" % Y0, lam="%.4f" % lam, coupling="%.4e" % coup, Z1="%.4f" % Z1,
                   Z2fin="%.3e" % z2fin, Z2="%.3e" % Z2, fd_max="%.3e" % fdmax, r_min="%.3e" % rmin, r_max="%.3e" % rmax,
                   status="conditional on H2 (Z2fin) and H3 (the finite-block inverse A and the tail's sensitivity C)" if ok else "check failed",
                   mutate=mut)
        with open(o["csv"], "a", newline="") as fh:
            w = _csv.DictWriter(fh, fieldnames=list(row))
            if new:
                w.writeheader()
            w.writerow(row)
    return 0 if ok else 1


def main(argv):
    o = opts(argv)
    if "fd" in o:
        return run_fd(o)
    if "gate" in o:
        return run_gate(o)
    if "assemble" in o:
        return run_assemble(o)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
