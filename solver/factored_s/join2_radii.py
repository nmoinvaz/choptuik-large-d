"""Radii of the M = 3 truncated join at D 50 in the weighted l1 space (#89), companion of join2_krawczyk.py and of notes/FACTORED_FORM_S.md
section 13.8. It does not form a uniqueness radius: it measures the blocks of the radii polynomial that can be made at the stored
point and the quantities that decide the rest. Its table is join2_radii.csv (written by --assemble --csv). All runs take Z.json, the polished
state of section 13.7, and `from solver/factored_s/`.

    --gate --state=Z.json --ks=320 --K=620 --bits=1700 --rho_h=0.54 --rho_c=0.72 --csv=G.csv
        at the point: ||Y||, ||Y F_s||, the weighted norms of the tangent series, and for each weight rho >= R the tail block of the
        radii polynomial: the point's tail defect Y0 (a floor set by --digits_h/--digits_c), the Lipschitz factor lambda of T on the
        orders > K0, its curvature mu, the tail-only radius, and the coupling ||A_rows|| (R/rho)^(K0+1), the columns of A_rows taken for the unscaled join
        rows (Y times the row scales sqrt(n) and n, since a tail moves an unscaled row by at most its own size). th_tail's calculus, arb.
        --mutate=tsign (a sign in T: fails), --mutate=box (the start moved by 1e-3 in the scaled unknowns).
    --fd --state=Z.json --out=fd.csv --seed=1 --dirs=2 --mags=1e-2,1e-4,1e-6 [--coords=0,1,..]
        ||Y (J_s(z0 + C h r) - J_s(z0))||_inf / r at points, random or coordinate directions h (numerical evidence, not a bound).
    --resolvent --which=h|c --state=Z.json --orders=... --comps=... --csv=R.csv
        the response of the recurrence to a unit impulse in one field at one order (columns of (I - D_y T)^-1 at the point), read
        at the weight R, divided by R^order: with --orders=0..ks and --comps=0,1,2 (in chunks, 40 orders at a time) every column of the
        horizon block, otherwise a sample. Arb, so the column norms are enclosures.
    --green --state=Z.json --ks=320 --K=520 --impulses=X:0:19,Q:0:19 --rho_h=0.54 --rescsv=R.csv --csv=join2_radii_green.csv
        a second route to --resolvent for single impulses: the impulse (1e-200) goes into the values of the horizon recurrence, the whole join is formed
        again and the difference is divided by it. Gives the column norm at R and at rho, and |Y dF/dy G e|, what the impulse does to the 10 join
        unknowns. Exit 0 iff the norms at R equal R.csv's to 1e-3. --mutate=shift puts the impulse one order later.
    --ddiv --state=Z.json --dline=DIR --lo=49 --hi=51 --w=0.02 --tube=1e-7
        the divisor inequalities of 13.2 in arb on D intervals, in a tube around the cubic through the polished solutions of DIR.
    --assemble --gatecsv=G.csv --fdcsv=fd.csv --rho_h=0.54 --rho_c=0.72 --z2fin=5e4 [--rescsv_h=R.csv --rescsv_c=R.csv --csv=join2_radii.csv]
        P(r) = Y0 + (Z1 - 1) r + Z2 r^2 from the gate rows with the stated Z2fin (hypothesis H2), checked against every --fd row. Z2fin is
        the curvature of the 10 join unknowns with the series slaved; it leaves out the finite block's norm, so the range of r is not a radius.
        --mutate=notail (A's tail part dropped), --mutate=z2div (Z2fin / 1e6: the finite-difference check fires), --gate_mutate=box.
Each control exits 1.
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
    cj = [int(x) for x in o["coords"].split(",")] if "coords" in o else None
    for d in range(len(cj) if cj else int(o.get("dirs", 1))):
        if cj:
            h = np.zeros(L)
            h[cj[d]] = 1.0
        else:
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
    Y = K.to_mat(K.mids_mat(Js)).inv()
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
            try:
                res = tail_probe(which, L, pa, K0, M, rho, R2f, digits, max(600, int(digits * 3.33) + 250), rvs)
            except ValueError as ex:
                print("FAIL (%s, weight %s): %s" % (which, rho, ex))
                return 1
            Y0 = res["rows"][0][1]
            lam0 = max(((Yv - Y0) / r for r, Yv in res["rows"] if r > 0 and r <= arb("1e-20")), default=arb(0))
            # curvature: the extra image at the largest radius that still closes, over r^2
            rmax, mu = None, arb(0)
            for r, Yv in res["rows"]:
                if r > 0 and Yv < r:
                    rmax = r
                    mu = max(mu, (Yv - Y0 - lam0 * r) / (r * r))
            a_norm, b_norm = tangent_norms(which, L, M, K0, rho, Ym, Cs, cm)
            BA = max(max(sum((abs(Ym[i, j]).upper() * R[j].upper() for j in range(L_)), arb(0)) for i in range(L_)),
                     sum((b_norm[j] * R[j].upper() for j in range(L_)), arb(0)))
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


INJ = {}


def _inject_src(fn, edits):
    """the source of join2_krawczyk.<fn> with lines added after the lines named in edits ((anchor, new line, before?) triples), compiled in
    join2_krawczyk's namespace; the added lines read the global INJ of this module's namespace through K.INJ"""
    import inspect
    src = inspect.getsource(getattr(K, fn)).split("\n")
    out = []
    used = set()
    for line in src:
        for i, (anchor, add, before) in enumerate(edits):
            if line.strip() == anchor:
                ind = line[:len(line) - len(line.lstrip())]
                if before:
                    out.append(ind + add)
                out.append(line)
                if not before:
                    out.append(ind + add)
                used.add(i)
                break
        else:
            out.append(line)
    if used != set(range(len(edits))):
        raise RuntimeError("an anchor of %s was not found" % fn)
    ns = K.__dict__
    exec("\n".join(out).replace("def %s(" % fn, "def %s_inj(" % fn, 1), ns)
    return ns[fn + "_inj"]


def resolvent_columns(which, z0, Jn, orders, comps, bits):
    """Responses of the stored point's series to unit impulses in one state field at one order: the columns of (I - D_y T)^-1 of the
    recurrence at the point. Returns a list of (field, comp, order, norm of the response at the weight Jn's R divided by R^order)."""
    M, n = Jn.M, Jn.n
    om_v = Jn.tp / z0[3 * M]
    p1, c0, mh = z0[:M], z0[M:2 * M], z0[2 * M:3 * M]
    fields = ("Q", "P", "c", "X") if which == "h" else ("p", "m", "c", "X")
    cols = [(f, i, k) for k in orders for f in fields for i in comps if not (which == "h" and f == "c" and k == 0)
            and not (which == "c" and k < 1)]
    nt = len(cols) + 1
    K0 = Jn.ks if which == "h" else Jn.K
    for f in fields:
        INJ[f] = np.full((K0 + 3, M, nt), arb(0), dtype=object)
    for ci, (f, i, k) in enumerate(cols):
        INJ[f][k, i, ci] = arb(1)
    K.INJ = INJ
    if which == "h":
        fn = _inject_src("horizon", [
            ("U.set(k, pscl(Qn, arb(1) / 2))", 'Qn = (Qn[0], Qn[1] + INJ["Q"][k])', True),
            ("P = (Pv, Linv.dot(-r[1] - d))", 'P = (P[0], P[1] + INJ["P"][k])', False),
            ("c.set(k + 1, pscl(s, 1 / (h[0] * (k + 1))))", 'c.set(k + 1, padd(c.get(k + 1), (zeros(M), INJ["c"][k + 1])))', False),
            ("X.set(k, (xv, Ainv.dot(rhs[1] - d)))", 'X.set(k, padd(X.get(k), (zeros(M), INJ["X"][k])))', False)])
        Q0 = (2 * mh, K.zeros(M, nt))
        U, V, c, G, X = fn(n, M, Jn.ks, K.Om(om_v, nt - 1), Q0, Jn.Do, Jn.De)
        flds = {"Q": lambda k, i, t: U.t[k, i, t] - V.t[k, i, t], "P": lambda k, i, t: U.t[k, i, t] + V.t[k, i, t],
                "c": lambda k, i, t: c.t[k, i, t], "X": lambda k, i, t: X.t[k, i, t]}
        R = Jn.tl
    else:
        fn = _inject_src("centre", [
            ("mm.set(k, mmk)", 'pp.set(k, padd(pp.get(k), (zeros(M), INJ["p"][k]))); mm.set(k, padd(mm.get(k), (zeros(M), INJ["m"][k])))', False),
            ("bb.set(k, (bv, bt))", 'bb.set(k, padd(bb.get(k), (zeros(M), INJ["X"][k])))', False),
            ("cc.set(k, pscl(conv(cc, ia, k, 0, k - 1), nm1 / k))", 'cc.set(k, padd(cc.get(k), (zeros(M), INJ["c"][k])))', False)])
        p1t, c0t = K.zeros(M, nt), K.zeros(M, nt)
        pp, mm, cc, bb = fn(n, M, Jn.K, K.Om(om_v, nt - 1), (p1, p1t), (c0, c0t), Jn.Do, Jn.De)
        flds = {"p": lambda k, i, t: pp.t[k, i, t], "m": lambda k, i, t: mm.t[k, i, t], "c": lambda k, i, t: cc.t[k, i, t],
                "X": lambda k, i, t: bb.t[k, i, t]}
        R = Jn.xl
    out = []
    for ci, (f, i, k) in enumerate(cols):
        worst = arb(0)
        for fld in fields:
            for i2 in range(M):
                v = [flds[fld](kk, i2, ci) for kk in range(K0 + 1)]
                worst = max(worst, wnorm(v, R))
        out.append((f, i, k, (worst / R ** k).upper()))
    return out


def run_resolvent(o):
    """column norms of the finite-order resolvent of the recurrence at the point, at weight R, for a sample of impulses"""
    K.setprec(int(o.get("bits", 1700)))
    z0, _ = K.load_z(o["state"])
    Jn = K.make_join(o, "", tail=False)
    which = o.get("which", "h")
    orders = [int(x) for x in o.get("orders", "0,1,2,4,8,16,24,32,48,64,96,128,192,256,320").split(",")]
    comps = [int(x) for x in o.get("comps", "0").split(",")]
    t0 = time.time()
    res = resolvent_columns(which, z0, Jn, orders, comps, int(o.get("bits", 1700)))
    best = max(res, key=lambda r: r[3])
    print("%s: %d columns (%.0f s); largest ||(I - L)^-1 e||/||e|| %s at field %s comp %d order %d" % (
        which, len(res), time.time() - t0, best[3].str(4, radius=False), best[0], best[1], best[2]), flush=True)
    import csv as _csv
    if "csv" in o:
        new = not os.path.exists(o["csv"])
        with open(o["csv"], "a", newline="") as fh:
            w = _csv.writer(fh)
            if new:
                w.writerow(["series", "field", "comp", "order", "colnorm"])
            for f, i, k, v in res:
                w.writerow([which, f, i, k, v.str(4, radius=False)])
    return 0


def run_green(o):
    """Columns of the finite block's inverse by differences in value: field:comp:order impulses of the horizon recurrence at the point"""
    K.setprec(int(o.get("bits", 1700)))
    z0, _ = K.load_z(o["state"])
    Jn = K.make_join(o, "", tail=False)
    M, L = Jn.M, 3 * Jn.M + 1
    F0, J0, R, _ = K.scaled_FJ(Jn, z0)
    Y = mid_mat(J0).inv()
    base = {f: Jn.last[f].v for f in "UVcX"}
    eps = arb(10) ** -200
    fn = _inject_src("horizon", [
        ("U.set(k, pscl(Qn, arb(1) / 2))", 'Qn = (Qn[0] + VINJ["Q"][k], Qn[1])', True),
        ("P = (Pv, Linv.dot(-r[1] - d))", 'P = (P[0] + VINJ["P"][k], P[1])', False),
        ("c.set(k + 1, pscl(s, 1 / (h[0] * (k + 1))))", 'c.set(k + 1, padd(c.get(k + 1), (VINJ["c"][k + 1], zeros(M, nt))))', False),
        ("X.set(k, (xv, Ainv.dot(rhs[1] - d)))", 'X.set(k, padd(X.get(k), (VINJ["X"][k], zeros(M, nt))))', False)])
    with open(o["rescsv"], newline="") as fh:
        ref = {(r["field"], int(r["comp"]), int(r["order"])): float(r["colnorm"]) for r in csv.DictReader(fh) if r["series"] == "h"}
    rho = arb(o.get("rho_h", "0.54"))
    out, ok = [], True
    for imp in o["impulses"].split(","):
        f, i, k = imp.split(":")
        i, k = int(i), int(k)
        K.VINJ = {g: np.full((Jn.ks + 4, M), arb(0), dtype=object) for g in ("Q", "P", "c", "X")}
        K.VINJ[f][k + (1 if o.get("mutate") == "shift" else 0), i] = eps
        orig, K.horizon = K.horizon, fn
        try:
            F1, _ = Jn.rows(z0, jac=False)
        finally:
            K.horizon = orig
        d = {g: [[(Jn.last[g].v[q, m] - base[g][q, m]).mid() / eps for m in range(M)] for q in range(Jn.ks + 1)] for g in "UVcX"}
        fld = [lambda q, m: d["U"][q][m] - d["V"][q][m], lambda q, m: d["U"][q][m] + d["V"][q][m], lambda q, m: d["c"][q][m], lambda q, m: d["X"][q][m]]
        norm = [max((wnorm([g(q, m) for q in range(Jn.ks + 1)], w) / w ** k).upper() for g in fld for m in range(M)) for w in (Jn.tl, rho)]
        dF = [(R[j] * F1[j] - F0[j]).mid() / eps for j in range(L)]
        dz = max(abs(sum((Y[a, j] * dF[j] for j in range(L)), arb(0))).upper() for a in range(L))
        want = ref[(f, i, k)]
        same = abs(float(norm[0]) / want - 1) < 1e-3
        ok = ok and same
        row = dict(series="h", field=f, comp=i, order=k, colnorm_R=norm[0].str(4, radius=False), colnorm_resolvent="%.3e" % want, rho=o.get("rho_h", "0.54"),
                   colnorm_rho=norm[1].str(4, radius=False), join_rho=(dz / rho ** k).str(4, radius=False))
        print(("ok   " if same else "FAIL ") + str(row), flush=True)
        out.append(row)
    if "csv" in o:
        new = not os.path.exists(o["csv"])
        with open(o["csv"], "a", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out[0]))
            if new:
                w.writeheader()
            w.writerows(out)
    return 0 if ok else 1


def predictor(dir_, z50):
    """cubic interpolation in D of the polished solutions of dir_ (z_<D>.json, written by join2_krawczyk.py --polish) and z50: returns a
    function D -> list of arb (the scaled-or-not unknowns), evaluated on arb balls of D by Horner"""
    import glob
    import json
    nodes = {50.0: [arb(x) for x in z50]}
    for f in glob.glob(os.path.join(dir_, "z_*.json")):
        d = json.load(open(f))
        nodes[float(d["D"])] = [arb(x) for x in d["z"]]
    Ds = sorted(nodes)
    return nodes, Ds


def lagrange(nodes, Ds, D, deg=3):
    """Lagrange interpolation through the deg + 1 nodes nearest the midpoint of the arb ball D"""
    mid = float(D.mid())
    near = sorted(sorted(Ds, key=lambda x: abs(x - mid))[:deg + 1])
    out = []
    for j in range(len(nodes[near[0]])):
        acc = arb(0)
        for a in near:
            w = arb(1)
            for b2 in near:
                if b2 != a:
                    w *= (D - arb(b2)) / (arb(a) - arb(b2))
            acc += w * nodes[a][j]
        out.append(acc)
    return out


def run_ddiv(o):
    """The divisor inequalities of 13.2 over D intervals, in a tube of radius --tube (absolute, in every unscaled unknown) around the
    cubic predictor through the polished solutions of --dline: for each sub-interval [D - w/2, D + w/2] the arb inverse of L_k for
    k = 0..40, with n a ball and z a ball; the smallest sigma_min bound >= 1/||L_k^-1||_F; and the real-part bound beyond k = 40
    (every diagonal k alpha_i - beta_i > 0 there). A sub-interval whose L_k cannot be inverted is reported as a pole candidate."""
    K.setprec(300)
    M = 3
    nodes, Ds = predictor(o["dline"], json_load(o["state"])["z"])
    tp = 2 * arb.pi()
    Do, De = K.dmat(M, True), K.dmat(M, False)
    lo, hi, w = float(o.get("lo", 49)), float(o.get("hi", 51)), float(o.get("w", 0.05))
    tube = arb(o.get("tube", "1e-4"))
    rows = []
    D0 = lo
    while D0 < hi - 1e-12:
        Dm = D0 + w / 2
        Db = arb(Dm, w / 2)
        z = lagrange(nodes, Ds, arb(Dm))
        zz = [x + arb(0, tube) for x in z]
        mh = zz[2 * M:3 * M]
        Dl = zz[3 * M]
        # the predictor's variation over the sub-interval is added: |dz/dD| w/2 with dz/dD from the neighbouring nodes
        zlo, zhi = lagrange(nodes, Ds, arb(D0)), lagrange(nodes, Ds, arb(D0 + w))
        mh = [arb(0.0) + m + arb(0, abs(zhi[2 * M + i] - zlo[2 * M + i]).upper()) for i, m in enumerate(mh)]
        Dl = Dl + arb(0, abs(zhi[3 * M] - zlo[3 * M]).upper())
        n = Db - 2
        om = tp / Dl
        q0 = [(2 * m) ** 2 / 2 for m in mh]
        try:
            MX = arb_mat([[om * De[i, j] - ((q0[i] + n - 1) if i == j else 0) for j in range(M)] for i in range(M)])
            X0 = MX.inv() * arb_mat([[q] for q in q0])
            X0 = [X0[i, 0] for i in range(M)]
            G0 = [-(n - 1) * x / (1 + x) for x in X0]
            al = [1 - g for g in G0]
            be = [G0[i] + n / 2 - 1 for i in range(M)]
            smin, kat, bad = None, None, None
            for k in range(0, 41):
                A = arb_mat([[om * Do[i, j] + ((k * al[i] - be[i]) if i == j else 0) for j in range(M)] for i in range(M)])
                try:
                    Ai = A.inv()
                except (ZeroDivisionError, ValueError):
                    bad = k
                    break
                fro = sum((Ai[i, j] * Ai[i, j] for i in range(M) for j in range(M)), arb(0))
                sg = 1 / fro.sqrt().upper()
                if smin is None or sg < smin:
                    smin, kat = sg, k
            amin = min(a.lower() for a in al)
            kreal = max(b.upper() for b in be) / amin
            rows.append(dict(D_lo="%.4f" % D0, D_hi="%.4f" % (D0 + w), sigma_min=(smin.str(3, radius=False) if smin is not None else "-"),
                             at_k=(kat if kat is not None else "-"), inverse_fails_at_k=(bad if bad is not None else ""),
                             real_part_from_k=kreal.str(4, radius=False), q0_max=max(abs(x) for x in X0).upper().str(3, radius=False)))
        except (ZeroDivisionError, ValueError) as ex:
            rows.append(dict(D_lo="%.4f" % D0, D_hi="%.4f" % (D0 + w), sigma_min="-", at_k="-", inverse_fails_at_k="X", real_part_from_k="-", q0_max="-"))
        print(rows[-1], flush=True)
        D0 += w
    if "csv" in o:
        import csv as _csv
        with open(o["csv"], "w", newline="") as fh:
            wr = _csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
    return 0 if all(r["inverse_fails_at_k"] == "" for r in rows) else 1


def json_load(p):
    import json
    return json.load(open(p))


def read_rows(path):
    import csv as _csv
    with open(path, newline="") as fh:
        return [r for r in _csv.DictReader(fh) if r.get("r") != "r" and r.get("series") != "series"]


def fnum(x):
    """a float from a csv field written by arb.str (no radius)"""
    return float(x)


def run_assemble(o):
    """The radii polynomial P(r) = Y0 + (Z1 - 1) r + Z2 r^2 from the gate rows (one weight per series) and the stated finite-block
    curvature Z2fin (hypothesis H2: sup over the ball of ||A (DH(x) - DH(x0))||_fin / r, taken here as `--z2fin`), and the check of
    Z2fin against every finite-difference row of --fd (max ||Y dJ||/r over the rows with r <= 1e-3). Exit 0 iff both hold and
    P has a negative value; prints r_min, r_max. Mutations: notail (A's tail part dropped: Z1 = 1), z2div (Z2fin / 1e6)."""
    mut = o.get("mutate", "")
    rows = read_rows(o["gatecsv"])
    rh = [r for r in rows if r["series"] == "h" and r["rho"] == o["rho_h"] and r["mutate"] == o.get("gate_mutate", "")]
    rc = [r for r in rows if r["series"] == "c" and r["rho"] == o["rho_c"] and r["mutate"] == o.get("gate_mutate", "")]
    if not rh or not rc:
        print("no gate row for these weights")
        return 1
    rh, rc = rh[-1], rc[-1]
    z2fin = fnum(o["z2fin"]) / (1e6 if mut == "z2div" else 1)
    Y0 = max(fnum(rh["YF"]), fnum(rh["norm_S"]) * fnum(rh["YF"]), fnum(rh["Y0_tail"]), fnum(rc["Y0_tail"]))
    lam = max(fnum(rh["lam"]), fnum(rc["lam"]))
    coup = fnum(rh["coupling"]) + fnum(rc["coupling"])  # one join row takes both tails
    Z1 = 1.0 if mut == "notail" else lam + coup
    Z2 = fnum(rh["mu"]) + fnum(rc["mu"]) + z2fin
    fd = read_rows(o["fdcsv"])
    beta = {}
    for w_, key in (("h", "rescsv_h"), ("c", "rescsv_c")):
        if key in o:
            import csv as _csv
            with open(o[key], newline="") as fh:
                beta[w_] = max(float(r["colnorm"]) for r in _csv.DictReader(fh))
    fdmax = max(fnum(r["dJ_over_r"]) for r in fd if fnum(r["r"]) <= 1e-3)
    print("Y0 %.3e  lambda %.4f  coupling %.3e  Z1 (|C| = 1) %.4f  Z2 (tail %.2f + finite, stated %.3e) %.3e" % (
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
    rmin = 2 * Y0 / ((1 - Z1) + math.sqrt(disc))
    rmax = ((1 - Z1) + math.sqrt(disc)) / (2 * Z2)
    print("P(r) < 0 for r in (%.3e, %.3e)" % (rmin, rmax))
    if "csv" in o:
        import csv as _csv
        new = not os.path.exists(o["csv"])
        row = dict(rho_h=o["rho_h"], rho_c=o["rho_c"], K0_h=rh["K0"], K0_c=rc["K0"], normY=rh["normY"], lam_h=rh["lam"], lam_c=rc["lam"],
                   mu_h=rh["mu"], mu_c=rc["mu"], coupling_h=rh["coupling"], coupling_c=rc["coupling"],
                   resolvent_h_max_column="%.3e" % beta.get("h", float("nan")), resolvent_c_sampled_max="%.3e" % beta.get("c", float("nan")),
                   Y0="%.4e" % Y0, lam="%.4f" % lam, coupling="%.4e" % coup, Z1="%.4f" % Z1,
                   Z2fin="%.3e" % z2fin, Z2="%.3e" % Z2, fd_max="%.3e" % fdmax, r_min="%.3e" % rmin, r_max="%.3e" % rmax,
                   status="not a radius: Z2 leaves out the finite block's norm and Z1 takes |C| = 1" if ok else "check failed",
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
    if "ddiv" in o:
        return run_ddiv(o)
    if "green" in o:
        return run_green(o)
    if "resolvent" in o:
        return run_resolvent(o)
    if "assemble" in o:
        return run_assemble(o)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
