#!/usr/bin/env python3
"""#1125: Delta at D = 10^6 from the ladder fit of `ladder_fit.py` (its RULE, planted truths and leave-one-out
machinery, imported unchanged), with an error bar calibrated on planted truth, a forward and leave-one-out check of the
far points, and a shift control.

Delta(10^6) is the value at D = Dt of the fits the rule selects. The selection (K*, D0, up to 12 candidates) is the
rule's, made at x = 0. The value is the median of the candidates' values at Dt, h the half range of those values, s the
central fit's propagated 1 sigma data error at Dt, E = F max(h, s). F is the largest |error| / max(h, s) over the
calibration cases of the ladder (T1-T4 and the sys+, sys-, ramp columns, floored at 1). E is a planted-calibrated fit
estimator, not an enclosure. The x = 0 quantities (Delta_inf, F0, E0) are the stock rule's.

    cd hp && python3 ladder_d1e6.py planted --ladders=x20,x21,x23,x24 [--calseeds=1:20] [--valseeds=21:40]
              [--sigma=1e-25] [--Dt=1e6] [--Dtruth=1e6] [--held=1] [--out=FILE]
    cd hp && python3 ladder_d1e6.py real --ladder=x20 --cal=FILE --F0=x --Ft=x [--extra=D:value:sigma[,...]]
              [--fwd=D1,D2,...] [--shift=10] [--ref=real20.json] [--out=FILE] RAW/I1098-mac-a/ladder_records

planted: per ladder (D list and rel as I1098-mac-a/far_calib, sigma_i = rel_i sigma) and truth T1-T5, the coverage of
the truth at Dt on the validation seeds, the 90th percentile of E and |error| over the Gaussian seeds, and with --held
the forward and leave-one-out z of the far points. --Dtruth other than --Dt is the control that evaluates at the wrong
D. real: the records' Delta(Dt) with its bar, check 1 (the central fit's residuals <= 3.5), check 2 (leave-one-out, bar
ZLOO), the forward check of the far points, and with --shift=k the control: each point moved by +k and -k sigma.
"""
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np
from flint import arb, arb_mat

import ladder_fit as LF
from ladder_fit import (CAL, RLIM, RULE, TRUTHS, ZLOO, a, full_points, ladder_ops, loo_ops, patterns, real_recs,
                        recs_from, select, truth)

args = LF.args
D20 = [250.0, 300.0, 360.0, 432.0, 519.0, 622.0, 747.0, 896.0, 1000.0, 1291.0, 1549.0, 2000.0, 2231.0, 2828.0, 3214.0,
       4000.0, 4628.0, 5555.0, 6666.0, 8000.0]
R20 = [2.1, 1.7, 1.7, 1.3, 0.91, 1.6, 0.73, 0.68, 0.47, 0.78, 0.66, 0.65, 0.66, 0.65, 1.3, 0.64, 1.5, 0.63, 0.64, 0.7]
FAR = 0.7                                              # far_calib's rel of a far point
E20K = 0.2                                             # D 20000's sigma 2e-26, an estimate (coordinator, 2026-11-30)


def mk(extra):
    pts = sorted(list(zip(D20, R20)) + extra)
    return [p[0] for p in pts], [p[1] for p in pts]


LADS = {
    "x20": mk([]),
    "x21": mk([(20000.0, E20K)]),
    "x22": mk([(10000.0, FAR), (20000.0, E20K)]),
    "x23": mk([(10000.0, FAR), (20000.0, E20K), (50000.0, FAR)]),
    "x24": mk([(10000.0, FAR), (20000.0, E20K), (50000.0, FAR), (100000.0, FAR)]),
    "x21w": mk([(20000.0, FAR)]),
    "x23w": mk([(10000.0, FAR), (20000.0, FAR), (50000.0, FAR)]),
    "x24w": mk([(10000.0, FAR), (20000.0, FAR), (50000.0, FAR), (100000.0, FAR)]),
}
NQ = 0.9                                               # coverage and percentile level
DMIN2 = 896.0                                          # the lowest point of the D >= 896 checks (coordinator, 2026-11-30)
ZB = float(args.get("loobar", ZLOO))                   # the bar of check 2 (leave-one-out); `loobar` calibrates it
DLOO = float(args.get("loodmin", "0"))                 # check 2 reads the leave-one-out points with D >= max(D0, DLOO)


def rng(s):
    lo, hi = s.split(":")
    return list(range(int(lo), int(hi) + 1))


def p90(v):
    v = sorted(v)
    return v[min(len(v) - 1, int(math.ceil(NQ * len(v))) - 1)] if v else float("nan")


TVC = {}


def tv(kind, D):
    k = (kind, float(D))
    if k not in TVC:
        TVC[k] = a(truth(kind, D))
    return TVC[k]


def tparts(O, OT, Lk, kind, rel, Dtruth):
    """per fit: (bias at x = 0 less T's limit, the fit's noiseless value at Dt less truth(Dtruth), noiseless residual
    in units of sigma / sigma); bias at Dt is None without OT"""
    tvs = [tv(kind, d) for d in Lk]
    ra = [a(r) for r in rel]
    lim = a(RLIM)
    tt = tv(kind, Dtruth)
    out = {}
    for key, (idx, g, P, gf, Pf) in O.items():
        v0 = sum((g[i] * tvs[j] for i, j in enumerate(idx)), arb(0))
        if OT is not None:
            gt = OT[key][0]
            vt = float(sum((gt[i] * tvs[j] for i, j in enumerate(idx)), arb(0)) - tt)
        else:
            vt = None
        y = arb_mat([[tvs[j] / ra[j]] for j in idx])
        r = P * y
        out[key] = (float(v0 - lim), vt, np.array([float(r[i, 0]) for i in range(len(idx))]))
    return out


def quote(O, OT, TP, sigma, z, rel, L):
    """the rule on one noise column: the stock selection at x = 0, the value, h and s at Dt (None: no quote)"""
    recs = recs_from(O, {k: (v[0], v[2]) for k, v in TP.items()}, sigma, z, rel)
    est = select(recs, L)
    if est is None:
        return None
    vt = {}
    for key in est["cands"]:
        idx, gt = O[key][0], OT[key][1]
        rz = rel[idx] * z[idx]
        vt[key] = (TP[key][1] + sigma * float(gt @ rz), sigma * float(np.linalg.norm(gt * rel[idx])))
    cs = sorted(est["cands"], key=lambda k: vt[k][0])
    cen = cs[len(cs) // 2]
    h = (vt[cs[-1]][0] - vt[cs[0]][0]) / 2
    s = vt[cen][1]
    return dict(d0=est["d"], E0=est["E0"], dt=vt[cen][0], Et=max(h, s), ht=h, st=s, K=est["K"], D0=est["D0"],
                c0=list(est["central"]), ct=list(cen), cands=len(cs))


# ---- held-out points (leave-one-out and forward) --------------------------------------------------------------------
def held_prep(L, rel, i, keep):
    Lk = [L[j] for j in keep]
    rk = [rel[j] for j in keep]
    OT = {}
    Ok = ladder_ops(Lk, [arb(1) / a(r) for r in rk], Dt=L[i], OT=OT)
    return dict(i=i, Di=L[i], keep=list(keep), Lk=Lk, rk=rk, O=Ok, OT=OT)


def held_z(h, TP, sigma, z, rel):
    """planted: z_i = (y_i - prediction) / sd of the rule run on the kept points (as `ladder_fit.loo_planted`); None
    when the run quotes nothing"""
    i, keep = h["i"], h["keep"]
    zk, rk = z[keep], rel[keep]
    est = select(recs_from(h["O"], {k: (v[0], v[2]) for k, v in TP.items()}, sigma, zk, rk), h["Lk"])
    if est is None:
        return None
    key = est["central"]
    idx = h["O"][key][0]
    gtf = h["OT"][key][1]
    dev = -TP[key][1] / sigma + rel[i] * z[i] - float(gtf @ (rk[idx] * zk[idx]))
    k1 = (key[0], key[1], key[2] + 1)
    tr = 0.0
    if k1 in h["OT"]:
        g1 = h["OT"][k1][1]
        tr = dev - (-TP[k1][1] / sigma + rel[i] * z[i] - float(g1 @ (rk[idx] * zk[idx])))
    sd = math.sqrt(rel[i] ** 2 + float(np.sum((gtf * rk[idx]) ** 2)) + tr ** 2)
    return dev / sd


def held_real(h, ys, sig, detail=False):
    """real: the same z for the data ys (arb list), sig floats; detail gives (z, prediction, sd) instead"""
    i, keep = h["i"], h["keep"]
    yi = [ys[j] for j in keep]
    est = select(real_recs(h["Lk"], yi, h["rk"], O=h["O"]), h["Lk"])
    if est is None:
        return None
    key = est["central"]
    idx = h["O"][key][0]
    gt = h["OT"][key][0]
    pred = sum((gt[k] * yi[j] for k, j in enumerate(idx)), arb(0))
    k1 = (key[0], key[1], key[2] + 1)
    tr = 0.0
    if k1 in h["OT"]:
        tr = float(sum((h["OT"][k1][0][k] * yi[j] for k, j in enumerate(idx)), arb(0)) - pred)
    sd = math.sqrt(sig[i] ** 2 + sum(float(gt[k]) ** 2 * h["rk"][j] ** 2 for k, j in enumerate(idx)) + tr ** 2)
    z = float(ys[i] - pred) / sd
    return (z, pred, sd) if detail else z


# ---- drop-one move of Delta(Dt) -------------------------------------------------------------------------------------
def drop_prep(L, sig, j, Dt, wf):
    """the rule's operators for the ladder without point j (weights wf(sig_i)), the fits evaluated at Dt"""
    keep = [i for i in range(len(L)) if i != j]
    Lk = [L[i] for i in keep]
    sk = [sig[i] for i in keep]
    OT = {}
    Ok = ladder_ops(Lk, [wf(x) for x in sk], Dt=Dt, OT=OT)
    return dict(j=j, Dj=L[j], keep=keep, Lk=Lk, sk=sk, O=Ok, OT=OT)


def real_valt(Lk, yk, sk, O, OT):
    """the value at Dt the rule gives for the data yk (the median of the candidates' values, as `Real.evaluate`); None
    when nothing is quoted"""
    est = select(real_recs(Lk, yk, sk, O=O), Lk)
    if est is None:
        return None
    vt = {k: sum((OT[k][0][i] * yk[j] for i, j in enumerate(O[k][0])), arb(0)) for k in est["cands"]}
    cs = sorted(est["cands"], key=lambda k: float(vt[k] - vt[est["cands"][0]]))
    return vt[cs[len(cs) // 2]]


def ceil2(x):
    """x rounded up to two significant figures"""
    e = math.floor(math.log10(x))
    u = 10.0 ** (e - 1)
    return float("%.6g" % (math.ceil(x / u - 1e-9) * u))


def cmd_dropbar():
    """the bar of the drop-one move check, per point D_i >= 896: m_i = (Delta_t without point i - Delta_t) / E, E = Ft
    max(h, s) of the whole-ladder quote; q_(i,k) the 99.9th percentile of |m_i| over the unshifted Gaussian seeds of truth
    k; B_i = the largest over the truths, rounded up to two significant figures"""
    lk = args.get("ladder", "x20")
    seeds = rng(args.get("seeds", "101:2100"))
    sg = float(args.get("sigma", "1e-25"))
    Dt = float(args.get("Dt", "1e6"))
    Ft = json.load(open(args["cal"]))["ladders"][lk]["Ft"]
    L, rel = LADS[lk]
    relv = np.array(rel)
    t0 = time.time()
    OT = {}
    O = ladder_ops(L, [arb(1) / a(r) for r in rel], Dt=Dt, OT=OT)
    TPs = {k: tparts(O, OT, L, k, rel, Dt) for k in TRUTHS}
    pts = [i for i, d in enumerate(L) if d >= DMIN2]
    dps = {i: drop_prep(L, rel, i, Dt, lambda r: arb(1) / a(r)) for i in pts}
    DTP = {(i, k): tparts(dps[i]["O"], dps[i]["OT"], dps[i]["Lk"], k, dps[i]["sk"], Dt) for i in pts for k in TRUTHS}
    print("ladder %s: %d points, drop-one at %s; Ft %.4f; %d seeds %d-%d; sigma_i = rel_i x %.0e; ops built (%.0f s)" % (
        lk, len(L), ", ".join("%g" % L[i] for i in pts), Ft, len(seeds), seeds[0], seeds[-1], sg, time.time() - t0), flush=True)
    Z, names = patterns(L, seeds)
    ns = len(seeds)
    out = {"ladder": lk, "D": L, "rel": rel, "sigma": sg, "Ft": Ft, "seeds": [seeds[0], seeds[-1]], "rule": RULE,
           "points": [L[i] for i in pts], "truths": {}}
    for k in TRUTHS:
        mcols, nq = [], 0
        for c in range(ns):
            z = Z[:, c].copy()
            q = quote(O, OT, TPs[k], sg, z, relv, L)
            if q is None:
                mcols.append(None)
                nq += 1
                continue
            E = Ft * q["Et"]
            row = []
            for i in pts:
                dp = dps[i]
                qd = quote(dp["O"], dp["OT"], DTP[(i, k)], sg, z[dp["keep"]].copy(), relv[dp["keep"]], dp["Lk"])
                row.append(None if qd is None else (qd["dt"] - q["dt"]) / E)
            mcols.append(row)
            if (c + 1) % 200 == 0:
                print("  %s: %d columns (%.0f s)" % (k, c + 1, time.time() - t0), flush=True)
        per = []
        for pi, i in enumerate(pts):
            v = [abs(r[pi]) for r in mcols if r is not None and r[pi] is not None]
            half = ns // 2
            vh = [[abs(r[pi]) for r in mcols[a_:b_] if r is not None and r[pi] is not None] for a_, b_ in ((0, half), (half, ns))]
            per.append(dict(D=L[i], counted=len(v), unquoted=sum(1 for r in mcols if r is not None and r[pi] is None),
                            q999=pct999(v), q999_half=[pct999(x) for x in vh], med=sorted(v)[len(v) // 2] if v else None,
                            max=max(v) if v else None))
        out["truths"][k] = dict(n=ns, no_quote=nq, per_point=per, m=[None if r is None else [None if x is None else round(x, 6) for x in r]
                                                                 for r in mcols])
        print("%s %s: whole-ladder no quote %d; q99.9 by point: %s (%.0f s)" % (
            lk, k, nq, ", ".join("%g %.3f" % (p_["D"], p_["q999"]) for p_ in per), time.time() - t0), flush=True)
        if "out" in args:
            json.dump(out, open(args["out"], "w"))
    bars = {}
    for pi, i in enumerate(pts):
        bars["%g" % L[i]] = ceil2(max(out["truths"][k]["per_point"][pi]["q999"] for k in TRUTHS))
    out["bars"] = bars
    fw, fwu, perpt = {}, {}, {}
    for k in TRUTHS:
        rows = [r for r in out["truths"][k]["m"] if r is not None]
        fw[k] = sum(1 for r in rows if any(x is not None and abs(x) > bars["%g" % L[i]] for x, i in zip(r, pts)))
        fwu[k] = sum(1 for r in rows if any((x is None) or abs(x) > bars["%g" % L[i]] for x, i in zip(r, pts)))
        perpt[k] = [sum(1 for r in rows if r[pi] is not None and abs(r[pi]) > bars["%g" % L[i]]) for pi, i in enumerate(pts)]
        out["truths"][k]["family_exceed"], out["truths"][k]["family_exceed_or_unquoted"] = fw[k], fwu[k]
        out["truths"][k]["exceed_by_point"] = perpt[k]
        out["truths"][k]["quoted_seeds"] = len(rows)
    print("bars of %s (units of E): %s" % (lk, ", ".join("%s %.3g" % kv for kv in bars.items())), flush=True)
    for k in TRUTHS:
        print("  %s: seeds with some |m_i| > B_i: %d of %d (or a drop-one fit unquoted: %d); per point: %s" % (
            k, fw[k], out["truths"][k]["quoted_seeds"], fwu[k], ", ".join("%d" % x for x in perpt[k])), flush=True)
    if "out" in args:
        json.dump(out, open(args["out"], "w"))


def cmd_ecal():
    """the bars of the E-inflation check and of the forward z, on the unshifted Gaussian seeds of each truth. E = Ft
    max(h, s) of the whole-ladder quote; E_ref = the median of E over the quoted seeds of all truths pooled; R = E / E_ref;
    B_E = the largest over the truths of the 99.9th percentile of R. The forward z of the points D_i >= --fwdmin (each from
    the points below, `held_z`): B_i = the largest over the truths of the 99.9th percentile of |z_i| over the seeds whose
    forward fit runs; a forward fit that quotes nothing is counted apart. Both bars are rounded up to two significant
    figures. Every seed's E and forward z are kept (a seed without a whole-ladder quote has E None)"""
    lk = args.get("ladder", "x20")
    seeds = rng(args.get("seeds", "101:2100"))
    sg = float(args.get("sigma", "1e-25"))
    Dt = float(args.get("Dt", "1e6"))
    fmin = float(args.get("fwdmin", "4000"))
    mincount = int(args.get("mincount", "1000"))           # a truth sets a point's forward bar only with this many fits run
    Ft = json.load(open(args["cal"]))["ladders"][lk]["Ft"]
    L, rel = LADS[lk]
    relv = np.array(rel)
    t0 = time.time()
    OT = {}
    O = ladder_ops(L, [arb(1) / a(r) for r in rel], Dt=Dt, OT=OT)
    TPs = {k: tparts(O, OT, L, k, rel, Dt) for k in TRUTHS}
    fi = [i for i, d in enumerate(L) if d >= fmin and i >= RULE["NMIN"]]
    hs = [held_prep(L, rel, i, list(range(i))) for i in fi]
    HTP = {(i, k): tparts(h["O"], h["OT"], h["Lk"], k, h["rk"], h["Di"]) for i, h in zip(fi, hs) for k in TRUTHS}
    print("ladder %s: %d points, forward at %s; Ft %.4f; %d seeds %d-%d; sigma_i = rel_i x %.0e; ops built (%.0f s)" % (
        lk, len(L), ", ".join("%g" % L[i] for i in fi), Ft, len(seeds), seeds[0], seeds[-1], sg, time.time() - t0), flush=True)
    Z, names = patterns(L, seeds)
    ns = len(seeds)
    out = {"ladder": lk, "D": L, "rel": rel, "sigma": sg, "Ft": Ft, "seeds": [seeds[0], seeds[-1]], "rule": RULE,
           "fwd_points": [L[i] for i in fi], "truths": {}}
    cols = {}
    for k in TRUTHS:
        cols[k] = []
        for c in range(ns):
            z = Z[:, c].copy()
            q = quote(O, OT, TPs[k], sg, z, relv, L)
            fz = []
            for i, h in zip(fi, hs):
                zz = held_z(h, HTP[(i, k)], sg, z, relv)
                fz.append(None if zz is None else abs(zz))
            cols[k].append(dict(E=None if q is None else Ft * q["Et"], fz=fz))
            if (c + 1) % 200 == 0:
                print("  %s: %d columns (%.0f s)" % (k, c + 1, time.time() - t0), flush=True)
        out["truths"][k] = dict(n=ns, cols=cols[k])
        if "out" in args:
            json.dump(out, open(args["out"], "w"))
    allE = sorted(c["E"] for k in TRUTHS for c in cols[k] if c["E"] is not None)
    Eref = allE[len(allE) // 2]
    out["Eref"] = Eref
    half = ns // 2
    for k in TRUTHS:
        g = cols[k]
        R = [c["E"] / Eref for c in g if c["E"] is not None]
        Rh = [[c["E"] / Eref for c in g[a_:b_] if c["E"] is not None] for a_, b_ in ((0, half), (half, ns))]
        t = out["truths"][k]
        t["no_quote"] = ns - len(R)
        t["E"] = dict(counted=len(R), med=sorted(R)[len(R) // 2], q999=pct999(R), q999_half=[pct999(x) for x in Rh], max=max(R),
                      Emed=sorted(c["E"] for c in g if c["E"] is not None)[len(R) // 2])
        per = []
        for pi, i in enumerate(fi):
            v = [c["fz"][pi] for c in g if c["E"] is not None and c["fz"][pi] is not None]
            vh = [[c["fz"][pi] for c in g[a_:b_] if c["E"] is not None and c["fz"][pi] is not None] for a_, b_ in ((0, half), (half, ns))]
            per.append(dict(D=L[i], counted=len(v), unrun=sum(1 for c in g if c["E"] is not None and c["fz"][pi] is None),
                            q999=pct999(v), q999_half=[pct999(x) for x in vh], med=sorted(v)[len(v) // 2] if v else None,
                            max=max(v) if v else None))
        t["fwd"] = per
        print("%s %s: whole-ladder no quote %d; E / E_ref median %.3f q99.9 %.3f (halves %.3f %.3f) max %.2f; forward q99.9 by "
              "point: %s; unrun: %s (%.0f s)" % (
                  lk, k, t["no_quote"], t["E"]["med"], t["E"]["q999"], t["E"]["q999_half"][0], t["E"]["q999_half"][1], t["E"]["max"],
                  ", ".join("%g %.3f" % (p_["D"], p_["q999"]) for p_ in per), ", ".join("%g %d" % (p_["D"], p_["unrun"]) for p_ in per),
                  time.time() - t0), flush=True)
    out["E_bar"] = ceil2(max(out["truths"][k]["E"]["q999"] for k in TRUTHS))
    fb, binding, uncal = {}, {}, []
    for pi, i in enumerate(fi):
        ok = [k for k in TRUTHS if out["truths"][k]["fwd"][pi]["counted"] >= mincount]
        if ok:
            kb = max(ok, key=lambda k: out["truths"][k]["fwd"][pi]["q999"])
            fb["%g" % L[i]] = ceil2(out["truths"][kb]["fwd"][pi]["q999"])
            binding["%g" % L[i]] = kb
        else:
            fb["%g" % L[i]] = ZLOO                         # no truth runs often enough: the old bar, marked uncalibrated
            uncal.append(L[i])
    out["fwd_bars"], out["fwd_binding"], out["fwd_uncalibrated"], out["mincount"] = fb, binding, uncal, mincount
    for k in TRUTHS:
        t = out["truths"][k]
        rows = [c for c in cols[k] if c["E"] is not None]
        t["e_exceed"] = sum(1 for c in rows if c["E"] / Eref > out["E_bar"])
        t["fwd_exceed"] = sum(1 for c in rows if any(x is not None and x > fb["%g" % L[i]] for x, i in zip(c["fz"], fi)))
        t["any_exceed"] = sum(1 for c in rows if c["E"] / Eref > out["E_bar"]
                              or any(x is not None and x > fb["%g" % L[i]] for x, i in zip(c["fz"], fi)))
        t["fwd_exceed_by_point"] = [sum(1 for c in rows if c["fz"][pi] is not None and c["fz"][pi] > fb["%g" % L[i]])
                                    for pi, i in enumerate(fi)]
        t["quoted_seeds"] = len(rows)
    print("E_ref %.4e; E bar B_E = %.3g (of E / E_ref); forward bars (binding truth): %s; uncalibrated points: %s; "
          "fits run per truth and point: %s" % (
              Eref, out["E_bar"], ", ".join("%s %.3g (%s)" % (d, b, binding.get(d, "-")) for d, b in fb.items()), uncal or "none",
              "; ".join("%s %s" % (k, "/".join("%d" % p_["counted"] for p_ in out["truths"][k]["fwd"])) for k in TRUTHS)), flush=True)
    for k in TRUTHS:
        t = out["truths"][k]
        print("  %s: seeds with E / E_ref > B_E: %d of %d; with some forward |z_i| > B_i: %d; either: %d; by point: %s" % (
            k, t["e_exceed"], t["quoted_seeds"], t["fwd_exceed"], t["any_exceed"],
            ", ".join("%d" % x for x in t["fwd_exceed_by_point"])), flush=True)
    for f in (0.5, 0.25):
        ce = sum(1 for k in TRUTHS for c in cols[k] if c["E"] is not None and c["E"] / Eref > f * out["E_bar"])
        cf = sum(1 for k in TRUTHS for c in cols[k] if c["E"] is not None
                 and any(x is not None and x > f * fb["%g" % L[i]] for x, i in zip(c["fz"], fi)))
        print("control: bars x %.2f: seeds with E / E_ref above %d, with some forward |z_i| above %d (of %d)" % (
            f, ce, cf, sum(out["truths"][k]["quoted_seeds"] for k in TRUTHS)), flush=True)
    if "out" in args:
        json.dump(out, open(args["out"], "w"))


# ---- planted --------------------------------------------------------------------------------------------------------
def cmd_planted():
    lads = args.get("ladders", "x20,x21,x23,x24").split(",")
    cal = rng(args.get("calseeds", "1:20"))
    val = rng(args.get("valseeds", "21:40"))
    sg = float(args.get("sigma", "1e-25"))
    Dt = float(args.get("Dt", "1e6"))
    Dtruth = float(args.get("Dtruth", args.get("Dt", "1e6")))
    held_on = args.get("held", "0") != "0"
    out = {"rule": RULE, "sigma": sg, "Dt": Dt, "Dtruth": Dtruth, "calseeds": cal, "valseeds": val, "ladders": {}}
    t0 = time.time()
    for lk in lads:
        L, rel = LADS[lk]
        relv = np.array(rel)
        print("ladder %s: %d points, D %s; sigma_i = rel_i x %.0e; Dt %g, truth at %g" % (
            lk, len(L), ", ".join("%g" % d for d in L), sg, Dt, Dtruth), flush=True)
        OT = {}
        O = ladder_ops(L, [arb(1) / a(r) for r in rel], Dt=Dt, OT=OT)
        print("  ops built (%.0f s)" % (time.time() - t0), flush=True)
        Z, names = patterns(L, cal + val)
        ncal, nval = len(cal), len(val)
        icals = list(range(ncal)) + [len(names) - 3, len(names) - 2, len(names) - 1]
        ivals = list(range(ncal, ncal + nval))
        isys = [len(names) - 3, len(names) - 2, len(names) - 1]
        TPs = {k: tparts(O, OT, L, k, rel, Dtruth) for k in TRUTHS}
        res = {k: [quote(O, OT, TPs[k], sg, Z[:, c].copy(), relv, L) for c in range(Z.shape[1])] for k in TRUTHS}
        ratios0 = [abs(r["d0"]) / r["E0"] for k in CAL for c, r in enumerate(res[k]) if c in icals and r and r["E0"] > 0]
        # Ft is calibrated against the truth at Dt itself; --Dtruth moves only the truth the coverage is judged against
        rescal = res if Dtruth == Dt else {k: [quote(O, OT, tparts(O, OT, L, k, rel, Dt), sg, Z[:, c].copy(), relv, L)
                                               for c in range(Z.shape[1])] for k in CAL}
        ratiost = [abs(r["dt"]) / r["Et"] for k in CAL for c, r in enumerate(rescal[k]) if c in icals and r and r["Et"] > 0]
        F0, Ft = max([1.0] + ratios0), max([1.0] + ratiost)
        print("  F0 (x = 0) %.4f, Ft (Dt) %.4f; from %d calibration cases of %s" % (F0, Ft, len(ratiost), "+".join(CAL)),
              flush=True)
        rec = dict(D=L, rel=rel, F0=F0, Ft=Ft, ncal_cases=len(ratiost), truths={})
        for k in TRUTHS:
            rs = res[k]
            g = [r for c, r in enumerate(rs) if c < ncal + nval]
            q = [r for r in g if r]
            vq = [rs[c] for c in ivals]
            cov = sum(1 for r in vq if r and abs(r["dt"]) <= Ft * r["Et"])
            cov0 = sum(1 for r in vq if r and abs(r["d0"]) <= F0 * r["E0"])
            covtight = sum(1 for r in vq if r and abs(r["dt"]) <= 0.1 * Ft * r["Et"])
            sysr = [rs[c] for c in isys]
            sysok = all(r and abs(r["dt"]) <= Ft * r["Et"] for r in sysr)
            p1 = cov >= int(math.ceil(NQ * nval)) and sysok
            row = dict(quoted=len(q), nq=len(g), cov_val=cov, cov0_val=cov0, cov_tight_val=covtight, nval=nval,
                       sys_ok=sysok, P1=p1,
                       Et90=p90([Ft * r["Et"] for r in q]), err90=p90([abs(r["dt"]) for r in q]),
                       E090=p90([F0 * r["E0"] for r in q]), err090=p90([abs(r["d0"]) for r in q]),
                       ratio_max=max([abs(r["dt"]) / r["Et"] for r in q] or [float("nan")]),
                       K_med=sorted(r["K"] for r in q)[len(q) // 2] if q else None,
                       D0_med=sorted(r["D0"] for r in q)[len(q) // 2] if q else None,
                       cols=[None if r is None else {x: r[x] for x in ("d0", "E0", "dt", "Et", "ht", "st", "K", "D0")}
                             for r in rs])
            rec["truths"][k] = row
            print("  %s: quoted %2d/%d  covered %2d/%d (x=0: %2d)  sys %s  Et90 %.2e  err90 %.2e  (x=0: E90 %.2e err90 "
                  "%.2e)  tight %d  K* %s D0 %s  => P1 %s" % (
                      k, len(q), len(g), cov, nval, cov0, "ok" if sysok else "MISS", row["Et90"], row["err90"],
                      row["E090"], row["err090"], covtight, row["K_med"], "%g" % row["D0_med"] if q else "-",
                      "OK" if p1 else "BAD"), flush=True)
        if held_on:
            rec["held"] = planted_held(L, rel, relv, sg, Z, ivals, res, TPs, OT, O)
        out["ladders"][lk] = rec
        print("  done (%.0f s)" % (time.time() - t0), flush=True)
        if "out" in args:
            json.dump(out, open(args["out"], "w"), indent=1)
    print("summary: P1 per ladder and truth (covered of %d validation seeds; sys; E 90th percentile at Dt; |error| 90th)" %
          len(val))
    print("  %-5s %7s %7s  %s" % ("lad", "F0", "Ft", "  ".join("%-22s" % k for k in TRUTHS)))
    for lk, rec in out["ladders"].items():
        cells = ["%2d%s E %.1e e %.1e" % (t["cov_val"], "" if t["sys_ok"] else "!", t["Et90"], t["err90"])
                 for t in (rec["truths"][k] for k in TRUTHS)]
        print("  %-5s %7.3f %7.3f  %s" % (lk, rec["F0"], rec["Ft"], "  ".join("%-22s" % c for c in cells)))
    tight = [(lk, k) for lk, rec in out["ladders"].items() for k in TRUTHS if
             rec["truths"][k]["cov_tight_val"] < rec["truths"][k]["cov_val"]]
    print("control tight (E / 10): coverage falls in %d of %d cells" % (len(tight), len(out["ladders"]) * len(TRUTHS)))
    bad = [(lk, k) for lk, rec in out["ladders"].items() for k in TRUTHS if not rec["truths"][k]["P1"]]
    print("P1: %s" % ("OK in every cell" if not bad else "BAD in " + ", ".join("%s %s" % c for c in bad)))
    if "out" in args:
        json.dump(out, open(args["out"], "w"), indent=1)
    sys.exit(0 if not bad else 1)


def planted_held(L, rel, relv, sg, Z, ivals, res, TPs, OTfull, Ofull):
    """P5 planted: per truth and mode (loo: all others; fwd: the points below), the held points D >= 4000"""
    hold = [i for i, d in enumerate(L) if d >= float(args.get("heldmin", "4000"))]
    out = {}
    for mode in ("loo", "fwd"):
        hs = []
        for i in hold:
            keep = [j for j in range(len(L)) if j != i] if mode == "loo" else list(range(i))
            if len(keep) >= RULE["NMIN"]:
                hs.append(held_prep(L, rel, i, keep))
        print("  held (%s): %s" % (mode, ", ".join("%g" % h["Di"] for h in hs)), flush=True)
        for k in TRUTHS:
            zcols = {c: [] for c in ivals}
            maxz, unchecked, unby = {}, 0, {}
            for h in hs:
                TP = tparts(h["O"], h["OT"], h["Lk"], k, h["rk"], h["Di"])
                for c in ivals:
                    z = held_z(h, TP, sg, Z[:, c].copy(), np.array(rel))
                    if z is None:
                        unchecked += 1
                        unby["%g" % h["Di"]] = unby.get("%g" % h["Di"], 0) + 1
                    else:
                        zcols[c].append(z)
                        maxz[h["Di"]] = max(maxz.get(h["Di"], 0.0), abs(z))
            alarm = sum(1 for c in ivals if any(abs(z) > ZLOO for z in zcols[c]))
            allz = sorted(abs(z) for c in ivals for z in zcols[c])
            r = dict(alarm_cols=alarm, ncols=len(ivals), unchecked=unchecked, unchecked_by_D=unby, z_med=allz[len(allz) // 2] if allz else None,
                     z_max=allz[-1] if allz else None, maxz_by_D={"%g" % d: v for d, v in sorted(maxz.items())})
            out["%s %s" % (mode, k)] = r
            print("    %s %s: validation seeds with an alarm (|z| > %g) %d of %d; unchecked %d%s; |z| med %.2f max %.2f" % (
                mode, k, ZLOO, alarm, len(ivals), unchecked,
                " (of %d per point: %s)" % (len(ivals), ", ".join("%s: %d" % kv for kv in sorted(
                    unby.items(), key=lambda t: float(t[0])))) if unby else "",
                r["z_med"] or float("nan"), r["z_max"] or float("nan")), flush=True)
    return out


# ---- real -----------------------------------------------------------------------------------------------------------
class Real:
    """the records of one ladder: fits at x = 0 and at Dt, the held-out fits (computed once; the data enter later)"""

    def __init__(self, L, sig, Dt, fwd, dropB=None, ecal=None):
        self.L, self.sig, self.Dt = L, sig, Dt
        self.ecal = ecal                                    # the E-inflation bar and the forward bars (`ecal` run)
        w = [arb(1) / arb(s) for s in sig]
        self.OT = {}
        t0 = time.time()
        self.O = ladder_ops(L, w, Dt=Dt, OT=self.OT)
        print("  ops built (%.0f s)" % (time.time() - t0), flush=True)
        self.loo = [dict(i=i, Di=Di, keep=[j for j in range(len(L)) if j != i], Lk=Li, rk=ri, O=Oi, OT=OTi)
                    for i, Di, Li, ri, Oi, OTi in loo_ops(L, sig)]
        print("  leave-one-out ops built (%.0f s)" % (time.time() - t0), flush=True)
        self.fwd = [held_prep(L, sig, L.index(d), list(range(L.index(d)))) for d in fwd if L.index(d) >= RULE["NMIN"]]
        print("  forward ops built (%.0f s)" % (time.time() - t0), flush=True)
        self.drop = []
        if dropB:
            for j, d in enumerate(L):
                if d >= DMIN2:
                    self.drop.append(dict(drop_prep(L, sig, j, Dt, lambda x: arb(1) / arb(x)), B=dropB["%g" % d]))
            print("  drop-one ops built (%.0f s)" % (time.time() - t0), flush=True)

    def evaluate(self, ys, F0, Ft, held=True):
        L, sig = self.L, self.sig
        recs = real_recs(L, ys, sig, O=self.O)
        est = select(recs, L)
        if est is None:
            return dict(quoted=False)
        key = est["central"]
        cen = recs[key]
        vt = {k: sum((self.OT[k][0][i] * ys[j] for i, j in enumerate(self.O[k][0])), arb(0)) for k in est["cands"]}
        cs = sorted(est["cands"], key=lambda k: float(vt[k] - vt[est["cands"][0]]))
        cc = cs[len(cs) // 2]
        h = float(vt[cs[-1]] - vt[cs[0]]) / 2
        s = math.sqrt(sum(float(self.OT[cc][0][i]) ** 2 * sig[j] ** 2 for i, j in enumerate(self.O[cc][0])))
        out = dict(quoted=True, val0=cen["val"], valt=vt[cc], h0=est["h"], s0=est["s"], E0=F0 * est["E0"],
                   ht=h, st=s, Et=Ft * max(h, s), D0=est["D0"], central0=key, centralt=cc, cands=len(cs),
                   check1=max(abs(x) for x in cen["resid"]), spread_t=float(vt[cs[-1]] - vt[cs[0]]))
        if self.ecal:
            out["E_ratio"] = out["Et"] / self.ecal["Eref"]
        if held:
            zl = {}
            for hh in self.loo:
                if hh["Di"] >= est["D0"]:
                    zl[hh["Di"]] = held_real(hh, ys, sig)
            zf = {hh["Di"]: held_real(hh, ys, sig) for hh in self.fwd}
            out["loo"], out["fwd"] = zl, zf
            out["loo_max"] = max((abs(z) for d, z in zl.items() if z is not None and d >= DLOO), default=0.0)
            out["loo_unrun"] = [d for d, z in zl.items() if z is None and d >= DLOO]
            out["fwd_max"] = max((abs(z) for z in zf.values() if z is not None), default=0.0)
            out["fwd_unrun"] = [d for d, z in zf.items() if z is None]
            if self.ecal:                                   # the forward z against its calibrated bar B_i, per point
                fb = self.ecal["fwd_bars"]
                rf = {d: abs(z) / fb["%g" % d] for d, z in zf.items() if z is not None}
                out["fwd_ratio"] = max(rf.values(), default=0.0)
                out["fwd_at"] = max(rf, key=rf.get) if rf else None
            if self.drop:                                   # the drop-one move of Delta(Dt) in units of the fit's own E
                dm = {}
                for dp in self.drop:
                    v = real_valt(dp["Lk"], [ys[i] for i in dp["keep"]], dp["sk"], dp["O"], dp["OT"])
                    dm[dp["Dj"]] = None if v is None else float(v - vt[cc]) / out["Et"]
                out["drop"] = dm
                out["drop_unrun"] = [d for d, m in dm.items() if m is None]
                rat = {d: abs(m) / dp["B"] for (d, m), dp in zip(dm.items(), self.drop) if m is not None}
                out["drop_ratio"] = max(rat.values(), default=0.0)
                out["drop_at"] = max(rat, key=rat.get) if rat else None
        return out


def cmd_real():
    folders = [x for x in sys.argv[2:] if not x.startswith("--")]
    lk = args.get("ladder", "x20")
    Dt = float(args.get("Dt", "1e6"))
    if "cal" in args:
        c = json.load(open(args["cal"]))["ladders"][lk]
        F0, Ft = c["F0"], c["Ft"]
    else:
        F0, Ft = float(args["F0"]), float(args["Ft"])
    pts = {D: (v[0], v[1], v[3], v[2]) for D, v in full_points(folders).items()}
    for e in [x for x in args.get("extra", "").split(",") if x]:
        d, v, s = e.split(":")
        pts[float(d)] = (mp.mpf(v), float(s), "ESTIMATE (candidate point, not a ladder record)", "extra")
    for e in [x for x in args.get("bump", "").split(",") if x]:   # control: Delta of one point moved by an amount
        d, v = e.split(":")
        pts[float(d)] = (pts[float(d)][0] + mp.mpf(v),) + pts[float(d)][1:]
        print("MUTATION: D %s moved by %s" % (d, v))
    L = sorted(pts)
    ys = [a(pts[d][0]) for d in L]
    sig = [pts[d][1] for d in L]
    print("ladder %s: %d points; F0 %.4f Ft %.4f" % (lk, len(L), F0, Ft))
    for d in L:
        print("  D %-8g Delta %s sigma %.1e (%s)" % (d, mp.nstr(pts[d][0], 22), pts[d][1], pts[d][2]))
    fwd = [float(x) for x in args["fwd"].split(",")] if "fwd" in args else [d for d in L if d >= 4000.0]
    dropB = None
    if "dropbar" in args:
        db = json.load(open(args["dropbar"]))
        assert db["ladder"] == lk, "dropbar file is of another ladder"
        assert db["D"] == L, "dropbar file's ladder %s differs from this run's points" % db["ladder"]
        dropB = db["bars"]
    ecal = None
    if "ecal" in args:
        ec = json.load(open(args["ecal"]))
        assert ec["ladder"] == lk and ec["D"] == L, "ecal file is of another ladder or other points"
        assert sorted(float(d) for d in ec["fwd_bars"]) == sorted(d for d in fwd if L.index(d) >= RULE["NMIN"]), \
            "ecal file's forward points differ from this run's"
        ecal = dict(Eref=ec["Eref"], E_bar=ec["E_bar"], fwd_bars=ec["fwd_bars"])
    R = Real(L, sig, Dt, fwd, dropB, ecal)
    base = R.evaluate(ys, F0, Ft)
    ok = report(R, base, L, sig, F0, Ft)
    out = dict(ladder=lk, D=L, sigma=sig, F0=F0, Ft=Ft, Dt=Dt, Delta_inf=base["val0"].mid().str(26, radius=False),
               E0=base["E0"], Delta_t=base["valt"].mid().str(26, radius=False), Et=base["Et"], ht=base["ht"],
               st=base["st"], D0=base["D0"], central0=list(base["central0"]), centralt=list(base["centralt"]),
               check1=base["check1"], loo_max=base["loo_max"], loo={"%g" % d: z for d, z in base["loo"].items()},
               drop={"%g" % d: m for d, m in base.get("drop", {}).items()}, drop_bars=dropB,
               drop_ratio=base.get("drop_ratio"), ecal=ecal, E_ratio=base.get("E_ratio"), fwd_ratio=base.get("fwd_ratio"),
               fwd_at=base.get("fwd_at"),
               fwd={"%g" % d: z for d, z in base["fwd"].items()}, ok=ok,
               extra=[d for d in L if pts[d][3] == "extra"])
    out["fwd_detail"] = {}
    for hh in R.fwd:                                        # the forward prediction of each far point against its record
        dd = held_real(hh, ys, sig, True)
        if dd is None:
            continue
        z, pred, sd = dd
        diff = ys[hh["i"]] - pred
        out["fwd_detail"]["%g" % hh["Di"]] = dict(pred=pred.mid().str(22, radius=False), obs=ys[hh["i"]].mid().str(22, radius=False),
                                                  diff=float(diff), sd=sd, z=z, sigma_i=sig[hh["i"]])
        print("  forward D %-6g: predicted %s from the %d points below, observed %s, difference %+.2e, sd %.2e (record sigma "
              "%.1e), z %+.2f%s" % (hh["Di"], pred.mid().str(22, radius=False), len(hh["keep"]),
                                   ys[hh["i"]].mid().str(22, radius=False), float(diff), sd, sig[hh["i"]], z,
                                   "  [ESTIMATE]" if pts[hh["Di"]][3] == "extra" else ""))
    if "ref" in args:
        ref = json.load(open(args["ref"]))
        nd = len(ref["Delta_inf"].split(".")[1])                 # the record prints its digits truncated
        same = mp.mpf(out["Delta_inf"]) - mp.mpf(ref["Delta_inf"])
        dig = abs(same) < mp.mpf(10) ** (-nd) and abs(base["E0"] - ref["E"]) / ref["E"] < 5e-5
        print("P3: Delta_inf %s against the record's %s (%d decimals): difference %s; E0 %.4g against %.4g (relative "
              "%.1e): %s" % (out["Delta_inf"], ref["Delta_inf"], nd, mp.nstr(same, 3), base["E0"], ref["E"],
                             abs(base["E0"] - ref["E"]) / ref["E"], "OK" if dig else "BAD"))
        out["P3"] = dict(diff=mp.nstr(same, 5), E0=base["E0"], E_ref=ref["E"], ok=bool(dig))
        ok = ok and dig
    if "shift" in args:
        out["control"] = control(R, ys, sig, base, F0, Ft, float(args["shift"]), L)
    if "out" in args:
        json.dump(out, open(args["out"], "w"), indent=1, default=str)
    sys.exit(0 if ok else 1)


def report(R, r, L, sig, F0, Ft):
    if not r["quoted"]:
        print("no D0: nothing quoted")
        return False
    print("Delta_inf = %s +- %.2e (F0 %.3f x max(h %.2e, s %.2e)); D0 %g, central %s K %d; %d candidates" % (
        r["val0"].mid().str(26, radius=False), r["E0"], F0, r["h0"], r["s0"], r["D0"], r["central0"][0], r["central0"][2],
        r["cands"]))
    print("Delta(%g) = %s +- %.2e (Ft %.3f x max(h %.2e, s %.2e)); central %s K %d" % (
        R.Dt, r["valt"].mid().str(26, radius=False), r["Et"], Ft, r["ht"], r["st"], r["centralt"][0], r["centralt"][2]))
    v1 = "PASS" if r["check1"] <= 3.5 else "FAIL"
    print("  check 1: central fit's max |residual| %.2f sigma: %s" % (r["check1"], v1))
    print("  check 2 (leave-one-out, bar %g, read at D >= %g): %s; max %.2f: %s" % (
        ZB, max(DLOO, r["D0"]), ", ".join("%g: %s" % (d, "-" if z is None else "%+.2f" % z) for d, z in sorted(r["loo"].items())),
        r["loo_max"], "PASS" if r["loo_max"] <= ZB and not r["loo_unrun"] else "FAIL or NOT RUN %s" % r["loo_unrun"]))
    print("  forward (each point from those below, bar %g): %s; max %.2f: %s" % (
        ZLOO, ", ".join("%g: %s" % (d, "-" if z is None else "%+.2f" % z) for d, z in sorted(r["fwd"].items())),
        r["fwd_max"], "PASS" if r["fwd_max"] <= ZLOO and not r["fwd_unrun"] else "FAIL or NOT RUN %s" % r["fwd_unrun"]))
    eok = fok = True
    if R.ecal:
        eok = r["E_ratio"] <= R.ecal["E_bar"]
        print("  E inflation: E %.3e is %.3f of the median planted E %.3e, bar %g: %s" % (
            r["Et"], r["E_ratio"], R.ecal["Eref"], R.ecal["E_bar"], "PASS" if eok else "FAIL"))
        fok = r["fwd_ratio"] <= 1 and not r["fwd_unrun"]
        print("  forward z against its calibrated bars (z / B): %s; max %.3f at D %g, unrun %s: %s" % (
            ", ".join("%g: %s" % (d, "-" if z is None else "%+.2f / %s" % (z, R.ecal["fwd_bars"]["%g" % d]))
                      for d, z in sorted(r["fwd"].items())), r["fwd_ratio"], r["fwd_at"] or 0, r["fwd_unrun"] or "none",
            "PASS" if fok else "FAIL or NOT RUN"))
    dok = True
    if "drop" in r:
        dok = r["drop_ratio"] <= 1 and not r["drop_unrun"]
        print("  drop-one move of Delta(%g) in units of E, bar per point (m / B): %s; max m / B %.2f at D %g: %s" % (
            R.Dt, ", ".join("%g: %s" % (d, "-" if m is None else "%+.2f / %.2g" % (m, dp["B"]))
                            for (d, m), dp in zip(sorted(r["drop"].items()), sorted(R.drop, key=lambda q: q["Dj"]))),
            r["drop_ratio"], r["drop_at"] or 0, "PASS" if dok else "FAIL or NOT RUN %s" % r["drop_unrun"]))
    fwd_ok = fok if R.ecal else (r["fwd_max"] <= ZLOO and not r["fwd_unrun"])
    return r["check1"] <= 3.5 and r["loo_max"] <= ZB and not r["loo_unrun"] and fwd_ok and dok and eok


def control(R, ys, sig, base, F0, Ft, k, L):
    """P7: each point moved by +k and -k sigma. Class (first that applies): no quote; dropped (D0 above the point);
    check 1 (> 3.5); check 2 (some leave-one-out |z| > ZB, or one unrun); drop-one move (with --dropbar: some |m_i| > B_i,
    or one drop-one fit unquoted); moved only (Delta(Dt) moves by more than the
    unshifted E, no check fires); not fired. The forward check (bar ZLOO) is recorded and not part of the class.
    With --ecal the classes after drop-one move are: E inflation (E / E_ref > B_E); forward (some |z_i| > B_i, a forward
    fit that quotes nothing is recorded and not a fire); coverage miss (the move exceeds the shifted fit's own E, no
    check fires); covered. moved_only (against the unshifted E) and cov_miss (any case) stay in each row."""
    rows = []
    print("control: each point moved by +-%g sigma; class: no quote, dropped (D0 above the point), check 1 (> 3.5), "
          "check 2 (leave-one-out |z| > %g), moved only (Delta(Dt) moves by more than E = %.2e), not fired" % (
              k, ZB, base["Et"]), flush=True)
    for i, d in enumerate(L):
        for sgn in (1, -1):
            y2 = list(ys)
            y2[i] = y2[i] + a(mp.mpf(sgn * k * sig[i]))
            r = R.evaluate(y2, F0, Ft)
            row = dict(D=d, sign=sgn)
            if not r["quoted"]:
                row.update(cls="no quote", fired=["no quote"], move=None)
            else:
                mv = float(r["valt"] - base["valt"])
                fl = []
                if r["D0"] > d:
                    fl.append("dropped (D0 %g)" % r["D0"])
                if r["check1"] > 3.5:
                    fl.append("check1 %.1f" % r["check1"])
                if r["loo_max"] > ZB:
                    fl.append("loo %.1f" % r["loo_max"])
                if r["loo_unrun"]:
                    fl.append("loo unrun")
                dfire = "drop" in r and (r["drop_ratio"] > 1 or bool(r["drop_unrun"]))
                if dfire:
                    fl.append("drop-one %s at D %g" % ("unrun" if r["drop_unrun"] else "%.1f B" % r["drop_ratio"],
                                                       (r["drop_unrun"] or [r["drop_at"]])[0]))
                efire = bool(R.ecal) and r["E_ratio"] > R.ecal["E_bar"]
                ffire = bool(R.ecal) and r["fwd_ratio"] > 1
                if efire:
                    fl.append("E inflation %.1f x bar" % (r["E_ratio"] / R.ecal["E_bar"]))
                if ffire:
                    fl.append("forward %.1f x bar at D %g" % (r["fwd_ratio"], r["fwd_at"]))
                by_check = list(fl)
                if abs(mv) > base["Et"]:
                    fl.append("moved %.1f E" % (abs(mv) / base["Et"]))
                if R.ecal:
                    tail = ("E inflation" if efire else "forward" if ffire else
                            "coverage miss" if abs(mv) > r["Et"] else "covered")
                else:
                    tail = "moved only" if abs(mv) > base["Et"] else "not fired"
                cls = ("dropped" if r["D0"] > d else "check 1" if r["check1"] > 3.5 else
                       "check 2" if (r["loo_max"] > ZB or r["loo_unrun"]) else "drop-one move" if dfire else tail)
                row.update(cls=cls, fired=fl, by_check=by_check, move=mv, move_in_E=mv / base["Et"],
                           loo_max=r["loo_max"], fwd_max=r["fwd_max"], fwd_fire=bool(r["fwd_max"] > ZLOO or r["fwd_unrun"]),
                           check1=r["check1"], D0=r["D0"], Et_shift=r["Et"], ht_shift=r["ht"], st_shift=r["st"],
                           move_in_Es=mv / r["Et"], cov_miss=bool(abs(mv) > r["Et"]),
                           moved_only=bool(abs(mv) > base["Et"] and not by_check))
                if R.ecal:
                    row.update(E_ratio=r["E_ratio"], E_fire=efire, fwd_ratio=r["fwd_ratio"], fwd_at=r["fwd_at"],
                               fwd_fire_cal=ffire, fwd_unrun=r["fwd_unrun"], fwd_z={"%g" % d: z for d, z in r["fwd"].items()})
                if "drop" in r:
                    row.update(drop_ratio=r["drop_ratio"], drop_at=r["drop_at"], drop_unrun=r["drop_unrun"],
                               drop={"%g" % d: m for d, m in r["drop"].items()})
            rows.append(row)
            print("  D %-8g %+d: %-10s %s%s" % (d, sgn, row["cls"], "; ".join(row["fired"]),
                                              "" if row.get("move") is None else "  (move %+.2f E, check 1 %.2f, loo max "
                                              "%.2f, fwd max %.2f, E shifted/unshifted %.2f%s)" % (
                                                  row["move_in_E"], row["check1"], row["loo_max"], row["fwd_max"],
                                                  row["Et_shift"] / base["Et"],
                                                  "" if "drop_ratio" not in row else ", drop-one max m/B %.2f at D %g" % (
                                                      row["drop_ratio"], row["drop_at"] or 0))), flush=True)
    nf = [r for r in rows if r["cls"] in ("not fired", "coverage miss")]
    names = ("no quote", "dropped", "check 1", "check 2", "drop-one move") + (
        ("E inflation", "forward", "coverage miss", "covered") if R.ecal else ("moved only", "not fired"))
    cnt = {c: sum(1 for r in rows if r["cls"] == c) for c in names}
    print("control: %s" % ", ".join("%s %d" % kv for kv in cnt.items()) + " of %d cases; %s: %s" % (
        len(rows), "coverage misses" if R.ecal else "not fired", ", ".join("%g %+d" % (r["D"], r["sign"]) for r in nf) or "none"))
    return dict(k=k, bar=ZB, dmin=DLOO, cases=rows, not_fired=len(nf), classes=cnt)


# ---- the leave-one-out bar ------------------------------------------------------------------------------------------
def pct999(v):
    """the 99.9th percentile of the sample v: the ceil(0.999 n)-th smallest (integer arithmetic)"""
    v = sorted(v)
    return v[min(len(v) - 1, (len(v) * 999 + 999) // 1000 - 1)] if v else float("nan")


def loo_stats(L, cols, dmin):
    """over the Gaussian columns (dicts with quoted, D0, z: |z| of the point i or None when below D0 or unrun, and
    unrun: its indices): M = the largest |z| over the points with D_i >= max(D0, dmin); a column counts when it is quoted
    and no point of that range is unrun"""
    ms, nq, nu = [], 0, 0
    for r in cols:
        if not r["quoted"]:
            nq += 1
            continue
        rng_ = [i for i, d in enumerate(L) if d >= max(r["D0"], dmin)]
        if any(i in r["unrun"] for i in rng_):
            nu += 1
            continue
        v = [r["z"][i] for i in rng_ if r["z"][i] is not None]
        ms.append(max(v) if v else 0.0)
    return ms, nq, nu


def cmd_loobar():
    """the calibrated bar of check 2: per truth, the distribution over Gaussian seeds with no shift of M = the largest
    leave-one-out |z| over the points with D_i >= D0 of that seed's selection (and M896, over those with D_i >= 896); a
    bar is the largest 99.9th percentile over the truths, rounded up to 0.1"""
    lk = args.get("ladder", "x20")
    seeds = rng(args.get("seeds", "101:2100"))
    sg = float(args.get("sigma", "1e-25"))
    Dt = float(args.get("Dt", "1e6"))
    L, rel = LADS[lk]
    relv = np.array(rel)
    t0 = time.time()
    OT = {}
    O = ladder_ops(L, [arb(1) / a(r) for r in rel], Dt=Dt, OT=OT)
    TPs = {k: tparts(O, OT, L, k, rel, Dt) for k in TRUTHS}
    hs = [held_prep(L, rel, i, [j for j in range(len(L)) if j != i]) for i in range(len(L))]
    HTP = {(i, k): tparts(h["O"], h["OT"], h["Lk"], k, h["rk"], h["Di"]) for i, h in enumerate(hs) for k in TRUTHS}
    print("ladder %s: %d points; %d seeds %d-%d; sigma_i = rel_i x %.0e; ops built (%.0f s)" % (
        lk, len(L), len(seeds), seeds[0], seeds[-1], sg, time.time() - t0), flush=True)
    Z, names = patterns(L, seeds)
    ns = len(seeds)
    out = {"ladder": lk, "D": L, "rel": rel, "sigma": sg, "seeds": [seeds[0], seeds[-1]], "rule": RULE, "dmin2": DMIN2,
           "truths": {}}
    for k in TRUTHS:
        cols = []
        for c in range(Z.shape[1]):
            z = Z[:, c].copy()
            q = quote(O, OT, TPs[k], sg, z, relv, L)
            if q is None:
                cols.append(dict(name=names[c], quoted=False))
                continue
            zl, unrun = [None] * len(L), []
            for i, h in enumerate(hs):
                if L[i] >= q["D0"]:
                    zz = held_z(h, HTP[(i, k)], sg, z, relv)
                    if zz is None:
                        unrun.append(i)
                    else:
                        zl[i] = round(abs(zz), 5)
            cols.append(dict(name=names[c], quoted=True, D0=q["D0"], z=zl, unrun=unrun))
            if (c + 1) % 200 == 0:
                print("  %s: %d columns (%.0f s)" % (k, c + 1, time.time() - t0), flush=True)
        g = cols[:ns]
        row = dict(n=ns, cols=cols)
        for tag, dmin in (("all", 0.0), ("d896", DMIN2)):
            ok, nq, nu = loo_stats(L, g, dmin)
            half = ns // 2
            okh = [loo_stats(L, g[a_:b_], dmin)[0] for a_, b_ in ((0, half), (half, ns))]
            row[tag] = dict(counted=len(ok), no_quote=nq, unrun=nu, q999=pct999(ok), q999_half=[pct999(x) for x in okh],
                            med=sorted(ok)[len(ok) // 2] if ok else None, max=max(ok) if ok else None,
                            above10=sum(1 for x in ok if x > ZLOO), M=ok)
            print("%s %s [%s]: counted %d of %d (no quote %d, unrun %d); M median %.2f, q99.9 %.3f (halves %.3f %.3f), max "
                  "%.2f, above 10: %d (%.0f s)" % (lk, k, tag, len(ok), ns, nq, nu, row[tag]["med"], row[tag]["q999"],
                                                   row[tag]["q999_half"][0], row[tag]["q999_half"][1], row[tag]["max"],
                                                   row[tag]["above10"], time.time() - t0), flush=True)
        out["truths"][k] = row
        if "out" in args:
            json.dump(out, open(args["out"], "w"))
    for tag in ("all", "d896"):
        qmax = max(t[tag]["q999"] for t in out["truths"].values())
        B = math.ceil(qmax * 10 - 1e-9) / 10
        for k, t in out["truths"].items():
            t[tag]["fa"] = sum(1 for x in t[tag]["M"] if x > B)
        out["bar_" + tag] = B
        print("bar [%s] of %s: max over truths of q99.9 = %.4f, rounded up to 0.1: B = %.1f; false alarms (M > B) per truth: "
              "%s" % (tag, lk, qmax, B, ", ".join("%s %d of %d" % (k, t[tag]["fa"], t[tag]["counted"])
                                                  for k, t in out["truths"].items())), flush=True)
    if "out" in args:
        json.dump(out, open(args["out"], "w"))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "planted":
        cmd_planted()
    elif cmd == "real":
        cmd_real()
    elif cmd == "loobar":
        cmd_loobar()
    elif cmd == "dropbar":
        cmd_dropbar()
    elif cmd == "ecal":
        cmd_ecal()
    else:
        raise SystemExit(__doc__)
