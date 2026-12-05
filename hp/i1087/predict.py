#!/usr/bin/env python3
"""#1087: the #1098 ladder fit's prediction of Delta at given D (default 263, 265.08, 267), with a bar calibrated on
planted truths at the same D and sigmas, fixed before the full solves there.

Each target is the exact decimal of its string, at 60 digits, as a direct solve at that D is made: not the double float(t), which differs by
up to half an ulp of t (i1087/band_check.py re-evaluates the band at both).

Rule: hp/ladder_fit.py's rule (select) on the real ladder records, unchanged. Its candidate fits (variable, D_min
level, K) are each evaluated at D_t in place of x = 0. Value: the lower middle of the candidates sorted by their value
at D_t; h_t half their range; s_t the central fit's propagated data error at D_t (1 sigma); E_t = F_t max(h_t, s_t).

F_t (planted): the same ladder (its D, sigma_i / sigma0 from the records' err_sum, sigma0 1e-25), the rule run as
ladder_fit.py planted runs it, truths T1-T3 (analytic in 1/n, the rule's hypothesis), seeds 1-20 and the three
systematic patterns; F_t is the largest |err_t| / max(h_t, s_t), floored at 1. T4 and T5 (exponentially small
contamination of the low points) are reported with the same F_t, not calibrated on: at D 263 T4's term is 4e-17,
which no fit through D >= 250 resolves, and the real fit's leave-one-out check passes at D 250 and 300 (#1098).

Checks (exit 1 if one fails): coverage of T1-T3 on seeds 21-40 >= 90% at F_t.
Controls (exit 1 if one does not fire):
  tight: E_t / 10; the validation coverage of T1-T3 must fall below 90% for at least one truth at each D_t.
  shift: the real D 300 record (--shift_record=D for another: a record far from the targets cannot move their prediction by
         E_t, so a run at D 2828 or 5657 names a record near it) moved by +10 E_t (E_t at the first target: the bar is set by
         the candidates' spread, about 1e5 sigma, so a shift of 30 sigma could not fire); the rule must quote nothing, or
         move D0, or move the prediction at every D_t by more than its E_t.

    cd hp && python3 i1087/predict.py RAW/I1098-mac-a/ladder_records [--targets=263,265.08,267] [--seeds=40]
        [--sigma0=1e-25] [--shift_record=300] [--out=PREFIX]      (writes PREFIX.json and PREFIX.csv)
"""
import csv
import json
import math
import os
import sys

HP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HP)
_argv = sys.argv
sys.argv = [_argv[0], "real"] + [a for a in _argv[1:] if a.startswith("--")]
import ladder_fit as LF  # noqa: E402
sys.argv = _argv

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
from flint import arb  # noqa: E402

OPT = dict(a.lstrip("-").split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
FOLDERS = [a for a in sys.argv[1:] if not a.startswith("--")]
TARGETS = [mp.mpf(t) for t in OPT.get("targets", "263,265.08,267").split(",")]
DSTR = {mp.nstr(mp.mpf(t), 10): t for t in OPT.get("targets", "263,265.08,267").split(",")}   # the target as written, for the csv
SEEDS = int(OPT.get("seeds", "40"))
SIGMA0 = float(OPT.get("sigma0", "1e-25"))
CALT = ("T1", "T2", "T3")


def ops_all(L, w):
    """the rule's fit operators (O) for the weights w (arb) and, per target, each fit's weights at D_t
    (OT[Dt][key] = (arb list, floats)). The real records take w = 1 / sigma_i (as ladder_fit.py real) and the planted
    ones w = 1 / rel_i (as ladder_fit.py planted): the residual projector annihilates only the fits weighted exactly
    as its own weights, so mixing the two, which differ by 1e-16 relative in float rounding, leaves 1e-16 of the truth
    in the residuals (1e9 sigma)"""
    O, OT = None, {}
    for Dt in TARGETS:
        OT[Dt] = {}
        o = LF.ladder_ops(L, w, Dt=Dt, OT=OT[Dt])
        O = O or o
    return O, OT


def at_target(cands, dt, gtf, idx_of, rel_sig):
    """central fit, h, s at one D_t from the candidates' values dt[key] as floats (differences from a common
    reference, so that they resolve 1e-25 where the values are of order 1)"""
    order = sorted(cands, key=lambda k: dt[k])
    cen = order[len(order) // 2]
    h = (dt[order[-1]] - dt[order[0]]) / 2
    idx = idx_of[cen]
    s = float(np.linalg.norm(gtf[cen] * rel_sig[idx]))
    return cen, h, s


def predict_real(L, ys, sig, O, OT):
    recs = LF.real_recs(L, ys, sig, O=O)
    est = LF.select(recs, L)
    if est is None:
        return None
    out = dict(D0=est["D0"], central_inf=list(est["central"]), cands=[list(c) for c in est["cands"]], at={})
    idx_of = {k: O[k][0] for k in est["cands"]}
    sg = np.array(sig)
    for Dt in TARGETS:
        vt = {k: sum((OT[Dt][k][0][i] * ys[j] for i, j in enumerate(idx_of[k])), arb(0)) for k in est["cands"]}
        ref = vt[est["cands"][0]]
        dt = {k: float(vt[k] - ref) for k in est["cands"]}
        gtf = {k: OT[Dt][k][1] for k in est["cands"]}
        cen, h, s = at_target(est["cands"], dt, gtf, idx_of, sg)
        out["at"][mp.nstr(Dt, 10)] = dict(value=vt[cen], h=h, s=s, central=list(cen),
                                          range=[min(dt.values()) - dt[cen], max(dt.values()) - dt[cen]],
                                          cands={"/".join(map(str, k)): dt[k] - dt[cen] for k in est["cands"]})
    return out


def planted(L, rel, O, OT):
    """per truth and D_t: the (err, h, s) of every noise column (None where nothing is quoted); O, OT built with
    weights 1 / rel"""
    rel = np.array(rel)
    cal_seeds, val_seeds = list(range(1, SEEDS // 2 + 1)), list(range(SEEDS // 2 + 1, SEEDS + 1))
    Z, names = LF.patterns(L, cal_seeds + val_seeds)
    res = {}
    for kind in LF.TRUTHS:
        TP = LF.truth_parts(O, L, kind, rel=list(rel))
        tv = [LF.a(LF.truth(kind, d)) for d in L]
        TPt = {}
        for Dt in TARGETS:
            tt = LF.a(LF.truth(kind, Dt))
            TPt[Dt] = {k: float(sum((OT[Dt][k][0][i] * tv[j] for i, j in enumerate(O[k][0])), arb(0)) - tt)
                       for k in O}
        cols = {Dt: [] for Dt in TARGETS}
        for c in range(Z.shape[1]):
            z = Z[:, c]
            est = LF.select(LF.recs_from(O, TP, SIGMA0, z, rel), L)
            for Dt in TARGETS:
                if est is None:
                    cols[Dt].append(None)
                    continue
                idx_of = {k: O[k][0] for k in est["cands"]}
                gtf = {k: OT[Dt][k][1] for k in est["cands"]}
                vt = {k: TPt[Dt][k] + SIGMA0 * float(gtf[k] @ (rel[idx_of[k]] * z[idx_of[k]])) for k in est["cands"]}
                cen, h, s = at_target(est["cands"], vt, gtf, idx_of, rel * SIGMA0)
                cols[Dt].append((vt[cen], h, s))
        res[kind] = cols
        print("  planted %s done" % kind, flush=True)
    ncal = len(cal_seeds)
    icals = list(range(ncal)) + [len(names) - 3, len(names) - 2, len(names) - 1]
    ivals = list(range(ncal, ncal + len(val_seeds)))
    return res, icals, ivals


def coverage(cols, ivals, F):
    q = [cols[i] for i in ivals if cols[i] is not None]
    if not q:
        return float("nan"), 0
    return sum(abs(v) <= F * max(h, s) for v, h, s in q) / len(q), len(q)


def main():
    pts = LF.full_points(FOLDERS)
    L = sorted(pts)
    ys = [LF.a(pts[d][0]) for d in L]
    sig = [pts[d][1] for d in L]
    print("ladder: %d records, D %s" % (len(L), ", ".join("%g" % d for d in L)), flush=True)
    O, OT = ops_all(L, [arb(1) / arb(x) for x in sig])
    real = predict_real(L, ys, sig, O, OT)
    if real is None:
        print("no D0: the rule quotes nothing on the real records")
        return 1
    print("rule on the real records: D0 %g, central (at x = 0) %s, %d candidates" % (
        real["D0"], real["central_inf"], len(real["cands"])), flush=True)
    rel = [x / SIGMA0 for x in sig]
    Op, OTp = ops_all(L, [arb(1) / LF.a(r) for r in rel])
    res, icals, ivals = planted(L, rel, Op, OTp)
    ok, fired_tight = True, True
    rows, out = [], dict(records=[pts[d][2] for d in L], D=L, sigma=sig, D0=real["D0"], cands=real["cands"],
                         sigma0=SIGMA0, seeds=SEEDS, targets={})
    for Dt in TARGETS:
        key = mp.nstr(Dt, 10)
        r = real["at"][key]
        ratios = [abs(c[0]) / max(c[1], c[2]) for kind in CALT for i, c in enumerate(res[kind][Dt])
                  if i in icals and c is not None and max(c[1], c[2]) > 0]
        F = max([1.0] + ratios)
        E = F * max(r["h"], r["s"])
        cov = {kind: coverage(res[kind][Dt], ivals, F) for kind in LF.TRUTHS}
        cov10 = {kind: coverage(res[kind][Dt], ivals, F / 10) for kind in CALT}
        quoted = {kind: sum(c is not None for c in res[kind][Dt]) / len(res[kind][Dt]) for kind in LF.TRUTHS}
        errmax = {kind: max((abs(c[0]) for c in res[kind][Dt] if c is not None), default=float("nan"))
                  for kind in LF.TRUTHS}
        chk = all(cov[k][0] >= 0.9 for k in CALT)
        tight = any(cov10[k][0] < 0.9 for k in CALT)
        ok = ok and chk
        fired_tight = fired_tight and tight
        val = r["value"].mid().str(40, radius=False)
        print("D %s: Delta_pred %s +- %.2e (F_t %.2f x max(h %.2e, s %.2e)); central %s; candidates' range "
              "%+.2e .. %+.2e" % (key, val, E, F, r["h"], r["s"], "/".join(map(str, r["central"])),
                                  r["range"][0], r["range"][1]), flush=True)
        print("    candidates less the central: " + ", ".join("%s %+.2e" % kv for kv in sorted(
            r["cands"].items(), key=lambda t: t[1])), flush=True)
        print("    planted: " + "; ".join("%s quoted %.0f%% cover %.0f%% (n %d) |err| max %.1e" % (
            k, 100 * quoted[k], 100 * cov[k][0], cov[k][1], errmax[k]) for k in LF.TRUTHS), flush=True)
        print("    check (T1-T3 cover >= 90%%): %s; control tight (F_t/10: %s): %s" % (
            "PASS" if chk else "FAIL", ", ".join("%s %.0f%%" % (k, 100 * cov10[k][0]) for k in CALT),
            "fired" if tight else "DID NOT FIRE"), flush=True)
        out["targets"][key] = dict(Delta=val, E=E, F=F, h=r["h"], s=r["s"], central=r["central"], range=r["range"],
                                   cover={k: cov[k][0] for k in LF.TRUTHS}, cover_tight={k: cov10[k][0] for k in CALT},
                                   quoted=quoted, err_max=errmax, check=chk, tight_fired=tight)
        rows.append(dict(D=key, D_str=DSTR[key], Delta_pred=val, E=E, F=F, h=r["h"], s=r["s"], D0=real["D0"],
                         central="/".join(map(str, r["central"])), n_cands=len(real["cands"]), n_records=len(L),
                         kind="ladder_fit prediction", err_kind="estimator (planted-calibrated, T1-T3)"))
    # control shift: the --shift_record record (D 300) moved by +10 E_t of the first target
    srec = float(OPT.get("shift_record", "300"))
    j = L.index(srec) if srec in L else len(L) // 2
    ys2 = list(ys)
    shift = 10 * out["targets"][mp.nstr(TARGETS[0], 10)]["E"]
    ys2[j] = ys2[j] + LF.a(mp.mpf(shift))
    sh = predict_real(L, ys2, sig, O, OT)
    if sh is None:
        fired_shift, why = True, "no quote"
    elif sh["D0"] != real["D0"]:
        fired_shift, why = True, "D0 %g -> %g" % (real["D0"], sh["D0"])
    else:
        mv = {k: abs(float(sh["at"][k]["value"] - real["at"][k]["value"])) for k in real["at"]}
        fired_shift = all(mv[k] > out["targets"][k]["E"] for k in mv)
        why = "prediction moved " + ", ".join("%s: %.2e (E %.2e)" % (k, mv[k], out["targets"][k]["E"]) for k in mv)
    print("control shift (D %g + %.1e): %s (%s)" % (L[j], shift, "fired" if fired_shift else
                                                              "DID NOT FIRE", why), flush=True)
    out.update(ok=ok, tight_fired=fired_tight, shift_fired=fired_shift, shift_why=why)
    if "out" in OPT:
        json.dump(out, open(OPT["out"] + ".json", "w"), indent=1, default=str)
        with open(OPT["out"] + ".csv", "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
    good = ok and fired_tight and fired_shift
    print("exit %d: checks %s, controls tight %s, shift %s" % (0 if good else 1, "PASS" if ok else "FAIL",
                                                               "fired" if fired_tight else "NOT FIRED",
                                                               "fired" if fired_shift else "NOT FIRED"))
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
