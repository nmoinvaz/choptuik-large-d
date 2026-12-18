#!/usr/bin/env python3
"""The real S_1 twins in the arc classes with the zero located (issue #705).

#702 (pade_twin_near.py zfit; notes/PADE_FAR_END.md 14) located the real series' zero by the l2 of the least-squares
kappa_* chord twin at M = 20 = n - 3, and found no chord twin of 20 terms with the zero there or with no zero factor.
#703 (pade_second_zero.py) quoted the arc classes' chi at 22 terms at that chord-located zero (513-539), but no arc twin
had its zero located in its own class. Here zfit and nozero run in the stepped-arc and smooth-arc classes of #684
(pade_twin_end.end_basis: P0, kappa_*, ex = beta - 1), with the zero located in each class by #702's locator.

Reused, unchanged:
  bases     pade_second_zero.zbasis: pade_twin_end.end_basis with the zero factor at a given zero, or none
  plants    pade_farend.FarPlant (arcjump for the stepped arc, arc for the smooth arc, chord2 for the chord) with
            pade_second_zero.rezero: the zero moved and c_m refitted to the real sigma_0..sigma_12 (M = 6, or 8)
  locator   pade_twin_near.locate_complex on log pade_twin_near.l2_fit (M = 20), from x_ref and from the target's
            [11/11] Pade zero (pade_twin_near.pade_zero), the lower l2 kept: #702's starts, rounds and stop rule
  fits, C1  pade_twin_size.scan: weights 1/err_k with the measured errors, M_min, M_lo, n = 23, fits at 150 digits
            checked at 250, C1 as amended at M = n (#672)
New: ClassZeroBasis, a class's moments kept at 150 digits with the zero factor applied per call (the locator's basis,
pade_twin_near.ZeroBasis for any class), locate_zero, which runs #702's zero branch of pade_twin_near.locate on it, and
the stages below.

    python3 pade_twin_arcz.py --selftest [--mutate=basis]
    python3 pade_twin_arcz.py control OUTDIR [--mutate=zero|locate] [--allow_unraw]
    python3 pade_twin_arcz.py real OUTDIR [--mutate=c1dup|locate] [--allow_unraw]      (reads OUTDIR/control.json;
                                                                                    c1dup also OUTDIR/real.json)

Exit 1 when a frozen control fails or a frozen rule forbids the real stage. Numerical evidence, not a bound.
"""
import json
import math
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pade_second_zero as sz                                          # noqa: E402

tn, te, tz, tc, F, pg, pp = sz.tn, sz.te, sz.tz, sz.tc, sz.F, sz.pg, sz.pp
N23 = tz.N23
NODES = pg.NODES
DPS_FIT, DPS_CHECK = tz.DPS_FIT, tz.DPS_CHECK
M_LOC, M_FIT = tn.M_LOC, tn.M_FIT   # the locator's l2 at 20 terms; a twin of at most 20 terms is short
CHI_C0 = tn.CHI_C0                  # 1e-30
Z1_DELTA, Z1_TOL = tn.Z1_DELTA, tn.Z1_TOL     # the planted zero at x_ref + 0.003 + 0.002i, found within 1e-4
TOL_R0 = 1e-8                       # R0: the chord locator reproduces #702's zfit zero
TOL_REF = 1e-6                      # R0 and C2z: chi at 22 terms against the stored value, relative
TOL_672 = 1e-3                      # C2: kstar against #672, relative
CLASSES = (("arc", "arcjump"), ("smooth", "arc"))      # judged: the stepped arc and the smooth arc
KIND = {"chord": "chord2", "arc": "arcjump", "smooth": "arc"}
PIECE = KIND
JUDGED = ("zfit", "nozero")
CONTEXT = ("kstar", "zchord", "zpade")
VARIANTS = JUDGED + CONTEXT
# I703-mac/control.json (raw-data repository, 3a52690): the real series' chi at 22 terms and l2 at 20 terms at ZLOC,
# #702's chord-located zero, in the kappa_* stepped-arc and smooth-arc bases ("real_ref", kstar/arc and kstar/smooth)
REF703 = {0.99: {"arc": (529.005234108722, 42787.616828291815), "smooth": (529.1303245278206, 41877.414480989806)},
          1.0: {"arc": (512.7072405005979, 36318.46403951887), "smooth": (513.3016788569955, 35572.28725976304)},
          1.01: {"arc": (537.2693793135951, 47418.74079645033), "smooth": (538.5767938786998, 46418.08504961299)}}
FROZEN = {                          # written before the control and real stages were first run (raw I705-mac/README.md)
    "classes": "judged: arc, the stepped arc of pade_farend.FarArc (w = 1, 2, 1, 2), and smooth, the same arc with "
               "w = 1; both from P0 to kappa_*, ex = beta - 1, exact moments (pade_twin_size.arc_moments), as #684's "
               "kstar. Reference: #702's chord class",
    "variants_judged": "per class and node: zfit, the zero factor at the zero located in that class by l2 at M = 20; "
                       "nozero, no zero factor",
    "variants_context": "kstar (the zero at x_ref, #672's twins), zchord (the zero at #702's chord-located zero ZLOC), "
                        "zpade (the zero at the real series' [11/11] Pade zero nearest x_ref); the judged variants with "
                        "the errors widened to the strings' rounding (#683); reported, not judged",
    "locator": "#702's (pade_twin_near.locate, zero branch) in the class's basis: log l2 of the least-squares twin at "
               "M = 20 minimised by Nelder-Mead in offsets z = centre + scale (p + iq), scale 0.01, rounds re-centred "
               "with scale / 100 until a round gains < 1e-3 or scale < 1e-20; from x_ref and from the target's [11/11] "
               "Pade zero, the lower l2 kept",
    "errors_sizes_C1": "#672's: measured rel_k (floor 1e-30), F = 1; M_min (least squares, chi <= 1), M_lo (l2 <= "
                       "sqrt(n)), n = 23, M = 6..23; 150 digits checked at 250; C1 amended at M = n, on every scan; if "
                       "C1 fires on real data the work stops",
    "Z1": "per class and node, the class's plant (arcjump, arc) with its zero at x_ref + 0.003 + 0.002i, c_m fitted to "
          "the real sigma_0..sigma_12: (a) refitted in its own basis at its own M, chi <= 1e-30; (b) the locator in the "
          "class, started as for zfit, returns the plant's zero within 1e-4",
    "C0": "per class and node, the class's plant of each non-located variant (nozero, kstar, zchord, zpade) refitted in "
          "the variant's basis at its own M: chi <= 1e-30. zfit: the same at its located zero, in the real stage; a "
          "failure there is reported and that class's zfit is not judged",
    "gate": "a class's real stage runs only if its Z1(a), Z1(b) and every C0 pass at every node",
    "R0": "the reference, in the real stage: the locator in the chord class returns #702's zfit zero (ZLOC, "
          "I702-mac/real.json) within 1e-8 at every node, and the chord zfit and nozero chi at 22 terms are within "
          "1e-6 relative of #702's. If R0 fails, the arc results are reported as a discrepancy and not judged",
    "C2": "kstar reproduces #672 in each class (M_min = 23, chi at 22 terms within 1e-3 relative of REF672), and zchord "
          "reproduces #703's chi at 22 terms at ZLOC within 1e-6 relative (REF703). A failure is a discrepancy, "
          "reported",
    "mutation_control": "--mutate=zero moves the zero of every basis that has one by +0.01: Z1(a) and every C0 with a "
                        "zero factor must fail, every C0 without one must pass (locators and scans skipped). "
                        "--mutate=locate makes the locator return its first start, x_ref, unsearched: Z1(b) must fail "
                        "at every node and class (C0 skipped). Each run exits 1",
    "mutation_real": "--mutate=c1dup (#672): column n - 1 of the 250-digit bases replaced by column n - 2, on every scan "
                     "of the real stage, zfit at the zeros located there (real.json): the amended C1 must fire on every "
                     "scan with M_min = n and pass on every scan with M_min < n. --mutate=locate: R0 with the locator "
                     "unsearched must fail at every node. Each run exits 1",
    "fits": "a (variant, class) fits if M_min <= 20 at all three nodes",
    "verdict": "per class: a short real twin with the zero located exists if zfit fits (with Z1 and its C0 passed); "
               "without a zero factor if nozero fits. If neither fits, the class has no twin of 20 terms with the "
               "zero located or removed. l2 at 20 terms / sqrt(23) at the located zero is reported: above 1, no "
               "20-term twin has chi <= 1 in that basis",
    "context": "chi at M = 20..22 and l2 at M = 20 per scan; the located zero against ZLOC and the Pade zero, and the two "
               "starts' agreement; Z1's plant in its class's kstar basis (x_ref)",
}


# ---------------------------------------------------------------- bases, plants and the locator
def zero_of(v, wf, located=None):
    """the variant's zero at node wf (None: no zero factor); zfit's is the located one"""
    with mp.workdps(pg.DPS_PLANT):
        if v == "nozero":
            return None
        if v == "kstar":
            return tn.xref(wf)
        if v == "zchord":
            return sz.zloc(wf)
        if v == "zpade":
            return mp.mpc(tn.pade_zero(tc.real_sig()[wf][:N23], complex(tn.xref(wf))))
        if v == "zfit" and located is not None:
            return mp.mpc(located)
    raise ValueError(f"no zero for {v}")


def parts(z):
    """the located zero to the plants' 60 digits, as two strings (real.json, reread by c1dup)"""
    with mp.workdps(pg.DPS_PLANT):
        return [mp.nstr(mp.re(z), pg.DPS_PLANT), mp.nstr(mp.im(z), pg.DPS_PLANT)]


def from_parts(p):
    with mp.workdps(pg.DPS_PLANT):
        return mp.mpc(mp.mpf(p[0]), mp.mpf(p[1]))


def basis(wf, cls, zero, dps, M=N23):
    """the class's kappa_* twin columns with the zero factor at zero (None: none), pade_second_zero.zbasis"""
    return sz.zbasis(wf, cls, te.kstar(wf), te.ex0(wf), dps, zero, M=M)


class ClassZeroBasis:
    """the moments of the class's kappa_* basis kept at DPS_FIT, with the zero factor applied per call (the locator).
    pade_twin_near.ZeroBasis in the chord class; mut basis: one moment times 1 + 1e-30 (the selftest's control)"""

    def __init__(self, wf, cls, M=M_LOC, mut=None):
        with mp.workdps(pg.DPS_PLANT):
            arc = F.FarArc(wf, "chord" if cls == "chord" else "arc", mp.mpc(te.kstar(wf)))
            ex = mp.mpc(te.ex0(wf))
        self.ex, self.pieces = ex, F.PIECES[PIECE[cls]]
        with mp.workdps(DPS_FIT):
            if cls == "chord":
                self.mom = tc.chord_moments(arc.P0, arc.P1, ex, M, N23 - 1)
            else:
                self.mom = tz.arc_moments(arc, ex, self.pieces, M, N23)
            if mut == "basis":
                self.mom[0][20] *= 1 + mp.mpf("1e-30")

    def cols(self, zero):
        with mp.workdps(pg.DPS_PLANT):
            pref = [mp.mpc(1)] if zero is None else pp.factor([mp.mpc(zero)])
        return tz.Cols(self.mom, pref, self.ex, DPS_FIT, self.pieces)


def locate_zero(wf, cls, sig, rel, mut=None, log=None):
    """the zero by l2 at M = 20 in the class's basis: pade_twin_near.locate's zero branch with ClassZeroBasis"""
    zb = ClassZeroBasis(wf, cls)

    def f(z):
        return math.log(tn.l2_fit(zb.cols(z), sig, rel))
    starts = [("x_ref", tn.xref(wf)), ("pade", mp.mpc(tn.pade_zero(sig, complex(tn.xref(wf)))))]
    out = {"class": cls, "starts": []}
    if mut == "locate":                 # the control's mutation: the first start, unsearched
        z0 = starts[0][1]
        out.update({"value": z0, "value_str": mp.nstr(z0, 40), "log_l2": f(z0), "start": starts[0][0],
                    "mutated": True, "spread": None})
        return out
    for lab, z0 in starts:
        z, v, rounds = tn.locate_complex(f, z0, log=log, label=f"{cls} zero from {lab}")
        out["starts"].append({"start": lab, "start_value": complex(z0), "value": z, "value_str": mp.nstr(z, 40),
                              "log_l2": v, "rounds": rounds})
    b = min(out["starts"], key=lambda r: r["log_l2"])
    with mp.workdps(pg.DPS_PLANT):
        spread = float(abs(out["starts"][0]["value"] - out["starts"][1]["value"]))
    out.update({"value": b["value"], "value_str": b["value_str"], "log_l2": b["log_l2"], "start": b["start"],
                "spread": spread})
    return out


def plant(wf, cls, zero, real_sig):
    """the class's plant with its zero factor at zero (None: none), c_m refitted to the real sigma_0..sigma_12"""
    pl = sz.rezero(F.FarPlant(wf, KIND[cls], real_sig), zero, real_sig)
    mp.mp.dps = pg.DPS_PLANT
    return pl


def c0(wf, cls, zero, real_sig, rel, mut=None):
    """the class's plant at zero refitted in the class's basis at zero (mut zero: the basis' zero + 0.01), own M"""
    pl = plant(wf, cls, zero, real_sig)
    zb = zero
    if mut == "zero" and zero is not None:
        with mp.workdps(pg.DPS_PLANT):
            zb = mp.mpc(zero) + mp.mpf("0.01")
    r = tz.row(basis(wf, cls, zb, DPS_FIT, M=pl.M), pl.sigma()[:N23], rel, N23, pl.M)
    return {"chi": r["chi"], "M_plant": pl.M, "fit_resid": max(pl.resid), "has_zero": zero is not None,
            "pass": r["chi"] <= CHI_C0}, pl


def summary(s):
    return {"M_min": s["M_min"], "M_lo": s["M_lo"], "C1_pass": s["C1_pass"], "precision": s["precision"],
            "chi": {r["M"]: r["chi"] for r in s["rows"]}, "l2": {r["M"]: r["l2"] for r in s["rows"]}}


def zstr(z):
    return "none" if z is None else mp.nstr(mp.mpc(z), 12)


# ---------------------------------------------------------------- selftest
def selftest(mut=None):
    """ClassZeroBasis against pade_second_zero.zbasis (every class, at ZLOC and with no zero) and against
    pade_twin_near.ZeroBasis (chord), bit for bit. No twin is fitted"""
    ok = True
    wf = 1.0
    z = sz.zloc(wf)
    for cls in ("chord", "arc", "smooth"):
        zb = ClassZeroBasis(wf, cls, M=N23, mut=mut)
        for zero in (z, None):
            a, b = zb.cols(zero), basis(wf, cls, zero, DPS_FIT)
            same = all(a.cols[m][k] == b.cols[m][k] for m in range(N23) for k in range(N23))
            print(f"selftest {cls:6s} zero {zstr(zero)}: ClassZeroBasis equals pade_second_zero.zbasis bit for bit: "
                  f"{same}")
            ok &= same
    a = ClassZeroBasis(wf, "chord", mut=mut).cols(z)
    b = tn.ZeroBasis(wf, tn.spec("kstar", wf, {}), M_LOC).cols(z)
    same = all(a.cols[m][k] == b.cols[m][k] for m in range(M_LOC) for k in range(N23))
    print(f"selftest chord, M = {M_LOC}: ClassZeroBasis equals pade_twin_near.ZeroBasis (#702's locator basis) bit for "
          f"bit: {same}")
    ok &= same
    print("selftest:", "PASS" if ok else "FAIL")
    return ok


# ---------------------------------------------------------------- control stage
def run_control(outdir, mut=None):
    log = tz.Log(outdir, "control", mut)
    real = tc.real_sig()
    rec = {"frozen": FROZEN, "mutate": mut, "classes": {}}
    for cls, kind in CLASSES:
        cr = rec["classes"].setdefault(cls, {"Z1": {}, "C0": {}, "context": {}})
        for wf in NODES:
            t0 = time.time()
            rel, _ = tc.err_model(wf)
            with mp.workdps(pg.DPS_PLANT):
                zt = tn.xref(wf) + mp.mpc(*Z1_DELTA)
            r, pl = c0(wf, cls, zt, real[wf], rel, mut if mut == "zero" else None)
            sig = pl.sigma()[:N23]
            out = {"a": r, "zero_true": complex(zt)}
            log(f"Z1(a) {cls} wf {wf}: {kind} plant with its zero at {complex(zt):.4f} (M {pl.M}, fit {r['fit_resid']:.1e}) "
                f"in its own basis{' (mutated)' if mut == 'zero' else ''}: chi {r['chi']:.1e} (pass <= {CHI_C0:.0e}) "
                f"{'OK' if r['pass'] else 'BAD'}")
            if mut in (None, "locate"):
                loc = locate_zero(wf, cls, sig, rel, mut, log)
                with mp.workdps(pg.DPS_PLANT):
                    dz = float(abs(mp.mpc(loc["value"]) - zt))
                out.update({"locator": {k: loc[k] for k in ("value_str", "log_l2", "start", "spread")}, "dev": dz,
                            "b_pass": dz <= Z1_TOL})
                log(f"Z1(b) {cls} wf {wf}: located zero {mp.nstr(loc['value'], 15)} (from {loc['start']}), off the "
                    f"plant's by {dz:.1e} (pass <= {Z1_TOL}), l2 at 20 terms e^{loc['log_l2']:.2f}; starts agree to "
                    f"{loc['spread'] if loc['spread'] is None else format(loc['spread'], '.1e')} "
                    f"{'OK' if out['b_pass'] else 'BAD'} ({time.time() - t0:.0f}s)")
                if not mut:
                    s = tz.scan(basis(wf, cls, tn.xref(wf), DPS_FIT), basis(wf, cls, tn.xref(wf), DPS_CHECK), sig, rel,
                                N23, log, f"context {cls} wf {wf}: Z1's plant in the kstar (x_ref) basis")
                    cr["context"].setdefault(wf, {})["Z1_plant_in_kstar"] = summary(s)
            cr["Z1"][wf] = out
            if mut == "locate":
                continue
            for v in ("nozero", "kstar", "zchord", "zpade"):
                zv = zero_of(v, wf)
                r, _ = c0(wf, cls, zv, real[wf], rel, mut)
                cr["C0"].setdefault(wf, {})[v] = r
                log(f"C0 {cls} wf {wf} {v:6s}: zero {zstr(zv)}: chi {r['chi']:.1e} (M {r['M_plant']}, fit "
                    f"{r['fit_resid']:.1e}) {'OK' if r['pass'] else 'BAD'}")
            log.dump(rec)
        z1a = all(cr["Z1"][wf]["a"]["pass"] for wf in NODES)
        z1b = all(cr["Z1"][wf].get("b_pass", False) for wf in NODES)
        c0ok = bool(cr["C0"]) and all(x["pass"] for d in cr["C0"].values() for x in d.values())
        cr["verdict"] = {"Z1_a": z1a, "Z1_b": z1b, "C0": c0ok, "gate": z1a and z1b and c0ok}
        log(f"{cls}: Z1(a) {z1a}, Z1(b) {z1b}, C0 {c0ok} -> the real stage may run in this class: "
            f"{cr['verdict']['gate']}")
    if mut == "zero":
        z1a_fired = all(not d["Z1"][wf]["a"]["pass"] for d in rec["classes"].values() for wf in NODES)
        c0_as = all(x["pass"] != x["has_zero"] for d in rec["classes"].values() for n in d["C0"].values()
                    for x in n.values())
        fired = z1a_fired and c0_as
    elif mut == "locate":
        fired = all(not d["Z1"][wf]["b_pass"] for d in rec["classes"].values() for wf in NODES)
    else:
        fired = None
    rec["mutation_fired_as_frozen"] = fired
    if mut:
        log(f"mutation {mut}: fired as frozen: {fired} (must)")
    rec["gate"] = {cls: rec["classes"][cls]["verdict"]["gate"] for cls, _ in CLASSES}
    log(f"gate per class: {rec['gate']}")
    log.dump(rec)
    return not mut and all(rec["gate"].values())


# ---------------------------------------------------------------- real stage
def r0(wf, sig, rel, log, mut=None):
    """the reference: the locator in the chord class on the real series against #702's zfit zero and chi"""
    t0 = time.time()
    loc = locate_zero(wf, "chord", sig, rel, mut, log)
    with mp.workdps(pg.DPS_PLANT):      # not at the global precision, which is 15 digits before the first plant
        dz = float(abs(mp.mpc(loc["value"]) - sz.zloc(wf)))
    out = {"located": {k: loc[k] for k in ("value_str", "log_l2", "start", "spread")} | {"parts": parts(loc["value"])},
           "dev": dz}
    log(f"R0 wf {wf}: the chord locator on the real series: {mp.nstr(loc['value'], 20)} (from {loc['start']}), off "
        f"#702's zfit by {dz:.1e} (pass <= {TOL_R0:.0e}) ({time.time() - t0:.0f}s)")
    return out, loc["value"]


def run_real(outdir, mut=None):
    ctl = json.load(open(os.path.join(outdir, "control.json")))
    gate = ctl["gate"]
    if not any(gate.values()):
        print("the controls failed in every class: no real run (frozen rule)")
        return False
    log = tz.Log(outdir, "real", mut)
    real = tc.real_sig()
    errs = {wf: tc.err_model(wf)[0] for wf in NODES}
    if mut == "locate":                 # R0 only, with the locator unsearched: it must fail at every node
        rec = {"frozen": FROZEN, "mutate": mut, "R0": {}}
        for wf in NODES:
            rec["R0"][wf], _ = r0(wf, real[wf][:N23], errs[wf], log, mut)
        fired = all(rec["R0"][wf]["dev"] > TOL_R0 for wf in NODES)
        rec["mutation_fired_as_frozen"] = fired
        log(f"mutation locate: R0 fails at every node: {fired} (must)")
        log.dump(rec)
        return False
    prev = json.load(open(os.path.join(outdir, "real.json"))) if mut == "c1dup" else None
    rec = {"frozen": FROZEN, "mutate": mut, "gate": gate, "R0": {}, "scans": {}, "widened": {}, "located": {},
           "C0_located": {}}
    ok = True
    classes = [("chord", "chord2")] + [c for c in CLASSES if gate[c[0]]]
    for wf in NODES:
        rel, sig = errs[wf], real[wf][:N23]
        relw = te.widened(wf, rel)
        for cls, kind in classes:
            if mut == "c1dup":
                zl = from_parts(prev["located"][cls][str(wf)]["parts"])
            elif cls == "chord":
                rec["R0"][wf], zl = r0(wf, sig, rel, log)
                rec["located"].setdefault(cls, {})[wf] = rec["R0"][wf]["located"]
            else:
                t0 = time.time()
                loc = locate_zero(wf, cls, sig, rel, None, log)
                zl = loc["value"]
                with mp.workdps(pg.DPS_PLANT):
                    d_chord = float(abs(mp.mpc(zl) - sz.zloc(wf)))
                    d_pade = float(abs(mp.mpc(zl) - zero_of("zpade", wf)))
                    d_xref = float(abs(mp.mpc(zl) - tn.xref(wf)))
                r, _ = c0(wf, cls, zl, real[wf], rel)
                rec["located"].setdefault(cls, {})[wf] = {
                    **{k: loc[k] for k in ("value_str", "log_l2", "start", "spread")}, "parts": parts(zl),
                    "starts":[{k: s[k] for k in ("start", "value_str", "log_l2", "rounds")} for s in loc["starts"]],
                    "d_ZLOC": d_chord, "d_pade": d_pade, "d_xref": d_xref}
                rec["C0_located"].setdefault(cls, {})[wf] = r
                log(f"located {cls} wf {wf}: zero {loc['value_str']} (from {loc['start']}; the starts agree to "
                    f"{loc['spread']:.1e}), l2 at 20 terms {math.exp(loc['log_l2']):.4e}; from ZLOC {d_chord:.2e}, from "
                    f"the Pade zero {d_pade:.2e}, from x_ref {d_xref:.2e}; C0 there chi {r['chi']:.1e} "
                    f"{'OK' if r['pass'] else 'BAD'} ({time.time() - t0:.0f}s)")
            for v in (VARIANTS if cls != "chord" else JUDGED):
                zv = zero_of(v, wf, located=zl)
                fit, chk = basis(wf, cls, zv, DPS_FIT), basis(wf, cls, zv, DPS_CHECK)
                if mut == "c1dup":
                    chk.cols[N23 - 1] = list(chk.cols[N23 - 2])
                s = tz.scan(fit, chk, sig, rel, N23, log, f"wf {wf} {cls} {v} (zero {zstr(zv)})")
                rec["scans"].setdefault(cls, {}).setdefault(wf, {})[v] = summary(s) | {"zero": zstr(zv)}
                ok &= s["C1_pass"]
                if not s["C1_pass"] and not mut:
                    log("C1 fired on real data: stop (frozen rule)")
                    log.dump(rec)
                    return False
                if mut or v not in JUDGED or cls == "chord":
                    continue
                sw = tz.scan(fit, chk, sig, relw, N23, log, f"wf {wf} {cls} {v}, widened errors (context)")
                rec["widened"].setdefault(cls, {}).setdefault(wf, {})[v] = summary(sw)
            log.dump(rec)
    scans = rec["scans"]
    if mut == "c1dup":
        flat = [(c, wf, v, s) for c, d in scans.items() for wf, dv in d.items() for v, s in dv.items()]
        at_n = [x for x in flat if x[3]["M_min"] == N23]
        below = [x for x in flat if x[3]["M_min"] != N23]
        fired = bool(at_n) and all(not x[3]["C1_pass"] for x in at_n)
        iso = all(x[3]["C1_pass"] for x in below)
        rec["mutation"] = {"n_at_n": len(at_n), "n_below": len(below), "fired_at_n": fired, "below_n_pass": iso,
                           "fired_as_frozen": fired and iso}
        log(f"mutation c1dup: {len(at_n)} scans with M_min = n, the amended C1 fired on each: {fired}; {len(below)} "
            f"scans with M_min < n, all still pass: {iso}")
        log.dump(rec)
        return False
    # R0
    r0_zero = all(rec["R0"][wf]["dev"] <= TOL_R0 for wf in NODES)
    r0_chi = {wf: {v: abs(scans["chord"][wf][v]["chi"][22] / sz.REF702[wf][v] - 1) for v in JUDGED} for wf in NODES}
    r0_pass = r0_zero and all(d <= TOL_REF for x in r0_chi.values() for d in x.values())
    rec["R0_verdict"] = {"zero": r0_zero, "chi_dev": r0_chi, "pass": r0_pass}
    log(f"R0: the chord locator reproduces #702's zero at every node: {r0_zero}; chord zfit and nozero chi at 22 terms "
        f"against #702, largest rel dev {max(d for x in r0_chi.values() for d in x.values()):.1e} (pass <= "
        f"{TOL_REF:.0e}) -> {'OK' if r0_pass else 'DISCREPANCY'}")
    # C2 and the tables, per judged class
    rec["classes"] = {}
    sq = math.sqrt(N23)
    for cls, _ in CLASSES:
        if not gate[cls]:
            continue
        sc = scans[cls]
        c2 = {wf: {"kstar_M_min": sc[wf]["kstar"]["M_min"],
                   "kstar_dev": abs(sc[wf]["kstar"]["chi"][22] / te.REF672[wf][cls] - 1),
                   "zchord_dev": abs(sc[wf]["zchord"]["chi"][22] / REF703[wf][cls][0] - 1)} for wf in NODES}
        c2_pass = all(x["kstar_M_min"] == N23 and x["kstar_dev"] <= TOL_672 and x["zchord_dev"] <= TOL_REF
                      for x in c2.values())
        c0loc = all(r["pass"] for r in rec["C0_located"][cls].values())
        table = {}
        for v in VARIANTS:
            mm = [sc[wf][v]["M_min"] for wf in NODES]
            table[v] = {"M_min": mm, "M_lo": [sc[wf][v]["M_lo"] for wf in NODES],
                        "chi20": [sc[wf][v]["chi"][20] for wf in NODES],
                        "chi21": [sc[wf][v]["chi"][21] for wf in NODES],
                        "chi22": [sc[wf][v]["chi"][22] for wf in NODES],
                        "l2_20": [sc[wf][v]["l2"][20] for wf in NODES],
                        "l2_20_over_sqrt23": [sc[wf][v]["l2"][20] / sq for wf in NODES],
                        "fits": all(m is not None and m <= M_FIT for m in mm)}
        wide = {v: {"M_min": [rec["widened"][cls][wf][v]["M_min"] for wf in NODES],
                    "chi22": [rec["widened"][cls][wf][v]["chi"][22] for wf in NODES]} for v in JUDGED}
        wide_rel = max(abs(rec["widened"][cls][wf][v]["chi"][22] / sc[wf][v]["chi"][22] - 1)
                       for v in JUDGED for wf in NODES)
        wide_changed = [v for v in JUDGED if all(m is not None and m <= M_FIT for m in wide[v]["M_min"])
                        != table[v]["fits"]]
        zfit_ok = ctl["classes"][cls]["verdict"]["gate"] and c0loc and r0_pass
        fitting = [v for v in JUDGED if table[v]["fits"] and (v != "zfit" or zfit_ok)]
        if not r0_pass:
            verdict = "not judged: R0 failed (a discrepancy)"
        elif fitting:
            verdict = "a short twin exists: " + ", ".join(fitting)
        else:
            verdict = "no twin of 20 terms with the zero located or removed"
        if table["zfit"]["fits"] and not zfit_ok:
            verdict += "; zfit fits, but its locator or its C0 failed: not judged"
        rec["classes"][cls] = {"C2": {"rows": c2, "pass": c2_pass}, "C0_located_pass": c0loc, "table": table,
                               "widened": wide, "widened_max_rel": wide_rel, "widened_changes_verdict": wide_changed,
                               "verdict": verdict}
        for v in VARIANTS:
            t = table[v]
            log(f"{cls} {'judged ' if v in JUDGED else 'context'} {v:6s}: M_min {t['M_min']} M_lo {t['M_lo']}; chi at "
                f"22 terms " + ", ".join(f"{x:.4g}" for x in t["chi22"]) + "; l2 at 20 terms / sqrt(23) "
                + ", ".join(f"{x:.4g}" for x in t["l2_20_over_sqrt23"]) + f" -> fits: {t['fits']}")
        log(f"{cls}: C2 (kstar against #672, zchord against #703) {'OK' if c2_pass else 'DISCREPANCY'} (largest rel dev "
            f"{max(x['kstar_dev'] for x in c2.values()):.1e}, {max(x['zchord_dev'] for x in c2.values()):.1e}); C0 at "
            f"the located zero {c0loc}; widened errors move chi at 22 terms by at most {wide_rel:.1e} relative and "
            f"change the verdict of {wide_changed or 'no variant'}")
        log(f"verdict {cls}: {verdict}")
    rec["C1_pass"] = ok
    log.dump(rec)
    return ok


def main():
    argv = sys.argv[1:]
    from raw_out import pop_allow, require_raw
    allow = pop_allow(argv)
    mut = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    if "--selftest" in argv:
        if mut not in (None, "basis"):
            raise SystemExit(f"unknown selftest mutation {mut}")
        sys.exit(0 if selftest(mut) else 1)
    argv = [a for a in argv if not a.startswith("--")]
    if len(argv) != 2 or argv[0] not in ("control", "real"):
        raise SystemExit(__doc__)
    stage, outdir = argv
    if mut not in {"control": (None, "zero", "locate"), "real": (None, "c1dup", "locate")}[stage]:
        raise SystemExit(f"unknown {stage} mutation {mut}")
    require_raw(os.path.join(outdir, "x.json"), allow=allow)
    os.makedirs(outdir, exist_ok=True)
    sys.exit(0 if (run_control(outdir, mut) if stage == "control" else run_real(outdir, mut)) else 1)


if __name__ == "__main__":
    main()
