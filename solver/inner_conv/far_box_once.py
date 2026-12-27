#!/usr/bin/env python3
"""far_box_once.py: checks of what one computation can cover for every e in a box (#89, proof/A_far_box.md section 3).
The harmonic and power tails (Lemma C's Op) and D2 (the Schur sums of Phi^abs) are functions of e through e, e1 = e/(1 - e), omega(e) and the norms or entries of the centre's
fields. Lemma 3.1 and 3.2 of the note: each is nondecreasing in e, in the norms (Op) or the entries of the absolute fields (D2), and nonincreasing in omega, so the values at
(e_max, omega_min, the box's sup of the fields) bound them at every e of the box. This file tests those two monotonicity statements on the code of far_weighted_cert.py (not
edited), and tabulates the stored float64 Op and D2 against D. Run from solver/inner_conv; exit 1 when a check fails:
    far_box_once.py check [--mutate=e|omega|norm|fields|tables|d2flip] [--perstate=I89-boxplan-sprite/perstate.jsonl of the second raw clone]
    far_box_once.py csv --perstate=... --out=data/far_box_once.csv
Python-flint (balls) for Lemma C's formulas; the D2 test runs the fixed-point code of far_weighted_cert.d2_column on small random arrays. *numerical evidence* for the stored table;
the two monotonicity checks are tests of the lemmas, which are proved in the note."""
import itertools
import json
import os
import sys
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
E_LO, E_HI = 1 / 173.0, 1 / 98.0
W_LO, W_HI = 3.60, 3.70
ok_all = [True]


def say(good, msg):
    print(("ok   " if good else "FAIL ") + msg, flush=True)
    if not good: ok_all[0] = False


def lemma_c_op(fc, m, e, w, J=90, J0=90, r=1 / 25.0):
    from flint import arb
    e = arb(e); o = fc.lemma_C({k: arb(v) for k, v in m.items()}, arb(r), e, e / (1 - e), arb(w), J, J0, 2, 0)
    return None if o["Op"] is None else float(o["Op"].mid())


def check_lemma_c(fc, rng, n=400):
    """Op of Lemma C (jh 0) at the corner (e_max, omega_min, norms at their maxima) against random points of the box; the corner is the covering value"""
    names = ("Y", "c", "Z", "E", "PE"); hi = dict(Y=0.9, c=1.3, Z=6.0, E=0.5, PE=0.4); lo = {k: 0.5 * v for k, v in hi.items()}
    ce, cw, cm = E_HI, W_LO, hi
    if MUTATE == "e": ce = E_LO
    if MUTATE == "omega": cw = W_HI
    if MUTATE == "norm": cm = lo
    corner = lemma_c_op(fc, cm, ce, cw); bad = 0; tested = 0; worst = 0.0
    pts = [(e, w, dict(zip(names, c))) for e in (E_LO, E_HI) for w in (W_LO, W_HI) for c in itertools.product(*[(lo[k], hi[k]) for k in names])]
    for _ in range(n):
        pts.append((rng.uniform(E_LO, E_HI), rng.uniform(W_LO, W_HI), {k: rng.uniform(lo[k], hi[k]) for k in names}))
    for e, w, m in pts:
        v = lemma_c_op(fc, m, e, w)
        if v is None: continue
        tested += 1
        if corner is None or v > corner * (1 + 1e-12): bad += 1; worst = max(worst, v / (corner or 1e-300))
    say(corner is not None and tested > 0 and bad == 0, f"Lemma C: Op at (e_max, omega_min, norm maxima) = {corner} bounds Op at {tested} points (the box's corners and random ones) ({bad} exceed it, worst ratio {worst:.4g})")


def check_d2(fc, rng):
    """the column map of D2 (d2_column) on small random majorant fields: entries of the output nondecreasing in the fields' entries, in e, nonincreasing in omega"""
    from flint import arb
    N2, L2, nu1 = 8, 8, 20; fc.setup(N2, L2, 1.02, 0.1); PB = fc.PB; Om = fc.omega(N2, L2)
    def field(scale, base=None):
        a = rng.uniform(0, 1, (N2 + 1, 2 * L2 + 1)) * np.exp(-0.6 * (np.arange(N2 + 1)[:, None] + np.abs(np.arange(-L2, L2 + 1))[None, :])) * scale
        if base is not None: a = base + a * 0.5
        ints = np.frompyfunc(lambda v: int(v * 2.0 ** PB), 1, 1)(a).astype(object)
        return fc.Fx(ints, ints * 0, 0.0), a
    def tuple_of(scale, base=None):
        fs = [field(scale, None if base is None else base[i]) for i in range(5)]; return [f for f, _ in fs], [a for _, a in fs]
    F1, A1 = tuple_of(0.3); F2, A2 = tuple_of(0.3, A1)
    def run(F, e, w, pin=1):
        ct = types.SimpleNamespace(r=arb(1) / 25, e=arb(e), e1=arb(e) / (1 - arb(e)), omega=w); tabs = fc.d2_symbol_tables(nu1, ct.r, ct.e, w, N2, L2)
        out, info = fc.d2_column(pin, tuple(F), tabs, ct); return out.moduli()
    e_hi, e_lo, w_lo, w_hi = E_HI, E_LO, W_LO, W_HI; em, wm = 0.5 * (e_lo + e_hi), 0.5 * (w_lo + w_hi)
    ce, cw = (e_lo if MUTATE == "tables" or MUTATE == "e" else e_hi), (w_hi if MUTATE == "omega" else w_lo); cF = F1 if MUTATE == "fields" else F2
    big = run(cF, ce, cw); bad = 0; worst = 0.0; n = 0; tol = 1e-12 * float(big.max())
    for F in (F1, F2):
        for e, w in ((e_lo, w_lo), (e_lo, w_hi), (e_hi, w_lo), (e_hi, w_hi), (em, wm)):
            v = run(F, e, w); n += 1; d = float((v - big).max())
            if d > tol: bad += 1; worst = max(worst, d)
    say(bad == 0, f"D2 column: output at (e_max, omega_min, larger fields) >= output at {n} other (fields, e, omega) combinations of the box, entrywise ({bad} exceed it, worst excess {worst:.3e})")
    lo_ = run(F1, e_lo, w_hi); mid = run(F1, em, wm); hi_ = run(F1, e_hi, w_lo)
    say(bool((hi_ >= mid - tol).all() and (mid >= lo_ - tol).all()), f"D2 column: with the same fields, output (e_max, omega_min) >= (mid) >= (e_min, omega_max) (min differences {float((hi_ - mid).min()):.3e}, {float((mid - lo_).min()):.3e})")
    bigf = run(F2, em, wm); say(bool((bigf >= mid - tol).all()), f"D2 column: larger entries of the fields give larger output (min difference {float((bigf - mid).min()):.3e})")


def rows_of(path):
    return [json.loads(l) for l in open(path)]


def table(path):
    rs = sorted(rows_of(path), key=lambda d: d["D"]); out = []
    for d in rs:
        for key, v in d["d2"].items(): out.append(dict(D=round(d["D"], 6), e=d["e"], omega=d["omega"], quantity=f"D2_nu1_{key}", J0="", sigma="", value=v))
        for j0, arr in d["ops"].items():
            for i, v in enumerate(arr):
                if np.isfinite(v) and i in (0, 5, 9): out.append(dict(D=round(d["D"], 6), e=d["e"], omega=d["omega"], quantity="Op_sigma", J0=j0, sigma=round(0.02 * i, 2), value=v))
        out.append(dict(D=round(d["D"], 6), e=d["e"], omega=d["omega"], quantity="K_Z2", J0="", sigma="", value=d["kz2"]))
    return out


def check_stored(path):
    """the stored float64 Op and D2 fall with D (rise with e) at fixed grid: the D 100 end is the largest. This is evidence for the choice of the covering value, not the proof"""
    t = table(path); Ds = sorted({r["D"] for r in t}); good = True; lines = []
    for q in sorted({(r["quantity"], r["J0"], r["sigma"]) for r in t}):
        if q[0] == "K_Z2": continue
        vals = [next(r["value"] for r in t if (r["quantity"], r["J0"], r["sigma"]) == q and r["D"] == D) for D in Ds]
        if MUTATE == "d2flip": vals = vals[::-1]
        dec = all(vals[i] >= vals[i + 1] for i in range(len(vals) - 1)); good &= dec
        lines.append((q, vals[0], vals[-1], dec))
    say(good, f"stored float64 Op_sigma and D2 are nonincreasing in D over D {Ds} for {len(lines)} quantities (largest ratio of the D 100 value to the D 175 value {max(a / b for _, a, b, _ in lines):.3f}, least {min(a / b for _, a, b, _ in lines):.3f})")


def main():
    cmd = POS[0] if POS else "check"
    if cmd == "csv":
        import csv
        t = table(KW["perstate"]); cols = ["D", "e", "omega", "quantity", "J0", "sigma", "value"]
        with open(KW["out"], "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, lineterminator="\n"); w.writeheader(); [w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()}) for r in t]
        print("wrote", KW["out"], len(t), "rows"); return 0
    import far_weighted_cert as fc
    rng = np.random.default_rng(7)
    check_lemma_c(fc, rng); check_d2(fc, rng)
    if "perstate" in KW: check_stored(KW["perstate"])
    print("exit", 0 if ok_all[0] else 1); return 0 if ok_all[0] else 1


if __name__ == "__main__": sys.exit(main())
