#!/usr/bin/env python3
"""The README's rational form for Delta, refitted on the double-double rows (#1189 part 2):

    Delta(D) = (a0 + a1 e + ... + a8 e^8) / (1 + b1 e + b2 e^2),   e = 1/(D - 2)      (11 constants)

Data: the rows of kind dd of data/delta_all.csv with 4 <= D <= 67.78 (Delta = the sum of the parts), weights 1/max(err, FLOOR).
Fit: Gauss-Newton from the stored constants (solver/data/formula_coefficients.json), each step the weighted Jacobian against the weighted
residual (mpmath, 60 digits, rounded to float64) through la.lstsq (solver/proof/la.py: Householder QR in double-double, rounded once).
The criteria and controls were written before the fit ran (raw I1189-win2/criteria_part2.md) and are implemented here, not changed:

  A1 max |formula - computed| over D 30.2-67.78 <= 1e-11     A2 every row of D <= 30.2 within max(err, 1e-11)
  B  the constants printed to 14 significant digits keep A1's max error within 10%
  C  planted fit: truth = the fitted formula, noise 1e-16 (D <= 60.1) / 7e-16 above, seeds 1-3, refit by the same code:
     max |refit - truth| over D 4-67.78 <= 1e-12
  D  held out: the row nearest D = 49 left out: |formula - computed| there <= 3 x A1's max error (the rows nearest 35, 42, 56, 63
     are reported)
  E  la.lstsq against mpmath's 60-digit weighted normal equations: one step from the constants moved by 1e-3 relative, every
     component of the two steps agrees to 1e-9 of the largest
  K1 without b2 (10 constants): A1 must fail      K2 planted data plus a structure outside the form (1e-9): C must fail
  K3 the held-out row moved by +1e-10: D must fail      K4 the step of E with a4 moved by one part in 1e6: E must fail

    cd hp && python3 formula_refit.py [--dlo=4] [--out=data/formula_refit.json]    (about 3 minutes; --dlo=10 for the window from D 10)
    cd hp && python3 formula_refit.py --selftest                          (seconds: the controls on a small planted case)
"""
import csv
import json
import os
import random
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
import la  # noqa: E402     double-double least squares (multidouble, requirements-dd.txt)

mp.mp.dps = 60
FLOOR = 1e-12
args = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), "1") for a in sys.argv[1:] if a.startswith("--"))
DLO, DHI, DSPLIT = float(args.get("dlo", 4.0)), 67.78, 30.2     # --dlo=10: part 2b (criteria_part2b.md), the window from D 10
HELD = 49.0


def load_rows():
    """[(D, Delta as mpf, err)] of the dd rows of delta_all.csv in D 4 to 67.78"""
    out = []
    for r in csv.DictReader(open(os.path.join(HERE, "data", "delta_all.csv"), encoding="utf-8")):
        if r["kind"] == "dd" and DLO <= float(r["D"]) <= DHI:
            d = mp.fsum(mp.mpf(float(r[f"Delta_q{i}"])) for i in range(4) if r[f"Delta_q{i}"] != "")
            out.append((float(r["D"]), d, float(r["err"])))
    return out


def start_constants():
    C = json.load(open(os.path.join(ROOT, "solver", "data", "formula_coefficients.json")))
    return [float(x) for x in C["a"]] + [float(x) for x in C["b"]]


def f(c, D, nb=2):
    """the form at D with the constants c (a0..a8 then b1..b_nb), mpf"""
    e = 1 / (mp.mpf(D) - 2)
    num = mp.polyval([mp.mpf(x) for x in c[8::-1]], e)
    den = 1 + sum(mp.mpf(c[9 + j]) * e ** (j + 1) for j in range(nb))
    return num / den


def system(c, rows, nb=2):
    """the weighted Jacobian (float64, m x (9 + nb)) and weighted residual (data - formula, float64) at c"""
    m = len(rows)
    J = np.zeros((m, 9 + nb))
    r = np.zeros(m)
    for i, (D, y, err) in enumerate(rows):
        w = 1 / mp.mpf(max(err, FLOOR))
        e = 1 / (mp.mpf(D) - 2)
        den = 1 + sum(mp.mpf(c[9 + j]) * e ** (j + 1) for j in range(nb))
        val = mp.polyval([mp.mpf(x) for x in c[8::-1]], e) / den
        for k in range(9):
            J[i, k] = float(w * e ** k / den)
        for j in range(nb):
            J[i, 9 + j] = float(-w * val * e ** (j + 1) / den)
        r[i] = float(w * (y - val))
    return J, r


def gauss_newton(rows, c0, nb=2, steps=40, tol=1e-12, log=None):
    """(constants as float64 list, steps taken); b3.. absent when nb < 2 (the control K1 uses nb = 1)"""
    c = list(c0[:9 + nb])
    for it in range(steps):
        J, r = system(c, rows, nb)
        d = la.lstsq(J, r, cov=False).x
        c = [float(mp.mpf(x) + mp.mpf(float(dx))) for x, dx in zip(c, d)]
        rel = max(abs(dx) / max(abs(x), 1e-300) for x, dx in zip(c, d))
        if log:
            log(f"    step {it + 1}: largest relative move {rel:.2e}")
        if rel < tol:
            return c, it + 1
    return c, steps


def errors(c, rows, nb=2):
    """[(D, formula - computed, err)] for every row"""
    return [(D, float(f(c, D, nb) - y), err) for D, y, err in rows]


def summarize(c, rows, nb=2):
    e = errors(c, rows, nb)
    hi = max((abs(x) for D, x, _ in e if D > DSPLIT), default=0)
    lo_bad = [(D, x, err) for D, x, err in e if D <= DSPLIT and abs(x) > max(err, 1e-11)]
    return dict(max_30_67=hi, max_4_30=max(abs(x) for D, x, _ in e if D <= DSPLIT), a2_violations=len(lo_bad),
                a2_worst=max((abs(x) / max(err, 1e-11) for D, x, err in lo_bad), default=0.0))


def noise(rows, seed):
    rng = random.Random(seed)
    return [mp.mpf(rng.gauss(0, 1e-16 if D <= 60.1 else 7e-16)) for D, _, _ in rows]


def planted(c, rows, seed, outside=0.0, nb=2):
    """rows with the data replaced by the formula at c, plus noise, plus an outside structure of size `outside`"""
    z = noise(rows, seed)
    s = mp.mpf(outside) / abs(mp.mpf("0.1") ** 3 / (1 + mp.mpf("0.1") / mp.mpf("0.12"))) if outside else 0
    out = []
    for (D, _, err), zi in zip(rows, z):
        t = 1 / mp.mpf(D)
        out.append((D, f(c, D, nb) + zi + (s * t ** 3 / (1 + t / mp.mpf("0.12")) if outside else 0), err))
    return out


def planted_miss(c, rows, seed, outside=0.0, log=None):
    """max |refit - truth| over the rows' D, the refit by the same code from the same start"""
    pr = planted(c, rows, seed, outside)
    cf, _ = gauss_newton(pr, start_constants(), log=log)
    return max(abs(float(f(cf, D) - f(c, D))) for D, _, _ in rows)


def step_check(c, rows, bump=None):
    """E: one step from c moved by 1e-3 relative, by la.lstsq and by the 60-digit normal equations; the largest difference of the
    two steps over the largest step. bump = (index, factor) multiplies one constant of the mpmath side's start (the control K4)"""
    c1 = [x * (1 + 1e-3) for x in c]
    J, r = system(c1, rows)
    d_la = la.lstsq(J, r, cov=False).x
    cm = list(c1)
    if bump:
        cm[bump[0]] *= bump[1]
    Jm, rm = system(cm, rows)
    A = mp.matrix(Jm.tolist())
    d_mp = mp.lu_solve(A.T * A, A.T * mp.matrix(rm.tolist()))
    big = max(abs(d_mp[k]) for k in range(len(c1)))
    return float(max(abs(mp.mpf(float(d_la[k])) - d_mp[k]) for k in range(len(c1))) / big)


def main():
    log = lambda s: print(s, flush=True)  # noqa: E731
    rows = load_rows()
    c0 = start_constants()
    log(f"{len(rows)} dd rows, D {rows[0][0]} .. {rows[-1][0]}; {sum(1 for D, _, _ in rows if D > DSPLIT)} above {DSPLIT}")
    log("fit:")
    c, n = gauss_newton(rows, c0, log=log)
    res = summarize(c, rows)
    base = summarize(c0, rows)
    log(f"stored constants: max error D 30.2-67.78 {base['max_30_67']:.2e}, D 4-30.2 {base['max_4_30']:.2e}")
    log(f"refit ({n} steps): max error D 30.2-67.78 {res['max_30_67']:.2e}, D 4-30.2 {res['max_4_30']:.2e}; rows of D <= 30.2 beyond "
        f"max(err, 1e-11): {res['a2_violations']} (worst {res['a2_worst']:.2f} x)")
    A1 = res["max_30_67"] <= 1e-11
    A2 = res["a2_violations"] == 0
    cp = [float(f"{x:.13e}") for x in c]                      # 14 significant digits
    resp = summarize(cp, rows)
    B = resp["max_30_67"] <= 1.1 * res["max_30_67"]
    log(f"A1 {A1}; A2 {A2}; B (14 printed digits: max error {resp['max_30_67']:.2e}) {B}")
    # C, K2
    miss = [planted_miss(c, rows, s) for s in (1, 2, 3)]
    C = all(m <= 1e-12 for m in miss)
    log(f"C planted fit, seeds 1-3: max |refit - truth| {', '.join(f'{m:.2e}' for m in miss)} -> {C}")
    miss2 = [planted_miss(c, rows, s, outside=1e-9) for s in (1, 2, 3)]
    K2 = any(m > 1e-12 for m in miss2)
    log(f"K2 (outside structure 1e-9): {', '.join(f'{m:.2e}' for m in miss2)}; fails C: {K2}")
    # D, K3
    held = {}
    for target in (49.0, 35.0, 42.0, 56.0, 63.0):
        j = min(range(len(rows)), key=lambda i: abs(rows[i][0] - target))
        cf, _ = gauss_newton(rows[:j] + rows[j + 1:], c0)
        held[target] = (rows[j][0], float(f(cf, rows[j][0]) - rows[j][1]))
        log(f"  held out D {rows[j][0]} (nearest {target}): formula - computed {held[target][1]:+.2e}")
    Dh = abs(held[49.0][1]) <= 3 * res["max_30_67"]
    K3 = abs(held[49.0][1] - 1e-10) > 3 * res["max_30_67"]        # the data moved by +1e-10: formula - (computed + 1e-10)
    log(f"D held out D {held[49.0][0]}: |{held[49.0][1]:.2e}| <= 3 x {res['max_30_67']:.2e}: {Dh}; K3 (data + 1e-10) fails D: {K3}")
    # E, K4
    e_ok = step_check(c, rows)
    e_bad = step_check(c, rows, bump=(4, 1 + 1e-6))
    E = e_ok <= 1e-9
    K4 = e_bad > 1e-9
    log(f"E la.lstsq against 60-digit normal equations: steps differ by {e_ok:.2e} of the largest -> {E}; K4 (a4 moved 1e-6): {e_bad:.2e}, fails E: {K4}")
    # K1
    c1, n1 = gauss_newton(rows, c0, nb=1)
    r1 = summarize(c1, rows, nb=1)
    K1 = r1["max_30_67"] > 1e-11
    log(f"K1 without b2 ({n1} steps): max error D 30.2-67.78 {r1['max_30_67']:.2e}; fails A1: {K1}")
    ok = A1 and A2 and B and C and Dh and E
    ctl = K1 and K2 and K3 and K4
    log(f"CRITERIA: A1 {A1}, A2 {A2}, B {B}, C {C}, D {Dh}, E {E}; CONTROLS: K1 {K1}, K2 {K2}, K3 {K3}, K4 {K4}")
    log("VERDICT: " + ("VOID (a control did not fire)" if not ctl else "PASS" if ok else "FAIL"))
    out = dict(rows=len(rows), constants=dict(a=c[:9], b=c[9:]), constants_14_digits=dict(a=cp[:9], b=cp[9:]), steps=n,
               stored=base, refit=res, refit_printed=resp, planted_miss=miss, planted_miss_outside=miss2,
               held_out={str(k): v for k, v in held.items()}, step_difference=e_ok, step_difference_control=e_bad,
               without_b2=r1, criteria=dict(A1=A1, A2=A2, B=B, C=C, D=Dh, E=E), controls=dict(K1=K1, K2=K2, K3=K3, K4=K4),
               verdict="VOID" if not ctl else "PASS" if ok else "FAIL")
    if "out" in args:
        json.dump(out, open(args["out"], "w"), indent=1)
    sys.exit(0 if ok and ctl else 1)


def selftest():
    """the controls on the stored constants and a small planted case: a planted fit from the stored start recovers a truth that the
    form contains, and does not recover one it does not contain"""
    rows = [r for r in load_rows() if r[0] <= 40][::6]
    c0 = start_constants()
    good = planted_miss(c0, rows, 1)
    bad = planted_miss(c0, rows, 1, outside=1e-6)
    print(f"selftest: planted truth in the form recovered to {good:.1e}; with an outside structure of 1e-6 the miss is {bad:.1e}")
    ok = good < 1e-9 and bad > 10 * good
    print("selftest:", "pass" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    if "selftest" in args:
        sys.exit(selftest())
    main()
