#!/usr/bin/env python3
"""Three small checks of the review of proof/A_M2.md (proof/A_M2_review.md sections 2 and 3, issue 4).

  * the saved ball strings (certify_M_lohner.s_arb) contain the ball when read back at 256 and 768 bits (20000 random
    balls);
  * the run's parameter box (built at 256 bits from the decimal strings) equals the Krawczyk test's X (768 bits);
  * the Cauchy radius of certify_M2.start_data2: hw and nu are the arb upper bounds (certify_M2.cauchy_bounds), not
    float(upper bound), which rounds toward zero. For the given chart and box nothing is lost and the bidisc lies in the
    lemma's complex box x + arb(0, c) + i arb(0, c); and a unit case whose bound has no double (1/3) gives hw and nu
    at least its upper bound, so the radius (c - hw) / (2 nu) is not above the admissible one.

    python3 review_M2_misc.py data/A_M2_box_M5_1e-10.json [--mutate]
Exit status 1 if a check fails. --mutate (must fail): the ball strings printed without their radius, and hw and nu
rounded to doubles as the code did before #302 (the unit case fails).
"""
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, acb, ctx  # noqa: E402
import certify_M_lohner as CL  # noqa: E402
import certify_M as CM  # noqa: E402
import certify_M2 as C  # noqa: E402

MUTATE = "--mutate" in sys.argv


def float_bounds(pbox, p, dirs):
    """the mutation: certify_M2.cauchy_bounds with float(upper bound), which rounds toward zero"""
    hw = arb(max(float(abs(pbox[i] - p[i]).upper()) for i in range(len(p))))
    nu = arb(max(float(abs(d[i]).upper()) for d in dirs for i in range(len(d))))
    return hw, nu


def bounds(pbox, p, dirs):
    return (float_bounds if MUTATE else C.cauchy_bounds)(pbox, p, dirs)


def roundtrip(N=20000):
    ctx.prec = 256
    bad = 0
    random.seed(1)
    for _ in range(N):
        x = arb(random.uniform(-1, 1)) * arb(10) ** random.randint(-30, 30) / 3 + \
            arb(0, random.choice([0, 1e-80, 1e-77, 1e-60, 1e-20]) * random.random())
        s = x.mid().str(30, radius=False) if MUTATE else CL.s_arb(x)
        for p in (256, 768):
            ctx.prec = p
            if not arb(s).contains(x):
                bad += 1
            ctx.prec = 256
    print(f"saved ball strings read back: {bad} failures of {2 * N}")
    return bad == 0


def boxes(bx):
    ok = True
    for s in [bx["h"]] + list(bx["w"]):
        ctx.prec = 768
        X = arb(0, arb(s))
        ctx.prec = 256
        P = acb(arb(0, arb(s)))
        ctx.prec = 768
        eq = X.rad() == P.real.rad()
        ok &= eq
        print(f"half-width {s}: test X radius {X.rad().str(20)}, run box radius {P.real.rad().str(20)}, equal {eq}")
    return ok


def cauchy(bx):
    pstr, Cm, G, _ = C.load_chart(os.path.join(os.path.dirname(os.path.abspath(__file__)), bx["chart"]))
    M = bx["M"]
    widths = [arb(bx["h"])] * 2 + [arb(bx["w"][(i // 2) % len(bx["w"])]) for i in range(M - 1)]
    ctx.prec = 320
    p = CM.exact_p(pstr)
    ctx.prec = 320
    T = CM.T_matrix(Cm, M)
    X = [arb(0, wd) for wd in widths]
    pbox = C.p_of_x(p, T, G, X, M)
    ups = [abs(pbox[i] - p[i]).upper() for i in range(M + 1)]
    hw_true = max(ups, key=lambda u: float(u))
    dirs = C.dp_dirs(T, G, X, M)
    nus = [abs(dirs[k][i]).upper() for k in range(M + 1) for i in range(M + 1)]
    nu_true = max(nus, key=lambda u: float(u))
    hw_run, nu_run = bounds(pbox, p, dirs)             # what start_data2 uses
    c = arb(C.CAUCHY)
    box_half = acb(arb(0, c)).real.rad()           # fixed_point_M.start_data_M: xc = x + arb(0, c) + i arb(0, c)
    lost = (hw_true - hw_run) + (nu_true - nu_run) * 2 * (c - hw_run) / (2 * nu_run)
    slack = box_half - c.lower()
    inside = bool(lost <= slack)
    print(f"hw: upper bound {hw_true.str(20)}, used {hw_run.str(20)}; nu: {nu_true.str(20)}, used {nu_run.str(20)}; "
          f"lost {lost.str(5)}; the lemma's box is wider than c's lower end by {slack.str(5)}: bidisc inside the box "
          f"{inside}")
    return inside


def unit_third():
    """a unit case with no double for its bounds: hw = 1/3 x 10^-4 and nu = 1/3 (balls at 320 bits). The bounds must be at
    least the upper ends of the balls, so that the Cauchy radius (c - hw) / (2 nu) is not above the radius the true bounds
    allow; float() of an upper end lies below it, and the radius from floats would exceed the admissible one"""
    ctx.prec = 320
    third = arb(1) / 3
    h3 = third * arb("1e-4")
    hw, nu = bounds([h3], [arb(0)], [[third]])
    c = arb(C.CAUCHY)
    r_used = (c - hw) / (2 * nu)
    r_float = (c - arb(float(hw))) / (2 * arb(float(nu)))
    ok = bool(hw >= h3.upper()) and bool(nu >= third.upper()) and bool(r_used.upper() <= r_float.lower())
    print(f"unit case hw = 1/3e4, nu = 1/3: upper ends {h3.upper().str(20)}, {third.upper().str(20)}; used {hw.str(20)}, "
          f"{nu.str(20)}; float(nu) below nu: {bool(arb(float(nu)) < nu)}; radius from the bounds {r_used.str(12)}, from "
          f"floats {r_float.str(12)}: bounds at least the upper ends and radius not above the float one: {ok}")
    return ok


if __name__ == "__main__":
    bx = json.load(open(sys.argv[1]))
    ok = roundtrip() & boxes(bx) & cauchy(bx) & unit_third()
    print("MISC " + ("OK" if ok else "FAIL") + (" [mutated]" if MUTATE else ""))
    sys.exit(0 if ok else 1)
