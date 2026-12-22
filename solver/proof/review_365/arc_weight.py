#!/usr/bin/env python3
"""The weight e^{pi |mu| omega / 2} at the arc to the anti-Stokes line (P6_scope.md 9.1, 9.3 item 4; #365).

The inner fast exponential is e^{-1/(2u)}, u = xi^2. The label of a harmonic is theta_0 = theta - 2 omega ln xi
= theta - omega ln u, so |e^{i mu theta_0}| = e^{-mu Im theta_0}. Checks, with mpmath at 30 digits:

  1. The anti-Stokes line (|e^{-1/(2u)}| = 1) is arg u = pi/2, i.e. arg xi = pi/4, found by a root search.
  2. On it Im theta_0 = -2 omega arg xi = -pi omega / 2 = -6.004: the weight of harmonic mu is e^{6.004 |mu|}.
  3. The ARMA sector -pi/8 < arg eta < 5 pi/8 (eta = 1/(2u), so arg eta = -arg u) costs omega times its width in
     label: pi omega/2 at the anti-Stokes direction, 5 pi omega/8 = 7.51 at the data point eta_1.
  4. The angles: sigma_F/(2 omega) = 0.187 and 0.736/(2 omega) = 0.0963 = 5.5 degrees in arg xi.
  5. In the outer variable the label carried from the centre is theta - omega ln(1 - x^2). For |x| >> 1 its imaginary
     part is omega (pi - 2 phi) at arg x = phi: pi omega / 2 at phi = pi/4 but pi omega = 12.0 on the Stokes line
     phi -> 0+. It differs from the inner label by the constant i pi omega (the e^{-i pi Lambda} of the half-monodromy).

   python3 arc_weight.py                  exit 0 when every check holds
   python3 arc_weight.py --mutate=anti    puts the anti-Stokes line at arg xi = pi/2: check 2 must fail
   python3 arc_weight.py --mutate=label   uses theta - omega ln xi (no factor 2): check 2 must fail
"""
import argparse
import sys

import mpmath as mp

mp.mp.dps = 30
OMEGA = mp.mpf("3.82213590")     # omega_infty, README
SIGMA_F = mp.log(1 / mp.mpf("0.0574")) / 2   # B_tail.md section 2: |F_{nu+2}/F_nu| = 0.0574
ok = True


def check(name, cond, detail=""):
    global ok
    print(("ok   " if cond else "FAIL ") + name + (("  " + detail) if detail else ""))
    ok = ok and bool(cond)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", default="")
    a = ap.parse_args()
    k = 1 if a.mutate == "label" else 2
    xi = lambda r, beta: r * mp.e ** (1j * beta)
    fast = lambda r, beta: abs(mp.e ** (-1 / (2 * xi(r, beta) ** 2)))

    # 1. anti-Stokes line: |e^{-1/(2u)}| = 1 for u = xi^2 = |u| e^{2 i beta}; root of cos(2 beta)
    beta_as = mp.findroot(lambda b: mp.re(1 / xi(1, b) ** 2), mp.mpf("0.7"))
    if a.mutate == "anti":
        beta_as = mp.pi / 2
    check("1. anti-Stokes line at arg xi = pi/4", abs(beta_as - mp.pi / 4) < mp.mpf(10) ** -20, f"{mp.nstr(beta_as, 12)}")
    check("   |e^{-1/(2u)}| = 1 there, and 1/e^{...} large on the other side",
          abs(fast(mp.mpf("0.2"), mp.pi / 4) - 1) < mp.mpf(10) ** -20 and fast(mp.mpf("0.02"), mp.mpf("0.9")) > 10**5)

    # 2. label at the anti-Stokes line
    th0 = lambda beta: 0 - k * OMEGA * mp.log(xi(mp.mpf("0.2"), beta))
    shift = mp.im(th0(beta_as))
    want = -mp.pi * OMEGA / 2
    check("2. Im theta_0 at the anti-Stokes line = -pi omega / 2", abs(shift - want) < mp.mpf(10) ** -20,
          f"{mp.nstr(shift, 10)} against {mp.nstr(want, 10)}; weight e^{{{mp.nstr(-shift, 6)} |mu|}}")

    # 3. ARMA sector, eta = 1/(2u), arg eta = -arg u = -2 beta; label shift omega |arg eta|
    for name, ang in (("-pi/8", -mp.pi / 8), ("pi/2", mp.pi / 2), ("5 pi/8", 5 * mp.pi / 8)):
        print(f"     arg eta = {name:>6}:  label shift omega |arg eta| = {mp.nstr(OMEGA * abs(ang), 6)}")
    check("3. the sector's far edge, 5 pi/8, costs 5 pi omega / 8", abs(OMEGA * 5 * mp.pi / 8 - mp.mpf("7.5055")) < mp.mpf("0.001"))

    # 4. angles
    b_sing = SIGMA_F / (2 * OMEGA)
    b_bar = mp.mpf("0.736") / (2 * OMEGA)
    check("4. F's singularities reach the label at beta = 0.187, the bar sigma <= 0.736 allows 0.0963 (5.5 degrees)",
          abs(b_sing - mp.mpf("0.187")) < mp.mpf("0.001") and abs(b_bar - mp.mpf("0.0963")) < mp.mpf("0.0002")
          and abs(mp.degrees(b_bar) - mp.mpf("5.52")) < mp.mpf("0.02"),
          f"sigma_F {mp.nstr(SIGMA_F, 5)}, beta {mp.nstr(b_sing, 4)}, {mp.nstr(b_bar, 4)} = {mp.nstr(mp.degrees(b_bar), 4)} deg")

    # 5. outer label from the centre, theta - omega ln(1 - x^2), principal log, |x| = 1e3
    r = mp.mpf(1000)
    rows = []
    for phi in (mp.mpf("1e-9"), mp.pi / 8, mp.pi / 4, mp.pi / 4 + mp.mpf("0.15"), mp.pi / 2 - mp.mpf("1e-9")):
        x = xi(r, phi)
        outer = -OMEGA * mp.im(mp.log(1 - x**2))
        inner = -2 * OMEGA * mp.im(mp.log(x))
        rows.append((phi, outer, inner))
        print(f"     arg x = {mp.nstr(phi, 6):>9}:  Im outer label {mp.nstr(outer, 6):>9}   Im inner label {mp.nstr(inner, 6):>9}")
    good = all(abs(o - OMEGA * (mp.pi - 2 * p)) < mp.mpf("0.01") and abs(o - i - mp.pi * OMEGA) < mp.mpf("0.01") for p, o, i in rows)
    check("5. outer label shift = omega (pi - 2 phi), reaching pi omega = 12.0 on the Stokes line; outer - inner = pi omega",
          good, f"pi omega = {mp.nstr(mp.pi * OMEGA, 6)}")
    print("all checks hold" if ok else "SOME CHECK FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
