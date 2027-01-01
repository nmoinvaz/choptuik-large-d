#!/usr/bin/env python3
"""one_strength_modes.py [--n=10] [--mutate=friction]: the self-similar spherical perturbations of the uniform collapse
(#1331; notes/WHICH_SOLUTION.md 12.9).  With a = T^(1/(n+1)) in d = n + 1 space dimensions the conformal time eta goes as
T^(n/(n+1)) and a perturbation psi (the field, or the comoving curvature) obeys psi_ee + (d - 1)(a'/a) psi_e = psi_rr + (d - 1) psi_r / r,
(d - 1)(a'/a) = 1/eta.  The solutions eta^(-l) 2F1(l/2, l/2; d/2; (r/eta)^2) are regular at the center; at the cone z = (r/eta)^2 = 1
the piece (1 - z)^(d/2 - l) has the coefficient B = G(c) G(a + b - c) / (G(a) G(b)) with c = d/2, a = b = l/2, so the mode is smooth
at the cone only where B = 0: l = 0, -2, -4, ... (a a non-positive integer).  A mode eta^(-l) grows toward eta = 0 for l > 0.
Prints the residual of the equation for three l and B for l from 4 down to -6, and exits 1 when the residual is above 1e-20 or when
a growing l (> 0) has B = 0.  --mutate=friction uses 2/eta for the friction and must exit 1."""
import sys

import mpmath as mp

import one_strength as OS


def residual(l, d, fr, eta=mp.mpf("1.3"), r=mp.mpf("0.7")):
    mp.mp.dps = 40
    a = mp.mpf(l) / 2
    psi = lambda e, x: e ** (-l) * mp.hyp2f1(a, a, mp.mpf(d) / 2, (x / e) ** 2)
    ee = mp.diff(psi, (eta, r), (2, 0))
    e1 = mp.diff(psi, (eta, r), (1, 0))
    rr = mp.diff(psi, (eta, r), (0, 2))
    r1 = mp.diff(psi, (eta, r), (0, 1))
    return abs(ee + fr * e1 / eta - rr - (d - 1) * r1 / r)


def coef(l, d):
    a, c = mp.mpf(l) / 2, mp.mpf(d) / 2
    return mp.gamma(c) * mp.gamma(2 * a - c) / (mp.gamma(a) ** 2) if a > 0 or a != int(a) else mp.mpf(0)


def main(argv):
    kw, _ = OS.args(argv)
    n = int(kw.get("n", 10))
    d = n + 1
    fr = 2 if kw.get("mutate") == "friction" else 1
    bad = 0
    print(f"d = {d} space dimensions, friction {fr}/eta")
    print(f"{'l':>6} {'residual':>10}")
    for l in (mp.mpf("0.7"), 2, -2):
        x = residual(l, d, fr)
        bad += x > 1e-20
        print(f"{float(l):6.1f} {mp.nstr(x, 3):>10}")
    print(f"{'l':>6} {'B':>12}  regular at the cone")
    for l in range(4, -7, -1):
        b = coef(l, d)
        if l > 0 and b == 0:
            bad += 1
        print(f"{l:6d} {mp.nstr(b, 5):>12}  {'yes' if b == 0 else 'no'}")
    print("FAIL" if bad else "PASS")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
