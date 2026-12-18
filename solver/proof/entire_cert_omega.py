#!/usr/bin/env python3
"""The zero of S_1(A, w) across w: a Krawczyk test in (A, w/w_inf) for the amplitude series in G form, conditional
on three named hypotheses (proof/P5_scope.md step 1, issue #353; the fixed-w Rouche step is entire_cert_rig.py).

Notation. x = A^2, w = omega/omega_inf (the scans' wf, omega = wf 2 pi / 1.64389375), t = (w - 1)/0.01, so the nodes
w = 0.99, 1.00, 1.01 are t = -1, 0, 1 (exactly the binary values of the files' wf floats). S_1/S_1^(1) = sum_k sigma_k(w)
x^k, and G(x, t) = e^{-kbar x} S_1/S_1^(1) with kbar a fixed complex number (it has the zeros of S_1: e^{-kbar x} and
S_1^(1) = -i/(Gamma(a) Gamma(b)) do not vanish). G_K(x, t) = sum_(m<=K) sigma_m(t) x^m E_(K-m)(kbar x), E_n(z) =
sum_(j<=n) (-z)^j/j!, is its Taylor truncation in x (the g_k of entire_cert_rig.py summed by m).

The hypotheses, each a named assumption (the code proves nothing about them; the checks below can falsify them):
  (H_sigma) At each node t_i and each m <= K, |sigma_m(t_i) - s_m(t_i)| <= rad_m(t_i), s the file's 20-digit value and
      rad = MU_SIGMA (fit error + J spread) + the rounding of s: the fit error from sigma_err_fit.recompute (a1 from the
      960-bit scan39J1000 file at the same wf) or the stored sigma_err, the J spread |s(J 1250) - s(J 1500)| at the same
      wf where both exist, else the largest relative spread at that order over the nodes that have one, times
      |s_m(t_i)|; the rounding is half_units' bound of |s - the run's value| in each of the real and imaginary parts,
      summed. It is a bound, not an estimate, so MU_SIGMA does not multiply it, and (H_sigma) holds when the run's
      value is within MU_SIGMA (fit error + J spread) of sigma_m. At m <= 7 the rounding is the larger term.
  (H_T) At each node t_i and every k > K, |g_k(t_i)| <= C r^k / Gamma(k + b), g_k the x^k coefficient of G(., t_i).
      Rule, fixed before the run: kbar = entire_cert.best_kbar on the w_inf series at K, rounded to 6 digits; r = the
      largest |kappa - kbar| over the ratio-law far ends kappa (entire_cert.ratio_fit over k = 6..K-1 and the late
      window k = 12..K-1, at every node) and the m = 5 Prony exponents at w_inf (when that solve is regular; a smaller m
      gave spurious far exponents on the planted function), rounded up to 4 digits; b = the
      smallest Re beta of those fits, rounded down to 3 digits; C = MU_T max_(4<=k<=K, nodes) |g_k| Gamma(k + b) / r^k,
      rounded up to 3 digits. Larger r and smaller b extrapolate more conservatively than the fit.
  (H_omega) G is analytic on a neighbourhood of the closed polydisc P = {|x - x_c| <= RHO_X} x {|t| <= RHO_T} and
      |G| <= M there. Rule, fixed before the run: x_c = A_c^2 at the computed zero, RHO_X = 0.05, RHO_T = 10 (|w - 1|
      <= 0.1, a sixth of the radius of analyticity 0.62 that homega_interp.py measured on the late sigma_k), and
      M = MU_W max over the torus |x - x_c| = RHO_X, |t| = RHO_T (NTH x NPH samples) of the quadratic in t through the
      computed G_22 at t = -1, 0, 1, rounded up to 3 digits (the quartic through G_19 at all five nodes is printed
      beside it and not used, so that the nodes 0.995 and 1.005 stay held out: with it, a corrupted held-out node
      inflated M and passed T2 and T3 on the planted function).

What the code proves, given the three: G(x, t) = sum_i L_i(t) G(x, t_i) + E(x, t) with E Hermite's remainder
(1/2 pi i) closed integral over |z| = RHO_T of G(x, z) omega(t) / (omega(z) (z - t)) dz, omega(t) = prod (t - t_i),
bounded with M and its t- and x-derivatives (the x one by Cauchy on |x' - x| <= RHO_X - |x - x_c|); G(x, t_i) is G_K
plus at most delta + tail, delta = sum_m rad_m |x^m E_(K-m)(kbar x)| (and its x-derivative) and tail the (H_T) sum.
The node polynomials are Taylor-shifted to x_c and evaluated on the box in arb, so the enclosures do not suffer the
cancellation of the G_K terms (|sigma_m| x^m |E_(K-m)| reaches 2e4). In the box X = [A_c +- h] x [w_c +- h], with
F = (Re G, Im G)(A^2, w), the Krawczyk image K(X) = y - Y F(y) + (I - Y F'(X))(X - y) (krawczyk.krawczyk, Krawczyk
1969) lies in the interior of X: S_1(A, w) has exactly one zero in X, it is simple, and it lies in K(X). Nothing is
proved without (H_sigma), (H_T) at the three nodes and (H_omega); the status word is *conditional*.

The checks that can falsify a hypothesis or the code (each has a mutation that must make it fire):
  T0  (H_sigma)'s rounding term (real stage): values known to 300 bits, the planted sigma_0..sigma_22 at the three nodes
      and two that are written with dropped zeros ('1.0', '10.0'), and two just above half points, are written as
      amp_flint_par.py writes sigma_str; each part lies within its term of its string, and at the radius 1e-25 |v|
      without the term, below the rounding as the rule's radii are at m <= 7, some part misses (mutations nohalf: no
      rounding term anywhere in the run; half: exactly half a unit, which the values above half points exceed);
  C1  the Krawczyk inclusion at the pre-registered box h = 1e-4 (mutations box, tail, homega, coef);
  T1  (H_T) at K = 22 on the held-out orders g_23, g_24 at w_inf (the K 49 files, J 1250 and J 1500), and T1b the same
      rule at K = 19 (calibrated on the five nodes) on the held-out g_20..g_22 at the three nodes and g_23, g_24 at
      w_inf: |g_k| / bound < 1 (mutations holdT: sigma_23 at w_inf scaled by 1 + 1e-6, for T1; node10: sigma_10 at
      1.01 scaled by 1 + 1e-7, for T1b);
  T2  (H_omega) at the held-out nodes 0.995, 1.005: the enclosure of G(x, +-1/2) by interpolation through the three
      nodes and E must meet the direct one, G_19 +- (delta + tail of the K = 19 rule), at x_c, x_c +- RHO_X/2,
      x_c +- i RHO_X/2 (mutation node: the held-out node 0.995 scaled by 2 at every order; T2 resolves a
      discrepancy above the remainder bound at t = +-1/2, 4.9e-4 M, so it is weaker than T3);
  T3  the computed (midpoint) miss of the three-node quadratic of G_19 at t = +-1/2 is below the (H_omega) remainder
      bound there (mutation holdout: M / 1e4);
  T4  the quartic through the five G_19(x_c, t_j) has |a_j| <= M / RHO_T^j, j = 1..4 (Cauchy's estimate; evidence);
  T5  RHO_T <= R_min / 3, R_min the smallest radius |a3/a4| of logs/homega_interp.json over k = 5..19 (the planted
      run checks its own pole instead).
The planted stage runs the same code on S(x, t) = e^{k1(t) x} + c(t) e^{k2(t) x}, k1 with a pole at t = 40 and c(t)
placing the zero at x = xi(t) = 7.4 + (0.0004 - 0.077i)(t - t*), real only at t* = 0.0003: the true zero
(A, w) = (sqrt 7.4, 1.000003) must lie in the certified box, the rule constants must dominate the exact ones (P2: the
(H_T) rule against |g_k| for k = K+1..K+60 at the nodes; P3: M against a rigorous arb bound of |G| on the torus), and
the certificate must also pass with the exact constants (P4, an unconditional certificate of the planted zero). Two
checks there test the enclosures themselves against exact values (the review's probes Q1 and Q2, proof/P5_cert_review.md
finding 3), since P1 and P4 would pass a bound too small by less than the margin:
  Q1  hermite() against the exact remainder of the interpolation of f(x, t) = e^(x - x_c)/(15 - t) through t = -1, 0,
      1, which is e^(x - x_c) omega(t)/(omega(15) (15 - t)), at 24 points (|E|, dE/dt, dE/dx; |f| <= e^RHO_X / 5 on
      the polydisc): |true| / bound < 1 (mutation hermite: hermite()'s bounds / 30, everywhere in the run);
  Q2  Model with P4's exact constants: the node enclosures of G, dG/dx at x_c, x_c +- 0.04 and the box enclosures of
      G, dG/dA, dG/dw at the 9 points (A_c + {0, +-0.9e-4}, w_c + {0, +-0.9e-4}) of the box h = 1e-4 contain the exact
      values (the planted G written again in mpmath, derivatives by mpmath.diff at 60 digits; mutation node11:
      sigma_11 at the node 0.99 scaled by 1 + 1e-9, which the (H_sigma) radii, 1e-11 relative, do not cover).

    python3 entire_cert_omega.py planted [--mutate=box|tail|homega|holdout|node|node10|holdT|coef|hermite|node11]
    python3 entire_cert_omega.py real    [--mutate=box|tail|homega|holdout|node|node10|holdT|coef|nohalf|half]
Exit 0: no mutation and every check passes, or a mutation and its check fires. Exit 1 otherwise.
"""
import contextlib
import io
import json
import math
import os
import sys
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal
from fractions import Fraction

import mpmath as mp
import numpy as np
from flint import acb, acb_poly, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
AMP = os.path.join(HERE, "..", "inner_amp")
sys.path.insert(0, HERE)
sys.path.insert(0, AMP)
import entire_cert as EC                     # noqa: E402  best_kbar, ratio_fit, prony
import entire_cert_rig                       # noqa: E402,F401  (sets ctx.prec = 300)
import homega_interp as HI                   # noqa: E402  the five J 1250 node files
import sigma_err_fit as SEF                  # noqa: E402
from krawczyk import krawczyk                # noqa: E402
import la  # noqa: E402

ctx.prec = 300
DPS = 60   # set in main(), so that an import leaves the caller's precision alone
U = acb(arb(0, 1), arb(0, 1))               # e U contains the disc of radius e

K_MAIN, K_HOLD = 22, 19
MU_SIGMA, MU_T, KMIN_T, WIN_LATE = 10, 2, 4, 12
RHO_T, MU_W, NTH, NPH = 10, 4, 64, 256
RHO_X_STR = "0.05"
RHO_X = arb(RHO_X_STR)                      # a ball around the decimal 0.05, so the Cauchy circle stays in the polydisc
H_HEAD = 1e-4
H_SCAN = (1e-6, 1e-5, 1e-4, 1e-3, 2e-3, 5e-3)
MUTS = {"box": "C1", "tail": "C1", "homega": "C1", "coef": "C1", "holdT": "T1", "node10": "T1b", "node": "T2",
        "holdout": "T3", "hermite": "Q1", "node11": "Q2", "nohalf": "T0", "half": "T0"}
PLANTED_ONLY = ("hermite", "node11")        # their checks Q1 and Q2 test the enclosures against the planted function
REAL_ONLY = ("nohalf", "half")              # T0 tests the rounding term, which only the real stage's strings carry
HERMITE_DIV = 1                             # the mutation hermite sets 30: hermite()'s bounds / 30
HALF = 1                                    # the mutation nohalf sets 0: half_units() returns zeros
HALF_UNITS = Decimal("0.501")               # the mutation half sets 0.5, which T0's values above a half point exceed
WRITTEN_DIGITS = 20                         # amp_flint_par.py's nstr(., 20)

MAIN = {0.99: "scan45J1250/sigF_w0.9900_K45_J1250_p1280.json", 1.0: "scan45J1250/sigF_w1.0000_K45_J1250_p1280.json",
        1.01: "scan45J1250/sigF_w1.0100_K45_J1250_p1280.json"}
J15 = {0.99: "scan43J1500/sigF_w0.9900_K43_J1500_p1280.json", 1.0: "scan43J1500/sigF_w1.0000_K43_J1500_p1280.json",
       1.01: "scan43J1500/sigF_w1.0100_K43_J1500_p1280.json"}
J15_TOP = "scan45J1500/sigF_w1.0000_K45_J1500_p1280.json"
A1 = {0.99: "scan39J1000/sigF_w0.9900_K39_J1000_p960.json", 1.0: "scan39J1000/sigF_w1.0000_K39_J1000_p960.json",
      1.01: "scan39J1000/sigF_w1.0100_K39_J1000_p960.json"}
HOLD = {0.995: "scan39J1250p960/sigF_w0.9950_K39_J1250_p960.json",
        1.005: "scan39J1250p960/sigF_w1.0050_K39_J1250_p960.json"}
K49 = {"J1250": "scan49J1250/sigF_w1.0000_K49_J1250_p1280.json", "J1500": "scan49J1500/sigF_w1.0000_K49_J1500_p1280.json"}
CHECKS = {}


def check(name, ok, msg):
    CHECKS[name] = CHECKS.get(name, True) and bool(ok)
    print(f"  {'PASS' if ok else 'FAIL'}  {name}: {msg}", flush=True)
    return ok


def up(x, n):
    """x rounded up to n significant digits, as a decimal string"""
    d = Decimal(repr(float(x) * (1 + 1e-12)))
    q = Decimal(1).scaleb(d.adjusted() - n + 1)
    return str(d.quantize(q, rounding=ROUND_CEILING))


def down(x, n):
    d = Decimal(repr(float(x) * (1 - 1e-12) if x > 0 else float(x) * (1 + 1e-12)))
    q = Decimal(1).scaleb(d.adjusted() - n + 1)
    return str(d.quantize(q, rounding=ROUND_FLOOR))


def outward(a, n=12):
    """the arb a as [lo, hi] with n significant digits, rounded outward"""
    lo, hi = math.nextafter(float(a.lower()), -math.inf), math.nextafter(float(a.upper()), math.inf)
    q = Decimal(1).scaleb(Decimal(repr(abs(hi) if hi else 1.0)).adjusted() - n + 1)
    return (str(Decimal(repr(lo)).quantize(q, rounding=ROUND_FLOOR)),
            str(Decimal(repr(hi)).quantize(q, rounding=ROUND_CEILING)))


# ---------------------------------------------------------------------------------------------------------- data

def t_of(wf):
    return (arb(wf) - 1) * 100                # exact: the file's wf is a binary float


def node(wf, mid, rad, K):
    return {"wf": wf, "t": t_of(wf), "mid": mid[:K + 1], "rad": rad[:K + 1], "K": K,
            "mp": [mp.mpc(mp.mpf(z.real.mid().str(40, radius=False)), mp.mpf(z.imag.mid().str(40, radius=False)))
                   for z in mid]}


def strs(fn):
    return json.load(open(os.path.join(AMP, fn)))["sigma_str"]


def to_acb(ss):
    return [acb(arb(a), arb(b)) for a, b in ss]


def half_units(ss):
    """n and, for each [real, imaginary] pair of a node file's sigma_str, an upper bound of each part's rounding:
    (1/2 + 1/1000) of a unit in the n-th significant digit, as an arb.

    amp_flint_par.py writes each part as mpmath's nstr(x, n), n = 20, x the run's ball midpoint read at 60 digits (to_mp,
    under 1e-40 unit from it). nstr keeps n significant digits, in fixed notation ('-0.053971852430424362539') or as
    'd.ddd...e-6', and drops trailing zeros but keeps '.0' (sigma_0 = 1 is written '1.0'), so the unit is read from the
    string's exponent, not from its last written digit. mpmath's to_str rounds half up a decimal floored at n + 3
    digits and 10 more bits (to_digits_exp), under 3e-6 unit, so s is within 1/2 + 3e-6 unit of the midpoint. A longer
    string, or one outside to_digits_exp's range (|exponent| < 1000 here), is refused."""
    if any(len(Decimal(p).as_tuple().digits) > WRITTEN_DIGITS or abs(Decimal(p).adjusted()) >= 1000
           for pair in ss for p in pair):
        raise ValueError("a sigma_str part outside what half_units' bound covers (more than 20 digits or |exp| >= 1000)")
    n = WRITTEN_DIGITS
    return n, [[arb(str(HALF_UNITS.scaleb(Decimal(p).adjusted() - n + 1))) * HALF for p in pair] for pair in ss]


def above_half(q):
    """the largest 203-bit float below the first point of to_digits_exp's grid 2^-(86 - exp - bc) above the half point
    q (a 21-digit decimal ending in 5): nstr(., 20) truncates it, more than half a unit from it"""
    two = lambda e: Fraction(1 << e) if e >= 0 else Fraction(1, 1 << -e)
    Q = Fraction(Decimal(q))
    p = Q.numerator.bit_length() - Q.denominator.bit_length()
    p += Q >= two(p)                                          # p = floor(log2 Q) + 1
    g = math.ceil(Q * two(86 - p))                            # the grid point above Q, in units of 2^(p - 86)
    return arb((g * 2 ** (203 - 86) - 1, p - 203))


def mpabs(a, b):
    with mp.workdps(40):
        return float(abs(mp.mpc(mp.mpf(a[0]), mp.mpf(a[1])) - mp.mpc(mp.mpf(b[0]), mp.mpf(b[1]))))


def real_data():
    """the node files, the (H_sigma) radii by the rule, the held-out nodes, the five-node set and the K 49 series"""
    spread, rel = {}, {}
    for wf, fn in MAIN.items():
        s12, s15 = strs(fn), strs(J15[wf])
        spread[wf] = [mpabs(s12[k], s15[k]) for k in range(len(s15))]
        rel[wf] = [spread[wf][k] / float(abs(mp.mpc(*map(mp.mpf, s12[k])))) for k in range(len(s15))]
    s12, s15 = strs(MAIN[1.0]), strs(J15_TOP)
    top_rel = mpabs(s12[K_MAIN], s15[K_MAIN]) / float(abs(mp.mpc(*map(mp.mpf, s12[K_MAIN]))))
    relmax = [max(rel[wf][k] for wf in rel) for k in range(K_MAIN)] + [top_rel]
    nodes, info, qinfo, ns = [], {}, {}, set()
    for wf, fn in MAIN.items():
        r = json.load(open(os.path.join(AMP, fn)))
        a1 = SEF.a1_of(json.load(open(os.path.join(AMP, A1[wf]))))
        rows = SEF.recompute(r, a1)
        mid = to_acb(r["sigma_str"])
        n, hu = half_units(r["sigma_str"])
        rad = []
        for k in range(K_MAIN + 1):
            fit = rows[k][2] + rows[k][3]
            sp = spread[wf][k] if k < len(spread[wf]) else (top_rel * float(abs(mid[k])) if wf != 1.0 else
                                                           mpabs(r["sigma_str"][k], strs(J15_TOP)[k]))
            rad.append(arb(up(MU_SIGMA * (fit + sp), 3)))
        q = [hu[k][0] + hu[k][1] for k in range(K_MAIN + 1)]              # the strings' rounding, both parts
        nodes.append(dict(node(wf, mid, [rad[k] + q[k] for k in range(K_MAIN + 1)], K_MAIN), q=q))
        info[wf] = [float(rad[k]) / float(abs(mid[k])) for k in range(K_MAIN + 1)]
        qinfo[wf], ns = [float(q[k]) / float(abs(mid[k])) for k in range(K_MAIN + 1)], ns | {n}
    hold = []
    for wf, fn in HOLD.items():
        r = json.load(open(os.path.join(AMP, fn)))
        mid = to_acb(r["sigma_str"])
        n, hu = half_units(r["sigma_str"])
        rad = [arb(up(MU_SIGMA * (r["sigma_err"][k] + relmax[k] * float(abs(mid[k]))), 3)) for k in range(K_HOLD + 1)]
        q = [hu[k][0] + hu[k][1] for k in range(K_HOLD + 1)]
        hold.append(dict(node(wf, mid, [rad[k] + q[k] for k in range(K_HOLD + 1)], K_HOLD), q=q))
        info[wf] = [float(rad[k]) / float(abs(mid[k])) for k in range(K_HOLD + 1)]
        qinfo[wf], ns = [float(q[k]) / float(abs(mid[k])) for k in range(K_HOLD + 1)], ns | {n}
    five = []
    for tl, fn in sorted(HI.FILES.items()):                         # radii never read: its uses take midpoints only
        r = json.load(open(fn))
        five.append(node(r["wf"], to_acb(r["sigma_str"]), [arb(0)] * len(r["sigma_str"]), K_HOLD))
    k49 = {}
    for (lab, fn), ref in zip(K49.items(), (MAIN[1.0], J15_TOP)):
        ss = strs(fn)
        same = sum(ss[k] == strs(ref)[k] for k in range(K_MAIN + 1))
        check("K49", same == K_MAIN + 1, f"{lab}: sigma_0..sigma_22 equal {ref.split('/')[0]}'s w_inf strings "
                                         f"({same} of 23)")
        k49[lab] = to_acb(ss)
    print("(H_sigma) radii / |s_k|, by the rule (10 (fit error + J spread)), largest over k: "
          + ", ".join(f"wf {wf}: {max(v):.1e} (k {v.index(max(v))})" for wf, v in info.items()))
    span = lambda ks: f"{ks[0]}-{ks[-1]}" if ks and ks == list(range(ks[0], ks[-1] + 1)) else ", ".join(map(str, ks))
    over = {wf: [k for k, (a, b) in enumerate(zip(info[wf], qinfo[wf])) if b > a] for wf in info}
    print(f"(H_sigma) radii plus the strings' rounding (half_units, n {'/'.join(map(str, sorted(ns)))} digits): it is "
          "larger than the rule's radius at " + ", ".join(f"wf {wf}: k {span(ks) or 'none'}" for wf, ks in over.items())
          + f"; rounding / |s_k| at most {max(max(v) for v in qinfo.values()):.1e}")
    return {"nodes": nodes, "hold": hold, "five": five, "k49": k49, "radinfo": info, "radround": qinfo}


def t0_rounding():
    """T0: half_units() on values known to 300 bits, written as amp_flint_par.py writes sigma_str (nstr at 20 digits of
    the midpoint read at 60 digits, as amp_flint.to_mp reads it): the planted sigma_0..sigma_22 at the three nodes, two
    values written with dropped zeros and two just above half points (above_half), which nstr leaves more than half a
    unit away. Every part must lie within its term of its string, and at the radius 1e-25 |v| without the term, below
    the rounding, at least one part must miss"""
    P = Planted()
    vals = [z for wf in (0.99, 1.0, 1.01) for z in P.sigma(t_of(wf), K_MAIN)]
    vals += [acb(arb("1.000000000000000000049"), arb("0.25")),                  # written '1.0' and '0.25'
             acb(arb("9.999999999999999999996"), arb("-1.23456789012345678949e-6"))]   # '10.0' and 'd.ddd...e-6'
    vals += [acb(above_half(a), -above_half(b)) for a, b in (("0.123456789012345678905", "7.77777777777777777775e-9"),
             ("1.11111111111111111115", "0.000314159265358979323845"))]   # off by more than half a unit
    with mp.workdps(60):
        ss = [[mp.nstr(mp.ldexp(mp.mpf(int(m)), int(e)), 20) for m, e in (z.real.mid().man_exp(), z.imag.mid().man_exp())]
              for z in vals]
    n, hu = half_units(ss)
    inside, miss, worst, parts = 0, 0, 0.0, 0
    for v, s, h in zip(vals, to_acb(ss), hu):
        for a, b, q in ((v.real, s.real, h[0]), (v.imag, s.imag, h[1])):
            d, base = abs(a - b), arb("1e-25") * abs(a)
            inside, miss, parts = inside + bool(d <= q), miss + bool(d > base), parts + 1
            worst = max(worst, float(d.upper() / q)) if q > 0 else worst
    check("T0", inside == parts and miss > 0, f"{inside} of {parts} parts of {len(vals)} planted values lie within "
                                             f"half_units' term of their strings (n {n} digits; largest |v - s| / term "
                                             f"{f'{worst:.3f}' if worst else 'none'}); at the radius 1e-25 |v| without "
                                             f"the term, {miss} of {parts} miss")
    return {"n": n, "parts": parts, "inside": inside, "miss_without": miss, "worst": worst}


class Planted:
    """S(x, t) = e^{k1 x} + c e^{k2 x}, zero at x = xi(t), real at t* only; k1 has a pole at t = 40"""
    tstar = arb("0.0003")
    lam = acb("0.0004", "-0.077")

    def k1(self, t):
        return acb("1.30", "1.05") + acb("0.004") * t / (1 - t / 40)

    def k2(self, t):
        return acb("0.72", "0.20") + acb("0.003") * t

    def xi(self, t):
        return 7.4 + self.lam * (t - self.tstar)

    def c(self, t):
        return -la.exp((self.k1(t) - self.k2(t)) * self.xi(t))

    def sigma(self, t, kmax):
        a, b, c = self.k1(t), self.k2(t), self.c(t)
        return [(a ** k + c * b ** k) / math.factorial(k) for k in range(kmax + 1)]

    def G(self, x, t, kb):
        return la.exp((self.k1(t) - kb) * x) + self.c(t) * la.exp((self.k2(t) - kb) * x)

    def gk(self, t, kb, k):
        return ((self.k1(t) - kb) ** k + self.c(t) * (self.k2(t) - kb) ** k) / math.factorial(k)


def measured(sig, k_err=1e-12):
    """the planted (H_sigma): midpoints off by 3e-13 relative (alternating sign), radii 10 x 1e-12 relative"""
    mid = [acb(z.real.mid(), z.imag.mid()) * (1 + 3e-13 * (-1) ** k) for k, z in enumerate(sig)]
    mid = [acb(z.real.mid(), z.imag.mid()) for z in mid]
    rad = [arb(up(MU_SIGMA * k_err * float(abs(z)), 3)) for z in sig]
    return mid, rad


def planted_data(P):
    nodes, hold, five = [], [], []
    for wf in (0.99, 1.0, 1.01):
        mid, rad = measured(P.sigma(t_of(wf), K_MAIN + 2))
        nodes.append(node(wf, mid, rad, K_MAIN))
    for wf in (0.995, 1.005):
        mid, rad = measured(P.sigma(t_of(wf), K_HOLD))
        hold.append(node(wf, mid, rad, K_HOLD))
    for wf in (0.99, 0.995, 1.0, 1.005, 1.01):
        mid, _ = measured(P.sigma(t_of(wf), K_HOLD))
        five.append(node(wf, mid, [arb(0)] * (K_HOLD + 1), K_HOLD))
    mid49, _ = measured(P.sigma(t_of(1.0), K_MAIN + 2))
    return {"nodes": nodes, "hold": hold, "five": five, "k49": {"exact": mid49}, "radinfo": {}}


# ------------------------------------------------------------------------------------------------- the pieces

def gcoef(mid, kb, kmax):
    e = [(-kb) ** j / math.factorial(j) for j in range(kmax + 1)]
    return [sum((mid[m] * e[k - m] for m in range(k + 1)), acb(0)) for k in range(kmax + 1)]


def ratio_fit_w(sig, K, k0):
    rat = [complex(sig[k] / sig[k + 1]) for k in range(K)]
    ks = np.arange(k0, K)
    A = np.vstack([ks, np.ones_like(ks)]).T.astype(complex)
    c = np.linalg.lstsq(A, np.array(rat[k0:K]), rcond=None)[0]
    return 1 / c[0], c[1] / c[0]


def kbar_rule(centre, K):
    kb, _ = EC.best_kbar(centre["mp"][:K + 1], K)
    return acb(mp.nstr(kb.real, 6), mp.nstr(kb.imag, 6))


def ht_rule(nodes, kb, K, label):
    """(H_T)'s constants by the rule of the docstring, calibrated on the given nodes at orders k <= K"""
    kbc = complex(kb.real.mid(), kb.imag.mid())
    cands, bs = [], []
    for nd in nodes:
        for k0 in (6, WIN_LATE):
            kap, beta = ratio_fit_w(nd["mp"], K, k0)
            cands.append(kap)
            bs.append(beta.real)
    centre = min(nodes, key=lambda nd: abs(float(nd["t"].mid())))
    arc = []
    try:                                                      # the m = 5 Prony exponents, when that solve is regular
        with contextlib.redirect_stdout(io.StringIO()):
            arc = EC.prony({1.0: centre["mp"][:K + 1]}, ms=(5,))
    except (ValueError, ZeroDivisionError):
        pass
    cands += [complex(z) for z in arc]
    far = max(cands, key=lambda z: abs(z - kbc))
    r_raw, b_raw = abs(far - kbc), min(bs)
    r, b = arb(up(r_raw, 4)), arb(down(b_raw, 3))
    Craw, arg = arb(0), None
    for nd in nodes:
        g = gcoef(nd["mid"], kb, K)
        for k in range(KMIN_T, K + 1):
            v = g[k].abs_upper() * (arb(k) + b).gamma() / r ** k
            if v > Craw:
                Craw, arg = v, (nd["wf"], k)
    C = arb(up(MU_T * float(Craw.upper()), 3))
    print(f"(H_T) rule at K {K} ({label}), kbar {kb.str(6)}: far end {far:.4f} (|t - kbar| {r_raw:.4f}; Prony points"
          f" {len(arc)}), b from the fits"
          f" {', '.join(f'{v:.2f}' for v in bs)}; r {r.str(5)}, b {b.str(4)}, max |g_k| Gamma(k + b)/r^k = "
          f"{float(Craw):.3g} at wf {arg[0]} k {arg[1]}, C = {MU_T} x max = {C.str(4)}")
    return {"C": C, "r": r, "b": b, "K": K, "far": [far.real, far.imag], "C_raw": float(Craw), "r_raw": r_raw,
            "b_raw": b_raw}


def ht_test(HT, series, kb, ks, name):
    """|g_k| / (C r^k / Gamma(k + b)) for the held-out orders; series: {label: mid list}"""
    worst, out = 0.0, []
    for lab, mid in series.items():
        g = gcoef(mid, kb, max(ks))
        for k in ks:
            ratio = g[k].abs_upper() / (HT["C"] * HT["r"] ** k / (arb(k) + HT["b"]).gamma())
            out.append((lab, k, float(ratio.upper())))
            worst = max(worst, float(ratio.upper()))
    check(name, worst < 1, f"(H_T) at K {HT['K']} on the held-out orders: |g_k| / bound = "
                           + ", ".join(f"{lab} k {k}: {v:.3g}" for lab, k, v in out))
    return out


_tail_cache = {}


def exact_key(a):
    """a hashable key that determines the arb a exactly: its midpoint and radius as (mantissa, exponent) pairs"""
    (m, e), (rm, re) = a.mid().man_exp(), a.rad().man_exp()
    return int(m), int(e), int(rm), int(re)


def tail(HT, R, deriv=0):
    """an arb upper bound of sum_(k>K) C r^k R^k / Gamma(k + b), or of sum k C r^k R^(k-1) / Gamma(k + b); cached on
    the exact R, C, r and b, so that a larger R never reuses the bound of a smaller one"""
    key = (exact_key(HT["C"]), exact_key(HT["r"]), exact_key(HT["b"]), HT["K"], exact_key(R), deriv)
    if key in _tail_cache:
        return _tail_cache[key]
    C, b, q0, K = HT["C"], HT["b"], HT["r"] * R, HT["K"]
    N = K + 300
    s, term = arb(0), None
    for k in range(K + 1, N + 1):
        term = C * q0 ** k / (arb(k) + b).gamma() * (arb(k) / R if deriv else 1)
        s += term
    q = q0 / (N + b) * (arb(N + 1) / N if deriv else 1)        # the ratio of consecutive terms past N
    if not (q < 1):
        raise ValueError("the tail terms do not decrease yet at N")
    s += term * q / (1 - q)
    _tail_cache[key] = s.upper()
    return _tail_cache[key]


def delta(rad, kb, K, x):
    """upper bounds of |G_K - P| and |G_K' - P'| at x from the (H_sigma) radii: sum_m rad_m |x^m E_(K-m)(kbar x)| and
    sum_m rad_m |m x^(m-1) E_(K-m) - kbar x^m E_(K-m-1)|"""
    z = kb * x
    E, s, term = [acb(0)], acb(0), acb(1)
    for j in range(K + 1):
        s += term
        E.append(s)                                           # E[n + 1] = E_n(z)
        term = term * (-z) / (j + 1)
    xp = [acb(1)]
    for m in range(1, K + 1):
        xp.append(xp[-1] * x)
    d, dp = arb(0), arb(0)
    for m in range(K + 1):
        d += rad[m] * (xp[m] * E[K - m + 1]).abs_upper()
        dp += rad[m] * ((m * xp[m - 1] if m else acb(0)) * E[K - m + 1] - kb * xp[m] * E[K - m]).abs_upper()
    return d.upper(), dp.upper()


def lagrange(ts, t):
    L, Lp = [], []
    for i, ti in enumerate(ts):
        den, num, dnum = arb(1), acb(1), acb(0)
        for j, tj in enumerate(ts):
            if j != i:
                den *= ti - tj
                dnum = dnum * (t - tj) + num
                num = num * (t - tj)
        L.append(num / den)
        Lp.append(dnum / den)
    return L, Lp


def hermite(M, ts, t, dx, rho_t=RHO_T):
    """Hermite's remainder of the interpolation through the nodes ts at t, for |G| <= M on the polydisc: upper bounds
    of |E|, |dE/dt| and |dE/dx| (the last by Cauchy on |x' - x| <= RHO_X - dx)"""
    rho, rx = arb(rho_t), RHO_X
    mw = arb(1)
    for ti in ts:
        mw *= (rho - abs(ti)).lower()                         # min over |z| = rho of |omega(z)|
    om, dom = acb(1), acb(0)
    for ti in ts:
        dom = dom * (t - ti) + om
        om = om * (t - ti)
    at = acb(t).abs_upper()
    if not (at < rho and mw > 0 and dx < rx):
        raise ValueError("the point is not inside the (H_omega) polydisc")
    om, dom = om.abs_upper(), dom.abs_upper()
    E = M * rho * om / (mw * (rho - at)) / HERMITE_DIV
    Et = M * rho / mw * (dom / (rho - at) + om / (rho - at) ** 2) / HERMITE_DIV
    Ex = E / (rx - dx)
    return E.upper(), Et.upper(), Ex.upper()


class Model:
    """G(x, t) = sum_i L_i(t) G(x, t_i) + E(x, t) with the node values G(x, t_i) in P_i(x) +- (delta + tail)"""

    def __init__(self, nodes, kb, HT, M, xc, rho_t=RHO_T):
        self.nodes, self.kb, self.HT, self.M, self.xc, self.rho_t = nodes, kb, HT, M, xc, rho_t
        self.ts = [nd["t"] for nd in nodes]
        self.P = [acb_poly(gcoef(nd["mid"], kb, nd["K"])) for nd in nodes]
        self.Q = [p(acb_poly([acb(xc), acb(1)])) for p in self.P]              # P_i(x_c + u)
        self.Qp = [q.derivative() for q in self.Q]

    def nodeval(self, i, x, deriv=False):
        """an enclosure of G(x, t_i) (or of its x-derivative) at the ball x"""
        nd = self.nodes[i]
        u = x - self.xc
        d, dp = delta(nd["rad"], self.kb, nd["K"], x)
        R = x.abs_upper()
        if deriv:
            return self.Qp[i](u) + (dp + tail(self.HT, R, 1)) * U
        return self.Q[i](u) + (d + tail(self.HT, R)) * U

    def enclose(self, A, w):
        """enclosures of G, dG/dA, dG/dw over the ball (A, w)"""
        x = acb(A * A)
        t = (w - 1) * 100
        dx = (x - self.xc).abs_upper()
        E, Et, Ex = hermite(self.M, self.ts, acb(t), dx, self.rho_t)
        L, Lp = lagrange(self.ts, acb(t))
        G, Gx, Gt = acb(0), acb(0), acb(0)
        for i in range(len(self.nodes)):
            N, Np = self.nodeval(i, x), self.nodeval(i, x, True)
            G += L[i] * N
            Gx += L[i] * Np
            Gt += Lp[i] * N
        return G + E * U, 2 * A * (Gx + Ex * U), 100 * (Gt + Et * U)


def centre_of(nodes, kb):
    """the zero of the midpoint model sum_i L_i(t) P_i(A^2) by Newton in (A, t), rounded to 13 digits"""
    P = [acb_poly(gcoef(nd["mid"], kb, nd["K"])) for nd in nodes]
    Pp = [p.derivative() for p in P]
    ts = [nd["t"] for nd in nodes]
    A, t = arb("2.7192"), arb(0)
    for _ in range(40):
        x = acb(A * A)
        L, Lp = lagrange(ts, acb(t))
        f = sum((L[i] * P[i](x) for i in range(3)), acb(0))
        fA = 2 * A * sum((L[i] * Pp[i](x) for i in range(3)), acb(0))
        ft = sum((Lp[i] * P[i](x) for i in range(3)), acb(0))
        J = mp.matrix([[mp.mpf(fA.real.mid().str(40, radius=False)), mp.mpf(ft.real.mid().str(40, radius=False))],
                       [mp.mpf(fA.imag.mid().str(40, radius=False)), mp.mpf(ft.imag.mid().str(40, radius=False))]])
        rhs = mp.matrix([-mp.mpf(f.real.mid().str(40, radius=False)), -mp.mpf(f.imag.mid().str(40, radius=False))])
        dA, dt = mp.lu_solve(J, rhs)
        A, t = arb(A.mid()) + arb(mp.nstr(dA, 30)), arb(t.mid()) + arb(mp.nstr(dt, 30))
    Ac = arb(A.mid().str(13, radius=False))
    wc = arb((1 + t / 100).mid().str(13, radius=False))
    return Ac, wc


def hw_rule(nodes, five, kb, xc, rho_t=RHO_T, verbose=True):
    """M = MU_W max over the torus of the node interpolants of the computed G (midpoints, double precision)"""
    xs = float(xc.mid()) + float(RHO_X) * np.exp(2j * np.pi * np.arange(NTH) / NTH)   # the rule samples in doubles
    ts = rho_t * np.exp(2j * np.pi * (np.arange(NPH) + 0.5) / NPH)
    out = []
    for group in (nodes, five):
        tt = [float(nd["t"].mid()) for nd in group]
        vals = []
        for nd in group:
            g = gcoef(nd["mid"], kb, nd["K"])
            c = np.array([complex(z.real.mid(), z.imag.mid()) for z in g])
            vals.append(np.polyval(c[::-1], xs))
        p = np.zeros((NTH, NPH), complex)
        for i, ti in enumerate(tt):
            Li = np.ones(NPH, complex)
            for j, tj in enumerate(tt):
                if j != i:
                    Li *= (ts - tj) / (ti - tj)
            p += vals[i][:, None] * Li[None, :]
        out.append(float(np.abs(p).max()))
    M = arb(up(MU_W * out[0], 3))
    if verbose:
        print(f"(H_omega) rule: x_c {xc.str(12)}, RHO_X {RHO_X_STR}, RHO_T {rho_t}; max on the torus of the three-node"
              f" quadratic {out[0]:.4g} (of the five-node quartic {out[1]:.4g}, not used); M = {MU_W} x {out[0]:.4g} = {M.str(4)}")
    return M, out


def g19(nd, kb, x, HT19):
    """an enclosure of G(x, t) at a held-out node from G_19 and the K = 19 rule's tail"""
    P = acb_poly(gcoef(nd["mid"], kb, K_HOLD))
    d, _ = delta(nd["rad"], kb, K_HOLD, x)
    return P(x) + (d + tail(HT19, x.abs_upper())) * U


def certify(model, Ac, wc, h, label="", verbose=True):
    y = [Ac, wc]
    G0, _, _ = model.enclose(Ac, wc)
    X = [Ac + arb(0, h), wc + arb(0, h)]
    _, GA, Gw = model.enclose(X[0], X[1])
    JX = [[GA.real, Gw.real], [GA.imag, Gw.imag]]
    ok, Kx, margins = krawczyk(y, [G0.real, G0.imag], JX, [arb(h), arb(h)])
    if verbose:
        b = lambda z: f"{float(z.mid()):.4g} +- {float(z.rad()):.2g}"
        print(f"   {label}h {h:g}: |G(y)| <= {float(G0.abs_upper()):.3g} (radius {float(G0.real.rad()):.2e}); J(X) "
              f"[[{b(GA.real)}, {b(Gw.real)}], [{b(GA.imag)}, {b(Gw.imag)}]]; K(X) in X with margins"
              f" {margins[0]:.3g}, {margins[1]:.3g} of {h:g}: {'CERTIFIED' if ok else 'NOT certified'}")
    return ok, Kx, margins


# ---------------------------------------------------- the planted stage's checks of the enclosures (Q1, Q2)

def exact_constants(P, nodes, kb):
    """the planted function's exact (H_T) constants for P4 and Q2: C = 1 + max |c(t_i)|, r = max |k_j(t_i) - kbar|,
    b = 1 (|g_k| <= (|k1 - kbar|^k + |c| |k2 - kbar|^k)/k!)"""
    return {"C": arb(up(float((1 + max(P.c(nd["t"]).abs_upper() for nd in nodes)).upper()), 6)),
            "r": arb(up(max(float(max((P.k1(nd["t"]) - kb).abs_upper(), (P.k2(nd["t"]) - kb).abs_upper()).upper())
                            for nd in nodes), 6)), "b": arb(1), "K": K_MAIN}


def q1_hermite():
    """Q1: hermite() against the exact Hermite remainder of f(x, t) = e^(x - x_c)/(15 - t) through t = -1, 0, 1, which
    is e^(x - x_c) omega(t)/(omega(15) (15 - t)), at real t and x - x_c = d; |f| <= e^RHO_X / 5 on the polydisc"""
    ts = [arb(-1), arb(0), arb(1)]
    M = la.exp(RHO_X) / 5
    w15 = arb(16 * 15 * 14)                                   # omega(15)
    worst = [0.0] * 3
    for t in ("-0.9", "-0.5", "-0.01", "0.01", "0.5", "0.9"):
        for d in ("0", "0.01", "0.03", "0.045"):
            tt, dd = arb(t), arb(d)
            om, dom = (tt + 1) * tt * (tt - 1), 3 * tt * tt - 1
            E = la.exp(dd) * om / (w15 * (15 - tt))
            Et = la.exp(dd) / w15 * (dom / (15 - tt) + om / ((15 - tt) * (15 - tt)))
            for n, (true, bound) in enumerate(zip((E, Et, E), hermite(M, ts, acb(tt), dd))):
                worst[n] = max(worst[n], float((abs(true) / bound).upper()))
    check("Q1", max(worst) < 1, f"hermite() dominates the exact remainder of e^(x - x_c)/(15 - t) through t = -1, 0, 1 "
                                f"at 24 points: largest |true| / bound for E, dE/dt, dE/dx {worst[0]:.3g}, "
                                f"{worst[1]:.3g}, {worst[2]:.3g}")
    return worst


def mp_planted():
    """the planted G of Planted, written again in mpmath for Q2"""
    k1 = lambda t: mp.mpc("1.30", "1.05") + mp.mpf("0.004") * t / (1 - t / 40)
    k2 = lambda t: mp.mpc("0.72", "0.20") + mp.mpf("0.003") * t
    xi = lambda t: 7.4 + mp.mpc("0.0004", "-0.077") * (t - mp.mpf("0.0003"))
    c = lambda t: -mp.exp((k1(t) - k2(t)) * xi(t))
    return lambda x, t, kb: mp.exp((k1(t) - kb) * x) + c(t) * mp.exp((k2(t) - kb) * x)


def mp_inside(z, v):
    """the acb ball z contains the 50-digit decimal of the mpc v"""
    return bool(z.real.contains(arb(mp.nstr(v.real, 50)))) and bool(z.imag.contains(arb(mp.nstr(v.imag, 50))))


def q2_enclosures(nodes, kb, Ac, wc, HTx, Mx, xc):
    """Q2: Model with the exact constants HTx, Mx; its node enclosures of G, dG/dx at x_c, x_c +- 0.04 and its box
    enclosures of G, dG/dA, dG/dw at the 9 points A_c + {0, +-0.9e-4}, w_c + {0, +-0.9e-4} against the exact values.
    Each point is a 50-digit decimal, read both by arb (a ball that contains it) and by mpmath at 60 digits, as are
    kbar (6-digit decimals) and the t_i (binary floats, exact in 60 digits): the mpmath values and mpmath.diff's
    derivatives are off by far less than the enclosures' radii (1e-4 and more), so the test is sharp, not rigorous."""
    model = Model(nodes, kb, HTx, Mx, xc)
    G = mp_planted()
    okn, okb, nn, nb = True, True, 0, 0
    with mp.workdps(60):
        kbm = mp.mpc(kb.real.mid().str(40, radius=False), kb.imag.mid().str(40, radius=False))
        Acm, wcm = mp.mpf(Ac.mid().str(40, radius=False)), mp.mpf(wc.mid().str(40, radius=False))
        for i, nd in enumerate(model.nodes):
            t = mp.mpf(nd["t"].mid().str(60, radius=False))
            for dx in ("0", "0.04", "-0.04"):
                xs = mp.nstr(Acm ** 2 + mp.mpf(dx), 50)
                x, xa = mp.mpf(xs), acb(arb(xs))
                N, Np = model.nodeval(i, xa), model.nodeval(i, xa, True)
                okn = okn and mp_inside(N, G(x, t, kbm)) and mp_inside(Np, mp.diff(lambda s: G(s, t, kbm), x))
                nn += 2
        f = lambda a, ww: G(a * a, (ww - 1) * 100, kbm)
        for da in (-1, 0, 1):
            for dw in (-1, 0, 1):
                As, ws = mp.nstr(Acm + da * mp.mpf("0.9e-4"), 50), mp.nstr(wcm + dw * mp.mpf("0.9e-4"), 50)
                A, w = mp.mpf(As), mp.mpf(ws)
                g0, gA, gw = model.enclose(arb(As), arb(ws))
                for z, v in ((g0, f(A, w)), (gA, mp.diff(lambda a: f(a, w), A)), (gw, mp.diff(lambda ww: f(A, ww), w))):
                    okb = okb and mp_inside(z, v)
                    nb += 1
    check("Q2", okn and okb, f"Model with P4's exact constants (C {HTx['C'].str(5)}, r {HTx['r'].str(5)}, b 1, "
                             f"M {Mx.str(4)}): the node enclosures {'contain' if okn else 'MISS'} the exact G, dG/dx "
                             f"({nn} values); the box enclosures {'contain' if okb else 'MISS'} the exact G, dG/dA, "
                             f"dG/dw ({nb} values)")
    return okn and okb


# --------------------------------------------------------------------------------------------------------- run

def run(stage, mutate=None):
    global HERMITE_DIV, HALF, HALF_UNITS
    print(f"entire_cert_omega {stage}" + (f", mutate {mutate}" if mutate else "")
          + f"; python-flint {__import__('flint').__version__}, FLINT {__import__('flint').__FLINT_VERSION__},"
            f" {ctx.prec} bits")
    P = Planted() if stage == "planted" else None
    HALF = 0 if mutate == "nohalf" else 1                     # no rounding term in the (H_sigma) radii, everywhere
    HALF_UNITS = Decimal("0.5") if mutate == "half" else Decimal("0.501")   # exactly half a unit, no allowance
    D = planted_data(P) if P else real_data()
    t0 = None if P else t0_rounding()
    nodes, hold, five, k49 = D["nodes"], D["hold"], D["five"], D["k49"]
    HERMITE_DIV = 30 if mutate == "hermite" else 1            # hermite()'s three bounds / 30, everywhere in the run
    if mutate == "node10":                                    # sigma_10 at the node 1.01 scaled by 1 + 1e-7
        nodes[2]["mid"][10] = nodes[2]["mid"][10] * (1 + arb("1e-7"))
    if mutate == "node11":                                    # sigma_11 at the node 0.99 scaled by 1 + 1e-9
        nodes[0]["mid"][11] = nodes[0]["mid"][11] * (1 + arb("1e-9"))
    if mutate == "node":                                      # the held-out node 0.995 scaled by 2 at every order
        hold[0]["mid"] = [z * 2 for z in hold[0]["mid"]]
        five[1]["mid"] = [z * 2 for z in five[1]["mid"]]
    if mutate == "coef":                                      # the last coefficient unknown at every node
        for nd in nodes:
            nd["rad"][K_MAIN] = nd["mid"][K_MAIN].abs_upper()
    if mutate == "holdT":                                     # sigma_23 at w_inf scaled by 1 + 1e-6
        for lab in k49:
            k49[lab][23] = k49[lab][23] * (1 + arb("1e-6"))
    centre = nodes[1]
    kb = kbar_rule(centre, K_MAIN)
    HT = ht_rule(nodes, kb, K_MAIN, "the three nodes")
    HT19 = ht_rule(five, kb, K_HOLD, "the five nodes")
    print("checks of (H_T) on held-out orders")
    t1 = ht_test(HT, {lab: s for lab, s in k49.items()}, kb, (23, 24), "T1")
    t1b = ht_test(HT19, {**{f"wf {nd['wf']}": nd["mid"] for nd in nodes}},
                  kb, (20, 21, 22), "T1b")
    t1b += ht_test(HT19, {lab: s for lab, s in k49.items()}, kb, (23, 24), "T1b")
    if P:
        print("planted: the rule constants against the exact coefficients")
        worst = 0.0
        for nd, H, kk in [(n, HT, K_MAIN) for n in nodes] + [(n, HT19, K_HOLD) for n in hold]:
            for k in range(kk + 1, kk + 61):
                v = P.gk(nd["t"], kb, k).abs_upper() / (H["C"] * H["r"] ** k / (arb(k) + H["b"]).gamma())
                worst = max(worst, float(v.upper()))
        check("P2", worst < 1, f"the (H_T) rule's bound dominates the exact |g_k| for k = K+1..K+60 at the nodes"
                               f" (largest ratio {worst:.3g})")
    Ac, wc = centre_of(nodes, kb)
    xc = Ac * Ac
    print(f"centre (the zero of the midpoint model): A_c {Ac.str(13)}, w_c {wc.str(13)}, x_c {xc.str(13)}")
    s0, z0 = nodes[1]["mid"], kb * acb(xc)
    Es = [sum(((-z0) ** j / math.factorial(j) for j in range(n + 1)), acb(0)) for n in range(K_MAIN + 1)]
    wts = [float((s0[m] * acb(xc) ** m * Es[K_MAIN - m]).abs_upper()) for m in range(K_MAIN + 1)]
    wtrue = sum(float((s0[m] * acb(xc) ** m).abs_upper()) for m in range(K_MAIN + 1)) * float(la.exp(-z0).abs_upper())
    print(f"   weights of the sigma_m in G_K at x_c (w_inf node): |s_m x^m E_(K-m)(kbar x)| largest "
          f"{max(wts):.3g} at m {wts.index(max(wts))}, sum {sum(wts):.3g}; in G itself, sum |s_m x^m| |e^(-kbar x)| "
          f"{wtrue:.3g}")
    M, mraw = hw_rule(nodes, five, kb, xc)
    if mutate == "homega":
        M = M * 10 ** 4
    if mutate == "holdout":
        M = M / 10 ** 4
    if mutate == "tail":
        HT = dict(HT, C=HT["C"] * 10 ** 5)
    model = Model(nodes, kb, HT, M, xc)
    if P:
        Mtrue = torus_bound(P, kb, xc)
        check("P3", Mtrue < M, f"a rigorous bound of |G| on the torus, {Mtrue.str(4)}, is below the rule's M {M.str(4)}")
        print("planted: the enclosures against exact values (the review's probes Q1 and Q2)")
        q1 = q1_hermite()
        HTx = exact_constants(P, nodes, kb)
        q2 = q2_enclosures(nodes, kb, Ac, wc, HTx, Mtrue, xc)
    print("checks of (H_omega) at the held-out nodes 0.995, 1.005")
    xs = [acb(xc)] + [acb(xc) + RHO_X / 2 * acb(c) for c in ((1, 0), (-1, 0), (0, 1), (0, -1))]
    worst2, worst3 = [], []
    ts5 = [nd["t"] for nd in five]
    P19 = [acb_poly(gcoef(nd["mid"], kb, K_HOLD)) for nd in five]
    for nd in hold:
        t = nd["t"]
        L, _ = lagrange(model.ts, acb(t))
        for x in xs:
            E, _, _ = hermite(M, model.ts, acb(t), (x - xc).abs_upper())
            via = sum((L[i] * model.nodeval(i, x) for i in range(3)), acb(0)) + E * U
            direct = g19(nd, kb, x, HT19)
            d = via - direct
            overlap = d.real.contains(0) and d.imag.contains(0)
            worst2.append((overlap, float(abs(d.mid()).abs_upper()), float(d.rad()) if hasattr(d, 'rad') else 0.0))
            # T3: the midpoint miss of the quadratic of G_19 through t = -1, 0, 1 (the five-node set's outer and centre)
            j = [i for i, s in enumerate(ts5) if abs(float((s - t).mid())) < 1e-9][0]
            three = [0, 2, 4]
            L3, _ = lagrange([ts5[i] for i in three], acb(t))
            miss = (sum((L3[a] * P19[i](acb(x.mid())) for a, i in enumerate(three)), acb(0))
                    - P19[j](acb(x.mid()))).abs_upper()
            E3, _, _ = hermite(M, [ts5[i] for i in three], acb(t), (x - xc).abs_upper())
            worst3.append(float(miss / E3))
    Eh = max(float(hermite(M, model.ts, acb(nd["t"]), arb(0))[0]) for nd in hold)
    check("T2", all(o for o, _, _ in worst2), f"the interpolated and the direct enclosures of G(x, +-1/2) meet at all"
                                             f" {len(worst2)} points (largest |difference of midpoints| "
                                             f"{max(v for _, v, _ in worst2):.3g}; the (H_omega) remainder bound there "
                                             f"{Eh:.3g})")
    check("T3", max(worst3) <= 1, f"the computed miss of the three-node quadratic of G_19 at t = +-1/2 is "
                                  f"{min(worst3):.3g}-{max(worst3):.3g} of the (H_omega) remainder bound there")
    vals = [P19[i](acb(xc)) for i in range(5)]
    with mp.workdps(40):
        Vm = mp.matrix([[mp.mpf(float(s.mid())) ** j for j in range(5)] for s in ts5])
        a = mp.lu_solve(Vm, mp.matrix([mp.mpc(float(v.real.mid()), float(v.imag.mid())) for v in vals]))
        rat = [float(abs(a[j]) * RHO_T ** j / float(M.mid())) for j in range(1, 5)]
    check("T4", max(rat) <= 1, "the quartic's |a_j| RHO_T^j / M, j = 1..4: " + ", ".join(f"{v:.3g}" for v in rat))
    if P:
        check("T5", RHO_T <= 40 / 3, f"RHO_T {RHO_T} <= the planted pole 40 / 3")
    else:
        rows = json.load(open(os.path.join(HERE, "logs", "homega_interp.json")))["rows"]
        Rmin = min(r["R34"] for r in rows if 5 <= r["k"] <= 19)
        check("T5", RHO_T <= Rmin / 3, f"RHO_T {RHO_T} <= R_min / 3 = {Rmin / 3:.2f} (homega_interp.json, k = 5..19)")
    print("the Krawczyk test (C1 at the pre-registered box h = 1e-4, then the scan)")
    wc_box = wc + 3 * H_HEAD if mutate == "box" else wc
    ok, Kx, margins = certify(model, Ac, wc_box, H_HEAD, "C1: ")
    check("C1", ok, f"K(X) in the interior of X at h = {H_HEAD:g}")
    res = {"stage": stage, "mutate": mutate, "kbar": [kb.real.str(8), kb.imag.str(8)],
           "HT": {k: (v.str(6) if isinstance(v, arb) else v) for k, v in HT.items()},
           "HT19": {k: (v.str(6) if isinstance(v, arb) else v) for k, v in HT19.items()}, "M": M.str(6), "Mraw": mraw,
           "centre": [Ac.str(14), wc.str(14)], "T1": t1, "T1b": t1b, "radinfo": D["radinfo"]}
    if P:
        res["Q1"], res["Q2"] = q1, q2
    else:                                                     # and delta, delta' at x_c of the rounding alone
        res["T0"], res["radround"] = t0, D["radround"]
        res["delta_round"] = {str(nd["wf"]): [float(v) for v in delta(nd["q"], kb, nd["K"], acb(xc))]
                              for nd in nodes + hold}
    if ok:
        res["K_head"] = [outward(Kx[0]), outward(Kx[1])]
        print(f"   the zero lies in A in [{', '.join(res['K_head'][0])}], w in [{', '.join(res['K_head'][1])}]")
    for nd in nodes:
        d, dp = delta(nd["rad"], kb, K_MAIN, acb(xc))
        R = acb(xc).abs_upper()
        print(f"   at x_c, node wf {nd['wf']}: (H_sigma) delta {float(d):.2e}, delta' {float(dp):.2e}; (H_T) tail "
              f"{float(tail(HT, R)):.2e}, tail' {float(tail(HT, R, 1)):.2e}")
    E0, Et0, Ex0 = hermite(M, model.ts, acb((wc - 1) * 100), arb(0))
    print(f"   at the centre, (H_omega) remainder bounds: |E| {float(E0):.2e}, |dE/dw| = 100 |dE/dt| {100 * float(Et0):.2e},"
          f" |dE/dA| = 2A |dE/dx| {float(2 * Ac * Ex0):.2e}")
    if mutate is None:
        scan = {}
        for h in H_SCAN:
            okh, Kh, mh = certify(model, Ac, wc, h)
            scan[h] = [okh, mh] + ([outward(Kh[0], 13), outward(Kh[1], 13)] if okh else [])
        res["scan"] = {str(h): v for h, v in scan.items()}
        best = min((h for h in H_SCAN if scan[h][0]), default=None)
        if best:
            print(f"   tightest enclosure (h = {best:g}): A in [{', '.join(scan[best][2])}], w in [{', '.join(scan[best][3])}]")
        res["robust"] = robustness(nodes, kb, HT, M, xc, Ac, wc)
        res["sensitivity"] = sensitivity(nodes, five, kb, HT, M, xc, Ac, wc)
        if P:
            true = (arb(7.4).sqrt(), 1 + P.tstar / 100)
            inside = all(abs(true[i] - [Ac, wc][i]) < H_HEAD for i in range(2)) and \
                all(Kx[i].overlaps(true[i]) for i in range(2))
            check("P1", ok and inside, f"the planted zero (sqrt 7.4, {(1 + P.tstar / 100).str(10)}) lies in X and in K(X)")
            Mx = Mtrue                                        # the arb bound of |G| on the torus (P3)
            okx, Kxx, _ = certify(Model(nodes, kb, HTx, Mx, xc), Ac, wc, H_HEAD, "P4 (exact constants C "
                                  f"{HTx['C'].str(4)}, r {HTx['r'].str(5)}, b 1, M {Mx.str(4)}): ")
            check("P4", okx and all(Kxx[i].overlaps(true[i]) for i in range(2)),
                  "the certificate with the planted function's exact constants contains the planted zero")
    return res


def torus_bound(P, kb, xc, n0=(32, 128), depth=7):
    """a rigorous upper bound of max |G| on the torus |x - x_c| = RHO_X, |t| = RHO_T for the planted G (arcs as balls,
    bisected where the bound exceeds 1.25 times the sampled maximum)"""
    two_pi = 2 * arb.pi()
    samp = max(float(P.G(acb(xc) + RHO_X * la.exp(acb(0, 2 * math.pi * i / 64)),
                         RHO_T * la.exp(acb(0, 2 * math.pi * (j + 0.5) / 128)), kb).abs_upper())
               for i in range(64) for j in range(128))
    cap = 1.25 * samp
    best = arb(0)
    stack = [(i, n0[0], j, n0[1], 0) for i in range(n0[0]) for j in range(n0[1])]
    while stack:
        i, ni, j, nj, dep = stack.pop()
        th = arb(2 * i + 1) / (2 * ni) * two_pi + arb(0, 1) * (two_pi / (2 * ni)) * (1 + arb("1e-10"))
        ph = arb(2 * j + 1) / (2 * nj) * two_pi + arb(0, 1) * (two_pi / (2 * nj)) * (1 + arb("1e-10"))
        x = acb(xc) + RHO_X * la.exp(acb(0, 1) * th)
        t = RHO_T * la.exp(acb(0, 1) * ph)
        v = P.G(x, t, kb).abs_upper()
        if v > cap and dep < depth:
            stack += [(2 * i + a, 2 * ni, 2 * j + c, 2 * nj, dep + 1) for a in (0, 1) for c in (0, 1)]
            continue
        best = v if v > best else best
    return arb(up(float(best.upper()), 4))


def robustness(nodes, kb, HT, M, xc, Ac, wc):
    """the largest factors (powers of 2 up to 2^20) by which C, M and the (H_sigma) radii can each grow with C1 kept"""
    out = {}
    for what in ("C", "M", "rad"):
        last = 1
        for p in range(1, 21):
            f = 2 ** p
            H = dict(HT, C=HT["C"] * f) if what == "C" else HT
            ns = [dict(nd, rad=[r * f for r in nd["rad"]]) for nd in nodes] if what == "rad" else nodes
            ok, _, _ = certify(Model(ns, kb, H, M * f if what == "M" else M, xc), Ac, wc, H_HEAD, verbose=False)
            if not ok:
                break
            last = f
        out[what] = last
    print(f"   robustness at h = {H_HEAD:g}: C1 still passes with the (H_T) constant C x {out['C']}, M x {out['M']}, "
          f"the (H_sigma) radii x {out['rad']} (largest power of 2 tried up to 2^20)")
    return out


def sensitivity(nodes, five, kb, HT, M, xc, Ac, wc):
    """post hoc, not pre-registered: C1 at h = 1e-4 when (H_T)'s r and b, or (H_omega)'s RHO_T, take other values, each
    with C or M recalibrated by its rule"""
    out = {"HT": [], "rho_t": []}
    for rr in [HT["r"]] + [arb(v) for v in ("0.95", "1.0", "1.1", "1.2", "1.5")]:
        row = []
        for bb in [HT["b"]] + [arb(v) for v in ("4", "3", "2", "1")]:
            r, b = float(rr), float(bb)
            Craw = max(gcoef(nd["mid"], kb, K_MAIN)[k].abs_upper() * (arb(k) + bb).gamma() / rr ** k
                       for nd in nodes for k in range(KMIN_T, K_MAIN + 1))
            H = dict(HT, C=arb(up(MU_T * float(Craw.upper()), 3)), r=rr, b=bb)
            ok, _, _ = certify(Model(nodes, kb, H, M, xc), Ac, wc, H_HEAD, verbose=False)
            row.append((r, b, float(H["C"]), float(tail(H, acb(xc).abs_upper())), ok))
        out["HT"].append(row)
    for rho in (5, 6, 7, 8, 9, 10, 20, 30):
        Mr, _ = hw_rule(nodes, five, kb, xc, rho, verbose=False)
        ok, _, _ = certify(Model(nodes, kb, HT, Mr, xc, rho), Ac, wc, H_HEAD, verbose=False)
        out["rho_t"].append((rho, float(Mr), ok))
    print("   sensitivity (post hoc): C1 at h = 1e-4 with (H_T)'s r and b changed (C recalibrated; tail at x_c):")
    for row in out["HT"]:
        print("      " + "; ".join(f"r {r:.3g}, b {b:.3g}: C {C:.3g}, tail {t:.2e}, {'pass' if ok else 'FAIL'}"
                                   for r, b, C, t, ok in row))
    print("      with (H_omega)'s RHO_T changed (M recalibrated): " + "; ".join(
        f"RHO_T {rho}: M {Mr:.3g}, {'pass' if ok else 'FAIL'}" for rho, Mr, ok in out["rho_t"]))
    return out


def main():
    mp.mp.dps = DPS
    a = sys.argv[1:]
    opts = {k[2:].split("=")[0]: (k.split("=")[1] if "=" in k else True) for k in a if k.startswith("--")}
    a = [k for k in a if not k.startswith("--")]
    if not a or a[0] not in ("planted", "real"):
        print(__doc__)
        sys.exit(2)
    mutate = opts.get("mutate")
    if mutate is not None and mutate not in MUTS:
        raise SystemExit(f"mutations: {', '.join(MUTS)}")
    if a[0] == "real" and mutate in PLANTED_ONLY:
        raise SystemExit(f"--mutate={mutate} is for the planted stage: its check {MUTS[mutate]} runs there only")
    if a[0] == "planted" and mutate in REAL_ONLY:
        raise SystemExit(f"--mutate={mutate} is for the real stage: its check {MUTS[mutate]} runs there only")
    res = run(a[0], mutate)
    res["checks"] = CHECKS
    if mutate is None:
        out = os.path.join(HERE, "logs", f"entire_cert_omega_{a[0]}.json")
        json.dump(res, open(out, "w"), indent=1, default=str)
        print(f"written {os.path.relpath(out, HERE)}")
        ok = all(CHECKS.values())
        print("ALL PASS: " + ("the zero is certified (given H_sigma, H_T, H_omega)" if a[0] == "real" else
                              "the planted zero is certified") if ok else "NOT all checks pass: " +
              ", ".join(k for k, v in CHECKS.items() if not v))
    else:
        fired = not CHECKS.get(MUTS[mutate], True)
        others = [k for k, v in CHECKS.items() if not v and k != MUTS[mutate]]
        ok = fired
        print(f"{'PASS' if fired else 'FAIL'} (mutation {mutate}: {MUTS[mutate]} expected to fail, "
              f"{'it did' if fired else 'it did not'}; other checks failing: {', '.join(others) or 'none'})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
