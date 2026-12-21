#!/usr/bin/env python3
"""#1314: numeric check of row 47 of proof/FORMAL.md (`DSS/LemmaG.lean`, Lemma G, the gluing of proof/A_certify.md
§12.3). It shares with the Lean proof only the statement.

The system is y' = 1/(2y), whose solutions are the branches of sqrt(u − u0 + y0²), analytic where y ≠ 0 and with
monodromy −1 around u = 0. Each tile is an annular sector 0.5 < |u| < 1.5, a < arg u < b; the solution f_k of a tile is
integrated (Runge–Kutta 4, no closed form) from the tile's centre c_k, with the value there that the continuation y_arc
of the first solution along the circle |u| = 1 gives, and is evaluated off the circle by integrating radially. Lemma G's
hypotheses are tested on the tiles themselves: the meeting set M_k = T_k ∩ (T_0 ∪ … ∪ T_{k−1}) is connected (counted
from the arcs of angles, mod 2π) and holds the point q where f_k = y_arc = f_l.
 (a) a chain of tiles whose meeting sets are connected: every f_k agrees with the earlier solutions on all of M_k
     (sample points inside and off the circle);
 (b) two wide tiles that meet in two components: Lemma G does not apply, and the conclusion fails (f_B = −f_A on the
     second component), so the connectedness is needed.

Run from lean/:   ~/venv/bin/python review/numeric_1314.py            exit 0
Mutations, each of which must exit 1:
    --mutate=skip_conn    (b) assert the agreement on the disconnected meeting set too
    --mutate=bad_q        (a) f_k through y_arc(c_k) + 10⁻³ in place of y_arc(c_k)
    --mutate=ode          (a) the later tiles solve y' = 1.001/(2y)
"""
import cmath
import math
import sys

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ok = True


def fail(msg):
    global ok
    ok = False
    print("FAIL:", msg)


# Row 47: Lemma G on y' = 1/(2y)
def rk4(F, path, y0, n=400):
    """integrate dy/dτ = F(u(τ), y) u'(τ) over τ in [0, 1] along path(τ) = (u, u')."""
    y = y0
    h = 1.0 / n
    for i in range(n):
        t = i * h
        u0, d0 = path(t)
        u1, d1 = path(t + h / 2)
        u2, d2 = path(t + h)
        k1 = F(u0, y) * d0
        k2 = F(u1, y + h / 2 * k1) * d1
        k3 = F(u1, y + h / 2 * k2) * d1
        k4 = F(u2, y + h * k3) * d2
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return y


def arc(th0, th1):
    return lambda t: (cmath.exp(1j * (th0 + (th1 - th0) * t)), 1j * (th1 - th0) * cmath.exp(1j * (th0 + (th1 - th0) * t)))


def radial(th, rho):
    e = cmath.exp(1j * th)
    return lambda t: ((1 + (rho - 1) * t) * e, (rho - 1) * e)


def F_ode(u, y):
    return 1 / (2 * y)


def F_bad(u, y):
    return 1.001 / (2 * y)


def eval_tile(F, c_angle, y_c, u):
    """f(u) for the tile with centre e^{i c_angle}, f(centre) = y_c: along the arc, then radially."""
    th = cmath.phase(u / cmath.exp(1j * c_angle)) + c_angle      # the angle of u within the tile
    y = rk4(F, arc(c_angle, th), y_c)
    return rk4(F, radial(th, abs(u)), y)


def arcs_meet(a0, a1, b0, b1):
    """the angle intervals (a0, a1) and (b0, b1), taken mod 2π, as a list of intersection intervals."""
    out = []
    for k in (-1, 0, 1):
        lo, hi = max(a0, b0 + 2 * math.pi * k), min(a1, b1 + 2 * math.pi * k)
        if lo < hi:
            out.append((lo, hi))
    return out


def components(ivs):
    """number of connected components of a union of open intervals, after taking them mod 2π."""
    iv = sorted(((lo % (2 * math.pi), lo % (2 * math.pi) + (hi - lo)) for lo, hi in ivs))
    merged = []
    for lo, hi in iv:
        if merged and lo < merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    if len(merged) > 1 and merged[0][0] + 2 * math.pi < merged[-1][1]:
        return len(merged) - 1
    return len(merged)


def y_arc_at(th_target):
    """the continuation of y(1) = 1 along |u| = 1 from angle 0 to th_target."""
    return rk4(F_ode, arc(0.0, th_target), 1.0 + 0j)


def tiles_check(tiles, label, require_conn):
    """tiles: list of (centre angle, half width). Returns the largest disagreement on the meeting sets."""
    worst = 0.0
    sols = []
    for k, (c, w) in enumerate(tiles):
        F = F_bad if (mut == "ode" and k >= 1) else F_ode
        yc = y_arc_at(c) + (1e-3 if (mut == "bad_q" and k >= 1) else 0.0)
        sols.append((F, c, yc))
    for k in range(1, len(tiles)):
        c, w = tiles[k]
        ivs = []
        for l in range(k):
            c2, w2 = tiles[l]
            ivs += arcs_meet(c - w, c + w, c2 - w2, c2 + w2)
        ncomp = components(ivs)
        if ncomp != 1 and require_conn:
            print("%s: tile %d meets the earlier tiles in %d components: Lemma G does not apply" % (label, k, ncomp))
            if mut != "skip_conn":
                continue
        # sample points of M_k: the angles of the intervals, radii 0.7 … 1.3
        for lo, hi in ivs:
            for a in (0.1, 0.5, 0.9):
                th = lo + (hi - lo) * a
                for rho in (0.7, 1.0, 1.3):
                    u = rho * cmath.exp(1j * th)
                    vals = []
                    for l in range(k + 1):
                        cl, wl = tiles[l]
                        if arcs_meet(th - 1e-9, th + 1e-9, cl - wl, cl + wl):
                            F, cc, yc = sols[l]
                            vals.append(eval_tile(F, cc, yc, u))
                    if len(vals) > 1:
                        worst = max(worst, max(abs(v - vals[0]) for v in vals))
    return worst


# (a) a chain: centres 0, 1, …, 5 rad, half width 0.7
chain = [(float(k), 0.7) for k in range(5)]
w_a = tiles_check(chain, "chain", True)
print("(a) chain of 5 tiles: largest disagreement of the solutions on the meeting sets: %.2e" % w_a)
if not w_a < 1e-8:
    fail("(a) the glued solutions disagree on a meeting set: %.3e" % w_a)
# (b) two wide tiles meeting in two components
wide = [(2.05, 2.15), (4.95, 1.55)]
ivs = arcs_meet(wide[1][0] - wide[1][1], wide[1][0] + wide[1][1], wide[0][0] - wide[0][1], wide[0][0] + wide[0][1])
ncomp = components(ivs)
w_b = tiles_check(wide, "wide", True)
print("(b) two wide tiles: meeting set in %d components; largest disagreement %.2e" % (ncomp, w_b))
if ncomp != 2:
    fail("(b) the wide tiles should meet in two components, got %d" % ncomp)
if mut == "skip_conn":
    if not w_b < 1e-8:
        fail("(b) with the connectedness skipped, the glued solutions disagree: %.3e (the sign flip)" % w_b)
# without the mutation the disagreement is the monodromy: |f_B − f_A| ≈ 2|f_A| = 2 at ρ = 1
else:
    w_b2 = 0.0
    c0, w0 = wide[0]
    c1, w1 = wide[1]
    th = 0.05      # in the second component, as an angle of the tile B (2π + 0.05 − (4.95) …)
    u = 1.0 * cmath.exp(1j * th)
    fA = eval_tile(F_ode, c0, y_arc_at(c0), u)
    fB = eval_tile(F_ode, c1, y_arc_at(c1), u)
    print("    second component, u = e^{0.05 i}: f_A = %s, f_B = %s" % (fA, fB))
    if abs(fA + fB) > 1e-8:
        fail("(b) f_B = −f_A expected on the second component")


print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
