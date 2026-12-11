#!/usr/bin/env python3
"""Ball-arithmetic enclosure of a P_s -> P_0 connection of the implosion ODE (compressible Euler, gamma = 7/5), r near 1.0794.

STATUS: reviewed independently; the review's fixes are applied and were read in a second review. The connection is not
 yet shown to be the selected parameter r^(3): A1 and A3 below are open.

Model (solver/harmony/implosion/shoot_mp.py): psi-flow (W, Z)' = (N_W D_Z, N_Z D_W), alpha = (gamma - 1)/2 = 1/5. The smooth
branch leaves the sonic point P_s(r) along its analytic slow manifold; r^(3) is the r in (r_3, r_4) where the shooting
classification switches from D_W to D_Z. The branch runs off to infinity along W = -Z (the centre xi = 0), so the switch is a
connection from P_s to an equilibrium P_0 AT INFINITY of the (W, Z)-plane (a saddle). Both ends are singular points of the ODE.

Coordinates: S = (W - Z)/2, T = (W + Z)/2, q = S^2, c(T) = -(2a+1) T^2 + ((a-1) r - 3a - 1) T - r:
    q' = 2 q (a^2 q + c(T)),    T' = q (3 a^2 T + a (r - 1)) - T (T + 1)(T + r)                        (cubic)
and p = 1/q, d(psi) = p d(sigma):
    dp/dsigma = -2 a^2 p - 2 c(T) p^2,    dT/dsigma = 3 a^2 T + a (r - 1) - p T (T + 1)(T + r)           (degree 4)
P_s = (q_s, T_s) from the closed form of shoot_mp.P_s; P_0 = (p = 0, T = -(r - 1)/(3 a)), eigenvalues -2 a^2 (along p) and 3 a^2.

WHAT THE CODE PROVES (ball arithmetic; `enclose` exits 0 only if every check below holds):
 1. Each end has an analytic invariant curve y(u) = x - x_eq, y(0) = 0, F(x_eq + y(u)) = mu u y'(u) (mu = the smaller eigenvalue
    of P_s, in its (q, T) chart, u > 0 = q growing, shown over the box to satisfy 0 < mu < nu; mu = -2 a^2 at P_0, a stable
    curve, shown to satisfy mu < 0 < nu), as P + h: P the degree-NT polynomial of the
    recursion (j mu - J) a_j = [N(y)]_j (the 2x2 solves are checked non-singular for 2 <= j <= NT, so no resonance),
    h in the tail {h_j = 0, j <= NT} of the weighted Banach algebra l1_R (norm ||h_1||_R + theta ||h_2||_R, theta a free weight).
    h is the fixed point of T(h) = Lt^{-1}[E + N(P + h) - N(P)], E = N(P) (j > NT), Lt = mu u d/du - J. Bounds, all over the
    whole r-ball: ||Lt^{-1}|| <= M = 1/((NT+1)|mu| - ||J||_theta); ||E|| = E_norm (arb sum of |E_j| R^j); the Lipschitz constant L
    of N on the ball of radius delta (monomial majorants); with kappa = M L <= 1/2 and delta = 2 M E_norm (checked:
    M E_norm + kappa delta <= delta), T is a contraction of the ball of radius delta, so h exists, ||h|| <= delta, and y = P + h
    is analytic on |u| < R and satisfies the invariance equation. The radius R is certified by this, not assumed (R_u = u_m = 5.6,
    R_s = 0.036 for NT 600 / 500 at 1024 bits). The equilibria satisfy F(x_eq(r)) = 0 for the formulas used (selftest S1b, S1c);
    `enclose` checks that the residual over the r-box contains 0 (a necessary check: a ball containing 0 does not prove it).
 2. With G(r, s) = (p_0(s; r) - 1/q_1(u_m; r), T_0(s; r) - T_1(u_m; r)), G = G0 + eps, G0 built from P, |eps_i| <= B_i
    (from delta and |1/(q + h) - 1/q| <= |h|/(q (q - |h|))): K(Z) = z_c - A (G0(z_c)) + (I - A DG0(Z))(Z - z_c) + A [-B, B]^2,
    A = DG0(z_c)^{-1}, DG0(Z) by dual numbers (d/dr) over the r-ball and the polynomial derivative in s, lies in the INTERIOR of
    Z = X x S. Hence (Brouwer, G continuous) G has a zero in Z, and every zero of G in Z lies in K(Z). The box is then
    re-centred at the middle of K(Z) and shrunk (same B, valid on the smaller box) until the width stops falling.
    The matching point u_m = R is on the circle of the norm: h is in l1_R, so its series converges absolutely there and y is
    continuous on |u| <= R; the orbit x(t) = x_eq + y(e^(mu t)) solves x' = F(x) for u < R and has a limit as u -> R, so it
    extends through that limit (a solution with a limit at a finite time continues), and x_eq + y(u_m) is a point of the orbit.
 3. Checks of the bounds at the centre z_c (necessary, not part of the proof; each can fail, see the mutations): the series built
    at 2 NT has a weighted tail (NT < j <= 2 NT) of each curve below eps0/(1 - kappa) (the contraction's bound on ||h||, and it
    is <= delta), and |G_2NT - G_NT|(z_c) <= B; M_tail is not below the norm of (j0 mu - J)^-1 at j0 = NT + 1 (at the centre); DG0(z_c) agrees with
    central differences; Krawczyk's step, run on a planted G with a known zero displaced by 0.99 |A| B, contains it. The
    evaluation points satisfy |u_m| <= R and |s| <= R_s (asserted in `Manifold.at`).
 So: there is an r in the printed r-interval and an s in the printed s-interval such that the orbit leaving P_s on its smooth
 analytic slow branch passes through the point x_0(s; r) of the stable curve of P_0, i.e. there is a connection P_s -> P_0; and
 every zero of G in the first box lies in these intervals. (Not proved: that every r in the interval is a connection.)
WHAT IS NOT PROVED: that this connecting r is THE selected r^(3) (A1, A3); that the zero in Z is unique (needs a bound on
 d eps/dr: complex Cauchy estimates, not done); that the (W, Z) model is the physical one (A4).
ASSUMED FACTS: (A1) r^(3) is the connection P_s -> P_0 on that branch (the class switch D_W -> D_Z has it as limit; supported by
 shoot_mp at r* -+ 1e-32, not proved). (A2) G is continuous in (r, s). Argument: x_eq, mu, J and a_1 are analytic in r on X (the
 discriminant is positive), and each a_j, 2 <= j <= NT, is a rational function of them whose denominator det(j mu - J) the code
 proves nonzero on X, so P and E have coefficients continuous in r. M, L, E_norm, kappa and delta bound over all of X, so T_r is a
 kappa-contraction of one ball for every r, continuous in (r, h) in l1_R; hence ||h(r) - h(r')|| <= ||T_r(h(r')) - T_r'(h(r'))|/(1
 - kappa) -> 0, and y_r(v) is jointly continuous (absolute convergence on the closed disc); q_1 >= q_min > 0 keeps 1/q_1
 continuous. y = P + h is the analytic invariant curve through P_s: its coefficients obey the recursion for j <= NT and, since h
 solves Lt h = E + ..., for j > NT, and that formal series is unique by non-resonance. Only continuity of G is used (A DG0 and eps
 enter through sup norms), not differentiability of eps. (A3) (r_3, r_4) has one such switch (the table's scan), X lies in it.
 (A4) the model as coded in shoot_mp.py (BCG arXiv:2301.10101 Sec. 2). (A5) python-flint 0.9.0 / FLINT 3.6.0 ball arithmetic and
 sympy 1.14 are correct. (A6) the closed form of P_s and the (q, T), (p, T) equations are right: checked in the selftest (sympy
 reduction; 40 random points against shoot_mp.F; P_s residuals), not inside `enclose`, which only checks F(P_s) = F(P_0) = 0 in
 balls (at the centre and over the box).
Not part of the proof: the Newton centre (`center`), any run with --mutate (mutated equilibria are Newton-polished, non-rigorous),
 shoot_mp, mpmath and sympy (selftest cross-checks only).
Limits of the method: ball arithmetic over an r-box is lossy (dependency): the first box must be <= ~1e-10 wide (1e-14 default);
 the series radius in u is ~6.9, so u_m = 5.6 gives tails ~0.81^NT; the s-series radius is ~0.0487, s_c = 0.0357 gives ~0.73^NT.

Commands (from the repository root; defaults NT 600 / 500, 1024 bits, u_m 28/5; enclose ~80 s):
    python3 solver/proof/implosion_r_enclose.py selftest                       # 24 items, ~1 min; --quick skips the stepper orbit
    python3 solver/proof/implosion_r_enclose.py center  --out centre.json      # Newton centre of G0 (not rigorous)
    python3 solver/proof/implosion_r_enclose.py enclose --center centre.json   # the enclosure (width ~5e-59 at the defaults)
    ... enclose --center centre.json --plant 1.0790 --displace 3e-11 --box 1e-10   # planted target z_0, centre displaced
    ... enclose --center centre.json --displace 3e-11 --box 1e-10                  # displaced centre; must contain the zero
    ... enclose --center centre.json --mutate NAME [--expect-fail]                 # mutations (see MUTATIONS)
    ... center --mutate NAME --iters 8 --out c.json; ... enclose --mutate NAME --center c.json --box 1e-22   # own centre
Exit status: 0 when the run does what it promises (the enclosure closes and, with --plant or --displace, contains the known
zero; with --expect-fail, 0 when the certificate fails as required), 1 otherwise.
"""
import argparse
import json
import math
import os
import sys
import time
from fractions import Fraction

import flint
from flint import arb, arb_mat, arb_poly, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE_R3 = "1.0794043933145569197958924"      # solver/harmony/implosion/data/implosion_rn.csv (7/5, n = 3), 25 digits
MUT = set()
MUTATIONS = {
    "ode_c2": "c(T) quadratic coefficient x 1.001",
    "ode_c1": "c(T) linear coefficient: -3a -> -2a",
    "ode_c0": "c(T) constant term x 1.001",
    "ode_Fq": "q' prefactor 2 -> 1.999",
    "ode_FTa": "T' coefficient 3a^2 -> 2a^2",
    "ode_FTb": "T' coefficient a (r-1) x 1.001",
    "chart_dp": "chart: dp/dsigma prefactor -2 -> -1",
    "chart_Tinf": "T_inf = -(r-1)/(3a) -> -(r-1)/(2a)",
    "slowfast": "P_s manifold along the FAST eigenvalue",
    "planted_c2": "selftest S4 only: the planted field's c2 changed by 1%",
    "match_p": "matching coordinate p = 1/q -> 1/(q + 1) on the P_s side",
    "side_minus": "u_m negative (the other half-branch)",
    "mtail_x01": "M_tail x 0.1",
    "lip_x01": "Lipschitz constant x 0.1",
    "delta_x1": "delta = eps0 instead of 2 eps0",
    "enorm_x01": "E_norm x 0.1",
    "b_drop_q": "B_1 without the 1/q term",
    "k_noB": "Krawczyk: A [-B, B] dropped",
    "k_pointJ": "Krawczyk: DG0 at the centre point instead of over Z",
    "dual_r": "dual-number rule for products: d(xy) = x dy + 0.9 y dx",
    "dual_div": "dual-number rule for 1/x: drops the sign",
    "skip_ztail": "E_norm uses only j <= 2 NT (drops the top third of N(P))",
    "jnorm_drop": "M_tail without the ||J|| term (1/(j0 |mu|))",
    "ps_root": "P_s: the other root (R1 -> -R1) of the closed form",
    "evec_sign": "a_1 = (1, -v_T) (wrong eigenvector)",
    "k_sign": "Krawczyk: z_c + A G0(z_c) instead of z_c - A G0(z_c)",
    "dat_j": "s-derivative of the series: factor j dropped",
}


class CertError(ArithmeticError):
    """a check of the certificate failed: `enclose` reports it as a failure (exit 1, or 0 under --expect-fail)"""


def mut(name, x, f):
    return x * ar(f) if name in MUT else x


def ar(x):
    """arb from int, Fraction, str, arb"""
    if isinstance(x, arb):
        return x
    if isinstance(x, Fraction):
        return arb(x.numerator) / x.denominator
    if isinstance(x, str):
        return arb(x)
    return arb(x)


def fin(x, what):
    if isinstance(x, D):
        x = x.v
    if not x.is_finite():
        raise ArithmeticError(f"non-finite ball in {what}")
    return x


def up(x):
    """upper bound of |x| as an exact-ish arb"""
    return x.abs_upper()


# ----------------------------------------------------------------------------------------------------------------------
# dual numbers (value, d/dr): balls over the r-box give enclosures of the derivative over the box


class D:
    __slots__ = ("v", "d")

    def __init__(self, v, d=None):
        self.v = ar(v)
        self.d = arb(0) if d is None else ar(d)

    @staticmethod
    def c(x):
        return x if isinstance(x, D) else D(x)

    def __add__(s, o):
        if isinstance(o, P2):
            return NotImplemented
        o = D.c(o)
        return D(s.v + o.v, s.d + o.d)
    __radd__ = __add__

    def __sub__(s, o):
        if isinstance(o, P2):
            return NotImplemented
        o = D.c(o)
        return D(s.v - o.v, s.d - o.d)

    def __rsub__(s, o):
        return D.c(o) - s

    def __neg__(s):
        return D(-s.v, -s.d)

    def __mul__(s, o):
        if isinstance(o, P2):
            return NotImplemented
        o = D.c(o)
        if "dual_r" in MUT:
            return D(s.v * o.v, s.v * o.d + mut("dual_r", s.d * o.v, Fraction(9, 10)))
        return D(s.v * o.v, s.v * o.d + s.d * o.v)
    __rmul__ = __mul__

    def __truediv__(s, o):
        if isinstance(o, P2):
            return NotImplemented
        o = D.c(o)
        iv = 1 / o.v
        qv = s.v * iv
        if "dual_div" in MUT:
            return D(qv, (s.d + qv * o.d) * iv)
        return D(qv, (s.d - qv * o.d) * iv)

    def __rtruediv__(s, o):
        return D.c(o) / s

    def __pow__(s, n):
        assert isinstance(n, int) and n >= 1
        r = s
        for _ in range(n - 1):
            r = r * s
        return r

    def sqrt(s):
        sv = s.v.sqrt()
        return D(sv, s.d / (2 * sv))


# ----------------------------------------------------------------------------------------------------------------------
# polynomials in the shifted variables (y1, y2) with D coefficients (the vector fields are cubic)


class P2:
    def __init__(self, t=None):
        self.t = t if t is not None else {}

    @staticmethod
    def const(c):
        return P2({(0, 0): D.c(c)})

    @staticmethod
    def var(i, c0):
        t = {(0, 0): D.c(c0)}
        t[(1, 0) if i == 0 else (0, 1)] = D(1)
        return P2(t)

    def __add__(s, o):
        o = o if isinstance(o, P2) else P2.const(o)
        t = dict(s.t)
        for k, c in o.t.items():
            t[k] = t[k] + c if k in t else c
        return P2(t)
    __radd__ = __add__

    def __neg__(s):
        return P2({k: -c for k, c in s.t.items()})

    def __sub__(s, o):
        o = o if isinstance(o, P2) else P2.const(o)
        return s + (-o)

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        if not isinstance(o, P2):
            o = D.c(o)
            return P2({k: c * o for k, c in s.t.items()})
        t = {}
        for (a, b), c in s.t.items():
            for (a2, b2), c2 in o.t.items():
                k = (a + a2, b + b2)
                t[k] = t[k] + c * c2 if k in t else c * c2
        return P2(t)
    __rmul__ = __mul__


class Model:
    """alpha and the two vector fields. alpha = a/b rational (1/5 for gamma = 7/5)."""

    def __init__(self, num=1, den=5):
        self.al = ar(Fraction(num, den))
        self.gam = 1 + 2 * self.al

    def cT(self, T, r):
        al = self.al
        c2 = mut("ode_c2", -(2 * al + 1), Fraction(1001, 1000))
        c1 = (al - 1) * r - 3 * al - 1
        if "ode_c1" in MUT:
            c1 = (al - 1) * r - 2 * al - 1
        c0 = mut("ode_c0", -r, Fraction(1001, 1000))
        return c2 * T * T + c1 * T + c0

    def F_q(self, q, T, r):
        """the (q, T)-system; q, T are P2 or D"""
        al = self.al
        a2 = al * al
        pref = mut("ode_Fq", 2, Fraction(1999, 2000))
        Fq = pref * q * (a2 * q + self.cT(T, r))
        FTa = 3 * a2
        if "ode_FTa" in MUT:
            FTa = 2 * a2
        FTb = mut("ode_FTb", al * (r - 1), Fraction(1001, 1000))
        FT = q * (FTa * T + FTb) - T * (T + 1) * (T + r)
        return Fq, FT

    def F_p(self, p, T, r):
        """the chart at infinity: (p, T) in sigma-time"""
        al = self.al
        a2 = al * al
        pref = -1 if "chart_dp" in MUT else -2
        Fp = pref * a2 * p - 2 * self.cT(T, r) * p * p
        FT = 3 * a2 * T + al * (r - 1) - p * T * (T + 1) * (T + r)
        return Fp, FT

    def Tinf(self, r):
        den = 2 if "chart_Tinf" in MUT else 3
        return -(r - 1) / (den * self.al)

    def Ps_closed(self, r):
        """P_s in (q, T): the closed form of shoot_mp.P_s (W0, Z0), then S = (W0 - Z0)/2, T = (W0 + Z0)/2, q = S^2"""
        g = self.gam
        R1 = ((g ** 2 * (r - 3) ** 2 - 2 * g * (3 * r * r - 6 * r + 7) + (9 * r * r - 14 * r + 9))).sqrt()
        if "ps_root" in MUT:
            R1 = -R1
        W0 = (g ** 2 * r + (g + 1) * R1 - 3 * g ** 2 - 2 * g * r + 10 * g - 3 * r - 3) / (4 * (g - 1) ** 2)
        Z0 = (g ** 2 * r + (g - 3) * R1 - 3 * g ** 2 - 6 * g * r + 6 * g + 9 * r - 7) / (4 * (g - 1) ** 2)
        S0, T0 = (W0 - Z0) / 2, (W0 + Z0) / 2
        return S0 * S0, T0, S0, W0, Z0


def polish(model, kind, x, r, iters=7):
    """Newton polish of an equilibrium (only for mutated models; NOT rigorous)"""
    for _ in range(iters):
        P1 = P2.var(0, x[0])
        Pt = P2.var(1, x[1])
        F1, F2 = (model.F_q if kind == "s" else model.F_p)(P1, Pt, r)
        f = [F1.t.get((0, 0), D(0)), F2.t.get((0, 0), D(0))]
        J = [[F1.t.get((1, 0), D(0)), F1.t.get((0, 1), D(0))], [F2.t.get((1, 0), D(0)), F2.t.get((0, 1), D(0))]]
        det = J[0][0] * J[1][1] - J[0][1] * J[1][0]
        dx0 = (J[1][1] * f[0] - J[0][1] * f[1]) / det
        dx1 = (-J[1][0] * f[0] + J[0][0] * f[1]) / det
        x = (x[0] - dx0, x[1] - dx1)
    return x


def equilibrium(model, kind, r):
    """(x1, x2) as D, with r a D"""
    if kind == "s":
        q, T, _, _, _ = model.Ps_closed(r)
        x = (q, T)
        if "match_p" in MUT:
            pass
        if MUT & {"ode_c2", "ode_c1", "ode_c0", "ode_Fq", "ode_FTa", "ode_FTb"}:
            x = polish(model, "s", x, r)
        return x
    x = (D(0), model.Tinf(r))
    if MUT & {"ode_c2", "ode_c1", "ode_c0", "ode_FTa", "ode_FTb"}:
        x = polish(model, "0", x, r)
    return x


# ----------------------------------------------------------------------------------------------------------------------
# the validated manifold


class Manifold:
    """y(u) = sum_{j>=1} Y_j u^j, F(x_eq + y(u)) = mu u y'(u), F(x_eq + y) = F0 + J y + N(y). Coefficients are D (value,
    d/dr). Bounds (if bounds=True) hold for every r in the ball carried by the D values."""

    def __init__(self, x_eq, F1, F2, NT, R, theta, evec_mode, kind, slow=True, bounds=True, label=""):
        """kind "pos": the curve is the slow manifold of an unstable node, 0 < mu < nu (P_s); kind "stab": the stable curve of a
        saddle, mu < 0 < nu (P_0). The signs are proved over the ball of the inputs."""
        self.label, self.NT, self.R, self.theta = label, NT, ar(R), ar(theta)
        self.x_eq = x_eq
        Fs = (F1, F2)
        zero = D(0)
        self.res0 = [F.t.get((0, 0), zero) for F in Fs]
        J = [[F.t.get((1, 0), zero), F.t.get((0, 1), zero)] for F in Fs]
        self.J = J
        self.N = [{k: c for k, c in F.t.items() if k[0] + k[1] >= 2} for F in Fs]
        for F in Fs:
            assert all(k[0] + k[1] <= 4 for k in F.t), "field has degree above 4"
        tr = J[0][0] + J[1][1]
        det = J[0][0] * J[1][1] - J[0][1] * J[1][0]
        disc = tr * tr - 4 * det
        assert disc.v > 0, f"{label}: discriminant not positive: {disc.v}"
        sq = disc.sqrt()
        lo, hi = (tr - sq) / 2, (tr + sq) / 2
        mu, nu = (hi, lo) if (not slow) else (lo, hi)
        if kind == "pos":
            signs = bool(mu.v > 0) and bool(nu.v > mu.v)
        elif kind == "stab":
            signs = bool(mu.v < 0) and bool(nu.v > 0)
        else:
            raise ValueError(kind)
        if not signs:
            raise CertError(f"{label}: eigenvalues (mu, nu) = ({mu.v.str(5)}, {nu.v.str(5)}) are not in the required order "
                            f"({'0 < mu < nu' if kind == 'pos' else 'mu < 0 < nu'}); the curve is not the slow / stable one")
        self.mu, self.nu = mu, nu
        self.v = self.evec(mu, evec_mode)
        Y1, Y2 = [D(0), self.v[0]], [D(0), self.v[1]]
        self.build(Y1, Y2)
        self.Y = (Y1, Y2)
        self.bounds = None
        if bounds:
            self.compute_bounds()

    def evec(self, lam, mode):
        J = self.J
        if mode == "row0":
            v = (J[0][1], lam - J[0][0])
        else:
            v = (lam - J[1][1], J[1][0])
        return (D(1), (-v[1] if "evec_sign" in MUT else v[1]) / v[0])

    def build(self, Y1, Y2):
        NT = self.NT
        mu, J, N = self.mu, self.J, self.N
        mons = set(k for n in N for k in n)
        Mon = {(1, 0): Y1, (0, 1): Y2}
        for k in sorted(mons, key=lambda k: (k[0] + k[1], k)):
            Mon[k] = [D(0), D(0)]
        for j in range(2, NT + 1):
            # monomial coefficients at order j (need only orders <= j - 1 of the lower ones)
            for k in sorted(mons, key=lambda k: (k[0] + k[1], k)):
                a, b = k
                if a > 0:
                    first, lower = Y1, (a - 1, b)
                else:
                    first, lower = Y2, (0, b - 1)
                L = Mon[lower]
                acc = D(0)
                for i in range(1, j):
                    li = L[j - i] if j - i < len(L) else None
                    if li is None:
                        continue
                    acc = acc + first[i] * li
                Mon[k].append(acc)
            nj = [D(0), D(0)]
            for c in range(2):
                for k, coef in N[c].items():
                    nj[c] = nj[c] + coef * Mon[k][j]
            a_ = j * mu - J[0][0]
            b_ = -J[0][1]
            c_ = -J[1][0]
            d_ = j * mu - J[1][1]
            det = a_ * d_ - b_ * c_
            if not det.v.is_finite() or det.v.contains(arb(0)):
                raise ArithmeticError(f"{self.label}: (j mu - J) singular at j = {j}")
            Y1.append((d_ * nj[0] - b_ * nj[1]) / det)
            Y2.append((-c_ * nj[0] + a_ * nj[1]) / det)

    def compute_bounds(self):
        """contraction constants on the tail space of l1_R (norm ||h_1|| + theta ||h_2||)"""
        NT, R, th = self.NT, self.R, self.theta
        Y1, Y2 = self.Y
        v1 = [y.v for y in Y1]
        v2 = [y.v for y in Y2]
        P1, P2p = arb_poly(v1), arb_poly(v2)
        monp = {(1, 0): P1, (0, 1): P2p}

        def mon(k):
            if k not in monp:
                a, b = k
                monp[k] = P1 * mon((a - 1, b)) if a > 0 else P2p * mon((0, b - 1))
            return monp[k]
        Ec = []
        for c in range(2):
            poly = arb_poly([0])
            for k, coef in self.N[c].items():
                poly = poly + mon(k) * coef.v
            Ec.append(poly.coeffs())
        top = 2 * NT if "skip_ztail" in MUT else 10 ** 9
        Enorm = arb(0)
        Rp = R ** NT
        for j in range(NT + 1, max(len(Ec[0]), len(Ec[1]))):
            Rp = Rp * R
            if j > top:
                break
            e1 = up(Ec[0][j]) if j < len(Ec[0]) else arb(0)
            e2 = up(Ec[1][j]) if j < len(Ec[1]) else arb(0)
            Enorm = Enorm + (e1 + th * e2) * Rp
        Enorm = mut("enorm_x01", Enorm, Fraction(1, 10))
        n1 = arb(0)
        n2 = arb(0)
        Rp = arb(1)
        for j in range(1, NT + 1):
            Rp = Rp * R
            n1 = n1 + up(v1[j]) * Rp
            n2 = n2 + up(v2[j]) * Rp
        n1, n2 = n1.upper(), n2.upper()
        # tail operator: (j mu - J)^{-1} = (1/(j mu)) (I - J/(j mu))^{-1}, so ||.||_theta <= 1/(j |mu| - ||J||_theta) for j >= NT + 1
        mu = self.mu.v
        Jv = [[self.J[0][0].v, self.J[0][1].v], [self.J[1][0].v, self.J[1][1].v]]
        JN = max_up(up(Jv[0][0]) + th * up(Jv[1][0]), up(Jv[0][1]) / th + up(Jv[1][1]))
        if "jnorm_drop" in MUT:
            JN = arb(0)
        j0 = NT + 1
        den = (j0 * mu).abs_lower() - JN
        ok_den = bool(den > 0)
        self.JN = JN
        Mtail = mut("mtail_x01", (1 / den).upper(), Fraction(1, 10)) if ok_den else arb("inf")
        eps0 = Mtail * Enorm
        delta = eps0 if "delta_x1" in MUT else 2 * eps0
        m1, m2 = n1 + delta, n2 + delta / th
        Lam = [[arb(0), arb(0)], [arb(0), arb(0)]]
        for c in range(2):
            for (a, b), coef in self.N[c].items():
                cu = up(coef.v)
                if a > 0:
                    Lam[c][0] = Lam[c][0] + cu * a * m1 ** (a - 1) * m2 ** b
                if b > 0:
                    Lam[c][1] = Lam[c][1] + cu * b * m1 ** a * m2 ** (b - 1)
        Lth = max_up(Lam[0][0] + th * Lam[1][0], (Lam[0][1] + th * Lam[1][1]) / th)
        Lth = mut("lip_x01", Lth, Fraction(1, 10))
        kc = Mtail * Lth
        # Phi maps the ball of radius delta into itself: |Phi(0)| + kappa delta <= delta, with |Phi(0)| <= eps0; then every
        # fixed point has |h| <= eps0 / (1 - kappa) <= delta
        radius_ok = bool(eps0 + kc * delta <= delta)
        closes = bool(ok_den) and bool(kc <= arb(1) / 2) and delta.is_finite() and radius_ok
        tail_bound = (eps0 / (1 - kc)).upper() if bool(kc < 1) else arb("inf")
        self.bounds = dict(n1=n1, n2=n2, Enorm=Enorm, Mtail=Mtail, eps0=eps0, delta=delta, Lth=Lth,
                           kappa_c=kc, closes=closes, delta1=delta, delta2=delta / th, ok_den=ok_den, radius_ok=radius_ok,
                           tail_bound=tail_bound)

    def tail_norm_j0(self):
        """the theta-norm (column sums) of (j0 mu - J)^-1 at j0 = NT + 1 from the exact 2 x 2 inverse, for a build at a point of
        r (a box ball would make it as loose as M_tail): M_tail bounds it, as it bounds every j >= j0"""
        th, j0, mu, J = self.theta, self.NT + 1, self.mu.v, self.J
        a_, b_, c_, d_ = j0 * mu - J[0][0].v, -J[0][1].v, -J[1][0].v, j0 * mu - J[1][1].v
        dtl = (a_ * d_ - b_ * c_).abs_lower()
        return max_up((up(d_) + th * up(c_)) / dtl, (up(b_) / th + up(a_)) / dtl) if bool(dtl > 0) else arb("inf")

    # evaluation
    def in_disc(self, u):
        """the evaluation point lies in the closed disc |u| <= R of the norm (h is in l1_R: its series converges absolutely there)"""
        if not bool(up(u) <= self.R.upper()):
            raise CertError(f"{self.label}: evaluation point {u.str(8)} is outside the disc of the norm, R = {self.R.str(8)}")

    def at(self, u):
        """(y1(u), y2(u)) as D for a ball or point u (arb)"""
        self.in_disc(u)
        Y1, Y2 = self.Y
        r1, r2 = D(0), D(0)
        for j in range(self.NT, 0, -1):
            r1 = r1 * u + Y1[j]
            r2 = r2 * u + Y2[j]
        return r1 * u, r2 * u

    def dat(self, u):
        """(y1'(u), y2'(u)) as arb (values only)"""
        self.in_disc(u)
        Y1, Y2 = self.Y
        r1, r2 = arb(0), arb(0)
        for k in range(self.NT - 1, -1, -1):
            jj = 1 if "dat_j" in MUT else (k + 1)
            r1 = r1 * u + jj * Y1[k + 1].v
            r2 = r2 * u + jj * Y2[k + 1].v
        return r1, r2


def max_up(a, b):
    ua, ub = a.upper(), b.upper()
    return ua if ua > ub else ub


# ----------------------------------------------------------------------------------------------------------------------
# the two ends and the matching function


def side_s(model, r, NT, R, theta, bounds=True):
    x = equilibrium(model, "s", r)
    F1, F2 = model.F_q(P2.var(0, x[0]), P2.var(1, x[1]), r)
    return Manifold(x, F1, F2, NT, R, theta, "row0", "pos", slow=("slowfast" not in MUT), bounds=bounds, label="P_s")


def side_0(model, r, NT, R, theta, bounds=True):
    x = equilibrium(model, "0", r)
    F1, F2 = model.F_p(P2.var(0, x[0]), P2.var(1, x[1]), r)
    return Manifold(x, F1, F2, NT, R, theta, "row1", "stab", slow=True, bounds=bounds, label="P_0")


def G0(m1, m0, u_m, s):
    """truncated matching function and its s-derivatives: g = (p_0(s) - 1/q_1(u_m), T_0(s) - T_1(u_m)) as D (d/dr), and
    (dg1/ds, dg2/ds) as arb"""
    y1 = m1.at(u_m)
    q1 = m1.x_eq[0] + y1[0]
    T1 = m1.x_eq[1] + y1[1]
    y0 = m0.at(s)
    p0 = m0.x_eq[0] + y0[0]
    T0 = m0.x_eq[1] + y0[1]
    q1m = q1 + 1 if "match_p" in MUT else q1
    g1 = p0 - 1 / q1m
    g2 = T0 - T1
    d1, d2 = m0.dat(s)
    return g1, g2, d1, d2


def jac(g1, g2, d1, d2):
    return arb_mat(2, 2, [g1.d, d1, g2.d, d2])


def dec(x, d=40):
    return x.str(d, radius=False)


def outward(x, d):
    """decimal strings (lo, hi) of the ball x, rounded outward to d digits after the point"""
    def exact(y):
        m, e = y.mid().man_exp()
        return Fraction(int(m)) * (Fraction(2) ** int(e))
    lo, hi = exact(x.lower()), exact(x.upper())
    sc = 10 ** d
    flo = math.floor(lo * sc)
    fhi = -math.floor(-hi * sc)

    def fmt(n):
        sign = "-" if n < 0 else ""
        n = abs(n)
        ip, fp = divmod(n, sc)
        return f"{sign}{ip}.{str(fp).zfill(d)}"
    return fmt(flo), fmt(fhi)


class Par:
    def __init__(self, a):
        self.u_m = Fraction(a.u_m)
        if "side_minus" in MUT:
            self.u_m = -self.u_m
        self.NT_s, self.NT_0 = a.nt_s, a.nt_0
        self.th_s, self.th_0 = ar(Fraction(a.theta_s)), ar(Fraction(a.theta_0))
        self.prec = a.prec


def load_center(path):
    with open(path) as f:
        return json.load(f)


# ----------------------------------------------------------------------------------------------------------------------
# center: Newton on G0 (not rigorous)


def run_center(a):
    ctx.prec = a.prec
    model = Model()
    P = Par(a)
    u_m = ar(P.u_m)
    Ru = abs(u_m)
    r = arb(a.r0).mid()
    s = ar(Fraction(a.s0))
    Rs = ar(Fraction(a.rs))
    t0 = time.time()
    for it in range(a.iters):
        rD = D(r, 1)
        m1 = side_s(model, rD, P.NT_s, Ru, P.th_s, bounds=False)
        m0 = side_0(model, rD, P.NT_0, Rs, P.th_0, bounds=False)
        if it == 0:
            for _ in range(12):
                g1, g2, d1, d2 = G0(m1, m0, u_m, s)
                s = s - g1.v / d1
        g1, g2, d1, d2 = G0(m1, m0, u_m, s)
        M = jac(g1, g2, d1, d2)
        dz = M.solve(arb_mat(2, 1, [g1.v, g2.v]))
        print(f"  it {it}: r {dec(r, 30)} s {dec(s, 20)}  |G0| = {up(g1.v).str(3)} {up(g2.v).str(3)}  "
              f"[{time.time() - t0:.0f} s]", flush=True)
        r = r - dz[0, 0]
        s = s - dz[1, 0]
        r, s = r.mid(), s.mid()
    out = dict(r=dec(r, a.digits), s=dec(s, a.digits), u_m=str(P.u_m), nt_s=P.NT_s, nt_0=P.NT_0, prec=a.prec,
               theta_s=a.theta_s, theta_0=a.theta_0, rs=a.rs, gam="7/5", mutate=sorted(MUT))
    g_final = G0(m1, m0, u_m, s)
    print(f"centre: r = {dec(r, 40)}  s = {dec(s, 30)}  (table r^(3) = {TABLE_R3}, difference "
          f"{(r - arb(TABLE_R3)).str(3, radius=False)})")
    if a.out:
        with open(a.out, "w") as f:
            json.dump(out, f, indent=1)
        print("wrote", a.out)
    return 0


def build_pair(model, r, P, Rs, bounds):
    u_m = ar(P.u_m)
    # The P_s curve is evaluated at u_m = R, on the circle of its norm. That is valid: h is in l1_R, so y converges absolutely on
    # |u| <= R and is continuous there, and the orbit x(e^(mu t)) (a solution for u < R) has a limit as u -> R, so it reaches that
    # limit (a solution with a limit at a finite time continues). `Manifold.at` refuses a point outside |u| <= R.
    m1 = side_s(model, r, P.NT_s, abs(u_m), P.th_s, bounds=bounds)
    m0 = side_0(model, r, P.NT_0, Rs, P.th_0, bounds=bounds)
    return m1, m0, u_m


def remainder_B(m1, m0, u_m, X_r):
    """B_1, B_2 with |eps_i| <= B_i for every r in the box (and every s with |s| <= R_s)"""
    b1, b0 = m1.bounds, m0.bounds
    q = m1.x_eq[0].v + m1.at(u_m)[0].v
    qmin = q.lower() - b1["delta1"]
    if not (qmin > 0):
        raise ArithmeticError("q_1(u_m) - delta not positive")
    B1 = b0["delta1"] + b1["delta1"] / (qmin * (qmin - b1["delta1"]))
    if "b_drop_q" in MUT:
        B1 = b0["delta1"]
    B2 = b0["delta2"] + b1["delta2"]
    return B1.upper(), B2.upper()


def krawczyk_step(zc, Zr, Zs, Gc, Jc, JZ, B, tau):
    """K(Z) = z_c - A (G0(z_c) - tau) + (I - A DG0(Z)) (Z - z_c) + A [-B, B]; returns (K_r, K_s) balls"""
    A = Jc.inv()
    if "k_pointJ" in MUT:
        JZ = Jc
    I2 = arb_mat(2, 2, [1, 0, 0, 1])
    dz = arb_mat(2, 1, [Zr - zc[0], Zs - zc[1]])
    Gv = arb_mat(2, 1, [Gc[0] - tau[0], Gc[1] - tau[1]])
    Bv = arb_mat(2, 1, [arb(0, B[0]), arb(0, B[1])])
    if "k_noB" in MUT:
        Bv = arb_mat(2, 1, [arb(0), arb(0)])
    K = arb_mat(2, 1, [zc[0], zc[1]]) + (A * Gv if "k_sign" in MUT else -(A * Gv)) + (I2 - A * JZ) * dz + A * Bv
    return K[0, 0], K[1, 0], A


def chk_krawczyk_planted(Jc, B, zc, w):
    """krawczyk_step on a planted G = G0 + eps, G0(z) = Jc (z - z_a) with z_a displaced from the centre and eps_i = +-0.99 B_i
    chosen to push the zero z_a - A eps to 0.99 of the half width of A [-B, B], in each component in turn: it must lie in K(Z)"""
    A = Jc.inv()
    Zr, Zs = arb(zc[0], w), arb(zc[1], w)
    za = arb_mat(2, 1, [zc[0] + w * 3 / 10, zc[1] - w * 2 / 10])
    Gc = Jc * (arb_mat(2, 1, [zc[0], zc[1]]) - za)
    ok, info = True, []
    for k in range(2):
        eps = arb_mat(2, 1, [B[j] * arb(99) / 100 * (1 if bool(A[k, j] > 0) else -1) for j in range(2)])
        zp = za - A * eps
        Kr, Ks, _ = krawczyk_step(zc, Zr, Zs, [Gc[0, 0], Gc[1, 0]], Jc, Jc, B, [arb(0), arb(0)])
        inn = bool(Kr.contains(zp[0, 0])) and bool(Ks.contains(zp[1, 0]))
        ok = ok and inn
        info.append(f"zero at {(abs(zp[k, 0] - za[k, 0]) / (up(A[k, 0]) * B[0] + up(A[k, 1]) * B[1])).str(3, radius=False)} of |A| B in component {k}: "
                    f"in K {inn}")
    return ok, "; ".join(info)


def tail_vs_bound(ml, mX):
    """the measured weighted tail sum_{NT < j <= 2 NT} (|Y_1j| + theta |Y_2j|) R^j of the 2 NT series ml, against the contraction's
    bound eps0 / (1 - kappa) on ||h|| (<= delta) of the box build mX"""
    NT, R, th, bb = mX.NT, mX.R, mX.theta, mX.bounds
    t, Rp = arb(0), arb(1)
    for j in range(1, 2 * NT + 1):
        Rp = Rp * R
        if j > NT:
            t = t + (up(ml.Y[0][j].v) + th * up(ml.Y[1][j].v)) * Rp
    t = t.upper()
    return bool(t <= bb["tail_bound"]) and bool(t <= bb["delta"]), t


def inside(k, Z):
    """k strictly inside the ball Z"""
    return bool(k.upper() < Z.upper()) and bool(k.lower() > Z.lower())


def run_enclose(a):
    ctx.prec = a.prec
    t0 = time.time()
    model = Model()
    P = Par(a)
    cen = load_center(a.center)
    u_m_ar = ar(P.u_m)
    zr = arb(cen["r"]).mid()
    zs = arb(cen["s"]).mid()
    w = arb(a.box)
    ok_all = True

    def say(msg):
        print(f"[{time.time() - t0:5.0f} s] {msg}", flush=True)

    say(f"python-flint {flint.__version__}, FLINT {getattr(flint, '__FLINT_RELEASE__', getattr(flint, '__FLINT_VERSION__', '?'))}, "
        f"Python {sys.version.split()[0]}")
    say(f"centre r = {dec(zr, 30)}, s = {dec(zs, 20)}; box half width {a.box}; NT {P.NT_s}/{P.NT_0}; prec {a.prec}; "
        f"mutations {sorted(MUT)}")
    tau = [arb(0), arb(0)]
    rc, sc = zr, zs
    z0 = None
    if a.plant:
        # planted target: z_0 = (R0, s_0) is the zero of G - tau, tau = G(z_0) taken from series of twice the length (its
        # truncation error is ~1e-100, far below the NT series' remainder bound B), s_0 from p_0(s_0) = 1/q_1(u_m) at R0
        R0 = arb(a.plant).mid()
        Rs0 = ar(Fraction(cen["rs"]))
        PL = Par(a)
        PL.NT_s, PL.NT_0 = 2 * P.NT_s, 2 * P.NT_0
        m1, m0, _ = build_pair(model, D(R0, 1), PL, Rs0, False)
        s0 = sc
        for _ in range(12):
            g1, g2, d1, d2 = G0(m1, m0, u_m_ar, s0)
            s0 = s0 - g1.v / d1
        s0 = s0.mid()
        g1, g2, d1, d2 = G0(m1, m0, u_m_ar, s0)
        tau = [g1.v, g2.v]
        z0 = (R0, s0)
        m1n, m0n, _ = build_pair(model, D(R0, 1), P, Rs0, False)
        gn = G0(m1n, m0n, u_m_ar, s0)
        eps_meas = [tau[0] - gn[0].v, tau[1] - gn[1].v]
        dr = arb(a.displace)
        rc, sc = (R0 + dr).mid(), (s0 + dr / 10).mid()
        say(f"planted z_0 = (r {dec(R0, 20)}, s {dec(s0, 20)}), target G0(z_0) = ({tau[0].str(3)}, {tau[1].str(3)}); "
            f"centre moved to r {dec(rc, 20)}")
    elif a.displace != "0":
        dr = arb(a.displace)
        rc, sc = (zr + dr).mid(), (zs + dr / 10).mid()
        say(f"centre displaced by {a.displace} (s by a tenth): r {dec(rc, 30)}")
    Rs = ar(Fraction(cen["rs"]))
    # point build at the centre
    m1, m0, _ = build_pair(model, D(rc, 1), P, Rs, False)
    g1, g2, d1, d2 = G0(m1, m0, u_m_ar, sc)
    Gc, Jc = [g1.v, g2.v], jac(g1, g2, d1, d2)
    res = [max(up(m1.res0[0].v), up(m1.res0[1].v)).str(3), max(up(m0.res0[0].v), up(m0.res0[1].v)).str(3)]
    say(f"equilibrium residuals at the centre: P_s {res[0]}, P_0 {res[1]}; |G0(z_c) - tau| = "
        f"{up(Gc[0] - tau[0]).str(3)}, {up(Gc[1] - tau[1]).str(3)}; det DG0 = {Jc.det().str(5)}")
    bad = max(up(m1.res0[0].v), up(m1.res0[1].v)).upper() > arb("1e-150") or max(up(m0.res0[0].v), up(m0.res0[1].v)).upper() > arb("1e-150")
    if bad:
        say("FAIL: an equilibrium formula does not give F = 0 at the centre (the model is inconsistent with the closed form)")
        return finish(a, False)
    ok_j, info_j = jac_vs_fd(model, P, Rs, rc, sc)
    say(f"DG0(z_c) against central differences at the production size: {info_j}")
    if not ok_j:
        say("FAIL: DG0 (dual numbers) disagrees with finite differences of G0")
        return finish(a, False)
    # box build with bounds
    Zr, Zs = arb(rc, w), arb(sc, w)
    Rs_box = Zs.abs_upper()
    Rs_box = Rs_box if Rs_box > Rs else Rs
    X = D(Zr, 1)
    m1X, m0X, _ = build_pair(model, X, P, Rs_box, True)
    b1, b0 = m1X.bounds, m0X.bounds
    zero = arb(0)
    for nm, mm in (("P_s", m1X), ("P_0", m0X)):
        okr = all(bool(f.v.contains(zero)) and bool(f.d.contains(zero)) for f in mm.res0)
        say(f"{nm}: eigenvalues mu = {mm.mu.v.str(8)}, nu = {mm.nu.v.str(8)} over the box; equilibrium residual over the box "
            f"({mm.res0[0].v.str(3)}, {mm.res0[1].v.str(3)}), d/dr ({mm.res0[0].d.str(3)}, {mm.res0[1].d.str(3)}) contains 0: {okr}")
        if not okr:
            say("FAIL: the equilibrium formula does not give F = 0 over the r-box")
            return finish(a, False)
    for nm, bb in (("P_s", b1), ("P_0", b0)):
        say(f"{nm}: n = ({bb['n1'].str(3)}, {bb['n2'].str(3)}), E_norm {bb['Enorm'].str(3)}, M_tail {bb['Mtail'].str(3)}, "
            f"Lipschitz {bb['Lth'].str(3)}, kappa {bb['kappa_c'].str(3)} closes {bb['closes']}, delta {bb['delta'].str(3)}")
        if not bb["closes"]:
            say(f"  closes needs: kappa <= 1/2 and eps0 + kappa delta <= delta ({bb['radius_ok']})")
    if not (b1["closes"] and b0["closes"]):
        say("FAIL: a contraction does not close")
        return finish(a, False)
    # M_tail against the exact norm of the tail operator at j0 = NT + 1, at the centre (it fails only if M_tail is certainly too small)
    for nm, mp_, bb in (("P_s", m1, b1), ("P_0", m0, b0)):
        nj = mp_.tail_norm_j0()
        okm = not bool(bb["Mtail"] < nj)
        say(f"{nm}: M_tail {bb['Mtail'].str(6, radius=False)} >= |(j0 mu - J)^-1|_theta at the centre, j0 = NT + 1: "
            f"{nj.str(6, radius=False)}: {okm}")
        if not okm:
            say("FAIL: M_tail is below the norm of the tail operator at j0 = NT + 1")
            return finish(a, False)
    B = remainder_B(m1X, m0X, u_m_ar, Zr)
    say(f"remainder bounds B = ({B[0].str(3)}, {B[1].str(3)})")
    ok_k, info_k = chk_krawczyk_planted(Jc, B, (rc, sc), w)
    say(f"Krawczyk step on a planted G with a zero displaced by 0.99 |A| B: {info_k}")
    if not ok_k:
        say("FAIL: the Krawczyk step does not contain a planted zero")
        return finish(a, False)
    # the bounds against the truth at production size, at z_c: a series of twice the length gives the tail and G_2NT
    PL2 = Par(a)
    PL2.NT_s, PL2.NT_0 = 2 * P.NT_s, 2 * P.NT_0
    m1L, m0L, _ = build_pair(model, D(rc, 1), PL2, Rs_box, False)
    gL = G0(m1L, m0L, u_m_ar, sc)
    ok_t = True
    for nm, ml, mm in (("P_s", m1L, m1X), ("P_0", m0L, m0X)):
        okt, t = tail_vs_bound(ml, mm)
        ok_t = ok_t and okt
        say(f"honesty {nm}: measured tail {t.str(3, radius=False)} <= eps0/(1 - kappa) {mm.bounds['tail_bound'].str(3, radius=False)} "
            f"(<= delta {mm.bounds['delta'].str(3, radius=False)}): {okt}")
    eps_c = [gL[0].v - Gc[0], gL[1].v - Gc[1]]
    okB = [bool(B[i] >= up(eps_c[i])) for i in range(2)]
    say(f"honesty G: |G_2NT - G_NT|(z_c) = ({up(eps_c[0]).str(3)}, {up(eps_c[1]).str(3)}) <= B: {okB}")
    if not (ok_t and all(okB)):
        say("FAIL: a bound is below the measured truncation error")
        return finish(a, False)
    if z0 is not None:
        hon = [bool(B[i] >= up(eps_meas[i])) for i in range(2)]
        say(f"planted point: measured eps(z_0) = G_2NT - G_NT = ({up(eps_meas[0]).str(3)}, {up(eps_meas[1]).str(3)}); B >= |eps|: {hon}; "
            f"ratios B/|eps| = ({(B[0] / up(eps_meas[0])).str(3, radius=False)}, {(B[1] / up(eps_meas[1])).str(3, radius=False)})")
        ok_all = ok_all and all(hon)
    g1X, g2X, d1X, d2X = G0(m1X, m0X, u_m_ar, Zs)
    JZ = jac(g1X, g2X, d1X, d2X)
    Kr, Ks, A = krawczyk_step((rc, sc), Zr, Zs, Gc, Jc, JZ, B, tau)
    closed = inside(Kr, Zr) and inside(Ks, Zs)
    say(f"K(Z): r in {dec(Kr, 30)}  radius {Kr.rad().str(3)}; s radius {Ks.rad().str(3)}; closes: {closed}")
    if not closed:
        return finish(a, False)
    rounds = 1
    while rounds < a.rounds:
        # refine: re-centre at the middle of K(Z), a box about it containing K(Z) (the zero lies in K(Z); the bounds B hold on
        # the smaller box); K(Z') is then evaluated with the same B
        rc2, sc2 = Kr.mid(), Ks.mid()
        ws = (max_up(Kr.rad(), Ks.rad()) * 3 / 2).upper()
        if ws.upper() <= arb(0):
            break
        Zr2, Zs2 = arb(rc2, ws), arb(sc2, ws)
        if not (Zr2.upper() < Zr.upper() + 0 and Zr2.lower() > Zr.lower() and Zs2.upper() < Zs.upper() and Zs2.lower() > Zs.lower()):
            break
        m1Y, m0Y, _ = build_pair(model, D(rc2, 1), P, Rs_box, False)
        gY = G0(m1Y, m0Y, u_m_ar, sc2)
        Gc2, Jc2 = [gY[0].v, gY[1].v], jac(*gY)
        m1Y, m0Y, _ = build_pair(model, D(Zr2, 1), P, Rs_box, False)
        gZ = G0(m1Y, m0Y, u_m_ar, Zs2)
        K2r, K2s, A = krawczyk_step((rc2, sc2), Zr2, Zs2, Gc2, Jc2, jac(*gZ), B, tau)
        c2 = inside(K2r, Zr2) and inside(K2s, Zs2)
        say(f"round {rounds + 1}: centre moved to the middle of K, box half width {ws.str(3)}; K(Z): r radius {K2r.rad().str(3)}, closes {c2}")
        if not c2:
            break
        done = K2r.rad() > Kr.rad() / 2
        Kr, Ks, Zr, Zs, rc, sc = K2r, K2s, Zr2, Zs2, rc2, sc2
        rounds += 1
        if done:
            break
    lo, hi = outward(Kr, 60)
    slo, shi = outward(Ks, 40)
    width = (arb(hi) - arb(lo))
    say(f"RESULT: r in [{lo}, {hi}]  width {width.str(3, radius=False)}")
    say(f"        s in [{slo}, {shi}]")
    tbl = arb(TABLE_R3)
    contains = Kr.contains(tbl)
    sc25 = 10 ** 25
    cell = [round(Fraction(x) * sc25) for x in (lo, hi)]
    same25 = cell[0] == cell[1] == round(Fraction(TABLE_R3) * sc25)
    say(f"table value {TABLE_R3} inside the enclosure: {contains}; enclosure rounds to the table's 25 digits: {same25}; "
        f"enclosure centre - table = {(Kr.mid() - tbl).str(3, radius=False)}")
    if z0 is not None:
        cz = bool(Kr.contains(z0[0]) and Ks.contains(z0[1]))
        say(f"planted z_0 in the enclosure: {cz}")
        ok_all = ok_all and cz
    elif a.displace != "0":
        cz = bool(Kr.contains(zr) and Ks.contains(zs))
        say(f"the centre file's zero of G0 (not the displaced centre) in the enclosure: {cz}")
        ok_all = ok_all and cz
    say(f"truncation limit: |A| B = ({(up(A[0,0]) * B[0] + up(A[0,1]) * B[1]).str(3)}) in r; delta_P_s {b1['delta'].str(3)}, "
        f"delta_P_0 {b0['delta'].str(3)}")
    if a.out:
        with open(a.out, "w") as f:
            json.dump(dict(r_lo=lo, r_hi=hi, width=width.str(3, radius=False), s_lo=slo, s_hi=shi, contains_table=bool(contains), rounds_to_table_25=bool(same25),
                           nt_s=P.NT_s, nt_0=P.NT_0, prec=a.prec, u_m=str(P.u_m), B=[B[0].str(3), B[1].str(3)],
                           delta_s=b1["delta"].str(3), delta_0=b0["delta"].str(3), mutate=sorted(MUT)), f, indent=1)
    return finish(a, ok_all)


def finish(a, ok):
    if a.expect_fail:
        print("RESULT:", "control fired as required (the certificate failed)" if not ok else "CONTROL DID NOT FIRE (the certificate passed)")
        return 0 if not ok else 1
    print("RESULT:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------------------------------
# selftest


def load_shoot():
    import importlib.util
    path = os.path.normpath(os.path.join(HERE, "..", "harmony", "implosion", "shoot_mp.py"))
    saved = sys.argv
    sys.argv = [saved[0]]
    try:
        spec = importlib.util.spec_from_file_location("shoot_mp", path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    finally:
        sys.argv = saved
    return mod


def mpv(x, d=70):
    import mpmath as mp
    return mp.mpf((x.v if isinstance(x, D) else x).str(d, radius=False))


def lcg(seed):
    x = seed
    while True:
        x = (x * 6364136223846793005 + 1442695040888963407) % (1 << 64)
        yield Fraction(x >> 11, 1 << 53)


RC = "1.079404393314556919795892437350973760364"      # the Newton zero at NT 300 (centre file), for the pointwise checks


def chk_pushforward(model, sh):
    """(q, T)-system and the chart at infinity against shoot_mp.F (independent code: the original (W, Z) field), at random points"""
    import mpmath as mp
    mp.mp.dps = 60
    sh.configure("7/5", 60, 20, 20)
    g = lcg(12345)
    worst = 0
    for _ in range(40):
        r = Fraction(107, 100) + Fraction(25, 1000) * next(g)
        q = 10 + 50 * next(g)
        T = Fraction(-3, 10) + Fraction(4, 10) * next(g)
        rD, qD, TD = D(ar(r)), D(ar(q)), D(ar(T))
        Fq, FT = model.F_q(qD, TD, rD)
        rm, qm, Tm = mp.mpf(r.numerator) / r.denominator, mp.mpf(q.numerator) / q.denominator, mp.mpf(T.numerator) / T.denominator
        S = mp.sqrt(qm)
        FW, FZ = sh.F(rm, Tm + S, Tm - S)
        e1 = abs(mpv(Fq) - S * (FW - FZ))
        e2 = abs(mpv(FT) - (FW + FZ) / 2)
        pm = 1 / qm
        Fp, FT2 = model.F_p(D(ar(1 / q)), TD, rD)
        e3 = abs(mpv(Fp) - pm * (-pm ** 2) * S * (FW - FZ))
        e4 = abs(mpv(FT2) - pm * (FW + FZ) / 2)
        scale = 1 + abs(FW) + abs(FZ)
        worst = max(worst, (e1 + e2 + e3 + e4) / scale)
    return worst < mp.mpf(10) ** -40, f"largest relative defect {mp.nstr(worst, 3)} (40 random points, both charts)"


def chk_Ps(model, sh):
    import mpmath as mp
    mp.mp.dps = 60
    sh.configure("7/5", 60, 20, 20)
    worst, worstD, worstM = 0, 0, 0
    g = lcg(777)
    for _ in range(8):
        r = Fraction(107, 100) + Fraction(25, 1000) * next(g)
        rD = D(ar(r))
        q, T, S0, W0, Z0 = model.Ps_closed(rD)
        Fq, FT = model.F_q(q, T, rD)
        worst = max(worst, abs(mpv(Fq)), abs(mpv(FT)))
        al = model.al
        DZ = 1 + (1 - al) / 2 * W0 + (1 + al) / 2 * Z0
        worstD = max(worstD, abs(mpv(DZ)))
        rm = mp.mpf(r.numerator) / r.denominator
        W, Z = sh.P_s(rm)
        worstM = max(worstM, abs(mpv(W0) - W), abs(mpv(Z0) - Z))
    ok = worst < mp.mpf(10) ** -50 and worstD < mp.mpf(10) ** -50 and worstM < mp.mpf(10) ** -50
    return ok, f"F(P_s) <= {mp.nstr(worst, 3)}, D_Z(P_s) <= {mp.nstr(worstD, 3)}, |P_s - shoot_mp.P_s| <= {mp.nstr(worstM, 3)} (8 values of r)"


def chk_sympy():
    import sympy as sp
    r, al, S, T, W, Z, R1 = sp.symbols("r alpha S T W Z R1")
    aW, bW, aZ, bZ = (1 + 2 * al) / 2, (1 - al) / 2, (1 - al) / 2, (1 + 2 * al) / 2
    NW = -(r + aW * W + bW * Z) * W + al / 2 * Z ** 2
    NZ = -(r + aZ * W + bZ * Z) * Z + al / 2 * W ** 2
    DW = 1 + (1 + al) / 2 * W + (1 - al) / 2 * Z
    DZ = 1 + (1 - al) / 2 * W + (1 + al) / 2 * Z
    FW, FZ = NW * DZ, NZ * DW
    sub = {W: T + S, Z: T - S}
    FS = sp.expand(((FW - FZ) / 2).subs(sub))
    FT = sp.expand(((FW + FZ) / 2).subs(sub))
    c = -(2 * al + 1) * T ** 2 + ((al - 1) * r - 3 * al - 1) * T - r
    ok1 = sp.expand(FS - S * (al ** 2 * S ** 2 + c)) == 0
    ok2 = sp.expand(FT - (S ** 2 * (3 * al ** 2 * T + al * (r - 1)) - T * (T + 1) * (T + r))) == 0
    # P_s at alpha = 1/5 (gamma = 7/5): F_S, F_T, D_Z vanish after reducing R1^2
    g = sp.Rational(7, 5)
    Rsq = g ** 2 * (r - 3) ** 2 - 2 * g * (3 * r ** 2 - 6 * r + 7) + (9 * r ** 2 - 14 * r + 9)
    W0 = (g ** 2 * r + (g + 1) * R1 - 3 * g ** 2 - 2 * g * r + 10 * g - 3 * r - 3) / (4 * (g - 1) ** 2)
    Z0 = (g ** 2 * r + (g - 3) * R1 - 3 * g ** 2 - 6 * g * r + 6 * g + 9 * r - 7) / (4 * (g - 1) ** 2)
    a5 = sp.Rational(1, 5)
    res = []
    for expr in (FS, FT, DZ):
        e = expr.subs(al, a5).subs({S: (W0 - Z0) / 2, T: (W0 + Z0) / 2, W: W0, Z: Z0})
        num = sp.numer(sp.together(sp.expand(e)))
        res.append(sp.rem(sp.expand(num), sp.expand(R1 ** 2 - Rsq), R1))
    ok3 = all(sp.simplify(x) == 0 for x in res)
    # F_S = S (...) has the factor S: with S != 0 the equilibrium conditions are c(T) + a^2 S^2 = 0 and F_T = 0
    return ok1 and ok2 and ok3, f"chart identities {ok1}, {ok2}; P_s residuals reduce to {res}"


def pts_curve(m, u, which):
    """point and tangent of a curve, (W, Z) and (dW, dZ) per unit parameter, as mpf"""
    import mpmath as mp
    y = m.at(ar(u))
    dy = m.dat(ar(u))
    x1 = m.x_eq[0].v + y[0].v
    x2 = m.x_eq[1].v + y[1].v
    d1, d2 = dy
    x1, x2, d1, d2 = (mp.mpf(z.str(70, radius=False)) for z in (x1, x2, d1, d2))
    if which == "s":
        q, T, dq, dT = x1, x2, d1, d2
    else:
        p_, T, dp, dT = x1, x2, d1, d2
        q, dq = 1 / p_, -dp / p_ ** 2
    S = mp.sqrt(q)
    dS = dq / (2 * S)
    return T + S, T - S, dT + dS, dT - dS


def chk_invariance(model, sh, m1, m0, u_m):
    """both curves are invariant under shoot_mp's original F: tangent parallel to the field (cross product / norms)"""
    import mpmath as mp
    mp.mp.dps = 60
    sh.configure("7/5", 60, 20, 20)
    rm = mp.mpf(RC)
    worst = 0
    det = []
    for m, which, us in ((m1, "s", ["0.5", "2.0", "5.6"]), (m0, "0", ["0.005", "0.02", "0.0357"])):
        for u in us:
            W, Z, dW, dZ = pts_curve(m, Fraction(u), which)
            FW, FZ = sh.F(rm, W, Z)
            cr = abs(dW * FZ - dZ * FW) / (mp.sqrt(dW ** 2 + dZ ** 2) * mp.sqrt(FW ** 2 + FZ ** 2))
            worst = max(worst, cr)
            det.append(mp.nstr(cr, 2))
    return worst < mp.mpf(10) ** -22, f"sin(angle) between tangent and shoot_mp's field at 6 points: {det} (NT-limited)"


def chk_orbit(model, sh, m1, u_m):
    """shoot_mp's Taylor stepper in (W, Z) from u = 0.5 to the section S = S_m reproduces T_1(u_m) of the series"""
    import mpmath as mp
    mp.mp.dps = 45
    sh.configure("7/5", 45, 30, 20)
    rm = mp.mpf(RC)
    W, Z, _, _ = pts_curve(m1, Fraction(1, 2), "s")
    Wt, Zt, _, _ = pts_curve(m1, Fraction(u_m), "s")
    St, Tt = (Wt - Zt) / 2, (Wt + Zt) / 2
    K = 30
    tol = mp.mpf(10) ** -38
    nstep = 0
    while True:
        Ws, Zs = sh.series_coeffs(rm, W, Z, 1, K)
        m1_ = abs(Ws[K]) + abs(Zs[K])
        h = (tol * (1 + abs(W) + abs(Z)) / m1_) ** (mp.mpf(1) / K)
        Wn, Zn = mp.polyval(Ws[::-1], h), mp.polyval(Zs[::-1], h)
        nstep += 1
        if (Wn - Zn) / 2 >= St:
            lo, hi = mp.mpf(0), h
            for _ in range(140):
                mid = (lo + hi) / 2
                if (mp.polyval(Ws[::-1], mid) - mp.polyval(Zs[::-1], mid)) / 2 < St:
                    lo = mid
                else:
                    hi = mid
            Wn, Zn = mp.polyval(Ws[::-1], lo), mp.polyval(Zs[::-1], lo)
            break
        W, Z = Wn, Zn
    err = abs((Wn + Zn) / 2 - Tt)
    return err < mp.mpf(10) ** -22, f"T at S = S_m: {mp.nstr((Wn + Zn) / 2, 25)} (stepper, {nstep} steps) vs series {mp.nstr(Tt, 25)}: {mp.nstr(err, 3)}"


def chk_jacobian(model, P, Rs):
    """DG0 (dual numbers + polynomial derivative in s) against central differences"""
    return jac_vs_fd(model, P, Rs, arb(RC).mid(), arb("0.0357335741541061882806988615768").mid())


def jac_vs_fd(model, P, Rs, r0, s0):
    """DG0 at (r0, s0) against central differences of G0 (step 1e-40): the same code path as the Jacobian over the box"""
    u_m = ar(P.u_m)
    h = arb("1e-40")
    m1, m0, _ = build_pair(model, D(r0, 1), P, Rs, False)
    g1, g2, d1, d2 = G0(m1, m0, u_m, s0)
    J = [[g1.d, d1], [g2.d, d2]]
    rp = build_pair(model, D(r0 + h), P, Rs, False)
    rm_ = build_pair(model, D(r0 - h), P, Rs, False)
    gp = G0(rp[0], rp[1], u_m, s0)
    gm = G0(rm_[0], rm_[1], u_m, s0)
    gsp = G0(m1, m0, u_m, s0 + h)
    gsm = G0(m1, m0, u_m, s0 - h)
    fd = [[(gp[0].v - gm[0].v) / (2 * h), (gsp[0].v - gsm[0].v) / (2 * h)],
          [(gp[1].v - gm[1].v) / (2 * h), (gsp[1].v - gsm[1].v) / (2 * h)]]
    worst = arb(0)
    for i in range(2):
        for j in range(2):
            e = up(J[i][j] - fd[i][j]) / (1 + up(J[i][j]))
            worst = e if e > worst else worst
    return bool(worst < arb("1e-30")), f"largest relative difference {worst.str(3, radius=False)} (step 1e-40, {ctx.prec} bits; entries {J[0][0].str(6)}, {J[0][1].str(6)}, {J[1][0].str(6)}, {J[1][1].str(6)})"


def chk_match(model, P, Rs):
    """the matching function vanishes at the table's r (the independent bisection of shoot_mp, 25 digits) when s solves its first
    component: the second component must be ~ |dG2/dr - ...| x 5e-26 ~ 1e-24"""
    u_m = ar(P.u_m)
    m1, m0, _ = build_pair(model, D(arb(TABLE_R3).mid(), 1), P, Rs, False)
    s = ar(Fraction("0.0357"))
    for _ in range(14):
        g1, g2, d1, d2 = G0(m1, m0, u_m, s)
        s = s - g1.v / d1
    g1, g2, d1, d2 = G0(m1, m0, u_m, s)
    ok = bool(up(g1.v) < arb("1e-60")) and bool(up(g2.v) < arb("1e-23"))
    return ok, f"at r = {TABLE_R3}: s = {dec(s, 15)}, |g1| = {up(g1.v).str(3, radius=False)}, |g2| = {up(g2.v).str(3, radius=False)} (must be < 1e-23)"


def chk_planted_manifold():
    """a field with an exactly known slow manifold (polynomial automorphism of a linear field): x1' = l x1,
    x2' = n (x2 - c2 x1^2 - c3 x1^3) + (2 c2 x1 + 3 c3 x1^2) l x1; manifold x2 = c2 u^2 + c3 u^3, u = x1"""
    l, n = D(ar(Fraction(1))), D(ar(Fraction(33, 10)))
    c2, c3 = ar(Fraction(7, 10)), ar(Fraction(-2, 5))
    x1, x2 = P2.var(0, 0), P2.var(1, 0)
    F1 = l * x1
    F2 = n * (x2 - c2 * x1 * x1 - c3 * x1 * x1 * x1) + (2 * c2 * x1 + 3 * c3 * x1 * x1) * x1 * l
    if "planted_c2" in MUT:
        F2 = n * (x2 - (c2 * ar(Fraction(101, 100))) * x1 * x1 - c3 * x1 * x1 * x1) + (2 * c2 * x1 + 3 * c3 * x1 * x1) * x1 * l
    M = Manifold((D(0), D(0)), F1, F2, 12, ar(Fraction(1, 2)), ar(1), "row1", "pos", bounds=True, label="planted")
    exact1 = [0, 1] + [0] * 11
    exact2 = [0, 0, c2, c3] + [0] * 9
    err = arb(0)
    for j in range(13):
        err = max_up(err, up(M.Y[0][j].v - exact1[j]))
        err = max_up(err, up(M.Y[1][j].v - exact2[j]))
    b = M.bounds
    return bool(err < arb("1e-60")) and bool(b["delta"] < arb("1e-60")), \
        f"max |a_j - exact| = {err.str(3, radius=False)}, delta = {b['delta'].str(3, radius=False)}, closes {b['closes']}"


def chk_refuse(model, P, Rs):
    r = D(arb(RC).mid(), 1)
    m1 = side_s(model, r, 20, abs(ar(P.u_m)), P.th_s, bounds=True)
    return (not m1.bounds["closes"]), f"NT = 20 at R = {abs(ar(P.u_m)).str(3)}: kappa = {m1.bounds['kappa_c'].str(3)} (closes: {m1.bounds['closes']}; must be False)"


def chk_tail_honesty(model, P, Rs):
    """the measured tail sum_{NT < j <= 2 NT} (|Y_1j| + theta |Y_2j|) R^j of a longer series must lie below delta"""
    out, ok = [], True
    rD = D(arb(RC).mid(), 1)
    for nm, fn, NT, R, th in (("P_s", side_s, 150, abs(ar(P.u_m)), P.th_s), ("P_0", side_0, 150, Rs, P.th_0)):
        mb = fn(model, rD, NT, R, th, bounds=True)
        ml = fn(model, rD, 2 * NT, R, th, bounds=False)
        t = arb(0)
        Rp = R ** NT
        for j in range(NT + 1, 2 * NT + 1):
            Rp = Rp * R
            t = t + (up(ml.Y[0][j].v) + th * up(ml.Y[1][j].v)) * Rp
        t = t.upper()
        d = mb.bounds["delta"]
        ok = ok and bool(t <= d) and mb.bounds["closes"]
        out.append(f"{nm}: measured tail {t.str(3, radius=False)} <= delta {d.str(3, radius=False)} (ratio delta/measured {(d / t).str(3, radius=False)})")
    return ok, "; ".join(out)


def chk_eig_order(model, P, Rs):
    """the eigenvalue order at both ends over a ball of r (the build refuses otherwise): P_s 0 < mu < nu, P_0 mu < 0 < nu"""
    rD = D(arb(RC).mid() + arb(0, arb("1e-14")), 1)
    m1 = side_s(model, rD, 4, abs(ar(P.u_m)), P.th_s, bounds=False)
    m0 = side_0(model, rD, 4, Rs, P.th_0, bounds=False)
    return True, f"P_s mu = {m1.mu.v.str(8)}, nu = {m1.nu.v.str(8)}; P_0 mu = {m0.mu.v.str(8)}, nu = {m0.nu.v.str(8)}"


def chk_disc_refusal(model, P, Rs):
    """a point on the circle |u| = R is accepted, one outside it is refused"""
    R = abs(ar(P.u_m))
    m = side_s(model, D(arb(RC).mid(), 1), 4, R, P.th_s, bounds=False)
    m.at(R)
    try:
        m.at(R * ar(Fraction(1001, 1000)))
    except CertError as ex:
        return True, f"|u| = R accepted; 1.001 R refused ({ex})"
    return False, "a point outside the disc was accepted"


def chk_krawczyk(model, P, Rs):
    """the Krawczyk step on a planted G (synthetic DG0 and B of the size of the production run)"""
    Jc = arb_mat(2, 2, [arb("-0.971734"), arb("0.358095"), arb("-17.0782"), arb("-0.283198")])
    return chk_krawczyk_planted(Jc, [arb("2.1e-59"), arb("4.7e-58")], (arb("1.0794").mid(), arb("0.0357").mid()), arb("1e-14"))


def run_selftest(a):
    ctx.prec = a.prec
    model = Model()
    sh = load_shoot()
    P = Par(a)
    Rs = ar(Fraction("0.036"))
    results = []
    t0 = time.time()

    def item(name, fn, *args, expect=True):
        try:
            ok, info = fn(*args)
        except Exception as ex:      # noqa: BLE001
            ok, info = False, f"exception {type(ex).__name__}: {ex}"
        good = (ok == expect)
        results.append(good)
        print(f"  {name}: {'PASS' if good else 'FAIL'}{'' if expect else ' (a control: it must fail under the mutation)'} - {info} [{time.time() - t0:.0f} s]", flush=True)
        return good

    print("selftest: model identities and cross-checks")
    item("S1a pushforward vs shoot_mp.F (both charts)", chk_pushforward, model, sh)
    item("S1b P_s: F = 0, D_Z = 0, equals shoot_mp.P_s", chk_Ps, model, sh)
    item("S1c sympy: chart identities and P_s residuals", chk_sympy)
    rD = D(arb(RC).mid(), 1)
    m1 = side_s(model, rD, 300, abs(ar(P.u_m)), P.th_s, bounds=False)
    m0 = side_0(model, rD, 300, Rs, P.th_0, bounds=False)
    item("S2a curves invariant under shoot_mp's original field", chk_invariance, model, sh, m1, m0, P.u_m)
    item("S2c matching function vanishes at the table's r (shoot_mp bisection)", chk_match, model, P, Rs)
    if not a.quick:
        item("S2b shoot_mp Taylor stepper orbit from u = 0.5 reaches T_1(u_m)", chk_orbit, model, sh, m1, P.u_m)
    item("S3 Jacobian (dual numbers) vs central differences", chk_jacobian, model, P, Rs)
    item("S4 planted manifold (exact slow manifold of a conjugated linear field)", chk_planted_manifold)
    item("S5 the contraction refuses at NT = 20", chk_refuse, model, P, Rs)
    item("S7 measured tail below the certified delta", chk_tail_honesty, model, P, Rs)
    item("S8 Krawczyk step contains a planted zero displaced by 0.99 |A| B", chk_krawczyk, model, P, Rs)
    item("S9 eigenvalue order: P_s 0 < mu < nu, P_0 mu < 0 < nu", chk_eig_order, model, P, Rs)
    item("S10 evaluation outside |u| <= R is refused", chk_disc_refusal, model, P, Rs)
    print("selftest: controls (each mutation must make its check FAIL)")
    for name, fn, args in (("dual_r", chk_jacobian, (model, P, Rs)), ("dual_div", chk_jacobian, (model, P, Rs)),
                           ("ode_c2", chk_pushforward, (model, sh)), ("ode_FTa", chk_pushforward, (model, sh)),
                           ("chart_dp", chk_pushforward, (model, sh)), ("ode_c1", chk_pushforward, (model, sh)),
                           ("planted_c2", chk_planted_manifold, ()),
                           ("k_noB", chk_krawczyk, (model, P, Rs)), ("k_sign", chk_krawczyk, (model, P, Rs)),
                           ("slowfast", chk_eig_order, (model, P, Rs)),
                           ("match_p", chk_match, (model, P, Rs))):
        was = name in MUT
        MUT.add(name)
        try:
            item(f"S6 mutation {name}", fn, *args, expect=False)
        finally:
            if not was:
                MUT.discard(name)
    ok = all(results)
    print("selftest:", "PASS" if ok else "FAIL", f"({sum(results)}/{len(results)} items)")
    return 0 if ok else 1


def add_common(ap):
    ap.add_argument("--u_m", default="28/5", help="parameter of the matching point on the P_s curve (= R_u)")
    ap.add_argument("--nt_s", type=int, default=600)
    ap.add_argument("--nt_0", type=int, default=500)
    ap.add_argument("--theta_s", default="100")
    ap.add_argument("--theta_0", default="1")
    ap.add_argument("--prec", type=int, default=1024)
    ap.add_argument("--mutate", action="append", default=[], help="mutation name (see MUTATIONS)")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("center")
    add_common(c)
    c.add_argument("--out")
    c.add_argument("--r0", default=TABLE_R3)
    c.add_argument("--s0", default="0.0357")
    c.add_argument("--rs", default="0.0360", help="R_s: radius of the P_0 curve in s (stored in the centre file)")
    c.add_argument("--iters", type=int, default=4)
    c.add_argument("--digits", type=int, default=150)
    e = sub.add_parser("enclose")
    add_common(e)
    e.add_argument("--center", required=True)
    e.add_argument("--box", default="1e-14", help="half width of the first box in r and s")
    e.add_argument("--rounds", type=int, default=8)
    e.add_argument("--plant", help="planted target: the zero of G - G0(z_0) is z_0 = (this r, its s)")
    e.add_argument("--displace", default="0", help="shift of the centre in r (and 0.1 of it in s)")
    e.add_argument("--expect-fail", action="store_true")
    e.add_argument("--out")
    t = sub.add_parser("selftest")
    add_common(t)
    t.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    for m in a.mutate:
        if m not in MUTATIONS:
            sys.exit(f"unknown mutation {m}; known: {sorted(MUTATIONS)}")
        MUT.add(m)
    try:
        if a.cmd == "center":
            return run_center(a)
        if a.cmd == "enclose":
            return run_enclose(a)
        return run_selftest(a)
    except CertError as ex:
        print(f"FAIL: {ex}", flush=True)
        return finish(a, False) if a.cmd == "enclose" else 1


if __name__ == "__main__":
    sys.exit(main())
