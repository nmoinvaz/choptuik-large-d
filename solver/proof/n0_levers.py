#!/usr/bin/env python3
"""Theorem B(1)'s threshold ln n0 = 89.75, term by term, and the lever estimates of notes/P7_scope.md 4.4 (#366).

Double precision, NOT rigorous: numerical evidence and conjecture, not a bound. It reads the stored outputs of the
certified chain (proof/B_chain.md) and recomputes its one competition (P7_scope.md 4.1) in floats:

    ln C_E   = 1/(2u*) + (1 - mu+) ln u* + ln ||V^-1|| + ln(x_Phi,-1 + x_Phi,+1)          (B5(2), b5_jump.py)
    x_Phi    = x^forcing + sum_B delta_B x^(B)      (B5(1)'s super-solutions, b5_bounds_k0.3_Z0.0085.json; delta of (H8))
    degree   : (1 - ||V|| ||V^-1|| eps_L) min_dX |J_D| / (||l~|| ||V^-1||) > ||V|| C_E / n                  (b7_ift.py)
    Krawczyk : K(X) in int X for F = J_D + Q, |Q| <= ||l~|| C_E / (n (1 - eps_L)), DQ by the product rule  (b7_ift.py)
    ln n0    = max(B7's first passing ln n on b7_ift.py's grid of 0.25, B5(1)'s kappa1/(Z cos kappa), B8's own)

The planted check: the recomputation must land on the certified 89.75 (b7_ift.json) and on C_E = e^76.9417
(b5_jump_d0_1e7.json). Each --mutate moves one term, and then the check must fail.

    python3 n0_levers.py                          the reproduction; exit 0 if it lands on 89.75, 1 if not
    python3 n0_levers.py --mutate=xphi            the forcing super-solution dropped from x_Phi (ln C_E -0.47)
    python3 n0_levers.py --mutate=ustar           u* = 0.0085 in place of 0.0081 (1/(2u*) -2.91)
    python3 n0_levers.py --mutate=minbd           min |J_D| on the boundary of X doubled (B7's margin -0.69)
                                                   each mutation must make the check fail: exit 0 when it does (caught)
"""
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import la  # noqa: E402

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate")
CERT_LN_N0, CERT_LN_CE = 89.75, 76.9417
KAPPA, KAPPA1 = 0.3, 0.6
XHAT = (2.5421480475, 0.7769940136)


def ln(x):
    return la.flog(x)


def expf(x):
    return la.fpow(math.e, x)


def load(name):
    with open(os.path.join(HERE, name)) as fh:
        return json.load(fh)


BALL = re.compile(r"\[\s*([-+0-9.eE]+)\s*\+/-\s*([0-9.eE+-]+)\s*\]")


def ball(s):
    """(mid, rad) of an arb string '[m +/- r]' or of a plain number, as floats"""
    m = BALL.match(s)
    if m:
        return float(m.group(1)), float(m.group(2))
    t = s.strip("[]")
    if t.startswith("+/-"):
        return 0.0, float(t[3:])
    return float(t), 0.0


# a small midpoint-radius interval arithmetic in floats (rounding not directed: this is double precision, not a proof)
class I:
    def __init__(self, m, r=0.0):
        self.m, self.r = float(m), float(r)

    def __add__(self, o):
        o = o if isinstance(o, I) else I(o)
        return I(self.m + o.m, self.r + o.r)

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, I) else I(o)
        return I(self.m - o.m, self.r + o.r)

    def __rsub__(self, o):
        return I(o) - self

    def __neg__(self):
        return I(-self.m, self.r)

    def __mul__(self, o):
        o = o if isinstance(o, I) else I(o)
        return I(self.m * o.m, math.fabs(self.m) * o.r + math.fabs(o.m) * self.r + self.r * o.r)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = o if isinstance(o, I) else I(o)
        lo = math.fabs(o.m) - o.r
        if lo <= 0:
            raise ZeroDivisionError("interval divisor contains 0")
        q = self.m / o.m
        return I(q, (self.r + math.fabs(q) * o.r) / lo)

    def mag(self):
        return math.fabs(self.m) + self.r

    def mig(self):
        return max(0.0, math.fabs(self.m) - self.r)


def theorem_a_data():
    """J_D(x^) (point run) and the interval Jacobian J(X) (box run) of Theorem A, as in b7_ift.theoremA_data"""
    pt, bx = load("lemma6_path_point.json"), load("lemma6_path_box_1e-9.json")
    c = lambda p: (I(*ball(p[0])), I(*ball(p[1])))           # (re, im)
    Dm1, Dp1 = c(pt["Dm1"]), c(pt["Dp1"])
    JD = (Dp1[0] - Dm1[0], Dp1[1] + Dm1[1])                  # Dp1 - conj(Dm1)
    dJ = [(c(bx["dDp1"][k])[0] - c(bx["dDm1"][k])[0], c(bx["dDp1"][k])[1] + c(bx["dDm1"][k])[1]) for k in range(2)]
    JX = [[dJ[0][0], dJ[1][0]], [dJ[0][1], dJ[1][1]]]
    return JD, JX, float(bx["h"])


def inv_norm(JX):
    a, b, c, d = JX[0][0], JX[0][1], JX[1][0], JX[1][1]
    det = a * d - b * c
    inv = [[d / det, -b / det], [-c / det, a / det]]
    return max(inv[i][0].mag() + inv[i][1].mag() for i in range(2))


def min_bd_JD(JD, JX, h, nsub=40):
    """lower bound of |J_D| on the boundary of X from J_D(x^) + J(X)(p - x^), each face cut into nsub segments"""
    best = math.inf
    for side in (0, 1):
        for sgn in (-1, 1):
            for k in range(nsub):
                seg = I(-h + (2 * k + 1) * h / nsub, h / nsub)
                dp = [None, None]
                dp[side] = I(sgn * h)
                dp[1 - side] = seg
                re_ = JD[0] + JX[0][0] * dp[0] + JX[0][1] * dp[1]
                im_ = JD[1] + JX[1][0] * dp[0] + JX[1][1] * dp[1]
                best = min(best, math.sqrt(re_.mig() ** 2 + im_.mig() ** 2))
    return best


def krawczyk(Fhat, JF, h):
    """b7_ift.krawczyk in floats: K(X) = x^ - Y F(x^) + (I - Y J(X)) (X - x^) inside int X"""
    Jm = [[JF[i][j].m for j in range(2)] for i in range(2)]
    det = Jm[0][0] * Jm[1][1] - Jm[0][1] * Jm[1][0]
    Y = [[Jm[1][1] / det, -Jm[0][1] / det], [-Jm[1][0] / det, Jm[0][0] / det]]
    margins = []
    for i in range(2):
        t = -(Y[i][0] * Fhat[0] + Y[i][1] * Fhat[1])
        for j in range(2):
            Mij = (1.0 if i == j else 0.0) - (Y[i][0] * JF[0][j] + Y[i][1] * JF[1][j])
            t = t + Mij * I(0.0, h)
        margins.append(h - t.mag())
    return all(m > 0 for m in margins), margins


def chain():
    """every term of the competition, recomputed in floats from the stored files"""
    lab, jump, b5 = load("b5_label.json"), load("b5_jump_d0_1e7.json"), load("b5_bounds_k0.3_Z0.0085.json")[0]
    ift, box = load("b7_ift.json"), load("b7_box.json")
    ss, delta = b5["supersolution"], jump["delta"]
    ustar, mu, Vinv, Vn, epsL = jump["ustar"], lab["mu_hi"], lab["Vinv_norm"], lab["V_norm"], lab["epsL"]
    if MUT == "ustar":
        ustar = 0.0085
    xphi = {}
    for m in (-1, 1):
        c = f"F{m:+d}"
        base = 0.0 if MUT == "xphi" else ss["forcing"]["x"][c]
        xphi[m] = base + sum(delta[b] * ss[f"unit_{b}"]["x"][c] for b in "PFCv")
    t = {}
    t["1/(2u*)"] = 1 / (2 * ustar)
    t["(1-mu+) ln u*"] = (1 - mu) * ln(ustar)
    t["ln ||V^-1||"] = ln(Vinv)
    t["ln(x_Phi sum)"] = ln(xphi[-1] + xphi[1])
    lnCE = sum(t.values())
    # B7 (b7_ift.py), in floats
    JD, JX, h = theorem_a_data()
    L = ift["lnorm"]                                            # sup ||l~||_1 of lemma P (b7_ift.ell_bound, stored)
    rP = min(float(box["hr"]) - h, float(box["hi"]))            # polydisc radius of X_C around X
    dL = L / rP
    rC = jump["cauchy"]
    Rh = Vn * Vinv * epsL
    mbd = min_bd_JD(JD, JX, h)
    if MUT == "minbd":
        mbd *= 2
    inm = inv_norm(JX)
    margin = ln(Vn * Vinv * L / ((1 - Rh) * mbd))
    CE = expf(lnCE)

    def tests(lnn):
        En = CE * expf(-lnn)
        Qb = L * En / (1 - epsL)
        dQ = dL * En / (1 - epsL) + L * (epsL / rC * En / (1 - epsL) ** 2 + En / rC / (1 - epsL))
        Fhat = [JD[0] + I(0, Qb), JD[1] + I(0, Qb)]
        JF = [[JX[i][j] + I(0, dQ) for j in range(2)] for i in range(2)]
        okK, mK = krawczyk(Fhat, JF, h)
        okD = (1 - Rh) * mbd / (L * Vinv) > Vn * En
        return okK, okD, mK, inm * Qb

    grid = [7400 + 25 * k for k in range(int((11000 - 7400) / 25) + 1)]
    first = next((g / 100 for g in grid if all(tests(g / 100)[:2])), None)

    def crossing(which):
        lo, hi = 74.0, 110.0
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (lo, mid) if tests(mid)[which] else (mid, hi)
        return hi

    b5dom = KAPPA1 / (b5["Z"] * la.fcos(KAPPA))
    b8 = [json.loads(s) for s in open(os.path.join(HERE, "b8m_scan_K4_box.log")) if s.startswith("{")]
    b8_close = min(r["L0"] for r in b8 if r.get("closes"))
    b8_fail = max((r["L0"] for r in b8 if not r.get("closes")), default=None)
    return dict(t=t, xphi=xphi, lnCE=lnCE, CE_stored=jump["lnCE"], margin=margin, Rh=Rh, mbd=mbd, L=L, inm=inm,
                Vn=Vn, Vinv=Vinv, epsL=epsL, mu=mu, ustar=ustar, first=first, deg=crossing(1), kraw=crossing(0),
                b5dom=b5dom, b8_close=b8_close, b8_fail=b8_fail, b8_rows=b8, stored_first=ift["ln_n0"],
                stored_minbd=ift["minbd"], stored_invJ=ift["invJ"], tests=tests, JD=JD, JX=JX, h=h)


def report(c):
    t = c["t"]
    print("Theorem B(1)'s threshold, term by term (double precision, from the stored certificate files)")
    print(f"  u* = {c['ustar']}, mu+ = {c['mu']:.6f}, ||V^-1|| = {c['Vinv']:.5f}, ||V|| = {c['Vn']:.5f}, "
          f"eps_L = {c['epsL']:.5f}")
    print(f"  x_Phi = ({c['xphi'][-1]:.1f}, {c['xphi'][1]:.1f}) (mu = -1, +1; forcing + delta of (H8) at d0 = 1e7)")
    for k, v in t.items():
        print(f"  {k:16s} {v:8.3f}")
    print(f"  ln C_E           {c['lnCE']:8.3f}   (stored b5_jump_d0_1e7.json: {c['CE_stored']:.4f})")
    print(f"  B7 degree margin {c['margin']:8.3f}   = ln(||V|| ||V^-1|| ||l~|| / ((1 - ||R||) min|J_D|)): ||l~|| = "
          f"{c['L']:.4e}, ||R|| = {c['Rh']:.4f}, min|J_D| = {c['mbd']:.4e} (stored {c['stored_minbd']:.4e})")
    print(f"     of which ln(1/min|k| on dX) = {ln(c['L'] * c['Vinv'] / c['mbd']):.3f}, "
          f"ln(||V||/(1 - ||R||)) = {ln(c['Vn'] / (1 - c['Rh'])):.3f}")
    print(f"  continuous crossings: degree {c['deg']:.3f} (= ln C_E + margin = {c['lnCE'] + c['margin']:.3f}), "
          f"Krawczyk {c['kraw']:.3f}")
    print(f"  B7 on b7_ift.py's grid (0.25): first ln n where both pass = {c['first']} (stored {c['stored_first']})")
    print(f"  B5(1) domain kappa1/(Z cos kappa) = {c['b5dom']:.3f}; B8 alone: closes at {c['b8_close']}, fails at "
          f"{c['b8_fail']} (b8m_scan_K4_box.log)")
    ln0 = max(c["first"] or math.inf, c["b5dom"], c["b8_close"])
    print(f"  => ln n0 = max(B7 {c['first']}, B5(1) {c['b5dom']:.2f}, B8 {c['b8_close']}) = {ln0:.2f}   "
          f"(certified {CERT_LN_N0})")
    return ln0


def main_repro():
    c = chain()
    ln0 = report(c)
    ok = abs(ln0 - CERT_LN_N0) < 0.005 and abs(c["lnCE"] - CERT_LN_CE) < 0.001
    print(f"check: lands on {CERT_LN_N0} and on ln C_E = {CERT_LN_CE}: {'PASS' if ok else 'FAIL'}"
          + (f"   [MUTATION {MUT}]" if MUT else ""))
    if MUT:
        print(f"MUTATION {MUT}: the check must FAIL: {'caught' if not ok else 'NOT caught'}")
        return 0 if not ok else 3
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main_repro())
