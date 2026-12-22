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
                                                   each mutation must make the check fail: exit 1 when it does (caught)
    python3 n0_levers.py levers --inner=a.json[,b.json] [--out=levers.json]
                                                  the lever table of P7_scope.md 4.4.3 from n0_inner.py's outputs. Its
                                                  control: u* = 0.0081 at f = f1 (the certified x_Phi) must give back the
                                                  reproduction's crossings; --mutate=lever_ustar (u* 5 % high) must fail it
    python3 n0_levers.py levers --M=3 --inner=m3a.json[,m3b.json] --inner1=m1.json [--out=levers_M3.json]
                                                  the same table for the M-harmonic inner numerics of n0_inner.py --M=3.
                                                  mu_+, ||V||, ||V^-1|| and r(u*) are the M = 3 values stored in the inner
                                                  files; the certified x_Phi, B5(1)'s own condition, B7's ||l~||, J_D and
                                                  J(X), the box and B8 are held at their M = 1 values (--inner1: the M = 1
                                                  inner file that holds u* = 0.0081, from which f1 = 487 is taken). The
                                                  control is the M = 1 one, on --inner1's rows; a row with r >= 1 has no
                                                  crossing (B7's 1 - ||R|| <= 0) and prints inf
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
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------------------------------
# the lever estimates (P7_scope.md 4.4.3), from n0_inner.py's double-precision inner numerics
# ----------------------------------------------------------------------------------------------------------------------
H_CAP = 1e-6          # the largest box half-width: X plus the jump's Cauchy radius 1e-6 inside K = x^ +- 2e-6
GAMMA0, X_F = 0.3, 20.0   # b8m_bounds' outer="arc": B8 up to |x| = n^gamma0, which needs n^gamma0 > x_F
FINITE_D = [("5e4", 5e4, "README: full solves to D = 5x10^4 (far points; numerical evidence)"),
            ("4000", 4000.0, "README: the double-double ladder D 250-4000 (numerical evidence)"),
            ("73", 73.0, "README: double-double solves D 3.02-73 (numerical evidence)")]


def crossings(c, lnCE, order, Rh, h, rP):
    """continuous ln n where B7's degree and Krawczyk tests start to pass, for a jump error C_E / n^order"""
    L, Vn, Vinv, rC = c["L"], c["Vn"], c["Vinv"], 1e-6
    if Rh >= 1:                                                 # 1 - ||R|| <= 0: no ln n passes B7's test
        return math.inf, math.inf, math.inf
    epsL = Rh / (Vn * Vinv)                                     # the label distortion, as lemma L's eps_L
    mbd = c["mbd_ref"] * h / c["h"] if "mbd_ref" in c else min_bd_JD(c["JD"], c["JX"], h)
    deg = (lnCE + ln(Vn * Vinv * L / ((1 - Rh) * mbd))) / order
    if "mbd_ref" in c:                                          # --margin: the degree test only (no Krawczyk in R^4 here)
        return deg, deg, mbd
    dL = L / rP

    def kraw_ok(lnn):
        En = expf(lnCE - order * lnn)
        Qb = L * En / (1 - epsL)
        dQ = dL * En / (1 - epsL) + L * (epsL / rC * En / (1 - epsL) ** 2 + En / rC / (1 - epsL))
        Fhat = [c["JD"][0] + I(0, Qb), c["JD"][1] + I(0, Qb)]
        JF = [[c["JX"][i][j] + I(0, dQ) for j in range(2)] for i in range(2)]
        return krawczyk(Fhat, JF, h)[0]
    lo, hi = 0.0, 300.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if kraw_ok(mid) else (mid, hi)
    return deg, hi, mbd


def b8_reading():
    """B8's closing radius and its kernel's ray margin s_* and gamma_F against rho_max (b8m_scan_K4_box.log)"""
    rows = [json.loads(s) for s in open(os.path.join(HERE, "b8m_scan_K4_box.log")) if s.startswith("{")]
    close = max(r["rho_max"] for r in rows if r.get("closes"))
    fail = min(r["rho_max"] for r in rows if not r.get("closes"))
    rho = [r["rho_max"] for r in rows]
    a, b = la.polyfit(rho, [r["kernel"]["sstar"] for r in rows], 1)   # s_* = a rho + b
    fixed = [json.loads(s) for s in open(os.path.join(HERE, "b8m_scan_K4_fixedZ.log")) if s.startswith("{")]
    lo, hi = ln(X_F) / GAMMA0, 100.0                              # arc mode: (1 + n^gamma0)^2 / n <= the closing radius
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if (1 + expf(GAMMA0 * mid)) ** 2 * expf(-mid) <= close else (mid, hi)
    return dict(close=close, fail=fail, rows=rows, s_slope=a, s_icpt=b, rho_s0=-b / a, fixed=fixed, arc_lnn=hi)


def levers(paths):
    c = c1 = chain()
    M = int(OPTS.get("M", "1"))
    rows = {}
    for p in paths:
        for r in json.load(open(p))["rows"]:
            rows[r["ustar"]] = r
    rows1 = rows
    meta = json.load(open(paths[0]))
    if M > 1:                                     # M-harmonic inner numerics; everything of B7 and B5(1) held at M = 1
        assert meta.get("M") == M, f"{paths[0]} was made at M = {meta.get('M', 1)}"
        c = dict(c1, mu=meta["mu_plus"], Vn=meta["V_norm"], Vinv=meta["Vinv_norm"])
        rows1 = {r["ustar"]: r for r in json.load(open(OPTS["inner1"]))["rows"]}
        if "margin" in OPTS:                      # B7's margin measured at M (n0_margin.py): ||l~|| and min_dX |J_D| replace M = 1's
            mj = json.load(open(OPTS["margin"]))
            assert mj["M"] == M, f"{OPTS['margin']} was made at M = {mj['M']}"
            mbox = OPTS.get("mbox", "svd_1e-09")
            L_m, mbd_m = mj["ell_norm"], mj["boxes"][mbox]["min_lit_zero"]
            if "margin_cal" in OPTS:              # the M = 1 measured values scaled onto the certified ones (same factors)
                m1 = json.load(open(OPTS["margin1"]))
                L_m *= c1["L"] / m1["ell_norm"]
                mbd_m *= c1["mbd"] / m1["boxes"]["cube_1e-09"]["min_lit_certified"]
            mbd_m *= float(OPTS.get("mscale", "1"))   # a box scaled by this factor in every direction (the linear model)
            c = dict(c, L=L_m, mbd_ref=mbd_m)
    rscale = OPTS.get("rscale", "r")             # r: ||R|| = r (as at M = 1); strict: ||R|| = ||V|| ||V^-1|| r;
    strict = rscale == "strict"                  # inv: 1/(1 - ||R||) = the actual ||(I + R)^-1||_inf, R = V R~ V^-1
    if rscale == "inv":
        assert "V" in meta, "--rscale=inv needs inner files made with --withV (always there at M > 1)"
        import mpmath as mp
        cx = lambda a: mp.matrix([[mp.mpc(*x) for x in row] for row in a])
        Vm, Vim = cx(meta["V"]), cx(meta["Vinv"])
        for r_ in rows.values():
            Rt = cx(r_["Rt"])
            Rf = Vm * Rt * Vim
            Iv = mp.inverse(mp.eye(Rf.rows) + Rf)
            r_["inv_norm"] = float(max(sum(abs(Iv[i, j]) for j in range(Iv.cols)) for i in range(Iv.rows)))
            r_["R_full"] = float(max(sum(abs(Rf[i, j]) for j in range(Rf.cols)) for i in range(Rf.rows)))
    us = sorted(rows)
    if MUT == "lever_ustar":
        rows = {u: rows[u] for u in us}
        for u in us:
            rows[u] = dict(rows[u], ustar=u * 1.05)
        rows1 = rows if M == 1 else {u: dict(r_, ustar=u * 1.05) for u, r_ in rows1.items()}   # the control's rows too
    mu, Vinv, rP0 = c["mu"], c["Vinv"], 1e-8
    xcert = c1["xphi"][-1] + c1["xphi"][1]
    x1 = {u: sum(rows[u]["x1_mu"]) for u in us}
    x2 = {u: sum(rows[u]["x2_mu"]) for u in us if "x2_mu" in rows[u]}
    x1_ref = sum(rows1[0.0081]["x1_mu"])          # the M = 1 actual size at u* = 0.0081, whose certified size is xcert
    f1 = xcert / x1_ref
    f1m = float(OPTS["f1"]) if "f1" in OPTS else f1         # --f1=: the f = f1 columns use this value (the control keeps M = 1's)
    floor = float(OPTS["b8floor"]) if "b8floor" in OPTS else None
    b8 = b8_reading()

    def lnCE(u, x, f):
        uu = rows[u]["ustar"]
        return 1 / (2 * uu) + (1 - mu) * ln(uu) + ln(Vinv) + ln(f * x)
    print(f"Lever estimates for Theorem B({M})'s ln n0 (double precision; numerical evidence and conjecture, not bounds)")
    print(f"  f1 = certified x_Phi sum / actual at u* = 0.0081{' (M = 1)' if M > 1 else ''} = {xcert:.4g} / {x1_ref:.4g} = {f1:.1f} "
          f"(ln f1 = {ln(f1):.2f})")
    if M > 1:
        print(f"  M = {M}: mu+ = {c['mu']:.6f}, ||V|| = {c['Vn']:.4f}, ||V^-1|| = {c['Vinv']:.4f} (inner files); held at M = 1: "
              f"||l~|| = {c['L']:.4e}, J_D, J(X), box h{' (--margin: replaced, below)' if 'margin' in OPTS else ''}; r(u*) stands in for "
              + {"strict": "eps_L, ||R|| = ||V|| ||V^-1|| r (strict)",
                 "inv": "eps_L, and 1/(1 - ||R||) is the actual ||(I + R)^-1||_inf of R = V R~ V^-1 (inv)"}.get(
                  rscale, "both ||R|| and eps_L (as at M = 1)"))
    # the control: u* = 0.0081 at f = f1 with the certified ||R|| and box must give back the reproduction
    uu0 = rows1[0.0081]["ustar"]
    lc0 = 1 / (2 * uu0) + (1 - c1["mu"]) * ln(uu0) + ln(c1["Vinv"]) + ln(f1 * x1_ref)
    d0, k0, _ = crossings(c1, lc0, 1, c1["Rh"], c1["h"], rP0)
    ok = math.fabs(d0 - c1["deg"]) < 0.01 and math.fabs(k0 - c1["kraw"]) < 0.01
    print(f"  control ({'M = 1: ' if M > 1 else ''}u* = 0.0081, f = f1, ||R|| = {c1['Rh']:.3f}, h = 1e-9): degree {d0:.3f}, Krawczyk {k0:.3f}; "
          f"reproduction {c1['deg']:.3f}, {c1['kraw']:.3f}: {'PASS' if ok else 'FAIL'}"
          + (f"   [MUTATION {MUT}]" if MUT else ""))
    out = dict(f1=f1, control_ok=ok, rows=[])
    print(f"  B8: closes to rho_max = {b8['close']:.5f}, fails at {b8['fail']:.5f}; s_* = {b8['s_icpt']:.4f} "
          f"{b8['s_slope']:+.2f} rho, zero at rho = {b8['rho_s0']:.4f}; arc mode (gamma0 = {GAMMA0}): "
          f"ln n >= {b8['arc_lnn']:.2f} (desk)")
    mlev = "mbd_ref" in c                         # --margin: only lever (a); (b) and (c) are M = 1's boxes and Jacobian
    if mlev:
        print(f"  --margin={OPTS['margin']} box {OPTS.get('mbox', 'svd_1e-09')}{' (calibrated to the certified M = 1)' if 'margin_cal' in OPTS else ''}: "
              f"||l~|| = {c['L']:.4e}, min over dX of |J_D| = {c['mbd_ref']:.4e} at h = {c['h']:.0e}; degree test only (no Krawczyk "
              f"in R^{2 * ((M + 1) // 2)}); the (b) and (c) columns are not printed")
    else:
        print("   Z_b      r(u*) | (a) f=1   f=f1  B5own | (a)+(c) f=1  f=f1 | (a)+(c)+(b) f=1  f=f1 (2nd order, shift)"
              " | B8")
    for u in ([] if mlev else us):
        R = rows[u]["r"] * (c["Vn"] * c["Vinv"] if strict else 1.0)
        if rscale == "inv":                      # the R with 1/(1 - R) = ||(I + R)^-1||: 0 where that norm is below 1
            R = max(0.0, 1 - 1 / rows[u]["inv_norm"])
        rec = dict(ustar=u, r=R)
        for tag, f in (("1", 1.0), ("f1", f1m)):
            la_ = lnCE(u, x1[u], f)
            da, ka, _ = crossings(c, la_, 1, R, c["h"], rP0)
            dc, kc, mbd_c = crossings(c, la_, 1, R, H_CAP, H_CAP)
            rec[f"a_{tag}"], rec[f"c_{tag}"] = max(da, ka), max(dc, kc)
            if u in x2:
                d2, k2, mbd2 = crossings(c, lnCE(u, x2[u], f), 2, R, H_CAP / 2, H_CAP / 2)
                shift = la_ + ln(c["inm"] * c["Vn"] * Vinv * c["L"] / ((1 - R) * H_CAP / 2)) if R < 1 else math.inf
                rec[f"b2_{tag}"], rec[f"bs_{tag}"] = max(d2, k2), shift
                rec[f"b_{tag}"] = max(d2, k2, shift)
                rec[f"Kgrow_{tag}"] = shift - max(d2, k2)     # ln of the factor K must grow by for the shift to stop binding
        rec["b5own"] = ln(10 * rows[u]["x2_sup_path"] / rows[u]["x1_sup_path"]) if "x2_sup_path" in rows[u] else None
        rec["b8"] = None if u <= b8["close"] else b8["arc_lnn"]
        out["rows"].append(rec)
        bb = (f"{rec['b_1']:6.2f} {rec['b_f1']:6.2f} ({rec['b2_1']:.2f}, {rec['bs_1']:.2f}; f1: {rec['b2_f1']:.2f}, "
              f"{rec['bs_f1']:.2f})" if "b_1" in rec
              else "   -      -")
        print(f"  {u:<7} {R:7.4f} | {rec['a_1']:6.2f} {rec['a_f1']:6.2f} {('%5.2f' % rec['b5own']) if rec['b5own'] is not None else '    -'} | "
              f"{rec['c_1']:10.2f} {rec['c_f1']:6.2f} | {bb} | "
              + ("certified radius" if rec["b8"] is None else f"arc {rec['b8']:.2f}"))
    if "terms" in OPTS or mlev:                                 # lever (a), term by term (f = 1; f1 adds ln f1)
        print("  lever (a), term by term at f = 1 (f = f1 adds ln f1 = %.2f to ln(x_Phi sum)); h = 1e-9" % ln(f1m))
        print("   Z_b      1/(2u*)  (1-mu+)ln u*  ln||V^-1||  ln x_Phi   B7 margin | degree  Krawczyk | ln n0 (a)"
              + ("  f = f1" if mlev else ""))
        for u in us:
            R = rows[u]["r"] * (c["Vn"] * c["Vinv"] if strict else 1.0)
            if rscale == "inv":
                R = max(0.0, 1 - 1 / rows[u]["inv_norm"])
            uu = rows[u]["ustar"]
            lc = lnCE(u, x1[u], 1.0)
            da, ka, _ = crossings(c, lc, 1, R, c["h"], rP0)
            print(f"  {u:<7} {1 / (2 * uu):8.3f} {(1 - mu) * ln(uu):12.3f} {ln(Vinv):11.3f} {ln(x1[u]):9.3f} "
                  f"{da - lc:11.3f} | {da:7.2f} {ka:8.2f} | {max(da, ka):7.2f}"
                  + (f"  {max(da, ka) + ln(f1m):7.2f}" if mlev else "")
                  + (f"  | floor {floor:g}: {max(max(da, ka), floor):7.2f} {max(max(da, ka) + ln(f1m), floor):7.2f}"
                     if floor is not None else ""))
            if floor is not None or "f1" in OPTS:
                out.setdefault("terms", []).append(dict(ustar=u, inv_x=1 / (2 * uu), a1=max(da, ka), af1=max(da, ka) + ln(f1m),
                                                        margin=da - lc, ln_x=ln(x1[u]), R=R))
        if floor is not None or "f1" in OPTS:             # best row, with the measured f1 and the floor of B8 (new flags only)
            fin = [t for t in out.get("terms", []) if t["a1"] < math.inf and t["ustar"] <= float(OPTS.get("maxu", "inf"))]
            if fin:
                b1, bf = min(fin, key=lambda t: t["a1"]), min(fin, key=lambda t: t["af1"])
                print(f"  best over Z_b, f1 = {f1m:.4g} (ln f1 = {ln(f1m):.2f}): f = 1: {b1['a1']:.2f} at Z_b = {b1['ustar']}; "
                      f"f = f1: {bf['af1']:.2f} at Z_b = {bf['ustar']}"
                      + (f"; with the B8 floor {floor:g}: {max(b1['a1'], floor):.2f} (f = 1), {max(bf['af1'], floor):.2f} (f = f1)"
                         if floor is not None else ""))
                out["best"] = dict(f1=f1m, a1=b1["a1"], a1_at=b1["ustar"], af1=bf["af1"], af1_at=bf["ustar"], floor=floor)
    if 0.04 in rows and not mlev:                                            # lever (c): the box size, at Z_b = 0.04 and f = 1
        la_ = lnCE(0.04, x1[0.04], 1.0)
        for h in (1e-9, 1e-8, 1e-7, 3e-7, 1e-6):
            d, k, m = crossings(c, la_, 1, rows[0.04]["r"], h, max(h, rP0))
            print(f"  (c) at Z_b = 0.04, f = 1: h = {h:.0e}: degree {d:.2f}, Krawczyk {k:.2f}, min|J_D| {m:.4e}")
    rs = sorted(b8["rows"], key=lambda r: r["rho_max"])
    sl = [(q["kernel"]["sstar"] - p["kernel"]["sstar"]) / (q["rho_max"] - p["rho_max"]) for p, q in zip(rs, rs[1:])]
    print("  B8's s_* between stored rows: slopes " + ", ".join(f"{x:.2f}" for x in sl))
    for name, D, src in FINITE_D:
        print(f"  finite D: D = {name}: ln n = ln(D - 2) = {ln(D - 2):.2f}   ({src})")
    out.update(b8={k: v for k, v in b8.items() if k not in ("rows", "fixed")})
    if "out" in OPTS:
        with open(OPTS["out"], "w") as fh:
            json.dump(out, fh, indent=1)
    if MUT:
        print(f"MUTATION {MUT}: the control must FAIL: {'caught' if not ok else 'NOT caught'}")
    return 0 if ok else 1


if __name__ == "__main__":
    if POS and POS[0] == "levers":
        sys.exit(levers(OPTS["inner"].split(",")))
    sys.exit(main_repro())
