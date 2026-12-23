#!/usr/bin/env python3
"""Second implementation of the closing arithmetic of proof/B1_ustar.md (#366), for the review proof/B1_ustar_review.md.

Written from J1_lemma.md 2, 4, 5, 6 and B_chain.md 8.3, 17.6. It imports nothing from b1_ustar_table.py, j1_close.py, b7_ift.py (nor
b5_bounds, b5_label, la, python-flint): mpmath only for the closing arithmetic, with the stored records (b1_ustar_<chain>_*.json) as
inputs. Not interval arithmetic: a cross-check at 40 digits, not a certificate. Needs no 80-bit longdouble.

    python3 b1_ustar_rev.py [--chains=D,A,B,C] [--mutate=eps|gap|g5] [--rphi=0] [--json=out.json]
        1. J1: r_tot at the thresholds of the record `jscan` (G5 as written; G5 split at s0) and the smallest ln n (grid 0.5) with
           r_tot < 1, against the records; the by-hand integral of G5 against the split bound
        2. B7: C_E from the flow record, Lemma P's and theorem A's data (the numbers of the record `ift` for sup||l~||, taken as given),
           Krawczyk and the degree condition on the grid of 0.05 in ln n from 55: n0 and C7 against the record `ift`
        3. chain D's path cells (recipe of B1_ustar.md 2: polar cells, 40 % on the ray, the rest on the spiral, width from the record):
           each in D by the cone test and by the definition 1/z in U0 + K (sampled), the path covered by their union (sampled and
           chained), the largest |z| against the record; and |z r_Phi|/eps of the exact model at 5e-11 on the formal series at points of
           ten cells against the record's R_Phi (b5_numeric.py's machinery; --rphi=0 skips it)
    --mutate=eps  eps_flow halved (B7 inputs)      --mutate=gap  one cell of the cover removed
    --mutate=g5   the amplitude of B5(1) at s0 replaced by the largest amplitude (the gap's)
    Pass: n0 within 0.05 in ln n, ln C7 within 0.01, r_tot within 1 % (and the thresholds within one grid step), cover and D
    exact, R_Phi sampled <= the record's. Exit 0 when all pass, 1 when one fails (for a mutation: 1 = caught).
"""
import json
import math
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
mp.mp.dps = 40
KAPPA = mp.mpf("0.3")
CN, NH, THETA_W, A_P = mp.mpf("1.001"), 2, mp.mpf("0.01"), mp.mpf("2.5422")     # |C|,|C^-1| <= 1.001 (assumed in J1 8), harmonics, w, |P|
LOG = []


def load(name):
    d = json.load(open(os.path.join(HERE, name)))
    return d[0] if isinstance(d, list) else d


def chk(ok, msg):
    LOG.append((bool(ok), msg))
    print(("  ok   " if ok else "  FAIL ") + msg)
    return bool(ok)


# ---------------------------------------------------------------------------------------------------------------------
# 1. J1: r_tot = e^G - 1 + d e^G, G = int g + G1..G6 (J1_lemma.md 4.3, 5, 6)
# ---------------------------------------------------------------------------------------------------------------------
class J1Inputs:
    def __init__(self, ch):
        p = f"b1_ustar_{ch}_"
        lab, self.real, b5x, h2, ja = load(p + "labelflow.json"), load(p + "b5_real.json"), load(p + "b5x.json"), load(p + "j1_h2.json"), \
            load("b8m3_lcj_arc_M1_L45.json")
        f = mp.mpf
        self.u, self.dl, self.mu_lo, self.mu_hi = f(lab["ZL"]), f(lab["delta"]), f(lab["mu_lo"]), f(lab["mu_hi"])
        self.nV, self.nVi, self.GL = f(lab["V_norm"]), f(lab["Vinv_norm"]), f(lab["int_g"])
        self.cs = {k: f(v) for k, v in lab["coef_sup"].items()}
        self.ell = {k: f(v) for k, v in self.real["ell"].items()}
        self.Gmax, self.vt = f(self.real["Gmax"]), f(self.real["vt_lip"])
        self.n0exp, self.gam = f(self.real["n0exp"]), f(self.real["gamma"])
        self.xb5 = max(f(v) for v in b5x["supersolution"]["data"]["x"].values())          # B5(1) at Z = 0.0089: largest amplitude
        self.xgap = max(f(v) for v in h2["x_new"].values())                              # the gap (s0, u*]: largest amplitude
        self.s0 = f(h2["s0"])
        self.L0 = float(self.n0exp)
        self.Linv, self.Gam = f(ja["Linv"]), ja["Gamma"]
        self.kV = self.nV * self.nVi
        self.ok = bool(h2["ok"]) and bool(b5x["ok"]) and bool(ja["ok"]) and ja["outer"] == "arc"
        self.dp = self.mu_hi - self.mu_lo
        self.eq_delta = abs(self.dp - self.dl) < mp.mpf("1e-9")


def weights(Gam):
    names = ["V", "S", "b", "c"]
    M = mp.matrix(4, 4)
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            M[i, j] = (1 if i == j else 0) - mp.mpf(Gam[a][b]) / THETA_W
    w = mp.lu_solve(M, mp.matrix([1, 1, 1, 1]))
    return {a: w[i] for i, a in enumerate(names)}


def r_tot(I, lnn, split, xb5=None):
    L = mp.mpf(lnn)
    n = mp.exp(L)
    z1, tau = mp.exp(-mp.mpf("0.4") * L), mp.exp(-mp.mpf("0.6") * L)
    rho1 = (1 + mp.exp(mp.mpf("0.3") * L)) ** 2 / n
    u, dl, dp, kV = I.u, I.dl, I.dp, I.kV
    # B5's ell is for tau0 = n0^{-2 gamma}; Schwarz's bound is linear in tau0, so it scales with tau at every n (J1_lemma 4.1; below
    # the record's n0 this is an extrapolation of the constants, B5(1) itself is certified from n0 only)
    tau_rec = mp.exp(-2 * I.gam * I.n0exp)
    sc = tau / tau_rec
    ell = {k: v * sc for k, v in I.ell.items()}
    w = weights(I.Gam)
    lam = NH * I.Linv * CN / (1 - THETA_W)                                  # J1 2.2
    vV, vS, vc = w["V"] / w["S"] * rho1 * lam, lam, w["c"] / w["S"] * rho1 * lam
    vb = w["b"] / w["S"] * (rho1 / n + rho1 ** 2) * lam
    cP = CN * (vV + vS + 3 * A_P * vc)                                     # psi_P = C^-1 (v_V + v_S - [v_c P]), [ ] has 3 terms
    cC = vc
    cTh = vb / ((1 - 1 / n) * z1) + 3 * (A_P + mp.mpf("0.1")) * cP         # psi_th = beta/((1-eps) z) - [P P]/2
    gL = I.GL
    # the terms beyond lemma L's (J1_lemma 4.3), each an integral over [z1, u*] of the factor |z^-L V^-1 ... V z^L| <= kV t^-delta
    G1 = kV * 2 * ell["F"] * mp.power(z1, -1 - dl) / (1 + dl)                    # l_Phi |psi_Phi|/t^2
    G2 = 2 * kV * ell["P"] * mp.power(u, 1 - dl) / (1 - dl) \
        + 2 * I.nVi * 3 * ell["C"] * I.cs["kP"] * mp.exp(I.cs["kC"] * u) * mp.power(u, 3 - dl) / (3 - dl)
    G3 = kV * 3 * ell["v"] * 2 * I.vt / (n + 1) * mp.power(z1, -1 - dl)         # theta slaved: 2 vt_lip/(n+1)
    Xp = mp.exp(I.cs["kC"] * u) * 3 * CN * 2 * I.vt / (n + 1) * I.nV
    G4 = I.cs["gC"] * Xp * mp.power(u, 1 - dl) / (1 - dl)
    LJ = 2 * I.Gmax * 10 / mp.mpf("0.01") ** 2                             # Cauchy: second derivative on the polydisc, smallest radius 0.01
    # G5 = kV LJ eps int_{z1}^{u*} x(t)/t^2 dt:  written: x_max over z1;  split at s0: x_B5/z1 on [z1, s0], x_gap/s0 on (s0, u*]
    xb5 = I.xgap if MUT == "g5" else (I.xb5 if xb5 is None else xb5)
    if split:
        G5 = kV * LJ * tau * (xb5 + I.xgap * z1 / I.s0)
    else:
        G5 = kV * LJ * tau * max(xb5, I.xgap)
    G5_exact = kV * LJ * tau * z1 * (xb5 * (1 / z1 - 1 / I.s0) + I.xgap * (1 / I.s0 - 1 / u))   # the integral itself, the split's profile
    G6 = gL / n
    G = gL + G1 + G2 + G3 + G4 + G5 + G6
    # the slow data at z1 (J1 5): d = dP + dC + dTheta
    z1d = mp.power(z1, -dp)
    dP = 2 * u * I.cs["gP"] * kV * cP * z1d
    cC2 = mp.exp(I.cs["kC"] * u) * (cC + I.cs["kP"] * I.nVi * u * cP)
    dC = 2 * u * I.cs["gC"] * I.nV * cC2 * z1d
    dT = 3 * ell["v"] * kV * cTh * z1d * 2 / (n - 1)
    d = dP + dC + dT
    return dict(r=mp.exp(G) - 1 + d * mp.exp(G), G5=G5, G5_exact=G5_exact, G1=G1, d=d)


XB5_PIN = mp.mpf("339088.7286")      # the amplitude of B5(1) at Z = 0.0089, L0 = 79.55: the one the record `jscan` turns out to use (see the review)


def parse_log(path):
    """the rows of j1_aswritten.log / j1_split.log: {ln n: r_tot}"""
    out = {}
    for line in open(path):
        t = line.split()
        if len(t) > 3 and t[0] == "ln" and t[1] == "n":
            out[float(t[2].rstrip(":"))] = float(t[t.index("r_tot") + 1])
    return out


def j1_chain(ch, logdir=None):
    I = J1Inputs(ch)
    sc = load(f"b1_ustar_{ch}_jscan.json")
    dr, h8 = load(f"b1_ustar_{ch}_b5x.json")["delta_ref"], load(f"b1_ustar_h8_L{I.L0:g}_zb0.0089.json")["delta"]
    ok = chk(all(h8[k2] <= dr[k1] for k1, k2 in (("P", "P"), ("F", "Phi"), ("C", "C"), ("v", "th"))),
             f"chain {ch}: B8's data at rho_max = 0.0089 (Phi {h8['Phi']:.1f}) under the reference of B5(1)'s x at Z = 0.0089 (Phi {dr['F']:.0f})")
    ok &= chk(I.ok and I.eq_delta, f"chain {ch}: records closed (H2, B5(1) at Z = 0.0089, J-arc), delta = mu_hi - mu_lo")
    for var, split in (("as_written", False), ("split", True)):
        st = sc[var]
        # the record `jscan` (thresholds, G5 at them) is reproduced with B5(1)'s amplitude of the L0 = 79.55 record in the split
        for tag, xb in (("pinned x_B5 = 339088.7286", XB5_PIN), ("the chain's own x_B5", None)):
            if not split and xb is not None:
                continue
            mine = r_tot(I, st["ln_n"], split, xb)
            rel = abs(mine["r"] - st["r_tot"]) / st["r_tot"]
            good = rel < 0.01 if (xb is not None or not split) else None
            msg = (f"chain {ch} r_tot {var} at ln n {st['ln_n']} ({tag if split else 'record x'}): mine {float(mine['r']):.5f}, record "
                   f"{st['r_tot']:.5f} (rel {float(rel):.1e}); G5 mine {float(mine['G5']):.3e}, record {st['G5']:.3e}")
            if good is None:
                print("  info " + msg)
            else:
                ok &= chk(good, msg)
        thr = None
        for k in range(100, 400):
            L = mp.mpf(k) / 2
            if r_tot(I, L, split, XB5_PIN if split else None)["r"] < 1:
                thr = float(L)
                break
        ok &= chk(thr is not None and abs(thr - st["ln_n"]) <= 0.5, f"chain {ch} smallest ln n with r_tot < 1, {var}: mine {thr}, record {st['ln_n']}")
        if split:
            m0 = r_tot(I, I.L0, True)
            ok &= chk(m0["G5_exact"] <= m0["G5"], f"chain {ch} split bound >= the integral itself at L0 = {I.L0}: "
                                                   f"{float(m0['G5']):.3e} >= {float(m0['G5_exact']):.3e}")
    if logdir:                                                 # the author's logs at L0, 80, 100 (j1_aswritten.log, j1_split.log)
        for var, fn, split in (("as_written", "j1_aswritten.log", False), ("split", "j1_split.log", True)):
            rows = parse_log(os.path.join(logdir, fn))
            for L, rr in sorted(rows.items()):
                m = float(r_tot(I, L, split)["r"])
                good = (m >= 1 and rr >= 1) or abs(m - rr) / rr < 0.01
                ok &= chk(good, f"chain {ch} r_tot {var} at ln n {L}: mine {m:.6g}, author's log {rr:.6g}")
    return ok, thr_pair(I, sc)


def thr_pair(I, sc):
    return I.L0, sc["as_written"]["ln_n"], sc["split"]["ln_n"]


# ---------------------------------------------------------------------------------------------------------------------
# 2. B7: Krawczyk and the degree condition (B_chain.md 8.3)
# ---------------------------------------------------------------------------------------------------------------------
iv = mp.iv


def ball(s):                                                   # '[mid +/- rad]' of an arb printed by python-flint
    t = s.strip("[]").split("+/-")
    m, r = mp.mpf(t[0].strip()), mp.mpf(t[1].strip())
    return m, r


def cball(p):
    (a, ra), (b, rb) = ball(p[0]), ball(p[1])
    return (iv.mpf([a - ra, a + ra]), iv.mpf([b - rb, b + rb]))


def theorem_a():
    pt, bx = load("lemma6_path_point.json"), load("lemma6_path_box_1e-9.json")
    Dm, Dp = cball(pt["Dm1"]), cball(pt["Dp1"])
    JD = (Dp[0] - Dm[0], Dp[1] + Dm[1])                        # J_D = D_{+1} - conj(D_{-1})
    dJ = []
    for k in range(2):
        a, b = cball(bx["dDp1"][k]), cball(bx["dDm1"][k])
        dJ.append((a[0] - b[0], a[1] + b[1]))
    JX = [[dJ[0][0], dJ[1][0]], [dJ[0][1], dJ[1][1]]]          # rows Re, Im; columns A, omega
    return JD, JX, mp.mpf(bx["h"])


def lo_(x):
    return mp.mpf(x.a.a)


def hi_(x):
    return mp.mpf(x.b.a)


def mid_(x):
    return (lo_(x) + hi_(x)) / 2


def iabs(x):
    return max(abs(lo_(x)), abs(hi_(x)))


def inv_norm(JX):
    a, b, c, d = JX[0][0], JX[0][1], JX[1][0], JX[1][1]
    det = a * d - b * c
    if lo_(det) <= 0 <= hi_(det):
        return None
    inv = [[d / det, -b / det], [-c / det, a / det]]
    return max(iabs(inv[i][0]) + iabs(inv[i][1]) for i in range(2))


def min_bd(JD, JX, h, nsub=40):
    best = None
    for side in (0, 1):
        for sgn in (-1, 1):
            for k in range(nsub):
                t0 = -h + 2 * h * k / nsub
                seg = iv.mpf([t0, t0 + 2 * h / nsub])
                dp = [None, None]
                dp[side], dp[1 - side] = iv.mpf(sgn * h), seg
                re = JD[0] + JX[0][0] * dp[0] + JX[0][1] * dp[1]
                im = JD[1] + JX[1][0] * dp[0] + JX[1][1] * dp[1]
                lo = lambda x: 0 if lo_(x) <= 0 <= hi_(x) else min(abs(lo_(x)), abs(hi_(x)))
                val = mp.sqrt(lo(re) ** 2 + lo(im) ** 2)
                best = val if best is None or val < best else best
    return best


def krawczyk(xh, JD, JF, Qb, h):
    Jm = mp.matrix([[mid_(JF[i][j]) for j in range(2)] for i in range(2)])
    Y = Jm ** -1
    F = [JD[0] + iv.mpf([-Qb, Qb]), JD[1] + iv.mpf([-Qb, Qb])]
    dX = iv.mpf([-h, h])
    for i in range(2):
        t = iv.mpf(xh[i])
        for j in range(2):
            t = t - iv.mpf(Y[i, j]) * F[j]
            Mij = iv.mpf(1 if i == j else 0)
            for k in range(2):
                Mij = Mij - iv.mpf(Y[i, k]) * JF[k][j]
            t = t + Mij * dX
        if not (iabs(t - iv.mpf(xh[i])) < h):
            return False
    return True


def b7_chain(ch, crude=False, hybrid=False):
    p = f"b1_ustar_{ch}_"
    jump, jbox, ift = load(p + "jump_Kf.json"), load(p + "jump_box.json"), load(p + "ift.json")
    fl, flb, lab = load(p + "flowchain_Kf.json"), load(p + "flowchain_box.json"), load(p + "labelchain.json")
    bx = load("b7_box.json")
    f = mp.mpf
    u = f(jump["ustar"])
    eps = f(jump["epsL"])
    if MUT == "eps":
        eps = eps / 2                                          # control: eps_flow halved
    epsD, rC = f(jump["epsL_deriv"]), f(jump["cauchy"])
    Vn, Vin, mu = f(lab["V_norm"]), f(lab["Vinv_norm"]), f(jump["mu_hi"])
    pre = mp.exp(1 / (2 * u)) * mp.power(u, 1 - mu) * Vin
    CE, CEd = pre * (f(fl["xPhi"][0]) + f(fl["xPhi"][1])), pre * (f(flb["xPhi"][0]) + f(flb["xPhi"][1]))
    if hybrid:                                                 # estimate: F' to u1 = chain D's u* (M trivial there), then the real axis to u*
        fD, u1 = load("b1_ustar_D_flowchain_Kf.json"), f(load("b1_ustar_D_jump_Kf.json")["ustar"])
        CE = CEd = pre * (f(fD["xPhi"][0]) + f(fD["xPhi"][1])) * (u1 / u) * mp.exp((1 / u1 - 1 / u) / 2)
        crude = True
    if crude and not hybrid:                                   # option (c): the real segment's own amplitude at u* (j1_h2's x_new) for W(u*)
        xg = f(load(p + "j1_h2.json")["x_new"]["F"])
        CE = CEd = pre * 2 * xg
    ok = True
    if not crude:
        ok = chk(abs(CE / f(jump["CE"]) - 1) < 1e-9 and abs(CEd / f(jbox["CE"]) - 1) < 1e-9,
                 f"chain {ch} C_E from the flow: e^{float(mp.log(CE)):.4f}, record e^{jump['lnCE']:.4f} (box: e^{float(mp.log(CEd)):.4f})")
    JD, JX, h = theorem_a()
    inm, mbd = inv_norm(JX), min_bd(JD, JX, h)
    ok &= chk(abs(inm - f(ift["invJ"])) / inm < 2e-3 and abs(mbd - f(ift["minbd"])) / mbd < 2e-3,
              f"chain {ch} ||J(X)^-1|| {float(inm):.5g} (record {ift['invJ']:.5g}), min|J_D| on the boundary {float(mbd):.4e} (record {ift['minbd']:.4e})")
    L = f(ift["lnorm"])                                        # sup ||l~||_1 of Lemma P, taken from the record (shared)
    rP = min(f(bx["hr"]) - h, f(bx["hi"]))
    dL = L / rP
    ok &= chk(abs(dL / f(ift["dl"]) - 1) < 1e-9, f"chain {ch} |D l~| = sup ||l~||/r_P = {float(dL):.4g} (record {ift['dl']:.4g})")
    Rh = Vn * Vin * eps
    xh = [f("2.5421480475"), f("0.7769940136")]
    first, rows = None, []
    for k in range(5500, 11001, 5):
        lnn = f(k) / 100
        En, dEn = CE * mp.exp(-lnn), CEd * mp.exp(-lnn) / rC
        Qb = L * En / (1 - eps)
        dQ = dL * En / (1 - eps) + L * (epsD / rC * En / (1 - eps) ** 2 + dEn / (1 - eps))         # product rule on l~ (I+R)^-1 E
        JF = [[JX[i][j] + iv.mpf([-dQ, dQ]) for j in range(2)] for i in range(2)]
        okK = krawczyk(xh, JD, JF, Qb, h)
        okD = bool((1 - Rh) * mbd / (L * Vin) > Vn * En)
        rows.append((k / 100, okK and okD))
        if okK and okD and first is None:
            first = k / 100
        if first is not None and k / 100 >= first + 0.5 and not (okK and okD):
            break
    mono = first is not None and all(r[1] for r in rows if r[0] >= first)
    C7 = inm * L / (1 - eps) * CE
    if crude:
        what = "F' to u1 = 0.00929296 then the fast kernel along the real axis (an estimate: forcing and slow modes left out)" if hybrid \
            else "the real segment's amplitude x'_Phi at u*"
        print(f"  info chain {ch} (M) avoided, C_E from {what}: C_E = e^{float(mp.log(CE)):.3f}; B7 n0 = "
              f"{'e^%.2f' % first if first else 'none up to e^110'}, ln C7 = {float(mp.log(C7)):.3f}   (the record's flow: e^{ift['ln_n0']}, {ift['lnC7']:.3f})")
        return True, first
    ok &= chk(first is not None and mono and abs(first - ift["ln_n0"]) <= 0.05,
              f"chain {ch} B7 n0: mine e^{first}, record e^{ift['ln_n0']} (within 0.05; later rows pass: {mono})")
    ok &= chk(abs(float(mp.log(C7)) - ift["lnC7"]) <= 0.01, f"chain {ch} B7 ln C7: mine {float(mp.log(C7)):.4f}, record {ift['lnC7']:.4f} (within 0.01)")
    return ok, first


# ---------------------------------------------------------------------------------------------------------------------
# (M): the sizes that decide what a proof of it can use (B1_ustar.md 2; B1_ustar_review.md 2)
# ---------------------------------------------------------------------------------------------------------------------
def m_section(ch):
    """info only. Continuing Y+ along the spirals rho = u* e^{-c theta} from the arc |z| = s0 (c from the chain's to infinity, the last
    the real segment) needs |W| to stay in the state polydisc (radius 0.01 for C, the smallest). Budget: the largest growth the
    data x_B5 eps can take, ln(0.01/(x_B5 eps)). Along an ordered pair t before z on such a spiral the fast kernel grows by at
    most exp((1/s0 - 1/u*)/2); between a point t of the real segment and z on the ray at arg alpha it would grow by
    exp((1/s0 - cos(alpha)/r1)/2), the size of the transfer matrix over all pairs of R_out (the maximum principle gives only that)."""
    I = J1Inputs(ch)
    pa = load(f"b1_ustar_{ch}_b5_path.json")["path"]
    u, r1, s0 = mp.mpf(str(pa["ustar"])), mp.mpf(str(pa["r1"])), I.s0
    alpha = mp.pi / 2 + KAPPA
    budget = mp.mpf(I.L0) - mp.log(I.xb5) + mp.log(mp.mpf("0.01"))
    fam = (1 / s0 - 1 / u) / 2
    full = (1 / s0 - mp.cos(alpha) / r1) / 2
    zb = "0.0093" if ch == "D" else "0.0092"
    rho_max = json.loads(open(os.path.join(HERE, f"b8m_scan_K4_d0_1e7_L{I.L0:g}_zb{zb}.json")).read().strip().splitlines()[-1])["rho_max"]
    print(f"  info chain {ch} (M): B8's rho_max {rho_max:.6f}, u* <= rho_max: {float(u) <= rho_max}; budget ln(0.01/(x_B5 eps)) at L0 = {I.L0}: {float(budget):.1f}; fast growth over the ordered pairs of the "
          f"spiral family <= {float(fam):.1f}; over all pairs of R_out (real segment to the ray) {float(full):.1f}")
    return float(budget), float(fam), float(full)


# ---------------------------------------------------------------------------------------------------------------------
# 3. the path cells of chain D
# ---------------------------------------------------------------------------------------------------------------------
Z0 = mp.mpf("0.002")


def cells_of(u, r1, c, ncell, width, drop=None):
    a = mp.pi / 2 + KAPPA
    nray = max(2, int(ncell * 0.4))
    nsp = ncell - nray
    cells = []
    for i in range(nray):
        ra, rb = Z0 + (r1 - Z0) * i / nray, Z0 + (r1 - Z0) * (i + 1) / nray
        cells.append(("ray", ra * (1 - width), rb * (1 + width), a - width, a + width))
    for i in range(nsp):
        t1, t2 = a * (1 - mp.mpf(i) / nsp), a * (1 - mp.mpf(i + 1) / nsp)
        ra, rb = u * mp.exp(-c * t1), u * mp.exp(-c * t2)           # rho rises as theta falls
        tlo, thi = max(t2 - width, mp.mpf(0)), min(t1 + width, a)
        cells.append(("sp", ra * (1 - width), rb * (1 + width), tlo, thi))
    if drop is not None:
        cells.pop(drop)
    return cells


def in_D_def(z, Rp):
    """the definition of lemma S's domain: 1/z in U0 + K, K = {-3 pi/4 <= arg w <= 0}, U0 = sqrt2/R+"""
    w = 1 / z - mp.sqrt(2) / Rp
    if w == 0:
        return True
    return mp.im(w) <= 1e-30 and mp.arg(w) >= -3 * mp.pi / 4 - 1e-30 and mp.arg(w) <= 1e-30


def geometry():
    pr = load("b1_ustar_D_b5_path.json")
    pa = pr["path"]
    u, r1, c, ncell, width = (mp.mpf(str(pa[k])) for k in ("ustar", "r1", "c", "ncells", "width"))
    ncell = int(ncell)
    rp = mp.mpf(pr["rp"])
    Rp = rp * rp
    drop = ncell // 2 + 7 if MUT == "gap" else None
    cells = cells_of(u, r1, c, ncell, width, drop)
    ok = True
    # (a) every cell in D: the cone test at both theta ends (sin concave), and the definition at 40 points of the cell's polar box
    bad_cone = bad_def = 0
    for kind, rlo, rhi, tlo, thi in cells:
        for th in (tlo, thi):
            if not rhi < Rp * mp.sin(th + mp.pi / 4):
                bad_cone += 1
        for i in range(8):
            for j in range(5):
                z = mp.mpf(rlo + (rhi - rlo) * i / 7) * mp.expj(tlo + (thi - tlo) * j / 4)
                if not in_D_def(z, Rp):
                    bad_def += 1
    ok &= chk(bad_cone == 0 and bad_def == 0, f"chain D: {len(cells)} cells, cone test failures {bad_cone}, definition failures {bad_def} (r_p = {float(rp)})")
    # (b) the cover: path points (ray, spiral, the end point) in the union; and consecutive cells chain
    a = mp.pi / 2 + KAPPA

    def covered(rho, th):
        return any(rl <= rho <= rh and tl <= th <= th_ for _, rl, rh, tl, th_ in cells)
    miss = 0
    N = 4000
    for i in range(N + 1):
        rho = Z0 + (r1 - Z0) * i / N
        miss += not covered(rho, a)
        th = a * (1 - mp.mpf(i) / N)
        miss += not covered(u * mp.exp(-c * th), th)
    miss += not covered(u, mp.mpf(0))
    ok &= chk(miss == 0, f"chain D: path points (2 x {N + 1} + the end u* = {float(u)}) outside the union of the cells: {miss}")
    rm = max(cl[2] for cl in cells)
    ok &= chk(abs(float(rm) - pr["path"]["rmax"]) < 1e-9,
              f"chain D: largest |z| of a cell {float(rm):.7f}, record {pr['path']['rmax']:.7f}")
    ok &= jmax_check()
    # (c) R_Phi of the record against the exact model on ten cells
    if OPTS.get("rphi", "1") != "0":
        ok &= rphi_check(pr, cells, ncell)
    return ok


def jmax_check():
    """b5_flow.py's hard-coded J_max = 10 (the C-row's Jacobian entries, B_chain 16.2 (2); the review's F' uses it without checking it):
    C' = [C (E0 + theta)]/2, E0 = [P P]/2, entries of its Jacobian at |P_{+-1}| = A (random phases) and C = 1 + O(0.05), by central differences"""
    import random
    rnd = random.Random(7)
    best = 0.0

    def rate(x):
        P1, Pm1, C0, C2, Cm2 = x
        PP = {0: 2 * P1 * Pm1, 2: P1 * P1, -2: Pm1 * Pm1}
        E0 = {k: v / 2 for k, v in PP.items()}
        C = {0: C0, 2: C2, -2: Cm2}
        out = []
        for k in (0, 2, -2):
            out.append(sum(C[a] * E0[k - a] for a in C if (k - a) in E0) / 2)
        return out
    for _ in range(400):
        ph = [rnd.uniform(0, 2 * math.pi) for _ in range(2)]
        x = [complex(A_P) * complex(mp.cos(ph[0]), mp.sin(ph[0])), complex(A_P) * complex(mp.cos(ph[1]), mp.sin(ph[1])),
             1 + 0.05 * rnd.gauss(0, 1), 0.05 * complex(rnd.gauss(0, 1), rnd.gauss(0, 1)), 0.05 * complex(rnd.gauss(0, 1), rnd.gauss(0, 1))]
        for j in range(5):
            h = 1e-6
            xp, xm = list(x), list(x)
            xp[j] += h
            xm[j] -= h
            fp, fm = rate(xp), rate(xm)
            best = max(best, max(abs(a - b) / (2 * h) for a, b in zip(fp, fm)))
    return chk(best < 10, f"J_max = 10 of b5_flow.py (not checked by the review's F'): largest C-row Jacobian entry {best:.3f} at |P| = {float(A_P)}")



def rphi_check(pr, cells, ncell):
    saved = sys.argv
    sys.argv = [sys.argv[0]]
    sys.path.insert(0, HERE)
    import b5_numeric as NM                                    # the exact model and the formal series, shared with the notes (no cell code)
    import b5_system as BS
    sys.argv = saved
    mp.mp.dps = 30
    w = mp.mpf(NM.omega())
    inner = NM.Inner()
    eps = mp.mpf("5e-11")
    mdl, m0 = BS.Model(w, eps, mp), BS.Model(w, 0, mp)
    pick = [0, len(cells) // 8, len(cells) // 4, 2 * len(cells) // 5 - 1] + [2 * len(cells) // 5 + k * (len(cells) - 2 * len(cells) // 5 - 1) // 5 for k in range(6)]
    rec = pr["R_phi"]
    worst = wC = wT = 0.0
    for k in pick:
        kind, rlo, rhi, tlo, thi = cells[k]
        mx = 0.0
        for i in range(4):
            for j in range(3):
                z = (rlo + (rhi - rlo) * mp.mpf(i) / 3) * mp.expj(tlo + (thi - tlo) * mp.mpf(j) / 2)
                Yd, q = NM.state_in(inner, complex(z), float(w))
                P = {m: mp.mpc(q["P"][m]) for m in NM.ODD}
                Phi = {m: mp.mpc(q["Phi"][m]) for m in NM.ODD}
                C = {kk: mp.mpc(q["C"][kk]) for kk in NM.EVEN}
                vt = {kk: mp.mpc(0) for kk in NM.EVEN}
                dP, dPhi, dC, dvt = mdl.f_eps(z, P, Phi, C, vt)
                _, dPhi0, dC0, _ = m0.f_0(z, P, Phi, C, vt)
                rF = max(abs(dPhi[m] - dPhi0[m]) for m in NM.ODD)
                mx = max(mx, float(rF * abs(z) / eps))
                wC = max(wC, float(max(abs(dC0[kk]) for kk in NM.EVEN)))                 # R_C = sup |[C E0]|/2 (the inner C rate)
                wT = max(wT, float(max(abs(z * dvt[kk]) for kk in NM.EVEN)))             # T_F = sup |z Xi(Y_in)| (theta = 0 on Y_in)
        print(f"       cell {k:3d} ({kind}) |z| in [{float(rlo):.5f}, {float(rhi):.5f}], theta [{float(tlo):.3f}, {float(thi):.3f}]: max |z r_Phi|/eps = {mx:.4g}")
        worst = max(worst, mx)
    sec_best = 0.0                                              # the function over the old sector (rho <= 0.0092, 0 <= arg z <= alpha), no enclosure
    for i in range(10):
        for j in range(11):
            z = (mp.mpf("0.001") + (mp.mpf("0.0092") - mp.mpf("0.001")) * i / 9) * mp.expj((mp.pi / 2 + KAPPA) * j / 10)
            Yd, q = NM.state_in(inner, complex(z), float(w))
            P = {m: mp.mpc(q["P"][m]) for m in NM.ODD}
            Phi = {m: mp.mpc(q["Phi"][m]) for m in NM.ODD}
            C = {kk: mp.mpc(q["C"][kk]) for kk in NM.EVEN}
            vt = {kk: mp.mpc(0) for kk in NM.EVEN}
            dP, dPhi, dC, dvt = mdl.f_eps(z, P, Phi, C, vt)
            _, dPhi0, dC0, _ = m0.f_0(z, P, Phi, C, vt)
            sec_best = max(sec_best, float(max(abs(dPhi[m] - dPhi0[m]) for m in NM.ODD) * abs(z) / eps))
    print(f"  info the function |z r_Phi|/eps over a 10 x 11 grid of the old sector (|z| <= 0.0092, 0 <= arg z <= alpha): max {sec_best:.4g} "
          f"(no enclosure; the sector's certified R_Phi of the old record was 110.6: the excess is the enclosure's, near D's boundary)")
    ok = chk(worst <= rec and worst > 0.05 * rec, f"chain D: |z r_Phi|/eps sampled on 10 cells, max {worst:.4g} <= record R_Phi {rec:.4g} (and above 5 %: not vacuous)")
    ok &= chk(wC <= pr["R_C"] and wC > 0.05 * pr["R_C"], f"chain D: |[C E0]|/2 sampled, max {wC:.4g} <= record R_C {pr['R_C']:.4g}")
    ok &= chk(wT <= pr["TF"] and wT > 0.05 * pr["TF"], f"chain D: |z Xi(Y_in)| sampled (eps = 5e-11, theta = 0), max {wT:.4g} <= record T_F {pr['TF']:.4g}")
    return ok


# ---------------------------------------------------------------------------------------------------------------------
def main():
    chains = OPTS.get("chains", "D,A,B,C").split(",")
    logs = dict(kv.split(":", 1) for kv in OPTS.get("logs", "").split(",") if ":" in kv)       # --logs=D:dir,A:dir,...: the author's chain logs
    ok = True
    res = {}
    for ch in chains:
        print(f"== chain {ch}")
        if MUT in (None, "g5"):
            o1, (L0, tw, ts) = j1_chain(ch, logs.get(ch))
            ok &= o1
        if MUT in (None, "eps"):
            o2, n0 = b7_chain(ch)
            ok &= o2
            res[ch] = dict(n0_B7=n0)
        if MUT is None:
            res.setdefault(ch, {})["M"] = m_section(ch)
            b7_chain(ch, crude=True)
            if ch != "D":
                b7_chain(ch, hybrid=True)
    if MUT in (None, "gap") and "D" in chains:
        print("== chain D: path cells")
        ok &= geometry()
    if "json" in OPTS:
        json.dump(dict(ok=ok, checks=[(a, b) for a, b in LOG], mutate=MUT), open(OPTS["json"], "w"), indent=1)
    print(("ALL PASS" if ok else "FAIL") + (f"   [mutation {MUT}: exit 1 = caught]" if MUT else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
