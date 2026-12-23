#!/usr/bin/env python3
"""The second reader's own numbers for chain E4 of B1_ustar_M_second.md (u* = 0.01359556, r_p = 0.139, L0 = 63.7; any L0 at that u*), #366.
proof/B1_ustar_E4_review.md.  Shares no code with the programs that made the records: it reads their JSON (inputs) and recomputes
  T1  lemma S's domain D = {rho U0 <= cos t + sin t}, U0 = sqrt2 / r_p^2, along the real segment, the ray, the spiral and the cells
      of `consts` (+-0.2 % in |z|, +-0.002 rad), and the region R_out that (M) tiles;
  T2  (M): the stiff exponent, the exponent of the fast mode itself (stiff + mu ln(u*/s0)), the arc amplitude N_arc eps, both programs' G;
  T3  B7: C_E from its factors, the degree inequality and the Krawczyk test from the stored inputs, the split of ln n,
      min |J_D| on the boundary of X from Theorem A's two records (mpmath), against the stored value;
  T4  J1: G1, G5, H2's pad, r_tot from the stored constants;  T5  XBALL.
Arithmetic: mpmath (50 digits) and float64.  Not an enclosure: the checks compare the stored ball bounds with an independent value.
    python3 b1_ustar_E4_check.py RECDIR [--M2=M_second_E4.json --Mr=M_rev_E4.json] [--out=check.json] [--mutate=edge|jd|xphi|G|pad]
RECDIR holds the chain's records (b5_path.json, b5_real.json, b5x.json, j1_h2.json, jump_Kf.json, jump_box.json, flow_Kf.json, ift.json,
labelchain.json).  --mutate must make the run exit 1: edge (u* 0.5 % past the edge of D), jd (J_D(x^) + 5e-11), xphi (x_Phi x 1000), G (a program's G
below the fast mode's exponent), pad (H2's pad 1e-10).  Exit 0 when every check passes.
"""
import json
import math
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
mp.mp.dps = 50
FAILS, ROWS = [], {}


def load(name):
    d = json.load(open(os.path.join(ARGS[0], name)))
    return d[0] if isinstance(d, list) else d


def chk(name, ok, text):
    print(("ok   " if ok else "FAIL ") + f"{name}: {text}")
    if not ok:
        FAILS.append(name)


# ---------------------------------------------------------------------------------------------------------------- T1: D
def t1(P):
    rp, u, r1, kappa = mp.mpf(P["rp"]), mp.mpf(P["u"]), mp.mpf(P["r1"]), mp.mpf("0.3")
    if MUT == "edge":
        u = mp.mpf("1.005") * rp * rp / mp.sqrt(2)
    Rp = rp * rp
    U0 = mp.sqrt(2) / Rp
    edge = Rp / mp.sqrt(2)
    a = mp.pi / 2 + kappa
    c = mp.log(u / r1) / a

    def ratio(rho, th):      # rho U0 / (cos th + sin th) <= 1 and 0 <= th <= pi: in D
        return rho * U0 / (mp.cos(th) + mp.sin(th))
    R = dict(edge=float(edge), u_over_edge=float(u / edge))
    chk("T1 real segment", u < edge, f"u*/edge = {R['u_over_edge']:.5f}, edge r_p^2/sqrt2 = {R['edge']:.6f}, room {float(edge - u):.3e}")
    corner = ratio(r1, a)
    chk("T1 corner (r1, alpha)", corner < 1, f"rho U0/(cos+sin) = {float(corner):.5f}, room {float(1 / corner - 1):.4f}")
    worst, th_worst = mp.mpf(0), None
    N = 4000
    for i in range(N + 1):
        th = a * i / N
        v = ratio(u * mp.exp(-c * th), th)
        if v > worst:
            worst, th_worst = v, th
    chk("T1 spiral", worst < 1, f"max over 4000 points {float(worst):.5f} at theta {float(th_worst):.3f}")
    rayw = max(ratio(mp.mpf("0.002") + (r1 - mp.mpf("0.002")) * i / 400, a) for i in range(401))
    chk("T1 ray", rayw < 1, f"max {float(rayw):.5f}")
    w, cellmax = mp.mpf("0.002"), mp.mpf(0)
    for i in range(0, N + 1, 5):          # cells: rho x (1 + w), theta +- w (theta clipped to [0, alpha]; sin(t + pi/4) concave: the ends bound it)
        th = a * i / N
        for t in (max(th - w, mp.mpf(0)), min(th + w, a)):
            cellmax = max(cellmax, ratio(u * mp.exp(-c * th) * (1 + w), t))
    chk("T1 spiral cells", cellmax < 1, f"max over cell corners {float(cellmax):.5f}")
    rr = P["rmax"]
    chk("T1 consts rho_max", mp.mpf(rr) <= edge, f"cells reach {rr:.8f} <= edge {float(edge):.8f}")
    R.update(corner=float(corner), spiral=float(worst), spiral_cells=float(cellmax), ray=float(rayw))
    ROWS["T1"] = R


# ---------------------------------------------------------------------------------------------------------------- T2: (M)
def t2(P, lab, x5, jh, Gs):
    s0 = mp.mpf("0.0089") * mp.cos(mp.mpf("0.3"))
    u = mp.mpf(P["u"])
    stiff = (1 / s0 - 1 / u) / 2
    mu = mp.mpf(lab["mu_hi"])
    fast = stiff + mu * mp.log(u / s0)      # |e^{-1/(2z)} z^mu| from s0 to u*: the growth of the fast mode itself along the real ray
    L0 = P["L0"]
    eps = mp.e ** (-mp.mpf(L0))
    xb = x5["supersolution"]["data"]["x"]
    NF = mp.mpf(xb["F-1"]) * eps
    NP = mp.mpf(xb["P-1"]) * eps / (mp.mpf("0.5") * s0)
    NC = mp.mpf(xb["C+0"]) * eps / (mp.mpf("0.01") * s0)
    Narc = max(NF, NP, NC)
    R = dict(s0=float(s0), stiff=float(stiff), fast_mode=float(fast), N_arc_eps=float(Narc))
    chk("T2 stiff exponent", abs(stiff - mp.mpf(Gs["Mr"]["G_stiff_max"])) < 1e-9, f"mine {float(stiff):.6f}, programs' {Gs['Mr']['G_stiff_max']:.6f}")
    for key, name in (("M2", "second"), ("Mr", "review")):
        G = Gs[key]["G"] * (0.9 if MUT == "G" else 1.0)
        chk(f"T2 G {name} >= fast mode", G >= fast + mp.mpf("0.05"), f"G = {G:.3f} against the fast mode's own exponent {float(fast):.3f} (+{G - float(fast):.2f})")
        R[f"G_{name}"] = G
    # the review's bound at e^{L0}: e^G (N_arc eps + forcing), its N_ball = 1; mine of N_arc eps
    Gr = Gs["Mr"]
    lnb = Gr["G"] + float(mp.log(Narc + mp.mpf(Gr["F_int"])))
    chk("T2 N_arc eps", abs(float(Narc) / Gr["N_arc_eps"] - 1) < 2e-3, f"mine {float(Narc):.4e}, review {Gr['N_arc_eps']:.4e} (row C+0 of B5(1) at Z = 0.0089)")
    chk("T2 review's bound", abs(lnb - Gr["ln_bound_over_ball_at_L0"]) < 0.02 and lnb < -10, f"ln(bound/ball) mine {lnb:.2f}, program {Gr['ln_bound_over_ball_at_L0']:.2f}")
    R["ln_bound_over_ball_review"] = lnb
    ROWS["T2"] = R


# ---------------------------------------------------------------------------------------------------------------- T3: B7
BALL = re.compile(r"\[\s*([-+0-9.eE]*)\s*(?:\+/-\s*([0-9.eE+-]+))?\s*\]")


def pball(s):
    m = BALL.fullmatch(s.strip())
    return mp.mpf(m.group(1) or 0), float(m.group(2) or 0)


def theorem_a():
    pt = json.load(open(os.path.join(HERE, "lemma6_path_point.json")))
    bx = json.load(open(os.path.join(HERE, "lemma6_path_box_1e-9.json")))
    cm = lambda p: (pball(p[0]), pball(p[1]))
    (dpr, dpi), (dmr, dmi) = cm(pt["Dp1"]), cm(pt["Dm1"])
    JD = [dpr[0] - dmr[0], dpi[0] + dmi[0]]                 # D+1 - conj(D-1)
    JDr = [dpr[1] + dmr[1], dpi[1] + dmi[1]]
    M, Mr = [[0, 0], [0, 0]], [[0, 0], [0, 0]]
    for k in range(2):
        (pr, pi_), (mr, mi) = cm(bx["dDp1"][k]), cm(bx["dDm1"][k])
        M[0][k], Mr[0][k] = pr[0] - mr[0], pr[1] + mr[1]
        M[1][k], Mr[1][k] = pi_[0] + mi[0], pi_[1] + mi[1]
    return JD, JDr, M, Mr, float(bx["h"])


def seg_min(a, b, T):
    """min over t in [-T, T] of |a + b t| for a, b in R^2"""
    bb = b[0] ** 2 + b[1] ** 2
    t = -(a[0] * b[0] + a[1] * b[1]) / bb if bb > 0 else 0
    t = max(-T, min(T, t))
    return min(math.hypot(a[0] + b[0] * s, a[1] + b[1] * s) for s in (-T, T, t))


def min_boundary(JD, JDr, M, Mr, h):
    """lower bound of |J_D| on the boundary of X = x^ + [-h, h]^2 : the midpoint model exactly (four faces), minus the radii at their largest"""
    best = None
    for side in (0, 1):
        for sgn in (-1, 1):
            a = [float(JD[i] + M[i][side] * sgn * h) for i in range(2)]
            b = [float(M[i][1 - side]) for i in range(2)]
            v = seg_min(a, b, h)
            best = v if best is None else min(best, v)
    rad = math.hypot(*[JDr[i] + (Mr[i][0] + Mr[i][1]) * h for i in range(2)])
    return best - rad, best


def t3(P, ju, jb, ift, lab, b7box):
    R = {}
    u = mp.mpf(P["u"])
    mu, Vin, Vn, epsL = mp.mpf(ju["mu_hi"]), mp.mpf(ju["Vinv"]), mp.mpf(lab["V_norm"]), mp.mpf(ju["epsL"])
    xphi = [mp.mpf(x) for x in ju["xPhi"]]
    if MUT == "xphi":
        xphi = [1000 * x for x in xphi]
    lnCE = 1 / (2 * u) + (1 - mu) * mp.log(u) + mp.log(Vin) + mp.log(sum(xphi))
    R["lnCE"] = float(lnCE)
    chk("T3 C_E from its factors", abs(lnCE - mp.mpf(ju["lnCE"])) < 2e-6 or MUT == "xphi",
        f"1/(2u*) {float(1 / (2 * u)):.4f} + (1-mu+) ln u* {float((1 - mu) * mp.log(u)):.4f} + ln|V^-1| {float(mp.log(Vin)):.4f} + ln sum x_Phi {float(mp.log(sum(xphi))):.4f} = {float(lnCE):.4f} (stored {ju['lnCE']:.4f})")
    kV = Vn * Vin
    JD, JDr, M, Mr, h = theorem_a()
    if MUT == "jd":
        JD = [JD[0] + mp.mpf("5e-11"), JD[1] + mp.mpf("5e-11")]
    mine, mid_only = min_boundary(JD, JDr, M, Mr, mp.mpf(h))
    inv_norm = None
    detM = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    inv_norm = float(max(abs(M[1][1]) + abs(M[0][1]), abs(M[1][0]) + abs(M[0][0])) / abs(detM))
    L = mp.mpf(ift["lnorm"])
    minbd_s = mp.mpf(ift["minbd"])
    chk("T3 min|J_D| on dX", mine >= float(minbd_s) * (1 - 1e-9) and mine <= 1.3 * float(minbd_s),
        f"mine {mine:.4e} (midpoint model {mid_only:.4e}), stored {float(minbd_s):.4e}; |J^-1|_inf mine {inv_norm:.2f}, stored {ift['invJ']:.2f}")
    R.update(minbd_mine=mine, minbd_mid=mid_only, minbd_stored=float(minbd_s), invJ_mine=inv_norm)
    # Lemma P: l0 = u* e^{-1/(2u*)} chi_S^T C^-1 V u*^Lambda and ||l~||_1 = (1 + eps_L)||l0||_1 + t1 + t2 + t3 + t4 (b7_ift.ell_bound; the slow
    # components of the label at u*; t3, the Q-term, is below 1e-11 and left out).  C(u*) from the review's own series (b5_path_review.formal_series)
    adj = json.load(open(os.path.join(ARGS[0], "b7_adjoint.json")))
    cx = lambda pr: complex(float(pball(pr[0])[0]), float(pball(pr[1])[0]))
    chi = [cx(c_) for c_ in adj["chi"]]
    chiD, chiS, chiC = chi[0:2], chi[2:4], chi[4:7]
    Vm = [[cx(lab["V"][i][j]) for j in range(2)] for i in range(2)]
    keep_argv = sys.argv
    sys.argv = [keep_argv[0], "flow", "--rp=0.139", "--ustar=0.01359556", "--r1=0.00888", "--L0=63.7"]
    sys.path.insert(0, HERE)
    import b5_path_review as PR
    from flint import acb as facb, arb as farb
    sys.argv = keep_argv
    Ys = PR.formal_series(facb(farb(PR.A_STAR)), facb(farb(PR.WF_STAR)), 40)
    Cu = {}
    for nu in (0, 2, -2):
        ser = Ys["C"][nu]
        tot = facb(0)
        for k in range(40):
            tot += ser[k] * farb(P["u"]) ** k
        Cu[nu] = complex(float(tot.real.mid()), float(tot.imag.mid()))
    Cm = [[Cu.get(a - b, 0) for b in (-1, 1)] for a in (-1, 1)]
    det = Cm[0][0] * Cm[1][1] - Cm[0][1] * Cm[1][0]
    Ci = [[Cm[1][1] / det, -Cm[0][1] / det], [-Cm[1][0] / det, Cm[0][0] / det]]
    ef = float(mp.e ** (-1 / (2 * u)))
    uf = float(u)
    w = float(2 * mp.pi / mp.mpf("1.64389375") * mp.mpf("0.7769940136"))
    Dg = [1 + 1j * a * w for a in (-1, 1)]                    # ODD = (-1, 1)
    pw = uf ** float(mp.mpf(lab["mu_hi"]))                      # |u*^lambda_j|: both lambda have the real part mu+
    rowS = [sum(chiS[k] * Ci[k][m] for k in range(2)) for m in range(2)]
    l0 = [abs(sum(rowS[m] * Vm[m][j] for m in range(2))) * uf * ef * pw for j in range(2)]
    l0n = sum(l0)
    pt, psC = ef * float(lab["flow_pt"]), ef * float(lab["flow_psC"])
    t1 = math.sqrt(uf) * sum(abs(sum(chiD[k] * Vm[k][j] for k in range(2))) for j in range(2)) * pt
    t2 = uf * sum(abs(sum(rowS[m] * Dg[m] * Vm[m][j] for m in range(2))) for j in range(2)) * pt
    t4 = sum(abs(c_) for c_ in chiC) * psC
    mineL = l0n * (1 + float(epsL)) + t1 + t2 + t4
    chk("T3 Lemma P", 1.0 - 1e-9 <= float(L) / mineL <= 1.002,
        f"|l~|_1 mine {mineL:.4e} = (1 + eps_L) {l0n:.4e} (chi_S, V, C(u*)^-1, u*^mu+ u* e^(-1/2u*)) + slow {t1:.2e} + {t2:.2e} + {t4:.1e}; stored {float(L):.4e}; C_0(u*) = {Cu[0].real:.5f}")
    R["l0_norm"] = l0n
    # the degree inequality: (1 - kV eps) minbd / (L Vin) > Vn E, E = C_E / n
    parts = dict(lnCE=lnCE, lnkV=mp.log(kV), lnL=mp.log(L), neg_ln_minbd=-mp.log(minbd_s if MUT != "jd" else mp.mpf(mine)), neg_ln_1mR=-mp.log(1 - kV * epsL))
    need = sum(parts.values())
    R["split"] = {k: float(v) for k, v in parts.items()}
    R["ln_n_degree"] = float(need)
    chk("T3 degree inequality", need <= mp.mpf(ift["ln_n0"]) + mp.mpf("0.0001") and need > mp.mpf(ift["ln_n0"]) - mp.mpf("0.05001"),
        f"ln n >= {float(need):.4f} (grid 0.05 -> {float(math.ceil(float(need) * 20 - 1e-9) / 20):.2f}; stored {ift['ln_n0']})")
    # Krawczyk on F = J_D + Q, from the stored inputs: Q <= L E/(1 - eps), DQ by the product rule (b7_ift.py's formulas, B_chain 8)
    hr, hi = mp.mpf(b7box["hr"]), mp.mpf(b7box["hi"])
    rP = min(hr - mp.mpf(h), hi)
    CE, CEd = mp.mpf(ju["CE"]), mp.mpf(jb["CE"])
    epsD, rC = mp.mpf(ju["epsL_deriv"]), mp.mpf(ju["cauchy"])
    Mm = [[float(M[i][j]) for j in range(2)] for i in range(2)]
    d = Mm[0][0] * Mm[1][1] - Mm[0][1] * Mm[1][0]
    Y = [[Mm[1][1] / d, -Mm[0][1] / d], [-Mm[1][0] / d, Mm[0][0] / d]]

    def kraw(lnn):
        E = CE * mp.e ** (-lnn)
        dE = CEd * mp.e ** (-lnn) / rC
        Qb = L * E / (1 - epsL)
        dQ = (L / rP) * E / (1 - epsL) + L * (epsD / rC * E / (1 - epsL) ** 2 + dE / (1 - epsL))
        Fr = [float(JDr[i] + Qb) for i in range(2)]
        # |Y F^| + sum_j |I - Y JF|_ij h < h, with JF = M +- (Mr + dQ)
        rJ = [[float(Mr[i][j] + dQ) for j in range(2)] for i in range(2)]
        marg = []
        for i in range(2):
            yf = abs(float(sum(Y[i][k] * JD[k] for k in range(2)))) + sum(abs(Y[i][k]) * Fr[k] for k in range(2))
            mm = sum(sum(abs(Y[i][k]) * rJ[k][j] for k in range(2)) for j in range(2))
            marg.append(float(h) * (1 - mm) - yf)
        return marg
    first = None
    for L100 in range(5500, 7000, 5):
        mg = kraw(mp.mpf(L100) / 100)
        if min(mg) > 0:
            first = L100 / 100
            break
    chk("T3 Krawczyk", first is not None and first < float(need), f"passes from ln n = {first} (margins there {[f'{x:.2e}' for x in kraw(mp.mpf(first))] if first else ''}); the degree test binds ({float(need):.3f})")
    R["ln_n_krawczyk"] = first
    ROWS["T3"] = R


# ---------------------------------------------------------------------------------------------------------------- T4, T5: J1, XBALL
def t4(P, lab, rl, x5, jh, jsplit, fl):
    R = {}
    lnn = P["L0"]
    eps = mp.e ** (-mp.mpf(lnn))
    kV = mp.mpf(lab["V_norm"]) * mp.mpf(lab["Vinv_norm"])
    z1 = mp.e ** (-mp.mpf("0.4") * lnn)
    dlt = mp.mpf(lab["mu_hi"]) - mp.mpf(lab["mu_lo"])
    ellF = mp.mpf(rl["ell"]["F"])
    G1 = kV * 2 * ellF * z1 ** (-1 - dlt)
    LJ = 2 * mp.mpf(rl["Gmax"]) * 10 / mp.mpf("0.01") ** 2
    xb5 = max(mp.mpf(v) for v in x5["supersolution"]["data"]["x"].values())
    xg = max(mp.mpf(v) for v in jh["x_new"].values())
    s0 = mp.mpf(jh["s0"])
    G5 = kV * LJ * eps * (xb5 / z1 + xg / s0)
    need = xg * eps / s0
    pad = mp.mpf("1e-10") if MUT == "pad" else mp.mpf(jh["pad"])
    chk("T4 H2 pad", need < pad and abs(need / mp.mpf(jh["need"]) - 1) < 1e-3, f"|W|/z needed {float(need):.4e} of pad {float(pad):.0e} (stored {jh['need']:.4e}); closes to ln n = {float(lnn + mp.log(need / mp.mpf(jh['pad']))):.2f}")
    m = re.search(r"ln n\s+" + re.escape(f"{lnn:.2f}") + r": G_L ([0-9.]+) G1 ([0-9.e+-]+) G5 ([0-9.e+-]+) d ([0-9.e+-]+) r_tot ([0-9.]+)", jsplit)
    GL, g1s, g5s, ds, rts = (float(m.group(i)) for i in range(1, 6))
    chk("T4 G1", abs(float(G1) / g1s - 1) < 2e-3, f"mine {float(G1):.4e}, stored {g1s:.4e}")
    chk("T4 G5", abs(float(G5) / g5s - 1) < 2e-3, f"mine {float(G5):.4e}, stored {g5s:.4e}")
    Gt = mp.mpf(GL) + G1 + G5
    rt = mp.e ** Gt - 1 + mp.mpf(ds) * mp.e ** Gt
    chk("T4 r_tot", abs(float(rt) - rts) < 5e-5 and rt < 1, f"mine {float(rt):.5f}, stored {rts:.5f} (G_L {GL} from lemma L, d {ds:.2e} from the slow data: stored)")
    R.update(G1=float(G1), G5=float(G5), need=float(need), r_tot=float(rt))
    cm = fl["crude_max_x"]
    chk("T5 XBALL", 20 * cm <= fl["xball"] and fl["ball_ok"], f"20 max x = {20 * cm:.4e} <= XBALL {fl['xball']:.1e} (use {20 * cm / fl['xball']:.2f})")
    R["xball_use"] = 20 * cm / fl["xball"]
    ROWS["T4"] = R


def main():
    if not ARGS:
        print(__doc__)
        return 2
    b5 = load("b5_path.json")
    P = dict(rp=b5["rp"], u=b5["path"]["ustar"], r1=b5["path"]["r1"], rmax=b5["path"]["rmax"], L0=b5["n0exp"])
    assert P["rp"] == "0.139" and abs(P["u"] - 0.01359556) < 1e-15
    P["u"] = repr(P["u"])
    P["r1"] = repr(P["r1"])
    t1(P)
    lab = load("labelchain.json")
    Gs = dict(M2=json.load(open(OPTS["M2"]))["rows"][0], Mr=json.load(open(OPTS["Mr"]))["rows"][0]) if "M2" in OPTS else None
    if Gs:
        t2(P, lab, load("b5x.json"), load("j1_h2.json"), Gs)
    b7box = json.load(open(os.path.join(HERE, "b7_box.json")))
    t3(P, load("jump_Kf.json"), load("jump_box.json"), load("ift.json"), lab, b7box)
    jsplit = open(os.path.join(ARGS[0], "j1_split.log")).read()
    t4(P, lab, load("b5_real.json"), load("b5x.json"), load("j1_h2.json"), jsplit, load("flow_Kf.json"))
    if OPTS.get("out"):
        json.dump(ROWS, open(OPTS["out"], "w"), indent=1)
    print("exit", 1 if FAILS else 0, ("[MUTATION " + MUT + ": " + ("caught" if FAILS else "NOT caught") + "]") if MUT else "")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
