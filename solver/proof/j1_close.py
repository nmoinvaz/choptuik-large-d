#!/usr/bin/env python3
"""Lemma J1 at M = 1 (proof/J1_lemma.md): the closing inequality (I + R~')k = 0 with every constant from a stored record.

The jump Psi = Y+ - Y- of the outer solutions on (1, x*], x*^2 = n u*. H1 (J-arc, b8m3_lcj.py --outer=arc) slaves the
slow part at x1 = n^0.3 to the fast value psi_Phi(x1); the outer secant equation on [z1, u*], z1 = n^-0.4, is the inner one
(b5_label.py's Groenwall) plus the eps-parts of B5(1) (b5_bounds.py's ell, vt_lip), the slow data at z1 and the Lipschitz
allowance for W = Y_out - Y_in. With a~(z) := (V z^Lambda)^-1 e^{1/(2z)} psi_Phi, the label is V a~(u*) and
    |a~(u*) - a~(z1)| <= r_tot |a~(z1)|,   r_tot = (e^G - 1) + d e^G,   G = sum of the integrals of g, d = slow data rate.
r_tot < 1 and a~(u*) = 0 give a~(z1) = 0 (J1_lemma.md 4). Every sum is in arb with outward rounding; the inputs are floats
that the records hold (upper bounds), so the result is certified given those records.

    python3 j1_close.py [--lnn=79.55,90,100,150,200,500] [--json=out.json] [--mutate=NAME]
        --nocap   scales ell by tau/tau_rec also below ln n = 73.89 (Schwarz's bound is linear in tau0; B5(1) itself is not certified there)
        --mutate=eps    ell_Phi x 1e6        --mutate=slow   the slow data ratios x 1e12     --mutate=linv   Linv x 1e10
        --mutate=zlow   z1 = n^-0.5 (an interface radius below B5(1)'s r_n = n^-0.4: the eps-part grows like 1/z1)
        the unmutated run exits 0 when r_tot < 1 at every ln n; a mutation must make some row fail: exit 1 when it does.
Needs python-flint 0.9.0. No 80-bit longdouble.
"""
import json
import os
import sys

from flint import arb, arb_mat

import la

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
H2_FILE = "j1_h2_M1.json"      # j1_h2.py --json: the bound for W on the gap (0.0085, u*]
FILES = dict(label="b5_labelflow_path_u0.00919681.json", b5="b5_bounds_k0.3_Z0.0092_rp0.141.json",
             b5x="b5_bounds_k0.3_Z0.0089.json", jarc="b8m3_lcj_arc_M1_L45.json")
A_HAT = 2.5421480475          # Theorem A(1)'s A: P(0) = 2F, F_{+-1} = A/2, so |P|_inf = A (the box is 1e-6 wide)
THETA_W = arb("0.01")         # the weighted contraction used for the data term (J-arc's own theta is 6.3e-4)


def load(name):
    with open(os.path.join(HERE, name)) as fh:
        return json.load(fh)


def A(x):
    return arb(repr(x)) if isinstance(x, float) else arb(x)


def consts():
    lab, b5, b5x, ja = (load(FILES[k]) for k in ("label", "b5", "b5x", "jarc"))
    b5, b5x = b5[0], b5x[0]
    c = dict(u=A(lab["ZL"]), delta=A(lab["delta"]), mu_lo=A(lab["mu_lo"]), mu_hi=A(lab["mu_hi"]), nV=A(lab["V_norm"]),
             nVi=A(lab["Vinv_norm"]), G_L=A(lab["int_g"]), eps_groen=A(lab["epsL_groenwall"]),
             **{k: A(v) for k, v in lab["coef_sup"].items()})
    c["x_b5"] = max(v for v in b5x["supersolution"]["data"]["x"].values())
    c.update(ell={k: A(v) for k, v in b5["ell"].items()}, Gmax=A(b5["Gmax"]), vt_lip=A(b5["vt_lip"]),
             n0exp=A(repr(b5["n0exp"])), gamma=A(b5["gamma"]), x_max=A(max(v for v in b5x["supersolution"]["data"]["x"].values())),
             b5x_ok=b5x["ok"], b5x_Z=b5x["Z"])
    h2 = load(H2_FILE)
    c["h2_ok"] = bool(h2["ok"]) and h2["mutate"] is None and h2["lnn"] <= 79.55
    c["x_max"] = max(c["x_max"], A(max(h2["x_new"].values())))        # B5(1) on [z1, s0], j1_h2 on the gap
    c["kV"] = c["nV"] * c["nVi"]
    C = ["V", "S", "b", "c"]
    G = arb_mat([[A(ja["Gamma"][i][j]) for j in C] for i in C])
    w = (arb_mat(4, 4, [1 if i == j else 0 for i in range(4) for j in range(4)]) - G / THETA_W).solve(
        arb_mat([[1]] * 4))
    wv = {C[i]: w[i, 0] for i in range(4)}
    Gw = G * w
    c["w"] = wv
    c["w_ok"] = all(bool(Gw[i, 0] <= THETA_W * w[i, 0]) and bool(w[i, 0] >= 1) for i in range(4))
    c["Linv"], c["jarc_theta"], c["jarc_L0"] = A(ja["Linv"]), A(ja["theta"]), ja["L0"]
    c["jarc_ok"] = bool(ja["ok"]) and ja["outer"] == "arc" and ja["lip_contraction"] and bool(c["jarc_theta"] < THETA_W)
    return c


def closing(c, lnn):
    """the pieces of r_tot at ln n = lnn (a string), as arb"""
    L = arb(lnn)
    n = la.exp(L)
    one = arb(1)
    z1 = la.exp(-arb("0.5" if MUT == "zlow" else "0.4") * L)     # the interface radius z1 = n^-0.4 (--mutate=zlow: n^-0.5)
    tau = la.exp(-arb("0.6") * L)
    rho1 = (1 + la.exp(arb("0.3") * L)) ** 2 / n
    u, dl, kV, nV, nVi = c["u"], c["delta"], c["kV"], c["nV"], c["nVi"]
    dp = c["mu_hi"] - c["mu_lo"]
    # B5's ell is for eps/|t| <= tau0 = e^{-2 gamma n0exp} and scales with tau0 (Schwarz in tau): valid for n >= e^{n0exp}
    tau_rec = la.exp(-2 * c["gamma"] * c["n0exp"])
    sc = tau / tau_rec if (bool(tau < tau_rec) or "nocap" in OPTS) else one
    ell = {k: v * sc for k, v in c["ell"].items()}
    if MUT == "eps":
        ell = {k: v * 10 ** 6 for k, v in ell.items()}
    # ---- H1: the slow data at x1 per unit |psi_Phi(x1)| (J1_lemma.md 2)
    w, Cn, Nh = c["w"], arb("1.001"), 2
    Linv = c["Linv"] * (10 ** 10 if MUT == "linv" else 1)
    lam = Nh * Linv * Cn / (1 - THETA_W)
    vV, vS, vc = w["V"] / w["S"] * rho1 * lam, lam, w["c"] / w["S"] * rho1 * lam
    vb = w["b"] / w["S"] * (rho1 / n + rho1 ** 2) * lam
    P = arb(repr(A_HAT)) + arb("1e-6")
    cP = Cn * (vV + vS + 3 * P * vc)
    cC = vc
    cTh = vb / ((1 - 1 / n) * z1) + 3 * (P + arb("0.1")) * cP
    if MUT == "slow":
        cP, cC, cTh = cP * 10 ** 12, cC * 10 ** 12, cTh * 10 ** 12
    # ---- the exponent G
    G_L = c["G_L"]
    G1 = kV * 2 * ell["F"] * la.pow_arb(z1, -1 - dl) / (1 + dl)
    G2 = 2 * kV * ell["P"] * la.pow_arb(u, 1 - dl) / (1 - dl) + 2 * (nVi * 3 * ell["C"]) * c["kP"] * la.exp(c["kC"] * u) * la.pow_arb(u, 3 - dl) / (3 - dl)
    G3 = kV * 3 * ell["v"] * 2 * c["vt_lip"] / (n + 1) * la.pow_arb(z1, -1 - dl)
    Xp = la.exp(c["kC"] * u) * 3 * Cn * 2 * c["vt_lip"] / (n + 1) * nV
    G4 = c["gC"] * Xp * la.pow_arb(u, 1 - dl) / (1 - dl)
    LJ = 2 * c["Gmax"] * 10 / arb("0.01") ** 2           # Cauchy: second derivative of g on the polydisc, smallest radius 0.01
    G5 = kV * LJ * c["x_max"] * tau                      # J_F moves by L_J|W|/z and enters a~' over z: int |W|/z^2 <= x eps/z1
    G6 = G_L / n                                          # the (1 - eps) of the C-row: eps times the inner part
    G = G_L + G1 + G2 + G3 + G4 + G5 + G6
    # ---- the slow data rate d
    z1d = la.pow_arb(z1, -dp)
    dP = 2 * u * c["gP"] * kV * cP * z1d
    cC2 = la.exp(c["kC"] * u) * (cC + c["kP"] * nVi * u * cP)
    dC = 2 * u * c["gC"] * nV * cC2 * z1d
    dTh = 3 * ell["v"] * kV * cTh * z1d * 2 / (n - 1)
    d = dP + dC + dTh
    r = la.exp(G) - 1 + d * la.exp(G)
    return dict(lnn=float(arb(lnn).mid()), z1=float(z1.upper()), G_L=float(G_L.upper()), G1=float(G1.upper()), G2=float(G2.upper()),
                G3=float(G3.upper()), G4=float(G4.upper()), G5=float(G5.upper()), G6=float(G6.upper()), G=float(G.upper()), cP=float(cP.upper()),
                cC=float(cC.upper()), cTh=float(cTh.upper()), dP=float(dP.upper()), dC=float(dC.upper()), dTh=float(dTh.upper()),
                d=float(d.upper()), r_tot=float(r.upper()), ok=bool(r < 1))


def r_tot(G, d):
    """the bound of the closing: |a~(u*) - a~(z1)| <= r_tot |a~(z1)| (shared with j1_planted.py)"""
    return (la.exp(arb(G)) - 1 + arb(d) * la.exp(arb(G))).upper()


def main():
    c = consts()
    lnns = OPTS.get("lnn", "79.55,90,100,150,200,500").split(",")
    pre = []
    if not c["w_ok"]:
        pre.append("the weights of the data term do not contract")
    if not c["jarc_ok"]:
        pre.append("the J-arc record is not an arc record with its Lipschitz contraction and theta < 0.01")
    if not (c["b5x_ok"] and abs(c["x_b5"] - 339088.7286) < 1e-3):
        pre.append("B5(1) at Z = 0.0089 is not certified or its super-solution moved")
    if not c["h2_ok"]:
        pre.append(f"{H2_FILE} is not a closed, unmutated bound of j1_h2.py at ln n <= 79.55")
    if float(c["eps_groen"].upper()) < float((la.exp(c["G_L"]) - 1).lower()) - 1e-12:
        pre.append("the record's Groenwall value is not exp(int g) - 1")
    if pre:
        print("records refused: " + "; ".join(pre))
        return 1
    print(f"H1 (J-arc, ln n >= {c['jarc_L0']}): Linv = {float(c['Linv']):.4e}, weights " +
          ", ".join(f"{k} {float(v.mid()):.4g}" for k, v in c["w"].items()) + f" (theta_w = {float(THETA_W)})")
    print(f"flow: int g (record, 0 to u* = {float(c['u'].mid())}) = {float(c['G_L'].upper()):.6f}, eps_Groenwall = "
          f"{float(c['eps_groen'].upper()):.6f}; ||V|| ||V^-1|| = {float(c['kV'].upper()):.4f}; x_max (B5(1) at Z = 0.0089, then j1_h2) = {float(c['x_max'].mid()):.5g}")
    print(f"{'ln n':>7} {'G_L':>9} {'G1 (ell_F)':>11} {'G2':>10} {'G3':>10} {'G5 (H2)':>10} {'cP':>9} {'d':>10} {'r_tot':>9}")
    rows, bad = [], 0
    for L in lnns:
        r = closing(c, L)
        rows.append(r)
        bad += not r["ok"]
        print(f"{r['lnn']:7.2f} {r['G_L']:9.6f} {r['G1']:11.3e} {r['G2']:10.2e} {r['G3']:10.2e} {r['G5']:10.2e} {r['cP']:9.2e} "
              f"{r['d']:10.2e} {r['r_tot']:9.6f}{'' if r['ok'] else '  FAILS'}")
    if "json" in OPTS:
        json.dump(dict(rows=rows, mutate=MUT, theta_w=float(THETA_W)), open(OPTS["json"], "w"), indent=1)
    if MUT:
        print(f"MUTATION {MUT}: a row must fail: {'caught' if bad else 'NOT caught'}")
        return 1 if bad else 0
    print("=> " + ("r_tot < 1 at every ln n: (I + R~') is invertible" if not bad else "FAILS at some ln n"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
