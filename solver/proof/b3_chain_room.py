#!/usr/bin/env python3
"""What sets ln n0 = 102.5 of Theorem B(3) at u* = 0.00855, and the room below it (proof/B3_chain.md 5, #364). Reads records only, runs nothing.

    python3 b3_chain_room.py [--dir=.] [--target=90]       --dir: the folder of the M = 3 records (solver/proof, or OUT/run of a chain run)
ln n0 (degree test of B7) = ln C_E + ln( ||V||_+ N_l ||V^-1|| / ((1 - rho_R) m_bd) ), with
ln C_E = 1/(2u*) + (1 - mu_hi) ln u* + ln(2 ||V^-1||) + ln x_F(u*)          (b7_M3.py CE_of)
and the same split for M = 1 from chain C's records (b1_ustar_C_ift.json, b1_ustar_C_jump_Kf.json, b1_ustar_C_labelchain.json).
Prints the terms, what each one rests on, how far each would have to fall for ln n0 to reach the target, and the same numbers at M = 1.
No 80-bit longdouble.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.realpath(__file__))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
D = OPTS.get("dir", HERE)
TARGET = float(OPTS.get("target", "90"))


def ld(n, tree=False):
    return json.load(open(os.path.join(HERE if tree else D, n)))


def main():
    r = ld("b7_M3_result_Tustar.json")
    h2 = ld("j1_close_M3_h2.json")
    pth = {row["t"]: row for f in ("b7_M3_path_far.json", "j1_close_M3_path.json") for row in ld(f)["rows"]}
    path = ld("b7_M3_path_far.json")
    u = 0.00855
    mu_hi = h2["frame"]["mu_hi"]
    nVi, nV = r["nVi"], r["nV"]
    xF = r["x_F"]
    t_u = pth[0.00855]
    terms = [
        ("1/(2u*)", 1 / (2 * u), "u* = 0.00855 is 0.9993 of lemma S(3)'s edge r_p^2/sqrt2 = %.6f (r_p = %s, contraction 0.9936)" % (float(path["rp"]) ** 2 / math.sqrt(2), path["rp"])),
        ("(1 - mu_hi) ln u*", (1 - mu_hi) * math.log(u), "mu_hi = %.4f, the label frame's exponent at u*" % mu_hi),
        ("ln(2 ||V^-1||)", math.log(2 * nVi), "||V^-1|| = %.4f" % nVi),
        ("ln x_F(u*)", math.log(xF), "H2's amplitude at u*, path c = %.4f, ln of the Volterra growth E_vol = %.2f" % (t_u["c"], t_u["E_vol"])),
    ]
    lnCE = sum(t[1] for t in terms)
    assert abs(lnCE - r["lnCE"]) < 1e-6, (lnCE, r["lnCE"])
    rho = r["rho_Rk"]
    mbd = r["mbd"]
    Nl = r["Nl"]
    vplus = nV                                   # ||V||_+ is at most ||V||: the margin below is an upper bound of the term
    marg = [
        ("ln ||V||", math.log(vplus), "||V||_inf over the + rows, at most %.4f" % nV),
        ("ln N_l", math.log(Nl), "sup ||l~_nu||_1 = %.4g (1 and 3 harmonics rows %.3g, %.3g)" % (Nl, r["Nl_rows"][0], r["Nl_rows"][1])),
        ("ln ||V^-1||", math.log(nVi), "as above"),
        ("-ln(1 - rho_R)", -math.log(1 - rho), "rho_R = %.4f: row sums of V R~ V^-1 over the + rows" % rho),
        ("-ln m_bd", -math.log(mbd), "m_bd = min_i w_i mu_i / ||Y_i||_1 = %.4g: w_0 = 1e-10 (A(3)'s box), ||Y_0||_1 = %.3f, margin %.4f" % (mbd, r["Ynorm"][0], r["relmar"][0])),
    ]
    margin = sum(t[1] for t in marg)
    n0 = lnCE + margin
    print(f"{'term of ln n0':22s} {'value':>8s}   rests on")
    for name, v, why in terms:
        print(f"{name:22s} {v:8.3f}   {why}")
    print(f"{'ln C_E':22s} {lnCE:8.3f}   record: {r['lnCE']:.3f}")
    for name, v, why in marg:
        print(f"{name:22s} {v:8.3f}   {why}")
    print(f"{'B7 margin':22s} {margin:8.3f}")
    print(f"{'ln n0 (formula)':22s} {n0:8.3f}   record: degree {r['ln_n0_degree']}, Krawczyk {r['ln_n0_krawczyk']}, on a 0.05 grid; ln C7 {r['lnC7']:.2f}")
    inv, e = r["inv"], r["Esum_max"]
    lt = r["lnC7"] - (lnCE + math.log(Nl) + math.log(inv) - math.log(1 - e))
    print(f"ln C7 = ln C_E {lnCE:.3f} + ln N_l {math.log(Nl):.3f} + ln||(I+R~)^-1|| {math.log(inv):.3f} - ln(1 - ||E||) {-math.log(1 - e):.3f} + ln(|T|w max||Y_i||_1/w_i) {lt:.3f} = {r['lnC7']:.3f}")
    need = r["ln_n0_degree"] - TARGET
    print(f"\nto reach ln n0 = {TARGET:g} each term alone would have to fall by {need:.2f}:")
    print(f"  1/(2u*): u* from {u} to {1 / (2 * (1 / (2 * u) - need)):.5f} (+{100 * ((1 / (2 * (1 / (2 * u) - need))) / u - 1):.0f} %)")
    print(f"  x_F(u*): from {xF:.4g} to {xF * math.exp(-need):.4g} (a factor {math.exp(need):.3g})")
    print(f"  -ln m_bd: m_bd from {mbd:.3g} to {mbd * math.exp(need):.3g}, i.e. A(3)'s outer box from 1e-10 to {1e-10 * math.exp(need):.2g}")
    print(f"  B7 margin from {margin:.2f} to {margin - need:.2f}")
    # M = 1, chain C
    i1, j1 = ld("b1_ustar_C_ift.json", True), ld("b1_ustar_C_jump_Kf.json", True)
    u1 = j1["ustar"]
    t1 = [1 / (2 * u1), (1 - j1["mu_hi"]) * math.log(u1), math.log(2 * j1["Vinv"])]
    lx1 = j1["lnCE"] - sum(t1)
    print(f"\nM = 1, chain C (u* = {u1}, ln n0 = {i1['ln_n0']}): 1/(2u*) {t1[0]:.2f}, (1-mu_hi) ln u* {t1[1]:.2f}, ln 2||V^-1|| {t1[2]:.2f}, ln x_F {lx1:.2f}; ln C_E {j1['lnCE']:.2f}; "
          f"B7 margin {i1['ln_n0'] - j1['lnCE']:.2f}; -ln min|J_D| {-math.log(i1['minbd']):.2f}")
    e4 = ld("b1_ustar_E4_ift.json", True)
    print(f"M = 1, chain E4: ln n0 = {e4['ln_n0']}, ln C7 = {e4['lnC7']:.2f} (E7 in proof/B1_ustar.md 7: 62.5 and 41.12)")
    print(f"M = 3 against M = 1 (chain C): u* {u / u1:.2f} x; 1/(2u*) +{terms[0][1] - t1[0]:.2f}; ln x_F +{math.log(xF) - lx1:.2f}; -ln m_bd +{-math.log(mbd) + math.log(i1['minbd']):.2f}; ln N_l {math.log(Nl) - math.log(i1['lnorm']):+.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
