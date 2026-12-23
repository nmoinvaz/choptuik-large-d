#!/usr/bin/env python3
"""The inputs of J1_lemma.md that section 8 lists as stated and not enclosed (#366), enclosed in ball arithmetic for chains
A, B, C, D (proof/B1_ustar_M_second.md 5).

Where J1 uses them. H1 (J_lemma 2, lines 59 to 61; j1_close.py `closing`, lines 90 to 98) turns the jump of the slow part at
x1 = n^0.3, z1 = x1^2/n = n^-0.4, into a multiple of psi_Phi(x1): b_S = E Lambda^-1 C+ psi_Phi(x1), psi_P = C+^-1 (v_V + v_S -
[v_c P-]). So C+ (the outer c at z1) and its inverse enter, with the radius rho1 = (1 + x1)^2/n of the J-arc's weights
(s_V = s_c = rho1). The code takes |C|, |C^-1| <= 1.001 (j1_close.py `Cn`), the harmonic counts 2 (l1 against sup over the
odd harmonics, `Nh`) and 3 (`3*P*vc`, `3*(P + 0.1)*cP`, `3*ell`, `3*Cn*...`), and |P-|_inf <= A_HAT + 1e-6 (`P`).

What is enclosed, for every n >= e^{lnn}: the closed square |Re z|, |Im z| <= rho1(n) (it holds z1 and (1, x1]'s image
rho(x) = (1 + x)^2/n up to x1), C = C_in + W_C: C_in from lemma S's series and eta bound over its parameter box, W_C by B5(1)'s
amplitude x_C/n (a ball of that radius; the record b1_ustar_X_j1_h2.json). Then: the l1 sum of C's harmonics, the norms of the
operator X -> [C X] on the odd harmonics (sup and l1 norms) and of its inverse (2 x 2 matrix, explicit), 1/(|C0| - |C2| - |C-2|),
and sup |P_mu|. The counts are enumerated: for each product the largest number of pairs (a, b) with a + b = result.

    python3 j1_inputs.py [--chains=A,B,C,D] [--rep=FILE] [--json=j1_inputs.json] [--mutate=region|count]
Exit 0 when every stated value holds, 1 when one fails. --mutate=region: the square of radius 0.0085 (the arc, not z1's);
--mutate=count: the factor for [even x even] taken as 2. Each must exit 1. Needs python-flint 0.9.0.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
keep, sys.argv = sys.argv, [sys.argv[0]]
import b1_ustar_M_second as S  # noqa: E402  (load_rep, inner_state: lemma S's series; chain records)
sys.argv = keep
from flint import acb, arb, ctx  # noqa: E402
import la  # noqa: E402

ODD, EVEN = (-1, 1), (-2, 0, 2)
STATED_C = arb("1.001")
A_HAT = arb("2.5421480475")       # Theorem A(1)'s A; j1_close.py takes |P-| <= A_HAT + 1e-6 and J1_lemma line 60 says 2.5422
STATED = {"l1_vs_sup": 2, "even_odd": 3, "odd_odd": 3, "even_even": 3, "set_even": 3}
if MUT == "count":
    STATED["even_even"] = 2


def counts():
    """largest number of pairs (a, b) with a + b = target and the target in the result set"""
    def n_pairs(A, B, R):
        return max(sum(1 for a in A for b in B if a + b == r) for r in R)
    return {"l1_vs_sup": len(ODD), "set_even": len(EVEN), "even_odd": n_pairs(EVEN, ODD, ODD),
            "odd_odd": n_pairs(ODD, ODD, EVEN), "even_even": n_pairs(EVEN, EVEN, EVEN)}


def box(r):
    r = arb(r).upper()
    return acb(arb(0, r), arb(0, r))


def chain(ch, rep, lnn_list, fails):
    par = S.chain_params(ch)
    x_c = float(par["xb"]["C"].mid())
    out = dict(chain=ch, L0=float(par["L0"].mid()), x_C=x_c, rows=[])
    for lnn in lnn_list:
        L = arb(lnn) if lnn is not None else par["L0"]
        n = la.exp(L)
        rho1 = (1 + la.exp(arb("0.3") * L)) ** 2 / n
        if MUT == "region":
            rho1 = arb("0.0085")
        rmax = rho1 * arb(2).sqrt()
        z = box(rho1)
        P, Phi, C, Q = S.inner_state(rep, z, rmax)
        wc = box(arb(x_c) / n)
        C = {k: C[k] + wc for k in EVEN}
        absC = {k: arb(abs(C[k] - (1 if k == 0 else 0)).upper()) for k in EVEN}
        l1 = sum((arb(abs(C[k]).upper()) for k in EVEN), arb(0))
        c0, cp, cm = arb(abs(C[0]).upper()), arb(abs(C[2]).upper()), arb(abs(C[-2]).upper())
        side = max(cp, cm, key=float)
        det = C[0] * C[0] - C[2] * C[-2]
        opn = c0 + side                                              # |X -> [C X]|, sup and l1 operator norms
        inv_n = opn / arb(abs(det).lower()) if bool(abs(det).lower() > 0) else arb("inf")
        neum = 1 / (c0.lower() - cp - cm) if bool(c0.lower() > cp + cm) else arb("inf")
        pmax = max((arb(abs(P[m]).upper()) for m in ODD), key=float)
        dev = max(absC.values(), key=float)
        row = dict(lnn=float(L.mid()), rho1=float(rho1.upper()), max_C_minus_delta=float(dev.upper()), l1_C=float(l1.upper()),
                   op_C=float(opn.upper()), op_Cinv=float(inv_n.upper()), neumann=float(neum.upper()), P_sup=float(pmax.upper()),
                   holds_C=bool(l1 <= STATED_C and opn <= STATED_C and inv_n <= STATED_C and neum <= STATED_C),
                   holds_P_code=bool(pmax <= A_HAT + arb("1e-6")), holds_P_text=bool(pmax <= arb("2.5422")))
        # P over the real box of Theorem A (half-width 1e-6, not lemma S's 2e-6 complex box): A in A_HAT +- 1e-6, P - P(0) = O(z)
        from flint import acb_poly
        pdev = arb(0)
        for m in ODD:
            cs = rep["P"][m].coeffs()
            tail = acb_poly([0] + cs[1:])                                  # P - P(0): the O(z) part, box widths included
            pdev = max(pdev, arb(abs(tail(z)).upper()) + sum((arb(abs(cs[k]).upper()) * 0 for k in range(1)), arb(0)), key=float)
        pdev = pdev + max((rep["eta"][("p", m)][0] * la.pow_arb(rmax, arb(rep["eta"][("p", m)][1])) for m in ODD), key=float)
        row["P_real_box"] = float((A_HAT + arb("1e-6") + pdev).upper())
        row["P_dev_from_P0"] = float(pdev.upper())
        row["holds_P_code_real_box"] = bool(A_HAT + arb("1e-6") + pdev <= A_HAT + arb("1e-6"))
        out["rows"].append(row)
        if not row["holds_C"]:
            fails.append(f"{ch}: |C| or |C^-1| above 1.001 at ln n = {float(L.mid()):.1f} (max |C - delta| {row['max_C_minus_delta']:.3g}, "
                         f"op {row['op_C']:.6g}, inverse {row['op_Cinv']:.6g})")
        if not row["holds_P_text"]:
            fails.append(f"{ch}: |P|_inf above 2.5422 at ln n = {float(L.mid()):.1f}")
    return out


def main():
    cnt = counts()
    fails = []
    for k, v in cnt.items():
        if v > STATED[k]:
            fails.append(f"harmonic count {k}: {v} pairs, stated {STATED[k]}")
    print("harmonic counts (largest number of pairs): " + ", ".join(f"{k} = {v} (stated {STATED[k]})" for k, v in cnt.items()))
    rep = S.load_rep(OPTS.get("rep"))
    if not rep["ok"]:
        print("lemma S rerun not ok")
        return 1
    res = []
    for ch in OPTS.get("chains", "A,B,C,D").split(","):
        r = chain(ch, rep, [None, 55.0, 40.0], fails)
        res.append(r)
        for row in r["rows"]:
            print(f"{ch}: ln n {row['lnn']:.1f} rho1 {row['rho1']:.3g}: max|C - delta| {row['max_C_minus_delta']:.3g}, l1 {row['l1_C']:.12g}, "
                  f"|C| {row['op_C']:.12g}, |C^-1| {row['op_Cinv']:.12g}, Neumann {row['neumann']:.12g} -> 1.001 holds: {row['holds_C']}; "
                  f"sup|P| {row['P_sup']:.10g} (<= 2.5422: {row['holds_P_text']}; <= A_HAT + 1e-6: {row['holds_P_code']}; real box: {row['P_real_box']:.10g})")
    if OPTS.get("json"):
        json.dump(dict(counts=cnt, stated=STATED, chains=res, fails=fails, mutate=MUT), open(OPTS["json"], "w"), indent=1)
    if fails:
        print("FAILED:", "; ".join(fails))
        return 1
    print("every stated value holds")
    return 0


if __name__ == "__main__":
    sys.exit(main())
