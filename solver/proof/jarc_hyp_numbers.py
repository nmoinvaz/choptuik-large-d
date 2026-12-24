#!/usr/bin/env python3
"""The numbers behind hypothesis 3 of proof/J_arc_review.md A: N(v) < infinity near x = 1 needs the kernel's local exponent N_L of Lemma LC
(|E(x, s)| <= (|x - 1|/|s - 1|)^N_L on L, b8m_lc.kernel_lc) to exceed (n - 1)/4, the exponent of the weight m = e^{(n-1) Phi/2} ~ (2(x - 1))^{(n-1)/4}.

    python3 jarc_hyp_numbers.py --M=1 --L0=45 --box=m1:2e-6 --cert=jarc_M1_L45_m1_2e-6.json
Prints N_L/(n_0 - 1), theta_0 and Gamma^0 of the certificate record. Exit 1 unless N_L > (n_0 - 1)/4 and theta_0 < 1.
[--json=out.json] --mutate=nl divides N_L by 3 (the control: exit 1). Needs python-flint 0.9.0; no 80-bit longdouble.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
sys.argv = [sys.argv[0]]
from flint import arb                      # noqa: E402
import b8m3_lc as L3                       # noqa: E402
import b8m_lc as LC                        # noqa: E402


def main():
    M = int(OPTS.get("M", "1"))
    L0 = OPTS.get("L0", "45")
    box = OPTS.get("box", "m1:2e-6" if M == 1 else "uniq")
    at, _po, _rs, _ = L3.atoms_for(M, 4, box)
    g = LC.GeoLC(4, L0, xa="1.5", atoms=at, outer="arc", gamma0="0.3")
    k = LC.known_lc(g)
    kc = LC.kernel_lc(g, k)
    nl = kc["NL"] / (3 if OPTS.get("mutate") == "nl" else 1)
    ratio = nl / (g.n0 - 1)
    cert = json.load(open(OPTS["cert"]))
    th0 = arb(cert["theta0_perron"])
    print(f"M = {M}, ln n_0 = {L0}, box {box}: N_L = {float(nl.lower()):.4e} = {float(ratio.lower()):.4f} (n_0 - 1); eta_L = {float(kc['etaL'].upper()):.3f}, "
          f"c_1 = {float(kc['c1'].upper()):.4f}; theta_0 = {float(th0.upper()):.4e} (certificate record)")
    ok = bool(ratio > arb("0.25")) and bool(th0 < 1)
    if "json" in OPTS:
        json.dump(dict(M=M, L0=float(L0), box=box, NL_over_n0m1=float(ratio.lower()), etaL=float(kc["etaL"].upper()), c1=float(kc["c1"].upper()),
                       theta0=float(th0.upper()), ok=ok, mutate=OPTS.get("mutate")), open(OPTS["json"], "w"), indent=1)
    print("=> N_L > (n_0 - 1)/4 and theta_0 < 1" if ok else "FAILS")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
