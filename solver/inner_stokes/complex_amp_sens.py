"""Sensitivity of the late-order S_1 to the tuned F_3: kappa = (|dS_1|/|S_1|) / eps for F_{+-3} -> F_{+-3} (1 + eps), eps = 1e-8
(#363). The tuning leaves a relative error rho in F_3 (complex_amp.py's `bad`), so S_1 is good to kappa*rho: the digits the
lateral tuning can deliver run out where kappa*rho reaches 1.
    python3 complex_amp_sens.py DIR [EVERY]     every EVERY-th record (default 2) of the circles in DIR -> ../../data/complex_amp_arcs.csv
"""
import json
import os
import sys
import numpy as np
import complex_amp as C
import complex_amp_late as L

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "complex_amp_arcs.csv")
RUNS = (("R2_right_full", "circle_M3_R2_N128.jsonl", 2), ("R5_right_full", "circle_M3_R5_N128.jsonl", 5),
        ("R10_right", "circle_M3_R10_N64.jsonl", 10), ("R15_right", "circle_M3_R15_N64.jsonl", 15))


def kappa(M, x, v, eps=1e-8):
    A = np.sqrt(complex(x))
    S0, sp0 = L.S1_late(C.Fh_make(A, v, M), M, 1.0)
    vp = {nu: (p[0] * (1 + eps), p[1] * (1 + eps)) for nu, p in v.items()}
    S1, _ = L.S1_late(C.Fh_make(A, vp, M), M, 1.0)
    return abs(S1 - S0) / abs(S0) / eps, S0, sp0


def main():
    d, every = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2
    rows = []
    for label, name, R in RUNS:
        recs = [json.loads(l) for l in open(os.path.join(d, name))]
        for r in recs[::every]:
            x = complex(*r["x"])
            v = {int(k): (complex(*p[0]), complex(*p[1])) for k, p in r["v"].items()}
            k, S0, sp = kappa(3, x, v)
            rows.append((label, R, r["t"], x.real, x.imag, r.get("r1", C.R1), r["bad"], k, k * r["bad"], S0.real, S0.imag, sp))
            print(f"{label} t {r['t']:.4f} x {x:.3f} rho {r['bad']:.1e} kappa {k:.2e} kappa*rho {k * r['bad']:.1e} |S| {abs(S0):.3e}", flush=True)
    with open(OUT, "w") as f:
        f.write("run,R,t,x_re,x_im,r1,rho,kappa,kappa_rho,S1_re,S1_im,fit_spread\n")
        for r in rows:
            f.write(",".join(str(z) for z in r) + "\n")


if __name__ == "__main__":
    main()
