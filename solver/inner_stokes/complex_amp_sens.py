"""Sensitivity of the late-order S_1 to the tuned F_3: kappa = (|dS_1|/|S_1|) / eps for F_{+-3} -> F_{+-3} (1 + eps), eps = 1e-8
(#363). The tuning leaves a relative error rho in F_3 (complex_amp.py's `bad`), so S_1 is good to kappa*rho: the digits the
lateral tuning can deliver run out where kappa*rho reaches 1.
    python3 complex_amp_sens.py FILE R   [FILE: a circle jsonl; prints kappa at about ten of its points]
"""
import sys
import json
import numpy as np
import complex_amp as C
import complex_amp_late as L


def kappa(M, x, v, eps=1e-8):
    A = np.sqrt(complex(x))
    S0, sp0 = L.S1_late(C.Fh_make(A, v, M), M, 1.0)
    vp = {nu: (p[0] * (1 + eps), p[1] * (1 + eps)) for nu, p in v.items()}
    S1, _ = L.S1_late(C.Fh_make(A, vp, M), M, 1.0)
    return abs(S1 - S0) / abs(S0) / eps, S0, sp0


if __name__ == "__main__" and sys.argv[1] != "arcs":
    recs = [json.loads(l) for l in open(sys.argv[1])]
    R = float(sys.argv[2])
    sel = [r for r in recs if abs(abs(complex(*r["x"])) - R) < 1e-9]
    step = max(1, len(sel) // 10)
    for r in sel[::step]:
        x = complex(*r["x"])
        v = {int(k): (complex(*p[0]), complex(*p[1])) for k, p in r["v"].items()}
        k, S0, sp = kappa(3, x, v)
        print(f"R {R:g} phi {np.angle(x) % (2 * np.pi):.3f} x {x:.3f}: kappa {k:.2e}  rho {r['bad']:.1e}  kappa*rho {k * r['bad']:.1e}  |S| {abs(S0):.3e}", flush=True)


def arcs(items, out_path, every=1):
    """items: [(label, file, R)]: one CSV row per record (every `every`-th): x, rho, kappa, kappa*rho, S_1 (late order)"""
    import os
    rows = []
    for label, path, R in items:
        recs = [json.loads(l) for l in open(path)]
        for r in recs[::every]:
            x = complex(*r["x"])
            v = {int(k): (complex(*p[0]), complex(*p[1])) for k, p in r["v"].items()}
            k, S0, sp = kappa(3, x, v)
            rows.append((label, R, r["t"], x.real, x.imag, r.get("r1", 0.2), r["bad"], k, k * r["bad"], S0.real, S0.imag, sp))
            print(f"{label} t {r['t']:.4f} x {x:.3f} rho {r['bad']:.1e} kappa {k:.2e} kappa*rho {k * r['bad']:.1e} |S| {abs(S0):.3e}", flush=True)
    with open(out_path, "w") as f:
        f.write("run,R,t,x_re,x_im,r1,rho,kappa,kappa_rho,S1_re,S1_im,fit_spread\n")
        for r in rows:
            f.write(",".join(str(z) for z in r) + "\n")


if __name__ == "__main__" and sys.argv[1] == "arcs":
    d = sys.argv[2]
    items = [("R2_right_full", f"{d}/circle_M3_R2_N128.jsonl", 2), ("R5_right_full", f"{d}/circle_M3_R5_N128.jsonl", 5),
             ("R10_right", f"{d}/circle_M3_R10_N128.jsonl", 10), ("R10_left", f"{d}/circleL_M3_R10_N128.jsonl", 10),
             ("R15_right_realaxis", f"{d}/old5/c15_realaxis.jsonl", 15)]
    arcs([it for it in items if __import__("os").path.exists(it[1])], sys.argv[3], every=int(sys.argv[4]) if len(sys.argv) > 4 else 4)
