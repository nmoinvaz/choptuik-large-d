#!/usr/bin/env python3
"""Review of b1_ustar_M.py (#366): its three numbers per chain, repeated with other code from the same records
(proof/B1_ustar_M_review.md, part 4).

  1. the boundary maxima over the ball: ln(eps0 x_j / r_j) at n = e^{L0}, per piece of the boundary of R_out (arc: B5(1); gamma': F';
     real segment: H2) and component, and the worst
  2. the largest ratio of R_out to D: max over theta in [0, alpha] of g(theta) / (r_p^2 sin(theta + pi/4)), g = u* e^{-c theta}
  3. the crossing of gamma' and |z| = s0: z0 < s0 < r1 on the ray arg z = alpha, and the spiral stays outside |z| = s0

Arithmetic: mpmath at 50 digits (b1_ustar_M.py: python-flint balls). Ratio 2 by the concavity of f(theta) = ln sin(theta + pi/4) + c theta
(sum of a concave and a linear function), whose minimum on [0, alpha] is at an endpoint (b1_ustar_M.py: 2000 slices, so its ratio is up to 1e-3 above mine). x_j of the arc is read
from the B5(1) record `b1_ustar_X_b5x.json` (b1_ustar_M.py: the copy in `j1_h2`, and they must agree); the F' bound is read both as the ball
XBALL = 2e7 (as b1_ustar_M.py) and as 2 x the largest node x of the flow record. Shared with b1_ustar_M.py: the records, the ball radii
(0.2, 2, 0.01, 0.2) of b5_bounds.cell_eps_part, the radius Z = 0.0089 of B5(1) and kappa = 0.3, the formula s0 = Z cos kappa.

    python3 b1_ustar_M_rev_numbers.py [--chains=A,B,C,D] [--json=out.json] [--tol=0.05] [--mutate=ball|domain|arc]
Exit 0 when every number agrees with b1_ustar_M.json within --tol (ln within --tol; the ratio of the record is an upper bound from 2000 slices, 0 to 1e-3 above mine) and every condition holds, 1 otherwise.
--mutate=ball: ball radii times 1e-14 (the boundary maximum is above 1/2: the check must fail); domain: u* = 1.02 r_p^2/sqrt(2);
arc: s0 = 1.05 Z cos kappa (past B5(1)'s sector: the crossing and the sector test fail). No python-flint, no 80-bit longdouble.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
import mpmath as mp  # noqa: E402

mp.mp.dps = 50
KAPPA, Z_B5, Z0 = mp.mpf("0.3"), mp.mpf("0.0089"), mp.mpf("0.002")
ALPHA = mp.pi / 2 + KAPPA
RAD = {"P": mp.mpf("0.2"), "F": mp.mpf(2), "C": mp.mpf("0.01"), "v": mp.mpf("0.2")}
XBALL = mp.mpf("2e7")


def load(name):
    d = json.load(open(os.path.join(HERE, name)))
    return d[0] if isinstance(d, list) else d


def chain(ch, ref, fails):
    p = load(f"b1_ustar_{ch}_b5_path.json")
    h2 = load(f"b1_ustar_{ch}_j1_h2.json")
    fl = load(f"b1_ustar_{ch}_flow_Kf.json")
    b5x = load(f"b1_ustar_{ch}_b5x.json")
    u, r1, c, rp = mp.mpf(p["path"]["ustar"]), mp.mpf(p["path"]["r1"]), mp.mpf(p["path"]["c"]), mp.mpf(p["rp"])
    L0 = mp.mpf(p["n0exp"])
    s0 = Z_B5 * mp.cos(KAPPA)
    if MUT == "domain":
        u = mp.mpf("1.02") * rp ** 2 / mp.sqrt(2)
        c = mp.log(u / r1) / ALPHA
    if MUT == "arc":
        s0 = mp.mpf("1.05") * s0
    rad = {k: v * (mp.mpf("1e-14") if MUT == "ball" else 1) for k, v in RAD.items()}
    # 3. the crossing
    r1_match = abs(u * mp.exp(-c * ALPHA) - r1) / r1 < mp.mpf("1e-6")
    crossing = bool(Z0 < s0 < r1)
    spiral_outside = bool(r1 > s0)                       # g decreases in theta, so g >= g(alpha) = r1 > s0 on the spiral
    arc_in_sector = bool(s0 <= Z_B5 * mp.cos(KAPPA) * (1 + mp.mpf("1e-30")))
    cover = mp.mpf("0.14") ** 2 * mp.sin(mp.pi / 4 - KAPPA)          # lemma S's cover at r_p = 0.14 (the B5(1) run of the arc)
    # 2. R_out in D: the concave f has its minimum at an endpoint
    Rp = rp ** 2
    ratio0 = u / (Rp * mp.sin(mp.pi / 4))
    ratioA = u * mp.exp(-c * ALPHA) / (Rp * mp.sin(ALPHA + mp.pi / 4))
    mx = max(ratio0, ratioA)
    # a plain check of the concavity claim: f at 1999 interior points is above the smaller endpoint value
    f = lambda t: mp.log(Rp * mp.sin(t + mp.pi / 4)) - mp.log(u) + c * t
    fmin_end = min(f(mp.mpf(0)), f(ALPHA))
    conc_ok = all(f(ALPHA * i / 2000) >= fmin_end - mp.mpf("1e-40") for i in range(1, 2000))
    # 1. boundary maxima
    xarc = {k: max(v for kk, v in b5x["supersolution"]["data"]["x"].items() if kk[0] == k) for k in "PFCv"}
    same = all(abs(mp.mpf(xarc[k]) - mp.mpf(h2["x_b5"][k])) <= mp.mpf("1e-9") * mp.mpf(xarc[k]) for k in "PFCv")
    eps0 = mp.exp(-L0)
    pieces = {"arc (B5(1))": {k: mp.mpf(xarc[k]) for k in "PFCv"},
              "gamma' (F', ball)": {k: XBALL for k in "PFCv"},
              "gamma' (F', 2 max x)": {k: 2 * mp.mpf(fl["crude_max_x"]) for k in "PFCv"},
              "real segment (H2)": {k: mp.mpf(h2["x_new"][k]) for k in "PFCv"}}
    ln = {name: {k: float(mp.log(x[k] * eps0 / rad[k])) for k in "PFCv"} for name, x in pieces.items()}
    worst = max(max(r.values()) for name, r in ln.items() if name != "gamma' (F', 2 max x)")
    out = dict(chain=ch, L0=float(L0), u=float(u), c=float(c), r1=float(r1), s0=float(s0), max_ratio_D=float(mx),
               ratio_theta0=float(ratio0), ratio_alpha=float(ratioA), margin_r1_s0=float(r1 - s0), ln_ratio=ln, worst_ln=worst,
               conc_ok=conc_ok, x_arc_same=same)
    # conditions
    for key, ok in (("r1 = u* e^{-c alpha}", r1_match), ("z0 < s0 < r1", crossing), ("spiral outside |z| = s0", spiral_outside),
                    ("arc in B5(1)'s sector", arc_in_sector), ("R_out in D (max ratio < 1)", mx < 1), ("concavity sampled", conc_ok),
                    ("B5(1) x of b5x = copy in j1_h2", same), ("boundary maximum below 1/2 of the ball", worst < float(mp.log(mp.mpf(1) / 2))),
                    ("Z <= lemma S's cover", Z_B5 <= cover)):
        if not ok:
            fails.append(f"{ch}: {key}")
    # agreement with b1_ustar_M.json
    if ref is not None:
        r = next(x for x in ref["rows"] if x["chain"] == ch)
        d_ratio = float(r["max_ratio_D"] - mx)          # the record's is an upper bound from 2000 slices: 0 <= difference <= 1e-3
        d_ln = max(abs(ln[n][k] - r["ln_ratio"][n][k]) for n in r["ln_ratio"] for k in "PFCv")
        out.update(d_ratio_vs_record=d_ratio, d_ln_vs_record=d_ln, d_margin=abs(float(r1 - s0) - r["margin_r1_s0"]))
        if not (-1e-12 <= d_ratio <= 1e-3) or d_ln > float(OPTS.get("tol", "0.05")) or out["d_margin"] > 1e-9:
            fails.append(f"{ch}: differs from b1_ustar_M.json (ratio {d_ratio:.2e}, ln {d_ln:.3f}, margin {out['d_margin']:.1e})")
    return out


def main():
    ref = None
    if os.path.exists(os.path.join(HERE, "b1_ustar_M.json")):
        ref = load("b1_ustar_M.json")
    fails, rows = [], []
    for ch in OPTS.get("chains", "A,B,C,D").split(","):
        r = chain(ch, ref, fails)
        rows.append(r)
        print(f"{ch}: u* {r['u']:.8f} c {r['c']:.5f} r1 {r['r1']:.5f} s0 {r['s0']:.7f} | R_out/D: theta 0 {r['ratio_theta0']:.4f}, theta alpha "
              f"{r['ratio_alpha']:.4f} -> max {r['max_ratio_D']:.6f}; crossing margin r1 - s0 = {r['margin_r1_s0']:.3e} | worst boundary "
              f"maximum e^{{{r['worst_ln']:.2f}}} of the ball" +
              (f" | against the record: ratio {r['d_ratio_vs_record']:.1e}, ln {r['d_ln_vs_record']:.3f}" if "d_ln_vs_record" in r else ""))
        for name, lr in r["ln_ratio"].items():
            print("     " + f"{name:22s}" + "  ".join(f"{k}: e^{v:6.1f}" for k, v in lr.items()))
    if "json" in OPTS:
        json.dump(dict(rows=rows, fails=fails, mutate=MUT), open(OPTS["json"], "w"), indent=1)
    if fails:
        print("FAILED:", "; ".join(fails))
        return 1
    print("all checks pass")
    return 0


if __name__ == "__main__":
    sys.exit(main())
