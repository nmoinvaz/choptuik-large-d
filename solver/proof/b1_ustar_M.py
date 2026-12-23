#!/usr/bin/env python3
"""Item (M) of proof/B1_ustar.md by continuity in n and the maximum principle (#366): proof/B1_ustar_M.md.

The region R_out = {s0 <= |z| <= u* e^{-c arg z}, 0 <= arg z <= alpha}, alpha = pi/2 + kappa: bounded by the arc |z| = s0
(arg z from 0 to alpha), the outer part of gamma' (the ray arg z = alpha from s0 to r1, then the spiral |z| = u* e^{-c theta},
theta from alpha to 0) and the real segment [s0, u*]. This script reads the stored records of chains A, B, C, D, and checks
in ball arithmetic what the proof of B1_ustar_M.md uses:

  geometry  s0 = Z cos kappa (B5(1) at Z = 0.0089, rp 0.14): the arc lies in the closed sector of B5(1) (|z| <= Z cos kappa,
            0 <= arg z <= alpha) and Z <= R+ sin(pi/4 - kappa) (lemma S's cover); gamma' crosses |z| = s0 on the ray, since
            z0 < s0 < r1; R_out lies in lemma S's domain D (rho <= R+ sin(theta + pi/4), r_p of the path record): the largest
            ratio g(theta)/(R+ sin(theta + pi/4)) over theta in [0, alpha], in slices of 2000 with g decreasing and sin concave
  numbers   at n = e^{L0} (every bound below is proportional to 1/n, so smaller for larger n): the three boundary maxima
            |W_j|/m_j on the arc (B5(1): x_b5 of j1_h2), on gamma' (F': XBALL, the bootstrap ball 2x <= XBALL, and the nodes'
            maximum), on the real segment (H2: x_new of j1_h2), each divided by the radius r_j of the state polydisc on which
            the field's epsilon-part is bounded (b5_bounds.cell_eps_part: P 0.2, Phi/z 2, C 0.01, vartheta 0.2); the largest
            must be below 1/2 (the bound of the set S of the note). Per component and per harmonic: no norm is needed
  cells     (default; --nocells skips) b5_bounds.run, unchanged, over polar cells that tile R_out (the polydisc's g finite: the field is
            analytic and bounded on the ball around Y_in at every point of R_out, not only on the path)

    python3 b1_ustar_M.py [--chains=A,B,C,D] [--json=b1_ustar_M.json] [--nocells] [--mutate=ball|domain|arc]
Exit 0 when every check passes, 1 when one fails. --mutate=ball: ball radii 0.9 of the largest boundary maximum; domain: u*
1.02 R+/sqrt2 (past lemma S's edge on the real axis); arc: s0 = 1.05 Z cos kappa (past B5(1)'s sector). Each must exit 1.
Needs python-flint 0.9.0. No 80-bit longdouble. Run under nice -n 10.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
from flint import acb, arb, ctx  # noqa: E402
import la  # noqa: E402

ctx.prec = 200
KAPPA = arb("0.3")
Z_B5 = arb("0.0089")           # B5(1)'s working radius for J1's H2 (b1_ustar_*_b5x.json); s0 = Z cos kappa
Z0 = arb("0.002")              # F' starts at |z| = z0 on the ray (B5(1) with the fixed edge 0.0020936)
RP_ARC = arb("0.14")           # lemma S's r_p of the B5(1) run at Z = 0.0089
RAD = {"P": arb("0.2"), "F": arb("2"), "C": arb("0.01"), "v": arb("0.2")}   # b5_bounds.cell_eps_part: polydisc radii (Phi/z for F)
XBALL = arb("2e7")             # F': |W_j| <= 2 x m/n <= XBALL m/n (b5_path_review.py --xball default)
ALPHA = arb.pi() / 2 + KAPPA


def load(name):
    d = json.load(open(os.path.join(HERE, name)))
    return d[0] if isinstance(d, list) else d


def geometry(ch, rec, fails):
    """returns the rows of the geometry table; appends to fails"""
    u, r1, c, rp = arb(rec["u"]), arb(rec["r1"]), arb(rec["c"]), arb(rec["rp"])
    s0 = Z_B5 * la.cos(KAPPA)
    if MUT == "domain":
        u = 1.02 * rp * rp / arb(2).sqrt()
        c = la.log(u / r1) / ALPHA
    if MUT == "arc":
        s0 = arb("1.05") * s0
    Rp = rp * rp
    out = dict(chain=ch, u=float(u.mid()), r1=float(r1.mid()), c=float(c.mid()), rp=float(rp.mid()), s0=float(s0.mid()))
    # the arc in B5(1)'s sector: |z| = s0 <= Z cos kappa, 0 <= arg z <= alpha; Z <= lemma S's cover R+ sin(pi/4 - kappa)
    ok_arc = float((s0 - Z_B5 * la.cos(KAPPA)).upper()) <= 1e-40      # s0 = Z cos kappa exactly
    cover = RP_ARC * RP_ARC * la.sin(arb.pi() / 4 - KAPPA)
    ok_cov = bool(Z_B5 <= cover)
    out.update(arc_in_sector=ok_arc, Z_le_cover=ok_cov, cover=float(cover.mid()))
    # gamma' crosses |z| = s0 on the ray: z0 < s0 < r1, at arg z = alpha
    out.update(ray_crossing=bool(Z0 < s0 and s0 < r1), margin_r1_s0=float((r1 - s0).mid()))
    # r1 = u* e^{-c alpha}: the spiral starts at the end of the ray
    out["r1_match"] = bool(abs(float(((u * la.exp(-c * ALPHA) - r1) / r1).mid())) < 1e-6)
    # R_out in D: g(theta) = u* e^{-c theta} <= R+ sin(theta + pi/4), slices
    N = 2000
    worst = arb(0)
    for i in range(N):
        t1, t2 = ALPHA * i / N, ALPHA * (i + 1) / N
        g = u * la.exp(-c * t1)                                   # g decreases in theta: its largest value on the slice
        h = Rp * min(la.sin(t1 + arb.pi() / 4), la.sin(t2 + arb.pi() / 4), key=float)    # sin concave on [0, pi]
        worst = max(worst, g / h, key=float)
    out.update(max_ratio_D=float(worst.upper()), R_out_in_D=bool(worst < 1))
    out["corner_ratio"] = float((u / (Rp / arb(2).sqrt())).mid())
    for key in ("arc_in_sector", "Z_le_cover", "ray_crossing", "r1_match", "R_out_in_D"):
        if not out[key]:
            fails.append(f"{ch}: {key}")
    return out, dict(u=u, r1=r1, c=c, s0=s0, Rp=Rp)


def numbers(ch, L0, h2, flow, fails):
    """boundary maxima at n = e^{L0} against the polydisc radii: |W_j|/(m_j) / r_j"""
    eps = la.exp(-arb(L0))
    xb5 = {"P": h2["x_b5"]["P"], "F": h2["x_b5"]["F"], "C": h2["x_b5"]["C"], "v": h2["x_b5"]["v"]}
    xre = {k: h2["x_new"][k] for k in "PFCv"}
    xf = {k: XBALL for k in "PFCv"}
    pieces = {"arc (B5(1))": xb5, "gamma' (F', ball)": xf, "real segment (H2)": xre}
    rows, bmax = {}, {k: arb(0) for k in "PFCv"}
    for name, xs in pieces.items():
        r = {}
        for k in "PFCv":
            val = arb(xs[k]) * eps
            r[k] = float(la.log(val / RAD[k]).mid())          # ln of the ratio |W_j|/m_j to the radius
            bmax[k] = max(bmax[k], val, key=float)
        rows[name] = r
    rad = dict(RAD)
    if MUT == "ball":
        rad = {k: bmax[k] * arb("0.9") for k in rad}
    ratio = {k: bmax[k] / rad[k] for k in "PFCv"}
    worst = max(ratio.values(), key=float)
    ok = bool(worst < arb("0.5"))
    if not ok:
        fails.append(f"{ch}: boundary maximum {float(worst.mid()):.3g} of the radius, not below 1/2")
    nodes = float(flow["crude_max_x"])
    if not (flow["ball_ok"] and 20 * nodes <= float(XBALL.mid()) and h2["ok"]):
        fails.append(f"{ch}: F' ball (20 max x <= XBALL) or H2's bootstrap not ok in the records")
    return dict(chain=ch, L0=L0, ln_ratio=rows, worst_ln=float(la.log(worst).mid()), below_half=ok, F_nodes_max_x=nodes,
                F_ball_over_20=float((XBALL / 20).mid()), F_ball_ok=bool(flow["ball_ok"]), pad=h2["pad"], h2_ok=bool(h2["ok"]))


def cells2d(ch, g, L0, rp, fails):
    """b5_bounds.run, unchanged, over polar cells tiling R_out (96 slices in theta, 2 in rho; a cell is the box [s0, g(theta_1)] x [theta_1, theta_2], which holds its slice)"""
    sys.argv = [sys.argv[0], "--delta=1,1000,10,20", "--vtlip=1"]
    import b5_bounds as BB
    nth, nr = int(OPTS.get("nth", "96")), int(OPTS.get("nr", "2"))
    cells, rmax = [], arb(0)
    for i in range(nth):
        t1, t2 = ALPHA * i / nth, ALPHA * (i + 1) / nth
        top = g["u"] * la.exp(-g["c"] * t1)
        for j in range(nr):
            rlo = g["s0"] + (top - g["s0"]) * j / nr
            rhi = g["s0"] + (top - g["s0"]) * (j + 1) / nr
            for th in (t1, t2):
                if not bool(rhi < g["Rp"] * la.sin(th + arb.pi() / 4)):
                    print(f"{ch}: cell theta [{float(t1.mid()):.3f}, {float(t2.mid()):.3f}] rho up to {float(rhi.mid()):.6f} not in D")
                    fails.append(f"{ch}: a cell leaves D")
                    return None
            rm, rr = (rlo + rhi) / 2, (rhi - rlo) / 2
            tm, tr = (t1 + t2) / 2, (t2 - t1) / 2
            rb, tb = arb(rm.mid(), (rr + rm.rad() + rr.rad()).upper()), arb(tm.mid(), (tr + tm.rad() + tr.rad()).upper())
            cells.append((acb(rb * la.cos(tb), rb * la.sin(tb)), rlo, rhi))
            rmax = max(rmax, rhi, key=float)
    BB.make_cells = lambda Z, alpha, **kw: cells
    t0 = time.time()
    out = BB.run(kappa=0.3, Z=float(g["u"].mid()), rp=str(rp), k=12, box=("2e-6", "1e-6"), n0exp=L0, gamma=0.3, kappa1=0.6,
                 rhoW=arb("1e12"), verbose=False)
    good = bool(out.get("lemmaS_ok") and out.get("polys_ok")) and out.get("Gmax") is not None and out["Gmax"] < float("inf") \
        and "reason" not in out
    if not good:
        fails.append(f"{ch}: b5_bounds.run over R_out's cells: {out.get('reason', 'lemma S or polynomials not ok')}")
    print(f"{ch}: {len(cells)} cells tile R_out (rho <= {float(rmax.upper()):.6f}); lemma S contraction {out.get('lemmaS_lip')}; "
          f"G_max {out.get('Gmax')}, R_Phi {out.get('R_phi')}, ell {out.get('ell')}  [{time.time() - t0:.0f} s]")
    return dict(ncells=len(cells), rmax=float(rmax.upper()), ok=good, lemmaS_lip=out.get("lemmaS_lip"), Gmax=out.get("Gmax"),
                R_phi=out.get("R_phi"), R_C=out.get("R_C"), TF=out.get("TF"), ell=out.get("ell"), vt_lip=out.get("vt_lip"))


def main():
    chains = OPTS.get("chains", "A,B,C,D").split(",")
    fails, table = [], []
    for ch in chains:
        p = load(f"b1_ustar_{ch}_b5_path.json")
        flow = load(f"b1_ustar_{ch}_flow_Kf.json")
        flowb = load(f"b1_ustar_{ch}_flow_box.json")             # the same flow over the box of radius 1e-6 about the zero's centre
        if not flowb["ball_ok"] or flowb["ustar"] != flow["ustar"]:
            fails.append(f"{ch}: the box flow record is not ok or is at another u*")
        h2 = load(f"b1_ustar_{ch}_j1_h2.json")
        b5x = load(f"b1_ustar_{ch}_b5x.json")
        L0 = float(p["n0exp"])
        st = load(f"b1_ustar_{ch}_b5_start_Kf.json")           # F' starts from B5(1) at the fixed edge 0.0020936, at the chain's L0
        if float(st["n0exp"]) != L0 or st["delta_ref"] != b5x["delta_ref"] or float(st["Z"]) != 0.0020936:
            fails.append(f"{ch}: F' start record has another L0, delta_ref or edge than the B5(1) run of the arc")
        if not (L0 == float(h2["lnn"]) == float(b5x["n0exp"])):
            fails.append(f"{ch}: L0 differs between the path, H2 and B5(1) records")
        if abs(float(flow["spiral_c"]) - float(p["path"]["c"])) > 1e-9:
            fails.append(f"{ch}: the flow's spiral c is not the path's")
        if abs(float(h2["s0"]) - float((Z_B5 * la.cos(KAPPA)).mid())) > 1e-12 or not b5x["ok"] or float(b5x["Z"]) != 0.0089:
            fails.append(f"{ch}: H2's s0 is not Z cos kappa of an ok B5(1) run at Z = 0.0089")
        rec = dict(u=p["path"]["ustar"], r1=p["path"]["r1"], c=p["path"]["c"], rp=p["rp"])
        geo, g = geometry(ch, rec, fails)
        num = numbers(ch, L0, h2, flow, fails)
        num["F_box_nodes_max_x"] = float(flowb["crude_max_x"])
        row = dict(geo, **num)
        if "nocells" not in OPTS:
            row["cells"] = cells2d(ch, g, L0, p["rp"], fails)
        table.append(row)
        print(f"{ch}: u* {geo['u']:.8f} c {geo['c']:.4f} r1 {geo['r1']:.5f} s0 {geo['s0']:.7f} | arc in sector {geo['arc_in_sector']}, "
              f"ray crossing {geo['ray_crossing']} (r1 - s0 = {geo['margin_r1_s0']:.2e}), R_out in D {geo['R_out_in_D']} "
              f"(max ratio {geo['max_ratio_D']:.4f}, corner {geo['corner_ratio']:.3f}) | L0 {L0}: worst boundary maximum e^{{{num['worst_ln']:.1f}}} "
              f"of the ball, below 1/2: {num['below_half']}")
        for name, r in num["ln_ratio"].items():
            print("     " + f"{name:20s}" + "  ".join(f"{k}: e^{v:6.1f}" for k, v in r.items()))
    if OPTS.get("json"):
        json.dump(dict(rows=table, fails=fails, mutate=MUT, flint="0.9.0"), open(OPTS["json"], "w"), indent=1)
    if fails:
        print("FAILED:", "; ".join(fails))
        return 1
    print("all checks pass")
    return 0


if __name__ == "__main__":
    sys.exit(main())
