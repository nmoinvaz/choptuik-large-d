#!/usr/bin/env python3
"""A lever for Theorem B(1)'s threshold at chain E4 (#366): B5(1)'s residual constant R_Phi (and R_C) of F' read per cell, not as one
supremum over the whole path.  proof/B1_ustar_E4_review.md 5.

F' (b5_path_review.py, `flow`) multiplies every panel's forcing by Gam_Phi = R_Phi + sum_ell XBALL with R_Phi the largest value over
all 120 cells of `b1_ustar_table.py consts` (E4: 218.2, reached only in the last cells next to the real axis; the cells at the start
of the path have 38 to 60).  B1_ustar.md Claim 1 uses R_Phi only as the bound |z r_Phi| <= R_Phi eps at the points z of the path,
each the supremum over a cell that contains z.  So a panel may use the largest value over the cells that meet its own polar box.
Nothing else in F' changes: the code below is `b5_path_review.cmd_flow`, textually, with the one line that sets a panel's Gam_Phi
(and Gam_C's R_C) replaced.  The unchanged line, the same code, with --local=0 must reproduce the record of the chain.

    python3 b1_ustar_E4_levers.py cells --ustar=U --r1=R1 --rp=0.139 --L0=63.7 [--ball=tight] --json=cells.json     per-cell R_Phi, R_C, T_F (1 min)
    python3 b1_ustar_E4_levers.py consts --tight=1.05 <the options of b1_ustar_table.py consts>
    python3 b1_ustar_E4_levers.py flow --cells=cells.json [--local=1|0] [--audit=1] [--mutate=cellswap|scale] <the options of b5_path_review.py flow>
        --audit=1   each panel's local R_Phi is also computed directly, `b5_bounds.run` on the panel's own enclosure (0.5 s a panel); the ratio
                    direct / assigned must stay below 1 + --audit_tol (0.25: a correct assignment gives at most 1.08, a swapped one 5.5; the panel's box is a rectangle about a curved piece of the path, a
                    little larger than the polar cells): the check that a wrong panel-to-cell assignment cannot pass (the review's flow does not
                    see it).  Not a bound: the assignment is rigorous because the cells cover the path, the audit finds a coding error
        --local=0   Gam_Phi as in cmd_flow (a control: must give the chain's x_Phi bit for bit)
        --mutate=cellswap   the cells' R_Phi reversed along the path (a panel then reads the wrong cell: only --audit sees it, 298 panels)
        --mutate=scale      every R_Phi / 1000 (the bound falls below the review's numerical flow: exit 1)
    --tight=FAC (any subcommand): lemma S's ball radius rho = 4 F/(1 - lip0) of b5_bounds._lemma_S is replaced by the smallest of the sequence
    rho <- FAC F/(1 - lip(rho)) that the code's own test F + lip rho < rho accepts (lip falls with rho, so every step is valid); the
    eta tube, and with it R_Phi near the edge of D, shrinks.  Run it from a folder of symlinks to solver/proof with a real copy of this
    file, so that the generated b5_path_review_lemmaS_rp*.json lands there and not in the repository.
Exit codes as b5_path_review.py flow (0 = every check passes).  Needs python-flint 0.9.0, no 80-bit longdouble.
"""
import inspect
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
MUT = OPTS.get("mutate")


def install_tight(fac):
    if OPTS.get("ball", "default") != "default":
        raise SystemExit("--tight=FAC replaces the default ball by source patching; it does not combine with --ball=tight (b5_bounds.py's own option): refused")
    keep = sys.argv
    sys.argv = [keep[0], f"--delta={OPTS.get('delta', '1,1000,10,20')}", "--vtlip=1"]       # b5_bounds parses argv at import, as `consts` sets it
    import b5_bounds as BB
    sys.argv = keep
    src = inspect.getsource(BB._lemma_S)
    old = ("        rho = 4 * F / (1 - lip0) if lip0 < 1 else arb(1)\n"
           "        L, comps, kw, rows = FP.lipschitz_and_forcing(sa, P, Q, C, k, rho, wts)\n"
           "        lip = LS.weighted_norm(L, wts)\n")
    new = old + ("        for _it in range(12):\n"
                 "            if not lip < 1:\n                break\n"
                 "            rho_new = arb((TIGHT_FAC * F / (1 - lip)).upper())\n"
                 "            if not rho_new < rho:\n                break\n"
                 "            rho = rho_new\n"
                 "            L, comps, kw, rows = FP.lipschitz_and_forcing(sa, P, Q, C, k, rho, wts)\n"
                 "            lip = LS.weighted_norm(L, wts)\n")
    if old not in src:
        raise SystemExit("b5_bounds._lemma_S changed: the lines to replace were not found")
    BB.__dict__["TIGHT_FAC"] = BB.arb(fac)
    exec(compile(src.replace(old, new), "b5_bounds._lemma_S(tight)", "exec"), BB.__dict__)


def cmd_consts():
    sys.argv = [sys.argv[0], "consts"] + [a for a in sys.argv[1:] if a != "consts" and not a.startswith("--tight")]
    import b1_ustar_table as T
    return T.cmd_consts()


def cmd_cells():
    argv = sys.argv[:]
    u, r1, rp, L0 = OPTS["ustar"], OPTS["r1"], OPTS.get("rp", "0.139"), float(OPTS["L0"])
    ball = OPTS.get("ball", "default")
    sys.argv = [argv[0], "consts", f"--rp={rp}", f"--ustar={u}", f"--r1={r1}", f"--L0={L0}", "--delta=1,1000,10,20"] + ([f"--ball={ball}"] if "ball" in OPTS else [])
    import b1_ustar_table as T
    import b5_bounds as BB
    from flint import arb
    uf, r1f = float(u), float(r1)
    a = math.pi / 2 + 0.3
    c = math.log(uf / r1f) / a
    width = float(OPTS.get("width", "0.002"))
    cells, rmax = T.path_cells(BB, uf, r1f, c, rp, 0.3, 120, width)
    out = []
    for i, cell in enumerate(cells):
        BB.make_cells = lambda Z, alpha, cell=cell, **kw: [cell]
        r = BB.run(kappa=0.3, Z=uf, rp=rp, k=12, box=("2e-6", "1e-6"), n0exp=L0, gamma=0.3, kappa1=0.6, rhoW=arb("1e12"), verbose=False)
        z, rlo, rhi = cell
        xs = (float(z.real.lower()), float(z.real.upper()))
        ys = (float(z.imag.lower()), float(z.imag.upper()))
        th = [math.atan2(y, x) for x in xs for y in ys]
        out.append(dict(i=i, rlo=float(rlo.lower()), rhi=float(rhi.upper()), tlo=min(th), thi=max(th), R_phi=r["R_phi"], R_C=r["R_C"], TF=r["TF"]))
    rec = dict(ustar=u, r1=r1, rp=rp, L0=L0, width=width, cells=out)
    if ball != "default":
        rec["ball"] = ball                                        # absent for the default ball, as in the stored records
    json.dump(rec, open(OPTS["json"], "w"), indent=1)
    print(f"{len(out)} cells; R_Phi from {min(c_['R_phi'] for c_ in out):.4g} to {max(c_['R_phi'] for c_ in out):.4g}")
    return 0


def cmd_flow():
    argv = sys.argv[:]
    sys.argv = [a for a in argv if not a.startswith(("--cells", "--local", "--tight")) and not a.startswith("--mutate=cellswap") and not a.startswith("--mutate=scale")]
    sys.argv = [sys.argv[0], "flow"] + [a for a in sys.argv[1:] if a != "flow" and a != CMD]
    import b5_path_review as PR
    cj = json.load(open(OPTS["cells"]))
    cells = cj["cells"]
    if MUT == "cellswap":
        rs = [c_["R_phi"] for c_ in cells]
        for c_, v in zip(cells, rs[::-1]):
            c_["R_phi"] = v
    if MUT == "scale":
        for c_ in cells:
            c_["R_phi"] /= 1000.0
            c_["R_C"] /= 1000.0
    if cj.get("ball", "default") != PR.BALL:
        print(f"the cells file was made with the lemma S ball {cj.get('ball', 'default')}, this run has {PR.BALL}: refused")
        return 1
    if cj["ustar"] != PR.U_STAR or cj["rp"] != PR.RP or abs(cj["L0"] - float(PR.OPTS.get("L0", "79"))) > 1e-12:
        print("the cells file is for another u*, r_p or L0: refused")
        return 1
    cst0 = PR.b5_constants()
    top = max(c_["R_phi"] for c_ in cells)
    if MUT is None and abs(top - float(cst0["R_Phi"].upper())) > 1e-9 * top:
        print(f"the cells' largest R_Phi {top} differs from --b5's {float(cst0['R_Phi'].upper())}: refused")
        return 1
    local = OPTS.get("local", "1") == "1"
    EPS = 1e-9
    bad, ratios = [], []
    tol = float(OPTS.get("audit_tol", "0.25"))

    def local_const(key, z, fallback):
        """the largest value of `key` over the cells whose polar box meets the polar box of the panel's enclosure z (conservative)"""
        x, y = z.real, z.imag
        xs = (float(x.lower()), float(x.upper()))
        ys = (float(y.lower()), float(y.upper()))
        rr = [math.hypot(a_, b_) for a_ in xs for b_ in ys]
        rlo = 0.0 if (xs[0] <= 0 <= xs[1] and ys[0] <= 0 <= ys[1]) else min(rr)
        rhi = max(rr)
        th = [math.atan2(b_, a_) for a_ in xs for b_ in ys]
        tlo, thi = min(th), max(th)
        vals = [c_[key] for c_ in cells if c_["rlo"] * (1 - EPS) <= rhi and rlo <= c_["rhi"] * (1 + EPS)
                and c_["tlo"] - EPS <= thi and tlo <= c_["thi"] + EPS]
        if not vals:
            raise ValueError("a panel meets no cell: the cells do not cover the path")
        val = max(vals)
        if key == "R_phi" and OPTS.get("audit") == "1":
            import b5_bounds as BB
            from flint import ctx as fctx
            keep_prec = fctx.prec
            zz = z
            BB.make_cells = lambda Z, alpha, cell=(zz, PR.arb(rlo), PR.arb(rhi)), **kw: [cell]
            direct = BB.run(kappa=0.3, Z=float(PR.U_STAR), rp=PR.RP, k=12, box=("2e-6", "1e-6"), n0exp=float(PR.OPTS["L0"]), gamma=0.3,
                            kappa1=0.6, rhoW=PR.arb("1e12"), verbose=False)["R_phi"]
            fctx.prec = keep_prec
            ratios.append((direct / val, rlo, rhi, direct, val))
        return PR.arb(val)

    if not local:
        return PR.cmd_flow()
    src = inspect.getsource(PR.cmd_flow)
    old1 = "gam = [arb(0), arb(0), upn * Gam_Phi, upn * Gam_Phi] + [upn * zz * zz * Gam_C * kc.real] * 3"
    new1 = ("RPh_k = LOCAL('R_phi', z, None)\n        Gam_Phi_k = RPh_k + cst['sum_ell'] * arb(XBALL)\n"
            "        Gam_C = Gam_C - cst['R_C'] + LOCAL('R_C', z, None)\n"
            "        gam = [arb(0), arb(0), upn * Gam_Phi_k, upn * Gam_Phi_k] + [upn * zz * zz * Gam_C * kc.real] * 3")
    if old1 not in src:
        print("b5_path_review.cmd_flow changed: the line to replace was not found")
        return 1
    src = src.replace(old1, new1)
    src = src.replace("def cmd_flow():", "def cmd_flow_local():")
    ns = PR.__dict__
    ns["LOCAL"] = lambda key, z, fb: local_const(key, z, fb)
    exec(compile(src, "b5_path_review.cmd_flow(local)", "exec"), ns)
    code = ns["cmd_flow_local"]()
    if ratios:
        worst = max(ratios)
        bad = [r for r in ratios if r[0] > 1 + tol]
        print(f"audit: {len(ratios)} panels, direct/assigned R_Phi at most {worst[0]:.4f} (rho [{worst[1]:.5f}, {worst[2]:.5f}]: {worst[3]:.1f} against {worst[4]:.1f}); "
              f"{len(bad)} above 1 + {tol}")
        if bad:
            print("AUDIT FAILED: a panel read a much smaller R_Phi than b5_bounds.run gives on its own enclosure")
            return 1
    return code


if __name__ == "__main__":
    if "tight" in OPTS:
        install_tight(OPTS["tight"])
    if CMD == "consts":
        sys.exit(cmd_consts())
    if CMD == "cells":
        sys.exit(cmd_cells())
    if CMD == "flow":
        sys.exit(cmd_flow())
    print(__doc__)
    sys.exit(2)
