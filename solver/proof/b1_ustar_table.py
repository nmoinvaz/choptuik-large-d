#!/usr/bin/env python3
"""Step 1 of proof/B1_ustar.md (#366): which hypotheses of the chain of B_chain.md 17.6 survive a larger u*.

    python3 b1_ustar_table.py geom [--rp=0.142] [--kappa=0.3] [--ustar=0.0092,0.0095,...] [--margin=0.97]
        the path (ray arg z = pi/2 + kappa from |z| = z0 to r1, spiral |z| = u* e^{-c theta} to theta = 0, the real segment) in lemma
        S's domain D = {0 <= theta <= pi, |z| <= r_p^2 sin(theta + pi/4)} (B_chain 17.6): for each u* the smallest c with the
        spiral's ratio rho / (R+ sin(theta + pi/4)) <= margin, over a grid of r1 (double precision, then the winner in ball arithmetic)
    python3 b1_ustar_table.py consts --rp=0.142 --ustar=0.0105 --r1=0.0086 [--c=..] [--box=2e-6,1e-6] [--L0=79] [--delta=1,D,10,20]
            [--json=b5_bounds_path_...json] [--ncells=N]
        B5(1)'s constants (R_Phi, R_C, T_F, ell, G_max, vt_lip: b5_bounds.run, unchanged) over the cells of the path only (a thin
        polar box about each stretch of the ray and the spiral, each tested in D in ball arithmetic) instead of the sector. F' uses
        them at path points only (B1_ustar.md 2). The record has the fields b5_jump.py --cont reads; its "Z" is u* and "cover" the
        largest |z| of the cells, which lie in D (the check of b5_jump.py then reads "path in D", not "sector in D")
    python3 b1_ustar_table.py consts --real ...   the same over the real segment and the square at 0 (for J1: its G_max, ell, vt_lip)
    python3 b1_ustar_table.py consts --mutate=outside   one cell pushed 5 % beyond D: refused, exit 1

    python3 b1_ustar_table.py j1 --ustar=0.0100 --rp=0.142 --label=<b5_labelflow.py record at u*> --b5=<real record of consts>
            --z1file=<n0_inner.py --M=1 --ustar=U --out=...> [--lnn=L0] [--lnns=L0,90,100] [--pad=1e-12] [--split] [--b5x=<B5(1) at Z = 0.0089, this L0>]
        J1_lemma.md's H2 (j1_h2.py, the gap (s0, u*]) and r_tot (j1_close.py) run with the records at u*: the two scripts unchanged, their
        record names and lemma S's r_p patched from here (j1_h2.py needs the n0_inner.py file of its cross-check at u*)

    python3 b1_ustar_table.py b7 --lnmin=60 <the options of b7_ift.py>
        b7_ift.py's main with its scan of ln n starting at --lnmin instead of 74.00 (the scan's literal is replaced in the source read
        from b7_ift.py, which stays as it is). The rest, and the exit code, are b7_ift.py's

    python3 b1_ustar_table.py jscan --ustar=0.0100 --label=... --b5=<real record> [--h2=<j1_h2 json of the j1 command>] [--lnmin=50]
        the smallest ln n (grid 0.5) at which J1's r_tot < 1, with G5 as j1_close.py has it (x_max of the whole gap, over z1) and with G5
        split at s0 (x of B5(1) over z1 on [z1, s0], x of the gap over s0 on [s0, u*]: B1_ustar.md 3)

    python3 b1_ustar_table.py h8 --dref=1,400,10,20 4 70 --log=<b8m_scan.py log> --d0=1e7 --rA=2e-6 --rW=2e-6
        b8m_h8.py with its reference delta_ref (1, 200, 10, 20) replaced: the data delta of (H8)(ii) are what they are (B8's constants); the
        reference only decides whether the run reports ok, and B5(1) takes any delta by superposition (B1_ustar.md 2)

    python3 b1_ustar_table.py table --dir=<folder> --spec=<rows.json> [--chains=A=REPO:b1_ustar_A_,B=REPO:b1_ustar_B_] [--json=b1_ustar_table.json]
        reads the records of each row of <rows.json> ({"rows": [{"u": ..., "rp": ..., "files": {"path": ..., "real": ..., "flow": ..., "flowbox": ...,
        "label": ..., "labelflow": ..., "h2": ..., "jscan": ..., "jump": ..., "ift": ...}}]}, names relative to --dir) and prints the table of
        B1_ustar.md 1 (and writes it as json); a missing file leaves its cells empty

Exit 0 when every test passes, 1 when one fails. Needs python-flint 0.9.0. No 80-bit longdouble. Nice 10.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from flint import arb  # noqa: E402
import la  # noqa: E402
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
BALLARG = [f"--ball={OPTS['ball']}"] if "ball" in OPTS else []          # lemma S's ball (b5_bounds.py --ball), passed on wherever argv is rebuilt
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
MUT = OPTS.get("mutate")
Z0 = 0.002                                   # B5(1)'s fixed outer edge: the path starts here


def _sin(x):                                 # the geometry's float helpers go through la.py (check_la_sites.py), as balls' midpoints
    return float(la.sin(arb(x)).mid())


def _exp(x):
    return float(la.exp(arb(x)).mid())


def _log(x):
    return float(la.log(arb(x)).mid())


def max_ratio(u, r1, c, Rp, kappa, n=1500):
    a = math.pi / 2 + kappa
    m = 0.0
    for i in range(n + 1):
        rho = Z0 + (r1 - Z0) * i / n
        m = max(m, rho / (Rp * _sin(a + math.pi / 4)))
    for i in range(n + 1):
        th = a * (1 - i / n)
        m = max(m, u * _exp(-c * th) / (Rp * _sin(th + math.pi / 4)))
    return m


def best_c(u, Rp, kappa, margin):
    """the smallest c with the path's max ratio <= margin; the ray ends where the spiral starts, r1 = u* e^{-c alpha}"""
    a = math.pi / 2 + kappa
    lo, hi = 1e-6, 0.999 * _log(u / Z0) / a
    if max_ratio(u, u * _exp(-hi * a), hi, Rp, kappa) > margin:
        return None
    for _ in range(50):
        mid = (lo + hi) / 2
        r1 = u * _exp(-mid * a)
        if r1 > Z0 and max_ratio(u, r1, mid, Rp, kappa, 600) <= margin:
            hi = mid
        else:
            lo = mid
    return hi, u * _exp(-hi * a)


def cmd_geom():
    rp = float(OPTS.get("rp", "0.142"))
    kappa = float(OPTS.get("kappa", "0.3"))
    margin = float(OPTS.get("margin", "0.97"))
    Rp = rp * rp
    print(f"r_p = {rp}, R+ = {Rp:.6f}, kappa = {kappa}: ray limit R+ sin(pi/4 - kappa) = {Rp * _sin(math.pi / 4 - kappa):.6f}, "
          f"real segment limit R+/sqrt2 = {Rp / math.sqrt(2):.6f}; margin {margin}")
    rows = []
    for u in [float(x) for x in OPTS.get("ustar", "0.0092,0.0095,0.0100,0.0105,0.0110,0.0120").split(",")]:
        b = best_c(u, Rp, kappa, margin)
        if b is None:
            print(f"u* = {u}: no (c, r1) with ratio <= {margin}")
            rows.append(dict(ustar=u, ok=False))
            continue
        c, r1 = b
        print(f"u* = {u}: c = {c:.4f}, r1 = {r1:.5f}, max ratio {max_ratio(u, r1, c, Rp, kappa):.4f}, real segment ratio {u / (Rp / math.sqrt(2)):.4f}")
        rows.append(dict(ustar=u, c=c, r1=r1, ok=True))
    if OPTS.get("json"):
        json.dump(dict(rp=rp, kappa=kappa, margin=margin, rows=rows), open(OPTS["json"], "w"), indent=1)
    return 0 if all(r["ok"] for r in rows) else 1


# ---------------------------------------------------------------------------------------------------------------------
# constants over the cells of the path
# ---------------------------------------------------------------------------------------------------------------------
def path_cells(BB, u, r1, c, rp, kappa, ncell, width):
    """polar cells about the path: stretches of the ray and of the spiral, each widened by `width` (relative in rho, absolute in theta);
    every cell is tested in D in ball arithmetic (rho_max <= R+ sin(theta + pi/4) at both ends of its theta range). Returns the list
    in b5_bounds.make_cells' format (z ball, r1, r2) and the largest |z|."""
    from flint import acb, arb
    a = arb.pi() / 2 + arb(kappa)
    Rp = arb(rp) ** 2
    cells, rmax_all = [], arb(0)
    u_, r1_ = arb(u), arb(r1)
    pieces = []
    nray = max(2, int(ncell * 0.4))
    for i in range(nray):                                    # the ray, |z| from z0 to r1
        pieces.append(("ray", arb(Z0) + (r1_ - arb(Z0)) * i / nray, arb(Z0) + (r1_ - arb(Z0)) * (i + 1) / nray, a, a))
    nsp = ncell - nray
    for i in range(nsp):                                     # the spiral, theta from alpha down to 0
        t1, t2 = a * (1 - arb(i) / nsp), a * (1 - arb(i + 1) / nsp)
        pieces.append(("spiral", None, None, t1, t2))
    c_ = arb(c)
    for kind, ra, rb, t1, t2 in pieces:
        if kind == "spiral":
            ra, rb = u_ * la.exp(-c_ * t1), u_ * la.exp(-c_ * t2)      # t1 > t2: rho(t1) < rho(t2)
        lo_t, hi_t = (t2, t1) if float(t2.mid()) < float(t1.mid()) else (t1, t2)
        rlo, rhi = (ra, rb) if float(ra.mid()) < float(rb.mid()) else (rb, ra)
        rlo, rhi = rlo * (1 - arb(width)), rhi * (1 + arb(width))
        tlo, thi = lo_t - arb(width), hi_t + arb(width)
        if MUT == "outside" and kind == "spiral":
            rhi = rhi * arb("1.05")
        if float(tlo.mid()) < 0:                               # the end of the spiral: the cell stops at the real axis
            tlo = arb(0)
        if float(thi.mid()) > float(a.mid()) + 1e-12 and kind == "spiral":
            thi = a
        # D at both ends of the theta range (sin(theta + pi/4) is concave on [0, 3pi/4]): rho_max <= R+ min sin
        ok = True
        for th in (tlo, thi):
            if not float((th + arb.pi() / 4).mid()) < math.pi * 0.999:
                ok = False
                continue
            if not bool(rhi < Rp * la.sin(th + arb.pi() / 4)):
                ok = False
        if not ok:
            print(f"cell {kind} theta [{float(tlo.mid()):.4f}, {float(thi.mid()):.4f}], rho up to {float(rhi.mid()):.6f}: not inside D")
            return None, None
        rm, rr = (rlo + rhi) / 2, (rhi - rlo) / 2
        tm, tr = (tlo + thi) / 2, (thi - tlo) / 2
        rb_ = arb(rm.mid(), (rr + rm.rad() + rr.rad()).upper())
        tb_ = arb(tm.mid(), (tr + tm.rad() + tr.rad()).upper())
        z = acb(rb_ * la.cos(tb_), rb_ * la.sin(tb_))
        # enclosure of the polar box: |z| in [rlo, rhi]
        cells.append((z, rlo, rhi))
        rmax_all = max(rmax_all, rhi, key=float)
    return cells, rmax_all


def cmd_consts():
    rp = OPTS.get("rp", "0.142")
    u = float(OPTS.get("ustar", "0.0105"))
    r1 = float(OPTS.get("r1", "0.0086"))
    kappa = float(OPTS.get("kappa", "0.3"))
    a = math.pi / 2 + kappa
    c = float(OPTS["c"]) if "c" in OPTS else _log(u / r1) / a
    box = tuple(OPTS.get("box", "2e-6,1e-6").split(","))
    L0 = float(OPTS.get("L0", "79"))
    ncell = int(OPTS.get("ncells", "120"))
    width = float(OPTS.get("width", "0.004"))
    sys.argv = [sys.argv[0], f"--delta={OPTS.get('delta', '1,200,10,20')}", "--vtlip=1"] + BALLARG       # b5_bounds parses argv at import
    import b5_bounds as BB
    from flint import arb
    if "real" in OPTS:                                               # the real segment (0, u*] and the square at 0, for J1's H2 and G5
        from flint import arb as _arb
        cells = BB.make_cells(u, 0.04)                               # b5_bounds' own cells over the thin sector 0 <= arg z <= 0.04
        Rp_ = _arb(rp) ** 2
        okD = bool(_arb(u) < Rp_ * _arb(2).sqrt() / 2 * (1 - _arb("0.001")))   # rho <= R+ sin(theta + pi/4) at theta = 0, the worst end
        rmax = _arb(u)
        if not okD:
            print("the real segment leaves lemma S's domain D: refused (exit 1)")
            return 1
        c, r1 = 0.0, u
    else:
        cells, rmax = path_cells(BB, u, r1, c, rp, kappa, ncell, width)
    if cells is None:
        print("a cell of the path leaves lemma S's domain D: refused (exit 1)")
        return 1
    BB.make_cells = lambda Z, alpha, **kw: cells                  # b5_bounds.run, unchanged, over the path's cells
    zrun = float(OPTS.get("Z", u))                                 # sizes the L matrix only; no super-solution is used
    out = BB.run(kappa=kappa, Z=zrun, rp=rp, k=12, box=box, n0exp=L0, gamma=0.3, kappa1=0.6, rhoW=arb("1e12"), verbose=False)
    if out.get("ok") is False and "reason" in out:
        print("b5_bounds.run:", out["reason"])
        return 1
    cover = arb(rp) ** 2 * la.sin(arb.pi() / 4 - arb(kappa))
    out["scope"] = "real" if "real" in OPTS else "path"
    out["path"] = dict(ustar=u, r1=r1, c=c, ncells=len(cells), width=width, rmax=float(rmax.upper()))
    out["ok_path"] = bool(out["lemmaS_ok"] and out["polys_ok"])
    out["dom_ok"] = bool(out["lemmaS_ok"])                         # every cell was tested in D above
    out["cover_sector"] = float(cover.lower())
    out["cover"] = float(rmax.upper())                            # the largest |z| of a cell: the constants hold on the path only
    out["Z"] = out["cover"]                                       # b5_jump.py reads u* <= Z <= cover: the cells reach |z| = cover >= u*
    print(f"path cells: {len(cells)}, rho <= {float(rmax.upper()):.6f}; lemma S contraction {out['lemmaS_lip']:.4f} ok {out['lemmaS_ok']}")
    print(f"R_Phi {out['R_phi']:.4g}, R_C {out['R_C']:.4g}, T_F {out['TF']:.4g}, G_max {out['Gmax']:.4g}, vt_lip {out['vt_lip']:.4g}")
    print("ell " + ", ".join(f"{k} {v:.3e}" for k, v in out["ell"].items()))
    if OPTS.get("json"):
        json.dump([out], open(OPTS["json"], "w"), indent=1, default=str)
    return 0 if out["ok_path"] else 1


def cmd_j1():
    u, rp = OPTS["ustar"], OPTS.get("rp", "0.142")
    lnn = OPTS.get("lnn", "79")
    outdir = OPTS.get("outdir", os.path.join(os.path.expanduser("~"), "out366x", "j1"))
    os.makedirs(outdir, exist_ok=True)
    h2json = OPTS.get("h2json", os.path.join(outdir, f"j1_h2_u{u}.json"))
    sys.argv = [sys.argv[0], "--rp=0.141"] + BALLARG                             # j1_h2.py sets the same at import
    import j1_h2 as H2
    from flint import arb
    J1 = H2.J1
    BL = H2.BL
    BL.RP = rp                                                         # lemma S's r_p for the cells of the gap (b5_label parsed it at import)
    J1.FILES["label"] = OPTS["label"]
    J1.FILES["b5"] = OPTS["b5"]
    if "b5x" in OPTS:                                                  # B5(1) at Z = 0.0089 for this L0 (b5_bounds.py --Z=0.0089 --n0exp=L0 ...)
        J1.FILES["b5x"] = OPTS["b5x"]
    H2.OPTS.update(lnn=lnn, json=h2json, z1file=OPTS["z1file"], pad=OPTS.get("pad", "1e-12"))     # --pad: the state widening of the gap's cells (a choice)
    H2.MUT = None
    J1.MUT = None
    code = H2.main()                                                   # j1_close.consts() reads the stored j1_h2_M1.json here (h2_ok only)
    print("H2 exit", code)
    J1.H2_FILE = h2json                                                # r_tot then reads this u*'s bound
    J1.OPTS["nocap"] = "1"                                             # ell scaled by tau/tau_rec below the record's n0exp too (linear in tau0)
    c = J1.consts()
    pre = [name for name, ok in (("weights of the data term", c["w_ok"]), ("J-arc record", c["jarc_ok"]), ("B5(1) at Z = 0.0089", c["b5x_ok"]),
                                 ("j1_h2 bound", c["h2_ok"])) if not ok]
    h2 = J1.load(h2json)
    s0 = arb(repr(h2["s0"]))
    xgap = max(h2["x_new"].values())
    if MUT == "xgap":                                                  # control: the gap's amplitude x 1e30 (split G5 must then fail)
        xgap = xgap * 1e30
    if MUT == "xb5":                                                   # control: B5(1)'s amplitude over [z1, s0] x 1e12
        c["x_b5"] = c["x_b5"] * 10 ** 12
    bad = bool(pre) or code != 0
    if pre:
        print("records refused: " + ", ".join(pre))
    lnns = OPTS.get("lnns", lnn + ",90,100").split(",")
    split = "split" in OPTS
    print(f"J1 closing, G5 {'split at s0' if split else 'as written (x_max of the gap over z1)'}; x_max {float(c['x_max'].mid()):.4g}")
    for L in lnns:
        cc = dict(c)
        if split:
            cc["x_max"] = c["x_b5"] + arb(xgap) * la.exp(-arb("0.4") * arb(L)) / s0
        r = J1.closing(cc, L)
        bad = bad or not r["ok"]
        print(f"  ln n {r['lnn']:7.2f}: G_L {r['G_L']:.6f} G1 {r['G1']:.3e} G5 {r['G5']:.3e} d {r['d']:.2e} r_tot {r['r_tot']:.6f}{'' if r['ok'] else '  FAILS'}")
    print("r_tot exit", 1 if bad else 0)
    return 1 if bad else 0


def cmd_b7():
    """b7_ift.py's main() with its scan of ln n starting at --lnmin instead of 74.00: the same steps and formulas, the functions of b7_ift.py
    (ell_bound, theoremA_data, krawczyk, inv_norm, min_bd_JD) imported; with --lnmin=74 it prints b7_ift.py's n0 and C7 (B1_ustar.md 5)"""
    sys.argv = [sys.argv[0]] + [a for a in sys.argv[1:] if a != "b7" and not a.startswith("--lnmin")]
    import b7_ift as B7
    from flint import acb, ctx
    o = B7.OPTS
    ctx.prec = 192
    adj_path = o.get("adj", "b7_adjoint.json")
    adj = json.load(open(os.path.join(HERE, adj_path)))
    box = json.load(open(os.path.join(HERE, adj["box"])))
    jump = json.load(open(os.path.join(HERE, o.get("jump", "b5_jump_d0_1e6.json"))))
    lab = json.load(open(os.path.join(HERE, o.get("label", "b5_label.json"))))
    out, rp = B7.LB.run(ZL=lab["ZL"], Zf=lab["Zf"], ncell=lab["ncell"], verbose=False)
    if abs(out["epsL"] - lab.get("epsL_groenwall", lab["epsL"])) > 1e-12:
        print("lemma L rerun differs from the label record")
        return 1
    V, Vi = rp["V"], rp["Vi"]
    eb = B7.ell_bound(adj, (rp["rep"], rp["dp"], V, Vi, rp["lam"], rp["o"]), jump["ustar"])
    JD, JX, h = B7.theoremA_data()
    if B7.MUT == "JD":
        JD = JD + acb(arb("5e-11"), arb("5e-11"))
    xhat = [arb("2.5421480475"), arb("0.7769940136")]
    hr, hi = arb(box["hr"]), arb(box["hi"])
    rP = arb(min(float((hr - h).lower()), float(hi.lower())))
    if not rP > 0:
        print("the complex box does not contain a polydisc around X")
        return 1
    epsL = arb(jump["epsL"])
    epsD = arb(jump.get("epsL_deriv", jump["epsL"]))
    Vn, Vin = arb(lab["V_norm"]), arb(lab["Vinv_norm"])
    CE = arb(jump["CE"])
    CEd = arb(json.load(open(os.path.join(HERE, o["ce_deriv"])))["CE"]) if "ce_deriv" in o else CE
    rC = arb(jump["cauchy"])
    L = eb["lnorm"]
    dL = L / rP
    inm = B7.inv_norm(JX)
    mbd = B7.min_bd_JD(JD, JX, h)
    Rharm = Vn * Vin * epsL
    print(f"Lemma P: adjoint run {adj['steps']} steps; sup ||l~||_1 <= {float(L.upper()):.4e}; |D l~| <= {float(dL.upper()):.4e}")
    print(f"B5(2): C_E = e^{jump['lnCE']:.4f}, eps_L = {jump['epsL']:.4f}; harmonic ||R|| <= {float(Rharm.upper()):.4f}")
    first, rows = None, []
    step = int(o.get("step", "25"))
    lo = int(round(float(OPTS.get("lnmin", "74")) * 100))
    for L10 in range(lo, 11001, step):
        lnn = arb(L10) / 100
        En = CE * la.exp(-lnn)
        dEn = CEd * la.exp(-lnn) / rC
        Qb = L * En / (1 - epsL)
        dQ = dL * En / (1 - epsL) + L * (epsD / rC * En / (1 - epsL) ** 2 + dEn / (1 - epsL))
        Fhat = [JD.real + arb(0, Qb.upper()), JD.imag + arb(0, Qb.upper())]
        JF = [[JX[i][j] + arb(0, dQ.upper()) for j in range(2)] for i in range(2)]
        okK, margins = B7.krawczyk(xhat, Fhat, JF, h)
        okD = bool((1 - Rharm) * mbd / (L * Vin) > Vn * En)
        loc = inm * Qb if inm is not None else None
        rows.append((float(lnn), okK, okD, margins, float(Qb.upper()), float(loc.upper()) if loc is not None else None))
        if okK and okD and first is None:
            first = float(lnn)
    for r in rows[::max(1, 100 // step)]:
        print(f"   ln n = {r[0]:6.2f}: Krawczyk {r[1]} (margins {r[3][0]:.2e}, {r[3][1]:.2e}), degree {r[2]}, |Q| <= {r[4]:.2e}, |p_n - p*| <= {r[5]:.2e}")
    if first is None:
        print("no n in the scan passes" + (f"   [MUTATION {B7.MUT}]" if B7.MUT else ""))
        return 0 if B7.MUT else 1
    if not all(r[1] and r[2] for r in rows if r[0] >= first):
        print("a row beyond the first passing one fails: the monotonicity argument is contradicted")
        return 1
    C7 = float((inm * L / (1 - epsL) * CE).upper())
    print(f"=> for every n >= n0 = e^{first:.2f} (D = n + 2): exactly one p_n in X satisfies the outer selection "
          f"condition L(Psi_out) = 0, and |p_n - p*|_inf <= C7/n with C7 = {C7:.4e} = e^{la.flog(C7):.3f}" + (f"   [MUTATION {B7.MUT}]" if B7.MUT else ""))
    if "json" in o:
        json.dump(dict(ln_n0=first, C7=C7, lnC7=la.flog(C7), lnorm=float(L.upper()), dl=float(dL.upper()), invJ=float(inm), minbd=float(mbd), adj=adj_path,
                       jump=o.get("jump"), ce_deriv=o.get("ce_deriv"), lnmin=lo / 100), open(os.path.join(HERE, o["json"]), "w"), indent=1)
    return 3 if B7.MUT else 0


def cmd_table():
    d = OPTS["dir"]
    spec = json.load(open(OPTS["spec"]))

    def ld(name):
        if not name:
            return None
        p = os.path.join(HERE, name[5:]) if name.startswith("REPO:") else os.path.join(d, name)      # REPO:<file>: a stored record of solver/proof
        if not os.path.exists(p):
            return None
        x = json.load(open(p))
        return x[0] if isinstance(x, list) else x

    rows = []
    for r in spec["rows"]:
        f = r["files"]
        path, real, flow, fbox, lab, lf = (ld(f.get(k)) for k in ("path", "real", "flow", "flowbox", "label", "labelflow"))
        h2, js, jump, ift = (ld(f.get(k)) for k in ("h2", "jscan", "jump", "ift"))
        u, rp = float(r["u"]), float(r["rp"])
        Rp = rp * rp
        row = dict(u=r["u"], rp=r["rp"], note=r.get("note", ""))
        if path:
            c, r1 = path["path"]["c"], path["path"]["r1"]
            row.update(lipS=path["lemmaS_lip"], c=c, r1=r1, ratio=max_ratio(u, r1, c, Rp, 0.3, 4000), real_ratio=u / (Rp / math.sqrt(2)),
                       R_Phi=path["R_phi"], R_C=path["R_C"], T_F=path["TF"], ell_F=path["ell"]["F"], vt_lip=path["vt_lip"], G_max=path["Gmax"])
        if flow:
            row.update(sum_Kf=flow["xPhi_sum"], ball_ok=flow["ball_ok"], x_theta=flow["x_theta_spiral"], panels=flow["panels"])
        if fbox:
            row["sum_box"] = fbox["xPhi_sum"]
        if lab:
            row["eps_flow"] = lab["eps_flow"]
        if lf:
            row.update(eps_groen=lf["epsL_groenwall"], int_g=lf["int_g"])
        if h2:
            row.update(h2_ok=h2["ok"], h2_need=h2["need"], h2_pad=h2["pad"], h2_xF=h2["x_new"]["F"])
        if js:
            row.update(j1_written=js["as_written"]["ln_n"] if js["as_written"] else None, j1_split=js["split"]["ln_n"] if js["split"] else None)
        if jump:
            row["lnCE"] = jump["lnCE"]
        if ift:
            row.update(ln_n0=ift["ln_n0"], lnC7=ift["lnC7"])
        rows.append(row)
    cols = [("u", "u*"), ("rp", "r_p"), ("lipS", "S lip"), ("c", "c"), ("ratio", "max D ratio"), ("real_ratio", "real/D"), ("R_Phi", "R_Phi"),
            ("sum_Kf", "sum x_Phi"), ("eps_flow", "eps_flow"), ("eps_groen", "Groenwall"), ("h2_need", "H2 |W|/z"), ("j1_written", "J1 ln n (as written)"),
            ("j1_split", "J1 ln n (split)"), ("lnCE", "ln C_E"), ("ln_n0", "ln n0"), ("lnC7", "ln C7")]

    def fmt(v):
        if v is None:
            return ""
        if isinstance(v, float):
            return f"{v:.4g}" if (abs(v) < 1e4 and abs(v) > 1e-3) or v == 0 else f"{v:.3g}"
        return str(v)

    print("| " + " | ".join(h for _, h in cols) + " |")
    print("|" + "---|" * len(cols))
    for row in rows:
        print("| " + " | ".join(fmt(row.get(k)) for k, _ in cols) + " |")
    chains = {}
    for spec_ in OPTS.get("chains", "").split(","):                       # --chains=A=b1_ustar_A_,B=b1_ustar_B_: the records of the chains
        if not spec_:
            continue
        tag, _, pre = spec_.partition("=")
        g = lambda k, pre=pre: ld(pre + k + ".json")                      # noqa: E731
        fl, fb, lab, lf, jm, it, jc = g("flow_Kf"), g("flow_box"), g("label"), g("labelflow"), g("jump_Kf"), g("ift"), g("jscan")
        pth = g("b5_path")
        chains[tag] = dict(u=fl["ustar"], r_p=pth["rp"], c=pth["path"]["c"], r1=pth["path"]["r1"], L0=pth["n0exp"], sum_Kf=fl["xPhi_sum"], sum_box=fb["xPhi_sum"],
                           ball_ok=fl["ball_ok"], eps_flow=lab["eps_flow"], eps_groen=lf["epsL_groenwall"], lnCE=jm["lnCE"], ln_n0=it["ln_n0"],
                           lnC7=it["lnC7"], jscan=jc)
        print(f"chain {tag}: " + ", ".join(f"{k} {fmt(v)}" for k, v in chains[tag].items() if k != "jscan"))
    if OPTS.get("json"):
        json.dump(dict(rows=rows, chains=chains), open(OPTS["json"], "w"), indent=1)
    return 0


def cmd_jscan():
    u = OPTS["ustar"]
    outdir = OPTS.get("outdir", os.path.join(os.path.expanduser("~"), "out366x", "j1"))
    sys.argv = [sys.argv[0], "--rp=0.141"] + BALLARG
    import j1_h2 as H2
    J1 = H2.J1
    from flint import arb
    J1.FILES["label"] = OPTS["label"]
    J1.FILES["b5"] = OPTS["b5"]
    J1.H2_FILE = OPTS.get("h2", os.path.join(outdir, f"j1_h2_u{u}.json"))
    J1.OPTS["nocap"] = "1"                                           # ell scaled by tau/tau_rec below the record's n0exp too (linear in tau0)
    c = J1.consts()
    h2 = J1.load(J1.H2_FILE)
    s0 = arb(repr(h2["s0"]))
    xgap = max(h2["x_new"].values())
    lo = float(OPTS.get("lnmin", "50"))
    res = {}
    for name in ("as written", "split"):
        first = None
        L = lo
        while L <= 120:
            cc = dict(c)
            if name == "split":                                      # eps/z <= tau on [z1, s0], eps/s0 on the gap: x_eff tau = x_b5 tau + x_gap eps/s0
                cc["x_max"] = c["x_b5"] + arb(xgap) * la.exp(-arb("0.4") * arb(L)) / s0
            r = J1.closing(cc, str(L))
            if r["ok"] and first is None:
                first = (L, r["r_tot"], r["G5"])
            if not r["ok"]:
                first = None
            L += 0.5
        res[name] = first
        print(f"u* = {u}, G5 {name}: r_tot < 1 from ln n = {first[0] if first else None}" + (f" (r_tot {first[1]:.4f}, G5 {first[2]:.2e})" if first else ""))
    if OPTS.get("json"):
        json.dump(dict(ustar=u, lnmin=lo, **{k.replace(" ", "_"): (dict(ln_n=v[0], r_tot=v[1], G5=v[2]) if v else None) for k, v in res.items()}),
                  open(OPTS["json"], "w"), indent=1)
    return 0


def cmd_h8():
    dref = [float(v) for v in OPTS.get("dref", "1,200,10,20").split(",")]
    sys.argv = [sys.argv[0]] + [a for a in sys.argv[1:] if a != "h8" and not a.startswith("--dref")]
    import b8m_h8 as M
    from flint import arb
    for k, v in zip(("P", "Phi", "C", "th"), dref):
        M.DREF[k] = arb(v)
    return M.main()


if __name__ == "__main__":
    if CMD == "table":
        sys.exit(cmd_table())
    if CMD == "h8":
        sys.exit(cmd_h8())
    if CMD == "jscan":
        sys.exit(cmd_jscan())
    if CMD == "b7":
        sys.exit(cmd_b7())
    if CMD == "j1":
        sys.exit(cmd_j1())
    if CMD == "geom":
        sys.exit(cmd_geom())
    if CMD == "consts":
        sys.exit(cmd_consts())
    print(__doc__)
    sys.exit(2)
