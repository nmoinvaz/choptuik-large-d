#!/usr/bin/env python3
"""Lemma J1 at M harmonics, the closing (proof/J1_close_M3.md, #364): every hypothesis H1 to H5 from records, in balls.

    python3 j1_close_M3.py counts  [--M=3]                         harmonic counts of the products of H1, by enumeration
    python3 j1_close_M3.py seg     --out=seg.json [--M=3] [--ncell=60] [--rc=1e-6] [--u=0.00855]
        Part 3: the constants of H5 on the real segment (0, u*], in balls, cell by cell (b5_bounds' cells, lemma S's tube over the
        box +-1e-9 times 5781): gF, gP, gC, kP, kC in the label frame, the eps-part coefficients ell_j, G_max, vt_lip, with the state
        widened by rc (the radius of the Schwarz estimate of the secant, `proof/J1_close_M3.md` 2)
    python3 j1_close_M3.py h2      --path=a.json,b.json --out=h2.json [--pad=5e-8,1e-12] [--lnn=82,89,100]
                                   [--box=1e-9] [--tubefac=5781] [--u=0.00855] [--Zb5=0.0020,...] [--ncell=60]      (printed at the start)
        H2: the chains of j1_h2_path_M3.py `bridge` with the group counts NO and NE where that script writes 2 and 3
    python3 j1_close_M3.py flows   --out=eps.json [--z1=5.042898757493765e-4]     lemma L's Groenwall bound on (0, z1] (eps_L, s_P, s_C)
    python3 j1_close_M3.py inputs  --out=in.json --h2=h2.json [--jarc=REC.json]     H1's data term
    python3 j1_close_M3.py close   --seg=seg.json --h2=h2.json --eps=eps.json --flows=a.json,b.json,c.json --jarc=REC.json [--mutate=NAME]
    python3 j1_close_M3.py pi      Lemma Pi's constant N = 3M + 4, planted
    python3 j1_close_M3.py start   --h8=j1_close_M3_h8.json --out=f.json     (d): the start on the arc, B5(1)(3) at the anchors, B8(3)'s delta   [--mutate=delta|xball: 1]
    python3 j1_close_M3.py region  --lnn=73 --pad=1e-10 --bridge=j1_close_M3_L73_h2.json --path=j1_close_M3_L73_path.json --peak=j1_close_M3_L73_peak.json  (M) [--mutate=ball: 1]
    python3 j1_close_M3.py scanL0 --L0=73 --dir=D --flows=... --eps=...;  scan --dirs=D1,D2,...   the smaller ln n of section 4
Needs python-flint 0.9.0 and the sibling scripts. No 80-bit longdouble.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
CMD = POS[0] if POS else "close"
MUT = OPTS.get("mutate")
M = int(OPTS.get("M", "3"))
_ARGV = sys.argv
sys.argv = [_ARGV[0], f"--M={M}"] + [f"--{k}={OPTS[k]}" for k in ("L0", "rp", "kappa", "z0", "xball") if k in OPTS]   # the sibling scripts parse argv at import
from flint import acb, arb, arb_mat, ctx           # noqa: E402
import la                                          # noqa: E402
import j1_h2_path_M3 as H                          # noqa: E402
import j1_labelflow_M3_rev as R                    # noqa: E402
sys.argv = _ARGV

BB = H.BB
ODD, EVEN = H.ODD, H.EVEN
NO, NE = len(ODD), len(EVEN)
NY = 2 * NO + NE                                    # the (P, Phi, C) system: 3M + 4 unknowns
A, fl, up, fup = H.A, H.fl, H.up, H.fup
PREC = 192
ctx.prec = PREC
U_STAR = {"3": "0.00855", "1": "0.00919681"}[str(M)]


def enum_counts():
    """largest number of pairs (a, b) with a + b = r, a and b in the factors' harmonic sets, r in the result's set"""
    def n_pairs(Aset, Bset, Rset):
        return max(sum(1 for a in Aset for b in Bset if a + b == r) for r in Rset)
    return {"l1_vs_sup": len(ODD), "set_even": len(EVEN), "even_odd": n_pairs(EVEN, ODD, ODD),
            "odd_odd": n_pairs(ODD, ODD, EVEN), "even_even": n_pairs(EVEN, EVEN, EVEN)}


def cmd_counts():
    c = enum_counts()
    print(f"M = {M}: NO = {NO}, NE = {NE}, NY = {NY}; counts " + ", ".join(f"{k} {v}" for k, v in c.items()))
    return 0


# ======================================================================================================================
# Part 3: the real segment
# ======================================================================================================================
def seg_cell(inner, t1, t2, rc, frame):
    """one real cell [t1, t2] (t1 = 0 allowed): the label-frame sups of H.real_cell_consts plus G_max and vt_lip of the same state ball"""
    import b5_label as BL
    z = acb(H.ivl(arb(t1), arb(t2)))
    q = inner.cell(z, up(arb(t2)), rc)
    o = inner.o
    out = H.real_cell_consts(inner, t1, t2, rc, frame)
    el, G = BB.cell_eps_part(o, q, inner.t0)
    out["G"] = G
    out["vt_lip"] = BB.cell_vt_lip(o, q, inner.eps0, inner.t0, A(1))
    return out


def cmd_seg():
    t00 = time.time()
    inner = H.Inner(H.RP, OPTS.get("box", "1e-9" if M == 3 else "0"), OPTS.get("tubefac", "5781" if M == 3 else "1"))
    frame = H.label_frame(inner)
    u = A(OPTS.get("u", U_STAR))
    rc = A(OPTS.get("rc", "1e-6"))
    n = int(OPTS.get("ncell", "60"))
    t_first = A(OPTS.get("first", "2e-5"))
    edges = [arb(0)] + H.cut(t_first, u, n, geometric=True)
    print(f"real segment (0, {fl(u):.6f}]: U0 u* = {fl(inner.U0 * u):.5f} <= 1 (in D): {bool(inner.U0 * u <= 1)}; {len(edges) - 1} cells, state widened by rc = {fl(rc):g}, "
          f"L0 = {H.L0}, tau0 = e^(-2 gamma L0)", flush=True)
    if not bool(inner.U0 * u <= 1):
        print("refused: u* outside D")
        return 1
    cells = []
    for i in range(len(edges) - 1):
        cells.append(dict(t1=edges[i], t2=edges[i + 1], **seg_cell(inner, edges[i], edges[i + 1], rc, frame)))
        if i % 10 == 0:
            print(f"  cell {i} [{fl(edges[i]):.3g}, {fl(edges[i + 1]):.3g}] {time.time() - t00:.0f} s", flush=True)
    sp = H.sups_from(cells, arb(0))
    sup = dict(sp)
    sup["ell"] = {k: fl(v) for k, v in sp["ell"].items()}
    for k in ("gF", "gP", "gC", "kP", "kC", "R_phi", "R_C", "TF"):
        sup[k] = fl(sp[k])
    sup["G"] = fl(max((c["G"] for c in cells), key=float))
    sup["vt_lip"] = fl(max((c["vt_lip"] for c in cells), key=float))
    out = dict(M=M, u=fl(u), rc=fl(rc), lemma_S_ok=bool(inner.rep["ok"]), U0u=fl(inner.U0 * u), L0=H.L0, gamma=H.GAMMA, ncell=len(cells), box=OPTS.get("box", "1e-9"), tubefac=OPTS.get("tubefac", "5781"),
               U0=fl(inner.U0), tau0=fl(inner.t0), eps0=fl(inner.eps0), flint=H.flint_version() if hasattr(H, "flint_version") else None,
               frame=dict(mu_lo=fl(frame["mu_lo"]), mu_hi=fl(frame["mu_hi"]), delta=fl(frame["delta"]), nV=fl(frame["nV"]), nVi=fl(frame["nVi"]),
                          gap=fl(frame["gap"]) if not hasattr(frame["gap"], "lower") else float(frame["gap"].lower())),
               sups={k: (v if isinstance(v, dict) else v) for k, v in sup.items()}, sec=round(time.time() - t00, 1))
    out["sups"] = {k: sup[k] for k in ("gF", "gP", "gC", "kP", "kC", "R_phi", "R_C", "TF", "G", "vt_lip", "ell")}
    out["cells"] = [dict(t1=fl(c["t1"]), t2=fl(c["t2"]), gF=fl(c["gF"]), gP=fl(c["gP"]), gC=fl(c["gC"]), kP=fl(c["kP"]), kC=fl(c["kC"]),
                         G=fl(c["G"]), vt_lip=fl(c["vt_lip"]), ell={k: fl(v) for k, v in c["ell"].items()}) for c in cells]
    print("sups: " + ", ".join(f"{k} {out['sups'][k]:.5g}" for k in ("gF", "gP", "gC", "kP", "kC", "G", "vt_lip")) +
          "; ell " + ", ".join(f"{k} {v:.3e}" for k, v in out["sups"]["ell"].items()) + f"  [{out['sec']} s]")
    json.dump(out, open(OPTS["out"], "w"), indent=1)
    return 0


# ======================================================================================================================
# H2: the chains of j1_h2_path_M3.py with the harmonic counts of M
# ======================================================================================================================
def bridge_M(frame, sups, t0, xs0, u, zgrid, eps):
    """j1_h2_path_M3.bridge with the counts of M: the eps-part terms of the label equation carry NO (Phi and P rows summed over the NO
    entries of a block), NE (C and theta), the integrals of s^(-2-delta), s^(-delta), s^(2-delta) over [t0, z] are bounded with t0^(-delta)
    and (z^3 - t0^3)/3. j1_h2_path_M3.bridge writes 2 and 3 (M = 1's NO and NE) and drops t0^(-delta)."""
    nV, nVi, mu_hi, mu_lo, dl = frame["nV"], frame["nVi"], frame["mu_hi"], frame["mu_lo"], frame["delta"]
    gF, gP, gC, kP, kC = (sups[k] for k in ("gF", "gP", "gC", "kP", "kC"))
    ell = sups["ell"]
    kV = nV * nVi
    t0 = arb(t0)
    ue = la.exp(kC * u)
    pw = la.pow_arb(t0, -dl)
    A0 = la.exp(1 / (2 * t0)) * nVi * la.pow_arb(t0, -mu_hi) * xs0["F"] * eps * t0
    Wth = (xs0["v"] + 2 * sups["TF"]) * eps
    out, need, prev = [], A(0), t0
    for z in zgrid:
        dz = z - t0
        Gz = (gF + gP) * dz * pw + 2 * gC * kP * ue * (la.pow_arb(z, 3 - dl) - la.pow_arb(t0, 3 - dl)) / (3 - dl)
        Gz = Gz + NO * kV * pw * (ell["F"] * (1 / t0 - 1 / z) + ell["P"] * dz) + 2 * NE * nVi * ell["C"] * kP * ue * pw * (z * z * z - t0 * t0 * t0) / 3
        SC = ue * (xs0["C"] * eps + dz * (sups["R_C"] * eps + kP * nVi * xs0["P"] * eps + NE * Wth * arb("1.001") / 2))
        Fm = nVi * sups["R_phi"] * eps + gP * nVi * xs0["P"] * eps + gC * SC
        D = dz * la.pow_arb(t0, -mu_hi - 1) * la.exp(1 / (2 * t0)) * Fm
        AW = (A0 + D) * la.exp(Gz)
        eU = la.exp(-1 / (2 * z))
        xF = nV * la.pow_arb(z, mu_lo - 1) * eU * AW / eps
        fbP = nV * la.pow_arb(z, mu_lo + 1) * eU * AW
        xP = xs0["P"] + fbP / eps
        xC = SC / eps + ue * dz * kP * nVi * fbP / eps
        xv = xs0["v"] + 2 * sups["TF"]
        xm = max((xP, xF, xC, xv), key=float)
        need = H.amaxv(need, fup(xm * eps / prev))
        out.append(dict(z=z, P=fup(xP), F=fup(xF), C=fup(xC), v=fup(xv), need=fup(need)))
        prev = z
    return out


def cmd_h2():
    if OPTS.get("orig") is None:
        H.bridge = bridge_M
    H.OPTS.update(path=OPTS["path"], pad=OPTS.get("pad", "5e-8,1e-12"), lnn=OPTS.get("lnn", "82,89,100"), json=OPTS["out"])
    H.OPTS.update({k: OPTS[k] for k in ("box", "tubefac", "u", "Zb5", "ncell") if k in OPTS})     # read by H.cmd_bridge
    make_inner = H.Inner

    def inner_of(rp, box, tubefac):
        print(f"h2: lemma S at r_p {rp}, box {box}, tubefac {tubefac}", flush=True)
        return make_inner(rp, box, tubefac)
    H.Inner = inner_of
    return H.cmd_bridge()


def patch_peak():
    """H.volterra with one added line: the peak of every x_j over all quadrature cells of a forced run (H.PEAK[0]). j1_h2_path_M3.py reports the
    values at the target only, and the bootstrap of J1_close_M3.md 1(a) needs the whole path below XBALL"""
    import inspect
    src = inspect.getsource(H.volterra)
    key = "            X = dict(P=XP, F=XF, C=XC, v=xv)\n"
    if key not in src:
        raise SystemExit("j1_h2_path_M3.volterra changed: the peak patch no longer applies")
    src = src.replace(key, key + "            if forcing:\n                PEAK[0] = max(PEAK[0], max(fl(v) for v in XP + XF + XC + xv))\n")
    H.PEAK = [0.0]
    ns = H.__dict__
    ns["PEAK"] = H.PEAK
    exec(compile(src, "<patched volterra>", "exec"), ns)


def cmd_peak():
    """the bootstrap ball of F'' on gamma': 2 x_j below XBALL on every quadrature cell, for the targets (default: those of the chains)"""
    patch_peak()
    inner = H.Inner(H.RP, OPTS.get("box", "1e-9" if M == 3 else "0"), OPTS.get("tubefac", "5781" if M == 3 else "1"))
    Z0 = H.sector_Z0()
    sd = H.b5_superdata(inner, repr(Z0), H.KAPPA, n_r=12, d_theta=0.03)
    if not sd["ok"]:
        print("B5(1) super-solution does not close")
        return 1
    rows = []
    for t in [float(v) for v in OPTS.get("targets", "0.0030,0.0033,0.0036,0.0040,0.0045,0.0048,0.0055,0.0058,0.0038,0.0052").split(",")]:
        c = H.pick_c(inner, t, H.Z0PATH, H.KAPPA)
        H.PEAK[0] = 0.0
        r = H.run_target(inner, sd, t, c, cellw=0.02, thr=H.THR, dhmax=0.005, verbose=False)
        row = dict(t=t, c=c, ok=r["ok"], x_end_max=r.get("x_max"), x_peak=H.PEAK[0], xball=fl(H.XBALL))
        ballfac = 1 if MUT == "factor1" else 2                 # the continuation ball is ballfac x; the path's x solves the recursion with equality
        row["ratio"] = 1.0 / ballfac                           # improved bound / ball: must be < 1 for the continuation to pass s*
        row["bootstrap_ok"] = bool(r["ok"] and 2 * H.PEAK[0] < fl(H.XBALL) and row["ratio"] < 1)
        if MUT == "xball":
            row["bootstrap_ok"] = bool(r["ok"] and 2 * H.PEAK[0] < 1e6)
        rows.append(row)
        print(f"target {t}: c = {c}, peak of x over the path {H.PEAK[0]:.4g} (value at the target {row['x_end_max']:.4g}); 2 x_peak = {2 * H.PEAK[0]:.3g} < XBALL = {fl(H.XBALL):g}: {row['bootstrap_ok']}", flush=True)
    json.dump(dict(M=M, rows=rows), open(OPTS["out"], "w"), indent=1)
    bad = [r for r in rows if not r["bootstrap_ok"]]
    if MUT:
        print(f"MUTATION {MUT}: a row must fail: {'caught' if bad else 'NOT caught'}")
        return 1 if bad else 0
    return 1 if bad else 0


def cmd_flows():
    """lemma L's Groenwall bound on (0, z_s] over the box with the proved tube (R.eps_L: eps_L, s_P, s_C and the sups there)"""
    rp = OPTS.get("rp", "0.110" if M == 3 else "0.141")
    S = R.lemma_S(rp, OPTS.get("box", "1e-9" if M == 3 else "0"), "centre", OPTS.get("tubefac", "5781" if M == 3 else "1"))
    if not S["ok"]:
        print("lemma S does not close")
        return 1
    G, _ = R.generator(S)
    lam, V, Vi, gap = R.eigen_frame(G)
    out = {}
    for z1s in OPTS.get("z1", "5.042898757493765e-4").split(","):
        t = time.time()
        r = R.eps_L(S, z1s, (lam, V, Vi), Lz=int(OPTS.get("Lz", "44")))
        d = {k: float(v.upper()) for k, v in r.items()}
        d["mu_lo"] = float(r["mu_lo"].lower())
        d["gap"] = float(gap.lower())
        out[z1s] = d
        print(f"z1 = {z1s}: eps_L = {d['epsL']:.6g}, int g = {d['int_g']:.6g}; s_P {d['sP']:.3e}, s_C {d['sC']:.3e}; sups gF {d['gF']:.5g}, gP {d['gP']:.5g}, "
              f"gC {d['gC']:.5g}, kP {d['kP']:.5g}, kC {d['kC']:.5g}; delta {d['delta']:.5g}, ||V|| {d['V_norm']:.4f}, ||V^-1|| {d['Vinv_norm']:.4f} [{time.time() - t:.0f} s]")
    json.dump(dict(M=M, rp=rp, tubefac=OPTS.get("tubefac", "5781"), rows=out), open(OPTS["out"], "w"), indent=1)
    return 0


# ======================================================================================================================
# H1: the data term at M
# ======================================================================================================================
def cmd_inputs():
    """|C|, |C^-1| (operators X -> [C X] on the odd harmonics, sup norm), the l1 norm of C and |P|_inf on the real points z <= rho1(n) =
    (1 + x1)^2/n, x1 = n^0.3, for the outer state Y_in + W (lemma S's series and tube over the box, W by B5(1)'s x/n at the largest anchor)"""
    inner = H.Inner(H.RP, OPTS.get("box", "1e-9" if M == 3 else "0"), OPTS.get("tubefac", "5781" if M == 3 else "1"))
    h2 = json.load(open(OPTS["h2"]))
    if M == 1:
        h2 = m1_h2_stub(h2, OPTS["xW"])
    xa = max((a for a in h2["anchors"]), key=lambda a: a["Z"])
    xW = max(xa["x"].values())
    rows = []
    for lnn in [float(v) for v in OPTS.get("lnn", "82,89,100").split(",")]:
        L = arb(repr(lnn))
        n = la.exp(L)
        rho1 = (1 + la.exp(arb("0.3") * L)) ** 2 / n
        z = acb(H.ivl(arb(0), rho1))
        wpad = arb(repr(xW)) / n
        q = inner.cell(z, up(rho1), wpad)
        C = q["C"]
        P = q["P"]
        cop = acb_mat_rows(ODD, lambda a, b: C.get(a - b, acb(0)))
        opC = rows_inf(cop)
        copi = cop_inverse(cop)
        opCinv = rows_inf(copi) if copi is not None else arb("inf")
        l1 = sum((arb(abs(C[k]).upper()) for k in EVEN), arb(0))
        pmax = max((arb(abs(P[m]).upper()) for m in ODD), key=float)
        row = dict(lnn=lnn, rho1=fl(rho1), x_W=xW, op_C=fl(opC), op_Cinv=fl(opCinv), l1_C=fl(l1), P_sup=fl(pmax),
                   holds_C=bool(opC <= arb("1.001") and opCinv <= arb("1.001") and l1 <= arb("1.001")))
        rows.append(row)
        print(f"ln n {lnn}: rho1 {row['rho1']:.3e}; |C| {row['op_C']:.12g}, |C^-1| {row['op_Cinv']:.12g}, l1 {row['l1_C']:.12g} -> 1.001 holds: {row['holds_C']}; "
              f"|P|_inf {row['P_sup']:.10g}", flush=True)
    out = dict(M=M, counts=enum_counts(), rows=rows, anchor_Z=xa["Z"])
    json.dump(out, open(OPTS["out"], "w"), indent=1)
    return 0 if all(r["holds_C"] for r in rows) else 1


def acb_mat_rows(harm, f):
    return [[f(a, b) for b in harm] for a in harm]


def rows_inf(Mx):
    """largest row sum of moduli, upper bound"""
    return arb(max(sum((arb(abs(x).upper()) for x in row), arb(0)).upper() for row in Mx))


def cop_inverse(Mx):
    from flint import acb_mat
    Am = acb_mat(Mx)
    try:
        Ai = Am.inv()
    except ZeroDivisionError:
        return None
    return [[Ai[i, j] for j in range(len(Mx))] for i in range(len(Mx))]


# ======================================================================================================================
# the closing
# ======================================================================================================================
def load(path):
    return json.load(open(path))


def pick(records, key, val, tol=1e-9):
    for r in records:
        if abs(float(r[key]) - float(val)) < tol:
            return r
    raise SystemExit(f"no record with {key} = {val}")


def slow_data(rec, lnn, u, seg, ev, flow, inp, jarc, cnt, mut):
    """d of J1_lemma 5 at M: the slow data of H1 at z1 per unit label, from the J-arc record (the weights of its Gamma, ||Lambda^-1||),
    with the enumerated harmonic counts, plus the slow components that the zero start leaves at z_s (flow record x eps record)"""
    n = la.exp(arb(repr(lnn)))
    z1 = la.exp(-arb("0.4") * arb(repr(lnn)))
    rho1 = (1 + la.exp(arb("0.3") * arb(repr(lnn)))) ** 2 / n
    C4 = ["V", "S", "b", "c"]
    th = arb(repr(jarc["theta"]))
    tw = max(arb("0.01"), 2 * th, key=float)
    Gm = arb_mat([[arb(repr(jarc["Gamma"][i][j])) for j in C4] for i in C4])
    w = (arb_mat(4, 4, [1 if i == j else 0 for i in range(4) for j in range(4)]) - Gm / tw).solve(arb_mat([[1]] * 4))
    wv = {C4[i]: w[i, 0] for i in range(4)}
    Gw = Gm * w
    w_ok = all(bool(Gw[i, 0] <= tw * w[i, 0]) and bool(w[i, 0] >= 1) for i in range(4))
    Cn = arb("1.001")
    Linv = arb(repr(jarc["Linv"]))
    lam = cnt["l1_vs_sup"] * Linv * Cn / (1 - tw)
    vV, vS, vc = wv["V"] / wv["S"] * rho1 * lam, lam, wv["c"] / wv["S"] * rho1 * lam
    vb = wv["b"] / wv["S"] * (rho1 / n + rho1 ** 2) * lam
    P = arb(repr(inp["P_sup"])) + arb("1e-6")
    cP = Cn * (vV + vS + cnt["even_odd"] * P * vc)
    cC = vc
    cTh = vb / ((1 - 1 / n) * z1) + cnt["odd_odd"] * (P + arb("0.1")) * cP
    sp, fr = seg["sups"], seg["frame"]
    dl = arb(repr(fr["mu_hi"])) - arb(repr(fr["mu_lo"]))
    kV = arb(repr(fr["nV"])) * arb(repr(fr["nVi"]))
    z1d = la.pow_arb(z1, -dl)
    gP, gC, kP, kC = (arb(repr(sp[k])) for k in ("gP", "gC", "kP", "kC"))
    nV, nVi = arb(repr(fr["nV"])), arb(repr(fr["nVi"]))
    ellv = arb(repr(ev["ellv"]))
    dP = 2 * u * gP * kV * cP * z1d
    cC2 = la.exp(kC * u) * (cC + kP * nVi * u * cP)
    dC = 2 * u * gC * nV * cC2 * z1d
    dTh = cnt["set_even"] * ellv * kV * cTh * z1d * 2 / (n - 1)
    # (slow data) x (eps-parts): the eps-part acts on the slow components, ell_P c_P |psi_Phi(z1)| / t etc.; e^((1/t - 1/z1)/2) <= 1 on t >= z1
    mu_hi_ = arb(repr(fr["mu_hi"]))
    dprod = kV * z1d / mu_hi_ * (cnt["l1_vs_sup"] * arb(repr(ev["ellP"])) * cP + cnt["set_even"] * arb(repr(ev["ellC"])) * cC2 + cnt["set_even"] * ellv * cTh)
    d1 = dP + dC + dTh + dprod
    dstart = arb(repr(flow["wP_at_z1"])) * arb(repr(ev["sP"])) + arb(repr(flow["Xi_at_z1"])) * arb(repr(ev["sC"]))
    f = {"slow": 1000, "slow6": 10 ** 6}.get(mut, 1)
    return dict(d=(d1 + dstart) * f, d_H1=d1 * f, d_start=dstart * f, d_prod=dprod * f, cP=cP, w_ok=w_ok, theta_w=tw, lam=lam)


def closing(c, u_s, lnn, mut=None):
    """r_tot and rho of J1_flow_M3.md 1 at u* = u_s and ln n = lnn, from the records in c (dict of loaded records); every sum in arb"""
    u = arb(repr(u_s))
    L = arb(repr(lnn))
    n = la.exp(L)
    z1 = la.exp(-arb("0.4") * L)
    tau = la.exp(-arb("0.6") * L)
    seg = pick(c["seg"], "u", u_s)
    flow = pick(c["flows"], "ustar", u_s)
    ev = c["eps"]
    fr, sp = seg["frame"], seg["sups"]
    NOc, NEc = c["NO"], c["NE"]
    if lnn < seg["L0"] - 1e-9:
        raise SystemExit(f"the eps-part constants are those of L0 = {seg['L0']}: ln n = {lnn} is below")
    sc = la.exp(-arb("0.6") * (L - arb(repr(seg["L0"]))))              # Schwarz in tau: the ell scale with tau0
    ell = {k: arb(repr(v)) * sc for k, v in sp["ell"].items()}
    if mut == "eps":
        ell["F"] = ell["F"] * 100
    dl = arb(repr(fr["delta"]))
    nV, nVi = arb(repr(fr["nV"])), arb(repr(fr["nVi"]))
    kV = nV * nVi
    gF, gP, gC, kP, kC = (arb(repr(sp[k])) for k in ("gF", "gP", "gC", "kP", "kC"))
    ue = la.exp(kC * u)
    vt = arb(repr(sp["vt_lip"]))
    mu_lo = arb(repr(fr["mu_lo"]))
    rc = arb(repr(seg["rc"]))
    G_L = (gF + gP) * (la.pow_arb(u, 1 - dl) - la.pow_arb(z1, 1 - dl)) / (1 - dl) + \
        2 * gC * kP * ue * (la.pow_arb(u, 3 - dl) - la.pow_arb(z1, 3 - dl)) / (3 - dl)
    G1 = kV * NOc * ell["F"] * la.pow_arb(z1, -1 - dl) / (1 + dl)
    G2 = NOc * kV * ell["P"] * la.pow_arb(u, 1 - dl) / (1 - dl) + 2 * NEc * nVi * ell["C"] * kP * ue * la.pow_arb(u, 3 - dl) / (3 - dl)
    G3 = kV * NEc * ell["v"] * 2 * vt / (n + 1) * la.pow_arb(z1, -1 - dl)
    Xp = ue * NEc * arb("1.001") * 2 * vt / (n + 1) * nV
    G4 = gC * Xp * la.pow_arb(u, 1 - dl) / (1 - dl)
    ch = c["chain"][(round(lnn, 6), c["pad"])]
    pad = arb(repr(c["pad"]))
    xbar = arb(repr(max(ch["anchor_x"].values())))
    pad_hat = max(pad * (10 ** 6 if mut == "pad" else 1), xbar * tau, key=float)
    ratio = pad_hat / rc
    schwarz_ok = bool(ratio <= arb("0.5"))
    G5 = 2 * ratio * G_L
    G6 = G_L / n
    Gi = [G1, G2, G3, G4, G5, G6]
    G = G_L + sum(Gi, arb(0))
    # the flow of the label from z_s = 5.04e-4 and lemma L's Groenwall bound on (0, z_s]
    e = arb(repr(ev["epsL"]))
    Rf = arb(repr(flow["norm_R"]))
    Rt = Rf + e * (1 + Rf)
    inv = arb(repr(flow["norm_IR_inv"])) / (1 - e) if bool(e < 1) else arb("inf")
    s_start = arb(repr(flow["wP_at_z1"])) * arb(repr(ev["sP"])) + arb(repr(flow["Xi_at_z1"])) * arb(repr(ev["sC"]))
    Sig = max(arb(repr(flow["Sigma"])), (1 + e) * arb(repr(flow["H1_norm"])) + s_start, key=float)
    Xi = arb(repr(flow["sup_Xi"]))
    # the C row through Xi: the secant change (Schwarz), the eps of the (1 - eps), the theta slaving
    Bu = la.pow_arb(u, mu_lo + 2) / (mu_lo + 2) + 2 * kC * ue * la.pow_arb(u, mu_lo + 4) / (mu_lo + 4)
    IC = Xi * kP * (2 * ratio + 1 / n) * Bu + Xi * NEc * arb("1.001") * 2 * vt / (n + 1) * nV * la.pow_arb(u, mu_lo + 1) / (mu_lo + 1)
    I = Sig * sum(Gi, arb(0)) + IC
    sd = slow_data(c, lnn, u, seg, dict(ellv=ell["v"], ellP=ell["P"], ellC=ell["C"], sP=ev["sP"], sC=ev["sC"]), flow, c["inputs"][round(lnn, 6)], c["jarc"], c["cnt"], mut)
    d = sd["d"]
    eG = la.exp(G)
    pert = Sig * d + (1 + d) * eG * I
    rho = inv * pert
    r_tot = Rt + pert
    groen = eG - 1 + d * eG
    if mut == "groen":
        r_tot, rho = groen, groen
    ok = bool(rho < 1) and schwarz_ok and sd["w_ok"] and bool(inv < arb("inf"))
    return dict(u=u_s, lnn=lnn, pad=c["pad"], G_L=fl(G_L), G=[fl(g) for g in Gi], Gsum=fl(G), I=fl(I), IC=fl(IC), d=fl(d), d_H1=fl(sd["d_H1"]), d_start=fl(sd["d_start"]), d_prod=fl(sd["d_prod"]),
                Rt=fl(Rt), inv=fl(inv), Sigma=fl(Sig), pert=fl(pert), r_tot=fl(r_tot), rho=fl(rho), groenwall=fl(groen), pad_ratio=fl(ratio), schwarz_ok=schwarz_ok,
                w_ok=sd["w_ok"], ok=ok)


def cmd_close():
    c = dict(NO=NO, NE=NE, cnt=enum_counts())
    c["seg"] = [load(p) for p in OPTS["seg"].split(",")]
    c["flows"] = [load(p) for p in OPTS["flows"].split(",")]
    c["eps"] = list(load(OPTS["eps"])["rows"].values())[0]
    c["eps"] = dict(epsL=c["eps"]["epsL"], sP=c["eps"]["sP"], sC=c["eps"]["sC"])
    c["jarc"] = load(OPTS["jarc"])
    inp = load(OPTS["inputs"])
    c["inputs"] = {round(r["lnn"], 6): r for r in inp["rows"]}
    peak = {}
    if M == 1:
        h2 = m1_h2_stub(load(OPTS["h2"]), OPTS["xW"])
    else:
        h2 = load(OPTS["h2"])
        for p_ in OPTS.get("path", "").split(","):
            if p_:
                st = load(p_)["start"]
                z0, kap = 0.002, 0.3
                if not (st["in_D"] and st["Z0"] >= float((A(repr(z0)) / la.cos(A(repr(kap)))).lower())):
                    print(f"{p_}: B5(1)'s start sector is not in D or its radius is below z0 / cos(kappa)")
                    return 1
    for p in OPTS.get("peak", "").split(","):
        if p:
            for r in load(p)["rows"]:
                peak[round(r["t"], 6)] = r
    rows, bad = [], 0
    pad = float(OPTS.get("pad", "1e-12"))
    c["pad"] = pad
    anchors = {a["Z"]: a for a in h2["anchors"]}
    c["chain"] = {}
    h2rows = {}
    for r in h2["rows"]:
        if abs(r["pad"] - pad) < 1e-30:
            h2rows[round(r["lnn"], 6)] = r
            if r["closes"]:
                anch = anchors[r["anchor"]]
                c["chain"][(round(r["lnn"], 6), pad)] = dict(anchor_x=anch["x"], targets=r["targets"], stages=r["stages"])
    ustars = [float(v) for v in OPTS.get("ustar", "0.0045,0.0072,0.00855").split(",")]
    lnns = [float(v) for v in OPTS.get("lnn", "82,89,100").split(",")]
    print(f"M = {M}, pad {pad:g}; records: seg {len(c['seg'])}, flows {len(c['flows'])}, J-arc L0 = {c['jarc']['L0']} (theta {c['jarc']['theta']:.4g}, Linv {c['jarc']['Linv']:.3e})")
    print(f"{'u*':>8} {'ln n':>6} {'G_L':>8} {'G1':>9} {'G5':>9} {'d':>9} {'||R~||':>7} {'inv':>7} {'Sigma':>6} {'I':>9} {'r_tot':>9} {'rho':>9} {'Groenwall':>9}  H1 H2 H3 H4 H5")
    for u_s in ustars:
        for lnn in lnns:
            key = (round(lnn, 6), pad)
            hyp = dict(H1=bool(c["jarc"]["ok"] and c["jarc"]["lip_contraction"] and c["inputs"][round(lnn, 6)]["holds_C"] and c["jarc"]["L0"] <= lnn + 1e-9))
            ch = c["chain"].get(key)
            bootstrap = False
            if ch:
                tg = ch["targets"]
                bootstrap = all(round(t, 6) in peak and peak[round(t, 6)]["bootstrap_ok"] for t in tg) and all(st["need_over_pad"] < 1 for st in ch["stages"])
            hyp["H2"] = bool(ch) and bootstrap
            seg = pick(c["seg"], "u", u_s)
            hyp["H3"] = bool(seg["lemma_S_ok"] and seg["U0u"] <= 1)
            if not ch:
                print(f"{u_s:8.5f} {lnn:6.1f}  H2: the chain does not close at pad {pad:g}")
                bad += 1
                rows.append(dict(u=u_s, lnn=lnn, ok=False, hyp=hyp))
                continue
            r = closing(c, u_s, lnn, MUT)
            hyp["H4"] = bool(r["rho"] < 1)
            hyp["H5"] = bool(r["schwarz_ok"] and r["w_ok"])
            r["hyp"] = hyp
            r["chain_targets"] = ch["targets"]
            r["ok"] = all(hyp.values()) and r["ok"]
            bad += not r["ok"]
            rows.append(r)
            print(f"{u_s:8.5f} {lnn:6.1f} {r['G_L']:8.4f} {r['G'][0]:9.2e} {r['G'][4]:9.2e} {r['d']:9.2e} {r['Rt']:7.4f} {r['inv']:7.4f} {r['Sigma']:6.3f} {r['I']:9.2e} "
                  f"{r['r_tot']:9.6f} {r['rho']:9.3e} {r['groenwall']:9.4f}  " + " ".join("ok" if hyp[k] else "NO" for k in ("H1", "H2", "H3", "H4", "H5")))
    good = {}
    for u_s in ustars:
        okl = [r["lnn"] for r in rows if r["u"] == u_s and r["ok"]]
        good[u_s] = min(okl) if okl else None
    print("smallest ln n of the rows at which every hypothesis holds (rows run: " + ", ".join(f"{v:g}" for v in lnns) + "): " + ", ".join(f"u* {k}: {v}" for k, v in good.items()))
    if "out" in OPTS:
        json.dump(dict(M=M, pad=pad, mutate=MUT, rows=rows, smallest=good), open(OPTS["out"], "w"), indent=1)
    if MUT:
        print(f"MUTATION {MUT}: a row must fail: {'caught (exit 1)' if bad else 'NOT caught'}")
        return 1 if bad else 0
    print("=> " + ("every hypothesis holds in every row" if not bad else "a row FAILS"))
    return 1 if bad else 0


def m1_h2_stub(h2m1, xW):
    """M = 1: H2 is the gap bound of j1_h2.py (j1_h2_M1.json) on the real segment from B5(1)'s edge; no path targets. The record in the form of the
    chains of the bridge: one anchor (B5(1)'s super-solution at Z = 0.0089, largest x --xW), the chain closes when the gap record does"""
    ok = bool(h2m1["ok"]) and h2m1["mutate"] is None
    xs = float(xW)
    rows = [dict(lnn=l, pad=h2m1["pad"], closes=ok and l >= h2m1["lnn"] - 1e-9, anchor=0.0089, targets=[], stages=[dict(from_=h2m1["s0"], to=0.0092, need_over_pad=h2m1["need"] / h2m1["pad"])]) for l in (79.55, 90.0, 100.0)]
    return dict(anchors=[dict(Z=0.0089, s0=h2m1["s0"], x=dict(P=xs, F=xs, C=xs, v=xs))], rows=rows)


def cmd_pi():
    """Lemma Pi (B_chain 17.6) for N x N matrices, planted: A = 0 (X = I), E = eps J (all entries eps): X = exp(sigma E), ||X - I|| = exp(N eps sigma) - 1
    exactly, so the bound exp(int q) - 1 with q = c eps ||X|| ||X^-1|| is sharp for c = N = 3M + 4 (7 at M = 1, 13 at M = 3) and fails for any smaller c.
    --mutate=c7: the constant 7 of M = 1 used at M = 3"""
    import mpmath as mp
    mp.mp.dps = 40
    N = NY
    c = 7 if MUT == "c7" else N
    eps, sig = mp.mpf("1e-3"), mp.mpf(1)
    E = mp.matrix(N, N)
    for i in range(N):
        for j in range(N):
            E[i, j] = eps
    X = mp.expm(sig * E)
    dev = max(sum(abs(X[i, j] - (1 if i == j else 0)) for j in range(N)) for i in range(N))      # row-sum norm of X - I
    bound = mp.exp(c * eps * sig) - 1                                                       # ||X-bar|| = ||X-bar^-1|| = 1
    print(f"N = {N} (M = {M}): ||X - I|| = {mp.nstr(dev, 12)}, Lemma Pi's bound with c = {c}: {mp.nstr(bound, 12)}; holds: {dev <= bound * (1 + mp.mpf('1e-30'))}")
    return 0 if dev <= bound * (1 + mp.mpf("1e-30")) else 1


def cmd_control():
    """M = 1, the records of j1_close.py (J1_lemma 6) through `closing`: the constants of the stored record (label sups of lemma L, B5(1)'s certified ell,
    G_max, vt_lip and x), eps_L = 0 and ||R~|| = 0.0616 (J1_flow_M3.md 3, the double-precision flow from 2e-5, whose kernel file is not in the repository),
    Sigma and ||(I + R~)^-1|| of the ball flow (rev, z1 = 5e-4). j1_flow_M3.py `control` gave 0.0663 with its own Sigma. Prints r_tot and Groenwall's value"""
    import j1_close as JC
    rc = JC.consts()
    f = lambda a: float(a.upper())
    L = 79.55
    tau_rec = float(la.exp(-2 * rc["gamma"] * rc["n0exp"]).upper())
    tau = float(la.exp(arb(repr(-0.6 * L))).upper())
    ell = {k: f(v) * tau / tau_rec * (1e6 if MUT == "eps" else 1) for k, v in rc["ell"].items()}      # --mutate=eps: the eps-parts x 10^6
    seg = dict(u=f(rc["u"]), rc=1e-6, L0=L, lemma_S_ok=True, U0u=0.654,
               frame=dict(delta=f(rc["mu_hi"] - rc["mu_lo"]), mu_lo=f(rc["mu_lo"]), mu_hi=f(rc["mu_hi"]), nV=f(rc["nV"]), nVi=f(rc["nVi"])),
               sups=dict(gF=f(rc["gF"]), gP=f(rc["gP"]), gC=f(rc["gC"]), kP=f(rc["kP"]), kC=f(rc["kC"]), vt_lip=f(rc["vt_lip"]), ell=ell))
    flow_ball = load(OPTS["flow"])
    flow = dict(ustar=seg["u"], norm_R=0.0616, norm_IR_inv=1 / (1 - 0.0616), H1_norm=flow_ball["H1_norm"], Sigma=flow_ball["Sigma"],
                sup_Xi=flow_ball["sup_Xi"], wP_at_z1=0.0, Xi_at_z1=0.0)
    inp = load(OPTS["inputs"])
    c = dict(NO=NO, NE=NE, cnt=enum_counts(), seg=[seg], flows=[flow], eps=dict(epsL=0.0, sP=0.0, sC=0.0), jarc=load("b8m3_lcj_arc_M1_L45.json"),
             inputs={round(r["lnn"], 6): r for r in inp["rows"]}, pad=1e-12, chain={(round(L, 6), 1e-12): dict(anchor_x=dict(x=f(rc["x_max"])), targets=[], stages=[])})
    r = closing(c, seg["u"], L)
    rjc = JC.closing(rc, "79.55")
    print(f"M = 1, u* = {seg['u']}, ln n = {L}: Groenwall e^G - 1 + d e^G = {r['groenwall']:.6f} (j1_close.py {rjc['r_tot']:.6f}; G_L {r['G_L']:.5f} against {rjc['G_L']:.5f}); "
          f"G1 {r['G'][0]:.4e} ({rjc['G1']:.4e}), G5 {r['G'][4]:.3e} (Schwarz; j1_close.py's Cauchy {rjc['G5']:.3e}); d {r['d']:.2e} ({rjc['d']:.2e})")
    print(f"exact flow: r_tot = {r['r_tot']:.5f} (J1_flow_M3.md 3: 0.0663), rho = {r['rho']:.4e}")
    ok = abs(r["groenwall"] - rjc["r_tot"]) < 0.01 and 0.0616 < r["r_tot"] < r["groenwall"]
    return 0 if ok else 1


SCAN_TARGETS = ("0.0030,0.0034,0.0038,0.0042,0.0050", "0.0033,0.0036,0.0040,0.0045,0.0052", "0.0048,0.0055,0.0058,0.0060,0.0062")


def cmd_scanL0():
    """one row of the table of section 4: the constants at L0 = ln n = --L0 (seg for the three u*, the 15 path targets, the chains for the pads, the
    peaks of the chains' targets, H1's inputs) and `close` at ln n = L0 for every pad, in --dir. Needs the records of the label flows (--flows,
    --eps: they do not depend on L0) and a J-arc record valid from ln n = L0 (default: the L0 = 20 one, used unscaled). ~15 min on 3 cores"""
    import subprocess
    L = OPTS["L0"]
    d = OPTS["dir"]
    os.makedirs(d, exist_ok=True)
    py = [sys.executable, os.path.join(HERE, "j1_close_M3.py")]
    pads = OPTS.get("pads", "1e-12,1e-10,1e-9,1e-8").split(",")
    ustars = ["0.0045", "0.0072", "0.00855"]
    for u in ustars:
        if not os.path.exists(os.path.join(d, f"seg_{u}.json")):
            subprocess.run(py + ["seg", f"--L0={L}", f"--u={u}", f"--out={os.path.join(d, f'seg_{u}.json')}"], check=True, stdout=subprocess.DEVNULL)
    procs = []
    for i, t in enumerate(SCAN_TARGETS, 1):
        out = os.path.join(d, f"path_{i}.json")
        if not os.path.exists(out):
            procs.append(subprocess.Popen([sys.executable, os.path.join(HERE, "j1_h2_path_M3.py"), "path", "--M=3", f"--L0={L}", f"--targets={t}", f"--json={out}"],
                                          stdout=subprocess.DEVNULL))
    for pr in procs:
        pr.wait()
    paths = ",".join(os.path.join(d, f"path_{i}.json") for i in (1, 2, 3))
    br = os.path.join(d, "bridge.json")
    subprocess.run(py + ["h2", f"--L0={L}", f"--lnn={L}", f"--pad={','.join(pads)}", f"--path={paths}", f"--out={br}"], stdout=subprocess.DEVNULL)
    targets = sorted({t for r in load(br)["rows"] if r["closes"] for t in r["targets"]})
    pk = os.path.join(d, "peak.json")
    if targets:
        groups = [targets[i::3] for i in range(3)]
        pp = [subprocess.Popen(py + ["peak", f"--L0={L}", "--targets=" + ",".join(str(t) for t in g), f"--out={pk}.{k}"], stdout=subprocess.DEVNULL) for k, g in enumerate(groups) if g]
        for pr in pp:
            pr.wait()
        rows = []
        for k in range(len(pp)):
            rows += load(f"{pk}.{k}")["rows"]
        json.dump(dict(M=3, rows=rows), open(pk, "w"), indent=1)
    else:
        json.dump(dict(M=3, rows=[]), open(pk, "w"))
    inp = os.path.join(d, "inputs.json")
    subprocess.run(py + ["inputs", f"--L0={L}", f"--lnn={L}", f"--h2={br}", f"--out={inp}"], stdout=subprocess.DEVNULL)
    for pad in pads:
        subprocess.run(py + ["close", f"--L0={L}", f"--lnn={L}", f"--pad={pad}", "--seg=" + ",".join(os.path.join(d, f"seg_{u}.json") for u in ustars),
                             "--flows=" + OPTS["flows"], f"--eps={OPTS['eps']}", f"--inputs={inp}", f"--h2={br}", f"--peak={pk}", f"--jarc={OPTS.get('jarc', os.path.join(HERE, 'b8m3_lcj_arc_M3_L20.json'))}",
                             f"--out={os.path.join(d, f'close_pad{pad}.json')}"], stdout=subprocess.DEVNULL)
    return 0


def cmd_scan():
    """collect the rows of the `scanL0` directories (--dirs=a,b,...) in one table, per pad, and the smallest ln n at which every row of a pad closes"""
    rows = []
    for dd in OPTS["dirs"].split(","):
        for f in sorted(os.listdir(dd)):
            if f.startswith("close") and "_pad" in f and f.endswith(".json"):
                for r in load(os.path.join(dd, f))["rows"]:
                    if "rho" in r:
                        rows.append(dict(lnn=r["lnn"], pad=r["pad"], u=r["u"], rho=r["rho"], r_tot=r["r_tot"], G1=r["G"][0], G5=r["G"][4], d=r["d"], ok=r["ok"], hyp=r["hyp"],
                                         targets=r.get("chain_targets")))
                    else:
                        rows.append(dict(lnn=r["lnn"], u=r["u"], ok=False, hyp=r["hyp"], pad=float(f[f.index("_pad") + 4:-5])))
    print(f"{'ln n':>5} {'pad':>7} " + " ".join(f"rho(u*={u})".rjust(16) for u in (0.0045, 0.0072, 0.00855)) + "  every hypothesis")
    best = {}
    for lnn in sorted({r["lnn"] for r in rows}):
        for pad in sorted({r["pad"] for r in rows if r["lnn"] == lnn}):
            sel = {r["u"]: r for r in rows if r["lnn"] == lnn and r["pad"] == pad}
            allok = all(r["ok"] for r in sel.values()) and len(sel) == 3
            print(f"{lnn:5.1f} {pad:7.0e} " + " ".join((f"{sel[u]['rho']:16.3f}" if "rho" in sel[u] else "   H2 not closed") if u in sel else " " * 16 for u in (0.0045, 0.0072, 0.00855)) + ("  yes" if allok else "  no"))
            if allok:
                best[lnn] = min(best.get(lnn, 9), sel[0.00855]["rho"])
    low = min(best) if best else None
    print(f"smallest ln n at which every hypothesis holds for some pad (three u*): {low}")
    if "out" in OPTS:
        json.dump(dict(rows=rows, smallest=low), open(OPTS["out"], "w"), indent=1)
    return 0 if low is not None else 1


# ======================================================================================================================
# (d) without (H8)(i) on the sector: the start on the arc, the field on the ball, the boundary against the ball (proof/J1_close_M3.md 1 d)
# ======================================================================================================================
BALL = dict(P=0.2, F=2.0, C=0.01, v=0.2)                 # the polydisc of b5_bounds.cell_eps_part about Y_in(z), in (P, Phi/z, C, theta)


def cell_field(inner, z, rmax, wpad):
    """one cell: (is every constant of the field over the polydisc finite, the l1 distance of C from 1 plus the polydisc radius of C)"""
    c, q = inner.consts(z, rmax, wpad)
    fin = all(v.is_finite() for v in (c["R_phi"], c["R_C"], c["TF"], c["G"], c["vt_lip"])) and all(v.is_finite() for v in c["ell"].values()) \
        and all(v.is_finite() for v in c["J"].values())
    cdev = sum((up(q["C"][k] - (1 if k == 0 else 0)) for k in EVEN), A(0)) + len(EVEN) * A(repr(BALL["C"]))
    return fin, fl(cdev)


def h8_records(d):
    """the records of a b8m3_h8.py json: a list (the stored j1_close_M3_h8.json) or {meta, records} (what --json writes now)"""
    return d["records"] if isinstance(d, dict) else d


def cmd_start():
    """The start of the bootstrap on the arc |z| = n^-0.4 (B5_inner 4 with (H8)(i) on the arc only): the super-solution x of B5(1)(3) at the anchors Z, the strict
    improvement theta = max_j (b_j + (L x)_j)/x_j < 1, 2 x below XBALL, the field finite over the polydisc and |C - 1|_1 < 1/2 on every cell of the sector,
    and the data delta against the certified delta of B8(3) (--h8 = b8m3_h8.py's json, a list or {meta, records}). --mutate=delta (delta_Phi = 10^14), xball (XBALL = 10^5): exit 1"""
    inner = H.Inner(H.RP, OPTS.get("box", "1e-9"), OPTS.get("tubefac", "5781"))
    xball = 1e5 if MUT == "xball" else fl(H.XBALL)
    dl = dict(H.DELTA)
    if MUT == "delta":
        dl["F"] = A("1e14")
    h8 = {round(r["L0"], 6): r for r in h8_records(load(OPTS["h8"]))} if "h8" in OPTS else {}
    rows, bad = [], 0
    for Zs in OPTS.get("Z", "0.0020935,0.0020,0.0024,0.0026,0.0027").split(","):
        sd = H.b5_superdata(inner, Zs, H.KAPPA, n_r=12, d_theta=0.03, delta=dl)
        if not sd["ok"]:
            print(f"Z = {Zs}: no super-solution ({sd['why']})")
            rows.append(dict(Z=float(Zs), ok=False, why=sd["why"]))
            bad += 1
            continue
        x, b, L = sd["x"], sd["b"], sd["L"]
        th = max(fl((b[i] + sum((L[i][j] * x[j] for j in range(len(x))), A(0))) / x[i]) for i in range(len(x)))
        xm = max(fl(v) for v in x)
        alpha = H.PI / 2 + A(H.KAPPA)
        wpad = H.XBALL * inner.eps0 / A(H.Z0PATH)
        allfin, cmax, ncell = True, 0.0, 0
        for (z, r1, r2) in BB.make_cells(A(Zs), alpha, n_r=12, d_theta=0.03):
            fin, cd = cell_field(inner, z, up(r2), wpad)
            allfin &= fin
            cmax = max(cmax, cd)
            ncell += 1
        # x is linear in the data: the largest delta_Phi with 2 x <= XBALL (the ball's radius, eps x <= r/2, is 10^20 looser at ln n >= 70)
        nn = len(x)
        Im = arb_mat(nn, nn)
        for i in range(nn):
            Im[i, i] = A(1)
        Lm = arb_mat([[L[i][j] for j in range(nn)] for i in range(nn)])
        y = (Im - Lm).solve(arb_mat([[A(1) if H.COMPS[i][0] == "F" else A(0)] for i in range(nn)]))
        ymax = max(fl(y[i, 0]) for i in range(nn))
        dstar = float(dl["F"].upper()) + (xball / 2 - xm) / ymax
        ok = bool(th < 1 and 2 * xm <= xball and allfin and cmax < 0.5 and sd["sups"]["in_D"])
        rows.append(dict(Z=float(Zs), ok=ok, delta_Phi_star=dstar, theta=th, x_max=xm, ncells=ncell, field_finite=allfin, C_dev=cmax, in_D=sd["sups"]["in_D"]))
        print(f"Z = {Zs}: super-solution theta = max (b + L x)/x = 1 - {1 - th:.2e}, x_max = {xm:.4g} (2 x_max <= XBALL = {xball:g}: {2 * xm <= xball}; fails from delta_Phi = {dstar:.3g}); {ncell} cells: field finite over the polydisc: "
              f"{allfin}, |C - 1|_1 + radius <= {cmax:.4f} < 1/2: {cmax < 0.5}; in D: {sd['sups']['in_D']}", flush=True)
        bad += not ok
    for L0, r in sorted(h8.items()):
        d = r["delta"]
        okd = d["P"] <= 1 and d["Phi"] <= 200 and d["C"] <= 10 and d["th"] <= 20
        print(f"B8(3) arc mode at ln n = {L0:g} (d0 = {r['d0']}): certified delta (P, Phi, C, theta) = ({d['P']:.2g}, {d['Phi']:.2f}, {d['C']:.3f}, {d['th']:.3f}) against (1, 200, 10, 20): {okd}")
        rows.append(dict(L0=L0, delta=d, ok=okd))
    json.dump(dict(M=M, rows=rows, delta_used={k: fl(v) for k, v in dl.items()}, xball=xball), open(OPTS["out"], "w"), indent=1)
    if MUT:
        print(f"MUTATION {MUT}: a row must fail: {'caught' if bad else 'NOT caught'}")
        return 1 if bad else 0
    return 1 if bad or any(not r.get("ok", True) for r in rows if "L0" in r and r["L0"] >= 66) else 0


def cmd_region():
    """(M) at M harmonics (proof/J1_close_M3.md 1 d, last step): for the targets t_i of a chain, the region R_i = {s0 <= |z| <= g_i(theta), 0 <= arg z <= alpha},
    g_i = t_i exp(-c_i theta), s0 = Z cos(kappa) of the chain's anchor Z: every polar cell lies in lemma S's domain D (ball test), the field is finite over the
    polydisc about Y_in, |C - 1|_1 + radius < 1/2; and the three boundary bounds against the ball (B1_ustar_M 5): ln of eps x / (r/2) for the arc (B5(1) at Z), gamma'_i
    (the peak of the path's x) and the real segment (the pad). --mutate=ball (the ball radii x 10^-22): exit 1"""
    inner = H.Inner(H.RP, OPTS.get("box", "1e-9"), OPTS.get("tubefac", "5781"))
    br = load(OPTS["bridge"])
    lnn = float(OPTS["lnn"])
    pad = float(OPTS["pad"])
    paths = {}
    for pth in OPTS["path"].split(","):
        for r in load(pth)["rows"]:
            paths[round(r["t"], 6)] = r
    peaks = {}
    for pth in OPTS["peak"].split(","):
        for r in load(pth)["rows"]:
            peaks[round(r["t"], 6)] = r
    ch = next(r for r in br["rows"] if abs(r["lnn"] - lnn) < 1e-9 and abs(r["pad"] - pad) < 1e-30 and r["closes"])
    anc = next(a for a in br["anchors"] if abs(a["Z"] - ch["anchor"]) < 1e-12)
    s0 = A(repr(ch["anchor"])) * la.cos(A(H.KAPPA))
    wpad = H.XBALL * inner.eps0 / A(H.Z0PATH)
    eps = float(la.exp(arb(repr(-lnn))).upper())
    scale = 1e-22 if MUT == "ball" else 1.0
    rmin = min(BALL.values()) / 2 * scale
    alpha = H.PI / 2 + A(H.KAPPA)
    dth, nrad = float(OPTS.get("dth", "0.05")), int(OPTS.get("nrad", "5"))
    out, bad = [], 0
    print(f"ln n = {lnn:g}, pad {pad:g}: anchor Z = {ch['anchor']}, s0 = {fl(s0):.6f}, targets {ch['targets']}")
    arc_x = max(anc["x"].values())
    for t in ch["targets"]:
        pr, pk = paths[round(t, 6)], peaks[round(t, 6)]
        P = H.Path(t, H.Z0PATH, H.KAPPA, pr["c"])
        P.U0 = inner.U0
        nth = int(math.ceil(float(alpha.upper()) / dth))
        ok_dom, cmax, nc, allfin, ratio = True, 0.0, 0, True, 0.0
        for j in range(nth):
            t1, t2 = alpha * j / nth, alpha * (j + 1) / nth
            tb = H.ivl(t1, t2)
            g_lo = P.t * la.exp(-P.c * t2)                          # |z| <= g(theta) on the slice, the smallest outer radius over the slice
            if not bool(g_lo > s0):
                continue
            edges = H.cut(s0, g_lo, nrad, geometric=True)
            for k in range(nrad):
                rb = H.ivl(edges[k], edges[k + 1])
                z = acb(rb * la.cos(tb), rb * la.sin(tb))
                d = P.dom_test(edges[k + 1], t1, t2)
                ok_dom &= d["ok"]
                ratio = max(ratio, fl(d["ratio"]))
                fin, cd = cell_field(inner, z, up(edges[k + 1]), wpad)
                allfin &= fin
                cmax = max(cmax, cd)
                nc += 1
        l_arc = float(la.log(arb(repr(eps * arc_x / rmin))).upper())
        l_path = float(la.log(arb(repr(eps * pk["x_peak"] / rmin))).upper())
        l_real = float(la.log(arb(repr(pad / rmin))).upper())
        ok = bool(ok_dom and allfin and cmax < 0.5 and max(l_arc, l_path, l_real) < 0)
        bad += not ok
        out.append(dict(t=t, c=pr["c"], cells=nc, in_D=ok_dom, domain_ratio=ratio, field_finite=allfin, C_dev=cmax, ln_arc=l_arc, ln_path=l_path, ln_real=l_real, ok=ok))
        print(f"  t = {t}, c = {pr['c']}: {nc} cells, in D {ok_dom} (max U0 rho/(cos + sin) {ratio:.4f}), field finite {allfin}, |C - 1|_1 + radius {cmax:.4f}; "
              f"ln (boundary / half ball): arc {l_arc:.1f}, gamma' {l_path:.1f}, real {l_real:.1f}: {ok}", flush=True)
    if "out" in OPTS:
        json.dump(dict(M=M, lnn=lnn, pad=pad, anchor=ch["anchor"], stages=out), open(OPTS["out"], "w"), indent=1)
    if MUT:
        print(f"MUTATION {MUT}: a stage must fail: {'caught' if bad else 'NOT caught'}")
        return 1 if bad else 0
    return 1 if bad else 0


if __name__ == "__main__":
    cmds = {"counts": cmd_counts, "seg": cmd_seg, "h2": cmd_h2, "peak": cmd_peak, "flows": cmd_flows, "inputs": cmd_inputs, "close": cmd_close, "pi": cmd_pi, "control": cmd_control, "scanL0": cmd_scanL0, "scan": cmd_scan, "start": cmd_start, "region": cmd_region}
    sys.exit(cmds[CMD]())
