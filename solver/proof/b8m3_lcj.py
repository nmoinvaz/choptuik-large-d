#!/usr/bin/env python3
"""Lemma J at M harmonics (proof/B3_scope.md 17; M = 1 is proof/B_chain.md 14): the outer jump is determined by its label, (H-J) of B(3).

A driver on b8m_lcj.py (build_dq, the DQ class and the shapes: imported, not copied; b8m_lcj.py is unedited) with the atoms of
b8_gain.atoms_M over b8m3_cert's boxes, so that M = 1 and M = 3 go through the same lines. What changes with M is read from the
atoms and not from the code of b8m_lcj.main: ||Omega|| = M|omega| (atoms' absw: Gamma_{V,S}, the endpoint term -Omega v_S of the
label condition, Phi^-), the 4 x 4 (M = 3) determinant and adjugate (A^K, D^K, C^K, the secant nodes of build_dq), and eta (H' of
the fast kernel). The label condition is a vector equation on the harmonics {+-1, +-3} (four labels at M = 3, two at M = 1); in the
l^1 norm of the harmonic vectors it reads as at M = 1: Lambda(v_S + dG)(x*) = -Omega v_S + dC Phi^- + d[x c' P], and the norms of
Lambda^-1 and of the backward kernel (Lambda/x = lambda (I + H'), lambda scalar; B3_scope.md 16.2) are operator norms.

    python3 b8m3_lcj.py --log=REC.jsonl --L0=100 [--M=3] [--zb=Z | --kappa1=A/B] [--ustar=U] [--json=OUT.json] [--mutate=NAME]
        REC.jsonl: records of `b8m3_lc.py lip L0 --outer=full --zb=Z --out=REC.jsonl` (M = 3: with Lemma LC's Lipschitz contraction), or of
        b8m_lc.py's own log (M = 1 default: b8m_lc_K4.log; its record has no M field). The record must be in full mode with the radius
        of this run (b8m_lc.radius_problem), at K = 4, with the contraction, over a certified box (M = 3: uniq or zero; M = 1: >= 2e-6).
        --ustar defaults to the record's Z_B (rounded down at 4 digits) with the choice u* <= Z_B and u* n_0 > x_F^2.
    --outer=arc: J-arc, the endpoint at the arc's outer edge x_1 = n^gamma0 (B3_scope.md 17.5): numerical evidence for one hypothesis of
        Route 1, not Lemma J. --explore: accept a record without the Lipschitz contraction (the closure alone, for scans of Z_B); the
        output says "EXPLORATORY" and carries lip = false: not a statement of Lemma J.
    mutations (the contraction must fail, exit 0 as b8m_lcj.py defines it): kernel, Om (b8m_lcj's two); Om1 (||Omega|| = |omega| at
    M = 3: not a control, it shows what the factor M costs); (a check must refuse, exit 1): ustar (u* = 1.05 Z_B), xF, radius, nolip, box.
Needs python-flint 0.9.0. No 80-bit longdouble.
"""
import json
import os
import sys
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import b8m_lcj as J                     # parses sys.argv (its options are ours too)   # noqa: E402
OPTS, MUT = dict(J.OPTS), J.MUT
import b8m3_lc as L3                    # noqa: E402  (resets sys.argv)
from flint import arb               # noqa: E402
import b8_alg as E                  # noqa: E402
import b8m_lc as LC                 # noqa: E402
import la                           # noqa: E402

B, Q = E.B, E.Q
up, lo = LC.up, LC.lo
COMPS, SEG = J.COMPS, J.SEG
CERT_BOXES = {3: ("uniq", "zero"), 1: ()}


def record_problem(rec, M, K, outer="full", boxmin=Decimal("2e-6")):
    """None if the record proves Lemma LC at (M, K) over a certified box in full mode with the contraction"""
    lip = rec.get("lip") or {}
    if not (lip.get("contraction") is True and lip.get("theta", 1) < 1) and "explore" not in OPTS:
        return "it holds no Lipschitz contraction (run b8m3_lc.py lip, or b8m_lc.py with --lip)"
    if rec.get("K") != K:
        return f"it is at K = {rec.get('K')}, not {K}"
    if rec.get("M", 1) != M:
        return f"it is at M = {rec.get('M', 1)}, not {M}"
    if rec.get("outer", "full") != outer:
        return f"it is in {rec.get('outer', 'full')} mode, not {outer}"
    if M == 1:
        if "box" in rec:                                   # b8m3_lc.py's M = 1 record: box m1:R
            r = Decimal(rec["box"].split(":", 1)[1])
            return None if r >= boxmin else f"its box {rec['box']} is smaller than {float(boxmin):g}"
        small = [k for k in ("rA", "rW") if Decimal(str(rec.get(k, "0"))) < boxmin]
        return f"its box is smaller than {float(boxmin):g} in {' and '.join(small)}" if small else None
    return None if rec.get("box") in CERT_BOXES[M] else f"its box {rec.get('box')!r} is not one of {CERT_BOXES[M]}"


def main():
    K = 4
    M = int(OPTS.get("M", "3"))
    L0 = OPTS.get("L0", "73.89")
    outer = OPTS.get("outer", "full")
    spec = LC.radius_spec(OPTS)
    if outer == "arc" and spec is not None:
        print("--kappa1 and --zb set the full mode's outer radius: not with --outer=arc")
        return 2
    scale = 1.001 if MUT == "radius" else 1
    log = OPTS.get("log", "b8m_lc_K4.log")
    cand = []
    for line in open(log):
        r = json.loads(line)
        if r.get("closes") is not None or r.get("hyp"):
            if abs(float(r["L0"]) - float(L0)) < 1e-9 and not r.get("mutate") and r.get("M", 1) == M and \
                    r.get("outer", "full") == outer and "hyp" in r:
                cand.append(r)
    if not cand:
        print(f"no closing LC record at M = {M}, ln n = {L0} in {outer} mode in {log}")
        return 2
    rec = ([r for r in cand if LC.radius_problem(r, spec, L0, scale) is None and "lip" in r] or
           [r for r in cand if LC.radius_problem(r, spec, L0, scale) is None] or cand)[-1]
    if MUT == "nolip":
        rec.pop("lip", None)
    box = rec.get("box", f"m1:{rec.get('rA', '2e-6')}")
    if MUT == "box":                                          # a box that is not certified: the record is refused
        rec["box"] = "m1:1e-7" if M == 1 else "cube"
    why = record_problem(rec, M, K, outer)
    if why:
        print(f"record refused: {why}")
        return 1
    why = LC.radius_problem(rec, spec, L0, scale) if outer == "full" else None
    if why:
        print(f"record refused: {why}")
        return 1
    ats = L3.atoms_for(M, K, box)
    at = ats[0]
    gkw = dict(outer="arc", gamma0=rec.get("gamma0", "0.3")) if outer == "arc" else \
        ({} if spec is None else dict(kappa1=LC.radius_kappa1(spec, L0)))
    g = LC.GeoLC(K, L0, xa=rec.get("xa", "1.5"), atoms=at, **gkw)
    ZB = g.Rout ** 2 / g.n0
    if outer == "arc":
        # J-arc: the endpoint is the arc's outer edge x_1 = n^gamma0 (u_1 = x_1^2/n = n^(2 gamma0 - 1)), not a point of the real axis:
        # every sup of Gamma is over the bands, so the same lines run. Numerical evidence for the interface of B3_scope.md 17.5.
        ustar = ZB
        if not g.Rout > g.xF:
            print("n_0^gamma0 is not above x_F")
            return 1
    else:
        if "ustar" in OPTS:
            ustar = arb(OPTS["ustar"])
        else:
            ustar = arb(str(int(float(ZB.lower()) * 1e4 * (1 - 1e-9)) / 1e4))   # Z_B rounded down at 4 digits (below the ball)
        if MUT == "ustar":
            ustar = ZB * arb("1.05")
        if MUT == "xF":
            ustar = g.xF ** 2 / g.n0 / 10           # x*(n_0)^2 = x_F^2/10: the endpoint is below the band F
        if not ustar <= ZB:
            print(f"u* = {float(ustar)} is not below Z_B = {float(ZB):.6g}: the Stokes segment leaves the domain")
            return 1
        if not ustar * g.n0 > g.xF ** 2:
            print(f"x*(n_0)^2 = u* n_0 = {float(ustar * g.n0):.4g} is not above x_F^2 = {float(g.xF ** 2):.4g}: x* is not in F")
            return 1
    k = LC.known_lc(g)
    kc = LC.kernel_lc(g, k)
    h = LC.unflat({s: arb(repr(v)) for s, v in rec["hyp"].items()})
    o = LC.evaluate(g, k, kc, h)
    P = o["P"]
    if not all(P[s][r] < h[s][r] for s in COMPS for r in LC.TARGETS) or not P["Sp"] < h["Sp"]:
        print("the LC hypothesis does not close (recheck)")
        return 1
    D0 = o["D0"]
    n0 = g.n0
    nf = up(n0 / (n0 - 1))
    dq = J.build_dq(g, k, h)
    one = B.mono(1)
    rhoB = B.mono(1, eX=2, eN=-1)
    sig = {"S": one, "V": rhoB, "c": rhoB, "b": B.mono(1, eX=2, eN=-2) + B.mono(1, eX=4, eN=-2)}
    inv_rho = E.inv_lo(E.lo_mono(1, eX=2, eN=-1))
    inv_nrho2 = E.inv_lo(E.lo_mono(1, eX=4, eN=-1))
    absw = g.C["absw"]                                       # ||Omega|| = M |omega| (atoms_M), |omega| at M = 1
    if MUT == "Om":
        absw = absw * 10000
    if MUT == "Om1":
        absw = absw / M

    def supseg(b, regs=SEG):
        return max(E.bsup_r(b, r) for r in regs)

    def fB(node, j, sg):
        out = B()
        if j in node.g:
            out = out + node.g[j] * sg[j]
        if "cp" in node.g:
            out = out + node.g["cp"] * cpL[j]
        return out

    eta = k["x2"] * k["etaT"]
    hH = max(up(E.bsup_r(eta.v * B.mono(nf, eN=-1), r) / (1 - E.bsup_r(k["Gam"].v, r))) for r in SEG)
    if not hH < arb("0.5"):
        print(f"hH = {float(hH):.4f} >= 1/2: the fast kernel's decay (1/2 - hH) is lost; Lemma J not shown")
        return 1
    kb = up((1 + hH) / (arb("0.5") - hH))
    if MUT == "kernel":
        kb = kb * n0
    cpL = {}
    for j in COMPS:
        gj = dq["Fc"].g.get(j)
        cpL[j] = up((supseg(gj * sig[j], ("L",)) if gj is not None else arb(0)) / (1 - g.d2))
    GcpL = E.bsup_r(dq["G"].g["cp"], "L") if "cp" in dq["G"].g else arb(0)
    gcpL = E.bsup_r(dq["gb"].g["cp"], "L") if "cp" in dq["gb"].g else arb(0)
    fcpL = E.bsup_r(dq["Fc"].g["cp"], "L") if "cp" in dq["Fc"].g else arb(0)
    iAK, DK = k["iAK"], k["DK"]
    Linv = E.bsup_r((iAK * DK).v, "F")
    xSd = k["S"].d + D0["S"]
    Phim = E.bsup_r((dq["iC"].v * (k["Om"].v * dq["S"].v + xSd + (dq["c"] * dq["beta"]).v * dq["P"].v)), "F")
    e = {}
    for j in COMPS:
        ej = E.bsup_r(dq["G"].g[j] * sig[j], "F") if j in dq["G"].g else arb(0)
        ex = E.bsup_r(dq["xcP"].g[j] * sig[j], "F") if j in dq["xcP"].g else arb(0)
        extra = arb(0)
        if j == "S":
            extra = absw
        if j == "c":
            extra = Phim * E.bsup_r(sig["c"], "F")
        e[j] = up(ej + Linv * (ex + extra))
    Gam = {i: {j: arb(0) for j in COMPS} for i in COMPS}
    for j in COMPS:
        Gam["S"][j] = up(kb * supseg(fB(dq["G"], j, sig)) + e[j])
        Gam["c"][j] = up(2 * nf * supseg(fB(dq["Fc"], j, sig)))
        fb = fB(dq["gb"], j, sig)
        best = []
        for r in SEG:
            opts = []
            for inv in (inv_rho, inv_nrho2):
                try:
                    opts.append(E.bsup_r(fb * inv, r))
                except ValueError:
                    pass
            if not opts:
                raise ValueError(f"b-row unbounded on {r}")
            best.append(min(opts))
        Gam["b"][j] = up(nf * max(best))
    Gam["V"]["S"] = up(Gam["V"]["S"] + 2 * absw * nf)
    sig0 = {"S": one, "V": one, "c": one, "b": B.mono(1, eN=-1)}
    Gam0 = {i: {j: arb(0) for j in COMPS} for i in COMPS}
    kb0 = up((1 + hH) / (1 - hH))
    for j in COMPS:
        cj = lambda node: (E.bsup_r(node.g[j] * sig0[j], "L") if j in node.g else arb(0))      # noqa: E731
        cpj = up(cj(dq["Fc"]) / (1 - g.d2))
        Gam0["S"][j] = up(kb0 * (cj(dq["G"]) + GcpL * cpj))
        Gam0["c"][j] = up(g.d2 * (cj(dq["Fc"]) + fcpL * cpj))
        Gam0["b"][j] = up(nf * (cj(dq["gb"]) + gcpL * cpj))
    Gam0["V"]["S"] = up(Gam0["V"]["S"] + absw * g.d2)

    def perron(Gm):
        idx = list(COMPS)
        w = {i: 1.0 for i in idx}
        for _ in range(500):
            nw = {i: sum(float(Gm[i][j]) * w[j] for j in idx) + 1e-30 for i in idx}
            mx = max(nw.values())
            w = {i: max(nw[i] / mx, 1e-12) for i in idx}
        wa = {i: arb(w[i]) for i in idx}
        th = max(up(sum((Gm[i][j] * wa[j] for j in idx), arb(0)) / wa[i]) for i in idx)
        return th, w

    th, w = perron(Gam)
    th0, w0 = perron(Gam0)
    ok = bool(th < 1) and bool(th0 < 1)
    print(f"Lemma J (M = {M}, n >= e^{L0}, u* = {float(ustar):.6g}, Z_B = {float(ZB.upper()):.6g}): sup ||H'|| = {float(hH):.4f}, "
          f"backward factor {float(kb):.3f}; ||Lambda^-1(x*)|| <= {float(Linv):.3e}, |Phi-| <= {float(Phim):.3f}, ||Omega|| = {float(absw):.4f}")
    for nm, Gm in (("Gamma (m = e^{(n-1)Phi/2})", Gam), ("Gamma0 (m = 1 on (1, 1 + delta/2])", Gam0)):
        print(f"  {nm}:")
        for i in COMPS:
            print("    " + i + ": " + "  ".join(f"{j} {float(Gm[i][j]):.3e}" for j in COMPS))
    print(f"  contraction constants: theta = {float(th):.4e} (weights {w}), theta0 = {float(th0):.4e}")
    out = dict(M=M, L0=float(L0), box=box, hH=float(hH), kb=float(kb), Linv=float(Linv), Phim=float(Phim), absw=float(absw),
               theta=float(th), theta0=float(th0),
               Gamma={i: {j: float(Gam[i][j]) for j in COMPS} for i in COMPS},
               Gamma0={i: {j: float(Gam0[i][j]) for j in COMPS} for i in COMPS}, ok=ok, mutate=MUT or None,
               ustar=float(ustar), Z_B=float(ZB.upper()), kappa1_spec=spec, kappa1=float(g.kappa1), outer=outer,
               lip_contraction=bool((rec.get("lip") or {}).get("contraction")))
    if "json" in OPTS:
        json.dump(out, open(OPTS["json"], "w"), indent=1)
    if MUT:
        print(f"MUTATION {MUT}: the contraction must FAIL: {'caught' if not ok else 'NOT caught'}")
        return 0 if not ok else 3
    tag = "EXPLORATORY (no Lipschitz contraction in the record), " if "explore" in OPTS and not (rec.get("lip") or {}).get("contraction") else ""
    tag += "J-arc (endpoint n^gamma0), numerical evidence: " if outer == "arc" else ""
    print(f"=> {tag}(H-J) at M = {M}: {'PROVED for these data' if ok and not tag else ('contraction holds' if ok else 'not shown')}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
