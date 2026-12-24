#!/usr/bin/env python3
"""J-arc as a certified lemma (proof/J_arc.md): Lemma J on (1, x_1], x_1 = n^gamma0, at M harmonics, with every bound kept as an arb.

A driver on b8m3_lcj.py / b8m_lcj.py (build_dq, the DQ class) / b8m3_lc.py / b8m_lc.py (GeoLC, evaluate, lipschitz, contraction_check)
and b8_gain.atoms_M, imported; none of them is edited. What it changes against `b8m3_lcj.py --outer=arc` (proof/J_arc.md 2):
  - every number of the record (hH, kb, Linv, Phim, |Omega|, Gamma, Gamma0, theta, theta0, the weights, lambda, |C|, |C^-1|) is an arb
    upper bound written as a decimal string rounded outward (`ub`), not float(midpoint);
  - the LC hypothesis constants h are read from the record as exact decimals; P(h) < h is rechecked in arb (not the record's `closes`);
  - the Lipschitz contraction of Lemma LC (T on K_h) is recomputed (b8m_lc.lipschitz and contraction_check), not read from the
    record's `lip` flag;
  - the structural zeros of Lemma F, which atoms_M drops from the series, are checked at the box centre AND at random points of the
    box (b8m3_lc checks the centre only); over the box ball arithmetic cannot show them zero (dependency), so this is a stated input;
  - the weights are the J1 weights w = (I - Gamma/theta_w)^-1 1, theta_w = 0.01, with Gamma w <= theta_w w checked in arb, and the
    slaving constant lambda_1 = ||Lambda^-1|| (1 + dC)/(1 - theta_w) with dC = sup |C - I|_1 on the bands of (1, x_1] enclosed;
  - the endpoint is x_1 = n^gamma0 itself (refused beyond the arc's edge n^gamma0).
It also reads `--check=jarc_check.py's json` and exits 1 unless the check's Gamma lies at or below this Gamma (and within 20 of it on
the entries above 1; Gamma_{V,S} within 1e-5).

    python3 jarc_cert.py --M=3 --L0=82 --rec=lc_arc_record.jsonl [--box=uniq|m1:2e-6|B] [--check=chk.json] [--json=out.json]
        [--x1gamma=0.3] [--mutate=NAME] [--skiplip]
    --rec: b8m3_lc.py's --out, or the .json copy of its line (any record of this M, L0, box, K = 4, arc mode: only `hyp` and the strings are read)
    --box=B (a number): the complex box |Re|, |Im| <= B about the centre, as b7_M3_complex.py jarc (the box guard of b8m3_lcj is widened
        here and nowhere else).
    mutations (each must exit 1): kernel (the backward kernel's decay sign flipped: no decay, refused), Om1 (||Omega|| without the
    factor M: refused through --check), lowgamma (Gamma_{b,c} / 100: refused through --check), nolip (the Lipschitz matrix x 1e9:
    LC's contraction fails), x1past (x_1 = n^0.31, beyond the arc's edge n^0.3), noclose (h / 2: P(h) < h fails)
Needs python-flint 0.9.0; no 80-bit longdouble.
"""
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate", "")
sys.argv = [sys.argv[0]]
import flint                                    # noqa: E402
from flint import arb, ctx                      # noqa: E402
import b8m3_lcj as LJ                           # noqa: E402  (imports b8m_lcj as LJ.J, b8m3_lc as LJ.L3, b8m_lc as LC)
import b8m3_lc as L3                            # noqa: E402
import b8m_lc as LC                             # noqa: E402
import b8_alg as E                              # noqa: E402
import b8_gain as BG                            # noqa: E402
import b8m_formal as MF                         # noqa: E402
import b8m3_cert as C3                          # noqa: E402
import b8m_atoms as AT                          # noqa: E402
import la                                       # noqa: E402

J = LJ.J
B = E.B
up, lo = LC.up, LC.lo
COMPS, SEG = J.COMPS, J.SEG
THETA_W = arb("0.01")


def ub(x, digits=30):
    """an upper bound of the arb x as a decimal string, rounded outward: the string, read back exactly, is >= every point of x"""
    y = x.upper()
    s = (y * (1 + arb(f"1e-{digits - 3}"))).str(digits, radius=False)
    if not arb(s).lower() >= y:
        s = (y * (1 + arb(f"1e-{digits - 8}"))).str(digits, radius=False)
    assert arb(s).lower() >= y, "ub: rounding outward failed"
    return s


def lb(x, digits=30):
    y = x.lower()
    s = (y * (1 - arb(f"1e-{digits - 3}"))).str(digits, radius=False)
    assert arb(s).upper() <= y
    return s


def ub_val(s):
    return arb(s)


def fail(msg):
    print("REFUSED: " + msg)
    return 1


def box_atoms(M, K, box):
    """atoms_for of b8m3_lc, with the box guard of b8m3_lcj widened to a numeric complex box (b7_M3_complex.py's jarc does the same)"""
    return L3.atoms_for(M, K, box)


def params_at(M, box, rnd=None):
    """(F, omega) of the box's centre (rnd None) or of a random point of its complex squares, as exact acb points"""
    if M == 1:
        r = box.split(":", 1)[1]
        F0, om0 = MF.params(r, r, M=1)
        if rnd is None:
            return {m: flint.acb(v.real.mid(), v.imag.mid()) for m, v in F0.items()}, flint.acb(om0.real.mid(), om0.imag.mid())
        rr, W0 = float(r), float(MF.W0().mid())
        A = flint.acb(F0[1].real.mid() * 2 + arb(rnd.uniform(-1, 1) * rr), F0[1].imag.mid() * 2 + arb(rnd.uniform(-1, 1) * rr))
        om = flint.acb(om0.real.mid() + arb(rnd.uniform(-1, 1) * rr * W0), om0.imag.mid() + arb(rnd.uniform(-1, 1) * rr * W0))
        return {1: A / 2, -1: A / 2}, om
    rs = [float(x) for x in C3.radii(box)]
    vals = []
    for c, r in zip(C3.CENTRE, rs):
        m = arb(c).mid()
        vals.append(flint.acb(m, 0) if rnd is None else flint.acb(m + arb(rnd.uniform(-1, 1) * r), arb(rnd.uniform(-1, 1) * r)))
    A, w, Bp, Cp = vals
    I, h = flint.acb(0, 1), flint.acb(1) / 2
    return {1: A * h, -1: A * h, 3: (-Bp - I * Cp) * h, -3: (-Bp + I * Cp) * h}, flint.acb(MF.W0()) * w


def structural_zeros(M, K, box, npts=4, seed=3):
    """the entries atoms_M drops (Lemma F: S, beta = O(x^2), parities, the residuals' low orders) at the box centre and npts random
    points of the box, exact points (no radius): the largest dropped coefficient. Not an enclosure over the box."""
    rnd = random.Random(seed)
    worst = 0.0
    pts = [params_at(M, box)] + [params_at(M, box, rnd) for _ in range(npts)]
    for F, om in pts:
        rem = {}
        BG.atoms_M(K, M, F, om, rems_out=rem)
        worst = max(worst, max(float(v) for v in rem.values()))
    return worst, len(pts)


def main():
    t0 = time.time()
    M = int(OPTS.get("M", "3"))
    L0 = OPTS.get("L0", "82")
    K = 4
    box = OPTS.get("box", "m1:2e-6" if M == 1 else "uniq")
    if M == 3 and box not in LJ.CERT_BOXES[3]:
        LJ.CERT_BOXES[3] = LJ.CERT_BOXES[3] + (box,)
    if "rec" not in OPTS:
        return fail("--rec=record.jsonl is needed")
    hL = OPTS.get("hL", L0)               # ln n of the record that supplies h: the constants of n_0 used at a larger n (the monotone check)
    cand = []
    txt = open(OPTS["rec"]).read()
    try:
        recs = json.loads(txt)                       # one record or a list of them (a .json file) ...
        recs = recs if isinstance(recs, list) else [recs]
    except json.JSONDecodeError:
        recs = [json.loads(line) for line in txt.splitlines() if line.strip()]       # ... or b8m3_lc.py's --out lines
    for r in recs:
        if "hyp" in r and abs(float(r["L0"]) - float(hL)) < 1e-9 and r.get("M", 1) == M and r.get("outer") == "arc" and not r.get("mutate"):
            cand.append(r)
    if not cand:
        return fail(f"no closing arc record at M = {M}, ln n = {hL} in {OPTS['rec']}")
    rec = ([r for r in cand if "lip" in r] or cand)[-1]
    if MUT == "nolip_rec":
        rec = dict(rec)
        rec.pop("lip", None)
    why = LJ.record_problem(rec, M, K, "arc")
    if why:
        return fail("record: " + why)
    if rec.get("box") != box and not (M == 1 and box.startswith("m1:")):
        return fail(f"the record's box {rec.get('box')!r} is not this run's {box!r}")
    if rec.get("gamma0", "0.3") != "0.3" or rec.get("xa", "1.5") != "1.5":
        return fail("gamma0 and xa must be 0.3 and 1.5 (the stored geometry)")
    at, PO, rs, _ = box_atoms(M, K, box)
    g = LC.GeoLC(K, L0, xa="1.5", atoms=at, outer="arc", gamma0="0.3")
    n0 = g.n0
    gam_x1 = arb(OPTS.get("x1gamma", "0.3"))
    if MUT == "x1past":
        gam_x1 = arb("0.31")
    x1 = g.Rout if gam_x1 == arb("0.3") else la.pow_arb(n0, gam_x1)       # the arc's outer edge itself when gamma = 0.3
    if not x1.upper() <= g.Rout.upper():
        return fail(f"x_1 = n^{float(gam_x1)} = {float(x1):.4g} is beyond the arc's outer edge R_out = n^gamma0 = {float(g.Rout):.4g}: Y+- are not in K_h there")
    if not g.Rout > g.xF:
        return fail("n_0^gamma0 is not above x_F")
    nstr = L0
    zer, npt = structural_zeros(M, K, box)
    if not zer < 1e-50:
        return fail(f"structural zeros of Lemma F: largest dropped coefficient {zer:.3e} at {npt} points of the box")
    k = LC.known_lc(g)
    kc = LC.kernel_lc(g, k)
    hh = dict(rec["hyp"])
    if MUT == "noclose":
        hh = {s: v / 2 for s, v in hh.items()}
    h = LC.unflat({s: arb(repr(v)) for s, v in hh.items()})
    o = LC.evaluate(g, k, kc, h)
    P = o["P"]
    slack = max(float((P[s][r] / h[s][r]).upper()) for s in COMPS for r in LC.TARGETS if h[s][r] > 0)
    if not (all(P[s][r] < h[s][r] for s in COMPS for r in LC.TARGETS) and P["Sp"] < h["Sp"]):
        return fail("P(h) < h fails in arb: Lemma LC's closure does not hold with this h")
    # Lemma LC's Lipschitz contraction, recomputed
    t1 = time.time()
    rows, cols, Mx, hp = LC.lipschitz(g, k, kc, h, eta="1e-6", verbose=False, floor=LC.LIP_FLOOR)
    if MUT == "nolip":
        Mx = {c: {r: Mx[c][r] * 10 ** 9 for r in rows} for c in cols}
    lam, theta_lc, _ = LC.contraction_check(rows, cols, Mx)
    if not theta_lc < 1:
        return fail(f"Lemma LC's Lipschitz contraction fails: theta_LC = {float(theta_lc.upper()):.4g} >= 1")
    t_lip = time.time() - t1
    nf = up(n0 / (n0 - 1))
    dq = J.build_dq(g, k, h)
    one = B.mono(1)
    rhoB = B.mono(1, eX=2, eN=-1)
    sig = {"S": one, "V": rhoB, "c": rhoB, "b": B.mono(1, eX=2, eN=-2) + B.mono(1, eX=4, eN=-2)}
    inv_rho = E.inv_lo(E.lo_mono(1, eX=2, eN=-1))
    inv_nrho2 = E.inv_lo(E.lo_mono(1, eX=4, eN=-1))
    absw = g.C["absw"]                                       # ||Omega|| = M |omega|: an arb upper bound of M |omega| (atoms_M)
    if MUT == "Om1":
        absw = absw / M

    def supseg(b, regs=SEG):
        return max(E.bsup_r(b, r) for r in regs)

    cpL = {}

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
        return fail(f"hH = {float(hH):.4f} >= 1/2: the fast kernel's decay is lost")
    sgn = -1 if MUT == "kernel" else 1                       # the kernel's sign: |E(x, y)| <= e^{-(n-1)(1-hH) dPhi} (decay) or its inverse
    rate = sgn * (arb("0.5") - hH)
    if not rate > 0:
        return fail("the backward kernel does not decay: its rate (n - 1)(1/2 - hH) dPhi enters with the wrong sign (mutation kernel)")
    kb = up((1 + hH) / rate)
    for j in COMPS:
        gj = dq["Fc"].g.get(j)
        cpL[j] = up((supseg(gj * sig[j], ("L",)) if gj is not None else arb(0)) / (1 - g.d2))
    GcpL = E.bsup_r(dq["G"].g["cp"], "L") if "cp" in dq["G"].g else arb(0)
    gcpL = E.bsup_r(dq["gb"].g["cp"], "L") if "cp" in dq["gb"].g else arb(0)
    fcpL = E.bsup_r(dq["Fc"].g["cp"], "L") if "cp" in dq["Fc"].g else arb(0)
    iAK, DK = k["iAK"], k["DK"]
    Linv = E.bsup_r((iAK * DK).v, "F")
    xSd = k["S"].d + o["D0"]["S"]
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
                return fail(f"b-row unbounded on {r}")
            best.append(min(opts))
        Gam["b"][j] = up(nf * max(best))
    Gam["V"]["S"] = up(Gam["V"]["S"] + 2 * absw * nf)
    if MUT == "lowgamma":
        Gam["b"]["c"] = Gam["b"]["c"] / 100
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

    # |C - I|_1 and |C^-1| on (1, x_1]: the bound of |c^K - 1|_1 plus |R_c|_1 over the bands that contain the segment
    dC = max(E.bsup_r(k["c-1"].v + LC.wB(g, h["c"], 0), r) for r in SEG)
    if not dC < 1:
        return fail("|C - I| >= 1 on the segment")
    Cnorm = up(1 + dC)
    Cinv = up(1 / (1 - dC))

    def theta_of(Gm, w):
        wa = {i: arb(w[i]) for i in COMPS}
        return max(up(sum((Gm[i][j] * wa[j] for j in COMPS), arb(0)) / wa[i]) for i in COMPS)

    def perron(Gm):
        w = {i: 1.0 for i in COMPS}
        for _ in range(500):
            nw = {i: sum(float(Gm[i][j]) * w[j] for j in COMPS) + 1e-30 for i in COMPS}
            mx = max(nw.values())
            w = {i: max(nw[i] / mx, 1e-12) for i in COMPS}
        return theta_of(Gm, w), w

    th, wP = perron(Gam)
    th0, wP0 = perron(Gam0)
    # the J1 weights: w = (I - Gamma/theta_w)^-1 1 solved in arb, then rounded to exact doubles; Gamma w <= theta_w w checked in arb
    Gm = flint.arb_mat(4, 4, [Gam[i][j] / THETA_W * (-1) + (1 if i == j else 0) for i in COMPS for j in COMPS])
    wv = Gm.solve(flint.arb_mat(4, 1, [1, 1, 1, 1]))
    wJ = {i: arb(float(wv[t, 0].mid())) for t, i in enumerate(COMPS)}
    okw = all(wJ[i] > 0 for i in COMPS)
    thJ = max(up(sum((Gam[i][j] * wJ[j] for j in COMPS), arb(0)) / wJ[i]) for i in COMPS) if okw else arb(1)
    if not thJ <= THETA_W:
        return fail(f"Gamma w <= theta_w w fails: {float(thJ):.4g} > 0.01")
    rho1 = up((1 + x1) ** 2 / n0)
    s1 = {"S": arb(1), "V": rho1, "c": rho1, "b": up(rho1 / n0 + rho1 * rho1)}
    lam1 = up(Linv * Cnorm / (1 - THETA_W))                  # |v_j(x_1)|_1 <= (w_j/w_S) s_j(x_1) lam1 |psi_Phi(x_1)|_1
    slave = {j: up(wJ[j] / wJ["S"] * s1[j] * lam1) for j in COMPS}
    ok = bool(th < 1) and bool(th0 < 1)
    chk_bad = []
    if "check" in OPTS:
        ck = json.load(open(OPTS["check"]))
        if ck.get("M") != M or abs(ck.get("L0") - float(L0)) > 1e-9:
            return fail("the check's json is for another M or ln n")
        for i in COMPS:
            for j in COMPS:
                c, v = ck["Gamma"][i][j], Gam[i][j]
                if c > float(v.upper()) * (1 + 1e-9) + 1e-45:        # 1e-45: finite-difference noise of the check on a structural zero
                    chk_bad.append(f"Gamma_{i}{j}: check {c:.4e} above certified {float(v.upper()):.4e}")
                if float(v.upper()) >= 1 and i != "V" and c < float(v.upper()) / 20:
                    chk_bad.append(f"Gamma_{i}{j}: check {c:.4e} below certified/20")
        vs = float(Gam["V"]["S"].upper())
        if not (vs * (1 - 1e-5) <= ck["Gamma"]["V"]["S"] <= vs * (1 + 1e-9)):
            chk_bad.append(f"Gamma_VS: check {ck['Gamma']['V']['S']:.10e} vs certified {vs:.10e}")
        for nm, mine in (("Linv", Linv), ("hH", hH), ("Phim", Phim)):
            if ck[nm] > float(mine.upper()) * (1 + 1e-9):
                chk_bad.append(f"{nm}: check {ck[nm]:.4e} above certified {float(mine.upper()):.4e}")
    out = dict(
        what="J-arc (proof/J_arc.md): Lemma J on (1, x_1], x_1 = n^gamma0, gamma0 = 0.3; every number is an arb upper bound as a decimal string rounded outward",
        M=M, K=K, L0=L0, box=box, outer="arc", gamma0="0.3", xa="1.5", kappa="0.3", delta="0.05", xF="20", r1="0.05",
        n0_ge_xF_gamma=bool(g.Rout > g.xF), x1_over_n0_pow_gamma=float(x1 / g.Rout),
        flint=flint.__version__, prec_bits=int(ctx.prec), mutate=MUT or None, seconds=round(time.time() - t0, 1), lip_seconds=round(t_lip, 1),
        lc_closure_ratio_max=float(slack), lc_theta=ub(theta_lc), lc_perron_float=float(lam),
        structural_zero_max=zer, structural_zero_points=npt,
        hH=ub(hH), kb=ub(kb), Linv=ub(Linv), Phim=ub(Phim), absw=ub(absw), dC=ub(dC), Cnorm=ub(Cnorm), Cinv=ub(Cinv),
        Gamma={i: {j: ub(Gam[i][j]) for j in COMPS} for i in COMPS}, Gamma0={i: {j: ub(Gam0[i][j]) for j in COMPS} for i in COMPS},
        theta_perron=ub(th), theta0_perron=ub(th0), perron_weights={i: wP[i] for i in COMPS},
        theta_w=ub(THETA_W), theta_Jw=ub(thJ), weights_J={i: ub(wJ[i]) for i in COMPS},
        rho1=ub(rho1), s_x1={j: ub(s1[j]) for j in COMPS}, lambda1=ub(lam1), slaving={j: ub(slave[j]) for j in COMPS},
        ok=bool(ok), check_ok=not chk_bad)
    out["h_from_L0"] = hL
    cmp_bad = []
    if "compare" in OPTS:
        # the monotone check: every bound of this run is at or below the reference run's (a smaller n_0)
        ref = json.load(open(OPTS["compare"]))
        pairs = [(f"Gamma_{i}{j}", ub_val(out["Gamma"][i][j]), ub_val(ref["Gamma"][i][j])) for i in COMPS for j in COMPS]
        pairs += [(f"Gamma0_{i}{j}", ub_val(out["Gamma0"][i][j]), ub_val(ref["Gamma0"][i][j])) for i in COMPS for j in COMPS]
        pairs += [(nm, ub_val(out[nm]), ub_val(ref[nm])) for nm in ("hH", "kb", "Linv", "Phim", "dC", "lambda1", "lc_theta")]
        # not theta_perron: its weights are a float heuristic with a floor, and its value is not monotone in n (4.1e-3 at ln n 60,
        # 6.3e-4 at 45); the reference run's weights w serve this run: Gamma(n) <= Gamma(n_0) entrywise gives Gamma(n) w <= theta_w w
        wref = {i: arb(ref["weights_J"][i]) for i in COMPS}
        thref = max(up(sum((Gam[i][j] * wref[j] for j in COMPS), arb(0)) / wref[i]) for i in COMPS)
        out["theta_with_reference_weights"] = ub(thref)
        if not thref <= THETA_W:
            cmp_bad.append(f"Gamma w <= 0.01 w fails with the reference run's weights: {float(thref):.4g}")
        for nm, a, b2 in pairs:
            if a > b2 * (1 + arb("1e-20")):
                cmp_bad.append(f"{nm}: {float(a):.4e} above the reference {float(b2):.4e}")
        out["compare_with"] = os.path.basename(OPTS["compare"])
        out["compare_ok"] = not cmp_bad
    if "json" in OPTS:
        json.dump(out, open(OPTS["json"], "w"), indent=1)
    print(f"J-arc M = {M}, ln n >= {L0}, box {box}: hH {float(hH):.3e}, ||Lambda^-1|| <= {float(Linv):.3e}, |Phi-| <= {float(Phim):.3e}, ||Omega|| <= {float(absw):.5f}, "
          f"|C - I| <= {float(dC):.3e}")
    for i in COMPS:
        print("   Gamma_" + i + ": " + "  ".join(f"{j} {float(Gam[i][j].upper()):.3e}" for j in COMPS))
    print(f"   theta (Perron weights) {float(th.upper()):.4e}, theta0 {float(th0.upper()):.4e}; J weights: Gamma w <= {float(thJ.upper()):.3e} w (bar 0.01), lambda_1 = {float(lam1.upper()):.4e}; "
          f"theta_LC {float(theta_lc.upper()):.4f}; structural zeros <= {zer:.1e} at {npt} points")
    for b in cmp_bad:
        print("NOT MONOTONE:", b)
    for b in chk_bad:
        print("CHECK FAILS:", b)
    if not ok:
        return fail("the contraction does not hold")
    if cmp_bad:
        return fail("a bound is above the reference run's")
    if chk_bad:
        return fail("the second implementation does not agree")
    print("=> J-arc certificate holds for these data")
    return 0


if __name__ == "__main__":
    sys.exit(main())
