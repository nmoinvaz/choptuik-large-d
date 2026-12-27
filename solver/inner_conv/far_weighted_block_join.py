#!/usr/bin/env python3
"""far_weighted_block_join.py: does the weighted-norm certificate at D = 100 close with the block's certified constants (#89)?

    far_weighted_block_join.py join BLK.json XF.json F90.pkl F90X12.pkl D2.json [--json=OUT] [--csv=data/far_weighted_join.csv]     exit 0 when it closes, 1 when it does not
    far_weighted_block_join.py check F90.pkl [--center=c90_73r_90_100.npz] [--mutate=norm|noD2|nodH|nobQ|norest|smallball|ball]     planted model problems; each mutation must exit 1
BLK.json: `far_weighted_block.py bounds` of the full case; XF.json: `far_weighted_defect.py bound`; F90.pkl, F90X12.pkl: the enclosures of the center at X 1.02, SG 0.2 and at
X 1.2, SG 0.02; D2.json: `far_weighted_cert.py d2` at the first odd harmonic above M2.  data/far_weighted_cert.csv gives K, the sup norms M_s and the far operator dH.

The test is Lemma 2 of proof/A_all.md in the norm |x|_* = max(|x_B|, lambda ||x_F||_w), |x_B|^2 = ||Y_B||_w^2 + omega^2, the l2 norm of the block program's a, b, c, d, a_dag:
  Z = max(a + b/lambda, lambda c + d),  R = max(|X'P F|, lambda ||(1 - P)F||_w),  C = a_dag K Z2~ G^2,  closed when R < (1 - Z)^2/(2 C), with the zero within r = 2R/(1 - Z).
K Z2~ is for ||Y||_w + |omega| <= G |x|_* (far_weighted_defect.mixed) and is taken as 2 q(S) K S^2/(S - K G r)^2 at a radius S > K G r (not at S -> 0).
Repairs of proof/A_far_weighted_block_review.md: F1 the omega column's rows beyond harmonic Lm and power N1 enter c (opz_col(sigma) e^{-sigma (Lm + 1)} and x^{-(N1 + 1)} opz_col(x),
l1 norms); F2 the iteration's error is Amax (n_G r/2 + n_c n_W/2) times the l1 remainder of d, in place of 1.5 times it.
It also prints the period 2 pi/omega of the center with the error that |d omega| <= r allows, and e |c|^2 of the center in the l1 norm at rho, which the light cone needs below rho.
Bounds in arb at 200 bits; the block's constants are float64 numbers rounded up by their own program."""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_weighted_block as fb  # noqa: E402
import far_weighted_cert as fc  # noqa: E402
import far_weighted_defect as fd  # noqa: E402
sys.argv = _argv
from flint import arb, ctx  # noqa: E402

MUTATE = KW.get("mutate")
SIG = (0.05, 0.1, 0.15, 0.19)
up = lambda x: arb(arb(x).upper())  # noqa: E731


def cert(center, J0, quantity, sigma=0.0):
    """the certified bound of data/far_weighted_cert.csv for the center file of this name"""
    with open(os.path.join(HERE, "data", "far_weighted_cert.csv")) as f:
        hit = [r["certified_bound"] for r in csv.DictReader(f) if r["center"] == center and int(r["J0"]) == J0 and r["quantity"] == quantity
               and (r["sigma"] == "" if sigma is None else r["sigma"] != "" and float(r["sigma"]) == sigma)]
    assert len(hit) == 1, (center, quantity, J0, sigma, hit)
    return arb(hit[0])


def quadratic(center, J0, omega, Kr):
    """K Z2~ (without a_dag) at the best radius S of a list, for a ball of K r = Kr: Cauchy's bound 2 q(S) S^2/(S - K r)^2 of the majorant's second order part"""
    K = cert(center, J0, "K_all", None); r, e, e1 = arb(1) / 25, arb(1) / 98, arb(1) / 97; ru = r * (1 + arb(1) / J0) ** 2
    y0, c0, Z0, E0, P0 = [cert(center, J0, f"M_s({k};j=0)") for k in ("Y", "c", "Z", "E", "P")]
    c = (y0, c0, Z0, E0, P0, r, e, e1, arb(omega), ru); a0 = fc.alpha_sup(e, omega, 0, True); g0, g1 = fc.lemma9_g01(c, a0); best = None
    if MUTATE == "smallball": Kr = arb(0)
    for S in (1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 2e-3, 3e-3, 5e-3, 7e-3, 1e-2):
        S = arb(S)
        if not S > 1.05 * Kr: continue
        gS = fc.lemma9_g(S, c, K, a0)
        if gS is None: continue
        v = up(K * 2 * (gS - g0 - g1 * S) / (S - Kr) ** 2)
        if best is None or v < best[0]: best = (v, S)
    return best, K


def G2(lam):
    """fd.mixed(lam) = G^2 rounded up in arb: (1 + 1/lam)^2 for lam <= 1, 2 (1 + 1/lam^2) above"""
    if MUTATE == "norm": return 1 + 1 / lam ** 2
    return (1 + 1 / lam) ** 2 if lam <= 1 else 2 * (1 + 1 / lam ** 2)


def test(a, a_dag, b, c, d, xf, rest, kz2):
    """Lemma 2 at the best lambda of a list; kz2(s) bounds K Z2~ on the ball ||Y||_w + |omega| <= s. Returns a dict with Z, the radius in |.|_*, the margin (1 - Z)^2/(2 R C)"""
    a, b, a_dag, c, d, xf, rest = (up(v) for v in (a, b, a_dag, c, d, xf, rest)); f = [float(v) for v in (a, b, c, d, xf, rest)]; out = dict(a=a, b=b, a_dag=a_dag, c=c, d=d, xf=xf, rest=rest); lam = np.geomspace(0.05, 20, 8001)
    Z = np.maximum(f[0] + f[1] / lam, lam * f[2] + f[3]); score = np.where(Z < 1, (1 - np.minimum(Z, 1)) ** 2 / (np.maximum(f[4], lam * f[5]) * fd.mixed(lam)), 0.0)
    if not score.max() > 0: return dict(out, ok=False, why="Z >= 1 at every lambda")
    lam = arb(float(lam[int(np.argmax(score))])); big = lambda u, v: u if u > v else v; Z = up(big(up(a + b / lam), up(lam * c + d))); R = up(big(xf, up(lam * rest))); assert Z < 1 and lam < a_dag
    r = up(2 * R / (1 - Z)); g2 = up(G2(lam)); s = up(g2.sqrt() * r) if MUTATE != "ball" else r; kz = kz2(s)
    if kz is None: return dict(out, ok=False, Z=Z, lam=lam, R=R, why="no radius S above the ball")
    m = (1 - Z) ** 2 / (2 * R * a_dag * kz * g2); return dict(out, ok=bool(m > 1), Z=Z, lam=lam, R=R, radius=r, sum_radius=s, KZ2=kz, G2=g2, margin=arb(m.lower()))


def kz2_of(center, J0, omega):
    K = cert(center, J0, "K_all", None); return lambda s: (lambda q: q and q[0])(quadratic(center, J0, omega, up(K * s))[0])


def opz_tail(Y, Yx, Lm, N1):
    """F1: the omega column's rows beyond harmonic Lm and beyond power N1"""
    h = p = None
    for sg in SIG:
        o = Y.op1(Y.norms(sg, 1.0, True))
        if o is not None: v = up(arb(float(Y.opz_col(o))) * (-arb(sg) * (Lm + 1)).exp()); h = v if h is None or v < h else h
    for x in (1.02, 1.05, 1.1, 1.15, 1.19):
        o = Yx.op1(Yx.norms(0.0, x, True), x)
        if o is not None: v = up(arb(float(Yx.opz_col(o))) * arb(x) ** -(N1 + 1)); p = v if p is None or v < p else p
    assert h is not None and p is not None
    return h, p


def iter_factor(fl, J0):
    """F2: Amax (n_G r/2 + n_c n_W/2) with unweighted l1 norms"""
    Y = fb.Young(fl, J0, 0.0); n = Y.norms(0.0, 1.0, True); return Y.Amax * (n["G"] * Y.rf / 2 + n["c"] * n["W"] / 2) * (1 + 1e-9)


def show(t):
    for k in ("a", "b", "a_dag", "c", "d", "xf", "rest", "lam", "Z", "R", "radius", "sum_radius", "KZ2", "G2", "margin"):
        if k in t: print(f"  {k:11s}{float(t[k]):.8g}")
    print("  CLOSES" if t["ok"] else f"  DOES NOT CLOSE {t.get('why', '')}")


def join(blk, xfile, f90, f90x, d2):
    o = json.load(open(blk)); xF = json.load(open(xfile)); fl, flx = fb.load_fields(f90), fb.load_fields(f90x); D = json.load(open(d2)); J0, J, M, M2, Lm, N1 = o["J0"], o["J"], o["M"], o["M2"], o["Lm"], o["rows"] // (o["Lm"] + 1) - 1
    nu1 = M2 + 2 if M2 % 2 else M2 + 1; assert o["meta"]["center"] == D["center_sha256"] == xF["center_sha256"], "the inputs belong to different centers"; assert (xF["J"], xF["M"], xF["J0"]) == (J, M, J0), "X'F is of another block"
    name = xF["center"]; D2 = arb([r["bound"] for r in D["rows"] if r["J0"] == J0 and r["quantity"] == f"D2_sqrtCR_nu1_{nu1}"][0]); dH = cert(name, J0, "Lemma_C_far_Op"); H, E, T = o["hat"], dict(o["err"]), o["tail"]
    f2 = max(1.0, iter_factor(fl, J0) / 1.5); assert f2 <= 2, "far_weighted_defect.exact_block takes twice the iteration term"; E["iter"] *= f2; E["iter_omega"] *= f2; ch, cp = opz_tail(fb.Young(fl, J0), fb.Young(flx, J0), Lm, N1)
    q = lambda *v: up(sum((arb(x) ** 2 for x in v), arb(0)).sqrt()); core = arb(E["round"]) + E["iter"] + E["field"]; om = arb(E["round_omega"]) + E["iter_omega"] + E["field_omega"]
    e_bb = q(core + E["leave_bb"], om + E["leave_omega_b"]); e_N = up(core + E["leave_blk"]); e_c = q(core + E["leave_out_b"], om + E["leave_omega"]); e_d = up(core + E["leave_out"])
    ad = arb(H["a_dag"]); a = up(H["a"] + ad * e_bb); bN = up(H["bN"] + ad * e_N); c = q(H["c"] + e_c, T["c_harm"][0], T["c_pow"][0], ch, cp)
    tN = q(H["dN"] + e_d, T["d_harm"][0], T["d_pow"][0]); xf = up(arb(xF["block"]) * ((1 + a) / (1 + arb(xF["a"])) if a > xF["a"] else 1))      # |X'P F| <= (1 + a)/(1 - a'') |X''P F|, stored for the a of XF.json
    print(f"{name}: J {J} M {M} M2 {M2} Lm {Lm} N1 {N1} J0 {J0}: iteration factor {1.5 * f2:.3f}, omega rows beyond the box {float(ch):.2e} (harmonics) {float(cp):.2e} (powers); D2 at {nu1} {float(D2):.6g}")
    print(f"  a {float(a):.6g} b_N {float(bN):.6g} bQ {o['bQ_cert'][0]:.6g} c {float(c):.6g} tau_N {float(tN):.6g} dH {float(dH):.6g}")
    t = test(a, ad, q(bN, o["bQ_cert"][0]), c, q(tN, D2, dH), xf, xF["rest"], kz2_of(name, J0, fl.omega)); show(t)
    om, r = arb(fl.omega), arb(t["radius"]); Y = fb.Young(fl, J0, 0.0); cone = up(fl.e * arb(Y.norms(0.0, 1.0, True)["c"]) ** 2); P = 2 * arb.pi() / om; dP = up(2 * arb.pi() / (om - r) - P)
    t.update(omega=float(fl.omega), Delta=P.str(20, radius=False), Delta_error=dP, cone=cone, rho=Y.rf); print(f"  period of the center {t['Delta']}, the solution's within {float(dP):.3e}; e |c|^2 {float(cone):.5g} against rho {Y.rf}")
    if "json" in KW: json.dump({k: (v if isinstance(v, (bool, str)) else float(v)) for k, v in dict(t, D2=D2, dH=dH, tau_N=tN, b_N=bN, bQ=o["bQ_cert"][0], c_omega_harm=ch, c_omega_pow=cp, iter_factor=1.5 * f2, code=o["meta"]["code"], center=name, center_sha256=o["meta"]["center"]).items()}, open(KW["json"], "w"), indent=1)
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n"); w.writerow(["center", "center_sha256", "quantity", "value"])
            for k, v in dict(t, D2=D2, dH=dH, tau_N=tN, b_N=bN, bQ=o["bQ_cert"][0], M2=M2, Lm=Lm, N1=N1).items(): w.writerow([name, o["meta"]["center"], k, v if isinstance(v, (bool, str, int)) else repr(float(v))])
    return 0 if t["ok"] else 1


def converges(a, dag, b, c, d, xf, rest, k, t):
    """the worst map the constants allow, in the three variables |Y_B|, omega, |Y_F|: is there a fixed point with its defects multiplied by t? Its quadratic part is k s^2/2,
    s the largest ||Y|| + |omega| with |(Y_B, omega)| = B and |Y_F| = F"""
    B = F = 0.0
    for _ in range(20000):
        s = np.sqrt(2 * (B * B + F * F)) if F <= B else B + F; B1, F1 = t * xf + a * B + b * F + dag * k * s * s / 2, t * rest + c * B + d * F
        if not B1 < 1e3 * xf * t + 1e-3: return False
        if abs(B1 - B) <= 1e-9 * B1 and abs(F1 - F) <= 1e-9 * F1: return True
        B, F = B1, F1
    return False


# (a, b_N, bQ, c, d_N, D2, dH, |X'PF|, rest): the forecast at M2 160 and 168 with the center's certified D2 and dH, two cases where the rest and the block decide, and three where
# only the norm factor, only bQ and only D2 decide
PLANTED = ((0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1e-15, 0.0), (0.02, 0.0, 2.0, 0.4, 0.1, 0.0, 0.0, 1e-16, 1e-17), (0.02, 0.8, 0.0, 0.1, 0.0, 0.9, 0.0, 1e-16, 1e-17), (0.02, 0.5745, 0.158, 0.1176, 0.3993, 0.1619, 0.6114, 1.8e-16, 3.4e-16), (0.02, 0.5795, 0.0345, 0.0831, 0.3648, 0.1619, 0.6114, 1.8e-16, 3.4e-16), (0.02, 0.58, 0.03, 0.08, 0.36, 0.16, 0.61, 1e-17, 2e-15), (0.1, 0.3, 0.1, 0.4, 0.2, 0.1, 0.3, 1e-15, 1e-17))


def check(f90):
    """the margin is at most the largest factor on the defects at which the worst map still has a fixed point, and equal to it where nothing
    but the norm factor counts; the quadratic constant grows with the ball"""
    fl = fb.load_fields(f90); bad = 0; q = lambda *v: up(sum((arb(x) ** 2 for x in v), arb(0)).sqrt()); center = KW.get("center", "c90_73r_90_100.npz"); k0 = 7000.0; dag = 8.9e7  # noqa: E731
    for a, bN, bQ, c, dN, D2, dH, xf, rest in PLANTED:
        b, d = float(q(bN, bQ)), float(q(dN, D2, dH)); lo, hi = 0.0, 1e4
        while hi - lo > 1e-3 * hi: mid = (lo + hi) / 2; lo, hi = (mid, hi) if converges(a, dag, b, c, d, xf, rest, k0, mid) else (lo, mid)
        t = test(a, dag, q(bN, 0.0 if MUTATE == "nobQ" else bQ), c, q(dN, D2 * (MUTATE != "noD2"), dH * (MUTATE != "nodH")), xf, 0.0 if MUTATE == "norest" else rest, lambda s: arb(k0)); m = float(t.get("margin", 0)); ok = (0.99 * lo if b == c == 0 else 0.0) < m <= lo * (1 + 1e-3); bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} b {b:.3f} c {c} d {d:.3f}: Z {float(t.get('Z', 9)):.4f} at lambda {float(t.get('lam', 0)):.3f}, margin {m:.2f}; the worst map keeps its fixed point to {lo:.2f} times the defect")
    kz = kz2_of(center, 90, fl.omega); small, big = kz(arb(0)), kz(arb("1e-5")); ref = cert(center, 90, "K_Z2_S0"); ok = small <= 1.001 * ref and big > 1.05 * small; bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} K Z2~ for a ball of radius 0: {float(small):.1f} (certified limit {float(ref):.1f}); of radius 1e-5: {float(big):.1f}, must be larger")
    seen = []; t = test(0.02, dag, 0.6, 0.08, 0.73, 1.8e-16, 3.4e-16, lambda s: seen.append(s) or arb(k0)); y = np.linspace(0, 1, 100001)
    far = float((np.sqrt(y * y + 1 / float(t["lam"]) ** 2) + np.sqrt(1 - y * y)).max() * 2 * float(t["R"]) / (1 - float(t["Z"]))); ok = far * (1 - 1e-9) <= float(seen[0]) <= 1.01 * far; bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} the ball given to K Z2~: {float(seen[0]):.4e}, the largest ||Y||_w + |omega| at |x|_* = 2R/(1 - Z): {far:.4e}")
    t = test(arb("0.3"), arb(dag), arb("2.0"), arb("0.2"), arb("0.7"), 1.8e-16, 3.4e-16, kz); ok = not t["ok"]; bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} b c above (1 - a)(1 - d) does not close: {t.get('why')}")
    print("PASS" if not bad else f"{bad} FAILED"); return 1 if bad else 0


if __name__ == "__main__":
    ctx.prec = 200
    sys.exit(join(*POS[1:]) if POS and POS[0] == "join" else check(*POS[1:]) if POS and POS[0] == "check" else print(__doc__) or 2)
