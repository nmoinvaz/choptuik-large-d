#!/usr/bin/env python3
"""far_box_join.py: do the box's two end certificates meet the certificates next to it? (#89, proof/A_far_box.md section 5)

    far_box_join.py check [--mutate=noconv|nodist|norho|sums|cone|noj0]     planted checks of the conversions and of the inclusion; each mutation must exit 1
    far_box_join.py numbers [--rnew=R] [--lamnew=L] [--Mnew=29]        the D 100 end: what distance the centres may have, from data/far_weighted_join.csv
    far_box_join.py join SPEC.json                                      the verdict at each end; exit 0 when every end joins

Two certificates at one e hold a zero each, unique in a ball (Lemma 2 of proof/A_all.md). They name the same zero when one ball lies in the other:
  ball B_new = {|x - xn| <= r_new}, B_old = {|x - xo| <= r_old}, each in its own norm.
  (b) B_new in B_old:  dist_old + kappa(new -> old) r_new <= r_old,  dist_old = |xn - xo| in the old norm. The zero of B_new then lies in B_old.
  (a) B_old in B_new:  dist_new + kappa(old -> new) r_old <= r_new  (only when the old norm is a weighted one).
  The larger ball's zero is unique there and contains the smaller ball's, so the two are one zero.
Norms. star: |x|_* = max(|(Y_B, omega)|, lam |Y_F|_w), B the powers p <= J and odd |mu| <= M (omega is in B), |Y|_w^2 = sum w^2 |Y_(p,mu)|^2, w = (1 + (p + |mu|)/J0)^2.
l1: sum |Y_(p,mu)| + |omega|, the coefficients scaled by rho^p.
Conversions, each the exact supremum of the target norm on the unit ball of the source (cells of the two blocks, Cauchy-Schwarz in each):
  star(Bo, lo) -> star(Bn, ln):  max(sqrt(sB), ln sqrt(sF)), sB = 1 if Bn in Bo else 1 + 1/lo^2, sF = 1/lo^2 if Bo in Bn else 1 + 1/lo^2 (Bo in Bn: no coefficient of Bo is in Fn)
  star(B, l) -> l1:               sqrt(S_B^2 + 1) + S_F / l, S_B^2 = sum_B w^-2, S_F^2 = sum_F w^-2 (review_d100_run.sums_w, A_far_d100_run_review.md section 5)
  l1 at rho_o against a ball at rho_n: Sum |y| rho_o^p <= Sum |y| rho_n^p only when rho_o <= rho_n. For rho_n < rho_o the star ball holds vectors of l1(rho_o)
  norm as large as one likes (check, planted rho gap), so the join is refused.
Everything is float64 times 1 + 1e-12 on top of arb sums; the distance of two centres is for the run to supply, from the centres' coefficients in >= 200 bits.
"""
import csv
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
import review_d100_run as rv  # noqa: E402
sys.argv = _argv
UP = 1 + 1e-12


def sums(J, M, J0=90):
    """(S_B^2, S_tot^2) as floats rounded up, from the arb sums of the D 100 review"""
    j = J - 1 if MUTATE == "sums" else J
    sb, st = rv.sums_w(J0, j, M)
    return float(sb.upper()), float(st.upper())


def kappa_star(old, new):
    """the supremum of |x|_*new over |x|_*old <= 1; old and new: dict(J, M, lam)"""
    lo, ln = old["lam"], new["lam"]
    new_in_old = new["J"] <= old["J"] and new["M"] <= old["M"]; old_in_new = old["J"] <= new["J"] and old["M"] <= new["M"]
    sB = 1.0 if new_in_old else 1 + 1 / lo ** 2
    sF = 1 / lo ** 2 if old_in_new else 1 + 1 / lo ** 2
    k = max(math.sqrt(sB), ln * math.sqrt(sF)) * UP
    return 1.0 if MUTATE == "noconv" else k


def kappa_l1(new):
    """the supremum of the l1 norm (with omega) over |x|_*new <= 1"""
    sb, st = sums(new["J"], new["M"], new.get("J0", 90))
    sf = math.sqrt(max(st - sb, 0.0))
    k = (math.sqrt(sb + 1) + sf / new["lam"]) * UP
    return 1.0 if MUTATE == "noconv" else k


def end(label, old, new, dist_old, dist_new=None, rprime=None):
    """one end: old, new = dict(kind 'star'|'l1', rho, r, lam, J, M[, J0]); dist_old in the old norm, dist_new in the new one (needed for (a)); rprime the old proof's
    uniqueness radius (proof/A_far_box_ends.md 1): with it the rule is dist_old + kappa r_new <= rprime (Proposition J) in place of (b)"""
    out = dict(label=label, ok=False, case=None)
    rho_o, rho_n = Fraction(old["rho"]), Fraction(new["rho"])
    if old.get("J0", 90) != new.get("J0", 90) and MUTATE != "noj0":
        out["b"] = dict(ok=False, why=f"J0 differs ({old.get('J0', 90)} against {new.get('J0', 90)}): the conversion is not computed")
        return out
    if MUTATE == "nodist": dist_old = 0.0; dist_new = 0.0 if dist_new is not None else None
    if rho_n >= rho_o or MUTATE == "norho":
        k = kappa_l1(new) if old["kind"] == "l1" else kappa_star(new, old)
        have = old["r"] if rprime is None else rprime
        need = dist_old + k * new["r"]; out.update(b=dict(kappa=k, need=need, have=have, ok=bool(need <= have)))
        if out["b"]["ok"]: out.update(ok=True, case="(b) new in old" if rprime is None else "J: new in the old proof's unique ball")
    else:
        out["b"] = dict(ok=False, why=f"rho_new {rho_n} < rho_old {rho_o}: the new ball is not in the old norm's ball")
    if old["kind"] == "star" and new["kind"] == "star" and dist_new is not None and (rho_o >= rho_n or MUTATE == "norho"):
        k = kappa_star(old, new); need = dist_new + k * old["r"]; out["a"] = dict(kappa=k, need=need, have=new["r"], ok=bool(need <= new["r"]))
        if out["a"]["ok"]: out.update(ok=True, case="(a) old in new")
    return out


def D100_end(rnew, lamnew, Mnew, Jnew=90):
    v = {r["quantity"]: r["value"] for r in csv.DictReader(open(os.path.join(HERE, "data", "far_weighted_join.csv")))}
    old = dict(kind="star", rho="1/25", r=float(v["radius"]), lam=float(v["lam"]), J=90, M=33)
    new = dict(kind="star", rho="1/25", r=rnew, lam=lamnew, J=Jnew, M=Mnew)
    return old, new, v


def numbers():
    rn = float(KW.get("rnew", "5e-15")); ln = float(KW.get("lamnew", "0.8")); Mn = int(KW.get("Mnew", "29"))
    old, new, v = D100_end(rn, ln, Mn)
    ko, kn = kappa_star(old, new), kappa_star(new, old)
    print(f"D 100 end (e = 1/98): old block J 90 M 33, lambda {old['lam']:.6f}, radius {old['r']:.4e}; new block J {new['J']} M {Mn}, lambda {ln}, radius {rn:.4e}")
    print(f"  kappa old -> new {ko:.6f}, new -> old {kn:.6f}")
    rp = 7.6074e-14
    print(f"  rule J (uniqueness radius {rp:.4e}, proof/A_far_box_ends.md 1): centres within {rp - kn * rn:.4e} in the old norm, radius_new up to {rp / kn:.4e}")
    sb, st = sums(new["J"], Mn); print(f"  S_B^2 {sb:.6f}, S_tot^2 {st:.6f}, kappa to l1 {kappa_l1(new):.4f} (the cone's rt = kappa r)")
    print("D 175 end (e = 1/173): old = nk_box.py's l1 ball at rho = 41/1024 (data/nk_box5.json, radius 6.03e-13), uniqueness radius 4.1431e-12):")
    for rho in ("1/25", "41/1024"):
        t = end("1/173", dict(kind="l1", rho="41/1024", r=6.03e-13), dict(kind="star", rho=rho, r=rn, lam=ln, J=90, M=Mn), 0.0, rprime=4.1431e-12)
        print(f"  new rho {rho}: " + (t["b"].get("why") or f"kappa {t['b']['kappa']:.3f}, needs {t['b']['need']:.4e} of {t['b']['have']:.4e}: {'ok' if t['ok'] else 'no'} (the distance is taken as 0)"))
    return 0


def grid(P, MU, J0):
    p = np.arange(P + 1)[:, None]; mu = np.arange(-MU, MU + 1, 2)[None, :]
    return p, mu, (1 + (p + np.abs(mu)) / J0) ** 2


def check():
    ok_all = True

    def say(good, msg):
        nonlocal ok_all; ok_all &= bool(good); print(("ok   " if good else "FAIL ") + msg)

    sb, st = sums(90, 33)
    say(abs(sb - 550.066) < 1e-3 and abs(st - 1364.913) < 1e-3, f"S_B^2 {sb:.4f} (published 550.066, 3094 terms) and S_tot^2 {st:.4f} (1364.913)")
    rng = np.random.default_rng(5)
    J0, P, MU = 6, 11, 13
    p, mu, w = grid(P, MU, J0)
    n = w.size

    def cells(Jb, Mb):
        return ((p <= Jb) & (np.abs(mu) <= Mb))

    def norm_star(y, om, B, lam):
        yb = np.where(B, y, 0.0); yf = np.where(B, 0.0, y)
        return max(math.sqrt(((yb * w) ** 2).sum() + om ** 2), lam * math.sqrt(((yf * w) ** 2).sum()))

    def unit_vector(Bo, Bn, lo, conc):
        """a vector of star norm 1 for (Bo, lo): its mass in the cells Bo&Bn, Bo&~Bn (with omega) and ~Bo&Bn, ~Bo&~Bn drawn from a Dirichlet with concentration conc"""
        masks = [Bo & Bn, Bo & ~Bn, ~Bo & Bn, ~Bo & ~Bn]; ok_ = [m.any() for m in masks]
        mb = rng.dirichlet([conc if ok_[0] else 1e-9, conc if ok_[1] else 1e-9, conc]); mf = rng.dirichlet([conc if ok_[2] else 1e-9, conc if ok_[3] else 1e-9])
        sq = [mb[0], mb[1], mf[0], mf[1]]; y = np.zeros(w.shape)
        for m, a_, i in zip(masks, sq, range(4)):
            if m.any() and a_ > 0:
                z = np.where(m, rng.normal(size=w.shape) / w, 0.0); z /= math.sqrt((z * z * w * w).sum()); y += math.sqrt(a_) * z * (1 if i < 2 else 1 / lo)
        om = math.sqrt(mb[2]); sc = norm_star(y, om, Bo, lo)
        return y / sc, om / sc

    worst = 0.0; best = 0.0
    for (Jo, Mo, lo), (Jn, Mn, ln) in (((6, 9, 0.8), (4, 5, 0.7)), ((4, 5, 0.7), (6, 9, 0.8)), ((6, 9, 0.8), (6, 9, 0.75)), ((3, 3, 0.9), (8, 11, 1.2))):
        Bo, Bn = cells(Jo, Mo), cells(Jn, Mn); k = kappa_star(dict(J=Jo, M=Mo, lam=lo), dict(J=Jn, M=Mn, lam=ln)); top = 0.0
        for i in range(600):
            y, om = unit_vector(Bo, Bn, lo, 0.02 if i % 2 else 1.0); top = max(top, norm_star(y, om, Bn, ln))
        worst = max(worst, top / k); best = max(best, top / k)
    say(worst <= 1 + 1e-12, f"star -> star: the largest ratio over four block pairs is {worst:.4f} of kappa (it must not pass 1)")
    say(best >= 0.9, f"star -> star: the sampled vectors reach {best:.4f} of kappa (the bound is not slack)")
    ro = 0.0
    for (Jn, Mn, ln) in ((6, 9, 0.8), (3, 3, 1.5)):
        Bn = cells(Jn, Mn); sbq = ((1 / w ** 2) * Bn).sum(); sfq = ((1 / w ** 2) * ~Bn).sum(); kl = (math.sqrt(sbq + 1) + math.sqrt(sfq) / ln)
        yb = np.where(Bn, 1 / w ** 2, 0.0); yb = yb / math.sqrt(((yb * w) ** 2).sum()); yf = np.where(Bn, 0.0, 1 / w ** 2); yf = yf / math.sqrt(((yf * w) ** 2).sum()) / ln
        om = 1 / math.sqrt(sbq + 1); sc = math.sqrt(sbq) / math.sqrt(sbq + 1)
        y = yb * sc + yf; l1 = np.abs(y).sum() + om
        sn = norm_star(y, om, Bn, ln)
        got = l1 / sn
        kk = kl
        for _ in range(200):
            z = rng.normal(size=w.shape) * rng.random(w.shape); omz = rng.normal(); got2 = (np.abs(z).sum() + abs(omz)) / norm_star(z, omz, Bn, ln); ro = max(ro, got2 / kk)
        say(got <= kk * (1 + 1e-12) and got >= 0.99 * kk, f"star -> l1, block J {Jn} M {Mn}: the aligned vector gives {got:.4f}, kappa {kk:.4f}; random vectors reach {ro:.3f} of it")
    kl_mut = kappa_l1(dict(J=6, M=9, lam=0.8, J0=90)); say(MUTATE != "noconv" or kl_mut > 1.0, f"kappa to l1 at the D 100 block {kappa_l1(dict(J=90, M=29, lam=0.8)):.3f}")
    rho_o, rho_n = 41 / 1024, 1 / 25; Pbig = 60000; pp = np.arange(Pbig); q = rho_o / rho_n
    ratio = (q ** pp / (1 + (pp + 1) / 90.0) ** 2); jm = int(np.argmax(ratio))
    say(float(ratio.max()) > 1e3, f"rho gap 41/1024 against 1/25: one coefficient at p {jm} in the unit star ball has l1(rho_o) norm {float(ratio.max()):.3g} (>> kappa), so (b) is refused")
    old = dict(kind="l1", rho="41/1024", r=6.03e-13); new = dict(kind="star", rho="1/25", r=5e-15, lam=0.8, J=90, M=29)
    t = end("1/98", dict(kind="star", rho="1/25", r=2.3e-15, lam=0.8, J=90, M=33, J0=90), dict(kind="star", rho="1/25", r=1e-15, lam=0.8, J=90, M=29, J0=45), 0.0, rprime=7.6e-14)
    say(not t["ok"], f"a join with different J0 is refused ({t['b'].get('why', 'accepted')})")
    t = end("1/173", old, new, 0.0); say(not t["ok"] and not t["b"]["ok"], f"the join at 1/173 with rho_new 1/25 is refused ({t['b'].get('why', 'accepted')})")
    old = dict(kind="l1", rho="1/25", r=6.03e-13); new["r"] = 5e-15; t = end("same rho", old, new, 0.0); say(t["ok"], f"the same ball at the same rho joins at distance 0 ({t['case']}, kappa {t['b']['kappa']:.3f}, need {t['b']['need']:.3e} <= {old['r']:.3e})")
    t = end("same rho, far", old, new, 4e-13); say(not t["ok"], f"... and does not at distance 4e-13 (need {t['b']['need']:.3e} > {old['r']:.3e})")
    o100, n100, _ = D100_end(5e-15, 0.8, 29); t = end("1/98", o100, n100, 1e-15, 1e-15)
    say("a" in t and t["a"]["ok"] and not t["b"]["ok"], f"D 100: radius 5e-15 against 2.32e-15, centres 1e-15 apart: (a) old in new {t['a']['ok']} (need {t['a']['need']:.3e}, kappa {t['a']['kappa']:.4f}), (b) {t['b']['ok']}")
    n100["r"] = 1e-15; t = end("1/98", o100, n100, 0.5e-15, 0.5e-15); say(t["ok"] and t["case"].startswith("(b)"), f"D 100: radius 1e-15, centres 0.5e-15 apart: {t['case']} (kappa {t['b']['kappa']:.4f})")
    t = end("1/98", o100, n100, 2.3e-15, 2.3e-15); say(not t["ok"], "D 100: radius 1e-15, centres 2.3e-15 apart, no case closes")
    m = 1.5 if MUTATE == "cone" else 1.0
    n_ = dict(nY=12.376, nZ=79.64, nE=48.67, nP=51.41, nc=1.499201, mY=20.24, mc=0.8613)
    from flint import arb
    n_ = {k: arb(v) for k, v in n_.items()}; rt = arb(1.3721e-13); res = rv.cone_of(n_, rt)
    cone = float(res["cone"]) * m * m; m_ = float(res["m"]) * m
    say(res is not None and abs(float(res["m"]) - 1.4992012) < 2e-6 and cone < 0.04, f"the review's rows at its norms: m {m_:.7f} (review 1.4992012), e m^2 {cone:.7f} (review 0.0229347) < rho 0.04")
    print("exit", 0 if ok_all else 1)
    return 0 if ok_all else 1


def join(spec):
    s = json.load(open(spec)); ok = True
    for e in s["ends"]:
        t = end(e["label"], e["old"], e["new"], e["dist_old"], e.get("dist_new"))
        print(json.dumps(t, default=float)); ok &= t["ok"]
        if e.get("norms") is not None:
            from flint import arb
            n = {k: arb(v) for k, v in e["norms"].items()}; kl = kappa_l1(e["new"]); rt = arb(kl * e["new"]["r"]); res = rv.cone_of(n, rt)
            c_ok = res is not None and float(res["cone"]) < float(Fraction(e["new"]["rho"]))
            print(f"  {e['label']}: rt {float(rt):.4e}, e m^2 {None if res is None else float(res['cone']):.6g} against rho {e['new']['rho']}: {c_ok}"); ok &= c_ok
    print("exit", 0 if ok else 1)
    return 0 if ok else 1


if __name__ == "__main__":
    cmd = POS[0] if POS else ""
    sys.exit(check() if cmd == "check" else numbers() if cmd == "numbers" else join(POS[1]) if cmd == "join" else print(__doc__) or 2)
