#!/usr/bin/env python3
"""Probes of entire_cert_omega.py for the review of #353 (proof/P5_cert_review.md). Unlike entire_cert_omega_check.py
this script imports the first code and tests its functions and its inputs:

  Q1  its hermite() against the exact Hermite remainder of f(x, t) = e^(x - x_c) / (15 - t) through t = -1, 0, 1, at
      24 points (|E|, dE/dt, dE/dx; |f| <= e^0.05 / 5 on the polydisc), and with the bounds / 30 (the control);
  Q2  its Model on its own planted function with the exact constants of its P4 (C, r, b = 1, the arb torus bound M):
      the enclosures of G, dG/dA, dG/dw at 9 points of the box h = 1e-4 and the node enclosures at x_c, x_c +- 0.04 must
      contain the exact values (derivatives by mpmath.diff at 60 digits); the control scales the planted midpoints by
      1 + 1e-9 at one order, which the (H_sigma) radii (1e-11 relative) do not cover;
  Q3  (H_sigma): the J dependence of the node files, d1 = |s(J1000) - s(J1250)| against d2 = |s(J1250) - s(J1500)| for
      k = 5..19 (the J1000 files are at 960 bits), and at w_inf the precision dependence |s(960) - s(1280)| at J 1250,
      each against the rule's radius (measurements, no pass criterion);
  Q4  (H_T): the resolution of T1, the (H_sigma) uncertainty of g_23, g_24 at w_inf (the rule's radii for m <= 22,
      10 x (J spread + fit step) for m = 23, 24) against the bound, and the calibration ratio
      |g_k| Gamma(k + b) / (C r^k) for k = 4..24 at w_inf.

    python3 entire_cert_omega_probe.py         exit 1 if Q1 or Q2 fails or a control does not fire
"""
import contextlib
import io
import json
import math
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
with contextlib.redirect_stdout(io.StringIO()):
    import entire_cert_omega as EO                  # noqa: E402
from flint import acb, arb                          # noqa: E402

AMP = EO.AMP
ok_all = True


def say(name, ok, msg):
    global ok_all
    ok_all = ok_all and ok
    print(f"  {'PASS' if ok else 'FAIL'}  {name}: {msg}")


def q1():
    ts = [arb(-1), arb(0), arb(1)]
    M = arb("0.05").exp() / 5
    w15 = 16 * 15 * 14
    worst, worst_mut = [0.0] * 3, [0.0] * 3
    with mp.workdps(40):
        for t in ("-0.9", "-0.5", "-0.01", "0.01", "0.5", "0.9"):
            for d in ("0", "0.01", "0.03", "0.045"):
                tm, dm = mp.mpf(t), mp.mpf(d)
                ex = mp.exp(dm)
                om, dom = (tm + 1) * tm * (tm - 1), 3 * tm * tm - 1
                E = ex * om / (w15 * (15 - tm))
                Et = ex / w15 * (dom / (15 - tm) + om / (15 - tm) ** 2)
                b = EO.hermite(M, ts, acb(arb(t)), arb(d))
                for n, (tr, bd) in enumerate(zip((E, Et, E), b)):
                    v = float(abs(tr) / mp.mpf(float(bd)))
                    worst[n] = max(worst[n], v)
                    worst_mut[n] = max(worst_mut[n], 30 * v)
    say("Q1", max(worst) < 1, f"entire_cert_omega.hermite dominates the exact remainder of e^(x - x_c)/(15 - t): largest"
                              f" |true|/bound for E, dE/dt, dE/dx {worst[0]:.3g}, {worst[1]:.3g}, {worst[2]:.3g}")
    say("Q1 control", max(worst_mut) > 1, f"with the bounds / 30 the largest ratio is {max(worst_mut):.3g} > 1")


def planted_model(mut=False):
    P = EO.Planted()
    with contextlib.redirect_stdout(io.StringIO()):
        D = EO.planted_data(P)
    nodes = D["nodes"]
    if mut:
        nodes[0]["mid"][11] = nodes[0]["mid"][11] * (1 + arb("1e-9"))
    kb = EO.kbar_rule(nodes[1], EO.K_MAIN)
    Ac, wc = EO.centre_of(nodes, kb)
    xc = Ac * Ac
    HTx = {"C": arb(EO.up(float((1 + max(P.c(nd["t"]).abs_upper() for nd in nodes)).upper()), 6)),
           "r": arb(EO.up(max(float(max((P.k1(nd["t"]) - kb).abs_upper(), (P.k2(nd["t"]) - kb).abs_upper()).upper())
                              for nd in nodes), 6)), "b": arb(1), "K": EO.K_MAIN}
    Mx = EO.torus_bound(P, kb, xc)
    return P, nodes, kb, Ac, wc, xc, EO.Model(nodes, kb, HTx, Mx, xc), HTx, Mx


def mp_planted():
    k1 = lambda t: mp.mpc("1.30", "1.05") + mp.mpf("0.004") * t / (1 - t / 40)
    k2 = lambda t: mp.mpc("0.72", "0.20") + mp.mpf("0.003") * t
    xi = lambda t: 7.4 + mp.mpc("0.0004", "-0.077") * (t - mp.mpf("0.0003"))
    c = lambda t: -mp.exp((k1(t) - k2(t)) * xi(t))
    return lambda x, t, kb: mp.exp((k1(t) - kb) * x) + c(t) * mp.exp((k2(t) - kb) * x)


def inside(z, v):
    """the acb ball z contains the 50-digit decimal of the mpc v"""
    return bool(z.real.contains(arb(mp.nstr(v.real, 50)))) and bool(z.imag.contains(arb(mp.nstr(v.imag, 50))))


def q2(mut=False):
    P, nodes, kb, Ac, wc, xc, model, HTx, Mx = planted_model(mut)
    G = mp_planted()
    okn, okb, n = True, True, 0
    with mp.workdps(60):
        kbm = mp.mpc(kb.real.mid().str(40, radius=False), kb.imag.mid().str(40, radius=False))
        Acm, wcm = mp.mpf(Ac.mid().str(40, radius=False)), mp.mpf(wc.mid().str(40, radius=False))
        for i, nd in enumerate(model.nodes):
            t = mp.mpf(nd["t"].mid().str(40, radius=False))
            for dx in ("0", "0.04", "-0.04"):
                x = Acm ** 2 + mp.mpf(dx)
                xa = acb(arb(mp.nstr(x, 50)))
                N, Np = model.nodeval(i, xa), model.nodeval(i, xa, True)
                okn = okn and inside(N, G(x, t, kbm)) and inside(Np, mp.diff(lambda s: G(s, t, kbm), x))
        for da in (-1, 0, 1):
            for dw in (-1, 0, 1):
                A, w = Acm + da * mp.mpf("0.9e-4"), wcm + dw * mp.mpf("0.9e-4")
                f = lambda a, ww: G(a * a, (ww - 1) * 100, kbm)
                g0, gA, gw = model.enclose(arb(mp.nstr(A, 50)), arb(mp.nstr(w, 50)))
                for z, v in ((g0, f(A, w)), (gA, mp.diff(lambda a: f(a, w), A)), (gw, mp.diff(lambda ww: f(A, ww), w))):
                    okb = okb and inside(z, v)
                    n += 1
    if mut:
        say("Q2 control", not (okn and okb), "with sigma_11 at the 0.99 node scaled by 1 + 1e-9 the enclosures miss the"
                                             " exact values" if not (okn and okb) else "the enclosures still contain them")
    else:
        say("Q2", okn and okb, f"entire_cert_omega.Model with the planted P4 constants (C {HTx['C'].str(5)}, r "
                               f"{HTx['r'].str(5)}, b 1, M {Mx.str(4)}): node enclosures {'contain' if okn else 'MISS'}"
                               f" the exact G, dG/dx; box enclosures {'contain' if okb else 'MISS'} the exact G, dG/dA,"
                               f" dG/dw ({n} values)")


def strs(fn):
    return json.load(open(os.path.join(AMP, fn)))["sigma_str"]


def mpc(p):
    return mp.mpc(mp.mpf(p[0]), mp.mpf(p[1]))


def q3(rads):
    """the J and precision dependence of the node files against the rule's radii"""
    print("Q3  (H_sigma): d1 = |s(J1000, 960 bits) - s(J1250)|, d2 = |s(J1250) - s(J1500)| (1280 bits), rad the rule's")
    print("    wf    k   d1/|s|     d2/|s|     rad/|s|    d1/d2      d2/rad")
    rev, worst = [], 0.0
    with mp.workdps(40):
        for wf in (0.99, 1.0, 1.01):
            s10, s12, s15 = strs(EO.A1[wf]), strs(EO.MAIN[wf]), strs(EO.J15[wf])
            for k in range(5, 20):
                a, b, c = mpc(s10[k]), mpc(s12[k]), mpc(s15[k])
                d1, d2, rad = abs(a - b), abs(b - c), mp.mpf(rads[wf][k])
                worst = max(worst, float(d2 / rad))
                rho = float(d1 / d2) if d2 else float("inf")
                if rho < 1:
                    rev.append((wf, k))
                print(f"    {wf:<5} {k:3d}  {float(d1 / abs(b)):.2e}   {float(d2 / abs(b)):.2e}   {float(rad / abs(b)):.2e}"
                      f"   {rho:9.3g}  {float(d2 / rad):.3g}")
        print(f"    largest d2/rad {worst:.3g}; orders with d1 < d2 (J1250 -> J1500 larger than J1000 -> J1250): "
              + ", ".join(f"wf {w} k {k}" for w, k in rev))
        p960, p1280 = strs("scan39J1250p960/sigF_w1.0000_K39_J1250_p960.json"), strs(EO.MAIN[1.0])
        rows = []
        for k in range(5, 20):
            d = abs(mpc(p960[k]) - mpc(p1280[k]))
            rows.append((k, float(d / abs(mpc(p1280[k]))), float(d / mp.mpf(rads[1.0][k]))))
        print("    at w_inf and J 1250, |s(960 bits) - s(1280 bits)| / |s| and / rad, where nonzero: "
              + "; ".join(f"k {k}: {v:.2e}, {u:.3g}" for k, v, u in rows if v > 0))
        e960 = json.load(open(os.path.join(AMP, "scan39J1250p960/sigF_w1.0000_K39_J1250_p960.json")))["sigma_err"]
        print("    the 960-bit file's stored sigma_err / |s| there: "
              + "; ".join(f"k {k}: {float(e960[k] / abs(mpc(p1280[k]))):.3g}" for k, v, u in rows if v > 0))


def q4(rads):
    kb = acb("1.05123", "0.320662")
    C, r, b = arb("46.8"), arb("0.89"), arb("4.79")
    r12 = json.load(open(os.path.join(AMP, EO.K49["J1250"])))
    s12, s15 = strs(EO.K49["J1250"]), strs(EO.K49["J1500"])
    a1 = EO.SEF.a1_of(json.load(open(os.path.join(AMP, EO.A1[1.0]))))
    with mp.workdps(40):
        rad = [mp.mpf(x) for x in rads[1.0]]
        for m in (23, 24):
            step = mp.mpf(r12["fit_info"][f"{2 * m + 1}_1"][1]) / a1
            rad.append(10 * (step + abs(mpc(s12[m]) - mpc(s15[m]))))
        sig = [acb(arb(p[0]), arb(p[1])) for p in s12]
        g = EO.gcoef(sig, kb, 24)
        kbabs = abs(mp.mpc("1.05123", "0.320662"))
        print("Q4  (H_T) at w_inf (K 49, J 1250): |g_k| / bound, its (H_sigma) uncertainty / bound, and the calibration"
              " ratio")
        rows = []
        for k in range(4, 25):
            bound = C * r ** k / (arb(k) + b).gamma()
            dg = sum(rad[m] * kbabs ** (k - m) / mp.factorial(k - m) for m in range(k + 1))
            v = float(g[k].abs_upper() / bound)
            u = float(dg / mp.mpf(float(bound)))
            rows.append((k, v, u))
        print("    " + "  ".join(f"k {k}: {v:.3g} (+- {u:.2g})" for k, v, u in rows))
        b23 = C * r ** 23 / (arb(23) + b).gamma()
        print(f"    the bound at k = 23 is {b23.str(4)}; the holdT control (sigma_23 x (1 + 1e-6)) moves g_23 by "
              f"{float(sig[23].abs_upper() * arb('1e-6') / b23):.3g} times it")


def main():
    print(f"entire_cert_omega_probe; python-flint {__import__('flint').__version__}, FLINT "
          f"{__import__('flint').__FLINT_VERSION__}, mpmath {mp.__version__}")
    q1()
    q2()
    q2(mut=True)
    with contextlib.redirect_stdout(io.StringIO()):
        D = EO.real_data()
    rads = {nd["wf"]: [nd["rad"][k].str(5, radius=False) for k in range(EO.K_MAIN + 1)] for nd in D["nodes"]}
    q3(rads)
    q4(rads)
    print("ALL PASS" if ok_all else "NOT all pass")
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
