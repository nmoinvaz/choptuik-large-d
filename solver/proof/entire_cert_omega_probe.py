#!/usr/bin/env python3
"""Probes of entire_cert_omega.py for the review of #353 (proof/P5_cert_review.md). Unlike entire_cert_omega_check.py
this script imports the first code and reads its inputs. The review's probes Q1 (hermite() against an exact remainder)
and Q2 (Model against the planted function's exact values) are now checks of entire_cert_omega.py's planted stage, with
the mutations hermite and node11; this script keeps the two measurements, which have no pass criterion:

  Q3  (H_sigma): the J dependence of the node files, d1 = |s(J1000) - s(J1250)| against d2 = |s(J1250) - s(J1500)| for
      k = 5..19 (the J1000 files are at 960 bits), and at w_inf the precision dependence |s(960) - s(1280)| at J 1250,
      each against the rule's radius;
  Q4  (H_T): the resolution of T1, the (H_sigma) uncertainty of g_23, g_24 at w_inf (the rule's radii for m <= 22,
      10 x (J spread + fit step) for m = 23, 24) against the bound, and the calibration ratio
      |g_k| Gamma(k + b) / (C r^k) for k = 4..24 at w_inf.

    python3 entire_cert_omega_probe.py         measurements only, exit 0
"""
import contextlib
import io
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
with contextlib.redirect_stdout(io.StringIO()):
    import entire_cert_omega as EO                  # noqa: E402
from flint import acb, arb                          # noqa: E402

AMP = EO.AMP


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
    mp.mp.dps = EO.DPS
    print(f"entire_cert_omega_probe; python-flint {__import__('flint').__version__}, FLINT "
          f"{__import__('flint').__FLINT_VERSION__}, mpmath {mp.__version__}")
    with contextlib.redirect_stdout(io.StringIO()):
        D = EO.real_data()
    rads = {nd["wf"]: [nd["rad"][k].str(5, radius=False) for k in range(EO.K_MAIN + 1)] for nd in D["nodes"]}
    q3(rads)
    q4(rads)


if __name__ == "__main__":
    main()
