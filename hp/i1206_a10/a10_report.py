#!/usr/bin/env python3
"""#1206 Amendment 10, step 3: the tables of the real fits (a10_real.py's JSONs) -> CSVs and report.md, and the registered verdict.

    python3 a10_report.py [--dir ../a10/real] [--forms P,Pinf,R2]
Chosen form: the smallest RMS of r over the 118 (leave-one-out at K 48, spread = K 56 - K 48), the fewer coefficients on a tie.
Main moves from A7 to it only if |r| <= 3 at >= 95% of the 118 and both held-out bars (max |z| <= 3.5, at K 48) pass.
"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
arg = lambda k, d: sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d  # noqa: E731
DIR = arg("--dir", os.path.join(HERE, "..", "a10", "real"))
FORMS = arg("--forms", "P,Pinf,R2").split(",")
NCOEF = {"P": 49, "Pinf": 49, "R2": 49}          # coefficients at K 48 (R(m): K + 1 in all)
A8_LOO_RANGE = (1.5e-18, 1.8e-16)                # A8's leave-one-out misses at D 74 to 130 (the task's text)
RLAB = ["3.02-3.5", "3.5-8", "8-74", "74-216", "216+", "3.1-3.5"]


def w(name, header, rows):
    with open(os.path.join(DIR, name), "w", newline="") as f:
        c = csv.writer(f)
        c.writerow(header)
        c.writerows(rows)


def main():
    J = {f: json.load(open(os.path.join(DIR, f"real_{f}.json"))) for f in FORMS if os.path.exists(os.path.join(DIR, f"real_{f}.json"))}
    forms = [f for f in FORMS if f in J]
    md = []
    # fits on all rows
    rows = []
    for f in forms:
        for K in (48, 56):
            i = J[f][f"K{K}"]
            rows.append([f, K, i["rows"], i["steps"], i["converged"], f"{i['rel']:.2e}" if i["rel"] is not None else "", f"{i['chi2_per_dof']:.4f}",
                         f"{i['max_abs_r_over_sigma']:.3f}", i["Delta_inf"], f"{i['Delta_inf_minus_ladder']:.3e}", f"{i['Qmin']:.4g}", i["Q_sign_changes"]])
    w("real_fits.csv", ["form", "K", "rows", "sk_steps", "sk_converged", "sk_rel_last", "chi2_per_dof", "max_abs_r_over_sigma", "Delta_inf",
                        "Delta_inf_minus_ladder", "Qmin", "Q_sign_changes"], rows)
    md += ["### Fits on all rows", "", "| form | K | rows | SK steps | converged | last rel change | chi2/dof | max r/sigma | Δ∞ − ladder | min Q |", "|---|---|---|---|---|---|---|---|---|---|"]
    md += [f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} | {r[4]} | {r[5]} | {r[6]} | {r[7]} | {r[9]} | {r[10]} |" for r in rows]
    # leave-one-out
    lrows, md_l = [], ["", "### Leave-one-out over the 118 (K 48 prediction, spread = K 56 − K 48)", "",
                       "| form | RMS r | frac of 118 with abs r ≤ 3 | max abs miss | max abs miss D 74–130 | median abs miss D 74–130 | A8's low end ÷ max (D 74–130) | non-converged K 48 fits |",
                       "|---|---|---|---|---|---|---|---|"]
    stats = {}
    for f in forms:
        loo = J[f]["loo"]
        Dd = np.array([float(x["D"]) for x in loo])
        miss = np.array([abs(x["pred48"]) for x in loo])
        r = np.array([x["r"] for x in loo])
        k = (Dd >= 74) & (Dd <= 130)
        s = J[f]["loo_summary"]
        mx = float(np.nanmax(miss[k]))
        stats[f] = dict(rms=s["rms_r"], frac=s["frac_abs_r_le_3"], mx=mx)
        lrows.append([f, s["rms_r"], s["frac_abs_r_le_3"], s["max_abs_miss"], mx, float(np.nanmedian(miss[k])), A8_LOO_RANGE[0] / mx, len(loo) - s["n_conv48"]])
        md_l.append(f"| {f} | {s['rms_r']:.3f} | {s['frac_abs_r_le_3']:.3f} ({int(round(s['frac_abs_r_le_3'] * 118))}/118) | {s['max_abs_miss']:.2e} | {mx:.2e} | "
                    f"{float(np.nanmedian(miss[k])):.2e} | {A8_LOO_RANGE[0] / mx:.3g} | {len(loo) - s['n_conv48']} |")
    w("real_loo_summary.csv", ["form", "rms_r", "frac_abs_r_le_3", "max_abs_miss", "max_abs_miss_D74_130", "median_abs_miss_D74_130", "A8_low_end_over_max", "nonconv48"], lrows)
    md += md_l
    # held-out bars
    hrows = []
    md += ["", "### Held-out bars (fit on the fit rows only; bar max abs z ≤ 3.5)", "", "| form | K | H_t max z | at D | H_d max z | at D | passes |", "|---|---|---|---|---|---|---|"]
    for f in forms:
        for K in (48, 56):
            i = J[f][f"K{K}"]
            ok = i["Ht"]["max_abs_z"] <= 3.5 and i["Hd"]["max_abs_z"] <= 3.5
            hrows.append([f, K, i["Ht"]["max_abs_z"], i["Ht"]["at_D"], i["Hd"]["max_abs_z"], i["Hd"]["at_D"], ok])
            md.append(f"| {f} | {K} | {i['Ht']['max_abs_z']:.3f} | {i['Ht']['at_D']} | {i['Hd']['max_abs_z']:.3f} | {i['Hd']['at_D']} | {ok} |")
    w("real_heldout.csv", ["form", "K", "Ht_max_z", "Ht_at_D", "Hd_max_z", "Hd_at_D", "pass"], hrows)
    # low-D scores
    prow = []
    md += ["", "### Low-D solves (scored, not blind; miss = fit − solve; spread = K 56 − K 48 at that D; z = miss / sqrt(σ_solve² + sd_fit²))", "",
           "| form | D | M | solve source | σ_solve | miss K 48 | spread | miss/spread | sd_fit K 48 | z |", "|---|---|---|---|---|---|---|---|---|---|"]
    for f in forms:
        for a, b in zip(J[f]["K48"]["low"], J[f]["K56"]["low"]):
            sp = b["fit"] - a["fit"]
            z = a["fit"] / np.hypot(a["sigma_solve"], a["sd_fit"])
            prow.append([f, a["D"], a["M"], a["source"], a["sigma_solve"], a["fit"], sp, a["fit"] / abs(sp) if sp else float("inf"), a["sd_fit"], z])
            md.append(f"| {f} | {a['D']} | {a['M']} | {a['source']} | {a['sigma_solve']:.3e} | {a['fit']:.3e} | {sp:.3e} | {a['fit'] / abs(sp) if sp else float('inf'):.2f} | "
                      f"{a['sd_fit']:.2e} | {z:.2f} |")
    w("real_lowD_scores.csv", ["form", "D", "M", "source", "sigma_solve", "miss48", "spread", "miss_over_spread", "sd_fit48", "z"], prow)
    # residuals by D range
    rr = []
    md += ["", "### |residual|/σ by D range, fit on all rows (half-open ranges [lo, hi); cover = fraction of the rows with |K 48 − data| ≤ 3 |K 56 − K 48|, K 48 only)", "",
           "| form | K | range | rows | max | median | rows > 3 | cover |", "|---|---|---|---|---|---|---|---|"]
    a8p = os.path.join(DIR, "range_A8.json")
    srcs = [(f, K, J[f][f"K{K}"]["by_range"]) for f in forms for K in (48, 56)]
    if os.path.exists(a8p):
        a8 = json.load(open(a8p))
        srcs += [("A8 published", K, a8[f"K{K}"]) for K in (48, 56)]
    for f, K, st in srcs:
        for lab, x in zip(RLAB, st):
            cv = x.get("cover_frac")
            rr.append([f, K, lab, x["n"], x["max"], x["median"], x["n_gt3"], "" if cv is None else cv])
            md.append(f"| {f} | {K} | {lab} | {x['n']} | {x['max']:.3g} | {x['median']:.3g} | {x['n_gt3']} | {'' if cv is None else format(cv, '.3f')} |")
    w("real_range_residuals.csv", ["form", "K", "range", "n", "max_abs_r", "median_abs_r", "n_gt3", "cover_frac_K48"], rr)
    holds = {f: [x for x in J[f]["K48"]["by_range"]][5] for f in forms}
    md += ["", "Rows at D 3.1 to 3.5 held (max |residual|/σ ≤ 3): " + ", ".join(
        f"{f} K {K}: {'yes' if J[f][f'K{K}']['by_range'][5]['max'] <= 3 else 'no'} (max {J[f][f'K{K}']['by_range'][5]['max']:.3g}, {J[f][f'K{K}']['by_range'][5]['n_gt3']}/{J[f][f'K{K}']['by_range'][5]['n']} above 3)"
        for f in forms for K in (48, 56))]
    # choice and verdict
    if forms:
        best = min(forms, key=lambda f: (round(stats[f]["rms"], 12), NCOEF[f]))
        i48 = J[best]["K48"]
        ok_loo = stats[best]["frac"] >= 0.95
        ok_h = i48["Ht"]["max_abs_z"] <= 3.5 and i48["Hd"]["max_abs_z"] <= 3.5
        md += ["", f"### Verdict by the registered rule", "", f"Chosen form: **{best}** (RMS r {stats[best]['rms']:.3f}; " +
               ", ".join(f"{f} {stats[f]['rms']:.3f}" for f in forms) + ").",
               f"|r| ≤ 3 at {stats[best]['frac'] * 100:.1f}% of the 118 (rule ≥ 95%): {'pass' if ok_loo else 'FAIL'}. Held-out bars at K 48: H_t {i48['Ht']['max_abs_z']:.2f}, "
               f"H_d {i48['Hd']['max_abs_z']:.2f} (bar 3.5): {'pass' if ok_h else 'FAIL'}.",
               f"**Main {'moves from A7 to ' + best if ok_loo and ok_h else 'stays on A7'}.**"]
    open(os.path.join(DIR, "report.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
