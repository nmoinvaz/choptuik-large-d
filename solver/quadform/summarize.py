#!/usr/bin/env python3
"""The tables of notes/QUADRATIC_FORMULA.md from solver/quadform/data/*.json (the outputs of algfit.py and formula.py).

    cd solver/quadform && python3 summarize.py [--dir=data/table_459180e6]
    cd solver/quadform && python3 summarize.py --note [--dir=data/table_459180e6]

--dir is the folder of A_*.json, B_*.json, C_*.json and cut_compare.json to read (default data/, the table of the day;
data/table_459180e6/ holds the files made on the table of 18 November). The formula_q*.json files are always data/'s.
--note prints the tables of notes/QUADRATIC_FORMULA.md section 4 (A, B, C) and the 11-constant tables of section 5 in the
note's own format, from --dir (check_numbers.py reads each printed line in the note).
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SUP = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")
RESULTS = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--dir=")), "data")
SETS = ["real", "T_cut", "T_pow", "T_pole", "T_pole7"]


def load(name, folder=None):
    p = os.path.join(HERE, folder or RESULTS, name)
    return json.load(open(p)) if os.path.exists(p) else None


def table_A():
    print("A. rational against quadratic at equal constants, fitted on 4 <= D <= 30.2; score = largest |miss| on "
          "30.2 < D <= 245.64\n")
    print("| points | weights | N | rational | score | quadratic | score | ratio | pass A |")
    print("|---|---|---|---|---|---|---|---|---|")
    for s in SETS + ["real_before_amendment", "real_mutate_root", "real_mutate_shift"]:
        d = load(f"A_{s}.json")
        if not d:
            continue
        for wt in ("sigma", "uniform"):
            for N in (9, 11, 13):
                v = d["verdicts"][f"{wt}:N{N}"]
                last = ("yes" if d["pass_A"] else "no") if (wt, N) == ("uniform", 13) else ""
                print(f"| {s} | {wt} | {N} | {v['rational']} | {v['rational_score']:.1e} | {v['quadratic']} | "
                      f"{v['quadratic_score']:.1e} | {v['ratio']:.3g} | {last} |")
    print()


def table_B():
    print("B. quadratic forms on all points 3.04 <= D <= 245.64 (18 forms, N = 11 to 25)\n")
    print("| points | accepted | with branch points at 3 and -7 (frozen rule) | upper branch point, accepted | "
          "post hoc: forms with a real branch point in 2.9 < D < 3.04 | its range | Delta there, range | "
          "Delta_inf, accepted |")
    print("|---|---|---|---|---|---|---|---|")
    for s in SETS:
        d = load(f"B_{s}.json")
        if not d:
            continue
        acc = [r for r in d["rows"] if r["accepted"]]
        up = [r for r in d["rows"] if r["bp_upper"] is not None and 2.9 < r["bp_upper"] < 3.04]
        rng = f"{min(r['bp_upper'] for r in up):.4f} to {max(r['bp_upper'] for r in up):.4f}" if up else ""
        dl = [r["delta_at_upper"] for r in up if r.get("delta_at_upper") is not None]
        drng = f"{min(dl):.3f} to {max(dl):.3f}" if dl else ""
        print(f"| {s} | {len(acc)} of {len(d['rows'])} | {d['hit_cut']} | "
              f"{', '.join('%.4f' % r['bp_upper'] for r in acc if r['bp_upper'] is not None)} | {len(up)} of {len(d['rows'])} | "
              f"{rng} | {drng} | {', '.join(r['dinf'][:14] for r in acc)} |")
    print()
    d = load("B_real.json")
    if d:
        print("B, real points, every form:\n")
        print("| N | form | chi2/dof | max miss/sigma | defect | upper branch point | Delta there | Delta_inf |")
        print("|---|---|---|---|---|---|---|---|")
        for r in d["rows"]:
            up = f"{r['bp_upper']:.5f}" if r["bp_upper"] is not None else ""
            du = f"{r['delta_at_upper']:.4f}" if r.get("delta_at_upper") is not None else ""
            print(f"| {r['N']} | {r['form']} | {r['chi2dof']:.3g} | {r['max_over_sigma']:.3g} | "
                  f"{'yes' if r['defect'] else 'no'} | {up} | {du} | {r['dinf'][:14]} |")
        print()


def table_C():
    print("C. all points 3.04 <= D <= 67.77: the smallest N within 3.47 sigma at every point, and (post hoc) the "
          "smallest N with chi2/dof <= 4 and no defect\n")
    print("| points | class | first N within 3.47 sigma | first N with chi2/dof <= 4 | its form, chi2/dof, max miss/sigma |")
    print("|---|---|---|---|---|")
    for s in SETS:
        d = load(f"C_{s}.json")
        if not d:
            continue
        for cls in ("quadratic", "rational"):
            f = d["first"].get(cls)
            good = [r for r in d["rows"] if r["cls"] == cls and r["ok"] and not r["defect"] and r["chi2dof"] <= 4]
            g = min(good, key=lambda r: (r["N"], r["chi2dof"])) if good else None
            nmax = max((r["N"] for r in d["rows"] if r["cls"] == cls), default=0)
            print(f"| {s} | {cls} | {f['N'] if f else 'none to N = %d' % nmax} | {g['N'] if g else 'none to N = %d' % nmax} | "
                  f"{(g['form'] + ', %.3g, %.3g' % (g['chi2dof'], g['max_over_sigma'])) if g else ''} |")
    print()


def table_F():
    for name in sorted(f for f in os.listdir(os.path.join(HERE, "data")) if f.startswith("formula_q")):
        F = load(name, "data")
        print(f"{name}: degrees (p, q, r) = {tuple(F['degrees_pqr'])}, {F['n_const']} constants, fitted on D "
              f"{F['fitted_on'][0]:g} to {F['fitted_on'][1]:g} ({F['weights']} weights), Delta_inf {F['Delta_inf']}, "
              f"real branch points at D = {', '.join('%.4f' % v for v in F['real_branch_points_D'])}\n")
        keys = list(F["max_miss_by_range"])
        rngs = list(F["max_miss_f64"])
        print("| D | " + " | ".join(keys) + " | the same quadratic in float64 |")
        print("|---|" + "---|" * (len(keys) + 1))
        for r in rngs:
            print(f"| {r} | " + " | ".join(f"{F['max_miss_by_range'][k].get(r, float('nan')):.1e}" for k in keys) +
                  f" | {F['max_miss_f64'][r]:.1e} |")
        print()
        for k in ("P", "Q", "R"):
            print(f"  {k}: " + ", ".join(F[k]))
        print(f"  sign: {F['sign']}\n")


def table_dinf():
    root = os.path.join(HERE, "..", "..")
    truth = {"T_cut": float(json.load(open(os.path.join(root, "hp", "data", "formula_cut.json")))["Delta_inf"]),
             "T_pow": 1.6438937, "T_pole7": 1.6438937,
             "T_pole": float(json.load(open(os.path.join(root, "solver", "data", "formula_coefficients.json")))["a"][0])}
    print("Delta_inf of the forms of B with chi2/dof <= 4 (defect or not), against the plants' limits (post hoc)\n")
    print("| points | forms | largest miss of the limit | Delta_inf, lowest to highest |")
    print("|---|---|---|---|")
    for s in SETS:
        d = load(f"B_{s}.json")
        if not d:
            continue
        v = [float(r["dinf"]) for r in d["rows"] if r["chi2dof"] <= 4]
        miss = f"{max(abs(x - truth[s]) for x in v):.1e}" if s in truth and v else ""
        print(f"| {s} | {len(v)} | {miss} | {min(v):.12f} to {max(v):.12f} |" if v else f"| {s} | 0 | | |")
    d = load("B_real.json")
    v = [float(r["dinf"]) for r in d["rows"] if r["N"] >= 21]
    print(f"\nreal, the {len(v)} forms with N >= 21: Delta_inf {min(v):.12f} to {max(v):.12f}\n")
    c = load("cut_compare.json")
    if c:
        print("the cut-plane series and the 24-constant quadratic on the same points to D 67.77, then on unseen points\n")
        print("| formula | constants | chi2/dof | max miss/sigma | unseen 67.77-130 | unseen 130-245.64 |")
        print("|---|---|---|---|---|---|")
        for r in c["rows"]:
            h = list(r["held"].values())
            print(f"| {r['name']} | {r['n_const']} | {r['chi2dof']:.3g} | {r['max_over_sigma']:.3g} | {h[0]['max_miss']:.1e} | "
                  f"{h[1]['max_miss']:.1e} ({h[1]['max_over_sigma']:.2g} sigma) |")
        print()
        for k, v in c["quadratic_unseen_by_kind"].items():
            print(f"  unseen {k}: {v['n']} rows, max miss {v['max_miss']:.1e}, {v['over_5_sigma']} beyond 5 sigma "
                  f"(D {v['over_5_sigma_D'][0]} to {v['over_5_sigma_D'][1]})")
        print()
        for k, v in c.get("quadratic_fit_by_range", {}).items():
            print(f"  fitted {k}: {v['n']} points, {v['over_5_sigma']} beyond 5 sigma {v['over_5_sigma_range']}, worst "
                  f"{v['max_over_sigma']:.3g} sigma at D {v['max_over_sigma_at']}, largest miss {v['max_miss']:.2e} at D "
                  f"{v['max_miss_at']}, err {v['err_range'][0]:.1e} to {v['err_range'][1]:.1e}")
        print()


# ---------------------------------------------------------------- the note's tables

def sci(x, d=2):
    """x to d significant digits as the note prints it: 6.0×10⁵"""
    m, e = f"{x:.{d - 1}e}".split("e")
    return f"{m}×10{str(int(e)).translate(SUP)}"


def ratio(x):
    """a ratio of scores to two figures: 20, 6.0, 0.12, 5×10⁻⁵"""
    return f"{x:.0f}" if x >= 9.95 else f"{x:.1f}" if x >= 0.995 else f"{x:.2g}" if x >= 0.01 else sci(x, 1)


EXPECT = {"T_cut": "yes", "T_pole": "no", "T_pole7": "no"}      # A's planted expectations (the note, section 2)


def note_A(folder):
    """the table of A: per set of points the rational and quadratic scores and their ratio (the real points), or the ratio, at N = 9, 11, 13"""
    out = ["| points | weights | N = 9: rational, quadratic, ratio | N = 11 | N = 13 | pass A |", "|---|---|---|---|---|---|"]
    for s in SETS:
        a = load(f"A_{s}.json", folder)
        v = a["verdicts"]
        same = all(v[f"sigma:N{N}"]["ratio"] == v[f"uniform:N{N}"]["ratio"] and v[f"sigma:N{N}"]["rational_score"] == v[f"uniform:N{N}"]["rational_score"] for N in (9, 11, 13))
        for lab, key in [("both", "uniform")] if same else [("1/σ", "sigma"), ("uniform", "uniform")]:
            cells = []
            for N in (9, 11, 13):
                x = v[f"{key}:N{N}"]
                cells.append(f"{sci(x['rational_score'])}, {sci(x['quadratic_score'])}, {ratio(x['ratio'])}" if s == "real" else ratio(x["ratio"]))
            if s != "real" and not same:
                cells[0] = "ratio " + cells[0]
            pa = "yes" if a["pass_A"] else "no"
            verdict = (f"**{pa}**" if pa == "yes" else pa) if s == "real" else f"{pa} (expected {EXPECT[s]})" if s in EXPECT else pa
            out.append(f"| {s} | {lab} | " + " | ".join(cells) + f" | {verdict if lab != '1/σ' else ''} |")
    return "\n".join(out)


def note_B(folder):
    """the table of B: accepted forms, the frozen rule, and the forms with a real branch point in 2.9 < D < 3.04"""
    out = ["| points | accepted (χ²/dof ≤ 4, no defect) | frozen rule: branch points at 3 and −7 | post hoc: forms with a real branch point in 2.9 < D < 3.04 | where |", "|---|---|---|---|---|"]
    names = {"real": "real", "T_cut": "T_cut (truth 3)", "T_pow": "T_pow (truth 3, exponent 0.3)", "T_pole": "T_pole (no singularity at 3)", "T_pole7": "T_pole7 (no singularity at 3)"}
    for s in SETS:
        b = load(f"B_{s}.json", folder)
        acc = [r for r in b["rows"] if r["accepted"]]
        up = [r for r in b["rows"] if r["bp_upper"] is not None and 2.9 < r["bp_upper"] < 3.04]
        where = f"{min(r['bp_upper'] for r in up):.4f} to {max(r['bp_upper'] for r in up):.4f}" if len(up) > 1 else (f"{up[0]['bp_upper']:.4f}" if up else "")
        out.append(f"| {names[s]} | {len(acc)} of {len(b['rows'])}{', ' + acc[0]['form'] if s == 'real' and len(acc) == 1 else ''} | {b['hit_cut']} | {len(up)} of {len(b['rows'])} | {where} |")
    return "\n".join(out)


def note_C(folder):
    """the table of C: the first N within 3.47 sigma and (post hoc) the first N with chi2/dof <= 4 and no defect, per class"""
    out = ["| points | class | first N within 3.47σ | post hoc: first N with χ²/dof ≤ 4, no defect |", "|---|---|---|---|"]
    for s in ["real", "T_cut", "T_pow", "T_pole7"]:
        c = load(f"C_{s}.json", folder)
        for cls in ("quadratic", "rational"):
            f = c["first"].get(cls)
            good = [r for r in c["rows"] if r["cls"] == cls and r["ok"] and not r["defect"] and r["chi2dof"] <= 4]
            gg = min(good, key=lambda r: (r["N"], r["chi2dof"])) if good else None
            nmax = max(r["N"] for r in c["rows"] if r["cls"] == cls)
            out.append(f"| {s} | {cls} | {str(f['N']) + ', ' + f['form'] if f else 'none to ' + str(nmax)} | "
                       + (f"{gg['N']}, {gg['form']}: {gg['max_over_sigma']:.3g}σ, χ²/dof {gg['chi2dof']:.3g}" if gg else f"none to {nmax}") + " |")
    return "\n".join(out)


def note_F11(name):
    """the largest miss by range of the README formula, the best rational and the best quadratic of data/<name> (an 11-constant fit)"""
    F = load(name, "data")
    keys = list(F["max_miss_by_range"])
    out = ["| D | README formula (11 constants, fitted on 4–30.2 on 2026-10-19) | best rational with 11 constants, [6/4] | quadratic (2, 2, 5) |", "|---|---|---|---|"]
    for r in ["4-8.25", "8.25-30.2", "30.2-67.77", "67.77-130", "130-245.64"]:
        out.append(f"| {r.replace('-', '–')} | " + " | ".join(sci(F["max_miss_by_range"][k][r]) for k in keys) + " |")
    return "\n".join(out)


def note_tables(folder):
    """every table of the note that this script prints, as one string per table, for the results in folder"""
    return {"A": note_A(folder), "B": note_B(folder), "C": note_C(folder)}


if __name__ == "__main__":
    if "--note" in sys.argv:
        for k, t in note_tables(RESULTS).items():
            print(f"{k}\n\n{t}\n")
        sys.exit(0)
    table_A()
    table_B()
    table_C()
    table_dinf()
    table_F()
