#!/usr/bin/env python3
"""#668 step 1: the controls of the frozen E6 run (plants mutations on D1-D5, the real series, its mutations) as two CSVs.

    python3 step1_csv.py STEP1DIR [--mutate=c3bar]

Reads STEP1DIR/plants_mutate_{unweighted,err_reversed,noise1000,err_flat}.json, real.json, real_mutate_*.json and
e6_scale_check*.csv (written by pade_farend_w.py and e6_scale_check.py). Writes STEP1DIR/step1_controls.csv (one row per
control: what it must do, what it did, verdict) and STEP1DIR/step1_real_members.csv (one row per member of the gate on
each real series: degrees, equations in surplus nu, chi2, chi2/nu, counted). The C1 and C3 failure lists are recomputed
from the stored errors and noises with the frozen bars 0.02 and 0.01 and must equal the stored verdicts (exit 1 otherwise);
--mutate=c3bar moves the C3 bar to 0.05 and must therefore exit 1. Reads numbers only; nothing is estimated here.
"""
import csv
import glob
import json
import os
import sys

C1, C3 = 0.02, 0.01
GATE, MIN_COUNTED = 10.0, 3


def num(x):
    return float("inf") if x is None else float(x)          # "inf" is stored as a string


def plants(dirn, mut, c3):
    d = json.load(open(os.path.join(dirn, f"plants_mutate_{mut}.json")))
    P, v = d["plants"], d["verdict"]
    c1f = [n for n in P if not num(P[n]["error"]) <= C1]
    c3f = [n for n in P if not num(P[n]["noise"]) <= c3]
    same = sorted(c1f) == sorted(v["C1_fail"]) and sorted(c3f) == sorted(v["C3_fail"])
    return P, c1f, c3f, same


def main(argv):
    dirn = [a for a in argv if not a.startswith("--")][0]
    mut = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    c3 = 0.05 if mut == "c3bar" else C3
    rows, ok = [], True
    for m, rule in (("unweighted", "must fail C1 or C3 on D1-D5"), ("err_reversed", "must fail C1 or C3 on D1-D5"),
                    ("noise1000", "must fail C3 on D1-D5"), ("err_flat", "reported, not judged")):
        P, c1f, c3f, same = plants(dirn, m, c3)
        ok &= same
        fired = bool(c3f) if m == "noise1000" else bool(c1f or c3f)
        verdict = "OK" if fired else "BAD"
        if m == "err_flat":
            verdict = "reported"
        worst = max(P, key=lambda n: num(P[n]["noise"]))
        rows.append(dict(control=f"plants --mutate={m}", rule=rule, plants=len(P), c1_fail=";".join(c1f), c3_fail=";".join(c3f),
                         max_error=max(num(P[n]["error"]) for n in P), max_noise=num(P[worst]["noise"]), verdict=verdict,
                         note="fired" if fired and m != "err_flat" else ("did not fire" if m != "err_flat" else "")))
    real = json.load(open(os.path.join(dirn, "real.json")))["real"]
    members = []
    est = []
    for lab, nodes in real.items():
        for wf, r in nodes.items():
            counted = [g for g in r["members"] if g["counted"] and g["t"] is not None and g["nu"] >= 3]
            est.append(f"{lab} wf {wf}: " + ("no estimate" if r["estimate"] is None else f"estimate {r['estimate']}"))
            for g in r["members"]:
                members.append(dict(series=lab, wf=wf, degs="/".join(str(x) for x in g["degs"]), lp=g["lp"], nu=g["nu"],
                                    chi2=g["chi2"], chi2_over_nu=(g["chi2"] / g["nu"] if g["chi2"] is not None and g["nu"] else ""),
                                    counted=int(g["counted"]), t_re=g["t"][0] if g["t"] else "", t_im=g["t"][1] if g["t"] else ""))
            r["_n"] = len(counted)
    n_est = sum(1 for lab in real.values() for r in lab.values() if r["estimate"] is not None)
    at_inf = [real[lab]["1.0"]["_n"] for lab in real]
    rows.append(dict(control="real, the four (series, node) points", rule="prediction: no estimate at omega_inf (fewer than 3 counted "
                     "members with nu >= 3); fails if one comes out", plants="", max_error="", max_noise="",
                     verdict="OK (held)" if all(real[lab]["1.0"]["estimate"] is None for lab in real) else "BAD",
                     note="; ".join(est) + f"; counted members with nu >= 3 at omega_inf: {at_inf}"))
    for m in ("scale1.03", "sigma7"):
        j = json.load(open(os.path.join(dirn, f"real_mutate_{m}.json")))
        none = all(r["estimate"] is None for lab in j["real"].values() for r in lab.values())
        rows.append(dict(control=f"real --mutate={m}", rule="1.03 x estimate within 1e-6, moved by more than 0.03" if m == "scale1.03"
                         else "reported, not judged", plants="", max_error="", max_noise="",
                         verdict="not evaluable" if none else "?", note="no estimate at any point, so there is nothing to "
                         + ("scale" if m == "scale1.03" else "compare") + "; the script's comparison then fails with a TypeError "
                         "(complex of None)"))
    for f, mutname in (("e6_scale_check.csv", ""), ("e6_scale_check_mutate_abs_window.csv", "abs_window")):
        sc = list(csv.DictReader(open(os.path.join(dirn, f))))
        bad = [f"{r['plant']} c {r['c']}" for r in sc if r["passed"] != "True"]
        verdict = ("OK" if not bad else "BAD") if not mutname else ("OK" if bad else "BAD")
        rows.append(dict(control="e6_scale_check" + (f" --mutate={mutname}" if mutname else ""),
                         rule="E6 on D1-D5, c = 1.03 and 1.9: c x estimate within 1e-6, moved" if not mutname else "must fail (the window not scaled)",
                         plants=len({r["plant"] for r in sc}), c1_fail="", c3_fail="", max_error="", max_noise="", verdict=verdict,
                         note=f"{len(bad)} of {len(sc)} rows fail" + (": " + "; ".join(bad) if bad else "")))
    keys = ["control", "rule", "plants", "c1_fail", "c3_fail", "max_error", "max_noise", "verdict", "note"]
    for name, rr, kk in (("step1_controls.csv", rows, keys), ("step1_real_members.csv", members, list(members[0]))):
        with open(os.path.join(dirn, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=kk)
            w.writeheader()
            w.writerows(rr)
        print(f"{name}: {len(rr)} rows")
    for r in rows:
        print(f"{r['verdict']:14s} {r['control']:36s} {r['note'][:110]}")
    print(f"recomputed C1/C3 lists {'equal' if ok else 'DIFFER from'} the stored verdicts (mutate {mut})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
