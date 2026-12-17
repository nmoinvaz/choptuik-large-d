#!/usr/bin/env python3
"""Which solution is critical for the Hirschmann-Eardley kappa-model: the numbers the README and the papers quote, from
the raw records of #95, #376 and #377 (matter/COMPLEX_CRITICAL.md, matter/CSS_STABILITY.md), to matter/css_critical.csv.

    python3 solver/matter/export_css_critical.py RAW [--out=FILE] [--check]

RAW is a clone of choptuik-large-d-raw. Rows (kind):
    kappa_c     the coupling where the CSS's oscillatory pair crosses Re lambda = 0, per D (I377-mac/crit.jsonl, two radii;
                D = inf: I377-mac/kcrit_inf.jsonl, two settings); value = mean, spread = largest |difference|
    pair_inf    the kappa = 0 CSS's oscillatory pair at D = inf (I376-mac/roots_k0.jsonl, every setting started near it)
    css_osc     the kappa = 0 CSS's pair at finite D and the winding of box C around it (I95-mac/css/boxes_k0.jsonl,
                unplanted, unmutated, R = 0.85 x_h): unstable when Re > 0 and the winding is 1
    imag        the real DSS's imaginary sector per D: stable when no box finds a zero but lambda = 0
                (I95-mac/imag/counts.jsonl and imag/crate/; hp/data/modecount_test_results.jsonl of this repository)
                The crate's D 4 count on the 9-node layout (test_D4.0000_M48) reads "not shown": its U0 winds 3,
                zeros that the 11-node layout does not have (notes/GHOST_ADMIXTURE.md section 4)
--check rebuilds the table and compares it with the stored file (exit 1 on any difference).
"""
import csv
import io
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
FIELDS = ["kind", "D", "kappa", "re", "im", "spread", "winding", "verdict", "source"]


def jl(path):
    with open(path) as f:
        return [json.loads(line) for line in f if line.strip()]


def kappa_rows(raw):
    out, by_D = [], {}
    for r in jl(os.path.join(raw, "I377-mac/crit.jsonl")):
        if r.get("converged") and r.get("crossing"):
            by_D.setdefault(r["D"], []).append(r["kappa_c"])
    inf = [r["kappa_c"] for r in jl(os.path.join(raw, "I377-mac/kcrit_inf.jsonl")) if r.get("converged") and r.get("crossing")]
    for D, ks in sorted(by_D.items()) + [("inf", inf)]:
        src = "I377-mac/kcrit_inf.jsonl" if D == "inf" else "I377-mac/crit.jsonl"
        out.append(dict(kind="kappa_c", D=D, kappa="", re=f"{sum(ks) / len(ks):.12g}", im="",
                        spread=f"{max(ks) - min(ks):.3g}", winding="", verdict=f"{len(ks)} runs", source=src))
    return out


def pair_rows(raw):
    lam = [r["lam"] for r in jl(os.path.join(raw, "I376-mac/roots_k0.jsonl"))
           if r.get("converged") and r.get("mutate") is None and r["start"][1] > 1]
    re_, im_ = [x[0] for x in lam], [x[1] for x in lam]
    spread = max(max(re_) - min(re_), max(im_) - min(im_))
    return [dict(kind="pair_inf", D="inf", kappa=0, re=f"{sum(re_) / len(re_):.12g}", im=f"{sum(im_) / len(im_):.12g}",
                 spread=f"{spread:.3g}", winding="", verdict=f"{len(lam)} runs", source="I376-mac/roots_k0.jsonl")]


def css_rows(raw):
    out = []
    for r in jl(os.path.join(raw, "I95-mac/css/boxes_k0.jsonl")):
        if r["plant"] is None and r["mutate"] is None and r["R_over_xh"] == 0.85 and r["box_name"] == "C":
            w = round(r["winding"])
            ok = r["lam_osc"][0] > 0 and w == 1
            out.append(dict(kind="css_osc", D=r["D"], kappa=0, re=f"{r['lam_osc'][0]:.10g}", im=f"{r['lam_osc'][1]:.10g}",
                            spread="", winding=w, verdict="unstable" if ok else "not shown",
                            source="I95-mac/css/boxes_k0.jsonl" + ("" if r["lam_osc_converged"] else " (secant short of tol)")))
    return out


def crate_stable(r):
    zeros = [z for b in r["boxes"].values() for z in b["expected_zeros"]]
    return all(b["winding_g_int"] == 0 for b in r["boxes"].values()) and zeros == [[0.0, 0.0]]


def imag_rows(raw):
    out, by_D = [], {}
    for r in jl(os.path.join(raw, "I95-mac/imag/counts.jsonl")):
        if r.get("plant") is None and r.get("mutate") is None and r.get("kind") == "count":
            by_D.setdefault(round(r["D"], 2), []).append(round(r["winding_g"]) == (1 if r["box_name"] == "B0" else 0))
    for D, oks in sorted(by_D.items()):
        out.append(dict(kind="imag", D=D, kappa=0, re="", im="", spread="", winding="",
                        verdict="stable" if all(oks) and len(oks) >= 3 else "not shown", source="I95-mac/imag/counts.jsonl"))
    for path, src in ((os.path.join(raw, "I95-mac/imag/crate/modecount_test_results.jsonl"), "I95-mac/imag/crate"),
                      (os.path.join(ROOT, "hp/data/modecount_test_results.jsonl"), "hp/data/modecount_test_results.jsonl")):
        for r in jl(path):
            if r.get("plant") is None and r.get("sector") == "test field":
                out.append(dict(kind="imag", D=round(r["D"], 2), kappa=0, re="", im="", spread="", winding="",
                                verdict="stable" if crate_stable(r) else "not shown", source=src + f" ({r['tag']})"))
    return sorted(out, key=lambda x: (x["D"], x["source"]))


def table(raw):
    buf = io.StringIO()
    w = csv.DictWriter(buf, FIELDS, lineterminator="\n")
    w.writeheader()
    for row in kappa_rows(raw) + pair_rows(raw) + css_rows(raw) + imag_rows(raw):
        w.writerow(row)
    return buf.getvalue()


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], True) for a in sys.argv[1:] if a.startswith("--"))
    if len(args) != 1:
        sys.exit(__doc__)
    out = opts.get("out", os.path.join(ROOT, "matter/css_critical.csv"))
    text = table(os.path.abspath(args[0]))
    if opts.get("check"):
        same = open(out).read() == text
        print("css_critical.csv: " + ("reproduced" if same else "DIFFERS from the raw records"))
        sys.exit(0 if same else 1)
    with open(out, "w") as f:
        f.write(text)
    print(text, end="")


if __name__ == "__main__":
    main()
