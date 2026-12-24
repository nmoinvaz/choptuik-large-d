#!/usr/bin/env python3
"""trunc_cut_table.py: the certificates of the M-harmonic systems at D = infinity (nk_point.py --cut=M) as one table (#361, proof/A_all_truncation.md section 9).

    trunc_cut_table.py LOG_DIR [OUT.csv]       every *.log of nk_point.py --cut=M in LOG_DIR; for one M the run with the smallest radius among those that close, else the failure
                                               data/trunc_cut.csv: the first solution (the runs of section 9.2); data/trunc_cut_second.csv: the second (section 9.3), its logs in a folder of their own, against data/theorem_A_frequencies_second.csv
    --against=A_THEOREM.csv                    (data/theorem_A_frequencies.csv, typed from A_certify.md 11.7, PROOF.md section 4 (M = 3: its box), A_lemmas_M.md Theorem A(5), A(7))  exit 1 unless each enclosure of w/w_inf there (M,lo,hi; w_inf = 2 pi/1.64389375, Theorem A's unit) meets this table's; --mutate=unit takes w_inf from the full solution, and must fail"""
import csv
import glob
import re
import sys

from flint import arb, ctx

ctx.prec = 200
args = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
UNIT = arb("1.643893745125357513722869" if kw.get("mutate") == "unit" else "1.64389375")


def rows(folder):
    best = {}
    for f in sorted(glob.glob(folder + "/*.log")):
        t = open(f).read()
        if "--mutate" in t.split("\n")[0]: continue
        v = re.search(r"^(CLOSES|DOES NOT CLOSE): D inf J (\d+) M (\d+) .*cut at (\d+).*within ([\d.e+-]+) of the centre; Delta = \[([\d.]+) \+/- ([\d.e+-]+)\]", t, re.M); z = re.search(r"Z = ([\d.]+)", t); code = re.search(r"nk_point.py (\w+)", t)
        if not v: continue
        r = dict(M=int(v[4]), closes=v[1] == "CLOSES", block_J=int(v[2]), block_M=int(v[3]), Z=float(z[1]), radius=float(v[5]), Delta=v[6], Delta_err=v[7], code=code[1]); old = best.get(r["M"])
        if old is None or (r["closes"], -r["radius"]) > (old["closes"], -old["radius"]): best[r["M"]] = r
    out = [best[m] for m in sorted(best)]
    for r in out: w = UNIT / arb(r["Delta"], arb(r["Delta_err"])); r["w_over_winf"] = w.str(22) if r["closes"] else ""; r["ball"] = w
    return out


def main():
    t = rows(args[0]); keys = ["M", "closes", "block_J", "block_M", "Z", "radius", "Delta", "Delta_err", "w_over_winf", "code"]; bad = [r["M"] for r in t if not r["closes"]]
    if len(args) > 1:
        with open(args[1], "w", newline="") as f: w = csv.DictWriter(f, keys, extrasaction="ignore"); w.writeheader(); w.writerows(t)
    print(f"{len(t)} systems, {len(t) - len(bad)} close, not closed: {bad or 'none'}; largest Z {max(r['Z'] for r in t if r['closes']):.4f}"); ok = True
    if "against" in kw:
        have = {r["M"]: r for r in t if r["closes"]}
        for a in csv.DictReader(open(kw["against"])):
            m = int(a["M"]); lo, hi = arb(a["lo"]), arb(a["hi"]); w = have[m]["ball"] if m in have else None; meets = w is not None and not (w < lo) and not (w > hi); ok &= meets; print(f"M {m}: Theorem A [{a['lo']}, {a['hi']}], here {w.str(20) if w is not None else 'nothing'}: {'agree' if meets else 'DIFFER'}")
    return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
