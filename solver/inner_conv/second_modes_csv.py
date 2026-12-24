#!/usr/bin/env python3
"""second_modes_csv.py: the eigenvalues of mode_second.py's blocks for the first and second echoing solution, as one table,
with the acceptance bars of proof/A_all_modes_second.md's section "The second solution" (#361, #1326).

    second_modes_csv.py DIR [--csv=data/second_modes_all.csv] [--check] [--mutate=count|mode|pair]

DIR is the raw-data repository's I361-modes3-surface/.  It holds res/NAME/spectrum_J*_M*.json, written by

    mode_second.py CENTRE spectrum --J=J --M=M --cond=4 [--claim=5] [--tj=0.7] --out=DIR/res/NAME

with CENTRE the raw-data repository's I361-second-dh370/s2/centre_36_big.json (second solution, --claim=5) or
I361-modes/center/inf130.json (first).  Without --check the script writes the CSV; with it, it compares the CSV with
what it would write.  Columns: solution, centre_sha256, tj (the radial similarity; 1 is the program as it was), J, M, n,
role (above: Re lambda >= -0.1, next: left of the line), re, im, condition (|l||r|/|l.r| in the block's scaling),
condition_at_rho (the same in the centre's rho), residual_block, residual_grid (the eigenvector in the operator on the
fields' whole grid: what the cut leaves out), change (distance to the nearest eigenvalue of the next smaller block of the
same solution and tj).

Bars, on the blocks ACCEPT: the second solution with tj = 0.7 has 5 eigenvalues on or right of the line, the first has 3;
the eigenvalues at 0, 1, 2 are within 1e-6 of them; every eigenvalue above the line moves by less than 1e-6 between the last
two blocks.  Exit 0 if they pass, 1 if one fails.  The mutations each must exit 1: count (an eigenvalue above the line is
dropped from the last block of the second solution), mode (its eigenvalue at 0 moved by 2e-6), pair (its eigenvalue with
the largest imaginary part moved by 2e-6)."""
import csv
import glob
import io
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FIRST_SHA = "b8c874d4"                                  # inf130.json
SECOND_SHA = "2ca8109c"                                 # centre_36_big.json
BLOCKS = [(40, 21), (60, 31), (60, 45), (80, 45)]
ACCEPT = {("second", 0.7): [(60, 31), (60, 45), (80, 45)], ("first", 1.0): [(40, 21), (60, 31), (60, 45)]}
CLAIM = {"second": 5, "first": 3}
TOL = 1e-6
COLUMNS = ["solution", "centre_sha256", "tj", "J", "M", "n", "role", "re", "im", "condition", "condition_at_rho",
           "residual_block", "residual_grid", "change"]


def load(d):
    out = {}
    for path in sorted(glob.glob(os.path.join(d, "res", "*", "spectrum_J*_M*.json"))):
        if os.path.basename(path).count("_") != 2:      # a mutation's file
            continue
        r = json.load(open(path))
        if "pairs" not in r or r["line"] != -0.1:
            continue
        sha = r["center_sha256"]
        sol = "first" if sha.startswith(FIRST_SHA) else "second" if sha.startswith(SECOND_SHA) else None
        if sol is None:
            raise SystemExit(f"{path}: a centre that is neither solution's ({sha[:12]})")
        key = (sol, float(r.get("tj", 1.0)), (r["J"], r["M"]))
        if key in out:
            raise SystemExit(f"{path}: a second result for {key}")
        out[key] = r
    return out


def mutated(res, how):
    last = ACCEPT[("second", 0.7)][-1]
    r = res[("second", 0.7, last)]
    above = [p for p in r["pairs"] if p["re"] >= r["line"]]
    if how == "count":
        r["pairs"].remove(above[0])
    elif how == "mode":
        min(above, key=lambda p: abs(complex(p["re"], p["im"])))["re"] += 2e-6
    elif how == "pair":
        max(above, key=lambda p: p["im"])["re"] += 2e-6
    else:
        raise SystemExit(f"unknown mutation {how}")


def rows(res):
    out = []
    for sol in ("first", "second"):
        for tj in (1.0, 0.7):
            prev = None
            for block in BLOCKS:
                r = res.get((sol, tj, block))
                if r is None:
                    continue
                here = [complex(p["re"], p["im"]) for p in r["pairs"]]
                for p, z in zip(r["pairs"], here):
                    change = "" if prev is None else f"{min(abs(z - w) for w in prev):.1e}"
                    out.append([sol, r["center_sha256"][:16], f"{tj:g}", r["J"], r["M"], r["n"],
                                "above" if p["re"] >= r["line"] else "next", f"{p['re']:.10f}", f"{p['im']:.10f}",
                                f"{p['cond']:.2e}", f"{p['cond_rho']:.2e}", f"{p['res_block']:.1e}", f"{p['res_grid']:.1e}", change])
                prev = here
    return out


def bars(res):
    ok = True
    for (sol, tj), blocks in ACCEPT.items():
        last = None
        for block in blocks:
            r = res.get((sol, tj, block))
            if r is None:
                print(f"{sol}, tj {tj:g}, block {block}: MISSING"); ok = False; continue
            above = [complex(p["re"], p["im"]) for p in r["pairs"] if p["re"] >= r["line"]]
            err = max(min((abs(z - i) for z in above), default=float("inf")) for i in (0, 1, 2))
            good = len(above) == CLAIM[sol] and err < TOL
            print(f"{sol}, tj {tj:g}, block {block}: count {len(above)} (claim {CLAIM[sol]}), 0, 1, 2 within {err:.1e}: {'pass' if good else 'FAIL'}")
            ok &= good
            if block == blocks[-1] and last is not None:
                move = max(min(abs(z - w) for w in last) for z in above)
                print(f"{sol}, tj {tj:g}: largest change above the line between {blocks[-2]} and {block}: {move:.1e}: {'pass' if move < TOL else 'FAIL'}")
                ok &= move < TOL
            last = above
    return ok


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    if len(args) != 1:
        print(__doc__); return 2
    res = load(args[0])
    mutate = kw.get("mutate", "")
    if mutate:
        mutated(res, mutate)
    table = io.StringIO()
    w = csv.writer(table, lineterminator="\n"); w.writerow(COLUMNS); w.writerows(rows(res))
    path = kw.get("csv", os.path.join(HERE, "data", "second_modes_all.csv"))
    ok = True
    if "check" in kw:
        same = open(path, encoding="utf-8", newline="").read().replace("\r\n", "\n") == table.getvalue()
        print(f"{path}: {'as made from the runs' if same else 'DIFFERS from the runs'}"); ok &= same
    elif not mutate:
        open(path, "w", encoding="utf-8", newline="\n").write(table.getvalue()); print(f"wrote {path}: {len(rows(res))} rows")
    ok &= bars(res)
    print(("PASS" if ok else "FAIL") + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
