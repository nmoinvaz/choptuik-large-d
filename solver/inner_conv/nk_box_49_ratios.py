#!/usr/bin/env python3
"""nk_box_49_ratios.py FILE...: the outputs of `nk_box_low_check.py sample --out=FILE` as a table (review of #361).
Per file: e, the interval, ||F|| of the centre at e, ||A F|| and Y0 of the record, the ratio of the column (J+1, 1) to
its bound, the largest ratio of the 20 columns and its column.  Exit 0 only if in every file all 20 columns are below
the record's bound, ||A F|| is below Y0 and the file says ok.  A file made with --mutate=noinv must exit 1."""
import json
import sys


def main():
    ok = True
    print("e                interval                       ||F||      ||A F||    Y0          (J+1,1) mine/bound  largest ratio   column")
    for f in sys.argv[1:]:
        r = json.load(open(f))
        cols = r["columns"]
        c67 = [c for c in cols if c["kind"] == "beside_j"][0]
        big = max(cols, key=lambda c: c["ratio"])
        good = r["ok"] and all(c["ratio"] <= 1 for c in cols) and r["step"] <= r["Y0"]
        ok &= good
        print(f"{float(__import__('fractions').Fraction(r['e'])):.9e}  [{r['interval'][0]}, {r['interval'][1]}]".ljust(52) +
              f" {r['Fnorm']:.2e}   {r['step']:.2e}   {r['Y0']:.3e}   {c67['norm']:.5f} of {c67['bound']:.5f} ({c67['ratio']:.3f})"
              f"   {big['ratio']:.3f}   {big['kind']} {big['col']}   {'ok' if good else 'ABOVE'}")
    print("OK" if ok else "FAILS")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
