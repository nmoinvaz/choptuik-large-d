#!/usr/bin/env python3
"""The cubic-NLW mode counts and lambda*(d) as CSV tables, read from the runs' raw folder.

    python3 -I nlw_table.py RAWDIR [--counts=data/nlw_counts.csv] [--roots=data/nlw_lambda_star.csv] [--mutate=count]

RAWDIR is the folder of the runs in the raw-data repository (AC76-sprite3). The counts per (d, l, contour) come from
raw/sweep_d5_12.jsonl (d 5, 6, 8-12), check_d7_pass.log (d 7) and raw/counts_d20.log, raw/counts_d50.log (contour 0
only). lambda*(d), the real l = 0 eigenvalue above 1, comes from raw/roots_d5_12.log (d 5-12) and
raw/largeD_roots.jsonl (d 20-400, with the digits its two resolutions agree to). The table also checks what it
writes: every count of a record must equal the nearest integer to its winding at both sample spacings, within 1e-6,
the two contours must give the same count, and every l >= 2 count must be 0 and l = 0, 1 counts 2 and 1. It exits 1
without writing when one fails. --mutate=count adds 1 to one count, and the check must then fail.
"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def records(path, key=None):
    """the JSON lines of a log or jsonl file, optionally only those with key"""
    out = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith("{"):
                r = json.loads(line)
                if key is None or key in r:
                    out.append(r)
    return out


def counts(raw):
    rows = []
    for r in records(os.path.join(raw, "raw", "sweep_d5_12.jsonl")):
        rows.append(dict(d=int(r["d"]), ell=r["ell"], contour=r["contour"], count=r["count"], winding=r["winding"],
                         winding_fine=r["winding_fine"], ok=r["ok"], source="raw/sweep_d5_12.jsonl"))
    for r in records(os.path.join(raw, "check_d7_pass.log"), "check"):
        if r["check"] == "count_d7":
            rows.append(dict(d=7, ell=r["ell"], contour=r["contour"], count=r["count"], winding="", winding_fine="",
                             ok=r["pass"] and r["phase_ok"], source="check_d7_pass.log"))
    for name in ("counts_d20.log", "counts_d50.log"):
        for r in records(os.path.join(raw, "raw", name), "ell"):
            rows.append(dict(d=int(r["d"]), ell=r["ell"], contour=0, count=r["count"], winding=r["winding"],
                             winding_fine=r["winding_fine"], ok=r["ok"], source="raw/" + name))
    return sorted(rows, key=lambda r: (r["d"], r["ell"], r["contour"]))


def check_counts(rows):
    bad = []
    by = {}
    for r in rows:
        if not r["ok"]:
            bad.append(f"d {r['d']} l {r['ell']} contour {r['contour']}: record not ok")
        for w in (r["winding"], r["winding_fine"]):
            if w != "" and abs(float(w) - r["count"]) > 1e-6:
                bad.append(f"d {r['d']} l {r['ell']} contour {r['contour']}: count {r['count']}, winding {w}")
        want = {0: 2, 1: 1}.get(r["ell"], 0)
        if r["count"] != want:
            bad.append(f"d {r['d']} l {r['ell']} contour {r['contour']}: count {r['count']}, expected {want}")
        by.setdefault((r["d"], r["ell"]), set()).add(r["count"])
    bad += [f"d {d} l {ell}: the contours give {sorted(c)}" for (d, ell), c in by.items() if len(c) > 1]
    return bad


def roots(raw):
    rows = []
    for r in records(os.path.join(raw, "raw", "roots_d5_12.log"), "lam"):
        parts = r["lam"].strip("()").replace(" ", "").rstrip("j").split("+")   # "(x + 0.0j)", or "x" where it is exact
        re, im = parts if len(parts) == 2 else (parts[0], "0")
        assert float(im) == 0.0, r
        rows.append(dict(d=int(r["d"]), lambda_star=re, agree_digits="", N=r["N"], dps=r["dps"],
                         source="raw/roots_d5_12.log"))
    for r in records(os.path.join(raw, "raw", "largeD_roots.jsonl")):
        rows.append(dict(d=r["d"], lambda_star=r["lam"], agree_digits=r["agree_digits"], N=r["N1"], dps=r["dps1"],
                         source="raw/largeD_roots.jsonl"))
    return sorted(rows, key=lambda r: r["d"])


def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    args = sys.argv[1:]
    if not args or args[0].startswith("--"):
        sys.exit(__doc__)
    raw = args[0]
    opt = dict(a.split("=", 1) for a in args[1:] if "=" in a)
    cpath = opt.get("--counts", os.path.join(HERE, "data", "nlw_counts.csv"))
    rpath = opt.get("--roots", os.path.join(HERE, "data", "nlw_lambda_star.csv"))
    c, r = counts(raw), roots(raw)
    if opt.get("--mutate") == "count":
        c[0]["count"] += 1
    bad = check_counts(c)
    for b in bad:
        print("FAIL", b)
    if bad:
        sys.exit(f"nlw_table: {len(bad)} failures, nothing written")
    os.makedirs(os.path.dirname(cpath) or ".", exist_ok=True)
    write(cpath, c)
    write(rpath, r)
    ds = sorted({x["d"] for x in c})
    print(f"counts: {len(c)} rows at d {', '.join(map(str, ds))}, all as expected -> {cpath}")
    print(f"lambda*: {len(r)} rows, d {r[0]['d']} to {r[-1]['d']} -> {rpath}")


if __name__ == "__main__":
    main()
