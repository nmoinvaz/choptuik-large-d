#!/usr/bin/env python3
"""CSV tables from the JSON records of b8m3_cert.py / b8m3_h8.py (#364): one row per record.

    python3 b8m3_csv.py scan  OUT.csv IN.json [IN.json ...]     closure rows (L0, box, d0, closes, h, P(h)/h, kernel constants)
    python3 b8m3_csv.py h8    OUT.csv IN.json [IN.json ...]     (H8)(ii) rows (L0, d0, T, R, eta, delta per field, proved at delta_ref)
    python3 b8m3_csv.py widths OUT.csv IN.json [...]            closure against box half-width
    python3 b8m3_csv.py merge OUT.json IN.json [IN.json ...]    the records of several runs in one file (meta of the first, with the list of sources)

The tables, in data/: b8m3_scan.csv (scan, of the b8m3_scan_K4_arc_*.json), b8m3_h8.csv (h8, of the b8m3_h8_K4_arc_uniq_d0_*.json) and b8m3_widths.csv
(widths, of b8m3_widths_K4_arc.json). data/b8m3_ref.csv is written by b8m3_ref.py check --csv=.
"""
import csv
import json
import sys


def recs(paths):
    for p in paths:
        d = json.load(open(p))
        for r in (d["records"] if isinstance(d, dict) else d):
            yield p, r


def main():
    kind, out, ins = sys.argv[1], sys.argv[2], sys.argv[3:]
    if kind == "merge":
        allr, meta = [], None
        for p in ins:
            d = json.load(open(p))
            if isinstance(d, list):          # records written before write_json added a meta block
                d = dict(meta={}, records=d)
            meta = meta or d["meta"]
            allr += d["records"]
        allr.sort(key=lambda r: (str(r.get("box")), str(r.get("d0")), r["L0"]))
        meta = dict(meta, sources=[p.rsplit("/", 1)[-1] for p in ins])
        json.dump(dict(meta=meta, records=allr), open(out, "w"), indent=1)
        print(f"{out}: {len(allr)} records")
        return
    rows = []
    for p, r in recs(ins):
        if kind in ("scan", "widths"):
            row = dict(L0=r["L0"], box=r["box"], radii="|".join(r["box_radii"]), d0=r["d0"], closes=r.get("closes"),
                       fail=r.get("fail", ""), rho_max=r["rho_max"])
            for k in ("sstar", "HF", "NF", "KF", "gF", "gN0", "gN1"):
                row[k] = r.get("kernel", {}).get(k, "")
            for s in ("V", "S", "b", "c"):
                row["h_" + s] = r.get("hyp", {}).get(s, "")
                row["ratio_" + s] = r.get("ratio", {}).get(s, "")
        else:
            row = dict(L0=r["L0"], box=r.get("box", ""), d0=r["d0"], closes=r.get("closes"))
            for f in ("P", "Phi", "C", "th"):
                row["T_" + f] = r.get("delta_T", {}).get(f, "")
                row["R_" + f] = r.get("delta_R", {}).get(f, "")
                row["eta_" + f] = r.get("delta_eta", {}).get(f, "")
                row["delta_" + f] = r.get("delta", {}).get(f, "")
            for dr in ("200", "400", "1000"):
                row["proved_dref" + dr] = r.get("proved_at_dref", {}).get(dr, "")
        rows.append(row)
    rows.sort(key=lambda x: (str(x.get("box")), str(x.get("d0")), float(x["L0"]) if "L0" in x else 0))
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{out}: {len(rows)} rows")


if __name__ == "__main__":
    main()
