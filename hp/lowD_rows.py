"""The low-D table the figures read (#1234): the rows of data/delta_dd_lowD.csv (hp/export_lowD.py) and, below that table's
lowest D (3.04315), those of data/delta_tilted_lowD.csv (hp/export_tilted_lowD.py, the tilted-chart march of #1153). Each row
is a dict of the CSV's strings plus `chart`: "dd" for hp's own layout, "pilot" or "re-noded" for the tilted chart. A (D, M)
that two charts hold (D 3.031, M 320) keeps the re-noded row, the chart the march continued on. The tilted table has no
gamma, tails or seconds: those cells are empty. The two tables share no D, so `best` and `resolved` keep their meaning.
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
DD = os.path.join(HERE, "data", "delta_dd_lowD.csv")
TILTED = os.path.join(HERE, "data", "delta_tilted_lowD.csv")


def rows(tilted=True):
    out = [dict(r, chart="dd") for r in csv.DictReader(l for l in open(DD) if not l.startswith("#"))]
    if not tilted:
        return out
    cols = list(out[0])
    seen = {}
    for r in csv.DictReader(open(TILTED)):
        key = (r["D"], r["M"])
        if key not in seen or r["chart"] == "re-noded":
            seen[key] = dict(dict.fromkeys(cols, ""), **r)
    dds = {(r["D"], r["M"]) for r in out}
    if dds & set(seen):
        raise SystemExit(f"lowD_rows: the tables share (D, M) {sorted(dds & set(seen))[:3]}")
    return out + list(seen.values())
