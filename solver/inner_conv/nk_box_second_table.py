#!/usr/bin/env python3
"""nk_box_second_table.py: one row per interval of the second certificate, from the records nk_box_second.py writes.

From solver/inner_conv, with the parts given to `nk_box_second.py cover` (CENTRE:DIR:CUT, in increasing e):

    python3 nk_box_second_table.py --parts=CENTRE:DIR:CUT,... --out=data/nk_box_second.csv [--check]
        [--mutate=stale|gap|value] [--md] [--start=E]
    python3 nk_box_second_table.py --parts=CENTRE:DIR:CUT,... --start=21/5000 --out=data/nk_box_second_wide.csv [--check]

A part may hold only some intervals of its cut. Every record must close, have been made by the nk_box_second.py or the
nk_box_second_wide.py beside this script or by an earlier one that EARLIER lists, and continue the one before from
e = --start (0 by default; data/nk_box_second_wide.csv holds the rows from 21/5000 on). e and D = 2 + 1/e are
exact; Z, Y0, Z2, r_min, r_max are the record's numbers; Delta_at_e_lo and Delta_at_e_hi are the enclosures of the
solution's Delta at the two ends. --md writes nothing and prints one markdown row per part, the largest Z, Y0, Z2 and
r_min rounded up and the smallest r_max rounded down. The check mode compares with the file instead of writing it. The
controls each must exit 1: stale (another program's hash), gap (a row dropped), value (one number changed, in check
mode). Needs the standard library only.

The three rows from 21/5000, from the records of folder I361-361d200 of choptuik-large-d-raw (commit 12a5b262f). The
clone, from the repository root, is
    git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw
and the check, from solver/inner_conv:
    python3 nk_box_second_table.py --parts=../../../choptuik-large-d-raw/I361-361d200/centre_hi.json.gz:../../../choptuik-large-d-raw/I361-361d200/box3:3 --start=21/5000 --out=data/nk_box_second_wide.csv --check"""
import argparse
import csv
import hashlib
import io
import json
import os
import sys
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
COLUMNS = ["e_lo", "e_hi", "D_lo", "D_hi", "Z", "Y0", "Z2", "r_min", "r_max", "Delta_at_e_lo", "Delta_at_e_hi",
           "J", "M", "nu1", "L", "Jw", "JC", "MC", "rho", "rhop", "rdisc",
           "PD", "centre_sha256", "program_sha256"]


# d1489f908: the later changes are all in the branch for one value of e (an interval of zero width)
EARLIER = {"7c2be77483b3166cd34a10144d1ce724905ddd9a1966091ef3f9b2e6f753315d"}


def rows(parts, programs):
    out = []
    for part in parts.split(","):
        _, folder, cut = part.split(":")
        for k in range(int(cut)):
            path = os.path.join(folder, f"interval_{k}_of_{cut}.json")
            if not os.path.exists(path): continue
            r = json.load(open(path))
            a, b = Fraction(r["a"]), Fraction(r["b"])
            if not r["closes"]: raise SystemExit(f"[{a}, {b}] does not close")
            if r["code_sha256"] not in programs: raise SystemExit(f"[{a}, {b}] was made by another program")
            out.append(dict(e_lo=str(a), e_hi=str(b), D_lo=str(2 + 1 / b), D_hi=str(2 + 1 / a) if a else "inf",
                            Z=repr(r["Z"]), Y0=repr(r["Y0"]), Z2=repr(r["Z2"]), r_min=repr(r["rmin"]),
                            r_max=repr(r["rmax"]), Delta_at_e_lo=r["Delta_a"], Delta_at_e_hi=r["Delta_b"],
                            J=r["J"], M=r["M"], nu1=r["nu1"], L=r["L"], Jw=r["Jw"], JC=r["JC"], MC=r["MC"], rho=r["rho"],
                            rhop=r["rhop"], rdisc=r["rdisc"], PD=r["PD"],
                            centre_sha256=r["centre_sha256"], program_sha256=r["code_sha256"]))
    return out


def safe(x, digits, up):
    return str(Context(prec=digits, rounding=ROUND_CEILING if up else ROUND_FLOOR).create_decimal(Decimal(x)))


def markdown(parts, table):
    print("| e | D | intervals | Z | Y0 | Z2 | r_min | r_max | Delta at the lower e | Delta at the upper e |")
    print("|" + "---|" * 10)
    start = 0
    for part in parts.split(","):
        _, folder, cut = part.split(":")
        n = sum(os.path.exists(os.path.join(folder, f"interval_{k}_of_{cut}.json")) for k in range(int(cut)))
        rows_ = table[start:start + n]; start += n
        top = lambda k: max(float(r[k]) for r in rows_)
        print(f"| [{rows_[0]['e_lo']}, {rows_[-1]['e_hi']}] | {float(Fraction(rows_[-1]['D_lo'])):.4f} to "
              f"{rows_[0]['D_hi'] if rows_[0]['D_hi'] == 'inf' else format(float(Fraction(rows_[0]['D_hi'])), '.4f')} | {n} | "
              f"{safe(top('Z'), 4, True)} | {safe(top('Y0'), 3, True)} | {safe(top('Z2'), 3, True)} | "
              f"{safe(top('r_min'), 3, True)} | {safe(min(float(r['r_max']) for r in rows_), 3, False)} | "
              f"{rows_[0]['Delta_at_e_lo']} | {rows_[-1]['Delta_at_e_hi']} |")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", required=True)
    ap.add_argument("--out", default=os.path.join(HERE, "data", "nk_box_second.csv"))
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--md", action="store_true")
    ap.add_argument("--start", default="0", help="the lower end in e of the first row")
    ap.add_argument("--mutate", choices=["stale", "gap", "value"])
    cfg = ap.parse_args()
    programs = EARLIER | {hashlib.sha256(open(os.path.join(HERE, p), "rb").read()).hexdigest()
                          for p in ("nk_box_second.py", "nk_box_second_wide.py")}
    if cfg.mutate == "stale": programs = {hashlib.sha256(h.encode()).hexdigest() for h in programs}
    table = rows(cfg.parts, programs)
    if cfg.mutate == "gap": del table[len(table) // 2]
    pos = cfg.start
    for r in table:
        if r["e_lo"] != pos: raise SystemExit(f"gap or overlap: rows reach e = {pos}, the next starts at {r['e_lo']}")
        pos = r["e_hi"]
    if cfg.mutate == "value": table[-1]["Z"] = repr(float(table[-1]["Z"]) * (1 + 1e-12))
    if cfg.md:
        markdown(cfg.parts, table)
        return 0
    text = io.StringIO()
    w = csv.DictWriter(text, COLUMNS, lineterminator="\n")
    w.writeheader(); w.writerows(table)
    if cfg.check:
        same = open(cfg.out, newline="").read() == text.getvalue()
        print(f"{cfg.out}: {'matches the records' if same else 'DIFFERS from the records'}, {len(table)} rows")
        return 0 if same else 1
    with open(cfg.out, "w", newline="") as f: f.write(text.getvalue())
    print(f"wrote {cfg.out}: {len(table)} rows, e in [{cfg.start}, {pos}], D from {2 + 1 / Fraction(pos)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
