#!/usr/bin/env python3
"""lambda = 1/gamma at large D, read by form_s_gamma.py from form S's stored states, as data/gamma_form_s.csv, one row per D.

The files are the rows of data/raw_sources.csv whose reader is export_gamma_form_s (role reading), read from the raw-data
repository's git objects at REV (default origin/main; the clone needs a fetch, never a checkout). A reading has the
quad-double determinant (parts 4), the harmonics above 23 or 19 frozen and no control; anything else is refused,
and so are two readings at one D and kfreeze. Of two readings at one D with 23 and 19, the one with the smaller
zero_off is taken: from D 3214 up the harmonics 21 and 23 add rounding (1e-24 at D 3214) and nothing else.

Columns: D; M; kfreeze, the highest harmonic left free; lam and gamma as form_s_gamma.py prints them; root_step, the last step of the search for the root; dets, the
determinants it took; zero_off, the offset of det M's zero at the exact rate 0 (the phase), a check at the same state;
delta_forecast, lam minus the value registered before that D ran (data/gamma_form_s_forecast.csv; the last one where
it has two; empty without one); state and source. root_step and zero_off say how well det M's zeros are found on this state. Neither holds the
state's own error or its resolution, and no second M was read, so the rows carry no error bar.

    cd hp && python3 export_gamma_form_s.py [--raw CLONE] [--rev REV]            writes the table
    cd hp && python3 export_gamma_form_s.py --verify [--raw CLONE] [--rev REV]   rebuilds it, compares cell by cell
    cd hp && python3 export_gamma_form_s.py --verify --mutate=lam|drop           the controls: each must fail --verify
      lam   the first row's lam moved by one in its 20th decimal
      drop  the last reading left out
"""
import argparse
import csv
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from export_gamma_tilted import RAW, compare, show, write  # noqa: E402
from raw_sources import pairs  # noqa: E402

OUT = os.path.join(HERE, "data", "gamma_form_s.csv")
FORECAST = os.path.join(HERE, "data", "gamma_form_s_forecast.csv")
COLS = ["D", "M", "kfreeze", "lam", "gamma", "root_step", "dets", "zero_off", "delta_forecast", "state", "source"]


def forecasts():
    with open(FORECAST, newline="") as fh:
        return {r["D"]: r["lam"] for r in csv.DictReader(fh)}


def build(raw, rev, mutate="none"):
    mp.mp.dps = 40
    fc, rows = forecasts(), {}
    for path, _ in pairs("export_gamma_form_s"):
        for line in show(raw, rev, path).splitlines():
            if not line.strip():
                continue
            r = json.loads(line)
            if r["mutate"] != "none" or r["kfreeze"] not in (19, 23) or r["parts"] != 4:
                sys.exit(f"{path}: D {r['D']} is not a reading (kfreeze {r['kfreeze']}, parts {r['parts']}, mutate {r['mutate']})")
            D = r["D"].removesuffix(".0")
            if D in rows and r["kfreeze"] != int(rows[D]["kfreeze"]):
                if r["zero_off"] >= mp.mpf(rows[D]["zero_off"]):
                    continue
            elif D in rows:
                sys.exit(f"two readings at D {D}: {rows[D]['source']} and {path}")
            off = mp.nstr(mp.mpf(r["lam"]) - mp.mpf(fc[D]), 3) if D in fc else ""
            zero = f"{r['zero_off']:.1e}" if r["zero_off"] is not None else ""
            rows[D] = dict(D=D, M=str(r["M"]), kfreeze=str(r["kfreeze"]), lam=r["lam"], gamma=r["gamma"], root_step=f"{r['last_step']:.1e}",
                           dets=str(len(r["dets"])), zero_off=zero, delta_forecast=off, state=r["state"], source=path)
    out = [rows[k] for k in sorted(rows, key=float)]
    if mutate == "lam":
        out[0]["lam"] = mp.nstr(mp.mpf(out[0]["lam"]) + mp.mpf(10) ** -20, 30)
    elif mutate == "drop":
        out.pop()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", default=RAW)
    ap.add_argument("--rev", default="origin/main")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--mutate", default="none", choices=["none", "lam", "drop"])
    a = ap.parse_args()
    rows = build(a.raw, a.rev, a.mutate)
    if a.verify:
        bad = compare(rows, OUT, COLS)
        print(f"verify: {len(rows)} rows, {bad} differences" + (f" (mutate={a.mutate})" if a.mutate != "none" else ""))
        return 1 if bad else 0
    if a.mutate != "none":
        sys.exit("export_gamma_form_s: a control is for --verify, not for writing the table")
    write(rows, OUT, COLS)
    print(f"{len(rows)} rows -> {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
