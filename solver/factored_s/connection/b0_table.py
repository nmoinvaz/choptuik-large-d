#!/usr/bin/env python3
"""#1131: the summary rows quoted on the issue and in notes/BAND1_CONNECTION.md, from b0_real.py's JSON files.

  join   max over fields of log10 |b_0| ((1+a) t_J)^N, b_0's own term in the band at x_J, against --bar (1e-64, the
         tolerance of #1129's K_0 counts at the join).
  Z      log10 C_Z = log10 b_0(16) - N log10(16/17) per field: the prefactor of the z = infinity part C_Z v^N.
  slope  the W slope on [0, 1] (max over theta), d log10 b_0 / d log10(1+a), beside the Gauss law's range.
  WS     min over fields and a <= 1 of log10 |W| / |S| (files with --fm0 only).

    python3 b0_table.py RAW/I1131-mac/b0_real_D1000.json RAW/I1131-mac/b0_real_D2000.json [--bar -64]
"""
import argparse
import json
import math

FIELDS = ["U", "V", "X", "c", "G"]
AVALS = [0, 0.25, 0.5, 1, 2, 4, 8, 16]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("files", nargs="+")
    p.add_argument("--bar", type=float, default=-64.0)
    o = p.parse_args()
    for f in o.files:
        r = json.load(open(f))
        N, rows = r["N"], r["rows"]
        print(f"{f.split('/')[-1]}: N {N}, Re(sigma-N) [{r['ReSigmaMinusN'][0]:.2f}, {r['ReSigmaMinusN'][1]:.2f}]")
        jm = [max(rows[k]["join"][i] for k in FIELDS) for i in range(len(AVALS))]
        below = [a for a, x in zip(AVALS, jm) if x < o.bar]
        print("  join max over fields: " + " ".join(f"a {a:g}: {x:.2f}" for a, x in zip(AVALS, jm))
              + f"; below 10^{o.bar:g} at a in {below}")
        z = {k: rows[k]["W"][AVALS.index(16)] - N * math.log10(16 / 17) for k in FIELDS}
        print("  log10 C_Z: " + " ".join(f"{k} {x:.2f}" for k, x in z.items()))
        print("  W slope on [0,1], max over theta: " + " ".join(f"{k} {rows[k]['slope01_max']:.1f}" for k in FIELDS)
              + "; per theta " + " ".join(f"{k} [{rows[k]['slope01'][0]:.1f}, {rows[k]['slope01'][1]:.1f}]"
                                         for k in FIELDS))
        if "R3" in r:
            print(f"  min log10 W/S at a <= 1: {r['R3']['min_log10_W_over_S']:.2f}; R2 {r['R2']}; R4 {r['R4']['ok']}")


if __name__ == "__main__":
    main()
