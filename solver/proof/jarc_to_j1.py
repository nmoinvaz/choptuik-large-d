#!/usr/bin/env python3
"""Convert a jarc_cert.py record (decimal strings, arb upper bounds) to the format j1_close_M3.py reads (--jarc=REC: floats; keys theta, Linv,
Gamma, ok, lip_contraction, L0). Every float is the string's value rounded UP to the next double, so it is still an upper bound.
theta is the Perron theta of the record; j1_close_M3's slow_data takes tw = max(0.01, 2 theta) and re-solves its own weights from Gamma.

    python3 jarc_to_j1.py jarc_M3_L73_uniq.json out.json
    python3 jarc_to_j1.py jarc_M3_L73_uniq.json out.json --mutate=gamma    (Gamma_{S,S} x 1e6: j1_close_M3 must then fail its weight check)
Exit 1 if the record is not ok (`ok` false, a failed check, or the LC contraction not below 1).
"""
import json
import math
import sys
from fractions import Fraction

pos = [a for a in sys.argv[1:] if not a.startswith("--")]
mut = "--mutate=gamma" in sys.argv


def up(s):
    f = float(s)
    return f if Fraction(f) >= Fraction(s) else math.nextafter(f, math.inf)


def main():
    r = json.load(open(pos[0]))
    G = {i: {j: up(v) for j, v in row.items()} for i, row in r["Gamma"].items()}
    if mut:
        G["S"]["S"] *= 1e6
    out = dict(M=r["M"], L0=float(r["L0"]), box=r["box"], hH=up(r["hH"]), kb=up(r["kb"]), Linv=up(r["Linv"]), Phim=up(r["Phim"]), absw=up(r["absw"]),
               theta=up(r["theta_perron"]), theta0=up(r["theta0_perron"]), Gamma=G, Gamma0={i: {j: up(v) for j, v in row.items()} for i, row in r["Gamma0"].items()},
               ok=bool(r["ok"] and r.get("check_ok", True)), lip_contraction=bool(Fraction(r["lc_theta"]) < 1), outer="arc",
               source=pos[0], note="converted by jarc_to_j1.py: floats are the record's decimal strings rounded up")
    json.dump(out, open(pos[1], "w"), indent=1)
    print(f"{pos[0]} -> {pos[1]}: L0 {out['L0']}, theta {out['theta']:.4g}, Linv {out['Linv']:.4e}, ok {out['ok']}, lip_contraction {out['lip_contraction']}")
    return 0 if out["ok"] and out["lip_contraction"] else 1


if __name__ == "__main__":
    sys.exit(main())
