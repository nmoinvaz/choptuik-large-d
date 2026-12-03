#!/usr/bin/env python3
"""Why xi_move.py's first-order test is noisy at large xi1: per radius, J's singular-value spread and the rows'
second difference in eta against their first, (F(2d) - 2F(d) + F(0)) / (F(d) - F(0)) = (F''/F') d.

    python3 xi_noise.py xi_0.10.json xi_0.15.json xi_0.2.json [--dps=90]

Reads xi_move.py's records; prints one line per radius. A reading, not a verdict.
"""
import json
import sys

import mpmath as mp


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    mp.mp.dps = int(o.get("dps", "90"))
    print("%-6s %10s %10s %10s %12s %12s %12s %14s" % ("xi1", "sv_max", "sv_min", "kappa", "|F(d)-F(0)|",
                                                        "|2nd diff|", "|F*|", "2nd/1st"))
    for f in args:
        d = json.load(open(f))
        J = mp.matrix([[mp.mpf(str(v)) for v in row] for row in d["J"]])
        sv = sorted((abs(x) for x in mp.svd_r(J, compute_uv=False)), reverse=True)
        F0, Fd, F2 = (mp.matrix([mp.mpf(str(v)) for v in d[k]]) for k in ("F0", "Fd", "F2d"))
        first, second = mp.norm(Fd - F0, mp.inf), mp.norm(F2 - 2 * Fd + F0, mp.inf)
        print("%-6s %10.3e %10.3e %10.3e %12.3e %12.3e %12.3e %14.2e" % (
            d["xi1"], float(sv[0]), float(sv[-1]), float(sv[0] / sv[-1]), float(first), float(second),
            float(mp.norm(F0, mp.inf)), float(second / first)))


if __name__ == "__main__":
    main()
