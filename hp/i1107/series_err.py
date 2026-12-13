#!/usr/bin/env python3
"""#1098's series of Delta in e (a_0 ... a_kmax) at given n: its value, its last term, the next term estimated from
the last coefficient ratio, and the band from the coefficients' ranges (sum of range_k |e|^k), the size of the
series' own error against which a solve's |Delta - series| is judged (#1107, notes/NEG_N.md 2.9).
    python3 series_err.py real_D16x.json -55.9056 -48.9 -43.57 -39.29 [--kmax 13]
"""
import argparse
import json

import mpmath as mp

DPS = 40   # set in main(), so that an import leaves the caller's precision alone


def series_err(path, e, kmax=13):
    """The series' value at e, its last term, the next term's estimate and the coefficient band."""
    rows = sorted(json.load(open(path))["rows"], key=lambda r: r["k"])
    use = [r for r in rows if r["k"] <= kmax]
    last = use[-1]
    e = mp.mpf(e)
    val = sum(mp.mpf(r["a"]) * e ** r["k"] for r in use)
    t_last = abs(mp.mpf(last["a"]) * e ** last["k"])
    t_next = t_last * abs(e) * abs(last["ratio"]) if last["ratio"] else mp.mpf(0)
    band = sum(mp.mpf(r["range"]) * abs(e) ** r["k"] for r in use if r["range"])
    return val, t_last, t_next, band


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("series")
    ap.add_argument("n", nargs="+", type=float)
    ap.add_argument("--kmax", type=int, default=13)
    a = ap.parse_args()
    print("| n | e | series | last term | next term (estimate) | coefficient band |")
    print("|---|---|---|---|---|---|")
    for n in a.n:
        e = mp.mpf(1) / mp.mpf(n)
        val, t_last, t_next, band = series_err(a.series, e, a.kmax)
        print("| %.4f | %.6f | %s | %.1e | %.1e | %.1e |" % (n, float(e), mp.nstr(val, 16), float(t_last),
                                                             float(t_next), float(band)))


if __name__ == "__main__":
    main()
