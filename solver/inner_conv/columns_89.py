#!/usr/bin/env python3
"""columns_89.py D CENTRE.json.gz BOX_RECORD.json [--cols=N] [--mutate=e101]: the box program's columns of d Phi at its
own e, against central differences of the fixed-point recursion at the exact e = 1/(D - 2) (#89).

Builds the interval of the record (nodes() only, no certificate run), takes the node's columns of d Phi (omega, then the
columns q <= J, odd nu <= nu1, as the program uses them), and compares N of them with central differences of
nk_box_second.fx_fields on the same centre fields, where e is the Fraction 1/(D - 2) and not the program's float.
Exits 0 when every sampled column agrees to 1e-9 of its largest entry (float64 rounding gives 3e-16 at D = 300; the
1% error gives 2e-5 to 3e-3). A run takes about 8 minutes at D = 300. --mutate=e101 plants the 1% error of e in the
program's node_fields (the fault of nk_box_second_f89_N1.py), which must exit 1."""
import argparse
import json
import sys
import time
from argparse import Namespace
from fractions import Fraction

import numpy as np

import nk_box_second as nb

TOL = 1e-9


def interval(rec, centre, mutate):
    nb.RATIO = Fraction(rec["rhop"]) / Fraction(rec["rho"])
    nb.PD = rec["PD"]
    cfg = Namespace(centre=centre, cut=1, mutate=None, J=rec["J"], M=rec["M"], nu1=rec["nu1"], L=rec["L"], Jw=rec["Jw"],
                    rdisc=rec["rdisc"], probe=0)
    s = nb.Interval(0, cfg)
    if mutate == "e101":
        node_fields = nb.Interval.node_fields

        def planted(self, t):
            Fl, e, w = node_fields(self, t)
            return Fl, e * 1.01, w
        s.node_fields = planted.__get__(s)
    s.nodes()
    return s


def sample(s, n):
    """the omega column, (0, 1), and a seeded draw of columns in the block, beside it and past its harmonics"""
    rng = np.random.default_rng(89)
    J, M, nu1 = s.cfg.J, s.cfg.M, s.cfg.nu1
    cols = [("omega", 0, 0), ("block", 0, 1), ("block", J, M)]
    kinds = ["block", "beside_mu", "far_mu", "block"]
    while len(cols) < n:
        kind = kinds[len(cols) % len(kinds)]
        q = int(rng.integers(0, J + 1))
        if kind == "block": nu = int(rng.integers(0, (M + 1) // 2)) * 2 + 1
        elif kind == "beside_mu": nu = M + 2 * int(rng.integers(1, 8))
        else: nu = nu1 - 2 * int(rng.integers(0, 6))
        cols.append((kind, q, nu))
    return cols[:n]


def difference_column(s, e, kind, q, nu, hbits=60, bits=200):
    """d Phi rows p <= J on the block's harmonics, from fx_fields at the exact e"""
    J, cfg = s.cfg.J, s.cfg
    Jp, Mo = J, cfg.L
    t = Fraction(float(s.t[0]))
    val = lambda pair, k: [[int(sum(Fraction(int(pair[k][d][p][h])) * t ** d for d in range(pair[0].shape[0]))
                                * Fraction(2) ** (bits - nb.S)) for h in range(pair[0].shape[2])]
                           for p in range(pair[0].shape[1])]
    re, im = val(s.cen["Y"], 0), val(s.cen["Y"], 1)
    d = (Mo - nb.MC) // 2
    Y = []
    for p in range(Jp + 2):
        r = [0] * (Mo + 1); m = [0] * (Mo + 1)
        if p <= nb.JC: r[d:d + nb.MC + 1] = re[p]; m[d:d + nb.MC + 1] = im[p]
        Y.append([r, m])
    w = int(sum(Fraction(x) * t ** k for k, x in enumerate(s.cen["w"])) * Fraction(2) ** (bits - nb.S))
    step = 1 << (bits - hbits)
    out = []
    for sgn in (1, -1):
        Yh = [[list(r), list(m)] for r, m in Y]; wh = w
        if kind == "omega": wh += sgn * step
        else: Yh[q][0][(nu + Mo) // 2] += sgn * step
        out.append(nb.fx_fields(Yh, wh, e, Jp, Mo, bits)[3])
    sc = 2.0 ** (hbits - 1 - bits)
    dPhi = np.array([[complex(float(a - b) * sc, float(c - d) * sc) for a, b, c, d in
                      zip(out[0][p][0], out[1][p][0], out[0][p][1], out[1][p][1])] for p in range(J + 1)])
    sel = np.where(np.abs(nb.harm(Mo)) <= cfg.M)[0]
    return dPhi[:, sel].ravel()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("D", type=int)
    ap.add_argument("centre")
    ap.add_argument("record")
    ap.add_argument("--cols", type=int, default=6)
    ap.add_argument("--mutate", choices=["e101"])
    a = ap.parse_args()
    rec = json.load(open(a.record))
    e = Fraction(1, a.D - 2)
    assert Fraction(rec["a"]) == Fraction(rec["b"]) == e, "the record is not the centre at e = 1/(D - 2)"
    t0 = time.time()
    s = interval(rec, a.centre, a.mutate)
    nn = len(s.nus)
    worst = 0.0
    for kind, q, nu in sample(s, a.cols):
        col = 0 if kind == "omega" else 1 + q * nn + (nu - 1) // 2
        mine = s.Phi_nodes[0][:, col]
        ref = difference_column(s, e, kind, q, nu)
        rel = float(np.abs(mine - ref).max() / max(np.abs(ref).max(), 1e-300))
        worst = max(worst, rel)
        print(f"{kind:10s} q={q:3d} nu={nu:3d} largest entry {np.abs(ref).max():.3e} relative difference {rel:.3e}"
              f" {'FAIL' if rel > TOL else 'ok'}", flush=True)
    print(f"D = {a.D}: worst relative difference {worst:.3e} against {TOL:.0e} ({time.time() - t0:.0f} s)")
    ok = worst <= TOL
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
