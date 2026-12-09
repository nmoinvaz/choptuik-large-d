"""
Desk check of #1232 C1 (criteria.md A12): the formula's Delta(5 + i y) against the Taylor expansion about the real D = 5,
Delta(5) + i y Delta'(5) - y^2 Delta''(5)/2 (Cauchy-Riemann: the derivatives along the real axis give the imaginary direction),
and the solves' Delta at the same points (jsonl records of march_path.py, any tag, any number of files).

Delta' and Delta'' come from the K 48 and K 56 formulas by central differences at real D with steps 0.1 and 0.05 (Richardson). The
formula is analytic at Im D != 0 and on D > 3, so its values at 5 + i y are not an extrapolation.

usage: python3 cr_desk.py INPUTS [--re 5] [--ys 0.03125,...] [RECORDS.jsonl ...]
"""
import argparse, json, os, sys
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cut_jump import load_inputs                     # noqa: E402
from rho_extrap import formula_at                    # noqa: E402

mp.mp.dps = 30


def derivs(cc, J, x, h):
    f = lambda t: formula_at(cc, J, (t, 0.0)).real
    f0 = f(float(x))
    d1 = lambda h: (f(float(x + h)) - f(float(x - h))) / (2 * mp.mpf(h))
    d2 = lambda h: (f(float(x + h)) - 2 * f0 + f(float(x - h))) / (mp.mpf(h) * mp.mpf(h))
    return f0, (4 * d1(h / 2) - d1(h)) / 3, (4 * d2(h / 2) - d2(h)) / 3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs")
    ap.add_argument("records", nargs="*")
    ap.add_argument("--re", type=float, default=5.0)
    ap.add_argument("--ys", default="1,0.75,0.5,0.25,0.125,0.0625,0.03125")
    ap.add_argument("--h", type=float, default=0.1)
    a = ap.parse_args()
    cc, Js = load_inputs(a.inputs)
    recs = {}
    for p in a.records:
        for ln in open(p):
            r = json.loads(ln)
            if r["ok"] and r["D_re"] == a.re:
                recs.setdefault(r["tag"], {})[r["D_im"]] = complex(r["Delta_re"], r["Delta_im"])
    for K in (48, 56):
        f0, d1, d2 = derivs(cc, Js[K], a.re, a.h)
        print(f"K {K}: Delta({a.re:g}) = {mp.nstr(f0, 14)}  Delta' = {mp.nstr(d1, 10)}  Delta'' = {mp.nstr(d2, 10)}")
        print(f"{'y':>9} {'Taylor':>30} {'formula':>30} {'|formula-Taylor|':>17}" + "".join(f" {t[:18]:>38}" for t in recs))
        for y in map(float, a.ys.split(",")):
            tay = complex(f0) + 1j * y * complex(d1) - y * y * complex(d2) / 2
            fo = complex(formula_at(cc, Js[K], (a.re, y)))
            row = f"{y:9.5f} {tay.real:15.9f}{tay.imag:+15.9f}i {fo.real:15.9f}{fo.imag:+15.9f}i {abs(fo - tay):17.2e}"
            for t, d in recs.items():
                v = d.get(y)
                row += f" {v.real:19.9f}{v.imag:+19.9f}i" if v is not None else " " * 39
            print(row)


if __name__ == "__main__":
    main()
