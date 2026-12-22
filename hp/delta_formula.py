"""Delta(D) from data/delta_formula.json (#1206): a Chebyshev series in zeta, which maps the plane cut along [n_s + 2, 3] onto the disc.
Python's decimal only. D >= 3 as a string, int or float (a float is read exactly):  python3 delta_formula.py 3.1 4 20000"""
import json
import os
import sys
from decimal import Decimal, getcontext


def delta(D, F, digits=50):
    getcontext().prec = digits
    ns = Decimal(F["n_s"])
    u = (2 * (Decimal(D) - 2) - (1 + ns)) / (1 - ns)
    x = 2 * (u - (u * u - 1).sqrt()) - 1
    b1 = b2 = Decimal(0)
    for c in reversed(F["c"][1:]):
        b1, b2 = 2 * x * b1 - b2 + Decimal(c), b1
    return Decimal(F["c"][0]) + x * b1 - b2


if __name__ == "__main__":
    F = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "delta_formula.json")))
    print(*(f"{D} {delta(D, F)}" for D in sys.argv[1:]), sep="\n")
