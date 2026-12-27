#!/usr/bin/env python3
"""nk_point_errv_check.py CENTRE.json J M: the chain on the moduli, Matrices.weighted, at a finite D (nk_point.py --errv=weighted; #361, proof/A_all_second_box.md section 2).

The rounding of V is bounded by gamma times the chain run on the moduli of every operand, and at e > 0 that chain has E's iteration in it. Three tests:
(1) with 12 steps on both, weighted(wt) is what the float chain gives when its operands are replaced by their moduli, to 1e-12, on every column but w's;
(2) weighted(wt) is at least the column sum of wt |V|, on every column but w's;
(3) V in float64 and in 128-bit arb, on the same operands taken as exact and with 12 steps each, differ in every column, w's too, by at most gamma times weighted
(gamma of the float64 chain's own step count, the smaller one). (3) is slow: give a small J, M, M2 and cuts.
CENTRE is any saved center at a finite D. --mutate=short gives weighted one step and must fail (1); --mutate=small takes weighted / 1000 and must fail (2);
--mutate=tight takes gamma / 10000 and must fail (3): at D = 20002 the true error is 4e-4 of the
bound, so gamma / 1000 still passes. The options of nk_point.py apply, and --N1, --Lm give the matrices smaller cuts than E's enclosure has."""
import copy
import json
import sys
from fractions import Fraction

import numpy as np
from flint import acb, arb, ctx

from nk_point import Matrices, Point, kw

f, J, M = [v for v in sys.argv[1:] if not v.startswith("--")][:3]
D = json.load(open(f))["D"]
assert D != "inf", "at D = infinity there is no iteration"
e = 1 / (Fraction(D) - 2)
pt = Point(arb(e.numerator) / e.denominator, Fraction(kw.get("rho", "41/1024")), int(J), int(M), lambda *v: None)
full, w, Eh = pt.load(f)
pt.defect(pt.real(full), w, Eh, True, 5)
pt.st.derivative_fields()
N1 = int(kw.get("N1", pt.N1))
mt = Matrices(pt.st, pt.J, pt.M2, int(kw.get("Lm", pt.Lm)), N1, pt.tol)
rows, steps = len(mt.jr), mt.m_it
wt = np.ones(rows)
under = mt.weighted(wt)[:-1] / (1000 if kw.get("mutate") == "small" else 1)
entries = (wt[:, None] * np.abs(mt.V)).sum(0)[:-1]
above = bool(np.all(under * (1 + 1e-12) >= entries))

both = mt.weighted(wt)                                  # as many steps as the float64 chain took
gam = mt.gamma() / (10000 if kw.get("mutate") == "tight" else 1)


def chain(to, dt):
    c = copy.copy(mt)
    c.f, c.b, c.a, c.h, c.dt, c.tol = {k: to(v) for k, v in mt.f.items()}, to(mt.b), to(mt.a), to(mt.h), dt, 0.0
    V = np.empty((N1 + 1, len(mt.o), mt.nc), dt)

    def take(c0, nk, P):
        V[:, :, c0 : c0 + nk] = P

    c.sweep(take)
    return V.reshape(rows, mt.nc)


ctx.prec = 128
exact = chain(np.vectorize(acb, otypes=[object]), object)
float64 = chain(np.asarray, complex)
err = np.array([float(sum((abs(exact[r, c] - acb(complex(float64[r, c]))) for r in range(rows)), arb(0)).upper()) for c in range(mt.nc)])
part = err / (gam * both)
rounding = bool(np.all(part <= 1))

mod = copy.copy(mt)
mod.f, mod.b, mod.a, mod.tol = {k: np.abs(v) for k, v in mt.f.items()}, np.abs(mt.b), np.abs(mt.a), 0.0
t = np.zeros(mt.nc)


def put(c0, nk, P):
    t[c0 : c0 + nk] = (wt[:, None] * np.abs(P).reshape(rows, nk)).sum(0)


mod.sweep(put)
mt.m_it = 1 if kw.get("mutate") == "short" else mod.m_it
on = mt.weighted(wt)
off = float(np.max(np.abs(on[:-1] - t[:-1]) / t[:-1]))
same = off < 1e-12
print(f"D {D}: the chain took {steps} steps; {mod.m_it} on the moduli, weighted {mt.m_it}; largest relative difference {off:.1e}")
print(f"weighted over the column sums of |V|: at least {float(np.min(under / entries)):.3f}, at most {float(np.max(under / entries)):.3g}")
print(f"rounding of V, {mt.nc} columns of {rows} rows: true error over gamma weighted at most {part.max():.3g}, w's column {part[-1]:.3g}")
ok = same and above and rounding
print(f"{'PASS' if ok else 'FAIL'}: (1) same as the float chain on moduli {same}, (2) at least |V| {above}, (3) rounding within the bound {rounding}")
sys.exit(int(not ok))
