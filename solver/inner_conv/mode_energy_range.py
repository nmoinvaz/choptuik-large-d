#!/usr/bin/env python3
"""mode_energy_range.py: the numbers of Theorem E of proof/A_all_modes_energy.md for every e = 1/(D - 2) in [0, 13/10000], on 260 intervals of e that
cover the range, in python-flint balls (section 10 of proof/A_all_modes_energy_review.md). Shares no code with mode_energy_check.py.

    mode_energy_range.py [--mutate=wide|bigm|smallX]        exit 0 when every check holds, 1 otherwise

The one input is sup|c| <= m on |u| <= rho, from data/cone_range.csv (boxes 1 and 2). From it alone, with A = ln m, s = e X^2 and t = r = 4 e m^2:
  |E| <= B(s) = 4 A rho/(rho - s)^2 on |u| <= s (Schwarz-Pick), |E_u| <= B(s')/(s' - s) for s < s' < rho (Cauchy),
  P = ((1 + 2 e1) E + 2 e1 u E_u + e1 u E^2)/(1 + e1 u E) (the E equation of proof/A_all.md 1 solved for P), R1 = e1 u (P - 2E),
  C_nl <= q_k a b/(1 - q_k sup|R1|) with |Y|, |Psi| <= sqrt(2 sup P), since P = (Y^2 + Psi^2)/2 on the real segment.
--mutate=wide: the range up to e = 1/198; bigm: m = 3; smallX: X = 1.5, below m. Exit 1 each."""
import csv
import os
import sys
from fractions import Fraction as F

from flint import arb, ctx, fmpq

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
assert MUT in ("", "wide", "bigm", "smallX"), MUT
ctx.prec = 128
q = lambda x: arb(fmpq(F(x).numerator, F(x).denominator))
RHO, X = q(F(41, 1024)), q(F(3, 2) if MUT == "smallX" else F(8, 5))
HERE = os.path.dirname(os.path.abspath(__file__))
rows = {r["box"]: r for r in csv.DictReader(open(os.path.join(HERE, "data", "cone_range.csv"))) if r["end"] == "all"}
use = ["1", "2"] + (["3", "4"] if MUT == "wide" else [])
assert F(rows["1"]["e_lo"]) == 0 and all(rows[a]["e_hi"] == rows[b]["e_lo"] for a, b in zip(use, use[1:])) and all(rows[b]["ok"] == "1" for b in use)
END = F(rows[use[-1]]["e_hi"])


def sup_fields(s, e1, A):
    """upper bounds of |E|, |P| and |R1| on the disc |u| <= s < rho"""
    B = lambda v: 4 * A * RHO / (RHO - v) ** 2
    s1 = (s + RHO) / 2
    E, dE = B(s), B(s1) / (s1 - s)
    P = ((1 + 2 * e1) * E + 2 * e1 * s * dE + e1 * s * E * E) / (1 - e1 * s * E)
    return E, P, e1 * s * (P + 2 * E)


worst = {}
bad = set()


def need(name, ok, e):
    if not ok: bad.add(f"{name} (first at e = {float(e):.6g})") if not any(b.startswith(name) for b in bad) else None


def keep(name, v, e):
    v = float(v.upper())
    if name not in worst or v > worst[name][0]: worst[name] = (v, float(e))


for b in use:
    lo, hi = F(rows[b]["e_lo"]), F(rows[b]["e_hi"])
    m = arb(3) if MUT == "bigm" else q(F(rows[b]["m_upper"])) + arb("1e-10")     # the CSV prints 12 digits, rounded to nearest
    A = m.log(); N = max(1, int((hi - lo) / F(1, 200000)))
    for i in range(N):
        a, c = lo + (hi - lo) * i / N, lo + (hi - lo) * (i + 1) / N
        e = q(a).union(q(c)); e1 = e / (1 - e); s = e * X * X; r = 4 * e * m * m
        need("X > sup|c|", X > m, c)
        need("e m^2 < rho", e * m * m < RHO, c); keep("e m^2", e * m * m, c)
        need("r = 4 e m^2 <= rho", r <= RHO, c); keep("4 e m^2", r, c)
        need("sqrt(r/e) = 2m > X", 2 * m > X, c)
        need("s = e X^2 < rho", s < RHO, c); keep("s = e X^2", s, c)
        if not (r < RHO and s < RHO): continue
        E, P, R1 = sup_fields(s, e1, A); keep("sup|E| on the segment", E, c); keep("sup P on the segment", P, c)
        mx = e * X * m * E
        need("max|c_x| <= 0.1647", mx <= q(F(1647, 10000)), c); keep("max|c_x|", mx, c)
        need("2 sup|R1| <= 0.41", 2 * R1 <= q(F(41, 100)), c); keep("2 sup|R1| on the segment", 2 * R1, c)
        _, _, Rr = sup_fields(r, e1, A); need("sup|R1| < 1 on |u| <= r", Rr < 1, c); keep("sup|R1| on |u| <= r", Rr, c)
        # q_k = (n - 1)/((n + 1)/2 + k) <= (n - 1)/(n + 2) < 1 for k >= (n + 3)/2, written in e
        qk = (1 - e) / (1 + 2 * e); f = (2 * P).sqrt()
        Cnl = qk * (e * X * m * f) * ((1 + e1 * s * E) * f) * 2 / (1 - qk * R1); keep("C_nl", Cnl, c)
        # e k1 = ((1 - e)/2 + e (C0 + 0.1))/(1 - m_x), finite; k1 > (n + 3)/2 iff n m_x + ... > 4, here from m_x (n + 3) >= X m |E bound| > 4
        ek1 = ((1 - e) / 2 + e * (mx / 2 + Cnl + q(F(1, 10)))) / (1 - mx)
        need("1 - m_x > 0 and e k1 finite", mx < 1 and ek1.is_finite(), c); keep("e k1", ek1, c)
        need("k1 > (n + 3)/2", (1 + 3 * e) * X * m * E > 4, c)

print(f"e in [0, {END}], that is D from {F(1) / END + 2} up; boxes {', '.join(use)} of data/cone_range.csv")
for k, (v, e) in worst.items(): print(f"  {k:28s} <= {v:.6g}   (largest on the interval ending at e = {e:.6g})")
if "max|c_x|" in worst: print(f"  k1 at D = {float(1 / END + 2):.2f}: at most {worst['e k1'][0] / float(END):.2f} + 1")
for b in sorted(bad): print("  FAILS:", b)
print("FAIL" if bad else "PASS")
sys.exit(1 if bad else 0)
