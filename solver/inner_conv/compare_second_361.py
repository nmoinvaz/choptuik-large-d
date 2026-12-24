#!/usr/bin/env python3
"""compare_second_361.py CENTRE.json SECOND.npz FIRST.npz [--mutate=NAME]

Is the center of a closing run of nk_point.py the second echoing solution, and is it apart from the first?  SECOND and FIRST are
conv.py states (numerical solutions at 21 harmonics: conv.py zero second / first), which share no code with nk_point.py.
Printed: Delta = 2 pi / omega of the center, A = |Y_(0,1)|, omega / W0 (W0 = 2 pi / 1.64389375), and the largest difference of
the scaled coefficients Y_(j,mu) rho^j (mu <= 21) between the center and each state, with the l1 distance
|Y - Y'|_1 + |omega - omega'| over those coefficients.  The l1 distance is a lower bound of the distance in the norm of the
closing runs, whose omega term has weight 1.
Checks (exit 1 when one fails):
  1. the center is within 1e-6 (Delta and A) and 1e-4 (largest coefficient difference) of SECOND: conv.py's truncation error
     at 21 harmonics is about 4e-10 in Delta;
  2. the center is not within 1e-2 of FIRST in Delta (a gap, not a radius);
  3. the two certified balls are disjoint: distance of their omega, and the l1 distance above, against the sum of the radii
     (--r2=2.06e-16 from the closing run, --r1=4.425e-12 for nk_second's radius of the first solution in the original problem).
--mutate=first compares the center with FIRST as if it were SECOND (1 must fail); --mutate=self sets FIRST to the center (2 and 3
must fail); --mutate=radius multiplies r1 by 1e12 (3 must fail)."""
import json, os, sys
from fractions import Fraction
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import conv

args = [v for v in sys.argv[1:] if not v.startswith("--")]; opt = dict(v[2:].split("=") for v in sys.argv[1:] if v.startswith("--") and "=" in v)
mut = opt.get("mutate"); r1, r2 = float(opt.get("r1", 4.425e-12)), float(opt.get("r2", 2.06e-16))
o = json.load(open(args[0])); rho = float(Fraction(o["rho"])); w = float(o["omega"][:40]); W0 = conv.W0
Jc = max(v[0] for v in o["Y"]); K = 21
Yc = {(v[0], v[1]): complex(v[2] + (v[4] if len(v) > 4 else 0), v[3] + (v[5] if len(v) > 4 else 0)) for v in o["Y"]}


def state(path):
    s, x = conv.load(path); D, wn = s.unpack(x); out = {}
    for j in range(min(s.J, Jc) + 1):
        for m in range(-K, K + 1, 2):
            if abs(m) <= s.L: out[(j, m)] = D[j, s.L + m] * (rho / s.rho) ** j
    return out, wn


def dist(Ya, wa, Yb, wb):
    keys = [k for k in Yb if k in Yc]; d = np.array([abs(Ya.get(k, 0) - Yb[k]) for k in keys])
    return d.max(), d.sum() + abs(wa - wb)


Ys, ws = state(args[1]); Yf, wf = state(args[2])
if mut == "first": Ys, ws = Yf, wf
if mut == "self": Yf, wf = {k: Yc[k] for k in Yf}, w
if mut == "radius": r1 *= 1e12
print(f"center: rho {rho:.6f} omega {w:.12f} Delta {2 * np.pi / w:.12f} A {abs(Yc[(0, 1)]):.10f} omega/W0 {w / W0:.10f}")
print(f"SECOND (conv.py): omega {ws:.12f} Delta {2 * np.pi / ws:.12f} A {abs(Ys[(0, 1)]):.10f} omega/W0 {ws / W0:.10f}")
print(f"FIRST  (conv.py): omega {wf:.12f} Delta {2 * np.pi / wf:.12f} A {abs(Yf[(0, 1)]):.10f} omega/W0 {wf / W0:.10f}")
ms, ls = dist(Yc, w, Ys, ws); mf, lf = dist(Yc, w, Yf, wf)
print(f"center - SECOND: largest coefficient {ms:.3e}, l1 {ls:.3e}; center - FIRST: largest coefficient {mf:.3e}, l1 {lf:.3e}")
ok = [bool(abs(2 * np.pi / w - 2 * np.pi / ws) < 1e-6 and abs(abs(Yc[(0, 1)]) - abs(Ys[(0, 1)])) < 1e-6 and ms < 1e-4),
      bool(abs(2 * np.pi / w - 2 * np.pi / wf) > 1e-2), bool(abs(w - wf) > r1 + r2 and lf > r1 + r2)]
print(f"omega distance to FIRST {abs(w - wf):.3e}, l1 distance {lf:.3e}, sum of the radii {r1 + r2:.3e}")
print("checks (is SECOND; apart from FIRST; balls disjoint):", ok)
sys.exit(0 if all(ok) else 1)
