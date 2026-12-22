#!/usr/bin/env python3
"""Review of proof/B3_scope.md 15 (#364), A3: the offset d = sum_{k>=5} e^k c_k(0) between the light-cone gauge (c_k(1) = 0) and
the gauge c(0) = c^K(0), at M = 3, from the ORIGINAL model's series (b8m3_ref.py's solver, via b8m3_review_direct.series).
Prints |c_k(0)|_1 for k = 5..kp and the ratios; the estimated d0 = |c_5(0)|_1 (1 + ratio e^-L ...) at the closure's ln n.

    python3 b8m3_review_c5.py [--kp=7]      exit 0 iff |c_5(0)|_1 < 6.1e7 (the d0 that closes the bootstrap, B3_scope 15.1)
"""
import os
import sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
sys.argv = [sys.argv[0]]
import mpmath as mp                       # noqa: E402
import b8m3_review_direct as D            # noqa: E402

mp.mp.dps = 50

kp = int(OPTS.get("kp", "7"))
P, M, be, c, mod, om = D.series(kp, lightcone_all=True)
vals = []
for k in range(1, kp + 1):
    s = mp.mpf(0)
    for kk in D.E:
        for (i, j), cf in c[kk].terms():
            if i == k and j == 0:
                s += abs(mp.mpc(D.REF._q(cf.x), D.REF._q(cf.y)))
    vals.append(s)
    print(f"|c_{k}(0)|_1 = {mp.nstr(s, 6)}" + (f"  ratio to previous {mp.nstr(s / vals[-2], 4)}" if k > 1 and vals[-2] else ""))
ok = vals[4] < 6.1e7
print(f"|c_5(0)|_1 = {mp.nstr(vals[4], 6)} against the closing d0 = 6.1e7: factor {mp.nstr(6.1e7 / vals[4], 4)}")
sys.exit(0 if ok else 1)
