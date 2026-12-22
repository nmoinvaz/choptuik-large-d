#!/usr/bin/env python3
"""Review of proof/B3_scope.md 15 (#364): Lemma R's identities I1 to I4 (b8m_identities.run) at M = 3 with K = 3 and K = 4, the
truncation the certificate uses (b8m_identities.py itself runs M = 3 at K = 2 only).  The profile there is b8m_identities' generic
one; the identities are algebraic in the series, so they hold or fail for every profile.
    python3 b8m3_review_ident.py [--mutate=rho2old|q]    (the mutations of b8m_identities.py: must exit 1)
"""
import os
import random
import sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp                       # noqa: E402
import b8m_identities as ID               # noqa: E402

mp.mp.dps = 80

rnd = random.Random(20261223)
ok = True
for M, K in ((3, 3), (3, 4)):
    wst = ID.run(M, K, rnd)
    good = all(v < mp.mpf(10) ** -40 for v in wst.values())
    ok &= good
    print(f"M = {M}, K = {K}: " + ", ".join(f"{k}: {mp.nstr(v, 3)}" for k, v in wst.items()) + ("  OK" if good else "  FAIL"), flush=True)
print("IDENTITIES HOLD AT M = 3, K = 3, 4" if ok else "AN IDENTITY FAILS")
sys.exit(0 if ok else 1)
