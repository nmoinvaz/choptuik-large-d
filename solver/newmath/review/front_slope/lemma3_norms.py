#!/usr/bin/env python3
"""lemma3_norms.py: the two weight bounds for L_E^-1 - 1 behind Lemma 3 of proof/FRONT_SLOPE.md (#1326 review).

    lemma3_norms.py [--mutate=noI]

L_E^-1 multiplies u^j by 1/(1 + 2 e1 (1 + j)), e1 = e/(1 - e), and I = 1/2 int_0^u takes u^j to u^(j+1)/(2 (j + 1)).  On A(s) = weighted l1 with norm
sum |f_j| s^j the norm of either operator is a supremum over j (the harmonics do not couple).  Three suprema at s = r' = 41/1280, against e:
  same     L_E^-1 - 1 from A(r') to A(r'): a mode's product Y0 y is only in A(r')
  gap      L_E^-1 - 1 from A(rho) to A(r'): what the note's step (ii) bounds; it applies to background fields only
  withI    I (L_E^-1 - 1) from A(r') to A(r'): the form in which the mode's own variation enters K
The check passes when 'withI' is at most r' e1 for every e (so it is O(e)), 'same' stays above 0.9 (so it is not), and 'gap' is at most 10 e.
--mutate=noI drops I from 'withI' and must exit 1.  j runs to 4 000 000, past 100/e1 for every e used.  Needs no long double."""
import sys

import numpy as np

mut = "--mutate=noI" in sys.argv[1:]
rho = 41 / 1024; r = 4 * rho / 5
j = np.arange(4_000_000, dtype=float)
bad = 0
print("      e         same        gap      gap/e      withI    withI/(r' e1)")
for e in (1e-2, 1e-3, 1e-4):
    e1 = e / (1 - e)
    m = 2 * e1 * (1 + j) / (1 + 2 * e1 * (1 + j))
    same = m.max()
    gap = (m * (r / rho) ** j).max()
    withI = (m * (1 if mut else r / (2 * (j + 1)))).max()
    ok = withI <= r * e1 and same > 0.9 and gap <= 10 * e
    bad += not ok
    print(f"{e:9.0e}  {same:9.6f}  {gap:9.3e}  {gap / e:6.3f}  {withI:9.3e}  {withI / (r * e1):10.6f}  {'ok' if ok else 'FAIL'}")
print("FAIL" if bad else "PASS")
sys.exit(1 if bad else 0)
