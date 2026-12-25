#!/usr/bin/env python3
"""crossover.py STATE.npz [...] [--top=17] [--mutate=clock]: the center's late harmonics in the solver's clock against those in proper time at large D.

Forecast: |a_nu(solver)| / |a_nu(proper)| = cosh(nu omega/sqrt(n)), n = D - 2, from one logarithm of strength 1 that the solver's clock splits into two of
strength 1/2 at t*(1 +- i/sqrt n). Prints h_nu sqrt(n)/omega with h_nu = acosh(ratio)/nu, which must tend to 1 as D grows, and the change of that
number's distance from 1 times sqrt(n). --mutate=clock reads the solver's clock twice: the ratio is 1 and the number 0."""
import sys

import mpmath as mp

from late_harmonics import center, late

if __name__ == "__main__":
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--")); top = int(kw.get("top", 17))
    for path in [a for a in sys.argv[1:] if not a.startswith("--")]:
        D, M, p1, c0, Delta = center(path); n, w, r = late(M, D, p1, c0, Delta, top, N=2 * M); row = []
        for nu in sorted(r)[2:]:
            a, b = abs(r[nu][0]), abs(r[nu][1] if kw.get("mutate") != "clock" else r[nu][0]); x = mp.re(mp.acosh(a / b)) / nu * mp.sqrt(n) / w; row.append((nu, a / b, mp.cosh(nu * w / mp.sqrt(n)), x))
        print(f"{'/'.join(path.split('/')[-2:])}  D {mp.nstr(D, 8)}  M {M}  omega {mp.nstr(w, 8)}")
        for nu, q, f, x in row: print(f"   nu {nu:2d}  size {mp.nstr(r[nu][1].__abs__(), 3):>10}  ratio {mp.nstr(q, 7):>10}  forecast {mp.nstr(f, 7):>10}  h sqrt(n)/omega {mp.nstr(x, 6):>9}  (1 - that) sqrt(n) {mp.nstr((1 - x) * mp.sqrt(n), 5)}")
