# REPORT_1236b: Delta(D) at complex D against the formulas (#1236, S16 step 3)

Machine dh610-fedora, branch `wip/i1236-main`, raw folder `I1236-dh610` (commit 59e9f447a of choptuik-large-d-raw).
The new script `hp/complexd_delta.py` is outside the phase-1 list of files.

Verdict: the continuation to complex D is right to the truncation of M, and the formulas cannot be told apart in the
range reached. No test of f57 against rat is possible at M 32 or M 40 with y ≤ 1/2 at D 5 and y ≤ 1/8 at D 4.

## Points (all |F| ≤ 1e-26, the largest 9.0e-29)

| D | M  | y    | Delta                         | \|F\|   | step  | miss from f57 (re, im) | from rat (re, im)  |
|---|----|------|-------------------------------|---------|-------|------------------------|--------------------|
| 4 | 32 | 1/16 | 3.4462414 - 0.0095963 i       | 1.9e-30 | 1/32  | +3.52e-5, -2.02e-5     | +3.53e-5, -2.01e-5 |
| 4 | 32 | 1/8  | 3.4484548 - 0.0195326 i       | 5.9e-30 | 1/32  | +2.38e-5, -4.09e-5     | +2.41e-5, -4.09e-5 |
| 5 | 32 | 1/16 | 3.2216351 - 0.0146522 i       | 3.1e-31 | 1/32  | +1.58e-7, -6.0e-8      | +1.56e-7, -6.2e-8  |
| 5 | 32 | 1/8  | 3.2214323 - 0.0293196 i       | 6.7e-31 | 1/32  | +1.32e-7, -1.17e-7     | +1.29e-7, -1.20e-7 |
| 5 | 32 | 1/4  | 3.2205983 - 0.0587582 i       | 6.3e-31 | 1/8   | +2.1e-8, -2.06e-7      | +1.5e-8, -2.12e-7  |
| 5 | 32 | 1/2  | 3.2169146 - 0.1183737 i       | 7.4e-30 | 1/4   | -3.52e-7, -3.6e-8      | -3.78e-7, -5.0e-8  |
| 5 | 40 | 1/16 | 3.2216349 - 0.0146521 i       | 2.1e-31 | 1/16  | +2.09e-9, -2.7e-10     | -2.3e-10, -1.65e-9 |
| 5 | 40 | 1/8  | 3.2214322 - 0.0293195 i       | 3.4e-31 | 1/16  | +2.31e-9, -6.9e-10     | -5.6e-10, -3.55e-9 |
| 5 | 40 | 1/4  | 3.2205983 - 0.0587580 i       | 9.0e-29 | 1/8   | +2.66e-9, -2.59e-9     | -3.0e-9, -9.0e-9   |

All rows (D 4 also at y = 1/64, 1/32; D 5 also at 1/32 and 3/32 at M 32) are in the CSVs. The real truncation is
3.849e-5 (D 4, M 32), 1.669e-7 (D 5, M 32) and 2.008e-9 (D 5, M 40), a spread over M against the stored solves (M 192
and M 128), not an enclosure. Every |Delta - f57| is within 3 times the truncation at its D.

## Checks and controls (`complexd_delta.py report`, each control exits 1)

| check                                         | value                           | bar   | control                          |
|-----------------------------------------------|---------------------------------|-------|----------------------------------|
| Delta(conj D) = conj Delta(D), y = 1/16, M 32 | 0.0 (D 4), 1.2e-30 (D 5)        | 1e-24 | `--mutate=3`: 1.9e-2, 2.9e-2     |
| Cauchy-Riemann slope, D 4, M 32               | 2.6e-9 from the real solver     | 1e-8  | `--mutate=2`: 3.1e-1             |
| Cauchy-Riemann slope, D 5, M 32               | 6.9e-11                         | 1e-8  | `--mutate=2`: 4.7e-1             |
| Cauchy-Riemann slope, D 5, M 40               | 3.7e-9                          | 1e-8  | `--mutate=2`: 4.7e-1             |
| formula on the wrong side of the cut          | -                               | -     | `--mutate=1`: exit 1             |

The slope is the cubic fit of Im Delta against the central derivative of main's real solver (Richardson, h = 1/128 and
1/64). The M 40 solver slope at D 5 differs from the slope of f57 by -4.06e-9 and of rat by -2.58e-8; at M 32 and D 4
by -3.21e-4 (f57), the truncation's own derivative.

## Limits

* D 4 at M 32 stops at y = 1/8: legs of 1/16 at y ≥ 0.1 stall at |F| 1.5e-13 or give NaN, and legs of 1/32 take 250-590
  s at load 25. D 5 reached y = 1/2 at M 32 and 1/4 at M 40, both ended by hand; D 5 y = 1 was not reached (legs from y
  = 1/2 halved to 1/64). The task's y = 1/4, 1/2 and 1 at D 4 and y = 1 at D 5 are not solved.
* Newton is needed: a chord iteration on the base factor diverges (contraction a times cond J of about 1e8), and
  `cd.newton_dd_c`'s |dz|/|z| stop ended a leg at |F| 4.4e-24; `leg()` stops on |F|.
* A discriminating test needs D 4 at M 40 or more with y ≥ 1/2, and its legs do not converge beyond 1/8 at M 32.
* The two phase-1 bars (`cr`, `newton`) stay as recorded. No merge, no M 256 factor.
