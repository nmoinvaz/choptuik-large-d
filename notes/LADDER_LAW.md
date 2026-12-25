# A law for the list of echoing solutions at D = ∞ (#1326)

Work in progress, 2026-12-25. Script: `solver/inner_conv/ladder_law.py`.

## Forecast, written 2026-12-25 18:51 UTC, before any solve of solution 8 at D = ∞ was read

From `ladder_law.py forecast` (the two conditions of the script's docstring; gR, gI and A²/⟨F²⟩ continued from the lower solutions as
polynomials in 1/(n + 1)). The same code, given solutions 3 to 6, gives solution 7 to 8×10⁻⁶ in A and 1.9×10⁻⁴ (low) in ω.

| solution | A | ω/ω₁ | Δ |
|---|---|---|---|
| 8 | 6.6739 ± 0.0003 | 1.5282 ± 0.0002 | 1.0757 ± 0.0002 |
| 9 | 7.0275 ± 0.0010 | 1.5849 ± 0.0006 | 1.0373 ± 0.0004 |

The ± is the miss I expect, no bound. A miss of more than three times that refutes the law as used here.

**Withdrawn as a test, 19:10 UTC.** Plain polynomials predict solution 8 as well as the law does (A² and ω² as cubics in √(n + 1): 6.6739
and 5.8411). Solved at M 17, solution 8 has A 6.67447 and ω/ω₁ 1.52824: ω inside the stated miss, A at twice of it. Neither says anything
for the law.

## The far forecast, written 19:21 UTC

`ladder_law.py far` uses solutions 1 to 7 only and was committed at 19:11 UTC (89b641ad1, `data/ladder_law_far_forecast.csv`), with sixteen
plain polynomials as nulls. Seen by then: 8 to 12 at M 17. Seen by 19:21: 13 and 14 as well. Nothing above 14.

| n | law: ω | A | k | phase step − 2π | step of ω² | nearest null minus law, ω and A |
|---|---|---|---|---|---|---|
| 20 | 7.955 | 10.029 | 0.0479 | 0.072 | 2.35 | +0.062 and −0.074 (A², ω² quadratic in √(n + 1)) |
| 30 | 9.288 | 12.059 | 0.0426 | 0.052 | 2.27 | +0.113 and −0.141 (the same) |
| 40 | 10.425 | 13.764 | 0.0398 | 0.041 | 2.22 | +0.160 and −0.208 (the same) |

**Pass:** at n = 20 ω and A within 0.03 of the law, at 30 within 0.055, at 40 within 0.08 (half the distance to the nearest null), with a
solve error below a tenth of that. The phase step minus 2π must fall with n and stay below 0.1 from n = 20 on. **Fail:** anything else. The
law's limits, with nothing fitted: phase step 2π, k → 0.02726, step of ω² → 1.932, step of A² → 4.008, step of ⟨F²⟩/2 → 2.048.
