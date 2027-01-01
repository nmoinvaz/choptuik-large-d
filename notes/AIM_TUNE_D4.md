# AIM_TUNE_D4: strength tuned and end point refitted, starting near solution 2 at D = 4 (#1331)

## Forecast

Written at 2027-01-01 10:26 UTC, before any run on a border at D = 4. What had been run: the D = 12 borders of
[AIM_TUNE.md](AIM_TUNE.md), and nothing at D = 4. Earlier runs at D = 4, with the end point held or tuned outside the
run, never showed solution 1 after solution 2 ([CASCADE.md](CASCADE.md), [CASCADE_DD.md](CASCADE_DD.md)).

**Claim.** With the strength tuned and the end point refitted at every central zero, a start next to solution 2 at D = 4
goes over to solution 1. On it:

| quantity | forecast |
| :-- | :-- |
| zeros of the central d phi/du, spaced in ln(T − u) by | 1.7227262 (gap ratio 0.17858) |
| largest 2m/r in a half period | 0.53 |
| the two ends of the border separate by, per half period | 100.2 |

**How much double-double can show.** It holds about 32 digits and each half period costs 2. The grid's operators lose
about 5 digits. So 12 zeros shared by both ends, and 10 to 14 would not surprise me. Of these, 0 or 1 are near solution
2, whose fastest mode grows by 65,000 per half period. The approach to solution 1 takes a few more, since its slowest
decaying mode falls by 0.21 per half period. That leaves 8 to 10 zeros on solution 1.

**What would refute it.** All of the following on a border that both ends share for 8 zeros or more, on two grids, with
the known case (a start on solution 1) holding solution 1 through the same code:

- no stretch of 3 or more half periods with gap ratio within 0.01 of 0.1786 and profile within 0.1 of solution 1; or
- such a stretch, but the two ends separate on it by a factor that is not 100.2 within 2 %.

A run that shares fewer zeros, or a known case that fails, decides nothing.
