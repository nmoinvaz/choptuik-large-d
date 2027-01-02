# What a period of a higher solution is made of, and what ends a rest (#1326)

Notation as in [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) and [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md): g = √2 dφ/d ln r
on the past light cone, s = √(D − 1), n = D − 2, h half a period, τ = −ln r. A *rest* is the time with |g| > 0.9.
Everything is *numerical evidence* unless marked. Script: [rest_parts.py](../solver/newmath/rest_parts.py), table:
[rest_parts.csv](../solver/newmath/rest_parts.csv).

**Verdict.**

1. **In four dimensions a period is two reversals and two rests, and only the rests grow.** Outside the rests solutions
   2 to 6 spend 3.914, 3.963, 3.953, 3.949 and 3.948 per period. Two exact reversals take 3.948, with nothing fitted.
   Solution 1 reaches |g| = 0.82 and has no rest. The number depends on the bound 0.9, its constancy does not.
2. **A small part that grows ends the rest.** After a reversal 1 − |g| fades at the rate 2(s + 1) and a part grows at
   2(s − 1) until the next one (both rates *exact* for the exact reversal). Its size at the last reversal is about 0.641
   e^(−2(s−1)h) at D 4. From one solution to the next it falls by the factor e^(2(s−1)Δh).
3. **That factor is largest near D = 4 and no law of its own.** From solution 3 to 4 it is 12.9 at D 3.2, 15.0 at D 4.1
   and 7.2 at D 7. From solution 2 to 3 it rises again toward D = 3. With the step 4w₀/n of h it is exp(16 arcoth(s)/(s
   + 1)) (*by hand*): 10.80 at D 6 and 7.47 at D 7. The solutions climb toward it, to 10.69 and 7.39.
4. **The growing part is a remainder.** It is not there in its final size after a reversal. At D 4 the part made up to τ
   swings between −25 and +23 times its final size in solution 6, −4 and +6 in solution 5, and is within 11 % of it one
   unit of τ after the light of the center's reversal has reached the light cone. That time is not separated from a
   fixed share of the rest. One D and one table of 240 points.
5. **A centrifugal wall stands between the light cone and the center.** A small wave that repeats with the solution
   obeys Z″ + Z′/ρ + (m² − μ²/ρ²)Z = 0 with m² = 2 − n/4 and μ = nh/(2w₀) (PERIOD_CLOSURE.md, whose argument has a gap):
   the radial equation of a particle with the wall μ²/ρ². The center stands at m w₀√(F² − 1) times the wall's edge, F
   its mean rate: 2.8 to 3.0 at D 4, 1.6 to 1.75 at D 5, 1.08 to 1.14 at D 6, 0.75 to 0.79 at D 7. So it enters the wall
   between D 6 and 6.5, where the step of the period no longer depends on the center.

**Not shown:** what sets the size of the growing part. The size and the length of the rest determine each other.

## Reproduce

```sh
python3 solver/newmath/rest_parts.py write
python3 solver/newmath/rest_parts.py check
```

Both exit 0. Planted faults that exit 1: `check --mutate=law`, `rate`, `fade` and `mass`.

## Light and the rest

Looked for in relations.csv: a quantity of light that gives the length of a rest.

- **Turns of light do not count the solutions.** On the ring at complex radius light makes 0.641, 1.211, 1.814, 2.442,
  3.079 and 3.728 turns in half a period for solutions 1 to 6 at D 4 (hidden_horizon_rings.csv,
  waves_higher_rings56.csv). The steps, 0.570, 0.603, 0.628, 0.637 and 0.648, are neither equal nor a simple fraction.
- **Light and field share the period exactly** (R012): at D 4 half a period is w(1 + J), w what a light ray beside the
  cone collects and J what the field adds. From solution 3 on w is 1.32 and J grows by 1.39 to 1.41 per solution.
- **The pole at complex time beside each reversal does not set the growing part** (*by hand*). Its distance changes by
  0.01 to 0.02 per solution (center_pole.csv), far too little for a factor of 15, and with the wrong sign.
