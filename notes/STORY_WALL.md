# The center, the wall and the end of a rest: how far the picture of a decay goes (#1326)

Notation as in [REST_LENGTH.md](REST_LENGTH.md), p = μ = nh/(2w₀), which is (D − 2)Δ/(4w₀). The numbers are computed,
by [story_wall.py](../solver/newmath/story_wall.py) into `story_wall.csv`. *Seen after* marks what was not forecast.

**Verdict.** The picture of a decay does not hold as a cause.

1. **By definition:** the size of the small part is 0.641 e^(−2(s−1)h) at D 4, so it holds the length of the rest and
   nothing else. "A thicker wall, a longer rest" is p = nh/(2w₀) read twice.
2. **Real, and it fails:** the weakening per unit of p. At D 4 it is close, 18.8 against 15.0 per solution. From D 3.5
   to 7 it goes from 16 % too large to 53 % too small in the logarithm. Near D 4.4 the two curves only cross.
3. **Real, and it fails:** the wave that is seen on the light cone falls by 3.7 to 5.0 per solution, not by 15.
4. **Real, and it holds:** the balance of REST_LENGTH.md (R276). In it the wall weakens nothing. It sets the phase.
5. **The center is no one-way cause.** The center and the light cone are two ends of one condition.

![Left: sizes at D 4. Right: how many times smaller they are in the next solution, against D](../solver/newmath/story_wall.svg)

## 1. Gamow's factor

**The wall has no far side.** The wall p²/ρ² ends at ρ = p/m on the side of the center and rises without bound toward
the light cone, ρ = 0. Its WKB integral to ρ = 1, 0.1, 0.01 is 7.1, 20.1, 33.3 (solution 4, D 4). Only along a light ray
is the weakening finite. This factor K, with the wave set to 1 at the center, has no fitted number. It has one choice,
the place on the cone, here the middle of the rest. Places 0.3 and 0.7 change the falls by at most 7 %.

| D, two highest solutions | sizes fall by | K falls by | off in ln | spreading alone | K over the size, all solutions |
|---|---|---|---|---|---|
| 3.5 | 13.5 | 20.6 | +16 % | 3.0 | 0.97 to 0.64 |
| 4 | 15.0 | 18.8 | +8 % | 2.6 | 1.8 to 0.79 |
| 4.5 | 14.9 | 14.2 | −2 % | 2.3 | 2.4 to 2.7 |
| 5 | 14.3 | 9.7 | −14 % | 2.1 | 2.7 to 15 |
| 6 | 10.7 | 4.1 | −40 % | 1.7 | 3.8 to 183 |
| 7 | 7.3 | 2.6 | −53 % | 1.6 | 6.3 to 198 |

- **At D 4 alone it looks like a hit,** sizes included. That each solution falls by the same factor is no evidence: p
  grows by equal steps and the center's distance with it. Only the fall per p is a statement. It is 1.59 to 2.79 for a
  center's rate of 1.6 to 2.4, where the sizes have 1.93. So it could miss, and does at other D.
- **The wave seen on the cone** (D 4, solutions 3 to 6, exact tails taken off) is 5×10⁻⁴ to 7×10⁻⁶ in mid-rest. It falls
  by 5.0, 3.9 and 3.7 per solution in three parts of the rest. The steady core's own tail, carried along without a wall,
  falls by 4.8 to 5.0. Waves with more turns meet less of the wall: K falls by 11.5 and 7.6 for the next two modes. So
  more arrives than the small part, which is the remainder (R268).
- **In the balance** both sides contain the same wall factor, and it cancels (*by hand*: Γ(−λ)Γ(1+λ) = −π/sin πλ). At
  the center ln|J₋λ(mρ)| changes by 0.06 to 0.11 per solution at D 4, the balance by 1.81 to 1.85. At D 7, where the
  center stands inside the wall, it is 0.25 against 0.30.

## 2. Travel times of light (D 4, exact rays, places and times as parts of the rest)

| solution | light of the center's reversal reaches the cone at | growing part within 25 % of its end value from (read up to 0.7) | that light left the center at | last light before the cone's next reversal left at |
|---|---|---|---|---|
| 3 | 0.291 | 0.33 | 0.02 | 0.54 |
| 4 | 0.265 | 0.40 | 0.06 | 0.52 |
| 5 | 0.248 | 0.44 | 0.09 | 0.51 |
| 6 | 0.236 | 0.38 | 0.06 | 0.50 |

- **"The wave leaves in the first half" is the travel time.** Light from the second half comes too late.
- **The size is settled earlier** (*seen after*): by light that left the center in the first 2 to 9 % of its rest, when
  its rate is not yet steady. What comes later moves the end by at most 0.2 in ln r. The balance collects its integral
  up to half of the rest. So it is a condition on the whole field, no sequence of causes.
- **The center does not fix the rest.** Fields with the h of solution 2 exist for sizes at the center from 4.10 to 4.77
  (`rest_held.csv`), if a push acts at the cone. Only a smooth cone ties the two.
- **Discrepancy:** "the light of the center's reversal" in REST_PARTS.md is that of the strongest gravity in the core.
  It arrives 1.2 later in ln r than the light of the field's reversal.

## 3. What kind of wall

It is neither gravity nor the usual centrifugal term, since the wave is spherical. In ln r and the field as time the
wave equation has constant coefficients: +2 from gravity, a pull, and −n/4 from the spreading (*by hand*). Time runs
slower toward the center, in proportion to r, but light is then uniform in ln r and meets no barrier. The term p²/ρ²
appears only when the wave is asked to repeat with the solution. It is centrifugal for boosts. So the wall stands at the
light cone, not around the center. In mid-rest the wave does not know the period, hence not p (REST_WAVE.md section 4).

| solution 4, D 4, mid-rest: r over that of the cone | 0.78 | 0.61 | 0.37 | 0.14 | 0.05 | 0.02 |
|---|---|---|---|---|---|---|
| p²/ρ², where gravity has 2 and the spreading 0.5 | 4.9 | 2.4 | 1.2 | 0.54 | 0.34 | 0.24 |

## 4. The strongest argument against a decay

A nucleus decays at a random time, and its mean life grows like one over what leaks out. Here the time is the same in
every period, and the rest grows like the *logarithm* of one over the small part. From solution 2 to 6 this part falls
47,000 times. A decay would last 2×10⁹ times longer. This rest lasts 5 times longer. It is an instability with a small
start, not a leak, and a nucleus has no later reversals that it must match.

## 5. Forecasts and outcomes

| forecast | outcome |
|---|---|
| 1. The wall's integral does not settle toward the cone | held |
| 2. K falls by 20 (15 to 28) per solution at D 4 | held, 16.6 to 18.8. The other D empty it |
| 3. The wave seen on the cone falls like K within 0.35 in ln, even odds | **failed:** 1.3 to 1.6 against 2.9 |
| 4. K's fall per p moves by more than 30 % for a rate of 1.6 to 2.4 | held, 75 % |
| 5. ln abs(J) at the center moves by less than 0.3 per solution, D 4 | held, 0.11 at most |
| 6. Light from after 0.5 (0.4 to 0.65) of the center's rest comes too late | held, 0.50 to 0.54 |
| 7. The wall exceeds gravity's 2 only for ρ < p/√2, near the cone | held, r above 0.55 of the cone's |

Written 2027-01-02 07:06 UTC and committed (b5a40a505) before the first number, shortened here. The bars on the other D,
on the 25 % and on the closed form of the arrival were set after the numbers were seen.

**Next test:** disturb the center alone at 0.05, 0.3 and 0.6 of its rest (`center_flow.py`, solution 3, D 4) and read
how far the cone's next reversal moves. Forecast: clearly, little, not at all.

**Reproduce:** `python3 solver/newmath/story_wall.py check` exits 0, and 1 with `--mutate=nowall`, `mass`, `rate`,
`light`.
