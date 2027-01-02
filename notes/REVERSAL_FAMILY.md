# REVERSAL_FAMILY: do the solutions follow another member of the exact family? (#1326)

No. Kol's exact reversal is one member, c = c*, of a family with one constant c
([paper/reversal](../paper/reversal/main.tex), Eq. (A1)). The guess was that at high D the solutions follow a member
c = c* (1 + e), e > 0, which passes the static solution without resting. Numerical evidence, on 222 stored states of
solutions 1 to 11 from D = 3.05 to 200: the guess fails.

## Result

The miss is the largest |g − member| over half a period, in percent of the height 2G, with c and a time shift chosen to
make it smallest. g is the rate on the past light cone and G its largest size.

| solution | D = 4 | D ≈ 10 | D ≈ 20 | first harmonic of the push, D ≈ 10 and 20 |
| --: | --: | --: | --: | --: |
| 1 | 5.5 | 12.4 | 26.7 | 2.1, 1.0 |
| 2 | 0.79 | | | |
| 3 | 0.12 | 2.3 | 9.0 | 5.3, 2.3 |
| 4 | 0.023 | 1.5 | 6.7 | 6.7, 2.8 |
| 5 | 0.007 | 1.1 | 5.3 | 7.9, 3.2 |
| 6 | 0.001 | 0.8 | 3.9 | 9.1, 3.7 |

- **Solution 1 has no member.** At none of its 29 dimensions does a member come closer than 4.6 % (D = 4.75). At D = 10
  and 20 the miss is 12.4 and 26.7 %. The first harmonic of the push (F1378) stays at 0.8 to 3.1 % from D = 3.6 on.
- **At D = 10 and 20 solution 1's best member is Kol's reversal itself.**
- **The second constant adds nothing higher up.** In solutions 3 to 11 from D = 3.5 the best member misses at least 0.94
  of what Kol's reversal itself misses. The curve does not fix e there: a small e only changes how a rest ends, outside
  the half period.
- **The lost rests are not explained.** Where solutions 2 to 6 lose their rests, at D = 12, 16, 19, 23 and 28, the best
  member misses by 6.3, 6.1, 5.9, 6.3 and 7.0 %, and the miss grows with D.
- **Period and largest rate do not lie on the family's curve.** Take e from the solution's G. The member's half period
  is then 0.83 and 0.54 of solution 1's at D = 10 and 20. It crosses 1 between D = 4.75 and 8, where the curve still
  misses by 4.6 to 9.5 %.

## c against D

c = c* (1 + e). Two values of e per state are in the CSV: `e`, the member closest to the curve, and `e_of_G`, the member
with the solution's largest rate. They do not agree.

| solution 1, D | 3.05 | 4 | 5 | 10 | 20 | 47 | 74 | 200 |
| :-- | --: | --: | --: | --: | --: | --: | --: | --: |
| `e` | 2 × 10⁻²⁴ | 8 × 10⁻⁴ | 0.011 | 7 × 10⁻²⁴ | 4 × 10⁻²³ | 10⁻²³ | 10⁸ | 10⁸ |
| `e_of_G` | 0.015 | 0.018 | 0.013 | 0.034 | 0.15 | 0.98 | 3.0 | 240 |

An `e` of 10⁻²³ is Kol's reversal. From D = 74 on it sits at the end of the search. In solutions 2 to 11 `e` stays below
2 × 10⁻⁴.

## Why a member cannot be a whole period

The guess needs the member to join its mirror image, g → −g. It does not join smoothly at any D tried.

- At D = 4 a member turns back exactly at +G. Value and slope match its mirror image there, but the curvature does not:
  d²g/dτ² is +0.047 at the least rate and −0.229 at the greatest (e = 0.3).
- Above D = 4 the member passes +G without turning, toward (D − 3)/√(D − 1).

The forecast below says that it joins smoothly at D = 4. That was wrong.

So "the half period of a member" means here the time from its least rate −G to the first later time where it reaches +G.

## Method

On an ingoing light ray of Eq. (A1), with f = y'², p = y'/y and q = y''/y':

    g = -(1 + s q) / (s + q + n p),   tau = -ln y - ln f / (2n) - (s/n) * int dy / sqrt f,   n = D - 2, s = sqrt(D - 1)

`solver/newmath/reversal_family.py` takes e from 10⁻²⁴ to 10⁸. The states are those of
`solver/cauchy/data/cone_data.csv` (hp's polar gauge) and, at D = 4, of `solver/newmath/cone_waves.csv`. No new solve
was made.

Checks, each with a control that fails:

- `exact`: at e = 10⁻²⁰ the member takes Kol's time from g = −0.9 to 0.9 within 10⁻⁵ (`--mutate=s` fails).
- `planted`: half periods made from known members come back with e within 1 % and a miss below 2 × 10⁻⁶
  (`--mutate=s`, `--mutate=back` fail).
- `check`: the statements above from the CSV (`--mutate=swap` fails).

The search stops at e = 10⁸. At high D that is short of the large-e end, and there solution 1's best e runs to the
limit. A member with a larger e has a smaller G, so it misses by at least half of 1 − G(10⁸)/G. That floor is 9.3 % or
more for solution 1 at every D (column `floor_beyond`), so no statement above depends on the limit.

Two grids of one state, where stored (21 pairs), give misses that differ by less than 4 parts in 10⁶. This is the change
between grids, not an error bound.

## Scores

| forecast | result |
| :-- | :-- |
| solution 1 at D = 4 misses by 3 to 10 % | met: 5.5 % |
| solution 1 at D = 10 and 20 misses by more than 10 % | met: 12.4 and 26.7 % |
| its half period is off the member's by more than 10 % there | met: 17 and 46 % |
| solutions 2 to 6 at D = 4 miss by less than 2 %, falling | met: 0.79 to 0.001 % |
| solutions 2 and 3 at D = 4 have half periods within 5 % of the member's | missed: 6 and 13 % |
| the first harmonic of the push beats the family for solution 1 at every D | met |
| the e of another D misses at least twice as far | missed: 26 of 222 states |

The last control did not work. For the higher solutions the curve hardly depends on e, so the e of another D fits as
well.

## Not done

- c > c* was not tried: there y' vanishes on the way, and with it the radius r of Eq. (A1).
- A tanh with its size, rate and center fitted comes closer than the best member in 159 of the 222 states (solution 1 at
  D ≥ 3.6: 0.5 to 1.9 %). It has two numbers more, and no equation is behind it here.
- The search starts at e = 10⁻²⁴, where rounding begins to hide e.
- Solution 2's table entries at D ≈ 10 and 20 are empty: no stored state lies within 1 of those D.

## Reproduce

From the root, with numpy and scipy; `fit` takes about a minute on 6 processes.

    python3 solver/newmath/reversal_family.py exact
    python3 solver/newmath/reversal_family.py planted
    python3 solver/newmath/reversal_family.py fit --procs=6
    python3 solver/newmath/reversal_family.py check

## Forecast

Written at 2027-01-02 06:37 UTC. Looked at before writing: the family itself (its turning points at D 4, 10, 20), the
paper's Sec. II to VI and the tables of cone_number.csv and F1378. No stored rate had been compared with any member.

### The family and the test

Member c of Eq. (A1), c = c* (1 + e), e > 0. On an ingoing light ray, with p = y'/y and q = y''/y',
g = -(1 + s q)/(s + q + n p), and tau = -ln y - ln f/(2n) - (s/n) int dy/sqrt(f), f = y'^2. One half period of a member
runs from its least rate -G to the first later time where g = +G.

Seen before the forecast: at D 4 the member turns back at +G, so it joins its own mirror image smoothly and one c gives
both a half period h and a largest rate G. Above D 4 it passes +G without turning, toward (D - 3)/s.

Measures, on a half period of the solution from its least rate to its greatest:

- A, the curve: c and a time shift chosen to make the largest |g - member| smallest, over the height 2G of the solution.
- B, two numbers from one c: take c from the solution's G and compare the member's h with the solution's h.

Bars: A below 2 % at D 10 and 20 for solution 1: the guess holds.  Below 10 %: near.  B: h within 2 %: on the curve;
within 10 %: near.

### Numbers forecast

| what | forecast | my odds |
| :-- | :-- | --: |
| A, solution 1 at D 4 | 3 to 10 % | 0.6 |
| A, solution 1 at D 10 and 20 | above 10 %: the guess fails | 0.7 |
| B, solution 1 at D 10 and 20 | h off by more than 10 % | 0.7 |
| A, solutions 2 to 6 at D 4 | below 2 %, falling from each solution to the next | 0.85 |
| B, solutions 2 and 3 at D 4 | h within 5 % | 0.5 |
| rival, first harmonic of the push (2 numbers) | beats the family for solution 1 at every D | 0.75 |
| c of another D (same e, own family) | misses at least twice as far | 0.6 |

### Planted case and controls

- Planted: a half period made from a member at D 10 with e = 0.3, run through the same fit, must return e within 1 % and
  a miss below 0.1 %.
- Must fail: the family with s = sqrt(D - 2) in place of sqrt(D - 1) (`--mutate=s`), and time run the other way
  (`--mutate=back`).
- The error of each miss is the change between the two finest state grids, where two exist.
