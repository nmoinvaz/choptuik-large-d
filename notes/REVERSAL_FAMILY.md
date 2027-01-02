# REVERSAL_FAMILY: do the solutions follow another member of the exact family? (#1326)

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

- Planted: a half period made from a member at D 10 with e = 0.3, run through the same fit, must return e within 1 % and a
  miss below 0.1 %.
- Must fail: the family with s = sqrt(D - 2) in place of sqrt(D - 1) (`--mutate=s`), and time run the other way
  (`--mutate=back`).
- The error of each miss is the change between the two finest state grids, where two exist.
