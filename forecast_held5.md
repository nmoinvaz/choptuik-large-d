# held5 forecast (#1326), written before the first field at D 5

Written 2027-01-02, before any D 5 field is solved. State of the work then: `rest_held.py`, `rest_length.py` and
`rest_gain_held.py` take n from --D and give every D 4 row and output as before (enter: all 120 rows bit-identical;
tails, line, wave, paths, gain check: same text). Nothing is solved at D 5 yet. The half periods of the solutions at D 5
(Delta/2 of the stored states): solution 2 2.9591, solution 3 4.2707, solution 4 5.5848.

## Points

1. **The turn from solution 2 to 3 at D 5 is one full turn** (1 - c/c_t, c_t the closed form of the tails, read along
   the line of the solutions, each field from two pairs of pushes). Bar: 0.9 to 1.1 of a turn, never back. Basis: at D 4
   it is 1.00 (2 to 3) and 0.96 to 1.01 (3 to 4).
2. **Size of the core's part over the tails' part** (|1 - c/c_t|) along that line: 0.8 to 1.25, and 1.0 within 0.15 at
   the two solutions. Basis: D 4 gives 0.79 to 1.05 for the tails over their closed form, and the note has 0.99 for
   solution 3 at D 5. Weak: D 5 was only read at one solution.
3. **Miss of the calculated gain, e^(-pL)(a + b k), p left free.** Two rivals: p = 1.5 (the second round of the wave,
   r^(-n/2) with n = 3) and p = 1 (as at D 4). My guess is p = 1.5 with 40 % odds, p = 1 with 25 %, and D 5 not deciding
   with 35 %. The rule, written now: D 5 decides for a rival when |p - rival| < 0.25 and the spread of p over the fit
   choices (fields within h of a solution left out or not, the window of L, with or without the b k term) is below 0.25
   and the other rival is more than 2 spreads away. Otherwise I say it does not decide. The constant 0.6 (calculated
   over needed at D 4) is not expected to carry over: at D 5 C is 1.5 to 1.7 at the solutions (notes/REST_LENGTH.md
   section 2).

## Costs

- One D 5 field with a second reading: 1 to 4 minutes on one core (D 4: about 1 minute). Load of a state into
  `Solution`: 70 to 80 s, 1.2 GB peak.
- The 2-3 line, 14 fields: 1 to 1.5 hours. The 3-4 line and 6 fields off the line: another 2 hours. Memory: at most 3
  processes, each under 1.5 GB.
- Newton's method may fail to settle at 28 points for solution 3 (as the note says); 32 or 36 points are then tried,
  each 1.3 to 1.6 times slower.

## Run r2 (line 2 to 3 at D 5), forecast written 2027-01-02 09:08 UTC before its first field

- Starts (r1, float64, rest_held.py start): solution 2 N28 closes (h 2.95908, A 2.57764); solution 3 N32 closes with
  pushes 9e-7 (h 4.27073, A 3.66805), N36 does not close in 33 min; solution 4 N32 does not close (singular matrix), so
  the 3-4 line has no start yet.
- Walk from solution 2 to 3 in steps of 0.15 (first pair 20,38, second pair 14,27, 32 points, 14 pieces): 10 to 14
  fields, 2 to 5 min each, one process under 1.5 GB; whole run 30 to 60 min. Stop rule: --limit=3000 s and ulimit -t
  5400; the walk stops by itself when the step falls under 0.01.
- Expect every second reading within 5 % of the tails' part (at D 4 it was), core/tails moving from 1.0 through about
  0.8 and back to 1.0 at solution 3.

## Run r3 (gain write at D 5), forecast 2027-01-02 11:11 UTC

17 kept states, 2 processes, each field 5 to 10 min (Newton again, then the course): 45 to 90 min, under 1 GB per
process. Result: the calculated gain follows the measured within 10 % and 0.05 of a turn at 15 or more of the 17 fields
(D 4: 18 of 25).

## Run r4 solution 4 at D 5, 36 points, pushes 10,20 (made 2027-01-02 11:39 UTC, before the result)

- Closes (pushes below 1e-5): 20 %. Tries so far: 32 points with pushes 14,27 (no, pushes -3.2e-3), 40 points (no,
  overflow).
- If it closes it takes 30 to 60 min and 1.8 GB. If not, the 3-4 line is reported as not done and not tried again.

## Scores (2027-01-02 11:41 UTC; every number from a file of the branch or of r1 to r3)

| Forecast | Result | Score |
|---|---|---|
| Turn from 2 to 3 is 1 (0.9 to 1.1, never back) | core over tails turns by -1.005 in 9 fields, monotone; the repo's bar counts 0.825 because 3 fields are left out (two over the size bar 1e-5, one over the 5 % second-reading bar) | hit for the turn, not for the repo's count |
| Core over tails 0.8 to 1.25, 1.0 within 0.15 at the solutions | 0.710 to 1.042; 1.000 and 1.023 at the solutions | low end missed (0.71, 0.74 at h 3.22 to 3.40), solutions hit |
| Second readings within 5 % | 7 of 9 fields on the line; off-line fields 2.7 to 6.1 % | partly missed |
| Rival powers: 1.5 (40 %), 1 (25 %), not deciding (35 %) | does not decide (rms 0.34 against the bar 0.06) | the 35 % branch |
| Calculated gain within 10 % and 0.05 of a turn at 15 of 17 fields | 0 of 13 fields that are no solutions; 0.32 at solution 2 and 2.07 at solution 3 (measured 1.00 and 1.01) | missed |
| r2 walk 30 to 60 min, 2 to 5 min per field | 3700 s and 3455 s for 2 walks, 5 to 12 min per field beside the other run | missed (slower) |
| Gain write 45 to 90 min | 866 s with 2 processes | missed (faster) |

## Run r4 polish of the two fields over the size bar (made 2027-01-02 11:42 UTC)

`walk` from the kept state of h 4.16527 and of solution 3, no way given: one more Newton step, one row each, second
reading 14,27 as before. Forecast: both come under size 1e-5 in one or two steps, 6 to 12 min each, and c over the tails
moves by less than 1 %. If a size stays over 1e-5 the float64 floor of this solve is near 1e-5 and the field stays out
of `line`.

Scored 2027-01-02 11:51 UTC: each polish took 131 and 134 s of Newton and 400 and 520 s in all (forecast 6 to 12 min,
hit). The sizes are 1.05e-5 and 1.78e-5 after one step, still over 1e-5, so the float64 floor of this solve is near 1e-5
and both fields stay out of `line` (missed). c over the tails moved by less than 1 % (core over tails 1.026 and 1.010
against 1.026 and 1.023; hit). The turn of 1.005 is not an effect of the fields left out.

Scored 2027-01-02 12:08 UTC: solution 4 at D 5 with 36 points and pushes 10,20 does not close (pushes 7.1e-3 and 4.1e-4
after 1751 s, 2.4 GB peak; forecast 20 % closes, hit as a no). Not tried again. The 3-4 line has no start and is not
done.

Correction of the premise of the gain forecast, 2027-01-02: at this bar D 4 has 7 of 25 fields that are no solutions
within it (notes/REST_GAIN_REVIEW.md section 6, and `rest_gain_held.py check`), not 18 of 25 as the forecast line said.
D 5 has 0 of 13.

## Round 2 after the rebase onto origin/merge/batch478 (made 2027-01-02 12:14 UTC, before any number of it)

The spline of ln r changed `reversal_core.State.level`. The courses of `rest_gain_held.course` come from
`center_flow.Solution`, which calls only `reversal_core.readers()` (the state reader), and from the cone's rates of the
held field itself, so they do not use `level`.

1. **Rerun of the D 5 gain tables:** every row of rest_gain_held_D5.csv and _course.csv comes back unchanged to the
   printed digits (65 %). If it moves, it moves by under 0.05 in size at solutions 2 and 3 and the count stays 0 of 13
   fields within 10 % and 0.05 of a turn. Then 0.32 and 2.07 do not come from the clock v.
2. **Far reading, solutions 2 and 3 at D 5,** `Reading.closed` of center_exact.py at z = 1.5 and 2 on the center course
   of the held state, the exact wave from 0.2 to 0.55 of the rest. Its size is 1 at a solution.
   - Solution 3: 0.8 to 1.2 at z = 1.5 and 2 (45 %).
   - Solution 2: off from 1 by more than 0.3 at z = 2 (60 %), since its rest is 2.96 long and the tails of the later
     reversals are not small there.
   - Both within 0.9 to 1.1 at z = 2, so that 0.32 and 2.07 are a matter of the place of reading: 25 %.
   - Far reading differs from the inner reading (0.6, 1) by more than 0.2 at both solutions: 70 %.
   - The change from z = 1.5 to 2 is under 0.1 at both (40 %).
3. **Center check:** the clock v of the exact center against that of the held state within 3e-3 at both solutions (75
   %).
4. **D 4 checks text for text** against the outputs made at d65ccf59f (`rest_held.py line`, `paths`, `wave`;
   `rest_gain_held.py check`): identical (80 %). A difference comes from the line45 commits, and I name it.
5. **Time:** the rerun of the gain tables with 2 processes, 866 s before: 10 to 20 min. The far reading, 5 to 15 min
   per solution for the field integration.

### Score of round 2 (2027-01-02 13:35 UTC)

1. **Rerun:** right for the rebase, wrong for the table. On the rebased courses the gain at solutions 2 and 3 is 0.318
   and 2.070 as before, and `rest_gain_held_D5_course.csv` is byte-identical. But `gain()` held two constants written
   for n = 2 (the shift of the cone's T, h S/sqrt(n) for h sqrt(n) S/2, and the tail's growth rate, 1/sqrt(n) for
   sqrt(n)/2). With them fixed the table moves by 0.2 to 1.3 in size (solution 2: 0.32 to 0.52, solution 3: 2.07 to
   0.93, the 13 fields 0.19 to 1.25), and the count stays 0 of 13. So 0.32 and 2.07 did not come from the clock v, and
   they were not a matter of the place of reading: they were the code.
2. **Far reading:** the center's far tail grows at both solutions, so no size is near 1 at z = 1.5 or 2.
   - Solution 3 in 0.8 to 1.2: no (open 6.67 at z 1.5, closed 1.43 and 2.10 with the exact wave).
   - Solution 2 off from 1 by more than 0.3 at z = 2: yes (1205 to 5678).
   - Both within 0.9 to 1.1 (a matter of place): no, as the 25 % allowed.
   - Far differs from inner by more than 0.2 at both: yes.
   - Change from z 1.5 to 2 under 0.1: no.
3. **Center check:** yes. v 0.4657 and 0.4657 (solution 2), 0.5178 and 0.5177 (solution 3); A equal to 4 digits.
4. **D 4 text:** `paths`, `wave` (txt and csv) and `rest_gain_held.py check` identical, exit 0. `line` is identical in
   its first 36 lines and adds 7 lines, the 4-5 line, from b71b37707 (line45). Hit, with the difference named.
5. **Time:** rerun 2056 s (34 min, above the 10 to 20; the far run and a second reader shared the cores). Far reading
   481 to 854 s for both solutions, inside 5 to 15 min per solution.

## Round 3 forecast (2027-01-02 13:40 UTC, before any flip_wave number at D 5 and before the derivation of step 1)

State then: `flip_wave.py` reads D 4 solutions 3 to 6 at 0.97 to 1.05, four D 4 held fields within 0.12 of the measured
value in three of four (the fourth misses by 0.30), and at D 5 only solutions 4 and 5 (0.92 to 1.10). Nothing of mine is
read with it. Inputs: the courses of my own D 5 states through `rest_gain_held.harmonics`, put into
`center_exact.Center`, curves 5 and 6, as the note's own table does for D 4.

Fields, chosen by the measured gain of `rest_gain_held_D5.csv` alone: solutions 2 and 3, and from the 13 others every
second one of the list ordered by |measured − 1|, ranks 1, 3, 5, 7, 9, 11: 3.624_2.981, 3.624_3.081, 3.399_2.943,
3.906_3.365, 3.399_3.093, 3.219_2.793. If time allows, also 3.074_2.674 and 4.165_3.580 (the two nearest to a solution).

1. **Step 1** (derivation): sqrt(2) phi = sigma holds for every n. h S/2: holds for every n as the shift of the
   light cone's T against the field's rise, which carries h S/2 through the cone's own course (80 %). If it does not, the
   fix moves `course()` and with it the D 5 course CSV.
2. **Solutions 2 and 3 at D 5, whole loop** on curves 5 and 6:
   - Weight digits hold (two weights agree within 0.03 on both curves, both solutions): 70 %.
   - Solution 3 within 0.12 of 1 on both curves: 45 %. Solution 2: 30 %. Both: 20 %.
   - Where one misses, the small field at the reversal (rms column) is above 0.1 there: 70 %.
3. **Six held fields:** within 0.12 of the measured value (complex plane) on both curves: 3 of 6 or more, 40 %; 6 of 6,
   8 %. The two at the largest misses (3.624_2.981, 3.624_3.081, measured size 1.7 and 2.1 away from 1) are the ones
   that fail first (65 %).
4. **Step 3:** the miss of the solutions (|whole − 1| on curve 6 against the rest's L) decides between e^(-L) and
   e^(-1.5 L): 25 %. Noise forbids it again: 60 %. Decides for "neither": 15 %.
5. **Time:** one center's two curves at D 5 take 1 to 5 min (up to a minute at D 4); 8 to 10 centers inside 1 h.

Added 2027-01-02 13:59 UTC, before any of these is read: step 3 needs the fit over many fields, so the other seven fields
are read too (3.074_2.674, 3.399_2.993, 3.399_3.056, 3.624_3.018, 3.624_3.131, 4.021_3.461, 4.165_3.580), on curve 5 and 6
as the first six. Seen before this line: solution 3, curve 5 0.85 at -0.005 turns, curve 6 1.28 at -0.08 (weight error
0.058, summand 997); solution 2 curve 5 2.87 at -0.21, curve 6 1e20 (digits gone). `middle()` failed for h below 3.7
(two roots in 0.1 to 0.95, none of the bracket's sign): fixed by a scan when the first bracket fails.

### Round 3 score (2027-01-02 14:50 UTC)

Read with `flip_wave.py d5` (15 centers, curves 5 and 6, about 40 min on 3 processes). Solution 3 came back at 0.85319
at -0.00533 of a turn on curve 5 as in the first run.

1. **Step 1:** hit in result, not in the reason. Both constants hold at n = 3. The reason I forecast (a shift of the
   cone's T against the field's rise) was not derived: what was done is a control. `d5 ... --mutate=hs` (h S sqrt(n/2)/2
   in place of h S/2) moves the small field's rms at the reversal of solution 3 from 0.014 to 0.58 and the whole sum from
   0.85 to 5.9; a scan of the constant's shift finds the minimum at 0 within 0.02 of its size.
2. **Solutions 2 and 3:** missed on every line.
   - Weights agree on both curves of both solutions: no (solution 3 curve 6 differs by 0.058, solution 2 curve 6 has
     lost its digits, the summand is 4e22).
   - Within 0.12 of 1: solution 3 is 0.15 away on curve 5 and 0.63 on curve 6, solution 2 is 2.8 away on curve 5. Neither,
     on either curve.
   - The small field at the reversal is above 0.1 where one misses: no. Its rms is 0.011 to 0.019 on curve 5 at all 15
     fields. It is 0.33 only at solution 2, curve 6, where the digits are gone.
3. **Fields:** missed. Within 0.12 of the measured value on both curves: 0 of 6. On curve 5 alone 1 of 6 (3.906_3.365,
   0.11) and 0 of the other seven (nearest 4.165_3.580 at 0.17 and 4.021_3.461 at 0.21). The two forecast to fail first do
   fail (1.09 and 0.73 away), but so do 3.219_2.793 (1.30) and 3.399_2.943 (0.71).
4. **Step 3:** "noise forbids it again" hit (60 %). On curve 5 the free power is 1.40 with 1 sigma 0.97 to 1.87 and a
   planted-p median error of 1.4: the rows do not tell 1 from 1.5. On curve 6 it is 0.24.
5. **Time:** missed. A center's two curves took 4 to 9 min, not 1 to 5.
