# Referee's report on the story of reversals and rests, link by link (#1326)

Reviewed: [STORY.md](STORY.md) as of 7bba3f581, the notes it cites and its rows of [relations.csv](../relations.csv).
One number or more of each computed claim was calculated again from the stored tables with a program of its own,
[story_review.py](../solver/newmath/story_review.py) ([story_review.csv](../solver/newmath/story_review.csv)). It shares
the tables with the story and no code. Notation as in STORY.md. R… are relations, F… findings. No field equation was
solved.

**Verdict.**

1. **The numbers are right, and the first half of the chain holds.** Of the numbers that were calculated again, three
   do not stand as told (section 3, points 2, 3 and 8).
2. **The story rests on 12 independent computed facts.** It cites 35 relations. Six of the twelve carry the answer to
   its question, what sets the length of a rest. The factor 15 is not one of them: it is calculated from the periods.
3. **The chain stops at claim 18.** Up to there the period is described and a condition for it is found. That the
   center's field *sets* the rest is not shown. It is the weakest link.

## 1. The chain

*Follows* asks whether the claim follows from those before it. *Shown* asks whether the cited evidence shows it.

| # | Claim | Kind | Rests on | Follows | Shown | Calculated again |
|---|---|---|---|---|---|---|
| 1 | A DSS solution repeats itself on smaller scales after a period Δ, and p = nΔ/(4w) is this period in other units. | definition | | | yes | 31.4 times smaller at D 4 |
| 2 | A static solution has g = ±1 and 2m/r^(D−3) = 1/(D − 2), for D > 3, and a disturbance of it grows at 2(s − 1) on a light ray. | exact | R082 | | yes | 80 of 81 states within 2 % |
| 3 | Kol's solution leads from it to its time reverse, with the area w on a light ray. | exact | R067, R068 | 2 | yes | front factor 0.6410 |
| 4 | Further DSS solutions exist, and solution k has 2k − 1 growing modes. | computed | R033, R165 | new | yes, among modes smoother than the power p on the cone | 1, 3, 5, 7, 9, 11 at D 4 |
| 5 | So tuning one number leads to solution 1, and staying near solution 2 takes three. | computed | R173, R261, R264 | 4 | at D 4 and 12; the three numbers in one set of data | leaves at 1.758, mode 1.761 |
| 6 | On the cone solutions 2 and up alternate between 2 and 3. | computed | R069, R072 | new | D 3.2 to 6, better for higher k | area off by 9×10⁻³ (2) to 5×10⁻⁶ (6) |
| 7 | So only the rests grow from solution to solution. | computed | R266 | 6 | yes, same fact as 6 | 3.914 to 3.963, exact 3.948 |
| 8 | Solution 1 has no rest since its two reversals meet. | computed, cause guessed | R277 | 6, in part | no, see points 1 and 2 | 0.50 missing at the bound 0.9, 0.17 left at 0.85 |
| 9 | From solution 3 on p grows by about 1.40 at D 4, and by almost 2 at D 6 and 7. | computed | R273, R260 | new | yes at D 4; at D 6 and 7 the steps are 1.91 to 1.99 | 1.400, 1.396, 1.406 |
| 10 | What ends a rest grows at 2(s − 1) and starts 15 times smaller in the next solution. | by hand from 3 and 9 | R267 | 3, 9 | yes, but it is the period in other words | 14.9, 14.8, 15.0 from periods; 15.3, 14.5, 15.0 read on the cone |
| 11 | This part is a small remainder of larger ones. | computed | R268 | new | yes, up to 25 times only in solution 6 | 0.6, 2.1, 6.4, 25 for solutions 3 to 6 |
| 12 | A solution is smooth on the cone, where other fields have a part with the power p. | derived | R087, R241 | 1 | yes, as a condition | 1.63 to 8.50 |
| 13 | A small wave between center and cone obeys a radial equation with the wall p²/ρ². | derived, with a gap | R269 | 2, 12 | D 3.5 to 6; above, the center is inside the wall | center at 3.04 to 2.81 edges, D 4 |
| 14 | The small wave on the cone during a rest comes from the center. | computed | R099 | new | in shape; in size a third to a half at D 4 | 0.33, 0.47 (D 4), 0.16, 0.13 (D 5) |
| 15 | The phase of this wave grows by one turn from solution to solution. | computed | R098 | 13; the integer is new | yes, within 0.02 a step; the misses add up | 0.985, 0.995, 0.983, 0.984 |
| 16 | The tails of all later reversals add up to a part that is not smooth on the cone. | derived, formal | R276, F1522 | 3, 12 | yes, twice | Θ = 2.377 |
| 17 | Between solutions 2 and 3 the misfit is a sum of two parts, one of them these tails. | computed | F1528 | 12, 16 | yes, at D 4 | rms 0.59 %; a polynomial with 42 numbers 2.0 % |
| 18 | The center's wave cancels the tails in every solution, up to one constant per D. | computed, constant unknown | R276, F1523 | 14, 16 | in part: D 4 and 4.5, one way of reading | periods twice as far off as with a constant mean rate |
| 19 | So the shape of the center's field during a rest sets the period. | guess | 15, 18 | no | no: a condition, not a cause | |
| 20 | The poles at complex time beside the center's reversal have the strength 1/√(D − 1) and do not set the rest. | exact; computed | R088, R271 | apart | yes | median miss 5.3×10⁻⁵, 253 states |
| 21 | Toward D = 3 the reversals stay Kol's and the rests shrink, so the period has a maximum. | computed | R274 | 6 | solution 3, down to D 3.004 | largest at D 3.067; rests 9.83 to 8.88 |
| 22 | The dent and the spike near D = 3 come with light of a second burst at the center. | computed, cause guessed | R275 | new | the order in time, not the cause | 0.016, 0.006, 0.002 |
| 23 | At D = ∞ a solution sits where a near and a far part cancel. | computed | R265, R262 | 12, as a principle | yes, solutions 6 to 33 | at most 0.0101 of a step |
| 24 | The periods at finite D follow from D = ∞ by a series. | computed | R002 | new | down to D 3.15 (1), 4.33 (2), 5.5 to 9.3 (3 to 7) | 5×10⁻¹¹ off for solution 3 at D 80 |
| 25 | The rests end at D 15 to 39 for solutions 3 to 10. | computed | R278 | new | yes, for the bound 0.9 | 13.8 to 16, 38 to 47 |

## 2. One fact told several times

| Fact | Told as |
|---|---|
| the periods at one D | Δ, p and its step 1.40, J (R012), the power on the cone (R087, R241), the strength of the wall (R269), the fall of what ends a rest (R272), the factor 15 (R267), the step 8w/n with its factor exp(16 arcoth(s)/(s + 1)) |
| the field on the cone is static or Kol's | the area (R069), only the rests grow (R266), gravity stands still (R082) and its least value in a reversal, the path inward (R072), the boost by w (R070), the reversals near D = 3 (R274) |
| solution 1 is not such a field | 0.50 missing (R277), the magnet's largest rate 0.865 (F1370). The time is missing exactly when that rate is below the bound |
| the phase of the small wave | one turn a solution (R098), the phase of the second relation (R276), k turns on the cone (REST_WAVE.md) |
| the static solution | g = ±1, 1/(D − 2), the stretched cone, no rest at D = 3 |
| the number of growing modes | 2k − 1, three tuned numbers (R264), the way to solution 1 (R173, R261) |

- **The factor 15 is no measurement of the field.** `rest_parts.py` calculates it as exp((s − 1)(Δₖ₊₁ − Δₖ)). Read on
  the cone it is the same within 3 %, as it must be: the growing part is the front end of the next reversal.
- **The full turn of the 92 held fields is forced.** The sum of the two parts is zero at solutions 2 and 3, so its phase
  grows by a whole number of turns between them. That the number is 1 was known from R098. What is new there is that two
  exponentials suffice and that one of them is the tails.

**The independent computed facts, 12:** (1) the periods, (2) the field on the cone, (3) where that picture ends, in
solution 1 and at high D, (4) the mode count, (5) the phase relation, (6) the size relation with one constant per D, (7)
the wave on the cone has the shape of the core's tail, (8) two parts off the solutions, (9) the solutions meet the
pole's strength, (10) the spike follows the burst near D = 3, (11) two parts at D = ∞, (12) the series from D = ∞. The
question of the story uses 1, 2, 5, 6, 7 and 8. Exact and derived statements (2, 3, 12, 13 and 16 in the table) are not
counted.

## 3. What fails or is told too strongly

1. **The time of two reversals depends on a bound that STORY.md does not name.** An exact reversal takes forever, and
   3.95 is its time at |g| < 0.9. Solution 1 at D 4 lacks 0.50 at this bound, has 0.17 left at 0.85 and lacks 1.67 at
   0.95. The end of this reason, D 5.3, moves to 3.75 or 10.8.
2. **"From D = 3" is wrong in the same paragraph.** Below D 3.002 solution 1 passes 0.9 for 2 to 10 % of its period,
   while 2.6 to 3.4 are missing. By F1495 the law of one reversal fails for it below D 3.06. R277 has the same range.
3. **π/(4s) = 0.453 is not the distance for the exact reversal.** Its rate has its singular point at π/(2(s + 1)), 0.575
   at D 4 (*by hand*, and by integration). π/(4s) belongs to the push between two tails, s tanh 2s(τ − τ₀). For solution
   1 the fast parts fall at 0.47, 0.34 and 0.34 at D 4, 10 and 60 (REVERSAL_PUSH.md), and π/(4s) is 0.45, 0.26 and 0.10.
4. **Two notes contradict the story.** REST_WAVE.md, verdict 4, says that there is no second relation and that the
   reversal of the center is left to fix the period, as does PERIOD_CLOSURE.md. STORY.md lists that idea as failed.
   Also, REST_WAVE.md finds that the center's rate at each moment gives a third to a half of the wave at D 4 and a
   seventh at D 5, and that higher up a part sent just after the center's reversal takes over. So "failed" holds at D 4
   at most, and for one way of reading.
5. **"Known up to one constant and the shape of the field"** hides the gap. The shape is a function. With the shape of
   solution 3 the second relation misses solutions 4 to 6 by −2.0, −2.6 and −2.9 %, and keeping the mean rate of
   solution 3 misses them by −1.0, −1.6 and −2.1 %. In its favor: with each solution's own field it ties size and period
   to 0.1 %.
6. **"It holds at fields that are not solutions too"** says more than was tested. The sum of two parts was tested there.
   The constant was not (REST_LENGTH.md, section 7).
7. **√2 k is refuted as a formula, not as a limit.** Solutions 3 to 6 lie 0.057, 0.042, 0.024 and 0.016 above it, less
   each time, and the last step, 1.406, is larger than every slope of the 15 fits. REST_LENGTH.md, section 4, says that
   the limit is undecided. R273 still has the older fit numbers, offsets 0.086 to 0.114 (now 0.084 to 0.109).
8. **"Each solution adds almost 2 (1.99)"** is the step from solution 6 to 7 only. The others are 1.91 to 1.98. At D 10
   the steps fall away from 2 again, and part of the closeness at D 6 is a cancellation (F1502).
9. **"The reversal is the same in all higher solutions"** holds from D 3.2 to 6. At D 3.0017 solution 3 is 0.10 off, and
   solution 2 reverses three times below D 3.0006. At a fixed number the miss grows with D.
10. **The series does not reach D 4** for solutions 2 to 7. STORY.md gives no range, and D 4 is where the story plays.
11. **The misses of the phase have one sign at D 4** and add up to 0.053 of a turn from solution 2 to 6.
    PERIOD_CLOSURE.md says that nothing shows the relation to become exact. STORY.md does not.
12. **Statuses too strong:** R267 is a law by *numerical evidence* and should be an identity with R272. R277 and R275
    are conditions or orders in time, no causes, and R277's range is wrong. The list of open points has two entries 6.

## 4. Proposed sentences

| Place | Proposed |
|---|---|
| in short, 4 | "From D 3.2 to 6 the reversals of solutions 3 and up are nearly the same on the light cone, close to an exact solution found by Kol in 2005." |
| in short, 5 | "The rest lasts until a small part has grown large. Its size and the length of the rest are one number, so this does not say what sets it. Two conditions tie it to the field at the center. One has an unknown constant, and both need the course of that field, which is not derived." |
| why solution 1 has no rest | "Counted at \|g\| < 0.9, two exact reversals take 3.95, longer than its period of 3.45. So its rate cannot reach 0.9 the way Kol's does. This count fits from D 3.06 to about 5.3. It depends on the bound, and outside this range the reversal is not Kol's." |
| one number | "All four are the period in other units. They are one fact." |
| p at D 6 and 7 | "The steps rise from 1.91 to 1.99 with the number of the solution." |
| √2 k | "No formula for solutions 3 to 6. Whether the steps tend to √2 is open." |
| rounded edges | "For one exact reversal the distance is π/(2(s + 1)), 0.575 at D 4. Where the push turns between two tails it is π/(4s)." |
| second relation | "Off the solutions the misfit is a sum of two such parts. The constant was not tested there." |
| failed ideas, strength of the center's reversal | "Open. At D 4 the wave that counts seems to leave during the steady part, and at D 5 most of it leaves just after the reversal." |
| infinite dimension | "The series reaches D 4 for solution 1, D 4.33 for solution 2 and D 5.5 to 9.3 for solutions 3 to 7." |

## 5. The weakest link and the tests

**Claim 18, and with it 19:** that the steady center's wave, and not its reversal, closes the period. It rests on three
comparisons at D 4 and two at D 4.5. The constant depends on the reading (0.9 to 1.3), a known factor of 0.6 is missing
in it, it drifts at D 5, and its size passes its bar with a wrong mass too.

| Running test | Covers | What would break the story |
|---|---|---|
| a small pulse at the center during a rest | 14, 18, 19 | no shift of the next reversal, or the largest shift from pulses next to the center's reversal |
| the loop between cone and center, D 3.5 to 4.7 | 18 | a strength that does not follow the constant at D 4 and 4.5 |
| the second burst near D = 3 | 22 | a spike without the burst, or a burst without a spike |
| the time from the core to the center | none; a length used in 14 | |
| a period that is wrong by 0.1 % | 12 | a residual no larger than at the right period |

- **A shift alone proves nothing.** A pulse also starts the growing modes, and the fastest grows at 3.1 to 3.3, twice as
  fast as what ends a rest. So any pulse moves the next reversal. What decides is the shift against the time of the
  pulse. The forecast, the weight e^(λη)J₋λ(mρ) of REST_LENGTH.md, has to be written down before.
- **The wrong period does not test claim 18.** 0.1 % in h changes the constant by 2.3 %, as much as its scatter.
- **Not covered:** a blind period. Solution 7 at D 4 and solution 5 at D 3.5 from the two relations, against the
  constant mean rate, would show whether the second relation knows more than that.

## 6. Repeat

`python3 solver/newmath/story_review.py check` exits 0, and 1 with `--mutate=s`. Not calculated again: the collapses
themselves, the states near D = 3 (only the stored places were compared), the integral behind claim 18 and the two parts
at D = ∞.
