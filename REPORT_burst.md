# burst (#1326): the center's second burst near D = 3

## Follow-up: why only solutions 2 and 3

No term is too small, and no one number of five decides. The burst is made by the clock at the center (proper time left
over lapse), not by a stronger wave: at the center rate = wave × clock exactly, and in all 79 burst states the clock
gives 96 % or more of the rise. Solution 4 should begin to burst between D = 3.12 and 3.15 (a forecast).

**This corrects my first answer.** "Gravity builds it" says what the arriving wave is made of. It does not say why there
is a burst: solution 1 has nearly the same split and none. The note's verdict is rewritten to say so.

| question | answer |
|---|---|
| outgoing wave or gravity too small? | neither. Solution 4's outgoing wave is the largest; solution 1 turns back 8.4, solution 2 bursts with 6.8 |
| the onsets 3.02 and 3.067 | turned-back is 50 % and 10 % of its value near D = 3; no term vanishes there |
| one number, one threshold? | no. 2m/r × outgoing: 85 % on solutions 2 and 3, all of solution 4 wrong. \|c\| and 2m/r: 99 % and 97 % on 2 and 3, about 10 % of solution 1 right |
| what does sort them? | the pause in the rate's fall: its slope runs smoothly through zero with D. Solution 1 has none near zero |
| solution 4 | linear reading 3.117; it reads low from that far out, so 3.12 to 3.15 |

Read with care:

- The split into wave and clock is in this gauge's time. Another time would share it out differently.
- A positive pause slope is the rate turning up, so "the pause sorts them" holds almost by definition. The content is
  that it is smooth in D.
- Why the clock climbs a second time, and why solution 1 never pauses, are open.
- No state of solution 1 is stored at D 3.0001. It was read at 3.00022, 3.00001 and 3.00175.
- Two compared rows of the split miss the 2 % closure bar (solution 2 at 3.002: 2.1 %; solution 1 at 3.00022: 2.3 %),
  from interpolating between 8 nodes. The script lists them in `KNOWN` and fails on any other. Over all 852 rows the
  misfit reaches 5.6 %.
- The 3.12 to 3.15 range was widened after claim 22 was read, on the readings from farther out.

Forecast claims 14 to 22: held 17, 19, 21, 22; missed 14, 15, 16, 20; open 18 (3.11). Claim 20's count (253 of 284) came
from a scratch script that is not tracked.

### Commands

`second_burst.py` is solver/newmath/second_burst.py, RAWDIR holds the states its docstring names. One process, nice 10.

| command | exit | decisive line |
|---|---|---|
| why RAWDIR | 0 | 852 rows; misfit 1.61e-02 on compared states; planted threshold 1.000; shuffled labels 0.617 |
| why --mutate=shuffle | 1 | planted threshold hit rate 0.575 |
| why --mutate=scatter | 1 | misfit 4.87e-02 |
| pause RAWDIR | 0 | 0 states differ; planted onset missed by 5.0e-06; smooth fall reads as no pause |
| pause --mutate=pause | 1 | smooth fall reads as a pause |
| pause --mutate=clock | 1 | rate = wave × clock fails |
| check | 0 | law table 0 differ; pause table 0 differ |
| check --mutate=width, ray, shuffle, other, pause | 1 | each fires |
| plot --check | 0 | matches |
| plot --check --mutate=map | 1 | DIFFERS |
| measure, terms, law, planted | 0 | unchanged |
| terms --mutate=spread, scatter; planted --mutate=width, ray | 1 | as before |

Lints, all exit 0: wrap_prose.py --since origin/main, proof_status_lint.py, check_links.py, make_doc_index.py write and
check, check_csv_makers.py, check_la_sites.py (in solver/proof). check.log holds every command and exit code.

## First task, kept

The second burst is not light coming back from the cone. Its height grows as (D − 3)^−0.19 in solution 2 and
(D − 3)^−0.36 in solution 3. Solutions 1 and 4 have no second burst at the center. Behind the burst, gravity builds the
incoming wave inside ξ ≲ 0.5, the larger part by turning the outgoing wave back (50 to 93 % and 54 to 85 %). Claims 1,
4, 5, 7, 10 and 13 missed.

- The power law of solution 3 passes the 5 % bar on under one decade of D − 3. Its local power runs from 0.30 to 0.39.
- The split is along one line in one frame, so the shares are not separate causes. No independent code checks it.
- The longer rays behind the spike before the reversal miss the 2 % bar (7.2 %). The note quotes nothing from them.

## Commits (wip/i1326-burst, from origin/main 417d28fd4)

    b22092e19 second_burst: measure the center's second burst near D = 3
    6badf4ac7 second_burst: compare the heights across M and score the fits
    33c7410db second_burst: add the stored states of solution 4 from D 3.15 to 3.5
    133e87f7e second_burst: follow the incoming wave back from each burst
    89d10a4be second_burst: draw the wave on a line through the center
    fbaf2c3d4 SECOND_BURST: write up the center's second burst near D = 3
    52484c754 second_burst: give each solution one color in the figure
    c02f1fd54 second_burst: split the wave behind the burst into its sources
    8ebfe5fc4 REPORT_burst (drop)
    9beef991c REPORT_burst (drop)
    6213fc0bb newmath: show the center's clock makes the second burst (#1326)
    c311323cc SECOND_BURST: bound what the wave-clock split and the pause show

A trial merge with origin/main has no conflict. Figure: solver/newmath/second_burst.svg. Note: notes/SECOND_BURST.md.
Raw: choptuik-large-d-raw3/I1326-burst-m3 (c2fbfbc).

## Anything wrong in the notes

Nothing found wrong. notes/STORY.md says "Why it bursts twice is open". It can now say that the second burst is the
center's clock climbing again, and that why it does is open. R275 and F1526 agree with this work; R275 was not
re-tested. R084 (solution 1 splits in two on the cone): its center has no second burst, so that split is not light from
one.

## Proposed findings row (status: numerical evidence)

The center's second burst near D = 3 (solutions 2, 3) is its clock, proper time left over lapse, climbing again, not a
stronger wave. It is not light back from the cone. No term of the wave's split and no one number of five tells who
bursts. The pause in the rate's fall puts solution 4's onset at D 3.12 to 3.15, a forecast. Height grows as
(D − 3)^−0.19 and ^−0.36.

## Proposed relations.csv rows (no id)

```csv
,Reversals and rests,height of the second burst at the center,dimension D,"The height grows as (D − 3)^−0.19 in solution 2 and (D − 3)^−0.36 in solution 3. There is no common power.",law,numerical evidence,"solutions 2 and 3, D 3.00004 to 3.01","the two lowest D come back from the others within 0.45 % and 0.53 %; solution 3 covers under one decade and its local power runs 0.30 to 0.39",,,notes/SECOND_BURST.md,
,Reversals and rests,second burst of the field at the center,proper time left over lapse at the center,"The rate at the center is wave times clock; into the second burst the clock rises and the wave does not.",law,numerical evidence,"solutions 2 and 3, 79 states with a burst, in the conformally flat gauge's time","the clock gives 96 % or more of the rise of ln rate; ln wave rises by 0.04 at most",,,notes/SECOND_BURST.md,
,Reversals and rests,the wave that reaches the center after a reversal,gravity inside ξ ≲ 0.5,"Gravity builds it on its way in, the larger part by turning the outgoing wave back. The split does not tell who bursts: solution 1 has nearly the same one and no burst.",law,numerical evidence,"solutions 1 to 3 near D = 3","an exact identity closes within 2.3 % on the compared states",,,notes/SECOND_BURST.md,
,Reversals and rests,second burst of the field at the center,reflection from the light cone or from one fixed place,"The second burst is light of the first coming back from the cone or from one fixed place.",none,refuted,"solutions 2 and 3, D 3.00004 to 3.01","the incoming wave changes sign half way to the cone; a mirror would have to move from ξ 0.22 to 0.30",,,notes/SECOND_BURST.md,
,Reversals and rests,onset of solution 4's second burst,dimension D,"Solution 4 begins to burst at a D between 3.12 and 3.15.",order,conjecture,"solution 4; no state is stored below 3.15","from the pause in the rate's fall, which reads 3.117 linearly and reads low in the tests on solutions 2 and 3",,,notes/SECOND_BURST.md,
```

## Proposed issue comment (#1326)

Why only solutions 2 and 3 burst twice near D = 3: no term of the wave equation is too small in solutions 1 and 4, and
no one number of five decides. The second burst is the center's clock (proper time left over lapse) climbing again, not
a stronger wave. The pause in the rate's fall forecasts solution 4's burst between D = 3.12 and 3.15. Why the clock
climbs is open. Numerical evidence, stored states only: notes/SECOND_BURST.md.

## Not done

- Why the clock climbs a second time, and what sets the outgoing wave and the gravity at ξ ≲ 0.5.
- Solution 4 below D 3.15 (needs new solves).
- The pause and the wave-clock split have no second implementation.
