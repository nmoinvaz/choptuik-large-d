# burst (#1326): the center's second burst near D = 3

## Verdict

The second burst is not light coming back from the cone. Gravity builds the incoming wave inside ξ ≲ 0.5, the larger
part by turning the outgoing wave back, and the burst then goes out to the cone. Its height grows as (D − 3)^−0.19 in
solution 2 and (D − 3)^−0.36 in solution 3. Solutions 1 and 4 have no second burst at the center. Why only 2 and 3 have
it is open. Status: numerical evidence. Stored states only, 284 of them, 79 with a second burst.

| question | answer |
|---|---|
| (1) time, height, width, area, 2m/r | second_burst.csv, one row a state |
| (2) a power of D − 3? | yes by the 5 % bar, not the same one: 0.186 (59 states), 0.359 (10 states) |
| (3) a reflection? | not off the cone, not a fixed time after the first burst, not from one fixed place |
| (3) then what? | gravity on the way in; turned-back part 50 to 93 % (sol 2), 54 to 85 % (sol 3) |
| (4) height x width constant? | no: it changes by 58 % (sol 2) and 54 % (sol 3) |

The power law of solution 3 passes the bar on under one decade of D − 3. Its local power runs from 0.30 to 0.39.

Figure: solver/newmath/second_burst.svg. Note: notes/SECOND_BURST.md.
Forecast and score: 13 claims, forecast.md and score.md in this folder and in choptuik-large-d-raw3/I1326-burst-m3
(1bc43e7). Claims 1, 4, 5, 7, 10 and 13 missed.

## Commits (wip/i1326-burst, from origin/main 417d28fd4)

    b22092e19 second_burst: measure the center's second burst near D = 3
    6badf4ac7 second_burst: compare the heights across M and score the fits
    33c7410db second_burst: add the stored states of solution 4 from D 3.15 to 3.5
    133e87f7e second_burst: follow the incoming wave back from each burst
    89d10a4be second_burst: draw the wave on a line through the center
    fbaf2c3d4 SECOND_BURST: write up the center's second burst near D = 3
    52484c754 second_burst: give each solution one color in the figure
    c02f1fd54 second_burst: split the wave behind the burst into its sources

origin/main has moved since. A trial merge (git merge-tree) has no conflict.

## Commands

second_burst.py is solver/newmath/second_burst.py; RAWDIR holds the states named in its docstring. One process, nice 10.

| command | exit | decisive line |
|---|---|---|
| measure RAWDIR | 0 | 284 states, 79 with a second burst; CSVs bit-identical to the committed ones |
| terms RAWDIR | 0 | worst misfit 1.66e-02 on the second burst's rays (bar 0.02), 7.23e-02 on the longer control rays |
| terms --mutate=spread | 1 | worst misfit 4.28e-02 |
| terms --mutate=scatter | 1 | worst misfit 1.79e-01 |
| law | 0 | miss_two_lowest 0.0045 and 0.0053 |
| law --mutate=shuffle | 0 | miss_two_lowest 0.32 and 0.25: fails the 5 % bar, as it must |
| law --mutate=other | 0 | miss_two_lowest 4.34 and 0.65: fails the 5 % bar, as it must |
| planted | 0 | every quantity back within 1e-3 |
| planted --mutate=width | 1 | FAIL W2, A2 |
| planted --mutate=ray | 1 | FAIL keep_free, keep_turned |
| check | 0 | law table: 142 rows, 0 differ |
| check --mutate=width, ray | 1 | planted case fails |
| check --mutate=shuffle, other | 1 | 12 and 2 rows differ |
| plot --check | 0 | matches |
| plot --check --mutate=map | 1 | DIFFERS |

Lints, all exit 0: wrap_prose.py --since origin/main, proof_status_lint.py, check_links.py, make_doc_index.py write and
check, check_csv_makers.py, check_la_sites.py (in solver/proof).

## Not done

- Why solutions 2 and 3 have the burst and 1 does not. What sets the outgoing wave and the gravity at ξ ≲ 0.5.
- The split is along one line in one frame. Its terms act on a wave partly made on the way, so the shares are not
  separate causes. No independent code checks it: the check is that the two sides of an exact identity agree.
- The longer rays behind the spike before the reversal miss the 2 % bar (7.2 %). The note quotes nothing from them.
- Solution 4 was read at D 3.15 to 3.5 only.

## Anything wrong in the notes

Nothing found wrong. The heights quoted in the task match (10.87, 14.86, 20.20; 5.86 at D 3.005, 12.39 at 3.000089). notes/STORY.md says
"Why it bursts twice is open". That can now say: gravity turns part of the outgoing wave back inside ξ ≲ 0.5; why only
solutions 2 and 3 is open. R275 and F1526 are consistent with this work; R275 was not re-tested. R084 (solution 1 splits
in two on the cone): its center has no second burst, so that split is not light from one.

## Proposed findings row (status: numerical evidence)

The second burst at the center near D = 3 (solutions 2 and 3; none in 1) is not light back from the cone. Gravity builds
its incoming wave inside ξ ≲ 0.5, the larger part by turning the outgoing wave back (50 to 93 % and 54 to 85 %). Its
height grows as (D − 3)^−0.19 and ^−0.36.

## Proposed relations.csv rows (no id)

```csv
,Reversals and rests,height of the second burst at the center,dimension D,"The height grows as (D − 3)^−0.19 in solution 2 and (D − 3)^−0.36 in solution 3. There is no common power.",law,numerical evidence,"solutions 2 and 3, D 3.00004 to 3.01","the two lowest D come back from the others within 0.45 % and 0.53 %; solution 3 covers under one decade and its local power runs 0.30 to 0.39",,,notes/SECOND_BURST.md,
,Reversals and rests,second burst of the field at the center,gravity inside ξ ≲ 0.5,"The wave that reaches the center in the second burst is built on its way in by gravity, the larger part by turning the outgoing wave back.",law,numerical evidence,"solutions 2 and 3, D 3.00004 to 3.01, 69 states","an exact identity closes within 1.7 %; the turned-back part is 50 to 93 % and 54 to 85 % of the center value",,,notes/SECOND_BURST.md,
,Reversals and rests,second burst of the field at the center,reflection from the light cone or from one fixed place,"The second burst is light of the first coming back from the cone or from one fixed place.",none,refuted,"solutions 2 and 3, D 3.00004 to 3.01","the incoming wave changes sign half way to the cone; a mirror would have to move from ξ 0.22 to 0.30",,,notes/SECOND_BURST.md,
```

## Proposed issue comment (#1326)

The second burst at the center near D = 3 does not come in from the light cone. Gravity builds it inside ξ ≲ 0.5, the
larger part by turning the outgoing wave back, and it then goes out to the cone. Its height grows as (D − 3)^−0.19 in
solution 2 and (D − 3)^−0.36 in solution 3; solution 1 has none. Why only 2 and 3 have it is open. Numerical evidence,
stored states only: notes/SECOND_BURST.md.
