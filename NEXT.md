# NEXT: open steps of the rest relation (#1326), for whoever has allowance. Drop this commit at the merge

State: notes/REST_LENGTH.md section 7. Three processes at most, `nice -n 10`, one BLAS thread each. Code
`solver/newmath/rest_held.py`, Python with numpy, scipy, mpmath and the state readers (requirements.txt,
requirements-dd.txt). `S=solver/newmath/rest_held.py`, CS the folder `../core-states` of notes/CENTER_FLIP.md section 7,
and the states of raw3 `I1326-restheld-mac` and `I1326-restheld2-mac`.

## What went wrong, so that it is not repeated

- Keep the pieces near 0.3 in the clock (S = 14 at h 4, 20 at h 6, 26 at h 7.5). With 0.6 Newton's method fails at every
  useful step.
- Steps of 0.13 to 0.18 work along the line between solutions. In A alone only 0.05 do.
- Use the push pair 14,27 from solution 3 up, and `--second=19,37 --keep=DIR`: every field is read twice and its state
  is kept.
- A field takes 1 to 2 minutes up to h 6.5 and 2 to 4 above, if the machine is free.

## The rest of the 92 fields

52 of them have a path and a state (raw3 `I1326-restheld2-mac`, folder again). The others, most of them at h 3.848 and
above the line, are made by

    python3 $S again up2b.pkl again up2b up2c up2d     # up2b.pkl: raw3 I1326-restheld-mac/states
    python3 $S paths again
    python3 $S wave

They will not change the picture: 34, 40 and 52 fields gave the same numbers.

## (c) Solutions 4 to 5 at D 4

**Tried, no result:** steps of 0.13 gave one field (h 7.599) in 6 iterations, no second reading there, then only
failures. So start with 0.06, and with more pieces (`--pieces=52` doubles the 26) if that fails too.

The forecast is in the note (one turn, size 0.77 to 1.03, two readings within 5 %). No state of solution 5 was at hand,
so the walk starts at 4 only.

    python3 $S start $CS 4 K4.pkl --push=14,27
    python3 $S walk K4.pkl line45a.jsonl line45a.pkl 9.34408321,9.46455,0.06 --push=14,27 --second=19,37 --keep=states45 --limit=3000
    python3 $S walk line45a.pkl line45b.jsonl line45b.pkl 9.34408321,9.46455,0.13 --push=14,27 --second=19,37 --keep=states45 --limit=3000
    python3 $S enter line45a.jsonl line45b.jsonl
    python3 $S line
    python3 $S paths states45

`start` knows solution 4 at D 4 (center_flip.STATES). Name the rows line45x, `enter` takes the pair from the name. About
an hour. If the two readings part by more than 5 %, stop: double precision ends there, and the flow has to be written in
double-double (center_flow.py, `Flow.tangent` and `evolve`).

## (b) The same map at D 5 between solutions 2 and 3

Not possible with the code as it is: `tails_part`, `tails_size`, `rest_of`, `factor` and `both` of rest_held.py and
rest_length.py hold n = 2, s = sqrt 3 and m^2 = 3/2. To do first:

1. Take n from the field (`q.n`) in `row`, and carry it through `tails_part` (n, s, w0, th, m, `rl.between(D, th)`),
   `rest_of` (S4) and `factor`. `rest_length.table` has the general form of the integral for any D, and
   `rest_length.target` is general already.
2. Check: at D 4 every row of rest_held.csv must come out as it is.
3. A state of solution 2 at D 5, and its entry in center_flip.STATES. Solution 3 at D 5 is there, but free of pushes it
   does not settle on 28 points.
4. Forecast first. At the solutions C is 1.5 to 1.7 and drifts at D 5, and the integral depends on its path there, so
   the constant 0.6 is not expected to carry over without a repair.

## The constant 0.6

It is real and the same over 65 fields at D 4. Two suspects, neither tested here: the steady tail against the solved
field (0.58 against 0.67 to 0.83 at the solutions), and what is left out at both ends of the rest. A test with the kept
states: put the solved leftover field of each held field (rest_wave.Rest works on .rts states only, so the field has to
be built from H) in place of the steady tail in `rest_length.both`, and see whether the constant goes to 1.
