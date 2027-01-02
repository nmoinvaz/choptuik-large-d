# Solution 2 with one, two and three tuned numbers from the same data (#1331, second round)

## Verdict

Numerical evidence: the distance does not make the difference. From the same data before tuning, one number stays to
s = 2.2, two to 4.3 and three to 19.7, although the runs with fewer numbers end closer to solution 2.

| Size of the added shape | Numbers tuned | Tuned data off | Leaves at s | Best scanned s |
| --: | --: | --: | --: | --: |
| 0.0585 | 1 | 1.2 % | 2.24 | 2.57 |
| 0.0585 | 2 | 2.2 % | 4.33 | 4.33 |
| 0.0585 | 3 | 2.5 % | 19.72 | |
| 0.117 | 1 | 3.5 % | 1.92 | 2.24 |
| 0.117 | 2 | 4.5 % | 3.53 | 3.69 |
| 0.117 | 3 | 4.8 % | 12.19 | |

Each run also tunes the end point.

- Data 25 % off now stay 4.4 half periods (tuned to stage 88).
- With one number the second mode takes the run away, at 1.762 against 1.761. With two it is the third, at 1.085
  against 1.113.
- Three numbers are three amplitudes: the strength, and Gaussians at X = 0.5 (width 0.20) and X = 0.4 (width 0.50). Not
  any three shapes do: to first order 14 % of 24804 triples need data under 5 % off, and 29 % need over 100 %. A second
  triple, 1.9 % off, was reached and stays 1.75 half periods.
- Nothing was found that stops the Gaussian. The first stop, at 0.46 % of the way, was the search. It is now
  solved to 60 %, with no direction gone flat. It was not followed farther.

For the paper: "From the same data, tuning one or two numbers holds a collapse near solution 2 only briefly, and tuning
three holds it as long as the precision of the numbers allows." The second half is shown up to s = 19.7, where Newton
stalled before the double-double limit.

## Commits

Branch `wip/i1331-tune3b`, from 5b371fb77: twelve commits up to fcfc677cf, plus this report.

Main's 73a5ed90b is the first round squashed, and its files match 5b371fb77. Merging the branch would therefore clash
on add/add. The second round alone applies cleanly to origin/main
(`git diff --binary 5b371fb77 <tip> | git apply --index`, checked with `--cached --check` at fcfc677cf; leave
out REPORT_tune3b.md if it is not wanted).

Raw data: `I1331-tune3b-mm5` on the raw2 repository's main (cc9eadb1).

## Commands and decisive lines

Run from the worktree's root with `R="--raw=<I1331-cascade_dd-dh610> --out=<copy of I1331-tune3b-mm5/run>"` and
`T=solver/newmath/tune_three.py`. "Same bytes" means `cmp` with the tracked CSV gave 0.

| Command | Exit | Decisive line |
| :-- | --: | :-- |
| `$T summary <18 runs>` | 0 | runs table: same bytes |
| `$T shapes c1 tri` | 0 | same bytes |
| the same, `--mutate=mode` | 1 | |
| `$T table` (four tables) | 0 | same bytes |
| `$T join` (Gaussian) | 0 | same bytes |
| `$T precision c1` | 0 | same bytes |
| `$T spacing` | 0 | largest difference 0.0000 |
| the same, `--mutate=mode` | 1 | largest difference 2.4383 |
| `$T rates c1` | 0 | 2.88153, 1.74097, 1.10779 against 2.87742, 1.76137, 1.11295; same bytes |
| the same, `--mutate=mode` | 1 | each rate compared with another mode's |
| `$T rates tri` | 1 | second rate 1.815 against 1.761, 3.1 % off a 2 % bar |
| `$T leave m1t m2t` | 0 | same bytes |
| the same, `--mutate=mode` | 1 | |
| `$T curve` (18 runs) | 0 | 16 the same at once, m2t the same with `--smax=8`, c1 was stale (below) |
| `plot_tune_three.py --check` | 0 | four figures match their rows |
| the same, `--mutate=drop` | 1 | |
| wrap_prose, proof_status_lint, check_links, make_doc_index write and check, check_la_sites, check_csv_makers | 0 | |

## Found on rerun, and fixed

- The stored c1 curve had been drawn one solve stage early. 48 of its 128 rows, all after s = 12.5, moved by up to 2 %.
  Its leaving clock and closest approach did not change (5c44998c7).
- The note's opening said "2.5 % off" for all three runs. One and two numbers are 1.2 % and 2.2 % off (fcfc677cf).

## Not done

- Three numbers were not taken to the double-double limit. Newton stalled at stage 108 (s = 17.3) for c1 and stage 60
  (s = 9.6) for b3, because the slower modes' response is measured with too small a step late on. One fix was tried and
  failed (a step sized per mode loses the fastest mode's zero); it was reverted.
- b3 was tuned to stage 54, not the 60 forecast.
- The four `best` tables were not rerun from the raw folder. The permission check declined the loop that did it (zsh
  syntax it could not parse; it deletes nothing), and it was not retried in another form.
- The Gaussian itself was not reached.

## Forecast

Missed: one number's best stay (2.57 against "2.0 or less"). Held: two numbers, three numbers and its factor per half
period, both leaving rates (one-number's at the edge of its range), the 25 % run, the other triple, and the larger-size
leaving clocks. Scores are in forecast.md and the note.

## Wrong in the notes

The first round's note and main say one- and two-number runs left "from other distances" and that the 25 % run stays 1.4
half periods. Both are superseded, not wrong when written. The note on this branch has the new values.

## Relations

- R033 (solution k has 2k − 1 growing modes): confirmed again for solution 2, and by the runs with fewer
  numbers, which leave along the second and third modes.
- R255 (each factor 6.44e4 of precision adds one half period): confirmed, now over four moves, with clocks 3.848 apart
  to 1e-4.
- New row: topic "Near-critical collapse", thing_a "number of tuned numbers, n = 1 or 2", thing_b "mode that takes the
  run away from solution 2", relation "A run with n tuned numbers and the end point leaves along mode n + 1, at that
  mode's rate.", kind law, status numerical evidence, valid_for "solution 2, D = 4, one run for each n", how_well
  "1.762 against 1.761 and 1.085 against 1.113", source notes/TUNE_THREE.md.

## Proposed findings row

numerical evidence: "Solution 2 at D 4, same data before tuning: with one, two and three numbers and the end point tuned
a collapse stays to s = 2.2, 4.3, 19.7 (tuned data 1.2, 2.2, 2.5 % off) and at twice the size 1.9, 3.5, 12.2. One and
two leave at the second and third rates. Data 25 % off stay 4.4 half periods. One program."

F1473 would take 5.1 half periods for 4.0, and 4.4 for the 25 % run's 1.4.

## Proposed issue comment

Same data, one, two and three tuned numbers (plus the end point): the collapse stays near solution 2 to s = 2.2, 4.3 and
19.7, from data 1.2, 2.2 and 2.5 % off; at twice the size, 1.9, 3.5 and 12.2. So distance is not the reason. One and two
numbers leave along the second and third modes (1.762, 1.085). The 25 % run now stays 4.4 half periods.
notes/TUNE_THREE.md.
