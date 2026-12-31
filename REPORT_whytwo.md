# Why the two-lobed distortion starts to grow at D = 3.973 (#1335)

## Verdict (*numerical evidence*)

No reason for the number 3.973 was found. The one candidate tested misses.

- With the number of lobes l taken real, the leading rate runs without a break from 6 lobes (4 at D = 5) down to l = 1.
  Two lobes are not special.
- At l = 1 it ends in gauge rates. At D = 5 one of them is where the shift of the center goes at g = 0 (+0.72156). At
  D = 4 the shift ends at -0.004, not at either end of the two-lobed branch (0.592, 0.725).
- l0(D), where the rate crosses zero: 2.2095, 2.0169, 1.9672 and 1.5782 at D = 3.85, 3.96, 4 and 5.
- d(Re lambda)/dD at D 3.97 splits into four parts that add to the solved slope within 0.5 %. The change of the
  background is -1.249 of -0.656 at l = 2.
- The test wave starts to grow at D = 3.551. Gravity's terms with derivatives of the perturbed metric carry the lift.
- Candidate (lift falls as 1 / [l (l + D - 3)]): D_l = 3.627, 3.573, 3.539, 3.526 for l = 3, 4, 6, 8, against 3.673,
  3.604, 3.555, 3.535. Only l = 8 is inside the 0.01 bar. Work on it stopped there.

The note is `notes/WHY_TWO_LOBES.md`.

## Commits (branch wip/i1335-whytwo, oldest first)

    9dd0f16c3 cone_match: take the gauge term as a number
    68d7f7503 why_two: solve the rates at real numbers of lobes, with controls
    f07ff1a8e why_two: first tables of the rate against real l
    2fbe8f9ab why_two: step with c - x, real branches, coupling scale
    b4c99cbe9 why_two: tables of the scan over l and of the coupling scaled by s
    f043fd6ec why_two: predict the neighbors of the split, add window and D 5
    7eac9e278 why_two: table of the coupling terms removed one at a time
    b4e5bd563 why_two: split of the slope and the prediction of D_l, which misses
    b4917c60b why_two: restore the check's bars, add the needed lift to the table
    269fe4acd why_two: tables of the real-rate windows, test the D 5 rates against g
    1ec71f19e why_two: table of D 5, from the stored l = 1 rates
    4b08b8264 why_two: table of the l = 1 rates against the gauge number
    9ee45008d why_two: figures of the rate against real l and of the split
    b11f242ca why_two: measure cone_match's fixed step against the stepped grid
    8480377be why_two: tables of the accuracy of the tracks and of the shift's rate
    3a88195cd why_two: note on where the two-lobed growth starts
    6c7b23b56 why_two: follow the shift of the center to g = 0 and tabulate its error
    d7544bd6d docs: regenerate the note index and folder list
    00c8b8ff2 why_two: say at which D the shift path is run

The last commit on the branch adds this file.

## Controls, rerun on the final code

| command | exit | decisive line |
|---|---|---|
| `why_two.py check` | 0 | all controls pass |
| `check --mutate=coupling` | 1 | shift's rate, stored rates and l = 2 at D 4 lost |
| `check --mutate=cone` | 1 | the same four checks fail |
| `check --mutate=start` | 1 | start (3+8j): converged False |
| `check --mutate=split` | 1 | parts against the solved slope 5.10e-01, bar 0.01 |
| `why_two.py predict --mutate=lift` | 1 | l 2: miss -0.4216, bar 0.01 |
| `plot_why_two.py --check` | 0 | both figures are current |
| `plot_why_two.py --check --mutate=move` | 1 | a figure differs from its tables |
| `cone_match.py check` | 0 | all controls pass |

## Runs that wrote the tables

| command | exit | last line of the log |
|---|---|---|
| `window`, `shift`, `shifterror`, `five`, `ends`, `accuracy`, `split` | 0 | wrote its CSV |
| `predict` | 1 | the candidate misses a known D_l |
| `lobes`, `dpath`, `branches`, `step`, `couple` | not recorded | wrote its CSV |

## Repository checks

| command | exit |
|---|---|
| `wrap_prose.py --since origin/main` | 0 |
| `proof_status_lint.py` | 0 |
| `check_links.py` | 0 |
| `make_doc_index.py write`, then `check` | 0 |
| `check_csv_makers.py` | 0 |
| `check_la_sites.py` (in solver/proof) | 0 |

No script needs `np.longdouble`.

## Not done

- No formula for D_2, and no reason for the size of gravity's lift.
- The tracks are not converged past l = 6, at D = 5 past l = 4. The task asked for up to 8. l = 8 is drawn dotted.
- At D = 3.85 and 3.96 the shift of the center could not be followed to g = 0. There the rate at l = 1 is off by 1 to
  6e-3.
- The split of step 2 is at D 3.97 only.
- float64, one background solver, no second implementation of `why_two.py`, no review.

## Forecasts that missed

At D = 5 the branch was forecast to end in the swinging gauge pair; it ends in two real rates. The pair was forecast not
to meet the real axis; it does. K was forecast to carry over half of dD_2/ds; it carries 32 %. l = 8 was forecast to be
converged; it is not.

## Wrong or worth knowing elsewhere (not edited)

- `notes/SCALAR_WAVES.md` section 3 says the shift of the center has H0 = H2 + n K. In these equations the rate +1
  belongs to H0 = H2 + (n - 1) K: at D 5 the rate is 1.0000000 with (n - 1) K and 1.018 with n K
  (`why_two_shift_error.csv`).
- `cone_match.py`'s fixed step is not converged at large l: off by 0.16 at l = 6, D 4 (`why_two_step.csv`). Its stored
  tables use l = 2 only. The note on the wip branch of the D_l task reports the same cause.
- That branch's four-digit D_l (3.9729, 3.6734, 3.6037, 3.5550, 3.5352, unreviewed) round to the values used here.
- `make_doc_index.py write` writes CRLF on Windows. The two index files were turned back to LF before the commit.

## Proposed findings row

*Numerical evidence.* #1335: no reason found for two-lobed growth starting at D 3.973. With real l the rate runs
unbroken down to l = 1, into gauge rates (the shift of the center at D 5, not at D 4). Gravity's terms lift D_2 from
3.551 to 3.973; a lift falling as 1/[l(l+D-3)] misses D_3 = 3.673 (predicts 3.627).

## Proposed issue comment

Steps 1 to 4 of "why D = 3.973" are on wip/i1335-whytwo (`notes/WHY_TWO_LOBES.md`). No reason for the number was found.

| question | answer |
|---|---|
| Is l = 2 special? | No. The rate runs from 6 lobes down to l = 1 without a break. |
| Does it end in the shift of the center? | At D 5 yes, in the g = 0 gauge. At D 4 no. |
| Where does D enter? | Near 3.97 mostly through the background. |
| What lifts 3.551 to 3.973? | The terms with derivatives of the perturbed metric. |
| Candidate: lift as 1 / [l (l + D - 3)] | Misses at l = 3, 4, 6. |
