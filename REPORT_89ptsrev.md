# Review of the certificates at D 175 and D 150 (#89)

## Verdict

Both certificates hold up. No error was found in the bounds of `nk_point.py` or in its two runs. The 16 bounds at
1/n not 0 hold by hand, and a second program gets the residual, 40 sample columns and the column of omega below the
printed bounds at both D.

The second program does not bound the second derivative C, and it samples the column classes. C and the unsampled
classes rest on the hand derivation and on `nk_point.py`.

The note is `proof/A_points_review.md`.

## Commits

Branch `wip/i89-points-review`, from origin/main 46bf9feb4, tip 2dc9c348d before this report.

```
2dc9c348d proof: note two things in A_all.md and the high harmonics below D 175
012ae657d proof: give the verdict and what D 140 and 130 would need
7f10d9df4 solver: count the new checker in SOFTWARE.md's folder list
0abec1a4e proof: record the four mutations of the second program
6ca855571 proof: record the second program's results at D 175 and 150
8b373a725 solver: add the sample columns of the certificates at D 175 and D 150
284a4950e solver: write each estimate of the column next to the block as it comes
ad43ec1f8 solver: run the checker's cheap tests before its long ones
cfb28bfd4 proof: record the rerun at D 175 and the comparison with the full solver
9caddb7dd solver: keep 70 powers past its own in a checker column
bf01d5489 solver: drop a needless term from the checker's rounding bound
1cba88328 proof: describe the second program for D 175 and D 150
96e3a88ef solver: sharpen the checker's bounds of the tails
9a42b180e solver: search the radii for the checker's bound of the tails
08ae0a53d solver: keep the checker's outer radius inside the fields' radius
688eef09f solver: estimate the column next to the block at lower D
7530ae29a solver: stop a mutated checker run at its first failure
d2895bd91 proof: derive the bounds of the certificates at D 175 and D 150
4f90907db solver: fix the checker's bound on the change of P in the field tails
dd1973ec0 solver: compare the certified Delta with the full solver's rows
8fe6232e6 solver: add a checker for the certificates at D 175 and D 150
```

`SOFTWARE.md` changes in one line (a file count, written by `make_doc_index.py write`).

Raw output: raw-data repository, folder `I89-89ptsrev`, commit 14626b739.

## Commands

All from `solver/inner_conv`, one thread, `nice -n 12`. The full command lines are in `run_nkp175.sh`,
`run_check.sh` and `run_mut_est.sh` of the raw folder.

| command | exit | decisive line | time, peak memory |
|---|---|---|---|
| `review_points_89.py dump` (nk_point.py at D 175, unchanged) | 0 | CLOSES, Delta = 1.702296195606 +- 3.45e-13, Z 0.9476 | 1351 s, 5.5 GB |
| `review_points_89.py check`, D 175 | 0 | D 175: every check passed | 2956 s, 2.5 GB |
| `review_points_89.py check`, D 150 | 0 | D 150: every check passed | 2906 s, 3.0 GB |
| `check`, D 175, `--mutate=drop_column` | 1 | FAIL recorded columns, missing [(77, 1)] | 0.4 s |
| `check`, D 175, `--mutate=no_euZ2` | 1 | FAIL residual outside the block 2.116e-08 | 304 s |
| `check`, D 175, `--mutate=no_Ae` | 1 | FAIL residual outside the block 8.080e-08 | 294 s |
| `check`, D 175, `--mutate=shift` | 1 | FAIL \|X F\| <= 2.000e-10 | 470 s |
| `review_points_89.py delta`, D 175 / D 150 | 0 / 0 | row - center 1.813e-27 / 2.606e-27 | seconds |
| `delta --mutate=shift`, D 175 / D 150 | 1 / 1 | row - center 4.6e-11 | seconds |
| `review_points_89.py estimate`, from d150 / from d175 | 0 / 0 | controls 0.884718 (check 0.885323), 0.926032 (0.923831) | 3099 s / 526 s, 6.0 GB |

The check runs used the script of 9caddb7dd, the mutations and estimates that of 284a4950e. Each is stored beside its
logs as `snapshot.py`.

From the root, after the last change of the note: `wrap_prose.py --since origin/main`, `proof_status_lint.py`,
`check_links.py`, `check_csv_makers.py`, `make_doc_index.py write` and `check`, and `check_la_sites.py` in
`solver/proof` all exit 0. `wrap_prose.py` first failed on one line of the note, which was rewrapped.

## Not done

- No second bound of C, and no second proof of the class bounds beyond the sample.
- No certificate at D 140 or 130. The J needed there is from single columns at a nearby center (numerical evidence).
  The class of high harmonics was not estimated, and neither were time and memory at J 100 or 116.
- D 150 was not rerun with `nk_point.py`, and its columns were not recorded. The task asked for the rerun at D 175.
- Earlier check runs were stopped or failed while the second program's own bounds were too crude (`check_first/` to
  `check_t120/`). The causes were in my script: a wrong factor in a tail bound, a radius past the fields' radius, tail
  bounds too weak to pass, and a needless term in a rounding bound.

## In the notes

- A_all.md section 6, "The runs at D 175 and 150 have had no independent review and no second program": out of date
  once this review is taken. Proposed: "The runs at D 175 and 150 are reviewed in
  A_points_review.md (as a link), whose second program gives the residual and 40 sample columns; the bound of
  the second derivative is nk_point.py's alone."
- Same paragraph, "0.83 at D = 200 with the settings of D = 175, then 0.91 and 0.96": the third value is at J 84, the
  first two at J 76. At a fixed block the growth is larger than it reads.
- The task text cites A_all.md section 7 for these certificates. They are in section 6.

## Proposed findings row

The certificates at D 175 and D 150 are certified and reviewed: the 16 bounds at 1/n > 0 hold by hand, and a second
program gets the residual and 40 sample columns below the printed bounds. The bound C has one program. D 140 and 130
need J about 100 and 116 (numerical evidence).

## Proposed issue comment

Reviewed the single-dimension certificates at D 175 and D 150. Both hold up.

- The 16 bounds `nk_point.py` uses at 1/n not 0 were rederived by hand.
- A second program (`solver/inner_conv/review_points_89.py`) encloses the residual, 40 sample columns and the column
  of omega at each D, all below the printed bounds. The closing inequality and Delta follow.
- The rerun at D 175 gives the stored run again, and the full solver's rows lie inside both intervals.
- Four mutations are all caught.

The bound of the second derivative and the unsampled column classes still rest on one program. Going down, the column
next to the block suggests J about 100 at D 140 and 116 at D 130 (numerical evidence).

Note: `proof/A_points_review.md`. Raw output: `I89-89ptsrev`.
