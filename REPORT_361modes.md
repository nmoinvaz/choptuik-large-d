# #361: independent review of the count of growing modes at D = ∞

## Verdict

**No fault found that changes the count.** The argument of `proof/A_all_modes.md` is right, `mode_cert.py` bounds what
it must, and a probe with its own operator agrees. The contour at J 92, M 41 is not reviewed here.

The review is `proof/A_all_modes_review.md` on `wip/i361-modes-review`. It covers `mode_cert.py` at 37f3c5e75,
e4ce67c25 and edaf48808, and `nk_point.py` at 93c1f3b11.

| findings | status |
|---|---|
| F1 to F4, F7, F8 | taken in edaf48808 |
| F5 | taken in f6b4dd016 |
| F6 | taken in 2850ecd45 and 14de51efd |
| F9: the F1 line, as I proposed it, misses a second-order term | open; negligible at the ϱ seen |
| F10: records name no flint versions and no hash of the center | open |
| 1.1 to 1.3: three sentences of A_all_modes.md | taken in 2850ecd45 |

## Commits

| commit | what |
|---|---|
| 9fcb6715f | verdicts on the paper argument |
| 0c63bb018, 329bd4894 | `mode_probe.py`: operator, phase, count, error of s |
| e1d848f8e, 71ea2e9aa | table of bounds; faulty inputs for `join` |
| 0aff552f5 | merge of wip/i361-convergent at e4ce67c25 |
| 7d5e3f78a, aae8d088d, e2893dd07 | `Thin` read and checked with a second K |
| f4b3a6855, 342c9e424, 7cd2b6660 | two faults of the probe's ball arithmetic fixed |
| 2c75853a5, ad95eca61 | F7, F8; the probe's results |
| 2a2c9d4aa | verdict, controls, the two later changes |
| 1bc9a8897 | copy of this report (drop it) |
| the next two | the note: what was taken since; this report again (drop the last) |

Several of these have no commit body, against the rule of 1-3 sentences. They are pushed, so I did not rewrite them.

## Commands

`P` = `nice -n 10 /Users/nathan/Source/venv-1128m/bin/python`, `C` = `/Users/nathan/Source/out-361/modes/inf130.json`,
`O` = this folder, 4 threads. Probe commands run in `solver/inner_conv`. python-flint 0.9.0, FLINT 3.6.0.

| command | exit codes of its checks | decisive line |
|---|---|---|
| `P mode_probe.py count C 40 21` | 0 | count 3, wanted 3: AGREES |
| `P mode_probe.py count C 40 21 --b=1.5 --want=2` | 0 | count 2, wanted 2: AGREES |
| `P mode_probe.py count C 30 15 --mutate=sign` | 1 | count 2, wanted 3: FAILS |
| `sh O/small_probe2.sh` | 0; dump on the zeros 1 | columns, series, phase pass on six pieces |
| `sh O/res_rerun2.sh` | 0; both mutations 1 | residuals within bounds on seven pieces |
| `sh O/final_runs.sh` | controls 1 (the `half` dump 0) | join 3.000000 and 2.000002, NOT CERTAIN |
| `sh O/assert_test.sh` | right code 0, planted signs 1 | "Thin and K disagree at order 1" |
| `sh O/join_test.sh` | old 0, proposed 1 | F8: the old join counts 3 at a phase of 3.167113 |
| `sh O/newjoin_test.sh` | base 0, six faulty files 1 | "off the contour", "no piece starts at", NOT CERTAIN |
| `sh O/hat_test.sh` | 0 | ĥ = 0 changes no bound in six digits: the control does not fire |
| `P nk_point.py C inf 60 31 --Jc=130 --Mc=71` (93c1f3b11) | 0 | one solution within 2.1e-15 of the centre |

`e4ce67c25` is needed for the scripts that cut the center at Jc 60: the final code refuses that cut. `assert_test.sh`,
`join_test.sh` and `hat_test.sh` run scratch copies; their diffs against e4ce67c25 are in `O/patches`.
`newjoin_test.sh` extracts edaf48808 into `O/new_code`.

Lints from the root of the worktree:

| lint | exit |
|---|---|
| `wrap_prose.py --since origin/wip/i361-convergent` | 0 |
| `proof_status_lint.py` | 0 |
| `check_links.py` | 0 |
| `make_doc_index.py write`, then `check` | 0 |
| `check_csv_makers.py` | 0 |
| `solver/proof/check_la_sites.py` | 0 |

`make_doc_index.py write` changed one line of `SOFTWARE.md` (the file count of `solver/inner_conv/`). No CSV was added,
and no script needs an 80-bit `np.longdouble`.

## Not done

- The contour at J 92, M 41: t5's run. The verdict is not a verdict on its output.
- The two assertions of F7 at J 92, M 41: their tolerance has been tried at J 30, M 15 only.
- ĥ has no numerical check that can fail. It rests on the argument on paper.
- The new weight choice of `nk_point.py` was not exercised on `nk_box.py`.

## Wrong or missing in the notes

- 2850ecd45, `A_all_modes.md`: "a disc of radius 0.03 or more" on the top edge is a number about the run at J 92, M 41,
  which I have not seen. My small run at 37f3c5e75 had a top-edge piece of radius 0.0196 (`O/s_top_far.jsonl`). Check
  it against the final records, or drop the number. The argument only needs a radius far above the rounding of ω.

## Proposed findings row

> #361 count of growing modes at D = ∞, independent review (A_all_modes_review.md): no fault found that changes the
> count. A second operator stays within mode_cert's bounds on the pieces probed (largest column ratio 0.99995) and its
> determinant at J 40, M 21 winds 3 (numerical evidence). The certificate waits on the full contour.

## Proposed issue comment

> Independent review of the mode count at D = ∞: no fault found that changes the count.
>
> - The argument of `A_all_modes.md` checks out by hand.
> - `mode_cert.py` was read line by line. Ten small findings; eight are taken.
> - A probe with its own operator stays within the program's bounds on six pieces and counts 3 (2 up to Re λ = 1.5) at
>   J 40, M 21. That count is numerical evidence, not a bound.
> - Still open: a second-order term in one column bound, and flint versions and a center hash in the records.
>
> The full contour is not covered by this review.
