# REPORT: review of the certificate for a box of dimensions (#361)

## Verdict

Section 7 and the step from the nodes to the box hold. At 0df6d88c9 the weighted norms of section 6 were float sums, not
bounds, so any run made with them, box 1 included, proves nothing until it is repeated; b812a23f7 to 6efbc32e1 mend this
and the smaller findings, no finding is open, and no probe found a value above its bound.

The full text is `proof/A_all_box_review.md`.

**Box 1 has no verdict with the mended code yet.** `nk/box1b` (8cf68f039) did not close: nodes 18 to 24 of 25 have
infinite near columns for want of 80f36ba02. `nk/box1c` repeats it with 6efbc32e1's code; its nodes 18 and 24 are
finite, and it had not finished when this was written.

## Commits (branch wip/i361-box-review, base 23d1da5e5)

624667b73, bbcc5ec2c, 1a1618b29, 25bcd0179, ac6b5a2c2, f2707b9d2, 2e26ee373, 5f94cc98a, a787d501b, bd19ce50d, a4c5eb1cf,
96100caf8, 7f573438a, 11c4c1f96, dc9b1d97b, 356ccd391, 85b58dad9, 364c81c96, 1c52b123d, 721cc1b77, then this report.

## Commands, exit codes and decisive lines

`P` is /Users/nathan/Source/venv-1128m/bin/python. The scripts `run_*.sh` in /Users/nathan/Source/out-361box hold the
full arguments, and the docstring of `nk_box_probe.py` records the commands behind the CSVs.

| command | code under test | exit | decisive line |
|---|---|---|---|
| `nk_box_probe.py` small box | 80f36ba02 | 0 | PASSES: nothing above its bound |
| same, `--mutate=cos` | 0df6d88c9 | 1 | FAILS: near column / bound on the box; near column / its own interpolation |
| same, `--mutate=gap` | 0df6d88c9 | 1 | FAILS: change of \|Y\| / allowed by grow |
| same, `--mutate=notau` | 0df6d88c9 | 1 | FAILS: tau, H frozen above 20: column; ... |
| same, `--mutate=power` | 0df6d88c9 | 1 | FAILS: e part of A_e, shifts up to 4, 8, 12 / its bound |
| same, `--mutate=tau` | 0df6d88c9 | 0 | PASSES (expected: no tau ratio is above 0.5) |
| `nk_box_probe.py spot` box 1 | 0df6d88c9 | 0 | PASSES |
| same, `--mutate=half` | 0df6d88c9 | 1 | FAILS: at a node: near column / z; ... |
| `nk_box_probe.py xf` box 1 | 8cf68f039 | 0 | PASSES |
| same, `--mutate=half` | 8cf68f039 | 0 | PASSES (expected: the ratio is 0.005) |
| same, `--mutate=shift` | 8cf68f039 | 1 | FAILS: \|X'F\| / bound on the box |
| `nk_box_probe.py point` D 300 | 8cf68f039 | 0 | PASSES |
| same, `--mutate=noidentity` | 8cf68f039 | 1 | FAILS: column \|mu\| > M2 / nk_point's wide |
| `nk_box_probe.py exact` | 8cf68f039, 6efbc32e1 | 0 | PASSES, the same table |
| same, `--mutate=norem` | 8cf68f039, 6efbc32e1 | 1 | FAILS: ... distance from the moved state / its remainder |
| same, `--mutate=nodouble` | 8cf68f039, 6efbc32e1 | 1 | FAILS: ... weighted norm / Exact's |
| `nk_box_probe.py sizing` D 1000 | 8cf68f039 | 0 | PASSES: largest float/enclosed 1.000000001, Z 0.605939 |
| same, `--mutate=unweighted` | 8cf68f039 | 1 | FAILS: largest float/enclosed 9.272893872 |
| `nk_weight_check.py nk/v_1000.json 1000` | 8cf68f039 | 0 | Exact below the true norm: 0 of 8, without a value: 2 |
| same, `--mutate=unweighted` | 8cf68f039 | 1 | wc/d1000--mutate=unweighted.log |
| `e0_exact.py` (`Exact` at D = infinity) | b812a23f7 | 1 | AttributeError |
| same | 8cf68f039 | 0 | Exact at e = 0: ok |
| `nk_box.py join` on a private copy of box 1 | 80f36ba02 | 0 | CLOSES, Z 0.7009, r 6.14e-13, the five lines of join25.log |
| `nk_box.py join`, small box, whole pipeline | 6efbc32e1 | 1 | DOES NOT CLOSE ... within 2.9e+05 (expected: unresolved box) |
| same, `--tol=3e-9` | 6efbc32e1 | 1 | a sample is not finite or belongs to another run |
| same, one entry of `X.npy` changed | 6efbc32e1 | 1 | a sample is not finite or belongs to another run |
| `check_csv_makers.py` | 721cc1b77 | 0 | 322 tracked CSVs |
| `make_doc_index.py write` | 721cc1b77 | 0 | wrote notes/README.md and SOFTWARE.md's folder list, no change |
| `wrap_prose.py --since origin/wip/i361-convergent` | 721cc1b77 | 0 | 0 of 198 files gained prose lines over 120 |
| `proof_status_lint.py` | 721cc1b77 | 0 | 0 lines listed |
| `check_links.py` | 721cc1b77 | 0 | 0 broken |
| `make_doc_index.py check` | 721cc1b77 | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 721cc1b77 | 0 | 0 left, 0 stale exemptions |

## Not done

- No probe covers `Exact` at a weight where it gives no value (sigma 0.5 and 0.85, x 1.7 on the small center). That is
  the safe side.
- The D = 300 test of the far columns would not see a bound too small by a factor below 17.
- The bounds on the small box are far from tight (near columns 2.8e6), and the box 1 probes are samples, not suprema.
- The second derivative (join's C) was read, not probed.
- Box 1b's failure was read from its logs and samples, not rerun by me. `box1c`'s verdict was not reviewed.
- 6efbc32e1's small-box run tests the tag. It says nothing about a box that closes.

## Wrong in the notes

- A_all.md section 6 said `nk_weight_check.py`'s old bound is below at 5 of 8 weights; on `nk/v_1000.json` it is 6 of 8.
  6efbc32e1 has it right now.
- The code at b812a23f7 did not run: `nk_box.py inverse` and `sample`, and `nk_point.py` at D = infinity. Fixed in
  8cf68f039.
- 6efbc32e1's `join` refuses samples made by older code, box 1's and box 1b's among them. Join those with their own
  code.

## Proposed findings row

Box certificate review (#361, A_all.md sections 6-7): section 7 and the node-to-box step hold. Section 6's weighted
norms were float sums, not bounds, at 0df6d88c9; fixed by b812a23f7 to 6efbc32e1. Probes off the nodes found nothing
above a bound (numerical evidence). Box 1 is unproved until a run with the enclosed norms closes.

## Proposed issue comment

Independent review of the certificate for a box of dimensions, `proof/A_all_box_review.md`.

- Section 7 and the step from the nodes to the whole box hold.
- At 0df6d88c9 the weighted norms of section 6 were float sums, not upper bounds. b812a23f7 encloses them.
- The other findings are fixed by 8cf68f039 and 6efbc32e1. None is open.
- Probes at e between the nodes found no value above a bound. These are sample points, not suprema.
- Box 1 needs a repeat with the enclosed norms. The run with 8cf68f039 does not close without 80f36ba02.
