# Report: the multipliers' Jacobian at every M that closes (#360, P3 and P6)

## Verdict

The proposed proof holds, with one change at step 4 and no gap. Given Braaksma's theorem (H1) and the closing inequality
at that M, S(a*) = 0 with a nonsingular real (M + 1) x (M + 1) Jacobian, so the zero is isolated. It has no box size, it
is one zero per M, and it has had no independent review.

| claim (proof/A_simple_zero.md) | status |
|---|---|
| S(a*) = 0 and DS(a*) nonsingular | proved, given H1 and the closing inequality |
| DS(a*) singular exactly when the program's DF(x*) has a kernel (the converse) | proved, given H1 |
| a* is an isolated zero of S, modulo the phase | proved, given H1 and the closing inequality |
| a radius of uniqueness | not proved |

Step 4: the kernel vector is taken at a radius rho' a little below rho, where the program's operator is still injective.
Neither a radius of y* larger than rho nor a finite norm at rho is needed.

M covered at my base: odd M >= 261, M from 1 to 37, 45, 61, 101, 199 (first program), odd M from 1 to 25 (second
program). The target branch now also has one run each at 39 and 259 (99686ffb3), and the argument covers them too. It
has A_all_truncation2.md (5048c72ce, "not reviewed"), which closes from M = 135. If a review accepts it, the argument
should cover those M as well; I did not check it against that note.

## Commits

Branch `wip/i360-simple-zero`, from 6457dee42.

| commit | title |
|---|---|
| 794dca79a | proof: show the multipliers' Jacobian is nonsingular at each closing M |
| 472798bfa | proof: correct why the doubled system keeps the two exponents |
| ccb1983ad | solver: add checks of the multipliers' nonsingular Jacobian |
| 548807c1e | solver: check the multipliers' Jacobian from the jump at M = 1 and 3 |
| af31714ba | proof: add the checks of the nonsingular Jacobian |
| aab6923db | proof: wrap a line of A_simple_zero.md |
| last | this report, as REPORT_360simple.md (drop it) |

`wip/i361-convergent` has moved to 5048c72ce. I did not merge it. A trial merge conflicts only in the generated
SOFTWARE.md (I changed one file count): take either side and run `make_doc_index.py write`.

## Commands

From `solver/inner_conv`, one thread, nice 10. Logs are in this folder.

| command | exit | decisive line | log |
|---|---|---|---|
| `simple_zero_check.py --csv=data/simple_zero.csv` | 0 | all criteria passed | run.log |
| `... --mutate=leading` | 1 | K0 2.0e-3 and 5.9e-3 | mutate_leading.log |
| `... --mutate=sign` | 1 | K3 0.98 and 1.8; 6 criteria | mutate_sign.log |
| `... --mutate=moved` (A x 1.001) | 1 | K6 0.99; 9 criteria | mutate_moved.log |
| `... --mutate=column` | 1 | K6 1.06 | mutate_column.log |
| `... --mutate=deep` | 1 | K5 1.7 and 2.3; 4 criteria | mutate_deep.log |

| check | M = 1 | M = 3 |
|---|---|---|
| late-coefficient matrix L, scaled smallest singular value | 0.62 | 0.72 |
| L against a central difference of the series, relative | 7.8e-38 | 2.2e-34 |
| planted theta-shift column over L | 5.7e-101 | 9.2e-61 |
| lateral jump at xi = 0.2, its Jacobian's difference error | 3.0e-5 | 5.1e-4 |

At M = 3 and xi = 0.3 the jump's Jacobian agrees with the certified box's to 2.2e-6 of each column (box radius 3.6e-6).
That does not check the determinant: the certified matrix has scaled smallest singular value 3.0e-7.

From the root: `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py`, and
`check_la_sites.py` in solver/proof each exit 0. `wrap_prose.py --since 6457dee42` exits 0.
`wrap_prose.py --since origin/wip/i361-convergent` exits 1, on proof/A_all_truncation.md only. I did not touch
that file; the target branch rewrapped it in 9fd18811c after my base.

## One criterion was changed after the numbers were seen

The first criterion on the jump's Jacobian J was a scaled smallest singular value above 0.01. It fired at M = 3
(7.5e-7). The certified matrix fails it too (3.0e-7), so it measured conditioning. It was replaced by
||J^-1 (J(2h) - J(h))|| < 0.1. `--mutate=deep` was added to show that the new one can fire.

## What the checks share and do not show

- K1 compares with `conv_mp.py`, K5 and K6 use `lateral_np.py`, K6 also uses `certify_M.py` and its M = 3 box.
- That L stands for DS rests on the large-order relation, which is used and not proved.
- No change of variables from L to J was computed, so they are not compared by ratios or sign.
- Only M = 1 and 3 were run.

## Not done

- No independent review.
- No size for the neighborhood.
- H1's hypotheses were not rechecked beyond what the note states for the doubled system.
- I did not check whether any stored result used `lateral_np.jump` at r1 = 0.3.

## Found (not edited)

1. A_all_truncation.md section 11 (b) lists simplicity of these zeros as not following for M > 7 (line 495 at
   6457dee42, 556 at 5048c72ce). It follows, given H1, once this note is accepted.
2. `lateral_np.jump` has default r1 = 0.3. At the certified M = 3 zero it returns |J_1| about 9e2 there, 4e-11 at
   r1 = 0.25 and 4e-14 at r1 = 0.2 (jump_point_scan.log). Every caller I found passes r1. `lateral_np.py scan` prints
   r1 = 0.3 beside 0.25.

## Proposed findings row

Status: proved, conditional on H1; not reviewed.

> Given Braaksma (H1) and the closing inequality at M, the multipliers S have a nonsingular real (M+1)x(M+1) Jacobian
> at the D = inf programs' zero, so it is simple and isolated: odd M >= 259, 1-39, 45, 61, 101, 199. No radius; one
> zero per M, not all; nothing at M = inf. Not reviewed.

## Proposed issue comment

At each M where a D = inf program closes, the zero of the multipliers is now simple and isolated, given Braaksma's
theorem (branch `wip/i360-simple-zero`, proof/A_simple_zero.md). This needs no new computation per M: a kernel vector of
the multipliers' Jacobian would be a kernel vector of the program's operator, which is injective.

| M | status of DS nonsingular |
|---|---|
| 1, 3, 5, 7 | certified by Theorem A's boxes, without H1 |
| odd M >= 259, and the runs at 1-39, 45, 61, 101, 199 | proved given H1 and the closing inequality; not reviewed |
| 41, 43, 47-59, 63-99, 103-197, 201-257 | not covered (A_all_truncation2.md would give 135 on, if accepted) |

It gives no radius of uniqueness and says nothing about other zeros or about M = inf.
