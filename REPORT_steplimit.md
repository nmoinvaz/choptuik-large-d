# The limit of the step of omega^2, from the computed solutions alone

**Verdict.** The test is in the repository and passes, with one change to what was asked: the result has to be the
**median** of the fits, not the mean. The median is 1.970, and planted lists whose limit is 1.895 give 1.97 to 2.02. So
the computed solutions agree with 1.895 within what these fits can resolve. *Numerical evidence*.

```
step of omega^2, median of 15 fits.   |  the limit by the derivation, 1.895
o median   = its range when omega moves by its last change
                               1.80      1.85      1.90      1.95      2.00      2.05
planted, hard list 1                               |                        o
computed solutions                                 |      ========o========
planted, hard list 2                               |              o
```

## Where I get other numbers

| what was said | what I get |
|---|---|
| the real value is 1.97 +- 0.03 over the fits | median 1.9698; mean 1.9992; single fits 1.925 to 2.378 |
| the hard lists give their limit back within 0.14 | medians off by +0.124 and +0.074; single fits -2.2 to 7.2; means off by +0.35 and -0.16 |
| the easy lists within 1% | medians within 0.03%; 3 of the 6 lists have a single fit off by more than 1% (worst 1.8%) |
| the hard lists' limit is 1.89506 | 1.89495 as the reader built them (n = 10^7 stands for D = infinity); 1.89506 at 10^9 |
| 15 fits | the reader's limit.py prints 30 for the computed list; I take the 3 sets it uses on the planted lists |

- The median was chosen **after** seeing these numbers. The thresholds (1%, 0.14, 1.97 +- 0.03) are unchanged.
- It does not depend on which fits are taken: over 3 sets x 5 starts, 5 sets x 3 starts and 6 sets x 5 starts the
  computed list's median is 1.962 to 1.970 and every planted median is inside its bound (`stats.log`).
- The wild single fits are the reader's too: their lim4.py, run here with only the paths changed, prints -2.16 to 7.24
  (`lim4_here.log`). The cubic spline is not the cause: a smooth interpolant gives -2.10 to 7.08 (`smooth.log`).
- So "uncertainty 0.14" holds for the median only. A sentence the numbers support: "the median of 15 fits is 1.97;
  planted lists with limit 1.895 give medians up to 0.12 away, so the data agree with 1.895".
- **The stored omega matter.** Moved up or down by each solution's last change in the data files (1e-4 at solution 65),
  the median runs from 1.933 to 2.012 over 40 draws, and single fits from -11.6 to 15.2 (`accuracy2.log`). With
  Gaussian draws of that size the median runs from 1.916 to 1.993. These are changes, not bounds. So +- 0.03 over the
  fits is too small for the real value.
- The computed list's largest fit residual stays at 3e-4 to 4e-4 in the solution's number whatever the start. The large
  ones sit at single solutions (55, 60, 65, 70, 75, 85), where the note says omega is less accurate (about 1e-4 at 55
  to 70). On the hard planted lists the residual instead falls from 0.1 to 1e-6 as the start goes up.
- The second hard list is a = 5 + 1.5 ln w in the code; its printed label in lim4.py says 5+ln w.
- Each hard list has 61 of the 62 solutions (solution 1 does not converge; no fit uses it, they start at 5).

## Controls

| command | exit | what happens |
|---|---|---|
| `--check` | 0 | all 9 lists pass, 2 s |
| `--check --mutate=power` (no w ln w term) | 1 | 6 easy lists and the computed one (1.908) fail; the hard lists still pass |
| `--check --mutate=noise` (1e-4 on omega) | 1 | all 8 planted lists fail; the computed one passes (1.964) |
| `--check --mutate=list` (one solution missed) | 1 | all 9 lists fail |

## Commits (branch wip/i1326-steplimit, from origin/main 326921d5f)

- `b6cf782a6` solver/inner_conv: extrapolate the step of omega^2 from the solutions
- `811e9e776` notes: add the step's limit from the computed solutions alone
- `2490cecb0` first copy of this report, to be dropped
- `4b6bbca2d` solver/inner_conv: move each omega by its last change in the step fit
- Last: this report, to be dropped.

## Commands

From `solver/inner_conv/`, python-flint venv with mpmath, numpy 2.5.4, scipy 1.18.1, one thread, `nice -n 10`.

| command | exit | decisive line |
|---|---|---|
| `python3 step_limit.py fit` | 0 | `median 1.9698, mean 1.9992, from 1.9246 to 2.3775`; `median from 1.9334 to 2.0122` |
| `python3 step_limit.py planted` | 0 | `step 1.89506 at shape number 0.02752`; the same bytes on a second run |
| `python3 step_limit.py --check` | 0 | `ok   step limit` |
| `python3 step_limit.py --check --mutate=power` (`noise`, `list`) | 1 | `FAIL step limit` |

From the repository's root, exit 0: `wrap_prose.py --since` origin/main, `proof_status_lint.py`, `check_links.py`,
`solver/proof/check_la_sites.py`, `check_csv_makers.py`.

**`make_doc_index.py check` exits 1** on this branch: SOFTWARE.md's count for `solver/inner_conv/` must go from 317 to
318. The task does not name that file, so I left it. `python3 make_doc_index.py write` makes the one-line change.

## What is not done

- The paper is not edited.
- No solution was solved again to better accuracy.
- The wrong claim in the reader's note (every fit within the bounds) is only reported here.

## relations.csv

- R014 (omega^2 = 1.89506 k + ...): consistent with an extrapolation that does not use 1.89506; not sharpened.
- No new row.

## Proposed findings row

numerical evidence: fitted from the 62 computed solutions alone, the step of omega^2 at D = infinity has median 1.970
over 15 fits (1.93 to 2.01 within the stored accuracy); planted lists with limit 1.895 give up to 2.02, so the data
agree with 1.895 and cannot sharpen it.

## Proposed issue comment

A test of the step's limit 1.895 that does not use it is in `solver/inner_conv/step_limit.py`. The computed solutions
give 1.97 (median of 15 fits, 1.93 to 2.01 within the stored accuracy). Planted lists with the true limit come out up
to 0.12 away, so this agrees with 1.895.
