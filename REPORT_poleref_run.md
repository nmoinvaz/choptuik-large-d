# Run report: reading of paper/reversal (#1326)

## Verdict

The equations hold at D = 4 and 5. Four statements are false: θ is called time (it is χ), Fig. 1's field has the wrong
sign, the test the paper says the solutions pass fails at D = 3.4 to 5, and solution 2 does not rest most of the time.
Also 8 too strong, 5 unclear, 2 taste, 11 student stops. All are in REPORT_poleref.md with replacement text.

## Commits on wip/i1326-poleref (from merge/pole 3dfe6d70b)

- 03e80999b paper/reversal: add a reading of the draft against its files
- 6f537f7ee paper/reversal: tighten three findings of the reading
- this file, in a last commit of its own

## Commands

| command | exit | decisive line |
|---|---|---|
| `paper/reversal/check_paper.py` | 0 | 15 ok, PASS |
| same, each of its 12 mutations | 1 | each fails |
| `solver/newmath/center_pole.py planted` | 0 | 12 PASS |
| `solver/newmath/reversal.py limit` | 1 | D 3.2 to 8: 9 of 19 pass |
| same, `--mutate=s_n`, `s_n2`, `reverse` | 1 | 0 of 19 pass |
| `solver/newmath/reversal.py exact` | 0 | passes |
| same, `--mutate=s_n`, `law`, `coef` | 1 | each fails |
| `eqcheck.py` (D = 4 and 5) | 0 | PASS |
| same, `--mutate=root`, `power`, `kasner`, `cstar`, `reversal`, `area`, `residue`, `wave` | 1 | each fails |
| `wrap_prose.py --since origin/main` | 0 | |
| `proof_status_lint.py`, `check_links.py`, `check_la_sites.py`, `check_csv_makers.py` | 0 | |
| `make_doc_index.py check` | 1 | SOFTWARE.md's folder list is stale |
| `make -n -C paper/reversal check` | 2 | No rule to make target 'make_values.py' |

`make_doc_index.py check` fails on the branch as merged: SOFTWARE.md lacks `paper/reversal/`. `make_doc_index.py write`
fixes it; the change is not committed here. `eqcheck.py` is in `~/Source/out-lightref/poleref/`, not in the repository.
`reversal.py limit` without `--mutate` rewrites `reversal.csv`; the file was restored.

## Not done

- The cited works were not opened. What is said of them was checked against notes/LIT_REVIEW.md only.
- The figures were read from their script and captions, not rebuilt.
- hpkernel neither built nor changed.

## Wrong in notes

See section 4 of REPORT_poleref.md: Belinskii and Khalatnikov both quoted and "not read"; left-out states read up to
1.46, not 1.1; 2% without the cut against 1.4% planted.

## relations.csv

Rows for the subject: R067 to R101, R203 to R210. Rechecked here at D = 4 and 5: R067, R068, R088, R089, all
confirmed. No row added; none refuted.

## Proposed findings row

numerical evidence: paper/reversal at 3dfe6d70b: the area test it says the solutions pass fails at D 3.4 to 5
(reversal.py limit, 9 of 19 pass); solution 2 rests under half of a half period at D 4 to 7.

## Proposed issue comment

Read paper/reversal against its files. Equations hold at D = 4 and 5. Four false statements (which coordinate is time,
the sign in Fig. 1, the area test at D = 3.4 to 5, solution 2's rest) and replacement text are in REPORT_poleref.md on
wip/i1326-poleref. The branch also needs `make_doc_index.py write`.
