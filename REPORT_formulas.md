# notes/FORMULAS.md and its checker (#1326)

**Verdict.** The page is written: 49 labeled formulas in 9 groups, one letter table, the relations between them, the
failed ones and the disagreements. The checker passes 43 labels (242 comparisons, 11 s) and each label's 1 % mutation
fails. Only 40 of the 43 evaluate their formula: C4, G2 and G4 reread stored predictions, because the states they need
are in the raw-data repository. The other 6 labels have no stored table.

Branch `wip/i1326-formulas`, base `origin/main`. Nothing was derived or fitted. No other note, no README.md in the root
and no paper was changed.

## Commits

| commit | what |
|---|---|
| d8dbd1fa9 | labels and sources |
| f86188d17 | a link fix |
| fc296c4da | letters and formulas |
| 58cb6b8d1, ef7adcb36, acfddf3ee | the checker, in three steps |
| 0e8b44b7c | checks for the lock, ring count and mode rule formulas |
| 926b44881 | the new entries K1, K2, G3, G7, L6, S2, U1 |
| 190fa59d8 | relations, disagreements, measured accuracies |
| 316b44280 | indexes, written by `make_doc_index.py write` |
| a2b445b27 | K1's mutation left a shared function patched, so K2 ran with it under `--mutations` |

## Commands

From the worktree root, with `/Users/nathan/Source/venv-1326k/bin/python`, one thread.

| command | exit | decisive line |
|---|---|---|
| `solver/newmath/formulas.py` | 0 | 43 labels, 242 comparisons, 0 labels miss (11 s) |
| `solver/newmath/formulas.py --mutations` | 0 | 43 mutations, 0 not caught |
| `solver/newmath/formulas.py --mutate=LABEL`, one process for each of the 43 | 1 each | FAIL on that label, no errors |
| `wrap_prose.py --since origin/main` | 0 | 0 of 427 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3828 links checked, 0 broken; 0 split table rows |
| `make_doc_index.py write`, then `check` | 0 | check: pass |
| `check_csv_makers.py` | 0 | 1258 tracked CSVs, 157 registry rows |
| `hp/dd_parts.py check` | 0 | PASS |
| `check_la_sites.py` (in `solver/proof`) | 0 | 0 left, 0 stale exemptions |

80-bit `np.longdouble` is not needed.

## What the checker does not show

- **Not evaluated:** C4, G2 and G4 compare stored numbers with each other. Their mutation moves a stored number, so it
  shows that the comparison can fail, not that a coefficient is right.
- **No stored table:** U1, S3, X3, X4, X5, X6.
- **Bars.** Where the page's source states no accuracy, the bar is the stored digits or the last term kept. The output
  says so on each line.
- **Same data.** P3 and C3 are checked at fitted points only. Several checks compare with a note's stored column, so
  they show that the formula as printed reproduces it, not that it is right: L2, L3, N3, L6, G3.
- **Unmerged branches.** G3, G7 and L6 read the pinned commits b8c1e0006 (`wip/i1326-moderule`) and 73fc41383
  (`wip/i1335-ringswing`). A clone must have them. After a squash merge and a branch deletion the pins stop resolving,
  so they should then point into main.
- `wip/i1326-moderule`, `wip/i1335-ringswing` and `wip/i1331-cutpick` were still moving. The entries give their state at
  the commits above and at 0bf5c12f2.

## Wrong or unsupported in the notes

Not fixed. The first four are in the page's "Disagreements found".

1. MODE_TONES.md's verdict says the averaged tones miss by 0.07 to 0.15. Its own table gives 0.064 to 0.154.
2. 1/D coefficient of Δ: 10.37528 derived, 10.374963996 in the fit of FORMULA_FORMS.md.
3. 1/D coefficient of γ: −0.7581130419 derived, −0.7585419196 fitted.
4. Δ at D = ∞: 1.643893745125357514 certified, 1.6438931360 and 1.6438975180 in two fits.
5. G7: the half without an echo (−0.50 to −0.01) has no table in the repository.
6. U1: the three match numbers (5×10⁻⁶, 5×10⁻⁵, 10⁻⁴) are in no note or table.
7. L3: the period curve of `ring_end_waves.py predict` comes from walk files that are not in the repository.

## Not done

- No check for the six labels above.
- No numbering of the solutions was reconciled between no_echo_phase.csv and no_echo_modes.csv. The letter table names
  the clash.

## Proposed findings row

notes/FORMULAS.md lists 49 formulas with one letter table and their relations. solver/newmath/formulas.py passes 43
against stored values, each failing under a 1 % change; 40 evaluate the formula, 3 reread stored predictions, 6 have no
stored table. MODE_TONES.md's text (0.07 to 0.15) and table (0.064 to 0.154) differ. Status: numerical evidence.

## Proposed issue comment

All formulas are now on one page, notes/FORMULAS.md: letters and their clashes, 49 labeled formulas with range,
accuracy, fitted numbers and status, what follows from what, the disagreements, and the failed forms.
`python3 solver/newmath/formulas.py` checks 43 of them in 11 s, 40 by evaluating the formula; `--mutations` shows each
check can fail. Six have no stored table to check against.
