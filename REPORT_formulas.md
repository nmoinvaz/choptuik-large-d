# notes/FORMULAS.md and its checker (#1326)

**Verdict.** The page has 50 labeled formulas. The checker passes 44 labels (255 comparisons, 6 s) and each label's 1 %
mutation fails. 41 of the 44 evaluate their formula: C4, G2 and G4 reread stored predictions, because the states they
need are in the raw-data repository. The other 6 labels have no stored table.

Branch `wip/i1326-formulas`, rebased onto `origin/main` at 0139317c5. Nothing was derived or fitted. No README.md in
the root and no paper was changed.

## Second round

| asked | done |
|---|---|
| rebase; merged sources for G3, G7, L6 | linked, F1350 and F1349; the checker reads the tree's files |
| N5 | entry and check, the worst mode of each index 2 to 10; the mutation fails |
| relations | N1 to N5, G3 to N5, N5 to G1 (count only) |
| G7 without an echo | table linked, checked at numbers 1 to 10 |
| MODE_TONES.md verdict | one sentence, now 0.064 to 0.154 |
| "I want" table | 12 rows before the letters; it replaces the table of groups |

Commits of this round: 110dcafac, 2587e535f. The earlier commits have new hashes after the rebase.

## Commands

From the worktree root, with `/Users/nathan/Source/venv-1326k/bin/python`, one thread.

| command | exit | decisive line |
|---|---|---|
| `solver/newmath/formulas.py` | 0 | 44 labels, 255 comparisons, 0 labels miss |
| `solver/newmath/formulas.py --mutations` | 0 | 44 mutations, 0 not caught |
| `solver/newmath/formulas.py --mutate=LABEL`, one process for each of the 44 | 1 each | FAIL on that label, no errors |
| `wrap_prose.py --since origin/main` | 0 | 0 of 431 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3867 links checked, 0 broken; 0 split table rows |
| `make_doc_index.py write`, then `check` | 0 | check: pass |
| `check_csv_makers.py` | 0 | 1284 tracked CSVs, 157 registry rows |
| `hp/dd_parts.py check` | 0 | PASS |
| `check_la_sites.py` (in `solver/proof`) | 0 | 0 left, 0 stale exemptions |

80-bit `np.longdouble` is not needed.

## What differs from the request or the notes

1. N5's "largest miss 0.036" is in the real part. The formula gives no imaginary part, so at index 10, with the pair
   6.6118 ± 0.0334i, the complex distance is 0.039. The page says both. F1347 says "within 0.036".
2. G7 without an echo: count − r²/2 is −0.50 to −0.01 at numbers 1 to 9, and keeps rising: +0.005 at number 10. The
   page says so.
3. L6: the page's status is "formal", F1349's is "numerical evidence". The page names both.
4. 1/D coefficient of Δ: 10.37528 derived, 10.374963996 in the fit of FORMULA_FORMS.md.
5. 1/D coefficient of γ: −0.7581130419 derived, −0.7585419196 fitted.
6. Δ at D = ∞: 1.643893745125357514 certified, 1.6438931360 and 1.6438975180 in two fits.
7. U1: the three match numbers (5×10⁻⁶, 5×10⁻⁵, 10⁻⁴) are in no note or table. It is still not merged.
8. L3: the period curve of `ring_end_waves.py predict` comes from walk files that are not in the repository.
9. The family paper says the averaged tones are within 0.15; mode_tones_table.csv's largest is 0.154. Not changed.

## What the checker does not show

- **Not evaluated:** C4, G2 and G4 compare stored numbers with each other. Their mutation moves a stored number, so it
  shows that the comparison can fail, not that a coefficient is right.
- **No stored table:** U1, S3, X3, X4, X5, X6.
- **Bars.** Where the page's source states no accuracy, the bar is the stored digits or the last term kept. The output
  says so on each line.
- **Same data.** P3 and C3 are checked at fitted points only. Several checks compare with a note's stored column, so
  they show that the formula as printed reproduces it, not that it is right: L2, L3, N3, L6, G3, N5.

## Not done

- No check for the six labels above.
- No numbering of the solutions was reconciled between no_echo_phase.csv and no_echo_modes.csv. The letter table names
  the clash.

## Proposed findings row

notes/FORMULAS.md lists 50 formulas with one letter table and their relations. solver/newmath/formulas.py passes 44
against stored values, each failing under a 1 % change; 41 evaluate the formula, 3 reread stored predictions, 6 have no
stored table. Status: numerical evidence.

## Proposed issue comment

All formulas are now on one page, notes/FORMULAS.md: a table that says which label to use, the letters and their
clashes, 50 labeled formulas with range, accuracy, fitted numbers and status, what follows from what, the
disagreements, and the failed forms. `python3 solver/newmath/formulas.py` checks 44 of them in a few seconds, 41 by
evaluating the formula; `--mutations` shows each check can fail. Six have no stored table to check against.
