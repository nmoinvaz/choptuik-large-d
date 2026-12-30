# #1326: what solution 1 merges with at D = −16.3, and does its series in 1/(D − 2) converge

Written 2026-12-30 13:55 UTC. Branch `wip/i1326-branch2`, note `notes/SECOND_BRANCH.md`, raw folder
`I1326-branch2-dh610` (raw2 commit 1fd96196).

## Verdict

1. Solution 1 merges with its own second branch (the other sign of √(e − e_s)) at a square-root fold of the finite-e
   solver at e = −0.0546625 (D = −16.294, ω = 11.2066), and not with solutions 2 to 4: branch 2 rises to ω = 27.06 at e
   = −0.0456 and meets none of them where it is resolved (to ω ≈ 17.5 at 10⁻⁴, ≈ 20 at 10⁻³). Beyond that J is not
   converged, so whether it ends, runs to infinite ω or meets another solution is not decided.
2. The resonances at e_k = −1/(2k + 1) are real but are in the field, not in ω: E_k has a simple pole at k = 10, 11, 12,
   15, 20 (h_k does not vanish), while a pole of ω is below 7×10⁻¹¹ at k = 10 by the scans and 3.3×10⁻¹⁵ by the series
   fits.
3. The series shows no divergence through order 72 (*numerical evidence*), and a pole of the fitted bounds would outgrow
   the coefficients at orders 85 to 400, so convergence beyond order about 80 is a *conjecture*, and the series is
   asymptotic if any r_k is not zero.

## Commits (branch wip/i1326-branch2)

| commit | title |
|---|---|
| 2ed0c296c | inner_conv: add second_branch.py, series and continuation driver |
| a327c4180 | inner_conv: add pole scan and planted pole to second_branch.py |
| 3ab9a81d1 | inner_conv: add the series-side pole fit to second_branch.py |
| 2ce8b19d3 | inner_conv: add step-1 table, branch 2 march and controls to second_branch.py |
| 05a5133de | inner_conv: add tables and the nt column to second_branch.py |
| 018959a40 | inner_conv: add the second-branch tables and picture |
| ce94fc042 | inner_conv: measure the field's pole at e_k and the series' onset bound |
| 5c3d3489d | notes: add SECOND_BRANCH, the resonances at e_k and branch 2 |

## Commands, exit codes and the decisive line

| command | exit | decisive line |
|---|---|---|
| `check_pole tr13_30.npz --M=13 --J=30 --a=0.1 --k=12` | 0 | planted 1.0e-09, recovered +1.000e-09 |
| `… --mutate=blind` | 1 | recovered +0.000e+00 |
| `check_series ser_M25_J120.json --lo=30 --hi=70 --p=8` | 0 | planted 1.0e-13 at k 10, recovered +1.0000e-13 |
| `… --mutate=blind` | 1 | recovered +0.0000e+00 |
| `check_step1 ser17.npz --M=13 --J=30 --nt=30 --es=-0.0449,-0.02,-0.01,0.02` | 0 | 0 of 4 points outside their bars |
| `… --mutate=kinetic` | 1 | 4 of 4 points outside their bars |
| `controls tr13_30.npz` | 0 | off branch 1 by 3.6e-15; start A + 3B reported converged False |
| `… --mutate=flip` | 1 | did not return to branch 1 |
| `… --mutate=accept` | 1 | counted converged with a large residual |
| `check_resonance resonance.csv` | 0 | 5 of 5 values of k pass (E_k × distance constant, ω slope constant) |
| `… --mutate=smooth` | 1 | 5 of 5 values of k fail |
| `plot_second_branch.py --check` | 0 | 169 rows, the same picture |
| `… --mutate=drop` | 1 | 168 rows, another picture |
| `wrap_prose.py --since origin/main` | 0 | 0 of 407 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3447 links checked, 0 broken |
| `make_doc_index.py write`, then `check` | 0, 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |
| `check_csv_makers.py` | 0 | 1103 tracked CSVs: 1001 named by a script |
| `check_numbers.py --selftest` | 0 | 0 items differ from the natural run |

All of the checks were rerun once from `checks/run.sh` in the raw folder.

## What changed in my own reading on the way

The hand derivation I started with said the u^k row at e_k reads 0·E_k = h_k and that E_k becomes the free unknown, so
the resonance is a removable constraint. The resonance probe shows otherwise: h_k does not vanish (1.60, 3.50, 9.70,
106, 1802 at k = 10, 11, 12, 15, 20), and E_k has a pole at e_k with residue 0.080, 0.159, 0.404, 3.52, 45.0. The
forecast for ω (no pole) held, the mechanism did not. The note says so.

## What is not done

- k = 9 is not scanned (the fold is 0.002 away). The scans at (13, 60) and (17, 80) stalled.
- The resonance table is at (M 13, J 30) only.
- Step 1 does not converge at e ≥ 0.04 (D ≤ 27) at any truncation tried. That is outside the task's range.
- Branch 2 is traced at (13, 30) only and is not converged in J beyond ω ≈ 20. No J ladder reaches past ω = 27.
- The Padé second sheet disagrees among its five fractions for e above −0.036, so it says nothing on ω → ∞.
- Series orders above about 75 (M 25, J 120) are truncation limited. The onset orders (85 to 400) are therefore not
  testable here.
- DERIVED_PERIOD.md is not edited.

## Anything wrong in the notes

For DERIVED_PERIOD.md (§7 of `notes/SECOND_BRANCH.md`):

- The look at order 61, ω of the second branch growing without limit as e → 0 from below, is a Padé artifact, not a
  result.
- n_s: fits −18.2934 to −18.2936, the solver's fold row −18.2941 (steps of 0.003), against the note's −18.2932.
- Orders above about 75 of the 91-order run should not be quoted.
- The resonance is a pole of the field, not a removable constraint, and the series' convergence is not proved.

## Proposed findings row (≤ 400 chars)

Kind finding, 322 characters:

> numerical evidence: solution 1's E_k (u^k coefficient) has a simple pole at each e_k = -1/(2k+1) tried (k 10-20) while
> omega shows none (|r_10| < 3.3e-15 by series, < 7e-11 by scans); series shows no divergence to order 72, a pole of the
> bound would outgrow w_j at order 85-400; branch 2 resolved only to omega ~20 (#1326)

## Proposed issue comment

Solution 1 at D = −16.3 is a square-root fold: it joins its own second branch (other sign of √(e − e_s)), fold at e =
−0.0546625 (D = −16.294, ω = 11.2066) in the finite-e solver, n_s = −18.2934 to −18.2936 in the series. Branch 2 rises
to ω = 27.06 at e = −0.0456 and is converged in J only to ω ≈ 17.5 to 20, so whether it ends, runs to infinite ω or
meets solutions 2 to 4 is open.

The divisor 1 + 2e₁(1 + k) vanishes at e_k = −1/(2k + 1), and E_k has a simple pole there (k = 10 to 20, residue 0.08 to
45) with h_k ≠ 0. ω has no pole above 7×10⁻¹¹ (scans) or 3.3×10⁻¹⁵ (series, k = 10), and the series shows no divergence
through order 72. A pole of the fitted bounds would outgrow the coefficients at orders 85 to 400, beyond what the series
run resolves, so convergence there is a conjecture. Note: `notes/SECOND_BRANCH.md`, branch `wip/i1326-branch2`.
