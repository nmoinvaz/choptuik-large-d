# #1326 report: the shift map's reaction at finite D (branch wip/i1326-reaction)

## Verdict
The finite-e identity is written out and *checked symbolically*: with p = Df + κa and g = Da + κf/2, ρ₁ = D²τ + eR₁ and
ρ₂ = −κDτ/(2(1 − e)) + eR₂ (R₁, R₂ of 54 and 62 terms, divisible by e). The eigenproblem on u built from it (ρ₁ with g̃
from ρ₂) gives the solved rates: solution 2 D 18.058 to 2×10⁻⁶, solution 3 D 24.4812 to 9×10⁻⁴, solution 4 D 30.5369 to
3×10⁻⁴ at M ≥ 25 (*numerical evidence*). Solution 2's first pair equals the solved one at D 20.47, 23.80, 28.51 and its
sq crosses 0 at D 19.22–19.23 (solved 19.23). The O(e) slope is −0.4732 against −0.472663 (parabola fit). The echo means
alone (H = 0) do not make the pair meet; H ≥ 8 equals the full result; the `lop` term does most of the work (sq 0.47
with it off at D 20.47, against 0.024). Assumed, not proved: the map is onto the modes at finite e.

## Commits (wip/i1326-reaction, tip a8f0f66f0, then the report commit)
903af599c, 8b4c13cce, 0e616849b, 1cec82395, 36e66d97b, 768e500a8, 8104a61ed, fd6c68777, a8f0f66f0.

## Commands (exit; decisive line)
| command | exit | line |
|---|---|---|
| mode_reaction_check.py | 0 | PASS (54 and 62 terms) |
| mode_reaction_check.py --mutate=sign | 1 | |
| mode_reaction.py check | 0 | momentum residual 6.61e-08; e = 0 root difference 1.3e-06 |
| check --mutate=mom, sign, nog | 1 each | (earlier run, check_exits.txt) |
| check --rates | 0 | s2 steady 1.562033 vs 1.562252 |
| check --rates --mutate=noeps | 1 | |
| slope --mutate=sign, D 1468.42 | 0 (a control that fires: −29800 against a₁ −0.4727) | |
| pair --mutate=avgc --harms=2 | 0 (start destroyed: −24.94 + 7.32i) | |
| wrap_prose.py --since origin/main, proof_status_lint.py, check_links.py, make_doc_index.py check, check_csv_makers.py, check_la_sites.py | 0 each | |
`--mutate=gauge` of mode_reaction.py exits 0 (the a₀ gauge changes nothing), so it was removed there; the sympy `gauge`
control stays.

## Correction of the solution 4 target
The target 1.3895 was my `solved_rows` taking the first row of D in `chain_finite_pairs.csv`, block A (J 100, known
modes off by 1.0e-2), not the solved value. It now takes the block with the smallest `known_modes_off_by` (J110M33,
1.394818130). Checked by script (`targets_check.py`) against `chain_finite_modes_new.csv` and `mode_finite_dd.csv` (dd
1.394719 for s4, 1.445563 for s3): differences 0, 8e-8 (s2), 2.9e-6 (s3), 9.9e-5 (s4). M 21, 25, 29 (dh170): 1.397844,
1.394568, 1.394520, with the rows rebuilt against 1.394818 (diff 3.0e-3, 2.5e-4, 3.0e-4). The M 13 and 17 roots predate
the fix and were not rerun at the new start (the reruns were too slow for the cap and were stopped); only their diff
column was recomputed.

## Not done
- Pairs of solutions 3 and 4 (crossings at D 25.70 and 32.26), harmonic cuts and term switches for them; slopes of
  solutions 3 and 4; solution 4's pair and L1, L2.
- R₁, R₂ switched off term by term (only the five named terms).
- The H = 0 averaged problem has no continued root at x = 1; a meeting is not excluded.
- The map's surjectivity at finite e.

## Anything wrong in the notes
- `proof/A_all_modes_shift.md` had the Checks section at 5 and the new section after it; I renumbered the new one 5 and
  Checks 6 (edit of a file the task names).
- The forecast that H ≥ 2 merges the pair was wrong (H 2–4: sq 0.13–0.19).
- My first forecast "dw-off rates within 3e-3 of the table" missed two of four (J 60, M 13 truncation).
- `mode_reaction.py check` was run without the thread caps and used all cores for about a minute.
- t5's ablation table and the dh170 runs were taken as received; I did not read the macmini files.

## Proposed findings row
solution 4 D 30.5369: a reaction-eigenproblem steady rate at J 110 reaches 1.394520 (M 29) against the solved 1.394818;
the first pair of solution 2 reaches sq 0 at D 19.22–19.23 and needs lop and harmonics ≥ 8. *numerical evidence*,
notes/MODE_REACTION.md, wip/i1326-reaction.

## Proposed issue comment
The identity ρ₁ = D²τ + eR₁, ρ₂ = −κDτ/(2(1 − e)) + eR₂ is checked symbolically. The eigenproblem on u with the reaction
reproduces the solved steady rates and solution 2's first pair (crossing D 19.22–19.23); the averaged background does
not. Details: notes/MODE_REACTION.md at wip/i1326-reaction.
