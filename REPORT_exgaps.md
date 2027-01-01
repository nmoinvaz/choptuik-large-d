# REPORT exgaps (#1326): closing the gaps of the existence proof of solution 2 at D = 4

Branch wip/i1326-exgaps, note notes/SECOND_EXISTENCE_PROOF_STEPS.md, raw folder I1326-exgaps-dh370 (raw2 main 2ce3b22b).

## Verdict

The existence proof is still not closed. Every gap now has a written argument or a stated reason it is open, and two
findings are new: step 7's code drops a term of its composition bound (it fails as coded), and the change-of-T part of K2
cuts the closing test's margin to x1.66 at 140 groups (x9.1 at 280).

| item | result |
|---|---|
| 1 step 1 backward (and step 2) | *proved* by hand, identities *checked symbolically*; *conditional* on H1 (c1 = 1 + s c_hat > 0 on [0,1]), a small computer item not yet done. Center-series pivots read off four stages, not proved for all j |
| 2 steps 6, 7, 8 | step 6 *conditional* (argument complete, run not rigorous: float64, L on E_eta*, loose majorant); step 7 **fails as coded**, recursion with Delta proved and checked on planted data; step 8 *proved* given Z1, S, eps, K2, which are *numerical evidence* |
| 3 Lemma 3 and B-bar = DN | Lemma 3 *proved* (Picard limit, monotone gauge, no semigroup); B-bar = DN *checked symbolically*, 7 mutations fail; the gauge composition identity *checked symbolically* |
| 4 T-part of K2 | formula *proved*; constants *numerical evidence*; no rigorous number (L on E_eta_m, b, x_tt not enclosed) |
| 5 directed rounding | margin 3.84e-11 against 1e-9 for B-bar *proved*; `Shells.bound` of cone_defect.py (float64, gamma 2e-13) **not proved** |

## Commits

`git log origin/main..wip/i1326-exgaps`: bound rounding of cone_tail (1e08d9543), library checks (1e72e1807), T-part of K2
(5576de30d), step 1 (16caef81c), composition bound planted (f63971547), the note (bba2f4e57), raw-folder citations,
table-row fix (ac15ad8fd), and this report as the last commit.

## Commands (exit codes)

| program | plain | mutations (all exit 1) |
|---|---|---|
| exgaps_step1.py | 0 | mass, flow, dict, ric, e5, e4 |
| exgaps_bbar.py | 0 | sign, drop, skap, table, bar, ref, cd |
| exgaps_round.py | 0 | up, cumsum, exact32, const, lowprec |
| exgaps_tpart.py | 0 (93 s) | sign, nox, dist, bern |
| exgaps_compose.py | 0 | first, swap, drift, gauge |

Lints from the repo root: wrap_prose.py --since origin/main, proof_status_lint.py, check_links.py, make_doc_index.py
check, check_csv_makers.py, solver/proof/check_la_sites.py: all exit 0.

## Not done

- The step-7 recursion was not run on real data: the certified profile .npz and orbit .npz are not on dh370.
- No rigorous L on E_eta_m, no enclosure of b or x_tt (T-part), no interval version of `Shells.bound`.
- H1 of step 1 is not printed by any program.
- Step 1's center-series pivot pattern is not proved for all j.

## Wrong things found

- cone_linear.py uses |P(n,a+1)| where |V(n,a+1)| is needed, dropping Delta (step 7).
- data/exist2_closing.csv holds solution 1 rows (D 4, 35 groups, n 80), not solution 2.
- cone_ball omits the residual forcing term (at most 1e-26).
- cone_ball measures L on E_eta*, not E_eta_m.

## Proposed findings row (at most 400 characters)

exgaps: the existence proof of solution 2 stays open. Step 1 backward *proved* (H1 is a small computer item); Lemma 3 and B-bar = DN *proved* / *checked symbolically*; step 7 fails as coded (Delta dropped from the composition bound); K2's T-part leaves x1.66 margin at 140 groups (*numerical evidence*); rounding margin of cone_tail *proved*, `Shells.bound` not.

## Proposed issue comment

Closing-the-gaps note is on wip/i1326-exgaps (notes/SECOND_EXISTENCE_PROOF_STEPS.md). Steps 1, 2 and 5 are proved or checked symbolically; step 7 fails as coded; steps 6 and 8, the T-part of K2 and the rounding of Shells.bound need a rigorous run. Raw: I1326-exgaps-dh370.
