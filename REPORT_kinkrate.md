# REPORT #1326: kink rate at the past light cone (kinkrate, dh370)

## Verdict

A kink $|1-y|^s$ of the field at the past light cone, with s not an integer, has the real rate λ = n/2 − a s (D 4: 1 − a s), with a the
rate at which light rays leave the cone (`Flow.cone`, κ/h). The "1" (n/2) is the r^(−n/2) spreading along the cone and the minus sign is
the rays leaving it (ε^s = y^s e^(−aσ s)). It is derived by hand (double null, and the flow equation) and *checked symbolically*
(sympy); R202 is its s = 1 case and R087 its λ = 0 case. The edge n/(2a) = 1/a at D 4 is 1.629, 2.950, 4.304, 5.698, 7.095, 8.501 for
solutions 1 to 6; the referee's 8.3 for solution 6 used a = 0.12, the stored rate 0.117628 gives 8.50.

*Numerical evidence* (planted kink, solutions 1 and 2, s = 1.2, 1.6, 2.5, 3.5, 384 points in the last domain): the measured
coefficient follows the formula to ln difference 0.019 or less through one half period (0.0017 or less through two for s = 2.5 on
solution 1); the multiplier over h is 1.574 (s 1.2) on solution 1, and 0.398 (s 2.5). The same rate holds on the outer side when the
grid passes the cone. Later rows (solution 2 at 1.5 h and beyond, s = 3.5) are lost to the smooth growing part of δH, which is a limit of
the read-out, not of the formula.

All programs hold analytic functions at the cone (K 50 to 64, 12 to 24 per domain, 80), K far above 1/a, so a non-integer power enters
only as grid error. In growth_flow the complex pairs of solutions 5 and 6 sit at one s_eff = (n/2 − Re)/a per grid: 6.528 and 6.531 (G2),
7.140 and 7.141 (G3), control 0 of 76 across grids. Two held-out grids of growth_low_d (e and a, solution 6): the forecast Re is met
within the bar of 0.03 (weak: 0.03 in Re is 0.25 in s_eff), but s_eff of solutions 5 and 6 differ by 0.033 and 0.081 (e) and 0.070 and
0.096 (a), so the bar of 0.01 is **missed**, and 0.05 too (6 of 21 pairs, control 4 of 148); only 0.1 passes, chosen after the fact.

Class for the paper: the counts 1, 3, 5, 7, 9, 11 of growing modes are counts of discrete modes among perturbations smoother than
s = n/(2a) at the cone (φ in C^s; 1.63 to 8.50 at D 4 for solutions 1 to 6); below that a kink grows at n/2 − a s for every s, so rougher
perturbations have a continuum of growing rates and no count, and the grid-dependent complex rates are that continuum cut at the grid's
least smooth exponent. The grid part of that sentence is a *conjecture*: growth_flow supports it sharply, growth_low_d to about 1.5%.

## Commits (branch `wip/i1326-kinkrate`, base origin/main)

| hash | title |
| :-- | :-- |
| 38db8c10e | newmath: add kink_formula.py, the rate n/2 - a s of a kink at the cone |
| eaa9558e8 | newmath: add kink_evolve.py, a planted kink evolved with the linearized flow |
| 07b82ebe9 | newmath: add grid_rates.py, the complex rates of a grid as one kink exponent |
| a0fceb194 | newmath: add a grid that passes the cone and a summary csv to kink_evolve.py |
| dd5abef11 | newmath: add --ref=exact to kink_evolve.py, c(0) from the planted kink |
| f2b0a5f79 | newmath: add --upto to the kink_evolve.py checks, a horizon in half periods |
| 95ec844be | notes: add KINK_RATE, a kink at the light cone grows at n/2 - a s |
| 4cf90a7f4 | notes: wrap KINK_RATE, list it in SOFTWARE.md |
| bf0752d9a | notes: write bars in KINK_RATE table cells as vert |

Raw: `choptuik-large-d-raw2`, folder `I1326-kinkrate-dh370/`, commits b289af6f and 1a652aa2 (the second holds grid a).

## Commands and exit codes

Run from the worktree `/home/nathan/Worktrees/choptuik-large-d/i1326-kinkrate`, python `venv-1326k`. Full log: `ev/controls.txt` (raw
folder); five entries there with exit 2 are void (a relative script path under `ctl.sh`), marked in the file, and were redone.

| command | exit | decisive line |
| :-- | :-- | :-- |
| `kink_formula.py all` | 0 | every check passes |
| same, `wave --mutate=coef`, `ricci --mutate=factor`, `orders --mutate=sign` / `order`, `flow --mutate=sign` / `drop` / `shift`, `files --mutate=a` / `shift` | 1 each | check fails |
| `grid_rates.py check` | 0 | growth_flow grids matched |
| same, `--mutate=drop` / `sign` / `a` / `grid` | 1 each | |
| `grid_rates.py check --extra=gl/s6_4_G3_e.csv --tol=0.05` | 0 | 6 of 12 matched, control 2 of 76 (tolerance chosen after seeing e) |
| same, `--mutate=drop` / `sign` / `a` / `grid` | 1 each | |
| `grid_rates.py check --extra=gl/s6_4_G3_a.csv --extra=gl/s6_4_G3_e.csv --tol=0.01` | 1 | held-out s_eff bar missed |
| same, `--tol=0.05` | 1 | 6 of 21 pairs matched, control 4 of 148 |
| same, `--tol=0.1` | 0 | 13 of 21, control 10 of 148: not a pass, chosen after the fact |
| `kink_evolve.py fit` | 0 | planted −1.7, recovered −1.69672 to −1.70045 |
| same, `--mut=basis` / `window` / `shift` | 1 each | |
| `kink_evolve.py through_check in/s1_4.txt` | 0 | difference of the right sides 6.08e-14 |
| same, `--mut=offset` | 1 | 2.25e-3 |
| `kink_evolve.py table k_s1_s2.5_o384.csv --ref=exact --bar=0.05` | 0 | passed |
| same, `--mut=plus` / `drop` / `shift` | 1 each | |
| `kink_evolve.py summary summary_o384.csv k_s*_o384.csv thr_... --ref=exact --bar=0.03 --upto=1.0` | 0 | 0 of 40 rows off by more than 0.03 |
| same, `--mut=plus` / `drop` / `shift` | 1 each | 16 of 32 rows off |
| same on the outer-192 files | 1 | 6 rows off (192 points are too few for s ≤ 1.6) |
| `table adv_s1_s2.5_o192.csv --ref=exact --bar=0.05`, `--mut=advect` run | 0 | advect shifts by only 3%: weak at 0.05 |
| same with `--bar=0.01` | 1 | −3.08e-2 at 1 h |
| `table k_s1_s2.5_o384.csv --ref=exact --bar=0.01` | 0 | passed |
| `wrap_prose.py --since origin/main` | 0 | 0 of 475 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 4898 links, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | check: pass |
| `check_la_sites.py` (solver/proof) | 0 | 0 left |
| `check_csv_makers.py` | 0 | 1538 tracked CSVs |

## Forecast scored (raw `forecast.md`)

| forecast | result |
| :-- | :-- |
| item 2: within 1e-3 for s ≥ 1.6, 1e-2 at s = 1.2 | met for s = 2.5 (≤ 2e-3 to 1.5 h); missed at s = 1.6 (1.2e-2 and 1.9e-2 at 1 h) and at s = 3.5 with the fit's own c(0) (1.5%; fixed by `--ref=exact`, the planted c(0)); met at s = 1.2 on solution 1 (≤ 4e-3 to 1.5 h) |
| item 2: same rate when the domain passes the cone | met (outer side ≤ 1.1e-3 at 1 h) |
| item 4: Re of solution 6 on grid e 0.285, 0.255; on grid a 0.263, 0.237, each within 0.03 | met (e 0.2874, 0.2628; a 0.2554, 0.2488 or 0.2245); but s_eff of the two solutions to 0.01: missed (e 0.033, 0.081; a 0.070, 0.096) |

## What is not done

- Grid d of solution 6 crashed (Cholesky `LinAlgError`, potrf info 3510); log `gl/s6_4_G3_d_LinAlgError.log`. No test there.
- The G1 grid of solution 6 was not run: `rates` is not in the repo's `flow_period` source (only in raw `I1326-growthdd/program/`).
- The pair of solution 6 at G2 with s_eff 8.7633 has no partner and no explanation. The pairs of solution 6 on grid e at Re ≈ 0 sit at
  s_eff 8.38 and 8.47, near 1/a = 8.50: noticed, no claim. Three more pairs of solution 6 (e: 7.28; a: 5.85, 6.90, 7.97) have no partner.
- Solution 2's late rows (1.5 h and beyond, s = 3.5) are contaminated by the smooth growing part; the pass horizon is 1 half period (`--upto`).
- s = 1.6 is off by 1.2e-2 (solution 1) and 1.9e-2 (solution 2) at 1 h at 384 points: the last domain is too coarse; not run at more.
- It is not shown that the grid pairs *are* kinks, only that their rate obeys the kink law at an s_eff the grid fixes.
- `kink_evolve.py run` has one mutation (`advect`), weak at bar 0.05. The `alpha` check of `kink_formula.py orders` is partly tautological and
  the ρ-determination check is weak.
- The stored pass/fail of the evolution is against a formula whose κ is integrated from the same background (same program); an evolution
  in a second program (rt) was not made.
- `check_numbers.py --selftest` was not run: README, papers and proof notes are untouched.

## Wrong in the notes

- The referee's edge 8.3 for solution 6 is 8.50 with the stored a = 0.117628.
- `flow_period`'s source has no `rates` command although its outputs are in the notes and `growth_low_d.csv` (only in raw `program/`).
- I did not edit any note.

## Proposed findings row (≤400 chars)

`#1326 (checked symbolically, numerical evidence): a kink |1-y|^s at the past light cone grows at n/2 - a s (R202 is s=1, R087 is lambda=0); edge 1/a = 1.63, 2.95, 4.30, 5.70, 7.09, 8.50 (solutions 1-6, D 4). Planted kinks follow it to 0.02 in ln per half period. Counts 1,3,...,11 hold for s > 1/a. One s_eff per grid in growth_flow, ~1.5% in growth_low_d (conjecture).`

## Proposed issue comment

A kink |1−y|^s at the past light cone has the rate n/2 − a s (D 4: 1 − a s), with a the rate at which rays leave the cone; derived by hand
and checked with sympy, R202 (s = 1) and R087 (λ = 0) are special cases. The edge 1/a is 1.63, 2.95, 4.30, 5.70, 7.09, 8.50 for solutions 1
to 6 (8.50, not 8.3, for 6). Planted kinks on solutions 1 and 2 follow the formula to 0.02 in ln through a half period and to 2e-3 through
two for s = 2.5 on solution 1. The counts hold among perturbations with s > 1/a. The complex pairs of growth_flow sit at one s_eff per
grid for solutions 5 and 6; two held-out growth_low_d grids agree in Re but to 0.03 to 0.10 in s_eff, not 0.01 (the grid statement stays a conjecture). Notes: `notes/KINK_RATE.md`,
branch `wip/i1326-kinkrate`, raw `I1326-kinkrate-dh370`.

## Relations

| id | effect |
| :-- | :-- |
| R202 | sharpens: the error that is not smooth is the s = 1 case of λ = n/2 − a s, and the rate depends on s |
| R087 | sharpens: N = (D − 2)Δ/(4w) = n/(2a) is the exponent at which the kink rate is 0 |
| R199 | consistent: same flow of one function along the rays |
| R215 | sharpens: a solver that damps the non-smooth direction loses a continuum of rates, not one direction |
| new | a kink |1−y|^s at the cone has the real rate n/2 − a s; *checked symbolically*, *numerical evidence* (planted kinks on solutions 1, 2); source notes/KINK_RATE.md |
| new | the counts 1, 3, 5, 7, 9, 11 hold among perturbations smoother than s = n/(2a), and below that there is a growing continuum; *conditional* on the kink law; source notes/KINK_RATE.md |
| new | the grid-dependent complex rates of solutions 5 and 6 share one s_eff per grid in growth_flow; two held-out growth_low_d grids match only to 0.03 to 0.10; *conjecture* |
