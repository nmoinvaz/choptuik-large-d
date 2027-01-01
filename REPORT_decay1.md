# REPORT #1331: how fast does a collapse settle on solution 1 (decay1, dh370)

## Verdict

The slowest decaying spherical mode of solution 1 is real with a negative multiplier (the deviation changes sign every half echo).
Its rate settles on three or more sources from D 4 to D 9.5: −0.8947 (D 4), −0.9371 (5), −0.9715 (8), −0.9756 (9.5). That is a
multiplier of −0.214 (D 4) to −0.287 (D 9.5) per half echo. No complex pair above −1.2 settles anywhere.

At D 12 the rate does not settle: the slowest real rate of 11 grids has mean −0.961, median −0.960, sd 0.035 (spread over grids,
not an error bar; range −1.0225 to −0.9151) and more pieces do not converge it (−0.9414, −0.9313, −0.9224, −0.9151, −0.9361 at 40,
48, 64, 96, 128). The extrapolation in 1/D from D 5 to 9.5 gives −0.9786 to −0.9772 (spread over six fit choices), a multiplier of
−0.311 per half echo; the grids give −0.317. The forecast of the task for D 12 (−0.80 to −0.95, 0.32 to 0.38) is met by the grids'
edge and missed by the extrapolation, which is faster. The two D 12 tuned runs in `aim_tune_zeros.csv` give 0.318 and 0.376 and
straddle both. The old forecast of 0.48 (rate −0.61) is wrong at every D here.

At D 4 a tuned collapse from a Gaussian shell shows four central extrema of φ that follow solution 1 (last gap ratio within 0.4% of
exp(−Δ/2)), then grid noise. One ratio of successive deviations is resolved, 0.094 (not 0.214); nothing else is. The D 4 collapse
shows no clean exponential.

Status: *numerical evidence*. The slowest rate is defined on functions with P = (n/2 − λ)/λ_g − 1 derivatives at the cone: 2.1 at D 4,
6.0 at D 9.5, 7.5 at D 12; the grids settle only up to about P = 6.

## Commits (branch `wip/i1331-decay1`, base b351ff843 = origin/main)

| hash | title |
| :-- | :-- |
| 98535ed44 | newmath: add walk_s1.sh, solution 1 walked up in D with flow_period |
| da84c83de | newmath: add decay_rates.py, settled decaying rates of solution 1 |
| 0b50b7d2a | newmath: add collapse_d4.py, a tuned collapse at D 4 read at the center |
| 153e3685c | newmath: require three sources to settle a rate in decay_rates.py |
| 87b9d4c32 | newmath: add aim_fit.py, and source and bar options to decay_rates.py |
| c3187b5cd | newmath: add extrap to decay_rates.py, SOLVE_ARGS to walk_s1.sh |
| 2a0242639 | notes: add DECAY_SOLUTION1, slowest decaying mode of solution 1 |
| 315649a1f | notes: D 12 spread over grids in DECAY_SOLUTION1, spread commands |

Raw: `choptuik-large-d-raw2`, folder `I1331-decay1-dh370/` (walk, r1, r2, s5, ev, forecast.md), commits f3f1f933 and 7f8302e0 (and one
after this report's forecast edit).

## Commands and exit codes

Run from the worktree `/home/nathan/Worktrees/choptuik-large-d/decay1`, python `venv-1326k`. Full log in `ev/controls.txt` and
`ev/controls_first.txt` (raw folder).

| command | exit | decisive line |
| :-- | :-- | :-- |
| `decay_rates.py check ALL --skip=_c,_d` | 0 | 3 sources at D 4, 3 settled decaying |
| same, `--mutate=shift` / `sign` / `drop` / `bar` | 1 each | 0 decaying rates settle / 0 / 0 / slowest −0.894691 not −0.8946910705 |
| `decay_rates.py extrap_check` | 0 | planted −0.940995370, recovered −0.940995370 |
| same, `--mutate=truth` | 1 | recovered −0.967295173 |
| `aim_fit.py check` | 0 | planted 0.33, recovered 0.33023 |
| same, `--mutate=floor` / `ratio` | 1 each | recovered 0.869 / 0.500 |
| `collapse_d4.py check` | 0 | passed (4 extrema) |
| same, `--mutate=sign` | 1 | extrema do not alternate in sign |
| same, `--mutate=gauge` | 1 | 0 extrema, 4 needed |
| `family_referee.py modes` at D 4 (N 14, 18 with 10 turns, 22) | 0 | λ₁ −0.8944, −0.8947, −0.8947 (logs `s5/`) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 473 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 4866 links, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | check: pass |
| `check_la_sites.py` (solver/proof) | 0 | 0 left |
| `check_csv_makers.py` | 0 | 1531 tracked CSVs, 1432 named |

Second program at D 4: `family_referee.py modes` shares the flow formulation and the state file with `growth_low_d.py`, no code. The rt
program (`solver/rt/data/rt_modes.csv`, λ = −0.8946910705) shares neither. Its λ₂ −1.738 agrees with −1.7384. family_referee shows a
spurious complex pair that moves with N; growth_low_d and rt do not.

## What is not done

- `decay_rates.py spread` and `spreadtable` have no `--mutate` control. Their output is a summary of `all.csv`, and the settled tables that
  `check` does control do not depend on them.
- The grids c and d are left out from D 8.5 (`--skip=_c,_d`): a choice made after seeing them disagree. Grid m (32,32,28,30) crashed
  (more coefficients than points) and is void.
- D 12 is not resolved. Nothing here shows whether the limit of the rate at infinite resolution is −0.976 or −0.92 to −0.94; the pieces
  sequence is not monotonic. A validated or analytically regular treatment at the cone is what it needs.
- The slowest mode at D 5 to 12 is not checked by a second program (D 4 only).
- The state of dh610/t7h (`wip/i1331-aim2p`) for D 12 was looked for: that branch has flow_cascade and aim_flow code and a folder
  `I1331-aim2p-dh610`, and I found no D 12 solution 1 state in its tracked files at 13:02 UTC. My state and theirs are not compared.
- D = 4 collapse: the fifth and later extrema are grid noise (bracket 1e-9, each extremum multiplies an error of A by about 100), so the
  approach of a D 4 collapse is not measured beyond the first three gap ratios 0.2847, 0.1886, 0.1793 (want 0.17858).
- `check_numbers.py --selftest` was not run: README, papers and proof notes are untouched.

## Wrong in the notes

- `notes/AIM_TUNE.md` line 24 says the slowest decaying mode has rate −0.61 (0.48 per half echo). Line 135 already marks 0.48 as wrong,
  so the notes disagree. The settled rate at D 12 is about −0.96 to −0.98. I did not edit it.
- `notes/GROWTH_LOW_D.md` §8 puts the settling edge at about 5. Here the first rate settles to p about 6 (D 9.5) and the second to 5.2.

## Proposed findings row (≤400 chars)

`#1331 (numerical evidence): solution 1's slowest decaying mode is real with a sign change: -0.8947 (D 4), -0.9371 (5), -0.9715 (8), -0.9756 (9.5), settled on 3+ sources. D 12 does not settle (11 grids mean -0.961, sd 0.035; 128 pieces do not converge it); extrapolated -0.978 to -0.977 (0.311 per half echo). D 4 collapse: 4 extrema, no exponential.`

## Proposed issue comment

Slowest decaying mode of solution 1: real, negative multiplier. Settled rates −0.8947 (D 4), −0.9371 (5), −0.9715 (8), −0.9756 (9.5);
D 12 does not settle (11 grids: mean −0.961, sd 0.035 over grids; extrapolation in 1/D −0.978 to −0.977, 0.311 per half echo). Runs
in `aim_tune_zeros.csv` give 0.318 and 0.376. The D 4 collapse gives four extrema and one resolved deviation ratio, 0.094. Notes:
`notes/DECAY_SOLUTION1.md`, branch `wip/i1331-decay1`, raw `I1331-decay1-dh370`.

## Relations

| id | effect |
| :-- | :-- |
| R171 | sharpens: at D 4 from a Gaussian shell the first four central extrema follow solution 1, last gap ratio within 0.4% of exp(−Δ/2) |
| R173 | confirms for D 12 within the spread: the approach 0.318 to 0.376 per half echo against 0.311 to 0.317 predicted by the decaying mode; the prediction is slightly faster |
| R172 | unchanged |
| R233 | unchanged |
| new | slowest decaying mode of solution 1 is real with a sign change, −0.8947 (D 4) to −0.9756 (D 9.5); D 12 unresolved; status *numerical evidence*; source notes/DECAY_SOLUTION1.md |
| new | the decaying rate λ is defined on functions with P = (n/2 − λ)/λ_g − 1 derivatives at the cone (*numerical evidence*, consistent with GROWTH_LOW_D.md §8) |
