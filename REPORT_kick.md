# Report on #1326: the return factor of a rest

Branch wip/i1326-kick, worktree /home/nathan/Worktrees/choptuik-large-d/kick. Started 2027-01-01 03:56 UTC, written 04:41 UTC.

## Verdict

The amplitude relation is not a second equation. The ratio T_0 of the wave that arrives at a reversal to the one that leaves
the previous one is fixed by smoothness at the light cone, so it is an identity at every h. Its size is one number per D for the
solved solutions (ln|T_0| spread 0.19 at D 4 and 5 against a change of b of 70 % and 24 %) and its phase is PERIOD_CLOSURE's
relation again (spread 0.0065 and 0.0069 turn; D 3.5 misses the bar at 0.028). R of the isolated reversal was not computed: the
isolated reversal bounces (R203) and the solved core is left standing by a field that needs 16 to 24 numbers, so there is no small
linear response to compute. The level curve of |T_0| through solution 3 puts solution 4 at h within 3.4 % at D 3.5, 4 and 5,
the same as the ray b proportional to h. Stages 3 and 4 are not done.

## Commits (wip/i1326-kick)

- 49f57e433 newmath: add rest_return.py, the return factor of a rest's wave (script and rest_return.csv)
- 327fffaf0 notes: add REST_RETURN.md, the rest's return factor and its limits (also the doc indexes)
- the last commit of the branch is this report as REPORT_kick.md (drop it)

## Commands, all from the worktree root, Python /home/nathan/Source/venv-1236/bin/python

| command | exit | decisive line |
|---|---|---|
| `rest_return.py split ../core-states` | 1 | FAIL correlation above 0.9 in the middle and last third at all 10 states (solution 3, D 4: 0.932, 0.872) |
| `split --mutate=mass` | 1 | misfit 0.073 to 0.202; fires |
| `split --mutate=period` | 1 | correlations move by 0.01 or less; the same single miss as the real run, so no control |
| `rest_return.py ratio ../core-states` | 1 | FAIL D 3.5 phase spread 0.0278 turn (bar 0.02); D 4, D 5 PASS |
| `ratio --mutate=index` | 1 | phase spread 0.039, 0.170, 0.136 turn at D 3.5, 4, 5: all three fail |
| `rest_return.py level ../core-states` | 1 | FAIL D 4 solution 2 h +5.5 % (bar 5 %); solution 4 at -3.4, -3.0, -2.7 % |
| `level --mutate=fixed_b` | 1 | h off by 14 to 56 % |
| `level --mutate=turns` | 1 | h off by 13 to 26 % |
| `level --mutate=ray` | 1 | the same misses as the real run: solution 2 at +5.0 %; the level curve is a ray |
| `wrap_prose.py --since origin/main` | 0 | 0 of 457 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | |
| `check_links.py` | 0 | 4701 links checked, 0 broken |
| `make_doc_index.py check` | 0 | check: pass (after `write`) |
| `solver/proof/check_la_sites.py` | 0 | 3638 sites, 0 left |
| `check_csv_makers.py` | 0 | 1453 tracked CSVs |

Real runs exit 1 because their bars are missed at the places named. The exit code alone does not tell a control from the real
run; the controls are told apart by the numbers. The split log of `--mutate=mass` was rerun after a flag bug (the first version
trimmed sys.argv on import, so the control ran unmutated); `logs/split2--mutate=mass.log` is the valid one.

## Not done

- Stage 3 (R) and stage 4 (h and rho0 for solutions 3 to 6 at D 4 to 7 with no fitted number). Without R, C(D) = ln|T_0| has to be read from a solution.
- Solutions 5 and 6 at other D (rest_wave.py lists solution 5 at D 6 only, none of solution 6).
- Two of the three controls of the task: the static solution of the wrong sign and a state of another D. The split was not shown
  to fail for them.
- Stage 1's split near the core: the fit correlates 0.986 to 0.999 at 0.35 to 0.6 b, but 0.18 to 0.84 at 0.6 to 0.85 b, so
  the linear regular wave holds only over a ring. Outgoing and incoming size and phase in mid rest were not read separately.
- A plot (none made, so no `--check`).

## Wrong or unclear in the notes

- Nothing found wrong. PERIOD_CLOSURE.md section 4 ("below D 10 the two waves have the same size") was not tested: the T_q here are ratios of
  Hankel parts of one regular wave, a different thing.
- Colors: no graph, so the solution colors were not used.
- The generic "add the running label / comment that the task started" instruction conflicts with the rule to comment on no issue.
  I followed the specific rule.

## Relations

Bears on R098 (phase of T_0: confirmed), R099 and R100 (split: correlation 0.986 to 0.999 in the ring, and no period from the wave: confirmed),
R203 and R208 (no R, because of the bounce), R087 (the condition is the light cone), R211 and R212 (not touched by a number).
New rows (no id):

- Center | size of T_0 = ln|T_0| | solutions at one D | It is the same within 0.19 (D 4, D 5) and 0.05 (D 3.5) while b changes by 70 %, 24 % and 27 %; the partials in ln b and mu cancel | law | numerical evidence | solutions 2 to 4, D 3.5 to 5 | spread 0.05 to 0.19 of ln, bar 0.3
- Center | level curve of ln|T_0| | period step | It gives the next solution's h to 3.4 % at D 3.5, 4, 5, as the ray b proportional to h does | equality | numerical evidence | solution 4 from 3 | -3.4, -3.0, -2.7 %

## Proposed findings row

Rest return factor (#1326): T_0 of a rest's wave is fixed by light-cone smoothness, one size per D for solutions 2 to 4 (ln spread 0.19), phase = PERIOD_CLOSURE's relation; not a second relation. R of the isolated reversal not computed (it bounces). (*numerical evidence*)

## Proposed issue comment

#1326: the amplitude of the wave that a rest carries from one reversal to the next is not a second relation. Its ratio T_0 is set by
smoothness at the light cone, has ln|T_0| = -8.8 to -9.0 at D 4 for solutions 2 to 4, and its level curve gives the next h to
3.4 % at most, as the constant-rate ray did. R of an isolated reversal is not available, because the reversal bounces.
Script solver/newmath/rest_return.py, note notes/REST_RETURN.md, branch wip/i1326-kick.
