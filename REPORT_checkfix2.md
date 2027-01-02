# Follow-on: the two stale pictures, the middle third of old rows (2027-01-02 UTC)

## Verdict

Both failing checks are repaired, and both were stale pictures, not worse data. Of the next 268 old rows, none newly
fails: two print another count and still pass.

| check | before | after | commit |
|---|---|---|---|
| `python3 hp/plot_spacing.py check` | FAIL 9.6e-02 at solution 6, D 5 | pass, largest miss 6.3e-03 (bound 1e-2) | `a37ae6752` |
| `python3 plot_large_d_period.py --check` (solver/inner_conv) | FAIL, 466 dots, another picture | pass, 466 dots | `c8832144e` |

Controls: `plot_spacing.py check --mutate` exit 1 (1.5e-01 at solution 4, D 3.9); `plot_large_d_period.py --mutate=drop`
exit 1.

## 1. The spacing picture

- **Cause.** `48a114a74` added five points of solution 6 between D 4 and 7. The script's cubic between them was off by
  up to 4.2e-02 (D 4.15). The flow walk in `solver/newmath/flow_period_walk6.csv` has 55 points there. The script now
  reads it. The walk agrees with the fine-grid values at D 4, 4.5, 5, 6, 7 to 1.6e-06 or better.
- **The stored picture was older than the data.** Three lines now start lower. Where old and new overlap they move by at
  most 0.003.

| line | started at D | starts at D |
|---|---|---|
| 3 to 4 | 5.06 | 3.17 |
| 4 to 5 | 6.26 | 4.02 |
| 5 to 6 | 7.42 | 4.02 |

- The walk itself moves the line "5 to 6" by up to +0.041 (D 4.20). In the printed table only D 5.5, "5 to 6", changes:
  2.2261 to 2.2633.

## 2. The large-D period picture

- **The data got better.** `large_d_period.py test` on today's points passes: every point is inside its bar except the
  two rows already open (solution 3 at D 46 and 47).
- **Points that moved**, old picture to new:

| panel | dots | gone | new | changed |
|---|---|---|---|---|
| periods | 240 to 239 | 5 at D 6, 6 at D 7.4 | 6 at D 7 | 5 at D 6.125 by 1.6e-06, 5 at D 6.7947 by 3.3e-07 (relative) |
| differences | 229 to 227 | 5 at D 6, 6 at D 7.4 | none | 5 at D 6.125: 9.6e-04 to 9.5e-04 |

- The changed values are newer solved ones; at D 6.125 one replaces a preliminary one. The dots that came and went are
  the thinning: the points now reach lower D, so other ones are picked. Solution 5's new pick near D 5.45 lies above the
  top of the panel.
- I looked at the new picture before committing it.
- **Left behind on purpose:** `large_d_period_test.csv` is itself behind hp/data/solutions_all_D.csv (17 rows missing,
  and no check notices). Rewriting it changes the family paper: `\Ntested` 2808 to 2825 and the `derived` figure, and
  both of the paper's checks then fail until it is regenerated. From solver/inner_conv:
  `python3 large_d_period.py test --write`, `python3 plot_large_d_period.py`; from paper/family:
  `python3 make_values.py`, `python3 plot_figures.py`.

## 3. The middle third of the old rows

The next 268 of the 315 rows still run only once, at `c8832144e`, one process, 300 s of CPU each. Both controls were
right. 47 rows are left. 255 rows are the same and 1 differs only in a clock time. The 12 others:

| command | was | now | commit |
|---|---|---|---|
| `plot_waves_higher.py --check` | pass, 15 dots, three lines | pass, 19 dots, four lines | `4c7dc22fd` |
| `python3 relations.py check` | pass, 202 relations | pass, 254 relations | findings commits, last `42143b921` |

The rest are not changes:

- `mode_tones_finite.py check`, `j1_h2_M3.py check`, `flow_period.py selftest`: the same failure, the path spelled
  differently.
- Three `m7_zero_mp.py check` rows: time limit as before, only the date in the last line differs.
- `round_edges.py check`: time limit as before, another exit code because my limit acts on CPU first.
- `size_curves.py ... --check`: my environment has no `pypdf`, and the two PDFs it reads are not there anyway.
- `wave_lobes.py check` and `check_paper.py --selftest` were cut off by my limit. Uncapped, both pass with the stored
  last line (427 s and 682 s).

## 4. How a merge can notice a stale picture

```text
What feeds the large-D picture. Boxes are files, arrows are scripts.

 [solutions_all_D.csv] ─┐  large_d_period.py test --write        ┌─▶ [large_d_period.svg]      checked
 [large_d_series.csv]  ─┴──────────────▶ [large_d_period_test.csv]
                            NOT checked                           └─▶ [paper values, figure]  checked
```

**Run all the picture checks on every pull request.** There are 36, and together they took 178 s in one process on this
Pi. Today no workflow runs any of them (their `ci` column says `no`), so nothing noticed when two went stale. Choosing
only the affected ones needs a map, and making the map costs the same 178 s, so the map is for someone working by hand.

The map is exact, not a text search: each check ran under a Python audit hook that records the files it opens
(`python3 ~/Source/out-checkfix2/stale/trace.py map.csv` from the repository's root, then
`python3 ~/Source/out-checkfix2/stale/which.py map.csv FILE...` names the checks for changed files; the two scripts are
on this Pi, not committed, and need the checks' Python packages). Tested on the two commits that broke the pictures: for
`48a114a74` and for `15cdfa7eb` it names both failing checks; with those two rows taken out of the map it names neither.

| plot script | data files it opens | s | exit |
|---|---|---|---|
| `hp/plot_spacing.py` | hp/data/solutions_all_D.csv, solver/newmath/flow_period_walk6.csv | 0.1 | 0 |
| `paper/family/plot_figures.py` | hp/data/solutions_all_D.csv, solver/inner_conv/data/ladder_inf_high.csv, solver/inner_conv/data/ladder_law_solutions.csv, solver/inner_conv/data/ladder_law_states.csv, solver/inner_conv/data/large_d_period_test.csv, solver/inner_conv/data/large_d_series.csv, and 10 more | 39.0 | 0 |
| `paper/light/plot_figures.py` | solver/newmath/: at_ring_end_rates.csv, cone_waves.csv, core_rings_curve.csv, core_rings_ends.csv, core_rings_place.csv, fluid_rings_curves.csv, and 19 more | 0.2 | 0 |
| `paper/lowd/plot_figures.py` | hp/data/gamma_all.csv, hp/data/gamma_cut_refit.csv, hp/data/gamma_published_compare.csv, hp/data/published_lowD_table.csv, hp/data/published_table3_eegj.csv, hp/data/solutions_all_D.csv, and 6 more | 0.2 | 0 |
| `paper/math/plot_curve.py` | solver/inner_conv/data/: ladder_inf_center.csv | 0.1 | 0 |
| `proof/plot_series_cone.py` | none in the repository | 0.1 | 0 |
| `solver/inner_conv/phase_split.py` | hp/data/solutions_all_D.csv, solver/inner_conv/data/ladder_law_states.csv, solver/inner_conv/data/phase_split.csv | 6.0 | 0 |
| `solver/inner_conv/plot_large_d_period.py` | hp/data/solutions_all_D.csv, solver/inner_conv/data/large_d_period_test.csv, solver/inner_conv/data/large_d_series.csv | 7.6 | 0 |
| `solver/inner_conv/plot_shift_rule.py` | solver/inner_conv/data/: mode_field.csv, modes_by_solution.csv | 0.1 | 0 |
| `solver/matter/axi_growth.py` | solver/matter/data/: axi_growth.csv, axi_growth_runs.csv | 0.2 | 1 |
| `solver/matter/plot_aim_tune.py` | solver/matter/data/: aim_tune_field.csv, aim_tune_refs.csv, aim_tune_runs.csv, aim_tune_zeros.csv | 0.1 | 0 |
| `solver/matter/plot_aim_tune_d4.py` | solver/matter/data/: aim_tune_d4_runs.csv, aim_tune_d4_zeros.csv | 0.1 | 0 |
| `solver/matter/plot_one_strength.py` | solver/matter/data/: one_strength_peaks.csv | 0.1 | 0 |
| `solver/newmath/cascade.py` | none in the repository | 0.2 | 1 |
| `solver/newmath/cascade_aim.py` | none in the repository | 0.2 | 1 |
| `solver/newmath/center_shift.py` | none in the repository | 83.8 | 0 |
| `solver/newmath/chain_finite.py` | solver/newmath/: chain_finite_rates.csv | 0.4 | 0 |
| `solver/newmath/growth_flow.py` | solver/newmath/: flow_period.csv, flow_period_cone.csv, growth_flow.csv | 0.1 | 0 |
| `solver/newmath/miss_shapes.py` | hp/data/points_log_s4.csv, hp/data/points_log_s5.csv, hp/data/points_log_s6_s11.csv, hp/data/solutions_all_D.csv, solver/cauchy/data/cauchy_horizon.csv, solver/inner_conv/data/ladder_law_solutions.csv, and 3 more | 28.0 | 0 |
| `solver/newmath/plot_at_ring_end.py` | solver/newmath/: at_ring_end_collapse.csv, at_ring_end_curve.csv, at_ring_end_onsets.csv, at_ring_end_rates.csv, at_ring_end_wave.csv | 0.1 | 0 |
| `solver/newmath/plot_dot_slope.py` | solver/newmath/: dot_slope_blind_solves.csv, dot_slope_second.csv | 0.1 | 0 |
| `solver/newmath/plot_flow_shell.py` | solver/newmath/: flow_shell_states.csv | 0.1 | 0 |
| `solver/newmath/plot_locked_pairs.py` | solver/newmath/: locked_pairs.csv | 0.2 | 0 |
| `solver/newmath/plot_mode_reaction.py` | solver/newmath/: chain_finite_pairs.csv, mode_reaction_pairs.csv | 0.1 | 0 |
| `solver/newmath/plot_nonspherical_second.py` | solver/newmath/: nonspherical_second_verdict.csv | 0.1 | 0 |
| `solver/newmath/plot_nonspherical_third.py` | solver/newmath/: nonspherical_second_verdict.csv, nonspherical_third_verdict.csv | 0.1 | 0 |
| `solver/newmath/plot_pair_pull.py` | solver/newmath/: pair_pull_rates.csv | 0.3 | 0 |
| `solver/newmath/plot_pull_strength.py` | solver/newmath/: pull_strength.csv, pull_strength_curve.csv, pull_strength_curve_fits.csv, pull_strength_limit.csv | 0.9 | 0 |
| `solver/newmath/plot_round_edges.py` | solver/newmath/: ring_end_waves_ends.csv, round_edges_first_zeros.csv, round_edges_list.csv, round_edges_summary.csv | 0.1 | 0 |
| `solver/newmath/plot_vector_waves.py` | solver/newmath/: ring_waves_rates.csv, vector_waves_rates.csv, vector_waves_test.csv | 0.1 | 0 |
| `solver/newmath/plot_wave_lobes.py` | solver/newmath/: wave_lobes_forecast.csv, wave_lobes_laws.csv, wave_lobes_zeros.csv, wave_second_zeros.csv | 0.1 | 0 |
| `solver/newmath/plot_wave_second.py` | solver/newmath/: wave_second_balance.csv, wave_second_rates.csv, wave_second_rings.csv, wave_second_shares.csv, wave_second_zeros.csv | 0.1 | 0 |
| `solver/newmath/plot_wave_vector.py` | solver/newmath/: wave_second_vector_ends.csv | 0.1 | 0 |
| `solver/newmath/plot_waves_higher.py` | solver/newmath/: wave_lobes_zeros.csv, wave_second_zeros.csv, waves_higher_ends.csv, waves_higher_ends4.csv | 1.9 | 0 |
| `solver/newmath/ring_map_ends_plot.py` | solver/newmath/: ring_map_fourth_ends.csv, ring_map_merger.csv, ring_resonance_further.csv, ring_resonance_further_m2.csv, ring_resonance_further_m3.csv | 0.1 | 0 |
| `solver/newmath/ring_turn.py` | solver/newmath/: ring_turn_est_s4.csv, ring_turn_est_s5.csv, ring_turn_est_s6.csv, ring_turn_parts.csv | 6.5 | 0 |

What the map does not cover:

- `center_shift.py` starts 12 processes, which the hook does not follow.
- The three exit 1 rows are recorded as failing already (cascade needs three environment variables), so their lists may
  be short.
- 248 of the 299 tracked SVGs are opened by none of the 36 checks. Nothing can notice when those go stale.
- A CSV made from another CSV, like `large_d_period_test.csv`, is compared with its source by nothing.
- `solver/inner_conv/data/large_d_period_small.svg`, the one README.md shows, has no script that makes or checks it. It
  was last written at `ff026605a`, before the large picture's previous drawing.

## For whoever merges

- main `1e1a3f08b` (and `ba9d3c394`, the same two files) conflicts with this branch in `check_commands.py` and
  `data/check_commands.csv`, because main holds the earlier round as its own commit (`90b76d612`). Take this branch's
  side of both: what then differs from main is this branch's repairs, and `check_commands.py selftest` exits 0.
- In that merged tree the 36 picture checks give the same result: 33 pass and the three recorded failures.
- `data/check_commands.csv` was not edited in this round. Its rows for plot_large_d_period (469 dots, now 466),
  plot_waves_higher and relations.py hold old last lines.

## Wrong in the notes, not fixed

- notes/DERIVED_PERIOD.md section 4, the table of counts, is behind: it has solution 4 at 88 of 89, solution 5 at 88 of
  88 from D 6.25, solution 6 at 144 of 144. The test now gives 104 of 104, 98 of 98 from D 5.875, 146 of 146.
- The spacing picture's subtitle says the lines nearly lie on one another up to D of about 20. Below D 5 the line
  "1 to 2" does not (4.25 against 3.63 at D 4). It said so before this change.

## Not done

- 47 rows run once are not rerun.
- `large_d_period_test.csv` and the paper's values are not refreshed (section 2).
- No CI step is added.

## Repository checks

All exit 0, from the repository's root, with this report in the tree:

| check | decisive line |
|---|---|
| `wrap_prose.py --since 5864814ec` | 0 of 490 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 lines listed |
| `check_links.py` | 5034 links checked, 0 broken |
| `make_doc_index.py check` | pass |
| `solver/proof/check_la_sites.py` | 0 left, 0 stale exemptions, 0 false premises |
| `check_csv_makers.py` | 1594 tracked CSVs, exit 0 |
| `check_numbers.py --selftest` | 38 of 38 input mutations rejected |

## Proposed findings row

> numerical evidence: on wip/i1326-checkfix2 the two stale pictures pass again (hp/plot_spacing.py check,
> solver/inner_conv/plot_large_d_period.py --check). No workflow runs the 36 picture checks, and 248 of 299
> tracked SVGs are opened by none.

## Proposed issue comment (#1326)

> Two pictures had gone stale after their data improved; both are redrawn. The 36 picture checks take about 3 minutes
> together and none runs in CI: running them on pull requests would catch this.

relations.csv ids: none.

---

# Earlier round (its two failures are repaired above)

# Check commands, second repair round, and a rerun of old rows (2027-01-01 22:30 UTC)

## Verdict

The nine old commands are repaired: seven rows pass, one now runs past the 300 s limit, and one row is gone.
Of 268 old rows rerun, seven changed. **Two of them are checks that now fail on origin/main** (2cf87887d),
while the table still says pass:

| command | was | now | commit |
|---|---|---|---|
| `python3 hp/plot_spacing.py check` | pass, miss 6.3e-3 | **FAIL**, miss 9.6e-2 at solution 6, D 5 (bound 1e-2) | `48a114a74` |
| `python3 plot_large_d_period.py --check` (solver/inner_conv) | pass, 469 dots | **FAIL**, 466 dots, stored picture differs | `15cdfa7eb` first |

Neither runs in CI. Nothing of part 2 is repaired and the table is not changed for it.

## Part 1: the repairs

Branch `wip/i1326-checkfix2`, from 5864814ec:

- `f3c1af6be` checks: split a command's argument that joins two raw paths
- `f429894d8` newmath: give wave_second's table of commands the script's path
- `1c95ae509` inner_conv: let the second cut review's selftest make its center (a code change, not only text)
- `f56b29568` notes: write seven check commands with the arguments they need
- `f13fd90a7` data: record the results of the rewritten check commands
- `bb3ce82d7` notes: rewrap the line on the product check's state

| script | the command now | result in the table | control |
|---|---|---|---|
| hp/plan_auto_gain.py | `planted --check data/plan_auto/planted.txt` | pass, 14.5 s | `--mutate n`: exit 1 |
| solver/complexd/cut_jump.py | `<raw I1232-dh370 inputs> /tmp/cut_jump --selftest` | pass, 1.1 s | in the selftest |
| solver/inner_conv/nk_box_second_table.py | `--parts=<raw I361-361d200> ... --check` | pass, 0.1 s | `--mutate=value`: exit 1 |
| solver/matter/ell_ddm.py | `check <raw I1025-mac state> 12 23 2.0 --blocks 0..11 --bar 1e-13` | pass, 181 s | `--mutate=lam` (blocks 0, 1): exit 1 |
| solver/matter/ell_eigs.py | `<same state> 12 23 2.0 --check --check_only` | pass, 297 s | `--mutate=step`: exit 1 |
| solver/rt/rt_dd.py (RT_FORMULATION 16.3) | `--check <raw I105-mac state>` | pass, 13 s | `--mutate=dropterm`, `dxentry`: exit 1 |
| solver/newmath/wave_second.py | `python3 solver/newmath/wave_second.py check --out=...` | pass, 219 s | not rerun: only the path changed |
| solver/inner_conv/cut_second_review_check.py | `selftest --dir /tmp/nk_cut_second` | not run here: time limit | 22 of 22 as wanted, exits in the log |
| solver/inner_conv/faulty_copies_89.py | none: it only mentioned another script's flag | row gone | |

- The cut review's selftest passes in full without the limit: exit 0, 2483 s. Its two `kcheck` runs take 1000 s and 1062
  s.
- The reader needed a fix for `a:b:3` arguments. `check_commands.py selftest` exits 0, and each of its 11 mutations
  exits 1, including the new `--mutate=onepath` (2 failures).
- `verify.py` (table against collection) shows the same 13 differences as before this branch.

Seen on the way, not repaired:

- `ell_ddm.py check` with all blocks **fails** on that state at λ 2.0: 2.47e-12 against 1e-12, from block 12 alone.
  Blocks 0-11 are at most 6.7e-15. The docstring now says to name the blocks.
- `ell_eigs.py` needs 241 to 297 s, so a busier machine may record a time limit.
- `wave_second.py check` rewrites 17 lines of its tracked CSV on each run.
- proof/A_all_box_second.md:837 still records a fail. It is a step of a recipe whose earlier lines make its inputs.

## Part 2: 268 of the rows run once

One process, 300 s of CPU and 2 GiB for each command's whole tree, tree at 5864814ec. Both controls were right.

The count differs from the task's 803: at 5864814ec the table has 877 rows, 659 with a result, 585 of them run once
(74 more than once, 218 left out). I took 268, a third of 803. All 268 were first run in `a5c896444`, so "oldest" is a
tie that I broke by table order. 317 rows run once were not rerun.

The other five changed rows:

| command | was | now | commit |
|---|---|---|---|
| `check_terms.py --selftest` | 41 words | 45 words | `7eedb3d5b` |
| `hp/checks_partial.py --selftest` | 134 of 136 ran, 3295 items | 136 ran, 3315 items | already so at `a5c896444`: an ImportError in the old run; git log does not tell |
| `make_findings.py check` | 1303 rows | 1387 rows | findings commits, last `42143b921` |
| `make_findings.py check --mutate=stale` | 1303 rows | 1387 rows | same |
| `euler_nonradial_checks.py selftest` | pass | cut off at 300 s | none: uncapped it passes at 304 s, same last line |

Not changes: `complex_amp.py --M=3 --mutate=conj check` was cut off once at 298 s and repeats its stored line at 275 s.
`raw_sources.py check` differs only in the path it prints. Three lines differ only in a clock time. Three time-limit
rows exit -9 instead of 124 because my limit acts on CPU before the runner's wall limit.

The two failures:

- **plot_spacing.** It passes at `48a114a74~1` and fails at `48a114a74`, which put the flow periods of solutions 4 and 6
  into hp/data/solutions_all_D.csv. Solution 6 now has points at D 4, 4.5, 5, 6, 7 below the dense ones. I did not find
  out whether a value is wrong or the leave-one-out bound does not suit points that far apart.
- **plot_large_d_period.** It passes at `a2d9e66b6` and fails at `15cdfa7eb`, which changed both input tables without
  redrawing data/large_d_period.svg. Later commits moved the count to 467 and 466. The recorded pass was already stale
  when `a5c896444` landed. `python3 plot_large_d_period.py` would redraw it; I did not run that.

## Repository checks (tree at f13fd90a7; the wrap and link checks again after bb3ce82d7)

| command | exit | decisive line |
|---|---|---|
| `wrap_prose.py --since 5864814ec` | 1, then 0 | 0 of 489 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 59 results in the reference |
| `check_links.py` | 0 | 5034 links checked, 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions, 0 false premises |
| `check_csv_makers.py` | 0 | 1594 tracked CSVs: 1495 named by a script, 181 covered by the registry |
| `check_numbers.py --selftest` | 0 | 0 items differ from the natural run when every check starts at 100 digits |

`git merge-tree` with origin/main 2cf87887d merges without conflict.

## Also

- For a short time three processes ran, not two: table checks and the reader's selftest beside the rerun and a
  follow-up.
- relations.csv ids: none.

## Proposed findings row

> numerical evidence: on origin/main 2cf87887d two checks recorded as passing fail: hp/plot_spacing.py check (miss
> 9.6e-2 at solution 6, D 5, bound 1e-2; since 48a114a74) and plot_large_d_period.py --check (466 dots, stored picture
> differs; since 15cdfa7eb). Neither runs in CI.

## Proposed issue comment (#1326)

> Nine more check commands now run as written. A rerun of 268 old table rows found two checks that fail on main:
> `hp/plot_spacing.py check` since 48a114a74, and `solver/inner_conv/plot_large_d_period.py --check` since 15cdfa7eb.
