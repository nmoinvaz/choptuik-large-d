# Do the checks that the notes name still pass? (#1326)

Mostly. 573 of 780 commands ran on rpi5 (aarch64) and 355 passed. Four real disagreements: one is fixed, three are
proposals below. No published number changed.

```
First run, 573 commands.  One block is about 10 commands.
█ passed or a control that fired   ▓ could not be judged here   ▒ needs a text or code change

passed                    ███████████████████████████████████  355
control fired             █████                                 47
quoted without arguments  ▒▒▒▒▒                                 47
missing package           ▓▓▓▓                                  37
missing input             ▓▓▓                                   26
over 300 s or 2.5 GB      ▓▓                                    19
control, base fails too   ▓                                     12
documented exit 1         █                                      9
collector error           ▒                                      8
real disagreement         ▒                                      5
all other classes         ▓                                      8
```

"All other classes" is 3 text fixes, 2 controls that exit 0 by design, 2 machine-dependent failures and 1 build.
The five "real disagreement" commands are four causes (`start_cover_M2.py` has two).

## Commits

| commit | what |
|---|---|
| d2b6b6d6b | `check_commands.py` and the list, `data/check_commands.csv` |
| 088f2fc60 | authorship lines: 34 lines in 29 files |
| 32898506e | run commands with the chosen Python on PATH |
| ffcb8675a | `hp/solution_sheets.py`: skip rows without A |
| 929339333 | three commands written with their arguments (four files) |
| a6d4c0a58 | `record` mode; exit codes in `data/check_commands.csv` |
| (last) | this file, as `REPORT_checks.md`; drop it |

## The list (stage 1)

| | commands |
|---|---|
| collected | 780 |
| run by CI with the same arguments | 40 |
| left out: raw data or an input file | 119 |
| left out: an argument the text does not give | 59 |
| left out: build | 14 |
| left out: workflow loop, values not expanded | 10 |
| left out: script not in the repository | 3 |
| left out: long by its text | 2 |
| run | 573 |

Not collected at all: `check_x.py` with no argument, and `--verify` forms.

Runner controls, in the run's log: `control-pass: exit 0, reported pass`, `control-fail: exit 1, reported fail`.
`check_commands.py selftest` exits 0; `--mutate=noinline|nocd|nodoc|swap|keeppath` each exit 1.

## Real disagreements

1. **Fixed.** `python3 hp/solution_sheets.py check` exit 1. c7872eacf added rows with an empty A to
   `second_solution_low.csv`. With ffcb8675a: exit 0, `all checks pass`, 10.5 min (so over this task's 300 s).
2. **Proposal.** `lean/review/make_mustfail_leanreal.py --check` exit 1; `lean/README.md:479` says 0. 4f1bbf038 added
   `floor5`, `omega_gap45`, `control_gap45_not` and `yBudget45_pos` without regenerating. `Axioms_leanreal.lean` lacks
   4 lines and `MustFail_leanreal_3.lean` 4 `wrong_` theorems. Regenerating takes the README's count from 220 to 224,
   which needs a Lean build.
3. **Proposal.** `lean/review/make_mustfail_leanmap.py --check` exit 1; `lean/README.md:447` says 0. bcea3ecaa added a
   6-line block to `Axioms_leanmap.lean` by hand. Teach the generator that block.
4. **Proposal.** `solver/proof/start_cover_M2.py --selftest`, with and without `--box=data/A_M_box_M3_1e-10.json`, exits
   1; so do the `--rerun` forms (`proof/A_M.md:581-583`, `proof/A_M2.md:554-555`). 53991f84a changed
   `fixed_point_M.py` (M = 7 settings), so its sha256 is 24f385393086c3a8 and the boxes record 1f1945fa8089f4b1. Only
   check (a), the hash, fails; the set inclusions (b) and (c) hold. Its `--mutate` controls exit 1 for that reason too,
   so they show nothing now. Proposal: re-stamp the two boxes, as e7b349431 and 8e35789a8 did.

## Failures that depend on the machine

- `solver/inner_stokes/inner_nb.py check 1 3 5 7` exit 1: the M = 7 worst ratio is 30 against a bar of 10 (stored log
  3.6); raw I964-rpi5 has the same. **`proof/B_tail_M7.md:195-196` is wrong for this check**: it says the compiled
  backend's checks pass on both machines. Proposed: "with the compiled backend's checks passing on win2; on rpi5 the
  M = 7 noise ratio of `inner_nb.py check 1 3 5 7` is 30 against its bar of 10."
- `solver/matter/ell_orth.py selftest` exit 1: the planted case wants two seeds' roots more than 1e-5 apart; here
  6.7e-6. An x86 log has 4.4e-3, and a Mac log passes. The bar tests scatter that the BLAS decides.

## Other things wrong or stale

- `hp/parts_quoted.py --selftest` can no longer pass: it looks for digits the README has replaced.
  `notes/DD_PARTS.md` says so. Proposal: plant on a number the README has now.
- `b5_label.py check --mutate=Ct2` and `=scale` exit 0 by design (they print that the mutation was caught).
- `hf_points.py selftest` needs point records from paths of another machine. With a local copy: exit 0, mutation 1,
  the 14 errors equal the stored output; only the predictor labels differ.
- `j1_h2_path_M3.py check` fails here on a missing raw file, and its message reads like a bound failure.

## Text fixed (stage 4)

| command as it was | written now | exit, with its mutation |
|---|---|---|
| `miss_map.py check` | `... check data/miss_map.csv` | 0, 1 |
| `gen_react.py --check` (3 places) | `review/gen_react.py --src=../solver/newmath/mode_reaction_R.txt --check` | 0, 1 |
| `hf_points.py selftest` | `... selftest --seed=GRID` | 0, 1 |

## Not done

- 47 commands are quoted in shorthand, without the state or raw folder they need. Their full forms could not be run
  here, so their texts are unchanged.
- 8 collector errors: prose read as a mode, a flag taken without its mode, or the wrong folder. The full forms that
  could run pass (`plan_auto_gain.py planted --check`, `axi_thresholds.py table --check`, `wave_lobes.py check`,
  `series_digits.py --check`, `complex_amp.py --M=3 check`).
- 37 commands need multidouble 6.7.0 or a newer Rust kernel (5.1.0 here, no build allowed).
- 26 need raw data or files outside the repository.
- 18 hit 300 s and 1 hit 2.5 GB: not run, not failing. `m7_zero_mp.py check --zero=...` hit 300 s again on its own.
- 12 controls fired while their base command fails too: they show nothing here.
- Authorship: `notes/SECOND_BRANCH.md:7`, `proof/B1_flow_review.md:3`, `proof/B8_algebra_review.md:3` and
  `proof/J_arc_review.md:3` have other wording and are unchanged.

## Checks

| check | exit | decisive line |
|---|---|---|
| `check_numbers.py`, wrapped to skip what cannot import | 1 | `3304 of 3306 checks pass` |
| `wrap_prose.py --since origin/main` | 0 | |
| `check_links.py` | 0 | |
| `proof_status_lint.py` | 0 | |
| `check_terms.py` | 0 | |
| `make_doc_index.py write`, then `check` | 0 | |
| `check_csv_makers.py` | 0 | |
| `solver/proof/check_la_sites.py` | 0 | `0 left, 0 stale exemptions, 0 false premises` |

The two `check_numbers.py` failures are `float64_audit_fresh` counting 20 audit rows of three checks that return no
items here, for want of multidouble 6.7.0: `f64_dinf_exact` (7), `f64_dinf_range` (7), `gamma_free_fit_la` (6). An
earlier task's log on this machine has the same two. So `check_numbers.py` is not fully run here.

## relations.csv

No row changes: nothing in `RELATIONS.md` (origin/merge/relations, b663e18f4) is about this.

## Proposed findings row (status: measured)

> Of 780 check commands named in notes, docstrings and workflows, 573 ran on rpi5 and 355 passed. Besides missing
> packages and inputs, four no longer held: solution_sheets (fixed), the leanreal and leanmap must-fail generators,
> and start_cover_M2's certificate rerun after fixed_point_M.py changed.

## Proposed issue comment

> Ran the check commands the repository names: 355 of 573 pass on rpi5. One real failure is fixed
> (`solution_sheets.py check`). Three need a decision: regenerate the leanreal must-fail files (needs a Lean build),
> teach the leanmap generator a hand-added block, and re-stamp two `start_cover_M2` certificate boxes. The table of
> all commands is `data/check_commands.csv`.

## On this machine

`git archive` in the blobless raw clone began downloading far more than the folder asked for. I stopped it at 5.4 GB.
The partial pack is in `~/.local/share/Trash/files/tmp_pack_DZq10g` and can be deleted.

## Every command that did not pass

The table is from the first run's logs. Controls that fired and commands over the limits are left out; they are in
`data/check_commands.csv`.

| class | folder | command | exit | last line |
|---|---|---|---|---|
| real, fixed | `.` | `hp/solution_sheets.py check` | 1 | `ValueError: could not convert string to float: ''` |
| real, proposed | `lean` | `review/make_mustfail_leanmap.py --check` | 1 | (no output) |
| real, proposed | `lean` | `review/make_mustfail_leanreal.py --check` | 1 | (no output) |
| real, proposed | `solver/proof` | `start_cover_M2.py --box=data/A_M_box_M3_1e-10.json --selftest` | 1 | `SELFTEST: FAIL (clean and edge0 inside, 5 of 6 mutations give what they must)` |
| real, proposed | `solver/proof` | `start_cover_M2.py --selftest` | 1 | `SELFTEST: FAIL (clean and edge0 inside, 5 of 6 mutations give what they must)` |
| machine-dependent | `solver/inner_stokes` | `inner_nb.py check 1 3 5 7` | 1 | `FAIL` |
| machine-dependent | `solver/matter` | `ell_orth.py selftest` | 1 | `selftest (mutate none): FAIL` |
| cannot run as written | `hp` | `held_fit.py check` | 1 | `harmonic-5 cosine coefficient (the control: it must move the column by s_5a times the plan` |
| cannot run as written | `hp/i1107` | `negn_pin.py --check` | 2 | `negn_pin.py: error: argument --check: expected one argument` |
| cannot run as written | `solver/cauchy` | `ball_slice.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/complexd` | `cut_jump.py --selftest` | 2 | `cut_jump.py: error: the following arguments are required: inputs, out` |
| cannot run as written | `solver/independent_second_zero` | `rich_family.py check --kind arc3 --data` | 1 | `IndexError: list index out of range` |
| cannot run as written | `.` | `solver/inner_conv/box_code_review.py selftest` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/inner_conv` | `cut_second_review_check.py selftest` | 2 | `cut_second_review_check.py selftest: error: the following arguments are required: --dir` |
| cannot run as written | `solver/inner_conv` | `far_weighted_defect.py check` | 1 | `KeyError: 'fields'` |
| cannot run as written | `solver/inner_conv` | `faulty_copies_89.py --check` | 2 | `faulty_copies_89.py: error: the following arguments are required: --run, --box` |
| cannot run as written | `solver/inner_conv` | `large_d_rates.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/inner_conv` | `large_d_series.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/inner_conv` | `log_chain.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/inner_conv` | `mode_box.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/inner_conv` | `nk_box_numbers.py --check` | 1 | `the run folders on macmini-m5-pro.` |
| cannot run as written | `solver/inner_conv` | `nk_box_numbers.py check` | 1 | `the run folders on macmini-m5-pro.` |
| cannot run as written | `solver/inner_conv` | `nk_box_record.py --check` | 1 | `ValueError: not enough values to unpack (expected 4, got 0)` |
| cannot run as written | `solver/inner_conv` | `nk_box_second_table.py --check` | 2 | `nk_box_second_table.py: error: the following arguments are required: --parts` |
| cannot run as written | `solver/inner_conv` | `review_box_tau.py selftest` | 1 | `ValueError: not enough values to unpack (expected 5, got 0)` |
| cannot run as written | `.` | `solver/inner_conv/review_points_89.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `.` | `solver/inner_conv/six_poly.py --check --write --main=main.csv` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'main.csv'` |
| cannot run as written | `solver/matter` | `axi_compare.py --check` | 1 | `both must fail.` |
| cannot run as written | `solver/matter` | `axi_converge.py --check` | 1 | `--check compares with the stored table and does not write. --stored judges the stored tabl` |
| cannot run as written | `solver/matter` | `axi_growth.py check` | 1 | `and --mutate=pstar moves its p* by 0.01; both must fail.` |
| cannot run as written | `solver/matter` | `axi_rates.py --check` | 1 | `solver/matter/data/axi_eps0.01_D3.8_rates.csv.` |
| cannot run as written | `.` | `solver/matter/axi_tests.py --check` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: '--check'` |
| cannot run as written | `solver/matter` | `compare_published_matter.py --check` | 1 | `tenth digit to the first row's ours before the comparison, which must then fail.` |
| cannot run as written | `solver/matter` | `complex_imag.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/matter` | `complex_imag_dd.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/matter` | `ell_b12rs.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/matter` | `ell_ddm.py check` | 2 | `ell_ddm.py: error: the following arguments are required: state, D, kc, lam` |
| cannot run as written | `solver/matter` | `ell_eigs.py --check` | 2 | `ell_eigs.py: error: the following arguments are required: state, D, kc, lam1` |
| cannot run as written | `solver/matter` | `ell_fastdd.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/matter` | `ell_fastm.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/matter` | `one_strength.py check` | 1 | `KeyError: 'cone'` |
| cannot run as written | `solver/newmath` | `cone_match.py check` | 1 | `KeyError: 'd5'` |
| cannot run as written | `solver/newmath` | `front_slope.py check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/newmath` | `ring_map.py check` | 1 | `KeyError: 'out'` |
| cannot run as written | `solver/proof` | `b7_M3.py check` | 1 | `KeyError: 'adj'` |
| cannot run as written | `solver/proof` | `b7_adjoint.py check` | 1 | `KeyError: 'adj'` |
| cannot run as written | `solver/proof` | `jarc_cert.py check` | 1 | `REFUSED: --rec=record.jsonl is needed` |
| cannot run as written | `solver/proof` | `lemma6b1_cover.py check --drop=j,k` | 1 | `ValueError: invalid literal for int() with base 10: 'j'` |
| cannot run as written | `solver/proof` | `m7_zero_mp.py check` | 1 | `KeyError: 'zero'` |
| cannot run as written | `solver/proof` | `m7_zero_mp.py check --out` | 1 | `KeyError: 'zero'` |
| cannot run as written | `solver/proof` | `route3_abs.py --check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/proof` | `route3_late.py --check` | 1 | `IndexError: list index out of range` |
| cannot run as written | `solver/proof` | `route3_late.py --check tables_K13_J800.json` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'tables_K13_J800.json'` |
| cannot run as written | `solver/rt` | `rt_dd.py --check` | 2 | `rt_dd.py: error: argument --check: expected one argument` |
| collector error | `hp/i1153` | `m_wall.py --selftest` | 2 | `unknown command --selftest` |
| collector error | `hp` | `plan_auto_gain.py --check` | 2 | `plan_auto_gain.py: error: the following arguments are required: cmd` |
| collector error | `solver/inner_stokes` | `complex_amp.py check` | 1 | `IndexError: list index out of range` |
| collector error | `solver/matter` | `axi_thresholds.py --check` | 1 | `rows of eps = 0.1 and 0.5 and --mutate=round divides by the round p* of the pulse moved by` |
| collector error | `solver/newmath` | `wave_lobes.py check --out=solver/newmath/wave_lobes_checks.csv` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'solver/newmath/wave_lobes_checks.` |
| collector error | `solver/quadform` | `algfit.py check` | 1 | `1963, IEEE Trans. Autom. Control 8, 56.` |
| collector error | `solver/rt` | `rt_low.py check` | 1 | `I1326-low5-mm5 in the second repository; it exits 1 when a point fails, and the file holds` |
| collector error | `solver` | `series_digits.py --check` | 1 | `IndexError: list index out of range` |
| control fired, base fails too | `solver/inner_amp` | `pade_second_zero.py --selftest --mutate=secmom` | 1 | `unknown selftest mutation secmom` |
| control fired, base fails too | `solver/inner_conv` | `nk_box_record.py --check --mutate=z` | 1 | `ValueError: not enough values to unpack (expected 4, got 0)` |
| control fired, base fails too | `solver/matter` | `ell_b12rs.py selftest --mutate=harm` | 1 | `AttributeError: module 'ellrs' has no attribute 'Block12'` |
| control fired, base fails too | `solver/matter` | `ell_b12rs.py selftest --mutate=nolam` | 1 | `AttributeError: module 'ellrs' has no attribute 'Block12'` |
| control fired, base fails too | `solver/newmath` | `front_slope.py check --mutate=r1` | 1 | `IndexError: list index out of range` |
| control fired, base fails too | `solver/newmath` | `ring_map.py check --mutate=neighbor` | 1 | `KeyError: 'out'` |
| control fired, base fails too | `solver/newmath` | `ring_map.py check --mutate=phase` | 1 | `KeyError: 'out'` |
| control fired, base fails too | `solver/newmath` | `ring_map.py check --mutate=real` | 1 | `KeyError: 'out'` |
| control fired, base fails too | `solver/newmath` | `why_two.py check --mutate=cone` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'None/lift1231_D5.0000_M96.npz'` |
| control fired, base fails too | `solver/newmath` | `why_two.py check --mutate=coupling` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'None/lift1231_D5.0000_M96.npz'` |
| control fired, base fails too | `solver/newmath` | `why_two.py check --mutate=split` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'None/d39b_D3.9700_M64.npz'` |
| control fired, base fails too | `solver/newmath` | `why_two.py check --mutate=start` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'None/lift1231_D5.0000_M96.npz'` |
| control, exit 0 by design | `solver/proof` | `b5_label.py check --mutate=Ct2` | 0 | `MUTATION Ct2: a check must FAIL: caught` |
| control, exit 0 by design | `solver/proof` | `b5_label.py check --mutate=scale` | 0 | `MUTATION scale: a check must FAIL: caught` |
| documented exit 1 | `.` | `hp/parts_quoted.py --selftest` | 1 | `selftest: README's 1.684955205949 found 2x, 8.46e-11 as 8.46×10⁻¹¹ found 0x, the absent nu` |
| documented exit 1 | `.` | `proof_status_lint.py --selftest` | 1 | `selftest: all 3 planted lines are listed (exit 1, as on any listed line)` |
| documented exit 1 | `.` | `readme_bars.py --selftest` | 1 | `selftest: the planted bar is listed` |
| documented exit 1 | `solver/matter` | `axi_growth.py check solver/matter/data/axi_growth.csv solver/matter/data/axi_growth_runs.csv` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'solver/matter/data/axi_growth.csv` |
| documented exit 1 | `solver/matter` | `near_tuned.py check` | 1 | `10 bars missed` |
| documented exit 1 | `solver/matter` | `near_tuned.py check --part=ab` | 1 | `2 conditions missed or batches absent` |
| documented exit 1 | `solver/matter` | `near_tuned.py check --part=step` | 1 | `2 bars of the step test missed` |
| documented exit 1 | `solver/proof` | `lemma6b1_cover.py check --drop=5,6` | 3 | `LEMMA 6b_1 CHECK: FAIL (3 failures: ['tile (5, 7): agreement point not in the meeting set'` |
| documented exit 1 | `.` | `solver/rt/rt_mpsolve.py --selftest --inner gcr --precond lu_f64` | 1 | `FAIL` |
| missing input | `hp` | `published_table3.py --check` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: '--check'` |
| missing input | `hp` | `raw_sources.py check` | 1 | `raw_sources: git ls-tree origin/main in run2/hp/../../choptuik-large-d-raw failed: fatal: ` |
| missing input | `solver/factored_s` | `join2_band.py --selftest` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: '~/states/release_ls_h31_D300.0000` |
| missing input | `solver/inner_conv` | `far_inverse.py check` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: '~/Source/out-89low/states/u_13_90` |
| missing input | `solver/inner_conv` | `far_weighted.py check` | 1 | `check needs --state=S/u_13_90_100.npz (S also holds u_13_90_200.npz and m33_33_90_100.npz)` |
| missing input | `solver/inner_conv` | `far_weighted_whole.py check` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'run1/solver/inner_conv/../../../o` |
| missing input | `solver/inner_conv` | `mode_finite_dd.py check` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: '~/Source/rawpush-rt3/I1326-ninth-` |
| missing input | `solver/inner_conv` | `nk_box_second_table.py --parts=centre_hi.json.gz:box3:3 --start=21/5000 --out=data/nk_box_second_wide.csv --check` | 1 | `data/nk_box_second_wide.csv: DIFFERS from the records, 0 rows` |
| missing input | `solver/inner_pert` | `growth_mp.py check 7` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'run1/solver/inner_pert/data/first` |
| missing input | `solver/inner_stokes` | `complex_amp_jac.py check` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'run2/solver/inner_stokes/../../..` |
| missing input | `solver/lowd_law` | `part2.py selftest` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'run2/solver/results/delta_table.c` |
| missing input | `solver/newmath` | `mode_reaction.py check` | 1 | `states of s2 D 18.058: []` |
| missing input | `solver/newmath` | `mode_tones_finite.py check` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: '~/Source/out-fintones/states_inf/` |
| missing input | `.` | `solver/newmath/size_curves.py --b18=1807.10342.pdf --gbh=2404.15839.pdf --check` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: '1807.10342.pdf'` |
| missing input | `solver/newmath` | `why_two.py check` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'None/lift1231_D5.0000_M96.npz'` |
| missing input | `solver/proof` | `b3_chain_check.py check` | 1 | `106 reads of 64 records by 58 links: 1 mismatches, 2 waived` |
| missing input | `solver/proof` | `j1_h2_M3.py check` | 1 | `=> FAILED: no stored actual Z1 for M = 1, u* = 0.0092 under run2/solver/proof/../../../cho` |
| missing input | `solver/proof` | `j1_h2_M3.py check --M=1` | 1 | `=> FAILED: no stored actual Z1 for M = 1, u* = 0.0092 under run2/solver/proof/../../../cho` |
| missing input | `solver/proof` | `j1_h2_M3.py check --M=3` | 1 | `=> FAILED: no stored actual Z1 for M = 3, u* = 0.0081 under run2/solver/proof/../../../cho` |
| missing input | `solver/proof` | `j1_h2_path_M3.py check` | 1 | `=> FAILED: (b) x_end below the actual \|Z1\| at M = 3, u* = 0.0081` |
| missing input | `solver/proof` | `lemma6b1_cover.py check --tag=_repro` | 1 | `FileNotFoundError: [Errno 2] No such file or directory: 'run2/solver/proof/lemma6b1_runs_r` |
| missing input | `solver/proof` | `lemma6b1_cover_M.py check` | 3 | `LEMMA 6b_1 CHECK: FAIL (13 failures: ['ray.json: other design or box', 'row 0: no run', 'r` |
| missing input | `solver/proof` | `lemma6b1_cover_M.py check --M=3` | 3 | `LEMMA 6b_1 CHECK: FAIL (13 failures: ['ray.json: other design or box', 'row 0: no run', 'r` |
| missing input | `solver/proof` | `start_cover_lemmas_M.py check` | 1 | `RAW/I38-macm3/lemma6b1_runs_M5_cert/ray.json is raw output: pass --raw=<root of the choptu` |
| missing input | `solver/proof` | `theorem_A_sets_M.py --M=7 --selftest` | 1 | `AssertionError: M = 7 needs --cert and --ray` |
| missing input | `solver/proof` | `theorem_A_sets_M.py --selftest` | 1 | `RAW/I38-macm3/lemma6b1_runs_M5_cert/ray.json is raw output: pass --raw=<root of the choptu` |
| missing package | `.` | `check_numbers.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `hp` | `formula_refit.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `hp` | `mode_qd.py selftest` | 1 | `TypeError: qd_logdet() got an unexpected keyword argument 'control'` |
| missing package | `hp` | `modecount_f64.py --check` | 1 | `ModuleNotFoundError: No module named 'rustkernel'` |
| missing package | `hp` | `tau_map_gain.py check` | 1 | `ModuleNotFoundError: No module named 'hpkernel'` |
| missing package | `.` | `hp/taylor_discs.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `.` | `solver/cauchy/horizon_rule.py check` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver` | `formula.py check` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver` | `formula.py check --file=data/formula_q11_uniform.json --digits=12` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver` | `formula.py check --file=data/formula_q24.json` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/harmony/stokes` | `fit_eps_laws.py selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_chord_arc.py selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_far_poles.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_farend.py selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_farend_w.py selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_geometry.py selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_second_ring.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_second_set.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_second_zero.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_twin_count.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_twin_end.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_twin_near.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_twin_peak.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_amp` | `pade_twin_size.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_conv` | `finite_dd_meeting.py selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/inner_conv` | `mode_hlu.py check` | 1 | `ImportError: cannot import name 'HessenbergCLu' from 'multidouble' (~/Source/venv-1025/lib` |
| missing package | `.` | `solver/lowd_form/pulse_forms.py selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `.` | `solver/lowd_form/scaling.py selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/matter` | `ell_b12rs.py selftest` | 1 | `AttributeError: module 'ellrs' has no attribute 'Block12'` |
| missing package | `.` | `solver/newmath/chain_finite.py check` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/newmath` | `miss_shapes.py check` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/newmath` | `period_all.py check` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/newmath` | `period_every.py check` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/newmath` | `plot_pair_pull.py --check` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| missing package | `solver/proof` | `fit_audit.py --selftest` | 1 | `IndexError: list index out of range` |
| missing package | `solver/proof` | `float64_audit.py --selftest` | 1 | `SELFTEST FAIL` |
| missing package | `solver/rt` | `cone_extrap.py --selftest` | 1 | `ImportError: la: multidouble 5.1 is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip inst` |
| needs a build | `.` | `solver/cauchy/outer_patch.py check --fast` | 1 | `run2/solver/cauchy/outer_fast/target/release/outerfast is not built: cargo build --release` |
| text fixed | `lean/review` | `gen_react.py --check` | 1 | `AssertionError` |
| text fixed | `solver/inner_conv` | `miss_map.py check` | 1 | `IndexError: list index out of range` |
| text fixed | `solver/inner_stokes` | `hf_points.py selftest` | 1 | `KeyError: 'seed'` |
