# The check commands the first run found broken (#1326)

**Verdict: the five points are done, and `data/check_commands.csv` goes from 355 to 401 passes (127 to 84 fails).
Two checks that once passed now fail on main (`period_all.py check`, `period_every.py check`) and are not fixed here.**

| rows in the table | main | branch |
|---|---|---|
| pass | 355 | 401 |
| fail | 127 | 84 |
| control fired | 59 | 59 |
| control silent | 2 | 2 |
| cannot run as written | 9 | 9 |
| missing package | 2 | 3 |
| not run here (time or memory) | 19 | 21 |
| left out | 207 | 214 |
| total | 780 | 793 |

The issue number in the task, #1326, is an open issue on another subject (a second echoing solution near Δ 1.496).
It is left out of the commit titles.

## Commits (branch `wip/i1326-checks2`, from `f46528b12`)

| commit | title |
|---|---|
| `c981cdd6f` | lean: bring the must-fail generators up to their sources |
| `a8e711c01` | notes: name no session or session role |
| `bd0b92831` | notes: give check commands their arguments |
| `57a169105` | notes: rewrap the paragraphs around the completed commands |
| `66ec5f85c` | data: record the check commands after the fixes |
| `896642fbe` | data: rerun the check rows that still failed |

`57a169105` exists because `bd0b92831` was pushed with four lines over 120 characters.
`main` is 65 commits ahead of the base. `git merge-tree` reports no conflict.

Raw logs: raw2 folder `I1326-rpi5-checks2`, commit `928b201`.
The session-name scripts (`r1/reword.py`, `r4/numbers_same.py`) stay on the machine.

## 1. Must-fail generators

| command | before | after | control: last line of the file dropped |
|---|---|---|---|
| `review/make_mustfail_leanmap.py --check` | exit 1 | exit 0 | exit 1 |
| `review/make_mustfail_leanreal.py --check` | exit 1 | exit 0 | exit 1 |

- `leanmap`: the file was not older than its source. `Axioms_leanmap.lean` had a hand-added block of four names that the
  generator did not write. The generator writes it now, and the file is byte-identical.
- `leanreal`: four theorems had been added (`floor5`, `omega_gap45`, `control_gap45_not`, `yBudget45_pos`).
  `Axioms_leanreal.lean` goes from 220 to 224 prints, `MustFail_leanreal_3.lean` from 40 to 44 errors.
- Those four were already covered by the `leanbox5` review files, which is why CI was green on main. The new copies
  cover them a second time.

**CI has to confirm** (no Lean here):

1. `review/Axioms_leanreal.lean` compiles and prints only `propext`, `Classical.choice`, `Quot.sound`.
2. `review/MustFail_leanreal_3.lean` fails with exactly 44 errors, none for an unknown name.
3. `review/ci_review.py` exits 0. Its rule for naming breaks, applied to the four new names from the sources, passes
   (`r4/coverage_static.py`: exit 0, with `--mutate=ns` exit 1).

## 3. Rows that failed on an old multidouble

multidouble 10.8.0 was built into a private venv. The version is pinned in `requirements-dd.txt`, not
`requirements.txt`. 32 of the 37 rows pass.

| row that does not pass | exit | decisive line |
|---|---|---|
| `hp/modecount_f64.py --check` | 1 | missing package: rustkernel |
| `hp/tau_map_gain.py check` | 1 | missing package: hpkernel |
| `solver/inner_amp/pade_second_zero.py --selftest` | 1 | selftest 2 differs by 1.1e-15, its criterion is `d == 0` |
| `solver/newmath/period_all.py check` | 1 | `1 FAILED`: solution 4 at D 20, 2.7020757885 against 2.702078779315 |
| `solver/newmath/period_every.py check` | 1 | `6 FAILED`: e.g. E100 2.41% against a bar of 0.1% |

- `period_all.py check` passed at `08a3c31db`. It fails since `d95382f1c` (bisected).
- `period_every.py check` passed at `808e8e6df`. It fails since `8fdfcb58a` (bisected).
- Neither is run by CI.

Two of the 32 needed more than the table runner gives:

| command | exit | time | note |
|---|---|---|---|
| `check_numbers.py --selftest` | 0 | 448 s | over the runner's 300 s, so the table says time limit |
| `ell_b12rs.py selftest` | 0 | 18 s | after building `ellrs`; `--mutate=harm` and `nolam` exit 1 |

`hp/solution_sheets.py check` (not one of the 37) also hits the 300 s limit in the table. Alone it exits 0 in 616 s.

## 4. The 26 rows with missing inputs (`r2/point4.tsv`)

| where the input is | rows |
|---|---|
| first raw repository | 19 |
| second raw repository | 1 |
| both | 1 |
| this repository | 2 |
| not needed (the documented step before writes it) | 1 |
| nowhere | 2 |

**Nowhere:** both are published third-party documents, which the raw repositories do not take.

- `hp/published_table3.py --check` reads `PAPER.txt`, the text of arXiv:2602.10185.
- `solver/newmath/size_curves.py --b18 --gbh --check` reads the PDFs of arXiv 1807.10342 and 2404.15839.

**Confirmed by running:**

| command | exit |
|---|---|
| `lemma6b1_cover_M.py check` at M 3, with `--h=1.1e-9 --tag=_cert --x=P` | 0, PASS |
| the same at M 5 with the raw run folder | 0, PASS |
| the same with `--mutate=droprow:0` | 3 |
| `b3_chain_check.py check` on files taken from raw `origin/main` | 0, 0 mismatches, 3 waived |
| `lowd_law/part2.py selftest` with `LOWD_TABLE` | 0 |

- The `R2` failure of `b3_chain_check.py` in the first run came from the missing `--raw`. It is not a finding.
- The shared first-repository clone's checkout is far behind its `origin/main`, so `--raw=` on that clone fails with
  `FileNotFoundError`.
- `growth_mp.py check 7` was not run: the stored log gives 2248 s, over the limit. Its zero is
  `I1326-sprite-m7rates/roots/zero7.json`.

## 5. The 47 commands quoted without arguments (`r3/list47_status.tsv`)

| outcome | rows |
|---|---|
| arguments added in the note | 9 |
| no change: the same note already writes the full command | 12 |
| no note to mend: quoted in a docstring whose usage lines give the form | 18 |
| left: over the limits (`box_code_review.py`, `review_points_89.py`) | 2 |
| left: input not stored (`mode_box.py`, `far_weighted_defect.py`) | 2 |
| left: the note names no inputs (`nk_box_record.py`) | 1 |
| left: the docstring gives no arguments (`faulty_copies_89.py`) | 1 |
| left: needs a built program (`axi_tests.py`) | 1 |
| not a command, a formula in backticks (`jarc_cert.py`) | 1 |

The nine, each run with the arguments now written (`r3/run.tsv`):

| command | exit | control | remark |
|---|---|---|---|
| `axi_growth.py check` | 1 | 1 | as its note says, 5 of 8 agree; the control leaves 0 of 8 |
| `held_fit.py check` | 1 | 1 | not run: both exits are the missing hpkernel |
| `log_chain.py check` | 0 | 1 | |
| `complex_imag.py check` | 0 | 0 | check mode has no pass bar |
| `complex_imag_dd.py check` | 0 | 0 | check mode has no pass bar |
| `cone_match.py check` | 0 | 1 | |
| `ball_slice.py check` | 0 | 1, 1 | state `M41_J1100`; with `M33_J1000` it fails |
| `ell_fastm.py check` | 0 | 1 | |
| `ell_fastdd.py check --hybrid=1` | 0 | 1 | 965 s |

For `complex_imag*.py` the `--mutate=coupling` run moves a null residual from 1.6e-9 to 2.4e-2 (`_dd`: from 1.0e-20
to 2.0e-2), but still exits 0. Their controls belong to the `count` mode.

## 6. Session names

105 files, 340 lines added and 338 removed.
The numbers on the changed lines are the same before and after in all 105 files, with the session names taken out
(`r4/numbers_same.py`: exit 0, with `--mutate=digit` exit 1). That no claim changed rests on reading the diff.

One mention is left in the merged tree: `notes/CASCADE.md:21` (a session name before "rate 1"),
added on `main` after the base.

## Closing checks (`r4/final.sh`)

`make_doc_index.py write` and `check`, `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`check_la_sites.py`, `check_csv_makers.py`, `relations.py check` and `check_numbers.py` all exit 0.
`check_commands.py selftest` exits 0, with `--mutate=noinline` exit 1. No CSV was added.

## Not done

- No `hpkernel` or `rustkernel` rows: neither was built.
- No Lean build.
- `period_all.py`, `period_every.py` and `pade_second_zero.py` are not mended.
- `growth_mp.py check 7` was not run.
- 84 rows still say fail (`r5/still_fail.tsv`). By the first run's classes:

| class | rows |
|---|---|
| cannot run as written | 33 |
| missing input | 26 |
| documented exit 1 | 9 |
| collector error | 7 |
| missing package | 3 |
| machine-dependent | 2 |
| text fixed (`gen_react.py --check`, the old docstring form) | 1 |
| needs a build | 1 |
| new texts: `axi_growth.py check` (as its note says), `flow_period.py selftest` (needs the built binary) | 2 |

## Wrong in the repository, reported and not edited

1. `lean/README.md` 477-478 has the old counts:

```diff
-... Axioms_leanreal.lean            # #1329 rows 64-66: propext, Classical.choice, Quot.sound (220 theorems)
+... Axioms_leanreal.lean            # #1329 rows 64-66: propext, Classical.choice, Quot.sound (224 theorems)
-... # #1329: must fail (75, 24, 40, 56, 40, 29 errors; 220 wrong_ copies)
+... # #1329: must fail (75, 24, 44, 56, 40, 29 errors; 224 wrong_ copies)
```

2. `GAMMA.md:545` quotes a command that cannot run: the default zero file is not stored.

```diff
-- `growth_mp.py check 7` passes at 192 bits (order 120): ...
+- `growth_mp.py check 7 --zero=<raw>/I1326-sprite-m7rates/roots/zero7.json --prec=192 --p=120` passes: ...
```

3. `notes/FIRST_ORDER.md:418` says the M = 7 zero is not known. `GAMMA.md` says it is solved.
4. `reproduce_readme.py` (about lines 216-223 and 1104) still writes session words, which its next run puts into
   `notes/REPRODUCTION.md`.
5. `lemma6b1_cover_M.py check` and `check --M=3` as quoted exit 3: the certificate needs `--h`, `--tag` and `--x`.

## Relations

No row of `relations.csv` is confirmed, sharpened or refuted, and none is added.

## Proposed findings row (status: measured)

> Two checks that passed now fail on main: period_all.py check since d95382f1c and period_every.py check since
> 8fdfcb58a; CI runs neither. GAMMA.md quotes growth_mp.py check 7 without the --zero file it needs (raw
> I1326-sprite-m7rates).

## Proposed issue comment

> Check commands, second pass: 401 of 793 rows pass (355 of 780 before). Branch `wip/i1326-checks2`, raw2
> `I1326-rpi5-checks2`. CI has to confirm the Lean review files (44 errors in `MustFail_leanreal_3`).
> Open: `period_all.py check` and `period_every.py check` fail since `d95382f1c` and `8fdfcb58a`.
