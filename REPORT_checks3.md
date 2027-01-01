# The failing check commands, sorted by cause (#1326)

## Verdict

- **86 rows failed** on main (82 from before, 4 that came with new work). **18 are resolved and 68 still fail.**
- **Three are real failures:** self-checks that pass in the repository's records and fail on this machine.
  `inner_nb`'s failure here was already recorded in November (raw `I964-rpi5`).
- The largest causes are a missing raw or input file (25 rows) and a missing argument (21 of 23 rows still fail).
- `period_all.py check` and `period_every.py check` pass again. The data was right in both.

Machine: rpi5-ubuntu (aarch64), one process, nice 19, 2 GB. Environment: `out-checks2/venv` (numpy 2.5.4, scipy 1.18.1,
mpmath 1.3.0, numba 0.68.1). Branch `wip/i1326-checks3`, on origin/main.

## By cause

"was prose": no longer read as a command. "now left out": the text now names the input the row needs.

| cause | rows | passes now | was prose | now left out | time limit | still fails |
| :-- | --: | --: | --: | --: | --: | --: |
| missing raw or input file | 25 | 0 | 0 | 0 | 0 | 25 |
| missing package, build or third-party input | 7 | 0 | 0 | 0 | 0 | 7 |
| needs arguments | 23 | 2 | 0 | 0 | 0 | 21 |
| usage line or prose that does not run as written | 18 | 5 | 5 | 4 | 0 | 4 |
| data or machine moved on | 2 | 2 | 0 | 0 | 0 | 0 |
| documented exit 1 | 8 | 0 | 0 | 0 | 0 | 8 |
| real failure | 3 | 0 | 0 | 0 | 0 | 3 |
| all | 86 | 9 | 5 | 4 | 0 | 68 |

- **Raw inputs:** 22 of the 25 rows were run again with their inputs in place. 21 exit 0. `why_two.py check` needs more than 2 GB.
- Not run with inputs: `growth_mp.py check 7` (long, needs `--zero=` from raw), `nk_box_numbers.py check` (run folders on
  macmini-m5-pro), `lemma6b1_cover.py check --tag=_repro` (needs its own runs first).

## Real failures

| check | here | pass bar | recorded |
| :-- | --: | --: | :-- |
| `inner_nb.py check 1 3 5 7`, worst gap over scipy noise | 30 | at most 10 | 3.6, PASS (`logs/inner_nb_check.log`); 30 on this Pi (raw `I964-rpi5`) |
| `ell_orth.py selftest`, P3 spread of det M roots between seeds | 6.7e-6 | over 1e-5 | 4.4e-3, PASS on x86 (raw `I1111-dh170-s2`) |
| `pade_second_zero.py --selftest`, selftest 2, max difference | 1.1e-15 | 0 | identical, OK (notes/PADE_FAR_END.md, run of `I703-mac`) |

1. **`inner_nb`**: the yardstick moves more than the gap. At M 7, ξ 0.2, r₁, the numba to scipy gap is 4.1e3 against scipy's own
   noise of 1.4e2. The committed log has 1.4e3 against 2.0e3. The noise is one difference of two scipy runs. The November
   record found that the gap halves at rtol 1e-13, and reads it as integration noise.
2. **`ell_orth`**: P3 is a control that expects float64 rounding to scatter det M. It scatters less here. P1 and P2 pass.
3. **`pade_second_zero`**: two plants that should be the same number differ at float64 level. Same result without gmpy2. Not traced.

No threshold was changed. None of the three was run on another machine.

## Mended (20 of the 25 allowed)

| rows | what was wrong | now |
| --: | :-- | :-- |
| 9 | usage lines, a missing default, a stored picture's machine line, a selftest's planted line | pass |
| 5 | prose that was read as a command | not read |
| 4 | placeholders that did not run as written | left out, input named |
| 2 | `axi_compare`, `axi_growth` from the root | run, exit 1 as the note says |

`far_inverse.py check` also takes `--states=DIR` now. Its bare row still fails for lack of the states.

## Commits

- 70a4d35a2 period_every: gate the bars on the rows the forms were fitted on
- 950760e78 period_all: accept a table row that holds an older solved value
- 40a175f55 period_every: state where the formula fails, by solution
- 3e6cb3b42 period_all: name the older value the fit uses and what a refit moves
- 7917a3986 notes: say which rows E010s was scored on
- 4e6c73fbc hp: search a planted line in parts_quoted's selftest
- 7fead1f8e matter: redraw the one-strength picture with its stored machine line
- f05250aca checks: give three checks a default or an option for their inputs
- d363c3c54 docs: write usage lines that run as written
- 18935c034 docs: word prose mentions of a check flag so they are not commands
- d6b514b26 docs: give b7_M3's check the stored records its command needs
- e430cf71b data: refresh the table of check commands after the mends

The first five are point 1.

## Commands

| command (from cwd) | exit | decisive line |
| :-- | --: | :-- |
| `check_commands.py run --trees=<worktree>` | 0 | 423 pass, 68 fail, 59 control fired |
| `sort.py`; `--mutate=drop`; `--mutate=twice` (out folder) | 0; 1; 1 | each of the 86 rows has one cause |
| `b7_M3.py check --M=3 --adj=b7_M3_adj_M3_0.00855.json --box=b7_M3_box_M3.json` (solver/proof) | 0 | PASS |
| `... --mutate=nudge` | 1 | FAIL |
| `b7_M3.py check --M=3 --adj=b7_M3_adj_M3_rowswap.json --box=b7_M3_box_M3.json` (solver/proof) | 1 | FAIL |
| `route3_late.py --check $TABLES/tables_K13_J800.json 0.3` (solver/proof) | 0 | PASS |
| `hp/parts_quoted.py --selftest` | 0 | selftest: the planted 1.684955205949 found 1x, 8.46e-11 as 8.46×10⁻¹¹ found 1x, the absent number 0x ... |
| `... --mutate=absent` | 1 | selftest: the planted 1.684955205949 found 0x, 8.46e-11 as 8.46×10⁻¹¹ found 1x, the absent number 0x ... |
| `plot_one_strength.py --check` (solver/matter) | 0 | PASS: 52 points, the stored picture is the same |
| `... --mutate=drop` | 1 | FAIL: 51 points, the stored picture is another one |
| `gen_react.py --check` (lean/review) | 0 | ok: file matches regeneration True; terms read back to the source's R1, R2 and linear in (f, w, a): ... |
| `... --mutate=drop` | 1 | FAIL: file matches regeneration False; terms read back to the source's R1, R2 and linear in (f, w, a ... |
| `series_digits.py --check` (solver) | 0 | gamma: tol 2.31e-09 (exact minimizer, max \|series - data\| on the fit points), tol/10 2.31e-10; rou ... |
| `... --mutate=digit` | 1 | (b) the bound of the printed units is at most tol/10: FAIL |
| `hp/i1153/m_wall.py score --selftest` | 0 | score selftest: 7 of 7 planted values read as planted |
| `... --mutate=widen` | 1 | FAIL c -5.50e-06: F2 near (want inside), F2, weakly (want F2, weakly) |
| `far_inverse.py check --states=$RAW/I89-low-dh370/states/` (solver/inner_conv) | 0 | svmin D 60 rho 0.04: \|F\| 6.3e-16, smallest 1.52e-11 (want \|F\| < 1e-12 and 1.0e-11 to 2.2e-11): o ... |
| `... --mutate=kappa` | 1 | V2c: defect 0.2645 (limit 0.2): FAIL |
| `axi_converge.py - data/axi_converge.csv --check --stored` | 0 | ok stored table |
| `... --mutate=cut` | 1 | FAIL at p = 0.28913807923 the run is black_hole with compactness up to 0.990007 |
| `axi_rates.py fit data/axi_eps0.01_profile.csv data/axi_eps0.01_rates.csv --check` | 0 | ok stored table |
| `... --mutate=sign` | 1 | FAIL psi2: 6 windows with residual <= 0.03, kappa -0.0195 to -0.0146, omega 1.2861 to 1.2903 |
| `... --mutate=delta` | 1 | FAIL psi2: 0 windows with residual <= 0.03, no window fits |
| `axi_thresholds.py table data/axi_families_extrema.csv data/axi_families_thresholds.csv --check` | 0 | ok stored table |
| `... --mutate=swap` | 1 | FAIL eps 0.1: p*/p*(0) 1.0013 (paper 1.0208), u* - u*(0) +0.0108 (paper +0.048) |
| `... --mutate=round` | 1 | FAIL eps 0.1: p*/p*(0) 0.9914 (paper 1.0017), u* - u*(0) +0.0108 (paper +0.011) |
| `axi_compare.py data/axi_eps0.01_envelope.csv eps0.01_per60 0.01 data/axi_compare.svg --check` | 1 | FAIL f2: 0 of 10 published extrema within 15 %, largest difference 77 %; tau 1.82: +0.0902 against + ... |

`$RAW` holds folders of the first raw-data repository, `$TABLES` the tables of raw `I361-sprite`. The data paths are
under `solver/matter/`. `... --mutate=` repeats the command above it. Every `--mutate=` here exits 1 as it should.

Closing checks:

| check | exit | decisive line |
| :-- | --: | :-- |
| `make_doc_index.py write` | 0 | wrote notes/README.md (260 notes) and SOFTWARE.md's folder list |
| `wrap_prose.py --since origin/main` | 0 | 0 of 458 files gained prose lines over 120 since origin/main |
| `proof_status_lint.py` | 0 | proof_status_lint: 0 lines listed, 59 results in the reference |
| `check_links.py` | 0 | 4731 links checked, 0 broken (40 in quoted proposal text, also resolved from the root); 0 ... |
| `make_doc_index.py check` | 0 | check: pass |
| `check_la_sites.py` | 0 | check_la_sites: 408 files (380 under solver/proof, 28 outside it), 3638 sites, 3638 exempt ... |
| `check_csv_makers.py` | 0 | 1471 tracked CSVs: 1371 named by a script, 178 covered by the registry (79 by both), 157 r ... |
| `relations.py check` | 0 | 223 relations: PASS. No list of graphs found: only the form of their identifiers is checke ... |
| `check_numbers.py` | 0 | 3326 of 3326 checks pass |
| `check_numbers.py --selftest` | 0 | selftest: 0 items differ from the natural run when every check starts at 100 digits |
| `check_commands.py selftest` | 0 | selftest: 0 failures |
| `check_commands.py selftest --mutate=noinline` | 1 | selftest: 3 failures (mutate=noinline) |

## Not done

- 68 rows still fail. Most need raw data or arguments that the collector cannot fill in.
- `algfit.py check` and `rt_low.py check` are words in prose, still read as commands.
- Long and heavy commands were left out. 20 rows hit the time limit and 1 the memory limit.

## Wrong in the notes or the repository (not changed)

- proof/B_tail_M7.md line 196 says the compiled backend's checks passed on both rpi5 and win2. Raw `I964-rpi5` records
  `inner_nb_check` failing on rpi5 with ratio 30. Line 658 quotes 3.6 without naming the machine.
- notes/RT_FORMULATION.md 9.2 has error 47 for GCR with f64 solves. The command quoted for it now gives 9.88e-12 (still fails).
- GAMMA.md cites `growth_mp.py check 7` without the `--zero=` file it needs.
- `b5_label.py check --mutate=Ct2` and `--mutate=scale` print "a check must FAIL: caught" and exit 0.
- FINDINGS.md and findings.csv F1250 and F1315 still quote the old period claim.

## Environment

`~/Source/venv-choptuik` no longer imports numpy: its packages are for Python 3.13 and its interpreter is now 3.14.

## Relations

No row of `relations.csv` is confirmed, sharpened or refuted, and none is added.

## Proposed findings row (status: measured)

[measured] Of 86 failing rows in data/check_commands.csv (2027-01-01, rpi5), 18 are resolved and 68 fail: 25 lack a raw or input file (21 of 22 rerun with it exit 0), 21 lack arguments. Three self-checks fail on aarch64 and pass in their records: inner_nb 30 (bar 10, known from #964), ell_orth 6.7e-6 (bar >1e-5), pade_second_zero 1.1e-15 (bar 0).

## Proposed issue comment

The failing rows of `data/check_commands.csv` are sorted by cause. Of 86, 18 are resolved and 68 still fail: 25 for a
missing raw or input file, 21 for a missing argument. Three self-checks fail on the Pi (aarch64) and pass in their
records: `inner_nb.py check` (30, bar 10, already seen in #964), `ell_orth.py selftest` (6.7e-6, bar over 1e-5) and
`pade_second_zero.py --selftest` (1.1e-15, bar 0). `period_all.py check` and `period_every.py check` pass again.
