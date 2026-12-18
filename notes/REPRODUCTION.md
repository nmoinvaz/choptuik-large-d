# Reproduction test of the README's commands

A clean-room pass over every command `README.md` quotes, as an outside reader would make it: a fresh clone, the README,
and SETUP.md's steps. For each command it asks three things: does it run as written, from the directory the README
states? Do the files it names exist? Does it print the number the text quotes, to the quoted digits? A command that
fails is a finding. Nothing here fixes the README: its fixes are proposals for its owner (below). Issue #349.

This is the record of the run of 2026-12-02 and 03. It replaces the record of 2026-10-21 (a fresh clone at 78de00b, 75
runs of 71 commands from the README, PROOF.md, proof/A_certify.md, proof/A_review.md, GAMMA.md and matter/*.md), which
stays in git history; this run covers `README.md` only. The tool is `reproduce_readme.py` at the repository root. It
lists every command with its README line, its directory and the numbers the text quotes for it (read from the README at
run time, so a changed number in a copy of the README changes the expectation), runs each one with a time limit, and
compares.

## What ran, where, and on which commit

| pass | date | machine | commit it ran on | rows | OK | FAIL | NOT RUN |
|---|---|---|---|---|---|---|---|
| dh170's | 2026-11-22 | dh170 (Fedora 45, 8 threads, 31 GB), 2 threads at nice 19 | README of d7d54ccf; `reproduce_readme.py` from wip/i349-reproduction 8a0c35b1..7a97da03 | 111 | 68 | 32 | 11 |
| the clean clone | 2026-12-03 01:12 to 03:47 UTC | dh610 (Fedora 45, i7-12700, 20 threads, 62 GB; load 10 to 13), 2 threads at nice 19 | fresh clone of main **5617cb05**, in 7 parts by README section | 110 | **70** | **29** | **11** |
| after the fixes | 2026-12-03 | dh610 | each fixed row rerun on a clean clone of wip/old-tasks-5, merged as main be4ba310 | 110 | **81** | **18** | **11** |
| this record | 2026-12-03 04:22 to 04:48 UTC | dh610 | wip/i349-record at 87792195 (script, two code fixes, this note; since rebased as wip/i349-record2): the 30 rows that were not OK, rerun with `--only` | 112 | **83** | **17** | **12** |
| the pinned tree | 2026-12-03 05:03 to 05:09 UTC | dh610 | wip/i349-record2 at 5a2a22e6 (rebased on main df4d2577): `export_delta_all_verify` alone, against the raw tree of `hp/pinned_raw.sh` | 112 | **83** | **17** | **12** |

- The clean clone follows SETUP.md as written: `uv python install 3.14`, `uv venv --seed --python 3.14 .venv`,
  `uv pip install -r requirements.txt` (Python 3.14.10, numpy 2.5.4, scipy 1.18.1, mpmath 1.3.0, sympy 1.14.0,
  python-flint 0.9.0 with FLINT 3.6.0, maturin 1.16.0), the raw-data clone beside it (9.1 GiB, 7 min 53 s here). No
  `pip install .`, no cargo, no `hp/build.sh`.
- Rows that need `hpkernel` ran in a second pass with an existing build's interpreter, import only, installing nothing:
  `choptuik-large-d-967` at main d96a09a1 (2026-11-18), 940 commits behind main, so those verdicts are for that kernel.
- The record pass reran only the 30 rows that were FAIL or NOT RUN, and kept the verdicts of the 81 OK rows from the
  pass on the fixed branch (main be4ba310, whose code the new commits do not touch except the two below). It also ran
  the two rows added to the script since: `formula_exact` (OK) and `ladder_fit` (NOT RUN). `largeD_linear_poisson` was
  not rerun (60 min).
- The last pass reran `export_delta_all_verify` alone, after the script gained an adapted rerun for it. The quoted
  command is still FAIL. The adapted rerun on the pinned tree is OK, so the counts of the table do not move. Of the 17
  FAIL rows, 6 pass in an adapted rerun (`arg_crossing`, `cmp_ecker`, `export_delta_all_verify`, `lowD_formula`,
  `singularity_type`, `track_c`): the README's words are what fails.
- The controls (`reproduce_readme.py --control`, on this branch, rerun on 5a2a22e6): a planted number in a scratch copy
  of the README flags its row and no other (`lowD_max`, `values_table`, `formula_exact`), a changed command flags its
  row as STALE, a command that exits 1 and a missing named file flag, and the unplanted rows are OK: PASSED, logs in the
  raw folder `I349-dh610/record/` (`control/`, `control2/`). `--links` finds 0 broken links (16 footnotes defined, 16
  referenced); `--coverage` finds no code span that looks like a command and has no row, and 1 file name not found
  anywhere, `_J1000_phys.json` (README line 1602, an abbreviation).

## The commits

Code fixes found by this run, one per cause, each rerun OK by `reproduce_readme.py` on a clean clone of the branch:

| commit on main | cause | rows now OK |
|---|---|---|
| 5de88a6d | `NameError: pd` in `formula_all.py`'s `main()` since 90eeef5c | `formula_all` |
| 8f1609c2 | `formula_zoo`, `data_all`, `data_best`, `final_fit` read their data by a working-directory name (and fell back to an empty table); `plot_extrapolation`'s default output was outside the checkout | `rational_fit`, `plot_extrapolation`, `data_all` |
| d03591bb, f0104e34, 75a28fca | `plot_echo`, `plot_solver_limits`, `plot_wave_family` required a `raw` argument the README does not quote | those three |
| 5c9d9b05, 8978c744 | `plot_dropoffs` needed a folder and `track_c_fold` its `run` subcommand | those two |
| be4ba310 | `reproduce.py` held out every point above D 45, not 45 < D <= 61.03 as its section says: 3.2e-12 on 813 points against the bar 3e-12; with the cap 7.4e-13 on 471 | `reproduce_sh_hp`, `reproduce_sh_full_hp` |
| 14b6b1d1, 91de1e09 | SETUP.md's raw-clone size (9.1 GiB, with a sparse recipe); footnote definitions in the files that cite them | |
| df4d2577 | `export_delta_all.py` found its states with an unsorted glob and took the first of two byte-identical states in a tie (`T140-win/pilot_d6` and `chain_d6`, D 74 and 75), so two labels of `delta_fits.csv` followed the filesystem's directory order; the glob is sorted and the two committed labels read `chain_d6` (no number changes) | `export_delta_all_verify`, on the pinned tree |

In this step (wip/i349-record2): `reproduce_readme.py` imported and updated to the README (the control's plant targets,
`--only`, rows for `formula_all.py --exact` and `hp/ladder_fit.py`); `formula_cut.py` judges its check (1) on the tables
the series was fitted to (the stored data_commit 437b82a5: 3.47 sigma on 1214 points) and reports the 30 points the
current tables added or moved, not judged (largest 521 sigma, 5.2e-13 absolute, at D 6.25, where the 2026-11-14 M 64
relayouts made the row resolved with err 1e-15), so `formula_cut` is OK; `singularity_type.py planted --clean` judges
the isolated plants only (exit 0; exit 1 under `--mutate=move`; the default is unchanged).

## What still fails, and whose it is

17 FAIL rows on this branch. None needs a code change: each is README text, a number or a command that lacks what it
reads.

| rows | cause | whose |
|---|---|---|
| `export_delta_all_verify` | the README's `--verify` reads the raw clone as it is now, where later states (I966's and I903's chains) move the chain_fit backbone, so `--verify` exits 1 and a rebuild changes 24 pinned numbers (`check_numbers.py` 2303 of 2327); this is #1097, decided on 2026-12-18 for the pin (item 8 below), and the committed tables are built from the raw tree of `hp/pinned_raw.sh`, a worktree at a4f16c63 with the later folders overlaid, against which `export_delta_all.py ../../raw-pinned --verify` exits 0 (2539 of 2539 rows equal their sources) and a rebuild into a scratch copy of `hp/data` equals `delta_all.csv`, `delta_fits.csv` and `delta_series.csv` byte for byte, so none of the 24 pins moves (2327 of 2327). | README: quote `pinned_raw.sh` as the recipe (item 8) |
| `cmp_ecker`, `lowD_formula` | the README quotes the commands without the clone of Ecker et al.'s data they read. With `git clone --depth 1 https://github.com/EckerChristian/CriticalSpacetimeCrystal ecc` (0.5 GB on disk) beside the checkout and its path as the argument, `cmp_ecker.py` and `lowD_formula.py` exit 0 and print every number the README quotes (cmp_ecker's -1.66e-4, 2.7e-7, 5e-4; all nine coefficients of Delta and seven of gamma) | README: the clone step |
| `track_c`, `arg_crossing` | quoted without their subcommand or argument. `cd hp && python3 track_c.py real` and `cd solver/inner_amp && python3 arg_crossing.py scan13b` exit 0 and print the quoted numbers | README: the full command |
| `singularity_type` | `planted` exits 1 by its registered criteria: its contaminated plants miss the 10% bar (its docstring records it). `planted --clean` exits 0 | README: quote `--clean` |
| `gamma_dd`, `modecount_test`, `gamma_m48_gap`, `amp_flint_par`, `hier_schur` | tools the README names as the source of a number; they need inputs (a state file, M and A and wf, a path) and print usage when run bare | README: say they are tools whose usage is in their docstring, or quote one runnable example |
| `reproduce_sh`, `reproduce_sh_full` | in the clean venv (no hpkernel) they run 13 and 14 checks, 12 and 13 pass, 0 fail, 1 skipped; the README's 14 and 15 count the kernel check. With a kernel (`reproduce_sh_hp`, `reproduce_sh_full_hp`) they are OK | README: "14 with hpkernel built, 13 without" |
| `gamma_compare`, `pert_check3`, `planted_dinf` | quoted numbers: (1.6 +- 2.2)e-6 against the printed +1.57e-6 +- 2.4e-6; "10^-180 in every harmonic through j = 11" against 1.3e-180 at j = 1 rising to 2.1e-178 at j = 11; 0.79 to 0.88e-8 against 8.40, 8.41, 9.36, 8.40, 8.55, 8.44 x 10^-9 (on dh170 and dh610 alike) | README numbers; `planted_dinf`'s committed log `hp/data/planted_dinf.log` (7.85e-9 in its T1, which `check_numbers.py` reads) has to be refreshed with it, and whether the correction "applied above" moves is open |
| `files_named` | 125 file names in code spans: 94 exist as written, 29 are written without their path, 1 is a pattern, 1 is an abbreviation (`_J1000_phys.json`) | README: full paths (list below) |

NOT RUN (12): `fixed_point`, `fixed_point_M`, `validated_int`, `krawczyk`, `ladder_fit` (named as code, no invocation or
number quoted), `amp_flint` (the legacy basis, serial, hours), `states_module` (a module), `pip_install`, `cargo_test`,
`build_sh_main` (no builds on this pass), `test_bindings` (none of the 10 builds on dh610 has `rustkernel`),
`largeD_linear_poisson` (not finished in 60 min; its first line, `x 0.5 k 30 ... rel 1.0e-19`, is the README's "within
10^-19").

## Proposed README text (for its owner; only the README's owner edits it)

1. **Ecker data** (lines 423 and 641): "Their published data, a shallow clone of
   github.com/EckerChristian/CriticalSpacetimeCrystal (0.5 GB) beside the checkout:
   `git clone --depth 1 https://github.com/EckerChristian/CriticalSpacetimeCrystal ../ecc`, are read by `python3 hp/lowD_formula.py ../ecc`
   and `python3 hp/compare/cmp_ecker.py ../ecc`." (Both take the clone's path as their argument; run from the repository
   root the path is `../ecc`.)
2. **`track_c`** (line 547): `cd hp && python3 track_c.py real`. **`arg_crossing`** (line 1594):
   `cd solver/inner_amp && python3 arg_crossing.py scan13b`.
3. **`singularity_type`** (line 2015): "(`hp/singularity_type.py planted --clean`, which judges the isolated plants; the
   default also judges the contaminated ones and exits 1, as its docstring records)".
4. **`reproduce.sh`** (lines 2183 and 2192): "14 checks with hpkernel built, 13 without; `--full` adds the Proposition 4
   check: 15 and 14".
5. **`gamma_compare`**: "(1.6 +- 2.4)×10⁻⁶". **`pert_check3`**: "10⁻¹⁷⁸ through j = 11 (1.3×10⁻¹⁸⁰ at j = 1)".
   **`planted_dinf`**: "0.84 to 0.94×10⁻⁸" together with a refreshed `hp/data/planted_dinf.log`.
6. **Tools** (`gamma_dd`, `modecount_test`, `gamma_m48_gap`, `amp_flint_par`, `hier.py --schur`): a sentence that they
   need inputs and give each one's usage line: `gamma_dd.py out.jsonl STATE.npz ...`, `modecount_test.py STATE.npz`,
   `gamma_m48_gap.py solve|analyze|qd|lam ...`, `amp_flint_par.py wf K J [prec_bits] [--procs N] [--fit phys ...]`,
   `hier.py M A wf [--fixA] [--x=...] ...`.
7. **File names written without their path** (29): `amp_flint.py`, `amp_series.py`, `arg_crossing.py`, `harm_pred.py`,
   `zero_selection.py` and `data/sigF_w1.0000_K15_J750_phys.json` (solver/inner_amp/); `euler_late.py`, `kcheck.py`,
   `switch2.py` (solver/largeD_prop4/); `expand_pert.py`, `pert_check.py`, `pert_check2.py`, `rw_map.py`
   (solver/inner_pert/; `pert.py` is there and in solver/harmony/larson_penston/); `fixed_point.py`, `fixed_point_M.py`,
   `krawczyk.py`, `validated_int.py` (solver/proof/); the folders `scan15phys/` to `scan25phys/` (six), `scan29J1000/`
   and `scan31J1000/` (solver/inner_amp/); `I200-mac/identity_check.py`, `I1087-mm5/` and `T76/` (the raw-data
   repository).
8. **`export_delta_all.py --verify`** (line 526): `bash hp/pinned_raw.sh ../choptuik-large-d-raw ../raw-pinned` (a 2.0
   GB worktree, 14 s here) and then `cd hp && python3 export_delta_all.py ../../raw-pinned --verify`. The pinned tree is
   the permanent recipe (#1097, the coordinator's decision of 2026-12-18): the chain_fit backbone stays on #603's run
   below the fold, and the backbone that follows the ks chains is not built. No row of `delta_all.csv` is a chain_fit
   row since f9710ef1, and the backbone still feeds `delta_replaced.csv` and the inputs of `delta_series.csv`. On
   2026-12-18 the tree at raw origin/main 891c24e43 (46 overlays) gave `--verify` exit 0 (2545 of 2545 rows equal their
   sources), its control `--mutate=direct` exit 1 (2543 of 2545), and `--lam_screen` exit 0 (344 of 344 backbone
   states).

## Where each row was run

`reproduce_readme.py --list` prints every row with its README line, directory, command, the files it names and the
numbers it quotes. Rows that regenerate a file regenerate it in the throwaway checkout and the table says whether it
equals the committed one: `plot_delta`, `plot_physics`, `plot_lowD_limits`, `plot_lowD_logslope`, `export_delta_all`,
`plot_echo`, `plot_solver_limits`, `plot_dropoffs`, `plot_extrapolation` and the two figure rows of Large D differ from
the committed copies by a few lines (stale figures or a last digit; none changed here).

## How to rerun

```sh
# a fresh clone and the venv as SETUP.md says; the raw clone and, for three rows, Ecker's data and the pinned raw tree, beside it:
git clone https://github.com/nmoinvaz/choptuik-large-d && cd choptuik-large-d
git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw                       # 9.1 GiB
git clone --depth 1 https://github.com/EckerChristian/CriticalSpacetimeCrystal ../ecc                    # 0.5 GB, data only
bash hp/pinned_raw.sh ../choptuik-large-d-raw ../raw-pinned                    # 2.0 GB, the raw tree the Delta tables are built from (#1097, item 8)
git clone . ../choptuik-run && touch ../choptuik-run/.i349_run_tree     # the throwaway tree each row runs in
python3 reproduce_readme.py --list | head -3          # rows, stale spans, lost locators
python3 reproduce_readme.py --links; python3 reproduce_readme.py --coverage
python3 reproduce_readme.py --control --tree ../choptuik-run --out out/control    # exit 0: a planted number flags only its row
python3 reproduce_readme.py --tree ../choptuik-run --out out/pass1 --only ID,ID   # a part; --limit SECONDS, --cap HOURS
python3 reproduce_readme.py --tree ../choptuik-run --out out/pass2 --python /path/to/an/existing/build/python \
    --pass2 out/pass1/results.jsonl --only ID,ID                                  # the rows that need hpkernel, import only
python3 reproduce_readme.py --merge out/pass1 out/pass2 --compact                 # the table by README section
```

The throwaway tree is restored by `git checkout` and `git clean` after every row, and only a tree marked
`.i349_run_tree` is. The raw output of this run, the predictions written before each part, the logs and the scripts are
in the raw-data repository, `I349-dh610/` (and `I349-dh170/` for the pass of 2026-11-22).

## The merged table

Verdicts by README section: "on main" is the clean clone of 5617cb05, "now" the latest verdict, "basis" the stage that
gave it (main: the clean clone; fixes: the rerun on the fixed branch; record: this step's reruns). The verdict is for
the command as the README quotes it; `// adapted` gives the row's rerun with what the README leaves out.

### Whole README

| id | README | on main | now | basis | wall | note |
|---|---|---|---|---|---|---|
| `files_named` |  | FAIL | **FAIL** | record | 0 s | 125 file names in code spans: 94 exist as written, 29 found elsewhere in the repository or the raw clone, 1 patterns, 1 not found / I1087-mm5/ -> raw  |

### Main results

| id | README | on main | now | basis | wall | note |
|---|---|---|---|---|---|---|
| `largeD_formal_check` | 158 | OK | **OK** | main | 10 s |  |
| `largeD_transport_sympy` | 160 | OK | **OK** | main | 4 s |  |
| `heat_form` | 164 | OK | **OK** | main | 1 s |  |
| `fixed_point` | 167 | NOT RUN | **NOT RUN** | record |  | named as the code of certified lemmas; the README quotes no invocation and no number (PROOF.md and proof/A_certify.md hold the commands: out of scope) |
| `fixed_point_M` | 167 | NOT RUN | **NOT RUN** | record |  | named as the code of certified lemmas; the README quotes no invocation and no number (PROOF.md and proof/A_certify.md hold the commands: out of scope) |
| `krawczyk` | 167 | NOT RUN | **NOT RUN** | record |  | named as the code of certified lemmas; the README quotes no invocation and no number (PROOF.md and proof/A_certify.md hold the commands: out of scope) |
| `validated_int` | 167 | NOT RUN | **NOT RUN** | record |  | named as the code of certified lemmas; the README quotes no invocation and no number (PROOF.md and proof/A_certify.md hold the commands: out of scope) |
| `fast_eigenvalues` | 176 | OK | **OK** | main | 1 s |  |

### Results

| id | README | on main | now | basis | wall | note |
|---|---|---|---|---|---|---|
| `plot_delta` | 214 | OK | **OK** | main | 1 s | regenerated, not as committed: solver/delta.svg differs: 7 2 lines +/- |
| `plot_echo` | 219 | FAIL | **OK** | fixes | 1 s | regenerated, not as committed: hp/echo_shapes.svg differs: 1 1 lines +/-; hp/data/echo_shapes.csv differs: 1 1 lines +/- |
| `formula_all` | 267 | FAIL | **OK** | fixes | 1 s |  |
| `rational_fit` | 267 | FAIL | **OK** | fixes | 5 s |  |
| `formula_exact` | 279 | (new row) | **OK** | record | 5 s |  |
| `formula_cut_fit` | 301 | OK | **OK** | main | 35 s |  |
| `formula_cut` | 305 | FAIL | **OK** | record | 13 s |  |
| `gamma_dd` | 345 | FAIL | **FAIL** | record | 2 s | exit 1 |
| `gamma_m48_gap` | 349 | FAIL | **FAIL** | record | 1 s | exit 1 |
| `gamma_compare` | 353 | FAIL | **FAIL** | record | 2 s | lambda-2 by powers: not printed: 2.2×10⁻⁶ (nearest printed 0.0000021, 1 digits agree) |
| `plot_extrapolation` | 387 | FAIL | **OK** | fixes | 1 s | regenerated, not as committed: solver/extrapolation.svg differs: 8 8 lines +/- |
| `lowD_max` | 396 | OK | **OK** | main | 1 s |  |
| `export_lowD` | 412 | OK | **OK** | main | 1 s |  |
| `export_dd` | 413 | OK | **OK** | main | 1 s |  |
| `plot_lowD_values` | 413 | OK | **OK** | main | 1 s |  |
| `lowD_formula` | 423 | FAIL | **FAIL** | record | 1 s | exit 1; delta poly: not printed: 1.752403 (nearest printed 2, 0 digits agree); 2.486429 (nearest printed 2, 1 digits agree); 8.257623 (nearest printed // adapted `python3 lowD_formula.py ../ecc` from hp/: OK |
| `plot_lowD_limits` | 445 | OK | **OK** | main | 1 s | regenerated, not as committed: hp/lowD_limits.svg differs: 1 1 lines +/- |
| `lowD_logslope` | 463 | OK | **OK** | main | 1 s |  |
| `plot_lowD_logslope` | 463 | OK | **OK** | main | 1 s | regenerated, not as committed: hp/lowD_logslope.svg differs: 9 6 lines +/- |
| `export_delta_all` | 526 | OK | **OK** | main | 4 s | regenerated, not as committed: hp/data/delta_all.csv differs: 185 266 lines +/- |
| `export_delta_all_verify` | 526 | FAIL | **FAIL** | record | 11 s | exit 1 // adapted `python3 export_delta_all.py ../raw-pinned --verify` from hp/: OK |
| `values_table` | 541 | OK | **OK** | main | 1 s |  |
| `track_c` | 547 | FAIL | **FAIL** | record | 1 s | exit 1; series: not printed: 1.684955205950 (nearest printed 2, 1 digits agree); 8.1×10⁻¹¹ (nearest printed -, 0 digits agree); 1.678171015417 (neares // adapted `python3 track_c.py real` from hp/: OK |
| `plot_physics` | 561 | OK | **OK** | main | 1 s | regenerated, not as committed: solver/physics.svg differs: 1 1 lines +/- |
| `modecount_test` | 583 | FAIL | **FAIL** | record | 2 s | exit 1 |
| `dd_D5` | 635 | OK | **OK** | main | 80 s |  |
| `data_all` | 638 | FAIL | **OK** | fixes | 1 s |  |
| `cmp_ecker` | 641 | FAIL | **FAIL** | record | 1 s | exit 1; moves: not printed: -1.66×10⁻⁴ (nearest printed -, 0 digits agree); offset: not printed: 2.7×10⁻⁷ (nearest printed -, 0 digits agree); 5×10⁻⁴  // adapted `python3 cmp_ecker.py ../ecc` from hp/compare/: OK |
| `identity_check` | 668 | OK | **OK** | main | 2 s |  |
| `eeg20` | 721 | OK | **OK** | main | 2 s |  |
| `maxc` | 721 | OK | **OK** | main | 2 s |  |
| `tilt` | 721 | OK | **OK** | main | 1 s |  |

### How the points are computed

| id | README | on main | now | basis | wall | note |
|---|---|---|---|---|---|---|
| `plot_solver_limits` | 738 | FAIL | **OK** | fixes | 1 s | regenerated, not as committed: hp/solver_limits.svg differs: 9 9 lines +/- |

### Validation and controls

| id | README | on main | now | basis | wall | note |
|---|---|---|---|---|---|---|
| `rv2_noise` | 767 | OK | **OK** | main | 1 s |  |
| `dd_fits_clean` | 778 | OK | **OK** | main | 268 s |  |
| `dd_fits_10_375` | 800 | OK | **OK** | main | 56 s |  |
| `dd_fits_10_45` | 800 | OK | **OK** | main | 74 s |  |
| `dd_fits_mixed` | 823 | OK | **OK** | main | 42 s |  |
| `dd_fits_1e9` | 830 | OK | **OK** | main | 252 s |  |
| `dinf_budget` | 835 | OK | **OK** | main | 153 s |  |
| `planted_dinf` | 856 | FAIL | **FAIL** | record | 934 s | centre: not printed: 0.79×10⁻⁸ (nearest printed 8.4e-9, 0 digits agree); 0.88×10⁻⁸ (nearest printed 8.55e-9, 1 digits agree) |
| `rv2_planted` | 863 | OK | **OK** | main | 20 s |  |
| `ladder_fit` | 871 | (new row) | **NOT RUN** | record |  | named as the script that fitted hp/data/ladder_fit_real.json; the README quotes no invocation, and its subcommands read the raw ladders (the quoted li |

### Large D: what the 1/D expansion can and cannot see

| id | README | on main | now | basis | wall | note |
|---|---|---|---|---|---|---|
| `largeD_F` | 960 | OK | **OK** | main | 3 s |  |
| `largeD_scaling` | 960 | OK | **OK** | main | 1 s |  |
| `plot_wave_family` | 984 | FAIL | **OK** | fixes | 1 s |  |
| `largeD_expand` | 1056 | OK | **OK** | main | 110 s |  |
| `largeD_fast_transport` | 1201 | OK | **OK** | main | 7 s |  |
| `largeD_fast_transport_full` | 1212 | OK | **OK** | main | 5 s |  |
| `largeD_exponent` | 1230 | OK | **OK** | main | 2 s |  |
| `plot_light_cone` | 1251 | OK | **OK** | main | 1 s |  |
| `largeD_linear_late` | 1263 | OK | **OK** | main | 1 s |  |
| `largeD_dingle_K` | 1286 | OK | **OK** | main | 1 s |  |
| `largeD_linear_poles` | 1340 | OK | **OK** | main | 17 s |  |
| `largeD_linear_poisson` | 1341 | NOT RUN | **NOT RUN** | main | 3610 s | not finished in 60 min (stopped by pid 655599) |
| `euler_late` | 1347 | OK | **OK** | main | 16 s |  |
| `kcheck` | 1347 | OK | **OK** | main | 17 s |  |
| `switch2` | 1347 | OK | **OK** | main | 1 s |  |
| `largeD_linear_truncation` | 1371 | OK | **OK** | main | 1 s |  |
| `hier_schur` | 1443 | FAIL | **FAIL** | record | 2 s | exit 1 |
| `largeD_stokes_C` | 1528 | OK | **OK** | main | 1 s |  |
| `amp_series` | 1569 | OK | **OK** | main | 3 s |  |
| `largeD_inner` | 1569 | OK | **OK** | main | 1 s |  |
| `largeD_Fratios` | 1576 | OK | **OK** | main | 4 s |  |
| `amp_flint_par` | 1593 | FAIL | **FAIL** | record | 1 s | exit 1 |
| `arg_crossing` | 1594 | FAIL | **FAIL** | record | 1 s | exit 1 // adapted `python3 arg_crossing.py scan13b` from solver/inner_amp/: OK |
| `zero_selection` | 1594 | OK | **OK** | main | 1 s |  |
| `amp_flint` | 1597 | NOT RUN | **NOT RUN** | record |  | named as the legacy basis; no invocation or number quoted, and it is the serial reference (AGENTS.md: hours) |
| `harm_pred` | 1718 | OK | **OK** | main | 164 s |  |
| `plot_selection` | 1724 | OK | **OK** | main | 1 s |  |
| `plot_spectrum` | 1742 | OK | **OK** | main | 1 s | regenerated, not as committed: solver/spectrum.svg differs: 1 1 lines +/- |
| `expand_pert` | 1757 | OK | **OK** | main | 5 s |  |
| `pert_check` | 1761 | OK | **OK** | main | 1 s |  |
| `pert_check2` | 1763 | OK | **OK** | main | 1 s |  |
| `rw_map` | 1820 | OK | **OK** | main | 1 s |  |
| `pert_check3` | 1845 | FAIL | **FAIL** | record | 3 s | worst deviation 2.1e-178 against 10^-180 (j = 1: 1.3e-180; 2 of 11 j round to 10^-180) |
| `plot_first_order` | 1885 | OK | **OK** | main | 1 s | regenerated, not as committed: solver/first_order.svg differs: 1 1 lines +/- |
| `struct_css` | 1903 | OK | **OK** | main | 1 s |  |
| `struct_eqs` | 1903 | OK | **OK** | main | 141 s |  |
| `struct_inner` | 1903 | OK | **OK** | main | 3 s |  |
| `struct_outer` | 1903 | OK | **OK** | main | 18 s |  |
| `struct_symmetry` | 1903 | OK | **OK** | main | 39 s |  |
| `plot_matter` | 1920 | OK | **OK** | main | 1 s |  |

### Limits and open problems

| id | README | on main | now | basis | wall | note |
|---|---|---|---|---|---|---|
| `singularity_type` | 2015 | FAIL | **FAIL** | record | 10 s | exit 1 // adapted `python3 hp/singularity_type.py planted --clean` from ./: OK |
| `track_c_fold` | 2023 | FAIL | **OK** | fixes | 340 s |  |
| `horizon_toy` | 2036 | OK | **OK** | main | 1 s |  |
| `plot_dropoffs` | 2055 | FAIL | **OK** | fixes | 1 s | regenerated, not as committed: hp/large_d_dropoffs.svg differs: 5 5 lines +/- |
| `plot_gamma` | 2124 | OK | **OK** | main | 1 s | regenerated, not as committed: solver/gamma.svg differs: 1 1 lines +/- |
| `plot_modecount` | 2131 | OK | **OK** | main | 1 s | regenerated, not as committed: hp/modecount.svg differs: 1 1 lines +/- |

### Computations and checks

| id | README | on main | now | basis | wall | note |
|---|---|---|---|---|---|---|
| `mutation_controls` | 2171 | OK | **OK** | main | 1 s |  |
| `check_numbers` | 2173 | OK | **OK** | main | 47 s |  |
| `check_numbers_selftest` | 2173 | OK | **OK** | main | 26 s |  |

### Reproduce

| id | README | on main | now | basis | wall | note |
|---|---|---|---|---|---|---|
| `reproduce_sh` | 2183 | FAIL | **FAIL** | record | 234 s | 13 checks (12 passed, 0 failed, 1 skipped), README says 14 |
| `reproduce_sh_hp` | 2183 | FAIL | **OK** | fixes | 220 s |  |
| `reproduce_sh_full` | 2192 | FAIL | **FAIL** | record | 225 s | 14 checks (13 passed, 0 failed, 1 skipped), README says 15 |
| `reproduce_sh_full_hp` | 2192 | FAIL | **OK** | fixes | 209 s |  |
| `hp_build_sh` | 2196 | OK | **OK** | main | 1 s |  |
| `states_module` | 2199 | NOT RUN | **NOT RUN** | record |  | a module the profile scripts import (where the states are read from), not a command; the README quotes no invocation |
| `pip_install` | 2210 | NOT RUN | **NOT RUN** | record | 1 s | no existing build on this machine has rustkernel (the 5 venvs under ~/Source tried) |
| `cargo_test` | 2211 | NOT RUN | **NOT RUN** | record |  | cargo build: no builds on this pass (coordinator) |
| `test_bindings` | 2212 | NOT RUN | **NOT RUN** | record | 1 s | no existing build on this machine has rustkernel (the 5 venvs under ~/Source tried) |
| `build_sh_main` | 2213 | NOT RUN | **NOT RUN** | record |  | build: no builds on this pass (coordinator) |
| `git_clone_raw` | 2228 | OK | **OK** | main | 473 s | run once in the setup (t5s, dh610, by HTTPS, 2026-12-03 01:12 to 01:20 UTC): 7 min 53 s, 65758 files, 9.1 GiB |
