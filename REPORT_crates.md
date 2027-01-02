# Crate pins: multidouble 10.13.1, multisolver 0.12.2, multishoot 16.1.1

**Verdict.** All pins move with no source change. Every check, test and self test that ran passes, and each control that
ran exits 1. rtshoot writes the same bytes before and after on its D = 4 test state. `hp_bits.yml`, the bit check
against the stored references, is still to be run.

## Commits on `wip/i1343-crates`

Base: origin/main `d65ccf59f`, no conflicts. The pull request's five commits are now `93fa4b7f2`..`be4309cbe`.

| commit | title | files |
|---|---|---|
| `37b3126d6` | hp: take multidouble 10.13.1, multisolver 0.12.2, multishoot 16.1.1 | 4 `Cargo.toml`, 4 `Cargo.lock` |
| `954a34cf9` | hp: move the multidouble Python package to 10.13.1 | `hp/pyproject.toml`, `requirements-dd.txt`, `bits.yml`, `lint.yml` |
| `b62151695` | notes: record the multidouble 10.13.1 and multishoot 16.1.1 pins | `notes/CRATE_SURVEY.md` |

- The lock files change in those three crates only.
- `ebceb6f38cd4acf1f695f5b8d9ac1fd79203704a` is `refs/tags/10.13.1` of nmoinvaz/multidouble (`git ls-remote`).
- origin/main has since moved to `a54266ed9` (38 commits). None of its files is a file of this branch.

## What compiled unchanged

Everything. `cargo check --locked --all-targets`, all exit 0 with no warnings:

- `hp`, and `hp` with `--features python`
- `hp/modecount_cx`, `solver/rt/shoot`, `solver/matter/border_second_dd`

## Tests and builds

| command | exit | decisive line |
|---|---|---|
| `hp/build.sh` (LTO off, 16 codegen units, 3 jobs) | 0 | hpkernel 0.1.0, multidouble 10.13.1, isa neon; 1639 s, 10.7 GB max RSS |
| `cargo test --locked --release` in `hp` | 0 | 69 passed, 0 failed, 11 ignored |
| `cargo test --locked --features few-sizes` in `solver/rt/shoot` | 0 | 36 passed |
| `hp/build.sh` on `be4309cbe`, same recipe | 0 | multidouble 10.11.0, package 10.8.0; 1178 s |
| `la_bits_cmp.py` (`la_dd_bits.py`, package 10.8.0 against 10.13.1) | 0 | 8 and 8 lines, 0 differ |
| `la_bits_cmp.py ... --mutate=ulp` | 1 | 1 differ |
| `rt_compare.py` (rtshoot before against after, `tests/d4_M32.rts`) | 0 | 10 of 10 cases equal |
| `rt_compare.py ... --mutate=coef` | 1 | 0 of 10 cases equal |

`modecount_cx` and `border_second_dd` have no tests.

The rtshoot comparison covers `resid`, three Newton modes, `newton_stages`, three mode paths, `svals` and `walk`: stdout
without clock times and every written file, byte for byte. Before is `be4309cbe` (multidouble 10.5.1, multishoot
16.0.0).

## Self tests of hpkernel

| check | exit | control | exit |
|---|---|---|---|
| `odd_dmat_check.py` | 0 | `--mutate` | 1 |
| `circle_check.py` | 0 | `--mutate=arg` | 1 |
| `series_check.py` | 0 | `--mutate=kappa` | 1 |
| `lm_check.py` | 0 | `--cases=delta --mutate=jac` | 1 |
| `deflated_check.py` | 0 | `--mutate=delta` | 1 |
| `predict_check.py --qd_state` | 0 | `--mutate=ulp` | 1 |
| `subspace_check.py --qd_state` | 0 | `--mutate=sign` | 1 |
| `test_chord.py` | 0 | `--mutate`, `--mutate_adaptive` | 1, 1 |
| `test_stall.py` | 0 | `--cases 1,2 --mutate nostall` | 1 |
| `test_ckpt_resume.py` | 0 | `--mutate` | 1 |
| `mixed_check.py agree` | 0 | `--mutate=kappa` | 1 |
| `loop_check.py`, cases `delta`, `far`, `f64`, `retry` | pass | `--cases=delta --mutate=ulp` | 1 |

- `delta` and `far` printed "bit for bit" in a first run that my own 900 s limit then cut (exit 142). `f64,retry` exit
  0.
- `--qd_state` is `T81/conv_pin7_D72.8000_D72.800000.npz` of the raw-data repository, read with `git show`.
- `test_chord.py --mutate` ends in `series_lus: order 0: singular or non-finite pivot at column 0 (NaN)`, not in the
  test's own message. An hpkernel built from `be4309cbe` ends the same way, and all three `test_chord` logs of the
  two builds agree apart from times (`chord_cmp.py` exit 0; `--mutate=digit` exit 1).

## What is not done

- `hp_bits.yml` is not started. The `highm_check.py` compares against stored references were not run here.
- `loop_check.py`: 13 of its 17 cases and `--limit` were not run. A case takes minutes, and it needs a state with a
  stored plan; the ones I found have M >= 80.
- Not run: `newton_od_check.py`, `jet_check.py`, `deflated_basis_check.py`, `test_fresh_lu.py` and the other check
  scripts.
- No label or "started" comment on the issue.

## The four points

| point | found in the sources |
|---|---|
| multishoot 15.0.0 to 16.1.1 removes no public line | Holds. Only two doc-comment lines go; the rest is added. |
| `weak_pairs`, `WeakPairs::at` take `Inverse<P>` | Holds. No Rust code here calls them. |
| last bits of `ModeMatrix::logdet`, `mode_logdet` | No code here calls them. `modecount_cx` uses `clu_logdet`; rtshoot has its own. |
| sign of zero in default-mode `dd_dot`, `dd_matvec`, `dd_matmul` | The code change is `Expansion::nearest` folding from +0.0. Rust here calls them only in fast mode. |

Nothing else was seen to differ.

## Also in the sources

- The fast sums' error statement changed (`multidouble-10.13.1/src/dot.rs`): 10.5.1 said "within about", 10.13.1 says
  "with random terms ... at most about", and chosen terms err by more (`dd_dot_bound` gives a proved bound). The code is
  the same. Fast sums are used at `solver/rt/shoot/src/strong.rs:205`, `galerkin.rs:94` and
  `solver/newmath/restart_dd.py:36`. I found no result resting on the old wording (a grep, not a review).
- multishoot 16 eliminates inside a staircase in `logdet` when its share is below 0.25.
- The Python package from 10.8.0 to 10.13.1 only adds; existing signatures are unchanged.

## Step 4

No check compares the Python pin with the Rust pins. `hp/qd_check.py` (`pinned_ref`) reads the version from
`hp/Cargo.toml` and follows by itself. `solver/proof/la.py` needs 6.7 or later.

## Step 5: stored hashes and bit comparisons

No stored reference was refreshed.

| where | what it stores or compares | can see -0 against +0 |
|---|---|---|
| `.github/workflows/hp_bits.yml` | sha256 of five files of `I1281-mac` in the raw-data repository; those hold sha256 of hp's output bytes (`hp/highm_check.py`) | yes, if such a zero reached an output. They come from the Rust solver, which calls no default-mode sum |
| `hp/python/hpkernel/driver.py:1020` | default `dd_dot` in the delta correction | only if practically all products are -0 |
| `hp/data/lowD_highM/REF_highm_main_a1973f7.json`, `scaled_ref_main93402cf.json` | stored hashes | yes |
| `hp/data/alpha_floor/alpha.json`, `main_11f14f4_mode0.json` | stored hashes | yes |
| `to_bits` in `hp/src` tests, `jac_sub.rs`, `python.rs` | two paths of one build | not across versions |
| `solver/rt/shoot/src/main.rs:151` | writes states as hex bits | yes |
| `solver/rt/shoot/src/strong.rs:770`, `tests/noise.rs:27` | within one run; numeric compare | not across versions |

- Python scripts that hash array bytes which pass through the package: `hp/` `alpha_floor`, `api_bits`,
  `deflated_basis_check`, `exact_recip_check`, `factored_raise`, `form_s_nk`, `highm_check`, `lowD_dd`, `mixed_check`,
  `octo_hashes`, `plan_print`, `resample_check`, `sixth_grid`, `xsolve_bits`, `trackb2/fs_bits`;
  `solver/inner_amp/pade_twin_peak`; `solver/inner_conv/` `faulty_copies_361`, `mode_cut_ball`;
  `solver/proof/la_dd_bits`.
- Default-mode Python product calls: `hp/` `form_s_nk.py:74`, `octo_corrector.py:296`, `plan_floor.py:113`,
  `tau_map.py:197`, `tau_map_gain.py:281,290`, `largeD_mixed_check.py`, `python/hpkernel/driver.py:1020`,
  `i1107/ddarr.py:123`; `solver/inner_amp/pade_twin_peak.py`; `solver/inner_conv/` `nk_second`, `log_colloc`, `mode_dd`,
  `mode_finite_dd` (has a fast flag), `review_second_dd`; `solver/matter/` `aim_tune`, `one_strength`;
  `solver/rt/` `s_review`, `rt_mp_cost`, `rt_mpsolve`, `rt_dd`; `solver/newmath/family_referee.py`;
  `solver/factored/ddnp.py`; `matter/sigma_ms/` `smdriver`, `mode_check`.

## Where DDArray could replace own code (not done)

One place: `ddexp` at `solver/matter/one_strength.py:343` (Taylor on y/256 and 8 squarings). I found no other
hand-written double-double elementary function. `one_strength.run_dd` uses it, and so does `solver/matter/aim_tune.py`
(`DDFlow._F`), which `aim_three.py` and `aim_three_d4.py` reach through `aim_tune.border`.

Stored rows with `dd=1` in `solver/matter/data` depend on its last bits:

| file | dd rows | all rows |
|---|---|---|
| `aim_tune_runs.csv` | 15 | 28 |
| `aim_tune_d4_runs.csv` | 21 | 22 |
| `aim_three_runs.csv` | 9 | 59 |
| `aim_three_d4_runs.csv` | 8 | 64 |

Their `p_lo` and `p_hi` are stored to about 63 digits with a bisection tolerance of 1e-24. A rerun with `DDArray.exp`
would likely not be bit identical (an inference, not measured). `one_strength_peaks.csv` does not record which
arithmetic made it.

Not candidates:

- `solver/proof/la.py`'s `sin`, `cos`, `exp`, `log` are arb enclosures for proofs.
- The `sin(pi j / M)` constants (`hp/python/hpkernel/driver.py:60`, `matter/sigma_ms/smdriver.py:56`,
  `solver/factored/ddnp.py`) are rounded from mpmath. `DDArray.sin` of a rounded argument would be less accurate, and
  hp's stored bits depend on them.
- `ddnp.sqrt`: DDArray lists no square root.

## Wrong in the notes (not edited)

- `SETUP.md:57` still says `requirements-dd.txt` pins the 10.8.0 tag. It is 10.13.1 on this branch.

## relations.csv

Searched; no row is about the crates. No rows proposed there.

## Proposed findings row (status: measured)

> hp and its followers moved to multidouble 10.13.1 (Rust and Python), multisolver 0.12.2 and multishoot 16.1.1 with no
> source change. Crate tests and the self tests run pass, rtshoot writes the same bytes on its D = 4 test state, and
> la.py's double-double bits equal 10.8.0's. The stored-reference bit check was run separately.

The last sentence holds only once `hp_bits.yml` has passed.

## Proposed issue comment

> The branch is on multidouble 10.13.1 (crates and Python package), multisolver 0.12.2 and multishoot 16.1.1. No source
> line changed. hp's and rtshoot's tests pass, and rtshoot's outputs on its test state are byte for byte the same as
> before the move. `hp_bits.yml` is next.
