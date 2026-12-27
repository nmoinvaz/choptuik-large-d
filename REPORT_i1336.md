# I1336: the series solver and the growing-mode LU in Rust

## Verdict

Parts 1 and 2 are written and give the C++ answers. The double-double solves are faster than C++. Acceptance 3 fails at
D = ∞: octo-double takes +360.4% of the C++ fixed point's wall time and +38.1% of its memory. So the C++ files are not
deleted (commit 6 waits for your word).

| # | acceptance | verdict |
|---|---|---|
| 1 | checks and controls | pass |
| 2 | four stored solves | pass |
| 3 | time ≤ +5%, peak memory ≤ +10% | pass for the three double-double solves, **fail at D = ∞** |
| 4 | stored mode counts and determinants | pass; the walk does not see `--mutate=pivot`, with either kernel |
| 5 | scripts and notes | done |
| 6 | delete the C++ files | held |

## Branches

`wip/i1336-rust`, from origin/main 645e0ec79. It merges with current origin/main without conflicts.

| commit | title |
|---|---|
| 1c407e621 | ladder: add the series solver's lane kernels on multidouble |
| ed920bc18 | ladder: add the series solver program in Rust |
| 79481d283 | ladder: check the Rust solver against C++ and its own two types |
| 71de09045 | ci: type-check the series solver crate |
| 1498cd143 | ladder: keep the checks' builds apart from the callers' binary |
| 19cc4fe7d | ladder: point the drivers at the Rust series solver |
| 8142f88fe | mode_hlu: take the double-double LU from multidouble |
| 4b7b4361f | notes: name the commit that has the C++ solvers |
| 84639e501 | ladder: list the series solver crate in SOFTWARE.md |

multidouble `feat/hessenberg-clu` at fabe1b3 (`HessenbergCLu` with its Python binding). No pull request.

**Before the merge:** `requirements-dd.txt` still pins multidouble 10.7.0 (248794b), which has no `HessenbergCLu`.
`mode_hlu.py`'s double-double path needs the release that has it.

Raw output: `I1336-mm5` in choptuik-large-d-raw2 at b35b282. Forecasts and scores: `forecast.md` there.

## Kernel

`bench/*.log`: ns per term of the Cauchy sums, range of three alternating runs.

| shape | type | C++ | Rust |
|---|---|---|---|
| J 3600 | double-double | 0.855–0.948 | 0.605–0.629 |
| J 3600 | float64 | 0.215–0.219 | 0.178–0.185 |
| 88 points | double-double | 0.840–0.915 | 0.553–0.618 |
| 88 points | float64 | 0.203–0.218 | 0.184–0.192 |

## Checks (acceptance 1)

`checks.sh`, log `checks.log`: solution 3 at D 16, M 33, J 170, 4 threads, limit 1e-12.

| run | exit | ω differs | coefficients differ | reason |
|---|---|---|---|---|
| `check_ladder_dd.py` vs C++ dd | 0 | 4.4e-25 | 9.9e-23 | |
| `check_ladder_dd.py` vs C++ fixed point, `--num=od` | 0 | 6.0e-72 | 3.5e-68 | |
| Rust dd vs Rust od | 0 | 1.9e-25 | 6.9e-23 | |
| `--mutate=product` | 1 | 8.9e-07 | 8.6e-05 | wrong answer |
| `--mutate=elimination` | 1 | | | no convergence in 20 steps |
| `--mutate=equation` | 1 | | | no convergence in 20 steps |
| `--mutate=sum` | 1 | | | no convergence in 20 steps |
| `--mutate=nan` | 1 | 1.9e-25 | 6.9e-23 | blown-up state exits 0 |
| `check_ladder_f64.py` vs C++ | 0 | 1.3e-25 | 7.8e-16 | |
| `check_ladder_f64.py` | 0 | 1.3e-25 | 7.8e-16 | |
| `--mutate=accept` | 1 | 7.1e-23 | 7.8e-16 | 0 double-double steps |
| `--mutate=product` (f64) | 1 | | | no convergence |

The blown-up state exits 1 and writes nothing in each clean run.

## Stored solves, time and memory (acceptance 2 and 3)

`acc_all.sh`, table `acc_summary.md`: medians of three alternating runs, 4 threads, nice 10. All 24 runs exit 0.

| solve | C++ wall s | Rust wall s | wall | C++ peak MB | Rust peak MB | peak | load |
|---|---|---|---|---|---|---|---|
| solution 3, D 16 | 0.59 | 0.46 | -22.0% | 47.5 | 51.7 | +8.8% | 19 to 20 |
| solution 7, D 24 | 8.56 | 5.01 | -41.5% | 325.5 | 323.6 | -0.6% | 22 to 28 |
| solution 4, D 12 | 75.84 | 42.83 | -43.5% | 553.5 | 564.2 | +1.9% | 35 to 48 |
| solution 6, D = ∞ | 8.36 | 38.49 | +360.4% | 210.4 | 290.5 | +38.1% | 34 to 39 |

- ω of Rust and C++ differ by 2.3e-25, 3.5e-19, 1.65e-22 and 7.6e-74 in the four solves.
- Solution 4 gives Δ = 3.881116805638880 from both, against 3.881116805639.
- One run of solution 3 had a peak 11.4% above C++. The median is within 10%.
- The machine was loaded. Runs alternated, so both builds saw the same load.

**Why D = ∞ fails.** A sample of each (`prof/`) has both programs in the dot product: `dot` in C++, multidouble's
octo-double `expand`, `acc_levels` and `renorm` in Rust. One octo-double multiply-add costs more than one of the
fixed point's integer ones. `Big<N>` is the planned fix; `LADDER_NUM` and the trait `Num` are where it goes in.

## LU (acceptance 4)

`lu/walks.sh`, `lu/cmp_all.sh`. `ln det` is compared point by point at both radial scalings, mod 2πi.

| walk | count | scalings differ | points | against | largest difference |
|---|---|---|---|---|---|
| solution 3 (30, 15), right 1.2 | 2 | 1.3e-11 | 469 | stored | 9.09e-13 |
| solution 4 (96, 31), right 1.2 | 2 | 2.3e-10 | 277 | stored | 1.09e-11 |
| solution 4 (96, 31), whole line | 9 | 2.3e-10 | 365 | stored | 7.28e-12 |
| solution 2 (60, 31) | 5 | 6.5e-11 | 271 | C++ kernel | 7.28e-12 |

- Solution 2's stored count of 5 is float64. It has no stored double-double determinant, so both kernels ran here.
- `cmp_walk.py --mutate=shift` exits 1 (2.00e-09 against a bar of 1e-09).
- Solution 2's walk took 386 s with the new kernel and 1380 s with the C++ one, -72.0%. The C++ kernel has no NEON
  path. The two ran one after the other on a loaded machine.

Controls:

| control | exit | note |
|---|---|---|
| `mode_walk_dd.py --claim=3` | 1 | |
| `mode_walk_dd.py --mutate=scale` | 1 | |
| `mode_walk_dd.py --mutate=coarse` | 1 | count -2 |
| `mode_walk_dd.py --mutate=fill` | 1 | C++ kernel: 1 |
| `mode_walk_dd.py --mutate=pivot` | **0** | C++ kernel: 0 |
| `mode_hlu.py check` | 0 | |
| `mode_hlu.py check --mutate=fill` | 1 | C++ kernel: 1 |
| `mode_hlu.py check --mutate=pivot` | 1 | C++ kernel: 1 |

`proof/A_all_modes_second.md` lists `scale`, `coarse` and `--claim=3` for the walk, and `fill` and `pivot` for
`mode_hlu.py check`. All of those exit 1. My bars also asked the walk to fail on `fill` and `pivot`. It does not fail on
`pivot`: without pivoting the 469 shared points stay within 1.5e-11 of the pivoted ones, with either kernel.

multidouble: `cargo test --release --test hessenberg` 4 of 4 on aarch64 (default, native, portable with `mutate`);
`pytest test_hessenberg.py` 19 passed. x86-64 was not run here.

**Solves and borders.** `lu/refine.sh` runs the note's `mode_second.py --factor=dd --no_walk` refinement of solution 3 at
(60, 31) with both kernels. Both exit 0 and reach 7 eigenvalues right of the line, within 8.2e-23 of each other
(`cmp_refine.log`). It took 62 s with the new kernel and 165 s with the C++ one, -62.4%, one run each.

## Callers (acceptance 5)

Run with `LADDER_NUM=dd`:

| script | exit |
|---|---|
| `ladder_n.py solve`, solution 3 at D 16 | 0 |
| `ladder_n.py residual`, same state | 1 |
| `six_solve.py`, D 16 | 0 |
| `ladder_climb.py walk` | 0 |
| `ladder_law_tail.py` | 0 |
| `ladder_ten.py walk` | 0 |
| `series_low.py walk` | 0 |

`ladder_n.py residual` gives 1.1e-07 against its limit of 1e-10. It does the same with the C++ solver (ω differs by
2.3e-25), so it comes from the state's J = 170, not from the port.

## Lints

All exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py` (3024 links, 0 broken),
`make_doc_index.py write` and `check`, `check_csv_makers.py`, `solver/proof/check_la_sites.py`, and
`check_numbers.py --selftest` (38 of 38 mutations rejected). No CSV was added.

## Not done

- The C++ files remain: `ladder_core.h`, `ladder_dd.h`, `ladder_f64.h`, `ladder_newton.cpp`, `ladder_newton_n.cpp`,
  `mode_hlu_dd.cpp`.
- `Big<N>`.
- x86-64: neither the crate nor `HessenbergCLu` was run there. CI type-checks the crate.
- 8 threads: all runs used 4.

## What changes for a user

- `ladder_newton.cpp`'s environment control `LADDER_GUESS` is gone. No script used it.
- `ladder_climb.py times` parses `ladder_newton.cpp`'s log lines, so it reads old logs only.
- The C++ builds chose their fraction words with `-DFL=4`, `5` or `6`. The crate has double-double and octo-double. Whether
  octo-double is enough for the solutions that needed 5 or 6 words (68 and up) was not tested.

## Wrong or worth knowing elsewhere

- Phases from multidouble's dense `clu_logdet` drift by up to 1.9e-12 at n = 240 against the exact sum of the pivots.
- `mode_hlu_dd.cpp` vectorizes only for AVX-512, and its AVX-512 and scalar paths do not give the same bits.
- On this machine `~/Source/choptuik-large-d-raw2` has an untracked `I1326-s1011low-mm5/` that its upstream now tracks, so
  `git pull` there aborts. It was not touched. `I1336-mm5` was pushed from a separate worktree, since removed.

## Proposed findings row

> The Rust series solver (`ladder`) and LU (multidouble `HessenbergCLu`) reproduce the C++ answers. Time of the
> double-double solves of solutions 3, 4, 7: -22% to -44%; of solution 6 at D = ∞ in octo-double against fixed point:
> +360%. Mode counts 2, 9 (solution 4) and 5 (solution 2) unchanged. Status: numerical evidence.

## Proposed issue comment

> The series solver and the double-double LU are ported and give the C++ answers. In double-double the port is faster. At D = ∞
> in octo-double its time is +360%, so the 5% bar fails there and the C++ files are kept for now.
>
> | criterion | verdict |
> |---|---|
> | checks and controls | pass, 5 clean runs and 7 controls |
> | four stored solves | pass, solution 4 at D 12 gives 3.881116805638880 |
> | time and memory | double-double -22% to -44%; D = ∞ +360% time, +38% memory: fail |
> | mode counts | 2, 9, 5 unchanged; ln det within 1.1e-11 |
> | callers and notes | done |
> | C++ deleted | not yet |
>
> Ran: `checks.sh` (5 clean runs exit 0, 7 controls exit 1), `acc_all.sh` (24 runs exit 0), `lu/walks.sh`, the
> repository's lints (exit 0). Raw: `I1336-mm5` in choptuik-large-d-raw2 at b35b282.
>
> Recommended tasks:
> - **`Big<N>` in the ladder crate.** Why: D = ∞ misses the time bar. Accept: ≤ +5% of the C++ fixed point's time.
>   Depends on multidouble's release with `Big<N>`.
> - **Release multidouble with `HessenbergCLu` and pin it.** Why: `mode_hlu.py` needs it. Accept: `mode_hlu.py check`
>   exits 0 from `requirements-dd.txt`'s install. Depends on the review of `feat/hessenberg-clu`.
