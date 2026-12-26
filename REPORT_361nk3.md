# #361, the third solution at D = infinity: report of t5f (surface-laptop-4)

## Verdict

**Not certified.** The certificate needs block (101, 103, 102), n = 21,115. The run is ready for a machine with 34 GB
free (desktop-pc): commands below and in `proof/A_all_third.md` section 5, center `I361-361nk3/center/third_56.json`.

Memory at n 21,115, n^2 fit of the measured peaks: `inverse` 30 GB, `verify` 27 GB. The 55 GB of the first report was
wrong: it carried the peaks of small blocks, where the arrays that form DF outweigh the matrices, to n 21,115 as n^2.

Forecast (numerical evidence), rho 1/56, kappa (5, 6, 16): every column class that needs no inverse of the block is at
most 0.896. |A| 5.25e17, K 1638, so Y0 must be below 3.2e-24.

Center: Y0 is 1.7e-25 on the final center (`y0est.py`, weights from smaller blocks), 19 times under the limit. So the
forecast is that the run closes. Delta 1.3852986176814631453; omega agrees with a second program (`ladder_newton`, M 81)
to 9.6e-31 and Y to 1.9e-15.

Branch: wip/i361-nk-third. Raw: `I361-361nk3` of choptuik-large-d-raw, commits aff1ad73c, 35e68c28b and f10acd387
(center sha256 a96773da).

## The four commands for desktop-pc

From `solver/inner_conv`, in a venv of `requirements.txt` and `requirements-dd.txt`, Git Bash; `CENTRE` is
`I361-361nk3/center/third_56.json` of the raw repository, `KEEP` an empty folder with 8 GB free.

```sh
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8 OPENBLAS_CORETYPE=Haswell
B="--blk=101,103,102 --kappa=5,6,16"
python third_361_run.py inverse CENTRE $B --keep=KEEP
python third_361_run.py verify CENTRE $B --keep=KEEP --probe=8 --out=third.json
python third_361_run.py verify CENTRE $B --keep=KEEP --mutate=shift
python third_361_run.py verify CENTRE $B --keep=KEEP --mutate=inverse
```

Expected exit codes: 0, 0, 1, 1. First run `python third_361_run.py solve` (exit 0) and `solve --mutate=entry` (exit 1).

| command | peak (n^2 fit) | time on one thread, scaled | time at 8 threads, expected |
|---|---|---|---|
| `inverse` | 30 GB | 8 h | 3 h |
| `verify` | 27 GB | 3 h | 1.5 h |
| each control | 27 GB | 3 h | 1.5 h |

The one-thread times are scaled from n 7,314 (`timefit.log`). The 8-thread times are an expectation, not a
measurement. Without any speedup the four take 17 h.

## The second step: the peak (t5, 01:51 UTC)

- One change, in `third_361_run.py inverse`: it solves for X in place with the dgesv of numpy's own OpenBLAS, and frees
  X before the next residual. `np.linalg.solve` copied both operands, which held nine matrices of 3.57 GB; now six.
- `nk_second.py` is unchanged, so `verify` runs the reviewed code as before. A is an input its bound does not trust.
- Nothing is split or re-summed. No memmap was needed.

| bit-for-bit test | what | result | with one bit of Y0 changed |
|---|---|---|---|
| third, (56, 60, 31) | old driver against new, solve runs twice | A, Al equal (sha256); 31 values, 0 differ | exit 1 |
| third, (60, 31, 30) | record made before the change against new | 31 values, 0 differ | exit 1 |
| first, (50, 41, 40) | record made before against the four commands now | 52 values, 0 differ | exit 1 |

Times and `peak_GB` are not compared. You wrote (56, 60, 31); my log names `*56_60_31*` mean rho 1/56, block
(60, 31, 30), so I ran both. The first solution's inverse converges in float64, so it does not reach the solve.

| peak commit, GB | n 3,844 | n 5,188 | n 7,314 | fit at n 21,115 |
|---|---|---|---|---|
| `inverse` | 2.86 | 3.52 | 5.23 | 30.4 |
| `verify` | 2.67 | 3.50 | 4.95 | 26.6 |

The fit is a + b n^2 on the two larger sizes, phase by phase (`memfit.log`). It is an upper figure, since the row chunk
of 4,096 is most of the matrix at these sizes and 0.19 of it at n 21,115. `verify` was measured after `inverse` in one
process (`memrun.py`); the two matrices the harness holds while DF forms are taken off.

Controls on solution 1 with the new inverse: `--mutate=shift` exit 1 (Y0 1.8e-3), `--mutate=inverse` exit 1 (Z 1.81),
the plain `verify` exit 0 (CLOSES, probe passes).

## What had to change

- `nk_point.py` cannot close it: its float64 block has a rounding term of 2.9 at block (40, 21).
- `nk_second.py --dd` cannot close it as it stands: it rounds its first refinement step to one float64 matrix and gives
  up at |A| 5e17. `third_361_run.py inverse` keeps the pair; `nk_second.py` then reads it unchanged.
- The center of `s3.json` is too coarse. It was sharpened with `nk_point.py` at 192 bits, four passes. The last uses
  `--series=1e-55`: `nk_point.py` cuts its series for c at 1e-38, which held Y0 at 4e-23.

## Commits (branch wip/i361-nk-third)

Base 46bf9feb4, oldest first. The commit after these adds this report; drop it.

- `3fbe4ed71` inner_conv: add a driver for the third solution's certificate (#361)
- `60c0344bb` inner_conv: keep the block inverse as a float pair from its first step
- `347274fb5` inner_conv: check a center of solution 3 against a ladder state (#361)
- `4171fe54c` inner_conv: add the shift and inverse controls to the third driver
- `ab001b038` inner_conv: forecast the third solution's column classes (#361)
- `1b8ecf532` inner_conv: let the third driver test Delta on a stored record (#361)
- `c32fca9ab` proof: record the third solution's check and controls (#361)
- `5c77bde4b` inner_conv: let sharpen take nk_point's series for c further (#361)
- `fe037b5dd` proof: give the third solution's sharper center and its Y0 (#361)
- `0f83a2575` proof: record the probe on the third driver's verify run (#361)
- `295f13622` inner_conv: solve for the third inverse's step in place (#361)

## Commands, exit codes, decisive lines

| command (solver/inner_conv unless said) | exit | decisive line |
|---|---|---|
| `third_361_run.py sharpen 192 ... 70 45 --its=3` (pilot) | 0 | \|F\| 6.4e-17 |
| `sharpen ... 100 61 --its=14` | 0 | \|F\| 3.8e-28, block step 9.9e-23 |
| `sharpen ... 100 61 --its=4` | 0 | \|F\| 3.8e-30, block step 1.4e-23 |
| `sharpen ... 70 45 --its=3 --series=1e-55` | 0 | block step 6.2e-28, Delta 1.3852986176814632 |
| `third_361_run.py centre ... --rho=1/56` | 0 | \|F_c\| on the box 1.20e-54 |
| `third_361_run.py centre ... --mutate=c` | 1 | 2.12e-46 FAIL |
| `third_361_check.py n3_M81_J130.txt third_56.json` | 0 | d omega 9.6e-31, sum \|dY\| 1.9e-15, PASS |
| same, `--mutate=omega` | 1 | difference 1.0e-9, FAIL |
| same, `--mutate=coef` | 1 | sum 2.0e-6, FAIL |
| `third_361_run.py inverse` third, (60, 31, 30) | 0 | \|I - A DF\| 7.1e-7, \|A\| 5.17e17 |
| `third_361_run.py inverse` third, (30, 21, 20), `--mutate=norefine` | 1 | 3.0e-3 FAIL |
| `third_361_run.py verify` third, (60, 31, 30) | 1 | expected: windows 5.6e13; rounding part 8.9e-3, dd check passes |
| `third_361_columns.py` (101, 103, 102) | 0 | Z 0.8958 |
| `third_361_columns.py` (100, 81, 80), the control | 1 | Z 147 |
| `third_361_run.py verify --probe=8` first, (50, 41, 40), rho 5/128 | 0 | probe passes (0.9989), CLOSES, Z 0.801, Y0 7.3e-15, Delta 1.6438937451254 +- 5.9e-14 |
| same, `--mutate=shift` | 1 | Y0 1.8e-3, DOES NOT CLOSE |
| same, `--mutate=inverse` | 1 | Z 1.81, DOES NOT CLOSE |
| `third_361_run.py delta` on the first's record, its Delta | 0 | ok |
| same, the third's Delta | 1 | FAIL |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check` | 0 | pass |
| `check_csv_makers.py`, `solver/proof/check_la_sites.py` | 0 | no CSV added |
| `third_361_run.py solve` | 0 | 0 entries differ, n 3,000 |
| `third_361_run.py solve --mutate=entry` | 1 | 8,999,705 entries differ |

The first `solve` mutation, one ulp in one entry, did not fire: the elimination's rounding absorbed it. The control is
now a part in 1e10.

One stop: at 01:12 UTC Claude Code's low-memory guard ended a 4.8 GB `sharpen` job of mine (block (100, 61)), while four
Python jobs of other sessions held about 16 GB. I did not restart it at that size. The pass was made at block (70, 45),
1.5 GB. Nothing of theirs was touched.

The third solution's `verify` run at (60, 31, 30) is on the center of the second pass; its Y0 (8.6e-23) was what showed
the series cut.

## Not done

- The certifying run itself, and its two controls on the third solution.
- `verify --probe` was run on the first solution only.
- Memory and time at n 21,115 are fits and scalings, not measurements.
- The controls are those of `A_all_second.md` section 12 (shift of the defect, inverse times 2.1). `nk_second.py`'s own
  `wshift` and `ainv` (section 9) drop the kept inverse, so at this |A| they fail with no mutation at all.
- No uniqueness claim beyond the ball.

## Wrong or limiting in the code and notes

- `nk_second.py` imports `resource`, so it does not start on Windows. The driver supplies it.
- `nk_second.py --dd`'s refinement stalls at |A| 5e17 (above).
- `second_forecast_361.py` forms Z by FFT. At |A| 1e17 the noise swamps the columns at high harmonics (7.89 where direct
  sums give 0.70). It was validated at |A| 7.5e13, where this does not show.
- `nk_point.py`'s saved center and `|F|` say nothing about terms past its box: on the first solution a box of 61 powers
  and 51 harmonics printed |F| 3.5e-26 and the certificate's Y0 was 6e-12.

## Proposed findings row

D = inf, third echoing solution (Delta 1.385298615): not certified. Forecast at rho 1/56, block (101, 103, 102):
column classes at most 0.896, Y0 1.7e-25 under a limit of 3.2e-24; the run needs about 30 GB. A sharper center agrees
with a second program to 1e-30 in omega. Numerical evidence.

## Proposed issue comment

Third solution at D = infinity: forecast and ready-to-run certificate, not yet certified.

| | |
|---|---|
| setting | rho 1/56, block (101, 103, 102), n = 21,115, kappa (5, 6, 16) |
| largest column class (forecast) | 0.896 |
| Y0, estimate / limit | 1.7e-25 / 3.2e-24 |
| memory (fit), time on one thread (scaled) | 30 GB, 17 h |
| center against `ladder_newton` M 81 | omega 9.6e-31, Y 1.9e-15 |

Commands: `proof/A_all_third.md` section 5. `inverse` gives the same bits as before its memory cut. The driver closes on
the first solution and both controls fail there.
