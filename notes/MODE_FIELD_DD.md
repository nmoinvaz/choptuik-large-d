# The test field's growing rates in double-double (#1326)

**Verdict.** [mode_field_dd.py](../solver/inner_conv/mode_field_dd.py) finds the growing rates of
[mode_field.py](../solver/inner_conv/mode_field.py)'s test field with exact entries and double-double solves. On
solutions 5, 7 and 11 it agrees with the float64 table to the table's nine decimals where float64 is good, and it shows
where float64 is not (*numerical evidence*, not a certificate). The one large miss of float64, the rate 0 at Im λ = ω of
solution 11 at (120, 43), is the block's and not the arithmetic's: double-double gives the same −0.0565 that float64
does. Solutions 15 and 20 have not been run. The sizes below say what they need.

## What is built

- `StateDD`: c and d from the state's decimal digits with python-flint balls at 192 bits and up (426 bits at J 210),
  rounded once to double-double. The largest ball radius is printed and kept below 1e-40.
- `Pencil`, `FieldDD`: M(z) in double-double a block row at a time, and its LU by multidouble's `HessenbergCLu`. A root
  is refined by Newton on the eigenpair with the residual in double-double, a float64 LU as preconditioner while it
  contracts, else `HessenbergCLu`. `around` is mode_field.py's Arnoldi pass with these solves, so a start needs no
  float64 eigenvalues. Values that Newton does not confirm are dropped.
- `logdet` is the log of the LU's pivots, and `walk` is mode_field.py's own with it.
- `--procs=N` runs the starts and the refinements in N processes. One factorization is one thread whatever
  `RAYON_NUM_THREADS` says, so the cores are used by processes.

## Results

Every row below is a PASS of the command in `Reproducing`. "Table" is `data/mode_field.csv`, float64 with the block of
its own row; its `change` column is float64's own change from its smaller block to its larger one.

| solution | block | table's block | largest difference from the table | rates 0, 1, 2 off by | copies at Im ±ω off by |
|---|---|---|---|---|---|
| 5 | (80, 29) | (90, 31) | 0.27 of 10 × change + 1e-9 | 3.7e-8 | 6.5e-5 |
| 5 | (90, 31) | (90, 31) | 0.27 of 10 × change + 1e-9 | 1.9e-8 | 1.6e-8 |
| 7 | (100, 33) | (110, 37) | 0.14 | 1.7e-6 | 5.2e-4 |
| 7 | (110, 37) | (110, 37) | 0.17 | 1.3e-8 | 2.8e-8 |
| 11 | (120, 43) | (140, 51) | 0.51 | 8.0e-7 | 5.6e-2 |

- *Same block as the table*: solution 5 at (90, 31) differs by at most 5e-10 at every rate. Solution 7 at (110, 37)
  differs by at most 6.2e-10 down to rate 2, by 4.4e-9 at rate 1 and 7.8e-8 at rate 0. The table prints nine decimals,
  so float64 and double-double agree to its rounding, and float64 is off by more only at the lowest rates
  (`vs_s5_J90_M31.log`, `vs_s7_J110.log`).
- *Another block*: the difference is the table's own `change` (solution 7 at (100, 33), rate 3.2: 3.0e-9 against a
  change of 2.6e-9). It is the truncation of the block, not the arithmetic. Two blocks of the same state do not agree to
  1e-12: solution 5, (90, 31) against (80, 29), differs by 7e-12 at rate 3.8, 2e-9 at rate 2.12 and 6.5e-5 at the copy
  of rate 0 (`diff_s5.log`).
- *Solution 11, rate 0 at Im λ = ω* (λ = −2 + iω). Double-double at (120, 43) gives λ = −2.056479 + 6.459086i, a miss of
  0.0565. The table's (140, 51) block gives 5.5e-5. Float64's Newton from the double-double root moves it by 5.6e-5
  (`f64_s11.log`), so the arithmetic is worth 5.6e-5 and the block 0.0565. The other two known rates at Im ω: λ = iω to
  1e-28, and λ = −1 + iω off by 6.1e-6, float64 9.3e-9 from that.
- *Scalings at (120, 43), target λ = iω* (`tj11.log`): float64's Arnoldi finds it to 6e-15 at tj 0.5 and 0.6, 4e-14 at
  0.7 and 2e-11 at 0.8 and 0.9, and the entries formed exactly and rounded once to float64 change nothing (1e-15 to
  3e-11). So no scaling was needed for this root, and a better tj does not move the 0.0565. The block's truncation does.
- *The count*: `walk` of solution 5 at (90, 31), 24 pieces a side, winding 17.000000, the list holds 17, the two
  scalings differ by at most 3e-11.

## Controls

Each exits 1 where it must, from `solver/inner_conv` (`checks.log`, `spec/`):

| control | exit | decisive line |
|---|---|---|
| `check --mutate=term` | 1 | determinant 1.9e+09 over the limit |
| `check --mutate=q` | 1 | determinant 1.0e+09 over the limit |
| `check --mutate=f64` | 1 | entries 4.4e+10 over the limit (rounded to float64: 4.4e-17 of the largest entry against 1e-27) |
| `vs_table --perturb=1e-5` | 1 | 6060 times the allowance |
| `walk --mutate=drop` | 1 | winding 17, the list holds 16 |
| `walk --mutate=scale`, solution 5 at (50, 25) | 1 | scalings differ by 3.1, not a count |
| `diff --max=1e-14`, entries rounded to float64 against exact, solution 5 at (90, 31) | 1 | largest root difference 1.2e-13 (3.7e-23 for two exact runs, exit 0) |

## Time and memory

One factorization of M(z), the state's cache read, `RAYON_NUM_THREADS=4`, a machine shared with another job
(`bench2.log`, `bench3.log`). The states are solution 11's M = 49 file at 192 bits, which `bench` uses unless
`--prec` is given (the times do not depend on the values).

| N = (J + 1)(M + 1) | J, n | wall s | cpu s | memory, factors kept | memory, determinant only | Arnoldi pass (`around`) s |
|---|---|---|---|---|---|---|
| 3000 | 59, 50 | 2.9 | 2.9 | 0.24 GB | 0.13 GB | 14 |
| 6000 | 119, 50 | 11.9 | 11.6 | 0.68 GB | 0.19 GB | 53 |
| 9000 | 179, 50 | 29.2 | 28.6 | 1.39 GB | 0.24 GB | 120 |
| 12238 | 210, 58 | 46.3 | 45.6 | 2.70 GB | not run | not run |

The row at N = 12238 (`bench210_auto.log`, solution 11's M 57 file at 426 bits, the precision `spectrum` picks at J
210) was forecast at 54 s and 2.4 GB before the run; its peak memory includes the state's arrays, which took 1447 s
to build (127 s the series, 1315 s c and d, largest ball radius 4.8e-49). At N = 9000 eight threads take 27.6 s, so a
factorization is one thread. Wall equals cpu. The time follows 6.2e-9 (J + 1)² n³ s (6.4, 5.8, 6.5 and 5.6e-9 at the
first four orders), the memory with the factors kept follows 16 N² bytes, and the Arnoldi pass 1.5e-6 N² s.
`mode_field_dd.py forecast --J= --M=` prints them.

| solution | block | N | factorization | memory, factors kept | memory, determinant only | Arnoldi pass |
|---|---|---|---|---|---|---|
| 11 | (120, 43) | 5324 | 8 s | 0.55 GB | 0.16 GB | 43 s |
| 15 | (170, 64) | 11115 | 50 s | 2.1 GB | 0.34 GB | 185 s |
| 20 | (210, 79) | 16880 | 141 s | 4.7 GB | 0.58 GB | 427 s |

The forecast for N = 16880 extrapolates in n from 50 to 80 and in N from 9000 to 16880. It is a forecast, not a
measurement. On 20 threads one factorization still takes about 2.4 minutes, and 4.7 GB without sharing.

A start at (120, 43) took about 90 s, which is an Arnoldi pass and six factorizations. The same count at (210, 79) is
427 + 6 × 141 s, about 21 minutes, and up to an hour for a start with several roots.

## Running solutions 15 and 20

On a machine with 62 GB and 20 threads, from `solver/inner_conv`, in a venv with `hp/pyproject.toml`'s multidouble.
STATE15 and STATE20 are the state files, CACHE a folder for the arrays, OUT inside a task folder of the raw-data
repository (`hp/raw_out.py`), and `export RAYON_NUM_THREADS=1`. The forecast files are
`solver/newmath/chain_forecast_15.csv` and `chain_forecast_20.csv`. If the spectrum prints roots near the top side,
repeat with `--top=1.08`, as solutions 7, 9 and 11 need.

```sh
python3 mode_field_dd.py spectrum STATE20 --J=210 --M=79 --start=../newmath/chain_forecast_20.csv \
    --out=OUT/s20 --cache=CACHE --procs=10
python3 mode_field_dd.py walk STATE20 --J=210 --M=79 --list=OUT/s20/spectrum_J210_M79.json \
    --out=OUT/s20 --cache=CACHE --pieces=24 --procs=20
```

For solution 15 the same with `--J=170 --M=64`. The first spectrum run builds the state's arrays once, before its
workers start.

| step | solution 15 (170, 64) | solution 20 (210, 79) |
|---|---|---|
| arrays, one process (373 and 426 bits) | about 17 min | about 46 min (1447 s measured at (210, 57), times (80/58)²) |
| spectrum, 10 processes | 1 to 1.5 h, 25 GB | 2.5 to 5 h, 50 GB |
| walk, 24 pieces a side, 20 processes | 50 min, 7 GB | 2.4 h, 12 GB |

The spectrum is the starts (22 of them, 3 rounds of about 21 minutes in 10 processes) and then each root refined at both
scalings (about 60 roots, 6 factorizations each). The walk is about 600 points, each two factorizations without the
factors kept. Both are forecasts from the formulas above. Each one that ends must be read at its own log lines: the
starts print as they finish.

## What is not shown

Solutions 15 and 20 have not been run and nothing about their rates follows from this note. The block's truncation is
not removed: solution 11's rate 0 at Im ω needs a larger block, the table's (140, 51) gives 5.5e-5. The state of
solution 20 itself has not been built in 426 bits (the 1447 s above are solution 11's file). The walk was run at 24
pieces at (90, 31) only; its second run at 48 was not made.

## Reproducing

From `solver/inner_conv` in the venv of `requirements-dd.txt`, with the states of `I1326-*` of the raw-data repository.
Solutions 7 and 11 need `--top=1.08`: at 1.05 a copy of a pair lies near the top side and `spectrum` exits 1.

```sh
python3 mode_field_dd.py check STATE5
python3 mode_field_dd.py starts --solution=5 > START5.csv
python3 mode_field_dd.py spectrum STATE5 --J=90 --M=31 --start=START5.csv --out=OUT/s5 --cache=CACHE --procs=3
python3 mode_field_dd.py vs_table OUT/s5/spectrum_J90_M31.json --solution=5
python3 mode_field_dd.py walk STATE5 --J=90 --M=31 --list=OUT/s5/spectrum_J90_M31.json --out=OUT/s5 --pieces=24 --procs=2
python3 mode_field_dd.py starts --solution=11 > START11.csv
python3 mode_field_dd.py spectrum STATE11 --J=120 --M=43 --top=1.08 --start=START11.csv --out=OUT/s11 --cache=CACHE --procs=2
python3 mode_field_dd.py vs_table OUT/s11/spectrum_J120_M43.json --solution=11
python3 mode_field_dd.py tj STATE11 --J=120 --M=43 --cache=CACHE --refine=1
python3 mode_field_dd.py f64 STATE11 --list=OUT/s11/spectrum_J120_M43.json --line=-2.1 --upper=-0.5 --top=1.08
```

`starts` writes the table's rates plus 0.02 and swings plus 0.01 (columns `rate`, `swing`), so that the starts are not
the answers. The known rates at Im 0 and ±ω are added by `spectrum`. Logs of the runs above: raw `I1326-fielddd-sprite`
(choptuik-large-d-raw2).
