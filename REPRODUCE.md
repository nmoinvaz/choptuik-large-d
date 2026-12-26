# Reproduce

`./reproduce.sh` reruns the headline numbers and prints PASS / FAIL / SKIP for each check, with the expected value next
to the computed one. Its 14 checks (13 without the hpkernel module) are:

- the data and the Values table;
- the rational formula;
- Δ∞ from five analytic fits on all cleaned points;
- the held-out test (fit on D ≤ 45, predict 45–61);
- the theory checks of Propositions 1–3, the Stokes constant C(n,s) and both inner-multiplier methods.

It takes about 6 minutes on a busy 2-core machine and 2–3 on an idle laptop, and `--full` adds the Proposition 4 check
(15, or 14 without hpkernel).

The tools that the text names as the source of a number take inputs (a state file, M and A and ω, a path) and are not
run bare. Their usage lines, with every option in the docstring, are `python3 hp/gamma_dd.py out.jsonl STATE.npz ...`,
`python3 hp/modecount_test.py STATE.npz`, `python3 hp/gamma_m48_gap.py solve|analyze|qd|lam|lamres ...`,
`python3 solver/inner_amp/amp_flint_par.py wf K J [prec_bits] [--procs N] [--fit phys ...]` and
`python3 solver/inner_stokes/hier.py M A wf [--fixA] [--x=...] [--schur] ...`.

It needs numpy, scipy, mpmath and sympy. Two parts are optional and skipped if missing. They are python-flint (the
Borel–Darboux check) and the compiled double-double kernel (the checks on saved solutions), which is built with
`hp/build.sh` and needs Rust and maturin.

The saved solutions in `hp/data/states/` (53 states, about one per unit of D from 8.25 to 60, about 1 MB) are what the
profile scripts read (`hp/states.py`). `hp/dinf_budget.py` tabulates how Δ∞ moves with model, degree, fit range,
cleaning and data snapshot.

## Software: the Rust kernel

The kernel, its backends, its use from Python, the double-double residual, the exact Jacobian and growth-mode
matrix, the build and tests, the performance notes, the file layout and the limits are in [SOFTWARE.md](SOFTWARE.md).
The requirements and setup steps are in [SETUP.md](SETUP.md), with the Python packages in
[requirements.txt](requirements.txt). To build:

```sh
pip install .                     # maturin build, enables the python feature
cargo test --release              # backend equivalence tests, no Python needed
python tests/test_bindings.py     # bindings test, after pip install .
./build.sh main                   # wheel into dist/, plus ablation variants with ./build.sh all
hp/build.sh                       # double-double solver, built for this machine's instruction set
```

The [Taylor step benchmark](hp/src/fill_bench.rs) compares two ways to store scratch coefficients. hp's default
layout groups each lane vector's orders together so that a Cauchy sum touches fewer memory pages, following Goto
and van de Geijn.[^1] The spectral derivative still reads a full grid at each order.

## Raw data

The raw output of the runs (solver states, per-point records, attempts files, checkpoints and logs) is in two separate
repositories, one folder per task and machine: [choptuik-large-d-raw](https://github.com/nmoinvaz/choptuik-large-d-raw)
up to 2026-12-26 and [choptuik-large-d-raw2](https://github.com/nmoinvaz/choptuik-large-d-raw2) after that. A folder is
in one of them only. The INDEX.md of each
([first](https://github.com/nmoinvaz/choptuik-large-d-raw/blob/main/INDEX.md),
[second](https://github.com/nmoinvaz/choptuik-large-d-raw2/blob/main/INDEX.md)) says what each folder holds. This repository keeps the code and what is derived from the runs (CSVs, graphs,
notes), plus the raw files that its scripts and checks read in place. A note or script that cites "raw/T76 84517a1"
means folder `T76/` at that commit of the repository that holds it. Commands that need raw data clone it beside this
repository:

```
git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw
git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
```

Files that were moved out of this repository are listed with their new paths in the first one's
[MOVED_FROM_MAIN.md](https://github.com/nmoinvaz/choptuik-large-d-raw/blob/main/MOVED_FROM_MAIN.md).

[^1]: K. Goto and R. van de Geijn, [On Reducing TLB Misses in Matrix
    Multiplication](https://www.cs.utexas.edu/ftp/techreports/tr02-55.pdf), FLAME Working Note 9,
    University of Texas at Austin (2002).
