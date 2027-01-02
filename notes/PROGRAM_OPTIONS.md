# Options and limits of the programs

What a session needs to know before it runs one of these programs: which script to use, its options, and where it stops
working. The rules for every session are in [AGENTS.md](../AGENTS.md).

## 1. Inner amplitude series

use `solver/inner_amp/amp_flint_par.py` (and `scan_omega.py`, which calls it), not
`amp_flint.py`. It gives the same digits, 26× faster on one process, and `--procs N` adds worker processes (spawn,
Windows-safe; threads do not help because python-flint holds the GIL). For anything past σ₄ use `--fit phys` at 640
bits (late-order fits with every neighbour family |ν′| ≤ k; the default `legacy` basis, ±2, ±4, ±6 only, biases σ₅ and
wrecks σ₆–σ₈), e.g. `amp_flint_par.py 1.0 15 750 640 --procs 6 --fit phys --mf 6:12`, and compare two J. Check
`sigma_err` in the JSON. `--mf LO:HI` is the range of terms per family the fit scans for its plateau, not a top
harmonic. `amp_flint.py` stays as the serial reference for checks. Its output does not depend on `--procs` from
64914d8 on (#246). Files made before that depend on `--procs` in their last digits (the order in which the workers'
sums were added, #236), so compare those bit for bit only at the same `--procs` and with the code that made them.

## 2. Selection of the inner problem with M harmonics

use `solver/inner_stokes/hier.py` (hierarchical solve; required for M ≥ 5, where
`full_M.py`'s homotopy stalls), or `nested.py` for M = 3. Never a joint solve of all conditions: it is ill-conditioned
(about 10¹⁰) and stops on false near-zeros. hier.py uses 2 processes at most (`--procs 2`), so fill the thread budget
with several jobs rather than one job with more processes. For M ≥ 7 add `--schur` (without it one ulp of B₇ is a
0.3–3% floor on ω); `--verbose=2` prints every level's solves. Killing a hier.py main process leaves its spawn workers
running: on Windows kill the tree, `taskkill /T /F /PID <pid>`.

## 3. Double-double solver (`hp/`)

rebuild with `hp/build.sh` after pulling changes to `hp/src` or `hp/Cargo.toml`.
Our builds are native on every machine (`hp/build.sh` sets `RUSTFLAGS="-C target-cpu=native"`; the Windows recipe in
notes/LARGE_D_MIXED.md sets the same in PowerShell), and CI only checks hp, generic, with no release build.
multidouble relaxes its forced inlining only where the build has the lane features (aarch64, or AVX2 on x86; #1122),
so a generic build is not the code we run. A running far point keeps its kernel until its next rebuild. Its
arithmetic, its multiple-shooting engine (residual, exact Jacobians, jets) and the solvers over that engine (Newton,
chord, GMRES, Levenberg-Marquardt, ANM, the winding count) are the crates multidouble, multishoot and multisolver
(crates.io, versions in `hp/Cargo.toml`, sources and release notes at github.com/nmoinvaz; hp's `model.rs` supplies
the equations, #523). A change to one of them goes into its repository and a release first, then the version here
is bumped. A bump is not bit-checked on our machines: multidouble's own CI checks its
arithmetic's bits, and hp's bit-identity checks run in the workflow `.github/workflows/hp_bits.yml` on GitHub's
runners (Ubuntu, Windows, arm64 macOS), on a pull request that changes hp's crate versions and by hand with `gh
workflow run hp_bits.yml` (`-f checks=ref -f ms=8,16` for a part). They compare `highm_check.py` `ref`, `scaled`,
`lu` and `jets` with the reference files of `I1281-mac/` in the raw-data repository, and the controls of `lu` and
`jets` must fail. hp's Python driver takes its double-double helpers (`dd_add`, `dd_scale`, `dd_axpy`, ...) from
multidouble's Python package, which `hp/build.sh` installs from the repository at the commit `hp/pyproject.toml`
names (it builds with maturin, so it needs Rust and access to GitHub). Nathan's rule: build hp's release module only
on the local machines, never on the cloud, and on Windows only when a task needs it there; `cargo check` and
multidouble's own tests are fine anywhere, and CI's `cargo check --locked --all-targets` (build.yml) is a pull
request's build check. notes/SOLVER_HP.md, "Builds, crates and bit checks", gives the check commands, the history
of the reference files, why every platform gets the same plan, and the build times and memory peaks. γ(D) comes
from `hp/gamma_dd.py` / `hp/gamma_batch.py --procs N`. Its root search is local (around the formula's value): to
count unstable modes, use a winding count of det M(λ) (notes/MODE_COUNT.md, if present).

## 4. Octo-double kernel

`Solver.residual_o`, `residual_jet_o`, `jacobian_o`, `newton_o` and `olu_solve` (sequences of
eight parts, M = 32 only), `anm_run.py --jet_o 1` and `hp/ojet_check.py` (notes/OCTO_DOUBLE.md). Its Python helpers
`od_add_dd` and `od_axpy` come from multidouble's Python package at the commit `hp/pyproject.toml` names, so import
them only on the octo-double path: a runner's older build and package run every other path unchanged.
- `anm_run.py --jet_o 1` forms its series one order at a time by default (`Solver.series_o`, multishoot's
  `JetSession` over hp's equations): the same bits as the jets of growing length (`residual_jet_o`) at about a third
  of their cost at D 253 (#914, `hp/jet_by_order_check.py`). `--jet_by_order 0` uses the jets instead, and a build
  without `series_o` falls back to them with a notice.
- The octo-double exact Jacobian forms two columns per evaluation by default (`Solver.set_octo_tangents`,
  multidouble's `Oun<2>`, multishoot's `jacobian_tangents`): the same bits as one at about 1/1.4 of the time at D 253
  (#921, `hp/jac_tangents_check.py`). `anm_run.py --od_tangents 1` turns it off, and `newton_o` / `jacobian_o` take
  `tangents=` per call.
- The corrector in octo-double is `anm_run.py --corrector od` with `--tol_od` (1e-40; `--qd_it` steps), from
  `hp/octo_corrector.py` (`PinnedO`, `newton_od`, `ElimO`; notes/OCTO_DOUBLE.md 5). Its states have eight parts
  (`save_o`, `load_o`), which `load_q` reads as four. Its checks are `octo_corrector.py planted` and `wall`, with
  the controls `--mutate_offset qd` and `--mutate 10`. Give it `--reseed_o 3` whenever the re-seeder projects
  (`--reseed 2`). Without it the projection is only quad-double accurate, and the corrector stalls at that level,
  2.7e-49 at D 99.875 (#727) and 1.2e-33 at D 200 with `--elim_switch 0` (#713).

## 5. Other matter models

the ℓ-multiplet solver is `solver/matter/dss_ell.py` (a copy-and-adapt of `solver/dss.py`;
ℓ = 0 reproduces it to 9×10⁻¹⁴). Check new field equations symbolically against covariant ones first, as
`solver/matter/struct_eqs.py` does, and validate at D = 4 against published values before continuing in D.

## 6. Computer-assisted proofs (`solver/proof/`)

python-flint (arb/acb) throughout; Lohner-type integration in
`validated_int.py`; Taylor-disc certificates in `lemma6b1_disc.py`. Quote enclosures with endpoints rounded outward.
A first-order (C¹) family integration only tolerates widths of about 0.1% of the radius here; for analyticity over a
region, certify Taylor discs at points instead (their radius is limited only by the nearest singularity).

**Repeating a certificate on another machine.**

- **Reproducing a certificate on another machine or build:** certificates made with the arithmetic of #1159 (`la.py`,
  `detla.py`; `fixed_point_M.py` sha256 prefix 1f1945fa8089f4b1, or 24f385393086c3a8 from 53991f84 on,
  which adds only M = 7 settings) are bit for bit equal on x86-64 Linux, arm64 macOS and Windows
  given the same python-flint and FLINT. Check that with `solver/proof/step5_compare.py` on the outputs of
  `step5_run.py`, not by the bounds: every number must match, apart from the timings. A difference is a defect in a
  call site (`check_la_sites.py` lists them), not rounding to accept.
- **Reproducing a certificate made before #1159 on another machine or build** (#111): the rerun passes when its own
  bound passes, and the stored enclosures cross-load, so that each machine's enclosure gives the same conclusion on the
  other. A bound assembled from upper bounds (`arb.upper()`, mag) moves with every radius: with the integration path,
  which can differ between machines in the last digits, and with each reload of a stored enclosure, since arb rounds a
  stored radius up to its 30-bit mag. So it is not the enclosure of one number, and its balls from two runs may be
  disjoint while both are valid (lemma 6a(5): #104, #110, where both machines ran FLINT 3.6.0). Record the python-flint
  and FLINT versions with every certificate run.

## 7. Large linear solves on Windows

`scipy.linalg.lu_factor` and `lu_solve` crash with an access violation on a matrix
of 3.44 GiB or more (21500 unknowns in f64; 20000, 2.98 GiB, passes) when OpenBLAS uses more than one thread, with
scipy 1.15.3 (OpenBLAS 0.3.28) and with scipy 1.18.1 (0.3.31.dev) alike; numpy's 0.3.34 solves correctly and then
crashes at exit. The multithreaded AVX-512 (SkylakeX) kernels corrupt the heap, and the AVX2 kernels
(`OPENBLAS_CORETYPE=Haswell`) pass at 21500 and 23857 (#423, `I423-win/`, raw 5eaddb4b and 572e606d; reported as
OpenMathLib/OpenBLAS#6252). Run such solves on Windows with one BLAS thread.

## 8. Cloud sessions

A cloud container can restart without warning and end every running process, and it can be reclaimed with its disk. It
has 2 cores, usually shared by several sessions. Its shell reaches only package registries and GitHub, no other website.

## 9. Fits and solves in double-double (`solver/proof/la.py`)

a fit or a solve whose result is quoted goes through
`la.lstsq`, `la.polyfit`, `la.dd_solve`, `la.dd_inv` or `la.eigh` (multidouble's double-double, at the version
`requirements-dd.txt` pins, rounded once to float64), not `np.linalg.lstsq`, `np.polyfit` or an SVD: a float64 fit at
cond 1e14 and above is off by order 1 (`hp/dd_fits.py` was). They refuse (`IllConditioned`) what double-double cannot
keep, and the powers of a design matrix come from `la.fpow_columns`. The package is `requirements-dd.txt` (builds with
Rust); `hp/pyproject.toml` names the same commit, so hp's venv serves both. `python3 solver/proof/fit_audit.py
script.py` runs a script with numpy's fits instrumented and prints each one's condition number and float64 error;
`check_la_sites.py` keeps the scripts of `QUOTED_FITS` free of raw fits.

## 10. The raw-data repositories

There are three, each public. New folders go to choptuik-large-d-raw3 since 2027-01-02, when the second one had reached
5 GB. `hp/raw_sources.py` and `hp/pinned_raw.sh` read the first two. The exporters need nothing from the third one yet;
the first folder there that an exporter reads has to add it to both.

Raw output is never committed to this repository: `python3 raw_type_files.py check` (Lint workflow) fails on a tracked
npz, log or jsonl file that `data/raw_type_allow.csv` does not list, and the list holds only files added before
2026-10-27 and the few that CI or a certificate reads. A script in main that reads raw output takes its directory as
an argument, and a documented command that needs one states the clone step. The old `raw/<name>` branches were moved
into folders of the same name on 2026-10-27 with their commits, so a citation "raw/T76 84517a1" means folder `T76/`,
at commit `84517a1` of the first raw-data repository; its INDEX.md lists every folder. Its history was made linear on
2026-11-10, which changed every hash, so a raw hash cited before then (in an issue, a comment or an older commit) is
found in its HASH_MAP.csv. The long-running writers (`hp/scan_hp.py`, `hp/lowD_highM.py` with `--states`,
`hp/gamma_batch.py`, `hp/modecount_test_zeros.py`, `hp/modecount_test_axis.py`, `hp/relayout.py`, `hp/scan_qd.py`,
`hp/qd_planted.py`, `hp/lowD_highM_leg.py`, `solver/inner_amp/amp_flint_par.py`, `scan_omega.py`, and in
`solver/inner_stokes/` `argcount.py` (`--out`, `--cache`), `value_mp.py batch`, `zero_mp.py` and
`start_path.py --out`) refuse an output path outside a task folder of that repository (`hp/raw_out.py`;
`--allow_unraw` for tests and scratch only).
