# The err of the qd rows and of dd run up6 (#1106)

Status words are AGENTS.md's. Every ± or err below is named: a scatter is the rms departure of rows from a smooth
fit (an estimate of their noise, not a bound), a stored estimate is a number a run recorded, and a bound would be
labeled as one.

## Amendment: machines and bars, written before the scripted runs (2026-12-03 21:10 UTC)

**Machine.** One Fly sprite: 8 cores, 15 GB, Python 3.14 venv from requirements.txt, no `hpkernel` and no Rust
build (the release build needs 24 GB and 31 min, AGENTS.md). Single process at `nice -n 10`, runs under 20 min. So
no solve is rerun: everything is read from stored rows, records and states. Re-solves (M 48, ks, kc, kfreeze,
`set_dmat_corr`, D 27 to 35) need a build machine and are proposed in the report, not run.

**What was read before this amendment.** The issue's table, the closing comment of #1098 it cites, the rows of
`hp/data/delta_all.csv` and `delta_dd.csv`, the 53 qd states' meta, `I940-dh610/qd_window.jsonl`, and
`hp/data/large_d/up70.jsonl`, and a few exploratory polynomial fits of the qd rows and of up6 (scatter about 3e-17
for the qd rows at polynomial degrees 10 to 24; up6's rms falling from 1.6e-15 to 4e-17 when its `dDelta_est` is
added). The bars on those numbers confirm the premise and are not blind. The bars below were fixed before
`hp/err_scatter.py` was run. R3 was refined and R7 added after reading `chain_dM.csv` (two unconverged floor rows)
and `I940-dh610/pilot4`, also before the run.

**The estimator.** Rows sorted by D, fitted by a polynomial of degree p in the variable e = 1/(D - 2), scaled to
[-1, 1], by least squares at 50 digits (mpmath, QR). sigma(p) = sqrt(sum r^2 / (n - p - 1)). The headline sigma is
sigma(p*) at the smallest even p >= 6 where sigma(p)/sigma(p+2) < 1.15 and sigma(p+2)/sigma(p+4) < 1.15. The abscissa
is the f64 value of D (what the solver was given).

**Planted truth (E).** Truth T(e) = 1.6439 + 0.9 e / (1 + 18 e) (a pole at e = -0.0556, as Delta has), sampled at the
real D of the qd rows (n 53) and of up6 (n 149), plus N(0, s0), s0 = 3e-17 (qd) and 4e-17 (up6), 200 seeds.

| id | check | pass |
|---|---|---|
| E1 | sigma / s0 over the seeds | median in [0.93, 1.07]; 95% of seeds in [0.75, 1.30] |
| E2 | s0 = 0 | sigma <= 1e-30 |
| E3 | up6 planted with an unconverged error -est_i added, est_i the real rows' `dDelta_est` | rms of the fit to y + est within 1.3 s0; rms of the fit to y at least 10 s0; slope of the residual on est in [-1.1, -0.8] |
| E4 | planted rounding of D: truth evaluated at the decimal D, noise = slope * (D_f64 - D_dec) | the f64-abscissa fit's rms at most 0.2 of the decimal-abscissa fit's |

Controls that must fail (exit 1): `--mutate=deg2` (p = 2) fails E1; `--mutate=sign` (adds +est_i where -est_i was
planted) fails E3; `--mutate=dround` (runs R2's test on E4's data with the abscissas swapped) fails E4.

**Real data (R, U).** Each has a control that must fail.

| id | check | pass | control |
|---|---|---|---|
| R1 | qd rows' sigma (53 rows, D 67.74 to 73.0) | sigma in [2.5e-17, 3.8e-17]; stated err at most sigma / 1e5 | `--mutate=err` (stated err set to 3e-17) fails the second clause |
| R2 | D rounding: rms with the f64 abscissa over rms with the decimal one | at least 0.8 (rounding explains under 36% of the variance) | `--mutate=dround` |
| R3 | M truncation, stored in `hp/data/chain_dM.csv` (M 48 minus M 32; the chain's kfreeze 3 system, not the qd window's kfreeze 13) | every converged row (conv48 = 1) at D >= 60 below 1e-20, so the term is under sigma / 1e3 at D 68 to 73 (log-linear from the D 20.04 row, an interpolation); the D 200 and 240.12 rows are at the quad-double floor, not converged, and left out | `--mutate=M` (a row of 1e-15 put in) fails |
| R7 | Taylor order kt, stored in `I940-dh610/pilot4` (pin 5 pinned system, kt - 4, and kt - 2, 8, 12 at D 71.0) against `pilot3b`'s base solves | every \|Delta(kt variant) - Delta(base)\| below 1e-20 | `--mutate=kt` (a variant's Delta moved by 1e-15) fails |
| R4 | solve quality of the 52 `qd_window.jsonl` records the rows came from (RAW needed) | max final F below 1e-45; delta_qd.csv's starts spread and plan change each below 1e-26 | `--mutate=F` (a record's F set to 1e-20) fails |
| R5 | stored series tails of `up70.jsonl` at ks 130, D >= 67.43: tail_h and tail_c times the solve's largest sens | below 1e-20 | `--mutate=tail` (a tail of 1e-37 put in) fails |
| R6 | residual structure: lag-1 autocorrelation in D order; Welch t of pin 5 against pin 7 starts; correlation with plan steps, Newton steps and seconds | each below 2/sqrt(n) (0.27) in magnitude, t below 2 | `--mutate=pin` (offset 1e-16 added to the pin 7 rows) fails the t test |
| U1 | up6's rms about its fit (deg 10 to 16) without and with +est, and with -est | with +est at most a tenth of without; with -est at least 1.5 times without; slope of the residual on est in [-1.1, -0.8] | `--mutate=sign` |
| U2 | corrected up6 against the other dd runs' floor | up6 corrected rms in [2e-17, 6e-17] | none: reported |
| U3 | the new dd rule err = max(check, \|est\|) | changes no row outside up6 except those listed; at least 95% of up6 rows have \|residual\| <= err | `--mutate=err` (old rule) fails the coverage |
| U4 | up6 offset from up7 (joint fit with a step for up6, rows corrected by +est) | \|offset\| below twice its standard error | reported |

**Exporter (code).** `python3 export_delta_all.py RAW --verify` exits 0 on the regenerated table; `--mutate=scatter`
(the first qd row given its old err) and `--mutate=unconverged` (the first such dd row given its old err) each exit 1.
The qd rule: err is the larger of the kernel gap and the data file's scatter, err_kind "scatter" where the scatter
is larger. The dd rule: err_kind "check" keeps the checks' size and err_kind "unconverged" takes |dDelta_est| where
that is larger.

**Left out.** No README, paper or proof-note edit. No change of any Delta value (up6's `dDelta_est` is not added).
Whether to rerun `track_c.py csv` after the dd err change is the owner's call: it moves the series rows and the weak
pivot's coverage (#805, #806).
