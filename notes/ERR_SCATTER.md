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

## After the first run (2026-12-03 21:20 UTC)

The premise does not hold for the qd rows. Their scatter about a smooth fit is 4.84e-24, not 3.0e-17, and the stated
2.4e-23 is 5 times that. The 3.0e-17 is the rms difference between each stored part's decimal text and the f64 it
names (3.14e-17 on the 53 `Delta_q0`): a part read as `mp.mpf("1.791543233492108")` instead of
`mp.mpf(float("1.791543233492108"))` carries up to half an ulp of its first part. `hp/sing_data.py:38` read
the parts so (it uses `dd_parts.part` now), and so do 19 lines in 13 other files of main (list below). The work
stopped here: the qd err rule was not changed, and neither the exporters nor the tables were regenerated.

### The pre-registered bars against the data (hp/err_scatter.py, logs in the report)

| id | result | verdict |
|---|---|---|
| E1-E4 | pass at 200 seeds; each control (deg2, sign, dround) exits 1 | the estimator recovers a planted scatter, a planted unconverged error and a planted rounding of D |
| R1 | sigma 4.84e-24, stated 2.4e-23, ratio 0.2 | **fail**: the bar was [2.5e-17, 3.8e-17] |
| R2 | sigma with the decimal abscissa 9.3e-18, with the f64 one 4.8e-24 | **fail** as worded; the rows lie on a smooth curve only at the f64 D the solver was given, so D rounding is not a cause |
| R3 | stored M 48 - M 32: 2.3e-25 to 3.1e-25 at D 80-150 (converged), log-linear 2.2e-24 at D 68 and 8.6e-25 at D 73 | **fail**: the bar was sigma / 1e3, set from the false sigma. The term is 0.2 to 0.5 of sigma |
| R4 | 53 of 53 records, max final F 9.4e-52; starts spread max 8.9e-28; plan change max 7.5e-28 | pass; control (F of 1e-20) exits 1 |
| R5 | tail_h * sens at most 2.9e-23, tail_c * sens at most 8.3e-41, D 67.44-67.79, ks 130 | pass; the control as first written (a 1e-37 tail, 1e-22 after sens) was below the bar and did not fire, so it is 1e-34 now and exits 1 |
| R6 | lag-1 autocorrelation -0.226, pin 5 against pin 7 t = -0.14, correlation with plan steps -0.246, Newton steps -0.082, seconds -0.109 (bound 0.27) | pass; control (offset on pin 7) exits 1 |
| R7 | kt - 4, kt - 2, 8, 12 against the base solves, D 68.5 and 71.0: at most 4.2e-29 | pass; control (1e-15) exits 1 |
| U1 | up6's sigma 1.6e-15 falls to 5.7e-18 with +dDelta_est and rises to 3.2e-15 with -dDelta_est; slope of the residual on est -0.927 (planted: -0.926) | pass; control (sign) exits 1 |
| U2 | corrected up6 sigma 5.7e-18; the bar [2e-17, 6e-17] was the artifact's floor | **fail** |
| U3 | the rule max(check, \|est\|) changes 34 up6 rows and one outside it (local-up17, D 60.962646, est 2.8e-15 against 2e-15); 41 of 149 rows within err of their own uncorrected fit | **fail**: that fit is contaminated by the rows' own errors; see P4 |
| U4 | up6 offset from up7: 6.0e-15 +- 7e-16 uncorrected, 6.24e-15 +- 3.4e-17 corrected | **fail** as worded: the step is real and is the freezing cut, which README "How good the values are" places at up to 5e-15 from D 35.35 |

R1, R2, R3, U2, U3 and U4 are left as run. No bar was loosened.

### Post-hoc checks, written after seeing these numbers (`err_scatter.py premise`)

| id | check | result |
|---|---|---|
| P1 | an exact smooth curve stored as two f64 parts, read back from their text | sigma 4.8e-17 as text, 4.8e-33 as f64: the reading alone makes the issue's number |
| P2 | the qd rows | sigma 2.97e-17 as text (the issue's 3.0e-17), 4.84e-24 as f64 and 4.84e-24 from `delta_all.csv`'s own `Delta` column (an independent route); sigma / err 0.2, bar 10; control (`--mutate=decimal`) exits 1 |
| P3 | dd runs up7-up12 (`premise`), local-up14 and T48-up70 (`table`) | sigma as text 3.6e-17 to 4.2e-17 for up7-up12 and 4.38e-17, 4.30e-17 for local-up14 and T48-up70, which is the issue's "37 to 57 times" against 2e-15; as f64 3.2e-21 (up7), 5.4e-20, 3.0e-19, 6.8e-19, 2.4e-18 (up12), 1.7e-17 (local-up14), 2.0e-17 (T48-up70) |
| P4 | the rule on up6 against a reference curve fitted to the rows corrected by +est | rows within err of it: the checks alone 0.78, max(check, \|est\|) 0.87, the proposed rule (`err_rules.dd_err`: check + \|est\| where \|est\| exceeds the check, err_kind "unconverged") 1.00; control (`--mutate=old`) exits 1 |

P4's first version also required the checks alone to cover under 0.5; they cover 0.78, and that clause was dropped
after the run in favor of the control. It first scored `check + |est|` on every row; `err_rules.dd_err` now applies it
to the unconverged rows only, which is the proposal. `dd_err_max` is the amendment's rule, kept for U3.

### Up6

Its rows were accepted once |dDelta_est| was below 1e-14 with the weak directions held on their trend
(notes/SOLVER_HP.md, footnote to the error table), and README "How good the values are" says they carry up to 1e-14.
The table's err is the checks' 1e-16. In the records: median final |F| 5.0e-15 and max 1.7e-11 (up7: 2.8e-26); 37 of
149 rows have |dDelta_est| above 1e-16, 19 above 1e-15, the largest 9.1e-15. The scatter (1.6e-15) is that error: the
residual follows -dDelta_est (r = -0.96), and adding it leaves 5.7e-18. The step of 6.2e-15 to up7 is not an error of
up6's solves: it is where the frozen-harmonic cut sets in (D 35.35).

### The unconverged rule (#1178 M4)

The continuation rows' err is the checks' size, and, where |dDelta_est| exceeds it, the checks' size plus |dDelta_est|
(err_kind "unconverged"; `err_rules.dd_err`, which `export_dd.py` reads). It applies to 35 of the 1199 rows, 34 in up6
(D 26.899206 to 35.19795, accepted at |dDelta_est| below 1e-14) and one in local-up17 (D 60.962646, where the
sensitivity is 1.3e14), and their err is 2e-16 to 9.2e-15. After it no row has |dDelta_est| above its err. The 131
rows below D 26.83 record no dDelta_est and keep the checks' size. The check `dd_unconverged` reads these numbers from
`data/delta_dd.csv`.

Track C reads these rows. It is fitted on the rows of kind dd (from D 8.25), qd and chain_fit of `data/delta_all.csv`
(`dd_parts.in_series`, by the row's kind), and the qd rows had left its input on 2026-11-17, when their err_kind
changed from "starts" to "kernel" and the selection tested that string. They are back, with the 35 unconverged rows'
larger sigma and the kfreeze 21 rows of #1186, so the series of notes/LARGE_D_WALL.md "Track C" moved at D 250, 300
and 400 and its E grew by 2% to 9%, in one step. The check `series_input_kinds` fails when a kind is missing from the
input, and `check_numbers.py --selftest` drops each kind in turn.

### The dd err at D >= 36

2e-15 is the cut's smooth error (README: up to 5e-15 from 35.35 to 37, about 1e-15 from 40 to 60), not a scatter, and
the frozen points' own scatter is 3e-21 to 2e-17 (up7 to T48-up70), 100 to 1e6 below it. README already says "scatter
about smooth local fits is only 3-7e-18 at D = 45-60.1".

### What the qd err contains and does not

The qd rows' err is the build-to-build gap of the same discrete system (2.4e-23, `kernel`) plus the freezing cut
(`kernel + cut`, below). The gap's scatter is 4.8e-24. They are solved with the same freezing (kfreeze 13) as the dd
rows above D 35, whose err carries the cut, except the 25 rows of D 68.0 to 70.114552: their Δ is the kfreeze 21 polish
and their err is the gap plus |c21| plus the route difference (`kernel + c21 + route`, 2.8e-23, below). Stored terms of
the discretization, all but the cut outside the qd err:

| term | value | source | status |
|---|---|---|---|
| M 48 - M 32 | 2.3e-25 to 3.1e-25 (D 80-150), 2.2e-24 at D 68 (interpolated) | `chain_dM.csv` | measured on the kfreeze-3 chain, interpolated |
| horizon and centre series tails times the solve's gain | at most 2.9e-23 | `large_d/up70.jsonl`, dd | stored estimate |
| Taylor order kt | at most 4.2e-29 | `I940-dh610/pilot4` | measured, pinned system |
| the horizon series' 1/k rounding | +1.743e-25 at D 73 | notes/EXACT_RECIP.md | quoted, not recomputed |
| the freezing cut (kfreeze 13) | c(13) = Δ(kf 13) − Δ(no cut) = +1.0370e-15 (D 68), +9.913e-16 (D 70.1146), +9.2997e-16 (D 73), linear in D (a quadratic through the three differs from the line by 1.3e-4 of c at most); kf 21 leaves 3.6e-24 to 4.0e-24 | `hp/data/freezing_cut.csv`, raw `I1176-dh170` | measured in quad-double at three D, in the err of the rows of D 67.7 to 73.3 as c(D) (interpolated between the three D), except the 25 rows that take the kf 21 value; the no-cut Δ is the polish chained from kf 21 (from kf 17 at D 73) |

The cut is 4e7 times the kernel gap, and the qd rows' err (the kernel gap) left it out until it was measured (#1176).
Their err is now the kernel gap plus c(D), and so is that of the three pinned quad-double rows, with err_kind "kernel +
cut" (an estimate: c is interpolated between the three measured D and its no-cut Δ is chained). No Δ moved. The other
terms are below the cut and stay outside the err.

The 25 rows of D 68.0 to 70.114552 (the 24 qd rows and the pinned row at 70.114552) take the kfreeze 21 value instead
(`hp/kf21_rows.py`, `hp/data/delta_kf21.csv`, raw `I1176-dh170`, BAR.md B9 and B10): each stored state was polished in
quad-double at kfreeze 13, then 17, then 21, and every stage converged to |F| ≤ 1e-50. The kf 13 polish returns the
stored Δ to 6.9e-28 at most, and for the 24 quad-double rows Δ(kf 21) lies within 9.3e-6 c13 of the stored Δ less c13(D)
(bar: err plus 0.15 c13). Their Δ moved by about −c13, and their err is the kernel gap, |c21| at the measured D nearest
(3.6e-24 to 4.0e-24) and the route difference at the nearest of D 68, 70.1146 and 73 (kf 21 straight from the kf 13
polish against through the kf 17 polish: 9e-48 to 2e-46), 2.8e-23, err_kind "kernel + c21 + route". That is an estimate:
c21 is the cut's remainder at kf 21 and not an error bar on the no-cut Δ, the two routes share the code, the kernel and
the stored state, and the near-null cluster of J remains. B1 is not applied at the pinned row, whose stored Δ is
double-double and whose err is its gap to the quad-double value.

The three pinned quad-double rows of D 72.0, 72.4 and 73.1 are one-step values (T84-mac `pinned7_dz`: no |F| after the
step, dz 1.6e-9 to 6e-8). Their kf 13 polish moves Δ by 2.4e-23 at D 72.0 (stalls at |F| 2.7e-19), 3.8e-24 at D 72.4
(converges) and 4.6e-20 at D 73.1 (stops at |F| 7.4e-18; a lower bound). Their err is the larger of the kernel gap and
that move, plus c13(D), err_kind "one-step + cut" (an estimate). Of the 57 qd-valued rows, D 73.265722 is also a
one-step value (`pins qd + cut`); it was not polished.

### Other sites that read the parts as text

`hp/track_c.py:70` (sigma floored at 1e-16, so the fit sees up to 1e-16 of noise), `hp/chain_vs_series.py:35`,
`hp/qd_remainder.py:28`, `hp/dd_fits_mp.py:52`, `hp/form_s.py:419`, `hp/jump.py:119`, `hp/track_c_fold.py:107`,
`hp/track_c.py:356`, `hp/lowD_highM_report.py:55,253,256`, `hp/chain_dM.py:454`, `solver/basics/eeg_gap.py:47,67`,
`check_numbers.py:2911,2980`, `matter/sigma_ms/chain_table.py:61` and `tables.py:67,117`. Each reads a printed f64 as
decimal text; whether that matters depends on the precision the site works at, which was not checked site by site. None
was changed.

### The err_terms companion table (#1178 section 6)

The terms each err is formed from are not columns of `hp/data/delta_all.csv`. They are in `hp/data/delta_err_terms.csv`:
one row per row of `delta_all.csv`, in its order, keyed by `D` (unique in both files), with `err_bound`,
`err_estimator`, `err_xcheck`, `err_rule`, `err_class` and `err_terms` after the key. The reason is size. With the six
columns `delta_all.csv` was 654 KB, and GitHub states "Our rendering only works for files up to 512KB" (docs.github.com,
"Working with non-code files"), so the table stopped rendering. Without them it is 452 KB, byte for byte what it was
before the columns. `export_delta_all.py` writes both files and `--verify` checks both (`--mutate=companion` drops the
companion's first row). `err_classes.py` reads the companion by `D` and fails on a row in one file only, a repeated `D`
or a different order (C13; its control `companion` drops the first row). `check_numbers.py` keeps both files under
524288 bytes (`delta_table_size`; its `--selftest` mutation pads `delta_all.csv` over it).

### The gamma table (#1178 section 6b)

`hp/data/gamma_all.csv` (`hp/export_gamma.py`, which needs no raw data) is gamma in the same record format: 211 rows (32 low-D,
16 at high M between D 3.125 and 3.475, 3 tau-mapped, 41 on the tilted states, 17 on the stretched grid, 67
continuation D from `gamma_dd.jsonl` and `local/gamma_dd.jsonl`, the local file's where both have a D), with the six columns of
the companion table beside `err` and `err_kind`. The stretched-grid rows are #1274's readings on #1302's states, read from raw
by `hp/export_gamma_tilted.py` into `hp/data/gamma_stretched_lowD.csv`, per M′. The high-M rows are #1070's `lowD_gamma.py`
records at M 96, 128, 160, 256 and 320, read from raw by `hp/export_gamma_highM_lowD.py` into `hp/data/gamma_highM_lowD.csv`.
The 35 large-D rows are #1323's and #1274's readings on the stored large-D states, `hp/data/gamma_form_s.csv`
([GAMMA.md](../GAMMA.md) 1.2). They have no `err`: one M, one solve each.
Two terms are registered. `gamma dM` is the difference of
two resolutions at one D, a cross-check: 6 low-D rows, 8 high-M rows, the 2 tau rows (equal to the file's
`gamma_change_from_lower_Mp`), the 6 tilted rows with a lower-M partner, the 5 stretched rows with a lower-M′
partner (W56, W66, W102 and W126 at M′ 320 against 256, W102 at 384 against 320) and the 4
continuation D that have an M 48 re-solve (D 20.04, 30.07, 40.02, 50.01).
At D 3.35 and 3.4 the high-M pair's two states also differ in their nodes, so there `gamma dM`
mixes M with the node layout. `gamma root` is brentq's tolerance carried to gamma, an estimator (the records do not store `xtol`;
find_lam's default is used). A row without `gamma dM` lists it as `missing` and has no `err`, since the root tolerance alone,
2.9e-15, is not an error bar for gamma: 178 of the 211 rows. No term for the node layout is
registered, because no code forms one. `make_all_values.py` takes the gamma rows' `err` and `err_kind` from this
table and lists the continuation rows. The tau rows' err is now printed to two digits (2.9e-8 for 2.874399e-8).
