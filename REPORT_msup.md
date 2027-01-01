# multishoot 16.0.0 in hp, modecount_cx, rtshoot and sigma_ms

**Verdict.** hp, modecount_cx and rtshoot move to 16.0.0 with bit-identical results. sigma_ms is ported (35 lines) and
passes its known cases, but not bit for bit: quad-double Delta at eta 7 moves by 1.05e-40 (multidouble 9.0.0's new
division), and the planted-truth figures quoted in matter/SIGMA_DSS.md come out differently, inside the pass bars.

## Programs

| program | old pins (multishoot, multidouble, multisolver) | new pins | lines | test | result | control |
|---|---|---|---|---|---|---|
| hp | 15.0.0, 10.11.0, 0.12.0 | 16.0.0, same, same | +6 -6 with modecount_cx | cargo test; highm_check ref, scaled, jets, lu | 69 passed, 11 ignored on both; every compared bit equal | ref --resample=numpy, jets --mutate=kappa, lu --mutate=norefine: exit 1 |
| hp/modecount_cx | 15.0.0, 10.11.0 | 16.0.0, 10.11.0 | (above) | modecount_check on up_D9.0000 and up10_D53.7914 | logs and jsonl equal apart from times | --quick --mutate=dmat: exit 1 on both |
| solver/rt/shoot | 14.0.0, 10.5.1, 0.11.0 | 16.0.0, 10.5.1, 0.12.0 | +6 -7 | cargo test few-sizes; 19 cases | 35 passed on both; 34 files equal apart from one wall-clock figure | modes --mutate=coef: cmp exit 1 |
| matter/sigma_ms | 1.2.2, 4.2.1, none | 16.0.0, 10.11.0, 0.12.0 | +24 -11 | planted, band, mode, eta 7, eta infinity | every case and mutation gave the wanted exit | planted --mutate gamma, sigma_h, dropcol, qd_state: exit 1 |

Pins raised because 16.0.0 requires it: rtshoot's multisolver, and sigma_ms's multidouble (10.11.0, hp's version).
sigma_ms now uses multisolver for Newton's step. SOFTWARE.md names no versions; notes/CRATE_SURVEY.md has two new lines.

## Commits (wip/i1326-msup)

    f4c0ac495 hp: move hp and modecount_cx to multishoot 16.0.0
    00294d7fc solver/rt: move rtshoot to multishoot 16.0.0
    af712ed4f matter/sigma_ms: move to multishoot 16.0.0
    b41857856 notes: record the multishoot 16.0.0 pins

Raw: choptuik-large-d-raw2, I1326-msup-mm5, commit da505001. The scripts are in its scripts/.

## Commands

| command (scripts/) | exit | decisive line |
|---|---|---|
| build_hp.sh, old and new | 0, 0 | 1599 s each |
| run_hp_checks.sh: ref, scaled, jets, lu | 0 | ref 192 outputs, jets 28, lu 31 bit-identical |
| run_hp_checks.sh: three controls | 1 each | 48/48, 28/28, 16/20 differ |
| run_hp_test.sh, old and new | 0, 0 | 69 passed, 11 ignored |
| run_modecount.sh, old and new | 0, 0; control 1, 1 | "check 2: the matrices at 1.7 differ" (control) |
| build_rt.sh, run_rt_cases.sh | 0 | full, harm16, harm8, f64, dtn, dd exit 1 "NOT SOLVED" on both (reduced resolution) |
| run_sm_cases.sh, new | as wanted | PLANTED PASS |
| run_sm_cases.sh, old | as wanted up to mode_rate_lu | stopped by me in mode_rate_centre |
| run_sm_eta.sh, old | 0, 0, 0 | eta7_qd, eta7_seed, etainf |

## What changed in sigma_ms

Double-double Delta: old and new pins agree to 1.7e-31 (eta 7) and 7.6e-32 (eta infinity). The new values match the
stored ones to 1.6e-31 and 1.2e-31. (The stored I639 eta-infinity Delta string holds the high word only, the old
printing fault noted at run_eta.py:46; the comparison uses its hi and lo.)

**Quad double, eta 7, M 32.** The old build here reproduces the stored Delta_qd to all 60 digits. The new one differs
by 1.05e-40. |F| is 1.0e-58 in three steps and qd - dd is 1.17816e-31 on both, as the note states.
Max |F| of each build's residual at each build's state:

| multishoot | multidouble | old state | new state |
|---|---|---|---|
| 1.2.2, 6.0.0, 8.0.0, 8.1.0 | 4.2.1, 7.1.0, 8.0.0, 8.0.0 | 1.09e-58 | 2.31e-41 |
| 8.1.0 | 8.2.0 | 1.09e-58 | 2.31e-41 |
| 9.0.0, 10.0.0, 16.0.0 | 9.0.0, 10.0.0, 10.11.0 | 2.31e-41 | 1.00e-58 |

multishoot 9.0.0 differs from 8.1.0 only in Cargo.toml, so the change is multidouble 9.0.0: nmoinvaz/multidouble#294,
"dd, qd: divide with fused remainders, within u^2 and 2 u^4". Which residual is right was not measured. 2e-41 is far
above quad-double rounding, so one of the two is wrong at that level. The new division states a bound and the old `/`
was QD's sloppy divide, which suggests the old one; that is an inference. No stored value was changed.

**Planted truth, M = 8** (the note's figures, this machine on the old pin, the new pin):

| figure | SIGMA_DSS.md | old | new |
|---|---|---|---|
| dd max \|F\| | 6.5e-32 | 6.47e-32 | 9.86e-32 |
| dd max \|z - z*\| | 3.2e-30 | 3.17e-30 | 1.48e-29 |
| dd Delta - Delta* | 1.6e-30 | 1.58e-30 | 1.48e-29 |
| qd max \|F\| | 1.2e-59 | 1.20e-59 | 1.34e-58 |
| \|Delta_qd - Delta_dd\| | 4.1e-30 | 4.09e-30 | 1.73e-29 |
| qd Delta - Delta* | | -2.52e-30 | -2.52e-30 |

The bars (dd 1e-28, qd |F| 1e-50) are met. The note's figures are now those of the old pin. The note was not edited.
This difference was not bisected.

**mode.json.** Two of 42 values differ: c4.det[1][2] -715.0915981984 -> -715.0915964773 (2.4e-9 relative) and
c4.det[2][2] by 2.6e-12 relative. mode_check exits 0 on both. SIGMA_DSS.md does not quote them. Not bisected.

## Decisions on converged and at_floor

No code of ours builds an OrbitReport, reads at_floor, or calls multishoot's orbit or flow solvers in these four
programs. Every `converged` below comes from a multisolver report.

| place | can the decision change |
|---|---|
| hp/src/python.rs:2832, 3069, 3275 (returned to Python) | no, multisolver stays 0.12.0 |
| solver/rt/shoot/src/galerkin.rs:250 | only through multisolver 0.12.0's stricter tol_dz stop; its direct factors always pass it |
| solver/rt/shoot/src/main.rs:941, 961, 973, 981 | the same; outputs equal |
| solver/rt/shoot/src/main.rs:1404 (the walk) | takes the flag of solve, as at line 981 |

solver/newmath/flow_period was not touched.

## Not done

- sigma_ms's `cargo test` was not run on either pin.
- The old pin's mode_rate_centre and mode_rate_steps mutations were not run.
- The planted and mode.json differences were not bisected.
- CI (build.yml, hp_bits.yml) has not run. Everything here is arm64 macOS.

## Limits

At most 4 threads at nice 10. **Memory went over 8 GB:** the hp release build's largest process was 13.7 GB, two builds
side by side. The task states a 4 h cap and the general rules 8 h; I kept the 4 h.

## Proposed findings row

numerical evidence: sigma_ms's quad-double residual depends on multidouble's division: from 9.0.0 the old eta 7 state
has |F| 2.3e-41 instead of 1.1e-58, and Delta_qd moves 1.05e-40. Double-double Delta agrees to 2e-31. hp and rtshoot
are bit for bit unchanged on multishoot 16.0.0.

relations.csv: no row on this found; none proposed.

## Proposed issue comment

hp, modecount_cx and rtshoot are on multishoot 16.0.0 with bit-identical results, and sigma_ms is ported. sigma_ms's
quad-double Delta at eta 7 moves by 1.05e-40 because of multidouble 9.0.0's division, and its planted-truth figures
change inside the pass bars. Branch wip/i1326-msup.

## Recommended tasks

1. Test multidouble's old and new quad-double division against mpmath on the operands of sigma_ms's residual.
2. Rerun sigma_ms's planted check and note figures on the new pin, once 1 is settled.
