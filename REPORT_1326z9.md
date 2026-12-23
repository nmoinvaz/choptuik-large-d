# #1326 z9: the second zero with nine harmonics

## Verdict

The M = 9 rule has its second zero at A = 3.668607059, w/w_inf = 1.098976811 (numerical evidence: multiprecision
Newton, no certificate). The full step of the final record is 3.6e-10 in A and 2.9e-10 in w/w_inf (bar 1e-8). Radius
0.09 gives the same zero within 6e-11 (bar 1e-7). The zeros read from five tuned records spread by 2e-9 in A and 5e-10
in w/w_inf; that is the numerical error I would quote, not an enclosure.

Against the ten-solve limit (A 3.6685113, w/w_inf 1.0988427):

| M | A - limit | w/w_inf - limit |
|---|---|---|
| 7 | +3.2e-5 | -1.13e-3 |
| 9 | +9.6e-5 | +1.34e-4 |

w/w_inf is inside t5's 3e-4, on the far side from M = 7. A moved away from the limit. The steps do not yet shrink by
a steady factor, so M = 9 does not test the agreement below about 1e-4.

Forecasts:

| forecast | w/w_inf at M = 9 | A at M = 9 |
|---|---|---|
| t5: 1.0989 +- 1e-4, 3.6685 +- 1e-4 | hit | missed (1.07e-4 off) |
| t5: at most a tenth as far from the limit as M = 7 | missed (0.119) | |
| mine, first: 1.0990 (1.0986 to 1.0993), 3.6684 (3.6682 to 3.6687) | hit | hit |

Also mine: |F9/F7| 0.082 (hit, 0.082183), |delta_7/delta_5| 0.05 to 0.25 (hit). The time was missed: I forecast the
zero by 14:30 UTC (13:00 to 17:00) and had it about 21:30.

The M = 9 distance in w/w_inf is 0.119 of the M = 7 one; at the known zero that ratio is 0.022.

## The zero by M

`solver/inner_stokes/data/second_zeros_by_M.csv`:

| M | A | w/w_inf | kappa_w | g | limit_A | limit_w |
|---|---|---|---|---|---|---|
| 3 | 3.770594553 | 1.128592497 | | | | |
| 5 | 3.661910241 | 1.102974183 | | | | |
| 7 | 3.668543093 | 1.097717518 | +0.205 | 2.50 | 3.668162 | 1.096360 |
| 9 | 3.668607059 | 1.098976811 | -0.240 | 2.92 | 3.668608 | 1.098733 |

limit_A and limit_w are the geometric estimator. They are not error bars.

## delta_7 and the control

- |delta_7| = 3.02e4 and |delta_7/delta_5| = 0.163 at radius 0.10 (0.035 at the known zero).
- The coupling-flip control (`m7_zero_mp.py run --M=9 --mutate=coupling`) reached no zero, but it is a weak pass.
  Both finished iterations moved only the harmonics, so (A, w) never left the M = 7 zero. |g| went 6.1, 5.7e-2 and
  the harmonics went from 0.28 to 12.8. The third evaluation had not finished after 67 minutes, its ray step down
  to 5e-6 (flipped system near a singularity, my reading). I stopped it (exit 143). No (A, w) zero of the flipped
  system was computed.

## Commits (branch wip/i1326-z9, from origin/main faf35ad5)

- a9c5114e inner_stokes: add the second zero's table to zeros_by_M.py
- c9a3c691 inner_stokes: add the second zero at M = 9
- 366a20be inner_stokes: update the M = 9 row from the better-tuned record
- the report, last (to be dropped)

Raw: choptuik-large-d-raw `I1326-macm3/z9/`.

## Commands

`P=/Users/nathan/Source/venv-360n/bin/python`, `O=~/Source/out-1326z9`, `R=` a clone of the raw repository (here
`$TMPDIR/rawx`, a git archive of the files read). Solver commands run from `solver/proof` through `bin/run.sh` (one
thread, nice 19); each log ends with its exit code.

| command | exit | decisive line |
|---|---|---|
| `m7_zero_mp.py run --M=7 --p=<M = 7 second zero>` | 0 | `it 0: \|g\| 1.044e-20`, the stored value |
| `m7_wind.py tune --M=9 --rho=0.10` at the M = 7 second zero | 1 | `max_evals after 14 evaluations`, r1 not converged |
| `m7_wind.py tune --M=7 --rho=0.10` at the M = 5 second zero (for delta_5) | 0 | `converged after 8 evaluations` |
| `bin/jac.py 9 RHO in/P.txt OUT.json` (each M = 9 record) | 0 | r1, sH, S, C |
| `bin/fdS.py jac9_zs7.json jac9_fd3_A2.json jac9_fd3_w2.json fdS3.json` | 0 | S/S7 - 1 from +1.4% to +2.7%, PASS |
| same with `--mutate=swap` | 1 | S/S7 - 1 from -7.4 to -1.2, FAIL |
| `bin/zero.py jac9_z5b.json jac9_z5.json fdS3.json zero9_r010.json` | 0 | `step dA -3.629e-10 dw 2.868e-10`, PASS |
| `bin/zero.py jac9_z3e.json jac9_z3d.json fdS3.json $TMPDIR/ctl.json` (control, a point off the zero) | 1 | step 5.5e-7, FAIL |
| `bin/radius.py jac9_z5b.json jac9_z5b_r09.json fdS3.json` | 0 | `dA +8.332e-12 dw +5.135e-11 PASS` |
| same with the rho 0.09 record at z7, `jac9_z7_r09_2.json` (control) | 1 | dA +9.6e-05, dw +1.7e-04, FAIL |
| `zeros_by_M.py second --raw=$R --m9=$R/I1326-macm3/z9/zero9_r010.json` | 0 | M = 3, 5, 7, 9 within 4.3e-10 of the stored rows |
| same with `--mutate=start` | 1 | M = 7 differs by 3.9e-05, FAIL |
| `zeros_by_M.py r1 --rec=$O/jac9_z7d.json` | 0 | `\|r_1\| = 3.019808e+04` |
| `bin/report_numbers.py` | 0 | the distances and ratios above |
| `m7_zero_mp.py run --M=9 --mutate=coupling` (control, resumed twice) | 143 | stopped; `max\|H\|` 12.8, no zero |

From the worktree root, after the last code commit (`solver/proof` for the last):

| check | exit | decisive line |
|---|---|---|
| `wrap_prose.py --since origin/main` | 0 | 0 of 164 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 52 results |
| `check_links.py` | 0 | 1702 links checked, 0 broken |
| `make_doc_index.py write`, then `check` | 0, 0 | `check: pass`; no file changed |
| `check_csv_makers.py` | 0 | 293 tracked CSVs |
| `check_la_sites.py` | 0 | 2175 sites, 0 left |

## Method, where it departs from the task

- Full Newton with S from one record did not work. The outer matrix is about 4e-26 in raw units, and S from a record
  whose inner step is not about 1e-20 is noise. Two records at one point disagreed entirely (z7c, z7d), and one tuned
  record had an entry 34% off (zs7).
- S comes from differences of r1 between tuned records, h = 1e-8 at the zero (`fdS3.json`). The first difference
  matrix, taken at the M = 7 zero, was 2-6% off.
- r1 itself reproduces to 10 digits once the inner g_max is below about 1e-21. At 1e-14 to 1e-19 it can be wrong by
  100%. An intermediate zero from an untuned record (3.668613, 1.098993) was withdrawn.
- num_tol 1e-40 and num_rate 1.0 give the same r1, S and step, so integration tolerance and series truncation are not
  the noise.
- r1 in hier.py's units differs by 9-13% between radius 0.09 and 0.10, so the two radii are compared at the zero.
- Radius 0.11 was tried beside 0.10 at the start. One evaluation passed 45 minutes and I stopped that run.

## Not done

- |delta_7/delta_5| at a second radius.
- `second_zero_by_M.svg` and the caption at notes/HARMONY.md line 160 still show M = 3, 5, 7.
  `plot_second_zero_by_M.py` picks those M explicitly.
- An independent check. The radius check shares all the code.
- The control run to the end. It did not reach an (A, w) step.

## Wrong in the notes and the task

- notes/SECOND_SOLUTION.md lines 63-65: "from alternating sides". M = 3 and M = 5 are both above the limit in
  w/w_inf; the sides alternate only from M = 5. In A, M = 7 and M = 9 are on the same side.
- The same lines give 1.09769 at M = 7, the grid value. The multiprecision zero is 1.097718.
- The task names `zeros_by_M.py delta`. There is no such command; `r1` gives the number.

## Proposed text for notes/SECOND_SOLUTION.md (replaces the "Truncated models" item)

- **Truncated models** approach the same point. With M = 3, 5, 7 and 9 harmonics the rule's zero has ω/ω∞ = 1.12859,
  1.10297, 1.09772 and 1.09898, and A = 3.77059, 3.66191, 3.66854 and 3.66861
  (`solver/inner_stokes/data/second_zero_by_M.csv`). At M = 9 it is 1.3×10⁻⁴ from the solves' ω/ω∞ and 1.0×10⁻⁴
  from their A. At M = 7 the two distances were 1.1×10⁻³ and 3×10⁻⁵.
  - The steps do not yet shrink by a steady factor, unlike those at the known zero. So M = 9 does not fix the rule's
    limit here below about 10⁻⁴.

## Proposed findings row

The second zero with nine harmonics is at A = 3.668607059, ω/ω∞ = 1.098976811 (full step 4×10⁻¹⁰; radius 0.09 agrees to 6×10⁻¹¹). It is 1.3×10⁻⁴ from the ten solves' ω/ω∞ and 1.0×10⁻⁴ from their A; at M = 7 the ω distance was 1.1×10⁻³. The steps do not yet shrink by a steady factor. | numerical evidence

## Proposed issue comment

The second zero with nine harmonics is at A = 3.668607059, ω/ω∞ = 1.098976811 (full step 4×10⁻¹⁰; radius 0.09 agrees
to 6×10⁻¹¹). Numerical evidence, not certified.

| quantity | M = 7 | M = 9 |
|---|---|---|
| ω/ω∞ minus the ten-solve limit | -1.1×10⁻³ | +1.3×10⁻⁴ |
| A minus the ten-solve limit | +3×10⁻⁵ | +1.0×10⁻⁴ |

The rule and the solves agree at the 10⁻⁴ level. The steps do not yet shrink by a steady factor, so M = 9 does not
test below that.
