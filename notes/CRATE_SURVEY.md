# What could move into the crates, and what can be sped up

A survey of 2026-12-26. The crates are multidouble 10.6.0, multishoot 14.0.0 and multisolver 0.11.0
([multidouble](https://github.com/nmoinvaz/multidouble), [multishoot](https://github.com/nmoinvaz/multishoot),
[multisolver](https://github.com/nmoinvaz/multisolver)). `hp` pins 10.5.1, 10.2.2 and 0.9.3, and the shooting solver of
the Rinne-type gauge (`solver/rt/shoot`, "rtshoot") pins 10.5.1, 14.0.0 and 0.11.0. Nothing in the crates was changed.

Speed is given as the change of time in percent. A number is *measured* when a log is named, and a *guess* is called
one.

## 1. Where the time goes

Read from the running programs' logs and clocks between 12:41 and 13:02 UTC.

| program | what it does | one unit | units ahead | hours ahead |
|---|---|---|---|---|
| `nk_box.py sample`, box of solution 2 | certifies the second solution for every D ≥ 10002 | 2 h 11 min on 4 threads, 8.7 GB, without `--errv=weighted` (dh610 `out-361s2box/s13_norm.log`); that option adds about one more matrix pass | 27 samples | 59 h without the option, about 115 h with it (guess: twice) |
| `mode_box.py run`, six open lines | no growing mode, D 771 to 1113 | a disc 650 to 5150 s on 4 processes | 0.18 to 1.16 of a line each | 62 h for the five lines with a forecast (section 4.2) |
| `ladder_newton_n.cpp`, double-double build | solutions 4 to 9 in the power series | 95 to 340 s a Newton step at J 1400; 3339 s a solve at M 57, J 2800 | starts and rows of six solutions | about 36 h (guess) |
| `rtshoot newton` walks | solutions 4 to 9 below D 8 | median 480 s at M 192, 173 s at M 128; 98 solves took 6.2 h for solution 3 (mm5 `out-rt3low/rtwalk/s3`) | six walks | about 37 h (guess) |
| `nk_box.py sample`, box 5 | certifies the first solution, D 173 to 198 | 7933 to 13265 s on 1 thread, five at once | 28 of 61 | 12 h |
| growing modes at D = ∞ | counts for solutions 8 to 10 | 65 to 290 s a map | few | about 4 h (guess) |
| `rt_shoot_map.py` | series state to a start of rtshoot | over 90 min in 106-bit mpfr; the double-double port takes 0.13 to 0.2 s a field step against 4.8 s | one a solution | small |

`hp` has no run ahead: the low-D walk stopped after W196.

## 2. Profiles

* `nk_box.py sample`: the matrix V of `nk_point.Matrices` and, with `--errv=weighted`, the same chain on the moduli.
  Both are products of a block Toeplitz stack with dense columns, `Matrices.mul`. By flop count (N1 = 119 powers, 190
  harmonics, 7452 columns, about 27 products a pass) a pass is 4e14 flops, which is the whole of the 22192 s of user
  time in `s13_norm.log`. The product X′V is under 1 %.
* `mode_box.py`: 1896 of 2159 samples of a worker's main thread are in the BLAS (`sample` on mm5), the complex products
  of `mul` and `amul`. 45 % of all the time in the logs so far went into discs that were then refused (section 4.2).
* `ladder_newton_n.cpp`: 2615 of 2870 samples are in `dot` (`sample` on macbook-air-m3, M 57, J 3600). Most of them are
  the Cauchy sums of a power series with a fixed one, about 16 for each of the M + 2 parts at each of the G = (3M + 5)/2
  points of the period and each power.
* `rtshoot newton`: at M 192 one solve is two Jacobians with their use, 227 s and 215 s, then five steps of 6 to 9 s.
  The second is 107 s for the factors, 40 s for the weak subspaces and 62 s for the small matrix
  (`rtwalk/s3/M192/3.037.log`). Over all solves with this method in `out-rt3low/rtwalk`, in seconds:

  | points | solves | first Jacobian's factors | first strong solve | later factors | subspaces | small matrix | noise steps | all |
  |---|---|---|---|---|---|---|---|---|
  | 64 | 9 | 62 | 208 | 71 | 172 | 366 | 61 | 940 |
  | 96 | 14 | 270 | 543 | 264 | 338 | 1304 | 152 | 2871 |
  | 128 | 12 | 488 | 474 | 521 | 262 | 125 | 287 | 2157 |
  | 192 | 8 | 1112 | 905 | 1926 | 722 | 1398 | 655 | 6718 |

  A solve at M 192 and D 3.008 was sampled 20 times for 3 s, one sample about every 22 s (mm5 `out-crates/rtprof`).
  Three spots stand out:

  * *Gram-Schmidt.* `strong.rs` `orthonormal` holds 7 of the 12 samples between the first factors and the second. Most
    of its time is threads that wait for each other (`swtch_pri`): it starts and joins one parallel loop for each of 416
    columns, twice.
  * *Copies.* In the Jacobian's float64 fill a third of the samples are in `memmove`, 87 % of it called from `eqs.rs`
    `taylor_coeffs`. A field of 192 points with 4 or 8 tangents is several kB, and every `+` and `mul` there returns one
    by value.
  * *Projection to harmonics.* `galerkin.rs` `down` holds 2 of the 12 samples. It is a scalar double-double sum over 192
    × 192 entries for each field, node and column.

## 3. Own implementations of what a crate has, or could have

Lines are those of the file or of the part that would go.

| code | lines | in a crate | how it differs, and what a move changes | who reads the result |
|---|---|---|---|---|
| `rt_dd.py` class `DD` | 100 | nothing: multidouble's Python package has functions on (hi, lo) pairs, no array class | a numpy-like array over `dd_op`, `dd_matmul`, `dd_dot`; the move would keep every bit | products of the arb Newton solver; `rt_shoot_map.py`'s port reuses it |
| `ddnp.py`, in `solver/matter` and another version in `solver/inner_large_d` | 318 | the same class | product with the cross terms rounded apart, one rounding more than multidouble's | closed tasks; written as an *independent* second implementation (#375), so it must stay apart there |
| `qdarr.py`, `dd_solver.py`, `rt_mpsolve.py`, `rt_perturb.py`, `factored_horizon.py`, `nk_second.py` `mul2`/`cmul2`, `mode_dd.py` `cadd`/`cmul`/`mv` | 261, 40, 15, 12, 60, 25, 45 | elementwise `dd_op`, `qd_op`; no complex product | a complex double-double array would replace `nk_second` and `mode_dd` helpers; `nk_second`'s bound counts `mul2`'s errors (`review_second_dd.py md`), so a move there needs that count again | `nk_second` is a certificate |
| `mode_hlu_dd.cpp` | 360 | `StaircaseLu` is real f64 or double-double; `clu_logdet` is complex but dense | block Hessenberg LU in complex double-double, one power's columns at a time, with solves | mode counts of solutions 2 to 10 (numerical evidence) |
| `rtshoot` `stair.rs` | 376 | multishoot `mode_logdet` factors M(λ) densely; `mode_staircase` is real f64 | staircase elimination of the complex mode matrix in double-double, and M(λ) as a polynomial in λ | mode counts of the shooting solutions |
| `rtshoot` `galerkin.rs` | 287 | `ProjectedRows` leaves single harmonics out; no basis change | a shooting problem in the harmonics of its fields, with solves on the points' factors | every staged solve |
| `rtshoot` `strong.rs` | 707 | `subspace`: `weak_subspace`, `remove`, `newton_deflated` (f64 basis, one subspace) | basis in the solve's precision; singular values below 1e-16 from derivatives along the subspace; stages by singular value; a least-squares step in the weak part with a side condition | solution 2 and 3 below D 8 (`LOW_D.md`) |
| `ladder_newton.cpp`, `ladder_newton_n.cpp`, `ladder_dd.h` | 1110, 957, 133 | `series::Relaxed`, `mullow`, `dv::DDotAcc` | sums order by order of a new series with a fixed one; fixed point (6 words) or double-double | centers of certificates (checked again in arb) and Delta rows |
| `nk_point.py` `Matrices`, `mode_box.py` `mul`/`amul`/`xmul` | 70, 40 | nothing (float64 block Toeplitz products) | the rounding constants are those of these loops | certificates: no move |
| `la.py` | 893 | its double-double path is multidouble's Python package already | the FLINT path gives the same bits on every machine | certificates: no move |
| `octo_corrector.py`, `reseed.py` | 1443, 1151 | multisolver's `newton`, `ladder` and `subspace` (moved in #1239) | the projections are of `hp`'s horizon series | chain runs, closed |
| `ell_collapse_dd.py`, `ell_vac_dd.py` in `solver/matter`; `tau_map.py` `dd_matmul` | 110, 80; 12 | `two_sum`, `two_prod`, `dd_op`, `dd_matmul` | the first two run compiled by numba, which cannot call the package; `tau_map.py` already takes `two_prod` from it | closed tasks |
| `ellrs` `dd.rs`, `oz.rs` | 733 | `dv`, `dot::dd_matmul`, `field::DMat` | bitwise `ddnp`'s on purpose | closed (#1101) |
| `src/` (f64 kernel) | 3400 | `V8`, multishoot at f64 | the first solver's kernel, with its own SIMD | `solver/dss.py` and old scans |
| `amp_flint_par.py`, `conv_exact` and the like | 876 | nothing: arb and FLINT integers | — | stays in FLINT |

## 4. Prototypes

### 4.1 `nk_point.py`: leave out rows that are zero, and take the moduli in real numbers

Branch `wip/i361-nk-skip` (1b30b671c is the program, dbb3611a0 its check), in use for solution 2's 27 samples since
13:12 UTC. The columns of V that start at power j have zeros below row j − 1, and the chain on the moduli is a product
of nonnegative real matrices that ran in complex numbers.

| case | V | chain on the moduli | log |
|---|---|---|---|
| one matrix pass alone, box 4's node 27, M2 161, one thread | −55.1 % | — | mm5 `logs/nk_mul.log` |
| D 1000, J 60, M 31, M2 91, wall clock under load 30 | −26 % | −82 % | mm5 `logs/rows2.log` |
| the same in CPU time | −54 % (1108.9 s to 509.4 s) | −83 % (1086.1 s to 185.3 s) | dh370 `logs/rows3.log` |

A whole sample, number 13 of solution 2 on dh610 with 4 threads, took 14 591 s of user time and 1 h 31 min
(`out-361s2box/b4/s13.log`), the weighted bound included. The program before took 22 192 s and 2 h 11 min without that
bound (`s13_norm.log`). With it, it would have taken about twice that by the table above, so 27 samples go from about
115 h to 41 h.

The matrix V, its inverse and every number of `Point.bounds` have the same bits as those of the same code on whole
arrays, in every case run. Against b58842676 the chain's numbers can differ in the last bit (2×10⁻¹⁶ of an entry).
`--mutate=low` leaves out one row more and fails, 16 of 22 arrays differ.

In a real cosine and sine basis the pass takes −75.7 % instead of −55.1 % (same log). It is not bit for bit the same,
and its rounding bound can grow by up to 4 for each product. Not done.

### 4.2 `mode_box.py`: choose each disc's radius from the last two

`solver/inner_conv/mode_drive.py` runs `mode_box.py`, unchanged, one disc at a time. The program's own rule raises the
radius after each accepted disc until one is refused, so 119 of 291 discs were refused and took 45 % of the time
(`discs.py` on the logs of four machines). The driver takes the largest column as linear in the radius and aims at
0.955.

On a real stretch (line a_m01_5, 3.788249 to 3.83, mm5) it needed two discs, 971 s and 1120 s, none refused.
`mode_path.py` joins them (exit 0) and refuses the line when any one file is missing (exit 1).
`mode_drive.py test --mutate=old` fails.

| line | old rule | driver |
|---|---|---|
| b2_m01_4 | 30.6 h | 8.4 h |
| b1_m01_2 | 18.4 h | 10.0 h |
| b2_m01_3 | 6.3 h | 3.0 h |
| b2_m01_2 | 4.8 h | 3.0 h |
| b1_m01_3 | 2.2 h | 1.2 h |

These are forecasts from each line's own discs (13:01 UTC). In use since 13:34 UTC.

### 4.3 `ladder_newton_n.cpp`: a stop at 10⁻⁶, and first steps with float64 parts

*The stop.* The program ends at the first step below its tolerance, 10⁻¹² by default. Its error after a step s is about
s². In the logs of two walks the steps that came after one below 10⁻⁶ were at most 3.7×10⁻¹².

| walk | solves | steps | hours | steps after one below 10⁻⁶ | their share of the time |
|---|---|---|---|---|---|
| macbook-air-m3 `out-1326s4low` | 105 | 433 | 18.4 | 70 | −14.6 % |
| macbook-air-m3 `out-1326six` | 273 | 941 | 11.1 | 141 | −13.3 % |

In use since about 14:05 UTC, by argument 7.

*Float64 parts.* Branch `wip/i1326-f64-option`, argument 8, off by default. The M + 2 parts of a Newton step are carried
in float64, about the iterate cut to float64. Values and residuals stay in double-double. Steps go on so while they pay.
Then the parts are double-doubles for good, and only such a step can end the run. With the option off the program's
output is the old one's, bit for bit.

Three things make it work or not:

* The products are summed in blocks of 32 rows, and the eliminations in panels. Without that a float64 step takes −68 %
  of the CPU time of a double-double one, with it −89 % (M 57, J 1490: 195 s, 62 s and 21 s).
* The parts must be combined when a row passes 2¹⁰, not 2²⁴. The digits lost in between are 7 of 16, not of 32. At 2²⁴
  the steps failed at M 57.
* Float64 cannot end a solve at M 57. The linear system has directions weaker than 10⁻¹⁶, and the steps stall at about
  5×10⁻⁵ (J 1490, a 0.075).

Pairs run back to back on mm5 with 4 threads and a stop at 10⁻⁶ (`logs/lad_pair2.log`, `lad/new2/*_f1.log` and
`*_f0.log`; the load was 30 to 47):

| solve | start | steps, off | steps, on | off | on | time | user CPU time | memory |
|---|---|---|---|---|---|---|---|---|
| s4, D 9, M 33, J 1800 | D 9.5 | 6 | 6 float64 + 1 | 211.7 s | 96.8 s | −54.3 % | −69.4 % | 482 to 628 MB |
| s4, D 8.5, M 57, J 2800 | M 49 | 3 | 6 float64 + 1 | 740.1 s | 471.0 s | −36.4 % | −40.9 % | 1.95 to 2.91 GB |
| s6, D 13, M 57, J 1490 | J 1250 | 2 | 2 float64 + 2 | 177.2 s | 233.0 s | +31.5 % | +21.6 % | 1.05 to 1.59 GB |

The two final states differ by at most 5×10⁻¹⁴, 6×10⁻¹³ and 2×10⁻¹² in any coefficient, and A and omega agree to all 15
printed decimals. The last residuals are 2×10⁻²⁹, 7×10⁻²⁶ and 8×10⁻²⁰ with the option on, and 2×10⁻²⁸, 1×10⁻¹⁶ and
6×10⁻²⁰ with it off.

**Float64 parts help far starts only**, a step in D or in M. A solve whose first step is already near 10⁻⁴, such as one
that only adds powers, gets slower by a third. The bar set before the runs was at most +10 % at M 57, so the option was
not handed out.

`check_ladder_f64.py` compares both ways from one start. `--mutate=accept` lets a float64 step end the run,
`--mutate=product` leaves one product out of the parts. Both exit 1 (`logs/f64opt2.log`). The first shows only in which
step came last: at D 16, M 33 a float64 step below 10⁻⁶ already leaves every coefficient right to 10⁻¹⁵.

### 4.4 `rtshoot`: waiting threads, copies, and products entry by entry

Branch `wip/rt-gram-schmidt`, three changes that can each be dropped alone.

* 53b200db8: Gram-Schmidt splits the columns in halves, so that 416 columns start 126 parallel loops, not 830.
* 4d9386b24: `taylor_coeffs` takes an order's sums and t-derivatives as whole fields and does the rest point by point.
  `hp`'s equations have had this form for long (`taylor_coeffs_lean`), so the crates need no change.
* 272fb7196: products of double-double vectors with a matrix by multidouble's `dd_matmul` in place of loops of our own
  (`strong.rs` `times`, `galerkin.rs` `up` and `down`). Quad-double keeps the loops.

The first two keep every bit. Tests in the crate compare them with the old loops, the second in ten number types from
float64 to octo-double, and each must see a changed input (another order of the columns, a start off by 10⁻¹⁵).

One solve of solution 3 at D 3.01, M 192, from the walk's own start, run back to back on mm5 with 4 threads
(`out-crates/rtgs`, `logs/rtgs_q.log` and `logs/rtgs_q4.log`):

| part of the solve | before | share | with the first two | share | with all three | share |
|---|---|---|---|---|---|---|
| Gram-Schmidt, 12 calls | 334.9 s | 23 % | 98.4 s | 9 % | 100.0 s | 11 % |
| Jacobians and their factors, 3 | 556.8 s | 39 % | 430.0 s | 40 % | 424.4 s | 47 % |
| small matrix, 2 | 329.1 s | 23 % | 333.5 s | 31 % | 234.2 s | 26 % |
| the rest | 219.0 s | 15 % | 219.3 s | 20 % | 150.5 s | 17 % |
| whole solve | 1439.8 s | | 1081.2 s | −24.9 % | 909.1 s | −36.9 % |
| user time | 3097 s | | 2632 s | −15.0 % | 2259 s | −27.1 % |

Of the whole solve before, Gram-Schmidt saves 16.4 %, the point loop 8.8 % and the products 12.0 %. Much of what
Gram-Schmidt loses is waiting, which costs more on a busy machine. These times were measured at a load of 33 to 38 on 18
cores, one solve each, and the gain will be smaller on an idle machine.

With the first two the final state is the same byte for byte. The products change the rounding:

| | the first two | with the products | limit set before |
|---|---|---|---|
| Delta | 14.6171348829386006 | 14.6171348829386014, 8×10⁻¹⁶ away | 10⁻¹¹ |
| largest difference of a value of the state | | 2.9×10⁻¹² | 1.9×10⁻¹¹, 10 times max \|F\| |
| max \|F\| | 1.93×10⁻¹² | 1.93×10⁻¹² | |
| constraint | 9.1×10⁻⁸ | 9.1×10⁻⁸ | |

The run at 8 threads (623.9 s) gives the same bytes as the one at 4. That last commit alone, on top of the other two in
`merge/rt-fast`, is 3c0b5bf85 on `wip/rt-matmul`.

What is left of the small matrix is J times the weak directions, one at a time in double-double: 174 s, 19 % of the
solve (`galerkin.rs` `along`).

## 5. The list

*Speedups*, by the hours they save in the week ahead. "Work" is what is left to do by a person or an agent, and is a
guess throughout. The hours saved are forecasts: the measured change of time (section 4) applied to the hours of section
1.

| # | change | where it belongs | saves | from | work left | risk, and what must run again |
|---|---|---|---|---|---|---|
| 1 | `nk_point.py`: zero rows left out, moduli in real numbers | this repository | about 74 h of 115 h | one whole sample: 14 591 s of user time with `--errv=weighted`, 22 192 s before without it | none, in use | samples sealed with an older program cannot join: box 5 keeps its own |
| 2 | `mode_drive.py`: the next disc's radius from the last two | this repository | 37 h of 62 h | measured on one stretch, forecast for the rest | none, in use | none: `mode_box.py` is unchanged |
| 3 | `ladder_newton_n` with a stop at 10⁻⁶ | this repository | 5 h of 36 h | logs of 378 solves | none, in use | none: the error left is about the square of the last step |
| 4 | `ladder_newton_n`, float64 parts for steps in D and in M | this repository | up to 14 h of the same 36 h (model: −50 to −56 % together with #3) | three pairs, −54 %, −36 % and +31 % | merge `wip/i1326-f64-option`; the runner names the kind of step | memory +30 to +51 %; slower on steps in J |
| 5 | rtshoot: Gram-Schmidt in halves | rtshoot `strong.rs`; multisolver's `orthonormalize` is serial, for few columns in float64, and can stay | 6 h of 37 h (−16.4 % of a solve; its share 23 % before, 9 % after) | one pair, same bytes | none once `merge/rt-fast` is in and built | none |
| 6 | rtshoot: Taylor coefficients point by point | rtshoot `eqs.rs`; the crates already have what it needs | 3 h of 37 h (−8.8 % of a solve; the Jacobians 39 % before, 40 % after) | the same pair, same bytes | none, as #5 | none |
| 7 | rtshoot: products of vectors by `dd_matmul` | rtshoot `strong.rs`, `galerkin.rs`; the product is multidouble's | 4 h of 37 h (−12.0 % of a solve; small matrix 23 % before, 26 % after) | one run against the pair | merge `wip/rt-matmul` | changes the rounding: Delta by 8×10⁻¹⁶, the state by 3×10⁻¹²; nothing solved before needs a rerun |
| 8 | rtshoot: the first strong solve of a step in D by chord steps with the last D's factors | rtshoot, with `Factors` kept between calls | up to 5 h of what #5 to #7 leave (guess) | the first Jacobian's factors and subspaces are about a quarter of a solve; the contraction was not measured | 6 to 10 h | none if the later Jacobians stay |
| 9 | rtshoot: J times the weak directions with several double-double tangents an evaluation | rtshoot `galerkin.rs` `along`; multishoot's `Jvp` takes one direction, its `jacobian_tangents` several | about 1 h (guess: a quarter of that part) | its share, 19 % of a solve with #5 to #7 | 3 to 5 h | the solves' residuals |
| 10 | `nk_point.py` in a real cosine and sine basis | this repository | about half of what V still costs | one pass, −75.7 % for −55.1 % | 4 to 6 h and a review | the rounding constant changes, so all samples of a box again |
| 11 | `ladder_newton_n`: the sums with the fixed series by FFT products | multidouble `series`, or here | −20 % of a double-double step at J 1500, −45 % at J 3000 (operation counts) | not tried | 12 to 16 h | small once #4 leaves one or two such steps a solve |
| 12 | hp to the current crates | hp | 0 h now | `cargo check` | 0.5 h and 2.5 h of CI | section 7 |

*Moves into the crates.* They save lines and later work, not hours of this week. The hours of work are guesses.
"Touches" names the branches of the crates with commits that are not in their main: `perf/survey-lu` of multidouble and
`feat/locate-signal` of multisolver. No pull request was open at 14:42 UTC.

| # | what | into | lines here | work | gain | touches |
|---|---|---|---|---|---|---|
| A | the double-double array class of `rt_dd.py`, with complex arrays | multidouble's Python package | about 210 (`rt_dd.py`, `mode_dd.py`, `dd_solver.py`, `rt_mpsolve.py`, `rt_perturb.py`) | 4 to 6 h | new scripts start from one tested class; bits stay | none found |
| B | staircase LU in complex double-double | multidouble `linalg::staircase`, multishoot `mode` | 736: `mode_hlu_dd.cpp` and `stair.rs` | 10 to 14 h | one elimination in place of two; mode counts of every solution use it | multidouble `perf/survey-lu` (7 commits not in main, on the dense LUs) |
| C | Newton's method without the weak directions, basis in the solve's precision, stages by singular value | multisolver `subspace` | 707, `strong.rs` | 12 to 16 h | hp could use it for its own weak directions | nothing open |
| D | shooting in the harmonics of the fields | multishoot, beside `ProjectedRows` | 287, `galerkin.rs` | 6 to 8 h | goes with C | nothing open |

Order: B first if more mode counts are planned, since both copies run now. C and D only when a second problem needs
them. A at the next script that wants it.

## 6. What should not move

* **`nk_point.py`, `nk_box.py`, `mode_box.py`: the products.** Their rounding constants count the operations of these
  loops, and a sample is sealed with the hash of the program. A crate's product would need a new error count and all
  samples again.
* **`la.py`.** Its double-double path is multidouble's already. The FLINT path gives the same bits on every machine.
* **`ddnp.py`, `ellrs`, `series_second.py`, the `review_*` programs.** They are second implementations. Taking the crate
  would make them share what they check.
* **`amp_flint_par.py`, `conv_exact` and the other arb programs.** They need balls. The crates have none.
* **`src/`, `octo_corrector.py`, `reseed.py`, `solver/matter`.** Nothing ahead runs them.
* **The equations** (`eqs.rs`, `rhs.rs`, `hp/src/form_s.rs`, `model.rs`). The crates are free of the physics, and should
  stay so.

## 7. hp's move to the current releases

From multidouble 10.5.1, multishoot 10.2.2 and multisolver 0.9.3 to 10.6.0, 14.0.0 and 0.11.0.

*Cost.* A copy of `hp` and `hp/modecount_cx` with only the version lines changed passes `cargo check --all-targets` with
no error and no change of source (mm5 `logs/hpbump.log`). What is left is the bit check in CI, `hp_bits.yml`: the last
three version changes took 2 h 13 min to 2 h 29 min there. By hand it is about half an hour.

*What it brings.*

| release | change | use to `hp` |
|---|---|---|
| multishoot 11 | an error fixed in implicit crossings | none: `hp` has fixed nodes |
| multishoot 12 | `series_lus_f64`, `PeriodicLu::factor_f64`, staircase factors in lanes | float64 factors of the series solves, for a low-D run |
| multishoot 13 | scaling of a table, `Branch::Auto` for implicit crossings | none |
| multisolver 0.10 | `walk`, a continuation with a step control | could replace the loops of `scan_hp.py`'s walks |
| multisolver 0.11 | `NewtonReport.theta_full`; small refused steps are halved | a damped run can take another path to the same solution |
| multidouble 10.6 | `ser::Ser` | none |

*When.* `hp` has no run ahead, so today it saves 0 h. Take it with the next run of `hp`, in the same change as the run's
M. The one risk is multisolver 0.11's rule for refused steps, which bit checks at a converged state do not see.

## 8. Speedups tried before, and why they stopped

| what | where | outcome |
|---|---|---|
| a series one order at a time, `JetSession` | #914 | in use, about −67 % at D 253 |
| two tangents an evaluation in octo-double | #921 | in use, about −30 % at D 253 |
| four and eight tangents, columns in flight | #1119 | options; −19.9 % for four in quad-double |
| fast middle terms of the series | #1034 | merged; a series step 280 s → 158 s |
| fast series product | #1060 | not planned: the chain to D 400 that wanted it is superseded |
| the chain's projections by an octo-double elimination | #1032 | the corrector took −42 %; closed as not planned when the ladder replaced the chain |
| lane vectors in the Taylor recursion | #998 | merged, −25 % to −28 % a step on x86 |
| top harmonics released in one solve | #1222 | about −67 %; on a branch, merged with the far point's line if that comes back |
| faster kernels in the crates | #1301 | three merged (−7.3 % to −13.0 %); #1285 was not, −17.2 % on arm64 but +2.6 % on x86 |
| moves of `hp`'s solvers into the crates | #523, #1143, #1145, #1238, #1239 | done |
| smaller C in lemma 2, `Point.curvature` | `wip/i361-curvature` 1dde7ce1c | 2 (S(t) − S(0) − t S′(0))/(t − r)² in place of 4 S(t)/(t − r)²: C falls 6.7 times on solution 2's sample; no column changes |
