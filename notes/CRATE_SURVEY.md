# What could move into the crates, and what can be sped up

A survey of 2026-12-26. The crates are multidouble 10.6.0, multishoot 14.0.0 and multisolver 0.11.0
([multidouble](https://github.com/nmoinvaz/multidouble), [multishoot](https://github.com/nmoinvaz/multishoot),
[multisolver](https://github.com/nmoinvaz/multisolver)). `hp` pins 10.5.1, 10.2.2 and 0.9.3, and the shooting solver of
Reiterer and Trubowitz's equations (`solver/rt/shoot`, "rtshoot") pins 10.5.1, 14.0.0 and 0.11.0. Nothing in the crates
was changed. Since 2026-12-29 `hp` is on multidouble 10.11.0, multishoot 15.0.0 and multisolver 0.12.0 (section 7).
On 2027-01-01 `hp`, `hp/modecount_cx` and rtshoot moved to multishoot 16.0.0 (`hp` and rtshoot to multisolver 0.12.0),
with every compared bit unchanged.

Since 2027-01-02 `hp`, `hp/modecount_cx`, rtshoot and `solver/matter/border_second_dd` are on multidouble 10.13.1, and
so is the Python package. `hp`, `hp/modecount_cx` and rtshoot are on multishoot 16.1.1, and `hp` and rtshoot on
multisolver 0.12.2. rtshoot, which had stayed on multidouble 10.5.1, gives the same bytes as before in ten runs on its
32-point test state at D = 4. `hp`'s bit check against its stored references is `hp_bits.yml`.

The C++ files named here are those of 645e0ec79.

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

Since 2026-12-27 the program is the Rust crate `solver/inner_conv/ladder` (multidouble =10.8.0, `Cargo.toml`), which has
both options (`tol=`, `f64=0|1`, off by default) and replaces the C++ files; its timing is in
[CONVERGENT_SERIES.md](CONVERGENT_SERIES.md). The numbers below are the C++ program's.

*The stop.* The program ends at the first step below its tolerance, 10⁻¹² by default. Its error after a step s is about
s². In the logs of two walks the steps that came after one below 10⁻⁶ were at most 3.7×10⁻¹².

| walk | solves | steps | hours | steps after one below 10⁻⁶ | their share of the time |
|---|---|---|---|---|---|
| macbook-air-m3 `out-1326s4low` | 105 | 433 | 18.4 | 70 | −14.6 % |
| macbook-air-m3 `out-1326six` | 273 | 941 | 11.1 | 141 | −13.3 % |

In use since about 14:05 UTC, by argument 7.

*Float64 parts.* In main (e40f40b12), argument 8, off by default. The M + 2 parts of a Newton step are carried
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

Pairs run back to back on mm5 with 4 threads and a stop at 10⁻⁶ (raw folder `I1328-rtshoot-speed-mm5`, `series_f64/`;
the load was 30 to 47):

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
`--mutate=product` leaves one product out of the parts. Both exit 1 (`series_f64/f64opt2.log`). The first shows only in
which step came last: at D 16, M 33 a float64 step below 10⁻⁶ already leaves every coefficient right to 10⁻¹⁵.

### 4.4 `rtshoot`: waiting threads, copies, and products entry by entry

Three changes in main, each a commit of its own that can be dropped alone.

* Gram-Schmidt (54b9893be) splits the columns in halves, so that 416 columns start 126 parallel loops, not 830.
* `taylor_coeffs` (477c624d4) takes an order's sums and t-derivatives as whole fields and does the rest point by point.
  `hp`'s equations have had this form for long (`taylor_coeffs_lean`), so the crates need no change.
* Products of double-double vectors with a matrix go by multidouble's `dd_matmul` in place of loops of our own
  (`strong.rs` `times`, `galerkin.rs` `up` and `down`). Quad-double keeps the loops.

The first two keep every bit. Tests in the crate compare them with the old loops, the second in ten number types from
float64 to octo-double, and each must see a changed input (another order of the columns, a start off by 10⁻¹⁵).

One solve of solution 3 at D 3.01, M 192, from the walk's own start, on macmini-m5-pro (18 cores). The logs, scripts and
states are in the raw folder `I1328-rtshoot-speed-mm5`, `rtshoot/`:

| program | threads | load at the start | wall clock | user time |
|---|---|---|---|---|
| before | 4 | 38.5 | 1439.8 s | 3097 s |
| Gram-Schmidt and point loop | 4 | 37.2 | 1081.2 s, −24.9 % | 2632 s, −15.0 % |
| all three | 4 | 36.8 | 909.1 s, −36.9 % | 2259 s, −27.1 % |
| all three | 8 | 33.3 | 623.9 s | 2424 s |

The parts of the runs with 4 threads:

| part of the solve | before | share | with the first two | share | with all three | share |
|---|---|---|---|---|---|---|
| Gram-Schmidt, 12 calls | 334.9 s | 23 % | 98.4 s | 9 % | 100.0 s | 11 % |
| Jacobians and their factors, 3 | 556.8 s | 39 % | 430.0 s | 40 % | 424.4 s | 47 % |
| small matrix, 2 | 329.1 s | 23 % | 333.5 s | 31 % | 234.2 s | 26 % |
| the rest | 219.0 s | 15 % | 219.3 s | 20 % | 150.5 s | 17 % |

Of the whole solve before, Gram-Schmidt saves 16.4 %, the point loop 8.8 % and the products 12.0 %. Each time is one
run, at a load of 33 to 38. Much of what Gram-Schmidt lost was threads waiting for each other, which costs more on a
busy machine, so the wall clock gains less on an idle one. The user time is the lower guide.

With the first two the final state is the same byte for byte. The products change the rounding:

| | the first two | with the products | limit set before |
|---|---|---|---|
| Delta | 14.6171348829386006 | 14.6171348829386014, 8×10⁻¹⁶ away | 10⁻¹¹ |
| largest difference of a value of the state | | 2.9×10⁻¹² | 1.9×10⁻¹¹, 10 times max \|F\| |
| max \|F\| | 1.93×10⁻¹² | 1.93×10⁻¹² | |
| constraint | 9.1×10⁻⁸ | 9.1×10⁻⁸ | |

The run at 8 threads gives the same bytes as the one at 4.

What is left of the small matrix is J times the weak directions, one at a time in double-double: 174 s, 19 % of the
solve (`galerkin.rs` `along`).

## 5. The list

Best first, by the machine hours saved in the week ahead. Those hours are forecasts: the change of time below, applied
to the hours of section 1, which are partly guesses themselves. "Work" is an agent's own time, builds and test runs
included. It is an estimate from this survey's pace: the three rtshoot changes took 1.5 h from the first test to the
last run.

### Speedups

| # | what to change | time of one whole run | how we know | saves this week | work left | recommendation |
|---|---|---|---|---|---|---|
| 1 | solution 2's certificate (`nk_point.py`): skip rows that are zero, use real numbers for absolute values | −34 % a sample, although the new one also computes a sharper error bound; about −64 % like for like | measured on one sample; like for like is partly a guess | about 74 h of 115 h | none | done, in use |
| 2 | counting growing modes (`mode_drive.py`): choose each disc's size from the last two, so that few are refused | −59 % for the five open lines | forecast from their logs, tried on one stretch | 37 h of 62 h | none | done, in use |
| 3 | series solver: first steps in ordinary precision (`f64 = 1`) | −54 % for a step in D, −36 % for a step in M; +31 % for a step in J | measured, three pairs | up to 14 h of 36 h, less for every step in J | none | in main; use it for steps in D and M only |
| 4 | rtshoot: make vectors orthogonal in few parallel steps (Gram-Schmidt) | −16.4 % | measured, same bytes | 6 h of 37 h | none | in main; every walk needs a new build |
| 5 | series solver: stop when a step is below 10⁻⁶ | −13 to −15 % | from the logs of 378 solves | 5 h of 36 h | none | done, in use |
| 6 | rtshoot: products of vectors by multidouble's `dd_matmul` | −12.0 % | measured; Delta moves by 8×10⁻¹⁶ | 4 h of 37 h | none | in main |
| 7 | rtshoot: no copies of whole fields in the Taylor step | −8.8 % | measured, same bytes | 3 h of 37 h | none | in main, with row 4 |
| 8 | rtshoot: start a step in D with the matrix factors of the last D | up to −20 % of what 4, 6 and 7 leave | guess: the first Jacobian and its use are 27 % of the solve | up to 5 h of 23 h | 1.5 h | do next, but first test on one stored pair whether the old factors still converge |
| 9 | rtshoot: several directions at once in the small matrix | about −5 % | guess: a quarter of a part that is 19 % | about 1 h of 23 h | 1 h | not now: saves what it costs |
| 10 | solution 2's certificate in cosines and sines | about −30 % a sample | guess, from one matrix pass that was measured (−75.7 % in place of −55.1 %) | 0 h: running samples keep their program | 1.5 h and a review | not now; before the next certificate of this size |
| 11 | series solver: long sums by fast Fourier products | about −20 % at J 2800 | guess, from counted operations | under 3 h | 2 h | not now; it matters from J 3000 up |
| 12 | `hp` to the current crates | 0 % | no `hp` run is planned | 0 h | 0.1 h, then 2.5 h of waiting for CI | done on 2026-12-29 (section 7) |

Rows 4, 6, 7, 8 and 9 belong in rtshoot, rows 1, 2, 3, 5 and 10 in this repository's `solver/inner_conv`. No crate needs
a change for rows 1 to 8. Row 9 would be easier with a multishoot `Jvp` that takes several directions, and row 11's
product could live in multidouble's `series`. Rows 3 and 6 change the last digits of a result, not what it says. Row 3
also needs 30 to 51 % more memory. Row 10 changes the rounding constant of the proof.

### Moves into the crates

They save lines and later work, not hours of this week. "Touches" names the branches of the crates with commits that are
not in their main: `perf/survey-lu` of multidouble and `feat/locate-signal` of multisolver. No pull request was open at
14:42 UTC. The work is a guess and leaves out the crates' reviews and releases.

| # | what to move | into | lines here | what it brings | touches | work | recommendation |
|---|---|---|---|---|---|---|---|
| A | one elimination for the growing-mode matrix in place of our two (`mode_hlu_dd.cpp`, `stair.rs`) | multidouble `linalg::staircase`, multishoot `mode` | 736 | every solution's mode count uses it | multidouble `perf/survey-lu` (7 commits on the dense LUs) | 2.5 h | not now; do it if many more counts are planned, after `perf/survey-lu` |
| B | arrays of double-double numbers in Python, real and complex | multidouble's Python package | about 210, in five scripts | new scripts start from one tested class | nothing | 1 h | with the next script that needs them |
| C | Newton's method that sets weak directions aside (`strong.rs`) | multisolver `subspace` | 707 | `hp` could use it | nothing | 3 h | no, until a second problem needs it |
| D | shooting in harmonics (`galerkin.rs`) | multishoot | 287 | goes with C | nothing | 1.5 h | no, until C |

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

Done on 2026-12-29, to multidouble 10.11.0, multishoot 15.0.0 and multisolver 0.12.0. It took two lines in
`hp/src/python.rs`, which only a check with `--features python` compiles: a stop reason (`Stop::Slow`) and a field of
`GcrOpts`. The risk named at the end of this section does not reach `hp`: multisolver 0.11 changed refused steps under
the floor rule only, and no caller in `hp` turns that rule on (`floor_cut` 0). The rest of this section is the survey's
text of 2026-12-26.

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
