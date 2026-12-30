# Solution 5's growing rates at D 35.5 to 49.8 in double-double, and where its first pair meets (#1326)

**Verdict** (*numerical evidence*, double-double, no certificate). Solution 5's first pair of growing rates meets on the
real line at **D ≈ 39.0**, in the range 38.95 to 39.06 over polynomial degrees 1 to 3 and two sets of points (a spread
over fit choices, not an error bar). 41.5 (the rule that k/(D−2) is constant) is ruled out: the pair is still complex at
D 40.5 (2.000929 ± 0.098086i) and real at D 38 (2.076218 and 1.916025). 38.8 (even steps, written range 38.2 to 39.3) is
0.2 below the fits and inside its range, so it is not excluded. The steps between the meetings of solutions 2 to 5 are
then 6.47, 6.57 and about 6.7 (the first two from [CHAIN_FINITE_D.md](CHAIN_FINITE_D.md), a different fit method).
Solution 5 has 9 growing rates and the two known modes, 11 roots, at all seven D from 49.79 to 35.5; the winding of det
round the rectangle is 11 each time. Table: `solver/inner_conv/data/mode_finite_dd.csv`; lists, logs and forecasts:
`I1326-finite-dd-dh370/` of choptuik-large-d-raw2.

## 1. Method

`solver/inner_conv/mode_finite_dd.py` builds the pencil A + λ of [MODES_FINITE_D.md](MODES_FINITE_D.md) Sec. 1 with
entries and solves in double-double. The state's series come from its decimal digits in python-flint balls (the largest
ball radius is 10⁻⁹⁰ to 10⁻¹¹¹), rounded once to double-double. A, ordered by power, is block lower triangular with
one upper block diagonal, so multidouble's `HessenbergCLu` factors A + λ with its `logdet`. Roots start from Arnoldi
shift-invert (`scipy`) or from the list of the D before, and Newton on the eigenpair has a double-double residual; the
residual of every listed root is below 10⁻²³. The window is Re λ > −0.1, |Im λ| ≤ 1.05ω; λ and λ + 2iω are one mode.

The block is built with the fast sums of multidouble's `dd_matmul`; `--product=exact` rounds each sum once instead, and
`check` holds the two against each other. A `spectrum` worker holds one factorization at a time, 16 N² bytes (4.6 GB at
N = 16884), next to its own arrays. On macOS the workers start with `MallocLargeCache=0`: without it a process keeps the
memory it frees, and its size grows with each factorization. A worker that is killed, by a memory or CPU limit say, ends
the run with exit 1.

Arnoldi's shifts lie 0.01 (1 + i) off the given starts (`--offset`). Roots of a smaller block at the same D can lie
10⁻¹¹ from those of the larger one. The inverse at such a shift has one eigenvalue of about 10¹¹, and the rounding of
its float64 vectors then swamps the others: Arnoldi returns values that are no roots, and Newton spends several
factorizations on each before it gives up. A start from which Newton does not converge is printed and exits 1. The root
λ̄ of a complex root λ comes from the symmetry R of the block, and its double-double residual must be below 10⁻²⁰
(`--mirrors=newton` solves for it instead).

The winding of det(A + λ) round the rectangle is the number of roots inside. The phase of det turns by about +61 rad per
unit of Re λ here (from the far eigenvalues), so a step of 0.25 turns it by 15 rad. A sampler that halves on the wrapped
step aliased and gave −7 against 11. The sampler now unwraps each step by the slope of the earlier steps, opens each
edge with two steps of 0.01, and halves an interval when the phase misses the prediction by more than 0.8. The distance
of its total from an integer (1e-14) is not a check, since the unwrapping forces it; the check is the equality with the
list's length.

## 2. Checks that can fail

| check | result | control | exit |
|---|---|---|---|
| dd A against `mode_finite.py`'s float64 A, J 12, M 9 | 5.0e-16 of the largest entry | `--mutate=term` | 1 |
| dd A, entries rounded to float64, same | 1e-16 against the limit 1e-28 | `--mutate=f64` | 1 |
| winding against the list, J 12, M 9 | +8 against 8 | `--mutate=drop` (one root off the list) | 1 |
| every start of `spectrum` converges, solution 3, D 58, (J 60, M 21) | 5 of 5 | `--offset=0` with starts on the roots | 1 |
| residual of the mirror roots, same block | below 10⁻²⁰ | `--mutate=mirror` (R broken by 10⁻¹²) | 1 |
| solution 3, D 24.4812, (J 110, M 33), 5 float64 rates | within 2.7e-6; known modes off 2.3e-7, 1.4e-7 | none | 0 |
| solution 4, D 38.9488, (J 110, M 33), 7 float64 rates | within 3.2e-4; known modes off 3.5e-6, 3.6e-8 | `--mutate=term` build | 1 |
| solution 4, D 30.5369, (J 110, M 33), 2 float64 rates | within 5.9e-5; known modes off 1.1e-3, 4.3e-4 | none | 0 |
| meeting fit on a planted zero at 38.8 | recovered to 0 (degree 3) | `selftest --mutate=shift` | 1 |

The solution 4 control with the term left out has 7 references 0.02 to 0.16 from the list. The known modes of the
float64 run at D 30.5369 are off by 1e-3 as well, which is the truncation of that block. The known-mode control for
rounding to float64 (`--mutate=f64` at a large block of solution 5) was not run; the block (J 100, M 33) of D 49.79
gives known modes off by 0.39 and 0.74, the same as float64 at that block, so there the truncation is the limit, not the
rounding.

## 3. Rates of solution 5, block (J 160, M 25)

N = 8372. Build 711 to 737 s wall on 5 processes (3200 s cpu); spectrum 135 to 160 s; winding 180 to 215 s a pass.
"Known" is the larger error of λ = 0 and 1. `first pair` is the two rates after the front with Re > 1.

| D | front | first pair | s | known modes off | roots | winding |
|---|---|---|---|---|---|---|
| 49.7935 | 1.594688 | 2.003962 ± 0.272152i | +7.4067e-2 | 2.1e-4, 2.9e-4 | 11 | 11 |
| 46.9096 | 1.551854 | 2.004399 ± 0.230314i | +5.3045e-2 | 2.6e-4, 3.7e-4 | 11 | 11 (step 0.5) |
| 46 | 1.537487 | 2.004396 ± 0.215921i | +4.6622e-2 | 2.7e-4, 4.0e-4 | 11 | 11 (step 0.5) |
| 43 | 1.487496 | 2.003437 ± 0.161518i | +2.6088e-2 | 3.5e-4, 5.3e-4 | 11 | 11 |
| 40.5 | 1.443081 | 2.000929 ± 0.098086i | +9.6209e-3 | 4.3e-4, 7.0e-4 | 11 | 11 |
| 38 | 1.396392 | 2.076218 and 1.916025 | −6.4155e-3 | 5.7e-4, 9.4e-4 | 11 | 11 |
| 35.5 | 1.347484 | 2.137035 and 1.839348 | −2.2154e-2 | 7.9e-4, 1.3e-3 | 11 | 11 |

s is Im² of the pair, or minus the squared half-difference of the two real rates. "11" at both steps means step 0.5 and
0.25, 66 to 140 points. At D 35.5 the second known mode is off by 1.3e-3, over the cut of 1e-3 written for the larger
block; it is not rerun at a larger block (not done).

**Second blocks.** D 38 at (J 200, M 25), N 10452: the rates agree with (J 160, M 25) to 1.1e-7 (the first pair
2.076218, 1.916025 to 1e-8), and the known modes are off by the same 5.6e-4 and 9.4e-4. So J is converged at 160 and the
known-mode error is the harmonics' truncation. A block with more harmonics, (J 160, M 33) at D 38 (N 10948, build 1482
s), was built, but its spectrum had printed no root after 38 min and was ended at the cap, so the dependence on M is not
measured. Not done: second blocks at the other six D; the pilot of one factorization at (J 140, M 41).

## 4. The meeting

`finite_dd_meeting.py fit` fits s(D) with `la.polyfit` on the block (J 160, M 25) and finds its zero; a pair of two
rates meeting has s ∝ D − D_m to first order.

| points | degree | zero of s (D) | mean of the pair there |
|---|---|---|---|
| all seven | 1, 2, 3 | 38.964, 39.029, 39.008 | 1.9962, 1.9977, 1.9984 |
| D ≤ 46.91 (six) | 1, 2, 3 | 38.953, 39.017, 39.007 | 1.9960, 1.9981, 1.9984 |
| D 38 to 49.79 (D 35.5 left out) | 1, 2, 3 | 39.063, 39.012, 39.008 | 1.9990, 1.9982, 1.9984 |
| D 38 to 46.91 (D 35.5 left out) | 1, 2, 3 | 39.021, 39.011, 39.007 | 1.9985, 1.9982, 1.9984 |
| D 37 to 44 (four) | 1 | 38.998 | 1.9980 |

Taking the block (J 200, M 25) at D 38 in place of (J 160, M 25) moves the zeros to 38.953 to 39.029 (the default of
`fit`, which takes the largest block of each D). The zero lies between 38.95 and 39.06 over every choice (a spread over
fit choices; the truncation of the block adds to it, which the known modes put at a few 10⁻⁴ in the rates). The mean of
the pair at the meeting is 1.998 to 1.999.

| prediction (written before) | value | holds? |
|---|---|---|
| even steps from 32.276 | 38.8 (38.2 to 39.3) | 0.2 below the fits, within the stated range |
| k/(D − 2) constant | 41.5 | no: still a pair at D 40.5 |

## 5. Count

9 growing rates and the two known modes at every D tried, the count expected, so no count is a finding here. The count
of the roots at D 35.5 is 11 and the winding 11, though its known modes are 1.3e-3 off. The other three pairs stay
complex over D 35.5 to 49.8 (the next one is 2.5295 ± 1.0146i at D 43 and 2.4926 ± 0.8461i at D 35.5). Solution 5 below
D 35.5 was not run.

## 6. Not done

- Second blocks (different J, M) at D 49.79 (only (J 100, M 33), which fails), 46.9, 46, 43, 40.5, 35.5; M 33 at D 38
  only.
- Windings at step 0.25 for D 46.9096 and 46.
- The `--mutate=f64` control at a large block of solution 5.
- The pilot at (J 140, M 41) and a block over 11 000 unknowns.
