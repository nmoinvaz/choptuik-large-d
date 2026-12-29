# Growing modes of echoing solutions 2 to 5 at finite D (#1326)

**Verdict** (*numerical evidence*, float64, no certificate). Solution 2 has 3 and solution 3 has 5 growing spherical
modes at every stored D, from 46.1 and 48.8 to ∞, besides the two shifts λ = 0 and 1: 2n − 1 holds at finite D for n = 2
and 3. Solution 3 has 5, not 7, at D = 58, 63, 63.8 and 48.8; the winding of det equals the list. The earlier 7 at D 58
is not reproduced and no reason for it is tested (section 4). Solution 4 has 7 at D = 55.0 to 2934.8 and solution 5 has
9 at D = 104.6 to 2174.5. At D = 55.2 solution 5 is not counted: its known modes are off by 0.31 (block A) and 3.2e-3
(B) at the largest blocks that fit in 5 GB. Tables: `solver/inner_conv/data/mode_finite.csv` (rates) and
`mode_finite_counts.csv`; lists and logs: `I1326-finite-modes/`.

## 1. Method

`solver/inner_conv/mode_finite.py`. A perturbation e^(λτ) of Y, Z, E, c of `conv_v.py` changes ω∂_θ to ω∂_θ + λ in the
two evolution equations only. E is eliminated by a triangular solve and c by the recursion for δc (δc(0) = 0), leaving
λx = −Ax on (y, z): odd harmonics |μ| ≤ M, powers v⁰..v^J, order 2(J+1)(M+1), A dense. The powers are rescaled by s^j (a
similarity; s = 0.85 times the series' radius in v, or 0.7). The list is the eigenvalues of A (LAPACK on the Hessenberg
form) with Re λ > −0.1, |Im λ| ≤ 1.05ω. The count is the number of distinct modes with Im in (−ω, ω] (λ and λ + 2iω are
one mode), 0 and 1 taken out. The winding of det(A + λ) along Re −0.1 to max(6.5, largest Re + 1), |Im| ≤ 1.05ω is the
phase of the Hessenberg LU, with the eigenvalues outside the rectangle divided out (no zero inside, so the winding is
unchanged; they come from the same eig call, but any eigenvalue it misplaced inside is still counted). The Hessenberg
determinant agrees with `slogdet` of A + λ in phase to 1.6e-3 at worst at two points of each run (mostly to 1e-8).

**Checks that can fail.** (a) A against `conv_v`'s exact Jacobian at random points: 4e-16 (`--mutate=dc`: 6e-2, exit 1).
(b) The two known modes as vectors (∂_θ Y; and (1 + 2δ + ω∂_θ)Y, (2 + 2δ + ω∂_θ)Z in v), (A + λ)v = 0 to 2e-13 at D 50,
64, ∞ (λ left out of the first or second equation: 0.11 and 0.89, exit 1). (c) λ = 0 and 1 in each list to 1e-3. (d) The
winding equals the list's length, at step 0.25 and 0.125 in block A. Controls at solution 2, D 50, J 40, M 17: `drop`
(one eigenvalue off the list) winding 5 against 4, exit 1; `lam_y`, `lam_z` known modes off by 0.51, 0.97, exit 1; `dc`
0.22, exit 1. **Changes between blocks are not error bars:** blocks differ in M, J and s but share the state, code and
rounding. The J 130 and J 170 states of one D and M are the same to the bit up to the power 60 (so block C is no second
state); the M 25 and M 33 states differ (3% of the largest coefficient) and at (J 60, M 21) their lists differ by at
most 1.5e-5 (solution 3, D 48.8), 8e-9 to 4.5e-7 at the other D.

## 2. Counts

Every state passes `conv_v` (relative residual of rows below J at most 1.2e-13; Δ against `hp/data/solutions_all_D.csv`
to 5e-13, 9.4e-8 for the M 25 state of solution 4 at D 55.0). Blocks A, B, C for solutions 2 and 3: (J 60, M 33), (J 60,
M 29), the other file at B; for solution 4: A (J 100, M 21), B (J 100, M 25); for solution 5: A (J 100, M 21), B (J 120,
M 21, s = 0.85). Over 25 and 27 runs of solutions 2 and 3, and all of 4 and 5 except D = 55.2, the count is 3, 5, 7, 9,
the winding is the length of the list (5, 7, 9, 11), and λ = 0 and 1 are within 1.3e-5 (A, solutions 2, 3), 4e-4 (B,
solutions 2, 3), 1.2e-4 (4) and 4.9e-4 (5). Blocks A and B give the same list to 4.2e-5 (solution 2), 4e-4 (3), 2.1e-4
(4), 2.4e-4 (5). Rates of block A (the pair with the largest Re; known = largest error of 0 and 1 in A/B):

| sol | D | growing | real | pair | known modes off by |
|---|---|---|---|---|---|
| 2 | 46.1451 | 3 | 1.93057 | 2.24551 ± 0.68990i | 4.7e-11/6.3e-10 |
| 2 | 55.0 | 3 | 1.95126 | 2.23685 ± 0.76369i | 4.6e-11/6.1e-10 |
| 2 | ∞ | 3 | 2.00000 | 2.20698 ± 1.18738i | 2.3e-11/4.2e-05 |
| 3 | 48.7989 | 5 | 1.82506 | 2.76788 ± 1.46943i | 1.3e-05/1.2e-04 |
| 3 | 58.0 | 5 | 1.87048 | 2.76886 ± 1.57615i | 2.8e-07/2.7e-06 |
| 3 | 63.0 | 5 | 1.88688 | 2.76909 ± 1.62290i | 6.4e-08/8.0e-07 |
| 3 | ∞ | 5 | 2.00000 | 2.75780 ± 2.28036i | 2.3e-09/4.0e-04 |
| 4 | 55.0142 | 7 | 1.76328 | 3.25965 ± 2.21674i | 9.9e-05/1.2e-04 |
| 4 | 90.2901 | 7 | 1.88985 | 3.28140 ± 2.58755i | 4.2e-05/1.1e-04 |
| 4 | 2934.83 | 7 | 1.99769 | 3.29085 ± 3.31700i | 1.4e-05/9.4e-06 |
| 5 | 55.1767 (block B) | 9 | 1.65900 | 3.72563 ± 2.81936i | 3.1e-01/3.2e-03 |
| 5 | 104.602 | 9 | 1.87399 | 3.78482 ± 3.43701i | 4.5e-04/4.9e-04 |
| 5 | 2174.46 | 9 | 1.99550 | 3.81457 ± 4.33506i | 8.0e-05/1.9e-04 |

D 55, 58 and 63 are states made for this task: Newton in `conv_v` from the stored D 50 or 63.8 state cut to J 60
(`mode_finite.py continue`); Δ(58) and Δ(63) are 2.0e-8 and 2.8e-8 from the Gundlach rows, and a cut state changes the D
63.8 list by 1e-8. **Known answers.** D = ∞: 2.206976494 ± 1.187381880i (solution 2) and 2.757803816 ± 2.280363157i,
2.167012051 ± 1.149525367i (solution 3) against `mode_field.csv`, largest difference 1.8e-6. Solution 2, D = 55:
1.9512644975, 2.2368485 ± 0.7636914i against the independent program's 1.951264497029 (5e-10) and 2.237 ± 0.764i; the
rates of D 50 and 64 enclose them. Solution 3's real rate is 1.88688 at D 63, 1.88916 at D 63.8, 1.87048 at D 58; the
earlier run's roots are 1.886951611309 and 1.870446565660: **ours are 6.7e-5 lower at D 63 and 3.5e-5 higher at D 58**,
not explained.

## 3. Where float64 stops

J must grow with M, and M with the harmonics the state needs. Solution 4, D 90.3: J 100 is converged (J 120 gives the
same list), M 13, 17, 21, 25 give known modes off by 2.5e-2, 1.2e-3, 4.3e-5, 2.1e-6. Solution 5, D 104.6, known modes
off by (J, M): (80, 13) 2.1e-2, (100, 13) 2.0e-2, (100, 17) 1.0e-2, (120, 17) 9.6e-3, (100, 21) 4.5e-4, (120, 21)
4.9e-4. (J 80, M 29) at D 55.2: 2.1 off, 18 eigenvalues. (J 100, M 25) fails for solution 5 at D 55, 257, 556, 2174 (off
by 2.6e-2 to 1.8) since it needs more J, and block B at s = 0.7 of the radius failed at D 104.6 (0.79 off) where s =
0.85 gave 4.9e-4: the eigenvalues of this non-normal A depend on s at the 1e-3 level or worse. Solution 5 at D 55.2: (J
100, M 21) 0.31 off with 17 eigenvalues; (J 120, M 21) 3.2e-3, count 9; it needs J above 120 and M above 21, and (J 120,
M 25) is n = 6292, over 5 GB. Float64 and 5 GB carry solutions 2 to 4 over all stored D, and solution 5 down to D ≈ 100;
the cause is the number of harmonics and powers the eigenvectors need, which rises with n and toward low D. With J 160
and M 25, in double-double, solution 5 is carried to D 35.5 ([MODES_FINITE_D_DD.md](MODES_FINITE_D_DD.md)).

## 4. The conflict at D 58

The earlier count ([REPORT_1326n.md](REPORT_1326n.md), made on branch `wip/i1326-modes34`) found at D 58 one real rate,
three pairs and 0, λ_g. We have a state at D 58 and stored ones at 48.8, 63.8 and a made one at 63. Every list has two
pairs (2.7689 ± 1.5761i, 2.1381 ± 0.6255i at D 58) and one real rate. The winding over Re > −0.1, |Im| ≤ 1.05ω is 7 = 5
+ 2 at both step sizes, so no third pair exists in this truncation; the lists do not change with block, scaling or
state. The earlier box was 0.205 ≤ Re ≤ 6.157, so 0 lay outside it, and its states and `modecount_results.jsonl` are not
here: we do not know why it found a third pair. `MODE_COUNT.md` has zeros of that program that moved with M (D 54, 55,
61); the unexplained zero of its box U is of that kind, which is a guess. No D between 48.8 and 63.8 other than 58 and
63 was made, so a pair that crosses Re λ = 0 inside is not excluded (none has been seen: the smallest Re of a growing
mode is the real rate, 1.66 or above).
## 5. By-product: the point Re λ = 0, Im λ = ±ω

No list has an eigenvalue near it. The distance from the point to the nearest listed mode other than 0 and 1 (column
nearest_to_i_omega of the counts), block A: 3.4 to 3.7 for solutions 2 to 5 at every counted D. The eigenvalues nearest
the line Re = −0.1 lie at Re ≈ −0.8 to −1.1 (they move with the block). So at these D nothing approaches the point where
a solution with a field that also climbs with each echo ([WINDING_MODES.md](WINDING_MODES.md) 3.1) could split off.
## 6. Not done

D 54 and 61 of solution 3; solution 5 below D 100 other than D 35.5 to 49.8
([MODES_FINITE_D_DD.md](MODES_FINITE_D_DD.md)); blocks over 5 GB; a second implementation of A.
