# The cubic term of the two-lobed distortion, by matching with sources (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/size_match.py` (the chain and its controls),
`solver/newmath/size_term.py` (the residual and its jets), table `solver/newmath/size_term_values.csv`
(`size_term_table.py`), picture `solver/newmath/size_term.svg` (`plot_size_term.py`). Raw output: folder
`I1335-sizeterm2-dh170/` of choptuik-large-d-raw2. Not reviewed. Context:
[OUT_OF_ROUND_PUZZLE.md](OUT_OF_ROUND_PUZZLE.md).

**The sign of c is NOT settled.** The value at D = 4 changes sign with the number of harmonics J: Re c is −16.6, +1.46,
−5.58, −16.64, +1.46, −8.26, −7.69 at J = 14 to 22 (section 3), and J = 24 fails the second-order check. The sign rests
on J = 20 and
22. The l = 0 pieces of c carry the whole swing, and the second-order residual of the l = 0 (1, 1) solution halves with
each step of 2 in J (0.15, 0.073, 0.033, 0.015 at x = 0.55), which is *numerical evidence* that J = 20 and 22 are the
better ones, not a proof. The collocation cross-check was attempted and fails the second-order check (section 6), so
there is still no second way to a value. Read the verdict below as a result of one method at J = 20 and 22, not as a
measurement.

**Verdict.** The cubic coefficient of the l = 2 distortion of solution 1 comes out with a negative real part at every D
where the second-order check passes (*numerical evidence*; not certified, not reviewed). At D = 4 it is
$`\mathrm{Re}\,c = -7.7`$ to $`-8.3`$ in the solver's amplitude, $`-38`$ to $`-41`$ in the papers' measure A, against
$`+8.5`$ read from one published curve. Re λ is also negative at D = 4 (−0.017387), so the two have the same sign and
**there is no threshold size at D = 4**: by this equation a distortion of any size decays. An out-of-round solution
exists below D = 3.973, where Re λ changes sign: at D = 3.95 its size is A = 0.0133. The forecast that Re c is positive
at D = 4 is missed. The change of the background period with |A|² (about −24 A² at D = 4) is **not validated**
(section 5).

| D | state | J | Re λ | Re c (solver's ε) | Re c_A (papers' A) | size A | what it is |
|---|---|---|---|---|---|---|---|
| 4 | d4hm M96 | 22 | −0.017387 | −7.69 | −38.0 | none | same signs, no threshold |
| 4 | d4hm_p1 M128 | 20 | −0.017386 | −8.27 | −40.8 | none | same signs, no threshold |
| 3.99 | d39b M64 | 20 | −0.011058 | −9.77 | −47.6 | none | same signs, no threshold |
| 3.95 | d39c M96 | 20 | +0.015198 | −18.89 | −86.2 | 0.0133 | out of round |

D = 3.97 and D = 3.90 fail the second-order check and have no value (section 4). The threshold size at D = 4 from the
published curve is 0.045; there is none of mine to set against it.

The size is proportional to k, the half-period geometric mean of the pole-minus-equator difference. It depends on the
phase of ε and on where the half-period window starts: at D = 3.95 k runs from 0.860 to 0.986 (mean 0.925) in the
solver's units, so A = 0.0133 becomes 0.0124 to 0.0142 over that choice. That range is a spread over the
definition of A, not an error of c.

## 1. What is solved

The perturbation is $`\varepsilon\,e^{\lambda\tau}\times`$ (periodic in τ), with τ = −ln(−t), in harmonics of the
background's frequency $`2\pi/\Delta`$ ($`\Delta = 3.4454`$ at D = 4). Two independent complex amplitudes
$`\varepsilon_1`$, $`\varepsilon_2`$ stand for the mode and its conjugate. The coefficient of
$`\varepsilon_1^a\varepsilon_2^b`$ is a solution at exponent ν = aλ + b·conj(λ), extracted by Cauchy sums on a 2D torus
of radius 0.02 in the amplitudes (`size_term.py`, residual jets of the full axisymmetric equations, no printed
formulas).

1. *First order.* `cone_match.Problem` (centre leg by a Schur start and RK4 in ln x, light cone by series with Taylor
   coefficients by FFT on 72 points; matching matrix M(ν) square, Ruhe successive linear problems) gives λ and the null
   vector w.
2. *Order 2.* The mode squared drives l = 0, 2 and 4 at ν = 2λ (the (2, 0) coefficient) and ν = 2 Re λ (the (1, 1)).
   Each is solved with the source's own series in the light-cone end series, the source integrated together with the
   first-order solution, and the free constants from the matching matrix at ν. For l = 0 the solution is in the
   polar-areal gauge with H0 = 0 at the centre (`Round`). At (1, 1) ν = δ = 2 Re λ is close to the null value 0, where
   the solution is $`\beta w_0`$ + regular, $`w_0`$ the null vector of the round matrix: that is the shift of τ, the
   change of period. The growing round mode (rate about 2.67) is excluded by the ansatz $`e^{\nu\tau}\times`$ periodic:
   it is tuned away by construction, not by a condition.
3. *Order 3.* The l = 2 source is at ν = λ + 2 Re λ. The solvability condition with the left null vector ℓ of M(λ) gives
   $`c_\ell = \ell^H \mathrm{rhs} / (\ell^H M'(\lambda) w)`$, the limit δ → 0. $`c_{fd}`$ is the pole coefficient at the
   finite δ = 2 Re λ. At finite Re λ the real part of c is ambiguous by $`2\kappa\,\mathrm{Re}\,\lambda`$ under
   $`\varepsilon \to \varepsilon(1+\kappa|\varepsilon|^2)`$, so only the limit is meant, and `c_ell` is the value
   reported. The two differ by 10 to 15% (D = 4, J = 22: −7.69 against −6.70).
4. *Amplitude.* $`\phi_{papers} = \phi_{solver}/\sqrt{2n}`$ with n = D − 2 (factor 0.5 at D = 4). $`A = k|\varepsilon|`$
   with k the geometric mean over half a period of the largest pole-minus-equator difference of φ, times that factor
   (0.4498 at D = 4). Then $`c_A = c/k^2`$ and the size where growth stops is
   $`A = k\sqrt{-\mathrm{Re}\,\lambda/\mathrm{Re}\,c}`$, which exists only when Re λ and Re c have opposite signs. A is
   the papers' A of OUT_OF_ROUND_PUZZLE.md.

The change of the background period is $`\Delta' = \Delta(1 - \mathrm{Re}(a)|\varepsilon|^2)`$ with a = δβ, so
$`\delta\Delta/A^2 = -\Delta\,\mathrm{Re}(a)/k^2`$.

## 2. Checks

The pass criteria were set before the runs: the order-2 solutions leave less than 5e-3 of their source in the full
residual, the order-3 solution less than 1e-2 of its source, and the size from ε and from $`c_A`$ agree to 1e-9.

| step | result |
|---|---|
| order 2 (l = 2, 4), all D passing | worst ratio 1.6e-4 to 2.6e-4 |
| order 2 with l = 0 added | D = 4, J = 22: l = 0 (1, 1) 1.8e-2, (2, 0) 7.5e-3; D = 3.99: 5.7e-2, 2.0e-2 (l = 4 (2, 0) 3e-2); D = 3.95: 6e-2, 1.5e-2 |
| order 3 | worst ratio 4.7e-4 at D = 3.99 (x = 0.2 to 0.84) |

The check at amplitudes a and a/2 puts a(f₁ + f̄₁) + a²(g₂₀ + g₁₁ + ḡ₂₀) into the full residual at x = 0.2, 0.55, 0.84
and compares a = 0.01 with a = 0.005. A residual that is a³ gives a ratio 8 and an uncancelled a² gives 4. The l = 2
residual has the a³ term, so its ratio is 8; l = 0 and 4 lose the a³ term by parity and give 16 (the l = 4 ratios are
11.7 to 15.6, since an a⁶ part is visible at the smallest x). The criterion, set before the run, is a lowest ratio of
7.0. At D = 3.95, J = 20 (`r2/controls_D3.95_J20b/`) the lowest ratio is 7.96 and the run exits 0. The amplitude was
first 0.02: there `drop20` passed (ratio 7.84), a control that did not fire. The l = 0 (2, 0) piece is small against the
rest of the residual at x = 0.84 at that size (`a3try2.log`: ratio 15.5 with the piece dropped, 15.9 with it, at a =
0.01). The amplitude was then lowered to 0.01 and the criterion kept, after that result; the first attempt's log is
`r2/controls_D3.95_J20b/a002_exits.log`.

Controls (`size_match.py verify --mutate=...`, J = 20, `r2/controls_D3.99_J20/exits.log`), each of which must exit 1:

| mutation | exit | decisive line |
|---|---|---|
| none | 0 | PASS, order 3 worst 4.71e-04 |
| `notie` (drop the source terms of the l = 2, 4 order-2 systems) | 1 | FAIL order 2 residual 1.65 of its source |
| `nothird` (drop the order-3 source) | 1 | FAIL order 3 residual 1.00 |
| `pole10` (add 10% of the pole term to the order-3 solution) | 1 | FAIL order 3 residual 4.85e-2, against 4.7e-4 |
| `wrong_lambda` (ℓ from the matrix at λ + 0.01) | 1 | FAIL order 3 residual 2.25 |
| `wrong_null` (second singular vector as ℓ for the shift) | 1 | FAIL period shift moved by 0.44 |

At D = 3.95 the same controls and the two that drop an order-2 source from the a and a/2 sum all exit 1
(`r2/controls_D3.95_J20b/exits.log` for the drops, `r2/controls_D3.95_J20c/exits.log` for the others):

| mutation | exit | decisive line |
|---|---|---|
| none | 0 | PASS, lowest ratio 7.96, order 3 worst 5.72e-04 |
| `drop11` (leave out the l = 0, (1, 1) source) | 1 | FAIL ratio 4.01 |
| `drop20` (leave out the l = 0, (2, 0) source) | 1 | FAIL ratio 5.16 |
| `notie` | 1 | FAIL order 2 residual 1.79 of its source |
| `nothird` | 1 | FAIL order 3 residual 1.00 |
| `pole10` | 1 | FAIL order 3 residual 6.16e-2 |
| `wrong_lambda` | 1 | FAIL order 3 residual 3.09e+01 |
| `wrong_null` | 1 | FAIL period shift moved by 1.10 |
| `scale2` | 1 | FAIL threshold size 2.622942e-02 by eps differs from 5.245883e-02 by c_A |

`scale2` (k doubled in $`c_A`$ only, so that $`c_A`$ changes by a factor 4 and nothing measured changes) needs a finite
size, which D = 3.99 does not have (same signs, size nan, exit 0 with nothing compared). At D = 3.95
(`r2/controls_D3.95_J20/`, exit codes in its `exits.log`) the unmutated run exits 0 with the size 0.02623 by ε and by
$`c_A`$ (solver's units), and `--mutate=scale2` exits 1: FAIL threshold size 2.622942e-02 by eps differs from
5.245883e-02 by c_A. The table and plot scripts have their own control: `size_term_table.py --check --mutate=c` and
`plot_size_term.py --check --mutate=c` (c moved by 1%) both exit 1.

## 3. How much the value moves

D = 4, M96 state, ku 36 (`r3/js/`, `python3 drivers/jtable.py`). Re c and the pieces it is the sum of: the cubic source,
and the l = 0, 2, 4 solutions of the (1, 1) and (2, 0) second-order systems. The ratio is the l = 0 (1, 1) second-order
residual over its source at x = 0.55, the check of section 2.

| J | Re λ | l = 0 (1, 1) ratio | Re c | cubic | g11 l=0 | g11 l=2 | g11 l=4 | g20 l=0 | g20 l=2 | g20 l=4 |
|---|---|---|---|---|---|---|---|---|---|---|
| 14 | −0.017308 | 3.3e-1 | −5.58 | −0.014 | −5.98 | 0.177 | −0.065 | 0.33 | −0.021 | −0.007 |
| 16 | −0.017367 | 1.5e-1 | −16.64 | −0.014 | −13.71 | 0.587 | −0.170 | −4.00 | 0.497 | 0.170 |
| 18 | −0.017382 | 7.3e-2 | **+1.46** | −0.014 | −5.16 | 0.245 | −0.064 | **6.57** | −0.164 | 0.048 |
| 20 | −0.017386 | 3.3e-2 | −8.26 | −0.014 | −8.30 | 0.172 | −0.064 | −0.03 | −0.023 | −0.002 |
| 22 | −0.017387 | 1.5e-2 | −7.69 | −0.014 | −8.05 | 0.172 | −0.065 | 0.30 | −0.026 | −0.003 |
| 24 | | 51 to 658 | void | | | | | | | |

The cubic, l = 2 and l = 4 pieces settle from J = 18 on. **The whole J dependence is in the two l = 0 pieces**, g11 and
g20 at l = 0, and the sign at J = 18 comes from g20 at l = 0 (+6.57, against −0.03 and +0.30). The l = 0 (1, 1) residual
ratio halves with each step of 2 in J from 14 to 22 (0.33, 0.15, 0.073, 0.033, 0.015), so J = 18 is less converged in
the l = 0 sector than J = 20 and 22; that is *numerical evidence* for trusting 20 and 22, not a bound. The (2, 0) l = 0
ratio is 3.9e-3 at J = 18, 20 and 22 alike, so the residual does not see the change of 6.6 in g20 at l = 0: the check
cannot tell those solutions apart.

The M96 and M128 states agree to 0.1% at J = 20 (−8.26 and −8.27), so the background resolution is not the limit. The J
spread is: J = 20 and 22 agree to 7%. The spread is over truncation choices, not an error estimate and not an enclosure.

**Cause of the J = 18 outlier (tested, localized).** The right side of the l = 0 (1, 1) system is the same at J = 18 and
20: the end values are 1.0130 (centre leg) and 0.2391 (cone leg), 1.0855 in all, at both (`l0n/l0src_*.log`). The
solutions differ, so the J dependence of the l = 0 pieces is in the solve, not in the sources: the matching matrix has
singular values down to 1e-8 of its largest, and the solution moves along them. Dropping the two smallest singular
directions of the J = 20 matrix (pseudo-inverse, `l0n/svdcut_D4_J20.log`) changes the l = 0 (2, 0) solution by 91% and
the (1, 1) solution by 4.9%, and changes no l = 0 residual ratio by more than 1% (3.34e-2 to 3.35e-2 at x = 0.55). So
the second-order check does not see that part of the solution. The same pseudo-inverse in the whole chain at J = 20
(`l0n/svdc3_D4_J20_k0.log`, `_k2.log`; the k = 0 run reproduces the chain bit for bit) moves g20 at l = 0 from −0.030 to
+0.333 and g11 at l = 0 from −8.302 to −8.667. The two cancel: Re c goes from −8.2627 to −8.2655 (0.03%) and Im c from
−53.78 to −56.21 (4.5%). So those two directions do not carry the 9.7 between J = 18 and J = 20 in Re c, nor the 6.6 in
g20 at l = 0. The cause of the J = 18 outlier is not found; it is in the l = 0 solves, whose matrix is ill-conditioned.

**Cause of the J = 24 failure (tested, localized).** The l = 0 (1, 1) solve is accurate (linear residual 8e-10), but the
right side it is given is not the same size. Its end value is the sum of a cone-leg part and a centre-leg part
(`l0n/l0src_*.log`): the cone-leg part is 0.2391 at both J = 20 and 24, the centre-leg part is 1.013 at J = 20 and
**1657 at J = 24**. At J = 24 all of it is in the z block at the top odd harmonics, |m| = 35 to 49 (`l0n/l0blk_*.log`);
at J = 20 only the lowest harmonics are filled. At J = 20 the centre-leg end value is the same to five digits for source
interpolation widths 6 to 16 and for cuts of the sources below x = 0.01; at J = 24 it is 1.5e3, 1.7e3, 9.4e2 and 5.9e3
at widths 6, 8, 12 and 16, so it depends erratically on how the sources are interpolated (`l0n/l0cut_*.log`). With all
sources set to 0 it is 0, so it is the sources that excite it. A noise in the right side of relative size 1e-8 changes
the solution by 1.2e-4 at J = 20 and 1.5e-2 at J = 24 (`l0n/l0noise_*.log`), the smallest singular values of the
matching matrix over its largest being 3.05e-8, 1.54e-8, 7.85e-9 and 5.3e-9 at J = 18, 20, 22 and 24. *Conjecture*, not
tested: the particular solution of the centre leg is not renormalised during its integration and grows at the truncation
edge, as a fast-growing mode of the top harmonics. The order of the end series (ku = 36) and the matching point were
varied for J = 24 only (ku 44), where nothing changed; they were not varied on their own at J = 20 or 22.

## 4. Where the second-order check fails

| D | state | l = 0 (1, 1) ratio | other |
|---|---|---|---|
| 3.97 | d39b M64 | 16 to 68 | (2, 0): l = 0 0.07 to 0.97, l = 2 0.34, l = 4 1.3 |
| 3.90 | d39c M96 | 20 to 190 | l = 2, 4 (1, 1) up to 1.5 |

Their c (+8.9 at D = 3.97, +61 at 3.90) is void. At D = 3.97, J = 12 (`r3/s3/`; ratios are residual over source) the
following was tested:

| test | result |
|---|---|
| width of the stencil for y_xx, 9 against 17 points | same ratios to 3 digits |
| y_xx formed from the matrix and source stencils instead of differencing y (`DERIV_EXACT`) | same ratios |
| Cauchy ring ρ = 0.02, 0.005, 0.0025 | the (2, 0) ratios fall from 0.04 to 0.8 at ρ = 0.02 to 1e-3 to 1.5e-2 and agree at the two smaller ρ; the l = 0 (1, 1) ratio stays at 5.8 to 6.2 at every x and ρ |
| explicit shift unknown with a phase condition (bordered system, the null vector of the l = 0 matrix at ν = 0) | the same solution to 1e-12; the linear solve is exact, so near-singularity is not the cause |
| residual by row of the l = 0 (1, 1) solution u | the solved rows (W, trace) are right to 4e-4 of their source or better; the unsolved rows tt, tr, rr carry the error, which follows the profile of the source in x |
| the same rows for the null vector w itself (first-order mode left out of the sums) | u's residual is 270 times w's in every row and at every x; w itself leaves tt, tr, rr unsolved at about 1e-2 of its size |
| residual of u fitted by one amplitude times the residual of w at ν = δ | removes 18% of the residual: the error is not along the shift direction |
| near-null cluster (last four singular vectors) searched for the combination with the smallest tt, tr, rr residual | no combination matches ∂τ of the background better than the last vector (misfit 0.93 against 0.57) |

The cause is therefore not found. What is established: the failing quantity is the residual of the unsolved rows of the
l = 0 (1, 1) solution, not its linear solve, its derivatives or its Cauchy sums; it is about 6 times the source at
δ = 0.0045; and the order-3 sums at ρ = 0.02 are probably contaminated there, since the l = 0 (1, 1) solution reaches
|u| ≈ 1.1×10³ and ρ²|u| is about 0.4 at that ring. A remaining candidate (*conjecture*) is the unused row E_tr: with
G, trace and W solved, tt, tr and rr hold only through the constraint propagation, which at ν = δ ≈ 0 does not force
them. The mode's own eigenvalue solve cannot reach 1e-12 in its step at D = 3.90 (finite-difference floor about 3e-12),
so `--tol=1e-10` was used at D = 3.99, 3.97 and 3.90; D = 4 and 3.95 ran at 1e-12.

## 5. The change of period: not validated

The shift comes out at −24.3 A² (D = 4, J = 22), −24.9 (3.99) and −27.4 (3.95), against −43, −31, −3.6, −8.9 of the
papers (which disagree with each other, OUT_OF_ROUND_PUZZLE.md). It is within 22% of the −31 only by chance, and I do
not take it as agreeing. The β that gives it uses the null vector $`w_0`$ of the round matrix scaled to carry
$`\partial_\tau\phi_0`$. `r2/shift_diag/` shows the χ block of $`w_0`$ matches $`\partial_\tau\phi_0`$ with a constant
complex ratio on the cone side (x ≥ 0.7, misfit 0.25) but not at the centre (misfit over all x 0.54), and the round
matrix has three near-null singular values (3e-8, 1.5e-8, 1.5e-8). My reading (*conjecture*): the null vector holds a
time-reparametrization gauge piece, or the matrix is inaccurate near the centre. The control `wrong_null` fires, so the
number does depend on the null vector. Until the misfit is understood the period column of the CSV is a diagnostic, and
the shift is neither a result nor a mismatch with the papers.

## 6. Second way, picture, forecast

- The collocation of the second way is `solver/newmath/size_colloc.py` (the order-2 and order-3 problems on the nodes of
  `Colloc`, the sources from the same residual jets and Cauchy sums as the matching). It does **not** agree with the
  matching at the same number of harmonics, so there is no second way to a value (D = 4, J = 6, N = 64, b = 0.01: the
  order-2 residual is far from its source, c is of order 10¹²). The first-order mode converges slowly and not
  monotonically in the node number (Re λ at J = 6, N = 40 to 128: 0.0092, 0.0045, 0.0071, 0.0064, 0.0072; matching
  0.0070836), because the Chebyshev coefficients of the background decay only as n^−2.5 and those of the source as
  n^−3.5. The full nonlinear residual at order 2 is the arbiter: matching passes it (1e-4 at J = 20, 1e-2 at J = 6, its
  controls fire) and collocation fails it by order 1. `size_colloc.py constraints` shows where: the order-2 solutions
  violate the constraint rows G and T by 15 to 60 times their sources (the first-order mode's residual in them is 2e-3
  and 4e-3, absolute), so the derivative-of-source terms are not resolved at the node numbers reached. The control
  `--mutate=notie` exits 1 as does the unmutated run, so it does not discriminate; `plumbing` (the collocation rows
  against the stored rows, 5.7e-14, and 5.1 with `--mutate=scramble`) does. The two methods share the residual jets, the
  Cauchy sums, the background, the `cone_match` blocks and the row sources; only the linear solvers differ. No
  manufactured case that both pass and that separates them was found, so which of the two is wrong at the node numbers
  reached is decided only by the residual check, and the second way is **not achieved**.
- Picture: `size_term.svg`. It uses the repository's `hp/data_graphs.py`, which is older than the canonical copy of the
  graph skill. A point exists only where Re λ and Re c differ in sign, so it has one point (D = 3.95) and the published
  value at D = 4.
- Forecast written before the runs (`forecast.md` in the task folder): Re c > 0 at D = 4 **missed**; |Re c_A| within 0.3
  to 300 with 8.5 inside a factor 30 and outside 3 **hit** (38 to 41, a factor 4.5 to 4.8 from 8.5, opposite sign); A*
  within a factor 5 of 0.045 **not scorable**, there is no size at D = 4; the period shift matching none of the four
  published values within 20%: hit, but the shift is not validated.

## 7. What is not done

- The cause of the J = 18 outlier (localized to the l = 0 solves; two singular directions ruled out) and the mechanism
  of the J = 24 failure (localized to the centre-leg particular solution of the l = 0 (1, 1) system; the mechanism is a
  *conjecture*). J = 26, the ρ test of the order-3 sums at J = 20 (stopped for memory) and the J sweep at other D.
- A cause for the failures at D = 3.97 and 3.90, so no c near the sign change of Re λ and no trend of the out-of-round
  size with D beyond D = 3.95.
- The refinement of ku and of the matching point on their own at D = 4.
- The collocation cross-check of a value.
- A validated period shift.
- A comparison of the amplitude convention of the published curve with the half-period mean used here: its c = 8.5 is
  quoted as given.
