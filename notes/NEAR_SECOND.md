# NEAR_SECOND: can a collapse be evolved near the second echoing solution? (#1331, step 1)

**Verdict: do it only after two things, and only to about one echo.** Every number below is printed by
`python3 solver/matter/near_second_scope.py` (exit 0; `--mutate=gamma` exits 1).

- **Step 2 (control on solution 1) is run** (section 7): one echo at 1% took 2048 cells, not the 2.6e4 *assumed* here.
  It can start at D = 20.043653, in double-double, after one code change: reading the
  starting slice from a stored state (section 4). The state `up2_D20.0437.npz`, γ = 0.473754 and Δ = 2.111140 are
  stored, and F411 reads the evolved critical solution as DSS there. Growth over one echo is e^(Δ/γ) = 86.16 (two stored
  sources agree to 1e-12): the added amplitude must stay below 1.2e-3 and above the truncation error. One echo at 1%
  needs about 2.6e4 cells across the first slice: 43 minutes per double-double run (*assumed* cost model).
- **Step 3 is run at D = 12, not near D = 20** (sections 8 to 10). Each of solution 2's growing modes can be added alone
  (section 9). With one tuned parameter, data near solution 1 reach its echo. Data near solution 2 hold one echo of
  theirs and, at the two smaller time steps, then echo with solution 1's period. Whether that is a threshold is not
  decided: at step 0.1 the error at the moving end makes other black holes near the change of label (section 10).
- **Step 4 (search in three parameters) is not worth doing.** The three modes grow by 236 to 400 per echo (D 20, a
  spread over fits, section 1). A fixed grid resolves 2.9 echoes only at 1e5 cells (10 hours per run), and the grid
  that follows the echo (section 10) needs a moving end whose error is not yet under control.

## 1. Which D

Growth over one echo is exp(Re λ Δ), λ in the echo's own log time, Δ its period in it. For solution 1, λ = 1/γ.

| solution, D | Δ | growing modes λ | exp(Re λ Δ) | source |
|---|---|---|---|---|
| 1, ∞ | 1.643894 | 2 | 26.78 | `hp/data/second_solution_limit.csv`; GAMMA.md |
| 2, ∞ | 1.496023 | 2; 2.206976 ± 1.187382i | 19.93; 27.16 | `solutions_all_D.csv`; `solver/inner_conv/data/modes_by_solution.csv` |
| 1, 20.043653 | 2.111140 | 2.1108 | 86.16 | `solutions_all_D.csv`; `hp/data/gamma_all.csv` |
| 2, 55 | 1.795258 | 1.95126; 2.23685 ± 0.76369i | 33.2; 55.5 | `hp/data/second_solution_low_modes.csv` |
| 2, 65 | 1.749886 | 1.96464; 2.23100 ± 0.82408i | 31.1; 49.6 | same |

- The pair turns by 1.776, 1.371 and 1.442 rad per echo at D = ∞, 55 and 65. Solution 1's Δ and γ are taken where both
  tables hold the same D (167 of 197 γ rows); its growth per echo is 10031 at D 4 and 27.5 at D 1000.
- **D = ∞ tells** the count (one real mode, one pair) and the size, 20 to 30 per echo. **It cannot tell** the finite-D
  rates. The pair's real part is 2.2411, 2.2368, 2.2310, 2.2256 at D 50, 55, 65, 80 and 2.2070 at ∞. A quadratic in
  1/(D − 2) through D 50, 80 and ∞ misses D 55 and 65 by 2.1e-4 and 1.7e-4. Its value 2.3427 at D 20.043653 is an
  extrapolation by a factor 2.6 in 1/(D − 2): *assumed*. Solution 2's Δ there is 2.31328 (`hp/delta_nodes.py`).
- **Below D 50 the pair does not stay a pair.** From D 8 to 16.27 all three rates are real, and the two upper ones
  approach each other as D rises (`solver/rt/data/rt_modes.csv`; states solved to 1e-26 or better, linearized constraint
  below 2e-8):

  | D | lowest | middle | upper |
  |---|---|---|---|
  | 8 | 1.2132 | 1.9200 | 2.8835 |
  | 12 | 1.3643 | 2.0489 | 2.8109 |
  | 13.18 | 1.4058 | 2.0791 | 2.7723 |
  | 13.92 | 1.4313 | 2.0981 | 2.7450 |
  | 14.93 | 1.4647 | 2.1247 | 2.7048 |
  | 16.27 | 1.5077 | 2.1644 | 2.6435 |

  With them in the fit (`near_second_scope.py --split`; polynomials of degree 2 to 5 in 1/(D − 2) through these D, 50,
  55, 65, 80 and ∞) the two meet between D 16.7 and 22.4 and are a pair above that. The fastest rate at D 20.04 is then
  2.36 to 2.59, so 236 to 400 per echo: a spread over fits. The value 2.3427 above used no D below 50. *Numerical
  evidence.*
- **Not found: the upper rate at D 18.06.** At 32 points of half a period the lowest two are there (1.5623 and 2.2378).
  Where the upper one should be, near 2.5 to 2.6, only zeros that violate the constraint turn up. More points were not
  tried, so this does not say that the two have met.
- **To compute the modes at D ≈ 20:** the RT program (`rtshoot modes`, `solver/rt/rt_shoot_modes.py`), as at D 8 and 12,
  or `hp/second_low.py` (`convert`, `refit`, `rates`, `count`, `locate`) on a form-S state of solution 2, with the Rust
  `hpkernel` (local machines only). Form-S states exist for D 36 to 250
  (`I1326-dh370/low/walk/*/D*/release_ls_h*_D*.0000.npz`) and a D 24 state (SECOND_SOLUTION.md 4); at D 24 harmonic 13
  has a singular value of 5e-16, and at D 80 the double-double count was invalid. The program finds zeros of det M, not
  eigenvectors, and I found no finite-D eigenvector program. Adding one mode alone needs it.

## 2. How many echoes

A start off the solution by ε along the fastest mode leaves it (size 0.1) after N = ln(0.1/ε) / (Re λ Δ) echoes. The
mode's prefactor is *assumed* 1: 10⁻³ or 10³ would move N at D = ∞ by +2.1 or −2.1. The program recounts N echo by echo.

| solution, D | rate used | N at 1e-16 | N at 1e-32 |
|---|---|---|---|
| 1, ∞ | 2 | 10.51 | 21.71 |
| 2, ∞ | 2.2070 (pair) | 10.46 | 21.62 |
| 1, 4 | 2.6741 | 3.75 | 7.75 |
| 1, 20.043653 | 2.1108 | 7.75 | 16.02 |
| 2, 55 | 2.2368 | 8.60 | 17.78 |
| 2, 20.043653 | 2.3427 (*assumed*) | 6.37 | 13.17 |

- **Second way:** D 4 gives 3.75; the code's bisections at D 3.05 and 4 read two (LOW_D_BELOW.md 4.1).
- **Roundoff does not limit it:** at D 20.04 a double and a double-double start would allow 7.7 and 16.0 echoes. The
  truncation error seeds the modes at 1e-5 to 1e-3. *Assumed:* (10/cells)², cells counted across L = T* − t. One echo at
  a seed of 1e-5 (1% of the largest linear amplitude 1e-3) needs 3162 cells at its end: 2.6e4 at the start for solution
  1, 3.1e4 for solution 2. Measured since on solution 1 (section 7): the constant is 2.4 to 21 over the echo, not 10,
  and the distance to the state after one echo is 4.4e-3 on 2048 cells, far fewer than 2.6e4.

## 3. What the code can do

`ell_collapse.py` (float64, numba) and `ell_collapse_dd.py` (double-double, ℓ = 0 only; its `evolve_data` takes stored
data and hands snapshots back), in `solver/matter/`.

- **Coordinates:** polar-areal gauge, central proper time (α(t, 0) = 1), unknowns χ, X = χ_r, Π̃ = Π/rˡ; a and α from
  the constraints. D enters as n = D − 2 in the powers of r and the constraints, non-integer allowed.
- **Grid:** r = L_g sinh(x/L_g), L_g = 0.05, dx = 4e-4, r_max = 30; second order, RK4, CFL 0.3, Kreiss-Oliger term 0.5.
  The spacing is uniform below r = 0.05: the centre is not refined as the echoes shrink.
- **ℓ = 0 in float64 is NaN as shipped** (two powers of r infinite at r = 0; I confirmed it); LOW_D_BELOW.md 4.1 zeroes
  them.
- **Passed and failed.** F396: a D 14 control misses its γ bar (−0.068 against 0.06); above D ≈ 20 the near-vacuum
  response grows with the amplitude. F397: that is float64 roundoff amplified at the centre (no growing mode through D
  40), but at D 60 the Kreiss-Oliger term adds a true mode. F411: double-double reads DSS at D 20.04 by both rules; at D
  24.08 and 30.07 the width-1 jobs pass, the width-0.5 jobs miss rule R (+0.144, +0.137 at dx 1e-4); none reads CSS.
  F393: at D 3.02 only two echo triples are valid; its D 3.05 error is 0.067, LOW_D_BELOW.md's −0.027 (not reconciled).
- **Seconds per run (this sprite, one thread, 2026-12-26).** `--time` reproduces the stored ℓ = 1 record at dx 6e-4
  (status, t and peak to 1e-9): 6.3 s dispersed, 2.8 s collapsed (the Mac's median over 39 runs: 11.4 s). `--time-dd` at
  D 20.043653, r_max 10: 1.1 s at 151 points, 3.8 s at 301, 14.2 s at 600, so ∝ 1/dx², plus about 15 s to compile.
  `ell_collapse_dd.py selftest --n=20000` exits 0 (worst relative error 7.3e-32, bar 1e-30; `--mutate=prod` exits 1).
  The dd jobs' own seconds are in raw folders I do not have. I ran all of it in a second venv with numba.

## 4. Starting from a stored state

The equations of `hp/src/model.rs` are the evolution's in τ = −ln(T* − t), x = r/(T* − t), with
p = r(X + Π̃), m = r(X − Π̃) (ℓ = 0), c = α/a, and ds² = e^(−2τ)[a²((x² − c²)dτ² − 2x dτ dx + dx²) + x²dΩ²].
`--map` checks it symbolically: the p and m equations, the constraint for a and the metric (g_tr = 0, g_tt = −a²c²,
g_rr = a²) reduce to zero; `--map --mutate=map` flips a sign and exits 1. *Checked symbolically.*

- **Slices:** τ = const is a polar-areal slice, the evolution's own. Pick τ₀ and L₀ = T* − t₀ (free, by the scale): r =
  xL₀. The evolution needs X = (p + m)/(2r) and Π̃ = (p − m)/(2r) on the grid, in double-double for the dd file. a and α
  follow from the constraints, so the state's a and c are a check. χ enters no ℓ = 0 equation.
- **Centre:** a(0) = 1, and central proper time is dt = c₀(τ) e^(−τ) dτ with c₀ the state's centre datum (periodic
  factor, so Δ is the same in both times). Regularity: p ≈ rΠ̃(0), m ≈ −rΠ̃(0), so X is odd and Π̃ even, as the code
  assumes. p and m flip sign over half a period; a and c do not.
- **Outside x = 1:** the state ends at the horizon series. Data at x > 1 reach the centre only after T* (x = 1 is the
  null cone of the singular point), so the cut at x ≈ 1 + δ does not change the interior. It does not make a fixed grid
  usable: on the whole grid the run ends in a trapped surface or a blow-up by t = 0.43, and the arrays have to end on a
  surface inside the domain of dependence (section 7). Whether the horizon series continues past x = 1 at D 20 is not
  known.
- **Reading a state:** `hp/largeD_profiles.py` `profile(f, xs)` gives p, m, a, c on the half τ grid, through `hpkernel`.
- **Stored states of solution 2 at D ≤ 30,** by the source column of `solutions_all_D.csv`: D 12 to 28.5071, series
  nodes (`all_D_nodes.csv`; states `s2_D<D>_M33_J200_a0.08.npz`, read by `hp/delta_nodes.py --make`; folder not named
  here); D 6.875 to 12, form S (`I1326-dh370`; D 8 in `I1326-s2-mm5`); D 6.15 to 7.5, form A on tilted lines
  (`I1326-s2-mm5`); D 7.0039 to 8.125 typed from [REPORT_1326d.md](REPORT_1326d.md), no state named. I need the raw
  INDEX.md, and a converter for the series states, which I did not find. Solution 1 at D 20.043653: `up2_D20.0437.npz`
  (`gamma_dd.jsonl`; double-double, M 32).

## 5. Prior work (no novelty claim)

Nine WebSearch queries (standard mode, 2026-12-26) and two fetches: I read result lists and what the fetch tool returned
to my questions, not the papers in full.

- Liebling, PRD 58, 084015 (gr-qc/9805043): a complex field's CSS solution has several unstable modes; one family of
  data reaches it (abstract), and for κ ≳ 0.1 "it is the DSS which has multiple unstable modes". Hirschmann,
  gr-qc/9506078 (excerpt): complex field, two growing modes. Gundlach, gr-qc/9604019 (excerpt): the real field's
  Choptuik solution has one growing mode.
- Bizoń, Chmaj and Schmidt, gr-qc/0608102 (fetched): 5D vacuum, two parameters; p* bisected for each a, then a*
  bisected; a codimension-two DSS attractor, Δ₂ ≈ 0.395, rates 6.67 and 6.03; one example tuned to about 1e-26 in
  quadruple precision. The page gives no echo count or grid.
- Gundlach, Hilditch and Martín-García, arXiv:2507.07636 (first 100 000 of 317 589 characters, fetched): "there could
  also be more than one type II critical solution for m = 0, although this has not been observed" (Sec. II.6).
- Result lists only: arXiv:2209.08404, gr-qc/0305003, hep-th/0502034, arXiv:2602.10185, arXiv:1908.05971.
- **No evolution near a second DSS solution of the real massless field, and no multi-parameter tuning for one, turned
  up.** That says only what nine queries found.

## 6. The smallest useful experiment
1. **Code (not done here):** initial data for both files from `profile` at one τ₀, and a double-double `evolve` that
   accepts it and returns slices.
2. **Control on solution 1,** D = 20.043653, double-double, two grids (2.6e4 and 5.2e4 cells across L₀): the unperturbed
   start first (its drift is the truncation seed, ∝ dx²), then plus a₀ times the growing mode, or the fields times 1.01.
   Rate and period to 1% on both grids. A wrong period must leave at once.
3. **Then** solution 2's modes near D = 20, step 3, and step 4 only with a regridding code.

## 7. The control on solution 1, run

`solver/matter/near_start.py` starts `ell_collapse_dd.py` from solution 1's stored state at D = 20.043653, N cells
across L₀ (table `solver/matter/data/near_start_control.csv`, runs in `I1331-control-win2` of choptuik-large-d-raw2).
**The period is met. With shapes from the pass matrix the rate is within 1% in γ, but per lobe only for one of two
shapes, chosen after seeing the other.** `check` holds the period and causality bars. *Numerical evidence.*

- **The arrays' end decides the run.** With the end on the whole grid or on the ingoing light ray, its errors grow and
  the run fails by t = 0.66, so §4's smooth cut does not work on a fixed grid here. The end used moves faster than
  light, dr/dt = −1.149 α/a, from x = 1 to the centre at τ₀ + 9Δ/8: nothing enters it. At τ₀ + Δ it holds 125 cells of
  4096.

| N | distance to the state at Δ/4, Δ/2, 3Δ/4, Δ | Δ from the zeros of Π̃(0) |
|---|---|---|
| 2048 | 1.3e-5, 6.9e-4, 2.9e-4, 4.4e-3 | 2.111565 (+0.020%) |
| 4096 | 3.6e-6, 1.9e-4, 8.0e-5, 1.3e-3 | 2.111263 (+0.006%) |
| 8192 | 9.9e-7, 5.4e-5, 2.2e-5, 3.6e-4 | 2.111175 (+0.002%) |

- **No rate from a bump** 10⁻⁶ e^(−(r/0.3)²) on Π̃: it did not excite the mode. It is linear in size and sign, but does
  not grow. A perturbation shaped like two grids' difference at Δ/2 does (650-fold between the first two lobes of
  Π̃(0)), and the bump's effect at the third lobe is 10⁻⁵ of it: the bump has little of what grows.
- **Rate from two grids, chosen after seeing the data.** I_j is the extremum of Π̃(0) between its zeros j and j + 1
  times their distance, K_j the same with the zero before. The mode changes their differences by −e^(Δ/2γ) = −9.282 from
  lobe to lobe. Below, the ratio, γ against 0.473754 and the growth per echo against 86.16:

| difference | 2048 − 4096 | 4096 − 8192 |
|---|---|---|
| I, lobes 1 to 2 | −9.23: +0.27%, 85.1 (−1.2%) | −9.14: +0.72%, 83.5 (−3.1%) |
| K, lobes 1 to 2 | −9.83: −2.5%, 96.6 | −9.69: −1.9%, 93.9 |
| K, lobes 2 to 3 | | −9.85: −2.6%, 96.9 |

- On the finer pair I's error grows and K's falls. I has no third lobe there (the 4096 run fails before the fourth
  zero). The grid also feeds the difference at every step, perhaps about like e^(2τ) (ratio −8.26), close to the mode's.
- **A perturbation put in once** has no such source. Shaped like the grid difference it grows by −6.1 from the second
  lobe to the third, and the bump by −1.3, on 4096 and 8192 cells: neither is the mode (`check --part=rate` exits 1).
- **A pass** runs a perturbed start over Δ/2, maps the difference back, turns the sign of p and m and takes out the two
  symmetry directions. Power iteration on it does not settle: after 8 to 10 passes it gives −8.07 to −8.53, from −6.3 to
  −9.8 on the way (`check --part=power` exits 1). In 19 space dimensions the center sees high derivatives of the data,
  so the map stretches what a fit of the shape adds.
- **So the pass map is taken as a matrix,** from one pass of each of x T_k and T_k, k ≤ N, by least squares on x ≤ 1. At
  N = 8 with a flat weight the largest growth is −9.684, −9.405, −9.313 on 2048, 4096, 8192 cells, and
  (4 v₈₁₉₂ − v₄₀₉₆)/3 = −9.282. At N = 7 and 8 on 8192 cells seven weights give −9.260 to −9.318
  (`check --part=matrix`). N = 4 to 6 give −9.00 to −9.47, and N = 9 and 10 depend on the weight.
- These values come from passes at each function's own amplitude (section 8). At one amplitude of 10⁻⁶ they read
  −9.686, −9.404, −9.311, −9.280 and −9.258 to −9.317.
  `near_start.py table --dir=<control runs> --passes=<those passes>` writes the table;
  the full runs below start from the eigenvector of the 10⁻⁶ matrix.
- **Full runs with the 4096-cell eigenvector of N = 8,** at 10⁻⁷ and 10⁻⁸, on 4096 and 8192 cells:

| weight | lobes 1 to 2 | lobes 2 to 3 | γ | growth per echo |
|---|---|---|---|---|
| flat | −9.41 | −9.42 to −9.47 | 0.4696 to 0.4709 (−0.9 to −0.6%) | 88.5 to 89.7 |
| x⁶ | −9.29 to −9.30 | −9.30 to −9.35 | 0.4721 to 0.4736 (−0.35 to −0.04%) | 86.3 to 87.5 |

- I and K agree to 0.06% in these, so their disagreement above comes from the grid difference. The two shapes differ
  by 1.3% per lobe: a few lobes measure the shape as much as the mode. `check --part=pure` exits 1 (flat),
  `--weight=x6` exits 0, and its control `--mutate=bump` exits 1. Step 3 should take its shape from the matrix and quote
  the spread over degrees and weights with the rate.
- **Controls:** Δ × 1.01 (where the state's series reach) starts 6×10⁻³ off and blows up at t = 0.22. Π̃ × 1.01 gives
  164 per echo. An end at 0.98 α/a grows junk. A bump rounded to float64 is not linear: its cell-to-cell noise grows at
  the centre. A run to τ₀ + 17Δ/16 takes one thread 5 min on 4096 cells and 14 on 8192, a pass 2 and 5.

## 8. The pass matrix of solution 2: not decided

The growing modes of solution 2 at D = 20.043653 were to be read from the pass matrix of section 7, on x T_k and T_k,
k ≤ N. It was first tried on solution 1, whose answer is one mode. **The result: this method does not decide solution
2.** At N = 7 to 10 no value of solution 2 is stable. That range is too coarse for it, and on the range it needs, N = 10
to 13, the method loses solution 1's own mode. The rules, the floors and the matrices of each range were fixed before
any eigenvalue of solution 2 on that range was formed. Table `solver/matter/data/near_start_second.csv`, runs in
`I1331-control-win2` and `I1331-step3-win2`. `python3 solver/matter/near_start.py check --part=spectrum` exits 0, and
with `--mutate=raw`, `full`, `dtau`, `noplant`, `inverse` or `coarsefit` it exits 1. *Numerical evidence.*

**Two changes to the method, both made after a first failure:**

- With the two symmetry directions left in, the matrix gives no mode. The two are nearly parallel, with μ = −1 and
  −2.87. They are taken out of the matrix, which is exact because the map keeps their span, and their own eigenvalues
  come from one direct pass of each.
- The λ = 0 direction is not ∂τu. The run's time is central proper time, so it is ∂τu + α(∂τ + x∂x)u with
  α = t*/c₀(τ₀) − 1 = −0.1298; the passes give −0.1296 (4096 cells) and −0.1298 (8192). The symmetry pair then reads
  λ = 0.999901 and 0.000097 on 8192 cells.

**The rule.** A mode is an eigenvalue found at N = 7, 8, 9 and 10, each within 10% of their mean, under the flat
weight and x⁶, the two means within 10%, and above the floor F; both members of a complex pair must appear. Anything
else found is *not decided*. λ takes the principal branch of ln(−μ); the neighbor branch is a column of the table.

**Two matrices:** the 8192-cell one, and M* = (4 M₈₁₉₂ − M₄₀₉₆)/3, entry by entry. M* is allowed because
‖M₄₀₉₆ − M₂₀₄₈‖/‖M₈₁₉₂ − M₄₀₉₆‖ is 3.80 to 4.01 and the median of that ratio over the entries 4.00 to 4.02 (N = 7 to
10, both weights): second order. Solution 2 gets M* only if its own ratios lie in 3 to 5.

**Two floors.** F is the largest |μ| of a false eigenvalue of solution 1: below it a value is not distinguished from
noise. F_c is the size from which every planted mode is found: only above it is the absence of a further mode shown.
So a count of solution 2 reads "at least n modes with |μ| > F", and "exactly n" only above F_c.

| matrix | solution 1's mode | F | F_c |
|---|---|---|---|
| 8192 cells | −9.35 (flat), −9.28 (x⁶) | 4.81 | 20 |
| M* | −9.273, λ = 2.1099 (1/γ = 2.1108) | 1.81 | 20 |

**The planted test.** A rank-one term gives a smooth shape g (of degree 10) the eigenvalue μ: L + (μg − Lg)ℓ, ℓ the
part along g, with Lg taken from the next coarser matrix so that the grid's error on g stays in. "Found" means a value
within 20% of μ under both weights; at 10%, the rule's own tolerance, the table is the same.

| shape (q, r), matrix | 1.5 | 2 | 3 | 4 | 6 | 10 | 20 | 40 |
|---|---|---|---|---|---|---|---|---|
| Gaussian e^(−2x²), both | no | no | yes | yes | yes | yes | yes | yes |
| narrow e^(−4x²), both | no | no | no | no | no | no | yes | yes |
| q only, 8192 cells | no | no | no | no | no | yes | yes | yes |
| q only, M* | yes | yes | yes | yes | yes | yes | yes | yes |

- The three shapes were chosen after a first one, a wave cos 6x², failed: the map amplifies it strongly, so its term
  changed the whole spectrum and not one mode. The code now requires ‖Lg‖ < 0.5‖g‖.
- The matrix is strongly non-normal (19 space dimensions stretch the data, section 7), so small grid errors move its
  eigenvalues: without them every planted value comes out exact. For the narrow shape at 6 and 10 the term also costs
  solution 1's own mode, so that shape is a harsher test than a second mode of the solution would be.

### Rules for solution 2, fixed before its eigenvalues

- M* of solution 2 is used only if its own ratios, norm and median, lie in 3 to 5 at every N and weight. Its control
  run converges at order 1.7 to 2.0, so they may not. Otherwise the 8192-cell table with F = 4.81 is the result.
- F* was measured on solution 1, and solution 2's false values may be larger. So a value of M* between 1.81 and 4.81
  counts as found only if it is stable in N within 10% under both weights in M* **and** the plain 8192-cell matrix
  carries it: its eigenvalue nearest the M* value, the distance averaged over N = 7 to 10 and both weights, is within
  10% and closer than the 4096-cell matrix's. Otherwise it is *not decided*.
- The two symmetry directions are taken out as on solution 1, with solution 2's own α = t*/c₀ − 1, which is given beside
  the α of its two direct runs.
- Every value is reported, also those that fail, with the reason.

### Solution 2 at N = 7 to 10: no stable value

Solution 2 was solved at D = 20.043653 as a centre series (`near_start.py series`, M = 25, J = 160; Δ = 2.313280324552,
5×10⁻¹¹ from `hp/delta_nodes.py`) and started like solution 1. Its control run converges to the state: 9.6e-6, 3.9e-4,
3.3e-4 and 2.5e-3 from it at Δ/4 steps on 4096 cells.

| matrix | stable values, N = 7 to 10 |
|---|---|
| 4096 cells | none |
| 8192 cells | none |
| M* | none |

Solution 2's ratios are 3.53 to 4.00 (norm) and 3.93 to 4.01 (median), so M* was formed. It agrees between
(4 M₄₀₉₆ − M₂₀₄₈)/3 and (4 M₈₁₉₂ − M₄₀₉₆)/3 while its values change with N. The passes of this table were made at
amplitude 10⁻⁶.

**Its two symmetry rates.** The direct passes start from the two directions fitted by polynomials. With degree 18 the
fit is off by 2×10⁻⁸ (10⁻¹⁰ for solution 1), and the growing directions carry that into the pass:

| fitted degree, cells | λ of T (1) | λ of scale (0) | α from the passes (state: −0.18726) |
|---|---|---|---|
| 18, 4096 | 0.9970 | 0.0053 | −0.18514 |
| 18, 8192 | 0.9979 | 0.0043 | −0.18553 |
| 24, 4096 | 0.9988 | 0.0013 | −0.18676 |
| 24, 8192 | 0.9997 | 0.0003 | −0.18715 |

`check` judges degree 24; `--mutate=coarsefit` judges degree 18, where the scale eigenvector keeps 0.0021 of T, over
0.002. The state is not what limits this: at M = 21 in place of 25 the control's distance at Δ/2 changes by −0.3% and
−1.0% (4096, 8192 cells), and α from the degree-18 passes by −3×10⁻⁵ and −4×10⁻⁵.

### A second range of N

The two symmetry directions are exact and need no rate, so they measure how large a basis must be
(`misfit` rows of the table; no evolution). The basis is even in x: x T_k(u) for X and T_k(u) for Π̃,
u = 2(x/1.25)² − 1. Misfit on x ≤ 1, the larger of the two directions:

| N | solution 1, flat | solution 2, flat | solution 1, x⁶ | solution 2, x⁶ |
|---|---|---|---|---|
| 7 | 2.5e-6 | 4.1e-5 | 6.3e-7 | 1.1e-5 |
| 8 | 9.2e-7 | 1.8e-5 | 1.5e-7 | 2.3e-6 |
| 9 | 2.3e-7 | 7.7e-6 | 4.3e-8 | 9.3e-7 |
| 10 | 4.4e-8 | 2.6e-6 | 9.3e-9 | 3.7e-7 |
| 11 | 7.3e-9 | 7.1e-7 | 1.6e-9 | 1.2e-7 |
| 12 | 1.1e-9 | 1.6e-7 | 2.7e-10 | 3.2e-8 |
| 13 | 2.4e-10 | 3.2e-8 | 3.5e-11 | 7.1e-9 |

Solution 2 has solution 1's misfit at N = 7 from N = 11 on, and that at N = 10 from N = 13 on. **The range is N = 10 to
13:** N = 10 misses the first mark by 4% under the flat weight (2.6e-6 against 2.5e-6) and meets it under x⁶, so it
belongs to the range. The rules are the same; solution 1 goes first at N = 10 to 13, and the method does not decide
solution 2 if solution 1's mode is not stable there.

### The passes' amplitude

A pass is the difference between a run with ε times a basis function added and the control, divided by ε.

- **At ε = 10⁻⁶ it is not linear.** The largest image of step 2's passes (solution 1) differs from its 10⁻¹⁰ pass by
  0.3% (2.9×10⁻³), and solution 2's by 0.4% (4.2×10⁻³). The quadratic part is the same on every grid, so M* keeps it.
- **At ε = 10⁻¹¹ for all functions the matrices are wrong.** The samples are float64, so a difference carries rounding
  of about 5×10⁻¹⁶/ε. Every column agrees with the rule's passes below to 6×10⁻⁶ or better, yet at N = 10 on 8192 cells
  with the flat weight the largest eigenvalue is +11.5 where the other passes give −9.7. The matrix's eigenvalues depend
  on errors far below what a test of one image sees.

**Rule, fixed before the second range.** Each basis function k has its own amplitude, ε_k = 3×10⁻⁸ / s_k, the same on
the three grids. s_k is the largest |image| over x ≤ 1 on 4096 cells: for solution 1 of its pass at 10⁻¹¹, and for
solution 2, whose passes were not run, of its pass at 10⁻⁶ (s₁₀ (k/10)⁴ for k = 11 to 13). The test: the passes of the
largest and the smallest image differ from passes at 10 ε_k by at most 10⁻⁵ (`near_start.py check --part=linear`; they
differ by 1×10⁻⁷ and 2×10⁻⁶). With `--mutate=amp` it exits 1: the 10⁻⁶ pass of the largest image differs by 2.9×10⁻³,
and a pass at 10⁻¹³ of the smallest by 1.1×10⁻⁴. The 10⁻¹¹ passes do not fail it (9×10⁻⁷ on the smallest image), so
**the test bounds the images and does not certify the matrix.**

At these amplitudes N = 7 to 10 gives solution 1 what it gave at 10⁻⁶: its mode, −9.35 (flat) and −9.28 (x⁶) on 8192
cells, and F = 4.78 (was 4.81), F_c = 20. M* is not formed there: with x⁶ at N = 10 the median ratio is 2.99.

### Solution 1 at N = 10 to 13: the mode is lost

No eigenvalue of solution 1 is stable over N = 10 to 13, on either grid or weight. The one nearest −9.28:

| cells, weight | N = 10 | 11 | 12 | 13 |
|---|---|---|---|---|
| 4096, flat | −10.72 | −10.48 ∓ 5.03i | −8.27 | −10.25 |
| 4096, x⁶ | −9.36 | −6.54 ∓ 1.24i | −9.71 | −8.75 |
| 8192, flat | −9.72 | −6.38 ∓ 1.74i | −10.84 | −9.41 |
| 8192, x⁶ | −9.29 | −7.69 | −9.71 | −7.78 ∓ 2.12i |

False values reach 42, above the size from which the planted modes are found, and the x⁶ median ratios are 1.9 to 3.2,
so there is no M*. The passes at 10⁻⁶, which reach N = 12 on 4096 cells, give nearly the same values there (flat:
−10.77,
−10.41 ∓ 4.78i, −8.40), so the loss is not the amplitude's.

By the rule set before this range, **the method does not decide solution 2.** No pass of solution 2 was made for it, and
no run with a mode added, since no mode was found.

## 9. Each growing mode added alone

**Each of solution 2's three growing modes, added alone to its data at D = 12, comes back half a period later as
−e^(λΔ/2) times itself, within 0.6%** (*numerical evidence*, Δ = 2.902559, 4096 and 8192 cells). The shapes and λ come
from the shooting solver in Reiterer and Trubowitz's gauge (solver/rt/shoot), not from the pass matrix. This does not
show that there are no other growing modes.

**The conversion is pointwise.** p and m are r ∂φ / ∂r along the two null directions, which no choice of time or frame
changes. In that gauge's null frame D^± = ±∂_t + μ(1 ± ξ)∂_ξ they are p = ω₄⁺ / (√2 (μ/ξ − ω₂⁺)) and
m = ω₄⁻ / (√2 (μ/ξ − ω₂⁻)). A polar slice is the curve along grad r, and x = r / r(ξ = 1) on it. The one unknown, the
slice's time at the center, is fitted to the data: p and m then agree with the data to 1×10⁻¹¹ (D = 12 and 20.043653).
With `--mutate=frame` (D r / r taken as μ/ξ) they differ by 0.39 and the script exits 1. A mode adds e^(rate·t) f to the
state, and the shape is the change of p and m at fixed x. The choice of slice and of the unit of length moves the shape
along the two symmetry directions only, which the angle leaves out (`solver/matter/rt_shape.py`).

**The pass.** One half period from the data plus ε times the shape, less the control's, with ε = 3×10⁻⁸ / |F|. F is the
image's part along the shape and the angle is between the two, both on x ≤ 1 with the two symmetry directions taken
out. Ten times the amplitude changes an image by at most 1.1×10⁻⁶. The pilot is solution 1's one mode at D = 20.043653.
Accept bars, fixed before the runs: 5° and 2% for the pilot, 5° and 5% for solution 2.

| solution | λ | −e^(λΔ/2) | F, 4096 / 8192 | angle, 4096 / 8192 |
|---|---|---|---|---|
| 1 | 2.1108 | −9.282 | −9.281 / −9.282 | 0.018° / 0.019° |
| 2 | 1.3643 | −7.243 | −7.204 / −7.226 | 0.35° / 0.38° |
| 2 | 2.0489 | −19.561 | −19.516 / −19.545 | 0.07° / 0.06° |
| 2 | 2.8109 | −59.110 | −59.082 / −59.100 | 0.02° / 0.01° |

Parts of each image in solution 2's three shapes, fitted together, and what is left, over the image's size:

| mode added | cells | along 1.3643 | along 2.0489 | along 2.8109 | left |
|---|---|---|---|---|---|
| 1.3643 | 4096 | 0.993 | 0.0020 | 0.0055 | 0.0059 |
| 1.3643 | 8192 | 0.985 | 0.0046 | 0.0106 | 0.0058 |
| 2.0489 | 4096 | 0.0011 | 1.001 | 0.0024 | 0.0011 |
| 2.0489 | 8192 | 0.0012 | 1.001 | 0.0005 | 0.0010 |
| 2.8109 | 4096 | 0.0014 | 0.0004 | 0.999 | 0.0002 |
| 2.8109 | 8192 | 0.0007 | 0.0003 | 1.000 | 0.0002 |

The rest of the smallest mode's image, 0.6%, sits mostly at x < 0.5 and does not fall with the grid. Its source is not
found. It is not the shape's truncation: the shapes from 32 and 48 points in t agree to 4×10⁻⁸.

**Controls, both fail the angle test.** The mode of 2.0489 continued at the rate 2.3: 69°. The same mode with Π̃'s sign
changed: 61°.

Commands, from solver/matter. The states and solution 2's vectors are in the raw-data repository, folder
I1328-modes-dh170 (`s2/s2_d12_M48.rts`, `bey/r_d12e1_M48.bin` to `e3`). The passes, shapes, solution 1's vector and the
scripts that run them are in `I1331-step3b-win2` of choptuik-large-d-raw2.

```
python3 rt_shape.py s2_d12_M48.rts initpw_4096.npz r_d12e1_M48.bin --out=shape_m1.npz
python3 near_start.py evolve --init=initpw_N.npz --replay=ctrlpw_N.npz --ray-k=30 --x0=1.15 --kend=8 --bump=EPS --shape=shape_m1.npz --out=m1_N.npz
python3 rt_shape.py table DIR1 CTRL1 DIR2 --out=data/near_start_modes.csv
python3 rt_shape.py check data/near_start_modes.csv
```

`check` holds the CSV to the bars; `--mutate=control`, `expected` and `linear` each exit 1.

## 10. One parameter tuned at D = 12: solution 1 reached; solution 2's side not decided

**Data near solution 1, tuned in one parameter, echo with its period and sit on a threshold. Which solution data near
solution 2 end on is not decided.** At step 0.3, the step of every other run here, their change of label is where the
moving end stops a run. At steps 0.15 and 0.1 the runs next to p* hold solution 2's first echo and then echo with
solution 1's period, but at step 0.1 two runs farther off are black holes from next to the end, which fails a condition
fixed before them. Numerical evidence. Code: `solver/matter/near_tuned.py`; numbers: `solver/matter/data/near_tuned.csv`
and `I1331-tuned-win2` of choptuik-large-d-raw2.

**Data.** The slice of a stored state (section 9) with S (E g + p h) added to Π̃. S is the largest of |X|, |Π̃| on r ≤ 1
(0.612 for solution 1, 1.259 for solution 2), E is fixed (1e-3, and 1e-5 in the second test) and p is the only tuned
parameter. The bumps, fixed before any run: g = e^(−((r−0.4)/0.15)²) + e^(−((r+0.4)/0.15)²), h = e^(−(r/0.3)²). The
task's second pair was not run.

**A grid that follows the echo.** r = L sinh(x/L) with x = i h. L and h are halved each time the field's scale halves,
and the fields go onto the new grid by 8-point interpolation in double-double. The arrays end on a surface that starts
at r = 1.15 and moves inward at 1.02 times the run's own light speed. With the outer region kept instead, solution 1
with nothing added reaches 2m/r = 0.5 at t = 0.496, at h = 1/256 and 1/1024: the tapered data beyond the solution's
cone collapse (a run with no moving end, not tested against the errors found at the moving end below). The moving end
needs no T*.

Π̃(0) has one zero in each half echo, so three zeros in a row span one echo and give one period,
2 ln((z2 − z1)/(z3 − z2)).

| solution 1, nothing added | periods from three zeros | distance to solution 1 at the zeros |
|---|---|---|
| regridded, h = 1/512 | 2.38908, 2.38884 | at most 0.001 |
| regridded, h = 1/1024 | 2.38916, 2.38910 | under 0.0005 |
| fixed grid, h = 1/1024 | 2.39053, 2.40218 | up to 0.030 |
| 2-point interpolation (`--mutate=two`) | 10.287, −4.722 | up to 0.42 |
| new radii wrong by 1% (`--mutate=stretch`) | black hole after two zeros | up to 0.099 |

**The test for a black hole**, in its last form:

- Only cells up to the end can end a run. Eight cells of margin lie beyond it.
- Black hole: 2m/r^(D−3) reaches 0.5 at a cell at least 32 cells inside the end.
- Dispersed: M, the largest of √(X² + Π̃²) near the center, falls under 1/10 of its peak, or the end reaches the
  center first.
- Undecided: the first cells to reach 0.5 are closer to the end than 32, or the arrays halt at a non-finite value. A
  bisection stops at such a run.

It was corrected three times:

- The first form asked for the horizon inside half the end's radius, and called solution 2's black holes, which form
  farther out, dispersed.
- The second let a margin cell stop a run: in solution 2's bisection 131 of 134 runs were stopped that way, and both
  sides of its "threshold" were the same run.
- The third let the last cells before the end decide, which follow the margin.

No period is taken from the runs stopped by the margin; they are in the raw folder. Solution 1's bisection was run again
under the last form: the same 134 values of p, no label changed.

**Why 0.5, and why 32 cells.**

- With nothing added, over one echo, the largest 2m/r up to the end is 0.0545 for solution 1 and 0.0777 for solution 2.
- Six black holes were continued to 0.8. Solution 1's three reach it and never fall back under 0.5 (lowest 0.516).
  Solution 2's three rise from 0.5 to 0.59–0.63, never under 0.520, and then halt on a non-finite value. Their 0.5 is
  first reached 84, 95 and 108 cells inside the end.
- In one of them, the step before the halt, margin cells 5 to 8 past the end hold 2m/r = 1 and fields of 10³⁰ to 10⁶⁷.
- With the margin's fields multiplied by 1.01 after every step (solution 2, nothing added), X and Π̃ inside change as
  below, over the field's size. The change stays at the end and does not spread with time.

| cells from the end (t = 0.19) | 1–8 | 9–16 | 17–32 | beyond 32 |
|---|---|---|---|---|
| change | 0.35 | 1.6e-3 | 3.7e-6 | at most 8e-12 |

Halving h changes the inside by 1.0e-4 there.

**The control: solution 1, p bisected between a black hole and dispersal** (pair a, E = 1e-3; the two sides of each
last bracket share 13 zeros):

| h | p* | five full echoes | one echo per factor in \|p − p*\| | p off by ±1e-3 |
|---|---|---|---|---|
| 1/512 | −0.0090614375826 | 2.38901 to 2.39068 | 170 | no two echoes near 2.389 |
| 1/1024 | −0.0090249210068 | 2.38913 to 2.39079 | 173 | no two echoes near 2.389 |

- A full echo here is the five-zero value, ln((z3 − z1)/(z5 − z3)). Solution 1's period is 2.389189.
- The factor is e^(2.389189/b), b the slope of the leaving time −ln(T* − t) against ln(1/\|p − p*\|). Its critical
  exponent 0.4614056 gives 177.
- The fields at the zeros are within 0.006 of solution 1 up to the last zero before leaving.
- At 1/1024 one run of the last round reached the scale floor s = 1e-9 with neither outcome, at a bracket 4.5e-15 wide,
  and the bisection stopped there.

**Solution 2's side, with E = 1e-3: the bisection did not start: p = 0 undecided.** At h = 1/512 with pair a,
p = −0.008 is a black hole (2m/r = 0.5 at t = 0.602613, 84 cells inside the end) and p = 0 is undecided: the arrays
halt at t = 0.637983, at 0.877 of the end's radius, with 2m/r at most 0.077 deep inside. No other ends were tried, so
there is no p*. The zeros of Π̃(0) and the fields just after them show how far
the runs stayed on a solution (distance to solution 1 / to solution 2, at h = 1/512):

| run | zero 1 | zero 2 | zero 3 | zero 4 | periods from three zeros |
|---|---|---|---|---|---|
| solution 2, nothing added | 0.030/0.000 | 0.030/0.003 | 0.125/0.152 | | 2.9187 (2.9067 at 1/1024) |
| p = 0 | 0.028/0.001 | 0.127/0.101 | 0.112/0.146 | 0.523/0.605 | 2.3875, 2.3210 |
| p = −0.008 | 0.028/0.002 | 0.099/0.074 | 0.196/0.232 | | 2.4902 |

- The measurement works on solution 2 itself: with nothing added the first period is near 2.902559.
- With E = 1e-3 the runs are on solution 2 at the first zero and have left it by the second. No half echo of it is
  clean.
- They are not shown to be on solution 1 either: after zero 1 the fields of p = 0 are 0.11 to 0.52 from solution 1.
  Its 2.3875 is not an echo of solution 1.
- Likely reason (an inference, not tested): solution 2's modes of 1.3643, 2.0489 and 2.8109 (section 9) grow by about
  52, 380 and 3500 per echo, and one parameter cancels at most one. E = 1e-3 is then of order 1 within an echo.
- The grid's own error is a push too (an inference). The run with nothing added goes from 0.003 at zero 2 to 0.152 at
  zero 3, about 50 per half echo, and the fastest mode grows by 59. At h = 1/512 that is like a push of a few 1e-5, so
  a smaller E means nothing on that grid.

**A second test, E = 1e-5 at h = 1/1024: stopped before a bisection.** The same data, end, labels and stops. Written
before the runs (`forecast.md` in the raw folder): ends p = ±0.008, an undecided end doubled once; a pass is a first
period within 2% of 2.902559 and, after leaving solution 2, two periods within 1% of 2.389189 with the distance to
solution 1 under 0.02; E = 0 as its control.

| p | outcome | when | zeros |
|---|---|---|---|
| −0.008 | black hole | t = 0.562466 | 2 |
| +0.008 | undecided: the arrays halt | t = 0.650879, at 1.006 of the end (the margin) | 4 |
| +0.016 | undecided: the arrays halt | t = 0.660918, at 0.987 of the end | 4 |

The forecast is untested, and E = 0 was not run. These ends are far from tuned (|p| is 800 E or more), so they say
nothing about solution 2's echo. With E = 1e-3 and with E = 1e-5, the side of solution 2's data that does not collapse
halts at the end before it can disperse. Going on needs the end treated differently.

**The label changed, written before the runs below.** A bisection needs one answer per run: does a black hole form deep
inside? A run whose arrays halt at the end first, with little deep inside, answers no. The two sides had not raced
there: the black hole at p = −0.008 came at t = 0.562, the halts at 0.651 and 0.661.

- **No deep collapse:** dispersed, or halted at the end with under 0.5 at every cell 32 or more inside. A halt is a
  non-finite value or a trapped surface in the arrays; it is at the end when its first cell, found by taking the last
  16 steps again one at a time, is within 32 cells of the end or beyond.
- **Undecided**, which still stops a bisection: everything else that is neither a black hole nor no deep collapse.
- **What could go wrong:** at the boundary the black hole's time could climb to the halt time. That is a race, not a
  threshold, and it keeps a finite size. The check calls a threshold only if on both sides the smallest scale of the ten
  runs closest to p* is under a tenth of that of the runs 1e4 times farther from it. The scale is the one seen 32 or
  more cells inside the end: in a halted run the largest field sits in the last cell.
- **Planted race:** solution 1's bisection with the end started nearer, so that the end arrives before the black hole.
  The check must call it a race.

**A shallow crossing no longer ends a run.** This rule was fixed after the planted race showed four undecided runs under
the label above, and before any run of solution 2 was read under it. It was chosen knowing that the two halted ends of
the second test had reached 0.48 and 0.50 next to the end.

- **What showed it.** With the end started at r = 1.075, the first round of the planted race had four runs that reached
  0.50 to 0.51 next to the end, under 0.5 deep, alternating along p with halted runs. Taken further, all four halt at
  the end within 3×10⁻⁷ in t. 2m/r there climbs just before a halt, and a look every 16 steps sometimes catches it.
- **The rule.** A crossing seen only closer to the end than 32 cells ends nothing. A deep cell at 0.5 later makes the
  run a black hole. A halt at the end or a dispersal with under 0.5 at every cell 32 or more inside is no deep
  collapse. Anything else after a shallow crossing is undecided.
- **Controls.** The four runs read undecided with the change switched off (`--mutate=shallow`) and no deep collapse with
  it. At p = −0.2 with the end from r = 1.05, a run crosses 29 cells inside the end and then deep: black hole with the
  change, undecided without.
- **The control on solution 1 is unchanged by it.** Its 134 runs labelled again from their records, at both grids, give
  the same labels (`near_tuned.py relabel`; with a black hole taken at 0.6, 45 and 69 differ and it exits 1). A blow-up
  in a run's last 16 steps can also throw the end, leaving no cell inside it: the cells are then read with the end from
  before. No stored control run had that.

**What a threshold needs.** Only the runs farther than 1e-13 from p*, of the bracket and the scan, decide: exactly one
change of label along p among them, and a smallest scale that falls toward p* on both sides, judged on those runs.
Changes closer than 1e-13 are listed with their distances and do not decide.

This rule is final. It was fixed at 03:21 UTC on 27 December 2026 (03:16 on the clock of the machine that ran these),
while the scan of solution 2 ran and before any of its results was used; it will not change after they are read. It
replaces a rule fixed at 03:14, under which any second change left a threshold unsettled: that called a known threshold,
solution 1 at K = 1024, undecided, because one run 1.1e-15 from p* reached the scale limit. Labels closer to p* than
rounding say nothing. The shallow rule was fixed at 02:56. The runs of solution 2 above were made before both.

| Bisection | Changes farther than 1e-13 | Changes closer, at | Scale falls, black hole / other | Called |
| :-- | --: | :-- | --: | :-- |
| Solution 1, K = 512 | 1 | 0 | 243 / 53 | threshold |
| Solution 1, K = 1024 | 1 | 1.1e-15 (two) | 75 / 62 | threshold |
| Planted race, K = 512, end from r = 1.075 | 15 | 0, 4.8e-14 | 1 / 1 | not a threshold |

In the planted race the halt and the black hole come at the same instant, t = 0.742181, so which is first is decided
step by step.

**Solution 2 at E = 1e-5 under the final rules.** A scan of 17 values of p in [−0.008, 0.008] at h = 1/1024 has one
change of label, between 0 and 0.001. Bisecting it met runs that never end: the clock at the centre stops while a
horizon forms in the margin, since every cell sets the step. A run whose t gains under 1e-9 in 500 looks is now stopped,
as undecided; no label rule changed, and no stored run would have been stopped.

**Is that change of label a threshold?** Written at 03:47 UTC on 27 December 2026, before the table below was made.
The reading under test: the horizon of the runs near p* sits at the end, and the bisection follows where it crosses the
line 32 cells inside, which is a continuous change. The reading holds if, going up in p, deep 2m/r falls through 0.5
without a jump and the horizon's radius over the end's radius rises towards 1, with s not falling near p = 1.861e-4. It
is wrong if s falls there or if deep 2m/r jumps.

**What the table showed, and a smaller domain.** The reading above failed on the place. Going up in p, deep 2m/r does
cross 0.5 without a jump and s levels off at 4.1e-4, but the deep bump there is at 0.063 of the end's radius. What sits
at the end is a second horizon, in the margin, which stops the clock while the bump still collapses. From p = -0.008 to
p* the scale had fallen 28-fold. So this may be a threshold cut off early. The outer horizon comes from data beyond the
cone, which the inside cannot feel, so a smaller domain should remove it. No rule and no step of the engine changes.

A correction, written at 04:35 UTC: the table did not show one change of label. Within 8e-10 of
p = 0.000186112532 the label changes five times, black hole and no deep collapse in turn, with deep 2m/r 0.4992 to
0.5003 and s 4.10e-4 to 4.11e-4 across them (`near_tuned.py analyze`, which had not been run on these runs since their
bisection was stopped). So the committed rule reads "not a threshold" on them. Deep 2m/r still has no jump.

Written at 03:52 UTC on 27 December 2026, before any run with a new start of the end. The end's start x0 is chosen
by the outer region alone: the largest of 1.10, 1.05, 1.02, 1.00 and 0.95 for which, at both runs next to p*
(p = 0.000186112518 and 0.000186112525, E = 1e-5, h = 1/1024), no cell up to the end or in the margin passes
2m/r = 0.5 before a cell 32 or more inside does, or before M falls under 1/10 of its largest. If the end reaches the
centre before either, x0 is too small and the work stops there. One x0 serves all runs. Two controls come first:

- at one p, the runs from 1.15 and from the new x0 agree in X and Pt, 32 cells or more inside the smaller end, at two
  times before t = 0.60, to 1e-8 of the field's size;
- solution 1 (pair a, E = 1e-3, h = 1/512), bisected from 1e-6 on either side of p* = -0.0090614375826, gives the same
  p* to 1e-10, five-zero echoes within 1 % of 2.389189, and a threshold.

**The moving end makes an error.** None of the five starts passed: each run halts when its end has come to r = 0.014 to
0.015, sooner for a nearer start. Against the run from 1.15 at the same radii, X and Pt of the run from 1.00 differ by
order 1 next to its end, 2m/r in its margin is 0.53 where the other has 0.06, and the halt moves with the grid (t =
0.5857 at h = 1/512, 0.5947 at 1/1024). The exact equations allow no difference inside an end that moves faster than
light, so this is numerical, and the outer horizon and stopped clock of the runs from 1.15 are in doubt with it.

**The bar for a mended end.** Written at 04:02 UTC on 27 December 2026, before the first run of a mended end.
Changed one at a time, in this order, at p = 0.000186112518, keeping the first that passes: A, the end's speed 1.10 then
1.25 times light; B, a margin of 32 cells instead of 8; C, the margin's fields extrapolated from the last cells after
every step instead of evolved. Against the run from 1.15, mended runs from r = 1.00 must show, at t = 0.55, 0.59,
0.597, 0.602 and 0.606:

1. X and Pt within 10 times the floor, at every cell 32 or more inside the new end. The floor is what one domain
   reproduces: the run from 1.15 with 16 and with 8 steps between looks. Its largest difference sits at the centre or a
   quarter of the way out, never within 64 cells of the end, so the floor over cells 64 or more inside is the same.
2. 2m/r within 1 % of the run from 1.15 in the last 32 cells and the margin.
3. A halt or label time at h = 1/512 within 0.0009 of that at 1/1024 (today 0.0090 apart).

| t | 0.55 | 0.59 | 0.597 | 0.602 | 0.606 |
| :-- | --: | --: | --: | --: | --: |
| floor | 0 | 1.5e-6 | 3.0e-6 | 8.5e-6 | 3.6e-5 |

At t = 0.55 the two floor runs had regridded at the same steps and agree exactly, so the floor of t = 0.59 serves there.
The old end from r = 1.00 is the control that must fail bar 2: its margin is off by 22 % at t = 0.59. A mended end that
passes then has to give solution 1 the same p* at h = 1/512 to 3.7e-6, a tenth of its change from h = 1/512 to 1/1024,
with five-zero echoes within 1 % of 2.389189 and a threshold.

**None of the three mends passes** (graded at 04:17 UTC). `near_tuned.py mend` passes the floor run itself,
misses all five times when its cells are shifted by one (`--mutate=shift`, exit 1), and fails the old end as required.

| From r = 1.00, against 1.15 | X, Pt at t = 0.55, 0.59, 0.597, 0.602 | 2m/r near the end, worst | Halt, h = 1/1024 and 1/512 |
| :-- | :-- | --: | :-- |
| old end (the control) | 4.2e-5, 7.6e-2, then halted | 2.3e-1 | 0.5947, 0.5857 |
| A, speed 1.10 | 1.6e-5, 3.4e-4, then the end at the centre | 6.8e-4 | 0.5920, 0.5906 |
| A, speed 1.25 | 2.7e-5, then the end at the centre | 2.4e-4 | 0.5555, 0.5545 |
| B, margin 32 | 7.9e-6, 1.6e-4, 8.6e-4, 9.3e-3 | 2.3e-1 | 0.6045, 0.5886 |
| C, margin filled | 1.0e-5, 2.1e-4, 1.1e-3, 4.7e-3 | 7.8e-3 | 0.6056 (clock stopped), not finished |
| the floor, 10 times | 1.5e-5, 1.5e-5, 3.0e-5, 8.5e-5 | | |

**The floor was still too small: bar 1 cannot be met.** The floor holds the time step fixed. On the one domain from
1.15, a step of 0.25 or 0.15 of the fastest cell's crossing time instead of 0.3 (`--cfl`) moves X and Pt as far as the
mends do:

| Against 1.15 at step 0.3: X, Pt 32 cells inside the end | t = 0.55 | 0.59 | 0.597 | 0.602 | 0.606 |
| :-- | --: | --: | --: | --: | --: |
| step 0.25 | 2.1e-5 | 4.6e-4 | 2.7e-3 | 1.1e-2 | 4.5e-2 |
| step 0.15 | 1.0e-5 | 9.9e-4 | 7.9e-3 | 1.6e-2 | 1.3e-1 |
| bar 1 | 1.5e-5 | 1.5e-5 | 3.0e-5 | 8.5e-5 | 3.6e-4 |

Every mend changes the step, so bar 1 does not tell whether B or C keeps the end's error. The time a run ends does not
depend on the step so much: 0.6079 to 0.6082 at the three steps, within bar 3's 0.0009. So B's miss of bar 3 stands, and
so does A's end reaching the centre. 2m/r next to the end moves with the step too, by 3.9 % at t = 0.602 and 29 % at
0.606, more than bar 2's 1 %.

**Whether solution 2's change of label at p = 1.861e-4 is a threshold is therefore not decided.** The run from 1.15 does
not reproduce its own inside from one step to another: at t = 0.602, before it ends at 0.608, the steps 0.3 and 0.25
differ by 1.1e-2 at the centre. Solution 1's control was not tested against this.

**Does the change of label depend on the step?** Rules set at 04:32 UTC on 27 December 2026, before the runs.
The end is not mended further, and the labels are unchanged.

1. First solution 1's bisection at step 0.15 (h = 1/512, from 1.15). It must give a threshold, s falling tenfold on both
   sides, with p* within 1e-5 of -0.0090614. If not, solution 2's table says nothing.
2. Solution 2, E = 1e-5, h = 1/1024, step 0.15: the p of the step 0.3 runs around 0.00018611, at least 8 on each side,
   and down to |p - p*| of 1e-8.
3. It does not depend on the step if all three hold: exactly one change of label, within 1e-5 of the old p*; the
   smallest s within 20 % of 4.10e-4 on both sides; the deep 2m/r passing 0.5 with no two neighbours more than 0.1
   apart.
4. If any fails, the result is "not decided".

A change of rule 3 was ordered at 04:34 UTC, knowing the step 0.3 table above: the label rule gives the same verdict at
both steps, every change within 1e-5 of p = 0.00018611, and s and 2m/r as before, the number of changes free. The reason
is that labels which alternate while 2m/r stays between 0.4992 and 0.5003 are runs on the line of the label. It was to
hold only if no step 0.15 run of solution 2 had ended. One had, at p = 0.000186112518 in the step test above (a black
hole, deep 2m/r 0.5001). So the rules of 04:32 stand, and what the changed rule would say is given beside them.

**The result: the two steps disagree, so it is not decided.** Solution 1's control at step 0.15 is a threshold with one
change of label, at p* = -0.0090689344, 7.5e-6 from step 0.3. s falls 69- and 44-fold towards it, and the five full
echoes are within 0.07 % of 2.389189.

| Solution 2, E = 1e-5, h = 1/1024 | step 0.3 | step 0.15 |
| :-- | :-- | :-- |
| change of label at p | 0.000186112532 | 0.000187492966 |
| changes of label | 5, within 8e-10 | 1, among 182 runs |
| smallest s of the two runs next to p*: black hole, other | 4.10e-4, 4.11e-4 | 2.4e-7, 2.1e-6 |
| largest deep 2m/r of the two | 0.500, 0.4996 | 0.504, 0.077 |
| what the other side does | halted at the end | disperses |
| the committed rule | not a threshold | threshold: s falls 104- and 81-fold |

Of the rules set at 04:32, one change within 1e-5 of the old p* passes; s within 20 % of 4.10e-4 and 2m/r without a jump
fail. The changed rule of 04:34, which does not rule, fails too: the two verdicts differ. So the sentence "in runs whose
domain ends at 1.15 there is no threshold at this change of label" is true at step 0.3 only, and is not the result.

At step 0.15 the 103 p of the step 0.3 runs change label once. 13 runs were then added on the dispersing side, which the
move of p* had left with two runs near p*, and the bisection was carried to 2e-13. The runs at p = 0.00018611 to
0.00018692 that are no deep collapse at step 0.3, halted at the end with the bump at 2m/r = 0.50 to 0.42, are black
holes at step 0.15: their bump goes on to 0.5. So the change of label at step 0.3 was where the error at the end stopped
a run before its collapse finished.

**At step 0.15 the data near solution 2 reach solution 1.** The two runs next to p* share ten zeros. The distances are
those of the black hole run:

| zero | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| :-- | --: | --: | --: | --: | --: | --: | --: | --: |
| period from it | 2.895 | 2.842 | 2.207 | 2.302 | 2.425 | 2.379 | 2.391 | 2.389 |
| distance to solution 1 | 0.030 | 0.031 | 0.033 | 0.110 | 0.010 | 0.001 | 0.000 | 0.000 |
| distance to solution 2 | 0.000 | 0.001 | 0.006 | 0.092 | 0.091 | 0.095 | 0.092 | 0.093 |

The first echo is within 0.25 % of solution 2's period, and two later ones, from zeros 6 and 8, are within 0.41 % of
solution 1's at a distance of at most 0.0012 from it. So the pass conditions of this test, in the words that set them,
are met at step 0.15, and `check --part=step` grades that. The older bar, used at step 0.3, first asks for the distance
to solution 2 to pass 0.1. Runs on solution 1 are only 0.089 to 0.093 from solution 2 from their third zero on, as its
own control shows, so a run that reaches solution 1 need not meet that mark. The bar is left as it was written.

The fields next to the end move by 1e-2 to 1e-1 with the time step from t = 0.602 on. Only two steps and one grid were
tried on solution 2, p* moves by 1.4e-6 between them, and a third step, which would tell whether 0.15 is converged, was
not run. So whether solution 2 can be reached in a collapse stays open.

**Two more runs, to settle it.** Conditions fixed at 05:56 UTC on 27 December 2026, before the first of them. Solution
2, E = 1e-5, pair a. A: step 0.1, h = 1/1024, bisected from 1e-5 on either side of p = 0.000187492966 down to |p - p*|
of 1e-11, and 8 more runs on each side at |p - p*| from 1e-6 to 1e-5. B, only if A passes: h = 1/2048 at step 0.15, a
coarse scan for the change of label, then the same bisection and the same 16 runs. Each batch must show:

1. exactly one change of label among all its runs that end;
2. A only: p* within 1.4e-6 of 0.000187492966, so that the third step moves it less than the second did (for B the move
   is reported);
3. the smallest s on each side below 4.1e-5, ten times under its level at step 0.3;
4. on each of the two runs next to p*: a first echo within 1 % of 2.902559 with the distance to solution 2 at most 0.01,
   and later at least two periods within 1 % of 2.389189, taken from zeros at distance at most 0.01 to solution 1.

Condition 4 replaces the older bar, which first asked for a distance to solution 2 over 0.1: solution 1 itself sits
nearer than that. If A and B pass all of it, the result is: numerical evidence, two grids and two steps, one parameter
tuned near solution 2 leads to solution 1, and the change of label is a threshold. If A fails, it is not decided, step
0.15 is not converged, and B is not run. If only B fails, the failed condition is the result, with no further tries.

**A does not pass, so it is not decided, and B was not run.** By the conditions above, step 0.15 is not converged. What
fails is condition 1: five changes of label among 84 runs. One is at p* = 0.000187404858 +- 3.4e-12, as at step 0.15.
The other four come from two runs, 5.1e-6 and 8.4e-6 above p*, among runs that halt at the end: they are black holes
because 2m/r reaches 1.00000 at 0.94 and 0.92 of the end's radius. Conditions 2 to 4 pass.

| Solution 2, E = 1e-5 | step 0.3 | step 0.15 | step 0.1 | h = 1/2048, step 0.15 |
| :-- | :-- | :-- | :-- | :-- |
| change of label at p | 0.000186112532 | 0.000187492966 | 0.000187404858 | not run |
| changes of label | 5, within 8e-10 | 1 of 182 runs | 5 of 84 runs | not run |
| smallest s: black hole, other side | 4.10e-4, 4.11e-4 | 2.4e-7, 2.1e-6 | 1.3e-6, 1.0e-5 | not run |
| periods after solution 2's two near 2.89 and 2.84 | 2.235, no more | 2.379, 2.391, 2.389 | 2.379, 2.391 | not run |

p* moves by 8.8e-8 from step 0.15 to 0.1, after 1.4e-6 from 0.3 to 0.15. The grid moves it more: a run timed at h =
1/2048 and step 0.15, at p* - 1e-5, disperses where h = 1/1024 gives a black hole. That is one run, in no batch.

Commands, from `solver/matter`, with RAW the folder `I1331-tuned-win2` of choptuik-large-d-raw2 (the states are named in
its README):

```
python3 near_tuned.py data --state=STATE.npz --like=S.npz --K=512 --out=base.npz
python3 near_tuned.py bisect --data=base.npz --lo=-0.02 --hi=0 --dir=RAW/bis/s1_K512_a
python3 near_tuned.py run --data=base.npz --E=1e-5 --p=0.00018611251768261333 --zeros=40 --at=0.55,0.59,0.597,0.602,0.606,2.0 --out=RAW/mend/ref.npz
python3 near_tuned.py mend --ref=RAW/mend/ref.npz --floor=RAW/mend/floor.npz RAW/mend/old.npz RAW/mend/B.npz RAW/mend/C.npz
python3 near_tuned.py bisect --data=base.npz --lo=-0.02 --hi=0 --cfl=0.15 --dir=RAW/bis/s1_K512_a_cfl0.15
python3 near_tuned.py scan --data=base.npz --like=RAW/bis/s2_K1024_a_E1e-5 --E=1e-5 --cfl=0.15 --dir=RAW/bis/s2_K1024_a_E1e-5_cfl0.15
python3 near_tuned.py table RAW --out=data/near_tuned.csv
python3 near_tuned.py check
python3 near_tuned.py check --part=control
python3 near_tuned.py check --part=step
```

`check` grades every bar and exits 1: solution 2's are missed. `--part=control` leaves out solution 2's tuned runs and
passes; `--mutate=two`, `stretch`, `off`, `label`, `target`, `race`, `shallow`, `second` and `rounding` each make it
exit 1. `--part=step` is the test at step 0.15 alone: it misses the bars on s and on 2m/r, and `--mutate=step` misses
all seven. The mended ends are the `run` line with `--x0=1.00` and one of `--speed=1.10`, `--margin=32` or `--fill`, the
floor with `--chunk=8`, and the other steps with `--cfl=0.25`. The last two runs' conditions are graded by
`near_tuned.py ab --a=DIR [--b=DIR]`, or `check --part=ab`, which exits 1 on A's condition 1 and the absent B;
`--mutate=ab` misses all four of A's. The script that made them is `ab.sh` in the raw folder.
