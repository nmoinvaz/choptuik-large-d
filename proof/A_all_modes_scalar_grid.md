# A_all_modes_scalar_grid: scalar-type modes of solution 1 on a grid in x, D = 4 to 10 (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/inner_conv/mode_scalar_grid.py`, table
`solver/inner_conv/data/mode_scalar_grid.csv`. Equations: [SCALAR_MODES_EQS.md](../notes/SCALAR_MODES_EQS.md). The
series route, D ≥ 70: [A_all_modes_scalar.md](A_all_modes_scalar.md). The checks, their controls and the l = 2 rates
at D = 8 and 6 were rerun on a second machine. No independent review.

**Verdict.** The grid solver works at D = 10, 8, 6 and 5 and fails at D = 4, 30.07 and 67.74; no rate was computed
between 10 and 30, so D = 10 to 54 is not covered. **No mode grows where a rate converged** (*numerical evidence*): l =
2 at D = 10, 8, 6, 5 (grid) and 67.74, 60.0056, 55 (series, new runs of mode_scalar.py). Rightmost l = 2 rates, Re λ: D
= 10 −0.4423 ± 1.1034i; D = 8 −0.4571 ± 1.4216i; D = 6 two real, −0.4125 and −0.5121; D = 5 −0.3698 ± 1.1406i; D = 67.74
−0.0870 (A) and −0.0544 (B, real); D = 55 −0.1215 and −0.0681. Of the eigenvalues that shift-invert returns (20 at each
of three shifts) at D = 10, 8, 6, 5, none with Re > −1.8 fails to be reproduced by two other grids. **D = 4 is not
reproduced.** The l = 1 test passes (6×10⁻⁴), but for l = 2 no eigenvalue is stable under two grids, and there are
eigenvalues with Re up to +0.6 (+0.45 at (30, 44), +0.19 at (24, 52)) that move by 0.06 to 0.7 between grids. They are
read as spectral pollution, so this neither confirms nor contradicts κΔ = −0.07, ωΔ/2π = 0.3 (section 4). **l = 3:**
section
3. **Not done:** D between 10 and 55 by this program, D = 70 and 100 on the grid, D = 4, l ≥ 4. Since then
[L2_LINE.md](../notes/L2_LINE.md) has followed an l = 2 pair of this solution through D 10 to 54 with other programs: it
decays above D = 3.973 (F1361), and so does a second pair that is the slowest one at D 19 to 60 (F1362).

![Rates of the slowest disturbances of solution 1 by dimension and number of lobes](../solver/inner_conv/data/disturbances.svg)

The graph (`python3 solver/inner_conv/plot_disturbances.py`) sets these rates beside the other kinds: spherical, vector
type ([A_all_modes_vector.md](A_all_modes_vector.md)) and tensor type
([A_all_modes_tensor.md](A_all_modes_tensor.md)).

## 1. What is solved
The equations of `mode_scalar.py` (Regge-Wheeler gauge, H1, H2, K, χ; E_rθ, E_tθ, E_tr and the field equation solved,
the Hamiltonian constraint, E_rr, the trace of E_θθ and E_rθ at its lowest power checked on every eigenvector), taken
from the sympy module by evaluation. The background is a state of `dss.py` (light cone at x = 1), sampled at Nx nodes in
s = x². K, H2, χ = x^l f(s), H1 = x^(l+1) f(s), f a polynomial in z = s/(s + β) of degree Nx − 1, times harmonics |m| ≤
M of ωτ (class `even` or `odd`; χ in the other class). A node at x = 1, none at x = 0, no boundary condition. E_rθ
without its lowest power, H2(0) = K(0), as the series solver drops its first row. The equations hold for any diagonal
metric with r the area radius (the coefficients are α, a, φ₀ and their (t, r) derivatives, SCALAR_MODES_EQS.md §5), so
dss.py's time is allowed.
- **Normalization.** dss.py has G = 2n(∂φ∂φ − ½g(∂φ)²), n = D − 2; its trace gives R_ab = 2n ∂_aφ∂_bφ, so φ = √(2n)
  φ_dss for R_ab = κ∂_aφ∂_bφ, κ = 1. `bgcheck` (nodes into the background equations, relative to their terms, x ≥ 0.1):
  E_tt 3×10⁻⁸, E_tr 2×10⁻⁶, E_rr 7×10⁻⁸, field 6×10⁻⁸ at D = 4; 2×10⁻⁸ to 2×10⁻⁶ at D = 10; φ_t,r from both orders
  6×10⁻¹³. `--mutate=norm` (φ = φ_dss) gives 0.88 (exit 1). E_tθ and E_rθ vanish identically on the background: no test.
- **What mattered.** (a) The x-derivatives of the background come from its field equations (a_x, c_x, p_x, m_x; near the
  light cone from its series), not from differentiating nodal values: equations at 10⁻⁸ against 10⁻⁶, and λ − 1 at 10⁻⁵
  against 10⁻² at D = 10. (b) The map z: at D = 4 the Chebyshev coefficients of the background in s fall only to 7×10⁻⁵
  at 30 terms, with β = 0.1 to 2×10⁻⁹. (c) Replacing the rows of the first K nodes at the light cone by the exact Taylor
  conditions there (`--herm`): no gain at K = 2 (D = 4), worse at K = 4 (D = 4) and erratic at K = 9, 12 (D = 10, 8).
  Not used.
- **Limits.** The unknowns cap at 4 Nx (M + 1) ≈ 5000 (5 GB). The pencil is nearly singular at every λ (smallest
  singular value 10⁻¹² of the largest), and an equation error of 10⁻⁷ moves an eigenvalue by 10⁻². The condition
  number of the eigenvalue problem (largest over smallest singular value of the scaled companion matrix, flat
  background, l = 2, M = 2, β = 0, even class: `mode_scalar_grid.py cond`, `data/mode_scalar_grid_cond.csv`) at Nx = 12
  is 2.6×10⁴ at D = 6, 4.6×10⁷ at D = 12, 6.1×10¹² at D = 30 and 2.5×10¹⁷ at D = 66, and it gains 1.5 to 3 decades per
  two nodes at D = 30 and 66. At D = 66 it passes float64's 10¹⁶ between Nx = 10 and 12, so the Nx that the background
  needs at larger D is more than float64 keeps (section 2, last rows).

## 2. Tests (logs in the raw folder `I1335-grid/logs/`; each control exits 1, each test 0)
| test | result | control |
|---|---|---|
| `deltacheck`, D = 4 (M 96) to 67.74 | Δ of the nine states against `solutions_all_D.csv`: ≤ 2×10⁻¹⁴ | |
| `flat`, l = 2, 3, D = 6, 12, 30, 66 | both classes: −l − k, k = 0, 1, 2, once each, to 2×10⁻⁴ | `angular` |
| `translation`, D = 10, 8, 6 | λ − 1 = +4.8, +0.43, +1.5 (×10⁻⁶) at (Nx, M) = (20, 16), (20, 20), (24, 24) | `coupling`: λ − 1 = −2.0 |
| Nx − 2, M − 4 | D = 10: −1.2×10⁻⁵, +6.2×10⁻⁶; D = 8: +5.4×10⁻⁶, +2.3×10⁻⁶; D = 6: +1.5×10⁻⁶, +1.5×10⁻⁵ | `gauge`: +1.3×10⁻³, eigenvector 0.28 |
| `translation`, D = 5, 4 (tol 2×10⁻³) | (26, 28): +1.7×10⁻⁵ (Nx − 2 +1.7×10⁻⁵, M − 4 +9.7×10⁻⁵); (30, 36): −5.9×10⁻⁴ (−4.4×10⁻⁴, +6.0×10⁻⁴) | `norm`: λ − 1 = −2.8 (D = 8) |
| `translation`, D = 30.07 | λ − 1 = −0.076, −0.053, −0.033 at Nx = 12, 14, 16: fails | |
| `translation`, D = 67.74 | Nx = 6, 8: closed form 2×10⁻³, 2×10⁻⁶ but no eigenvector near it (λ − 1 = −3.8, −3.9): fails | |
Each translation row: the eigenvector nearest to the closed form (|m| ≤ 5), within 10⁻⁵ to 10⁻³ of it, with the four
solved equations at 10⁻⁶ and the unused ones at 10⁻⁸ to 3×10⁻⁶ for the closed form; the controls give the residual of
the gauge one 1.8×10⁻². The series route at D = 67.74, 60.0056, 55 (`mode_scalar.py translation`, J = 46, M = 17): λ − 1
= −4×10⁻⁸, −9×10⁻⁸, +2×10⁻⁷; J − 8 within 9×10⁻⁸, 5×10⁻⁷, 3×10⁻⁶. Grid and series share the sympy equations and nothing
else (their backgrounds, gauges and solvers differ), but they share no D, so there is no l = 2 comparison between them.

## 3. Rates (l = 2; the changes are differences between grids, not error bars: they share the equations and the rounding)
Re λ and |Im λ| of the even class (the odd class lists ω − |Im λ|); κΔ = Re λ·Δ per echo. Entries are stable: two other
grids, (Nx − 2, M) and (Nx, M − 4), each have an eigenvalue within 2×10⁻³.
| D | Δ | slowest | next | (Nx, M, β) | largest change |
|---|---|---|---|---|---|
| 10 | 2.52108 | −0.44230 ± 1.1034i, κΔ −1.115 | −0.68582 ± 2.2282i | (20, 16, 0.2) | 1.5×10⁻³ |
| 8 | 2.71179 | −0.45707 ± 1.4216i, −1.239 | −0.78447 ± 1.8085i | (20, 20, 0.2) | 4.9×10⁻⁴ |
| 6 | 3.00948 | −0.41249 and −0.51209 (real, odd class), −1.241, −1.541 | −0.98494 ± 1.0419i | (24, 24, 0.1) | 7.2×10⁻⁴ |
| 5 | 3.22170 | −0.36975 ± 1.1406i, −1.191 | −1.08496 ± 0.1702i; −2.0040 | (26, 28, 0.1) | 1.5×10⁻³ |
| 4 | 3.44545 | none (rows with `stable` no in the CSV) | | (30, 44, 0.1) | 0.02 to 0.7 |
| 67.74 | 1.79154 | A −0.08700 (even), B −0.05441 (odd), −0.156, −0.097 | −0.9896 | series J 46, M 17 | 4×10⁻⁶, 1.5×10⁻⁷ |
| 60.0056 | 1.80987 | A −0.10556, B −0.06184, −0.191, −0.112 | | | 6×10⁻⁵, 3×10⁻⁶ |
| 55 | 1.82438 | A −0.12153, B −0.06811, −0.222, −0.124 | | | 5×10⁻⁴, 3×10⁻⁴ |
A second map and size gives the same rates: D = 10 (β = 0.4, (22, 20)) −0.44157 ± 1.10316i; D = 8 (β = 0.4, (22, 20))
−0.45718 ± 1.42136i; D = 6 (β = 0.3, (20, 20)) −0.41238, −0.51223; D = 5 (β = 0.2, (24, 28)) −0.3681 ± 1.140i (changes
6×10⁻³); within 7×10⁻⁴, 1×10⁻⁴, 1.4×10⁻⁴, 1.6×10⁻³ of the table. For comparison D = 100, 70: A −0.0490, −0.0827; B
−0.0363, −0.0526 (series, A_all_modes_scalar.md). **l = 3** (changes up to 9×10⁻³, so only the first two are quoted;
every one is below 2 − l = −1): D = 10 −1.4978 ± 1.9163i, −1.7375 ± 1.2812i; D = 8 −1.4815 ± 2.1991i, −1.8282 ± 0.6478i;
D = 6 −1.3561 ± 0.7223i, −1.8521 ± 0.5904i; D = 5 −1.1333 ± 0.5366i, −1.6911 ± 1.8070i (1.1×10⁻³). Series: D = 67.74
−1.1337 (odd), −1.2702 (even); D = 60.0056 −1.1577, −1.4032; D = 55 none converged (changes 0.2 to 0.7). **What
changes.** From D = 55 down A and B stay real and drift apart (A − B = −0.054 at 55). At D = 10 and 8 there are no real
slow modes: the slowest is a complex pair, Re −0.44, −0.46 and Im/ω = 0.44, 0.61. At D = 6 two real rates −0.4125,
−0.5121 appear whose mean, −0.4623, continues −0.4571 of D = 8, as after a collision of that pair on the real axis
between D = 8 and 6 (D = 7 not computed: the Newton step in D from the D = 6 state did not move, |F| = 1.1). At D = 5
the pair is complex again (−0.370 ± 0.8097i in the odd class). Between D = 10 and 55 the rates go from −0.44 to −0.07
and a real pair becomes complex somewhere; where is not known, and no mode was followed through it.

## 4. D = 4 and Martín-García and Gundlach
Δ(4) = 3.44545 gives κ = −0.0203 and Im λ = 0.547 (0.3 ω, ω = 1.8236) in τ, per echo −0.07; the even class lists it at
−0.0203 ± 0.547i, the odd class at −0.0203 ± 1.2766i. Shifts there, at (Nx, M) = (30, 36), (24, 52) and (30, 44): no
eigenvalue is stable under two grids (changes 0.02 to 0.7). The eigenvalues nearest the published one scatter around it:
−0.0048 + 0.5809i (30, 32), −0.0435 + 0.6641i (28, 36), −0.0748 + 0.4412i (26, 40), +0.1137 + 0.4718i (24, 44), +0.1834
+ 0.5678i (30, 36), −0.0607 + 0.7274i (30, 44); all pass the constraints (10⁻³). This is consistent with the published
value and does not confirm it. Hypothesis (*conjecture*, not tested): the regular solution at the light cone is joined
by a branch (1 − x)^μ, μ = n/2 − λ ≈ 1 at D = 4, which polynomials approximate, so near-solutions exist for every λ in
the physical region.

## 5. Not done, not proved
(a) D = 10 to 54 on the grid (conditioning) and by series (the l = 1 control fails at 50, A_all_modes_scalar.md §4); the
slowest l = 2 pairs there are in [L2_LINE.md](../notes/L2_LINE.md). (b)
D = 4: a Frobenius series at the light cone matched to the centre (as `dss.py` does for the background) or more digits.
(c) D = 70 and 100 on the grid. (d) l ≥ 4, solution 2. (e) That the grid's spectrum above −1.8 is complete (no winding
count).

## 6. Commands (from `solver/inner_conv`; `S` = the folder of `~/ingrid`-type states; sizes of section 3)
    mode_scalar_grid.py flat | deltacheck S/*.npz | bgcheck S/up_D10.0000.npz --Nx=24 --beta=0.2
    mode_scalar_grid.py translation S/lift1231_D8.0000_M96.npz --Nx=20 --M=16 --beta=0.2
    mode_scalar_grid.py modes 2 S/lift1231_D6.0000_M96.npz --Nx=24 --M=24 --beta=0.1 --dNx=2 --dM=4 --shifts='0.5;-0.1+0.5j;-0.3+1.2j' --nev=20 --csv=RAW
    mode_scalar_grid.py merge --grid=RAW,RAW3 --series=A.csv,B.csv,C.csv --csv=data/mode_scalar_grid.csv
Logs, forecasts: raw folder `I1335-grid/`. Float64 only. One job at a time (up to 5 GB).
