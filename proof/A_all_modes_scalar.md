# A_all_modes_scalar: do scalar-type perturbations of the echoing solution grow? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/inner_conv/mode_scalar.py`, table
`solver/inner_conv/data/mode_scalar.csv`. Equations: [SCALAR_MODES_EQS.md](../notes/SCALAR_MODES_EQS.md). Vector and
tensor types: [A_all_modes_vector.md](A_all_modes_vector.md), [A_all_modes_tensor.md](A_all_modes_tensor.md). Nothing
here is reviewed.

**Verdict.** No scalar-type mode of the first solution grows, at l = 2, 3, 4, 6 and D = 200 to 10000, nor at l = 2, 3
down to D = 70 (*numerical evidence*). The rightmost rate is real and negative in every case. At l = 2 there are two
nearly marginal modes, A (even class) and B (odd class). At D = 10000 they are λ = −3.05×10⁻⁴ and −3.52×10⁻⁴; the fit of
λ(D − 2) gives c₂ = −3.0325 for A (spread over fit choices 5×10⁻⁴), the −3.0324 of [L2_MODE.md](../notes/L2_MODE.md) §9
(there *conditional*), and −3.5217 for B. For l ≥ 3 the rightmost rates sit just below 2 − l. **Below D = 200:** the l =
1 control passes at D = 150, 100 and 70 (at size (46, 17)) and fails at 50 and 45.05, so rates stop at D = 70. A and B
stay real and move apart (D = 70: −0.0827, −0.0526); no pair forms down to D = 70 (section 4). **Solution 2** (section
5): l = 2 has Re λ = +0.207 at D = 10000 and +0.206 at D = 2002, with Im 1.19; l = 3 and 4 give −0.793 and −1.793, so
only l = 2 grows there. Beside that pair a real l = 2 mode grows at large D (section 5a, F1342). Not done: D = ∞, l ≥ 5.
D < 70 is in [A_all_modes_scalar_grid.md](A_all_modes_scalar_grid.md).

## 1. What is solved
Regge-Wheeler gauge, fields H1, H2, K and χ (δφ√κ), H0 = H2 + (q − 1)K, q = D − 3. The equations E_rθ, E_tθ, E_tr and
the field equation are the sympy ones of SCALAR_MODES_EQS.md (`coeffs`), evaluated in τ = −ln(−t), x = r/(−t) on the
background's series (class `Ser`: series in x² times harmonics of ωτ, so no equation is retyped). Rows j = 0..J, each
aligned at the power of its time-derivative term, give a quadratic pencil in λ; χ̇ = λχ makes it linear (K, H2, χ ~ x^l,
H1 ~ x^(l+1), truncation unknown_(J+1) = 0). Eigenvalues come from shift-invert Arnoldi (shifts 1/2 and 5/2 − l, 36
each; at (26, 11) it finds every physical eigenvalue with Re > −3 that a dense solve finds,
`dense_vs_shift.log`; the logs named here are in the raw folder `I1335-scalar/`).
- **Unused equations.** The Hamiltonian constraint, E_rr, the trace of E_θθ and E_rθ at its lowest power (H2₀ = K₀) are
  not solved for. Each is evaluated on every eigenvector (rows j ≤ 6, harmonics |m| ≤ 3, relative to the sum of its
  terms). Physical eigenvectors of ranks 1 and 2 have at most 1.2×10⁻¹⁰ (J = 46, M = 17). The false ones, at −2, −4, −6,
  ..., have 5×10⁻² (flat) or 8×10⁻² (table) up to 1 and are rejected (threshold 3×10⁻³). The table lists the largest
  rejected Re and its smallest residual.
- **Normalization.** φ₀_t = cY/k, φ₀_r = e x Z/k in the variables of conv.py (y = (k/√n)xΠ̂, σ = k x φ_x from its two
  equations). E_tt, E_tr, E_rr give k² = 1.9999998, 1.99999999, 1.99996 (D = 1114); k = √2 is used, and then E_tt, E_tr,
  E_rr, the fibre, field and θθ equations vanish to 4×10⁻⁹ (|m| ≤ 9, relative) or 10⁻¹⁵ (`bgcheck`; k = 1 fails, exit
  1).
- **Powers of n.** At l = 2, ξ² = 0.3ρ, normalized to χ (`sizes`): H2/χ ~ K/χ ~ n^(−1.05) and H1/χ ~ n^(−0.55) between D
  = 2002 and 10000. So K, H2 = O(1/n) and H1 = O(n^(−1/2)) against χ, as in L2_MODE.md §1. I did not rewrite the block
  with these powers, so D = ∞ is not computed; the rates at D = 10⁴ ... 200 are extrapolated in 1/(D − 2).
- **l = 1.** There the traceless equation is absent; H0 = H2 + qK (the translation's own relation) closes the block.
  Residual gauge is not fixed there, so only λ = 1 is claimed at l = 1.

## 2. The tests, in order (each can fail)
| test | result | control, exit 1 |
|---|---|---|
| `flat`, l = 2, 3, D = 200, 1114, both classes | eigenvalues with every constraint at rounding level: −l − k, k = 0..6, each once, to 10⁻⁵; 4 false ones per even class rejected | `--mutate=angular` (L = l²) |
| `bgcheck` (k = √2) | section 1 | `--mutate=norm` (k = 1) |
| `translation`, l = 1, D = 200, 1114, 10000 | λ − 1 = +9.3×10⁻¹¹, −8.4×10⁻¹¹, −8.9×10⁻¹¹ (J = 38, M = 15); eigenvector against the closed form 2×10⁻⁷ (j ≤ 10, \|m\| ≤ 5); closed form in the four solved equations 4×10⁻¹⁰, in the unused ones 2×10⁻¹⁰ | `--mutate=coupling`, `gauge`, `norm` |
| same at (30, 15) and (38, 11), D = 1114 | λ − 1 = +2.7×10⁻¹⁰, −5.2×10⁻¹⁰ | |
| `resid` (mpmath derivatives in (t, r), seven equations, no weight rule of the solver) | l = 1, D = 1114: 8×10⁻⁸; l = 2, D = 1114 (λ = −0.0028693): 8×10⁻⁸; l = 3, D = 200: 10⁻⁷ | |

By hand, flat: χ decouples and obeys the wave equation with angular number l. Its regular solutions e^(λτ) x^l F(x²) are
analytic on the light cone only if F terminates, which gives λ = −l − k. The metric part is one gravitational wave; its
master variable has the potential of a scalar in n + 1 dimensions (Kodama and Ishibashi, not rederived), so the same
rates (−l − k, once each). The pencil agrees. With `coupling` the nearest eigenvalue to 1 is −0.996 (exit 1); `gauge`
(H0 = H2 + (q − 1)K at l = 1) keeps an eigenvalue at 1 − 4×10⁻¹⁰ and fails on the closed form (3×10⁻⁴).

## 3. Rates (first solution, J = 46, M = 17; even class, real eigenvalue family A; odd class, family B)
The change of each entry under J − 8 and M − 4 is at most 6.4×10⁻⁶ for ranks 1 and 2 down to D = 100 and 1.1×10⁻⁵ at
D = 70, l = 3 (`md`). Rank 1:

| l | class | D 10000 | D 2002 | D 1114 | D 500 | D 200 | D 150 | D 100 | D 70 |
|---|---|---|---|---|---|---|---|---|---|
| 2 | even (A) | −0.000305 | −0.001560 | −0.002869 | −0.006795 | −0.019740 | −0.028390 | −0.048992 | −0.082691 |
| 2 | odd (B) | −0.000352 | −0.001761 | −0.003169 | −0.007082 | −0.017857 | −0.023929 | −0.036270 | −0.052566 |
| 3 | even | −1.000612 | −1.003174 | −1.005910 | −1.014457 | −1.045285 | −1.067687 | −1.126717 | −1.250032 |
| 3 | odd | −1.000657 | −1.003309 | −1.005998 | −1.013682 | −1.036458 | −1.050369 | −1.081207 | −1.127881 |
| 4 | even | −2.000922 | −2.004840 | −2.009126 | −2.023021 | −2.077612 | | | |
| 4 | odd | −2.000964 | −2.004910 | −2.008999 | −2.021154 | −2.060916 | | | |
| 6 | even | −4.001547 | −4.008335 | −4.016091 | −4.043035 | −4.170939 | | | |
| 6 | odd | −4.001583 | −4.008272 | −4.015529 | −4.038854 | −4.131912 | | | |

At D = 10000, (λ − (2 − l)) n is −3.05, −6.12, −9.2, −15.5 for l = 2, 3, 4, 6, close to −3.05 (l − 1). The next rate
(rank 2) is −1.0000 (l = 2), −2.0000 (l = 3), −3.0000 (l = 4), −5.0000 (l = 6) at D = 10000; for l = 2 it rises to
−0.9906 at D = 200, −0.983 at 150 and −0.962 at 100 (even class), and is unconverged at 70 (change 5×10⁻³). Rank 3 is
often the same eigenvalue found twice (10⁻⁶ apart) or unconverged; only ranks 1 and 2 are quoted. Forecast in
`forecast2.md` (fits of section 4, before the runs): A −0.0284, −0.049, −0.082 and B −0.0239, −0.036, −0.053 at D = 150,
100, 70; found within 1%.

## 4. l = 2: λ(D − 2), and A and B below D = 200
| D | 10000 | 2002 | 1114 | 500 | 200 | 150 | 100 | 70 |
|---|---|---|---|---|---|---|---|---|
| A (D − 2) | −3.05012 | −3.12058 | −3.19065 | −3.38396 | −3.90851 | −4.20174 | −4.80120 | −5.62299 |
| B (D − 2) | −3.52197 | −3.52288 | −3.52389 | −3.52678 | −3.53577 | −3.54147 | −3.55450 | −3.57450 |
| A Δ, B Δ | | | | | −0.0335, −0.0303 | −0.0486, −0.0410 | −0.0855, −0.0633 | −0.1478, −0.0939 |

Fits in 1/(D − 2) through `la.polyfit` on D ≥ 200 (degrees 1 to 3, 2 to 5 points): c₂(A) = −3.0325 with spread 5.3×10⁻⁴,
c₂(B) = −3.5217 with spread 8×10⁻⁵. These are spreads over fit choices, not error bars. The mode of L2_MODE.md is A (a
metric mode at harmonic 0 of the even class); B is a second marginal mode (the odd class, harmonic 0), not in
L2_MODE.md. B(D − 2) hardly moves (−3.52 to −3.57); A(D − 2) has c₃ ≈ −170.
- **Controls at each D** (`translation`, l = 1; `bgcheck`). D = 150, 100: (38, 15), λ − 1 = +1.1×10⁻⁹, +7.0×10⁻⁹, J − 8
  and M − 4 within 4.3×10⁻⁶. D = 70: (38, 15) gives +2.7×10⁻⁷ but J − 8 gives +1.9×10⁻⁴ (fails), so the size is (46,
  17): −1.4×10⁻⁸, eigenvector 2.6×10⁻⁶, J − 8 and M − 4 within 4×10⁻⁸ and 5×10⁻⁹. D = 50: (46, 17) −2.0×10⁻⁶, (64, 17)
  −3.3×10⁻⁶, (46, 25) −6.4×10⁻³: fails at these three sizes. D = 45.05: (46, 17) +3.9×10⁻⁵, (64, 17) +2.0×10⁻⁵:
  fails. `bgcheck` passes at all D to J = 24 except D = 50 and 45.05, where the E_rr residual is 1.1×10⁻⁶ of its terms
  (limit 10⁻⁶) from J = 24 on and passes at J ≤ 20. So 50 and 45.05 give no rate; their l = 2 spectra (`lowdiag_*`) are
  unconverged (changes 0.05 to 0.8) and complex, including Re > 0 entries, which I do not read as modes.
- **Rounding.** The changes under J − 8 and M − 4 do not show it. A rerun on another machine (arm64, another BLAS) gives
  A and B within 4×10⁻⁶ at D = 100 and 70, l = 3 at D = 70 within 4×10⁻⁴ (even: −1.2497 and −1.2500 as two entries), and
  solution 2's entries (section 5) within 5×10⁻⁵ (l = 3) and 2×10⁻⁴ (l = 2, D = 2002). At D = 50 rounding decides the
  control: λ − 1 is +9.5×10⁻⁶ there at (46, 17), against −2.0×10⁻⁶, and (38, 17) passes.
- **What moves.** A and B stay real and distinct down to D = 70; the order switches between D = 500 and 200 (A is right
  of B at 500, left at 200), and they lie in different classes, so this is a crossing, not a collision. The gap grows (D
  = 70: A − B = −0.030). The next rate falls from −1 to −0.92, still far: no pair forms to D = 70.
- **Martín-García and Gundlach, D = 4** (gr-qc/9809059, Table 1, as quoted in the issue: κΔ = −0.07, ωΔ/2π = 0.3). With
  Δ(4) = 3.44545 (`hp/data/solutions_all_D.csv`) this is κ = −0.0203 and Im λ = 0.547 in τ = −ln(−t), i.e. 0.3 of our ω
  = 2π/Δ. I compare per period: B Δ = −0.094 at D = 70 and growing; −0.07 at D = 4 needs B to turn back or another mode
  to take over between 70 and 4. Our rates are only known mod ω (the harmonics), and nothing there is converged, so I do
  not claim it.

## 5. Second solution (states from `conv.py go second_inf.npz`; J = 46)
| case | result (class, Re λ ± Im, change under J − 8, M − 4) |
|---|---|
| D 10000, l 2, M 21 | even +0.206719 + 1.18732i (8×10⁻⁶, 2×10⁻⁶); odd +0.207003 + 1.18649i (7×10⁻⁶, 3×10⁻⁵) |
| D 10000, l 2, M 19 | even +0.206718 + 1.18732i (4×10⁻⁶, 1×10⁻⁶); odd +0.206995 + 1.18648i (1×10⁻⁵, 1×10⁻⁵) |
| D 2002, l 2, M 21 | even +0.205681 + 1.18708i (2×10⁻⁵, 4×10⁻⁶); odd +0.207037 + 1.18279i (3×10⁻⁵, 1×10⁻⁵) |
| D 10000, l 3, M 21 | odd −0.793208 + 1.18774i (2×10⁻⁶, 3×10⁻⁶); even entries unconverged |
| D 10000, l 4, M 21 | odd −1.793402 + 1.18901i (6×10⁻⁶, 1×10⁻⁵); even entries unconverged |

All with constraints below 10⁻⁷ (ranks quoted at 10⁻¹⁰). The pattern −2, −1, 0 of the first solution at large D becomes
−1.793, −0.793, +0.207 (tensor, vector, scalar), and l = 3, 4 give −0.793 and −1.793 as forecast: only l = 2 grows.
Beside this pair one real l = 2 mode grows, slowly. The table lists the three rightmost rates of a case and does not
show it: section 5a. Controls, l = 1 (`translation`), D = 10000: λ − 1 = −3.5×10⁻⁸ (M 19), −2.9×10⁻⁹ (21), +7.5×10⁻¹⁰
(23), −2.5×10⁻⁷ (25); eigenvector against the closed form 6.2×10⁻⁶, 1.5×10⁻⁵, 1.6×10⁻⁵, 8.8×10⁻⁵. The script's own limit
of 10⁻⁵ is met only at M = 19, and there its J − 8 neighbour fails (2×10⁻³); M = 29 does not fit in 5 GB (6909 × 6909
complex matrices). The state's harmonic tail (8×10⁻⁴ at M 25, 4×10⁻⁴ at M 29) falls slowly, so the eigenvector does not
improve with M. At D = 2002: λ − 1 = −4.4×10⁻⁸, eigenvector 1.1×10⁻⁵ (M 21), 1.3×10⁻⁵ (M 19): above 10⁻⁵. `resid` (D
10000): 5×10⁻⁸.

## 5a. Second solution: the real l = 2 mode with a rate near 0

*Numerical evidence.* At large D the rate of angular number l is 2 − l − a₁(l − 1)/n + O(1/n²), n = D − 2, with a₁ the
slope of the growing spherical mode of rate 2 ([L2_MODE.md](../notes/L2_MODE.md) section 9, there for solution 1). For
solution 2 a₁ = −0.47266 (F1264), so its real l = 2 mode must grow. This was written down before the runs.

| D | 10,000 | 2002 | 1002 | 702 | 502 | n → ∞ by a line | predicted |
|---|---|---|---|---|---|---|---|
| l = 2: rate × n | +0.4432 | +0.3279 | +0.1862 | +0.0669 | −0.0895 | 0.4720 | 0.4727 |
| l = 3: (rate + 1) × n | +0.8464 | +0.4529 | | | | 0.9448 | 0.9453 |

- The mode grows above D ≈ 600 and decays below. Its rate is small: 4.4×10⁻⁵ at D = 10,000.
- So solution 2 has three growing scalar-type l = 2 modes at large D, the pair above and this one. The pair still grows
  at D = 142, at 0.187 ± 1.188i.
- J = 46 and 54 agree to 6×10⁻⁷, at 17 harmonics. Two other shifts of the eigenvalue search give the same rates to
  3×10⁻⁷. All rest on one program, in float64.
- Solution 3 was tried at D = 10,000 and is not resolved in float64.

`mode_scalar_zero.py read` prints the limits from `data/mode_scalar_zero.csv` and exits 0. With solution 1's a₁
(`--mutate=a1`) it exits 1.

## 6. Not done, not proved
(a) D = ∞. D < 70 and Martín-García and Gundlach's table are in
[A_all_modes_scalar_grid.md](A_all_modes_scalar_grid.md). (b) l = 5 and ≥ 7; solution 2 for D < 2002 and l ≥ 5. (c) That
the series exhaust the modes (A_all_modes_tensor.md 4(b)); there is no winding count here, so "rightmost" rests on
Arnoldi lists. (d) Propagation of the constraints (SCALAR_MODES_EQS.md §7). (e) The l = 1 gauge is not fixed.

## 7. Commands (from `solver/inner_conv`, `S` = the states folder of mode_tensor.py)
    mode_scalar.py bgcheck $S/first_1114.npz --J=24 | flat | translation 1114 --states=$S | resid 2 1114 --states=$S --lam=-0.00287
    mode_scalar.py table --states=$S --csv=data/mode_scalar.csv --procs=1 | md data/mode_scalar.csv | sizes 2 --states=$S
Logs, forecasts, small states: raw folder `I1335-scalar/` (README.md). One job at a time (2 GB each). float64 only.
