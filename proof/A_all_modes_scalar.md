# A_all_modes_scalar: do scalar-type perturbations of the echoing solution grow? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/inner_conv/mode_scalar.py`, table
`solver/inner_conv/data/mode_scalar.csv`. Equations: [SCALAR_MODES_EQS.md](../notes/SCALAR_MODES_EQS.md). Vector and
tensor types: [A_all_modes_vector.md](A_all_modes_vector.md), [A_all_modes_tensor.md](A_all_modes_tensor.md). Nothing
here is reviewed.

**Verdict.** No scalar-type mode of the first solution grows, at l = 2, 3, 4, 6 and D = 200, 500, 1114, 2002, 10000
(*numerical evidence*). The rightmost rate is real and negative in every case. At l = 2 there are two nearly marginal
modes, A and B. At D = 10000 they are λ = −3.05×10⁻⁴ and −3.52×10⁻⁴. The fit of λ(D − 2) gives c₂ = −3.0325 for A
(spread over fit choices 5×10⁻⁴), which is the −3.0324 of [L2_MODE.md](../notes/L2_MODE.md) §9 (there *conditional*),
and −3.5217 for B. For l ≥ 3 the rightmost rates sit just below 2 − l (−1.0006 at l = 3, D = 10000). All the tests of
the task pass, with the controls below. The second solution at D = 10000, l = 2 has modes with Re λ = +0.207 that pass
the same tests (section 5); that is not the question here. Not done: D = ∞ (section 1), D = 4, l ≠ 2, 3, 4, 6.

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
The change of each entry under J − 8 and M − 4 is at most 6.4×10⁻⁶ for ranks 1 and 2 (`md`). Rank 1:

| l | class | D 10000 | D 2002 | D 1114 | D 500 | D 200 |
|---|---|---|---|---|---|---|
| 2 | even (A) | −0.000305 | −0.001560 | −0.002869 | −0.006795 | −0.019740 |
| 2 | odd (B) | −0.000352 | −0.001761 | −0.003169 | −0.007082 | −0.017857 |
| 3 | even | −1.000612 | −1.003174 | −1.005910 | −1.014457 | −1.045285 |
| 3 | odd | −1.000657 | −1.003309 | −1.005998 | −1.013682 | −1.036458 |
| 4 | even | −2.000922 | −2.004840 | −2.009126 | −2.023021 | −2.077612 |
| 4 | odd | −2.000964 | −2.004910 | −2.008999 | −2.021154 | −2.060916 |
| 6 | even | −4.001547 | −4.008335 | −4.016091 | −4.043035 | −4.170939 |
| 6 | odd | −4.001583 | −4.008272 | −4.015529 | −4.038854 | −4.131912 |

At D = 10000, (λ − (2 − l)) n is −3.05, −6.12, −9.2, −15.5 for l = 2, 3, 4, 6, close to −3.05 (l − 1). The next rate
(rank 2) is −1.0000 (l = 2), −2.0000 (l = 3), −3.0000 (l = 4), −5.0000 (l = 6) at D = 10000. At D = 200 and l = 2 it
rises to −0.9906 (even class). Rank 3 is often the same eigenvalue found twice (differences 10⁻⁶) or unconverged
(changes up to 1); only ranks 1 and 2 are quoted. The full table is in `md`'s output and the CSV.

## 4. λ(D − 2) at l = 2
| D | 10000 | 2002 | 1114 | 500 | 200 |
|---|---|---|---|---|---|
| A | −3.05012 | −3.12058 | −3.19065 | −3.38396 | −3.90851 |
| B | −3.52197 | −3.52288 | −3.52389 | −3.52678 | −3.53577 |

Fits in 1/(D − 2) through `la.polyfit` (degrees 1 to 3, 2 to 5 points): c₂(A) = −3.0325 with spread 5.3×10⁻⁴ over
those choices, c₂(B) = −3.5217 with spread 8×10⁻⁵. These are spreads over fit choices, not error bars. The mode of
L2_MODE.md is A (a metric mode at harmonic 0 of the even class). B is a second marginal mode (field-like; the odd class,
harmonic 0); L2_MODE.md does not mention it. Both go to 0 at D = ∞, as the note says for l = 2.

## 5. Second solution, D = 10000, l = 2 (state from `conv.py go second_inf.npz 21:46:0.0361:10000`, M = 21, J = 46)
Eigenvalues +0.206719 + 1.187319i (even, change under J − 8, M − 4: 8×10⁻⁶, 2×10⁻⁶) and +0.207003 + 1.186490i (odd),
constraints 3×10⁻¹¹ and 7×10⁻¹². Checks: l = 1 translation at this state and size gives λ − 1 = −2.9×10⁻⁹ (eigenvector
1.5×10⁻⁵ from the closed form; `translation` flags that against its 10⁻⁵, exit 1; at (38, 17) it was 10⁻⁴, so the state
converges slowly); `resid` 5×10⁻⁸. Re λ ≈ +0.207 is the shift 0.207 of this solution's tensor and vector rates, so a
non-spherical growing mode of this solution is plausible. I do not claim more; only l = 2, D = 10000 was run.

## 6. Not done, not proved
(a) D = ∞ and D = 4, and Martín-García and Gundlach's table. (b) l = 5, 7 and above, and finite D below 200. (c) That
the series exhaust the modes (caveats of A_all_modes_tensor.md 4(b)); the count of eigenvalues by a winding number was
not done for this block, so "rightmost" rests on the Arnoldi lists. (d) Propagation of the constraints
(SCALAR_MODES_EQS.md §7); the false eigenvalues are found only by the residual test. (e) The l = 1 gauge is not fixed,
see section 1.

## 7. Commands (from `solver/inner_conv`, `S` = the states folder of mode_tensor.py)
    mode_scalar.py bgcheck $S/first_1114.npz --J=24 | flat | translation 1114 --states=$S | resid 2 1114 --states=$S --lam=-0.00287
    mode_scalar.py table --states=$S --csv=data/mode_scalar.csv --procs=1 | md data/mode_scalar.csv | sizes 2 --states=$S
Run one job at a time: a case at (46, 17) needs about 2 GB; four at once killed the sprite. float64 only.
