# B7(3): the label side over complex p (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Code
`solver/proof/b7_M3_complex.py`, raw `I364-b7m3-cx-sprite/`. python-flint 0.9.0, FLINT 3.6.0. No second reader.

## Verdict

(not yet written: step 1 of the task, the table of §1, comes first)

## 2. Forecast (committed 2026-12-23 23:55 UTC, before any run; scored in §3)

| quantity | forecast (range) | why |
|---|---|---|
| κ_R̃ = sup over X_ℂ ÷ real bound, ‖R̃‖, ‖(I+R̃)⁻¹‖, Σ | 1.0001 (1.00003 to 1.001) | the real flow moved 2×10⁻⁴ for a tube ×100 (J1_tube_box 3); only the radius of I + R̃ (7.9×10⁻⁷) scales with b |
| κ_Ẽ = x_F(u\*) complex ÷ real | 1.001 (1 to 1.1) | the pad 10⁻¹² and the margins need/pad 0.002 to 0.02 absorb a 10⁻⁹ ball; the Gronwall exponent is ≲ 30 |
| κ_ℓ̃ (ψ part) | 1.001 (1 to 1.1) | same bridge, forcing 0 |
| largest b for which every step passes | 2×10⁻⁹ to 10⁻⁸ | lemma S's lip is 0.9936 and the tube grows ∝ b; at 10⁻⁷ the real flow still closed (×578000) |
| first failure | complex lip (item 2) or the ball radii of Y_N (item 4), not the label | |
| time | tube 5 to 15 min per b, flow 11 min, paths 30 to 60 min on 4 processes | the real paths were 80 s per target |
| ln n₀ (J1 chain) | 128.4, +0.1 at most | κ ≤ 15 costs nothing (B7_M3 §1) |

## 1. Real-p uses between lemma S(3)'s tube and `j1_close_M3.py close`, and what replaces each over complex p

Written from the code before any run, 2026-12-23 23:40 UTC. "Majorant" = the operation only takes moduli, so it holds on
complex |δ| ≤ b unchanged. Parameters: x = (A, ω/ω_∞, B₃, C₃), ω = W₀ x₂ with W₀ = 3.822, so |Im ω| ≤ W₀ b.

| # | where | real-p use | over complex p | status |
|---|---|---|---|---|
| 1 | `lemma6_tube_box.corner_max` (default) | max over the 2⁴ **real** sign vectors s of Σ aₖ\|c_k0 + b g·s\|, "convex in δ so a corner" | a complex δ is not at a real corner: use the triangle bound Σ aₖ(\|c_k0\| + b Σᵢ\|g_k,i\|) = `--corners=0`. Costs ×1.39 (2.73×10⁶ against 1.96×10⁶ at 10⁻⁹) | majorant after the switch |
| 2 | `box_tube`, Lipschitz matrix: `xb = L6.xs_of(M, b)` | the box is `acb(arb(v, b))`, imaginary radius 0, so the matrix of moduli and lip = 0.99357 are for real p. **`b7_M3_tube_complex.json` kept this** | `xs_of` with the imaginary radius b too (the square contains the disc); lip, F + lip ρ < ρ and the 9 sums are rerun | **rerun needed** |
| 3 | `TM`, `PT` (Taylor models), `lower_ok` | none: coefficients are acb, remainders are sums of moduli, "contains 0" is on acb | none | majorant |
| 4 | `lemma6_sector_M.xs_of`, `FPM.run_M` ball run (coefficients of Y_N over the box) | real box; the ball arithmetic of acb is correct for a complex ball | complex `xs_of`. The ball radii may grow (acb products of squares); measured | rerun; radii are measured |
| 5 | `perron(L, sym=True)`: w_μ = min(w_μ, w_−μ) | a norm weight that is symmetric in μ → −μ. No conjugation is used: lip is recomputed with the symmetrized weights | none | majorant |
| 6 | `run_M(diag=True)`: \|t/z\|^(3/2 − μ Im ω) ≤ 1 needs 3/2 − M\|Im ω\| ≥ 0 | lemma S runs with `diag=False` and `intbound_strict`; its kernels are in z, with ω only inside coefficient moduli | none for lemma S; `diag` is Lemma P's and holds (3/2 − 3·5.7×10⁻⁹) | majorant |
| 7 | `j1_labelflow_M3_rev.lemma_S`, `tubefac` | the integer 5781 is ⌈ρ_box/339.11⌉ of the **real** run | 8040 (b = 10⁻⁹), 12060 (1.5×10⁻⁹) from the complex tube, passed as `--tubefac` | replace |
| 8 | `state_from_S`, `ball(r)`: acb(±r, ±r) added to Y_N | the tube is a bound on \|η\| of a complex function: already complex | none | majorant |
| 9 | `label_frame`: `eigen_frame` (Rump on the ball G), order by Re λ mid, μ_hi, μ_lo from Re λ, δ = μ_hi − μ_lo | Re λ of a complex λ is used as the exponent: for real z > 0, \|z^λ\| = z^(Re λ), exact. Re λ of the label (3/2 + iμω) is −(3/2 − μ Im ω): **the growth is in μ_hi, μ_lo** | the ball G over the polydisc has Re λ spread 2·3·W₀ b = 3.4×10⁻⁸ (1.5×10⁻⁹); δ moves from 0.01937 by that; size of the factor in the next paragraph | majorant, if G is a complex ball over the polydisc |
| 10 | `bridge` (H2), `closing`, `slow_data`: t₀^(−δ), `la.pow_arb(t0, −mu_hi)` | real z, positive exponents from item 9 | same code, with items 7, 9 | majorant |
| 11 | `Panel` (label flow), propagator norm exp(m σ), `psi_blocks` (z^Λ with complex Λ, `la.cexp`) | the transport is for real U = 1/z; Z = z² A is a complex matrix already; the bound uses norms | none | majorant |
| 12 | H2 on γ′: kernels exp((h_j − h_i)/2), h = Re 1/z | Re of **z**, not of p | none | majorant |
| 13 | `peak`, `region`, `start`, `cell_field`: cells in z, Schwarz widening r = 10⁻⁶ about Y_in | the state is a ball: Y_N(p-ball) + tube | none | majorant |
| 14 | `close`: ‖(I+R̃)⁻¹‖ from the radius of I + R̃ (Neumann series in ‖·‖∞) | norms | none | majorant |
| 15 | B8(3) arc mode, LC(3), J-arc, (H8)(ii) (inputs of `start`, `inputs`, `close`) | `b8m3_cert.box_params`: complex squares already, "uniq" = X(3), 10⁻¹⁰; the J-arc record is at X(3) | the hull of X_ℂ is 12.5 times larger (1.25×10⁻⁹): B8(3)'s own closure holds at every width from 10⁻¹⁰ to 0.3 at ln n = 20 (`b8m3_widths_K4_arc.json`, K = 4, closes 1.1), but LC(3), the J-arc and (H8)(ii) are not rerun at 1.25×10⁻⁹ here | **not covered by this run** |
| 16 | Y⁻ = conj(Y⁺) (b7_M3 `adjoint_run`: `ys = conj(yb)`, the union `H`) | exact for real p only. For complex p: Y⁻(p) = conj(Y⁺(p̄)), so on a polydisc symmetric under p → p̄ the union of Y⁺ and its conjugate ball is right; **the conjugate of Y⁺ at the same p is wrong** | the union (already in b7_M3); the label side carries both signs of μ and uses no conjugate | majorant; control in §4 |
| 17 | the antisymmetry of Ψ (Ψ ≡ 0 once ψ_Φ(u\*) = 0) | a statement at the zero, real by A(3) | none: B7 uses bounds on R̃, Ẽ, ℓ̃ only, not Ψ ≡ 0 off the real axis | not needed |
| 18 | Cauchy for DQ (b7_M3 `b7`, κ) | radius r_j = R_j − w_j around X(3) | κ measured below | the point of this note |

**Growth of the label's modulus.** ω = ω̂ + i η gives |z^(iμω)| = z^(−μη) for real z, so (1/z)^(3|η|) at μ = 3.
|η| ≤ W₀ b = 3.8×10⁻⁹ (b = 10⁻⁹) or 5.7×10⁻⁹ (1.5×10⁻⁹):

| z | 5.04×10⁻⁴ (flow start) | e^(−49.2) = t₀ (H2 anchor of the bridge) | e^(−82) = ε₀ |
|---|---|---|---|
| factor at \|η\| = 5.7×10⁻⁹ | 1 + 1.3×10⁻⁷ | 1 + 8.5×10⁻⁷ | 1 + 1.4×10⁻⁶ |
| factor at \|η\| = 10⁻² (control) | 1.26 | 4.4 | 11.7 |

At the polydisc of this task the factor is below 1 + 2×10⁻⁶: it does not decide anything. No place has no replacement
except item 15, which is B8(3)'s, outside the chain between the tube and `close`.
