# B1_path_review: a second implementation of B_chain.md 17.6 (#366)

Reviewer: a Claude agent (Sonnet 5.5) for t5, not the author of 17.6, under Nathan Moinvaziri's direction; not checked
by a mathematician. Status words as in [AGENTS.md](../AGENTS.md). Code `solver/proof/b5_path_review.py`, records
`solver/proof/b5_path_review_*.json`. Written blind to 17.6, `b5_flow.py` and `b5_labelflow.py`, read afterwards (§4).

## 0. Verdict

**Agree.** A second computation that shares none of the code of 17.6 gives ε_flow and the flow sum at u\* = 0.00919681
below the record, and above the review's true flow, row by row. With it n₀ = e^{79.40} and C₇ = e^{58.103}, so e^{79.55}
and e^{58.281} hold. *Certified* (python-flint; the comparison theorem of §2 by hand), conditional on Braaksma's theorem
and on the stored inputs of §1. **One finding in 17.6 as coded (finding 1), true with a missing hypothesis;** my
certificate does not use it. Nothing is false. Each number is a ball's upper end, not a spread.

| | record 17.6 | this review |
|---|---|---|
| ε_flow (K_f) = ‖H₁−I‖ + ‖H₁‖ε₁ + ‖H₂s‖ | 0.0856767 | **0.07888** = 0.05897 + 1.0491 × 0.018964 + 1.4×10⁻⁵ |
| Σ_μ x_Φ,μ, K_f (polydisc box 10⁻⁶) | 17055.2 (29770.6) | **13791.5** (13799.3) |
| x at u\*: P+1, P−1; Φ+1, Φ−1; C₀ | 19.1, 20.2; 6559, 10497; 10.1 | 11.5, 11.5; 5141, 8651; 7.0 |
| ln C_E, ln n₀, ln C₇ | 67.932, 79.55, 58.281 | 67.720, 79.40, 58.103 |

## 1. What is shared

Stored inputs, not recomputed: lemma S's η ball (`b5_bounds.inner_rep`, r_p = 0.141, box 2×10⁻⁶, 10⁻⁶: η_p ≤
4.2×10¹⁷|z|¹², η_v ≤ 8.7×10¹⁸|z|¹², η_c ≤ 1.2×10¹⁷|z|¹³) and its D; B5(1)'s R_Φ = 110.62, R_C = 3.446, T_F = 4.264, ℓ,
vt_lip (`…Z0.0092_rp0.141.json`), its start data at z₀ (`…Z0.0020936_L79_Kf…`) with the (H8) δ; lemma L's sups γ_F, γ_P,
γ_C, κ_P, κ_C for ε₁; B5_inner.md 1.2 and Lemma 2. From the review `b5_flow_review.py` only its numerical transfer
matrix and flow, for comparison. Not shared: the field and Jacobian (forward-mode jets; equal to the review's
differences in double precision), the series (215 of 215 coefficient balls of lemma S contain mine), the panels, the
tube, the perturbation, the label algebra.

## 2. Steps 1 and 2

**The path is in D.** z = ρe^{iθ} ∈ D ⇔ 0 ≤ θ ≤ π and ρ ≤ R₊ sin(θ + π/4), R₊ = r_p² = 0.019881 (17.6's set). Real
segment (θ = 0, closed end included): u\* ≤ R₊/√2 = 0.014058. Ray θ = α = π/2 + 0.3: r₁ = 0.008695 ≤ R₊ sin(3π/4 − α) =
0.009274. Spiral ρ = u\* e^{−cθ}: f(θ) = ln(R₊ sin(θ + π/4)) − ln u\* + cθ is concave (ln sin concave, cθ linear), f(0)
= 0.424, f(α) = 0.0646, so f > 0. Also checked on 6000 cells in balls (`domain`, exit 0). The corner's ρ/(R₊ sin(θ +
π/4)) is 0.9374.

**Method.** The nominal matrix K(s) = (dU/ds)·S(½ − z²dF/dY)S⁻¹ in U = 1/z (S: rotation U^Λ V⁻¹ and powers of U on the
slow rows in L′; Φ/z and constant scalings in F′) has a Taylor polynomial with ball coefficients, so the p-box K_f is in
their radii. Its transfer matrix is the exact recursion with the tail e^ν − partial sum. What K has beyond it
(remainder, p-box, tube: the field's Hessian times the η radii, at the real points of the panel) is E(s), |E_ij| ≤
Eb_ij. It enters twice. (a) Comparison: if V′ = (K + E)V + g then d|V_i|/ds ≤ Re K_ii|V_i| + Σ_j (|K_ij| + Eb_ij)|V_j| +
|g_i|, so |V| ≤ the solution of the Metzler system. (b) X_true − X_nom = ∫ X_nom(end ← t) E X_true dt, entrywise, with
|X_true| from (a). **Why |Δ| ≤ r on the path suffices:** (a) is a pointwise inequality on |E|, (b) an integral of it;
neither differentiates E or leaves the path. Stiff rows decay forward in s (on γ′ the fast factor grows by at most
e^{0.03}, where tan θ < c), so between nodes I keep Re K_ii; inside one panel the diagonal is clipped at 0 (that profile
only sizes E·V). The sum over panels uses the cumulative product of the nominal matrices, so cancellation between panels
stays. No Lemma Π, no Cauchy in the state.

## 3. Step 3

Planted first, same engine: a constant 7×7 matrix along ray and spiral against exp(M₀ΔU), 2.8×10⁻⁴⁷ (116 panels); the
majorant of K = ½ on the real ray against e^{S/2}x₀ + 2g(e^{S/2} − 1), 2.5×10⁻²³; K = −U′/2 on γ′ gives 1.36 × the exact
worst-phase integral (the coefficientwise |R_m| overstates a decaying R inside a panel). Forecast scored: ε_flow 0.080
(0.07–0.09) got 0.0789; ‖H₂s‖ < 10⁻⁵ got 1.4×10⁻⁵ (miss); sum 8000 (2000–20000) got 13 791; x_P 3–4 got 11.5 (miss: the
forcing adds 7); 5–15 and 10–20 min got 3 and 5. Bars met: ε_flow is 8 % below 0.0857; the sum is in [856, 34 809]; my x
exceeds the review's true flow in every row (min ratio 1.68); my |T| equals its numerical T to 7.7×10⁻⁴ of the largest
entry; its numeric label variation 0.06059 is within ‖H₁‖ε₁ = 0.0199 of my ‖H₁−I‖ and below ε_flow. Sum = data 764 +
forcing at worst phases 13 027 + tube 0.9. Mine is 19 % below the record from per-panel |T| and a larger E; ε_flow is
0.0068 below from V, Λ over the 2×10⁻⁶ box.

## 4. Step 4: 17.6 and its code (numbered)

1. **Tube constants (true with a missing hypothesis).** `b5_flow.py` (`rep_t`, line 834) and `b5_labelflow.py` (line
   291) take η from `inner_rep(rp, 12, "1e-30", "1e-30")`, the zero's centre, for every p ∈ K_f. Lemma S over K_f (box
   1.2×10⁻⁹) gives η_p ≤ 3.4×10¹⁴|z|¹², 9.7×10¹² times the centre's 34.7 (ball width of the series, not η); no bound on
   ∂_pη exists. **Effect:** with K_f's constants (patched copy, chain-C command, `--tubebox=1.2e-9`) `b5_flow.py --cont`
   has radB = 6.4×10⁻⁵ at panel 0 (record: ≤ 3.7×10⁻⁸), x_Φ = 1.2×10⁸ at panel 90, and stops with ε_G = 0.108 ≥ 0.1. At
   the centre's constants the tube is 1.2×10⁻¹⁶, below the state ball wpad = 2.1×10⁻¹³ that sets ρ: invisible. My run
   takes the 2×10⁻⁶ box (1.5×10⁻⁷ at u\*): 13 791.5; with K_f's or the centre's constants (`--eta=`) 13 790.6, so the
   tube moves the sum by 7×10⁻⁵ at most. Repair: lemma S for ∂_pη, or box constants with an accounting like §2.
2. **Lemma Π (true).** G = X X̄⁻¹, (X̄⁻¹)′ = −ĀX̄⁻¹, so G′ = XEX̄⁻¹ = G·X̄EX̄⁻¹, ‖X̄EX̄⁻¹‖ ≤ 7ε‖X̄‖‖X̄⁻¹‖, ‖G − I‖ ≤
   e^{∫q} − 1. `perturbation_factor` does this per panel on 8 pieces; X′ = X·A with X(σ) = Φ(end ← s) matches the order.
3. **E at the real points (true).** Series tail by Cauchy on |σ| ≤ rcf·h for Y_N alone (a polynomial: no tube, no D
   question); tube and ball by Cauchy in the state on r_Y = 0.2 at `zseg`; second-order terms inside it; wpad =
   4·XBALL·max(ε₀, e^{−0.6L₀}).
4. **Direction, fast factor, b-mode (true).** Forward in s; the fast factor is exact (ray e^{−iα}/2, arc a₀e^{(c−i)σ}),
   its series remainder is in E. ∫|K||Ξ||dz| ≤ 2T_F/((n+1) sin φ); x_ϑ = 22.3 and 298 reproduce (13.74 + 8.53, 13.74 +
   284.5).
5. **Item (iv), the square cell at 0 (true).** Y_N + η over a square with points of Im z < 0 encloses a superset of the
   sector's values; no estimate is made on it. B5(1)'s constants are over {|z| ≤ 0.0092, 0 ≤ arg z ≤ α} ⊂ D (u\* ≤
   0.0092 ≤ 0.009276); n0exp 73.89 against L₀ = 79 is the safe side.
6. **Text slip, no effect.** 17.6's 0.9413 "at the corner r₁" is the per-panel value; the corner is 0.9374.
7. **ε_flow (true).** The record's H₁ has radius 4.5×10⁻³ from V, Λ over the 2×10⁻⁶ box; its ε₁ = 0.018878 (sups on (0,
   z₁]), mine 0.018964 (on (0, u\*]).

## 5. Step 5: the chain with my numbers

`b5_jump.py --cont` (exit 0): C_E = e^{67.7201}; by hand 1/(2u\*) = 54.3667, (1 − μ_hi) ln u\* = 3.4290, ln‖V⁻¹‖ =
0.3929, ln 13 791.5 = 9.5320. `b7_ift.py` with my label, flow and polydisc flow (13 799): Krawczyk passes from ln n =
79.40; the degree condition by hand, ‖V‖‖ℓ̃‖‖V⁻¹‖/((1 − ‖V‖‖V⁻¹‖ε_L)·2.626×10⁻¹¹) = e^{11.638}, from 79.358. **n₀ =
e^{79.40}, C₇ = 1.7129×10²⁵ = e^{58.103}.**

## 6. Step 6: controls (exit 1 = caught; `b5_path_review_controls.json`)

| mutation | decisive line |
|---|---|
| tube × 10¹² (label, flow) | bound not finite (1, 1) |
| P ← Φ coupling dropped (label) | ε_flow = 0.116 against 0.0857 (1) |
| Φ̂ ← P coupling dropped (flow) | \|T\| differs from the review's by 0.194 (1); the sum, 14 118, would pass |
| stiff sign wrong (label, flow) | ε_flow = inf; sum 9×10⁶¹ (1, 1) |
| path 0.05 below the axis (`domain`); series coefficient × 1.5; planted sign | 1, 1, 1 |

## 7. Proposed changes to B_chain.md (not made)

17.6: say the tube constants are lemma S's at the centre and give finding 1 (the refused run), or repair it. 17.1 and
17.6: add "a second computation (B1_path_review.md): ε_flow 0.0789, Σx_Φ 13 791, n₀ = e^{79.40}". The README's e^{79.55}
may move once finding 1 is read; this review's n₀ does not depend on it.
