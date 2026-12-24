# J-arc review (#364, #366): independent reader of the certificate

(Draft. Step 1 below was written before J_arc.md, jarc_cert.py or jarc_check.py were opened. The verdict goes first
in the final text.)

## Step 1. Lemma J moved from x* to x_1 = n^0.3, by hand, general odd M

Source: B_chain 14, B3_scope 17.3, B8_constants 1.2 and 4. Notation: v = Ψ_out = R⁺ − R⁻ on (1, x_1],
‖Ω‖ = M|ω|, λ = (n−1)Φ′, Φ = ½ln(1 − x⁻²), h = sup‖H′‖ over (1, x_1].

**Endpoint equation.** Y = V + S, so δ(xY′) = Ωv_S + Λ(v_S + δG). The fast part at x_1 is u_1 := Λ(v_S + δG)(x_1).
- Datum = fast part: u_1 = 0, so v_S(x_1) = −δG(x_1), and e_j = ℓ_{G,j}(x_1)s_j(x_1) (no Λ⁻¹ term).
- Datum = label at x_1: u_1 = −Ωv_S + δCΦ⁻ + δ[xc′P], so v_S(x_1) = −δG(x_1) + Λ⁻¹u_1 and e_j gains ‖Λ⁻¹(x_1)‖
  times (‖Ω‖ for S; |Φ⁻| and |P| for c). Here ‖Λ⁻¹(x_1)‖ ≈ (x_1² − 1)/((n−1)(1−h)) ≈ n^{−0.4}/(1−h),
  1.7×10⁻⁸ at ln n = 45 (at x*: u*, 9.5×10⁻³). Only the endpoint terms shrink; nothing else in Γ depends on x*.

**Fast row.** x v_S′ = Λ(v_S + δG), backward from x_1 with weight m = e^{(n−1)Φ/2}:
‖E(x,y)‖ ≤ e^{−(n−1)(1−h)(Φ(y)−Φ(x))} for x < y, so
∫ₓ^{x_1} ‖E‖ ‖Λ/y‖ |δG| dy ≤ (1+h)/(½−h) · sup(ℓ_{G,j}s_j) · s_j m(x) N_j. At h = 0.108 the factor is 2.826.

**Slow rows, forward from 1, zero data.** ∫₁ˣ m dy/y ≤ 2(x²−1)m(x)/(n−1) gives, with s_V = s_c = ρ = X²/n,
Γ_{V,S} = 2M|ω|n/(n−1), Γ_{c,j} = 2n/(n−1) sup(ℓ_{F_c,j}s_j), Γ_{β,j} = sup(ℓ_{ĝ,j}s_j/s_β)/(n−1). These do not
depend on the endpoint. M enters only through ‖Ω‖ (and the size of ℓ).

**Conclusion.** N(T₀v) ≤ Γ N(v) with the same Γ as at x*, its sup taken over (1, x_1] ⊂ (1, x*]. A Perron weight with
θ < 1 gives Ψ_out = T₀Ψ_out = 0 when N(Ψ_out) < ∞ (Neumann series on (1, 1+δ/2], as in B_chain 14).

**What the move needs, and B_chain 14 does not give it:**
1. LC's class 𝒦_h on the whole segment (1, n^0.3], so Lemma LC in arc mode (outer radius n^γ), not at R′_n; M = 1's
   certified n₀ = e^73.89 is for the fixed-radius mode.
2. Lemma D for the segment's end: ρ(x_1) = (1 + n^0.3)²/n decreases in n (true for γ < ½), and every sup over F is a
   sum c X^a θ^b n^e, e ≤ 0, so a bound at n₀ holds for every n ≥ n₀. That must be shown for ℓ_G, ℓ_ĝ, ℓ_Fc, h and
   ‖Λ⁻¹‖ together with the lower bounds of the inverses, not only for the stored LC constants.
3. x_1 ≥ x_F = 20, i.e. n ≥ e^9.98, so that the F band is the last band.
4. The datum is a vector of M+1 complex numbers (odd harmonics): the endpoint system is square and Λ(x_1) invertible.
5. The Ψ_out → 0 at x = 1 (H-LC) and N(Ψ_out) < ∞ on the whole segment, as before.
6. Ψ_out is not claimed zero on (x_1, x*]. Whoever uses "fast part at x_1" must match the inner solution at x_1.
