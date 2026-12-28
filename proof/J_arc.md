# J-arc as a certified lemma, at one and three harmonics (#364, #366)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/jarc_cert.py`, `jarc_check.py`,
`jarc_runs.sh`, `jarc_controls.sh`; records `jarc_*.json`. python-flint 0.9.0, FLINT 3.6.0, arb at 256 bits (check:
800). Status words as in [AGENTS.md](../AGENTS.md). Every bound is an arb upper bound rounded outward.
## Verdict
- **J-arc is *certified* (computer-assisted)**: M = 1 for n ≥ e^45; M = 3 for n ≥ e^73 over `uniq` and, at ln n = 82,
  over the complex box b = 2×10⁻⁹. **No step failed.** M = 3, ln n = 82: ‖Λ⁻¹‖ ≤ 5.69×10⁻¹⁵, h_H ≤ 1.59×10⁻¹³, |C − I|₁
  ≤ 4.25×10⁻¹⁴ on (1, x₁], Γw ≤ 0.01w, λ₁ ≤ 5.75×10⁻¹⁵. Trusted: `build_dq`, `b8_alg`, `b8m_lc.evaluate`, `lipschitz`,
  `atoms_M`, `la`, `jarc_cert.py`; Lemma F's structural zeros (exactly zero, [J_arc_review.md](J_arc_review.md) 2); §2.
  A second reader found no defect in `jarc_cert.py`, and lists in [J_arc_review.md](J_arc_review.md) A the hypotheses
  that §1 leaves out; for n > n₀ the statement rests on the monotone argument of §6. §3 lists what was replaced: floats,
  the LC flag, |C| ≤ 1.001.
- **Second implementation** (§4), written from B_chain 14 before `build_dq` was read: Γ_{V,S}, Γ_{β,V}, Γ_{β,c},
  Γ_{S,S}, Γ_{c,S}, ‖Λ⁻¹‖, h_H within 0.1 of the certificate's, Γ_{β,S} at 0.154 (bar stated beforehand: 1/20). Sampled,
  a lower estimate; L is covered by the reader's program ([J_arc_review.md](J_arc_review.md) 3).
- **Found:** (1) θ of `b8m3_lcj.py` is not monotone in n (6.3×10⁻⁴ at ln n 45, 4.1×10⁻³ at 60; floored weights): Γw ≤
  0.01w is the statement. (2) Lemma F's dropped entries cannot be enclosed over the box in balls (92); exact arithmetic
  gives zero ([J_arc_review.md](J_arc_review.md) 2). (3) J1_close_M3's ln n = 73 row used an L₀ = 20 record whose ‖Λ⁻¹‖
  is 1.6×10⁹ times the certified one (rerun: J1_close_M3 4). **Controls:** 11 of 11 exit 1 (§7). **Monotone in n:** §6.
## 1. Lemma J-arc(M)
**Data.** M odd; K = 4, κ = 0.3, δ = 0.05, x_F = 20, r₁ = 0.05, x_a = 1.5, γ₀ = 0.3, n₀ = e^{L₀}, n₀^γ₀ > x_F, x₁ =
n^γ₀. Box 𝒫 of p = (A, ω/ω∞, B₃, C₃): M = 1, A and ω within 2×10⁻⁶(1 + i); M = 3, `uniq` (10⁻¹⁰, 10⁻¹⁰, 3.9×10⁻¹¹,
2.5×10⁻¹²) or |Re|, |Im| ≤ b about it. **(LC)** Lemma LC, arc mode: h with P(h) < h and a contraction θ_LC < 1 of T on
𝒦_h (arb), so for p ∈ 𝒫, n ≥ n₀ the gauge-c(1) = 1 solution Y⁺ = Z^K + U⁺ has U⁺ ∈ 𝒦_h on {0 ≤ arg x ≤ α, |x| ≤ x₁}; Y⁻
is its mirror (B3_scope 17.6), same h. **Norm.** m = e^{(n−1)Φ/2}, Φ = ½ln(1 − x⁻²); ρ = (1 + x)²/n; s_S = 1, s_V = s_c
= ρ, s_β = ρ/n + ρ²; N_j(v) = sup_{(1,x₁]}|v_j|₁/(s_jm); w = (I − Γ/θ_w)⁻¹1, θ_w = 0.01, so Γw ≤ θ_w w. **Notation.** v
= U⁺ − U⁻ = (v_V, v_S, v_β, v_c) (v_β of R̂_β), Ψ = Y⁺ − Y⁻, Φ = C⁻¹(xY′ − [xc′P]), P = C⁻¹(V + S), ψ_Φ = Φ⁺ − Φ⁻, **κ
:= C⁺ψ_Φ(x₁)** (the fast part at x₁).

**Conclusion.** (a) v → 0 at 1, N(v) < ∞. (b) v = T₀v + b, b_S(x) = E(x, x₁)Λ⁻¹(x₁)κ the only datum: N_j(v) ≤
(w_j/w_S)‖Λ⁻¹(x₁)‖|κ|₁/((1 − θ_w)m(x₁)). (c) |v_j(x₁)|₁ ≤ (w_j/w_S)s_j(x₁)λ₁|ψ_Φ(x₁)|₁, λ₁ = ‖Λ⁻¹‖(1 + δ_C)/(1 − θ_w),
δ_C = sup|C − I|₁ on (1, x₁]. (d) κ = 0 ⇒ Ψ ≡ 0 on (1, x₁]. The constants are n₀'s and hold for every n ≥ n₀ (§6).
## 2. B_chain 14 with the endpoint at x₁, by hand, every odd M
M enters through ‖Ω‖₁ = M|ω| (largest column sum), the harmonic counts and the atoms; all steps are in ℓ¹ and operator
norms. Λ/x = λ(I + H′), λ = (n − 1)Φ′, (n − 1)H′ = (I − Γ_C)⁻¹η for every M, since D^K = (x² − 1)(I − Γ_C).

| step | B_chain 14 (x\*) | J-arc (x₁) | changes |
|---|---|---|---|
| ℓ_G, ℓ_ĝ, ℓ_Fc; kernel \|E(x,y)\| ≤ e^{−(n−1)(1−h_H)(Φ(y)−Φ(x))}, x < y; ∫₁^x m dy/y ≤ 2(x²−1)m(x)/(n−1); N(Ψ) < ∞ | on 𝒦_h; θ₀, LC 3 | same | no |
| endpoint | x\* in F, label 0 | x₁ = R_out: Λ(v_S + δG) = −Ωv_S + δCΦ⁻ + δ[xc′P] + κ | **yes** |
| fast row | (1+h_H)/(½−h_H) sup ℓ_G s_j + e_j s_j | e_j = sup_F ℓ_G s_j + ‖Λ⁻¹‖(sup_F ℓ_{xc′P}s_j + [j=S]‖Ω‖ + [j=c]\|Φ⁻\|s_c) | sup over F ends at x₁ |
| datum | none | \|b_S\|/m ≤ ‖Λ⁻¹‖\|κ\|/m(x₁), as m(x₁)/m(x) = e^{(n−1)ΔΦ/2}, ΔΦ ≥ 0, ½ > h_H | **new** |
| end | Γw < θw; Ψ = T₀Ψ, so Ψ = 0 | Γw ≤ θ_w w; Ψ = T₀Ψ + b, N_w(Ψ) ≤ N_w(b)/(1−θ_w) | **new** (b)–(d) |

*New steps.* C⁺ψ_Φ = δ(xY′) − δ[xc′P] − δCΦ⁻ and δ(xY′) = Ωv_S + Λu, u = v_S + δG, give u(x₁) = Λ⁻¹[κ − Ωv_S + δCΦ⁻ +
δ[xc′P]]. Backward from x₁, v_S(x) = E(x, x₁)(u − δG)(x₁) − ∫ₓ^{x₁}E(x, y)(Λ/y)δG dy: the κ-term is b_S, the rest T₀v;
|Λ/y| ≤ |λ|(1 + h_H) and ∫|λ|e^{−(n−1)(½−h_H)(Φ(y)−Φ(x))}dy ≤ 1/(½ − h_H) give the S row. Slow rows run forward from 1
with zero data. N_w(T₀v) ≤ θ_wN_w(v) and N(v) < ∞ give (b); (c) is |v_j(x₁)| ≤ s_jmN_j with |κ| ≤ |C⁺||ψ_Φ|; κ = 0 gives
b = 0. ∎ J1 adds its own factor NO (ℓ¹ against sup).
## 3. Bound, midpoint or sample (`b8m3_lcj.py`, `build_dq`, `b8m3_lc.py`, `b8m_lc.py`)
| input | old path | kind | `jarc_cert.py` |
|---|---|---|---|
| h of the LC record | floats read as exact decimals | chosen, any closing h is valid | P(h) < h rechecked in arb |
| LC contraction | the record's `lip` flag | not recomputed | `lipschitz`, `contraction_check` rerun |
| h_H, k_b, ‖Λ⁻¹‖, \|Φ⁻\|, Γ, Γ⁰, ‖Ω‖ | `bsup_r` monomial sups for n ≥ n₀ (e > 0 stops); `arb((M\|ω\|).upper())` | arb upper bounds | kept, outward strings |
| θ, Perron weights; JSON floats | floor 10⁻¹²; midpoints (1 ulp low) | bound for those weights, no spectral radius | J weights, Γw ≤ θ_w w in arb |
| \|C\|, \|C⁻¹\| | assumed ≤ 1.001 | assumption | δ_C = sup_{L,Na,Nb,F}(\|c^K−1\|₁ + h_cw) |
| Lemma F's dropped entries | `centre_zeros`: box centre | identity of the recursion | 5 points; exact in J_arc_review.md 2 |
| `kernel_lc` float branches; Lipschitz floor 10⁻⁵⁰ | each branch bounds \|s²−1\|; floor is an upper bound | none; no sampled maximum is on the path | θ_LC unaffected |
## 4. A second implementation of Γ (`jarc_check.py`)
From B_chain 14, B8_constants 1.2 and 4. Shares python-flint, `b8m_formal.formal` (Z^K, K = 4; residual under my field ≤
2×10⁻¹⁵ at M = 1, 45, 7×10⁻³¹ at M = 3, 82), the box (`b8m3_cert.CENTRE`, radii) and the shapes ρ = (1 + x)²/n (my first
run took x²/n: Γ_{β,S} 4.95 against 3.32). The field is rewritten (= `b8m_model.reduced_rhs` to 4×10⁻⁵¹). ℓ_G, ℓ_ĝ, ℓ_Fc
are ℓ¹ norms of the blocks of G = Λ⁻¹(F_S − xS^K′) − R_S, ĝ = F_β − qF_S − xq′R_S + (n−1)R̂_β, F_c in U = (R_V, R_S,
R̂_β, R_c): central differences at 800 bits at Z^K, 29 x in [1.026, x₁], 9 parameter points; ĝ's O(n) part cancels to ≤
1.2×10⁻²¹ of F_β's (`nocancel`: exit 1). **Stated before the run** (01:11 UTC, REPORT.md): four entries above 1 within
cert/20 ≤ check ≤ cert, the rest ≤ cert; Γ_{V,S} equal to 10⁻⁹ (**missed**: sup |ω| over the box is a corner; 10⁻⁶).

| check ÷ cert | Γ_{V,S} | Γ_{β,V} | Γ_{β,S} | Γ_{β,c} | Γ_{S,S} | Γ_{c,S} | ‖Λ⁻¹‖ | h_H | \|Φ⁻\| |
|---|---|---|---|---|---|---|---|---|---|
| M = 1, 45 | 1.000 | 1.000 | 0.154 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.658 |
| M = 3, 73, 82, 100, b = 2×10⁻⁹ | 1.000 | 1.000 | 0.154 | 0.903 | 1.000 | 1.000 | 1.000 | 1.000 | 0.396 |

Γ_{β,S}'s 3.32 is band Na (θ and X bounded apart); P2b's mpmath run (M = 1, full mode) has the same 0.668 against 3.32
in L.
## 5. Runs (`jarc_runs.sh`; 2 min a row, the Lipschitz rerun)
| row | θ_LC | h_H | ‖Λ⁻¹‖ | \|Φ⁻\| | δ_C | Γ_{V,S} | Γ_{β,V}, Γ_{β,S}, Γ_{β,c} | Γ_{S,S} | λ₁ | Γw/w |
|---|---|---|---|---|---|---|---|---|---|---|
| M = 1, 45 | 0.0483 | 1.72e-7 | 1.523e-8 | 2.21e-6 | 9.9e-8 | 5.940 | 5.084, 3.320, 25.85 | 4.5e-8 | 1.54e-8 | 0.0099999673 |
| M = 3, 73 | 0.0476 | 5.81e-12 | 2.083e-13 | 8.96e-11 | 1.6e-12 | 23.29 | 5.743, 3.750, 32.98 | 2.4e-12 | 2.10e-13 | 0.0099999925 |
| M = 3, 82; b = 2×10⁻⁹ (same) | 0.0476 | 1.59e-13 | 5.690e-15 | 2.45e-12 | 4.2e-14 | 23.29 | same | 6.6e-14 | 5.75e-15 | 0.0099999925 |
| M = 3, 100 | 0.0476 | 1.18e-16 | 4.248e-18 | 1.83e-15 | 3.2e-17 | 23.29 | same | 4.9e-17 | 4.29e-18 | 0.0099999925 |

J weights (w_V, w_β): (595, 3.05×10⁵) at M = 1, J1_lemma 2.2's; (2330, 1.34×10⁶) at M = 3. θ of `b8m3_lcj.py`
reproduces. `j1_close_M3.py close` with the ln n = 73 record: ρ = 0.1510, 0.0391, 0.00498 at u\* = 0.00855, as
J1_close_M3 4.
## 6. Monotone in n
Every term of every bound is c·θ^bX^an^e with e ≤ 0 (`term_sup` stops otherwise); on F the sup uses ρ_max = (1 +
n₀^γ₀)²/n₀, which falls with n (γ₀ < ½), and n/(n − 1) falls. So n₀'s bounds hold for all n ≥ n₀, Γ(n) ≤ Γ(n₀)
entrywise, Γ(n)w ≤ θ_w w with n₀'s weights. P_n(h) < h is Lemma LC's: `b8m3_lc.py monotone` (e-orders ≥ 0; 8 larger n to
ln n₀ + 1000; largest P(h)/h 0.9901) at M = 3, 73, 82 and M = 1, 45. Run with the larger n's geometry and the smaller
n's h (`--hL --compare`, exit 0), ‖Λ⁻¹‖ (n₀'s in brackets): M = 3, 73 → 82, 100: 5.69e-15, 4.25e-18 (2.08e-13); 82 →
100, 120: 4.25e-18, 1.43e-21 (5.69e-15); M = 1, 45 → 60, 80: 3.78e-11, 1.27e-14 (1.52e-8). h_H, δ_C, λ₁ fall alike;
Γ_{β,*} equal; Γw/w ≤ 0.00999997; θ_LC ≤ 0.0477.
## 7. Controls (`jarc_controls.sh`, `jarc_controls.json`: each exits 1, for its stated reason)
`kernel` (decay sign flipped), `Om1` (‖Ω‖ without the factor M: Γ_{V,S} 11.6 against the check's 23.3), `x1past` (x₁ =
n^0.31), `nolip_rec` (record without the contraction), `nolip` (Lipschitz matrix × 10⁹), `lowgamma` (Γ_{β,c}/100),
`noclose` (h/2), `notmono` (n₀ = 82 against 100); the check's `nocancel`, `lowcert` (Γ ÷ 1000), `sign` (selftest).
## 8. Status words (in the files since 2026-12-24)
- **J1_lemma.md** 2.2: "|C|, |C⁻¹| ≤ 1.001, *assumed*" → "|C − I|₁, |C⁻¹ − I|₁ ≤ 1.0×10⁻⁷ on (1, x₁], *certified*
  (J_arc.md 5)"; 2.1: "J-arc(1) is *certified* (J_arc.md); Γ, ‖Λ⁻¹‖ have a sampled second implementation"; 8: "Not done:
  a second implementation of §4"; 7, H1: "J-arc(3) *certified*".
- **J1_close_M3.md** Verdict, 5: "The J-arc claim is *certified* (J_arc.md) at ln n ≥ 73 with its own record (‖Λ⁻¹‖ ≤
  2.08×10⁻¹³, not the L₀ = 20 record's 3.4×10⁻⁴); the ln n = 73 row's d_H1 is to be rerun with it; rows 82 to 100 are
  unchanged."
- **B7_M3.md** row "B8(3), LC(3), J-arc": "certified; J-arc *certified* (J_arc.md; no reader of `jarc_cert.py`)".
  Later: B7_M3.md's row says "2 readers" ([J_arc_review.md](J_arc_review.md), F950).
  **B7_M3_complex.md** 5: "the J-arc is *certified* at b = 2×10⁻⁹". **B3_scope.md** 17.5 H1 and **notes/PROOF_QUEUE.md**
  P2: "J-arc(M) certified (J_arc.md); sampled second implementation".
## 9. Not done, reproduce
Not done: smaller ln n; `build_dq`, `b8_alg`, `b8m_lc.evaluate`, `lipschitz` and `lo_mono` read line by line
([J_arc_review.md](J_arc_review.md) 6). From `solver/proof`: `bash jarc_runs.sh OUT` (25 min), then
`bash jarc_controls.sh OUT OUT/c.json` (8 min).
