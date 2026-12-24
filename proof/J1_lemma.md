# Lemma J1: the jump on the real segment by the inner flow, M = 1 (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. The weights of §2 and all of §§5 and 6 were rederived
by a second reader, §§3(b) and 4 by a third ([J1_review.md](J1_review.md)); there is no second implementation. Status
words as in [AGENTS.md](../AGENTS.md). Code `solver/proof/j1_close.py`, `j1_h2.py`, `j1_planted.py`, `j1_m3.py`, records
`j1_close_M1.json`, `j1_h2_M1.json`, raw `I364-j1-sprite/`. python-flint 0.9.0, arb with outward rounding.

## Verdict

- **Cap at M = 3 (checked first): u\* ≤ 0.008556, not 0.0056 and not 0.0125.** Lemma S on the real box closes at r_p =
  0.110 (0.9982) and fails at 0.1102 (1.0122), 0.1104 (1.0016) and above (`lemma6_sector_M.py --M=3 --k=12 --box=1e-6`).
  With the tube read on the path only (B_chain 17.6) the real segment ends at r_p²/√2 = 0.008556 (D covers ξ ≤ 0.09250).
- **M = 1: Lemma J1 holds at u\* = 0.00919681 for every n ≥ e^{79.55}** (*certified*, computer-assisted; the data term
  of §2 and the secant equation of §4 are new and were derived twice). No exact flow is needed: lemma L's Groenwall
  bound 0.4089 (B_chain 17.1) plus the slow data and ε-parts gives r_tot = 0.4135 at ln n = 79.55, 0.4090 at 100, 0.4089
  in the limit (§6).
- **New in the proof:** the data term of J-arc, slow part at x₁ ≤ 3.1×10⁻⁸|ψ_Φ| (§2); the outer secant equation on [z₁,
  u\*] as lemma L's equation plus B5(1)'s ε-parts, the diagonal one costing 3.2×10⁻³ at 79.55 (§4); a crude bound for W
  on the gap (0.0085, u\*], 9.8×10⁷ against 85 measured (§3).
- **No step fails at M = 1**; the inputs stated and not enclosed are listed in §8. As n falls the ε-part closes only to
  ln n = 56.5 (B5's ℓ scaled linearly in τ below its 73.89, where B5(1) is not certified). J1 gives M = 1 nothing new
  (Lemma J holds there); it is the pilot for M = 3.
- **At M = 3 the first failing step is H2.** B5(1)'s majorant ends at s₀ = 0.00265; the fast mode grows by e^{130} to
  u\* = 0.00855, so the crude gap bound needs ln n ≥ 160 to 179 against 82 to 89 (§7). H5's constants (γ, ℓ) do not
  exist at M = 3.
- **ln n₀(3) at u\* = 0.00855** (`n0_levers.py`, double precision, *numerical evidence*): 82.63 (reading r) and 81.88
  (inv) at f = 1; 88.85 and 88.10 at f = f₁. Before: 168.8 (Lemma J as written), 115.2 (discs, 0.0055). The main
  inequality at M = 3, u\* = 0.00855: r = 0.616, σ_min(I + R̃) = 0.925, ‖(I + R̃)⁻¹‖₂ = 1.081 (`n0_inner.py`).

## 1. The statement

n ≥ n₀, x₁ = n^{0.3}, z₁ = x₁²/n = n^{−0.4}, ε = 1/n, x\*² = n u\*. Y^± are the light-cone-gauge outer solutions (c(1) =
1 on every harmonic; c(0) − c^K(0) =: d, |d|₁ ≤ 3.586×10⁶ n⁻⁵ by `b8m3_lc_arc_M1_L45.json`, inside B8's 10⁷) and Ψ = Y⁺
− Y⁻ on the real segment (1, x\*]. Two coordinates: on (1, x₁] the remainder jump v = (v_V, v_S, v_β, v_c) of B8 (norm N
below); on [z₁, u\*] the state jump ψ = (ψ_P, ψ_Φ, ψ_C, ψ_ϑ) of B5, with P = C⁻¹(V + S), Φ = xP' = C⁻¹(xY' − [xc'P]), C
= c, ϑ = β/((1−ε)z) − [PP]/2, so ψ_P = C⁺⁻¹(v_V + v_S − [v_c P⁻]), ψ_C = v_c, C⁺ψ_Φ = δ(xY') − δ[xc'P] − δC Φ⁻ exactly.
Label: L(ψ) = e^{1/(2z)} z^{−G}ψ_Φ ∈ ℂ², ã := (V z^Λ)⁻¹e^{1/(2z)}ψ_Φ, L = Vã (B_chain 2).

**Lemma J1 (M = 1).** For real p in the box, u\* = 0.00919681 and n ≥ e^{79.55}: if ψ_Φ(u\*) = 0 then Ψ ≡ 0.

*Hypotheses.* **H1** J-arc with data (§2). **H2** |Y^± − Y_in^±| small on [z₁, u\*] (§3). **H3** lemma S's tube on the
real segment: r_p = 0.141, contraction 0.9719, D covers z ≤ 0.01406 ≥ u\*. **H4** r_tot < 1 (§6). **H5** the interface
(§§4, 5). Records: arc LC `b8m3_lc_arc_M1_L45.json`, J-arc `b8m3_lcj_arc_M1_L45.json` (n ≥ e^{45}), B5(1) at Z = 0.0089
(`b5_bounds_k0.3_Z0.0089.json`, λ = 0.9969) and Z = 0.0092 (r_p = 0.141, ℓ, G, R's, vt_lip), lemma L
`b5_labelflow_path_u0.00919681.json` (γ_F 21.34, γ_P 16.22, γ_C 42.62, κ_P 2.544, κ_C 6.463, ∫g = 0.3428).

## 2. H1: Lemma J on (1, x₁] with the arc record, and the slaving

`b8m3_lcj.py --M=1 --outer=arc --L0=45` with the raw record of §9 (rerun here: every number of the stored file bit for
bit): θ = 6.30×10⁻⁴, θ₀ =
5.84×10⁻⁵, ‖Λ⁻¹‖ ≤ 1.523×10⁻⁸, h_H = 1.72×10⁻⁷, backward factor 2.000001; Γ_{V,S} = 5.94, Γ_{β,(V,S,c)} = (5.08, 3.32,
25.9), the rest ≤ 1.5×10⁻⁷. **2.1** v = b + T₀v with T₀ the map of B_chain 14. With the label not zero the endpoint
equation is Λ(v_S + δG)(x₁) = −Ωv_S + δC Φ⁻ + δ[xc'P] + C⁺ψ_Φ(x₁), so b has the one component b_S(x) = E(x,
x₁)Λ⁻¹(x₁)C⁺ψ_Φ(x₁), and |b_S|/m(x) ≤ ‖Λ⁻¹‖|C⁺||ψ_Φ(x₁)|/m(x₁) since
|E(x, x₁)| ≤ e^{−(n−1)(1−h_H)ΔΦ} and m(x₁)/m(x) = e^{(n−1)ΔΦ/2}, with 1/2 > h_H.
**2.2** Weights w = (I − Γ/θ_w)⁻¹·1, θ_w = 0.01, from the stored Γ (V 595, S 1, β 3.05×10⁵, c 1; Γw ≤ θ_w w checked in
arb). Then ‖v‖_w ≤ ‖b‖_w/(1 − θ_w), as N(Ψ) < ∞ (B_chain 14, θ₀ for (1, 1 + δ/2]). At x₁, with s_V = s_c = ρ₁ = (1 +
x₁)²/n, s_β = ρ₁/n + ρ₁²:
|v_j(x₁)| ≤ (w_j/w_S)s_j(x₁)·λ|ψ_Φ|, λ = 2‖Λ⁻¹‖·1.001/(1 − θ_w) = 3.1×10⁻⁸ (2 for ℓ¹ against sup; |C|, |C⁻¹| ≤ 1.001 since C − 1 = O(ρ),
*certified* in J_arc.md 5). With |P⁻|∞ ≤ 2.5422 (P = 2F + O(z), A = 2.5421480475): |ψ_P(z₁)| ≤ c_P|ψ_Φ|, c_P = 3.08×10⁻⁸,
|ψ_C(z₁)| ≤ 4.7×10⁻²²|ψ_Φ|, |ψ_ϑ(z₁)| ≤ 2.4×10⁻⁷|ψ_Φ| (ln n = 79.55). If ψ_Φ(x₁) = 0 then b = 0, N(Ψ) = 0, Ψ ≡ 0 on (1, x₁].

## 3. H2: Y^± on the real segment

Needed: the Jacobian blocks of lemma L are sups over lemma S's η-ball; Y^± = Y_in^± + W^± leave it by W. Their change is
at most L_J·|W|/z with L_J = 2G_max·10/0.01² = 7.1×10⁶ (Cauchy, G_max = 35.27, smallest polydisc radius 0.01), and it
enters the label's equation over another z. With |W| ≤ x_max m ε, ∫_{z₁}^{u\*} L_J|W|/z² dz ≤ L_J x_max ε/z₁, so G₅ =
κ_V L_J x_max ε/z₁ (κ_V = ‖V‖‖V⁻¹‖ = 1.840) = 1.3×10⁷ × (|W|/(m z) ≤ x_max n^{−0.6}). **Size needed:** |W_j|/(m_j z) ≲
3×10⁻⁸ (G₅ < 0.35), or 3×10⁻⁷ on the gap (b) alone; B5's cells assume ≤ 5.5×10⁻⁸ (ρ_W max(ε₀, τ₀)). **(a)** [z₁, s₀], s₀
= Z cos κ = 0.0085025 (Z = 0.0089): B5(1),
|W_j| ≤ x_j m_j/n, x = (P 1511, Φ 3.39×10⁵, C 48.6, ϑ 29.3), so |W|/z ≤ 6×10⁻¹⁶ at ln n = 79.55. The super-solution exists at Z = 0.0090 too (s₀ = 0.008598, x_Φ 9.9×10⁵; λ = 1.0045), not at 0.0091.
**(b)** the gap (s₀, u\*], `j1_h2.py`: the Groenwall estimate of lemma L for W with B5(1)'s data at s₀ and forcing R_Φ =
110.6, R_C = 3.45, T_F = 4.26 (Jacobian sups over the 7 cells with the state widened by pad = 10⁻¹², ∫g = 0.0257):
A_W(u\*) ≤ 0.0283 (data 0.0161, forcing and slow data 0.0115), |W_j|/(ε m_j) ≤ (P 9.8×10³, Φ 9.8×10⁷, C 77, ϑ 38) at
u\*; the pad is met with 3×10⁻²⁵ ≤ 10⁻¹² (bootstrap closes). Cross-check against the actual ε Z¹ of `n0_inner.py` at u\*
= 0.0092 (0.364, 84.7, 3.44): below the bound. Valid for ln n ≥ 79.55 (every term ∝ ε or τ). Three forcing terms are
left out of the bound, ℓ_P|W_P|/z, ℓ_C|W_C|/z and ℓ_ϑ|W_ϑ|/z, each below 10⁻¹³ of R_Φε/z there. `--mutate=pad` (pad
10⁻³⁰): exit 1. The growth over the gap is only e^{4.4} at M = 1.

## 4. The flow on [z₁, u\*]: H5 with its error

The outer jump solves ψ_P' = ψ_Φ/(2z), ψ_Φ' = ψ_Φ/(2z²) + (J_Pψ_P + J_Fψ_Φ + J_Cψ_C)/z + E_Φ, ψ_C' = K_Pψ_P + K_Cψ_C +
E_C, ψ_ϑ' = −(n+1)ψ_ϑ/(2z) + ΔΞ, **exactly**: J, K are lemma L's secant blocks (the inner limit does not
see ϑ, B5 Lemma 2), E_Φ = Δ_ε(Y⁺) − Δ_ε(Y⁻) (Δ_ε = f^ε_Φ − f⁰_Φ), E_C = −ε(inner) + ½(1−ε)([ψ_Cϑ⁺] + [C⁻ψ_ϑ]), ΔΞ the
ϑ-rate difference. **4.1** |E_Φ| ≤ ℓ_F|ψ_Φ|/z² + (ℓ_P|ψ_P| + ℓ_C|ψ_C| + ℓ_ϑ|ψ_ϑ|)/z, ℓ from B5 (Schwarz in τ = ε/z ≤
n^{−0.6}, valid for n ≥ e^{73.89}; ℓ_Φ = 3.9×10⁻¹⁶, ℓ_P = 3.9×10⁻¹⁵, ℓ_C = 7.9×10⁻¹⁴, ℓ_ϑ = 3.9×10⁻¹⁵ at e^{73.89}, ∝
τ). **4.2** Lemma L's proof (B_chain 2.3, part 1) from z₁: ã' = z^{−Λ}V⁻¹(J_F − G)/z V z^Λ ã +
z^{−Λ}V⁻¹e^{1/(2z)}[(J_Pψ_P + J_Cψ_C)/z + E_Φ], with ψ_P = ψ_P(z₁) + ∫ψ_Φ/(2t), ψ_C = U_C ψ_C(z₁) + ∫U_C(K_Pψ_P + E_C),
ψ_ϑ slaved (|ψ_ϑ(z)| ≤ (z₁/z)^{(n+1)/2}|ψ_ϑ(z₁)| + 2vt_lip/(n+1)·sup). With A(z) = sup_{[z₁,z]}|ã|:
|ã(u\*) − ã(z₁)| ≤ (e^G − 1)|ã(z₁)| + D e^G, G = ∫g + G₁ + … + G₆. **4.3** The terms (ln n = 79.55): ∫g = 0.342837 (record, ≥ ∫_{z₁}^{u\*}); G₁ = κ_V·2ℓ_Φ z₁^{−1−δ} = 3.2×10⁻³
(the one that grows as n falls); G₂ (ℓ_P, ℓ_C in the P- and C-terms) 4.5×10⁻¹⁸; G₃ (ϑ → Φ) 1.0×10⁻³²; G₄ (ϑ → C)
3.3×10⁻³¹; G₅ (H2) 2.4×10⁻⁶; G₆ = εG_L (the 1 − ε of the C-row) 10⁻³⁵. **4.4** Nothing at the interface is approximate:
the label at z₁ is ψ_Φ(z₁) itself; what tends to 0 with n is G₁…G₆ and D.

## 5. The slow data at z₁ (17.5 step 3, with real constants)

17.5 sketched slow data of size ≤ ρ₁e^{−1/(4z₁)}, times e^{1/(2u\*)}e^{∫|A|} at the label. H1 gives them proportional to
ψ_Φ(z₁) instead. With |ψ_Φ(z₁)| ≤ ‖V‖z₁^{μ₋}e^{−1/(2z₁)}|ã(z₁)| and §2, the slow term of ã' at t is ≤
‖V⁻¹J_P‖t^{−μ₊−1}e^{1/(2t)}|ψ_P(z₁)| ≤ γ_P‖V⁻¹‖c_P‖V‖z₁^{−1−δ'}e^{−(t−z₁)/(2z₁u\*)}|ã(z₁)| (δ' = μ₊ − μ₋ = 5.2×10⁻⁵),
whose integral over t is ≤ 2u\*·γ_Pκ_V c_P z₁^{−δ'} = 1.7×10⁻⁸. The C-row adds 1.1×10⁻⁹ (ψ_C carries ψ_P's data through
K_P), ϑ 10⁻⁵⁶: D = d|ã(z₁)|, d = 1.81×10⁻⁸. The e^{1/(2t)} amplification is cancelled by the e^{−1/(2z₁)} in ψ_Φ(z₁), so
the slow data cost 10⁻⁸ of the label, not an exponential.

## 6. Close, and the controls

If ψ_Φ(u\*) = 0 then ã(u\*) = 0, so |ã(z₁)| ≤ r_tot|ã(z₁)|, r_tot = e^G − 1 + d e^G < 1 gives ã(z₁) = 0: ψ_Φ(x₁) = 0, §2
gives Ψ ≡ 0 on (1, x₁] and ψ(z₁) = 0, and the linear ODE (regular on [z₁, u\*]) gives Ψ ≡ 0. `j1_close.py` (exit 0):

| ln n | G₁ | G₅ | c_P | d | r_tot |
|---|---|---|---|---|---|
| 79.55 | 3.2×10⁻³ | 2.4×10⁻⁶ | 3.1×10⁻⁸ | 1.8×10⁻⁸ | 0.41346 |
| 90 | 4.0×10⁻⁴ | 4.5×10⁻⁹ | 3.1×10⁻⁸ | 1.8×10⁻⁸ | 0.40950 |
| 100 | 5.4×10⁻⁵ | 1.1×10⁻¹¹ | 3.1×10⁻⁸ | 1.8×10⁻⁸ | 0.40902 |
| 200, 500 | 1.1×10⁻¹³, 10⁻³⁹ | 10⁻³⁷, 10⁻¹¹⁵ | 3.1×10⁻⁸ | 1.8×10⁻⁸ | 0.40894 |

Constants and sources: ∫g, γ, κ, μ, ‖V‖, ‖V⁻¹‖ lemma L's record; ℓ, G_max, vt_lip B5(1) at Z = 0.0092; x_max (9.85×10⁷)
§3; Γ, ‖Λ⁻¹‖ J-arc; P bound §2 (assumed), C bound J_arc.md 5. The ± in every row is an arb enclosure of the formulas,
not a spread over choices. **Controls** (exit 1 = caught): `j1_close.py --mutate=eps` (ℓ_Φ×10⁶), `slow` (c×10¹²), `linv`
(‖Λ⁻¹‖×10¹⁰), `zlow` (z₁ = n^{−0.5}): 1, 1, 1, 1. **Planted** (`j1_planted.py`, exit 0): a scalar system of the same
shape with the constants of M = 1 and a jump of ψ_Φ(z₁) ≠ 0 whose label vanishes at u\* (slow data c_P* = −30.87 per
unit ψ_Φ). The argument's bound there is 13.7 ≥ 1: it does not prove it zero. With the real slow data (10⁻⁸) the
integrated change is 0.3554 against the bound 0.3606. `--mutate=slow100` (slow rate ÷100): exit 1. A pure fast solution
cannot have a vanishing label (the flow is invertible); only slow data can, which is what §5 bounds.

## 7. M = 3: what carries over

| hypothesis | status at M = 3, u\* = 0.00855 |
|---|---|
| H1 | arc LC(3) certified (ln n ≥ 14.3, B3_scope 16); J-arc(3) *certified* from ln n = 73, with the data term ([J_arc.md](J_arc.md)) |
| H3 | lemma S(3): u\* ≤ 0.008556 (cap above); the old discs cap 0.0056 is gone |
| H4 | exact flow, double precision: r = 0.616, σ_min(I + R̃) = 0.925 (`n0_inner.py`). Groenwall's value is 2.83 > 1 (sampled, [J1_M3.md](J1_M3.md) 4), 4.6 × the flow's |
| H2 | closes by paths to real targets, *numerical evidence* ([J1_M3.md](J1_M3.md) 1, 2), and in ball arithmetic at ln n = 82 with 4 targets, by two programs ([J1_h2_M3_cert.md](J1_h2_M3_cert.md), [J1_h2_M3_second.md](J1_h2_M3_second.md)), given the first one's section 5, which also names the missing step: that W exists all along the path. On the real axis alone it fails: B5(1)'s majorant Z_max(3) = 0.0027738, s₀ = 0.00265; x' = e^{137} to e^{146}·ε (`j1_m3.py`), pad met only for ln n ≥ 160 (pad 5.5×10⁻⁸) or 171 (10⁻¹²), 168 to 179 at the certified x_Φ |
| H5 | closes with the exact flow at ln n ≥ 69 to 74, *numerical evidence* ([J1_flow_M3.md](J1_flow_M3.md)) |

`j1_m3.py` reproduces M = 1's x' = 9.85×10⁷ to 0.02 %; `--mutate=exponent` exit 1. The levers:
`n0_levers.py levers --M=3 --terms --rscale=r|inv --f1=1|501.8 --b8floor=64.97 --margin_cal` on
`n0_inner.py --M=3 --ustar=0.0085,0.00855` (raw `I364-j1-sprite/lev_*`): ln n₀(3) = 82.63, 81.88 (f = 1), 88.85, 88.10
(f = f₁). So J1 would take ln n₀(3) from 168.8 to about 82 to 89 if H2 and H5 were certified at M = 3 by a path argument
(F′ on a real target) instead of forward Gronwall. *Conjecture.*

## 8. Where it differs from other notes, and what is not done

- B3_scope 17.5: H3's M = 3 cap is 0.008556 (path-only tube), not 0.0056 and not "0.0125 is outside"; its step (3) sizes
  (e^{−7×10¹⁰}) are replaced by §5; H5 is §§2, 4; H2 "stops at 0.0089" is Z, the real edge is 0.0085025.
- B_chain 17.1: u\* = 0.00919681 is above B5(1)'s real edge 0.0085 (F′ covers the endpoint only); §3(b) covers the real
  segment.
- §§3(b) and 4 were derived again independently ([J1_review.md](J1_review.md)): both hold, with G₅ as corrected there.
- Not done: a second implementation of §4; the harmonic-count factors are stated, not enclosed (|C|, |C⁻¹| ≤ 1.001 is
  *certified* since: |C − I|₁ ≤ 1.0×10⁻⁷, J_arc.md 5); M = 3 certificates; H2 by a path argument.

## 9. Reproduce

From `solver/proof/`, with the raw-data repository beside this one (`git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../choptuik-large-d-raw`):
```
python3 j1_h2.py --json=j1_h2_M1.json; python3 j1_close.py --json=j1_close_M1.json; python3 j1_planted.py; python3 j1_m3.py   # exit 0 each
python3 j1_close.py --mutate=eps; python3 j1_planted.py --mutate=slow100; python3 j1_h2.py --mutate=pad; python3 j1_m3.py --mutate=exponent   # exit 1 each
python3 b8m3_lcj.py --M=1 --outer=arc --L0=45 --log=../../../choptuik-large-d-raw/I364-sprite/lcj/jarc/arc45_m1.jsonl          # theta 6.299e-4
python3 lemma6_sector_M.py --M=3 --rp=0.110 --k=12 --box=1e-6                                  # 0.9982; 0.1102: 1.0122
python3 n0_inner.py --M=3 --ustar=0.0085,0.00855 --out=$OUT/inner_M3_u0.0085.json            # 3 min
```
