# A_all_modes_disc: a growing mode with a small radius of convergence has the full radius (#361, P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Two readers: Theorem 1's argument was
written before this note and is checked here; Theorems 1 and 2 with Lemma 3 were then derived again by hand by the
author of that argument, who found no error. Nobody outside the project has read it. Code
`solver/inner_conv/mode_disc_check.py`, tables `data/mode_disc_constants.csv`, `data/mode_disc_test.csv`,
`data/mode_disc_finite.csv`. Notation of [A_all_modes.md](A_all_modes.md) 1; 𝒜(r) is the space of A_all.md 2 with ‖f‖_r
= Σ|f_{j,μ}| r^j.

**Verdict.**
- At D = ∞, for every r > 0, h ∈ 𝒜(r) with h = K(λ)h and Re λ > −0.1 lies in 𝒜(ρ) (Theorem 1, *proved*; both parities,
  chains and the weights of step 5 included; constants for both solutions in section 2). Gap G1 closes for every mode
  analytic at u = 0. The first version of the argument needed four repairs of wording (1.4).
- Uncounted at D = ∞: modes smooth but not analytic at u = 0 (section 3); a harmonic of the free equation has
  coefficients growing like 2^j (j−1)!.
- At finite D the condition is e‖c‖_r² < r with q(r) < 1 (Theorem 2, *proved*): the disc |u| < r contains the cone. In
  float64 the least r is 1.044, 1.007, 1.0003 times the far edge of the cone at D = 200, 1000, 10⁵. From the certified
  numbers every r in (e m², ρ] serves, e m² ≤ 0.01166 at D ≥ 200 (section 4).
- Theorem M gains: its count in 𝒜_ρ counts every mode analytic in |u| < e m², not one analytic only along the real axis
  through the cone (4.4).

## 1. D = ∞
**1.1 Constants.** For 0 < r ≤ ρ, Y, c, W, G lie in 𝒜(r) with ‖·‖_r ≤ ‖·‖_ρ. Let Re λ ≥ σ = −0.1, any Im λ. Then
‖fg‖_r ≤ ‖f‖_r‖g‖_r; ‖If‖_r ≤ (r/2)‖f‖_r for I = ½∫₀^u; B_λ (u^{j+1} ↦ 2(j+1)/(2j+2+λ+iμω) u^j, u⁰ ↦ 0) has
‖B_λ‖_r ≤ β/r, β = 2/(2+σ) = 20/19, because |2j+2+λ+iμω| ≥ 2j+2+σ for every μ; and |A_λ| ≤ 1/(2j+1+σ), and
≤ 1/(|μ|ω − |Im λ|) when |μ|ω > |Im λ|.

*Poles.* A_λ has a pole at (j, μ) only if λ = −(2j+1) − iμω, B_λ only if λ = −(2j+2) − iμω: both need Re λ ≤ −1. So for
Re λ > −1 there is none, for odd μ, even μ and μ = 0 (even h): the real part alone keeps each denominator off 0, and
K(λ) is analytic. The bracket Nh = G I(Yh) + c B_λ(W I(Yh) + ch) has norm on 𝒜(r) at most C(r) = (r/2)‖G‖_r‖Y‖_r +
(β/r)‖c‖_r((r/2)‖W‖_r‖Y‖_r + ‖c‖_r), and K = A_λN. C(ρ) is the bound of A_all_modes.md 2 ("to the right"); C(r) is
finite for every r > 0 and ≥ β‖c‖_r²/r.

**1.2 Head and tail.** The head is j ≤ J, |μ| ≤ M; P_t projects on the rest. On an output in the tail either 2j+1+Re λ ≥
2J+3+σ, or |μ| ≥ M+1 and |μω+Im λ| ≥ Mω for |Im λ| ≤ ω (the strip that holds every mode once; otherwise (M+1)ω − |Im
λ|). So for s = r and s = ρ: ‖K_tt‖_s ≤ C(s)/min(2J+3+σ, Mω) < 1, K_tt = P_tKP_t, for J, M large enough, the same for
both s. Since C(r) ≥ β‖c‖²/r, J ≈ C(r)/2 grows like 1/r: "every r > 0" means a growing head.

**Theorem 1** (*proved*). Let Re λ > −0.1, 0 < r ≤ ρ, h ∈ 𝒜(r), h = K(λ)h. Then h ∈ 𝒜(ρ). *Proof.* Take J, M for r and
ρ. The head h_h = (1−P_t)h has finitely many coefficients, so it is in 𝒜(ρ); so is K_th h_h = P_tKh_h, since K is
bounded on 𝒜(ρ). As ‖K_tt‖_ρ < 1, t = K_tt t + K_th h_h has a solution t̃ ∈ 𝒜(ρ). By 𝒜(ρ) ⊂ 𝒜(r) it is a solution in
𝒜(r), the same formula. The tail h_t of h solves it too, and ‖K_tt‖_r < 1 makes the solution in 𝒜(r) unique. So h_t = t̃
∈ 𝒜(ρ). ∎

**1.3 Chains and weights** (*proved*). *Chains:* a link v_k = (h_k, k_k) of (𝓛−λ)v_k = v_{k−1} solves h_k = Kh_k + A(s₁
+ c(2T+2+λ+ω∂_θ)^{-1}s₂), the sources linear in v_{k−1}; the inverse maps 𝒜(ρ) to itself, norm ≤ 1/(2+σ). If v_{k−1} ∈
𝒜(ρ) the source is, Theorem 1's proof gives h_k ∈ 𝒜(ρ), and induction runs from a mode v_0. *Weights:* with ‖f‖_{r,s} =
Σ|f_{j,μ}| r^j (1+|μ|)^s, s < 0, and 1+|ν| ≤ (1+|μ|)(1+|μ−ν|), ‖fg‖_{r,s} ≤ ‖f‖_{r,|s|}‖g‖_{r,s}; the fields have finite
‖·‖_{r,|s|} (Lemma 1 of A_all.md), so the proof is unchanged. A gains 1/(|μ|ω − |Im λ|), so Kh ∈ 𝒜^{s+1} and a mode in
𝒜^s(ρ) is in 𝒜^0(ρ). So it suffices that |h_{j,μ}| ≤ C(1+|μ|)^p r′^{−j} for every r′ < r: true with p = 0 for a mode
analytic in (t, r) near the closed segment r = 0 of a period (Cauchy), and for u ↦ h(u,·) analytic into H^s(S¹), s > ½.

**1.4 Repairs to the first version of the argument** (no result changes). (1) The tail bound has |λ| where Re λ is
needed for j and |Im λ| for μ. (2) J and M depend on r (J ≈ C(r)/2). (3) Uniqueness in step 3 is in 𝒜(r) only; the other
formal solutions (section 3) lie in no 𝒜(r), which is what the theorem uses. (4) Step 5 needs Peetre's inequality and
the fields' norm in the weight.

## 2. The numbers at D = ∞
Float64 fields of `inf130.json` (first solution, ρ = 41/1024, ω = 3.8221359; the center of `mode_cert.py`, copy in
~/in361, since raw I361-modes was absent) and `centre_36_m131.json` (second, ρ = 1/36, ω = 4.1999262). J, M are the
least integers with max(C(r), C(ρ))/min(2J+2.9, Mω) < 1; the last two columns are C(s)/min at s = r, ρ.

| solution | r/ρ | ‖Y‖ | ‖c‖ | ‖W‖ | ‖G‖ | C(r) | J | M | at r | at ρ |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1 | 12.895 | 1.5367 | 13.232 | 94.327 | 224.4 | 111 | 59 | 0.998 | 0.998 |
| 1 | 1/2 | 8.059 | 1.1881 | 7.797 | 42.033 | 116.9 | 111 | 59 | 0.520 | 0.998 |
| 1 | 1/8 | 6.214 | 1.0392 | 6.136 | 28.257 | 248.4 | 123 | 65 | 0.9999 | 0.903 |
| 2 | 1 | 19.856 | 1.6998 | 19.591 | 187.31 | 509.2 | 254 | 122 | 0.997 | 0.997 |
| 2 | 1/2 | 11.369 | 1.2373 | 10.705 | 69.162 | 200.7 | 254 | 122 | 0.393 | 0.997 |
| 2 | 1/8 | 8.607 | 1.0495 | 8.453 | 44.866 | 374.8 | 254 | 122 | 0.734 | 0.997 |

The heads exceed the certificates' (J = 60) because C(r) is the crude norm of the whole bracket. `test` applies K to
unit columns of a truncated system (j ≤ J+100, |μ| ≤ M+60; *numerical evidence*; 18 sampled columns, outputs below j−1
zeroed: the operator cannot reach them and FFT noise there swamps (r/ρ)^j; the CSV has every number). The exact modes λ
= 1, h = G and λ = 0, h = ∂_θY give |Kh − h|/|h| ≤ 4×10⁻¹⁴. The largest bracket column is 0.17 to 0.86 of C(r) (214.7 of
248.4 at r = ρ/8 for solution 1), the largest tail column 0.16 to 0.81 of the bound C a ≥ 0.997. The iteration T ←
P_tK(h_h + T) for h = G has a mode tail of 4×10⁻¹¹ with the table's head, under the noise. With J = 12, M = 13 it
reaches the mode to 3×10⁻¹⁰ (24 steps, 1) and 8×10⁻¹⁰ (58 steps, 2), in 𝒜(r) and 𝒜(ρ) alike: a head under the bound, so
the rate is its own.

## 3. What stays uncounted at D = ∞
The cone of the limit equations is the center u = 0 (4.1), so "analytic through the cone" is "analytic at u = 0", and by
Theorem 1 that has the full radius. Left: modes C^∞ up to u = 0 with a divergent Taylor series.

**One harmonic of the free equation** (Y = 0, c = 1, K = A_λB_λ). With a = λ+iμω,

```math
h_{j+1} = \frac{(2j+1+a)(2j+2+a)}{2(j+1)}\,h_j,\qquad
h_j = h_0\,\frac{2^j(\tfrac{1+a}{2})_j(1+\tfrac a2)_j}{j!} \sim h_0\,\frac{2^j (j-1)!\,j^{a+1/2}}{\Gamma(\tfrac{1+a}{2})\Gamma(1+\tfrac a2)} .
```

So |h_j| ~ 2^j (j−1)! j^{Re λ+1/2}: radius 0, Gevrey order 1, for every harmonic and Re λ > −1 (no Gamma pole). `free`
checks the closed form (10⁻⁶⁰ at j = 600), the asymptote (within O(|a|²/j)) and that K with Y = 0, c = 1 gives the
recursion. The equation 2h′ = (2u∂_u+2+a)(2u∂_u+1+a)h has a rank-1 irregular point at 0: one solution is flat
(e^{−1/(2u)} times a power), the other has this series, the positive axis is its Stokes line and its lateral Borel sums
are C^∞ at 0⁺ (standard, not re-derived). In the full equation h_{j+1} follows from h_{≤j} (c₀ = 1), so h_{0,·} fixes a
formal solution for every λ, divergent in general; the convergent ones are Theorem 1's finite set.

**Remaining question.** For Re λ > −0.1, is every solution of the linearized equations at D = ∞ that is C^∞ in u up to
u = 0 with u-derivatives bounded in θ, and whose Taylor series solves h = K(λ)h, the sum of a convergent series? For the
free equation, no; only the coupling to Y and c in θ could make it yes. Not closed here.

## 4. Finite D
**4.1 The cone.** In the (Y, Z) block of A_all.md 1 (E and c enter below the highest order) the symbol has rows
(2τ+ωk, −2eτc), (−2τc, u(2τ+ωk)), τ dual to T = u∂_u, k to ∂_θ: det = u(2τ+ωk)² − 4ec²τ². Its null curves obey
ωx′ = x ∓ c, u = ex², the rays of A_all_spacetime_review.md, Lemma C. A surface u = const is characteristic where the
coefficient of τ², 4(u − ec²), vanishes: u = ec², at the extremes of x_h (there x_h = c). At e = 0 the
symbol is u(2τ+ωk)²: the cone is the center. `symbol` checks this with sympy (`--mutate=sign` exit 1).

**4.2 The operator** (A_all_modes_box.md 1): h = A_{λ,e}(G I d + c z), z = B_λ(W I d + ch), d = H(Y₁h + Z₁z + R₁d),
A_{λ,e} = (1+e(2j+1))/(2j+1+λ+iμω), Y₁ = (1+e₁uE)Y, Z₁ = eu(1+e₁uE)Z, R₁ = e₁u(P−2E), H = 1/(1+e₁(2j+2)) on power j.
With norms at s: q = ½β‖Z₁‖‖W‖ + ‖R₁‖, d₀ = (‖Y₁‖ + β‖Z₁‖‖c‖/s)/(1−q), β_g = ½(β‖c‖‖W‖ + s‖G‖).

**Lemma 3** (high powers, *proved*). If q(s) < 1, every column (j, μ), j > J, of K(λ, e) has norm in 𝒜(s) at most

κ_J(s) = (e + (1−eσ)/(2J+1+σ)) (β_J‖c‖_s²/s + d₀β_g/(J+2)), β_J = max(1, (2J+2)/(2J+2+σ)).

*Proof.* For h = u^je^{iμθ}, d has powers ≥ j (Y₁h does; Z₁, R₁ carry a factor u), so ‖Id‖_s ≤ (s/2)‖d‖_s/(j+1), and
‖d‖_s ≤ d₀‖h‖_s (Z₁B(ch) gives β‖Z₁‖‖c‖/s in d₀). The output has powers ≥ j−1 ≥ J, where (1+e(2p+1))/(2p+1+σ) falls with
p to its value at J. The term cB(ch) has no gain. ∎ As J → ∞, κ_J → e‖c‖_s²/s: B acts as 1/u on high powers, A_{λ,e}
tends to e, and the terms with E (d₀) lose their 1/J.

**Lemma 4** (high harmonics, *proved*). For fixed e, J and s < ρ the columns (j, μ), j ≤ J, tend to norm 0 as |μ| → ∞.
*Proof.* By Lemma H′ of A_all_spacetime_review.md the fields have finite norm with weights e^{σ′|μ|}y^j (σ′ > 0, y > 1,
ys ≤ ρ₁) and q < 1 in them, so Op of A_all.md 6 is finite. Paths with harmonic shift ≥ s₀ weigh ≤ e^{−σ′s₀}Op_{σ′}; the
others end where |A_{λ,e}| ≤ 1/x + e min(1, (2p+1)/x), x ≈ (|μ|−s₀)ω, p ≤ J + (power rise), and Σ (rise)·weight ≤
Op_y/(e ln y). Take s₀ = |μ|/2; at s = ρ use ρ₁. ∎

**Theorem 2** (*proved*). Let e ∈ (0,1), (Y, ω) a real zero with fields in 𝒜(ρ₁), ρ₁ > ρ, 0 < r ≤ ρ, Re λ > −0.1.
Suppose q(s) < 1 and e‖c‖_s² < s for s = r and s = ρ. Then every h ∈ 𝒜(r) with h = K(λ, e)h is in 𝒜(ρ), and so is every
link of a chain. *Proof.* κ_J(s) → e‖c‖_s²/s < 1: take J with κ_J(s) < 1 for both s (Lemma 3), then M by Lemma 4. The ℓ¹
operator norm is the largest column, so ‖K_tt‖_s < 1 for s = r, ρ, and the proof of Theorem 1 applies. ∎

*The disc contains the cone.* For each θ, f(u) = u − ec(u,θ)² has f(0) = −e < 0 and f(r) > r − e‖c‖_r² > 0, so u = ec²
has a root in (0, r): the extremes of the cone lie in the disc.

**4.3 Numbers** (`finite`: float64 `conv.py` states, 17 harmonics, 46 powers, radius 0.05; *numerical evidence*, error
the state's, about 10⁻⁸ in c). The cone is the periodic solution of ωx′ = x − c(ex², θ) found backward in θ, u_h =
ex_h². r_∞ is the least r with e‖c‖_r²/r < 1, q < 1 (e‖c²‖_r/r moves it by < 3×10⁻³ relative). e m² is certified
(A_finite_D.md 6, data/cone_range.csv box 4 at e = 1/198).

| D | e | cone u_h, least to largest | r_∞ | r_∞/largest u_h | J needed at r = 2 × largest u_h | e m² | ρ/(e m²) |
|---|---|---|---|---|---|---|---|
| 200 | 5.0505×10⁻³ | 5.217 to 5.263×10⁻³ | 5.495×10⁻³ | 1.044 | 130 | 1.1660×10⁻² | 3.43 |
| 1000 | 1.0020×10⁻³ | 1.0086 to 1.0103×10⁻³ | 1.0174×10⁻³ | 1.007 | 522 | 2.353×10⁻³ | 17.0 |
| 10⁵ | 1.0000×10⁻⁵ | 1.00009 to 1.00010×10⁻⁵ | 1.0004×10⁻⁵ | 1.0003 | 50 021 | 2.362×10⁻⁵ | 1695 |

At D = 200, ‖c‖_{r_∞} = 1.043, q = 0.003, d₀ = 6.5. The certified e m² is 2.2 times the cone because m bounds ‖c‖ at the
radius ρ. As ‖c‖_r ≤ ‖c‖_ρ ≤ m and q(r) ≤ q(ρ) < 0.95, the certified numbers give Theorem 2's conditions for every r in
(e m², ρ] at every D ≥ 200. The bound q(ρ) < 0.95 follows from the refusal at 0.9 in `cone_range.py`, times 20/19
([A_all_q_ball.md](A_all_q_ball.md) 6). J grows like 1/e: (e + 1/(2J))C(r) < 1 needs 2J > 1/(1/C − e). `columns` tests
Lemma 3 on K(1) of `mode_pilot.py` (block j ≤ 44, |μ| ≤ 9, columns j > 20, r = 1.045e times 1, 2, 4; rows above 44 not
counted): largest 5.703, 3.084, 1.816 against bounds 6.107, 3.351, 2.076 at D = 200; 23.29, 11.83, 6.098 against 24.77,
12.60, 6.518 at D = 1000.

**4.4 Theorem M** (A_all_spacetime_review.md 5). Gained: the modes counted in 𝒜_ρ (D = ∞: A_all_modes.md and, for
solution 2, A_all_modes_cut.md 15; D ≥ 10026/13: A_all_modes_box.md) are all the modes whose series at u = 0 has radius
≥ e m² (1.2×10⁻³ at D ≥ 2002, 0.0117 at D ≥ 200). Not gained: (a) a mode analytic at u = 0 and along the real axis
through the cone, with a complex singularity nearer to 0 than r_∞ (item 6 of A_all_spacetime_review.md 7, narrowed to
this; excluded since for D ≥ 10026/13: [A_all_modes_smooth.md](A_all_modes_smooth.md) and Theorem E of
[A_all_modes_energy.md](A_all_modes_energy.md) show that a C^∞ mode there is one of the counted ones); (b) modes smooth
but not analytic at D = ∞ (section 3), neither counted nor excluded; (c) non-spherical modes; (d) a value of N₁ (given
since: every real D ≥ 10026/13, A_all_modes_box.md).

## 5. Commands and controls
From `solver/inner_conv`. `ST` holds `st_17_46_D.npz` from `conv.py zero first 46 0.05 3,7,13,17 --out=inf17.npz` and
`conv.py go inf17.npz 17:46:0.05:D --out=st` (D = 200, 1000, 100000; at D = 200 Δ = 1.6950887525, the certified value).

    mode_disc_check.py all inf130.json centre_36_m131.json ST --out=data    # 5 minutes; exit 0 when every exit is as listed

Exit 0: `constants`, `test` (each solution), `free`, `symbol`, `finite`, `columns` (D = 200, 1000). Exit 1, each:
`test --mutate=bpower` (B's norm βr for β/r: bracket column 52.4 > C = 24.7 at r = ρ, 212.8 > 0.4 at ρ/8), `halfi` (I
without ½), `noW` (no W I(Yh)), `smallJ` (J/4, C a = 3.9); `columns --mutate=noe` (A without e);
`free --mutate=exponent`; `symbol --mutate=sign`.

Not done: Lemma 4 gives no M; J, M are for the crude C(r); the finite-D states are float64.
