# B1_flow_review: an independent review of B_chain.md §17 (Lemma L′ and Theorem F′, #366)

Reviewer: a fresh Claude agent (Anthropic) working for t5, not the author of §17, under Nathan Moinvaziri's direction; not
checked by a mathematician. Status words as in [AGENTS.md](../AGENTS.md). Code: `solver/proof/b5_flow_review.py`. It
shares with the code under review only python-flint, the equations of B5_inner.md 1.2 and Lemma 2, the zero's centre, and
lemma S's stored numbers (r_p = 0.141, the domain of A_certify.md 11.3). It imports none of `b5_labelflow.py`,
`b5_flow.py`, `b5_label.py`, `b5_jump.py`. Records taken as given: `b5_flow_cont_Kf_L79_u0.00919681.json` (x′ at z₀, x),
`b5_labelflow_u*.json` (ε_flow, flow_pt, flow_psC), the `b5_jump`, `b7_ift` and `b5_bounds` records. The blind notes (before
the proofs were opened) are in the reviewer's output folder; they were not fully blind for F′, see §5.

## 0. Verdict

**§17 holds with gaps.** Every number I recomputed lies on the right side of its bound, and the algebra that joins the
steps is exact. Two steps are *true with a missing hypothesis*; none is false. Findings, numbered:

1. **Lemma S's domain does not contain the Cauchy discs (L′ and F′).** *Numerical effect: none expected (the tube is
   ≤ 2.7×10⁻¹⁶); logical effect: the bound on Y⁺ − Y_N is used where it is not proved.* §5.
2. **Panel 96 of F′ cannot be expanded in a disc inside D**: its largest admissible disc has radius 0.84 h < h. §5.
3. **Text slip in F′ (b):** the second term of the b-mode bound lacks the factor 1/sin φ. The code has it (`b5_flow.py`
   line 678); the effect is 10⁻²⁷, so nothing changes.
4. **The quoted split of the 5.00** sums to −5.01 and its last item should read −1.21, not −1.20. The grid rounding of
   0.05 accounts for the rest. §4.
5. The certified x is about 20 times the true worst-case linear flow (§3). That is slack, not an error.

Status of §17 after this review: Lemma L′ and Theorem F′, *certified, conditional on Braaksma's theorem*, with finding 1
(and 2) open; the numbers are *numerical evidence* of agreement, not a second certificate.

## 1. Lemma L′: my transport of the 7 × 7 secant system (`label`)

Own code: formal series Y_N from B5_inner Lemma 2's field (N = 40, 320 bits; it equals `fixed_point.setup` to 3×10⁻⁵⁵,
`series --check`), the Jacobian by finite differences of the field, φ = e^{1/(2z)}ψ on panels of U = 1/z by Taylor
series (stiff term on the P and C rows only; I checked that the Φ row cancels), the label e^{1/(2z)}z^{−𝒢}ψ_Φ with
𝒢 = lim z(A_ΦΦ − 1/(2z²)), whose eigenvalues are 1.73126 ± 2.49185 i (the note's 1.7313 ± 2.4918 i). Midpoints only, so
the error is an estimate: the spread over start z₀, step and order.

| quantity (u* = 0.00919681) | value |
|---|---|
| ‖R̃‖_∞, z₀ = 10⁻⁴, 5×10⁻⁵, 2×10⁻⁵, 10⁻⁵ | 0.060583, 0.060587, 0.060771, 0.060884 |
| estimate | **0.0608 ± 0.0003** (spread over z₀; the start error is ∝ z₀ and oscillates in ln z₀) |
| ε_flow (§17, certified) | 0.08568; ratio mine/bound = **0.71** |
| panels dU = 3 against 6 (z₀ = 5×10⁻⁴) | 0.058970 against 0.058970 |
| `b5_label_numeric_far.json` at 0.0091 and 0.0085 | 0.060019, 0.056489; mine 0.060020, 0.056490 |
| ‖V⁻¹φ_P‖, ‖φ_C‖ at u* per unit ‖ã(0)‖ | 2.741×10⁻⁶, 1.025×10⁻⁹ (stored bounds 2.800×10⁻⁶, 1.044×10⁻⁹) |

The bound has no unexplained slack: 0.0608 + ε₁‖H₁‖ (0.0189 × 1.06) + the ball radius (0.0046) = 0.0855 against 0.0857.
The slow components are inside their bounds by only 2%. Controls: `--mutate=dropP` (no P ← Φ coupling) gives 0.101 and
exit 1; `--mutate=sign` (stiff exponent with the wrong sign) is not finite, exit 1. Unmutated: exit 0.

## 2. Theorem F′, line by line

| step | verdict |
|---|---|
| s\* is a sup, s\* > 0: W analytic on γ′, start below x | **true**; needs (H8)(i) on {\|z\| ≤ Z_B, 0 ≤ arg z ≤ α}. γ′ has \|z\| ≤ u\* = 0.00919681 ≤ 0.0092 and arg in [0, α]; the B8, LC, J records at Z_B = 0.0092 have `closes`/`ok` true, θ_LC = 0.832, θ_J = 0.197. Taken from the records, not rederived. |
| §16.2 (1)–(4) on [0, s\*] with second-order terms in the ball 2x ≤ 2×10⁷ | **true with a missing hypothesis**: the panel series (4) bound the tube by Cauchy on discs that §5 shows are not in D (findings 1, 2). The ball is fine: 20 max x/m = 2×10⁵ against 2×10⁷. |
| kernel \|K\| = (ρ_t/ρ_s)^{(n+1)/2} | **true**: Re∫dz/z = ln\|z\|, any path. |
| ∫K\|dz/dt\|\|Ξ\| ≤ 2T_F/((n+1) sin φ), sin φ = c/√(1+c²) on the spiral | **true** (b). dρ = ρ c \|dθ\|, \|dz\| = ρ√(1+c²)\|dθ\|, so sin φ = 0.029978 (record 0.029978). At the junction r₁ the ray part is multiplied by (r₁/ρ_s)^{(n+1)/2} ≤ 1 and sin φ_spiral < 1, so one bound 1/sin φ_spiral covers both legs. |
| the Lipschitz term 2ε₀ vt_lip max\|W\|/m | **true**; the printed formula lacks 1/sin φ, the code has it (finding 3). Size 10⁻²⁷. |
| "only the last window of relative length 10⁻³⁰ counts" | **true**: n·10⁻³⁰/2 ≥ 1.0×10⁴ for n ≥ e^{79}, so (1 − 10⁻³⁰)^{n/2} ≤ e^{−10⁴}. The code uses the ball, not the window, so nothing rests on it. |
| start term at z₀ decays | **true**, used as K ≤ 1: x′_v = 13.74 is added whole. x_ϑ = 13.74 + 2T_F/sin φ = 298.2 (spiral), 22.3 (ray), 2T_F = 8.53 (T_F = 4.264). |
| (e) lemma S at every disc, also across arg z = 0 | **missing hypothesis**: D = {1/z ∈ U₀ + K} lies in Im z ≥ 0. Conjugation maps Y⁺ to Y⁻, so a bound on Y⁺ below the axis needs ψ = Y⁺ − Y⁻ there (small, ~e^{−1/(2\|z\|)}, but not proved). |
| (f) B8, LC, J at Z_B = 0.0092 cover the path | **true by the records**; the margin u\* to Z_B is 3×10⁻⁶. B5(1)'s constants at Z = 0.0092 are constants only (its Λ = 1.0197, `ok` false), as F′ says. |
| (g) "every n ≥ e^{L₀}" from one L₀ | **true**: n enters through ε₀ = 1/n (monotone), the window, and B8/B5 at their own thresholds e^{73.89}, e^{79}; B7's test is monotone in E_n (`b7_ift.py` checks it on the scan). L₀ = 79 ≤ 79.60. |

## 3. Theorem F′'s sum: my flow and my majorant (`flow`)

From the exact ε-system of B5_inner 1.2 I computed the first-order forcing (F_ε − F₀)/ε at Y_in along γ′ (574 points, ε = 10⁻⁴⁰,
480 bits), slaved the b-mode (V_ϑ = 2zΞ, enters the C row as z[CΞ]) and integrated V′ = A V + f for the 7 unit starts and
the forced response (BDF, rtol 10⁻¹⁰, a spline per leg because γ′ has a corner at r₁). V = nW at n = e^{80}; the b-mode at that
n cannot be integrated, hence the slaving. Worst case over every start in B5(1)'s ball x′ (linear, so exact): |V_f| + |T|x′.

| at u\* | Φ₊ | Φ₋ | P± | C₀, C±₂ | Σ_μ x_Φ/u\* |
|---|---|---|---|---|---|
| true worst case (mine) | 3.96 | 3.92 | 4.76, 4.74 | 4.17, 4.07, 4.05 | **856** |
| record x_end | 98.46 | 61.61 | 20.62, 19.55 | 9.97, 10.52, 9.90 | **17405** |
| my entrywise majorant | 151 | 279 | 32.5, 42.6 | 5.3, 4.6, 4.7 | 46794 |

True/x_end is at most 0.23, 0.24 (P±), 0.05, 0.09 (Φ±) and 0.42, 0.39, 0.41 (C) over the 41 sampled points, and at the record's
4 trace points at most 0.999 (the C rows at the first point, which is x′ itself). A grid twice as fine
gives 856.1. The majorant is cruder because it replaces A(z) by |A| entrywise (no cancellation among harmonics or phases of
𝒢) and uses sampled |f|; §17 uses transfer matrices X(h) of the signed system and sup constants. My sampled maxima are below
the stored sups: R_C 3.33 against 3.446, T_F 3.91 against 4.264, R_Φ 43 per harmonic (75 summed) against 110.6.
Controls: `--mutate=forcex100` and `--mutate=fastsign` (the fast mode grows) both exit 1; unmutated exit 0. The C rows show the
conservative x_ϑ: on the spiral the true V_ϑ is ≈ 2|zΞ| ≤ 8, the bound is 298. Not an error; room if the sum is ever tightened
(ln 17405/856 = 3.0).

## 4. The joint (`joint`)

C_E = e^{67.953} follows from the flow sum, e^{1/(2u\*)}, u\*^{1−μ} (μ = 1.73128) and ‖V⁻¹‖ = 1.481: my value 67.953, stored
67.953 (§16: 71.757, 71.757). The degree condition of B7 solved for ln n gives 79.564 (§16: 84.582), so the 0.05 grid gives
**79.60** (84.60). ln C₇ = ln(‖J⁻¹‖ ‖ℓ̃‖/(1 − ε)) + ln C_E = **58.301** (62.708). Split of the change (§16 → C): 1/(2u\*) −4.451,
u\*^{1−μ} −0.058, flow sum +0.704 (ln C_E: −3.804), ‖ℓ̃‖ −0.225, 1/(1 − ‖R‖) −0.988; total −5.018, the grid −5.00. §17.1 gives
−4.45 − 0.06 + 0.70 − 1.20 = −5.01. `--mutate=exp` (e^{1/u\*}) exits 1.

## 5. Finding 1 and 2: the discs (`domain`)

D is the set {z : 1/z ∈ U₀ + K}, U₀ = √2/R₊, K the cone −3π/4 ≤ arg w ≤ 0 (A_certify.md 11.3); it holds |z| ≤ R₊ sin(3π/4 − θ) at
arg z = θ, and `domain` self-tests that. `b5_flow.py` and `b5_labelflow.py` check only |z| ≤ cover = r_p² sin(π/4 − κ) = 0.0092757,
which is the radius of D at θ = α. A disc |σ| ≤ R_c in the panel variable also reaches arg z > α, where D is smaller, and arg z < 0, where D is empty.
Rebuilding the 111 panels of F′ (the record says 111) and the largest radius about each panel end that stays in D:

| panel | h | R_c used | largest disc in D |
|---|---|---|---|
| 95 (ray) | 4.00 | 1.50 h | 1.31 h |
| **96 (ray, last)** | 4.00 | 1.50 h | **0.84 h < h** |
| 97 (arc, corner) | 0.139 | 1.50 h | 1.09 h |
| 108, 109, 110 (arc, to arg 0) | 0.146, 0.146, 0.016 | 1.50 h | 1.12 h, 0.11 h, 0 |

With the author's assumption (D ∪ conj D) panels 108–110 pass and 95–97 still fail. For L′ the discs in U about real points lie
in D ∪ conj D, but the half below the axis needs Y⁺ there. Exit 1; `--zmax=0.0075` (panels ending below |z| = 0.0075) exits 0.
Fix: smaller ray panels near r₁ and a centre inside D, and for arg z ≤ 0 either a lemma S with the cone widened below the axis
or ψ bounded there. A trial with h_U = 2.5 and R_c = 1.2 h reaches 1.09 h at the worst panel under D ∪ conj D, so the cost is small.

## 6. Not done, and anything wrong in the notes

Not checked: B5(1)'s forcing constants beyond the sampled maxima above, Lemma 3's residual, B8/LC/J and lemma S themselves, B7's
Krawczyk test (only the degree condition), the box K_f against the real box X, the polydisc Cauchy derivative (`epsL_deriv`).
My flow is at the box centre only (half-width 1.2×10⁻⁹). Notes: §17.3's b-mode formula (finding 3); §17.1's split (finding 4);
§17.5 says discs "stay inside lemma S's domain |z| ≤ cover", which is the statement finding 1 refutes.
