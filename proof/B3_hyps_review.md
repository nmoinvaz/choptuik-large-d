# B3_hyps_review: independent review of the hypotheses H4, H7, H8, H9, H10 of Theorem B(3) (#364)

Reviewer: a Claude agent (Sonnet 5.5) for t5, not the author of [B3_hyps.md](B3_hyps.md); not checked by a
mathematician. Status words as in [AGENTS.md](../AGENTS.md). Code `solver/proof/b3_hyps_review.py` (`sigma`, `intlemma`,
`n0`, `b7new`, `descent`, `sym`), run on a copy of the records of `I364-b3chain-sprite` and `I364-b7m3-rev-sprite`.
python-flint 0.9.0, FLINT 3.6.0. I wrote my forecast, my proof of (N) and my σ program before comparing with the note's.

## 0. Verdict

**No step of B3_hyps.md is wrong in a way that moves a number. Three rows may say *proved* or *certified*; two say it
with a named condition.** Findings are ranked: wrong step / gap / wording (§1).

| row | may say | what I did | condition left |
|---|---|---|---|
| H9 | *proved* | own states, second symmetry, the real axis (§4) | H1; B3_scope 17.6 (`b8m3_sigma.py`) |
| H10 | *proved*; σ_min *certified* | own σ, own inverse, own t-cover (§3) | ε_L, m_∂, ℓ̃ (their records) |
| H8 | *certified* | ψ_P, ψ_C, A and the sum rebuilt; integral lemma (§5) | χ, ρ_P, ρ_C only from the author's program |
| H4 | A2 *certified*; A4 *certified* at 14 n | factor 1.04 rebuilt; δ_Φ at 10 more n (§5) | δ_Φ falls between the n tested: *argued* |
| H7 | (S1) *certified*; (N) *proved* by hand | my proof, ten-line argument (§2) | LC(3) uniqueness above ln n = 20: *argued* |

**Theorem B(3), as far as the records now carry it** (*conditional*). *Assumes* H1 (Braaksma, cited), H2, H3, H5, H6,
H11 as B3_chain.md §1 states them, LC(3)'s uniqueness for every real n ≥ e¹⁵ (certified at ln n = 15, 20; monotone
argument above), and the four items of §2 that are by hand. *Chain:* u\* = 0.00855, path targets 0.0033, 0.0048, u\*,
anchor Z = 0.0026, pad 10⁻¹². *Statement:* for every real n ≥ e^{101.2} exactly one p_n in X(3) solves the outer
selection condition at D = n + 2 with three harmonics, and |p_n − p\*|_∞ ≤ e^{77.3}/n. Existence is the degree step (ln
n₀ = 101.17 by my formula, 101.18 by the exact-constant scan), uniqueness Krawczyk with κ ≤ 1.0001 (100.18).
B3_chain.md's 102.5 and e^{77.55} are B7's row-sum test, which drops the flow's tail (B7_M3_review.md 3).

## 1. Findings, ranked

| # | kind | where | finding |
|---|---|---|---|
| 1 | gap | B3_hyps §3 (N), last line | Y⁺(√(nz)) lives on \|z\| ≤ n^−0.4 (arc mode, γ = 0.3), not on the arc \|z\| = s₀. The data W_arc(θ; n, p) is the flow of Lemma C′ from there; its continuity in n is ODE continuity, not B8's. Add one sentence (diff in §8) |
| 2 | gap | §3 (N), the limit | "a limit is a solution in the closed class" needs the topology and the closing of R_c(1) = 0. The class's derivative bounds D0(h) (in L \|xR_S′\| ≤ h_Sp n w, b8m_lc.py) give equicontinuity at x = 1 on a compact n-interval; the note does not say it |
| 3 | gap | §3 (N), uniqueness | B3_scope 16.1 certifies the contraction at ln n = 15 and 20 only; above, "argued, not rerun". Every (N) step at n ∈ [e¹⁰⁰, e¹⁸⁵] uses it. Rerun `b8m3_lc.py lip` at ln n = 100, 185 to close it. Closed later: [LC3_uniq.md](LC3_uniq.md) |
| 4 | gap | J10 `region` (j1_close_M3.py 757–760) | cells stop at g(θ₂), the smallest outer radius of the slice: a sliver of width c(θ₂−θ₁)g at the spiral is untiled. Stage 3's `domain_ratio` is 0.9879, the true maximum 0.9993 (θ = 0). `s1`'s tiling reaches g(θ₁) and covers it: no verdict moves |
| 5 | wording | §3 table | ln n₁ = 71.72, 127.33, 185.03 are `s1 --nth=96 --nr=6`; plain `s1` (48 × 3) gives 71.78, 127.62, 186.01. Round up (71.8, 127.4, 185.1). The descent needs n₁ < ∞ only |
| 6 | wording | §5 | ∫₀ᶻe^{−1/2t}tᵠdt ≤ 2z^{q+2}e^{−1/2z} is true exactly for q + 2 ≥ 0 (substitute s = 1/t). The chain has q = Re λ_j − 1 ≥ 1.2176 (and μ₋ + 1 > 0, B_chain 2.3). State it |
| 7 | wording | §6 row 2 | it pairs the tail in μ and σ with ℓ̃ without the tail (6.55×10⁻⁶): 101.541. With the tail's 6.91×10⁻⁶ it is 101.595 |
| 8 | wording | §6, last line; B3_chain §1 | Krawczyk at the new L: 100.18 (scan), 100.35 (B7). "H4 A2, A4 nobody" and the "one reader" rows are out of date |

No wrong step. The forecast (forecast.md): I put (N) first and H8's integral lemma second. (N) gave findings 1 to 3; the
lemma holds for the exponents used (6). Not seen: any error in H10.

## 2. H7: my proof of (N), and the ten lines of (M)

**(N), mine.** Fix real n ∈ [n_a, n_b] ⊂ [e¹⁵, ∞), p in `uniq` (half-widths 10⁻¹⁰, 10⁻¹⁰, 3.9×10⁻¹¹, 2.5×10⁻¹²: X(3)'s
hull). (i) U(n, p) ∈ 𝒦_h with one h for all n ≥ e¹⁵ and Z = Z^K + U the centre-regular solution with c(1) = 1 (B3_scope
16.1); d = c(0) − c^K(0) is part of U. (ii) Take n_k → n. U_k are bounded by h·w on {\|x\| ≤ n_b^γ, 0 ≤ arg x ≤ α} ∪ L,
and have derivative bounds D0(h) (in L, \|xR_S′\| ≤ h_Sp n_k w). Arzelà–Ascoli on compacta gives a subsequence
converging locally uniformly. (iii) The limit solves the integral form of the ODE at n (coefficients rational in n),
keeps the bounds, is continuous up to x = 1 with R_c(1) = 0 (the derivative bound is uniform), so lies in 𝒦_h at n. (iv)
Uniqueness there makes the whole sequence converge: d(n, p) and Y⁺(x; n, p) are continuous. (v) Outside \|z\| = n^−0.4
the continuation to \|z\| = s₀ is the flow of the outer ODE along rays (Lemma C′, every n ≥ e⁶⁶): continuous in (θ, n,
p) by dependence on parameters on a fixed compact path that stays in the open set where the field is analytic (\|C −
1\|₁ + radius < ½ on the cells, rays exist by goodness). D_n = {\|x\| ≤ n^γ, 0 ≤ arg x ≤ π/4 + κ/2} minus the half disc
\|x − 1\| < δ/2: a sector minus a half disc on its edge, connected and simply connected, and F is analytic on it (C, x²
− C² invertible by B8). n is real throughout: the recursion divisor 2k + n − 1 ≠ 0, B8 for every n ≥ e¹⁵, LC for every
real n ≥ e¹⁵ (`monotone 15`). **The note's proof is the same route; it differs in (ii) to (iii) (one sentence) and (v)
(absent).** Findings 1 to 3.

**(M) at n ≥ e¹⁰⁰ in ten lines** (`descent`, exit 0; records in `I364-b3chain-sprite/run`):
1. Stages t = 0.0033, 0.0048, 0.00855 with c = 0.01, 0.01, 0.2339; Z = 0.0026, s₀ = Z cos 0.3
   (`b7_M3_h2_chain_Tustar.json`).
2. R₁ ⊂ R₂ ⊂ R₃: g_i(θ) increases with i on [0, α] (D3). Stage i's real bridge reads stage i − 1 at the same n.
3. R_i ⊂ D(r_p = 0.110): max g/edge 0.5737, 0.8345, 0.9993 (D4; `s1` tiling, 576 cells); \|C − 1\|₁ + radius < ½ there.
4. Arc (B5(1)(3): `b8m3_h8` δ ≤ δ_ref, A4): ln(bound/half ball) = −82.3 at e¹⁰⁰, ∝ 1/n
   (`j1_close_M3_region_Tustar_L100.json`).
5. γ′_i (F′ peaks, `j1_close_M3_peak.json`, `b7_M3_peak_far.json`): −79.8, −78.7, −72.8 at e¹⁰⁰, ∝ 1/n.
6. Real [s₀, t_i] (H2 chain, pad 10⁻¹²): −22.3; need/pad 0.873, 0.170, 0.135 at e¹⁰⁰, ∝ 1/n against a fixed pad.
7. Stage 1: ln n₁ = 71.7 < 100, so steps 0, 1, 5 of B1_ustar_M.md give (M) for every n ≥ e¹⁰⁰ without (N).
8. Stages 2, 3: (S1) makes every n ≥ n₁ good; T = {n ∈ [e¹⁰⁰, n₁]: [n, n₁] good} contains n₁.
9. T is open below (B < r/2 strictly, rays continuous in n by (N)) and closed (limit rays stay in the ball, maximum
   principle on W_{jμ}/m_j holomorphic on int R_i, continuous on R_i). So every n ≥ e¹⁰⁰ is good.
10. (M): γ′ and [s₀, u\*] end at one value. The boundary bounds of 4 to 6 hold for every n ≥ e¹⁰⁰ (A4 at 14 n up to
    e⁴⁰⁰, 10 mine).

**Does the descent need more than continuity?** Only (N) and n₁ < ∞: step 9 uses neither the size of n₁ nor G. (S1) at
every n ≥ n₁: the bound is (x_B + c_f)e^G/n with n-free G, and the b-mode row improves with n. Every other link's range
reaches e¹⁸⁵ and beyond: chain rows hold from ln n = 100 by terms ∝ n^−1 or n^−0.2, LC from 15, (H8)(ii) from 66, J-arc
from 73 (monotone argument, J_arc.md 6). The links are *certified* at the stated n; the extension to larger n is the
same monotone argument as the chain's.

## 3. H10: the degree step

My own program (`sigma`; exit 0, `--mutate=entry|gap|norm|planted`: 1, 1, 1, 1). Signs mine: x = k₊ ∈ ℂ², k = (−x̄₂,
−x̄₁, x₁, x₂), L_t x = [(I + tM_f)k]₊ as a real 4 × 4 matrix. The identity needed beside §1: antisymmetric matrices X
(X[−a, −b] = conj X[a, b]) form a real space containing I, so (I + tM_T) and (I + tM_f) preserve antisymmetry for every
real t (S1: 1.96×10⁻¹⁴). The homotopy has t in both factors and in VẼ; at t = 0 it is k₊ (degree ±1, A(3)'s simple
zero).

| quantity | author | mine |
|---|---|---|
| σ_min, balls, semi-axis sum of the inverse | 0.81309 (complex 4×4 inverse, t a ball, 200 pieces) | 0.81191 (real 4×4 inverse at the midpoint + Neumann step ‖N‖ = 0.7586, 200 pieces) |
| σ_min, true norm, float64, 801 t | 0.81412 | 0.81412 at t = 1; σ_t falls from 1 |
| t-cover | 200 balls arb(mid, rad) from doubles | no gap (S4: exact test of lower ≤ previous upper) |
| planted | brute force on 4 maps, gap 1.5×10⁻² | support function = brute force + Nelder–Mead, 2.6×10⁻⁸ (S0) |
| ln n₀, degree, new ℓ̃ with the tail | 101.163 | 101.165 (σ 0.81191); 101.162 (true norm) |

The slow-start term 6.3×10⁻⁴ is a relative error of the label (a bound times ‖V‖‖V⁻¹‖), so it is subtracted from (1 −
μ)σ, not added: right. Its effect on ln n₀ is 0.001. Shared with the author: the flow record (`raw_mid`, `raw_rad`),
ε_L, m_∂, ℓ̃. **Not a gap:** the semi-axis sum is only an upper bound of ‖L_t⁻¹‖ (B3_hyps §2); it is on the safe side.

## 4. H9: the reflection

`sym` (exit 0; `--mutate=noreflect|evensign|entry`: 1, 1, 1). Eight new complex states, f_0 and f_ε: f(σY, z̄) = σf(Y,
z) to 1.9×10⁻³⁷ (Y1); the second symmetry (−P, −Φ, C, ϑ) holds to 1.4×10⁻³⁷ (Y2), so the equations do not fix σ and the
formal series does, as the note says. **Hidden choices:** (a) z^{−𝒢} commutes with σ only for real z: at z = 0.003 the
relative commutator of σ with z^{−𝒢} is 9×10⁻¹⁵, at z = 0.003e^{0.5i} it is 1.0 (Y3, Y4). The label lives on the real
axis (k = lim e^{1/2z}z^{−𝒢}ψ_Φ, L_{u\*}), so the branch is the real one. (b) ψ = Y⁺ − σY⁺ needs only boundary values of
Y⁺ on the real axis: γ′ is never reflected. (c) The tail factor's symmetry comes from uniqueness of the Volterra
solution, as the note says. (d) Anchor: k is the limit z → 0⁺ on the real axis, as in B_chain 2.2. Nothing hidden.

## 5. H4 and H8

`intlemma` (exit 0; `--mutate=qlow|q`: 1, 1). Integral lemma: the ratio ∫/(2z^{q+2}e^{−1/2z}) ≤ 1 for q ∈ [−2, 5], z ∈
[10⁻⁴, 5] (largest 1.000000); it fails for q < −2 (the mutation). The chain's q = Re λ_j − 1 = 1.2176 and the factor ½
of dt/(2t) cancels the 2. It holds on all of (0, u\*]. My ∫₀^{u\*}g = 1.5418, A = 4.6729, ψ_P ≤ 5.7184×10⁻³², ψ_C ≤
2.1112×10⁻³⁵ per unit label equal the author's to 6 digits (own V from the generator at A(3)'s centre; shared: the sups
γ, κ of `j1_close_M3_seg`). ℓ̃ = ℓ̃₀(1 + ‖R̃‖) + rest reproduces: ν = 3: 4.132×10⁻⁶ (flow), 4.490×10⁻⁶ (tail); rest/ℓ̃₀
= 0.25 to 0.29. **Not rederived:** ℓ̃₀, ρ_P, ρ_C, χ (the author's program with Lemma P's χ; the Q2 algebra check is
theirs). A2: the factor 1.039 uses the order (p, v, c) of the weights in `lemma6_sector_M3_rp0.1_1e-6.json`; with p and
v swapped it is 0.36, so any order closes 10⁶. A4: δ_Φ at ln n = 66, 67, 68, 69, 71, 76, 90, 120, 200, 400: 198.82,
195.66, 193.08, 190.96, 187.81, 183.75, 181.54, 181.395, 181.395, 181.395; δ_C = 3.727, δ_ϑ = 7.455, δ_P < 6×10⁻⁹: all ≤
δ_ref, nonincreasing.

## 6. The test at the new constants (7a, 7b)

Copy of `I364-b3chain-sprite/run` with `kframe_V_ref_M3.json` from `I364-b7m3-rev-sprite`; commands in `b3_chain.sh`
(B7_final, RV3), `b7new` for B7 with new ℓ̃ (`--selftest` reproduces 102.5, 100.7, 77.5504; `--mutate=L10`: 1).

| test | ℓ̃ (ν = 1, 3) | Krawczyk | degree | ln C₇ |
|---|---|---|---|---|
| B7 as stored (row sum, flow only) | 2.569, 6.553 ×10⁻⁶ | 100.7 | **102.5** | 77.550 |
| B7, new ℓ̃ flow only | 1.549, 4.132 | 100.25 | 102.05 | 77.089 |
| B7, new ℓ̃ with the tail | 1.681, 4.490 | 100.35 | 102.15 | 77.172 |
| RV3 as stored (σ 0.8059, tail, rows 0.2956, 0.7586) | 2.569, 6.553 | 100.59 | **101.55** | 77.656 |
| RV3, new ℓ̃ flow only | 1.549, 4.132 | 100.10 | 101.09 | 77.195 |
| RV3, new ℓ̃ with the tail | 1.681, 4.490 | 100.18 | **101.18** | 77.278 |
| formula, own σ = 0.81191, Δ = 6.3×10⁻⁴ | 1.681, 4.490 | – | 101.165 | – |

Grid 0.01 for RV3, 0.05 for B7; ± is the grid step. B7 as coded is the row-sum test; RV3's σ is B7_M3_review's grid-100
value, below mine, so its thresholds are on the safe side. **Which link stops ln n₀ from going below 100:** the degree
step at 101.2, then Krawczyk at 100.2, then H2's chain, which is recorded at ln n = 100 (need/pad 0.873; ∝ e^{−ln n}
gives 99.9) with region (M), J4 to J11 and the descent's boundary rows also at 100. The rest is certified from ln n =
100.

## 7. Controls

Mine, each exit 1: `sigma --mutate=entry|gap|norm|planted`, `intlemma --mutate=qlow|q`, `n0 --mutate=sigma|tail`,
`descent --mutate=scale|n1`, `sym --mutate=noreflect|evensign|entry`, `b7new --selftest --mutate=L10`. The author's ten
mutations also exit 1 (reran: `sym` ×3, `sigma` ×2, `ell`, `delta` ×2, `s1` ×2). The author's five commands exit 0.
**Not done:** a second program for (S1) (the planted linear flow covers one ray); LC(3)'s contraction above ln n = 20;
χ, ρ_P, ρ_C by my own code; a ball θ-maximum for σ; H1.

## 8. Proposed diffs

Three hunks, in REPORT.md in full: B3_hyps §3 (the closing sentence of (N): equicontinuity, W_arc from Lemma C′,
uniqueness certified at ln n = 15, 20); §5 (the lemma's q + 2 ≥ 0); B3_chain §1 (rows H4, H7 to H10; theorem at ln n₀ =
101.2, ln C₇ = 77.3) and §3, §5 (102.5 → 101.2, Krawczyk 100.2).
