# B1_ustar_M: item (M) of B1_ustar by continuity in n and the maximum principle (#366)

Written by Claude (Anthropic, Sonnet 5.5) for t5, under Nathan Moinvaziri's direction; not checked by a mathematician. I
am not the author of [B1_ustar.md](B1_ustar.md) or of [B1_ustar_review.md](B1_ustar_review.md). Status words as in
[AGENTS.md](../AGENTS.md). Code `solver/proof/b1_ustar_M.py` (record `b1_ustar_M.json`) and `b1_ustar_M_routes.py` (§6);
raw files in `I366-ustar-M-sprite/` (t5 copies them). python-flint 0.9.0, mpmath 1.3.0.

## 0. Verdict

**(M) holds for chains A, B, C (and D) and every real n ≥ e^{L₀}, for real p in K_f. Status: *conditional* on (N) and
(S1) of §2, both by hand and standard, not reviewed; every number is a record's.** No step of t5's idea fails. The proof
is a continuity argument in n whose strict improvement comes from the maximum principle; no flow is recomputed.
- It needs the real-segment bound H2 as an input. It does not need (M) there, so it is not circular (§4, item 4).
- t5's "all three at most e^{-47} of the ball" is true for chain A only. The largest boundary maximum is the real
  segment's (H2): e^{-47.6}, e^{-35.1}, e^{-29.4}, e^{-57.1} of the ball for A, B, C, D (§5). The margin is ample, but
  the number is not e^{-47}.
- The numerical test (§6): the end values along five routes agree to RESULT, and the two controls differ by CONTROLS.
- What changes in B1_ustar.md: §7.

## 1. Statement

R_out = {s₀ ≤ |z| ≤ g(θ), 0 ≤ θ = arg z ≤ α}, g(θ) = u\*e^{-cθ}, α = π/2 + κ, κ = 0.3, s₀ = Z cos κ with Z = 0.0089. Its
boundary is the arc |z| = s₀, the ray arg z = α from s₀ to r₁ and the spiral g (γ′ outside |z| = s₀) and the real
segment [s₀, u\*]. In log-polar coordinates w = ln z it is the convex polygon {0 ≤ Im w ≤ α, ln s₀ ≤ Re w ≤ ln u\* − c
Im w}. W = Y⁺ − Y_in in the state (P, Φ, C, ϑ) of B5_inner.md 1.2, M = 1: ten complex numbers (odd harmonics ±1; even 0,
±2).

**Theorem (M).** Chain X ∈ {A, B, C, D} (u\*, c, r₁, L₀ of B1_ustar.md §0), real n ≥ e^{L₀}, p ∈ K_f real. Y⁺ continues
from the arc to an analytic function on the interior of R_out, continuous on R_out, with |W_{j,μ}| ≤ B_j m_j/n there
(B_j of §5, m_Φ =
|z|, else 1). So γ′ and [s₀, u\*] end at one value Y⁺(u\*). *Proof:* §3.

## 2. What is used (each with its source line; the code reads the records)

| | hypothesis | source | status |
|---|---|---|---|
| B | B5(1) on the arc: \|W_j\| ≤ x_j m_j/n on 𝒲⁺(Z_e), Z_e = Z cos κ, **every** n ≥ e^{L₀}, the same x; the arc lies in 𝓜⁺ ⊂ 𝒲⁺ | B5_inner.md 381–393, 258–259; `b1_ustar_X_b5x.json` (Z = 0.0089, r_p 0.14, λ < 1) | certified |
| F | F′: n\|W_j\| ≤ 2x_j ≤ XBALL = 2×10⁷ (m_j) on γ′, every n ≥ e^{L₀}, p ∈ K_f; Lemma C: start only | B_chain.md 1268–1283, B1_ustar.md 65–71; `flow_Kf` | certified |
| H | H2: \|W_j\|/(ε m_j) ≤ x_new_j on [s₀, u\*] from B5(1) at s₀ (real axis, so inside 𝒲⁺) by Groenwall; pad 10⁻¹² (C: 10⁻⁹); valid for every ln n ≥ L₀ ("every term ∝ ε or τ") | J1_lemma.md 69–78; `j1_h2` | certified |
| D | R_out ⊂ D, Y_in analytic in int D, continuous on D; D = {ρ ≤ r_p² sin(θ + π/4)} | A_certify.md 1167–1180; B_chain.md 1327 | geometry certified here; analyticity is lemma S's |
| A | the field is analytic and bounded on the polydisc ball (P 0.2, Φ/z 2, C 0.01, ϑ 0.2) about Y_in(z) for **every** z ∈ R_out | `b5_bounds.run` unchanged over 192 cells that tile R_out (`b1_ustar_M.json`, key cells) | certified |
| N | (N) Y⁺(x; n) is continuous in (x, n): it is the centre-regular solution of the ODE of B8 1.2, whose coefficients are rational in n, with data at x = 0 fixed by c(0) = c^K(0) (polynomial in 1/n); unique; B8 continues it to all of 𝒟_n for every n ≥ e^{62} | B8_constants.md 41, 56–61, 120, 140; B_chain.md 68–80 (Lemma D′, fixed edge, every n ≥ n₀); B5_inner.md 346 | by hand, standard |
| S1 | (S1) there are n₁ and a constant G (finite, not computed) with: for n ≥ n₁ the solution continued along each ray from the arc stays in half the ball | §3 step 1 | by hand, qualitative |

The model has finitely many harmonics, so no Banach space is needed: the maximum principle is applied to each scalar
W_{j,μ}/m_j, a modulus of an analytic function (m_Φ = z is analytic and nonzero on R_out). A bound in l¹ or sup norm
over harmonics implies each scalar bound. Real n: every hypothesis above is stated "for every n ≥ …" (monotone in n by
B8's Lemma D, B5's superposition, ε ∝ 1/n in H2); none uses an integer n or an n-dependent harmonic count (M = 1 is
fixed).

## 3. Proof

0. *Sweep.* For n and θ ∈ [0, α] let W(·; θ) be the solution of the exact outer ODE along the ray from s₀e^{iθ} with
   data W_arc(θ) = (Y⁺ − Y_in)(s₀e^{iθ}) (B). Call n *good* if for every θ the ray solution exists to |z| = g(θ), stays
   in half the ball, and the half-ball condition holds. For good n, W is holomorphic in w on int R_out: with w = ln z, s
   = Re w − ln s₀, λ = i θ the function W(s, λ) solves ∂_s W = F̃(s + ln s₀ + λ, W) with data W_arc(λ), which solves the
   same ODE in w, so ∂_λW − ∂_sW solves the variational equation with zero data and vanishes. W is continuous on R_out
   (Y_in is continuous on D; the field is continuous in z). It is single valued: it is defined by the rays. By
   compactness (the values lie in a compact set of the field's domain, A) the rays continue a little past g(θ), so W is
   holomorphic near every boundary point with Im z > 0.
1. *Large n (S1).* Along a ray ρ ↦ ρe^{iθ}, ρ ≥ s₀, |z| does not decrease, so the b-mode kernel (ρ_t/ρ)^{(n+1)/2} ≤ 1
   and ∫ ≤ 2ρ sup|·|/(n+1) (B5_inner.md Lemma 5); the P, Φ, C rows form a regular ODE with n-independent Jacobian on
   R_out (A; the ε-part ℓ_j ∝ ε/|z|, B5_inner.md 4). Groenwall in the radial variable gives n|W| ≤ (x_B + c_f)e^{G} with
   G the integral of the Jacobian norm over the longest ray (the stiff Φ term alone contributes (1/s₀ − 1/ρ)/2 ≤ 59); G
   is finite, independent of n. So half the ball holds for n ≥ n₁ = (x_B + c_f)e^{G}/(r/2). I do not compute G (a guess
   from lemma L's γ's: G ≈ 90, n₁ ≈ e^{130}).
2. *Boundary.* For good n and p ∈ K_f: on the arc W is B's; on the ray and spiral W|γ′ solves the ODE along γ′ with the
   data of F′ (the ray and its start are inside 𝒲⁺, where B holds), so by uniqueness it is F′'s continuation: n|W_j| ≤
   XBALL m_j. On [s₀, u\*] W is the ray θ = 0, which is H's function. All three bounds are independent of n ∈ [n₀, ∞)
   except for the factor 1/n.
3. *Maximum principle.* W_{j,μ}/m_j is holomorphic in int R_out, continuous on R_out (the real segment is boundary:
   continuity is enough). So |W_{j,μ}|/m_j ≤ max of the three boundary maxima = B_j/n < half the ball radius r_j (§5).
   The improvement is strict.
4. *Continuity in n.* Let T = {n ∈ [n₀, n₁] : every n′ ∈ [n, n₁] is good}. n₁ ∈ T (step 1). *Open from below:* for n
   good, W ≤ B < r/2 on R_out; the ray family is compact, the field is continuous in (z, Y, n), and the data W_arc(θ; n)
   are continuous in (θ, n) by (N); so for n′ near n all rays exist with W ≤ r/2 (continuous dependence of ODE solutions
   on parameters along a compact family). *Closed:* if n_k ↓ n_c, each n_k is good, so W ≤ B on R_out by step 3. The ray
   solutions at n_c exist as long as they stay in the ball and are limits of those at n_k, so they satisfy W ≤ B ≤ r/2
   on their existence interval and extend to g(θ): n_c is good. So T = [n₀, n₁], and every n ≥ e^{L₀} is good. ∎ (No
   Montel is needed: the sweep gives analyticity, and the limit is a limit of rays.)
5. *(M).* u\* = g(0) is a point of R_out: the corner of the ray θ = 0 and the spiral. The single function W has one
   value there, the end of γ′ (step 2) and the end of [s₀, u\*] (step 2).

## 4. The checks t5 asked for, one by one

1. *Real n.* Every source above says "for every n ≥ e^{L₀}" (B 384–389; F′ "n ≥ e^{L₀}", B_chain 1270; H "ln n ≥ L₀",
   J1_lemma 76; B8 41, 56); the code asserts the same L₀ in the path, H2, B5(1) and start records. (H8)(i): analytic in
   (F, ω); in n via (N).
2. *Norm.* F′ and H2 bound each scalar, so no norm is needed (§2). F′ bounds |W| on all of γ′ by the bootstrap ball 2x ≤
   XBALL, not only at u\* (the nodes' maximum is 4×10⁴ to 5×10⁵ against 10⁶ allowed, `crude_max_x`). H2's x_new is the
   sup of the segment (A_W is a running supremum). Neither is monotone in n; both are ∝ ε times a constant, so they only
   fall as n rises.
3. *Geometry.* γ′ crosses |z| = s₀ on the ray: z₀ = 0.002 < s₀ = 0.0085025 < r₁ = 0.00888 (A, B, C, D: r₁ − s₀ =
   3.8×10⁻⁴). The arc 0 ≤ θ ≤ α lies in 𝓜⁺ (B 391): |z| = Z cos κ exactly, Z = 0.0089 ≤ R₊ sin(π/4 − κ) = 0.009145 (r_p
   0.14). R_out ⊂ D: the largest ρ/(r_p² sin(θ + π/4)) over R_out is 0.9851 to 0.9853 (r_p = 0.139, ball arithmetic,
   2000 slices), the corner 0.769, 0.878, 0.951, 0.680. D's real axis is its edge (Im 1/z ≤ 0): Y_in is only continuous
   there, and the proof asks nothing more (step 3).
4. *Circularity.* H starts from B at s₀ on the real axis and bounds the real-axis continuation by Groenwall: no analytic
   region, no (M). F′ starts from B at |z| = 0.0020936 and runs on γ′ (Lemma C): no (M). Lemma C's continuation is the
   sweep's ray/spiral (step 2). *The one place that looks circular:* step 2 equates W on γ′ with F′'s function only for
   good n, which is why the continuity argument runs over n, not over R_out.
5. *Weights.* z^Λ, e^{1/(2z)} and V are in the labels ã of lemma L and the kernels of the proofs (J1_lemma 36–37,
   90–93), not in W's ODE, whose coefficients are rational in (z, state, ε) (B5_inner.md 1.2). R_out is simply
   connected, avoids 0, has arg ≤ 1.871 < π.
6. *Complex p.* Krawczyk and the p-derivative use F′ and B5(2)/B7 on K_f and the box; F′ is its own continuation (Lemma
   C, analytic in (z, p)). They need (M) only at the p where J1 is applied (the real p_n); (M) is proved for every real
   p ∈ K_f. I did not prove it for complex p (H is real-axis).

## 5. Numbers (`python3 b1_ustar_M.py`; exit 0; `--mutate=ball|domain|arc`: exit 1, 1, 1)

ln of (boundary maximum ε₀x_j / ball radius r_j) at n = e^{L₀}; the worst component of each piece (P, Φ, C or ϑ); ball
radii r = (0.2, 2, 0.01, 0.2) with m_Φ = |z|. Half the ball is e^{-0.69}.

| chain | u\*, c, L₀ | arc (B5(1)) | γ′ (F′, XBALL) | real [s₀, u\*] (H2) | max R_out/D | cells G_max, R_Φ |
|---|---|---|---|---|---|---|
| D | 0.00929296, 0.0243, 78.5 | −66.3 (Φ) | −57.1 (C) | −60.0 (Φ) | 0.9851 | 28.8, 51.2 |
| A | 0.01050625, 0.0899, 73 | −60.8 (Φ) | −51.6 (C) | **−47.6** (Φ) | 0.9851 | 28.9, 54.3 |
| B | 0.01199025, 0.1605, 67 | −54.8 (Φ) | −45.6 (C) | **−35.1** (Φ) | 0.9852 | 29.5, 97.2 |
| C | 0.012996, 0.2036, 65 | −52.6 (Φ) | −43.6 (C) | **−29.4** (Φ) | 0.9853 | 30.3, 169.0 |

The ball radii are those of `b5_bounds.cell_eps_part`. The cells' G_max is finite: the field is analytic on the ball at
every point of R_out. The ± here is an arb enclosure of the product, not a spread. The mutations: `ball` (radii 0.9 of
the largest maximum), `domain` (u\* = 1.02 r_p²/√2), `arc` (s₀ = 1.05 Z cos κ) each exit 1.

## 6. The numerical test (not a proof; `b1_ustar_M_routes.py`, forecast in `forecast.md` before the run)

NUMERIC

## 7. What it changes in B1_ustar.md and its review

- §0 verdict and the "conditional on" list: drop "(M)"; add (N) and (S1). §2 "Open (M)" becomes a pointer here. A, B, C
  keep "conditional" only on Claim 1's inputs, Lemma C, the split of G5, J1_lemma §8 and these two.
- Review §2: the budget table (growth 17 to 20 against 47 to 55) is not what limits: step 1 takes n₁ so large that the
  crude growth is harmless. "(M) needs a bound on W along every spiral" is replaced by the bound on three boundary
  pieces; the loop gain is never needed.
- Review row "A, B, C beat D by 5.5, 11.4, 13.5 only through (M)": unchanged, now through (M) + N + S1.

## 8. If time is left (not started)

*Best u\**: (M) does not move the optimum. The limits are lemma S (real edge r_p²/√2 = 0.013662 at r_p = 0.139; corner
ratio 0.951 at C), F′'s R_Φ (169 at C against 54 at A) and H2's pad (10⁻⁹ at C: |W|/z grows e^{1.5} per 5×10⁻⁴ of u\*,
so 10⁻⁸ would hold to about 0.0136). The slope of ln n₀ in u\* falls 0.8 per 0.001 (−4.6, −4.0, −3.1, −2.3 per 0.001),
so the curve flattens at about 0.0135 to 0.0140; lemma S's edge stops it first: u\* ≈ 0.0135 (corner ratio 0.99) gives
ln n₀ ≈ 64 (*conjecture*, not run).

*M = 3 and "the real segment needs paths".* Not removed: (M) takes H2, the real-axis bound, as input (at M = 3 it needs
ln n ≥ 160, J1_lemma 7). But the argument can drop H2: for good n the sweep on R_out(u\*) contains every F′ path γ′_t to
a real target t ∈ [s₀, u\*], so W(t) ≤ F′_t's endpoint bound with no real-axis Groenwall; the continuity in n then runs
with those bounds as the real piece. Then the paths to real targets of J1_M3.md are a theorem (flows on a grid of t, a
Lipschitz step between) and not numerical evidence, provided the M = 3 flows certify. *Conjecture*; the cost is one F′
flow per target (5 min each at M = 1).
