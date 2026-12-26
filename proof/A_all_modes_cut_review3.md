# A_all_modes_cut_review3: the last review of solution 2's count of growing modes (#361, P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. It reviews sections 9 (Lemma Crop), 10.4, 10.5 and 12
to 15 of [A_all_modes_cut.md](A_all_modes_cut.md) at commit 7e7214203. Code: `solver/inner_conv/ball_final_review.py`
(own float64 code; no import from `mode_cut*.py`, `mode_second.py`, `mode_tail.py` or `ball_ident_check.py`, except that
`plant` loads `mode_cut_ball.py`'s `BallResolvent` to test it); data `solver/inner_conv/data/ball_final_review.csv`. I
read the note once, then rederived each step; the ball runs were not rerun.

**Verdict.** No error in the mathematics. One gap in what the headline sentence claims (G1), two small repairs (R2, R3),
one repair that narrows the gap (R1).

| # | step | verdict |
|---|---|---|
| 1 | §13 Lemma I, both directions | **holds as written for modes in 𝒫; gap** in the physical claim (G1); R1 narrows it |
| 2 | §12 H1 (Dyson series, Lemma Mom, Lemma γ, compactness, Riesz) | **holds as written** |
| 3 | §9 Lemma Crop; §10.4 Lemma H2x; §10.5 | **holds as written**; repair R3 |
| 4 | §14.3: five and four give three | **holds as written** |
| 5 | `--circle`, the table of 14.2 | **holds**; repair R2 and notes |
| 6 | own count (float64, shares nothing) | five outside Re λ = −0.1, four outside 0.5, rates 0, 1, 2, 2.206976 ± 1.187382 i |

**G1 (gap).** Lines 33–36: "Five modes with Re λ > −0.1 follow by Lemma I, and **three growing modes besides the two
shifts** by §14.3", and the two bold rows of §15 (lines 1117, 1119) say the same without "in 𝒫". Lemma I identifies the
multipliers with the modes *in 𝒫 = 𝒜₁ × 𝒜₁* (series with Σ|f|ρ^j < ∞, ρ = 1/36). §13.1 says that "analytic through the
cone implies in 𝒜₁" is open (item 6, §7 of A_all_spacetime_review.md). So a physical growing mode outside 𝒫 is not
excluded, and I could not exclude it (1.3). **Repair:** write "in 𝒫" (or R1's class) at those three places and list item
6 in the §15 row of what is not claimed.

## 1. Step 1: Lemma I

**1.1 My proof.** Lv = λv is v′ = (A − λ/ω)v (L = −D − ω∂_θ + C, A = (C − D)/ω). So y = e^(λθ/ω)v solves y′ = Ay, and
v(θ + π) = −v(θ) (odd harmonics) gives y(π) = −e^(λπ/ω)y(0): z = y(0) is an eigenvector of M = U(π, 0) at ν = −e^(λπ/ω).
Conversely, for an eigenvector z, v = e^(−λθ/ω)U(θ, 0)z is antiperiodic (v(π) = e^(−λπ/ω)νz = −z) and smooth across π
(C(π) = C(0), and every derivative of y at π is ν times that at 0). Jordan blocks: w_z = U(θ, 0)e^(−Sθ/π)z, S =
log(ν⁻¹M_V), gives ω(A − ∂_θ)w_z = w_(S′z), S′ = ωS/π, that is (L − λ)v_z = v_(S′z). For a chain, quasi-periodicity
gives (M − ν)z_i = νΣ_(l≥1)(a^l/l!)z_(i−l), a = π/ω, so z_i ∈ V and e^(S−aN)Z = Z; T = S − aN is nilpotent, e^T − 1 =
Tφ(T) with φ invertible, so TZ = 0, z_(i−1) = S′z_i. This is the note's 13.3 (b), (c) step for step; no step fails.
Lemma R holds (Peetre with constant 1, |λ + d + iμω| ≥ c(1 + j + |μ|), a gain of ½ per step); the Gohberg–Sigal
equivalence is quoted by the note and not used.

**1.2 The questions asked.**

* *Parity (ν against −ν).* L preserves the parity of μ (C has only even harmonics). An even-μ mode at λ_e has v(θ + π) =
  v(θ), so its multiplier is +e^(λ_eπ/ω) = −e^((λ_e − iω)π/ω): the odd mode at λ_e − iω. Multiplication by e^(iθ) maps
  one root space onto the other, and e^(λτ)v(ωτ) is the same function of τ; likewise λ and λ + 2iω. So the eigenvalues ν
  of M are in bijection with the modes of both parities in −ω < Im λ ≤ ω, Re λ = (ω/π)ln|ν|: none is missed or counted
  twice.
* *Signs of the exact modes.* `modes` carries the eigenvector of M (my monodromy, J = 56, K = 256) over [0, π] and
  compares e^(−λθ/ω)y(θ) with the exact mode written from the equations at every step: λ = 0 (ω∂_θY, ω∂_θZ), 1 (G,
  (2j+2+ω∂_θ)Z), 2 (∂_uY − ¼ζ̃G, ∂_uZ − ½ζ̃∂_uW). Eigenvalues −1.0000009, −2.1127944, −4.4638998 (wanted −e^(λπ/ω));
  largest relative difference over [0, π] 9.3e-7, 4.4e-8, 1.3e-5; |v(π) + v(0)| 9.2e-7, 4.7e-8, 5.8e-9. With ν =
  +e^(λπ/ω) it exits 1.

**1.3 The space (G1) and repair R1.** The bootstrap of Lemma R (iii) runs from any starting weight, since (i) and (ii)
hold for every real s. **R1:** replace "v ∈ ℓ¹_0 (or ℓ²_0)" in (iii) by "v ∈ ℓ¹_s for some real s", and let 𝒫 be the
pairs whose scaled coefficients grow at most polynomially in (j, |μ|); Cv converges for them because κ decays faster
than any power. Then a mode analytic in the disc |u| < ρ, with polynomial growth at |u| = ρ, is in 𝒮 and Lemma I
applies. What stays open: modes whose series has radius below ρ. I have no proof that analyticity along the segment from
the centre to the cone gives radius ≥ ρ (each harmonic's u-ODE is coupled to all others through C(θ)).
[A_all_modes_disc.md](A_all_modes_disc.md) answers part of it: at D = ∞ a mode analytic at u = 0 has radius ρ
(Theorem 1, both solutions), and from D = 200 every mode with radius at least e m² is in 𝒜_ρ (Theorem 2). A mode
analytic along the real axis through the cone with a complex singularity nearer to 0 is still open (its 4.4 (a)).

## 2. Step 2: H1

* **K_n.** I rederived K_(n+1) = κ_b K_n B(½, (n+1)/2) from ‖D^(½)e^(−τD/ω)‖ ≤ (ω/(2eτ))^(½) and the Beta integral; the
  product telescopes to π^((n+1)/2)/Γ((n+1)/2). `beta` (mpmath, 60 digits, n < 120): recursion and closed form agree to
  1e-40, Wendel's bound holds for x = ½ … 60; `--mutate=exponent` exits 1.
* **True solution, not the centre.** Lemma γ needs every moment of Y, c, W, Z, G. The loop Y_j ← G_j ← Z_j ← W_(j+1) ←
  Y_(j+1) is not circular: s_j(Y)(2j+1) ≤ s_j(G) gives j^m s_j(Y) ≤ ½ j^(m−1) s_j(G), so order m of Y needs order m − 1
  of c, W, Z. The base case with every weight (1 + |μ|)^k is Lemma 1 of A_all.md (A gains 1/max(2j+1, |μ|ω)), a fact
  about the true zero.
* **Lemma γ's kernels.** From my own head matrix (§6): h_j ← h_j′ is ρΣG[b]Y[a]/(2(a+j′+1)), a + b = j − j′ − 1; h_j ←
  k̃_j′ is c[j−j′]s_j′; k̃_j ← h_j′ is s_j(c[j+1−j′] + ρΣW[b]Y[a]/(2(a+j′+1))), a + b = j − j′: the majorants of 12.1.
  `blocks`: a system cut at layer 110 has exactly one nonzero entry from layers above 80 into the head, (k_80, h_81)
  (Lemma 1).
* **Dyson (a)–(f), energy bound, compactness.** Rechecked; M = D^(−½)(D^(½)M) with D^(−½) compact on ℓ² of layers (μ is
  not a coordinate of X), and M X ⊂ X_∞ by 2m factors. Float64 blocks (`blocks`, head 80 inside a system cut at 110, K =
  256): |M_th| 1.2e-11, |M_tt| 1.1e-31, |M_ht| 4.2e-19, |M_hh − M̃| 2.6e-12 (noise); Lemma 2's bound ε_th = 9.3e-4.
* **12.4.** P(t) is a Riesz projection of M₀ + tE for every t (z − M_t invertible on both circles, block norms scaled by
  t ≤ 1), norm-continuous, so the rank is constant. Add one sentence: a₁₂ ≤ a₁₁ because E_ht = ∫Φ_hh^true(π, s) b
  e_k ρ_t(s) ds and the rows bounded for η are those of Φ_hh^true.

## 3. Step 3: Crop, H2x, the statement used

* **Lemma Crop.** I rederived the recursion: for E = ½Y∗Y, c_j = (ρ/2j)ΣE_(m−1)c_(j−m), exact − cropped of a product is
  (e_f)g + f̃(e_g) + the cut. The exact factor has the same cancellation-free majorant as the cropped one; the cut is at
  most q_σ s^σ(f)∗s^σ(g), q_σ = e^(−216σ), least over σ; Z = B(W) lowers a power with |B| ≤ 1/ρ. `ball_ident_check.py
  crop` (rerun): PASS, planted cuts at |μ| ≤ 30, 40, 50 covered, excess over the allowance 3.9e-21 of the matrix;
  `--mutate=big` exits 1. Trusted float64 sums (§15). *Holds as written.*
* **Lemma H2x.** I rederived (a) to (d): θ_hh on rows ≥ J (gain 1/(2J+1) of A, κ_h from (1 − L)e = ¼C((Y+Y′)dc)), the
  self-map radius s, and uniqueness at weight 1 (two fixed points in a convex ball where Θ contracts coincide; no
  self-map is needed there). `h2x` computes the constants **from my own sums** of the centre's Y, c, Z: at x = 1.25, J =
  110 θ_hh = 0.8822, at weight 1 0.4981, the note's numbers (`mode_cut.py h2x` reruns: s = 2.172e-6, J\* = 146.5;
  `nogain` exits 1). The envelope `147:1:0.2231` is valid: J\* = ln(s/r_t)/ln x = 146.5 ≤ 147 and 0.2231 < ln 1.25 =
  0.22314.
* **Which statement the runs use.** Statement (1) of 10.5, envelope and weight, so H2x. The run at r₂ names no cache.
  Evidence that it used a sound-tail profile of run 1's kind: ε_th = 9.294e-4 is run 1's (I₁ from the same μ₁);
  `eta.npz` was reused (its fingerprint holds F_c and I0J); a flat-r_t cache has `tail_ok` False (10.5 table), which
  `run` refuses. The arrays `sl`, `slo`, `bd` are in no fingerprint. **R3:** write the cache's sha256 and `--circle`
  into the CSV row and the log.

## 4. Step 4: §14.3 (all five steps hold)

1. 5 in |ν| > r₁ and 4 in |ν| > r₂ leave exactly one, with multiplicity, in r₁ < |ν| ≤ r₂ (ranks of Riesz projections).
2. ν = −1 (λ = 0, §13.4) lies there (r₁ = 0.927928 < 1 < r₂ = 1.453545) and is an eigenvalue, so m(0) = 1 and nothing
   else has −0.1 < Re λ ≤ 0.5.
3. The 4 outside r₂ include −2.1128 and −4.4639 (λ = 1, 2), so m(1) + m(2) + others = 4, others ≤ 2.
4. Growing (Re λ > 0) is |ν| > 1, by 2 the same as |ν| > r₂: four with multiplicity.
5. λ = 1 has a nonzero eigenvector (G, …) spanning an invariant line of the four-dimensional root space: quotient 3. λ =
   2 stays in the three by the note's definition (Theorem M's physical mode). 4 − 1 does not depend on m(1), m(2).

My spectrum (J = 56): the annulus (r₁, r₂] holds only −1, and (0.4337, 0.9279) is empty.

## 5. Step 5: the program and 14.2

**What depends on r** (`mode_cut_ball.py`, 6e1eb0d5b): `omega_r`; `BallResolvent(M.mid(), r)` (sd from the Schur order,
distances |w| − r of T₁₁, the Neumann series of T₂₂ with r_lo, X₁, K₀, θ, |R|, ε_Q); `R.apply` (column bounds, so a₁,
a_Δ, a_dat, a_Ω); `cells_path` (run 2 does not read run 1's `cb_*.npz`); `assemble`'s a₂₁ = a₂₂ = ε_th/r_lo; a_num =
|R|(radM + ε_Q). **Read from the stored steps:** the steps, `M.txt`, `rows.npz` (rows, radM), `eta.npz` (fingerprint of
F_c, I0J, J, K, b), `provenance.json`. The profile cache does not depend on r, and nothing else in `solve_head` uses r.
*Holds.*

**14.2 against the logs.** Every ball entry equals `go2.log` (r₁) and `circle.txt` (r₂): sd 5, 4; |R| 1.457e12,
6.508e10; K₀ 36, 50; θ 0.301, 0.365; a₁ 1.696e-3, 1.083e-3; a_Δ 1.462e-4, 4.941e-6; a_dat 1.303e-3, 6.033e-5; a_Ω
5.712e-6, 3.286e-7; a_num 1.434e-7, 6.405e-9 (= |R|·9.842e-20); ε_th 9.294e-4 twice; left sides 3.154e-3, 1.149e-3. The
float64 column equals my rerun of `ball_ident_check.py circle_run` (r₂: |R| 6.505e10, a₁ 7.836e-4, left 8.399e-4).

**Reruns.** All 24 commands of §16 (`ball_ident_check.py`) gave the table's exit codes. `plant` (mine): the program's
`BallResolvent` on my J = 56 monodromy gives sd 4, K₀ 50, |R| 6.508e10 at r₂ (the ball run's numbers) and sd 5, K₀ 36,
|R| 1.456e12 at r₁. The smallest rank-one change reaching the circle (1.9e-11 at r₂, moving −1 across it) at 0.5, 1, 1.5,
−1.5 times gives counts 4, 4, 5, 6; the program's bound 0.60, 1.19, 1.79, 1.79 against the true sup|R E| ≥ 0.50, 0.999,
1.50, 1.50, refused from 1.0 on.   `--mutate=noresolvent` gives 6e-12 to 2e-11, exit 1.

**Notes on the code (no result changes).** (a) `cmd_resolv` compares with `mc.Resolvent` at −0.1 whatever `--circle` is:
a false alarm at 0.5, not an acceptance. (b) The CSV row has neither the circle (R2) nor the cache hash (R3):
`row.update(circle=CIRCLE, cache_sha256=str(prof["sha"]))` in `finish`.

## 6. Step 6: my count

`ball_final_review.py`, from the equations of A_all.md §1 at D = ∞, linearized by hand (δc = c I(Yh), I = ½∫): fields on
a grid of angles from the centre's Y (scaled; rows [j, μ, re_hi, im_hi, re_lo, im_lo]), A(θ) = (−D + C(θ))/ω on j ≤ J,
fourth-order Magnus (two Gauss nodes) over [0, π], eigenvalues of M, λ = (ω/π)ln(−ν). `centre`: max |Y − A(cZ)| over j <
95 is 1.4e-15. `count` at J = 56, K = 256:

| | \|ν\| | λ |
|---|---|---|
| 1, 2 | 5.211374 | 2.206976 ± 1.187382 i |
| 3 | 4.463900 | 2.000000 |
| 4 | 2.112794 | 1.000000 |
| 5 | 1.000001 | 0.000001 |
| 6, 7 | 0.43369 | −1.1169 ± 3.9342 i |

Outside Re λ = −0.1: five; outside 0.5: four. J = 40, 56, 72, 110 and K = 256, 512 give five and the same rates to 2e-5
(`converge`); fields cut at |μ| ≤ 31, 61, 101, 215 move the first five rates by under 2e-6.   Planted wrong terms (J =
40, K = 128), exit codes from `all`:

| mutation | count at −0.1 / 0.5 | exit |
|---|---|---|
| none (J = 56) | 5 / 4, rates as above | 0 |
| `nowi` (no W I(Yh)), `nogi` (no G I(Yh)), `noch` (no c h in k) | 3 / 1, 4 / 4, 2 / 2 | 1, 1, 1 |
| `halfi` (I without ½), `omega` (ω × 1.001), `magnus2` (no commutator) | 5 / 4, rates off | 1, 1, 1 |
| `rho` (ρ × 1.1) | 5 / 3 | 1 |

The pair (5, 4) alone does not catch `halfi`, `omega`, `magnus2`; the rates do. `all` runs every command with its
mutations: 22 of 22 exit codes as wanted.

## 7. Wrong or unclear in the note (not edited), and not done

1. Line 7 (first paragraph, "*Conditional*") and lines 17–23 still say conditional/float64 evidence before the paragraph
   that says *certified*: mark them superseded in one line. Lines 295–297: "were run again: the line of `controls` in
   the table above (…)" is a broken sentence. G1 above.
2. Not done: the ball runs (hours) and the float64 profile μ, d, Δ of `mode_tail.py` (trusted code, §15). My count is
   float64 evidence, not a bound. R1 is argued, not run. Item 6 (smooth modes are analytic) is untouched.
