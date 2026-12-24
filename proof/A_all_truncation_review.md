# Review of A_all_truncation.md: the M-harmonic zeros against the full solution (#361, P6)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, as an independent reader of [A_all_truncation.md](A_all_truncation.md). Status words as
in [AGENTS.md](../AGENTS.md). Code: `solver/inner_conv/trunc_review_*.py`. Nothing was run on the note's own checks except where a line says so.

## Verdict

**Theorem T stands.** I found no error in a lemma, in an inequality or in a number that changes the statement: for every odd M ≥ 261 the M-system has
one real zero within 1.33×10⁻¹⁴ of the center, within 1.55×10⁻¹⁴ of the full solution, and the zeros converge. The status *certified* for Theorem T
holds as the note states it, with the trusted base enlarged by two files (point 7). Eleven points:

| # | point | verdict |
|---|---|---|
| 1 | the M-system, Lemma 0, the model of A_lemmas_M.md | right; the open step is closed (*proved* by 6 lines, *checked symbolically* at M = 3) |
| 2 | norms, (ψ1)–(ψ3), Lemma E | right |
| 3 | Lemma V and Θ | right; one γ in section 7.2 belongs to another point |
| 4 | Lemmas R, N, Ω | right |
| 5 | Lemma D | right, badly tested: the test has a slack of 160 at the center and 2000 on its own cases; a sharper test is below |
| 6 | Lemma C, Theorem T | right; uniqueness holds in a ball 1300 times larger than stated |
| 7 | numbers read from the log | right but badly explained: the trusted base is short by `trunc_bound.py` and `trunc_norms.py`, and X′ is not stored |
| 8 | convergence (7.3) | right |
| 9 | `--cut` | right; one bound (the factor 1/(J + 3) of `high`) is used and not proved in the note; the run without `--cut` prints the same numbers |
| 10 | my own check | passes; its mutations fail (exit 1) except `noprop`, which no data can reach |
| 11 | faulty copies | 31 copies, results in the table of point 11 |

Two further results that are not errors: the note's constants are far from sharp (the actual columns above harmonic 195 are 30 to 160 times
below Lemma D's bound), and replacing e^(ρ|E|/2) by the majorant exponential in Lemmas D and V gives M₀ = 195 and, with Θ also changed, M₀ ≈ 137
(*numerical evidence* of what the changed lemmas would give: point 5, last paragraph).

## 1. The M-system, Lemma 0, the model of A_lemmas_M.md

**Derivation.** With every product cut at the place it is formed, A_all.md sections 1 and 2 at e = 0 give E_M = ½Π(Y²), c_M = 1 + ½∫Π(c_M E_M),
W_M = Π(c_M Y), Z_M = B W_M, Φ_M = Π(c_M Z_M), and F_M = (Y − AΦ_M, Y_(0,1) + Y_(0,−1)). That is the note's section 2. `conv.py` (read from its code,
`Conv.res` and `order`): P_m = Π Σ (ρ/2) D_l D_(m−1−l) is E_M at z^(m−1), C_m = Π Σ G_l P_(m−l) and G_m = C_m/2m is c_M, S_j = (2j + 1 + s)D_j −
Σ_(l<j) Π(G_(j−l) S_l) is the first row Y = AΠ(cZ) solved for Z = S, and the residual (2j + 2 + s)S_j − Σ 2l Π(D_l G_(j+1−l)) − Σ Π(C_(j+1−l) D_l)
is the second row. Lemma 0's proof (the weights 2l and 2(j + 1 − l) add to 2(j + 1)) is right. Two things the note leaves out: a zero of F_M has
Y = AΠ(…), so its harmonics are at most M (the unknowns of `conv.py`), and Re D_(0,1) = 0 equals Y_(0,1) + Y_(0,−1) = 0 only for real Y.

**The model of A_lemmas_M.md section 1.** The variables are D = ξP, S = zQ, V = Q − (1 + s)P, W = V + [(C − 1)Q], Ê = [P²/2], and
`[C Ê P]` means [[C Ê]P] (as `inner_np.py`: `mul(cE, D)` with cE = `mul(C, E)`, and `lemma6_usys_M.py`: `CEP = pr(CE, P)`). Proof that `conv.py`'s system is
this model, all orders and all M: the first model equation 2zP′ = V + [(C − 1)Q] says W = 2zP′ = 2TP, and is `conv.py`'s first row. In the V′ equation
multiply by 2z²; V + [(C − 1)Q] = W, and 2z²V′ = 2z²Q′ − (1 + s)zW. What is left is 2z²Q′ + z(2 + s)Q = [(C − 1)W] + W + z[CÊP], that is
(2T + s)(zQ) = [CW] + z[[CÊ]P] with W = 2TP: term by term `conv.py`'s second row. *Proved* (algebra). *Checked symbolically*:
`trunc_review_model.py 3` builds both systems with sympy at M = 3 from the same free coefficients P_(j,μ) and w, and the V′ equation at z^(j−1) equals
−½ times `conv.py`'s residual_j, exactly, for j = 0, 1, 2 and every harmonic (exit 0, 53 s). Its three controls give no constant ratio: the model's
[CÊP] as one projection of the triple product (`triple`), `conv.py`'s E not projected (`ecut`), no projection (`nocut`); with `--mutate=` each exits 1.
`--numeric=1 --M=5` repeats it in exact rationals at one random point. So the status row "not proved here; *numerical evidence*" can read *proved*.
Independent of this, my own implementation of the M-system (point 10) reproduces `conv.py`'s stored zeros at M = 3, 5, 7 to 6×10⁻¹¹.

## 2. Norms and Lemma E

(ψ1) is ψ(h + k) ≤ ψ(h) + |k|; it holds for every pair h, k (T7 of the check: all pairs in −300 … 300 for M = 1 … 61, none violates; slope 2 in place of 1
violates 26522 pairs and exits 1). (ψ2) and (ψ3) are read off ψ ≥ M + 1, ψ(h) ≥ 2M + 2 − |h|, ψ = M + 1 ≤ |h| above M + 1: right. The algebra
property ‖fg‖_ψ ≤ ‖f‖_ψ‖g‖_σ follows from (ψ1) because the norms are sums of moduli with positive weights.
Lemma E: the cut equation's series of moduli is coefficient-wise below the solution of the uncut majorant ODE v̂′ = ½(v̂ε̂ + φ̂), where Π only removes terms;
its value at t = ρ is below ½ρ e^(ρε̂(ρ)/2)φ̂(ρ) since ε̂ and φ̂ grow. Right. It is crude: the exact integral is ∫₀^ρε̂ = ρΣ|E_k|/(k + 1), at the center
0.576·2/ρ against |E|₀ = 55.6 (point 5).

## 3. Lemma V

Terms, with a_c = ργ²ε from Lemma E (ψ, σ) and two sources ‖c_M d_E‖_ψ ≤ γε, ‖(1 − Π)(c_M E_M)‖_ψ ≤ γε: c − c_M gives a_c; W − W_M = (c − c_M)Y +
(1 − Π)(c_M Y) gives a_W = a_c y + γy; Z − Z_M = B(W − W_M) gives a_W/ρ; Φ − Φ_M = (c − c_M)Z + c_M(Z − Z_M) + (1 − Π)(c_M Z_M) gives a_cγy/ρ + γa_W/ρ +
γ²y/ρ = 2γ³εy + 2γ²y/ρ = Θ. Right. Recomputed (σ = 0.3, ρ = 41/1024, y_σ = 24.385, e_σ = 151.402 from `trunc_norms.json`, which T6 re-derives): γ = 20.718,
Θ(y_σ, e_σ) = 6.62×10⁷ (Lemma R: V_M = e^(−0.3·262)Θ ≈ 10⁻²⁶, so R_M = R). Lemma N at τ = 0.25: (y_σ + τ, e_σ + y_στ + τ²/2) = (24.635, 157.53), γ = 23.42,
Θ = 1.004×10⁸, Θ/τ = 4.016×10⁸, and Δ_M(193) at M = 261 is e^(−0.3·69)·4.016×10⁸ = 0.411, the note's 0.411. The γ = 20.7 quoted beside it in 7.2 is the center's, not the
shifted point's (23.4). My check (T2) tests Θ against the actual ‖Φ − Φ_M‖_ψ for the center's Y cut to 10 powers and 21 harmonics at M = 5, 9, 13 and σ = 0.05 … 0.3:
the ratio is at most 1.3×10⁻⁴ (at Y = 0.3 and 0.1 times the center, 4×10⁻³ and 8×10⁻³); `--mutate=bound` (every bound × 10⁻⁹) exits 1.

## 4. Lemmas R, N, Ω

R: F_M − F = (A(Φ − Φ_M), 0); rows outside the block weigh 1 and ‖Φ − Φ_M‖₀ ≤ e^(−σ(M+1))Θ; block rows weigh XA on Π_(M_b)(Φ − Φ_M), whose norm is
e^(−σ(2M+2−M_b))Θ by (ψ2) with L = M_b ≤ M + 1. N: a unit column has ‖e‖_σ = ρ^(−j)ρ^j e^(σ|μ|) = e^(σ|μ|) (coefficients are scaled by ρ^j); t ↦ (Φ − Φ_M)(Ȳ + te)
is holomorphic with values in the ψ-normed space (every coefficient is a polynomial in t, the majorants of Lemma E are entire); on the circle |t| = T = τe^(−σ|μ|)
the point has ‖Y_t‖_σ ≤ y_σ + τ and ½‖Y_t²‖_σ ≤ e_σ + y_στ + τ²/2; Cauchy gives ‖w′(0)‖_ψ ≤ Θ/T = Θe^(σ|μ|)/τ; (ψ2) turns this into e^(−σ(M+1−|μ|))Θ/τ and the
block term. Right. Ω: ∂_ω(AΦ) = A′Φ + A c B′W and ∂_ω(AΦ_M) = A′Φ_M + AΠ(c_M B′W_M) (c, W independent of ω); |A′| ≤ |μ|/|2j + 1 + iμω|² ≤ 1/(2ω) and |B′| ≤ 1/(2ρω)
by 2ab ≤ a² + b²; the difference is A′(Φ − Φ_M) + A[(c − c_M)B′W + c_M B′(W − W_M) + (1 − Π)(c_M B′W_M)], ψ-norm Θ/(2ω) + Θ/(2ω): right. T3 of the check compares five columns
and the ω column of K_M − K with these bounds at M = 5, 9, 13 (largest ratio 9×10⁻⁷ at the center, with the block rows removed, X′ = I); the tangent code agrees with central
differences to 6×10⁻¹¹.

## 5. Lemma D

**My derivation, before reading the note's.** K_M e = N₁ + N₂ + N₃ with N₁ = AΠ(c_M BΠ(c_M e)), N₂ = AΠ(c_M BΠ(δc Ȳ)), N₃ = AΠ(δc Z_M), δE = Π(Ȳe), δc = ½∫Π(δc E_M + c_M δE).
Every field becomes the series of its moduli, with its harmonics counted from μ. In N₁ and N₂ the harmonic at B and the output harmonic matter: if both are within s of μ,
A and B act at harmonics of size at least (m₁ − s)ω_low = a and give together at most 2(p + 1)/(|2p + 2 + ia′||2p′ + 1 + ia″|) ≤ (t + 1)/(t² + a²) ≤ g(a) = 1/(2a) + 1/a²,
t = 2p + 1, because the output power p′ ≥ p (the second c_M only raises it). In N₃ only A acts: 1/a. Any other chain has |Σ shifts| above s at B or at the output, so Σ|shifts| > s and its terms are
at most e^(−σs) times the product of σ-norms. A chain ending in a block row shifts by at least m₁ − M_b > s, so it is not near and carries XA; a near chain ends at |μ_out| ≥ m₁ − s > M_b, outside the block, where X′ = 1.
With δc carrying its own propagator a near chain is a path through the whole composite (δE, the products by E_M inside δc, then Ȳ, B, c_M, A): the definition only needs the two partial sums at B and at the output.
‖δc‖₀ ≤ (ρ/2)e^(ρ‖E_M‖₀/2)‖c_M‖₀‖δE‖₀ by Lemma E, ‖δE‖₀ ≤ ‖Ȳ‖₀. This is the note's bound term by term (N₁ 0.062, N₂ 0.628, N₃ 0.228, tail 0.004: sum 0.922): **right**.

**Test.** `trunc_check.py`'s Lemma D test (columns 13 to 31, M = 5, 7) is 2000 times above its actual values, `noprop` and `notail` do not fire. `trunc_review_check.py` T4 uses M = 261, the center's Y
in n = 14 powers, columns at harmonic 101, 151, 195, 201 (exact K_M e from my own tangent code, norms of the n-power system, X′ = I, no block, so no landing term). At the center the bound is 30 to 160 above the
actual value (harmonic 195: 6.2×10⁻³ against 0.89). Why the slack: (i) g(a) is its maximum at t ≈ a, that is at the power p ≈ 240, and the mass of the fields sits at p < 10, where the gain is
(2p + 2)/a² ≈ 10⁻⁴: the chains' power moment, not their norm, is what matters; actual N₁, N₂, N₃ are 2.8×10⁻⁴, 2.7×10⁻⁴, 6.1×10⁻³ against 0.057, 0.58, 0.21; (ii) ‖δc‖₀ is 0.10 to 0.18 against D₀ = 1.20
(and 0.40 for (ρ/2)‖c‖‖Ȳ‖), because ∫ divides by the power. **The sharp case** has the gain at its peak: Y = 0.05 × the center (c ≈ 1), ω = 0.05, the column at power 3, M = 261, harmonic 195: |K_M e|₀ = 1.20 against the
bound 1.85 (σ = 0.3, s = 20, near 1.79, tail 0.067), **ratio 0.65**, and at the harmonics 101, 151, 201 0.4 to 0.7. Then `--mutate=gain` (g/4) exits 1 with a ratio 2.3. `noprop` (D₀ without e^(ρ|E|/2)) and
`notail` cannot be made to fire: there ‖δc‖₀ is below even (ρ/2)‖c_M‖₀‖δE‖₀ in every case I ran (ratio 0.05 to 0.47 over M = 3, 5, small and large Y), so no column of any M reaches D₀; the propagator is a sufficient device of the proof,
and I do not know that it is needed. **A sharper bound.** The majorant of c_M is below C(s) = exp(½∫₀^s ê), so the solution of v̂′ = ½(v̂ê + ĉ_M δ̂) is at most C(ρ)(ρ/2)δ̂(ρ); D₀ = (ρ/2)Ĉ(ρ)‖Ȳ‖₀ with
Ĉ(ρ) = exp((ρ/2)Σ|E_k|/(k + 1)) = 1.778 (against ‖c‖₀e^(ρ‖E‖/2) = 4.68): D₀ = 0.459, and the same replacement of γ = e^(ρε/2) in Lemma V (Θ̃ = 2Ĉ²y(ε₁ + 1/ρ), ε₁ = Σ|E_k|_σ/(k + 1); Ĉ_σ = 3.02 at σ = 0.3
where γ = 20.7, and 5.2 at σ = 0.4 where γ = 650). `trunc_review_majorant.py` (a copy of `trunc_bound.py`'s search with these constants, exit 0 when its baseline gives 261): D₀ alone **M₀ = 195**, all three **M₀ = 137**.
These are *numerical evidence* of what the changed lemmas give; the changes are derived above and not otherwise checked.

## 6. Lemma C and Theorem T

C: ‖E(Y′)‖₀ ≤ ‖Ē‖₀ + ‖Ȳ‖₀r₂ + r₂²/2, ‖c_M‖₀ ≤ g₂ (Lemma E), A and B change by k = (1 − r₂/ω̄)⁻¹ since |μ||ω′ − ω̄| ≤ r₂|2j + 1 + iμω̄|/ω̄; the bound on X′AΦ_M is XA k²g₂²(‖Ȳ‖₀ + r₂)/ρ;
Cauchy in (s, t) on circles of radius (r₂ − ρ_b)/2 gives 4S/(r₂ − ρ_b)²: right. T5 compares second derivatives of AΦ_M by central differences (six direction pairs, M = 9, the center's Y) with C_M at XA = 1: at most 3.6 against 3.5×10⁴
(exit 0; `--mutate=bound` exits 1). **The inequality that closes** is checked by hand: r = 2R/(1 − Z) = 1.329×10⁻¹⁴ gives R + (Z − 1)r + Cr²/2 = −R + 2CR²/(1 − Z)² = −5.15×10⁻¹⁶ + 1.9×10⁻¹⁹, and Z + Cr = 0.9225 + 2.9×10⁻⁵.
*Uniqueness*: G_M = x − X′F_M(x) contracts by κ = Z + Cr_big = (1 + Z)/2 = 0.9612 on the ball of radius r_big = (1 − Z)/2C = 1.79×10⁻¹¹ and maps it into itself because 4RC = 4.5×10⁻⁶ ≤ (1 − Z)² = 6×10⁻³; so the zero is unique
in |x − x₀| ≤ 1.79×10⁻¹¹, not only in r_M (the note uses r_big only in 7.3). *Reality*: Π, B, A and the phase row commute with (Y_(j,μ), ω) → (conj Y_(j,−μ), conj ω), as X′ does: right. *No term grows with M*: the M-dependence of Z_M, R_M is
in e^(−σ(M+1−m)), e^(−σ(M+1)), e^(−σ(2M+2−M_b−m)) and in n_c, n_Z through e^(−σ(M+1)); with (σ, τ, m₀, σ_d, s) = (0.3, 0.25, 193, 0.3, 70) fixed and m₀ ≤ M all fall; C_M and the conditions m₀ + 2 − s = 125 > M_b do not
depend on M. `trunc_bound.py` prints the nine rows and the monotone check. Right.

## 7. Which numbers of the certificate are used

The log `I361-modes/single_D/inf130.log` (raw-data commit dbae48527; I read it by `git show`) prints R 5.14e-16, |X′A| 5.95e+04 (`.2e`), the columns block 0.0944, next to it 0.5203, j > 61 0.5000, |mu| > 101 0.4342 (`.4f`),
w 1.1e-04 (`.1e`). Python's format rounds to nearest, so each true value is at most half a unit of the last digit above the printed one, and `up()` adds a whole unit: 5.15e-16, 5.96e4, 0.0945, 0.5204, 0.5001, 0.4343, 1.2e-4 are upper bounds
(the regexes read the right numbers; I compared the program's parse with the log). The classes match the code: `inside` = (j ≤ J, μ ≤ M_b) is the block, the non-inside matrix columns (j ≤ J + 1, 0 < μ ≤ M₂ = 101) are "next to it", `high` is j ≥ J + 2 for every μ, `wide` is j ≤ J + 1 and |μ| > M₂.
So the table "A / hi / wi / ω" is right. **What is missing.** (a) The log was made by `nk_point.py` at 1b21213ef (its first line: hash 2e56cf44b967); the file has changed since (93c1f3b11 the weight, 2cebcd19b `--cut`). Without `--cut` the run is the same: the same J 20, M 9 run at 149afb0c0 and at HEAD
prints identical lines but the hash line and the times (each 222 s; `~/out361truncrev/nk_old_J20M9.log`, `nk_new_J20M9.log`). A rerun of the full log at HEAD (824 s) is not done; I list it for a fleet machine. (b) X′ is a float64 inverse made inside the run and not saved; Z_*, R and XA hold for that matrix, and
a rerun on another machine gives a slightly different X′. The verdict has margin: Z_M = 0.9225, and XA enters only the landing terms (≤ 10⁻¹⁰). Say it in 7.1. (c) The verdict is computed by `trunc_bound.py` and `trunc_norms.py` in float64 with factors 1 + 10⁻⁹ and 1 + 10⁻¹⁰, not in ball arithmetic. Every inequality has a margin of at least 10³ (Z = 0.92 against 1, r_big 1.8×10⁻¹¹ against 10⁻⁶),
so *certified* stands, but the two files belong in the trusted column. (d) `trunc_norms.json` is reproduced bit for bit by `trunc_norms.py` on the center, and T6 re-derives y_σ and e_σ from the center's coefficients by my own direct convolutions (all powers of Y², all harmonics): the file is never below mine and within 10⁻⁶ above up to σ = 0.45.

## 8. Convergence (7.3)

x_M − x = G_M(x_M) − G_M(x) − X′(F_M − F)(x) and both zeros in the ball of radius r_big give |x_M − x| ≤ |X′(F_M − F)(x)|/(1 − κ). With Ŷ the harmonics ≤ K of Y, ‖Ŷ − Ȳ‖₀ ≤ r (K ≥ 71), x̂ is in the ball, and the mean value inequality with |X′F_M′| ≤ 1 + κ = 1.9612 and
|X′F′| ≤ Z + C_full r_big + 1 = 1.5247 ≤ 1.55 gives the constant 3.5112 ≤ 3.52; the first term is Lemma R applied to x̂ with ‖Ŷ‖_σ ≤ y_σ + e^(σK)r, which tends to 0 as M → ∞ for fixed K; the limsup is 3.52ε_K/(1 − κ) and ε_K → 0 as K → ∞. The order of the limits (M first, then K) is the right one. Right; no rate, as stated.

## 9. `--cut`

Read line by line against the diff of 149afb0c0..HEAD. **The projection is at every product**: E (`pi(Y*Y)`), the Picard step of c (`pi(c*E)`), W (`pi(c*Y)`), G (`pi(c*Z)`) in `State`; in `Matrices` δE = Π(Ȳe) (rows `v` ≤ M + 1), `propagate`'s Π(c d) and the δc E term (rows `v`), BΠ(c e), BΠ(Ȳδc), Π(Zδc) and Π(cδZ) (rows `o` ≤ M); the ω column is linear in fields already cut. `propagate` is δc_m = (ρ/2m)(Σ c_l d_(m−1−l) + Σ δc_l E_(m−1−l)), exact power by power. `leave` = 0 is right when the box reaches M + 1 (guard `Lm ≥ CUT + 1`): nothing leaves.
K_M e = 0 for odd |μ| ≥ 2M + 3: Π(c_M e) needs |μ − k| ≤ M with |k| ≤ M + 1, and δE needs |μ − ν| ≤ M + 1 with |ν| ≤ M_c ≤ M; so `wide` = 0 for M₂ ≥ 2M + 2 is right (M₂ is made odd: 2M + 3). **Not proved in the note**: `high` (j ≥ J + 2) keeps the factor 1/(J + 3) on d₀·back with the propagator-enlarged W, G. It is valid: δc has no power below j + 1 ≥ J + 3, so m v̂_m ≥ (J + 3)v̂_m and
V(ρ) ≤ (ρ/(2(J + 3)))(V ε̂ + φ̂)(ρ), hence ‖δc‖₀ ≤ (ρ/(2(J + 3)))φ̂/(1 − ρε̂/(2(J + 3))), below (ρ/(2(J + 3)))e^(ρ‖E‖/2)‖φ‖; add this line to section 9. `cut_exponential` was read, not re-derived: the Picard sum, the tail of exp(x) and the powers above N by e^(ρλ‖E‖_λ/2). `remV` is always 0.
**The run without `--cut`** (J 20, M 9, `START` from `conv.py zero first 46 0.0402 5,7,9`, 222 s at 149afb0c0 and at HEAD) prints identical lines, Z = 5.4×10⁵ (it does not close, as the note's small block). `trunc_cut_check.py` (3 s) passes at HEAD and fails for `--mutate=leibniz`, `full`.

## 10. My own check

`trunc_review_check.py` (exit 0, about 4 minutes; nothing imported from `conv.py`, `nk_*.py` or `trunc_*.py`): T1 the M-system's zero at M = 3, 5, 7, 9 against the stored zeros (A and ω/ω₀ to 6×10⁻¹¹: M = 5 2.7185791892, 0.9992284032) and
at M = 9 |ω₉ − ω| = 2.14×10⁻⁶, the note's row; T2 Θ; T3 five columns and the ω column; T4 Lemma D (point 5); T5 Lemma C; T6 the center's norms; T7 (ψ1). Mutations (exit): `--mutate=bound` every bound × 10⁻⁹ (1), `cut` E cut at M − 1 in the M-map (1, T1 and the tangent test fail),
`gain` (1), `weights` (1), `psi2` (1), `noprop` (0, cannot be reached, point 5).

## 11. Faulty copies

`trunc_review_faults.py` copies the folder, changes one line, runs the copy and compares what it prints; for `nk_point.py` at the small block of `trunc_cut_check.py` with `--M2=21` and `--M2=15` (20 s each), and runs `trunc_cut_check.py` on it.
POINT11

## What I propose to change in the note (exact)

1. Section 2, last paragraph and the table row 2: "*proved* (`conv.py`'s second row is the model's V′ equation after W = 2TP, section 1 of the review; [CÊP] = [[CÊ]P]); *checked symbolically* by `trunc_review_model.py`".
2. Lemma 0: add "a zero of F_M has Y = AΠ(…), so its harmonics are at most M".
3. Sections 5 and 8: add `trunc_bound.py` and `trunc_norms.py` to the trusted column ("float64, factors 1 + 10⁻⁹, margins ≥ 10³"); in 7.1 add "X′ is the matrix of the logged run; the verdict needs only Z_*, R and XA no larger than the logged ones".
4. 7.1: add "unique in |x − x₀| ≤ r_big = 1.79×10⁻¹¹".
5. 7.2: "γ = 20.7" → "γ = 23.4 at the shifted point (y_σ + τ, e_σ + y_στ + τ²/2); 20.7 at the center".
6. Section 6, after Lemma D: replace "a slack of 2000 … not a tight one" by "`trunc_review_check.py` T4: ratio 0.65 at the sharp case, `gain` fires; the propagator cannot be tested".
7. Section 9: add the three lines of the proof of the factor 1/(J + 3) for the cut system (point 9).
8. Optional, section 3/6: Lemma E with ∫₀^ρ ε̂ in place of ρε̂(ρ) (point 5): M₀ = 195 or 137.

## Commands for a fleet machine

- Full certificate at HEAD, no `--cut`: `nohup nice -n 10 python3 nk_point.py ../../../choptuik-large-d-raw/I361-modes/center/inf130.json inf 60 31 --Jc=130 --Mc=71 --M2=101 --goal=1e-20 --rho=41/1024 > inf130_head.log` (824 s, 3 threads);
  compare R, |X′A|, the five column maxima with the log read here (point 7a).
- `trunc_review_check.py --center=…/inf130.json` on an arm64 or Windows machine (about 4 minutes, one process), for the platform dependence of the float64 sums.
- Not needed: any `--cut=M` run beyond M = 31; the note's table (section 9) holds the memory.

## Not done

A rerun of the log at HEAD (above); a proof of `cut_exponential`'s remainder for powers above N; the bounds `high` and `wide` of the cut system against actual columns beyond the box at M ≥ 9 with X′ (I tested Lemma D without X′, point 5);
Lemma V at M ≥ 61 by my own code (T2 stops at M = 13: the actual difference at M ≥ 61 is below what float64 resolves in my code, as in the note's `trunc_check.py --center`).
