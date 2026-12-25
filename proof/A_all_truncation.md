# Do the solutions with M harmonics converge to the solution with all of them? (#361, problem P6)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).
Reviewed in [A_all_truncation_review.md](A_all_truncation_review.md): Theorem T stands. Section 9.2 is reviewed in
[A_all_truncation_review2.md](A_all_truncation_review2.md) (M = 1 to 13 run again), section 9.3 in
[A_all_truncation_chain_review.md](A_all_truncation_chain_review.md), and the note of Theorem T′, which carries the
theorem down to M = 135, in [A_all_truncation2_review.md](A_all_truncation2_review.md).

## Verdict

The D = ∞ certificate of [A_all.md](A_all.md) carries over to the M-harmonic systems for every odd M ≥ M₀ = 261. For
each such M the system has exactly one zero within 1.33×10⁻¹⁴ of the certificate's center, and that zero lies within
1.55×10⁻¹⁴ of the full solution (norm of A_all.md section 2). The zeros converge to the full solution as M grows. No
rate is proved.

| claim | status | trusted |
|---|---|---|
| F_M, the M-harmonic system in the variables of A_all.md; its zeros are the series solutions of `conv.py`'s system (section 2) | *proved* (recurrences compared term by term); *checked numerically* by `trunc_fm.py` (exit 0; four wrong cuts exit 1) | |
| `conv.py`'s system is the model of [A_lemmas_M.md](A_lemmas_M.md) section 1 | *proved*: `conv.py`'s second row is the model's V′ equation after W = 2TP (the review, point 1); *checked symbolically* by `trunc_review_model.py`; the zeros agree to 10⁻¹⁰ at M = 1, 3, 5, 7 | |
| Theorem T: for every odd M ≥ 261, one zero of F_M in the ball of radius r_M = 1.33×10⁻¹⁴ around the center, real; \|Y_M − Y\| + \|ω_M − ω\| ≤ 1.55×10⁻¹⁴ (section 7) | *certified*: the lemmas of sections 4 to 6 are *proved* by hand; the numbers come from the certificate's log and `trunc_norms.py` | `nk_point.py`, `nk_fixed.py` (as A_all.md), python-flint; the log of the certificate run |
| Y_M → Y in norm as M → ∞ (section 7.3) | *proved* from Theorem T | |
| a rate \|Y_M − Y\| ≤ C e^(−σM) | not proved (section 7.4); *numerical evidence*: \|ω_M − ω\| falls by a factor 14 to 117 per step of M up to M = 17, then sits at the float64 floor (section 10) | |
| every odd M from 1 to 181, and 199, 259 | one zero of F_M each: *certified* by one run of `nk_point.py --cut=M` each (section 9.2; the method and the runs at M = 1 to 13 are reviewed in [A_all_truncation_review2.md](A_all_truncation_review2.md)). With Theorem T′ from M = 135 on, no odd M is left without a certificate | `nk_point.py` with the cut, `nk_fixed.py` |
| the second echoing solution at M = 3, 5, 7 | one zero of F_M each: *certified* by one run of `nk_point.py --cut=M --chain=1` each (section 9.3, reviewed in [A_all_truncation_chain_review.md](A_all_truncation_chain_review.md)) | `nk_point.py` with the cut and the chain, `nk_fixed.py` |
| consequences for the multipliers S_ν (section 11) | *conditional* on H1 at each M, as A_stokes_link.md | |

**Forecast scored.** `forecast.md` gave M₀ = 360 (range 250 to 500) before the bounds were computed. The program gives
261.

**Where the proof stops short of a rate.** The certificate bounds distances in the norm with no weight in the harmonic.
The rate needs the same contraction in a norm with weight e^(σ|μ|) at σ > 0, with Z and X′F(x₀) bounded there, and
A_all.md has no such certificate. Section 7.4 gives the hypothesis under which the rate follows.

## 1. What exists

- [ALL_HARMONICS_MAP.md](../notes/ALL_HARMONICS_MAP.md) section 3 and `data/conv_solutions.csv` list the M-zeros of
  `conv.py` against the center. They fall geometrically (*numerical evidence*). Nothing there proves it.
- [A_stokes_link.md](A_stokes_link.md) section 4.2 item 5 names the gap: "run `nk_cert.py`'s contraction for the M-model
  with M ≥ M_c instead of the full map. It is not written." Section 7 here is that step, with the constants of the full
  certificate and comparisons in place of a rerun.
- [P6_scope.md](../notes/P6_scope.md) and [P6_route3.md](../notes/P6_route3.md) treat the tail lemma (★) for the
  jump-conditioned truncations of the Stokes problem. That is a different statement from the convergence of the zeros,
  and it is not used here.

## 2. The M-system in the variables of A_all.md

Let ρ = 41/1024. Fix an odd M and let Π keep the harmonics |μ| ≤ M + 1. On odd fields Π keeps |μ| ≤ M, on even fields
|ν| ≤ M + 1. This is the one projection of `conv.py` (harmonic sets `o` and `v` of `Conv`) and of
[A_lemmas_M.md](A_lemmas_M.md) section 1 (D, S odd to M; C even to M + 1). At D = ∞ put

```math
E_M = \tfrac12\Pi(Y^2),\quad c_M = 1 + \tfrac12\int_0^u \Pi(c_M E_M),\quad W_M = \Pi(c_M Y),\quad Z_M = B W_M,\quad
\Phi_M = \Pi(c_M Z_M),\quad F_M(Y,\omega) = \big(Y - A\,\Phi_M,\; Y_{0,1} + Y_{0,-1}\big).
```

Every product is cut where it is formed, and c_M solves the cut equation, not Π(exp(…)). Without Π this is the map F of
A_all.md section 2 (E = Y²/2, c = exp(¼∫Y²), W = cY, Φ = cZ).

**Lemma 0.** A pair (Y, ω) with finite norm is a zero of F_M exactly when its coefficients solve the system of
`conv.py` at e = 0 at every order j, with the phase Y_(0,1) + Y_(0,−1) = 0 (for real Y, `conv.py`'s Re D_(0,1) = 0).

*Proof.* The system of `conv.py` computes, power by power, P_m = Π Σ_l (ρ/2) D_l D_(m−1−l), H_m = P_m (this is E_M),
C_m = Π Σ_(l<m) G_l H_(m−l), G_m = C_m/(2m) (this is c_M), and the rows S_j from

 (2j+1+iμω) D_j = Σ_(l≤j) G_(j−l) S_l,   (2j+2+iμω) S_j = (1/ρ) Σ_l [2l D_l G_(j+1−l) + C_(j+1−l) D_l].

The first row of F_M = 0 is the first equation with Z = S and the sum cut to odd harmonics ≤ M. With C_m = 2mG_m the
bracket of the second equals 2(j+1) D_l G_(j+1−l) summed over l = 0 … j+1 (the weights 2l and 2(j+1−l) add up to
2(j+1) at every l, and l = 0 and l = j+1 each appear once with the full weight). So the second equation is S_j =
B(cY)_j with the sum cut to odd harmonics. ∎

*Checked* by `trunc_fm.py`: F_M is evaluated with code that shares nothing with `conv.py`'s residual at the zeros
`conv.py` finds. The first component is 1.8×10⁻¹⁵ at M = 3, 5×10⁻¹⁶ at M = 5 and 7×10⁻¹⁶ at M = 7 (all powers below
J − 1 = 29, ρ = 0.06). Four wrongly placed cuts, each one a mutation, leave 1.3×10⁻³ or more, and the program exits
1 on each:

| cut | max \|F\| at M = 3 |
|---|---|
| true | 1.8×10⁻¹⁵ |
| `wrongM`: the cuts of M + 2 | 2.0×10⁻¹ |
| `cutE`: E cut at M − 1 | 3.4×10⁻² |
| `nocutc`: c's equation not cut | 1.2×10⁻³ |
| `end`: only the last product cut | 1.3×10⁻² |

That the cuts of `conv.py` are those of A_lemmas_M.md section 1, whose variables (P, V, Q, C) differ, is *proved* (the
table of the verdict; the review, point 1) and *checked symbolically* by `trunc_review_model.py`. The zeros also agree
(A and ω/ω∞ to 10⁻¹⁰ with the stored zeros at M = 1, 3, 5, 7: ALL_HARMONICS_MAP.md section 3 table, `conv.py check`).

## 3. Weighted norms

For σ ≥ 0 let ‖f‖_σ = Σ|f_(j,μ)| ρ^j e^(σ|μ|). Each is a submultiplicative norm, A and Π do not increase it, ‖Bf‖_σ ≤
‖f‖_σ/ρ, ‖½∫f‖_σ ≤ (ρ/2)‖f‖_σ. For the cut at M put ψ(h) = max(M + 1, 2M + 2 − |h|) and ‖f‖_ψ = Σ|f_(j,h)| ρ^j
e^(σψ(h)).

**Facts.** (ψ1) ψ(h + k) ≤ ψ(h) + |k|, since 2M + 2 − |h + k| ≤ 2M + 2 − |h| + |k|. Hence ‖fg‖_ψ ≤ ‖f‖_ψ‖g‖_σ. (ψ2) ψ(h)
≥ M + 1 and ψ(h) ≥ 2M + 2 − |h|, so ‖f‖₀ ≤ e^(−σ(M+1))‖f‖_ψ and, for L ≤ M + 1, ‖Π_L f‖₀ ≤ e^(−σ(2M+2−L))‖f‖_ψ, with Π_L
the cut at |h| ≤ L. (ψ3) For |h| ≥ M + 1, ψ(h) = M + 1 ≤ |h|, so ‖(1 − Π)f‖_ψ ≤ ‖f‖_σ. A, B, Π and the product with a
σ-field act on ‖·‖_ψ as on ‖·‖_σ.

**Lemma E.** Let (a, b) be (σ, σ) or (ψ, σ), so that ‖fg‖_a ≤ ‖f‖_a‖g‖_b. Let Q be Π or the identity and v =
½∫Q(vE + s) the power series with v(0) = 0. Then ‖v‖_a ≤ (ρ/2)e^(ρ‖E‖_b/2)‖s‖_a. The series c = 1 + ½∫Q(cE) has ‖c‖_b ≤
e^(ρ‖E‖_b/2).

*Proof.* With ε̂, φ̂, v̂ the series of the norms of the coefficients (powers of t), m v̂_m ≤ ½Σ_(l<m) v̂_l ε̂_(m−1−l) +
½φ̂_(m−1), so v̂ is below the solution of v̂′ = ½v̂ε̂ + ½φ̂, which is ½∫₀^t exp(½∫_s^t ε̂)φ̂(s)ds. At t = ρ the
integrals are at most ρε̂(ρ) and ρφ̂(ρ), because the coefficients are nonnegative. The second claim is the same with φ̂
= 0 and v̂(0) = 1. ∎

## 4. The difference of the two maps

**Lemma V.** Let σ > 0 and Y ∈ 𝒜₁ with ‖Y‖_σ ≤ y and ½‖Y²‖_σ ≤ ε. Put γ = e^(ρε/2). Then ‖c‖_σ, ‖c_M‖_σ ≤ γ,
‖W‖_σ, ‖W_M‖_σ ≤ γy, ‖Z‖_σ, ‖Z_M‖_σ ≤ γy/ρ, and

```math
\|\Phi - \Phi_M\|_\psi \le \Theta(y,\varepsilon) := 2\gamma^2 y\,(\gamma\varepsilon + 1/\rho).
```

Hence ‖Φ − Φ_M‖₀ ≤ e^(−σ(M+1))Θ and ‖Π_L(Φ − Φ_M)‖₀ ≤ e^(−σ(2M+2−L))Θ for L ≤ M + 1.

*Proof.* The bounds on c, c_M, W, … come from Lemma E and the algebra property (‖E‖_σ = ½‖Y²‖_σ ≤ ε, ‖E_M‖_σ ≤ ε).
Write d_E = E − E_M = ½(1 − Π)Y², so ‖d_E‖_ψ ≤ ε by (ψ3). Subtract the equations of c and c_M:

 c − c_M = ½∫[(c − c_M)E + c_M d_E + (1 − Π)(c_M E_M)].

Lemma E with (ψ, σ) and the source bounds ‖c_M d_E‖_ψ ≤ γε and ‖(1 − Π)(c_M E_M)‖_ψ ≤ γε (ψ1, ψ3) give a_c := ‖c −
c_M‖_ψ ≤ (ρ/2)γ·2γε = ργ²ε. Next W − W_M = (c − c_M)Y + (1 − Π)(c_M Y), so a_W := ‖W − W_M‖_ψ ≤ a_c y + γy, and Z − Z_M
= B(W − W_M) has ψ-norm at most a_W/ρ. At last Φ − Φ_M = (c − c_M)Z + c_M(Z − Z_M) + (1 − Π)(c_M Z_M), so

 ‖Φ − Φ_M‖_ψ ≤ a_c γy/ρ + γa_W/ρ + γ²y/ρ = 2γ³εy + 2γ²y/ρ. ∎

The last two claims are (ψ2). The program writes the same Θ in `trunc_bound.py` (`theta`). `trunc_check.py` compares
Lemma V with the exact maps on small instances (ratio of actual to bound at most 2.1×10⁻²; `--mutate=nosource`, dropping
the terms of the cut products, gives 1.1 and exits 1).

At the real center (`trunc_check.py --center=`, 1 minute; `--mutate=tiny` multiplies the bound by 10⁻¹⁴ and exits 1) the
value ‖Φ − Φ_M‖₀ is 1.6×10⁻¹¹, 7.9×10⁻¹⁶, 3.4×10⁻²⁰ and 1.4×10⁻²⁴ at M = 61, 81, 101 and 121, against the least bound
over σ of 0.55, 1.4×10⁻³, 3.4×10⁻⁶ and 8.4×10⁻⁹. It falls by e^(−0.5) per harmonic, the bound by e^(−0.3). The proof
loses a factor 10¹⁰ to 10¹⁵ here, and M₀ = 261 is a property of these crude weights, not of the system: the actual
defect at M = 61 is already 10⁻¹¹.

## 5. The center, the columns up to a harmonic, the column of ω

Let x₀ = (Ȳ, ω̄) be the center of the D = ∞ run (`I361-modes/center/inf130.json`; J_c = 130, M_c = 71), y_σ = ‖Ȳ‖_σ and
e_σ = ½‖Ȳ²‖_σ, finite sums that `trunc_norms.py` writes (exact up to fixed-point rounding, checked there against a plain
float64 sum). X′ is the certificate's matrix on the block (powers ≤ J = 60, harmonics ≤ M_b = 31), the identity
elsewhere. XA is the certificate's bound of X′A: |X′(Aw)| ≤ XA‖w‖₀ for every w. The log of the run gives the bounds of
A_all.md sections 3 to 5 (each printed number raised by one unit of its last digit): R ≥ |X′F(x₀)|, and for every unit
column e,

| class | columns | bound |
|---|---|---|
| A | j ≤ 61, 0 < \|μ\| ≤ 101 | Z_A = 0.5204 |
| hi | j ≥ 62, any μ | Z_hi = 0.5001 |
| wi | j ≤ 61, \|μ\| > 101 | Z_wi = 0.4343 |
| ω | the column of ω | Z_ω = 1.2×10⁻⁴ |

with R = 5.15×10⁻¹⁶ and XA = 5.96×10⁴. For F_M the unit column e gives (1 − X′F_M′)e = (1 − X′F′)e + X′(K_M − K)e,
where K and K_M are the derivatives of AΦ and AΦ_M.

**Lemma R.** |X′(F_M − F)(x₀)| ≤ V_M := [e^(−σ(M+1)) + XA e^(−σ(2M+2−M_b))]Θ(y_σ, e_σ). So R_M := |X′F_M(x₀)| ≤ R + V_M.

*Proof.* F_M − F = (A(Φ − Φ_M), 0). Rows outside the block have weight 1, and the block rows (harmonics ≤ M_b) weight at
most XA on the part Π_(M_b)(Φ − Φ_M). Lemma V gives both. ∎

**Lemma N.** Let |μ| ≤ m < M + 1, e a unit column at harmonic μ, and τ > 0. Then

```math
|X'(K_M - K)e| \le \Delta_M(m) := \big[e^{-\sigma(M+1-m)} + XA\,e^{-\sigma(2M+2-M_b-m)}\big]\,\Theta(y_\sigma+\tau,\; e_\sigma + y_\sigma\tau + \tau^2/2)\,/\,\tau .
```

*Proof.* t ↦ w(t) = (Φ − Φ_M)(Ȳ + te) is holomorphic (every field is a series with polynomial coefficients in t, and the
majorants of Lemma E are entire). For |t| = T := τe^(−σ|μ|) the point Y_t = Ȳ + te has ‖Y_t‖_σ ≤ y_σ + τ and ½‖Y_t²‖_σ ≤
e_σ + y_στ + τ²/2, because ‖e‖_σ = e^(σ|μ|). Cauchy's estimate in the Banach space of ψ-norm gives ‖w′(0)‖_ψ ≤ Θ/T.
K_M e − K e = −A w′(0). Weight 1 outside the block and XA on its rows as in Lemma R, with (ψ2). ∎

`trunc_check.py` tests the column bound at 3 powers and 4 harmonics against central differences (largest ratio
1.7×10⁻², `--mutate=colshift`, which moves the column 40 harmonics down in the bound, gives 50 and exits 1).

**Lemma Ω.** For the column of ω: |X′(F_M − F)′_ω| ≤ V_M/ω_low, ω_low = 0.999999 ω̄.

*Proof.* The derivative in ω of AΦ is A′Φ + A c B′W (c and W do not depend on ω), and of AΦ_M it is A′Φ_M + AΠ(c_M
B′W_M). The entries of A′ are at most 1/(2ω) (|μ|/((2j+1)² + μ²ω²) ≤ 1/(2(2j+1)ω)), those of B′ at most 1/(2ρω). The
difference is A′(Φ − Φ_M) + A[(c − c_M)B′W + c_M B′(W − W_M) + (1 − Π)(c_M B′W_M)], with ψ-norm at most Θ/(2ω) + (a_cγy
+ γa_W + γ²y)/(2ρω) = Θ/ω. Weights as in Lemma R. ∎

## 6. The columns beyond a harmonic, and the second derivative

**Lemma D.** Let m₁ be odd, σ > 0, s > 0 with m₁ − s > M_b, and e a unit column (any power) at |μ| ≥ m₁. Put a = (m₁ −
s)ω_low, g(a) = 1/(2a) + 1/a², n_c = ‖c‖₀ + e^(−σ(M+1))a_c, n_Z = ‖Z‖₀ + e^(−σ(M+1))a_W/ρ, D₀ = (ρ/2)e^(ρ‖E‖₀/2)n_c‖Ȳ‖₀,
and with γ = e^(ρe_σ/2), D_σ = (ρ/2)γ²y_σ, Ω_σ = γ²/ρ + 2γD_σy_σ/ρ (a_c, a_W of Lemma V at (y_σ, e_σ)). Then

```math
|(1 - X'F_M')e| \le g(a)\Big[\frac{n_c^2}{\rho} + \frac{n_c D_0 \|\bar Y\|_0}{\rho}\Big] + \frac{D_0 n_Z}{a} + \big(e^{-\sigma s} + XA\,e^{-\sigma(m_1-M_b)}\big)\Omega_\sigma .
```

*Proof.* e is outside the block, so X′e = e and (1 − X′F_M′)e = X′K_M e. With δE = Π(Ȳe), δc = ½∫Π(δc E_M + c_M δE), δZ
= BΠ(c_M e + δc Ȳ),

 K_M e = AΠ(c_M BΠ(c_M e)) + AΠ(c_M BΠ(δc Ȳ)) + AΠ(δc Z_M) = N₁ + N₂ + N₃.

Replace each field by the series of the moduli of its coefficients, harmonics counted from μ. Π only removes terms, so
each term is at most the term of this series. Call a chain *near* when every partial sum of shifts has modulus at most s
(for N₃ only the last). A near term lands at |μ_out| ≥ |μ| − s ≥ a/ω and, in N₁ and N₂, passes B at a harmonic of the
same size. There A and B give together at most (t + 1)/(t² + a²) ≤ g(a) (t = 2p + 1, p the power at which B acts, as
A_all.md section 3 *High harmonics*), and A alone at most 1/a. The near part is at most the product of the σ = 0 norms
times that gain. Lemma E at σ = 0 gives ‖δc‖₀ ≤ (ρ/2)e^(ρ‖E_M‖₀/2)‖c_M‖₀‖δE‖₀ ≤ D₀ (‖E_M‖₀ ≤ ‖E‖₀, ‖δE‖₀ ≤ ‖Ȳ‖₀), and
‖c_M‖₀ ≤ n_c, ‖Z_M‖₀ ≤ n_Z by Lemma V and (ψ2). That is the first two terms. A chain that is not near has a partial sum
above s, so its shifts add up to more than s in modulus: its terms are at most e^(−σs) times the product of the σ-norms
of the fields with harmonics counted from μ. These are γ for c_M, D_σ for δc (Lemma E with σ, ‖δE‖_σ ≤ y_σ), γy_σ/ρ for
Z_M, so the sum of the three tails is at most e^(−σs)Ω_σ. A chain that ends in the block rows shifts by at least |μ| −
M_b ≥ m₁ − M_b, and X′ weighs those rows by at most XA. ∎

`trunc_check.py` compares the near and tail terms of Lemma D (no landing term: its test has no block) with central
differences at the columns of harmonic 13, 21 and 31 for M = 5 and 7: the largest ratio of actual to bound is 5×10⁻⁴.
Its two mutations (`noprop`, `notail`) do not make it fail, so it is a consistency check only. `trunc_review_check.py`
(T4) reaches the ratio 0.65 in a sharp case, and its mutation of the gain fires. No test there reaches the propagator.

The propagator e^(ρ‖E‖₀/2) = 3.03 (against c's 1.54) is what Lemma E gives for δc. The full certificate's Op uses δc =
c·I(δE), which fails for the cut equation.

**Lemma C.** On |x − x₀| ≤ ρ_b = 10⁻⁶, |X′F_M″(x)(h, k)| ≤ C_M|h||k| with

```math
C_M = \min_{r_2}\; 4\,XA\,k^2 g_2^2 (\|\bar Y\|_0 + r_2)/\rho\,/\,(r_2-\rho_b)^2,\quad k = (1 - r_2/\bar\omega)^{-1},\quad g_2 = e^{\rho(\|\bar E\|_0 + \|\bar Y\|_0 r_2 + r_2^2/2)/2},
```

over r₂ with 2ρ_b < r₂ < 0.99ω̄.

*Proof.* For complex (Y′, ω′) with ‖Y′ − Ȳ‖₀ + |ω′ − ω̄| ≤ r₂: ‖E(Y′)‖₀ ≤ ‖Ē‖₀ + ‖Ȳ‖₀r₂ + r₂²/2, so ‖c_M‖₀ ≤ g₂ (Lemma
E), ‖W_M‖₀ ≤ g₂(‖Ȳ‖₀ + r₂). |2j+2+iμω′| ≥ (1 − r₂/ω̄)|2j+2+iμω̄|, since |μ| ≤ |2j+2+iμω̄|/ω̄. So B(ω′) and A(ω′) change
by at most the factor k, and ‖X′AΦ_M‖ ≤ XA k² g₂²(‖Ȳ‖₀ + r₂)/ρ. Cauchy's estimate for (s, t) ↦ X′AΦ_M(x + sh + tk) on
circles of radius (r₂ − ρ_b)/2 gives the bound; F_M″ is minus the second derivative of AΦ_M. ∎

## 7. Theorem T

**Theorem T** (*certified*). Let M ≥ M₀ = 261 be odd. Then F_M has exactly one zero x_M = (Y_M, ω_M) with |x_M − x₀| ≤
r_M = 1.33×10⁻¹⁴, it is real, and |x_M − x| ≤ 1.55×10⁻¹⁴ for the zero x of F in the ball of radius r = 2.15×10⁻¹⁵ of
A_all.md section 6 (|·| = ‖·‖₀ + |ω|). In particular |ω_M − ω| ≤ 1.6×10⁻¹⁴, |Δ_M − Δ| ≤ 7×10⁻¹⁵ for Δ = 2π/ω, and
‖Y_M − Y‖₀ ≤ 1.6×10⁻¹⁴.

### 7.1 Proof

Fix P = (σ, τ, m₀, σ_d, s) = (0.3, 0.25, 193, 0.3, 70). Sort the unit columns:

| columns | bound of \|(1 − X′F_M′(x₀))e\| |
|---|---|
| j ≤ 61, \|μ\| ≤ 101 | Z_A + Δ_M(101) (Lemma N, σ, τ) |
| j ≥ 62, \|μ\| ≤ m₀ | Z_hi + Δ_M(m₀) |
| j ≤ 61, 101 < \|μ\| ≤ m₀ | Z_wi + Δ_M(m₀) |
| \|μ\| > m₀ (any j) | Lemma D with m₁ = m₀ + 2, σ_d, s |
| ω | Z_ω + V_M/ω_low (Lemma Ω) |

The first three rows follow from (1 − X′F_M′)e = (1 − X′F′)e + X′(K_M − K)e, the certificate's bounds, and Lemma N. The
columns of negative μ are those of positive μ: F_M commutes with the reflection (Y_(j,μ), ω) → (conj Y_(j,−μ), ω), and
so does X′. Let Z_M be the largest of the five. R_M ≤ R + V_M (Lemma R), C_M is Lemma C. The program evaluates them:

| M | Z_A + Δ(101) | Z_hi, Z_wi + Δ(m₀) | Lemma D | Z_ω | Z_M | R_M | C_M | r_M = 2R_M/(1 − Z_M) | (1 − Z_M)/(2C_M) |
|---|---|---|---|---|---|---|---|---|---|
| 261 | 0.5204 | 0.9112 | 0.9225 | 1.2×10⁻⁴ | 0.9225 | 5.15×10⁻¹⁶ | 2.17×10⁹ | 1.33×10⁻¹⁴ | 1.79×10⁻¹¹ |
| 263 | 0.5204 | 0.7257 | 0.9225 | 1.2×10⁻⁴ | 0.9225 | 5.15×10⁻¹⁶ | 2.17×10⁹ | 1.33×10⁻¹⁴ | 1.79×10⁻¹¹ |
| ∞ | 0.5204 | 0.5001 | 0.9225 | 1.2×10⁻⁴ | 0.9225 | 5.15×10⁻¹⁶ | 2.17×10⁹ | 1.33×10⁻¹⁴ | 1.79×10⁻¹¹ |

(`data/trunc_bounds.csv`, written by `trunc_bound.py`; the rows between and above are in the file.) With these, R_M +
(Z_M − 1)r_M + C_M r_M²/2 = −5.15×10⁻¹⁶ < 0 and Z_M + C_M r_M = 0.9225 + 2.9×10⁻⁵ < 1. Lemma 2 of A_all.md, with X′ and
x₀ unchanged, gives exactly one zero of F_M in |x − x₀| ≤ r_M, real because X′ and F_M commute with the reflection.

For M′ > M₀ every term of Z_M and R_M with P fixed is an e^(−σ(M+1−m)) or e^(−σ(M+1)) times a constant, or a function of
m₀, s, σ_d alone, so it does not grow: the verdict at M₀ holds at every odd M′ ≥ M₀ (the rows for M up to ∞ show it).
The bound |x_M − x| ≤ r_M + r = 1.55×10⁻¹⁴ holds as both zeros are within r_M and r of x₀. Δ = 2π/ω, so |dΔ| = 0.43|dω|.
∎

X′ is the matrix of the logged run and is not stored, so a rerun needs its own Z_*, R and XA to be no larger than the
logged ones. The zero is the only one within r_big = 1.79×10⁻¹¹ of the center. Trusted besides the certificate's code:
`trunc_bound.py` and `trunc_norms.py`, in float64 with factors 1 + 10⁻⁹ and 1 + 10⁻¹⁰.

### 7.2 What each term costs

At M₀ the sum of Lemma D is 0.922: N₁ 0.062, N₂ 0.628, N₃ 0.228, the tail e^(−σs)Ω_σ 0.004, the landing term 1.4×10⁻¹⁰.
N₂ dominates, because δc carries the propagator (D₀ = 1.21, against 0.40 for c·I(δE)) and ‖W‖ = ‖cY‖ = 13.2 is replaced
by ‖c‖‖Ȳ‖ = 19.8. The gain is g(a) = 1.05×10⁻³ at a = 478. Δ(m₀) = 0.411 at M₀ is e^(−σ(M₀+1−m₀)) = 10⁻⁹ times Θ/τ,
about 4×10⁸ at σ = 0.3, τ = 0.25 (γ is 20.7 at the center and 23.4 at Lemma N's shifted point).
|X′A| matters only in the landing terms, which are 10⁻¹⁰: a block row at harmonic h ≤ 31 needs a shift of
2(M + 1) − 31 − m. With the weights by harmonic (`aw`, `land` of the branch `wip/i361-second-solution`) the bound would
not move. Multiplying XA by 10⁹ (`--mutate=XA`) leaves no M up to 701 and exits 1.

### 7.3 Convergence

Let M ≥ M₀. For |x′ − x₀| ≤ r_big = (1 − Z_M)/(2C_M) the map G_M = x − X′F_M(x) has derivative of norm at most κ := Z_M
+ C_M r_big = 0.9612 (the Taylor bound of Lemma 2), so G_M is a κ-contraction on the ball, and G = x − X′F(x) is one
with the certificate's constants (0.5204 + 2.43×10⁸ r_big < 0.55; the certificate's C comes from a Cauchy estimate with
r₂ = 1.03, so it holds on a ball of radius 10⁻¹⁰ with a change of 10⁻⁹ in relative size, as A_all.md section 6 (second
derivative) and ALL_HARMONICS_MAP.md section 4 note). Both x and x_M are in the ball, F(x) = 0 and F_M(x_M) = 0. From
x_M − x = G_M(x_M) − G_M(x) − X′(F_M − F)(x),

```math
|x_M - x| \le \frac{|X'(F_M - F)(x)|}{1-\kappa}.
```

Fix K ≥ 71, put x̂ = (Ŷ, ω) with Ŷ the part of Y of harmonics ≤ K, and ε_K = ‖Y − Ŷ‖₀. Then ε_K → 0 as K → ∞ since Y has
finite norm; Y − Ȳ has norm at most r and Ȳ has no harmonics above 71, so ε_71 ≤ r. By the mean value inequality, with
|X′F_M′| ≤ 1 + κ and |X′F′| ≤ 1.55 on the ball,

 |X′(F_M − F)(x)| ≤ |X′(F_M − F)(x̂)| + 3.52 ε_K.

The first term is at most [e^(−σ(M+1)) + XA e^(−σ(2M+2−M_b))]Θ(y′, ε′) with y′ = ‖Ŷ‖_σ ≤ y_σ + e^(σK)r and ε′ ≤ e_σ +
y_σe^(σK)r + e^(2σK)r²/2 (Lemma V, applied to x̂; Ŷ − Ȳ has harmonics ≤ K and norm ≤ r), and tends to 0 as M → ∞ for
fixed K. So limsup_M |x_M − x| ≤ 3.52ε_K/(1 − κ) for every K, hence x_M → x. ∎ (*proved*, given Theorem T.)

### 7.4 What is missing for a rate

The bound above has the term 3.52ε_K/(1 − κ), so the rate depends on how fast the tail ε_K of the full zero falls. The
certificate does not say. If the zero has ‖Y − Ȳ‖_σ′ ≤ B for some σ′ > 0 (a contraction at weight σ′, which would also
need Z, R at that weight), then ε_K ≤ Be^(−σ′K), and the bound of the first term (which grows with e^(σK)r through Θ)
against 3.52ε_K can be balanced in K to give a rate e^(−cM), with c depending on σ, σ′ and B (not worked out). That is a
*conditional* statement with a hypothesis nobody has checked. The same gap is gap (a) of
[C_selection.md](C_selection.md) in other words.

## 8. Reading the numbers

- The inputs are the log `I361-modes/single_D/inf130.log` of the raw-data repository (the D = ∞ run J 60, M 31, ρ
  41/1024; same as the first row of the table of A_all.md section 6) and the center `I361-modes/center/inf130.json`.
  Both read at commit dbae48527 of that repository.
- The logged constants are R 5.14×10⁻¹⁶, |X′A| 5.95×10⁴, |X′| 1.93×10⁶, Op 214.4, columns 0.0944 (block), 0.5203 (next
  to it), 0.5000 (j > 61), 0.4342 (|μ| > 101), 1.1×10⁻⁴ (ω), C = 2.42×10⁸ at r = 2.15×10⁻¹⁵. The task text says |X′A| =
  7×10⁴. The log has 5.95×10⁴ (A_all.md section 8 says 6×10⁴). The program uses the log.
- C_M = 2.17×10⁹ is larger than the logged 2.42×10⁸, because Lemma C uses the majorants of the projected exponential
  (no `grow`). It enters only through Z + Cr_M and r_big.
- Z_M = 0.9225 against the certificate's 0.5203: the whole increase is Lemma D's propagator and N₂ without cancellation.
- The center's weighted norms (`data/trunc_norms.json`): y_σ = ‖Ȳ‖_σ and e_σ = ½‖Ȳ²‖_σ rise from 12.90 and 55.6 at σ = 0
  to 24.4 and 151.4 at 0.3, 36.6 and 323 at 0.4, and 53.2 and 673 at 0.45. At σ = 0.5 the norm of Ȳ is 120 and at 0.6 it
  is 1.3×10⁴ (the same sums, in `data/trunc_norms.json`). That is why σ stops at 0.3 to 0.35.
- The least M is not claimed sharp: P comes from a grid (σ in steps of 0.05, τ in 0.1 … 4, m₀ in steps of 6 and the
  last 30 odd values below M, s in 20 … 250), and 255 is found with Z_M ≤ 0.99.

## 9. Below M₀ (step 4)

The odd M left are 1, 3, …, 259 (130 values). For M = 1, 3, 5, 7 Theorem A(M) of A_lemmas_M.md certifies a zero of the
selection rule of the model, which is a different statement (a zero of S in a box, not a zero of F_M near the center).
The bound of `nk_point.py` for the columns beyond M₂ needs M₂ + 2 − M_b ≥ 5 (`range(4, M2 + 2 - M)` in `bounds`), so at
M ≤ 7 the block would hold harmonics up to 4 at most: not tried, and the runs below start at M = 9.

**The option.** `nk_point.py ... --cut=M` (odd M, D = inf only; off by default, and without it the output of the program
is unchanged: the same small block, run with the file before and after, gives identical lines):

- every product is cut at |μ| ≤ M + 1 in `State` (`pi`), and c solves c = 1 + ½∫Π(cE) by the Picard series, which is the
  sum of the series Σ(IΠE)ⁿ1 and whose tail beyond K steps is at most that of exp(ρ‖E‖/2), taken below 10⁻³⁸
  (`cut_exponential`);
- `Matrices` ends the box at M + 1 and forms δc by the exact power-by-power recursion δc = I(Π(δc E + c δE))
  (`propagate`);
- the columns of the box go up to M₂, which may exceed M: K_M e = 0 exactly for |μ| > 2M + 2, because Π(c_M e) = 0 there
  and δE = Π(Ȳe) = 0. With M₂ ≥ 2M + 2 the bound `wide` is 0 and no column is left to bound by norms (only the powers j
  ≥ J + 2, `high`);
- in `Norms` the products W and G that carry δc are replaced by e^(ρ‖E‖/2)‖c‖‖Y‖ and e^(ρ‖E‖/2)‖c‖‖Z‖ (Lemma D), so
  every bound that uses Op, `high` and `wide` holds for the cut system; the terms of paths that leave the box through
  the harmonics are 0 when the box ends at M + 1; C is Lemma C.

**Tests** (`trunc_cut_check.py`, a small block, M = 9, START from
`conv.py zero first 46 0.0402 5,7,9 --out=START_m9.npz`): the columns of the matrices agree with central differences of
the cut system to 1.7×10⁻⁸ (exit 0); `--mutate=leibniz` (δc = c·I(δE) as in the full system) gives 1.5×10⁻² and
`--mutate=full` (differences of the full map) 3.3×10⁻², both exit 1. The center of `nk_point.py --cut=9` on the block
24, 3 has Δ = 1.6438946634263, the zero of the 9-harmonic system of `conv.py` (1.6438946634263); at `--cut=3` the defect
at the `conv.py` zero is 4×10⁻¹⁵. The bounds `high` and `wide` of the cut system are not tested against actual columns
beyond the box; the check of Lemma D is the one of section 6.

**Commands** (one per odd M from 9 to 259; from `solver/inner_conv`, the raw-data repository cloned beside as in section
13). Block 60 powers, harmonics M_b = 31 for M ≥ 35 and M − 4 below; the center has M_c = min(71, M) and J_c = 130; M₂ =
2M + 2.

    M ≥ 35:       nk_point.py I361-modes/center/inf130.json inf 60 31 --Jc=130 --Mc=<min(71,M)> --cut=M --M2=<2M+2> --rho=41/1024 --goal=1e-20
    9 ≤ M < 35:   conv.py zero first 70 0.0402 5,7,…,M --out=START_M.npz
                  nk_point.py START_M.npz inf 60 <M−4> --Jc=130 --Mc=M --cut=M --M2=<2M+2> --rho=41/1024 --goal=1e-20
    M = 9:        nk_point.py START_9.npz inf 60 9 --Jc=130 --Mc=9 --cut=9 --M2=9 --rho=41/1024 --goal=1e-20 --goal=1e-30 --dN=70

**Forecast** (estimates: scaled from the pilot below and from the 824 s of the full run, which has Lm = 131 and 3163
columns; only the pilot is measured). The arrays of `Matrices` have the shape (N₁ + 2) × (M + 2) × 62(M + 2) in
complex128, 85 kB·(M + 2)², and about seven are alive at once. The time of `Matrices` goes with M³ against the full
run's (Lm = 131, 3163 columns).

| M | one array | memory | time of the run |
|---|---|---|---|
| 31 | 0.07 GB | 0.8 GB (measured) | 8.7 min (measured, block 60, 19) |
| 101 | 0.9 GB | 6 GB | 17 min |
| 151 | 2.0 GB | 14 GB | 55 min |
| 201 | 3.6 GB | 25 GB | 2.2 h |
| 259 | 5.8 GB | 41 GB | 4.6 h |

The 126 runs together are about 150 core-hours at the full run's rate (a third of that wall time on 8 cores). Whether
the certificate closes is known for M = 31 only (section 9.1): Op is 3.6 times the full certificate's (the propagator),
and the small test block at M = 9 does not close.

**The factor of `high`.** For j ≥ J + 2 the bound of δc keeps the factor 1/(J + 3) in the cut system too (the review,
point 9). δc has no power below j + 1 ≥ J + 3, so (J + 3)V ≤ (ρ/2)(Vε̂ + φ̂) at ρ, with V the majorant of δc and φ̂ that
of c·δE. Then V ≤ (ρ/(2(J + 3)))‖φ‖/(1 − ρ‖E‖/(2(J + 3))) ≤ (ρ/(2(J + 3)))e^(ρ‖E‖/2)‖φ‖. ∎

**What `trunc_cut_check.py` does not test:** `State`'s W and G, `Norms`, `high` and `wide`. Seven faulty copies in those
places change the printed numbers and pass it (`trunc_review_faults.py`). `trunc_cut_check2.py` catches all seven
(`trunc_cut_faults2.py`), and [A_all_truncation_review2.md](A_all_truncation_review2.md) section 3 lists what it cannot
see.

### 9.1 The pilot (M = 31)

**Run 1** (`nk_point.py START_m31.npz inf 50 19 --Jc=90 --Mc=31 --cut=31 --M2=31`, 441 s, 0.33 GB): Z = 1.7×10¹⁵. The
cause was in `cut_exponential`, not in the system: the remainder of c had been summed as a product error through every
Picard step (a factor 3 per step) and the powers above N had been dropped without a bound. Both are corrected in the
program (the steps' rounding is added once with the factor e^x; the powers above N are bounded by the weighted norm at
radius λρ, section 9). My forecast for this run was Z between 1 and 3: wrong by 10¹⁵ for that reason.

**Run 2** (`--M2=65 --dN=70`, J_c = 90, 213 s, 0.63 GB): Z = 0.9511 (block 0.337, next to it 0.951 at j = 51 and μ = 1,
`high` 0.702, `wide` 0, ω 1.2×10⁻⁴), but R = 8.5×10⁻¹² because the center has 90 powers (the full certificate's own run
at J_c = 90 has R = 9.5×10⁻¹²), so r = 3.5×10⁻¹⁰ and Z + Cr = 1.69: DOES NOT CLOSE, exit 1.

**Run 3** (`nk_point.py I361-modes/center/inf130.json inf 60 19 --Jc=130 --Mc=31 --cut=31 --M2=65 --goal=1e-20`, the
center of the full run read at M_c = 31 and Newton to 3×10⁻²¹; 520 s, 0.81 GB): block 0.2923, next to it 0.7775 (at j =
61, μ = 1; cuts 0.26), `high` 0.571, `wide` 0 (M₂ = 65 ≥ 2M + 2), ω 1.3×10⁻⁴; Z = 0.7775, R = 1.16×10⁻¹⁵, C = 2.14×10⁹,
r = 1.04×10⁻¹⁴, R + (Z − 1)r + Cr²/2 = −1.16×10⁻¹⁵ < 0 and Z + Cr = 0.7775: **CLOSES** (exit 0): *certified* (by the
trusted code of A_all.md, with the cut and its tests of this section). The 31-harmonic system has one zero within
1.04×10⁻¹⁴ of a center whose Δ is 1.6438937451253575, the full center's to all printed digits; Δ_31 = 1.64389374512536 ±
6.96×10⁻¹⁵, an interval that contains the full solution's Δ. So M = 31 is closed by the program; the log is
`pilot_cut31_b.log` (to the raw-data repository by t5). My forecast was Z 0.95, 4 to 8 minutes and 1 GB; the run took
8.7 minutes and 0.81 GB, Z was 0.78. A block of M_b = 19 is enough here, and 126 runs of this kind (M = 9 to 259, this
one among them) are the finite list.

### 9.2 Small M, and Theorem A's zeros

Written by t5 after the runs of 2026-12-24 on dh170. Reviewed in
[A_all_truncation_review2.md](A_all_truncation_review2.md): it stands, and its corrections are in the text.

**The columns above M are not needed.** K_M maps every Y into the harmonics |μ| ≤ M, since its last product is cut
there. So each zero of F_M = 1 − K_M lies in the closed subspace of the Y with |μ| ≤ M, and F_M maps that subspace into
itself. A zero that is unique in the subspace's part of a ball is therefore unique in the whole ball. The
test of section 7 can be made on that subspace: the block and the diagonal A keep it, and the columns of 1 − X′F_M′ are
those with |μ| ≤ M. With `--cut=M` the program leaves the others out, and the matrices may end at M₂ = M. At M = 11 the
largest column left out is 2.08 (at j = 15, μ = 13), so with it the run does not close (`--mutate=beyond`
with M₂ ≥ 2M + 3, exit 1), and without it Z = 0.746. At M = 13 the runs with M₂ = 28 and M₂ = 13 give the same Z.

**Runs** (`data/trunc_cut.csv`, made by `trunc_cut_table.py`): J = 60, center to power 130, ρ = 41/1024. For M = 11:
`nk_point.py START inf 60 11 --Jc=130 --Mc=11 --cut=11 --M2=11 --goal=1e-30 --dN=70`, with START the full solution's
center or `conv.py`'s zero. It gives the digits below; the radius depends on `--goal` and `--dN`, and the file's
are from runs with others.

| M | Z | Δ_M | ω_M/ω∞ in Theorem A's unit |
|---|---|---|---|
| 1 | 0.390 | 2.115709672411595694 | 0.776994013609723957 |
| 3 | 0.547 | 1.618637987933936231 | 1.015603094857733296 |
| 5 | 0.616 | 1.645163152613229204 | 0.999228403206567783 |
| 7 | 0.685 | 1.643851727891098468 | 1.000025563199033433 |
| 9 | 0.724 | 1.643894663426293852 | 0.999999444352296912 |
| 11 | 0.746 | 1.643893737290170723 | 1.000000007731539448 |

Every odd M from 1 to 181 closes, and so do 199 and 259 (93 runs, the largest Z 0.780). Each row is one exact statement
for that M: one zero of F_M within the radius given in the file, *certified* by the trusted code of A_all.md with the
cut. [Theorem T′](A_all_truncation2.md) covers every odd M ≥ 135, so together **at D = ∞ the system with M harmonics has
a certified solution for every odd M**. The runs from M = 43 on start from the full solution's center. Uniqueness is
shown only within the ball in the file. At M = 7, X′
times 2.1 and the frequency moved by 10⁻⁶ do not close.

**Against Theorem A.** Theorem A(M) encloses the zeros of the jump conditions, by integrating the inner problem to ξ₁
and bounding its jumps. It shares the equations with this section, the start values (ten digits) and python-flint, and
no other program. The review compares all 20 coordinates (A, ω, B, C) at M = 1, 3, 5, 7 (`trunc_cut_zero_compare.py`),
and each lies in Theorem A's enclosure. In its unit ω∞ =
2π/1.64389375 its enclosures of ω/ω∞ contain the values here (`trunc_cut_table.py --against`, exit 0; with ω∞ taken from
the full solution all four rows differ, exit 1):

| M | Theorem A(M) | here |
|---|---|---|
| 1 | [0.776994013607438, 0.776994013612010] | 0.77699401360972396 |
| 3 | [1.0156030948, 1.0156030950] (the search box; the theorem's enclosure in A_M.md is 1.7×10⁻¹³ wide) | 1.01560309485773330 |
| 5 | [0.99922840320656, 0.99922840320657] | 0.99922840320656778 |
| 7 | [1.00002556319903, 1.00002556319904] | 1.00002556319903343 |

That is what [A_stokes_link.md](A_stokes_link.md) says must hold: at fixed M the center series converges exactly when
all S_ν vanish, *proved, conditional* on Braaksma's theorem. The agreement is a check of both certificates, not a proof
of the link.

### 9.3 The second echoing solution with 3, 5 and 7 harmonics

Written by t5 after the runs of 2026-12-24 on dh170. Reviewed in
[A_all_truncation_chain_review.md](A_all_truncation_chain_review.md): the closings stand, and its corrections are in the
text.

The full system has a second solution at D = ∞ ([A_all_second.md](A_all_second.md)). The M-harmonic systems have it too,
at M = 3, 5 and 7 (`data/trunc_cut_second.csv`; the center to power J + 50, M₂ = M, `--chain=1`, `--d1=70`):

| M | ρ | J | Z | radius | Δ_M | ω_M/ω∞ in Theorem A's unit |
|---|---|---|---|---|---|---|
| 3 | 1/34 | 150 | 0.7646 | 1.6×10⁻¹⁸ | 1.456587513619988900 | 1.128592504486398940 |
| 5 | 1/36 | 125 | 0.7739 | 2.5×10⁻¹⁸ | 1.490419064908381678 | 1.102974182701462319 |
| 7 | 1/36 | 125 | 0.8948 | 9.3×10⁻¹⁸ | 1.49755626780782508 | 1.0977175184251266 |

The full system's Δ is 1.496022781007737.

Commands, from `solver/inner_conv` (M = 5; 1 to 3 minutes, 0.2 GB; M = 3 takes 1.004/34, `--rho=1/34`, J 150 and
`--dN=180`, M = 7 takes the list 5,7):

```
python3 conv.py zero second 70 0.0278889 5 --out=START_second_5.npz
python3 nk_point.py START_second_5.npz inf 125 5 --Jc=175 --Mc=5 --cut=5 --M2=5 --chain=1 --rho=1/36 --goal=1e-28 --dN=160 --d1=70
python3 rounding_check.py START_second_5.npz 1/36 14 5 5 --cut=5
```

**What `--chain=1` changes.** Here ‖X′A‖ is about 10⁹, against 6×10⁴ at the first solution (M = 7), so three terms of
`bounds` that did not matter in section 9.2 are too large. The option is off by default. Changes 1 and 3 are
needed (M = 5 does not close without either); change 2 is not.

1. The rounding of the matrices was one norm for every column. It is now bounded column by column, by the same chain of
   products on the moduli of every operand (`Matrices.weighted`, as without `--cut`). The projected exponential is
   solved power by power (`propagate`), so an entry is a sum over paths, and a path that takes p steps has a relative
   error of at most (1 + g)^p − 1, with g the bound of one step. For g ≤ t this is at most (g/t)((1 + t)^p − 1), since
   the left side is convex in g and 0 at g = 0. So the chain on moduli is run with every step raised by 1 + t, t = ½,
   and multiplied by g/t (`Matrices.gamma`).
2. The column of ω takes its rounding from the same chain.
3. In `cut_exponential` the powers above N were bounded with the remainder of E inside the weighted norm. The function
   solves for E without its remainder and adds the remainder's effect as a separate term, so it is not needed there.

**Checks that can fail.**

| check | result | exit |
|---|---|---|
| `rounding_check.py START 1/36 14 5 5 --cut=5`: the float64 matrices against 80-bit ones, error / bound | 3.9×10⁻⁴ | 0 |
| the same with the bound divided by 10⁶ (`--mutate=gam`) | 391 | 1 |
| the same with the bound left out of `bounds` (`--mutate=gam_drop`), or with unit weights (`--mutate=wt_one`) | the charge test fails | 1, 1 |
| M = 5 with ω moved by 10⁻⁶ (`--mutate=shift`) | does not close | 1 |
| M = 5 with X′ times 2.1 (`--mutate=inverse`) | does not close | 1 |
| `trunc_cut_table.py --against=data/theorem_A_frequencies_second.csv` | M = 3 and 5 agree | 0 |
| the same with ω∞ from the full solution (`--mutate=unit`) | both differ | 1 |

Without the option the program prints the same lines as before it (M = 7, compared line by line). Two faults only lower
a bound (`--mutate=gam_drop`, `--mutate=wt_one`), so the program closes with them; `rounding_check.py` compares
what `bounds` charges with the bound, and fails with both. In 256-bit matrices the true error of 48 columns is at most
1.6×10⁻⁴ of the bound at M = 3, 5 and 7 (`chain_review_check.py`).

**Against Theorem A.** The zeros of the jump conditions at the second solution are certified at M = 3
([A_lemmas_M.md](A_lemmas_M.md) 7.2, box (10⁻¹⁷, 10⁻¹⁸)) and at M = 5 (#360, box 10⁻¹⁶), conditional on Braaksma's
theorem. The midpoints of their boxes for ω/ω∞ are 1.12859250448639894 and 1.10297418270146232, and lie in the
enclosures above. The two methods share the equations and no program.

**The third solution does not close this way.** At M = 3, ρ = 1/38, J = 180 (`--Jc=230 --dN=180`): ‖X′A‖ = 2×10¹¹ and
Z = 624. Of that 41 is the rounding of the matrices and the rest the program's allowance for its inputs, so either alone
is too large. It needs matrices in more than double precision.

## 10. Comparison (step 5)

`trunc_compare.py` solves the M-harmonic system with `conv.py`'s Newton (float64, J 46, ρ 0.05) for M = 1, 3, …, 31,
each from the last one's zero, and compares ω_M with the center's ω (`data/trunc_compare.csv`; ω = 3.82213590495805,
which the zero of F is within 2.2×10⁻¹⁵ of).

| M | \|ω_M − ω\| | ratio to the previous M |
|---|---|---|
| 1 | 0.852 | |
| 3 | 5.96×10⁻² | 14.3 |
| 5 | 2.95×10⁻³ | 20.2 |
| 7 | 9.77×10⁻⁵ | 30.2 |
| 9 | 2.14×10⁻⁶ | 45.8 |
| 11 | 1.82×10⁻⁸ | 117 |
| 13 | 6.39×10⁻¹⁰ | 28.5 |
| 15 | 3.02×10⁻¹¹ | 21.2 |
| 17 | 5.5×10⁻¹³ | 54.6 |
| 19 to 31 | 2×10⁻¹⁴ to 2×10⁻¹³ | the float64 floor |

It falls at every step to M = 21 (a factor 14 to 117 per step of 2 up to M = 17, about e^(1.8) per harmonic on average)
and then sits at the float64 floor, which is about 10⁻¹³ in ω (M = 1 is run at J 34, ρ 0.1; the others at J 46, ρ 0.05).
It is not compared with Theorem T's 1.55×10⁻¹⁴: the theorem holds for M ≥ 261, and 1.55×10⁻¹⁴ is below the floor of
these rows, so no row can test it. The decay seen is about six times the σ = 0.3 of the proof's estimates. The proof
does not reach it: it stops at a weight near 0.3 (section 8) and has no weighted certificate (section 7.4).

## 11. What it says about S_ν (step 6)

For odd M ≥ 261, x_M is a real zero of F_M. By Lemma 0 its coefficients solve the M-system with a series that converges
for |u| < ρ. By [A_stokes_link.md](A_stokes_link.md) Corollary 4, *conditional* on H1 for that M (`conv.py`'s system is
the model of A_lemmas_M.md section 1: *proved*, section 2), a convergent center series is equivalent to y⁺ ≡ y⁻, i.e.
S_ν^(M) = 0 for every odd ν ≤ M, at the profile (A, ω, B_ν, C_ν) read from Y_M(0, ·) and ω_M. So:

- *Follows* (conditional on H1(M)): for every M ≥ 261 the point x_M is a zero of all S_ν^(M) at once, within 1.55×10⁻¹⁴
  of the full solution's profile and period, and the profiles Y_M(0, ·) converge to the full solution's Y(0, ·) (section
  7.3).
- Does not follow: (a) any statement about the S_ν of the full problem, which A_stokes_link.md section 4.2 items 1 to 4
  say is not defined; (b) that these zeros are simple zeros of S^(M) from this note alone (A_lemmas_M.md section 4.2
  certifies that for M ≤ 7 only). The lemma of [A_simple_zero.md](A_simple_zero.md) gives it at every M that closes,
  *conditional* on H1 for the M-harmonic system and its doubled system (reviewed in
  [A_simple_zero_review.md](A_simple_zero_review.md)); (c) a bound on S_ν^(M) at points near x_M uniform in M: Lemma C
  of A_stokes_link.md has K ≥ (M + 1)ω, so u₁ shrinks with M; (d) the Stokes weights e^(π|ν|ω/2) against the decay of
  the harmonics, the original form of P6 (P6_scope.md). This is the convergent-series form of the uniformity, not the
  Stokes form.

## 12. Wrong or unclear in the notes

- The task text gives |X′A| = 7×10⁴; the log of the run has 5.95×10⁴.
- A_stokes_link.md section 4.2 item 5 says to run `nk_cert.py`'s contraction for the M-model. What section 7 does is
  different: the constants of the full certificate are reused and the difference is bounded, so that one certificate
  serves every M ≥ M₀.
- A_stokes_link.md section 4.1 said that `conv_mp.py`'s system is the M-model of A_lemmas_M.md by reading. The
  identification of `conv.py` with that model is now *checked symbolically* (section 2).

## 13. Reproduce

From `solver/inner_conv`, after `git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../../choptuik-large-d-raw`
(the files named in section 8):

    python3 trunc_fm.py 3 30                      about 2 s, exit 0 (also 5, 7); --mutate=cutE|nocutc|end|wrongM exit 1
    python3 trunc_check.py                        5 s, exit 0; --mutate=nosource|colshift exit 1
    python3 trunc_check.py --center=../../../choptuik-large-d-raw/I361-modes/center/inf130.json      1 min, exit 0; --mutate=tiny exit 1
    python3 trunc_norms.py ../../../choptuik-large-d-raw/I361-modes/center/inf130.json data/trunc_norms.json      12 s; --mutate=unweighted exit 1
    python3 trunc_bound.py ../../../choptuik-large-d-raw/I361-modes/single_D/inf130.log data/trunc_norms.json data/trunc_bounds.csv     2 s, M0 = 261; --mutate=XA --Mmax=701 exit 1 in 2 min
    python3 trunc_compare.py data/trunc_compare.csv data/trunc_norms.json      3 min; --mutate=shift exit 1
    python3 conv.py zero first 46 0.0402 5,7,9 --out=START_m9.npz
    python3 trunc_cut_check.py START_m9.npz       3 s, exit 0; --mutate=leibniz|full exit 1

The code needs no 80-bit `np.longdouble`.
