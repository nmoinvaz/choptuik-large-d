# The convergent center series and the selection rule S = 0, at fixed M (#364, #361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Reviewed in
[A_stokes_link_review.md](A_stokes_link_review.md), whose edits are in this text. Status words as in
[AGENTS.md](../AGENTS.md). Nothing here says a result is new. Code: `solver/inner_conv/stokes_link.py`, data
`solver/inner_conv/data/stokes_link.csv`.

## Verdict

1. **Fixed M, both directions: *proved*, *conditional* on Braaksma's theorem in the form (H1) of section 1.4.** For the
   M-harmonic inner system with data (F, ω), the formal series at the center converges if and only if y⁺ ≡ y⁻, the
   reading of "every S_ν = 0" in Theorem A(M) ([A_lemmas_M.md](A_lemmas_M.md) lines 630–650, 1242). Direction 1
   (convergent ⇒ y⁺ ≡ y⁻) is Watson's uniqueness, section 2. Direction 2 (y⁺ ≡ y⁻ ⇒ convergent) is route (a), section
   3.1: the lateral sums glue to a single-valued bounded function on a punctured disc. No bridge equation, no
   resurgence, no type bound.
2. **The nonlinear Stokes step is *proved* by a Gronwall lemma (Lemma C, section 3.2), not cited.** A nonzero difference
   of the lateral sums is at least e^(−1/(2u)) times a power, so "the first exponential is absent" means y⁺ ≡ y⁻. Costin
   1998 cannot be cited: its hypothesis (a2) excludes zero and repeated eigenvalues, and both occur (section 1.3).
3. **What follows (section 4).** The certified zeros of Theorem A(M), M = 1, 3, 5, 7, are solutions analytic at the
   center of the M-harmonic system, and a convergent-series solution inside a certified box is that zero. At M = 1 and 3
   the zero of the closed series system lies inside the certified box (C8).
4. **M = ∞: the link stops, and section 4.2 says where.** No Braaksma theorem for the infinite system; Lemma C's
   constant grows like Mω; direction 1 survives only as a definition; the sums need F analytic in a strip of about 6,
   the zeros' F has about 1.43.
5. **Checks (section 5): exit 0 at M = 1 and 3, exit 1 for each mutation.** The series has radius 0.104 at the M = 1
   zero and 0.086 at the M = 3 zero, and there y⁺ by integration equals its sum to 2.6×10⁻¹⁵ and 1.1×10⁻¹¹. Off the zero
   the late coefficients follow the predicted exponents. At M = 1 the lateral jump equals 2πi e^(−1/(2u)) Σ a
   (2u)^(−γ+m), with no fitted constant, to 6×10⁻⁴ at u = 0.04 (`stokes_link_check.py`, a second program). At M = 3
   another program finds the same at u = 0.02 and 0.01 ([A_stokes_link_review.md](A_stokes_link_review.md), Three
   harmonics).
6. **The weakest point is H1.** Braaksma's Definition 2 and Theorem 1 (pp. 523–525) take the singular directions from
   the eigenvalues of the invertible leading matrices, here ½ I. They ask nothing of the multiplicity or of the level-0
   block ([review](A_stokes_link_review.md), point 1). The Gevrey-1 bound is not printed there; it follows from
   1-summability. The numerical fit, no other Borel singularity with |ζ| below about 0.7, is a cross-check.
7. **Read, not read.** *Read*: Costin 1998, hypotheses and theorems (arXiv HTML, characters 0 to 100 000 of 193 245,
   through the fetch tool); Braaksma 1992, pp. 517 and 521–525 (page images, by the reviewer). *Not read*: Braaksma's
   proof (sections 3 to 8), Watson's lemma (proved in section 2), Levinson's theorem (cited in section 1.2), Costin's
   book chapter 5.

## 1. Set-up

### 1.1 The system and the free data

With z = ξ² = u, D = ξP, S = zQ, V = Q − (1 + s_μ)P, s_μ = iμω, Ê = [P²/2], the M-harmonic model (odd |μ| ≤ M for P, Q,
V, even |ν| ≤ M + 1 for C, every product projected onto its result's harmonics) is
([A_lemmas_M.md](A_lemmas_M.md) lines 64–84; the same system as `lateral_np.py`, line 5 of its docstring)

```math
P' = \frac{V + [(C-1)Q]}{2z},\qquad V' = \frac{V}{2z^2} + \frac{[(C-1)Q] + [(C-1)W]}{2z^2} + \frac{-(2+s_\mu)Q - (1+s_\mu)W + [C\hat E P]}{2z},
\qquad C' = \tfrac12[C\hat E],
```

W = V + [(C − 1)Q]. Multiplying by u², it is u²Z′ = H(u, Z) with H polynomial and Z = (P_μ, V_μ, C_ν) of dimension 3M +
4 ([C_selection.md](C_selection.md) lines 294–316 for the same system in the variables y, σ, c). The P and C rows of H
are O(u) and O(u²). Only the V rows have an O(1) part, and its linear term is V/2 with the same ½ for every μ.

**The formal series.** The data are F (the odd harmonics, D_(0,μ) = 2F_μ) and ω. Put a = (P(0) = 2F, V(0) = 0, C(0) =
1). Then H(0, a) = 0, and the recursion with divisors 2j + 1 + iμω (nonzero for real ω) gives exactly one formal
solution Ẑ = Σ Z_j u^j ([C_selection.md](C_selection.md) lines 300–316; `conv_mp.py`, `Series.run`). Its P-component is
the series of `conv_mp.py` and of `solver/inner_borel/inner_series.py`, D_(j,μ) the coefficient of ξ^(2j+1) in y. Check
C7: the two codes give the same D_(j,1), j ≤ 30, to a relative 10⁻³⁵⁰ at M = 1 and 10⁻⁴³⁸ at M = 3, the rounding of 1200
and 1500 bits (they share only the equations). It is also the series of [A_all.md](A_all.md) section 1 at e = 0 (Y = Σ
Y_(j,μ)u^j, (2T + 1 + ω∂_θ)Y = cZ), cut to M harmonics. So (i) the convergent series of A_all.md and (ii) the formal
series whose multipliers are S_ν are one object, for each M, with the same gauge Y_(0,1) + Y_(0,−1) = 0. At M = ∞ (i) is
not the M-model's series; section 4.2.

### 1.2 The sums and the multipliers

y± are the lateral sums on arg u = 0: the Borel–Laplace sums in directions d = 0⁺ and 0⁻ (the repository's y⁺ is the
continuation from arg ξ = 3π/8, arg u = 3π/4, where e^(−1/(2u)) is large, along the arc to the real axis; there is no
singular direction between). The jump is Δ = Z⁺ − Z⁻ on u > 0. [C_selection.md](C_selection.md) lines 712–718 states the
domains: Z⁺ is analytic and asymptotic to Ẑ on −π/2 < arg u < 5π/2, Z⁻ on −5π/2 < arg u < π/2.

**Three readings of "S_ν = 0 for every ν",** all used in the notes: (D1) y⁺ ≡ y⁻, equivalently Δ ≡ 0 (Theorem A(M),
lemma 6a(M): J_(D,μ)(ξ₁) = 0 for μ = 1, …, M ⇔ ψ ≡ 0 ⇔ y⁺ ≡ y⁻, [A_lemmas_M.md](A_lemmas_M.md) line 649, *certified* at
M = 3, 5, 7 and for M = 1 in [A_certify.md](A_certify.md) §11); (D2) the first exponential is absent: Δ =
O(e^(−(1/2+ε)/u)) for some ε > 0 ([C_selection.md](C_selection.md) §4.1: the multiplier is the coefficient of the first
term of the difference); (D3) the vector c of coefficients in Δ = e^(−1/(2u))u^(B)(c + o(1)). Section 3.2 proves D1 ⇔
D2. D3 ⇔ D2: with Δ = (x, f), g = e^(1/(2u))f and |x| ≤ 16Ku|f| (Lemma C), u g′ = (B + E)g with E = O(u). Levinson's
theorem (Coddington and Levinson, chapter 3, Theorem 8.1) gives g = u^B(c + o(1)) with solution ↦ c a bijection, so
c = 0 gives f ≡ 0 and Δ ≡ 0. Theorem A(M) proves D1. D1 ⇒ D3 is trivial, and D3 ⇒ D1 is this step.

### 1.3 Singular directions, resonance, weights, and what fails for Costin

A₀ = ∂_Z H(0, a) is block lower triangular for (slow = P, C; fast = V): zero rows for P and C, ½ on the V block, some
coupling B from C into V ([δC Q₀]/2). Its eigenvalues are 0 (multiplicity 2M + 3) and ½ (multiplicity M + 1), the blocks
have disjoint spectra, so A₀ is diagonalizable by a constant matrix. Consequences:

- **Level and directions.** After that change of basis the slow rows are still O(u) (they were O(u) in every column), so
  the slow block is regular singular: no fractional slopes, one level, k = 1. Braaksma's Definition 2 (p. 525) makes the
  singular directions those of ξ with ξ an eigenvalue of the leading matrix ½ I. The only exponential is e^(−1/(2u));
  the Borel singulants are k/2, k ≥ 1, all on arg ζ = 0 ([C_selection.md](C_selection.md) lines 712–714). So arg u = 0
  is the only singular direction. *Numerical evidence* that nothing else is near: the late coefficients fit to 2.5×10⁻³²
  with the modes at ζ = ½ alone, which excludes another singularity with |ζ| below about 0.7 (constants of order 1
  assumed; ζ = 1 gives 2⁻ʲ, below the fit).
- **Resonance with iμω, Stokes weights.** The slow homogeneous solutions u^(−(1+iμω)/2) are not in the formal series;
  the iμω enter only the exponents of the fast solutions, e^(−1/(2u))u^(E_k/2), E_k the eigenvalues of −2iω diag(ν) +
  2T(F²) (`inner_borel/inner_stokes.py`, `transport_modes`), and move no Borel singularity. A sum at arg u = φ carries
  e^(μωφ/2) on harmonic μ ([A_lemmas_M.md](A_lemmas_M.md) lines 90–98): that sets the size of S_ν, not the existence of
  the sums.
- **Rank, leading matrix, exponents.** The system is of Poincaré rank 1 in u (u²Z′ = H). A₀ is diagonalizable, not
  diagonal in (P, V, C). The algebraic exponents are E_k/2 (k = 1, …, M + 1), complex and distinct at the zeros (rows
  `exponent` of the CSV); Lemma C uses only |u^(E_k/2)| ≤ u^(−K).
- **Costin 1998 (read).** Its hypotheses (a2): the eigenvalues of Λ̂ are ℤ-linearly independent, in particular nonzero.
  Here ½ occurs M + 1 times and 0 occurs 2M + 3 times. So its Theorems 1 to 5 do not apply, and the nonresonance fails.
  Braaksma's theorem is used instead; the transseries step is replaced by Lemma C.

### 1.4 The theorem used

**(H1) Braaksma 1992**, pp. 517, 523 and 525. Theorem 1 with Definition 2: the singular directions of level k are the
directions of ξ with kξᵏ an eigenvalue of an invertible leading matrix A_j, whatever its multiplicity. The level-0 block
is unrestricted. Corollary: the multisums exist on every sector that holds no pair of Stokes directions arg ξ ± π/(2k),
the sectors below. The Gevrey-1 bound is part of 1-summability (Nevanlinna) and is not printed there. The system is
x^(ν+1)y′ = F(x, y) with ν = 1, F analytic near (0, a) (here polynomial), and a formal power-series solution with c₀ =
a: all hold. Used in this form, on the Riemann surface of log u, for every η > 0 ([C_selection.md](C_selection.md) lines
712–718, which is what "1-summable in every direction except arg u = 0" says): Z⁺ is analytic on {0 < |u| < r_η, −π/2 +
η < arg u < 5π/2 − η}, solves the system, and has Ẑ as asymptotic expansion of Gevrey order 1 on every closed subsector,
|Z⁺ − Σ_{j<N} Z_j u^j| ≤ C K^N N! |u|^N; Z⁻ is the same on −5π/2 + η < arg u < π/2 − η. That (0, 2π) holds no other
singular direction is section 1.3.

## 2. Direction 1: a convergent series gives y⁺ ≡ y⁻

**Theorem 1** (*proved*, given H1). If Ẑ has radius ρ > 0 then Z⁺ = Z⁻ = the sum of Ẑ. Hence Δ ≡ 0, y⁺ ≡ y⁻ and every
S_ν = 0 in the readings D1, D2, D3.

*Proof.* Let Z_c(u) = Σ Z_j u^j on |u| < ρ. H(u, Z_c) − u²Z_c′ is analytic with Taylor series zero, so Z_c solves the
system. Let f = Z⁺ − Z_c on {|u| < min(ρ, r_η), −π/2 + η < arg u < 3π/2 − η}, a sector of opening 2π − 2η > π. Both have
Ẑ as expansion: Z⁺ with Gevrey bounds by H1, Z_c with the geometric bound |Z_c − Σ_{j<N} Z_j u^j| ≤ C ρ′^(−N)|u|^N. So
|f| ≤ C K^N N! |u|^N for every N; with N ≈ 1/(K|u|),
|f(u)| ≤ C′e^(−b/|u|), b = 1/(eK). *Watson's lemma* (proved here): let g(v) = f(1/v), analytic and bounded on |v| > R in a sector of
opening θ₀ > π with |g| ≤ C′e^(−b|v|). With w = v^(π/θ₀) (the sector rotated to be symmetric) it is bounded and analytic
on Re w > R′ with |g| ≤ C′e^(−b|w|^p), p = θ₀/π > 1. A bounded analytic function on a half plane that is not zero has
∫ log|g(iy)|(1 + y²)⁻¹dy > −∞; here the integral is −∞. So g ≡ 0 and Z⁺ = Z_c. The same argument gives Z⁻ = Z_c. ∎

Used: H1 for the two sums only, no condition on the eigenvalues. Opening > π is what makes the sum unique
([C_selection.md](C_selection.md) line 719).

## 3. Direction 2: y⁺ ≡ y⁻ gives a convergent series

### 3.1 Route (a): the sums glue (*proved*, given H1)

**Theorem 2.** If Z⁺ = Z⁻ on 0 < u < r (that is, y⁺ ≡ y⁻) then Ẑ converges.

*Proof.* Z⁺ and Z⁻ are analytic on the common sector −π/2 + η < arg u < π/2 − η and agree on its real segment, so they
agree there, and glue to one analytic Z̃ on −5π/2 + η < arg u < 5π/2 − η, |u| < r_η, which solves the system and has Ẑ
as Gevrey-1 asymptotic expansion on every closed subsector (the closed subsectors of the union lie in a union of closed
subsectors of the two). Put f(u) = Z̃(ue^(2πi)) − Z̃(u) on −5π/2 + η < arg u < π/2 − η, a sector of opening 3π − 2η.
Both terms have Ẑ as Gevrey-1 expansion there, so f has the zero expansion with Gevrey bounds on a sector of opening
more than π, and f ≡ 0 by Watson's lemma (section 2). So Z̃ is 2π-periodic: a single analytic function Z on 0 < |u| <
r_η. Z − Z_0 = O(u) on a closed sector of opening more than 2π, hence on the circle, so Z is bounded and the singularity
at 0 is removable. Its Taylor series at 0 is its asymptotic expansion, Ẑ. So Ẑ converges, with radius at least r_η. ∎

Used: H1 for Z⁺ and Z⁻ (including the one singular direction). No type bound: boundedness near 0 comes from the Gevrey
asymptotics on the sectors. The two sums are one function seen from two sides, Z⁺(ue^(2πi)) = Z⁻(u); y⁺ ≡ y⁻ is its
single-valuedness around u = 0.

### 3.2 From the first exponential to y⁺ ≡ y⁻ (*proved*, given H1)

Δ = Z⁺ − Z⁻ is analytic on a sector around arg 0, and by H1 on the overlap of the sectors of Z⁺ and Z⁻ it has the
zero expansion with Gevrey bounds, so |Δ| ≤ C e^(−a/u) for some a > 0 on (0, u₀]. It solves a linear equation:

```math
u^2\Delta' = \tilde A(u)\,\Delta,\qquad \tilde A(u) = \int_0^1 H_Z(u, Z^- + t\Delta)\,dt = A_0 + uR(u),\quad \|R\| \le K,
```

since Z⁻ and Δ are a + O(u) and O(u), and H is polynomial. In the basis that diagonalizes A₀ (section 1.3) write Δ = (x,
f), x slow (dimension 2M + 3), f fast (M + 1), norms Euclidean. Then

```math
u^2x' = u(R_{xx}x + R_{xf}f),\qquad u^2f' = \tfrac12 f + u(R_{fx}x + R_{ff}f),\qquad \|R_{\cdot\cdot}\| \le K.
```

**Lemma C** (*proved*). Let K bound every block of R. If Δ ≢ 0 solves this on (0, u₀] with |Δ| = O(uᴺ) for every N, then
there are κ > 0 and u₁ > 0 with
|Δ(u)| ≥ κ e^(−1/(2u)) u^K for 0 < u ≤ u₁ (K as above).

*Proof.* Let u₁ ≤ 1/(16K). If f ≡ 0 on an interval, it is zero (analytic), and |x|′ ≥ −(K/u)|x| gives |x| ≥ cu^K,
against the decay; so f ≠ 0 except at isolated points. Where f ≠ 0 put r = |x|/|f|. From the equations, with |f|′ =
Re⟨f, f′⟩/|f|,

```math
|x|' \le \tfrac Ku(|x| + |f|),\qquad |f|' \ge |f|\Big(\tfrac{1/2 - Ku}{u^2} - \tfrac{Kr}{u}\Big),\qquad |f|' \le |f|\Big(\tfrac{1/2 + Ku}{u^2}\Big) + \tfrac{K|x|}{u}.
```

(1) For 16Ku ≤ r ≤ 1: r′ ≤ 3K/u − 3r/(8u²) ≤ −3r/(16u²) < 0. So where r ≥ 16Ku, r grows at least like exp(3/(16u)) as u
falls, the set stays invariant, and r reaches 1. (2) At r = 1 the same bound gives r′ < 0, so r cannot fall below 1
again as u falls; for r ≥ 1, |x|′ ≤ (2K/u)|x|, so |x(u)| ≥ |x(u_*)|(u/u_*)^(2K), which contradicts the decay. Hence r(u)
< 16Ku for all u ≤ u₁ with f(u) ≠ 0. (3) Then |x| ≤ 16Ku|f| and |f|′ ≤ |f|((1/2 + Ku)u⁻² + 16K²), so
|f(u)| ≥ |f(u₁)|e^(−1/(2u) + 1/(2u₁))(u/u₁)^K e^(−16K²u₁), and |Δ| ≥ |f|. ∎

**Proposition 3** (*proved*, given H1). D1 ⇔ D2. *Proof.* D1 ⇒ D2 trivially. If D2 holds and Δ ≢ 0, Lemma C (its decay
hypothesis holds, since Δ = O(e^(−a/u))) gives |Δ| ≥ κe^(−1/(2u))u^K, against Δ = O(e^(−(1/2+ε)/u)). ∎

Where the nonlinearity went: the terms e^(−k/(2u)), k ≥ 2, of the transseries sit inside Ã's dependence on Δ, and Lemma
C does not need them. It needs the fast block to have the scalar leading matrix ½ I: with two fast rates ½ and 1 the
bound is false ((0, e^(−1/u)) solves it). Used: A₀ diagonalizable with spectra {0}, {½}; slow rows O(u); R bounded
(fixed M; K of order Mω from the entries iμω).

### 3.3 Route (b), through the Borel transform

B(ζ), the Borel transform of Ẑ, is singular on [½, ∞) only (H1, section 1.3), and Δ is the Laplace integral of its
discontinuity there. So Δ ≡ 0 makes B entire. Convergence needs B of exponential type, which Δ ≡ 0 does not give: it
needs a growth bound of B at infinity in every direction, the bound route A3 of [PROOF.md](../PROOF.md) is still
trying to prove for S₁. Route (a) gets it free (boundedness near u = 0 on the sectors). **(a) is cleaner.** Left
open by (b): the type bound, and that B has no other branch at finite distance.

## 4. What follows

### 4.1 At fixed M

**Corollary 4** (*proved*, given H1 and the certificates). For the M-harmonic system with real F and ω (only then is y⁻,
the reflection of y⁺, the lateral sum Z⁻), (F, ω) has a convergent center series ⇔ y⁺ ≡ y⁻ ⇔ S_ν = 0 for all odd ν ≤ M.
So: (a) the zero x* of Theorem A(M), M = 1, 3, 5, 7 ([A_lemmas_M.md](A_lemmas_M.md) lines 1226–1252,
[A_certify.md](A_certify.md) §11.7), is a solution analytic at the center, with positive radius (Theorem 2); (b) a point
of a certified box whose series converges is x* (uniqueness in the box); (c) the Jacobian of the multipliers at x* is
nonsingular ([A_lemmas_M.md](A_lemmas_M.md) §4.2). That the system of `conv.py` (of which `conv_mp.py` solves the first
coefficients) is the M-model of A_lemmas_M.md §1 is *proved* in [A_all_truncation.md](A_all_truncation.md) section 2
(reviewed, point 1 of [A_all_truncation_review.md](A_all_truncation_review.md)) and *checked symbolically* under the
product projections by `trunc_review_model.py`; the cut order is [[CÊ]P]
([A_cut_second_review.md](A_cut_second_review.md) section 1). It is a condition of the corollary where the corollary is
used for M > 7. C8: the zero of the closed series system lies in the certified box at M = 1 (A 2.542148047616561 in
2.54214804761338 to 2.54214804761975; ω/ω∞ 0.776994013609724 in 0.776994013607438 to 0.776994013612010) and at M = 3
(rows `in_certified_box`). A midpoint in an enclosure: *numerical evidence* that the selections agree, and with the
systems the same, an identity.

### 4.2 At M = ∞ (this step fails, and why)

[A_all.md](A_all.md) gives one solution with a convergent series in all harmonics
([ALL_HARMONICS_MAP.md](../notes/ALL_HARMONICS_MAP.md) T1 to T3). Neither direction can be run for it:

1. **No theorem makes the sums exist.** For M = ∞ the system is u²Z_u = H + uω∂_θ(·), a PDE in (u, θ) with an unbounded
   operator. Braaksma's theorem is for finite ODE systems. Costin–Tanveer's Borel summability for PDEs (the nearest
   tool, *not read*) needs data analytic in a strip, and the next item says what strip.
2. **The strip.** A sum at arg u = φ carries e^(μωφ/2) on harmonic μ. Z⁺ is defined over an angle of 3π, so the
   harmonics needed are up to e^(5πμω/4); [INNER_STOKES.md](../notes/INNER_STOKES.md) says S(θ₀) needs F continued to
   |Im θ| = πω/2, about 6.0 at ω∞ (4.66 at the M = 1 zero). The harmonics of F at the zeros fall by 0.057 per step of
   two (`zeros_by_M.csv`, column `ratio_F`; rows `strip` of the CSV): a strip of about 1.43. A_all.md proves the
   solution smooth in θ, not analytic in a strip of 6.
3. **Lemma C's constant.** K ≥ (M + 1)ω from the entries iμω of R, so u₁ = 1/(8K) → 0 as M → ∞. There is no
   M-independent range.
4. **Direction 1 survives only as a definition.** Watson's lemma holds for Banach-valued functions: lateral sums that
   exist in a space where the series converges equal its sum. Whether they exist for the A_all solution is gap (a) of
   [C_selection.md](C_selection.md).
5. **The truncations do not converge to T1 by a theorem.** The M = 7 zero has ω/ω∞ = 1.0000255632 and T1's center
   1.0000000030; the zeros fall geometrically with M ([ALL_HARMONICS_MAP.md](../notes/ALL_HARMONICS_MAP.md) §3 table,
   *numerical evidence*). The step that would give existence of S^(M)-zeros near T1's center for all M ≥ M_c: run
   `nk_cert.py`'s contraction for the M-model with M ≥ M_c instead of the full map. It is not written. With Corollary 4
   each such zero is a zero of S^(M).

At M = ∞ the link stays R-conv as the definition, with Theorems 1 and 2 as its meaning at each M.

### 4.3 Sentences that change status

The diff is in the report. [PROOF.md](../PROOF.md) lines 296–313 (add: for fixed M the multipliers all vanish exactly
when the series converges); [ALL_HARMONICS_MAP.md](../notes/ALL_HARMONICS_MAP.md) lines 17–21 and 200–216 (both
arguments *proved*, *conditional* on Braaksma); [CONVERGENT_SERIES.md](../notes/CONVERGENT_SERIES.md) section 1. Not
changed: M = ∞, Theorem B(1), A2f.

## 5. Checks (`stokes_link.py`)

`python3 stokes_link.py M data/stokes_link.csv` from `solver/inner_conv`, M = 1 and 3, one CSV for both. Python-flint at
1200 bits (M = 1) and 1500 (M = 3); the lateral jump from `lateral_np.py` in float64. It needs no 80-bit longdouble.
Every number below is a row of the CSV. No ± is quoted: each entry is a computed value (midpoints, not enclosures). Pass
criteria were written before the final runs (`forecast.md`; two were changed, below). The zero is Newton to
2^(−0.9·prec) at closure depth 200; the coefficients below j = 100 agree with those from depth 160 to 10⁻⁸⁸ (C0).

| criterion | M = 1 | M = 3 |
|---|---|---|
| C1 radius at the zero: max of \|D_(j+1)\|/\|D_j\|, j 60 to 120 (2j would be 120 to 240); ρ from ratios / from the pair fit | 17.96; 0.1039 / 0.1039 | 11.73; 0.0864 / 0.0867 |
| C1b ratio/j at j = 250, δ off the zero (2 at the limit; 2(1 + γ/j) = 1.97) | 1.970 to 1.990 | 1.975 to 1.976 |
| C2 fit with γ_k = ½ − E_k/2: residual; change of the amplitudes between two windows, relative to the largest (per mode) | 2.5×10⁻³²; 8.5×10⁻¹³ (2.8×10⁻¹²) | 6.0×10⁻⁹⁸; 2.9×10⁻¹² (1.0×10⁻⁴) |
| C3 link: leave-one-out misfit of JD₁ = Σ κ_k a_k r₁^(E_k), δ = 10⁻³ / 10⁻⁴ (M = 1), 10⁻⁶ / 10⁻⁷ (M = 3) | 1.0×10⁻² / 1.0×10⁻³ | 1.2×10⁻³ / 1.2×10⁻⁴ |
| C4 \|a(δ)\|/\|a(δ/10)\| (10 expected) | 10.08 | 10.000 |
| C6 \|JD₁\| at the zero over at the first δ | 4.6×10⁻⁹ | 4.2×10⁻⁹ |
| C7 same series from `inner_series.py` | 10⁻³⁵⁰ (1200 bits) | 10⁻⁴³⁸ (1500 bits) |
| C8 zero in the certified box | yes, both | yes, both |
| C9 at the zero, y⁺₁(ξ = 0.25) by integration against the series summed at u = 0.0625: relative difference | 2.6×10⁻¹⁵ | 1.1×10⁻¹¹ |

What C3 tests: smoothness only. The points span 2 (M = 1) or 4 (M = 3) real directions, so the 2 or 4 complex κ_k match
any first-order jump. What is left is second order, O(δ) for every C² function: a made-up smooth function in place of
JD₁ gives a misfit of 7.6×10⁻² against 2.7×10⁻² at M = 1, and 6.0×10⁻⁴ against 1.2×10⁻³ at M = 3
(`stokes_link_check.py --vacuity`). The link is tested by `stokes_link_check.py` K5: with the exponents from the
linearization and no fitted constant, Δ = Z⁺ − Z⁻, integrated from both sides, equals 2πi e^(−1/(2u)) Σ a (2u)^(−γ+m)
to 6×10⁻⁴ at u = 0.04 (M = 1 only).

C2 can fail: moving every exponent by ε changes the amplitudes by 0.19ε, 1.9×10⁻⁹ at ε = 10⁻⁸, against its limit 10⁻⁹.
At M = 3 the weak modes, 10⁻⁷ of the largest where only S₃ moves and 10⁻⁵ along A and ω, are seen only to about 10⁻³ to
10⁻² (an estimate).

**Two criteria were changed after data.** (i) C2 measures the amplitudes' change against the largest amplitude: where
only S₃ moves, the ν = ±1 amplitudes are 10⁻⁷ of the ν = ±3 ones, and per mode their change is 10⁻⁴ at M = 3 (the fit
residual is 10⁻⁹⁸; the conditioning of a weak mode, not the exponents). (ii) At M = 3 the link was first run at δ = 10⁻³
and 10⁻⁴ and failed (misfit 1.6 and 0.13, κ₀ changed by a factor 2): there |JD₁| = 9 and 0.9, as large as y, and the
model linear in S cannot hold (the misfit divided by |JD₁| is 0.17 and 0.14). It passes at δ = 10⁻⁶ and 10⁻⁷ (|JD₁| =
10⁻² and 10⁻³), as forecast in `forecast.md` before that rerun. Raw: `sl_M3_delta1e-3.log` in the raw-data folder
`I364-sprite-link/`.

**Mutations,** exit 1 each. M = 1, δ = 10⁻³: `--mutate=sign` (γ = ½ + E/2) fails C2 (2.2 against 8.5×10⁻¹³) and C3
(0.19); `--mutate=shuffle` (the jump of another point) fails C3 (3.5); `--mutate=sum` (C9 with a point off the zero)
fails C9 (3.6×10⁸²). M = 3, δ = 10⁻⁶: `sign` fails C2 (2.5 against 2.9×10⁻¹², C3 passes there), `shuffle` fails C3 (31).
The residual alone is no test of the exponents: 16 free amplitudes fit any smooth sequence on the window (with the sign
flipped it is still 10⁻²¹); the window change is.

## 6. Open

- H1 is a cited theorem: its statement was read, its proof was not.
- Lemma C and Theorems 1, 2: read by one reviewer, no second proof. The second program at M = 3 is numerical evidence
  for the jump, not a second proof. Lemma C is qualitative; its instance with constants is the flat estimate and the
  backward flow of A_lemmas_M.md §4.
- Section 4.2, items 1 to 5.

## References

Braaksma, Ann. Inst. Fourier 42 (3) (1992) 517–540; Costin, Duke Math. J. 93 (1998) 289–344; Sokal, J. Math. Phys. 21
(1980) 261–263 (Watson; not read). Verified entries: [C_selection.md](C_selection.md) References,
[REF_CHECK.md](../notes/REF_CHECK.md).
