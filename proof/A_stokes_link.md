# The convergent center series and the selection rule S = 0, at fixed M (#364, #361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. **Not reviewed.** Status words as in
[AGENTS.md](../AGENTS.md). Nothing here says a result is new. Code: `solver/inner_conv/stokes_link.py`, data
`solver/inner_conv/data/stokes_link.csv`.

## Verdict

1. **Fixed M, both directions: *proved*, *conditional* on Braaksma's theorem in the form (H1) of section 1.4.** For the
   M-harmonic inner system with data (F, ω), the formal series at the center converges if and only if y⁺ ≡ y⁻, the
   reading of "every S_ν = 0" in Theorem A(M) ([A_lemmas_M.md](A_lemmas_M.md) lines 630–650, 1242). Direction 1
   (convergent ⇒ y⁺ ≡ y⁻) is Watson's uniqueness, section 2. Direction 2 (y⁺ ≡ y⁻ ⇒ convergent) is route (a), section 3.1:
   the lateral sums glue to a single-valued bounded function on a punctured disc. No bridge equation, no resurgence, no type
   bound.
2. **The nonlinear Stokes step is *proved* by a Gronwall lemma (Lemma C, section 3.2), not cited.** A nonzero difference of the
   lateral sums is at least e^(−1/(2u)) times a power, so "the first exponential is absent" means y⁺ ≡ y⁻. Costin 1998 cannot be
   cited: its hypothesis (a2) excludes zero and repeated eigenvalues, and both occur (section 1.3).
3. **What follows (section 4).** The certified zeros of Theorem A(M), M = 1, 3, 5, 7, are solutions analytic at the center of the
   M-harmonic system, and a convergent-series solution inside a certified box is that zero. At M = 1 and 3 the zero of the
   closed series system lies inside the certified box (C8).
4. **M = ∞: the link stops, and section 4.2 says where.** No Braaksma theorem for the infinite system; Lemma C's constant grows
   like Mω; direction 1 survives only as a definition; the sums need F analytic in a strip of about 6, the zeros' F has about 1.43.
5. **Checks (section 5): exit 0 at M = 1 and 3, exit 1 for each mutation.** CHECKSUM
6. **The weakest point is H1, not the proofs.** That arg u = 0 is the only singular direction, with a fast eigenvalue repeated
   M + 1 times, is the reading of [C_selection.md](C_selection.md) and [B3_borel.md](B3_borel.md) from Braaksma's "singular
   directions come from the linear part". I derived the linear part (section 1.3) and did not find the sentence in the paper.
   *Numerical evidence* only: no other Borel singularity with |ζ| below about 0.7. With another singular direction Theorem 2
   fails as written and Theorem 1 does not.
7. **Read, not read.** Costin 1998 hypotheses and theorems: *read* (arXiv HTML, characters 0 to 100 000 of 193 245, through the
   fetch tool). Braaksma 1992, Watson's lemma, Levinson's theorem, Costin's book chapter 5: *not read* (Watson's lemma is proved
   in section 2; Levinson's is not used).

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
C7: the two codes give the same D_(j,1), j ≤ 30, to a relative 10⁻³⁵⁸ (they share nothing but the equations). It is also
the series of [A_all.md](A_all.md) section 1 at e = 0 (Y = Σ Y_(j,μ)u^j, (2T + 1 + ω∂_θ)Y = cZ), cut to M harmonics. So
(i) the convergent series of A_all.md and (ii) the formal series whose multipliers are S_ν are one object, for each M,
with the same gauge Y_(0,1) + Y_(0,−1) = 0. At M = ∞ (i) is not the M-model's series; section 4.2.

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
D2. D3 ⇔ D2 needs Levinson's theorem for u g′ = (B₁ + O(u))g and is not used.

### 1.3 Singular directions, resonance, weights, and what fails for Costin

A₀ = ∂_Z H(0, a) is block lower triangular for (slow = P, C; fast = V): zero rows for P and C, ½ on the V block, some
coupling B from P, C into V. Its eigenvalues are 0 (multiplicity 2M + 3) and ½ (multiplicity M + 1), the blocks have
disjoint spectra, so A₀ is diagonalizable by a constant matrix. Consequences:

- **Level and directions.** After that change of basis the slow rows are still O(u) (they were O(u) in every column), so
  the slow block is regular singular: no fractional slopes, one level, k = 1. The only exponential is e^(−1/(2u)); the
  Borel singulants are k/2, k ≥ 1, all on arg ζ = 0 ([C_selection.md](C_selection.md) lines 712–714). So arg u = 0 is
  the only singular direction. *Numerical evidence* that nothing else is near: the late coefficients fit to 2.5×10⁻³²
  with the modes at ζ = ½ alone, which excludes another singularity with |ζ| below about 0.7 (constants of order 1
  assumed; ζ = 1 gives 2⁻ʲ, below the fit).
- **Resonance with iμω.** The homogeneous slow solutions u^(−(1+iμω)/2) are not in the formal series and not
  exponentially small; the iμω enter only the exponents of the fast solutions, e^(−1/(2u))u^(E_k/2), E_k the eigenvalues
  of −2iω diag(ν) + 2T(F²) (`inner_borel/inner_stokes.py`, `transport_modes`). They move no Borel singularity.
- **Stokes weights.** A sum at arg u = φ carries e^(μωφ/2) on harmonic μ ([A_lemmas_M.md](A_lemmas_M.md) lines 90–98):
  it sets the size of S_ν, e^(π|ν|ω/2) on the line, not the existence of the sums.
- **Rank, leading matrix, exponents.** The system is of Poincaré rank 1 in u (u²Z′ = H). A₀ is diagonalizable, not
  diagonal in (P, V, C). The algebraic exponents are E_k/2 (k = 1, …, M + 1), complex and distinct at the zeros (rows
  `exponent` of the CSV); Lemma C uses only |u^(E_k/2)| ≤ u^(−K).
- **Costin 1998 (read).** Its hypotheses (a2): the eigenvalues of Λ̂ are ℤ-linearly independent, in particular nonzero.
  Here ½ occurs M + 1 times and 0 occurs 2M + 3 times. So its Theorems 1 to 5 do not apply, and the nonresonance fails.
  Braaksma's theorem is used instead; the transseries step is replaced by Lemma C.

### 1.4 The theorem used

**(H1) Braaksma 1992** (not read in this task: the PDF is a scan; a search snippet of its introduction says the Newton
polygon fixes the levels and that singular directions go with each level, which is all I saw of it). The system is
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

Hypotheses named: H1 for the two sums only; no nonresonance, no condition on the eigenvalues beyond the existence of the
sums. The sectors of opening > π are what makes the sum unique ([C_selection.md](C_selection.md) line 719: "that
property characterizes it").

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

Hypotheses named: H1 for Z⁺ and Z⁻ on the stated sectors (it includes that arg u = 0 is the only singular direction). No
type bound is used: the boundedness near 0 comes from the Gevrey asymptotics on the sectors. The monodromy reading: The
two sums are one function seen from the two sides, Z⁺(ue^(2πi)) = Z⁻(u); y⁺ ≡ y⁻ is its single-valuedness around u = 0.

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

**Lemma C** (*proved*). If Δ ≢ 0 solves this on (0, u₀] with |Δ| = O(uᴺ) for every N, then there are κ > 0 and u₁ > 0
with
|Δ(u)| ≥ κ e^(−1/(2u)) u^K for 0 < u ≤ u₁ (K as above).

*Proof.* Let u₁ ≤ 1/(8K). If f ≡ 0 on an interval, it is zero (analytic), and |x|′ ≥ −(K/u)|x| gives |x| ≥ cu^K, against
the decay; so f ≠ 0 except at isolated points. Where f ≠ 0 put r = |x|/|f|. From the equations, with |f|′ = Re⟨f,
f′⟩/|f|,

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

Where the nonlinearity went: the terms e^(−k/(2u)), k ≥ 2, of the transseries are all inside Ã's dependence on Δ. Lemma
C does not need them. A decaying solution is a solution of a linear equation whose fast block has the scalar leading
matrix ½ I. That is where the repeated eigenvalue helps: the rates of all fast solutions agree to O(u), so a Gronwall
bound is sharp enough. Hypotheses: A₀ diagonalizable with spectra {0}, {½} and slow rows O(u); R bounded, which holds
for fixed M, with K of order Mω (the entries iμω in the O(u) part).

### 3.3 Route (b), through the Borel transform

The Borel transform B(ζ) of Ẑ has its singularities on [½, ∞) only (H1, section 1.3), and Δ is the Laplace integral
of the discontinuity of B across that axis. So Δ ≡ 0 makes B entire. Convergence of Ẑ needs B of exponential type,
|B(ζ)| ≤ Ce^(τ|ζ|), and the type does not follow from Δ ≡ 0: it needs a growth bound of B at infinity in every
direction, the kind of bound that route A3 of [PROOF.md](../PROOF.md) is still trying to prove for S₁. Route (a)
gets it for free (boundedness near u = 0 on the sectors is the type bound). **(a) is cleaner.** Left open by (b):
the type bound, and that B has no other branch at finite distance.

## 4. What follows

### 4.1 At fixed M

**Corollary 4** (*proved*, given H1 and the certificates). For the M-harmonic system, (F, ω) has a convergent center
series ⇔ y⁺ ≡ y⁻ ⇔ S_ν = 0 for all odd ν ≤ M. In particular: (a) the zero x* of Theorem A(M) for M = 1, 3, 5, 7
([A_lemmas_M.md](A_lemmas_M.md) lines 1226–1252, [A_certify.md](A_certify.md) §11.7) is a solution of the M-harmonic
system analytic at the center, with a positive radius (Theorem 2); (b) any point of a certified box whose
series converges is x* (uniqueness of the zero in the box), the other way round; (c) the real (M + 1) × (M + 1) Jacobian
of the multipliers at x* is nonsingular ([A_lemmas_M.md](A_lemmas_M.md) §4.2), so the convergent-series solution is
simple in the parameters (F, ω) as well. Two inputs are not proved here. The system of `conv_mp.py` is the M-model of
A_lemmas_M.md §1 by reading, by C7, and by C8: the zero of the closed series system lies in the certified box at M = 1
(A 2.542148047616561, box 2.54214804761338 to 2.54214804761975; ω/ω∞ 0.776994013609724, box 0.776994013607438 to
0.776994013612010) and at M = 3 (rows `in_certified_box`). The zero is a midpoint and the boxes are enclosures. This is
*numerical evidence* that the two selections agree, and the theorem makes it an identity if the system is the same. A
symbolic comparison of the two systems under the product projections is not done.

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
4. **Direction 1 survives only as a definition.** Watson's lemma holds for Banach-valued functions. If lateral sums
   exist in any space in which the series converges, they equal its sum, and "S_∞ = 0" holds whenever it is defined.
   That says nothing about whether it is defined for the A_all solution. This is gap (a) of
   [C_selection.md](C_selection.md).
5. **The truncations do not converge to T1 by a theorem.** The M = 7 zero has ω/ω∞ = 1.0000255632 and T1's center
   1.0000000030; the zeros fall geometrically with M ([ALL_HARMONICS_MAP.md](../notes/ALL_HARMONICS_MAP.md) §3 table,
   *numerical evidence*). The step that would give existence of S^(M)-zeros near T1's center for all M ≥ M_c: run
   `nk_cert.py`'s contraction for the M-model with M ≥ M_c instead of the full map. It is not written. With Corollary 4
   each such zero is a zero of S^(M).

So at M = ∞ the honest link stays R-conv as the definition, with Theorems 1 and 2 as its meaning at each M
([ALL_HARMONICS_MAP.md](../notes/ALL_HARMONICS_MAP.md) §3, last paragraph).

### 4.3 Sentences that change status

The diff is in the report. Sentences: [PROOF.md](../PROOF.md) lines 296–313 (the multipliers "are rigorously defined":
add that for fixed M they all vanish exactly when the series converges);
[ALL_HARMONICS_MAP.md](../notes/ALL_HARMONICS_MAP.md) lines 17–21 and 200–216 (the argument for one direction and the
*conjecture* for the other are both *proved*, *conditional* on Braaksma; no bridge equation or type bound);
[CONVERGENT_SERIES.md](../notes/CONVERGENT_SERIES.md) section 1 ("the series should converge"). Not changed: M = ∞,
Theorem B(1), A2f.

## 5. Checks (`stokes_link.py`)

`python3 stokes_link.py M data/stokes_link.csv` from `solver/inner_conv`, M = 1 and 3, one CSV for both. Python-flint at
1200 bits (M = 1) and 1500 (M = 3); the lateral jump from `lateral_np.py` in float64. It needs no 80-bit longdouble.
Every number below is a row of the CSV. No ± is quoted: each entry is a computed value (midpoints, not enclosures). Pass
criteria were written before the final runs (`forecast.md` of the run). The zero is Newton to 2^(−0.9·prec) at closure
depth 200; the coefficients below j = 100 agree with those from depth 160 to 10⁻⁸⁸ (C0).

| criterion | M = 1 | M = 3 |
|---|---|---|
| C1 radius at the zero: max of \|D_(j+1)\|/\|D_j\|, j 60 to 120 (2j would be 120 to 240); ρ from ratios / from the pair fit | 17.96; 0.1039 / 0.1039 | M3_C1 |
| C1b ratio/j at j = 250, 10⁻³ off the zero (2 at the limit) | 1.970 to 1.990 | M3_C1b |
| C2 fit with γ_k = ½ − E_k/2: residual; change of the amplitudes between two windows, relative to the largest (per mode) | 2.5×10⁻³²; 8.5×10⁻¹³ (2.8×10⁻¹²) | M3_C2 |
| C3 link: leave-one-out misfit of JD₁ = Σ κ_k a_k r₁^(E_k), δ = 10⁻³ / 10⁻⁴ | 1.0×10⁻² / 1.0×10⁻³ | M3_C3 |
| C4 \|a(10⁻³)\|/\|a(10⁻⁴)\| (10 expected) | 10.08 | M3_C4 |
| C6 \|JD₁\| at the zero over off it | 4.6×10⁻⁹ | M3_C6 |
| C7 same series from `inner_series.py` | 10⁻³⁵⁰ (1200 bits) | M3_C7 |
| C8 zero in the certified box | yes, both | M3_C8 |
| C9 at the zero, y⁺₁(ξ = 0.25) by integration against the series summed at u = 0.0625: relative difference | 2.6×10⁻¹⁵ | M3_C9 |

What C3 tests: the lateral jump (integrated in the complex plane, no late coefficient) and the late-coefficient
amplitudes (no integration) are two linear images of the same Stokes data, with fixed coefficients κ_k, independent of
the point; the misfit is O(δ), as the smooth dependence of κ on the point predicts. What it does not: it fixes no
absolute normalization between a_k and S_ν (κ is fitted, 2 or 4 complex numbers against 6 or 10 complex equations).
**Mutations** (M = 1, δ = 10⁻³): `--mutate=sign` (γ = ½ + E/2) MUT_SIGN; `--mutate=shuffle` (the jump of another point)
MUT_SHUF. The residual alone is no test of the exponents: 16 free amplitudes fit any smooth sequence on the window (with
the sign flipped the residual is still 10⁻²¹). The change of the amplitudes between windows is the test (10⁻¹² against
0.8).

## 6. Open

- Braaksma's statement H1 (above all that one direction is singular), in the form used (the sums on the stated sectors,
  one singular direction), is read from [B3_borel.md](B3_borel.md) and [C_selection.md](C_selection.md), not from the
  paper in this task.
- Lemma C and Theorems 1 and 2 are checked by no one but their author, and have no second proof. Lemma C is qualitative;
  its instance with constants is the flat estimate and the backward flow of A_lemmas_M.md §4.
- The systems of `conv_mp.py` and A_lemmas_M.md §1 are compared by C7 and C8, not symbolically.
- D3 (coordinates c) against D2 needs Levinson's theorem with a diagonalizable B₁: the E_k are distinct at the zeros
  (rows `exponent`), the theorem is not used.
- Section 4.2 items 1 to 5.

## References

Braaksma, Ann. Inst. Fourier 42 (3) (1992) 517–540; Costin, Duke Math. J. 93 (1998) 289–344; Sokal, J. Math. Phys. 21
(1980) 261–263 (Watson's lemma; not read, proved in section 2). Verified entries: [C_selection.md](C_selection.md)
References, [notes/REF_CHECK.md](../notes/REF_CHECK.md).
