# Threshold of collapse: what a theorem for solution 1 would need (#1334)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction; not reviewed. A scoping note. Its one computation is
`solver/inner_conv/echo_autonomy.py` (section 3). Tags: *proved elsewhere* (reference), *certified here* (file, with
that file's status word), *numerical evidence*, *plan*. Nothing here is claimed as new. A second reader has checked the
chain against the papers ([THRESHOLD_THEOREM_REVIEW.md](THRESHOLD_THEOREM_REVIEW.md)); this text includes the findings.

**What was read** (TeX from arxiv.org, `python -I` for every parse; PDFs for theorem numbers). Statements and set-ups
were read; the long estimates were not.
- arXiv:2612.15843 (Cicortas, Rodnianski; CR): Sections 1.1 to 1.4 in full. The proofs (Sections 2 to 7) only by
  headings. Its Theorem 1.2 is [Cic26] = arXiv:2605.19143, of which the second reader read the introduction and the
  main theorem: the instability to black holes rests on it.
- arXiv:2512.16623 (Glogić, Hilditch, Wallauch; GHW): Sections 1, 2 and the statements of 3 and 4. The resolvent proofs
  (3.1 to 3.37) and the 1D case (Section 5) were not read.
- arXiv:1912.11009 (Merle, Raphaël, Rodnianski, Szeftel; MRRS): Section 1, the statements of Sections 2 to 4 and the
  closing proof. Energy estimates (Sections 5 to 9) not read. Section 3 is quoted there from arXiv:1912.11005 ([33]),
  not fetched.

## Verdict
1. The chain has 9 lemmas, L1 to L9, and three smaller steps that the papers also need, S1 to S3 (section 2).
2. Known elsewhere: none in the form needed. The nearest are GHW Lemma 4.3 and MRRS Lemma 3.6. Both correct the data
   along the growing modes, for a flow in continuous time. The proofs show that corrected data exist (a continuous map
   of a ball to itself, Brouwer's theorem). Neither shows that they are unique or form a Lipschitz manifold.
3. In hand: 5 (L1 to L5), for spherical data at finite D ≥ 10026/13 = 771.2. At D = ∞ only L1 and a count in analytic
   series.
4. Open: 4 (L6 to L9). Hardest: L9, that one side collapses and the other disperses; out of reach (section 6). Hardest
   of the local part: L6, the nonlinear map in a space with k ≥ k1(D) derivatives, 1060 of them at D = 2002.
5. Do finite D first. D = ∞ is a different problem (parabolic, cone = center, no energy space, selection conjectural).

## 1. The three papers (step 1)
| | space | linear flow | what replaces the missing symmetry | result |
|---|---|---|---|---|
| GHW | radial H^k × H^(k−1)(B^d_1), k = 2n + ⌈d/2⌉ + 1, data on B_(1+δ0) (Thm 1.3, 3.43); none imposed at ξ = 1: regularity there selects the eigenvalues | C₀ semigroup of a **τ-independent** L_n; Gearhart–Prüss from resolvents (3.1 to 3.37); eigenvalues {0..n}, simple (Lemma 3.40, 3.41) | nothing is missing: ψ_n = ln(T^n e^(−nτ) φ_n), the target rotation absorbs the echo (Sec. 2), so the profile of ∂ψ is stationary | co-dimension n − 1 blow-up set: a fixed point with corrections (Lyapunov–Perron, Lemma 4.2), then data with no correction left (Lemma 4.3, Thm 4.4); excited profile "expected" at the threshold, "no rigorous statement" (Sec. 1.3) |
| MRRS | Hilbert H_(2k) on [0, Z_a], Z_a > the sound cone (shifted cone, Lemma 3.2); k♭ for spectrum, k♯ for energy (Sec. 4.3) | semigroup of M − 𝒜 dissipative (Prop 3.4), modulo finite rank (Lemma 3.5); profile stationary (self-similar, C^∞ across the cone, discrete r_k, Thm 2.3) | none needed (CSS); the C^∞ profile is the non-generic input | finite co-dimension set (Thm 1.1) by Brouwer (Lemma 3.6); eigenvalue count "remains to be done" (comment 8) |
| CR | none: not self-similar, only at leading order near the center (Sec. 1.2); many scales (Sec. 1.4) | none used (Sec. 1.2) | no linear theory; a 1-parameter family and a mass gap (Thm 1.3, Hawking mass < 1 gives no singularity) | a family crossing the threshold at λ = 0 (Thm 1.1). The co-dimension-1 threshold is a conjecture (Sec. 1.3, Fig. 7), "a natural next step" near their solutions |

Two lessons. (a) Both linear theories get a semigroup because the profile is stationary: CSS for MRRS, and for GHW the
DSS is a rotation of the target. Solution 1 has neither, so no theorem of the three transfers verbatim. (b) CR's
instability to black holes comes from perturbations outside the past cone (Sec. 1.2, quoting [Cic26]); the interior
theory cannot see it.

## 2. The chain (steps 2 to 4)
```
L1 solution ─ L2 space + flow ─ L3 modes ─ L4 count ─┐
      └──────────── L6 nonlinear map ────────────────┴─ L5 split ─ L7 manifold ─ L8 sides ─ L9 fate
```
| # | lemma | status | smallest computation that could show it false |
|---|---|---|---|
| L1 | solution 1 is a spacetime, analytic across the cone | certified here: D ≥ 175 and D = ∞ ([A_all.md](../proof/A_all.md), a spacetime: [A_finite_D.md](../proof/A_finite_D.md) 6) | none; its own review |
| L2 | a space F ∋ solution 1, smooth data, the cone, on which the flow over one echo M is bounded with essential radius < e^(−0.1T) | proved here with certified inputs, D ≥ 772, spherical: Thm E ([A_all_modes_energy.md](../proof/A_all_modes_energy.md)), Thm A ([A_all_modes_smooth.md](../proof/A_all_modes_smooth.md)); reviewed once. D ∈ [175, 772) and D = ∞ not covered | rerun `mode_energy_check.py all` with the certified sup\|c\| and q of `cone_range.csv` below 772: minutes; fails if k1(D) is not finite or the flux at X changes sign |
| L3 | a mode of M_F with \|ν\| > e^(−0.1T) is analytic, so counted in E | certified here, D ≥ 772 (Lemma B, Thm E; the sum over the harmonics is in section 2 of [A_all_modes_smooth.md](../proof/A_all_modes_smooth.md)) | none beyond L2 |
| L4 | exactly 3 eigenvalues outside: λ = 0, 1 and one growing, which is real and above 1.5 (the number g = 1 is used by L5, L7, L8; the last two facts by L8) | certified here: D ≥ 772 ([A_all_modes_box.md](../proof/A_all_modes_box.md)), D = ∞ ([A_all_modes.md](../proof/A_all_modes.md)) | a fifth box at D ∈ [175, 772): hours per box (not estimated); a crossing ends the plan there |
| L5 | M = P ⊕ M(1−P), rank P = 3, ‖M^m(1−P)‖ ≤ C r^m for every r > spectral radius | proved here for D ≥ 772 with r = e^(−0.1T): the Corollary in [A_all_modes_multiplicity.md](../proof/A_all_modes_multiplicity.md) 5, from L2 to L4 and step S1; reviewed once. C is large: \|M\|₂ = 350.7 for solution 1 at D = ∞, J = 40 ([A_all_modes_second.md](../proof/A_all_modes_second.md) 5) | the norms of M^m on the non-growing part for m ≤ 5, from the monodromy of `mode_second.py floquet`: 7 min, 1 core, x86-64 (80-bit); C sets the size of the neighbourhood |
| L6 | the nonlinear map on F_k: bounded near the orbit, and C¹ from F_(k+1) to F_k; c = exp(½∫E) nonlocal, the Einstein–scalar equations in the gauge of [A_all.md](../proof/A_all.md) 1 (c = 1 at the center), domain of dependence, k > (n−1)/2 | plan. The linear commutators are proved ([A_all_modes_energy.md](../proof/A_all_modes_energy.md) 3); the pointwise lemma gives the algebra. C¹ on F_k with no loss is not supported: the terms with k + 1 derivatives keep the principal part symmetric for the solution itself, but not for its difference from the linear flow ([L6_REMAINDER.md](L6_REMAINDER.md), not reviewed) | done for k ≤ 4: `quadratic_remainder.py`, 3 s |
| L7 | a unique Lipschitz manifold of data converging to the orbit of solution 1 (parameters T, phase), co-dimension = growing modes besides the two shifts | plan, in two parts. Existence of corrected data: GHW Lemmas 4.2, 4.3 and MRRS Lemma 3.6, in continuous time. The unique Lipschitz graph: neither paper; the stable manifold theorem for a map (Hadamard–Perron) would give it from L5 and a C¹ map with no loss, which L6 does not offer. Here: the echo map on F_k, or the extended system with θ as a state (a periodic orbit) | none cheap; the test is section 5 |
| L8 | off the manifold the orbit leaves along ± the growing eigenfunction (cone field) | plan: from L4, L5 and L6 by invariant cones, since the growing rate is above those of the two shifts; L7 only names the two sides. Neither paper has it | none cheap |
| L9 | one side forms a trapped surface, the other disperses | open; section 6 | none small |

Three smaller steps, S1 and S2 done, S3 open:
- **S1, multiplicity** (*proved*, D ≥ 10026/13, reviewed once). The order of each counted zero of 1 − K(λ, e) is the
  dimension of M's root space there, so rank P = 3 and the three modes are simple, on E and on F_k
  ([A_all_modes_multiplicity.md](../proof/A_all_modes_multiplicity.md)). At D = ∞ it is section 13 of
  [A_all_modes_cut.md](../proof/A_all_modes_cut.md).
- **S2, the two shifts in the data** (*proved* for the map of the data, reviewed once, two gaps open in what it is used
  for; [A_all_modes_shifts.md](../proof/A_all_modes_shifts.md) 4 and 5). GHW Lemma 4.3 writes the data as a function of
  T and c whose derivatives are the two symmetry modes. Here the blow-up time b and the echo phase s act by f ↦ p^w
  f(p²u, τ + s + ln p), p = 1/(1 + b e^τ), and the derivatives at solution 1 are −1 × (mode λ = 1) and ω × (mode λ = 0).
  The map into F_k is continuous, and C¹ only from F_(k+1): a change of b costs a derivative. So it serves an existence
  proof by a continuous map, and gives no unique Lipschitz manifold.
- **S3, back to the original variables.** GHW Lemmas 4.6 and 4.7 and MRRS Sections 5 to 10 turn convergence in the
  self-similar variables into blow-up of the solution itself.

The two shifts: λ = 0 turns the echo phase, λ = 1 moves the blow-up time. Both go into parameters (c, T), as in GHW Thm
1.3. The co-dimension is the number of growing modes beyond them.

## 3. The setting: one echo, not a semigroup (step 3)
At finite D the profile depends on τ with period T = π/ω (a half period, with y → −y). The linear flow is an evolution
family U(τ, σ) and its one-echo map M = U(T, 0), whose spectrum is the Floquet multipliers ν = −e^(λπ/ω)
([A_all_modes_second.md](../proof/A_all_modes_second.md) 3). There is no generator to take a resolvent of, so GHW's
route (Gearhart–Prüss) does not apply. Spectral facts must come from M, as the repo does.

`echo_autonomy.py` measures how much the coefficient fields of the mode system change with θ. For each field f of c,
c·c, G·Y, W·Y (D = ∞, float64, J = 130, |μ| ≤ 60, the centers of [A_all.md](../proof/A_all.md)) it gives |f − f_θ|/|f_θ|
in the norm Σ|f[j, μ]|, j ≥ 1, with f_θ the θ-average (the μ = 0 column). It is a ratio, not an error bar
(`solver/inner_conv/data/echo_autonomy.csv`, *numerical evidence*; exit 0; `--mutate=average` exits 1).

| field | c | c·c | G·Y | W·Y |
|---|---|---|---|---|
| solution 1 | 1.46 | 1.66 | 6.82 | 3.65 |
| solution 2 | 1.46 | 1.73 | 7.47 | 3.81 |

The fields are not nearly constant in θ, so the echo flow is not a semigroup to any good accuracy. This does not show
the multipliers differ from those of the averaged generator, and does not need to.

**D = ∞** is a different problem. In s = r²/(2(D−2)) it is a nonlinear heat equation, with s as time and t as space
([LARGE_D.md](../LARGE_D.md) Prop 5, *proved*). The cone is the center, so the equations are degenerate where the cone
is, and there is no hyperbolic energy estimate. The energy method needs k ≥ k1(D) derivatives at finite D
(section 4), a number with no limit as D → ∞. The selection of the D = ∞ solution beyond the inner series is Conjecture
1 there. A theorem at D = ∞ is a theorem about the inner model, not about gravity.

Hardest at D = ∞: L2, a space with smooth data and a bounded M (none is known). Hardest at finite D: L6, then L9.

**Do finite D first, at one D** (a plan) (say 2002, where every certificate exists): L2 to L4 are in hand there, the
space of smooth data exists, and the result is about the physical equations. D = ∞ second, as the model whose exact
modes (λ = 0, 1, 2) make L5 and L7 checkable by hand.

## 4. The space (step 4: most likely to fail)
The count is in 𝒜(ρ), the series Σ|f_(j,μ)|ρ^j, which is a space of **analytic** data. It does not carry the flow: it is
the space of the resolvent K(λ). Smooth non-analytic data are not in it.

| space | solution 1 | smooth data | cone | carries the flow |
|---|---|---|---|---|
| 𝒜(ρ), ℓ¹ series | yes | no | inside the disc | no (K(λ) only) |
| E: analytic on \|x\| ≤ R, sup norm | yes | no | R > cone | yes, M compact, D ≥ 772 (Thm A, *proved*) |
| F_k, radial H^k on [0, X], X = 1.6, k ≥ k1(D) | yes (E ⊂ F_k dense) | yes: C^k with parity (O2 of [A_all_modes_energy.md](../proof/A_all_modes_energy.md) 7) | X > cone, both speeds outward | yes, M bounded, r_ess < e^(−0.1T) (Thm E) |
| F_k, k < k0 | yes | yes | — | no: the count fails (below) |
| D = ∞, smooth | yes | none known | the center | analytic only: ℓ² family of [A_all_modes_cut.md](../proof/A_all_modes_cut.md) 12 |

The evolution family and compact monodromy of [A_all_modes_cut.md](../proof/A_all_modes_cut.md) 12 are stated for
solution 2; the proof uses only (Y*, ω*) ∈ 𝒜₁ (a plan: to read it for solution 1).

So a space that holds solution 1, smooth data and the cone exists at finite D ≥ 772 and nowhere else. The plan survives
that test; it does not at D = ∞ or at D < 772.

**Why the cone matters.** Near the cone orbit a mode has a branch (x − x*)^σ with σ = (n/2 − λ)/λ_g − 1, λ_g = 0.99632
at D = 2002 ([A_all_modes_smooth.md](../proof/A_all_modes_smooth.md) 3, *numerical evidence*; fit λ_g = 1 − 7.4166/n +
107.5/n²). Data with fewer than k0 = ⌊(n/2 + 0.1)/λ_g⌋ = 1003 derivatives at the cone (D = 2002) are amplified by
e^(T(n/2 − (k+1)λ_g)) per echo: M has essential spectrum outside the unit circle. There the chain gives co-dimension
infinity, not one. The theorem is for k ≥ k1(D) (1060 at D = 2002, 623 at D = 1113.11; `data/mode_energy.csv`,
*numerical evidence*), and k grows like D/2. CR (Sec. 1.4) say the earlier instability results "rely on low regularity
perturbations"; that is compatible with this mechanism (a reading, not a derived link). The data are C^∞ and the
topology is a very high H^k, which is allowed. A C^k topology with k < k0 is not.

**What a count in a larger space needs** (Lemma B of smooth, *proved*): a space F ⊃ E with E → F continuous, injective,
dense, M_F bounded, and an essential radius below the circle of the count; then the multipliers outside agree with their
multiplicities. F_k does it. At D = ∞ the smallest test that could end it: the formal series of the mode equation at
fixed λ has Gevrey-1 growth 2^j (j − 1)! for the free equation ([A_all_modes_disc.md](../proof/A_all_modes_disc.md) 3),
and for the coupled one it is unknown whether any C^∞ mode is non-analytic. Compute the Taylor coefficients of the
formal solution for solution 1 at λ = 1.5 to j = 130 and fit the growth: minutes, 1 core, no new theory. A divergent
series means the count in 𝒜 misses modes; then D = ∞ needs a Borel or Gevrey space with a bounded M, which nobody has.

## 5. The test with solution 2 (acceptance item 1)
GHW is the template: unstable eigenvalues {0, …, n}, two of them symmetries, and n − 1 corrections η_j (Thm 1.3, Remark
after 1.4). The same pattern with solution 2 gives the count 3 + 2 = 5.

- **Lemma that uses the count: L7** (and L5 for the rank of P). L4 supplies the number g of growing modes besides the
  two shifts; L5 gives rank P = g + 2; L7 absorbs two directions in (c, T) and the other g are co-dimension.
- Solution 1: g = 1, co-dimension 1. Solution 2: g = 3, co-dimension 3.
- Two of solution 2's three growing modes are a complex pair at D = ∞ (2.207 ± 1.187i,
  [A_all_modes_cut.md](../proof/A_all_modes_cut.md) 14, *numerical evidence*), so P turns them into each other; GHW's
  corrections assume real, simple eigenvalues.
- Solution 2 at D = ∞: three growing modes, *certified here* ([A_all_modes_cut.md](../proof/A_all_modes_cut.md) 14.3);
  the evolution family and compact monodromy are *proved* there (12). The finite-D chain for solution 2 is **not** in
  hand: three growing modes are counted at D 55 and 65 ([SECOND_SOLUTION.md](SECOND_SOLUTION.md) 3, *numerical
  evidence*), but not certified, and there is no k1(D). So the test runs at D = ∞ (inner model) only.
- L1 to L3 and L6 do not depend on g; L4 gives it; L5 uses it as the rank, L7 as the co-dimension, and L8 only for g =
  1: with g = 3 the exit directions span a 3-space and there are no "two sides". If the chain gave co-dimension 1 for
  solution 2, L7 would be wrong.

## 6. Black holes (step 4, last part)
The chain ends at L8: a local statement. Data on the manifold blow up at (T, 0) with the profile of solution 1, and the
two sides leave a neighbourhood along ±(the growing eigenfunction). That is "a co-dimension-1 set of locally naked
singularities", the statement CR call the natural next step (Sec. 1.3). It is not yet "one side collapses and the other
disperses".

L9 needs, and none of it is here:
- **The exterior.** The interior theory is blind outside the past cone, and CR (Sec. 1.2, quoting Thm 1.2 = [Cic26]) say
  smooth exterior data can turn their 2 + 1 locally naked singularities into trapped-surface formation. The mechanism is
  a blueshift outside the cone. [Cic26] shows no co-dimension, and says that the question in 3 + 1 dimensions stays open
  in a smoother topology. Which
  exterior data to allow, and whether the manifold is still co-dimension 1 once they are, is open.
- **The fate of each branch.** CR's argument for the dispersing side is a mass gap (Thm 1.3, in 2 + 1 dimensions with Λ
  < 0): Hawking mass < 1 means no singularity. No such statement is known to me for D ≥ 4, asymptotically flat. For the
  other side, trapped surfaces from the exit state need a quantitative global argument; the unstable branch of solution
  1 is a one-dimensional object whose two ends are not identified.
- **Uniqueness.** "The threshold" needs that no other co-dimension-1 set (other critical solutions, non-self-similar
  ones) separates the two basins. GHW (Sec. 1.3) say the excited profiles are "expected" at the threshold, "no rigorous
  statement".

Out of reach here, and for a stated reason: the repository's collapse codes (`solver/matter/ell_collapse_dd.py`,
`near_tuned.py`) follow single data sets numerically and bound nothing, and none of the three papers treats
asymptotically flat gravity. What can be proved first is L1 to L8 at one D: a Lipschitz hypersurface of data, in a high
H^k, whose solutions blow up with the profile of solution 1, with the two sides leaving along ±.

## 7. What the chain leaves out
- Non-spherical data. The ℓ = 2 mode is marginal at D = ∞ and stable at large D (c₂ = −3.0324 in λ₂ = c₂/n,
  *conditional*, [L2_MODE.md](L2_MODE.md) 9). The theorem here is for spherical data, as the issue says.
- Completeness (that M_F has no spectrum outside the circle besides the counted modes) is Lemma B plus L4, and
  each of the three modes is simple there (S1). What M_F does inside the circle is not described.
- Whether the data near solution 1 on a slice of a physical spacetime reach the F_k ball: the neighbourhood is of data
  on a ball of radius X|t0|, which fixes the interior only (domain of dependence, outflow at X).

## 8. Notes on the notes
[LIT_REVIEW.md](LIT_REVIEW.md) says 2612.15843 is "Not read in full" (it still is not: Sections 2 to 7). Its row for
MRRS cites titles only. Section 1 of this note, checked by the second reader, says more than both.
