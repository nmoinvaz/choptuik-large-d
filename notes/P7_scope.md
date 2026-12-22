# P7 scoping note: what Corollary C needs, after the RT root set at D 40.02

Queue item P7 of [PROOF_QUEUE.md](PROOF_QUEUE.md), issue #978. Written 2026-11-18 by Claude (Anthropic) under Nathan
Moinvaziri's direction. Not reviewed. It is a reading task. Nothing was run for it, and every number is quoted from the
file or issue named beside it. Status words are those of [AGENTS.md](../AGENTS.md).

## Summary

- A certified finite-D solution is necessary for Corollary C but not sufficient. Theorem B(1)'s uniqueness class exists
  only for n ≥ e^{89.75}, and only for the one-harmonic model, which the computed solutions do not solve. So C also
  needs Theorem B for the solvers' equations with an n₀ below a computable D (section 1, links L2 and L3).
- The RT system at D 40.02 imposes neither the light-cone condition nor the constraint. It fixes the phase by a row,
  has no scale freedom, and fixes the gauge by its variables and the centre by parity. Light-cone regularity is left to
  analyticity, which polynomials see only to about N^{−2 Re λ − 1} (section 3).
- The leading candidate for the two missing conditions is the scalar's horizon branch at its lowest harmonic. Its
  exponent is λ₄ = 21.12 at D 40, and N = 101 holds its k = ½ copy to 4.6×10⁻⁴⁴. One complex amplitude is two real
  conditions. The light-cone condition is the one that fixes Δ, so relaxing it moves μ, as the μ-led chords do. A
  constraint-violating family is the second candidate. Four of the tests that tell them apart read stored data only
  (section 3.4).
- Of ln n₀ = 89.75, the factor e^{1/(2u*)} at the matching point u* = 0.0081 contributes 61.73. The proof notes name
  four levers, and the largest moves the matching point outward (B5_inner.md §5.4). None is shown to reach ln n ≈ 5.5,
  where the chain is (section 4).
- The plan (section 5) starts with stage 0, read-only tests on the stored RT samples that take under an hour.

## 1. What Corollary C must state

[PROOF.md](../PROOF.md) §1 states Corollary C conditionally. If the critical solutions computed for D = 8.25–67.77 form
the branch of Theorem B, then ω∞ = ω*. Given Theorem B, that form has a one-line proof. P7 is the unconditional form.

**Corollary C (target).** There is a D_c, with n_c = D_c − 2 ≥ n₀, and a certified discretely self-similar solution z_c
of the D_c-dimensional equations, regular at the centre and analytic at the past light cone, such that z_c lies in
Theorem B's uniqueness class at n_c and agrees with the computed solution at D_c within the certificate's radius. Then
the computed solution at D_c lies on Theorem B's branch, whose frequency converges to the zero ω* of Theorem A(∞), and
Δ∞ = 2π/ω*.

| # | Link | Status | Where |
|---|---|---|---|
| L1 | Theorem A(∞): the untruncated selection condition has one simple zero in a box that contains the extrapolated ω∞ (a radius of 10⁻³ suffices, PROOF.md §6) | A(1), A(3) and A(5) **certified**, assuming Braaksma's theorem, in boxes of half-width 10⁻⁹ to 10⁻¹⁰ around ω/ω∞ = 0.7770, 1.0156 and 0.99923, none of which contains ω∞. A(∞) is open. The harmonic tail A.3 is a *conjecture* with *numerical evidence*, and route A3 is *conditional* on the coefficients and a type bound (P5) | PROOF.md §4; [B_tail_M7.md](../proof/B_tail_M7.md); [P5_scope.md](../proof/P5_scope.md) |
| L2 | Theorem B for the equations the solvers solve (every harmonic), with an explicit n₀ | B(1) **certified** for the one-harmonic model, n ≥ e^{89.75}, assuming Braaksma's theorem. B(M) **proved** for each fixed M given its lemmas, with no numerical n₀(M). Uniformity in M (gap (b)) is open, and P6 is queued | [B_chain.md](../proof/B_chain.md) §15; [C_selection.md](../proof/C_selection.md) §6, §13 |
| L3 | n₀ ≤ n_c for a D_c that a solver reaches | open. n₀ = e^{89.75} for M = 1, while the chain's states reach past D 250 ([CORRECTOR_BASIN.md](CORRECTOR_BASIN.md)) | section 4 |
| L4 | a certified solution z_c of the full equations at D_c | none in this repository. RT's D = 4 certificate is published (arXiv:1203.3766), and our D = 4 μ matches it to 7.7×10⁻²⁸ (*numerical evidence*, `solver/rt/mu_check.py`) | section 2 |
| L5 | z_c lies in Theorem B's uniqueness class at n_c | not started. For M = 1 the class is Lemma LC's 𝒦_h, a neighbourhood of the formal 1/n series in B8's weighted norms. No criterion that a computed state can be checked against is written | B_chain.md §§13, 15 |
| L6 | Theorem B's solutions form one branch in n, so that "the branch through z_c" is defined | not stated. B_chain.md §15 gives one p_n for each n, and continuity in n is not written | B_chain.md §15 |
| L7 | Braaksma's summability theorem | assumed (cited, its hypotheses checked against the paper) | C_selection.md §4.1 |

L1 to L3 are the theorem side and need no finite-D solution. L4 to L6 are P7's own. Two consequences follow.

- L4 alone does not close C. It gives an existence theorem at one D in the style of Reiterer and Trubowitz, and joining
  it to Theorem B needs L2, L3 and L5.
- PROOF.md §6's two alternatives are one. Its first ("a certified solution at D = 40–60 inside the basin of Theorem B's
  construction") needs that construction at n = 38–58. The construction exists only for n ≥ n₀, so the first
  alternative is the second ("an explicit n₀ and a certified solution at some D ≥ n₀ + 2").

## 2. The routes to a certified finite-D solution

| Route | What it has shown | Where it stops |
|---|---|---|
| RT prototype, `solver/rt/` ([RT_FORMULATION.md](RT_FORMULATION.md)) | the D-dimensional equations **checked symbolically** against the covariant ones (§2). On 32 × 101, Δ within 3.5×10⁻¹⁵, 3.3×10⁻¹⁵ and 2.1×10⁻¹⁴ of hp at D 40.02, 50.01 and 55.00 (§10.2, *numerical evidence*) | finer grids' roots are not unique (§10.3). Taylor rows of order 7 at the horizon do not restore uniqueness (§13.5). At D 40.02 the roots form a set of at least two dimensions at the floor (§14, #968, #969). A discrete system without an isolated root admits no isolated-root certificate |
| Octo-double chain states, `hp/` ([OCTO_DOUBLE.md](OCTO_DOUBLE.md) §5, [CORRECTOR_BASIN.md](CORRECTOR_BASIN.md)) | roots of the pinned M = 32 multiple-shooting system, to the octo-double corrector's tolerance of 10⁻⁴⁰ in pinned max \|F\| (AGENTS.md). The horizon series removes the horizon branch exactly (RT_FORMULATION.md §4) | no validated mode exists ([SOLVER_SURVEY.md](SOLVER_SURVEY.md) §4 item 1, not started). The states solve a pinned system with held harmonics (OCTO_DOUBLE.md §5.1, [RESEED.md](RESEED.md)), not the full truncated one. No bound exists on the τ tail above M = 32 or on the remainders of the centre series, the horizon series and the Taylor steps. The weak direction's smallest LU pivot falls as e^{−1.01 D} (CORRECTOR_BASIN.md) |
| Theorem A's boxes, with Theorem B(1) | n-free inner zeros **certified** at M = 1, 3 and 5. With B(1), solutions of the one-harmonic model **certified** for every n ≥ e^{89.75} | the model and the threshold. These are the D = ∞ end of a branch, not a finite-D solution of the full equations (L1, L2) |

The contrast with RT's own proof explains the first row. At D = 4 the horizon exponents are λ₂ = −0.41 and
λ₄ = 0.63 (RT_FORMULATION.md §13.1). Both branches are far from polynomials, so analyticity alone enforces the light
cone. At D 40 they are 5.32 and 21.12, and the second branch is nearly a polynomial (section 3).

## 3. The RT degeneracy

### 3.1 What a DSS problem of this form fixes

The unknowns are periodic in a logarithmic time, and the period Δ is an eigenvalue (Gundlach, PROOF.md §3).

1. Phase and scale. A time translation is free. A change of the spacetime scale is the same freedom, since
   (t, r) → (λt, λr) shifts the logarithmic time by −ln λ. One real condition fixes both.
2. Gauge. The time coordinate is free. Our gauge fixes it by c(1) = 1, the light cone at x = 1 for every τ. RT fix it
   by null coordinates on which the self-similarity acts linearly. RT Sec. 1.4 shows that such a coordinate is unique
   up to a constant factor when du ≠ 0 across the light cone, and that factor is the translation of item 1.
3. Centre regularity, which fixes half the data at the centre.
4. Light-cone regularity, the selection condition. It is one complex condition per harmonic of the singular branch
   (C_selection.md §6, C_{n,μ} = 0 for every odd μ), and it is what fixes Δ.
5. The constraints, which a first-order system must impose or propagate.

A shift of the accumulation time gives the λ = 1 mode (PROOF.md §2), which grows like e^τ. It is not periodic, so it is
no freedom of the periodic problem.

### 3.2 What the RT system fixes

`solver/rt/rt_model.py` has the unknowns ω₁ on ξ > 0 (odd in ξ), ω₂⁻, ω₃⁻ and ω₄⁻ on all N + 1 points, and μ. Its
rows are (1 + P)Ω₁⁺/ξ on ξ > 0, Ω₂,₃,₄⁺/ξ at every point, and the phase row. The system is square.

| Condition | How the RT system fixes it | Could it supply the two missing conditions? |
|---|---|---|
| 1, phase | the row Re(ω₄)₁,₀ = 0 (`phase_w`, cos(t/2) against the Chebyshev T₀ weights). The field rows leave one free direction by count, and the row fixes it | no, by count. Test T0b |
| 1, scale | none needed. μ is a geometric invariant, and ξ = 1 is the light cone by construction (RT_FORMULATION.md §1) | no |
| 2, gauge | built into the unknowns, unique up to the translation of item 1 when du ≠ 0 across the light cone (RT Sec. 1.4). That uniqueness rests on regularity at the light cone, as row 4 does. ω₃'s horizon branch, λ₃ = −1 − ik/μ, is unbounded (§13.1) | not separately. A gauge mode bounded at the horizon would be a bounded branch of row 4, and T0b covers the translation |
| 3, centre | parity, ω⁺ = −Pω⁻ and ω₁ odd, exact on the grid (N odd, so ξ = 0 is not a point). ω₁'s equation is characteristic at the centre (§13.1). The 1/ξ terms of Ω₂ and Ω₄ in `rt_model.py` give the odd parts of ω₂ and ω₄ the centre exponents −2 and −(D − 2), unbounded (a hand reading, not checked symbolically) | not expected. #423 found the rough x in ω₄ near ξ = 0 at D 50 and 55, so T1's vectors should be read at the centre too |
| 4, light cone | no row. At ξ = −1 the collocated equation is the only regularity condition (`rt_model.py` docstring). A bounded branch s^λ with s = 1 + ξ is excluded only by analyticity, which degree-N polynomials see to about N^{−2 Re λ − 1} (§4). At D 40, λ₂ = 5.32 (ω₂'s branch) and λ₄ = 21.12 (the scalar's, §13.1). `--horizon 7` excludes λ₂'s branch but not λ₄'s (§13.2) | yes, the leading candidate (H4) |
| 5, constraint | not imposed. Ω₅⁺ (RT's Ω₂♯) is left to RT Sec. 2.3's argument that it then holds (`rt_constraint.py`). Which regularity that argument uses is not recorded in this repository | possibly (HC) |
| discrete, Nyquist | the periodic fields' Nyquist mode has zero discrete t-derivative (`kp[Nt // 2] = 0`). It is a weak direction that RT's coefficient space does not have (§4) | unlikely, since the pair differences are smooth and at harmonic 0 (§10.3, §13.7). Test T0b |

### 3.3 What the D 40.02 data show, and what they do not

- The deepest direction is null at the root. At samples a, b and c (K = 0, 32 × 121) the median rough bounds are
  1.5×10⁻³⁵ to 2.6×10⁻³³ (§14). A random move of 10⁻²⁰ of max |z| lifts the bound to 5.5×10⁻²⁴ (#963). So a
  root-level bound reads the stored state's distance from the singular set, not J's gain at an exact root.
- J stays near-singular along two independent chords. Moves along a − c and b − c keep the bound at the root's level,
  10⁻¹⁰ to 10⁻¹² of the random moves' (#968, #969). The chords' cosine is 0.234.
- The second chord's own gain is bounded only by the residual floor. The samples are roots to max |F| ≤ 6.9×10⁻³¹ at
  192 bits (§14). For this quadratic residual F(a) − F(c) = J(m)(a − c) exactly, with m the midpoint (§10.3). So the
  residuals over the separation, about 1.7×10⁻²⁰ of max |z|, bound J's gain along each chord. That bound lies far below
  a random direction's gain and far above the deepest one. The data do not show whether the second direction is as
  deep as the first, and test T1 decides it.
- This is the local picture of a near-root set of at least two dimensions, as §14 reads it. An exact manifold reads the
  same as an isolated root whose two weakest gains and the matching second-order terms lie below the floor. Either one
  rules out an isolated-root certificate on this grid at this precision.

#972 (running) tells a tangent plane from two crossing curves. The tests below do not depend on its outcome.

### 3.4 Candidates, and the tests that tell them apart

**(H4)** The scalar's horizon branch at its lowest harmonic. ω₄ is antiperiodic (`kanti = i(k + ½)`), so its branch
has harmonics ±½, ±3/2 and so on, with no harmonic 0. The lowest pair carries one complex amplitude, which is two real
conditions. Three facts support it.

- N = 101 holds the k = ½ branch at D 40 to 4.6×10⁻⁴⁴ (§13.7), below every gain measured.
- Rough right-hand sides find the direction, and smooth ones miss it by a factor of about 10¹⁵ (#423). The docstring of
  `rt_sigma.py` expects this of a polynomial copy of a horizon branch.
- The light-cone condition fixes Δ (3.1, item 4). Relaxing it moves μ at first order, and the chords and the weak x are
  μ-led in the max norm (§14).

Against it, #423's prediction (H) failed. x was not at ξ = ±1, and the root-level bound did not follow λ₄ in D. The D
trend rests on root-level bounds, which #963 showed read the distance from the singular set (3.5). The location
criterion assumed that the copy sits at the horizon, while s^{21.12} vanishes there to order 21. So neither result
excludes (H4).

**(HC)** A constraint-violating family. If RT Sec. 2.3's argument uses analyticity at the light cone, a
constraint-violating solution with a bounded horizon branch is a near-root of the collocation. (HC) predicts that Ω₅⁺
changes at first order along the chords. (H4) predicts that it stays at its root level, since the relaxed solutions
are solutions of the full equations. #163's check found Ω₅⁺ 2.8×10⁻²¹ apart between #145's two 32 × 121 roots at D 50
(§13.7). It had no control move, so it does not decide.

**(H2)** λ₂'s branch as the second chord. At K = 0 the smooth-v bound is 5.9×10⁻¹⁸ at D 40.02 on 32 × 101 (§13.7),
below the chords' residual-floor bound, and the K = 7 rows exclude λ₂'s branch. Under (H2) there is one deep direction,
λ₂'s branch supplies the other chord, and the K = 7 samples' differences are parallel.

**(HP), (HN)** Phase or Nyquist. These predict that the chords project onto ∂_t z or onto the Nyquist modes.

| Test | What it reads | Data | Cost | Reading (to be fixed before the run) |
|---|---|---|---|---|
| T0a | the cosine of a₇ − c₇ and b₇ − c₇, the K = 7 samples of §14 (5.6–5.9×10⁻¹⁹ apart) | `I671-win/solves/k7_D40_*`, `I701-win/solves/k7b_D40_*`, `I951-win/solves/k7c_D40_*` | seconds | parallel: (H2). Not parallel: λ₂'s branch is not the second chord |
| T0b | the share of a − c and b − c along ∂_t z(c) (the phase orbit, μ part zero) and along the Nyquist modes | the K = 0 roots beside them | seconds | a large share: (HP) or (HN) |
| T0c | `rt_constraint.py` on a, b, c and on #963's 10⁻²⁰ random move (`rt_perturb.py --delta 1e-20` with #963's seed regenerates it). The change of Ω₅⁺ per unit move along each chord, against the random one | the same | minutes at 192 bits | comparable to the random move: (HC). Many orders smaller: not (HC) |
| T0d | `rt_branch_cheb.py` at λ₄ = 21.12 with ω = k/μ for k = ½, 3/2 and 5/2 at N = 121, then at the λ₄ of §13.1's table against D | none | seconds | the number of λ₄ pairs below the 10⁻³⁵ floor (two real directions per k), and the D at which the k = ½ pair crosses it on 32 × 121 |
| T1 | the count. `rt_sigma.py` with its rough x saved, then the singular values of the block of x at sample c | sample c | a few lines of code, then about 40 min on win (#969's runs) | the number of directions at the deep level. (H4) predicts T0d's count |
| T2 | the onset. #963's random move at D 30 on 32 × 121 (`I145-mac/cont/cont_32x121_D30.0000_32x121.npz`, root-level bound 1.35×10⁻³¹ in #423), and #968's chord move to a second D 30 root from another start | that state | one solve and three `rt_sigma.py` runs, about 3 h on win | (H4) predicts a null direction above T0d's crossing D and none below it |

Whichever candidate holds, a certificate needs the missing condition imposed explicitly. Under (HC) that means Ω₅⁺
rows. Under (H4) it means the light-cone condition to an order above λ₄, which is 22 at D 40. Taylor rows in the
Chebyshev basis cannot supply it, since a row of order n amplifies rounding by about N^{2n} (§13.2) and the order-30
pilot failed at D 55 (§13.4). A horizon patch with its own Taylor unknowns can, as hp's horizon series does.

### 3.5 A discrepancy (reported, not fixed)

RT_FORMULATION.md §13.8, second bullet, and #423's verdict take the D trend of the root-level rough bound as evidence
against λ₄'s branch. That trend is flat from D 40 to 50 on 32 × 101 and −0.57 decades per 10 in D on 32 × 121. #963
then showed that at D 40.02 the root-level bound reads the stored state's distance from the singular set, and §14
extends that reading to D 50 and 55. So those trends measure the solves' floors, and they neither exclude nor support
λ₄'s branch.

## 4. The gap in n

### 4.1 Where ln n₀ = 89.75 comes from (M = 1)

| Piece | Value | What sets it | Source |
|---|---|---|---|
| e^{1/(2u*)} at the fixed matching point u* = 0.0081 | e^{61.73} | u* = Z cos κ with Z = 0.0085, inside Z_max ≈ 0.009, the largest disc in z = x²/n on which B5(1)'s perturbative fixed point around the inner series closes. Its two limits are lemma S's coverage and the loops of the inner variational operator through the fast row | B_chain.md §3.2; [B5_inner.md](../proof/B5_inner.md) §5.4 |
| x_Φ = (39861, 38849), u*^{1−μ₊} = 33.84, ‖V⁻¹‖ ≤ 1.481 | with the row above, C_E = e^{76.92} (e^{76.94} for d₀ = 10⁷) | B5(1)'s super-solution for B8's (H8) data, δ_Φ = 79 to 122 | B_chain.md §§3.2, 4 |
| B7's margin | from ln C_E = 76.94 to ln n₀ = 89.75 | the degree condition on ∂X, X = x̂ ± 10⁻⁹. The multiplier on ∂X, bounded below through min \|J_D\| ≥ 2.63×10⁻¹¹ and ‖ℓ̃‖ ≤ 1.626×10⁻⁶, times 1 − ‖R‖, must exceed ‖V‖C_E/n | B_chain.md §8.3 |
| B8, (H8), B5(1), Lemma LC | n ≥ e^{73.89}, and B8 alone between e^{58} and e^{62} | ln n ≥ κ₁/(Z cos κ). B8's own limit is the far-region fast-kernel gain γ_F | B5_inner.md §5.3; [B8_constants.md](../proof/B8_constants.md) §§7.1–7.3 |

The structure is one competition. At u* the jump has relative size e^{−1/(2u*)}, and the matching error is O(1/n), so
n₀ is where C·e^{1/(2u*)}/n falls below B7's margin. The exponent 1/(2u*) dominates, and u* is set by how far from
the inner series B5(1) can be proved.

### 4.2 The levers the notes name

| Lever | Effect on ln n₀ | First step | Status |
|---|---|---|---|
| B5(1) on a fixed sector \|z\| ≤ Z_b with the exact inner variational flow, the jump evaluated at u* = Z_b | 61.73 becomes 1/(2Z_b), which is 12.5 at Z_b = 0.04, the reach of lemma 6b₁'s 178 discs (A_certify.md §12), and 5.6 at u = 0.09 (Theorem A's ξ₁ = 0.3). κ₁ disappears, and the threshold becomes polynomial in the constants (B5_inner.md §5.4) | the propagator on the disc covering by Cauchy estimates, as B5_inner.md §5.4 outlines ("the natural next step. It was not attempted here") | not started |
| S^{(1)}, the coefficient of 1/n | the error becomes O(e^{1/(2u*)}/n²), which roughly halves ln n₀ | a lemma-S-type fixed point for the inhomogeneous linearized inner problem, then its validated integration (B_chain.md §5) | not started |
| a larger Theorem A box | raises B7's margin with the box's half-width, up to B5(1)'s parameter box 𝒦 (a polydisc of 10⁻⁶ around X), beyond which B5(1) and B8 must be rerun | the second-order chart that certified A(5) ([A_M2.md](../proof/A_M2.md)), applied at M = 1 | not started |
| B8's γ_F | B8's own threshold, which binds once B5(1)'s falls below e^{62} | sharpen the arc part and the S-forcing on the far region (B8_constants.md §7.3) | not started |

The values 12.5 and 5.6 are 1/(2Z_b) evaluated by hand, and so is n ≈ 270 below.

### 4.3 Reading

With the first lever at its best, e^{1/(2u*)} is e^{5.6}, so n ≈ 270 before the other constants. Those constants are
not small. x_Φ is near 4×10⁴, B8's h is 10⁵ to 10⁸ (B8_constants.md §7.1, B_chain.md §4), and B7's margin remains. No
note estimates the combined threshold, and none claims a route to ln n₀ ≈ 5.5. B(1) is also not the theorem C needs
(L2). So L3 needs the first lever carried out and measured before any finite-D certificate is aimed at a particular D.

One different route is not examined in any note. In inner variables the exact equations are the inner problem plus
n⁻¹𝓠₁ + n⁻²𝓠₂ (C_selection.md §9, B5.0, **proved**). So at finite n the inner region is a perturbation polynomial in
1/n. A validated computation there over 1/n ∈ [0, 1/n_c], joined to B8 outside, might replace the asymptotic matching
in the inner region. Whether it can is a scoping question for after stage 5.

Section 4.4 estimates the combined threshold after each lever in double precision (#366): ln n₀ ≈ 26.5–32.7 after
the exact inner flow to |z| = 0.04 and a box of 10⁻⁶, with B8 in arc mode, which closes for ln n₀ ≥ 14 (4.4.7)
(*numerical evidence* and *conjecture* for the levers). B8's (H8)(ii) in arc mode holds from ln n₀ = 45 in the
light-cone gauge and fails at 40 (4.4.7).

### 4.4 Lever estimates (#366)

Everything in this section is *numerical evidence* or *conjecture*, in double precision. Nothing here is a bound, and
no certificate was computed for it. Scripts: `solver/proof/n0_levers.py` (the reproduction and the lever table) and
`solver/proof/n0_inner.py` (the inner numerics). Raw output: raw-data repository, folder `I366-mac/`.

#### 4.4.1 The reproduction of 89.75 (step 1)

`n0_levers.py` recomputes the competition of 4.1 in floats from the stored certificate outputs (`b5_jump_d0_1e7.json`,
`b5_label.json`, `b5_bounds_k0.3_Z0.0085.json`, `b7_ift.json`, the Theorem A point and box runs, `b8m_scan_K4_box.log`).

| term | value | source |
|---|---|---|
| 1/(2u*), u* = 0.0081 | 61.728 | B_chain.md §3.2 |
| (1 − μ₊) ln u*, μ₊ = 1.73128 | 3.522 | lemma L |
| ln ‖V⁻¹‖, ‖V⁻¹‖ = 1.48096 | 0.393 | lemma L |
| ln(x_Φ,−1 + x_Φ,+1), x_Φ = (40884.6, 39848.3) | 11.299 | B5(1)'s super-solutions for the (H8) data of d₀ = 10⁷ |
| ln C_E (sum of the four) | 76.942 | stored 76.9417 |
| B7's degree margin, ln(‖V‖‖V⁻¹‖‖ℓ̃‖/((1 − ‖R‖) min_∂X \|J_D\|)) | 12.690 | ln(1/min_∂X \|k\|) = 11.426 plus ln(‖V‖/(1 − ‖R‖)) = 1.264, ‖R‖ = 0.649 |
| B7's threshold: degree / Krawczyk, continuous | 89.632 / 88.864 | the degree condition binds |
| B7's threshold on b7_ift.py's grid of 0.25 | 89.75 | stored 89.75 |
| B5(1)'s domain condition κ₁/(Z cos κ) | 73.888 | B5_inner.md §5.3 |
| B8 alone | closes at 62, fails at 58 | B8_constants.md §7.1 |

So ln n₀ = max(89.75, 73.89, 62) = 89.75: the reproduction lands on the certified value. The grid step adds 0.118 to the
continuous crossing 89.632, so B7's margin over ln C_E is 12.69, not the 12.81 that B3_scope.md §4 used. The controls
each move one term and must make the check fail: `--mutate=xphi` (forcing super-solution dropped, 89.25),
`--mutate=ustar` (u* = 0.0085, 86.75) and `--mutate=minbd` (min |J_D| doubled, 89.00). All three are caught.

#### 4.4.2 Plan, written before the lever runs (step 2)

**The competition.** ln n₀ = 1/(2u*) + (1 − μ₊) ln u* + ln ‖V⁻¹‖ + ln(x_Φ sum) + (B7's margin), maximized with the
thresholds of B5(1) and B8. Each lever changes some of these terms, and the estimate recomputes all of them.

**What is estimated for each lever, and how.**
- (a) **B5(1) on a fixed sector |z| ≤ Z_b with the exact inner variational flow, the jump at u* = Z_b.** Values of Z_b:
  0.0081 (a control that must give back the reproduction's first two terms), 0.02, 0.04 (lemma 6b₁'s annulus, |u| ≥ 25),
  0.0528 (the outer edge of row 11's band, |ξ| < 0.2298) and 0.09 (ξ₁ = 0.3, reached by Theorem A only on the real
  axis).
  - 1/(2u*) and (1 − μ₊) ln u* at u* = Z_b; ‖V⁻¹‖ unchanged.
  - x_Φ: the actual size n|W_Φ(u*)|/u*, with W ≈ Z^{(1)}/n. Z^{(1)} is the O(1/n) inner correction, integrated in double
    precision along the ray arg z = π/2 + κ and then the arc |z| = u* down to the Stokes line, the lateral continuation
    that `b5_path.py` uses. A validated bound exceeds the actual size by some factor f. The estimate is given at f = 1
    and at f = f₁, the ratio of the certified x_Φ to the actual size at u* = 0.0081, the overestimate of today's
    method. The cross-check is `b5_path.py`'s exact-model run at n = 10⁸.
  - B7's margin: lemma L's Grönwall bound ε_L is replaced by the actual label distortion r(u*) of the fast-type
    solutions (a double-precision integration of the linearized inner system along the Stokes line, as
    `b5_label.py check` does).
    ‖ℓ̃‖ is held at its value with r(0.0081) in place of ε_L, since J_D = ℓ̃ S̃ does not depend on u*. min |J_D| is
    unchanged.
  - B5(1)'s own threshold: κ₁ disappears. What replaces it is a polynomial condition (the ε-terms and the quadratic
    terms against the linear flow), estimated by hand from the sizes above.
  - Where the analyticity of (H8)(i) up to Z_b comes from: B8 (its closing radius, lever (d)) or B5(1)'s own
    continuation, with B8 needed only up to the inner arc |x| = n^γ.
  - Which Z_b the discs allow: read from A_certify.md §12 (rows, bands, the branch point z* = ξ*² = 0.1034e^{2.120i}).
- (b) **S^{(1)}.** The error becomes O(e^{1/(2u*)}n⁻²), so 2 ln n₀ = 1/(2u*) + (1 − μ₊) ln u* + ln ‖V⁻¹‖ + ln(x^{(2)}
  sum) + (B7's margin). x^{(2)} is the second-order coefficient. It is estimated as the forced part of the second-order
  inner correction Z^{(2)}, integrated like Z^{(1)}, with the b-mode slaved to second order. Its start data at z → 0
  are not known, so they are set to zero, and that is stated. If Z^{(2)} cannot be integrated in the time available,
  q = x^{(2)}/x^{(1)} is bracketed by the growth of the formal series' coefficients (12–13 per order, B_chain.md §4),
  within a factor 10 either way. Also: S + S^{(1)}/n must keep its zero inside X, which needs |S^{(1)}|/n below
  min_∂X |S|. |S^{(1)}| is read from the jump of Z^{(1)} at u*.
- (c) **A larger Theorem A box X = x̂ ± h.** min_∂X |J_D| from the linear model J_D(x̂) + J(X)(p − x̂) of the stored
  runs, at h = 10⁻⁹ to 10⁻⁶. B7's margin drops by ln(min |J_D|(h)/min |J_D|(10⁻⁹)). The cap is h = 10⁻⁶: X plus a
  Cauchy polydisc of 10⁻⁶ must fit in 𝒦 = x̂ ± 2×10⁻⁶ (+ i 10⁻⁶). Lemma P's complex box must grow with X, or the
  Krawczyk term ‖ℓ̃‖|E|/r_P binds.
- (d) **B8's γ_F.** From the stored scan: whether B8's threshold is a condition on n or on the outer radius ρ_max (the
  records at ln n₀ = 73.89 and the fixed-radius record at 90 share ρ_max = 0.0085). Then B8's closing radius against
  γ_F and the ray margin s_*, by a desk model fitted to the four stored rows.

**The order in which the terms are expected to bind (prediction).**
1. Now: B7 (89.63) above B5(1)'s domain (73.89) above B8 (58 to 62). 1/(2u*) = 61.7 is most of it.
2. After (a) at Z_b = 0.04: 1/(2u*) = 12.5. x_Φ (ln 5 to 11) and B7's margin (about 12) become as large as it. Expected
   ln n₀ ≈ 33–39. B5(1)'s domain condition is gone. B8 binds only if it must reach Z_b.
3. After (c) at h = 10⁻⁶: 6.9 less, about 26–32. Then 1/(2u*) and x_Φ.
4. After (b): about half, 15–19. Then B5(1)'s own polynomial threshold and B8 up to the inner arc may bind.
5. (d) matters only where B8 must cover the working domain.

**What is reported as a lever's ln n₀.** The value with the lever applied on top of the levers before it, in the
order (a), (c), (b). (d) is reported as a condition on Z_b, not as a number in n. Each row gives the range from f = 1 to
f = f₁, and the midpoint of that range in ln n.

#### 4.4.3 The inner numerics (step 3)

`n0_inner.py` integrates, in double precision along the lateral path of `b5_path.py` (the ray arg z = π/2 + κ from
|z| = 10⁻³, then the arc |z| = u* down to the Stokes line), the inner solution Y_in, the O(1/n) correction Z^{(1)}
(the derivative in 1/n of `b5_system.Model` along Y_in), and the forced part of the O(1/n²) correction Z^{(2)} (the
second derivative, with the b-mode slaved to second order and zero start data). It also integrates the fast-type
solutions of the linearized system along the Stokes line, which gives the actual label distortion r(u*) in place of
lemma L's Grönwall bound. Its checks (`n0_inner.py check`, raw `n0_inner_check.log`) all pass:

| check | result | bar |
|---|---|---|
| Y_in by the path against the formal series at z = 0.004 and 0.0081 | 1.7×10⁻¹⁴, 1.3×10⁻¹⁴ | 10⁻⁹ |
| Z^{(1)} against n(Y_out − Y_in) of the exact model at n = 10⁸, same path and start | 1.05×10⁻⁵ | 10⁻³ |
| r(0.0081) against `b5_label_check.log` | 0.0541 against 0.0541 | 15 % |
| Y_in on the real axis, integrated back from 0.02, against the series at z = 0.006 and 0.008 | 2.9×10⁻¹⁴, 3.2×10⁻¹⁴ | 10⁻⁸ |

The control `--mutate=sign` (the 1/n forcing with the wrong sign) fails the second check (2.4×10⁻¹), as it must. The
second check shares the model and the start data with Z^{(1)}, not its linearization. Z^{(1)}'s sup on the path at u* =
0.0081 is 127.1, against 126.3 from `b5_path.py`'s exact-model run at n = 10⁸ (`b5_path_n1e8.log`). Moving the start
from |z| = 10⁻³ to 2×10⁻³ changes x_Φ by at most 0.6 % (raw `inner_z0.log`) and x^{(2)} by at most 0.7 % at u* = 0.0081
and 0.04 (raw `inner_z0_z2.log`).

Results (raw `inner_numeric.log`, `inner_numeric_b.log`, `inner_label.log`). x_Φ is |Z^{(1)}_Φ|/u* summed over the two
harmonics, the actual counterpart of the certified x_Φ sum (80 730 at u* = 0.0081). x^{(2)} is the same for Z^{(2)}'s
forced part.

| u* | x_Φ sum | x^{(2)} sum | r(u*) | direct label / chain form |
|---|---|---|---|---|
| 0.0081 | 165.8 | 1020 | 0.054 | 0.28 |
| 0.0101 | 169.8 | 1057 | 0.066 | 0.27 |
| 0.02 | 184.7 | 1225 | 0.116 | 0.30 |
| 0.03 | 186.6 | 1317 | 0.156 | 0.35 |
| 0.04 | 178.0 | 1296 | 0.190 | 0.40 |
| 0.0528 | 162.9 | 1112 | 0.232 | 0.45 |
| 0.09 | 376.4 | 7293 | 0.364 | 0.55 |

So the certified x_Φ is f₁ = 487 times the actual size at u* = 0.0081 (ln f₁ = 6.19). The actual size hardly changes
with u* up to 0.0528. At 0.09 the path passes 0.027 from the branch point z* and x_Φ triples. The last column is the
label of Z^{(1)} computed directly, e^{1/(2u*)} V⁻¹ u*^{−𝒢} Z^{(1)}_Φ, against the chain's bound of it
(e^{1/(2u*)} u*^{−μ₊} ‖V⁻¹‖ |Z^{(1)}_Φ|₁). It is not used in the table below. A computation of the label itself would
gain a further 0.6 to 1.3 in ln n₀. μ₊ from the closed-form eigenvalues is 1.731258, against the stored 1.731279.

#### 4.4.4 The levers (step 3)

`n0_levers.py levers` recomputes the competition of 4.4.1 with each lever's terms replaced (raw `levers.log`,
`levers.json`). Its control, u* = 0.0081 at f = f₁ with the certified ‖R‖ and box, gives back the reproduction's
crossings (89.632 and 88.864). `--mutate=lever_ustar` (u* 5 % high) fails it.

At Z_b = 0.04, the radius of lemma 6b₁'s discs, the levers in the order of the plan. Each entry is the range from
f = 1 to f = f₁ and its midpoint.

| lever | what changes | ln n₀ | what binds next |
|---|---|---|---|
| none | the reproduction | 89.75 (89.63 continuous) | B7: 1/(2u*) = 61.7 of it |
| (a) exact inner flow on \|z\| ≤ 0.04, jump at u* = 0.04 | 1/(2u*) 61.7 → 12.5; x_Φ sum 8.1×10⁴ → 178 f; ‖R‖ 0.649 → 0.190; B5(1)'s κ₁ condition gone | 32.3–38.5 (35.4) | B7's margin (11.9) beside 1/(2u*) + ln x_Φ. B8 must reach Z_b: only in arc mode, (d) |
| (c) box h = 10⁻⁹ → 10⁻⁶ | min_∂X \|J_D\| × 1137; Lemma P's box grown with X | 26.5–32.7 (29.6) | Krawczyk's term ‖ℓ̃‖\|E\|/r_C with the jump's Cauchy radius r_C = 10⁻⁶ (the degree test alone: 25.3) |
| (b) S^{(1)} known | error O(n⁻²): its crossing 14.5–17.5. But the zero moves by J⁻¹S^{(1)}/n, which must stay in 𝒦 | 26.2–32.4 (29.3) | the shift: 𝒦 would have to grow by e^{11.8} before the n⁻² term binds |
| (d) B8's γ_F | B8's radius condition Z_b ≤ ρ_max, not a condition on n | Z_b ≤ 0.0101 as certified; < 0.021 at best with a smaller γ_F; arc mode closes for ln n ≥ 14 (4.4.7) | arc mode run, reviewed ([proof/B8_arc_review.md](../proof/B8_arc_review.md)) |

By Z_b, with (a), then (a) and (c), then all three:

| Z_b | 1/(2u*) | (a) | (a)+(c) | (a)+(c)+(b) | B8's condition |
|---|---|---|---|---|---|
| 0.0081 | 61.73 | 82.45–88.64 | 76.67–82.86 | 76.39–82.58 | met (certified radius) |
| 0.0101 | 49.50 | 70.10–76.29 | 64.32–70.51 | 64.04–70.23 | met (certified radius) |
| 0.02 | 25.00 | 45.24–51.43 | 39.44–45.63 | 39.18–45.36 | (d) or arc mode |
| 0.03 | 16.67 | 36.67–42.85 | 30.85–37.04 | 30.60–36.79 | arc mode |
| 0.04 | 12.50 | 32.28–38.47 | 26.46–32.65 | 26.22–32.41 | arc mode |
| 0.0528 | 9.47 | 29.01–35.20 | 23.17–29.36 | 22.95–29.14 | arc mode |
| 0.09 | 5.56 | 25.74–31.92 | 19.83–26.02 | 19.67–25.86 | arc mode |

What the table rests on, lever by lever:
- (a): B5(1)'s own condition with the exact flow, estimated as n ≥ 10 sup|Z^{(2)}_Φ|/sup|Z^{(1)}_Φ| on the path, is
  ln n ≥ 4.3 to 6.3. It never binds. Lemma L must also use the exact flow. Its Grönwall bound ε_L = exp(∫g) − 1 is
  0.353 at 0.0081. If ∫g grows in proportion to Z_b, 1 − ‖V‖‖V⁻¹‖ε_L turns negative near Z_b = 0.012. r(u*) stands in
  for both ‖R‖ and ε_L, at f = 1 in both columns. ‖ℓ̃‖ and min |J_D| are held. The discs: lemma 6b₁ covers
  0.00385 ≤ |z| ≤ 0.04 for 0 ≤ arg z ≤ 3π/4, and row 11's band reaches |z| < 0.0528 (A_certify.md §12.4). Z_b = 0.09
  needs new discs within 0.027 of z*.
- (c): min |J_D| from the linear model with the stored J(X) (its radius held), Lemma P's complex box X ± h. The degree
  test keeps falling with h (25.25 at 10⁻⁶), but Krawczyk's derivative term does not, and it binds from h = 10⁻⁸ on
  (30.53 against 29.86; the scan in h is in `levers.log`). The curvature of J_D across a box of 10⁻⁶ is not
  estimated.
- (b): with S^{(1)} computed, the box is centered at x̂ − J⁻¹S^{(1)}/n, and center plus h plus r_C must stay in
  𝒦 = x̂ ± 2×10⁻⁶. With h = 5×10⁻⁷ the shift may use the other 5×10⁻⁷, which needs ln n ≥ ln C_E +
  ln(‖J⁻¹‖ ‖V‖ ‖V⁻¹‖ ‖ℓ̃‖ / ((1 − ‖R‖) 5×10⁻⁷)): 26.22 at f = 1, just under (c)'s 26.46. The n⁻² crossing itself
  is 14.45 at f = 1 (x^{(2)} forced part, zero start data; a factor 10 either way moves it by 1.15). At f = f₁ an
  enclosure of S^{(1)} as wide as today's x_Φ puts the shift back at (c)'s value. So (b) gains nothing until 𝒦 grows,
  and every e-fold of 𝒦 lowers (b) and (c) alike.
- (d): B8's kernel constants depend on ρ_max only. The fixed-radius record at ln n = 90 and the record at 73.89 share
  ρ_max = 0.0085 and their b_V agree to 3×10⁻⁵ (`b8m_scan_K4_fixedZ.log`). So "B8 closes at 62, fails at 58" means ρ_max
  ≤ 0.01013 closes and 0.01083 fails. The ray margin s_* falls linearly, s_* = 0.3135 − 14.81 ρ over the five stored
  rows (the slope between neighbors steepens from −14.40 to −15.17), so no γ_F can take B8 past ρ = 0.0212. In arc mode
  (`b8m_bounds.py --outer=arc`, B8 only out to |x| = n^0.3) B8 needs n^0.3 > x_F = 20 and (1 + n^0.3)²/n within the
  closing radius. With full mode's closing radius that would be ln n ≥ 11.63, but the scan of 4.4.7 closes only from
  ln n ≥ 14: in arc mode the closing radius is below 0.0042.

**Best estimate.** Levers (a) and (c) at Z_b = 0.04, with B8 in arc mode: ln n₀ ≈ 26.5–32.7, midpoint 29.6
(*numerical evidence* for the terms, *conjecture* for the levers' feasibility). With row 11's band, Z_b = 0.0528:
23.2–29.4. With B8 as certified (Z_b ≤ 0.0101): 64.3–70.5. B8's own threshold takes over only below ln n ≈ 14, in
arc mode (4.4.7), which no row reaches. The terms that bind after (a) and (c) at 0.04: 1/(2u*) = 12.5, ln x_Φ = 5.2
(to 11.4 at f₁), Krawczyk's margin 6.0, (1 − μ₊) ln u* = 2.4.

#### 4.4.5 The gap to finite D (step 4)

The computed solutions reach D = 5×10⁴, ln n = ln(D − 2) = 10.82 (README, *numerical evidence*). There is no
certified finite-D solution of the full equations (L4), and the certificate routes of §2 aim at D 40–60
(ln n 3.6–4.1). The best estimate, 29.6, is 18.8 above ln(5×10⁴ − 2), a factor e^{18.8} ≈ 1.5×10⁸ in D. The most
optimistic row, Z_b = 0.09 with all three levers at f = 1, is 19.67, still 8.85 above. So no lever examined here brings
n₀ within the computed range of D. Closing the gap needs both a smaller e^{1/(2u*)} (a jump further out, u* ≥ 0.09)
and a 𝒦 many e-folds larger, or a route that does not pass through the inner jump (the next paragraph).

#### 4.4.6 The untested route of 4.3 (step 5)

A validated inner computation polynomial in 1/n would compute Z^{(1)}, Z^{(2)} and the remainder in one run and could
replace both (a) and (b). In `b5_system.py`'s form the b-mode's equation is 2εz Θ′ = h with ε = 1/n on the derivative,
so the dependence on 1/n is polynomial but singular at 1/n = 0. A note on that route would need: the slow manifold of
the b-mode with a validated remainder over 1/n ∈ [0, 1/n_c] (B5(1) bounds the b-mode, the v part of its super-solutions,
only on its own domain); the start data on the inner arc as polynomials in 1/n from (H8); a parameter region 𝒦 large
enough to hold the zero's O(1/n) shift, which 4.4.4(b) shows is what limits the matching route; and B8 in arc mode on
the outside.

#### 4.4.7 B8 in arc mode (the scan)

`b8m_scan.py 4 L0,... --outer=arc --rA=2e-6 --rW=2e-6` ran over ln n₀ from 73.89 down to 11, with its reading
registered before the runs (raw `I366-mac/arc_scan/PLAN.md`, 792d652a1). Before this run, `--outer` crashed the scan
before it wrote a record, since the record passed the key `outer` twice. That is why no arc-mode run was stored. After
the fix, the five rows of `b8m_scan_K4_box.log` rerun to the same kernel, ρ_max and verdict.

| ln n₀ | ρ_max | B8 in arc mode |
|---|---|---|
| 73.89, 62, 58, 50, 40, 30, 25, 20, 16 | at most 0.00169 | closes |
| 14 | 0.00381 | closes |
| 13.75, 13.5, 13.25 | 0.00422, 0.00468, 0.00518 | fails (c lower bound) |
| 13, 12, 11.7, 11.63, 11.5, 11 | 0.00574 to 0.01320 | fails (c lower bound) |

- **Verdict: HIGHER.** The registered rule reads PREDICTED only if the lowest closing row is 11.63 or 11.7. The scan
  closes from ln n₀ = 14 up and fails from 13.75 down, so the threshold lies in (13.75, 14]. The rows 13.25 to 13.75
  were added after the registered runs.
- **Why.** Every failing row fails on the c lower bound, the condition that stops full mode at ln n₀ = 58. In arc mode
  that condition fires below ρ_max = 0.0042, while full mode closes up to ρ_max = 0.0101. The conjecture of 4.4.4(d)
  assumed the same closing radius for both. With γ = 0.2, ln n₀ = 13.75 closes and 13 fails, so the threshold is mostly
  a condition on n₀ through the near regions, not a closing radius; #1061's bootstrap, with finer cells there, closes
  down to 12 ([proof/B8_arc_review.md](../proof/B8_arc_review.md) F9). The γ = 0.2 row at 13.75 had n₀^0.2 below x_F, so
  an empty far region, which `b8m_bounds.Geo` now refuses (F7).
- **Controls.** `--outer=full` at 73.89 closes and at 58 fails, as stored. In arc mode at 14, `--mutate=gain2`,
  `ray_sign`, `series` and `nan` and `--gamma0=0.33` refuse (proof/B8_arc_review.md §§4 and 10).
- **Status.** *Certified* (`b8m_scan.py`, `b8m_bounds.py`; reviewed in #366,
  [proof/B8_arc_review.md](../proof/B8_arc_review.md)): for every n ≥ e¹⁴ and every parameter in the box of 7.1, the
  centre-regular solution with c(0) = c^K(0) continues to 𝒟ₙᵃʳᶜ = {|x| ≤ n^0.3, 0 ≤ arg x ≤ π/4 + κ/2} minus |x − 1| <
  δ/2, with B8's four bounds and h = (3.681×10⁷, 9.381×10⁷, 4.875×10⁶, 9.699×10⁵). Lemmas W, R, K and B8.a–b hold on
  𝒟ₙᵃʳᶜ as on 𝒟_n, and (1 + n^γ)²/n decreases for γ < 1/2. The scan checks Lemma F's structural zeros at the box
  centre before it runs.
- **What it changes.** B8's closure is not what binds. (H8)(ii) from these constants (`b8m_h8.py --outer=arc`) holds at
  ln n₀ = 50 and fails at 40 (δ_Φ = 340 > 200), so with γ = 0.3 and K = 4 the B8 side needs ln n₀ between 40 and 50,
  above the best estimate of 4.4.4 (section 7, item 5). That is for the certificate's h: #1061's bootstrap closes with
  h_S = 1.891×10⁵ at 40, against 6.080×10⁵. With that h every (H8)(ii) bound at 40 is below its reference (δ_Φ = 199.37)
  and δ_Φ is 1020 at 30, so a reviewed sharper bootstrap would put the B8 side in (30, 40] (numerical evidence: the
  certificate's map does not re-verify that h; raw `I366-mac/h8_sharp/`). Both rows are for c(0) = c^K(0). Lemma LC in
  arc mode (`b8m_lc.py --outer=arc`) holds at ln n₀ = 50 and at every integer from 40 to 45, with d₀ = 3.59×10⁶ and θ
  at most 0.0494 (proof/B8_arc_review.md §10). In that gauge (`--d0=1e7`) B8 in arc mode closes there, and (H8)(ii) is
  proved at ln n₀ = 50 and 45 (δ_Φ = 114.7 and 180.1) and fails at every integer from 40 to 44 (δ_Φ = 358.1 down to
  203.1; raw `I366-mac/lc_chain/`, `I366-mac/lc_40_45/`). So in the chain's light-cone gauge the B8 side holds from
  ln n₀ = 45, the smallest integer at which it does. Lemma J is not part of this: the arc sector does not contain its
  segment (1, x*], so (H-J) below 73.89 needs another proof.

#### Progress (#366)

- 2026-12-18 11:40 UTC. Read the notes; `n0_levers.py` reproduces 89.75 (89.632 continuous) and its three controls are
  caught. Plan written before the lever runs.
- 2026-12-18 12:04 UTC. `n0_inner.py` (Y_in, Z^{(1)}, Z^{(2)}'s forced part and r(u*) along the lateral path) passes its
  four checks, and its control `--mutate=sign` is caught. The lever run over Z_b is going; `n0_levers.py levers` is
  written.
- 2026-12-18 12:20 UTC. Lever runs done (raw `I366-mac/`). Results in 4.4.3–4.4.6: best estimate 26.5–32.7 at
  Z_b = 0.04 with (a) and (c); (b) gains 0.24, against the plan's prediction of about half, because the zero's O(1/n)
  shift must stay in 𝒦; (c) gains 5.8, not 6.9, because Krawczyk's Cauchy term binds.
- 2026-12-18 12:23 UTC. Raw output pushed (raw-data commit 756b3ad98). `check_la_sites.py`: 0 left, 0 stale;
  `check_numbers.py --selftest`: 3190 of 3190 checks pass. No certificate computed. B8's arc-mode scan is left for a
  runner.
- 2026-12-18 19:20 UTC. B8's arc-mode scan run on the Mac (raw `I366-mac/arc_scan/`): it closes for ln n₀ ≥ 14 and
  fails from 13.75 down (4.4.7). `b8m_scan.py --outer` had crashed before writing a record. It is fixed, and the
  full-mode records are unchanged.

## 5. Staged plan

Costs are estimates. Times on win are from #969's runs.

| Stage | Goal | First runnable step | Cost | Decision it informs |
|---|---|---|---|---|
| 0 | read the RT degeneracy from stored data | T0a to T0d (3.4), with a read-only script in the manner of #972's `check_972.py` | under 1 h on one core, no solve | which candidate the chords carry, and whether T1 and T2 are needed |
| 1 | count the missing conditions at D 40.02 | T1 | a few lines in `rt_sigma.py`, then about 40 min on win | two deep directions with T0d predicting two: (H4) at D 40.02. Otherwise T0c's reading stands |
| 2 | the onset in D | T2 at D 30 | about 3 h on win | (H4) confirmed or refuted in D |
| 3 | impose the missing condition: closed, no condition is missing | done at D 40.02 (#1023, [RT_FORMULATION.md](RT_FORMULATION.md) §14.2). The deep directions are copies of the scalar's horizon branch s^λ₄ at every harmonic, so (H4)'s rows at k = ½ and 3/2 would leave the others. At 320 bits and with no extra row, the system has an isolated root on each grid, and the roots converge with N (*numerical evidence*) | 4 to 13 min a root on 8 cores | go to stage 4 on this root, in a norm that the branch does not fit: Reiterer and Trubowitz's weighted ℓ¹ norm, with κ₂ = 2 on 32 × 141 |
| 4 | a certificate plan at one D_c | a scoping note on a radii-polynomial test of stage 3's system with its τ and ξ tails (RT Secs. 1.3 and 5), or on hp's validated mode (SOLVER_SURVEY.md §4 item 1) at an unpinned state | 1–2 days of reading | which formulation to certify, and at which D_c (L4) |
| 5 | lower n₀ for M = 1 | B5(1) on \|z\| ≤ 0.04 with the exact inner flow from lemma 6b₁'s discs (B5_inner.md §5.4) | weeks, cloud agent | the new ln n₀, and whether L3 can close through B(M). Estimate (4.4, *numerical evidence*): ln n₀ ≈ 26.5–32.7 with a 10⁻⁶ Theorem A box, if B8 closes in arc mode, which needs `b8m_scan.py --outer=arc` first; 64.3–70.5 with B8 as certified |
| 6 | Theorem B beyond M = 1 | B(3) with constants, from the certified A(3) and B8's M-harmonic proof | months, after P6's scoping note | L2. Script map, dependency order and a forecast ln n₀(3) ≈ 250–390 (*conjecture*): [proof/B3_scope.md](../proof/B3_scope.md) (#364) |
| 7 | the identification statements | write L5's criterion (a computed state in the uniqueness class) and L6 (p_n continuous in n) | days, by hand | what stage 4's certificate must also prove |

Stages 0 to 3 run in order, each gated by the last. Stages 5 and 7 are independent of them. Stage 6 waits on P6.

## 6. Proposed text

For the P7 row of [PROOF_QUEUE.md](PROOF_QUEUE.md), Status column:

> scoping note written (2026-11-18, [notes/P7_scope.md](P7_scope.md)). Corollary C needs seven links (§1). A certified
> finite-D solution is necessary but not sufficient, since Theorem B(1)'s class exists only for n ≥ e^{89.75} and for
> the one-harmonic model. The RT system at D 40.02 imposes neither the light-cone condition nor the constraint. The
> scalar's horizon branch at its lowest harmonic, one complex amplitude, is the leading candidate for its two missing
> conditions. Next is stage 0, read-only tests on the stored samples.

For [PROOF.md](../PROOF.md) §6, in place of the second bullet's last sentence:

> A certified solution at one D is necessary but not sufficient. Theorem B's uniqueness class exists only for n ≥ n₀,
> so the identification needs an explicit n₀ ≤ D − 2 for the equations the solvers solve, and a certified solution at
> that D inside the class. For the one-harmonic model n₀ = e^{89.75}. The scoping is
> [notes/P7_scope.md](notes/P7_scope.md).

## 7. Discrepancies (reported, not fixed)

1. RT_FORMULATION.md §13.8, second bullet, and #423's verdict read a D trend into root-level rough bounds, which #963
   showed measure the distance from the singular set (3.5).
2. PROOF.md §6 gives two alternatives for identifying the computed branch, and they are the same condition (section 1).
3. PROOF.md §1 states Corollary C for D = 8.25–67.77. The large-D chain now reaches past D 250 (CORRECTOR_BASIN.md).
4. #163's constraint check (§13.7) compared two roots with no control move, so its finding that Ω₅⁺ does not tell
   them apart is not a test of (HC) (3.4).
5. 4.4.7 said B8's threshold in arc mode, about 14, does not bind the best estimate 26.5–32.7 of 4.4.4. What B5(1)
   takes from B8 is (H8)(ii), and from the certificate's constants it holds at ln n₀ = 50 and fails at 40
   ([proof/B8_arc_review.md](../proof/B8_arc_review.md) F2, #366); in the light-cone gauge it holds from 45. The
   estimate of 4.4.4 does not include this.
6. 4.4.7 and B_chain.md §13.4 say the B8 side of the chain holds from ln n₀ = 45 in the light-cone gauge. That covers
   Lemma LC, B8 and (H8)(ii), not (H-J): Lemma J needs 𝒦_h on (1, x*], x* = (nu*)^{1/2}, beyond the arc sector
   |x| ≤ n^0.3 ([proof/B8_arc_review.md](../proof/B8_arc_review.md) §10, #366).
