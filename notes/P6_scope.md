# P6 scoping note: uniformity in the number of harmonics

Queue item P6 of [PROOF_QUEUE.md](PROOF_QUEUE.md) is gap (b). The label weights e^{π|ν|ω/2} grow faster than the
profile's harmonics decay ([proof/B_tail.md](../proof/B_tail.md)). [proof/B_tail_M7.md](../proof/B_tail_M7.md) states
the tail lemma (Lemma T) for the jump-conditioned truncations and proves its algebraic parts. Its §8.4 names (★), a
coupling bound uniform in the harmonic, as the one inequality that needs a new idea. This note scopes the work on (★).
It covers the statements and what each lacks (§1), what the numbers say (§2), the candidate routes in the notes and in
the literature they cite (§3), and a staged plan (§4). It runs nothing heavy. Its only computation is
`trunc_seq_M7.py` on the newer M = 7 zeros (§7). Written 2026-11-18 by Claude (Anthropic) under Nathan Moinvaziri's
direction for issue #979; not reviewed. Status words as in AGENTS.md.

## Summary

- **(★) is still the open part, and no number contradicts it.** The coupling per pair is 1.21 at M = 5 and 0.85 at
  M = 7. That is an effective σ of 0.095 and −0.08, against the 0.736 that a ratio of ¼ needs (*numerical evidence*,
  §2.1).
- **One measured ratio lies inside (R)'s range, and it is inside ¼.** (R) is stated for M ≥ 5, so its first instance
  is δ₇ against δ₅, which M = 9 measures: κ₉ = −0.033 in ω (§2.7). κ₅ and κ₇ compare δ₃ with δ₁ and δ₅ with δ₃, and
  support (R) by extrapolation only. g₉ is also the first coupling ratio wholly inside (★)'s range (§2.2).
- **The M = 7 error bar is not the binding input.** Across rtol 10⁻¹² to 10⁻¹⁴ on x86 and aarch64, κ₇ stays in −0.0485
  to −0.0488 and the limit in 0.999985–0.999991 (§2.3). The zero has converged in rtol from 10⁻¹³ on, at the size of
  its noise estimates (#977). Radius independence (Lemma R) holds to about 2×10⁻⁴ over ξ₁ 0.145–0.15 and is untested
  at 2×10⁻⁵ (#989, B_tail_M7.md §2). It tests the numerics, not (★).
- **One step of B_tail_M7.md §5.2 does not follow.** (T1) and (T2) are upper bounds. They give a geometric bound on
  |δ_M|, not the ratio inequality (R) (§1.3). The telescoping still closes from (T1)–(T3), but it then needs Λ and C_f
  explicitly, in place of the measured sup|δ₅|.
- **Five candidate routes are named (§3). Only route 1's literature has been checked against its source.** The two
  Costin–Tanveer papers were read in full for #987 (LIT_REVIEW.md §6.1), and the inner problem is not in their class.
  Xie–Tanveer was read in full for #365 (LIT_REVIEW.md §6.2; §9 here): it is silent on gap (b). Olde Daalhuis was read
  at metadata level only (LIT_REVIEW.md §6).
- **`hier.py`'s M = 9 solve is blocked at level 5.** Its first level-5 solve stalls at |r₅| ≈ 43 with the floor rule
  off and at rtol 10⁻¹² alike (#974). Level 5's approach radius (0.095–0.125) moves the approach stage's |g| but not the
  polish stage's end, |r₅| ≈ 42.5 at polish radius 0.15 (#980). §2.7 goes around it, with no levels.
- **M = 9's zero is not reachable in double precision at ξ₁ 0.11 (#1012, #1028).** With level 5's finite-difference
  step raised (`--h5=1e-4`), the solves end at level 5's evaluation noise (|r₅| about 10⁻⁴ to 10⁻³) and level 3's
  (|r₃| 11 to 22 against its noise 24). The corrected r₁ then scatters from start to start: 1.58×10⁶ in norm over four
  seeded centre solves (90% interval of the true spread 9.8×10⁵ to 4.6×10⁶), above the 7.7×10⁵ of re-evaluating one
  state. Through J's smallest singular value 1.03×10¹⁰ that is an ω error of about 1.5×10⁻⁴, above the 10⁻⁴ set
  before the runs, and J refitted on the four centres is not resolved at #1012's offsets (1.2σ and 1.6σ). More seeded
  runs would narrow the interval but leave the error near 10⁻⁴. Multiprecision on the full system gives that zero
  with no nested levels (§2.7).
- **M = 9 is computed in multiprecision (§2.7).** (R)'s first instance holds with a wide margin: κ₉ = −0.033 in ω
  and g₉ = 0.57, and |δ₇|/|δ₅| = 0.035 at one radius (*numerical evidence*). Next: check symbolically whether
  Lemma W's cancellations hold identically in ν (§4, stage 3).

## 1. The statements, their status, and what each needs

### 1.1 As stated

The objects are those of B_tail_M7.md §5.1. 𝔐_M is `hier.py`'s M-harmonic model, with odd harmonics |μ| ≤ M in y and
σ and even harmonics |μ| ≤ M + 1 in c and E. On its tuned set {Ŝ₃ = ⋯ = Ŝ_M = 0} the normalised harmonic-1 multiplier is
s_M(A, ω), with zero p_M. The increment δ_M = s_{M+2} − s_M compares two models, each on its own tuned set. The
profile lives in X_σ (Σ |f_ν| e^{σν} < ∞, σ < σ_F = 1.428). The multipliers are normalised as
Ŝ_ν = Γ(α_ν)Γ(β_ν)S_ν (B_tail.md §6) and measured in W_σ, the same weighted norm Σ |Ŝ_ν| e^{σ|ν|}.

- **Lemma T** (§5.2; *conjecture*, the target). Let B be the box of radius ε about p₇. There are σ ∈ (0, σ_F) and
  explicit Λ, Q, C_f, ρ_* with ρ_*² e^{2σ} ≤ ¼ such that for every odd M ≥ 5 on B:
  - (T1) |f^{[M+2]}_{M+2}| ≤ C_f ρ_*^{M+1};
  - (T2) |δ_M| ≤ Λ e^{σ(M+2)} |f^{[M+2]}_{M+2}| + Q (e^{σ(M+2)} |f^{[M+2]}_{M+2}|)²;
  - (T3) s_M → s_∞ uniformly on B.

  Its consequence is Theorem A(∞) from a certified Theorem A(M = 7) on B, when Σ_{M≥7} |δ_M| < σ_min(J₇) ε.
- **(R)** (§5.2; *conjecture*). sup_B |δ_{M+2}| ≤ κ sup_B |δ_M| for odd M ≥ 5, with κ ≤ ¼.
- **(★)** (§8.4; *conjecture*). For every odd ν ≥ 7, |δ_{ν−2}| ≤ Λ e^{σν} |f^{[ν]}_ν| + (quadratic), with Λ independent
  of ν and σ ≤ 0.736. It is the linear part of (T2), uniformly in ν. The bar 0.736 = ½ ln(1/(4 × 0.0574)) is what
  κ ≤ ¼ needs at the measured profile decay ρ_*² = 0.0574. In angle it asks for paths within 5.5° of the Stokes line.
- **Lemma R** (proof/B_tail_M7.md §6; *proved* by hand and in Lean, *conditional* on (H_6a^M) and T_HH invertible). Near
  a zero of s_M, the Schur-corrected residual of `hier.py` has exactly the zeros of s_M, and a zero is simple for one
  exactly when it is simple for the other. On a whole box this needs a further condition (§6 of that note). The raw
  couplings, such as ∂r₁/∂B₅ ≈ 10¹⁷, cancel exactly in the Schur complement. A consequence the runs test is that the
  zero does not depend on the matching radius ξ₁.

The rest of §6 is *proved*: Lemma O (order counting), Lemma L (the lowest-order increment is linear in the tail),
Lemma C (telescoping) and identity H (the increment as an integral of a Schur-complement coupling G(λ)). Lemma W (the
weight cancels exactly in every tuning step) is *proved* as algebra, given D_entire.md §6.1's normalisation.

### 1.2 What each needs that is not proved

| piece | status | what is missing | where |
|---|---|---|---|
| (T1), profile bound | not proved; numerical evidence ρ_*² = 0.0574 | a contraction for the tuning map in X_σ. The leading map has norm 0.0633 e^{2σ} (0.27 at σ = 0.736), and the A-series corrections (measured term ratio about 0.25) need rigorous bounds | B_tail.md §6; B_tail_M7.md §7 |
| (T2), linear part | *conjecture*: this is (★) | a Λ uniform in ν. The naive bound through the connection coefficients is e^{πων/2} = e^{6.0ν} | B_tail_M7.md §8.4 |
| (T2), quadratic part | not addressed | an explicit Q. Identity H makes G(0) = 0 and δ_M first order in forcing and back-reaction, so Q is the second-order remainder of ∫G dλ | B_tail_M7.md §6 |
| (T3), consistency | *conjecture* | (H_∞), that the untruncated tuned profile exists in X_σ and its harmonic-1 multiplier is defined. (T1)–(T2) make s_M Cauchy, so they give a limit, but not that the limit is s_∞ | B_tail_M7.md §5.1 |
| (H_T^M) for every M ≥ 9 | assumed per M | the tuning Jacobian invertible on B for every M. (T1)'s contraction would give it uniformly | B_tail_M7.md §5.1 |
| (H_6a^M) | *certified* for M = 1, 3, 5, 7 on the boxes of the Theorem A(M) certificates (lemma 6a; at M = 5 and 7 a point box) | M = 9, and a box of radius 10⁻³ | A_lemmas_M.md §§4, 6.2 |
| Theorem A(M = 7) on B, and sup_B \|δ₅\| | not done. Theorem A(M = 5) and A(M = 7) are *certified* on point boxes (radius about 10⁻¹⁸ and 10⁻¹⁵) | enclosures of s₅ and s₇ over a box of radius 10⁻³. The M = 5 box runs of A_M.md §7 failed, and the certificate that passed is a point certificate with a second-order chart. DINF_ANALYTIC.md §4.2 puts M = 7 at weeks of runs and engineering | PROOF.md §4; A_M2.md |
| r₁ against Ŝ₁ | not done at M = 7 | Lemma T is written in normalised multipliers, but the certificate's margin (3.9 for a 10⁻³ box) is in `hier.py`'s r₁. The factor τ′(0) = T̃ of Lemma R must be enclosed, as Lemma P linked the two Jacobians for M = 1 | B_tail_M7.md §6; B_chain.md §8 |

Lemma T serves layer A, the untruncated zero. Gap (b) has a second side in layer B. Theorem B's constants depend on M
([proof/C_selection.md](../proof/C_selection.md) §7), and [proof/B3_borel.md](../proof/B3_borel.md) §3 doubts that
the outer Borel sector (H-σ) stays open uniformly in M. That side is outside Lemma T and outside this note.

### 1.3 A step that does not follow

B_tail_M7.md §5.2 says "(T1) and (T2) give (R) with κ = ρ_*² e^{2σ} (1 + O(…))". Both are upper bounds. Together they
give

```math
\lvert\delta_M\rvert \le b_M := \Lambda C_f\,e^{\sigma(M+2)}\rho_*^{M+1} + Q\,\big(C_f\,e^{\sigma(M+2)}\rho_*^{M+1}\big)^2, \qquad \frac{b_{M+2}}{b_M} \le \rho_*^2 e^{2\sigma} \ \text{ when } \rho_*^2 e^{2\sigma} \le 1 .
```

That is a geometric bound on |δ_M|. It is not (R), which bounds one increment by the previous one and would need a
lower bound on |δ_M| to follow from these. The two forms close the argument differently.

- **Ratio form (Lemma C as written).** The tail is κ/(1 − κ) times sup_B |δ₅|, which would come from certified
  enclosures of s₅ and s₇ over B. Λ and C_f never need numbers. But (R) must be proved as a ratio.
- **Bound form.** The tail is Σ_{M≥7} b_M = b₇/(1 − ρ_*² e^{2σ}) at most. A proof of (★) delivers this form, but then Λ,
  C_f and Q are needed explicitly, in r₁ units, at M = 7.

The data measure ratios (§2), so they speak to the ratio form. A proof of (★) would deliver the bound form.

## 2. What the numbers say about (★)

### 2.1 The inputs

| quantity | value | what it measures | status | source |
|---|---|---|---|---|
| κ₅ = d₅/d₃ | −0.0686 | the zero shift from δ₃ over the one from δ₁ (M = 1 is pre-asymptotic) | numerical evidence | B_tail_M7.md §3 |
| κ₇ = d₇/d₅ | −0.0485 (±0.0013 from c₇'s ±2×10⁻⁵) | δ₅ over δ₃, read in ω | numerical evidence | B_tail_M7.md §3 |
| g_M = \|κ_M\|/\|F_M/F_{M−2}\| | 1.21 (M = 5), 0.85 (M = 7) | Λ e^{2σ} per pair, if Λ does not depend on ν | numerical evidence | B_tail_M7.md §3, §8.1 |
| effective σ = ½ ln g | 0.095, −0.08 | against σ ≤ 0.736 | arithmetic | B_tail_M7.md §8.1 |
| \|x²Δσ₄/Δσ₂\|, \|x²Δσ₆/Δσ₄\| | 0.035, 0.012 | the formal (order-by-order) analogues of κ₅ and κ₇, at x = A² = 7.4 | numerical evidence (fits) | B_tail_M7.md §4 |
| re-tuning of the lower harmonics by F₇ at p₅ | \|ΔF₃\| ≈ 0.28 \|F₇\|, \|ΔF₅\| ≈ 0.11 \|F₇\| | the coupling's structure: direct, not a nearest-neighbour cascade | numerical evidence | B_tail_M7.md §8.1 |
| r₁^{[7]}(p₅) = δ₅(p₅) in r₁ units | −4.49 − 5.26i (modulus 6.9) | δ₅ at one point, ξ₁ = 0.15 | numerical evidence | B_tail_M7.md §2 |
| A-sequence ratios | −0.043 (M = 5), −0.081 (M = 7) | the same increments, read in A | numerical evidence | notes/EEG_PROFILE.md |

What they say:

- Every ratio is inside ¼ by a factor of 3 or more, and the coupling has been below 1 since M = 7. That fits the
  simplest form of (★): Λ_ν of order 1 and roughly independent of ν, as the tuning ratio q_ν is to six digits (B_tail.md
  §2).
- The lowest-order ratios fall faster (0.035, 0.012) than the zero ratios (0.069, 0.049). B_tail_M7.md §8.3 shows why
  the first cannot bound the second. At x* = 7.4 each increment's series is far from its first terms. They are a
  formal check, not an input to a certificate.
- The A ratio grew from −0.043 to −0.081 while the ω ratio fell. (R) bounds the complex δ, while κ_M is read in one
  component of the zero shift. A reading, not established here, is that δ₅ and δ₃ point in different directions in r₁.
  Then neither component's ratio is the ratio of moduli that (R) needs. At one radius that ratio is measured for δ₇
  over δ₅ (0.035, §2.7), not yet for δ₅ over δ₃ (stage 1b of §4).

### 2.2 Which instance each number measures

- **(R)** is stated for odd M ≥ 5, so its first instance is sup|δ₇| ≤ κ sup|δ₅|, a statement about M = 9. κ₅ and κ₇
  are its instances at M = 1 and M = 3, outside the stated range. The data support (R) by extrapolating a two-term
  sequence whose first term is pre-asymptotic.
- **(★)** covers ν ≥ 7, i.e. δ₅, δ₇, and so on. Read with (T2) as an equality, g_M = (Λ_M/Λ_{M−2}) e^{2σ}. So g₇
  compares ν = 7 with ν = 5, across (★)'s lower edge. g₉ is the first ratio wholly inside its range.
- **The lowest order** follows the same indexing. x²Δσ₈/Δσ₆, from `hier.py`'s M = 7 model in the amplitude expansion,
  would be the first lowest-order instance of (R).

So M = 9 adds the first point inside both ranges.

### 2.3 The M = 7 error bar

The zero at ξ₁ = 0.15 by integrator tolerance and machine, with what `trunc_seq_M7.py` makes of it (§7):

| rtol | machine | zero (A, ω/ω∞) | estimate | κ₇ | coupling g₇ | limit L | tail above M = 7, in r₁ |
|---|---|---|---|---|---|---|---|
| 10⁻¹² | cloud (stored) | (2.71922, 1.000022) | ±2×10⁻⁵ quoted | −0.0485 | 0.847 | 0.999985 | 0.246 |
| 10⁻¹³ | win2, x86 (#975) | (2.719240, 1.000025) | 4.1×10⁻⁶ | −0.0487 | 0.851 | 0.999988 | 0.248 |
| 10⁻¹³ | rpi5, aarch64 (#965) | (2.719236, 1.000028) | 5.8×10⁻⁶ | −0.0488 | 0.854 | 0.999991 | 0.249 |
| 10⁻¹³ | rpi5, aarch64 (#974 run 4, 4 centre solves) | (2.719236, 1.000026) | 9.9×10⁻⁶ | −0.0487 | 0.852 | 0.999989 | 0.248 |
| 10⁻¹³ | win2 (#977 run 2, perturbed repeats) | (2.719243, 1.000026) | 4.6×10⁻⁶ | −0.0487 | 0.851 | 0.999989 | 0.248 |
| 10⁻¹⁴ | win2 (#976) | (2.719232, 1.000023) | 7.7×10⁻⁶ | −0.0485 | 0.848 | 0.999986 | 0.246 |
| 10⁻¹⁴ | win2 (#976 and #977 run 1, 3 centre solves) | (2.719234, 1.000025) | 9.1×10⁻⁶ | −0.0486 | 0.850 | 0.999988 | 0.247 |

The estimate column is `m7_outer.py --local`'s estimate (noise plus Jacobian terms) from repeated centre solves. It is
not an enclosure. Every row passes fit3_repeat's harmonics to `trunc_seq_M7.py`, since the newer runs' states were not
read here, so g₇ holds
|F₇/F₅| = 0.0572 fixed.

- Across the rows the zero moves by at most 2.3×10⁻⁵ in A and 6×10⁻⁶ in ω/ω∞. κ₇ moves by 3×10⁻⁴, under 1%. The tail
  above M = 7 stays near 0.25 in r₁, and the margin for a 10⁻³ box stays at 16.
- In A the ratio (A₇ − A₅)/(A₅ − A₃) runs from −0.081 to −0.084 over the rows. It is more sensitive, since 2×10⁻⁵ is 3%
  of A's increment of 6.4×10⁻⁴ (arithmetic on the table and B_tail_M7.md §3).
- Under one repeat rule the 10⁻¹³ and 10⁻¹⁴ zeros are 8.4×10⁻⁶ apart, against estimates of 4.6×10⁻⁶ and 9.1×10⁻⁶
  (#977). So the zero has converged in rtol from 10⁻¹³ on, at the size of these estimates, and the stored 10⁻¹² zero is
  low in A by 1.4×10⁻⁵ (against the 10⁻¹⁴ zero) to 2.3×10⁻⁵ (against the 10⁻¹³ zero). #977 notes that each estimate
  rests on 2 or 3 distinct centre solves.

For (★), the M = 7 zero is settled enough. Its open part is the radius check below.

### 2.4 The radius check (Lemma R)

| ξ₁ | runs | result |
|---|---|---|
| 0.14 | #964, #965, #974 run 3, #975 | zero (2.719332, 0.999994), estimate 1.2×10⁻³ (rpi5, #974). win2: no accepted zero |
| 0.15 | #965, #974 run 4, #975, #976 | the zeros of §2.3 |
| 0.16 | #964, #965 | no accepted zero. Level 3 floors at \|r₃\| 1.2–2.2×10⁻⁵ at rtol 10⁻¹³ |

At ξ₁ = 0.14 the zero differs from 0.15's by 9.6×10⁻⁵ in A, which is 0.08 of its estimate. No radius dependence shows,
and none at 2×10⁻⁵ can show at this noise. r₁'s noise follows level 3's floor, about 2×10⁶ times |r₃| at 0.14 and
7×10⁵ times at 0.15, and that floor is 6×10⁻⁷ to 2×10⁻⁶ at 0.14 against 3×10⁻⁸ at 0.15 (#974; shared note
1795041593464). Lemma R is proved, conditionally, so the check tests the numerics and (H_6a⁷), not (★). It does not
block P6.

### 2.5 What M = 9 would add, and what would test (★)

At M = 9, #965 found that level 5's first solve stalls at |r₅| = 42.7, and that `--floor` takes the stall as level 5's
noise floor. #974 reran it without `--floor` (rtol 10⁻¹³) and with it at rtol 10⁻¹². Level 5 stalls the same way in
both. Its approach solve at ξ 0.1188 stops at |g| ≈ 20 and its polish solve at |r₅| ≈ 43, while levels 9 and 7 converge
inside it. Level 3 never iterates (|r₃| 3.9×10⁵ and 5.2×10⁵). So the floor rule is not the cause, and M = 9 needs a
level-5 design change first in double precision. §2.7's multiprecision system has no levels. #974 also printed K by
level. At M = 9 its blocks into r₃ reach 4.3×10¹⁹ (from level 5) to 3.6×10²² (from level 9), and every block is 8×10³ to
4×10⁴ times M = 7's. That growth alone does not explain the stall (#974).

§2.7 computes the first two of what M = 9 settles. The third is answered at the end of this subsection.

- **δ₇(p₇) = r₁^{[9]}(p₇).** This is one fixed-(A, ω) solve at the M = 7 zero. Since s₇(p₇) = 0, s₉(p₇) is the
  increment, as r₁^{[7]}(p₅) was for δ₅. B_tail_M7.md §3.1 expects "a few tenths", and 0.0485 × 6.9 = 0.34
  (arithmetic).
- **κ₉ and g₉**, from the M = 9 zero. κ₉ is the first instance of (R). (★) at σ = 0.736 allows g₉ up to
  e^{2 × 0.736} = 4.36, which is the same as |κ₉| ≤ ¼ at ρ_*² = 0.0574.
- **The re-tuning pattern.** |ΔF₃|, |ΔF₅| and |ΔF₇| in units of |F₉|, beside 0.28 and 0.11 of |F₇| at M = 7. It shows
  whether the response to the added pair repeats with ν, which is what route 2 of §3 needs.

What would count:

- **A test that can fail.** κ = ¼ allows |δ₇| up to ¼ × 6.9 ≈ 1.7 in r₁ at these points. A value above 1.7, with noise
  well below that, would put (R) with κ = ¼ in doubt at its first instance. It would not refute (R) strictly, since (R)
  compares sups over B and the two values sit at p₅ and p₇. A value near 0.34 continues the sequence.
- **The noise needed.** To read κ₉ to ±20% at the expected 0.34, r₁'s noise must be at most about 0.07. At M = 7 and
  ξ₁ = 0.15 it is 0.016 to 0.028 (half-range, #975, #976). In multiprecision at M = 9 it is far below that (§2.7).
- **The lowest-order instance is not cheap.** If the lowest-order ratio stays near 0.012, |Δσ₈| ≈ 0.012 × 7.9×10⁻⁹ /
  7.4² ≈ 1.7×10⁻¹² (arithmetic). That is far below the agreement of `amp_trunc_hiermodel.py`'s legacy fits at J = 500
  (≤ 4.2×10⁻¹⁰ at σ₁–σ₅, B_tail_M7.md §4). The script takes only M, K, J and wf, so a finer fit is a code change and a
  pilot.

**The re-tuning pattern of M = 7 does not repeat** (*numerical evidence*, one point each; `zeros_by_M.py retune`,
`inner_stokes/data/retune_by_M.csv`). Adding the pair M at the M − 2 zero moves F_ν by ΔF_ν, here over |F_M|:

| M | \|ΔF₃\| | \|ΔF₅\| | \|ΔF₇\| |
|---|---|---|---|
| 7 | 0.277 | 0.114 | |
| 9 | 0.135 | 0.036 | 0.053 |

The M = 7 row, in multiprecision, agrees with the double-precision 0.28 and 0.11. No M = 9 entry matches it, either at
the same ν (0.135 against 0.277) or at the same distance below the top (ΔF₇ 0.053 against ΔF₅ 0.114, ΔF₅ 0.036 against
ΔF₃ 0.277). One operator up to a shift in label space would need the second match. So route 2 of §3 gets no support.
This does not refute it: these are two instances in raw F_ν, the M = 7 one reaches down to the lowest tuned harmonic,
and the operator may be constant only in another normalisation. The route must first name that normalisation. The
largest move is still ΔF₃ at both M, so the coupling is still not a nearest-neighbour cascade.

### 2.6 The truncated models' amplitude series past σ_{M+1} (#1016)

`amp_flint_par.py --trunc M` computes hier's model 𝔐_M with the phys fit. It keeps odd harmonics ≤ M and even ≤ M + 1
in every product, in e^{−P} and ⟨F²⟩, and in the de-mixing sum, tunes harmonics 3..M, and fits the families present.

**What holds** (numerical evidence, `amp_trunc_checks.py`, raw I1016-mac):
- With M ≥ K it is bit for bit the untruncated run, in sigma_str, f and fit_info. This was checked at K 7 with one
  process (M 7 and 9) and at K 9 with two (M 9). `--trunc 5` at K 7 first differs at σ₃, which is the control.
- σ₁..σ_M equal the full series to the 20 stored digits at J 1000 and 1500, for M = 3 (K 9) and M = 5 (K 11). The phys
  fit's errors are 2×10⁻²⁸ to 4×10⁻²³.
- amp_trunc.py's truncation (even harmonics ≤ M − 1) first changes σ_M, by 7.5×10⁻⁵ at M = 3 and 5.0×10⁻⁸ at M = 5, as
  B_tail_M7.md §3 found.

**The finding: hier's truncated models carry ln j terms in their late orders, which the full model lacks.** At S_1's
first truncated order k = 2M + 3, the normalised sequence is c ln j + S + O(1/j):

| model | k | c (coefficient of ln j in S_1^(k)'s sequence) | relative change, J 1000 → 1500 |
|---|---|---|---|
| 𝔐₃ | 9 | 2.4005×10⁻⁴ − 9.551×10⁻⁵ i | 6×10⁻¹⁷ |
| 𝔐₅ | 13 | 2.7216×10⁻⁸ + 9.765×10⁻⁸ i | 6.5×10⁻¹² |

The full model's sequence fitted the same way gives c ≈ 1×10⁻¹³, which is noise. A fit without the log column, phys or
legacy, absorbs c ln j into S. Its σ_{M+1} then drifts by (c/S_1^(1)) ln J, which accounts for the measured drift with
ratio 1.033 at both M. This is the ln J drift #996 saw, 3.9×10⁻⁶ per doubling at M = 3. With `--fit-logs 1` (ln j
columns) the constant is J-independent, to 3×10⁻¹⁷ at M = 3 and 2.4×10⁻¹⁹ at M = 5. But it is then defined only
together with the log's scale, since rescaling j by λ moves it by c ln λ.

**The tuned harmonics carry logs from their own first truncated order, 2M + 4 − ν.** That is where the omitted harmonic
M + 2 reaches harmonic ν, through the lapse harmonic M + 2 − ν: k = 7 for ν = 3 at M = 3. The logs sit on different
families in different sequences (`amp_trunc_basis.py`, steps of the fitted constant over Mf 6 → 8 → 10):

| sequence of 𝔐₃ | the basis that converges | steps | what fails |
|---|---|---|---|
| S_1^(9) | ln j on the main family | 1.7×10⁻¹⁰, 9.9×10⁻¹⁴ | neighbour logs alone, about 1×10⁻⁴ |
| S₃^(7) | ln j on every neighbour family | 1.2×10⁻¹⁰, 1.0×10⁻¹² | with a main-family log, 6×10⁻⁵ to 1.3 |

A log column that is absent hurts the fit. Over the fit window ln j is nearly a combination of 1 and the 1/j terms, so
a spurious column trades with the constant. So no fixed basis serves every (ν, k). Without the right one, f₃^(7) is
off by a few percent (fit error 1.5×10⁻⁷ against |S₃| = 4.3×10⁻⁶) and f₃^(9) is undetermined (fit error 1.4). The
series then fails from σ₅ on: in a pilot at K 17, S_1's fit error is 0.14 at k = 11, and σ is near 10³ by k = 15.

**Consequence.** The amplitude-series route to #996's p_M is closed past σ_{M+1}. The constants of a truncated model's
late orders need a log convention, which hier's zero would have to fix. The higher orders cannot be computed reliably
to test any convention, so no convention can be calibrated this way. Even Δσ_{M+1} itself is J-dependent without the log
and convention-dependent with it (§6 item 5). With the log separated at λ = 1, Δσ₄ = 1.354×10⁻⁵ + 4.84×10⁻⁶ i for M = 3
and Δσ₆ = −3.98×10⁻⁹ + 9.66×10⁻⁹ i for M = 5. Both still carry the tuned harmonics' fit errors, which are not
quantified.

### 2.7 M = 9 in multiprecision (#360)

**Verdict: (R)'s first instance holds with a wide margin** (*numerical evidence*, one zero, not certified). The M = 9
increment is κ₉ = −0.033 of the M = 7 one in ω and −0.051 in A, against the ¼ that (R) allows. The coupling per pair
is g₉ = 0.57, against 4.36. δ₇(p₇) = r₁^{[9]}(p₇) is 0.035 of |δ₅(p₅)| in modulus at the same radius (below).

| M | A | ω/ω∞ | κ_M in ω | κ_M in A | \|F_M/F_{M−2}\| | g_M |
|---|---|---|---|---|---|---|
| 5 | 2.718579189 | 0.999228403 | −0.069 | −0.043 | 0.0569 | 1.21 |
| 7 | 2.719237741 | 1.000025563 | −0.049 | −0.083 | 0.0572 | 0.85 |
| 9 | 2.719204124 | 0.999999444 | −0.033 | −0.051 | 0.0573 | 0.57 |

`inner_stokes/data/zeros_by_M.csv` holds M = 1 to 9 with κ_M, g_M and the limit estimator
(`zeros_by_M.py csv --m9=FILE`, with `tune_p3_k1.json` of the raw folder `I360-macm3/m9/`).

**Method.** `m7_wind.py tune` and `m7_zero_mp.py run` at 256 bits on the full 𝔐₉ system, with no nested levels, on the
path ρ = ξ₁ = 0.11. `m9_sys_check.py` compares 𝔐₉'s equations with 𝔐₇'s and `inner_np`'s (`--mutate=coupling` fails).
At fixed (A, ω) the harmonics 3 to 9 are tuned, then one full Newton step moves (A, ω).

**A small full step counts only at a tuned state.** The Schur complement in (A, ω) is about 10⁻¹⁹ in raw units, and
harmonics that are off corrupt it (§8.1 saw this at M = 7). The plain alternating Newton gave a full step of 7.5×10⁻⁹
and then one of 3.4×10⁻⁶. At the second point the untuned state gave 1.4×10⁻¹⁰ and the tuned one 4.3×10⁻⁸.

**Checks on the zero.**
- The full step at the third point is at most 1.7×10⁻¹³ in (A, ω/ω∞) in its two evaluations. The bar was 10⁻⁸.
- At the second point, radii 0.11 and 0.10 give full steps that agree to 3×10⁻¹³. The bar was 10⁻⁷.
- At 320 bits the full step at the third point agrees with the 256-bit one to 4×10⁻²³ (tolerance 10⁻³² in both).
- Control: with one coupling sign flipped, the full step from a point by the zero is 1.4 in (A, ω/ω∞)
  (`--mutate=coupling`, ρ = 0.10).

**δ₇(p₇)** is r₁ at the M = 7 zero with harmonics 3 to 9 tuned, in `hier.py`'s units (`zeros_by_M.py r1`; its `check`
compares the conversion with `hier.demixed_multi`, and `--mutate=nodemix` fails). It depends on the radius:

| ρ = ξ₁ | 0.11 | 0.10 | 0.09 |
|---|---|---|---|
| r₁ | 0.241 + 0.121i | 0.251 + 0.131i | 0.266 + 0.131i |
| modulus | 0.270 | 0.283 | 0.296 |

The zero does not depend on the radius (Lemma R), but r₁ off the zero does, through τ′(0). §2.5's bars were read at
ξ₁ = 0.15, which this path does not reach (at 0.12 the step size collapsed), so |δ₇| is not read against 0.34 or 1.7.
δ₅(p₅) = r₁^{[7]}(p₅), tuned the same way at the M = 5 zero, is in one normalisation with it (`zeros_by_M.py delta`,
`inner_stokes/data/delta_by_radius.csv`):

| ρ = ξ₁ | 0.11 | 0.10 |
|---|---|---|
| \|δ₅(p₅)\| | 7.69 | 8.13 |
| \|δ₇(p₇)\| / \|δ₅(p₅)\| | 0.0352 | 0.0349 |

From radius 0.11 to 0.10 the two moduli move by +5.7% and +4.8%, and their ratio by −0.9%. So the radius factor is
nearly common, and the ratio at one radius is a usable measure across M. It is 0.035, against the ¼ of (R), at the
points p₅ and p₇.

**The limit.** The geometric estimator of `trunc_seq_M7.py` gave ω/ω∞ → 0.999989 from M = 7. From M = 9 it gives
1.0000003, so the M = 7 estimate was off by 1.2×10⁻⁵. The tail past M = 9 is +8×10⁻⁷ if
the ratio stays at κ₉, and at most |d₉|/3 = 8.7×10⁻⁶ if every later |κ| ≤ ¼ (*conditional* on that). The ratios still
fall, by about 0.7 a pair, so no estimator here is a bound. In A the limit reads 2.719206.

**What it does not show.** (R) is a statement about sups over the box B, and these are point values. Nothing here is
uniform in M. M = 9 is one more instance, the first inside (★)'s range (§2.2).

## 3. Candidate routes to (★)

These are named, not claimed. Each lists where the idea is in the notes, the literature the notes cite for it and how
far that was read (LIT_REVIEW.md §6), and what the route would need.

1. **The reality form and a strip-analytic Borel estimate.** B_tail_M7.md §8.4 gives it as candidate 1. PROOF.md §5
   states the geometric version as Tanveer's formulation. It continues the characteristics into complex θ and tracks
   where the label θ₀ meets F's singularities. For real F the jump is 2i Im y⁺ on the Stokes line. So (★) becomes a
   bound on Im δy⁺ there, a Laplace integral along arg ζ = 0⁺. In the label variable that is a Borel estimate on a strip
   of half-width about 0.74, inside the profile's 1.43.
   - *Literature.* Costin–Tanveer's Ann. IHP C 24 (2007) 795–823 (arXiv:math/0608290) proves existence and Borel
     summability at large |x| in poly-sectors for evolution PDEs of order n > 1 under a cone condition. Their
     Navier–Stokes paper (arXiv:math/0612063) proves Borel summability in 1/t with data analytic in a strip, in
     weighted Fourier norms. Both were read in full for #987 (LIT_REVIEW.md §6.1). Xie–Tanveer (ARMA 166 (2003))
     continues into complex domains with weighted spaces. It was read in full for #365 (LIT_REVIEW.md §6.2, §9 here):
     its weights are algebraic, and its scalar construction meets the arc to the anti-Stokes line that route 1 must
     avoid.
   - *Reading (#987).* The inner problem is not in either paper's class. It fits the Navier–Stokes paper in three
     respects: it is Gevrey-1 in the small variable (u = ξ² in place of t), the periodic variable carries strip
     weights, and the nonlinearity has no θ-derivative. Two hypotheses fail.
     - The θ-operator ω∂_θ is first order and skew. No parabolic kernel absorbs the factor μ, as the Bessel kernel
       absorbs |k|² there.
     - The Borel transform in 1/u is singular at p = ½ on ℝ⁺, and the multipliers are the jump between lateral sums.
       Their Theorem 1.2 has U analytic in a neighbourhood of ℝ⁺, with no Stokes phenomenon.

     The 2007 paper also fails n > 1, since the inner problem is first order in u. What carries over is the
     Navier–Stokes paper's machinery with θ in place of x: the weighted-Fourier norm, the Borel-plane spaces A^α and
     A^α_1, and Lemma 3.2's trade of strip width for a radius in p. The trade is the form route 1 needs, because on
     the ray arg u = φ the label moves by −iωφ, so a complex Laplace direction costs strip width in proportion to
     |φ|, while the lateral sums at arg p = 0± need only small rotations. What no source read here supplies is
     the X_σ-valued form of Costin's 1998 rank-1 analysis: the continuation past p = k/2 and the jump, with bounds
     uniform in the harmonic. That is the extension route 1 needs, and the Needs below stand with the first one
     answered. Changing to the characteristic variables (u, θ₀) removes the transport, but it puts u^{±iμω} into the
     coefficients, which leaves Braaksma's and Costin's meromorphic hypotheses.
   - *Needs.* First, a check that the inner problem fits Costin–Tanveer's hypotheses. As written it is an ODE system in
     ξ coupled through θ, with the label carried along θ₀ = θ − 2ω ln ξ, not an evolution PDE in ℝ⁺ × ℂ^d. Second,
     lateral sums built along paths near the Stokes line. Every construction so far (`inner_np.py`) starts on the
     anti-Stokes line (β = π/4) and meets e^{πνω/2} on the arc back. Third, the location of F's singular strings at
     |ξ| = O(1), which has not been computed (B_tail.md §3, §7 item 3). F's singularities reach the label at
     β = ±0.187, and the path needs β ≤ 0.096, half-way to them.
2. **The coupling as one limit operator.** B_tail_M7.md §8.4 gives it as candidate 2. Suppose that for large ν the map
   from the new pair's data to the re-tuned low harmonics is one operator up to a shift in label space. Then (★)
   reduces to a bound on that operator, plus finitely many computed cases.
   - *Evidence.* q_ν is ν-independent to six digits (B_tail.md §2), and the leading tuning map is a weighted shift
     (B_tail.md §6).
   - *Literature.* No source in the notes treats this step. PROOF.md §3 names Reiterer–Trubowitz's split into high and
     low Fourier modes (CMP 368 (2019) 143; abstract and introduction read) as the model for the tail.
   - *Needs.* Identity H's Schur complement G_ν written so that its ν → ∞ limit can be taken, a proof that the limit
     exists and a bound on it, and an explicit rate for ν beyond the computed cases. The first data, the M = 9
     re-tuning pattern, does not repeat M = 7's in raw F_ν (§2.5), so the normalisation comes first.
3. **Lemma W with cancellations uniform in ν.** This is B_tail_M7.md §8.2, building on D_entire.md §6.1–6.2. The weight
   cancels exactly in each tuning step. But the Darboux sums converge only after two exact cancellations of their
   O(1/j) parts, shown so far for harmonic 1 at order 3. If those cancellations are identities in ν, a ν-uniform
   O(j⁻²) remainder gives the lowest-order, formal form of (★).
   - *Literature.* The step factors T^{(ν)}_j = (α_ν)_j (β_ν)_j / j! carry the large parameter α_ν = (1 + iνω)/2, so
     the tools are large-parameter asymptotics of Gauss and Kummer functions. Paris (J. Classical Anal. 2 (2013)
     183–203) was read in full for Proposition 4. Temme (JCAM 2003) was read as an abstract, and Olde Daalhuis's
     large-parameter papers were not read (LIT_REVIEW.md §6, §8).
   - *Needs.* The cancellation identities for general ν, then the remainder bound.
   - *Limit.* B_tail_M7.md §8.3 shows that the lowest order does not fix the ratio at x* = 7.4. This route gives a
     formal (R). A certificate also needs each increment's whole series, which is route 4's machinery applied to δ_M.
4. **A bypass through the amplitude series.** This is PROOF.md §4 route A3, [proof/D_entire.md](../proof/D_entire.md),
   and [proof/P5_scope.md](../proof/P5_scope.md) §1. Every order of the amplitude expansion is a trigonometric
   polynomial, so no harmonic truncation enters. Theorem A(∞) becomes *conditional* on (H_σ), (H_T) and (H_ω) instead of
   Lemma T, and the fixed-ω conditional certificate exists (PROOF_QUEUE.md P5).
   - *Needs.* The type bound (H_T), which is P5's new mathematics, and rigorous σ_k.
   - *What it does not do.* It does not prove (★). It does not remove gap (b) at the level of existence either, since
     the series-defined S₁ must still be shown to be the multiplier of an untruncated solution (DINF_ANALYTIC.md §4.3).
     It changes what P6 is for. If P5's route lands, (★) is needed for Theorem B in the strip-analytic setting
     (PROOF.md §7, stage 6), and not for Theorem A(∞).
5. **Late-order (Dingle) prefactors of the neighbour families.** This builds on B_tail.md §3. The family amplitudes fall
   by 10⁴–10⁸ per pair instead of growing by about 25. A formal late-order computation of their prefactors as functions
   of ν would give a formal (★) and predict Λ_ν.
   - *Literature.* Chapman–King–Adams (Proc. R. Soc. A 454 (1998) 2733–2755), already the formal backbone of
     Proposition 4 (PROOF.md §3).
   - *Needs.* The family prefactor in closed form for general ν. The route is formal, so it could guide routes 2 and 3
     but not replace them. B_tail.md §3 leaves one point open. The ν′ = ±3 amplitudes grow with k (10⁻¹⁶ to 10⁻⁸),
     and whether that is a real subleading term or fit contamination is not resolved.

Every route assumes Braaksma's theorem at fixed M (C_selection.md, Lemma B4(M)), as Theorem A(M) does. Costin (Duke
Math. J. 93 (1998)) gives its transseries form (PROOF.md §3). Neither gives uniformity in M.
Baldomá–Capiński–Guardia–Seara (arXiv:2206.13840) is the template for certifying a finite-M Stokes constant, which
serves Theorem A(M = 7). Lombardi's monograph is another instance of existence exactly when an exponentially small
coefficient vanishes (PROOF.md §3). Neither is a route to (★).

## 4. Staged plan

| stage | goal | first runnable step | cost | decision it informs |
|---|---|---|---|---|
| 0 | M = 9 converges | done, in multiprecision (§2.7), which also gives stage 1's r₁^{[9]}(p₇) and stage 2's zero. `hier.py`'s level-5 stall (#974) is not fixed | about 20 min an evaluation on an M3, one thread | (★)'s inputs hold at M = 9. Go on to stage 3 |
| 1 | the first instance of (R), and a coupling ratio inside (★) | done in multiprecision (§2.7), at ξ₁ 0.10 and 0.11: \|δ₇\|/\|δ₅\| = 0.035. The re-tuning pattern does not repeat (§2.5) | as stage 0 | (R) holds at its first instance. Route 2 has no support from the pattern |
| 1b | the ratio of moduli in one normalisation | an M = 5 fixed-(A, ω) solve at p₃, ξ₁ 0.15, giving δ₃(p₃) in the units of \|δ₅(p₅)\| = 6.9 | one M = 5 solve, minutes | \|δ₅(p₅)\|/\|δ₃(p₃)\| beside κ₇ read in ω (−0.049) and in A (−0.081). It shows which number (R)'s κ is |
| 2 | the M = 9 zero | done, in multiprecision (§2.7) | several evaluations of stage 0's size | κ₉ = −0.033 in ω, g₉ = 0.57 ≤ 4.36 |
| 3 | route 3's cancellations, uniform in ν | generalize `_sym_tail` of `exact_sigma.py` (D_entire.md §6.2) to the first tuned order of harmonic ν, with ν symbolic in sympy | desk work and sympy, a few days (estimate); no long run | If the O(1/j) cancellations are identities in ν, write them as *checked symbolically* and go to the remainder bound. If they hold only for some ν, stop route 3 |
| 4 | route 1 against its literature | done in #987 (§3, route 1; LIT_REVIEW.md §6.1): read Costin–Tanveer 2007 and math/0612063 in full, and record in LIT_REVIEW.md what they assume and prove, against the inner problem's form | reading, 1 to 2 days (estimate) | whether the inner problem is in their class, and if not, which hypothesis fails |
| 5 | route 2's limit operator | write identity H's G_ν in normalised units for general ν, and evaluate it at ν = 7 and 9 from stages 1 and 2 | unknown until stage 3 shows how G is computed | If a limit exists, bound it and its rate. If not, drop route 2 |
| 6 | Theorem A(M = 7) on B, with s₅ and s₇ enclosed | the A(M = 5) design (A_M2.md) scaled to M = 7 | weeks of runs and engineering (DINF_ANALYTIC.md §4.2) | only after a route to (★) has passed stages 3 to 5, and only if P5 has not made Lemma T unnecessary for Theorem A(∞) (route 4) |

Stages 0 to 2 are done (§2.7). Stage 1b can run at any time. Stages 3 and 4 are desk work. Stage 5 waits on stage 3,
and stage 6 comes last. The costs of stages 3 to 5 are estimates.

## 5. Proposed text (for the coordinator)

**PROOF_QUEUE.md**, the P6 row's Status cell, replacing "queued":

> scoping note written (2026-11-18, [notes/P6_scope.md](P6_scope.md)): (★) stays the open inequality, and no number
> contradicts it. M = 9, computed in multiprecision, gives (R)'s first instance: κ₉ = −0.033 in ω (*numerical
> evidence*, §2.7). The M = 7 error bar moves κ₇ by under 1%. Five routes are named (a strip-analytic Borel estimate, a
> limit operator, ν-uniform Lemma W cancellations, the amplitude-series bypass of P5, late-order family prefactors), and
> none has been checked against its source. Next: route 3's symbolic check.

**proof/B_tail_M7.md** §5.2, replacing "(T1) and (T2) give (R) with κ = ρ_*² e^{2σ} (1 + O(Q e^{σ(M+2)} |f_{M+2}| /
Λ))." by:

> (T1) and (T2) give the geometric bound |δ_M| ≤ b_M := Λ C_f e^{σ(M+2)} ρ_*^{M+1} + Q (C_f e^{σ(M+2)} ρ_*^{M+1})², with
> b_{M+2}/b_M ≤ ρ_*² e^{2σ}. That is not (R), which bounds each increment by the previous one. With (T3) it gives
> |s_∞ − s₇| ≤ Σ_{M≥7} b_M directly, with Λ, C_f and Q needed explicitly.

**proof/B_tail_M7.md** §8.4, "a consistency statement (T3) that follows from (★) and (T1)" → "… that follows from (★),
(T1) and (H_∞)".

**proof/B_tail_M7.md** §9, the row of the M = 7 zero, append: "rtol 10⁻¹³ and 10⁻¹⁴ on x86 and aarch64 move it by at
most 2.3×10⁻⁵ in A and 6×10⁻⁶ in ω/ω∞ (#965, #975, #976, #977). Under one repeat rule the 10⁻¹³ and 10⁻¹⁴ zeros agree
within their noise estimates (#977), so the 10⁻¹² zero quoted here is low in A by 1.4–2.3×10⁻⁵. Four centre solves at ξ₁
= 0.15 give a noise estimate of 9.9×10⁻⁶ (#974). Radius independence is untested at 2×10⁻⁵. The ξ₁ = 0.14 zero's noise
estimate is 1.2×10⁻³ (#974), and ξ₁ = 0.16 gives no accepted zero (#964, #965)."

## 6. Discrepancies

1. B_tail_M7.md §5.2 derives (R) from (T1) and (T2), which are upper bounds and give only a geometric bound (§1.3).
2. B_tail_M7.md §8.4 says (T3) follows from (★) and (T1). That omits (H_∞), the hypothesis of §5.1 under which s_∞ is
   defined.
3. B_tail_M7.md §9 lists κ₅ = −0.069 and κ₇ = −0.049 as the numerical evidence for (R). Both lie outside (R)'s stated
   range M ≥ 5 (§2.2). That is not wrong, but the evidence is an extrapolation.
4. The quoted M = 7 zero, (2.71922, 1.000022) ± 2×10⁻⁵ at rtol 10⁻¹², is low in A by 1.4×10⁻⁵ to 2.3×10⁻⁵ against
   the rtol-converged zeros of #977, at or just beyond its own error bar. #975 and #977 already report this. It changes
   none of (★)'s inputs by more than 1% (§2.3).
5. B_tail_M7.md §4 and §9 quote Δσ₄ = (−2.83 − 2.45i)×10⁻⁵ (M = 3) and Δσ₆ = (7.7 + 1.9i)×10⁻⁹ (M = 5) from legacy fits
   at J = 500, and the lowest-order ratios 0.035 and 0.012 built on them (§2.1 here). These are not converged numbers.
   The truncated models' sequences at those orders carry ln j terms. Without the log the shifts drift with J, and with
   it they depend on the log's scale. At λ = 1 they are 1.354×10⁻⁵ + 4.84×10⁻⁶ i and −3.98×10⁻⁹ + 9.66×10⁻⁹ i (§2.6).

## 7. Reproduce

From `solver/proof/`, with the harmonics of fit3_repeat in every line (B_tail_M7.md §10). Each prints the κ₇,
coupling, limit and tail of one row of §2.3.

```
X=0.148977988,0.014770713,0.008424206,0.001511189,0.000474205,0.00012168
python3 trunc_seq_M7.py --c7=1.000022,2.719219,$X          # rtol 1e-12 (stored): -0.0485, 0.847, L 0.999985, |r_1| 0.246
python3 trunc_seq_M7.py --c7=1.000025476,2.719240421,$X    # rtol 1e-13, win2 (#975): -0.0487, 0.851, L 0.999988, 0.248
python3 trunc_seq_M7.py --c7=1.000028,2.719236,$X          # rtol 1e-13, rpi5 (#965): -0.0488, 0.854, L 0.999991, 0.249
python3 trunc_seq_M7.py --c7=1.000026,2.719236,$X          # rtol 1e-13, rpi5 (#974): -0.0487, 0.852, L 0.999989, 0.248
python3 trunc_seq_M7.py --c7=1.000025865,2.719242554,$X    # rtol 1e-13, win2 (#977 run 2): -0.0487, 0.851, L 0.999989, 0.248
python3 trunc_seq_M7.py --c7=1.000022996,2.719232205,$X    # rtol 1e-14, win2 (#976): -0.0485, 0.848, L 0.999986, 0.246
python3 trunc_seq_M7.py --c7=1.000024742,2.719234224,$X    # rtol 1e-14, win2 (#976 + #977 run 1): -0.0486, 0.850, L 0.999988, 0.247
```

The remaining numbers derived here are arithmetic on quoted values, with the formula given where they appear: ½ ln g,
e^{2 × 0.736}, the A ratios, 0.0485 × 6.9, ¼ × 6.9, the Δσ₈ estimate, and 0.736/(2ω∞) = 0.096 rad (5.5°).

## 8. The M = 7 zero in multiprecision, and the C² certificate at M = 7 (#360)

Progress (UTC; the first step of #360, set by the triage of 2026-12-17):

- 2026-12-18 03:52: started on `wip/i360-m7`. Raw output in `I360-mac/` of the raw-data repository.
- 2026-12-18 04:00: `certify_M.py` takes M = 7 (start ray 5π/16 from r₀ = 0.0545, inner_np's `r0_for`), and
  `certify_M_sys.py selftest` compares the system with `inner_np` at M = 7 (1.3×10⁻¹⁵; `--mutate=coupling` fails by
  2.4). `m7_zero_mp.py run` started: Newton at ξ₁ = ρ = 0.15 from #1002's zero.
- 2026-12-18 04:22: the run at 0.15 stopped after one iteration. From #1002's (A, ω), 1.8×10⁻⁵ from the point where
  hier.py tuned the higher harmonics, the raw harmonic-7 jump at 0.15 is 22, in the nonlinear range, and the first
  Newton step moved B₃ by 4×10⁻⁴. Restarted at ρ = ξ₁ = 0.12, where the same raw jumps are 1.4×10⁶ times smaller
  (raw `I360-mac/README.md`, runs 1 and 2).
- 2026-12-18 04:56: at 0.12 the Newton converges once full steps alternate with H steps (the higher harmonics
  re-tuned at fixed (A, ω)): the outer Schur complement there is about 10⁻¹⁶ in raw units, and an inner residual
  above about 10⁻¹⁷ corrupts it. Full steps 3.6×10⁻⁶, 2.3×10⁻⁶, 2.5×10⁻¹¹, 1.2×10⁻²⁰; max|g| 3.1×10⁻²⁵ after the
  last H step. Next: the floor at 0.12, then the certificate's system (ρ 0.2, ξ₁ 0.3).
- 2026-12-18 05:16: the run at 0.12 stopped at the floor rule (iteration 12). On the certificate's system the zero's
  full Newton step is 1.0×10⁻⁴³ (PASS), and the shift control fails as required.
- 2026-12-18 05:38: the C² pilot at M = 7 ran its 150 steps (start data 145 s, then 1.22 s per step, 104 MB).
- 2026-12-18 05:50: section written. Stopped here, as #360's first step asks: no certificate run was started.

### 8.1 The zero

The M = 7 zero, by Newton steps on the D-jumps g of `certify_M.py` (proof/A_M.md §1) at 256 bits
(`solver/proof/m7_zero_mp.py`; the zero and every iteration are in `solver/proof/data/M7_zero_mp.json`):

| quantity | value | from |
|---|---|---|
| A | 2.71923774123696315458 | `M7_zero_mp.json` (`m7_zero_mp.py compare` prints it) |
| ω/ω∞ | 1.00002556319903343257 | the same |
| run's system (ρ = ξ₁ = 0.12): max\|g\|; full Newton step | 3.1×10⁻⁶⁰; 3.8×10⁻⁶⁰ | `M7_zero_mp.json`, iteration 11 |
| certificate's system (ρ 0.2, ξ₁ 0.3, mixed): max\|g\|; full step | 3.5×10⁻³⁸; 1.0×10⁻⁴³ (outer), 1.8×10⁻⁴⁴ (inner) | `M7_zero_mp_check.json` (`check`) |
| every condition at ξ₁ 0.3: max\|g\|; full step | 1.4×10⁻³⁵; 2.2×10⁻⁵⁰ | the same |

What the ± is. Numerical evidence, not a certificate. The zero is the iterate with the smallest max|g|, and its ± is the
full Newton step: the distance to the zero of g's linearization, with g as the integrator computes it
(`certify_M.numerics_point`: order 30, local tolerance 10⁻³², from the optimally truncated series). The integrator's
own error is not in that number. The two systems end at different radii on different step grids (222, 172 steps
against 292, 111, 38), and the zero of one is the zero of the other to 1.0×10⁻⁴³. They share the start series, the
equations (`certify_M_sys.SysM`), the integrator and the ray up to 0.12. g is in raw jump units, with no
normalization, so max|g| is not comparable between the two systems.

Against hier.py's double-precision zeros (`m7_zero_mp.py compare`; the bar, set before the run, is 3 standard errors
of #1002's zero):

| reference | (A, ω/ω∞) | its ± | distance | in units of its ± |
|---|---|---|---|---|
| #1002, ξ₁ 0.15 | (2.719236758, 1.000025616) | 1.64×10⁻⁶, standard error | 9.8×10⁻⁷ | 0.60 |
| #1004, ξ₁ 0.145 | (2.719237890, 1.000030668) | 6.34×10⁻⁶, standard error | 5.1×10⁻⁶ | 0.81 |
| B_tail_M7.md §2, revised | (2.71924, 1.000025) | 10⁻⁵, noise estimate | 2.3×10⁻⁶ | 0.23 |
| B_tail_M7.md §2, affine fit | (2.71922, 1.000022) | 2×10⁻⁵, noise estimate | 1.8×10⁻⁵ | 0.90 |

The checks and their controls: `check` passes (largest full step 1.0×10⁻⁴³ against 10⁻²⁰), and `--mutate=shift` (the
zero moved by 10⁻¹⁸ in A, with the higher harmonics along the tilt) returns a step of 1.00×10⁻¹⁸ and fails. `compare`
passes, and `--mutate=ref` (#1002's zero moved by 10⁻⁴ in A) fails.

How it was made. The start is #1002's (A, ω) with the higher harmonics hier.py tuned at its zero (`certify_M.START[7]`).
At hier's matching radius 0.15 the start's raw harmonic-7 jump was 22, outside the linear range, and the first Newton
step moved B₃ by 4×10⁻⁴ (raw `I360-mac`, run 1). At 0.12 the same start's largest raw jump was 3.8×10⁻⁶ (run 2), and
Newton converged once full steps alternated with steps of the higher harmonics alone at fixed (A, ω). The outer Schur
complement at 0.12 is only 3.4×10⁻¹⁶ and 1.2×10⁻¹⁶ in raw units (`m7_zero_mp.py structure`), so an inner residual of
1.6×10⁻¹⁴ already spoiled the outer step: it moved A by 3.3×10⁻⁶ where the zero was 9.8×10⁻⁷ away. After the
alternation the full steps fell as 2.5×10⁻¹¹, 1.2×10⁻²⁰, 1.5×10⁻³⁹ and 3.8×10⁻⁶⁰, and iteration 12 stopped at the
floor rule: the last full step cut max|g| by 0.23.

The conditioning on the certificate's system (`m7_zero_mp.py structure`, raw units):

| | M = 5 (`data/A_M_refine_M5_d.json`) | M = 7 (`data/M7_zero_mp_check.json`) |
|---|---|---|
| cond(Dg) | 1.6×10¹⁵ | 6.2×10²² |
| harmonic 3 block, then with the higher harmonics eliminated | 5.6×10¹², then 1.1×10⁷ | 5.7×10¹⁷, then 1.1×10⁷ |
| harmonic 5 block, then eliminated | 3.2×10¹⁴ | 1.8×10²⁰, then 4.1×10¹⁴ |
| harmonic 7 block | | 1.2×10²² |
| outer Schur complement | 0.383, 0.204 | 0.384, 0.205 |

The raw conditions at 256 bits carry this, with the Newton steps formed at 768 bits (`certify_M.KPREC`). The
Schur-corrected conditions of DINF_ANALYTIC.md 4.2 were not needed: they fix a double-precision floor.

### 8.2 What the C² certificate needs at M = 7

The state has 25 complex unknowns (3M + 4) at M = 7, against 19 at M = 5. The C² sets carry 8 first-order columns and
36 second-order pairs, against 6 and 21. What each piece does at M = 7:

| piece | in M | at M = 7 |
|---|---|---|
| `certify_M_sys.SysM` | generic | selftest against inner_np 1.3×10⁻¹⁵ (`--mutate=coupling` fails by 2.4) |
| `certify_M.py` path, numerics, Newton steps | generic, given START, R0 and ARG for M = 7 (added) | ran here |
| `fixed_point_M.start_data_M` | generic | ran in the pilot: N = 171, consistent with the series jets |
| `certify_M2_lohner` (LohnerM2, secondvar) | generic | selftest 2.7×10⁻⁴⁵ (`--mutate=lin2` fails by 0.41) |
| `certify_M2.py box` | generic | the pilot below |
| `certify_M2.py chart` | Γ from float64 Dg and D2 | needs multiprecision (1); Γ = 0 for pilots (added) |
| `certify_M2_fd.py run` | generic | 32 numerics points; not run |
| `certify_M2_fd.py combine`, `structure` | float64 D2, `la.inv` of D1 | need multiprecision (1) |
| `certify_M2.py krawczyk`, `controls` (C0–C8, C6b), `d2check`, `export6a` | generic | not run |
| `certify_M2.py krawczyk --hier` | needs `certify_M.HIER[7]` | its statement (a) cannot hold (3) |
| `certify_M_recheck.py` (main2) | generic | not run |
| `start_cover_M2.py` | needs `fixed_point_M.ZEROS[7]` | (3) |
| `review_M2_d2mid.py` | asserts M = 5 | to generalize (4) |

The changes still needed, none started:

1. **Γ in multiprecision.** The chart and the finite differences' scale analysis read Dg and D² as float64. Eliminating
   the higher harmonics cancels the harmonic-3 block from 5.7×10¹⁷ to 1.1×10⁷ at M = 7, against 5.6×10¹² at M = 5. So
   float64 inputs (1.1×10⁻¹⁶) leave Γ's harmonic-3 rows with relative errors near 5×10⁻⁶, against 5×10⁻¹¹ at M = 5.
   Any Γ is allowed, so this costs margin, not rigor, but the chart is what makes a large enough box pass. Fix:
   `combine` stores D² as decimal strings, and `chart` and `structure` solve with arb from the centre record's Dg,
   which `m7_zero_mp.py check --out` keeps to 60 digits. A small change.
2. **The widths.** h, w₃, w₅ and w₇ come from the scale analysis of `certify_M2_fd.py structure` (proof/A_M2.md §6 at
   M = 5), which must add the harmonic-7 rows and pairs. They are not known before the finite differences. The cost per
   step does not depend on them: M = 5 took 2118, 863, 101 steps at every width it tried.
3. **The hier control.** Statement (a) of `certify_M.hier_check` asks hier.py's zeros to lie in the box's hull. At
   M = 7 hier's best zero is 9.8×10⁻⁷ from the multiprecision zero in A. The M = 5 box's outer half-width is 10⁻¹⁰,
   and its cap a few 10⁻⁷ (proof/A_M2.md §6), so (a) cannot hold for a box like it. Keep (b) alone, at hier's
   standard error, or compare with `M7_zero_mp.json`, which is numerics too. `HIER[7]` and `ZEROS[7]` must be added
   either way.
4. `review_M2_d2mid.py` asserts M = 5.

### 8.3 The pilot and the cost

The pilot is the hardest piece, the C² box run, stopped after 150 steps: `certify_M2.py box 7` on a Γ = 0 chart at the
zero, h = 10⁻¹⁰ and w = 10⁻¹⁸, 10⁻¹⁹, 10⁻²¹, under `/usr/bin/time -l`, at a load average near 3 (raw
`I360-mac/logs/A_M2_pilot_M7.log` and `.stdout`).

| | M = 5 pilot (`solver/proof/logs/A_M2_pilot_M5_1e-9.log`) | M = 7 pilot |
|---|---|---|
| start data | | N = 171 terms, 145 s |
| step size, steps 25 to 150 | 1.03×10⁻⁴ to 1.22×10⁻⁴ | 1.03×10⁻⁴, then 5.35×10⁻⁵ to 6.11×10⁻⁵ |
| ray t after 150 steps | 0.0227 | 0.0116 |
| clock at steps 25 and 150 | 97 s, 191 s: 0.75 s per step | 177 s, 329 s: 1.22 s per step |
| memory | | 104 MB resident at most |

The steps of a full run, estimated two ways. M = 5's run took 2118, 863, 101 steps against 192, 86, 29 for its numerics
on the same path (proof/A_M.md), and M = 7's numerics take 292, 111, 38 (`check`); scaling each leg gives about 4470
steps. Scaling every leg instead by the pilot's start, 1.96 times more steps per unit t than M = 5, gives about 6040.
The M = 5 run averaged 0.62 s per step over the whole path ((1963 − 48) s for 3082 steps,
`data/A_M2_box_M5_1e-10.json`), 0.83 times its pilot's rate; at M = 7 that is 1.0 s per step, and 1.22 s at the
pilot's own rate.

| piece | count | one process, at load average 3 |
|---|---|---|
| C² box run | 1 | 4500–6000 steps × 1.0–1.22 s, plus 2 × 145 s of start data: 1.3–2.1 h |
| finite differences for Γ and the widths | 32 points | 190–250 s each (`check`): 1.7–2.2 h |
| control boxes (`--mutate=w0`, `chart`, `lin2`; proof/A_M2.md §7) | 3 | 3.9–6.3 h |
| Krawczyk test, controls C0–C8, d2check, the mpmath recheck | | not measured |
| total | | 7–11 h, plus the checks |

Load matters: at the load average of 22 seen at the start of this task, one numerics evaluation at 0.12 took 442 s
(iteration 0), against 176–191 s later at load 3 (iterations 7–10).

### 8.4 Verdict

One C² box run fits this Mac's bound of 3 h of one process only when the machine is quiet: 1.3–2.1 h at load 3, and
about 2.4 times that at load 22. The whole certificate is 7–11 h of single-process work, so it goes to a Linux runner.
There it runs in parallel: the 32 finite-difference points in 4 processes (about 0.5 h), then the run and the three
control boxes at once (about 2 h). Memory is not a constraint (about 0.1 GB per process). Changes 1, 3 and 4 of §8.2
come first, and the widths (change 2) come from the finite differences before the box runs.

### 8.5 Discrepancies

1. proof/A_M2.md's table gives 38 min for the M = 5 boxes at h = 10⁻¹¹ and 10⁻¹⁰; their records
   (`data/A_M2_box_M5_1e-11.json`, `_1e-10.json`) give 1963 s, 33 min.
2. The double-precision c₇ = 1.000022 and A = 2.71922 remain throughout proof/B_tail_M7.md as the zero's value, with
   what is derived from them: the rest of the summary (lines 27–28, the ratio and the limit 0.999985), §2 (line 178),
   §3's table and bullets (lines 226–236), the status table (lines 610–614) and the proposed texts (lines 665–700).
   They also remain in `solver/plot_selection.py` (`TRUNC[7]`) and `solver/inner_pert/ainf_from_states.py`
   (`A7_QUOTED`, `W7_QUOTED`). The new zero lies inside the old ±2×10⁻⁵ in both A and ω. `solver/proof/trunc_seq_M7.py`
   takes c₇ from the hier_nb logs, or from `--c7=`, so d₇, κ₇ and the limit can be redone from `M7_zero_mp.json`.
3. notes/DINF_ANALYTIC.md lines 265–268 still say the M = 5 box runs failed and leave M = 5 uncertified, but
   proof/A_M2.md certifies M = 5 with the C² chart. Its lines 286–287 ("M = 7 and M = 9 need ... weeks of runs and
   engineering") predate this section.

### 8.6 Reproduce

From `solver/proof` (about 70 min for the run at load 3, 4 min for each check; S is a scratch folder):

```
python3 m7_zero_mp.py run --rho=0.12 --modes=H,full,full,full,H,full,H,full,H,full,H,full,H,full --max_iters=14 --out=S/zero.json
python3 m7_zero_mp.py check --zero=data/M7_zero_mp.json --rho=0.2 --xi1=0.3 --mixed --out=S/check.json      # PASS, exit 0
python3 m7_zero_mp.py check --zero=data/M7_zero_mp.json --rho=0.2 --xi1=0.3 --mixed --mutate=shift --tilt=data/M7_zero_mp_check.json   # FAIL, exit 1
python3 m7_zero_mp.py compare --zero=data/M7_zero_mp.json                    # PASS; --mutate=ref: FAIL, exit 1
python3 m7_zero_mp.py structure --rec=data/M7_zero_mp_check.json
python3 certify_M2_lohner.py selftest                                         # SELFTEST2 PASS; --mutate=lin2: FAIL
python3 certify_M2.py chart 7 --centre=data/M7_zero_mp_check.json --out=S/chart.json
python3 certify_M2.py box 7 --chart=S/chart.json --h=1e-10 --w=1e-18,1e-19,1e-21 --pilot=150 --out=S/pilot.json --log=S/pilot.log
```

The run is the one made here in three parts (raw `I360-mac/README.md`): each iteration depends only on the previous
one's 60-digit point, so one command gives the same iterations.

### 8.7 Step 2: what the full C² run at M = 7 needs

Progress (UTC; the second step of #360, on `wip/i360-step2`; raw output in `I360-mac/step2/`):

- 2026-12-18 05:58: started. One process at a time on this Mac, at most 2 cores, under `nice -n 10`.
- 2026-12-18 06:06: the finite-difference points of `certify_M2_fd.py run 7` started in 2 lanes (900 s cap each),
  centre `data/M7_zero_mp_check.json` (p̂ = the multiprecision zero). The pilot point k = 0, s = +2 took 186 s (442
  steps, one more on the real leg than the centre's) with raw jumps up to 0.24 and a relative change of Dg of 5×10⁻⁵ to
  9×10⁻⁵ per row.
- 2026-12-18 06:25: committed the multiprecision Γ (`certify_M2.py chart`, `certify_M2_fd.py structure`, `d2check`),
  the width rule (`certify_M2_fd.py widths`), the hier control (a7), (b7), `review_M2_d2mid.py` for any M, and the
  corrected quotes of the old zero (item 5). At M = 3 and 5 the chart files and the structure log are bit for bit as
  stored. The width predictor reproduces M = 5's test: see below. The points run at 290 s each in 2 lanes, so the 32
  end near 07:25.
- 2026-12-18 06:40: 11 of 32 points done. Other jobs on this Mac (8 processes at nice 0) raised the load average to
  54, and a point now takes 440 s, so the 32 end near 08:00. The kit (`solver/proof/m7_c2_kit.sh`) is written; its
  pilot waits for the points, since it needs the chart and the widths.
- 2026-12-18 07:08: 23 of 32 points done (the load fell to 4, 170 s a point). The outer columns fail the δ rule:
  Richardson error 4.6×10⁻⁵ (k = 0) and 3.6×10⁻⁴ (k = 1) of the column maximum at δ = 10⁻¹⁰ (harmonic 3: 1.0×10⁻¹⁸).
  The cause is the first-order chart: an outer step of 10⁻¹⁰ leaves the inner jumps at up to 0.45 (k = 1, s = ±1) and
  1.8 (s = ±2), past their linear range, and Dg̃ moves quadratically in s by up to 7.5% (Dg̃₀₀). The cubic term that
  the error estimate measures scales as δ², so k = 0, 1 are redone at δ = 10⁻¹² (expected 5×10⁻⁹ and 4×10⁻⁸). Also
  added `certify_M2_fd.py corner`: Y Dg̃'s variation over the box along the outer axes at points of the second-order
  chart, a necessary condition for the test (V_i ≥ 1 fails it) that P_i, from the centre alone, cannot show. On the
  first-order chart's points it is 10³ to 2×10⁸ at h = 10⁻¹⁰.
- 2026-12-18 07:49: redone columns, chart, structure, width rule and corner check done (results below). The kit's
  pilot started: `PILOT=100 JOBS=2 bash solver/proof/m7_c2_kit.sh <raw>/I360-mac/step2/kit_pilot setup runs`, five box
  runs of 100 steps, the centre check and one point in 2 processes, expected to end near 08:12.
- 2026-12-18 08:08: the pilot ended at 08:07 with 0 unexpected verdicts (below). The reruns of the stored M = 1, 3 and
  5 checks against their logs started.
- 2026-12-18 08:10: done; raw output pushed (`I360-mac/step2/`, c31ea4c63). Step 2 stops here: the full run is the
  kit on a Linux runner, `bash solver/proof/m7_c2_kit.sh <raw>/I360-<machine>` from this branch (all three stages).

Written down before the runs:

- **δ of the finite differences.** 10⁻¹⁰ in the outer directions, as at M = 5 (the pilot point above). In an inner
  direction k the step is the decade nearest to 10⁻⁶ / max_i |Dg̃_ik|, so that it moves the raw jumps by about 10⁻⁶, as
  δ₃ = 10⁻¹⁹ did at M = 5 (2×10⁻⁶): 10⁻²⁵, 10⁻²⁷ and 10⁻²⁸ for harmonics 3, 5 and 7 (column maxima 1.8×10¹⁹,
  6.9×10²⁰ and 1.1×10²² in the check record's Dg). Pass criterion: the Richardson error estimate is below 10⁻⁶ of the
  column's largest |D²g̃| in every column. A column that fails it is redone at another δ, with the reason stated.
- **The hier control at M ≥ 7.** hier.py gives the M = 7 zero in (A, ω/ω∞) only, with a standard error (an affine fit
  of fixed-(A, ω) solves, #1002, #1004), and its higher harmonics only at a fixed (A, ω) 1.8×10⁻⁵ away. Statement (a)
  of M = 3 and 5 (hier's zeros inside the hull of p(X)) cannot hold for a box of half-width near 10⁻¹⁰ with hier's zero
  9.8×10⁻⁷ away. At M ≥ 7 the control is:
  - (a7) the multiprecision zero of the ρ = ξ₁ = 0.12 system (`data/M7_zero_mp.json`) lies in the certified zero
    enclosure p(K(X)) in every coordinate. It shares the equations, the jump functionals and the path's first leg with
    the certificate, not its start values (placeholder series against the start-value lemma) or its integrator (plain
    Taylor against Lohner). Control `--mutate=mpzero`: that zero moved in A by 10 half-widths of the enclosure, must
    fail.
  - (b7) in (A, ω/ω∞) the certified enclosure lies within 3 standard errors of each hier.py zero in `HIER[7]` (#1002 at
    ξ₁ 0.15, 1.64×10⁻⁶; #1004 at ξ₁ 0.145, 6.34×10⁻⁶), as the Euclidean norm of the largest difference over the
    enclosure, the bar of `m7_zero_mp.py compare`. Control `--mutate=hier`: hier's zeros moved by 100 standard errors in
    A, must fail.
  - The control passes when (a7) and (b7) both hold.
- **Γ in multiprecision.** At M = 7, cond(Dg) is 6.2×10²² and eliminating the higher harmonics cancels the
  harmonic-3 block from 5.7×10¹⁷ to 1.1×10⁷, so a float64 Γ is off by about 5×10⁻⁶ relative. Γ is a chart: any Γ gives
  a valid certificate, and a worse Γ only leaves a larger second-order term, so this costs box width, not rigor. At
  M ≥ 7 `certify_M2.py chart` (and `certify_M2_fd.py structure`, `d2check`) solve in arb at 320 bits from the centre
  record's 60-digit Dg and the finite differences' 45-digit D² (`D2_str`), and keep Γ to 40 digits. M ≤ 5 keeps the
  float path; `--mp=1` takes the new one there (measured below).
- **The widths.** P_i = Σ_jk |Y D²g̃|_{i,jk} w_j w_k / w_i is the second-order part of |K_i| / w_i if every enclosure
  were exact (`certify_M2_fd.py widths`). On M = 5's certified box (h = 10⁻¹⁰; 10⁻¹⁸, 10⁻¹⁹) it gives 0.111, 0.111,
  0.088, 0.088 on B3, C3, B5, C5 against margins 0.889, 0.889, 0.912, 0.911: the C² test's margin there is 1 − P_i to
  three digits. Rule for M = 7: h = 10⁻¹⁰ as at M = 5; the inner widths of largest volume on a grid of decades, each
  below h, with max_i P_i ≤ 0.12 (`widths 7 --h=1e-10`; at M = 5 the same command returns the certified box, and with
  Y D²g̃ scaled by 10, `--mutate=x10`, it returns (10⁻¹⁹, 10⁻²⁰) instead). The fallback box divides every width by 10
  (P_i / 10). P_i does not see |Y g̃(0)| or the Lohner radii; the pilot measures those.

Results (logs in raw `I360-mac/step2/logs/`, data in `solver/proof/data/`):

- **The finite differences** (`data/A_M2_fd_M7.json`; `fd_criterion_M7.log`). The inner columns pass the δ rule at
  their first δ: Richardson error 1.0×10⁻¹⁸ (harmonic 3), 1.5×10⁻¹⁹ (5) and 4.0×10⁻¹⁹ (7) of the column maximum. The
  outer columns failed at 10⁻¹⁰ (4.6×10⁻⁵, 3.6×10⁻⁴; `fd_criterion_M7_d10.log`) and pass at 10⁻¹² (4.6×10⁻⁹,
  3.6×10⁻⁸), as the δ² scaling predicted. The reason is in the progress entry of 07:08. The two estimates of the mixed
  derivative D²g̃[·, 0, 1] (from the k = 0 and the k = 1 points) differ by 4×10⁻⁸ to 10⁻⁶ relative at 10⁻¹⁰ and by
  4×10⁻¹⁶ to 10⁻¹⁴ at 10⁻¹², so the Richardson value's error falls as δ⁴.
- **Γ** (`data/A_M2_chart_M7.json`; `gamma_mp_vs_float.log`). The δ = 10⁻¹⁰ data gave a Γ wrong by orders of
  magnitude (harmonic-3 row −35, 5558, −15167, against 0.0857, −0.237, 0.649 from δ = 10⁻¹²): Γ = −Dg̃_HH⁻¹ D²g̃_H,oo
  multiplies the error of D² by the inverse of the ill-conditioned inner block. In float64 `certify_M2.py chart 7
  --mp=0` refuses the solve (`la.solve`: 1-norm condition 2.6×10¹⁵, good to about 0.29 relative). At M = 5 the arb Γ
  differs from the stored float64 one by 5×10⁻¹¹ to 4×10⁻⁸ relative, and the (z, oo) block of Y D²g̃ after the chart
  falls from 1.4×10⁻¹⁰ to 5.9×10⁻¹⁴ (B3 rows); the certificate of record keeps its float64 chart.
- **What is left after the chart.** In the second-order chart the (z, oo) block of Y D²g̃ on the B rows is, by the
  certificate's enclosures and the corner points (`review_360/corner_d2.py`, 3.5×10⁻¹⁰ relative), 5.6×10⁻⁵, 4.4×10⁻⁶
  and 3.4×10⁻⁷ in the pair (0, 1) and −1.5×10⁻⁴, −1.2×10⁻⁵ and −9.2×10⁻⁷ in the pair (1, 1) (harmonics 3, 5, 7). It
  is the finite differences' error carried into Γ. The width rule counts the (0, 1) part; it does not count the
  (1, 1) part, where the finite differences show about 0, so P_i (0.069 on B5) is below the margin used (0.091).
- **The box.** At h = 10⁻¹⁰, as the rule written above asked, no inner widths on the grid give max_i P_i ≤ 0.12, nor at
  10⁻¹² (`widths_M7.log`). This departs from that rule: the box is the largest h on the grid that admits one, the
  command's default, h = 10⁻¹⁴ with w = 10⁻²⁹, 10⁻³¹, 10⁻³² (max P_i 0.069, on B5). Two terms set it: the inner-inner
  curvature (1/|Y D²g̃|_(z, z3z3) = 1.5×10⁻²⁶, and 1.1×10⁻²⁹, 4.1×10⁻³² for harmonics 5, 7) and the (z7, oo) residual,
  3.3×10⁻⁷ h²/w₇. The width rule's grid now reaches h = 10⁻¹⁸ and w = 10⁻⁴⁰ (M = 5's choice is unchanged).
- **The corner check** (`corner_M5.log`, `corner_M7.log`). Planted truth first: on M = 5's certified box the variation
  of Y Dg̃ along the outer axes is at most 2.5×10⁻⁴ (pass), and with the inner rows' widths divided by 10⁴
  (`--mutate=narrow`) 2.5 (fail, exit 1). At M = 7 on the box above it is at most 0.019 (B5, x = ±10⁻¹⁴ e₁), and
  |Y g̃(x) − x| / w_i at most 5.9×10⁻³: pass. `--mutate=narrow` fails (190), and so does the first-order chart's
  Jacobian at the same points (`--mutate=nochart`, 213; at M = 5 it passes at 0.018, since Γ hardly matters there). On
  the first-order chart at h = 10⁻¹⁰ the variation was 10³ to 2×10⁸.
- **The hier control on this box.** The chart's centre p̂ is the multiprecision zero, so (a7) holds whenever the test
  passes with |Y g̃(0)| below the box's second-order radius: it adds little to the test. Its independent part is (b7),
  hier.py's zeros, whose standard errors (1.6×10⁻⁶, 6.3×10⁻⁶) are 10⁸ times the box. This was not seen when (a7) was
  written down.
- **The kit's pilot** (`solver/proof/m7_c2_kit.sh`; raw `I360-mac/step2/kit_pilot/`, `summary.txt`, `time.log`).
  `PILOT=100 JOBS=2`: the five box runs stopped after 100 steps, the centre check, one finite-difference point. Wall
  1117 s, 2091 s of CPU, at most 108 MB resident per process; 0 unexpected verdicts. The centre check passes and its
  record's C, p_out and Dg are bit for bit the stored ones; the point k = 7, s = +2 is bit for bit the stored one. Each
  box run: start data 169–201 s, then 100 steps in about 136 s (1.36 s per step, ray t = 0.0076), radii after 100
  steps: state over the box 4.9×10⁻¹⁶, V0 2.0×10⁻²¹, W 3.0×10⁻¹³, V(X) 5.4×10⁻¹⁵ (the fallback box's are 10 times
  smaller, V0's the same).
- **The full run, estimated.** One box: 4500–6000 steps (§8.3) at 1.36 s per step plus 200 s of start data, 1.8–2.3 h
  of one core of this Mac. The kit runs the five boxes at once and the 37 short jobs (32 points, 4 corner points, the
  centre check, 200–240 s each) beside them: 6 cores leave one slot for those (about 2.1 h, inside the boxes' time), 8
  cores leave three. So about 2–2.5 h of wall time on 6–8 cores, plus the checks, which have no M = 7 box to be timed
  on; a slower core than this Mac's stretches it in proportion. Memory: about 0.1 GB per process. Not known before the
  run: |Y g̃(0)| and the Lohner radii at the path's end against inner widths down to 10⁻³², which only the box run
  measures; the fallback box and the `--search` of the checks cover a main box that fails.
- **The certificates of record are unchanged** (raw `I360-mac/step2/bitcheck/`). On the branch, `certify_M2.py
  krawczyk` at M = 5 (`--shrink --hier`), M = 3 (`--reference=AM3`) and M = 1 (`--reference=thmA1`), `d2check` at M = 5
  and its `--mutate=fd`, and `controls` at M = 5 print bit for bit their stored logs; `--hier --mutate=hier` at M = 5
  differs only by the stored log's appended exit line. `chart 3` and `chart 5` write bit for bit the stored charts, and
  `certify_M2_fd.py structure 5` prints the stored log. The C² self-test, its lin2 control and `certify_M_sys.py
  selftest` print bit for bit what the branch's base fd40d983 prints.
- **Discrepancies.** (1) `logs/A_M2_selftest.log` (2026-12-02) is older than main's self-test: main prints an M = 7
  line and the rejected-step checks besides, and its H-series line reads 5.2×10⁻⁴⁹ against the stored 3.5×10⁻⁴⁹.
  (2) `review_M2_d2mid.py` on this Mac (the original and the generalized script alike) gives a worst midpoint ratio of
  0.013398 on M = 5's h = 10⁻¹⁰ box, against 0.015691 in `logs/A_M2_d2mid_M5_1e-10.log`, which proof/A_M2.md quotes;
  its float64 product Y·D² rounds with the BLAS, and review scripts are outside the bit-identity claim. Resolved in
  #1304: the product is now exact and rounded once, 0.0161796516007906 on every BLAS, equal to d2check's.
  (3) proof/A_M2.md gave 38 min for the M = 5 box runs, whose records say 1963 s (corrected, with the first runs' time
  kept).
- **The full run fails** (dh610, raw `I360-dh610/`, 107f211f5; F717). The kit ran from 08:19 to 12:13 UTC on 6 cores:
  13,268 s per box run, with 3539, 1184 and 126 steps on the ray, the arc and the real leg. The C² test fails on the
  main box (K(X) ⊄ int X; relative margins down to −527), on the fallback box (down to −1803), and in `--search`, which
  finds no passing sub-box. The other unexpected verdicts are the checks that need the main test to pass.
- **Why it fails.** `certify_M2.assemble` on the two stored boxes splits each inner row of |K_i| / w_i into its terms:
  - |Y g̃(0)| / w_i is 18 to 150 on the main box and 10 times that on the fallback box. So |Y g̃(0)| does not depend
    on the box: 1.8×10⁻²⁸, 1.5×10⁻²⁹ and 1.2×10⁻³⁰ on harmonics 3, 5 and 7.
  - Its midpoint is at most 2.9×10⁻⁴⁹, so the centre is accurate and the radius is all of it. The centre set ends
    with max|q| = 4.3×10⁻⁹, from a start whose value tail is 6.9×10⁻¹²⁰.
  - The first-order term, 36 to 300, is the same on both boxes, so it is V0's radius (7.5×10¹¹ at the end).
  - The second-order term is 9.8 to 78 on the main box and a tenth of that on the fallback box. P_i predicted 0.069 for
    the main box with exact enclosures. W's radius at the end is nearly the same on the two boxes (4.1×10³⁴ and
    3.7×10³⁴), as V0's is. At the end of the ray leg it was still in the boxes' ratio (0.41 and 0.042), so on the
    later legs W's width follows V0's.
- **The order test**, registered on #360 before its runs (raw `I360-dh610/order_pilot/`, 891c24e43): two pilots of the
  main box, 400 steps each, at Taylor orders 20/12 and 28/16 (`CERTIFY_M_NTAY`, `CERTIFY_M_NJAC`). Both arms take the
  same steps to ray t = 0.032888. At order 28/16 the centre's max|q| is 4.3×10⁻⁴⁷ against 8.7×10⁻³³, and V0's radius
  1.0×10⁻²⁶ against 3.9×10⁻²⁰. W's radius is the same in both arms there, 5.1×10⁻¹², and a step takes 3.68 s against
  2.64 s. By the bar (the 28/16 arm at most 10⁻² of the 20/12 arm), the step remainders set the width: REMAINDER.
- **The kit at 28/16 passes** (dh610, raw `I360-dh610/ord28/`, 2130d173a). Its five box runs took about 21,950 s each
  on 6 cores, with the same 3539, 1184 and 126 steps as at order 20. Every verdict of `summary.txt` is the expected one:
  - The C² test passes on the main box, with relative margins down to +0.909, and on the fallback box, down to +0.991.
  - Hier control: (a7) the multiprecision zero lies in the certified enclosure, and (b7) the enclosure is within 0.60
    and 0.81 standard errors of the two hier.py zeros.
  - C0–C8, D2 with its four controls, the mpmath recheck, the corner check and their mutations fail or pass as
    expected.
  - The zero, endpoints rounded outward: A ∈ [2.71923774123696, 2.71923774123697], ω/ω∞ ∈ [1.00002556319903,
    1.00002556319904].
- **The independent review** (#360; `solver/proof/review_360/`, raw `I360-mac/review_360/`, 50201bde3) found no rigor
  defect in the trusted path: the box run, the assembly, the Krawczyk test and the Lohner step are generic in M and
  unchanged since the M = 5 review, and a pass at M = 7 adds only the M = 7 start tables, which agree with §6's path
  conditions. The Taylor orders reach only the box run, whose remainders hold at any order. Its other findings:
  - D2 and d2mid cannot resolve the pairs with an outer index, which carry about 28% of the margin used on B5.
    `review_360/corner_d2.py` compares those columns of Y l W(X) with the corner points: all 128 entries inside on
    both boxes, and its w0, chart and lin2 controls fail. The kit runs it.
  - A second implementation of the C² start data (`fixed_point_M_b_check.py cert2`) agrees on the ord28 main box, and
    its control `--mutate=w0` fails.
  - The order 20/12 and 28/16 boxes overlap in every entry of Y g̃(0), Y Dg̃(0) and Y D²g̃ (`review_360/cross_order.py`,
    largest separation 2.3×10⁻¹⁰); the lin2 box is separated.
  - On arm64 macOS the kit's checks stage, the export, the centre check and a 400-step pilot of the main box at 28/16
    reproduce dh610's outputs bit for bit.
  - `certify_M.fpm_zeros()` is never called, and the §6 scripts read `FPM.ZEROS[M]`, which has no M = 7 entry.
- **Status.** The M = 7 point certificate is *certified*, assuming Braaksma's theorem (through lemma FP(7)): g has
  exactly one zero in p(X), and Dg is non-singular there. The chart, the width rule, the corner check and the hier
  control are not part of the proof. The full box runs ran on x86-64 Linux only. That path cannot give Theorem A(7):
  at M = 7 the 6b₁ covering reaches only |ξ| ≤ 0.15076, inside its arc at 0.2. On the path ρ_arc = ξ₁ = 0.15, with
  the kit's fallback box as X_c, every hypothesis (H0)–(H3) has run, so Theorem A(7) is *certified*, assuming
  Braaksma's theorem, and an independent review finds no error ([A_lemmas_M.md](../proof/A_lemmas_M.md) §6.2,
  [A7_review.md](../proof/A7_review.md), #360).

### 8.8 A certificate at M = 9: what it would take

Pilots only, nothing certified (raw `I360-macm3-m9cert/`; `solver/proof/m9_pilot.py`). All numbers are numerical
evidence.

- **Zero.** Full Newton steps at 320 bits end at 1.2×10⁻⁵⁷ (outer) on the path 0.049, 5π/16, arc 0.11. The arc of
  radius 0.15 gives the same zero (full step 6.2×10⁻⁵⁴), so the certificate's path can be used. §2.7 says the path
  does not reach 0.15. Its run that collapsed at 0.12 started at the M = 7 zero's (A, ω), not at this zero.
- **Start data.** Step (i) holds at r₀ = 0.049 with N = 211, at 384 bits. It fails at the 320 bits that
  `fixed_point_M.run_M` sets, so a certificate needs that line changed.
- **Orders.** After 400 steps the centre's max|q| is 2×10⁻³⁴ at orders 20/12, 2×10⁻⁴⁹ at 28/16 and 2×10⁻⁵⁶ at 32/18.
  At jet orders 20 and 22, V₀'s radius sits on a floor set by the start data's Cauchy bound (sup|η| / c, c = 10⁻³).
- **Outer width.** The first-order term of the interval test is in the outer columns, so it scales with h / w. With
  h = 10⁻¹⁸ it is estimated at about 3×10³ at the end of the path, and with h = 10⁻²⁴ at about 3×10⁻³.
- **Cost, extrapolated from M = 7.** One box run on dh610 at orders 32/20 takes about 29 h (24 h at 32/18; the s/step
  of 32/20 is interpolated). With all five runs in parallel the kit takes about 32 h, and with the main box first 60 h.
- **Not known.** The inner widths (guessed; the width rule needs the 40 finite-difference points), the second-order
  term, the arc leg at M = 9 in the box run, and the growth of V₀ past ray t = 0.19. The covering of Theorem A(9) was
  not studied.
- **Singularity margin.** At arg 0 the root test puts y₊'s nearest singularity 12 (in u) from the arc |u| = 44.4. The
  ratio method puts it at |u| ≈ 40.5, about 4 inside the arc. The margin of the 0.15 arc is therefore not established.

## 9. Xie–Tanveer against gap (b) (#365)

Written 2026-12-18 for issue #365, a draft for review. Status words as in AGENTS.md, and nothing in this section is
*proved*. The reading is LIT_REVIEW.md §6.2: Xie–Tanveer, ARMA 166 (2003) 219–286, and Tanveer–Xie, CPAM 56 (2003)
353–402, read in full from the authors' copies. Equation and theorem numbers are those of the manuscripts.

### 9.1 What their method says about infinitely many coupled harmonics

Nothing directly. Their reduced problem is one scalar ODE, and nothing in it resembles a coupling between harmonics.

- **One unknown, one parameter.** The unknown is one function F(ξ) of one complex variable. The selection reduces to
  one scalar inner ODE with one parameter a (ARMA Eq. (4.12)), or none (CPAM Eq. (4.29)). There is one real Stokes
  constant S(a), one real condition and one real unknown.
- **The one infinite-dimensional term is small.** It is the nonlocal Cauchy integral over the real axis. It is O(ε²)
  in their weighted norm (ARMA Lemmas 2.33–2.36), and it reaches the inner problem only through ε^{2/3}E₃, which
  vanishes in the limit (ARMA Eq. (4.7), Theorem 4.18). It perturbs the leading problem and carries no exponentially
  small terms of its own. Here the θ-coupling of the inner problem is of order one: the exponents 1 + iμω, the
  transport ωξ∂_θ and the products.
- **Their sectors turn freely.** Nothing in their estimates depends on a quantity like the label. Here a sector of
  half-angle β in ξ moves the label θ₀ = θ − 2ω ln ξ by −2iωβ (LIT_REVIEW.md §6.1). F's singularities reach the label
  at β = ±0.187, and (★)'s bar allows β ≤ 0.096 (§3, route 1).

**Their construction meets the weights where `inner_np.py` does.** Both places where ARMA fixes a solution lie past
the anti-Stokes direction.
- The inner solution ψ₀ is unique on −π/8 < arg η < 5π/8 because that sector contains arg η > π/2, where the
  recessive solution η^{1/6}e^{−η} grows (Lemma 4.8).
- The full inner problem takes its boundary data at η₁ with arg η₁ = 5π/8 (Eq. (4.24), Theorem 4.16).

This is not special to their problem. On a sector about the Stokes line that stops short of the anti-Stokes line, the
recessive exponential is invisible in the asymptotics. A solution is then fixed either by its asymptotics on a sector
that reaches the anti-Stokes line, or by data at finite points, which moves the question to how those data are known.
For Xie–Tanveer the data come from the outer solution on R⁻, whose image is 0 < arg η < 5π/8 (Theorem 4.1). In the
inner problem here the anti-Stokes line is β = π/4, and the arc from the Stokes line to it moves the label by
πω/2 ≈ 6.0: the weight e^{π|μ|ω/2} of gap (b). So their method does not avoid the weights. It never meets them only
because a scalar problem has no label to move.

### 9.2 What may carry over

1. **The multiplier read on the Stokes line** (ARMA Theorems 4.2 and 4.9). S(a) is the coefficient of the recessive
   solution of the real linear equation that Im ψ₀ satisfies on the real axis, read from the actual solution with
   Olver's Theorem 6.2.1. This is route 1's reality form (§3) in a proved scalar case: for real F the jump is
   2i Im y⁺ on the Stokes line. It would need two things here, and neither paper has them.
   - A lateral solution y⁺ fixed without the arc to β = π/4 (§9.1). The Borel-plane form of route 1, a lateral Laplace
     integral along arg p = 0⁺ (LIT_REVIEW.md §6.1), is the candidate. Xie–Tanveer's actual-solution form is not.
   - An Olver-type theorem with error bounds for the real linear system of Im y⁺ on the Stokes line, uniform in μ,
     with a fast eigenvalue repeated on every harmonic.

   Status: open.
2. **Paths instead of exponential weights** (ARMA Lemmas 2.37–2.38, Properties 1–5). Their inverse of ε²∂² + L is
   bounded uniformly in ε in algebraically weighted norms, because every integral runs along a path on which Re P is
   monotone. At leading order the fast phase here is the same on every harmonic (B2), so one family of paths could
   serve all of them. The paths do not control the label's motion along them. Status: unclear whether this would
   simplify B8's weights; not tried.
3. **No Borel summation at fixed M.** Theorem B(1) rests on Braaksma's theorem through Theorem A(M = 1) and lemma S
   (B_chain.md §15). ARMA's inner analysis uses no Borel summation: the solution comes from a contraction on a sector,
   and S from Olver's theorem. Status: unclear whether Theorem B(M) could drop the assumption this way. The multiplier
   of Theorem A(M) and an actual-solution definition would have to be shown to be the same number, and this note did
   not check what lemma S needs.
4. **The a priori class** (CPAM Theorem 1.3). Every classical solution near a Saffman–Taylor finger lies in the
   analytic class where uniqueness holds. That is the question of P7 (notes/P7_scope.md). Status: a template, not
   checked against P7.

### 9.3 Draft reduction of Theorem B in the strip-analytic setting

**Target** (*conjecture*). There are σ ∈ (0, σ_F) and n₀ such that for n ≥ n₀ the following holds for the untruncated
large-D self-similar equations, with the θ-dependence in X_σ. A solution that is regular at the centre, analytic at
the light cone and near the formal 1/n solution (its profile in X_σ′, its remainder in B8's norm) exists exactly when
S(F, ω) + R_n(F, ω) = 0. Here S is the multiplier sequence and R_n is the correction of C_selection.md §6, of relative
size O(μ²ω²/n) at harmonic μ. A zero of S whose derivative, modulo the phase, is an isomorphism between X_σ × ℝ and the
multiplier space W_σ (§1.1) continues to a unique branch with (F_n, ω_n) − (F*, ω*) = O(1/n).

An independent review ([P6_REVIEW_93.md](P6_REVIEW_93.md), 2026-12-22) corrected the statements below. "Finding" and
"question" refer to it.

The lemmas it would need, in the order of Theorem B(M)'s chain (C_selection.md, Summary table):

1. **The formal outer solution in a θ-strip** (B1, B3's formal half). The first K orders of the 1/n expansion in
   X_{σ′} for every σ′ < σ, with constants that grow like (σ − σ′)^{−2K}.
   - Published: none read. Xie–Tanveer never use an outer expansion; their contraction runs on the exact equation.
   - Here: Proposition 1, and Lemma B3.7 (Gevrey-1 on every disc) for every M, with constants certified for
     M = 1. B3_borel.md §3 doubts that the outer Borel sector (H-σ) stays open uniformly in M, but
     Theorem B(M) uses only fixed orders.
   - Status: the formal series exists for any F (Proposition 1). Order k carries 2k θ-derivatives, *checked
     symbolically* to k = 4 (`review_365/outer_derivatives.py`, question 1). So the bounds hold for every σ′ < σ and
     fail at σ′ = σ. B3.7's proof uses ‖∂_θ f‖ ≤ M‖f‖ and does not carry over.
2. **The slow–fast structure** (B2).
   - Published: Xie–Tanveer's single phase P and its Properties 1–5 (ARMA Appendix A).
   - Here: Lemma B2, *checked symbolically* (`fast_eigenvalues.py`).
   - Status: B2's computation does not use the truncation, *checked symbolically* (`review_365/b2_untruncated.py`,
     question 2). On X_σ the fast eigenvalues fill the image of the strip under c, not an interval. B2 does not cover
     the transport ωx∂_θ, which is unbounded on X_σ.
3. **The untruncated inner problem and its multipliers** (B4). For (F, ω) ∈ X_σ × ℝ near the zero, a lateral
   solution y⁺ with values in a θ-strip, and S = (S_μ), normalised, as an analytic map into W_σ (§1.1).
   - Published: Xie–Tanveer Theorems 4.2 and 4.9, for one scalar ODE. Costin (Duke Math. J. 93 (1998)) and
     Braaksma's theorem for finite systems, and Costin's stated hypotheses already fail here at fixed M
     (C_selection.md §4.1). Costin–Tanveer's Navier–Stokes paper has strip spaces but no Stokes phenomenon
     (LIT_REVIEW.md §6.1).
   - Here: at fixed M, *cited* (Braaksma). Untruncated, nothing.
   - Status: **open**. This is the X_σ-valued form of a rank-1 Stokes analysis: Costin's Borel-plane form, or Xie–
     Tanveer's actual-solution form with an Olver-type theorem uniform in μ. By §9.1 the second meets the arc to
     β = π/4.
4. **The global continuation** (B8). The centre-regular solution continued through the complex domain Σ_n, with
   values in a θ-strip and bounds uniform in the harmonics.
   - Published: ARMA §3 (Theorem 3.18) and CPAM §§2–3, scalar.
   - Here: B8 *proved* for each fixed M without a numerical n₀(M), and *certified* for M = 1 (B8_constants.md).
   - Status: **open**. Σ_n reaches arg x = α = π/4 + κ/2, past the anti-Stokes direction. Measured
     from the centre, the label moves by ω(π − 2 arg x): πω/2 at the anti-Stokes direction, πω on the Stokes line
     (`review_365/arc_weight.py`). At fixed M, B8 bounds the transport by ‖Ω‖ = M|ω|. Untruncated it needs the exact
     shift flow of Proposition 3, which costs strip width.
5. **The inner–outer matching** (B5).
   - Published: ARMA Theorems 4.16 and 4.18, scalar, with data at η₀ and at η₁ past the anti-Stokes direction.
   - Here: B5.0 is *proved* for the exact equations (C_selection.md §9, an algebraic identity in the fields). B5(1)
     is *proved* for each fixed M given (H8), and B5(2) given B5(1). Both are *certified* for M = 1. Their n₀ depends
     on M. They use Lemma L (the labels of the fast-type solutions) and Lemma D′ (B_chain.md §2).
   - Status: open uniformly in M. Lemma L's generator is unbounded on X_σ (finding 4).
6. **The light cone** (B6, or Lemma LC and Lemma J). For every odd μ, the Frobenius branch at x = 1 with exponent Λ_μ,
   with bounds uniform in μ.
   - Published: none read. Xie–Tanveer carry their condition along the imaginary axis by a scalar non-oscillation
     argument (ARMA Lemma 4.21).
   - Here: B6 *proved* for each fixed M up to a routine block-diagonalization (C_selection.md §12). Lemma LC and Lemma
     J *certified* for M = 1 (B_chain.md §§13–14). Untruncated, the leading exponents are Λ_μ = n/2 − 1 − iμω +
     ⟨F²⟩ + O(1/n), *proved* (C_selection.md §12), so they differ by at least 2ω = 7.64 in imaginary part. Whether the
     O(1/n) is uniform in μ is open. For the truncated models the difference is at least 6.89 (*numerical evidence*).
   - Status: open untruncated.
7. **The implicit function theorem** (B7). The derivative of S at the zero, modulo the phase, an isomorphism from
   X_σ × ℝ to W_σ, with the 1/n correction small as a map from X_σ × ℝ to W_{σ′} for every σ′ < σ. It is not small into
   W_σ, since its relative size at harmonic μ is O(μ²ω²/n).
   - Published: ARMA Theorem 4.22, in one real parameter.
   - Here: B7 *proved* for each fixed M given B3–B6, and *certified* for M = 1 with Lemma P. Lemma R (§1.1): the
     Schur-corrected residual has exactly the zeros of s_M. The tuning Jacobian (H_T^M) is assumed for each M. Lemma P
     links Theorem A's Jacobian to the multiplier's, and untruncated it is a backward adjoint in an infinite system.
   - Status: **open**, in two parts. The isomorphism needs item 8's input, Lemma T with (★) (§1.2). The fixed-point
     argument must tolerate the loss from σ to σ′, and none is written.
8. **The input: a simple zero of the untruncated S** (Theorem A(∞)). This is layer A, not part of Theorem B, but
   Theorem B's conclusion needs it.
   - Published: both papers take theirs from Combescot et al.'s numerics.
   - Here: Theorem A(M) *certified* for M = 1, 3, 5 and 7, assuming Braaksma's theorem. A(∞) through Lemma T (§1) or
     P5's amplitude-series route (§3, route 4).
   - Status: *conjecture*, with *numerical evidence*.
9. **The a priori class**, for layer C. Every DSS solution near the formal one lies in Theorem B's class.
   - Published: CPAM Theorem 1.3, scalar.
   - Here: notes/P7_scope.md.
   - Status: open. Not part of Theorem B itself.

**The named open problems** are four, with the M-uniform forms of items 1, 5 and 6:
1. the untruncated inner multipliers (item 3);
2. the global continuation with values in a strip (item 4);
3. the isomorphism of item 7, which needs (★) through item 8's input;
4. an implicit function theorem that tolerates the loss of two θ-derivatives per order of 1/n (items 1 and 7).

Problems 1 and 2 share one obstacle: a solution is fixed only past the anti-Stokes direction, and getting there moves
the label by at least πω/2 (§9.1). No published argument read so far covers any of the four. Xie–Tanveer's scalar
arguments are templates for the fixed-M forms of items 2–7 and 9, and none of them addresses uniformity in M.

### 9.4 Discrepancies

LIT_REVIEW.md §6.2 lists five, in PROOF.md and C_selection.md, with corrections proposed to the coordinator. None
changes §§1–8 of this note.

### 9.5 Progress

- 2026-12-18 10:29: started; read PROOF.md §5, this note, LIT_REVIEW.md §6.1 and C_selection.md §§2 and 7.
- 2026-12-18 10:31: found the authors' copies of both papers on Tanveer's Ohio State page and downloaded them.
- 2026-12-18 10:36: read ARMA §§1–4 and CPAM §§1 and 4; records checked on Crossref and zbMATH.
- 2026-12-18 10:42: raw read log pushed (`I365-mac`, caff84f8b); LIT_REVIEW.md read log and §6.2 committed.
- 2026-12-18 10:44: this section drafted.
- 2026-12-18 10:49: checks run (`check_numbers.py --selftest`: 3190 of 3190 pass; `wrap_prose.py`: no new long lines);
  handed back.

A log cited here as `logs/<name>.log` that is not in `solver/proof/logs/` is in the raw-data repository
(choptuik-large-d-raw) as `I1318-moved/solver/proof/logs/<name>.log`.
