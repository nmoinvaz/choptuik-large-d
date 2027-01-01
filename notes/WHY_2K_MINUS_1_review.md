# WHY_2K_MINUS_1_review: independent review of Propositions 1 to 3 (#1335)

Review of `notes/WHY_2K_MINUS_1.md` at `wip/i1326-count` tip 2b2370825, sections 3 and 6 and the table of section 1. I
derived the equations first and read the note's proofs afterwards. Status words as in [AGENTS.md](../AGENTS.md).

## Verdicts

| item | verdict | what to add |
|---|---|---|
| Proposition 1 (U_N = (ν/r)f_N + O(ν²)) | **correct**, needs a sentence | D1.1, D1.2 |
| Proposition 2 (dν/dr = r_j at ν = 0) | **correct**, needs a sentence; the table row over-reaches | D2.1 to D2.3 |
| Proposition 3 (λ = 0 simple iff the bordered matrix is regular; no real mode passes 0) | **correct**, needs a sentence | D3.1 to D3.3 |
| The paper sentence | may stand as an explanation of the **weak count at D = ∞**, with the status below; not as the reason for 2k − 1 at finite D | D4 |

## D0. My own derivation of the no-echo system

With s = r²/(2n), ∂_ℓ = c⁻¹∂_t, φ_s = ∂_ℓ²φ, c_s = (∂_ℓφ)²c, and the self-similar forms φ = −r ln(−t) + f(z), c = c(z),
z = s/t², the scaling relations t∂_t + 2s∂_s = −r (for φ) and = 0 (for c) give, with g = (r + 2zf′)/c,

```math
c' = c g^2, \qquad c g = r + 2 z f', \qquad c f' = g + 2 z g' .
```

A weak field u = (−t)^(−ν)U(z) with w = (νU + 2zU′)/c obeys cU′ = (1 + ν)w + 2zw′. On a slice s = const let x = ℓ/√(2s)
(ℓ = ∫c dt), k = φ_x and A = tc/√(2s) = −c/√(2z). The same scaling relations give exactly the note's equations

```math
k' = -r - A k, \qquad A' = 1 - k^2, \qquad G'' + A G' + \nu G = 0 .
```

(A′ = 1 + t∂_t ln c = 1 − 2sκ²; x ≈ t/√(2s) → −∞ at the center, z → 0, and A ≈ x there, so E = exp∫A dx ≈ e^{x²/2}
dies on both imaginary directions and the note's contour C is the right one.)

## D1. Proposition 1 (*correct*)

1. The argument is sound: φ obeys the weak equation on its own c, ∂_ν of (−t)^(−ν)U at ν = 0 is −ln(−t) + ∂_νU, and a
   power series in z with given center value is unique, so ∂_νU = f/r as series.
2. Coefficientwise check on my own series (`solver/newmath/why_review_css.py`, Proposition 1 part): at r = 1.7, ν =
   10⁻²⁰, max over N = 1..40 of |U_N r/(ν f_N) − 1| = 3.52e-18 (it is O(ν)). It shares no code with `why_count.py`.

To add:

- **D1.1** The identity needs f(0) = 0 (the center value of φ is the one of −ln(−t) + ∂_νU(0) = 0). Say so.
- **D1.2** The step from the coefficient identity to ∂_νM(0; r) = S(r)/r exchanges ν-differentiation with the limit N →
  ∞. Say that the coefficients of U_N(ν) are polynomials in ν and that the asymptotic form holds uniformly on a complex
  neighborhood of ν = 0 (then Cauchy's estimate gives the derivative), with the same prefactor at ν = 0 as for f. The
  note has "the misses exist as limits" among its gaps (section 8, item 6); this is the place that needs it.

Also: "a second weak mode is marginal at ν = 0 exactly at the solutions" is the statement that ν = 0 is a double zero of
M at r_j. The second zero *is* the field itself (φ/r at ν = 0). That is why the passing mode does not add a separate
object: at a solution the field's own mode sits at ν = 0.

## D2. Proposition 2 (*correct*, needs a sentence)

I checked every algebraic step:

| step | result |
|---|---|
| k′ = −r − Ak, A′ = 1 − k², G″ + AG′ + νG = 0 | re-derived (D0) |
| miss of y′ + Ay = q is −∫_C Eq dx | y₊ − y₋ = cE⁻¹, so E(y₊ − y₋) is constant; sign as in the note |
| step 1: ∫_C E dx = 0 at a solution | correct, r ≠ 0 |
| step 2: K′ = −1 − αk − AK, α′ = −2kK, P = KA′ − αk′ obeys P′ + AP = −A′ | re-derived by hand; `why_count.py lemma` prints the same residual and `--mutate=curve` exits 1 (r3) |
| P/A′ is ∂_r k at fixed A | yes (δx = −αδr/A′, δk = (K − k′α/A′)δr) |
| miss of P is ∫_C EA′ dx = ∫_C E dx − I = −I | correct with step 1 |
| step 3: h = g′ − kφ/r² obeys h′ + Ah = −k²/r² | re-derived; g′ has the miss I/r² since kφ has none at a solution |
| step 4: miss of G′ = (νI/r)(ν/r − ε) | vanishes at ν = r_jε; consistent with Proposition 1: V(0; r) = −εI/r = S/r |

The last row is a cross-check the note does not make: steps 2 and 3 give V(0; r_j + ε) = −εI/r and ∂_νV(0; r_j) = I/r²,
so Proposition 1's value S/r for V(0; r) agrees with step 2's miss of k.

**Independent numerical check** (`why_review_css.py`, own series, coefficient growth 4^N Γ(N + shift − ½ − r²/2) with
the 1/N term removed by 2a_N − a_(N/2), N = 120, 240): first solution r_1 = 1.6225220913868 (miss 8e-31); the zero ν of
the weak miss near 0 at r_1 ± 0.02 gives ν/(r_1ε) = 0.999791 and 1.000050, and at N = 240, 480, ε = ±0.01 and 0.02,
within 2.7e-5 of 1. The control `--mutate=weak` ((1 + ν) → (1 − ν)) exits 1, and `--mutate=law` (asks 1.02) exits 1
(r3). The ± here is the distance from 1 at these N, a truncation error, not a fit spread. `why_count.py speed` exits 0
and `--mutate=law` exits 1 (r3); it covers nine solutions to j = 20, mine only the first.

To add:

- **D2.1** The table row "Without an echo every passage is upward" says more than is proved. Proposition 2 is a
  statement at ν = 0 only. A pair crossing at ±iy is not covered (hypothesis H, numerical to j = 20, plus the formal
  large-r form). Write: *every passage at ν = 0 is upward (proved); there is none elsewhere (numerical evidence)*.
- **D2.2** Step 2 needs two sentences: the miss of k at fixed A is taken as the miss at fixed x because A′ → 1 at the
  ends and both branches use the same normalization A = −c/√(2z), c(0) = 1; and the simple zero of S is the statement I
  ≠ 0. The error terms of step 4 (order ν³, ν²ε, νε²) hold on a neighborhood of ν = 0 by analyticity of the misses in
  (ν, r).
- **D2.3** The zero of V is a real graph ν(r) near r_j because ∂_rV = S′/r ≠ 0 and ∂_νV = I/r² ≠ 0; say which of the two
  gives the implicit function.

What is not checked by me: uniform convergence of ∫_C along the ends (the decay of E is clear, the growth of the
coefficients k and A corrections at x → ±i∞ is taken from the note).

## D3. Proposition 3 (*correct*, needs a sentence)

M(λ) = M(0) + λB with B = N_{z_τ}; ω enters F only through ω∂_θ, so M(λ)z_θ = λF_ω, and a Jordan vector at λ = 0 is a v
with M(0)v + F_ω = 0. Write the bordered matrix as [[F_z, F_ω], [pᵀ, 0]]. It is singular iff (a) dim ker F_z ≥ 2, or (b)
F_ω is in the range of F_z, or (c) pᵀz_θ = 0. Conditions (a) and (b) are exactly "λ = 0 is not simple". So the note's
proof is right and can be shortened: **regular ⇒ simple** needs no extra hypothesis, since a regular bordered matrix
forces dim ker F_z ≤ 1, which is the note's "the phase shift is the only solution of M(0)v = 0".

- **D3.1** State that the phase row has pᵀz_θ ≠ 0. The proof uses it ("adding a multiple of z_θ meets that condition").
- **D3.2** The consequence "no real mode passes 0" needs two words: the rates are counted by Floquet multipliers, so
  "passes 0" means passes a point of iωℤ, and all such crossings are covered because M(0) acts on all harmonics. A mode
  with multiplier −1 is not in the space (period doubling, a different class). Also the phase-shift rate 0 and the shift
  of the end point, rate 1, are exact at every D and add a constant to the count.
- **D3.3** The symmetry restriction the note states is needed and right: F_z and the bordered matrix are restricted to
  the solution's own symmetry class (half-period shift). A real mode of the other class can pass 0 with the restricted
  bordered matrix regular, and a solution without the symmetry branches off there. So the parity is protected inside the
  class, and across classes not.

Where the bordered matrix is singular, the DSS solution itself is not isolated in (z, ω) at that D: a fold or a branch
point. So "unless the branch folds or branches" in the table of section 1 is exactly the singular case, not an extra
one.

What Proposition 3 gives: the parity of the number of growing modes in the class (odd, equal to 2k − 1 mod 2) for D from
∞ down, along a smooth branch. It does not give the number. A pair can cross the imaginary axis at ±iy with nothing in
the matrix signaling it, and the note's own table shows the weak count failing at D = 4 for solution 4. The opening
paragraph of the note says "Down to finite D the full count is carried by another fact: its marginal rate is protected".
Read with section 6 it means the parity, so the sentence should say **parity**.

The slope claim in the last bullet (alternating sign of S′(r_j), so neighbors differ by an odd number) follows for
simple zeros of a real function S from the sign alternation, given the unreviewed "slope of the full miss at λ = 0 has
the sign of S′" (*by hand* in the note; I did not re-derive it).

## D4. May the paper sentence stand?

> Each solution sits where one more mode of a weak field passes from decay to growth, one real rate without an echo and
> a complex pair for an oscillating field.

It may stand as an *explanation of the weak-mode count at D = ∞*, with the status below, and **not** as the reason why
solution k has 2k − 1 growing modes at finite D.

| part of the sentence | status to give |
|---|---|
| a weak mode is marginal at ν = 0 exactly at each CSS solution; it moves by r_j per unit of r, upward | *proved* (Propositions 1 and 2; checked on my own series for the first solution) |
| no other passage occurs, so solution j has j growing weak modes | *numerical evidence* (j ≤ 20), with the large-r form *formal* |
| for an oscillating field the passing rate is a complex pair | *numerical evidence* (m ≤ 15); no exact law like Proposition 2 |
| DSS solutions at D = ∞: 2(k − 1) growing weak modes, plus the field's own mode | *numerical evidence* (k ≤ 11) |
| finite D | not explained; weak count 5 against 6 at D = 4, k = 4; only the parity of the full count is protected (Proposition 3) |

Two wording points for a paper. "A weak mode is marginal at each solution" is in part a tautology (the field is a weak
mode of its own spacetime, rate 0): the content is that it is the *second* zero at ν = 0 and that the earlier solutions
each contributed one passage, which is the counted hypothesis H. Second, the oscillating and DSS cases rest on tables,
so the sentence needs "numerical evidence" next to those words, as the note's table has it, and "conjecture" for finite
D.

## Commands (r3)

| command | exit |
|---|---|
| `why_count.py identity` (from a `git archive` of the tip, in the scratch folder) | 0 |
| `why_count.py identity --mutate=field` | 1 |
| `why_count.py lemma` | 0 |
| `why_count.py lemma --mutate=curve` | 1 |
| `why_count.py speed` (2 min 34 s) | 0 |
| `why_count.py speed --mutate=law` | 1 |
| `why_review_css.py` (13 s) | 0 |
| `why_review_css.py --mutate=weak` | 1 |
| `why_review_css.py --mutate=law` | 1 |

Proposition 3 is linear algebra, checked by hand only. No program.
