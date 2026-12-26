# A_all_modes_shift_review2: a second review of the shift theorem's proof and of the counts 11 and 13 (#1330)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Code
`solver/inner_conv/mode_shift_review2.py`, written without `mode_shift_check.py`, `mode_shift_review.py`,
`mode_zeros.py` or `mode_field.py`. It shares with the work reviewed the stored ladder states (raw folder I1326-law-mm5)
and the convention σ = 1/2, s = u t²/2; the state obeys κ_s = D²κ − σκ³ in it to 3×10⁻¹⁶ of the scale on its converged
harmonics (`numtest`). Part B reads the CSV of `mode_field.py` at commit bfdc033ea of wip/i1330-modes67 (sha256
f82756ff6f36a0b5). Every number is in a log named in the report.

**Verdict.**

| claim | verdict |
|---|---|
| A. the theorem's proof (section 1 of A_all_modes_shift.md) | **Stands**, for modes analytic on a domain star-shaped about z = 0 and smooth in τ. It closes F1 and F2 of the first review. No identity is wrong (*checked symbolically*, section 1). Seven gaps and a wording, none fatal; its exceptional set is too big by the rate 2 (G2). On solution 2's growing pair p, g solve the linearized equations to 3×10⁻¹⁴, and the converse's three steps give back u to 6×10⁻¹⁵ (*numerical evidence*) |
| B. 11 and 13 growing modes (solutions 6, 7) | **Reproduced** by my own code in the state's variable (solution 6: every CSV row to 2×10⁻⁸, the same 21 eigenvalues; solution 7: 2.4×10⁻⁷) and in a second variable for the top four pairs. *Numerical evidence* for the truncated matrix only; nothing is shown for the infinite operator (G8, G9) |
| the forecast of MODE_ZEROS section 6 | **Right** for Re and for Im read mod 2ω with the conjugate (errors 0.0019, 0.0069; 0.0014, 0.0028). Its time stamp cannot be checked (G11), and its sentence on the crossing of ω is off by 0.1 (T2) |
| MODE_ZEROS sections 3 and 5 | One wrong step (W1), one gap (G10) |

**After the review.** The notes now hold the repairs of W1, G2 to G7, G10 and G11, and T1's of
[MODES_6_7.md](../notes/MODES_6_7.md) and of the theorem. G1, G8 and G9 are limits and are stated there. T2 does not
hold. A pair's Im is defined up to sign and mod 2ω, and T2 reads solution 6 at 5.3225 but solution 7 at 2ω − 4.7806.
Read the same way, 2ω − 5.3225 = 5.4234 for solution 6, the gap ω − Im is 0.725, −0.050, −0.833 for solutions 5 to 7 and
its steps are even (−0.768, −0.776, −0.783). So the pair passes ω between 5 and 6. Other rows describe the notes before
the repairs.

Findings, ranked. W = wrong statement, G = gap, T = wording.

| # | rank | finding |
|---|---|---|
| W1 | W | MODE_ZEROS 3(a): "more zeros mean a larger rate, the order is reversed". Along a ray the flow of u_s = D²u runs to larger \|t\|, where (−t)^(−λ) falls for Re λ > 0 (the note's own 5.2). Sturm's order (more zeros, faster decay in the flow) then says: more zeros with larger Re λ. The pairs agree with it (Re 0.167, 0.207, 0.758: 2.50, 2.54, 3.00 zeros). The real modes 0, −1, −2 do not (2, 2, 2). "Zeros do not order the modes" stands, "reversed" does not |
| G1 | G | Class. The theorem is for modes analytic in a star-shaped domain at fixed t; the counts are in the v-class, Re u > −a/2, with ℓ¹ harmonics. "Summable gives smooth on smaller discs" shrinks the domain. The two agree if the number of modes does not change with the domain. Not shown (G9) |
| G2 | G | Exceptional set. Step 1 resonates at λ − 1 ∈ iωℤ (the boosts cosh, sinh of φ at the center, power 0, both parities). Step 3 resonates at λ − 2 ∈ iω(2ℤ + 1) for odd u, not at λ ≡ 2. Rate 2 is not exceptional: φ maps to the shift of s. `numtest --target=0,0` runs the theorem at λ = 2 (section 3) |
| G3 | G | One to one: "so f = 0, and u is a constant" is shown at s = 0 only. Missing: with p = g = 0 step 2's equations are f_s = −aDκ, a_s = −σfDκ, so f = a = 0 for every s |
| G4 | G | Step 1 of "onto" says "by the last paragraph there is exactly one solution": that paragraph gives uniqueness. Existence is one more line: the Floquet condition is (S − m)x₀ = r on ℂ², injective, so onto |
| G5 | G | Multiplicity. The background is invariant under S: (t, s) ↦ (e^Δ t, e^{2Δ}s), Δ = 2π/ω, not under "the change of scale". The chain argument is in section 1, item 5 |
| G6 | G | "Two τ-derivatives for one in z" is for p. g has one for one (g_s = 2σκ(Dp − gκ)). The remark holds for the pair with weights 2j for p_j and 2j − 1 for g_j; not written |
| G7 | G | D = c⁻¹t⁻¹(∂_τ − 2z∂_z) keeps the class only if c ≠ 0 on the disc. It is: c = exp(σ∫κ²ds). Not stated |
| G8 | G | B1. The winding is exact for the truncated pencil (*proved* in exact arithmetic), computed as sampled phases in float64, no interval arithmetic: *numerical evidence*. Right edge at Re 1.0×10¹⁵ (Gershgorin of the scaled matrix): sound, loose |
| G9 | G | B1. Nothing for the infinite operator: non-normal, cond ≥ 10⁷, Galerkin spectra can be polluted. In my variable b = a/2 solution 6 at J = 110 has five pairs (λ = 0.384 ± 4.270i, −0.273 ± 2.861i, −0.586 ± 1.832i, −0.649 ± 0.490i, −1.033 ± 5.373i) in no row of the CSV, equal at M = 31 and 35, absent at J = 100 (others there). They are pollution; the two-block test of `mode_field.py` is what excludes them |
| G10 | G | MODE_ZEROS 5.1: Sturm's theorem is about slices s = const. The scaling S maps a slice to another slice, so it does not turn "per echo on a ray" into a slice count. "Count(ray) ≤ count(center)" is not a consequence; the table's equality is data |
| G11 | G | MODE_ZEROS 6 is stamped "10:10 UTC, before any test-field run on solutions 4 to 7". The raw record of the other session (I1330-mm5/forecast.md) has solution 6 at 4.3319, Im 5.32 at 09:42 (its other stamps are UTC). The rule does give the forecast from its stated inputs (`score --ladder`: 2.3301, 5.4225; 2.8372, 6.4442), so a blind forecast is plausible; the stamp is not checkable |
| T1 | T | MODES_6_7.md: "MEM6" in the table, "The run on solution 6 is in progress", "the pair near ω" with no mod 2ω reading. MODE_ZEROS "per echo" means per 2π/ω. The theorem says "one-to-one … onto" for "injective on the modes of the class and onto"; "(mod iω)" is right only for the mixed class (G2) |
| T2 | T | MODE_ZEROS 6 puts the pair at Im = ω for solution 6 (gap −0.050). Measured: gap +0.050 there (Im 5.3225 against ω 5.3729); the pair crosses between 6 and 7 (Im 5.3225, then 2ω − 4.7806 = 6.4468). The numbers hold, the sentence is off by 0.1 in the gap |

## 1. Part A: what I checked

1. **By hand.** Perturb c → c(1 + εg), φ → φ + εp with D = c⁻¹∂_t: δκ = Dp − gκ, p_s = Dδκ − gDκ, g_s = 2σκδκ. If Df +
   κa = p and Da + σκf = g, then D²f = Dp − aDκ − κ(g − σκf), so f_s = D²f − σκ²f = δκ − aDκ, and a_s = σ(κ²a + κDf −
   fDκ) = σ(κp − fDκ).
2. **Sympy** (`algebra`; functions of t, s, no jets, ∂_s by rule): the linearized equations (2 checks), the proposition
   (2), the error equations ∂_sE₁ = −σκ²E₁ − DκE₂ and ∂_sE₂ = −σκ²E₂ − σDκE₁ (2), f_s = D²f − σκ²f, and ∂_s(Du − f) =
   −σκ²(Du − f) for step 3.
3. **Regularity.** z = s/t² is linear at fixed t, and s = 0 is a regular point (the singular one is t = 0). Each step is
   an ODE in z with τ a parameter, or an integral in t, so the class is closed; D = c⁻¹t⁻¹(∂_τ − 2z∂_z) loses a
   τ-derivative, which C^∞ does not mind (G6, G7). Step 1 is explicit: with Θ = φ(0, t), (sinh, cosh) of √σΘ times
   constants solve the homogeneous pair, of power 0.
4. **Existence at s = 0.** κ and φ have odd harmonics, c even. For f odd and a even the homogeneous solution is (sinh,
   cosh); for f even and a odd, (cosh, sinh). So in the odd ansatz at any complex λ step 1 fails exactly at λ − 1 ∈ iωℤ,
   and step 3 at λ − 2 ∈ iω(2ℤ + 1). "Mod iω" is right for step 1, and for both steps in the class of all harmonics.
5. **Chain of length two** (G5). u₀ = (−t)^(−x)P₀, u₁ = (−t)^(−x)(P₁ + cτP₀), (S − m)u₁ ∝ u₀. D(S*u) = e^Δ S*(Du), so
   TS* = e^{2Δ}S*T and (S − m′)Tu₁ ∝ Tu₀ ≠ 0 (T is injective for λ ≢ 1, 2): a chain of height two. Back: steps 1 and 3
   are L = L₀ + N on (−t)^(−x) times polynomials in τ, N lowering the degree, L₀ invertible when λ − 1 or λ − 2 ∉ iωℤ;
   step 2 is an ODE. All three are equivariant by uniqueness, so T is an isomorphism of generalized eigenspaces and
   keeps block sizes.

## 2. The three diffs I propose (to the author's file)

```diff
-**Theorem.** Let λ ≢ 1 and λ ≢ 2 (mod iω). Then u ↦ (Df + κa, Da + σκf) …
+**Theorem.** Take modes with odd harmonics in τ, λ complex, and λ ≢ 1, 1 + iω, 2 + iω (mod 2iω). Then u ↦ (Df + κa, Da + σκf) …
-… of power 0, and f has the power λ − 1 ≢ 0. So f = 0, and u is a constant, of power 0, while u has the power λ − 2 ≢ 0.
+… of power 0, and f has the power λ − 1 ≢ 0. So f = a = 0 at s = 0. For p = g = 0 step 2 reads f_s = −aDκ, a_s = −σfDκ, so f = a = 0
+for every s, u_s = Df = 0, and u is a constant of power 0, while u has the power λ − 2 ≢ 0.
-solution. By the last paragraph there is exactly one solution.
+solution. The pair's initial values form a plane, and the last paragraph shows the Floquet map on it has no kernel, so it is onto.
```

## 3. A5, the numbers

`numtest` on `st/n2.txt` (solution 2, J = 40, M = 41, own series algebra, residuals read on powers < 12 and \|μ\| ≤ 25;
higher ones carry the eigenvector's truncation, whose harmonics decay slowly at high power):

| step | result |
|---|---|
| test-field eigenvalue | 0.206976486191 + 1.187381880881i, CSV minus 2: 0.2069764859 + 1.1873818809i |
| g at s = 0 | 1.1×10⁻¹⁶ |
| wave and c equations (p, g) | 3.4×10⁻¹⁴, 4.0×10⁻¹⁵ relative |
| converse: f, a, u against the eigenvector | 1.1×10⁻¹⁵, 5.9×10⁻¹⁶, 6.0×10⁻¹⁵ |
| same at λ = 0 (φ, spherical rate 2) | 1.7×10⁻¹⁴, 1.4×10⁻¹⁵; 5.9×10⁻¹⁶ to 4.6×10⁻¹⁵ |

`--mutate=shift|sigma|gauge|back` each exit 1.

## 4. Part B

1. **The contour.** det M(z) is a polynomial in z up to free factors with no zeros right of Re = −3. The argument
   principle gives the eigenvalues of that truncated matrix in the rectangle, with multiplicity, in exact arithmetic. It
   does count "no more than" there, and the list (dense eigenvalues, Newton) equals it, 21 for solution 6. Numerical:
   the phase is sampled (adaptive bisection, two scalings, 48 and 96 pieces), no enclosure. For the infinite matrix only
   the stability under (J, M) is evidence.
2. **Own rates** (`rates`: w = u/(u + ba), own binomial re-expansion, own c, own matrix from u_s = D²u, dense float64):

| solution | b/a | J, M | rows of the CSV | worst distance | not in the CSV |
|---|---|---|---|---|---|
| 4 | 1 | 70, 29 | 8 of 8 | 4.9×10⁻¹⁰ | 0 |
| 6 | 1 | 110, 35 | 12 of 12 | 2.1×10⁻⁸ | 0 |
| 6 | 0.5 | 110, 35 | top 4 pairs of 5 | 8.4×10⁻⁵ | 5 (G9) |
| 7 | 1 | 110, 33 | 14 of 14 | 2.4×10⁻⁷ (L = 1; the rest 2.7×10⁻⁸) | 0 |

   The top pair 4.3318788 ± 5.3224787i is found to 2×10⁻¹⁰ in both variables. At b = 1 the list is the CSV's 21.
   `--mutate=q|b` exit 1.
3. **Forecast** (`score`; CSV of `mode_field.py`):

| solution | forecast Re, Im | CSV Re, 2ω − Im | error Re, Im |
|---|---|---|---|
| 6 | 2.330, 5.422 | 2.331879, 5.423358 | −0.0019, −0.0014 |
| 7 | 2.837, 6.444 | 2.843937, 6.446844 | −0.0069, −0.0028 |

   Not scored: the zeros per echo 4.02, 4.30 (no zero count was made). The fail conditions (top rate outside 4.2 to
   4.45, count ≠ 11) did not occur.
4. MODE_ZEROS sections 3 and 5: W1 and G10; 5.2 and 5.3 hold. Not done: solution 7 in a second variable, any enclosure
   of a count, the exceptional rates 1 and 1 + iω, the tensor note.

## 5. Commands (from `solver/inner_conv`; exit codes in the report)

    mode_shift_review2.py algebra | numtest ST | rates ST --csv= --solution= | score --csv= --st6= --st7= --ladder=      exit 0
    --mutate=sign|gauge|coef|drift|lin (algebra), shift|sigma|gauge|back (numtest), q|b (rates), fc (score)               exit 1
