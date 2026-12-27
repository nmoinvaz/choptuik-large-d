# Review of A_all_truncation2.md: Theorem T′ from 135 harmonics (#361, problem P6)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, an independent reading of
[A_all_truncation2.md](A_all_truncation2.md) (the note T′) and of [A_all_truncation.md](A_all_truncation.md) (T).
Status words as in [AGENTS.md](../AGENTS.md). Code: `solver/inner_conv/trunc_review2_check.py`, which imports nothing
from `conv.py`, `nk_*.py` or `trunc_*.py`. Inputs: the log and the center of the raw-data repository (sha256 checked
against the author's copies: log cc5dcaee…, center b8c874d4…).

## Verdict

**Theorem T′ stands from M = 135 on.** I found no wrong bound. Every lemma I rederived (E′, V′, R′, N′, Ω′, D′) holds,
my own code gives the note's Z_M, R_M, r_M to 8 digits at M = 135, 137 and 201, and nothing falls short of the claim
"exactly one real zero within 1.078×10⁻¹⁴ (4.012×10⁻¹⁵ from 137) of the center". No change needs to be undone, so there
is no larger M from which "the rest" stands. One gap in the text, three wordings (points 1 to 4 below).

| # | finding | rank |
|---|---|---|
| 1 | section 7: "135 is the method's value, about 125 the most one more change would give", "103 is the floor" | wording (claims optimality that is not there: 123 with the same lemmas) |
| 2 | Lemma E′ is stated for sources below C(t)g(t) *coefficientwise*; Lemma D′ uses it pointwise on [0, ρ] | gap in the text, the proof covers it |
| 3 | controls: a lowering "is caught because the ball verdict disagrees" holds only for a mutation made in one of two codes | wording (four mutations made in both pass unseen) |
| 4 | the log's `nk_point.py` and `nk_cert.py` (hashes 2e56cf44b967, 710f8e20c944) are in no commit | wording / provenance; closed by a rerun (section 6) |

## 1. My own derivation (written before section 2 to 4 of the note were read; `own_proof.md` of raw folder `I361-trunc2rev-sprite`)

With ⟨f⟩_a = Σ_k ‖f_k‖_a/(k + 1) (f_k the scaled power k) and Ĉ = exp(ρ⟨E⟩_σ/2):

- (I2) ⟨fg⟩_a ≤ ⟨f⟩_a‖g‖_b, since 1/(l + m + 1) ≤ 1/(l + 1); also with f and g exchanged. (I3) trivial. *Proved*.
- E′: the series of the norms obeys φ′ = ½(φ ε̂ + ŝ) in the scaled variable x ∈ [0, 1], so φ(1) = ½∫₀¹ exp(½∫_x^1 ε̂)
  ŝ(x)dx with ∫₀¹ε̂ = ρ⟨E⟩. So ‖c‖, ‖c_M‖ ≤ Ĉ, and for s ≤ C(x)g(x) the solution is at most ½Ĉ∫g. *Proved*.
- V′: the two sources of c − c_M are below ĉ_M Ê each (ψ1, ψ3), so a_c ≤ ½Ĉ·2ρ⟨E⟩ = ρĈ⟨E⟩. My first pass took a
  factor γ for c_M in the source and got ρĈ²⟨E⟩ (valid, weaker, M₀′ 141, the note's `twoC`). The note's step, that c_M's
  series is below C(t) coefficientwise so the factor rides inside the integral, is right. Then a_W = a_c y + Ĉy and
  Θ′ = 2Ĉ²y(⟨E⟩ + 1/ρ). *Proved*. (The two sources split E into a lost and a kept part, so ⟨E⟩ could stand where
  2⟨E⟩ does: a_c may be halved. That is a gain, not an error.)
- N′: at Y_t = Ȳ + te the moduli are those of Ȳ and |t|e, so ‖Y_t‖_σ ≤ y_σ + τ and ⟨½Y_t²⟩ ≤ ⟨Ē⟩ + ⟨Ȳ⟩τ + τ²/2 by (I2),
  (I3), with ‖te‖_σ = τ on |t| = τe^(−σ|μ|). The lemma uses moduli only, so a complex point is as good as a real one.
  Cauchy in the ψ-normed space gives the column. *Proved*. The circle is the right one.
- D′: δc = ½∫Π(δcE_M + c_M δE) has source below ĉ_M(t)δÊ(t) ≤ C₀(t)‖Ȳ‖₀ at every t ≤ ρ, so ‖δc‖₀ ≤ (ρ/2)Ĉ₀‖Ȳ‖₀ = D₀,
  and the same at σ_d. E_M is below E coefficientwise, so Ĉ₀ is that of the center. *Proved*, with point 2.

## 2. The points to test hardest

**a. (I2), (I3), the shifted point.** Tested on exact maps (own code, plain convolutions): ⟨fg⟩/(⟨f⟩‖g‖) ≤ 0.26 on 200
random pairs, equality for powers 0. At the point Y + te on the circle (60 random systems, 5 phases each) ‖w(t)‖_ψ/Θ′ ≤
0.044 and the column ≤ 7×10⁻⁴ of its bound. Planted: Y = 0, e at harmonic M = 3, |te| = 2: ‖w(t)‖_ψ = 0.146, Θ′ at the
center is 0, Θ′ at the shifted point 40.1. That is why the shift is needed, and `--mutate=noshift` exits 1 there.
On the program's own grid (τ ≤ 6) the *unshifted* formula is not violated by any column I found (about 500 random and
climbing instances, largest actual/bound 0.19), because Θ′ is 40 times above the actual column. The shift is a
requirement of the proof, not of the numbers here (point 3 of section 5).

**b. The empty class, m₀ = M₂ = 101.** I read the code that prints the log (the current `nk_point.py`; point 6) and
A_all.md section 3. The matrices hold j ≤ J + 1 = 61 and odd 0 < μ ≤ M₂ = 101 (`Matrices.cols`, `mi`), so Z_A covers
every column j ≤ 61, |μ| ≤ 101. `high` is for j ≥ J + 2 and every μ, so Z_hi covers j ≥ 62, |μ| ≤ 101 (and more). `wide`
is j ≤ 61, |μ| > 101, replaced here by Lemma D′ from |μ| ≥ 103. `K` of my check lists every (j < 400, odd μ < 800) and
finds no column in no class (`--mutate=hole`, D′ from 105, finds 103, exits 1). The third class of T is empty.

**c. Lemma D′, m₁ = 103.** m₁ − s = 68 > M_b = 31, a = 260, g(a) = 1.94×10⁻³. D′ holds for every power and every
|μ| ≥ 103, including 103 … 135 at M = 135 and 135 < |μ| ≤ 272 (K_M e vanishes above 2M + 2). On 5 families, including
small Y with ω = 0.05 and 0.02, ‖δc‖₀/D₀ ≤ 0.40, ‖δc‖_σ/D_σ ≤ 0.36 and the column at most 1.2×10⁻³ of the bound.
Stress: 1500 random systems (ρ up to 0.99, M = 1, 3, 5): a_c, a_W, Θ′ ≤ 0.35, 0.73, 0.18; δc ≤ 0.42 of D₀.

**d. Larger M.** The terms of Z_M and R_M are e^(−σ(M+1−101)), e^(−σ(M+1)), e^(−σ(2M+2−M_b−101)) times constants of P,
and e^(−σ_d(M+1)) in n_c, n_Z. All fall. My code evaluates every odd M from 135 to 4001 with the one P: each of Z_A + Δ,
Z_hi + Δ, D′, Z_ω, R_M, r_M is non-increasing and the verdict closes at each. The conclusion needs the same P at M + 2
(M odd, m₀ odd, m < M + 1 all hold). Lemma C does not depend on M.

**e. Uniqueness.** r_big = (1 − Z_M)/(2C_M) = 2.2×10⁻¹¹ at 135 (5.9×10⁻¹¹ from 137), under Lemma C's 10⁻⁶. The runs at
M = 199, 259 (`trunc_cut.csv`) have Δ = 1.64389374512536 ± 4.0×10⁻¹⁵ and meet the ball of T′ in Δ, which is a necessary
condition, as the note says. They are the same zero when the run's own center is within r_big of x₀ in (Y, ω); the file
stores Δ only. The two centers come from the same Newton start, so I expect it, but it is not shown (section 6).

## 3. The numbers (own code: exact integers, python-flint balls, then float64)

`N` reads the center's double-double entries exactly (fixed point 2⁻¹¹⁰⁰), forms Y² by Kronecker substitution in
`fmpz_poly`, and sums moduli in balls at 300 bits. The file `data/trunc_norms2.json` may not be below mine.

| σ | y | y₁ = ⟨Y⟩ | e | e₁ = ⟨E⟩ |
|---|---|---|---|---|
| 0, 0.3 | equal to 16 digits | equal | equal (0.3: +1.9×10⁻¹⁶) | equal (+1.3×10⁻¹⁶) |
| 0.425 | 42.953448319433, equal | 17.609653139038, equal | 440.99100511 (file +3.3×10⁻¹⁰) | 94.685433020 (file +1.5×10⁻⁹) |

The file is above mine at 0.425 by the fixed-point rounding it counts (`e` times e^(σ·142)): a valid upper bound. My
float64 σ = 0 norms of Y, E, c, Z (all powers) are 1.0×10⁻¹⁰ below `trunc_norms.json`, again the remainders it counts.
Z_M, R_M, r_M from my own formulas (the lemmas of section 1, the log's numbers raised by a unit of the last digit,
factors 1 + 10⁻⁹): relative difference to `data/trunc_bounds2.csv` (no row at 201: mine there is Z 0.743266, R_M
5.150000×10⁻¹⁶, r 4.011927×10⁻¹⁵, equal to the row at 155 to 10⁻¹²)

| M | Z_A + Δ | Δ of D′ | Z_M | R_M | r_M | C_M |
|---|---|---|---|---|---|---|
| 135 | −3.3×10⁻⁹ | −4.8×10⁻¹⁰ | −3.3×10⁻⁹ | −5.6×10⁻¹³ | −3.1×10⁻⁸ | −1.1×10⁻² |
| 137 | −1.9×10⁻⁹ | −4.8×10⁻¹⁰ | −4.8×10⁻¹⁰ | −2.4×10⁻¹³ | −1.4×10⁻⁹ | −1.1×10⁻² |
| 155 | −1.2×10⁻¹² | −4.8×10⁻¹⁰ | −4.8×10⁻¹⁰ | 0 | −1.4×10⁻⁹ | −1.1×10⁻² |

So Z to 8 digits, r_M to 7, R_M to 12. C_M differs because my search over r₂ is finer (mine is smaller, so a better
constant: Lemma C is unchanged, only its minimization). Z_135 = 0.904473, r_135 = 1.0783×10⁻¹⁴, R + (Z − 1)r + Cr²/2 =
−5.15×10⁻¹⁶ < 0, Z + Cr = 0.9045. At M = 133 the same P gives Z = 1.419, as the note says. My verdict is float64, not
balls; the note's balls agree with its float to 8.5×10⁻¹⁰ and mine agrees with both.

I also ran the author's programs (exit codes in `author_mut.txt`, `author_mut2.txt` of raw folder
`I361-trunc2rev-sprite`): `trunc_norms2.py` (regenerates `trunc_norms2.json` bit for bit), `trunc_bound2.py` (M₀′ = 135,
`trunc_bounds2.csv` bit for bit, 10 mutations exit 1), `trunc_check2.py` (exit 0, 5 mutations exit 1, `--center` result
in section 6).

## 4. The controls

`trunc_review2_check.py` (exit 0; 10 checks; `--mutate=` exits 1 for each of
`k0 intk noac noshift nopropD hole dropy halfZ cutshift`). The note's claim that a lowering is caught by the ball
verdict holds when the mutation is in `Bounds2` and the class `Ball` is not touched. I made four mutations in both
(copies in `both/` of raw folder `I361-trunc2rev-sprite`), and ran the author's `trunc_bound2.py` and then my check on
the mutated CSV:

| mutation in both codes | `trunc_bound2.py` | M₀′ | `trunc_check2.py` | my check on the CSV |
|---|---|---|---|---|
| A: y + τ replaced by y in the shifted Θ′ | exit 0 | 135 | 0 | exit 1 |
| B: the term ⟨Y⟩τ of the shifted ⟨E⟩ dropped | exit 0 | 131 | 0 | exit 1 |
| C: Lemma D′ at m₀ + 4, so columns 103 are in no class | exit 0 | 135 | 0 | exit 1 |
| D: D₀ halved | exit 0 | 135 | 0 | exit 1 |

A and B are not violated by any column on the exact maps either (point 2a), so only an independent formula sees them;
C is a hole in the table that no numerical test of a bound can see; mine finds it as a column in no class (`K`). The
author's `twoC` mutation exits 1 by construction (the float code is changed, the balls are not), though `twoC` is a
valid weaker bound. Proposal: have `Ball` import nothing from `Bounds2` and read its formulas from this review's file,
or run `trunc_review2_check.py --only=Z` in the Lint workflow. The shift of N′ is not tested by `trunc_check2.py`
(the note says so); `--only=N'` of mine tests it on the circle.

## 5. How low (section 7 of the note)

1. **123 with the same lemmas.** Lemma D′ needs m₁ − s > M_b and nothing about the matrices' reach M₂ = 101, yet the
   search starts at m₀ ≥ M₂ (`grid_params`). With m₀ free, Δ_M(m₀) falls by e^(−0.425·(101 − m₀)) and D′ rises slowly.
   `--only=H` finds P = (σ 0.425, τ 0.76, m₀ 89, σ_d 0.425, s 34), Z_M = 0.9386 at M = 123 and Z_M = 1.415 at 121
   (float64 from my formulas, not balls). At 123 Lemma D′ binds (0.939, N′ rows 0.928); at 121 N′ does (1.415).
2. **Further short changes, estimated only.** (i) The first coefficient of Θ′ in the shift (the derivative of the
   majorant at 0, valid because the proof of V′ runs coefficientwise in t) instead of one Cauchy circle: factor 2.8 on
   Δ. (ii) a_c halved: 1.7 on Θ′. (iii) ⟨Ȳ⟩ for ‖δE‖ in D₀ and D_σ (I2): D₀ × 0.66. Together my scan gives M ≈ 113 (not
   proved, not written out).
3. So "135 is the method's value" and "103 is the floor" are not right, and "about 125" is above what these changes
   give.

## 6. The text; what is open

- **Point 2 (gap in the text).** Lemma E′: "the series of a-norms of s is below C(t)g(t) coefficientwise". V′ meets it.
  D′ has g = ‖Ȳ‖₀ constant and uses δÊ(t) ≤ δÊ(ρ), which is pointwise for t ≤ ρ, not coefficientwise. The proof of E′
  needs only the pointwise statement (its last step is an integral). Diff: `suppose s ≤ C(t)g(t) at every t ∈ [0, ρ]`
  (coefficientwise is what V′ has, and it implies this).
- **Point 4 (provenance).** The log's header: `nk_point.py 2e56cf44b967, nk_cert.py 710f8e20c944` (`nk_fixed.py` matches
  the repository). Of the 34 commits of `nk_point.py` none hashes to it, with or without CRLF. I rerun the current
  `nk_point.py` at the log's arguments (501 s, 1.7 GB, exit 0, `rerun_nk_point.log`): CLOSES with R 5.14×10⁻¹⁶, |X′A|
  5.95×10⁴, C 2.42×10⁸, and every class no larger than the log's: block 0.0940 (log 0.0944), next to it 0.5199 (0.5203),
  j > 61 0.4996 (0.5000), |μ| > 101 0.4337 (0.4342), ω 5.1×10⁻⁶ (1.1×10⁻⁴). So the condition of T ("a rerun needs its
  own Z_*, R and XA no larger than the logged ones") holds for the current code, and T′ stands on either. The note
  should say so and name the commit.
- Section 5: "y₁σ, e₁σ … upper bounds in balls": `trunc_norms2.py` writes `float(ball.abs_upper())`, which rounds to
  nearest and can be one unit low (10⁻¹⁶ relative); the factors 1 + 10⁻⁹ downstream cover it. Say "upper bounds to
  10⁻¹⁶".
- Section 8: "the zero lies in the ball at M = 199, 259" is *numerical evidence* (necessary), as written. To make it
  sufficient print |c_M − x₀|₀ + |ω_c − ω| of the run's center in `trunc_cut.csv`; it needs to be below r_big − r_run ≈
  6×10⁻¹¹.
- The note's numbers I checked and found as printed: Ĉ 1.778 / 3.02 / 6.66, 9.57 at the shifted point, Θ′/τ = 1.108×10⁶,
  D₀ = 0.459, N₁ 0.114, N₂ 0.440, N₃ 0.160, tail 0.029, landing 2.5×10⁻⁴, Δ₁₃₃(101) = 0.8986, ‖c‖_σ = 3.46, ‖Z‖_σ = 668
  at 0.425.
- `trunc_check2.py --center` (66 s, exit 0; `--mutate=tiny` exit 1): ‖Φ − Φ_M‖₀ = 1.6×10⁻¹¹, 7.9×10⁻¹⁶, 3.4×10⁻²⁰,
  1.4×10⁻²⁴ at M = 61, 81, 101, 121 against the bounds 3.6×10⁻⁶ … 1.4×10⁻¹⁶; ‖δc‖₀ = 0.178 against D₀ = 0.459, as the
  note says.
- Not done: Lemma C and the proof of convergence (7.3 of T, "goes through with Θ′") were read, not rederived with ⟨⟩;
  the ball verdict is the author's, mine is float64; I did not run the single runs of 9.2 of T.

## 7. Reproduce

From `solver/inner_conv`, with `--center=…/I361-modes/center/inf130.json --log=…/I361-modes/single_D/inf130.log`:

    trunc_review2_check.py                 about 10 s, exit 0 (also --only=N,I,E,V,N',D,K,Z,U,H); each --mutate=k0|intk|noac|
                                           noshift|nopropD|hole|dropy|halfZ|cutshift exits 1 (with its --only)
    trunc_review2_check.py --only=Z --csv=MUTATED.csv      my formulas against another bounds file
