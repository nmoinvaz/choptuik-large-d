# Independent check of the run at D = 100 in the weighted norm (#89)

Status words as in [AGENTS.md](../AGENTS.md). Own code: [review_d100_run.py](../solver/inner_conv/review_d100_run.py),
no import of `far_weighted_*`; it reads the JSON files of the raw folder `I89-d100-block`. Table:
[review_d100_run.csv](../solver/inner_conv/data/review_d100_run.csv). The three earlier reviews are not repeated.

## Verdict

**The claim holds as written.** My join of the same constants closes (margin 32.49 with a larger K Z̃₂; theirs 32.80),
every constant agrees to 10⁻⁶, and the corrected assertion is right. **The light cone of the zero is proved**: for every
point within the radius, e‖c‖₁² ≤ 0.022935 < ρ = 0.04 and |Y(0, 1)| ≥ 2.743 (*certified* in balls from the center's ℓ¹
norms; the step to a spacetime stays *conditional* on (H) of A_all_spacetime.md). Own float64 columns of dΦ reproduce
a†, b, c, d of the program to 10⁻¹⁰ or better (*numerical evidence*). Nothing is wrong; two gaps, three wordings.

| rank | finding |
|---|---|
| gap 1 | section 8 calls the cone *numerical evidence*; section 5 below certifies it |
| gap 2 | `join` never checks the sha256 of f90r.pkl, f90rx12.pkl; far_weighted_cert.csv is keyed by file name only |
| wording 1 | "32.7 times": the log, the raw README and the JSON give 32.8 (32.7977) |
| wording 2 | Lemma 2's "real when X′ commutes with the reflection": uniqueness gives it without (section 2) |
| wording 3 | the join prints "iteration factor 2.979": the factor on the base term, which already holds the 1.5 |

## 1. The center's sha256 7600ed7d3dbf2651…

Equal in every file that records it: `blk_full3.json`, `xf3_90_33_J90.json`, `d2r_90_169.json`, `join_full3.json`, both
pickles, `far_weighted_defect_ball.csv`, `far_weighted_join.csv`; both npz hash to it, and meta.fields of the block
JSON is the sha256 of f90r.pkl. Not recorded: far_weighted_cert.csv (name and J₀ only) and f90rx12.pkl's own hash.

## 2. The test, from Lemma 2

Lemma 2 needs R ≥ |X′F(x₀)|, Z ≥ |1 − X′F′(x₀)|, C ≥ |X′F″| in one norm. With |x|_* = max(|x_B|, λ‖x_F‖_w):

| quantity | in \|·\|_* | value |
|---|---|---|
| defect R | max(\|X′PF\|, λ‖(1 − P)F‖_w) | 2.7430×10⁻¹⁶ |
| linear Z | max(a + b/λ, λc + d) | 0.763443 |
| quadratic C | a† K Z̃₂ G²; ‖Y‖_w + \|ω\| ≤ G\|x\|_*, G = 1 + 1/λ for λ ≤ 1 (maximum at ‖Y_B‖ = 0) | G² = 5.0635 |
| closes | R < (1 − Z)²/(2C), r = 2R/(1 − Z) | margin 32.49, r = 2.3191×10⁻¹⁵ |

My join takes a, b, c, d, a†, \|X′PF\|, ‖(1 − P)F‖_w from the three JSON files, the section's errors from `err`, the
tails from `tail`, dH from the CSV, and K Z̃₂ from the CSV row at S = 0.01 (8qK there, so 2qK = row/4, then Cauchy's
S²/(S − K s)² on s = G r). Constants agree with the join to the last digit; λ differs by 1.4×10⁻⁴, Z by 10⁻⁵, K Z̃₂
by +0.94%. Iteration factors 1.5, 6, 100, 1000 give margins 32.5, 32.5, 31.8, 20.7: the factor hardly matters. The
rescale (1 + a)/(1 + 0.02) of the stored |X′PF| is exact: the bound is linear in 1 + a. Reality: F commutes with the
reflection and the ball is symmetric, so the reflected zero is a zero in the ball, hence the same (X′ need not commute).

## 3. The assertion

`errors` (far_weighted_block.py:198): iter = rem·√ncols·w_max·**1.5**. `exact_block` (far_weighted_defect.py:146) adds
`2 * E["iter"]` with E from `errors`: the defect takes **3.0** base units. The join needs 1.5·f2 = 2.979. The old
`1.5 * f2 <= 2` compared 2.979 with 2 (the 1.5 twice). The new `f2 <= 2` compares 1.986 with 2, that is 2.979 with 3.0:
**right, with 0.7% room.** It fires: `--mutate=iterf` (factor × 1.02) stops at the assertion.

## 4. The block's constants at this center (own columns, float64)
Fields from the pickle agree with my recursion (c, Z, P, E, W to 1.6×10⁻¹⁴ on entries up to 80). My series
linearization dΦ agrees with central differences (2.9×10⁻¹¹ relative, 7 columns). Columns: 3864 (powers 0 to 91,
harmonics 1 to 83), rows 0 to 140 × 225. Complex norm, weights (1 + (p + |μ|)/90)², as the program.

| constant | mine (lower bound) | program, float64 | bound used | bound / mine |
|---|---|---|---|---|
| a† | 8.900204×10⁷ | 8.900204×10⁷ | 8.9002036×10⁷ | 1 + 6×10⁻⁹ |
| a (my own inverse) | 2.30×10⁻⁷ | 2.13×10⁻⁷ | 0.036454 | 1.6×10⁵ |
| b_N | 0.5447284043 | 0.5447284043 | 0.579992 | 1.065 |
| c | 0.0706996186 | 0.0706996186 | 0.0706996195 | 1 + 1.2×10⁻⁸ |
| d_N | 0.3523992001 | 0.3523992001 | 0.362651 | 1.029 |

A section to ν = 83 holds the program's b and d to every printed digit. c is the tightest: its bound is the float value
plus 4×10⁻¹⁰. My a belongs to my X′, not to theirs. *Numerical evidence*.

## 5. The light cone of the zero, *certified* in balls

Let x* be the zero, |x* − x₀|_* ≤ r, λ = 0.7999. S_B² = Σ_B w⁻², S_F² = Σ_F w⁻², w = (1 + (p + |μ|)/90)², odd μ of
both signs. Cauchy–Schwarz, ‖ΔY_B‖² + Δω² ≤ r² and ‖ΔY_F‖_w ≤ r/λ give
**rt := ‖ΔY‖₁ + |Δω| ≤ r√(S_B² + 1) + S_F r/λ**.

- S_B² = 550.066 (3094 terms). S_tot² = Σ_{n ≥ 1} 2⌊(n + 1)/2⌋ (1 + n/90)⁻⁴, n = p + |μ|: 40000 terms in balls, then the
  integral of (n + 1)(1 + n/90)⁻⁴ from 40000 (it decreases from n = 29): 0.0204. S_tot² ≤ 1364.913, S_F ≤ 28.546.
- **rt ≤ 1.3721×10⁻¹³.** Section 8's remark that the change of c is not bounded in ℓ¹ is answered by these sums.
- Rows (A_finite_D_review.md section 3, re-derived; ‖B‖ ≤ 1/ρ needs the real ω* of Lemma 2). Center norms: nY 12.376, nZ
  79.64, nE 48.67, nP 51.41, nc 1.499201, mY 20.24, mc 0.8613 (float64 sums of the pickle's arrays, error ≤ 7.2×10⁻¹²
  relative, inflated by 10⁻⁹, plus the remainders; |μ| times a remainder ≤ 1.84 times it).
  a ≤ nc(e^{ρε/2} − 1), z ≤ (a(nY + rt) + nc rt)/ρ + rt(mc nY + nc mY)/(2ρ), p ≤ (rt(2nY + rt) + eρ z(2nZ + z))/2,
  f(ε) = p(1 + e₁ρ nE) + e₁ρε(nP + p + 2nE) + e₁ρε².
- **The ball of E.** E = 𝒟[P + e₁uE(P − E)], c, Z, P functions of (E, Y, ω). On ‖E − E₀‖₁ ≤ ε̄ the map Φ_x sends the
  ball into itself if f(ε̄) ≤ ε̄ and contracts if q(ε̄) < 1 (my q: Lipschitz constants of c, Z, P, then of E(P − E)).
  Found: ε̄ = 6.71×10⁻¹², q = 0.369. Its fixed point is the zero's E (E_p depends on E_{<p} only: one formal series).
- **Result.** ‖Δc‖₁ ≤ 2.012×10⁻¹³, m ≤ nc + a = 1.4992012, e m² ≤ **0.0229347** < ρ (ratio 1.744), and
  |Y*(0, 1)| ≥ 2.7432 − rt > 0. The rows close up to 4.07×10¹¹ times rt: the weight sums may be 2.4×10¹³ times larger.
- **Planted truth.** My recursion moves the center (ΔY at (0, ±1), (3, ±3), random, ω only, mixed), rt 10⁻¹⁰ to 10⁻²:
  actual change / bound is at most c 0.036, Z 0.018, P 0.13, E 0.11. Bounds ÷ 100 fail.

## 6. The period
ω = 3.600624611277334 (npz and pickles). 2π/ω = **1.7450264844328231643**. |Δω| ≤ r = 2.3191×10⁻¹⁵ moves it by
1.1239×10⁻¹⁵ (quoted 1.2×10⁻¹⁵, rounded up). `hp/data/delta_all.csv`, D = 100.0, direct, M 48:
1.745026484432823112542608…; the difference is 5.173×10⁻¹⁷, 0.046 of the error. Both solve the equations at e = 1/98.

## 7. Planted faults (exit codes of `review_d100_run.py`)
| fault | command | exit |
|---|---|---|
| wrong center's defect, 4.838×10⁻¹³ | `join --mutate=wrongcenter` | 1 (margin 0.021) |
| G² left out | `join --mutate=noG2` | 1 (disagrees; margin 164.5) |
| a without the section's errors | `join --mutate=nosectiona` | 1 (a 5×10⁻⁷, disagrees) |
| every section error left out | `join --mutate=nosection` | 1 |
| iteration factor × 1.02 | `join --mutate=iterf` | 1 (assertion) |
| a sha changed in one input | `join --mutate=sha` | 1 (assertion) |
| b × 1.2, above its bound | `all --lower=… --mutate=col` | 1 |
| \|c\| of the zero × 1.4 (e m² = 0.0450 > ρ) | `cone --mutate=cone1.4` | 1 |
| rows' bounds ÷ 100 | `planted --mutate=rows` | 1 |

Unmutated, all exit 0. Not done: the defect is not recomputed (float64 residual 1.7×10⁻¹⁴); no second bounds program.
