# Lemma LC(3): uniqueness for every n ≥ e¹⁵ (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction; not checked by a mathematician. Status words as in
[AGENTS.md](../AGENTS.md). Code `solver/proof/lc3_uniq_check.py` (imports `b8m3_lc.py`, `b8m_lc.py`, `b8m_bounds.py`,
`b8_alg.py` unedited; python-flint 0.9.0, FLINT 3.6.0, 256 bits; no 80-bit longdouble), table `data/lc3_uniq.csv`.
Closes the "argued" of [B3_scope.md](B3_scope.md) 15.5 and 16.1 and of [LC3_review.md](LC3_review.md) G1 and 4a.

## Verdict

**Uniqueness holds for every n ≥ e¹⁵ at the h of ln n = 15: *certified* for ln n in [15, 201] (nine groups, largest θ
0.676), *proved* by hand for ln n ≥ 201 (§3), with the trusted code of B3_scope 16.4.** It fails nowhere in [e¹⁰⁰, ∞).

- **No growing factor.** The review's (1 + 3.1×10⁻⁷) does not exist in the code: it writes n for n − 1 (`nm1 =
  B.mono(1, eN=1)`, an upper bound) and keeps the 1/n correction in the lower bound of A^K. Every factor of n in the
  code falls, or is a divisor that rises (§1). So the code's majorants at n are at most those at the left end of its
  group (c = 0, §3); the only excess is the ball's own overestimate of g_F, at most +19.9 % (§4), inside θ.
- **One h.** The class of the lemma at n is 𝒦ₕ with the h of ln n = 15 (script `H15`, 6 digits rounded up;
  P(h)/h ≤ 0.9934) and the derivative bounds D0 of pass 1, which are n-symbolic and are taken per group. The fixed point
  is the limit of Tᵏ(0), so it lies in every class that contains n: the groups give one U.
- `repro`: closure and `lipschitz` at ln n = 15 and 20 give θ = 0.6701 (Perron 0.6367) and 0.1945 (0.1455), the
  values of B3_scope 16.5. At ln n = 20 their own closure has a much smaller h (S on L 1.4×10⁵ against 2.3×10⁶), so the
  matrix at the h of 15 is not that of `lip 20`; §4 has it.

## 1. Every factor of n in the code

The matrix of `lipschitz` is a secant of candidates, each a sum of products of the numbers below and of terms c·n^e. A
number is *upper* (a larger value is still a valid bound) or *lower* (a divisor: a smaller value is valid).

| # | factor | code | direction for n ↑ | why |
|---|---|---|---|---|
| 1 | terms c n^e, e ≤ 0 (ε = n⁻¹, ε₁ = nf n⁻¹, n − 1 as n¹, A^K's lower bound n(1 − rel), rel ∋ n⁻¹) | b8_alg.py 107–128; b8m_bounds.py 133–159 | falls; constant at e = 0 | `term_sup` takes n₀ᵉ and raises on e > 0; the far band takes min(Xₗₒᵃ n₀ᵉ, Xₗₒ^(a+2e) ρ_hi^(−e)) |
| 2 | nf = n/(n−1) | b8m_bounds.py 132, 186, 256; b8m_lc.py 255, 336 | falls | 1 + 1/(n−1) |
| 3 | X²/n per band; ρ_max = (1 + n^γ)²/n | b8m_lc.py 161–183 | falls | d/dn: (1 + n^γ)((2γ − 1)n^γ − 1)/n² < 0 for γ = 0.3 < ½; used as ρ^(j−jmin), j ≥ jmin (`from_desc`) and ρ_hi^(−e) |
| 4 | fac = nf/n + φ_δ | 523 | falls | product and sum of falling terms |
| 5 | r₄ = Σ\|coef\| n^(K+1−j)/m | 539 | falls | j ≥ K + 1 (`monotone`: min j of ρ₄ is 5) |
| 6 | ev(c) = Σ c n^(−j) rrᵐ, c ≥ 0 | 280 | falls | j ≥ 0 (min j: Neta 0, det − 1 1, Γ 1); c are sums of \|coefficients\| (b8m_atoms.py 115) |
| 7 | s_* = sin κ − max h_p; h_p = bsup(η nf n⁻¹)/(1 − g_max) | 259 | rises (lower) | h_p falls: numerator row 1, g_max row 1 |
| 8 | H_F, η_L (bsup of η over 1 − g_max) | 262, 317 | fall | row 1 |
| 9 | N_F = (1 − 1/n)/(ρ_max q_F); N_p = (n−1) rr²/Q_a; N_L = (n−1)(1 − c₁δ/2)/2 − η_L | 264, 294, 318 | rise (lower) | rows 3, 8 |
| 10 | K_F = exp(H_F²/(4 N_F σ_α²)) | 265–266 | falls | row 8, 9 |
| 11 | g_F = K_F √q_F ρ_max nf/s_* + K_F √(π/(N_F σ_α²)) | 267 | falls | rows 2, 3, 7, 9, 10 |
| 12 | g_N0, g_Na, g_Nb = max over cells of K_r √Q_a/((n−1)s_*) + min(α e^(opt1), arc₂), Hp = U_η/((1 − U_Γ)·mr), opt1 = αHp, opt2 = Hp²/(4N_pσ_α²) | 280–312 | fall | K_r = e^min(opt1, opt2), arc = min(α e^opt1, e^opt2 √(π/(N_pσ_α²))); Hp falls (row 6), N_p, s_* rise; N_p > 0 keeps its sign, and the cell with N_p = 0 has no arc₂ at any n; a minimum of falling numbers falls |
| 13 | the 2739 numbers of `known_lc` | b8m_bounds.py `known`, `from_desc` | fall (upper), rise (lower) | sums, products, 1/lower of rows 1, 2, 3, 6; `lower_one_minus` = 1 − bsup rises |
| 14 | c₁, δ, κ, γ, x_F, r₁, α, σ_α, q_F; h, h_Sp; the floor 10⁻⁵⁰ | | constant | no n |

No row grows. `lc3_uniq_check.py factors` compares all 2739 numbers and the 11 kernel scalars at ln n = 15.5, 20, 45,
100, 200, 1000 with those at 15: 0 violations (g_N0 falls only from 0.935443 to 0.935399: its cell at 0 has no N_p). The
lemma and the code agree on every row but the review's: the lemmas of B8_constants.md state (n−1) where the code takes
n, which is the larger of the two in an upper bound and is compensated in the lower bound by the n⁻¹ in `rel`.

## 2. What one group proves

For a group [a, b] of ln n the check builds `GeoLC` with n a ball on each sub-interval [aⱼ, bⱼ] (widths 0.02, 0.05,
0.2, 0.5; 672 sub-intervals from 15 to 201; contiguity is checked, `--mutate=gap`). `known_lc` and `kernel_lc` then
return, as point numbers (`up`, `lo` take the ends of balls), upper numbers at least and lower numbers at most their value at
every n in the sub-interval. The group's worst case (largest upper, smallest lower, termwise) is injected into
`closure` and `lipschitz` on the geometry at n = a (a point, so the secants are exact).

*Soundness.* For n in [a, b] every number the code uses is a valid bound at n: row 1 by n₀ᵉ ≥ nᵉ; rows 2 to 6 by the
direction in the table (the code takes them at n = a); rows 7 to 13 by the balls. A larger upper bound is a valid
bound. So the closure P(h) < h and the secants of B_chain 13.4, derived by induction over the bound algebra for valid
bounds, hold at every n of the group, with class 𝒦ₕ,I (h, D0 of pass 1 on the injected numbers, hp) and norm N_I. The
matrix at n is not compared with the one at a; no (1 + c) is needed. θ is certified in arb from the saved upper ends
(`contraction_check`). The interior test takes six points per group (the ends and four inside) and checks that all 2739
numbers and 11 scalars at those n lie on the right side of the injected ones: 0 violations.

## 3. The tail n ≥ e²⁰¹

The group [200, 201] is the seed. For n ≥ e²⁰¹ rows 1 to 13 are monotone by §1, because each is a composition by sum,
product, quotient by a rising number, exp, √, min and max of falling numbers, which falls; so every number at n is on
the right side of its worst case over [200, 201], and the same certificate holds. This is by hand (one reader) and
needs no remainder: the supremum over n ≥ e²⁰⁰ is the value at e²⁰⁰, which the group exceeds by the overestimate of §4.
The limit n = ∞ has n^e → 0, nf → 1, ρ_max → 0, N_F, N_L → ∞, K_F → 1, g_F → 0 and g_N0 → 0.93540 (cell at 0), so the
limit matrix is that of the floor entries and the entries g_N0 feeds. `tail` evaluates ln n = 300, 500, 10³, 10⁴, 10⁵,
10⁶ against the seed: 0 violations (*numerical evidence* for the monotone statement, not part of the proof).

## 4. Results (`intervals`, `data/lc3_uniq.csv`; each group 135 s on one core, each sub-interval 2.3 s)

| ln n | θ (certified) | Perron | P(h)/h | entries at the floor | g_F over its value at a |
|---|---|---|---|---|---|
| 15 to 15.5 | 0.6762 | 0.6429 | 0.9934 | 1092 | +2.3 % |
| 15.5 to 16 | 0.5529 | 0.5181 | 0.9884 | 1092 | +2.0 % |
| 16 to 17 | 0.4660 | 0.4298 | 0.9880 | 1092 | +1.7 % |
| 17 to 20 | 0.3546 | 0.3142 | 0.9876 | 1092 | +3.3 % |
| 20 to 30 | 0.1913 | 0.1463 | 0.9874 | 1092 | +2.1 % |
| 30 to 50 | 0.0648 | 0.0181 | 0.9874 | 1092 | +6.8 % |
| 50 to 100 | 0.0479 | 3.3×10⁻⁴ | 0.9874 | 1109 | +19.9 % |
| 100 to 200 | 0.0476 | 1.5×10⁻⁸ | 0.9874 | 1279 | +19.9 % |
| 200 to 201 (tail seed) | 0.0476 | 3.1×10⁻¹⁷ | 0.9874 | 1498 | +19.9 % |

Every group closes and contracts; d₀ = 2.4283×10⁷ at 15 to 2.4242×10⁷. θ ≈ 0.0476 at the end is `contraction_check`'s
choice λ = ρ + 0.05, not the matrix: the Perron root is 10⁻¹⁷. θ falls from 0.676 and never rises. The ± here are
none: θ is an upper bound from arb. The excess column is the ball's overestimate of one number over its point value at the
left end; the largest groups use the widest sub-intervals.

## 5. Controls (all in `--groups=0`, each exits 1)

| `--mutate=` | what it does | exit | decisive line |
|---|---|---|---|
| `sign_exp` | `term_sup` takes n₀^(−e): the sign of every exponent flipped | 1 | `FAILS: unbounded term (0, -1), X^2, on region N0` |
| `gap` | the sub-interval [15.74, 15.76] dropped from the cover | 1 | `COVER FAILS: gap(s) [('15.74', '15.76')]` |
| `no_interval` | the point values at the right end of each sub-interval instead of the ball | 1 | `DOMINANCE FAILS at 2541 coefficients of interior points` |
| `wrong_dir` | N_L, a lower number, taken from the upper end of the balls | 1 | `DOMINANCE FAILS at 5 coefficients` (N_L at five interior points) |
| `theta15` | the matrix of the first group times 1.7 (θ at 15 raised) | 1 | θ = 1.7615, Perron 1.0930 |
| `h_low` | h of ln n = 15 divided by 3 | 1 | closure P(h)/h = 2.9466 |

## 6. Not covered

- **Trusted code:** `b8m3_lc.py`, `b8m_lc.py`, `b8m_bounds.py`, `b8_alg.py`, `atoms_M`, `la.py` and B_chain 13.4's induction (B3_scope 16.4). A bound is valid at n for the code's formulas at that n: Lemma K's constants are written at n₀, and
  the check applies them at the n of each ball.
- Rows 2 to 6 and the tail (§3) are by hand. The sample of `tail` is not a proof.
- Arc mode, K = 4, box `uniq`. The full mode of Lemma J (B3_scope 17.1, θ_LC = 0.9907) is a different class and not
  covered. A tighter group at 15 would lower θ at 15 only by the 2.3 % excess.
- The class constants are doubles with 6 digits; the lemma's h of 16.1 is the unrounded `hyp` of `lip 15`.
- **G2** (double sector, σ at M = 3): B3_hyps 1 proves σ of the model, of the formal series and of the exact flow for real p,
  and B3_scope 17.6 proves the class σ-invariant and the box closed under p → p̄. With uniqueness for every n, the
  mirror of a fixed point is the fixed point of the same class, so Z is σ-symmetric for real p. **That closes G2's σ
  part.** Left: the contraction on the slit double sector (13.4's text, "estimates for p̄") has no run at M = 3; the
  check here is for the upper sector.
- **G4** (no second closure). A second program needs: its own majorant algebra for the five bands (b8_alg, ~230 lines);
  Lemma R and the L region (b8m_lc, ~870); the gains K_F, g_N, N_L (kernel_lc, planted constant-coefficient test);
  the secants without the shared `lipschitz` (dual numbers instead of η = 10⁻⁶); and its own atoms (b8m3_ref.py
  exists). Not written.

## Reproduce (from `solver/proof/`)

```
python3 lc3_uniq_check.py repro                      # theta 0.6701 (15), 0.1945 (20); 4 min; exit 0
python3 lc3_uniq_check.py factors                    # 16 s; exit 0
python3 lc3_uniq_check.py intervals --cache=C --procs=3 --out=all.json    # 30 min on 3 cores; exit 0
python3 lc3_uniq_check.py tail --cache=C             # exit 0 (needs the cache of the last group)
python3 lc3_uniq_check.py csv ../../data/lc3_uniq.csv all.json
```
