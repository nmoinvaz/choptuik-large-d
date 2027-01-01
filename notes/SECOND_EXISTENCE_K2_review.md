# SECOND_EXISTENCE_K2_review: an independent review of K₂ in the closing test of the existence proof for solution 2 (#1326)

K₂ is the Lipschitz constant of DF on the ball of the Newton–Kantorovich step,
[SECOND_EXISTENCE_PROOF_STEPS.md](SECOND_EXISTENCE_PROOF_STEPS.md) §7 and §8. The closing test is 4 S² K₂ ε ≤ 1.
The code is `solver/rt/k2_review.py` (float64 unless said). Logs: raw-data repository `choptuik-large-d-raw2`, folder
`I1326-k2rev-dh370`. Every number below is in a log there.

## 1. Verdict

| question | answer | status |
|---|---|---|
| Is a term of D²F missing in §7? | No. Every term of the hand derivation is in §7's K₂ (table in 2). | *checked symbolically* (toy flow against finite differences, five planted errors exit 1) |
| Does the step from the orbit to the ball change b, c_T, x̄_tt? | Not by any amount that matters: the profiles rise by at most 1.4×10⁻¹³ (280 groups) and 3.0×10⁻¹² (140) of their value at r = 2 S ε, against the 10⁻⁶ by which b is inflated. Margin 7.0×10⁶ and 3.4×10⁵. | *numerical evidence* (float64 flow, no rounding bounds) |
| Where could a gap hide? | In L: it is measured on E_η\* and c_T needs it on E_η_m. Extrapolated to E_η_m it grows by 7.0% (280 groups) and 17.0% (140). The product 4 S² K₂ ε would go from 0.360 to 0.385 (280) and from 2.12 to 2.46 (140). | *numerical evidence*; the argument that no extra growth arises is *conditional* (3) |
| Is the closing test met at 280 groups with b of the chain u2? | 0.360 with float64 S, **5.76 with S plus the rounding margin of its sums** (the margin is first order and does not enclose). | *numerical evidence* |
| What would an enclosure of L cost? | About 7 min in ball arithmetic for the worst group of 280, about 32 CPU h for all groups, and about 3 h to write. Not done (3). | estimate |

The review finds no error in §7. It finds the closing product at 280 groups resting on three numbers that are not
enclosures: S (and its margin, which alone breaks the test), L and ε through L.

## 2. The map and the terms of D²F

### 2.1 The derivation, written before §7 was read again

I had read §7 and §7.2 in the review of b, so the derivation is not blind to §7's statement. It starts from the map of
EXISTENCE_CONE.md §4 only (`out-k2rev/hand_before_reading_7.md` in the raw folder). With F_(i+1) = Φ_i(x_i) − x_(i+1),
F₀ = JΦ_τ(x_(G−1)) − x₀ with τ = τ̄ + (T − T̄), F_ψ = ψ(x₀) − ψ(x̄₀), and dΦ_t/dt = f(Φ_t), f(y) = ∂_s((1−s)y) + N(y):

```math
D^2F_{i+1}[y,y'] = D^2\Phi_i(x_i)[y_i,y_i'],\qquad
D^2F_0[(y,\theta),(y',\theta')] = J\left(D^2\Phi_\tau[y_{G-1},y'_{G-1}] + Df\,D\Phi\,y_{G-1}\,\theta' + Df\,D\Phi\,y'_{G-1}\,\theta + Df\,f\,\theta\theta'\right)
```

and D²F_ψ = 0. Here Df and f are taken at Φ_τ(x_(G−1)). The max norm on X^G × ℝ makes K₂ the largest row:
K₂ = max(max_(i<G−1) K_i, K_(G−1) + 2 C_c + C_d), where K_i = 2L/ρ, C_c bounds ‖Df DΦ‖ and C_d bounds ‖Df f‖.

### 2.2 Term by term against §7

| term of D²F | in the derivation | in §7 | same? |
|---|---|---|---|
| D²Φ_i, rows i + 1 | 2L/ρ (Schwarz on the ball, Lρ the change of Φ) | 2L/ρ | yes |
| D²Φ_τ, row 0 | 2L/ρ | 2L/ρ | yes |
| Df DΦ y θ′ | C_c = c_T L | first bullet, δT · D_xΦ_t h | yes |
| Df DΦ y′ θ | C_c = c_T L | second bullet, δT′ · [f(Φ(x)) − f(Φ(x̄))] | yes |
| Df f θθ′ | C_d ≈ x̄_tt, X₂ = 2.29×10⁴ | third term δT δT′ x̄_tt | yes |
| ψ, J, −x_(i+1) | linear, 0 | not a term | yes |

Three differences of reading, none of which matters:

1. §7 adds the rows where the max norm asks for the largest. The sum is an upper bound.
2. The flow for τ = τ̄ + δT goes past the end of the last group by δT ≤ r ≈ 4×10⁻¹⁹. The profiles of the orbit are
   defined per part of the group, so they would have to be continued by that much. The continuation is needed and is not
   stated.
3. X₂ is the value of x̄_tt along the orbit, and the ball changes it. The change is of the order c_T² L r = 11.6
   (280 groups, c_T = 6.71×10⁷, r = 3.9×10⁻¹⁹) against X₂ = 2.29×10⁴, plus a term with D²N that I did not bound.
   X₂ may grow by a factor of 6.9×10⁷ (280 groups) before the product reaches 1, so the missing bound does not matter.

`k2_review.py toy` checks the structure on a five-mode quadratic flow, G = 3 groups of length 0.3 and an unknown final
time. It assembles D²F from the first and second variational flows and compares it with Richardson central differences
of DF along the map. Worst relative difference 2.75×10⁻¹⁰ against the threshold 10⁻⁸.

| mutation | what it removes | exit |
|---|---|---|
| none | | 0 |
| `dropc` | one mixed term | 1 |
| `dropd` | the T–T term | 1 |
| `signc` | sign of a mixed term | 1 |
| `dropb` | D²Φ of the last group | 1 |
| `noj` | the J on the T terms | 1 |

## 3. The tube: from the orbit to the ball

### 3.1 What b, x̄_tt, c_T and L are on the ball

The tube is the sup-norm profile ρ on the sets ξE of `cone_ball.py` (ξ ≤ 1 on 400 cells, E the ellipse of η_a = 0.22;
the transport uses η\*). The unknowns live in ℓ¹_η\* ⊂ sup on E_η\*, so a ball in the norm of the proof is inside the
ball of `cone_ball`. The direction of the inclusion is right, and no conversion enlarges the radius.

`cone_ball` takes the largest differences d(x) of the 23 coefficient functions that a data difference of size ρ causes
and raises every profile by 2 r d/ρ (`raise_by`); the flow is linear and monotone in the data, so this is the raise of a
ball of radius r. b is computed on the profiles inflated by 1 + 10⁻⁶ (`cone_tail.run`), and B̄ is a chain of sums,
products and Volterra solves of nonnegative numbers, so it is monotone in every profile. Hence on the ball

```math
b_{\rm ball} \le b_{\rm enc}\quad\text{if every profile rises by at most } 10^{-6}\text{ of its value}.
```

The Lipschitz constant on the ball is K₂ = 2L_ball/ρ + 2 (c_D + b_ball c_conv) L_ball + C_d,ball. With the radius r = 2
S ε:

| groups | ρ | r = 2 S ε | largest raise at r | group | margin to 10⁻⁶ |
|---|---|---|---|---|---|
| 140 | 5.623×10⁻⁷ | 1.768×10⁻¹⁸ | 2.982×10⁻¹² | 3 | 3.35×10⁵ |
| 280 | 3.162×10⁻⁶ | 3.913×10⁻¹⁹ | 1.436×10⁻¹³ | 6 | 6.97×10⁶ |

The raise at r = ρ is 1.26 (mutation `bigball`, exit 1). L of the run agrees with `data/exist2_ball.csv` to 3.7×10⁻⁵
(280 groups) and 2.9×10⁻⁵ (140) (`prof99`, profiles times 0.99, moves it by 12% and exits 1). The radius r is so far
below ρ that the Schwarz factor 1/(1 − r/ρ) is 1 + 10⁻¹³.

The constant b_ball ≤ b_enc is therefore enclosed as far as b_enc is, *conditional* on the ray reading of Lemma 2 and 3
(§7.1). The margin is not a rigorous one: the raise is measured in float64 by the comparison flow of `cone_ball`, which
has no rounding bounds. It is 10⁵ to 10⁷ times smaller than the inflation, and that is the room for the rounding.

### 3.2 Where a gap could hide: the output norm

c_conv converts sup on E_η_m into ℓ¹_η\*, and c_D and the derivative through Cauchy use sup on E_η_m. So L is needed as
the norm from sup on E_η\* (the data) to sup on E_η_m (the output). `cone_ball` measures it on ξ ≤ 1 of E_η\* (§7).

E_η_m is outside the family ξE_η\* for ξ ≤ 1. The gauge of E_η_m in dilations about 0 is

| groups | η_m − η\* | ξ_m − 1 | d ln P / dξ at ξ = 1 | L_m / L by extrapolation | product 4 S² K₂ ε with it |
|---|---|---|---|---|---|
| 140 | 1.327×10⁻³ | 6.858×10⁻³ | 22.87 | 1.170 | 2.455 |
| 280 | 6.637×10⁻⁴ | 3.429×10⁻³ | 19.69 | 1.070 | 0.385 |

The gauge is larger than the real-axis estimate suggests: the ellipse is flat near its top, and the dilation about 0 has
to cover the gap of η in the direction of the normal (ξ_m − 1 is 3.4×10⁻³, not 9×10⁻⁵). The extrapolation uses the local
slope of ln P at ξ = 1 and is not a bound.

An argument that L on E_η_m is no larger than L at ξ = 1 (*conditional*, not checked): the back-characteristics contract
toward the focus s = 1, so the sets E_η(t) of the time schedule of `cone_tail.schedule` grow and the back-characteristic
of the boundary of E_η(t) lies strictly inside E_η(t − dt). The profile P on the boundary of the growing ellipse is then
bounded by P at a smaller ξ of the earlier set. P is monotone in ξ, so P of the growing gauge is at most P of the fixed
gauge at ξ = 1, and the coefficient profiles on ξE_η(t) ⊂ ξE_η_a are those already used. Where this would be wrong is
the operators A and V of `Bbar`, which use sets of η_a; that part is untested. Until the flow is run on the
time-dependent sets, L on E_η_m is an extrapolation, with +7.0% (+17.0%) as the size of what it could add.

### 3.3 Enclosing L: what it would cost

What the flow of `cone_ball` is not, and what a rigorous flow needs:

| ingredient | `cone_ball` | rigorous version |
|---|---|---|
| grid | fixed, transport read by interpolation in ln P | carried with the transport, no interpolation (as `cone_tail.run`) |
| rounding | none | every step rounded upward |
| time step | RK2 | enclosure of each step by trial, first order |
| the recorded differences | maximum over steps on the fixed grid | maximum over steps, resampled to a common grid by the least upper cell |

Two tests with the float code (`k2_review.py lout`, `lcarry`):

| variant, group 274 of 280 | L | against cone_ball |
|---|---|---|
| cone_ball, 6 steps per part, interpolated | 6.569×10³ | |
| same, 12 and 24 steps | 6.596×10³, 6.601×10³ | +0.41%, +0.50% |
| fixed grid, transport read at the upper neighbor, 6, 12, 24 steps | 9.814×10³, 1.668×10⁴, 8.545×10⁴ | +49%, +154%, +1201%; closes at 6 only |
| carried grid, 6 steps per part | 7.090×10³ | +7.9% |
| carried grid, 10 steps | 6.243×10³ | −5.0% |
| carried grid, 20, 40, 80 steps | 5.725×10³, 5.495×10³, 5.386×10³ | −12.8%, −16.3%, −18.0% |

So the direct outward rounding of the fixed grid does not work: its numerical diffusion is the reason L grows with the
number of steps, and the ball stops closing. The carried grid converges downward like O(h) to about 5.3×10³, and with
the 10 steps per part of `cone_tail.run` it is 5.0% below the value used in the closing test. Over all groups at 10
steps:

| groups | largest L, carried grid, 10 steps | against cone_ball | 20 steps | against cone_ball |
|---|---|---|---|---|
| 280 | 6.243×10³ (group 274) | −4.96% | 5.725×10³ | −12.85% |
| 140 | 3.650×10⁴ (group 137) | −4.63% | 3.230×10⁴ | −15.62% |

So an enclosure by the scheme of `cone_tail.run` would not raise L above the float value used; the closing test does not
depend on a loose scheme. The control `lcarry --mutate=once` (raise by the differences and not twice them) does not
close and exits 1.

Cost of the enclosure in ball arithmetic. One part of the chain u2 in ball arithmetic (15 links, about 1800 cells, 200
bits) takes 2.3 s (`u2_review.py balls --parts 506`, 2.3 s on one process). A step of the flow needs about 4 evaluations
of B̄ (the first, two or more trials, the last) and the pass that records the differences one more, each pass having 10
steps per part:

| | evaluations | time at 2.3 s each |
|---|---|---|
| worst group of 280 (2 parts), two passes | about 180 | 7 min |
| worst group of 140 (4 parts) | about 360 | 14 min |
| all 280 groups | about 5×10⁴ | 32 CPU h (6.5 h on 5 processes) |

The run for the worst group fits in the hour. The code does not: it needs B̄ and the differences of the chain in balls,
the raise with the division by χ in balls, the resampling on the monotone grid, the schedule of ellipses for E_η_m, and
a closing check on each pass; I estimate 3 h of writing and review. **I did not do it.** The maximum over groups also
needs all groups unless L is shown to be largest at the end (it is, in the float run: groups 274 and 137, the last but a
few). S is also not enclosed (4.1).

## 4. Each factor of 4 S² K₂ ε

### 4.1 The list

K₂ = 2L/ρ + 2 c_T L + X₂, c_T = c_D + b c_conv, b = b_u2 = 1.5356×10⁴. The multiplier is the factor by which one
number alone can grow before the product reaches 1 (280 groups, S = 5.199×10⁵, ε = 3.763×10⁻²⁵, K₂ = 8.855×10¹¹, allowed
K₂ = 2.458×10¹², product 0.360). The constants are those of the matrix note, typed in `k2_review.py`.

| factor | value | status | multiplier to 1 (280 groups) | at 140 groups |
|---|---|---|---|---|
| S | 5.199×10⁵ | computed in float64, no enclosure; its rounding margin is a first-order sum and gives 2.079×10⁶ | 1.666 | 0.687 |
| ε | 3.763×10⁻²⁵ | estimate: the residual of the certified orbit (ball arithmetic) times the group length times L | 2.776 | 0.472 |
| L | 6.569×10³ | estimate: float64 `cone_ball` on E_η\*, not on E_η_m | 2.776 | 0.472 |
| ρ (in 2L/ρ only) | 3.162×10⁻⁶ | estimate | 0.0026 | none |
| c_D | 2.075×10⁷ | computed, float64, closed-form tail of the sums | 6.767 | none |
| c_conv | 3.017×10³ | computed, closed form | 3.583 | 0.316 |
| b | 1.5356×10⁴ | enclosed at the stored orbit (chain u2), conditional on the ray reading; not over the ball (3.1) | 3.583 | 0.316 |
| X₂ | 2.29×10⁴ | enclosed at the stored orbit, not over the ball | 6.9×10⁷ | none |

("None": at 140 groups the product is already 2.117 and stays above 1 with that term at 0.) With the same b the product
is

| case | product |
|---|---|
| 280 groups, S float64 | 0.360 |
| 280 groups, with L on E_η_m by the extrapolation (×1.070) | 0.385 |
| 280 groups, S plus the rounding margin of its sums | 5.76 |
| 140 groups, S float64 | 2.117 |

The product at 280 groups depends on which S and ε go in (`factors`):

| S | ε | 4 S² K₂ ε |
|---|---|---|
| 5.1×10⁵ | 3.0×10⁻²⁵ | 0.2764 |
| 4.556×10⁵ | 3.763×10⁻²⁵ | 0.2767 |
| 5.199×10⁵ (matrix run) | 3.763×10⁻²⁵ | 0.3603 |

The note's closing table gives the allowed over the total K₂ as 3.62 at 280 groups (0.276) and 0.47 at 140. The later
pair gives 2.78 (0.360) at 280 groups. The matrix run's pair is the later one.

### 4.2 Reading the list

- The test is met at 280 groups by a factor of 2.8 in K₂ or 1.67 in S. The factor in S is the smallest: S float64 is
  computed from sums whose margin is 4 times S, and the test passes only if the true S is below 1.67 times the float
  sum.
- L on E_η_m, if it were 17% or 7% larger, is within the room at 280 groups and not at 140.
- The terms that the review set out to check (the tube, x̄_tt, the missing terms) are 10⁵ to 10⁷ away from mattering.
  The numbers that matter are S, ε and L.

## 5. Controls

| command | mutation | what it does | exit |
|---|---|---|---|
| `toy` | none | | 0 |
| `toy` | `dropc`, `dropd`, `signc`, `dropb`, `noj` | see 2.2 | 1 each |
| `tube` | none | | 0 |
| `tube` | `bigball` | r = ρ | 1 |
| `tube` | `prof99` | profiles times 0.99 | 1 |
| `lout` | none | | 0 |
| `lout` | `inward` | transport read at the lower neighbor | 1 |
| `lcarry` | none | | 0 |
| `lcarry` | `once` | raise by the differences, not twice | 1 |
| `factors` | none | | 0 |
| `factors` | `bigS`, `noT`, `nomargin`, `no277` | S × 2, K₂ without the T part, S plus margin replaced by S, 0.277 replaced by 0.5 | 1 each |

## 6. What is not done, and what the notes say wrongly

1. L on E_η_m is not enclosed, and not even computed in float64: it is extrapolated (3.2). The enclosure costs 7 min for
   the worst group and 3 h of writing (3.3).
2. The time-dependent ellipse argument (3.2) is not checked.
3. S and its margin (4.1) are not reviewed here; the margin breaks the test by a factor 5.8 in the product.
4. The profiles of the ball were taken from the float64 orbit (`float_profiles`), as `cone_ball` does, and not from the
   certified ones.
5. The closing ratios 0.277 (S = 4.556×10⁵, ε = 3.763×10⁻²⁵) and 0.360 (S = 5.199×10⁵, ε = 3.763×10⁻²⁵) are both in the
   notes, and the note should say which of them it quotes.

## 7. Forecast and score

The forecast was written at 18:17 UTC on 2027-01-01, before any run (raw folder, `forecast.md`).

| # | forecast | result | score |
|---|---|---|---|
| 1 | no term missing; the note adds rows where the max norm asks for the largest; a toy flow confirms it (75%) | as forecast (2.2) | right |
| 2 | margin of the tube raise to the inflation at least 10⁶ (70%) | 7.0×10⁶ at 280 groups, 3.4×10⁵ at 140 | right at 280, wrong at 140 |
| 4 | a real gap between ℓ¹_η\* and the sup norm of the ball (60%) | the inclusion goes the right way (3.1); the open end is the output norm (3.2) | wrong |
| 5 | L on E_η_m is 1.2 to 5 times L on E_η\*; the closing ratio goes to 0.3 to 1.8 | 1.070 and 1.170 by extrapolation; the ratio goes to 0.385 (280) | wrong on the size, right that the ratio stays below 1 |
| 5 | the worst group enclosed in under an hour (50%) | the run is 7 min, the code 3 h of writing | half right |
| 6 | S, ε, K₂ float64, not enclosed; b enclosed | as forecast, and S plus its margin alone breaks the test (5.76) | right, with one result not forecast |

The gauge of E_η_m in dilations is ξ_m − 1 = 3.4×10⁻³, not the 10⁻⁴ that the real axis gives; I had that wrong until the
run.

## 8. Status

The formula for K₂: *checked symbolically* on a toy flow (no term of D²F is missing). The orbit-to-ball step: *numerical
evidence* (float64), with a margin of 3.4×10⁵ to 7.0×10⁶. L on E_η_m: *numerical evidence*, extrapolated, *conditional*
on the schedule argument. The closing product at 280 groups, 0.360 with S in float64: *numerical evidence*; with S plus
its rounding margin, 5.76: the test is not met. No sentence here says the existence is proved.
