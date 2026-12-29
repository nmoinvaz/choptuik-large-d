# The first slopes of the growth dots from D = ∞ (#1326)

Status words as in [AGENTS.md](../AGENTS.md). L is a growing rate, m its dot (m = 0 the front, L = 2 at D = ∞; m ≥ 1
the pairs, with 0 ≤ Im L ≤ ω), e = 1/(D − 2), L = L₀ + a₁e + a₂e² + …. `solver/newmath/dot_slope.py` lists its commands
and CSVs in its docstring. D = ∞ states: `I1326-slopeproof-sprite/states/` of choptuik-large-d-raw2.

**Verdict.** The first slope of every growing rate follows from the D = ∞ solution alone, by first-order perturbation
with the background's own slope x₁ (*numerical evidence*, solutions 1 to 7). Against fits of solves, 38 of 40 slopes of
solutions 2 to 6 pass the bar; two of solution 5 miss by about 1%, so the comparison command exits 1. Solutions 7 and 8,
compared afterwards with solves that took no part, agree within 0.1%. The second order is computed by differences. The
series to second order do **not** say where the first pair meets: in e the three-term series has no zero, and in the
cone's x it puts the meeting at D 25.1, 34.8, 44.0, 52.9 instead of 19.2, 25.7, 32.3, 39.0.

![Seven growth rates of solution 7 in the plane of growth and swing. Gray paths worked out from infinite D run through the solved dots at D 682, 315 and 187 and pass beside those at D 128](../solver/newmath/dot_slope.svg)

Drawn by `solver/newmath/plot_dot_slope.py`.

## 1. The formula (*proved*, for a simple rate of the truncated system)

x = (Y, Z, ω) solves F(x, e) = 0, the equations of `conv_v.py` with c(0) = 1 and the phase row Re Y₍₀,₁₎ = 0. Both rows
are the same at every e: c(0) = 1 makes t the central proper time, and the phase row fixes the time origin. ω is an
unknown and moves with e. The modes solve (A(x, e) + L) v = 0 (`mode_finite.py`). At e = 0, with a left vector
ψ^H (A + L₀) = 0:

```math
F_x\,x_1=-F_e,\qquad a_1=-\frac{\psi^H A'\,v}{\psi^H v},\qquad A'=\partial_eA+\partial_xA\cdot x_1 .
```

Another phase row adds a multiple of ∂_θx to x₁, a shift of θ, which changes the pencil by a similarity and leaves a₁.
For the front, [FRONT_SLOPE.md](../proof/FRONT_SLOPE.md) 1 trades x₁ for ∂_eF by the shift symmetry; the pairs have no
such symmetry. F_e and A′ are five-point differences in e (step 10⁻⁴). Float64 is enough if the pencil's powers are
scaled by 1, not 0.6: at 0.6 the eigenvalue condition reaches 10¹³ and solutions 6 and 7 get wrong rates. The script
stops unless solution k lists k rates with the front first. The second order a₂ is not a perturbation formula: it is the
second difference of the eigenvalues on backgrounds solved again at e = ±h, ±2h (h = 5×10⁻⁴), so X₂ is never formed.

**Light cone.** x, the mean of 2(dφ/d ln r)² on the cone, uniform in ln r, is x₁e + x₂e² + …. The cone is u = e x_h(θ)²
with ωx_h′ = x_h − c, and x_h = 1 + es + O(e²) with ω₀s′ = s − Y₀²/4, all at u = 0. With Y₁ = ∂_eY at fixed u,

```math
x_1=\tfrac12\langle Y_0^2\rangle,\qquad
x_2=\Big\langle \tfrac12 sY_0^2+\tfrac18 Y_0^4+Y_0\,(\partial_uY_0+Y_1-Z_0)\Big\rangle,\qquad
\partial_uY_0=\tfrac12\big((2+\omega_0\partial_\theta)Z_0-\tfrac12Y_0^3\big).
```

## 2. The slopes (*numerical evidence*)

a₁ of every growing rate, from the D = ∞ solutions alone
([dot_slope.csv](../solver/newmath/dot_slope.csv), which also holds the sum with x₁ left out). ω₁ is the slope of the
background's ω.

| Solution | m = 0 | 1 | 2 | 3 | 4 | 5 | 6 | ω₁ |
|---|---|---|---|---|---|---|---|---|
| 1 | 3.032 | | | | | | | −24.123 |
| 2 | −0.473 | 1.434 − 26.136i | | | | | | −47.447 |
| 3 | −3.663 | −2.067 − 35.183i | 1.916 − 50.625i | | | | | −72.758 |
| 4 | −6.675 | −5.403 − 43.914i | −1.416 − 63.383i | 1.337 − 82.893i | | | | −99.811 |
| 5 | −9.568 | −8.607 − 52.435i | −4.510 − 75.766i | −2.460 − 99.767i | 0.306 − 122.289i | | | −128.438 |
| 6 | −12.375 | −11.703 − 60.803i | −7.426 − 87.872i | −5.946 − 116.301i | −3.991 − 143.094i | −1.149 − 148.296i | | −158.511 |
| 7 | −15.121 | −14.700 − 69.066i | −10.189 − 99.768i | −9.167 − 132.564i | −7.950 − 163.592i | −3.016 − 157.759i | −5.928 − 193.358i | −189.931 |

Two blocks (J, M) each: (60, 17) and (80, 21) for solutions 1 to 3, (80, 21) and (100, 25) for 4 to 7; solutions 1
and 2 stop at J = 70, their states' size. The blocks differ by at most 6×10⁻⁴ of a₁ up to solution 6 and by
1.2×10⁻³ for solution 7, so solution 7's slopes are good to about 0.1%. On (60, 17) solutions 4 and 5 were off by up
to 0.07.

## 3. Checks

`dot_slope.py check n2.txt --states=…`, solution 2 on the block (60, 17). Each `--mutate=` exits 1: `nox1` sets x₁ = 0,
`x1` scales it by 1.01, `sign` flips a₁, `explicit` drops the explicit e of the operator, `x2` drops Y₁ from x₂.

| Check | Result | Bar | Fails under |
|---|---|---|---|
| Rates 0 and 1 stay | \|a₁\| ≤ 6.4×10⁻¹⁰ | 10⁻³ | `nox1`, `x1`, `explicit` |
| Front against `front_slope.csv` | −0.472662 against −0.472663 | 5×10⁻⁴, relative | `nox1`, `x1`, `sign`, `explicit` |
| Every rate against backgrounds solved at e = ±h, ±2h | 4.4×10⁻⁷, relative | 10⁻⁶ | `nox1`, `x1`, `sign`, `explicit` |
| x₁ left out must miss | the pair's a₁ changes by 213% | over 2% | `nox1` |
| x₁ against stored states, extrapolated in e (unextrapolated: 1.6% at D 1468, 20% at D 97) | 3.0×10⁻⁵ from four | 2×10⁻⁴ | `x1` |
| x₂ of the cone against the same states | 1.9×10⁻⁵ | 10⁻³ | `x2` |

## 4. Against solves at finite D

[dot_slope_compare.csv](../solver/newmath/dot_slope_compare.csv), block B. The fits are those of
`chain_finite_powers.csv` for solutions 2 to 5 and of five solves at D 196 to 1626 for solution 6. A slope passes
within 0.1% or within the fit's own spread (3 against 4 terms, no bound).

| Solution | a₁ of the first pair, Im | Fit of solves | Difference |
|---|---|---|---|
| 2 | −26.136278 | −26.1286 | 2.9×10⁻⁴ |
| 3 | −35.183466 | −35.1819 | 4.5×10⁻⁵ |
| 4 | −43.914329 | −43.9074 | 1.6×10⁻⁴ |
| 5 | −52.435327 | −52.4568 | 4.1×10⁻⁴ |
| 6 | −60.803346 | −60.8119 | 1.4×10⁻⁴ |

- **38 of 40 slopes pass and 26 are within 0.1%.** All 11 of solution 6 and its ω₁ pass, within 6.7×10⁻⁴. The
  control `--mutate=nox1` (x₁ left out) puts 35 of 40 outside, exit 1.
- **Two miss, both of solution 5:** the front, −9.568 against −9.657 (spread 0.040), and the first pair's Re, −8.607
  against −8.699 (spread 0.074). The command exits 1 and the bar stays.
- **Likely cause, the solves.** The four-term fit gives the rate at D 2174 a weight of 2310. That rate's own change
  between solves is 1.8×10⁻⁵. Moving every rate by its change can move the fitted a₁ by 0.20 and 0.094 (column
  `solves_allow`). With a₁ held at the values here the rates fit to 2×10⁻⁵. Solution 5's blocks differ by 4.3×10⁻³.
- **Not blind.** The fits' values for the first pairs were known before the slopes were computed. The table was
  committed before the comparison (5e578085a); solutions 4 and 5 then moved to the larger blocks, by 4.3×10⁻³ at most.
- At D 196 the highest pair of solution 6 has met on the line Im L = ω = 4.67359 and split into 4.309531 and 4.309062.
  Its mean is used for Re, and its Im is left out there.

**Solutions 7 and 8, on solves that took no part.** `dot_slope_blind.py score` compares the slopes with four solves of
each solution at D 128, 187, 315 and 682 (`dot_slope_blind_solves.csv`, `mode_finite.py` on the block (120, 37), exact
rates 0 and 1 off by at most 2.1×10⁻⁵), which were made for another purpose. The bar is 0.2% of |a₁|, or the difference
between the fits with four and with three terms where that is larger. It was set after solution 7 was seen and before
solution 8 was. `--mutate=nox1` puts every slope outside it (exit 1).

| Solution | Block (J, M) of the slopes | Slopes inside the bar | Largest difference, of \|a₁\| |
|---|---|---|---|
| 7 | (100, 25) | 13 of 13 | 0.09% |
| 8 | (100, 25) | 14 of 15 | 0.23% |
| 8 | (90, 29) | 15 of 15 | 0.07% |

The miss on the smaller block is its truncation: its L₀ is up to 1.2×10⁻⁴ off, which counts 680 times at D 682. The
block (90, 29) comes from another stored state, with 41 harmonics (`I1326-dotslope-mm5/review/` of
choptuik-large-d-raw2).
## 5. Second order and the meeting

[dot_slope_second.csv](../solver/newmath/dot_slope_second.csv), block B. Its a₁ by differences agrees with §2 to
1.5×10⁻⁶. The two blocks differ by at most 3×10⁻³ of a₂ up to solution 6 and by 1.4×10⁻² for solution 7.

| Solution | a₂ of the front | a₂ of the first pair | First pair, Im: solves, free fit | a₁ held |
|---|---|---|---|---|
| 1 | −34.38 | | | |
| 2 | −116.59 | −8.96 + 273.74i | 269.8 | 272.82 |
| 3 | −200.61 | −17.39 + 491.26i | 487.9 | 487.78 |
| 4 | −286.10 | −24.52 + 766.61i | 759.3 | 764.97 |
| 5 | −373.19 | −32.18 + 1097.35i | 1112.7 | 1079.38 |
| 6 | −462.00 | −41.68 + 1482.19i | 1483.1 | 1468.51 |
| 7 | −553.75 | −53.36 + 1917.97i | | |

Against the solves ([dot_slope_compare2.csv](../solver/newmath/dot_slope_compare2.csv)):

- **Solutions 2 to 4.** With a₁ held at the values of §2, the solves give a₂ within 7.1×10⁻³ (front, ω and Im) and
  7.7×10⁻² (the small Re of the pairs), 16 of 18 inside that fit's 3-against-4-term spread. A free fit is off by up to
  3.4×10⁻² and 0.32. The held fit is not independent of a₁.
- **Solution 5.** The solves do not fix a₂: their own changes allow 169 for the front's.
- **Solution 6.** 11 of 12 are within the free fit's spread. The miss is m = 1, Re: −41.68 against −37.40 (spread
  0.68). The command exits 1.

**The meeting.** sq = (Im L)² of the first pair is −(half the gap)² below the meeting, so it is smooth there. One term
of its series is a constant. [dot_slope_meet.csv](../solver/newmath/dot_slope_meet.csv):

| Solution | Meeting of solves, D | e, 2 terms | e, 3 terms | x, 2 terms | x, 3 terms | (D − 2)/(−a₁/Im L₀) |
|---|---|---|---|---|---|---|
| 2 | 19.24 | 46.0 | none | 25.8 | 25.1 | 0.783 |
| 3 | 25.71 | 63.2 | none | 37.3 | 34.8 | 0.775 |
| 4 | 32.28 | 80.0 | none | 48.4 | 44.0 | 0.776 |
| 5 | 39.0 | 96.5 | none | 59.4 | 52.9 | 0.783 |

- Solution 5's meeting is from double-double rates (`finite_dd_meeting.py`, 38.95 to 39.03 over fit choices;
  [MODES_FINITE_D_DD.md](MODES_FINITE_D_DD.md)). Float64 rates on the stored states are wrong below about D 50 for
  solution 5: its two blocks disagree.
- **In e the series is of no use at the meeting.** For solution 2 its terms there are 1.41, −3.60, 4.49: they grow.
- **In x it converges better but not enough.** The third term is 0.03 to 0.13, yet the three-term sum at the meeting is
  −0.22 to −0.24, where sq is 0.
- **The lead 0.7794 is not explained.** It is the mean of four ratios, 0.775 to 0.783, whose ranges over the meeting
  fits do not all overlap (0.772 to 0.778 for solution 3, 0.782 to 0.784 for solution 5). So it is not one constant, and
  no cut of either series gives it. What is missing is the third and higher orders, or a variable in which sq is closer
  to a polynomial.

## 6. Not done

- No perturbation formula at second order, and no order above two.
- Solution 8 has no a₂, and solutions 9 and 10 were not run.
- Solution 5's two misses are not settled. Solves at larger D than 2174, or tighter ones, would settle them.
