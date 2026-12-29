# The first slopes of the growth dots from D = ∞ (#1326)

Status words as in [AGENTS.md](../AGENTS.md). L is a growing rate, m the number of its dot (m = 0 the front, L = 2 at
D = ∞; m ≥ 1 the pairs, taken with 0 ≤ Im L ≤ ω), e = 1/(D − 2), L = L₀ + a₁e + a₂e² + …. Code:
`solver/newmath/dot_slope.py`; its docstring lists every command and the CSV each writes. States: folder
`I1326-slopeproof-sprite/states/` of choptuik-large-d-raw2 for D = ∞.

**Verdict.** VERDICT

## 1. The formula (*proved*, for a simple rate of the truncated system)

x = (Y, Z, ω) solves F(x, e) = 0, the equations of `conv_v.py` with c(0) = 1 and the phase row Re Y₍₀,₁₎ = 0. Both rows
are the same at every e: c(0) = 1 makes t the central proper time, and the phase row fixes the time origin. ω is an
unknown and moves with e. The modes solve (A(x, e) + L) v = 0 (`mode_finite.py`). At e = 0, with a left vector
ψ^H (A + L₀) = 0:

```math
F_x\,x_1=-F_e,\qquad a_1=-\frac{\psi^H A'\,v}{\psi^H v},\qquad A'=\partial_eA+\partial_xA\cdot x_1 .
```

- Another phase row adds a multiple of ∂_θx to x₁. That is a shift of θ, the pencil changes by a similarity, and a₁
  does not change.
- For the front, [FRONT_SLOPE.md](../proof/FRONT_SLOPE.md) 1 trades x₁ for ∂_eF by the shift symmetry. The pairs have no
  such symmetry, so x₁ enters.
- F_e and A′ are five-point differences in e at the fixed D = ∞ solution (step 10⁻⁴).
- Float64 is enough, with one change: the powers in the pencil are scaled by 1, not 0.6. The scaling is a similarity, so
  it moves only the rounding. At 0.6 the eigenvalue condition reaches 10¹³ and the plain eigenvalue solve lists wrong
  rates for solutions 6 and 7. The refined rates and a₁ are the same at 0.6, 0.85 and 1 to the digits printed.
- The script stops unless solution k lists k rates with the front first.

The second order a₂ is not a perturbation formula. It is the second difference of the eigenvalues on backgrounds solved
again at e = ±h, ±2h (h = 5×10⁻⁴), so X₂ is never formed.

**Light cone.** x = the mean of 2(dφ/d ln r)² on the cone, uniform in ln r, is x₁e + x₂e² + …. The cone is
u = e x_h(θ)² with ωx_h′ = x_h − c, and x_h = 1 + es + O(e²) with ω₀s′ = s − Y₀²/4, all at u = 0. Then

```math
x_1=\tfrac12\langle Y_0^2\rangle,\qquad
x_2=\Big\langle \tfrac12 sY_0^2+\tfrac18 Y_0^4+Y_0\,(\partial_uY_0+Y_1-Z_0)\Big\rangle,\qquad
\partial_uY_0=\tfrac12\big((2+\omega_0\partial_\theta)Z_0-\tfrac12Y_0^3\big),
```

with Y₁ = ∂_eY at fixed u, from x₁.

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
| x₁ against stored states at D 96.8 to 1468, extrapolated in e | 3.0×10⁻⁵ from four | 2×10⁻⁴ | `x1` |
| x₂ of the cone against the same states | 1.9×10⁻⁵ | 10⁻³ | `x2` |

Before extrapolation (x(D) − x(∞))/e misses x₁ by 1.6% at D 1468 and 20% at D 97: the error falls like e.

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

- **38 of 40 slopes pass and 26 are within 0.1%.** All 11 of solution 6 and its ω₁ pass, within 6.7×10⁻⁴.
- **Two miss, both of solution 5:** the front, −9.568 against −9.657 (spread 0.040), and the first pair's Re, −8.607
  against −8.699 (spread 0.074). The command exits 1 and the bar stays.
- **Likely cause, the solves.** The four-term fit gives the rate at D 2174 a weight of 2310. That rate's own change
  between solves is 1.8×10⁻⁵. Moving every rate by its change can move the fitted a₁ by 0.20 and 0.094 (column
  `solves_allow`). With a₁ held at the values here the rates fit to 2×10⁻⁵. The blocks differ by 4×10⁻³ at most.
- **The control** `--mutate=nox1` (x₁ left out) puts 35 of 40 outside, exit 1.
- **Not blind.** The fits' values for the first pairs were known before the slopes were computed. The table was
  committed before the comparison (5e578085a); solutions 4 and 5 then moved to the larger blocks, by 4×10⁻³ at most.
- At D 196 the highest pair of solution 6 has met on the line Im L = ω = 4.67359 and split into 4.309531 and 4.309062.
  Its mean is used for Re, and its Im is left out there.

## 5. Second order and the meeting

SECOND

## 6. Not done

NOTDONE
