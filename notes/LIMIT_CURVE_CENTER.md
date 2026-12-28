# The first correction of the echoing wave's center, and what it does to the period law (#1326)

**Verdict.** The center's equations are derived through order 1/ω² as an explicit pair for y and c in (S, θ), and
checked on 8 stored states. The only free input is the data y(0, θ). With the data taken as the closed form (nothing
fitted), the correction of C² for S ≥ 0 matches the numbers that existed (−1.1, −0.5, −0.4% at S = 0.02) to 3%, and 5
states at D = ∞ and 3 at finite D to 0.06 in units of ω⁻² out to S = 3, where the correction reaches 0.77 (*checked
symbolically*, *numerical evidence*). The odd drift of c, of order 1/ω, is derived as well. The law improves only in
part: all 32 rows with ν ≤ 0.17 get closer (k/n ≤ 0.15: 0.470% → 0.357%) and the phase gaps of the 16 states fall from
0.033 to 0.014 turns, but the rows with ν > 0.17 (k/n above 0.15, ω below 4) get worse (0.84% → 2.54%), the size gaps
barely move, and 27 rows (25 above k/n 0.4) have no corrected period. **Not derived:** the O(1/ω²) shape of the data
(with the true C²(S) of a state the same integrals leave a phase gap of 0.002 to 0.003 turns at three of four states, so
this free function is the rest of the phase gap), the center at S < 0 (it is not a small correction near the zigzag),
and the amplitude at order ω⁰. In the blind test at solutions 30 to 50 the corrected law is worse at all four periods
solved so far. At D = ∞ the correction moves a_k by +0.10 to +0.34 and b by 0.

Code: `solver/inner_conv/limit_center.py` (`derive`, `check`, `hier`, `compare`, `zigzag`, `law ...`; its docstring
names each CSV and the command that writes it). States of the checks: solutions 8, 12, 16 (`I1326-law-mm5`,
`law_states.tar.xz`: t3/n8_M41.txt, jt/n12.txt, jt/n16.txt), 24 and 47 (`I1326-law2-mm5/states/n18_24.tar.xz`,
`n43_47.tar.xz`: up/n24_M65.txt, up/n47_M65.txt) at D = ∞, and the 16 finite-D states of the task before this one
(outside the repository).

## 1. The equations (derived)

With ε = 1/ω, ν = ω²/n, T = S∂_S, Y = ωy, Z = ω²z, E = ω²·ee, the equations of `series_state_check.py` are exactly

- (1 + νε²(2T+1)) (cz) = y_θ + ε(2T+1) y,  (cy)_S = z_θ + ε(2T+2) z,  c_S = c·ee,
- (1 + e₁(2T+2)) ee = p + 2S e₁ ee (p − ee), p = ½(y² + 2νε²S z²), e₁ = νε²/(1 − νε²).

Replacing each S-derivative on the right by the equations themselves, order by order, gives (`derive`, sympy) y_S = P₀ +
εP₁ + ε²P₂ and c_S = ½cy² + ε²νQ, in y, c and their θ-derivatives up to the fourth. P₀ = (y_θ/c)_θ/c − y³/2 is curve
shortening; P₁ has y_θθθ with the factor 4S/c⁴; Q at S = 0 is −c y². Group A is the ε(2T+1), ε(2T+2) terms (P₁, P₂
without ν); group B is the νε² terms (Q and the ν part of P₂). Writing y = y₀ + εy₁ + ε²y₂, the same for c: y₀, c₀ are
even in θ, y₁, c₁ odd, y₂, c₂ even, so ⟨c⟩ changes at order ε² only. At S = 0 the slope is C²′(0) = ⟨y²⟩(n−1)/(n+1),
exact: b(0) = −2 below.

| check | result |
|---|---|
| the four exact equations on 8 states | 3.5×10⁻¹⁰ (bar 10⁻⁸) |
| `derive` rebuilds the block; `--mutate=dA` (no A), `dB` (no B) | 4×10⁻¹⁵; 82 and 23, exit 1 |
| evolve from a state's own data at S = 0, error of ⟨c⟩ at S = 0.05, 5 states at D = ∞, ω 5.8 to 11.1: against ε | order 0 ε^1.71, order 2 ε^4.37 |
| the same at D 152, 302, 402, order 2 over order 0 | at most 0.00 (1.0×10⁻⁶ against 8.2×10⁻⁴ at D 152) |
| odd drift of c at θ = 0.7: ε c₁ against 8 states, S = 0.05 and 0.12 | misses up to 0.006 where the drift is 0.006 to 0.027 |
| `--mutate=p1`, `p2`, `nu`, `A`, `B` of `check` | each exit 1 |

The residual of the limit alone is O(1/ω), not O(1/ω²): the 1/ω terms are even in θ where the leading ones are odd, and
y₁, c₁ absorb them without changing ⟨c⟩. The drift check misses by up to 0.006 because the state's own data at S = 0 has
an odd part of 0.1% (y₀ is even about its maximum to that level), which the hierarchy does not have. The order-2
evolution is only usable to S ≈ 0.3: its ε²S²μ⁴ terms grow for high harmonics, so `check` cuts them (0.15/(εS)). `hier`
avoids this: the hierarchy has the fourth-derivative terms only on y₀. It is still an expansion in ε S times the tail's
decay rate, so it is held at S = 3 (θ₀ = 0.045: a = −0.745 at S = 3 and 4, −0.50 at 6, −0.09 at 8).

## 2. What is free

Not a shift of S₀ and the scale from the zigzag. The equations are well posed forward from S = 0 given one even function
y(0, θ): c(0) = 1 is built in, and θ₀ is defined by ⟨y₀²⟩ = G′(θ₀), so the slope cannot shift. The data used is
limit_curve's closed form (a pendulum φ″ = −B sinh 2φ), for which the hierarchy's C₀² equals the closed form to 10⁻¹².
From the zigzag forward the correction is singular: (C²_state − closed) ω² at D = ∞ (solution 24) is 0.0025 at S =
−0.1S₀, 0.036 at −0.3S₀, 0.18 at −0.5S₀ and 0.74 at −0.7S₀ (`limit_center_zigzag.csv`), so a shift of S₀ would have to
grow from 0.0007 to 0.13 ω⁻². Starting the hierarchy at S = −0.1, −0.2, −0.3S₀ from the closed form with no correction
(`law start`, slope matched again) gives a(0.02) = +0.09, +0.37, +1.12 against +0.033 from S = 0 and +0.028 in the
state: it does not approach the state. The states' series reach only about −0.75S₀.

The data's own shape is not the closed form: harmonics 3 to 15 of y(0, θ) of solution 47 deviate by +2.5 to +10.5 ω⁻²
(relative), growing about linearly in μ (the nearest singularity is 0.7ω⁻² closer to the real axis), and a fit with a
new θ₀ and a scale leaves 15 to 50% of the deviation. That function is not derived.

## 3. Forecast and comparison

(C² − closed)/(closed − 1) ω², closed from θ₀ of ⟨y²⟩ at S = 0; state against hierarchy
(`data/limit_center_compare.csv`).

| state | S = 0.02 | 0.05 | 0.12 | 0.3 | 1 | 3 |
|---|---|---|---|---|---|---|
| D 152, ω 4.96 | −0.268 / −0.262 | −0.213 / −0.198 | −0.155 / −0.129 | −0.140 / −0.104 | −0.244 / −0.197 | −0.408 / −0.359 |
| D 302, ω 5.87 | −0.181 / −0.176 | −0.136 / −0.124 | −0.093 / −0.072 | −0.110 / −0.078 | −0.302 / −0.262 | −0.550 / −0.525 |
| D 402, ω 6.54 | −0.168 / −0.161 | −0.125 / −0.111 | −0.087 / −0.063 | −0.108 / −0.073 | −0.299 / −0.253 | −0.552 / −0.511 |
| D = ∞, ω 5.84 | +0.031 / +0.033 | +0.058 / +0.064 | +0.071 / +0.082 | −0.016 / +0.003 | −0.431 / −0.412 | −0.748 / −0.827 |
| D = ∞, ω 8.53 | +0.028 / +0.033 | +0.050 / +0.060 | +0.054 / +0.073 | −0.032 / −0.002 | −0.383 / −0.345 | −0.765 / −0.747 |
| D = ∞, ω 11.15 | +0.025 / +0.032 | +0.044 / +0.059 | +0.043 / +0.070 | −0.043 / −0.003 | −0.375 / −0.322 | −0.763 / −0.709 |

Relative change of C² − 1 at S = 0.02, hierarchy against the task's numbers: −1.06% (−1.09% in the state at D 152),
−0.51% (−0.53% at D 302), −0.38% (−0.39% at D 402): within 4% of the correction. Five states at D = ∞ (ω 5.8 to 11.1)
agree to ≤ 0.06 (8% of the largest correction); at S ≤ 0.12 the miss is up to 0.027 against 0.043 to 0.071, more than a
third of the local value at ω 11 (the free data shape grows as θ₀ falls). *Numerical evidence.* The hierarchy was run
once for the forecast (`forecast.md`); the comparison with the task's three numbers was made after reading them, with
nothing tuned.

## 4. The two conditions

Both integrals of `limit_next.py` are taken exactly on the real θ axis with the corrected curve G_c = G₀ + (G − G₀)(1 +
r(S)), r = a(S)/ω² + b(S)/n for S > 0 and 0 below: principal values, and −iπ times the residues at the center (−1/(2ν),
independent of r: C(0) = 1) and at the cone (1/(ν(2 − νG_c′))). The cone is found again for each r, so there are no
double poles. Checks: with r = 0 the result equals `limit_next.balance` to 7×10⁻⁹; for an analytic r the path above the
poles gives the same to 3×10⁻⁹; at 0.01 and 0.02 of the amplitude the change per unit amplitude is the same to 3×10⁻⁴,
and the full step is 1% nonlinear.

The phase depends on r only through C²′ at the cone: at D = ∞ it is unchanged (b: 0.0000 turns), and at finite D it is
very sensitive, because the cone term is n/2·q/(1−q): the hierarchy and the state's C² differ by 5 to 25% of the
correction at S = 0.12, and the phase change is −0.041 turns with one and −0.081 with the other at D 152.
`data/limit_center_delta.csv` gives the change of the size and the phase as functions of (θ₀, ν) at order ω⁰, groups A
and B apart (Richardson from ω = 40, 80). At θ₀ = 0.02, ν = 0.1: size +0.85 (A), −0.42 (B), +0.44 together; phase
+0.060, −0.076, −0.016 turns. A and B nearly cancel, so the sum is as sure as the 10% of each part that the free data
shape moves. A is not the same at D = ∞ as at finite D at one ω: the finite-D state has another θ₀, and a(S; θ₀) changes
by 42% from θ₀ = 0.03 to 0.07 at S = 1.

## 5. The amplitude at order ω⁰

Not derived. The transport equation at ω⁰ needs the θ-dependence of c along the whole center (the average of p̃(c −
⟨c⟩), the drift y₁, c₁ now known), the cone's smearing for angle-dependent c, and the region S < 0, where the first
correction is not small. I did not guess it.

## 6. What is left at D = ∞

`data/limit_center_left.csv`: with the S ≥ 0 correction taken out, a_k rises by +0.10 (k = 1) to +0.34 (k = 100) and b
is the same. a_k is 2.9 at k = 1, 9.2 at 50 and 8.5 at 100 against 2.8, 8.9, 8.2: still far from constant, and not a
function of θ₀ (0.0378 at k = 50, 0.0337 at 100, a_k falls) or of ℓ = ln(2ω/θ₀) (6.40 and 6.82) alone. The S < 0 part,
not derived, is not small: the state's own C² on −0.5S₀ ≤ S ≤ 0 moves the size by −0.15 to −0.22 at the four full
finite-D states, against +0.53 to +0.63 from S ≥ 0 (`data/limit_center_measured.csv`), and the series stop at −0.7S₀.

## 7. The law

`data/limit_center_table.csv`, solutions 3 to 11 (`law table`; limit_next → with the center's terms, mean abs miss):

| k/n | rows | miss % | better | ν range |
|---|---|---|---|---|
| up to 0.15 | 45 | 0.470 → 0.357 | 43 | 0.01 to 0.30 |
| 0.15 to 0.4 | 31 | 0.843 → 2.539 | 1 | 0.18 to 0.35 |
| above 0.4 | 25 | no corrected period | | |

By ν: 32 of 32 rows with ν ≤ 0.17 improve (0.31% → 0.20%), 12 of 44 above. On the limit curve ν ≤ 0.1275, so the rows
above 0.17 (ω from 1.8 to 4.3) are outside what an expansion in 1/ω² covers. With limit_left's tail term added the table
is not better (0.363%, 2.82%).

Gaps of the 16 states (`law gaps`, turns): phase mean abs 0.0325 → 0.0136, smaller at 13 of 16; size mean abs 0.177 →
0.153, smaller at 10 and larger at 6 (solutions 20 and 30: 0.02 → 0.09, 0.13 → 0.24). A term that lowers the phase gap
and raises six size gaps is at best a partial success. The true C²(S ≥ 0) of the four full states
(`data/limit_center_measured.csv`) gives phase gaps of −0.022, −0.003, −0.003, −0.002 and size gaps of +0.13 to +0.43:
the phase is the center's shape at S ≥ 0, the size the S < 0 part.

**Blind test:** `data/limit_curve_forecast3.csv` has solutions 30, 40, 50 at the D of forecast2, with limit_next's two
orders beside the center law. The center law is +0.02% to +0.04% above limit_next at k/n 0.05 and +1.2 to +1.9% at 0.4.
The file was written before `data/limit_walk_points.csv` was opened. Scored since (`limit_next.py scores`), in percent:

| solution | D | k/n | limit_next | with the center |
|---|---|---|---|---|
| 30 | 602 | 0.05 | +0.09 | +0.13 |
| 30 | 302 | 0.1 | +0.16 | +0.20 |
| 40 | 802 | 0.05 | +0.12 | +0.15 |
| 50 | 1002 | 0.05 | +0.12 | +0.15 |

All four get worse, at ν from 0.09 to 0.14. The correction raises every period. Solutions 3 to 11 lie above limit_next's
law there and solutions 30 to 50 below it, so the gain of the table above does not carry over.

## Open, and wrong in the notes

- The data y(0, θ) at O(ε²): the Stokes conditions of all harmonics fix it; here it is free. Size of its effect: the
  phase.
- The center at S < 0; the second order in 1/n for ν > 0.17; the amplitude; the tail's own factor.
- LIMIT_CURVE_LEFT.md says the shape beyond S = 0.12 "is not measurable as a 1/n term": it is a(S) + νb(S), measured and
  derived here. The task text says the residual of the limit alone falls like ω⁻²; it falls like ω⁻¹ (§1).
