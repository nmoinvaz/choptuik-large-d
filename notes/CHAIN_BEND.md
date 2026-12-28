# The bend of the growing-rate chain at D = ∞ (#1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). L is a
growing rate, m the number of its dot in the chain of [CONNECTION_LAWS.md](CONNECTION_LAWS.md) 5, s = (m − 1)/(k − 2)
the place along it, T = 2πi/(dL/dm) the delay. Data: solutions 4 to 10 of `mode_field.csv` and the ten pairs of solution
11 as computed for #1326 (6 decimals, ω = 6.459085965696718; `SOL11` in the script until `mode_field.csv` has it). Bars
were written before each run. `chain_bend.py check` runs every command plain (exit 0) and with each `--mutate=` (exit
1).

**Verdict.** The bend is not derived. (1) T is not one function of L or L/ω; at fixed s it is a(s) + b(s)/ω to 0.016% of
|T| over solutions 7 to 11, which restates the bend rule (*numerical evidence*). (2) The dots lie on a parabola or a
circle of radius about 380, which the data cannot tell apart. No conic symmetric about the real axis carries the arc:
the one with its point, slope and curvature is a hyperbola. (3) The limit's chain is the roots of one row, and T of the
limit is ln(ω/2θ) + iπ/2 to 0.15, but its bend has the wrong sign. One complex constant in the tail's exponent brings
the stored dots to the phase condition within 5% of a step; its value is not derived (*formal*, not closed). (4) The
ends are open. (5) The corrected condition forecasts worse than the bend rule.

## 1. The delay (`chain_bend.py delay`, `chain_bend_delay.csv`)

T comes from a cubic polynomial in m through the dots. Against a not-a-knot spline it differs by 0.3 to 0.7% inside and
1.0 to 3.5% at the end dots; leaving out one dot moves it by 0.9 to 1.1%. That spread over smoothers, not the plant's
0.2%, is its error (no enclosure). Planted chains (T linear and quadratic in L, 0.3% irregular first dots, rates reduced
mod 2iω and conjugated, then through `cone_law_echo.chain`) give T back within 0.23% at dots 3 on (bar 0.5%);
`--mutate=line|shift` exit 1.

T is 4.76 + 2.49i at dot 1 and 4.70 + 2.29i at the last dot of solution 11. Im T at the last dot is 2.29 to 2.30 for
every solution from 6 to 11. Re T at fixed s rises 0.6 to 0.8% per solution. S is the spread of T over solutions 7 to 11
at one value of the variable (rms over a common grid, over |T|) and V its variation along a chain. The residual is that
of T_k = a + b/ω_k fitted at each grid value, against its 5th percentile with ω permuted among the five solutions (119
permutations; `--mutate=shuffle` exits 1).

| variable | S | V | residual a + b/ω | permuted ω, 5th percentile |
|---|---|---|---|---|
| Im L | 1.18% | 0.66% | 0.065% | 0.55% |
| Im L/ω | 1.13% | 0.76% | 0.044% | 0.52% |
| Im L/ω² | 1.05% | 0.88% | 0.028% | 0.48% |
| s | 0.92% | 1.14% | 0.016% | 0.42% |

No variable collapses T as it stands (S above V/2, the bar): T drifts with k as much as it varies along a chain. The
drift is 1/ω: a(s) + b(s)/ω from solutions k − 4 to k − 1 gives T of 9, 10, 11 within 0.21%, 0.06%, 0.04%. The a + b/ω
form and the choice of s came after the first look, and all cubics share one smoother: it says the dots' shape in s
repeats (the bend rule again), not that T is right to 0.02%.

## 2. The curve (`curve`, `chain_bend_curve.csv`)

Least squares of the orthogonal distance of the dots, equal weights, on the first k − 1 − j dots, the far j left out
(five kept at least). Mean of the largest left-out distance over solutions 7 to 11 and j = 1 to 3, in % of a step: line
3.46, parabola (free axis) 0.69, circle 0.69, symmetric conic 2.23. In sample the largest miss of solution 11 is 2.14,
0.48, 0.48, 1.34. The coordinator's numbers are distances along Im L: line 4.73%, parabola y(x) 1.02%, circle radius
381.1 at solution 11. Planted lines, parabolas, circles and conics of the data's size and bend (noise 0.1% of a step)
are named right; `--mutate=swap` exits 1.

- **Told apart:** line and symmetric conic from the parabola, by a factor 2 or more of left-out miss in every case. With
  three dots left out the conic has the lower rms in sample (0.16% against 0.23% at solution 11) and the larger miss
  (4.0% against 1.9%).
- **Not told apart:** parabola from circle (left-out miss ratio 0.985 to 1.005), under the 0.2% in-sample floor that the
  first two dots, which do not follow the arc, set.
- **Ellipse:** the symmetric conic with the point, slope and curvature of the middle dot is a hyperbola for solutions 7
  to 11, and stays one for up to 6 times the curvature. The arc is not a piece of an ellipse about the real axis.

## 3. The derivation (`derive`, `chain_bend_derive.csv`, `chain_bend_tails.csv`)

**What `limit` is.** The roots of the one row a₋(λ) = (ω²/4) I₋(λ, 2) + T₋(λ) are the det's roots, within 12% of a step
for the first and 2.7% from the third on; a₊ has none near the chain (`--mutate=row` exits 1). T of the limit at the
middle dot is within 0.15 of ln(ω/2θ) + iπ/2 (3.98 + 1.48i against 3.91 + 1.57i at solution 10). The leading T does not
depend on L: the bend is the λ-dependence of I₋'s prefactor.

**What it leaves out.** Its tail term is the pure power (ω/2)^λ e^(−iπλ/2): per-dot phase 0.74 to 0.80 (1 wanted), the
known step miss. With one complex constant c per solution in the exponent the worst per-dot miss is 0.043, 0.046, 0.049,
0.052 for 8 to 11, and A(λ) = K e^(cλ) keeps the dots within 3 to 5% of a step. c = 1.867 − 0.603i at 11 (1.972 − 0.637i
at 5), the limit has 1.173 − 1.571i. A plant (roots of A − K e^(cλ)) gives c back; a term γλ in the slope lowers the
worst miss to 0.017 to 0.027.

Other tails at solution 10 (mean per-dot phase, worst miss): the limit's ln(ω/2) − iπ/2 0.79 − 0.10i, 0.24; Γ(−iω +
λ)/(Γ(−iω) 2^λ) 0.85 + 0.14i, 0.27; ω e^(−iπ/4), read off the data's far end and so only a clue, 0.98 − 0.03i, 0.07.

**The bend.** Im T falls along the stored chains by 0.023 to 0.054 per dot (solutions 5 to 11) and rises along the
limit's integral by nearly the same amounts (+0.024 to +0.050): the sign is wrong, with nothing fitted, and the mirror
is unexplained. **Missing:** the λ-dependence of the tail's cone coefficient and of the zigzag's source for λ up to 1.6
ω, where Γ(−iω + λ) cannot be expanded. At D = ∞ that is the complex-λ form of a_k and b(ω)
([CONNECTION_LAWS.md](CONNECTION_LAWS.md) 7), with the center's odd drift and the phase of its wave. Not derived.

![T along the chains, measured and derived](../solver/newmath/chain_bend_delay.svg)

## 4. The two ends (`ends`, `chain_bend_ends.csv`, `chain_bend_roots.csv`)

**Open.** Fits in 1/ωᵖ (p = 1 to 3) and e^(−cω) over solutions 4 to 11 (ω 4.8 to 6.5 only), the models within twice the
best rms, give L₁ → 2 + i (1.975 to 1.988; 1.024 to 1.043) and the step → ½ + i (0.506 + 1.010i), within 0.05. The cubic
puts dot 0 at 1.512 + 0.031i for solution 11, off the real axis. The corrected condition has its root one step before
dot 1 at 1.83 − 0.15i, and the phase from the real rate 2 to dot 1 is 0.90 + 0.14 of 2πi (dot to dot 1.00). So the rate
2 may be dot 0. It has roots beyond dot k − 1 (7.41 + 11.48i for 11): the stop is not in the phase condition.

## 5. Forecasts (`forecast`, `chain_bend_forecast.csv`, `chain_bend_retro.csv`)

Rule A: the roots of A(λ) = K e^(cλ), with c, K, dot 1 and the step quadratic in 1/ω over the four solutions before.
Retro, worst dot of 9, 10, 11: 3.7%, 4.3%, 4.8% of a step (bar 6%); the bend rule 0.08%, 0.05%, 0.06%. The CSV holds the
pairs of 12, 15 and 20, committed before any comparison, with ω and k from the row "tail 6" of
`ladder_law_forms_forecast_2_9.csv` ([LADDER_LAW.md](LADDER_LAW.md)) and again with the solved ones of
`ladder_law_states.csv`, which does hold 12, 15 and 20. Rule A differs from `chain_forecast_12.csv` by 1.8 to 5.2% of a
step: keep that one. 15 and 20 lie outside the training range.
