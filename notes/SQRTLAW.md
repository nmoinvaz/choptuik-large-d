# The square root in the late terms, and the power of ω in the source (#1326)

```
solution 8: a reading of ln|τ| less a correction, against S/S₀      * less the derived A(S)    o less 0.9055 √(S/S₀)
   S/S₀    0.11    0.15    0.23    0.27    0.35    0.55    1.00
  -3.74
  -3.75                                             *       *
  -3.76                                     *
  -3.77     *       *       *       *
     :
  -3.96     o
  -3.97             o
  -3.98
  -3.99                     o       o       o       o       o
```

A flat row is a correction that works. The points at 0.11 and 0.15 were forecast for both before they were read.

## Verdict

1. **No term in n^(-1/2) comes out of the derivation.** The correction it gives is the disturbance's next order on the
   center, A(S), a series in S, so in 1/n. With nothing fitted, it takes the readings to one number within 0.021 at
   solution 8 and 0.016 at solution 16 (*numerical evidence*).
2. **A(S) is ahead at solution 8, not settled.** Two blind readings below S/S₀ = 0.22 meet A(S) to 0.003 and miss the
   square root by 0.011 and 0.026. Down to 0.22, and in the test on solution 16, the square root is tighter.
3. **If A(S) is right,** the far part's value at S → 0, and 𝒦 with it, are 0.22 to 0.26 higher in ln.
4. **The power of ω in 𝒦 is not derived.** A count gives ω¹. The mode factor near −S₀ does not confirm it.
5. **The pure number is not derived.**

## The mode factor

A disturbance f = t e^(iνθ − W) of the exact center, with W = ω²w₀ + ωw₁ + w₂, carries at each S the factor

```math
A(S)=2\ln C+\ln\bigl|\langle e^{-h}\rangle\bigr|-\int_0^S\mathrm{Re}\,I-\omega\int_0^S m_1
+\omega^2\int_0^S\frac{C^2-C_0^2}{4S^2},\qquad A(0)=0 .
```

C is the length of the solved center, C₀ of the closed form, and the curvature ⟨e^(−h)⟩, I and m₁ are the next order
of the path integral ([`sqrtlaw.py`](../solver/inner_conv/sqrtlaw.py), `mode_factor`). The last term is most of what a
state adds to the closed form. Nothing is fitted.

Readings are the mean of the l and n readings of the far part (`data/sqrtlaw_mode.csv`):

| solution | readings | S/S₀ | max − min, less A | max − min, less 0.9055 √(S/S₀) | mean, less A | mean, less √ |
|---|---|---|---|---|---|---|
| 8 | 7 | 0.11 to 1.00 | 0.021 | 0.032 | −3.76 | −3.98 |
| 16 | 3 | 0.34 to 1.28 | 0.016 | 0.009 | −4.12 | −4.36 |

- On the five readings the square root was fitted to (solution 8, 0.23 to 1.00) it is tighter: 0.006 against 0.019.
  A drifts by 0.02 there, which the terms in 1/ω that are left out could give.
- **The test on solution 16.** From J 215 to 290 the reading less A moves by 0.009, and less the square root by 0.004.
  The forecast allowed 0.005, so A misses it.
- **The blind readings** (solution 8), each forecast from the reading at S/S₀ = 0.225:

  | J | S/S₀ | read | from A | from √ | l and n readings differ by |
  |---|---|---|---|---|---|
  | 300 | 0.153 | −3.619 | −3.617 | −3.631 | 0.016 |
  | 400 | 0.110 | −3.658 | −3.656 | −3.685 | 0.092 |

- The change of A over the change of √(S/S₀) is 0.88, 0.87, 0.83, 0.80, 0.74 and 0.66 from S/S₀ = 1 down to 0.11.
  This is the fitted 0.9055, and it falls toward 0 as S → 0.
- A at the same S/S₀ agrees between solutions 8 and 16 to 0.001, so the coefficient hardly depends on the solution.
  Beyond 16 there is no state here, and that was not computed.
- **What could still give a true square root:** a part of the disturbance that is not analytic at S = 0, such as a
  second source of late terms there. The expansion used here has none. Readings well below S/S₀ = 0.1 would tell.

## The power of ω

- With S = −S₀ + S₀Y/ω and κt = ω(ω/S₀)^(1/2) Q, a pure jump of Q is a disturbance of size ω^(3/2) S₀^(−1/2).
- The far part's standard jump is also of size ω^(3/2) once e^(πω/2) is put with the size condition.
- So the power of ω in their ratio comes from the disturbance's size between S + S₀ = S₀Y/ω and S = 0. If that size
  goes like C², which is like S + S₀ up to logarithms, the power is 1.
- **It does not go like that far enough to say so.** The slope of A in ln(S + S₀) at solution 8, on the closed form's
  center (`data/sqrtlaw_turn.csv`), falls from 0.80 at S + S₀ = 0.5 S₀ to 0.05 at 0.012 S₀. The later terms grow there.
- The count does not show that S₀ drops out of 𝒦 either, and it says nothing on 𝒦's dependence on the shape.

**An observation, with one fitted number.** Let `size_added` be the action from −S₀ to the center's singular point
([LADDER_LAW.md](LADDER_LAW.md), "The source is not at −S₀ but next to it"). At solutions 20, 28, 36, 50 and 75,

```math
\ln|\mathcal K|=c+\ln\omega+\texttt{size\_added},\qquad c=-0.39\ (\text{sd }0.024),
```

with 𝒦 in the square root's convention, and c = −0.15 (sd 0.025) with A. The sd is the spread over the five solutions.
The exponent 2 in place of 1 gives sd 0.20, and a constant in place of `size_added` 0.27.

- Two-parameter forms in ω alone fit the same numbers as well, with rms 0.010.
- It fails at solution 8, by 1.0 in ln (the singular points are not reliable below solution 20).
- Forecast made before any reading at solution 100 (ω = 15.415): ln|𝒦| = 5.67 in the square root's convention. The
  forms in ω alone give 5.56.

## The pure number

On the exact segment p = 1/(2s), at b = 0, a linear disturbance obeys δ_s = (δ_φφ − 4δ)/(2s). Its modes e^(λφ) are
the pure powers s^((λ² − 4)/2). Nothing exponentially small splits off, so **the linear problem on one segment has no
jump** (a hand derivation). A number would have to come from the turning points, where the series in 1/Y does not exist
(the note on the source's inner problem, on main). No jump of the leading problem was computed.

## How it was checked

From `solver/inner_conv`, with the packages of [requirements.txt](../requirements.txt):

| command | what it does |
|---|---|
| `python3 sqrtlaw.py check` | exit 0: solution 8 less A agrees within 0.025, the fitted relation's sd is below 0.05 |
| `python3 sqrtlaw.py check --mutate=NAME` | exit 1 for length, factor, power, added |
| `python3 sqrtlaw.py turn` | writes `data/sqrtlaw_turn.csv` |

`sqrtlaw.py mode` and `power` also need the readings of `arms_apart.py` and states of the series solver, which are not
in this branch. Doubling the grid of `mode` (`--points=361`) moves no value by more than 0.00001.
