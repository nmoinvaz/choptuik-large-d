# Exact balances of the core and the course of the center's rate (#1326)

Question: what makes the rate F of the field at the center run its course between two reversals? Notation of
[REST_GAIN_REVIEW.md](REST_GAIN_REVIEW.md): n = D − 2, σ = √2 |φ|, T the proper time left at the center, τ = −ln T,
F = dσ/dτ, z = ln(r/T), F′ = dF/dτ. All numbers are computed.

**Verdict.**

1. **No balance of the core fixes F.** The laws of mass, of the scalar charge, of the angles and of scaling hold on a
   core with any course F(τ). To first order in the drift F′ drops out of them (sections 1 to 3).
2. **The push is not the next reversal.** Half way through a rest its tail makes 10⁻⁴ of F′ or less in solutions 4 to 6
   at D 4. Where F is least it pushes F *down*, by about 1 % of the F′ half way. F rises there all the same (section 4).
3. **By exclusion the center moves with the free wave between core and light cone.** An incoming wave that differs by
   1 % goes with the whole drift. What fixes F is a condition on that wave, not a law of the core.

![Left: the balance of the scalar charge on a core whose rate falls and rises. Right: change of F in solutions 4 to 6 at D 4, and the part of it that the next reversal makes](../solver/newmath/center_balance.svg)

## 1. The laws

P and Q are r/|∇r| times the derivatives of σ along the unit vectors orthogonal to and along ∇r, G = 1/|∇r|²,
y = (n − 1)(G − 1), L = ln r. With L and σ as coordinates, for every n (*checked symbolically*, `laws`):

| Law | In the coordinates L and σ | Known as |
|---|---|---|
| mass, E = ln G | ∂_σE = 2Q, ∂_LE = P² − Q² − y | Misner–Sharp mass, charge of Kodama's current |
| on the ingoing ray | dC/dτ = C(n − 1 + g²) − g², C = 1 − 1/G | R083 |
| on the outgoing ray | dC/d ln r = g² − C(n − 1 + g²), g the other wave | its mirror image |
| scalar charge | ∂_σ(rⁿ(P² − Q²)/P) = ∂_L(rⁿQ/P) | current of the shift of φ |
| angles | ∂_σ(rⁿQ/P) + ∂_L(rⁿ/P) = (n − 1) rⁿG/P | a law with a source |
| scaling r → cr | its current less n times the boundary term of the action is zero identically | no law |

- **Scaling gives nothing.** The Lagrangian is zero on a solution, and what is left of the current cancels term by term.
  In four-dimensional vacuum the scaling and the coordinate changes are all symmetries there are, and no law comes from
  them (Torre and Anderson, abstract). That no further law exists *with* the scalar field is not proved here.
- **Tested** on the static solution, on Kol's reversal and on the homogeneous collapse, n = 1.5, 2, 3, 5: misses below
  10⁻¹². With one sign turned they are 10 and more.

## 2. Why they leave F free

- **The series in r/T** (*by hand* in general, *symbolically* through (r/T)⁶ for any n, `free`). At order j the field
  equations give (j − 1)P_j and (j + n − 1)Q_j from lower orders. Both factors are positive but one: **P₁ = F(τ)
  is free, at every moment.** All else follows from F and its derivatives, and the constraint holds order by order. That
  the series converges for every analytic F is *formal*: it was not proved.
- **By numbers** (`swing`). Cores whose F runs between 1.45 and 2.97 and back, D 4 and 5, out to r = 5T. Speed of
  arcoth F: 0.098 per unit of τ, that of solution 6 at D 4, and three times as much. All three laws close within 7×10⁻⁸,
  while the charge changes by up to 16 % of its outflow. The same law serves a falling and a rising F.

So the forecast for the quantity in which the course is a straight line, arcoth F against the time, is at D 4 and at D 5
the same: **the balances name no such quantity and no slope.** This was written before the programs (commit 798e9a2f3).
The courses were known to me then, so it is no blind test.

## 3. The one balance that holds an integral

The scalar charge inside z is Tⁿq. Its balance is

```math
\partial_\tau q = n\,q - J,\qquad J = e^{nz}\,\frac{P^2-Q^2-FQ}{P}.
```

- **Steady core:** nq = J(F, z), within 10⁻¹¹ at F 1.3 to 4 and six edges from r = T to 20T, D 4 and 5 (`charge`).
- **Slow drift,** q = q₀(F) + F′q₁ and J = J₀ + F′J₁: the order F′ reads **nq₁ − J₁ = dq₀/dF.** An identity in F, within
  3×10⁻⁹. So the flux answers to the drift by just what the charge needs. F′ itself drops out.
- **With the static solution put outside the edge** the balance does give a number. At D 4, F = 2 it is −0.5, +3.3,
  −19, −2.4, +1.0 and +5.1 for r/T = 1, 1.8, 2.7, 4.1, 7.4 and 20. It depends on the edge, so it is no law. Solved, F′
  at F = 2 is −0.29 to −0.46 in solutions 4 to 6.
- **Read the other way** the core is a gauge: F′ = (w₊ − W(F))/W₁(F), w₊ the incoming wave at the edge, W its value at a
  steady core. At r = 1.8T and D 4, W₁ is −0.087, −0.052, −0.027 and −0.013 for F = 1.3, 1.6, 2 and 2.5, where w₊ is
  1.17 to 1.03. The drift of a rest, F′ near −0.2, is a change of w₊ by 1 %.

## 4. What the reversals send to the core

The tail of the next reversal is −4e^(−2χ) in y, a wave r²e^(2sσ) (REST_LENGTH.md, section 1). On a core of rate F it
grows like e^(λτ), λ = 2sF − 2. The core's answer to such a wave is calculated, δF = −4e^(−2χ₀)/a(F), χ₀ at r = T, with
a(F) = 1.3 to 4.8 for F = 1.35 to 2 at D 4. The place of the core is read from the solved courses (`push`, whose bars
were set after these numbers were seen).

| D, solution | part of F′ at 30 % | 40 % | 50 % | 60 % | F least at | push there, over F′ half way | push as large as F′ half way at |
|---|---|---|---|---|---|---|---|
| 4, 4 | 6×10⁻⁸ | 3×10⁻⁶ | 1×10⁻⁴ | 2×10⁻³ | 70 % | 1.3 %, F down | 89 % |
| 4, 5 | 2×10⁻⁹ | 2×10⁻⁷ | 1×10⁻⁵ | 4×10⁻⁴ | 74 % | 1.1 % | 91 % |
| 4, 6 | 4×10⁻¹¹ | 1×10⁻⁸ | 1×10⁻⁶ | 8×10⁻⁵ | 76 % | 1.2 % | 92 % |
| 5, 5 | 2×10⁻⁷ | 6×10⁻⁶ | 1×10⁻⁴ | 3×10⁻³ | 69 % | 1.6 % | 86 % |
| 5, 7 | 3×10⁻¹⁰ | 3×10⁻⁸ | 2×10⁻⁶ | 1×10⁻⁴ | 75 % | 1.3 % | 89 % |

The last reversal is gone as fast: its tail at r = T is 1.5×10⁻⁵, 3×10⁻⁷ and 6×10⁻⁹ at 15 % of the time in solutions 4
to 6 at D 4. From there to 75 % no reversal acts on the center.

**A guess for the free motion** (R210, R252): a center at a constant distance from the fixed point of the boost has
arcoth F = its boost angle. The difference, at 30, 40, 50 and 60 % (`boost`):

| | solution 4 | 5 | 6 | 7 |
|---|---|---|---|---|
| D 4 | +0.025, +0.008, +0.002, −0.006 | +0.003, −0.021, −0.022, −0.011 | −0.021, −0.041, −0.038, −0.020 | |
| D 5 | +0.104, +0.075, +0.048, +0.008 | +0.078, +0.046, +0.032, +0.017 | +0.055, +0.026, +0.016, +0.013 | +0.041, +0.010, −0.003, −0.003 |

It is good in the middle of a rest. No balance here gives it, and at D 4 the difference grows with the
solution's number.

## 5. Forecasts and outcomes

| Forecast | Outcome |
|---|---|
| 1. each law closes within 10⁻⁶ on a swinging core, and not with a wrong sign | held |
| 2. nq₁ − J₁ = dq₀/dF within 10⁻⁴ | held |
| 3. static outside: F′ changes sign between ln(r/T) = 0.5 and 3 | held at F = 2 and at D 5; at D 4, F = 1.6 it changes sign below 0.5 |
| 4. next reversal below 1 % half way, and it turns F up again | first part held, **second failed:** it pushes the other way |
| 5. constant distance misses by more than 0.05 in each of solutions 4 to 7 at D 5 | **failed** for solution 7, at most 0.041 |

## 6. Next step, credits, commands

**Next:** the rest as an initial value problem. The wave outside obeys the linear equation of REST_WAVE.md, the core is
the gauge of section 3, the start is what the last reversal leaves. If the course follows from 15 % on, its equation is
this pair. The incoming wave is needed to about 10⁻⁴.

Misner and Sharp, Phys. Rev. 136, B571 (1964), and Kodama, Prog. Theor. Phys. 63, 1217 (1980), both *(unverified)*;
Hayward, gr-qc/9710089 (seen in a search only); Torre and Anderson, Phys. Rev. Lett. 70, 3525 (1993), gr-qc/9302033
(abstract); currents of the field with a massless scalar: Katzin and Levine, J. Math. Phys. 19 (1978),
doi:10.1063/1.523911 (abstract).

`python3 solver/newmath/center_balance.py laws`, `free` (sympy), `swing`, `charge`, `push`, `boost`. Each of the first
five exits 1 with `--mutate=sign`; `boost` exits 1 as it stands. Numbers: center_balance.csv (`write`).
