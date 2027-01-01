# The source at −S₀: its inner problem has no series to read it from (#1326)

![Top: every tail reachable with the free constant is a line that misses zero. Bottom: the size of the source at
solutions 8 to 28, read at S/S₀ between 0.16 and 0.64, with no computed
curve.](../solver/inner_conv/data/source_inner.svg)

The sizes in the bottom panel are the stored `ln_K_apart` of `data/ladder_law_parts_at_solutions.csv`. Each was read
from solves below the solution, at a finite S/S₀, and is not taken to S/S₀ = 0 (`data/ladder_law_parts.csv`):

| solution | 8 | 12 | 16 | 20 | 28 |
|---|---|---|---|---|---|
| S/S₀ | 0.163 to 0.273 | 0.228 to 0.355 | 0.293 to 0.463 | 0.331 to 0.550 | 0.423 to 0.638 |

**Verdict: the problem cannot be closed as it stands, and no forecast of the source's size is made**
(*numerical evidence*). [LADDER_LAW.md](LADDER_LAW.md), "Open question: the amplitude of the source at −S₀", would read
𝒦(ℓ) from the jump of one solution's series in 1/Y. That series does not exist. At order Y⁻³ the turning points give
off a decaying, oscillating term that no free constant removes, with or without powers of ln Y.

## The problem, derived again

Take one segment of the center's curve between two turning points. Write p = κ² as a function of the flow time and of
the rapidity φ of the tangent. The curve flow gives, exactly,

```math
p_s=p\,p_{\varphi\varphi}-\tfrac12 p_\varphi^2-2p^2 .
```

In the note's units, with the segment's own time in the scaling, p = u(Y, φ) obeys the same equation in Y, and u tends
to 1/(2Y) − b cosh 2φ for large Y. The next segment is u(Y + 2π, −φ): half a period of time passes at each turning
point.

At a turning point put χ = Φ(Y) − φ, e^(−χ) = sech z and p = F(Y, z). Then z > 0 is one segment and z < 0 the next,
seen at Y − π and Y + π. To leading order F = tanh²z/(2Y) and Φ' = −1/(2Y).

**b enters only through the constant in Φ**, so the coefficients below do not depend on it. The profile tanh²z/(2Y)
already holds the near half of −b cosh 2φ. The far half comes from the other turning point. It is of order b²Y and
cannot cancel anything at order b⁰.

What is dropped, all of relative order 1/ω at fixed Y:

- the change of the time along a segment, in the scaling of κ and in Y;
- the term −(2Y/ω)∂_Y in D = ∂_ϑ + 2∂_Y;
- the same Y/ω in the shift 2π between neighboring segments.

## The series

Order by order, F = Σ Y^−(n+1) R_nk(z) ln^k Y, and each R_nk obeys

```math
R''+\frac{1-3\,\mathrm{sech}^2z}{\tanh z}R'+2(n-1)R=\text{lower orders}.
```

- At z = 0 two constants are free: one in Φ (the even part) and the z³ term (the odd part). Both are real.
- Far from the turning point R must become the segment's own series u. A leftover behaves like e^(λz) with λ² + λ +
  2(n−1) = 0.
- At order Y⁻² (n = 1) λ is 0 or −1, and the constants close every level.
- At order Y⁻³ (n = 2) λ = −1/2 ± i√7/2. The leftover α e^(λz) + c.c. has a complex α and meets one real constant.

So α must vanish for the real constant to do it. It does not: the tails that the constant reaches form a line, and the
line passes T = 1.2116723 from zero (the top of the figure).

## With powers of ln Y

The segment's series at order Y⁻² may hold any solution of the heat equation that is a polynomial in (φ, ln Y). Let a_j
weigh the one that starts at φ^j, and let J be the highest with a_J ≠ 0. The weight a₀ only shifts the origin of Y. This
brings powers of ln Y into every order, and it can cancel levels. It never cancels all of them (`source_inner.csv`,
columns `obstruction` and `predicted`):

| weights | levels ln^k Y that solve | first that fails | even part's miss | odd part's miss |
|---|---|---|---|---|
| none | – | k = 0 | 1.2116 | 0 |
| a₁ | – | k = 2 | 0.1228 | 0 |
| a₂ | 4, 3 | k = 2 | 1.2116 | 0 |
| a₁ = a₂ = 1 | 4, 3 | k = 2 | 1.0889 | 0.7715 |
| a₁ = π a₂ | 4, 3 | k = 2 | 0 | 2.4236 |
| a₃ | – | k = 6 | 0.0077 | 0 |
| a₄ | 8, 7 | k = 6 | 0.3029 | 0 |
| a₃ = 2π a₄ | 8, 7 | k = 6 | 0 | 0.6060 |

All of these are one formula, which the ODE meets to 3×10⁻⁴:

- J = 0 or odd: the miss is T (o/(π/2))², with o = π/2 for J = 0 and o = a_J/2^J for J odd, at ln^(2J) Y.
- J even, 2 or more: the miss is T ((o + iπJe)/(π/2))² at ln^(2J−2) Y, with e = a_J/2^J and o = −a_(J−1)/2^(J−1). The
  real part is the even miss and the imaginary part the odd one.

Neither vanishes while a_J ≠ 0. **So no series exists** for any degree up to 4 (*numerical evidence*). That this holds
for every degree is a *conjecture*.

## What this leaves open

- **A series with the leftover terms in it** has two free real numbers at each order from Y⁻³ on. They decay at large Y,
  so the limit 1/(2Y) − b cosh 2φ does not choose them. The inner problem as written does not name one solution.
- **A reading, not computed:** the leftover is a free disturbance of the segment, of order b^(1/4) Y^(−11/4). In the
  center's variables it is ω⁻² below the leading term. Its constant would then come from the center's own expansion.
- **Not looked at:** a condition on a whole segment at b > 0 that fixes the constants; series in other powers of Y.
- **Not done:** the jump, the forecast of ln|𝒦| at any solution, the test of the angle −1/4, and the first correction
  in 1/ω. The control "b = 0 for b > 0" has nothing to act on, since no coefficient depends on b.

## How it was checked

From `solver/inner_conv`, with the packages of [requirements.txt](../requirements.txt):

| command | what it does |
|---|---|
| `python3 source_inner.py` | writes `data/source_inner.csv`, about 3 minutes |
| `python3 source_inner.py --plot` | writes the figure |
| `python3 source_inner.py --check` | exit 0 when every check holds |
| `python3 source_inner.py --check --mutate=NAME` | exit 1 for flow, center, turn, phase, noshift, odd, nologs, exponent, quad, figure |

- The flow in p = κ², the center's solution B coth 2By − B cosh 2φ and the leading turning point are checked by sympy.
- The tail per unit constant agrees with its hypergeometric closed form.
- T is found twice: 1.211625 by integrating the equations, and 1.2116723 from the solvability integral at 100 digits,
  which integrates no differential equation. The two share the equations and the order-1 solution.
- The series to order Y⁻³, with logarithms and arbitrary constants, leaves a residual in the equation that falls as
  the next order.
- A planted case: the top level of a₂ must solve with no tail and with the constant e² = 1/16.
