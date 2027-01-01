# Periods of solutions 4 and 5 from the flow of one function (#1326)

Written by Claude under Nathan Moinvaziri's direction.

**Verdict** (*numerical evidence*).

1. The period of solution 5 at D = 6 is 10.4660938121, with an error of 7×10⁻¹⁰. Starts whose period is 0.003 too high
   or too low return to it on three grids. The stored value is 1.02×10⁻⁴ lower.
2. At D = 6.25, 6.6, 7 and 7.5 the periods agree with those of an independent program to 5×10⁻¹³, 2×10⁻¹¹, 10⁻¹¹ and
   2×10⁻¹⁰. The program was not given them.
3. For solution 4 at D = 4 and 5 the stored periods are confirmed to 1.4×10⁻¹¹ and 4×10⁻¹².
4. The stated errors of the stored periods of solution 5 are too small at 9 of 11 dimensions.

![Newton steps from three starts at D = 6, and the distance of the stored periods from the new ones](../solver/newmath/flow_period.svg)

## 1. Method

On an outgoing light ray let r be the radius, R its value on the past light cone, X = r/R, s = −ln R and n = D − 2. The
field equations in Bondi coordinates, which Christodoulou used at D = 4, then become a flow in s of one function,
$`H = \phi + (2/n)\,r\,\partial_r\phi`$ on $`0 \le X \le 1`$. Both ends are regular and need no boundary condition. A
discretely self-similar solution returns as −H after half a period. Newton's method solves for H on 20 to 24 pieces of
the half period and for the period at once, with the exact linearization of the time steps.

**Why it is hard.** Near the cone an error that is not a smooth function grows by 10⁴ in half a period, while the light
ray that carries it moves inward by a factor of only 2.6. It reaches the center multiplied by 10¹⁰ to 10¹³. The
equations allow such a part with the exponent of [CONNECTION_LAWS.md](CONNECTION_LAWS.md) at the rate 0. For solution
5 at D = 6 it is a function that is differentiable about ten times (`flow_period_cone.csv`), which a grid in double
precision cannot tell from a smooth one. A solver that damps this direction returns the period it was given.

**What the program does about it.** Next to the cone the unknowns are Taylor coefficients in ln X, so only smooth
functions exist. All arithmetic is double-double, the edges of the domains included. Those edges in double precision
alone had moved the period by 5×10⁻⁷.

The program and its commands: [solver/newmath/flow_period](../solver/newmath/flow_period/README.md).

## 2. Accepted periods

A period is accepted when it holds on two grids or more, and when starts with the period moved to both sides return to
it. The error is the spread over all solves of that D. Where an independent period is known and is farther away, that
distance is the error, which is the case at D = 7.5. It is no rigorous bound.

| solution | D | period Δ | error | new − stored | stored error |
|---|---|---|---|---|---|
| 4 | 4 | 15.01151905188 | 3.4×10⁻¹¹ | +1.4×10⁻¹¹ | 7.8×10⁻⁷ |
| 4 | 5 | 11.16955146069 | 7.5×10⁻¹¹ | −3.6×10⁻¹² | 1.4×10⁻⁷ |
| 5 | 6 | 10.46609381215 | 7×10⁻¹⁰ | +1×10⁻⁴ | 6.6×10⁻⁸ |
| 5 | 6.125 | 10.13296271447 | 3.8×10⁻¹⁰ | +1.6×10⁻⁵ | 2.1×10⁻⁸ |
| 5 | 6.25 | 9.81863085766 | 1.7×10⁻¹⁰ | −1.8×10⁻⁸ | 7.9×10⁻¹⁰ |
| 5 | 6.35 | 9.58022897869 | 5.8×10⁻¹¹ | −7.4×10⁻⁷ | 9×10⁻⁹ |
| 5 | 6.4205 | 9.41886808533 | 3.9×10⁻¹¹ | −3.8×10⁻⁹ | 3×10⁻⁹ |
| 5 | 6.5 | 9.24331755899 | 3.8×10⁻¹¹ | +4.5×10⁻⁷ | 1.6×10⁻⁹ |
| 5 | 6.6 | 9.03175194867 | 3.6×10⁻¹¹ | −9×10⁻⁸ | 7.1×10⁻⁹ |
| 5 | 6.7 | 8.82999416788 | 4.3×10⁻¹¹ | −1.6×10⁻⁶ | 4.8×10⁻⁹ |
| 5 | 6.7947 | 8.64748629585 | 5.1×10⁻¹¹ | −2.8×10⁻⁶ | 1.4×10⁻⁹ |
| 5 | 7 | 8.27828618524 | 4.5×10⁻¹¹ | +1.2×10⁻⁹ | 3×10⁻⁸ |
| 5 | 7.25 | 7.87258576161 | 7.2×10⁻¹¹ | none stored |  |
| 5 | 7.5 | 7.50878683515 | 2.2×10⁻¹⁰ | +1.1×10⁻⁹ | 2×10⁻⁹ |

The stored values are the best rows of `hp/data/solutions_all_D.csv`. Solution 5 below D = 6 is being followed and has
no accepted period yet.

## 3. Checks

**Independent periods.** They come from `solver/inner_conv/log_colloc.py --exact`, which solves on a grid in ln x with a
long piece at the light cone (raw I1326-s5exact-win2 b96880e2). The program was started at D = 6 and led upward in D.

| D | this program | independent program | difference | harmonics the other one leaves out |
|---|---|---|---|---|
| 6.25 | 9.8186308576631 | 9.8186308576636 | −5.3×10⁻¹³ | 6×10⁻¹³ |
| 6.6 | 9.0317519486692 | 9.0317519486929 | −2.4×10⁻¹¹ | 1×10⁻¹¹ |
| 7 | 8.2782861852361 | 8.2782861852458 | −9.7×10⁻¹² | 2×10⁻¹¹ |
| 7.5 | 7.5087868351458 | 7.5087868349211 | +2.2×10⁻¹⁰ | 2×10⁻¹⁰ |

The last column is the tail of the harmonics that the independent solve reports. The differences follow it, so most of
each comes from the other program's harmonics.

**A smooth curve.** Each period of solution 5 from D = 6.25 to 6.8 lies within 2.3×10⁻⁹ of the polynomial in ln(D − 2)
through its other periods. The stored values miss the same curve by up to 2.8×10⁻⁶ (`flow_period.py smooth`; with one
stored value put in, `--mutate=stored`, it exits 1). This test needs no other program.

**Time steps.** Their error is separate from the grid's and is set by the bound on step × spectral radius, not by the
tolerance. Half the steps move D = 6.25 by 6×10⁻¹³ on the first grid and by 3×10⁻¹⁴ on the second, and D = 6 by
3×10⁻¹⁴. An earlier version of the bound, used for most rows of the table, left 4.4×10⁻¹² and 1.3×10⁻¹³ at D = 6.25.

**The unused field equation.** The flow does not use the equation for the change of the mass along ingoing light rays.
At D = 6.125 its largest residual for ln X > −1.5 is 5×10⁻¹¹, 2×10⁻¹³ and 2×10⁻¹⁶ on the three grids. The period moves
by 4×10⁻¹⁰ from the first to the second and by 3×10⁻¹³ to the third. With edges in double precision the last residual
rises to 9×10⁻¹⁶. It measures the grid only, not the time steps.

**The center.** Beside the reversal at the center the rate $`\sqrt2\,d\phi/d\ln T`$ has a pole of strength
$`1/\sqrt{D-1}`$. All accepted solutions have it to 1.3 %.

**Controls.** `flow_period.py check` exits 1 with each of `--mutate=period`, `error`, `moved`, `known` and `pole`.
`flow_period.py selftest` solves D = 7 from a period 0.1 % too high and exits 1 with each of `--mutate=edge`, `field`,
`radius` and `stored`.

## 4. Open

- At D = 7.5 the two programs differ by 2.2×10⁻¹⁰, as much as the other one's harmonics leave out. A third grid with 24
  pieces moves the period here by 2×10⁻¹⁴. The independent solve with more harmonics would confirm it.
- Predicted starts can fail for a reason that is not understood. A polynomial through five solutions from D = 6 to 7 has
  a small residual at D = 6.35 and does not converge. One through the three nearest does.
- Whether the same direction limits the solver behind the stored periods was not tested.
