# Periods of solutions 1 to 6 from the flow of one function (#1326)

Written by Claude under Nathan Moinvaziri's direction.

**Verdict** (*numerical evidence*).

1. At D = 4 there are six solutions, with the periods 3.44545240222782, 7.696308522514, 11.32497234544, 15.01151905188,
   18.688166428 and 22.391725483. The first four agree with the stored ones to 5×10⁻¹⁷, 4×10⁻¹⁷, 4×10⁻¹³ and
   1.4×10⁻¹¹. Starts with the half period moved to both sides return to each of the six.
2. The period of solution 5 at D = 6 is 10.4660938121, with an error of 7×10⁻¹⁰. Starts whose period is 0.003 too high
   or too low return to it on three grids. The value stored before is 1.02×10⁻⁴ lower.
3. At D = 6.25, 6.6, 7 and 7.5 the periods agree with those of an independent program to 5×10⁻¹³, 2×10⁻¹¹, 10⁻¹¹ and
   2×10⁻¹⁰. The program was not given them.
4. The stated errors of the older periods of solution 5 are too small at 9 of 11 dimensions.
5. Solution 5 is followed in D from 7.5 down to 4. An earlier run of `solver/rt` below D = 6 had left it: it is 0.017
   too low at D = 5.45 and 0.074 at D = 5.225.
6. Solution 6 is followed in D from 8.25 down to 4. The steps between the periods at D = 4 are 4.251, 3.629, 3.687,
   3.677 and 3.704, so they do not go down after solution 4.
7. Solution 4 has periods at 19 more dimensions from D = 5.39 to 8, on two grids.
8. At D = 4, with the period held 0.1 % off its value, the closing error stays, in proportion to the shift, for
   solutions 1 to 4. Solution 5 was held 10⁻⁹ off only. The test was not completed for solution 6 (section 6).

![Newton steps from three starts at D = 6, and the distance of older periods from the new ones](../solver/newmath/flow_period.svg)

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

The program and its commands: [solver/newmath/flow_period](../solver/newmath/flow_period/README.md). Logs and solutions:
raw I1326-flow-mm5 d2ec0fb7, I1326-flow-low-mm5 7d9c77ff and, for sections 3 and 4, I1326-flow6-mm5 d1702751 in
choptuik-large-d-raw2.

## 2. Accepted periods

A period is accepted when it holds on two grids or more, and when starts with the period moved to both sides return to
it. The 19 periods of solution 4 from D = 5.39 to 8 are the exception (section 4). The error is the spread over all
solves of that D. Where an independent period is known and is farther away, that distance is the error, which is the
case at D = 7.5. It is no rigorous bound. The first grid makes most of it: for solution 5 the second and the third agree
to 10⁻¹³ at D = 4 and to 4×10⁻¹² at D = 5.

| solution | D | period Δ | error | new − stored | stored error |
|---|---|---|---|---|---|
| 1 | 4 | 3.445452402227821 | 6.4×10⁻¹⁴ | +5×10⁻¹⁷ | 1.1×10⁻²² |
| 2 | 4 | 7.6963085225142 | 1.7×10⁻¹² | −3.8×10⁻¹⁷ | 1.4×10⁻¹⁸ |
| 3 | 4 | 11.324972345442 | 1.9×10⁻¹¹ | +4.2×10⁻¹³ | 1.2×10⁻¹⁰ |
| 4 | 4 | 15.011519051875 | 3.4×10⁻¹¹ | +1.4×10⁻¹¹ | 7.8×10⁻⁷ |
| 4 | 4.5 | 12.889412937849 | 4.9×10⁻¹¹ | +2.1×10⁻¹³ | 2.7×10⁻⁸ |
| 4 | 5 | 11.169551460686 | 7.5×10⁻¹¹ | −3.6×10⁻¹² | 1.4×10⁻⁷ |
| 4 | 5.39 | 10.032947817150 | 8×10⁻¹¹ | +7.8×10⁻¹⁰ | 1.1×10⁻⁸ |
| 4 | 5.5 | 9.740780942712 | 5×10⁻¹¹ | +1.8×10⁻¹² | 7.6×10⁻¹⁰ |
| 4 | 5.6 | 9.485999622255 | 2.6×10⁻¹¹ | none stored |  |
| 4 | 5.7 | 9.241588352485 | 1.3×10⁻¹¹ | none stored |  |
| 4 | 5.8 | 9.0075467195699 | 6.2×10⁻¹² | none stored |  |
| 4 | 5.9 | 8.7837854672713 | 1.3×10⁻¹² | none stored |  |
| 4 | 6 | 8.5701191589235 | 1.3×10⁻¹² | −9×10⁻¹¹ | 1.7×10⁻⁸ |
| 4 | 6.1 | 8.3662751447492 | 10⁻¹² | none stored |  |
| 4 | 6.2 | 8.1719112516994 | 10⁻¹² | none stored |  |
| 4 | 6.35 | 7.8972757843441 | 10⁻¹² | none stored |  |
| 4 | 6.5 | 7.6416518449557 | 10⁻¹² | none stored |  |
| 4 | 6.6 | 7.4810698182417 | 10⁻¹² | +2.4×10⁻⁸ | 1.4×10⁻⁶ |
| 4 | 6.65 | 7.4035668230478 | 10⁻¹² | none stored |  |
| 4 | 6.8 | 7.1815822509688 | 10⁻¹² | none stored |  |
| 4 | 7 | 6.9083101226111 | 10⁻¹² | −1.6×10⁻¹⁰ | 1.6×10⁻⁷ |
| 4 | 7.2 | 6.6583051267040 | 10⁻¹² | none stored |  |
| 4 | 7.4 | 6.4289527647389 | 10⁻¹² | none stored |  |
| 4 | 7.5 | 6.3212927613885 | 10⁻¹² | −3.4×10⁻¹⁰ | 4.5×10⁻⁸ |
| 4 | 8 | 5.8432962965613 | 10⁻¹² | −8.1×10⁻¹¹ | 7.8×10⁻⁹ |
| 5 | 4 | 18.68816642790 | 7.6×10⁻¹⁰ | none stored |  |
| 5 | 4.3 | 16.98993481337 | 8.7×10⁻¹⁰ | none stored |  |
| 5 | 4.5 | 15.99427693426 | 6.3×10⁻¹⁰ | none stored |  |
| 5 | 4.8 | 14.6436790704 | 1.5×10⁻⁹ | none stored |  |
| 5 | 5 | 13.8197807519 | 3.8×10⁻⁹ | none stored |  |
| 5 | 5.225 | 12.9578603861 | 7.7×10⁻⁹ | none stored |  |
| 5 | 5.35 | 12.5068258003 | 3.9×10⁻⁹ | none stored |  |
| 5 | 5.45 | 12.1596745780 | 3.3×10⁻⁹ | none stored |  |
| 5 | 5.6 | 11.66137668152 | 3.1×10⁻¹⁰ | none stored |  |
| 5 | 5.75 | 11.19013319400 | 5.8×10⁻¹⁰ | none stored |  |
| 5 | 5.875 | 10.81845236916 | 6×10⁻¹⁰ | none stored |  |
| 5 | 6 | 10.46609381215 | 7×10⁻¹⁰ | +1×10⁻⁴ | 6.6×10⁻⁸ |
| 5 | 6.125 | 10.13296271447 | 3.8×10⁻¹⁰ | +1.6×10⁻⁵ | 2.1×10⁻⁸ |
| 5 | 6.25 | 9.81863085766 | 1.7×10⁻¹⁰ | −1.8×10⁻⁸ | 7.9×10⁻¹⁰ |
| 5 | 6.35 | 9.580228978686 | 5.8×10⁻¹¹ | −7.4×10⁻⁷ | 9×10⁻⁹ |
| 5 | 6.4205 | 9.418868085325 | 3.9×10⁻¹¹ | −3.8×10⁻⁹ | 3×10⁻⁹ |
| 5 | 6.5 | 9.243317558992 | 3.8×10⁻¹¹ | +4.5×10⁻⁷ | 1.6×10⁻⁹ |
| 5 | 6.6 | 9.031751948669 | 3.6×10⁻¹¹ | −9×10⁻⁸ | 7.1×10⁻⁹ |
| 5 | 6.7 | 8.829994167878 | 4.3×10⁻¹¹ | −1.6×10⁻⁶ | 4.8×10⁻⁹ |
| 5 | 6.7947 | 8.647486295852 | 5.1×10⁻¹¹ | −2.8×10⁻⁶ | 1.4×10⁻⁹ |
| 5 | 7 | 8.278286185236 | 4.5×10⁻¹¹ | +1.2×10⁻⁹ | 3×10⁻⁸ |
| 5 | 7.25 | 7.872585761614 | 7.2×10⁻¹¹ | none stored |  |
| 5 | 7.5 | 7.50878683515 | 2.2×10⁻¹⁰ | +1.1×10⁻⁹ | 2×10⁻⁹ |
| 6 | 4 | 22.3917254830072 | 1.9×10⁻¹² | none stored |  |
| 6 | 4.5 | 19.094945522126 | 2.3×10⁻¹¹ | none stored |  |
| 6 | 5 | 16.47940946966 | 2.1×10⁻¹⁰ | none stored |  |
| 6 | 6 | 12.375063753 | 3.7×10⁻⁸ | none stored |  |
| 6 | 7 | 9.65382118385 | 4.5×10⁻¹⁰ | none stored |  |

The stored values are the best rows that `hp/data/solutions_all_D.csv` had before. For solution 5 it had none below
D = 6.

## 3. Solution 6 down to D = 4

**The walk.** The first grid alone takes solution 6 from D = 8.25 down to 4 (`flow_period_walk6.csv`). The states at D =
8.25, 8, 7.5 and 7.4 were solved from stored ones. Each later D starts from the polynomial in D through the four or five
nearest solved states (`predict` with `cmin=-2`), in steps of 0.1 or less, with up to 30 damped Newton steps. The goal
of the Newton correction is 10⁻¹³ here and in every solve of this section, not the default 10⁻¹⁷: the correction stops
falling near 10⁻¹⁴. Every D of the walk ends SOLVED.

**Accepted periods.** At D = 7 and 6 the second grid stands against the first, at D = 5, 4.5 and 4 against the third
(28, 36 and 26 points, 24 pieces). At all five, starts with the half period moved by 0.1 % to both sides return, and
half the time steps (`cfl=2.5`) move the period by 2×10⁻¹² at most.

| D | first grid − second | second grid − third | error |
|---|---|---|---|
| 7 | +4.5×10⁻¹⁰ | not run | 4.5×10⁻¹⁰ |
| 6 | +3.7×10⁻⁸ | not run | 3.7×10⁻⁸ |
| 5 | −1.6×10⁻⁶ | −2.1×10⁻¹⁰ | 2.1×10⁻¹⁰ |
| 4.5 | −1.1×10⁻⁶ | −2.3×10⁻¹¹ | 2.3×10⁻¹¹ |
| 4 | +2.2×10⁻⁸ | −1.8×10⁻¹² | 1.9×10⁻¹² |

The difference of the first grid is not monotonic in D. Of these five it is largest at D = 5, and it changes sign
between D = 4.5 and 4. So at D = 5 and below the first grid only provides starts. The second grid is within 2.1×10⁻¹⁰ of
the third at D = 5, 4.5 and 4. At D = 6 and 7 the stated error is the difference from the first grid, which is probably
much more than the error of the second.

**Which solution it is.** The phase J on the light cone, the last column of `flow_period_cone.csv`, is 0.63, 1.95,
3.30, 4.70, 6.10 and 7.50 for solutions 1 to 6 at D = 4. The rate √2 dφ/d ln T at the center changes sign twice per
period in all six, so a count of its reversals does not tell them apart.

**Against the other coordinates.** At D = 7.2 the two Reiterer and Trubowitz solves of
[SIXTH_SOLUTION_RT.md](SIXTH_SOLUTION_RT.md) end 3.7×10⁻⁵ and 3.9×10⁻⁵ above this program's period.

## 4. Solution 4 from D = 5.39 to 8

Each of the 19 periods starts from a converged state of `solver/rt` and holds on the first and second grids, which
differ by 8×10⁻¹¹ at most (D = 5.39). No start was moved, and the last Newton correction of each solve is at most
6×10⁻¹⁴. The error is the difference of the grids and at least 10⁻¹². As a test, one start at D = 6.35 with the half
period 0.1 % too high returns to 8×10⁻¹⁵ of the second grid's value. Where a period was stored, the new one is within
2.4×10⁻⁸ of it (D = 6.6, stored with an error of 1.4×10⁻⁶).

## 5. Checks

**Independent periods.** They come from `solver/inner_conv/log_colloc.py --exact`, which solves on a grid in ln x with a
long piece at the light cone (raw I1326-s5exact-win2 b96880e2). The program was started at D = 6 and led upward in D.

| D | this program | independent program | difference | harmonics the other one leaves out |
|---|---|---|---|---|
| 6.125 | 10.1329627144704 | 10.1329627145037 | −3.3×10⁻¹¹ | 1×10⁻¹² |
| 6.25 | 9.8186308576631 | 9.8186308576636 | −5.3×10⁻¹³ | 6×10⁻¹³ |
| 6.6 | 9.0317519486692 | 9.0317519486929 | −2.4×10⁻¹¹ | 1×10⁻¹¹ |
| 7 | 8.2782861852361 | 8.2782861852458 | −9.7×10⁻¹² | 2×10⁻¹¹ |
| 7.5 | 7.5087868351458 | 7.5087868349211 | +2.2×10⁻¹⁰ | 2×10⁻¹⁰ |

The last column is the tail of the harmonics that the independent solve reports. The differences follow it, so most of
each comes from the other program's harmonics. At D = 6.125 its last Newton step is 3×10⁻¹⁰, larger than that tail (raw
I1326-s5exact2-win2). At D = 6 its Newton steps of 10⁻³ did not settle in seven iterations, so there is no independent
period there. `second_method.py --check` compares three of the rows.

**A smooth curve.** Each period of solution 5 from D = 6.25 to 6.8 lies within 1.3×10⁻⁹ of the polynomial in ln(D − 2)
through the 14 nearest others. The stored values miss the same curve by up to 2.8×10⁻⁶ (`flow_period.py smooth`; with
one stored value put in, `--mutate=stored`, it exits 1). This test needs no other program.

**Time steps.** Their error is separate from the grid's and is set by the bound on step × spectral radius, not by the
tolerance. Half the steps move D = 6.25 by 6×10⁻¹³ on the first grid and by 3×10⁻¹⁴ on the second, and D = 6 by
3×10⁻¹⁴. An earlier version of the bound, used for most rows of the table, left 4.4×10⁻¹² and 1.3×10⁻¹³ at D = 6.25.

**The unused field equation.** The flow does not use the equation for the change of the mass along ingoing light rays.
At D = 6.125 its largest residual for ln X > −1.5 is 5×10⁻¹¹, 2×10⁻¹³ and 2×10⁻¹⁶ on the three grids. The period moves
by 4×10⁻¹⁰ from the first to the second and by 3×10⁻¹³ to the third. With edges in double precision the last residual
rises to 9×10⁻¹⁶. It measures the grid only, not the time steps.

**The center.** Beside the reversal at the center the rate $`\sqrt2\,d\phi/d\ln T`$ has a pole of strength
$`1/\sqrt{D-1}`$. All accepted solutions have it to 1.4 %.

**Controls.** `flow_period.py check` exits 1 with each of `--mutate=period`, `error`, `moved`, `known`, `pole`, `bare`
(no row may do without moved starts) and `floor` (an error under 10⁻¹²). `flow_period.py selftest` solves D = 7 from a
period 0.1 % too high and exits 1 with each of `--mutate=edge`, `field`, `radius` and `stored`.

**A second Newton loop.** `solve ... engine=multi` gives the same pieces to the closed orbits of multishoot 16.0.0,
which has its own time steps, derivatives and Newton iteration. The field equations stay ours. On 14 accepted states of
solutions 4 and 5, each started with the half period moved by 0.1 %, the two loops agree in the period to 9×10⁻¹⁷
([flow_engines.csv](../solver/newmath/flow_engines.csv), `flow_engines.py check`; its four mutations fail). The
comparison was written with a version before the release, and the release repeats all 14 periods in every printed digit.
This tests the iteration and the time stepping, not the equations or the grids.

## 6. Is the period held

A field that is not smooth on the past light cone holds a part |v|^p, where v vanishes on the cone and
p = (D − 2)Δ/(4w), and such a field exists for every period nearby ([CENTER_FLIP.md](CENTER_FLIP.md)). A program that
lets this part in returns whatever period it is given, with a small residual. So a small residual alone does not show
that a period is determined.

**The test.** `solve ... hold=1` keeps h = Δ/2 at the start's value, takes its column out of the Jacobian and lowers the
residual by least squares. μ is the closing error per unit of H in the integral norm. A period is held when μ with h off
is far above μ with h free and grows in proportion to the shift. The shifts of 0.1 % start from the line through the
free solution and the one held 0.001 % off. `drift` also gives, from one Jacobian, the least μ per unit of h that holds
h off, to first order. A residual μ₀ then allows an error of 2μ₀/(μ per unit h) in the period.

![The closing error that stays when the period of each solution at D = 4 is held off its value](../solver/newmath/held.svg)

| solution | μ, h free | h held +0.001 % | +0.1 % | −0.1 % | μ per unit h | error that μ allows | stated error |
|---|---|---|---|---|---|---|---|
| 1 | 5.6×10⁻²⁷ | 3.1×10⁻⁷ | 3.1×10⁻⁵ | 3.1×10⁻⁵ | 1.8×10⁻² | 6×10⁻²⁵ | 6.4×10⁻¹⁴ |
| 2 | 1.5×10⁻²⁷ | 5.6×10⁻⁹ | 5.5×10⁻⁷ | 5.8×10⁻⁷ | 1.5×10⁻⁴ | 2×10⁻²³ | 1.7×10⁻¹² |
| 3 | 1.5×10⁻²⁷ | 3.1×10⁻¹¹ | 2.9×10⁻⁹ | 3.3×10⁻⁹ | 5.5×10⁻⁷ | 5×10⁻²¹ | 1.9×10⁻¹¹ |
| 4 | 1.1×10⁻²² | 4.8×10⁻¹⁴ | 4.2×10⁻¹² | not converged | 6.5×10⁻¹⁰ | 3×10⁻¹³ | 3.4×10⁻¹¹ |
| 5 | 2.7×10⁻²⁴ | not completed; 10⁻⁹ off: 4.0×10⁻²² | not completed | not run | 4.3×10⁻¹⁴ | 1.3×10⁻¹⁰ | 7.6×10⁻¹⁰ |
| 6 | 5.1×10⁻²¹ | not completed | not completed | not run | 3.9×10⁻¹⁷ | 3×10⁻⁴ | 1.9×10⁻¹² |

These are the first grid, and for solution 5 the second ([held.csv](../solver/newmath/held.csv) has both grids, but not
the second grid of solution 3, whose free solve was stopped after two steps; its μ per unit h is in the raw folder). At
a shift of 0.001 % the held solves agree with the first-order value to 0.2 %. The second grid gives the same μ per unit
h to 0.3 % for solutions 1 to 3, 1.7 times more for solution 4 and 14 times less for solution 6.

**Solutions 1 to 4 are held at 0.1 %** (*numerical evidence*), solution 4 at +0.1 % only.

**Solution 5 is held at 10⁻⁹ only.** Held that far off, its μ is 4.0×10⁻²², the first-order value to 0.01 % and 146
times the free solve's μ. That is under the factor of 1000 asked of the shifts of 0.001 %, and `verify` lists it as the
one such failure. With h set free from a start 10⁻⁹ off, it returns to its period within 10⁻¹⁸ and reaches μ =
6.6×10⁻²⁹.

**For solution 6 the test was not completed.** To first order its period can be off by 3×10⁻⁴ if all of the residual
lies along the weakest direction, and by 2×10⁻⁵ on the second grid. The residual that Newton's method leaves does not
lie there: to first order it moves the period by 2×10⁻¹⁶, and by 3×10⁻¹⁵ on the second grid. With h set free from a
start 10⁻⁹ off it returns within 1.3×10⁻¹⁵, and one more run from there within 3×10⁻¹⁶. No held solve of solution 6 was
run to its end. One at 0.1 % was stopped after one step, and those at 0.001 % and 10⁻⁹ after three and two steps, with μ
still falling. So this solution has the first-order value only.

That one more run raises μ from 2.4×10⁻²⁸ to 2.1×10⁻²², because it chooses its time steps afresh: on them the same state
has a largest residual of 3×10⁻¹⁹ before any correction, against 10⁻²⁵ on the steps it was solved on. The 3×10⁻⁴ above
is from the 5.1×10⁻²¹ of the table, and even 2.4×10⁻²⁸ would allow 1.2×10⁻¹¹ in the period, above the stated error.

**The cone settings.** μ per unit h does not depend on the number of powers at the cone: 64 in place of the first grid's
50 changes it by less than 6×10⁻⁵ of itself for solutions 3 and 6. It does depend on where the cone series is matched.
At x1 = 0.15, 0.2 and 0.3 it is 3.3×10⁻⁷, 5.5×10⁻⁷ and 1.9×10⁻⁶ for solution 3, and 1.5×10⁻¹⁷, 3.9×10⁻¹⁷ and 3.1×10⁻¹⁶
for solution 6. The period of solution 3 at x1 = 0.3 is 2.0×10⁻¹¹ higher than at 0.2, against a stated error of
1.9×10⁻¹¹. On this grid the period of solution 6 moves by −6×10⁻⁸ at x1 = 0.15 and by +9×10⁻⁹ at 0.3, of the size of the
first grid's error (section 3).

**Control.** `hold=1 blind=P` adds one unknown, the size of (1 − X²)^p in the closing error of one piece. Held 0.1 %
off, solutions 1 to 3 then reach μ = 1.4×10⁻²⁶, 1.6×10⁻²⁷ and 1.1×10⁻²⁶, the level of the free solve. So the test can
fail. For solution 4 this solve did not converge, and for 5 and 6 it was not run. One unknown is added for the one
removed, so the control shows that a part of this power can take the place of h. It does not show that the program
without it keeps out every part that is not smooth.

Being held is not being accurate: the error of the grid is separate (section 2).

```
python3 solver/newmath/held.py table solver/newmath/held.csv
python3 solver/newmath/held.py verify solver/newmath/held.csv     # --mutate=held and --mutate=blind exit 1
```

States and logs: raw I1326-held-mm5 in choptuik-large-d-raw3.

## 7. Open

- Below D = 6 no other program has a period of solution 5 yet. Below D = 7.4 none has one of solution 6.
- At D = 7.5 the two programs differ by 2.2×10⁻¹⁰, as much as the other one's harmonics leave out. A third grid with 24
  pieces moves the period here by 2×10⁻¹⁴. The independent solve with more harmonics would confirm it.
- A predicted start with a small residual can still fail, as at D = 6.35 from five solutions. Smaller steps in D work.
- Whether the same direction limits the solver behind the stored periods was not tested.
- `solver/rt` has no held period, so the test of section 6 was run with this program only.
- A bound for solution 6 that uses the direction of the residual, not only its size, is not made.
