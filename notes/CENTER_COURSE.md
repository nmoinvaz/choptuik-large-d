# The core gives no equation of its own for the rate of the center during a rest (#1326)

Notation as in [REST_LENGTH.md](REST_LENGTH.md) and [REST_GAIN_REVIEW.md](REST_GAIN_REVIEW.md): $`n = D - 2`$, h is half
the period, $`m^2 = 2 - n/4`$, $`w_0 = 2\,\mathrm{arcoth}\sqrt{D-1}`$, T the proper time left at the center, τ = −ln T,
F the rate $`\sqrt2\,d|\phi|/d\tau`$ at the center, z = ln(r/T) with T read where the center has the same field, and a
prime is d/dτ. $`w_\pm`$ and y are the fields of REST_GAIN_REVIEW.md section 1. A *rest* is the time between two
reversals, and a share is a part of h. Results are computed unless marked. Script
[center_course.py](../solver/newmath/center_course.py).

**The idea that was tested.** F is a free parameter of the steady self-similar core, so the core has no force of its
own. To second order in a slow drift a solvability condition would give $`F'' = c_1(F)\,F'^2 + c_2(F)\times`$ (incoming
wave). artanh(1/F) is straight in time when $`c_1 = 2F/(F^2-1)`$ and no wave comes in.

**Verdict.**

1. **There is no such equation** (*by hand*, sections 1 and 2). The core allows every course F(τ) and gives no
   condition. Only the wave that comes in from outside fixes F, and $`c_1`$ depends on the place where that wave is
   read.
2. **The straight line of artanh(1/F) at D 4 is no law of the core.** At D 5 the best curve of its family changes from
   solution to solution (section 3).
3. **A condition on the past light cone knows something of the shape** (*formal*, then computed; section 4). The field
   of a solution is smooth there for every power, not only for the one that gives the gain of the loop. The next power
   gives one complex condition. From solution 5 on, D 4 to 5, it brings a wrong course 3.5 to 17 times closer to the
   solved one in six of seven cases on the inner curve. A power that no solution allows brings 0.8 to 1.3. It fails for
   solutions 3 and 4, and it gives two numbers of the shape, not the course.

![Left: the factor in front of F'^2 against the place where the incoming wave is read. Right: the course of solution 5, a cubic with the same ends, and the cubic changed until the condition on the light cone holds](../solver/newmath/center_course.svg)

## 1. No condition from the core (*by hand*)

**Every source has a solution.** Linearize about the steady core of rate F, with the time dependence
$`e^{\lambda\tau}`$. A regular center leaves one free number, the change of F. So the equations can be integrated
outward for every λ and every source. The operator has no adjoint zero mode that decays, and the slow expansion

```math
U = \Phi_F + F'\,Y_1 + F''\,Y_2 + F'^2\,Y_3 + \dots
```

exists for every course F(τ).

**The incoming wave fixes F.** $`w_+`$ runs inward for F > 1, and its value at a place Z outside the core is free data.
Read there, the expansion is

```math
w_+(Z,\tau) = W_0(F) + W_1 F' + W_2 F'' + W_3 F'^2 ,
```

so $`c_1 = -W_3/W_2`$ and $`c_2 = 1/W_2`$ at that Z. There is also a term $`W_1F'`$, of lower order than the two that
were asked for, and every coefficient depends on Z.

**Far out they have no limit.** With $`\delta y = e^{S}`$ the linear tail obeys
$`S_z^2 + nS_z + 2n = (S_z+S_\tau)^2/F^2`$ to leading order. So

```math
S = gz + \beta F' z^2 + (\gamma F'' + \delta F'^2)\,z^3 + \dots ,\qquad p = \frac{2g}{F^2} - 2g - n ,
```

```math
\beta = -\frac{g\,g_F}{F^2p},\qquad \gamma = -\frac{2g\beta}{3F^2p},\qquad
\delta = -\frac1{3p}\Big[\frac{2g\beta_F + (2\beta+g_F)^2}{F^2} - 4\beta^2\Big].
```

$`W_2`$ grows like $`z^3`$ and $`W_3`$ like $`\beta^2z^4/2`$, times $`e^{gz}`$ with a complex g. So $`-W_3/W_2`$ grows
like z and passes through every value.

**F is not separated from the other perturbations.** The tail of a perturbation is $`e^{\gamma(\lambda)z}`$ with

```math
(F^2-1)\gamma^2 + (nF^2-2\lambda)\gamma + 2nF^2-\lambda^2 = 0 .
```

Its two roots fall off alike where $`(\lambda-\frac n2)^2`$ is real and below $`n\,m^2(F^2-1)`$: on a piece of the real
axis and on the line Re λ = n/2. In a wide box the growth rates gather there. The piece holds λ = 0 exactly when
$`F^2 > 8/(10-D)`$, the condition for endless light rings in [CORE_RINGS.md](CORE_RINGS.md). At D 4 to 5 F is above that
during the whole rest. So the change of F is one of a continuous family, and the others grow faster, up to
$`\frac n2 + m\sqrt{n(F^2-1)}`$.

## 2. The coefficients

The expansion was integrated from the field equations. $`Y_1`$ is that of `rest_gain_held.py` within 8×10⁻⁸ (D 4 and 5),
and the powers of z are those by hand within 1 % at D 4 and 6 % at D 5 (`drift`).

$`-W_3/W_2`$ over $`2F/(F^2-1)`$; a straight line of artanh(1/F) needs 1:

| D | F | Z = 0.6 | 1 | 2 | 3 |
|---|---|---|---|---|---|
| 4 | 1.5 | 0.57 | −0.05 | −1.26 | −0.61 |
| 4 | 2 | 0.74 | 0.68 | 0.75 | 1.47 |
| 4 | 3 | 0.91 | 1.10 | 0.84 | −0.68 |
| 5 | 1.5 | 0.60 | 0.11 | 0.80 | 0.19 |
| 5 | 2 | 0.75 | 0.73 | 1.19 | 1.16 |
| 5 | 3 | 0.94 | 1.18 | 0.97 | 2.26 |

Between these places it has poles, where $`W_2`$ vanishes. Near Z = 0.6 it lies between 0.57 and 0.94. That is why the
idea looks close to right: a center that obeyed this alone would have F not far from the straight line.

**The sizes along the solutions** (`parts`, D 4, solutions 3 to 6, shares 0.2 to 0.55). At Z = 0.6 the term $`W_1F'`$ is
the largest, 0.008 to 0.012 against 0.002 to 0.008 for the other two. At Z = 1 it nearly vanishes (0.0004) for all four
solutions, since $`W_1`$ has a zero close to Z = 1 for F from 1.6 to 2.5. We found no reason for that.

## 3. The courses

The family $`F'' = kF\,F'^2/(F^2-1)`$ holds the two laws by hand: k = 2 is artanh(1/F) straight in time, and k = 3 is a
center at a constant distance from the fixed point of the boost. The table gives the best k between 0.15 and 0.6 of the
rest, and how far the curve that should be straight is off, as a part of its range (`line`).

| D | solution | best k | off | k = 2 | k = 3 | the core's $`c_1`$ at Z = 0.6 | at Z = 1 |
|---|---|---|---|---|---|---|---|
| 4 | 3 | 2.53 | 1.7 % | 3.7 % | 3.3 % | 6.2 % | 7.5 % |
| 4 | 4 | 2.05 | 2.3 % | 2.5 % | 7.0 % | 5.8 % | 7.9 % |
| 4 | 5 | 2.08 | 0.6 % | 0.8 % | 6.2 % | 4.3 % | 6.7 % |
| 4 | 6 | 1.92 | 0.4 % | 0.5 % | 6.9 % | 3.8 % | 6.3 % |
| 4.5 | 4 | 2.18 | 1.3 % | 2.0 % | 3.7 % | 5.0 % | 6.7 % |
| 4.5 | 5 | 1.68 | 1.6 % | 2.9 % | 7.2 % | 3.3 % | 5.6 % |
| 4.5 | 6 | 1.56 | 1.4 % | 3.5 % | 7.8 % | 2.0 % | 4.5 % |
| 5 | 4 | 4.03 | 1.4 % | 9.5 % | 4.7 % | 13.1 % | 15.9 % |
| 5 | 5 | 2.38 | 1.4 % | 3.2 % | 2.6 % | 6.6 % | 9.4 % |
| 5 | 6 | 1.55 | 1.1 % | 1.8 % | 5.3 % | 2.3 % | 5.2 % |
| 5 | 7 | 1.30 | 0.9 % | 3.2 % | 6.8 % | 1.0 % | 4.1 % |

- **No one k.** At D 5 it falls from 4.0 to 1.3 from solution 4 to 7. At D 4 it stays near 2 from solution 4 on.
- **The function that the core's own $`c_1`$ would make straight** is $`\int\exp(-\int c_1)\,dF`$, with the wave and
  $`W_1F'`$ left out. At D 4 the data like it less than artanh(1/F). At D 4.5 and 5 they like it better only at the
  longest rest of each, solution 6 and 7. It gets better with each solution at every D. Whether very long rests obey it
  is open. It was not forecast.

## 4. The condition on the light cone

**The set** (*formal*). REST_LENGTH.md section 1 asks that one power on the past light cone be absent,
$`\lambda_0 = \mu + i\pi/w_0`$ with $`\mu = nh/2w_0`$. The same must hold for all of them,
$`\lambda_q = \mu + i\pi(2q+1)/w_0`$:

```math
I_q[F] = \int_{\rm rest}(\Psi\,\partial_n\varphi_q-\varphi_q\,\partial_n\Psi)\,ds
       = 8\,\Theta\,e^{-nh}\,e^{\lambda_q(\vartheta+w_0/2)} ,\qquad \varphi_q = e^{\lambda_q\eta}J_{-\lambda_q}(m\rho) .
```

The left side follows from the course alone, by $`\Phi_F + F'Y_1`$ at the place of the center and the factor of the
later reversals. One complex number for each q is as much as one real function over half a period.

**How the first three fare at D 4** (`powers`, solutions 3 to 6, up to 0.7 of the rest).

| q | left over right | largest running sum over right |
|---|---|---|
| 0 | 0.99 to 1.05 at −0.01 to +0.03 of a turn | 1 |
| 1 | 230 to 1700 | 4000 |
| 2 | 1×10⁶ to 6×10⁶ | 1×10⁷ to 2×10⁷ |

q = 0 is the gain of the loop, known before. For q = 1 the right side is 1/4000 of the sum that has to cancel, far below
the error of the first order in the drift. So its value cannot be read, as REST_LENGTH.md had found with the steady tail
(`modes`). What can be read is that the sum has to vanish on its own scale: $`I_1 = 0`$.

**The test** (`shape`). Given are h, A, the place of the center and the course outside 0.05 to 0.7 of the rest. Inside
stands the cubic through f and F at both ends. To it are added $`\sin^2\pi u`$ and $`\sin^2\pi u\cos\pi u`$, u running
from 0 to 1, so that $`I_1 = 0`$, summed up to 0.8 of the rest. These are two real unknowns and two real equations. The
two shapes cannot reach the solved course, so the distance is taken from the best course that they can give (rms of F):

| D | solution | the cubic | $`I_1 = 0`$ on z = 0.6 | on z = 1 | wrong power, z = 0.6 | z = 1 |
|---|---|---|---|---|---|---|
| 4 | 5 | 0.125 | 0.023 | 0.034 | 0.099 | 0.070 |
| 4 | 6 | 0.072 | 0.010 | 0.020 | 0.088 | 0.054 |
| 4.5 | 5 | 0.143 | none | 0.063 | 0.112 | 0.082 |
| 4.5 | 6 | 0.110 | 0.031 | 0.033 | 0.093 | 0.076 |
| 5 | 5 | 0.120 | 0.007 | none | 0.090 | 0.079 |
| 5 | 6 | 0.122 | 0.011 | 0.059 | 0.099 | 0.091 |
| 5 | 7 | 0.111 | 0.021 | 0.051 | 0.091 | 0.097 |
| *4* | *4* | 0.190 | 0.182 | 0.071 | | |
| *4.5* | *4* | 0.160 | none | 0.085 | none | 0.075 |
| *5* | *4* | 0.083 | 0.032 | 0.050 | 0.070 | none |
| *4* | *3* | 0.247 | 0.132 | 0.130 | | |

*None:* Newton's method found no zero from the cubic. From the solved course it finds one for solution 5 at D 4.5, 0.029
away. The wrong power lies half way between q = 1 and 2.

- **From solution 5 on** the course from $`I_1 = 0`$ on z = 0.6 is 3.5 to 17 times closer than the cubic in six of seven
  cases. The wrong power brings 0.8 to 1.3. On z = 1 it is 2.1 to 3.7, again in six of seven, against 1.1 to 1.8.
- **Where the sum stops.** For solutions 5 and 6 at D 4 the distance hardly moves for ends from 0.75 to 0.85: 0.023,
  0.023, 0.032 and 0.008, 0.010, 0.016 on z = 0.6. At 0.7 the sum is not finished. With sum and stretch both ending at
  0.6 the result on z = 0.6 is worse than the cubic.
- **Solutions 3 and 4 fail.** There the distance grows with the length of the sum, and little is gained. Their rests are
  short, and the first order in the drift is less good.
- **The curve matters at D 5,** where z = 1 comes close to the turning point of the wave, as for q = 0.
- **What it knows.** With h 5 % too long the distance is 0.06 to 0.08 for solutions 5 and 6 at D 4. Mass 2 in place of
  1.5 gives 0.02 to 0.06 and no drift term 0.01 to 0.06, close to the right ones on z = 0.6. So $`I_1 = 0`$ feels the
  period and the power, and hardly the mass.
- **The next power adds nothing.** With $`I_1 = I_2 = 0`$ and four shapes F is off by 0.06 to 0.10.

So $`I_1 = 0`$ is a second condition of the same origin as the gain of the loop. It gives two numbers of the shape,
given the rest of the course. **It is no equation for the whole course.**

*Not tried:* with artanh(1/F) a straight line of two unknown numbers, h and A, the two complex conditions $`I_0 = T_0`$
and $`I_1 = 0`$ are four equations for four unknowns. The first 15 % of the rest and its end would still have to be
given.

## 5. Predictions and outcomes

Each was committed before its run (the commits f20547d42 to the last one of wip/i1326-center-course).

| prediction | outcome |
|---|---|
| $`c_1 = 2F/(F^2-1)`$ fails; at F = 2 the values at Z = 0.6 to 3 differ by more than a factor of 2 | held, barely: 0.68 to 1.47 at D 4. At F = 1.5 the sign changes |
| $`W_1F'`$ is the largest term at Z = 0.6 and 1 | held at 0.6, **missed** at 1, where $`W_1`$ has a zero |
| all rates of a core in a box lie on a piece of the real axis | **missed**: many are complex, near Re λ = n/2. Section 1 had left out that line |
| the best k differs between D 4 and 5 by more than 0.3 and is not one number at D 5 | held |
| q = 1 holds within 25 % and 0.1 of a turn | **missed**: not readable. `modes` of REST_LENGTH.md had shown that before, which I had overlooked |
| $`I_1 = 0`$ from the solved course gives F within 0.05 for solutions 5 and 6 and is off by more than 0.1 with h 5 % too long | first part held, second **missed** (0.07 to 0.15) |
| the same from a cubic, 0.1 to 0.7: three times closer than the cubic | **missed**: the cubic alone is within 0.03 to 0.04 there |
| 0.05 to 0.7: F within 0.05 for solutions 4 to 6 | **missed**: 0.12 to 0.14, 0.07 to 0.08, 0.04. The two shapes allow no better than 0.11, 0.07, 0.03 |
| the core's own $`c_1`$ fits D 4 worse than artanh(1/F), and D 5 not better throughout | held |
| sum up to 0.7: a third of the cubic's distance at D 4.5, D 5 open | **missed** at D 4.5 (two of four) |
| the distance settles with the end of the sum and stays under a third from 0.7 to 0.8 | held, but for 0.024 of 0.073 at 0.7 |
| sum up to 0.8: under a third at D 4.5 on both curves, at D 5 on z = 0.6 only | D 5 held, D 4.5 held for solution 6 and **missed** for 5 |

The distance from the best course of the two shapes was brought in after the fourth run.

## 6. Checks

| command | a plain run | negative control, exit 1 |
|---|---|---|
| `drift` | $`Y_1`$ against a second program, all orders against the powers by hand | `order` |
| `spectrum` | the fastest rate in a wide box is that by hand within 0.05 | `n`: n = 3 in place of 2, and the reverse |
| `parts` | the term of first order is the largest at Z = 0.6 | |
| `line` | D 4 straight within 1 %, no one k at D 5 | `rate` |
| `powers` | q = 0 within 10 % and 0.05 of a turn | `n`, `period` |
| `shape` | the table above, D 4 passes. `--D=4.5` and `--D=5` exit 1: their bar is missed | `index`, `period` |
| `plot --check` | the picture is that of the table | |

`shape --mutate=mass` and `steady` exit 1 too, but only on z = 1. Shared with REST_LENGTH.md: the plane, `flux`, the
place of the center and the factor of the later reversals.

```bash
uv run --with numpy --with scipy --with mpmath --with python-flint python3 solver/newmath/center_course.py drift
```

## 7. For the table of relations

| thing_a | thing_b | relation | kind | status | valid for | how well |
|---|---|---|---|---|---|---|
| rate of the center during a rest | steady self-similar core | The core gives no equation of its own for the rate. Only the wave that comes in fixes it, and the factor of F′² depends on where that wave is read. | none | refuted | D 4 and 5 | by hand; the coefficients integrated |
| shape of the center's course during a rest | smoothness of the field on the past light cone | The next power after that of the loop (R276) has to vanish as well. This gives two numbers of the shape when the rest of the course is given. | condition | numerical evidence | solutions 5 and 6, D 4 to 5; 7, D 5 | 3.5 to 17 times closer than a cubic in six of seven cases on one curve, a wrong power 0.8 to 1.3; fails for solutions 3 and 4 |

R289 (artanh(1/F) straight at D 4) stays, with the remark that the core does not give it.
