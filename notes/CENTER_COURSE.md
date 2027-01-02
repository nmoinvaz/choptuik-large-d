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

1. **There is no such equation** (*by hand*, sections 1 and 2). The core allows every course F(τ) and gives no condition.
   Only the wave that comes in from outside fixes F, and $`c_1`$ depends on the place where that wave is read.
2. **The straight line of artanh(1/F) at D 4 is no law of the core.** At D 5 the best curve of its family changes from
   solution to solution (section 3).
3. **A condition on the past light cone knows something of the shape** (*formal*, then computed; section 4). The field of
   a solution is smooth there for every power, not only for the one that gives the gain of the loop. The next power, one
   complex number, brings a wrong course 1.6 to 8.6 times closer to the solved one on the inner curve at D 4 to 5. A power
   that no solution allows brings 0.7 to 1.3. But it missed the bar that was set before, and it gives two numbers of the
   shape, not the course.

![Left: the factor in front of F'^2 against the place where the incoming wave is read. Right: the course of solution 5, a cubic with the same ends, and the cubic changed until the condition on the light cone holds](../solver/newmath/center_course.svg)

## 1. No condition from the core (*by hand*)

**Every source has a solution.** Linearize about the steady core of rate F, with the time dependence
$`e^{\lambda\tau}`$. A regular center leaves one free number, the change of F. So the equations can be integrated outward
for every λ and every source. The operator has no adjoint zero mode that decays, and the slow expansion

```math
U = \Phi_F + F'\,Y_1 + F''\,Y_2 + F'^2\,Y_3 + \dots
```

exists for every course F(τ).

**The incoming wave fixes F.** $`w_+`$ runs inward for F > 1, and its value at a place Z outside the core is free data.
Read there, the expansion is

```math
w_+(Z,\tau) = W_0(F) + W_1 F' + W_2 F'' + W_3 F'^2 ,
```

so $`c_1 = -W_3/W_2`$ and $`c_2 = 1/W_2`$ at that Z. There is also a term $`W_1F'`$, of lower order than the two that were
asked for, and every coefficient depends on Z.

**Far out they have no limit.** With $`\delta y = e^{S}`$ the linear tail obeys
$`S_z^2 + nS_z + 2n = (S_z+S_\tau)^2/F^2`$ to leading order. So

```math
S = gz + \beta F' z^2 + (\gamma F'' + \delta F'^2)\,z^3 + \dots ,\qquad p = \frac{2g}{F^2} - 2g - n ,
```

```math
\beta = -\frac{g\,g_F}{F^2p},\qquad \gamma = -\frac{2g\beta}{3F^2p},\qquad
\delta = -\frac1{3p}\Big[\frac{2g\beta_F + (2\beta+g_F)^2}{F^2} - 4\beta^2\Big].
```

$`W_2`$ grows like $`z^3`$ and $`W_3`$ like $`\beta^2z^4/2`$, times $`e^{gz}`$ with a complex g. So $`-W_3/W_2`$ grows like
z and passes through every value.

**F is not separated from the other perturbations.** The tail of a perturbation is $`e^{\gamma(\lambda)z}`$ with

```math
(F^2-1)\gamma^2 + (nF^2-2\lambda)\gamma + 2nF^2-\lambda^2 = 0 .
```

Its two roots fall off alike where $`(\lambda-\frac n2)^2`$ is real and below $`n\,m^2(F^2-1)`$: on a piece of the real
axis and on the line Re λ = n/2. In a wide box the growth rates gather there. The piece holds λ = 0 exactly when
$`F^2 > 8/(10-D)`$, the condition for endless light rings in [CORE_RINGS.md](CORE_RINGS.md). F is above that during the
whole rest. So the change of F is one of a continuous family, and the others grow faster, up to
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

Between these places it has poles, where $`W_2`$ vanishes. Near Z = 0.6 it lies between 0.57 and 0.94. That is why the idea
looks close to right: a center that obeyed this alone would have F not far from the straight line.

**The sizes along the solutions** (`parts`, D 4, solutions 3 to 6, shares 0.2 to 0.55). At Z = 0.6 the term
$`W_1F'`$ is the largest, 0.008 to 0.012 against 0.002 to 0.008 for the other two. At Z = 1 it nearly vanishes (0.0004) for
all four solutions, since $`W_1`$ has a zero close to Z = 1 for F from 1.6 to 2.5. We found no reason for that.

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
  $`W_1F'`$ left out. At D 4 the data like it less than artanh(1/F). At D 4.5 and 5 they like it better only at the longest
  rest of each, solution 6 and 7. It gets better with each solution at every D. Whether very long rests obey it is open. It
  was not forecast.

## 4. The condition on the light cone

**The set** (*formal*). REST_LENGTH.md section 1 asks that one power on the past light cone be absent,
$`\lambda_0 = \mu + i\pi/w_0`$ with $`\mu = nh/2w_0`$. The same must hold for all of them,
$`\lambda_q = \mu + i\pi(2q+1)/w_0`$:

```math
I_q[F] = \int_{\rm rest}(\Psi\,\partial_n\varphi_q-\varphi_q\,\partial_n\Psi)\,ds
       = 8\,\Theta\,e^{-nh}\,e^{\lambda_q(\vartheta+w_0/2)} ,\qquad \varphi_q = e^{\lambda_q\eta}J_{-\lambda_q}(m\rho) .
```

The left side follows from the course alone, by $`\Phi_F + F'Y_1`$ at the place of the center and the factor of the later
reversals. One complex number for each q is as much as one real function over half a period.

**How the first three fare at D 4** (`powers`, solutions 3 to 6, up to 0.7 of the rest).

| q | left over right | largest running sum over right |
|---|---|---|
| 0 | 0.99 to 1.05 at −0.01 to +0.03 of a turn | 1 |
| 1 | 230 to 1700 | 4000 |
| 2 | 1×10⁶ to 6×10⁶ | 1×10⁷ to 2×10⁷ |

q = 0 is the gain of the loop, known before. For q = 1 the right side is 1/4000 of the sum that has to cancel, far below the
error of the first order in the drift. So its value cannot be read, as REST_LENGTH.md had found with the steady tail
(`modes`). What can be read is that the sum has to vanish on its own scale: $`I_1 = 0`$.

**The test** (`shape`). Given are h, A, the place of the center and the course outside 0.05 to 0.7 of the rest. Inside
stands the cubic through f and F at both ends. To it are added $`\sin^2\pi u`$ and $`\sin^2\pi u\cos\pi u`$, u running from 0
to 1, so that $`I_1 = 0`$. Two real unknowns, two real equations. These shapes cannot reach the solved course, so the
distance is taken from the best course that they can give (rms of F):

| D | solution | the cubic | $`I_1 = 0`$ on z = 0.6 | on z = 1 | wrong power, z = 0.6 | z = 1 |
|---|---|---|---|---|---|---|
| 4 | 3 | 0.248 | 0.070 | 0.124 | 0.184 | 0.132 |
| 4 | 4 | 0.191 | 0.087 | 0.049 | 0.217 | 0.111 |
| 4 | 5 | 0.125 | 0.036 | 0.016 | 0.123 | 0.091 |
| 4 | 6 | 0.073 | 0.024 | 0.007 | 0.105 | 0.072 |
| 4.5 | 4 | 0.161 | none | 0.083 | 0.140 | none |
| 4.5 | 5 | 0.144 | 0.038 | 0.055 | 0.131 | 0.108 |
| 4.5 | 6 | 0.111 | 0.068 | 0.031 | 0.105 | 0.095 |
| 5 | 4 | 0.083 | 0.016 | 0.064 | 0.083 | 0.069 |
| 5 | 5 | 0.121 | 0.014 | none | 0.096 | none |
| 5 | 6 | 0.123 | 0.033 | 0.068 | 0.100 | 0.307 |
| 5 | 7 | 0.111 | 0.043 | 0.069 | 0.102 | 0.115 |

*None:* Newton's method found no zero. The wrong power lies half way between q = 1 and 2.

- **On z = 0.6** the cubic is 1.6 to 8.6 times as far off as the course from $`I_1 = 0`$ (ten cases), and 0.7 to 1.3 times with the
  wrong power (eleven cases). The two ranges do not meet.
- **On z = 1** they do, 1.3 to 10.4 against 0.4 to 1.9. At D 5 the curve comes close to the turning point of the wave, as
  for q = 0.
- **The bar set before was missed.** It was a third of the cubic's distance for solutions 5 and up on both curves. Three of
  four pass at D 4, two of four at D 4.5 and two of six at D 5.
- **What it does not know.** With h 5 % too long it gains as little as with the wrong power (0.08 to 0.09 and 0.07 to 0.10 for
  solutions 5 and 6, D 4, on a slightly longer stretch). But mass 2 in place of 1.5, or the drift term left out, changes
  little: 0.01 to 0.04. So $`I_1 = 0`$ feels the period, and hardly the mass.
- **The next power adds nothing.** With $`I_1 = I_2 = 0`$ and four shapes F is off by 0.03 to 0.14 for solutions 5 and 6, and
  solution 4 has no zero.

*Seen at 09:10 UTC:* with the stretch and the sum ending at 0.6 in place of 0.7, $`I_1 = 0`$ on z = 0.6 is worse than the cubic (0.18
against 0.11 for solution 5, 0.14 against 0.05 for 6), at 0.65 hardly better, at 0.75 better by 2 and 14. **Seventh forecast, before its
run:** keep the stretch 0.05 to 0.7 and stop the sum at 0.65, 0.7, 0.75, 0.8 and 0.85, with the solved course after 0.7, solutions 5 and 6, D 4.
If $`I_1 = 0`$ is an equation for the course, the distance settles as the sum gets longer and stays under a third of the cubic's from 0.7 to
0.8 on both curves. If it jumps about, the agreement at 0.7 was the choice of the end, and the third point of the verdict goes.

*Seen at 09:16 UTC:* it settles. Solution 5: 0.036, 0.023, 0.023 on z = 0.6 and 0.016, 0.030, 0.034 on z = 1 for ends 0.7, 0.75, 0.8, the
cubic 0.125. Solution 6: 0.024, 0.008, 0.010 and 0.007, 0.016, 0.020, the cubic 0.072. (The run at 0.65 had a wrong cubic and does not count.)
**Eighth forecast, before its run:** D 4.5 and 5 with the sum up to 0.8. At D 4.5 solutions 5 and 6 are under a third of the cubic's distance on
both curves. At D 5 solutions 5, 6 and 7 are on z = 0.6, and z = 1 stays bad there. With four shapes and $`I_1 = I_2 = 0`$, D 4, the sum up to 0.8, I
expect no gain over two shapes.
