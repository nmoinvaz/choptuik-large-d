# Is there an equation for the rate of the center during a rest? (#1326)

Notation as in [REST_LENGTH.md](REST_LENGTH.md) and [REST_GAIN_REVIEW.md](REST_GAIN_REVIEW.md): $`n = D - 2`$, h is half
the period, $`m^2 = 2 - n/4`$, $`w_0 = 2\,\mathrm{arcoth}\sqrt{D-1}`$, T the proper time left at the center, τ = −ln T,
F the rate $`\sqrt2\,d|\phi|/d\tau`$ at the center, z = ln(r/T) with T read where the center has the same field, and a
prime is d/dτ. $`w_\pm`$ and y are the fields of REST_GAIN_REVIEW.md section 1. Results are computed unless marked.

**The idea to test.** F is a free parameter of the steady self-similar core, so the core has no force of its own. To
second order in a slow drift a solvability condition would give $`F'' = c_1(F)\,F'^2 + c_2(F)\times`$ (incoming wave).
artanh(1/F) is a straight line in time exactly when $`c_1 = 2F/(F^2-1)`$ and nothing comes in.

## 1. By hand, before any number (2027-01-02)

**No condition follows from the core.** Linearize about the steady core of rate F, with the time dependence
$`e^{\lambda\tau}`$. A regular center leaves one free number, the change of F. So the equations can be integrated outward
for every λ and every source. Each source has a solution, and the operator has no adjoint zero mode that decays. The
slow expansion

```math
U = \Phi_F + F'\,Y_1 + F''\,Y_2 + F'^2\,Y_3 + \dots
```

exists for **every** course F(τ).

**What fixes F is the wave that comes in.** $`w_+`$ runs inward for F > 1. Its value at a place Z outside the core is
free data. Reading the expansion there gives

```math
w_+(Z,\tau) = W_0(F) + W_1 F' + W_2 F'' + W_3 F'^2 ,
```

so that $`c_1 = -W_3/W_2`$ and $`c_2 = 1/W_2`$ at that Z. Two things differ from the idea. There is a term
$`W_1F'`$, of lower order than the two that were asked for. And all coefficients depend on Z.

**They have no limit far out.** With $`\delta y = e^{S}`$ the linear tail obeys
$`S_z^2 + nS_z + 2n = (S_z+S_\tau)^2/F^2`$ to leading order, and so

```math
S = gz + \beta F' z^2 + (\gamma F'' + \delta F'^2)\,z^3 + \dots ,\qquad p = \frac{2g}{F^2} - 2g - n ,
```

```math
\beta = -\frac{g\,g_F}{F^2p},\qquad \gamma = -\frac{2g\beta}{3F^2p},\qquad
\delta = -\frac1{3p}\Big[\frac{2g\beta_F + (2\beta+g_F)^2}{F^2} - 4\beta^2\Big].
```

$`W_2`$ grows like $`z^3`$ and $`W_3`$ like $`\beta^2z^4/2`$, times $`e^{gz}`$ with a complex g. So $`-W_3/W_2`$ grows like
z and passes through every value. In the exponent the ratio −δ/γ is finite, but complex.

**Why the projection does not exist.** The tail of a disturbance is $`e^{\gamma(\lambda)z}`$ with

```math
(F^2-1)\gamma^2 + (nF^2-2\lambda)\gamma + 2nF^2-\lambda^2 = 0 ,
```

and its two roots have the same real part for $`|\lambda - \tfrac n2| < m\sqrt{n(F^2-1)}`$. This is the continuous spectrum
of the core. It holds λ = 0 exactly when $`F^2 > 8/(10-D)`$, the condition for endless light rings in CORE_RINGS.md. The
zero mode ∂Φ/∂F is then not separated from the rest of the spectrum, and a wave that comes in is not answered by F alone.

## 2. What takes its place (*formal*)

The field of a solution is smooth on the past light cone. REST_LENGTH.md uses this for one power
$`\lambda_0 = \mu + i\pi/w_0`$. It holds for every power $`\lambda_q = \mu + i\pi(2q+1)/w_0`$, q = 0, 1, 2, …:

```math
I_q[F] = \int_{\rm rest}(\Psi\,\partial_n\varphi_q-\varphi_q\,\partial_n\Psi)\,ds
       = 8\,\Theta\,e^{-nh}\,e^{\lambda_q(\vartheta+w_0/2)} ,\qquad \varphi_q = e^{\lambda_q\eta}J_{-\lambda_q}(m\rho) .
```

The left side is a functional of the course alone, by $`\Phi_F + F'Y_1`$ at the place of the center. One complex number
for each q ≥ 0 is as much as one real function over a half period. So this set is an equation for the course. It is not
local in time: each q weighs a stretch of the rest.

## 3. Forecast, committed before any comparison

1. **$`c_1 = 2F/(F^2-1)`$ fails,** at D 4 and at D 5, because there is no such function. At Z = 0.6, 1, 2 and 3 the values of
   $`-W_3/W_2`$ at F = 2 differ by more than a factor of 2 among each other, or change sign.
2. $`W_1F'`$ is larger than $`W_2F''`$ and $`W_3F'^2`$ over the middle of a rest at Z = 0.6 and 1, D 4, solutions 3 to 6.
3. The disturbances of a core in a box, $`w_+(Z) = 0`$, all grow at rates inside the segment of section 1, and their number
   rises with Z by $`\frac{1}{\pi}|{\rm Im}\,g|`$ per unit of Z at least. With n = 3 in place of 2 the segment is wrong: this must fail.
4. Then the straight line at D 4 is no law of the core. The family $`F'' = kF F'^2/(F^2-1)`$ has k = 2 for a straight
   artanh(1/F) and k = 3 for a center at a constant distance from O (by hand). I expect the best k at D 5 to differ from the
   one at D 4 by more than 0.3, and not to be the same for solutions 4 to 7.
5. **The set of section 2.** With nothing fitted, q = 1 holds at solutions 5 and 6, D 4, within 25 % and 0.1 of a turn, on
   ln(r/T) = 0.6 and 1. I am not sure of this one: the weight of q = 1 may sit at the end of the rest, where the core is not
   steady. If it fails there, the set is no usable equation either.

**A second forecast, after the first runs of `powers`.** Seen so far: for q = 1 the running sum of $`I_1`$ grows to about 4000
times $`T_1`$ and falls back to a few hundred at 0.7 of the rest. So $`I_1 = T_1`$ cannot be read, but it says that the whole
course makes $`I_1`$ vanish on its own scale. That is an equation for the shape. Test: keep h, A, the place of the center and the
course outside 0.1 to 0.7 of the rest. Inside add to the field f the two shapes $`\sin^2\pi u`$ and $`\sin^2\pi u\cos\pi u`$, u running from 0
to 1, and solve $`I_1 = 0`$, end at 0.7, on ln(r/T) = 0.6 and on 1. Forecast: the rate F that comes out is within 0.05 (rms) of
the solved one for solutions 5 and 6, D 4, and farther off for 3. With h 5 % too long it is off by more than 0.1. I give it an even chance:
the sum left over at 0.7 is 7 % of the largest one, and how much shape that stands for I have not calculated.

*Seen at 08:32 UTC:* 0.034 and 0.019 for solution 5, 0.020 and 0.012 for 6, 0.022 and 0.043 for 4, 0.07 and 0.11 for 3. This started
from the solved course. **Third forecast, before its run:** start inside 0.1 to 0.7 from the cubic that only has the solved f and F at the
two ends, and solve $`I_1 = 0`$ with the same two shapes, and $`I_1 = I_2 = 0`$ with four, $`\sin^2\pi u\cos j\pi u`$, j = 0 to 3. With two
shapes F comes within 0.06 (rms) of the solved one for solutions 5 and 6 and is at least three times closer than the cubic. If the cubic
is as close by itself, the test of 08:32 says nothing. With four shapes I expect it to be closer again for solution 6.

*Outcome of the third, 08:35 UTC: missed.* The cubic alone is within 0.031 (solution 5) and 0.043 (6). $`I_1 = 0`$ gives 0.026 to
0.032 and 0.021 to 0.022. So the ends did most of the work, and the numbers of 08:32 say little. **Fourth forecast, before its run:** the
same from 0.05 to 0.7, where the cubic has to cover the steep start. If $`I_1 = 0`$ knows the shape, F stays within 0.05 (rms) for
solutions 4 to 6 while the cubic is off by more than 0.1. If F is then off by about as much as the cubic, $`I_1 = 0`$ is no useful equation.
Two shapes may be too few for the steep start; four shapes with $`I_1 = I_2 = 0`$ are run beside it and count as the same test.

*Outcome of the fourth, 08:41 UTC: missed, but not empty.* See section 5.

**Fifth forecast, before its run (the question which function of F would be straight by my $`c_1`$).** Take $`c_1 = -W_3/W_2`$ at
ln(r/T) = 0.6 and at 1, and leave the wave and $`W_1F'`$ out. Then $`\int\exp(-\int c_1)\,dF`$ would be straight in time. The numbers
already seen are like k = 1.2 to 1.8 at 0.6. I expect it to fit D 4 worse than artanh(1/F) in solutions 4 to 6, and not to fit D 5
better in all of solutions 4 to 7.

*Seen at 08:47 UTC, not forecast:* the two shapes cannot do better than 0.072 (solution 5) and 0.034 (6) from 0.05 to 0.7, and $`I_1 = 0`$
gives 0.074 to 0.077 and 0.036 to 0.039. So within the two shapes it finds nearly the best course. What counts is the distance
from the best course of the two shapes: 0.01 to 0.03 for $`I_1 = 0`$, 0.07 to 0.13 for the cubic, 0.07 to 0.12 with a power that no solution
allows (half way between two). **Sixth forecast, before its run, on courses not used so far:** D 4.5 (solutions 4 to 6) and D 5 (4 to
7), from the tabulated rate of rest_shape.csv, same stretch, same two curves, same shapes. Bar: for solutions 5 and up this distance
is at most a third of the cubic's. I expect D 4.5 to pass. D 5 is open, since the center comes close to the turning point of the
wave there and $`I_0`$ already drifts. The wrong power must miss the bar at both.
