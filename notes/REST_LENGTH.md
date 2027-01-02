# What sets the length of a rest (#1326): forecasts

Written 2027-01-02 03:34 UTC, before any computation of this task. Notation of [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md):
$`n = D - 2`$, $`s = \sqrt{D-1}`$, $`w_0 = 2\,\mathrm{arcoth}\,s`$, h half the period, d = nh/2, f the rate that one solution
adds at the center, $`X_c`$ the core's size over the light cone's at the center's reversal, G the growing part on the light
cone when the rest begins.

**Known to me before writing:** all notes named in the task, REST_RETURN.md, the tables quoted in them, round 99 with the
powers 1.49 (D 3.5), 2.28 (4), 3.26 (4.5), 4.47 (5), 6.8 to 7.1 (6), 16 to 47 (7), the slopes of the push 2.3e-2 and
1.4e-3 for solutions 2 and 3, and the turns added by solutions 5 to 7 with the real index. Formula A1 was checked by hand
against the first five powers before it was written down, so it is no forecast there.

**Kept unused until the end:** D 4.5 (solutions 4 to 6), D 5.6, 6.5 and 7.5, and the size of solution 7 at D 5, 6.

## A. What the center sends back (the author's idea)

- **A1, geometry.** On the chain of reversals the core at its reversal is smaller than the cone by
  $`\ln X_c = -h (f-1)(s+1)/4`$ plus a constant. With $`G \propto e^{-2(s-1)h}`$ the power of G in $`X_c`$ is
  $`8(s-1)/((s+1)(f-1))`$: no property of a wave, only f. Forecast: within 4 % at D 4.5 and at the other D up to 6, off by
  more than 20 % at D 7, where the core fills the cone.
- **A2, cause.** A disturbance added at the center's reversal moves the next one. Forecast: it changes h in proportion to
  its size over G, with one factor for solutions 2, 3 and 4 within 30 %, and a disturbance of q_v at the place X counts like
  $`X^{n/2}`$ inside half the cone's radius, within a factor 1.5. Then the center's word does weaken from solution to
  solution, by $`X_c^{n/2}`$, but G falls much faster.
- Fails if the factor differs by more than 30 %, or if the core counts as much as the middle.

## B. A pair of waves of equal size

The growing tails of all later reversals, each smooth, add up to a part $`|v|^{\lambda}`$ that is not smooth on the cone, with
a coefficient in closed form. The core's wave must cancel it. Equal exponents give f = 3/s for D below 10 (by hand).

- Forecast: as a second relation for the solved solutions it fails: the ratio of the two sizes should be one number at one
  D within 0.3 in its logarithm, and by hand it rises by about 0.45 per solution.
- As a limit: every solved f lies above 3/s up to D 8.5, and f - 3/s falls with k. One f below 3/s refutes it.

## C. The one known relation holds for every period

- **C1.** On the fields that a push holds at any h (CENTER_FLIP.md section 5, from solution 3) the phase stays at 3 + c
  within 0.025 of a turn. Then the relation does not know which h is a solution, and the second relation is the vanishing
  of the push. Fails if the phase moves by more than 0.05 at h = 7.5.
- **C2.** With the index $`\mu + i\pi/w_0`$ of a wave that changes sign at each reversal the turns added by solutions 5, 6
  at D 4 are 1 within 0.005 (0.017 short with the real index), and within 0.01 at D 4.5 to 7.
- **C3** (asked by the coordinator). The phase of the core's own steady tail at mid-rest drifts from solution to solution
  by as much as c does, 0.33 to 0.28 at D 4. Fails if the drift is below a third of that or has the other sign.

## Outcomes so far, and a direct test of B (03:42 UTC)

- **C1 failed.** At h = 7.506 the field held by a push from solution 3 has the size √2 × 4.73 and the phase 3.889, not 3.317.
  The relation is no identity that holds for every h. It does single out the solutions.
- **C2 failed.** With the complex index solutions 5 and 6 at D 4 add 0.9875 and 0.9867 of a turn (bar 0.005).
- **C3 failed.** The core's own phase falls at mid-rest, so it would make c rise, and c falls. At 0.3 of the rest the whole
  phase grows by 1.005, 1.005 and 1.011 per solution.

**B2, written before it is computed.** Hold h and the size A at the center, and let two pushes $`(r/R)^{p_1}`$ and
$`(r/R)^{p_2}`$ of H at the center's reversal close the half period. They stand for the one complex coefficient of
$`|v|^{N + i\pi/w_0}`$: $`c = \mu_1 p_1^{-\lambda} + \mu_2 p_2^{-\lambda}`$, $`\lambda = N + i\pi/w_0`$. A solution is a zero of c.

- If c is a sum of two waves, one of them from the chain of later reversals, that one depends on h alone. Then c(A) at a fixed
  h runs on a circle about a point other than 0, and the circle passes through 0 at a solved h only.
- Forecast: along the straight line from solution 3 to solution 4 the largest |c| lies near the middle and is about twice
  either part. The circle's center, read at three h, falls like one exponential of h within 30 %.
- Refuted if c(A) runs about 0 (one wave only, then no zero by balance), or if no circle fits within 20 % of its radius.

**B3, written 03:49 UTC before it is computed.** Near a solution $`c = P\,(d\ln P_1 - d\ln P_2)`$. Let the phase between the two
parts be that of the known relation, $`\beta = 2\pi\,\mathrm{turns}(h, A)`$, whose derivatives are in closed form. Then the one
complex number $`c_h/c_A`$ at one solution gives the two derivatives of the sizes' ratio, $`\alpha_h`$ and $`\alpha_A`$, and the
next solution follows from that solution alone: $`\alpha\cdot\Delta = 0`$, $`\beta\cdot\Delta = 2\pi`$. No number is fitted.

- Forecast, if the pair is right: f = -2 $`\alpha_h/\alpha_A`$ is 1.97, 1.95, 1.93 at solutions 2, 3, 4 at D 4 within 10 %, and the
  step of h within 10 %.
- Refuted if f misses by more than 20 % at two of the three, or if f depends on which pair of pushes is used.
- Control: the derivative of the phase with the wrong mass must move f by more than the bar.

**A2 again, written 03:49 UTC.** At ln(r/R) = -0.6 a unit push moves h by 43 and 723 in solutions 2 and 3. Near the cone a change of
H grows by $`-e^{nh/2 - w}`$ per half period and its scale shrinks by $`e^{-w}`$. Forecast for solution 4: between 9000 and 13000
(the factor 15 to 17 again).

## Outcomes of B3, and B4 written before it is computed (03:59 UTC)

- **The exponent was wrong in B2 and B3.** A push of sharpness p acts like $`p^{\lambda-1}`$, not $`p^{-\lambda}`$. With a free
  exponent the responses at solution 2 (D 4) give 2.957 + 2.41 i, where $`N + i\pi/w`$ of the solution is 2.950 + 2.408 i.
- **B3 failed as written:** f = 1.57 and 1.61 at solutions 2 and 3, against 1.97 and 1.95. One pair of pushes that is not sharp
  enough gave 1.949 by accident.
- **What was missing, found with the responses of solutions 2 and 3 in view.** The field turns over at the core at the rapidity
  $`\eta_P = \mathrm{artanh}(d/\sqrt{b^2+d^2})`$. In the wave of index $`\lambda = \mu + i\nu`$, $`\nu = \pi/w_0`$, this takes
  $`\nu\eta_P`$ off the phase.
- **The tails have a size in closed form** (by hand, formal). With $`\tanh\vartheta = s/3`$, $`m^2 = 2 - n/4`$ and $`\Theta`$ the product of
  $`1/|\mathcal T|`$ over the reversals in between, and a the exact tail of the next reversal where the push is put,
  $`|c| = a\,(mn\,e^{\vartheta}/(s-1))^N\,/(\sqrt2 n^2)`$ up to where on the cone the push stands. Measured over formula: 0.76 at
  solution 2 and 0.97 at solution 3.

**B4, for solution 4 at D 4 and solutions 3 and 4 at D 3.5, 5 and 6, whose responses nobody has seen:**

1. the size of the misfit's part is that of the tails within 30 %, no number fitted;
2. $`c_h/c_A`$ is that of the closed form within 10 % of its size;
3. from the measured $`c_h/c_A`$ and the phase in closed form the next solution has h within 5 % of the step and f within 10 %.

Controls: the mass 2 in place of 2 - n/4 and $`\tanh\vartheta = 1/s`$ must miss bar 1 at D other than 4.

**B5, written 04:02 UTC before it is computed.** Seen: with the emission at the core's reversal the size of the core's part falls
short by a further 0.17 per unit of h at every D from 3.8 to 5. Seen: along the solved path of the center (D 4) the exponent of
its part is largest at 0.3 to 0.35 of the rest, by 0.47, 0.85, 1.33, 1.78 and 2.24 over the start in solutions 2 to 6. There
the core is steady and its tail follows from its rate F(T). So, for $`\varphi = e^{\lambda\eta}J_{-\lambda}(m\rho)`$ and the core's steady tail
$`\Psi`$ along the center's path,

$`I = \int_{rest}(\Psi\,\partial_n\varphi - \varphi\,\partial_n\Psi)\,ds = 8\,\Theta\,e^{-2d}\,e^{\lambda(\vartheta + w_0/2)}`$,

at D 4 the real number $`-8\,\Theta\,e^{-d}`$. Size and phase are two relations between F(T) and h, with no constant left.

- Forecast at D 4: the size within 30 % and the phase within 0.05 of a turn for solutions 4, 5 and 6, and the miss falls with
  the solution. Worse for 2 and 3, whose rests are too short.
- Fails if the size is off by more than a factor 2 at solution 6, or if the phase misses by more than 0.1 of a turn.
- Controls: the path of one solution with the h of its neighbor, a mass of 2, the rate 10 % too large.

## Outcome of B5 (04:11 UTC)

- **The phase missed as written,** by a steady -0.24 of a turn at solutions 4 to 6. The factor of the reversals in between had been
  given to the tails only. At the complex rapidity of the core's tail the same product is 0.587 at +0.253 of a turn (F = 1.9).
  It has no free number. It was put in after the miss was seen.
- **With it, over the solved field of the states** (D 4, depths 0.3 to 0.5): I over its target is 0.72 to 0.78 at +0.02 to +0.05 of a
  turn for solution 4 and 0.71 to 0.83 at +0.01 to +0.04 for solution 3. Nothing is fitted.
- **From the steady tail,** so from F(T) alone: 0.53, 0.50, 0.48 at +0.03 of a turn for solution 6, 0.4 to 0.5 for solution 5.
  The size is short by a factor of about 2, as REST_WAVE.md found in another way.
- **A saddle point evaluated off the real path is not reliable** and is dropped: the path's fit does not carry that far.

**Seen at 04:11 UTC:** with the exact steady tail of the core on the real path, taken to 0.7 of the rest at ln(r/T) = 1, the ratio
$`R = I\,\Theta_c/\mathrm{target}`$ is 0.68 at +0.14, 0.62 at +0.04, 0.60 at +0.01, 0.60 at 0.00 and 0.60 at 0.00 of a turn for solutions 2 to 6
at D 4. Only F(T) of the center and h enter.

**B6, written before it is computed.**

1. Other D, over the solved field of the states, the same formula with D put in: solutions 3 and 4 at D 3.5 and 5 and
   solution 5 at D 6. R between 0.6 and 1.2 in size and within 0.06 of a turn of 0. The formula fails if one state is off by more than
   a factor 2 or 0.12 of a turn.
2. Periods at D 4: the shape of the center's field against the share of the rest, its offset and R are read from one solution
   J. The two equations then give h and A of the others. Forecast: h of solutions 4, 5, 6 within 1 % from J = 3, and the step
   within 5 %. With R = 1, so without a number from any solution but the shape, h within 4 %.
3. Controls: a mass of 2, $`\tanh\vartheta = 1/s`$ at D 5, no factor $`\Theta_c`$, and a rate 10 % too large must leave the bars.

## Outcome of B6 (04:14 UTC)

1. **Other D.** D 3.5 holds: 0.60 to 0.81 within 0.04 of a turn for solutions 3 and 4 at three depths. D 5 and 6 do not pass: 0.53 to 0.72 at
   +0.06 to +0.12 of a turn on the innermost curve, and another value on the others. The integral must not depend on the curve, so
   nothing is shown there.
2. **Periods.** Shape and R of solution 3: h of 4, 5, 6 off by -2.0, -2.6, -2.9 % (bar 1 % missed). Shape of 3 with R = 1: +2.3, +0.8, -0.1 %,
   and +5.8 % for 3 itself. The shape of the rate over the rest changes from solution to solution, and h feels it.
3. **Controls.** R for 1 % in h: 12 to 30 %. The path of k with the h of k - 1: 0.011, 0.011, 0.010. Mass 2: the phase is off by 0.25 to 0.5 of a turn.
   No $`\Theta_c`$: -0.22 to -0.25 of a turn. The rate 10 % too large on the same path: 0.60 to 0.58, **does not fire**.

**B7, written before it is computed.**

- D 4.5, kept back until now: solutions 4, 5 and 6 from rest_shape.csv have one R, within 5 % in size and 0.03 of a turn.
- The next mode, index $`\mu + 3 i\pi/w_0`$, over the solved field at D 4: the same equation with $`3\pi/w_0`$ in every place. R between 0.5 and 2
  and within 0.1 of a turn of 0. If it holds, the equations of the higher modes bind the shape, and the list of all modes closes
  the problem.

**Correction, 04:19 UTC.** $`\Theta_c`$ is not confirmed. With the reversals' potentials put in exactly (rest_wave.March) the equation does not close
over the open part of a rest: the value depends on the curve. Without $`\Theta_c`$ the ratio from the steady tail at D 4 is 0.97, 0.96, 0.96,
0.95 at -0.22, -0.24, -0.24, -0.245 of a turn for solutions 3 to 6. So what is shown is one complex constant C(D), not its value.

**B7 for D 4.5, sharper, before it is read:** from the tabulated rate, solutions 4, 5, 6 have one C within 5 % and 0.03 of a turn, near the C of D 4
(0.95 at -0.24) within 30 % and 0.05 of a turn. With shape and C of solution 4: h of 5 off by 0 to -2 %, of 6 by 0 to -3 %.
