# Does a second round of the loop explain what is left? (#1326)

Notation as in [REST_LENGTH.md](REST_LENGTH.md) and [REST_GAIN_REVIEW.md](REST_GAIN_REVIEW.md): n = D − 2, s = √(D−1),
d = nh/2, a = w₀/2 = artanh(1/s), m² = 2 − n/4, λ = (d + iπ)/w₀. L is the length of the rest on the light cone (column
`wait` of rest_gain_held.csv), k the calculated gain.

**Verdict: no.** In linear theory all passages and reflections together give a = 0.69 at −0.40 and b = 0.33 at +0.31 of
a turn, where the fit has 2.17 at −0.37 and 3.95 at +0.17. Only the angle of a fits. At the 20 fields between solutions
2 and 3 the miss falls from 0.292 to 0.256, and from solution 3 on it grows from 0.071 to 0.125. What is left of the
loop is not a wave that goes round once more.

**The question.** loop_gaps.py fits calculated less measured gain as e^(−L)(a + b k), a = 2.17 at −0.37 and b = 3.95 at
+0.17 of a turn. Is that a wave that is thrown back at a reversal and crosses the rest once more? Both numbers were
known to me before I began. Nothing below is fitted to them.

## 1. Derivation with plane waves (*by hand*), 2027-01-02 08:24 UTC

On the plane T, X of a rest both reversal lines stand at the distance d from the origin, T cosh a ∓ X sinh a = d. Write
E(θ) = exp m(T cosh θ + X sinh θ).

1. **At the next reversal** E(θ) has the growth γ = m cosh(θ − a) against the distance. It passes as E(θ − w₀) in the
   next rest, with the factor 𝒯(γ) of `passes`, and as E(iπ − θ) with the factor e^(2dγ)/sin πγ. The second part is the
   one that is reflected in time. Its coefficient i/sinh πΩ is that of PERIOD_CLOSURE.md section 3 with γ = −iΩ. An
   integration of the master equation at γ = ±0.05 to 0.1 + 0.6 to 1.2 i gives both within 10⁻⁹.
2. **The field repeats** with the factor −e^(−d) per rest. So a core's wave E(q) is followed in the next rest by
   −e^(d(1+2γ))/sin(πγ) E(iπ − q), γ = m cosh(q − a).
3. **Its weight at the light cone.** E(θ) enters the misfit with e^(λθ) times the product of 1/𝒯(m cosh(θ + a + 2ai)),
   i ≥ 0, called Π(θ) here (`core_factor`). So the second round over the first is

```math
r=-\frac{e^{d(1+2\gamma)}}{\sin\pi\gamma}\;e^{\lambda(q'-q)}\;\frac{\Pi(q')}{\Pi(q)},\qquad \gamma=m\cosh(q-a),\quad q'=i\pi-q\ \ (|{\rm Im}\,q'|<\pi).
```

4. **The power of the rest for any n.** |r| = const · e^(−p h) with p = −(n/2)[1 + 2 Re γ + Re(q' − q)/w₀]. It is a
   function of the center's rate F, not a power of r alone. If this wave is absent in the calculated gain, then
   b e^(−L) = −r.
5. **The tails.** The tail of the last reversal, E(iπ − θ_t) with m cosh(θ_t − a) = 3/2, is reflected at the next one
   into the same wave as the tail of the reversal after that. Their ratio is −e^(−8d/n)/sin(πγ) = −e^(−4h)/sin(πγ) with
   γ = 5/2 + 4/n, **for every n**. This is the part a.

| D | F | γ | 1/sin πγ | r = C e^(zh): z | C |
|---|---|---|---|---|---|
| 3.5 | 3 | −0.23 +0.51 i | 0.398 at −0.373 | 0.050 +0.944 i | 0.3 at +0.083 |
| 3.5 | 2.5 | −0.28 +0.41 i | 0.545 at −0.402 | −0.098 +0.825 i | 0.369 at +0.053 |
| 3.5 | 2 | −0.36 +0.24 i | 0.812 at −0.454 | −0.343 +0.645 i | 0.473 at +0.015 |
| 3.5 | 1.6 | −0.49 +0.01 i | 0.999 at −0.500 | −0.723 +0.419 i | 0.567 at −0.001 |
| 4 | 3 | −0.26 +0.38 i | 0.599 at −0.396 | −0.051 +1.072 i | 0.387 at +0.061 |
| 4 | 2.5 | −0.32 +0.28 i | 0.765 at −0.432 | −0.278 +0.949 i | 0.444 at +0.032 |
| 4 | 2 | −0.41 +0.13 i | 0.958 at −0.483 | −0.656 +0.769 i | 0.513 at +0.003 |
| 4 | 1.6 | −0.57 −0.08 i | 0.989 at −0.491 | −1.249 +0.567 i | 0.561 at +0.013 |
| 4.5 | 3 | −0.29 +0.29 i | 0.771 at −0.418 | −0.197 +1.223 i | 0.434 at +0.045 |
| 4.5 | 2.5 | −0.35 +0.19 i | 0.906 at −0.457 | −0.513 +1.112 i | 0.473 at +0.019 |
| 4.5 | 2 | −0.46 +0.05 i | 0.996 at −0.497 | −1.044 +0.965 i | 0.515 at −0.001 |
| 4.5 | 1.6 | −0.64 −0.14 i | 0.993 at −0.471 | −1.884 +0.857 i | 0.55 at +0.033 |
| 5 | 3 | −0.31 +0.22 i | 0.895 at −0.440 | −0.384 +1.416 i | 0.45 at +0.033 |
| 5 | 2.5 | −0.38 +0.13 i | 0.976 at −0.476 | −0.800 +1.339 i | 0.473 at +0.010 |
| 5 | 2 | −0.50 +0.00 i | 1 at −0.500 | −1.500 +1.266 i | 0.499 at −0.000 |
| 5 | 1.6 | −0.71 −0.16 i | 1.04 at −0.446 | −2.617 +1.340 i | 0.548 at +0.056 |

## 2. Forecast from section 1, before any comparison with the fields

- **The part a: not found.** Needed is 0.26 at h = 3.85 (L = 2.12). Derived is e^(−4h) = 2×10⁻⁷.
- **The part b: not found with a steady core.** The gain is made between 0.1 and 0.5 of the rest, where F is 3.0 to 1.6.
  At h = 3.85 the derived −r is 0.32 (F = 3), 0.15 (2.5), 0.04 (2) and 0.005 (1.6), where 0.47 is needed. At the mean
  rate 2.2 it is about 0.07. Only the fast start of the rest comes near. Its fall with h is e^(−0.05h) to e^(−1.2h),
  e^(−0.66h) at F = 2, where the fit has e^(−0.80h).
- **Why this is no verdict yet.** F is not steady. A rate that changes during a rest *is* the core's answer to the waves
  that come back. The calculated gain takes F from the solved field, so a part of the second round is already in it.
  What can be missing is the weight of that part: it was given the factor Π(q) of the first round.

## 3. The calculation without plane waves: all rounds at once

The weight of a wave at the light cone is known exactly in linear theory. It is the wave φ with φ = v^(−λ)(1 + O(Uv))
at the cone, v = −X − T, U = T − X, that solves the same equation **with the potentials of all reversals in it** and
takes the factor −e^(d) per rest. It can be marched from the cone to the core. Every passage and every reflection, in
any number of rounds, is in it. With φ in place of (Bessel function × Π at the momentary rate) the same wave of the core
gives a gain k_all. Then b e^(−L) = 1 − k_all/k for the core's part. For the tails, the same φ against the potentials
gives the exact sum in place of Θ.

**Bar,** from the task: found when size and angle of a and b come within 30 % and 0.05 of a turn of the fit.

**Two points of the chain that this needs.** (1) On a point act the two reversals next to it. The tail of a farther one
is weakened by the reversals in between. If all potentials are added at full strength, far reversals pile up at the cone
and φ does not settle. (2) The tails' part is the flux of (tail of the next reversal less tail of the last one) through
a line between the two. Here the second order counts: a tail does not act on itself as the potential acts on another
wave. With that term the part changes by at most 2 % when the line is moved by ±0.3, without it by 13 %.

## 4. Forecast from section 3, 2027-01-02 08:55 UTC, before `compare` was run

`loop_second_round.py forecast`, from k_all and κ alone, κ the tails' part over its closed form:

```
a 0.685 at -0.399, b 0.326 at +0.306 of a turn; k less the new gain: rms 0.065 on the 20 fields between solutions 2 and 3
```

- **So I forecast: not found.** All rounds together change the gain by far less than the 0.29 that is needed.
- **Not blind.** While I tested the march I saw k_all beside the measured gain at five fields.

## 5. Outcome

`loop_second_round.py compare`, run after the forecast was committed (0a0c2c98b):

| | calculated, nothing fitted | fit of loop_gaps.py | size over the fit | within 30 % and 0.05 of a turn |
|---|---|---|---|---|
| a, the tails | 0.69 at −0.40 | 2.17 at −0.37 | 0.32 | no |
| b, the core's wave | 0.33 at +0.31 | 3.95 at +0.17 | 0.08 | no |

| weight of the wave | rms of gain less measured, 20 fields between 2 and 3 | 7 rows from solution 3 on | within 10 % and 0.05 of a turn, of 20 and of 7 |
|---|---|---|---|
| passages only (the calculated gain as it was) | 0.292 | 0.071 | 2 and 7 |
| all passages and reflections | 0.256 | 0.125 | 6 and 4 |
| *control:* mass 2 | 0.956 | 1.661 | 1 and 0 |
| *control:* potential of the reversals reversed | 1.721 | 3.771 | 0 and 0 |
| *control:* no reversals | 1.058 | 1.566 | 0 and 0 |

- **Passages are what counts.** The gain with everything in it is 0.86 to 1.23 of the gain with passages only, at most
  0.05 of a turn away. So the factor of REST_LENGTH_REVIEW.md, taken at the momentary rate, is a good stand-in for the
  whole linear calculation.
- **It helps where A is large for its h.** At h = 4.97, A = 5.84 the measured gain is 0.392 at +0.091, calculated was
  0.285 at +0.099 and is now 0.360 at +0.091. At small A it changes little.
- **How good k_all is.** Read once at seven fields, without a stored script: the two curves differ by up to 18 %. Ending
  at 0.6 of the rest instead of 0.7 changes it by 1 to 9 %, starting at 0.1 instead of 0.04 by 1 to 12 %. So 0.07 more
  or less at the solutions decides nothing.

**The tails' part for other n** (`power`). κ depends on h and n alone. For five h each:

| n | 1 − κ | n/(n + 1) in units of n/2 |
|---|---|---|
| 1.5 | 1.02 e^(−0.796 nh/2) | 0.800 |
| 2 | 0.74 e^(−0.665 nh/2) | 0.667 |
| 2.5 | 0.59 e^(−0.571 nh/2) | 0.571 |
| 3 | 0.49 e^(−0.497 nh/2) | 0.500 |

So 1 − κ falls like e^(−nh/(n + 1)) within 0.6 %, and κ − 1 stands near −1/3 of a turn (−0.308 to −0.335). This was
seen in the numbers and is **not derived**. It is not r^(−n/2).

## 6. What is left, and where it is not

- **It is not a function of h alone.** If the whole miss sat in the tails' part, that part would have to be 1 − (1 −
  c/c_t) + k_all over its closed form. At h = 4.5 to 4.6 this runs from 1.37 down to 0.85 as A goes up. So the core's
  part is off too.
- **The ends of the rest are not in the calculation.** It covers 0.04 to 0.7 of it. Near the core's own reversal the
  field is not the tail of a drifting core.
- **Two areas.** The closed form c_t takes the area w of a reversal from the solved field, the calculation takes w₀.
  In c_t that makes 5 % at h = 3.85, 2.5 % at 4.5 and 0.9 % at solution 3 (*by hand*, not in the program).

## 7. The solved field along a closed curve: forecast, 2027-01-02 09:10 UTC

Written before the first field was read. Known then: the texts of another session, that on ln(r/T) = 0.5 to 0.9 the
wave is not small (rms of y − 1 is 0.14 at D 4), that an open end drops 0.1 to 0.2 of the gain, and sections 5 and 6.

**What a closed curve says.** The region lies in one rest. Its sides are the curve ln(r/T) = z and two lines out to the
light cone, at the distance 1.5 from the last and from the next reversal. I take these two lines and not lines of fixed
field, since a line of fixed field from the start or the end of a rest crosses a reversal before it gets to the cone,
and the field there is no small wave. W is the solved r^(n/2)(y − 1) less the exact tails of both reversals. If W is a
linear wave between the curve and the cone, then

```
(curve + line at the end − line at the start) / closed form of the tails = S − c/c_t .
```

The ray on which a held field is pushed runs through this region, so c comes back. At a solution the left side is S
alone. S is the one term of second order that is known, the potential of each reversal on the tail of the other. So
**1 + left side − S is a second measurement of the gain 1 − c/c_t. It uses the field and not the push,** and no model of
the core. Nothing is fitted.

**Checked first** (`loop_closed_curve.py planted`): for plane waves without reversals and for a smooth wave that obeys
the equation with the reversals in it, the left side vanishes within 3×10⁻³ of its largest side.

**Forecast.**

1. *Far out* (the curve ends at most 1.1 before the cone) it returns the measured gain within 0.03 at 24 or more of the
   28 fields. At h = 3.85 up to 0.05, since c_t takes the area w and the weight w₀.
2. *At z = 0.7* it does not: misses of 0.05 to 0.2, smaller for longer rests. At z = 1.5 something between.
3. The three depths differ by the second order of W between them. If far out fails too, linear theory is not complete.

## 8. The solved field along a closed curve: outcome

`loop_closed_curve.py run` and `table`. 22 of the 28 fields can be read. For rests longer than h = 5.7 the finite part
at the cone asks for more digits than the stored states have, so solution 4 and its neighbors stay open.

| half period | fields | rms miss of the gain that comes back | of the gain calculated from the center |
|---|---|---|---|
| 3.85 | 5 | 0.168 | 0.283 |
| 4.17 to 4.58 | 9 | 0.146 | 0.355 |
| 4.81 to 5.08 | 6 | 0.069 | 0.182 |
| 5.35 and 5.66 | 2 | 0.098 | 0.194 |
| all | 22 | **0.132** | 0.287 |

| field (h, A) | measured | comes back from the solved field |
|---|---|---|
| solution 2 | 1.00 at 0.00 | 1.23 at −0.02 |
| 3.848, 4.496 | 0.31 at −0.09 | 0.33 at −0.13 |
| 3.848, 4.676 | 0.13 at −0.03 | 0.13 at −0.16 |
| 4.505, 4.811 | 0.69 at −0.42 | 0.76 at −0.43 |
| 4.809, 5.049 | 0.92 at +0.44 | 0.91 at +0.44 |
| 4.938, 5.750 | 0.43 at +0.12 | 0.36 at +0.13 |
| 5.075, 6.005 | 0.34 at +0.03 | 0.30 at +0.03 |
| solution 3 | 1.00 at 0.00 | 0.94 at +0.01 |

- **The forecast of 0.03 is missed:** one field of 22 is within it. Linear theory is not complete at this level.
- **But the solved field does know c.** The gain comes back round the whole turn without the push being told, and with
  the values of the neighboring field in its place the miss is 0.67 (`table --mutate=swap`).
- **The larger part of the gap is the model of the center,** 0.287 against 0.132: the tail of a drifting core, the cut
  ends and the weight by passages. The other part is beyond linear theory. It falls with longer rests.
- **Depth.** From ln(r/T) = 1.5 to the farthest curve, 0.5 inside the cone, the answer moves by 0.06 to 0.10 at the
  seven fields near h = 4.5 to 4.8 with a small A and at h = 5.35, and by 0.01 to 0.03 at the others. At the first ones
  a part of the miss is thus made between these curves. The rest stays at every depth, so it is made still farther out
  or along the two lines. Where exactly is not settled.
- **Not read: the curve at 0.7.** The weight grows too fast inward there. At 1.1 a first run gave answers 0.07 to 0.1
  away from those at 1.5. So point 2 of the forecast is open.
- **The area w of each field in c_t** (one line, `table`): the rms goes from 0.132 to 0.114. It has the right sign and
  is a small part of the miss.

**What was changed after the forecast,** and after the first numbers of solutions 2 and 3 were seen. None of it is a
fit.

1. *The variable.* The answer hung on where the two lines stood, 1.26 to 0.96 at solution 2. The reason is that y near a
   reversal, at given r and φ, is not the variable of the master equation of REST_WAVE.md. Instead

```math
\Phi = r^{n/2}\,\frac{(1+\mathrm{sech}^2\chi/n)^2}{\tanh|\chi|}\;\delta y\big|_{r,\phi},\qquad
\Phi_{\mathcal T\mathcal T}=\Phi_{XX}+\Big[2-\frac n4+\frac2{\sinh^2\chi}-\frac3{4\cosh^2\chi}\Big]\Phi .
```

   It was found from numbers and then checked against the linearized field equations at n = 1.4, 2, 3, 4 and 6 and three
   waves each, within 2×10⁻⁷ (`front`; another power or another coefficient fails). It is not proved. The potential does
   not depend on n.

2. *The cross term* of the two reversals follows from the same equation, 43.4 e^(−2χ₀−2χ₁) in leading order at n = 2. It
   replaces S.
3. *The lines* stand 2.0 to 2.2 after the last reversal and 1.15 to 2.2 before the next, so that the ray of the push
   stays between them at the cone.

**The solved field obeys this equation** (`obeys`). At solution 3, on lines 1.3 to 2 from a reversal, what is left of
the equation is 0.9 to 1.4 % of its mass term, and 3 to 19 % of its potential term. Without the cross term it is 40 to
90 % of the mass term after the last reversal. At solution 2 it is 6 to 55 %: there the two reversals are too close.

Planted linear waves close within 2×10⁻³ (`planted`; the potential reversed or mass 2 fail). An answer of mine before
these changes, 1.00 at solution 3, is withdrawn: it is 0.94.

## NEXT

1. The part of second order in the wave, from the field itself: what `obeys` leaves over, integrated against the weight
   over the region. It should be 0.07 at solution 3 and 0.2 at solution 2.
2. k_all of section 3 again with the variable of section 8. Its curve begins 1 before the last reversal, where y − 1 is
   not the variable of the potential used there.
3. Solution 4 and the rests from h = 5.7 on need states with more digits near the cone.
4. Derive e^(−nh/(n + 1)) for the tails' part, and the variable of section 8 by hand.
5. `run` takes about 20 seconds per state, `write` of loop_second_round.py 2 minutes per case on three processes.
