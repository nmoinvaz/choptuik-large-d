# A core whose rate drifts: the first-order term of its tail, derived blind (#1326)

Written 2027-01-02 before any file of the branch wip/i1326-story-oscillator was opened. Known to me then: that a term
of first order in dF/dτ is claimed there, and that the core's wave over the tails comes out as 0.74, 0.82, 0.87, 0.92
without it (solutions 3 to 6, D 4). Notation as in [REST_LENGTH.md](REST_LENGTH.md): n = D − 2, σ = √2 |φ|, T the
proper time left at the center, τ = −ln T, F = dσ/dτ at the center, z = ln(r/T) with T read where the center has the
same field, y = (n − 1)(1/|∇r|² − 1).

## 1. The equations of a core with any F(τ)

With w± = r(Π ± Φ), E = ln(1 + y/(n−1)), P and Q half the sum and half the difference of w±, and σ and ln r as
coordinates, the field equations are (*by hand*)

```math
\Big(\frac{w_-}F(\partial_z+\partial_\tau)-\partial_z\Big)w_+=(y-1)P+(y+n-1)Q,\qquad
\Big(\frac{w_+}F(\partial_z+\partial_\tau)+\partial_z\Big)w_-=(y+n-1)Q-(y-1)P,
```

```math
\partial_zE=w_+w_--y,\qquad (\partial_z+\partial_\tau)E=2FQ .
```

A steady rate drops ∂_τ. Their steady solution agrees with `phi_tail` of rest_wave.py, a separate program, within
6×10⁻⁵. For a slow drift the solution is the steady one at the momentary F plus F′ = dF/dτ times a second function of z,
which obeys the same equations, linearized, with ∂_τ → F′ ∂_F acting on the steady one, regular at the center.

## 2. The term

The steady tail is y − 1 = Re c(F) e^{gz}, with (F² − 1)g² + nF²g + 2nF² = 0. With drift it is

```math
y-1=\mathrm{Re}\;c\,e^{gz}\,\big[1+F'\,(u_0+\alpha z+\beta z^2)\big],
```

```math
p=\frac{2g}{F^2}-2g-n,\qquad \beta=-\frac{g\,g_F}{F^2p},\qquad
\alpha=-\frac1p\Big[2\beta\Big(\frac1{F^2}-1\Big)+\frac1{F^2}\Big(2g\,\frac{c_F}c+2g_F-\frac gF\Big)\Big].
```

α and β follow from the tail alone. **u₀ does not:** it is the answer of the core itself and needs the equations of
section 1. The integration returns α and β of the closed form within 1 %.

| F | u₀ | α | β |
|---|---|---|---|
| 1.6 | −0.16 + 0.83 i | −1.76 − 0.28 i | 0.49 − 0.27 i |
| 1.8 | −0.29 + 0.45 i | −0.86 − 0.23 i | 0.19 − 0.07 i |
| 2.0 | −0.27 + 0.27 i | −0.51 − 0.16 i | 0.09 − 0.03 i |
| 2.4 | −0.19 + 0.12 i | −0.24 − 0.08 i | 0.03 − 0.01 i |

(D 4, g with the sign of `core_rapidity`, Im g < 0.)

**Sign.** Re(u₀ + αz + βz²) is negative for z from 0 to 1.5, and F falls over the part of the rest that counts (F′ =
−0.2 to −0.7 between 0.2 and 0.5 of it). So the tail is **larger** than that of a steady core at the same moment.

## 3. Its size in the relation, D 4

I is taken as in `sum` of rest_length.py: along z = 0.6 and 1, from 0.04 to 0.7 of the rest, the mean of the two. The
factor of the later reversals acts on the complex wave at each moment, then the real part is taken. With drift the
factor is taken at the local wave number, with the term ½ f″ ∂k that belongs to the same order. Left over right side:

| | solution 3 | 4 | 5 | 6 |
|---|---|---|---|---|
| steady, no factor | 0.97 at −0.22 | 0.96 at −0.25 | 0.96 at −0.25 | 0.97 at −0.25 |
| steady, with the factor | 0.79 at +0.03 | 0.82 at +0.01 | 0.85 at 0.00 | 0.87 at 0.00 |
| α and β only | 0.90 at +0.07 | 0.87 at +0.04 | 0.86 at +0.03 | 0.87 at +0.02 |
| whole first-order term | **1.00 at +0.05** | **0.97 at +0.02** | **0.95 at +0.01** | **0.95 at +0.01** |

- **The term adds 27, 17, 12 and 9 %.** It brings the four to 0.95 to 1.00. It falls with the solution's number, as it
  must, since longer rests drift more slowly.
- **How good this is.** Over the curves z = 0.6, 1 and 1.4 and the ends 0.5, 0.6 and 0.7 of the rest the sizes run from
  0.91 to 1.11 and the angles from −0.03 to +0.07. Taking the term in the exponent instead moves them by 1 to 8 %. So
  first order is good to about 5 % for solutions 4 to 6 and 10 % for solution 3, and no more may be claimed.
- **My steady row** is 0.05 above the runner's 0.74 at solution 3 and equal to or below it elsewhere: I take the linear
  tail c e^{gz} down to z = 0.6, where the full one still has terms of second order.

## 4. Forecast: fields that are not solutions

Written 2027-01-02 07:46 UTC, after STORY_OSCILLATOR.md and its program were read, before any such field is
calculated. The held fields of rest_held.py have a measured 1 − c/c_t that is not 1. The center's course F(τ) of each
field that is still on disk goes through the same calculation as that of the solutions, unchanged, with nothing fitted.
If the calculation is right, it returns 1 − c/c_t within 10 % in size and 0.05 of a turn at every field, over the whole
turn between solutions 2 and 3. It fails if it stays near 1 where the measured value does not, or if it follows the phase
but not the size. All fields on disk are used, none is picked.

## 5. Against STORY_OSCILLATOR.md (075f72b14, opened after sections 1 to 3 were committed)

**Same term, same sign, same size.** Theirs is y = Φ_F(z) − (dF/dτ) E₂(z). E₂ comes from a small change e^{λτ} of the
center's field in other variables and another program (`growth_low_d.py`), by the part of order λ². Minus E₂ is my second
function within 4×10⁻⁴ at z = 0 to 1.4, D 4 at F = 1.3 to 3 and D 5 at F = 1.6 to 3, 65 values:

| D 4, z | 0 | 0.3 | 0.6 | 1 | 1.4 |
|---|---|---|---|---|---|
| F 1.6, mine | −0.0258 | −0.0879 | −0.1404 | −0.1197 | −0.0623 |
| F 1.6, theirs | −0.0258 | −0.0878 | −0.1405 | −0.1199 | −0.0625 |
| F 2.0, mine | −0.0315 | −0.0683 | −0.0830 | −0.0596 | −0.0246 |
| F 2.0, theirs | −0.0315 | −0.0683 | −0.0830 | −0.0596 | −0.0247 |

**The gain:**

| D 4, solution | 3 | 4 | 5 | 6 |
|---|---|---|---|---|
| mine, blind | 1.00 at +0.045 | 0.97 at +0.022 | 0.95 at +0.012 | 0.95 at +0.007 |
| theirs | 1.03 at +0.013 | 1.04 at 0.000 | 1.02 at −0.002 | 1.03 at −0.002 |

The differences, 3 to 8 %, come from two choices. I use the part of the tail that is linear in e^{gz}, they use the full
one. I put the factor on the complex wave, they multiply each piece of the integral by it. Neither is more right at this
order. Shared: the plane, the right side `target`, the curves z = 0.6 and 1, the end at 0.7, and the factor, which is
mine in both.

## 6. Fields that are not solutions: outcome

All 28 different fields at D 4 whose states were on disk, in the order of h. Three are solutions 2, 3 and 4 themselves.
Measured is 1 − c/c_t, calculated is `gain_of` of story_oscillator.py on the center's course of that very field,
unchanged. Size and turns; the last two columns are quotients.


**It does not stay near 1.** The calculated value runs from 0.18 to 1.46 in size and through the whole turn. But the
forecast of section 4, 10 % and 0.05 of a turn at every field, is **missed**: 7 of 25 fields that are no solutions meet
it. All five between solutions 3 and 4 do.
