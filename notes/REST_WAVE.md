# The small wave left on the light cone between two reversals comes from the core (#1326)

Notation as in [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) and [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md): $`n = D - 2`$,
$`s = \sqrt{D-1}`$, $`w_0 = 2\,\mathrm{arcoth}\,s`$, h is half the period, T the proper time left at the center and F
the rate $`\sqrt2\,d\phi/d\ln T`$ there. A *rest* is the time between two reversals of the field. The *leftover* is what
remains when the exact tails of the last reversal and of the next one are taken away.

**Verdict.**

1. **The core sets the wave** (*numerical evidence*). Near the core the leftover is the outer tail of the regular
   self-similar solution whose rate is F at that moment, with nothing fitted. The correlation is 0.95 to 0.996 at 48
   states of solutions 3 to 5.
2. **One linear equation carries it to the light cone.** The equation is in closed form and holds through the reversals
   too (section 1). For solutions 4 and 5 the leftover near the core, carried out, has the place and shape of the
   leftover on the light cone at all 33 states, with correlations of 0.89 to 0.99. For solution 3 they are 0.82 to 0.96
   from D 4.4 up and 0.60 to 0.83 below.
3. **The size is derived only in part.** From the center's rate alone the wave on the light cone has the right shape and
   about half the size at D 3.2 to 4.2. Higher up, a part that is sent out just after the core's reversal takes over,
   and that part is not derived.
4. **There is no second relation for the period.** During a rest the wave does not know the period. What is left
   to fix the period is the core's own reversal, as PERIOD_CLOSURE.md already concluded.
5. **The wave does not supply the push that ends the pairs of light rings.**

![Top: the wave on the light cone at three states, solved and carried out from the core. Bottom: its zeros against D, and its turns](../solver/newmath/rest_wave.svg)

## 1. The equation

A rest is a wedge of the flat plane $`X = \sqrt n\,\ln r`$, $`\mathcal T = \sqrt{2n}\,|\phi|`$. The origin O is the
fixed point of the boost by $`w_0`$ that maps one rest to the next. The two reversals are the lines
$`\mathcal T\cosh\frac{w_0}2 \mp X\sinh\frac{w_0}2 = d`$ with $`d = nh/2`$, and the light cone is $`X = -\mathcal T`$
(REVERSAL_FORMULA.md, section 8). With $`y = (n-1)\,(1/|\nabla r|^2 - 1)`$ and $`\Psi = (-1)^j\, r^{n/2}\,\delta y`$ in
rest number j, a small perturbation obeys

```math
\Psi_{\mathcal T\mathcal T} = \Psi_{XX} + \Big[2 - \frac n4 + \sum_j V(\chi_j)\Big]\Psi,\qquad
V = \frac{1}{4\cosh^2\chi} - 2\,(\ln u)'',\qquad u = \sqrt{\cosh\chi}\,\big(1 + \sinh\chi\,\arctan\sinh\chi\big),
```

where $`\chi_j`$ is the distance to the line of reversal j.

- **How it was found** (*by hand*). $`1/(4\cosh^2\chi)`$ is what a test field meets on the exact reversal. A Darboux
  step with the solution u of frequency 3i/2 adds the perturbation that only moves the reversal. The factor
  $`\mathcal T(\Omega)`$ of PERIOD_CLOSURE.md section 3 is then one over the transmission of V.
- **Checked** against the linearized field equations through one exact reversal, at n = 1.4, 2, 3, 4 and three wave
  numbers each: the passing and the reflected part agree within 9×10⁻⁴ (`master`). It is not proved. For a chain of
  reversals the potentials are added, which leaves out terms that fall with the length of the rest.
- **What it says.** A fast wave changes sign at each reversal. A wave that repeats with the solution and is smooth at
  the light cone is a sum of $`e^{-\lambda\eta}J_{-\lambda}(m\rho)`$ with $`\lambda = d/w_0 + i\pi(2q+1)/w_0`$, up to
  the potentials. So the turns in half a period are half whole numbers, not whole ones (*by hand*; the states do not
  tell the two apart, section 8).
- **The states obey it.** At 60 random points in the open rests of ten states
  $`\Psi_{\mathcal T\mathcal T} - \Psi_{XX} = m^2\Psi`$ holds with a median miss of 1.6 % of the local size (`plane`).
  The lines of the reversals are where the chain puts them within 0.25 from D 3.5 up. Solution 3 at D 3.3 is off by up
  to 0.6.

## 2. What sets the wave

**Near the core.** Let the center have the same field as the point at the time $`T_c`$. The self-similar solution of
rate F gives $`\delta y = \Phi_F(z)`$, $`z = \ln(r/T_c)`$, an oscillation that falls like $`e^{\gamma z}`$. For D = 4
and F = 2, $`\gamma = -1.33 \pm 1.89\,i`$. F is read at that moment. On the ring between 0.45 and 0.85 of the core's
distance from O, solved and given agree with a correlation of 0.947 to 0.996 and sizes of 0.72 to 1.11 (`tail`). With
the mean rate in place of the momentary one the bar of 0.9 is met by 5 of 10 states, and with time reversed by none.

**On the light cone** (`carry`). The leftover on the ring between 0.35 and 0.60 is continued as a wave that repeats with
the solution and is regular at the light cone. The places from 0.27 to 0.72 of the rest are compared. The wave of one
state against the light cone of another D, 0.2 to 0.5 away, has correlations between −0.78 and +0.71, so the agreement
is not that of any two smooth curves.

| D | solution | leftover carried: correlation | size | rms miss | core's field carried: correlation | size |
|---|---|---|---|---|---|---|
| 3.225 | 4 | 0.98 | 0.98 | 0.22 | 0.89 | 0.51 |
| 3.5 | 4 | 0.93 | 0.84 | 0.38 | 0.94 | 0.51 |
| 4 | 4 | 0.97 | 1.08 | 0.29 | 0.88 | 0.47 |
| 4.6 | 4 | 0.94 | 0.51 | 0.52 | 0.65 | 0.19 |
| 5 | 4 | 0.95 | 0.94 | 0.32 | 0.77 | 0.13 |
| 5.5 | 4 | 0.99 | 1.11 | 0.20 | 0.57 | 0.11 |
| 3.5 | 3 | 0.79 | 0.87 | 0.68 | 0.64 | 0.37 |
| 4 | 3 | 0.60 | 0.49 | 0.83 | 0.56 | 0.33 |
| 5 | 3 | 0.94 | 0.88 | 0.33 | 0.95 | 0.16 |

- **Why the crests sweep.** The zeros of $`\Phi_F`$ lie at nearly fixed z, and z in mid-rest falls from 8.0 at D 3.225
  to 2.7 at D 5.5 for solution 4. So the pattern slides to earlier places as D rises. The zeros of the core's tail lie
  0.05 of a rest (median) from a solved one (`cone`).
- **Light from the core's reversal** reaches the light cone at the place
  $`\frac{s-1}4\big(\sqrt{1+b^2/d^2}-1\big) + \frac{\ln2}{nh}`$, with b the core's distance (*by hand*). For solution 4
  that is 0.29 to 0.26 at every D from 3.2 to 5.5. No crest follows it.
- **The core's tail read directly on the light cone,** without the equation, has a correlation above 0.8 at 7 of 40
  states only, and 3 % to 13 % of the wave's size above D 4.4.

**What was chosen.** The ring, the least distance 2.5 from a reversal's line, 16 modes, an assumed error of 5 % and a
prior that the wave on the light cone is no larger than on the ring were set while solutions 3 and 4 were in view. They
are the same for all states. Planted waves come back within 1 % (median) and 21 % (worst). On a ring closer in, the wave
is no longer small, and errors grow on the way out.

## 3. The number of turns

On the line of zero field of a rest let $`\rho_0`$ be the place of the leftover's first zero outside the core. The turns
of the wave from the light cone to it are $`[\arg H^{(1)}_\mu(m\rho_0) + \pi\mu]/2\pi`$, $`\mu = d/w_0`$,
$`m^2 = 2 - n/4`$ (`count`):

| D | 3.225 | 3.5 | 4 | 4.4 | 5 | 5.4 to 5.5 | 6 |
|---|---|---|---|---|---|---|---|
| solution 3, less 3 | | −0.053 | −0.037 | −0.030 | −0.019 | +0.017 | |
| solution 4, less 4 | −0.149 | −0.115 | −0.046 | −0.023 | −0.017 | +0.013 | |
| solution 5, less 5 | | | | | | | +0.189 |

So solution k has k turns, within 0.15 up to D 5.5, and the next zeros follow half a turn later. This is the one
relation of PERIOD_CLOSURE.md, read from the wave itself. Its constant there, 0.24 to 0.48, is mostly the distance
between this zero and the place called b. Why the offset is small is not derived, and it grows above D 5.5.

## 4. No second relation

- **The equation in mid-rest is local.** With a period that is 3 % too long in the equation the carried wave of solution
  4 keeps correlations of 0.88 to 0.99 and its sizes (`carry --period=1.03`). The reversals and the period enter only
  near the reversals.
- **A free rate always closes** (`free`). Take a core of any rate F over the rest (nine numbers), its tail near the
  core, and ask for a wave that repeats and is regular at the light cone. At D = 4 every h from 5.3 to 8.1 has such a
  rate, with misfits of 0.8 % to 1.4 %. The solved ones are 5.66 and 7.51, and nothing singles them out. With a wrong
  mass the misfit is 3.0 % to 3.7 %, so the test can fail.
- **Waves from the reversals do not die out within a rest** (*by hand*). On the core's straight path the steady tail and
  a wave of this kind both fall by $`e^{-nh/2}`$ per rest. In between their ratio changes by
  $`e^{\mu\,[\mathrm{artanh}(t/s) - t\,\mathrm{artanh}(1/s)]}`$, t from −1 to 1, which is within $`e^{\pm0.18}`$ for
  solution 4 at D = 4. That fits the center's rate, which never settles: at the places 0.2, 0.35, 0.5 and 0.65 of the
  rest it is 2.28, 1.88, 1.62 and 1.52 for solution 3 and 2.42, 1.87, 1.57 and 1.43 for solution 4 at D = 4, nearly one
  function of the place.

## 5. The push on the light rings

A further pair of light rings ends where light makes m whole oscillations in half a period, moved by the push $`F_m`$ of
harmonic m ([RING_RESONANCES.md](RING_RESONANCES.md), section 3). If the wave on the light cone supplied it, $`F_m`$
over the wave's part with m turns would be one number.

| D | solution | F₁, F₂, F₃ | parts of the wave with 1, 2, 3 turns |
|---|---|---|---|
| 3.225 | 4 | 0.350, 0.222, 0.130 | 6.8, 4.4, 0.4 ×10⁻⁴ |
| 3.5 | 4 | 0.236, 0.136, 0.064 | 6.3, 4.3, 1.0 ×10⁻⁴ |
| 4 | 4 | 0.206, 0.107, 0.046 | 13, 8.3, 1.5 ×10⁻⁴ |
| 3.5 | 3 | 0.173, 0.069, 0.033 | 74, 47, 7 ×10⁻⁴ |

Over the 18 states from D 3.2 to 4 the ratio runs from 16 to 517, 11 to 853 and 16 to 3637 for m = 1, 2 and 3 (`push`).
For solution 4 the push falls from D 3.2 to 3.9 while the wave's parts grow. Split in time, $`F_1`$ comes mostly from
the rest, where the center's rate changes slowly, and $`F_2`$ and $`F_3`$ about equally from the rest and from the fifth
of the half period around the core's reversal. So the ends of the light rings measure the core, not this wave.

## 6. States kept back

Solution 4 at D 3.15, 3.175 and 3.2 and solution 5 at D 6 to 7.5 were opened once, after sections 1 to 3 were written
down (`blind`).

| Forecast | Result |
|---|---|
| near the core, correlation above 0.9 at all 8 | 0.978 to 0.994, held |
| size there 0.82 ± 0.03 (solution 4), 0.8 to 1.1 (solution 5) | 0.82; 1.08 to 1.11, held but for 0.01 at D 7.5 |
| carried, solution 4: correlation above 0.85, miss below 0.5 | 0.94, 0.99, 0.95 at D 3.15, 3.175, 3.2 and at most 0.36, held |
| carried, solution 5: correlation above 0.85 at three of five | **failed at all five in that run** |
| turns less 5, solution 5 at D 6: +0.19 ± 0.04 | +0.189, held |
| turns less 4, D 3.2, 3.175, 3.15: −0.157, −0.165, −0.172, each ± 0.015 | −0.146, −0.148, −0.144, one of three |

The failure was numerical. The series at the light cone was started at a fixed place, and rounding errors then grew by
up to 10⁴. The fit missed its own ring by 52 % to 82 %, which showed it. With the start tied to the series' radius of
convergence solution 5 has correlations of 0.96 to 0.98 and misses of 0.18 to 0.31. Nothing else was changed, but for
solution 5 this is no longer a blind test. `march` now checks these numbers. The repair also moved the three
correlations of solution 4 by up to 0.06.

## 7. An error in an earlier note

`seen_zeros` in `period_closure.py` puts O too high in ln r by h/2, because its two readers of ln r count from different
zeros. The distance to a reversal's line less $`\ln\cosh\chi(y)`$ must be ln 2. It is ln 2 + h/2 there
(`plane --mutate=origin` fails). So two statements of PERIOD_CLOSURE.md section 3 fall:

- "against $`J_{-\mu}`$ its phase moves by −0.28 of a turn per solution at D 4 and by −0.26 at D 3.5". With the right O
  it moves by at most 0.013 at D 4 and by 0.04 at D 3.5 on that note's own lines (a corrected copy, not in this
  repository), and by −0.01 and −0.06 from solution 3 to 4 on the line of zero field (section 3).
- "two zeros half a turn apart to 0.04 at D 4". They are 0.41 to 0.44 apart on that note's lines of fixed boost angle,
  and 0.52 on the line of zero field.

So the first half of the gap that the note names there is closed: the wave that is seen has the same phase for each
solution, within these numbers. The relation itself does not use this function and stands. The script and the note were
not changed.

## 8. Tried and failed

- Whole or half whole numbers of turns fit the leftover equally well, as do numbers shifted by 1/4 or 3/4. The earlier
  fits showed only that it is smooth.
- The steady tail of a core with the mean rate: its zeros are in the wrong places.
- The core's tail from a ring closer in, 0.60 to 0.85, to derive the size above D 4.3: correlations of 0.07 to 0.86 at
  six states.
- The leading order for long rests, as a problem in complex rapidity, leaves one function free (*by hand*). It is the
  wave that the core sends out as it reverses.
- With the rate's shape taken from solution 3, and its height and h free, the misfit of section 4 has no minimum near
  solution 4.

The first, third and last were looked at without a script in this repository, so few numbers are given.

## 9. Reproduce

The states are those of REVERSAL_CORE.md section 6 and PERIOD_CLOSURE.md section 5 in `../core-states`. BG is an empty
folder for the light rings' samples.

```sh
S=solver/newmath/rest_wave.py
for c in master march "plane ../core-states" "tail ../core-states" "carry ../core-states" "count ../core-states"; do python3 $S $c; done
for c in "free ../core-states" "blind ../core-states" "cone ../core-states" "plot --check"; do python3 $S $c; done
python3 solver/newmath/ring_resonance.py sample ../ring-states/*.rts --bg=BG && python3 $S push ../core-states BG
```

`cone` exits 1, as told in section 2. The others exit 0. `../ring-states` holds links `sK_D.rts` to the states of
solutions 3 and 4 up to D 4 that the script names. Planted faults that exit 1: `master --mutate=well`, `sign`;
`march --mutate=start`; `plane --mutate=origin`, `mass`; `tail --mutate=rate`, `reverse`; `carry --mutate=swap`, `mass`,
`depth`; `count --mutate=origin`; `free --mutate=mass`. The controls run on every fourth state. `mass` and `depth` of
`carry` are weak: they break 3 and 2 of 6 states. The numbers are in `rest_wave.csv` and `rest_wave_curves.csv`.
