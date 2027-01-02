# The near part K(ω, ℓ) at D = ∞, and the periods that follow from the two parts (#1326)

![Top: the calculated solutions miss the solved ones by at most a hundredth of a step. Middle: the size of K at held
frequencies depends on the shape. Bottom: the angle of K.](../solver/inner_conv/data/near_part.svg)

*Numerical evidence* throughout, except where a formula is called derived (formal, by hand). Code
[`near_part.py`](../solver/inner_conv/near_part.py). The names are those of [LADDER_LAW.md](LADDER_LAW.md): S, S₀, k, B,
ℓ = ln(2ω/artanh k), the size and phase conditions, the far part τ and the near part K.

## Verdict

1. **The solutions follow from the two parts alone.** K and τ are read from 54 held solves, none of which is a
   solution. Smooth functions through them give solutions 6 to 33 within 0.01 of the distance to the next one, and their
   periods within 0.024%. The forecast was committed before the comparison (67ef40ea7).
2. **K depends on the frequency and on the shape.** At held ω from 3 to 4.5 its size rises with ℓ. At ω 7.96 it no
   longer does. K as a function of ω alone fits the same solves eight times worse.
3. **The drift inside one solve came from the reading.** The integral over S was replaced by the value at its peak.
   Done in full, it gives one number over all powers of a solve, within about 0.01 in ln and 0.002 turns.
4. **The angle of K is not −1/4.** At the solutions it goes from −0.233 turns (8) through −1/4 (near 25) to −0.260
   (100).
5. **No formula for K.** The derivation gives about three quarters of its growth with ω at held ℓ. The rest is not
   derived.

## What K is, for a reader at finite D

**The object.** Solve for the center as a power series in u at a given period and shape. In general the series diverges.
Its sums on the two sides of the line u > 0 then differ by a small perturbation of the center, smaller than every power
of the expansion parameter. It is periodic, e^(iθ) times a real factor e^G that the center itself sets, and its one
free number is a complex amplitude z. A center is smooth when z = 0 for every odd harmonic.

**Two contributions.** At large ω this perturbation is a sum, z = τ + K e^(size + 2πi·phase). τ comes from S = ∞ and K
from the region next to S = −S₀, where the curve of the center is a zigzag of null lines. The exponent is the action
between the two places, ω²∫C²/(4S²)dS. It is known. K is the amplitude that is left: how strongly the region near −S₀
excites the perturbation.

**The integral that gives z.** Every late power of the series is an integral of the jump over the line,

```math
Y_{j+1}(\theta)=\int_0^\infty\Bigl(1+\frac au\Bigr)^{j+1}\sum_{\nu}z_\nu\,J_\nu(S)\,e^{i\nu\theta+G_\nu(S,\theta)}\,\frac{du}{u+a}+\text{c.c.}
```

J_ν carries S^(−iνω), so the integrand turns while e^G changes. Both must stay inside the integral. Taking e^G out at
the peak mixes z with its conjugate. That error turns with the power j and grows with ω.

**Where its size comes from.** Three factors, in this order: the strength at which the inner region excites the
perturbation, the change of its amplitude on the way from −S₀ to 0 (about y^0.75, y = S + S₀), and the center's own
deviation from the exact curve, which adds to the action.

**What of it exists at D = 4** (*an argument, nothing computed there*):

- *The number z exists.* At finite D the light cone is a singular point of its own, apart from the center. The
  perturbation there is not smooth, with an exponent that the equations fix (Appendix C of the family paper has it
  inside the Gamma functions). Its complex amplitude must vanish in each odd harmonic. It can be read from late powers
  of a series about a regular point whose nearest singular point is the light cone.
- *The way of reading carries over:* the periodic factor of the perturbation has to stay inside the integral, and the
  higher harmonics have to be unknowns of the same fit.
- *The split into K and τ does not carry over by itself.* It rests on an exponent that is large, of order ω² at D = ∞.
  At D = 4 no such parameter is large, so a small z there can be a near cancellation of parts of order one that no
  exponent separates.
- *The test of a split* is the one used here: each part must be a smooth function of period and shape away from the
  solutions, and the two functions must give the solutions back.

## The reading

`near_part.py` takes the solved center, computes G and the amplitude's change with S for every harmonic ν, does the
integral for each power, and solves for z₁, z₃, … by least squares. The formulas for the amplitude are those of
`mode_factor` in the branch `wip/i1326-sqrtlaw`, written for any ν. The next order in 1/ω is taken from the linear
equations (Kummer's function); it is an angle of about S/ω. The center's own part of that order is left out.

| solve | the older reading (LOW_K.md on `wip/i1326-lowk`) | here |
|---|---|---|
| ω 7.96, ℓ 6.8: change of ln abs(K) per unit of ln S | −0.32 | none seen, scatter 0.007 |
| ω 7.96, ℓ 5.9: wave of period π/ω in ln S | about 0.1 | about 0.01 |
| linear equations, where z = 1 is known | off by 0.03 | off by 4×10⁻⁵ |

*Scatter* is 1.48 times the median distance from the median over up to 16 powers of one solve. It is no bound.

**My expectations of 03:24 UTC, scored.** The wave was to fall below 0.02: it did. The drift was to fall below 0.05 per
unit of ln S: it did. The rise with ℓ was to stay: it did, 0.10 to 0.14 from ℓ 5.3 to 5.9 at ω 3 to 4.54. The readings
in l and in n of a tangent were to meet within 0.05: they do, within 0.022. The first of these expectations was called
for a complex saddle. Doing the integral along real S is the same thing and simpler.

## The two parts at the solutions (`data/near_part_solutions.csv`)

From the tangents of `I1326-arms-dh370`, read again with all stored powers. "Held" is the median of the fits to held
solves, which share no solve with the tangents.

| solution | ω | ln abs(τ) | turns | held: ln abs(τ) | turns | ln abs(K) | turns |
|---|---|---|---|---|---|---|---|
| 8 | 5.841 | −3.745 | 0.020 | −3.743 | 0.020 | 3.285 | −0.233 |
| 12 | 6.648 | −4.005 | −0.036 | −4.003 | −0.037 | 3.687 | −0.238 |
| 16 | 7.343 | −4.122 | −0.082 | −4.134 | −0.084 | 3.982 | −0.242 |
| 20 | 7.963 | −4.201 | −0.124 | −4.194 | −0.123 | 4.181 | −0.247 |
| 28 | 9.049 | −4.192 | −0.191 | −4.193 | −0.190 | 4.514 | −0.252 |
| 36 | 9.996 | −4.092 | −0.242 | −4.101 | −0.244 | 4.765 | −0.253 |
| 45 | 10.948 | −3.929 | −0.291 | | | 4.979 | −0.255 |
| 50 | 11.438 | −3.821 | −0.314 | | | 5.081 | −0.256 |
| 60 | 12.350 | −3.569 | −0.354 | | | 5.265 | −0.259 |
| 75 | 13.591 | −3.174 | −0.395 | | | 5.472 | −0.260 |
| 100 | 15.415 | −2.431 | −0.433 | | | 5.770 | −0.260 |

- The readings in l and in n agree within 0.022 in ln and 0.002 turns. Two J with five powers or more each differ by up
  to 0.03 in ln.
- Against the older table of [the tangents](../solver/inner_conv/data/ladder_law_parts_at_solutions.csv)' successor on
  `wip/i1326-arms`, ln abs(τ) and ln abs(K) are lower by 0.04 to 0.07. The angles are lower by 0.02 turns at 20 and by
  0.04 to 0.05 from 50 on.
- ln abs(K) − ln abs(τ) is minus the size condition at every solution, whatever the reading. So this difference tests
  nothing.

## The solutions from held points alone

`near_part.py balance` fits ln K and ln τ by five sets of smooth terms (13 to 14 complex constants) to 54 rows with ω
from 3 to 10, and solves τ + K e^(size + 2πi·phase) = 0. The result is the median of the five.

| solution | ω calculated | ω solved | miss in steps | period off by |
|---|---|---|---|---|
| 6 | 5.37206 | 5.37292 | −0.003 | 0.016% |
| 10 | 6.26174 | 6.26216 | −0.002 | 0.007% |
| 15 | 7.17736 | 7.17762 | −0.002 | 0.004% |
| 24 | 8.52766 | 8.52698 | +0.005 | −0.008% |
| 33 | 9.65497 | 9.65379 | +0.010 | −0.012% |

*A step* is the distance to the next solution. A number chosen at random would miss by 0.25 on average. The bar of the
program is 0.02, set after this result and before any other.

- **Forecast first:** 14 solutions, none at a frequency of the held solves, written at 03:54 UTC with the reading
  before its last correction. Largest miss 0.0093 (`score`). The solved values of 10 and 15 had been seen in our notes.
- **What the knowledge of solutions did enter:** the held solves sit at the frequencies of solutions 3, 5, 8, 12, 16,
  20, 28 and 36 and near their shapes. The start values of the fits are rough values from older readings. A sixth fit,
  with ln τ linear in ln ω, was left out after the first run because its rms was 0.024 against 0.006 to 0.010.
- **One frequency left out:** without the rows at ω 5.84 solution 8 misses by −0.005, without those at 7.96 solution 20
  by −0.003.
- **Controls** (`controls`): K without the shape misses by up to 0.12 of a step, τ held at one shape by up to 0.12, and
  numbers moved by a half by 0.49 to 0.51.

**The miss runs smoothly from −0.003 to +0.010 and is zero near 18. This is the choice of terms.** Each of the five fits
has its own smooth miss. Two cross zero near 12, one near 18, and two nowhere. At 33 the single fits run from −0.007 to
+0.016. Most of it is in the size (0.02 to 0.05 in ln at 33), and only four rows lie above ω 9. The order in S cannot do
it, since it enters K and τ alike. More rows near ω 10 to 12 should reduce it.

## Is there a formula?

**What the derivation gives.** Near −S₀ put S = −S₀ + S₀Y/ω. To leading order only ℓ is left there. Carried to S = 0,

```math
\ln|K|=\tfrac12\ln 8B+2BS_0+\ln2\pi+\tfrac12\ln\Bigl(1-\frac Y\omega\Bigr)-\Lambda\Bigl(\frac Y\omega\Bigr)
+\omega^2\!\int_{-S_0+S_0Y/\omega}^{0}\frac{C^2-C_0^2}{4S^2}dS+\ln q(Y,\ell).
```

Λ is the amplitude's change on the closed form. It falls like (Y/ω)^0.7 to (Y/ω)^0.8 and hardly depends on k (at most
0.01 for k from 0.018 to 0.12). q is the inner region's strength, a function of ℓ alone once Y is fixed. So the
derivation allows a power of ω times a function of ℓ, times a slow function of k.

- **The power.** From ω 7.96 to 15.4 at ℓ 6.8 ln abs(K) grows by 1.62, like ω^2.5. The derived terms give ω^1.8 to
  ω^1.9. The rest, ω^0.6, should not be there if q depended on ℓ alone. It hardly fades between ω 4.5 and 15.4.
- **Tried and excluded as its cause:** the term of order ω from the true center's asymmetry. It is at most 0.013.
- **My expectation failed in its reason.** I expected the derived terms to make the slope in ℓ fall with ω. The slope
  does fall, from +0.2 per unit of ℓ at ω 3 to −0.05 at 7.96. But the derived terms give almost the same slope at every
  ω.

**Plain forms** (`forms`, `data/near_part_forms.csv`), fitted to 38 held rows with ω up to 9 and then asked at the
solutions, which they have not seen:

| form | constants | rms, held | miss at 36 | miss at 100 |
|---|---|---|---|---|
| ln abs(K) = −0.006 + 2 ln ω − 6.5/ω² | 2 | 0.115 | −0.22 | −0.32 |
| ln abs(K) = −1.381 + 2.669 ln ω | 2 | 0.081 | 0.00 | +0.15 |
| ln abs(K) = −0.751 + 2.365 ln ω + 8.03k − 58.3k/ω | 4 | 0.007 | +0.02 | +0.09 |
| turns of K = −0.277 − 0.71/ω² + 0.89k | 3 | 0.003 | +0.005 | +0.011 |
| turns of K = −0.028 − 1.03/ω² − 0.035ℓ | 3 | 0.004 | −0.004 | −0.012 |

- **The plainest that holds** is the third for the size, good to 0.02 up to ω 10 and not beyond, and the fourth for the
  angle. They are descriptions. The derivation gives neither.
- **A limit of the size at large ℓ is not shown.** At ω 4.54 ln abs(K) rises ever more slowly. Over seven shapes it is
  2.83 − 4.84k with an rms of 0.005. An exponential in ℓ with a free rate is no better and finds the rate 1.02, which is
  k itself. At ω 7.96 it falls from 4.191 at ℓ 6.0 to 4.149 at 6.8. The derived factor √B goes to zero with k, which
  speaks against a limit, if q does not grow as fast.

## A third part

The curve is a zigzag again at S₁ = −S₀ + iπ/(2B). `third` adds a part with the exponent of S₁ and the amplitude K times
one constant to both fits. It comes out at 0.08 of τ at ω 7.96, with an error of the fit of 0.02. **This is no sign of
such a part:** its phase against τ hardly changes with the shape, so a smooth τ can imitate it. A planted part of a
third of τ is found. So for ω from 5 to 10 and shapes up to those of the solutions a part from S₁ is at most about 15%
of τ, if its amplitude goes like K. That is 10⁻⁵ of K.

This does not decide between the limits 1.895 and 1.932. With the fitted amplitude such a part would be a tenth of τ at
solution 20 and a quarter at 50 to 100, and by its exponent it must lead in the end. Held solves near the shapes of
solutions above 50 could see it there.

## Appendix C of the family paper

| sentence | state |
|---|---|
| "a solution exists where they cancel" | holds, now tested without solutions |
| "The derivation does not give the constants a_k and β." | holds |
| "We take them from the solutions at D = ∞ …" | holds; they can also be taken from held solves (below) |
| the exponent, the matching conditions, the limit 1.89506 | not touched: a_k and β are ln abs(K/τ) and the angle between them, and both stay small against ω² up to 100 |
| "Computations at given period and shape show no sign of it, for ω from 8 to 16 and shapes outside the range of the solutions." | holds, and can be widened (below) |

Proposed after "The derivation does not give the constants a_k and β.":

> Numerical solutions of the equations at given period and shape, none of them a solution in our sense, give both
> perturbations separately. The median of five smooth fits to them reproduces the frequencies of solutions 6 to 33
> within about $0.01$ of the distance to the next solution. We have no formula for the two amplitudes.

Proposed in place of the last sentence on S₁:

> Computations at given period and shape show no sign of it, for $\omega$ from 8 to 16 at shapes outside the range of
> the solutions. For $\omega$ from 5 to 10 and shapes up to those of the solutions it would have to be smaller than
> about $15\%$ of the perturbation from $S=\infty$, if its amplitude is proportional to that of the one from $S=-S_0$.

## Not done

- Solutions 45 and 60: no held solves near ω 11 and 12 were read.
- Above ω 10 the two parts are known at the solutions only.
- No second program for the reading. The held solves and the tangents share the solver and `near_part.py`.
- The part of the growth of K that the derivation does not give.

## Commands

From `solver/inner_conv`, with the packages of [requirements.txt](../requirements.txt) and, for `forms`,
requirements-dd.txt:

| command | what it does |
|---|---|
| `python3 near_part.py score` | exit 0: the committed forecast against the solved solutions, bar 0.02 |
| `python3 near_part.py balance` | exit 0: the same from the current table; exit 1 with `--mutate=flat`, `far`, `label` |
| `python3 near_part.py controls --write` | the three mutations at the 14 numbers |
| `python3 near_part.py check NPZ` | exit 0: z = 1 for the linear equations, one number over the powers of a held solve; exit 1 with `--mutate=swing`, `conj`, `real`, `leading` |
| `python3 near_part.py held NPZ ... --write` | the table of held solves, 4 minutes on 2 cores |
| `python3 near_part.py tangent STATES LOGS --write` | the tangents, 2 minutes |
| `python3 near_part.py solutions --write`, `forms --write`, `third` | the other tables |
| `python3 plot_near_part.py --check` | exit 0: the stored figure is the current one |
| `python3 next_periods.py check` | exit 0: 110 and 125 from solutions 50 to 100, with no split into parts |

NPZ are `I1326-law2-mm5/held/*.npz` of choptuik-large-d-raw and `new/*/held_*.npz` of `I1326-lowk-m3/solves.tar.xz` of
choptuik-large-d-raw2. STATES holds the solved states as `nN.txt`. LOGS holds the tangent logs of `I1326-arms-dh370`
(folders r2 to r9) as `nN_J<J>.log`, each with its solve's scale a in `nN_J<J>.log.scale`.
