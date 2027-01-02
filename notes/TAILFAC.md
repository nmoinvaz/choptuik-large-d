# The far part's factor from held solves, away from the solutions (#1326)

## Verdict

All of this is *numerical evidence*. The errors quoted are spreads between runs and fits, not bounds.

1. **One held solve gives one value of τ(ω, α²),** with no number taken at a solution. Up to α² = 0.26 it is
   α²ρ + α⁴ρ₂ + α⁶ρ₃, and the ρ left free in the fit matches the one computed from the resonance of three waves.
2. **ρ₂ grows close to ω^1.5 and turns about 0.55 radians per unit of ω.** That is a fit with four numbers, not a law.
3. **A fit of τ and 𝒦 together, on held shapes next to a solution,** gives 𝒦 without the solution: ln|𝒦| = 3.26 at
   ω = 5.841 and 4.23 at ω = 7.963, at −0.233 and −0.250 turns.
4. **With τ from the table, the size and phase conditions give the periods of solutions 10 to 60 within 0.25%**
   of the stored ones, against 0.7% to 6% with τ = 1.
5. **At solution 20 the held angle of τ sides with the stored solves, not with the tangent reading.**

## How a value is read

`tailfac.py` holds ω and the shape α² = (1 − k)/(1 + k) in the ladder solve and reads the top powers:

- τ is the first harmonic of the power over the late formula, times the mode factor A(S) of the solved center
  ([SQRTLAW.md](SQRTLAW.md)).
- The reading swings with period π/ω in ln S. The value is the constant of a fit with that period and its half, over the
  two periods at the smallest S. A reading shorter than 0.7 periods is not used.
- Next to a solution the reading is τ plus 𝒦 e^(size), the near part. For the table, 𝒦 is taken as ln|𝒦| =
  1.5 ln ω + 2.32 − 9.47/ω at −1/4 turn, and a row whose near part is more than 0.3 of the reading does not stand.
- Above α² = 0.875 only M ≥ 21 is used: at ω = 7.963 and α² = 0.885, M = 13 is off by 0.12 in ln. A value there also
  needs two J within 0.1 of each other in ln.
- At large ω and α² the solve can converge to another root, whose reading is wrong by up to several units in ln. The
  center tells them apart: at ω ≤ 9.996, |Y₀₁/Y₀₀| depends on the shape and hardly on ω (0.092 at α² = 0.8, 0.113 at
  0.87). `tailfac.py family` leaves out a state more than 3% off the ω = 7.963 curve, or whose phase of Y₀₁/Y₀₀³ is more
  than 0.08 from −π ([`data/tailfac_family.csv`](../solver/inner_conv/data/tailfac_family.csv)).

[`data/tailfac.csv`](../solver/inner_conv/data/tailfac.csv) has every reading. The row with `best` = 1 stands for its
ω and shape, with `err_ln_far` the largest of the fit's spread, the other angle of 𝒦, a tenth of the near part and the
distance to the other runs; `runs` = 1 means there is no second run.

## Small shapes

From [`data/tailfac_series.csv`](../solver/inner_conv/data/tailfac_series.csv). "free ρ off" is the distance of the
fitted ρ from the computed one.

| ω | ρ₂ | spread | free ρ off |
|---|---|---|---|
| 5.841 | −3.71 + 0.62i | 0.28 | 0.011 |
| 7.963 | −3.68 − 3.81i | 0.64 | 0.031 |
| 9.996 | 3.68 − 6.86i | 0.57 | 0.007 |
| 12 | 10.17 + 1.56i | 0.40 | 0.028 |
| 16 | −11.50 + 13.67i | 0.70 | 0.029 |
| 20 | −0.65 − 21.99i | 2.4 | 0.091 |
| 24 | 33.78 + 23.02i | 4.0 | 0.15 |
| 28 | −17 + 15i | 24 | 0.17 |

At ω = 28 the spread of ρ₂ is as large as ρ₂ and the free ρ misses the bar of 0.15, so `series` exits 1: ρ₂ is not
measured there.

**The form** (`tailfac.py form`, [`data/tailfac_form.csv`](../solver/inner_conv/data/tailfac_form.csv)), fitted on
ω ≤ 20 with ω = 24 and 28 held out:

| form | real numbers | largest miss, fitted ω | miss at 24 | miss at 28 |
|---|---|---|---|---|
| 0.248 ω^1.51 e^(i(−0.26 + 0.5525 ω)) | 3 (speed from the five-wave resonance) | 21% | 30% | 70% |
| the same with the speed free (0.568) | 4 | 15% | 27% | 87% |
| c₀ + c₁ω, complex | 4 | 122% | 123% | 140% |

The power law misses the fitted values by more than their spreads, so it is not the exact form. `form` counts the
value at 28, which is not measured, and exits 1. The blind value at 24 is the one test, and the miss there is 30%.

## Larger shapes

At ω = 7.963:

| α² | 0.1 | 0.2 | 0.35 | 0.5 | 0.65 | 0.8 | 0.87 | 0.9 |
|---|---|---|---|---|---|---|---|---|
| ln\|τ\| | −0.472 | −0.941 | −1.531 | −2.058 | −2.619 | −3.337 | −3.812 | −4.056 |
| arg τ (radians) | 0.091 | 0.063 | −0.093 | −0.262 | −0.427 | −0.601 | −0.694 | −0.750 |

With the factor F0 of the shape divided out, `re_ln_R` in the table moves little at large shapes: at ω = 9.996 it
stays between −1.42 and −1.44 from α² = 0.8 to 0.9, at ω = 11.44 between −1.10 and −1.11 from 0.8 to 0.87, and
at ω = 12 between −0.94 and −1.00 from 0.8 to 0.86. At ω = 5.841 and 7.963 it still moves by several hundredths, and
the angle keeps turning at 7.963.

## Periods from the balance

`tailfac.py balance` solves ln|τ| − ln|𝒦| = size and the phase condition with arg τ, for solutions 10 to 60
([`data/tailfac_balance.csv`](../solver/inner_conv/data/tailfac_balance.csv)). τ comes from the table: at each ω a
weighted cubic of ln R in α² from 0.5 on, and a natural spline in ω between them. No number is taken at the solution
solved for. 𝒦 is ln|𝒦| = 1.5 ln ω + 2.10 − 9.98/ω at −1/4 turn, fitted earlier on tangent readings.

| solution | 10 | 15 | 24 | 33 | 45 | 60 |
|---|---|---|---|---|---|---|
| period over stored, with the table | +0.25% | +0.22% | +0.13% | +0.08% | +0.08% | −0.07% |
| with τ = 1 | +6.30% | +4.21% | +2.53% | +1.72% | +1.13% | +0.71% |
| table without ω = 9.996 | +0.25% | +0.22% | +0.16% | +0.15% | +0.10% | −0.07% |

- The other form of 𝒦, ln|𝒦| = 2 ln ω + 0.19 − 23.3/ω², moves no period by more than 0.02%.
- Solutions 45 and 60 have α² = 0.926 and 0.929, above the last shape of every ω. Both are carried past the table in
  shape, and solution 60, at ω = 12.3, in ω as well. As top shapes came in they moved between +0.03% and +0.12%, and
  between −0.09% and +0.05%: read them to 0.1%.
- `--mutate=label`, which takes the neighboring solution's phase, moves the periods by 0.7% to 2.8%.

## 𝒦 without a solution, and the tangent reading

`tailfac.py nearfit` fits the readings of the shapes next to a solution as a smooth τ plus 𝒦 e^(size), 𝒦 one complex
number ([`data/tailfac_nearfit.csv`](../solver/inner_conv/data/tailfac_nearfit.csv)). `--mutate=none`, which leaves the
near part out, misses by 0.4 to 0.5 of the far part and fails.

At the two solutions' own shapes the held reading is e^(−7.3) and e^(−8.5), as it has to be where the two parts
cancel. The fitted far part there, beside `notes/ARMS_APART.md`:

| solution | ln\|τ\| held | tangent | stored solves | turns of τ, held | tangent | stored solves |
|---|---|---|---|---|---|---|
| 8 | −3.73 to −3.75 | −3.685 | −3.724 | 0.022 to 0.026 | 0.0232 | 0.0211 |
| 20 | −4.11 to −4.13 | −4.145 | −4.146 | −0.120 to −0.122 | −0.1060 | −0.1252 |

- The note's open angle (tangent less stored, +0.019 turns at 20) comes out on the side of the stored solves.
- The angle of 𝒦 from the held shapes, −0.233 and −0.250 turns, is not the tangent's −0.229 at both solutions.
- The tangent holds τ and 𝒦 fixed along its direction. The slopes of τ in α² and ω from the table give an angle
  error of only −0.016 radians at solution 20, with the wrong sign (`tailfac.py tangent`). The cause is not found.
- The fit also takes 𝒦 constant, over the shapes 0.8 to 0.9085.

## Limits

- At ω ≥ 11.4 a long step in α² or ω lands on another root. Short predicted steps with M = 29 stay on the curve up to
  α² = 0.91 at ω = 11.44 and 12.
- The readings above 0.87 there are not values. The window shortens, and at ω = 11.44 and α² = 0.89 two J differ by
  0.12.
  At ω = 12 and α² = 0.87 the one reading spans 0.79 periods with spread 0.16: do not use that row.
- At ω = 12 and α² = 0.83, M = 21 has no root on the curve: |Y₀₁/Y₀₀| is 0.092 or 0.107 depending on the start, each
  at two J. M = 29 gives 0.099, as ω = 9.996 and 11.44 do, so M = 21 is too few there. At α² = 0.8, M = 21 and 29 give
  the same root (ln τ differs by 0.0002).
- At ω = 9.996 and α² = 0.91 the two J differ by 1.1 in ln, and no value is given. The cause is not found.
- 𝒦's form is used to take the near part off the table's rows. Its angle changes τ by 0.008 at α² = 0.9, ω = 7.963.
- At ω = 6.6 the near part is most of the reading from α² = 0.89 on, and the two-part fit misses its bar (0.11 to 0.2
  against 0.05), so no far part is given there.
- At ω = 28 and α² = 0.15 the two J differ by 0.36.

## Commands

From `solver/inner_conv`, with multidouble's package in `--md=DIR` where this Python lacks it:

    cargo build --release --manifest-path ladder/Cargo.toml
    python tailfac.py chain OUT W J M A2,... --exe=LADDER [--a=SCALE] [--from=STATE]
    python tailfac.py table READ.csv ...
    python tailfac.py series [--mutate=alpha]
    python tailfac.py form [--mutate=conj]
    python tailfac.py family STATES.csv ...
    python tailfac.py check [--mutate=alpha|near|family|agree|onej]
    python tailfac.py balance [--mutate=label]
    python tailfac.py nearfit 7.962646 0.9079 [--mutate=none]
    python tailfac.py nearfit 5.8409 0.8705 --from-shape=0.8,0.82,0.84

The states and readings are in `I1326-tailfac-win2/` of choptuik-large-d-raw2.
