# lowk part 2: omega 9.996 and 11.438

**The question, at which ω the ℓ dependence ends, is not answered.** At the three shapes asked for, the reading breaks:
ln|K| jumps to 13.7 and 29.8. It breaks between ℓ 6.42 and 6.5 at ω 9.996. Why is not known. *Numerical evidence.*

```
ln|K| read at omega 9.996 (J 600, 33 harmonics); the number under each point is the size condition

  ell     6.35       6.42   |   6.50
  ln|K|   4.64       4.80   |  13.72        usable left of the bar, broken right of it
  size   -0.09       4.3    |   9.6
```

| ω | ℓ | J | ln\|K\| | turns | slope in ln S |
|---|---|---|---|---|---|
| 9.996 | 6.35 | 600 | 4.64 | −0.256 | −0.15 |
| 9.996 | 6.42 | 600 | 4.80 | −0.248 | −0.00 |
| 9.996 | 6.5 | 600 | 13.72 | +0.05 | −1.59 |
| 11.438 | 6.7 | 800 | 29.76 | +0.32 | −2.00 |

- The first two arch by 0.25 over S/S0 0.52 to 0.72 and differ by 0.08 to 0.22 at the same S. The fit spread of 0.005
  does not cover that. So they cannot test an ℓ term of 0.05.
- The walk is not at fault: ℓ 6.5 walked from ℓ 6.35 gives 13.7214 again.
- **Too few harmonics is not ruled out.** In the J = 600 states that were read, the last two of 17 columns are
  2 × 10⁻⁵ of the largest at j = 10 (ℓ 6.5) and 4 to 5 × 10⁻⁶ (ℓ 6.35, 6.42). The J = 332 walk states are not
  resolved (5 × 10⁻² at ℓ 6.5), and there 33 and 41 harmonics differ by up to 17 times in |Y_j0|. The J = 480
  comparison was still running at this report. It appends to `readings.txt` on raw2 and pushes itself.
- No reading at 9.996 or 11.438 is checked with 41 harmonics.
- J = 800 at 11.438 stalls with 5 fraction words (step near 10⁻²) and converges with 6.

## The exp(−2ℓ) test

Written down before the solves (`data/ladder_low_k_level_ahead.csv`): with the size taken from ω 4.5356, ln|K| sits
0.013, 0.007, 0.004 below its level at ω 9.996 (ℓ 6.5, 6.8, 7.1), and 0.009, 0.005, 0.003 at 11.438 (6.7, 7.0, 7.3).
With a size growing as ω^1.89, about five times that. **Not tested:** no usable pair of shapes at either ω.

The form itself fits ω 4.0 to 5.12 only. The size is flat from 4.54 to 5.12, 1.6 times at 5.84, and at 7.96 ln|K| falls
with ℓ.

## Solves asked for

- Run: 9.996 ℓ 6.5; 11.438 ℓ 6.7.
- Running at this report: 9.996 ℓ 6.8, whose walk needs retries. It pushes itself.
- Not solved: 9.996 ℓ 7.1; 11.438 ℓ 7.0 (ended by hand to free a thread) and 7.3.
- Added: 9.996 ℓ 6.35 and 6.42.

## Forecast

Missed: 4.80 ± 0.05 at ℓ 6.5, 5.13 ± 0.05 at 11.438, turns −0.25 ± 0.01, and 9 ± 2 at ℓ 6.42. Scores in `forecast.md`.

## Program changes (low_k.py)

- `level` fits the approach to a level in ℓ.
- A solve whose powers are too small is skipped, not a crash.
- Powers above 609 are read. No committed table uses J above 610.

After these: `check` exits 0, and `--mutate=tau`, `mode`, `size` exit 1.

## relations.csv, part 2

Nothing confirmed or refuted. No new row.

---

# Part 1

**Both formulas are refuted as formulas in ω alone: at a held ω, ln|K| rises with the shape ℓ.** At ℓ ≈ 6 both lie below
the reading. At the solution's own shape neither is tested.

## Table (numerical evidence)

ln|K| with A(S). Each value is the mean of six wave fits; their half range is at most 0.01 and is not a bound.

| ω | ℓ 5.3 | ℓ 5.6 | ℓ 5.9 | turns at 5.9 | (a) below by | (b) below by |
|---|---|---|---|---|---|---|
| 3.0 | 1.517 | 1.588 | 1.663 | −0.340 | 0.99 | 1.63 |
| 3.5 | 1.913 | 1.994 | 2.059 | −0.320 | 0.69 | 1.04 |
| 4.0 | 2.272 | 2.347 | 2.395 | −0.309 | 0.47 | 0.66 |
| 4.5356 | 2.615 | 2.679 | 2.716 | −0.296 | 0.29 | 0.39 |
| 5.1157 | (5.5: 2.969) | (5.75: 3.006) | (6.0: 3.031) | −0.287 | 0.19 | 0.24 |
| 5.8409 | (5.75: 3.361) | (6.0: 3.389) | (6.25: 3.423) | −0.278 | 0.11 | 0.12 |

- "below by": the formula after moving it by its miss at ω 7.9626 (it was fitted with the √ factor), against the
  reading at ℓ ≈ 6 with the most harmonics and powers (1.656 at ω 3.0, 2.699 at 4.5356).
- At 4.5356 (solution at ℓ 4.32): 2.285 at ℓ 4.7, 2.488 at 5.0, 2.741 at 6.2. Still falling toward the solution.
- Three ℓ do not agree within 0.03: they differ by 0.15, 0.15, 0.12, 0.10 at ω 3.0 to 4.5356, 0.06 above.
- Wide range at ω 7.9626: ℓ 5.9 4.193, 6.0 4.202, 6.8 4.153 (M 33), 4.154 (M 41). It moves by 0.05, not by −0.36.
  That is at your bar of 0.05, and the count of −0.04 per 0.1 in ℓ is not what is seen.
- Best form with two numbers, of 20 tried, at ℓ ≈ 6 only: ln|K| = 2.606 ln ω − 1.215, rms 0.011, largest miss 0.025.
- Angle: −1/4 turn only near ω 8. It goes to −0.34 at ω 3, and moves with ℓ (−0.188 at ℓ 4.7, ω 4.5356).

## The law test at 5.841

It does not hold well. Within one solve ln|K| with A(S) still drifts with S, by up to 0.18 per unit ln S at ω 5.84 and
0.33 at 7.96. What is left swings with period π/ω in ln S, and the values above fit that swing out.

## Caveat

A term of the tail or of the size condition that depends on k and is missing would look the same as K depending on ℓ.
This reading cannot tell the two apart.

## Commits (wip/i1326-lowk, tip before this report 06516c35e)

- e931d6e00 inner_conv: bring in the reading of the two parts apart
- dcb5e59d2 inner_conv: bring in the derived mode factor of the late terms
- 3dd2bf2b7 inner_conv: read ln K against the shape at omega 7.9626
- 6450ee2b8 inner_conv: fit the swing of ln K at its own period, add the held solves
- 06516c35e inner_conv: read ln K at low frequency, where it depends on the shape

Note: notes/LOW_K.md. Script: solver/inner_conv/low_k.py. Raw: choptuik-large-d-raw2, I1326-lowk-m3.

## Commands

| command | exit | decisive line |
|---|---|---|
| low_k.py check | 0 | largest error in ln\|K\| 0.00e+00, in turns 0.00e+00 |
| low_k.py check --mutate=tau | 1 | 6.39e-02, turns 1.48e-02 |
| low_k.py check --mutate=mode | 1 | 4.86e-01 |
| low_k.py check --mutate=size | 1 | 9.80e+00 |
| low_k.py wide, wide --write=near, low, forms (the note's lines) | 0 | tables rebuilt from the archive, no diff |
| low_k.py solve e25/n3.txt 4.535618:5.3 | 0 | J 150 done; read back, ln K 2.6166, as in the table |
| wrap_prose.py --since origin/main | 0 | 0 of 501 files gained long lines |
| proof_status_lint.py | 0 | 0 lines listed |
| check_links.py | 0 | 5103 links, 0 broken |
| make_doc_index.py check | 0 | check: pass |
| check_csv_makers.py | 0 | 1657 tracked CSVs |
| check_la_sites.py | 0 | 0 left |

## Not done

- No ℓ near a solution's own shape except at ω 4.5356.
- At ω ≤ 4.5356 nothing above ℓ 5.9 with 33 harmonics, except ℓ 6.2 at 4.5356.
- Two J only at some shapes. They differ by up to 0.038 (5.1157 ℓ 6.0), by 0.025 or less at ω ≤ 4.5356.
- No second program for the held solves or the reading.
- origin/main has moved since the branch point. Not rebased.

## Wrong, in what was given

- "K does not change with l": holds to 0.05 at ω 7.9626 above the solution, not at low ω.
- The formulas' eight points are at solutions' frequencies. If they were read at the solutions' own shapes, they are
  not the quantity read here, since K depends on the shape.
- 17 harmonics are too few at high ω: at 5.8409 they read low by 0.11 at ℓ 6.0 and 0.25 at ℓ 6.25.

## Forecast

Mostly missed: the low-ω values, agreement of three ℓ, flatness within a solve, 2.51 at ℓ 4.7 (read 2.285). Met: the
move at ω 7.96, M 33 against M 41, (b) refuted. Scores in forecast.md.

## Proposed findings row

At infinite D the source strength ln|K| read from held solves at a fixed frequency rises with the shape l: by 0.10 to
0.15 from l 5.3 to 5.9 at omega 3 to 4.54, and from 2.29 at l 4.7 to 2.74 at 6.2 at 4.54. So it is not a function of
omega alone. At omega 7.96 it moves by 0.05 from l 5.9 to 6.8. Status: numerical evidence.

## relations.csv

No row confirmed or refuted. The nearest is R258 (the inner problem does not fix the size). Proposed row:

topic `Structure of the problem`; thing_a `size ln|K| of the source near the center at D = ∞`; thing_b `frequency ω and
shape ℓ of a held solve`; relation `At a held frequency it rises with the shape, so it is not a function of ω alone.`;
kind `none`; status `numerical evidence`; valid_for `D = ∞, ω 3 to 8, held solves above the solution's shape`;
how_well `0.10 to 0.15 from ℓ 5.3 to 5.9 at ω 3 to 4.5; 0.05 from ℓ 5.9 to 6.8 at ω 7.96`; source `notes/LOW_K.md`.

## Proposed issue comment

Read the source strength near the center at infinite D from held solves at ω 3 to 7.96. At a held frequency ln|K| is not
fixed: it rises with the shape, by up to 0.46 between ℓ 4.7 and 6.2 at ω 4.5356. The two formulas in ω alone do not
describe held solves.

| case | expected |
|---|---|
| held ω ≤ 4.54, ℓ 5.3 to 5.9 | ln\|K\| rises by 0.10 to 0.15 |
| held ω 7.96, ℓ 5.9 to 6.8 | ln\|K\| moves by 0.05 |
| ℓ ≈ 6, ω 3 to 7.96 | ln\|K\| = 2.606 ln ω − 1.215, largest miss 0.025 |
