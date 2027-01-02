# The size of the source near the center at low frequency (#1326)

*Numerical evidence.* The reading is [`low_k.py`](../solver/inner_conv/low_k.py): ln|𝒦| = ln|unmixed g/tail − τ| −
size condition − A(S), on held solves at one ω and a shape ℓ = ln(2ω / artanh k), with A(S) the derived mode factor of
[SQRTLAW.md](SQRTLAW.md). A larger ℓ is a shape further from the solution, where the source leads the tail by more.

## Verdict

- **ln|𝒦| is not a function of ω alone.** At fixed ω it rises with ℓ. At ℓ 5.3 to 5.9 the three readings differ by
  0.10 to 0.15 for ω ≤ 4.5356, against a bar of 0.03.
- At ω = 7.9626 it moves by 0.05 from ℓ 5.9 to 6.8. A move of −0.36, as a count of powers gave, is not there.
- The two formulas (a) 1.5 ln ω + 2.103 − 9.98/ω and (b) 2 ln ω + 0.186 − 23.30/ω² **are both refuted at one shape**
  ℓ ≈ 6. Near a solution's own shape they are not tested.

## ln|𝒦| against ω and ℓ

| ω | ℓ 5.3 | ℓ 5.6 | ℓ 5.9 |
|---|---|---|---|
| 3.0 | 1.517 | 1.588 | 1.663 |
| 3.5 | 1.913 | 1.994 | 2.059 |
| 4.0 | 2.272 | 2.347 | 2.395 |
| 4.5356 | 2.615 | 2.679 | 2.716 |

| ω | ℓ and ln\|𝒦\| |
|---|---|
| 4.5356 | 4.7: 2.285, 5.0: 2.488 (τ taken off), 6.2: 2.741 |
| 5.1157 | 5.5: 2.969, 5.75: 3.006, 6.0: 3.031 |
| 5.8409 | 5.75: 3.361, 6.0: 3.389, 6.25: 3.423 |
| 7.9626 | 5.9: 4.193, 6.0: 4.202, 6.8: 4.153 |

Sources: `data/ladder_low_k_omega.csv`, `ladder_low_k_near.csv` (4.7 and 5.0), `ladder_low_k_shapes.csv` (7.9626). The
`pm` there is half the range of six fits, not a bound. It is at most 0.01. The first table is at J = 150. The 5.1157 and
5.8409 rows of the second are at J = 250, and the 7.9626 row at J = 400 and 610.

- **Harmonics.** At ω = 5.8409, 17 harmonics read low by 0.11 at ℓ 6.0 and 0.25 at ℓ 6.25. 33 and 41 agree to 0.001
  at ℓ 6.25. At ω ≤ 4.5356 the change from 17 to 33 is 0.005 or less. At 5.1157 it is up to 0.03.
- **Powers.** Two J at one shape differ by up to 0.038 (5.1157, ℓ 6.0, where the shorter run spans 0.6 of a period), and
  by 0.025 or less at ω ≤ 4.5356.
- **Within one solve** ln|𝒦| still drifts with S, by up to 0.33 per unit ln S (ω 7.9626, ℓ 6.8) and 0.18 at ω 5.8409. So
  A(S) does not flatten this reading fully.
- At ω 4.5356, ℓ 4.7, τ is 0.35 of the source and comes from two solves only. At ℓ 5.0 it is 0.04.

## The formulas

They were fitted to readings with the factor 0.9055 √(S/S₀), which A(S) replaces. Each is moved here by its miss at
ω = 7.9626. Then the reading at ℓ ≈ 6 is above it by (`low_k.py forms`, which takes at each ω the solve with the most
harmonics and then the most powers, so 1.656 at ω 3.0 and 2.699 at 4.5356):

| ω | 3.0 | 3.25 | 3.5 | 3.75 | 4.0 | 4.5356 | 5.1157 | 5.8409 |
|---|---|---|---|---|---|---|---|---|
| (a) | 0.99 | 0.82 | 0.69 | 0.56 | 0.47 | 0.29 | 0.19 | 0.11 |
| (b) | 1.63 | 1.29 | 1.04 | 0.82 | 0.66 | 0.39 | 0.24 | 0.12 |

Of 20 forms with two fitted numbers (`data/ladder_low_k_forms.csv`), the best at these eight ω and 7.9626 is

```math
\ln|\mathcal K| = 2.606\,\ln\omega - 1.215,
```

rms 0.011, largest miss 0.025. It describes this one shape only, since the value moves with ℓ.

At 4.5356 the solution has ℓ = 4.32. The reading falls to 2.285 at ℓ 4.7 and is still falling there.

## The angle

Turns of 𝒦 at ℓ 5.9 (6.0 above ω 5):

| ω | 3.0 | 3.5 | 4.0 | 4.5356 | 5.1157 | 5.8409 | 7.9626 |
|---|---|---|---|---|---|---|---|
| turns | −0.340 | −0.320 | −0.309 | −0.296 | −0.287 | −0.278 | −0.259 |

It moves with ℓ too: at 4.5356 from −0.188 at ℓ 4.7 to −0.303 at ℓ 6.2.

## What the reading cannot tell

ln|g| is split into the tail, the size condition, A(S) and ln|𝒦|. A term of the tail or of the size condition that
depends on k and is missing would show here as 𝒦 depending on ℓ.

## Commands

From `solver/inner_conv`. `NEW` is `new/` of `I1326-lowk-m3/solves.tar.xz` (repository choptuik-large-d-raw2). `HELD` is
`I1326-law2-mm5/held` of choptuik-large-d-raw. In order, they rebuild the tables byte for byte:

```
python3 low_k.py wide HELD/held_w7.96_l*.npz --write
python3 low_k.py wide HELD/held_w4.54_l4.{017,187}_*.npz NEW/w4.54_l{4.7,5.0}_M17/*J150*.npz \
  NEW/w4.54_l5.3_M17/held_w4.54_l5.3_J150_M17.npz --write=near
python3 low_k.py low $(ls NEW/w*_M*/held_*.npz | grep -v 'w4.54_l4.7\|w4.54_l5.0') --write
python3 low_k.py forms --write
python3 low_k.py level --write
python3 low_k.py check
```

One held solve, for which `low_k.py`'s first lines name the states:

```
python3 low_k.py solve e25/n3.txt 4.535618:5.3 --keep=DIR
```

`check` plants a known 𝒦 and exits 0; with `--mutate=tau`, `mode` or `size` it exits 1.
