# The size of the field at the center against the period (#1326)

Notation: $`n = D - 2`$, $`h = \Delta/2`$, A the largest $`\sqrt2\,|\phi|`$ at the center, k the solution's number, and
$`s_k = (A_{k+1} - A_k)/(h_{k+1} - h_k)`$ the slope from one solution to the next at one D.

**Verdict.**

1. **The slope falls with k,** from solution 2 on, at every one of the 38 D from 4 to 46 that has two slopes or more,
   up to solution 11 (*numerical evidence*).
2. **Its limit a(D) is not fixed by the data.** The four forms with a limit forecast the highest solved slope within
   0.014 up to D 16, and end 0.11 to 0.29 apart at D 6 to 20. So $`a(D) + b(D)/k`$ is not established, and neither a(D)
   nor b(D) is found.
3. **No second relation, and no periods from it.** The candidates tried can only be refuted by a bound, not
   confirmed. The periods of solutions 4 to 6 without a fitted number are therefore not computed.
4. **The bound that does hold,** if the fall continues, is a(D) below the last solved slope. It refutes
   $`a = \sqrt{2/(D-2)}`$, the guess $`f^2 \to 8/(D-2)`$ of [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md), at D 4 to 5.75.

![The slope against 1/k at D 4, 5, 6, 7, 16 and 20: solved slopes, five fitted forms and where each ends](../solver/newmath/center_size.svg)

Script: [center_size.py](../solver/newmath/center_size.py). Table: [center_size.csv](../solver/newmath/center_size.csv).

## 1. Reading A

φ at the center changes sign after half a period, so it has no free constant. Each kind of state gives F or Y at the
center, and A is the largest size of its antiperiodic integral (the script's header has the formula for each kind).

The same solution and D from two kinds of state (`agree`, the relative difference in A):

| kinds | points | median | largest | points with neither weak | their largest |
|---|---|---|---|---|---|
| flow, log | 9 | 4.0e-08 | 5.4e-07 | 9 | 5.4e-07 |
| flow, RT | 25 | 4.7e-09 | 2.1e-04 | 20 | 6.5e-07 |
| log, RT | 27 | 6.5e-10 | 5.8e-04 | 22 | 4.1e-07 |
| series, log | 35 | 7.8e-10 | 1.9e-06 | 34 | 1.8e-06 |
| series, RT | 45 | 1.7e-09 | 4.0e-04 | 29 | 1.8e-06 |

- **The bar of 10⁻⁶** is met by every median, and at solution 4 at D 5 (spread 5×10⁻¹⁴) and D 4 (2×10⁻¹¹).
- **Not met at two points with neither state weak:** solution 5 at D 11.5 (series against log, 1.8×10⁻⁶) and solution 4
  at D 30 (series against RT, 1.8×10⁻⁶). Not explained.
- **Solution 5 at D 6** from the flow state is 3.9921019723, against an earlier 3.992101971. It is not met from two
  kinds: the RT state there is 3.6×10⁻⁵ off, and its period is 1.8×10⁻⁶ from the solved table's.
- **The large differences** are all at weak states. An RT state can miss the equation that its solver does not impose
  while its own residual is small.

## 2. The table

- **Size.** 662 rows at 535 points (solution, D), of which 40 are weak. A point is *weak* when its period is more than
  10⁻⁶ from the solved table's, its highest harmonics are above 10⁻⁷, or an RT state misses the equations that its
  solver does not impose by more than 10⁻⁷.
- **Range.** Solutions 1 to 11, from D 3.3 for solutions 1, 3 and 4, and at D = ∞.
- **Coverage.** `hp/data/solutions_all_D.csv` has 1429 points of solutions 1 to 11 from D 3.3 to 60. A state was read
  for 494 of them. Of the 935 without one, 758 are solution 1, whose double-double states are not among the four kinds
  read here.
- **D = ∞.** h stays finite and A falls like $`1/\sqrt{D-2}`$, so the table stores $`A\sqrt{D-2}`$. Its slope against
  h is negative, from −3.29 (solutions 1 to 2) to −1.35 (10 to 11). It is a different quantity and is not used below.

## 3. The slopes

| D | 2 to 3 | 3 to 4 | 4 to 5 | 5 to 6 | 6 to 7 |
|---|---|---|---|---|---|
| 4 | 0.98440 | 0.97694 | 0.96518 | | |
| 5 | 0.83132 | 0.81565 | 0.80501 | | |
| 6 | 0.77695 | 0.74967 | 0.73124 | 0.71980 | |
| 7 | 0.77184 | 0.73724 | 0.71473 | 0.69995 | |
| 16 | 0.96019 | 0.87660 | 0.82382 | 0.78704 | 0.75982 |

- **At D 4 the differences grow with k,** 0.0075 and then 0.0118. With $`a + b/k`$ they would halve.
- **From D 44 up** the periods of neighbors cross ([EVEN_SPACING.md](EVEN_SPACING.md) section 6), and the slope has a
  pole there. At D 50 it is −40 from solution 2 to 3.

## 4. The form

Five forms, each fitted per D to all slopes from k = 2 but the highest, which it then forecasts (`holdout`, `score`).
This is not blind: the slopes had been seen when the forms were written down. The last two rows are rivals without a
form: the slope before, and the straight line through the two before.

| forecast minus slope, size | D ≤ 16, median | largest | 16 < D ≤ 40, median | largest |
|---|---|---|---|---|
| $`a + b/k`$ | 0.0038 | 0.014 | 0.0019 | 0.015 |
| $`a + b/(k + 1/2)`$ | 0.0020 | 0.0086 | 0.0011 | 0.0066 |
| $`a + b \ln k`$ | 0.0035 | 0.011 | 0.0065 | 0.052 |
| $`a + b k^{-q}`$ | 0.0013 | 0.0024 | 0.0003 | 0.0026 |
| $`a + b/(k + q)`$ | 0.0008 | 0.0019 | 0.0001 | 0.0003 |
| the slope before | 0.018 | 0.027 | 0.029 | 0.13 |
| the line | 0.0087 | 0.011 | 0.010 | 0.11 |

- **The forms with a fitted q** need four slopes, so they are scored at 4 of the 9 D up to 16 and at 4 of the 11 above.
- **$`a + b/k`$ misses on one side.** Its forecast is above the slope at 18 of the 20 D up to 40. So the slope falls
  faster than $`1/k`$ between the solutions that are solved, and this form's limit is likely too high.
- **$`a + b \ln k`$ has no limit,** and forecasts as well as $`a + b/k`$ up to D 16. The data do not show that a limit
  exists.
- **Above D 40** the forecasts of all forms fail, near the pole.

## 5. The limit

**Written before any fit.** The large-D law (EVEN_SPACING.md section 7) has $`h = F(k/n)/(2\sqrt n)`$ and an A of the
same shape, so $`s`$ depends on $`x = k/n`$ alone. As x grows, $`s \to u/2 = 0.599839`$, where $`u = \coth u`$. This is
the equal-size condition of PERIOD_CLOSURE.md section 4.

The law is the leading order. For the slope at k/n near 1 it is within 6 % at D 7 to 8.5, and far below the solved
slopes at D 4 and 5 (`limit`):

| D | x = k/n | slope, solved | slope, law |
|---|---|---|---|
| 4 | 1.25 to 2.25 | 0.984 to 0.965 | 0.660 to 0.609 |
| 6 | 0.88 to 1.38 | 0.750 to 0.720 | 0.721 to 0.647 |
| 7 | 0.70 to 1.10 | 0.737 to 0.700 | 0.784 to 0.676 |
| 8.5 | 0.85 | 0.701 | 0.727 |

**Candidates for a(D),** written down before their test. Four were tried here. $`D/(2(D-2))`$ and $`D/(4\sqrt{D-1})`$
had been refuted before. Here $`w_0 = 2\,\mathrm{arcoth}\sqrt{D-1}`$, $`z = \sqrt{u^2 - 1}`$ and $`m^2 = 2 - n/4`$.

| candidate | a(D) | above the last solved slope |
|---|---|---|
| G1, the large-D limit at every D | $`u/2`$ | at none of 48 D from 4 to 30 |
| G2, $`f^2 \to 8/(D-2)`$ | $`\sqrt{2/n}`$ | at 14 of 48 D: 4 to 5.75 |
| G3, equal wave sizes at finite D, D above 10 | $`\tfrac12\sqrt{1 + z^2/(\lvert m^2\rvert w_0^2)}`$ | at 6 of 22 D: 10.5 to 14 |
| G4, G3 with $`\lvert m^2\rvert = n/4`$ | $`\tfrac12\sqrt{1 + 4z^2/(n w_0^2)}`$ | at none of 48 D |

G1 and G4 are not confirmed by this. G4 lies between 0.601 and 0.614, and the bound cannot tell the two apart.

## 6. Periods

Not done from a(D), because a(D) is not found.

At D 6 and 7 the periods need no a(D), and this is known (PERIOD_CLOSURE.md section 1). While the slope is below a
threshold, 0.721 at D 6 and 0.833 at D 7, the relation gives the step $`h_{k+1} - h_k = 4w_0/n`$. The last solved
slopes are below it (0.720 and 0.700), and the solved steps rise toward this step (`limit`):

| D | step over 4w₀/n, solutions 2–3, 3–4, 4–5, 5–6 | h of solutions 4, 5, 6 from solution 3: off by |
|---|---|---|
| 6 | 0.960, 0.974, 0.985, 0.992 | +0.6 %, +0.7 %, +0.8 % |
| 7 | 0.974, 0.982, 0.988, 0.992 | +0.4 %, +0.5 %, +0.6 % |

At D 4 and 5 the step depends on the slope. There G1's rate puts h of solution 5 off by +17 % and +4 %: 0.6 is not the
slope between the low solutions, whatever the limit is.

## 7. Open

- **a(D).** More solutions at D 5 to 7 would narrow the fits. At D 20, with slopes from solution 4 to 11, the limits
  still run from 0.50 to 0.62.
- **Accuracy of some states** (section 1).

## 8. Reproduce

From the repository's root. `RAW` and `RAW2` are clones of choptuik-large-d-raw and -raw2 that hold the commits
c88f06e8e and 0ac7889e, and `BIN` is `flow_period/target/release/flow_period`, built as in
[flow_period/README.md](../solver/newmath/flow_period/README.md).

```sh
python3 solver/newmath/center_size.py read --raw=RAW --raw2=RAW2 --bin=BIN
python3 solver/newmath/center_size.py agree --raw=RAW --raw2=RAW2 --bin=BIN
python3 solver/newmath/center_size.py count
python3 solver/newmath/center_size.py holdout
python3 solver/newmath/center_size.py score
python3 solver/newmath/center_size.py limit
python3 solver/newmath/center_size.py plot --check
```

All exit 0. Planted faults that exit 1: `agree --mutate=norm`, `half`, `periodic`, `twice` and `coarse`,
`holdout --mutate=planted`, and `limit --mutate=swap` and `shift`. The fits are solved in double-double
(`requirements-dd.txt`).
