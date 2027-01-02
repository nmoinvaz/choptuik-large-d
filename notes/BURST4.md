# burst4 forecast, written 2027-01-02 11:57 UTC before any solve

Question: does solution 4 get a second burst at its center below D 3.15, as solutions 2 and 3 do?

Carried on from: the stored states of solution 4 at D 3.15 (M 224), 3.175, 3.225, 3.35 (M 160), 3.2, 3.25, 3.3, 3.4
(M 192), read with second_burst.py's center_rt, measure_one, between_spikes and pause. No state below 3.15 exists.
Every quantity below is a polynomial extrapolation in D (or ln(D-3), sqrt(D-3)) of these eight values, and the
extrapolation of the pause slope was first hindcast on solutions 2 and 3 with their lowest states held back.

## Hindcast of the onset on solutions 2 and 3

The onset is where the pause slope (max of d ln rate / dx between the two spikes) crosses zero.
Fits use the k lowest states at least 0.033 above the known onset, degree 2 or 3 in ln(D-3).

| solution | read onset | fit from states at D >= | ln(D-3), deg 2, k 4 | deg 3, k 4 | deg 3, k 5 | linear in D (k 4 to 5) |
|---|---|---|---|---|---|---|
| 2 | 3.0238 | 3.0575 | 3.0241 | 3.0236 | 3.0236 | 3.00 (or no zero) |
| 3 | 3.0675 | 3.1 | 3.0676 | 3.0674 | 3.0675 | 3.02 to 3.04 |

A fit in ln(D-3) reproduces both onsets to 0.0003 or better. A line in D is 0.02 to 0.05 low, so the notes' linear
reading (3.117) is expected to fall short.

## Forecast for solution 4

| quantity | forecast | band | from |
|---|---|---|---|
| onset D (pause slope crosses 0) | 3.1257 | 3.120 to 3.130 | ln(D-3) fits, deg 2 to 3, k 4 to 5 (3.1245 to 3.1258); band is 10 times the hindcast error |
| pause slope at D 3.14 | -0.147 | -0.155 to -0.147 | same fits; no burst at 3.14 |
| pause slope at D 3.12 | +0.064 | +0.025 to +0.069 | burst exists at 3.12 |
| pause slope at D 3.10 | +0.34 | +0.23 to +0.36 | |
| burst place, part2 = share of the half period after the reversal | 0.040 at onset, 0.038 at D 3.10 | 0.036 to 0.042 | share of the pause point (0.0432 at 3.15), since the burst sits at the pause (solution 3: delay within 1.5 % of the pause mu t) |
| burst delay mu t after the reversal | 0.246 | 0.245 to 0.249 | pause mu t: 0.2455 at 3.15, flat, rising below 3.1 |
| height H2/b at D 3.10 (b = median rate over the half period, 1.82) | 3.8 | 3.5 to 4.3 | rate at the pause point is 3.765 at 3.10 (extrapolated) and 3.48 at onset; solution 3 has 3.49 at onset and grows like (D-3)^-0.36, which gives 3.79 |
| H2 at D 3.10 | 6.9 | 6.4 to 7.8 | 3.8 times 1.82 |
| period Delta at D 3.14 | 20.34 | 20.33 to 20.35 | fits of Delta(D) from 3.15 to 3.4, all variables agree |
| period Delta at D 3.10 | 20.60 | 20.57 to 20.62 | same; the hindcast of Delta at 3.15 from states above is within 2e-5 (best) to 5e-3 (worst) |
| period Delta at D 3.08 | 20.72 | 20.63 to 20.76 | wider: the fits differ |
| half period mu t at D 3.10 | 1.695 | 1.693 to 1.697 | |

The burst is made by the clock (F1532): wave 18.8 and clock 0.31 at the pause at D 3.15; the clock term should carry
the rise.

## Forecast for the solves

| step | forecast |
|---|---|
| pilot D 3.14, M 224, from the stored M 224 state at 3.15 | SOLVED in 60 to 110 min on 8 threads at nice 10 beside held5 (3 Jacobians, the last with exact factors: the 3.15 solve took 3800 s on 6 threads of win2 with 4) |
| memory of the pilot | 9 to 14 GB (no stored peak for M 224; the doc scales by the square of the points: about 13 to 14 GB at 320 on the solution it covers). The pilot stops above 12 GB |
| residual | falls as at 3.15: strong rows 2e-6 to 1e-12 to 1e-19, the constraint 1e-8 to 3e-8, Delta taken within 1e-3 of the prediction |
| 3.12, 3.10, 3.08 | 3.12 and 3.10 solve on M 224 and the period holds on the other nodes to 1e-12; 3.08 needs M 256 or stalls, half a chance |
