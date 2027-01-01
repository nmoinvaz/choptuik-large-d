# NONSPHERICAL_THIRD: which nonspherical perturbations grow on the third solution near four dimensions? (#1335)

![Growth rates of the nonspherical modes found on solutions 2 and 3 against D](../solver/newmath/nonspherical_third.svg)

**Verdict** (*numerical evidence*). Solution 3 has growing nonspherical modes at D = 4.1, but not the number forecast.
The forecast rule was 2(k − 1) growing scalar-type modes per l for solution k, so 4 at l = 2, 4 at l = 3 and 3 or 4 at l
= 4. At D = 4.1 the scalar type has two modes that pass the constraint filter at l = 3 (+0.68591+0.3010i and
+0.53080+0.3713i) and two at l = 4 (+0.63393+0.0298i and +0.52136+0.5274i). At l = 2 none passes: two growing modes
(+0.75684+0.4813i and +0.50391+0.2514i) miss the bar of 10⁻³ on M_t by a factor of 5 to 6 at x_min = 0.0005 (the run at
x_min = 0.00025 did not end, section 3). That is two per l, as on solution 2 at D = 4.13125
([NONSPHERICAL_SECOND.md](NONSPHERICAL_SECOND.md)), not four. Solution 2 and solution 3 therefore do not differ in the
number of scalar-type modes that the filter finds at l = 3 and 4 near D = 4. The counts are found, not counted: no
winding count was made.

Doubling the search block from 14 to 28 vectors finds no further mode that passes, on solution 3 at D = 4.1 (l = 2
and 4) and on solution 2 at D = 4.13125 (l = 2 and 4) (section 5). That shows the search is not missing a mode
within reach of a block of 14 on these four runs. It does not show that no mode was missed: a mode that the
half-echo map does not amplify above the top 28 is not seen by either.

The vector type and the test field each have one growing mode at D = 4.1 at l = 2, 3 and 4 (rates +0.52 to +0.59), and
the test field has one at l = 16 (+0.18057). The test field at l = 32 does not grow at D = 4.1 (leading rate
−0.33994). At D = 4.55 the leading vector and test modes are at +0.455 and +0.434 (l = 2) and fall with l. The ends
of the test field at D = 4.22 agree with [WAVES_HIGHER.md](WAVES_HIGHER.md) (section 4).

The scalar-type modes stop as D rises. At D = 5 two remain at l = 2 (+0.56676 and +0.40308) and none at l = 3 and 4; at
D = 6 none passes at l = 2, 3 or 4. At D = 4.55 two pass at l = 3, one at l = 4, and the two at l = 2 miss the bar by
1.0×10⁻³ to 1.7×10⁻³.

The rows of solution 2 that did not converge at D ≥ 4.73 lead with modes of the outer edge of the grid, whose rate moves
with the order of the scheme and with the spacing; the closure there sets the rate (section 6). The interior modes at
those D are not seen through them.

All numbers are *numerical evidence* from float64 runs. Rates are eigenvalues λ of the half-echo map of the linearized
equations, with Im λ folded into [0, π/T]; "Re λ > 0" means growth.

## 1. The question

Solution 1 has no growing nonspherical mode at D = 4 and above ([SCALAR_WAVES.md](SCALAR_WAVES.md)). Solution 2 has
several near D = 4 ([NONSPHERICAL_SECOND.md](NONSPHERICAL_SECOND.md)). Whether solution 3 has more, and by what rule
the number depends on the solution, was not known. The forecast was 2(k − 1) per l, which the round modes follow as
2k − 1 for solution k.

## 2. Backgrounds and checks

States of solution 3 are sampled from the .rts files with `nonspherical_second.py sample` onto Nq = 2400 nodes, and
`sw bg` checks that each solves the four background equations to 10⁻⁵ (bar). The backgrounds at D = 4.1, 4.55, 5 and 6
were sampled before a kernel crash of the first machine and copied here; the copies match by sha256
(`in/bg_sha256.txt` in the raw folder), and `sw bg` was run on each once here.

| D | steps of τ (nt) | tt | rr | exit |
|---|---|---|---|---|
| 4.1 | 2048 | 4.1×10⁻⁸ | 1.8×10⁻⁸ | 0 |
| 4.22 | 1024 | 1.3×10⁻⁹ | 2.5×10⁻⁹ | 0 |
| 4.55 | 768 | 4.0×10⁻⁸ | 4.4×10⁻⁷ | 0 |
| 5 | 768 | 2.3×10⁻⁹ | 2.0×10⁻⁸ | 0 |
| 6 | 768 | 4.6×10⁻¹⁰ | 1.3×10⁻⁹ | 0 |

At D = 4.1 the tail of the harmonic coefficients is 9.6×10⁻⁶ at x_min = 0.0016 with nt = 2048 and 9.1×10⁻² with nt =
768, so the smaller step count is not used there. The D = 4.22 state is used for the test field only (W residual
7.9×10⁻⁹).

| check | result | exit |
|---|---|---|
| trust check: D = 5, l = 2, x_min 0.0016 rerun on this machine | identical to the first machine's run (difference 0.0) | 0 |
| solution 1, D = 3.5, l = 2: stored rate −0.008571+0.3580i | kept, miss 0 (`score`) | 0 |
| the same with the background scaled by 1.01 (`shiftbg`) | stored rate not kept (`score`) | 1 |
| the same with `--mutate=coupling` | stored rate not kept | 1 |
| the same with `--wrongl=1` | stored rate not kept | 1 |
| sampler on solution 3 at D = 4.55, nt 768 | `bg` tt 4.0×10⁻⁸ | 0 |
| the same with `--mutate=p` (p and m swapped) | `bg` tt 1.2×10⁻¹ | 1 |
| the same with `--mutate=norm` (scaled by 1.01) | `bg` tt 1.5×10⁻⁴ | 1 |
| `sw plant` on solution 3, D = 5, l = 2, x_min 0.0016 | PASS: +0.56676+0.0832i kept (M_t 3.3×10⁻⁵); the same with 10⁻² added to K dropped (M_t 3.4×10⁻³) | 0 |
| the same with `--eps=0` | FAIL: the same with 0 added is kept | 1 |

A first run of `sw plant` on the D = 4.55 state at its default x_min kept no mode (exit 1, with and without `--eps=0`)
and says nothing; the D = 5 run above replaces it. A first control of the sampler at nt = 256 and Nq = 400 failed `bg`
without a mutation (tt 3.7×10⁻³) and is void; the rows above are at nt = 768 and Nq = 2400. The solution 1 rows are from
runs on this machine (`r3/ctl`).

## 3. The filter and x_min

The filter is that of NONSPHERICAL_SECOND.md section 3: a scalar-type mode is kept when M_t and M_r are at most 10⁻³ and
E_tr and G_tt at most 10⁻². M_t falls with x_min for a physical mode, and stays between 0.6 and 0.9 for the modes that
break the constraints. At D = 4.1 the inner edge has to be much smaller than on solution 2:

| D | l | rate | M_t at x_min 0.0016 | M_t at x_min 0.0005 | reading |
|---|---|---|---|---|---|
| 4.1 | 2 | +0.75684+0.4813i | 0.84 | 5.1×10⁻³ | marginal |
| 4.1 | 2 | +0.50391+0.2514i | 0.86 | 6.2×10⁻³ | marginal |
| 4.1 | 3 | +0.68591+0.3010i | 0.53 | 2.5×10⁻⁴ | kept |
| 4.1 | 3 | +0.53080+0.3713i | 0.52 | 3.0×10⁻⁴ | kept |
| 4.1 | 4 | +0.63393+0.0298i | 0.14 | 7.3×10⁻⁴ | kept |
| 4.1 | 4 | +0.52136+0.5274i | 0.11 | 7.8×10⁻⁴ | kept |

(`nonspherical_third_ladder.csv`; the x_min 0.0016 rows are from the nt = 1536 runs of the first machine, whose rates
agree with these to 10⁻³.) The rates move by less than 10⁻³ between the two x_min. The modes dropped at every x_min
(l = 2 +1.70731 and +0.74350, l = 3 +1.68226 and +0.79616, l = 4 +1.65280 and +0.81225) have M_t of 0.65 to 0.89.

A run of the l = 2 scalar type at D = 4.1 with x_min = 0.00025 (block 14, 192 thousand steps) was stopped at 08:15 UTC
on 1 January, after 8 iterations (27886 s) and before it ended, to leave time for the write-up. Its top modes had
settled: +0.75684+0.481i and +0.74350+0.010i at residual 2×10⁻¹⁰ in iterations 7 and 8, the same rates as at x_min =
0.0005 to five digits. The constraint columns are computed only when the run ends, so M_t at 0.00025 was not measured
and the question whether the two marginal l = 2 modes fall under 10⁻³ is open. No table row comes from this run, and its
forecast is not scored.

At D = 4.55 (x_min 0.0016 and 0.0008) the l = 2 modes +0.66626+0.5222i and +0.42010+0.2089i have M_t 1.8×10⁻³ and
1.1×10⁻³ at 0.0016 and 1.7×10⁻³ and 1.0×10⁻³ at 0.0008, so M_t stops falling there, as the marginal modes of solution 2
at D = 3.93125 did; the cause is not found. They are counted as not kept. The l = 4 mode +0.32593+0.3834i is kept at
both (M_t 5.4×10⁻⁴), and the l = 3 modes +0.48567 and +0.31502 are kept at 0.0016 (first machine).

## 4. Vector type and test field

`vector_waves.py rates --type=vector|test`, as in NONSPHERICAL_SECOND.md section 5, with x_min = 0.0025 (the default
0.01 fails at D = 4.1, l = 2: +0.45933 with a change of 8.0×10⁻² under x_min; probes at x_min 0.005, 0.0025 and
0.00125 give +0.53976, +0.54909 and +0.54934). A row counts only if `converged` = 1. Rows at D = 4.1 and 4.55:

| type | D | l | rate | largest change under the three checks |
|---|---|---|---|---|
| vector | 4.1 | 2 | +0.54909+0.2127i | 2.6×10⁻³ |
| vector | 4.1 | 3 | +0.55102+0.3596i | 7.4×10⁻³ |
| vector | 4.1 | 4 | +0.52800+0.5451i | 1.2×10⁻³ (`--nmap=400`) |
| test | 4.1 | 2 | +0.58755+0.5138i | 3.3×10⁻³ |
| test | 4.1 | 3 | +0.57432+0.2152i | 6.9×10⁻³ |
| test | 4.1 | 4 | +0.54457+0.1530i | 1.1×10⁻³ (`--nmap=400`) |
| test | 4.1 | 16 | +0.18057+0.1461i | 1.5×10⁻³ |
| test | 4.1 | 32 | −0.33994+0.3948i (not growing) | 8.4×10⁻³ |
| vector | 4.55 | 2 | +0.45543+0.0232i | 1.7×10⁻⁴ |
| vector | 4.55 | 3 | +0.32336+0.5464i | 2.8×10⁻³ |
| test | 4.55 | 2 | +0.43397+0.4621i | 5.5×10⁻⁴ |
| test | 4.55 | 3 | +0.31402+0.1773i | 1.3×10⁻³ |
| test | 4.55 | 4 | +0.19243+0.1304i | 7.9×10⁻³ (`--diss=100`) |

At l = 4 the default number of steps per half echo leaves the time-step check at 1.2×10⁻² (not converged); `--nmap=400`
converges it. At D = 4.55 the vector type at l = 4 has its leading row unconverged (+0.20346, change 1.5×10⁻², also with
`--diss=100`); two sub-leading rows at +0.022 and +0.016 and rows at l = 3 (+0.105, +0.075) and at l = 2 of the test
field (+0.092) converge under the bar of 10⁻², which is as large as those rates, so they are weak and not counted in the
verdict. They are in `nonspherical_third_rows.csv`, and the picture draws every converged row, including them.

**End of the test waves at D = 4.22**, against [WAVES_HIGHER.md](WAVES_HIGHER.md) for solution 3 (x_min 0.0025,
`--diss=100`, background nt = 1024):

| l | steps per half echo (`--nmap`) | rate | converged | stored |
|---|---|---|---|---|
| 4 | 400 | +0.45134+0.3659i | 1 | +0.4505+0.3672i (off by 8×10⁻⁴ and 1.3×10⁻³) |
| 8 | 800 | +0.23635+0.5142i | 1 | +0.2364 (off by 5×10⁻⁵) |
| 16 | 1600 | −0.21553+0.3332i | 1 | ends at D = 4.157, so not growing at 4.22 |

With the default steps the l = 4 and l = 8 rows do not converge (dt check −1.3×10⁻² and −1.1×10⁻²) and are 0.014 and
0.011 from the stored values; the half-step rate of l = 8 (+0.2363) equals the stored value to 10⁻⁴. The step count is
what sets the rate at large l, as in NONSPHERICAL_SECOND.md. The l = 16 end itself (D = 4.157) and the l = 32 end (D =
4.045) are not reached: there is no state of solution 3 at those D here. What is checked is one side of each end: l = 16
does not grow at D = 4.22 and l = 32 does not grow at D = 4.1, and l = 16 does grow at D = 4.1 (+0.18057). A line
through l = 16 at D = 4.1 and 4.22 crosses zero at D = 4.155, against 4.157 stored; that is a line through two points
and a plausibility check only. The end of l = 8 beyond D = 4.34 is not run.

## 5. The count with 28 vectors

The subspace iteration keeps 14 vectors (`--B`). With 28 it keeps twice as many. Rates are from the same map and the
same filter.

| state | l | x_min | B | modes that pass | next candidate |
|---|---|---|---|---|---|
| solution 2, D 4.13125 | 2 | 0.0016 | 28 | +0.55222+0.2914i (M_t 1.2×10⁻⁴), +0.19720+0.8278i (6.3×10⁻⁵) | +0.18887, M_t 0.80 |
| solution 2, D 4.13125 | 4 | 0.0016 | 28 | +0.22934+0.8388i (1.4×10⁻⁴), +0.05522+0.1432i (6.9×10⁻⁵) | +0.06443, M_t 0.88 |
| solution 3, D 4.1 | 2 | 0.0005 | 28 | none; +0.75684 (5.1×10⁻³) and +0.50391 (6.2×10⁻³) as at B 14 | rows below 0 |
| solution 3, D 4.1 | 4 | 0.0005 | 28 | +0.63393+0.0298i (7.3×10⁻⁴), +0.52136+0.5274i (7.8×10⁻⁴) | M_t 0.77 or more |

The stored modes come back with the same M_t to the digits given, and no other mode passes. The B = 14 runs had the
rows below the top five unconverged (residual 3×10⁻³ to 2×10⁻²); with 28 they are converged to 4×10⁻⁶ to 5×10⁻⁴ and all
break the constraints (M_t 0.8 to 0.99). This shows that the list of modes that pass does not grow when the block
doubles, for these four runs. It does not show that the list is complete (see the verdict), and it does not cover l = 3.

## 6. Rows of solution 2 that did not converge (D ≥ 4.73)

Numerical evidence, from the test field at l = 2 on the solution 2 state at D = 5.93125 (`r5/`), one change at a time,
against the baseline (order 6, spacing 0.02, `--diss=50`: +0.10563+1.0189i, not converged):

| change | leading rate | converged |
|---|---|---|
| `--diss=20` / `--diss=100` | +0.2348 / +0.2357 | 0 |
| spacing 0.015, 0.01, 0.0075, 0.005 | +0.1476, +0.2032, +0.2335, +0.2616 | 0 |
| order 4 (spacing 0.02, 0.01, 0.005) | −0.0987, −0.0579, −0.0492 | 0 |
| order 8 (spacing 0.02, 0.01, 0.005) | +0.3269, +0.3608, +0.3721 | 0 |
| sponge `--xs=0.3` (`--sig0` 10, 50, 200) | +0.994, +1.235, +1.337 | 1 |

The order of the scheme changes the leading rate by 0.42 at D = 5.73, and the spread grows with D from 3×10⁻³ at D =
4.53 to 0.42 at 5.73 (`r5/order_by_D.txt` in the raw folder). At D = 4.13125, where the rate converges, the orders 4, 6
and 8 agree to 1.2×10⁻⁴ (+0.27081, +0.27089, +0.27077). At D = 5.93 the first four ranks of the test field peak at x = 1
in |W| x^(n/2) and all move with the order; the leading eigenvector is smooth (second difference 10⁻³ of its maximum)
and has 0.47 of its weight beyond x = 0.83 to 0.91. The sponge converges the row but adds growth where the rate is
right: at D = 4.13125 it moves the converged +0.27089 to +0.632 (`--xs=0.3`), and with sig0 = 0, 0.5, 2, 5 the rate is
+0.27089, +0.27331, +0.28324, +0.35068. It is therefore not a neutral check.

Reading (numerical evidence): the non-converging leading rows at D ≥ 4.9 are modes of the outer edge, x = 1, where the
second characteristic has speed 0 and the grid has no boundary condition, and their rate is set by the one-sided
stencils there. One tried closure (narrow centered stencils at the last nodes and one-sided 3- and 4-point derivatives
at x = 1, `r5/edge_patch.py`) is unstable (leading rate +81 to +82 at orders 4, 6 and 8), and no other closure was
tried. Not shown: which closure is right, and what the interior modes at D ≥ 4.9 are, since the edge rows lead them. The
reading of NONSPHERICAL_SECOND.md section 5 ("boundary artifacts") is consistent with this and was not tested there.
This was limited to 2 hours and used about 37 minutes.

## 7. Forecast and score

Written before the runs (`forecast.md` in the raw folder; the text of the first machine is kept at its top).

| item | forecast | found | score |
|---|---|---|---|
| scalar, D 4.1, l = 2, 3, 4: modes that pass | 4, 4, 3 or 4 (2(k − 1) per l) | 0 (2 marginal), 2, 2 | missed |
| l = 4: one or two under 10⁻³ | yes | two | hit |
| l = 2: none under 10⁻³, one or more under 10⁻² | yes | none under, two under 10⁻² | hit |
| l = 3: same as l = 2 | yes | two pass | missed |
| D 6, l = 4: none | yes | none | hit |
| D 4.55, l = 2 at x_min 0.0008: the modes +0.666 and +0.420 drop under 10⁻³ | 65% | 1.7×10⁻³ and 1.0×10⁻³ | missed |
| B = 28 on solution 2, D 4.13125: stored modes, no new one | 75% | as forecast | hit |
| B = 28 on solution 3, l = 4: same two, no third | 70% | as forecast | hit |
| B = 28 on solution 3, l = 2: the same two; a further mode 20% | | the same two, no further | hit |
| test field at D 4.22, l = 8 within 0.003 of +0.2364 and converged | 70% | +0.23635, converged | hit |
| test field at D 4.22, l = 16 not growing | 75% | −0.21553 | hit |
| test field at D 4.1, l = 32 not growing | 65% | −0.33994 | hit |
| stage 5: `--diss=100` converges the row | 55% | no | missed |
| stage 5: the sponge converges it at a small rate | 25% | converged, at a large rate | missed |
| stage 5: the edge closure removes the rate | | unstable | missed |

The first forecast of the end check at D 4.22 (within 0.02 of +0.4505 for l = 4 at the default steps) missed and held
once the steps were raised. The vector and test rows of section 4 at D = 4.1 and 4.55 were run as probes before a
forecast for them was written. A forecast written after their results was not kept, so they stand as results with no
score.

## 8. What is not done, and what to read with care

- Winding counts: none. "Found" means the subspace iteration returned the mode with a residual below 10⁻⁴ and it passed
  the filter and the checks.
- D = 4.1 is the only state of solution 3 below D = 4.22, and l = 2 has no mode that passes there.
- l ≥ 5 of the scalar type, l = 3 of the B = 28 count, and the vector type at l = 4 above D = 4.55 are not run.
- The ends of the test field at D = 4.157 (l = 16) and D = 4.045 (l = 32), and the end of l = 8 beyond D = 4.34, are not
  reached: no states there.
- M_t at x_min = 0.00025 for the two marginal l = 2 modes at D = 4.1: the run was stopped before it ended (section 3).
- The x_min floor of M_t at D = 4.55 (l = 2) is not explained.
- The error bars are checks, not enclosures: each "±" is the change of a rate under a refinement; the bar 10⁻² of the
  vector and test checks is as large as the weakest rates quoted.
- Discrepancies: none in the stored rates of solutions 1 and 2. The forecast of 2(k − 1) per l is not what the filter
  finds.
