# WAVES_HIGHER: where do test fields of large angular number stop growing on solutions 2 to 6? (#1335)

**Verdict** (*numerical evidence*). A test field of angular number l grows on a solution up to some D. On solution 2
that D comes down toward the solution's own light ring end, 3.7412: 4.607, 4.190, 3.997, 3.895, 3.836 and 3.801 for
l = 2, 4, 8, 16, 32 and 64. By the rule fixed before the first runs, read through l = 16, 32 and 64, the limit in l is
3.751, 0.010 above the ring end against a bar of 0.02. Other fits through the same three l give 3.61 to 3.77, so
l ≤ 64 does not pin the limit. A formula that uses the light rings alone, written down first, gives the ends at l = 8 to
64 to 0.007.

On solution 3 two programs give the same ends: 4.157 at l = 16 and 4.045 at l = 32, 0.286 and 0.175 above its ring end
3.870. The distance falls by about the same factor as on solution 2. Two points are too few for a limit. With l = 64,
added later on one grid (section 10), the rule puts solution 3's limit at 3.881, 0.011 above its ring end.

Solution 4 took no part in any of this. The forecast from its light rings alone, written first, was 4.353 and 4.185 for
l = 16 and 32. Growth ends at 4.347 to 4.364 and at 4.183 to 4.190, over the grids and dampings run. The forecast that
moves solution 3's distances over said 4.213 and 4.102 and missed. These ends rest on `ring_waves.py` with ten times the
damping used above; the second program does not confirm them (section 10).

Nothing here puts growth far above a ring end. The reading "light that stays feeds the field" passes on solutions 2 and
4, and on solution 3 with its l = 64 end from one grid.

On solutions 5 and 6 the question is not settled. Their light rings put the ends of l = 8, 16 and 32 between D 4.29 and
5.22, all above four dimensions. The waves do not confirm these, and at D 4.2 they differ from the rings (section 11).

![Where growth ends against the angular number](../solver/newmath/waves_higher.svg)

All numbers here are *numerical evidence* from float64 runs.

## 1. The question

On solution 1 the D where a test field of angular number l stops growing comes down, as l rises, to the D where the
solution's light rings end ([RING_WAVES.md](RING_WAVES.md), [RING_WAVES_SECOND.md](RING_WAVES_SECOND.md)). That is one
solution. Solutions 2 and 3 have light rings that end elsewhere ([RING_MAP.md](RING_MAP.md),
[RING_END.md](RING_END.md)): 3.7412 and 3.87042, against 3.4627. If light that stays is what feeds the field, the ends
of growth on each solution should come down to its own ring end.

Solution 1's scalar-type onsets, which are gravity's own distortions and not the test fields here, have since been
confirmed by a second program (finding F1328).

## 2. From an .rts state to a background for test fields

Solutions 2 and 3 are stored in the Reiterer–Trubowitz gauge. The light paths of
[LIGHT_RAYS_HIGHER.md](LIGHT_RAYS_HIGHER.md) need only the light cones, so they drop a factor of the metric. A test
field feels it: that factor carries the radius of the spheres. [`waves_higher.py`](../solver/newmath/waves_higher.py)
`sample` therefore takes a state to the polar gauge that [`ring_waves.py`](../solver/newmath/ring_waves.py) reads
(radius as coordinate, x = r/(−t)). The formulas are in the script's docstring.

Each sample is checked three times: the metric function c at the center from the slicing equation against the same from
the time map; the sample's series between its points against the slices; and the fall of its Fourier series in time.

**The road on a known case.** Solution 1 has both kinds of state at D 3.5. Through the new road, l = 4 and 8 come back
at the stored rates ([`waves_higher_road.csv`](../solver/newmath/waves_higher_road.csv)):

| l | rate from the .rts state | stored rate (polar state) |
|---:|---|---|
| 4 | +0.138996 + 0.589940i | +0.138997 + 0.589942i |
| 8 | +0.127406 + 0.280799i | +0.127407 + 0.280798i |

Controls, each of which fails the check (exit 1):

- a background shifted by 1% (l = 4: +0.139222 + 0.847117i, which only the imaginary part shows; l = 8:
  +0.129914 + 0.209877i);
- the angular term dropped (+0.001006 at l = 4);
- the rays' frame, without the radius factor (+0.994 and +0.863).

On solution 2 itself, dropping the angular term (`--mutate=noang`) gives +0.233 at D 3.53 and l = 4, where the run gives
+0.682.

**The solution's own field** must come back as its own l = 0 mode: it changes sign in half an echo, and a constant
stays. `waves_higher.py own` builds the half-echo map of `ring_waves.py` as a full matrix and reads all its eigenvalues
([`waves_higher_own.csv`](../solver/newmath/waves_higher_own.csv); bars 3×10⁻³ for the field, 10⁻⁴ for the constant).

| sample | damping 5 (the default) | damping 0 |
|---|---|---|
| solution 2, D 3.53 | field 2.5×10⁻⁴, constant 2×10⁻⁹ | field 1.2×10⁻⁴, constant 1×10⁻⁹ |
| solution 3, D 4 | field **7.6×10⁻²**, constant 9×10⁻⁵ | field 2.4×10⁻⁴, constant 5×10⁻⁵ |
| solution 3, D 4.34 | field **5.4×10⁻²**, constant 4×10⁻⁵ | field 6.0×10⁻⁴, constant **3.4×10⁻⁴** |

Bold entries miss their bar. With a² set to 1 in the equation (`--mutate=a1`) the check fails (3.4×10⁻² and 1.2×10⁻²).

So the samples of solution 3 carry their field, but `ring_waves.py`'s damping term (a fourth difference squared, added
to keep grid noise down) moves this one mode by 0.076 there. Halving the grid step only brings it to 0.059.
`ring_waves.py own` also fails on solution 3 at D 4 (0.10), for this reason.

**The damping hardly moves the rates on the main grid.** Runs again without it, on the main grid only
([`waves_higher_rates_diss0.csv`](../solver/newmath/waves_higher_rates_diss0.csv)):

| solution | l | D | damping 5 | damping 0 |
|---:|---:|---:|---:|---:|
| 2 | 16 | 3.93 | −0.1826 | −0.1819 |
| 2 | 32 | 3.83 | +0.0484 | +0.0489 |
| 3 | 4 | 4.22 | +0.4505 | +0.4505 |
| 3 | 8 | 4.22 | +0.2364 | +0.2359 |
| 3 | 16 | 4.1 | +0.1793 | +0.1795 |
| 3 | 16 | 4.16 | −0.0120 | −0.0123 |

The largest change is 0.0006. The rows of solution 2 are read from the logs of runs stopped once the leading rate had
stood still; they are not in the table file. On finer grids solution 3 behaves differently (section 7).

## 3. What solutions 2 and 3 need that solution 1 did not

- **An inner edge of 0.001 in x, not 0.01.** A light ring of solution 2 at D 3.53 sits between x = 0.005 and 0.033 as
  the echo goes round; solution 1's at D 3.5 between 0.024 and 0.056. With the edge at 0.01 the l = 32 rate at D 3.53 is
  0.136; with 0.005 it is 0.634.
- **Time steps four times finer.** At D 3.53, l = 8 gives 0.582 at `ring_waves.py`'s default step and 0.64675 and
  0.64688 at `--cfl=0.2` and `0.1`.
- **Solution 3 on grids finer than the main one needs damping 100, not 5** (section 7).

So every run here uses `--xmin=0.001 --cfl=0.2`, with the three checks of `ring_waves.py` (grid × 0.75, half the step,
half the edge; bar 0.01) on top where the tables say so.

## 4. Solution 2

**States.** Δ of the stored states at D 3.53, 3.73, 3.93, 4.13, 4.33, 4.53, 4.63, 4.73 and 5.03 is the best row's of
`solutions_all_D.csv` to 2.3×10⁻¹⁶ ([`waves_higher_echo_s2.csv`](../solver/newmath/waves_higher_echo_s2.csv);
`echo --mutate=delta` exits 1). The crossings need states between the stored ones. They were solved here with `rtshoot`
([`solver/rt/shoot`](../solver/rt/shoot), build profile `quick`) from nearby states, at D 3.43125, 3.78125,
3.80625, 3.85625, 3.88125, 3.98125, 4.03125 and 4.23125, with constraints of 7.6×10⁻⁷ or less. No background is
interpolated.

**Where growth ends.** The D where the leading rate changes sign, linear between the two nearest runs
([`waves_higher_ends.csv`](../solver/newmath/waves_higher_ends.csv)). The ± is the distance to the zero of a parabola
through a third run. It is not an error bar on the rate.

At l = 64 (grid step 0.0059 in ln x, 12800 time steps per half echo) the runs are at D 3.78125, 3.80625 and 3.83125. At
the first two the grid 0.75 as fine moves the real part by 0.002 or less and the imaginary part by 0.026, and halving
the inner edge moves neither by 0.0001. D 3.83125, which only checks the straight line, is on the main grid alone.

**Damping 100 on solution 2** ([`waves_higher_rates_grids.csv`](../solver/newmath/waves_higher_rates_grids.csv)). At
D 3.80625 and l = 64, on the main grid, it gives −0.0787 + 0.3093i, against −0.0703 + 0.3099i with damping 5 and −0.0688
on the finer grid. At D 3.83125 and l = 32, on a grid half as fine as the main one, it gives +0.0522 + 0.4125i, against
+0.0484 + 0.4289i with damping 5 and +0.0516 on the 0.75 grid. The first does not settle which is right: damping 100 has
a grid error of its own, 2×10⁻³ on solution 3 at a grid 0.75 as fine as the main one and not measured on the main grid
(section 7). With both damping 100 rates in place (`ends --swap`,
[`waves_higher_ends_diss100.csv`](../solver/newmath/waves_higher_ends_diss100.csv),
[`waves_higher_limit_diss100.csv`](../solver/newmath/waves_higher_limit_diss100.csv)) the ends at l = 32 and 64 are
3.8367 and 3.8009 and the limit by the rule is 3.745, 0.004 above the ring end.

At l = 32 the run at D 3.88 changes by 0.015 on the finer grid, over the bar of 0.01. A run at D 3.856, stopped at the
time limit, gave −0.177 on the main grid and −0.174 on the finer one, so the crossing lies below it.

| l | growth ends at D | above the ring end 3.7412 | ring formula alone |
|---:|---|---:|---:|
| 2 | 4.607 ± 0.001, one side not converged | +0.865 | 4.572 |
| 4 | 4.190 ± 0.001 | +0.449 | 4.206 |
| 8 | 3.9972 ± 0.0001 | +0.256 | 4.004 |
| 16 | 3.8951 ± 0.0003 | +0.154 | 3.894 |
| 32 | 3.8364 ± 0.0005, one side not converged | +0.095 | 3.830 |
| 64 | 3.8013 ± 0.0000 | +0.060 | 3.795 |

The distance to the ring end falls by a factor near 0.6 at each doubling of l (0.63 from 32 to 64). The last column is
the D at which the rate of RING_MAP.md section 4 crosses zero. It uses the stored light rings and no test field, and was
written down before the runs (section 6). Its values at l = 128, 256 and 1024 are 3.776, 3.763 and 3.750, and it
reaches the ring end by construction as l grows. On solution 1 the same formula misses the ends by 0.049, 0.018, 0.0066,
0.0025, 0.0009, 0.00035 and 0.00014 at l = 2 to 128
([`ring_map_growth.csv`](../solver/newmath/ring_map_growth.csv), [RING_MAP.md](RING_MAP.md)). On solution 2 the miss
does not fall in the same way: −0.007, +0.001, +0.006 and +0.006 at l = 8, 16, 32 and 64. The ring table's own
interpolation moves the first three by 0.003 or less. The change of sign is not explained.

**The limit in l.** The rule, fixed before the first runs: D_end = D∞ + A L^−p with L = l + (D − 3)/2, through l = 8, 16
and 32; "tends to the ring end" if D∞ is within 0.02 of it, "does not" if more than 0.05. With l = 64 in hand it is
read through l = 16, 32 and 64, and is otherwise unchanged. The other rows are the spread over fit choices. Solution
1's rows are the same fits on ends whose behavior is known to higher l
([`waves_higher_limit.csv`](../solver/newmath/waves_higher_limit.csv)).

| fit | l | solution 2: D∞ − 3.7412 | solution 1: D∞ − 3.4627 |
|---|---|---:|---:|
| power, p fitted (the rule) | 16, 32, 64 | +0.010 (p 0.77) | −0.003 (p 0.49) |
| power, p = 1 | 16, 32, 64 | +0.030 | +0.013 |
| power, p = 0.5 | 16, 32, 64 | −0.037 | −0.003 |
| 1/ln L | 16, 32, 64 | −0.133 | −0.025 |
| power, p fitted | 8, 16, 32 | +0.019 (p 0.84) | −0.012 (p 0.40) |
| power, p fitted | 4, 8, 16 | +0.049 (p 1.02) | −0.086 (p 0.18) |
| power, p fitted | 32, 64, 128 | | −0.002 (p 0.52) |
| power, p = 1 | 8, 16, 32 | +0.041 | +0.020 |
| power, p = 0.5 | 8, 16, 32 | −0.076 | −0.001 |
| 1/ln L | 8, 16, 32 | −0.159 | −0.016 |

By the rule, the ends tend to the ring end: D∞ = 3.751, 0.010 above it, against a bar of 0.02. The fit choice through
the same three l still moves D∞ from 3.61 to 3.77, or from 3.70 to 3.77 with the power laws alone. On solution 1,
through l = 16, 32 and 64, the fitted power is 0.49 and lands within 0.004 of the known end.

## 5. Solution 3

**States.** The stored states between D 4.1 and 4.45 are accurate to about 10⁻⁶, and fail the sample's check of c at
the center (1.1 to 2.1×10⁻⁴, bar 10⁻⁴). Those at D 4.1, 4.16, 4.22 and 4.34 were polished with `rtshoot newton` to
constraints of 1.4×10⁻⁹ or less and then pass. The state at D 4.05 was solved here, to 2.0×10⁻⁹. Δ agrees with
`solutions_all_D.csv` ([`waves_higher_echo_s3.csv`](../solver/newmath/waves_higher_echo_s3.csv)). The samples need a
finer grid than solution 2's (`--Nq=2400 --Nt=1024`).

**Runs on the main grid**, damping 5 ([`waves_higher_rates.csv`](../solver/newmath/waves_higher_rates.csv)):

| l | D | leading rate | converged |
|---:|---:|---|---|
| 4 | 4.22 | +0.4505 + 0.3672i | yes |
| 8 | 4.22 | +0.2364 + 0.5159i | yes |
| 8 | 4.34 | +0.034 + 0.546i | no (+0.053 on the finer grid) |
| 8 | 4.50 | +0.010 + 0.642i | no |
| 16 | 4.00 | +0.4645 + 0.1305i | yes |
| 16 | 4.10 | +0.1793 + 0.0473i | yes |
| 16 | 4.16 | −0.0120 + 0.2380i | yes |
| 16 | 4.22 | −0.1903 + 0.3122i | yes |
| 32 | 4.00 | +0.2402 + 0.1540i | grid 0.75 only: +0.2449 |
| 32 | 4.05 | −0.0293 + 0.1237i | grid 0.75 only: −0.0259 |
| 32 | 4.10 | −0.2903 + 0.1943i | main grid alone |

**Where growth ends.** At l = 16 and 32 the ends are read from both programs next to the crossing, each on two grids
([`waves_higher_onsets.csv`](../solver/newmath/waves_higher_onsets.csv); `ring_waves.py` with damping 100, section 7).
The ± is as in section 4, and is given where a third run exists.

| l | program | grid | growth ends at D |
|---:|---|---|---|
| 16 | `ring_waves.py`, damping 100 | grid step 0.0075 | 4.1566 ± 0.0001 |
| 16 | `ring_waves.py`, damping 100 | grid step 0.005 | 4.1568 |
| 16 | `wave_second.py` | degree 160 | 4.1567 |
| 16 | `wave_second.py` | degree 192 | 4.1566 |
| 32 | `ring_waves.py`, damping 100 | grid step 0.006 | 4.0453 ± 0.0002 |
| 32 | `ring_waves.py`, damping 100 | grid step 0.0089 | 4.0450 ± 0.0002 |
| 32 | `wave_second.py` | degree 320 | 4.0453, see below |
| 32 | `wave_second.py` | degree 384 | 4.0452, see below |

The two l = 32 rows of the second program rest on its real part alone, which alone sets the end: at D 4.05 its
imaginary part did not pass the agreement rule (section 7).

**l = 16 stops growing at D 4.157**, 0.286 above the ring end 3.87042. The forecasts said 3.912 (A) and 4.235 (B, read
beyond the ring table's last D, not scored). On solution 2 the same l ends 0.154 above its ring end, and on solution 1
0.042.

**l = 32 stops growing at D 4.045**, 0.175 above the ring end. The distance to the ring end falls by a factor of 0.61
from l = 16 to 32; on solution 2 it is 0.62. The main-grid runs with damping 5 give the same two ends to 0.001.

**l = 8** still grows at D 4.22, and with this damping its end lies beyond 4.34, where the runs do not converge; section
10 has it. **l = 2 and 4** still grow at D 4.22. At higher D the grid fills with rough modes near the dominant one
([RING_WAVES.md](RING_WAVES.md) section 4), and their ends are not determined. At D 4.5 and l = 8 the second program
finds no smooth mode at degrees 96 and 128.

## 6. The forecast and its score

Written and pushed before any test field was run on solutions 2 or 3
([`waves_higher_forecast.csv`](../solver/newmath/waves_higher_forecast.csv)): (A) each solution's ring end plus solution
1's distance from its own at the same l; (B) the ring formula of RING_MAP.md section 4 alone, on the stored light rings.

**Score** ([`waves_higher_score.csv`](../solver/newmath/waves_higher_score.csv)). A passes within 0.02 in D, B within
0.05.

- **A missed at every l.** On solution 2 the ends are 0.78, 0.37, 0.20, 0.11 and 0.066 above it at l = 2 to 32.
  Solution 1's distances do not carry over.
- **B passed at l = 8, 16 and 32** of solution 2 (misses −0.007, +0.001, +0.006). Its extrapolated values at l = 2 and
  4, not scored, are off by +0.034 and −0.016.
- **B's largest rates missed** (bar 0.02). At D 3.53 the fields of l = 2, 4 and 8 grow at 0.65 to 0.68, against 0.57 for
  the light ring. At D 3.43 the forecast read the light rings of the false state (section 8), and missed by 0.17 to
  0.18. The file keeps these rows as they were written. With the corrected rings `forecast` gives 0.474 and 0.443 there,
  which still miss, by 0.14 to 0.15.
- **Solution 3.** A said l = 16 and 32 end at 3.912 and 3.899 and missed (4.156, 4.045). B read 4.235 and 4.078, beyond
  its table's last D, so they are not scored; they are off by −0.079 and −0.034.
- **l = 64 on solution 2** had its own forecast, written before its runs
  ([`waves_higher_forecast64.csv`](../solver/newmath/waves_higher_forecast64.csv)): the light rings alone give 3.795,
  the fits through l ≤ 32 give 3.784 to 3.816, and the fit of the rule 3.803. The end is 3.8013.

## 7. A second program

[`wave_second.py`](../solver/newmath/wave_second.py) takes the same sample and looks for smooth modes by expanding in
polynomials in x (κ = 6 here), with a mode kept only when two degrees find it. `ring_waves.py` evolves the field in time
on a grid. They share the sample and the field equation, not the discretization
([`waves_higher_second.csv`](../solver/newmath/waves_higher_second.csv); bar 5×10⁻³).

| solution | D | l | second program | `ring_waves.py` | difference |
|---:|---:|---:|---|---|---:|
| 2 | 3.53 | 2 | +0.648945 + 0.693647i | +0.648928 + 0.693611i | 4×10⁻⁵ |
| 2 | 3.73 | 4 | +0.599640 + 0.199675i | +0.599639 + 0.199674i | 1×10⁻⁶ |
| 2 | 3.93 | 8 | +0.174643 + 0.007133i | +0.174769 + 0.007394i | 3×10⁻⁴ |
| 2 | 3.98 | 8 | +0.042334 + 0.637067i | +0.042526 + 0.637109i | 2×10⁻⁴ |
| 2 | 4.03 | 8 | −0.090040 + 0.393369i | −0.091142 + 0.395644i | 2.5×10⁻³ |

The last two rows were run in the review, on another machine. They lie on the two sides of the end at l = 8. A line
through them ends the growth at D = 3.9972, as in section 4. At l = 16 and D 3.88 the second program finds no smooth
mode at degrees 96 and 128, so the ends at l = 16 and 32 rest on `ring_waves.py` alone. Solution 3 at l = 16 needs
degree 160 or more (below). Higher degrees were not tried on solution 2, and its end at l = 64 has no second program
either.

With its x derivative scaled by 1.02 (`--mutate=speed`) the point at D 3.73 gives +0.713532 and fails (difference
0.16).

**Solution 3 needs a higher degree and more time steps.** The higher degree was first tried where the programs already
agreed: on solution 2 at D 3.93 and l = 8, degree 192 with 3200 steps gives +0.1748 + 0.0073i, within 1.1×10⁻⁴ of
`ring_waves.py`. At D 4.1 and l = 16 runs at degrees 96 and 128 had given
−1.993 + 0.572i as the leading smooth mode, where `ring_waves.py` grows at +0.179 + 0.047i. The second program was
short of both ([`waves_higher_spectrum.csv`](../solver/newmath/waves_higher_spectrum.csv), leading rate of each run):

| degree | time steps per half echo | rate |
|---:|---:|---|
| 96 | 1600 | −0.0563 + 0.1665i, rough |
| 128 | 1600 | +0.1668 + 0.0541i |
| 192 | 1600 | +0.1815 + 0.0546i |
| 256 | 1600 | +0.1815 + 0.0546i |
| 160 | 3200 | +0.1821 + 0.0503i |
| 192 | 3200 | +0.1816 + 0.0501i |
| 192 | 6400 | +0.1816 + 0.0500i |
| 256 | 3200 | +0.1816 + 0.0501i |

Degrees 96 and 128 do not agree on the growing mode, so the smooth test dropped it, and −1.993 was the first that
passed.

**The two programs next to the ends** ([`waves_higher_agree.csv`](../solver/newmath/waves_higher_agree.csv), bar
5×10⁻³). An agreement also asks the second program to find its own rate again within 10⁻³ at a higher degree and at
twice the steps. `ring_waves.py` is run with damping 100 (below).

| l | D | second program (degree, steps) | `ring_waves.py` (grid step) | difference | passes |
|---:|---:|---|---|---:|---|
| 16 | 4.10 | +0.1816 + 0.0501i (192, 3200) | +0.1816 + 0.0501i (0.0075) | 2×10⁻⁵ | yes |
| 16 | 4.10 | +0.1821 + 0.0503i (160, 3200) | +0.1816 + 0.0501i (0.005) | 5×10⁻⁴ | yes |
| 16 | 4.16 | −0.0107 + 0.2380i (160, 3200) | −0.0109 + 0.2386i (0.0075) | 7×10⁻⁴ | yes |
| 16 | 4.16 | −0.0107 + 0.2380i (160, 3200) | −0.0101 + 0.2350i (0.005) | 3×10⁻³ | yes |
| 32 | 4.00 | +0.2459 + 0.1395i (320, 6400) | +0.2458 + 0.1398i (0.006) | 2×10⁻⁴ | yes |
| 32 | 4.00 | +0.2459 + 0.1395i (320, 6400) | +0.2440 + 0.1420i (0.0089) | 3×10⁻³ | yes |
| 32 | 4.05 | −0.0259 + 0.1351i (320, 6400) | −0.0254 + 0.1363i (0.006) | 1.3×10⁻³ | **no** |
| 32 | 4.05 | −0.0259 + 0.1351i (320, 6400) | −0.0270 + 0.1342i (0.0089) | 1.5×10⁻³ | **no** |

With the second program's x derivative scaled by 1.02 (`--mutate=speed`, degrees 160 and 192) the agreement at D 4.10
and l = 16 fails: it gives +0.5451 + 0.4516i, 0.54 from `ring_waves.py` (exit 1).

**The one that does not pass.** At D 4.05 and l = 32 the second program's real part is −0.025906 at degree 320,
−0.025911 at degree 384 and −0.025788 at 12800 steps. Its imaginary part is 0.135129, 0.136716 and 0.134767: the change
with degree, 1.6×10⁻³, is over the 10⁻³ asked. The distance to `ring_waves.py` is inside its bar. At
degree 256 the rate is −0.0262 + 0.1359i, 1.0×10⁻³ from degree 320 in the two parts together.

At l = 32 the second program also needs more steps than at l = 16. At D 4.05 and degree 320 its rate is −0.0284 +
0.1459i at 3200 steps per half echo, −0.0259 + 0.1351i at 6400 and −0.0258 + 0.1348i at 12800.

**`ring_waves.py`'s mode in the second program's operator.** `residual` advances the mode half an echo in the second
program's basis and reads how far it is from a multiple of itself
([`waves_higher_residual.csv`](../solver/newmath/waves_higher_residual.csv), bar 3×10⁻²). On solution 2 at l = 8 it
passes (5×10⁻⁵). With the operator at l = 9 (`--mutate=l`) or the x derivative scaled by 1.02 (`--mutate=speed`) it
fails (1.6 and 1.1, exit 1). On solution 3 at l = 16 it fails at degree 96 (3.7×10⁻²) and passes at 128 and 192
(8×10⁻³). Polynomials of degree 96 miss the mode by 10⁻⁶, and of degree 160 by 10⁻⁹
([`waves_higher_resolve.csv`](../solver/newmath/waves_higher_resolve.csv)).

**With damping 5, `ring_waves.py` does not converge on solution 3's fine grids.** Next to the ends
([`waves_higher_rates_grids.csv`](../solver/newmath/waves_higher_rates_grids.csv); the rows with grid steps 0.02 and
0.015, and 0.0119 and 0.0089 with damping 5, are the runs of section 5 and their checks):

| l, D | grid step in ln x | damping | rate |
|---|---:|---:|---|
| 16, 4.16 | 0.02 | 5 | −0.0120 + 0.2380i |
| | 0.015 | 5 | real part −0.0041 |
| | 0.0075 | 5 | +0.0127 + 0.2329i |
| | 0.005 | 5 | +0.0226 + 0.2414i |
| | 0.0075 | 100 | −0.0109 + 0.2386i |
| | 0.005 | 100 | −0.0101 + 0.2350i |
| | second program | | −0.0107 + 0.2380i |
| 32, 4.05 | 0.0119 | 5 | −0.0293 + 0.1237i |
| | 0.0089 | 5 | real part −0.0259 |
| | 0.006 | 5 | −0.0643 + 0.1058i |
| | 0.0089 | 100 | −0.0270 + 0.1342i |
| | 0.0089, half the time step | 100 | −0.0269 + 0.1338i |
| | 0.0089, half the inner edge | 100 | −0.0270 + 0.1342i |
| | 0.006 | 100 | −0.0254 + 0.1363i |
| | second program | | −0.0259 + 0.1351i |
| 32, 4.10 | 0.0119 | 5 | −0.2902 + 0.1943i |
| | 0.0089 | 100 | −0.3271 + 0.2392i |
| | 0.006 | 100 | −0.3257 + 0.2414i |
| 16, 4.22 | 0.02 | 5 | −0.1903 + 0.3122i |
| | 0.0075 | 100 | −0.2149 + 0.3258i |

With damping 5 the rate moves further the finer the grid. The check that `ring_waves.py` does itself, a grid 0.75 as
fine, passes where a grid half as fine moves the l = 32 rate by 0.035. With damping 100 the grids agree and match the
second program. Away from the ends the main grid with damping 5 is off by more: by 0.037 at D 4.10 and l = 32, and by
0.025 at D 4.22 and l = 16, if damping 100 is right there; no second program was run at those two. Both keep their sign,
and only the sign enters the ends. On solution 2 the check is at two points (section 4).

At degree 256 the second program finds another eigenvalue at D 4.16, +0.0009 + 0.2490i, which lower degrees lack, and
the first moves to −0.0084 + 0.2406i. At l = 32 and degree 384 two such eigenvalues lead. Likely these come from
solutions that are not smooth at the light cone; this is not tested.

## 8. What is wrong elsewhere

- **`ring_waves.py`'s default inner edge and time step do not carry to solutions 2 and 3** (section 3). Its own checks
  report it: the rows are marked not converged.
- **`ring_waves.py`'s default damping of 5 is not safe on solution 3** (section 7). Its own checks do not report it.
- **The stored state of solution 2 at D 3.43125 is not a solution.** [RT_SHOOT_REVIEW.md](RT_SHOOT_REVIEW.md) already
  says so (`second_b`). The same state was among the inputs of the ring map and of the light paths of solution 2. Here
  the point was solved again from its neighbors: Δ = 8.853566, constraint 7.6×10⁻⁷, against the stored 8.933576. The
  rows of those tables at D 3.43125 have been computed again with it ([RING_MAP.md](RING_MAP.md) section 5).

## 9. What is not done

- **Solution 3's limit in l is not pinned** (section 10). The ends of l = 2 and 4 are not determined.
- **Solution 2 stops at l = 64.** The fits still differ by 0.16 in D∞ there; l = 128 would narrow them. The ring formula
  puts it at 3.776.
- **Solution 2 has no second program above l = 8.** Its ends at l = 16 to 64 rest on `ring_waves.py`.
- **The damping term's effect on the rates** is measured at a few points only (sections 2, 4, 7 and 10), not on every
  run.
- **On solution 3 at l = 32 the time step and the inner edge were halved at one point only**, D 4.05 with damping 100.
- **The constant on solution 3 at D 4.34** misses its bar (3.4×10⁻⁴ against 10⁻⁴).
- **The extra eigenvalues of the second program** at high degree are not explained.
- **No background between the states** was interpolated: each D used here is a stored or a newly solved state.
- **Solution 4 has ends at l = 16 and 32 only**, so no limit in l. l = 8 was forecast beyond the rings' last D and was
  not run to its end; l = 64 was not run.
- **Solution 4's ends have no second program on the decaying side** (section 10).
- **Solution 4 at D 4** fails the sample checks up to `--Nq=6400 --Nt=3072`; no end needed it.
- **The half time step and half inner edge on solution 4** were checked at l = 32, D 4.2 only.
- **Solution 3 at l = 64** has one grid at the damping it needs.
- **Solutions 5 and 6 have no end from waves** (section 11). l = 32 was not run on them, and no wave run on solution 6
  is counted. The picture above does not show them.

## 10. Solution 4, and l = 8 and 64 on solution 3

Solution 4 took no part in anything above. Its light rings end at D 3.92746
([RING_RESONANCES.md](RING_RESONANCES.md)), and it is solved at D 3.8 to 5 on 128 harmonics.

**The forecast, written and pushed before any test field was run on it**
([`waves_higher_forecast4.csv`](../solver/newmath/waves_higher_forecast4.csv), from the rings in
[`waves_higher_rings4.csv`](../solver/newmath/waves_higher_rings4.csv)): (A) the ring formula of RING_MAP.md section 4
alone; (B) solution 3's distance from its own ring end, moved to solution 4's.

| l | (A) light rings alone | (B) solution 3's distance |
|---:|---:|---:|
| 4 | 5.445, beyond the rings' last D | 4.697, extrapolated |
| 8 | 4.676, beyond the rings' last D | 4.396, extrapolated |
| 16 | 4.353 | 4.213 |
| 32 | 4.185 | 4.102 |
| 64 | 4.086 | 4.034, extrapolated |

**States.** D 3.8 to 5 are the stored ones. D 4.18 and 4.35 were solved here with `rtshoot newton` from the six states
around each, to constraints of 3.1×10⁻⁹ and 5.4×10⁻⁹. `rtshoot` needs `--features large-sizes` for 128 harmonics, and
plain Newton refuses these states: the options are
`--kc=256 --ks=240 --weak=288 --fast=1 --iter=16 --noise=1e-12,1e-16 --tau_c=1e-9 --pass=1e-4 --tol=1e-4`. Δ agrees with
the table ([`waves_higher_echo_s4.csv`](../solver/newmath/waves_higher_echo_s4.csv)).

**Samples** need a finer grid than solution 3's: `--Nq=4800 --Nt=2048` at D 4.1, 3600 and 1536 at D 4.2, 3600 and
2048 at D 4.18, 2400 and 1536 from D 4.3 up. D 4 fails the checks up to 6400 and 3072 and was not needed. The known
case, solution 3 at D 4.1 and l = 16, comes back as +0.181559 + 0.050120i against +0.1816 + 0.0501i
([`waves_higher_known4.csv`](../solver/newmath/waves_higher_known4.csv); bar 10⁻³).

**Damping 100 is not enough here.** Where the wave is weak, rough modes that sit on the light cone lie above it. Damping
1000 (`--diss=1000`) removes them and leaves the known cases where they were: solution 3 at D 4.1 and l = 16 gives
+0.181551 + 0.050124i, solution 4 at D 4.2 and l = 16 +0.354067 against +0.354126 with damping 100. It was chosen after
the damping 100 runs had been seen. The leading rate, grid step 0.0075 at l = 16 and 0.0089 at l = 32
([`waves_higher_lead4.csv`](../solver/newmath/waves_higher_lead4.csv); the ring formula,
[`waves_higher_ringrates4.csv`](../solver/newmath/waves_higher_ringrates4.csv)):

| l | D | damping 100 | damping 1000 | damping 3000 | ring formula |
|---:|---:|---|---|---|---|
| 16 | 4.2 | +0.354 | +0.354 | | +0.358 |
| 16 | 4.3 | +0.132 | +0.118 | +0.113 | +0.132 |
| 16 | 4.35 | | +0.014 | | +0.008 |
| 16 | 4.4 | +0.079 | −0.128 | −0.127 | −0.119 |
| 32 | 4.1 | +0.304 | +0.297 | | +0.330 |
| 32 | 4.18 | | +0.013 | | |
| 32 | 4.2 | −0.034 | −0.063 | −0.087 | −0.064 |

At l = 16 the damping hardly matters from 1000 up. At l = 32 it still does: each step in damping takes about 0.025 off
the rate at D 4.2, which moves that end by a few thousandths in D. At that point half the time step gives −0.0626 +
0.099i and half the inner edge −0.0652 + 0.077i, against −0.0633 + 0.079i: the rate holds to 0.002, and the frequency
moves with the time step.

Damping the region outside some x instead (`--xs=0.3`) moves the known case to +0.239 + 0.056i and is not used.

**Where growth ends** ([`waves_higher_ends4.csv`](../solver/newmath/waves_higher_ends4.csv), per grid in
[`waves_higher_onsets4.csv`](../solver/newmath/waves_higher_onsets4.csv); all `ring_waves.py`, damping 1000). The range
is over the grids, not an error bound.

| l | grid step | damping | growth ends at D | between the states |
|---:|---:|---:|---|---|
| 16 | 0.01 | 1000 | 4.348 | 4.3 and 4.35 |
| 16 | 0.0075 | 1000 | 4.355 | 4.35 and 4.4 |
| 16 | 0.006 | 1000 | 4.364 | 4.3 and 4.4 |
| 16 | 0.0075 | 3000 | 4.347 | 4.3 and 4.4 |
| 32 | 0.0089 | 1000 | 4.183 | 4.18 and 4.2 |
| 32 | 0.006 | 1000 | 4.184 | 4.18 and 4.2 |
| 32 | 0.0089 | 100 | 4.190 | 4.1 and 4.2 |

**l = 16 stops growing near D 4.35**, 0.42 above the ring end, and **l = 32 near D 4.18**, 0.26 above it. The distance
falls by a factor of 0.61 from l = 16 to 32, as on solution 3 (0.61) and about as on solution 2 (0.62). Two points are
too few for a limit.

**Score** ([`waves_higher_score4.csv`](../solver/newmath/waves_higher_score4.csv); A passes within 0.05 in D, B within
0.02).

- **A passed at both l.** 4.353 against 4.348, and 4.185 against 4.183: misses of −0.005 and −0.001 on the coarsest
  grid, smaller than the spread over grids.
- **B missed at both.** 4.213 and 4.102 are off by +0.13 and +0.08. Solution 3's distances do not carry over, as
  solution 1's did not carry over to solution 2.
- The rates themselves follow the ring formula to 0.03 or better from D 4.2 to 4.4 (table above), and miss it by 0.03 at
  D 4.1 and l = 32.

**The second program** confirms less than on solutions 2 and 3
([`waves_higher_spectrum4.csv`](../solver/newmath/waves_higher_spectrum4.csv),
[`waves_higher_agree4.csv`](../solver/newmath/waves_higher_agree4.csv)).

- **l = 16, D 4.2, the growing side.** At degree 192 and 3200 steps with κ = 8 it gives +0.355464 + 0.201478i, within
  1.5×10⁻³ of `ring_waves.py`. It does not pass its own agreement rule: degree 256 gives +0.352759 + 0.130582i and 6400
  steps +0.356205 + 0.186086i. The growth rate holds to 0.003, the frequency does not.
- **l = 16, D 4.3 to 4.5.** It does not find the wave. At D 4.3 it leads with +0.210 where `ring_waves.py` has +0.11 to
  +0.16 over the grids. At D 4.4 and 4.5 its leading values are +0.097 and +0.136 at degree 192, and at D 4.4 degree 256
  moves to +0.250.
- **l = 32.** At degree 192 it leads with −0.36 at D 4.1 and −0.37 at D 4.2, and at degree 320 with +0.110 at D 4.2.

So no decaying side of solution 4's ends is confirmed by a second program. The second program's difficulty grows with D
on this solution; why is not explained.

**Solution 3 at l = 8 and 64.**

| l | D | grid step | damping | leading rate |
|---:|---:|---:|---:|---|
| 8 | 4.22 | 0.01 | 1000 | +0.236 + 0.515i |
| 8 | 4.34 | 0.01, 0.0075 | 1000 | +0.033 + 0.570i |
| 8 | 4.4 | 0.01 | 1000 | −0.069 + 0.033i |
| 8 | 4.4 | 0.0075 | 1000 | −0.070 + 0.032i |
| 64 | 3.95 | 0.0059 | 1000 | +0.175 + 0.059i |
| 64 | 3.97 | 0.0059 | 1000 | +0.007 + 0.063i |
| 64 | 3.97 | 0.0059 | 100 | +0.074 + 0.070i |
| 64 | 4 | 0.0059 | 1000 | −0.276 + 0.202i |
| 64 | 4 | 0.0059 | 100 | −0.213 + 0.206i |

**l = 8 stops growing at D 4.359** on both grids, 0.49 above the ring end. The leading wave at D 4.4 has another
frequency than at D 4.34. A straight line through the values of the wave at D 4.22 and 4.34 crosses zero at the same D
to within 0.001.

**l = 64 needs less damping.** The damping is a fourth difference with a fixed coefficient, and at l = 64 a coefficient
of 1000 takes the wave itself down: on the same grid at D 3.97 damping 100 gives +0.074 and damping 1000 +0.007. The
runs at damping 1000 are in the table of rates and are not used for the end.

**l = 64 stops growing at D 3.978** (damping 100, one grid, between D 3.97 and 4), 0.107 above the ring end; damping
1000 on the same grid gives 3.971.

**The limit in l** ([`waves_higher_limit4.csv`](../solver/newmath/waves_higher_limit4.csv)). The distances at l = 16, 32
and 64 are 0.286, 0.175 and 0.107. By the rule of section 4, read through these three, D∞ = 3.881, 0.011 above the ring
end against a bar of 0.02: solution 3's ends also tend to its ring end. It is no better pinned than solution 2's. The
same fit through l = 8, 16 and 32 gives 3.916, the other fits give 3.54 to 3.94, and with the over-damped 3.971 in place
of 3.978 the rule would land 0.05 below the ring end.

**Controls**, each of which ends with a FAIL line and exit 1:

| control | result |
|---|---|
| angular term dropped (`--mutate=noang`), solution 3 at D 4.1 | +0.513 + 0.496i, fails the known case |
| sample of the wrong D (4.22 for 4.1) | −0.212 + 0.333i, fails the known case |
| second program with its x derivative scaled by 1.02, solution 3 at D 4.1 | +0.545 + 0.452i against +0.182 + 0.050i, fails; unscaled it agrees (section 7) |
| rings of a wrong state (`rings4 --mutate=state`) | fails |
| Δ scaled by 1.0001 (`echo --mutate=delta`) | fails |

## 11. Solutions 5 and 6

Solutions 5 and 6 come from the flow program, not from `.rts` states. [`flow_polar.py`](../solver/newmath/flow_polar.py)
builds from a flow solution the sample the waves read, and a window in a double-null frame in which the complex light
rings are followed; its docstring has the equations.

**Known case.** Solution 4 at D 4.2, from its flow state, gives +0.354099 + 0.200886i at l = 16, within 3.8×10⁻⁵ of the
run on the stored state ([`waves_higher_known56.csv`](../solver/newmath/waves_higher_known56.csv); bar 10⁻³). The
window's ring of solution 4 matches the stored one to 3×10⁻⁶ at D 4 and 4.5. With ρ scaled by 1 + 0.02X² the ring
misses it by 5.4×10⁻⁴ against a bar of 10⁻⁴.

**Where the ring formula puts the ends.** This was written and pushed before any test field was run on these two
solutions ([`waves_higher_forecast56.csv`](../solver/newmath/waves_higher_forecast56.csv)). It uses the complex ring
with the smallest |Im turns| ([`waves_higher_rings56.csv`](../solver/newmath/waves_higher_rings56.csv)).

| solution | l = 8 | l = 16 | l = 32 |
|---:|---:|---:|---:|
| 5 | 4.96 | 4.52 | 4.29 |
| 6 | 5.22 | 4.67 | 4.37 |

All are above four dimensions. The file also has l = 12, 4.66 and 4.84, added after the first wave runs.

**The waves do not confirm these ends.** No run brackets one. The leading converged rate of each run, with its
frequency, beside the ring formula's ([`waves_higher_lead56.csv`](../solver/newmath/waves_higher_lead56.csv),
[`waves_higher_ringrates56.csv`](../solver/newmath/waves_higher_ringrates56.csv)). The time step is `--cfl=0.2`.

| solution | D | l | ring formula | step 0.01 | step 0.0075 | damping 3000, step 0.01 | 3000, step 0.0075 | 10⁴, step 0.01 |
|---:|---:|---:|---|---|---|---|---|---|
| 4 | 4.2 | 8 | +0.568, 0.087 | +0.563, 0.114 |  |  |  |  |
| 4 | 4.2 | 16 | +0.357, 0.204 |  | the known case above |  |  | +0.353, 0.202 |
| 5 | 4.2 | 8 | +0.676, 0.245 | +0.627, 0.167 | +0.626, 0.167 |  |  |  |
| 5 | 4.2 | 12 | +0.610, 0.087 | +0.536, 0.344 | +0.527, 0.342 |  |  |  |
| 5 | 4.2 | 16 | +0.544, 0.297 | +0.441, 0.130 | +0.447, 0.119 |  |  | +0.436, 0.127 |
| 5 | 4.3 | 16 | +0.408, 0.278 | +0.381, 0.132 | +0.420, 0.153 |  |  | +0.389, 0.152 |
| 5 | 4.4 | 16 | +0.237, 0.004 |  | +0.261, 0.144 |  |  | +0.259, 0.142 |
| 5 | 4.5 | 16 | +0.041, 0.271 | +0.158, 0.212 | +0.197, 0.382 | +0.141, 0.228 | +0.159, 0.303 | +0.086, 0.261 |
| 5 | 4.55 | 16 | -0.064, 0.345 | +0.099, 0.201 | +0.135, 0.294 | +0.078, 0.216 | +0.091, 0.343 |  |
| 6 | 4.65 | 16 | +0.029, 0.020 | +0.480, 0.214 | +0.510, 0.061 | +0.449, 0.202 | +0.503, 0.047 |  |
| 6 | 4.7 | 16 | -0.062, 0.122 | +0.437, 0.206 | +0.428, 0.109 | +0.418, 0.200 | +0.435, 0.087 |  |

- **At D 4.2 on solution 5 the waves grow, and are not where the formula says.** They agree on two grids to 0.011 in
  rate and frequency. They are below the ring's rate by 0.05 at l = 8, 0.07 at l = 12 and 0.10 at l = 16, and their
  frequencies are off by 0.08 to 0.26. On solution 4 at D 4.2 the formula agrees with the wave to 0.004 in both at
  l = 16, and at l = 8 to 0.005 in rate and 0.027 in frequency. Either these are not the ring's waves or the formula
  fails here, and we do not know which.
- **Those rates fall on a line in l.** At l = 8, 12 and 16 they are +0.627, +0.536 and +0.441 at step 0.01; l = 12 was
  forecast from the other two at +0.537. The ring formula's rates, +0.676, +0.610 and +0.544, fall 0.7 times as fast.
  We have not found a ring that gives the steeper line. A search at D 4.2 from 396 starts found the ring used and one
  with |Im turns| 0.099, whose rates are far below the waves.
- **So growth above four dimensions is seen directly on solution 5:** at D 4.2 for l = 8, 12 and 16, and for l = 16 at
  D 4.3 (+0.38 and +0.42) and D 4.4 (+0.26). It is not seen to end. At D 4.4 the rate is near the ring's +0.24, but the
  frequency is 0.14 against 0.00.
- **Near the forecast ends the runs do not settle the question either way.** Every run there has a positive leading
  rate, past the forecast ends too. On solution 5 at D 4.5 the rate rises as the grid is refined, +0.158, +0.197 and
  +0.272 at steps 0.01, 0.0075 and 0.006, and falls to +0.086 at damping 10⁴. On solution 6 the rates hold better
  between grids and dampings (+0.45 to +0.51 at D 4.65, +0.42 to +0.44 at D 4.7) while their frequencies jump. We
  cannot show that these are grid artifacts. If solution 6's are real, its l = 16 grows past the forecast end.
- **Damping does not remove a wave that a ring carries.** Solution 4's at D 4.2 is +0.353 + 0.202i at damping 10⁴,
  against +0.354 + 0.201i.
- **Damping beyond x = 0.8 changes nothing** at solution 5's D 4.5.
- **No ring with a larger rate was found** at solution 5's D 4.5 with 132 more starts or in a window out to x = 0.9.
- **Samples.** Solution 5 at D 4.2 misses the 10⁻⁴ bar between the x nodes (4×10⁻⁴) and was used all the same. Solution
  6 at D 4.2 fails by far (8×10⁻³) and was not run.
- **One grid.** Solution 4's l = 8 and the damping 10⁴ runs are at step 0.01 only. D 4.4 has one run per grid, at
  different dampings. No end rests on a wave.
- **l = 8 near solution 5's forecast end** (D 4.9): the four leading waves have |W| largest at x > 0.5 and none is
  kept.
- **Not run:** l = 32, any D below 4.2, and any D on solution 6 below 4.65.

## Files

| file | what |
|---|---|
| [`waves_higher.py`](../solver/newmath/waves_higher.py) | samples from .rts states, the checks, the tables; commands in its docstring |
| [`plot_waves_higher.py`](../solver/newmath/plot_waves_higher.py) | the picture; `--check` compares its dots with the tables |
| [`waves_higher_rates.csv`](../solver/newmath/waves_higher_rates.csv) | every main-grid `ring_waves.py` run, ranks 1 and 2, with its checks |
| [`waves_higher_rates_grids.csv`](../solver/newmath/waves_higher_rates_grids.csv) | runs on other grids and with damping 100 |
| [`waves_higher_ends.csv`](../solver/newmath/waves_higher_ends.csv), [`waves_higher_limit.csv`](../solver/newmath/waves_higher_limit.csv) | where growth ends, and the fits in l |
| [`waves_higher_onsets.csv`](../solver/newmath/waves_higher_onsets.csv) | the ends of each program on each grid |
| [`waves_higher_ends_diss100.csv`](../solver/newmath/waves_higher_ends_diss100.csv), [`waves_higher_limit_diss100.csv`](../solver/newmath/waves_higher_limit_diss100.csv) | solution 2 with its damping 100 rates in place |
| [`waves_higher_forecast.csv`](../solver/newmath/waves_higher_forecast.csv), [`waves_higher_score.csv`](../solver/newmath/waves_higher_score.csv) | the forecast and its score |
| [`waves_higher_forecast64.csv`](../solver/newmath/waves_higher_forecast64.csv) | the forecast for l = 64 |
| [`waves_higher_second.csv`](../solver/newmath/waves_higher_second.csv) | the second program on solution 2 |
| [`waves_higher_spectrum.csv`](../solver/newmath/waves_higher_spectrum.csv), [`waves_higher_agree.csv`](../solver/newmath/waves_higher_agree.csv) | the second program on solution 3, and its comparison |
| [`waves_higher_residual.csv`](../solver/newmath/waves_higher_residual.csv), [`waves_higher_resolve.csv`](../solver/newmath/waves_higher_resolve.csv) | the mode in the second program's operator and basis |
| [`waves_higher_own.csv`](../solver/newmath/waves_higher_own.csv), [`waves_higher_road.csv`](../solver/newmath/waves_higher_road.csv) | the two controls on the samples |
| [`waves_higher_echo_s2.csv`](../solver/newmath/waves_higher_echo_s2.csv), [`waves_higher_echo_s3.csv`](../solver/newmath/waves_higher_echo_s3.csv), [`waves_higher_echo_s4.csv`](../solver/newmath/waves_higher_echo_s4.csv) | each state's Δ |
| [`waves_higher_rings4.csv`](../solver/newmath/waves_higher_rings4.csv), [`waves_higher_forecast4.csv`](../solver/newmath/waves_higher_forecast4.csv), [`waves_higher_score4.csv`](../solver/newmath/waves_higher_score4.csv) | solution 4's rings, its forecasts and their score |
| [`waves_higher_rates4.csv`](../solver/newmath/waves_higher_rates4.csv), [`waves_higher_lead4.csv`](../solver/newmath/waves_higher_lead4.csv) | the runs of section 10; the second without the modes on the light cone |
| [`waves_higher_onsets4.csv`](../solver/newmath/waves_higher_onsets4.csv), [`waves_higher_ends4.csv`](../solver/newmath/waves_higher_ends4.csv), [`waves_higher_limit4.csv`](../solver/newmath/waves_higher_limit4.csv) | the ends of section 10 per grid and per l, and the fits in l |
| [`waves_higher_spectrum4.csv`](../solver/newmath/waves_higher_spectrum4.csv), [`waves_higher_agree4.csv`](../solver/newmath/waves_higher_agree4.csv) | the second program on solution 4, and its comparisons |
| [`waves_higher_known4.csv`](../solver/newmath/waves_higher_known4.csv) | the known case and the controls on it |
| [`flow_polar.py`](../solver/newmath/flow_polar.py), [`flow_rings.py`](../solver/newmath/flow_rings.py) | samples and ring windows from flow solutions; the metric table they read |
| [`waves_higher_known56.csv`](../solver/newmath/waves_higher_known56.csv) | solution 4 from its flow state against the stored rate |
| [`waves_higher_rings56.csv`](../solver/newmath/waves_higher_rings56.csv), [`waves_higher_forecast56.csv`](../solver/newmath/waves_higher_forecast56.csv) | the rings of solutions 5 and 6, and where they put the ends |
| [`waves_higher_ringrates56.csv`](../solver/newmath/waves_higher_ringrates56.csv), [`waves_higher_lead56.csv`](../solver/newmath/waves_higher_lead56.csv) | the ring formula's rates and frequencies, and the converged waves beside them |

Raw output (newly solved and polished states, logs; the samples are rebuilt by `sample`) is in the folders
`I1335-waves2-surface/`, `I1335-waves3-surface/`, `I1335-waves4-surface/` and `I1335-waves56-surface/` of
choptuik-large-d-raw2.
