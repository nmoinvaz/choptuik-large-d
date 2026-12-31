# WAVES_HIGHER: where do waves with many lobes stop growing on solutions 2 and 3? (#1335)

**Verdict** (*numerical evidence*). On solution 2 the D where a wave of l lobes stops growing comes down toward that
solution's own ring end, 3.7412: 4.61, 4.19, 4.00, 3.90 and 3.84 for l = 2, 4, 8, 16 and 32. By the rule fixed before the
runs the limit in l is 3.760, 0.019 above the ring end against a bar of 0.02. Other fits give 3.58 to 3.79, so l ≤ 32
does not pin the limit. A formula that uses the rings alone, written down first, gives the ends at l = 8, 16 and 32 to
0.007.

Solution 3 has only two l with a crossing: l = 16 at 4.156 and l = 32 between 4.0 and 4.1, falling toward its ring end
3.870. That is too few for a limit. Solution 3's rates also lack a second program: the one tried does not find the wave
(section 7).

Nothing here puts growth far above a ring end. The reading "light that stays feeds the wave" passes on solution 2 and is
not contradicted on solution 3.

![Where growth ends against the number of lobes](../solver/newmath/waves_higher.svg)

All numbers here are *numerical evidence* from float64 runs.

## 0. State of the work (to be removed when the note is finished)

As of 2026-12-31 00:45 UTC. The work stops at 04:07 UTC. The laptop was in standby from 20:44 to 00:35.

**Done.** The road to .rts states and its controls (section 2). The forecast, pushed before the runs. Solution 2: growth
ends at D 4.6066 (l = 2, not converged), 4.1901, 3.9972, 3.8951, 3.8364 (l = 32), in
[`waves_higher_ends.csv`](../solver/newmath/waves_higher_ends.csv); the limit from l = 8, 16, 32 is 3.7604, ring end
3.7412, and other fits give 3.58 to 3.79 ([`waves_higher_limit.csv`](../solver/newmath/waves_higher_limit.csv)).
Solution 3: l = 16 ends at 4.1582. The second program agrees with `ring_waves.py` at D 3.53, l = 2 (difference
4×10⁻⁵).

**Running** (folder `out-waves2` on the laptop): solution 3 l = 8 at D 4.34 (`s3r9`), l = 32 at D 4.0 (`s3r8`) and 4.1
(`s3r12`); the second program at D 3.73, l = 4 and D 3.93, l = 8, then its control `--mutate=speed`.

**Next.** (1) `collect`, `ends`, `score`, `plot_waves_higher.py` and `--check` as the runs end. (2) The same limit fits
on solution 1's ends, whose limit is known, to say how far the rule can be trusted. (3) Fill sections 4 to 9 and the
verdict; remove this section. (4) `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py write` and `check`, `solver/proof/check_la_sites.py`, `check_csv_makers.py`. (5) `REPORT.md` in the
run folder, its copy `REPORT_waves2.md` in a last commit, the raw folder's `README.md`.

**Settings.** `ring_waves.py rates SAMPLE L --xmin=0.001 --cfl=0.2`; samples by `waves_higher.py sample`
(`--Nq=1600 --Nt=512` for solution 2, `--Nq=2400 --Nt=1024` for solution 3, whose states need `rtshoot newton` first).

**Elsewhere.** Solution 1's scalar-type onsets are now confirmed by a second program (finding F1328 and
`notes/OUT_OF_ROUND_EDGES.md` on main). Those are gravity's own distortions, not the test waves here.

## 1. The question

On solution 1 the D where a test wave of angular number l stops growing comes down, as l rises, to the D where the
solution's rings of light end ([RING_WAVES.md](RING_WAVES.md), [RING_WAVES_SECOND.md](RING_WAVES_SECOND.md)). That is
one solution. Solutions 2 and 3 have rings that end elsewhere ([RING_MAP.md](RING_MAP.md), [RING_END.md](RING_END.md)):
3.7412 and 3.87042, against 3.4627. If light that stays is what feeds the wave, the ends of growth on each solution
should come down to its own ring end.

## 2. From an .rts state to a background for waves

Solutions 2 and 3 are stored in the Reiterer–Trubowitz gauge. The light paths of
[LIGHT_RAYS_HIGHER.md](LIGHT_RAYS_HIGHER.md) need only the light cones, so they drop a factor of the metric. Waves feel
it: that factor carries the radius of the spheres. [`waves_higher.py`](../solver/newmath/waves_higher.py) `sample`
therefore takes a state to the polar gauge that [`ring_waves.py`](../solver/newmath/ring_waves.py) reads (radius as
coordinate, x = r/(−t)). The formulas are in the script's docstring.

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

**The solution's own field** must come back as its own l = 0 wave: it changes sign in half an echo, and a constant stays.
`waves_higher.py own` builds the half-echo map of `ring_waves.py` as a full matrix and reads all its eigenvalues
([`waves_higher_own.csv`](../solver/newmath/waves_higher_own.csv); bars 3×10⁻³ for the field, 10⁻⁴ for the constant).

| sample | damping 5 (the runs' value) | damping 0 |
|---|---|---|
| solution 2, D 3.53 | field 2.5×10⁻⁴, constant 2×10⁻⁹ | field 1.2×10⁻⁴, constant 1×10⁻⁹ |
| solution 3, D 4 | field **7.6×10⁻²**, constant 9×10⁻⁵ | field 2.4×10⁻⁴, constant 5×10⁻⁵ |
| solution 3, D 4.34 | field **5.4×10⁻²**, constant 4×10⁻⁵ | field 6.0×10⁻⁴, constant **3.4×10⁻⁴** |

Bold entries miss their bar. With a² set to 1 in the equation (`--mutate=a1`) the check fails (3.4×10⁻² and 1.2×10⁻²).

So the samples of solution 3 carry their field, but `ring_waves.py`'s damping term (a fourth difference squared, added to
keep grid noise down) moves this one wave by 0.076 there. Halving the grid step only brings it to 0.059. `ring_waves.py
own` also fails on solution 3 at D 4 (0.10), for this reason.

**The damping hardly moves the rates.** Runs again without it, on the main grid only
([`waves_higher_rates_diss0.csv`](../solver/newmath/waves_higher_rates_diss0.csv)):

| solution | l | D | damping 5 | damping 0 |
|---:|---:|---:|---:|---:|
| 2 | 16 | 3.93 | −0.1826 | −0.1819 |
| 2 | 32 | 3.83 | +0.0484 | +0.0489 |
| 3 | 4 | 4.22 | +0.4505 | +0.4505 |
| 3 | 8 | 4.22 | +0.2364 | +0.2359 |
| 3 | 16 | 4.1 | +0.1793 | +0.1795 |
| 3 | 16 | 4.16 | −0.0120 | −0.0123 |

The largest change is 0.0006. The rows of solution 2 are read from the logs of runs stopped once the leading rate had stood
still; they are not in the table file.

## 3. What solutions 2 and 3 need that solution 1 did not

- **An inner edge of 0.001 in x, not 0.01.** A ring of solution 2 at D 3.53 sits between x = 0.005 and 0.033 as the echo
  goes round; solution 1's at D 3.5 between 0.024 and 0.056. With the edge at 0.01 the l = 32 rate at D 3.53 is 0.136;
  with 0.005 it is 0.634.
- **Time steps four times finer.** At D 3.53, l = 8 gives 0.582 at `ring_waves.py`'s default step and 0.64675 and 0.64688
  at `--cfl=0.2` and `0.1`.

So every run here uses `--xmin=0.001 --cfl=0.2`, with the three checks of `ring_waves.py` (grid × 0.75, half the step,
half the edge; bar 0.01) on top.

## 4. Solution 2

**States.** Δ of the stored states at D 3.53, 3.73, 3.93, 4.13, 4.33, 4.53, 4.63, 4.73 and 5.03 is the
best row's of `solutions_all_D.csv` to 2.3×10⁻¹⁶
([`waves_higher_echo_s2.csv`](../solver/newmath/waves_higher_echo_s2.csv); `echo --mutate=delta` exits 1). The crossings need states between the stored ones. They were solved here with
`rtshoot` ([`solver/rt/shoot`](../solver/rt/shoot), build profile `quick`) from the four nearest states, at D 3.43125,
3.78125, 3.85625, 3.88125, 3.98125, 4.03125 and 4.23125, with constraints of 7.6×10⁻⁷ or less. No background is
interpolated.

**Where growth ends.** The D where the leading rate changes sign, linear between the two nearest runs
([`waves_higher_ends.csv`](../solver/newmath/waves_higher_ends.csv)). The ± is the distance to the zero of a parabola
through a third run. It is not an error bar on the rate.

| l | growth ends at D | above the ring end 3.7412 | ring formula alone |
|---:|---|---:|---:|
| 2 | 4.607 ± 0.001, one side not converged | +0.865 | 4.572 |
| 4 | 4.190 ± 0.001 | +0.449 | 4.206 |
| 8 | 3.9972 ± 0.0001 | +0.256 | 4.004 |
| 16 | 3.8951 ± 0.0003 | +0.154 | 3.894 |
| 32 | 3.8364 ± 0.0005 | +0.095 | 3.830 |

The distance to the ring end falls by a factor near 0.6 at each doubling of l. The last column is the D at which the
rate of RING_MAP.md section 4 crosses zero. It uses the stored rings and no wave, and was written down before the runs
(section 6). Its values at l = 64, 128, 256 and 1024 are 3.795, 3.776, 3.763 and 3.750, and it reaches the ring end by
construction as l grows. On solution 1 the same formula misses the ends of the waves by 0.049, 0.018, 0.0066, 0.0025,
0.0009, 0.00035 and 0.00014 at l = 2 to 128 ([`ring_map_growth.csv`](../solver/newmath/ring_map_growth.csv),
[RING_MAP.md](RING_MAP.md)). On solution 2 the miss does not fall in the same way: −0.007, +0.001 and +0.006 at l = 8,
16 and 32. The ring table's own interpolation moves those by 0.003 or less. The sign change at l = 32 is not explained.

**The limit in l.** The rule, fixed before the runs: D_end = D∞ + A L^−p with L = l + (D − 3)/2, through l = 8, 16 and
32; "tends to the ring end" if D∞ is within 0.02 of it, "does not" if more than 0.05. The other rows are the spread over
fit choices. Solution 1's rows are the same rule on ends whose behavior is known to higher l
([`waves_higher_limit.csv`](../solver/newmath/waves_higher_limit.csv)).

| fit | l | solution 2: D∞ − 3.7412 | solution 1: D∞ − 3.4627 |
|---|---|---:|---:|
| power, p fitted (the rule) | 8, 16, 32 | +0.019 (p 0.84) | −0.012 (p 0.40) |
| power, p fitted | 4, 8, 16 | +0.049 (p 1.02) | −0.086 (p 0.18) |
| power, p fitted | 32, 64, 128 | | −0.002 (p 0.52) |
| power, p = 1 | 8, 16, 32 | +0.041 | +0.020 |
| power, p = 0.5 | 8, 16, 32 | −0.076 | −0.001 |
| 1/ln L | 8, 16, 32 | −0.159 | −0.016 |

By the rule, the ends tend to the ring end, at +0.019 against a bar of 0.02. That margin means little by itself: the fit
choice moves D∞ from 3.58 to 3.79, and l ≤ 32 does not fix the power. On solution 1 the fitted power settles only
from l = 16 on, and near 0.5.

## 5. Solution 3

**States.** The stored states between D 4.1 and 4.45 are accurate to about 10⁻⁶, and fail the sample's check of c at
the center (1.1 to 2.1×10⁻⁴, bar 10⁻⁴). Those at D 4.1, 4.16, 4.22 and 4.34 were polished with `rtshoot newton` to
constraints of 1.4×10⁻⁹ or less and then pass. Δ agrees with `solutions_all_D.csv`
([`waves_higher_echo_s3.csv`](../solver/newmath/waves_higher_echo_s3.csv)). The samples need a finer grid than solution
2's (`--Nq=2400 --Nt=1024`).

**Runs** ([`waves_higher_rates.csv`](../solver/newmath/waves_higher_rates.csv)):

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

**l = 16 stops growing at D 4.156**, 0.286 above the ring end 3.87042. The forecasts said 3.912 (A) and 4.235 (B, read
beyond the ring table's last D, not scored). On solution 2 the same l ends 0.154 above its ring end, and on solution 1
0.042.

**l = 8** still grows at D 4.22, and its end lies beyond 4.34, where the runs do not converge. **l = 2 and 4** still
grow at D 4.22. At higher D the grid fills with rough modes near the dominant one
([RING_WAVES.md](RING_WAVES.md) section 4), and their ends are not determined. At D 4.5 and l = 8 the second program
finds no smooth mode at degrees 96 and 128.

## 6. The forecast and its score

Written and pushed before any wave was run on solutions 2 or 3
([`waves_higher_forecast.csv`](../solver/newmath/waves_higher_forecast.csv)): (A) each solution's ring end plus solution
1's distance from its own at the same l; (B) the ring formula of RING_MAP.md section 4 alone, on the stored rings.

**Score** ([`waves_higher_score.csv`](../solver/newmath/waves_higher_score.csv)). A passes within 0.02 in D, B within 0.05.

- **A missed at every l.** On solution 2 the ends are 0.78, 0.37, 0.20, 0.11 and 0.066 above it at l = 2 to 32.
  Solution 1's distances do not carry over.
- **B passed at l = 8, 16 and 32** of solution 2 (misses −0.007, +0.001, +0.006). Its extrapolated values at l = 2 and 4,
  not scored, are off by +0.034 and −0.016.
- **B's largest rates missed** (bar 0.02). At D 3.53 the waves of l = 2, 4 and 8 grow at 0.65 to 0.68, against 0.57 for
  the ring. At D 3.43 the forecast read the rings of the false state (section 8), and missed by 0.17 to 0.18.
- **Solution 3.** A said l = 16 ends at 3.912 and missed (4.156). B read 4.235 beyond its table's last D, not scored. B's
  value at l = 32, 4.078, is near the crossing found between 4.0 and 4.1.

## 7. A second program

[`wave_second.py`](../solver/newmath/wave_second.py) takes the same sample and looks for smooth modes by expanding in
polynomials in x (κ = 6 here), with a mode kept only when two degrees find it. `ring_waves.py` evolves the field in time
on a grid. They share the sample and the wave equation, not the discretization
([`waves_higher_second.csv`](../solver/newmath/waves_higher_second.csv); bar 5×10⁻³).

| solution | D | l | second program | `ring_waves.py` | difference |
|---:|---:|---:|---|---|---:|
| 2 | 3.53 | 2 | +0.648945 + 0.693647i | +0.648928 + 0.693611i | 4×10⁻⁵ |
| 2 | 3.73 | 4 | +0.599640 + 0.199675i | +0.599639 + 0.199674i | 1×10⁻⁶ |
| 2 | 3.93 | 8 | +0.174643 + 0.007133i | +0.174769 + 0.007394i | 3×10⁻⁴ |

**On solution 3 it does not confirm the rates.** At D 4.1 and l = 16 its leading smooth wave has the rate
−1.993 + 0.572i, the same at degrees 96 and 128, where `ring_waves.py` grows at +0.179 + 0.047i. It does not see the
growing wave. `ring_waves.py`'s rate there holds under a finer grid, half the step, half the edge and no damping. Which
program is short of resolution is not settled.

With its x derivative scaled by 1.02 (`--mutate=speed`) the point at D 3.73 gives +0.713532 and fails (difference
0.16).

## 8. What is wrong elsewhere

- **`ring_waves.py`'s default inner edge and time step do not carry to solutions 2 and 3** (section 3). Its own checks
  report it: the rows are marked not converged.
- **The stored state of solution 2 at D 3.43125 is not a solution.** [RT_SHOOT_REVIEW.md](RT_SHOOT_REVIEW.md) already
  says so (`second_b`). The same state is among the inputs of the ring map and of the light paths of solution 2
  (`ring_map.py`, `light_rays_higher_rings.csv`, `ring_map_pairs.csv` at D 3.43125). Here the point was solved again
  from its neighbors: Δ = 8.853566, constraint 7.6×10⁻⁷, against the stored 8.933576.

## 9. What is not done

- **Solution 3 has no limit in l.** Only l = 16 and 32 cross zero where the runs converge. The end of l = 8 lies beyond
  D 4.34, and those of l = 2 and 4 are not determined.
- **Solution 2 stops at l = 32.** A larger l would tell the fit choices apart. The ring formula puts l = 64 at 3.795.
- **The damping term's effect on the rates** is measured at a few points only (section 2), not on every run.
- **The constant on solution 3 at D 4.34** misses its bar (3.4×10⁻⁴ against 10⁻⁴).
- **No second program confirms solution 3** (section 7).
- **No background between the states** was interpolated: each D used here is a stored or a newly solved state.

## Files

| file | what |
|---|---|
| [`waves_higher.py`](../solver/newmath/waves_higher.py) | samples from .rts states, the checks, the tables; commands in its docstring |
| [`plot_waves_higher.py`](../solver/newmath/plot_waves_higher.py) | the picture; `--check` compares its dots with the tables |
| [`waves_higher_rates.csv`](../solver/newmath/waves_higher_rates.csv) | every `ring_waves.py` run, ranks 1 and 2, with its three changes |
| [`waves_higher_ends.csv`](../solver/newmath/waves_higher_ends.csv), [`waves_higher_limit.csv`](../solver/newmath/waves_higher_limit.csv) | where growth ends, and the fits in l |
| [`waves_higher_forecast.csv`](../solver/newmath/waves_higher_forecast.csv), [`waves_higher_score.csv`](../solver/newmath/waves_higher_score.csv) | the forecast and its score |
| [`waves_higher_second.csv`](../solver/newmath/waves_higher_second.csv) | the second program |
| [`waves_higher_own.csv`](../solver/newmath/waves_higher_own.csv), [`waves_higher_road.csv`](../solver/newmath/waves_higher_road.csv) | the two controls on the samples |
| [`waves_higher_echo_s2.csv`](../solver/newmath/waves_higher_echo_s2.csv), [`waves_higher_echo_s3.csv`](../solver/newmath/waves_higher_echo_s3.csv) | each state's Δ |

Raw output (samples, newly solved and polished states, logs) is in the folder `I1335-waves2-surface/` of
choptuik-large-d-raw2.
