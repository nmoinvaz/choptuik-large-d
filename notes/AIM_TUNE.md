# AIM_TUNE: strength and aim tuned together, starting near solution 2 at D = 12 (#1331)

## Forecast

Written at 2027-01-01 04:35 UTC, before any run on a border between collapse and dispersal. What had been run: the
stored tuned run of solution 1 (notes/WHICH_SOLUTION.md 11), and the reference states of solutions 1 and 2 with their
linearized half-echo maps, which give the periods and the growth factors used here.

Data: solution 2's state at a zero of the central d phi/du, plus eps times one of its growing directions, times 1 + p.
p is the one tuned strength. The frame is cut to the run's own length at every zero, so no end time is chosen.

The field at the center on the border, against ln of the time left T − u:

| stage | (T − u) dφ/du at the center | length |
| :-- | :-- | :-- |
| near solution 2 | oscillates with its shape, zeros 1.451 apart in ln(T − u), largest 2m/r 0.077 | 0 to 2 half echoes |
| near solution 1 | oscillates with its shape, zeros 1.195 apart (Δ = 2.389189), largest 2m/r 0.0545 | 7 to 9 half echoes |
| leaving | black hole on one side of p, dispersal on the other | |

- The stay near solution 2 is short because its modes grow by 59, 20 and 7 per half echo and eps is 1e-2 or 1e-3:
  ln(0.1/eps)/ln(factor) is 0.6 to 2.3 half echoes. eps = 1e-3 along the slowest mode stays longest.
- The half echoes on solution 1 are set by precision. In float64 the runs carry noise of about 1e-11 of the field (the
  polynomial grid amplifies rounding by up to 1e5), and solution 1's growing mode multiplies it by 13.3 per half echo.
- The distance to solution 1 falls by about 0.48 per half echo (its slowest decaying mode, rate −0.61) and then grows
  by 13.3 per half echo (rate 2.167).
- With the end time held fixed and wrong, the border run does not show solution 1. It goes to the homogeneous collapse,
  with |(T − u) dφ/du| = 0.2132 and no zeros.

## Result

A collapse started next to solution 2 goes over to solution 1 once the strength is tuned and the end point follows the
run (*numerical evidence*). It does so for all four starts, and also for a start on solution 2 itself and one 10⁻⁴ from
it.

| Question | Measured | Solution 1 |
| :-- | :-- | :-- |
| gap ratio of successive zeros | 0.3027 | 0.3028 |
| largest 2m/r in a half echo | 0.0545 | 0.0545 |
| largest (T − u) \|dφ/du\| at the center | 0.8122 | 0.8122 (homogeneous collapse 0.2132) |
| difference of the profile, J = 60, 80, 100 | 10⁻², 4×10⁻⁴, 4×10⁻⁵ | 0 |
| growth of the difference of the two ends, per half echo, J ≥ 80 | 13.28 to 13.37 | 13.31 |
| half echoes on it before the bracket runs out, J ≥ 80 | 11 to 15 | |

The medians are over zeros 9 to 16. The numbers are printed by `solver/matter/aim_tune.py check` from
`solver/matter/data/aim_tune_*.csv`; the picture is `solver/matter/data/aim_tune.svg` (`plot_aim_tune.py`).

## Method

- **Field.** one_strength.py's grid: φ on an outgoing null cone against x = r/s, whose outer end is an ingoing light
  ray. A run is the exact domain of dependence of its data.
- **End point.** At every zero of dφ/du at the center the domain is cut to s = C g, with g the central time since the
  last zero. Cutting a domain of dependence changes nothing inside it. So the frame is refitted to the run's own end
  point at every half echo, no end time is chosen, and the only tuned number is p.
- **Place of the end point.** By spherical symmetry it is the center. No iteration over whole runs is done: the time is
  refitted inside each run.
- **Data.** Solution 2's state at a zero, plus eps times its first or second growing mode, times 1 + p. The states come
  from the stored tuned data runs. They are continued past the past light cone by rational approximation (AAA:
  Nakatsukasa, Sète and Trefethen, SIAM J. Sci. Comput. 40, A1494, 2018), because a spectral grid sends any kink there
  back to the center.
- **Border.** Below it a run disperses quietly. Above it are black holes (2m/r past 0.8, or a breakdown from above 0.4),
  runs still strong when the domain runs out (late), and pockets where a pulse disperses after 2m/r passed 0.2. p goes
  up from −0.05 (−0.003 for the closer starts) to the first run of that kind and is then bisected, in float64 and again
  in double-double to a width of 10⁻²². A feature narrower than the step of 5×10⁻⁴ could be missed below the border
  found.

## The borders

The four starts of the task first, on three grids, then the two closer starts.

| start | J | p* | zeros both ends share | half echoes on solution 1 | ends separate by, per half echo |
| :-- | --: | --: | --: | --: | --: |
| mode 1, eps 10⁻² | 80 | −3.219945×10⁻² | 18 | 15 | 13.35 |
| mode 1, eps 10⁻³ | 80 | −2.923257×10⁻³ | 18 | 14 | 13.28 |
| mode 2, eps 10⁻² | 80 | −6.925467×10⁻³ | 17 | 11 | 13.32 |
| mode 2, eps 10⁻³ | 80 | −3.333347×10⁻⁴ | 17 | 12 | 13.30 |
| mode 2, eps 10⁻³ | 100 | −3.333541×10⁻⁴ | 17 | 12 | 13.28 |
| mode 1, eps 10⁻² | 60 | −3.224124×10⁻² | 18 | 15 | 13.64 |
| mode 1, eps 10⁻³ | 60 | −2.922806×10⁻³ | 17 | 14 | 13.62 |
| mode 2, eps 10⁻² | 60 | −6.921070×10⁻³ | 16 | 10 | 13.72 |
| mode 2, eps 10⁻³ | 60 | −3.334743×10⁻⁴ | 17 | 10 | 13.71 |
| mode 2, eps 10⁻⁴ | 80 | −1.472925×10⁻⁵ | 16 | 11 | 13.37 |
| mode 2, eps 10⁻⁴ | 60 | −1.471723×10⁻⁵ | 15 | 4 | 13.99 |
| eps = 0 | 60 | −5.656550×10⁻⁶ | 17 | 14 | 13.61 |

- **Upper ends.** Of the twelve, six end in a black hole and five are late, with 2m/r 0.5 to 0.75 when the domain runs
  out; late runs are counted as collapse, which is not shown. For mode 1, eps 10⁻² on J = 80 the upper end is a pocket:
  a pulse that reaches 2m/r = 0.77 and disperses.
- **Both ends** of each bracket show the stay on solution 1, and they end at the same central time to 10⁻⁹.
- **How the bracket shrinks.** For mode 2, eps 10⁻³ on J = 80 the ends share 5, 9, 12 and 17 zeros at widths 10⁻⁹,
  10⁻¹³, 10⁻¹⁷ and 10⁻²². That is about one zero for each factor 13 in width.
- **Resolution.** The distance to solution 1 over zeros 9 to 16 is 4×10⁻³ to 1.6×10⁻² on J = 60, 4.5×10⁻⁴ on J = 80 and
  4.1×10⁻⁵ on J = 100. The two reference grids agree to 4×10⁻⁷, so the offset belongs to the run's grid. p* differs
  between J = 60 and 80 by 0.015 % to 0.13 %, and between J = 80 and 100 (mode 2, eps 10⁻³) by 0.006 %.

## The way from solution 2 to solution 1

- **Stay near solution 2.** The profile is within 0.1 of solution 2 for 0 to 2 zeros: 0 for mode 1 at 10⁻², 1 for mode 1
  at 10⁻³ and mode 2 at 10⁻², 2 for mode 2 at 10⁻³ and closer. Its fastest mode grows by 59 per half echo.
- **A start on solution 2** (eps = 0) needs p* = −5.6565×10⁻⁶ and then behaves like the others. The reference state is
  exact only to a few 10⁻⁶, so p and that error are what leaves solution 2.
- **A slow case.** From 10⁻⁴ along mode 2 the run is on neither solution for several half echoes. On J = 60 it is on
  solution 1 only from zero 12 and for 4 half echoes, on J = 80 for 11. So J = 60 is too coarse for this one.
- **Approach to solution 1.** On J = 80 the distance falls from about 0.1 to 10⁻⁴ by 0.32 to 0.36 per half echo. It is
  not one clean exponential, and the linearized map does not resolve solution 1's decaying modes, so the rate is not
  compared with a mode.
- **Departure.** The two ends of each border separate by 13.3 per half echo, solution 1's one growing mode. J = 60 reads
  that factor 2.2 to 5.1 % high, so the check's bar of 1 % is on J ≥ 80. The bar was first 5 % on every grid; the run at
  10⁻⁴ on J = 60 missed it, and its J = 80 run showed the grid to be the cause.

## Controls

| Control | Command | Result |
| :-- | :-- | :-- |
| the checks as they are | `aim_tune.py check` | exit 0 |
| solution 2's profile in the place of solution 1's | `check --mutate=swap` | 0 half echoes in every run, exit 1 |
| end time held 2 % early | `check --mutate=aim` | no half echo on solution 1, no quiet dispersal, exit 1 |
| horizon test with its sign turned | `check --mutate=horizon` | no border is found, exit 1 |
| solution 1's growing rate taken 2 % high | `check --mutate=rate` | every J ≥ 80 run misses the bar, exit 1 |
| graph with one point left out | `plot_aim_tune.py --mutate=drop` | exit 1 |

With the end time held 2 % early, the same data, grid and tuning show no half echo of solution 1. The earlier programs
held or aimed the end point (notes/WHICH_SOLUTION.md section 12, notes/CASCADE.md). Their one tuned number had to serve
the aim as well.

## Score of the forecast

| Forecast | Found |
| :-- | :-- |
| 0 to 2 half echoes near solution 2 | 0 to 2 |
| 7 to 9 half echoes near solution 1 | 11 to 15 on J ≥ 80: too low |
| zeros Δ/2 apart, largest 2m/r 0.0545 | as forecast |
| distance falls by 0.48 per half echo | 0.32 to 0.36: wrong |
| ends separate by 13.3 per half echo | 13.28 to 13.37 on J ≥ 80 |
| held end time: the homogeneous collapse, no zeros | no solution 1, but not the homogeneous collapse either: the center keeps oscillating, with pulses of 2m/r above 0.5: wrong |

## Known case

The stored tuned run of solution 1 (notes/WHICH_SOLUTION.md section 11) was made again first. Its cone file is not in
the raw data, so it was rebuilt. The lower end holds 16 half echoes within 2 % of the peak 0.05450, with echo 2.3892, at
p = −1.7168×10⁻¹¹ and width 5.2×10⁻²¹.

## Not done

- No mass scaling above the border, and no black hole is followed through its horizon: outgoing null coordinates stop
  there.
- u and ln s are float64 in the double-double runs. They set only where the domain is cut.
- Only D = 12. Only the first two growing modes of solution 2: the third is not resolved by the linearized map.
- The pockets of pulses above the border are not mapped.
- No second program: the grid and its operators are one_strength.py's in every run.

## Reproduce

Runs, logs and reference states are in the folder `I1331-aim12-win2` of choptuik-large-d-raw2 (commit 859a349). Its
README gives the commands. The stored CSV files come from, with RAW that folder:

    git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
    python3 solver/matter/aim_tune.py table --refs=RAW/refs/refs_J80.npz,RAW/refs/refs_J60.npz --dir=RAW/runs --field=s2_m2_e1e-3_J80
    python3 solver/matter/aim_tune.py check
    python3 solver/matter/plot_aim_tune.py --check

The runs need numpy and scipy 1.18 (for `scipy.interpolate.AAA`), and multidouble and gmpy2 for `--dd`. No script needs
an 80-bit long double.
