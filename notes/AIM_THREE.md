# AIM_THREE: strength and aim tuned together, starting near solution 3 at D = 12 (#1331)

[AIM_TUNE.md](AIM_TUNE.md) found that a start next to solution 2, tuned in its strength alone, goes over to solution 1.
This note asks the same of solution 3, which has five growing modes. Does a collapse that starts next to it pass
solution 2 on its way, or go to solution 1 at once?

## Forecast

Written at 2027-01-01 10:42 UTC, before any run from solution 3, and committed later the same day. The first two are the
task's; the reasons and the others were added then.

| Forecast | Chance | Reason |
| :-- | --: | :-- |
| every start goes to solution 1 in the end | 85 % | solution 1 is the only one with a single growing mode |
| a start passes solution 2 for less than one half period | 70 % | solution 2 has three growing modes and one tuned number removes one |
| no start comes within 0.1 of solution 2 at any zero | 60 % | at eps 10⁻² there is no room for a stay near a state 0.6 from solution 1 |
| a start on or next to solution 3 holds it for 0 to 2 zeros | | its fastest factor is above solution 2's 59 |
| on solution 1 for 8 to 15 half periods on J = 80 | | as from solution 2 |

## Result

**A collapse that starts next to solution 3 goes to solution 1, and does not stay near solution 2.** This is numerical
evidence at D = 12, for starts 10⁻³ from solution 3 along its first two growing modes, with either sign, tuned in the
strength p alone. The end point is refitted inside the run.

- Only the first zero of dφ/du at the center is within 0.1 of solution 3 (no zero for mode 2 with the minus sign).
- The closest pass to solution 2 is 0.14 to 0.26 of its field, at one zero. No run comes within 0.1.
- The run first comes within 0.1 of solution 1 at zero 2 to 6 and stays there from zero 3 to 11 on, for 5 to 15 half
  periods, until the two sides of the bracket leave it. On J = 80, at the zeros nearest solution 1, the gap ratio is
  0.3026 to 0.3028, and exp(−Δ/2) of solution 1 is 0.3028.

Strength and aim, double-double, both ends of the bracket (`data/aim_three_runs.csv`, `aim_three_zeros.csv`). "From
zero" is where the unbroken stay within 0.1 of solution 1 begins, and "closest to solution 2" is taken before it:

| start | J | p* | closest to solution 2, at zero | on solution 1 from zero | half periods there | zeros shared |
| :-- | --: | --: | --: | --: | --: | --: |
| solution 3 itself | 80 | −1.790×10⁻⁹ | 0.194, 5 | 7 | 8 | 14 |
| mode 1, eps +10⁻³ | 60 | −1.73986×10⁻³ | 0.142, 4 | 11 | 5 | 15 |
| mode 1, eps +10⁻³ | 80 | −1.73938×10⁻³ | 0.176, 6 | 9 | 7 | 15 |
| mode 1, eps −10⁻³ | 60 | +1.53374×10⁻³ | 0.262, 3 | 5 | 13 | 17 |
| mode 2, eps +10⁻³ | 60 | −7.690×10⁻⁴ | 0.178, 3 | 9 | 7 | 15 |
| mode 2, eps +10⁻³ | 80 | −7.652×10⁻⁴ | 0.253, 4 | 7 | 10 | 16 |
| mode 2, eps −10⁻³ | 60 | −1.18996×10⁻³ | 0.150, 1 | 3 | 15 | 17 |

- **J = 60 and 80.** p* differs by 3×10⁻⁴ of its value for mode 1 and 5×10⁻³ for mode 2. The J = 80 runs come to
  within 3×10⁻⁴ of solution 1. The J = 60 runs get no closer than 2×10⁻³ to 10⁻².
- **Solution 3 itself** is held for three zeros. Then the direction of leaving is set by the run's own errors, not by
  the data. On J = 80 the run reaches solution 1. On J = 60 (p* = −6.6×10⁻⁹) the domain gets too narrow at zero 7
  first, and its two sides never part: that bracket is no border.
- **Starts of 10⁻².** Only mode 1 with the minus sign has a border near 0: p* = +0.015419 on both domains, and it is on
  solution 1 from zero 3. For mode 1 with the plus sign and for mode 2 with either sign, the search found no change of
  side, or two sides that stay one run and differ only in how it stops. No result is claimed for them.

### The borders

A bracket is a border only when its two sides part, and grow apart, at a mode's rate
([AIM_FLOW.md](AIM_FLOW.md) shows two kinds of bracket that do not). `data/aim_three_borders.csv` has one row per
bracket.

- **25 starts from solution 3, 56 border searches.** 45 brackets have sides that part. 9 do not. 2 searches found no
  change of side. The three other rows of the runs file are the known case from solution 2.
- **Growth.** In every bracket that parts, the difference of the two sides grows at each zero until it reaches 10⁻².
- **Rate.** On solution 1, which has one growing mode of 13.31 per half period, the double-double brackets grow by:

| start | J | factor per half period | steps |
| :-- | --: | --: | --: |
| solution 3 itself | 80 | 13.40 | 9 |
| mode 1, eps +10⁻³ | 60 | 14.22 | 6 |
| mode 1, eps +10⁻³ | 80 | 13.30 | 9 |
| mode 1, eps −10⁻³ | 60 | 13.60 | 10 |
| mode 2, eps +10⁻³ | 60 | 14.06 | 9 |
| mode 2, eps +10⁻³ | 80 | 13.47 | 10 |
| mode 2, eps −10⁻³ | 60 | 13.61 | 10 |

- **Float64 brackets** are apart after 5 to 9 zeros, so they have too few zeros on solution 1 to give a rate.

### A second tuned number

The strength removes one of solution 2's three growing modes. A second number, the share q of solution 3's mode 2 in
the start, with p* found again at each q (float64, J = 60), moves the pass:

| q | closest to solution 2, at zero |
| --: | --: |
| −10⁻⁴ | 0.32, 1 |
| −4.5×10⁻⁵ | 0.21, 2 |
| −3×10⁻⁵ | 0.095, 2 |
| −2.4×10⁻⁵ | 0.044, 2 |
| −2×10⁻⁵ | 0.066, 2 |
| −10⁻⁵ of it and above | 0.105 or more |

- The best run found is at q = −2.4×10⁻⁵ to −2.5×10⁻⁵. It is next to solution 3 at zero 1 (0.004), 0.044 from solution
  2 at zero 2 and on solution 1 from zero 3. At q = −2.5×10⁻⁵, where J = 60 gives 0.045, J = 80 gives 0.047 and the
  domain of 1.2 gives 0.046. At zero 2 the two sides of these brackets differ by less than 10⁻⁷, so the pass is not an
  effect of the bisection.
- So a second number brings the run to solution 2, for one zero. It does not make it stay. That would need a third.

## Method

The collapse, the aim and the bisection are [AIM_TUNE.md](AIM_TUNE.md)'s, through `solver/matter/aim_tune.py`,
unchanged.
`solver/matter/aim_three.py` makes solution 3's data and reads the distances. The distance to a solution is the largest
difference of the field inside its past light cone, over its largest field.

**State of solution 3.** The series state (M 41, J 330) is read on the outgoing null cone that starts at a zero of
dφ/du at the center, out to the past light cone of the end point. It is not evolved, unlike the states of solutions 1
and 2: a run's own error at a zero, about 10⁻⁶, is some 200 times larger half a period later. The map from one zero to
the next returns the state to 10⁻⁸ on J = 80 and 2×10⁻⁷ on J = 60, with the period of the series to 5×10⁻⁸. The same
route gives the stored states of solutions 1 and 2 back to 7×10⁻⁷ and 10⁻⁸.

**Growing directions.** The same map on smooth functions. The fastest grows 193-fold per half period (rate 3.10). The
second grows 90 to 110-fold; its factor depends on the number of functions, its direction is good to 1.5 %. Modes 3
to 5 are not resolved. A start adds eps of one of the first two, relative to the largest field.

**Start data beyond the past light cone.** This differs from AIM_TUNE. At D = 12 a small feature far from the center
focuses into a black hole.

- The state is the series' own data, out to 1.4 times the radius of the cone. The rational continuation that
  `aim_tune.start` uses collapses early from solution 3: with its margin of 1.6 the run ends at u = 1.06 (in units of
  the cone's radius) instead of 1.22 (`data/aim_three_exterior.csv`).
- The mode is its least-squares polynomial of degree 6, off by 8×10⁻⁴ inside the cone. At degree 12 it made black holes
  at the domain's outer edge.
- p* was found in float64 on domains of 1.2 and 1.4 times the cone, and agrees (see the controls).

## The known case

AIM_TUNE's start from solution 2 (mode 2, eps 10⁻³, J = 80) gives p* = −3.333370×10⁻⁴ here, against −3.333347×10⁻⁴
in that note. The start data are made again here, and the rational continuation rounds differently on another machine
at its outer end. A float64 border from the stored start data gives the note's −3.333347×10⁻⁴.

## Controls

`python3 solver/matter/aim_three.py check` exits 0, and 1 with each of its mutations. `plot_aim_three.py --mutate=drop`,
`aim_three.py exterior --mutate=radius` and `aim_three.py border --mutate=radius` exit 1.

- **End point held 2 % early** (float64, J = 60, three starts). The runs have 2 to 4 zeros, against 14 or more tuned.
  The domain soon gets narrower than the light cones of the solutions, and no distance is defined there. The one
  run with a distance at zero 2 is 0.16 from solution 1. None shows solution 1.
- **Solutions exchanged** (`--mutate=swap`): with the distances to solutions 1 and 2 swapped, no run holds the first.
- **Data beyond the cone.** Domains of 1.2 and 1.4 times the cone give the same p* to 1.2×10⁻⁹ for solution 3 itself,
  and to 7×10⁻⁵ of its value or better for the starts of 10⁻³, except 1.7×10⁻³ for mode 2 with the plus sign. One of the
  runs on 1.2 (mode 1, plus sign) ends before its sides part.
- **Leaving solution 1.** On J = 80 the median step of the sides' difference on solution 1 is 13.34 on all three runs,
  against the mode's 13.31, within the bar of 1 %. A first estimator, a line through all zeros on solution 1, read 13.49
  on one run: it takes in the first step of the approach (14.5). On J = 60 the median reads 13.7 to 14.4.

## Not done

- J = 80 for the two starts with the minus sign in double-double. The runs were stopped to free processes for the other
  starts and the controls. Their float64 brackets are in the CSV files.
- The starts of 10⁻² other than mode 1 with the minus sign.
- The second number was scanned, not bisected, along one direction, in float64. No third number was tried.
- Modes 3 to 5 of solution 3 are not resolved, and no start adds them.
- The data beyond the cone are a choice. Two domains of one kind of data were compared.
- No mass scaling above a border, and no black hole is followed through its horizon.

## Reproduce

From the repository root, with RAW the folder `I1331-aim3-surface` of choptuik-large-d-raw2 (commit 04ecd249):

```
python3 solver/matter/aim_three.py table --refs=RAW/refs/refs3_J80.npz,RAW/refs/refs3_J60.npz --dir=RAW/runs,RAW/runs_f64,RAW/runs_f64_m12,RAW/ctrl,RAW/ctrl12,RAW/q,RAW/q12,RAW/known
python3 solver/matter/aim_three.py exterior --cone=RAW/cone/s3_zero14.txt --refs=RAW/refs/refs3_J80.npz
python3 solver/matter/plot_aim_three.py --check
python3 solver/matter/aim_three.py check
```

One run, with STATE the series state `I1326-series-low-macm3/states/s3_D12_M41_J330.txt.gz` of choptuik-large-d-raw and
REFS12 the folder `I1331-aim12-win2/refs` of choptuik-large-d-raw2:

```
python3 solver/matter/aim_three.py cone --state=STATE --D=12 --zero --out=cone/s3_zero.txt
python3 solver/matter/aim_three.py cone --state=STATE --D=12 --zero --xe=1.4 --out=cone/s3_zero14.txt
python3 solver/matter/aim_three.py refs --cone=cone/s3_zero.txt --refs12=REFS12/refs_J60.npz --J=60 --out=refs/refs3_J60.npz
python3 solver/matter/aim_three.py border --cone=cone/s3_zero14.txt --refs=refs/refs3_J60.npz --J=60 --name=s3_m1_e1e-3 --mode=1 --eps=1e-3 --width=0.012 --out=runs_f64
python3 solver/matter/aim_three.py border --cone=cone/s3_zero14.txt --refs=refs/refs3_J60.npz --J=60 --name=s3_m1_e1e-3 --mode=1 --eps=1e-3 --dd --mid=-0.0017398629039553203 --width=3e-8 --tol=1e-22 --out=runs
```

The other runs change `--J`, `--mode`, `--eps`, `--margin` and `--aim`; each `border.json` records them.
