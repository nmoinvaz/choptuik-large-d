# AIM_TUNE_D4: strength tuned and end point refitted, starting near solution 2 at D = 4 (#1331)

## Forecast

Written at 2027-01-01 10:26 UTC, before any run on a border at D = 4. What had been run: the D = 12 borders of
[AIM_TUNE.md](AIM_TUNE.md), and nothing at D = 4. Earlier runs at D = 4, with the end point held or tuned outside the
run, never showed solution 1 after solution 2 ([CASCADE.md](CASCADE.md), [CASCADE_DD.md](CASCADE_DD.md)).

**Claim.** With the strength tuned and the end point refitted at every central zero, a start next to solution 2 at D = 4
goes over to solution 1. On it:

| quantity | forecast |
| :-- | :-- |
| zeros of the central d phi/du, spaced in ln(T − u) by | 1.7227262 (gap ratio 0.17858) |
| largest 2m/r in a half period | 0.53 |
| the two ends of the border separate by, per half period | 100.2 |

**How much double-double can show.** It holds about 32 digits and each half period costs 2. The grid's operators lose
about 5 digits. So 12 zeros shared by both ends, and 10 to 14 would not surprise me. Of these, 0 or 1 are near solution
2, whose fastest mode grows by 65,000 per half period. The approach to solution 1 takes a few more, since its slowest
decaying mode falls by 0.21 per half period. That leaves 8 to 10 zeros on solution 1.

**What would refute it.** All of the following on a border that both ends share for 8 zeros or more, on two grids, with
the known case (a start on solution 1) holding solution 1 through the same code:

- no stretch of 3 or more half periods with gap ratio within 0.01 of 0.1786 and profile within 0.1 of solution 1; or
- such a stretch, but the two ends separate on it by a factor that is not 100.2 within 2 %.

A run that shares fewer zeros, or a known case that fails, decides nothing.

## Result

Seven starts, and all seven pass. Three of them pass on J = 320 only: mode 2 with ε = +10⁻⁵, mode 3 with ε = +10⁻⁴ and
the start with no mode added. Mode 3 with ε = +10⁻⁴ needs cuts four times as wide, and holds solution 1 for the least,
3 half periods.

A collapse started next to solution 2 at D = 4 goes over to solution 1 once its strength is tuned and the scale is refit
at every central zero. It does so with either sign of the added mode, and with none. For ε > 0 the computed domain has
to reach past the run's end point.

## Method

`solver/matter/aim_tune_d4.py` is `aim_tune.py` with the constants of D = 4. D = 4 needed four changes. Each was found
by a run that failed without it.

| change | why |
| :-- | :-- |
| the domain at a zero is 20/√\|∂_u ∂_r φ\| at the center; between zeros it is at most 24/Q | the gaps shrink 5.6 times per half period in solution 1 and 47 times in solution 2, so no fixed multiple of the last gap fits both |
| a zero counts down to 0.002 of the last gap (D = 12: 0.08) | solution 2's ratio is 0.021: at 0.08 its second zero was dropped, and with it every later one |
| only a horizon counts as collapse | a run whose edge reaches the center with 2m/r between 0.01 and 0.8 is not yet decided |
| a held-end run ends at T − u = 10⁻¹¹ T (D = 12: 10⁻⁶ T) | at 10⁻⁶ T it stops at the sixth zero |

The references are states at a zero in that frame. Solution 1's is a fixed point of the half-period map. Solution 2's
is read from the stored data and is not iterated. At J = 240 they give:

| | Δ | stored | growth rates | stored |
| :-- | :-- | :-- | :-- | :-- |
| solution 1 | 3.4454623 | 3.4454524 | 2.67407 | 2.6741 |
| solution 2 | 7.6963078 | 7.6963085 | 2.87745, 1.76141, 1.11300 | 2.8774, 1.7614, 1.1130 |

A start is solution 2's state plus ε times one of its growing modes, ε relative to the largest φ. The strength 1 + p
multiplies it. Mode 2 grows by 878 per half period and mode 3 by 72. The runs named n_ have ε < 0, those named p_ have
ε > 0, and n_e0 has no mode added. `--cut=1.1` makes the domain at every cut twice as wide as the table above says.

Two rules apply only to the controls, which hold the end time fixed. Such a run ends at T − u = 10⁻¹¹ T, and one
whose field blows up before that counts as a collapse.

D = 12 keeps its limit of 0.08. At 0.002 there, 43 of the 50 run ends give the same zeros bit for bit. Of the other
seven, one differs after the zeros its two ends share. Six are held-end controls, which still show no stretch on
solution 1.

## The known case

Solution 1's own state, tuned the same way, stays on solution 1 for 12 half periods on J = 160 and on J = 240, both as
it is and with 10⁻³ of its growing mode added. The gap ratio is 0.1786, and the two ends separate by 100.04 to 100.16
per half period. Without the added mode the tuned strength is p = 4 × 10⁻⁹ on J = 160 and −2 × 10⁻¹⁵ on J = 240, as it
should be for a start that is already on the border.

## The borders

Bars: the two ends share 8 zeros; solution 1 for 3 half periods in a row (gap ratio within 0.01 of 0.1786, profile
within 0.1); the ends' difference grows by 100.15 per half period, within 2 %.

| start | grid | half periods on solution 1 | gap ratio | growth of the difference |
| :-- | :-- | :-- | :-- | :-- |
| mode 2, ε = −10⁻⁵ | 160 | 7 | 0.1787 | 99.85 |
| mode 2, ε = −10⁻⁵ | 240 | 7 | 0.1786 | 100.17 |
| mode 2, ε = −10⁻³ | 160 | 7 | 0.1785 | 100.14 |
| mode 2, ε = −10⁻³ | 240 | 7 | 0.1786 | 100.16 |
| mode 2, ε = −10⁻³, wider domain | 240 | 7 | 0.1786 | 100.13 |
| mode 3, ε = −10⁻⁴ | 160 | 6 | 0.1785 | 101.23 |
| mode 3, ε = −10⁻⁴ | 240 | 6 | 0.1789 | 100.54 |
| mode 2, ε = +10⁻³, wider domain | 240 | 7 | 0.1786 | 100.09 |
| mode 2, ε = +10⁻⁵, wider domain | 320 | 7 | 0.1781 | 100.49 |
| mode 3, ε = +10⁻⁴, wider domain, cuts four times as wide | 320 | 3 | 0.1793 | 100.13 |
| no mode added, wider domain | 320 | 4 | 0.1796 | 100.21 |
| on solution 1, ε = 0 | 160, 240 | 12 | 0.1786 | 100.04, 100.15 |
| next to solution 1, ε = 10⁻³ | 160, 240 | 12 | 0.1786 | 100.08, 100.16 |

Largest 2m/r on solution 1 is 0.533 in every row. With a mode added, a start stays near solution 2 for at most one zero.

**No mode added.** Solution 2 times 1 + p is the start that stays on solution 2 longest: its gap ratios are 0.021, 0.021
and 0.018 at zeros 2 to 4 on all three grids. On J = 320, with the wider domain, p = −3.8 × 10⁻¹⁰. The ratios go on as
0.104, 0.150, 0.183, 0.180, 0.179 and 0.179, the distance to solution 1 falls to 3 × 10⁻⁴, and the ends separate by
100.21 per half period. Its bisection was carried to a width of 7 × 10⁻³² in p, near what double-double resolves, for
10 shared zeros.

Two coarser runs on the narrow domain miss the bar of three half periods in a row. The runs table names the J = 320 run
for both in `superseded_by`. J = 320 also has the wider domain, so which of the two changes settled it is not known.

- J = 160, p = −4.2 × 10⁻¹⁰. The ratios go on as 0.092, 0.200, 0.162, 0.158, 0.179 and 0.183. The ratio still swings by
  0.02 where the shared zeros end. The ends separate by 102.3 per half period.
- J = 240, p = −3.8 × 10⁻¹⁰. The ratios go on as 0.087, 0.017, 1.29, 8.09, 0.176 and 0.239. The sixth and seventh
  zeros barely move the scale at the center: an extra pair of zeros inside one half period.

**Missed.**

- ε = +10⁻⁵ of mode 2, J = 240, wider domain. It reaches solution 1 at zeros 4 to 6, 10 and 13, but zeros 7 to 9 are
  disturbed (gap ratios 0.01, 2.3 and 7.8), so only one half period in a row passes and the ends separate by 78. The
  runs table names the J = 320 run of the same start in `superseded_by`, and the check prints the J = 240 run without
  judging it. On J = 320 the same start has no extra zeros and passes: the disturbance was resolution.
- ε = +10⁻³ of mode 2, J = 160, wider domain. Its 12 shared zeros are on solution 1, but the ends separate by 108. The
  wider domain is under-resolved on J = 160, where its three other runs came out as noise. The J = 240 run takes its
  place in the table.
- ε = +10⁻⁴ of mode 3 with cuts twice as wide: a false split (below).

## Score of the forecast

| forecast | result |
| :-- | :-- |
| gap ratio 0.1786 | met: 0.1781 to 0.1796 |
| largest 2m/r 0.53 | met: 0.533 |
| the ends separate by 100.2 per half period | met: 99.85 to 101.23 |
| 12 zeros shared by both ends, 10 to 14 | met: 10 to 13 |
| 0 or 1 zeros near solution 2 | met; 2 with no mode added |
| 8 to 10 zeros on solution 1 | missed: 3 to 7 by the bar |

Neither refutation fired. The forecast did not say which sign of ε it meant.

## The domain must reach past the end point

The initial data end on an ingoing light ray. Where that ray reaches the center, the computation ends. A border is
clean when a run a little above it forms a horizon, and one a little below disperses, before then.

A first round missed this and reported that +ε has no echoing border. It was wrong. Those runs stopped with 2m/r
between 0.01 and 0.8, a state this code calls late, and the bisection split late runs from horizons. That is not a
border between collapse and dispersal: as the strength rises, the last 2m/r climbs smoothly from 0.0007 to 0.8
(0.017, 0.20, 0.42, 0.61, 0.76 on the way). The horizon only forms where the domain ends.

With +ε the run's end point is later than solution 2's, and the data inside solution 2's light cone do not reach it.
Two changes are needed, and either one alone leaves the false split: data to 1.75 light cones (`--margin=1.75`), and
cuts twice as wide (`--cut=1.1`).

Wider cuts cost resolution. On J = 160 the starts that stay on solution 2 for longer come out as noise there, and one of
them still has extra zeros on J = 240. The start with −ε, run both ways on J = 240, gives the same gap ratios.

So a border whose lower end is late and whose upper end is a horizon says only that the domain is too small.

## What a false split looks like

Mode 3 with ε = +10⁻⁴ first gave a split that no cut of the usual width could turn into a border. Its two signs:

- **Both sides end at the same u**, to 5 × 10⁻⁹, one late with 2m/r 0.7998 and one a horizon at 0.8000.
- **The states never part at a rate.** They differ by 3 × 10⁻⁹ to 4 × 10⁻⁶ over five zeros: noise of the step choice.
  The two sides of a border differ by about 100 times more at each zero, solution 1's rate.

Initial data past 1.77 light cones did not help, since every such run ends at the same time: the cuts between zeros set
it, not the data. Cuts four times as wide give a border, on J = 320 in float64: one side disperses with 2m/r 0.0000, the
other forms a horizon, and the states differ by 2.6 × 10⁻⁶, 3.0 × 10⁻⁴ and 3.0 × 10⁻² at zeros 5 to 7. `split` tells
the two apart, exit 1 and exit 0, with REFS the reference states of the raw data:

    python3 solver/matter/aim_tune_d4.py split --refs=REFS/refs_J240.npz --J=320 --mode=3 --eps=1e-4 --margin=1.75 --cut=1.1 --p=-1.499417084938061e-08,-1.499417084938059e-08
    python3 solver/matter/aim_tune_d4.py split --refs=REFS/refs_J240.npz --J=320 --mode=3 --eps=1e-4 --margin=1.75 --cut=2.2 --p=-1.4996412944778825e-08,-1.4996412944778822e-08

In double-double that border passes. Its ends share 12 zeros and separate by 100.13 per half period. The run is near
solution 1 from zero 5, with gap ratios 0.168, 0.181, 0.170, 0.198 at zeros 6 to 9. Only zeros 10 to 12 are within 0.01
of 0.1786, so it passes with the 3 half periods that the bar asks for and no more. It rests on one grid.

## D = 12 with the other sign

The D = 12 tables of [AIM_TUNE.md](AIM_TUNE.md) hold starts with +ε only. With ε = −10⁻³, on J = 60, solution 2 also
goes to solution 1:

| mode | initial data to | on solution 1 | gap ratio (solution 1: 0.303) |
| :-- | :-- | :-- | :-- |
| 2 | 1.6 light cones, as before | zeros 4 to 18 | 0.298 to 0.303 |
| 1 | 2.2 light cones | zeros 12 to 17 | 0.295 to 0.305 |

Mode 1 on the usual data ends in the same false split as above, after eight zeros.

## Controls

The start ε = −10⁻³ of mode 2 on J = 160, its strength tuned with the end time held at T instead of refit:

| end time held at | zeros the two ends share | what they show |
| :-- | :-- | :-- |
| the refit runs' T | 11 | solution 1 at zeros 5 to 10, then lost |
| 0.1 % later | 5 | no three zeros in a row on solution 1 |
| 0.1 % earlier | 2 | no zeros on solution 1 |

Held at the right T, the run leaves solution 1 where T − u reaches 7 × 10⁻⁹. That is the difference between the end
times of the two frames, which cut the grid differently.

With the horizon test's sign turned there is no border. The check also fails, as it must, with solution 2's profile in
place of solution 1's, with the growth rate 5 % high, with the known case's strength moved by 10⁻⁴, and with the runs
that stand for replaced ones taken away.

## Second program

`solver/matter/aim_tune_d4_referee.py` takes the state at one zero and evolves it to the next with
`family_referee.py`'s own program: another field variable, another gauge and another grid. It does this for ten zeros
of the run n_m2e3_J160. At its finest grid the time to the next zero agrees to 1.3 × 10⁻⁵ and the profile to
1.2 × 10⁻⁴, and both improve with resolution. With the source term raised by 0.1 % all ten steps fail.

This checks the field equations along the run. It does not tune a border of its own.

## Not done

- Mode 3 with ε = +10⁻⁴ has its border on J = 320 only, with cuts four times as wide. No second grid or width confirms
  it.
- The start with no mode added passes on J = 320 only, and no run separates the grid from the domain for it.
- A start next to solution 3 is not solved. The stored state fits no frame of this method, and the runs tried had the
  narrow domain, so they are not a test of solution 3.
- What the runs past the border collapse or disperse to was not identified.
- The second program checks one run's field equations along the way. No second program tuned a border.

## Forecast for the two starts that are left

Written at 2027-01-01 18:56 UTC, before any new run. Data to 1.75 light cones and `--cut=1.1` unless said.

**No mode added, J = 320.** Holding solution 2 for four zeros needs no more than the stored state has. The strength
tunes the fastest mode. The other two grow by 878 and 72 per half period, so three half periods need the second under
about 10⁻⁷, which is the size of the stored state's error. Forecast: zeros 1 to 4 on solution 2 again; the extra pair of
zeros of J = 240 is gone; then the J = 160 run's approach, gap ratios near 0.09, 0.20, 0.16, 0.16, 0.18, 0.18; 10 zeros
shared. Three half periods within 0.01 at zeros 8 to 10 would pass, by a small margin. I give a pass an even chance.

**Mode 3, ε = +10⁻⁴.** The stored split looks false: on J = 320 with cuts twice as wide, the last 2m/r climbs smoothly
from 0.009 to 0.80 across 2.4 × 10⁻¹² in p, and the horizon appears where the domain ends. So the two sides do not part
at a mode's rate. Forecast: the split moves in p when the horizon threshold goes from 0.8 to 0.9, and the split of the
mode 2 start does not. The data reach 1.77 light cones, so a true border needs data continued past that. Forecast: with
data to 2.5 light cones, leveled off past 1.77, a split appears whose two sides end before the domain does, and on
J = 320 in double-double it holds solution 1 for 3 half periods or more. I give that two chances in three.

**Mode 3 in double-double, written at 19:40 UTC.** In float64 the data's width turned out not to matter: every run ends
at the same time, set by the cuts, so the forecast of data to 2.5 light cones is missed. With cuts four times as wide
(`--cut=2.2`) a split appears whose lower side disperses and whose upper side forms a horizon, at p = −1.4996 × 10⁻⁸ on
J = 320. Forecast for J = 320 in double-double: 10 zeros shared, and after the disturbed zeros 3 to 5 solution 1 from
zero 6 for 3 to 5 half periods, the ends separating by 100.15 within 2 %. I give a pass 0.6: cuts this wide may leave J
= 320 too coarse, and then the growth factor shows it.

**Scores for mode 3.**

| forecast | result |
| :-- | :-- |
| the split moves with the horizon threshold, mode 2's does not | missed: the test does not tell the two apart |
| data to 2.5 light cones give a border | missed: the cuts set the end time, not the data |
| 10 zeros shared | met: 12 |
| solution 1 from zero 6 for 3 to 5 half periods | half met: 3 half periods, from zero 10 |
| the ends separate by 100.15 within 2 % | met: 100.13 |
| a pass, at 0.6 | it passed |

**Scores for no mode added.**

| forecast | result |
| :-- | :-- |
| zeros 1 to 4 on solution 2 again | met |
| the extra pair of zeros of J = 240 is gone | met |
| then gap ratios near 0.09, 0.20, 0.16, 0.16, 0.18, 0.18 | missed: 0.10, 0.15, 0.18, then on solution 1 two zeros sooner |
| 10 zeros shared | met: 10 |
| three half periods within 0.01, a pass at an even chance | passed, with 4, at zeros 7 to 10 |

## Reproduce

Runs, logs and reference states are in the folder `I1331-aim4-win2` of choptuik-large-d-raw2. Its README gives the
commands (commit 6da4419). The stored CSV files come from, with RAW that folder:

    git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
    python3 solver/matter/aim_tune_d4.py table --dir=RAW/runs --refs=RAW/refs/refs_J240.npz,RAW/refs/refs_J160.npz --field=n_m2e3_J160
    python3 solver/matter/aim_tune_d4.py check
    python3 solver/matter/plot_aim_tune_d4.py --check
    python3 solver/matter/aim_tune_d4_referee.py RAW/runs/n_m2e3_J160/lo.npz --from=1 --to=10 --out=solver/matter/data/aim_tune_d4_referee.csv

The J = 320 runs of mode 3 with +ε and of the start with no mode added were made with `scripts/msect.py` of that folder,
which runs the next levels of the same bisection side by side. It was restarted from the bracket it had reached, so each
`border.json` there lists the last part of the steps.

The runs need numpy and scipy 1.18, and multidouble and gmpy2 for `--dd`. No script needs an 80-bit long double.
