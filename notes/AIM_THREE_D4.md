# AIM_THREE_D4: strength and aim tuned together, starting near solution 3 at D = 4 (#1331)

[AIM_THREE.md](AIM_THREE.md) found that at D = 12 a start next to solution 3 goes over to solution 1 and does not stay
near solution 2. This note asks the same in four dimensions.

## Forecast

Written at 2027-01-01 17:41 UTC, before any run that starts at solution 3. What had been run: short evolutions of the
stored slices of solutions 1, 2 and 3 to their next zero, to see where their past light cones sit in the frame of
[AIM_TUNE_D4.md](AIM_TUNE_D4.md).

| Forecast | Chance | Reason |
| :-- | --: | :-- |
| a start 10⁻³ from solution 3, tuned, goes to solution 1 in the end | 85 % | solution 1 is the only one with a single growing mode |
| it comes within 0.1 of solution 2 at some zero | 15 % | solution 2 has three growing modes and one tuned number; 0.14 at best at D = 12 |
| at most one zero is within 0.1 of solution 3 | 90 % | its fastest mode grows 4×10⁷ per half period |
| the state and map of solution 3 give the flow program's five rates within 1 % | 60 % | the frame has to be about 4.5 times wider than for solution 1 |
| the known case (solution 1, same frame) parts at 100.15 within 2 % | 80 % | the wider frame coarsens the grid near the center |

## Result

**A collapse that starts 10⁻³ from solution 3 goes over to solution 1 and does not pass solution 2.** This is numerical
evidence at D = 4, for starts along its three fastest growing modes, with either sign, tuned in the strength p alone.
The end point is refitted inside the run.

- With ε < 0 the run is on solution 1 from zero 3 (modes 1 and 2) or 4 (mode 3).
- With ε > 0 the zeros are first irregular: the gap ratios are 0.036 to 0.085, then 11 to 18 (the center slows down
  before it speeds up again), then 1.1 to 1.9. The run is on solution 1 from zero 6.
- Before it reaches solution 1, no zero is within 0.1 of solution 2 while nearer to it than to solution 3. The closest
  is 0.28 (mode 3, ε < 0, zero 1), and 0.37 to 0.38 for the others. No distance is read at zero 3 of the starts with ε >
  0 (zeros 3 and 4 for mode 2), where the domain does not reach solution 2's cone. The gap ratios there are not solution
  2's 0.0213.
- The two sides of a bracket should part by 100.15 per half period on solution 1, within 5 %. They do for 5 of the 6
  starts, one of them weakly (mode 2, ε > 0). Mode 3 with ε > 0 reads 92.

## The frame

At a zero the program of [AIM_TUNE_D4.md](AIM_TUNE_D4.md) cuts to a domain 20/√\|∂_u ∂_r φ\|. Here w times that is
kept, with `--cut` = 0.55 w, and between zeros the domain is at most w times as wide as there. The domain at a zero, in
radii of the past light cone of the solution the run is near:

| w | solution 1 | solution 2 | solution 3 |
| --: | --: | --: | --: |
| 1 | 3.16 | 1.12 | 0.34 |
| 3 | 9.47 | 3.37 | 1.02 |

- At w = 1 the domain ends inside solution 3's cone. The next zero comes at a gap 290 times smaller, so such a run
  closes long before it. AIM_TUNE_D4.md found no frame for the stored state of solution 3; a frame 3 times as wide holds
  it.
- The starts with ε < 0 give borders at w = 3.
- Most starts with ε > 0 do not. Their two sides run late on one side and collapse on the other without ever parting,
  which is where the domain closes (AIM_TUNE_D4.md, "The domain must reach past the end point"). They part at w = 6,
  and mode 3 at w = 8.
- Twice the domain between zeros alone (`--live=2`) did not help: the two sides of that run share no zero.
- The data reach `--margin` times the domain at w = 3: 2.5 or 1.75 in the main runs, 1.35 in some.

## Method

`solver/matter/aim_three_d4.py` takes the collapse, the aim and the bisection of `aim_tune_d4.py` unchanged. A start is
solution 3's state plus ε times a growing mode, ε = ±10⁻³ relative to the largest φ, and the strength 1 + p is tuned.
The file adds the state of solution 3:

- The stored series slice five before a zero of the central ∂_u φ is evolved to that zero on J = 800, with data to 2.8
  cone radii. Past 1.4 cone radii the data are a rational continuation of the slice. Continuations from the values up to
  1.3 and up to 1.4 differ by 3×10⁻⁶ at 3.
- The state is iterated no further. The discrete half-period map jumps by about its grid error, and Newton's method
  stalls there.
- The modes are eigenvectors of the map's derivative, by central differences on 32 smooth functions.

| | read | stored |
| :-- | :-- | :-- |
| Δ | 11.32462 | 11.32497 |
| three fastest rates | 3.0859, 2.1789, 1.6680 | 3.0925, 2.1906, 1.6793 |

The starts use these three modes. The fourth comes out as 1.1274 against 1.1275, and the fifth is not resolved.

`refs` checks the state. On solution 1 it fails with the period taken 0.1 % high (`--mutate=period`) and with the rates
2 % high (`--mutate=rates`).

**Solution 3 is close to solution 2 near the center.** Inside solution 2's cone their states differ by 0.011 of solution
2's largest φ, and a run on solution 1 reads 0.38 from solution 2. So a zero counts as passing solution 2 only if it is
nearer to solution 2 than to solution 3.

## The borders

A bracket is a border when its two sides part. It is judged on a grid and width on which solution 1 itself holds
solution 1 and parts at its rate. Bars: solution 1 for 2 zeros in both ends (gap ratio within 0.01 of 0.1786, state
within 0.05), and the difference of the two sides growing by 100.15 per half period, within 5 %.

| start | w | J | precision | margin | zeros shared | on solution 1 from zero, for | growth of the difference | closest to solution 2, at zero | p* |
| :-- | --: | --: | :-- | --: | --: | :-- | --: | :-- | --: |
| mode 1, ε +10⁻³ | 6 | 320 | float64 | 2.5 | 7 | 6, 2 | 98.5 | 0.38, 5 | −9.7155×10⁻⁴ |
| mode 1, ε −10⁻³ | 3 | 240 | float64 | 1.35 | 4 | 4, 1 | 100.5 (misses) | 0.37, 2 | 9.1743×10⁻⁴ |
| mode 1, ε −10⁻³ | 3 | 320 | float64 | 1.35 | 4 | 3, 2 | 102.1 | 0.37, 2 | 9.1743×10⁻⁴ |
| mode 1, ε −10⁻³ | 6 | 320 | float64 | 1.75 | 4 | 3, 2 | 97.7 | 0.37, 2 | 9.1743×10⁻⁴ |
| mode 1, ε −10⁻³ | 6 | 320 | float64 | 2.5 | 4 | 3, 2 | 103.2 | 0.38, 2 | 9.1743×10⁻⁴ |
| mode 2, ε +10⁻³ | 6 | 320 | float64 | 2.5 | 7 | 6, 2 | 92.8 (misses) | 0.38, 5 | −2.4849×10⁻⁴ |
| mode 2, ε +10⁻³ | 6 | 480 | float64 | 2.5 | 7 | 6, 2 | 97.9 | 0.37, 5 | −2.4849×10⁻⁴ |
| mode 2, ε +10⁻³ | 6 | 320 | double-double | 2.5 | 8 | 6, 2 | 93.1 (misses) | 0.38, 5 | −2.4849×10⁻⁴ |
| mode 2, ε −10⁻³ | 3 | 240 | float64 | 2.5 | 4 | 3, 2 | 99.0 | 0.37, 2 | −1.5517×10⁻⁵ |
| mode 2, ε −10⁻³ | 3 | 320 | float64 | 1.35 | 4 | 3, 2 | 98.1 | 0.37, 2 | −1.5512×10⁻⁵ |
| mode 2, ε −10⁻³ | 3 | 320 | float64 | 1.75 | 4 | 3, 2 | 99.5 | 0.37, 2 | −1.5512×10⁻⁵ |
| mode 2, ε −10⁻³ | 3 | 320 | float64 | 2.5 | 4 | 3, 2 | 99.1 | 0.37, 2 | −1.5512×10⁻⁵ |
| mode 2, ε −10⁻³ | 3 | 240 | double-double | 2.5 | 11 | 3, 9 | 100.6 | 0.37, 2 | −1.5517×10⁻⁵ |
| mode 3, ε +10⁻³ | 8 | 320 | float64 | 2.5 | 7 | 6, 2 | 87.0 (misses) | 0.38, 5 | −1.0321×10⁻⁴ |
| mode 3, ε +10⁻³ | 8 | 480 | float64 | 2.5 | 7 | 6, 2 | 92.3 (misses) | 0.38, 5 | −1.0321×10⁻⁴ |
| mode 3, ε +10⁻³ | 8 | 320 | double-double | 2.5 | 9 | 6, 2 | 92.1 (misses) | 0.38, 5 | −1.0321×10⁻⁴ |
| mode 3, ε −10⁻³ | 3 | 240 | float64 | 2.5 | 4 | 4, 1 | 101.1 (misses) | 0.28, 1 | −9.3297×10⁻⁷ |
| mode 3, ε −10⁻³ | 3 | 320 | float64 | 1.35 | 4 | 4, 1 | 100.3 (misses) | 0.28, 1 | −9.2805×10⁻⁷ |
| mode 3, ε −10⁻³ | 3 | 320 | float64 | 2.5 | 4 | 4, 1 | 100.4 (misses) | 0.28, 1 | −9.2848×10⁻⁷ |
| mode 3, ε −10⁻³ | 6 | 320 | float64 | 1.75 | 4 | 4, 1 | 98.7 (misses) | 0.28, 1 | −9.2814×10⁻⁷ |
| mode 3, ε −10⁻³ | 6 | 320 | float64 | 2.5 | 4 | 4, 1 | 99.9 (misses) | 0.28, 1 | −9.2852×10⁻⁷ |
| mode 3, ε −10⁻³ | 3 | 240 | double-double | 2.5 | 10 | 4, 7 | 100.7 | 0.28, 1 | −9.3297×10⁻⁷ |

- **Counts.** 46 border searches from the six starts. 22 brackets part on a grid and width that the known case
  passes, and 11 of them pass both bars. 4 part on J = 240 at w = 6, which is not judged. 20 never part.
- **Mode 2, ε > 0, is weak.** J = 480 reads 97.9, from steps of 83 and 112. J = 320 reads 93 in float64 and in
  double-double. One run of three meets the bar, on two steps that differ by a third.
- **Mode 3, ε > 0, misses.** J = 320 in float64 reads 87. J = 320 in double-double and J = 480 in float64 both read
  92, from steps of 82 and 102. A finer grid and more digits do not change that.
- **Mode 3, ε < 0,** holds solution 1 for one zero in float64. Double-double holds it for 7 and reads 100.7.
- **The misses are short stays.** A start with ε > 0 reaches solution 1 late and has two half periods on it.
- **The start on solution 3 itself** has p* of 3×10⁻¹⁰ to 5×10⁻⁹ where its two sides part. It holds solution 3 for one
  zero, then leaves in directions set by the numerical errors, and does not hold solution 1 within the zeros its two
  sides share.

## The known case

Solution 1's own state, and solution 1 with 10⁻³ of its growing mode, through the same code:

| start on solution 1 | w | J | p* | zeros on solution 1 | growth of the difference | judged |
| :-- | --: | --: | --: | --: | --: | :-- |
| its own state | 1 | 240 | −3.9998×10⁻¹¹ | 5 | 100.13 | not judged: the narrow frame |
| its own state | 3 | 160 | −1.9063×10⁻⁷ | 3 | 86.48 | not judged: J under 240 |
| its own state | 3 | 240 | 4.5433×10⁻⁹ | 4 | 113.46 | no border: its ends never part |
| its own state | 3 | 320 | 2.7646×10⁻¹⁰ | 5 | 100.23 | passes |
| its own state | 6 | 240 | −1.9156×10⁻⁹ | 2 | — | fails |
| its own state | 6 | 320 | 5.8045×10⁻¹⁰ | 5 | 97.64 | passes |
| its own state | 6 | 480 | −1.7412×10⁻¹⁰ | 5 | 100.22 | passes |
| its own state | 8 | 320 | 2.3975×10⁻¹⁰ | 4 | 104.57 | passes |
| its own state | 8 | 480 | −1.3230×10⁻¹⁰ | 5 | 100.27 | passes |
| plus 10⁻³ of its mode | 3 | 240 | −1.8314×10⁻³ | 5 | 100.99 | passes |
| plus 10⁻³ of its mode | 3 | 320 | −1.8314×10⁻³ | 5 | 100.11 | passes |
| plus 10⁻³ of its mode | 6 | 240 | −1.5485×10⁻³ | 0 | — | no border: its ends never part |
| plus 10⁻³ of its mode | 6 | 320 | −1.8314×10⁻³ | 5 | 97.23 | passes |

On J = 320 the wide frames read 97.2 to 104.6 per half period, and on J = 480 100.2 to 100.3.

## Controls

| control | result |
| :-- | :-- |
| the horizon test's sign turned (`--mutate=horizon`) | no border |
| data to 2.5 and to 1.75 domains, 3 borders | p* agrees to 4×10⁻⁴ of its value |
| J = 320 and J = 240, 3 borders | p* agrees to 5×10⁻³ |
| `check --mutate=known`, `rate`, `swap`, `margin`, `false` | each exits 1 with more misses than as committed |
| `refs` on solution 1, `--mutate=period`, `rates` | pass as it is, each mutation fails |

p* moves with the direction of the added mode. A first set used the modes of a state read from data to 1.4 cone radii,
which differ by up to 1.6×10⁻², and its p* differ by about 4 %. No number here comes from it.

**Rules set after the first runs.** Four rules of `check` were set after the first tables had been read:

- a grid and width are judged only where solution 1 itself passes;
- the known case, like the starts, is read only from brackets whose sides part;
- in float64 a step of the difference counts only from 10⁻⁸ on, because below 3×10⁻⁹ it also falls, which a growing mode
  cannot do (with 10⁻¹² the known case on J = 320, w = 3, read 94.1 although its two steps above 10⁻⁸ read 100.2 and
  100.1);
- a start is answered by one border that passes, and the table above shows every judged one.

The floor of 10⁻⁸ changes no rate of a start from solution 3.

## Score of the forecast

| forecast | chance | result |
| :-- | --: | :-- |
| goes to solution 1 in the end | 85 % | 6 of 6 starts reach it |
| within 0.1 of solution 2 at some zero | 15 % | did not happen |
| at most one zero within 0.1 of solution 3 | 90 % | met: no zero of a moved start is |
| five rates within 1 % | 60 % | missed: four within 0.7 %, the fifth not resolved |
| known case parts at 100.15 within 2 % | 80 % | met at w = 3 (within 0.9 %). At w = 6 and 8 missed on J = 320 (97.2 to 104.6), met on J = 480 |

## Not done

- The rate of mode 3 with ε > 0 is not within the bar, and mode 2 with ε > 0 meets it on one grid only.
- Only ε = 10⁻³, and only the three fastest modes.
- The state of solution 3 is the evolved slice, not a fixed point of the discrete map.
- No second program checks any border.
- What the runs on the two sides of a border collapse or disperse to was not followed, and no mass scaling was measured.

## Reproduce

Runs, logs and reference states are in the folder `I1331-aim3d4-surface` of choptuik-large-d-raw2. From the repository
root, with RAW that folder:

    git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
    python3 solver/matter/aim_three_d4.py table --refs=RAW/refs/refs_w3_J480.npz --dir=RAW/runs
    python3 solver/matter/aim_three_d4.py check
    python3 solver/matter/plot_aim_three_d4.py --check

`check` exits 1 with one miss, mode 3 with ε > 0. The state and one border are made by the commands below, with SOL the
folder `I1326-flow-low-mm5/sol` of choptuik-large-d-raw and REFS12 the folder `I1331-aim4-win2/refs` of raw2. The other
runs change `--mode`, `--eps`, `--J`, `--margin` and `--cut`. Each `border.json` records them.

    python3 solver/matter/aim_three_d4.py refs --in=SOL --refs12=REFS12/refs_J240.npz --out=refs/refs_w3_J480.npz --w=3 --J=480 --Jstate=800 --procs=6
    python3 solver/matter/aim_three_d4.py border --refs=refs/refs_w3_J480.npz --name=s3_m2m_J320_g2.5 --sol=3 --mode=2 --eps=-1e-3 --J=320 --margin=2.5 --cut=1.65 --mid=0 --width=1e-3 --out=runs
    python3 solver/matter/aim_three_d4.py border --refs=refs/refs_w3_J480.npz --name=dd_s3_m2m_J240_g2.5 --sol=3 --mode=2 --eps=-1e-3 --J=240 --margin=2.5 --cut=1.65 --dd --mid=-1.5516742325416995e-05 --width=1e-13 --tol=1e-28 --out=runs

The runs need numpy and scipy 1.18, and multidouble and gmpy2 for `--dd`. No script needs an 80-bit long double.

![distance to solutions 1, 2 and 3 at every zero](../solver/matter/data/aim_three_d4.svg)
