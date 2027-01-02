# Does the center carry the rest before a reversal into the course after it (#1326)

A *reversal* is a zero of φ_u at the center, u the central proper time, and a *rest* the time from one to the next.
l = (√2 |φ_uu|)^(−1/2) at a reversal is its own length, and r(x) = l √2 |φ_u| at u = reversal + x l is its *course*.
D = 4. Everything here is *numerical evidence* from one program,
[rest_unequal.py](../solver/matter/rest_unequal.py). Graph:
[rest_unequal.svg](../solver/matter/data/rest_unequal.svg). Table:
[rest_unequal.csv](../solver/matter/data/rest_unequal.csv).

**Answer.** The center does not forget everything but the size of the reversal.

1. **A pulse in the rest before changes the course after it,** and changes it more than it changes l: ln r(3) moves by
   3.8 to 45000 times ln l over 30 pulses on solution 2.
2. **Early pulses near the center change it as the fastest growing mode does** (4.2 times ln l at 3 l). A run off the
   solution has another course. The course that solutions 3 to 6 share is a property of those solutions.
3. **The lengths do not follow the rest.** −d ln l per d rest before is between −9.8 and 0.007, never near 1. Against
   the rest in units of the earlier length, which needs no zero of T, ln l moves hundreds of times more than the rest.
4. **No pulse stops counting early.** A pulse changes the course at a point as long as its light reaches the center
   before that point.

## Why not the first peak of F

F = √2 T |φ_u| with T the proper time left, and T is set by what follows. In units of l the stored solutions 3 to 6
agree within 1.6 %, 2.6 % and 3.9 % at 1, 2 and 3 l after a reversal, and T/l there is 5.63, 6.19, 6.60, 6.77, 6.84
for solutions 2 to 6 ([solution_harmonics.csv](../solver/newmath/solution_harmonics.csv)). Without a pulse the runs
give the first peak 3.631 for solution 2.

## How

The flow is aim_tune.py's with its edge on the past light cone of the singularity, as in [REST_KICK.md](REST_KICK.md).
The base state is the state at a reversal of a run from a stored slice just ahead of it. A pulse
amp·exp(−((x − x0)/0.05)²) is added to φ on a cone of the rest before, and every number is the derivative in amp (an
imaginary amplitude). φ0 = 0 at the reversal before and 1 at this one. Two more ways in: each growing mode of the
half-period map, and the state with its edge moved, which is a rescaled solution and must change l and nothing else.

## The course, solution 2, J = 200: d ln r(x) / d ln l

| what is changed | x = −4 | −3 | −2 | −1 | 1 | 2 | 3 |
|---|---|---|---|---|---|---|---|
| fastest mode (rate 2.877) | +0.14 | +0.14 | +0.14 | +0.13 | −0.33 | −1.12 | −4.21 |
| second mode (1.761) | −0.51 | −0.54 | −0.57 | −0.55 | +1.49 | +4.56 | +14.4 |
| third mode (1.113) | +0.11 | +0.10 | +0.09 | +0.07 | −0.13 | −0.31 | −0.76 |
| pulse x0 = 0.1, φ0 = 0.25 | +0.14 | +0.14 | +0.14 | +0.13 | −0.34 | −1.15 | −4.28 |
| pulse x0 = 0.1, φ0 = 0.75 | −0.59 | −0.47 | −0.20 | +0.11 | −1.11 | −4.13 | −14.3 |
| pulse x0 = 0.5, φ0 = 0.25 | +0.36 | +0.46 | +0.67 | +1.05 | −29 | −570 | −5800 |

- The six pulses at x0 = 0.1 with φ0 below 0.6 give −4.25 to −4.36 at x = 3.
- A pulse at x0 = 0.5 hardly changes l, since only the bump's inner tail is at the center by the reversal.
- The course differences between solutions 3 to 6 are a few percent. A pulse that moves ln l by 1 % moves the course
  at 3 l by 4 % or more.

## Which pulses still count

Change of ln r(3) per unit pulse, on a scan of 36 times and five places (graph, right).

- At x0 = 0.1 the pulse is put at the center itself. It changes r(3) from the start of the rest to past the reversal,
  by 7×10⁴ at φ0 = 0.02 and about 4 at φ0 = 0.99.
- Farther out the change ends when the pulse's light reaches the center after the point: what is left is below 10⁻³ of
  the largest change of that point (the bump is cut at three widths).
- From x0 = 0.75 on, the light of no pulse of this rest arrives by 3 l after the reversal.

## Forecast

Written before the pulses, corrected when the quantity changed. Right: the course changes for most pulses (all); the
change grows from 1 to 3 l; late pulses give other ratios than early ones; the modes differ; a pulse at the center
counts until just before the point. Wrong: early pulses near the cone give the ratios of early pulses at the center
(their light has not arrived); ln l follows the rest within 20 % (forecast at 40 %).

## Not done

- The run from a stored slice of solution 2 holds for three reversals. Solution 3's does not, so it has no rest after.
- One kind of pulse: data on an outgoing cone has one free function, as in REST_KICK.md.

## Reproduce

SOL is `I1326-flow-low-mm5` of the raw data, OUT a folder for the output.

```
S=solver/matter/rest_unequal.py
python3 $S base --in=SOL/sol --sol=2 --J=200 --out=OUT      # also J 160; J 240 and 320 for solution 3
python3 $S free --in=SOL/sol --sol=2 --J=200 --out=OUT      # solution 2
python3 $S pulses --base=OUT/base_s2_J200.npz --out=OUT     # also finite and scan
python3 $S table --dir=OUT
python3 $S check                                            # --mutate=peak, rest, course, moved, agree, finite, ...
python3 $S plot --check
```
