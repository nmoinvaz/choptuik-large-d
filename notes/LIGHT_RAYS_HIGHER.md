# Where do the light rings of solutions 2, 3 and 4 end? (#1335)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). n = D −
2, k the number of the solution, Δ the echo period. Rings, rays and their return map are those of
[LIGHT_RAYS.md](LIGHT_RAYS.md). Code [light_rays_higher.py](../solver/newmath/light_rays_higher.py), tables
`solver/newmath/light_rays_higher*.csv`.

**Verdict (*numerical evidence*, two programs, two start grids).** The ring pair of solution 2 ends between D = 3.73125
(two rings) and D = 3.83125 (none). That of solution 3 ends between D = 3.85 and D = 3.90. Solutions 2 and 3 have no
ring at any scanned D above, up to 5.93 and 8.5. Solution 4 has no ring at any of the 22 D from 5 to 16 that we scanned,
and solution 6 has none at D = 7.4. The rings of solution 1 end at D = 3.4627 and those of solution 2 at D = 3.7412
([RING_END.md](RING_END.md)). Rays started near solution 1's ring still circle at D = 3.45 and leave from D = 3.475 up
([LIGHT_MOVIE.md](LIGHT_MOVIE.md)). The most turns of
a ray by D do not fall together, in D or in k/(D−2) (section 3): the spread over solutions 1 to 4 at the same turns is
38.9 % in D and 63.5 % in k/(D−2) (medians), so D is the closer, and neither is a collapse.

| k | last D with a ring | first D scanned with none | k/(D−2) there | x_cone there |
|---|---|---|---|---|
| 1 | 3.3 | 3.5 | 0.7692, 0.6667 | 0.3620, 0.3745 |
| 2 | 3.73125 | 3.83125 | 1.1552, 1.0922 | 0.6642, 0.6632 |
| 3 | 3.85 | 3.9 | 1.6216, 1.5789 | 0.7704, 0.7695 |
| 4 | no ring | 5 (lowest D scanned) | 1.3333 | not in `cone_law_J.csv` |
| 6 | no ring | 7.4 (only D scanned) | 1.1111 | not in `cone_law_J.csv` |

*Written by `light_rays_higher.py table` to `light_rays_higher.csv`; the rows of every scan are in
`light_rays_higher_rings.csv`. "Last D with a ring" is the largest scanned D that has a ring, "first D with none" the
next scanned D above it. Solution 3 has one scanned D inside, 3.55, where no ring was found (a hole: a Newton scan can
miss a ring, so it is not a proof of none).*

The ends are closer in D than in k/(D−2): the three intervals sit at D = 3.3–3.5, 3.73–3.83 and 3.85–3.9, and their
midpoints (3.4, 3.78, 3.875) differ by 13 % of their mean. k/(D−2) goes from 0.67–0.77 to 1.58–1.62, more than a factor
of 2. x_cone is not constant either, 0.37 for solution 1 and 0.66–0.77 for 2 and 3. Three intervals decide little: they
do not tell a constant D from a slow function of k, and solution 4 has no solved D below 5 to test "every solution ends
near D = 3.9".

**The earlier forecast was wrong.** It put the onsets at D = 4.8–5.0 (solution 2), 6.2–6.5 (3) and 7.6–8.0 (4). It kept
k/(D−2) at the end at the 0.667–0.714 of solution 1. The scans find none there: solution 2 has no ring at D = 4.53,
4.83, 4.93, 5.03 or 5.53, which the forecast said would fail it.

## 1. How the samples are made

- Solutions 2 to 4 come from `.rts` states (the RT gauge: a = α = ρ/μ, c = 1, time μt). `light_rays_higher.py sample`
  writes them in the frame of `light_rays.py` (a and c = α/a on Chebyshev nodes in u = 1 − 2x² and equal steps of τ over
  an echo, even harmonics only). The slope check of the sample, d a/d x of the interpolant against the solver's, is
  below 0.005 for every state (largest 2.5×10⁻³ for solution 3, 8.9×10⁻⁵ for solution 1).
- Solution 4 below D = 7 and solution 6 come from the states of the log-radius solver
  (`solver/inner_conv/log_colloc.py`, `log_chain.py`). `light_rays_higher.py samplelog` reads their lines and puts them
  in the same frame: the cone is moved to x = 1 by x = x_hp·x_h(θ), the time by θ_hp = θ − ω ln x_h(θ), and c_hp =
  c/(x_h − dx_h/dτ). The slope check there compares with d a/d x from the solver's own d E/d u. Two choices matter:
  - the columns of the sample are twice the number of lines (`--over=2`, the default), read by trigonometric
    interpolation in θ. The first sample at D = 7 with one column per line missed by 0.073 in our first run, and
    2.2×10⁻⁴ with two; a rerun of the slope check now reads 1.9×10⁻⁸ with either, so that number is not reproduced and
    the choice is kept as a precaution, not a measured need;
  - 160 nodes in x resolve a only for D ≥ 6. At D = 5.39 the Chebyshev coefficients of a in x fall by a factor of 10 per
    about 40 degrees and the slope check reads 6.5 with 160 nodes, 0.033 with 320, 4.9×10⁻⁷ with 640. All S4 samples
    below D = 6 use 640 nodes (`--Nq=640`): slope check 2.2×10⁻⁹ to 5.0×10⁻⁵.

## 2. Solution 4 below D = 7 and solution 6 (*numerical evidence*)

26 × 21 Newton starts on each sample (`light_rays_higher.py rings`), the same start grid as the other solutions. No
closed ray of the return map over Δ/2 at any of the ten samples (two are at D = 6):

| D | 5 | 5.08 | 5.18 | 5.28 | 5.39 | 5.5 | 5.62 | 5.75 | 6 |
|---|---|---|---|---|---|---|---|---|---|
| rings | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| slope check | 5.0e-05 | 4.2e-06 | 2.0e-06 | 7.7e-08 | 4.9e-07 | 9.6e-09 | 9.2e-09 | 2.6e-09 | 2.2e-09 |

Solution 6 at D = 7.4 (states of 181 modes, ten pieces): no ring, slope check 1.2×10⁻⁴.

## 3. Most turns of a ray against D (*numerical evidence*)

`light_rays_check.py turns` gives the most turns a ray makes in one half echo, `level_7` of its nested grid, which
jitters by about 1e-3 (its bar is 0.01). Solution 4 below D = 7 and solution 6 use the log-radius samples of section 1,
solution 4 from D = 7 on and solutions 2 and 3 the RT samples, solution 1 `light_rays_turns.csv`. Most turns of solution
4 on the log samples, `light_rays_higher_turns.csv`:

| D | 5 | 5.08 | 5.18 | 5.28 | 5.39 | 5.5 | 5.62 | 5.75 | 6 | 7 (log) | 7 (RT) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| turns | 2.4056 | 2.2947 | 2.1553 | 2.0394 | 1.9260 | 1.8256 | 1.7290 | 1.6369 | 1.4892 | 1.1279 | 1.1239 |

Solution 6 at D = 7.4: 1.3857 turns. At D = 7 the two formats of solution 4 differ by 4×10⁻³, which is the jitter of the
levels, not a measured difference of the rays (the polish check is not finished).

`light_rays_higher_collapse.py` takes each solution's falling branch, reads the D at which it crosses each level of
turns (steps of 0.05, 30 levels from 0.95 to 2.40, which solutions 1 to 4 all cover), and gives the spread (largest −
smallest) / mean of those D and of k/(D−2). Rows at four levels, from `light_rays_higher_collapse.csv`:

| turns | D of 1 | D of 2 | D of 3 | D of 4 | spread in D | spread in k/(D−2) |
|---|---|---|---|---|---|---|
| 2.00 | 3.766 | 4.305 | 4.838 | 5.318 | 0.341 | 0.692 |
| 1.50 | 3.928 | 4.674 | 5.368 | 5.982 | 0.412 | 0.615 |
| 1.20 | 4.297 | 5.102 | 5.960 | 6.792 | 0.450 | 0.598 |
| 1.00 | 4.648 | 5.602 | 6.650 | 7.606 | 0.483 | 0.586 |

Over the 30 levels the spread in D has median 0.389 and largest 0.502; that in k/(D−2) median 0.635 and largest 0.747.
Each is a spread over solutions of the crossing at one level (not an error bar). Solution 6, which has one point,
reaches 1.386 turns at D = 7.4; solutions 1 to 4 reach it at D = 3.991, 4.808, 5.556, 6.283, so the spread of the five
is 0.608 in D and 0.742 in k/(D−2).

**The lines fall together in neither.** In D they are 30–50 % apart, in k/(D−2) 57–75 %. The spread in D is smaller at
higher turns (0.30 at 2.40) and larger at lower. The planted check of the script (`--selftest`: curves that collapse
exactly in D, then in k/(D−2)) gives 0 in the own coordinate and above 1.3 in the other, exit 0; its `--mutate=swap`
exits 1.

The ring ends agree better in D (13 %) than the most-turns curves do (39 %). So the place where a ring pair appears is
not the place where the most turns reach a fixed value. One reading that is not a collapse: the D at fixed turns grows
with k by about 0.8 per step (D−2 = 1.99, 2.81, 3.56, 4.28, 5.40 for k = 1, 2, 3, 4, 6 at 1.386 turns), and
(D−2)/√k is 1.99, 1.99, 2.05, 2.14, 2.20 there. Its spread over the 30 levels is a median 0.086 (column
`spread_Dm2_over_sqrt_k_post_hoc`). That form was chosen after seeing the data, so it is *conjecture*, not a finding.

The comparison of the largest 2m/r^(n−1) and the smallest α/a at the center against D was to be made only if the lines
fell together in D. They do not, so it is not made.

## 4. Which solutions trap light at D = 4, 5 and 6 (*numerical evidence*)

`light_rays_check.py caught` starts 4000 rays inside the cone and counts those still inside after 1, 2, 3, 5, … 60 half
echoes (`light_rays_higher_caught.csv`; solution 1 from `light_rays_caught.csv`). A ray that stays for 60 half echoes
would be trapped by a ring or a nearby orbit. Rays inside after 1, 2 and 3 half echoes:

| solution | D | after 1 | after 2 | after 3 |
|---|---|---|---|---|
| 1 | 4 | 579 | 65 | 0 |
| 1 | 5 | 296 | 9 | 0 |
| 2 | 4.13125 | 219 | 0 | 0 |
| 2 | 5.03125 | 215 | 0 | 0 |
| 2 | 5.93125 | 246 | 0 | 0 |
| 3 | 4 | 274 | 7 | 0 |
| 3 | 5 | 274 | 0 | 0 |
| 3 | 6 | 309 | 0 | 0 |
| 4 | 5 | 324 | 38 | 0 |
| 4 | 6 | 215 | 19 | 0 |

**No solution traps light at D = 4, 5 or 6**: no ray of the 4000 is inside after 3 half echoes, in any state. Solution
2's grid is D = 3.93125 + 0.1 m, so D = 4, 5 and 6 stand for 4.13125, 5.03125 and 5.93125 there (3.3 %, 0.6 % and 1.2 %
off). Solution 1 at D = 6 has no stored row and was not run. Solution 4 keeps more rays at the second half echo (38 at D
= 5) than solutions 2 and 3, which is the order of their most turns (2.41 for solution 4 at D = 5, 1.81 for solution 3).

## 5. The figure

[light_rays_higher.svg](../solver/newmath/light_rays_higher.svg) (made by `plot_light_rings_higher.py`) shows three rays
through each of solutions 1 to 4 at D = 5 (5.03125 for solution 2), where the rings are found, and the most turns of a
ray against D and against k/(D−2), one line and one color per solution (solution 6 is one dot). The ring panel is
drawn from `light_rays_higher_rings.csv` and `light_rays_rings.csv`, the lines from `light_rays_higher_turns.csv` and
`light_rays_turns.csv`. `plot_light_rings_higher.py --check` reads the SVG back and exits 0 (220 dots, smallest 8 px, 49
ring dots, 150 turn dots, five colors); with `--mutate=small` (3 px dots) it exits 1.

## 6. Checks and what is not done

| check | result |
|---|---|
| `light_rays_higher_collapse.py --selftest` | exit 0; with `--mutate=swap` exit 1 |
| `plot_light_rings_higher.py --check` | exit 0; plot made with `--mutate=small`, exit 1 |
| `light_rays_higher.py samplelog` on solution 4 D = 6 | exit 0, slope miss 2.0×10⁻⁴; with `--mutate=nq` (an eighth of the nodes) exit 1, miss 143 |
| `light_rays_higher.py polish` on solution 4 D = 16 (`s4_16_nq160`) | exit 0, spread 9.8×10⁻⁹; with `--mutate=step` (steps 25, 50, 100) exit 1, spread 9.8×10⁻⁴ against the bar 2×10⁻⁴ |
| `polish` on solution 4 D = 7, RT sample | FAIL, levels 1.12051, 1.12137, 1.12094 at 200, 400, 800 steps, spread 8.5×10⁻⁴ |

Not done:
- The log sampler was to be tested against the RT sample of solution 4 at D = 7 to 10⁻⁴ in the rays. It is not: the RT
  polish fails its bar, and the polish on the log sample did not finish (one `turns` evaluation takes 33 s there, 13×
  the RT sample's, and a polish needs more than 800). What exists is the levels, 1.1279 (log) against 1.1239 (RT).
- No state was rerun with a second harmonic count (`sample --harm=K`) or a second node count in x (160 against 320),
  except solution 4 below D = 6 (Nq 160 against 640, section 1). The start grids are 26 × 21, and 52 × 41 on a few
  states (solution 4 at D = 5, solution 6 at D = 7.4: no closed ray in either).
- Solution 1 at D = 6 for the caught table; solution 6 above D = 7.4; the leading waves of solution 2 (`ring_waves.py`).

