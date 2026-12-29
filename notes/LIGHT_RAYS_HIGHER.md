# Where do the light rings of solutions 2, 3 and 4 end? (#1335)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). n = D −
2, k the number of the solution, Δ the echo period. Rings, rays and their return map are those of
[LIGHT_RAYS.md](LIGHT_RAYS.md). Code [light_rays_higher.py](../solver/newmath/light_rays_higher.py), tables
`solver/newmath/light_rays_higher*.csv`.

**Verdict (*numerical evidence*, two programs, two start grids).** The ring pair of solution 2 ends between D = 3.73125
(two rings) and D = 3.83125 (none). That of solution 3 ends between D = 3.85 and D = 3.90. Solutions 2 and 3 have no ring
at any scanned D above, up to 5.93 and 8.5. Solution 4 has no ring at any of the 22 D from 5 to 16 that we scanned, and
solution 6 has none at D = 7.4. Solution 1 ends between D = 3.3 and 3.5 (LIGHT_RAYS.md section 3a).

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
of 2. x_cone is not constant either, 0.37
for solution 1 and 0.66–0.77 for 2 and 3. Three intervals decide little: they do not
tell a constant D from a slow function of k, and solution 4 has no solved D below 5 to test "every solution ends near D
= 3.9".

**The earlier forecast was wrong.** It put the onsets at D = 4.8–5.0 (solution 2), 6.2–6.5 (3) and 7.6–8.0 (4). It kept
k/(D−2) at the end at the 0.667–0.714 of solution 1. The scans find none there: solution 2 has no ring at D = 4.53,
4.83, 4.93, 5.03 or 5.53, which the forecast said would fail it.

## 1. How the samples are made

- Solutions 2 to 4 come from `.rts` states (the RT gauge: a = α = ρ/μ, c = 1, time μt). `light_rays_higher.py sample`
  writes them in the frame of `light_rays.py` (a and c = α/a on Chebyshev nodes in u = 1 − 2x² and equal steps of τ over
  an echo, even harmonics only). The slope check of the sample, d a/d x of the interpolant against the solver's, is below
  0.005 for every state (largest 2.5×10⁻³ for solution 3, 8.9×10⁻⁵ for solution 1).
- Solution 4 below D = 7 and solution 6 come from the states of the log-radius solver (`solver/inner_conv/log_colloc.py`,
  `log_chain.py`). `light_rays_higher.py samplelog` reads their lines and puts them in the same frame: the cone is moved to
  x = 1 by x = x_hp·x_h(θ), the time by θ_hp = θ − ω ln x_h(θ), and c_hp = c/(x_h − dx_h/dτ). The slope check there
  compares with d a/d x from the solver's own d E/d u. Two choices matter:
  - the columns of the sample are twice the number of lines (`--over=2`): with one column per line the fit misses by
    0.073 at D = 7;
  - 160 nodes in x resolve a only for D ≥ 6. At D = 5.39 the Chebyshev coefficients of a in x fall by a factor of 10 per
    about 40 degrees and the slope check reads 6.5 with 160 nodes, 0.033 with 320, 4.9×10⁻⁷ with 640. All S4 samples below
    D = 6 use 640 nodes (`--Nq=640`): slope check 2.2×10⁻⁹ to 5.0×10⁻⁵.

## 2. Solution 4 below D = 7 and solution 6 (*numerical evidence*)

26 × 21 Newton starts on each sample (`light_rays_higher.py rings`), the same start grid as the other solutions. No closed
ray of the return map over Δ/2 at any of the ten samples (two are at D = 6):

| D | 5 | 5.08 | 5.18 | 5.28 | 5.39 | 5.5 | 5.62 | 5.75 | 6 |
|---|---|---|---|---|---|---|---|---|---|
| rings | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| slope check | 5.0e-05 | 4.2e-06 | 2.0e-06 | 7.7e-08 | 4.9e-07 | 9.6e-09 | 9.2e-09 | 2.6e-09 | 2.2e-09 |

Solution 6 at D = 7.4 (states of 181 modes, ten pieces): no ring, slope check 1.2×10⁻⁴.
