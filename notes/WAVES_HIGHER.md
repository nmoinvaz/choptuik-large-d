# WAVES_HIGHER: where do waves with many lobes stop growing on solutions 2 and 3? (#1335)

VERDICT_PLACEHOLDER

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

The solution's own field comes back as its own l = 0 wave on the mapped background, off by 5.9×10⁻⁴ (bar 3×10⁻³), and
fails with a² set to 1 in the equation (0.83).

## 3. What solutions 2 and 3 need that solution 1 did not

- **An inner edge of 0.001 in x, not 0.01.** A ring of solution 2 at D 3.53 sits between x = 0.005 and 0.033 as the echo
  goes round; solution 1's at D 3.5 between 0.024 and 0.056. With the edge at 0.01 the l = 32 rate at D 3.53 is 0.136;
  with 0.005 it is 0.634.
- **Time steps four times finer.** At D 3.53, l = 8 gives 0.582 at `ring_waves.py`'s default step and 0.64675 and 0.64688
  at `--cfl=0.2` and `0.1`.

So every run here uses `--xmin=0.001 --cfl=0.2`, with the three checks of `ring_waves.py` (grid × 0.75, half the step,
half the edge; bar 0.01) on top.

## 4. Solution 2

SOL2_PLACEHOLDER

## 5. Solution 3

SOL3_PLACEHOLDER

## 6. The forecast and its score

Written and pushed before any wave was run on solutions 2 or 3
([`waves_higher_forecast.csv`](../solver/newmath/waves_higher_forecast.csv)): (A) each solution's ring end plus solution
1's distance from its own at the same l; (B) the ring formula of RING_MAP.md section 4 alone, on the stored rings.

SCORE_PLACEHOLDER

## 7. A second program

SECOND_PLACEHOLDER

## 8. What is wrong elsewhere

- **The stored state of solution 2 at D 3.43125 is not a solution.** [RT_SHOOT_REVIEW.md](RT_SHOOT_REVIEW.md) already
  says so (`second_b`). The same state is among the inputs of the ring map and of the light paths of solution 2
  (`ring_map.py`, `light_rays_higher_rings.csv`, `ring_map_pairs.csv` at D 3.43125). Here the point was solved again
  from its neighbors: Δ = 8.853566, constraint 7.6×10⁻⁷, against the stored 8.933576.

## 9. What is not done

NOTDONE_PLACEHOLDER

## Files

FILES_PLACEHOLDER
