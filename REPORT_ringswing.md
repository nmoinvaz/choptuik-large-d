# Solution 4's third pair (the last item)

**Verdict (*numerical evidence*).** The pair m = 3 is there and ends at D 3.202814 with rotation number 3.00000. My
forecast was 3.22 (miss -0.017, within the 0.03 set beforehand), the other 3.21 (miss -0.007). At the states: no third
pair at D 3.3, 3.25, 3.225; one at 3.2.

| D | n of the averaged ring | further pairs on the full equations |
|---|---|---|
| 3.3 | 2.92 | 1, 2 |
| 3.25 | 3.15 | 1, 2 |
| 3.225 | 3.27 | 1, 2 |
| 3.2 | 3.40 | 1, 2, 3 |

* The second program (`ring_closed_check.py`, on the D 3.2 state itself and on the other-node state) closes both rays: x
  0.080032 and 0.083436, traces +1.3353 and +2.4423. It and the `ring_map.py` net bracket the end (present at 3.2,
  absent at 3.225). Neither gives an end of its own: one stored state lies below it.
* The end stays at 3.202814 with the state at 3.225, 3.25 or 3.3 left out.
* A defect found and fixed: `further` accepted any two rings below an end. At m = 3 one was the period-doubled ring of m
  = 2 (rotation 2.5). It now asks for the pair's own two; `--mutate=partner` restores the old test and exits 1. The rows
  of m = 1 and 2 are not affected.
* With the states below D 3.4 the m = 2 end moves from 3.386926 to 3.386930; its table is updated.
* The last pair (m = 0) of solution 4 is not in the census: its unstable ray (trace 1e5 at D 3.3) was not followed below
  3.3.

Commit: `1ee53d597`, on current main.

| command | plain run | controls, each exit 1 |
|---|---|---|
| `further --m=3` | 0, ends at D 3.202814 | `whole`, `partner` |
| `further --m=1`, `--m=2` | 0 | `whole` (m = 1) |
| `ring_map.py pairs` (four new states) | 0 | |
| `census` | 0, pair 3 only at D 3.2 | `end`: `FAIL solution 4 D 3.225: 3 further pairs` |
| `ring_closed_check.py` | 0, both rays closed | |
| `plot_ring_resonance.py --check` | 0 | `drop` |

`wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`,
`check_csv_makers.py`, `check_terms.py`, `solver/proof/check_la_sites.py`: exit 0.

---

# What decides how many pairs of light rings a solution has (#1335)

## Verdict (*numerical evidence*)

A further pair of light rings is a resonance. The missing component is the push of one harmonic of the pulsing at the
ring's own frequency: a pair with the whole number m ends at n − m = δ ≈ 3(κF²/4)^(1/3), not at n = m, with κ and F
read from the averaged background and nothing fitted. The last pair of each solution is not a resonance.

* Rotation numbers go to exactly 0, 1, 0, 2, 1, 0 at the six ends from D 3.05 up.
* Turning the pulsing on, further ends move like s^0.66 and last ends like s^2.
* The leading formula is exact as s → 0 and +25, +32, +21 % high in n − m at s = 1: ends low by 0.048, 0.036, 0.044 in
  D.
* Next orders: order 8 is within 1e-6 in D at s = 0.01. At s = 1 they do not converge (best −0.006, −0.022, none).
* Second-order (to fourth-order) averaging does not give the whole numbers. It was not the missing component.

## The test just above D = 3

| pair | whole number | ends at D | n − m there | δ there | δ in D |
|---|---|---|---|---|---|
| solution 1 | 1 | 3.029643 | 0.346 | 0.368 | 0.053 |
| solution 2 | 2 | 3.048226 | 0.457 | 0.397 | 0.053 |
| solution 3, upper | 3 | 3.018843 | 0.734 | 0.490 | 0.030 |
| solution 3, lower | 3 | 3.005974 | 1.068 | 0.536 | 0.011 |

1. **Counts** on the stored states are in `ring_resonance_low.csv` and section 9 of the note. Solution 1 has no state at
   D 3.04375. Solution 2 has states only at 3.01, 3.02 and 3.05.
2. **Solution 3 at 3.0060.** The rotation number of the ring under full pulsing falls back to 3 there. The averaged
   count n does not: it rises to 4.32 at D 3.0026.
3. **Solution 1 has a second pair**, whole number 1, ending at D 3.029643. The forecast, pushed before the search, was
   an upper end of 3.015 to 3.030. The search finds both rays from D 3.00175 to 3.028. The lower end is not known.
4. **The drive** is large here: δ is 0.37 to 0.54. The leading formula puts the three upper ends at −0.005, +0.011 and
   +0.030 in D from the true ones.

"n above the whole number" alone fails: solution 1 has n 1.24 at D 3.0475 and no second pair. What holds is that a pair
exists while the rotation number of the averaged ring, followed to full pulsing, is above m.

## Solution 4 below D 3.9

| pair | predicted end | other forecast | found | miss of the prediction |
|---|---|---|---|---|
| m = 1 | 3.64 | 3.58 | 3.6496 | +0.010 |
| m = 2 | 3.41 | 3.36 | 3.3869 | −0.023 |
| m = 3 | 3.22 | 3.21 | 3.2028 (done later, above) | −0.017 |

The end of m = 2 is 0.013 below the lowest state (3.4), so it is lightly extrapolated. The forecast of three pairs at
D 3.4, by a margin of 0.01, failed: there are two.

## Bars

| bar | result |
|---|---|
| step 2: within 0.05 of the whole number at the last D | **fails** (0.17 to 0.37); the limits are within 2.2e-4 |
| step 2: square-root approach | **fails**: fourth root (0.252 to 0.258), as the trace goes like the square root |
| step 4: second order brings the three misses below 0.05 | **fails**, at every order to four |
| resonant drive (a): power within 0.05 of 2/3 | passes: 0.662, 0.660, 0.662 |
| resonant drive (b): δ within 20 % at two of three ends | **fails**: +25, +32, +21 % (with rho^-2 misses +56, +172, +49 %) |

## Blind test, solution 4 at D ≥ 3.9

| | predicted | found |
|---|---|---|
| pairs at D 3.9 | 1 | 1 (followed from the fold; the grid search finds none) |
| end of the last pair | D 4.04 | D 3.9275 |

The count held; the end missed by 0.11.

## Commits (branch `wip/i1335-ringswing`, pushed)

* `800bb31bd` newmath: add rotation numbers and pair ends of light rings
* `50336d9d1` newmath: count the small oscillations of light at each pair's end
* `a0db9c588` notes: add prior work on resonances in time-periodic spacetimes
* `4e2c1d363` newmath: predict the pair ends by averaging and resonance
* `8689e2721` newmath: derive the second-order averaging term with sympy
* `20c2c3ae4` notes: add what decides the number of light ring pairs
* `14fe34d89` notes: index the light ring resonances note
* `905572637` newmath: carry the driven ring to the next orders
* `f396d62d6` newmath: take the quoted fits in double-double
* `cedc2a76b` notes: give the next orders of the driven ring
* `73fc41383` newmath: give each ring resonance check a control that fails it
* `aa2a803f7` newmath: add the extra ring pairs near D = 3 and a further pair
* `c6575b339` notes: add the second ring pair of Choptuik's solution near D = 3
* `8f21149cb` newmath: find the second further pair of solution 4
* `47f0ffc64` notes: list the ring counts near D = 3 and correct two statements

## Commands and exit codes

All from the branch, one thread per process, nice 10. `BG` are the 43 samples of solutions 1 to 3, `BG4` 19 of solution
4, `BGLOW` and `BG4LOW` the sets near D = 3 and of solution 4 below 3.9. Full argument lists are in section 11 of the
note.

| command | plain run | controls, each exit 1 |
|---|---|---|
| `sample STATES/*.rts` | 0, `PASS every state sampled` | corrupt state file: 1, `FAIL every state sampled` |
| `loo` | 0, worst 2.5e-4 in a | `period` 1, `FAIL solution 1 interpolation ... 1.1e-01` |
| `planted` | 0, all checks passed | `period` 1 (rotation number), `bracket`, `harmonic` 1 (series), `kappa` 1 (normal form) |
| `derive` | 0, all checks passed | `generator`, `bracket`, `fold` 1 (order 1, order 2, fold formula) |
| `count` | 1, `FAIL 1last bar: within 0.05 at the last stored D` (the two bars only) | `period` 1 (`stable ring tends to`), `end` 1 (`FAIL 1last end`) |
| `ends` | 0, all checks passed | `s0` 1 (`true end with s = 0`), `harmonic` 1 (`true end at s = 1`), `join` 1 (`reaches the averaged end`) |
| `drive`, `resonant` | 0, tables only, no check | |
| `normal` | 0, all checks passed | `pump` 1, `FAIL ... highest weight lands ... 1.9e-05 (bar 1e-06)` |
| `means` | 0, all checks passed | `swap` 1, `FAIL 2second rho^-2 average against swings.txt` |
| `average` | 0, all checks passed | `harmonic`, `bracket` 1 (`harmonics add up to the bracket`) |
| `second` | 0, all checks passed | `family` 1, `FAIL 2second static rotation number` |
| `periods`, `curve`, `predict` | 0, tables only, no check | |
| `blind` | 0, `PASS ... closes the same ray` (distance 6.4e-9) | `period` 1, `guess` 1, `rings` 1 |
| `ring_map.py pairs BGLOW/s1_*.npz ...` | 0, the ring search near D = 3 | |
| `low` | 0, all `PASS`: the four ends, rotation 1, 2, 3, 3 | `whole` 1, `FAIL solution 1 upper end: the rotation number is 2` |
| `further --m=1` | 0, `PASS ... the pair ends at D 3.649643` | `whole` 1, `FAIL ... rotation number ... is 2` |
| `further --m=2` | 0, `PASS ... D 3.386926, rotation 2.00000` | none of its own; the check is that of `--m=1` |
| `plot_ring_resonance.py --check` | 0, both figures current | `drop` 1 |

Also exit 0 from the root: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `check_csv_makers.py`, `check_terms.py`, `solver/proof/check_la_sites.py`.

`ends`, `drive` and `means` rerun with the final script gave byte for byte the same tables.

## Not done

* Solution 4's pair m = 3 (done later, see the top).
* The lower end of solution 1's second pair.
* The unstable ray of solution 1's second pair below D 3.007 has no rotation number: it passes inside x = 0.02, where
  that integrator has no background. The ring search itself finds it down to 3.00175.
* No time forecast was written before several runs longer than 10 minutes, including those near D = 3. `resonant` took
  78 min, against 50 forecast; `normal` 38 min, against 18.
* The rotation numbers come from one integrator and one interpolation in D; no second program computes them.
* Orders 5 and 6 of the average were not finished for the last pairs of solutions 1 to 3 (stopped by me to free cores).

## Wrong or worth changing in notes and task text

* The task says five pairs from D 3.05 up. There are six.
* The square-root bar of step 2 is wrong for the rotation number: it is a fourth root.
* The values 1.29, 1.45, 2.17 are those of the mean of rho^-2. The first-order average is that of the Hamiltonian:
  1.376, 1.558, 2.359.
* notes/RING_MAP.md section 6 lists extra pairs near D = 3 for solutions 2 and 3 only. Solution 1 has one below 3.0296.
* Most of solution 2's states behind that section (D 3.005 to 3.045) are in neither raw-data repository; only 3.01 and
  3.02 are.
* `light_rays_higher.py rings` (26 × 21 starts) misses strongly unstable rings: both rings of solution 4 at D 3.9
  (traces +54.8, −35.1). notes/LIGHT_RAYS_HIGHER.md rests its "no ring" rows on that search; solution 3's hole at D 3.55
  may be the same thing (not checked). Its rows for solution 4 are at D ≥ 5, above the end found here.

## Raw folder

`I1335-ringswing-win2` of choptuik-large-d-raw2: forecasts and their scores, the logs of every round, the scripts, and
`low_states.txt`, which says where each state near D = 3 is stored.

## Proposed findings row

*Numerical evidence.* A further light-ring pair m of an echoing solution is a 1:m resonance: it ends at exactly
rotation number m, near where the averaged ring's n − m = 3(κF²/4)^(1/3), F the m-th harmonic of the pulsing (exact as
the pulsing → 0). Choptuik's solution has a second pair below D 3.0296. The last pairs are not resonant.

## Proposed issue comment

The number of light-ring pairs is set by resonances. In the full metric the rotation number of each further pair goes to
exactly its whole number m at the end. The end is shifted from n = m of the averaged background by the m-th harmonic of
the pulsing driving the ring: n − m = 3(κF²/4)^(1/3). Turning the pulsing on, the further ends move as s^(2/3) and the
last ones as s². The formula puts the three further ends 0.036 to 0.048 low in D at full strength; higher orders
converge only for weaker pulsing. Averaging at second order was not the answer.

Choptuik's solution has a second pair of light rings below D 3.0296, forecast before the search. Solution 4's further
pairs end at D 3.650 and 3.387, against 3.64 and 3.41 predicted. Note: notes/RING_RESONANCES.md.

## Follow-up: light in the static solution, turns against the wait

The first part of this report is in main. This part is two commits on top of it: `dc655dfe8` and `18ccc1c27`
(note `notes/RING_STATIC.md`, code `solver/newmath/ring_static.py`).

**Verdict (*numerical evidence*).** The proposed formula holds: turns = rate × wait + constant. At D 3.4 the stable ray
has 0.558 × wait + 1.017 turns per half echo, within 0.046 over solutions 1 to 4. The rate (0.87, 0.66, 0.56, 0.45 at D
3.2, 3.3, 3.4, 3.6) comes from the states. Neither exact solution gives it.

* Static solution: light circles at every radius, neutrally; a spiraling ray can have any pitch. No ring.
* Reversal solution: the metric is r² (h + dΩ²) with h flat, flip included. It has no closed ray.
* The number of pairs does not yet follow from the wait: the libration count grows by 0.43 then 0.30 per unit of wait.
* How one ray's turns divide between wait and flip was not computed: it needs the conformal factor.
* `ring_map_branches.csv` holds no solution 4; its rays are computed here.

| command | plain run | controls, each exit 1 |
|---|---|---|
| `ring_static.py derive` | 0, all checks passed | `static`, `curvature` |
| `ring_static.py rings` | 0, J'' = K J gives the return map's trace on 18 rays (1.1e-7) | `curvature` |
| `ring_static.py turns` | 0, the stored turns reproduced | `shift` |

The repository checks listed above exit 0 again.

Solution 4's pair m = 3 was done afterwards (top of this file).
