# Where the two closed light rays of solution 1 meet, and what a ray does above that D (#1335)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). n = D −
2, Δ the echo period, a half echo is Δ/2 in τ. Rings, rays and their return map are those of
[LIGHT_RAYS.md](LIGHT_RAYS.md) and [LIGHT_RAYS_HIGHER.md](LIGHT_RAYS_HIGHER.md): a closed ray is a fixed point of the
return map P over a half echo, det P = 1, and it is stable when |tr P| < 2. Code
[ring_end.py](../solver/newmath/ring_end.py) and [ring_end_waves.py](../solver/newmath/ring_end_waves.py), figure
[ring_end.svg](../solver/newmath/ring_end.svg) (`plot_ring_end.py --check`), tables `solver/newmath/ring_end_*.csv`. Raw
logs and states' lists are in the raw-data folder `I1335-ringend-dh170`.

**Verdict (*numerical evidence*, RT gauge, rings by Newton on the return map, DOP853).** The two rings of solution 1 are
the two fixed points of a saddle-node of the half-echo map. They come together at D_end = 3.4627 (3.46246 to 3.46284
over five analytic fits: a spread over the quantity fitted and its degree, not an enclosure), both traces go to +2, det
stays 1, and the separation in x goes as √(D_end − D). A ray started on the last stable ring stays near it for a number
of half echoes that falls as (D − D_end)^(−1/4) (found −0.270, range −0.322 to −0.227): the exponent of an
area-preserving map, not −1/2. The normal form fitted to the rings *below* the end, with no ray above it, forecasts the
number of half echoes at D 3.475 and 3.5 to +31.3 % and +32.1 % by the map (the bar of 15 % is **missed**) and to +1.0 %
and −4.7 % by the flow (within it). The two rings alone give the D at which test waves with l lobes stop growing to
+13.4 %, +7.4 %, +4.5 %, +2.9 % and +2.1 % of their distance from D_end for l = 8, 16, 32, 64, 128 (bar of 10 %, 15 % at
l = 8: met, at degree 2); the growth rates themselves miss their bar at l ≤ 32. The ring's loss of radius gives an exact
identity, but the number it asks of the bending of light depends on the gauge and the weight, and it does not run out at
D_end: it is **not a cause** of the end. Solution 2's pair ends the same way, at D_end = 3.7412 (four pairs from D
3.73125 to 3.73925, none at D 3.74525 and 3.75), and its lower pair at D 3.3383 (two pairs). The end of solution 3 is
not settled by the stored rows (section 5).

## 1. The two rings against D

Stable and unstable ring at nine D, RT gauge, 160 nodes in x, even harmonics up to 12 (`ring_end.py track`, merged by
`table`; `ring_end_rings.csv`, which also holds the rows of the other samplings):

| D | x stable | x unstable | turns stable | turns unstable | trace stable | trace unstable |
|---|---|---|---|---|---|---|
| 3.39971 | 0.30249 | 0.42439 | 1.04978 | 1.07066 | −1.9558 | +9.5870 |
| 3.41221 | 0.31009 | 0.41953 | 1.03644 | 1.05091 | −1.7498 | +8.5399 |
| 3.42471 | 0.31854 | 0.41372 | 1.02326 | 1.03238 | −1.4423 | +7.4537 |
| 3.43721 | 0.32835 | 0.40650 | 1.01018 | 1.01503 | −0.9882 | +6.2803 |
| 3.44500 | 0.33562 | 0.40080 | 1.00205 | 1.00479 | −0.5878 | +5.4602 |
| 3.44971 | 0.34074 | 0.39662 | 0.99713 | 0.99883 | −0.2738 | +4.9032 |
| 3.45752 | 0.35182 | 0.38706 | 0.98891 | 0.98933 | +0.4922 | +3.7507 |
| 3.45986 | 0.35667 | 0.38267 | 0.98642 | 0.98659 | +0.8643 | +3.2666 |
| 3.46221 | 0.36468 | 0.37511 | 0.98390 | 0.98391 | +1.5291 | +2.4918 |

Turns are the column `turns` of `track`. det of the return map is 1 to the ten digits stored in every row
(`ring_end_rings.csv`, column det). `track` finds no ring at D 3.46455 or 3.46689 (`kind none` in `r1/track_rt_c.log`;
the first D above the end that was sampled). The stable ring's trace has a minimum −1.956 near D 3.40 and then rises:
both traces go to +2, as the trace of the two fixed points of a saddle-node does, and not the stable one to −2 (a period
doubling).

The ring does not depend on the sampling. At D 3.45986 and 3.46221 samples with 240 nodes, with harmonics up to 24, and
with 40 nodes give the same x and traces to 3 × 10⁻⁹ (rows `nq240`, `h24_nq160`, `nq40` of `ring_end_rings.csv`).

**The end.** Near a saddle-node the half-echo map is x'' = a (D − D_end) + b (x − x_c)² (half echoes as time). With ε =
D − D_end the rings are at x − x_c = ∓√(−a ε/b), their traces 2 + 2 b (x − x_c), so sep² = 4 (a/b)(D_end − D) and ((tr_u
− tr_s)/2)² = 4 a b (D_end − D) at leading order. The single traces carry a (D_end − D)^(3/2) term and are not fitted.
The fit uses the combinations that are analytic in D: sep², ((tr_u − tr_s)/2)² and (tr_s + tr_u)/2 − 2, each a
polynomial of degree 1 or 2 (`ring_end.py fit`, `ring_end_pairs.csv`):

| quantity, degree | D_end |
|---|---|
| sep², 1 | 3.46284 |
| sep², 2 | 3.46265 |
| ((tr_u − tr_s)/2)², 1 | 3.46246 |
| ((tr_u − tr_s)/2)², 2 | 3.46270 |
| (tr_s + tr_u)/2 − 2, 2 | 3.46269 |

Median 3.46269 over the nine rows from D 3.39971, 3.46266 over the six from D 3.43721. The angle difference S_u − S_s ∝
(D_end − D)^(3/2) gives 3.46268, and the merger from the traces 3.4627 (`ring_end_waves.py predict`). The normal form
there: a b = 127.6 (window D ≥ 3.39) and 128.9 (D ≥ 3.43), a/b = 0.0607 and 0.0606, a = 2.78 and 2.79, b = 45.9 and
46.1, in the RT gauge's x. A planted map with D_end 3.4625 and exponent −1/4 goes through the same fit and gives
3.462497; three controls (a shifted background, a dissipative factor, traces of the wrong kind) make it fail
(`ring_end.py planted --mutate=shift|dissip|traces`, exit 1 each).

## 2. A ray above the end

A ray is started at the stable ring of D 3.46221 (x 0.3646838, y −0.867254 at phase 0, RT gauge) and followed in the
background of the state at each D above the end (`rtshoot walk` to D 3.46276, 3.46301, 3.46401, 3.46455, 3.46689, 3.475,
3.5, 3.55 and 3.6; RK4 with 1600 steps per half echo; 800 steps give the same counts at D 3.463007 and 3.475 and 3200
steps at D 3.475 and 3.5). "Leaves" means that x at a return, once per half echo, differs from the start by δ = 0.1; the
count of half echoes is interpolated between the last return inside δ and the first outside, and when the ray leaves
between two returns the table gives the range (`ring_end.py rays`, `ring_end_rays.csv`, the file also holds δ = 0.05 and
0.2).

The forecast was written from the nine rings of section 1 alone, with δ fixed beforehand, in two forms: the map x → x +
v, v → v + a ε + b x² (one step per half echo) and its flow. The bar of 15 % is on the map (`forecast.md` of the run,
raw folder).

| D | D − D_end | forecast map | forecast flow | rays | rays against map | rays against flow |
|---|---|---|---|---|---|---|
| 3.475 | 0.01234 | 1.57 | 2.04 | 2.061 | +31.3 % | +1.0 % |
| 3.5 | 0.03734 | 0.93 | 1.29 | 1.229 | +32.1 % | −4.7 % |
| 3.55 | 0.08734 | 0.40 | 0.88 | 1.000 to 1.783 | +150.0 % | +13.6 % |
| 3.6 | 0.13734 | 0.25 | 0.71 | 0.784 | +213.7 % | +10.5 % |

The bar is **missed** by the map at D 3.475 and 3.5 and met by the flow. Why the map undercounts was not tested here;
the cubic and higher terms of the map, which the normal form leaves out, were the candidate. The cause found later is
the map's start (V = 0 and the whole push before the first move), not those terms: [RING_STAY.md](RING_STAY.md). Near
the end:

| D | D − D_end | half echoes at δ = 0.1 |
|---|---|---|
| 3.462757 | 0.00010 | 8.000 to 8.978 |
| 3.463007 | 0.00035 | 6.351 |
| 3.464007 | 0.00135 | 4.403 |
| 3.464551 | 0.00189 | 4.050 |
| 3.466895 | 0.00423 | 3.063 |

The least-squares line of ln T on ln(D − D_end) (`la.polyfit`) over the 12 windows of three or more of these five
points, with the low and the high end of the point at 3.462757, has slope −0.270 (median; range −0.322 to −0.227; a
spread over windows and ends, not an error bar). Between neighbours: −0.27, −0.25, −0.35, and further out about −0.37 (D
3.466895 to 3.475) and −0.47 (D 3.475 to 3.5), from the counts of the table (terms of higher order). This is the −1/4 of
an area-preserving map (the time to pass a saddle-node ghost goes as ε^(−1/4) for x'' = a ε + b x²), not the −1/2 of one
that is not. `--mutate=exp` replaces the counts by (D − D_end)^(−1/2) and the exponent test fails (exit 1);
`--mutate=scale` scales the counts at D 3.5 by 1.3 and the checks of the bar fail (exit 1). The ray's start is checked
first: in the background of its own D 3.46221 it returns to 1e-6 at each of 20 returns (`rays --own`, exit 0), and with
the start moved by 0.01 (`--mutate=start`) that check fails (exit 1; `r4/own_ok.log`, `r4/own_mut.log`).

## 3. Waves: do the two rings alone give where growth ends?

A test wave with l lobes has per half echo the multiplier λ = exp(n T_h/2) exp(−i L S) exp(−i (m + ½) θ), with L = l +
(n − 1)/2, m = 0, S the angle turned by the ring per half echo, θ = arccos(tr/2) and T_h the half echo in τ. Below the
merger, with u = D_end − D and σ = ±√u (unstable ring +, stable ring −): (S_u − S_s)/2 = σ³ P(u), (tr_s + tr_u)/2 − 2 =
u E₁(u) and (tr_u − tr_s)/(2σ) = Q(u). Above it, with σ = i√ε,

```math
\ln|\lambda| - \tfrac{n T_h}{2} = - L\, \varepsilon^{3/2} P(-\varepsilon) - \left(m + \tfrac12\right) |\mathrm{Im}\,\theta| ,
\qquad
\mathrm{tr}_c = 2 - \varepsilon E_1(-\varepsilon) + i \sqrt{\varepsilon}\, Q(-\varepsilon).
```

Growth ends where the right side crosses −nT_h/2. P, E₁ and Q are fitted to the rings below the merger (degree 2 in u, D
≥ 3.39: P(0) = 3.50, E₁(0) = 23.10, Q(0) = 22.60; D ≥ 3.43: 3.51, 23.19, 22.71), no wave is used. Orders: the leading
balance L K ε^(3/2) + c ε^(1/4) = n T_h/2 (K = P(0), c from Q(0)) gives ε ∝ L^(−2/3) at large L. The terms of the next
consistent order are the cubic and quartic terms of the map (relative 1/(L ε^(5/4))), the σ² term of the trace (relative
√ε) and the σ⁵ term of the angle (relative ε). The rings do not fix the first of them.

The ends against `wave_lobes_zeros.csv` of the wave run (`ring_end_waves_ends.csv`), degree 2, D_end 3.462695:

| l | end in the wave run | end by the formula | miss, relative to the distance from D_end |
|---|---|---|---|
| 8 | 3.521130 | 3.528985 | +13.4 % |
| 16 | 3.504360 | 3.507455 | +7.4 % |
| 32 | 3.491460 | 3.492755 | +4.5 % |
| 64 | 3.482210 | 3.482768 | +2.9 % |
| 128 | 3.475750 | 3.476022 | +2.1 % |

Bar (a), 10 % (15 % at l = 8), is met at degree 2 on D ≥ 3.39 and on D ≥ 3.43, at degree 1 only on D ≥ 3.43 (the degree
was not fixed beforehand), and missed at degree 1 on D ≥ 3.39 (+19.7 % to +3.3 %). Bar (b), |Re λ formula − Re λ table|
< 0.03 at every row with D − D_end ≤ 0.05 (`ring_end_waves.csv`), is **missed** at l = 8, 16, 32 (largest 0.103, 0.062,
0.036) and met at l = 64 and 128 (0.020, 0.024). The formula's ends minus the wave run's are almost constant in D at
fixed l and fall as about l^(−1/2); no cause was found.

The misses depend on where the merger is put. The table takes it from a fit of degree 2 (`--mdeg=2`, D_end 3.46270).
With degree 1 (the default of `predict`) the merger is at 3.46246 and the misses are −5.0 %, −4.7 %, −4.2 %, −4.2 % and
−4.3 % for l = 8 to 128: bar (a) is met as well, but the sign and the trend with l are not those of the table. So
neither the sign of the miss nor its fall with l is established. The table is made, with the files of the raw folder in
DIR, by

```sh
python3 solver/newmath/ring_end_waves.py predict solver/newmath/ring_end_rings.csv --dirs=. --lo=3.39 \
  --deg=2,2,2 --mdeg=2 --walk=DIR/r1/walk_fine/walk.csv,DIR/r1/walk_up/walk.csv,DIR/r1/walk_fill/walk.csv \
  --rates=solver/newmath/wave_lobes_rates.csv --zeros=solver/newmath/wave_lobes_zeros.csv
```

The three controls (angle difference halved, no zero-point part,
sign flip) end +54 % to +263 % off, or not at all (sign flip at l = 8), and fail the bar (exit 1 each). The merger from
the traces is 3.4627, from the angle difference 3.46268.

## 4. What ends the ring

The flow of h = x π + α S, S = √(π²/a² + 1/x²), with s = π/(a S) and c = α/a gives, in x = r/(−t) (checked symbolically,
`ring_end.py derive`; `--mutate=sign` fails, exit 1)

```math
\frac{x'}{x} = 1 + \frac{c s}{x} , \qquad y' = \alpha S \left(1 + x s^2 \frac{a_x}{a} - x \frac{\alpha_x}{\alpha}\right), \quad y = x\pi .
```

On a closed ray x and y return, so ⟨x'/x⟩ = 0 and ∫ y' dτ = 0 over the half echo. The first gives ⟨c s/x⟩ = −1: a closed
ray loses radius at the mean rate e^(−τ) takes it, which angular momentum fixes. The second gives, exactly,

```math
B_\alpha - B_a = 1, \qquad B_\alpha = \frac{\langle \alpha S\, x \alpha_x/\alpha \rangle}{\langle \alpha S \rangle}, \quad
B_a = \frac{\langle \alpha S\, s^2 x a_x/a \rangle}{\langle \alpha S \rangle} .
```

The geometry along the ray must bend light on average by x α_x/α = 1 + B_a (Schwarzschild at the photon sphere gives 1,
flat space 0). On both rings at every D of section 1 the two identities hold to 1.8 × 10⁻¹⁰ and 1.2 × 10⁻⁹
(`ring_end.py identity`, `ring_end_identity.csv`; `--mutate=weight` multiplies α by e^(0.1 τ), the worst |B − 1| becomes
2.5 × 10⁻³ and the check fails, exit 1). The "need" B_α with the weight α S, the "supply" (largest over x of the
half-echo mean of x α_x/α at fixed x, uniform in τ), and their difference (`ring_end.py margin`, from the two tables):

| D | need, stable ring | need, unstable ring | supply | supply − need, stable | supply − need, unstable |
|---|---|---|---|---|---|
| 3.39971 | 1.11306 | 1.24484 | 1.26789 | +0.15483 | +0.02305 |
| 3.43721 | 1.13410 | 1.21955 | 1.21724 | +0.08314 | −0.00231 |
| 3.44500 | 1.14064 | 1.21206 | 1.20735 | +0.06671 | −0.00471 |
| 3.45986 | 1.16112 | 1.18970 | 1.18906 | +0.02794 | −0.00064 |
| 3.46221 | 1.16953 | 1.18099 | 1.18623 | +0.01670 | +0.00524 |

The two needs go to 1.17523 at D_end (the mean of the two, extrapolated by degree 1 on three pairs and by degree 2 on
four, which agree). The supply is smooth through D_end: 1.18623 at D 3.46221, 1.18557 at 3.46276. It falls to 1.17523 at
D 3.47151, 0.00885 above the end. So the identity is met at D_end with a margin of 1 %, and the end of the ring is
**not** where the supply runs out.

That settles nothing about a cause, because the number depends on two choices. (1) The weight: α S is the weight of the
exact identity, and every other weight tried (1, α, S, α/x) gives B ≠ 1 (0.988 to 1.005 over the rings in the RT gauge).
The supply weighted by α/x is lower than the uniform one by about 0.002 to 0.003. (2) The gauge: the polar gauge of
`light_rays.py` at D 3.45 gives a need of 1.0500 (stable) and 1.0140 (unstable) and a supply of 1.2191 (uniform) and
1.0811 (α/x weight), against 1.1406 and 1.2121, and 1.2074 in the RT gauge at D 3.445. The sign of the margin of the
unstable ring changes with the gauge. A quantity that changes sign with a choice of gauge is not a cause. Three earlier
explanations failed this same test (RING_WAVES_CAUSE.md and the corrections in LIGHT_MOVIE.md). What the identity gives
that does not depend on choices is the statement that the mean bending needed is about 1.175 (RT, uniform weight) for
the merged ring, and that the pair vanishes by the merger of section 1 at a supply 1 % above it.

## 5. Solution 2 and solution 3

**Solution 2: the pair ends in a saddle-node at D 3.7412.** States of solution 2 were walked from D 3.73125 with
`rtshoot walk` (RT gauge, M 96, `--top=1e-9`, since the default `1e-12` stops at M 96 at D 3.74125) and sampled at 160
nodes. The rings are tracked from the pair stored at D 3.73125 (its re-track gives the stored traces to 2 × 10⁻⁷).

| D | x stable | x unstable | trace stable | trace unstable | sep² |
|---|---|---|---|---|---|
| 3.73125 | 0.28631 | 0.32392 | −1.3714 | +7.0871 | 1.415e−3 |
| 3.73325 | 0.28839 | 0.32204 | −1.0910 | +6.4574 | 1.132e−3 |
| 3.73525 | 0.29075 | 0.31988 | −0.7507 | +5.7705 | 8.49e−4 |
| 3.73925 | 0.29714 | 0.31389 | +0.2998 | +4.0344 | 2.81e−4 |
| 3.74525 | none | none | | | |
| 3.75 | none | none | | | |

(`ring_end_rings_s2.csv`, `ring_end_pairs_s2.csv`.) The determinant is 1 to 10⁻⁸ in each row, and the samples at 160 and
240 nodes at D 3.73925 agree to 3 × 10⁻⁹ in the traces. `track` with `--scan=1` finds no ring at D 3.74525 or 3.75.

The end from the six analytic estimates (sep², the trace difference squared and the trace sum, at degree 1 and 2) is
D_end = 3.74122, range 3.74118 to 3.74123. That range is a spread over the quantity and the degree, not an error bar.
Dropping the D 3.73125 row (degree 1 only) gives 3.74119 to 3.74123. All four rows lie within 0.010 of D_end and the
last is 0.002 below it, so the fit leans on the shape of a normal form that section 1 established on solution 1, with
only four rows and no sampling very close to the end. The traces go toward +2 together and sep² falls linearly in D, as
the saddle-node form predicts. The forecast (written before the data) was D_end 3.77 ± 0.04 and the miss is −0.029; it
stays inside the stated spread, so it was not a sharp test. The walk took 65 minutes against 20 forecast (forecast.md in
the raw folder).

**The lower pair of solution 2 is a second saddle-node, at D 3.3383.** The stored scan (raw `I1335-ringsup-dh610`,
`rings_all.csv`) has a stable and an unstable ring at D 3.33438 (traces 0.997 and 2.941) and at D 3.3375 (1.562 and
2.425) and none at D 3.34375. Two rows give D_end = 3.33827 (three estimates 3.33826 to 3.33833;
`ring_end_rings_s2low.csv`). This is a two-point extrapolation with no check by a third row. The pair at D 3.73125 and
above is a different pair: x 0.286 and 0.324 against 0.218 and 0.240 below.

**Solution 3.** Only the stored scan rows exist (no new states; `rings_all.csv` of the raw folder
`I1335-ringsup-dh610`). Its rows by D:

| D | rings found (trace) |
|---|---|
| 3.35 | two unstable (−2.023, +36.47) |
| 3.4 | stable −1.743, unstable +23.46 |
| 3.45 | two unstable (−2.479, +14.17) |
| 3.5 | stable −0.304, unstable +4.845 |
| 3.55, 3.6 | none |
| 3.65, 3.7, 3.75 | one unstable each (−45.7, +113.2, −24.2) |
| 3.8 | none |
| 3.85 | two unstable (−8.632, +18.707; turns 2.0639, 2.0656) |
| 3.9 and above | none |

The stable ring of the pair is not stable at every D: its trace goes −1.74, −2.48, −0.30 at D 3.4, 3.45, 3.5, so it
crosses −2 and comes back. The D 3.5 pair has its stable trace at −0.30, short of +2, and the next row has none; the
rows do not contradict a saddle-node of that pair between D 3.5 and 3.55, and do not show one. At D 3.85 the two rings
have traces on opposite sides of 2 and nearly equal turns, which is what a pair near a saddle-node looks like from far
below its end, with the end between D 3.85 and 3.9; that is not shown either, since no other D has the pair and the scan
has gaps of 0.05. The single unstable rings at D 3.65 to 3.75 belong to other families. The forecast written before this
read (that the end of solution 3 is of another kind than a saddle-node, because no stable ring is left at D 3.85) is not
supported: with the stored rows it is neither shown nor refuted. The end of solution 3 is not settled and no cause is
claimed.

**The older note.** `LIGHT_RAYS_HIGHER.md` says that solution 1 ends between D 3.3 and 3.5 and that the last D with a
ring is 3.3. Section 1 finds rings up to D 3.4622 and an end at 3.4627, so that sentence is superseded. It was not
edited.

## 6. Not done

- The step-2 forecast of the map misses its bar. The cause was found later: the start of the map, not its cubic and
  higher terms ([RING_STAY.md](RING_STAY.md)).
- The offset of the wave formula was not explained, and its sign depends on the degree of the merger's fit (section 3).
- The identities of section 4 were computed in the polar gauge only at D 3.45, not along D.
- No second implementation of the return map: the rings were checked against two samplings, not against another program.
- Solution 2's D_end rests on four pairs, the last 0.002 below the end, and one sampling (a second at D 3.73925 only);
  the lower pair's on two.
- Solution 3 was not walked: its end is open, and the rest of its pair (D 3.85 to 3.9) was not sampled.
- The identities and the need and supply of section 4 were not computed for solution 2.
