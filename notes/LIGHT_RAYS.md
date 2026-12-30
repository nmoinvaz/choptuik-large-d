# Do circling light rays set the ringing of waves on the echoing solutions? (#1326, #1335)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). n = D −
2, τ = −ln(−t), x = r/(−t), Δ the echo period. Code [light_rays.py](../solver/newmath/light_rays.py), tables
`solver/newmath/light_rays_*.csv`, graph [light_rays.svg](../solver/newmath/light_rays.svg).

**Verdict.** **Not at D ≥ 3.5; between D = 3.5 and 3.4 a pair of light rings appears** (section 3a). In the ten stored
states of solution 1 (D = 4 to 67.74) we find no light ring, that is no ray with angular momentum that stays at bounded
x (*numerical evidence*, two programs).

- From a grid of 7200 starts per state every ray leaves through the light cone x = 1 within 4 half echoes, and Newton
  finds no fixed point of the return map over Δ/2 or over Δ. A ray that has crossed x = 1 does not return (x' = 1 + s
  ≥ 0 there).
- A second program with 20000 random starts asks where the longest-lived rays hang (section 3). They fall almost
  straight inward, as in flat space, and none circles for half of its life. Around a planted ring they do.
- From D = 30 up a sign argument agrees: at every point where x' = 0, x'' is positive, so x has no maximum (a grid of
  300 × 25 points; the margin goes to 0 at the cone). At D ≤ 10 that argument fails and only the scans speak.
- The one ray that stays at bounded x is the radial ray on the cone. It does not circle, and its Lyapunov exponent is
  1 − x, the cone's surface gravity, to 3×10⁻⁸ (*derived*, section 4).

There is no upper bound on a life: a ray that starts closer to the radial ray on the cone hangs longer. So without a
ring there is no ringing law to test. The rates of tensor and vector waves that a second grid reproduces sit on the flat
ladder −l − k (shifts up to 0.12, section 5), with a step of 0.86 to 0.97, not the cone's 0.680 at D = 10. **Not done:**
the region x > 1; D = 10 to 30 (no state); D = ∞ (there is no ray equation: the test field is a heat equation); l ≥ 12
at D = 10 and every l ≥ 4 at D = 4 on the grid.

![Rays leave through the light cone](../solver/newmath/light_rays.svg)

*Drawn by `light_rays.py plot` from `light_rays_paths.csv` and `light_rays_table.csv`.*

## 1. The rays (*derived*, checked symbolically)

With ds² = −α²dt² + a²dr² + r²dΩ_n and r = x(−t), the metric is e^(−2τ) times ĝ = −α²dτ² + a²(dx − x dτ)² + x²dΩ_n, and
ĝ has the echo's period in τ (half of it for the metric functions of `dss.py`: only even harmonics, 1.7×10⁻¹¹ off at D =
4). Null geodesics are conformally invariant, and their covariant momentum components are unchanged. The angular
momentum L is conserved, and with π = p_x/L the ray is the flow of one Hamiltonian,

```math
h(\tau,x,\pi)=x\pi+\alpha\sqrt{\pi^2/a^2+1/x^2},\qquad x'=\partial_\pi h,\quad \pi'=-\partial_x h,\quad \varphi'=\alpha/(x^2S),\quad S=\sqrt{\pi^2/a^2+1/x^2}.
```

Neither L nor n appears: h is homogeneous of degree one in (π, 1/x), and the ray runs on a great circle of S^n. The term
xπ is the self-similar drift; for a static metric in t it is absent. A bounded ray is a fixed point of the map P over
the period (Δ/2, or Δ for a ray of twice the period), Ω = (angle over the period)/period, and the Lyapunov exponent is
ln|μ|/period for the larger multiplier μ of dP. The flow is smooth at the center in (x, y = xπ), where it is run; rays
that reach x = 0.01 are reflected (s → −s), as in a flat core. The principal symbol of the tensor and vector wave
equation of `mode_wave_grid.py` is −c a² ĝ^(μν)k_μk_ν, so these are the rays of the waves of section 5.

At x' = 0 a ray has s = −x/c, with c = α/a > x inside the cone and c = x = 1 on it. So a bounded ray is ingoing where
x is extremal.

## 2. Checks that can fail (`light_rays.py`; each plain run exits 0 except `waves`, each `--mutate=` exits 1)

| check | result | mutation, exit 1 |
|---|---|---|
| `derive`: flow against u^μ and dp_μ/dλ of g, four points | worst difference 7.1×10⁻¹⁵ | `sign`, `shift` |
| `derive`: x'' against −Γuu (Christoffel symbols of g) | 1.9×10⁻¹¹ | `sign`, `shift` |
| `derive`: symbol of the wave equation; Jacobian, trace 0 | exact (sympy); 3.6×10⁻¹⁰ | `jac` |
| `flat` (planted: no ray) | e^τ S conserved to 2×10⁻¹¹, so x ≥ (L/E)e^τ; none of 132 starts converges; the same scan finds the ring below | `shift` |
| `static` (planted: Schwarzschild r = 3M, D = 4) | scan finds x = 3; Ω and λ = 0.192450089730 = 1/(3√3 M), differences 3×10⁻¹⁷, 2×10⁻¹⁵ (bar 10⁻⁸) | `r` |
| `lookup`: the return map on the table `rings` searches on, against the background itself; 40 rays that stay and 40 that leave, D = 3.2 to 6 | the same rays stay, their ends within 2.3×10⁻⁷ of 1 + \|dP\| (bar 10⁻⁵) | `coarse` |
| `planted` (a ring with the shift term on, hyperbolic) | Ω 1.118033988750 and λ 1.224744871392, both to the linearization at the point; the survey leaves 700 of 1800 starts alive | `k` |

In flat space the energy E = e^τ αSL is conserved and x ≥ b e^τ (b = L/E): every ray with L > 0 leaves every bounded x
(*proved*). The Schwarzschild value λ is checked against Cardoso et al.'s formula (11), taken from the metric by sympy.

## 3. The table (`light_rays_table.csv`, `light_rays_nullcline.csv`, `light_rays_cone.csv`)

Rays are followed for 24 half echoes; none is alive after 4. Columns: starts still inside the cone after 1, 2, 3 half
echoes (of 7200); the last exit; fixed points of P and P² (of 552 starts each: none converges to 10⁻⁹, and for P² none
stays inside); x'' on x' = 0, its minimum and where; the Lyapunov exponent of the cone ray.

| D | Δ | inside after 1, 2, 3 | last exit | fixed P, P² | min x'' on x' = 0 | cone ray exponent |
|---|---|---|---|---|---|---|
| 4 | 3.4455 | 784, 120, 15 | 4 | 0, 0 | −0.2236 at x = 0.198 | 0.6139 |
| 5 | 3.2217 | 590, 64, 6 | 4 | 0, 0 | −0.1942 at 0.367 | 0.6159 |
| 6 | 3.0095 | 507, 44, 0 | 3 | 0, 0 | −0.1515 at 0.490 | 0.6268 |
| 8 | 2.7118 | 439, 39, 0 | 3 | 0, 0 | −0.0871 at 0.653 | 0.6539 |
| 10 | 2.5211 | 423, 38, 0 | 3 | 0, 0 | −0.0475 at 0.763 | 0.6802 |
| 30.0688 | 1.9643 | 528, 37, 0 | 3 | 0, 0 | +0.0004 at 0.999 | 0.8265 |
| 40.0201 | 1.8885 | 570, 38, 0 | 3 | 0, 0 | +0.0006 at 0.999 | 0.8591 |
| 60.0056 | 1.8099 | 624, 38, 0 | 3 | 0, 0 | +0.0010 at 0.999 | 0.8978 |
| 67.7422 | 1.7915 | 643, 38, 0 | 3 | 0, 0 | +0.0011 at 0.999 | 0.9076 |

D = 4 is also in `lowD_D4.0000_M48` (same row to the printed digits). A background sampled with 56 nodes instead of 40
gives the same rows at D = 4 and 10 (`light_rays_table_nq56.csv`: 785, 120, 15 and 423, 38, 0; exponents unchanged to
5×10⁻¹¹). Two earlier versions of the survey gave longer lives at D = 4 (up to 10 half echoes) and are not the table: a
step that overshot x = 1 read the Chebyshev interpolant outside [0, 1], where it blows up. The slowest rays start at s =
−0.995, nearly radial, at x = 0.61 to 0.78, which fits a hang near the cone ray (not fitted).

**Where the long-lived rays hang** ([light_rays_check.py](../solver/newmath/light_rays_check.py),
`light_rays_check.csv`). This program shares only the stored backgrounds with the first. It runs the rays in Cartesian
coordinates, where the center is an ordinary point and no ray is reflected. Counting exits alone cannot exclude an
unstable ring, since almost every ray leaves one too. So the test is on the rays that live 4 half echoes or more: does
any have a radial cosine between −1/2 and 1/2 for half of its life?

| state | rays inside after 1 to 5 (of 20000) | long-lived | cosine at half of life | largest share of a life circling |
|---|---|---|---|---|
| D = 4 | 3842, 1024, 176, 22, 7 | 23 | −1.000 to −0.852 | 0.31 |
| D = 5 | 3157, 658, 93, 14, 4 | 14 | −1.000 to −0.953 | 0.23 |
| D = 6 to 67.74 | the lowest: 2528, 387, 55, 15, 4 | 15 to 17 | −1.000 to −0.964 | 0.13 to 0.22 |
| flat space | 2232, 210, 26, 8, 1 | 8 | −1.000 to −0.990 | 0.13 |
| planted ring at x = 1/3 | 10093, 2577, 568, 104, 23 | 105 | −0.103 to 0.124 | 0.95 (least 0.52) |

The first form of this test asked for a cosine below −0.9 at half of life. It failed at D = 4, where one ray was passing
the center at that moment (x = 0.27, cosine −0.852). In flat space the ends agree with the exact straight lines to
9×10⁻¹⁰. `light_rays_check.py ring` must exit 1.

**What the scan does not show.** It is a grid, not a proof: an island of bounded rays narrower than the grid (0.0167 in
x, 0.0337 in s) would be missed by the escape test; the Newton starts are 24 × 23. The controls find the planted rings
with the same code (`static`, `planted`). The claim is *numerical evidence*, for the ten states only. A monotone
quantity exists from D = 30: x'' > 0 on x' = 0 means that every critical point of x(τ) is a strict minimum.

## 3a. Below D = 4: a pair of light rings appears between D = 3.5 and 3.4 (*numerical evidence*)

![Light paths at D = 10, 4 and 3.4, the most turns of a ray, and the two rings by dimension](../solver/newmath/light_rays_rings.svg)

**The most turns.** Followed backward, every ray inside comes in along the cone. So rays that start at x = 0.995, at
every aim and echo phase, meet all of them except the caught ones. `light_rays_check.py turns` finds the ray that goes
around the center most often (`light_rays_turns.csv`). Half a turn is a straight line.

| D | ≥ 10 | 8 | 6 | 5 | 4 | 3.8 | 3.5 |
|---|---|---|---|---|---|---|---|
| most turns | 0.500 | 0.525 | 0.637 | 0.799 | 1.370 | 1.731 | 4.104 |

**The rings.** `light_rays.py rings` looks for rays that come back to the same x and direction after half an echo, by
Newton from 546 starts (`light_rays_rings.csv`). It finds none at D = 4, 3.8 and 3.5, and two at D = 3.4, 3.3 and 3.2.
The search reads the background from a table in τ and ln x (`lookup` in section 2 checks it). Each ring it finds is then
solved on the background itself, and those are the numbers stored.
The return map keeps areas, so its trace tells the kind: between −2 and 2 the ring is stable.

| D | stable ring: x, turns, trace | unstable ring: x, turns, trace |
|---|---|---|
| 3.4 | 0.06401, 1.0495, −1.95 | 0.09498, 1.0702, 9.56 |
| 3.3 | 0.04396, 1.1660, −1.67 | 0.08363, 1.2841, 18.74 |
| 3.2 | 0.02971, 1.3174, −0.23 | 0.06579, 1.6800, 34.86 |

Here x is the place at the start of an echo and the turns are per half echo. One stable and one unstable ring is what a
pair born together looks like. `light_rays_check.py rings`, with its own equations and its own interpolation, follows
each ring for half an echo: it is back within 1.6e-7 at D = 3.4 and 3.3 and within 5.2e-5 at D = 3.2. With x moved by 1%
(`--mutate=x`) every state fails.

**Light that stays.** A stable ring keeps the rays near it. `light_rays_check.py caught` starts 4000 rays inside, x from
0.005 to 0.6, in any direction and at any phase (`light_rays_caught.csv`):

| D | inside after 5, 12, 30, 60 half echoes | the last stay between |
|---|---|---|
| flat space, 10, 5, 4, 3.8 | 0, 0, 0, 0 | |
| 3.5 | 1, 0, 0, 0 | |
| 3.4 | 44, 22, 15, 10 | x = 0.029 and 0.088 |
| 3.3 | 108, 21, 15, 14 | x = 0.015 and 0.056 |
| 3.2 | 229, 94, 51, 44 | x = 0.006 and 0.066 |

A caught ray shrinks with the solution: it stays at bounded x = r/(−t) and is carried into the collapse point.

**The grid matters here.** `slope_miss` in `light_rays_rings.csv` is the largest relative miss of the stored lapse's
slope against the slicing equation, x from 0.02 to 0.9. With 57 nodes in x² it was 0.40 at D = 3.4, and the stable ring
came out unstable there (`light_rays_rings_grid.csv`: x = 0.0617, trace −2.50, against 0.0640 and −1.95 with 241 and
with 401 nodes). The rows above use 161 nodes at D = 4 to 6, 241 at 3.8 and 3.5, and 401 at 3.4 to 3.2
(`light_rays.py sample --Nq=400 --refine=20`). At D = 3.1 even 401 nodes leave a miss of 0.05. The search finds no
closed ray there, and whether the rings go on to D = 3.1 is not settled.

## 4. The ray on the cone (*derived*)

The radial ingoing ray s = −1 at x = 1 stays at bounded x. Linearized, d(x − 1)/dτ = (1 − c_x)(x − 1), with c_x(τ, 1) =
(n − 1)(a² − 1) from x c_x = (n − 1)c(a² − 1) at c = 1. Its Lyapunov exponent is the mean of 1 − c_x over an echo, which
is 1 − ⟨g⟩ = 1 − x by [CONNECTION_LAWS.md](CONNECTION_LAWS.md) 4, item 2. `light_rays.py cone`: the two sides agree to
3.2×10⁻⁸ at D = 4 (M = 48; 3×10⁻¹¹ at M = 96) and to 5×10⁻¹¹ at D = 5, 6, 8, 10 (bar 5×10⁻⁵; `--mutate=k` exits 1). This
is the surface gravity of [2] and the step of the cone law z = (n/2 − λ)/(1 − x). It is not a ring: L = 0, no angle, and
a nearby ray with small L leaves it at this rate. So the cone plays the role of the photon sphere only for the
exponent: the rays hang near it and then fall off, inward or outward, and no wave rings on it.

## 5. The waves (item 3; no ring, so the rates are tested against the flat ladder)

**Formal, not tested.** If a hyperbolic ray of angular rate Ω and exponent Λ (per unit τ) existed, a wave of angular
number l concentrated on it would have e^(λτ) with λ = n/2 − (j + ½)Λ ± i(l + (n − 1)/2)Ω mod iω. The phase is constant
along a ray (h is homogeneous), so Im λ·period = ∓lΩ·period mod 2π. The real part: ψ = e^(nτ/2)ψ̂ for the conformally
coupled ψ̂ of ĝ, and ψ̂ gains only the transverse spreading, e^(−(j+½)Λ τ), since the other factors are periodic in τ.
The form is the cone lemma's, n/2 − zΛ with Λ = 1 − x and a transverse power z = j + ½. Nothing here tests it.

**Bar, written before the run** (forecast.md): the rightmost reproduced rate of every l has |Re λ + l| ≤ 0.5. The grid
(`mode_wave_grid2.py modes`, D = 10: Nx 20, M 12, β 0.3; reproduced = both other grids within 3×10⁻²) gives
(`light_rays_waves.csv`):

| type, D = 10 | l | rightmost reproduced Re λ + l | bar |
|---|---|---|---|
| tensor | 2, 4, 8 | −0.00006, +0.023, −0.027 | met |
| tensor | 12, 16, 24 | none reproduced | |
| vector | 8, 12 | −0.00001, −0.043 | met |
| vector | 2, 4 | +0.761, +0.913 | **missed** |

Vector l = 8 = n is the exact static mode (A_all_modes_wave_grid.md, section 4). The vector rates at l = 2 and 4 are a
complex pair and a real rate near 1 − l, as that note says (−1.239 ± 1.597i, −3.087). For D = 4 the grid reproduces
nothing (vector l = 2, Nx 28, M 24; the pair −0.683 ± 1.668i of the note needs its 16-grid cluster), and l ≥ 4 was not
run there.

The real family: tensor l = 4 gives −3.977 and −4.942, l = 8 gives −8.027 and −8.883; vector l = 2 gives −1.987 and
−2.882, l = 8 gives −8.0000 and −8.918. Steps 0.965 and 0.856 (tensor l = 4, 8) and 0.895, 0.917, 0.919 (vector l = 2,
4, 8), against the flat 1 and the cone's 1 − x = 0.680. So the cone's exponent does not set the spacing. The first rate
is −l to within 0.03 where reproduced; for the first solution at D = ∞ and D ≥ 200 it is −l to 5×10⁻⁴ for l up to 100
([A_all_modes_tensor.md](../proof/A_all_modes_tensor.md), *proved* at D = ∞: the equation depends on λ and l only
through λ + l). The **law** the table shows is the flat one, λ ≈ −l − k with shifts of 0 to 0.12 for k ≤ 1, and its
source is the regular solution r^l at the center and the radial series that makes the steps, which the echo bends only
by a few percent. That is a description, not a derivation: the shifts and the steps at l ≥ 8 rest on single-grid rates
with changes up to 0.03, and nothing at D = 4. A ring would give Im λ ≡ lΩ mod ω; the reproduced real rates have Im λ =
0 to 2×10⁻⁵ at l = 2, 4, 8, which a common Ω would need to be a multiple of ω/2. The folded Im λ of the table cannot
test a swing at higher l, so my written bar on |Im λ| was not testable.

## 6. The spherical growing rates (item 4)

At D = ∞ the test field has no rays, and at finite D none circle, so the chain of [CHAIN_BEND.md](CHAIN_BEND.md) is not
a ring ladder −(j + ½)Λ + ilΩ. The one ray that stays, the cone's, has exponent 1 − x, and the chain's step at D = ∞ is
not 1 − x (0.538 + 1.051i against 1), so the cone's exponent does not give the step either. What follows is only a
negative: the evenly spaced, bent chain is not set by a ray, and what sets it is still open.

## 7. Forecasts and what is left

| forecast, written before its run | outcome |
|---|---|
| no ray alive after 24 half echoes at every D; no fixed point of P or P² | met (last exit 3 to 4); two earlier runs of the survey missed it at D = 4 for the reason in section 3 |
| rightmost reproduced rate of every l within 0.5 of −l | tensor met, vector missed at l = 2, 4 |
| \|Im λ\| at l = 24 above 5ω as the sign of a swing | not testable (folded; no l = 24 rate reproduced) |

Not done: solutions 2 and up at any D; what caught light means for waves; x > 1 (the stored states end at the cone; the
exterior is the chart of `outer_patch.py` and the ray equations there are not written); an enclosure instead of a grid;
l ≥ 12 at D = 10 with a finer grid; D = 10 to 30; solution 2. Nothing found wrong in the notes; the tensor l = 2 pair at
D = 10 (−1.883 ± 0.975i) passes the 16-grid cluster of A_all_modes_wave_grid.md and misses the two-grid bar used here
(change 4.7×10⁻²).

## 8. Prior work (read as search results only; no paper was read in full)

- Cardoso, Miranda, Berti, Witek, Zanchin, Phys. Rev. D 79, 064016 (2009), arXiv:0812.1806: the Lyapunov exponent of
  circular null geodesics and the eikonal quasinormal modes; stationary, spherically symmetric, asymptotically flat. It
  has no time-dependent or self-similar metric. Formula (11) is the check of `static`.
- Martín-García and Gundlach, gr-qc/0304070: radial null geodesics invariant under the symmetry are the similarity
  horizons; no rays with angular momentum.
- Gundlach, Hilditch, Martín-García, arXiv:2507.07636: the surface gravity of the horizons, as used in section 4 (cited
  in CONNECTION_LAWS.md; not re-read here).
- Olabarrieta, Ventrella, Choptuik, Unruh, gr-qc/0110049: critical collapse with angular momentum; no ray analysis.
- Three searches for photon orbits or light rays in critical collapse found nothing. This is not a claim that nothing
  exists.

Commands: `light_rays.py derive|flat|static|planted|cone|waves` (docstring lists the rest and the files they write).
