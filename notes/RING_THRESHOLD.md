# RING_THRESHOLD: does a black hole start to form when the first light ring appears? (#1335)

**Verdict (numerical evidence):** see section 9. The idea is tested in three meanings of "ring": a ring of the spacetime
held still (a static slicing, as in the two papers), a ring of the collapse run on the outgoing null cones, and the
angle a light ray turns in the real, changing spacetime. Every number below is printed by
`solver/newmath/ring_threshold.py` (float64 only, no 80-bit `np.longdouble`; each command's exit code is in section 8)
or by `solver/newmath/ring_threshold_draw.py`.

Our field is a massless scalar in empty space, in D spacetime dimensions. It is not a radiation fluid in an expanding
universe. Where a statement of the papers is about that fluid, this note says so and does not carry it over.

## 1. What was asked

Ianniccari, Iovino, Kehagias, Perrone and Riotto (arXiv:2404.02801, PRL 133, 081401; below IIKPR) relate the threshold
of black hole formation to the first circular null geodesic. Hod (arXiv:2409.07517, PRD 110, 064036) applies that to a
scalar field at D = 4. The task: for the scale-invariant (critical) collapse of a scalar field at D = 3.4 to 10, does a
black hole start to form when the first light ring appears?

## 2. What the two papers claim

| | IIKPR (2404.02801) | Hod (2409.07517) |
|---|---|---|
| matter | radiation fluid, p = ρ/3 | massless scalar field |
| spacetime | expanding universe, superhorizon perturbation | D = 4, asymptotically flat |
| moment | the initial data (initial radial velocity neglected) | the spacetime held still at one moment (static, α = α(r)) |
| quantity | ring condition 10 C(r_c) + r_c C′(r_c) = 6 with C = 2m/r, giving C(r_c) ≈ 0.6 (k ≪ 1) and ≈ 0.5 (k ≫ 1) | largest m/r = 6/25 = 0.24 in the marginal case, against C ≃ 0.265 from simulations at the threshold |
| quality as stated | numerical fit tends to 2/3 as q → ∞; the correspondence fails for q ≪ 1 and the two critical values depart for q ≫ 1; second claim γ = 1/λ ≈ 0.35 (λ ≃ 2.9) against 0.35 to 0.37 | agreement "to within about 10 %" |

Both papers hold the spacetime still. IIKPR's ring is a property of the initial data. Hod's is the marginal case α″ = 0
at the ring, with the field relation r α′/α = r a′/a + (D − 3)(a² − 1) of the polar-areal gauge at D = 4. The first has
a fluid, the second a scalar field, and neither runs a collapse in D ≠ 4.

## 3. Hod's estimate in D dimensions

With n = D − 2 and C = (1 − a⁻²)/2 = m/r, expanding C to second order about the ring (C″ with its factor ½), the
marginal case gives the largest compactness

```math
C_{max} = \frac{2(D-1)}{(2D-3)^2}
```

`ring_threshold.py hod` derives it with sympy and prints 6/25 at D = 4 (`--mutate=n`, the exponent one too low, exits
1).

| D | 3.4 | 3.5 | 3.8 | 4 | 5 | 6 | 10 |
|---|---|---|---|---|---|---|---|
| C_hod | 0.33241 | 0.3125 | 0.26465 | 0.24 | 0.16327 | 0.12346 | 0.062284 |

The printed equation 17 of the paper has no ½ on C″, and 6/25 needs it; the derivation here uses the expansion with the
½. IIKPR writes C = 2m/r, twice this C. The table is `ring_threshold_hod.csv`.

## 4. Held still, at every D

The stored echoing solution has the metric ds² = e^(−2τ) [−α² dτ² + a² (dx − s x dτ)² + x² dΩ] in x = r/(−t), τ =
−ln(−t). At one τ, a, α are frozen. Freezing needs a choice of the time vector, a one-parameter family s: s = 0 is the
static slicing of the two papers, s = 1 the self-similar frame of `light_trap.py`, and s = 0.5 lies between. A ring is a
zero of the radial force at a fixed x; the indicator is M_s = 1 − R_f x²/α, and a ring exists at that moment exactly
when the largest M_s over x reaches 1 (at s = 0, M_0 = r α′/α, Hod's condition). `held` checks the field relation on
every sample before using it.

Solution 1, 384 moments over the half echo T = π/ω, from the finest stored state of each D
(`ring_threshold_held.csv`, `ring_threshold_echo.csv`; the share is the part of the half echo with M ≥ 1 somewhere):

| D | share open s = 0 | s = 1 | largest M, s = 0 | s = 0.5 | s = 1 | C_max over the echo | C_hod |
|---|---|---|---|---|---|---|---|
| 3.1 | 0.872 | 0.865 | 3.723 | 3.658 | 3.894 | 0.4825 | 0.4101 |
| 3.4 | 0.740 | 0.727 | 1.840 | 1.832 | 1.922 | 0.3991 | 0.3324 |
| 3.5 | 0.698 | 0.680 | 1.656 | 1.651 | 1.727 | 0.3723 | 0.3125 |
| 3.8 | 0.573 | 0.526 | 1.342 | 1.338 | 1.378 | 0.3032 | 0.2646 |
| 4 | 0.484 | 0.424 | 1.221 | 1.215 | 1.235 | 0.2664 | 0.2400 |
| 4.25 | 0.359 | 0.281 | 1.113 | 1.105 | 1.100 | 0.2289 | 0.2148 |
| 4.5 | 0.203 | 0 | 1.034 | 1.024 | 0.996 | 0.1988 | 0.1944 |
| 4.75 | 0 | 0 | 0.973 | 0.960 | 0.910 | 0.1745 | 0.1775 |
| 5 | 0 | 0 | 0.923 | 0.907 | 0.837 | 0.1546 | 0.1632 |
| 6 | 0 | 0 | 0.787 | 0.763 | 0.618 | 0.1025 | 0.1234 |
| 10 | 0 | 0 | 0.570 | 0.518 | 0.205 | 0.0374 | 0.0622 |
| 40.02 | 0 | 0 | 0.242 | 0.134 | 0 | 0.0031 | 0.0131 |
| 67.74 | 0 | 0 | 0.156 | 0.038 | 0 | 0.0011 | 0.0076 |

(The full table has 25 values of D from 3.1 to 67.74. The largest M at D above 10 comes at the edge of the scan, x =
0.95, so those entries are lower bounds.)

What survives the change of slicing:

- **Rings exist at D ≤ 4.5 in the static slicing and at D ≤ 4.25 in the self-similar one**, for part of every echo. The
  share of the echo falls with D from 0.87 (D 3.1) to 0.20 (D 4.5) at s = 0.
- **The largest M falls through 1 between D 4.5 and 4.75 at s = 0 and between D 4.25 and 4.5 at s = 1.** `cross`
  interpolates the D at the crossing: 4.639 (linear) and 4.630 (quadratic) at s = 0, 4.593 and 4.586 at s = 0.5, 4.490
  and 4.489 at s = 1 (`ring_threshold_cross.csv`). This is an interpolation between stored states, not a bracket of the
  D at which a ring disappears: the bracket is the pair of D in each row.
- **Past D 5 the ring is gone in both slicings, and the slicing decides how fast M falls.** At D 10, M is 0.57 at s = 0
  and 0.20 at s = 1. The statement "there is a ring at D" has no slicing-independent meaning for a held-still metric.
  The statements that hold in both are "rings at D ≤ 4.25" and "no ring at D ≥ 4.75".
- **C_max of the echo against Hod's value.** At D = 4 the echo's largest m/r over the half echo is 0.2664, against Hod's
  numerical 0.265 from collapse runs and his analytic 0.24. Hod's value is below the echo's at D ≤ 4.5 and above it at D
  ≥ 4.75.

Solution 2 (`ring_threshold_held_s2.csv`): at D 4.13125, 5.03125, 8 and 12 the share is 1.0 at every s, and the largest
M is 21.8, 17.1, 10.9 and 8.3 at s = 0 (66.4, 51.2, 31.7 and 23.7 at s = 1), always at the scan edge x = 0.95, so these
are lower bounds. Solution 2 has a held-still ring at every D tested. Its states at D 3.73 (where the note RING_END.md
puts the end of its closed rings) are not stored, so the range D 3.4 to 4 is not covered for solution 2.

## 5. In the collapse, on outgoing null cones

The program is the null-cone code of the branch `wip/i1331-nulledge` (`solver/matter/null_collapse`, float64 Rust; the
build is not committed here, and this task's private copy adds `--nr --npsi --kexit --dspawn --cstep --stopm` and the
ray output). The metric is ds² = −g e^(−2δ) du² − 2 e^(−δ) du dr + r² dΩ_n, n = D − 2, and a black hole is declared when
max(1 − g) ≥ 0.9.

**The indicator on the cone slice.** Held still, the static extension of the cone slice has

```math
M = \frac{r\alpha'}{\alpha} = \frac{(n-1)(1-g)}{2g} + r^2 \phi_r^2 ,
```

and a ring exists at a moment where M ≥ 1. g counts all the energy inside r on the cone, outgoing energy included, so M
can reach 1 for data that disperses. `p_ring` is the smallest strength p at which the largest M over the run first
reaches 1, and p* the smallest p that forms a black hole. M ≥ 1 holds in every black-hole run, so p_ring ≤ p*; the
difference is the quantity 1 − p_ring/p*. Both are bracketed by bisection (p* to 10⁻¹⁰ relative at N = 160).

Three families of initial data φ(0, r), at N = 160 nodes per e-fold of resolution
(`ring_threshold_pstar.csv`; a bracket is [largest p without, smallest p with]):

| case | p* bracket | p_ring bracket | 1 − p_ring/p* | first M ≥ 1 at u |
|---|---|---|---|---|
| gauss p e^(−r²), D 4 | 1.19082831759, 1.19082831768 | 1.10387611929, 1.10387611939 | 0.07302 | 0 (initial data) |
| shell p [e^(−(r−2)²) + e^(−(r+2)²)], D 4 | 0.295955586480, 0.295955586503 | 0.294510441111, 0.294510441134 | 0.004883 | 5.1232 |
| gauss p e^(−r²), D 5 | 1.00990448938683, 1.00990448947996 | same as p* | −9.2 × 10⁻¹¹ | 2.1247 |

- **Gaussian, D 4.** The ring is in the initial data (M ≥ 1 at u = 0). p_ring is 7.3 % below p*: close, not exact.
- **Shell, D 4.** p_ring is 0.49 % below p*. The ring appears at u = 5.12, in a run that disperses (the largest M of
  that run comes at that u, so it is not a ring of the initial data). The cause was not looked into.
- **Gaussian, D 5.** There is no precursor: the first M ≥ 1 is in the black-hole runs themselves, at the threshold to
  within the bracket (−9.2 × 10⁻¹¹ is below the bracket's resolution). So the ring appears when the black hole does.
- **Convergence of p* for gauss D 4** (`ring_threshold_pstar_conv.csv`, written by `conv`): the brackets at N = 80, 160,
  320 and at half the time step at N = 160 (`--cfl 0.25`) agree to 6.9 × 10⁻⁸ (N 80) and 0 (N 320, cfl 0.25; their
  brackets are 6.4 × 10⁻⁸ wide and contain the N = 160 bracket). The null-cone note's values for the same family, p* =
  1.1908283176707 (N 160) and 1.1908283119 (N 320), lie in these brackets (`summary` and `conv` check).

Forecast against outcome (`forecast.md`, written before any bisection run; 8 pilot runs of the Gaussian at N 80 came
before it and are disclosed there): the gauss D 4 p_ring and the ratio fell inside the forecast ranges and p* (1.1908)
was just above the range's top (1.19); the shell's p*, p_ring and ratio all missed (p* 0.296 against a forecast 0.9, 0.6
to 1.3); the D 5 p_ring fell inside its range and p* (1.0099, forecast 1.6) and the ratio missed. The forecast
expectation "p_ring < p* where solution 1 has held-still rings, so a good estimate and not exact" held for the D 4
Gaussian only. For the shell it was right in sign and wrong in size, and at D 5 there is no gap at all.

## 6. The slicing-independent criterion: how far a light ray turns

A light ray sent out on the real, changing spacetime of a run near the threshold either leaves after turning an angle
that stays bounded or circles without bound if the closed ring of the echoing solution is felt. The program spawns rays
when the logarithm of the feature scale of the field drops by 0.25 (12 radii, 120 directions each, `--nr 12 --npsi 120`)
and follows each until it leaves. `angles` runs at p = p* (1 − 10^−k) for k = 1 to 9 and records the largest angle over
all rays that leave, in units of π (`ring_threshold_angles_*.csv`).

| case | k = 1 | k = 3 | k = 6 | k = 9 | rays turning ≥ 2π at k = 9 |
|---|---|---|---|---|---|
| gauss D 4 | 1.121 | 1.836 | 1.8796 | 1.8796 | 0 |
| shell D 4 | 1.167 | 1.920 | 2.0663 | 2.0666 | 6 |
| gauss D 5 | 1.026 | 1.461 | 1.4852 | 1.4852 | 0 |

At D 4 and D 5 the angle levels off between k = 5 and 6 at 1.88π, 2.07π and 1.49π, and does not grow when p is brought a
further factor 10³ closer to p*. At D 4 and D 5 the largest angle is below 2π for the Gaussian and a little above 2π for
six rays of the shell. This matches RING_END.md: no closed ring in the real spacetime above D 3.4627. The section on D
3.4 follows.

## 7. D = 3.4

D 3.4 is below the D 3.4627 of RING_END.md, where solution 1 has closed rings, so the turning angle is expected to grow
without bound as p → p*. D 3.4 (n = 1.4) is a hard case for the program: each echo shrinks the field by e^(Δ) ≈ 29, and
the grid loses resolution within 2 to 3 echoes.

**Is the program sound here?** The period of the echoes is Δ = 3.366251788 (the known value at D 3.4). From the zero
intervals of the field, at N 320 and dispersal fraction 0.1, the first two echoes give 3.4226 (+1.67 %) and 3.3837
(+0.52 %). The third interval is cut short because dispersal ends the run (2.82, −16 %), so it is not a test. The
exponent γ is 0.1201 from 10 runs (`nc/tune.py val`, not a committed script). So D 3.4 at N 320 is sound for about two
echoes, and the angles below are a statement about those.

**Thresholds** (`ring_threshold_pstar.csv`, N 320, dispersal fraction 0.001 of this run's rule):

| quantity | bracket |
|---|---|
| p* | 1.50021206512451, 1.50021207885742 |
| p_ring | 1.19611821284518, 1.19611822178215 |
| 1 − p_ring/p* | 0.2027 |

p* is not converged in N: the bracket at N 160 (dispersal fraction 0.1) is 1.49874995, 0.098 % below the one at N 320.
p_ring was found at N 320 only. The ring is again in the initial data (u = 0), as for the Gaussian at D 4.

**Turning angle** (`ring_threshold_angles_gauss_1.4.csv`, N 320, p = p* (1 − 10^−k) with p* the upper bracket end;
`ring_threshold_angles_gauss_1.4_N160.csv`, N 160):

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| max angle / π, N 320 | 1.379 | 2.388 | 3.392 | 4.310 | 5.243 | 6.064 | 6.461 | 6.529 |
| max angle / π, N 160 | 1.380 | 2.388 | 3.392 | 4.311 | 5.234 | 5.954 | 6.202 | 6.238 |
| rays turning ≥ 2π, N 320 | 0 | 103 | 347 | 544 | 746 | 1007 | 1131 | 1506 |

For k = 1 to 4 the two resolutions agree to 0.1 %, and the angle rises by 0.9 to 1.0 π for each factor 10 closer to p*.
From k = 5 the two differ and the angle flattens (6.24π at N 160 from k = 8; 6.53π at N 320 and still rising at k = 8).
The level where it flattens depends on N, so it is a limit of the grid (2 to 3 echoes) and not a property of the
solution. The k = 9 run at N 320 did not disperse (p is inside the bracket (9 × 10⁻⁹ wide)), so the check fired and the
row is not in the table. For D 4 the same test, N 320 against N 160 at k = 4, 5, 6, gives 1.8750, 1.8792 and 1.8796π
against 1.8749, 1.8792 and 1.8796π, so the level of D 4 is not set by the grid (`angles_gauss_2_N320_k456.csv` in the
raw folder).

**Reading.** At D 3.4 the angle exceeds 2π for k ≥ 2 and keeps rising, to 6.5π, as far as the grid carries it, which is
what a closed ring in the real spacetime predicts (about one more half turn per decade). The one resolution check
available says the rise is the same at N 160 and N 320 until the grid runs out. At D 4 and D 5 the angle stops at 1.5π
to 2.1π and does not move with N. This is a difference in kind, but only the part of it below k = 5 is resolved at D
3.4.

## 8. Controls

Each control exits 1 for its own reason when broken on purpose (`--mutate=`). All commands run from the repository root.

| control | command | what it checks | passes | mutation, exits 1 |
|---|---|---|---|---|
| Hod at D 4 | `ring_threshold.py hod` | sympy gives 6/25 | yes | `--mutate=n` (exponent one too low) |
| Schwarzschild in D dimensions | `ring_threshold.py static` | the held-still search finds r_ph of the exact formula; a metric with no ring gives none; a known ring at 2^(−1/3) is found; at s = 1 the rings are at the extrema of V | yes | `--mutate=exp` (D − 3 one too high), `--mutate=noring` |
| ray integrator | `ring_threshold.py rays --schw=BIN` | swept angle against the exact Schwarzschild integral at n = 2 and 3, to 1e-5 (needs the private `schw` binary, not committed) | yes | `--mutate=n` |
| p* against the note | `ring_threshold.py summary --dir=.. --cases=..` | the p* bracket contains the null-cone note's value for gauss D 4 at N 160 and 320 | yes | `--mutate=ref`, `--mutate=flip` |
| bracket of the note | `ring_threshold.py pctl --nn=.. --bin=.. --work=..` | bump a of solution 1 at N 640 (the note's disp 0.001, p at 17 digits): black hole at 0.23159883770858869, dispersed at 0.23160243168559874 | yes | `--mutate=N` (N 320, where the note puts the change elsewhere) |
| convergence of p* | `ring_threshold.py conv --cases=..` | N 80, 320, cfl 0.25 against N 160 | yes | `--mutate=shift` |
| D of the crossing | `ring_threshold.py cross` | the interpolant has the level's value at the crossing | yes | `--mutate=level` |
| picture | `ring_threshold_draw.py --check` | every mark is where its table value puts it (1 px) | yes | `--mutate=point`, `--mutate=unit` |

The first run of `pctl` used the dispersal fraction 0.1 and failed on the black-hole side; the note's bracket was made
at 0.001. The second used p rounded to 10 digits and failed again, and the third, with all 17 digits, passed. The
verdict of this run at N 640 changes with a change of 7 × 10⁻¹² in p, so a control of it must carry every digit. The two
failed logs are kept in the raw folder as void.

Test of the radial points and the time step: N 80, 160, 320 and `--cfl 0.25` for gauss D 4 are in section 5. The
held-still table was sampled at two resolutions of the moments (`share_open_coarse`), which agree to 1e-5 in the largest
indicator at D 4.5.

## 9. Verdict

Held still, solution 1 has a ring at some moment of its echo for D up to about 4.6 (the interpolated crossing is 4.63,
4.59 and 4.49 for s = 0, 0.5 and 1; the largest M at D 4 is 1.22) and none from D 4.75 on in either slicing, where Hod's
estimate for the compactness at a ring (0.24 at D 4) is below the echo's own largest (0.27) up to D 4.5 and above it
from D 4.75. In the collapse, a ring of the cone-slice indicator appears before the black hole does by 7.3 % of p*
(Gaussian, D 4), 0.49 % (shell, D 4), 0 within 10⁻¹⁰ (Gaussian, D 5) and 20 % (Gaussian, D 3.4, N 320, p* not converged
in N), so the idea is a close estimate of p* in these cases and exact in none, and what it predicts at D 5 is not a
held-still ring of the stored solution, since that has none. For the criterion that does not depend on slicing, the
largest turning angle of a light ray levels off at 1.88π, 2.07π and 1.49π at D 4 and D 5 (same at N 160 and N 320 for D
4), so a black hole forms there without a closed ring in the real spacetime, while at D 3.4 it keeps rising by about π
per factor 10 of 1 − p/p* up to 5.2π before the grid, with only about two echoes resolved, sets its own limit.

## 10. What is not done, and cautions

- The D 3.73 states of solution 2 are not stored, so solution 2 has no held-still result between D 4.13 and D 3.4.
- The D 4.5 state (`lift1231_D4.5000_M96`) and the D 4.75 state (run to |F| 1.1e-12 at M 128, per the folder README of
  `I1231-macm3b`) have a lower accuracy than the rest; the D 4.5 largest M agrees between two moment resolutions to
  1e-5.
- The ring indicator on the cone slice counts outgoing energy (section 5). It is not the same quantity as the held-still
  M of the stored solution.
- The collapse programs are float64 and the N = 160 run is at one resolution per case; p* of gauss D 4 is converged to 7
  × 10⁻⁸ and p* of D 3.4 is not (section 7).
- `notes/NEAR_SECOND_NULL.md` is on `wip/i1331-nulledge` only; its values are read from there.

## 11. Files and commands

```
solver/newmath/ring_threshold.py          every command above
solver/newmath/ring_threshold_draw.py     ring_threshold.svg (--check)
solver/newmath/ring_threshold_hod.csv     Hod's C_max at 13 D
solver/newmath/ring_threshold_held.csv, ring_threshold_echo.csv, ring_threshold_held_s2.csv, ring_threshold_cross.csv
solver/newmath/ring_threshold_pstar.csv, ring_threshold_pstar_conv.csv, ring_threshold_angles_*.csv
```

Raw output: `I1335-ringidea-dh370` of the second raw-data repository (logs, jsonl, the held-still sample tables, the
private patch of `null_collapse` as a diff, `forecast.md`).

Papers: [IIKPR](https://arxiv.org/abs/2404.02801), [Hod](https://arxiv.org/abs/2409.07517).
