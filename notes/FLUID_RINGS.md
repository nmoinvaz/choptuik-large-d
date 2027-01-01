# Light rings in the critical collapse of a perfect fluid (#1335)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). The fluid has
P = kρ in D = 4 and the solution is the regular, sonic-analytic, continuously self-similar one (Evans and Coleman's at
k = 1/3). Code [fluid_rings.py](../solver/newmath/fluid_rings.py), graph script
[plot_fluid_rings.py](../solver/newmath/plot_fluid_rings.py), tables `solver/newmath/fluid_rings_*.csv`. The equations
and the variables w, v, z, q are those of [fluid_css.py](../solver/matter/fluid_css.py). The scalar case is in
[CORE_RINGS.md](CORE_RINGS.md). Raw output: `I1335-fluidrings-dh170` of the second raw-data repository.

**Verdict (*numerical evidence*).**

- **V has no level point, so the solution has no light ring, at any k from 0.01 to 0.88.** V = −ξ²/r² falls from
  infinity at the center to zero at the similarity light cone. At each of 89 values of k the largest slope of V in ln r
  is negative. The least steep of them is −1.0283, at k = 0.84, so no solution comes near a level point.
- **Light turns at most 1.206 times around the center before it leaves through the cone** (k = 0.49). At k = 1/3 it is
  1.0957. Flat space gives 0.5. There is no trapping, and no apparent horizon (2m/r stays below 0.4947).
- **The test can find rings.** The same code finds the one ring of a static black hole at r = 3M with
  V = 1/27 M⁻², and the four rings of a planted ripple, as a dip and a hump in turn.

![V against r at seven values of k, the number of level points against k, and the most turns against k](../solver/newmath/fluid_rings.svg)

## 1. The ring function

Light does not see a conformal factor, and the scaling field ξ = t ∂ₜ + r ∂ᵣ is a Killing field of ds²/r² in a
self-similar solution. As in a static metric, a ray stays at one place of the scaled picture, with x = r/s and s the
proper time left at the center, where

```math
V=-\frac{\xi^2}{r^2}=\frac{\alpha^2}{x^2}-a^2=\frac{q\,(1-z^2)}{z^2},\qquad q=a^2,\quad z=\frac{a x}{\alpha},
```

has an extremum. A minimum is a stable ring (a dip) and a maximum an unstable one (a hump). A ray at rest in the scaled
picture has V = E², so a ring needs V ≥ 0. That is the inside of the similarity cone z < 1, where ξ is timelike. V is
infinite at the center (1/x² − 1 in flat space) and zero on the cone. The scalar core of CORE_RINGS.md has rings because
its V runs out to a positive constant and ripples about it. Here V meets zero at a finite x, with no constant to ripple
about.

## 2. The solution at k = 1/3 (`solve`, `profile`)

The variables are w = 4πr²ρ, v, z and q. The sonic point is found by the order-by-order series, the regular center by
its series, and y = z_s/√k by a root of the defect of the two at z = 0.05 (`solve`).

| quantity | value | check |
|---|---|---|
| y = z_s/√k | 0.86115261851204 | arb solver (`fluid_css_solve.py`, 128 bits) 2.8×10⁻¹⁴ |
| R₀ (w ≈ R₀x² at the center) | 8.901323277782 | arb solver 3.0×10⁻¹² |
| q_s, q_s w_s at the sonic point | 1.8614267225711, 0.3256889 | closed forms of Koike–Hara–Adachi 4.4×10⁻¹⁶, 6.7×10⁻¹⁶ |
| similarity cone, x_c | 3.1442507265 | V = 6×10⁻¹⁶ there |
| largest dV/d ln x | −1.836653 | at the cone |
| largest 2m/r | 0.477628 at r/s = 0.628 | no apparent horizon |
| q: constraint against integrated | 3.1×10⁻¹³ | |

The exponent κ = 2.81055255, 1/κ = 0.35580192 is the stored and published value (HARMONY.md; Koike, Hara and Adachi).
It is not recomputed here.

## 3. Light rays (`rays`)

Null rays of the computed metric, from the effective potential (dx/dσ)² = (E² − V)/(αa)², dφ/dσ = 1/x², with E the
conserved ratio of energy to angular momentum. A ray that comes in from the cone, turns at the smallest radius and
leaves sweeps twice the angle of one side. The turns are that angle over 2π. The independent check integrates the scaled
Hamilton equations, which share only the metric functions with the potential: the two angles agree to 1.6×10⁻⁹.

| ray at k = 1/3 | result |
|---|---|
| at rest at r/s = 0.943, 1.887, 2.830 | each leaves monotonically through the cone |
| E → ∞ | 0.5020 turns, flat space 0.5 |
| E → 0 | 4.7×10⁻⁴ turns |
| most turns | 1.095677 at E = 3.23635, turning point r/s = 0.4395 |

## 4. All k from 0.01 to 0.88 (`track`, `scan`)

y is followed in k from 1/3 up in steps of 0.01 to 0.88 and down to 0.01, with 89 solutions in all. For k ≥ 0.11 the
regular center is the series of 12 terms at z = 0.05. Below it R₀ is large, the series is lost to rounding, and the
center is a series of 4 terms at R₀x² = 10⁻⁵ followed by the ODE out to z = 0.02. Both ways give the same y at
k = 0.2 and 0.1 to better than 3×10⁻¹³, against the arb solver.

| k | y = z_s/√k | x_c | largest 2m/r | most turns | largest dV/d ln x | level points |
|---|---|---|---|---|---|---|
| 0.01 | 0.735680 | 1.0924 | 0.0472 | 0.51863 | −2.0215 | 0 |
| 0.05 | 0.730519 | 1.5238 | 0.1889 | 0.60031 | −2.0677 | 0 |
| 0.1 | 0.738111 | 1.8325 | 0.2989 | 0.70033 | −2.0674 | 0 |
| 0.2 | 0.780711 | 2.5568 | 0.4152 | 0.88814 | −1.9868 | 0 |
| 1/3 | 0.861153 | 3.1443 | 0.4776 | 1.09568 | −1.8367 | 0 |
| 0.49 | 0.951031 | 3.0928 | 0.4946 | 1.20602 | −1.6300 | 0 |
| 0.6 | 0.995518 | 2.6754 | 0.4873 | 1.13742 | −1.4454 | 0 |
| 0.7 | 1.018244 | 2.1800 | 0.4712 | 0.95580 | −1.1983 | 0 |
| 0.84 | 1.023120 | 1.5655 | 0.4363 | 0.59910 | −1.0283 | 0 |
| 0.88 | 1.019690 | 1.4471 | 0.4238 | 0.52508 | −1.0529 | 0 |

`fluid_rings_scan.csv` has every k. The constraint drift is at most 6.6×10⁻¹³. At k = 0.75 to 0.88 the chain
reproduces `solver/matter/data/fluid_css_ec_branch.csv` (14 rows) to dy ≤ 3.6×10⁻¹⁵ and dR₀ ≤ 9.4×10⁻¹². The largest
2m/r is 0.4946 at k = 0.48, so a fluid with k near one half comes closest to an apparent horizon without having one.
The turns are largest there too, and fall towards 0.5 at both ends of the range.

## 5. What follows and what does not

- **Follows.** For a radiation fluid, and every k from 0.01 to 0.88, the self-similar critical solution has no light
  ring: no light circles the center at a steady radius, stable or unstable. Light that passes near the center bends by
  up to about 1.2 turns, and leaves. No apparent horizon forms in the solution.
- **Does not follow: that a real collapse looks like this.** The solution is the limit of a collapse tuned to the
  threshold. A collapse follows it only over a range of scales that is set by how close the collapse is to the
  threshold, and the solution exists only inside its similarity cone. A collapse in the early universe is not tuned to
  the threshold, so nothing here says how much of it lies near this solution.
- **Does not follow: that light could be seen.** The early universe was opaque until decoupling. The rays here are null
  geodesics of the metric, as if light did not couple to the fluid. Light in a plasma does not travel freely. This note
  claims no observation and computes nothing about the early universe.
- **Does not follow: that no ring exists in any collapse.** The scalar case has rings at a steady rate κ² > 8/(10 − D)
  (CORE_RINGS.md). That condition does not carry over to the fluid, which has no constant rate, and the fluid result
  here rests on the computed V alone.
- **Not claimed: novelty.** The solution is that of Evans and Coleman [^ec] and of Koike, Hara and Adachi [^kha], and
  the k range is Maison's [^ma]. Whether V of this solution has been tabulated before has not been looked up, and
  [LIT_REVIEW.md](LIT_REVIEW.md) has no entry on light rings of a fluid.

[^ec]: C. R. Evans and J. S. Coleman, PRL 72, 1782 (1994), gr-qc/9402041: exponent 0.36 for k = 1/3.
[^kha]: T. Koike, T. Hara and S. Adachi, PRL 74, 5170 (1995), gr-qc/9503007, and PRD 59, 104008 (1999), gr-qc/9607010:
1/κ = 0.35580192 at k = 1/3, closed forms of the sonic point (equations 4.8 and 4.9).
[^ma]: D. Maison, PLB 366, 82 (1996), gr-qc/9504008: k from 0 to 0.88, the exponent from 0.1143 to 0.8157 for k = 0.01
to 0.888. As quoted in the description of #1335. The paper was not read for this note, which does not compute the
exponent.

## 6. Predictions and outcomes

| prediction, written before its run | outcome |
|---|---|
| the solve at k = 1/3 matches the stored Evans–Coleman numbers to 8 digits, in minutes | held: dy 2.8×10⁻¹⁴ against the arb solver |
| V falls with no level point at k = 1/3 (70 %) | held |
| light turns less than one half per side at k = 1/3 (flat: one quarter) | **missed**: 0.548 per side (1.0957 turns in all) |
| no ring at most k | held, and at every k |
| rings may appear at small k, 40 % that some k has a pair | **missed**: none at any k, and the slopes at small k are as steep as any (−2.07 at k = 0.05) |
| the chain up to 0.88 reproduces the stored branch to 10⁻⁹ in y | held: 3.6×10⁻¹⁵ |
| the chain down may lose the root below k ≈ 0.05 | **missed** as a loss of the solution: the root is there down to 0.01. The series center did fail below 0.11, and the ODE center replaced it |
| 6 to 15 s per k | **missed**: 38 s per k going up (55 values in 35 min), about 40 s going down |

## 7. Checks

| command | a plain run | mutation, exit 1 |
|---|---|---|
| `solve` | the solve at k = 1/3 agrees with Koike–Hara–Adachi, the arb solver and the stored branch | `q`, `Lz`, `Nw`, `NV`, `Dt` |
| `profile` | section 2, no level point | |
| `controls` | flat space, the static black hole, the planted ripple | `flat`, `schw`, `planted` |
| `rays` | section 3 | `factor` |
| `track --dir=up`, `--dir=down` | 14 of 14 rows agree with the stored branch | |
| `scan`, `merge`, `curves` | every tracked k is scanned | |
| `plot_fluid_rings.py --check` | the SVG is current | `plot_fluid_rings.py --mutate=drop` |

The mutations flip a sign or a factor in a metric function or the equations. `solve` fails each by the comparison with
the closed forms, the arb solver or the stored branch, or by losing the root (`q`, `NV`). The ring count of `scan` is
tested by the planted ripple and the black hole of `controls`, not by a mutation of `scan` itself.

```bash
python3 solver/newmath/fluid_rings.py solve         # also --k=0.1 and --k=0.2
python3 solver/newmath/fluid_rings.py profile
python3 solver/newmath/fluid_rings.py controls
python3 solver/newmath/fluid_rings.py rays
python3 solver/newmath/fluid_rings.py track --dir=up        # about 35 min
python3 solver/newmath/fluid_rings.py track --dir=down      # k = 0.33 to 0.01, about 1 h
python3 solver/newmath/fluid_rings.py scan --part=0/3 --outdir=<dir>    # parts 0, 1, 2
python3 solver/newmath/fluid_rings.py merge --indir=<dir>
python3 solver/newmath/fluid_rings.py curves
python3 solver/newmath/plot_fluid_rings.py --check
```

`fluid_rings_arb.csv` holds the three solves of the arb solver. The one at k = 1/3 is the output of
`python3 solver/matter/fluid_css_solve.py 1/3 0 -0.86 -0.87 0.05 20 arb_k13.json` (30 s; the rerun gives the same
digits). The cross-checks at k = 0.2 and 0.1 are `fluid_css_solve.py 0.2 0 -0.7806 -0.7808 0.05 20 OUT.json` and
`fluid_css_solve.py 0.1 0 -0.7380 -0.7382 0.02 20 OUT.json 20`. `track` writes `fluid_rings_track_up.csv` and
`fluid_rings_track_down.csv` (`--outdir`, `--resume=1`, `--kmax`), and `scan` and `merge` read them from `--indir`.

**Not done.** The critical exponent was not recomputed, and Maison's table was not compared. The arb solver found no
sign change in its bracket at k = 0.02, so k below 0.1 has no independent solve, and rests on the ODE center and its
smooth track in k. The defect at the root is at most 6×10⁻¹¹ (k = 0.86) and the constraint drift at most 6.6×10⁻¹³. The
turns at E → ∞ were computed for k ≤ 0.67 only (`nan` above). Other branches (the B branch and Hunter's solutions of
`solver/matter/data/`) and D ≠ 4 were not looked at. Whether V has a level point outside the similarity cone does not
matter for rings (V < 0 there) and was not computed.
