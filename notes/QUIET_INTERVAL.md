# Do solutions 2, 3 and 4 share one reversal of the field? (#1326)

**Verdict.** On the past light cone, yes. At D 4 solutions 2, 3 and 4 have one reversal, and between two reversals the
field sits at the static value $`|d\phi/d\ln r| = 1/\sqrt2`$. Their periods differ by the length of that quiet
interval. At the center, no: the pulse keeps sharpening from solution 2 to 4 and no interval is flat, so the bar set
for the overlay is missed there. The limit $`k\to\infty`$ was therefore not posed, and the step of the period is not
explained. Status: *numerical evidence*, three solutions at one D.

![Solutions 1 to 4 at D 4 aligned at one reversal, on the past light cone and at the center](../solver/newmath/quiet_interval.svg)

## 1. The clock and the normalization

rtshoot's states use the metric and fields of [RT_FORMULATION.md](RT_FORMULATION.md), section 1. At the center
$`\xi = 0`$ the metric gives $`g_{tt} = -e^{-2\zeta}`$, and $`\omega_3^\pm = D^\pm\zeta \mp \mu`$ with
$`D^\pm = \pm\partial_t + \mu\partial_\xi`$ there. So, with $`d_3 = \omega_3^+ - \omega_3^-`$ and
$`d_4 = \omega_4^+ - \omega_4^-`$:

```math
N = e^{-\zeta(t,0)},\qquad \frac{d\ln N}{dt} = -\left(\mu + \frac{d_3}{2}\right),\qquad T = \int_t^\infty N\,dt,\qquad
\frac{d\phi}{d\ln T} = -\frac{d_4}{2\sqrt2}\,\frac{T}{N}.
```

T is the proper time left at the center. The $`\sqrt2`$ is between the RT scalar and the one here, which has
$`R_{ab} = 2n\,\partial_a\phi\,\partial_b\phi`$, n = D − 2.

On the past light cone $`\xi = 1`$ the areal radius is $`r = e^{-\zeta}/\rho`$ with $`\rho = \mu + Q(t,1)`$,
$`\partial_t\zeta = \mu - \omega_3^-`$ and $`\partial_t\phi = -\omega_4^-/\sqrt2`$. In hp's polar gauge the same
derivative is the horizon datum: $`d\phi/d\ln r = m(\tau, 1)`$.

Both were checked on solution 1 at D 4, rtshoot (M 48) against hp (M 192). The periods differ by 4.4×10⁻¹⁶.

| Quantity | Largest difference | Bar |
|---|---|---|
| $`d\phi/d\ln T`$ at the center | 2.1×10⁻¹² | 10⁻⁶ |
| $`d\phi/d\ln r`$ on the cone | 3.1×10⁻¹³ | 10⁻⁶ |

The opposite sign of $`d_3`$ misses by 1.24 and a missing $`\sqrt2`$ by 0.97.

## 2. The overlay

Each solution is shifted so that its rising zero of $`d\phi/d\ln(\text{clock})`$ is at 0. The table has the largest
difference between neighbors over −1.5 to +1.5. The bar was a fall by 2 from the pair (2, 3) to (3, 4).

| Place | (1, 2) | (2, 3) | (3, 4) | Fall | Bar |
|---|---|---|---|---|---|
| past light cone | 0.407 | 0.0205 | 0.0024 | 8.6 | met |
| center | 1.154 | 0.386 | 0.286 | 1.35 | missed |

**What differs at the center.** The pulse:

| Solution | slope at the zero | least value | largest value | value at −1.5 |
|---|---|---|---|---|
| 1 | 18.9 | −2.33 | 2.08 | −2.07 |
| 2 | 22.4 | −2.57 | 2.17 | −1.25 |
| 3 | 27.1 | −2.90 | 2.32 | −1.47 |
| 4 | 30.8 | −3.15 | 2.43 | −1.71 |

The differences still fall, so a limit at the center is not excluded. Three solutions cannot decide it.

**Controls.** Aligning at the largest value instead of the zero fails at both places (fall 1.48 and 1.18).
Exchanging solutions 2 and 4 fails at both (0.74 and 0.12). The exchange is a weak control: it reverses the two
differences, so it fails whenever the plain run passes.

No forecast was written before these numbers were first looked at, so this is not a blind test.

**Finer grids.** Solutions 3 and 4 were solved again with M 128 and 192, up from 96 and 128. The six largest
differences move by less than 10⁻⁸, and the values of section 3 by less than 10⁻⁵. At M 192 Newton stops at
max|F| = 2.1×10⁻²⁰, above rtshoot's own bar of 10⁻²⁴, so its log says NOT SOLVED.

## 3. The quiet interval

**On the cone** the solution nearby is the static scale-invariant one of
[EVEN_SPACING.md](EVEN_SPACING.md), section 3, where $`|d\phi/d\ln r| = 1/\sqrt2`$. Write
$`\delta = |d\phi/d\ln r| - 1/\sqrt2`$ over the half period between two reversals:

| Solution | half period in ln r | least \|δ\| | length with \|δ\| < 0.05 | half period minus that length |
|---|---|---|---|---|
| 2 | 3.848 | 1.95×10⁻² | 1.569 | 2.280 |
| 3 | 5.662 | 1.26×10⁻³ | 3.389 | 2.273 |
| 4 | 7.506 | 2.70×10⁻⁴ | 5.240 | 2.266 |

The last column is the result: what is not quiet has one length. The half period grows by 1.814 and 1.843, and the
quiet length by 1.820 and 1.851.

**The static rates do not describe the deviation.** A perturbation of the static solution that does not depend on
its time goes like $`r^\gamma`$ with $`\gamma^2 + n\gamma + 2n = 0`$, at D 4 $`\gamma = -1 \pm i\sqrt3`$. Nothing
was fitted. The ratio $`|\delta'' + n\delta' + 2n\delta| / (|\delta''| + n|\delta'| + 2n|\delta|)`$, with
$`' = d/d\ln r`$, is 1.2×10⁻⁴ for a planted static mode. It is 1 after a reversal and 0.34 to 0.35 before the next
(solutions 3 and 4). δ also keeps one sign, where the static pair oscillates.

What the data show are two real exponentials in $`\tau = -\ln r`$, the same for solutions 3 and 4:

| Where | rate d ln\|δ\| / dτ |
|---|---|
| onto the plateau, 1.0 after a reversal | −5.4 to −5.6 |
| off the plateau, 2 and 3 before the next | +1.5 to +1.6 |

They are local slopes of δ, not fits. Every real rate is allowed by the relation of EVEN_SPACING.md, which is for
perturbations that do depend on the static time, so their values are not predicted.

**Does the field drift?** Yes. On the cone φ changes by $`1/\sqrt2`$ per unit of ln r, the static solution's own
drift. At the center, where the static solution has no regular center, the rate does not settle. It is between 1.01
and 1.35 per unit ln T across the middle third of solution 4's half period. Its least value falls with the solution:
1.17, 1.07, 1.01. [STEP_FIXED_D.md](STEP_FIXED_D.md) found a drifting core at larger D.

## 4. The limit and the step

The task made the limit problem depend on the overlay passing. It did not pass at the center, so the problem was not
posed and w was not solved for.

**What stops an explanation of the step.** On the cone the two ends of the quiet interval have the same shape for
solutions 3 and 4, and nothing seen there picks its length: the two exponentials of section 3 can join the ends over
any length. What picks it should lie inside the cone, where no interval is flat and the central pulse still changes
from solution to solution. That part was not analyzed.

One near-agreement is not an explanation. The first step of the half period, 1.814, is within 0.03% of
$`\pi/\sqrt3 = 1.8138`$, half a turn of the static pair. The second, 1.843, is 1.6% above it, and
EVEN_SPACING.md section 2 rejected this formula at other D.

## 5. Commands

From the repository root, with the two raw-data clones beside it:

```
git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw
git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
Q=../choptuik-large-d-raw2/I1326-quiet-mm5
R=../choptuik-large-d-raw
T=solver/newmath/quiet_interval.csv
python3 solver/newmath/quiet_interval.py clock $R/I1328-modes-dh170/got/d4_M48.rts $R/T45-win/hp/data/lowD_states/d4hm15_D4.0000_M192.npz --out=$T
python3 solver/newmath/quiet_interval.py overlay $Q/s1_D4_M48.rts $Q/s2_D4_M96.rts $Q/s3_D4_M96.rts $Q/s4_D4_M128.rts --out=$T
python3 solver/newmath/quiet_interval.py quiet $Q/s2_D4_M96.rts $Q/s3_D4_M96.rts $Q/s4_D4_M128.rts --out=$T
python3 solver/newmath/quiet_interval.py plot
python3 solver/newmath/quiet_interval.py overlay $Q/s1_D4_M48.rts $Q/s2_D4_M96.rts $Q/s3_D4_M128.rts $Q/s4_D4_M192.rts
```

`overlay` exits 1, since the center misses its bar. The others exit 0. The last line is the run on the finer grids.

Planted errors, each exits 1: `clock --mutate=sign|norm|rho`, `overlay --mutate=max|swap`,
`quiet --mutate=value|gamma`, `plot --check --mutate=move`.
