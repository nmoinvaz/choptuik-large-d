# Why does the two-lobed shape fade so slowly at four dimensions? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/cone_match.py`, `cone_match_bg.py`, `size_curves.py`,
`cubic_amplitude_test.py` and `plot_out_of_round.py`, tables beside them; logs and forecasts in the raw folder
`I1335-oldpuzzle-mm5/` of choptuik-large-d-raw2. The rates of section 1 and all controls were run again on a second
machine (raw folder `I1335-oldpuzzle-review-dh170/`).

Give solution 1 a small two-lobed (l = 2) distortion. At D = 4 the distortion swings and dies very slowly: it goes as
$`e^{\lambda\tau}`$ with $`\tau=-\ln(-t)`$ and λ ≈ −0.02 + 0.55i[^mgg]. Some published simulations of large
distortions find that they do not die[^chlp][^b18].

The first program for these rates is `solver/newmath/scalar_waves.py`, with its note [SCALAR_WAVES.md](SCALAR_WAVES.md).
It finds that the rate changes sign at D ≈ 3.973.

**Verdict** (*numerical evidence*).

- A second program with another method gives the same rates. At D = 4 it gets λ = −0.017385 + 0.537400i, and Re λ
  changes sign between D = 3.95 and 4.
- The fading is slow at D = 4 because D = 4 lies just above that sign change. This says where the fading is slow. It
  does not say why the sign change is there, and no argument for that was found.
- A cubic term that feeds the distortion, with a threshold size of about 0.045 at D = 4, fits the published large
  distortions that do not die. This reading was not refuted, and the support is weak: one published curve can fix the
  term, and that curve is far from small size.

No whole D lies between 3 and 4. Growth below D = 4 is growth in the continued equations, not in a spacetime with a
whole number of dimensions.

![The l = 2 rate against D, and the threshold size the cubic reading gives](../solver/newmath/out_of_round.svg)

## 1. A second program for the rate (*numerical evidence*)

The first program evolves the perturbation in time and reads the largest eigenvalues of the map over half a period. This
one solves an eigenvalue problem in frequency space.

- The perturbation is $`e^{\lambda\tau}`$ times a periodic function of τ, held as a Fourier series.
- In $`x=r/(-t)`$ it obeys a first-order system for H₁, H₂, K, χ and χ_x in Regge-Wheeler gauge.
- The system is singular at the center and on the past light cone x = 1. A power series gives the regular solutions on
  the cone, and the start x^l gives those at the center. RK4 carries both to x = 0.55.
- λ is an eigenvalue when the two sets are linearly dependent there. The search solves successive linear
  problems[^ruhe].

The two programs share the stored background states and the perturbation equations of
`solver/inner_pert/scalar_modes_eqs.py` (derived in [SCALAR_MODES_EQS.md](SCALAR_MODES_EQS.md)). The second rebuilds the
background from the raw unknowns with its own code. It finds the root near its starting value and does not search the
plane. That this is the leading l = 2 mode rests on the first program's time evolution.

**Where it can be trusted: D = 3.85 to 5.** At D = 19 and above it converged to whatever rate it was started from, so an
agreement there says nothing.

The bar, set before the first rate at D = 4, was Re λ within 0.005 and Im λ within 0.02 of the first program at D = 4,
3.95 and 3.9, with the sign change between 3.95 and 4. D = 5 was reproduced first. **The bar is met.**

| D | second program | first program | difference in Re, Im |
|---|---|---|---|
| 3.85 | +0.088083 + 0.957240i | +0.088078 + 0.957246i | +5e-6, −6e-6 |
| 3.9 | +0.050276 + 0.807574i | +0.050272 + 0.807578i | +4e-6, −4e-6 |
| 3.95 | +0.015199 + 0.668068i | +0.015196 + 0.668071i | +3e-6, −3e-6 |
| 4 | −0.017385 + 0.537400i | −0.017388 + 0.537402i | +3e-6, −2e-6 |
| 5 | −0.369751 + 1.140532i | −0.369732 + 1.140544i | −2e-5, −1e-5 |

λ is defined up to a multiple of 4πi/Δ and complex conjugation. Δ(4) = 3.44545, so Im λ = 0.5374 is ωΔ/2π = 0.2945.
The published D = 4 rate, −0.0203 + 0.547i, is 0.003 and 0.01 away[^mgg]. Its frequency was read in steps of 0.1 of
ωΔ/2π.

Each setting was changed on its own (`cone_match_rates.csv`, 72 solves, all converged):

| change from 20 harmonics of the mode and 96 of the background | largest change of Re λ |
|---|---|
| 12 harmonics of the mode | 7e-4 |
| 16 harmonics | 5e-5 |
| 24 harmonics, cone series of order 44 | 3e-6 |
| 48 harmonics of the background | 1e-6 |
| 64 harmonics of the background | 4e-8 |
| 128 harmonics of the background (D = 4 and 5) | below 1e-8 |
| RK4 step halved | 2e-5 |
| cone series summed to 1 − x = 0.10 or 0.20 instead of 0.15 | 9e-5 |
| matching at x = 0.45 or 0.65 | 7e-8 |
| center start 4 times smaller, series coefficients from a smaller circle | 6e-8 |

The three equations not used in the solve (E_rr, E_θθ, E_tt) are a check. Their relative residuals on the mode are at
most 1e-3 at 20 harmonics for D = 3.85 to 5. At D = 4 they fall from 6e-3 at 12 harmonics to 2e-4 at 24. At D = 3.85 and
3.9 they are larger at 24 harmonics than at 20 (at most 2e-3).

The table's solves start from the first program's values. `cone_match_seeds.csv` starts instead from values 0.03 + 0.03i
away on both sides, and at D = 4 also from the published rate. All 11 starts reach the table's rate to 4e-8 when begun
at 12 harmonics and carried to 16 and 20. Begun at 20 harmonics, they did not converge below D = 5, so at that size the
solve needs a close start.

Controls (each exits 1):

| mutation | what fails |
|---|---|
| none (exit 0) | the l = 1 translation comes out as 1.0000002 at D = 5 (bar 1e-5 from 1) |
| `--mutate=coupling` (the scalar field's coupling to χ dropped from the stress) | the translation reads 0.627 + 0.141i |
| `--mutate=cone` (cone solutions not taken from the series) | 0.919 − 0.094i |
| `--mutate=parity` (χ given the metric's harmonics) | 0.177 − 0.220i |
| `--mutate=planted` (a solution that breaks the constraints) | rejected, residuals 0.17, 0.66, 0.12 against a bar of 0.01 |
| `seeds --mutate=coupling` | no start returns the rate |

## 2. What the four papers say about size

| | Martín-García and Gundlach[^mgg] | Choptuik et al.[^chlp] | Baumgarte[^b18] | Gundlach et al.[^gbh] |
|---|---|---|---|---|
| method | linear perturbations evolved in time on solution 1 | nonlinear, axisymmetric, adaptive mesh, maximal slicing | nonlinear BSSN, spherical coordinates, axisymmetric with equatorial symmetry | nonlinear, axisymmetric, outgoing null coordinates |
| family | all linear nonspherical perturbations | prolate Φ = A exp(−(ρ² + (1 − ε²) z²)), ε² = 0 to 5/6, and an antisymmetric shell | prolate φ = η exp(−r² (sin²θ + (1 − ε²) cos²θ)) at rest, ε² = 0, 0.01, 0.5, 0.75 | data on a null cone with the same shape, ε² = 0 to 0.75 |
| size of the distortion | none, linear | ε²; the l = 2 part of Φ on outgoing null slices (Figs. 6, 7). Φ = φ/√2 of papers three and four | δφ = φ on the axis − φ on the equator (eqs. 21, 22) | δψ = ψ at the pole − equator = 3/2 ψ₂ (eqs. 29 to 31) |
| l = 2 grows or dies | dies | grows at ε² = 0 and 2/3; two collapse centers at 3/4 and 5/6 | dies at 0.01, "does not seem to decay at all" at 0.5, grows at 0.75 | dies like linear theory up to 0.75 in its own runs |
| rate and swing | κΔ = −0.07, ωΔ/2π = 0.3 (Table I, finest grid), so λ ≈ −0.02 + 0.55i | 0.1 to 0.4 (ε² = 0, Fig. 6), 0.05 to 0.15 (ε² = 2/3, Fig. 7), "quite a rough estimate" | no fitted rate; small ε consistent with Martín-García and Gundlach; frequencies ωΔ/2π = 1.3, 3.3, 5.3 (Fig. 13) | κ = −0.03 by eye (Figs. 14, 15); no frequency |
| period Δ, exponent γ | γ = 0.374 from κ = 2.67 of the spherical mode | Δ 3.44 to about 2, γ 0.382 to 0.28 (Table I) | Δ 3.47 to 2.87, γ 0.374 to 0.306, ε² = 0 to 0.75 (Table I) | change at ε² = 0.75: γ by −0.0016, ln Δ by −0.0064, the latter suspected to be numerical |
| tuning to threshold | none needed | 1e-15, and 1e-12 at ε² = 3/4 and 5/6 | about 1e-12 or better | to machine precision |

The ε² of the four families are not one measure: the slicing, the data and the measured quantity differ. Gundlach et al.
translates them all into max \|δψ\| read off plots, "by eye", in its Table II:

| ε² | paper | max \|δψ\| |
|---|---|---|
| 0.01 | three, four | 0.005, 0.008 |
| 0.5 | four, three | 0.07, 0.08 |
| 0.75 | four | 0.09, not growing |
| 0.75 | three | 0.11 at first, 0.34 at last |

Gundlach et al. conclude that "for non-sphericities of max \|δψ\| ≳ 0.1 it actually grows", against max \|ψ\| ≃ 0.6 of
the critical solution.

**A disagreement.** The curves read here from the figures' vector paths give max \|δψ\| ≈ 0.00095 at ε² = 0.01, both
from Baumgarte's Fig. 12 and from Gundlach et al.'s Fig. 14 (`size_curves.csv`, `size_curves_gbh.csv`). Table II states
0.005 and 0.008, five to eight times more. The table is also uneven by itself: for Gundlach et al. it gives max
\|δψ\|/ε² = 0.8 at 0.01 and 0.14 at 0.5, although the paper finds the l = 2 part almost linear in ε² up to 0.1 and
"still approximately linear up to 0.75". At 0.5 and 0.75 the curves roughly agree with the table (0.064 and 0.063 at
0.5, 0.11 for Gundlach et al. at 0.75).

Choptuik et al.'s growth at ε² = 0, where the distortion is only noise, cannot belong to small distortions if the other
three papers are right. A numerical cause is the likely reading, and its authors do not claim the mode exists in the
continuum.

## 3. Can one cubic term explain it? (*numerical evidence*)

The reading to test is the amplitude equation of a Neimark-Sacker bifurcation[^ns],

```math
\frac{d|A|}{d\tau}=(\mathrm{Re}\,\lambda)\,|A|+c\,|A|^3 .
```

Over half a period, with the field's sign flipped, the mode turns by 0.147 of a turn. That is away from 1/3 and 1/4 of a
turn, so the square terms average out and the cubic term is the first that changes the size. If c > 0, then at D = 4
distortions below $`A_*=\sqrt{-\mathrm{Re}\,\lambda/c}`$ die and larger ones grow.

**The idea that the decay rate depends on the size is Baumgarte's**: "the effective coefficients γ and κ then depend
on the size of the perturbation. Exploring this possibility quantitatively would require (at least) a second-order
perturbation analysis"[^b18].

`cubic_amplitude_test.py` takes the size a as the geometric mean, over half a period, of the largest pole-equator
difference. It fits $`\ln a-\lambda\tau=k+c\int a^2\,d\tau`$ with λ from section 1. The ranges below are the spread over
fit windows, not a statistical error.

| curve | ε² | size a | c | recovers a planted c |
|---|---|---|---|---|
| Baumgarte, Fig. 12 | 0.5 | 0.047 | 7.3 (0.4 to 9.9) | no |
| Baumgarte, Fig. 12 | 0.75 | 0.147 | 8.5 (7.9 to 8.9) | yes |
| Gundlach et al., Fig. 14 (ψ₂) | 0.5 | 0.028 | 15 (4 to 21) | not tested |
| Gundlach et al., Fig. 14 (ψ₂) | 0.75 | 0.050 | 11 (7 to 16) | no |
| Gundlach et al., Fig. 15 (f₂) | 0.75 | 0.050 | 3 (−7 to 8) | not tested |

The planted test puts c = +8 into synthetic curves carrying the papers' own scatter, 200 times. Only at the size of the
0.75 curve of Baumgarte does it recover the value (median 8.0 to 8.9, sign right in every trial). At 0.5 the sign
comes out right in 72% and 86% of trials. So **one curve at one size fixes c, and the data are too few and too rough**
to fix it from two. The script's exit status rests on the 0.75-size rows; that rule was set after the first results.

That curve gives c ≈ 8.5 and a threshold size A* = 0.045 (0.044 to 0.047) at D = 4, in the half-period mean a. A peak
value is 1.26 to 1.47 times a on Baumgarte's curves (0.057 to 0.066) and about 2.1 times a on Gundlach et al.'s (0.095).

Checks against numbers the fit did not use:

- Size of the 0.75 curve at τ = 2, 3, 4: with c from the 0.5 curve 0.126, 0.141, 0.164 are predicted and 0.132, 0.156,
  0.182 read. With c = 0 the prediction is 0.113, 0.111, 0.110. The growth rules out c = 0 for this curve.
- Gundlach et al.'s ψ₂ amplitude at τ = 9 over τ = 1, against its linear family: predicted 1.047 and 1.157 for ε² = 0.5
  and 0.75, read 1.068 and 1.240. Its f₂ shows no size dependence beyond the noise.
- Rate at ε² = 0.01: fitted −0.022 (−0.039 to −0.019), just outside λ = −0.0174.
- The period shift should go as a². Baumgarte's shift over a² is −43 and −31 at 0.5 and 0.75, Gundlach et al.'s −3.6 and
  −8.9. The two papers disagree on the shift itself, so this check decides nothing.

Against the reading or limiting it: the curve that fixes c has its period shifted by about 20% and γ by 18%, far outside
the range of a cubic term. Gundlach et al.'s own 0.75 family, near the threshold size, "does not grow noticeably". Its
statement that 0.1 and more grows rests largely on the others' runs, so it is not an independent confirmation.

With c taken the same at every D (*conjecture*), the threshold moves with D as follows (`amplitude_threshold.csv`):

| D | Re λ | A* |
|---|---|---|
| 3.85 to 3.95 | +0.088 to +0.015 | none: every size grows |
| 3.973 | 0 | 0 |
| 4 | −0.0174 | 0.045 |
| 5 | −0.370 | 0.21 |

Just above 3.973 the threshold rises as √(D − 3.973). The value at D = 5 lies far beyond any data. No rates between 4
and 5 were computed.

## 4. What computing c from the equations takes (not run)

1. Expand the axisymmetric equations to second and third order about solution 1 and check the source terms against the
   covariant equations. This is the main work.
2. The square of the l = 2 mode drives l = 0, 2 and 4, at the exponents 2λ and λ + λ̄. That is six inhomogeneous linear
   problems, each of the size of one rate solve (207 unknowns at 20 harmonics, well under 1 GB).
3. The l = 0 part at λ + λ̄ ≈ −0.035 lies close to the shift of τ, whose exponent is 0. Solve it with the change of
   period proportional to \|A\|² as one more unknown, and compare that with the papers' period shifts. The growing
   spherical mode is tuned away by the choice of threshold.
4. At third order, project the terms that turn like A onto the left null vector of the l = 2 problem. Its real part is
   c.

The value of c depends on how A is normalized. To compare with the papers, A must be the pole-equator difference of φ
along the surfaces they use.

## Not done

- No search of the complex plane, so the second program does not show by itself that its mode is the slowest to fade.
- No rates between D = 4 and 5.
- c was not computed from the equations.

## Commands

From the repository root. `DIR` holds the states of solution 1 at D = 3.85 to 3.95 (`I1335-oldpuzzle-mm5/in/` of
choptuik-large-d-raw2). `D5` holds `lift1231_D5.0000_M96.npz` and `_M128.npz` (`I1332-horizon/st/` of the same
repository). The D = 4 states are in `hp/data/lowD_states`.

```sh
python3 solver/newmath/cone_match.py check --d5=D5/lift1231_D5.0000_M96.npz            # add --mutate=... for a control
python3 solver/newmath/cone_match.py rates --in=DIR --d5=D5 --procs=3                  # cone_match_rates.csv
python3 solver/newmath/cone_match.py seeds --in=DIR --d5=D5 --procs=3                  # cone_match_seeds.csv
python3 solver/newmath/size_curves.py --b18=1807.10342.pdf --gbh=2404.15839.pdf --check   # needs pypdf
python3 solver/newmath/size_curves.py --b18=1807.10342.pdf --gbh=2404.15839.pdf        # size_curves.csv, size_curves_gbh.csv
python3 solver/newmath/cubic_amplitude_test.py    # amplitude_fits.csv, amplitude_checks.csv, amplitude_plant.csv, amplitude_threshold.csv
python3 solver/newmath/cubic_amplitude_test.py --plant --mutate=sign                          # must exit 1
python3 solver/newmath/plot_out_of_round.py --check                                     # out_of_round.svg
```

[^mgg]: J. M. Martín-García and C. Gundlach, *All nonspherical perturbations of the Choptuik spacetime decay*,
    Phys. Rev. D 59, 064031 (1999), arXiv:gr-qc/9809059. It states λ ≃ −0.07/Δ + 0.3 (2πi/Δ) ≃ −0.02 + 0.55i.
[^chlp]: M. W. Choptuik, E. W. Hirschmann, S. L. Liebling and F. Pretorius, *Critical collapse of the massless scalar
    field in axisymmetry*, Phys. Rev. D 68, 044007 (2003), arXiv:gr-qc/0305003.
[^b18]: T. W. Baumgarte, *Aspherical deformations of the Choptuik spacetime*, Phys. Rev. D 98, 084012 (2018),
    arXiv:1807.10342.
[^gbh]: C. Gundlach, T. W. Baumgarte and D. Hilditch, *Simulations of gravitational collapse in null coordinates: II.
    Critical collapse of an axisymmetric scalar field*, Phys. Rev. D 110, 024019 (2024), arXiv:2404.15839.
[^ruhe]: A. Ruhe, *Algorithms for the nonlinear eigenvalue problem*, SIAM J. Numer. Anal. 10, 674–689 (1973).
[^ns]: Yu. A. Kuznetsov, *Elements of Applied Bifurcation Theory*, Springer, Applied Mathematical Sciences 112.
