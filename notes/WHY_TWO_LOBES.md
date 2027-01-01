# Why does the l = 2 perturbation of solution 1 start to grow at D = 3.973? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/why_two.py` (its docstring has the commands),
graphs `plot_why_two.py`, tables `why_two_*.csv` beside them; logs and forecasts in the raw folder
`I1335-whytwo-win2/` of choptuik-large-d-raw2. The equations and the matching are those of `cone_match.py`
([SCALAR_WAVES.md](SCALAR_WAVES.md)).

**Verdict** (*numerical evidence*). No reason was found that gives the number 3.973. The one candidate tested misses.
What the runs do show:

- **Two lobes are not a special case.** With the number of lobes l taken real, the rate runs without a break from
  6 lobes (4 at D = 5) to 2 and down to l = 1. There it ends in gauge rates. At D = 5 one of them is the shift of the
  center, as the gauge condition of the l > 1 system holds it. At D = 4 the shift goes elsewhere.
- **Gravity's answer moves the start from 3.551 to 3.973.** The terms with derivatives of the perturbed metric carry
  all of the rise in the rate.
- **Near D = 3.97 the change of the background with D carries more than all of the slope** of the rate.
- **The candidate misses.** A lift by gravity that falls as 1 / [l (l + D − 3)] puts the start at D = 3.627, 3.573,
  3.539 and 3.526 for l = 3, 4, 6, 8, against 3.673, 3.604, 3.555 and 3.535.

No whole D lies between 3 and 4. This is growth in the continued equations.

## 1. The rate against a real number of lobes

l enters the equations by L = l (l + n − 1), n = D − 2, and by the powers at the center, x^l. So it can be any real
number above 1. For l ≥ 2 the traceless equation gives H0 = H2 + (D − 4) K. At l = 1 that equation is absent, and

```math
H_0=H_2+(D-4+g)\,K
```

is a gauge condition with a free number g. With g = 0 the l > 1 system continues. With g = 1 the shift of the center is
a solution, with rate +1 at every D. So the limit is taken in two steps: follow the rate in l down to 1 with g = 0, then
vary g at l = 1.

The shift has H0 = H2 + (n − 1) K, which is
g = 1. At D = 5 the rate is 1.0000000 with g = 1 and 1.018 with g = 2, which is nK (`why_two_shift_error.csv`).

The step of the integration follows c − x here (c is the speed of light in x = r/(−t)). `cone_match.py`'s step is
fixed, and near the light cone the phase of the highest harmonic turns by 6 rad in one step. The two agree within
8×10⁻⁴ up to l = 4. At l = 6 the fixed step is off by 0.16 at D = 4 and does not converge at D = 3.85
(`why_two_step.csv`). At l = 1 and l = 2 the stored rates are reproduced (`check`).

**Where the rate crosses zero**, l₀(D) (`why_two_zero.csv`; D = 5 from `why_two_five.csv`):

| D | 3.85 | 3.9 | 3.95 | 3.96 | 3.98 | 4 | 4.25 | 4.5 | 4.75 |
|---|---|---|---|---|---|---|---|---|---|
| l₀ | 2.2095 | 2.1093 | 2.0307 | 2.0169 | 1.9911 | 1.9672 | 1.7705 | 1.6628 | 1.5879 |

l₀ = 2 falls between D = 3.96 and 3.98, as it must.

**Does the swinging pair meet the real axis?** Yes. A rate is defined up to 2iω, ω = 2π/Δ, so both Im λ = 0 and
Im λ = ω are real axes. At D = 3.85, 3.96 and 4 it happens twice on the way down to l = 1.

1. Im λ = 0: two real rates exist in a stretch of l about 0.009 wide, then the pair leaves again
   (`why_two_window.csv`).
2. Im λ = ω: the pair splits into two real rates that both reach l = 1 (`why_two_branches.csv`,
   `why_two_at_one.csv`).

| D | stretch at Im λ = 0 (l) | split at Im λ = ω (l) | the two rates at l = 1 |
|---|---|---|---|
| 3.85 | 1.640 to 1.647 | 1.046 | 0.520 and 0.856 |
| 3.96 | 1.741 to 1.748 | 1.090 | 0.544 and 0.791 |
| 4 | 1.776 to 1.785 | 1.109 | 0.592 and 0.725 |

The split is the l at which the tracing of the two real rates starts, next to the point where they appear.

At D = 5 the order differs. The pair meets Im λ = ω near l = 1.58 and splits. The upper of the two crosses zero at
l = 1.5782. They rejoin near l = 1.49, leave the axis, and come back to Im λ = 0 near l = 1.04. There they become two
real rates that end at +0.72156 and −0.32654 at l = 1 (`why_two_five.csv`). The rates stored for D = 5 at l = 1 are
+0.721559 and −0.326525 (`scalar_waves_l1.csv`), the limit's check.

**The limit is gauge.** Every rate the two-lobed branch ends in moves with g (`why_two_ends.csv`,
`why_two_five.csv`). At D = 5 the two are 0.814 and −0.233 at g = 0.2. At D ≤ 4 the two meet as g grows, at g ≈ 0.30
for D = 3.85, and leave the axis together. So no physical rate of l = 1 is reached.

**Is it the shift of the center?** The shift has rate +1 at g = 1. Followed down to g = 0:

| D | the shift's rate at g = 0 | the rates the two-lobed branch ends in |
|---|---|---|
| 5 | +0.72156 | +0.72156 and −0.32654 |
| 4 | −0.004 | +0.592 and +0.725 |

So at D = 5 the two-lobed mode does end in the shift of the center, seen in the gauge g = 0. At D = 4 it does not
(`why_two_ends.csv` for D = 5, `why_two_shift.csv` for D = 4).

**Error at l = 1.** The shift must have rate +1 at every D. At D = 5 it is 1.0000002. At D = 4 with 12, 16 and 24
harmonics it is 0.990, 0.9987 and 0.99998. At D = 3.96 and 3.85 it misses by 1 to 6×10⁻³ with no steady approach, so
the rates at l = 1 there carry an error of that size (`why_two_shift_error.csv`). The shift could not be followed to
g = 0 there.

![The rate of the out-of-round shapes against a real number of lobes](../solver/newmath/why_two_lobes.svg)

## 2. What about D moves the rate

With the left and right null vectors of the matching matrix, d(Re λ)/dD at D = 3.97 splits into the four places where D
enters (`why_two_split.csv`, 16 harmonics):

| part | l = 2 | l = 4 |
|---|---|---|
| angular term l (l + n − 1) | −0.205 | −0.161 |
| damping and other terms with n | +0.463 | +0.480 |
| coupling of field and metric, √(2n) | +0.335 | +0.182 |
| the background itself | −1.249 | −2.232 |
| sum | −0.656 | −1.730 |
| slope of the solved rates | −0.656 | −1.730 |

- "The background itself" is the change of the self-similar solution and of its period with D.
- Each part can be divided again, into what passes through the two starting series (the powers at the center and at the
  light cone) and through the equations between them. Only the total of a part has a meaning of its own. At l = 2 the
  series' share of the angular term is −1.13 when the cone series stops at 1 − x = 0.15 and +2.86 when it stops at 0.05,
  while the total stays −0.20534.
- The sum is compared with the slope of rates solved on the four states at D = 3.95, 3.96, 3.98, 3.99. All five settings
  at both l are within 1 %. The largest miss is 0.45 % (l = 4, series stopping at 1 − x = 0.05).
- At l = 4 the rate is 0.013 from the line Im λ = 3ω, where its mirror copy 6iω − λ̄ is as close. Each neighbor is
  therefore predicted with the slope of the tracks of step 1. A flat prediction picked the mirror copy.
- At l = 4 the difference step 10⁻³ puts the background part at −2.263. At 3×10⁻⁴, 10⁻⁴ and 3×10⁻⁵ it is −2.232.

![What about D moves the growth rate](../solver/newmath/why_two_split.svg)

## 3. What the metric's answer does

The coupling of the field equation to the perturbed metric is multiplied by s. At s = 0 the field is a test wave.
Between the ends the equations are not a consistent theory: this only shows how much of the shift each coupling term
carries. The D where the two-lobed rate is zero (`why_two_coupling.csv`, 12 harmonics):

| s | 1 | 0.8 | 0.6 | 0.5 | 0.4 | 0.2 | 0 |
|---|---|---|---|---|---|---|---|
| D₂ | 3.9734 | 3.8107 | 3.7034 | 3.6636 | 3.6308 | 3.5821 | 3.5514 |

The two ends agree with the values known for the full equations and for the test wave.

At s = 1 the slopes add up, so each term has a share (`why_two_coupling_terms.csv`, at D = 3.97):

| scaled | d(Re λ)/ds | dD₂/ds |
|---|---|---|
| all terms of the field equation | +0.661 | +1.019 |
| H1 | +0.857 | +1.321 |
| H2 | −0.411 | −0.634 |
| K | +0.215 | +0.331 |
| the metric itself | −0.028 | −0.043 |
| the metric's derivatives | +0.690 | +1.063 |

H1 + H2 + K gives the total, and so do the last two rows.

The other three couplings are the field's own appearance in the metric's equations: χ in E_tθ (+0.602), in E_rθ
(−0.123) and in the constraint C (+0.182).

Removing one term outright does not add up (`why_two_coupling_removed.csv`). The terms are large and cancel. Without K
the start moves to 3.59, and without χ in C to 3.754. Without any other single term there is no crossing between
D = 3.55 and 3.99.

## 4. One candidate, and it misses

Written in the forecast file before the test waves were solved at l = 3 to 8:

> Gravity lifts the rate. At many lobes the added terms act along a ray like a real potential, which moves the phase at
> order 1/l and the growth only at the next order. So the lift falls as 1 / L, L = l (l + D − 3):
> λ_l(D) = λ_test,l(D) + [λ_2(D) − λ_test,2(D)] L_2 / L_l.

It has no fitted number. The bar was 0.01 in D at each l. It was not blind: the four known values
([SCALAR_WAVES.md](SCALAR_WAVES.md)) were in hand, and a rough hand estimate already put l = 4 low.

| l | D_l predicted | D_l known | lift needed at the known D | lift of the candidate there |
|---|---|---|---|---|
| 3 | 3.627 | 3.673 | 0.322 | 0.227 |
| 4 | 3.573 | 3.604 | 0.217 | 0.120 |
| 6 | 3.539 | 3.555 | 0.125 | 0.050 |
| 8 | 3.526 | 3.535 | 0.082 | 0.027 |

(`why_two_predict_zero.csv`. At l = 2 the lift is the input, so D₂ = 3.973 is no test.)

The lift needed falls much more slowly than 1 / L. A hint, not tested: by step 3 the rise sits in terms with derivatives
of the metric, and such terms are not a potential. No second formula was tried against these numbers.

The test-wave rates agree with those of `ring_waves.py`'s second program (`wave_second_rates.csv`) to 3×10⁻⁴ at l = 4
and 4×10⁻³ at l = 8.

## Accuracy

Each rate of step 1 was solved again with 20 and 24 harmonics, half the step, and the series moved (six settings,
`why_two_accuracy.csv`). The largest move of a rate:

| l | D ≤ 4 | D = 5 |
|---|---|---|
| 1.5 to 4 | 8×10⁻⁵ | 2×10⁻³ |
| 6 | 6×10⁻³ | 0.33 |
| 8 | 0.30 | 0.63 |

So the tracks are sound up to l = 6, at D = 5 up to l = 4. Past that they are not converged, and the range up to
8 is only drawn dotted. l = 1 is covered by the shift's rate above (`why_two_shift_error.csv`).

## Controls

Every check was also run broken on purpose.

The checks were repeated on a second machine (Linux) with the same exits, and so was the run of `predict`: the same four
D, exit 1, since the candidate misses three of the four bars.

| run | exit | what it shows |
|---|---|---|
| `why_two.py check` | 0 | the shift's rate 1.0000002 and the stored l = 1 rates at D = 5, the l = 2 rate at D = 4 |
| `check --mutate=coupling` | 1 | the coupling dropped: the shift's rate and the stored rates are lost |
| `check --mutate=cone` | 1 | the cone series dropped: the same checks fail |
| `check --mutate=start` | 1 | a start at 3 + 8i does not count as converged |
| `check --mutate=split` | 1 | the split with one part left out misses the slope by 51 % |
| `why_two.py predict --mutate=lift` | 1 | the lift dropped: l = 2 is missed by 0.42 |
| `plot_why_two.py --check` | 0 | the figures match the tables |
| `plot_why_two.py --check --mutate=move` | 1 | one table value moved |
| `cone_match.py check --d5=RAW2/I1332-horizon/st/lift1231_D5.0000_M96.npz` | 0 | the matching program after its change; `RAW2` is a clone of choptuik-large-d-raw2 |

`why_two.py predict` itself exits 1, because the candidate misses.

## Not done

- No formula for D₂ = 3.973, and no reason for the size of gravity's lift.
- The split of step 2 is at one D. It does not say why the background's share is what it is.
- float64 throughout, one background solver.
