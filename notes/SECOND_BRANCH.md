# Solution 1 at negative e: the square-root point, the resonances at e_k, and the second branch

This note follows solution 1 of the large-D series ([DERIVED_PERIOD.md](DERIVED_PERIOD.md)) to negative e = 1/(D − 2)
with the finite-e solver [`conv_v.py`](../solver/inner_conv/conv_v.py). It asks what solution 1 joins at D = −16.3, and
whether the u^k equation's divisor 1 + 2e₁(1 + k), which vanishes at e_k = −1/(2k + 1), spoils the series in e. The
numbers are numerical evidence in float64 and complex128. No bound here is rigorous. The commands, the fits and this
text were made by Claude (Anthropic) under Nathan Moinvaziri's direction, and no mathematician has checked them.

![Top: omega against e for both branches of solution 1, the second sheet of the fractions, and solutions 2 to 4.
Middle: the field's size along both branches. Bottom: the strength of a pole of omega at each
e_k.](../solver/inner_conv/data/second_branch.svg)

Contents

- [1. Verdict](#1-verdict)
- [2. What the u^k equation asks at e_k](#2-what-the-uk-equation-asks-at-e_k)
- [3. Step 1: the fields at negative e](#3-step-1-the-fields-at-negative-e)
- [4. Step 2: the resonances at e_k](#4-step-2-the-resonances-at-e_k)
- [5. Step 3: the second branch](#5-step-3-the-second-branch)
- [6. Controls](#6-controls)
- [7. What should change in DERIVED_PERIOD.md](#7-what-should-change-in-derived_periodmd)
- [8. What is not done](#8-what-is-not-done)
- [9. Commands](#9-commands)

## 1. Verdict

Solution 1 merges with its own second branch, the other sign of √(e − e_s), at a square-root fold of the finite-e solver
at e = −0.0546625 (D = −16.294): it does not meet solutions 2 to 4 anywhere the second branch is resolved. The
resonances at e_k are real, but they sit in the field and not in ω: the u^k coefficient E_k of the metric has a simple
pole at every e_k tried (k = 10, 11, 12, 15, 20), while a pole of ω has strength below 7×10⁻¹¹ (k = 10, ω scans) and
below 3.3×10⁻¹⁵ (k = 10, series fits), so the series in 1/(D − 2) shows no divergence through order 72. That does not
settle convergence: a pole of the fitted bound would outgrow the coefficients at orders 85 to 400, so the series is
*numerical evidence* of convergence to order 72, and *conjecture* beyond, and it is asymptotic if any r_k is not zero.
The second branch rises from ω = 11.2 at the fold to 27 at e = −0.0456, is converged in J only up to ω ≈ 17.5 to 20, and
beyond that whether it ends, runs to infinite ω or meets another solution is not resolved.

## 2. What the u^k equation asks at e_k

In `ConvV.res` the u^k coefficient of E comes from E_k (1 + 2e₁(1 + k)) = h_k, with e₁ = e/(1 − e) and h_k built from Y,
Z and the lower coefficients of E and X. At e = e_k = −1/(2k + 1) the divisor is 0, so the row reads 0·E_k = h_k. A
field that is a power series in u through order k needs h_k = 0 there. Otherwise the equation is solved only with a term
u^k log u, and E_k = h_k / (1 + 2e₁(1 + k)) has a simple pole in e with residue h_k / (dden/de) at e_k.

The solver's solutions near e_k have h_k ≠ 0 (§4), so branch 1's fields are not analytic in e at e_k. The k = 9 point
−1/19 and all later ones lie between the square root at −0.0547 and e = 0, closer to the origin than the square root.
A pole of ω of any strength at one of them would set the series' radius of convergence, and since the e_k pile up
at 0, one pole per k would leave the series with radius 0.

## 3. Step 1: the fields at negative e

[`second_branch_step1.csv`](../solver/inner_conv/data/second_branch_step1.csv): the fields at e in [−0.045, 0.05], from
the sum of the first 30 orders of the series (`nt` = 30), polished by ConvV's Newton step, against ω summed from the
series and against the fractions' ω (`large_d_period.py`). `omega_newton` against `omega_pade`:

| truncation | converged and equal to the fractions | not converged |
|---|---|---|
| M 17, J 80 | 10 of 12 points, to 3×10⁻¹², from e = −0.0449 to +0.03 (4.4×10⁻¹⁵ at −0.0449) | e = 0.04, 0.05 |
| M 25, J 120 | 4 of 5 points, to 9×10⁻¹⁵, at −0.0449, −0.0299, −0.0199, +0.0201 | e = +0.0401 |

Both failures are at e ≥ 0.04 (D ≤ 27), outside the range asked for. The direct sum of 80 orders is not converged at
|e|/0.0547 = 0.82 (it differs from the other two by 1.9×10⁻⁸ at e = −0.0449). The Newton step and the fractions agree to 4×10⁻¹⁵ there.
ConvV's start from the series has field coefficients of 10³⁰ to 10¹¹⁷, so the start residual is not a measure of
anything. e = −0.04 is exactly e₁₂ and divides by zero, so no run sits on an e_k.

## 4. Step 2: the resonances at e_k

**The field.** [`second_branch_resonance.csv`](../solver/inner_conv/data/second_branch_resonance.csv): the solver at
(M 13, J 30) walked in from both sides of e_k at offsets 10⁻³ to 3×10⁻⁶ of |e_k|. At the closest offset:

| k | e_k | h_k, lowest harmonic | E_k × distance, below e_k | E_k × distance, above e_k | slope of ω across e_k |
|---|---|---|---|---|---|
| 10 | −0.047619 | 1.60 | 0.07968 | 0.08005 | 1633 |
| 11 | −0.043478 | 3.50 | 0.15885 | 0.15883 | −131 |
| 12 | −0.040000 | 9.70 | 0.40370 | 0.40363 | −101 |
| 15 | −0.032258 | 105.6 | 3.5175 | 3.5167 | −65.8 |
| 20 | −0.024390 | 1802 | 45.047 | 45.030 | −47.7 |

E_k times its distance from e_k is constant over the three closest offsets (the mean of both sides to 1.2×10⁻⁴ at k = 10
and 2×10⁻⁶ at k = 20): a simple pole. h_k does not vanish. The slope of ω is the same to 4×10⁻⁹ to 2×10⁻⁷ over the same
offsets, so ω is smooth through the pole of E_k. `check_resonance` fails on a table whose pole column is multiplied by
the offset (§6).

The largest coefficient of Y shows the pole only for k ≥ 15: at k = 15 it grows as 1/distance from 1.3×10⁷ at 3×10⁻³ to
4×10⁹ at 10⁻⁵, and at k = 10 to 12 other coefficients dominate it, so the check reads E_k.

**ω.** [`second_branch_poles.csv`](../solver/inner_conv/data/second_branch_poles.csv): ω(e) = Σ_{m≤p} b_m (e − e_k)^m +
r/(e − e_k) fitted to ω at offsets 0.03 to 0.001 of |e_k| on both sides, p in 3, 4, 5 and 0, 1 or 2 of the farthest
points dropped, so 9 fits per k. The range is the range over those 9 fits, an estimator range and not a bound.

| k | median r | range over the 9 fits |
|---|---|---|
| 10 | −1.0×10⁻¹² | −6.7×10⁻¹¹ to +2.2×10⁻¹³ |
| 11 | −6.9×10⁻¹⁴ | −4.5×10⁻¹² to +4.9×10⁻¹⁵ |
| 12 | −1.2×10⁻¹⁴ | −7.7×10⁻¹³ to +4.2×10⁻¹⁶ |
| 15 | −4.5×10⁻¹⁶ | −2.9×10⁻¹⁴ to +4.5×10⁻¹⁸ |
| 20 | −2.0×10⁻¹⁷ | −1.3×10⁻¹⁵ to +1.1×10⁻¹⁹ |
| 25 | −2.7×10⁻¹⁸ | −1.8×10⁻¹⁶ to +1.7×10⁻²⁰ |
| 30 | −6.1×10⁻¹⁹ | −4.0×10⁻¹⁷ to +2.5×10⁻²⁰ |

The truncations (M 13, J 30), (13, 40), (17, 30) and (21, 30) give the same numbers to the digits shown, so ω is
truncation independent to about 10⁻¹³ at these e. k = 9 is not scanned: e₉ = −0.0526 is 0.002 from the fold. A pole of
10⁻⁹ planted in the ω data (not in the solver, where Newton absorbs it) comes back to 9.3×10⁻¹⁰ to 1.0000×10⁻⁹.

**The series.** [`second_branch_series_poles.csv`](../solver/inner_conv/data/second_branch_series_poles.csv): the
coefficients w_j for orders 30 to 70 fitted as n_s^j j^(−3/2)(c₀ + … + c_p / j^p) plus one pole term r_k (2k + 1)(−(2k +
1))^j. n_s is the minimum of the misfit with no pole term. The ± is one least-squares σ, which assumes the smooth model
is right.

| setting | n_s | misfit | r₉ | r₁₀ | r₁₁ | r₁₂ |
|---|---|---|---|---|---|---|
| orders 30 to 70, 8 smooth terms | −18.29362 | 2×10⁻⁹ | −2.2×10⁻¹² ± 3.7×10⁻¹² | −1.8×10⁻¹⁶ ± 1.4×10⁻¹⁶ | −1.2×10⁻¹⁹ ± 6.3×10⁻²⁰ | −2.0×10⁻²² ± 8.7×10⁻²³ |
| orders 40 to 72, 6 smooth terms | −18.29355 | 2.5×10⁻¹⁰ | −1.9×10⁻¹⁴ ± 3.1×10⁻¹³ | −2.9×10⁻¹⁸ ± 1.1×10⁻¹⁷ | | |
| orders 30 to 70, 6 smooth terms | −18.29344 | 7×10⁻⁸ | +8.7×10⁻¹² ± 1.3×10⁻¹¹ | +1.4×10⁻¹⁵ ± 9.3×10⁻¹⁶ | +1.3×10⁻¹⁸ ± 6.1×10⁻¹⁹ | +2.5×10⁻²¹ ± 1.1×10⁻²¹ |

The sign changes between fits, so r_k is consistent with zero at the fit's scale. The squares of the figure show the
first row. A pole of 10⁻¹³ planted at k = 10 comes back as 1.0000×10⁻¹³.

**The orders.** [`second_branch_onset.csv`](../solver/inner_conv/data/second_branch_onset.csv): the order j at which a
pole with
|r| set to |r_k| + 2σ of a fit would equal the coefficient, |r| (2k + 1)^(j+1) = |w_j|, with w_j carried on from order 70 by the
smooth model's growth. This is an order for the bound and says nothing of the actual strength.

| k | bound, 8-term fit | order | bound, 6-term fit | order |
|---|---|---|---|---|
| 9 | 9.6×10⁻¹² | 398 | 3.4×10⁻¹¹ | 368 |
| 10 | 4.5×10⁻¹⁶ | 189 | 3.3×10⁻¹⁵ | 176 |
| 12 | 3.7×10⁻²² | 130 | 4.7×10⁻²¹ | 122 |
| 20 | 6.4×10⁻³⁸ | 96 | 1.3×10⁻³⁶ | 92 |
| 30 | 2.7×10⁻⁵⁰ | 88 | 6.0×10⁻⁴⁹ | 85 |

**Truncation limit of the series.** The series run s1A (M 25, J 120) agrees with s1C and s1D to about 10⁻¹⁶ at order 60,
but differs from s1B (M 21, J 100) by 9×10⁻⁷ at order 80, 9×10⁻² at order 100 and 0.84 at order 110. Orders above about
75 are truncation limited, so every fit above uses orders 30 to 72 and the onset orders are outside what the series can
show.

**Result.** The field has a pole at each tested e_k. ω has none we can see, with |r_10| below 7×10⁻¹¹ by the scans and
3.3×10⁻¹⁵ by the series. The series shows no divergence through order 72. The measured bounds do not exclude an onset of
divergence at orders 85 to 400, so convergence beyond order about 80 is *conjecture*, and if any r_k is not zero the
series has radius 0.

## 5. Step 3: the second branch

[`second_branch_branch2.csv`](../solver/inner_conv/data/second_branch_branch2.csv): a pseudo-arclength march at (M 13, J
30) along branch 1 into the fold and out along branch 2, 169 rows.

- The fold row is e = −0.0546625 (D = −16.294), ω = 11.2066, in steps of 7.6×10⁻⁶ in e. The series' n_s = −18.2936 puts
  the square root at D = −16.2936, inside the step.
- Branch 2 rises smoothly to ω = 27.058 at e = −0.045629 (D = −19.916), where the step fails (the slope of ω reaches
  about 1.8×10³).
- Along branch 2 the largest coefficient of Y rises from 2×10¹⁷ to 2.5×10³⁵ and the tail in the highest powers of v from
  1×10¹⁶ to 8×10³³. The field radius in v falls from 0.28 at the fold to 0.071 at ω = 27. Whether the fields grow
  without limit is not settled, since the size depends on J beyond ω = 20.

[`second_branch_resolution.csv`](../solver/inner_conv/data/second_branch_resolution.csv): the stored states re-solved at
(M, J) = (13, 20), (13, 30), (13, 40), (13, 60), (17, 30), (21, 30). M does not matter (M 17 and 21 at J 30 agree to
6×10⁻¹³), J does. Change of ω from J 30:

| row from the fold | ω at J 30 | J 40 | J 60 | reading |
|---|---|---|---|---|
| 0 (fold) | 11.2066 | −3.6×10⁻⁶ | −3.9×10⁻⁶ | converged to 4×10⁻⁶ |
| 15 | 14.4486 | −4.1×10⁻⁶ | −2.8×10⁻⁷ | converging |
| 40 | 17.5402 | −2.4×10⁻⁴ | −7.2×10⁻⁴ | J 60 differs more than J 40: not converged |
| 60 | 19.7257 | +2.9×10⁻⁴ | +3.2×10⁻³ | not converged |
| 80 | 26.4256 | −3.0×10⁻² | −8.2×10⁻² | not converged |
| last | 27.058 | +3.0×10⁻² | −13 | not converged |

Branch 2 is resolved to about 10⁻⁴ up to ω ≈ 17.5 and to 10⁻³ at ω ≈ 20. Beyond ω ≈ 26 it is not resolved, and that is a
result.

**The fractions' second sheet.** [`second_branch_sheets.csv`](../solver/inner_conv/data/second_branch_sheets.csv) has
the five fractions of `large_d_period.py` at 1/z, the second sheet. They agree with the solver near the fold. Past e ≈
−0.044 they are 29.4 (28.7 to 29.7) at e = −0.0441, 40.1 (36.3 to 42.0) at −0.0388 and 53.8 (37 to 65) at −0.0335, and
below about −0.036 the five fractions disagree by more than 30%. The look at order 61 of ω growing without limit as e
goes to 0 from below is a property of the polynomial degree and is not established.

**Solutions 2 to 4.** Their first sheets start at their own branch points: solution 2 at e ≈ −0.0362 with ω ≈ 11.4,
solutions 3 and 4 at ω ≈ 7 to 10. Branch 2 of solution 1 is above 11.2 and rising at every e where it is resolved, and
at e = −0.0362 it is not resolved. So it does not meet them in the resolved range, and whether it does at ω above 27 is
not settled.

## 6. Controls

Each exits 1 with a FAIL line for its own reason. Logs of the run are in the raw folder.

| check | command | exit | decisive line |
|---|---|---|---|
| step 1 against the fractions | `check_step1 ser17.npz --M=13 --J=30 --nt=30 --es=-0.0449,-0.02,-0.01,0.02` | 0 | 0 of 4 points outside their bars |
| same, dropping the term 2eδZ | `… --mutate=kinetic` | 1 | 4 of 4 points outside their bars (off by 0.12 at e = −0.01) |
| Newton from branch 1 returns to branch 1 | `controls tr13_30.npz` | 0 | off branch 1 by 3.6×10⁻¹⁵ |
| same, started from branch 2 | `controls … --mutate=flip` | 1 | did not return to branch 1 (off by 5.1) |
| B scaled by 3 not counted converged | `controls tr13_30.npz` | 0 | residual 6.5×10⁷³, reported converged False |
| same, forced to count | `controls … --mutate=accept` | 1 | counted converged with a large residual |
| pole planted in the ω data | `check_pole tr13_30.npz --M=13 --J=30 --a=0.1 --k=12` | 0 | planted 1.0×10⁻⁹, recovered +1.000×10⁻⁹ |
| same, nothing planted | `… --mutate=blind` | 1 | recovered +0.000 |
| pole planted in the series | `check_series ser_M25_J120.json --lo=30 --hi=70 --p=8` | 0 | planted 1.0×10⁻¹³ at k 10, recovered +1.0000×10⁻¹³ |
| same, nothing planted | `… --mutate=blind` | 1 | recovered +0.0000 |
| a simple pole of E_k, smooth ω | `check_resonance resonance.csv` | 0 | 5 of 5 values of k pass |
| same, pole column times the offset | `… --mutate=smooth` | 1 | 5 of 5 values of k fail |
| picture equals its tables | `plot_second_branch.py --check` | 0 | 169 rows, the same picture |
| same, one row dropped | `… --mutate=drop` | 1 | 168 rows, another picture |

A pole planted into the solver's own h_k is absorbed by Newton: it moves the constraint to h = −s and makes no pole in
ω. So the planted poles go into the data of the fits.

## 7. What should change in DERIVED_PERIOD.md

(The file is not edited here.)

- The look at order 61, ω of the second branch growing without limit as e → 0 from below, is a Padé artifact beyond e ≈
  −0.036 (§5), not a result.
- n_s: the fits give −18.2934 to −18.2936 (a spread over fit choices) and the solver's fold row −18.2941 in steps of
  0.003, against the note's −18.2932.
- The orders above about 75 of the 91-order run are truncation limited (§4). Quote none of them.
- The resonance at e_k = −1/(2k + 1), k ≥ 9, is a pole of the field and not of ω (§2, §4). The convergence of the series
  is still not proved and is not shown beyond order about 80.

## 8. What is not done

- k = 9 is not scanned (the fold is 0.002 away), and the scans at (13, 60) and (17, 80) stalled.
- The resonance table is at (M 13, J 30) only. The ω scans have four truncations and agree.
- Step 1 does not converge at e ≥ 0.04 (D ≤ 27) at any truncation tried.
- Branch 2 is traced at (13, 30) only, and beyond ω ≈ 20 it is not converged in J. No J ladder reaches past ω = 27.
- Whether branch 2 ends, goes to infinite ω, or meets another solution is open.

## 9. Commands

Every command line of the runs is in the README of the raw folder `I1326-branch2-dh610` of
[choptuik-large-d-raw2](https://github.com/nmoinvaz/choptuik-large-d-raw2); clone it beside the checkout. The subcommands of
[`second_branch.py`](../solver/inner_conv/second_branch.py) are listed in its docstring. The tables of
`solver/inner_conv/data/` are rebuilt, from the raw folder's csv and npz files, with

```
python3 solver/inner_conv/second_branch.py tables --poles=<poles_*.csv> --step1=<step1_*.csv> --resolution=<resolution.csv> \
    --series=<series_poles.csv> --resonance=<resonance.csv> --trace=<tr13_30.npz>
python3 solver/inner_conv/second_branch.py onset <ser_M25_J120.json> --poles=solver/inner_conv/data/second_branch_series_poles.csv \
    --csv=solver/inner_conv/data/second_branch_onset.csv
python3 solver/inner_conv/plot_second_branch.py
```

The plot script takes the standard library only, and no script here needs `np.longdouble`.
