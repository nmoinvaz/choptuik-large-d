# How strong the pull is at large D, and why it goes with k/(D − 2) (#1326)

Status words as in [AGENTS.md](../AGENTS.md). L is a growing rate, S = (Im L)² of the first pair of solution k,
z = k/(D − 2), e = 1/(D − 2), ω = 2π/Δ the echo's frequency. J is half the mean of F² on the light cone
([cone_law_J.csv](../solver/newmath/cone_law_J.csv)), 2k at leading order.

**Verdict.** The pull follows the echo's own length. At the solved finite D, S/S∞ of solutions 5 to 9 (S∞ is S at D = ∞)
is one curve of Δ/Δ∞ to 0.0023 rms, with a real pair from Δ/Δ∞ = 1.65 on. In q = ω²/ω∞² the same curve has the slope 2R
at q = 1, with R = 0.936 at large k. The limit curve makes q a function of k/(D − 2) as k grows, with dq/dz → c₁ =
−6.943. With S∞ → 1, which is assumed (S∞ is 1.12 at k = 14), the constant at large k is dS/dz = 2c₁R = −13.0, and k/(D
− 2) is the variable because it is what the echo's length depends on. All of this is *numerical evidence*. **Neither the
curve nor R is derived.**

At D = ∞ one term of the equations carries the growth of the slope with k, `dw` = e(1 + 2u∂u)Z. The slope dS/dz itself
is still moving at the k reached, −31.0 at k = 2 and −19.4 at k = 12. The explanation asked for, one share per wave,
does not exist: the D = ∞ solutions have one wave, at every k tried.

![The slope of the squared swing at D = infinity for k = 2 to 14, falling toward 13 in size, and the two factors it is made of](../solver/newmath/pull_strength.svg)

Drawn by `solver/newmath/plot_pull_strength.py`.

## 1. The slope at D = ∞ (*numerical evidence*)

S = S(0) + (dS/dz) z + …, with dS/dz = 2 Im L₀ Im a₁ / k and a₁ = dL/de of [DOT_SLOPE.md](DOT_SLOPE.md) 1. Table
[pull_strength.csv](../solver/newmath/pull_strength.csv), the best block run for each k; every block is in
[pull_strength_terms.csv](../solver/newmath/pull_strength_terms.csv).

| k | J / M | ω | J | Im L₀ | dS/dz | R | change |
|---|---|---|---|---|---|---|---|
| 2 | 70 / 29 | 4.200 | 6.77 | 1.1874 | −31.03 | 0.9742 | < 10⁻⁷ |
| 3 | 104 / 29 | 4.536 | 9.60 | 1.1495 | −26.96 | 0.9540 | < 10⁻⁷ |
| 4 | 104 / 29 | 4.838 | 12.32 | 1.1261 | −24.73 | 0.9452 | 2.3×10⁻⁸ |
| 5 | 104 / 29 | 5.116 | 14.95 | 1.1100 | −23.28 | 0.9408 | 1.1×10⁻⁶ |
| 6 | 104 / 29 | 5.373 | 17.53 | 1.0982 | −22.26 | 0.9384 | 2.6×10⁻⁴ |
| 7 | 104 / 29 | 5.614 | 20.07 | 1.0891 | −21.49 | 0.9371 | 5.0×10⁻⁴ |
| 8 | 104 / 29 | 5.841 | 22.57 | 1.0819 | −20.89 | 0.9364 | 1.8×10⁻⁴ |
| 9 | 104 / 29 | 6.057 | 25.05 | 1.0760 | −20.40 | 0.9360 | 4.2×10⁻⁴ |
| 10 | 104 / 29 | 6.262 | 27.50 | 1.0711 | −20.00 | 0.9362 | 7.8×10⁻⁴ |
| 11 | 110 / 29 | 6.459 | 29.93 | 1.0670 | −19.66 | 0.9362 | 1.6×10⁻⁴ |
| 12 | 120 / 29 | 6.648 | 32.35 | 1.0635 | −19.36 | 0.9359 | 7.9×10⁻⁴ |
| 14 | 137 / 25 | 7.007 | 37.13 | 1.0572 | −18.90 | 0.9382 |  |

"Change" is the relative change of Im a₁ from the next smaller block. It is the harmonics, not the powers: at k = 8,
J 100 ([dot_slope_blind_slopes.csv](../solver/newmath/dot_slope_blind_slopes.csv)) and J 104 agree at M 25, and M 29
moves Im a₁ by 1.8×10⁻⁴. k = 14 has 25
harmonics and is not used in the fits. It needs all 137 powers of its state: at (120, 29) it gives −20.62. At (120, 29)
k = 16, with 141, did not converge.

**The terms.** Each term of the equations that carries e, with the background's own change that it causes (Im a₁):

| k | `dw` | `uez` + `pz` | `lop` (operator part) | `lop` (source part) |
|---|---|---|---|---|
| 2 | −27.86 | 0.000 | 1.726 | 0.000 |
| 4 | −45.68 | 0.000 | 1.770 | 0.000 |
| 6 | −62.57 | 0.000 | 1.764 | 0.000 |
| 8 | −78.97 | 0.000 | 1.751 | 0.000 |
| 10 | −95.10 | +0.002 | 1.743 | 0.000 |
| 12 | −110.94 | −0.009 | 1.727 | 0.000 |

- `dw` carries the growth. Its two parts, at the fixed solution and through the background, are each larger than their
  sum and of opposite sign.
- The `lop` terms stay at 1.7 to 1.8. The source part e₁uE(Q/2 − E) is zero at first order, since E = Q/2 at e = 0.
- `uez` and `pz` cancel to the truncation. This was not derived.

**The limit.** [pull_strength_limit.csv](../solver/newmath/pull_strength_limit.csv), states with M ≥ 29.

| Estimator | dS/dz at z = 0, k → ∞ | What it assumes |
|---|---|---|
| 2c₁R, R of k ≥ 6 | −12.99 to −13.03 | R stays; Im L₀ → 1; c₁ of the limit curve |
| fits of α = −Im a₁/J, C = −4α | −13.1 to −13.5 | Im L₀ → 1, J/(2k) → 1, the powers |

The fits are in 1, 1/J, 1/J² and four other sets of powers; the ranges are spreads over fit choices, not enclosures.
Fits of dS/dz itself give −14.2 to −16.7 and are not usable: dS/dz holds the factor J/(2k), which is 1.35 at k = 12 and
approaches 1 slowly.

## 2. The waves (*numerical evidence*)

The premise was that solution k is k nearly equal waves in ln r between the center and the light cone, each adding the
same amount. At D = ∞ there is no such row of waves.

- The light cone is at u = e x_h(θ)² ([DOT_SLOPE.md](DOT_SLOPE.md) 1), so it falls onto the center as e → 0. There is
  no interval between them.
- Outward from the center, at every u up to where the series was summed, Y has one wave per echo for k = 2 to 12. |Y₁|
  falls steadily and its phase moves by less than 0.2 rad
  ([pull_strength_waves.csv](../solver/newmath/pull_strength_waves.csv), `pull_strength.py waves`).

So there are no shares to compare. k sits in the **size** of the one wave: ω² rises with k and J = ⟨F²⟩/2 is close to
2k at leading order. The first-order slope grows with that size, not with a count of pieces.

## 3. What can be said without the solved states

**Scaling** (*checked symbolically*, `pull_strength.py scaling`). Put Y = ωy, Z = ω²z, E = ω²f, u = 2S/ω² and
∂τ = ω∂θ + L in the mode's equations. D then enters only through ν = ω²/(D − 2), at relative order 1/ω²:

```math
\partial_\theta y+\tfrac1\omega(1+L+2S\partial_S)y=c\,\Big[z+\tfrac{\nu}{\omega^2}(z+2S\partial_Sz+2Sfz)\Big],\qquad
\partial_\theta z+\tfrac1\omega(2+L+2S\partial_S)z=c\,(\partial_Sy+fy).
```

The constraint for E carries ν at the same order, and c_S = cf is unchanged.

**What follows, with one step assumed.** If the averaged equations fix L first at order 1/ω², the order where ν enters,
then L depends on D through ν alone (*formal*). On the limit curve ν = (ω²/k) z and ω²/k → 1.895 as z → 0, so at large k
it is a function of z = k/(D − 2). That the averaged equations first fix L at that order was not shown.

**The background's constant.** `limit_curve.py` gives d ln(ω²/k)/dz = c₁ = −6.943 at z = 0, so d ln ω²/de → c₁k. The
solved states agree: −(d ln ω²/de)/J extrapolates to 3.42 to 3.50, against −c₁/2 = 3.472.

**What is not derived.** The factor R = 0.936 between the swing's shift and the frequency's, and with it the constant
without the solved states. The equations give 2R for each solution numerically, as the first-order slope of section 1.

**k/(D − 2) at the k reached.** The argument above gives k/(D − 2) only in the limit. At k = 5 to 10, ω²/k is still 3.9
to 5.2 rather than 1.895. The variable that works there is the frequency itself, against its own value at D = ∞
(section 5).

## 4. Finite D: solutions 3 and 4 with terms switched off (*numerical evidence*)

The split of [MODE_REACTION.md](https://github.com/nmoinvaz/choptuik-large-d/blob/wip/i1326-reaction/notes/MODE_REACTION.md)
into a test field and the metric's reaction, `mode_reaction.py`, which is on the branch `wip/i1326-reaction`. S at
scale 1 ([pull_strength_switch.csv](../solver/newmath/pull_strength_switch.csv)):

| Solution | D | z | S solved | S, every term on | S, only `lop` and `dw` | S, `lop` off | blocks (J, M) |
|---|---|---|---|---|---|---|---|
| 3 | 27.8642 | 0.1160 | 0.0257 | 0.0258 | 0.0598 | 0.4891 | 80/17, 80/17, 80/17 |
| 3 | 32.5204 | 0.0983 | 0.0825 | 0.0825 | 0.1136 | 0.5240 | 60/17, 60/17, 60/13 |
| 3 | 39.11 | 0.0808 | 0.1671 | 0.1670 | 0.1954 | 0.5823 | 60/17, 60/17, 60/13 |
| 4 | 34.116 | 0.1245 | 0.0156 | 0.0198 | 0.0492 | 0.7841 | 80/17, 80/17, 80/13 |
| 4 | 38.9488 | 0.1083 | 0.0577 | 0.0582 | 0.0907 | 0.7234 | 80/17, 80/17, 80/13 |
| 4 | 45.6005 | 0.0917 | 0.1202 | 0.1229 | 0.1545 | 0.7074 | 80/17, 80/17, 80/13 |

- **`lop` off keeps both pairs apart**, as for solution 2. S is 0.49 to 0.58 (solution 3) and 0.71 to 0.78 (solution 4).
  It changes little with D and stays far from zero.
- **With only `lop` and `dw`** S still falls with D. It is above the full S by about 0.03 at all six D.
- Below the table the full pair has met and is real. With only `lop` and `dw`, solution 3 at D 24.4812 still swings:
  S = 0.029, against −0.014. For solution 4 at D 30.5369,
  six of seven starts end on one real root and none finds its partner, so that case is not settled.
- So the meeting needs `lop`. `pz`, `f1` and `ze` together move S by only 0.03, but that is enough to move the meeting
  of solution 3 below D 24.48.

With every term on, the block reproduces the solved S, except solution 4 at D 34.116, near its meeting (0.0198 against
0.0156 at (80, 17)). The pairs with `lop` off were followed from the test field's pair in scale steps of 0.0625. The
others start at the solved value.

A note on `mode_reaction.py`'s `root_near`: it accepts a step below its tolerance at the first iteration, where the
vector is still random. Twice such a step left a root where it was. `pull_strength.py` takes at least three.

## 5. One curve at finite D (*numerical evidence*)

At each solved run take S/S∞ and Δ/Δ∞, the echo's length over that of the same solution at D = ∞;
q = ω²/ω∞² = (Δ∞/Δ)². Runs: [pair_pull_rates.csv](../solver/newmath/pair_pull_rates.csv) (solutions 5 to 9) and
[chain_finite_pairs.csv](../solver/newmath/chain_finite_pairs.csv) (2 to 4), one block per D. Δ from
`hp/data/solutions_all_D.csv`. Δ is interpolated at two D (column `Delta_from`). The
rates are the stored ones; section 4 solves six of them again. Results in
[pull_strength_curve.csv](../solver/newmath/pull_strength_curve.csv).

![The first pair's squared swing over its value at infinite D, scattered against k/(D − 2) and lying on one curve against the echo's length](../solver/newmath/pull_strength_curve.svg)

How far the runs lie from a cubic in one variable
([pull_strength_curve_fits.csv](../solver/newmath/pull_strength_curve_fits.csv)):

| Variable | Solutions | Runs | rms | Largest |
|---|---|---|---|---|
| Δ/Δ∞ − 1 | 5 to 9 | 43 | 0.0023 | 0.0059 |
| q − 1 | 5 to 9 | 43 | 0.0035 | 0.0080 |
| z = k/(D − 2) | 5 to 9 | 43 | 0.0066 | 0.0163 |
| ω²/(D − 2) | 5 to 9 | 43 | 0.0393 | 0.1035 |
| 1/(D − 2) | 5 to 9 | 43 | 0.0497 | 0.1234 |
| q − 1 | 2 to 9 | 56 | 0.0098 | 0.0301 |
| z = k/(D − 2) | 2 to 9 | 56 | 0.0167 | 0.0638 |

- Δ/Δ∞ and q − 1 are two coordinates for one statement. The first fits a cubic better.
- Over solutions 5 to 9 it beats z = k/(D − 2) and is far ahead of ω²/(D − 2) and 1/(D − 2). It is not exact.
  Solutions 2 to 4 lie below, and close up as k grows.
- **The control** takes Δ∞ of solution k + 1 in q. The rms rises from 0.0035 to 0.0092 and fails the bar of 0.007
  (`curve --mutate=other`). The bar was fixed before the run; the closeness it tests was already known.

**Where the pair meets** ([pull_strength_curve_meet.csv](../solver/newmath/pull_strength_curve_meet.csv)), between the
two solved runs around S = 0:

| k | q at S = 0 | Δ/Δ∞ at S = 0 |
|---|---|---|
| 2 | 0.406 | 1.570 |
| 3 | 0.380 | 1.622 |
| 4 | 0.370 | 1.644 |
| 5 | 0.367 | 1.650 |
| 6 | 0.366 | 1.653 |

Solutions 7 to 9 have no solved run with a real pair.

**The slope at q = 1 is 2R by definition:** d(S/S∞)/dq = 2 Im a₁ / (Im L₀ · d ln ω²/de). So its approach at large D,
checks the finite-D rates against the D = ∞ slope: (1 − S/S∞)/(1 − q) = 1.872 at D 1626 for k = 6, against 2R = 1.877.
It is not a second argument for the curve.

**R belongs to the pair, not to the solution.** For each pair of solutions 2 to 7, numbered by Re L, the same ratio
([pull_strength_dots.csv](../solver/newmath/pull_strength_dots.csv)):

| k | pair 1 | pair 2 | pair 3 | pair 4 | pair 5 | pair 6 |
|---|---|---|---|---|---|---|
| 2 | 0.974 |  |  |  |  |  |
| 3 | 0.954 | 0.692 |  |  |  |  |
| 4 | 0.945 | 0.690 | 0.601 |  |  |  |
| 5 | 0.941 | 0.688 | 0.605 | 0.555 |  |  |
| 6 | 0.938 | 0.687 | 0.608 | 0.560 | 0.472 |  |
| 7 | 0.937 | 0.686 | 0.610 | 0.565 | 0.533 | 0.509 |

- Pairs 1 to 4 are nearly constant in k. The fifth of k = 6 sits next to the mirror Im L = ω and is off.
- At k = 7 the sixth pair is stored as its mirror image, 2ω − Im L. R is for the pair itself.
- Along the chain of k = 7, R falls from 0.94 to 0.51. A rate that only scaled with ω would have R = ½, which the first
  pair is far from.

**The open step: neither `f` nor its slope comes from the equations yet.** It needs the first pair's rate at large ω on
the limit curve's wave as a function of ν = ω²/(D − 2) (section 3): the slope of ln Im L at ν = 0 is then R, and the
whole function gives `f`. There is no leading order to expand in ν. The one large-ω theory of the modes
([CONNECTION_LAWS.md](CONNECTION_LAWS.md) 6, *formal*, ν = 0) has a step off by 37% at solution 5 and 27% at 10. What it
lacks is named in section 7 there: the size and phase of the wave that the center sends to the light cone.

## 6. Files

| File | Command (from the root) |
|---|---|
| `pull_strength_terms.csv` | `python3 solver/newmath/pull_strength.py slope STATE... --J= --M= --csv=` |
| `pull_strength.csv` | `python3 solver/newmath/pull_strength.py table` |
| `pull_strength_limit.csv` | `python3 solver/newmath/pull_strength.py limit` |
| `pull_strength_waves.csv` | `python3 solver/newmath/pull_strength.py waves STATE... --csv=` |
| `pull_strength_switch.csv` | `python3 solver/newmath/pull_strength.py switch ... --csv=`, then `collect CSV...` |
| `pull_strength_dots.csv` | `python3 solver/newmath/pull_strength.py table` |
| `pull_strength_curve.csv`, `_curve_fits.csv`, `_curve_meet.csv` | `python3 solver/newmath/pull_strength.py curve` |
| `pull_strength.svg`, `pull_strength_curve.svg` | `python3 solver/newmath/plot_pull_strength.py` |

Checks, each exit 1 under its mutation: `check STATE` (the term split against `dot_slope.py`;
`--mutate=drop|recur|psi`), `curve` (one curve; `--mutate=other`), `waves` (`--mutate=wave`), `limit` (planted limit;
`--mutate=plant`), `scaling` (`--mutate=power`), `switch ... --switch=none` (the solved S; `--mutate=sign`). The states
and run logs are in the raw folder `I1326-strength-win2` of choptuik-large-d-raw2.
