# How strong the pull is at large D, and why it goes with k/(D − 2) (#1326)

Status words as in [AGENTS.md](../AGENTS.md). L is a growing rate, S = (Im L)² of the first pair of solution k,
z = k/(D − 2), e = 1/(D − 2), ω = 2π/Δ the echo's frequency. J is half the mean of F² on the light cone
([cone_law_J.csv](../solver/newmath/cone_law_J.csv)), 2k at leading order.

**Verdict.** At D = ∞ the slope dS/dz of solutions 2 to 12 goes from −31.0 to −19.4 and is still moving. *Numerical
evidence* puts its limit between −13.0 and −13.5, if Im L → 1 and J/(2k) → 1. One term of the equations carries its
growth with k, `dw` = e(1 + 2u∂u)Z. The swing follows the echo's frequency: d ln(Im L)/de = R d ln ω²/de with
R between 0.936 and 0.938 for k = 6 to 12. The background's d ln ω²/de tends to c₁k with c₁ = −6.943 from the limit curve, so the
constant is 2c₁R = −13.0. That gives the "why k" at first order, but R is *measured*, not derived.

The explanation asked for, one share per wave, does not exist: the D = ∞ solutions have one wave, at every k tried. The
collapse on k/(D − 2) at k = 5 to 10, rather than on ω²/(D − 2), is **not derived**.

![The slope of the squared swing at D = infinity for k = 2 to 12, falling toward 13 in size, and the two factors it is made of](../solver/newmath/pull_strength.svg)

Drawn by `solver/newmath/plot_pull_strength.py`.

## 1. The slope at D = ∞ (*numerical evidence*)

S = S(0) + (dS/dz) z + …, with dS/dz = 2 Im L₀ Im a₁ / k and a₁ = dL/de of [DOT_SLOPE.md](DOT_SLOPE.md) 1. Table
[pull_strength.csv](../solver/newmath/pull_strength.csv), the largest block run for each k; every block is in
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

"Change" is the relative change of Im a₁ from the next smaller block. It is the harmonics, not the powers: at k = 8,
J 100 ([dot_slope_blind_slopes.csv](../solver/newmath/dot_slope_blind_slopes.csv)) and J 104 agree at M 25, and M 29
moves Im a₁ by 1.8×10⁻⁴. At k = 16 the background did not converge at (J 120, M 29).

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
| 2c₁R, R of k ≥ 6 | −12.99 to −13.03 | R stays; c₁ of the limit curve |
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

**What is not derived.** The factor R = 0.936 between the swing's shift and the frequency's. The large-ω theory of
[CONNECTION_LAWS.md](CONNECTION_LAWS.md) 5 has a step off by 27% at k = 10 and was not used.

**k/(D − 2) at the k reached.** The argument above gives k/(D − 2) only in the limit. At k = 5 to 10, ω²/k is still 3.9
to 5.2 rather than 1.895, and yet S collapses on k/(D − 2) far better than on ω²/(D − 2). Nothing here explains that.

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
  It does not fall toward zero with falling D as the full S does.
- **With only `lop` and `dw`** S still falls with D. It is above the full S by about 0.03 at all six D.
- Below the table the full pair has met and is real. With only `lop` and `dw`, solution 3 at D 24.4812 still swings:
  S = 0.029, against −0.014. @LOW4@
- So the meeting needs `lop`. `pz`, `f1` and `ze` together move S by only 0.03, but that is enough to move the meeting
  of solution 3 below D 24.48.

With every term on, the block reproduces the solved S, except solution 4 at D 34.116, near its meeting (0.0198 against 0.0156 at (80, 17)). The
pairs with `lop` off were followed from the test field's pair in scale steps of 0.0625. The others start at the solved
value.

A note on `mode_reaction.py`'s `root_near`: it accepts a step below its tolerance at the first iteration, where the
vector is still random. Twice such a step left a root where it was. `pull_strength.py` takes at least three.

## 5. Files

| File | Command (from the root) |
|---|---|
| `pull_strength_terms.csv` | `python3 solver/newmath/pull_strength.py slope STATE... --J= --M= --csv=` |
| `pull_strength.csv` | `python3 solver/newmath/pull_strength.py table` |
| `pull_strength_limit.csv` | `python3 solver/newmath/pull_strength.py limit` |
| `pull_strength_waves.csv` | `python3 solver/newmath/pull_strength.py waves STATE... --csv=` |
| `pull_strength_switch.csv` | `python3 solver/newmath/pull_strength.py switch ...`, then `collect` |
| `pull_strength.svg` | `python3 solver/newmath/plot_pull_strength.py` |

Checks, each exit 1 under its mutation: `check STATE` (the term split against `dot_slope.py`;
`--mutate=drop|recur|psi`), `waves` (`--mutate=wave`), `limit` (planted limit; `--mutate=plant`), `scaling`
(`--mutate=power`), `switch ... --switch=none` (the solved S; `--mutate=sign`). The states and run logs are in the raw
folder `I1326-strength-win2` of choptuik-large-d-raw2.
