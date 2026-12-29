# The metric's reaction on the shift map at finite D (#1326)

Status words as in [AGENTS.md](../AGENTS.md). e = 1/(D − 2), E = c_s/c, ζ = φ_s, κ = Dφ, u a test field, τ(u) = 0 its
equation (finite e, [MODE_TONES_FINITE_D.md](MODE_TONES_FINITE_D.md) section 1). The code is
`solver/newmath/mode_reaction_check.py` (sympy) and `solver/newmath/mode_reaction.py` (numbers; imports
`solver/inner_conv/mode_finite.py`); its docstring has every command. Statement of the identity:
[A_all_modes_shift.md](../proof/A_all_modes_shift.md) section 5.

**Verdict.** (1) With the map of D = ∞ kept, p = Df + κa and g = Da + κf/2, the linearized wave equation is ρ₁ = D²τ +
eR₁ and the metric equation ρ₂ = −κDτ/(2(1 − e)) + eR₂. R₁ and R₂ are explicit and linear in u (54 and 62 terms; the
coefficients of e¹ have 32 and 34, in `mode_reaction_R.txt`). *Checked symbolically.* (2) The eigenproblem on u is the
test field's plus 2 plus the reaction. Its roots are the solved rates: solution 2 at D 18.058 to 2×10⁻⁶, solution 3 at D
24.481 to 9×10⁻⁴, solution 4 at D 30.537 to 3×10⁻⁴ for M ≥ 25 (the M series stops moving at 4×10⁻⁵ between M 25 and 29).
The first pair of solution 2 at D 20.474, 23.800 and 28.507 equals the solved pair to 2×10⁻⁵ (Re), 5×10⁻⁵ (Im); its sq
crosses 0 at D 19.22 to 19.23 against the solved 19.23 (*numerical evidence*). (3) The O(e) change of the steady rate
gives a₁ = −0.4732, FRONT_SLOPE.md's −0.472663 within 5×10⁻⁴. (4) The echo mean of the background (H = 0) does not make
the pair meet; neither does the stack cut at H ≤ 4. The pair follows the full one from H = 8 on. (5) One term of the
reaction does it: the variation of E answered at its own radius, `lop`. With it off sq is 0.47 at D 20.47 where the full
one is 0.024; the other three switches move sq by less than 0.01 each at D 20.47, and with all three off the pair still
meets, at D 17.5. With `dw` off no pair is near 2.3 at all. Only solution 2 was tested. (6) *Proved* for formal series
in s: every mode comes from exactly one u ([A_all_modes_shift.md](../proof/A_all_modes_shift.md) section 5).

**What the agreement in (2) means.** With the whole reaction kept, the equation on u is the full linearized system in a
new variable. So the match with the solved rates tests the rewriting and (6). It names no cause. The cuts and
the switches in (4) and (5) do that.

![Swing of the two lowest rates of solution 2: light alone, without the term lop, and solved](../solver/newmath/mode_reaction.svg)

*Drawn by `solver/newmath/plot_mode_reaction.py`.*

## 1. Proved and assumed

- *Checked symbolically*: ρ₁ and ρ₂ above, in the jets of κ, ζ, f = Du, u_s, a and E, s, e (fourth derivative). Both R
  are divisible by e. Controls of `mode_reaction_check.py`, each exit 1: `--mutate=sign`, `gauge`, `coef`, `mom` (the
  momentum constraint with 1 + e in place of 1 − e).
- *Proved* from the identity: if u solves ρ₁(u) = 0, with g the solution of ρ₂ = 0, g(0) = 0, then (p, g) is a
  perturbation of the solution with the rate of u plus 2. Here g = Da + κf/2 + g̃ and g̃ is nonlocal in s, driven by τ.
  So the naive map alone is not an eigenproblem, and at e = 0 the new operator agrees with D²τ on solutions only.
- *Proved* for formal series in s: every mode comes from exactly one u, unless its rate is 2 − 2n or 1 − 2n up to a
  multiple of the echo's frequency. Convergence is not shown. Sections 3 to 5 test it.

## 2. Numbers

Unknown (χ, Q = Dχ) on the powers of v = u/(u + a), J powers, odd harmonics |μ| ≤ M. Row 2 is τ + x((DD)⁻¹ρ₁ − τ); x = 0
is the test pencil, x = 1 the full problem. Roots by nonlinear inverse iteration. The first pair is continued from x = 0
in steps of 0.25. A step that lands far away is a lost root; rows with sq above 5 are lost and not used. On a
larger block the path can also jump to another nearby root: at (J, M) = (70, 17) and D 20.4744 it leaves the pair
between scale 0.5 and 0.5625 even in steps of 0.0625. `rates` started at the solved pair with the whole reaction gives
2.36467132 ± 0.15428037i there, the solved 2.36467135 ± 0.15428057i. Checks
(`mode_reaction.py check`, exit 0): the momentum constraint DE = κζ(1 − e + 2esE) on solution 2 at D 18.058 (residual
6.6×10⁻⁸, limit 10⁻⁶); at D = ∞ the root near 0.207 + 1.187i with and without the reaction (1.3×10⁻⁶ at M 13, 2.1×10⁻⁷
at M 17 and 21); with `--rates` the steady rate. Each exits 1 under `--mutate=mom`, `sign`, `nog` (g = 0); with
`--rates`, `noeps` too. A fifth, `gauge` (a₀ = 0), did not fail and was removed: a₀ only reparametrizes the map.

## 3. The solved rates

Targets are the solved rates of `chain_finite_pairs.csv`, from the block of that D with the smallest
`known_modes_off_by`: solution 2 block A (J 100, M 33, 3.9×10⁻¹⁰), solution 3 block A (J 100, M 33, 9.7×10⁻⁶), solution
4 block J110M33 (J 110, M 33, 1.0×10⁻³; block A, J 100, has 1.0×10⁻² and its steady rate 1.389500 is not the solved
one). `chain_finite_modes_new.csv` and `mode_finite_dd.csv` agree with the targets to 3×10⁻⁶ (solutions 2, 3) and
1.0×10⁻⁴ (solution 4, dd 1.394719 at J 110 M 33). Solution 4's L1 and L2 were not run.

| solution, D | J, M | steady | L1 | L2 | difference from solved steady |
|---|---|---|---|---|---|
| 2, 18.058 | 60, 23 | 1.562249 | 2.237764 | 2.537783 | 2.3×10⁻⁶ |
| 3, 24.4812 | 100, 17 | 1.444849 | 2.051456 | 2.289815 | 7.1×10⁻⁴ (L1 8.7×10⁻⁴) |
| 4, 30.5369 | 110, 13 | 0.863175 | | | 0.53 |
| 4, 30.5369 | 110, 17 | 1.465220 | | | 7.0×10⁻² |
| 4, 30.5369 | 110, 21 | 1.397844 | | | 3.0×10⁻³ |
| 4, 30.5369 | 110, 25 | 1.394568 | | | 2.5×10⁻⁴ |
| 4, 30.5369 | 110, 29 | 1.394520 | | | 3.0×10⁻⁴ |

The solved steady rate of solution 4 is 1.394818 (J 110, M 33); the rows' start 1.3895 is a start only. The M series
shows a truncation, not a gap. Rows M 21, 25 and 29 need 6.9, 9.6 and 12.8 GB (logs in raw2 `I1326-dh610/dh170`).
Without the reaction solution 2 gives 1.99989 and the pair 2.33967 ± 0.90876i, the stack's (MODE_TONES_FINITE_D.md
section 8). Solution 4's pair and solution 3's at M 17 were not run.

## 4. First order in e

`mode_reaction.py slope`, solution 2: (rate at x = 1 − rate at x = 0)/e against a₁ = −0.472663.

| D | e | (rate₁ − rate₀)/e |
|---|---|---|
| 1468.42 | 6.82×10⁻⁴ | −0.551618 |
| 371.121 | 2.709×10⁻³ | −0.781181 |
| 167.939 | 6.026×10⁻³ | −1.145114 |

A parabola in e through the three gives −0.4732 at e = 0 (a fit-choice spread, not an enclosure; the e² coefficient is
about −115). `--mutate=sign` gives −29800 at D 1468.42. Solutions 3 and 4 (a₁ = −3.663, −6.675) were not run.

## 5. The pair of solution 2, sq at x = 1

sq of the first pair; negative means a real pair. Solved: 0.023802, 0.087550, 0.179062 at D 20.4744, 23.8003, 28.5071.
J 60, M 13. `mode_reaction.py pair`, `cross`; tables `mode_reaction_pairs.csv`, `mode_reaction_cross.csv`.

| harmonics kept | D 20.4744 | D 23.8003 | D 28.5071 | zero of sq, line / parabola through D |
|---|---|---|---|---|
| all (stack) | 0.023786 | 0.087534 | 0.179055 | 19.233 / 19.223 (solved 19.23) |
| 12 | 0.023778 | | | |
| 8 | 0.022257 | | | |
| 6 | 0.036547 | 0.097898 | 0.184101 | 18.49 / 18.50 |
| 4 | 0.127001 | | | |
| 3 | 0.188109 | | | |
| 2 | 0.154591 | | | |
| 1 | 0.785287 | 0.924870 | | no zero (line: D 1.8) |
| 0 (echo means) | root lost (x = 1: 4.09, another root) | | | |

With the test field alone (x = 0) sq is 0.8616, 0.9041 at D 20.47, 23.80. At H = 0 the continuation (steps 0, 0.5, 0.7,
0.8, 0.9, 0.95, 1) goes from sq 0.841 to 0.888 at x = 0.5, then to roots near 0 + 0.6i (sq 0.39 to 0.60), and at x = 1
lands on another root (sq 4.09). No meeting was found; it is not shown that none exists. H = 2 to 4 stay apart (0.13 to
0.19); H = 6 and above are close to the full result. The forecast written before the run, that H ≥ 2 merges, was wrong.

## 6. One term of the reaction off, sq at x = 1

| off | D 18.058 | D 20.4744 | D 23.8003 | D 28.5071 | zero of sq, line through 20.47 and 23.80 |
|---|---|---|---|---|---|
| none | | 0.023786 | 0.087534 | 0.179055 | 19.23 |
| pz | | 0.030919 | 0.098395 | | 18.95 |
| f1 | | 0.028564 | 0.096507 | | 19.08 |
| ze | | 0.030351 | 0.088975 | | 18.75 |
| pz, f1 | | 0.037199 | | | |
| pz, f1, ze | | 0.054286 | 0.115479 | 0.204241 | 17.52 |
| lop | 0.422467 | 0.472301 | 0.536176 | 0.616753 | none (−4) |
| dw | | lost | lost | | |

With only `lop` and `dw` kept (pz, f1 and ze off) sq falls from the test field's 0.8616 to 0.0543 at D 20.47, and the
pair still meets, at D 17.5 in place of 19.23. The three small terms move the meeting by 1.7 in D. Without `lop` the
pair stays apart at all four D. On the larger block (70, 17) at D 20.4744 sq is 0.472357 with `lop` off and 0.861620
for the test field, so the block is not the reason. All of this is solution 2.

Steady rates at D 18.058 with one term off (J 60, M 17), against the same switches in `mode_finite.py`'s own equations
at J 100, M 29 (raw2 `I1326-pair-pull/terms`; differences 1.5×10⁻⁴ or less): pz 1.555104 (1.55511), f1 1.627407
(1.62741), lop 1.719082 + 0.541356i (1.71909 + 0.54133i), dw 1.325242 (1.32539), ze 1.460934 (1.46094). With dw off, J
60 M 13: 1.859609, 3.133472, 3.465427, 1.067469 + 1.928384i, against 1.86260, 3.13351, 3.46549, 1.06129 + 1.92519i
(3×10⁻³ to 7×10⁻³ off, truncation). The pair of the test field cannot be continued to dw off: its root is lost at x =
0.1, so that spectrum has no pair near 2.3.

## 7. How the split maps onto the ablation's names

ρ₁ takes the wave operator's e terms on p, ρ₂ fixes g. Switching a name off changes the equation, not one term of R.

| name | term | where it sits in this split |
|---|---|---|
| dw | (1 + e)p_s + 2esp_ss + 2esEp_s in the wave equation of p | the same terms on u go into τ; the part left over by the map is in R₁ |
| ze | 2es·ζ·g_s in ρ₁ | the ζ terms of R₁, through g̃ |
| lop | the e₁ terms of the operator on g_s: (1 + 2e₁) + 2e₁θ − e₁u(q − 2E) | g̃, so R₂ and, through it, R₁ |
| f1 | e₁uE in the source factor of ρ₂ | R₂ |
| pz | e·u·ζ·p_s in δq | R₂ |

The 32 and 34 terms of R₁, R₂ were not switched off one at a time here.

## 8. Not done

- The pairs of solutions 3 and 4 with the harmonic cuts and the term switches (only solution 2, D 20.47 to 28.51).
- The slopes of solutions 3 and 4; solution 4's M 29 and its pair.
- The map's surjectivity at finite e.
