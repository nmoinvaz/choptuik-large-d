# The action to the point next to the center, and the size of the source (#1326)

```
ln|K| - ln ω - action, at each solution     o point steady (spread ≤ 0.04)     ? point unsteady (0.15 to 0.28)
solution      8     12    16    20    28    36    50    75    100
   -0.07            ?
   -0.09                                          o
   -0.10                        ?
   -0.11                              o
   -0.14                                    o
   -0.15                                                o
   -0.19                  ?                                   o
   -0.25      o
```

One row would have meant a law with one number. It is not one row.

## Verdict

1. **The relation ln|K| = c + ln ω + action is refuted** (*numerical evidence*). Between solutions 75 and 100 the right
   side grows as ω^2.49 and ln|K| as ω^2.16. With the points used before it forecast 5.92 for solution 100 (5.67 in the
   square root's convention), and 5.81 was read.
2. **Solution 8 no longer stands far off.** Its point is the steadiest of all (spread 0.001), and it misses the others
   by about 0.1, where the point used before missed by 1.0.
3. **No power ω^(3/2) and no term in 3π comes out.** One power of ω comes from the transfer, and the rest sits in the
   center's own correction in 1/ω² near S = −S₀.
4. **The limit of that correction is not readable.** So the power it would add is not derived.
5. **Whether the action depends on ω alone is not settled.** At a held shape only about 110 terms are usable, and they
   read the action to about 0.3.

## The point and the action

C² is the squared length of the solved center, C₀² the closed form's, S = ω²s and S₀ the closed form's pole. The action
is `size_added` of [`sqrtlaw.py`](../solver/inner_conv/sqrtlaw.py), taken to the complex singular point of C² next to
the center, at S/S₀ + 1 = Y/ω. [`sing_action.py`](../solver/inner_conv/sing_action.py) finds the point by differential
approximants of the Taylor series and continues C² to it (`data/sing_action.csv`). Nothing is fitted.

| solution | ω | Re Y | Im Y | spread of Y | action | its part from C² − C₀² | ln\|K\| | rest |
|---|---|---|---|---|---|---|---|---|
| 8 | 5.841 | −1.079 | 1.895 | 0.001 | 1.830 | 0.393 | 3.345 | −0.251 |
| 12 | 6.648 | −1.269 | 1.701 | 0.149 | 1.920 | 0.693 | 3.746 | −0.068 |
| 16 | 7.343 | −1.116 | 1.501 | 0.279 | 2.218 | 1.091 | 4.023 | −0.188 |
| 20 | 7.963 | −1.199 | 1.446 | 0.244 | 2.266 | 1.214 | 4.236 | −0.104 |
| 28 | 9.049 | −1.069 | 1.427 | 0.026 | 2.471 | 1.155 | 4.564 | −0.110 |
| 36 | 9.996 | −0.982 | 1.368 | 0.039 | 2.669 | 1.293 | 4.833 | −0.138 |
| 50 | 11.438 | −0.944 | 1.323 | 0.035 | 2.802 | 1.351 | 5.153 | −0.086 |
| 75 | 13.591 | −0.856 | 1.233 | 0.026 | 3.074 | 1.633 | 5.537 | −0.147 |
| 100 | 15.415 | −0.781 | 1.215 | 0.022 | 3.261 | 1.695 | 5.809 | −0.188 |

- ln|K| is `ln_K_0` of `data/ladder_arms_zero.csv` of the tangent reading of the two parts of the misfit, with its
  terms in ω. That file is not in this branch.
- With F = 3 or 12 in place of 6 in u = S/(S + F S₀), the action moves by at most 0.03 at 8 and at 28 to 100. This is a
  range over choices, not a bound.
- At 12, 16 and 20 the orders' roots scatter, and those three rows carry little weight.
- From 50 to 100 the rest falls from −0.086 to −0.188, three times that range.

## The growth near S = −S₀

Let η = 1 + S/S₀ and g(η) = ω²(C² − C₀²)η on the real line. If g had a limit at η = 0, the action would hold
(g/4S₀) ln ω, and the power of ω in K would be 1 + g/4S₀. `data/sing_action_g.csv`, g/(1 − η)²:

| solution | η = 0.5 | 0.35 | 0.25 | 0.18 | 0.14 | 0.11 | 0.09 |
|---|---|---|---|---|---|---|---|
| 20 | 0.373 | 0.439 | 0.474 | 0.477 | 0.459 | 0.430 | 0.398 |
| 50 | 0.330 | 0.400 | 0.450 | 0.476 | 0.479 | 0.467 | 0.447 |
| 100 | 0.301 | 0.372 | 0.428 | 0.466 | 0.482 | 0.484 | 0.476 |

- The flat stretch near 0.48 ends where ωη falls below about 2. There the inner region starts, so η → 0 cannot be read.
- g → constant needs the inner problem's first correction, of relative order Y⁻², to vanish. Otherwise g grows like
  ln² η. That coefficient is not derived: `notes/SOURCE_INNER.md` drops the change of time along a segment,
  which enters at that order.
- With g = 0.48 the power 1 + g/4S₀ would rise from 1.64 at solution 20 to 1.73 at 100. The local power read from ln|K|
  falls, from 3.10 between 8 and 12 to 2.16 between 75 and 100.

## A held shape

If the relation held and K depended on ω alone, the action would not change with the shape ℓ = ln(2ω/artanh k) at fixed
ω. Two states were solved at a solution's ω and at another ℓ. `data/sing_action_held.csv`:

| state | ω | ℓ | action, all terms | action from 90 to 110 terms, F = 3, 6, 12 |
|---|---|---|---|---|
| solution 28 | 9.049 | 6.033 | 2.471 | 2.31 to 2.72 |
| held | 9.049 | 5.733 | not read | 2.04 to 2.43 |
| solution 36 | 9.996 | 6.197 | 2.669 | 2.50 to 2.98 |
| held | 9.996 | 5.519 | not read | 2.62 to 2.86 |

- The held series are noise from about term 125, and solution 36's shows none to term 287. For the shape at ℓ = 5.519,
  320 bits, octo-double and 125 written digits in place of 80 did not move this. The cause is not known.
- These are ranges over choices, not bounds. From 110 terms solution 28 reads 2.61 to 2.72 at all three F, 0.14 to 0.25
  above its value from all terms. So agreement between the F says nothing at this length.
- The test asks for about 0.03.

## The method

Second-order differential approximants (Guttmann and Joyce, J. Phys. A 5, L81, 1972; Fisher and Au-Yang, J. Phys. A 12,
1677, 1979) give the point. Padé approximants after a conformal map (Costin and Dunne, Commun. Math. Phys. 392, 863,
2022) give C² on the way to it. The series is formed at 1500 bits from solved states of the recursion, which are not in
this branch.

## How it was checked

From `solver/inner_conv`, with the packages of [requirements.txt](../requirements.txt):

| command | what it does |
|---|---|
| `python3 sing_action.py check` | exit 0: a planted series gives its point and its value |
| `python3 sing_action.py check --mutate=NAME` | exit 1 for coef, scale, map |

`table`, `g` and `held` take the states as `N:STATE:SEED`, SEED a guess of Y. The seeds are the Y of the table above,
and for a held shape the Y of the solution at its ω.
