# The two parts of the misfit apart, by one tangent (#1326)

At D = ∞ a solution of the center's equations is a zero of one complex number g. Near u = 0 two exponentially small
parts of the center's solution arrive at it. The *source* comes from the zigzag at S = −S₀, with amplitude 𝒦. The
*tail* comes from S = ∞, with its own factor τ (notes/LADDER_LAW.md, "The two parts apart, next to the solutions").
This note reads both at one solution by one tangent run of the recursion, and reads them at the high solutions that
the held solves of that section cannot reach.

**S and S₀.** S = ω²s, where s is the variable along which the action E(k) is integrated from the zigzag to s = ∞
(`ladder_law_tail.tail`). S₀ = artanh(B/b)/(2B), the distance from the zigzag at S = −S₀ to S = 0, for the shape's b
and B (`ladder_law_tail.action`). A reading is taken from the recursion's power J, and S/S₀ is the place in the tail's
integral that power samples: the integral over u > 0 of the tail's jump, cut at S = 3S₀, has its peak for the top power
J + 1 at S/S₀.

*Status:* all numbers below are *numerical evidence*. Nothing is certified or proved. The error bars are named where
they are given.

## The reading

Let l, n be the size and phase conditions of `ladder_law_tail.conditions` (size, and phase/2). Then

```math
g=\text{tail}\cdot\bigl(\tau+\mathcal K\,e^{\,l+2\pi i n}\cdots\bigr),
```

and at a solution g = 0. So ∂g/∂l is the source part itself, of the size of τ, and ∂g/∂n is 2πi times it. One tangent
of the recursion at the stored state (`LADDER_TANGENT=1 ladder STATE OUT 0 1 THREADS`, the derivative in A and ω of the
first harmonic of Y at the power J + 1 and of the change in L, every harmonic |m| ≥ 3 of Y_(J+1) held at 0) gives g_A
and g_ω. A finite-difference Jacobian d(l, n, ell)/d(A, ω) turns them into g_l and g_n. Each is divided by the tail's
growth to the order J (`ladder_law_tail.late`, no free number), with the swing of the field's exponent taken out. The
part that turns with e^(2πin) is the source. Its conjugate, the backward part, is a control that stays small (0.30 of
the forward part at solution 75).

`python3 solver/inner_conv/arms_apart.py N STATE --write` reads one solution and writes its row of
`data/ladder_arms_apart.csv`. The quoted ln|τ| is the mean of the l-only and the n-only readings. `spread_ln` is their
difference. ln|𝒦| is ln|τ| less the size condition.

## The law: one line in √(S/S₀)

A reading depends on the power J it was taken at, through S/S₀, and the dependence is not a constant shift. At
solution 8 (M 25 except J 90 at M 41) five powers give

| J | S/S₀ | ln\|τ\|, mean of l and n | l only | n only | turns of τ |
|---|---|---|---|---|---|
| 90 | 1.0004 | −3.0832 | −3.239 | −2.948 | 0.0192 |
| 120 | 0.5459 | −3.3167 | −3.376 | −3.258 | 0.0239 |
| 160 | 0.3472 | −3.4567 | −3.549 | −3.372 | 0.0226 |
| 190 | 0.2727 | −3.5183 | −3.5054 | −3.5309 | 0.0213 |
| 220 | 0.2251 | −3.5556 | −3.611 | −3.500 | 0.0206 |

(`data/ladder_arms_apart.csv`; `arms_apart.py law 8` prints the fits.) The mean of the readings is a straight line in
√(S/S₀), with a smaller rms than any other power of S/S₀ or 1/J:

| abscissa | limit at S/S₀ = 0 | slope | rms of the fit (5 points) |
|---|---|---|---|
| (S/S₀)^¼ | −4.6248 | 1.5335 | 0.0091 |
| (S/S₀)^½ | −3.9883 | 0.9055 | 0.0024 |
| (S/S₀)^¾ | −3.7783 | 0.7024 | 0.0088 |
| S/S₀ | −3.6752 | 0.6045 | 0.0167 |
| 1/J | −3.8983 | 72.14 | 0.0132 |

The l-only and the n-only readings alone are not lines (rms 0.03). They move against each other, so the noise cancels in
their mean.

*Test at J 190, written before the run* (forecast.md): the line through J 90, 120, 160 and 220 gave −3.514 (mine) and
−3.518 (t5's fit), each with a tolerance of 0.01. The reading is −3.5183. Pass. The l-only reading alone (forecast
−3.575) and the n-only (−3.454) miss by 0.07 and 0.08.

*Test at a second solution, written before the run.* At solution 16 (M 33) the slope 0.911 and the stored J 153 reading
(S/S₀ 1.2829, −3.337) forecast −3.687 at J 215 and −3.834 at J 290. The readings are −3.6760 (S/S₀ 0.5605, miss 0.011)
and −3.8270 (S/S₀ 0.3444, miss 0.007). Pass. Nothing was refitted. Three powers give limit −4.3497, slope 0.8951, rms
0.0026 in √(S/S₀).

*What each ± is.* The error of a mean of l and n taken to S/S₀ = 0 is about 0.02. It is the size of the misses of the
forecasts above (0.004, 0.011, 0.007) and of the rms of the lines (0.0024, 0.0026), an estimator range over two
solutions and not a rigorous enclosure. `spread_ln` (0.12 to 0.60 at the stored J) is the distance between the two
readings, which are anticorrelated. It overstates the error of their mean by 1 to 20 times (J 290 at 16: spread 0.137,
miss 0.007). Each line here is closed-form least squares in `arms_apart.line`, not `la.lstsq`: the venv that runs the
tangent has no multidouble package.

*Why a square root* is open. At solution 8, 1/(S/S₀) is linear in J above 120 (slope 0.0261 per power, zero at J = 49.8,
rms 0.0033), so S/S₀ ~ 1/(J − 50), and the square root means a correction of order n^(−1/2). At solution 16 the slope is
0.01548 per power and the zero at J = 101.6 (rms 0.0205, three points). The derivation goes to another agent.

## The two methods, taken to S/S₀ = 0

The stored values of the section cited above are single tail solves at J 400 (J 480 at 28), read at S/S₀ = 0.16 to 0.69:

| solution | S/S₀ range of the solves |
|---|---|
| 8 | 0.163 to 0.296 |
| 12 | 0.228 to 0.437 |
| 16 | 0.293 to 0.522 |
| 20 | 0.303 to 0.654 |
| 28 | 0.423 to 0.691 |

The tangent readings at the stored J are at S/S₀ = 1.0 to 1.4. So the two were at different S/S₀. Taken to zero with
0.9055 √(S/S₀) (`arms_apart.py zero`, each of the solves at the middle of its own range):

| solution | S/S₀, apart | ln\|τ\|, apart | to S/S₀ = 0 | S/S₀, tangent | ln\|τ\|, tangent | to S/S₀ = 0 | tangent − apart | turns, apart | turns, tangent | tangent − apart |
|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 0.229 | −3.510 | −3.944 | 1.000 | −3.083 | −3.989 | −0.045 | 0.0211 | 0.0192 | −0.0019 |
| 12 | 0.324 | −3.714 | −4.230 | 1.220 | −3.244 | −4.245 | −0.015 | −0.0389 | −0.0327 | +0.0062 |
| 16 | 0.405 | −3.786 | −4.362 | 1.283 | −3.337 | −4.363 | −0.000 | −0.0845 | −0.0720 | +0.0125 |
| 20 | 0.465 | −3.763 | −4.380 | 1.335 | −3.368 | −4.414 | −0.034 | −0.1252 | −0.1073 | +0.0179 |
| 28 | 0.548 | −3.720 | −4.390 | 1.391 | −3.342 | −4.410 | −0.020 | −0.1872 | −0.1642 | +0.0230 |

(The x_apart column of `zero` is √(S/S₀) at the middle of the solves' range; the table shows its square. The two methods
differ by 0.000 to 0.020 in ln at 12, 16 and 28, and by 0.045 and 0.034 at 8 and 20.) The slope 0.9055 is the one fitted
at 8. It gives the tangent's value at 16 to 0.000 of the apart value, and that line has its own slope, 0.8951, in the
fit at 16.

*Open: the angle.* The shift of the angle, tangent minus apart, is −0.002, +0.006, +0.0125, +0.018 and +0.023 at 8, 12,
16, 20 and 28. It is flat in S/S₀ at solutions 8 and 16 (turns 0.0192 to 0.0239 over J 90 to 220 at 8, −0.0680 to
−0.0729 over J 153 to 290 at 16), so it is a property of the solution and not of the reading. The omitted slope of ln τ
in (l, n) is too small to explain it (d ell/d(l, n) is 0.02 to 0.04). `arms_apart.py shift` fits it to five variables;
five points with two parameters each do not tell them apart:

| variable | slope | intercept | rms |
|---|---|---|---|
| ell | +0.02813 | −0.14625 | 0.00050 |
| ln(k/k₈) | −0.05416 | −0.00261 | 0.00067 |
| ln ω | +0.05816 | −0.10396 | 0.00082 |
| k | −0.96652 | +0.06377 | 0.00122 |
| ω | +0.00787 | −0.04643 | 0.00138 |

Its slope in ln k is not +0.0155. Whether the apart angle carries the error (its straight line in α² is taken from two
points): the direct tail rows of `data/ladder_law_parts.csv` at 28 have turns −0.1847 and −0.1859 beside the apart
−0.1872, so the apart angle is not an extrapolation error there. The tangent gives −0.1642.

## The values taken to zero

From `arms_apart.py zero --write` (`data/ladder_arms_zero.csv`) with the 8 to 75 tangent readings at the stored J. ln|𝒦|
is ln|τ| less the size condition, ell = ln(2ω/artanh k).

| solution | ω | ell | S/S₀ read at | ln\|τ\| read | ln\|τ\| at S/S₀ = 0 | ln\|𝒦\| at S/S₀ = 0 | turns of τ | turns of 𝒦 | spread l, n |
|---|---|---|---|---|---|---|---|---|---|
| 8 | 5.8409 | 5.1264 | 1.0004 | −3.0832 | −3.989 | 3.041 | 0.0192 | −0.2336 | 0.291 |
| 12 | 6.6483 | 5.4368 | 1.2201 | −3.2444 | −4.245 | 3.448 | −0.0327 | −0.2351 | 0.220 |
| 16 | 7.3432 | 5.6471 | 1.2829 | −3.3370 | −4.363 | 3.742 | −0.0720 | −0.2319 | 0.116 |
| 20 | 7.9626 | 5.8045 | 1.3348 | −3.3679 | −4.414 | 3.967 | −0.1073 | −0.2301 | 0.465 |
| 28 | 9.0488 | 6.0331 | 1.3910 | −3.3422 | −4.410 | 4.296 | −0.1642 | −0.2248 | 0.161 |
| 36 | 9.9960 | 6.1974 | 1.1179 | −3.3232 | −4.281 | 4.576 | −0.2073 | −0.2175 | 0.441 |
| 50 | 11.4376 | 6.4047 | 1.1571 | −3.0309 | −4.005 | 4.896 | −0.2713 | −0.2133 | 0.601 |
| 75 | 13.5909 | 6.6501 | 1.0923 | −2.4211 | −3.367 | 5.278 | −0.3453 | −0.2097 | 0.149 |

Each reading is one J and one M (M 65 to 73 from 36 on). Solutions 12, 20, 28, 36, 50 and 75 were not read at a second
J or M, so no value there has passed the test of two readings that agree within 0.03 in ln and 0.01 turns (see "Not
done").

## Answers to the questions

- **Which part turns a_k back near 45?** The tail factor. Its size has a flat minimum at 20 to 28 (−4.41) and rises to
  −4.28 at 36, −4.00 at 50 and −3.37 at 75. The source's ln|𝒦| shows no bend: it keeps growing with ell up to 75.
- **Does the source's angle stay at −1/4?** No. Its angle is −0.234 at 8, −0.230 at 20, −0.225 at 28, −0.2175 at 36,
  −0.213 at 50 and −0.210 at 75: a slow drift toward less than a quarter turn, by 0.04 over the list. The quarter turn
  is the ideal value and is not reached (the apart solves give −0.232 at 8 and −0.241 at 12).
- **ln|𝒦| against ell, ln ω, ω** (`arms_apart.py kfit`): a line in ell over solutions 8 to 75 has slope 1.4774 and rms
  0.0279; in ln ω slope 2.6469 and rms 0.0420; in ω slope 0.2841 and rms 0.1291. Two-parameter forms in ω alone do
  better than any of these lines: ln|𝒦| = 1.5 ln ω + 2.1088 − 9.994/ω (rms 0.0080) and ln|𝒦| = 2 ln ω + 0.1913 −
  23.394/ω² (rms 0.0090). The eight points do not choose between the two powers. My readings have one shape per
  solution, so they cannot say whether 𝒦 depends on ell at fixed ω; the held rows of `data/ladder_law_parts.csv` (other
  shapes at one ω) are where that is tested.
- **Is the tail's factor a sum of slow-turning terms (one turn per 21.8 in ω)?** Over 8 to 75 the angle of τ makes one
  turn per 21.3 in ω, close to the first-order 21.8. But the local rate (`arms_apart.py rate`) is not constant: it goes
  from −0.064 per unit ω (8 to 12) to −0.057, −0.057, −0.052, −0.046, −0.044 and −0.034 (50 to 75). A single turning
  term at the first-order rate does not give that. A sum of terms with different rates could. *Conjecture.*

## Controls (each must fail)

| control | command | exit | the reading |
|---|---|---|---|
| none | `arms_apart.py check --state=n8.txt` | 0 | planted τ = e^(−3.5 + 2πi·0.13), backward 0.3 e^(0.4i) of the forward part, recovered to 0 |
| backward part left out | `check ... --mutate=backward` | 1 | error in ln\|τ\| 1.204 |
| growth of the wrong part taken out | `check ... --mutate=power` | 1 | error 6.099 |
| swing left in | `check ... --mutate=swing` | 1 | error 0.928 |
| M too small, solution 8 J 90 | `arms_apart.py agree 8 n8.txt n8_M13J90.txt` | 0 | M 13 differs from M 41 by 0.0074 in ln, 0.0009 in turns |
| | `arms_apart.py agree 8 n8.txt n8_M9J90.txt` | 1 | M 9 differs by 0.1361 in ln, 0.0069 in turns |

M 13 already agrees at J 90 and M 9 does not. The digits: at solution 20 a change of 10⁻²⁰ in every number of the state
moves ln|τ| by 2.5×10⁻⁹ and a change of 10⁻²⁵ by 2.7×10⁻¹⁴ (`arms_apart.py 20 STATE --digits=EPS`), a loss of 11.4
digits both times. The error of a reading is about 2.5×10¹¹ times the error of the state, so at 20 a state good to 10⁻²⁰
gives a reading good to 10⁻⁹. The states of the later solutions were not polished further.

## Not done

- Solution 100 was still running when this was written.
- Two J and two M at each of 36, 45, 50, 60, 75 and 100: only 8 (five J, three M) and 16 (three J) have more than one
  reading. 45 and 60 have states but were not read.
- The square root of S/S₀ is not derived here.
