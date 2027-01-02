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


**Correction, 2027-01-02.** Above solution 20 both the sizes and the angles of this table are off, by up to about 0.2 in
ln and 0.04 turns at 75 and 100. The late formula and A(S) were taken at one real S, while the jump carries S^(−iω). A
corrected reading is under way. The difference ln|𝒦| − ln|τ| at a solution, which places the solutions, does not move by
more than 0.01 at solutions 28, 50, 75 and 100, since the fault enters both parts alike. So the statements below on each
part by itself, 𝒦 as a function of ω among them, are not to be used above solution 20.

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

`python3 solver/inner_conv/arms_apart.py N STATE --log=LOG --wterms=ladder_arms_zero.csv --write` reads one solution
and writes its row of `data/ladder_arms_apart.csv`. The quoted ln|τ| is the mean of the l-only and the n-only readings.
`spread_ln` is their difference. ln|𝒦| is ln|τ| less the size condition.

**The terms in ω.** 𝒦 and τ are functions of ω, and ω moves with l and n along the solution's conditions. The slow
terms of the two readings are

```math
g_l=-\tau\Bigl(1+(\tfrac{d\ln\mathcal K}{d\omega}-\tfrac{d\ln\tau}{d\omega})\tfrac{d\omega}{dl}\Bigr),\qquad
g_n=-\tau\Bigl(2\pi i+(\tfrac{d\ln\mathcal K}{d\omega}-\tfrac{d\ln\tau}{d\omega})\tfrac{d\omega}{dn}\Bigr),
```

with dω/dl and dω/dn from the inverse of the conditions' Jacobian (at solution 8: −0.1015 and +0.2019). The slope of
ln|𝒦| in ω is that of the fit ln|𝒦|₀ = 2 ln ω + c − s/ω² over the rows of `data/ladder_arms_zero.csv`. The slope of ln τ
in ω (size and turns) is that of a parabola through the three rows nearest to ω. The pass is run twice over all eleven
solutions; the second moves ln|τ| at S/S₀ = 0 by at most 1×10⁻⁴ (at 8). The slopes are read from the table the readings
make, so the terms are one iteration of a self-consistency, not an independent input. `arms_apart.py wcompare` sets the
readings with these terms beside those with the slope of ln|𝒦| in ell in their place
(`data/ladder_arms_slope_terms.csv`).

## The mode factor A

A reading depends on the power J it was taken at, through S/S₀. It is taken to S/S₀ = 0 by subtracting the mode factor
A(S) of notes/SQRTLAW.md (`sqrtlaw.py mode`, branch `wip/i1326-sqrtlaw`): nothing in it is fitted to these readings.
`arms_apart.py amode` stores it for each reading in `data/ladder_arms_a.csv`. The alternative is the fitted
0.9055 √(S/S₀). It is tighter at S/S₀ ≥ 0.22, and A gives values 0.22 to 0.26 higher at S/S₀ = 0.

At solution 8 (M 25 except J 90 at M 41) five powers give, with the terms in ω on:

| J | S/S₀ | ln\|τ\| read | less A | less 0.9055 √(S/S₀) | turns of τ |
|---|---|---|---|---|---|
| 90 | 1.0004 | −3.022 | −3.6854 | −3.9272 | 0.0232 |
| 120 | 0.5459 | −3.249 | −3.6832 | −3.9177 | 0.0288 |
| 160 | 0.3472 | −3.390 | −3.6937 | −3.9234 | 0.0266 |
| 190 | 0.2727 | −3.443 | −3.6906 | −3.9154 | 0.0255 |
| 220 | 0.2251 | −3.485 | −3.6950 | −3.9145 | 0.0240 |

(`arms_apart.py again 8`, `law 8`.) Less A the five readings are flat to 0.0118 in ln. At solution 16 (J 153 at M 41,
J 215 and 290 at M 33) the three readings less A are −4.0814, −4.0871 and −4.0997, flat to 0.0183. A square root of S/S₀
fitted to the readings is the best single power (solution 8: limit −3.9061, slope 0.8851, rms 0.0030 in five points;
solution 16: −4.3209, 0.8972, 0.0038 in three). The l-only and the n-only readings alone are not lines (rms 0.03). They
move against each other, so the noise cancels in their mean.

*Tests written before the run* (forecast.md, in the raw folder). At J 190 of solution 8 the line through the other four
powers forecast −3.514 (mine) and −3.518 (another agent's fit) with a tolerance of 0.01, and the reading was −3.5183.
At solution 16 the slope 0.911 and the stored J 153 reading forecast −3.687 at J 215 and −3.834 at J 290, and the
readings were −3.6760 and −3.8270 (misses 0.011 and 0.007). These were made in the square-root form, before the terms in
ω; the terms shift the readings of one solution by almost the same amount at every J (+0.062 to +0.076 at 8), so the
tests stand.

*What each ± is.* The error of a mean of l and n taken to S/S₀ = 0 is about 0.02. It is the size of the misses of the
forecasts above and of the rms of the lines: an estimator range over two solutions, not a rigorous enclosure.
`spread_ln` (0.04 to 0.59 at the stored J) is the distance between the two readings, which are anticorrelated. It
overstates the error of their mean by 1 to 20 times. Each line is closed-form least squares in `arms_apart.line`, not
`la.lstsq`: the venv that runs the tangent has no multidouble package.

*Why a square root* is open. At solution 8, 1/(S/S₀) is linear in J above 120 (slope 0.0261 per power, zero at
J = 49.8, rms 0.0033), so S/S₀ ~ 1/(J − 50), and the square root means a correction of order n^(−1/2). At solution 16
the slope is 0.01548 per power and the zero at J = 101.6 (rms 0.0205, three points). The derivation goes to another
agent.

## The two methods, taken to S/S₀ = 0

The stored values of the section cited above are single tail solves at J 400 (J 480 at 28), read at S/S₀ = 0.16 to
0.69. Their line in α² is taken to the solution's α² from two rows (four at 20). The tangent readings at the stored J
are at S/S₀ = 1.0 to 1.4. Both are taken to zero with A (`arms_apart.py zero --law=A --write`; the solves at the middle
of their own S/S₀ range):

| solution | ln\|τ\|, stored solves | ln\|τ\|, tangent | tangent − stored | turns, stored | turns, tangent | tangent − stored | spread l, n |
|---|---|---|---|---|---|---|---|
| 8 | −3.724 | −3.685 | +0.038 | 0.0211 | 0.0232 | +0.0021 | 0.122 |
| 12 | −4.001 | −3.947 | +0.055 | −0.0389 | −0.0288 | +0.0101 | 0.329 |
| 16 | −4.130 | −4.081 | +0.049 | −0.0845 | −0.0711 | +0.0134 | 0.037 |
| 20 | −4.146 | −4.145 | +0.001 | −0.1252 | −0.1060 | +0.0192 | 0.405 |
| 28 | −4.154 | −4.142 | +0.011 | −0.1872 | −0.1625 | +0.0247 | 0.123 |

`arms_apart.py flat` fails at 8, 12 and 16 (limit 0.03 on the ln difference, found +0.0383, +0.0547 and +0.0487; exit
1). The threshold is not loosened. With the slope of ln|𝒦| in ell in place of the terms in ω the differences are −0.023,
+0.005, +0.018, −0.014 and +0.002, and it passes.

*Score of the terms in ω.* For: the l and n readings of one solution come closer at 7 of the 9 solutions that the
slope-term table has (spread 0.291 to 0.122 at 8, 0.116 to 0.037 at 16, 0.161 to 0.123 at 28; they part at 12, 0.220 to
0.329, and at 100 they stay at 0.24); and the fit of ln|𝒦| over 8 to 75 forecasts 100 with a miss of +0.0004 (form 1.5
ln ω) and −0.0043 (form 2 ln ω), against −0.0154 and −0.0142 without them, with nothing fitted to 100. Against: the
tangent less the stored solves at 8, 12 and 16 is now +0.04 to +0.055, and the flat check fails. Both are in
`arms_apart.py wcompare`. The terms change ln|τ| at S/S₀ = 0 by

| solution | 8 | 12 | 16 | 20 | 28 | 36 | 50 | 75 | 100 |
|---|---|---|---|---|---|---|---|---|---|
| change | +0.062 | +0.050 | +0.031 | +0.016 | +0.010 | +0.006 | +0.002 | −0.000 | +0.001 |

*Can the stored solves' line miss 0.04 to 0.05?* Yes. The stored value at a solution is a line in α² through points
below it, at one ω (two rows at 8, 12, 16 and 28), taken to the solution, with a correction for the source in each row
(`parts()` in `ladder_law_tail.py`). `arms_apart.py plainline` sets it beside the plain line through the nearest two
tail rows, taken to the solution's α², and gives the error that the rows' `spread_ln` propagates to it (an upper
estimate, since the spread overstates the error of a mean):

| solution | rows | stored | plain line, two rows | stored − plain | error of the plain line |
|---|---|---|---|---|---|
| 8 | 2 | −3.5103 | −3.4008 | −0.1095 | 0.051 |
| 12 | 2 | −3.7142 | −3.9057 | +0.1915 | 0.047 |
| 16 | 2 | −3.7859 | −3.7783 | −0.0076 | 0.065 |
| 20 | 4 | −3.7625 | −3.7598 | −0.0027 | 0.086 |
| 28 | 2 | −3.7198 | −3.7277 | +0.0079 | 0.122 |

At 20, the only solution with more than two rows, the three-point and four-point lines are −3.7478 and −3.7289, which
miss the two-point line by 0.012 and 0.031 (curvature). So +0.038, +0.055 and +0.049 are of the size that a line through
two rows can miss. The two methods cannot be told apart by this, and which is right is undecided.

*Open: the angle.* The shift of the angle, tangent minus stored, is +0.002, +0.010, +0.013, +0.019 and +0.025 at 8, 12,
16, 20 and 28, still growing with the solution. It is flat in S/S₀ at solutions 8 and 16 (turns 0.0232 to 0.0288 over
J 90 to 220 at 8, −0.0666 to −0.0712 over J 153 to 290 at 16), so it is a property of the solution and not of the
reading. `arms_apart.py shift` fits it against five variables; five points and two parameters each do not tell them
apart (rms 0.0007 to 0.0015 for ln ω, ell, ln k, ω and k).

*Open: the angle of 𝒦.* The tangent gives −0.229 to −0.209 turns at 8 to 100. Direct source rows away from the
solutions give −0.251 to −0.258. In my table the angle of 𝒦 is the angle of τ plus 0.5 less n, exactly, and the
offsets of 𝒦 from τ are the same in the tangent and in the stored solves (−0.2528, −0.2024, −0.1599, −0.1228 and
−0.0607 at 8 to 28), so the angle of 𝒦 inherits the shift of τ. The direct source rows lie 0.1 to 0.2 above the
solution's l, and the angle of 𝒦 varies with l there (solution 8: −0.2201 at l 5.226 and −0.2493 at l 5.326, against
l 5.1264 at the solution). So −0.251 to −0.258 is not a value at a solution. Which is right waits for a wide range of l.

## The values taken to zero

From `arms_apart.py zero --law=A --write` (`data/ladder_arms_zero.csv`), the terms in ω on. ln|𝒦| is ln|τ| less the
size condition, ell = ln(2ω/artanh k).

| solution | ω | ell | J | S/S₀ read at | ln\|τ\| read | ln\|τ\| at S/S₀ = 0 | ln\|𝒦\| at S/S₀ = 0 | turns of τ | turns of 𝒦 | spread l, n |
|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 5.8409 | 5.1264 | 90 | 1.0004 | −3.0215 | −3.685 | 3.345 | 0.0232 | −0.2295 | 0.122 |
| 12 | 6.6483 | 5.4368 | 120 | 1.2201 | −3.1943 | −3.947 | 3.746 | −0.0288 | −0.2312 | 0.329 |
| 16 | 7.3432 | 5.6471 | 153 | 1.2829 | −3.3062 | −4.081 | 4.023 | −0.0711 | −0.2310 | 0.037 |
| 20 | 7.9626 | 5.8045 | 185 | 1.3348 | −3.3522 | −4.145 | 4.236 | −0.1060 | −0.2288 | 0.405 |
| 28 | 9.0488 | 6.0331 | 249 | 1.3910 | −3.3327 | −4.142 | 4.564 | −0.1625 | −0.2231 | 0.123 |
| 36 | 9.9960 | 6.1974 | 332 | 1.1179 | −3.3167 | −4.024 | 4.833 | −0.2072 | −0.2173 | 0.414 |
| 45 | 10.9481 | 6.3391 | 402 | 1.1750 | −3.1281 | −3.855 | 5.053 | −0.2504 | −0.2143 | 0.354 |
| 50 | 11.4376 | 6.4047 | 445 | 1.1571 | −3.0291 | −3.748 | 5.153 | −0.2711 | −0.2131 | 0.585 |
| 60 | 12.3503 | 6.5163 | 532 | 1.1220 | −2.8050 | −3.507 | 5.327 | −0.3058 | −0.2111 | 0.126 |
| 75 | 13.5909 | 6.6501 | 661 | 1.0923 | −2.4215 | −3.108 | 5.537 | −0.3452 | −0.2095 | 0.143 |
| 100 | 15.4153 | 6.8182 | 874 | 1.0593 | −1.7240 | −2.392 | 5.809 | −0.3821 | −0.2091 | 0.242 |

*Two readings that agree.* A value counts when two readings (two J, or two M) agree within 0.03 in ln and 0.01 in turns
(`arms_apart.py again N`, exit 1 when not):

| solution | readings (M, J) | ln\|τ\| less A | turns of τ | range in ln | range in turns | result |
|---|---|---|---|---|---|---|
| 8 | five, see above | −3.6832 to −3.6950 | 0.0232 to 0.0288 | 0.0118 | 0.0056 | agree |
| 16 | (41, 153) (33, 215) (33, 290) | −4.0814 to −4.0997 | −0.0712 to −0.0666 | 0.0183 | 0.0046 | agree |
| 12 | (57, 120) (41, 140) | −3.9466, −3.9448 | −0.0288, −0.0221 | 0.0018 | 0.0067 | agree |
| 20 | (57, 185) (41, 205) | −4.1449, −4.1293 | −0.1060, −0.1008 | 0.0156 | 0.0052 | agree |
| 28 | (65, 249) (49, 269) | −4.1424, −4.1242 | −0.1625, −0.1596 | 0.0182 | 0.0029 | agree |
| 36 | (65, 332) (49, 352) | −4.0243, −4.0291 | −0.2072, −0.2074 | 0.0048 | 0.0003 | agree |
| 45 | (65, 402) (49, 422) | −3.8550, −3.8620 | −0.2504, −0.2510 | 0.0070 | 0.0005 | agree |
| 50 | (73, 445) (49, 465) | −3.7478, −3.7505 | −0.2711, −0.2721 | 0.0027 | 0.0010 | agree |
| 60 | (65, 532) (57, 552) | −3.5073, −3.5077 | −0.3058, −0.3080 | 0.0004 | 0.0023 | agree |
| 75 | (65, 661) (57, 681) | −3.1085, −3.1093 | −0.3452, −0.3473 | 0.0009 | 0.0022 | agree |
| 100 | (89, 874) (73, 894) | −2.3923, −2.3999 | −0.3821, −0.3844 | 0.0075 | 0.0023 | agree |

All eleven solutions agree. The value in the table above is the first reading (the lower J); the second is 20 powers
higher at a smaller M from 12 to 100, so the two differ in J and in M together. The ranges are 0.0004 to 0.018 in ln.
They are ranges of two or three readings, not error bars.

`arms_apart.py again 36 --mutate=noA` (A left out) gives a range of 0.0805 in ln and exits 1.

## Forecasts, written before each reading

| solution | forecast | read | miss |
|---|---|---|---|
| 75 | ln\|τ\| −3.7 ± 0.5 (mine, square-root form) | −3.367 (square-root form) | 0.33, inside the ±0.5 |
| 75 | −3.3 ± 0.3 blind (another agent); later, before the read, −3.36 to −3.37 | −3.367 | 0.07 blind; 0.003 or less later |
| 100 | −3.3 ± 0.5 (mine, square-root form) | −2.657 (square-root form) | 0.64, outside the ±0.5 |
| 100 | −2.4 ± 0.5 blind (another agent); then −2.376 in the form with A | −2.393 (form with A) | 0.017 |
| 45 | ln\|τ\| −3.868 (form 2 ln ω) and −3.863 (form 1.5 ln ω), turns −0.250 (mine) | −3.8620 at J 422, turns −0.2510; −3.8550 at J 402 | 0.006 and 0.001; 0.001 |
| 60 | ln\|τ\| −3.515 and −3.510, turns −0.305 (mine) | −3.5073 at J 532, turns −0.3058 | 0.008 and 0.003; 0.001 |

The ± of a forecast is the forecaster's stated tolerance, not an error bar. The forecasts at 45 and 60 are between
solutions, from the forms of ln|𝒦| fitted to the nine solutions of 8 to 100 that were read then and from the turns of τ,
so they are interpolations, and their tolerance was 0.03 in ln and 0.02 in turns. A relation with the center's singular
point 5.924 and a count of powers, 5.86 ± 0.05, each forecast ln|τ| at 100 and missed it by 0.116 and 0.052. With A, the
forecast values at 75 and 100 were −3.108 (read −3.108) and −2.393 (read −2.392).

## Answers to the questions

- **Which part turns a_k back near 45?** The tail factor. Its size has a flat minimum at 20 to 28 (−4.14) and rises to
  −4.02 at 36, −3.86 at 45, −3.75 at 50, −3.51 at 60, −3.11 at 75 and −2.39 at 100. The source's ln|𝒦| shows no bend: it
  keeps growing with ell up to 100.
- **Does the source's angle stay at −1/4?** No. It is −0.2295 at 8, −0.2288 at 20, −0.2231 at 28, −0.2173 at 36, −0.2143
  at 45, −0.2131 at 50, −0.2111 at 60, and −0.2095 and −0.2091 at 75 and 100: a drift to less than a quarter turn by
  0.02, flattening at 75 to
  100. The quarter turn is the ideal value and is not reached. (See the open question on the angle of 𝒦.)
- **ln|𝒦| against ell, ln ω, ω** (`arms_apart.py kfit --law=A`, 8 to 100): a line in ell has slope 1.4666 and rms
  0.0323; in ln ω slope 2.5315 and rms 0.0414; in ω slope 0.2538 and rms 0.1430. At the solutions read here 𝒦 is a
  function of ω alone (at lower ω and other shapes it is not, [LOW_K.md](LOW_K.md)): S₀ drops out (found by another
  agent from the held rows). Two-parameter forms do better than any line: ln|𝒦| = 1.5 ln ω + 2.3229 − 9.485/ω (rms
  0.0064) and ln|𝒦| = 2 ln ω + 0.4342 − 21.279/ω² (rms 0.0081). The eleven points do not choose between the two powers.
  The derivation of the power is not mine. My readings have one shape per solution, so they cannot say whether 𝒦 depends
  on ell at fixed ω.
- **Is the tail's factor a sum of slow-turning terms (one turn per 21.8 in ω)?** Over 8 to 100 the angle of τ makes one
  turn per 23.6 in ω. The local rate (`arms_apart.py rate`) is not constant: it falls from −0.0645 per unit ω (8 to 12)
  to −0.0609, −0.0563, −0.0520, −0.0471, −0.0455, −0.0422, −0.0380, −0.0317 and −0.0202 (75 to 100). A single turning
  term at the first-order rate −0.0459 does not give that. A sum of terms with different rates could. *Conjecture.*

## Controls (each must fail)

| control | command | exit | the reading |
|---|---|---|---|
| none | `arms_apart.py check --state=n8.txt` | 0 | planted τ = e^(−3.5 + 2πi·0.13), backward 0.3 e^(0.4i) of the forward part, planted terms in ω, recovered to 0 |
| backward part left out | `check ... --mutate=backward` | 1 | error in ln\|τ\| 1.204 |
| growth of the wrong part taken out | `check ... --mutate=power` | 1 | error 6.099 |
| swing left in | `check ... --mutate=swing` | 1 | error 0.928 |
| sign of the terms in ω flipped | `check ... --mutate=wsign` | 1 | error 0.071 |
| readings of one solution agree | `arms_apart.py again N` for N = 8, 12, 16, 20, 28, 36, 45, 50, 60, 75, 100 | 0 | ranges 0.0118, 0.0018, 0.0183, 0.0156, 0.0182, 0.0048, 0.0070, 0.0027, 0.0004, 0.0009 and 0.0075 in ln |
| A left out | `arms_apart.py again 36 --mutate=noA` | 1 | range 0.0805 |
| reading less A flat over J | `arms_apart.py flat --mutate=noA` | 1 | part 1 fails |
| half of A | `arms_apart.py flat --mutate=halfA` | 1 | part 1 fails |
| tangent against stored solves | `arms_apart.py flat` | 1 | fails at 8, 12 and 16 (above) |
| last solution left out of the picture | `plot_arms_apart.py --mutate=drop` | 1 | the stored picture differs |
| stored picture | `plot_arms_apart.py --check` | 0 | 11 solutions, the same |
| M too small, solution 8 J 90 | `arms_apart.py agree 8 n8.txt n8_M13J90.txt` | 0 | M 13 differs from M 41 by 0.0074 in ln, 0.0009 in turns |
| | `arms_apart.py agree 8 n8.txt n8_M9J90.txt` | 1 | M 9 differs by 0.1361 in ln, 0.0069 in turns |

M 13 already agrees at J 90 and M 9 does not. The digits: at solution 20 a change of 10⁻²⁰ in every number of the state
moves ln|τ| by 2.5×10⁻⁹ and a change of 10⁻²⁵ by 2.7×10⁻¹⁴ (`arms_apart.py 20 STATE --digits=EPS`), a loss of 11.4
digits both times. The error of a reading is about 2.5×10¹¹ times the error of the state, so at 20 a state good to
10⁻²⁰ gives a reading good to 10⁻⁹. The states of the later solutions were not polished further.

## Not done

- Solutions above 100 are not read here. Solution 150 is not solved: from the solves of 75, 100, 110 and 125 it needs
  about 18 to 21 h and 10 to 12 GB, more than the limits of this run.
- The square root of S/S₀, the power of ω in 𝒦 and the angle of 𝒦 are not derived here.
- The tangent less the stored solves fails at 8, 12 and 16, and the shift of the angle grows to 0.025 at 28. Neither
  method is known to be wrong.
