# The growing modes of a solution without an echo come from the solutions below it (#1326)

Status words as in [AGENTS.md](../AGENTS.md). Everything is at D = ∞. A solution without an echo is given by its drift
rate r ([NO_ECHO_FORMULA.md](NO_ECHO_FORMULA.md)). Indexes run from 0 with r₀ = 1, as in `no_echo_modes.csv`;
`no_echo_phase.csv` counts the same solutions from 1. Code `solver/newmath/no_echo_lower.py`, tables
`no_echo_lower_modes.csv` (computed modes) and `no_echo_lower.csv` (against the formula).

**Verdict.**

1. *Numerical evidence* for indexes up to 20, suggested by the argument of section 1. Solution j has the growing
   spherical modes, to good approximation,

```math
\lambda_{j,m} = 2 + r_m\,(r_j - r_m), \qquad m = 1, \dots, j .
```

   The mode m = j is the solution's own field, with rate 2. Every other one belongs to one lower solution. Index 0 gives
   none. So solution j has j growing modes, besides the shifts of t and φ with the rates 1 and 0.
2. *Numerical evidence*. All 45 modes of indexes 2 to 10 other than the own fields are met to 0.036, with nothing fitted
   (real parts; 0.039 as a complex distance for the pair at index 10). That is at most 0.7 % of the range r²/4 of the
   rates. Indexes 9 and 10 were computed after the forecast.
3. *Numerical evidence*. The modes are not all real. Two lower solutions with r_m + r_m′ close to r_j give nearly equal
   rates, and there the two modes can form a complex pair: 5.456480 ± 0.007087i at index 7 and 6.611806 ± 0.033424i at
   index 10.
4. *Numerical evidence*. The formula is not exact, and it is not the leading order for large r: at a fixed place in the
   spectrum its miss grows with r, because the center leaves the straight line of section 1 where that argument uses it
   (section 6).

![Each lower solution draws one straight line](../solver/newmath/no_echo_lower.svg)

## 1. The argument that suggested it

It takes the center as a straight line everywhere. Section 6 shows that this fails past y = r²u = −1, so what follows is
no derivation of the leading order.

Write the growth rate as λ = 2 + ν. At D = ∞ the mode equation of [MODE_TONES.md](MODE_TONES.md) needs no average here,
since the background does not depend on time:

```math
4u^2\chi'' + \Bigl[2u(2\nu+3) - 2C - \frac{2u^2C'}{C}\Bigr]\chi' + \nu\Bigl(\nu+1-\frac{uC'}{C}\Bigr)\chi = 0, \qquad C = c^2 .
```

For large r the center is a straight line, C = 1 + r²u, up to 1/r² (section 3). With ν of the size r² and u of the size
1/r² the two exponents are P± = [C − 2νu ± √(C(C − 4νu))]/(4u²). They meet at C = 0 and at C = 4νu. The integral of
their difference between these points, over 2πi, is elementary in z = 1/u:

```math
N(\nu) = \frac14\Bigl[r^2 - 2\nu \pm r\sqrt{r^2-4\nu}\,\Bigr]
\quad\Longleftrightarrow\quad \nu = \sqrt{2N}\,\bigl(r - \sqrt{2N}\bigr).
```

The plus sign holds on the path that goes round u = 0. The two signs are one function, which N runs through from r²/2 at
ν = 0 to r²/8 at the largest value ν = r²/4 and on to 0.

*The levels.* A mode exists where the two contributions to the Stokes multiplier cancel. At leading order this fixes N
to a list of values that does not depend on r. The solution's own field is a mode with ν = 0. So the list is N = r_m²/2,
m = 1, 2, …, which is the phase rule r_m²/2 = m − ¼ + O(1/r_m) of [NO_ECHO_FORMULA.md](NO_ECHO_FORMULA.md) read as a
list of levels. Put into the inverse this is the formula, with √(2N) = r_m.

*The count.* N falls from r_j²/2 at the own field to 0 as ν goes out and back. On the way it passes each level of the
solutions below once.

## 2. Against the computed modes

`python3 solver/newmath/no_echo_lower.py check` exits 0; `--mutate=root` (the other sign) and `--mutate=shift` (the
neighboring lower solution) exit 1.

| index | modes besides the own field | largest miss | of r²/4 |
|---|---|---|---|
| 2, 3, 4, 5 | 1, 2, 3, 4 | 0.0011, 0.0027, 0.0060, 0.0096 | 0.10 to 0.38 % |
| 6, 7, 8 | 5, 6, 7 | 0.0138, 0.0187, 0.0236 | 0.46 to 0.59 % |
| 9, 10 (blind) | 8, 9 | 0.0292, 0.0351 | 0.65, 0.70 % |
| 15 (blind), rates up to 9 | 9 of 14 | 0.0736 | 0.99 % |

- *Which are blind.* The formula was found on indexes 2 to 5 and 8. The rates of 9, 10 and 15 were written down before
  their runs. The limit of 1.25 % in the program was set after the numbers had been seen.
- *The count* is confirmed by the winding number at indexes 1 to 8 and 10: two shifts and j modes.
- *The pairs.* A search for sign changes on the real axis sees 5 of 7 modes at index 7 and 8 of 10 at index 10. The
  formula puts the two missing ones at 5.4500 and 5.4601, and at 6.5913 and 6.6170. Newton's method finds complex pairs
  there (`no_echo_lower.py pair`). They move by less than 10⁻¹² when the series is cut at 40 more powers.
- *At index 15* the search stopped at rate 9. One mode forecast below that, at 8.914, was not seen on the real axis. It
  may form a pair with the one forecast at 9.075. That was not followed.

## 3. Why it is not exact

The center bends away from the line by C − 1 − y = g(y)/r², y = r²u, with g(y) = y² − 1.3y³ + … at indexes 5, 10 and 20.
That and the next order of the two exponents change N by a number of order one that depends on ν/r². It is zero at the
own field, since r_m is put in as solved. The largest miss still grows with the index in the table, so an error of order
one is not yet visible as a limit.

## 4. What it does and does not say about the solutions with an echo

- *The same count.* Solution k with an echo has its own field and k − 1 pairs. In the rule of the averaged equation the
  pairs sit on the levels of the solutions below as well: one pair for each lower solution.
- *Not the same formula.* With an echo the center is no straight line, and the closed form of N does not hold.
- *Finite D.* The same derivation with both singular points, center and light cone, was tried and misses the modes at D
  = 12 and 22 by 0.1 to 0.6. The metric's own response is left out there. Open.

## 5. Prior work

C. R. Clark and G. L. Pimentel (arXiv:2612.11914, 2612.11918, see [NEW_MATH.md](NEW_MATH.md)) select fluid solutions
and their growing modes at D = ∞ by a vanishing Stokes jump, and find one more growing mode for each further solution.
Their scalar-field case is our r = 0. Whether they have a formula like the one above for the fluid was not checked in
full: only parts of the two papers were read.

## 6. The next order

Code `solver/newmath/no_echo_lower_next.py`. Its header lists the commands, and each takes a `--mutate=` that must make
it exit 1. The tables are `no_echo_lower_next.csv`, `no_echo_lower_pairs.csv`, `no_echo_lower_top.csv` and
`no_echo_lower_straight.csv`.

The next order was asked to cut the largest miss at indexes 8, 9 and 10 by a factor of five or more, and to keep it
below 0.02 at 15 and 20. It does neither. No corrected formula is given here.

**What came out.**

- *The center* (checked against the center's own series, not derived): C = 1 + y + g(y)/r² with
  g(y) = 2 ln(1+y) − 2y/(1+y) = y² − (4/3)y³ + (3/2)y⁴ − …. The command `center` extrapolates the series
  at indexes 10, 20 and 39 and meets the coefficients up to y⁵.
- *The next order of the exponents* (checked symbolically): the difference of the two next-order exponents is
  (C − yC′)/(2yR), R = √(C(C − 4μy)), μ = ν/r². The turning-point integral of the g term is 2π|2x − 1|, with
  μ = x(1 − x) (`exponent`, to 10⁻¹⁰ at four x).
- *The control on a planted center fails* (numerical evidence). For C = 1 + y + y²/r² the zeros move in N with the sign
  of the predicted G, but not by G. At x = 0.95 the ratio is 1.4, 1.8 and 2.4 at r = 12, 24 and 48 (`planted`). So the
  next order above is not the whole correction, and it is not used.
- *The straight line steps another quantity* (numerical evidence). For C = 1 + r²u exactly, the zeros at fixed x are
  not one apart in N = r²x²/2. At r = 64 they are 0.79 to 0.95 apart. They are one apart, within 0.03, in
  r√(r² − 4ν)/2, the difference of the two values of N (`straight`).

**The formula is not the leading order away from the top** (numerical evidence). At x = 0.85 of the spectrum the miss
of section 2, read in N, grows with r. It is therefore not one function of r_m/r_j:

| index | r² | N at the computed mode minus r_m²/2 | over r² |
|---|---|---|---|
| 10 | 19.96 | −0.031 | −0.00155 |
| 15 | 29.88 | −0.056 | −0.00186 |
| 29 | 57.77 | −0.126 | −0.00218 |
| 43 | 85.72 | −0.200 | −0.00233 |

The derivation of section 1 therefore lacks a term of the size of r² in the bulk. The small misses of section 2 are
small because indexes 2 to 10 have small r, and because the top of each spectrum is met.

**Why the line does not carry over** (numerical evidence). Section 1 joins C = 0 to C = 4νu, which for the line lies at
y = −1/(1 − 4μ), beyond y = −1. The center is not 1 + y there. Continued past y = −1 it stays small and positive, the
same along the axis, above and below (`beyond`): at y = −1.5 it is 0.042, 0.014 and 0.0030 at indexes 10, 20 and 39,
where 1 + y = −0.5. So C = 4νu has no root on that part of the axis. Its nearest roots are a complex pair, y = −1.03 ±
0.68i for the mode of index 20 at j − m = 10. The integral between them was tried as the level function. It stays below
0.5 while the modes at index 20 need up to 1.6 at j − m = 10 (`turning`), so it is not the level function. Which further
roots enter was not worked out.

**Near the top.** The growth is close to 2 + ν with x² = 1 − 2(j − m)/r_j², which needs only the solution's own r_j.
It holds where j − m is small (E = r²(1 − x²)/2 − (j − m), x from the computed mode):

| index | k = j − m = 1 | k = 2 | k = 3 | k = 4 |
|---|---|---|---|---|
| 10 | −0.0062 | −0.0077 | −0.0107 | −0.0187 |
| 15 | −0.0009 | +0.0049 | +0.0130 | +0.0209 |
| 29 | +0.0019 | +0.0102 | +0.0224 | +0.0369 |
| 43 | +0.0021 | +0.0096 | +0.0207 | +0.0344 |
| 73 | +0.0018 | +0.0074 | +0.0160 | +0.0269 |

**It is not the leading order in the bulk either** (numerical evidence). At x = 0.9 the residual E over r² does not go
to 0 as r grows:

| index | r² | (1 − x²)/2 − (j − m)/r² at x = 0.9 |
|---|---|---|
| 29 | 57.77 | 0.00103 |
| 43 | 85.72 | 0.00119 |
| 73 | 145.66 | 0.00127 |

It is still rising at index 73. At indexes 29 and 43 the computed rates do not move with a series 1.25 times longer.
At index 73 the walk down from the top ends at j − m = 17, and its last step is irregular.

Over a whole spectrum it is much worse than the formula of verdict 1, with largest misses of 0.10, 0.24, 0.32, 0.32
and 0.66 at indexes 8, 9, 10, 15 and 20, against 0.024, 0.029, 0.039, 0.074 and 0.098 (`compare`).

## 7. All modes at indexes 11 to 20

*Numerical evidence.* The winding number on the box from growth 2.5 to r²/4 + 2.6, |Im λ| < 1, which leaves out the own
field and the two shifts, finds j − 1 modes at each index. All are listed in `no_echo_lower_pairs.csv`, and at 14, 17,
18 and 20 they do not move when the series is made 1.25 times longer. The largest miss of the formula of verdict 1 rises
unevenly from 0.048 at index 11 to 0.112 at 18, and is 0.098 at 20. The two forecast rates 8.914 and 9.075 of section 2,
index 15, are real modes at 8.981 and 9.031.

There are 13 complex pairs at indexes 11 to 20. Eleven were forecast before the runs from the rule "two formula values
closer than 0.05". Eight of those are pairs, three are not, and five pairs were not forecast. The pairs, with those at
7 and 10:

| index | lower solutions | growth | formula values apart |
|---|---|---|---|
| 7 | 1, 2 | 5.4565 ± 0.0071i | 0.010 |
| 10 | 4, 1 | 6.6118 ± 0.0334i | 0.026 |
| 12 | 4, 2 | 7.8392 ± 0.0182i | 0.061 |
| 13 | 6, 1 | 7.6296 ± 0.0460i | 0.020 |
| 14 | 5, 2 | 8.6860 ± 0.0274i | 0.011 |
| 14 | 4, 3 | 8.9421 ± 0.0082i | 0.034 |
| 16 | 5, 3 | 9.8550 ± 0.0223i | 0.035 |
| 17 | 9, 1 | 8.7718 ± 0.0700i | 0.119 |
| 17 | 7, 2 | 9.7980 ± 0.0503i | 0.059 |
| 18 | 6, 3 | 10.7296 ± 0.0108i | 0.002 |
| 18 | 5, 4 | 10.9366 ± 0.0108i | 0.021 |
| 19 | 7, 3 | 11.0808 ± 0.0274i | 0.135 |
| 20 | 1, 11 | 9.6380 ± 0.0459i | 0.012 |
| 20 | 9, 2 | 10.8293 ± 0.0638i | 0.078 |
| 20 | 6, 4 | 11.8642 ± 0.0171i | 0.021 |

Up to index 20, every two neighboring formula values closer than 0.027 form a pair. Between 0.027 and 0.135 they may or
may not. The splitting was not derived: that needs the level function of section 6.

## 8. Not done

- *The next order*: the bar is missed, the planted control fails, and the level function in the bulk is not known.
- *The splitting of the pairs* was not derived.
- *Finite D*: no formula. F1289 maps every mode to a test field, which gives the equation but not its levels. The
  simplest carry-over, λ = (1 − r²/n)(k + 1) with n = D − 2 and k = 1 to j, misses the stored modes at D = 12 and 22 by
  up to 0.11 (`finite`), against a bar of 0.05.
