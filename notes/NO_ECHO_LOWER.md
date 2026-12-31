# The growing modes of a solution without an echo come from the solutions below it (#1326)

Status words as in [AGENTS.md](../AGENTS.md). Everything is at D = ∞. A solution without an echo is given by its drift
rate r ([NO_ECHO_FORMULA.md](NO_ECHO_FORMULA.md)). Indexes run from 0 with r₀ = 1, as in `no_echo_modes.csv`;
`no_echo_phase.csv` counts the same solutions from 1. Code `solver/newmath/no_echo_lower.py`, tables
`no_echo_lower_modes.csv` (computed modes) and `no_echo_lower.csv` (against the formula).

**Verdict.**

1. *Formal*, leading order for large r. Solution j has the growing spherical modes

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

![Each lower solution draws one straight line](../solver/newmath/no_echo_lower.svg)

## 1. Derivation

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
