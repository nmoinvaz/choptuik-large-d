# A counting rule for the pairs of growing modes at D = ∞ (#1326)

Status words as in [AGENTS.md](../AGENTS.md). k is the number of the echoing solution, ω its frequency, L a growth rate
at D = ∞, lam' = L − 2 + iω the same rate in the frame of [MODE_TONES.md](MODE_TONES.md), whose tones are the pairs.
The code is `solver/newmath/mode_rule.py` (python-flint, numpy, mpmath; each command and control is in its docstring),
the tables are `solver/newmath/mode_rule_*.csv` and the pictures come from `solver/newmath/plot_mode_rule.py`.

**Verdict.**

1. *Numerical evidence.* **The test of the route fails as stated, and holds for the pairs.** The oscillation of c was
   put back slowly, c0 + s (c − c0), for solutions 2 to 6. The test was that no rate crosses growth 0. One complex pair
   that is not in the chain does, between s = 0.75 and 0.95, and one rate on Im L = ω falls to exactly 0. So the number
   of all rates with growth above 0 drops by 3 on the way. The k − 1 pairs of the chain are followed from s = 0 to 1,
   stay above growth 2.1 and move by at most 0.14. This note takes the averaged equation as the reason for the pairs,
   not for the total.

2. *Formal*, with *numerical evidence*. The averaged equation's modes are the zeros of one function S(lam'), the Stokes
   multiplier of its divergent series at u = 0. With c0 constant S has only real zeros. With the closed-form c0 it has a
   chain of complex zeros.
3. *Formal*. The chain has a rule that can be solved by hand: nu(lam') = −(m + 1/2), m = 0, 1, 2, …, where nu is one
   integral of c0 between two turning points. From omega and the shape number alone it predicts the averaged equation's
   tones for solutions 6, 10, 20 and 50 to 1.4% in position and 1.7% in spacing. The solved pairs are 0.83 (solution 2)
   to 0.61 (solution 15) away in lam'. Most of that is the closed form of c0, not the averaged equation (section 3).
4. *Formal*, with *numerical evidence*. Exactly k − 1 tones lie above Im lam' = ω for k from 2 to 20, and −Re nu(iω) is
   between k − 1.27 and k − 1.04 up to k = 125. −nu(iω) has a closed form up to one term, the O(1) remainder of the
   period condition of LADDER_LAW.md. That term is known only from solves. **So the count is conditional on it**
   (section 5).
5. *Formal*. |lam'| u_s of the top mode is not a constant. It is set by a double turning point and falls slowly, from
   0.187 at k = 2 to 0.1695 at k = 100.
6. *Numerical evidence.* **The next order of the closed form does not remove the miss.** Its 1/ω² term is read exactly
   and agrees with the stored center at low order, and it leaves the count where it was. On the stored center about half
   of the shift that is missing comes from the turning point beside the branch point, where an expansion in 1/ω² does
   not hold (section 6).

## 1. The averaged equation and its Stokes multiplier

With C = c0² and θ = u d/du the averaged equation of MODE_TONES.md is

```math
(\lambda' + 2\theta)\chi = c_0 Q, \qquad (\lambda' + 1 + 2\theta)Q = 2 c_0 \chi_u,
```

```math
4u^2\chi'' + \bigl[2u(2\lambda'+3) - 2C - 2u^2 C'/C\bigr]\chi' + \lambda'(\lambda'+1 - uC'/C)\,\chi = 0 .
```

c0 is taken in closed form, C = G(θ0 + βu)/G(θ0), with G(θ) = (4/π²)(1 − e^(−2θ)) K(e^(−2θ))², K the elliptic integral
of parameter m, θ0 = atanh(shape number), β = ω² G(θ0)/2 and u_s = θ0/β. ω and the shape number are read from
`solver/inner_conv/data/ladder_law_states.csv`; nothing else enters.

C has logarithmic branch points at u = −u_s + iπj/β for every whole j, since G has period iπ. The one at j = 0 is the
nearest. The others are at least 19 u_s away, and nothing below uses them.

u = 0 is an irregular singular point. The series χ = Σ a_n uⁿ exists for every lam' and diverges. A mode is a lam' at
which the divergence cancels:

```math
S(\lambda') = \lim_{n\to\infty} \frac{a_n}{2^n\,\Gamma(n + \lambda' - \tfrac12 - c_1)} = 0, \qquad c_1 = \tfrac12 C'(0).
```

`stokes()` computes S from a few hundred a_n, matched to the series of the second solution,
e^(−1/(2u)) u^(1/2 + c1 − lam') Σ d_m u^m. 

**The case C = 1, by hand.** With t = 1/(2u) and χ = t^(lam'/2) w the equation is Kummer's. The series is

```math
\chi = \sum_{m\ge0} \frac{(\lambda'/2)_m\,((\lambda'+1)/2)_m}{m!}\,(2u)^m ,
```

whose late terms give S = 1/(Γ(lam'/2) Γ((lam' + 1)/2)) = 2^(lam' − 1)/(√π Γ(lam')). Its zeros are lam' = 0, −1, −2, …:
all real. So the complex pairs come from the variation of c0. `mode_rule.py check` compares the computed S with this to
4×10⁻⁷¹.

## 2. The rule

For large lam' the two exponents of χ are P± = [C − 2lam'u ± c0 √(C − 4lam'u)]/(4u²). They differ by
D = c0 √(C − 4lam'u)/(2u²) and coincide at the turning points C(u) = 4lam'u. Two turning points matter: t1, far out,
near 1/(4lam' G(θ0)) for small lam' u_s, and t2, next to the branch point −u_s, on the principal sheet of the
logarithm. Put

```math
\nu(\lambda') = \frac{1}{2\pi i}\int_{t_1}^{t_2} \frac{c_0\sqrt{c_0^2 - 4\lambda' u}}{2u^2}\,du .
```

The root is continued from 1 at u = 0, and ν is negative on the chain. S then has two parts,

```math
S(\lambda') \simeq S_1(\lambda')\,
\frac{\sqrt{2\pi}\;e^{\nu(\ln(-\nu) - i\pi - 1)}}{\Gamma(\tfrac12 + \nu)} .
```

* S1 is the part of the irregular point alone, as for constant c0: an integral of P from 0 to t1 (`ln_s1()`).
* The second factor is the standard form for two turning points that may come together (Weber's equation). Away from
  ν = 0 it is 1 + e^(−2πiν): the 1 from the irregular point and the exponential from the far side of t2.
* The two cancel at ν = −(m + 1/2). The factor 1/Γ(1/2 + ν) has no other zeros, so the chain **ends at m = 0**.

The second factor is used here, not derived with an error bound. It is tested against S itself
(`mode_rule_two.csv`): between the tones of solutions 3, 10 and 20, S/S1 matches it with an error in ν of at most 0.053,
0.082 and 0.098. S is computed from the late terms and the factor from contour integrals, so this is also what decides
the sheet: with t2 on the sheet reached by going once round the branch point the check fails (`two --mutate=sheet`).

The first limit set for this check, 0.2 on |S/S1 − factor|/(1 + |factor|), fails at one of its 30 points (0.204, at the
bottom of solution 20's chain). There the factor is about 7, which turns an error of 0.04 in ν into that difference.
The limit in the code is now 0.2 on the error in ν; the largest found is 0.098.

The first-order correction N/D of the two WKB exponents, integrated between t1 and t2, vanishes numerically, so ν needs
no added term.

## 3. Predictions

`mode_rule.py predict` solved ν(lam') = −(m + 1/2) for solutions 6, 10, 20 and 50 from ω and the shape number only.
`mode_rule_predict.csv` was committed (c0be7bf1d) before the lists of `mode_tones.py` for those solutions were opened.
The matching of the two lists in `score` was changed after the first try, the predictions were not.

The miss is |predicted − listed|/|listed lam'|, the spacing miss the same for the difference of two neighbours.

| solution | tones predicted above Im lam' = ω | averaged: position | spacing | solved: position | spacing |
|---|---|---|---|---|---|
| 6 | 5 | 1.35% | 1.75% | 10.48% | 6.97% |
| 10 | 9 | 1.11% | 1.37% | 8.81% | 5.67% |
| 20 | 19 | 0.83% | 0.96% | 3.14% | 2.19% (nine tones) |
| 50 | 49 | 0.25% | 0.36% | none stored | |

The bar, 5% in position and 3% in spacing at solution 20, is met against both. Against the solved tones it is not met in
position at solutions 6 and 10.

**Where the miss comes from.** The k − 1 solved pairs, paired in order, sit mostly above the predictions in Im L, where
the step is about 1.1. So the 3.14% at solution 20 is small because |lam'| is large, and it does not by itself say which
prediction belongs to which solved tone: the pairing rests on the count. The mean distance in lam' splits as follows
(`mode_rule_split.csv`; the three are distances, so they need not add):

| solution | rule to solved | rule to the averaged equation on the stored center | that equation to solved |
|---|---|---|---|
| 2 | 0.83 | 0.91 | 0.12 |
| 3 | 0.76 | 0.84 | 0.11 |
| 6 | 0.68 | 0.76 | 0.11 |
| 10 | 0.64 | 0.72 | 0.10 |
| 15 | 0.61 | 0.70 | 0.10 |

The averaged equation with c0 taken as the echo mean of the solved state misses by 0.10 to 0.12. The closed form of c0
accounts for the rest. `split --mutate=match`, which pairs each solved tone with the next tone down, exits 1.

The list of 50 holds 45 tones; the rule gives five more, between Im lam' = ω and the list's lowest.

Negative controls: with the branch point moved by 10% the positions miss by 7.1% at solution 20 (`--mutate=branch`,
exit 1); on the wrong sheet of the logarithm there is no root at m = 5 (`--mutate=sheet`, exit 1).

Against the zeros of S themselves (`mode_rule_exact.csv`) the largest miss in lam' is 0.067, 0.066 and 0.064 at
solutions 6, 10 and 20, always at the bottom of the chain. At a fixed m it falls with k (at m = 0: 0.018, 0.0056 at
solutions 6, 20).

## 4. The count

The tones climb as m falls. So the number above Im lam' = ω is set by ν at lam' = iω, which is L = 2:

| k | 2 | 3 | 5 | 8 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|---|
| Re ν(iω) | −0.735 | −1.739 | −3.747 | −6.759 | −10.773 | −14.785 | −18.796 |
| Im ν(iω) | −0.143 | −0.250 | −0.369 | −0.466 | −0.542 | −0.592 | −0.629 |

−Re ν(iω) = k − 1.26 at k = 2 and k − 1.20 at k = 20. So m + 1/2 < −Re ν(iω) holds for m = 0, …, k − 2: **k − 1 tones**.
The margin is at least 0.23, against errors in ν of at most 0.10. The level m = k − 1 lies just below the line: it is
the front pair. Why the number sits there is section 5.

`mode_rule_count.csv` checks this without the rule: for every k from 2 to 20 the zero of S at m = k − 2 is above
Im lam' = ω and the one at m = k − 1 below it, and for k up to 10 the winding of S around the region above the line
(growth above 0) counts exactly k − 1 zeros. `count --mutate=branch` and `--mutate=sheet` fail.

## 5. −nu(iω) by hand

*Formal.* Put y = βu, so θ = θ0 + y and, at lam' = iω,

```math
-\nu(i\omega) = \frac1{2\pi i}\int_{y_2}^{y_1} \frac{\omega^2}{4y^2}\sqrt{G\,(G - 8iy/\omega)}\;dy ,\qquad G = G(\theta_0 + y),
```

with y2 next to −θ0 and y1 near −iω/8. The path splits in three.

* In the middle G is 1 up to terms that decay like e^(−2y). The integral with G = 1 is elementary. The term G − 1 on the
  real axis gives a real number and, from the half turn round y = 0, L2 = ω² G′(θ0)/4, which is half the mean of F² of
  the solution.
* Near y2, G is small. This adds N_near, whose leading term is π²/(4 ln²(8/θ)) at (2θ/π²) ln²(8/θ) = 8θ0/ω.
* Near y1, G is not 1. This adds N_far.

Together

```math
-\mathrm{Re}\,\nu(i\omega) = \frac{L_2}2 - \frac{\omega}{2\pi}\Bigl[1 + \ln\frac{\omega}{2\theta_0}\Bigr] + N_{\rm near} + N_{\rm far} .
```

By Stirling's formula the first two terms are Φ/2π − 1/8 + 1/(24πω), with Φ = π L2 + ω ln(2θ0/ω²) + arg Γ(1 + iω) the
left side of the phase condition of LADDER_LAW.md step 5. `constant` computes both sides. They agree to 0.006 at k = 2
and to 0.001 from k = 8 on, the remainder of the small-y expansions, and `--mutate=near` (the leading term in place of
the integral N_near) exits 1.

| k | 2 | 8 | 20 | 50 | 100 | 125 |
|---|---|---|---|---|---|---|
| k + Re ν(iω) | 1.265 | 1.241 | 1.204 | 1.141 | 1.068 | 1.038 |
| r = k − Φ/2π | 0.888 | 0.997 | 1.127 | 1.308 | 1.423 | 1.431 |
| N_near | 0.131 | 0.086 | 0.071 | 0.058 | 0.049 | 0.047 |
| N_far | −0.380 | −0.207 | −0.025 | 0.233 | 0.430 | 0.471 |

So k + Re ν(iω) is not a constant: it falls, to 1.04 at k = 125. r rises and N_far rises faster. No limit was found.

**The condition the count rests on.** There are k − 1 tones when 1/2 < k + Re ν(iω) < 3/2, that is, when

```math
B_k + \tfrac12 < r_k < B_k + \tfrac32, \qquad B_k = N_{\rm near} + N_{\rm far} + \frac1{24\pi\omega} - \frac18 .
```

B_k is closed. r_k is not. LADDER_LAW's phase condition holds up to O(ln^p ω) with no formula for that remainder: near
the solutions it is the angle of the tail's own factor, which is measured from solves, and at first order in the size of
the center its logarithm grows like √ω ("The tail's own factor, worked out"). So the count k − 1 is **conditional** on
the period condition's remainder r_k staying in that window. Up to k = 125 it does, with at least 0.23 to the nearer
edge. For larger k nothing here shows it.

## 6. The next order of the closed form

The closed form is the leading term in 1/ω of the echo mean of c. Its next term is of order 1/ω², and ω² stands in front
of the integral, so it could move nu by a number of order 1. The test was a mean miss against the averaged equation on
the stored center below 0.2 at solutions 6, 10 and 15. **It is not met.** *Numerical evidence* throughout.

*The term itself.* At D = ∞ the series in v follows from y(0, θ) alone. With the closed form's own y(0, θ), whose
harmonics are 4√2 (−1)^((m−1)/2) q^(m/2)/(1 − q^m), m odd, q the nome of the parameter e^(−2θ0), the 1/ω² term is read
at echo frequencies 1000 and 2000 (`next`, `mode_rule_next.csv`):

| solution 6, power of v | 2 | 3 | 10 | 30 |
|---|---|---|---|---|
| (stored c0 − closed form) ω² | 0.210 | −0.303 | −0.075 | 0.133 |
| the term from the closed form's data | 0.223 | −0.319 | −0.091 | −4×10¹⁵ |

It agrees at low order and its series diverges from about v¹¹. The closed form's y(0, θ) is not the data of a smooth
solution. The part of the data that would make the series converge is the 1/ω² shape that
[LIMIT_CURVE_CENTER.md](LIMIT_CURVE_CENTER.md) leaves underived. The turning points lie where no cut of this series
reaches.

*On the real axis* the hierarchy of `limit_center.py` can be run, and the path to the far turning point can be taken
along it to S = ω²u/2 = 3 and then across, with the term held at its value at 3 (`path`, `mode_rule_path.csv`). At the
first three tones of solutions 6, 10 and 15 the term so computed and the stored difference agree, and both change nu by
at most 0.06 where 0.6 is missing. The mean miss stays at 0.70 to 0.76. The held value is an approximation, so this does
not bound the far piece.

*Beside the branch point.* The stored c0, continued past |v| = 1 by Padé approximants of orders 30 and 40, has its near
turning point next to the closed form's for these tones. The difference of the two profiles there adds to the real part
of −nu, at dots 1 to 3:

| solution | missing, real part | from beside the branch point |
|---|---|---|
| 6 | 0.62, 0.60, 0.58 | 0.31, 0.37, 0.42 |
| 10 | 0.62, 0.60, 0.59 | 0.28, 0.33, 0.38 |
| 15 | 0.62, 0.60, 0.59 | 0.27, 0.31, 0.34 |

The two Padé orders agree to 0.001 at these dots. The rest, and the imaginary part, are on the far side of the path,
which neither the series nor the approximants reach. Higher up the chain the approximants disagree and the numbers are
not used. So what is needed is the form of the profile next to the branch point, where 1/ω² is not small against the
distance to it, and not the next outer order. It is not derived. `next --mutate=parity` (the harmonics without their
alternating sign) and `path --mutate=flip` (the hierarchy's term with the wrong sign) exit 1.

## 7. The top of the chain

The chain ends half a step before t1 and t2 merge. The merger is where C = 4lam'u and C' = 4lam' together. In
Λ = lam' u_s and u/u_s these two equations hold θ0 only, so |Λ*| is a function of the shape number, through logarithms.
It is not a universal number.

| k | 2 | 6 | 10 | 20 | 50 | 100 |
|---|---|---|---|---|---|---|
| \|Λ\*\| (merger) | 0.187 | 0.177 | 0.174 | 0.172 | 0.170 | 0.1695 |
| \|lam'\| u_s of the m = 0 tone | 0.166 | 0.167 | 0.168 | 0.169 | 0.169 | 0.169 |

The m = 0 tone stays 0.57 to 0.68 in lam' from the merger, so the two rows meet as u_s falls (`mode_rule_top.csv`). The
solved top tones, 0.196 falling to 0.172 (MODE_TONES.md section 5), sit above by the miss of section 3.

## 8. The link to the period condition

At lam' = iω the two solutions of the mode equation are the two disturbances of [LADDER_LAW.md](LADDER_LAW.md) step 2:
the same ω² ∫C/(2u²) in the exponent. Section 5 is the link: −nu(iω) is the period condition's Φ/2π plus a closed form.
The whole number k that the period condition counts is the k of the chain. LADDER_LAW's rule near the solutions, half
its phase condition = k − 5/4 + arg τ/2π, can also be put next to nu (`mode_rule_constant.csv`):

| k | 3 | 8 | 12 | 16 | 20 |
|---|---|---|---|---|---|
| k − 5/4 + turns of τ (LADDER_LAW) | 2.02 | 6.72 | 10.71 | 14.68 | 18.62 |
| −Re ν(iω) (here) | 1.74 | 6.76 | 10.77 | 14.79 | 18.80 |

*Numerical evidence.* τ comes from solves of the full equation and nu from the averaged one, and no identity between the
two was found.

The solution's own field is the mode L = 2, at lam' = iω exactly. It is not a zero of the averaged S, since ν(iω) is
not a half-integer. The level m = k − 1 is near it, and becomes the exact rate 2 when the echo of c is put back
(section 9).

## 9. Putting the echo of c back

The rates of the test field on the background with c0 + s (c − c0) (`solver/inner_conv/mode_field.py`, dense
eigenvalues, 21 values of s, growth above −1.5, two truncations that agree to 0.02). `modes` follows each rate from one
s to the next.

| k | rates with growth above 0 at s = 0 | at s = 1 | the low pair at s = 0 | it crosses growth 0 near s | largest move of a chain pair |
|---|---|---|---|---|---|
| 1 | 7 | 4 | 0.12 ± 2.08i | 0.45 | none |
| 2 | 9 | 6 | 0.36 ± 1.95i | 0.75 | 0.117 |
| 3 | 11 | 8 | 0.52 ± 1.91i | 0.85 | 0.133 |
| 4 | 13 | 10 | 0.63 ± 1.89i | 0.95 | 0.137 |
| 5 | 15 | 12 | 0.73 ± 1.88i | 0.95 | 0.138 |
| 6 | 17 | 14 | 0.82 ± 1.88i | 0.95 to 0.97 | 0.139 |

At s = 1 the rates above growth 0 are the k − 1 pairs, L = 2, and 1, 1 + iω and 2 + iω. The last three are rates of the
test field that are not spherical modes ([A_all_modes_shift.md](../proof/A_all_modes_shift.md)). That leaves 2k − 1
spherical modes, as counted before.

The other changes, at growth below 2:

* The front pair of the averaged equation, near 1.7 to 1.8 ± 0.04i (1.66 ± 0.07i for solution 1), meets the real axis
  and ends on 2 and 1.
* The low pair leaves. Its growth at s = 0 rises with k, and it crosses later for larger k. At solution 6 it is 0.03 at
  s = 0.95 and −0.20 at s = 0.97, where the two truncations differ by 0.009 and 0.024. That run was let to differ by
  0.15, more than the table's 0.02. At solution 8 the pair does not converge at J = 100, the most its stored state
  allows: it reads 0.96 at s = 0 and 0.88 at s = 0.5 with differences of 0.05 and 0.08. **Whether it still leaves at
  solution 8 and above is not known.** If it stayed above 0 at s = 1 the count 2k − 1 would fail there.
* One rate on Im L = ω, 0.2 to 0.5 + iω at s = 0, ends at iω.

A rate on Im L = ω is found twice, as its copies at +ω and −ω, which differ by the truncation error; `modes` keeps one.
Negative controls: with c constant no rate is complex (`family --mutate=const`, then `modes` exits 1), and one pair
member dropped at s = 0.5 is noticed (`modes --mutate=drop`, exit 1).

## 10. Not done

* The remainder of the period condition, on which the count rests (section 5).
* The profile next to the branch point and the far piece, on which the positions rest (section 6).
* The two-turning-point factor has no error bound.
* The rule says nothing about the rates that are not in the chain: the front pair and the low pair of section 9.
* Step 2 was run for solutions 1 to 6, in float64. Solution 8 is not resolved.

Prior work is in [LIT_REVIEW.md](LIT_REVIEW.md), the last addendum of #1326.

## Commands

From the repository root:

The family files of section 9 are in `I1326-moderule-win2` of the raw-data repository choptuik-large-d-raw2, that of
solution 1 in `I1326-moderule1-mac`.

```sh
python3 solver/newmath/mode_rule.py modes family_2.csv family_3.csv family_4.csv family_5.csv family_6.csv --out=solver/newmath/mode_rule_family.csv
python3 solver/newmath/mode_rule.py modes family_1.csv --out=solver/newmath/mode_rule_family_1.csv
python3 solver/newmath/mode_rule.py check
python3 solver/newmath/mode_rule.py predict --solutions=6,10,20,50 --out=solver/newmath/mode_rule_predict.csv
python3 solver/newmath/mode_rule.py score --pred=solver/newmath/mode_rule_predict.csv --out=solver/newmath/mode_rule_score.csv
python3 solver/newmath/mode_rule.py exact --pred=solver/newmath/mode_rule_predict.csv --solutions=6,10,20 --out=solver/newmath/mode_rule_exact.csv
python3 solver/newmath/mode_rule.py count --solutions=2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20 --wind=10 --out=solver/newmath/mode_rule_count.csv
python3 solver/newmath/mode_rule.py two --solutions=3,10,20 --out=solver/newmath/mode_rule_two.csv
python3 solver/newmath/mode_rule.py top --solutions=2,3,4,6,8,10,15,20,30,50,100 --out=solver/newmath/mode_rule_top.csv
python3 solver/newmath/mode_rule.py split --out=solver/newmath/mode_rule_split.csv
python3 solver/newmath/mode_rule.py constant --high=n125_M105.txt --solution=125 --out=solver/newmath/mode_rule_constant.csv
python3 solver/newmath/mode_rule.py next --states=states --out=solver/newmath/mode_rule_next.csv
python3 solver/newmath/mode_rule.py path --states=states --out=solver/newmath/mode_rule_path.csv
python3 solver/newmath/plot_mode_rule.py --check
```

`n125_M105.txt` is `I1326-k500-mm5/s125/n125_M105.txt.gz` of choptuik-large-d-raw2, unpacked, and `states` is
`I1326-tones-dh170/states` of choptuik-large-d-raw2.

`check --mutate=const`, `branch` and `sheet`
each exit 1.

![The rates as the echo of c is put back](../solver/newmath/mode_rule_family.svg)

![Predicted and solved pairs](../solver/newmath/mode_rule_pairs.svg)
