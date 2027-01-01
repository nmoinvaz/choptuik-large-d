# Why solution k has 2k − 1 growing spherical modes (#1326)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Program
`solver/newmath/why_count.py`, tables `why_count_*.csv` beside it. A second agent reviewed
Propositions 1 to 3 and found them correct ([WHY_2K_MINUS_1_review.md](WHY_2K_MINUS_1_review.md)). The rest is not
reviewed.

A **weak field** is a second massless scalar that does not act on the metric. Its modes are (−t)^(−ν) times a function
that repeats; ν is the rate, and the mode grows when Re ν > 0. The full modes, metric included, have the rate λ. k
counts the DSS solutions from 1. CSS solutions have no echo but a drift rate r and are counted from index j = 0
([NO_ECHO_FORMULA.md](NO_ECHO_FORMULA.md)).

## 1. Result

**The mechanism.** The scalar field is itself a weak field on its own spacetime, and there it neither grows nor decays.
So a solution exists only where a weak mode is exactly marginal. As the field is made stronger, one weak mode after
another passes from decay to growth, and each passage gives one solution. Solution k is the place where number k passes.
The k − 1 that passed before it grow. In a field that oscillates the passing mode oscillates too, so it is a complex
pair: two modes each time. Gravity adds one: the field's own mode, marginal as a weak field, grows as a mode of the full
equations. The mechanism explains the count at D = ∞. At finite D it does not: there only the parity of the full count
is protected (section 6), and that the number stays 2k − 1 is counted.

```math
2k-1 \;=\; \underbrace{2(k-1)}_{\text{pairs that passed before}} \;+\; \underbrace{1}_{\text{the field's own mode}}
```

![Left: growth rates of weak modes against the strength, each crossing zero at a solution. Right: the curves on which an oscillating mode is marginal, one solution on each](../solver/newmath/why_count.svg)

| step | status |
|---|---|
| The field is a marginal weak mode of its own spacetime. At D = ∞ a second weak mode of a CSS spacetime has the rate 0 exactly at the solutions. | *proved* (section 3) |
| Without an echo every passage at ν = 0 is upward: the passing rate moves by exactly r_j per unit of r | *proved* (section 3) |
| Without an echo no weak mode passes anywhere else on the imaginary axis | *numerical evidence* to j = 20, *formal* for large r (section 3) |
| Without the field there are no growing weak modes | *by hand* |
| CSS solution j, D = ∞: j growing weak modes, j = 0 to 20 | *numerical evidence* (winding numbers); the large-r form is *formal* |
| A field with a frequency and no echo: solution m has 2m, m = 0 to 15 | *numerical evidence* |
| Real DSS solutions at D = ∞: 2(k − 1) growing weak modes, k = 1 to 11 | *numerical evidence* (stored tables) |
| Full modes are weak modes moved up by 2 at D = ∞; the field's own becomes λ = 2 | *proved* ([A_all_modes_shift.md](../proof/A_all_modes_shift.md)) |
| From D = ∞ to finite D the full count cannot change by a real mode of the solution's own symmetry passing 0, unless the branch folds or branches | *proved* for the discretized equations (section 6) |
| That no pair passes the rate 0 at D = ∞ other than these, and none on the way down in D | *counted only*. So the count is **not proved** |

**Tested prediction.** For a complex scalar field at D = ∞ the same reading gives 4m + 3 growing spherical modes for the
CSS solution number m, counted from 0. The first value, 3, was known. The next four, 7, 11, 15 and 19, were written
down before the runs and came out (section 7).

## 2. The candidates, written down before any test

| | candidate | what it predicts | outcome |
|---|---|---|---|
| A | **Marginal passage**, as above | (1) for every strength the miss of a weak mode near ν = 0 is ν times the miss of the solution itself; (2) no other passage, all upward; (3) 2(k − 1) growing weak modes at every D | (1) and (2) held. (3) held at D = ∞ and for solutions 1 to 3 at D = 4, and **failed for solution 4 at D = 4**: five, not six |
| B | **Orientation**: the rate 0 of the full problem has a slope given by the Jacobian of the matching conditions. One real unknown (CSS): slopes alternate and the count changes by an odd number. Two (strength, period): equal orientation and the count changes by an even number | equal orientation at all solutions of the oscillating model | held for 16 solutions. It gives the parity, not the number |
| C | **Sturm's theorem** on slices of constant distance from the singular point, where the weak field of a CSS solution obeys a self-adjoint equation with the eigenvalue ν(n − ν), n = D − 2 | all growing modes lie above ν = n/2, and nodes count them | **refuted**: all growing weak modes of solutions 2 to 4 at D = 4 lie below n/2 = 1, and those of solution 2 at D = 6 below 2 |
| D | **Two from one complex zero** | a field with a frequency but no echo also gains two modes per solution | held, m = 0 to 15 |
| E | **Solution and modes are zeros of one function**, the solution being member k − 1 of a list that ends at 0 ([MODE_COUNT_RULE.md](MODE_COUNT_RULE.md)) | with the solution's condition taken from the same function no remainder is needed | held in the oscillating model, where it is the same statement as A |

## 3. Without an echo: one mode at a time

At D = ∞, with s = r²/(2n), ∂_ℓ = c⁻¹∂_t and κ = ∂_ℓφ, the equations are φ_s = ∂_ℓ²φ and c_s = κ²c. A weak field obeys
u_s = ∂_ℓ²u on the same c. With z = s/t² a CSS solution is φ = −r ln(−t) + f(z), c = c(z), and a weak mode is
(−t)^(−ν)U(z), U(0) = 1. Both U and f are power series in z that exist for every r and ν. Their coefficients grow like
4^N Γ(N + ν − ½ − r²/2) and Γ(N − ½ − r²/2). The factors in front are the *misses* M(ν; r) and S(r). A solution is
regular at the light cone when S = 0, a mode when M = 0.

**Proposition 1** (*proved*). For every r and every order N the coefficient of the weak mode is
U_N(ν) = (ν/r) f_N + O(ν²), N ≥ 1. So M(0; r) = 0 and ∂_νM(0; r) = S(r)/r.

*Proof.* The equation of u is linear and has only c in it. At ν = 0 the solution with U(0) = 1 is u = 1. The derivative
of (−t)^(−ν)U in ν at 0 is −ln(−t) + ∂_νU and solves the same equation with the center values −ln(−t). φ/r does too,
since φ is a weak field on its own c. A series in s with given center values is unique. ∎

- It takes f(0) = 0. The step from U_N to M exchanges the derivative in ν with the limit N → ∞. That is allowed if the
  asymptotic form holds uniformly in a complex neighborhood of ν = 0, which is not written out (section 8, item 6).
- The proof does not use the equation of c. What matters is only that the field is a field on its own background.
- Write M = νV. The zero at ν = 0 is the constant field. V(0; r) = S(r)/r, so a **second** mode is marginal at ν = 0
  exactly at the solutions r_j.
- At r = 0, flat space, M = 1/(Γ(ν/2)Γ((ν + 1)/2)) (*by hand*, MODE_COUNT_RULE.md section 1). Its zeros are 0, −1, −2,
  …: none grows.

**What follows.** Let N(r) be the number of zeros of V with Re ν > 0. The largest rates are near r²/4, and none arrives
from infinity (*numerical evidence*). So N changes only when a zero meets the imaginary axis: at ν = 0, which happens at
the solutions and nowhere else, by one; or at ±iy, by two.

**Proposition 2** (*proved*). At a simple zero r_j > 0 of S the passing mode moves with dν/dr = r_j. So it passes
upward.

*Proof.* On a slice s = const > 0 let x be the arclength over √(2s) and k = dφ/dx. The equations become ordinary ones,
k′ = −r − Ak, A′ = 1 − k², and for a weak mode G″ + AG′ + νG = 0. Put E = exp ∫A dx. The center, z → 0, is |A| → ∞:
along the negative axis for z > 0, along the imaginary axis for z < 0. Let C run from A = −i∞ to +i∞ through large
negative A. E dies at both ends, so each end fixes one solution, the one that is smooth at z = 0 for z < 0. The *miss*
of a quantity is the difference of the two where they meet on the negative axis, times E. For y′ + Ay = q it is −∫_C Eq
dx.

1. k′ + Ak = −r. At a solution k has no miss, so **∫_C E dx = 0.**
2. *The miss against r.* Let K, α be the derivatives of k, A in r: K′ = −1 − αk − AK, α′ = −2kK. Then P = KA′ − αk′
   obeys P′ + AP = −A′, and P/A′ is the derivative of k in r at a fixed A. Since A′ → 1 at the center, the miss of k at
   r_j + ε is ε∫_C E(1 − k²)dx = −εI to first order, with I = ∫_C Ek²dx. Here A′ → 1 at both ends, so the miss at a
   fixed A is the miss at a fixed x. S has a simple zero exactly when I ≠ 0.
3. *The weak mode.* G = 1 + νφ/r + ν²g + …, with g″ + Ag′ = −φ/r. At a solution h = g′ − kφ/r² obeys h′ + Ah = −k²/r²,
   and kφ has no miss. So g′ has the miss I/r².
4. Together the miss of G′ at r_j + ε is −νεI/r + ν²I/r² to second order. It vanishes at ν = 0, the constant, and at
   ν = r_jε. The misses are analytic in (ν, r), and ∂_νV = I/r² ≠ 0 there, so the zero is a real curve ν(r). ∎

*Checked numerically* (`speed`): the ratio dν/dr over r_j is 1 within 10⁻⁴ for nine solutions from j = 0 to 20.

So with simple zeros, and if no rate arrives from infinity, **N(r_j) = j + 2P**, P the net number of pairs that have
passed to the right. What is left is the hypothesis H, that P = 0:

- *Numerical evidence.* The winding number of V around the right half gives j at r_j and j + 1 halfway to r_(j+1), for j
  = 0 to 20 (`css`).
- *Formal.* For large r a weak mode sits where ¼[r² − 2ν + r√(r² − 4ν)] equals r_i²/2, one of a fixed list
  ([NO_ECHO_LOWER.md](NO_ECHO_LOWER.md) section 1; good near the top of the spectrum only). That is ν = r_i(r − r_i),
  with the exact slope at 0. For ν = iy, y ≠ 0, the left side is not real, so no pair passes near 0.
- *Finite D.* The same counts come out at D = 22 and 12 for j = 0 to 3 (`finite`).

**From weak to full modes.** λ = ν + 2. The constant gives nothing, the field's own mode gives λ = 2. One weak mode has
no full mode behind it: a coordinate of the curve (c dt, φ) in its plane is a weak field with the rate ν = r_j − 1
exactly, and it maps to zero (A_all_modes_shift.md, *One to one*). So j weak modes, less the coordinate, plus the own
field, give the known j growing spherical modes. This also explains why index 0 gives no mode in NO_ECHO_LOWER.md: its
formula 2 + r_m(r_j − r_m) at r_0 = 1 is that coordinate.

## 4. With a frequency: two at a time

Take a complex field φ = (−t)^(−iω)χ(z), χ(0) = a, at D = ∞. Its metric does not pulse, so everything stays one ordinary
equation per mode. It is also the DSS problem with the pulsing of the metric averaged out. Strength a and frequency ω
are both unknown, and the miss is a complex number: two real conditions.

- **The own field** is the weak mode with ν = iω: its miss is a·M(iω; a, ω), exactly. So a solution is a point (a, ω)
  where a weak mode is marginal *and* has the field's own frequency.
- **A weak mode is marginal on a curve** of the (a, ω) plane (`curves`, right panel of the picture). The first six
  curves do not cross in the range drawn. Along each, the ratio of the mode's frequency to ω passes 1 at one point, the
  solution. This was followed from the ratio 0.84 to 1.4, where 240 and 360 terms give the same curve. Below that the
  curves are not settled.
- The background is real, so with ν also its conjugate is a mode. Crossing a curve adds **two**.

| solution m | a | ω | growing weak modes | slowest of them | growing full modes |
|---|---|---|---|---|---|
| 0 | 0.709805 | 3.978970 | 0 | | 3 |
| 1 | 0.839607 | 4.512481 | 2 | 0.683 | 7 |
| 2 | 0.906924 | 4.957569 | 4 | 0.644 | 11 |
| 3 | 0.950065 | 5.346577 | 6 | 0.616 | 15 |
| 4 | 0.980796 | 5.696280 | 8 | 0.594 | 19 |
| 5 | 1.004139 | 6.016551 | 10 | 0.576 | |
| 10 | 1.070749 | 7.343109 | 20 | 0.519 | |
| 15 | 1.104074 | 8.405476 | 30 | 0.485 | |

*Numerical evidence* (`toy`). Between the solutions, at three points of each of the first six steps, the count is 2m all
the way. At all solutions the miss turns the same way around the point (orientation +0.54 to +0.61, as the sine of the
angle between its two derivatives). The growth of the passing mode rises with the strength at each of the first four, by
2.7 to 7.6 per unit of a (`speed`), so these passages are upward too. No exact law like Proposition 2 was found here.
The DSS solutions have nearby frequencies: 3.82, 4.20, 4.54, 4.84 and 5.12 for k = 1 to 5.

**Why one or two, in one sentence.** Without an echo the miss is a real function of one real number, its zeros have
alternating slopes, and a passing rate is real; with a frequency the miss is complex, its zeros all turn the same way,
and a passing rate brings its conjugate.

## 5. The DSS solutions at D = ∞

1. *Pairs.* On the averaged metric solution k has k − 1 pairs that grow (section 4, and for the solved centers the
   winding numbers of MODE_COUNT_RULE.md up to k = 10). When the pulsing is put back for k = 2 to 6, each pair keeps a
   weak rate above 0.1 (the same note, section 9), so none passes. The stored rates of solutions 1 to 11
   (`solver/inner_conv/data/mode_field.csv`) have exactly 2(k − 1) growing weak modes.
2. *The own field.* On the averaged metric a pair with ν between −0.3 and −0.2 and Im ν near 0.04 stands in for it. With
   the pulsing it locks to the two exact rates ν = 0 and −1: the field itself and the coordinates of its curve.
3. *Full modes.* λ = ν + 2. The pairs give 2(k − 1) modes above 2, the own field gives λ = 2. The coordinates map to
   zero; λ = 1 is the shift of the end point t = 0 and λ = 0 the shift of the phase. Neither is physical, so both are
   left out.
4. *Nothing else grows.* A weak mode with −2 < Re ν < 0 would add a full mode below 2. None is found for k up to 11. On
   the averaged metric such a pair exists for every k from 2 to 6 and leaves as the pulsing is put back. This is
   counted, not explained.

So 2(k − 1) + 1.

**How far the weak count carries** (*numerical evidence*, extrapolated). The slowest pair weakens with k: ν = 0.207,
0.118, 0.058, 0.043 and 0.026 for k = 2, 5, 10, 12 and 15. A line in 1/ω² through the last two reaches 0 near k = 22.
Beyond that the weak count should be one pair short. The full count would stay 2k − 1, since that pair has λ = 2 + ν. On
the metric that does not pulse the slowest pair is still at 0.48 at m = 15, and a line in 1/ω² levels off near 0.41.

## 6. Finite D: which count is protected

**Proposition 3** (*proved* for the discretized equations; for the field equations it needs that the linearized operator
is Fredholm of index 0). Let F(z, ω, D) = 0 be the DSS equations for functions of θ = ωτ, in first-order form, and M(λ)
the linearized operator with ω∂_θ + λ in place of ω∂_θ. If the phase shift is the only solution of M(0)v = 0, then λ = 0
is a simple rate exactly when the matrix F_z, bordered by F_ω and by a phase condition pᵀz = const with pᵀz_θ ≠ 0, is
regular.

*Proof.* M(0)z_θ = 0 is the phase shift. Since ω enters only through ω∂_θ, M(λ)z_θ = λF_ω. A second zero at λ = 0 needs
v with M(0)v + F_ω = 0. Then (v, 1) solves the bordered system without its phase condition, and adding a multiple of z_θ
meets that condition too. The converse is the same line read backward. ∎

- Where the bordered matrix is regular the branch continues smoothly in D (implicit function theorem). So along a smooth
  branch **no real mode with the solution's own symmetry passes the rate 0** or its copies at multiples of iω. The
  number of such modes can change only when two of them meet and turn complex or the reverse, so its parity is fixed. It
  is odd: one at D = ∞ (λ = 2), 2k − 1 at D = 4.
- The count can still change if a pair passes, or a mode with the opposite symmetry, where DSS solutions without the
  half-period symmetry branch off. Proposition 3 sees neither, so it protects the parity of the count and not the count.
  Neither is found: 2k − 1 at D = ∞ and at 41 of 47 states from D 3.3 to 7 ([GROWTH_LOW_D.md](GROWTH_LOW_D.md)).
- For CSS solutions the slope of the full miss at λ = 0 has the sign of S′(r_j), which alternates. So neighbors differ
  by an odd number of real growing modes, at every D (*by hand*).

**The weak count has no such protection.** Its rate 0 belongs to the constant and to the field itself, and a further
zero may join them at any single D without a fold. Solution 4 shows it, with five at D = 4 against six at D = ∞
(*numerical evidence*, `weak`, three cuts at the light cone each):

| k | D | grids | growing weak modes | their rates | 2(k − 1) |
|---|---|---|---|---|---|
| 1 | 4 | 2 | 0 | | 0 |
| 2 | 3.53 | 1 | 2 | 0.3333 ± 0.604i | 2 |
| 2 | 4 | 2 | 2 | 0.4402, 0.3389 | 2 |
| 2 | 6 | 1 | 2 | 0.4324 ± 0.749i | 2 |
| 3 | 3.5 | 1 | 4 | 0.4157 ± 0.104i, 0.1308, 0.0596 | 4 |
| 3 | 4 | 2 | 4 | 0.5278 ± 0.025i, 0.1564, 0.0691 | 4 |
| 3 | 5 | 1 | 4 | 0.6932 ± 0.428i, 0.1414 ± 0.548i | 4 |
| 4 | 4 | 3 | **5** | 0.5948 ± 0.370i, 0.2843 ± 0.049i, 0.0594 | 6 |
| 4 | 4.4, 5 | 2 | not settled | two pairs alike on both grids, the rest not | 6 |
| 5 | 4 | 2 | not settled | three pairs alike on both grids, 0.634, 0.385 and 0.145 | 8 |

At D = 4 the slowest pair weakens with k, as at D = ∞ but sooner: its two rates have the mean 0.39, 0.113 and 0.000 for
k = 2, 3 and 4. For solution 4 one is at +0.0594 and the other at −0.0592.

The two exact weak modes, the constant and the field itself, come out at 0 within 10⁻⁴ and with the right signs in every
settled row. In the unsettled ones they miss by up to 0.03. A false number can stay the same in all cuts of one grid, so
rows with one grid are weaker evidence.

## 7. The prediction: a complex field

With the metric held still a CSS solution of the complex field has 4m growing real modes: 2m rates, each for a
perturbation along the field and across it. Six more are marginal: the field and its rotation (rate 0), their partners
at ±2iω, and the constants at ±iω. The rotation and the constants are exact symmetries and stay. The shift of s moves
the field to λ = 2, as before. That leaves the partners at ±2iω.

*Known before* ([COMPLEX_CRITICAL.md](../matter/COMPLEX_CRITICAL.md); Hirschmann and Eardley for D = 4): the first
solution has three growing modes at D 4 to 80, one real rate and a pair near ±2iω. So the partners grow there. If they
do so at every m, the count is 4m + 3. That is the prediction; the metric's answer was not calculated first.

| m | predicted | found (`full`) |
|---|---|---|
| 0 | 3 (known) | 3 |
| 1 | 7 | 7 |
| 2 | 11 | 11 |
| 3 | 15 | 15 |
| 4 | 19 | 19 |

*Numerical evidence:* winding numbers of the 2 × 2 determinant of both misses, metric included, without the shift of t.
The exact rates 0, 1 and 2 are met to 10⁻¹⁴ or better. The pair of the first solution is 0.5365223 ± 1.993487 iω; the
other program, extrapolated from D ≤ 80, has 0.5364 to 0.5365 and 1.9935.

**Not tested, can fail:** the second CSS solution of the complex field has seven growing modes at D = 4; the weak count
of DSS solutions at D = ∞ drops by a pair near k = 22.

## 8. Gaps, the largest first

1. Hypothesis H, that without an echo no pair passes: checked to j = 20. In the (a, ω) plane more is open: that every
   passage is upward, that each curve holds one solution, and that no passed pair comes back. Checked to m = 15. A proof
   would need a bound on the miss along the imaginary axis.
2. The pulsing of the metric. That it moves no pair across the rate 0, or for large k not below ν = −2, is counted.
3. That no other weak mode lies between −2 and 0 (section 5, item 4).
4. That no pair passes between D = ∞ and finite D.
5. Why gravity lifts the pair at ±2iω of the complex field.
6. The existence of the misses as limits is taken from the standard theory of an irregular singular point, and the bound
   that keeps rates from arriving from infinity was not written out.

## 9. What failed

- The weak field has 2(k − 1) growing modes at every D: not for solution 4 at D = 4.
- Below D = 4 the slowest weak mode of solution 3 passes 0: at D 3.5 it has not.
- The slowest pair of the oscillating model comes back to 0 between m = 8 and 30: it levels off near 0.4.
- Sturm's theorem as the reason (candidate C). For a CSS solution it does show that no weak mode of finite norm on those
  slices grows faster than n, since the constant has no node (*by hand*).
- Too few terms: between two solutions of the oscillating model 150 terms gave the count 13 in place of 10. The false
  zeros leave with 300 terms. Away from a solution the miss settles only like one over the number of terms.

## 10. Prior work

- D. Bensimon, P. Pelcé and B. I. Shraiman, J. Physique 48, 2081 (1987), have the structure for curved fronts: a front
  is selected by a mode of zero growth in a discrete set, and the n-th selected front has n growing modes
  ([LIT_REVIEW.md](LIT_REVIEW.md), addendum "counting modes by a condition between singularities").
- For standing waves of the nonlinear Schrödinger equation the field is likewise a zero mode of one of the two
  linearized operators, and nodes of the field mean lower modes of it (S. Cuccagna, arXiv:0801.4237, section 2, read in
  part).
- One more growing mode per member is the rule in the self-similar families listed in LIT_REVIEW.md, "Counts of growing
  modes, by model", most of them by Sturm's theorem with the shift of time as the comparison function (P. Bizoń,
  math-ph/9910026). C. R. Clark and G. L. Pimentel, arXiv:2612.11918, find it for fluids at D = ∞.
- E. W. Hirschmann and D. M. Eardley, PRD 52, 5850 (1995), have the three growing modes of the complex field's first CSS
  solution at D = 4.

No search was made for the whole argument as it stands here.

## 11. Reproduce

From the repository root; python-flint is needed, and for `weak` the stored states: in choptuik-large-d-raw2 those of
GROWTH_LOW_D.md section 8, and I1326-quiet-mm5/s1_D4_M48.rts, s3_D4_M128.rts and s4_D4_M192.rts. Solution 5 at D = 4 was
read with the reader of a later `growth_low_d.py`.

```sh
python3 solver/newmath/why_count.py identity
python3 solver/newmath/why_count.py lemma
python3 solver/newmath/why_count.py css
python3 solver/newmath/why_count.py speed
python3 solver/newmath/why_count.py finite
python3 solver/newmath/why_count.py toy --top=15
python3 solver/newmath/why_count.py full
python3 solver/newmath/why_count.py curves
python3 solver/newmath/why_count.py table
python3 solver/newmath/plot_why_count.py --check
```

Controls that exit 1: `identity --mutate=field`, `lemma --mutate=curve`, `css --top=2 --mutate=count`,
`speed --mutate=law`, `toy --top=2 --mutate=count`, `full --top=1 --mutate=metric`, `table --mutate=count`, and
`weak STATE 1 --mutate=ray`.
