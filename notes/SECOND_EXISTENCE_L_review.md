# SECOND_EXISTENCE_L_review: an independent review of the enclosure of L (#1326)

Branch wip/i1326-lrev, from wip/i1326-lcert at 61ead14ca. Program: `solver/rt/l_review.py`, in ball arithmetic
(python-flint 0.9.0), with none of the code of `l_cert.py`, `cone_tail.py` or `cone_ball.py`. Logs, commands and the
forecast: the raw-data repository, folder `I1326-lrev-dh370`. Times are UTC, read from `date -u`; started 2027-01-01
19:38. The note under review is [SECOND_EXISTENCE_L.md](SECOND_EXISTENCE_L.md); the proof it serves is
[SECOND_EXISTENCE_PROOF_STEPS.md](SECOND_EXISTENCE_PROOF_STEPS.md), sections 5 to 7, and `proof/EXISTENCE_CONE.md`,
section 4. The profile of 1/χ is taken as given (not certified; another agent works on it).

## 1. Verdict

No gap with an inequality was found. The claim that L is enclosed for all 280 groups, the largest 7.970×10³ (group 261),
holds up as far as the four groups I recomputed go (261, 260, 135 and 146; the last two after the first report). My
program gives L = 7.901×10³ at 8000 nodes and 80 steps per part for group 261, 7.871×10³ for group 260 (their
7.940×10³), and 3.650×10² and 4.031×10² at 4000 nodes for the quiet groups 135 and 146 (their 3.659×10² and 4.040×10²).
Each finite value is an upper bound by construction. Extrapolated to the continuum, mine and theirs agree within 0.06%
(group 261), 0.05% (260), 0.12% (135) and 0.13% (146) (section 3.7). Every value is above the lower bound from a power
iteration (2.43, 2.39, 3.39 and 3.01), by a factor of 3.3×10³, 3.3×10³, 1.1×10² and 1.3×10², which is the price of a
majorant with positive coefficients.

| step | verdict |
|---|---|
| S1 larger ellipse, every time of the group | correct; the sentence is now in SECOND_EXISTENCE_L.md (section 3.1) |
| S2 Volterra links, signs and monotonicity | correct; the sentence is now in SECOND_EXISTENCE_L.md (section 3.2) |
| S3 carried grid | correct; the only condition is φ ≤ 1 |
| S4 the ball of radius ρ = 10⁻⁷ | correct by the tube argument; my numerical test of the raised coefficients is weak (section 3.4) |
| S5 the chain of links, B̄ | correct; each link is at or above the true derivative at part 522 (section 3.5) |
| S6 gluing of the parts of a group | correct; the sentence is now in SECOND_EXISTENCE_L.md (no group straddles a window boundary) |
| S7 the value of L, 280 groups | four groups recomputed; the other 276 are not |
| S8 rounding | the op count and the measured error are now in SECOND_EXISTENCE_L.md (section 6 here); *numerical evidence* beyond chain u2 |
| constants S, ε, c_D, c_conv, b, X₂, δ | not recomputed |
| profile of 1/χ | taken as given |

Status: *certified* for the four groups by my program, trusting the library's balls and the rounding assumptions of
section 6; *conditional* on the facts of section 7.

## 2. What has to be shown (written before reading the note)

From `EXISTENCE_CONE.md` 4 and the proof steps 5 to 7, written at 19:55 (`hand.md` in the raw folder). K₂ needs, per
group with its time length, a number L with ‖DΦ(z)h‖ on E_η_m at most L times ‖h‖ on E_η\*, for every z in the ball of
radius ρ about the orbit. So:

| | what has to hold |
|---|---|
| S1 | every set at which a bound is used at time t is no larger than the set the flow has legally reached, and E_η_m contains E_η(τ) |
| S2 | every operation is nondecreasing in every argument; the Volterra bound takes the integrand at the upper end, the prefactor as the proof needs it |
| S3 | the grid is carried with the transport and every read is at a point not below the true one |
| S4 | the coefficients of the linearization are those of x̄ raised by 2 rec, including the inverse of χ |
| S5 | B̄ is the term by term majorant of DN, with plus signs, and no division by s at k = 2 |
| S6 | the profile of a group's end is the start of the next window only through a common set |
| S7 | L = max r₂ / ρ over cells and steps |
| S8 | the rounding is directed or carries a proved margin |

Two planted errors the program must catch: the smaller ellipse and one sign.

## 3. Step by step

### 3.1 The larger ellipse (S1)

The transport is S(t)f(z) = f(1 + λ(z − 1)), λ = e^(−t). Let μ be the gauge of E_η_k (convex, 0 inside) and let φ be
such that the image of E_η_(k+1) under w(z) = 1 + λ(z − 1) lies in φ E_η_k. Since w is affine, w(ξz′) = (1 − ξ) w(0) + ξ
w(z′), so for z′ in E_η_(k+1)

```
μ(w(ξz′)) ≤ (1 − ξ) μ(1 − λ) + ξ φ = a + (φ − a) ξ,       a = (1 − λ) g₁(η_k) ≤ (1 − λ) g₁(η*)
```

with g₁ = 1/(SC + H cosh η), which falls with η, so the upper value at η\* is legal. The note uses exactly this (ε = (1
− e^(−h)) g₁ at η\*). The condition on the growth is φ ≤ 1 (section 3.3), *proved* by hand. The note calls the ellipse
reading *conditional* (A4, "ray reading of section 7.1"); this derivation needs no condition except the numerical value
of φ.

Value of φ: my program computes the least φ for each step from one quadratic on the boundary, at 200 bits (the image of
the boundary of E_η_(k+1) is affine, and the test is f(x) = qa x² + 2 qb x + qc ≤ 0 on [−1, 1], with the vertex included
unless proved outside).

| per | steps | largest read point of ξ = 1 | room 1 − φ | allowed by g₁ (1 − λ)(1 − g₁) | room / allowed |
|---|---|---|---|---|---|
| 10 (h = 2.329×10⁻⁴) | 20 | 0.99999826 | 1.74×10⁻⁶ | 1.42×10⁻⁵ | 12% |
| 80 (h = 2.912×10⁻⁵) | 160 | 0.99999978 | 2.17×10⁻⁷ | 1.78×10⁻⁶ | 12% |

So the growth δ = 6.637×10⁻⁴ of the closing test uses 88% of what the ellipse can grow; there is about a 14% margin on
δ, no more. A test on 3 steps × 3 dilations × 401 boundary points (`run`, "0 points outside") agrees, with largest
excess −2.2×10⁻¹². The profiles are used on ξĒ_η_a with η_a = 0.22, above η_m = 0.215664. `sets` compares the stored
profile with the sup of the float orbit's function on ξĒ_η, at five times of each of the parts 0, 100, 270, 522 and η =
0.215, η_m, 0.22, 0.222, 0.225, 0.23:

| function | smallest stored / float (4 parts, η up to 0.23) |
|---|---|
| Ψ | 1.0060 (part 100) |
| c | 1.0024 (part 100, η = 0.23) |
| χ | 1.0037 (part 522, η = 0.23) |
| β | 1.0028 (part 100, η = 0.23) |
| Z | 1.0020 (part 100) |
| M | 1.0009 (part 270, η = 0.23) |

This is necessary, not sufficient: the sup sits near the real axis, so it says nothing between 0.2157 and 0.23, and the
ellipse of the stored profile is not recorded in the `.npz` files. It needs one sentence in the note: the profile is on
ξĒ_η_a, as `cone_defect.py verify --profiles` made it. The planted `prof99` (stored × 0.99) exits 1.

The smaller ellipse planted by l_cert (`run --mutate=smallell`) changes the claimed output ellipse to η\* and
`ellipse()` compares the claim with the need, 0.215000 against 0.215664. It does not change the flow. It is a check of
two numbers, and it fires; it does not test that the flow reads on the larger set. My program's `smallell` sets the
ellipse constant in the flow: the inclusion check finds 603 of 3 × 3 × 401 points outside, largest excess 1.249×10⁻⁵,
exit 1.

### 3.2 Volterra links (S2)

p_{A_p f}(ξ) ≤ ξ^(−(p+1)) ∫₀^ξ t^p p_f(t) dt with p_f nondecreasing. Their `volterra` takes the integrand at the right
end of the cell (worst, as p_f and the coefficient profile, read at the next shell outward, do not fall) and the
prefactor x^−(k+1) also at the right end. The prefactor alone falls with x, so the right end looks wrong for it. It is
right because F(ξ) = ξ^(−(p+1)) ∫₀^ξ t^p f is nondecreasing for f ≥ 0 nondecreasing (F′ = ξ⁻¹ (f(ξ) − mean of f with
weight (p+1) t^p ξ^(−(p+1))), the mean at most f(ξ)), so F at the right end bounds F on the cell. My hand derivation
(`hand.md`, S2) had the prefactor at the lower end, which is the more cautious reading and not needed. Verdict:
*correct*, and the note should say why in one sentence.

The implicit cell y_i = X_i⁻¹ (Σ_(j<i) w_j (f_j + g_j y_j) + w_i (f_i + g_i y_i)) is solved exactly by the cumulative
product (r = 1/(1 − ab), with the guard ab < 0.5). Its solution is the least one, and it is nondecreasing in i by the
same monotonicity of F (induction, g nondecreasing). Signs: the links need f, g ≥ 0, asserted in `Links.volterra`. My
program asserts the same; planted `sign` (one link's g negated) exits 1 in both.

### 3.3 The carried grid (S3)

The cells carry x = 1 − dl, and each step multiplies dl by (1 + 10⁻¹⁴)/(1 − ε), with ε = a. The read point of a new
right end x′ is at most a + (φ − a) x′ (section 3.1), so with dl′ = 1 − x′ the distance of the read point to 1 is at
least (1 − φ) + (φ − a) dl′. The old right end has dl = (1 − a) dl′ (the factor 1 + 10⁻¹⁴ only helps). So the read is
not above the old right end iff

```
(1 − φ) + (φ − a) dl′ ≥ (1 − a) dl′      ⇔      (1 − φ)(1 − dl′) ≥ 0,
```

which holds for φ ≤ 1 and dl′ ≤ 1. The cells reaching dl = 1 are dropped. So the scheme is *proved* correct by hand
given φ ≤ 1, and φ ≤ 1 is the room of section 3.1. My program carries N uniform nodes instead, each moved by x → (x −
a)/(φ_k − a), with the integrands at frozen upper positions, a second-order step and UPF = 1 + 10⁻¹². Its guard fails
when a node moves by more than a third of the spacing; that is why N ≥ 2000 is run only at 80 steps per part.

### 3.4 The ball (S4)

The tube argument is the one of the note: run 1 with the orbit's coefficient profiles gives rec per step; run 2 with the
coefficients raised by 2 rec gives r₂, which must stay below 2 rec, and ic · 2 rec(χ) < 1/2. It covers every state in
the ball of radius ρ on ξĒ_η\* (the data profile is ρ for all ξ ≤ 1 in both programs) and every time of the step, since
each rec comes from the enclosure of the step. I checked the numbers: the largest r₂/(2 rec) of mine is 0.519 (group
261, N = 8000) and 0.502 (group 135), theirs 0.5156 and 0.5017.

Numerical test: `ball` takes x₀ + δ with δ a random Chebyshev series at a multiple (amp) of the largest that fits inside
the profile of run 2, and compares B̄ with the raised coefficients with the true profile of DN(x₀ + δ) v. Minimum ratio
2.386 at amp 1 and 2.386 at amp 10⁴ (part 522, 5 trials, 200 shells). The test cannot fail on the tube: the minimum sits
at W near ξ = 0.005 and does not depend on δ. Its control (`--mutate=coefscale`, coefficients ÷ 20) gives 0.0050 and
exits 1, so it does see a coefficient that is too small. *Numerical evidence* only; the raise rule rests on the
argument.

### 3.5 The chain, signs and B̄ (S5)

`chain` compares B̄ at 200 shells with the true profile of DN(x₀) v, v a random pair of degree 6, using `cone_core.py`
for DN. It also compares each link with the true derivative of its function from `cone_funcs(jac=True)` at part 522:

| link | smallest B̄ link / true profile (xi) |
|---|---|
| dΨ | 1.0007 (0.055) |
| dĉh | 1.10 (0.005) |
| dχ | 2.41 (0.775) |
| dβ | 4.42 (0.150) |
| dZ | 1.89 (0.005) |
| dM | 1.43 (0.005) |

B̄ over the true profile of DN v is at least 13.1 (q) and 3.03 (W) for part 522, and PASS for groups 0, 20, 100, 135,
200, 274, 279 at two seeds. The links share the equations with `cone_core.py` (recorded). The `sign` mutant fails by the
negative coefficient in the Volterra assertion, `sign2` gives a negative W profile, and the `drop` mutant (the 2sΨ·dΨ
term of the source of dĉh removed) is caught only where the link slack is small: group 261 (dĉh min 0.9867, exit 1), not
group 135 (min 1.0367, exit 0). So the chain test finds an error of the size of the slack, not smaller. The link dΨ is
tight at 1.0007.

### 3.6 Gluing (S6)

The windows of the stored profiles (`prof_a..e.npz`, `first` and `last` in units of 4 parts) end at parts 292, 416, 472,
516 and 560. A group is parts 2g and 2g + 1, so no group contains a window boundary, and no jump of x̄ lies inside one.
A boundary enters only through ε of the closing test. The note does not say this; it needs a sentence. Inside a group
both parts use their own profile, at steps that do not cross a part.

### 3.7 The value of L (S7)

| group | program | nodes N / steps per part | L | note |
|---|---|---|---|---|
| 261 | theirs | 10 / 20 / 40 / 80 | 9201.0 / 8458.0 / 8126.9 / 7969.9 | upper bounds |
| 261 | mine | N 1000 / 2000 / 4000 / 8000, 80 | 8365.7 / 8101.0 / 7967.8 / 7900.8 | upper bounds |
| 135 | theirs | 10 / 20 / 40 / 80 | 392.9 / 376.9 / 369.5 / 365.9 | upper bounds |
| 135 | mine | N 1000 / 2000 / 4000, 80 | 373.3 / 367.8 / 365.0 | upper bounds |
| 260 | theirs | 10 / 20 / 40 / 80 | 9168.8 / 8426.7 / 8096.6 / 7940.0 | upper bounds |
| 260 | mine | N 2000 / 4000 / 8000, 80 | 8069.8 / 7937.3 / 7870.6 | upper bounds |
| 146 | theirs | 10 / 20 / 40 / 80 | 435.2 / 416.7 / 408.1 / 404.0 | upper bounds |
| 146 | mine | N 1000 / 2000 / 4000, 80 | 413.1 / 406.5 / 403.1 | upper bounds |

The differences halve in both programs (`conv`): 264.7, 133.2, 67.0 for mine at group 261, 743.0, 331.1, 157.0 for
theirs. The geometric tail of the last two differences gives, as an extrapolation (not an enclosure):

| group | mine, continuum | theirs, continuum | mine over theirs − 1 |
|---|---|---|---|
| 261 | 7832.9 | 7828.3 | +0.06% |
| 135 | 362.0 | 362.4 | −0.12% |
| 260 | 7803.0 | 7798.8 | +0.05% |
| 146 | 399.5 | 400.0 | −0.13% |

So the quoted 7.970×10³ sits 1.8% above the continuum value of both programs, which is the cost of 80 steps per part.
Mine and theirs use different cells (uniform carried nodes at N against cells of constant ratio carried by shifts), a
different step (second order with frozen positions against an enclosure iteration), a φ from an exact quadratic against
a lower bound on the rate, and ball arithmetic against float64 with UP; that they agree in the limit is the independent
check. What the two share: the tube method of the note, the stored profiles, the float profile of 1/χ and the time grid
of the parts. The run time of mine for group 261 is 608 s at N = 8000 (both runs of the tube) on one thread, and 492 s
for group 260. Group 260 is the second largest of their table (the five largest are 261, 260, 263, 259, 262). Group 146
has the smallest L of the window that starts at part 292 (groups 146 to 207), so its first part is the first part of a
window: the flow starts there on a new profile file. Largest r₂/(2 rec) of mine: 0.5186 (260, N 8000) and 0.5023 (146);
theirs 0.5154 and 0.5020.

From below: `lower` builds the linearized flow of the group as a matrix on Chebyshev coefficients (n = 80 modes) and
ascends the p-norm (p = 4 to 256, L-BFGS, 10 starts) of the ratio of the sup of the output on 1440 boundary points of
E_η_m to the sup of the input on E_η\*. It shares `cone_core.py` with the proof's code.

| group | single mode | ascent | L (theirs, 80) | L / ascent |
|---|---|---|---|---|
| 261 | 1.308 | 2.429 | 7969.9 | 3.28×10³ |
| 135 | 1.299 | 3.386 | 365.9 | 1.08×10² |
| 260 | 1.303 | 2.393 | 7940.0 | 3.32×10³ |
| 146 | 1.336 | 3.012 | 404.0 | 1.34×10² |

The ascent is a floating-point lower bound, not a certified one. The gap says the majorant B̄ loses all cancellation; it
is not an error. It does mean there is no test from below that L is near the truth.

## 4. Checks and planted errors

All from `ev/controls.txt` in the raw folder (command, last lines, exit code).

| check | exit | decisive line |
|---|---|---|
| `run`, group 261, N 500, 10 steps, `--floor 2.43` | 0 | PASS, L 9.0231×10³, r₂/2rec 0.5227 |
| `run --floor 2e4` (a floor above L) | 1 | L 9.0231×10³ is below the lower bound 2.0000×10⁴ |
| `run --mutate=smallell` | 1 | the transported ellipse is not inside the set read (603 points outside, largest excess 1.249×10⁻⁵) |
| `run --mutate=sign` | 1 | a Volterra link has a negative source or coefficient |
| `run --mutate=sign2` (the sign of the 2χ dM term of W) | 1 | a Volterra link has a negative source or coefficient |
| `chain` | 0 | PASS |
| `chain --mutate=sign`; `--mutate=sign2` | 1; 1 | a Volterra link has a negative source or coefficient; the chain lies below the true profile |
| `chain --mutate=drop`, group 261 | 1 | links ['dch'] below the true derivatives |
| `chain --mutate=drop`, group 135 | 0 | not caught (min 1.0367) |
| `sets`; `sets --mutate=prof99` | 0; 1 | min 1.0009; a stored profile below the float orbit's |
| `ball`, amp 1 and 10⁴; `ball --mutate=coefscale` | 0; 1 | min ratio 2.386 and 2.386; 0.0050 |

Added for groups 260 and 146 (`ev/controls2.txt`, N 500, 10 steps): `run` exits 0, and `--mutate=smallell`, `sign` and
`sign2` each exit 1 at both groups; `chain` passes at seeds 1 and 2 at both (`ev/chain_groups2.txt`). `round`, the
rounding of their B̄ and chain against longdouble (section 6): 1.27×10⁻¹³ (261), 1.31×10⁻¹³ (260), 1.32×10⁻¹³ (146)
against the limit 10⁻¹⁰ (exit 0), and 4.9×10⁻⁵ with float32 inputs (`--mutate=half`, exit 1).

Planted errors that had to be caught, as asked: the smaller ellipse (`smallell`, exit 1) and one sign (`sign`, exit 1).

## 5. Where I could not break it

- The read of every cell is at its worst end (section 3.2 and 3.3), and the larger ellipse holds at every step with room
  12%.
- The gluing has no jump inside a group.
- The raised coefficients cover states of the ball; the only evidence beyond the argument is a test that cannot fire on
  δ.

## 6. Rounding (S8)

What is assumed of the library in l_cert: float64 additions, products and divisions are correctly rounded to nearest
(IEEE 754), `np.cumsum` and `np.cumprod` add or multiply in order, `np.exp`, `np.cosh` and `np.power` are within 1 ulp
but not directed, and every link evaluation is multiplied by UP = 1 + 10⁻⁹. It is proved only for chain u2 (relative
error 3.04×10⁻¹¹); for the chain of differences and `raise_c` it is *numerical evidence* (their A6).

A worst-case inequality closes it, and it is now in the note (section 3 there). All terms in B̄ are nonnegative, so a
cumulative sum of n terms has relative error at most n u and a cumulative product at most n u, with u = 2⁻⁵³ =
1.1×10⁻¹⁶. The number of cells from the formula of section 4.1 of the note, n = ⌈ln(10⁷) / (40 (−ln(1 − ε)))⌉ + 2, is
14742 at 80 steps per part (1845 at 10; computed, not read from a log). UP is applied once to the output of B̄ and of
each difference (`cone_tail.Bbar.__call__`, `l_cert.flow`), not to each link, so it must cover the longest path of
passes in `terms`: A (dΨ) 1, V (dĉh) 2, I (dχ) 1, V (db) 2, V (dZ or dM) 2, which is 8. My first draft took 3 passes and
said UP came with every link; both were wrong. Then

```
8 n u = 8 × 14742 × 1.1×10⁻¹⁶ = 1.3×10⁻¹¹  ≤  UP − 1 = 10⁻⁹
```

a factor 76. It leaves out the gain of a Volterra solve (a relative error in g changes ∏ 1/(1 − ab) by about the sum of
ab), so it is not a proof. The measurement (`round`, which imports their `Bbar` and `chain`): the same code on float64
and on longdouble (u = 5.4×10⁻²⁰, 2048 times smaller), at 4 sampled steps of a group at 80 steps per part, for B̄ of P,
of Q and the 14 links of `chain`: largest |float64 / longdouble − 1| 1.27×10⁻¹³ (261), 1.31×10⁻¹³ (260), 1.32×10⁻¹³
(146). That is 100 times below 8 n u and 7.6×10³ times below UP − 1. With float32 inputs the same test reads 4.9×10⁻⁵
and exits 1. `raise_c` and the steps before the first sampled one are not covered, and the error is of one evaluation,
not of the 160 steps that compound it. `np.exp` at 1 ulp is absorbed by the (1 + 10⁻¹⁴) factors of `em` and `fac`. The
steps multiply UP into L (a factor (1 + 10⁻⁹)^160 = 1 + 1.6×10⁻⁷), which costs nothing in rigor. *Numerical evidence*,
not a proof: a proof needs the gain of each Volterra solve and the count of each link.

Mine: arb balls at 80 bits for everything except the node positions, which carry radii near 2⁻⁸⁰ absorbed by UPF = 1 +
10⁻¹², and the slope of the profile assumed at most 10⁹ (the note's cell widths are the counterpart). These two
assumptions are named in the docstring; the first is not proved by my code either.

## 7. Taken as given, not done

1. The profile of 1/χ (F1); the sensitivity table of the note (section 6.3) is theirs. The inflation ICS = 1.1 has a
   margin of about 2.5 to 5 at groups 274 and 261 (their `ics_5` fails there).
2. S = 5.199×10⁵, ε = 3.763×10⁻²⁵, c_D, c_conv, b, X₂ and δ are not recomputed. The closing product 4 S² K₂ ε = 0.4999
   is linear in L (X₂ is 0% of K₂), so it rests on the enclosed L, not on my continuum value.
3. The other 276 groups are not recomputed. My continuum values differ from theirs by +0.06% and +0.05% at the largest
   two groups and by −0.12% and −0.13% at the two quiet ones.
4. The continuation of x̄ by δT and the D²N part of K₂ are not part of L.
5. `lower` is one local ascent per start; it is not the operator norm.
6. The ball test of section 3.4 cannot fail on the tube.

## 8. Forecast, scored

Written 19:58 (`forecast.md` in the raw folder), before reading the proof.

| forecast | outcome |
|---|---|
| a gap in the sets with probability 0.35 | none found; the note's ellipse reading is sound, with a 12% room |
| a read at the wrong end, 0.3 | none; the prefactor at the right end is valid by monotonicity of F |
| rounding a named assumption 0.8, a gap 0.2 | a named assumption, with an inequality that closes it (section 6) |
| gluing 0.25 | no gap; a sentence |
| at least one gap with an inequality, 0.55 | none found (wrong) |
| my L at 261 within 20% of 7.970×10³, 0.45 | yes: 8366 (+5.0%), 8101, 7968, 7901 |
| a lower bound below theirs, 0.97 | yes, by factors of 3.3×10³ and 1.1×10² (not forecast) |
| N = 500 at 10 steps takes under 15 min | 10 s; a run at N = 8000 takes 608 s |

### Forecast 2

Written 2027-01-01 20:55 (`forecast.md` in the raw folder), before any run of groups 260 and 146.

| forecast | outcome |
|---|---|
| mine at 260, N 8000, 7870 within 0.5% | 7870.6 |
| mine at 146, N 4000, 403.0 within 0.5% | 403.1 |
| continuum of mine over theirs within 0.3% | +0.05% and −0.13% |
| r₂/(2 rec) 0.5185 at 260, 0.502 at 146 | 0.5186 and 0.5023 |
| chain passes at both groups, seeds 1 and 2 | yes |
| lower bound 2.4 at 260, about 3.4 at 146 | 2.39 (right); 3.01 (wrong by 11%) |
| run time 600 s at 260, N 8000; 290 s at 146, N 4000 | 492 s; 254 s |
| a gap found, 0.1 | none |

## 9. Remarks on the other notes

- `SECOND_EXISTENCE_L.md`, section 3, A4: the reading of the larger ellipse is *proved* by the gauge inequality of 3.1
  and needs no condition beyond φ ≤ 1; the label *conditional* was more cautious than necessary. The note now says so
  and carries the four facts of this review.
- `SECOND_EXISTENCE_L.md`, section 5: the `smallell` control compares two numbers. It would not catch a flow that
  ignores the growth of the ellipse. `l_review.py run --mutate=smallell` does, through the inclusion check.
