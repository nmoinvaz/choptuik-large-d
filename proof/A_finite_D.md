# A certified solution at finite D: what exists, and what Corollary C still needs (#89)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-24 (issue #89). Status words as in
[AGENTS.md](../AGENTS.md).

**Status:** *certified* at D = 300, 1000, 10000 and 100000 (computer-assisted, with the trusted code of section 3), for
the solution and not only for its center: section 2 bounds the change of c and checks the cone condition for every
solution in the ball. The review of 2026-12-24 ([A_finite_D_review.md](A_finite_D_review.md)) covers the second
program's use at one e, the join script as it was and the formulas of section 2. The changes made after it (section 3,
last table) have a second review ([A_finite_D_close_review.md](A_finite_D_close_review.md)). Section 14 of
[A_all_box_second.md](A_all_box_second.md), which gives D down to 279.8, has its own review
([A_all_box_low_review.md](A_all_box_low_review.md)).

## In short

- At each of the four dimensions two programs prove that a discretely self-similar solution exists, and it is the same
  solution. Its period Δ is enclosed, and our stored Δ lies inside.
- The same holds as one family for every real D ≥ 279.8 (both programs).
- This does not close Corollary C. #89 asked for a D near 40 to 60, inside the basin of Theorem B's construction.
  Neither is done.

## 1. Statements

The system is that of [A_all.md](A_all.md) 1, with every harmonic, e = 1/(D − 2) and x = (Y, ω), in the weighted ℓ¹
norm of section 2 there with ρ = 41/1024.

**One D.** At each D below the system has a real solution within r_min of an explicit center, and no other within r_max.
Z is the contraction number (below 1 is needed).

| D | Z | r_min | r_max | Δ = 2π/ω | (stored Δ − midpoint)/radius |
|---|---|---|---|---|---|
| 100000 | 0.5070 | 8.69×10⁻¹⁴ | 3.76×10⁻¹⁰ | 1.64399749514006941681 ± 3.8×10⁻¹⁴ | 3.9×10⁻¹⁰ |
| 10000 | 0.5145 | 8.90×10⁻¹⁴ | 3.46×10⁻¹⁰ | 1.64493098975030440859 ± 3.9×10⁻¹⁴ | 3.4×10⁻¹⁰ |
| 1000 | 0.5914 | 1.15×10⁻¹³ | 1.53×10⁻¹⁰ | 1.65424085414589171646 ± 5.1×10⁻¹⁴ | 1.1×10⁻⁹ |
| 300 | 0.8136 | 4.09×10⁻¹³ | 1.49×10⁻¹¹ | 1.67817101540087149599 ± 1.9×10⁻¹³ | 6.9×10⁻¹⁰ |

Each ± is the radius of a rigorous enclosure, holding the rounding of the printed digits. The stored Δ
(`hp/data/delta_all.csv`, double-double, 32 or 48 harmonics) lies inside all four. It is also within 1.3×10⁻²² of each
midpoint. That agreement is *numerical evidence*: the certificate says nothing finer than its radius.

**Every D ≥ 279.8.** For every real e in [0, 9/2500] the system has a real solution near an explicit center, unique in
an explicit ball, and it is one family in e ([A_all_box_second.md](A_all_box_second.md) 12 and 14; ρ = 5/128). For D ≥
200 the first program says the same ([A_all.md](A_all.md) 7). The second program also closes on [9/2500, 21/5000], down
to D = 240.1 (section 15 there); that part was reviewed once, and this note does not use it.

## 2. What a solution says about spacetime

The theorem of [A_all_spacetime.md](A_all_spacetime.md) 5 applies if the certificate holds and e c_max² < ρ. Then there
is a spherically symmetric solution of Einstein's equations with a massless scalar field that is discretely self-similar
with the enclosed Δ, regular at the center, smooth across its past light cone, singular at (0, 0) and the only one in
its ball.

c_max is at most the sup of c over the ball of radius r_max around the center. `c_change_89.py` bounds it in ball
arithmetic (python-flint, 256 bits) from the stored integer arrays of the center, with the four-row bound of the change
of c that [A_finite_D_review.md](A_finite_D_review.md) 3 derived (*proved* by hand, there). The vector of bounds is
*verified*: every row at the vector is strictly below the vector, and the true changes are finite and continuous along
the segment from the center to the solution, because E exists for every point of the ball ([A_all.md](A_all.md) 7,
`grow`). The μ-weighted term of ΔZ is bounded by the column bound along the shift in θ, so no
tail of c in harmonics is needed. Then e m² < ρ is tested for the bound m = ‖c‖ + ‖Δc‖, in ball arithmetic there and
again in exact fractions by `nk_box_second_point.py`.

| D | r_max | ‖Δc‖ ≤ | m ≤ | e m² ≤ | ρ / (e m²) |
|---|---|---|---|---|---|
| 100000 | 3.765×10⁻¹⁰ | 1.501×10⁻¹⁰ | 1.536706 | 2.362×10⁻⁵ | 1695 |
| 10000 | 3.468×10⁻¹⁰ | 1.450×10⁻¹⁰ | 1.536317 | 2.361×10⁻⁴ | 170 |
| 1000 | 1.540×10⁻¹⁰ | 9.556×10⁻¹¹ | 1.532498 | 2.353×10⁻³ | 17.0 |
| 300 | 1.495×10⁻¹¹ | 1.886×10⁻¹¹ | 1.523104 | 7.785×10⁻³ | 5.14 |

So the cone condition holds at all four D for every solution in the ball: *certified*, with the trusted code of section
3. The theorem above is *proved* by hand, and its hypotheses are met at these D. The bound m is above the center's ‖c‖
   by ‖Δc‖, at most 1.5×10⁻¹⁰. Each bound here is an upper bound by hand in ball arithmetic, not an estimate.

**Checks of that bound.** `c_change_89.py --planted` (D = 300, 2 minutes) solves the fields of the equations with a
float64 FFT solver at the center and at perturbed points and requires every actual change below the bound (largest
actual/bound 0.318). `--selftest` does the same on four made centers, each with one term of the bound as the largest (e
= 0.01 with Y at (0, ±1): the term nc·r of ΔZ; e = 0.45: the loop through ΔP; Y = 1: the exponential; ω₀ = 0.01: the
change in ω). Each of `--mutate=noyc`, `noloop`, `noexp`, `now` (a term dropped), `small` and `r10` exits 1; they were
three misses of the first planted check. At D = 300 the μ-weighted norm of c at the center is 0.905 and its bound 9.62.

The singularity needs Y(0, ·) ≢ 0: |Y(0, 1)| is 2.72 or 2.73 at the center, and Y = 0 is 2.7 away from it with
r_max ≤ 1.6×10⁻¹⁰.

## 3. What is certified, by which code

| code, in `solver/inner_conv` | what it does here | review |
|---|---|---|
| `nk_box_second.py` (second program) | an interval of e of zero width: the certificates of section 1 | over intervals: [A_all_box_second_review.md](A_all_box_second_review.md), no wrong bound. The zero-width edit and section 14 there: [A_finite_D_review.md](A_finite_D_review.md) 2, correct for a degree-0 center; its one missing guard is added below |
| `nk_point.py` (first program) | its own certificate at the same D, rerun | [A_all_finite_review.md](A_all_finite_review.md), which calls its bounds *numerical evidence* from one reading; the code has changed since |
| `nk_box_second_point.py` | reads both, the stored Δ and the box records; writes `data/nk_box_second_point.csv` | [A_finite_D_review.md](A_finite_D_review.md) 2 and 6, as it was before the changes below |

**Trusted:** python-flint 0.9.0 with FLINT 3.6.0, the standard error bound of float64 matrix products (numpy 2.5.4 with
Apple Accelerate here) and IEEE arithmetic. The bounds are those of the reviewed notes.

**Changed after the review (2026-12-25), and reviewed since** ([A_finite_D_close_review.md](A_finite_D_close_review.md):
a second bound, solver and distance give every verdict). The review's six gaps are closed by these, each with a control
that exits 1 (section 4). No record of either program was rerun, and `--check` on them gives the same
verdicts.

| change | file | what it does |
|---|---|---|
| change of c | `c_change_89.py` (new), used by `nk_box_second_point.py` | section 2: norms of the stored arrays as upper bounds in arb, the μ-weighted tail, a verified vector, the cone condition for the solution |
| `distance()` | `nk_box_second_point.py` | upper bound in arb at 256 bits from exact fractions, with the slack of `pack()` (relative 2⁻¹⁰⁰, 10⁻⁴⁰ per dropped entry, 10⁻⁴⁸ on ω) added only when an input is packed; the joins are exact fractions. It replaces (1 + 10⁻⁹) and +10⁻²⁴ |
| missing guard | `nk_box_second.py` (one line), `shift_guard_89.py` (new) | `shift_to` refuses a center of degree above 0 and zero width |
| faults that passed | `nk_box_second_point.py --selftest` | made centers with a known distance; six faults, each exits 1 |
| findings of the second review | `nk_box_second_point.py`, `c_change_89.py` | the verdict now needs the cone condition in exact fractions too; the uniqueness radius of the first program is its printed r rounded down; the selftest of the change of c refuses a vector with any one entry halved (`--mutate=strict`, `strict_r`). `--check` gives the same table |
| 1% error of e | `columns_89.py` (new) | the program's columns of dΦ at its e against differences of the fixed-point map at the exact e = 1/(D − 2) |

What the changes do to the printed numbers (`data/nk_box_second_point.csv`, regenerated from the stored records). The
column `norm_c` is now `c_bound`, the sup of |c| over the ball (1.5367, 1.5363, 1.5325, 1.5231 became 1.536706,
1.536317, 1.532498, 1.523104), and `e_norm_c_squared` is `e_c_bound_squared`, equal at the printed digits. The box
distance at D = 300 is 3.156×10⁻²⁴, not 4.156×10⁻²⁴ (the old +10⁻²⁴ is gone). No other cell moved, the distances of the
centers included, and no verdict. The `code_sha256` of the stored box records is the hash of the file before the
one-line guard; no computed value depends on it.

**The join test** is the one `cover` uses: if ‖x̄₁ − x̄₂‖ + r_min(1) ≤ r_max(2), both balls hold the same solution.

| D | centers apart | first program's r | its zero in our ball | our zero in its ball | box center apart |
|---|---|---|---|---|---|
| 100000 | 9.9×10⁻¹² | 7.4×10⁻¹¹ | yes | yes | 2.8×10⁻¹⁶ |
| 10000 | 1.0×10⁻¹¹ | 1.6×10⁻¹⁰ | yes | yes | 2.8×10⁻¹⁶ |
| 1000 | 9.6×10⁻¹⁶ | 1.2×10⁻¹¹ | yes | yes | 2.6×10⁻¹⁶ |
| 300 | 1.0×10⁻¹³ | 4.1×10⁻¹¹ | no (our ball is smaller) | yes | 3.2×10⁻²⁴ |

One direction is enough to make the two solutions equal. The Δ enclosures overlap at all four. The solution of the
certificate over intervals of e (the box) is also the same one at all four.

**Shared by the two programs**, so that an error there passes both: the equations; Newton–Kantorovich in a weighted ℓ¹
algebra with an approximate inverse and Cauchy's estimate for the second derivative; the norm (ρ = 41/1024 was chosen to
match); python-flint; float64 matrix products; `conv.py` for the starting guess; the author (both written by Claude);
and in these runs the machine. The second program was written without reading the first. The join script reads the first
program's output.

## 4. Running it

From `solver/inner_conv`, with the raw-data repository cloned beside the checkout:

```
R=../../../choptuik-large-d-raw
python3 nk_box_second.py centre --amin=1/298 --bmax=1/298 --cdeg=0 --JC=80 --rho=41/1024 --out=e_300.json.gz
python3 nk_box_second.py interval 0 --cut=1 --pd=0 --J=72 --Jw=160 --L=151 --ratio=11/10 --centre=e_300.json.gz --out=box300
python3 nk_point.py $R/I89-macm3/in/v_300.json 300 66 31 --Jc=110 --Mc=61 --M2=121 --rho=41/1024 --save=c_300.json
L=$R/I361-box-lower-macm3
python3 nk_box_second_point.py --run=$R/I89-macm3 --check --box="$R/I361-box-second-macm3/centre.json.gz:$L/box_r0:4,$L/centre_r1.json.gz:$L/box_r1:7,$L/centre_r2b.json.gz:$L/box_r2b:17,$L/centre_r3b.json.gz:$L/box_r3b:4"
```

On an Apple M3, one thread each: a center takes 2 to 4 minutes, a certificate 7 to 9 minutes and 4.8 GB, and the first
program 5 to 23 minutes. **Controls** of the last command, without `--check`. Each exits 1 and fails at all four D:
`--mutate=stored` (stored Δ moved by 10 radii: outside), `--mutate=e` (center at e(1 + 10⁻⁶): no join, with the first
program or the box), `--mutate=overlap` (first program's Δ moved away: the enclosures do not overlap) and
`--mutate=cone` (the norm of c times 3: e m² is above ρ at D = 300 and not at the others, so it exits 1 there).

**New checks** (all from `solver/inner_conv`; each takes a `--mutate` that exits 1):

```
python3 c_change_89.py --selftest                  # four made centers, one largest term each; mutations noyc, noloop, noexp, now, small
python3 c_change_89.py $R/I89-macm3/centre/e_300.json.gz $R/I89-macm3/box/300/interval_0_of_1.json $R/I89-macm3/nkp/c_300.json --planted
python3 nk_box_second_point.py --selftest          # mutations nod, r09, c05, nodb, rmin, now
python3 shift_guard_89.py                          # mutation noguard
python3 columns_89.py 300 $R/I89-macm3/centre/e_300.json.gz $R/I89-macm3/box/300/interval_0_of_1.json   # mutation e101
```

The last takes 8 minutes: the program's columns of dΦ at its e differ from differences at the exact e = 1/298 by 3×10⁻¹⁶
of the column's largest entry (six columns), and with e × 1.01 in `node_fields` by 2×10⁻⁵ to 3×10⁻³. The test fails
above 10⁻⁹. It sees the review's fault N1 (e at the nodes × 1.01). It does not see N2 (b × 0.99 in `consts`), which is
an error in a bound and not in a column; that needs a certificate run.

## 5. What is missing for Corollary C

**Of what #89 asked** ("A certified enclosure of the solution and of Delta at that D, containing our double-double
value, reviewed"). The enclosures of the solution and of Δ exist at D = 300, 1000, 10⁴ and 10⁵ and contain the
double-double value. What the issue still lacks:

1. **A D near 40 to 60.** Nothing on the full equations: the lowest certified D is 279.8 here, and 200 with the first
   program alone ([A_all.md](A_all.md) 6). At D = 50 only the M = 3 truncation is certified
   ([FACTORED_FORM_S.md](../notes/FACTORED_FORM_S.md) 13).
2. **The basin of Theorem B's construction.** That the solution lies in it is not shown.
3. **A review of the first program's code** (`nk_point.py`) at finite D since it changed.
4. **A check of N2** (a 1% error in a bound of e inside `consts`), which only a certificate run sees.

**Beyond a certificate at D = 300.** Items 1 to 7 are the links of [P7_scope.md](../notes/P7_scope.md) 1.

1. **Theorem A(∞):** the selection condition of the inner problem, every harmonic, has one simple zero near ω∞. Open.
2. **Theorem B for these equations** with an explicit n₀. It is *certified* only for the one-harmonic model, which the
   solution certified here does not solve.
3. **n₀ ≤ n at the certified D.** n₀ = e^{62.5} for M = 1, against n = 298 here.
4. **A certified finite-D solution:** this note, at D ≥ 279.8, with the reviews of section 3 and the gaps above.
5. **The solution lies in Theorem B's uniqueness class** at that n. Not started.
6. **Theorem B's solutions form one branch in n.** Not stated.
7. **Braaksma's summability theorem.** Assumed.
8. Corollary C speaks of the solutions computed for D = 8.25 to 67.77. The certified family stops at D = 279.8, so that
   they are on it is *numerical evidence* only. Without Theorem B, the family already gives a certified Δ at D = ∞ (its
   e = 0), and what is missing is the continuation from D = 279.8 down to that range.
9. "Critical" means one growing mode. The count is *certified* at D = ∞, and holds for all D above a bound that has no
   value ([A_all_modes.md](A_all_modes.md)).

## 6. The cone condition over the whole range D ≥ 200 (#89, P10 and P12)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-25. Code `solver/inner_conv/cone_range.py`, data
`data/cone_range.csv` and `data/cone_range_nodes.csv`. The program has no independent review yet.

**Verdict.** For every real e in (0, 1/198], that is every real D ≥ 200, and every solution in the ball of its box (table),
sup |c| ≤ m ≤ 1.5376 and e m² ≤ 0.011661 < ρ = 41/1024 = 0.040039 (ρ/(e m²) ≥ 3.43), and |Y(0, 1)| ≥ 2.719. So the theorem of
[A_all_spacetime.md](A_all_spacetime.md) 5 applies to the whole family D ≥ 200, *conditional* on (H) and (H₂) there. The numbers
are *certified*: each bound is a python-flint ball (0.9.0, FLINT 3.6.0, 100 bits). Trusted: `cone_range.py` and the four rows of
[A_finite_D_review.md](A_finite_D_review.md) 3 (*proved* by hand).

| box | e | D | r (join log) | largest m | largest e m² | least ρ/(e m²) | least \|Y(0, 1)\| | holds up to r = |
|---|---|---|---|---|---|---|---|---|
| 1 | [0, 1/2000] | 2002 to ∞ | 8.26×10⁻¹⁵ | 1.53757 | 1.1789×10⁻³ | 33.96 | 2.7192 | 0.60 |
| 2 | [1/2000, 13/10000] | 771.2 to 2002 | 1.31×10⁻¹⁴ | 1.53590 | 3.0537×10⁻³ | 13.11 | 2.7205 | 0.27 |
| 3 | [13/10000, 21/6250] | 299.6 to 771.2 | 2.71×10⁻¹³ | 1.53450 | 7.8296×10⁻³ | 5.114 | 2.7224 | 0.10 |
| 4 | [21/6250, 1/198] | 200 to 299.6 | 7.11×10⁻¹³ | 1.52558 | 1.16603×10⁻² | 3.434 | 2.7274 | 0.058 |

**Which ball.** Boxes 1 to 3 are the later runs with the radii of their join logs, not the older records `data/nk_box1.json` to
`nk_box3.json` (6.14×10⁻¹³, 3.35×10⁻¹¹, 2.45×10⁻¹²); box 4 is `nk_box4.json`. The program takes 1.01 r (the log prints three
digits). The test holds up to the last column, so a solution of another ball within that distance of these centers is covered
too. The older polynomials were not at hand: that the two runs hold the same solution is not checked here.

**Derivation.** (1) *An interval of e.* Each box is cut into 32 intervals (widths 1.6×10⁻⁵ to 6.4×10⁻⁵), e a ball on each. The rows of
`c_change_89.py` have nonnegative coefficients in e, e₁ = e/(1 − e) and the norms, so a vector verified at the upper end of an
interval holds on all of it. The norms of the center are balls over it, from Y(e) and ω(e) as Chebyshev sums.
(2) *The center's fields*, by `cone_range.py` alone (it does not read the samples' norms n). Φ(E)_p depends on E_q, q < p, only, so
E is the one formal series. c = exp(IE), Z = B(cY), P and E are made power by power in a window of 100 powers and |μ| ≤ 64: a
field is the window plus a bound of the norm of the rest (a product's coefficients outside the window are known and their norms
added; a factor's remainder enters through the norms). With E₀ the midpoint of E, d = ‖Φ(E₀) − E₀‖ (radii, remainders, and the
powers above 100: at most x^−101 times the norm at radius xρ, by the exponential majorant, x from 1.05 to 1.6) and q the
Lipschitz constant of Φ on ‖E − E₀‖ ≤ ε, using ‖B‖ ≤ 1/ρ and ‖I‖ ≤ ρ/2: q = dp(1 + e₁ρ nE) + e₁ρ(nP + 2nE), dp = eρ nZ nc nY/2,
nP = (nY² + eρ nZ²)/2. If q < 1 and d + qε ≤ ε, the center's E is within ε of E₀ (ε ≤ 0.11, q ≤ 0.205 here); nc ≤ ‖c₀‖e^{ρε/2}.
(3) *The change in the ball, with no continuity along a segment* (finding 2 of [A_finite_D_close_review.md](A_finite_D_close_review.md)).
Let ‖ΔY‖ + |Δω| ≤ r and E any point of ‖E − Ē‖ ≤ v_ε. The rows, read as bounds of the fields at (E, x), give ‖Δc‖ ≤ nc expm1(ρ v_ε/2)
< v_a, then ‖ΔZ‖ < v_z, ‖ΔP‖ < v_p, and ‖Φ_x(E) − Ē‖ < v_ε since Φ_x̄(Ē) = Ē. So Φ_x maps that ball into itself, and q at nc + v_a,
nZ + v_z, nE + v_ε, nY + r is below 1 (at most 0.205): Banach gives a fixed point, which is the E of x since the formal E is unique.
Then sup |c| ≤ ‖c‖ ≤ nc + v_a = m. (4) |Y(0, 1)| ≥ |Ȳ(0, 1)| − r, from the ball of Ȳ(0, 1) over the interval.

**e → 0, and which D.** e m² ≤ 2.365 e on every box, so ρ/(e m²) ≥ 0.01694 (D − 2): the margin grows without limit. The theorem claims
nothing at e = 0, so the cases are every real D ≥ 200 and none at D = ∞. For integer D the theorem gives a spacetime of dimension D.
For a real D that is not an integer there is no manifold: the result is a solution of the equations of spherical symmetry
(Hamiltonian, slicing, momentum and wave, [A_all_spacetime.md](A_all_spacetime.md) 1) with n = D − 2 a real parameter, on Ω_ρ,
discretely self-similar, regular at the center, smooth across its past light cone, singular at (0, 0).

**Checks.** `nodes`: at all 190 nodes my ‖c‖ + a is below the samples' n[1] (ratio 0.9988 to 0.99995; theirs is raised for the
neighborhood), and ‖Y‖, ‖Z‖, ‖E‖ too. `single`: my ‖c‖ at D = 10⁵, 10⁴, 1000, 300 is 1.536705695, 1.536317450, 1.532498460, 1.523103535
against section 2's 1.536706, 1.536317, 1.532498, 1.523104. `planted`: the float64 FFT solver of `c_change_89.py` at D = 200 gives
‖c‖ = 1.516985483 against my 1.516985483 (1.9×10⁻¹⁰ above), and at r′ = 10⁶ r every |Δc| is at most 0.07 of my a. The defect of
Y = A(cZ) at 3 points per box is below 6.1×10⁻¹². Controls, each exit 1: `--mutate=cone` (m × 3), `dropsub` (an interval left out), `wrongbox`
(box 3's polynomial for box 4: defect 0.086), `planted --rscale=1e6 --mutate=nochange`, `nodes --mutate=cone`. Shared with the earlier
programs: the equations, ρ, the polynomials, python-flint, the four rows. Not shared: the code that makes the fields and norms.

**How low could it go** (*numerical evidence*). ‖c‖ at the 190 nodes, fitted by a polynomial in e (degrees 2 to 4, double-double least
squares, residual 8×10⁻⁶ to 5×10⁻⁹), meets e‖c‖² = ρ at D = 56.4 to 56.8 (degree 1: 55.4; at e = 0, n = ‖c‖²/ρ = 59.0, D = 61.0). The spread is
over the degree. It is a 3.6-fold extrapolation in e of a bound of sup c (1.2 at D = ∞), and no claim below D = 200.

**Commands**, from `solver/inner_conv`, IN holding each box's `poly.json`, join log and (for `nodes`) samples:
`python3 cone_range.py run --sub=32 --csv=data/cone_range.csv --box=1,0,1/2000,IN/box1/poly.json,IN/box1/join33.log ...` (boxes 2 to 4 as in the
table; 6 minutes on 4 processes), `... nodes --csv=data/cone_range_nodes.csv --box=1,...,IN/box1/samples,33 ...` (K = 41, 61, 55; 12 minutes),
`... fit --csv=data/cone_range_nodes.csv`, `... planted --box=4,... --at=1/200 --rscale=1e6`.
