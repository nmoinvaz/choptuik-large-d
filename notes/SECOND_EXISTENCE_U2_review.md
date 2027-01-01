# SECOND_EXISTENCE_U2_review: an independent review of the bound b = 1.5356×10⁴ of the chain u2 (#1326)

Branch wip/i1326-u2rev. The note under review is [SECOND_EXISTENCE_PROOF_STEPS.md](SECOND_EXISTENCE_PROOF_STEPS.md),
section 7.2 (and 7.1 for the ray reading, 9 for the rounding). Times are UTC, read from `date -u`. Started 2027-01-01
17:37. The reviewer had not worked on this proof before. Program: `solver/rt/u2_review.py`; table:
`solver/rt/data/u2_review_six.csv` (six parts); logs and the 560-part table: the raw-data repository, folder
`I1326-u2rev-dh370`.

## 1. Verdict

b = 1.5356×10⁴ (part 506, chain u2) is reproduced, and I found no error in it. Each value of the chain is at or above
the exact value of the same scheme in ball arithmetic. The scheme itself is above the true operator norm, about 5.8×10²
(the largest lower bound over the recorded windows is 573.67). Two planted errors are caught. Three remarks need a
sentence in the note; none is a gap in the inequality chain. The closing test value differs from the one in the task
(section 7).

| step | verdict | status |
|---|---|---|
| 1. the variation u = δβ − (β/χ)δχ obeys (su)′ = −2cu − sβδW | correct | *checked symbolically* (sympy), *numerical evidence* (finite differences) |
| 2. the chain u2 with true signs is DN | correct | *numerical evidence* (3.3×10⁻¹² on three states); the symbolic identity is `exb_identity.py`'s |
| 3. every operation of the majorant is a sum, a product or a Volterra solve of nonnegative numbers | correct | read, and *checked* by the monotone links in every part |
| 4. each profile bounds the whole set (ellipse ξE, x up to 1, the time of the part) | correct | `Shells.bound` read; *proved* from its inequalities given the library guarantees of section 6 |
| 5. the partition of cone_tail.run (1823 cells) is valid | correct | any partition is valid; the sandwich 4.2% to 4.4% between the halved and doubled partition is *numerical evidence* of the looseness |
| 6. transfer from ξE to E_η_m, the ray reading | needs a sentence | see 5.3; *conditional* in the note, and the sentence below makes it *proved* from the chain |
| 7. rounding of one evaluation, margin 3.04×10⁻¹¹ against 10⁻⁹ | correct, with the assumptions of section 6 listed | *proved* given them; the recorded floats are also checked directly |
| 8. b is only the value at the stored orbit's profiles | needs a sentence | see 5.4 |

## 2. My derivation of u, written before reading section 7.2

From the equations of sections 3 and 5: χ′ = (W − 2ĉ)χ with χ(0) = 1, and with B = sβ, B′ = χ − 2ĉB with B(0) = 0 (β(0)
= 1). Vary at fixed s. With δĉ, δW the variations of ĉ and W:

```math
\delta\chi' = (\delta W - 2\delta\hat c)\chi + (W - 2\hat c)\delta\chi, \qquad
\delta B' = \delta\chi - 2\delta\hat c\,B - 2\hat c\,\delta B .
```

Put U = δB − B δχ/χ, that is U = su with u = δβ − (β/χ)δχ. Then

```math
U' = \delta\chi - 2\delta\hat c B - 2\hat c\,\delta B - B'\frac{\delta\chi}{\chi} - B\Big(\frac{\delta\chi}{\chi}\Big)'
= -2\hat c\,U - B\,\delta W ,
```

because B′ = χ − 2ĉB gives B′δχ/χ = δχ − 2ĉB δχ/χ, and (δχ/χ)′ = δW − 2δĉ. So

```math
(su)' = -2c\,u - s\beta\,\delta W, \qquad u(0) = 0, \qquad c = s\hat c .
```

The δĉ terms and the δχ terms cancel. With a′/a = ĉ the integrated form is s a² u = −∫₀ˢ t a² β δW dt, a Volterra solve
V(0, −sβδW, −2c). I compared this with the note only after writing it: it is the same equation.

Places where a sign, a factor or a boundary value enters:

| place | what |
|---|---|
| source | sign − and the factor s: −sβδW, not −βδW |
| damping | −2c with c = sĉ, not −2ĉ; it is the same 2 as in B′ = χ − 2ĉB |
| u(0) = 0 | from β(0) = χ(0) = 1 for every state; a variation of the center value would add a term |
| regularity at 0 | the homogeneous solution ∝ 1/(s a²) is excluded; this is what makes the equation a Volterra integral from 0 |
| δĉ | cancels exactly; only δW sources u |
| δF | F = Ψ²β/χ, so δF = 2(Ψβ/χ)δΨ + (Ψ²/χ)u; the δβ and δχ terms combine into u with no leftover |
| δβ | u + β Ib with Ib = δχ/χ = I(δW − 2δĉ); the sign of the 2δĉ is the one place where the majorant loses its cancellation |

`u2_review.py derive` checks the residual of U′ + 2ĉU + Bδ W symbolically (0) and the equation numerically against the
finite-difference variation of the nonlinear ODEs on a smooth orbit state (2.4×10⁻⁸ against 10⁻⁵). Its control
`--mutate=sign` turns the source's sign: the residual is −2B w and the exit is 1.

## 3. The true chain is DN

`u2_review.py dn` writes the chain once more, with the true signs (sg = −1), with coefficient functions of my own from
`cone_core.cone_funcs`, and applies it to nodal data of the orbit `s2_n100_h2.npz` at three states. The difference to
the Jacobian `Cone.DN` is 3.2×10⁻¹³, 3.3×10⁻¹², 8.7×10⁻¹³. With the sign of u's source turned it is 1.2×10⁻², 9.1×10⁻¹
and 5.2×10⁻². Since each sign marker sg of the majorant must sit on exactly the terms that are negative in the true
chain, this check also confirms the markers. A term with the wrong marker would make the majorant smaller than the true
bound somewhere: the check would see it as an error of the true chain.

## 4. Steps 3 and 5: the majorant and its cells

Every operation is a sum, a product, a prefix average A_k f = s^−(k+1)∫₀ˢ t^k f, a prefix integral I, or V(k, f, g) = y
with y = A_k[f + g y], all with nonnegative arguments (the profiles are nonnegative step functions, sg = +1). Such
operators are monotone and preserve nondecreasing step functions, by the Picard iteration, so the value at the right end
of a cell bounds the cell. The program asserts that every link is nondecreasing over the cells in each part (true in all
560). Each cell takes the profile of the next set outward (the smallest k/40 ≥ x); the weights are integrals over the
cell, computed exactly in the balls.

Partitions: any partition of [0, 1] gives a valid bound, a finer one a smaller bound. The base partition is the one of
`cone_tail.run`. Halving it (each cell in 4) gives −2.668% at part 506 and −2.606% at part 531; taking every second cell
gives +4.416% and +4.224%. The chain's bound is therefore not the limit of a fine partition, and the certified b is
up to 2.7% above that limit at this resolution. It is valid as it is.

## 5. Steps 4, 6 and 8: what the profiles bound

### 5.1 The profiles are bounds on sets, not values on the real axis

`cone_defect.Shells.bound` (read, lines about 567–593): the maximum principle puts the supremum of each function on ξE
on the boundary; the boundary is sampled at 1200 angles of the upper half (conjugate symmetry), and between samples
|f(s) − f(b)| ≤ ρ sup|f′| with ρ = x̂ cosh η π/(2·1200) and |f′| ≤ Σ|c′_n| cosh(nη_ξ) with the hull cosh. Time enters through
the part's midpoint ± half its length times sup|∂f/∂u| = Σ k|c_k| (hull). The remainder r of the polynomial is added.
The midpoints are evaluated in double precision with a relative error 4(N+K+8)u on Σ|c||T_n| plus R = Σ rad, and then
raised by 10⁻⁹, about four orders above the double error. I found no place where a value on the real axis stands for a
bound on the ellipse. A profile taken 1% too small is caught: `balls --mutate=low` (PboX × 0.99, exit 1) and `low:Psi`
(exit 1), because the certified profile must exceed the float orbit's at every name, set and part (the smallest ratio is
1.000631). That check is a sanity check with a margin of 6×10⁻⁴: a profile 0.05% too small would pass it.

### 5.2 Ellipse, cells and the last cell

The bound is b = max(nq, nw) at the last cell (x = 1) with P ≡ (1, 1), the bound for input of size 1 on ξE with ξ = 1
(the set E of η = 0.22).

### 5.3 The ray reading (step 6): needs a sentence

The note (7.2) says that the bound for the operator from sup on E_η_m to sup on E_η_m "reads the derivation of Lemma 2
and 3 as pointwise along rays, which is *conditional* on that reading and is not separately checked". It can be stated
as a consequence of the chain: each link is either a product at the point z, or an integral along the segment [0, z]
(A_k, I, V all integrate t ↦ f(tz) for t ∈ [0, 1]), and the chain contains no derivative (β′, Ψ′, Z′ are replaced by the
equations). So DN v(z) depends on v only through v|[0, z], and the chain above is the operator on analytic v. For z in
the convex set E_η_m (η_m ≤ 0.2164 < 0.22, 0 inside), the segment [0, z] lies in E_η_m ⊂ E, and tz ∈ tE ⊂ xE for t ≤ x:
the majorant at cell x uses profiles of the set ξE with ξ ≥ x, which contains these points. Hence

```math
|DN\,v(z)| \le \bar B(1) \quad\text{for}\quad |v| \le 1 \text{ on } [0, z],\ z \in E_{\eta_m} .
```

This is a *proved* statement once the chain's equality with DN on analytic functions is taken from `exb_identity.py`
(*checked symbolically*) and `dn` above (*numerical evidence*). Suggest replacing "conditional" by this sentence.

### 5.4 Step 8: the profiles are those of x̄ on its parts

The profiles are those of the stored polynomial orbit x̄ and a part of time T/560 (the part's time enters through
sup|∂f/∂u|). b bounds DN(x̄), as does the note; the note itself says of x̄_tt: "It is the value along the stored orbit,
not over the tube". If K₂ or the step 6 argument uses DN at points of the tube, it needs either this b plus a Lipschitz
term from D²N, or the profiles of the tube. I did not find out how K₂ takes the tube; this is not a defect of b.

## 6. Ball arithmetic and rounding

### 6.1 The second program (`u2_review.py balls`)

It shares no code with `exb_split.py`, `cone_tail.py` or `exb_identity.py`. It reads the profile of the certificate,
forms the cells of the run from the exact float grid (`eta0` of `cone_tail.schedule`, a scalar that only sets the cell
widths), inflates the profiles by 1 + 10⁻⁶, and evaluates the chain of section 1 in python-flint balls at 200 bits:
exact weights, the Volterra step solved with the implicit formula y_i = (S_{i−1} + w_i f_i)/(X_i − w_i g_i), the upper
end of each ball taken. Its links, like the recorded ones, are multiplied by 1 + 10⁻⁹ at each recorded link (the UP
factor).

| check | result |
|---|---|
| 560 parts × 15 links: recorded / exact upper value − 1 | from 9.9999×10⁻¹⁰ to 1.0000×10⁻⁹ |
| every recorded link above the exact value | yes, 8400 of 8400 |
| b exact at part 506 / recorded | 1.535603×10⁴ / 1.535603×10⁴ |
| part 531 (the old chain's part) | 1.477564×10⁴ for the chain u2 |
| largest Volterra ab = w g / X | 0.138 at part 506 (the cumprod recursion needs < 0.5) |
| true norm of nq, largest lower bound over the recorded windows | 573.67 (below all b) |
| halved / doubled partition at part 506 | 1.4946×10⁴ (−2.668%) / 1.6034×10⁴ (+4.416%) |
| the true N_q at part 506's window | 246.0; b is 62 times that, 26 times the global 580 |

The six parts asked (506, 531, 341, 0, 250, 559) are in `data/u2_review_six.csv` (columns part, link, exact_upper,
recorded, recorded_over_exact_minus_1); the 560-part table is in the raw folder. Gaps: the links of all parts sit on the
10⁻⁹ the code puts on them, with a spread of 10⁻¹³, so the recorded floats are 10⁻⁹ above the exact values of the
scheme, and the rounding of the run is below 10⁻¹³ of that.

Planted errors (each exit 1): `balls --mutate=sign` (the source of u with its sign turned: the exact b falls to
1.0584×10⁴ and the recorded links differ from the exact ones by −2.37 to +3.70 in relative terms, so the link comparison
and the monotonicity check fire), `--mutate=low` and `--mutate=low:Psi` (a profile × 0.99: the
certificate-against-float-orbit check fires, and so does the link comparison, with gaps up to 5.7×10⁻⁴ in place of
10⁻⁹). `derive --mutate=sign` and `dn --mutate=sign` fire too (sections 2 and 3).

### 6.2 What `exb_round.py` assumes about the library

`exb_round.py` runs `exgaps_round.py` with the chain u2 in place of `cone_tail.terms`. Its part A tracks a bound e of
the relative error of every value of one evaluation, from the rules for nonnegative operands (u = 2⁻⁵³): product e₁ + e₂
+ e₁e₂ + u, quotient (1+e₁)(1+u)/(1−e₂) − 1, sum max(e₁, e₂) + u, prefix sums of i terms max e + γ_i, 1 − ab with ab <
½. The assumed errors of the weights (2u, 5u, 12u) and powers (2u, 4u, 6u) of the cells are constants of the file.
Result: 3.04×10⁻¹¹ against 10⁻⁹. `exb_round.py` exits 0; `--mutate=up` and `--mutate=exact32` exit 1. My `sens` command
runs the same part A with my own chain and the assumed errors times a factor F:

| F | bound e of one evaluation | exit |
|---|---|---|
| 1 | 3.04×10⁻¹¹ | 0 |
| 1000 | 2.19×10⁻⁸ | 1 |

(More rows in section 6.3.)

The assumptions, and whether each is proved:

| assumption | proved? | what I measured |
|---|---|---|
| +, −, ×, ÷ are correctly rounded IEEE float64, with no fused multiply-add | by the IEEE standard and numpy's ufuncs; not proved for every build | equal to a left-to-right loop for 5000 random terms |
| `np.cumsum` and `np.cumprod` add left to right (the tracked error of a prefix is γ_i) | no, a property of the numpy build | bit for bit equal to the loop (`round`) |
| the weights and powers of the cells have the assumed errors | no, measured on the actual grid against exact values of the same float dl | weights 0.0u, 1.8u, 3.1u (assumed 2u, 5u, 12u); powers 1.0u, 2.8u, 3.4u (assumed 2u, 4u, 6u) |
| numpy's `x*x` and `x**3` | no | at most 1.00u and 1.00u on 50000 random x in (0, 1) |
| exp, expm1, log1p, cosh, log, sqrt only set the partition and the scalars of `run` | yes, the scalars each carry a margin ≥ 10⁻¹⁴ | largest relative error 1.11×10⁻¹⁶ (expm1) |
| the hardware and the SIMD path | no | AVX2 baseline, no AVX-512 on this machine: numpy's pow takes the libm path here, not SVML |

None of the files of the chain (`cone_tail.py`, `exb_split.py`, `exgaps_round.py`, `exb_round.py`) mentions multidouble,
double-double, a fused product or 80-bit floats: **nothing like multidouble's fast double-double product constant (30.9
against 21 in units of 2⁻¹⁰⁶) is used here.** The constants that play the same role are the assumed W_ERR and P_ERR
above, and they are checked on the real grid, not only assumed. The margin is large: the bound needs the assumed errors
to be wrong by a factor between 40 and 50 (section 6.3) before the limit 10⁻⁹ is reached.

The recorded floats do not depend on these assumptions for the numbers of this certificate: `balls` shows directly that
each recorded float is above the exact value of the scheme with a gap of 10⁻⁹, so any library error below 10⁻⁹ is
covered. It depends on the library of the machine that ran `balls`, because `balls` does not rerun the float code: it
checks its output. A rerun of `cone_tail.run` on another build is covered only by the argument above, with the table of
assumptions.

### 6.3 Sensitivity rows

| F | bound e of one evaluation (`u2_review.py sens --factor F`) | limit 0.99 (UP − 1) − 2u | exit |
|---|---|---|---|
| 1 | 3.04×10⁻¹¹ | 9.9×10⁻¹⁰ | 0 |
| 40 | 8.83×10⁻¹⁰ | 9.9×10⁻¹⁰ | 0 |
| 50 | 1.10×10⁻⁹ | 9.9×10⁻¹⁰ | 1 |
| 1000 | 2.19×10⁻⁸ | 9.9×10⁻¹⁰ | 1 |

The assumed errors of the weights and powers could each be between 40 and 50 times larger before part A fails. The
measured ones are below the assumed ones (section 6.2).

## 7. Discrepancies and observations

- The task and relations.csv R228 say the closing test 4 S² K₂ ε is 0.36 with the chain u2 at 280 groups, and 3.5 with
  the older b. The table of 7.2 (`exb_close.py`) gives K₂ total 8.85×10¹¹ against K₂ allowed 3.20×10¹² (allowed/total
  3.62), so 1/3.62 = 0.276 if the test is linear in K₂, and 1/0.37 = 2.7 for the old b (line 22 of the note says 2.71).
  I did not find where 0.36 and 3.5 come from (perhaps another S or ε). All four values agree that u2 is below 1 and the
  old b is above 1.
- L, ρ and S of `exist2_ball.csv` are float64 (`cone_ball` on E_η*, not an enclosure, and not on E_η_m): the closing
  test is *numerical evidence* beyond b, as the note says.
- The bound b is 26 times the global true norm and 62 times the true value at its own window. The loss is the absolute
  value in the parts of the chain that keep no cancellation (the note's finding 3); the chain u2 removes the one in dF.
  I did not look for a further one.
- The recorded b at part 506 is attained at the last cell by nq; at part 531, where the old chain peaks, the u2 value is
  1.4776×10⁴.

## 8. Commands

| command | exit | decisive line |
|---|---|---|
| `u2_review.py derive` | 0 | residual 0; 2.4e-08 |
| `u2_review.py derive --mutate=sign` | 1 | residual −2*B(s)*w(s) |
| `u2_review.py dn ORBIT` | 0 | 3.2e-13, 3.3e-12, 8.7e-13 |
| `u2_review.py dn ORBIT --mutate=sign` | 1 | 1.2e-02, 9.1e-01, 5.2e-02 |
| `u2_review.py balls --parts all --procs 3` | 0 | 560 parts x 15 links, 1.0000e-09, b 1.535603e+04 (part 506) |
| `u2_review.py balls --parts 506 --mutate=sign` / `low` / `low:Psi` | 1 / 1 / 1 | |
| `u2_review.py round` | 0 | PASS round |
| `u2_review.py round --mutate=pow` | 1 | x^3 error 53.4u above the assumed 6u |
| `exb_round.py` | 0 | 3.04e-11 |
| `exb_round.py --mutate=up` / `exact32` | 1 / 1 | |
| `u2_review.py sens --factor F` | 0 at 1 and 40, 1 at 50 and 1000 | 3.04e-11; 8.83e-10; 1.10e-09; 2.19e-08 |
