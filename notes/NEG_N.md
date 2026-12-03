# Form S at negative n = D − 2 (#1107)

Δ(D) is singular on the negative real axis of e = 1/(D − 2), at e ≈ −0.055 to −0.059 (#1098, comment 7230033533; raw
`I1098-mac-sing/` 248393bfe). The data at D > 0 do not fix its type. This note follows the solution there.

Scripts are in [`hp/i1107/`](../hp/i1107/). Raw output is in the raw-data repository's folder `I1107-mac/`. The status
words are AGENTS.md's.

## 1. Is the problem meaningful at n < 0? (step 1)

**Yes, after one change of variable.** `negn_derive.py` checks 1–5 (checked symbolically; each has a `--mutate=N`
control that fails; logs `I1107-mac/step1/`).

- **The equations and the ansatz.** Form S's coefficients are polynomials in n. The self-similar variables
  x = r/(−t), τ = −ln(−t), the gauge c(τ, 1) = 1 and the parity (p, m odd and c, B even under τ → τ + Δ/2) do not
  involve n. So the reduced problem is defined at every n.
- **The coupling carries n** (check 1). For ds² = −α²dt² + a²dr² + r²dΩₙ², the Einstein tensor at D = 3, 4, 5, 6 gives
  form A's a-equation and the momentum constraint exactly when G_ab = 2n T_ab. With those, the self-similar variables
  give form S's slaving equation for B at every n. So form S's field is √n times a field of fixed coupling:
  G_ab = 2n T_ab(φ) = 2 T_ab(√n φ).
- **The continued branch is real in P = √n p** (check 2). In P = √n p, M = √n m, the system is form S with
  q → Q/n = eQ. Its coefficients are rational in e, with no √n. A branch that is analytic in e at e = 0, as Δ's
  convergent 1/n series suggests, is therefore real in (P, M, c, B) on both sides of e = 0. At n < 0 it has
  p² = P²/n < 0. Form S solved with real p at n < 0 would be a different problem, a scalar whose coupling has the
  opposite sign. The solver's control `coupling` solves that one.
- **The leading-order slow solution holds at n → −∞** (check 3, notes/LARGE_D_BASICS.md 3.2). With K(θ) = 2P₁²/n, the
  residuals fall like 1/|n| at fixed K for real P₁ at either sign of n. At n < 0, K < 0. The slow solution needs
  1 + Kx² > 0 on [0, 1]. Where min_θ K reaches −1, c₀ = 1/√(1 + K) diverges and B = 1/a² → 0 at the SSH, so the SSH
  becomes an apparent horizon. That gives a leading-order candidate, e = −1/κ_max with κ_max = 2n max_θ p₁². With
  n⟨p₁²⟩ ≈ 3.87 (LARGE_D_BASICS 3.1) and a nearly sinusoidal p₁, it is about −0.065. It is an estimate, not a
  computation.
- **The centre** (check 4). The exponents are 1 and 1 − n. At n < 0 both modes are bounded, and regularity becomes
  analyticity: the solution must be the exponent-1 branch, continued in n. Form S is invariant under x → −x, p ↔ m,
  so U = p + m is even in x and V = p − m odd. The order-k part of E3 − E4 is −c₀(k − 1 + n)U_k, so U_k carries
  1/(n + k − 1). **The resonances are at n = −1, −3, −5, …**, and two of them, n = −17 (e = −0.0588) and n = −19
  (e = −0.0526), bracket the reported singularity. The recursion at ω = 0 shows 1/(n + 1), 1/(n + 3), 1/(n + 5) and
  1/(n + 7) entering at U₂, U₄, U₆ and U₈. A resonance need not make Δ singular: in the free field the selection's
  connection ratio has no Γ((n + 1)/2), so it is analytic through them (an argument by hand, not a check). The solver
  carries the resonant coefficient as an unknown with its own row (below), so it stays analytic through n = 1 − k.
- **The SSH** (check 5). σ = (n/2 − 1 + g)/(1 − g) holds at every n, and the slow solution has g = K/(1 + K). At
  n < 0 with K > −1, Re σ < 0: the SSH's non-analytic mode is unbounded, and the SSH condition is plain boundedness.
- **The selection moves to the centre.** The fast mode F = x^−n (1 − x²)^{n/2} is unbounded at the centre for n > 0,
  so the centre removes it at once, and it vanishes like u^{n/2} at the SSH, where only analyticity removes it. At
  n < 0 it is the reverse: F vanishes like x^{|n|} at the centre and is unbounded at the SSH. |F| = 1 at x* = 1/√2 for
  either sign. At n < 0 the centre series must therefore run past order 1 − n, and its information must reach x*
  without exciting F, which grows outward like (x²/(1 − x²))^{|n|/2}.

What changes sign at n < 0: n − 1 (in G and in B's source), n/2 (the p–m coupling), the coupling 2n (so p² < 0 on the
continued branch), the centre's second exponent (1 − n > 1) and Re σ.

**A numerical consequence.** At D 30.07 (hp's state `hp/data/modecount_state_D30.0688_M48.npz`) the centre series
converges only to x ≈ 0.35 with all 48 harmonics (hp uses order 414 to reach 0.3), and to about 0.6 with 16. The cause
is the τ-strip of the solution, and the cancellation of harmonic j's terms grows like e^{ωjx/c₀}. From x ≈ 0.35 to x*
the fast mode grows about 7^{|n|/2}: about 7 digits at n = −18 and 21 at n = −50. So step 2 needs double-double
arithmetic for |n| up to about 50.

## 2. Following the branch to n < 0 (steps 2 and 3)

The bars were posted before any n < 0 solve (#1107, comment 7352052112). Logs and CSVs are in `I1107-mac/step2/` and
`I1107-dh610/step2/`.

### 2.1 The solver

`negn_dd.py` solves form S in P = √n p in double-double (multidouble's elementwise kernels, through `ddarr.py`).

- **Matching, no integration.** The centre series (x = 0, the regular branch, order kc) and the horizon series
  (u = 1 − x, order ks) are summed at a dyadic x_m, so that 1 − x_m is exact. The rows are the mismatches of P, M and c
  there, and a phase row.
- **Unknowns:** P₁ (the centre's slope of P), c₀, the horizon's M_h and Δ, on the half grid of θ. At e < 0 the
  resonant coefficient W = x_m^kr U_kr, its term's size at the matching point, is also an unknown, with its own row
  c₀(kr + n − 1)U_kr = RHS_kr scaled by x_m^kr, where kr is the even order nearest 1 − n (section 1, the centre). kr
  switches as n passes an odd integer. With the scale 2^−kr instead, the row reached 4e9 at e = −0.02 and the
  Jacobian's largest singular value 7e12; with x_m^kr its singular values run from 2.8 to 1.9e-7.
- **Inward steps at e < 0.** The series' radii (from the decay of their terms, M 16) are:

  | point | centre | horizon |
  |---|---|---|
  | D 30 | 0.66 | 0.72 |
  | D 67.8 | 0.89 | 0.51 |
  | D 100 | 1.07 | 0.46 |
  | D 173.5 | 1.36 | 0.40 |
  | e = −0.01 (extrapolated state) | 0.47 | 0.73 |
  | e = −0.02 (extrapolated state) | about 0.30 | 0.50–0.57 |

  At e > 0 and D ≥ 68 the series overlap, and x_m = 0.6875. At e < 0 they do not. There the horizon series is summed
  at x_h = 0.6875 and carried inward to x_m by Taylor steps about regular points (order kt in h = x − x_a, from the
  values at x_a, B solved order by order on the grid). At n < 0 the fast mode decays inward, so inward steps are
  stable. At D 30, where both can be summed, the values carried from x_h to x_m by 1 to 4 steps of order 80 differ
  from the horizon series summed at x_m by 7e-30 to 2e-23. The control `--mutate step` flips the sign of the ω term
  in the steps only, and the difference becomes 2e45.
- **The steps' length.** A step of order 80 resolves local rates up to about 12/h. At large |n| the rates are large:
  the coefficients at order 80 imply about 170 per unit x at n = −125 (x 0.22 to 0.69), and the resonant term x^kr
  adds about kr/x near x_m. With 5 steps (h = 0.094) the steps diverge at e = −0.008 (tail 5e39). With 8 to 16 steps
  their values at x_m agree with 40 steps to 2e-30 at e = −0.008 and 1e-30 at e = −0.02 (tails at most 2e-36). The
  runs at e < 0 use x_m = 0.21875 and 12 steps of order 80 (h = 0.039).
- **Parity on the half grid.** P and M are odd under θ → θ + π and c, B even, so the Fourier derivative folds onto the
  first M points as D_o = D₁₁ − D₁₂ (odd fields) or D_e = D₁₁ + D₁₂ (even fields). On the full grid the horizon
  series' operator L_k = ωD + diag((1 − G₀)(k + 1) − n/2) is near-singular on the even subspace, which p never uses,
  and its solves put noise of about 1e-20 into the residual. Folded, the noise is about 6e-27.
- **The Jacobian** is formed by central differences of the dd residual, at a step of 1e-10 of each unknown's scale.

### 2.2 Weak directions and the truncation of P₁

At M 16 and D 30 the Jacobian's singular values run from 5e4 down to 8e-11. The small ones belong to P₁'s high odd
harmonics: 0.29 (j = 3), 3.3e-3 (5), 2e-5 (7), 3.8e-7 (9), 1.8e-8 (11), 1.3e-9 (13), 8e-11 (15). P₁'s high harmonics
barely reach the matching point, so the matching barely fixes them. In continuation, the corrector's second-order
error in the strong components reaches the weak ones with gain 1/s_weak, and the branch wanders.

The truncation holds P₁ to its odd harmonics j ≤ jP: P₁ = B a, with B the orthonormal half-grid basis √(2/M)(cos jθ, sin
jθ), and the P rows are projected, Bᵀ(P_c − P_h). The unknown space is fixed, so the truncated problem's branch is
analytic in e like the full one's. It differs from the full problem by P₁'s dropped harmonics, which at D 30 are 1.4e-3
(j = 9), 2.6e-4 (11), 4.7e-5 (13) and 9.2e-6 (15). The runs use jP 11. At D 30.0688 and M 16 (Newton from hp's state), Δ
differs from hp's M 48 value 1.96426787626108146 by −5.2e-9 at jP 7, +2.5e-10 at jP 9 and −1.2e-11 at jP 11
(`I1107-mac/step2/validation_D30_jP.csv`). These are differences from one reference, not error bars.

### 2.3 Continuation

`negn_cont.py` follows F(z, e) = 0 by pseudo-arclength (Keller 1977), with e scaled by ES = 0.01 in the arclength.

- **Tangent:** the bordered system [F_z F_e; t_prev] t = (0, 1), solved in double-double. An f64 null vector carries an
  error of ε s_max/s_min along the weak directions (6% at M 16 untruncated).
- **Predictor:** the polynomial in s through the last four points. The tangent predictor's residual grows like 65 ds²
  here, from the branch's curvature.
- **Corrector**, in two phases. First, chord steps in the strong singular subspace of the Jacobian at the predictor
  (s ≥ 1e-6 s_max), with the weak directions held. Then full steps, with the Jacobian refreshed when a step cuts max|F|
  by less than 10×. The point of least max|F| from either phase is kept, and the step is accepted only when that is at
  most 1e4 × tol.
- **At e > 0 the corrector fails** at ds about 0.05 (max|F| stalls near 3e-4; the cause is not known). So the
  e > 0 points come instead from fixed-e Newton solves started from
  hp's stored states at D 67.8 to 173.5 (`negn_march.py hp`), and the jump to e < 0 is a polynomial in e through them.
- **Folds:** when e reverses, the march restarts two points before the reversal with ds/8.
- **kr:** at e < 0, before each step, the resonant order kr is switched when the next point's nearest even order to
  1 − n differs (at even n, halfway between resonances).
- **classify:** at the finest level, a fold when e(s) reverses (e\* from a quartic in s, α from the points on the first
  side), a pole when |Δ| grows (e\* from 1/Δ linear in e), and otherwise "other".

### 2.4 Checks before n < 0

- **Planted fold and pole** (bars 1–2): Bratu's u″ + λeᵘ = 0 (fold at λ\* = 3.513830719125161) and u″ + μu = 1 (simple
  pole at μ = π²), Chebyshev N 24, run through the same drivers and classify, on both paths: arclength throughout,
  and the fixed-e march with its turn (2.5). At 87554a0d (`I1107-dh610/step2/planted3.csv`):

  | problem | path | e\* error | α |
  |---|---|---|---|
  | Bratu | arclength | 3.8e-8 | 0.488 |
  | Bratu | fixed e | 9.1e-14 | 0.4998 |
  | pole | arclength | 0 | −1.000 |
  | pole | fixed e | 1.4e-13 | −1.000 |

  Each FAILs under the other's criteria, as it must. Between 88a6fad4 and db99e165 the pole FAILED its own criteria
  on the arclength path: the corrector refreshed its Jacobian at the residual floor, the step control shrank ds, and
  the run stalled near |Δ| 1e6. The corrector now stops at the floor without a refresh.
- **D 30** (bar 3): above.
- **Along e > 0** (bar 3b): `negn_poscheck.py` compares each march point's Δ with hp's `delta_all.csv` interpolated
  in e, where the interpolation's own error is below 1e-11 (e ≥ 0.014). Its control shifts every Δ by 1e-8 and must
  FAIL. On the fixed-e solves at D 67.8 to 173.5 the largest difference is 4.9e-11 at jP 11 and 3.4e-11 at jP 9 (bar
  1e-9, PASS; `I1107-dh610/step2/bar3b_hp16j*.csv`). These differences are the truncation of M and P₁ against hp's
  M ≥ 48, not error bars.

### 2.5 The march at e < 0

- **The jump.** The e > 0 states are fitted by a polynomial in e and extrapolated to the first n < 0 point. The
  spread between degrees 5 and 6 is 1e-2 in the state at e = −0.02, where Newton's first step left the residual's
  domain, and 9e-4 at e = −0.008 (2e-5 in Δ). The jump goes to e = −0.008. Newton halves a step that fails, up to 6
  times.
- **Fixed-e steps** (`negn_march.py fix`, `negn_cont.fixed_march`). Each point is a Newton solve at fixed e, from the
  cubic in e through the last four points; W is read off the centre series. A solve is accepted when max|F| ≤ facc
  and Δ is within 1e-3 (1 + |Δ|) of the predictor's; otherwise Δe halves. The second test keeps the march from
  stepping across a pole. The march stops at e_stop, when Δe falls below 1e-6 (a fold or a singularity within reach),
  or when |Δ| exceeds 1e3.
- **The turn.** After a stop at Δe < 1e-6 the arclength driver restarts six points back and turns a fold. The verdict
  (`classify_fixed`) is the turn's fold if e reverses there, and otherwise a pole or "other" from the march's and the
  turn's points together. A pole's e\* is the root of a quadratic fit of 1/Δ in e.

### 2.6 The first n < 0 point

At e = −1/124 (n = −124) every variant converges, to max|F| ≤ 1.2e-26 (6.2e-24 at x_m 0.3125), but Δ
depends on the variant (`I1107-mac/step3/diag124/`). #1098's series gives 1.556794379553021 there, with a band of
3e-13 from its coefficient ranges. The solves lie between 1.9e-6 below it and 4.3e-5 above it: jP 11 at x_m 0.21875,
−2.0e-7 and −2.7e-7 from two starts; x_m 0.1875, −8.6e-7; jP 9, −1.9e-6; M 20, −1.4e-6; x_m 0.3125, +4.3e-5. The same
run on dh610 and on the Mac differs by 2e-11.

Amendment 3 read the first four as distinct roots of a family about 2e-6 wide, because the residual on the straight
line between the two jP 11 roots is a parabola (1.2e-14 at the midpoint). That reading was wrong: they are points of a
curved family at least 1e-3 wide in Δ (2.7), and the parabola is the family's curvature.

A solve at an odd n is worse: at n = 1 − kr the fast mode x^kr is analytic, the resonance row reads 0 = 0, and the M
directions of W go weak. The jump to e = −0.008 (n = −125) gave Δ 4.7e-5 from the series. Every solve keeps n at least
0.1 from an odd integer.

### 2.7 At n < 0 the roots form a family, and Δ is free on it

The probes (`I1107-mac/step3/diag124/probe/`, tables in that folder's README) at the n = −124 root and at the jP 11
march's point at n = −72.3:
- nP of the Jacobian's singular values (12 for jP 11, 10 for jP 9) sit at the difference formula's floor: they move
  with the difference step, 4e-15 at 1e-10 and at most 2e-16 at 1e-8. The other M − nP stay at 1e-5 (n = −124) to
  4e-4 (n = −72).
- Along the floor's right vectors max|F(z + εv)| grows as κε² (κ = 1e-3 to 2e-2), not as sε. The vectors lie in M_h
  and the P₁ coefficients, with Δ components up to 0.47.
- A displacement of ε up to 1e-3 along such a vector, re-solved in the strong subspace, returns max|F| to 1e-27–1e-29
  with Δ moved by exactly ε v_Δ. The control, a strong vector, returns Δ to 1e-21.

So in double-double the roots form a family of nP dimensions, and Δ is free on it. The reading: per matched harmonic of
P, the centre's exclusion of x^(1−n), subdominant at the centre when n < 0, no longer reaches x_m. The free marches'
departure from the series (8.5e-6, 6.0e-5, 2.0e-4, 5.4e-4 at n = −110, −97, −84, −72; jP 9 within 2.4e-5 of jP 11) is
motion along the family set by their predictor. Their points say nothing about Δ, and amendment 3's prediction that
they would return to the series failed.

The family is crossed with Δ pinned (`negn_pin.py`, amendment 4). Δ is held at #1098's series, an input, so nothing in
this stretch is a result about Δ. The other unknowns are solved by chord steps without Δ's column. At each point
rD = |(1 − U_s U_sᵀ) J_Δ|, the part of Δ's column outside the strong range of the others at the converged state,
measures Δ's visibility; Δ is visible when rD ≥ 1e-12. A pilot on the Mac (`I1107-mac/step3/pinpilot/`) gave, for the
e > 0 solve at D 125 pinned 1e-8 off its Δ, rD 1.0e-5, max|F| 7.0e-14 and a free Newton step of exactly −1.000e-8 in
Δ. For the n = −72 state pinned 1e-4 off, max|F| fell to 2.7e-29 (the family), but rD read at the predicted start,
off the family, was 1e-7: the null directions are null only on the family, so rD is read at the converged state.

The first pinned run (dh610, code 9f1092b7, `I1107-dh610/step3/pin/`) had the rD bar's controls right. The e > 0 solve
read rD 1.0e-5 and was visible; the n = −72.3 family state pinned 1e-4 off read rD 3.6e-16 and was not. jP 11's first
pinned point, n = −61.2, reached max|F| 4.0e-24 (amendment 4 predicted at most 1e-24 there). Its second, n = −52.9,
stopped at max|F| 1.2e-19 while rD stayed at 4.2e-16, the difference Jacobian's floor: the residual sees a selection
that rD cannot resolve. jP 9 did not leave n = −72.3. Its linear predictor ran through two free-march states that drift
along the family (Δ − series +1.9e-4 at n = −84.2 and +5.2e-4 at −72.3), and its start at n = −66.3 had max|F| 0.027.

The bar is therefore on Δ's gain measured from the residual itself (amendment 5, code f764382a): the pinned solve is
repeated at Δ ± 1e-8 with the converged weak coordinates held, and rDF = max|F(Δ+δ) − F(Δ−δ)|/(2δ). Its resolution is
the residual's floor over δ, about 1e-18. Δ is visible at rDF ≥ 1e-12, and points are accepted at max|F| ≤ 1e-10. Each
march starts from one state, so that its first predictor carries no drift along the family.

The chord's cut for strong directions moved from τ = 1e-9 to 4e-6 (amendment 6). At a start off the family, the
family directions of J without Δ's column lie at 8e-9 to 9e-7 of s_max, and the next group from 2e-5. A cut of 1e-9
counts the family directions as strong, and the chord's steps are of order max|F|/1e-8. On the family they lie at
≤ 5e-17, so any cut in the gap gives the same converged points: rDF at n = −61.2 is 1.4e-19 at both cuts.

**The pinned stretch left the horizon series' reach.** jP 11's pinned march (`pin16j11/pinc.csv`) crossed the rDF bar at
n = −39.76, but its states are roots of the ks-200 truncation only (`tails_j11.txt`, `ksdep_j11.txt`). The horizon
series' tail at x_h (its last terms) is 1e-39 and 2e-35 at the free states at n = −84.2 and −72.3, and on the pinned
stretch 2.4e-14, 1.9e-10, 3.1e-7, 2.8e-4 and 9.5e-3 at n = −61.2, −52.9, −46.7, −41.8 and −39.76, in step with max|F|
(4.0e-24 to 1.3e-13) and rDF (1.4e-19 to 5.6e-10). Re-evaluated at ks 260 and 320, with no new solve, max|F| is 7.9e-17
at n = −61.2, 1.1e-9 at −46.7 and 6.3e-5 at −39.76, while the free state at −72.3 keeps 2.7e-27. Setting Δ to the
series moved the state along the family to members whose horizon series barely converges at x_h (radius about 0.32
against 1 − x_h = 0.3125); jP 9's free march drifted the same way without a pin (tail 1.3e-7 at n = −72.3,
`tails_j9.txt`). So the rise of rDF and max|F| measured the truncation, not the centre's selection, and the free
solves from those states failed (the free Newton's first full step went through s = 2.2e-17; starts extrapolated past
e = −0.026 overflow the horizon series). Every solve at n < 0 now needs a bar on the horizon tail and a re-evaluation
at a larger ks.

### 2.8 The ratio test on the series

`negn_ratio.py` reads the singularity's place e* and exponent α off #1098's series by the ratio test of Domb and
Sykes[^ds]: for a leading singularity (1 − e/e*)^α, a_k/a_(k−1) = (1/e*)(1 − (1 + α)/k) + O(1/k²), and a straight line
in 1/k through consecutive ratios gives e* and α per pair. On the planted series (1 + e/0.055)^α it returns e* and α to
1e-6 for α = 1/2 and α = −1, and the planted fold judged as a pole fails (exit 1).

On the series (`I1107-mac/step3/ratio/`) the pairs k = 8 to 13 give e* from −0.0543 to −0.0547 and α from 0.52 to
0.57: a fold (α = 1/2) near e* ≈ −0.0545. This is a spread over the pairs and over the coefficients' ranges, not an
error bar, and the coefficients' ranges are large from k = 11 on (1% of a_11 to 31% of a_13). It is the prediction the
march past the visible point tests: a turn of the branch at e* in about [−0.0555, −0.0543], with Δ − Δ* ∝ (e − e*)^½
on its approach.

### 2.9 The centre side in quad-double

In double-double the selection cannot be read at x_m. Whatever the matching point, the centre side's rounding where its
series is summed, about 1e-32, projects onto x^(1−n). Carried outward it grows like the selection itself, so the
resolution of the excluded amplitude stays at 1e-32/x_m^(1−n). Moving the matching point outward helps only if the
centre side is summed and carried in a higher precision.

`negn_qd.py` (amendment 12) does this. The centre series (kc 260) is summed at x_c = 0.21875 and carried outward to x_m2
= 0.453125 by six Taylor steps of order 100, in quad-double (`qdarr.py`, the arithmetic of Hida, Li and Bailey[^hlb]).
The horizon side stays in double-double: summed at x_h and carried inward to x_m2. The quad-double code is negn_dd.py's
own centre and step code, executed a second time with qdarr as its array module, so the equations have one source.
- **The selection's size at x_m2.** x_m2^(1−n) is 2.7e-20 at n = −55.9 and 6.4e-26 at n = −72.3, against 2.8e-38 and
  4.3e-49 at x_m.
- **The centre side's rounding.** About 1e-62 at x_c, it grows by (x_m2/x_c)^(1−n) to 1e-44 and 1.5e-39 at x_m2.
- **Cost.** One residual takes 14.6 s on dh610, against about 3.5 s in double-double.
- **The family states are not roots of this problem.** At the free march's family states the residual is 1.8e-3
  (n = −72.3) and 2.2e-3 (n = −55.9), against 2.7e-27 in double-double.
- **Their centre solutions are singular near x 0.5.** Carried outward, their terms decay slowly at the last step: the
  tail at order 100 is 1.2e-38. The bar on the steps' tail is therefore 1e-30, against the matching floor of about
  1e-27, not the arithmetic's 1e-62.

negn_dd's Newton accepts a first full step that raises max|F|. At n < 0 that step goes through the floor directions,
and it is how the double-double march wanders along the family. The mixed solves take only steps that lower max|F|.
A fresh Jacobian's step is halved until one does, and the march keeps its Jacobian across points (`Chord`).

The arithmetic against mpmath at 90 digits (check C1) has a worst relative error of 9.2e-62, including a cancellation of
1e-20 followed by a product. Its control, every result rounded to double-double, gives 3.6e-30 and fails
(`I1107-mac/step3/qd/c1*.txt`).

The outward steps (check C2) agree with the centre series summed at x_m2 directly to 2.9e-63 at D = 67.8, and six steps
agree with twelve to 8.3e-40 at n = −55.9 and 3.0e-40 at n = −72.3. The control flips ω's sign in the quad-double steps
only and fails with a non-finite difference (`I1107-mac/step3/qd/c2*.txt`). Its first run passed, because the NaNs it
made dropped out of Python's max; the check now fails on any non-finite value.

At e > 0 the mixed solver reproduces the stored double-double roots (check C3, x_m2 = x_h = 0.6875, twelve outward
steps). At D = 100 it reaches max|F| 4.9e-28 with Δ within 7.3e-21 of the stored root's, and at D = 67.8 it reaches
4.5e-26 and 4.9e-19 (bars 1e-22 and 1e-18; `I1107-dh610/step3/qd/c3_*.log`). The control, ω's sign flipped in the
quad-double steps, fails at the start with a non-finite residual.

W, the resonance unknown, must be scaled at the matching point. Scaled at x_c, as the double-double states store it
(8e-29 at n = −72.3), its Jacobian step of 1e-10 grew by (x_m2/x_c)^kr out to x_m2, 2.5e23 at kr = 74, and overflowed
the outward steps. The single-column test (`negn_qd.py cols`) found the W columns non-finite at n = −72.3 and −55.9 and
every other block finite (`I1107-dh610/step3/qd/cols/`). Since 5b25f4fb, W = x_m2^kr U_kr, and stored states are
converted on load.

With W scaled so, C5 failed from both double-double starts (`I1107-dh610/step3/qd/`, amendments 13 and 14).
- **n = −72.3.** Fresh Jacobians cut max|F| from 1.8e-3 to 2.2e-7. After that no damped step lowered it, and Δ
  stalled 9.0e-4 above the series.
- **n = −55.9.** Four Jacobians took max|F| only from 2.2e-3 to 1.7e-3.

Two things were found:
- **The c0 block's Jacobian columns are truncation-limited.** Their error falls 100× for each 10× smaller step, 2.2e-7
  at a relative step of 1e-8. The other blocks are rounding-limited, at a residual noise of about 5e-24. A step of
  1e-11 for that block (`--jstep_c0`) brings its error to about 7e-13, but the stall remained.
- **Δ sits in the weakest directions.** At the stalled state Δ makes up much of the Jacobian's four weakest directions
  (s/s_max 1e-17 to 1e-16). Along them the linear model asks for 3e-4 to 2e-2, while the residual lies almost entirely
  in the strong subspace.

The homotopy in x_m2 does not remove this: raising the matching point changes how strongly the selection shows, not
how far along the family the root is. The family is curved, so the full step along it raises the strong rows at second
order even when it is right. Since 7159e935, such a step is followed by chord corrections in the strong subspace before
it is judged (`--soc`), checked on a planted curved problem (`chordtest --nonlinear`). With these corrections C5 still
failed from both starts (amendment 14, `c5s_*.log`): the full steps, 6.3e-2 at n = −72.3 and 0.12 at n = −55.9, raised
max|F| after four corrections, and so did every damped step.

Amendment 15 starts C5 where the selection is larger. The double-double family, with Δ pinned to #1098's series
(`negn_pin.py`), is followed from n = −55.9 to n = −39.2 at ks 320 (`I1107-dh610/step3/pin320/`). C5's bar there is
3 × (the series' last term + its coefficient band) (`series_err.py`), 1.3e-6 at n = −39.3 and 3.5e-7 at n = −43.6,
since a bar below the series' own error cannot be met by a correct root. The earlier ends lie 5e-4 to 2e-3 from the
series, 400× and more above these bars.
- **The pinned seeds' floor rises toward n = −40.** Their max|F| in double-double is 9.5e-23 at n = −55.9, 1.7e-18 at
  −48.9, 5.0e-16 at −43.6 and 6.4e-14 at −39.3.
- **That floor sets the seeds' mixed residual.** Grown by (x_m2/x_c)^(1−n), 1.3e14 at n = −43.6 and 5.5e12 at −39.3,
  it gives 0.063 and 0.36, against 0.0485 and 0.257 measured. The prediction registered beforehand, near the selection's
  size 8e-15, assumed a floor at rounding level.
- **The horizon series converges more slowly toward n = −40.** At ks 320 and x_h = 0.6875 its tail is 2.2e-37 at
  n = −55.9, 3.6e-17 at −43.6 and 1.1e-9 at −39.3. At x_h = 0.734375 it is 1.3e-39 and 3.4e-32 at the last two
  (`I1107-mac/step3/qd/xh/`). Six outward steps leave tails of 5.0e-28 and 4.4e-24 there, ten leave 1.1e-42 and 8.5e-38.

C5 failed from both seeds: no fraction of the first Newton step down to 1/64 lowered max|F|. The step is right but far
too long (`step_probe.py`, `I1107-mac/step3/qd/probe/`).
- **The linear model holds only near the start.** Along the step max|F| falls as the model says up to a fraction of
  1e-9 at n = −39.3 and 1e-4 at −43.6. Above that it rises, at n = −39.3 as the square of the fraction.
- **The residual lies in the weakly determined directions.** Those with s ≥ 1e-10 s_max remove 45% of it at n = −39.3
  and none at −43.6. The step that removes 98.5% and 99.6% moves M_h by 99% and 31% of its size and Δ by 7.7% and 4.8%.

So a seed pinned to the series sits as far from the selected root, along the family, as the double-double family states
did. C5's ends are in `hp/i1107/negn_c5.csv` and the probe in `negn_probe.csv`.

The raw-data CSVs this note cites (raw 6bbcc81e) are also in `hp/i1107/data/`, each named by its raw path with `/` as
`_` (for example `I1107-dh610_step3_pin320_pin.csv`). The graphs' scripts (`plot_c5.py`, `plot_march_qd.py`,
`plot_pin.py`) stay on `wip/i1107-negn`.

[^ds]: C. Domb and M. F. Sykes, Proc. R. Soc. A 240, 214 (1957), doi:10.1098/rspa.1957.0078.
[^hlb]: Y. Hida, X. S. Li and D. H. Bailey, Algorithms for quad-double precision floating point arithmetic, Proc. 15th
    IEEE Symposium on Computer Arithmetic (ARITH-15, 2001), pp. 155–162, doi:10.1109/ARITH.2001.930115.
