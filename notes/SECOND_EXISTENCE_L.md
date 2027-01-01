# SECOND_EXISTENCE_L: an enclosure of L on the ellipse of the output (#1326)

Branch wip/i1326-lcert. Program: `solver/rt/l_cert.py`. Logs, per-group tables and the forecast: the raw-data
repository, folder `I1326-lcert-dh370` (record: `r4/`). Times are UTC, read from `date -u`; started 2027-01-01 18:53.
The note is written for a reviewer who has not seen the work. "The review of K₂" is
`notes/SECOND_EXISTENCE_K2_review.md` on branch wip/i1326-k2rev. The proof it serves is
[SECOND_EXISTENCE_PROOF_STEPS.md](SECOND_EXISTENCE_PROOF_STEPS.md), sections 5 and 7; the review of b is
[SECOND_EXISTENCE_U2_review.md](SECOND_EXISTENCE_U2_review.md).

## 1. Verdict

For each of the 280 groups, the program closes the tube test of section 5 of the proof steps with the certified
profiles, at ball radius ρ = 10⁻⁷, and gives an upper bound L of the norm of D_xΦ_t from sup on E_η\* (the data) to sup
on E_η_m (the output). The largest is L = 7.970×10³ (group 261) at 80 steps per part. With the closing constants of the
proof steps (S = 5.199×10⁵), 4 S² K₂ ε = 0.4999. *Certified* up to the float64 margin of section 8 of the proof steps
and the assumed facts of section 3; it is *conditional* on F1 (the profile of 1/χ), which is not certified.

| item | value |
|---|---|
| largest L, 280 groups, ρ = 10⁻⁷, 80 steps per part | 7.970×10³ (group 261); smallest 3.659×10² (group 135) |
| largest L of the float run `cone_ball` (`data/exist2_ball.csv`) | 6.569×10³; the enclosure is 1.213 times it |
| L extrapolated on E_η_m in the review of K₂ | 6.569×10³ × 1.0699 = 7.028×10³; the enclosure is 13.4% above |
| 4 S² K₂ ε at S = 5.199×10⁵ | 0.4999 (0.5771 at 10 steps, 0.5305 at 20, 0.5097 at 40) |
| S at which the product is 1, L fixed | 7.353×10⁵ |
| L at which the product is 1, S fixed | 1.594×10⁴ (2.0 times the enclosure) |
| 140 groups, ρ = 10⁻⁷, 10 steps | largest L 7.144×10⁴ (group 130), product 5.031: does not close the test |
| ρ of the float run, 3.162×10⁻⁶, 40 steps | 47 of 280 groups do not close (0 to 17 and 251 to 279) |
| planted errors (section 5) | each exits 1; the correct run exits 0 |

Three things differ from what the float run suggested:

1. The certified profiles are above the float orbit's by 1.0006 to 105 times, by name (`r4/c_inputs.log`: 1.09 for Ψ,
   3.5 for sΨ, 2.1 for P2oX, 16 for c, 105 for bPcZ). With them the tube of the float run (ρ = 3.162×10⁻⁶) is
   too wide: group 274 has r₂/(2 rec) = 1.377 at 10 steps. The test needs only ρ ≥ 2Sε = 3.9×10⁻¹⁹ (section 2), so ρ was
   lowered to 10⁻⁷. The cost is the term 2L/ρ of K₂, 13% of it (table 6.2).
2. The largest L is at group 261, not 274. Group 274 has L = 6.818×10³ at 80 steps.
3. At 140 groups the test fails (5.03; 2.12 with float profiles in the review of K₂).

## 2. What is proved

Fix a group g (two parts of the 560, so 280 groups), the certified profile bounds p of the coefficients of DN(x̄) on the
sets ξE_η_a (η_a = 0.22; section 3, A2), a radius ρ, and η\* = 0.215. Let E_η(t) be the ellipse that grows linearly in
the time of the group from E_η\* to E_η_m, with η_m = η\* + δ and δ = 6.637×10⁻⁴ (280 groups) or 1.327×10⁻³ (140),
the values of the closing test (A7).

**Claim C(g).** Let rec_j be the profiles of the differences of all cone functions in step j of the comparison flow
started at ρ (every profile of the chain of `cone_ball.differences`, and the profiles q, W of the flow itself), and
let r₂,j be the same for the flow with every coefficient profile raised by 2 rec_j as in (T1) of the proof steps.
Then C(g) holds if in every step j and on every cell of every key, r₂,j < 2 rec_j, and 2 rec_j(χ) sup|1/χ| < 1/2.
If C(g) holds, the proof of section 5 (continuity in t, Lemma 3 for each linearization) gives, for every z with
‖z − x̄_g‖ in the norm ℓ¹_η\* at most ρ and every t in the group,

```math
\| D_x\Phi_t(z) \|_{\ell^1_{\eta^*} \to \sup_{E_{\eta(t)}}} \le L_g = \frac{1}{\rho}\max_{j,\,\text{cells}} r_{2,j}(q, W),
```

and E_η(t) ⊂ E_η_m. So L_g bounds the derivative on the ball from the data norm to sup on E_η_m, for every t of the
group. Schwarz's lemma then gives ‖DΦ(z) − DΦ(x̄)‖ ≤ (2L/ρ)‖z − x̄‖.

What the program certifies is C(g), in float64 with upward rounding, for a partition of ξ that is carried with the
transport. It does not prove Lemma 3, Lemma 21's continuity argument, the profile bounds or the constants of the
closing test. Those are the facts of section 3.

**Why ρ can be lowered.** The ball of the closing test has radius r = 2Sε = 3.9×10⁻¹⁹ (280 groups) or 1.8×10⁻¹⁸ (140),
and the proof needs ρ ≥ r (the review of K₂). Nothing else in 4 S² K₂ ε depends on ρ except the term 2L/ρ of K₂. The
`table` command refuses a ρ below r.

**Time-dependent rec.** The proof of section 5 compares r₂(t, ξ) with 2 rec(t, ξ). The program records rec_j in every
step of the first run, on that step's cells, and compares the second run with it on the same cells. The cells of step j
depend only on the step size, the ellipse η\* and j (section 4), not on the data or the coefficients, so no resampling
is needed. Each rec_j is computed from the enclosure Q of the step (an upper bound of the flow throughout the step), so
it bounds the differences at every time in the step.

## 3. Assumed facts

| name | fact | used for | status |
|---|---|---|---|
| A1 | Lemma 3 of the proof steps: the comparison flow with B̄ bounds the profile of the linearized equation; the Volterra difference bounds B4(c); Hernanz's Lemma 21 and the continuity argument of section 5 with t-dependent rec | the meaning of C(g) | *proved* by hand in the proof steps (section 4 and 5); not rechecked here |
| A2 | the certified profiles `prof_{a..e}.npz` of `cone_defect.py verify --profiles` (23 names, 40 shells, 560 parts) bound the coefficients on ξE_η_a, and so on every smaller ellipse; the program multiplies them by 1 + 10⁻⁶ | every link | *certified* by that run, with the caveat of section 8 of the proof steps on `Shells.bound`; sha256 printed by `inputs` and `run` |
| A3 | ‖f‖_sup,E_η\* ≤ ‖f‖_ℓ¹_η\*, so data of size ρ in ℓ¹ is data of profile ρ on ξE_η\* | the start of the flow | *proved*: the sup norm of a power series on the ellipse is at most its ℓ¹ norm with the weights of η\* |
| A4 | the ellipse reading: a profile on the sets ξE_η(t) follows the flow with the transport of `cone_tail`, and E_η(t) may grow linearly from η\* to η_m if the growth rate is below `rate_below` over η in [η\*, η_m], a lower bound in balls | L on E_η_m, not on E_η\* | as `schedule` of `cone_tail`: *certified* up to float64 for the rate; for the carried grid the reading is *proved* by hand below, given φ ≤ 1 (review of L, 3.1 and 3.3) |
| A5 | the Volterra links, the cells and the maximum principle of `cone_tail.Bbar` (the same class as in the review of b) | the flow | *certified* up to the float64 margin, as the review of b found |
| A6 | rounding: every evaluation of a link is multiplied by UP = 1 + 10⁻⁹. The bound on its relative error is 3.04×10⁻¹¹ for the chain u2 in the review of b, and not recomputed for the chain of differences and `raise_c` | all of it | *numerical evidence* for the links that the review of b did not cover; the op count and the measured error are below |
| F1 | sup\|1/χ\| on ξE_η_a is at most 1.1 × the float profile of 1/χ of `cone_majorant.py` (`ichi`, (1 + 10⁻⁶) inflated). 1/χ is not among the 23 certified profiles. It enters the raised profiles PboX, P2oX, P2boX2 (products with 1/χ) and the condition 2 rec(χ) sup\|1/χ\| < 1/2 | the raise | **not certified**; section 6.3 gives the sensitivity |
| A7 | S, ε, c_D, c_conv, b = 1.5356×10⁴, X₂ and δ of the closing test are those of section 7 of the proof steps and of the review of K₂ (`SOL` in the program) | the closing product | as in those notes; not recomputed |

Four facts that the review of L ([SECOND_EXISTENCE_L_review.md](SECOND_EXISTENCE_L_review.md)) proved or measured and
this note did not say:

- **Read point (A4).** Let μ be the gauge of E_η_k and φ the least number with w(E_η_(k+1)) ⊂ φ E_η_k, for w(z) = 1 +
  λ(z − 1). Then μ(w(ξz′)) ≤ a + (φ − a) ξ for z′ in E_η_(k+1), with a = (1 − λ) g₁(η\*). Reason: w is affine, so w(ξz′)
  = (1 − ξ) w(0) + ξ w(z′), the gauge is convex, and g₁ falls in η. A cell of the carried grid is then read at a point
  not above the old right end iff (1 − φ)(1 − dl′) ≥ 0, so φ ≤ 1 is all it needs. The exact φ leaves 1 − φ = 2.2×10⁻⁷ at
  80 steps, 12% of the growth that g₁ allows.
- **Volterra prefactor (A5).** Taking ξ^−(p+1) at the right end of a cell is legal although the prefactor alone falls.
  Reason: F(ξ) = ξ^−(p+1) ∫₀^ξ t^p f is nondecreasing for f ≥ 0 nondecreasing, since F′ = ξ⁻¹ (f(ξ) − the mean of f
  under the weight (p+1) t^p ξ^−(p+1)) and that mean is at most f(ξ).
- **Windows (gluing).** The profile files end their windows at parts 292, 416, 472, 516 and 560 (`first`, `last` of
  `prof_a..e.npz` are 0/73, 73/104, 104/118, 118/129 and 129/140 in units of 4 parts). Reason: a group is parts 2g and
  2g + 1 and every end is even, so no group contains a boundary of two windows.
- **Rounding (A6).** UP is applied once to the output of B̄ and of each difference, so it covers the whole chain, whose
  longest path has 8 passes (dΨ 1, dĉh 2, dχ 1, db 2, and dZ or dM 2), not one link. Each pass is a cumulative sum or
  product of n nonnegative terms, relative error at most n u with u = 2⁻⁵³, and n = 14742 cells at 80 steps (1845 at
  10). Then 8 n u = 1.3×10⁻¹¹ ≤ UP − 1 = 10⁻⁹. It leaves out the gain of the Volterra solves (the products ∏ 1/(1 − ab)
  amplify a relative error in g by the sum of the ab), so it is not a proof. The measured error is `l_review.py round`:
  B̄ and the 14 links of `chain` on float64 and on longdouble (u 2048 times smaller), 4 sampled steps of each group: the
  largest relative difference is 1.27×10⁻¹³ (group 261), 1.31×10⁻¹³ (260) and 1.32×10⁻¹³ (146), 7.6×10³ times below UP −
  1. The control (float32 inputs) gives 4.9×10⁻⁵ and exits 1. `raise_c` is not in that test. *Numerical evidence*, not a
  proof.

F1 is the weakest fact. The closing test passes for any factor on the float profile up to at least 3, and fails at 5
(section 6.3), so the margin on the factor 1.1 is at least 2.7. A reviewer who wants F1 certified needs a profile bound
of 1/χ from the same run that made the 23 profiles.

## 4. The program

`solver/rt/l_cert.py`, built on `cone_tail.Bbar` (links, Volterra solves, rounding), `cone_tail.schedule`'s rate check
and the certified profiles. Commands: `inputs`, `ichi`, `run`, `table`, `selftest`.

1. **Grid.** As in `cone_tail.run`: ε = (1 − e^(−h)) g₁ (1 + 10⁻¹⁴) with g₁ = 1/(SC + H cosh η\*), at the smallest
   ellipse of the group as `cone_tail.run` does at its η₀; cells of ratio 1/(1 − ε) from 10⁻⁷ to 1, 40 per e-fold; h =
   T/(560 per) with `per` steps per part. Each step multiplies the cell widths by fac = (1 + 10⁻¹⁴)/(1 − ε) and drops
   cells that reach 1. `cone_tail.run` also adds a cell every 40 steps; the program adds none, since any partition of ξ
   is valid.
2. **Step.** `b0 = B̄(nx(P))`; a trial enclosure Q = (P + h b0)(1 + 10⁻³) is iterated up to 60 times with
   Q ≥ (P + h B̄(nx(Q))) UP; then P = max-accumulate((e^(−h) P + h b0 + ½h² B̄(nx(bQ))) UP). The profiles start at ρ on
   every cell for q and W.
3. **Run 1** records rec_j = the differences of all cone functions computed by `chain` from nx(Q), times UP. **Run 2**
   starts again, raises the coefficient profiles of the part with `raise_c` by 2 rec_j, and takes r₂,j the same way. The
   products with 1/χ are raised as sums of nonnegative terms (the difference of the product of the profiles of Ψ, β and
   1/χ, with 1/χ raised by 2 ic² · 2 rec(χ)), so no cancellation enters. The group passes if r₂,j < 2 rec_j on every
   cell and every key, and ic · 2 rec(χ) < 1/2.
4. **Output.** L_g = max of the profiles of run 2 over all steps and cells, divided by ρ. `table` gives the L of every
   group, the largest, r₂/(2 rec) and the closing product with S as a parameter (`--S`).
5. **Ellipse.** `ellipse` checks in balls at 80 bits that the growth δ/τ (1 + 10⁻¹²) is below `rate_below(η\*, η\* + δ)`
   with τ = T/280, and that the claimed output ellipse is not smaller than η\* + δ.

`selftest` compares `chain` and `raise_c` with `cone_ball.differences` and `raise_by` (the float run's code, which the
results of `data/exist2_ball.csv` came from) on random data of three parts: relative difference 6.7×10⁻¹⁶. They share
the formulas, not the code. The independent check of the links is `inputs` (section 5): the links with data 1 of the
plain chain against the values that `exb_split.py` recorded in the review of b, which shares no code with this file.

## 5. Checks and planted errors

All from `r4/controls.sh`, exit code and decisive line in `r4/controls.txt`.

| check | exit | decisive line |
|---|---|---|
| `inputs` (560 parts, 14 links, certified against float orbit profile) | 0 | recorded / computed − 1 is 1.0000×10⁻⁹ for every link; certified / float profile from 1.000631 to 105.07 |
| `inputs --mutate=prof99` (PboX ×0.99) | 1 | a certified profile lies below the float orbit's; dF differs by 2.96×10⁻⁶ |
| `inputs --mutate=prof99:Z`, `prof99:bh` | 1 each | nq differs by 1.14×10⁻⁴ and 1.18×10⁻⁶ |
| `inputs --mutate=volsign` (g of the second link negative) | 1 | a Volterra link has a negative source or coefficient |
| `run --mutate=volsign` | 1 | the same, 3 of 3 groups |
| `run --mutate=smallell` (output on E_η\*, not E_η_m) | 1 | the output is on the ellipse of η 0.215000, the closing test needs 0.215664 |
| `run --mutate=once` (r₂ < rec, not 2 rec) | 1 | 3 of 3 groups do not close |
| `run` on groups 274, 20, 100 | 0 | PASS |
| `selftest`; `selftest --mutate=swap` | 0; 1 | 6.66×10⁻¹⁶; 9.16×10³ |

The three planted errors that were asked for are caught as follows.

- *A profile 1% too small* by `inputs`: the links computed from it differ from the recorded ones by 10⁻⁶ to 10⁻⁴,
  against 10⁻⁹ expected, and the profile falls below the float orbit's. `run` itself cannot see it; it prints the sha256
  of the profile files, which `inputs` prints too, so the two runs are tied to the same files.
- *The smaller output ellipse* by `ellipse`.
- *A Volterra link with the wrong sign* by `Links.volterra`, which asserts the hypothesis of the maximum principle
  (nonnegative source and coefficient).

A planted error that is not caught: dropping the 1/χ term from the raise (F1 set to 0) lowers L by 1.7% (group 274) and
1.5% (group 261), and the test still passes. That is a sensitivity (section 6.3), and the reason F1 must be certified,
not a control.

## 6. Results

### 6.1 Steps per part

The carried grid converges from above, as the review of K₂ found for the float run: L falls as the steps get smaller
and every value is valid. Cost grows as the square of the steps (more cells and more steps).

| steps per part | largest L (group 261) | L, group 274 | 4 S² K₂ ε | mean seconds per group |
|---|---|---|---|---|
| 10 | 9.201×10³ | 7.853×10³ | 0.5771 | 0.27 |
| 20 | 8.458×10³ | 7.228×10³ | 0.5305 | 0.80 |
| 40 | 8.127×10³ | 6.950×10³ | 0.5097 | 3.2 |
| 80 | 7.970×10³ | 6.818×10³ | 0.4999 | 19.5 |

Every group closes at every step count; the largest r₂/(2 rec) is 0.5214 (10 steps) to 0.5183 (80 steps). The
table of L per group is `r4/l280_per80_table.csv` (and `_per10`, `_per20`, `_per40`). Samples at 40 steps: group 0
5.919×10³, group 100 4.364×10², group 200 7.999×10², group 279 6.259×10³; the five largest are groups 261, 260, 263, 259
and 262 (8.085×10³ to 8.127×10³).

### 6.2 The terms of K₂ at 80 steps

| term | value | share |
|---|---|---|
| 2L/ρ | 1.594×10¹¹ | 13% |
| 2 c_T L, c_T = c_D + b c_conv = 6.708×10⁷ | 1.069×10¹² | 87% |
| X₂ | 2.292×10⁴ | 0 |
| K₂ | 1.229×10¹² | |

### 6.3 Sensitivities

| run | largest L | product | note |
|---|---|---|---|
| ρ = 10⁻⁶, 10 steps | 1.092×10⁴ | 0.6049 | all 280 close |
| ρ = 10⁻⁷, 10 steps | 9.201×10³ | 0.5771 | |
| ρ = 3.162×10⁻⁶, 40 steps | — | — | 47 groups do not close |
| F1 factor 2.5, 10 steps | 1.112×10⁴ | 0.6974 | all 280 close |

F1 on groups 274 and 261 at 10 steps (L of 274, L of 261, largest r₂/(2 rec) of the two):

| factor on the float profile of 1/χ | L (274) | L (261) | r₂/(2 rec) | closes |
|---|---|---|---|---|
| 0 | 7.682×10³ | 9.024×10³ | 0.5002 | yes |
| 1 | 7.811×10³ | 9.158×10³ | 0.5159 | yes |
| 2.5 | 9.720×10³ | 1.112×10⁴ | 0.7561 | yes |
| 3 | 1.130×10⁴ | 1.273×10⁴ | 0.9611 | yes |
| 5 | 2.899×10⁴ | 3.036×10⁴ | 3.508 | no |
| 10 | 9.303×10⁵ | 8.273×10⁵ | 202.6 | no |

The default factor is 1.1. The profile of 1/χ from the float run runs from 1.00004 to 1.113.

## 7. Forecast, scored

Written 2027-01-01 18:59 UTC, before any run (`forecast.md` in the raw folder), with an addendum before the sensitivity
runs.

| forecast | outcome |
|---|---|
| L of group 274 about 6.3×10³ (6.0 to 7.0×10³), the worst group | 7.853×10³ at 10 steps, 6.818×10³ at 80; the worst group is 261 (wrong) |
| enclosure / float carried L about 1.01 | 1.2 to 1.3 (wrong: the certified profiles are larger than the float ones) |
| the test closes at ρ = 3.162×10⁻⁶ | fails at group 274 (ratio 1.377) and at 47 groups at 40 steps (wrong) |
| r₂/(2 rec) at most 0.55 | 0.5214 at ρ = 10⁻⁷ (right) |
| product 0.36 to 0.37 | 0.4999 to 0.5771 (wrong) |
| all planted errors exit 1 | right, after `smallell` was made to compare the claim with the need |
| per 20 and 40 lower L by 5% and 10% | −8.1% and −11.7% (close) |
| 1/χ at 2.5 times closes with L +30% | closes, +20.8% |
| 140 groups do not close | product 5.03, L 7.14×10⁴ (right; the size of L, forecast 2.5×10⁴, was wrong) |
| the run takes 3 s per group, about 5 min for all | 0.27 s per group at 10 steps; 19.5 s at 80 steps, 16 min for 280 groups (wrong: cost is quadratic in steps) |

I forecast L from the float run. The certified profiles are larger than the float ones by factors up to 105, which I
had not estimated.

## 8. Not done, and where to attack

1. F1 is not certified (section 3). The largest factor that closes is above 3 against 1.1 used.
2. No second implementation of the flow. The links are checked against `exb_split.py`'s records, the differences against
   `cone_ball`'s code, but the carried-grid scheme, the enclosure iteration and the raise are mine alone. A reviewer
   should rerun `controls.sh` and then read `flow` and `raise_c`.
3. Rounding: float64 with UP = 1 + 10⁻⁹ after every link, not ball arithmetic (A6). The chain of differences has 14
   more links than the chain u2. Its error is measured against longdouble at three groups (section 3), not bounded.
4. The constants S, ε, c_D, c_conv, b, X₂, δ are taken from the notes (A7). The product at S plus its rounding margin is
   about 16 times the one at S in float64 in the review of K₂ (5.761 against 0.3603). With L from this note that puts it
   far above 1; S is not enclosed here.
5. The D²N part of the change of x̄_tt over the ball and the continuation by δT past the last group (the review of K₂,
   5) are not covered.
6. ρ was chosen by hand from two values (10⁻⁷ and 10⁻⁶). The product is 0.577 at 10⁻⁷ and 0.605 at 10⁻⁶; no search.
7. The 140-group case does not close (5.03).
8. The runs at 10, 20, 40 and 80 steps are all valid; the smallest is quoted. The record runs used commit fd55cf9ba; the
   later commits add `selftest` and the terms in `table` and change no line of `run` or `inputs`.

## 9. Remarks on the other notes

- Section 5 of the proof steps names ρ = 3.2×10⁻⁶ with L = 6.6×10³ at 280 groups, from the float run. With the certified
  profiles that ρ does not close (section 1 above). The closing test needs ρ ≥ 3.9×10⁻¹⁹ only.
- `cone_ball.raise_by` estimates sup|1/χ| from ratios of the certified profiles, which is a heuristic (it gives 1 where
  Ψβ = 0). The program uses the separate float profile (F1).
