# SECOND_EXISTENCE_CHI: a certified profile of 1/χ, and L with it (#1326)

Branch wip/i1326-chicert, from the tip of wip/i1326-lcert. Programs: `solver/rt/cone_defect.py` (option `--ichi`) and
`solver/rt/l_cert.py` (commands `ichicert`, `profdiff`, `diag`). Logs, per-group tables and the forecast: the raw-data
repository, folder `I1326-chicert-dh370` (record: `r1/` for the profile run, `r2/` for the L runs). Times are UTC, read
from `date -u`; started 2027-01-01 19:38. The note is written for a reviewer who has not seen the work. The note on L is
[SECOND_EXISTENCE_L.md](SECOND_EXISTENCE_L.md) (branch wip/i1326-lcert); the proof it serves is
[SECOND_EXISTENCE_PROOF_STEPS.md](SECOND_EXISTENCE_PROOF_STEPS.md).

## 1. Verdict

The profile of 1/χ is certified on the same sets and parts as the other 23 profiles: on ξE for 40 shells ξ, in 560
parts of time, with ball arithmetic for the candidate and the defect, and the float64 evaluation of `Shells.bound` with
its proved margin. Fact F1 of the note on L (1/χ is at most 1.1 times the float profile) is replaced by this profile,
which is at most 1.0187 times the float one. With it, L is enclosed again for all 280 groups at ρ = 10⁻⁷:
largest L = 7.944×10³ (group 261) at 80 steps per part, and 4 S² K₂ ε = 0.4983 at S = 5.199×10⁵ (0.4999 with F1). The
test closes at every step count. At ρ = 3×10⁻⁷ (the best of the scan at 10 steps) the product is 0.4669 at 80
steps, with L = 8.149×10³. *Certified* up to the float64 margin and the assumed facts of section 3; no longer
*conditional* on F1.

| item | value |
|---|---|
| certified 1/χ over the float orbit's | 1.000307 to 1.018667, median 1.005504 (560 parts × 40 shells) |
| certified 1/χ | 1.000347 to 1.129338 (float 1.000039 to 1.112993) |
| least product with the certified χ profile | 1.010307 (must be at least 1) |
| the bound of the ray integral alone, exp(ξ s̄ sup\|κ\|) | 1.0060 to 1984.2: median 17.09 times, largest 1835.7 times the certified profile |
| largest L, ρ = 10⁻⁷, 80 steps | 7.944×10³ (group 261); smallest 3.657×10² (group 135) |
| 4 S² K₂ ε at S = 5.199×10⁵ | 0.4983 at 80 steps (0.5748 at 10, 0.5286 at 20, 0.5080 at 40) |
| S at which the product is 1, L fixed | 7.365×10⁵ |
| ρ = 3.162×10⁻⁶, 40 steps | 24 groups do not close (0 to 7, 264 to 279), r₂/(2 rec) from 1.0013 to 1.0644 |
| best ρ at 10 steps | 3×10⁻⁷ (0.5418); at 80 steps: 0.4669 (L 8.149×10³, group 261) |
| planted errors (section 5) | each exits 1; the correct runs exit 0 |

Three things differ from the forecast:

1. The certified profile is 0.3% to 0.4% below the F1 run in L, not 1%. The factor 1.1 was a loose bound of a small
   quantity: L moves little with 1/χ (section 6.3).
2. Of the 47 groups that failed at ρ = 3.162×10⁻⁶ with F1, 24 fail with the certified profile (section 6.2).
3. The profile run took 91 minutes of wall time, not 25 to 30.

## 2. What is proved

**The inequality.** Let κ = W − 2ĉ, the exponent of χ on the ray (W = 2E and ĉ are the functions of
the cone of the proof steps, section 2). χ obeys χ′ = κχ with χ(0) = 1, so on the segment [0, s]

```math
\chi(s) = \exp \int_0^s \kappa, \qquad \frac{1}{\chi(s)} = \exp\Big( -\int_0^s \kappa \Big) .
```

χ is an exponential, so it has no zero, and a bound of the integral of the real part of κ from below gives |1/χ| from
above: |1/χ(s)| = exp(−Re ∫₀ˢ κ). The crude bound is exp(|s| sup|κ|) on the segment. It is from 1.006 to 1984 at the
shells of the program, and 17 to 1836 times the certified profile, because ∫κ cancels. So the program does what it does
for the other profiles: it proves a polynomial candidate Ξ good, and bounds 1/χ by Ξ plus its defect.

**Where the complex arguments enter.** The profiles bound the coefficients on ξE, where E is a complex ellipse
and s runs over complex numbers.

1. The ray [0, s] of a complex s ∈ ξE lies in ξE, since the ellipse is convex and contains 0 (s̄ = 1.0657935 is the
   supremum of |s| on E, from `sbar_up`). So the integral of κ along it is the integral of the analytic function κ on
   ξE, and Lemma 1 (a) of the proof (D4, section 4: the growth of Γ and 1/Γ from the defects of the candidates) holds on
   the complex set.
2. The defect of Ξ is measured on E by the norm of `Enc` (the enclosure of the coefficients in balls), which bounds
   the sup on E of the analytic function.
3. `Shells.bound` evaluates |Σ c_n T_n| at 1200 complex points of the boundary of ξE, for the polynomial in the
   space variable. By the maximum principle the boundary is enough, with the Lipschitz margin between the points.
   The time variable is real: each window has four parts, u ∈ [0, 1]; a part is covered by its midpoint and the supremum
   of |∂f/∂u| over the part, plus the slack 10⁻⁹.

**Claim.** Let Ξ be the candidate `ichi` of `check_window`, dΞ = 1 − ∫κ·Ξ − Ξ its defect on E (ball arithmetic), and G
a number with G ≥ ‖Γ‖‖1/Γ‖ from `growth()` (the fixed point inequality f(G) < G, ball arithmetic, proved for M =
exp(2 s̄‖κ‖) by the crude bound). Then

```math
\Big\| \frac{1}{\chi} - \Xi \Big\| \le \| d\Xi \| \big( 1 + \bar s \|\kappa\| G \big)
```

on E, and so |1/χ| ≤ Ξ.widen(‖dΞ‖(1 + s̄‖κ‖G)) on E, which is the object `info["ichi"]` that `check_window` already
uses for the products PboX = bP·(1/χ), P2oX and P2boX2 of the other profiles. The new program evaluates its profile with
`Shells.bound` on every shell and part. The bound on E is used for every ξ, which is conservative (ξE ⊂ E).

What `cone_defect.py verify --ichi` certifies is this enclosure for the 140 windows, with the bar 10⁻²⁶ of the window
residuals. The closing error of the stored orbit is at most 1.01×10⁻³⁰ and the jumps between windows are none
(`r1/e.log`).

## 3. Assumed facts

| name | fact | used for | status |
|---|---|---|---|
| B1 | Lemma 1 (a): growth of Γ and 1/Γ from the defects of candidates | the claim of section 2 | *proved* in the D4 review (its section 4 table) |
| B2 | python-flint 0.9.0 (arb) ball arithmetic | the defects and norms | as the other profiles |
| B3 | the float64 lines of `Shells.bound`, with g = 4(N + K + 8)2⁻⁵³ margin from library guarantees | the profile values | *proved* given the guarantees, section 9 of the proof steps; not interval arithmetic |
| B4 | A2–A7 of the note on L, with F1 replaced by this profile | L | see that note |
| B5 | the repo orbit `data/exist2_orbit.json` (sha256 782e37d39b717ef7) is the orbit of the profile run | all profile files of `r1/` | checked: the run reads that file |

B5 is a difference from the note on L. Its profile files `prof_{a..e}.npz` were made from the staged orbit files of
the earlier runs (`orbit2_a`, `orbit2_b160`, `orbit2_c200`, `orbit2_d`, `orbit2_e`); the file in the repository is
`orbit2_e` only. The new run used the repository orbit for every window and remade all 23 profiles and their defect
tables. The new profiles differ from the old by a relative 5.1×10⁻¹⁴ at most (from 0.999999999999936 to
1.000000000000051 times, `r2/c_profdiff.log`), far below the inflation 10⁻⁶ that `l_cert.py` multiplies them by. The
window tables differ more: the residuals of a window are from 0.084 to 2.78 times those of
`data/exist2_defect.csv`, and 112 of 140 windows are within 5% (`r1/csvdiff.log`). The largest residual q is 9.670×10⁻²⁷
(9.645×10⁻²⁷ in the stored table), below the bar 10⁻²⁶ in both. The L runs of this note use the new profiles with
the new 1/χ, so they are from one orbit.

## 4. The program

1. `cone_defect.py verify ... --ichi OUT.npz` evaluates `Shells.bound([info["ichi"]])` on the parts of the windows
   of the run and writes the profile (`prof`, 40 shells ξ = 0.025 … 1, the first and last window, the parts). It is
   one more entry next to `--profiles`; the verification of the windows is unchanged.
2. `l_cert.py ichicert FILES --exist2 DIR --ichi FLOAT.npy --out OUT.npy` joins the files of the split run (a1 a2 b c d
   e; windows 0–40, 40–73, 73–104, 104–118, 118–129, 129–140) into the 560 × 40 profile and checks it (section 5).
3. `l_cert.py run --ichi OUT.npy --ics 1` uses the certified profile in place of the float profile times `--ics`
   (default 1.1). With `--ics 1` the profile is multiplied by 1 + 10⁻⁶ only.
4. `l_cert.py profdiff` compares two profile directories. `l_cert.py diag` prints, for chosen groups, the largest
   r₂/(2 rec), the keys and steps at which it occurs, and the largest rec(χ).

The split: a1 and a2 run windows 0–73 in two jobs, b 73–104, c 104–118, d 118–129, e 129–140. All six exit 0 with
"PASS". The first started at 19:43, the last ended at 21:14 on a machine with a load of about 9.

## 5. Checks and planted errors

All from `r2/controls.sh`, exit code and decisive line in `r2/controls.txt`.

| check | exit | decisive line |
|---|---|---|
| `ichicert` | 0 | PASS ichicert (ratio 1.000307 to 1.018667, product with χ 1.010307, rise with the set 3.156×10⁻⁴) |
| `ichicert --mutate=ichi99` (profile ×0.99) | 1 | the certified profile lies below the float orbit's (ratio 0.990304) |
| `ichicert --ics 1.01` | 1 | the certified profile is above 1.01 times the float one (ratio 1.018667) |
| `ichicert` with a gap in the files (`ichi_a1,ichi_b`) | 1 | the files of 1/χ do not follow each other |
| `profdiff` | 0 | from 0.999999999999936 to 1.000000000000051 |
| `profdiff --mutate=pd` (×1.01) | 1 | the profiles differ by more than a tenth of the inflation |
| `inputs` | 0 | PASS inputs |
| `selftest` | 0 | PASS selftest |
| `run` on groups 274, 20, 100 | 0 | PASS run |

The ×0.99 profile still has a product with the χ profile of 1.000204, above 1. So the product test alone does not
catch it; the comparison with the float orbit does, as for the other profiles. A profile of 1/χ that is too small by
less than the 1.8% gap between the certified and the float profile is not caught by any check of this note.

The float orbit's 1/χ profile is the separate, uncertified sampled supremum of `cone_majorant.py`. The certified
profile must lie above it and within `--ics` (1.1) of it. The second bound is not a proof of anything; it reports a
profile that is far from the orbit's.

## 6. Results

### 6.1 L with the certified profile, ρ = 10⁻⁷

| steps per part | largest L (group 261) | product at S = 5.199×10⁵ | with F1 (note on L) | mean seconds per group |
|---|---|---|---|---|
| 10 | 9.164×10³ | 0.5748 | 0.5771 | 0.30 |
| 20 | 8.428×10³ | 0.5286 | 0.5305 | 0.82 |
| 40 | 8.100×10³ | 0.5080 | 0.5097 | 2.6 |
| 80 | 7.944×10³ | 0.4983 | 0.4999 | 13.2 |

Every group closes at every step count. The largest r₂/(2 rec) is 0.5169, 0.5153, 0.5147 and 0.5144 (with F1 0.5214 to
0.5183). At 80 steps: 2L/ρ = 1.589×10¹¹ (13%), 2 c_T L = 1.066×10¹² (87%), X₂ = 2.292×10⁴, K₂ = 1.225×10¹². The
product is 1 at S = 7.365×10⁵ with L fixed, and at L = 1.594×10⁴ with S fixed.

### 6.2 The larger ball, ρ = 3.162×10⁻⁶

At 40 steps, 24 groups do not close: 0 to 7 and 264 to 279. With F1 it was 47 (0 to 17 and 251 to 279). The ratio
r₂/(2 rec) of the failing groups is from 1.0013 to 1.0644; the groups that close have at most 0.9972.

Which condition fails: `l_cert.py diag` (`r2/diag/rho3e-6_per40.log`) reports for every failing group the keys M and sM
in the last step of the group (step 79 of 80) as the largest, then W, sWc, skap/kap. It is the condition r₂,j < 2 rec_j
of claim C(g) of the note on L. It is not the condition 2 rec(χ) sup|1/χ| < 1/2: the largest rec(χ) is 6.5×10⁻² and
sup|1/χ| is at most 1.13, so 2 rec(χ) sup|1/χ| is at most 0.15.

The raise of M's coefficients comes from PboX, P2oX and P2boX2, which are products with 1/χ. With the factor on 1/χ
cut to 0 or 0.5 the same groups give (`r2/diag/rho3e-6_per40_ics.log`):

| group | ratio, 1/χ profile at 0 | at 0.5 | at the certified profile |
|---|---|---|---|
| 0 | 0.5058 | 0.5651 | 1.0524 |
| 274 | 0.5064 | 0.5654 | 1.0567 |
| 279 | 0.5061 | 0.5661 | 1.0625 |

So at ρ = 3.162×10⁻⁶ the tube closes only when 1/χ is small, and the profile of 1/χ now decides whether it does. A
factor between 0.5 and 1 on the certified profile would close the test, but the profile cannot be lowered: it is a
bound.

**What the smaller ball costs.** The ball of the closing test has radius 2Sε = 3.91×10⁻¹⁹, far inside any ρ used here.
Nothing in 4 S² K₂ ε depends on ρ except L and the term 2L/ρ of K₂. A smaller ρ makes L smaller (the tube is narrower)
and 2L/ρ larger. At 10 steps:

| ρ | largest L | 2L/ρ | 2 c_T L | 4 S² K₂ ε |
|---|---|---|---|---|
| 3×10⁻⁹ | 9.026×10³ | 6.017×10¹² | 1.211×10¹² | 2.9407 |
| 10⁻⁸ | 9.036×10³ | 1.807×10¹² | 1.212×10¹² | 1.2284 |
| 3×10⁻⁸ | 9.064×10³ | 6.043×10¹¹ | 1.216×10¹² | 0.7406 |
| 10⁻⁷ | 9.164×10³ | 1.833×10¹¹ | 1.231×10¹² | 0.5748 |
| 2×10⁻⁷ | 9.309×10³ | 9.309×10¹⁰ | 1.249×10¹² | 0.5460 |
| 3×10⁻⁷ | 9.455×10³ | 6.303×10¹⁰ | 1.269×10¹² | 0.5418 |
| 5×10⁻⁷ | 9.752×10³ | 3.901×10¹⁰ | 1.308×10¹² | 0.5482 |
| 7×10⁻⁷ | 1.005×10⁴ | 2.873×10¹⁰ | 1.349×10¹² | 0.5605 |
| 10⁻⁶ | 1.052×10⁴ | 2.104×10¹⁰ | 1.412×10¹² | 0.5828 |

The product has its minimum near ρ = 3×10⁻⁷ at 10 steps, 5.7% below the value at 10⁻⁷. At 80 steps and ρ = 3×10⁻⁷ it is
0.4669 (L 8.149×10³; 2L/ρ = 5.43×10¹⁰, 4.7% of K₂ = 1.148×10¹²; the product is 1 at S = 7.609×10⁵). So the smaller ball
costs through 2L/ρ only; at ρ = 10⁻⁷ that term is 13% of K₂, at ρ = 10⁻⁸ it is the larger part, and at 3×10⁻⁹ the test
fails by a factor of 2.9. The ρ of 10⁻⁷ is a choice by hand from this table, not an optimum proved.

### 6.3 Sensitivity to the 1/χ profile (10 steps, groups 274 and 261)

The certified profile times a factor k (`--ics k`, `r2/c_ics_*.log`), ρ = 10⁻⁷:

| k | L (274) | L (261) | r₂/(2 rec) | closes |
|---|---|---|---|---|
| 1 | 7.816×10³ | 9.164×10³ | 0.5166 | yes |
| 2.5 | 9.816×10³ | 1.123×10⁴ | 0.7685 | yes |
| 3 | 1.148×10⁴ | 1.294×10⁴ | 0.9842 | yes |
| 5 | 3.025×10⁴ | 3.177×10⁴ | 3.702 | no |

The same two groups with F1 (the float profile times 1, 2.5) gave 7.811×10³ and 9.158×10³, then 9.720×10³ and
1.112×10⁴ (note on L, 6.3). The test closes up to a factor of at least 3 on the certified profile, which is at most
1.0187 times the float one. So the margin on the profile of 1/χ is a factor between 3 and 5.

## 7. Forecast, scored

Written 2027-01-01 19:41, before the run (`r2/../forecast.md`), with an addendum at 23:12.

| forecast | outcome |
|---|---|
| certified over float between 1.000 and 1.05, largest about 1.03 | right: 1.000307 to 1.018667 |
| certified over 1.1 × float between 0.91 and 1.0 | right: largest 0.926 |
| L at 80 steps 1.0% below 7.970×10³, product about 0.495 | L −0.33% to −0.4%, product 0.4983: right in direction, wrong in size |
| every group closes at ρ = 10⁻⁷ | right |
| the same 47 groups fail at ρ = 3.162×10⁻⁶ | wrong: 24 fail (0 to 7, 264 to 279); the reason is r₂ < 2 rec, as forecast |
| 25 to 30 min wall for the profile run | wrong: 91 min (3× the serial times, machine load about 9) |
| ρ = 3×10⁻⁷ at 80 steps: L about 8.2×10³, product about 0.470 | L 8.149×10³ (+2.6%), product 0.4669, r₂/(2 rec) 0.5436: right |

## 8. What the proof still takes without a bound

In the order of the steps of the proof steps note (its section 1 table and section 10). After S (from the next
task), what is left is every line below except its S part.

1. **Step 1** (fixed point is a spacetime): H1 (c₁ > 0) holds on the stored orbit, c₁ ≥ 0.5648 in ball arithmetic (3.7).
   For the fixed point it needs a Lipschitz constant of x ↦ ĉ(x) over the tube, from step 6.
2. **Step 2** (the flow exists and is analytic): *proved*. Nothing.
3. **Step 5** (Lemma 3, B̄ = DN): Lemma 3 *proved*, B̄ = DN *checked symbolically*. The run of `cone_tail.py` and
   `Shells.bound` is float64 with a margin *proved* from library guarantees; a ball-arithmetic version of
   `Shells.bound` would drop the guarantees. This profile of 1/χ rests on the same lines.
4. **Step 6** (bounds along true trajectories): the argument is complete; its run is float64 with UP = 1 + 10⁻⁹ rather
   than balls; the bound on its relative rounding error was measured for the chain u2 (3.04×10⁻¹¹), not for the chain of
   differences, which has 14 more links. There is no second implementation of the flow; only the links are checked
   against `exb_split.py` and the differences against `cone_ball`. The forcing of the residuals (at most 10⁻²⁶) is
   omitted, as in `cone_ball`. `l_cert.py` does not check the lower-bound clause on |a₀| of (T1): `a` and `1/a` are not
   among the 23 profiles.
5. **Step 7** (matrix of the linearized flow over half an echo): *fails* as coded (it drops the Δ term of the
   composition bound). It needs the recursion of section 6, a bound for the time interpolation of B, and interval
   entries instead of float64. Cost 90 to 500 hours.
6. **Step 8** (inverse of the shooting operator): *proved* for given Z₁, S, ε, K₂. Z₁ above k₁ is not supplied, and S
   is not supplied (dh610, next). With S plus its rounding margin the product is about 16 times larger than at S in
   float64 (5.761 against 0.3603 in the review of K₂); the L here does not change that ratio, so the closing test is not
   closed with a rigorous S.
7. **K₂**: the formula is *proved*. The D²N part of the change of x̄_tt over the ball, the continuation by δT past the
   last group and the term δT δT′ x̄_tt are not covered. The constants S, ε, c_D, c_conv, b = 1.5356×10⁴ (chain u2,
   7.2), X₂, δ are taken from the notes. The 140-group case fails (product 5.03, note on L).
8. **Rounding**: the float64 lines of `Shells.bound` (B3) and the UP factor of the flow are the two places where the
   proof does not use ball arithmetic.
9. **The steps outside the table**: Δ = 2T − 2∫W is computed from the stored orbit as
   7.69630852251415843787699027745818043 (`r1/e.log`); the existence of solution 2 at D = 4 (R228 in `relations.csv`) is
   *not* claimed.

## 9. Not done

1. No second implementation of the certified profile (the candidate, its defect and Lemma 1 are the program's own). The
   comparison with the float orbit and the positive product with χ are the only cross-checks. They share no code with
   `check_window`, but they would not catch an error of less than 1.8%.
2. At 80 steps only ρ = 10⁻⁷ and 3×10⁻⁷ were run; the scan over ρ is at 10 steps.
3. ρ was not optimized beyond the scan of section 6.2.
4. The profile bound was made on E for all ξ; a bound per ξ would be smaller by a factor that was not measured.

## 10. Remarks on the other notes

- The note on L names F1 as not certified and gives the sensitivity up to factor 5. That sensitivity is for the
  *float* profile times a factor; it is correct as a statement of the test and now moot for the certified profile.
- The profile files of the note on L were made from staged orbits, not from `data/exist2_orbit.json`; its note does not
  say so. The differences are below 5.1×10⁻¹⁴ in the profiles and from 0.084 (window 94) to 2.78 times (window 96)
  in the residuals of the window tables (`r1/csvdiff.log`), all below the bar.
