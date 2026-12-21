# The Borel geometry of S₁ from 23 coefficients: the far end (#547), and chord against arc (#548)

Status of everything here: numerical evidence. Nothing is rigorous. It bears on the type bounds of routes A3 and P5,
which follow from the farthest singularity of the Borel transform (proof/D_entire.md sections 1 and 7). Sections 1–4
are #547, sections 5–6 are #548, section 7 is #670, section 8 is #669, section 9 is #672, section 10 is #683,
section 11 is #684, section 12 is #667, section 13 is #689, section 14 is #702 and #705 (§14.7), section
15 is #703, section 16 is #718, section 17 is #746, section 18 is #747, and section 19 is #668.

- **#547.** A calibrated estimator recovers the far end of smooth-density plants within 0.009, but it fails #547's
  acceptance. On the real series two controls fire, so no far end is quoted (§4).
- **#548.** No statistic of σ₀–σ₂₂ can tell a chord from an arc at the measured errors. A function with only two branch
  points reproduces the arc plant's 23 coefficients within those errors (§6).
- **#670.** More coefficients would not separate them either. The smallest such twin of the arc plant has 19 terms at
  23 coefficients and 19–20 at 31, with the errors of the extra orders extrapolated, so its size does not grow with
  the coefficient count (§7).
- **#669.** The bound holds both ways: a function with log branch points along the arc reproduces the chord plant with
  18 terms. No prior on the coefficient norm separates them either, since the arc plant's smallest chord twin is no
  larger than the chord plant's own coefficients. A control fired on the first real scan, so the real series is not
  done (§8).
- **#672.** No twin class, chord or arc, reproduces the real series with fewer than 23 terms, at any node, while each
  plant has a twin of 14–19 terms in another class. No prior on the peak density separates a chord from an arc either:
  the arc plant's smallest chord twin peaks at only 1.4–1.8 times the chord plant's, and this measure passes the
  calibration that the coefficient norm failed (§9).
- **#683.** Every script now reads the real σ_k from their strings at full precision. No quoted real-series number
  moves. The strings' 20 digits are coarser than the measured errors at k = 1–8, but that rounding moves the Padé
  poles, R_k and DA2 zeros by at most 4.4×10⁻⁶, and the real twins' χ by at most 2.3×10⁻⁶ error units (§10).
- **#684.** Neither the far end nor the exponent alone blocks a short real twin. With the far end at the ratio-law κ
  or at the k = 8–10 poles past κ⋆, or the exponent shifted by ±0.1 or ±0.3, every class still needs all 23 terms,
  though the test sees both on plants. Moving the far end out lowers the misfit 2–4 times, the exponent hardly moves
  it. After the freeze, no far end with Re t 1.2–4.0 and Im t −0.4–2.2 gave a 20-term chord twin either (§11).
- **#667.** No plant with a weak second singular set past the arc reproduces the real series. Of 1584, none has #541's
  far poles at k = 8–10, and none matches two of the three features. A set near P0 + κ⋆ gives the DA2 scatter but a
  twin misfit at least 290 times too small. Only a set at 1.69 − 0.74i gives the real misfit (§12).
- **#689.** Its planted control failed: a near-end exponent of 0.5 costs a plant only 11 terms, not 13. So the real
  twins were not refitted. On plants, no near-end change gives the real misfit. A plant whose zero factor sits at the
  real series' own Padé zero, 5–7×10⁻³ from the plants' x_ref, reproduces the real twin misfit within 0.2% at every
  node (§13).
- **#702.** With the zero factor at the real zero, located by fit or removed, the real chord twin still needs all 23
  terms at every node. Its misfit at 22 terms falls 200–360 times, to 256–430 error units, and the located zero lies
  2×10⁻⁵ from the Padé zero. With the zero located the far end no longer helps, and #667's margin for a set near
  P0 + κ⋆ is gone (§14).
- **#705.** With the zero located in each arc class as in the chord class, or removed, no stepped-arc or smooth-arc
  twin of 20 terms exists either: every one needs all 23 terms at every node, with l2 at 20 terms at least 1920 times
  √23. The arcs misfit 1.3–1.4 times more than the chord, and their located zeros lie within 10⁻⁵ of the chord's
  (§14.7).
- **#703.** With the plants' zero also at the real zero, a weak set ending 0.25 past P0 + κ⋆, holding 2–12% of σ₂₂,
  gives both the real DA2 scatter and the real twin misfit within a factor 10 at all three nodes (35 plants). None has
  #541's far poles, so none reproduces the real series. The low set now matches the misfit only at 10⁻⁵–10⁻⁴ of σ₂₂,
  and the far end alone still accounts for none of it (§15).
- **#746.** The misfit's profile at 20, 21 and 22 terms does not locate the second set. With each plant's zero located,
  its χ₂₀/χ₂₂ and χ₂₁/χ₂₂ are 0.67–0.91 times the real series' at every end point of #718's lattice, so a factor-5
  window removes one inner end point and none at |t| ≥ 2.48. With the zero held it removes 12, at |t| = 2.48–2.86, but
  that is the zero's offset at 20 terms (§17).
- **#747.** A second set of #718's family does give #541's far Padé poles alone, at a strength where the test cannot
  tell it from noise. No lattice plant of 30720 does (smallest d_P 0.070), but a refinement of eight starts reaches
  d_P ≤ 0.03 at all three nodes for 202 plants, all in one place, ending near 1.50 + 1.08i with η = 0.011–0.054. At that
  strength the real series' own noise moves a plant's poles by 0.03–0.08, so the pass fits one noise draw (§18).
- **#668.** An error-weighted, χ²-gated least-squares differential approximant (E6) fails #547's criteria on 35 plants,
  but far less than #547's DA2: C1 fails on 6 plants (7 in #547) and C3 on 6 (24 in #547), all of them arcjump. The 26
  plants of the other four families pass both, within 0.015 and 0.008. The controls and the real series were not run
  (§19.9).

## 1. Question

B(t) = Σ k!σ_k t^(−k−1). Its singular support was placed by D_entire §1 and §7.1 on a curve from P0 ≈ 0.749+0.155i
to κ⋆ = 1.279+1.081i (|κ⋆| = 1.675), with κ⋆ from the ratio law over k = 6–11. #541 found that from k = 8 the real
[k/k] approximants have a pole past κ⋆, at |t| = 1.715, 1.762 and 1.806 for k = 8, 9 and 10, and that the ratio law over
k = 12–21 gives |κ| = 1.833. On its plants that window overshot κ⋆ by 0.10–0.14, so neither number located the far end.

## 2. Method

### 2.1 Estimator

`solver/inner_amp/pade_farend.py`. In u = 1/t, f(u) = Σ a_k u^k with a_k = k!σ_k. The far end is the singularity of f
nearest u = 0.

The estimator (DA2) uses second-order inhomogeneous differential approximants, Q₂f″ + Q₁f′ + Q₀f = P, with polynomial
Q_j and P matched to the series (Guttmann and Joyce 1972; Hunter and Baker 1979). The singular points of an approximant
are the zeros of Q₂. The ensemble is fixed:

- the degrees (d₀, d₁, d₂) are (d, d, d) and (d − 1, d − 1, d) for d = 4, 5, 6;
- the degree of P is chosen so that the conditions use a₀…a₂₂, or a₀…a₂₀.

That gives 11 members. Each member's estimate is its farthest zero t = 1/u of Q₂ with 1.2 < |t| < 3 and Im t > 0. The
estimate is the componentwise median over the members.

Why it can work where the ratio law does not: near its far end such a Borel transform is A(t)(κ − t)^γ + H(t), with A
and H analytic there. A ratio fit must absorb the 1/k corrections that A's variation and the end exponent produce. A
differential approximant carries A and H in its polynomial coefficients. For a chord density with a semi-classical
weight, such as (1 − s)^ex e^{cs}, the relation is exact (selftest 1).

The ensemble was chosen on five development plants (D1–D5 in 2.2), from a scan of first- and second-order
approximants of degree 1–8. First-order approximants and the ratio law are reported as context only.

### 2.2 Plants

All are continuous Laplace integrals, built as in `pade_geometry.py` (#541) and notes/PLANTED_SELECTION.md 2.2. The
density (1 − s)^ex Σ c_m T_m(2s − 1) lies on a path from P0 to P1, times the planted zero factor. Its c_m are fitted to
the real σ₀–σ₁₂ of the node. The far end P1 is κ⋆ moved radially to the modulus R.

- **Kinds.** chord2 (two branch points); arc (the cubic arc, smooth density); arcjump, arcmid and arcsteps (steps on the
  arc, so log branch points along it).
- **Development set**, used to choose the ensemble:
  - D1 chord2, D2 arcjump, at κ⋆;
  - D3 chord2 at R = 1.80, D4 chord2 at R = 1.85, D5 arc at R = 1.85.
- **Validation set**, first computed in the frozen run:
  - arc, arcmid and arcsteps at κ⋆;
  - chord2, arc and arcjump at R = |κ⋆| − 0.05, |κ⋆| + 0.05, 1.75 and 1.90;
  - arc and arcjump at 1.80, and arcjump at 1.85;
  - chord2 and arcjump at κ⋆ at ω/ω∞ = 0.99 and 1.01, and chord2 at R = 1.85 at both;
  - chord2 with the end exponent ex = β − 1 ± 1, at κ⋆ and at R = 1.85;
  - chord2 and arc "stretched" to R = 1.85: the density fitted at κ⋆, the path stretched, with no refit.
- All are at ω/ω∞ = 1.00 unless stated.

The plants fitted with a far end past κ⋆ also match the real σ₀–σ₁₂, with largest relative residuals of order 10⁻⁴
(3.6×10⁻⁵ at κ⋆). Their low orders therefore still grow like |κ⋆|^k, and the far end barely shows at k ≤ 22. They are
the hard case.

### 2.3 Error bars

None of these is a bound.

- **noise**: the largest shift of the estimate over 10 seeds of relative complex Gaussian noise. Its size per order is
  the measured plateau error (`sigma_err_fit.py`, as in #541 `--noise=measured`): 3×10⁻²⁶ at k = 1, up to
  1.4×10⁻¹² at k = 22.
- **spread**: the median absolute deviation of the 11 members from the median.
- **calibration**: the largest error of the estimate on the plants.
- **J**: the difference between J 1250 and J 1500 at ω/ω∞ = 1.00.

## 3. Frozen criteria

These are written into the script's `FROZEN` dict and here before the validation plants and before any real run of the
script. The development plants were run with the same estimator before the freeze.

| check | criterion |
|---|---|
| C1 recovery | every plant: \|estimate − P1\| ≤ 0.02 |
| C2 response | every pair whose far ends differ by 0.05 (κ⋆ against κ⋆ ± 0.05 for chord2, arc and arcjump; 1.80 against 1.85 for the same three): the estimates differ by more than 0.03 |
| C3 noise | every plant: noise ≤ 0.01 |
| B1 baseline | the ratio law over k = 12–21 misses every plant with P1 = κ⋆ by more than 0.05, which checks that these plants behave as #541's |
| real range | the real estimate counts as calibrated only if its modulus lies in the planted range, 1.62–1.90 |
| mutation | `--mutate=scale1.03` (σ_k × 1.03^k scales the Borel plane by 1.03) must move the real estimate to 1.03 times itself, within 10⁻⁶, and by more than 0.03. `--mutate=sigma7` (σ₇ × 1.01, which moves no singularity) is reported, not judged |

The real far end is quoted at ω/ω∞ = 1.00 (J 1250), with the calibration, noise, spread and J listed apart, and the
other two nodes reported.

The selftest (`python3 pade_farend.py selftest`) checks three things, each with a mutation that fires
(`--mutate=selftest_sigma18`, `selftest_ensemble`, `selftest_moment`):

1. One member reproduces the end of a semi-classical chord density exactly, with error 0 against a bound of 10⁻¹⁰.
2. The ensemble recovers the end of a density outside that class, (1 + sin 4s/2 + 0.3i cos 3s)(1 − s)^ex, to 3.7×10⁻⁵.
3. The moved-end plants' moments agree with `mpmath.quad` to 6×10⁻⁶¹.

References: A. J. Guttmann and G. S. Joyce, J. Phys. A 5, L81 (1972), doi:10.1088/0305-4470/5/9/001 (differential
approximants); D. L. Hunter and G. A. Baker, Phys. Rev. B 19, 3808 (1979), doi:10.1103/PhysRevB.19.3808 (the
inhomogeneous form). Both entries were checked against the publisher's record through Scilit and the University of
Melbourne's listing, not against the full text.

## 4. Results

All runs used one core under `nice -n 10`, 2026-11-13 07:59–08:12 UTC, with `pade_farend.py` at e3822c28. The records
are in the raw-data repository's `I547-mac/` (cce7a42).

### 4.1 Plants: C1, C2 and C3 fail

The estimator recovers smooth densities, and misses densities with branch points along the arc. Errors are |estimate −
P1| in t units. "noise" and "spread" are as in 2.3.

| family | plants | largest error | noise |
|---|---|---|---|
| family | plants | largest error | noise |
|---|---|---|---|
| chord2 and arc, far end 1.62–1.90, three nodes; chord2 also with exponent β − 2 at κ⋆ and β | 21 | 0.009 | 0.003–0.024 |
| chord2 and arc stretched to 1.85 (low orders not refitted) | 2 | 0.001 | 0.004–0.010 |
| arcmid and arcsteps at κ⋆ | 2 | 0.012 | 0.013–0.027 |
| arcjump, far end 1.62–1.90, three nodes | 9 | 0.042 | 0.02–0.36 |
| chord2 at 1.85 with the end exponent β − 2 | 1 | 0.063 | 0.066 |

On arcjump the estimate's modulus falls short of the far end by 0.02–0.04 once the end is past κ⋆. A likely cause, not
tested here, is the log branch point of the step at s = 0.75, which competes with the far end at these orders.

| check | result | verdict |
|---|---|---|
| C1, every plant within 0.02 | 7 of 35 fail: six arcjump plants and chord2 at 1.85 with exponent β − 2 | BAD |
| C2, an end moved 0.05 moves the estimate > 0.03 | 0.047–0.051 for chord2 and arc, but 0.015 for arcjump κ⋆ → κ⋆ + 0.05 | BAD |
| C3, noise ≤ 0.01 | above 0.01 on 24 of 35 plants, up to 0.36 (arcjump) | BAD |
| B1, the ratio law 12–21 misses the κ⋆ plants by > 0.05 | 0.10–0.14, as in #541 | OK |

The ratio law over k = 12–21 misses the plants with far ends at 1.75–1.90 by 0.02–0.36, so its value of 1.833 on the
real series does not locate the far end either.

### 4.2 Real series, frozen run: two controls fire

| | ω/ω∞ 0.99 | 1.00 | 1.01 | 1.00, J 1500 |
|---|---|---|---|---|
| DA2 median | 2.201+1.328i | 2.228+1.435i | 2.303+1.349i | 2.222+1.371i |
| modulus | 2.570 | 2.650 | 2.669 | 2.610 |
| spread | 0.27 | 0.24 | 0.18 | 0.28 |
| noise | 0.15 | 0.19 | 0.13 | |

| control | bound | result | verdict |
|---|---|---|---|
| real range | modulus in 1.62–1.90 | 2.65 | BAD, fires |
| `--mutate=scale1.03` | equal to 1.03 × the estimate within 10⁻⁶ | off by 0.11 | BAD, fires |
| `--mutate=sigma7`, reported only | | the estimate moves 0.25 | WATCH |

Every member's farthest zero lies at |t| = 2.4–3.0, against the window edge at 3. Scaling by 1.03 pushes some members'
zeros past the edge, and those members then report another zero, which is why the scale control fails. By the frozen
rules no far end is quoted, and the work on the real quote stopped here.

### 4.3 Post-freeze diagnostics, labeled so

`pade_farend_diag.py` prints every zero of Q₂ with 1.65 < |t| < 6, for each member. Zeros inside |t| = 1.65, the
arc's interior, are not printed, because #548 had not yet been frozen.

- **On the plants, the members agree.** chord2 at κ⋆ puts 11 of 11 members within 0.05 of the far end (median absolute
  deviation 0.0004). chord2 at 1.85 puts 10 of 11 there (0.0016), and arcjump 6 of 11 (0.015).
- **On the real series, no six members agree within 0.05 anywhere past |t| = 1.65.** At ω/ω∞ = 1.00 every member has
  a zero in 1.98–2.55 + 1.0–1.64i, scattered by 0.1–0.3. Five of 11 have one at 1.53–1.95 − 0.65–0.85i, in the lower
  half plane. None has a zero within 0.17 of #541's far Padé poles (1.355–1.457 + 1.05–1.07i). J 1500 reproduces 7 of
  the 11 members' farthest zeros within 0.03 and moves the other four by 0.1 or more. With a₂₂ dropped, the farthest
  zeros stay in 2.06–2.56 + 1.18–1.59i.

### 4.4 What this means

- The 23 coefficients do not locate the far end by this method. The estimator meets #547's acceptance only on plants
  with a smooth density, and the real series behaves like none of the plants.
- **On the three plants tested (D1, D2, D4), at least 6 of the 11 DA2 members agree on the far end within 0.05. On the
  real series no 6 agree anywhere past |t| = 1.65.**
  This is a second structural difference between the real series and the plants, after #541's (the real Padé poles
  reach the chord sooner than any plant).
- So the evidence that the far end lies past |κ⋆| = 1.675 is still that of #541: the far Padé poles and the drift of
  the ratio law. #547 neither confirms nor refutes it, and the type in routes A3 and P5 stays uncalibrated.

### 4.5 Proposed text for proof/D_entire.md

As a bullet at the end of 7.4, after "Together, these are numerical evidence ...":

```diff
 - **Together, these are numerical evidence** that the far end of the singular support, and with it the type, lies
   past |κ⋆| = 1.675.
+- **A calibrated estimator does not locate it (#547).** Second-order differential approximants
+  (`solver/inner_amp/pade_farend.py`, notes/PADE_FAR_END.md) recover the far end of every smooth-density plant within
+  0.009, for far ends from 1.62 to 1.90. They miss plants with steps on the arc by up to 0.042 and one exponent
+  variant by 0.063, and their noise spread reaches 0.36, so #547's acceptance fails. On three plants (chord2 at κ⋆ and
+  at 1.85, arcjump), at least 6 of the 11 approximants agree on the far end within 0.05. On the real series no 6 agree
+  anywhere past |t| = 1.65, and
+  none has a zero within 0.17 of the far poles above. The far end is therefore not located by σ₀–σ₂₂, and the type
+  stays uncalibrated.
```

## 5. Chord against arc at k ≤ 11 (#548): method and frozen criteria

`solver/inner_amp/pade_chord_arc.py`. #541's arc fraction R_k separated its plants chord2 (two branch points) and
arcjump (log branch points along the arc) by only 0.11–0.15. The three candidates below use the same 23 coefficients
and #541's chord frame: s along P0 → κ⋆, d off the chord, and the arc's offset profile d_arc(s).

- **H_DA** is the fraction of the 11 DA2 members of §2.1 that have a zero of Q₂ on the middle of the arc, meaning
  0.3 ≤ s ≤ 0.7 and |d − d_arc(s)| ≤ 0.04. There the arc lies 0.09–0.11 off the chord, so such a zero is nearer the arc
  than the chord.
- **H_HP** is the same fraction for the discriminant zeros of quadratic Hermite–Padé approximants
  p₀ + p₁f + p₂f² = O(uⁿ) (Shafer 1974). The degrees are (m, m, m) and (m − 1, m, m) for m = 6, 7, with n ≤ 23.
- **R_w** is #541's arc fraction pooled over k = 6–11, with each pole weighted by the modulus of its residue.

Each is near 0 for a chord and near 1 for singularities on the arc. The noise is that of §2.3, the measured per-order
errors, over 10 seeds.

H_DA was looked at on chord2 and arcjump at the three nodes, with this noise, while it was being designed. H_HP and R_w
were not.

| check | criterion |
|---|---|
| separation | per node and per statistic: S = X(arcjump) − X(chord2) ≥ 0.3 and S ≥ 3ν, with ν the larger noise spread of X on the two plants |
| pass | the separation holds at all three nodes, and the mirror mutation fires |
| mutation | `--mutate=mirror` reflects the arc's profile across the chord, and must give S < 0.3 at every node. `--mutate=sigma7` (σ₇ × 1.01) is reported, not judged |
| real run | only for a statistic that passes. Otherwise the task reports the bound |
| bound | the noise-scale study: the largest factor F among 1, 0.1, …, 10⁻⁴ by which the measured errors must be multiplied for the separation to hold at all three nodes |

The selftest (`python3 pade_chord_arc.py selftest`, mutations `selftest_hp` and `selftest_step`) checks two things:

1. The Hermite–Padé discriminant of ((1 − k₁u)(1 − k₂u))^{1/2} e^{u/5} has zeros at both branch points, to 1.8×10⁻¹².
2. A planted density step on the arc at s = 0.5–0.6, added to chord2, raises H_DA from 0.00 to 0.55.

## 6. Results (#548)

All runs used one core under `nice -n 10`, 2026-11-13 08:17–09:00 UTC, with `pade_chord_arc.py` at 6566f429. The
records are in the raw-data repository's `I548-mac/` (edcf1b1). The twin stage of 6.3 was added after the plants run.

### 6.1 Plants: no statistic separates at the measured errors

Each entry is the clean value, with the noise spread in parentheses.

| | H_DA | H_HP | R_w |
|---|---|---|---|
| chord2, ω/ω∞ 0.99 / 1.00 / 1.01 | 0.00 / 0.00 / 0.00 | 0.00 / 0.00 / 0.25 | 0.66 / 0.73 / 0.81 |
| arcjump, 0.99 | 0.55 (0.36) | 0.75 (0.75) | 0.71 (0.09) |
| arcjump, 1.00 | 0.73 (0.64) | 1.00 (1.00) | 0.73 (0.10) |
| arcjump, 1.01 | 0.64 (0.64) | 0.50 (0.50) | 0.82 (0.07) |
| context at 1.00: arcmid, arcsteps, arc | 0.91, 0.36, 0.00 | 1.00, 0.75, 0.00 | 0.83, 0.76, 0.70 |

| check | H_DA | H_HP | R_w |
|---|---|---|---|
| clean separation, S ≥ 0.3 at every node | 0.55–0.73, OK | 0.25–1.00, BAD at 1.01 | ≤ 0.05, BAD |
| S ≥ 3ν at the measured errors | ν = 0.36–0.64, BAD | ν = 0.50–1.00, BAD | ν = 0.09–0.10, BAD |
| mirror mutation, S < 0.3 at every node | 0 at every node, fires | S = 0.50 at 1.01, does not fire | S ≤ 0.05 |
| σ₇ × 1.01, reported | both plants at 0.09–0.18 | 0–0.5 | 1.8–2.2 |

**Without noise, the singular points of the differential approximants tell the plants apart.** H_DA puts arcjump at
0.55–0.73 and chord2 at 0. #541's pole statistic, pooled and weighted by residue, does not: R_w is 0.66–0.82 on both.
At the measured errors no statistic passes, so by the frozen rule there is no real run.

### 6.2 The noise-scale bound

The measured errors were multiplied by a factor F before the noise was drawn.

| F | H_DA: S / ν at 0.99, 1.00, 1.01 | separates at all three nodes |
|---|---|---|
| 1 | 0.55/0.36, 0.73/0.64, 0.64/0.64 | no |
| 0.1 | 0.55/0.36, 0.73/0.64, 0.64/0.45 | no |
| 0.01 | 0.55/0.27, 0.73/0.36, 0.64/0.45 | no |
| 10⁻³ | 0.55/0.18, 0.73/0.36, 0.64/0.09 | no (fails at 1.00) |
| 10⁻⁴ | 0.55/0.18, 0.73/0.27, 0.64/0.09 | no (fails at 1.00) |

H_HP and R_w separate at no F either (`bound.json`). The spread of H_DA falls far more slowly than the noise. That
points to members whose zeros lie near the 0.04 tolerance, where a perturbation of 10⁻¹⁶ relative moves them across
it; this reading was not checked. Either way, no statistic tried here would separate the plants even with σ₁₃–σ₂₂ 10⁴
times more accurate.

### 6.3 Why no statistic can: a two-branch-point twin of arcjump

The chord twin has a density (1 − s)^ex Σ_{m<M} c_m T_m(2s − 1) on the straight chord P0 → κ⋆, with the plants'
planted zero factor. It is a function with exactly two branch points. It is fitted to arcjump's σ₀–σ₂₂ by least
squares with weights 1/err_k, and χ = max_k |σ_k(twin) − σ_k(arcjump)| / err_k. Here err_k is the measured absolute
error, 3×10⁻²⁶ relative at k = 1 up to 1.4×10⁻¹² at k = 22, with a floor of 10⁻³⁰ at k = 0. `--mutate=twin_noshift`
fits it to chord2 instead, and must reproduce it at M = 6; it does, with χ ≤ 10⁻³⁴.

| M | 6 | 12 | 16 | 18 | 20 | 22 |
|---|---|---|---|---|---|---|
| χ at ω/ω∞ 1.00 | 5×10¹⁷ | 7×10⁷ | 1.3×10³ | 3.1 | 1.5×10⁻³ | 2.5×10⁻⁷ |
| largest \|c_m\| | 53 | 118 | 652 | 1150 | 1560 | 1970 |
| largest \|density\| on the chord | 3.1 | 4.3 | 6.2 | 7.1 | 8.8 | 10.2 |

ω/ω∞ = 0.99 and 1.01 give the same picture: χ = 1.7×10⁻³ and 2.1×10⁻³ at M = 20. For comparison, chord2 has M = 6,
largest |c_m| = 28 and density at most 2.9.

**At the measured errors, a function with only two branch points reproduces all 23 coefficients of the arc plant.**
Its density has 20 terms, and its peak is 2.5–3.5 times chord2's. Any statistic of σ₀–σ₂₂ therefore gives the twin
the value it gives arcjump, to within the noise. So no discriminator at this order exists, unless a prior limits the
density to fewer than 19 Chebyshev terms (a 19-term twin fits, χ = 0.08–0.11, §7; #548 scanned only even M); at 18
terms χ is already only 2.6–3.1. The separation that H_DA shows on clean plants rests on such a prior, since the
plants have 6 terms.

### 6.4 Proposed text for proof/D_entire.md

In 7.4, replacing the bullet "Twenty-three coefficients do not separate the plants":

```diff
-- **Twenty-three coefficients do not separate the plants.** Both fall from about 1 toward the chord, at nearly the
-  same rate. The frozen separation test failed at every node, so #541's frozen verdict is indecisive.
+- **Twenty-three coefficients cannot separate a chord from an arc (#548).** Both plants fall from about 1 toward the
+  chord, at nearly the same rate, and #541's frozen verdict is indecisive. Singular points of differential approximants
+  do separate the clean plants (0.55–0.73), but at the measured errors their noise spread is as large as that, and
+  stays so with the errors 10⁴ times smaller. A function with exactly two branch points, a 20-term density on the
+  chord P0 → κ⋆ peaking at 2.5–3.5 times chord2's, reproduces the arc plant's σ₀–σ₂₂ within the measured errors at
+  every order (notes/PADE_FAR_END.md §6). So no statistic of these coefficients can tell them apart without a prior on
+  the density.
```

## 7. Twin size against the number of coefficients (#670)

`solver/inner_amp/pade_twin_count.py`. The question is whether more coefficients of S₁, such as #549's σ₂₃–σ₂₄,
could separate a chord from an arc. #548's chord twin is refitted to n = 23, 25, 27 and 31 coefficients of arcjump,
the arc plant of §6, and the smallest twin size is found at each n.

### 7.1 Method

- **Coefficients.** The plants are known functions, so their σ₀–σ₃₀ are computed from them, by the tanh-sinh moments of
  §2.2 kept to order 31. Halving the step changes none of them by more than 8.7×10⁻⁶⁰ relative.
- **Errors.** err_k = F rel_k |σ_k|. For k ≤ 22, rel_k is the measured error of §2.3, with a floor of 10⁻³⁰. For
  k ≥ 23 it is an estimate: log₁₀ rel_k = a + bk, fitted on k = 18–22 at each node. The slope is 0.157–0.158 dex per
  order at the three nodes, with residuals at most 0.008 dex, and it gives rel₃₀ = 2.6×10⁻¹¹ at ω/ω∞ = 1.00. The
  measured errors do not depend on K at a given order (the J 1250 files with K = 41, 43 and 45 agree), so the model
  assumes that #549's runs would keep J 1250's errors. F = 1 is the model, and F = 0.1 is every error 10 times smaller,
  which is what more precise runs would buy. F = 0.01 is context: J 1500's errors at k = 16–20 are 10^2.3–10^2.7 times
  smaller than J 1250's.
- **Twin.** As in §6.3: the density (1 − s)^ex Σ_{m<M} c_m T_m(2s − 1) on the chord P0 → κ⋆, times the planted zero
  factor, fitted by least squares with weights 1/err_k. Its moments are exact, from Beta functions, rather than
  quadrature, so the same-class control also tests the plants' extra orders. The fit is a Householder QR at 150 digits.
- **Sizes.** χ = max_k |σ_k(twin) − σ_k|/err_k as in §6.3, and l2 is the root sum of squares of the same ratios.
  - M_min is the smallest M at which the least-squares twin has χ ≤ 1. It is an upper bound on the size of the smallest
    twin.
  - M_lo is the smallest M with l2 ≤ √n. It is a lower bound, since a twin with χ ≤ 1 has l2 ≤ √n and the least-squares
    twin minimizes l2 among twins of its size.
- **Visibility, context.** d_m is the weighted distance of the column of T_m from the span of the lower columns. A term
  of size |c_m| moves σ₀…σ_{n−1} by |c_m| d_m error units once the lower terms are refitted. It depends on the basis and
  the errors only.

### 7.2 Frozen criteria

Written into the script's `FROZEN` dict before its first selftest, and here before the run stage was first executed.

| check | criterion |
|---|---|
| C0 same-class control | chord2's own twin at M = 6 has χ ≤ 10⁻³ at every n, node and F |
| C1 precision | at M_min − 1 and M_min, χ at 250 digits agrees with 150 digits within 10⁻³ relative |
| C2 reproduction | at n = 23 and F = 1, χ at M = 18, 20 and 22 is within a factor 2 of #548's values; a failure is reported as a discrepancy |
| near n − 3 | at F = 1 and every node, M_min ≥ n − 4 at n = 27 and 31 |
| saturates | at F = 1 and every node, M_min(31) ≤ M_min(23) + 2 |
| verdict on #549 | if M stays near n − 3 or saturates, at F = 1 and at F = 0.1, more orders cannot separate a chord from an arc without a prior on the density's size, and the prior they need moves by at most M_min(25) − M_min(23) terms. Otherwise the gap n − M_min is reported and the verdict is open |
| context | the plant arc (smooth density on the arc, ω/ω∞ = 1.00), F = 0.01 and d_m are reported, not judged |

`run` exits 1 when C0 or C1 fails at F = 1 or 0.1. `run --mutate=moment` multiplies one exact moment, of T₀ at order
26, by 1 + 10⁻⁸, and must make C0 fail at n = 27 and 31 but not at 23 and 25.

The selftest (`python3 pade_twin_count.py --selftest`) checks six things, and each fires under a mutation:

1. The exact chord moments agree with the plant's quadrature to 2.3×10⁻⁴³ for m, k < 31 (`--mutate=moment` gives
   10⁻⁸).
2. The plants' σ₀–σ₃₀ change by at most 8.7×10⁻⁶⁰ when the quadrature step is halved (`--mutate=quad` compares
   against step 1/8 and gives 2.4×10⁻⁷).
3. The tail fit of the error model has residuals at most 0.05 dex (`--mutate=errtail`, rel₂₀ × 3, gives 0.39).
4. C0 at n = 31 gives χ = 5×10⁻³⁷ (`--mutate=moment` gives 930).
5. arcjump's twin at n = 31, M = 27 has the same χ at 150 and 250 digits (`--mutate=moment`, applied at 150
   digits only, gives a relative difference of 18).
6. Planted chord densities with c_m = 0.8^m e^{im} and M_true = 8, 12 and 16 terms are found at their size, at n = 23
   and 31 and F = 1 and 0.1: l2 > √n at M_true − 1 and χ ≤ 1 at M_true (`--mutate=planted` drops the top term).

Seen before the freeze, and disclosed:

- The selftest's precision check fits arcjump at n = 31, M = 27, and printed χ = 1.0×10⁻¹⁰, so M_min(31) ≤ 27 was
  known.
- The planted sizes were first 8, 16 and 24. M_true = 24 failed: its top term, 0.8²³ T₂₃, moves σ₀–σ₃₀ by only
  3.7×10⁻⁷ error units once the other 23 terms are refitted, so a 23-term density reproduces it. That is a property of
  the data, not a fault of the finder, and the sizes became 8, 12 and 16, whose top terms are visible by factors of
  500 or more.
- d_m was computed with chord2's weights at ω/ω∞ = 1.00 and F = 1. A unit term is visible (d_m ≥ 1) up to m = 17 at
  n = 23, and up to m = 18 at n = 27 and n = 31.

### 7.3 Results

All runs used one core under `nice -n 10`, 2026-11-13 09:20–09:33 UTC, with `pade_twin_count.py` at e6845dfb. The
records are in the raw-data repository's `I670-mac/` (95ad391).

| check | result | verdict |
|---|---|---|
| selftest, and its mutations `moment`, `planted`, `errtail`, `quad` | exit 0, and 1, 1, 1, 1 | OK, all fire |
| C0, chord2's own twin at M = 6, every n, node and F | χ ≤ 1.5×10⁻³⁴ | OK |
| C1, 150 against 250 digits at M_min − 1 and M_min | the same χ in double precision, every row | OK |
| C2, #548's χ at M = 18, 20, 22, n = 23 | equal to 4 digits at all three nodes | OK |
| `run --mutate=moment` | C0 gives χ = 540–1000 at n = 27 and 31 with F = 1 (×10, ×100 at F = 0.1, 0.01), and at most 1.5×10⁻³⁴ at n = 23 and 25; exit 1 | fires |
| near n − 3, M_min ≥ n − 4 at n = 27, 31 | M_min = 19–20, so n − M_min = 7–11 | fails |
| saturates, M_min(31) ≤ M_min(23) + 2 | +1 at every node at F = 1; +1, +2, +2 at F = 0.1 | holds |

The twin's size is given as M_lo–M_min, the bracket of 7.1 that holds the smallest twin, or as one number when they are
equal.

| F | ω/ω∞ | n = 23 | 25 | 27 | 31 |
|---|---|---|---|---|---|
| 1 | 0.99 | 19 | 19 | 19–20 | 20 |
| 1 | 1.00 | 19 | 19 | 19 | 20 |
| 1 | 1.01 | 19 | 19 | 19–20 | 19–20 |
| 0.1 | 0.99 | 19–20 | 20 | 20 | 20–21 |
| 0.1 | 1.00 | 19 | 20 | 20 | 20–21 |
| 0.1 | 1.01 | 19 | 20 | 20 | 20–21 |
| 0.01, context | each node | 20 | 20–21 | 21 | 21 |
| | n − 3 | 20 | 22 | 24 | 28 |

χ of the least-squares twin at ω/ω∞ = 1.00 and F = 1, by size M:

| M | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|
| n = 23 | 3.1 | 0.095 | 1.5×10⁻³ | 2.3×10⁻⁵ | 2.4×10⁻⁷ |
| n = 25 | 9.3 | 0.39 | 0.011 | 2.2×10⁻⁴ | 5.5×10⁻⁶ |
| n = 27 | 20 | 0.99 | 0.040 | 1.4×10⁻³ | 3.7×10⁻⁵ |
| n = 31 | 54 | 2.7 | 0.16 | 5.9×10⁻³ | 6.0×10⁻⁴ |

- **The twins are large.** At M_min the twin's density peaks at 7.0–11.1 and its largest |c_m| is 946–1718, over every
  n, node and F. chord2 peaks at 2.9 with |c_m| ≤ 28. These are the least-squares twins, which do not minimize size.
- **The plant arc, context.** Its density is smooth on the arc, so it has two branch points only. Its twin needs 16
  terms at F = 1 (M_lo = 15 at n = 23), 16–17 at F = 0.1 and 17 at F = 0.01, at every n. That twin peaks at 2.7 with
  |c_m| ≤ 28, the size of chord2.
- **Visibility.** With arcjump's weights at F = 1, a unit term is visible for m ≤ 17 at n = 23 and m ≤ 18 at n = 25–31,
  at every node. A term of size 10³ is visible for m ≤ 19, 20, 20 and 21 at n = 23, 25, 27 and 31. Each factor 10 in F
  adds about one term.
- **Error model.** rel₃₀ is 2.4×10⁻¹¹, 2.6×10⁻¹¹ and 2.9×10⁻¹¹ at the three nodes. The tail's slope falls slowly with
  k, and a quadratic fit on k = 18–22 would put rel₃₀ 2.5 times lower. That lies inside the F = 0.1 variant.

### 7.4 What this means

- **The twin's size does not grow as n − 3, it saturates.** From 23 to 31 coefficients the smallest chord twin of
  arcjump grows from 19 terms to 19–20, at every node. So a chord density with a fixed number of terms reproduces
  σ₂₃–σ₃₀ as well, within the extrapolated errors, and the extra orders add no constraint it cannot meet. With every
  error 10 and 100 times smaller, the twin at n = 31 has 20–21 and 21 terms.
- **Why, in terms of the basis.** Beyond about 18 Chebyshev terms, a unit term moves σ₀…σ_{n−1} by less than their
  errors once the lower terms are refitted, and 8 more orders raise that count by only one. Each new order is less
  precise than the last, by 0.157 dex, and what it says about the density overlaps what the lower orders say. A
  likely reading, not tested here, is that the k-th coefficient weights the density near the far end, where the
  factor (1 − s)^ex, with Re ex ≈ 3.2, suppresses it.
- **Verdict on #549, by the frozen rule.** M saturates at F = 1 and at F = 0.1. So more coefficients cannot separate a
  chord from an arc without a prior on the density. For σ₂₃–σ₂₄ (n = 25), the prior they would need moves by
  M_min(25) − M_min(23) = 0 terms at F = 1, and by 0–1 at F = 0.1. #549 is not worth running for this purpose. Its own
  aim, fixing the k = 11 Padé poles, is not judged here.
- **What a prior would need.** A prior on the number of terms has to exclude 19–21 terms, whatever n. A prior on the
  density's size might do better: arcjump's least-squares twins have coefficients 34–61 times chord2's, while the
  twin of the smooth plant arc is the size of chord2. Whether a smaller twin of arcjump exists is open, since the least
  squares do not minimize size.

### 7.5 A discrepancy with 6.3

#548 scanned even M only. With every M, a 19-term twin already reproduces σ₀–σ₂₂ at n = 23, with χ = 0.08–0.11 at the
three nodes, and M_lo = 19, so the smallest twin has exactly 19 terms. §6.3's "unless a prior limits the density to
fewer than 20 Chebyshev terms" should read 19. Its quoted values at M = 18, 20 and 22 are reproduced (C2). This is
reported, not changed.

### 7.6 Proposed text for proof/D_entire.md

In 7.4, after the bullet "Twenty-three coefficients cannot separate a chord from an arc (#548)":

```diff
+- **More coefficients would not separate them either (#670).** Refitted to arcjump's σ₀–σ₃₀, with the errors
+  of σ₂₃–σ₃₀ extrapolated from the measured ones (an estimate), the smallest two-branch-point twin grows only from 19
+  terms at 23 coefficients to 19–20 at 31, and to 20–21 with every error 10 times smaller (notes/PADE_FAR_END.md §7).
+  A twin of fixed size reproduces the extra orders, so σ₂₃–σ₂₄ (#549) cannot separate a chord from an arc without a
+  prior on the density.
```

## 8. Twins both ways, twins of the real series, and the smallest twin by size (#669)

`solver/inner_amp/pade_twin_size.py`. #548 and #670 showed that a chord twin reproduces the arc plant. Here the twin
runs the other way and on the real σ₀–σ₂₂ (part 1). Then the twin is minimised by its size rather than by its number
of terms (part 2), to test whether a prior on the density's size could separate a chord from an arc.

### 8.1 Method

- **Twin classes.** Each twin is the planted zero factor times a Laplace integral with density
  w(s) (1 − s)^ex Σ_{m<M} c_m T_m(2s − 1) along a path, with ex = β − 1 as in the plants.
  - *chord*: the chord P0 → κ⋆, w = 1. Exactly two branch points, the class of chord2.
  - *arc*: the cubic arc of §2.2, with arcjump's step weights w = 1, 2, 1, 2 on the quarters of s. Each step is a log
    branch point on the arc, so this is the class of arcjump.
  - *smooth*, context: the same arc with w = 1, the class of the plant arc. Its density continues off the arc, so it
    has two branch points only.
- **Exact moments.** On the arc, γ^k γ′ T_m(2s − 1) is a polynomial in u = 1 − s, and ∫ u^(ex+j) du is elementary on
  each piece, so the arc moments are exact at the working precision. The chord moments are the Beta-function moments of
  §7.1. Neither basis shares the plants' tanh-sinh quadrature.
- **Part 1, the twin scan.** As §7.1: the least-squares twin with weights 1/err_k, χ = max_k |Δσ_k|/err_k, M_min the
  smallest M with χ ≤ 1 (an upper bound on the smallest twin), M_lo the smallest M with l2 ≤ √n (a lower bound). The
  errors are the measured ones, err_k = rel_k |σ_k| (§2.3, floor 10⁻³⁰), at n = 23. The fit is at 150 digits and
  checked at 250.
- **Part 2, the size.** The size of a chord twin is N = ‖c‖₂ = (Σ_m |c_m|²)^{1/2}, the norm of its Chebyshev
  coefficients, with M = 40 terms. This measure was chosen before the runs; the peak density is reported as context.
  - With A the twin's columns and b the target, rows weighted by 1/err_k, the residual is ρ = Ac − b. For M ≥ n the
    least-norm c with residual ρ is A^H (AA^H)^{−1} (b + ρ). So the smallest twin with χ ≤ 1 solves
    N² = min (b + ρ)^H (AA^H)^{−1} (b + ρ) over the polydisc |ρ_k| ≤ 1. That is a convex quadratic problem in n complex
    unknowns.
  - It is solved by a log-barrier Newton method (Boyd and Vandenberghe 2004, ch. 11), at 150 digits. N_hi is the norm
    of an explicit twin, whose χ is recomputed from its coefficients at 250 digits. N_lo is the square root of the
    Lagrange dual at the barrier's multipliers, which bounds the minimum from below for any multipliers. So the
    smallest twin by size lies in [N_lo, N_hi].
  - The errors are #670's model: measured for k ≤ 22, extrapolated beyond (§7.1), F = 1. The targets are chord2,
    arcjump and arc, at n = 23 and 31, at every node.
  - Context: the ridge route the issue suggested (Hoerl and Kennard 1970), c(λ) minimising ‖Ac − b‖² + λ‖c‖², whose
    smallest ‖c‖ with χ ≤ 1 on the path is an upper bound; N at M = 50 at ω/ω∞ = 1.00; the peak density and the
    largest |c_m| of each smallest twin.

References: S. Boyd and L. Vandenberghe, *Convex Optimization* (Cambridge University Press, 2004), ch. 11 (barrier
method) and ch. 5 (duality); A. E. Hoerl and R. W. Kennard, Technometrics 12, 55 (1970),
doi:10.1080/00401706.1970.10488634 (ridge regression). Both were checked against a publisher record or the book's
contents through a web search, not against the full text.

### 8.2 Frozen criteria

Written into the script's `FROZEN` dict, and here, before the `twins`, `size`, `twins_real` and `size_real` stages were
first run.

| check | criterion |
|---|---|
| C0 same class | at n = 23, M = 6 and every node: chord2 in the chord basis, arcjump in the arc basis and the plant arc in the smooth basis each have χ ≤ 10⁻³⁰ |
| C1 precision | at M_min − 1 and M_min of every scan, χ at 250 digits agrees with 150 digits within 10⁻³ relative |
| C2 reproduction | the chord twin of arcjump has M_min = 19 at every node (#670); a failure is reported as a discrepancy |
| both ways | the arc twin of chord2 counts as a twin, not an interpolant, if M_min ≤ n − 1 = 22; M_min and the gap n − M_min are reported per node |
| twin mutations | `--mutate=arccol` (the arc basis' column m = 0 at order 20 times 1 + 10⁻⁸) must make C0 fail for the arc basis at every node, and `--mutate=chordcol` for the chord basis; each run exits 1 |
| twins_real | only if C0 and C1 pass on the plants. Per node, M_min and M_lo of the chord, arc and smooth twins of the real σ₀–σ₂₂ (J 1250). If C1 fires on real data, the work stops. A class counts as preferred by term count only if its M_min is smaller by at least 3 at every node; J 1500 at ω/ω∞ = 1.00 is context |
| S_gap | N_hi/N_lo − 1 ≤ 10⁻⁴ for every target, n and node |
| S_valid | the explicit twin's χ recomputed at 250 digits with the 250-digit basis is at most 1 + 10⁻⁶, and N_lo recomputed at 250 digits with the same multipliers agrees within 10⁻⁶ relative |
| S0 calibration | chord2's smallest twin lies within 10% of chord2's own size N_own (its own 6 coefficients): N_lo ≥ 0.9 N_own and N_hi ≤ 1.1 N_own, at n = 23 and 31 and every node |
| size mutation | `--mutate=scale` (chord2's σ_k × 1.25 with its errors kept) must make S0 fail at every n and node; the run exits 1 |
| separation | at n = 31: ρ_hi = N_hi(arcjump)/N_lo(chord2) and ρ_lo = N_lo(arcjump)/N_hi(chord2). If ρ_hi ≤ 3 at every node, no size prior separates them, and that is the answer. If ρ_lo > 3 at every node, a size prior of factor 3 separates them. Otherwise the verdict is mixed. n = 23 is reported the same way |
| size_real | only if S_gap, S_valid and S0 pass and ρ_lo > 3 at every node at n = 23: the real series' smallest chord twin at n = 23, with ρ_real = N(real)/N(chord2) per node read against 3. Otherwise there is no real size run |
| context | the ridge route, N at M = 50, the peak density and largest \|c_m\| of each smallest twin, and the plant arc's N, reported and not judged |

The selftest (`python3 pade_twin_size.py --selftest`) checks four things. Its mutations `upoly` (dγ/ds × (1 + 10⁻¹⁰)
in the u-polynomial) and `radius` (the solver's polydisc radius 1.05) each make it fail.

1. The u-polynomial moments on the chord agree with the Beta moments of §7.1 to 5×10⁻¹⁰⁰ for m < 50, k < 31
   (`upoly` gives 10⁻¹⁰).
2. The exact stepped-arc moments agree with the plant's tanh-sinh moments to 1.5×10⁻⁵⁸ for m, k < 23 (`upoly` gives
   3×10⁻¹⁰).
3. On a planted polydisc problem with a closed-form answer, Q⋆ = 5.5625, and AA^H's eigenvalues spread over
   10⁻⁴⁰–10⁴⁰, the barrier and the dual both return Q⋆ to 1.4×10⁻¹¹, and the twin has χ ≤ 1 (`radius` gives 4.84).
4. A planted 8-term chord density (c_m = 0.8^m e^{im}, #670's) has a smallest twin no larger than itself, with the
   bracket closed to 5×10⁻¹² and χ ≤ 1 at 250 digits.

Seen before the freeze, and disclosed. These are development runs on the planted chord densities of #670 only, not on
the plants judged here, at ω/ω∞ = 1.00.

- The 8- and 12-term densities' smallest twins are 0.962–0.966 times their own norms, at n = 23 and 31 and M = n, 40,
  50 and 60, with 11–12 of the n constraints active.
- M = 40 and M = 60 agree to 1×10⁻⁵, which fixed M = 40.
- With the radius 1.05 instead of 1 (the selftest's mutation), the 8-term density's smallest twin shrinks by only
  3×10⁻⁵. So the size reflects what the data determine, not the error level.
- The ridge route came within 3×10⁻⁴ of the exact minimum.

### 8.3 Results

All runs used one process under `nice -n 10`, single-threaded, 2026-11-13 10:10–10:33 UTC, with `pade_twin_size.py`
at f2926c0c. The records are in the raw-data repository's `I669-mac/` (31f549f6).

| check | result | verdict |
|---|---|---|
| selftest, and its mutations `upoly`, `radius` | exit 0, and 1, 1 | OK, both fire |
| C0, own class at M = 6 | χ = 2.5×10⁻³⁷ to 1.5×10⁻³⁶ for all three classes at every node | OK |
| `--mutate=arccol`, `chordcol` | χ = 1.6–2.9×10³ (arc) and 0.9–1.1×10⁴ (chord) for the mutated basis at every node, the others unchanged; exit 1 | both fire |
| C1 on the plants | 150 and 250 digits give the same χ on every scan | OK |
| C2, the chord twin of arcjump | M_min = 19 at every node, as #670 | OK |
| both ways, M_min ≤ 22 | 18 at every node | holds |
| C1 on the real series | fired at the first real scan (8.4) | BAD, the real stage stopped |
| S_gap, S_valid | gaps at most 2.5×10⁻¹¹; χ at 250 digits below 1 by 1.8×10⁻¹¹ or more, and N_lo unchanged | OK |
| S0, chord2's smallest twin within 10% of its own size | N/N_own = 0.56–0.60 at every n and node | BAD |
| `--mutate=scale` | N/N_own = 0.70–0.75, S0 fails; it fails without the mutation too, so this shows nothing | uninformative |
| separation at n = 31 | ρ = 0.99–1.59 | no size prior separates |

#### The twin both ways (n = 23)

M_min and M_lo agree in every scan, so each number is the exact smallest size. The largest |c_m| and the peak density
are those of the least-squares twin at M_min.

| twin | M_min at ω/ω∞ 0.99, 1.00, 1.01 | largest \|c_m\| | peak density |
|---|---|---|---|
| stepped-arc twin of chord2 | 18, 18, 18 | 49–64 | 2.66–2.71 |
| smooth-arc twin of chord2 (context) | 14, 14, 14 | 19–22 | 2.36–2.38 |
| chord twin of arcjump | 19, 19, 19 | 1160–1520 | 7.0–9.5 |
| chord2 itself | 6 | 27–30 | 2.87–3.00 |

#### The smallest chord twin by coefficient norm (M = 40, F = 1)

N is given to four digits. N_lo and N_hi agree to 2.5×10⁻¹¹ in every case, so N is the exact minimum.

| ω/ω∞ | n | chord2's own N_own | chord2 | arcjump | arc | ρ = arcjump / chord2 |
|---|---|---|---|---|---|---|
| 0.99 | 23 | 43.83 | 25.04 | 36.04 | 27.41 | 1.44 |
| 0.99 | 31 | 43.83 | 26.27 | 41.77 | 28.59 | 1.59 |
| 1.00 | 23 | 45.94 | 26.00 | 31.11 | 27.69 | 1.20 |
| 1.00 | 31 | 45.94 | 27.24 | 35.22 | 28.85 | 1.29 |
| 1.01 | 23 | 48.93 | 27.31 | 25.46 | 27.95 | 0.93 |
| 1.01 | 31 | 48.93 | 28.60 | 28.30 | 29.13 | 0.99 |

The same twins, context:

| ω/ω∞ | n | peak density: chord2 own / chord2 / arcjump / arc | largest \|c_m\|: chord2 own / chord2 / arcjump |
|---|---|---|---|
| 0.99 | 23 | 2.87 / 3.75 / 10.91 / 3.18 | 26.6 / 11.5 / 14.9 |
| 0.99 | 31 | 2.87 / 3.30 / 12.34 / 3.80 | 26.6 / 12.3 / 17.3 |
| 1.00 | 23 | 2.92 / 3.63 / 9.22 / 3.09 | 27.8 / 11.9 / 12.2 |
| 1.00 | 31 | 2.92 / 3.33 / 10.52 / 3.92 | 27.8 / 12.6 / 14.1 |
| 1.01 | 23 | 3.00 / 3.60 / 7.89 / 3.17 | 29.5 / 12.4 / 9.2 |
| 1.01 | 31 | 3.00 / 3.33 / 8.67 / 3.83 | 29.5 / 13.1 / 10.4 |

- 12–15 of the n residual constraints are active at each minimum.
- M = 50 changes N by at most 5×10⁻⁵ at ω/ω∞ = 1.00.
- The ridge route's best twin is 0.4–0.6% above the minimum for chord2 and arc, and 1.2–2.0% above it for arcjump.

### 8.4 The real series: C1 fired, so the real stages stopped

The first real scan was the chord twin of the real σ₀–σ₂₂ at ω/ω∞ = 0.99. It has M_min = 23 = n. At M = 22, χ is
9.7×10⁴, the same at both precisions. At M = 23 the least-squares twin is the interpolant, so χ is rounding noise, at
2.2×10⁻¹⁰⁷ with 150 digits and 2.6×10⁻²⁰⁷ with 250. C1 compares those two relatively, so it fired, and by the frozen
rule the real stage stopped there. No other real scan was run, and the real size stage was not run either.

The cause was read from `twins_real.json`, without a new run. C1's relative test means nothing when χ is zero to
working precision, and that happens only when M_min = n. That is a defect of the criterion, not a loss of precision.
The criterion was not changed and the stage was not rerun. One possible amendment, for the coordinator to decide: at
M = n, require χ ≤ 10⁻³⁰ at both precisions instead.

The scan's other rows are unaffected, since C1 holds at M = 22. **No chord twin with fewer than 23 terms reproduces the
real σ₀–σ₂₂ at ω/ω∞ = 0.99**, while the arc plant needs 19. At 20, 21 and 22 terms χ is 1.4×10⁷, 1.3×10⁶ and 9.7×10⁴.
The 23-term interpolant has largest |c_m| = 1.4×10¹⁵. That is one node and one class only, and it is not yet a result.

### 8.5 What this means

- **The term-count bound holds both ways.** A function with log branch points along the arc reproduces chord2, which
  has two branch points, with 18 terms. A chord function reproduces arcjump with 19. So each class mimics the other
  with 18–19 terms at the measured errors.
- **The least-squares twins differ in size, but the smallest twins do not.** The least-squares chord twin of arcjump
  has coefficients 39–57 times chord2's and a peak density 2.3–3.3 times chord2's. The stepped-arc twin of chord2 has
  coefficients about twice chord2's and a peak density below chord2's. Minimised exactly, though, the smallest chord
  twin of arcjump has a coefficient norm 0.93–1.59 times chord2's smallest, and its largest |c_m| is 9–17. So the large
  coefficients of the least-squares twins of §6.3 and §7.3 lie in directions the data do not see.
- **The coefficient norm fails the calibration.** chord2's own six coefficients have a norm 1.7–1.8 times its smallest
  twin's, so S0 fails at every n and node, and the coefficient norm does not measure the density's own size. The
  smallest twins lower the coefficients by raising the density: their peak is 3.3–3.8, against chord2's 2.9–3.0. The
  norm weights the polynomial factor, which can be large near the far end, where (1 − s)^ex hides it.
- **No coefficient-norm prior separates a chord from an arc, by the frozen rule.** ρ is at most 1.59 at n = 31. This
  verdict does not depend on S0. arcjump's smallest chord twin, at 25–42, is smaller than chord2's own coefficient
  vector, at 44–49, at every n and node. So a prior on ‖c‖ loose enough to admit chord2 admits a chord twin of the arc
  plant. The smooth plant arc's smallest twin is 1.02–1.10 times chord2's.
- **The peak density is still open.** The coefficient-norm minimisers of arcjump peak at 7.9–12.3. The least-squares
  twins of #670 at n = 31 peak at 7.5–11.0, which is 2.5–3.8 times chord2's own peak. So at n = 31 a twin whose peak is
  at most 3 times chord2's is known only at ω/ω∞ = 1.01. The smallest peak is also a convex problem, and it was not
  computed. A peak-density prior could therefore separate them by a factor of at most 2.5–3.8 at n = 31.
- **Status.** Everything here is numerical evidence on plants. The real series' only scan so far says that no chord
  twin of fewer than 23 terms fits it at ω/ω∞ = 0.99 (8.4).

### 8.6 Proposed text for proof/D_entire.md

In 7.4, after the bullet "More coefficients would not separate them either (#670)":

```diff
+- **Nor would a prior on the coefficients' size (#669).** Minimised exactly over the twins with χ ≤ 1, the smallest
+  chord twin of the arc plant has a coefficient norm 0.93–1.59 times chord2's smallest, at 23 and 31 coefficients.
+  It is smaller than chord2's own coefficient vector at every node (notes/PADE_FAR_END.md §8). That measure fails its
+  calibration, since chord2's own coefficients have 1.7–1.8 times its smallest twin's norm, but the comparison with
+  chord2's own coefficients does not need it. The other way round, a density on the arc with log branch points along
+  it reproduces chord2 with 18 terms. Whether a prior on the peak density separates them is open, since the known
+  chord twins of the arc plant peak at 2.3–3.8 times chord2's density.
```

## 9. The real twins with C1 amended at M = n, and the smallest chord twin by peak density (#672)

Part 1 reruns §8's twin scans on the real σ₀–σ₂₂, which stopped on C1 (§8.4). Part 2 minimises the chord twin's peak
density instead of its coefficient norm.

### 9.1 The amendment of C1 (frozen)

Written into `pade_twin_size.py`'s `FROZEN` (`C1_amended_672`, `mutation_C1_672`) and here before `twins` and
`twins_real` were rerun. It is the coordinator's amendment, and no other criterion of §8.2 changes.

| check | criterion |
|---|---|
| C1 below n | unchanged: at M_min − 1 and M_min, χ at 250 digits agrees with 150 digits within 10⁻³ relative |
| C1 at M = n | χ ≤ 10⁻³⁰ at both 150 and 250 digits |
| a singular check | a 250-digit fit that mpmath finds numerically singular counts as χ = ∞, so C1 fails |
| mutation | `twins_real --mutate=c1dup` replaces column n − 1 of the 250-digit bases by column n − 2. It must make the amended C1 fire on every scan with M_min = n and leave the scans with M_min < n passing. The run judges C1 only, does not stop when it fires, and exits 1 |

Why the amendment. At M = n the least-squares twin is the interpolant, so χ is rounding noise at each precision
(2.2×10⁻¹⁰⁷ and 2.6×10⁻²⁰⁷ in §8.4), and their relative difference measures nothing. What can still go wrong at M = n
is a fit that does not interpolate, and the absolute bound catches that.

Why this mutation. A column multiplied by 1 + 10⁻⁸, as `arccol` does, leaves the 250-digit system square and
nonsingular, so the fit still interpolates at M = n and χ stays at rounding noise. Only a basis that cannot interpolate
can make the amended C1 fire. A duplicated last column is such a basis, and it leaves every row below M = n unchanged.
Before the freeze, this mechanism was tried on the plant arcjump at ω/ω∞ = 0.99 in the chord basis: χ at M = 22 stayed
2.7×10⁻⁷, and at M = 23 mpmath's QR reported the matrix numerically singular. Perturbing the last column toward its
neighbour by 10⁻¹⁵⁰ to 10⁻²⁴⁵ did the same.

### 9.2 Results, part 1: no class reproduces the real series with fewer than 23 terms

All runs used one process under `nice -n 10`, single-threaded, 2026-11-13 10:51–10:57 UTC, with `pade_twin_size.py` at
2f6e3d6d (the diagnostic at bc8bf51d). The records are in the raw-data repository's `I672-mac/`.

| check | result | verdict |
|---|---|---|
| `twins`, the plants rerun | the same M_min, M_lo and χ as §8.3 in every scan; C0, C1 and C2 pass; exit 0 | OK |
| `twins_real`, amended C1 | every scan has M_min = n = 23. Below n the two precisions give the same χ; at M = n, χ is 3×10⁻¹⁰⁸ to 2×10⁻¹⁰⁷ at 150 digits and 1×10⁻²⁰⁸ to 3×10⁻²⁰⁷ at 250; exit 0 | OK |
| `twins_real --mutate=c1dup` | the amended C1 fires at M = n in all 9 scans (the 250-digit fit is singular), and the M = 22 rows still agree; exit 1 | fires |

χ of the least-squares twin of the real σ₀–σ₂₂ (J 1250) at 22 terms. M_min = M_lo = 23 in every case, so no twin with
fewer than 23 terms exists in any class, by the bound of §7.1.

| ω/ω∞ | chord | stepped arc | smooth arc |
|---|---|---|---|
| 0.99 | 9.7×10⁴ | 1.24×10⁵ | 1.27×10⁵ |
| 1.00 | 9.1×10⁴ | 1.15×10⁵ | 1.18×10⁵ |
| 1.01 | 8.6×10⁴ | 1.06×10⁵ | 1.08×10⁵ |
| 1.00, J 1500 (context) | 9.1×10⁴ | 1.15×10⁵ | not run |

- **No class reproduces the real series with fewer terms than coefficients.** The chord, the stepped arc and the
  smooth arc each need all 23 terms, at every node, where the plants' twins need 14–19 (§8.3). By the frozen rule
  neither the chord nor the arc is preferred by term count. The chord fits best at 22 terms, by a factor 1.2–1.3, at
  every node.
- **Where the misfit sits (post-freeze diagnostic, `twins_jdiag`, ω/ω∞ = 1.00).** At 22 terms the residual is below
  one error unit for k ≤ 10 and 38–46 units at k = 11. It peaks at k = 17 (0.9–1.2×10⁵ units) and falls to 130–180
  units at k = 22. The three classes have the same profile.
- **What the twins share.** Every class here has the plants' end points P0 and κ⋆, their exponent β − 1 and their
  zero factor, which were matched to σ₀–σ₁₂ (§2.2). So the result says that no density of up to 22 terms with those
  end points and that exponent fits σ₁₁–σ₂₂ within the measured errors. It does not say which ingredient fails. One
  candidate is the far end, which §4 and D_entire 7.4 suggest may lie past κ⋆.

#### Discrepancies found on the way (reported, not fixed)

- **The real series is held at 53 bits.** `pade_twin_count.real_sig()` reads the J 1250 files at the precision in
  force when it is first called, which is mpmath's default 53 bits in `twins_real` (and in #669's run). The values are
  then off their strings by up to 7.5×10⁻¹⁷ relative, which is 10⁹ times the measured error at k = 1. Read at 150
  digits instead, the chord, arc and smooth scans give the same M_min, and χ at M = 18–22 agrees to four digits
  (`twins_jdiag`). So the result above does not depend on it.
- **The files' strings are coarser than their errors at low order.** Re σ_k has 20 significant digits for k = 1–8,
  a rounding of up to 5×10⁻²⁰ relative, while the measured errors are 3.3×10⁻²⁶ to 2.6×10⁻²¹ there. The fits treat the
  strings as exact. Since the misfit sits at k ≥ 11, this does not move the twin scans either.
- **The J 1500 line of `twins_real` is an artifact.** It compares J 1500 read at 60 digits with J 1250 held at 53 bits,
  and so it reports χ = 1.7×10⁹, at k = 1. Read at 150 digits, the two files agree exactly at k ≤ 9, and they differ by
  at most 1.0 error unit, at k = 16 (`twins_jdiag`). With err_k widened to the J difference, every class still needs
  23 terms.

### 9.3 Part 2: method

`solver/inner_amp/pade_twin_peak.py`. The twin is §8.1's chord twin with M = 40 terms and #670's errors (F = 1). Its
size is now the peak density on #548's grid, P(c) = max_j |φ(s_j)| with φ(s) = (1 − s)^ex Σ_m c_m T_m(2s − 1) and
s_j = j/200, j < 200.

- **The problem.** With A and b as in §8.1 and Φ the matrix of φ on the grid, P⋆ = min over c of max_j |(Φc)_j|
  subject to |(Ac − b)_k| ≤ 1 for every k. Each modulus of a complex number is a second-order cone, so this is a
  convex cone program.
- **Coordinates.** A = U S V by mpmath's SVD at 150 digits. Along a singular direction with s_i ≥ 1 the unknown is the
  residual it causes, along one with s_i < 1 and along the null directions it is the coefficient itself. In these
  unknowns every entry of the problem is at most of order one, so it is solved in double precision. The start is the
  ridge twin with ‖residual‖₂ = 1/2.
- **Solver.** A log-barrier method (Boyd and Vandenberghe 2004, ch. 11) with damped Newton steps, after the unknowns
  are whitened by the eigensystem of their Gram matrix. Directions below 10⁻¹³ of the largest singular value, which
  move neither the density nor a residual, are dropped. The polydisc radius is 1 − 10⁻⁹, so the explicit twin has
  χ < 1.
- **Arithmetic.** Every step that feeds a result is in double-double or exact: the plant fit and the error model
  (`la.lstsq`, `la.polyfit`, `la.flog`), the whitening (multidouble's `dd_eigh`), the barrier's Newton steps, centred to
  a decrement of at most 10⁻²⁴, and each twin's peak on the finer grids (Clenshaw at 60 digits). So the stage gives the
  same bits on every machine. In float64 it did not: the plant fit's least squares is off by up to 1.4×10⁻¹² in digits
  that differ between LAPACKs, and P_lo moves by about 10⁹ times a change in its data.
- **The bracket.** P_hi is the peak of an explicit twin, rebuilt at 150 digits, whose χ is recomputed from its
  coefficients at 150 digits and, with the 250-digit basis, at 250. P_lo is a dual bound (ibid. ch. 5). For any λ with
  ‖λ‖₁ = 1 and Φ^H λ = A^H μ, every twin has max_j |(Φc)_j| ≥ Re μ^H (b + r) ≥ Re μ^H b − ‖μ‖₁. λ comes from the
  barrier's last three centred stages. It is projected at 150 digits so that μ exists exactly, removing its part along
  the null directions and along those with s_i below a threshold (10⁻² to 10⁻¹², or none). Every such bound is valid,
  and P_lo is the largest.
- **Context.** A grid of 200 points leaves room between its points. The minimiser can bulge between s = 0 and 0.005,
  and its polynomial factor can grow near s = 1, where (1 − s)^ex hides it. So the same minimisation is repeated on
  s = j/1000, and each twin's peak is also given on s = j/2000. Neither is judged.

### 9.4 Part 2: frozen criteria

Written into `pade_twin_peak.py`'s `FROZEN` and here before the `peak` and `peak_real` stages were first run.

| check | criterion |
|---|---|
| planted (selftest) | (1) a separable problem hidden by a random unitary rotation, with weights 10⁻³⁰–10³⁰, P⋆ = max_k (\|b_k\| − 1)/s_k = 3.1; (2) the Chebyshev problem on a grid holding the 11 extrema of T₁₀, one constraint \|S 2⁹ c₁₀ − S\| ≤ 1 with S = 100, P⋆ = (1 − 1/S) 2⁻⁹. Each needs P_hi and P_lo within 10⁻⁶ of P⋆, each on its side, and χ ≤ 1. (3) #670's planted 8-term chord density at ω/ω∞ = 1.00, n = 23: P_lo ≤ P_hi ≤ its own peak, P_hi/P_lo − 1 ≤ 0.01, χ ≤ 1 + 10⁻⁶ at 250 digits |
| selftest mutations | `radius` (polydisc radius 1.05), `noproj` (λ not projected) and `dual` (the bound's −‖μ‖₁ dropped) each make the selftest fail |
| P_gap | P_hi/P_lo − 1 ≤ 0.01 for every target, n and node |
| P_valid | P_lo ≤ P_hi (1 + 10⁻¹²); the explicit twin's χ at 250 digits ≤ 1 + 10⁻⁶; P_lo recomputed at 250 digits from the same λ within 10⁻⁶ relative |
| P0 calibration | chord2's smallest peak lies within 10% of its own peak P_own (its 6-term density on the same grid): P_lo ≥ 0.9 P_own and P_hi ≤ 1.1 P_own, at n = 23 and 31 and every node |
| P0 mutation | `peak --mutate=scale` (chord2's σ_k × 0.75, its errors kept) must make P0 fail at every n and node; the run exits 1 |
| separation | §8.2's factor-3 rule on the peak. At n = 31, ρ_hi = P_hi(arcjump)/P_lo(chord2) and ρ_lo = P_lo(arcjump)/P_hi(chord2). If ρ_hi ≤ 3 at every node, no peak prior separates them, and that is the answer. If ρ_lo > 3 at every node, a peak prior of factor 3 separates them. Otherwise the verdict is mixed. n = 23 is reported the same way |
| peak_real | only if P_gap, P_valid and P0 pass and ρ_lo > 3 at every node at n = 23: the real series' smallest peak chord twin at n = 23, with ρ_real = P(real)/P(chord2) read against 3. Otherwise there is no real run |
| context | the grid s = j/1000 with the same rule and chord2's ratio to its own peak there; each twin's peak on s = j/2000, its coefficient norm and largest \|c_m\|; the active constraints; the plant arc; arcjump against chord2's own peak; M = 50 at ω/ω∞ = 1.00. Reported, not judged |

`scale` fires by construction, since chord2's own density is a twin of itself: the scaled target's smallest peak is
at most 0.75 P_own. It shows that the comparison can fail, not that P0 is sensitive.

Seen before the freeze, and disclosed. These are development runs on the planted problems and on #670's 8-term chord
density only, not on chord2, arcjump or arc.

- On the 8-term density at n = 23 the smallest peak is 3.349 against its own 3.721, a ratio of 0.90. Its twin has
  ‖c‖ = 2.3×10⁷, and its peak on s = j/2000 is 5.53, at s = 0.0015, between the first two grid points. That is why the
  finer grid is reported as context.
- The first version of the solver used the least-norm interpolant as its start and stopped on its Newton step limit,
  which gave a bracket of 41% on that density. The ridge start, the whitening and the damped steps fixed both.
- `noproj` passes the two closed-form problems, whose duals are accurate without the projection. It fails only on the
  8-term density, where its "bound" exceeds the explicit twin's peak.

### 9.5 Results, part 2

All runs used one process under `nice -n 10`, single-threaded, 2026-11-13 11:18–11:47 UTC, with `pade_twin_peak.py`
at 15a53292. The records are in the raw-data repository's `I672-mac/` (13ae7a4). The selftest margins, P_gap's lower end
and the second table are requoted from the rerun with the arithmetic above (#1167, `I1167-win2/pade3`). Its peak stage
gives the same floats, timings apart, on win2 under two OpenBLAS kernels and on macOS (arm64, `I1167-mac/pade_peak3`).
Float64 had the margins at 6.8×10⁻¹⁰ and 2.0×10⁻⁸ (selftest), P_gap's lower end at 3.4×10⁻⁵, and P_lo differed
between machines by up to 2.0×10⁻⁴ relative.

| check | result | verdict |
|---|---|---|
| selftest | separable problem within 3.3×10⁻¹⁰, Chebyshev problem within 3.3×10⁻¹¹, the 8-term density bracketed to 3.3×10⁻⁶; the whitening basis moved by 10⁻¹⁶ changes P_lo by 2.2×10⁻¹⁶ and P_hi by 0; numpy's fits moved by 4×10⁻¹⁶ change no data; exit 0 | OK |
| selftest `--mutate=radius`, `noproj`, `dual`, `f64data`, `floatdata` | exit 1 each | all fire |
| P_gap | P_hi/P_lo − 1 is 6.2×10⁻⁷ to 6.8×10⁻³, largest for arcjump at n = 31 | OK |
| P_valid | P_lo < P_hi everywhere; χ at 250 digits at most 0.999999999; P_lo at 250 digits equal to 150 in double precision | OK |
| P0, chord2's smallest peak against its own | 0.922–0.929 at every n and node | OK |
| `peak --mutate=scale` | P/P_own = 0.691–0.697, P0 fails at every n and node; exit 1 | fires |
| separation at n = 31 | ρ = 1.45–1.82 | no peak prior separates |
| `peak_real` | refused by its frozen rule, since ρ_lo ≤ 3 at n = 23; exit 1 | not run |

The smallest peak density of the chord twin on s = j/200, as the bracket [P_lo, P_hi] rounded to three decimals. ρ is
arcjump's smallest against chord2's smallest, from ρ_lo to ρ_hi.

| ω/ω∞ | n | chord2's own peak | chord2 | arcjump | arc | chord2 / own | ρ | arcjump / chord2's own |
|---|---|---|---|---|---|---|---|---|
| 0.99 | 23 | 2.870 | 2.654 | 4.413 | 2.461 | 0.925 | 1.663 | 1.54 |
| 0.99 | 31 | 2.870 | 2.667 | 4.810–4.843 | 2.467 | 0.929 | 1.804–1.816 | 1.69 |
| 1.00 | 23 | 2.922 | 2.699 | 4.089 | 2.529 | 0.924 | 1.515 | 1.40 |
| 1.00 | 31 | 2.922 | 2.711 | 4.395–4.404 | 2.537–2.538 | 0.928 | 1.621–1.625 | 1.51 |
| 1.01 | 23 | 2.998 | 2.763 | 3.831 | 2.647 | 0.922 | 1.387 | 1.28 |
| 1.01 | 31 | 2.998 | 2.776 | 4.023–4.045 | 2.658 | 0.926 | 1.449–1.457 | 1.35 |

Context, not judged:

- **The finer grid.** On s = j/1000 every minimum is within 0.2% of the one above, chord2's ratio to its own peak is
  again 0.92–0.93, and ρ at n = 31 is 1.45–1.82. The twins found on s = j/200 do bulge between its points, mostly at
  s = 0.0125: on s = j/2000 they peak 7–25% above their grid peak, and 56% above it for arc at ω/ω∞ = 1.01, n = 31.
  The twins found on s = j/1000 stay within 2.7% of theirs.
- **Their coefficients are huge.** ‖c‖ is 5×10⁶ to 2×10⁷ for every smallest-peak twin. These coefficients make a
  polynomial that is large only near s = 1, where (1 − s)^ex hides it from both the grid and the moments. So the peak
  and the coefficient norm of §8 measure different things.
- **M = 50 at ω/ω∞ = 1.00** lowers chord2's and arc's smallest peaks by 0.16–0.28%, and arcjump's by 1.7%.
- **Active constraints.** 31–38 grid points and 10–14 of the n residuals are active at each minimum.

### 9.6 What this means

- **No twin class reproduces the real series with fewer terms than coefficients.** The chord, the stepped arc and the
  smooth arc each need all 23 terms at every node, while each plant has a twin of 14–19 terms in another class. The
  classes share the plants' end points, exponent and zero factor, so the real σ₁₁–σ₂₂ are not of that form at the
  measured errors. Which ingredient fails is not determined here. By term count, neither the chord nor the arc is
  preferred.
- **The peak density passes the calibration that the coefficient norm failed.** chord2's smallest twin peaks at
  0.92–0.93 of chord2's own density, so at 23 or 31 coefficients no chord twin of chord2 peaks more than 8% below
  chord2 itself. By coefficient norm the smallest twin was 40–44% below chord2's own (§8.5).
- **No prior on the peak separates a chord from an arc, by the frozen rule.** The arc plant's smallest chord twin
  peaks at 1.45–1.82 times chord2's smallest at n = 31, and 1.39–1.66 at n = 23. Against chord2's own density it is
  1.28–1.69. So a prior would have to cap the peak within a factor 1.3–1.7 of the true density's, which supposes the
  density's size known to that accuracy. With 8 more coefficients the margin grows by 5–9%, with their errors
  extrapolated (§7.1).
- **A smooth density on the arc has a chord twin smaller than chord2.** The plant arc's smallest chord twin peaks at
  0.92–0.96 times chord2's smallest, and 0.86–0.89 times chord2's own density.
- **Status.** Numerical evidence on plants, with exact brackets for each minimum (within 0.7%) at the measured errors
  and #670's extrapolated ones. The real series was not run in part 2, by the frozen rule.

### 9.7 Proposed text for proof/D_entire.md

In 7.4, replacing the last three sentences of the bullet "Nor would a prior on the coefficients' size (#669)" and
adding two bullets after it:

```diff
   chord2's own coefficients does not need it. The other way round, a density on the arc with log branch points along
-  it reproduces chord2 with 18 terms. Whether a prior on the peak density separates them is open, since the known
-  chord twins of the arc plant peak at 2.3–3.8 times chord2's density. On the real series at ω/ω∞ = 0.99, no chord
-  twin with fewer than 23 terms reproduces σ₀–σ₂₂ (χ 9.7×10⁴ at 22 terms), where the arc plant needs 19; one node,
-  and the real stage stopped there on a control (§8).
+  it reproduces chord2 with 18 terms.
+- **Nor would a prior on the peak density (#672).** Minimised exactly on #548's grid, chord2's smallest chord twin
+  peaks at 0.92–0.93 times chord2's own density, so this measure passes the calibration that the norm failed. The arc
+  plant's smallest chord twin peaks at only 1.45–1.82 times chord2's at 31 coefficients and 1.39–1.66 at 23, so by
+  the factor-3 rule no peak prior separates them (notes/PADE_FAR_END.md §9). A grid five times finer moves these
+  minima by at most 0.2%.
+- **The real series has no short twin in any of these classes (#672).** No chord, stepped-arc or smooth-arc density
+  with the plants' end points P0 and κ⋆ and their exponent reproduces the real σ₀–σ₂₂ with fewer than 23 terms, at any
+  node (χ 0.9–1.3×10⁵ at 22 terms), while each plant has a twin of 14–19 terms in another class. The misfit sits at
+  σ₁₁–σ₂₂. Which ingredient fails, the far end or the exponent, is not determined (notes/PADE_FAR_END.md §9.2).
```

## 10. Precision of the real inputs (#683)

The scripts of sections 1–9 read the real σ₀–σ₂₂ from the strings (`sigma_str`) of the scan files, which carry 20
significant digits. #672 found that `pade_twin_count.real_sig()` held them at mpmath's default 53 bits (§9.2).
`solver/inner_amp/sigma_load.py` now parses them at 300 digits for every caller, inside `mp.workdps` and never through a
float. `solver/inner_amp/pade_precision.py` measures what the earlier loading did, and what the strings' own rounding
leaves. All runs used one process under `nice -n 10`, single-threaded, 2026-11-13 12:13–12:28 UTC. The records are in
the raw-data repository's `I683-mac/` (839141d).

### 10.1 The callers

Each row is a stage that loaded the real series, with the precision its strings were parsed at before #683. Every row
now parses at 300 digits.

| entry point | stages (task) | parsed at | what the values feed |
|---|---|---|---|
| `pade_geometry.load_scan` | `pade_geometry.py plants` (#541) | 53 bits | the plants' template σ₀–σ₁₂ |
| | `pade_geometry.py real` and `selftest` (#541) | 60 digits | the real [k/k] poles at 120 digits; the selftest's template |
| | `pade_farend.py`, every stage (#547), and `pade_farend_diag.py` | 100 digits | the plants' template; the real DA2 at 100 digits |
| | `pade_chord_arc.py`, every stage (#548) | 100 digits | the plants' template |
| | `pade_twin_size.py twins_real`, its J 1500 context line (#669, #672) | 60 digits | J 1500 against J 1250 |
| | `twins_jdiag` and `peak_real` (#672) | 150 digits, explicitly | a diagnostic; a gated stage, not run |
| `pade_twin_count.real_sig` | `pade_twin_count.py` (#670), `pade_twin_size.py twins` and `size` (#669, #672), `pade_twin_peak.py` (#672) | 53 bits | the plants' template |
| | `pade_twin_size.py twins_real` (#669, #672) | 53 bits | the targets of the real twin fits at 150 and 250 digits |
| `planted_plants.load_real` | the P-ARC families (#541's `repo-arc` and `repo-chord`; notes/PLANTED_SELECTION.md) | 50 digits | their template |
| `sigma_err_fit.recompute`, through `pade_geometry.noise_eps` | every stage with the measured errors | 40 digits | \|σ_k\| as a double, in err_k only; not switched |

`twins_jdiag` keeps its 53-bit reading, now explicit (`sigma_load.load_scan(..., prec=53)`), since it documents #672's
values. The other loaders of the scan files lie outside these scripts and were not switched. They parse at their
module's 30–80 digits, above the strings' 20 (`solver/proof/exact_sigma.py --borel`, `entire_cert.py`,
`homega_interp.py`, `feasibility.py`, `zero_selection.py`, `planted_estimators.py`, `solver/plot_selection.py`,
`solver/harmony/stokes/`, `solver/independent_second_zero/`), or they use doubles by design (`trunc_seq_M7.py`,
`fit_arc.py`, `check_numbers.py`).

### 10.2 The load check

`python3 sigma_load.py --check` calls each entry point at mpmath's default 53 bits, as a script's first load does. Every
nonzero component of every loaded σ_k must equal its string, parsed again at 600 digits, within 10⁻¹⁰⁰ relative. It
covers the J 1250 files at the three nodes, the J 1500 file and the `scan25phys` files of the P-ARC families.

| run | largest relative error | verdict |
|---|---|---|
| `--check` | 6.0×10⁻³⁰² to 8.6×10⁻³⁰² on every path; exit 0 | OK |
| `--check --mutate=53bit`, the loader parsing at 53 bits | 6.9×10⁻¹⁷ to 1.1×10⁻¹⁶ on every path; exit 1 | fires |

### 10.3 What a 53-bit template did to the plants

The plants' c_m are a least-squares fit in double precision to the real σ₀–σ₁₂ (§2.2), so the template's precision
enters through the rounding of the fit's inputs. `pade_precision.py plants` refits chord2, arcjump and arc
(`pade_farend.FarPlant`) and chord2 and arcjump (`pade_geometry.Plant`) at each node, with the template parsed at 53
bits, 60 digits and 100 digits, against 300 digits.

| template | c_m that differ | largest change of c_m | of σ₀–σ₃₀ | of σ₁–σ₂₂, in error units |
|---|---|---|---|---|
| 60 or 100 digits | 0 of 6, every plant and node | 0 | 0 | 0 |
| 53 bits | 6 of 6, every plant and node | 1.0×10⁻¹³ to 3.4×10⁻¹² relative | 2.5×10⁻¹⁴ to 3.8×10⁻¹³ relative | 1.3–5.1×10¹⁰ |

So the plants of #547 and #548 are unchanged, and those of #541, #669, #670 and #672 change at about 10⁻¹³ relative.
Before #683, `pade_twin_count.py`'s chord2 was therefore a different function from `pade_farend.py`'s, by 10¹⁰ error
units at low order. Now they are the same. Both are plants of the same family, so this is a change of plant, not an
error. What it does downstream is in 10.4.

### 10.4 Reruns at full precision

Each stage below was rerun with its own script and compared, number by number, with its stored record
(`pade_precision.py compare`, `I683-mac/compare/`). At M = n the twin is the interpolant and its χ is rounding noise,
so those rows and C1's ratios there are left out (`--skip`).

| stage | record | numbers that differ | largest relative change |
|---|---|---|---|
| `pade_farend.py real` | `I547-mac/real.json` | 0 of 305 | 0 |
| `pade_farend_diag.py` | `I547-mac/diag_post_freeze.json` | 0 of 675 | 0 |
| `pade_geometry.py real`, frozen and `--noise=measured` | `I541-mac/real*.json` | 39 of 1736, all of them distances to the plants in the verdict | 6.8×10⁻¹¹ |
| `pade_geometry.py plants`, frozen and `--noise=measured` | `I541-mac/plants*.json` | 3294 of 4367, and 3682 of 4808 | 6.6×10⁻⁹ (a pole offset of 5.6×10⁻⁵); 1.5×10⁻⁶ for a noise spread |
| `pade_twin_size.py twins`, the plants | `I672-mac/twins_plants.json` | 800 | 3.6×10⁻¹² |
| `pade_twin_size.py twins_real` | `I672-mac/twins_real.json` | 783 | 5.1×10⁻⁸ |
| its J 1500 context line | the same | | χ 1.7×10⁹ → 1.01, at k = 16 |

Every verdict matches its record. `pade_geometry.py plants` and `real` exit 1 on their frozen verdicts, which are
#541's (T1–T4 fail on the plants, and the real series converges at no node), and the other stages exit 0. The real
Padé poles, R_k, bows, ratio-law κ and noise spreads of #541, and every number of #547's real and diagnostic runs, are
bit-identical in double precision, since those stages parsed at 60 and 100 digits. The J 1500 line now gives what
§9.2's diagnostic found, at most 1.0 error unit, at k = 16.

**No quoted real-series number moves by its last digit.**

| quoted number | where | quoted | rerun |
|---|---|---|---|
| R_k of the real series at ω∞, k = 6–11 | D_entire 7.4 | 1.000, 0.826, 0.701, 0.405, −0.057, 0.33 | bit-identical |
| the real [6/6] bow | D_entire 7.4 | 0.116 | bit-identical |
| the poles past κ⋆ at ω∞, k = 8, 9, 10 | D_entire 7.4, §1 | 1.355 + 1.051i, 1.407 + 1.061i, 1.457 + 1.069i (\|t\| 1.715, 1.762, 1.806) | bit-identical |
| the ratio law over k = 12–21 | D_entire 7.4, §1 | 1.457 + 1.112i, \|κ\| = 1.833 | bit-identical |
| the DA2 median, modulus, spread and noise, per node and J 1500 | §4.2 | at ω∞ 2.228 + 1.435i, 2.650, 0.24, 0.19 | bit-identical |
| the DA2 zeros past \|t\| = 1.65 | §4.3, D_entire 7.4 | no 6 members agree; none within 0.17 of the far poles | bit-identical |
| M_min = M_lo of the real chord, arc and smooth twins | §9.2, D_entire 7.4 | 23 at every node | 23 at every node |
| their χ at 22 terms | §9.2, D_entire 7.4 | 9.7×10⁴ to 1.27×10⁵ (0.9–1.3×10⁵) | the same to 7 digits |
| the J 1500 twins' χ at 22 terms | §9.2 | 9.1×10⁴ and 1.15×10⁵ | the same |

The plant stages of #548 are unchanged exactly, since their plants are (10.3). Those of #669, #670 and #672 part 2
(`size`, `run`, `peak`) were not rerun. On the same plants, `twins` moved by at most 3.6×10⁻¹² relative, so their
quoted three- and four-digit numbers are not expected to move. That is an inference, not a rerun.

### 10.5 The floor that the 20-digit strings put on each statistic

`amp_flint_par.py` writes σ_k with `mp.nstr(z, 20)`, and its log prints 15 digits. The raw-data repository holds those
two for every J 1250 and J 1500 run at these nodes (`T99-win2/`, `T102-mac/`, `T103-mac/`; the repository's wf 1.00
J 1250 file is T99-win2's, whose strings equal T102-mac's). T102-mac's file differs in some `f` and `fit_info`
entries, but `sigma_err_fit.py` gives identical errors from both (`I683-mac/errors/`). The certified σ₁ of D_entire
6.5 is an enclosure of half-width 3.5×10⁻⁵.

Files with more digits exist, from `scan_omega.py`, which writes 25 (`pade_precision.py strings`). Of the 78 files of
`solver/inner_amp/` with σ_k at these nodes, 27 have 25 digits, all at lower J. The J 1000 `--fit phys` scan
(`scan27J1000`, 640 bits, σ₀–σ₁₃) is the closest. It agrees with the J 1250 strings within their rounding at
k = 1–7 (0.02–0.72 rounding units) and departs from them by 69–1900 units at k = 8. The J 750 scans agree at k ≤ 3,
not at every node at k = 4, and depart by 15–260 units at k = 5–6. Nothing measures the J 1000 to J 1250 difference
below the rounding, and at k = 8 it is already 69–1900 times the rounding, so those extra digits are not the J 1250
values' and were not used. The strings are therefore the floor. Their rounding is half a unit
in the 20th digit (`sigma_load.py --rounding`). Against the measured errors, all relative:

| ω/ω∞ | measured error, k = 1–8 | string rounding, k = 1–8 | rounding over error, k = 1, …, 8 | k = 9 |
|---|---|---|---|---|
| 0.99 | 3.0×10⁻²⁶ to 5.5×10⁻²¹ | 7.8×10⁻²¹ to 4.5×10⁻²⁰ | 2.6×10⁵, 2.8×10⁵, 4.0×10⁵, 1.1×10⁵, 870, 940, 24, 3.4 | 0.089 |
| 1.00 | 3.3×10⁻²⁶ to 2.6×10⁻²¹ | 7.8×10⁻²¹ to 4.5×10⁻²⁰ | 2.3×10⁵, 2.5×10⁵, 3.6×10⁵, 1.4×10⁵, 780, 2100, 22, 7.1 | 0.079 |
| 1.01 | 3.7×10⁻²⁶ to 2.6×10⁻²¹ | 7.7×10⁻²¹ to 4.6×10⁻²⁰ | 2.1×10⁵, 2.3×10⁵, 3.2×10⁵, 1.2×10⁵, 1700, 2200, 14, 7.4 | 0.070 |

The rounding exceeds the measured error at k = 1–8 at every node, and from k = 9 on it is below it. The J 1500 file
rounds the same way. It equals J 1250 exactly at k ≤ 9, because both round to the same 20 digits there, so the J
difference says nothing about those orders.

The floor of a statistic is its first-order worst case over the box the rounding leaves: each component of σ₁–σ₂₂
anywhere within half a unit of its 20th digit (σ₀ = 1 by normalisation). `pade_precision.py floor` takes one finite
difference per component at the working precision and sums the moduli. It is a first-order bound, not an enclosure.
Its control evaluates the corner of the box that maximises Re t of the pole past κ⋆ at k = 10, and the one for R₁₀, at
ω∞. The actual shifts, 1.3624×10⁻⁸ and 2.7579×10⁻⁷, equal the bounds to five digits, and `--mutate=corner`, which
doubles the corner, gives the ratio 2.00000 and fails.

| statistic | floor over the three nodes and J 1500 | quoted to | noise spread at the measured errors |
|---|---|---|---|
| [k/k] geometry poles, k = 6–9 | ≤ 2.1×10⁻⁹ | 3 decimals | |
| the same, k = 10 and 11 | ≤ 9.5×10⁻⁸ and ≤ 9.5×10⁻⁷ | 3 decimals | |
| the poles past κ⋆, k = 8, 9, 10 | ≤ 1.2×10⁻¹⁰, 1.1×10⁻⁹ and 2.2×10⁻⁸ | 3 decimals | |
| their pole–zero gaps | ≤ 9.4×10⁻¹² | 1 digit | |
| R_k, k = 6–9 | ≤ 1.2×10⁻⁸ | 3 decimals | |
| R₁₀ and R₁₁ | ≤ 3.3×10⁻⁷ and ≤ 3.5×10⁻⁶ | 3 and 2 decimals | 0.05 and 0.47 at ω∞ |
| the bow at k = 6 | ≤ 1.9×10⁻¹² | 3 decimals | |
| each DA2 member's farthest zero, and so the median | ≤ 4.4×10⁻⁶ | 3 decimals | 0.13–0.19 |
| χ of the real chord, arc and smooth twins at 22 terms | ≤ 2.3×10⁻⁶ error units, largest at k = 16–18 | 2–3 digits, of about 10⁵ | |

`pade_precision.py floor_twins` gives the twins' row. The residual of a least-squares twin is linear in its target,
r = (I − QQᵀ)Wσ with Q from mp.qr, so its shift over the box is exact to first order. Two controls pass at every node
and class. χ from Q equals `tc.lsq`'s, with a relative difference of 0 in double precision. A refit by `tc.lsq` with Re
σ₃ moved by 10⁶ half units matches Q's prediction to 10⁻¹⁰⁴. `--mutate=proj`, which drops Q's last column, makes both
fail, by factors of 2.4–9.3 and 10⁹–10¹⁰, and exits 1. With err_k widened to max(err_k, rounding_k), every class still
has M_min = M_lo = 23 at every node, and χ at 22 terms is unchanged at three digits.

### 10.6 What this means

- **The 53-bit loading moved no quoted number.** It reached the real series only through `twins_real`, whose χ it
  moved by 5×10⁻⁸ relative, and through the J 1500 context line, which §9.2 had already flagged as an artifact. Its
  larger effect was on the plants. It changed them by 10⁻¹³ relative, at 10¹⁰ error units, and their statistics by at
  most 7×10⁻⁹ relative (1.5×10⁻⁶ for a noise spread).
- **The strings are coarser than the errors at k = 1–8, and no statistic here notices.** The measured errors at
  k = 1–4 lie 10⁵ times below the rounding, so the true input error at k = 1–8 is the rounding, and a fit that weights
  those orders by the measured errors treats up to 4×10⁵ error units of rounding as signal. But every statistic here is
  set by the higher orders. Over the whole box the Padé poles and DA2 zeros move by at most 4.4×10⁻⁶ in t, R_k by at
  most 3.5×10⁻⁶, and the real twins' χ by at most 2.3×10⁻⁶ error units, and the twin verdict survives errors widened to
  the rounding. A statistic that leaned on σ₁–σ₈ at their measured errors would need more digits. None of those quoted
  here does.
- **More digits would need a rerun.** `amp_flint_par.py` computes σ_k at 1280 bits and keeps 20 digits. A rerun that
  writes them in full would lift the floor, and nothing quoted here needs it.

### 10.7 Proposed text for proof/D_entire.md

No number of 7.4 changes. One sentence would record the inputs' precision, at the end of 7.4's first paragraph:

```diff
 `solver/inner_amp/pade_geometry.py` computes the [k/k] poles for k = 6–11 from σ₀–σ₂₂ (`scan45J1250`, 120 digits). It
 does the same for continuous plants matched to σ₀–σ₁₂ to the conventions of notes/PLANTED_SELECTION.md 2.2.
+The files give σ_k to 20 digits, coarser than their measured errors at k ≤ 8. That rounding moves the poles, R_k and
+the differential approximants' zeros by less than 10⁻⁵, and the twins' χ by less than 10⁻⁵ error units
+(notes/PADE_FAR_END.md §10).
```

## 11. Which ingredient blocks a short real twin: the far end or the exponent (#684)

§9.2 found that no twin with the plants' end points P0 and κ⋆, their exponent ex = β − 1 and their zero factor
reproduces the real σ₀–σ₂₂ with fewer than 23 terms. Here the same twins are refitted with the far end moved past κ⋆,
or with the exponent shifted, one ingredient at a time.

### 11.1 Method

`solver/inner_amp/pade_twin_end.py`. The twin classes, fits, errors, sizes and C1 are §9's (`pade_twin_size.scan`):
chord, stepped arc and smooth arc; weights 1/err_k with the measured errors (floor 10⁻³⁰); M_min and M_lo at n = 23;
fits at 150 digits, checked at 250, with C1 as amended in §9.1. Only the far end P1 or the exponent changes.

- **The far ends**, per node, from that node's J 1250 series:
  - *ratio*: the ratio law over k = 12–21, 1.4574 + 1.1119i at ω∞ (#541);
  - *pole8*, *pole9*, *pole10*: the real [k/k] pole past κ⋆, at |t| = 1.715, 1.762 and 1.806 at ω∞ (#541).
- **The exponent**: ex = β − 1 + δ with δ = −0.3, −0.1, +0.1 and +0.3, and P1 = κ⋆.
- **The bases.** The chord runs from P0 to P1, with exact Beta moments (§7.1). The arcs are the cubic through D_entire
  7.1's poles and P1 (`pade_farend.FarArc`, §2.2), with exact moments (§8.1). *kstar*, the plants' P1 and ex, is §9's
  baseline.
- **Context, not judged.** Far ends on κ⋆'s ray at |P1| = 1.75, 1.80, 1.85, 1.90 and 2.00; each moved far end with each
  δ; *ratiopair*, the κ and β − 1 of the same 12–21 ratio fit (β = 5.66 − 2.65i at ω∞); and imaginary shifts
  δ = ±0.1i, ±0.3i. Also the errors widened to the strings' rounding (§10.5), and J 1500 at ω∞.
- **Plants.** Each check plant is §2.2's: a density with the given P1 and ex, its c_m fitted to the node's real σ₀–σ₁₂,
  with moments by tanh-sinh quadrature at 60 digits (`EndPlant`, as `pade_farend.FarPlant`).

The selftest compares the exact columns with a moved far end and a shifted exponent against the plants' quadrature
columns, for m, k < 23: the chord to the k = 10 pole with δ = +0.3, the stepped arc to the ratio-law κ with δ = −0.3,
and the smooth arc to the k = 8 pole with δ = +0.1i. They agree to 1.4×10⁻⁵⁵, 6.0×10⁻⁵⁹ and 1.7×10⁻⁴⁷, against a
pass of 10⁻⁴⁰. `--mutate=endmom` (the chord's P1 times 1 + 10⁻¹⁰ in the exact moments) gives 4.1×10⁻⁹, and `upoly`
(§8.2) gives 2.4×10⁻¹⁰ and 2.4×10⁻⁹, so both fail it. These selftest runs came before the freeze below. They use the
plants' construction only, and no twin was fitted to a plant or to the real series before it.

### 11.2 Frozen criteria

Written into the script's `FROZEN` and here before the `control` and `real` stages were first run.

| check | criterion |
|---|---|
| K0 far ends | the ratio law within 10⁻⁴ of #541's at every node; exactly one real [k/k] pole with \|κ⋆\| + 0.01 < \|t\| < 2.2 and Im t > 0 for k = 8, 9 and 10 at every node, within 10⁻⁹ of #541's (`I541-mac/real.json`) |
| K1 control (#547's plant) | #547's chord2 plant with its far end at 1.85: (a) in the chord basis with its own far end, at its own M, χ ≤ 10⁻³⁰; (b) in the κ⋆ chord basis, M_min ≥ 19. At every node |
| C0 same class | for every variant, judged or context, every class and node: the plant of the same class (chord2, arcjump or arc) with that far end and exponent, refitted in the variant's basis at its own M, has χ ≤ 10⁻³⁰ |
| gate | the real stage runs only if K0, K1 and every C0 pass |
| C1 | as amended in §9.1, on every scan; if it fires on real data the work stops |
| C2 baseline | kstar reproduces §9.2: M_min = 23, and χ at 22 terms within 10⁻³ relative of #672's, at every node and class. A failure is a discrepancy, reported |
| control mutations | `control --mutate=farend` moves the far end of every moved-end basis radially by +0.01, and K1's own-end basis to 1.86: K1(a) and every C0 with a moved far end must fail, and the C0 of kstar and of the exponent shifts must pass. `--mutate=exshift` adds 0.01 to every basis' exponent: K1(a) and every C0 must fail. Each run exits 1 |
| real mutation | `real --mutate=c1dup` (§9.1): the amended C1 must fire on every scan with M_min = n, and pass on every scan with M_min < n; exit 1 |
| fits | a variant and class fit if M_min ≤ 20 at all three nodes; a variant fits if some class does |
| verdict | the far end is named as the blocking ingredient if some far-end variant fits and no exponent variant does; the exponent if the reverse; both if both. If none fits, none of the tested moves gives a short twin |
| context | χ at M = 20–22 of every scan; the sensitivity, each judged variant's chord2 plant in the κ⋆, β − 1 chord basis; the resolution, K1's plant in chord bases at \|P1\| = 1.80, 1.84, 1.86 and 1.90; K1's plant in the κ⋆ arc bases; the widened errors, where a changed judged verdict is reported as a discrepancy; J 1500 at ω∞, chord and arc. Reported, not judged |

### 11.3 Results: the controls

All runs used one process under `nice -n 10`, single-threaded, 2026-11-13 12:55–13:08 UTC, with `pade_twin_end.py` at
37d9cbc4. The records are in the raw-data repository's `I684-mac/` (d444df1). The first control run, at 40c370ab,
stopped with a KeyError after K0 and K1 at ω/ω∞ = 0.99, because the C0 loop was handed the far ends of every node
instead of its own. 37d9cbc4 fixes that lookup and changes no criterion, and its log follows the first run's in
`control.log`.

| check | result | verdict |
|---|---|---|
| K0, the far ends | the ratio law within 3.2–5.7×10⁻⁵ of #541's four decimals; one pole past κ⋆ for each k and node, bit-identical to #541's | OK |
| K1(a), #547's 1.85 plant in its own-end chord basis | χ = 4.3×10⁻³⁷ to 1.2×10⁻³⁶ at M = 6 | OK |
| K1(b), the same plant in the κ⋆ chord basis | M_min = 21 and M_lo = 20 at every node | OK |
| C0, 35 variants × 3 classes × 3 nodes | χ ≤ 1.3×10⁻³⁵ in all 315; every plant has M = 6, and fits σ₀–σ₁₂ to 3.1×10⁻⁴ or better | OK |
| `control --mutate=farend` | K1(a) fails at every node (χ 2–5×10¹⁶); the 234 C0 with a moved far end fail (χ 7×10¹⁵ to 8×10¹⁶), and the 81 others pass (χ ≤ 3.5×10⁻³⁶); exit 1 | fires as frozen |
| `control --mutate=exshift` | K1(a) (χ 2–5×10¹⁵) and all 315 C0 fail (χ ≥ 4×10¹⁴); exit 1 | fires as frozen |

Context, not judged. Each number is M_min, the same at all three nodes unless a range is given.

| plant | basis | M_min |
|---|---|---|
| #547's chord2 at 1.85 | its own far end | 6 |
| | far end at \|P1\| = 1.84, 1.86, 1.90 | 18, 17, 17–18 |
| | far end at \|P1\| = 1.80 | 19 |
| | κ⋆ (\|P1\| = 1.675): chord, stepped arc, smooth arc | 21, 21, 21 |
| each far-end variant's chord2 (ratio, pole8, pole9, pole10) | κ⋆, β − 1 chord | 21, 19, 20, 20 |
| each exponent variant's chord2 (δ = ±0.1, ±0.3) | κ⋆, β − 1 chord | 16–17 |

- **A far end within 0.05 of the truth still leaves a twin of 17–19 terms.** Only the exact far end gives the plant's
  own 6. So a short twin by the frozen rule, M_min ≤ 20, places the far end only to about 0.1.
- **A far end at 1.85 instead of κ⋆ costs the plant 15 terms, but not 23.** In the κ⋆ chord basis its χ at 22 terms is
  7–9×10⁻⁴, where the real series has 9×10⁴.
- **Any exponent shift of 0.1 or more costs 10–11 terms**, so the twins see the exponent too.

### 11.4 Results: the real series

The real stage ran 2026-11-13 13:08–13:23 UTC at 37d9cbc4, one process under `nice -n 10`, single-threaded.

| check | result | verdict |
|---|---|---|
| gate | K0, K1 and every C0 passed | OK |
| C1, 315 scans | below n, χ at 250 digits equals χ at 150 in double precision; at M = n, χ ≤ 1.1×10⁻¹⁰⁶ at both | OK |
| C2, kstar against #672 | M_min = 23, and χ at 22 terms within 7.7×10⁻⁸ relative, at every node and class | OK |
| `real --mutate=c1dup` (13:23–13:29) | the amended C1 fires at M = n in all 315 scans (the 250-digit fit is singular), and every M = 22 row still agrees; no scan has M_min < n; exit 1 | fires |

**No variant fits. Every scan, judged or context, has M_min = M_lo = 23, at every node and in every class.** By the
frozen verdict, none of the tested moves gives a short twin: neither the far end moved to the ratio-law κ or to any of
the k = 8–10 poles, nor the exponent shifted by ±0.1 or ±0.3.

χ of the least-squares twin at 22 terms, at ω/ω∞ = 0.99, 1.00 and 1.01, in units of 10⁴. M_min = 23 in every cell.

| variant | \|P1\| at ω∞ | chord | stepped arc | smooth arc |
|---|---|---|---|---|
| kstar (§9.2) | 1.675 | 9.7, 9.1, 8.6 | 12.4, 11.5, 10.6 | 12.7, 11.8, 10.8 |
| pole8 | 1.715 | 6.3, 6.2, 6.2 | 8.4, 8.2, 8.1 | 8.7, 8.5, 8.3 |
| pole9 | 1.762 | 4.8, 4.6, 4.6 | 6.5, 6.3, 6.2 | 6.8, 6.6, 6.4 |
| pole10 | 1.806 | 3.6, 3.5, 3.5 | 4.9, 4.8, 4.8 | 5.2, 5.1, 5.0 |
| ratio | 1.833 | 3.5, 3.4, 3.5 | 4.8, 4.7, 4.7 | 5.0, 4.9, 4.9 |
| ex − 0.3 | 1.675 | 9.5, 8.9, 8.4 | 12.1, 11.3, 10.4 | 12.4, 11.5, 10.6 |
| ex + 0.3 | 1.675 | 9.9, 9.3, 8.8 | 12.7, 11.8, 10.9 | 13.0, 12.1, 11.1 |
| context: R1.75 | 1.75 | 6.7, 6.5, 6.3 | 8.8, 8.4, 8.0 | 9.0, 8.5, 8.1 |
| context: R1.85 | 1.85 | 4.3, 4.2, 4.1 | 5.7, 5.4, 5.2 | 5.9, 5.6, 5.4 |
| context: R2.00 | 2.00 | 2.3, 2.1, 2.2 | 3.0, 2.9, 2.9 | 3.2, 3.0, 2.9 |
| context: ratiopair | 1.833 | 4.4, 4.3, 4.3 | 6.4, 6.2, 6.0 | 6.5, 6.3, 6.1 |
| context: ex + 0.3i | 1.675 | 9.4, 8.9, 8.4 | 12.1, 11.2, 10.3 | 12.3, 11.4, 10.6 |

δ = ±0.1 lies between kstar and ±0.3, and −0.3i, ±0.1i likewise. Every far end combined with every δ, also context,
has M_min = 23 everywhere.

- **The far end moves χ, the exponent hardly does.** Moving the far end out lowers χ at 22 terms steadily, by a factor
  2.3–2.7 at the k = 10 pole and the ratio-law κ, and by about 4 at |P1| = 2.00 on κ⋆'s ray, with no minimum up to
  there. An
  exponent shift of ±0.3, real or imaginary, moves χ by 2–3%. The classes keep their order, and the chord fits best.
- **The real misfit is of another size than the plants'.** A plant whose far end is 0.18 past κ⋆ has χ = 7–9×10⁻⁴ at
  22 terms in the κ⋆ basis (§11.3). The real series, in the basis with its own ratio-law κ, has χ = 3.4×10⁴. So the
  far end alone, at any of the tested places, does not account for it.
- **Context.** With the errors widened to the strings' rounding, every χ at 22 terms changes by at most 1.3×10⁻¹³
  relative, and every M_min stays 23. J 1500 at ω∞ gives the same χ as J 1250 to five digits, and M_min = 23.

### 11.5 Post-freeze diagnostics, labeled so

Written after the frozen verdict, judged by nothing, at ω∞ in the chord class only. `pade_twin_end.py diag`, `diag2`
and `diag3`, 13:29–13:41 UTC, at 266d0532, e9eee419 and a0b050d5.

- **χ at 22 terms locates nothing.** At M = n − 1 the least-squares residual has one complex dimension, so a complex
  far end can be tuned to zero it. `diag` found its smallest χ at 22 terms on a grid of far ends at 2.5 + 0.85i
  (|P1| = 2.64), 9.2 against κ⋆'s 9.1×10⁴. `diag2` minimised it from there and reached χ = 3.5×10⁻⁴ at
  2.494 + 0.846i, which makes M_min = 22, while χ at 20 and 21 terms stayed 7.1×10⁴ and 6.4×10³. So that point is a
  tuned zero, not a far end, and the near-end scan of `diag` (χ at 22 terms with P0 moved, smallest at the grid's
  corner 0.85 + 0.20i) means nothing either.
- **No far end gives a twin of 20 terms.** By the frozen rule's own measure, a basis whose least-squares l2 at 20
  terms exceeds √23 = 4.8 has no 20-term twin with χ ≤ 1. Over 783 far ends with Re 1.2–4.0 and Im −0.4–2.2 (step 0.1),
  the smallest l2 at 20 terms is 1.5×10⁴, at 2.7 + 0.9i. κ⋆ gives 2.0×10⁷. Minimised continuously from the three best
  grid points, it reaches 1.4×10⁴, 1.7×10⁴ and 6.0×10³, the last at 2.437 + 0.462i. Each is a local minimum of a
  Nelder–Mead search, not a global bound.
- **Nor does any exponent there, or both tuned together.** At 2.7 + 0.9i every real or imaginary shift up to 1 raises
  l2 at 20 terms. With the far end and a complex exponent shift tuned together, the search wandered to
  P1 = 3.28 − 0.11i with the exponent shifted by 13.0 − 18.5i, and l2 at 20 terms stopped at 173, 36 times √23
  (M_min = 23).
- **The basis checks out there.** The plant of `diag`'s best combination, refitted in its own basis, has χ = 7.8×10⁻³⁷.
  That plant needed M = 8 to fit σ₀–σ₁₂.

### 11.6 What this means

- **Neither the far end nor the exponent alone blocks a short twin, by the frozen rule.** With the far end at the
  ratio-law κ or at any of the k = 8–10 poles, or the exponent shifted by ±0.1 or ±0.3, every class needs all 23
  terms at every node. The controls show that the test sees both ingredients: a plant with the right far end has a
  twin of 6 terms, one with a far end 0.18 off needs 21, and an exponent 0.1 off costs 10–11 terms.
- **Of the two, the far end matters far more.** Moving it out lowers the real misfit steadily, by a factor 2.3–2.7 at
  the k = 10 pole and the ratio-law κ and about 4 at |P1| = 2.00, while ±0.3 in the exponent moves it by 2–3%. But
  the misfit stays above 3×10⁴ error units, and a plant with its far end 0.18 off misfits by less than 10⁻³.
- **The real σ₁₁–σ₂₂ need something no tested twin has (post-freeze).** No far end with Re 1.2–4.0 and Im −0.4–2.2
  gives a chord twin of 20 terms (l2 at least 1250 times √23), nor do the far end and exponent tuned together (36
  times). The ingredients
  left are those the twins share with the plants: the near end and its exponent (the density is regular at P0 in every
  class), the zero factor, and a single curve as the singular support (#547, #667).
- **χ at M = n − 1 cannot locate an end point.** A tuned complex end point zeroes the one residual dimension left. A
  locator needs at least two residual dimensions per complex parameter tuned, such as l2 at M ≤ n − 3.
- **Status.** Numerical evidence. The verdict is the frozen one. The post-freeze statements rest on local searches at
  ω∞ in the chord class.

### 11.7 Proposed text for proof/D_entire.md

In 7.4, replacing the last sentence of the bullet "The real series has no short twin in any of these classes (#672)"
and adding a bullet after it:

```diff
   node (χ 0.9–1.3×10⁵ at 22 terms), while each plant has a twin of 14–19 terms in another class. The misfit sits at
-  σ₁₁–σ₂₂. Which ingredient fails, the far end or the exponent, is not determined (notes/PADE_FAR_END.md §9.2).
+  σ₁₁–σ₂₂ (notes/PADE_FAR_END.md §9.2).
+- **Neither the far end nor the exponent alone gives it one (#684).** With the far end moved to the ratio-law κ
+  (|κ| = 1.833) or to any of the k = 8–10 poles past κ⋆, or with the end exponent shifted by ±0.1 or ±0.3, every
+  chord, stepped-arc and smooth-arc twin still needs all 23 terms at every node. The test sees both: a plant with its
+  far end at 1.85 has a twin of 6 terms in a basis with that far end and needs 21 with κ⋆, and an exponent 0.1 off
+  costs a plant 10–11 terms. Moving the far end out lowers the real misfit at 22 terms by a factor 2.3–2.7 at the
+  ratio-law κ, while ±0.3 in the exponent moves it by 2–3%, but it stays above 3×10⁴ error units. After the freeze,
+  a local search at ω∞ found no chord twin of 20 terms with any far end in Re t 1.2–4.0, Im t −0.4–2.2, nor with the
+  far end and exponent tuned together. The ingredients left untested are the near end, the zero factor, and a
+  singular support that is not one curve (notes/PADE_FAR_END.md §11).
```

## 12. Plants with a weak second singular set past the arc (#667)

The real σ₀–σ₂₂ differ from every single-curve plant in three ways. No 6 of the 11 DA2 members agree on a zero past
|t| = 1.65 (§4.3). From k = 8 on, the [k/k] approximants have a pole past κ⋆ (D_entire 7.4). And no single-curve twin
has fewer than 23 terms, with χ = 3.4×10⁴ to 1.3×10⁵ at 22 terms (§9.2, §11.4). Here the plants are a single curve
plus a weak second singular set past it, and each is judged on all three.

### 12.1 Method

`solver/inner_amp/pade_second_set.py`.

- **Plants.** S(x) = pref(x) (L_main(x) + λ L₂(x)) / S(0), with pref the planted zero factor.
  - L_main is `pade_farend.FarPlant`'s density on the chord (chord2) or the arc (arc) from P0 to κ⋆.
  - L₂ is the density s⁴ (1 − s)^α on a second curve g₂. So g₂(1) is a branch point of exponent α, and g₂(0) a weak
    one of exponent 4. Its moments are exact: in u = 1 − s the integrand is u^α times a polynomial.
  - The strength is the second set's share of σ₂₂: λ (pref L₂)₂₂ = η e^{iφ} σ₂₂(real).
  - The main density's c_m are then fitted to the real σ₀–σ₁₂ minus the second set's part, as FarPlant does (M = 6,
    or 8 if a relative residual exceeds 10⁻²). So every plant matches σ₀–σ₁₂, and η = 0 is FarPlant's plant.
- **Second curves**, per node, from the node's P0 and κ⋆:
  - *seg(a, b)*: a segment of length 0.3 pointing radially inward and ending at Q = P0 + κ⋆ + 0.25 (a + ib), with
    a, b ∈ {−1, 0, 1}. At ω∞, P0 + κ⋆ = 2.028 + 1.236i.
  - *low*: the same segment ending at Q = 1.69 − 0.74i. That is the mean of the five real DA2 zeros at 1.53–1.95 −
    0.65–0.85i (§4.3), at |t| = 1.84.
  - *sum*: P0 + the main curve, from 2P0 to P0 + κ⋆, the sum set that #547 named.
- **The judge**, per node:
  - (a) m_DA, the largest number of DA2 members with a zero in 1.65 < |t| < 6 within 0.05 of one member's zero. This
    is `pade_farend_diag.clusters`' rule.
  - (b) d_P, the largest over k = 8, 9, 10 of the distance from #541's pole past κ⋆ to the plant's nearest [k/k] pole
    (`pade_geometry.pade`, 120 digits).
  - (c) the twin test of §11 on 15 bases: the far end at κ⋆, the ratio-law κ, or the k = 8, 9, 10 poles, each in the
    chord, stepped-arc and smooth-arc classes. The far ends are the real series' own, so these are #684's bases.
    d_T is the largest |log₁₀(χ₂₂ / χ₂₂(real))| over the 15 scans.
- **The errors** are the real series' absolute errors, err_k = rel_k |σ_k(real)|, for every plant. #684 used the
  target's own |σ_k|. A candidate for the real series is measured in the real series' error units, and the fixed
  weights let one Householder QR per basis give the least-squares residual at every M for every plant. The columns are
  ordered Re c₀, Im c₀, Re c₁, ..., so the first 2M columns of Q span the M-term twin.

### 12.2 Frozen criteria

Written into the script's `FROZEN` and here before the `control` and `grid` stages were first run. Only the selftest
ran before, and it fits no twin to a judged plant.

| check | criterion |
|---|---|
| grid | kind chord2 or arc; curve seg(a, b) (9), low or sum; α = 0 or β − 1; η = 10⁻⁹, 10⁻⁸, …, 10⁻¹; φ = 0°, 90°, 180°, 270°. That makes 1584 plants |
| nodes | every plant at ω∞ = 1.00. ω/ω∞ = 0.99 and 1.01 for every plant that passes (a), (b) and (c) at ω∞, and for the 20 plants with the smallest D there |
| (a) DA2 | m_DA ≤ 5 |
| (b) Padé | d_P ≤ 0.03 |
| (c) twins | every one of the 15 scans has M_min = 23, and 0.1 ≤ χ₂₂ / χ₂₂(real) ≤ 10 |
| reproduces | (a), (b) and (c) pass at all three nodes |
| closest | D = max(m_DA / 5, d_P / 0.03, d_T) per node, and D_all its largest over the nodes. The closest plant has the smallest D_all among those run at all three nodes |
| C1 | #672's amended C1 on every plant scan. A failure is listed, and the grid run exits 1 |
| R1 | the real series has m_DA ≤ 5 at every node |
| R2 | the real [k/k] poles past κ⋆ within 10⁻⁹ of #541's, and the ratio law within 10⁻⁴ (`pade_twin_end.check_ends`) |
| R3 | the projections give M_min = M_lo = 23 and χ₂₂ within 10⁻⁶ relative of #684's in all 45 real scans |
| R4 | at η = 0, σ₀–σ₃₁ equal FarPlant's exactly, for chord2 and arc at every node |
| J+ | the real series, judged as a plant, passes (a), (b) and (c) at every node |
| J− | the η = 0 chord2 and arc plants fail the judge at ω∞, each with M_min = 6 in its own class's κ⋆ basis |
| gate | the grid runs only if R1–R4, J+ and J− pass |
| mutations | `control --mutate=col` (every basis' column 0 at order 20 times 1 + 10⁻⁸) must make R3 fail. `--mutate=judge` (#541's poles + 0.05, the reference χ₂₂ × 100, the DA2 radius 0.5) must make each of J+'s three parts fail. Each run exits 1 |
| context | per plant: the frozen DA2 median, the DA2 zeros within 0.17 of #541's far poles, the ratio law over k = 12–21, the second set's share of σ₁₂, σ₁₇ and σ₂₂, the largest \|σ_k / σ_k(real) − 1\| for k = 13–22, χ at 20 and 21 terms, and the main fit's M. Reported, not judged |

The selftest (`python3 pade_second_set.py --selftest`) checks three things, and each fails under its mutation:

1. The second set's exact moments against `mpmath.quad` of the integral written in s, for seg(0, 0) with α = β − 1,
   sum with α = 0, and low with α = β − 1, at k = 0, 7, 15, 22 and 31: 3.5×10⁻⁵⁷ to 4.6×10⁻⁵⁶ (pass < 10⁻⁴⁰).
   `--mutate=secmom` (α + 10⁻¹⁰ in the exact moments) gives 1.1–3.5×10⁻¹⁰.
2. The projected χ and l2 against `pade_twin_count.lsq`, the scans' own fit, on the real series at ω∞ in the κ⋆ chord
   and k = 10 arc bases, at M = 6, 14, 20, 22: equal in double precision (pass < 10⁻¹⁰). `--mutate=nest` (columns
   ordered Re c₀…Re c₂₂, Im c₀…, which are not nested) gives 1.7×10⁵.
3. The agreement count on planted zeros, 6 and 5 members within 0.016 of 2.0 + 1.2i: m_DA = 6 and 5, the same verdict
   as `pade_farend_diag.clusters`. `--mutate=agree` (radius 0.005) gives 1.

### 12.3 Results: the controls

All runs used one process under `nice -n 10`, single-threaded, 2026-11-13 14:04–14:36 UTC, with `pade_second_set.py`
at e08c42d9. The `report` stage of 12.5 was written after the freeze and extended after the grid run, and it judges
nothing. The records are in the raw-data repository's `I667-mac/` (the runs at 0b93b50, the final report at
3ad5105).

| check | result | verdict |
|---|---|---|
| selftest, and its mutations `secmom`, `nest`, `agree` | exit 0, and 1, 1, 1 | OK, all fire |
| R1, the real series' m_DA | 2, 1 and 1 at ω/ω∞ = 0.99, 1.00 and 1.01 | OK |
| R2, #541's far ends | the poles past κ⋆ bit-identical, the ratio law within 3.2–5.7×10⁻⁵ | OK |
| R3, #684's χ₂₂ by projection, 45 real scans | within 4.3×10⁻¹⁰ relative; M_min = M_lo = 23; C1 passes | OK |
| R4, η = 0 against FarPlant | σ₀–σ₃₁ identical for chord2 and arc at every node | OK |
| J+, the real series judged as a plant | d_P = 0 and d_T = 0; passes (a), (b) and (c) at every node | OK |
| J−, the η = 0 plants at ω∞ | m_DA = 11, d_P = 0.220 (chord2) and 0.225 (arc), M_min = 6 in the own class, d_T = 51.6; all three fail | OK |
| `control --mutate=col` | R3 off by 3.0–4.8 relative at every node; exit 1 | fires |
| `control --mutate=judge` | m_DA = 11, d_P = 0.05 and d_T = 2.0, so each of J+'s parts fails at every node; exit 1 | fires |

`col` also makes J− fail, as it should: the mutated column belongs to the η = 0 plant's own basis too.

### 12.4 Results: the grid

**No plant reproduces the real series.** At ω∞ none of the 1584 plants passes all three criteria, and no plant passes
any two. The far Padé poles (b) are never reproduced. C1 passed on every plant scan, and the run exited 0.

| criterion at ω∞ | plants that pass | best plant | its m_DA, d_P, d_T |
|---|---|---|---|
| (a) DA2 | 132 | chord2, seg(+1, +1), α = 0, η = 10⁻³, φ = 180° | 2, 0.246, 4.88 |
| (b) Padé | 0 | chord2, seg(−1, 0), α = β − 1, η = 10⁻¹, φ = 270° | 6, 0.146, 6.54 |
| (c) twins | 24 | arc, low, α = β − 1, η = 10⁻², φ = 270° | 9, 0.257, 0.35 |
| all three | 0 | | |

The closest plant by the frozen D, among the 20 run at every node, is chord2 with the low segment, α = β − 1,
η = 10⁻⁷ and φ = 180°, with D_all = 6.46.

| ω/ω∞ | m_DA | d_P | d_T |
|---|---|---|---|
| 0.99 | 10 | 0.194 | 5.16 |
| 1.00 | 9 | 0.189 | 5.10 |
| 1.01 | 10 | 0.182 | 5.04 |

D weights d_T in decades, so this ranking is set by the twin misfit. The per-criterion bests above say more.

### 12.5 Post-freeze summary, labeled so

`python3 pade_second_set.py report OUTDIR` (raw `report.log`). Per strength, at ω∞, over 176 plants each:

| η | pass (a) | pass (b) | pass (c) | smallest m_DA | smallest d_P | smallest d_T | median log₁₀(χ₂₂ / χ₂₂(real)) |
|---|---|---|---|---|---|---|---|
| 10⁻⁹ | 0 | 0 | 0 | 10 | 0.219 | 6.95 | −11.51 |
| 10⁻⁸ | 0 | 0 | 0 | 9 | 0.210 | 5.95 | −10.76 |
| 10⁻⁷ | 0 | 0 | 0 | 8 | 0.176 | 4.95 | −10.03 |
| 10⁻⁶ | 0 | 0 | 0 | 6 | 0.173 | 3.95 | −9.07 |
| 10⁻⁵ | 1 | 0 | 0 | 5 | 0.178 | 2.95 | −8.07 |
| 10⁻⁴ | 1 | 0 | 0 | 5 | 0.193 | 1.95 | −7.07 |
| 10⁻³ | 41 | 0 | 8 | 2 | 0.191 | 0.95 | −6.07 |
| 10⁻² | 36 | 0 | 16 | 3 | 0.186 | 0.35 | −5.07 |
| 10⁻¹ | 53 | 0 | 0 | 3 | 0.146 | 1.35 | −4.07 |

- **The far poles are out of reach.** No plant has a pole within 0.03 of #541's at all three orders. One order at a
  time it happens: 0.027 at k = 8, 0.009 at k = 9 and 0.013 at k = 10, each for a different plant, whose distance at
  the other orders brings its d_P to 0.205–0.249. The η = 0 plants have d_P = 0.220 and 0.225.
- **The DA2 scatter needs a set near P0 + κ⋆.** (a) passes only for the segments near P0 + κ⋆ and the sum set, almost
  all at η = 10⁻³ to 10⁻¹ (41, 36 and 53 plants). Their DA2 medians lie in 1.63–2.27 + 0.87–1.50i, and the real
  series' in 2.20–2.30 + 1.33–1.44i. With η ≤ 10⁻⁶ at least 6 members still agree, as on the single-curve plants.
- **But those sets are nearly invisible to the twins.** The median misfit at 22 terms rises by one decade per decade
  of η from η = 10⁻⁷ on. With the second set near P0 + κ⋆, χ₂₂ stays at most 3.4×10⁻³ of the real series' in every
  basis, and on the sum set at most 1.9×10⁻⁴, even with 10% of σ₂₂.
- **Only the low set reaches the real misfit.** (c) passes for 24 plants, all with the segment ending at 1.69 − 0.74i,
  at η = 10⁻³ and 10⁻². Their χ₂₂ is 0.11–3.0 times the real series' in every basis, with the second set holding
  0.10–1.1% of σ₂₂ and 4.6×10⁻⁵ to 6.7×10⁻⁴ of σ₁₂. There the DA2 members agree, m_DA = 8–11: on the low set itself in
  13 of the 24, and on κ⋆ in 8. Their d_P is 0.204–0.260.

### 12.6 What this means

- **No weak second set of these shapes reproduces the real series, by the frozen rule.** Two of the three features are
  reproduced by some plants, the DA2 scatter and the twin misfit, but by different second sets. No plant matches two,
  and none matches #541's far poles at k = 8, 9 and 10 together.
- **The far Padé poles are the feature no plant has, single curve or two sets.** Their outward drift, about 0.05 per
  order, is not produced by a weak set near P0 + κ⋆, at 1.69 − 0.74i or on P0 + the main curve.
- **A second set near P0 + κ⋆ cannot explain the twin misfit.** It scatters the differential approximants as the real
  series does, but even at 10% of σ₂₂ its single-curve twins misfit at least 290 times less than the real series in
  every basis. So #547's candidate for the second set does not account for #672's and #684's result.
- **A weak set at 1.69 − 0.74i does give the real misfit's size, at about 0.1–1% of σ₂₂.** That is the direction in
  which five of the real DA2 members have a zero (§4.3). The grid does not separate the direction from the modulus:
  at |Q| = 1.84 the low set is also the nearest to the origin of all the second curves here, the others lying at
  |Q| ≥ 2.03. So this is a hint, not a location.
- **Status.** Numerical evidence on plants. The grid holds one density shape, s⁴(1 − s)^α on a segment of length 0.3
  or on the sum set, and one low position.

A discrepancy, reported and not changed. D_entire 7.4 says that no real DA2 member has a zero within 0.17 of #541's
far poles. §4.3 says so at ω∞, and it holds at ω/ω∞ = 1.00 and 1.01. At 0.99 one member has such a zero (R1's context
in `control.log`). It is the [5, 5, 5] member with deg P = 1, whose zero at 1.402 + 0.957i
(`I547-mac/diag_post_freeze.log`) lies within 0.17 of the k = 8 pole.

### 12.7 Proposed text for proof/D_entire.md

In 7.4, after the bullet "Neither the far end nor the exponent alone gives it one (#684)":

```diff
+- **Nor does a weak second singular set past the arc (#667).** 1584 plants, chord2 or the arc plant plus a density
+  on a second curve (a short segment ending near P0 + κ⋆ = 2.03 + 1.24i or at 1.69 − 0.74i, or P0 + the main curve)
+  holding 10⁻⁹ to 10⁻¹ of σ₂₂, were judged on three features of the real series: no 6 differential approximants
+  agree past |t| = 1.65, the [k/k] poles past κ⋆ at k = 8–10, and no single-curve twin of fewer than 23 terms. None
+  reproduces it, and none matches two features at once. No plant has the far poles within 0.03 at all three orders
+  (the closest is 0.146 away). A set near P0 + κ⋆ scatters the approximants as the real series does, but its twins
+  misfit at least 290 times less in every basis. Only the set at 1.69 − 0.74i reaches the real misfit, at 0.1–1% of
+  σ₂₂ (notes/PADE_FAR_END.md §12).
```

## 13. The near end and the zero factor of the real twins (#689)

Every twin class of §9 and §11 has a density that is regular at the near end P0, and the plants' zero factor
1 − x/x_ref. Here the real σ₀–σ₂₂'s chord twins are refitted with the near end changed, and separately with the zero
factor moved or removed.

Two reasons to look at them. The near end's share of σ_k scales as (|P0|/|κ⋆|)^k, which is 10⁻⁴ to 10⁻⁸ of σ_k for
k = 11–22, so 10⁴ error units or more, an order-of-magnitude estimate (#684). The zero factor matters through the
Borel transform: (1 − x/x_ref) L(x) has the Borel transform B_L(t) + B_L′(t)/x_ref, so a density that is nonzero at P0
gives the twin a pole at P0 besides the log branch point there, and the far end's exponent drops by one.

### 13.1 Method

`solver/inner_amp/pade_twin_near.py`. The fits, errors, sizes and C1 are §9's and §11's (`pade_twin_size.scan`):
weights 1/err_k with the measured errors (floor 10⁻³⁰), M_min and M_lo at n = 23, fits at 150 digits checked at 250,
C1 as amended in §9.1. Only the chord class is used.

- **The twin.** pref(x) L(x), with L the Laplace integral of the density s^α (1 − s)^ex Σ_{m<M} c_m T_m(2s − 1) on the
  chord from P0 to P1, ex = β − 1, and pref = 1 − x/x₀ or 1. The moments are exact, from
  ∫₀¹ s^(α+p) (1 − s)^ex ds = B(α + p + 1, ex + 1). At α = 0 they are §7.1's, so the baseline basis equals #672's bit
  for bit (selftest).
- **Judged variants**, per node, each with P1 = κ⋆ and otherwise the baseline's ingredients:
  - *kstar*: α = 0, P0 and the zero at x_ref, #672's chord twin;
  - *a−0.5*, *a−0.25*, *a+0.25*, *a+0.5*, *a+1*: the near-end exponent α;
  - *near541*: P0 moved to #541's extrapolated near end, 0.732 + 0.056i at ω∞ (0.773 + 0.146i and 0.728 + 0.035i at
    ω/ω∞ = 0.99 and 1.01);
  - *nozero*: the zero factor removed;
  - *zpade*: the zero moved to the real series' own zero nearest x_ref, from its [11/11] Padé approximant in x;
  - *zfit*: the zero located by fit quality, the l2 of the least-squares twin at M = 20 = n − 3 minimised over x₀.
- **The locator.** By §11.5, χ at M = n − 1 cannot locate an end point, since a tuned complex parameter zeroes the one
  residual dimension left. So the locator minimises log l2 at M = 20, where three residual dimensions remain. It runs
  Nelder–Mead (Nelder and Mead 1965) in offsets x₀ = centre + scale (p + iq), from scale 0.01, re-centred at the best
  point with the scale divided by 100 each round. It stops when a round gains less than 10⁻³ in log l2 or the scale
  falls below 10⁻²⁰. It starts from x_ref and from the Padé zero, and the lower l2 is kept.
- **Context, not judged.**
  - near541 with each α;
  - nozero with each α, and nozero with ex = β − 2, which keeps the far end's exponent of the product;
  - the zero moved from x_ref by ±0.01, ±0.01i, ±0.1 and ±0.1i;
  - the far end at #541's ratio-law κ, #684's best far end, alone and with each α, with near541, nozero and zpade;
  - *zfitratio*, the zero located with that far end;
  - *p0fit*, P0 located by the same locator, started from P0 and from #541's near end;
  - *afit*, α located by l2 at M = 20, on −0.9 to 2.0 in steps of 0.1 and then by golden section.
  - Also the errors widened to the strings' rounding (§10.5), and J 1500 at ω∞, for the judged variants.
- **Plants.** Each check plant is §2.2's, on the chord with the variant's P0, P1, α and zero factor: c_m fitted to the
  node's real σ₀–σ₁₂ (M = 6, or 8), moments by tanh-sinh quadrature at 60 digits. For α < 0 the rule runs to
  t = 6 instead of 4.5, so its end truncation stays below 10⁻¹⁰⁰.

The selftest compares the exact columns with the plants' quadrature columns, for m, k < 23, on nine bases: each α,
near541 with α = 0.5, nozero, a moved zero, and nozero with ex = β − 2. They agree to 2.3×10⁻⁵⁷ to 5.3×10⁻⁵⁴, against
a pass of 10⁻⁴⁰, and the baseline's columns equal `pade_twin_end.end_basis`'s bit for bit. `--mutate=alphamom` (α +
10⁻¹⁰ in the exact moments) gives 1.1×10⁻⁹ to 8.4×10⁻⁴, and `p0mom` (P0 (1 + 10⁻¹⁰)) gives 2.5×10⁻¹⁰ to 5.4×10⁻⁹, so
both fail it. These selftest runs came before the freeze below. They use the plants' construction only, and no twin
was fitted to a plant or to the real series before it.

### 13.2 Frozen criteria

Written into the script's `FROZEN` and here before the `control` and `real` stages were first run.

| check | criterion |
|---|---|
| K0 ends | #541's near end reproduced within 10⁻⁹ at every node (`I541-mac/real.json`), and the far ends as #684's K0 |
| K2 control | the issue's same-class control, at every node: the chord2 plant with α = 0.5, at P0, κ⋆ and x_ref, (a) refitted in its own basis at its own M has χ ≤ 10⁻³⁰; (b) in the kstar basis (α = 0) has M_min ≥ 19 |
| C0 same class | every non-located variant basis, judged and context, at every node: the chord2 plant of the same spec, refitted in the variant's basis at its own M, has χ ≤ 10⁻³⁰. A located variant gets the same check at its located value in the real stage; if it fails there, that variant is reported and not judged |
| Z1 locator | a chord2 plant with its zero at x_ref + 0.003 + 0.002i, at every node: (a) χ ≤ 10⁻³⁰ in its own basis; (b) the zero locator, started as for zfit, returns the plant's zero within 10⁻⁴. Z1 does not gate the real stage. If it fails, zfit and zfitratio are reported as uncalibrated and not judged |
| gate | the real stage runs only if K0, K2 and every C0 pass |
| C1 | as amended in §9.1, on every scan; if it fires on real data the work stops |
| C2 baseline | kstar reproduces #672: M_min = 23 and χ at 22 terms within 10⁻³ relative, at every node. A failure is a discrepancy, reported |
| control mutations | `--mutate=alpha` adds 0.01 to every basis' α: K2(a), Z1(a) and every C0 must fail. `--mutate=zero` moves the zero of every basis that has one by +0.01: K2(a), Z1(a) and every C0 with a zero factor must fail, and every C0 without one must pass. `--mutate=locate` makes the locator return its first start, x_ref, unsearched: Z1(b) must fail at every node. Each run exits 1 |
| real mutation | `real --mutate=c1dup` (§9.1), on the non-located variants: the amended C1 must fire on every scan with M_min = n and pass on every scan with M_min < n; exit 1 |
| fits | a variant fits if M_min ≤ 20 at all three nodes |
| verdict | the fitting judged variants are named by ingredient: the near-end exponent (a…), the near-end position (near541), the zero factor (nozero, zpade, and zfit if Z1 passed). If none fits, none of the tested near ends or zero factors gives a short twin |
| context | χ at M = 20–22 and l2 at M = 20 of every scan. The sensitivity: each judged variant's chord2 plant in the kstar basis, the kstar plant in the nozero and a+0.5 bases, K2's plant in the a+0.25 and a+1 bases, and Z1's plant in the kstar basis. The Padé zero's error on the K2 and Z1 plants, and its spread over [10/12], [12/10], [10/10], [11/10] and [10/11] on the real series. The widened errors, where a changed judged verdict is reported as a discrepancy. J 1500 at ω∞. Reported, not judged |

Reference: J. A. Nelder and R. Mead, Comput. J. 7, 308 (1965), doi:10.1093/comjnl/7.4.308 (the simplex search). The
entry was checked against the MaRDI portal's record and a university bibliography through a web search, not against
the publisher's page or the full text.

Seen before the freeze, and disclosed. One timing check fitted #672's kstar chord twin to the real series at ω∞ at
M = 20. It reproduced #684's l2 there (2.0×10⁷, §11.5). No variant of this task was fitted to a plant or to the real
series before the freeze.

### 13.3 Results: a control fails, so the real stage did not run

All runs used one process under `nice -n 10`, single-threaded, 2026-11-13 16:35–17:09 UTC, with `pade_twin_near.py`
at 15b263b2. The records are in the raw-data repository's `I689-mac/` (fade0a9).

| check | result | verdict |
|---|---|---|
| selftest | exact columns within 2.3×10⁻⁵⁷ to 5.3×10⁻⁵⁴ of the plants' quadrature; the α = 0 basis equals #672's bit for bit; exit 0 | OK |
| selftest `--mutate=alphamom`, `p0mom` | exit 1, 1 | both fire |
| K0, the end points | #541's near end reproduced exactly at every node; the ratio law within 3.2–5.7×10⁻⁵ and the poles past κ⋆ exactly | OK |
| K2(a), the α = 0.5 plant in its own basis | χ = 1.1×10⁻³⁷ to 5.5×10⁻³⁷ at M = 6 | OK |
| **K2(b), the same plant in the α = 0 basis** | **M_min = 17 and M_lo = 16 at every node (pass ≥ 19)** | **BAD** |
| C0, 37 variant bases × 3 nodes | χ ≤ 8.8×10⁻³⁶ in all 111; every plant has M = 6 and fits σ₀–σ₁₂ within 7.6×10⁻⁴ | OK |
| Z1(a), the moved-zero plant in its own basis | χ = 5.9×10⁻³⁷ to 1.4×10⁻³⁶ | OK |
| Z1(b), the zero locator on that plant | both starts reach the plant's zero to better than 10⁻¹⁶ at every node, l2 at 20 terms e^(−39) | OK |
| `control --mutate=alpha` | K2(a), Z1(a) and all 111 C0 fail (χ ≥ 2.8×10¹⁴); exit 1 | fires as frozen |
| `control --mutate=zero` | K2(a), Z1(a) and the 87 C0 with a zero factor fail (χ ≥ 1.6×10¹⁶), and the 24 without one pass; exit 1 | fires as frozen |
| `control --mutate=locate` | Z1(b) is off by 3.6×10⁻³ at every node; exit 1 | fires as frozen |
| gate | K2 failed | no real stage |

**By the frozen gate, no twin of the real series was fitted, and no variant is judged.** The threshold was not
changed. The real series entered only through the end points of K0 and its Padé zero (13.4).

### 13.4 Context on plants: which ingredient can make the real misfit

Each plant has 6 terms, and its c_m are fitted to the node's real σ₀–σ₁₂. Each is refitted in the kstar basis, the
real series' #672 twin class. The real series' row is #672's (§9.2). Judged by nothing.

| plant | M_min in the kstar basis at ω/ω∞ 0.99, 1.00, 1.01 | χ at 22 terms |
|---|---|---|
| α = −0.5 | 18, 18, 18 | 4.5×10⁻⁹ to 1.1×10⁻⁸ |
| α = −0.25, +0.25, +0.5 | 17 at every node | ≤ 1.4×10⁻⁹ |
| α = +1 | 7, 7, 7 | 10⁻⁴⁷ to 10⁻⁴⁶ |
| near541 | 19, 21, 21 | 4.2×10⁻⁷, 1.9×10⁻³, 1.2×10⁻² |
| nozero | 23, 23, 23 | 2.5×10⁵, 2.9×10⁵, 3.4×10⁵ |
| Z1's plant, zero 3.6×10⁻³ off x_ref | 23, 23, 23 | 5.2×10⁴, 5.5×10⁴, 6.1×10⁴ |
| zpade's plant, zero at the real series' Padé zero | 23, 23, 23 | 9.72×10⁴, 9.13×10⁴, 8.61×10⁴ |
| the real series (#672) | 23, 23, 23 | 9.70×10⁴, 9.12×10⁴, 8.60×10⁴ |

- **The near end is seen, but weakly.** Every α in ±0.25, ±0.5 costs a plant 11–12 terms, and moving P0 to #541's near
  end costs 13–15. That is why K2(b) fails. α = 1 is no new class, since s T_m(2s − 1) is a polynomial of degree
  m + 1, so a 6-term α = 1 density is a 7-term α = 0 one. The other way round, the kstar plant needs 17 terms in the
  α = 0.5 basis and 18 in the nozero basis.
- **The real series' own zero is not the plants'.** The [11/11] Padé zero of the real Σσ_k x^k lies at
  7.3527 + 0.0765i, 7.3941 − 0.0000i and 7.4344 − 0.0773i. That is 6.7×10⁻³, 5.9×10⁻³ and 5.1×10⁻³ from x_ref. Its
  spread over [10/12], [12/10], [10/10], [11/10] and [10/11] is 8.4–8.8×10⁻⁵. On the K2 and Z1 plants, whose zeros
  are known, the Padé zero is off by 1.2–1.7×10⁻⁵. This is a calibration on 6-term plants, not a bound.
- **A zero 6×10⁻³ off reproduces the real misfit.** The plant whose zero sits at the real Padé zero misfits the kstar
  twin by χ at 22 terms within 0.03–0.19% of the real series' value at every node. Its l2 at 20 terms at ω∞,
  2.01×10⁷, is within 0.7% of the real series' 2.00×10⁷ (#684, `I684-mac/diag2.json`). Z1's plant, whose zero is
  3.6×10⁻³ off, misfits by 5–6×10⁴. That is in proportion to the offset within 1% at every node: the zpade plant's
  offset is 1.87, 1.64 and 1.40 times Z1's, and its χ at 22 terms 1.89, 1.65 and 1.41 times. The zero locator, run on
  Z1's plant, finds the zero exactly (Z1).
- **A reading, not tested.** S(x) = (1 − x/x_ref) Q(x) + S(x_ref), with Q entire. A twin with its factor at x_ref must
  carry S(x_ref)/(1 − x/x_ref) in L, a pole at x = x_ref whose Taylor coefficients S(x_ref) x_ref^(−k) no Laplace
  integral of a short density matches. The plants' twins of §6–§12 had their zero exactly at x_ref, so they never
  met this term.

### 13.5 What this means

- **No verdict on the real twins.** The issue's own same-class control failed: the twin test sees α = 0.5 against
  α = 0 at 17 terms, not 19. By the frozen gate the real stage did not run, and the threshold was not loosened.
- **On plants, the near end cannot produce the real misfit.** Each tested near-end change, put into a 6-term plant,
  leaves a kstar twin of 17–21 terms with χ ≤ 0.012 at 22 terms. The real series needs 23 terms, with χ ≈ 9×10⁴. This
  is the argument #684 made for the far end.
- **The zero factor can.** A plant that differs from the kstar class only by having its zero at the real series' own
  Padé zero, 5–7×10⁻³ from x_ref, reproduces the real kstar misfit within 0.2% at every node. So the size of the misfit
  that #672 and #684 found is the size this offset alone produces. Whether the real series has a short twin once its
  zero is in place is what the zpade and zfit variants would decide. Their controls (C0, Z1) pass.
- **An extrapolation.** If the misfit stays proportional to the offset, as it is between Z1's plant and zpade's, a
  zero placed by Padé to 10⁻⁵ would still leave χ ≈ 10² at 22 terms. So zfit, which locates a planted zero to
  better than 10⁻¹⁶, is the variant that can decide.
- **What this does to earlier comparisons.** Every plant of §2–§12 has its zero at x_ref. So each comparison of a
  plant's twin misfit with the real series' carries this offset. Examples are #684's "a plant with its far end 0.18
  off misfits by less than 10⁻³" against the real 3×10⁴, and #667's low set reaching the real misfit. This is reported
  here, not corrected.
- **Status.** Numerical evidence on plants. Nothing about the real series' twins is judged here.

### 13.6 A proposed amendment, for the coordinator

The issue treats the zero factor separately from the near end, but the frozen gate tied both to K2. One amendment, not
applied here:

| check | proposed |
|---|---|
| gate, zero factor | nozero, zpade and zfit, and the context variants z…, rationozero, ratiozpade and zfitratio, run if K0, every C0 and Z1 pass |
| gate, near end | K2 gates the near-end variants only (a…, near541, their combinations, p0fit, afit). It failed, so they stay unrun |
| the rest | unchanged: C1, C2, `--mutate=c1dup`, the fits rule (M_min ≤ 20 at all three nodes) and zfit's location by l2 at M = 20 |

### 13.7 Proposed text for proof/D_entire.md

In 7.4, after the bullet "Nor does a weak second singular set past the arc (#667)":

```diff
+- **The near end does not account for it, and the zero factor may (#689).** On plants matched to σ₀–σ₁₂, a near-end
+  exponent of ±0.25 or ±0.5, or #541's extrapolated near end, costs the κ⋆ twin 11–15 terms, with χ ≤ 0.012 at 22
+  terms. That is far below the real series' 9×10⁴, and the planted control on the exponent failed (17 terms where 19
+  were required), so the real twins were not refitted. The plants' zero factor sits at x_ref = 7.400 at ω∞. The real
+  series' own Padé zero lies 5–7×10⁻³ from it at every node. A plant whose zero is at that point misfits the κ⋆ twin
+  within 0.2% of the real series at every node. So the real misfit is the size a misplaced zero factor gives, and the
+  twin test with the zero in place is still to be run (notes/PADE_FAR_END.md §13).
```

### 13.8 The gate amended (#702), before any real run

13.6's amendment, applied in `pade_twin_near.py`'s `AMENDED` and here before the `real` stage was first run. No
threshold changed, and no control was rerun: the real stage reads #689's `control.json` (`I689-mac/`, raw fade0a9),
whose verdicts are K0, C0 and Z1 pass, K2 fails.

| check | as amended |
|---|---|
| gate, zero factor | the variants that change no near end run if K0, every C0 and Z1 pass: kstar, nozero, zpade, zfit, and the context variants z…, nozeroex-1, ratio, rationozero, ratiozpade and zfitratio |
| gate, near end | the variants that change the near end's exponent or position run only if K2 passes as well: a…, near541, near541a…, nozeroa…, ratioa…, rationear541, p0fit and afit. K2 failed, so they do not run |
| verdict | names the fitting judged variants of the groups that ran. If none fits, none of the tested zero factors gives a short twin, and the near ends are reported as untested |
| unchanged | C1 and C2, `--mutate=c1dup` (on the non-located variants that run), the fits rule (M_min ≤ 20 at all three nodes), zfit's location by l2 at M = 20, and its C0 at the located zero (χ ≤ 10⁻³⁰) |

The reason. K2 tests whether the twin test resolves a near-end exponent of 0.5 against 0, so it bears on the near-end
variants only. The zero-factor variants have their own planted controls, C0 for each basis and Z1 for the locator,
and both pass. 13.4 found, on plants, that the zero's offset alone reproduces the real misfit, so the zero factor is
the ingredient left to test on the real series.

Three variants are in neither of 13.6's lists, kstar, ratio and nozeroex-1. None changes the near end, so they run
with the zero-factor group. kstar is the baseline that C2 needs. ratio and nozeroex-1 are context only.

## 14. The real twins with the zero factor in place (#702)

§13's real stage, with the gate amended as in §13.8. The zero-factor variants are fitted to the real σ₀–σ₂₂ in the
chord class. The near-end variants did not run, since K2 failed.

### 14.1 What ran

One process under `nice -n 10`, single-threaded, with `pade_twin_near.py` at e31b537f. The real stage reads #689's
`control.json` (`I689-mac/`, raw fade0a9), copied unchanged. The records are in the raw-data repository's `I702-mac/`
(ff0920c).

| run | UTC | exit |
|---|---|---|
| `real` | 2026-11-13 17:19–17:30 | 0 |
| `real --mutate=c1dup` | 17:30–17:32 | 1 (fires) |

### 14.2 The checks

| check | result | verdict |
|---|---|---|
| amended gate | K0, every C0 and Z1 passed, K2 failed. The 17 variants that change no near end ran, and the 24 near-end variants did not | as frozen |
| C1, 67 scans (51 judged and context, 12 widened, 4 J 1500) | below n, χ at 250 digits equals χ at 150 in double precision; at M = n, χ ≤ 5.3×10⁻¹⁰⁶ at 150 digits and 4.2×10⁻²⁰⁶ at 250 | OK |
| C2, kstar against #672 | M_min = 23, and χ at 22 terms 96978.58, 91162.72 and 86025.38, equal to #672's to the 7 digits stored | OK |
| C0 at the located zero, zfit | the plant with its zero there, refitted in its own basis, has χ = 6.5×10⁻³⁷ to 1.5×10⁻³⁶ | OK |
| C0 at the located zero, zfitratio | χ = 3.5×10⁻³⁷ to 1.2×10⁻³⁶ | OK |
| `real --mutate=c1dup` | the amended C1 fires on all 45 scans with M_min = n, and every M = 22 row still agrees. No scan has M_min < n | fires |
| widened errors | every χ at 22 terms within 1.4×10⁻¹³ relative, and M_min = 23 everywhere, so no judged verdict changes | OK |

### 14.3 Results: no variant fits

**No variant fits. Every scan has M_min = M_lo = 23, at every node.** By the frozen verdict, as amended, none of the
tested zero factors gives a short twin. The near ends are untested.

The least-squares twin at ω/ω∞ = 0.99, 1.00 and 1.01. M_min = 23 in every cell, and √23 = 4.8.

| variant | zero factor | χ at 22 terms | l2 at 20 terms |
|---|---|---|---|
| kstar | at x_ref | 9.70×10⁴, 9.12×10⁴, 8.60×10⁴ | 2.39×10⁷, 2.00×10⁷, 2.44×10⁷ |
| nozero | none | 269, 256, 260 | 1.07×10⁵, 9.60×10⁴, 1.41×10⁵ |
| zpade | at the [11/11] Padé zero | 636, 698, 720 | 8.15×10⁴, 6.70×10⁴, 9.31×10⁴ |
| zfit | located by l2 at 20 terms | 411, 402, 427 | 7.15×10³, 7.17×10³, 9.14×10³ |
| context: nozeroex-1 | none, far exponent β − 2 | 299, 286, 293 | 1.21×10⁵, 1.08×10⁵, 1.59×10⁵ |
| context: z ± 0.01, ± 0.01i | x_ref moved | 5.4×10⁴ to 2.5×10⁵ | 1.3×10⁷ to 7.0×10⁷ |
| context: z ± 0.1, ± 0.1i | x_ref moved | 1.1×10⁶ to 2.3×10⁶ | 2.6×10⁸ to 6.3×10⁸ |
| context: ratio | at x_ref | 3.46×10⁴, 3.43×10⁴, 3.48×10⁴ | 1.00×10⁷, 8.77×10⁶, 1.14×10⁷ |
| context: rationozero | none | 290, 280, 311 | 1.35×10⁵, 1.21×10⁵, 1.73×10⁵ |
| context: ratiozpade | at the Padé zero | 348, 345, 329 | 2.77×10⁴, 3.94×10⁴, 8.80×10⁴ |
| context: zfitratio | located | 432, 426, 468 | 8.36×10³, 8.44×10³, 1.13×10⁴ |

The ratio rows have the far end at #541's ratio-law κ. J 1500 at ω∞ gives M_min = 23 for each judged variant, with
χ at 22 terms within 1.5×10⁻³ relative of J 1250's (zfit at the zero located on J 1250).

### 14.4 The located zero

zfit's zero, located by l2 at 20 terms. Both starts, x_ref and the Padé zero, end within 2.4–5.1×10⁻¹¹ of each other,
so it is a local minimum, not a global one.

| ω/ω∞ | zfit's zero | the [11/11] Padé zero | difference | Padé spread over orders | l2 at 20 terms / √23 |
|---|---|---|---|---|---|
| 0.99 | 7.3527443 + 0.0765244i | 7.3527416 + 0.0765021i | 2.2×10⁻⁵ | 8.8×10⁻⁵ | 1490 |
| 1.00 | 7.3940843 − 0.0000139i | 7.3940871 − 0.0000330i | 1.9×10⁻⁵ | 8.5×10⁻⁵ | 1500 |
| 1.01 | 7.4343739 − 0.0772437i | 7.4343831 − 0.0772603i | 1.9×10⁻⁵ | 8.4×10⁻⁵ | 1910 |

The zero located with the ratio-law far end, zfitratio's, lies 1.7–3.9×10⁻⁵ from the Padé zero and 3.2–4.0×10⁻⁵ from
zfit's. Every located zero lies 5.1–6.7×10⁻³ from x_ref.

Z1 calibrated the locator on a plant inside its class, where it finds the zero exactly. Here the class misfits by
1500–1900 √23 at the located zero, so the located zero is the best zero of a model that does not fit. Its agreement
with the Padé zero is a consistency check, not a calibrated estimate. The ± here are distances, not error bars.

### 14.5 What this means

- **The zero factor in place gives no short twin either, by the frozen rule.** With the zero removed, at the real
  series' Padé zero or located by fit, every chord twin with P0, κ⋆ and the plants' exponent needs all 23 terms at every
  node. With the zero located, l2 at 20 terms stays 1490–1910 times √23, so no 20-term twin exists for any zero near
  the located one.
- **The zero's offset was most of the misfit's size.** At x_ref the real kstar twin misfits by χ = 8.6–9.7×10⁴ at 22
  terms. With the zero located it misfits by 400–430, 200–240 times less, and with no zero factor by 256–269, 330–360
  times less. l2 at 20 terms falls 2700–3300 times with the zero located. So §13.4's reading holds for the size: a
  plant whose zero is 6×10⁻³ off reproduces the real misfit, and the real series with its zero in place keeps 0.3–0.5%
  of it.
- **What remains is not the zero.** §13.5 extrapolated χ ≈ 10² at 22 terms for a zero placed to 10⁻⁵. The located
  zero gives 400–430, and it minimises l2 at 20 terms over the zero, where a misfit made by the zero alone would fall
  to the noise as on Z1's plant. So a misfit of a few hundred error units at σ₁₁–σ₂₂ needs an ingredient the chord
  class with P0 and κ⋆ does not have.
- **The far end no longer helps.** With the zero at x_ref the ratio-law far end lowers χ at 22 terms 2.5–2.8 times
  (#684). With the zero located it raises it by 5–10% (zfitratio against zfit), and with no zero factor by 8–20%.
- **For the earlier sections.** These are comparisons of quoted numbers, not reruns. #703 reruns them.
  - §9 (#672): "no short twin in these classes" holds in the chord class with the zero moved, located or removed. Its
    misfit size, 0.9–1.3×10⁵, was the zero's offset. The arc classes were not refitted here (§14.7 does).
  - §11 (#684): "the far end alone does not account for it" holds. A plant whose far end is 0.18 off misfits by
    7–9×10⁻⁴ at 22 terms, and the real series by 400 with its zero located. "Of the two, the far end matters far more"
    does not hold with the zero located.
  - §12 (#667): "a set near P0 + κ⋆ cannot explain the twin misfit" no longer holds by its margin. Its plants' χ at 22
    terms reach 3.4×10⁻³ of the real series' with the zero at x_ref, about 310 at ω∞ in the chord basis. With the zero
    located the real misfit is 402 there, and with no zero factor 256. The plants had their zeros at x_ref in their
    own bases, so their numbers carry no offset. The low set's plants misfit about 25–1000 times more than the real
    series now.
- **Status.** Numerical evidence. The verdict is the frozen one, under §13.8's amended gate. The statements about the
  located zero rest on a local search from two starts.

### 14.6 Proposed text for proof/D_entire.md

In 7.4, replacing the bullet "The near end does not account for it, and the zero factor may (#689)":

```diff
-- **The near end does not account for it, and the zero factor may (#689).** On plants matched to σ₀–σ₁₂, a near-end
-  exponent of ±0.25 or ±0.5, or #541's extrapolated near end, costs the κ⋆ twin 11–15 terms, with χ ≤ 0.012 at 22
-  terms. That is far below the real series' 9×10⁴, and the planted control on the exponent failed (17 terms where 19
-  were required), so the real twins were not refitted. The plants' zero factor sits at x_ref = 7.400 at ω∞. The real
-  series' own Padé zero lies 5–7×10⁻³ from it at every node. A plant whose zero is at that point misfits the κ⋆ twin
-  within 0.2% of the real series at every node. So the real misfit is the size a misplaced zero factor gives, and the
-  twin test with the zero in place is still to be run (notes/PADE_FAR_END.md §13). The bullets above compare twins
-  whose zero factor sits at x_ref, so their statements about the real series carry that offset.
+- **The near end does not account for it (#689), and the zero factor accounts for its size only (#702).** On plants
+  matched to σ₀–σ₁₂, a near-end exponent of ±0.25 or ±0.5, or #541's extrapolated near end, costs the κ⋆ twin 11–15
+  terms, with χ ≤ 0.012 at 22 terms. The planted control on the exponent failed (17 terms where 19 were required), so
+  the real twins were not refitted with a changed near end. The plants' zero factor sits at x_ref = 7.400 at ω∞, and
+  the real series' own zero lies 5–7×10⁻³ from it at every node. With the zero there, located by fit or removed, the
+  real chord twin still needs all 23 terms at every node. But its misfit at 22 terms falls from 9×10⁴ to 256–430, and
+  with the zero located no 20-term twin exists near it (l2 at least 1490 times √23). The far end at the ratio-law κ no
+  longer lowers the misfit. So most of the misfit quoted above is the zero's offset, and what is left, a few hundred
+  error units, needs an ingredient the chord class with P0 and κ⋆ lacks (notes/PADE_FAR_END.md §13–14). The bullets
+  above compare twins whose zero factor sits at x_ref. #672's and #684's conclusions survive in the chord class, but
+  #667's margin for a set near P0 + κ⋆ does not.
```

### 14.7 The arc classes with the zero located (#705)

§14 refitted the chord class only. §15.3 quotes the stepped-arc and smooth-arc misfits at the chord's located zero,
513–539 at 22 terms, but no arc twin had its zero located in its own class. Here zfit and nozero run in #684's
stepped-arc and smooth-arc classes, with the zero located in each class as §14 located it in the chord class.

**Method.** `solver/inner_amp/pade_twin_arcz.py`, which reuses the code of §13–§15 unchanged.

- **The bases** are §11's: the stepped arc (w = 1, 2, 1, 2) and the smooth arc (w = 1) of FarArc from P0 to κ⋆, with
  ex = β − 1 and exact moments, and the zero factor at a given zero or none (`pade_second_zero.zbasis`, §15.1).
- **The locator** is §13.1's: Nelder–Mead on log l2 of the least-squares twin at M = 20, from x_ref and from the
  [11/11] Padé zero, the lower l2 kept (`pade_twin_near.locate_complex`), now in each class's basis.
- **The fits, sizes and C1** are §9's (`pade_twin_size.scan`): mpmath's QR at 150 digits, checked at 250. No fit here
  goes through numpy.
- **The plants** are §2.2's arcjump and arc, with the zero moved and c_m refitted to the real σ₀–σ₁₂
  (`pade_second_zero.rezero`).
- **The reference.** The chord class is located again, and must give §14's zero (R0).

New in the script are only the locator's basis, a class's moments kept at 150 digits with the zero factor applied per
call, and the stages. The selftest finds that basis equal to `zbasis` bit for bit in the chord, stepped-arc and
smooth-arc classes, at ZLOC and with no zero, and equal to §14's chord locator basis at M = 20. `--mutate=basis`, one
moment times 1 + 10⁻³⁰, fails all seven comparisons.

The variants, per class and node, are zfit (the zero located in that class) and nozero (no zero factor), both judged.
The context variants are kstar (the zero at x_ref, #672's twins), zchord (the zero at §14's chord-located zero ZLOC)
and zpade (the [11/11] Padé zero), and the judged variants with the errors widened to the strings' rounding (§10.5).

**Frozen criteria.** Written into the script's `FROZEN` (b470202d) and the raw-data folder's README (raw 64a18a94)
before the control and real stages were first run.

| check | criterion |
|---|---|
| Z1, planted | per class and node, the class's plant with its zero at x_ref + 0.003 + 0.002i: (a) χ ≤ 10⁻³⁰ in its own basis at its own M; (b) the locator, started as for zfit, returns that zero within 10⁻⁴ |
| C0 | the class's plant of each non-located variant (nozero, kstar, zchord, zpade) has χ ≤ 10⁻³⁰ in that variant's basis. At the located zero, in the real stage, the same, or that class's zfit is not judged |
| gate | a class's real stage runs only if its Z1 and every C0 pass at every node |
| R0 | the chord locator returns §14's zero within 10⁻⁸, and the chord zfit and nozero χ at 22 terms are §14's within 10⁻⁶ relative, at every node. Otherwise the arc results are a discrepancy, not judged |
| C1, C2 | C1 as amended in §9.1, on every scan; if it fires on real data the work stops. kstar reproduces #672 in each class (M_min = 23, 10⁻³ relative), and zchord §15.3's χ at ZLOC (10⁻⁶). A C2 failure is a discrepancy, reported |
| mutations | `control --mutate=zero` (every basis' zero + 0.01): Z1(a) and every C0 with a zero factor must fail, the nozero C0 pass. `control --mutate=locate` (the locator returns x_ref): Z1(b) must fail everywhere. `real --mutate=c1dup` (§9.1) on every real scan, zfit at its located zero: C1 must fire on every scan with M_min = n and pass below n. `real --mutate=locate`: R0 must fail at every node. Each exits 1 |
| fits | a variant fits in a class if M_min ≤ 20 at all three nodes |
| verdict | per class: a short real twin with the zero located exists if zfit fits, and one without a zero factor if nozero fits. If neither fits, the class has no twin of 20 terms with the zero located or removed |

Seen before the freeze, and disclosed: one timing check fitted the real series at ω∞ in the stepped-arc basis at ZLOC
at M = 20, and gave l2 = 36318.46, §15.3's value. No zero was located in an arc class before the freeze.

**Results: the controls.** All runs used at most two processes, each under `nice -n 10` and single-threaded,
2026-12-18 19:58–20:50 UTC. The records are in the raw-data repository's `I705-mac/` (8f9ef442). The control and real
stages ran at b470202d. The two real-stage mutations ran at a394083c, which changes no criterion: it takes the
locator's distances at 60 digits, where `real.log`'s R0 line at ω/ω∞ = 0.99 had taken one at mpmath's default 15.

| check | result | verdict |
|---|---|---|
| selftest | the locator's basis equals `zbasis` and §14's bit for bit; `--mutate=basis` fails all seven; exits 0 and 1 | OK, fires |
| Z1(a), the moved-zero plant in its own basis | χ = 1.9×10⁻³⁷ to 1.5×10⁻³⁶ at M = 6, in both classes at every node | OK |
| Z1(b), the locator on that plant | the plant's zero to 4.6×10⁻²⁸ to 1.7×10⁻²⁷, l2 at 20 terms e^(−40.7) to e^(−39.4); the two starts agree within 3.1×10⁻²⁷ | OK |
| C0, 4 bases × 2 classes × 3 nodes | χ ≤ 2.5×10⁻³⁶ in all 24; every plant has M = 6 and fits σ₀–σ₁₂ within 2.8×10⁻⁴ | OK |
| `control --mutate=zero` | Z1(a) (χ ≥ 5.1×10¹⁶) and the 18 C0 with a zero factor (χ ≥ 5.2×10¹⁶) fail, and the 6 nozero C0 pass; exit 1 | fires as frozen |
| `control --mutate=locate` | Z1(b) is off by 3.6×10⁻³ in both classes at every node; exit 1 | fires as frozen |
| gate | both classes pass | the real stage runs |

Context: Z1's plant, whose zero is 3.6×10⁻³ off x_ref, needs 23 terms in its class's kstar basis, with χ = 6.6–7.7×10⁴
at 22 terms. As in the chord class (§13.4), that offset alone makes a misfit of the order of the real series' there,
1.1–1.3×10⁵.

**Results: the real series.** `real`, 20:38–20:48 UTC.

| check | result | verdict |
|---|---|---|
| R0, the chord locator on the real series | §14's zero at every node, 1.7–4.5×10⁻⁴⁰ apart at 60 digits (from `real.json`); the chord zfit and nozero χ at 22 terms equal §14's | OK |
| C1, 36 scans and 12 with widened errors | below n, χ at 250 digits equals χ at 150; at M = n, χ ≤ 1.5×10⁻¹⁰⁷ at 150 digits and 2.9×10⁻²⁰⁷ at 250 | OK |
| C2 | kstar: M_min = 23, and χ at 22 terms within 7.7×10⁻⁸ relative of #672's, in both classes; zchord within 2.2×10⁻¹⁶ of §15.3's | OK |
| C0 at the located zero | χ = 2.1×10⁻³⁷ to 1.0×10⁻³⁶ | OK |
| `real --mutate=c1dup` | the amended C1 fires on all 36 scans with M_min = n; no scan has M_min < n; exit 1 | fires |
| `real --mutate=locate` | R0 is off by 5.1–6.7×10⁻³; exit 1 | fires |
| widened errors | χ at 22 terms within 1.1×10⁻¹³ relative, and M_min = 23 everywhere, so no judged verdict changes | OK |

**No variant fits. Every arc scan has M_min = M_lo = 23, at every node.** By the frozen verdict, neither the stepped
arc nor the smooth arc has a twin of 20 terms with the zero located or removed.

The least-squares twin at ω/ω∞ = 0.99, 1.00 and 1.01. M_min = 23 in every cell, and √23 = 4.8. The chord rows are
§14's.

| class | variant | χ at 22 terms | l2 at 20 terms | l2 at 20 terms / √23 |
|---|---|---|---|---|
| stepped arc | zfit | 563, 541, 560 | 9.53×10³, 9.41×10³, 1.17×10⁴ | 1990, 1960, 2430 |
| | nozero | 375, 350, 343 | 1.37×10⁵, 1.21×10⁵, 1.75×10⁵ | 2.9, 2.5, 3.7 ×10⁴ |
| | context: zchord | 529, 513, 537 | 4.28×10⁴, 3.63×10⁴, 4.74×10⁴ | 8920, 7570, 9890 |
| | context: zpade | 750, 867, 921 | 1.42×10⁵, 1.04×10⁵, 1.03×10⁵ | |
| | context: kstar | 1.24×10⁵, 1.15×10⁵, 1.06×10⁵ | 2.97×10⁷, 2.46×10⁷, 2.94×10⁷ | |
| smooth arc | zfit | 555, 533, 551 | 9.34×10³, 9.21×10³, 1.14×10⁴ | 1950, 1920, 2380 |
| | nozero | 365, 342, 335 | 1.34×10⁵, 1.19×10⁵, 1.71×10⁵ | 2.8, 2.5, 3.6 ×10⁴ |
| | context: zchord | 529, 513, 539 | 4.19×10⁴, 3.56×10⁴, 4.64×10⁴ | 8730, 7420, 9680 |
| | context: zpade | 758, 876, 929 | 1.42×10⁵, 1.05×10⁵, 1.07×10⁵ | |
| | context: kstar | 1.27×10⁵, 1.18×10⁵, 1.08×10⁵ | 3.00×10⁷, 2.48×10⁷, 2.97×10⁷ | |
| chord (§14) | zfit | 411, 402, 427 | 7.15×10³, 7.17×10³, 9.14×10³ | 1490, 1500, 1910 |
| | nozero | 269, 256, 260 | 1.07×10⁵, 9.60×10⁴, 1.41×10⁵ | |

At the located zero, χ at 20 and 21 terms is 5.5–7.5×10³ and 5.5–7.2×10³ in both arc classes.

The located zeros. Both starts end within 1.8–4.4×10⁻¹¹ of each other in each arc class, so each is a local minimum,
not a global one.

| ω/ω∞ | stepped arc's zero | smooth arc's zero | from the chord's (§14), stepped, smooth | from the [11/11] Padé zero, stepped, smooth |
|---|---|---|---|---|
| 0.99 | 7.3527479 + 0.0765329i | 7.3527474 + 0.0765328i | 9.2×10⁻⁶, 9.0×10⁻⁶ | 3.1×10⁻⁵, 3.1×10⁻⁵ |
| 1.00 | 7.3940909 − 0.0000089i | 7.3940905 − 0.0000087i | 8.3×10⁻⁶, 8.0×10⁻⁶ | 2.4×10⁻⁵, 2.5×10⁻⁵ |
| 1.01 | 7.4343816 − 0.0772429i | 7.4343813 − 0.0772425i | 7.8×10⁻⁶, 7.5×10⁻⁶ | 1.7×10⁻⁵, 1.8×10⁻⁵ |

The two arc classes' zeros lie 4.9–5.2×10⁻⁷ apart.

**What this means.**

- **No class gives a short twin with the zero located, by the frozen rule.** With the zero located in its own class or
  removed, every stepped-arc and smooth-arc twin with P0, κ⋆ and β − 1 needs all 23 terms at every node. At the
  located zero, l2 at 20 terms stays 1920–2430 times √23, so no 20-term twin exists for any zero near it. Together
  with §14, #672's "no short twin in these classes" holds in all three classes with the zero located or removed.
- **The arcs misfit more than the chord, as at x_ref.** With the zero located, χ at 22 terms is 1.29–1.37 times the
  chord's and l2 at 20 terms 1.25–1.33 times. With no zero factor, χ at 22 terms is 1.29–1.40 times. The two arc
  classes agree within 3% everywhere.
- **The zero is located alike in all three classes.** The arc zeros lie 7.5–9.2×10⁻⁶ from the chord's and
  5×10⁻⁷ from each other, against x_ref's offset of 5–7×10⁻³. As §14.4 says for the chord, each is the best zero of a
  model that does not fit, so this is agreement between classes, not a calibrated estimate. The ± here are distances.
- **Locating the zero in the class acts at 20 terms, not at 22.** Moved from the chord's zero to its own, an arc
  twin's l2 at 20 terms falls 3.9–4.5 times, and its χ at 22 terms rises 2–7%. The locator minimises the first.
- **Status.** Numerical evidence. The verdict is the frozen one. The located zeros rest on a local search from two
  starts.

**Proposed text for proof/D_entire.md.** In 7.4, the last sentence of the bullet "The near end does not account for it
(#689), and the zero factor accounts for its size only (#702)":

```diff
-  above compare twins whose zero factor sits at x_ref. #672's and #684's conclusions survive in the chord class, but
-  #667's margin for a set near P0 + κ⋆ does not.
+  above compare twins whose zero factor sits at x_ref. #672's conclusion survives in all three classes with the zero
+  located in each or removed (#705: no stepped-arc or smooth-arc twin of 20 terms, l2 at 20 terms at least 1920 times
+  √23), and #684's in the chord class, but #667's margin for a set near P0 + κ⋆ does not (notes/PADE_FAR_END.md §14.7).
```

## 15. #667's and #684's plants with the zero factor at the real zero (#703)

Every plant of §2–§12 has its zero factor at x_ref, 5–7×10⁻³ from the real series' own zero, so each comparison of a
plant's twin misfit with the real series' carried that offset (§13.5). §14 located the real zero by fit and found the
real κ⋆ chord twin's misfit at 22 terms to be 402–427 there. Here #667's two-set plants and #684's far-end plants are
rebuilt with their zero at that located zero, and compared with the real series in bases with the same zero.

### 15.1 Method

`solver/inner_amp/pade_second_zero.py`.

- **The zero.** ZLOC is §14's located zero (zfit) per node, from `I702-mac/real.json` to 40 digits, for example
  7.3940842931 − 0.0000139i at ω∞. It is used, not the [11/11] Padé zero, because the real misfit of 402 is quoted in
  its basis. Every plant's zero factor and every basis' zero factor is `planted_plants.factor([ZLOC])` at the plants'
  60 digits, so a plant and a basis share the zero exactly.
- **Plants.** #667's (§12.1), with only the zero factor moved to ZLOC and the main density's c_m refitted to the real
  σ₀–σ₁₂. #684's (§11.3): #547's chord2 plant with its far end at |P1| = 1.85 on κ⋆'s ray (K1), and the chord2
  plants of the ratio-law κ and the k = 8–10 poles, with the same change.
- **Bases.** The judged basis, zk/chord, is the κ⋆ chord twin with the zero at ZLOC, §14's zfit basis. As context,
  #667's other 14 bases with the zero at ZLOC, and the chord basis without a zero factor. The residuals at every M
  come from one Householder QR per basis (§12.1), with the real series' errors for every plant.
- **The judge.** #667's (a) and (b), unchanged. (c′) replaces #667's (c): in zk/chord, M_min = 23 and χ₂₂ within a
  factor 10 of the real series' in the same basis (411, 402, 427).
- **The relocation, judged apart as (c″).** The real misfit of 402 is the misfit after its zero was located by l2 at
  20 terms. The same locator, run on a plant, may move the plant's zero and lower its misfit. So (c″) is (c′) in the
  κ⋆ chord basis with the zero at the plant's own located zero. The locator is Gauss–Newton in w = 1/x₀ with the
  coefficients projected out (variable projection, Golub and Pereyra 1973). Each step solves the least-squares fit at
  M = 20 against the columns plus the model's derivative in w, Σ c_m ∂col_m/∂w, whose coefficient is the step, and is
  halved until l2 falls. Started from ZLOC, every accepted step lowers l2 at 20 terms. So at the located zero
  χ₂₂ ≤ l2₂₂ ≤ l2₂₀ ≤ l2₂₀(ZLOC), and a plant with l2₂₀(ZLOC) < 0.1 χ₂₂(real) fails (c″) without being relocated.

Reference: G. H. Golub and V. Pereyra, "The differentiation of pseudo-inverses and nonlinear least squares problems
whose variables separate", SIAM J. Numer. Anal. 10, 413–432 (1973), doi:10.1137/0710036 (variable projection). The
entry was checked against the Scilit and BibSonomy records through a web search, not against the publisher's page.

The selftest (`python3 pade_second_zero.py --selftest`) checks three things:

1. The new bases with the zero at x_ref equal `pade_twin_end.end_basis`'s bit for bit, in the chord, stepped-arc and
   smooth-arc classes.
2. The η = 0 chord2 plant at ZLOC equals `pade_twin_near.NearPlant` with that zero, σ₀–σ₃₁ exactly.
3. The locator, on the chord2 plant with its zero at ZLOC + 0.003 + 0.002i and started from ZLOC, returns the plant's
   zero within 10⁻¹². `--mutate=gn`, which returns the start unsearched, must fail it.

### 15.2 Frozen criteria

Written into the script's `FROZEN` and here before the `control`, `far` and `grid` stages were first run.

| check | criterion |
|---|---|
| grid, part near | chord2 or arc; the curves seg(a, b) (9) and sum; α = 0 or β − 1; η = 10⁻², 2×10⁻², 5×10⁻², 10⁻¹; φ = 0°, 90°, 180°, 270°. That makes 640 plants, run first |
| grid, part rest | #667's 1584 plants not in part near (1264), with η = 10⁻⁹ to 10⁻¹ in decades and the low curve |
| nodes | every plant at ω∞. ω/ω∞ = 0.99 and 1.01 for each plant that passes (a), (b) and (c′) or (c″) at ω∞, the plants that pass (a) and (c′) there (at most 60, smallest D first) and (a) and (c″) (at most 60, smallest D″), and the 20 with the smallest D |
| (a), (b) | #667's: m_DA ≤ 5, d_P ≤ 0.03 |
| (c′) | in zk/chord, M_min = 23 and 0.1 ≤ χ₂₂ / χ₂₂(real) ≤ 10, with χ₂₂(real) the real series' in the same basis |
| (c″) | (c′) in the κ⋆ chord basis with the zero at the plant's own located zero, against the same χ₂₂(real). Evaluated only if R5 passes. A plant with l2₂₀(ZLOC) < 0.1 χ₂₂(real) fails it unrelocated |
| reproduces | (a), (b) and (c′) at all three nodes. Apart, the same with (c″) |
| the question | counts of (c′), (a)+(c′), (b)+(c′) and all three at ω∞, and at all three nodes for the plants run there; the same with (c″) |
| closest | D = max(m_DA / 5, d_P / 0.03, d_T) with d_T = \|log₁₀(χ₂₂ / χ₂₂(real))\| in zk/chord, D_all its largest over the nodes, smallest D_all among the plants run at every node. D″ takes d_T from (c″) |
| R1, R2 | #667's: the real m_DA ≤ 5 at every node; #541's far ends reproduced |
| R3z | the real χ₂₂ by projection in zk/chord and in the chord basis without a zero factor within 10⁻⁶ relative of §14's zfit and nozero values; M_min = M_lo = 23 and C1 in both |
| R4z | the η = 0 plants: chord2 equals `NearPlant` with its zero at ZLOC, and arc equals its own FarPlant refitted at ZLOC, σ₀–σ₃₁ exactly, at every node |
| R5 | the locator on the real series, started from x_ref, returns §14's zfit zero within 10⁻⁸ at every node |
| J+ | the real series, judged as a plant, passes (a), (b) and (c′) at every node |
| J− | the η = 0 chord2 and arc plants at ω∞ fail the judge, each with M_min = 6 in its own class's κ⋆ basis at ZLOC (zk/chord, and the smooth arc) |
| gate | `far` and `grid` run only if R1–R4z, J+ and J− pass. (c″) is evaluated only if R5 passes too |
| C1 | #672's amended C1 on every plant scan. A failure is listed, and the stage exits 1 |
| far, K1z | #547's 1.85 chord2 plant at ZLOC: (a) χ ≤ 10⁻³⁰ in its own-end chord basis at ZLOC, at its own M; (b) M_min ≥ 19 in zk/chord, with χ₂₂ / χ₂₂(real). The far-end plants (ratio, pole8–10) at ZLOC in zk/chord as its sensitivity. The real series in the ratio, pole8–10 and ex ± 0.3 chord bases at ZLOC, as context |
| mutations | `control --mutate=zero` (the plants keep their zero at x_ref): J− and R4z must fail. `--mutate=bzero` (every basis' zero at ZLOC + 10⁻⁶): R3z and J− must fail. `--mutate=judge` (#667's): each of J+'s parts must fail. `far --mutate=farend` (K1's own-end basis at 1.86): K1z(a) must fail. `--selftest --mutate=gn`: selftest 3 must fail. Each exits 1 |
| context | per plant: the other 15 scans' χ₂₂ ratios and #667's (c) on the 15 bases at ZLOC; χ at 20 and 21 terms; l2 at 20 terms against the real's; the second set's share; the DA2 median; the [11/11] Padé zero of the η = 0 plants. Reported, not judged |

The earlier statements about the real misfit's size, each tested by a frozen rule. A failure is a discrepancy, reported.

| statement | survives if |
|---|---|
| S1 (#684): the far end alone does not account for the real misfit | the K1z plant's and every far-end plant's χ₂₂ / χ₂₂(real) < 0.1 in zk/chord, at every node |
| S2 (#684): the ratio-law κ or the k = 10 pole lowers the real χ₂₂ 2.3–2.7 times | the real χ₂₂ in both chord bases at ZLOC is at most χ₂₂(zk/chord) / 2.3, at every node |
| S2b (#684): the far end matters far more than the exponent | \|log χ(ratio)/χ(kstar)\| exceeds \|log χ(ex ± 0.3)/χ(kstar)\| at ZLOC, at every node |
| S3 (#684): the real misfit stays above 3×10⁴ error units | the real χ₂₂ ≥ 3×10⁴ in all five far-end chord bases at ZLOC |
| S4 (#667): a set near P0 + κ⋆ misfits at least 290 times less than the real series, even at 10% of σ₂₂ | every plant with a near curve has χ₂₂ / χ₂₂(real) ≤ 1/290 in zk/chord at ω∞. Apart with (c″)'s χ₂₂, or its bound when not relocated |
| S5 (#667): only the low set reaches the real misfit | some plant passes (c′) at ω∞, and every one that does has the low curve. Apart with (c″) |

Seen before the freeze, and disclosed.

- A timing check projected the real series at ω∞ onto zk/chord. It gave χ₂₂ = 401.7976584156973, §14's value.
- A timing check of the locator ran on one grid plant (chord2, seg(0, 0), α = β − 1, η = 10⁻¹, φ = 0°), from ZLOC
  and from x_ref. Both reached the same zero, 2.4×10⁻⁶ from ZLOC, where χ₂₂ = 31.7 and l2 at 20 terms is 497. Its
  (c′) value was not computed. Because relocation can move a plant's misfit, it is judged here as (c″), apart from
  (c′), and not left as context as first drafted.

### 15.3 Results: the controls

All runs used one process under `nice -n 10`, single-threaded, 2026-11-13 from 17:55 UTC, with `pade_second_zero.py`
at 47a37bfa. The records are in the raw-data repository's `I703-mac/` (controls, mutations and the far stage at
3a52690).

| check | result | verdict |
|---|---|---|
| selftest 1, the new bases at x_ref against `end_basis` | equal bit for bit in the chord, stepped-arc and smooth-arc classes | OK |
| selftest 2, the η = 0 chord2 plant at ZLOC against `NearPlant` | σ₀–σ₃₁ identical | OK |
| selftest 3, the locator on a planted zero 3.6×10⁻³ from its start | found to 9.5×10⁻⁵⁵ in 5 steps | OK |
| selftest `--mutate=gn` | off by 3.6×10⁻³; exit 1 | fires |
| R1, the real m_DA | 2, 1 and 1 | OK |
| R2, #541's far ends | the ratio law within 3.2–5.7×10⁻⁵, the poles past κ⋆ bit-identical | OK |
| R3z, the real χ₂₂ by projection | equal to §14's zfit and nozero values within 1.1×10⁻¹⁶ relative; M_min = M_lo = 23 and C1 in both | OK |
| R4z, the η = 0 plants at ZLOC | σ₀–σ₃₁ identical to the reference plants, chord2 and arc, at every node | OK |
| R5, the locator on the real series from x_ref | §14's zfit zero to 5.9–8.8×10⁻¹² in 6 steps, with the same l2 at 20 terms | OK |
| J+, the real series judged as a plant | passes (a), (b) and (c′) at every node | OK |
| J−, the η = 0 plants at ω∞ | M_min = 6 in their own κ⋆ basis at ZLOC (χ₂₂ ≈ 3×10⁻⁴⁷); m_DA 11 and 10, d_P 0.219 and 0.225; both fail the judge | OK |
| `control --mutate=zero` | J− and R4z fail; exit 1 | fires |
| `control --mutate=bzero` | R3z and J− fail; exit 1 | fires |
| `control --mutate=judge` | each of J+'s three parts fails; exit 1 | fires |

R5 is an independent check of §14's located zero. Gauss–Newton with the coefficients projected out shares only the
objective, l2 at 20 terms, with §14's Nelder–Mead search, and the two agree to 10⁻¹¹ at every node. Context: the
η = 0 plants' [11/11] Padé zero lies 0.9–1.4×10⁻⁵ from ZLOC, as §13.4 calibrated it on other plants.

The real series' χ₂₂ at ZLOC in each basis, the references of (c′) and of the context ratios:

| ω/ω∞ | κ⋆ chord, arc, smooth | ratio-law κ | k = 8 pole | k = 9 pole | k = 10 pole | chord, no zero factor |
|---|---|---|---|---|---|---|
| 0.99 | 411, 529, 529 | 237, 464, 440 | 276, 452, 444 | 234, 439, 421 | 196, 440, 403 | 269 |
| 1.00 | 402, 513, 513 | 235, 435, 421 | 277, 437, 433 | 229, 414, 403 | 191, 406, 383 | 256 |
| 1.01 | 427, 537, 539 | 254, 440, 433 | 306, 459, 458 | 248, 423, 418 | 206, 404, 393 | 260 |

Each far-end cell is chord, stepped arc, smooth arc. The zero was located in the κ⋆ chord class only (§14), so the
arc and far-end columns are at that zero, not at each basis' own.

### 15.4 Results: #684's comparison with the zero in place

`pade_second_zero.py far`, 18:02–18:07 UTC.

| check | ω/ω∞ = 0.99, 1.00, 1.01 | verdict |
|---|---|---|
| K1z(a), #547's 1.85 plant at ZLOC in its own-end chord basis at ZLOC | χ = 4.8×10⁻³⁷, 1.0×10⁻³⁶, 2.9×10⁻³⁷ | OK |
| K1z(b), the same plant in zk/chord | M_min = 21 at every node, as in §11.3 | OK |
| C1 on every scan of the stage | passes | OK |
| `far --mutate=farend` | K1z(a) fails at every node; exit 1 | fires |

| plant at ZLOC, in zk/chord | M_min | χ₂₂ | χ₂₂ / χ₂₂(real) |
|---|---|---|---|
| #547's chord2, far end at 1.85 (K1z) | 21 | 8.5, 7.8, 7.1 ×10⁻⁴ | 2.1, 2.0, 1.7 ×10⁻⁶ |
| far end at the ratio-law κ | 21 | 7.3, 5.6, 4.2 ×10⁻⁴ | 1.8, 1.4, 1.0 ×10⁻⁶ |
| far end at the k = 8 pole | 19 | 3–8×10⁻⁷ | 0.7–2.0×10⁻⁹ |
| far end at the k = 9 pole | 20 | 1.2–2.1×10⁻⁵ | 2.8–5.0×10⁻⁸ |
| far end at the k = 10 pole | 20 | 1.9–3.6×10⁻⁴ | 4.4–8.7×10⁻⁷ |

The real series at ZLOC, relative to its κ⋆ chord χ₂₂: the ratio-law κ gives 0.58–0.59, the k = 8, 9, 10 poles
0.67–0.72, 0.57–0.58 and 0.48, and β − 1 ∓ 0.3 changes χ₂₂ by at most 0.1%.

| statement | result | verdict |
|---|---|---|
| S1 (#684): the far end alone does not account for the real misfit | every far-end plant misfits 10⁻⁹ to 2×10⁻⁶ times the real | survives |
| S2 (#684): the ratio-law κ or the k = 10 pole lowers the real χ₂₂ 2.3–2.7 times | 1.7 and 2.1 times at a fixed zero | fails, a discrepancy |
| S2b (#684): the far end matters far more than the exponent | the far end moves χ₂₂ by about 40%, ±0.3 in the exponent by at most 0.1% | survives |
| S3 (#684): the real misfit stays above 3×10⁴ error units | 191–427 in every far-end chord basis at ZLOC | fails, a discrepancy (§14 found it first) |

S2 depends on the zero. Held at ZLOC, the far end still lowers the real misfit, by 1.7–2.1 times. §14's zfitratio
located the zero again together with the ratio-law far end and found χ₂₂ 5–10% higher. So whether moving the far end
out helps depends on whether the zero is located again with it.

### 15.5 Results: the grid

`pade_second_zero.py grid`, 18:07–19:40 UTC, one process. The record is `I703-mac/grid.jsonl` (raw-data bfd2a89).
C1 passed on every plant scan. Every one of the 1100 relocations converged, in at most 10 steps. The other 804 plants
had l2₂₀(ZLOC) < 0.1 χ₂₂(real), so by §15.1's bound they fail (c″) unrelocated.

**No plant reproduces the real series, with (c′) or with (c″).** The far Padé poles (b) are matched by no plant at any
node. The smallest d_P is 0.145 at ω∞, and 0.136 over the 94 plants run at three nodes. **But with the zero in place,
the DA2 scatter (a) and the twin misfit (c′) now occur together.**

| criterion | at ω∞, of 1904 | at all three nodes, of the 94 run there |
|---|---|---|
| (a) | 386 | |
| (b) | 0 | 0 |
| (c′) | 136 (104 near P0 + κ⋆, 32 low) | 43 |
| (c″) | 248 | 65 |
| (a) + (c′) | **48** | **35** |
| (a) + (c″) | **91** | **50** |
| (b) + (c′), (b) + (c″) | 0 | 0 |
| all three, with (c′) or with (c″) | 0 | 0 |
| context: #667's (c), all 15 bases at ZLOC | 40 | |

Per strength, for the curves near P0 + κ⋆ and the sum set (160 plants each), at ω∞:

| η | (a) | (c′) | (a) + (c′) | (c″) | (a) + (c″) | χ₂₂ / χ₂₂(real), largest |
|---|---|---|---|---|---|---|
| 10⁻¹ | 48 | 56 | 25 | 88 | 36 | 0.78 |
| 5×10⁻² | 45 | 40 | 19 | 64 | 28 | 0.39 |
| 2×10⁻² | 53 | 8 | 4 | 40 | 16 | 0.16 |
| 10⁻² | 64 | 0 | 0 | 24 | 11 | 0.078 |
| 10⁻³ | 72 | 0 | 0 | 0 | 0 | 7.8×10⁻³ |
| 10⁻⁴ to 10⁻⁹ | 54 to 0 | 0 | 0 | 0 | 0 | 7.8×10⁻⁴ and less |

The misfit rises by one decade per decade of η, as in §12.5.

**The 35 plants that pass (a) and (c′) at all three nodes.**
- Their curves are seg(+1, +1) (19), seg(+1, 0) (8), seg(+1, −1) (6) and seg(0, +1) (2). These are the segments
  ending 0.25 past P0 + κ⋆ in Re t or Im t, at |Q| = 2.48–2.72 at ω∞, against |P0 + κ⋆| = 2.37.
- Their main density is chord2 in 30, arc in 5. Their η is 10⁻¹ (19), 5×10⁻² (12) and 2×10⁻² (4).
- In the 48 that pass at ω∞, the second set holds 2.0–12% of σ₂₂ and 3.6–58×10⁻⁵ of σ₁₂.

| ω/ω∞ | m_DA | d_P | χ₂₂ / χ₂₂(real) | l2₂₀ / l2₂₀(real) at ZLOC | l2₂₀ / l2₂₀(real), relocated |
|---|---|---|---|---|---|
| 0.99 | 3–5 | 0.254–0.270 | 0.11–0.61 | 4.8–24 | 0.22–1.11 |
| 1.00 | 3–5 | 0.245–0.259 | 0.14–0.78 | 5.3–27 | 0.27–1.37 |
| 1.01 | 3–5 | 0.235–0.247 | 0.18–0.96 | 7.2–36 | 0.33–1.67 |

Of the 48 that pass at ω∞, 13 fail at another node: (a) fails at 1.01 for 8 and at 0.99 for 3, and (c′) fails at
0.99 for 5.

**The misfit's profile over M, context, not judged.** The real series at ZLOC at ω∞ has χ = 4745, 4359 and 402 at
20, 21 and 22 terms, and l2 at 20 terms 7172. For the 48 plants passing (a) and (c′) at ω∞:
- *With the zero held at ZLOC*: χ at 20 terms is 3.5–21 times the real's, χ at 21 terms 0.25–1.65 times, and χ at 22
  terms 0.11–0.78 times.
- *With each plant's own zero located*, as the real one was: these become 0.23–1.32, 0.23–1.30 and 0.28–1.67 times,
  and l2 at 20 terms 0.23–1.37 times. The located zero lies 0.9–5.6×10⁻⁵ from ZLOC.

So once located, these plants' misfit matches the real one at 20, 21 and 22 terms within a factor 5.

Two more features of these plants, also context:
- **Their DA2 zeros sit near #541's poles.** Each has 4–10 DA2 zeros within 0.17 of #541's far poles, where the real
  series has none at ω∞.
- **Their DA2 medians fall partly in the real one's place.** The medians lie at 1.97–2.28 + 0.98–1.49i, against the
  real series' 2.20–2.30 + 1.33–1.44i (§12.5).

**The low set** (Q = 1.69 − 0.74i) now passes (c′) at η = 10⁻⁵ and 10⁻⁴ (32 plants, χ₂₂ 0.19–2.7 times the real's).
At η = 10⁻³ to 10⁻¹ it misfits 19–2700 times more than the real series. It fails (a) at every η, with m_DA = 6–11.

### 15.6 The statements

| statement | result | verdict |
|---|---|---|
| S1–S3 (#684) | §15.4 | S1 and S2b survive; S2 and S3 fail |
| S4 (#667): a set near P0 + κ⋆ misfits at least 290 times less than the real series, even at 10% of σ₂₂ | largest χ₂₂ / χ₂₂(real) 0.78 (arc, seg(+1, +1), α = 0, η = 10⁻¹, φ = 0°); 1.67 with (c″) | fails, a discrepancy |
| S5 (#667): only the low set reaches the real misfit | (c′) passes for the low set and for seg(+1, ±1), seg(+1, 0) and seg(0, +1); (c″) for 8 curves | fails, a discrepancy |
| #667 §12.6, not frozen as a statement here: no plant matches two of the three features | 35 plants pass (a) and (c′) at all three nodes | fails, a discrepancy |
| #667 §12.6: the low set gives the real misfit at 0.1–1% of σ₂₂ | it does so only at 10⁻⁵–10⁻⁴ of σ₂₂ now | fails, a discrepancy |
| #667 §12.6: the far Padé poles are the feature no plant has | no plant here has d_P ≤ 0.03; the smallest is 0.136 | survives |

These discrepancies are reported, not fixed. Each of #667's numbers compared plants with their zero at x_ref against
the real series in bases with the zero at x_ref, where the real misfit was 200–360 times larger (§14.5).

### 15.7 What this means

- **No plant reproduces the real series, by the frozen rule.** With (c′) and with (c″), no plant of the 1904 matches
  the far Padé poles at any node. That is the one feature still out of reach of every single-curve and two-set plant.
- **The ingredient left after the zero is consistent with a weak second set near P0 + κ⋆.** With the zero in place, a
  segment ending 0.25 past P0 + κ⋆ (|Q| = 2.5–2.7), holding 2–12% of σ₂₂, gives both the real DA2 scatter and the real
  twin misfit at 22 terms, within a factor 10, at all three nodes (35 plants). With its own zero located, as the
  real one was, its misfit matches the real one at 20, 21 and 22 terms within a factor 5. This is consistency, not
  location. The grid holds one density shape on one segment length, and a set nearer the origin (|Q| ≤ 2.37) gives
  too small a misfit for (c′) at the same η.
- **What such a set does not give.** It does not give #541's far poles, which these plants miss by d_P = 0.24–0.27.
  And its DA2 zeros cluster near those poles, where the real series has none.
- **The low set is no longer the candidate.** At 1.69 − 0.74i a set must be 10³ times weaker than #667 found to match
  the real misfit, and it never scatters the approximants as the real series does.
- **#684's far-end comparison survives.** A plant whose far end is 0.18 off misfits 5×10⁵ times less than the real
  series with the zero in place, so the far end alone does not account for the real misfit. With the zero held at ZLOC,
  the ratio-law far end lowers the real misfit 1.7 times, not 2.3–2.7. With the zero located again (§14) it does not
  lower it at all. Whether moving the far end helps depends on the zero.
- **Error bars.** Every factor here is a ratio of two least-squares misfits in the same basis, with the real series'
  measured errors as the unit. The ranges are spreads over plants and nodes, not error bars. The located zeros' offsets
  are distances, not uncertainties.
- **Status.** Numerical evidence on plants. The verdict is the frozen one.

### 15.8 Proposed text for proof/D_entire.md

In 7.4, two edits to the bullet "Nor does a weak second singular set past the arc (#667)", and a bullet after "The near
end does not account for it (#689), and the zero factor accounts for its size only (#702)":

```diff
   holding 10⁻⁹ to 10⁻¹ of σ₂₂, were judged on three features of the real series: no 6 differential approximants
   agree past |t| = 1.65, the [k/k] poles past κ⋆ at k = 8–10, and no single-curve twin of fewer than 23 terms. None
-  reproduces it, and none matches two features at once. No plant has the far poles within 0.03 at all three orders
-  (the closest is 0.146 away). A set near P0 + κ⋆ scatters the approximants as the real series does, but its twins
-  misfit at least 290 times less in every basis. Only the set at 1.69 − 0.74i reaches the real misfit, at 0.1–1% of
-  σ₂₂ (notes/PADE_FAR_END.md §12).
+  reproduces it. No plant has the far poles within 0.03 at all three orders (the closest is 0.146 away). With the
+  zero factor at x_ref, a set near P0 + κ⋆ scattered the approximants but misfit at least 290 times less than the real
+  series, and only the set at 1.69 − 0.74i reached its misfit. Both comparisons carried the zero's offset, and #703
+  below redoes them (notes/PADE_FAR_END.md §12).
```

```diff
+- **With the zero in place, a set near P0 + κ⋆ gives two of the three features (#703).** #667's plants were rebuilt
+  with their zero factor at the real series' located zero and judged against the real κ⋆ chord misfit there (402 at
+  ω∞). 35 plants match both the approximants' scatter and that misfit, within a factor 10, at all three nodes. Each
+  has a segment ending 0.25 past P0 + κ⋆ (|t| = 2.5–2.7), holding 2–12% of σ₂₂. With each plant's own zero located as
+  the real one was, its misfit at 20, 21 and 22 terms matches the real one within a factor 5. None has the far Padé
+  poles (d_P ≥ 0.136), so none reproduces the real series. The set at 1.69 − 0.74i reaches the real misfit only at
+  10⁻⁵–10⁻⁴ of σ₂₂, and never scatters the approximants. #547's plant with its far end 0.18 off still misfits
+  5×10⁵ times less than the real series. With the zero held, the ratio-law far end lowers the real misfit 1.7 times,
+  not 2.3–2.7 (notes/PADE_FAR_END.md §15).
```

## 16. Where the second set near P0 + κ⋆ has to be (#718)

§15's 35 plants that pass (a) and (c′) at all three nodes all have one segment shape, length 0.3 with near-end exponent
4, and their end points Q are four of the nine points of #667's lattice, those 0.25 past P0 + κ⋆ in Re t or Im t. Here
Q moves over a wider lattice around P0 + κ⋆, the segment's length and near-end exponent vary, and each plant is judged
by §15's judge, unchanged. The question is whether the passing positions are pinned to one place.

### 16.1 Method

`solver/inner_amp/pade_second_ring.py`, on top of `pade_second_zero.py` (its `ZMain`, `zbasis`, `evaluate`, `judge`,
`relocated` and `judge_reloc`, called unchanged).

- **Plants.** §15's: pref (L_main + λ L₂) / S(0) with the zero factor at ZLOC, L_main the chord2 or arc density at κ⋆
  with its c_m refitted to the real σ₀–σ₁₂ minus the second set's part. L₂ is the density s^P (1 − s)^α on the segment
  of length L from Q − L Q/|Q| to Q, so Q is a branch point of exponent α and the near end a weak one of exponent P.
- **Positions.** Q = P0 + κ⋆ + 0.25 (a + ib) at each node, with a = −1, …, 4 and b = −2, …, 4, which makes 42 lattice
  positions. At ω∞ they span |Q| = 1.92–3.76 and arg Q = 14–52°, around P0 + κ⋆ = 2.028 + 1.236i (|Q| = 2.37,
  arg 31°). #667's nine seg(a, b) are the points with |a|, |b| ≤ 1.
- **Shapes.** Six groups (main density, L, P): (chord2, 0.3, 4) and (arc, 0.3, 4), §15's shape, and the chord2 main
  with (0.15, 4), (0.6, 4), (0.3, 2) and (0.3, 6), each varied one at a time. In each, α = 0 or β − 1, and φ = 0°, 90°,
  180° and 270°.
- **Strengths, from the (c′) window.** On §15's grid, χ₂₂ / χ₂₂(real) in zk/chord is η times a constant g per curve
  and α, the same to three digits over the four phases and both main densities (`I703-mac/grid.jsonl`). That is
  because the main density lies in zk/chord's span, so only the second set misfits. Here g is measured per position,
  shape and α on one chord2 plant at η = 10⁻², φ = 0°, at ω∞. The window of η where (c′) can pass is
  [0.1/g, 10/g], cut to [10⁻⁶, 0.2]. Inside it η takes the log-midpoints of three equal bins, which put η g at about
  0.22, 1 and 4.6 for an uncut window. If the window is empty, the set is too weak for (c′) at every η ≤ 0.2, or too
  strong at every η ≥ 10⁻⁶, and η = 0.2 or 10⁻⁶ is run to show it. The same η is used at every node.
- **Nodes.** Every plant runs at ω∞. Per position and group, the plants that pass (a) and (c′) there, smallest D first,
  run at ω/ω∞ = 0.99 and then 1.01 until one passes at all three nodes. So each position's verdict is exact for the
  plants of the grid, without running every plant at every node.
- **(c″)**, judged apart, is evaluated at a node only for a plant that passes (a) there, since (a) + (c″) is the only
  use of it here.

### 16.2 Frozen criteria

Written into the script's `FROZEN` and here before the `pilot` and `ring` stages were first run. Only the selftest ran
before, and it judges no plant.

| check | criterion |
|---|---|
| plant passes | (a) and (c′) at ω/ω∞ = 0.99, 1.00 and 1.01 |
| position passes | for a group, if one of its plants passes; a position passes if it passes for some group |
| **located** | a lattice position that passes, whose four lattice neighbours (a ± 1, b) and (a, b ± 1) lie in the lattice and pass for no group, and whose four diagonal points Q + 0.25 e^{i(2k+1)π/4}, k = 0–3, pass for no group. Each neighbour is 0.25 away |
| stage 2 | the diagonal points run only around candidates, the passing lattice positions whose four lattice neighbours lie in the lattice and fail, with every group and the η and node rules above |
| not bounded | if no position is located, the region is not bounded by this rule. The report gives the passing positions with \|Q\| and arg Q, and the lattice edges they touch, where the region stays open |
| apart | the same verdict with (c″) in place of (c′), on the same plants. Their η is chosen for (c′), so this is context for (c″)'s region, not a scan of its window |
| judge | §15's, unchanged: (a) m_DA ≤ 5, (b) d_P ≤ 0.03, (c′) M_min = 23 and 0.1 ≤ χ₂₂ / χ₂₂(real) ≤ 10 in zk/chord, (c″) by `relocated` and `judge_reloc`, evaluated only if control's R5 passes |
| control | §15's control stage and its mutations are rerun first (`pade_second_zero.py control`, `--mutate=zero`, `bzero`, `judge`; the selftest and `--mutate=gn`; `far` and `far --mutate=farend`). J+ and J− must hold and each mutation must fire |
| R6 | the pilot evaluates 12 of §15's plants through this path at ω∞: seg(+1, +1), seg(0, 0) and seg(−1, −1), chord2 and arc, α = 0 and β − 1, η = 10⁻¹, φ = 90°. Against `I703-mac/grid.jsonl`: m_DA, M_min and the judge's (a), (b), (c′) equal, d_P and χ₂₂ / χ₂₂(real) within 10⁻¹² relative, and (c″)'s ratio within 10⁻⁹ where both have it |
| R7 | the selftest: the second set's exact moments against `mpmath.quad` for the four new shapes, α = 0 and β − 1, at a lattice point and a diagonal point, k = 0, 7, 15, 22, 31, within 10⁻⁴⁰ relative; the lattice curves with L = 0.3 equal `pade_second_set.second_curve`'s bit for bit for #667's nine seg; the diagonal points 0.25 from their centre to 10⁻⁵⁰; and the η rule on planted g = 7.79, 0.49 and 10⁸ gives a window with η g in [0.1, 10], the cap and the floor |
| R8 | the premise of the η rule: every plant at ω∞ has \|χ₂₂ / χ₂₂(real) / (η g) − 1\| ≤ 10⁻², and every plant inside a window passes (c′) at ω∞. The pilot checks it on Q = P0 + κ⋆ + 0.25 (1 + i), (chord2, 0.3, 4), α = 0, φ = 0°, and the ring on all its plants |
| J (pilot) | through this path: J+, the real series passes (a), (b) and (c′) at every node; J−, the η = 0 chord2 and arc plants at ω∞ fail the judge, with M_min = 6 in their own κ⋆ basis |
| gate | the pilot runs only if control passes, and the ring only if the pilot passes |
| mutations | `--selftest --mutate=secmom` (α + 10⁻¹⁰ in the exact moments) must fail R7's moments, `--mutate=len` (L × (1 + 10⁻⁶)) its curves, and `--mutate=window` (g × 100 in the η rule) its η rule. `pilot --mutate=len` must fail R6 and `pilot --mutate=window` must fail R8. Each exits 1 |
| C1 | #672's amended C1 on every plant scan. A failure is listed, and the ring exits 1 |
| context | per plant, `evaluate`'s record with the other 15 scans' χ₂₂ and M_min, and the relocation; per position, \|Q\|, arg Q, g and the windows; the verdict per group; (b) and d_P. Reported, not judged |

Seen before the freeze, and disclosed.

- A timing check evaluated one of §15's grid plants (chord2, seg(+1, +1), α = 0, η = 5×10⁻², φ = 90°) piece by piece,
  without printing any statistic: DA2 takes 0.6 s, the Padé poles 0.4 s, a projection 0.01 s, a relocation 2 s.
- The η rule rests on §15's published grid, where g is constant to three digits per curve and α. For example g = 7.79
  at seg(+1, +1) with α = 0, 0.49 at seg(0, 0) and 0.0096 at seg(−1, −1), so seg(0, 0) reaches (c′) only at η ≥ 0.2.
- #703's recommended task asked for (a) + (c″) and neighbours 0.25 away at the same modulus. #718 asks for (a) + (c′)
  and neighbours 0.25 away in every direction, which is the rule here. (c″)'s verdict is reported apart.

### 16.3 Results: the controls

All runs used one process under `nice -n 10` on the Mac, from 20:19 UTC on 2026-11-13, with `pade_second_ring.py` at
a2a6deb6 and `pade_second_zero.py` unchanged. The records are in the raw-data repository's `I718-mac/` (controls,
selftests and pilot at a03acdd8).

| check | result | verdict |
|---|---|---|
| §15's control: R1, R2, R3z, R4z, R5, J+ and J− | all pass; the gate and (c″) are on | OK |
| §15's selftest, and `--mutate=gn` | exit 0; the mutation is off by 3.6×10⁻³, exit 1 | OK, fires |
| `control --mutate=zero`, `bzero`, `judge` | R4z and J− fail; R3z and J− fail; J+ fails; each exits 1 | all fire |
| `far`, and `far --mutate=farend` | K1z(a), K1z(b) and C1 pass; K1z(a) fails at every node | OK, fires |
| R7, the ring's selftest | moments within 2.5×10⁻⁵⁵; the L = 0.3 curves bit for bit; diagonal points to 1.9×10⁻⁶²; the η rule gives the window, the cap and the floor | OK |
| R7's mutations `secmom`, `len`, `window` | each fails its part, exit 1 | all fire |
| R6, 12 of §15's plants through the ring's path | m_DA, M_min, (a), (b) and (c′) equal; d_P and χ₂₂ / χ₂₂(real) within 2.2×10⁻¹⁶ | OK |
| R8 in the pilot, (+1, +1), (chord2, 0.3, 4), α = 0 | ratio / (η g) − 1 = 2.3×10⁻⁷ to 2.6×10⁻⁶; all three plants in the window pass (c′) | OK |
| J+ through the ring's path | the real series passes (a), (b) and (c′) at every node (m_DA 2, 1, 1) | OK |
| J− through the ring's path | the η = 0 chord2 and arc plants: m_DA 11 and 10, d_P 0.219 and 0.225, M_min 6 in their own κ⋆ basis; both fail | OK |
| `pilot --mutate=len`, `--mutate=window` | R6 fails; R8 fails; each exits 1 | both fire |
| R8 in the ring, all 5392 plants at ω∞ | largest \|ratio / (η g) − 1\| = 5.3×10⁻⁵; no plant inside a window fails (c′) | OK |
| C1 on every plant scan of the ring | no failure | OK |

### 16.4 Results: the ring

`pade_second_ring.py ring`, 20:37–22:40 UTC, and after the session stopped, resumed from its records 22:44–02:57 UTC
(the 17 positions done were replayed from the stored records, with the same verdicts). It made 5967 plant records,
5392 at ω∞, 303 at 0.99 and 272 at 1.01. The records are `I718-mac/ring.jsonl`, the verdict `ring.json`, and the
maps of the report stage (written after the freeze, judging nothing) `report.log`, at raw-data 88feab35.

**No position is located, with (c′) or with (c″), so the region is not bounded by the frozen rule.** 34 of the 42
lattice positions pass (a) and (c′) at all three nodes. 16 of them lie on the lattice's edge: a = −1 at b = +2 to +4,
the whole row b = +4, the whole column a = +4, and b = −2 at a = +2 to +4. No passing position has four failing
lattice neighbours, so there was no candidate, and stage 2 ran no diagonal point.

P*n* passes (a) and (c′) at all three nodes for *n* of the six shapes, – fails for all; |Q| at ω∞ in brackets.

| b \ a | −1 | 0 | +1 | +2 | +3 | +4 |
|---|---|---|---|---|---|---|
| +4 | P5 (2.86) | P6 (3.02) | P6 (3.19) | P6 (3.37) | P6 (3.57) | P6 (3.76) |
| +3 | P3 (2.67) | P6 (2.84) | P6 (3.02) | P6 (3.21) | P6 (3.41) | P6 (3.62) |
| +2 | P2 (2.48) | P6 (2.67) | P6 (2.86) | P6 (3.07) | P6 (3.28) | P6 (3.49) |
| +1 | – (2.32) | P6 (2.51) | P6 (2.72) | P6 (2.93) | P6 (3.15) | P6 (3.37) |
| 0 | – (2.17) | – (2.37) | P6 (2.59) | P6 (2.81) | P6 (3.04) | P6 (3.27) |
| −1 | – (2.03) | – (2.25) | P6 (2.48) | P5 (2.71) | P5 (2.95) | P5 (3.18) |
| −2 | – (1.92) | – (2.16) | – (2.39) | P5 (2.63) | P6 (2.87) | P5 (3.12) |

Every position at |Q| ≥ 2.48 passes, and every one at |Q| ≤ 2.39 fails. The passing ones span arg Q = 14–52°, the
whole lattice. With (c″) in place of (c′), 37 positions pass, the same map plus (0, 0), (0, −1) and (0, −2), and none
is located either.

**The inner edge.** At the five positions (−1, −2) to (−1, +1) and (0, −1), every (c′) window is capped, since g ≤ 0.5
for every shape and α, so the real misfit needs η > 0.2. At (0, 0) and (0, −2), 2 and 1 of the 10 windows are open,
and the plants that pass there at ω∞ fail (c′) at 0.99, with χ₂₂ / χ₂₂(real) = 0.07–0.08 (at (0, −2) they fail (a)
there too). At (+1, −2) every window is open, and each of its 8 plants that pass at ω∞ fails (a) at 0.99 or 1.01,
with m_DA = 6. At η = 0.15–0.2 a set holds 13–28% of σ₂₂.

**Outward, strength trades against position.** g grows outward, at (0.3, 4) and α = 0 from 0.49 at P0 + κ⋆ to 656 at
(+4, +4), so the (c′) window moves to weaker sets as the set moves out. The plants passing at all three nodes hold
0.5–20% of σ₂₂ at |Q| = 2.4–2.75, 0.11–14% at 2.75–3.1, and 0.034–9.7% at 3.1–3.8. On the windowed plants at ω∞, (a)
holds for 61%, 68%, 66% and 79% in the bands χ₂₂ / χ₂₂(real) = 0.1–0.3, 0.3–1, 1–3 and 3–10, so (a) does not depend
on the misfit. Within the window, (c′) fixes only η g(Q).

**Shapes.** Per group, the positions passing (c′): chord2 with (0.15, 4) and (0.3, 6) at 34, (0.3, 4) at 33, (0.6, 4)
and (0.3, 2) at 32, and the arc main density at 26. Besides the eight failing positions, the arc fails at (+2, −1),
(+3, −1), (+4, −1), (+2, −2) and (+4, −2), and at (−1, +2) to (−1, +4).

| criterion | at ω∞, of 5392 |
|---|---|
| (a) | 3477 |
| (b) | 0 (smallest d_P 0.139) |
| (c′) | 5064 |
| (a) + (c′) | 3401 |
| (a) + (c″) | 3433 |

The node rule runs other nodes only until one plant per position and group passes, so the 197 plants that pass (a) and
(c′) at all three nodes are a lower count. They have m_DA = 1–5, d_P = 0.232–0.270 and χ₂₂ / χ₂₂(real) = 0.10–5.8
over the three nodes, with η = 3.3×10⁻⁴ to 0.175.

### 16.5 What this means

- **The two features do not locate the set.** A weak segment ending anywhere in the lattice's outer part, at
  |t| = 2.48–3.76 and arg t = 14–52°, gives both the real DA2 scatter and the real twin misfit at 22 terms, at all three
  nodes, for every segment length and near-end exponent tried. Its strength sets the misfit, and the strength of the
  passing plants falls about 500 times over the lattice (η = 0.175 to 3.3×10⁻⁴). So §15's 35 plants, 0.25 past
  P0 + κ⋆, are one corner of a region open outward, not a place the data pins down.
- **The inner edge is mostly where the weak-set cap binds.** Nearer than |t| ≈ 2.4, a set would need η > 0.2, more
  than 13–28% of σ₂₂, to reach the real misfit, which the frozen rule excludes. At three of the eight failing
  positions, (0, 0), (0, −2) and (+1, −2), the plants passing at ω∞ fail at one other node, by m_DA = 6 against ≤ 5 or
  by χ₂₂ / χ₂₂(real) = 0.07–0.08 against ≥ 0.1.
- **What could still locate it.** The far Padé poles (b), which no plant has (d_P ≥ 0.139), and the misfit's profile
  over M, which the records keep but nothing here judges. The outer edge, if there is one, lies past |t| = 3.76.
- **Error bars.** Each factor is a ratio of two least-squares misfits in the same basis, with the real series'
  measured errors as the unit. The ranges are spreads over plants and nodes, not error bars.
- **Status.** Numerical evidence on plants. The verdict is the frozen one.

### 16.6 Proposed text for proof/D_entire.md

In 7.4, at the end of the bullet "With the zero in place, a set near P0 + κ⋆ gives two of the three features (#703)":

```diff
   5×10⁵ times less than the real series. With the zero held, the ratio-law far end lowers the real misfit 1.7 times,
-  not 2.3–2.7 (notes/PADE_FAR_END.md §15).
+  not 2.3–2.7 (notes/PADE_FAR_END.md §15). These two features do not locate the set (#718). On a lattice of 42 end
+  points, |t| = 1.9–3.8, with segment lengths 0.15–0.6 and near-end exponents 2–6, every end point at |t| ≥ 2.48
+  gives both at all three nodes, with a strength that falls about 500 times outward, and the passing region reaches
+  the lattice's outer edges. The end points nearer than |t| ≈ 2.4 fail because they would need more than 13–28% of
+  σ₂₂ (notes/PADE_FAR_END.md §16).
```

## 17. The misfit's profile over M on #718's ring records (#746)

#718's judge reads the twin misfit at 22 terms only, and found that every end point at |t| ≥ 2.48 passes (a) and (c′).
Its records also keep χ at 20 and 21 terms, with the zero held at ZLOC and with the plant's own zero located. Here
those three χ, the profile over M, are judged against the real series', on the records, with no new plant. The question
is whether the profile narrows #718's passing region, or pins the set to a place.

### 17.1 Method

`solver/inner_amp/misfit_profile_746.py`, beside #718's script, reading `I718-mac/ring.jsonl` (raw-data 88feab35 or
later), `control.json` and `ring.json`. It imports none of the plants' machinery, so it shares only the records with
#718.

- **The profile.** χ_M in zk/chord (the κ⋆ chord basis with the zero at ZLOC), M = 20, 21, 22, in error units. Held:
  `twin["kstar/chord"]["chi"]`. Relocated: `reloc["chi"]`, the plant's own zero located as in §15.1, which exists for a
  plant that passes (a) and was not excluded by l2₂₀(ZLOC) < 0.1 χ₂₂(real). The real series' χ_M(real) at each node is
  `control.json`'s `real_twin`, at ZLOC, the zero that was located for it (§14), so its held and relocated profiles
  are one profile.
- **The ratio.** ρ_M = χ_M / χ_M(real) at the same node, in the same basis.
- **The plants, positions, groups and node rule** are #718's (§16.1), read from the records. A plant's status at a node
  is the judge's (a) and (c′) or (c″) as stored, and is recomputed from the stored χ₂₂ and M_min as a check.
- **What the records can decide.** #718's node rule ran a plant at 0.99 and 1.01 only until one plant per position and
  group passed there. A plant that passes at ω∞ with no record at another node has an unknown status, and a plant with
  a failing record at any node fails. A position's status is the best of its groups' and a group's the best of its
  plants', in the order pass, unknown, fail.

### 17.2 Frozen criteria

Written here, and committed, before any plant's χ at 20 or 21 terms was read.

| check | criterion |
|---|---|
| (d′) | held profile: 1/5 ≤ ρ_M ≤ 5 for M = 20, 21 and 22, with (c′)'s M_min = 23 |
| (d″) | relocated profile: the same, with `reloc["chi"]` and `reloc["M_min"]` |
| plant, P′ | (a), (c′) and (d′) at ω/ω∞ = 0.99, 1.00 and 1.01. A plant failing (a) or (c′) at ω∞ is not a candidate |
| plant, P″ (apart) | (a), (c″) and (d″) at the three nodes. A plant not relocated fails (d″), as it fails (c″) |
| location rule | #718's (§16.2), on P′ and apart on P″ |
| candidate | a position that passes, with its four lattice neighbours inside the lattice and failing for every group. Its four diagonal points have no records, so a candidate is not located, and its stage 2 is a recommended task |
| narrows | a position that #718 passes (34 with (c′), 37 with (c″)) fails P′, or P″. Positions with an unknown status are counted apart, and bracket the passing set |
| reported | per position and group, its status under P′ and P″, with the passing positions' \|Q\|, arg Q and the lattice edges they touch |
| R-a | with (d) off, the script reproduces #718: `ring.json`'s verdict for every position and group (pass, hit plant, candidate count `n_wf1`) and the lists passing, edge, candidates and located for (c′) and (c″); §16.4's counts at ω∞ (3477, 5064, 3401 and 3433 for (a), (c′), (a) + (c′), (a) + (c″)); no unknown group or position; no duplicate (id, wf) |
| R-b | stored (a), (c′), (c″) agree with their recomputation from the stored χ₂₂, M_min and the real χ₂₂ |
| J+ | the real series' profile against itself passes (d′) and (d″) at every node, with ρ_M = 1 to 10⁻⁹ and, at ω∞, χ_M(real) of §15.5 (4745, 4359, 402, to its digits) |
| edge | planted ρ_M at F(1 ∓ 10⁻⁹), (1/F)(1 ± 10⁻⁹) and at 10 and 1/10, for each M alone, each side: inside passes, outside fails |
| mutations | `--mutate=scale_chi` (χ₂₁ of every plant and of J+ × 10; `scale_chi:20` and `scale_chi:22` for the other M): J+ and the edge check fail. `--mutate=drop_node` (every record at 1.01 dropped): R-a fails. Each exits 1 |
| exit | 1 when R-a, R-b, J+ or the edge check fails, and for a mutation that does not make its check fail. The verdict itself is not a failure |

F = 5 is about twice the real series' own spread of χ₂₂ over its far-end chord bases at ZLOC (191–427, §15.3), and it
lies below 10, so that a tenfold error at one M fires. It is fixed here and not scanned.

Each variant answers the question for itself. At 20 and 21 terms the real zero was located on l2 at 20 terms (§14), so
a held plant carries an offset the real series does not (§13.5), and the relocated variant is the like-for-like one.
A narrowing that the held variant shows alone is reported as that offset.

Seen before the freeze, and disclosed.

- §15.5's published profile ranges at ω∞: the real series at ZLOC has χ = 4745, 4359 and 402 at 20, 21 and 22 terms;
  of its 48 plants that pass (a) and (c′) the held ρ are 3.5–21, 0.25–1.65 and 0.11–0.78, and the relocated ρ are
  0.23–1.32, 0.23–1.30 and 0.28–1.67. F = 5 was set knowing these, so at the §15 corner the relocated variant is
  expected to pass and the held one to fail at 20 terms. The test is the other 38 positions and the other shapes.
- The records' key names, and for the first plant record its non-χ fields (position, η, share of σ₂₂). No χ at 20 or 21
  terms of any plant, and none of the real series at 0.99 or 1.01, was read. The key names of `control.json` and
  `ring.json` were read, not their values.
- **An amendment to R-a**, made after the controls first ran and before any verdict. R-a said "no unknown status", and
  the first run failed it with 6251 unknown plants. With the profile off a plant after a group's hit was never run at
  the other nodes, so plant-level unknowns are expected, and R-a is read at the level of groups and positions, as the
  sentence about the statuses above puts it. Every other R-a comparison, the counts and R-b had passed. The gate had
  stopped the run, so no plant's profile was printed.

Context, reported and not judged: per position, over the plants that pass (a) and (c′) at ω∞, the range of ρ₂₀, ρ₂₁
and ρ₂₂ and of the shape ratios χ₂₀/χ₂₂ and χ₂₁/χ₂₂ against the real series' (held and relocated); and whether the
shape ratios move with η at a fixed position and with |Q|, which is what a third feature at fixed χ₂₂ would need.

### 17.3 Results: the controls

All runs used one process under `nice -n 10` on the rpi5 (1.1 s and 34 MB each), 2026-11-17 from 22:20 UTC, with
`misfit_profile_746.py` at f464eed4. The records are in the raw-data repository's `I746-rpi5/` (7239150e), over
`I718-mac/` at 9d4b8d1d.

| check | result | verdict |
|---|---|---|
| records | 5967 plant records, 303, 5392 and 272 at 0.99, 1.00 and 1.01, no duplicate; 42 positions, 252 position-groups | OK |
| counts at ω∞ | (a) 3477, (c′) 5064, (a) + (c′) 3401, (a) + (c″) 3433, as §16.4 | OK |
| R-b | stored (a), (c′), (c″) and ratios recomputed from the stored χ₂₂, M_min and the real χ₂₂: 0 of 5967 differ | OK |
| R-a | with (d) off: `ring.json`'s pass, hit plant and `n_wf1` for every position, group and criterion, and its four lists, reproduced; no unknown group or position | OK |
| J+ | ρ_M = 1 at every node, held and relocated; χ(real, ω∞) = 4744.8, 4359.1, 401.8 | OK |
| edge | planted ρ at F(1 ∓ 10⁻⁹), (1/F)(1 ± 10⁻⁹), 10, 1/10, 1 for each M | OK |
| `--mutate=scale_chi`, `:20`, `:22` | J+ and the edge check fail; exit 1 | all fire |
| `--mutate=drop_node` | R-a fails; exit 1 | fires |

R-a is the independent check of the location rule: it shares only the records with #718's code. R-a's wording was
amended once, before any verdict (§17.2).

### 17.4 Results: the profile

`misfit_profile_746.py`, `profile.log` and `profile.json` in the raw folder, whose README holds the maps and the
tables.

| | #718 passes | pass | unknown | fail | at \|t\| ≥ 2.48: fail, unknown | candidates |
|---|---|---|---|---|---|---|
| P′, held | 34 | 0 | 22 | 12 | 12, 22 | none |
| P″, relocated | 37 | 24 | 12 | 1 | 0, 11 | none |

- **Held.** P′ fails 12 end points at |t| = 2.48–2.86. At each, no plant passes (a), (c′) and (d′) at ω∞, from 6 to
  121 plants, so each failure is exact. The 22 unknown, at |t| ≥ 2.86, each have plants that pass at ω∞ and no record at
  another node, so P′ leaves 0 to 22 of #718's 34.
- **Relocated.** P″ fails one end point, (0, −1) at |t| = 2.25, where #718's (c″) passed 2 of 6 shapes. At |t| ≥ 2.48
  no end point fails, 11 are unknown, and the passing ones still reach the lattice edge at 11 positions.
- **No candidate** in either variant, so nothing is located and no stage 2 follows.

The shape of the profile, as the plant's χ₂₀/χ₂₂ and χ₂₁/χ₂₂ in units of the real series' (11.8 and 10.8 at ω∞), over
the plants that pass (a) and (c′), or (c″), at ω∞. Context, not judged.

| \|t\| band | held χ₂₀/χ₂₂ | held χ₂₁/χ₂₂ | relocated χ₂₀/χ₂₂ | relocated χ₂₁/χ₂₂ |
|---|---|---|---|---|
| 1.9–2.4 | 32–46 | 2.3–2.8 | 0.80–0.91 | 0.79–0.87 |
| 2.4–2.8 | 24–39 | 2.0–2.6 | 0.75–0.87 | 0.75–0.88 |
| 2.8–3.2 | 16–27 | 1.6–2.1 | 0.67–0.81 | 0.67–0.80 |
| 3.2–3.8 | 12.5–19.5 | 1.4–1.8 | 0.67–0.76 | 0.67–0.74 |

- Held, the shape is a function of position: over η at a fixed position, shape, α and phase it agrees to 3.5×10⁻¹⁴ in
  log₁₀, and it falls with |t| (Spearman −0.96 over 3401 plants). It stays 12.5–46 times the real series' at every
  position.
- Relocated, it is 0.67–0.91 times the real series' at every plant, a spread of 1.4 that is smaller than the real
  series' own χ₂₂ spread over its far-end bases (2.1, §15.3).

Post-freeze, labeled so. The held unknowns pass at ω∞ by 0.007–0.032 decades, against a drift of ρ_M between nodes of
0.12 decades (median over 575 plants run at both, largest 0.21). The relocated unknowns pass by 0.18–0.63 decades,
against a drift of 0.095 (largest 0.13). That is a heuristic on the plants that were run at several nodes, not a
verdict. Deciding the 12 relocated unknowns takes at most 4475 plant-node runs.

### 17.5 What this means

- **The profile does not locate the set.** Neither variant leaves a position with four failing lattice neighbours,
  and the relocated passing region still reaches the lattice's outer edges.
- **It narrows the region only through the zero's offset, and by one inner point.** Held, it removes the 12 end points
  at |t| = 2.48–2.86, but the held χ₂₀ is large for every plant because the zero is held while the real one was located
  on l2 at 20 terms (§14), and each of those 12 passes or is unknown relocated. Relocated, it removes one end point
  at |t| = 2.25 and none at |t| ≥ 2.48, with 11 of the 12 unknown at |t| ≥ 2.48 and their margins above the drift.
  So #718's statement that every end point at |t| ≥ 2.48 passes stands, as far as the records decide it.
- **There is a profile feature, and it is the wrong one to use.** Held, χ₂₀/χ₂₂ is a function of |t| alone and spans
  a factor 3.7 over the lattice, always 12.5 times or more the real one. Relocated, it is the real one's within a factor
  1.5 at every end point, inside the real series' own basis spread, so it cannot tell one place from another.
- **What could still locate it.** The far Padé poles (#747), which no plant has, and the outer edge past |t| = 3.76
  (#748). Neither is in the records.
- **Error bars.** Every factor is a ratio of two least-squares misfits in the same basis, with the real series'
  measured errors as the unit. The ranges are spreads over plants and nodes, not error bars. The margins and drifts are
  distances in decades, not uncertainties.
- **Status.** Numerical evidence on plants. The verdict is the frozen one, with the unknown statuses counted apart.

### 17.6 Proposed text for proof/D_entire.md

In 7.4, at the end of the bullet "With the zero in place, a set near P0 + κ⋆ gives two of the three features (#703)":

```diff
   σ₂₂ (notes/PADE_FAR_END.md §16).
+  Neither does the misfit's profile over 20–22 terms (#746). With each plant's zero located as the real one was, the
+  plants' χ₂₀/χ₂₂ and χ₂₁/χ₂₂ are 0.67–0.91 times the real series' at every end point, so a factor-5 window on the
+  three χ removes one end point, at |t| = 2.25, and none at |t| ≥ 2.48 (11 of them are undecided on the records).
+  With the zero held the profile depends on |t|, but is 12.5–46 times the real one's everywhere
+  (notes/PADE_FAR_END.md §17).
```

## 18. The far Padé poles alone: a scan of second sets for (b) (#747)

#703 and #718 judged (a), (b) and (c′) together, and no plant of either had the far Padé poles within 0.136. (b) was
never the target of a scan, and the (c′) window kept every strength at or below η = 0.2. Here (b) is scanned alone, over
end points and cut directions wider than #718's, with strengths that (c′) would have excluded, before any joint judge.

### 18.1 Method

`solver/inner_amp/pade_far_poles.py`, on #718's code (`pade_second_ring`, `pade_second_zero`, `pade_second_set`, called
unchanged).

- **Plants.** #718's (§16.1): `ZMain` at ZLOC, `second_part`, `make_plant`, the main density refitted to the real σ₀–σ₁₂
  minus the second set's part. The second set is the density s⁴ (1 − s)^α on the segment from A = Q − L e^{iθ} to Q,
  with Q = P0 + κ⋆ + o at each node, o the offset. Radial means θ = arg Q at the node, which is #718's segment
  (`ring_curve`). Horizontal means θ = 0, so the cut runs left from Q, the way #541's three poles line up (1.355 +
  1.051i, 1.407 + 1.061i, 1.457 + 1.069i at ω∞, collinear within 0.01). Its strength is the share η e^{iφ} of σ₂₂(real),
  as in §15.
- **The judge.** `pade_record`'s d_P: the largest over k = 8, 9, 10 of the distance from #541's pole REF541[ω][k] to the
  nearest pole of the [k/k] approximant of a_j = j! σ_j, j ≤ 2k, at 120 digits. (b) passes at a node if d_P ≤ 0.03
  (#667's). The scan computes the poles only (`mp.pade` and `mp.polyroots` of the denominator, as `pade_geometry.pade`
  does), which is about 0.38 s a plant against 0.67 s, and R1 checks it bit for bit against `pade_record`.
- **Admissible.** A plant is admissible if its main fit reproduces σ₀–σ₁₂ within 1e-2 (`fit_resid`, at M = 6, or 8
  when 6 gives more). Past 1e-2 the plant is not a member of #667's family, and does not count.
- **A plant passes** if it is admissible and has d_P ≤ 0.03 at ω/ω∞ = 0.99, 1.00 and 1.01 with the same η, φ, shape and
  offset. A lattice position passes if a plant there does.
- **The measured cost** of one plant on the rpi5 is 0.4 s with the poles-only path and 36 MB, so the grid below, the
  refinement and the controls come to about 4 h, inside the 6 h one process may take here beside the other jobs.

### 18.2 Frozen criteria

Written here, and committed, before any plant was judged. The script's `FROZEN` repeats them.

| check | criterion |
|---|---|
| stage A, at ω∞ | Q = P0 + κ⋆ + 0.25 (a + ib), a, b = −3, …, 4 (64 positions, with #718's 42, a ≥ −1 and b ≥ −2, inside). Groups (kind, L, direction): (chord2, 0.3, radial), (arc, 0.3, radial), (chord2, 0.3, horizontal), (chord2, 0.6, horizontal); near-end exponent 4. α = 0 or β − 1. η = 10^(−6 + j/2), j = 0, …, 14 (1e-6 to 10). φ = 0°, 90°, 180°, 270°. That makes 30720 plants, in the order a, b, group, α, η, φ |
| stage A cap | stage A stops after 4 h of its own wall time, and the positions not reached are listed as left out |
| stage B | from the 8 best stage-A starts (admissible, smallest d_P at ω∞, one per (kind, a, b, group, α)), Nelder–Mead (`scipy.optimize.minimize`) on x = (log₁₀ η, φ°, Re o, Im o, L, θ°), kind, α and near-end exponent held, with the objective D₃ = the largest d_P over the three nodes, or 1 + the largest `fit_resid` if a node is inadmissible, or 10 if a Padé fails. The offset is held at every node as in stage A and θ is absolute (a radial start takes θ = arg Q at ω∞). Initial simplex x₀ + s_i e_i, s = (0.5, 45, 0.06, 0.06, 0.08, 20), the sign flipped at a bound. Bounds: log₁₀ η in [−6, 1], Re o and Im o in [−1, 1.25], L in [0.05, 1.2]. At most 200 evaluations, `xatol` 1e-3, `fatol` 1e-5 |
| stage C | every admissible stage-A plant with d_P ≤ 0.06 at ω∞ (the 300 smallest if more) runs at ω/ω∞ = 0.99 and 1.01 |
| passes | as in 18.1. Every plant with d_P ≤ 0.03 at a node is rechecked through `pade_record`, and a disagreement exits 1 |
| the answer | **yes**, a second set of this family gives (b), if any plant of stages A to C passes. **No**, if none does, which is then a statement about this family and its strengths only, with what the scan left out stated beside it |
| located | #718's rule on the 64 lattice positions, with a position's status pass or fail by its stage-A plants at ω∞ and stage C. A passing position whose four lattice neighbours exist and fail is a candidate. Its diagonal points are not run, so no position is located here and the stage 2 is a recommended task |
| closest | D₃ for every plant run at the three nodes, and the smallest d_P at ω∞ over every plant. Context, not judged: the smallest d_k per k over stage A, the map of the smallest d_P per position, and the shares of σ₁₂ and σ₂₂ of the closest plants |
| R1, selftest | the poles-only d_P equals `pade_record`'s bit for bit, and the nearest poles too, for 6 plants at ω∞ (chord2 and arc, η = 0, a radial and a horizontal second set). `--mutate=prec` (the poles-only path at 12 digits) must fail it |
| R2, selftest | the radial curves equal `ring_curve`'s bit for bit at the 64 positions and L = 0.3, 0.6. The horizontal curves have A = Q − L exactly. The second set's exact moments on a horizontal and a θ = 30° segment against `mpmath.quad` at k = 0, 7, 15, 22, 31 within 1e-40 relative. `--mutate=dir` (θ + 10⁻⁶ rad) must fail it |
| R3, selftest | the point masses' moments, mom_k = Σ_j w_j t_j^k / k!, against `mpmath` powers at 60 digits for k = 0, 7, 15, 22, 31, within 1e-50 relative. `--mutate=pole_w` (one weight × (1 + 10⁻⁶)) must fail it |
| R4, regression | 12 of #718's plants through this path, the first record at ω∞ of `I718-mac/ring.jsonl` for each of (chord2, arc) × L = 0.3 radial positions (+1, +1), (0, 0), (−1, −1) × α = 0, β − 1: d_P within 10⁻⁶ relative of the stored one (the Mac's `lstsq` and this machine's differ in the last digits). `control --mutate=len` (L × 1.01) must fail it |
| J+ | the real series' d_P ≤ 1e-9 at every node |
| J− | the η = 0 chord2 and arc plants at ω∞ have d_P > 0.03, and within 10⁻⁶ relative of #718's (`I718-mac/pilot.json`, 0.219 and 0.225) |
| P′, planted truth | the plant (chord2 main, radial segment, L = 0.3, near-end exponent 4, α = 0, a = b = 1, η = 1, φ = 90°), a lattice position with its four neighbours in the lattice, at \|Q\| = 2.7. At each node it is built twice, with independent noise at the real series' measured per-order errors (`pg.noisy`, relative complex Gaussian, `tc.err_model`, seeds 747100 + i for copy 1 and 747200 + i for copy 2, i the node's index). The reference pole of order k is copy 1's [k/k] pole nearest to Q, standing in for #541's. The scan's judge, with copy 2 and the same noise draw for every plant, must pass the plant (admissible, d_P ≤ 0.03 at the three nodes) and must fail each of its four lattice neighbours (a ± 1, b), (a, b ± 1) with the same shape, η and φ, where a plant fails if d_P > 0.03 at any node. If the plant fails, 0.03 is below the noise floor. If a neighbour passes, d_P cannot resolve the lattice. In either case the scan stops, and its "no" would mean nothing. Context, judging nothing: the same test at η = 1e-2, 1e-1 and 10, the plant without its second set, and how far copy 1's reference poles lie from #541's |
| the first planted truth, a finding | three equal point masses at REF541[ω][8], [9], [10], φ = 0, the share η_P = 10^(−3 + j/2) of σ₂₂, j = 0, …, 6, on the chord2 and the arc main. It was the first P, a gate, and fired (§18.3), so P′ replaced it. The run is kept as a finding with j up to 9, and it checks nothing |
| `--mutate=shift_poles` | the reference poles moved by +0.05, in J+ (#541's) and in P′ (copy 1's): J+ and P′'s plant must fail. The run exits 1 |
| `--mutate=tol`, `--mutate=noise` | P′'s tolerance 3.0, so its neighbours pass: P′ must fail. Copy 2's noise × 10¹⁰: P′'s plant must fail. Each exits 1 |
| `control --mutate=len` | L × 1.01 in R4's plants: R4 must fail. Exits 1 |
| gate | stage A runs only if the selftest, J+, J−, P′ and R4 pass. A stage runs on the records of the one before |
| exits | 0 all pass. 1 a control failed, or a mutation fired as it must. 2 a mutation did not fire. 3 stopped on swap. A verdict is not a failure |

P′ shows what the scan can resolve. The scan compares a plant's Padé poles with the real series' Padé poles, so its
planted truth is a plant's Padé poles, and not singularities placed at the real poles' places.

Seen before the freeze, and disclosed.

- #703's and #718's published d_P: the smallest is 0.136 over #703's 94 plants at three nodes, 0.139 at ω∞ over #718's
  5392 plants, 0.232–0.270 for the 197 that pass (a) and (c′) at all three nodes, and 0.219 and 0.225 for the η = 0
  plants (§15.5, §16.3, §16.4). No d_P of `I718-mac/ring.jsonl` was read before the freeze, and R4 reads 12 of them as a
  regression.
- #541's reference poles REF541, printed from `pade_twin_end` for the choice of the horizontal direction.
- A timing check of one plant (chord2, radial position (+1, +1), L = 0.3, α = 0, η = 1e-2 and 1e-1, φ = 0), once with
  `pade_record` and once through `mp.pade` and `mp.polyroots` piece by piece, printed times and memory, no d_P. It gave
  0.67 s and 0.38 s a plant, and 36 MB.
- The grid's directions and lengths were chosen from the reference poles' geometry and the measured cost, not from any
  d_P of a plant.
- **An amendment to R1**, made after the selftest first ran and before any plant was judged. `--mutate=prec` first ran
  the poles-only path at 30 digits, and the same doubles came out, so it did not fire. It runs at 12 digits now, which
  gives a difference of 3.2×10⁻² and fires. The selftest prints no d_P, only the difference between the two paths.

- **An amendment to the planted truth and to the grid**, made after the controls first ran and before any scan plant was
  judged. The first P (three point masses at #541's places) fired: its smallest d_P is 0.109 (§18.3). The coordinator
  replaced it by P′ above, which is a gate, and P stays as a finding. The strengths were extended from η = 1 to η = 10
  (the grid from 26624 to 30720 plants, and the refinement's bound from 0 to 1 in log₁₀ η), because tuned point masses
  that reach d_P = 0.031 hold 66% of σ₂₂ at order 22 and 6% at order 12. The first run's files are kept apart as
  `control_first_run_P_fired.*`. P′'s plant and strength are named here before P′ ran, and no neighbour's d_P was seen.

What the budget left out, so that "no" is read as a statement about this family only: second sets other than one
segment with near-end exponent 4 (no arcs, no two segments, no steps, no point masses outside P); lengths other than 0.3
and 0.6 and directions other than radial and horizontal on the grid (stage B moves them, from 8 starts); the arc main
density in the radial group only; strengths above η = 1; the zero factor, held at ZLOC as in §15–§17; the Padé poles of
k = 8, 9, 10 only, from σ₀–σ₂₀; and (a) and (c′), which are not judged here. A joint judge of whatever passes is a
recommended task.

### 18.3 Results: the controls and the first planted truth

`pade_far_poles.py control`, 2026-11-18 00:19 UTC, one process under `nice -n 10` on the rpi5, script at 10b90d9b. The
selftest (R1–R3), J+, J− and R4 passed. The first P did not.

| check | result | verdict |
|---|---|---|
| selftest R1, R2, R3 | the poles-only path equals `pade_record` bit for bit; curves exact; moments 2.4×10⁻⁵⁶; point masses 8.7×10⁻³⁰ | OK |
| selftest mutations `prec` (12 digits), `dir`, `pole_w` | difference 3.2×10⁻², `A = Q − L` false, moments 3.3×10⁻⁷; each exits 1 | all fire |
| J+, the real series' d_P | 0 at every node | OK |
| J−, the η = 0 plants' d_P | 0.219236 and 0.225410, equal to #718's | OK |
| R4, 12 of #718's plants | d_P within 7×10⁻¹⁴ relative of the stored ones | OK |
| the first P, three equal point masses at #541's places | d_P 0.109–0.216 at every rung η_P = 1e-3 to 1, no rung ≤ 0.03 | **fired** |

The first P at ω∞, d_P by strength, chord2 and arc main:

| η_P | 1e-3 | 1e-2 | 1e-1 | 1 |
|---|---|---|---|---|
| chord2 | 0.197 | 0.148 | 0.150 | 0.127 |
| arc | 0.207 | 0.165 | 0.148 | 0.111 |

**The finding.** Beside the main chord's cut, [8/8] to [10/10] do not find three point poles at #541's places. Their
nearest poles lie 0.11–0.22 away, so a singularity at the place of a Padé pole does not give that pole. The cause is
resolution, not a fault in the code. Three pure point masses with no main are found exactly (d = 0), and one mass at
η_P = 1 is found by [8/8], [9/9] and [10/10] only to 0.055, 0.032 and 0.022. #541's far Padé poles need not mark
singularities at their own places, and the scan must compare Padé poles with Padé poles.

Diagnostics after it fired, not frozen (`diag/` in the raw folder): the three masses with complex weights solved by
Levenberg–Marquardt, over three nodes at η = 1, φ = 0, reach at best 0.031. Their weights are of opposite signs and
differ by a factor of 4, and they hold 66% of σ₂₂ at order 22 and 6% at order 12. Solved at ω∞ alone with η and φ free,
the solve stalls at 0.086, so even the exact structure passes (b) only with heavy tuning.

**P′ and the mutations** (`control`, script at 458ba32b, 2026-11-18 00:38–00:42 UTC; the files are `control.json` and
`control_mutate_*.json`).

| check | result | verdict |
|---|---|---|
| P′, the plant (chord2, a = b = 1, L = 0.3, α = log, η = 1, φ = 90°) | copy 2's d_P 1.0×10⁻², 2.8×10⁻³, 7.7×10⁻⁴ at ω/ω∞ = 0.99, 1.00, 1.01, admissible, with 71% of σ₂₂ | pass |
| P′, its four lattice neighbours | d_P 0.231–0.264 at every node | all fail, as they must |
| P′, the plant without its second set | d_P 1.15 at every node. Copy 1's reference poles lie 0.9–1.1 from #541's, since Q is at \|Q\| = 2.7 | context |
| `--mutate=shift_poles` | J+ gives 0.05 and P′'s plant fails; exit 1 | fires |
| `--mutate=tol` | the neighbours pass at 3.0, so P′ fails; exit 1 | fires |
| `--mutate=noise` | the plant fails at noise × 10¹⁰; exit 1 | fires |
| `--mutate=len` | R4 fails; exit 1 | fires |

P′'s context ladder, the same plant at other strengths, judged by the same rule. At η = 10⁻² the plant fails (d_P
0.083, 0.076, 0.074), at η = 10⁻¹ it fails (0.103, 0.040, 0.011), and at η = 10 it passes (6×10⁻⁴, 3×10⁻⁴, 5×10⁻⁵).
The neighbours fail at every rung. So the gate passes at η = 1 and 10, where the second set holds most of σ₂₂, and 0.03
is below the noise floor at η ≤ 0.1. P′ is a gate at η = 1 only, and §18.4 shows where that matters.

### 18.4 Results: the scan

`pade_far_poles.py scan`, 2026-11-18 00:42–04:32 UTC, one process under `nice -n 10`, script at 458ba32b, 35520 records
(`plants.jsonl`, `scan.json`, `scan.log` of `I747-rpi5/`). Its verdict is the frozen one: **yes**, a second set of this
family gives (b).

| criterion | result | verdict |
|---|---|---|
| stage A, 30720 plants at ω∞ | all 64 positions, 4 groups, 15 strengths, 4 phases, in 174 min, none left out; all 30720 admissible; smallest d_P 0.0701 (chord2, horizontal, L = 0.3, position (−2, −1), η = 10, φ = 180°) | none passes |
| stage B, 8 starts × 200 evaluations | D₃ from 0.083–0.112 to 0.0217, 0.0291, 0.0312, 0.0324, 0.0379, 0.0652, 0.0654, 0.0674 | 2 starts pass |
| stage C | no stage-A plant has d_P ≤ 0.06, so none runs | empty |
| passes | 202 plants, all from stages B4 (136, arc) and B7 (66, chord2), admissible, d_P ≤ 0.03 at all three nodes; recheck through `pade_record` agrees | **yes** |
| located | no lattice position passes, so no candidate; the stage 2 is a recommended task | none |
| closest | D₃ = 0.0217 (arc, o = −0.529 − 0.157i, L = 0.445, θ = 39.0°, η = 0.0438, φ = 149.1°); smallest d_P at ω∞ 0.0068 | context |

The 202 passing plants lie in one place. At ω∞ the best ends at Q = 1.499 + 1.079i, after 0.445 from A = 1.153 + 0.799i
at 39°, beside #541's k = 10 pole (1.457 + 1.069i). Over the 202, Re o is −0.538 to −0.513, Im o −0.177 to −0.132, L
0.40 to 0.47, θ 30° to 47°, η 0.011 to 0.054 and φ 121° to 178°. In lattice units the offset is (a, b) = (−2.1, −0.6),
between the positions (−2, −1) and (−2, 0), where stage A's smallest d_P are 0.070 and 0.111. The best plant's second
set holds 0.5% of σ₁₂ and 4.6% of σ₂₂, and its main fit reproduces σ₀–σ₁₂ within 6×10⁻⁵.

Stage A's smallest d_P by strength (admissible) runs from 0.167 at η = 10⁻⁶ to 0.094 at 10⁻² and 0.070–0.089 from
η = 0.1 to 10, 32 plants of 30720 below 0.1. Over the 1600 plants run at the three nodes, the smallest D₃ by strength is
0.026 for η < 0.03 (67 pass), 0.0217 for 0.03–0.1 (135 pass), 0.052 for 0.1–0.3, 0.0312 for 0.3–1 (at η = 0.96), 0.036
for 1–3 and 0.065 for 3–10 (none passes at η ≥ 0.1). Starts 0 and 1 stopped at the bound η = 10. These are post-freeze
tabulations.

### 18.5 After the freeze: the noise and the width of the pass

`pade_far_poles.py robust`, added after the scan at 0c861b7d, judges nothing (`robust.log`, `robust.json`). For the best
arc plant, the best chord2 plant and the passing plant of the largest η (0.054), at each node, 16 copies of the plant's
series with independent noise at the real series' measured per-order errors (the noise of P′, seeds 747300 + 1000 i +
100 j + n).

| plant | noiseless d_P at ω/ω∞ = 0.99, 1.00, 1.01 | with noise, median distance from the plant's own poles | draws within 0.03 of its own poles, all three nodes | draws within 0.03 of #541's, all three nodes |
|---|---|---|---|---|
| arc, η = 0.0438 | 0.022, 0.011, 0.022 | 0.060, 0.055, 0.042 | 0 of 16 | 0 of 16 |
| chord2, η = 0.0112 | 0.029, 0.018, 0.029 | 0.043, 0.039, 0.036 | 0 of 16 | 0 of 16 |
| arc, η = 0.0539 | 0.027, 0.011, 0.025 | 0.061, 0.056, 0.044 | 0 of 16 | 0 of 16 |

So noise at the real series' error level moves these plants' poles by 0.036–0.061 at the median, more than the
tolerance. A series that was one of these plants plus noise would miss the plant by more than 0.03 in every draw. The
plants meet 0.03 against #541's poles by fitting the one noise draw in the real series, with six parameters and 18
numbers. The same noise leaves a plant's d_P from #541's at 0.029–0.078 at the median, the lowest at ω/ω∞ = 1.01
(12 and 13 of 16 within 0.03 for the first two).

The width of the pass, for the best plant, noiseless, with the move made at all three nodes (D₃, from 0.0217):

| move | 0.025 | 0.05 | 0.10 |
|---|---|---|---|
| Re o (±) | 0.051, 0.057 | 0.087, 0.091 | 0.182, 0.151 |
| Im o (±) | 0.049, 0.040 | 0.086, 0.070 | 0.144, 0.135 |

Moves of the other parameters give D₃ = 0.043 (η × 0.5), 0.056 (η × 2), 0.045 (L × 0.8), 0.034 (L × 1.25), 0.027 and
0.033 (θ ∓ 10°) and 0.050 and 0.035 (φ ∓ 30°). So the pass is narrow in the end point, about 0.01–0.02 wide, and wider
in θ and φ. The end point's width is below the noise's effect on the poles (about 0.04–0.06, which the slope of the
table turns into 0.03–0.05 of offset).

### 18.6 What this means

- **(b) alone can be met by a second set of this family.** The set is a segment 0.40–0.47 long at 30°–47° ending near
  1.50 + 1.08i at ω∞, holding 0.5% of σ₁₂ and 1–5% of σ₂₂, at a place no lattice point of #718's reaches (the lattice
  position nearest it has d_P 0.070). So the absence of such a plant in #703 and #718 is a statement about their grids
  (a ≥ −1, b ≥ −2, L = 0.3, radial) and not about the family.
- **The pass is a fit to the noise, and does not locate the set.** The passes lie at η = 0.011–0.054. P′'s ladder shows
  the tolerance below the noise floor there (§18.3), and §18.5 measures it on the passing plants themselves, 0 of 16
  draws within 0.03 of their own poles. Where P′ passes, at η ≥ 1, no plant passes: the smallest D₃ over η ≥ 0.3 is
  0.0312, at η = 0.96, not within 0.03 after 200 evaluations. So the instrument is calibrated at the strengths where
  nothing passes and not at the strengths where something does.
- **It does not reproduce the real series.** (a) and (c′) are not judged here. The strengths (η ≤ 0.054) are inside
  #718's (c′) window, so a joint judge of the 202 passers is the next test, and a passer's d_P would then need a
  tolerance that includes the noise.
- **What was left out.** What §18.2 lists, and one more thing: the refinement ran from 8 starts of 200 evaluations, and
  the two starts that passed ended in one place. The other six ended at D₃ 0.031–0.067, so neither a second basin nor a
  pass at η ≥ 0.3 is excluded.
- **Error bars.** Every d_P is a distance between two sets of Padé poles of one fixed series, with no error bar. The
  16-draw medians and counts in §18.5 are a spread over noise draws at the measured errors, not a bound.
- **Status.** Numerical evidence on plants.

### 18.7 Proposed text for proof/D_entire.md

In 7.4, after the bullet on #746's profile:

```diff
+  A second set of the same family does give #541's far Padé poles at all three nodes (#747): a segment 0.40–0.47 long
+  at 30°–47° ending near 1.50 + 1.08i at ω∞, with 1–5% of σ₂₂, has d_P ≤ 0.03 (smallest D₃ 0.0217). The tolerance is
+  below the noise at that strength (the plant's own poles move by 0.04–0.06 under noise at the measured errors), so
+  the pass is a fit to the real series' noise draw, and (a) and (c′) are not judged
+  (notes/PADE_FAR_END.md §18).
```

## 19. An error-weighted far-end estimator, recalibrated on #547's plants (#668)

#547's DA2 fails C1–C3 (§4.1): 7 of 35 plants miss by more than 0.02, and the noise spread reaches 0.36. #747 showed that the
measured errors, not the method's structure, now set the limit (§18.5). Here the differential approximant is fitted by
least squares with each equation weighted by its measured error, and judged against #547's criteria, unchanged, on
#547's 35 plants. Status of everything here: numerical evidence.

### 19.1 Estimator

`solver/inner_amp/pade_farend_w.py`, on #547's plants (`FarPlant`, `PLANTS`, `PAIRS`) and #547's noise (`pg.noisy`,
`pg.noise_eps` in the measured mode), called unchanged.

**Equations.** In u = 1/t, f(u) = Σ a_k u^k with a_k = k! σ_k, k ≤ 22. A member is a second-order inhomogeneous
approximant of degrees (d₀, d₁, d₂) as in §2.1, with Q₂(0) = 1. Its equation at order n is

```
R_n(q) = Σ_j Σ_{i≤d_j} q_{j,i} c_j(n − i) = 0,   c_j(m) = (m+1)_j a_{m+j}  (0 for m < 0),   q_{2,0} = 1,
```

for n = lp + 1, …, 20, where (x)_j is the rising factorial. The orders n ≤ lp are the ones P absorbs, so these are
#547's conditions with P eliminated. A member has nq = Σ(d_j + 1) − 1 unknowns and 20 − lp equations, and is used only
if 20 − lp ≥ nq. With 20 − lp = nq the system is square and the solution is #547's exact one. The far end of a member is
its farthest zero t = 1/u of Q₂ in the window below, with Im t > 0.

**Weights.** The error of a_k is s_k = ε_k |a_k|, with ε_k the measured relative error of σ_k (`pg.noise_eps`:
0 at k = 0, 3.3×10⁻²⁶ at k = 1, 1.4×10⁻¹² at k = 22, for the node of the series). The error of equation n is

```
V_n(q) = Σ_j Σ_{i≤d_j} |q_{j,i}|² ((n − i + 1)_j s_{n−i+j})²,
```

and the fit minimizes Σ_n |R_n(q)|² / V_n. V depends on q, so the fit is solved three times. The first solve uses the
proxy V_n⁽⁰⁾ = ((n+1)₂ s_{n+2})², the error of the equation's highest coefficient a_{n+2}, which enters with q_{2,0} =
1. The second and third use V_n at the previous solution. The count is fixed at three, so that the estimator is a
deterministic function of (σ, ε). Each solve is a complex Householder QR (`mp.qr_solve`) at 100 digits.

**Window.** #547's window 1.2 < |t| < 3 is absolute, and #547's scale1.03 control failed because it pushed zeros through
the edge at 3. Here the window is (1.2, 3.0) ρ/ρ_ref, with ρ = (|a₁₂|/|a₆|)^(1/6) and ρ_ref = 1.2370. ρ is 1.23696 for
the real series at ω/ω∞ = 1.00 (J 1250), 1.23870 at 0.99 and 1.23517 at 1.01, and the plants, fitted to σ₀–σ₁₂, match it
to about 10⁻⁴. A scaling a_k → c^k a_k scales ρ by c, V_n by c^(2n+4) (a common factor of the Q₂(0) = 1 normalization
aside) and every zero by c, so the estimator is equivariant under it exactly, up to rounding.

**Estimate.** The componentwise median over the members that have an admissible zero, as in §2.1, with the median
absolute deviation of the members as `spread`. No admissible member gives no estimate, which fails C1.

**Ensembles.** The members differ from #547's in the degree of P, which is lowered so that the accurate low orders
constrain Q instead of being absorbed by P, and in the degrees, which may be lower.

| preset | (d₂, drop) | lp | equations | members |
|---|---|---|---|---|
| E0 | #547's `members(2)` | its own (top − 2, top) | square | 11, a regression only, not a candidate |
| E1 | d₂ = 4, 5, 6; drop 0, 1; degrees (d₂ − drop, d₂ − drop, d₂) | 0, 2 | n = lp + 1…20 | 11 |
| E2 | d₂ = 3, 4, 5; drop 0, 1 | 0, 2 | n = lp + 1…20 | 12 |

E1 keeps (6,6,6) at lp = 0 only, which is square, and (5,5,6) at lp = 0 and 2, since 20 − lp must be at least nq.

### 19.2 Protocol

1. **Development.** The five development plants of #547 (D1–D5, §2.2) choose the preset. For E1 and E2 the score is the
   largest over D1–D5 of max(error/0.02, noise/0.01), with the error and the noise as in 19.3 and the noise draws
   547000 + i. The lower score is chosen, E1 on a tie. Nothing else is tuned. If both presets score above 1, the
   protocol allows up to three amendment rounds, each adding presets that are written into this section, with the D1–D5
   scores that prompted it, before they run. No other plant is judged during development.
2. **Freeze.** The chosen preset, with the criteria below, is committed before the 30 validation plants are run. The
   judged run is all 35 plants with the frozen preset, the development plants included, as in #547.
3. **Controls**, then **the real series** (19.3).

### 19.3 Frozen criteria

C1–C3, B1 and the real range are #547's (§3), unchanged. Plants, pairs and noise are #547's: `PLANTS`, `PAIRS`, 10 draws
of relative complex Gaussian noise at the measured per-order errors of the plant's node, seeds 547000 + i. The weights
use the same ε_k and the |a_k| of the series being estimated, noisy or not.

| check | criterion |
|---|---|
| C1 recovery | every plant: \|estimate − P1\| ≤ 0.02 |
| C2 response | the 9 pairs of #547 (`PAIRS`): the estimates differ by more than 0.03 |
| C3 noise | every plant: the largest shift of the estimate over the 10 draws is ≤ 0.01 |
| C3′ fresh draws | the same on 10 other draws, seeds 668000 + i, ≤ 0.01 on every plant. It exists because the preset is chosen on the draws of C3 |
| B1 baseline | the ratio law over k = 12–21 misses every plant with P1 = κ⋆ by more than 0.05 |
| real range | the real estimate counts as calibrated only if its modulus lies in 1.62–1.90 |
| scale1.03 | `--mutate=scale1.03` on the real series at ω/ω∞ = 1.00, J 1250: σ_k × 1.03^k, with ε unchanged (relative). The estimate must equal 1.03 times the unmutated one within 10⁻⁶ and move by more than 0.03 |
| acceptance | the issue's: C1–C3 on all 35 plants and scale1.03 on the real series. C3′ is added to it. If C1–C3 hold and C3′ fails, both verdicts are reported, and the real number is quoted as not robust to fresh draws |
| quote | only if the acceptance holds. The real far end at ω/ω∞ = 1.00 (J 1250), with each error bar named: the calibration (the largest plant error, an empirical spread over the 35 plants, not a bound), the noise (the largest shift over the 10 draws), the member spread (the MAD) and J (J 1250 against J 1500). The other two nodes are listed apart. If the acceptance fails, the real run is reported as a diagnostic and no far end is quoted |
| B-regression | the ensemble E0 through this code gives the same zeros of Q₂ as `pade_farend.da_zeros` for each of its 11 members, on the plant D1 and on the real series at ω∞, within 10⁻³⁰ relative. `--mutate=e0_row` (one equation dropped from the E0 path) must fail it |

The selftest (`python3 pade_farend_w.py selftest`) checks, each with a mutation that must fire:

1. **S1 solver.** The weighted solution of three members of E1 against an independent solve of the normal equations by
   `mp.lu_solve` at 250 digits, with the same V_n: the coefficients q agree within 10⁻³⁰ relative.
   `--mutate=selftest_row` (one equation's weight × 1.01 in the normal-equations path) must fail it.
2. **S2 gauge.** The errors ε multiplied by 10³ in the weights change no zero of any member of E1 on D1 beyond 10⁻³⁰
   relative (a uniform error scale is not part of the weights). `--mutate=err_x1e3_tail` (× 10³ for k ≥ 12 only) must
   move the estimate by more than 10⁻⁹.
3. **S3 equivariance.** On D1's series and the real series at ω∞, with c = 1.03 and 1.9, the estimate of σ_k c^k equals
   c times the estimate within 10⁻²⁰. `--mutate=abs_window` (the window not scaled by ρ) must fail it at c = 1.9. The
   run of record used these c (`I668-rpi5/selftest.log`: PASS; `selftest_mutate_abs_window.log`: the mutation fires,
   deviation 2.5 on the real series at c = 1.9), and the script's defaults are the same, so
   `python3 pade_farend_w.py selftest` reproduces it.
4. **S4 planted exactness.** A density in #547's semi-classical class, whose function has an exact low-degree DA
   (selftest 1 of §3), through the E1 member (4,4,4) at lp = 0: the far end to 10⁻¹⁰. `--mutate=selftest_sigma18`
   (σ₁₈ × 1.01) must make it fail.

The mutations on the plants, each a run of all 35 plants, at the frozen preset:

| mutation | what it does | it must |
|---|---|---|
| `--mutate=unweighted` | V_n = 1 for every equation, one solve | fail C1, C2 or C3. This is the fall back to #547's failures |
| `--mutate=err_reversed` | the weights use ε_(23−k) for ε_k, k = 1…22. The noise is not changed | fail C1, C2 or C3 |
| `--mutate=noise1000` | the noise draws at 1000 times the measured ε. The weights keep ε | fail C3 |

A mutation that does not fail what it must is a finding, not a pass (exit 2), and its meaning is written here. On the
real series, `--mutate=sigma7` (σ₇ × 1.01) is reported and not judged, as in §3.

**Exits.** 0 all pass. 1 a check failed, or a mutation fired as it must. 2 a mutation did not fire. A verdict is not a
failure. **Raw output** goes to `I668-rpi5/` of the raw-data repository, and `raw_out.require_raw` refuses another path.

### 19.4 Disclosed before the freeze

- #547's published results (§4), in the aggregate. The per-plant records of `I547-mac/plants.json` were not read.
- The ε_k and ρ above, printed from `pg.noise_eps` and the real σ_k, and a check that `mp.qr_solve` solves a complex
  overdetermined random system to its stationarity condition at 100 digits (10⁻¹⁰⁰).
- A timing check of #547's plant D1 and its DA2 estimate, printing times only: 0.7 s for the plant and its σ_k, 1.1 s
  for 11 members, 34 MB.
- The equations' form, the three-solve count, the presets and the window were chosen from the structure of the problem
  and from §4 and §18, not from any plant's error under this estimator.

**Prior art.** Differential approximants are Guttmann and Joyce's and Hunter and Baker's (§3). Least-squares Padé
approximants, which fit more equations than unknowns by the singular value decomposition to tolerate noisy coefficients,
are P. Gonnet, S. Güttel and L. N. Trefethen, SIAM Rev. 55, 101–117 (2013), doi:10.1137/110853236 (the record was
checked in the SIAM and Oxford listings, not the full text). The paper was not read, and nothing here says that its use
in differential approximants, or the weighting by measured errors, is new. The weighting is the generalized least
squares estimator, reweighted from the previous solution.

### 19.5 Amendments before any plant was judged

Made after the selftest first ran and before any plant was judged under this estimator (the timing check printed times
only). None changes a criterion of 19.3 for the plants or the real series.

- **The QR.** `mp.qr_solve` refuses a column whose squared norm is below the absolute eps, and it raised "numerically
  singular" on S4's series, which is consistent to 50 digits. The script has its own Householder QR with the unitary
  complex reflector, after scaling the columns to unit norm, a reparametrization that leaves the minimizer alone. S1
  checks it against the normal equations. The ε of the weights are mpf, so that a uniform scale is exact in S2.
- **S1 and S2 on a noisy series.** On the noise-free D1 the weights barely matter, since the plant is consistent to 60
  digits and the mutation moved q by 10⁻⁵¹. They use D1 plus the measured noise, draw 547000. The members of S1 are
  indices 0, 5 and 9 of E1, since index 10 is square and has no weights.
- **S1 thresholds.** QR and normal equations agree to 10⁻⁸⁶–10⁻⁹⁰. The pass bound is 10⁻⁶⁰, and the mutation (one weight
  × 1.01) must exceed it. It moves q by 1.1×10⁻²⁴, 6.5×10⁻²³ and 1.5×10⁻⁴⁶: a series that a degree-4 member fits to the
  noise level is insensitive to the weights, which §19.6 reads against the plants.
- **S3.** The estimate is a double, so the pass bound is 10⁻¹² and not 10⁻²⁰ (the deviations are 4.4×10⁻¹⁶). The
  stress factor of `abs_window` is c = 1.9, since a zero of modulus above 1.58 leaves the absolute window at 1.9
  whatever the far end is.
- **`e0_row`.** One right side × (1 + 10⁻⁶), not a dropped equation, which leaves a square system underdetermined.
- **Timing.** 2.0 s for one estimate of 11 or 12 members, so a plant with its 21 estimates costs about 45 s and the
  35 plants about 25 min.

The selftest passes with all five of its mutations (`e0_row`, `selftest_row`, `err_x1e3_tail`, `abs_window`,
`selftest_sigma18`) firing, at the script of the commit that holds this section.

### 19.6 Development, round 1: both presets score above 1, and a χ² gate is added

`develop` on D1–D5 (`I668-rpi5/development.log`, script at db8c9539, 2026-11-18 05:07 UTC). Error and noise as in 19.3,
draws 547000 + i.

| preset | D1 | D2 | D3 | D4 | D5 | score |
|---|---|---|---|---|---|---|
| E1, error / noise | 2.4×10⁻⁴ / 0.0031 | 0.0103 / 0.0254 | 0.0238 / 0.0062 | 0.0213 / 0.0166 | 0.0070 / 0.0195 | 2.54 |
| E2, error / noise | 0.0018 / 0.0015 | 0.0665 / 0.0357 | 0.0249 / 0.0105 | 0.0314 / 0.0092 | 0.0067 / 0.0154 | 3.57 |

Both presets score above 1, so the protocol of 19.2 allows an amendment round. E1 would be chosen, and it fails C1 on D3
and D4 and C3 on D2, D4 and D5.

**Read from D1–D5 before this round** (a throwaway per-member diagnostic, which the stage `table` of the script
reproduces for E1 in `I668-rpi5/table_E1.log`, and the same through the E0 members, the square ensemble, in the
diagnostic run). On the same plants and draws, the square E0 members, which are #547's DA2, give noise 0.0050, 0.256,
0.0230 and 0.0056 on D1, D2, D4 and D5, so the weights cut the noise of D2 tenfold and of D4 by a quarter, and raise
D5's from 0.0056 to 0.0195. The members of E1 split in two.

- The members with 4–8 surplus equations (nu ≥ 4 at degrees up to 5) move by 0 to 10⁻⁴ over the draws and miss the far
  end by 0.05–0.35. They are rigid, since the accurate low orders fix them, and biased.
- The square and nearly square members, nu = 0 or 1, have the far end within 0.003–0.03 and move by up to 0.03 with some
  members jumping by 1–3 to another zero.
- Their weighted misfit separates the two. χ²/ν of the rigid members is 2×10² or more on every plant (up to 10¹⁴), and
  of the members with nu = 1 to 3 at degree 5 or more it is 2.2 or less on D1–D5. These are noise-free plants, so their
  χ² is far below ν when the plant is consistent, and a noisy series has χ² near ν.

So the measured errors say which members to believe. **E3 and E4** are added, both gated.

| preset | members | gate |
|---|---|---|
| E4 | E1's 11 members | counted only if ν ≥ 1 and χ²/ν ≤ 10 |
| E3 | 17 members, degrees (d₀, d₁, d₂) with d₂ = 5, 6, 7, d₁ = d₂ − 2 … d₂, d₀ = d₁ − 1 or d₁, lp = 0, 1, 2, keeping those with ν = 2, 3 or 4 equations in surplus | the same |

χ² = Σ_n |R_n|² / V_n at the member's last solve, with the V of that solve, and ν = equations − unknowns. A gated
estimate is the median over the counted members with an admissible zero, and needs at least 3 of them, or there is no
estimate and C1 fails. The threshold 10 was read off the D1–D5 table above, where the two groups are separated by two
orders of magnitude, and is not a fit. The rest of 19.1 is unchanged, and the gate is scale invariant, since χ² is. The
development protocol of 19.2 now runs on E3 and E4, with E1 and E2 kept in the selection (`develop ... E1,E2,E3,E4`),
and the lowest score is chosen. The members of E3 and E4 are in the script's `members`.

### 19.7 Development, round 2

`develop ... E3,E4` (`I668-rpi5/development_r1.log`, script at 597c2c59, 05:13–05:19 UTC).

| preset | D1 | D2 | D3 | D4 | D5 | score |
|---|---|---|---|---|---|---|
| E3, error / noise | 1.2×10⁻⁴ / 0.0035 | 0.0167 / 0.0459 | 0.0143 / 0.0108 | 0.0176 / 0.0069 | 0.0115 / 0.0074 | 4.59 |
| E4, error / noise | 2.4×10⁻⁴ / 0.0047 | 0.0106 / 0.136 | 0.0192 / 0.0093 | 0.115 / 0.128 | 0.0091 / 0.0094 | 13.56 |

Both are above 1, E3 on D2's noise (and D3's, 0.0108), E4 on D2 and D4. E3's family matters and not only the gate. The
table of E3's members (`I668-rpi5/table_E3.log`, stage `table`) shows that the members with ν = 2 or 3 are the ones that
move under the noise, by 0.06–2 on D2 and D3 (the farthest zero jumps to another zero), while those with ν = 4 move by
0.0001–0.007 and miss the far end of D2 by 0.016–0.10. Three of the 17 members repeat another's solution exactly
((3,4,6) at lp 1 and 2 give (4,4,5)'s, (4,5,7) at lp 0 gives (5,5,6)'s, whose extra coefficient the fit sets to 10⁻⁷ or
less), and are kept.

Two presets are added, both gated as in 19.6 (χ²/ν ≤ 10, ν ≥ 1, at least 3 counted members).

| preset | members | the zero a member gives |
|---|---|---|
| E5 | E3's members with ν = 3 or 4 (11) | the farthest admissible zero |
| E6 | E3's 17 members | the admissible zero (window, Im t > 0) nearest to t₀, the componentwise median of the farthest zeros of the counted members with ν ≥ 3; no estimate if fewer than 3 such members |

E6's rule is scale equivariant, since t₀ and the window scale with the series. The protocol of 19.2 allows a third
round, and this is the second. The development selects by the lowest score over E1–E6.

**Seen before this freeze.** A duplicate check printed two members' χ² on the real series at ω∞ (not a plant): (4,4,5)
and (3,4,6) at lp 1 have χ²/ν = 7×10⁵, and (5,5,6) and (4,5,7) at lp 0 have 88, both above the gate. The gate is not
changed for it.

### 19.8 Development, round 2 results, the choice of E6, and the freeze

`develop ... E5,E6` (`I668-rpi5/development_r2.log`, script at 93e33c2f, 05:26–05:32 UTC). Error / noise on D1–D5, with
the plants that miss C1 or C3 marked.

| preset | D1 | D2 | D3 | D4 | D5 | plants failing | largest score |
|---|---|---|---|---|---|---|---|
| E1 | 0.0002 / 0.0031 | 0.0103 / 0.0254 | 0.0238 / 0.0062 | 0.0213 / 0.0166 | 0.0070 / 0.0195 | D2, D3, D4, D5 | 2.54 |
| E2 | 0.0018 / 0.0015 | 0.0665 / 0.0357 | 0.0249 / 0.0105 | 0.0314 / 0.0092 | 0.0067 / 0.0154 | D2, D3, D4, D5 | 3.57 |
| E3 | 0.0001 / 0.0035 | 0.0167 / 0.0459 | 0.0143 / 0.0108 | 0.0176 / 0.0069 | 0.0115 / 0.0074 | D2, D3 | 4.59 |
| E4 | 0.0002 / 0.0047 | 0.0106 / 0.1356 | 0.0192 / 0.0093 | 0.1153 / 0.1277 | 0.0091 / 0.0094 | D2, D4 | 13.56 |
| E5 | 0.0014 / 0.0030 | 0.0178 / 0.0561 | 0.0167 / 0.0078 | 0.0228 / 0.0016 | 0.0136 / 0.0099 | D2, D4 | 5.61 |
| E6 | 0.0002 / 0.0033 | 0.0139 / 0.0382 | 0.0141 / 0.0079 | 0.0138 / 0.0016 | 0.0115 / 0.0074 | D2 | 3.82 |

Every preset is above 1, so no preset meets the criterion of 19.2. The rule of 19.2, the lowest largest score, would
choose E1, which misses C1 or C3 on four of the five plants, and E6 on one. **An amendment to the selection rule, made
after seeing these scores and before any validation plant ran:** the preset is the one with the fewest development
plants that miss C1 or C3, ties by the lowest largest score. That chooses **E6**. The rule is changed because the
largest score is set by one plant, D2, whose noise is 0.025–0.14 in every preset.

D2's noise is a shift that every draw makes, and not a scatter. For E6 each of the ten draws moves the estimate by
0.022–0.038, the imaginary part up by about 0.02, and the same flexible members (ν = 2 and 3) move by 0.05–0.15 in every
draw, while two rigid members, (4,4,5) and (3,4,6) at lp 1, have χ²/ν = 9.0 on the noise-free plant, below the gate, and
10–15 with noise, above it. The noise-free plant is the reference of C1 and C3, as in §3, so what C3 measures for D2 is
the difference between the estimator on an exact series and on a noisy one. Nothing was changed for it.

**The frozen estimator** is E6: the 17 members of 19.7, the gate of 19.6, the scaled window of 19.1, three solves,
median over the counted members' zeros nearest to t₀. The judged run is all 35 plants with it, and the real series after
it. The criteria of 19.3 are as written, with one amendment to the mutation runs on the plants: **`unweighted`,
`err_reversed` and `noise1000` run on the five development plants** and not on the 35, since a run of 35 takes about 55
minutes and the 5 take 8, and a mutation that fires on D1–D5 fires. They are judged on C1 and C3 of those plants.
`unweighted` computes no χ², so it has no gate. With `err_flat`, which replaces the measured profile by a constant
relative error, a run on D1–D5 that is reported and not judged.

### 19.9 Results: the 35 plants with the frozen estimator

`plants I668-rpi5/` with the code at 43481472 (preset E6, nothing changed since the freeze of 19.8), 05:33–06:24 UTC,
`I668-rpi5/plants.log` and `plants.json`, about 88 s per plant. The criteria are those of 19.3. **The acceptance is not
met:** C1 and C3 fail, on the same family.

| criterion | result | verdict |
|---|---|---|
| C1, every plant within 0.02 | 29 of 35 pass; 6 fail, all arcjump: R1.80 0.045, R1.85 0.042, R−0.05 0.023, R+0.05 0.043, R1.75 0.053, R1.9 0.041 | **FAIL** |
| C2, the 9 pairs differ by more than 0.03 | all 9, smallest 0.046 | pass |
| C3, noise ≤ 0.01 over 10 draws | 29 of 35 pass; 6 fail, all arcjump: D2 0.038, wf0.99 0.033, wf1.01 0.069, R−0.05 0.026, R+0.05 0.040, R1.9 inf | **FAIL** |
| C3′, the same on fresh draws (668000+i) | the same 6 fail, largest 0.077 | **FAIL** |
| B1, the ratio law misses the κ⋆ plants by more than 0.05 | all 9 | holds |

By family (the largest error and noise over each family):

| family | plants | C1 | C3 | largest error | largest noise |
|---|---|---|---|---|---|
| chord2 | 16 | 16 | 16 | 0.0149 | 0.0079 |
| arc | 8 | 8 | 8 | 0.0147 | 0.0076 |
| arcmid | 1 | 1 | 1 | 0.0139 | 0.0051 |
| arcsteps | 1 | 1 | 1 | 0.0101 | 0.0074 |
| arcjump | 9 | 3 | 3 | 0.0531 | inf |

No arcjump plant passes both: D2, wf0.99 and wf1.01 pass C1 and fail C3, R1.80, R1.85 and R1.75 fail C1 and pass C3, and
R−0.05, R+0.05 and R1.9 fail both. Against #547's DA2 (§3), C1 fails on 6 plants and not 7, and C3 on 6 and not 24. The
29 plants that pass have noise at most 0.0079, where #547's reached 0.36 on the arcjump plants. **The weights and the
gate remove the noise on every plant of the four smooth-density families, and not on the jump.**

The arcjump failures are of two kinds. At R1.75, R1.80, R1.85 and R1.9 the error is 0.041–0.053 and the estimate's
modulus is 0.033–0.042 below the plant's, with a noise of 0.006–0.009 (R1.9 aside), so it is a bias, and 9–13 of the 17
members are counted. At D2, wf0.99, wf1.01 and R−0.05 the error is 0.013–0.023 and the noise 0.026–0.069, with 14–16
members counted, as D2's was in 19.8. R+0.05 has both, an error of 0.043 and a noise of 0.040. For R1.9 a noise draw
left fewer than 3 counted members, so its noise is `inf` by the rule of 19.3 and that estimate does not exist.

**Not run.** The controls (`--mutate=unweighted`, `err_reversed`, `noise1000`, `err_flat` on D1–D5), the real series and
the scale1.03 equivariance control were not run: the coordinator reassigned the runner on 2026-11-18, with C1 and C3
failed on the validation plants. So whether the weights are what removes the noise (the controls of 19.3) is **not
tested** here, and the real series has no result, estimate or spread, and none is quoted. The selftest of 19.3 (S1–S4
and the B-regression) did run and pass before the plants, with its five mutations firing.

**For the coordinator.** (1) The selection rule was amended after the development scores (19.8). The original rule would
have chosen E1, which misses C1 or C3 on four of five development plants, so the amendment did not make E6 pass the
validation. (2) On the arcjump plants E6 fails in the same place #547's DA2 did, so the error-weighting alone does not
meet #547's criteria for a jump in the Borel density. (3) The 26 non-jump plants pass at 0.015 and 0.008, which is a
pass of C1 and C3 on those families only, and the acceptance asks for all 35.

### 19.10 The control of `pulls.py`

`solver/inner_amp/pulls.py` (a follow-up of #668 on the real series) draws the gate's residuals of E6's best members as
pulls against k, and its control D1, a plant with the measured-error noise, expects the rms pull at every k inside (0.3,
3.0). **The band does not hold for k ≤ 15 or at k = 22, so the unmutated run exits 1.** The stored run of
`I668-macm3/pulls/pulls.log` has the same control line. The thresholds are not changed.

| k | rms pull, unmutated | rms pull, `--mutate=err_x0.1` |
|---|---|---|
| 3–15 | 0.00–0.06 | 0.00–0.59 |
| 16–21 | 0.32–0.86 | 3.16–8.58 |
| 22 | 0.10 | 0.99 |

The mutation fires (exit 0, "FIRED"). Its separation from the unmutated run is at k = 16–21, where it leaves the band
above 3.0 and the unmutated run is inside it. The verdicts the unmutated run prints below its control line (SPREAD at
all four points) are not a result here, since the control that licenses them fails. Logs:
`I1071-dh370/checks/pulls_f46c.log` (unmutated, exit 1) and `pulls_39f7.log` (mutated). The cause of the low pulls at
small k was not examined.
