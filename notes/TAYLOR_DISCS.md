# Taylor discs along the real axis, and a series in √(D − 3) for the dip (#1233)

Run on mm5 from 2026-12-08 23:34 UTC, one process at nice 19. Code: `hp/taylor_discs.py` (branch `wip/i1233`). Rules,
plants and records: the raw-data repository, folder `I1233-mm5/` (`criteria.md`, sections 0–17; each rule was pushed
before the step it governs, and the sections made after seeing data are labeled post hoc). Every number below is in a
file named beside it. Every result is *numerical evidence*; none is *certified*.

![Panel 1: circles at D_j = 4 to 40 in the complex D-plane, each expected to reach D = 3, with the real-data radii at 20, 28 and 40 reaching D near 0 and the planted pairs. Panel 2: the two sheets of sqrt(D - 3) joined into one disc of radius 4.38 in s, with the data window and the peak](../hp/taylor_discs.svg)

Drawn by `python3 hp/plot_taylor_discs.py <raw>/I1233-mm5`, from `real/real_none.jsonl`.

## 1. Answer in short

- **Radii.** At D_j = 20, 28, 40 the real Method A radii are 1.257, 1.129, 1.082 times D_j − 3. The K 56 formula of
  #1206 Amendment 7 (then in main), whose singularities lie on [−16.2, 3] only, gives the same three ratios to every
  printed digit. The pattern is A's finite-order reading of a cut, not another singularity.
- **Pairs.** No plant located a complex pair at any amplitude from 1e-2 to 1e-12.
- **Dip.** Two registered designs failed on their own plants (§5). No series in √(D − 3) over D 3.02–4.5 or 3.02–3.3
  represents Δ near D = 3 to the rows' precision (a separate agent's finding, §5), and the window 3.02–3.3 cannot place
  the peak at D 3.7558.
- **D < 8.** The K 56 formula disagrees with the stored rows by a median 285× their own `err` at D 3.1–3.5 (max
  1.5×10⁸×, §6). This goes to #1206 Amendment 10.
- **Defect found at the end (§5):** the first dip's registered plant truth for the peak was a local minimum of the
  plant, not its maximum. The first dip stays FAILED on three other items.

## 2. Methods (criteria sections 2–4, 10)

- **Local fit.** Rows with |D_i − D_j| ≤ h, weights 1/σ_i with σ_i = max(err_i, floor), floor 1e-16 or 1e-15. Polynomial
  of order n in u = (D − D_j)/h, by `la.lstsq` (double-double QR) with the right-hand side split into hi and lo parts.
  Order n: the smallest n with LOO(n+1) > 0.8 LOO(n), LOO being the rms of e_i/(σ_i(1 − H_ii)); a choice with n < 8 is
  dropped.
- **A (Domb–Sykes).** For f ~ (1 − z/R)^α the ratio c_k/c_{k−1} = (1/ρ)(1 − (1 + α)/k + …), ρ = R/h. It is fitted as a₀
  + a₁/k + a₂/k² over k₀..K; R = h/a₀, α = −a₁/a₀ − 1. Choices: h = f(D_j − 3), f ∈ {0.30, 0.45, 0.60}; floor ∈ {1e-16,
  1e-15}; (k₀, K) ∈ {4, 6} × {n − 1, n − 3}: 24. A center with fewer than 12 surviving choices is undetermined. Verdict,
  with TAU = 0.08 (amendment 1): *consistent* if the median R/(D_j − 3) is within TAU of 1 and every choice within 2
  TAU; *smaller* if the median is below 1 − TAU and at least 2/3 of the choices are; otherwise *undetermined*. Domb and
  Sykes, Proc. R. Soc. A 240, 214 (1957).
- **B (recurrence least squares in s = √(D − 3)).** For c_k ~ k^(−γ) Re(C λ^k), the recurrence e_{k+1} = p e_k − q
  e_{k−1} with e_k = k^g c_k is fitted over k₀..K; the dominant root gives a located D₀. 36 choices; reported where at
  least 6 survive. Written here in Prony's idea; not claimed to be Hunter–Baker's or Mercer–Roberts's, whose forms were
  not read.
- **Dip series.** Δ = Σ c_m s^m, weights 1/σ, same order rule with the leverage cap H_ii < 1 − 10⁻⁹ (LOO rms is inf when
  a row hits it), 24 choices (n − 1, n, n + 1; floor; D 3.028 at M 320 or 384; with or without the six M 384 rows of D
  3.04315–3.045).
- **What each ± is.** Every range below is the min to max over a method's fit choices: a spread over fit choices. None
  is a standard error or an enclosure.

## 3. Plants (criteria sections 5, 10, 11, 12; seeds 11–13; `plants/`)

P1 = 1.6 + 0.12√(D − 3) + 0.12(√(D + 16) − √19): branch points at D = 3 and −16 only. P2 adds g(D) = e(√(D − D₀) + √(D −
D̄₀)), D₀ = 5 + 2i (P2a) or 20 + 8i (P2b), scaled by |g(10)|. Noise N(0, σ_i) at the real rows' D, σ floored at 1e-16.

| Rule | Result |
|---|---|
| 1. A *consistent* with D_j − 3 at 5 or more centers on P1 | **pass**: D_j = 10, 14, 20, 28, 40, all seeds |
| 2. B on P1 claims nothing and puts D₀ within 3.8 of −16 at D_j = 10, 14, 20 | **FAILED as registered**: B is undetermined at 14 (2 of 36 valid) |
| 3. A or B locates the P2a or P2b pair within 10% at 1e-10 | **FAILED**, both methods, every scale 1e-2 to 1e-12 |
| 4. P2 with scale 0: neither finds a pair | **pass** |

- A on P1: R/(D_j − 3) = 1.026, 1.012, 0.989, 0.959, 0.949 at D_j = 10, 14, 20, 28, 40, equal on the three seeds to
  three digits. The bias is the branch at −16; the plant with the branch at 3 only gives 1.000 (spread at most 2.6%).
- **Rule 2 history.** Amendment 1 quoted B's D₀ = −13.9 + 1.2i at D_j = 14 from a scratch script, not a stored run.
  Amendment 2 (sections 11, 12) changed rule 2 after the data and was withdrawn at a separate agent's order. Rule 2
  stays FAILED; B carries no verdict.
- **Detection limit** (`plants/detlimit.md`, a reading of stored runs, not a rule). For 5 ± 2i, A's radius at 1e-2 moves
  the wrong way (1.383, 1.124, 1.025 times P1's at D_j = 10, 14, 20, against 0.769, 0.838, 0.890 expected), and at 1e-3
  and below it does not move. For 20 ± 8i, A reports *smaller* at D_j = 28 (1e-4), 14 and 20 (1e-3), 14 and 28 (1e-2),
  and the radii are not the expected ones (at 1e-3, D_j = 20: 0.203 against 0.471; at 1e-4, D_j = 20: 1.179 against
  0.471). A real "smaller" is a flag, not a location.
- **Controls** (`plants/plants_*.jsonl`, P1 seed 11). `scramble` breaks P1 (no center consistent). At D_j = 10–40 the
  ratios move by at most 0.005 under `noweights`, 0.011 under `noloo`, and not at all under `nohilo` and `nofloor`. At
  D_j = 8 `noloo` changes the verdict from undetermined to consistent (1.016), which criteria section 11's "verdicts
  unchanged" omits. At D ≥ 8 every σ is the floor, so `noweights` cannot discriminate on P1; the mixed-σ control in
  `--selftest` carries it.

## 4. Real data and diagnostic plants (`real/real_summary.md`, `diag/diag_summary.md`)

| D_j | A verdict | R / (D_j − 3), choice range | α | P1's ratio | P0's ratio (K 56 formula) |
|---|---|---|---|---|---|
| 8 | smaller (P1 undetermined: no claim) | 0.069 (0.014–0.127) | 7.93 | 1.028 | not run |
| 20 | undetermined | 1.257 (1.211–1.369) | −1.46 | 0.989 | 1.257 (1.21–1.37), α −1.46 |
| 28 | undetermined | 1.129 (1.121–1.142) | −0.87 | 0.959 | 1.129 (1.12–1.14), α −0.87 |
| 40 | undetermined | 1.082 (1.079–1.087) | −0.80 | 0.949 | 1.082 (1.08–1.09), α −0.80 |

D_j = 4, 6, 10, 14 are undetermined on the real rows. The dominant side is negative in every choice at 20, 28, 40, for
the data and for P0. R puts a singular point at D_j − R = −1.4, −0.2, 0.0. P0 has none there.

| D_j | B's D₀, real rows | B's D₀, P0 |
|---|---|---|
| 10 | 2.04 + 0.17i | 2.00 + 0.09i |
| 14 | 2.00 + 0.14i | 2.03 + 0.18i |
| 20 | 1.99 + 0.19i | 1.99 + 0.19i |
| 28 | 1.77 + 0.09i | 1.76 + 0.09i |
| 40 | 1.41 + 0.15i | 2.44 + 1.62i |

The choice ranges of B are wide (real rows at D_j = 40: real part 0.19 to 2.82). B's "D₀ ≈ 2.0 + 0.15i" is not a
singularity at D = 2 either: P0 gives it with none there. B carries no verdict.

Diagnostic plants made after seeing the real output (criteria sections 13 and 14; no pass rule, no verdict), A's ratio
at D_j = 20, 28, 40:

| plant | ratios | reproduces the real pattern |
|---|---|---|
| P0 (K 56 formula) | 1.257, 1.129, 1.082 | **yes**, every digit |
| P3_2_1x, 10x (P1 + 0.12√(D−2), 1.2√(D−2)) | 1.010, 0.991, 0.983; 1.046, 1.028, 1.018 | no |
| P3_0_1x, 10x (P1 + 0.12√D, 1.2√D) | 0.988, 0.986, 0.988; 1.086, 1.075, 1.057 | no |
| P4_32 (the D = 3 term as (D−3)^(3/2)) | 1.029, 1.019, 1.002 | no |
| P4_w (the D = 3 term at 1e-3) | 1.338, 1.547, 1.492 | no |
| P5_1x, 10x (P1 + a/D, a = 3.17, 31.7) | 1.015, 0.741, 0.385; 1.168, 1.099, 1.052 | no (run before the order to skip it arrived) |

## 5. The dip (`dip/dip_summary.md`, `dip2/dip2_summary.md`)

Plant F = P1 + 0.673 x exp(−x/0.3), x = D − 3, analytic in s. Truths in mp.

**First design (criteria section 8; D 3.020–4.5, 50 rows): FAILED as registered.** On the 24 choices of each seed: c0
truth 1.6 outside the spread 1.45011–1.52598; LOO rms 2.95×10¹² σ against a limit of 2; peak value outside. The rule
chose n = 3 or 4, and the model error there (about 4×10⁻⁴ at n = 3) set the fit. It stays FAILED.

**Defect in the first design's registered truth, found 2026-12-09 after the redesign's run; reported, and not used to
change the verdict.** Its peak truth (`dip/dip.json`, `plant_truth`: D 3.75178, value 1.755579) came from
`mp.findroot(F′, 0.9)` and is the plant's local **minimum** (F′ goes from − to + there). The plant's maximum is at D
3.59896, value 1.755795, which is the redesign's truth (`dip_truth` now scans for the maximum; F′ checked directly in
mp). Against the right truth the first design's peak-D spread 3.58826–3.63833 contains the peak, and its peak-value
spread 1.75589–1.75605 still excludes 1.755795. The verdict does not change: c0 and the LOO item fail on their own.

**Redesign (criteria sections 15, 16; D 3.02–3.3, 29 rows, 21 held out): FAILED as registered**, all three seeds.

| item | result |
|---|---|
| c0 truth 1.6 inside the spread | yes: 1.55904–1.61514 (3.5% of c0) |
| c1 truth 0.12 inside the spread | yes: −0.0906224–0.439149 (440% of c1) |
| LOO rms (median, σ units) at most 2 | **no**: 7.4×10⁴ or more, all seeds |
| `scramble` fails | yes, all three seeds |
| `noweights` fails | seeds 11 and 12 (c0 outside); **passes on seed 13**, so the control does not fail on every seed |
| peak (reported, not a pass item) | plant's extrapolated peak D 3.42469–3.54647 against truth 3.59896 |

**Post hoc, no verdict** (`dip2/dip2_summary.md`, exact mp QR at 80 digits, base choice floor 1e-16, M 384, all rows):

- The LOO ≤ 2σ item is not met even by an exact model. A planted exact degree-8 polynomial in s on the same rows and σ
  (one seed) has LOO rms 1.55×10⁵ σ at n = 8 (absolute 1.07×10⁻⁸, set by the six rows of σ near 1e-8). The plant's
  largest LOO at n = 4 come from D 3.25, 3.3, 3.15, 3.1125, 3.1 (σ 1e-16 to 1.4e-15). My reading, not separately tested:
  their neighbours are far less precise, so leaving one out is predicted from rows with much larger σ.
- The exact leverage reaches 0.999999999 from n = 5, so the cap fires in exact arithmetic too and the rule stops at n =
  4. (`la`'s covariance errors explain H above 1 at higher n, not the approach to 1.)
- **No plateau on the real rows.** In the exact fits n = 3..16, c0 rises monotonically from 1.5256 to 1.9656 and c1
  falls from 5.04 to −5.03. The plant on the same rows and σ plateaus at n = 8–11 (c0 1.60006 to 1.59999, c1 0.1182 to
  0.1201).
- The 3.02–3.3 fit does not place the peak: its real extrapolated peak D is 3.56924–3.62711 (14 of 24 choices have one),
  against 3.75578 for Ecker's degree-8 polynomial; the plant's own extrapolated peak is also low (3.42469–3.54647
  against 3.59896).
- On the first window, fixed n = 6–8 (`dip/dip_summary.md`): real peak D 3.75559–3.75573, value 3.466766–3.466772,
  against Ecker's 3.75578 and 3.466772. c0 is 1.70182–1.72148 against Ecker's 1.7524. The peaks agree at a coarse level
  and c0 does not.

**The finding, as a separate agent set it down:** no series in √(D − 3) over these windows represents Δ near D 3 to the
rows' precision, and the 3.02–3.3 window cannot place the peak at 3.7558, which lies outside it. The basis is the
missing plateau (base choice, one window each) and the two failures on their own plants. It does not rule out that the
rows' `err` near D 3.1–3.3 (1e-16 to 1e-21) are too small; I have not tested them. No third design was run, by a
separate agent's order: a statistic chosen after two failures would be fitted to the outcome.

## 6. The D < 8 gap of the K 56 formula (`diag/p0_below8.md`, `diag/p0_check.json`)

The formula (#1206 Amendment 7, K 56, `hp/data/formula_cut_refit_ns-18.2_K56_allrows.json` at main 78a1b4367; Amendment
10 replaced it) against the 60 stored rows below D 8. Gap =
|formula − Δ|; err is the row's `err` in `delta_all.csv`.

| D band | rows | max gap | median gap/err | max gap/err | rows with gap > err |
|---|---|---|---|---|---|
| 3 to 3.1 | 14 | 9.35e-12 | 0.0327 | 10.5 | 4 |
| 3.1 to 3.5 | 14 | 4.72e-12 | 285 | 1.47e8 | 13 |
| 3.5 to 4 | 13 | 1.2e-13 | 46.6 | 5.73e7 | 12 |
| 4 to 6 | 8 | 7.5e-11 | 0.0132 | 0.509 | 0 |
| 6 to 8 | 11 | 8.25e-16 | 7.7 | 3.24e4 | 6 |

The worst row is D 3.3: gap 1.91e-12, err 1.3e-20. Against the floored σ (1e-16) the worst is also D 3.3, 1.9×10⁴ σ
(`p0_check.json`, `max_over_sigma_floored` 19143.7 over all 1221 rows; rms 556). For D ≥ 8 the evaluator's check
(criteria section 14) gave max |r|/σ 0.46 (D 8–20), 3.4 (D 20–40), 0.67 (D 40–68). If the `err` are right, the gap is
the formula's fit error and not row noise. I have not checked the `err`. To #1206 Amendment 10.

## 7. What circles from real-axis data can tell about Δ's singularities, and what they cannot

**Can:**

- Give an isolated branch point's distance to a few percent at D_j ≥ 10, where the series is long enough. On P1, A reads
  1.026 to 0.949 of D_j − 3.
- Show that Δ is not P1. At D_j = 20, 28, 40 the real radii are 8–26% above D_j − 3, where P1's are 1–5% below.
  Something other than branch points at 3 and −16 is in the data. The cut on [−16.2, 3] is that something: P0 reproduces
  all three radii.
- Flag a large off-axis pair, at some centers: 20 ± 8i from amplitude 1e-4 at D = 10 (*smaller* at D_j = 28), with a
  drop that is not its distance.

**Cannot:**

- **Locate an off-axis singularity.** No plant located a pair at any scale from 1e-2 to 1e-12; rule 3 fails for A and
  for B. Near pairs (5 ± 2i) are not seen at all: at 1e-2 the radius moves the wrong way and at 1e-3 and below it
  does not move.
- **Tell a cut from a point.** On a cut the ratio fit reads a radius near D_j and a negative exponent. D_j − R = −1.4,
  −0.2, 0.0 at D_j = 20, 28, 40 look like a point and are not one. B's 2.0 + 0.15i is not a point at D = 2.
- **Locate the cut's end at −16.2**, or confirm the cut: B failed rule 2 and carries no verdict.
- **Exclude a pair below the detection limit.** Absence is claimed only above those amplitudes.
- **Describe the dip.** A series in √(D − 3) fitted to D ≤ 3.3 neither represents Δ to the rows' precision nor reaches
  the peak.
- **Say anything below D_j ≈ 10.** At D_j = 4, 6 and 8 P1 is undetermined; the real "smaller" at 8 is no claim.

## 8. Discrepancies and defects, reported and not fixed

- Rule 2 and rule 3 FAILED as registered (§3). Amendment 2 was withdrawn at a separate agent's order.
- Amendment 1 quoted a value from a scratch script, not a stored run (§3).
- The first dip's peak truth is a local minimum (§5). The registered pass item on the peak was against the wrong truth.
- The LOO ≤ 2σ item fails for an exact model on these rows (§5). The redesign's `noweights` control passes on seed 13
  (§5).
- `noloo` flips D_j = 8 on P1 (§3).
- The K 56 formula against the rows below D 8 (§6).

## 9. Proposed README text (for the integrator; agents do not edit the README)

> **Taylor discs along the real axis** (#1233). Local Taylor expansions of Δ at D_j = 20, 28 and 40 with a Domb–Sykes
> ratio fit give radii 1.257, 1.129 and 1.082 times D_j − 3. A function with branch points at D = 3 and −16 only gives
> 0.99, 0.96 and 0.95. The Amendment 7 formula with K = 56, whose singularities lie on [−16.2, 3], gives the same three
> ratios as the data to every printed digit, so the radii are the ratio fit's finite-order reading of the cut and place
> no singularity. On planted complex pairs (5 ± 2i and 20 ± 8i, amplitudes 1e-2 to 1e-12) the method located none:
> real-axis circles do not place an off-axis singularity. A series in √(D − 3) for the dip failed its registered test on
> its own plant in two windows (D 3.02–4.5 and 3.02–3.3). Numbers: `notes/TAYLOR_DISCS.md`; raw output:
> `choptuik-large-d-raw/I1233-mm5`.[^taylor]
>
> [^taylor]: Domb and Sykes, Proc. R. Soc. A 240, 214 (1957): the ratio method. The record is verified; the paper was not read
> (notes/REF_CHECK.md).

## 10. Commands

From the checkout root, with `~/venv-md680/bin/python -B -I` (multidouble 6.8.0, mpmath 1.3.0, python-flint 0.9.0, numpy
2.5.4)
and `RAW=<raw clone>/I1233-mm5` (`git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw`). `--out`
must lie inside the raw clone. The Ecker table: `git clone --depth 1 https://github.com/EckerChristian/CriticalSpacetimeCrystal ecc`,
read as data; `--ecc` takes its `ecc` folder. The plants, scan and controls are `$RAW/plants/run.sh`.

```
python3 hp/taylor_discs.py --selftest
python3 hp/taylor_discs.py detlimit --out $RAW/plants       # plants/detlimit.md
python3 hp/taylor_discs.py real --out $RAW/real             # real/real_none.jsonl
python3 hp/taylor_discs.py realreport --out $RAW/real       # real/real_summary.md
python3 hp/taylor_discs.py plants --out $RAW/diag --plants P3_2_1x P3_2_10x P3_0_1x P3_0_10x P4_32 P4_w --centers 10 14 20 28 40
python3 hp/taylor_discs.py plants --out $RAW/diag --plants P0 --centers 10 14 20 28 40
python3 hp/taylor_discs.py plants --out $RAW/diag --plants P5_1x P5_10x --centers 10 14 20 28 40
python3 hp/taylor_discs.py diagreport --out $RAW/diag       # diag/diag_summary.md
python3 hp/taylor_discs.py p0check --out $RAW/diag          # diag/p0_check.json, diag/p0_below8.md
python3 hp/taylor_discs.py dip --out $RAW/dip --real --ecc <ecc>/ecc
python3 hp/taylor_discs.py dipreport --out $RAW/dip         # dip/dip_summary.md
python3 hp/taylor_discs.py dip2 --out $RAW/dip2 --mutates none noweights scramble --real --ecc <ecc>/ecc --mp
python3 hp/taylor_discs.py dip2report --out $RAW/dip2       # dip2/dip2_summary.md
```
