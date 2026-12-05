# Δ∞ with the fit window to D = 67.77 (#1189 part 1)

The 48 fits of `hp/dinf_budget.py` read the double-double rows up to D = 61.03. The rows to D = 67.767091 exist (1199
rows, 342 more), and with them the same kind of fits agree to a fifth of the old spread. This note is the planted-truth
test of the bar at that window. The criteria and controls were written and pushed before any plant ran (raw
`I1189-win2/criteria_part1.md`, commit `58cc9914e`, 03:11:52 UTC 5 Dec 2026; K3 amended before the first plant, in the
file's addendum). The code is `hp/planted_dinf_w67.py`; it changes none of them. `hp/planted_dinf.py` and the README's
old bar are untouched.

    cd hp && python3 planted_dinf_w67.py run NAME SEED --out=DIR     # real, T1..T6, T6big; seeds 1-3; about 200 s each
    cd hp && python3 planted_dinf_w67.py verdict --out=DIR [--json=data/planted_dinf_w67.json]
    cd hp && python3 planted_dinf_w67.py selftest                      # the grid controls, seconds

## Verdict: PASS

Window: the dd rows of `hp/data/delta_dd.csv`, D 8.25 to 67.767091. The 48 fits: upper ends D ≤ 65.0 and D ≤ 67.767091
(fixed before the run), lower ends 10, 12, 15, cleaning on and off, 1/D and 1/(D−2), the two lowest degrees at the noise
floor. Plants T1 to T6 as `planted_dinf.py` has them, noise 1e-16 to D 60.1 and 7e-16 above, junk as before. Seed 1
calibrates, seeds 2 and 3 are held out.

| | |
|---|---|
| real 48 fits | 1.6438937450 to 1.6438937506, half-range 2.84×10⁻⁹ (the old window: 1.643893744 to 1.643893763) |
| spread by upper end (24 fits each) | D ≤ 61.03: 1.2×10⁻⁸ (the old window's end, #1178 step 3), D ≤ 65.0: 5.6×10⁻⁹, D ≤ 67.767: 2.3×10⁻⁹ |
| planted offsets, seed 1 (centre − planted limit) | T1 +2.57×10⁻⁹, T2 +2.57×10⁻⁹, T3 +1.68×10⁻⁹, T4 +2.57×10⁻⁹, T5 +2.63×10⁻⁹ |
| correction o (their mean) | +2.405×10⁻⁹ (the old window: 0.8×10⁻⁸) |
| bar B = the larger of the real half-range and the largest \|offset − o\| (7.3×10⁻¹⁰), to one figure | B = 3.0×10⁻⁹ (the old bar: 1.5×10⁻⁸) |
| held out, seeds 2 and 3, T1 to T5 (ten runs): G1 the planted limit is inside the 48 limits' range; G2 \|centre − o − L\| ≤ B | G1 and G2 hold in 10 of 10; the largest \|centre − o − L\| is 8.6×10⁻¹⁰ |
| real centre less o | 1.6438937454 ± 3.0×10⁻⁹ (the old value, 1.643893746 ± 1.5×10⁻⁸, is 6×10⁻¹⁰ above it) |

Controls, each of which fires: K1 graded against L + 2B fails; K2 graded with B/10 fails; K3 the grid checks (this
window's fingerprint is 1199 rows, 7edbd6897b64b019; one row more, one row less and the old window's rows change it; a
row above the end does not; the old window's fingerprint, 857 rows, is unchanged) pass, and the mutation of one extra
row fails them; K4 T6 at 1e-3, seed 2 fails G2.

Not graded and reported: T6 at its size of 1e-6 (offsets within 2.4×10⁻¹⁰ of o); the junk criterion, which held in seed
2 only (the cleaning misses the one junk point at its threshold in seeds 1 and 3, as it did in every plant of the old
log); the plants are made from the degree-18 1/D fit of the real rows, so the second, independent test that the README
cites for the old bar (`hp/review/rv2_planted.py`, the rational formula as the truth) was run separately: see the last
section.

## What the bar is

An estimator range, as the old one was: the spread of 48 fit choices, its centre corrected by the offset the planted
tests show, its half-width the larger of the real half-range and the planted deviations. It is not a bound and not a
calibrated error, and it is conditional on Δ being analytic in 1/D: K4 shows that a non-analytic term t^{5/2} of 1e-3 at
D = 10 is not covered. Its size is set by the real half-range, so by the window: the spread falls from 1.2×10⁻⁸ to
5.6×10⁻⁹ to 2.3×10⁻⁹ as the end moves from 61.03 to 65.0 to 67.767.

## README and other lines this changed (the headline patch, #1189)

Every line changed, with its old and new text, is in `I1189-win2/proposed_headline_lines.md` of the raw-data repository.

| where | before | after |
|---|---|---|
| README 7, 21, 95, 335, 494, 844, 1714; `check_numbers.py` 979, 3228; `hp/dinf_check.py` 49–50; `hp/fractional_powers.py` 69, 635; `hp/plot_error_methods.py` 73; `notes/CLOSED_FORMS.md` 22; `notes/DINF_ANALYTIC.md` 334 | Δ∞ = 1.643893746 ± 1.5×10⁻⁸ | Δ∞ = 1.6438937454 ± 3×10⁻⁹ |
| README 837–842 | the 48 fits "D ≤ 60.1, 61.03", range 1.643893744–1.643893763, centre 1.643893754, 0.8×10⁻⁸ too high | upper ends D ≤ 65.0 and 67.767, range 1.6438937450–1.6438937506, centre 1.6438937478, 2.4×10⁻⁹ too high |
| README 845–880 (the planted test paragraphs) | "the planted offsets 0.79–0.88×10⁻⁸", "contains the whole 48-fit range except its top 2×10⁻⁹" | offsets 1.7–2.6×10⁻⁹ at seed 1; the bar contains the planted limits at the corrected centre in 10 of 10 held-out runs; the second test (`rv2_planted.py`) at the window: see the last section |
| README 888 | "The value lies inside the bar of the D ≤ 61 fits." | "…of the D ≤ 67.77 fits" (1.643893745125 is 3×10⁻¹⁰ below the new value) |
| README 772–787, 802–806 | 857 points to D = 61.03; "94 points above 60.1" | 1199 points to D = 67.767; the rows above 61.03 carry up to 2×10⁻¹⁵ (their `check` err) |
| `hp/dinf_budget.py` | `DSNAP = 61.03` | `DSNAP = 67.767091`, so `python3 dinf_budget.py` prints the quoted number; `--dsnap=61.03` keeps the old window (its range 1.6438937444 to 1.6438937631); `hp/planted_dinf.py` passes `DSNAP_OLD` |

## The second test at the window (`hp/review/rv2_planted.py --window=67.767091`): the bar survives

The README cites a second test of the old bar whose truth is not made by the fitting code: the rational formula as the
planted function, with the real data's residual pattern (N1), iid noise per band (N2) and a coherent 3×10⁻¹⁵ above D
60.1 (N3), and a control that must fall outside the range (C1, a non-analytic 1e-4 (10/D)^{5/2}). `rv2_planted.py` now
takes `--window` (the default is the old window; its N2 reproduces the stored log to the digit). The criteria were
pushed before the run (raw `I1189-win2/criteria_rv2.md`, `7cee25c9d`); the log is `hp/review/rv2_planted_w67.log`. The
old rules, unchanged: N1 to N3 inside the 48 limits' range, C1 outside. New, graded as S: |centre − o − L| ≤ B for N1 to
N3, with part 1's o = +2.405×10⁻⁹ and B = 3.0×10⁻⁹, not recalibrated.

| plant | range about the planted limit | centre | centre − o | |
|---|---|---|---|---|
| N1 real residual pattern | −4.3×10⁻¹⁰ .. +7.26×10⁻⁹ | +3.42×10⁻⁹ | +1.01×10⁻⁹ | inside |
| N2 iid per-band noise | −1.21×10⁻⁹ .. +8.95×10⁻¹⁰ | −1.57×10⁻¹⁰ | −2.56×10⁻⁹ | inside |
| N3 N1 + 3×10⁻¹⁵ above 60.1 | −6.98×10⁻⁹ .. +7.09×10⁻⁹ | +5.4×10⁻¹¹ | −2.35×10⁻⁹ | inside |
| N4 N1 + 3×10⁻¹⁴ above 60.1 (not graded) | −4.32×10⁻⁸ .. +6.60×10⁻⁹ | −1.83×10⁻⁸ | −2.07×10⁻⁸ | inside |
| C1 control | +1.98×10⁻⁹ .. +9.04×10⁻⁹ | +5.51×10⁻⁹ | +3.11×10⁻⁹ | outside |

Verdict: **SURVIVES**. The old rules pass; S holds, the largest |centre − o − L| being 2.56×10⁻⁹ (N2) against
B = 3.0×10⁻⁹; the controls fire (C1 outside; S against B/10 fails; S against L + 2B fails).

What it also shows. The margin is thin: 85% of B. The offset of the centre is not the same in the two tests: +2.4×10⁻⁹
in the planted-fit tests, +3.4×10⁻⁹, −1.6×10⁻¹⁰ and +5×10⁻¹¹ here, so the correction o does not hold for all noise
structures and B has to cover its spread; without the correction the bar around the raw centre would fail N1
(3.42×10⁻⁹). N4 is outside S's reach: a coherent error of 3×10⁻¹⁴ in the rows above D 60.1, ten times N3's, moves the
centre by −1.8×10⁻⁸. The README puts the error of those rows at up to 3×10⁻¹⁵, and the bar is conditional on that.

README line changed: README 866, "A second test with a truth not made by the fitting code
(the rational formula, carrying the real data's residual pattern) finds the same offset, 0.78×10⁻⁸": at the window to D
67.77 the same test gives offsets +3.4×10⁻⁹, −1.6×10⁻¹⁰ and +5×10⁻¹¹ for its three graded plants, all inside the range,
with the control outside, and the corrected value 1.6438937454 ± 3.0×10⁻⁹ holds for all three.
