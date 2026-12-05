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
cites for the old bar (`hp/review/rv2_planted.py`, the rational formula as the truth) was not run at this window.

## What the bar is

An estimator range, as the old one was: the spread of 48 fit choices, its centre corrected by the offset the planted
tests show, its half-width the larger of the real half-range and the planted deviations. It is not a bound and not a
calibrated error, and it is conditional on Δ being analytic in 1/D: K4 shows that a non-analytic term t^{5/2} of 1e-3 at
D = 10 is not covered. Its size is set by the real half-range, so by the window: the spread falls from 1.2×10⁻⁸ to
5.6×10⁻⁹ to 2.3×10⁻⁹ as the end moves from 61.03 to 65.0 to 67.767.

## README and other lines this would change (proposed, none edited)

| where | now | proposed |
|---|---|---|
| README 7, 21, 95, 335, 494, 844, 1714; `check_numbers.py` 979, 3228; `hp/dinf_check.py` 49–50; `hp/fractional_powers.py` 69, 635; `hp/plot_error_methods.py` 73; `notes/CLOSED_FORMS.md` 22; `notes/DINF_ANALYTIC.md` 334 | Δ∞ = 1.643893746 ± 1.5×10⁻⁸ | Δ∞ = 1.6438937454 ± 3×10⁻⁹ |
| README 837–842 | the 48 fits "D ≤ 60.1, 61.03", range 1.643893744–1.643893763, centre 1.643893754, 0.8×10⁻⁸ too high | upper ends D ≤ 65.0 and 67.767, range 1.6438937450–1.6438937506, centre 1.6438937478, 2.4×10⁻⁹ too high |
| README 845–880 (the planted test paragraphs) | "the planted offsets 0.79–0.88×10⁻⁸", "contains the whole 48-fit range except its top 2×10⁻⁹" | offsets 1.7–2.6×10⁻⁹ at seed 1; the bar contains the planted limits at the corrected centre in 10 of 10 held-out runs; the second test (`rv2_planted.py`) not rerun |
| README 888 | "The value lies inside the bar of the D ≤ 61 fits." | "…of the D ≤ 67.77 fits" (1.643893745125 is 3×10⁻¹⁰ below the new value) |
| README 772–787, 802–806 | 857 points to D = 61.03; "94 points above 60.1" | 1199 points to D = 67.767; the rows above 61.03 carry up to 2×10⁻¹⁵ (their `check` err) |
| `hp/dinf_budget.py` | `DSNAP = 61.03` | `load_snapshot(dsnap=…)` added, default unchanged; a decision whether the budget moves to 67.767 is the owner's |
