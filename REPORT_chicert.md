# chicert: report

## 1. Verdict

The profile of 1/χ is certified on the same sets and parts as the other 23 profiles (ball arithmetic for the candidate
and its defect, the float64 lines of `Shells.bound` with their proved margin). It is 1.000307 to 1.018667 times the
float profile (median 1.0055), so fact F1 (1.1 times the float profile) is replaced and was loose. With it L is enclosed
for all 280 groups at ρ = 10⁻⁷: largest L = 7.944×10³ (group 261) at 80 steps, 4 S² K₂ ε = 0.4983 (0.4999 with F1). At ρ
= 3×10⁻⁷ it is 0.4669 (L = 8.149×10³). Branch wip/i1326-chicert, tip see section 2.

The closing value is the product 4 S² K₂ ε at S = 5.199×10⁵, with S not certified. The test is not closed with a
rigorous S (5.76 against 0.36 in the review of K₂, ratio about 16).

## 2. Commits (branch wip/i1326-chicert, from wip/i1326-lcert 61ead14ca)

| commit | title |
|---|---|
| 408bbdc3e | solver/rt: cone_defect verify --ichi bounds 1/chi on the shells |
| 302fe2970 | solver/rt: l_cert ichicert joins and checks the 1/chi profile, diag |
| 09e03a854 | solver/rt: cone_defect --ichi writes the bound as it is |
| ae061938b | solver/rt: l_cert reads the profile files of one run in pieces |
| 394d93a04 | solver/rt: l_cert profdiff compares two runs' profiles |
| a497ebb8b, c1e8640b4, e777ae65b | notes: wrap ... REPORT_lcert (the lcert report had 18 prose lines over 120; the lint of this task fails without it) |
| a711746aa, e9a3a0a14 | notes: SECOND_EXISTENCE_CHI |
| last | REPORT_chicert.md |

Raw: `I1326-chicert-dh370` in choptuik-large-d-raw2, commit 76100477 (no colon names, no case collisions, 5.8 MB).

## 3. Commands and exit codes

| command | exit | decisive line |
|---|---|---|
| six `cone_defect.py verify --ichi --profiles` jobs (`r1/run.sh`) | 0 each | PASS, bar 1e-26; closing error 1.01e-30 |
| `ichicert` | 0 | PASS ichicert, ratio 1.000307 to 1.018667, product with χ 1.010307 |
| `ichicert --mutate=ichi99` | 1 | FAIL: the certified profile lies below the float orbit's (ratio 0.990304) |
| `ichicert --ics 1.01` | 1 | FAIL: above 1.01 times the float one (1.018667) |
| `ichicert` with a gap in the files | 1 | FAIL: the files of 1/chi do not follow each other |
| `profdiff` / `--mutate=pd` | 0 / 1 | 0.999999999999936 to 1.000000000000051 / FAIL differ by more than a tenth of the inflation |
| `inputs`, `selftest`, `run` on groups 274,20,100 | 0 each | PASS |
| `run --all` at 10, 20, 40, 80 steps, ρ = 10⁻⁷ | 0 each | largest L 9.164, 8.428, 8.100, 7.944 (×10³); product 0.5748, 0.5286, 0.5080, 0.4983 |
| `run --all`, ρ = 10⁻⁶, 10 steps | 0 | product 0.5828 |
| `run --all`, ρ = 3×10⁻⁷, 80 steps | 0 | L 8.149×10³, product 0.4669 |
| `run --all`, ρ = 3.162×10⁻⁶, 40 steps | 1 | FAIL: 24 groups do not close (0 to 7, 264 to 279), ratio 1.0013 to 1.0644 |
| `run` with k = 1, 2.5, 3, 5 on the certified profile (274, 261) | 0, 0, 0, 1 | closes up to 3 (0.984); fails at 5 (3.70) |
| all six lints (wrap_prose, proof_status_lint, check_links, make_doc_index, check_csv_makers, check_la_sites) | 0 | pass |

## 4. The four items

1. **Certify.** The inequality, and where complex arguments enter, are in section 2 of `notes/SECOND_EXISTENCE_CHI.md`.
2. **Forecast and L.** Certified over float is 1.000 to 1.019, median 1.0055. L is 0.3% to 0.4% below the F1 runs at
   every step count. Closing value: 0.4983 at ρ = 10⁻⁷ (80 steps), 0.4669 at ρ = 3×10⁻⁷.
3. **ρ = 10⁻⁷.** At 3.162×10⁻⁶, 24 groups fail (47 with F1) by r₂,j < 2 rec_j on the keys M and sM at the last
   step of the group (ratio 1.0013 to 1.0644); the 1/χ condition 2 rec(χ) sup|1/χ| < 1/2 holds (at most 0.15). With the
   1/χ profile cut to 0 the ratio is 0.506. The smaller ball costs through 2L/ρ only: 13% of K₂ at 10⁻⁷, and the
   product is minimal near 3×10⁻⁷ (0.5418 at 10 steps) and fails below 10⁻⁸ (1.23). The radius 2Sε = 3.91×10⁻¹⁹ is far
   inside.
4. **What remains**, section 8 of the note.

## 5. Forecast scored

| forecast | outcome |
|---|---|
| certified/float 1.000 to 1.05 | right: 1.000307 to 1.018667 |
| L about 1.0% below 7.970×10³ | L −0.33%: direction right, size wrong |
| product about 0.495 | 0.4983: right |
| every group closes at ρ = 10⁻⁷ | right |
| the same 47 groups fail at 3.162×10⁻⁶ | wrong: 24 |
| 25 to 30 min wall for the profile run | wrong: 91 min |
| ρ = 3×10⁻⁷ at 80 steps: L about 8.2×10³, product about 0.470 | right: 8.149×10³, 0.4669 |

## 6. Not done

- No second implementation of the certified profile. The comparison with the float orbit and the positive product with
  χ would not catch an error below 1.8%.
- ρ was scanned at 10 steps; at 80 steps only 10⁻⁷ and 3×10⁻⁷ were run.
- The bound on E is used for every ξ.
- The 140-group case was not rerun (5.03 in the lcert note).
- The steps of the list in section 8 of the note: S, Z₁, steps 7 and 8, K₂ items, ball-arithmetic `Shells.bound`.

## 7. Wrong or unsaid in the notes

- The L note does not say its profile files came from staged orbit files (`orbit2_a`, `orbit2_b160`, `orbit2_c200`,
  `orbit2_d`, `orbit2_e`), not from `data/exist2_orbit.json` (`orbit2_e` only). The new profiles differ from them by at
  most 5.1×10⁻¹⁴. The window tables differ by 0.084 to 2.78 times in the residuals (112 of 140 windows within 5%); the
  largest residual q is 9.67×10⁻²⁷ (stored table 9.65×10⁻²⁷), below the bar.
- The lcert commit c53d1963c has a 73-character title (pushed, not amended).
- `REPORT_lcert.md` had 18 prose lines over 120; I wrapped them on this branch.

## 8. Proposed findings row (status: certified up to float64)

`The profile of 1/χ of solution 2 at D 4 is certified on the same sets as the 23 other profiles, at most 1.0187 times the float one. With it L is enclosed for all 280 groups at ρ = 1e-7: largest 7.944e3 (group 261), 4 S² K₂ ε = 0.4983 (0.4669 at ρ = 3e-7) at S = 5.199e5, S not certified.`

## 9. Proposed issue comment

chicert on #1326 (branch wip/i1326-chicert, raw I1326-chicert-dh370). The profile of 1/χ is certified on the sets and
parts of the other profiles (ball arithmetic, float64 lines of `Shells.bound` with the proved margin): 1.0003 to 1.0187
times the float profile, so the factor 1.1 of the L note is replaced. L is enclosed for all 280 groups at ρ = 10⁻⁷.

| scenario | result |
|---|---|
| ρ = 10⁻⁷, 80 steps | largest L 7.944×10³, 4 S² K₂ ε = 0.4983 |
| ρ = 3×10⁻⁷, 80 steps | L 8.149×10³, 0.4669 |
| ρ = 3.162×10⁻⁶, 40 steps | 24 groups do not close, by r₂ < 2 rec on M |
| 1/χ profile times 3 / times 5 | closes (0.984) / fails (3.70) |

Still open: S and its rounding margin (5.76 against 0.36), step 7, Z₁, the K₂ terms listed in the note.

## 10. relations.csv

- R228 (existence of solution 2, D = 4): sharpened. F1 is no longer assumed; L on E_η_m is enclosed for 280 groups with
  the certified 1/χ, product 0.4983 (S not certified).
- No new row without an id.
