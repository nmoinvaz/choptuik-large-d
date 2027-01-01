# k2rev: independent review of K₂ in the closing test

Started 2027-01-01 18:10 UTC, finished 18:55 UTC. Machine dh370-fedora. Branch `wip/i1326-k2rev`.

## 1. Verdict

1. No term of D²F is missing in §7's K₂. The hand derivation (a: D²Φ, b and c: the two mixed x–T terms, d: the T–T term
   J Df f) matches term by term. A toy flow against central differences confirms the formula to 2.75×10⁻¹⁰; five planted
   errors exit 1. *Checked symbolically.*
2. The step from the stored orbit to the Newton–Kantorovich ball does not matter: at r = 2 S ε the profiles rise by at most
   1.4×10⁻¹³ (280 groups) and 3.0×10⁻¹² (140) of their value, against the inflation of 10⁻⁶ under which b is enclosed. Margin
   7.0×10⁶ and 3.4×10⁵. The ℓ¹_η\* ⊂ sup_{E_η\*} inclusion goes the right way. *Numerical evidence* (float64 comparison
   flow, no rounding bounds).
3. The one open end is the output norm: L is measured on E_η\* and c_T needs it on E_η_m. Extrapolated: +7.0% (280) and
   +17.0% (140), which moves the product from 0.360 to 0.385 at 280 groups. *Numerical evidence*, and the argument that no
   more arises is *conditional* (not checked).
4. **The closing test at 280 groups passes with S in float64 (0.360) and fails with S plus the rounding margin of its sums
   (5.76).** S, ε and L are estimates; the margin of S alone breaks the test. At 140 groups the test fails (2.117).

## 2. Commits

| repository | hash | title |
|---|---|---|
| code, `wip/i1326-k2rev` | 62c663472 | solver/rt: add k2_review toy check of every term of D^2 F |
| | c8402fc0b | solver/rt: add k2_review tube, ball around the orbit against b |
| | 485dc5ec6 | solver/rt: add k2_review lout, lcarry and factors |
| | 7d0849eea | solver/rt: add S margin and 0.277 checks to k2_review factors |
| | ed9fa032a | notes: add the K2 review of the existence proof for solution 2 |
| raw2 | 41fb0129 | I1326-k2rev-dh370: logs of the review of K2 in the closing test |
| raw2 | 5c6fdcd7 | I1326-u2rev-dh370: rename a log without a colon in its name (the repair asked for) |

After the repair `git ls-files | grep -c '[:<>"|?*]'` gave 0 and `make_index.py` exited 0.

## 3. Commands (raw folder `I1326-k2rev-dh370/r4/`, from `r4.sh`)

| command | exit | decisive line |
|---|---|---|
| `toy` | 0 | worst D²F formula against central differences 2.75e-10 |
| `toy --mutate=dropc`, `dropd`, `signc`, `dropb`, `noj` | 1 each | FAIL: D2F formula against central differences |
| `tube --groups 140,280` | 0 | 280: r 3.913e-19, largest raise 1.436e-13, margin 6.97e6; 140: r 1.768e-18, raise 2.982e-12, margin 3.35e5 |
| `tube --mutate=bigball` | 1 | raise 1.26 |
| `tube --mutate=prof99` | 1 | L −12.4% against the csv |
| `factors` | 0 | 0.3603 (280), 2.1168 (140), 5.761 with S plus its margin, 0.2767 at S = 4.556e5 |
| `factors --mutate=bigS`, `noT`, `nomargin`, `no277` | 1 each | FAIL on the product, K₂ or the margin |
| `lout` | 0 | outward reading: L +49% at 6 steps, no closing at 12 and 24 steps; interpolated +0.41% and +0.50% |
| `lout --mutate=inward` | 1 | L not above the interpolated one |
| `lcarry --per 10,20`, 280 and 140 groups | 0 | L −4.96% and −12.85% (280); −4.63% and −15.62% (140); all close |
| `lcarry --group 274 --per 6,10,20,40,80` | 0 | 7.090e3, 6.243e3, 5.725e3, 5.495e3, 5.386e3 |
| `lcarry --mutate=once` | 1 | does not close |

Lints from the repo root: `wrap_prose.py --since origin/main` 0, `proof_status_lint.py` 0, `check_links.py` 0,
`make_doc_index.py check` 0 (after `write`), `check_csv_makers.py` 0; `solver/proof/check_la_sites.py` 0.

## 4. Forecast

Scored in the note (7). Right on the missing term (none), the factor list and the closing of S, ε and L as estimates. Wrong
on the size of L on E_η_m (1.07 and 1.17, forecast 1.2 to 5), on a gap in the ℓ¹ against sup norm (none) and at 140 groups on
the margin (3.4×10⁵, forecast at least 10⁶). Half right on the one hour: the run for the worst group is 7 min in ball
arithmetic, the code is 3 h.

## 5. What is not done

- No rigorous enclosure of L on E_η_m, nor of S; only the cost (7 min for group 274, about 32 CPU h for all 280 groups, 3 h of writing).
- The argument that L on the growing ellipse does not exceed L at ξ = 1 is not run.
- The D²N part of the change of x̄_tt over the ball has no bound (c_T² L r = 11.6 against X₂ = 2.29×10⁴, and X₂ may grow
  6.9×10⁷-fold).
- The continuation of the profiles by δT past the end of the last group is not stated in the note and is not bounded.
- The hand derivation came after I had read §7 and §7.2 in the review of b, so it is not blind.

## 6. Wrong or unclear in the notes

- The table in §7.2 quotes 3.62 (0.276) at 280 groups; the matrix run's S and ε give 0.360 (2.78). The 0.277 t5 named is
  reproduced at S = 4.556×10⁵, ε = 3.763×10⁻²⁵ (0.2767); the rounded S = 5.1×10⁵, ε = 3.0×10⁻²⁵ gives 0.2764. My first
  statement that the rounded pair gave 0.277 was wrong.
- A fixed-grid outward transport, read at the upper neighbor, is numerically diffusive: L grows with the step count and the
  ball stops closing. A rigorous run needs the carried grid of `cone_tail.run`.

## 7. Proposed findings row (status: numerical evidence)

`K₂ of the existence proof of solution 2 at D 4 has no missing term in D²F (toy flow, 5 planted errors) and the orbit-to-ball step is 7e6 (280 groups) and 3.4e5 (140) from mattering. L on the larger ellipse E_η_m extrapolates to +7% and +17%, so 4 S² K₂ ε is 0.385 at 280 groups. With S plus its rounding margin the product is 5.76: S, ε and L are estimates, and S's margin alone breaks the test.`

## 8. Proposed issue comment

K₂ review on #1326 (branch wip/i1326-k2rev, raw I1326-k2rev-dh370). No term of D²F is missing in §7 (toy flow, five planted
errors exit 1). Moving from the stored orbit to the ball changes the profiles by at most 1.4e-13 (280 groups) and 3.0e-12 (140)
against the 1e-6 inflation of b. L on E_η_m extrapolates to +7% and +17% (numerical evidence); the product 4 S² K₂ ε
goes 0.360 to 0.385 at 280 groups. With S plus the rounding margin of its sums the product is 5.76, so the test at 280 groups
stands on S in float64, and on L and ε as estimates. Not done: an enclosure of L (7 min for the worst group, 3 h to write) and of S.

## 9. relations.csv

- R228: confirmed (0.36 with b = 1.54e4, 5.76 with the rounding margin of S; quoted 5.8). Sharpened: L on the larger ellipse
  extrapolates to +7.0% at 280 groups (product 0.385) and +17.0% at 140 groups (2.455), not enclosed.
- New rows (columns as in the file, no id):
  - Structure of the problem, "K₂ of the existence proof of solution 2", "terms of D²F of the map (x, T) → flow defect",
    "None is missing in the note's K₂: two mixed x–T terms and the T–T term are all there.", condition, checked symbolically,
    "solution 2, D 4", "toy flow against central differences, 2.75e-10, five planted errors fail", notes/SECOND_EXISTENCE_K2_review.md.
  - Structure of the problem, "Lipschitz constant on the ball of the Newton–Kantorovich step", "orbit profiles of the flow",
    "At r = 2 S ε the profiles rise by at most 1.4e-13 (280 groups) and 3.0e-12 (140) of their value, against the 1e-6 inflation
    under which b is enclosed.", condition, numerical evidence, "solution 2, D 4, float64 flow", "margin 7.0e6 and 3.4e5",
    notes/SECOND_EXISTENCE_K2_review.md.
