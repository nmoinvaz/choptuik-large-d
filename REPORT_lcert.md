# lcert: an enclosure of L on the output ellipse for the existence proof of solution 2

Started 2027-01-01 18:53 UTC, finished 2027-01-01 19:40 UTC. Machine dh370-fedora. Branch `wip/i1326-lcert`.

## 1. Verdict

1. **The tube test closes on all 280 groups with the certified profiles, at ρ = 10⁻⁷, and gives L = 7.970×10³ at most
   (group 261, 80 steps per part).** L is on E_η_m: the flow carries the ellipse from η\* = 0.215 to η_m = η\* +
   6.637×10⁻⁴, and its output is measured there. 4 S² K₂ ε = 0.4999 at S = 5.199×10⁵ (0.5771 at 10 steps). S may grow to
   7.353×10⁵, or L to 1.594×10⁴ (2.0 times). *Certified* up to the float64 margin, and *conditional* on F1 (below).
2. The enclosure is 1.213 times the largest L of the float run (6.569×10³) and 13.4% above the extrapolation of
   the review of K₂ (7.028×10³). It is below the stop line of 2 times the float value.
3. **With the certified profiles the float run's ρ = 3.162×10⁻⁶ does not close**: 47 of 280 groups fail at 40 steps
   (0–17 and 251–279); group 274 has r₂/(2 rec) = 1.377 at 10 steps. The test needs only ρ ≥ 2Sε = 3.9×10⁻¹⁹, so ρ was
   lowered to 10⁻⁷ (10⁻⁶ also closes, product 0.605). The cost is the term 2L/ρ, 13% of K₂.
4. **F1 is not certified.** sup|1/χ| is not among the 23 certified profiles. The program takes 1.1 × the float profile
   of `cone_majorant`. The test closes for factors up to at least 3 and fails at 5; dropping the term lowers L by 1.5 to
   1.7%.
5. 140 groups do not close (product 5.031, L 7.144×10⁴).
6. Three planted errors (a profile 1% too small, the smaller output ellipse, one Volterra link with the wrong sign) and
   two more (`once`, `swap` in the selftest) exit 1; the correct runs exit 0.
7. Not covered: S is not enclosed (S plus its rounding margin makes the product about 16 times larger, review of K₂), no
   second implementation of the flow, rounding is float64 with UP = 1 + 10⁻⁹, not balls.

## 2. Commits

| repository | hash | title |
|---|---|---|
| code, `wip/i1326-lcert` | 5b7c5da41 | solver/rt: add l_cert, enclosure of L on a carried grid, inputs check |
| | fd55cf9ba | solver/rt: l_cert rho parameter, ellipse claim check, file digests |
| | c53d1963c | solver/rt: add l_cert selftest against cone_ball, S and L limits in table (title is 73 characters, one over the limit; pushed before I counted, not amended) |
| | 021c7f84a | solver/rt: l_cert table prints the terms of K2 |
| | dffa28d53 | solver/rt: l_cert inputs prints the certified over float profile ratios |
| | e40f5a43d | notes: add the enclosure of L for the existence proof of solution 2 |
| raw2 | 32aa6893 | I1326-lcert-dh370: runs of l_cert, the enclosure of L of solution 2 at D 4 |
| raw2 | 2d35b736 | I1326-lcert-dh370: rename a log without a colon in its name (my slip: `inputs_prof99:Z.log` was pushed in 32aa6893) |

After the repair `git ls-files | grep -c '[:<>"|?*]'` gave 0 in raw2. The runs of 10, 20, 40 and 80 steps, 140 groups
and the ρ variants used the code of fd55cf9ba; the controls used the tip. Later commits add `selftest`, printouts and
the note.

## 3. Commands (raw folder `I1326-lcert-dh370/r4/`)

| command | exit | decisive line |
|---|---|---|
| `inputs --parts all` | 0 | 560 parts x 14 links: recorded / computed − 1 = 1.0000e-09 for all; certified / float from 1.000631 to 105.07 |
| `inputs --mutate=prof99` (also `prof99:Z`, `prof99:bh`) | 1 each | a certified profile lies below the float orbit's; links 1e-6 to 1e-4 off the records |
| `inputs --mutate=volsign` | 1 | a Volterra link has a negative source or coefficient |
| `run --mutate=smallell` | 1 | the output is on the ellipse of eta 0.215000, the closing test needs 0.215664 |
| `run --mutate=volsign`, `run --mutate=once` | 1 each | 3 of 3 groups do not close |
| `run --group 274,20,100` | 0 | PASS |
| `selftest`, `selftest --mutate=swap` | 0, 1 | 6.66e-16 against cone_ball; 9.16e3 |
| `run --all --procs 6` at 10, 20, 40, 80 steps | 0 | largest L 9.201e3, 8.458e3, 8.127e3, 7.970e3, all group 261; product 0.5771, 0.5305, 0.5097, 0.4999 |
| `run --all --per 40 --ics 2.5` (10 steps) | 0 | L 1.112e4, product 0.6974 |
| `run --all --rho 1e-6` | 0 | L 1.092e4, product 0.6049 |
| `run --all --groups 140` | 0 (run), product 5.031 | largest L 7.144e4 (group 130) |
| `run --all --per 40 --rho 3.162e-6` | 1 | 47 groups do not close |

Lints from the worktree root: `wrap_prose.py --since origin/main` 0, `proof_status_lint.py` 0, `check_links.py` 0,
`make_doc_index.py check` 0 (after `write`), `check_csv_makers.py` 0; `solver/proof/check_la_sites.py` 0.
Time: 0.27 s per group at 10 steps, 19.5 s at 80 steps (16 min for 280 groups on 6 processes).

## 4. Forecast

Scored in section 7 of the note. Right on r₂/(2 rec) (0.52), the planted errors, 140 groups not closing and the
step-count trend. Wrong on: the worst group (261, not 274), L of group 274 (7.85×10³, not 6.3×10³), the closing at the
float run's ρ, the product (0.50, not 0.36) and the time (cost is quadratic in the steps).

## 5. What is not done

- F1 (sup|1/χ|) is not certified; it needs a profile bound from the run that made the 23 profiles.
- No second implementation of the carried-grid flow, the enclosure iteration and the raise.
- Rounding is float64 with upward factor, not balls; the bound 3.04×10⁻¹¹ is for the chain u2, not for the chain of
  differences.
- S, ε, c_D, c_conv, b and X₂ are taken from the notes; S is not enclosed.
- The D²N part and the continuation by δT (review of K₂) are not covered.
- ρ is not optimized (two values); 140 groups do not close.

## 6. Wrong or unclear in the notes

- Section 5 of the proof steps gives ρ = 3.2×10⁻⁶ with L = 6.6×10³ at 280 groups; with the certified profiles that ρ
  does not close. `data/exist2_ball.csv` is from float profiles.
- `cone_ball.raise_by` estimates sup|1/χ| from ratios of profiles (heuristic; 1 where Ψβ = 0).
- The review of K₂ and its note are still not in origin/main; the note here cites them by branch.

## 7. Proposed findings row (status: certified up to float64, conditional on F1)

`L of the derivative of the flow on the ball of the existence proof of solution 2 at D 4 is enclosed on E_η_m for all 280 groups with the certified
profiles: largest 7.970e3 (group 261), 4 S² K₂ ε = 0.4999 at S = 5.199e5, at ρ = 1e-7. The float run's ρ = 3.162e-6 does not close with them (47 groups). Conditional on F1, the bound of sup|1/χ| (1.1 × float), which closes up to factor 3. 140 groups: 5.03.`

## 8. Proposed issue comment

lcert on #1326 (branch wip/i1326-lcert, raw I1326-lcert-dh370). L is enclosed on the output ellipse E_η_m for all 280
groups with the certified profiles, in float64 with upward rounding on the carried grid of `cone_tail`: largest L
7.970×10³ (group 261, 80 steps), 1.2 times the float run; 4 S² K₂ ε = 0.4999 at S = 5.199×10⁵. The ball radius had to
drop from 3.162×10⁻⁶ to 10⁻⁷ (the certified profiles are up to 105 times the float ones, and at the old ρ 47 groups do
not close). Conditional on a bound of sup|1/χ| that is not certified (1.1 × the float profile; closes up to 3 ×). 140
groups: 5.03, no closing. Planted errors exit 1. Not done: F1 certified, a second implementation, ball arithmetic, S
enclosed.

## 9. relations.csv

- R228: sharpened. With the certified profiles the closing product is 0.4999 at S = 5.199×10⁵ (0.36 with float L; 0.385
  with L extrapolated to E_η_m in the review of K₂); with S plus its rounding margin it is about 16 times larger, so the
  margin of S alone still breaks it.
- New rows (columns as in the file, no id):
  - Structure of the problem, "L of the derivative of the flow map on the ball", "output ellipse E_η_m of the group",
    "Enclosed for all 280 groups with the certified profiles: largest 7.970e3 (group 261), at ρ = 1e-7; the float run's
    ρ = 3.162e-6 does not close (47 groups).", condition, certified (conditional on F1), "solution 2, D 4, 280 groups",
    "planted errors exit 1; 1.2 times the float run", notes/SECOND_EXISTENCE_L.md.
  - Structure of the problem, "sup|1/χ| on the sets ξE_η_a", "closing of the tube test", "Not among the 23 certified
    profiles; taken as 1.1 × the float profile; the test closes up to 3 × and fails at 5.", condition, numerical
    evidence, "solution 2, D 4", "margin 2.7", notes/SECOND_EXISTENCE_L.md.
  - Structure of the problem, "closing test at 140 groups", "L enclosed with the certified profiles", "Product 5.03;
    does not close.", condition, certified (float64), "solution 2, D 4, 140 groups", "L 7.14e4",
    notes/SECOND_EXISTENCE_L.md.
