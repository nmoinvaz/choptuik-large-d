# Report, #1329: the series at the light cone and the count

## Verdict

Done as far as the task reaches. The cone series is derived, its convergence is *proved* by hand under three named
hypotheses (no explicit constants), and the count is a square system with Δ against the shift of τ left over. Existence,
invertibility and uniqueness do not follow, and Fredholm index 0 is *not shown*. The numbers for solution 1 at D = 4 are
*numerical evidence*: every bar is met except the smallest-singular-value forecast at the last H, and no singular matrix
is seen.

Branch `wip/i1329-coneside`, note `proof/A_series_cone.md`, script `proof/check_series_cone.py`, picture
`proof/series_cone.svg`. Raw: `I1329-coneside-dh170` in choptuik-large-d-raw2 (1f9ede8).

## Result

- Cone recursion in u = 1 − x with c(τ, 1) = 1: (k+1)c_{k+1} = k c_k − G_k and 2(k+1)a_{k+1} = 2k a_k − H_k. E3 at order
  k is ω p_k′ + κ_k p_k = …, with κ_k = (k+1)(1 − γ(θ)) − n/2 and γ = (n−1)(a₀² − 1) = c_x on the cone.
- Mean exponent ⟨κ_k⟩ = (k+1)(1 − ⟨γ⟩) − n/2. It vanishes for ⟨a²⟩ = 1 + (1 − n/(2(k+1)))/(n−1); never for n = 1.
  Solution 1 (D = 4): ⟨γ⟩ = 0.38614, k + 1 = 1.629, no resonance, γ in [0.2696, 0.5033] < 1.
- Convergence: *proved* (note 3) when γ < 1 on the real axis, ⟨κ_k⟩ ≠ 0 for every k, and m₀ is analytic in a strip. It
  breaks at γ ≥ 1 somewhere, at ⟨γ⟩ = 1, and at a resonance.
- Count: free p₁, c₀ (center) and m₀ (cone); matching of p, m, c on a middle circle; a agrees by the transport of M if
  ⟨A⟩ ≠ 0 there (*proved* with that hypothesis; ⟨A⟩ = 1.6407 on solution 1 at x = 0.4).

| Bar | Value | Met |
|---|---|---|
| series against state at x = 0.9, max(1e-8, state error 2.23e-10) | 2.35e-11 (0.8: 1.84e-10; 0.7: 2.56e-11) | yes |
| exponents, k = 0..40 (test) and 0..44 (state) | 0 | yes |
| constraint, test function, bar 1e-20 | 3.60e-63 | yes |
| constraint, state series | 7.40e-24 | yes |
| tangent against finite difference, bar 1e-4 | 1.6e-5 | yes |
| smallest singular value, forecast 1e-3 to 1e-1 | 4.75e-3 (H = 3) to 9.5e-4 (H = 15) | at H = 15 missed by 5% |
| radius by root test, forecast about 1 to 1.2 | about 0.8 in u (state), 0.12 (test function) | missed |

## Commits (branch wip/i1329-coneside)

- e4a39313f proof: read the prior work on the series at the light cone
- 208a57396 proof: build the series at the light cone from the crossing field
- a4777cd8e proof: compare the cone series with the stored state of D = 4
- a42a88bbd proof: add the center series and the matching map's linear part
- f88407b90 proof: check the cone series on a test function, add the state error bar
- af05c701f proof: derive the cone recursion and prove its convergence
- 2316d456b proof: add the count of the cone and center series, one picture
- 0886ff904 proof: add the numbers, controls and open points of the cone series
- c664beb8c proof: correct figures in the numbers section of the cone note

## Commands and exit codes

From the repository root (venv-1326s5). Logs are in `I1329-coneside-dh170/r10` and `r9`.

| Command | Exit | Decisive line |
|---|---|---|
| `check_series_cone.py test --csv=…` | 0 | max constraint 3.60e-63, E3 6.45e-63, precisions differ by 0.0 |
| `… test --mutate=exponent` / `constraint` / `clock` | 1, 1, 1 | FAIL: constraint, E3 residual, exponent used |
| `… sym` | 0 | x M_x − claim·M, simplified: 0 |
| `… sym --mutate=symbol` | 1 | residual n(−m−p)acp/(6x) |
| `… state --state=PATH …` | 0 | x = 0.9: 2.35e-11 1.61e-11 1.52e-12 2.42e-13 |
| `… state --mutate=exponent` / `constraint` / `clock` | 1, 1, 1 | FAIL at x = 0.9, p 7.93e-03 (exponent) |
| `… tangent --state=PATH` | 0 | at most 1.60e-5 |
| `… tangent --mutate=tangent` | 1 | 4.4e-2 and 2.9e-2 |
| `… iso --sector=sym …`, `--sector=all …` | 0, 0 | smallest 9.525e-4 (H = 15), 1.062e-3 (H = 14) |
| `… iso --mutate=exponent` / `constraint` / `clock` / `nofix` | 1, 1, 1, 1 | cone differs 3.5e-3, 1.4e-3, 9.4e-3; no phase condition |
| `plot_series_cone.py --check` | 0 | pass |
| `wrap_prose.py --since origin/main` | 0 | 0 of 401 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3383 links checked, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | pass |
| `check_csv_makers.py` | 0 | 1048 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |

The script uses gmpy2 mpfr, not 80-bit longdouble.

## Not done

- Fredholm index 0 between strip spaces: not shown. The solution maps lose strip width, and the singular values depend
  on the weight of the rows ((1+h) levels off near 7.4e-3, (1+h)² still falls from 0.146 to 0.032), so a single bounded
  inverse is not indicated.
- Explicit constants in the proof of the radius; existence, invertibility and uniqueness of the matching; other D and
  other solutions.
- Comparison of the exponent with RT_FORMULATION.md 17.5: the identification of its κ_i with γ and n/2 is not checked.
- The center series on this stored state agrees only to x of about 0.006 to 0.03, so the middle circle is reached by the
  linear transport of the state, not by the series. The center side's own radius was not tested.

## Wrong or to watch in the notes

- The state's series on 127 samples of θ fails the constraint (1.33 relative) by aliasing of 35 harmonics. The default
  is 383 samples now; the failing runs are kept in raw `r6` and `r7_VOID_N127`.
- No note was found to be wrong. The forecast radius (about 1 to 1.2) was wrong; the cone's root test gives about 0.8 in
  u.

## Proposed findings row

Numerical evidence: cone series of solution 1 (D = 4) matches the stored state to 2e-11 at x = 0.9; mean exponents
(k+1)(1−⟨γ⟩) − 1 equal the formula to 0, none vanishes; the matching map's smallest bordered singular value falls about
1/H (4.75e-3 to 9.5e-4, H = 3 to 15); Fredholm index 0 not shown (#1329, wip/i1329-coneside).

## Proposed issue comment

Cone side of #1329 is written in `proof/A_series_cone.md` (branch `wip/i1329-coneside`). The series at u = 1 − x has a
free crossing field m₀ and exponents ⟨κ_k⟩ = (k+1)(1 − ⟨γ⟩) − n/2; convergence is proved by majorants when γ < 1 and no
exponent vanishes (solution 1: ⟨γ⟩ = 0.386, no resonance). The count is p₁, c₀, m₀ against the mismatch of p, m, c, with
a following from the transport of the constraint, and Δ against the shift of τ left over: a square system. Existence,
invertibility and Fredholm index 0 are not shown.

| Scenario | Result |
|---|---|
| series against the stored state, x = 0.9 / 0.8 / 0.7 | 2.35e-11 / 1.84e-10 / 2.56e-11 |
| exponents, k = 0..44 against the formula | equal, none zero |
| smallest bordered singular value, H = 3 to 15 | 4.75e-3 to 9.5e-4 |
