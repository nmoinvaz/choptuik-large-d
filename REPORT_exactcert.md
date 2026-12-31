# Report, #1335: existence proof of solution 1 by the cone route

## Verdict

Nothing about the orbit of D 4 or D 3.46 is certified. The closing test of the cone route passes as *numerical evidence* at D 4 (4 S² K₂ ε = 5.3e-5) and at D 3.46 (0.142) with the measured constants S and K₂ of notes/EXISTENCE_LOW_D.md, and fails by 1e9 and 1e11 with Hernanz's. The measured constants are float64 numbers, not bounds, and the majorant of §6.3 cannot supply certified ones (growth e^28 per window), so the test is not a proof.

What was done, with the code that ran: a candidate orbit at (352, 54, 256 bits) from the Newton-converged state (max|R| 6.9e-28 at D 4, 3.9e-27 at D 3.46) with every node residual enclosed in arb; the linear pass in float64 with an entrywise rounding bound on the 70 windows (D 4: μ₁ = 100.15346556, inside [100.1487, 100.1582]; D 3.46: 219.68008547); T and Δ at D 4 inside the published intervals. Stage 6 (the distance in a norm of a and three x-derivatives on 0.30 ≤ x ≤ 0.46) is **not done**: only Cauchy bounds on the cone data exist (D 3.46: 3.2e-7 at j = 0, 5.6e-1 at j = 3, from the measured constants).

Branch `wip/i1335-exactcert`, tip before the report commit: `59fd8b282`.

## Numbers (each from a file a script wrote)

| Quantity | D 4 | D 3.46 |
|---|---|---|
| Candidate level and max\|R\| | (352, 54, 256), 6.9e-28 | (352, 54, 256), 3.9e-27 (groups 10 to 19: (416, 64, 256), 2.6e-27 at most) |
| T | 1.05750456563746331380831011360608324270 | 1.06732218107779263468945642662544804056 |
| Δ | 3.445452402227821349971511945556315283290 (published interval: inside; `hp/data` row differs by 3.07e-26, its err 1.1e-22) | not computed |
| μ₁ of J U (linear pass) | 100.15346556 | 219.68008547 |
| cond M, max\|I − A M\| | 1.702e4, 1.724e-13 | 8.689e4, 2.648e-12 |
| ε of the closing test | 1.735e-13 | 3.06e-11 |
| 4 S² K₂ ε, measured S K₂ (3.2e3, 7.5) and (5.26e3, 42.0) | 5.3e-5, passes | 0.142, passes |
| 4 S² K₂ ε, Hernanz's S K₂ (7.84e5, 2.5e9) | 1.07e9, fails | 1.9e11, fails |
| r = 2 S ε (measured constants) | 1.1e-9 | 3.2e-7 |

The ± of each is stated in `proof/EXISTENCE_CONE.md` §6.4 and §6.5: the window residuals are arb enclosures; the linear pass is float64 with a rounding bound, its interpolation of B in time is estimated; S and K₂ are measured; Cauchy distances are exact. A miss against the published T, Δ, μ₁ would have been a defect: none.

At D 3.46 the test failed first: at (288, 44) by 7e7 and at (352, 54) by 8.2e2, because windows 20 to 39 have window residuals up to 1e-1 and 1e-6. The groups 10 to 19 were passed again at (416, 64, 256) (window 32: 1.1e-6 → 2.4e-12), and the merge passes. The merge mixes two degrees in the same weighted space.

## Commits (wip/i1335-exactcert)

Stages 1 to 3, as in the earlier report (`fa542092c` to `b8d4fa2fe`), then:

| Commit | Title |
|---|---|
| 618beb0ad … 835228856 | proof: parallel orbit driver; float64 linear pass; tangent map in Chebyshev space; window propagator |
| d55242c6d, fc736ccdf | proof: majorant step and its FAIL line; description of the linear pass |
| 4afb9f3d1, 7a1442b2e | proof: stored residuals for the orbit run; the chord's monodromies at the state |
| acb8fba2e, ae49a8749, 03397580d | proof: delta command; closing test; bound table statuses |
| f008bc964, a6161702a, 47ed90009 | proof: right end of the interval; D 4 candidate, linear pass, closing numbers; D 4 controls and commands |
| 76c2710a2, b5ee5815d | proof: measured S and K2 in the closing test; exemptions of the float64 files |
| 0351af3a5 | proof: pass over chosen groups at a higher degree and merge them |
| ad5c98eed, 371ffe30d, 59fd8b282 | proof: D 3.46 results in the note; its controls and commands; list-valued `--R2` and `--win2` |

Raw folder `I1335-exactcert-dh610` of choptuik-large-d-raw2, pushed at `54d331ba`; `r2/` has the logs, states and JSON. Omitted (its README says so): the window files (win_*.pkl, 330 to 490 MB a set) and the per-window linear-pass files.

## Commands, exit codes, decisive lines

| Command (from `solver/proof` unless noted) | Exit | Decisive line |
|---|---|---|
| `cone_cert_orbit.py run` D 4 levels L1 to L7 | 0 | max\|R\| 3.3e-9 → 6.9e-28; L7 pass 20726 s |
| `cone_cert_orbit.py delta --dir=win_D4d` | 0 | T, Δ inside the published intervals |
| `cone_cert_orbit.py delta --mutate=nointegral` | 1 | FAIL delta |
| `cone_cert_orbit.py run --mutate=nojump` (96, 14, 192) | 1 | max\|R\| 8.555 → 3.629e3, did not fall by 10 |
| `cone_cert_orbit.py run --mutate=nochord` | 1 | 3.301e-9 → 3.804e-9 |
| `cone_cert_linear.py blas` | 0 | worst 9.39 u\|A\|\|B\| against 200 |
| `cone_cert_linear.py blas --mutate=nogamma` | 1 | FAIL against an exact product |
| `cone_cert_linear.py closing --mutate=nophase` | 1 | FAIL singular |
| `cone_cert_linear.py closing` D 4 (win_D4c, win_D4d) | 0 | μ₁ 100.15346556 on both |
| `cone_cert_linear.py closing` D 3.46 (win_D346b) | 0 | μ₁ 219.68008547 |
| `cone_cert_close.py` D 4 (`close_D4d.json`) | see `r2/lin/closing_D4d.log` | 4 S² K₂ ε = 5.3e-5 measured (passes), 1.07e9 Hernanz's (fails) |
| `cone_cert_close.py --mutate=eps1e-6` D 4 and D 3.46 | 1 | FAIL close |
| `cone_cert_close.py` D 3.46 on (352, 54) unmerged | 1 | 4 S² K₂ ε = 8.165e2 |
| `cone_cert_close.py ... --R2 --win2` D 3.46 merged | 0 | 4 S² K₂ ε = 1.424e-1 (passes); same bits as the ad hoc merge |
| `check_la_sites.py`, `--selftest` | 0, 0 | 0 left, 0 stale; SELFTEST PASS |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py` | 0 each | pass; 3449 links, 0 broken; 1100 CSVs |
| `wrap_prose.py --since origin/main` | 1 | only `AGENTS.md` (1 line) and `REPORT_exact4.md` (7 lines), both pre-existing on the base |

## Not done

1. No certified S or K₂ (B7 to B9 of §6.3 give growth e^28 per window). The B9 insertion of the division by s is not written out (note §8, item 1), so everything at D 3.46 through B9 is *conditional* on it.
2. Stage 6: the map from cone data to a(x) and its three x-derivatives on 0.30 ≤ x ≤ 0.46, and the distance to the stored solution. The Cauchy bound r = 3.2e-7 (D 3.46) is above the 4e-11 the ring proof needs, and is a bound only if the measured S is.
3. The interpolation of B in time of the linear pass is estimated, not bounded (max D 3.7e-8 at D 4, 3.0e-7 at D 3.46).
4. No further chord step at (352, 54): D 4 node residual 1.7e-14 (weighted) is 1e9 above what Hernanz's constants need. A step would cut it but cannot make the test pass without certified constants.
5. D 3.46 Δ and the check against `hp/data` at D 3.46; the candidate's distance to an orbit in any norm (the closing test would give it only with certified S and K₂).

## Wrong or odd in the notes and files

1. `REPORT_exact4.md` and `AGENTS.md` have prose lines over 120 characters on this branch's base (pre-existing).
2. Forecasts missed by 0.4 to 2.5×: D 3.46 (288, 44) pass 5.6 h predicted, 2.3 h measured; with windows 2 h and 1.2 h; D 4 (352, 54) pass 2.5 to 3.5 h and 5.8 h; D 3.46 linear pass 45 and 64 min (forecast.md has the table). Peak memory was not logged for the second part; one `ps` showed 1.15 GB for a worker.
3. The chord Jacobian must be taken at the state being corrected (`jacst`): at an earlier orbit's monodromy the step stalled at a 3 to 4× cut, which the floor rule read as a floor.
4. The window residual, not the node residual, sets the degree needed at D 3.46: windows 24 to 33 at (352, 54) are 1e-8 to 1e-6, windows past 44 are below 1e-13. The middle of the half period needed (416, 64).
5. First raw push lost a ref-lock race and was finished by hand; `pushraw.sh` was rerun with a README addendum.

## Proposed findings row

`F511 (numerical evidence, not certified): cone route closing test passes with measured S K2 at D 4 (5.3e-5) and D 3.46 (0.142) at (352, 54), (416, 64) for windows 20 to 39 at D 3.46; fails 1e9 and 1e11 with Hernanz's constants; window residual, not node residual, sets the degree at D 3.46. S, K2 certified bound still missing.`

## Proposed issue comment

#1335, second part, on `wip/i1335-exactcert` (tip `59fd8b282`, note proof/EXISTENCE_CONE.md §6.4, §6.5): the candidate orbit of D 4 (T, Δ, μ₁ inside the published intervals) and of D 3.46 (T = 1.06732218107779263468945642662544804056, μ₁ = 219.68008547) is built at (352, 54, 256) with arb node residuals, the linear pass runs in float64 with a rounding bound (about 1 h for 70 windows). The closing test passes as numerical evidence with the measured S and K₂ (D 4: 5.3e-5; D 3.46: 0.142, after groups 10 to 19 were passed again at (416, 64)) and fails with Hernanz's constants. Nothing is certified: S and K₂ are measured, the B9 division by s at k < 2 is not written out, and stage 6 (the distance to the stored solution on 0.30 ≤ x ≤ 0.46) is not done.
