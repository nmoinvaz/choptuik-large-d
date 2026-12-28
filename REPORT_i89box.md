# #89 report (dh610, branch wip/i89-far-box)

## Verdict
Steps 0 to 4 done. The tools exist and the box test closes in float64 at D 147.5 to 152.5 (K 5, 6, 7; margin 21.3, 58.9,
40.0; K 4 and the controls fail). The own FFT (no Assumption T) adds 0.0206 to a and b_N from logged norms (0.0312 a
priori, extrapolated; bar 0.05). Step 5 (one full-size node at D 100, timed) is NOT done: t5 never wrote that dh610 is
free, and t5's hc address was unreachable from 17:35 UTC. The 41-node forecast is therefore not made. No claim about D
100 to 175 is certified.

## Commits (wip/i89-far-box, tip is the last before the report commit)
18d08e7a6 far_box_close: closing test; 58c02a7b2 own-transform rows and section 4; 293f50cbc, 409a133a3 section 4.7 and
wrapping; earlier: 5151fa546 .. 1e3d2ec06 (far_box_bn, far_box_fft, far_box_once, far_box_rate, proof/A_far_box.md
sections 1 to 3).

## Commands (exit code, decisive line)
| command | rc | line |
|---|---|---|
| far_box_close.py check | 0 | 13 ok lines, the D 100 constants give margin 32.785 against the certificate's 32.798 |
| far_box_close.py check --mutate=norm / nob / nod / noc / nofactor / nofz | 1 each | step4/mut_rc.txt |
| far_box_close.py box (acceptance, 24 min, 1 process) | 0 | closes for K = [5, 6, 7] |
| far_box_close.py box --mutate=inverse0 | 1 | closes for K = [] (failed test) |
| far_box_close.py box --mutate=center | 1 | closes for K = [] (failed test, margin 2e-20) |
| far_box_close.py box --mutate=nofactor | 1 | planted checks of the lemmas failed (before any solve) |
| far_box_fft.py check (own transform) | 0 | own vs exact DFT at 4 sizes; mutations twist, nobound, nopad, nokernel each 1 (step2b/mut_rc.txt) |
| far_box_fft.py piece, own transform (862 s) | 0 | adds 0.0206 to a and b_N, e_col max 1.39e-12 |
| far_box_once.py check, mutations e, omega, norm, fields, tables, d2flip | 0; each 1 | step3/rc.txt |
| wrap_prose.py --since origin/main; proof_status_lint.py; check_links.py; make_doc_index.py check; check_la_sites.py; check_csv_makers.py | 0 | all pass; make_doc_index.py write run |

## Numbers
| K | Z | lambda | R | margin |
|---|---|---|---|---|
| 4 | 0.8560 | 2.72 | 3.58e-12 | 0.012 (no) |
| 5 | 0.8045 | 1.98 | 3.23e-15 | 21.3 |
| 6 | 0.8122 | 2.09 | 1.02e-15 | 58.9 |
| 7 | 0.8234 | 2.25 | 1.24e-15 | 40.0 |

Forecasts scored in out-i89box/forecast.md: all met, except the two mutation runs (11 min against 24: two jobs, faster
nodes).

## Not done
- Step 5 (above).
- Light cone numbers for the box (sup of e|c|_1^2 and the |Delta c|_1 rows); section 4.5 gives the route.
- R_NODE, R_REST at D 150 are the D 100 certified values (assumption); the corner b_Q, D2, d_H, K Z2 are node maxima in
  float64, not balls; H_g (ellipse bound with continued coefficients) is a hypothesis; held-out points not run.
- Higham Lemma 3.1 / Thm 24.2 (publisher page HTTP 403) and Ehlich-Zeller 1964 are unverified.
- wip/i89-boxrev (independent review) was not read.
- Raw folder I89-farbox-dh610 pushed to the second raw repo (87b5a2f); not re-pushed after the final report.

## Wrong in the notes
Nothing found. Note for the join: it picks lambda on a grid, so my test's margin (32.785) differs from the stored 32.798
by 0.04%.

## Proposed findings row
(*numerical evidence*) The box test of #89 closes at D 147.5 to 152.5 with 13 nodes: K 5 margin 21.3, K 6 58.9, K 7
40.0, K 4 0.012. R is set by node defects (assumed at the D 100 values) and a continued Chebyshev tail (hypothesis H_g).
Own FFT adds 0.0206 (logged norms). Not certified.

## Proposed issue comment
Steps 0 to 4 of #89 are on wip/i89-far-box (tip below). far_box_close.py applies Lemma 2 in the weighted max norm with
the box lemma for R; at D 147.5 to 152.5 it closes for K 5 to 7 (float64, numerical evidence), and its controls
inverse0, center and nofactor exit 1. The own FFT adds 0.0206 to a and b_N from logged norms. Open: step 5 timing at D
100, the light cone sup, balls for the corner values, H_g.
