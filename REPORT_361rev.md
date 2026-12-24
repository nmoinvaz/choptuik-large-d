# Review of proof/A_all.md (#361): report

## Verdict

I could not break the certificate. Every bound of A_all.md section 3 is right, and no probed column or second derivative
exceeds its bound. A third parameter set closes, its Δ overlaps the others, and the controls fail. No number changes.

Before the result is relied on:

- Lemma 1 and Lemma 2 each need a short added step (text in proof/A_all_review.md, "Proposed text").
- nk_cert.py has four defects that are latent in the runs checked (findings 1 to 4, with diffs).
- Rows 2 and 3 of section 5 cannot be run as written: CENTER.json is not in the repository (finding 5).
- *Certified* still depends on the second implementation, which I did not see or contact.

## Commits

Branch wip/i361-nk-review, on top of origin/wip/i361-convergent. The commit after these adds this file only.

```
0d7875bb proof: start the review of A_all.md with the lemma verdicts
26902a5e proof: add a probe of the all-harmonics column bounds
c9a00487 proof: add the code table to the review of A_all.md
41f46151 proof: propose text for the two gaps in the lemmas of A_all.md
b8fc9e08 proof: check the residual the probe compares against
bb6d8c12 proof: number the findings of the review of A_all.md
733e2117 proof: add the review's rerun and probe tables
b432120b proof: record the review's reruns of the certificate
7407b1db proof: keep commas out of the probe's table
6f773228 proof: give the verdict and the probes of the review of A_all.md
34fc5c69 proof: state the slack of the two loose bounds correctly
a3fde5f6 proof: record the probe table and the box check of the review
d36af8b4 proof: add the box and stale checks to the probe
d351c7b2 proof: wrap the review of A_all.md and regenerate the doc index
c7b9c4a2 proof: round two of the review's radii outward
```

## Commands

From solver/inner_conv, python /Users/nathan/Source/venv-1128m/bin/python. The exact command lines of the reruns are in
data/nk_review_runs.csv; those of the probes are in nk_probe.py's docstring and in out-361rev/probe.sh.

| command | exit | decisive line |
|---|---|---|
| form_check.py | 0 | Y, Z, E: old - new = 0 |
| form_check.py --mutate=weight | 1 | fails: Y |
| form_check.py --mutate=metric | 1 | fails: Y, Z, E |
| form_check.py --mutate=slope | 1 | fails: E |
| nk_cert.py, run third | 0 | CLOSES: J 56 M 29 rho 39/1024: one solution within 7.3e-12 of the centre; Delta = [1.64389374513 +/- 7.78e-12] |
| nk_cert.py, run square | 1 | DOES NOT CLOSE: J 56 M 29 rho 39/1024: one solution within 3.7e+03 of the centre; Delta = nan |
| nk_cert.py, run shift | 1 | DOES NOT CLOSE: J 56 M 29 rho 39/1024: one solution within 7.0e-03 of the centre; Delta = [1.64 +/- 6.89e-3] |
| nk_cert.py, run inverse | 1 | DOES NOT CLOSE: J 56 M 29 rho 39/1024: one solution within 1.1e-08 of the centre; Delta = [1.64389375 +/- 9.77e-9] |
| nk_cert.py, run row2 | 0 | CLOSES: J 50 M 27 rho 41/1024: one solution within 6.5e-11 of the centre; Delta = [1.6438937451 +/- 5.32e-11] |
| nk_cert.py, run row3 | 0 | CLOSES: J 60 M 31 rho 23/512: one solution within 7.8e-09 of the centre; Delta = [1.64389375 +/- 8.25e-9] |
| nk_cert.py, run row1 | 0 | CLOSES: J 80 M 45 rho 37/1024: one solution within 2.6e-11 of the centre; Delta = [1.6438937451 +/- 3.64e-11] |
| nk_probe.py, run p41 | 0 | PASSES: nothing above its bound |
| nk_probe.py, run p39 | 0 | PASSES: nothing above its bound |
| nk_probe.py, run half | 1 | FAILS: column of w, block |
| nk_probe.py, run swap | 1 | FAILS: block |
| nk_probe.py, run dropie | 1 | FAILS: block |
| nk_probe.py, run fd_dropie | 1 | FAILS: derivative F' e(0,1), derivative F' e(3,-5), derivative F'' e(1,3) w |
| nk_probe.py, run fd_i2 | 1 | FAILS: derivative F'' e(0,1) e(0,1), derivative F'' e(0,1) e(2,-3) |
| nk_probe.py, run box | 0 | PASSES: nothing above its bound |
| nk_probe.py, run box_small | 1 | FAILS: box at j 0, mu 1, box at j 50, mu 1, box at j 51, mu 1, box at j 41, mu -33, box at j 51, mu 87, box at j 52, mu 1 |
| nk_probe.py, run stale | 1 | FAILS: R is the residual of an earlier center |
| nk_probe.py --collect | 0 | 8 balls, 0 pairs that do not overlap |
| nk_probe.py --collect --mutate=apart | 1 | 7 pairs do not overlap |
| wrap_prose.py --since origin/wip/i361-convergent | 0 | 0 of 197 files gained prose lines over 120 since origin/wip/i361-convergent |
| proof_status_lint.py | 0 | proof_status_lint: 0 lines listed, 52 results in the reference |
| check_links.py | 0 | 1843 links checked, 0 broken (40 in quoted proposal text, also resolved from the root); 0 split table rows |
| make_doc_index.py check | 0 | check: pass |
| check_csv_makers.py | 0 | 318 tracked CSVs: 263 named by a script, 66 covered by the registry (12 by both), 45 registry rows |
| solver/proof/check_la_sites.py | 0 | check_la_sites: 386 files (358 under solver/proof, 28 outside it), 3005 sites, 3005 exempt |
| make_doc_index.py write | 0 | added one row to SOFTWARE.md and one to notes/README.md |

## Not done

- The probe samples columns; it does not cover all of them. It takes the second derivative at the center only.
- That the D = ∞ limit of the field equations is the system of conv.py is not checked.
- One machine and one build (python-flint 0.9.0, FLINT 3.6.0, numpy 2.5.4, Apple Accelerate).
- No raw-data folder: the logs are in /Users/nathan/Source/out-361rev, as the task said. They are not in
  choptuik-large-d-raw.
- No 80-bit long double is used.

## Wrong or out of date in the notes

- A_all.md section 5, rows 2 and 3 name CENTER.json, which no listed command makes.
- Rows 2 and 3 rerun from my center give smaller R and r than printed (R 1.11e-11 against 1.18e-11, r 6.46e-11 against
  6.90e-11; R 1.02e-9 against 1.03e-9, r 7.84e-9 against 7.88e-9). Z and C agree, and Δ overlaps.
- SOFTWARE.md and notes/README.md on wip/i361-convergent lacked the rows for solver/inner_conv and
  CONVERGENT_SERIES.md. `make_doc_index.py write` added them here (commit "wrap the review ...").
- The review carries no header saying how it was produced. Add one if the proof notes require it.

## What went wrong on the way

A `kill` of my own probe run failed (zsh passed two PIDs as one word), and a second run started beside it. For under a
minute the two runs shared output files and could use twice the 6-thread budget. I stopped both and started once. The table
is from that clean run; its 18 column-class ratios equal those of the first full run (out-361rev/probe_repeat.log).

## Proposed findings row

Review of the D = ∞ all-harmonics certificate (#361): no bound of A_all.md section 3 is exceeded in 260 probed columns and 101 second derivatives at each of two parameter sets; a third set closes and Δ overlaps. Lemmas 1 and 2 need short added steps; nk_cert.py has four latent defects. Certified only once those steps and a second implementation are in; the probe is numerical evidence.

## Proposed issue comment

> The independent review could not break the D = ∞ all-harmonics certificate: no probed bound is exceeded, a third
> parameter set closes and Δ overlaps. Lemmas 1 and 2 each need a short added step, and nk_cert.py has four latent
> defects. Review: proof/A_all_review.md on wip/i361-nk-review.
>
> | criterion | verdict | number |
> |---|---|---|
> | lemmas re-derived before the code | done | all right; Lemmas 1 and 2 not proved as written |
> | code against the lemmas | upper bounds, up to rounding margins, except finding 1 | 0 such balls in the runs probed |
> | at least 200 columns, none above its bound | pass | 260 per set, two sets, largest ratio 0.99993 |
> | second derivatives against C | pass | 101 pairs per set, largest ratio 1.3e-4 |
> | controls of the probe fail | pass | dropped I_e, halved bound, swapped rows: exit 1 |
> | third (rho, J, M, M2) and three controls | pass | closes, r 7.3e-12; controls exit 1 |
> | enclosures of Δ overlap | pass | 8 balls, 0 pairs apart |

## Recommended tasks

- **Fix the four defects of nk_cert.py.** Why: the statement "upper bound" should hold by construction. Accept: rows 1 to
  3 give the same Z and C; a planted ball holding 0 is multiplied, and the unfixed guard fails that test;
  `nk_probe.py --only=stale` with `--its=1` exits 0. Depends on: this review merged.
- **Add the two lemma steps and the phase component to A_all.md, and give the command that makes CENTER.json.** Why: the
  proof is incomplete and two commands cannot be run. Accept: every command of section 5 runs from a fresh clone.
