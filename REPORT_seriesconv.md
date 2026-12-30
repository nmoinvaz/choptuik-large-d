# #1329: does the series solution at finite D converge?

## Verdict

Yes for data analytic and bounded in a strip: a hand proof by majorant sequences gives absolute and uniform convergence
for |X| < ρ₀²/K (X = e^{−2τ} s), with K = O(1/e). Numbers at e from 1/2 to 1/50 agree: the observed radius is 5.6·10⁴
to 8.3·10⁵ times the proved one. The proof is not independently reviewed. Regularity at the center and the e = 0 case
are not shown. No stored solution at a real finite D was tried.

## Commits (branch wip/i1329-seriesconv)

| Commit | What |
|---|---|
| 6f1161fa2 | check_series_convergence.py: recursion, majorant |
| 117da6583 | Lean: convolution lemma, quadratic majorant, Axioms and MustFail files |
| d5db3ce7c, 2ed6ef17c, a2260a4cd | CLI, controls, stored CSVs and SVG |
| 328934407 | proof/A_series_convergence.md, FORMAL.md rows 178–179, LIT_REVIEW addendum |

| d50a12c87 | the plot subtitle names the observed radius |
| next commit | REPORT_seriesconv.md (this file) |

## Commands (from the worktree root unless noted)

| Command | Exit | Decisive line |
|---|---|---|
| `check_series_convergence.py all --procs 3` | 0 | `pass`; 10 cases; worst constraint residual 9.4e-63 |
| `check_series_convergence.py all --check` (before the subtitle edit; the CSVs are unchanged by the rerun) | 0 | `pass` |
| `... all --only cos:1/2 --mutate=momentum` | 1 | constraint residual 9.59e+01 at n=60 |
| `... --mutate=wave` | 1 | constraint residual 2.08e-02 at n=60 |
| `... --mutate=metric` | 1 | constraint residual 2.65e+00 at n=60 |
| `... --mutate=gain` | 1 | root grows 2.084-fold from n=30 to n=60, over 1.6 |
| `bound --mutate=bound` | 1 | class bound fails for S and P at e=1/1000, ratio 2.11e+151 (S) |
| `bound --mutate=conv` | 1 | convolution lemma, worst ratio 3.517 |
| `bound --mutate=kappa` | 1 | convolution lemma, worst ratio 41.775 |
| `same_csv` on a stored row scaled by 1.001 (python, not a script option) | n/a | `row 1 column root_l1: stored 3.330423631e+00, computed 3.333754055e+00` |
| `lake env lean lean/DSS/ModeShiftConvMaj.lean` (lake build DSS.ModeShiftConvMaj) | 0 | built |
| `lake env lean review/Axioms_leanconvmaj.lean` | 0 | the six lists are inside propext, Classical.choice, Quot.sound |
| `lake env lean review/MustFail_leanconvmaj.lean` | 1 | 8 errors, header says 8, no unknown name (through ci_review's `check_mustfail`: pass) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 397 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3345 links, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | `check: pass` |
| `check_csv_makers.py` | 0 | 1004 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left |
| `check_numbers.py --selftest` | 0 | selftest finished; no check was added for the note's numbers |

## Not done

- A stored real solution at one finite D (only the analytic test data cos, a sum of cosines, and a truncated Poisson
  kernel).
- The full `lean/review/ci_review.py`. The library DSS is not built in this worktree (103 of 321 modules), and a full
  build was stopped after about 4 minutes (see Process note). For my files I ran its own functions: printed names,
  `check_axioms`, `check_mustfail` and the break targets (six theorems, each broken by a `wrong_` mutant) all pass. The
  coverage rule against `Theorems.lean` was not run.
- The five coupled sequences are not formalized in Lean, only the scalar inequality (Lemma 2, `quad_class`).
- The optional raw folder in choptuik-large-d-raw2. The outputs are small and are in the repository.
- Independent review of the hand proof.

## Process note

`lake build DSS` under `taskset -c 0-2` started about 20 concurrent `lean` processes, over the limit of 3. I ended it
after about 4 minutes. An earlier `process-arriba kill` of the main run left its spawn workers running; I ended those
by pid.

## Wrong or weak in the notes

- `proof/A_all_modes_shift.md` section 5 says "Not shown: convergence". It is now shown for data analytic in a strip
  (A_series_convergence.md); the sentence can point to it. I did not edit it.
- The constraint check does not test the sign of the shift law α_s = −Eα (a factors out of the constraint). The sign
  rests on the note.
- The first full run of the numbers used a closing constant that was wrong by a factor 2 (81c/(32e), not 81c/(16e)),
  found by re-deriving the condition by hand. That run is void; the stored outputs come from the corrected code.
- Forecast scored in out-seriesconv/forecast.md: two misses. The observed radius falls with e more slowly than e, and
  the root test at e = 1/50 (growth 1.56) is not far from the e = 0 control (1.98 over orders 12 to 24).

## Proposed findings row

```
F5xx, proved, convergence of the series in s at finite D: for a0, phi0 analytic and bounded in a strip, the scaled series converge for |X| < rho0^2/K, K = O(1/e) (hand proof by majorants, equal-step Cauchy estimates, five closing conditions; Lean: convolution lemma and quadratic class only). Observed radius 5.6e4 to 8.3e5 times larger at e 1/2 to 1/50. Not shown: regularity at the center, e = 0. Not independently reviewed.
```

## Proposed issue comment

#1329: the series in s converges at finite D for data analytic and bounded in a strip (proved by hand; radius in X is
ρ₀²/K with K = O(1/e)). The numbers at e from 1/2 to 1/50 have the observed radius 5.6·10⁴ to 8.3·10⁵ times the proved
one, the seven controls exit 1, and the Lean file has the convolution lemma and a quadratic class bound, not the whole
closure. Not shown: regularity at the center, e = 0, a stored real solution, an independent review of the proof.
Files: proof/A_series_convergence.md, proof/check_series_convergence.py, the three CSVs and the SVG beside them,
lean/DSS/ModeShiftConvMaj.lean (rows 178–179 of FORMAL.md). Branch wip/i1329-seriesconv.
