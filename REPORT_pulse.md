# #1335 pulse report

## Verdict (numerical evidence; D 3.4 to 3.8, l 2, 4, 8, weights x^0, 1 and x^-n)

- Only the mean over the half echo is fixed. Each weight's mean of d ln E/dtau equals 2 Re lambda to 5e-4, but the rate
  at a moment depends on the weight. At D 3.5, l 4 the three weights agree on the sign at 50 of 96 moments (all gain)
  and disagree at 46; no moment is a real loss. "Real" gain and loss fall and rise with D: l 4 has real gain at 0.66 of
  the moments at D 3.4 and real loss at all of them at D 3.8.
- The flux does not lag the closed spell by the light travel time. Travel time x 0.1 to 1: 0.465 to 0.472 T. Measured
  lag: 0.50 to 0.78 T (p = 0), 0.25 to 0.62 T (weight 1), 0.19 to 0.40 T (weight x^-n); within 0.10 T at 2, 8, 2 of 18.
- The loss share in the closed spell moved by the travel time is about its time share for p = 0 (0.23 to 0.55 against
  0.27 to 0.47), above it for weight 1 at all 18 runs, and 0.5 to 1.05 for x^-n. The location of the loss is a weight
  choice, like the feed/flux split.
- Naming: "closed" is the spell with no minimum of V in 0.01 < x < 1 at the frozen moment (D 3.5: 0.377 to 0.697 of the
  half echo). The open spell is the complement; both are in `ring_waves_pulse_spells.csv`. The tables use the closed one.

## Commits on wip/i1335-pulse (tip 83d956c82 before this file; branch merges wip/i1335-growwhy at e6ba6066e)

- 8aab56aac newmath: weights 1 and x^-n in the energy identity of ring_waves_cause
- 08e7d7f6f newmath: add ring_waves_pulse.py, per-moment feed, flux and rate
- 05e90d78d newmath: add the inner-edge term of weights 1 and x^-n, pulse plot
- 5739acf41 newmath: add the inner-edge term to every energy weight
- cf56e55f7 newmath: add the per-moment tables of ring_waves_pulse, 18 runs
- 4e0f57db7 newmath: draw the pulse picture for D 3.5, l 4
- 2a48835de newmath: print the pulse tables one row per run
- 83d956c82 notes: add section 10 of RING_WAVES_CAUSE, the pulse in the half echo

Raw folder: I1335-pulse-dh370 in choptuik-large-d-raw2 (round r4; the first round and r2, r3 are void, see its README).

## Commands (from solver/newmath, venv-1326k) and exit codes

| command | exit | decisive line |
|---|---|---|
| ring_waves_pulse.py planted | 0 | spell finder 0 of 200 differ, ray 1.9e-6, lag 16.397 for 16.4, FFT rate 4.6e-14 |
| planted --mutate=wrongdv, wrongray, lag, nofft | 1 each | 1 FAILED |
| ring_waves_pulse.py run (18 runs) | 0 | PASS; sum gap 4.6e-4, table gap 5e-7, pointwise miss 1.9e-4 at most |
| run --mutate=signflux, notrans | 1, 1 | 18 FAILED each |
| ring_waves_cause.py identity / --mutate=noinner | 0 / 1 | PASS / FAILED |
| plot_ring_waves_pulse.py --check / --mutate=shift | 0 / 1 | is current / DIFFERS |
| wrap_prose.py --since origin/main | 0 | 0 files gained over-long lines |
| proof_status_lint.py, check_links.py, make_doc_index.py check, check_csv_makers.py | 0 each | |
| solver/proof/check_la_sites.py | 0 | |

## Not done

- No ordering of the weights by physical meaning: the pointwise rate and the loss location depend on the weight, and
  no weight is singled out.
- The tracked `ring_waves_cause_energy.csv` is not regenerated with the inner-edge term for the numeric weights; its
  means were checked against 2 Re lambda to 1e-3 before and are unchanged by the new column in the series runs.
- l 16 and above, D below 3.4, and the l = 3 case are not run.

## Wrong in notes

- Section 1 of RING_WAVES_CAUSE said the identity had no inner term; the energy has -u F at x_min for every weight
  (section 10). The first three rounds of runs missed it (weights 1 and x^-n 1.4e-3, x^0 1.3e-2 at l 2); a bar set
  before the run caught it, and it was not loosened.

## Proposed findings row (numerical evidence)

Pulse at D 3.4 to 3.8, l 2 to 8: the mean of d ln E/dtau is 2 Re lambda for any weight (5e-4), the rate at a moment is
not; the three weights agree on its sign at 5 of 18 (D, l) in more than 70 % of the moments. The flux lags the closed
spell by 0.19 to 0.78 T for the three weights against 0.47 T of light travel time.

## Proposed issue comment

Moment by moment, the rate d ln E/dtau depends on the energy weight; only its mean over the half echo is fixed. At D
3.5, l 4 the weights x^0, 1 and x^-n agree on gain at 50 of 96 moments and disagree at 46. The loss lags the closed
spell by 0.19 to 0.78 of the half echo (weight-dependent), not by the 0.47 light travel time. Note section 10, branch
wip/i1335-pulse.
