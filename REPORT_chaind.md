# REPORT_chaind: do the growing rates of echoing solutions 2 to 5 form one chain at finite D? (#1326)

## Verdict

No one rule covers all D (*numerical evidence*). Every rate is smooth in 1/(D-2) and ends at its D = infinity value,
leading power 1 (25 of 28 series; worst 4-term residual 5.5e-5). None of the six candidate units fixed before the
comparison holds (best M3 N: 22.3% / 20.3% of a step against a 5% bar); four post hoc forms fit one split and fail the
other, and every model's miss grows as D falls (best, M10: 3.5% at D 39.11 to 11.9% at D 27.86 for solution 3).

At low D the chain changes shape: the first pair shrinks in Im and meets on the real line, where it becomes two real
rates, at D 19.235 (solution 2, 12 fits, 19.16 to 19.41), 25.707 (solution 3, 8 fits, 25.64 to 25.80) and 32.267
(solution 4, 8 fits, 32.15 to 32.30; includes one unconfirmed row and one one-block row). The count stays 2k-1. The
ranges are spreads over fit forms, not bounds; the steps 6.47 and 6.56 are three points, not a rule. The solution 5
values (38.8 or 41.5) are t5's forecasts, not results.

Branch wip/i1326-chaind, tip 52459de5a. Raw folder I1326-chaind-dh370 in choptuik-large-d-raw2 at 67edc74.

## Not done

- Solutions 6 and 7 at D 300 and 1000: no stored states; the 8 GB limit rules out J above 120 at M 29.
- Solution 4 at D 45 and 35 by continuation: failed (|R| stalls 1e15 to 1e16, or out of memory); replaced by spectra on
  t5's stored states.
- Solution 3 at D 40 to 28 by continuation: J 60 states are off the table (Delta up to 7e-2 at D 28); spectra dropped
  (invalid_period/). Raw states of continuation are in the raw folder as a record.
- Solution 4 at D 34.116 and D 30.5369 not confirmed: block A known modes off by 2.2e-3 and 1.0e-2, second blocks fail.
  t5 adds blocks at the merge.
- Solution 5 at low D: ran elsewhere, not in the tables. Solution 2 rows were made on dh170 and copied from
  ~/Source/out-chaind/extra.
- Item 2's fits "fit on 2 to 4 and test on 5" and "fit above 300, test below" were done (splits A and B); no model
  passes.
- pid 72706 (solution 4 M 41 continue) no longer exists.
- At 00:35 UTC the permission check declined one compound command (kill the M 33 continue, move files, sed -i). I
  stopped that line and did not retry it in another form.

## Commands and exit codes (from the worktree root; venv-1326k python)

| Command | Exit | Decisive line |
|---|---|---|
| chain_finite.py plant | 0 | planted M10 -> named M10, larger worst 1.794% |
| chain_finite.py plant --mutate=labels | 1 | named M0 null, 400.8% FAIL |
| chain_finite.py check | 0 | 28 series, worst 4-term residual 5.46e-05, bar 1e-04 |
| chain_finite.py check --mutate=swap | 1 | worst residual 1.95e-01 |
| chain_finite.py pairs RAW | 0 | planted pairs pass; chain_finite_pairs.csv |
| chain_finite.py pairs RAW --mutate=sign | 1 | |
| chain_finite.py meetings | 0 | solution 2 19.235, 3 25.707, 4 32.267 (medians) |
| chain_finite.py meetings --mutate=shift | 1 | planted meetings FAILED |
| chain_finite.py scorenew RAW CSV | 0 | 115 scored dots |
| chain_finite.py scorenew RAW CSV --mutate=shift | 0 | misses move (M7 at D 39.11: 5.4 to 11.7); a control that moves a number, not a failing exit |
| mode_finite.py spectrum --mutate=period | 2 | state refused (Delta off the table) |
| wrap_prose.py --since origin/main | 0 | after --write on notes/CHAIN_FINITE_D.md |
| proof_status_lint.py | 0 | |
| check_links.py | 0 | 0 broken |
| make_doc_index.py check | 0 | after make_doc_index.py write |
| check_csv_makers.py | 0 | 747 named by a script |
| solver/proof/check_la_sites.py | 0 | 0 left |

## Wrong or odd in the notes

- No wrong statement found in the notes read.
- mode_finite.csv has no omega column; omega is read from the state files (findings row already added).
- The docstring of mode_finite.py spectrum does not yet mention the period refusal (the code and --mutate=period are
  there).
- The model forms of round 2 were chosen after round 1, so their 1.8% (A) is not a test.

## Proposed findings row (status: numerical evidence)

tool-gap: continuing a stored state to lower D at 60 harmonics gave states with Delta off by up to 7e-2 and |R| did not
show it; only Delta against the table did. mode_finite.py spectrum now refuses a state with Delta off by more than 1e-6
(610e41468); mode_finite.csv still has no omega column.

## Proposed issue comment

Chain at finite D (wip/i1326-chaind, notes/CHAIN_FINITE_D.md): every rate of solutions 2 to 5 is smooth in 1/(D-2) with
leading power 1 and ends at its D = infinity value (numerical evidence). No unit chosen before the comparison holds to
5% of a step, and the best post hoc one misses more as D falls. The first pair shrinks and becomes two real rates at D
19.2, 25.7 and 32.3 for solutions 2, 3 and 4 (spread over fits 0.1 to 0.2; three points, no rule). The count stays 2k-1.
Solutions 6 and 7 not run; solution 4 at D 34.116 and 30.5369 has one block only.

---

# REPORT_chaind (running log; verdict at the end)

## Solve log (one line per solve, UTC from `date -u`)
- 00:35 UTC: the harness denied my command to kill solution 4's M 33 continue (not converging, |R| 1e15) and restart it
  at M 41 with a larger memory limit; I stopped that line, let the job end by itself and started the M 41 run after it
  as a separate job (lane1b.sh).
- 00:54 UTC: solution 3 continued to D 52, 48, 44, 40 (|R| 3.7e-4, 1.4e-4, 6.4e-5, 1.3e-4); D 40 to 34 in one step
  stopped at 12 iterations (|R| 1.3e8 still falling); rerun in steps 37, 34, 31, 28 with 25 iterations. Solution 4 at M
  33 (cut of the M 41 state) did not converge at D 50 (|R| 5.6e13); M 41 J 100 run started 00:54.
- 01:05 UTC: solution 4 M 41 J 100 continue stalls (it 0 |R| 2.1e16) at 7.4 GB RSS, over the 8 GB cap; kill needs t5's
  OK after the earlier denial (hc sent 01:05). Solution 2 D 55 to 46.1451 in one step: did not converge at 12 iterations
  (|R| 6.9e-3, step 3.5e-6, its last iterations nearly converged); redone with steps 50, 46.1451, 42 ... 20 and 25
  iterations.
- 01:08 UTC sol 3 D 44: front 1.788081, first pair 2.141848 +- 0.479804 i (still a pair), second pair 2.766925 +-
  1.399232 i; wind +7 (5 growing, 2 known); A (M 33) vs B (M 29) 4.3e-5.
- 01:08 UTC sol 3 D 40: front 1.745926, first pair 2.146664 +- 0.422596 i (still a pair), second 2.765793 +- 1.330126 i;
  wind +7; A vs B 1.5e-4 (B's lam 0 off by 6.7e-3, A 1.1e-4).
- 01:19 UTC sol 3 continued to D 37 (|R| 8.0e-6) and D 34 (|R| 2.4e-6) in steps of 3, 25 iterations allowed; no halving
  needed.
- 01:34 UTC sol 3 D 28 at J 60 M 33: known mode lam 1 off by 0.56 (lam 0 1.5e-6), 10 growing-looking modes, wind +11:
  truncation too small. Probes at the same state: J 40 M 33 lam 0 off by 1.2, J 60 M 21 lam 0 off by 1.4. Raising J:
  state padded to J 80 (tools/pad_state.py) and continued with mode_finite.py continue (D 34, 31, 28).
- 01:36 UTC: one malformed command of mine (hc send to a made-up target 'nathan/dummy', output discarded) went out by
  mistake; it carried no message text.
- 01:44 UTC t5: my continued states (states3, J 60) are not accurate below D 44. Delta against the solved table: 2e-8 at
  D 58, 2e-7 at 52, 5e-7 at 48, 5.6e-6 at 44, 5.8e-5 at 40, 1.9e-5 at 37, 9.2e-4 at 34, 2.4e-3 at 31, 7.4e-2 at 28 (J 60
  truncates the states; the stored ones need J 170 to 200). So my D 44 and D 40 spectra (first pair Im 0.479804 and
  0.422596) were computed on states off by 5.6e-6 and 5.8e-5 and are not quoted as results; D 37 to 28 are discarded. A
  small |R| did not show this. J 80 continue and the lane4b queue were ended at 01:44 (both mine). Plan changed to
  spectra only on t5's accurate states (read only copies in new/I1326-chaind-dh370/acc).
- 01:45 UTC mode_finite.py spectrum now refuses a state whose Delta differs from the series row of
  hp/data/solutions_all_D.csv by more than 1e-6, or that has no row at its D (exit 2, `--nocheck` skips).
  `--mutate=period` scales omega by 1e-5 and must refuse: exit 2. The old D 28 state: exit 2 (no table row).
- 02:08 UTC sol 3 D 39.11 (t5 state, Delta - table 1.6e-14): front 1.734782; first pair 2.148006 +- 0.408726 i (forecast
  0.408; my D 40 on the J 60 state gave 0.4226); second pair 2.765449 +- 1.313282 i; A (J 100 M 33) and B (J 120 M 29)
  agree to 5.9e-7, known modes 2.0e-8 / 2.7e-6, winding +7 = list 7 (5 growing + 2 known). Peak RSS 6.5 GB for block B.
- 02:10 UTC the spectra JSONs of the J 60 states (D 28, 40, 44; Delta unchecked or off the table) moved to
  new/I1326-chaind-dh370/invalid_period/, not scored.
- 02:29 UTC sol 3 D 32.5204: front 1.628950; first pair 2.161795 +- 0.287241 i (forecast 0.276, range 0.256 to 0.288);
  second pair 2.762378 +- 1.164633 i; A/B agree to 5.1e-7, known modes 5.6e-7/3.3e-6, winding +7 = list.
- 02:50 UTC sol 3 D 27.8642: front 1.529342; first pair 2.170484 +- 0.160407 i (forecast 0.10, up to 0.18 as two real);
  second pair 2.759341 +- 1.025530 i; A/B agree to 2.4e-6, known modes 6.8e-7/5.7e-5, winding +7 = list.
- 03:09 UTC t5: solutions 2 and 5 run on dh170 (code e95558a7f, ~/Source/out-chain2 there). My lane6 ends after 'sol 4 D
  34.116 batch exit' (stop6.sh, mine).
- 03:10 UTC sol 3 D 24.4812 (A J 100 M 33): the first pair is now two real rates 2.290089 and 2.050591 (Im 0 to 1e-6),
  front 1.445560, second pair 2.757021 +- 0.897255 i. Known modes A 9.7e-6/6.2e-6, winding +7 = list 7 (5 growing + 2
  known). Block B (J 120 M 29) gives the same rates (2.290089, 2.050594, front 1.445531, second pair identical) but its
  lam 0 is off by 2.0e-3 (known modes FAIL, exit 1; rho_v 0.938). By the rule (known modes to 1e-4 in both blocks) the
  point is not yet quotable; A/B rates differ by 2.9e-5 at most. A third block C (J 100 M 29) is queued after the sol 4
  points.
- 03:27 UTC chain_finite.py pairs: sol 3 sq = -((L1-L2)/2)^2 of the first pair (A/B): 0.167057/0.167057 at D 39.11,
  0.082508/0.082508 at 32.5204, 0.025730/0.025730 at 27.8642, -0.014340/-0.014339 at 24.4812 (mean 2.170340/2.170341);
  linear crossing of 0 at D 25.69.
- 03:30 UTC sol 4 D 45.6005: front 1.667619 (B 1.667511); first pair 2.063444 +- 0.346712 i (B 0.346693; forecast 0.338,
  range 0.30 to 0.43); second pair 2.644375 +- 1.223910 i; third pair 3.245309 +- 2.044239 i. A (J 100 M 33) known modes
  2.8e-5, B (J 120 M 29) 4.6e-4 (above the 1e-4 bar, below 1e-3); A/B differ by 1.1e-4 (front); winding +9 = list 9 (7
  growing + 2 known).
- 03:50 UTC sol 4 D 38.9488: front 1.564296 (A; B 1.563957); first pair 2.067962 +- 0.240126 i (B 0.240122; forecast
  0.18, two real to 0.37); second pair 2.627870 +- 1.098735 i; third pair 3.229650 +- 1.884704 i. A known modes 7.6e-5,
  winding +9 = list; B (J 120 M 29) known modes off by 1.3e-2 (FAIL): only the front differs (3.4e-4), the pairs agree
  to 4e-6. Block C for sol 3 D 24.4812 changed to J 140 M 25 (raise J, per t5's rule).
- 04:00 UTC sol 4 D 34.116 A (J 100 M 33 cut from the M 41 state): front 1.472255, first pair 2.067322 +- 0.124677 i,
  second 2.611937 +- 0.984324 i, third 3.213515 +- 1.739937 i; winding +9 = list; known modes off by 2.2e-3 (FAIL
  against 1e-4): the M 33 cut of the M 41 state is too small here. Block C J 80 M 41 queued (lane8).
- 04:11 UTC sol 4 D 34.116: block B (J 120 M 29) fails (winding 14 vs list 9, known modes off by 0.51, spurious modes at
  Re 0.44 to 0.51); block A first pair 2.067322 +- 0.124677 i, B's pair 2.065662 +- 0.110277 i. Not quotable: A and B
  disagree by 1.7e-2 in Im. stop6.sh ended lane6 and one started sol 2 28.5071 batch at 04:11:03 ('stopped lane6'); sol
  2 left to dh170. Sol 3 D 24.4812 block C (J 140 M 25) running; sol 4 D 34.116 block C (J 80 M 41, from M 41 state)
  queued.
