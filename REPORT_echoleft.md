# Report: #1332 a rule for the echo left at the inner horizon (echoleft, dh170)

## Verdict

No rule met the bars written before the fit. Rule R fails all four. Rule R2 was fitted after R's test failures, so it is
exploratory and not blind: it passes three bars (A/B share 0.833, p1 share 0.967, dips miss 2) and fails the p1 median
(0.430 against 0.30).

|A| has the free wave's exponent e^(-pi omega) (A e^(pi omega)/|m1| = 0.698 with spread 0.121 over 17 cases at omega < 2.9),
but its prefactor (about 0.70) and its floor (about 6.5e-5 |m1| above omega 2.9) are fitted, and it has none of the free
wave's zeros at even n. B is about 90% the cone's third harmonic (3 cases) and needs g up to its fourth harmonic. The
dips of solutions 2 to 5 come from |A| ~ |B| with arg(B/A) ~ chi + 180 degrees. Solution 1 below D 20 is outside the rule.

Branch `wip/i1332-echoleft`, tip of the work `6b44b1660` (the report copy is a separate commit above it). Raw folder:
`I1332-echoleft-dh170` in choptuik-large-d-raw2. I commented on no issue.

## Commits (on origin/main..HEAD, latest first)

```
6b44b1660 horizon_rule: update the note with the final rows, fits, bars and dips
6e96ab9b0 horizon_rule: add the rows of solution 6 at D 22 and 24 and refresh the tables
47105c207 horizon_rule: add --hi to the replay and the rows of solution 6
30d821da2 horizon_rule: add the replay of solution 5 at D 33.5, refit, and set the angle tolerance of the planted check
7746e5d9c horizon_rule: add notes/HORIZON_RULE.md
cfc91a903 ... add the replay of solution 4 at D 24.36 and refresh the tables
b897f0e21 ... give the depth of each dip and extrapolate solution 2's features
23d9dc798, d11d96166, 2a2019d03, c3b841165, 7ddc77b78 (R2), 8f464dbdd, faca78e54, 5438be1c5, 086817a9d
```

## Commands (exit code, decisive line)

| Command | Exit | Decisive line |
|---|---|---|
| `horizon_rule.py check` | 0 | check passed |
| `check --mutate=swap` / `phase` / `plant` / `dropB` / `stale` / `extrap` | 1 each | each fires (check_mutations.log) |
| `horizon_rule.py test` (R) | 1 | ab_share 0.667, p1_median 0.813, p1_share 0.267, dips 10 |
| `horizon_rule.py test2` (R2) | 1 | ab_share 0.833 pass, p1_median 0.430 fail, p1_share 0.967 pass, dips 2 pass |
| `plot_horizon_rule.py --check` | 0 | horizon_rule.svg is current |
| same, on an SVG with one coordinate changed | 1 | stale SVG detected |
| `wrap_prose.py --since origin/main` | 0 | 0 of 390 files gained prose lines over 120 |
| `proof_status_lint.py`, `check_links.py` | 0, 0 | |
| `make_doc_index.py write` then `check` | 0 | |
| `check_csv_makers.py` | 0 | |
| `solver/proof/check_la_sites.py` | 0 | |

`test` and `test2` exit 1 because a bar fails; that is the intended signal and not an error.

## What is not done

- Replays of solutions 7 (D 31, 34), 8 (D 34), 9 (D 34), 10 (D 38), 11 (D 34) at M 48 stopped with "the equation left
  out misses by 1e-3 to 2e-3", also at 640 bits (D 34 cases). Cause not found. Next: `--tol`, `--bits`, `--J`, `--Jc`.
- Solution 2 not replayed (no cone data at D >= 17). Its dip prediction rests on extrapolated features.
- Solution 6 at D 31, 34, 38: A + B misses the run by 1.38e-3, 1.40e-3, 1.29e-3 at 532/529/640 bits. Dropped by the
  1e-3 limit written before the rows; not loosened.
- No `--groups=modes` run; leave-one-out of reaction terms only through g's harmonic cuts, in one case.
- No derivation of A's prefactor, A's floor, B's level, or the phases. m3/m1 and chi are a fourth cone input.
- Solution 1 toward D 3 fails.

## Things to know

- Mb must equal M in a replay. My first queue used `--mb=8`: all 8 rows were invalid (about 1 hour of two processes
  lost); moved to `replays_mb8_INVALID` in the raw folder.
- For 2 minutes I ran 3 processes by mistake (limit 2).
- R2 is non-blind (omega_c 2.95 and the ramp width chosen by eye). Its constants have no error bar; the quoted spreads
  are over cases.
- The planted check's tolerance for angle constants was changed from 5% to 3.5 degrees (3 standard errors of a median of
  5 values at 2 degrees planted noise) after it failed once; the 5% limit was inconsistent with that noise. The `plant`
  mutation still fires.
- The (d, k) fit is a coordinate search, not a `la` fit. q3 and the angle medians go through `la.lstsq`.
- Fits and bars move with each added row; the numbers in the note are those of the final tables.
- Replay times: 5 to 90 min (6:28:48 took about 90 min against a forecast of 25 to 60, machine load about 11 on 8
  cores). Others were faster than forecast.

## Wrong or fragile in the notes

1. HORIZON_WAVE says solution 1 has no dip: it rests on few points. With p1 over D 15 to 80 the depth is 0.99, so it
   holds, but A itself dips at D 25.08.
2. Angles of A and B must be read in the frame where m1 is real; chi and f = arg(B/A) - chi are frame independent.
3. |m3/m1| is a property of the solution (0.05 for solution 1, 0.10 to 0.14 for others), so no rule in (omega, D, x_p)
   alone can give B.
4. AGENTS.md requires fits through `la.py`; a two-parameter nonlinear coordinate search has no `la` entry.

## Proposed findings row (400 characters)

Horizon-wave rule (#1332): |A| has the free wave exponent e^(-pi omega) with an underived prefactor ~0.70 and a floor ~6e-5 |m1|; B is ~90% the cone third harmonic. Rule R fails all four pre-set bars; rule R2 (fitted after seeing R fail, not blind) passes three (numerical evidence, conjecture for the mechanism). Replays of solutions 7-11 at M 48 stop with equation-left-out 1e-3 misses; cause open.

## Proposed issue comment

Rule for the horizon wave, branch `wip/i1332-echoleft`, note `notes/HORIZON_RULE.md`. Rule R (A = |m1|(e^{-pi(omega+d)} + k), B = |m3| e^{-pi q3}) fails all four bars written before the fit. Rule R2 (A in quadrature, a phase ramp in f), fitted after R failed and so not blind, passes A/B share (0.833), p1 share (0.967) and the D of the dips of solutions 2 to 5 (miss 2), and fails the p1 median (0.430 against 0.30). Derived: the free wave's closed form and limits. Fitted: A's prefactor and floor, q3, the ramp. Open: solutions 7 to 11 do not replay at M 48; solution 1 below D 20.

| Piece | Status |
|---|---|
| exponent of A | numerical evidence (equals the free wave's) |
| A's prefactor, floor | fitted |
| B | about 90% cone third harmonic (3 cases) |
| dips of solutions 2 to 5 | numerical evidence |
