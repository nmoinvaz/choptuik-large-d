# #1326f: real growth rates of the second echoing solution at D 1291

Written 2026-12-23 06:00 UTC. Status: *numerical evidence*. Branch `wip/i1326-rates`.

## Verdict

In (0.1, 12) the second solution has two real zeros of det M(λ) at D 1291: the gauge rate 0.98966 and one growing rate,
1.99956. The known solution has the same two, 0.99431 and 2.00233. Both counts are "two real ones in (0.1, 12)", not
growing modes: a real scan sees no complex pairs, no double roots, and no pair of real zeros inside one 1.1-wide
interval (the sign would not change). The exact rate 0 is a zero of det M for both states, found by name, not counted.

Double-double signs above λ 2.3 are rounding at D 1291 (pivot ratio 10⁻³⁰ or less). Every sign quoted is quad-double.

## Roots (`hp/data/second_solution_rates.csv`)

| state | name | double-double root (last bracket width) | quad-double estimate | quad-double signs at root -+ 1e-4 | status |
|---|---|---|---|---|---|
| known | gauge (λ_g 0.99431026351253) | 0.99431026360878 (1.9e-10, 7 dets) | 0.99431026 | + − | confirmed |
| known | growing | 2.00233211173572 (4.1e-10, 6 dets) | 2.00233211 | − + | confirmed |
| second | gauge (λ_g 0.98966310881735) | 0.98966186239630 (2.7e-10, 21 dets) | 0.98966307 | + − | confirmed |
| second | growing | 1.99956365595177 (5.6e-10, 10 dets) | 1.99956365 | − + | confirmed |
| both | phase, exact rate 0 | det M's zero at +1.5e-12 (known), +6.9e-10 (second), two dets at 0 and 1e-9 | | | named |

What each number is:
- The width is regula falsi's last bracket width inside the coarse interval. It is not an error bar.
- The second state's double-double gauge zero is 1.2e-6 from λ_g, the exact gauge rate. It is named gauge because the
  tolerance is 1e-5 and the quad-double estimate is 3.9e-8 from λ_g. (The first tolerance, 1e-6, mislabelled it.)
- The quad-double estimate interpolates the two quad-double determinants with the trend of ln|det| removed. It is an
  estimate, not a bound, and it is stored to 8 places, so it cannot show offsets below about 5e-9. At that level it agrees
  with the known growing rate and the known gauge rate; the second gauge estimate is 3.9e-8 from λ_g.
- The confirmation is the bracket: two quad-double determinants, 2e-4 apart, with opposite signs.

## Quad-double scan (`hp/data/second_solution_scan.csv`, 24 quad-double and 24 double-double rows)

The second state's 11.1 row is λ = 11.1 + 1e-12 (`qdchk`). Its λ = 11.1 reading is in `qd_second_11.1.log`.

| lam | known qd sign | ln\|det\| | pivot | second qd sign | ln\|det\| | pivot | known dd sign | second dd sign |
|---|---|---|---|---|---|---|---|---|
| 0.1 | +1 | -351.961 | 1.239e-25 | +1 | -558.525 | 4.294e-32 | +1 | +1 |
| 1.2 | -1 | -277.280 | 2.331e-26 | -1 | -485.516 | 2.977e-30 | -1 | -1 |
| 2.3 | +1 | -201.296 | 3.601e-27 | +1 | -410.771 | 2.511e-28 | +1 | +1 |
| 3.4 | +1 | -124.488 | 6.396e-29 | +1 | -333.817 | 3.048e-28 | +1 | +1 |
| 4.5 | +1 | -49.299 | 2.566e-30 | +1 | -258.194 | 5.232e-30 | +1 | +1 |
| 5.6 | +1 | 25.145 | 1.153e-31 | +1 | -183.400 | 9.559e-32 | +1 | +1 |
| 6.7 | +1 | 98.995 | 7.973e-33 | +1 | -109.248 | 3.217e-33 | +1 | -1 |
| 7.8 | +1 | 172.302 | 7.881e-34 | +1 | -35.653 | 1.522e-34 | -1 | -1 |
| 8.9 | +1 | 245.088 | 9.473e-35 | +1 | 37.428 | 9.153e-36 | -1 | -1 |
| 10 | +1 | 317.366 | 1.344e-35 | +1 | 110.015 | 1.141e-36 | -1 | +1 |
| 11.1 | +1 | 389.145 | 1.615e-36 | +1 | 182.119 | 1.701e-37 | +1 | -1 |
| 12 | +1 | 447.508 | 5.638e-37 | +1 | 240.760 | 3.314e-38 | +1 | -1 |

The dd sign columns are the double-double scans (`second.csv`, `known.csv`). Pivot is the quad-double pivot ratio.

Known state: signs + − + + + + + + + + + + exactly as forecast. Second state: the same.
|det| carries about 10% rounding error in double-double at 11.1, 1.2 and 0.1 (t5: two double-double runs differ in
ln|det| by 0.086, and by about 0.1 at 0.1 and 1.2). Signs below λ 2.3 agree with quad-double. No |det| value is
quoted beyond that.

## Commits (`git log origin/main..wip/i1326-rates`)

```
61e6f6ad hp: add second_rates.py, real growth-rate scan of a form-S state (#1326)
df0c5033 hp/second_rates.py: write each scanned determinant to a CSV (#1326)
9a851bca hp/second_rates.py: search roots inside their interval, with a planted test       (t5's 29085085, rebased)
2c9f42ec hp/second_rates.py: add table command, it_max for check, gauge tolerance 1e-5
f7b18fb7 hp: add second_solution_rates.csv and _scan.csv (#1326)
938ce8dd GAMMA: add 1.3, real rates of the second echoing solution at D 1291
c814768c SOFTWARE: refresh the hp file count
```

The branch was rebased onto origin/main 784c82d1 (26 commits ahead of the base 978b84b3) so that the repo lints compare
against the current main. The old tips (5fac32f7, 29085085) no longer exist on the branch.

## Commands

All in `~/Source/out-1326f/run` unless stated. Python is `venv-forms-rate`; states are the copies in `states/`.

| command | exit | decisive line |
|---|---|---|
| `check` on the known state (`control.log`) | 0 | root 2.00233211173638, off by 2.3e-13 (bar 1e-6), 4 dets; exact rate 0 at +1.5e-12 |
| `scan second` dd, 12 values (`second_scan12.log`) | 0 | 57-116 s per det, 3 threads |
| `scan known` dd, 12 values (`known_scan12.log`) | 0 | 62-147 s per det |
| `qd second --lams=11.1` (`qd_second_11.1.log`) | 1 | dd sign −1, ln|det| 222.122, pivot 6.1e-31; qd sign +1, ln|det| 182.119, pivot 1.7e-37; differ by 40 (FAIL, expected: dd is rounding) |
| qd scans A, B, C (`qdA.log`, `qdB.log`, `qdC.log`), 2 threads each | 0, 0, 0 | 12 quad-double determinants per state, 765-1660 s each |
| `qdchk`: second at 11.1 + 1e-12 (`qdchk.log`) | 0 | ln|det| 182.118700731, against 182.118700731 at 11.1 (agree to 1e-9, bar 1e-6) |
| `roots` dd, second, (0.1, 1.2) and (1.2, 2.3); known both (`roots/r2a.log`, `r2b.log`, `r1ab.log`) | 0, 0, 0 | last widths 2.7e-10, 5.6e-10, 1.9e-10 and 4.1e-10 |
| qd at root -+ 1e-4, four roots (`roots/qd_*.log`) | 0 each | opposite signs in all four |
| `check --mutate=slave --it_max=6` (`mut/slave.log`) | 1 | root 1.504 vs 2.0023, off by 5.0e-01 (BAD); exact rate 0 still ok (the rate does not enter at λ = 0) |
| `check --mutate=delta --delta_from=second --it_max=6` (`mut/delta.log`) | 1 | root 1.9295, off by 7.3e-02; exact rate 0 at −1.5e-01 (BAD) |
| `rootcheck` | 0 | ROOTCHECK PASS, five planted roots (1.93, 6.6999, 8.9002, 10.5, 0.98966) |
| `rootcheck --mutate=secant` / `--mutate=onesign` | 1 / 1 | both miss a planted root |
| `table` | 0 | 6 root rows, 48 scan rows |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `solver/proof/check_la_sites.py` | 0, 0, 0, 0 | `make_doc_index.py check` passed after `write` (hp/ count 403 → 404) |
| `wrap_prose.py --since origin/main` | 1 | see below |

`wrap_prose.py --since origin/main` exits 1 on 14 files I did not touch. On Windows it reads "0 at origin/main" for every
file in a subfolder (`notes\X.md`): `git show origin/main:notes/ERR_SCATTER.md` has 35 lines over 120. GAMMA.md, the only
prose file I changed, is not listed (its one long line, line 17, is at origin/main). `python3 wrap_prose.py` alone lists
nothing of mine.

## Forecast

Scored in `forecast.md`. Misses: the second solution had one growing rate (the 35% branch, not the 55% one), and a
determinant took 12 min under load against 120-200 s forecast (57-147 s once cores were free).

## Not done

- (d), the finer scan (at most 4 values per state): not run. The coarse quad-double scan took the time.
- No scan outside (0.1, 12), no complex-λ determinant, no quad-double scan on a grid finer than 1.1. Two real zeros in one
  interval would not show.
- Roots were not refined in quad-double. The quad-double values are interpolations, the confirmation is the 2e-4 bracket.
- The comparison with the D 250 scan waits for t5's number.
- The state's harmonics above 13 are left out (`rls13`). Whether that moves a zero was not tested here.
- Slave and delta mutations ran with 6 determinants (it_max 6), not 2 or 3: the control converged in 4.

## Wrong or stale in the notes

- `hp/lam_gauge.py show` fails on form-S states (length 577 against form A's layout). `second_rates.py gauge` rebuilds
  form A's vector with `form_s.form_a_dd` and calls `lam_g`.
- The first `roots` implementation (secant from the ends of a 1.1-wide interval) stepped to the interval edge and
  reported non-roots, one labelled "growth" at 5.6. Its log and rows are in `run/bad_secant/` (`WHY.txt`).
- Nothing found wrong in GAMMA.md 1.1-1.2. New measured fact for it: at D 1291 double-double signs are wrong above λ 2.3.

## Proposed findings row (about 330 characters, *numerical evidence*)

F-next: At D 1291 the second echoing solution has two real zeros of det M in (0.1, 12): gauge rate 0.98966 and one growing rate 1.99956. The known solution has 0.99431 and 2.00233. Quad-double signs, each zero confirmed by two determinants at root -+ 1e-4. Double-double signs above λ 2.3 are rounding. Complex pairs and double roots are not seen. Branch wip/i1326-rates.

## Proposed issue comment

> #1326: the second solution's real rates at D 1291, quad-double scan of det M(λ) at 12 values in (0.1, 12): + − + + + + + + + + + +, so
> two real zeros, the gauge rate 0.98966 (λ_g 0.98966311) and one growing rate 1.99956 (known solution: 0.99431 and 2.00233,
> same signs). Each is bracketed in double-double and confirmed by two quad-double determinants at root -+ 1e-4. Double-double
> signs above 2.3 are rounding (pivot ratio 1e-30). Not seen: complex pairs, double roots, anything outside (0.1, 12).
> Control: known root within 2.3e-13 of 2.0023321117366066; `--mutate=slave` and `--mutate=delta` exit 1. Status *numerical
> evidence*. Tables `hp/data/second_solution_rates.csv` and `_scan.csv`, script `hp/second_rates.py`, GAMMA.md 1.3, branch `wip/i1326-rates`.
