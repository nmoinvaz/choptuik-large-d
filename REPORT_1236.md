# #1236 S16 step 2: the complex-D port on main with the dd linear solve (2026-12-23, dh610-fedora)

Verdict: the port is on today's hp and works at M 32: `real` is bit for bit, the dd staircase factor (KD2) and the dd
Newton step (ND) pass at M 32, and ND passes at D 4 + i/16. It does not yet pass at M 80 or M 96 (D 3.5): the interval
Taylor series does not give a finite residual at Im D 1/16, and three legs to Im D 1/32 stop at |F| 1.5e-18. `cr`
(6.7e-21) and the Newton floor (4.96e-28) still fail their unmoved bars. The control on main's real solver shows the
Newton floor is the dd solve's forward error. `cr` is the same rounding, in the horizon block of the Jacobian: the real
solver's own J carries it too, and the Im quadrant is as accurate as the real J. No port defect found. Not mergeable
until M 96/M 256 pass or the bars are reconsidered by you. Branch `wip/i1236-main`, raw `I1236-dh610` at bcd5b6d75.

## What was checked before (ten lines, from the issue)
1. P1 (stage 1, M 32, D 4): `rot`, `real` (5.2e-33 worst), `pred` (6.01, 5.00), `cont` pass; `cr` 1.158e-20 and the
   Newton floor 3.05e-28 failed in December, with bars 1e-25 and 1e-28.
2. P2 (stage 3, multishoot PR 102, 5.4.0): lane checks pass at M 32, including Im Delta != 0 and the controls.
3. S7/S8/K1 (M 32): the f64 staircase factor against the dd Jacobian passes.
4. S9 at M 32: R, A, B, C, D2 pass (B with 3 and 3 refinements); K clean passes at M 32, 96, 160 (D 3.1, eta 1e-4).
5. K clean at M 256 (D 3.05, n = 45058) FAILED in December: the f64 factor stalls near 1e-23 (4 h 34 min, 3.64 GB).
6. Lift of the real M 256 state is finite only for Im D <= 1e-4 (6 of 22 segments non-finite at 0.01).
7. The dd staircase factor existed in multidouble since 8.1.0 and nothing called it: S16 step 2 is to call it.
8. Still needed for step 2: a dd factor at M 256 (38268 s at 8 threads in December), ND at complex D at M 96 and M 256.

## Table (check, value, bar, result, control's exit code)
| check | value | bar | result | control (exit) |
|---|---|---|---|---|
| P1 `rot` (M 32) | exact | exact | pass | control fires |
| P1 `real` | 0.000e+00 | 1e-25 | pass | 1.0 and 1.7e-3 fire |
| P1 `cr` (k = 5) | 6.704e-21 | 1e-25 | FAIL | unrotated 1.03, CONJ_N 1.1e4 fire |
| P1 `pred` | 6.01, 5.00 | within 0.5 | pass | |
| P1 `newton` last \|dz\|/\|z\| | 4.96e-28 | 1e-28 | FAIL | PeriodicCoupling fires |
| P1 `cont` | 6 steps, \|F\| 1e-29 | | pass | |
| R | 0.0 | 0 | pass | 5.5e-3 fires |
| A | 1.145e-9 | | pass | S1-S4 fire |
| B | refinements 2, 2 | <= 5 | pass | |
| C | 7 steps, \|F\| 5.85e-31 | | pass | |
| KD2 (dd factor) | 1.04e-27 | its bound | pass | `--gdefect=1` exit 1, `--lo=1` exit 1 |
| DB (dense, `--kdense=1`) | 0.00e+00 over 1251076 entries | | pass (exit 0) | 1.3e-22 and 2.7e+00 fire |
| D (step returns -e) | \|dz\|/\|z\| 7.108e-28, \|dz\|/\|e\| 1.000000 | 1e-25 | pass (exit 0) | `--dmut=1.05` exit 1 (1.050000) |
| D2 | \|dz+e\|/\|e\| 1.1e-4 .. 1.1e-8 | falls with r | pass | |
| ND M 32, D 4 + i/16 | \|F\| 2.2e-30 | 1e-26 | pass (exit 0) | `--mutate=1,2,3` exit 1; conjugate 0.00e+00 |
| ND M 80, D 3.5 + i/16 | NaN pivot | | FAIL (exit 1) | |
| ND M 96, D 3.5 + i/16 | NaN pivot | | FAIL (exit 1) | |
| ND M 80, i/32 one leg | \|F\| 5.95e-9 | 1e-26 | FAIL | |
| ND M 80, i/32 three legs | \|F\| 1.52e-18, quad 3.6e4 | 1e-26, 1e3 | FAIL | eta 0 control ok (7.35e-30) |
| Real solver, Newton floor (M 32) | 2.9e-28 .. 4.7e-28 | 1e-28 | misses as the port does | doubled system at Im D 0 prints the same |
| Real series vs other dd LU | 2.9e-28 (k 1) .. 1.2e-22 (k 5) | | spread | real-first LU: 0.0 |
| Jii vs Jrr (low words) | 142177 of 1.64e6 entries, max 2.7e-28 | | measured | 1 ulp mutation shows |
| J vs octo-double J | Jrr 2.99e-28, Jii 2.80e-28 | | same pattern | |

## Commits (wip/i1236-main, tip below)
95f96eb8 port (names the old hashes 37da2258, d61cc229, 9ee0702b); 6955d913 KD2 and ND; ce9c5b34 KD2 bound; 8154585b,
e7346ae9, 732c1ad9 regrouped sums (Taylor, centre, horizon); c569d80f ND fixes; 2efd3874 factor with real unknowns
first; df2c1566 D's max norm; bbefe2db notes section 5; 54fa2ba4 index refresh; then this report.

## Commands (exit, decisive line); logs in `I1236-dh610/`
* `hp/build.sh` x3 into `~/Source/venv-1236`: exit 127 (maturin not on PATH), then 0, then 0 at 15:15 UTC (4 h 23 min;
  forecast 50).
* `complexd_check.py` P1 M 32 (`p1c_m32.log`): exit 1; `real` 0.000e+00, `cr` FAIL 6.704e-21, `newton` FAIL 4.96e-28.
* `s9_check.py` R, A, B, C, KD2, DB at M 32: exit 0 (KD2 controls exit 1). D: exit 1 before df2c1566 (control 0.0342:
  dd_norm is a max norm, divided by a 2-norm), exit 0 after (`s32/d_fixed.log`); `--dmut=1.05` exit 1
  (`s32d/d_dmut.log`).
* ND M 32: exit 0, 449 s. ND M 80 three legs (`nd80c/nd80c.log`): `ND end |F|max 1.52e-18`; the conjugate control at M
  80 was stopped (below) and is not done.
* `diag_real.py` (exit 0), `diag_blocks.py` (0), `diag_blocks2.py` (0), `diag_blocks3.py` (0, 353 s for `jacobian_o`).
* Lints from the root: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
  `make_doc_index.py check`, `check_csv_makers.py`, and `check_la_sites.py` in `solver/proof`: all exit 0.

## Control on the real solver (t5's request 1)
Newton floor: the real solver floors at 2.9e-28..4.7e-28, as the port does (the doubled system at Im D 0 prints the same
numbers to every digit): the dd solve's forward error (cond J about 1e8), not the port. `cr`: the real solver has no Im
direction. Its nearest analogue (its series against another valid dd LU of the same matrix) spreads by 1.2e-22 at k = 5,
and misses 1e-25 too, but `cr` is 50x (k = 5) to 160x (k = 1) larger, so the dd solve alone does not account for it. The
doubled J at Im D 0 has Jri = Jir = 0 and Jrr = Jii in the high words, and the low words of Jii differ from Jrr in
142177 entries, up to 2.7e-28 (the last interval's rows by the 64 horizon unknowns; elsewhere <= 1e-29). A solve with
Jii moves by 1.9e-27, where 1e-30 relative noise moves it by 1.7e-29. Against the octo-double Jacobian (real solver, M
32) Jrr is off by 2.99e-28 and Jii by 2.80e-28 in the same blocks. So the horizon block's dd rounding, which the real
solver has too, times cond J gives `cr`. The block is the horizon block. What it does not show: whether the real
solver's Newton at M 32 would meet 1e-28 with an octo-double horizon block (octo kernel exists at M 32 only). The two
bars stay. The share of machinery: both measurements use the same hp kernel, multidouble 10.5.1, and the same fixture;
the octo-double Jacobian is the same equations at higher precision, not an independent implementation.

## Not done
* P1 at M 96 (dense dd LU about 5 h by n^3 from `real`'s 183 s at M 32; no run). KS, KD, KG, K not rerun. The old
  branch's scaled solve is not ported.
* ND at M 96 / M 80 at the bars. At M 96 Im D 1/16 the lifted state's residual is 2.35e135 (kt 36), 7.2e12 (kt 42),
  1.3e75 (kt 48); not the horizon terms (ks 4..32) or centre terms (kc 60..160). Leg 3 (1/64 to 1/32) predicted first
  |dz|/|z| 5.8e-13, got 1.6e-8.
* The M 80 conjugate control: another job's benchmark (`codecbench-rc1/rc1focus.py`, 17:07 and 17:38 UTC) SIGSTOPs busy
  jobs; bash reports exit 147 and the foreground job is lost. Later runs were started with `setsid nohup` and finished.

## Wrong or open in the notes
* P1's `cr` and `newton` bars have failed since December; the issue's cause (forward error) holds for `newton`, and for
  `cr` only partly (above).
* The "diag" scripts: `s9_check.py` writes `s9_M32.json` into `hp/` when run from there (moved to out-1236).
* No note says that `dd_norm` is the max norm; D and D2 assumed the 2-norm (fixed in df2c1566).

## What M 256 at D 3.1 costs now
| item | measured |
|---|---|
| dd columns, one factor (22 blocks, n = 45058) | 38268 s at 8 threads, 2.7 GB (December); M 96: 1864 s loaded, 4 threads |
| ND, about 9 factors | about 4 days at 8 threads |
| memory | 3.64 GB peak (K clean f64 run, December); 1.57 GB at M 80 |
| disk | 294 KB per state; dense dd matrix 16 GiB (about 36 GB with copies), so no dense checks |

## Left before a merge
1. Your decision on the two bars (`cr` 1e-25, `newton` 1e-28): the port cannot meet them in dd at M 32 and neither can
   main.
2. ND at M 96 (D 3.5) at some Im D that gives a finite lift (about 0.05), with legs; kt 48 or more.
3. P1 at M 96; KS, KD, KG, K rerun on this build (build3 plus the regrouped sums).
4. M 256 at D 3.1: one dd factor at Im D <= 1e-4 first (about 10.6 h at 8 threads).
5. Review of the three ports (8154585b, e7346ae9, 732c1ad9) by someone who has not seen them.

## Proposed findings row (numerical evidence)
#1236 S16 step 2, 2026-12-23 (numerical evidence): complex-D port on main; `real` bit for bit; KD2 and ND pass at M 32 (D 4 + i/16); ND fails at M 80/96 (|F| 1.5e-18 in three legs at Im D 1/32); `cr` 6.7e-21 and Newton floor 4.96e-28 fail like main's real solver (2.9e-28..4.7e-28): dd rounding of the horizon block, raw I1236-dh610 bcd5b6d75.

## Proposed issue comment
Port of the complex-D doubled system onto main is on `wip/i1236-main`. At M 32: `real` is bit for bit, KD2 (dd staircase
factor) and ND pass with their controls, and D and D2 pass after a max-norm fix. P1 `cr` (6.7e-21) and the Newton floor
(4.96e-28) still miss their bars; main's real solver floors at 2.9e-28..4.7e-28 on the same state, and the doubled J's
Im quadrant is as close to an octo-double J as the real one. ND at M 80 and M 96 (D 3.5) fails: the lifted residual is
not finite at Im D 1/16, and three legs to 1/32 reach |F| 1.5e-18. M 256 at D 3.1 needs about 10.6 h per dd factor at 8
threads and 3.6 GB. Raw: I1236-dh610 at bcd5b6d75.
