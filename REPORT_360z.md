# #360 / #1326: Theorem A(3) at the zeros of the second, third and fourth echoing solutions

Machine dh170-fedora. Branch `wip/i360-echo-zeros`. Start 2026-12-23 12:59 UTC, report 23:10 UTC (cap 2026-12-24 02:59).

## Verdict

Theorem A(3) holds at all three zeros: the Krawczyk test passes and H0, H1, H2 and H3 hold at each, with the controls
firing and the frame test robust (6 of 6, smallest margin above +0.78). Status *certified*, assuming Braaksma's theorem
as at the fundamental zero. No hypothesis failed.

The boxes are far smaller than #1079's, because the real leg amplifies the box by 1e5 to 1e6: (1e-17, 1e-18) at the
second zero and Z1, (1e-23, 1e-23) at Z2. At #1079's boxes all three fail (margins about -1e4). H1 needs a smaller lemma
S radius than the default (rp 0.08, 0.07, 0.07 against 0.1). The M = 5 start data of the second zero verify; the box
run and the covering were not started.

| zero | A, w/w_inf | box (h, w) | Krawczyk margins | H0 | H1 (lemma S) | H2 | H3 rho_6a | frame |
|---|---|---|---|---|---|---|---|---|
| second | 3.7705945805, 1.1285925045 | (1e-17, 1e-18) | +0.892 +0.961 +1.000 +1.000 | N 98, 0.5286 | 0.6993 at rp 0.08 | 476 discs, slack +1.000e-11 | 0.04807 | 6/6, +0.892 |
| Z1 | 4.3241997713, 1.1262555495 | (1e-17, 1e-18) | +0.781 +0.899 +0.998 +0.998 | N 101, 0.6699 | 0.6138 at rp 0.07 | 710 discs, slack +9.992e-12 | 0.04263 | 6/6, +0.781 |
| Z2 | 5.0036163536, 1.4036514921 | (1e-23, 1e-23), r0 0.05 | +0.904 +0.962 +1.000 +1.000 | N 213, 0.4336 | 0.8179 at rp 0.07 | 747 discs, slack +1.000e-11 | 0.06982 | 6/6, +0.904 |

Every ± here is a rigorous enclosure (the box of the Krawczyk test) or a relative margin of one box run. None is a
spread over fit choices.

Step 1 (refine) moved the table values by 2.3e-7 to 5.0e-7 (limit 1e-5): second (-4.2e-7, -5.0e-7), Z1 (-2.3e-7,
-4.5e-7), Z2 (+3.5e-7, +4.9e-7).

## Commits on `wip/i360-echo-zeros` (on main 635a6c16)

| hash | what |
|---|---|
| 08912998 | refine of the three zeros; `lemma6b1_cover_M3_rp.py` |
| 758f982c | `CERTIFY_M_R0` in `certify_M.py`; refine of the second zero again |
| 74eef60e | refine of Z1 and Z2 again |
| 61dfa933 | box and point runs of the second zero and Z1, logs |
| 201c9516 | box and point runs of Z2, logs |
| dbea18a8 | hypothesis runs `lemmas_M_runs/echo_zeros_M3/`, `excited_echo_zeros_M3.py` |
| ade99bff | Z1's covering, sets and frame runs |
| 57bbc359 | `data/excited_echo_zeros_M3.csv` |
| 9a5a35c0 | `proof/A_lemmas_M.md` 7.2 (also SOFTWARE.md's folder count, from `make_doc_index.py write`) |
| 0b459cda | 7.2 says which zero it calls the second |

## Commands and results

Python is `venv-m937`, one thread, `nice -n 10`, `CERTIFY_M_NTAY=28 CERTIFY_M_NJAC=16`, 256 bits, no `--hier`.

| step | command | exit | decisive line |
|---|---|---|---|
| refine, three zeros | `certify_M.py refine 3 --p=<p> --iters=2 --tag=e2b / ez1b / ez2b` | 0 | g(p^) radius 8.3e-25, 1.3e-23, 1.2e-20 |
| box and point runs | `certify_M.py` box run (grid.sh), then `krawczyk` | 0 | second +0.892 +0.961; Z1 +0.781 +0.899; Z2 +0.904 +0.962 (r0 0.05) |
| controls | `certify_M.py controls` (C0 to C8) | 0 | all "expected ..., got ..." OK at each zero |
| recheck | `certify_M_recheck.py`, then with `--mutate` | 0, then 1 | same margins; the mutation is rejected, at each zero |
| selftest | `certify_M_sys.py selftest`, `--mutate=coupling` | 0, 1 | |
| start check | `certify_M.py startcheck 3` (Z2: `CERTIFY_M_PREC=512`), `--mutate` | 0, 1 | |
| crosscheck | `certify_M.py crosscheck 3`, `--mutate` | 0, 1 | AGREE at 7.1e-13, 1.6e-13, 2.3e-12 (Z2 at r0 0.05: 8.2e-12) |
| H0 | `h0.py` (second start-data call over p^ +- 1e-9) | 0 | eta_der 5.13e-08, 7.46e-05, 2.45e-36 |
| H1 | `lemma6_sector_M.py --box=1e-6 --x=<p^>` (rp 0.08, 0.07, 0.07), mutation series | 0 | ALL CHECKS PASS; lemma S false under the mutation |
| H2 | `lemma6b1_cover_M3_rp.py check --x=<p^> --h=1e-11` | 0 | LEMMA 6b_1 CHECK: PASS, 22 / 27 / 28 rows |
| H2 planted | `c1check`, then `mutate --j=11` | 0 | PLANTED TRUTH True; sign mutation certifies 0 of 12, 0 of 23, 0 of 23 discs |
| H2 gluing | `check --drop=5,6`; `check --mutate=droprow:0` | 3, 3 | FAIL with the tile dropped (5, 6) and the first row dropped, at each zero |
| H2 sets | `theorem_A_sets_M.py --M=3 --cert=<box> --ray=`; `--mutate=centre`; `--selftest` | 0, 1, 0 | HOLD, slack +1.000e-11 / +9.992e-12 / +1.000e-11; FAIL (2); PASS |
| H3 | `lemma6_jump_M.py --x=` | 0 | rho_6a 0.04807, 0.04263, 0.06982; partial (9 x 11) and swap mutations fail |
| frame test | `review_1079/perturb_box.py`, `REVIEW_PERTURB=qr`, `REVIEW_SEED=1..6` | 0 | 6 of 6 pass at each zero; the perturbed content differs per run |
| table | `python3 excited_echo_zeros_M3.py`; `--check` | 0, 0 | 3 rows equal the rebuild |
| table mutations | `--check --mutate=margin`, `sha`, `frame`, `rho` | 1, 1, 1, 1 | "refused, failed: Krawczyk test", "differs from the rebuild", "frame test", "rho_6a" |
| lints | `wrap_prose.py --since origin/main`; `proof_status_lint.py`; `check_links.py`; `make_doc_index.py write` then `check`; `check_la_sites.py` (solver/proof); `check_csv_makers.py` | 0 each | 0 of 165 files gained long prose lines; 1710 links, 0 broken; check: pass; 2327 sites, 0 left; 299 CSVs |
| M = 5 pilot | `h0m5.py` over p +- 1e-9 (second zero, harmonics from raw `I1272-mac-mp/m5/zero.json`) | 0 at r0 0.0622, 1 at r0 0.05 | N 138, contraction 0.4356 (Cauchy box 0.4370), sup eta 6.68e-24; r0 0.05: "fixed point not verified" |

Boxes that failed, as a sequence: second (1e-12, 1e-13) -10118 / -3986; (1e-18, 1e-18) -0.080 / +0.609. Z1 (1e-12,
1e-13) -19736 / -8199; (1e-17, 1e-18) on the first centre -432 / -801. Z2 (1e-18, 1e-18) -8577 / -3787; (1e-22, 1e-22)
passes at +0.084 / +0.651 and was not taken as the record. The table is in 7.2.

## Not done

- No M = 5 box run, covering or H1 at the second zero (not started, as told). 7.2 says what they need: a box of about
  1e-23 or smaller (an estimate from M = 3, 5 decades below the fundamental's), the covering at about 1000 to 1500 discs
  and 25 to 50 h of process time (an estimate), and lemma S's rp unknown.
- No rerun on another machine or another build. The stored files are from x86-64 Linux, python-flint 0.9.0, FLINT 3.6.0.
  The fpm hash is 24f385393086c3a8; #1079's was 589e5a810bc50289. I did not look into the difference.
- Why (1e-18, 1e-18) fails at the second zero with the same radius of Y Dgt (0.54) as the passing (1e-17, 1e-18) is not
  known.
- Z1's covering was built on the centre from before the last refine, 4.3e-15 away in A, inside the covering's 1e-11.
  The sets check was run on the record's box, and it holds.
- The covering's large outputs, the failed attempts' boxes and the frame-test boxes are in `/home/nathan/Source/out-360z`
  (49 MB) for t5 to push as raw `I360-dh170/echo_zeros/`. 7.2 cites that folder.

## Wrong or odd in the notes, and what I added

- 7.1 calls the zero at A = 3.5265 "second zero". 7.2 uses "second" for A = 3.7706, as the task does. I added a sentence
  to 7.2 saying so; 7.1 is unchanged.
- The default rp = 0.1 of `CONF[3]` does not close lemma S at any of the three zeros (1.2016, 21.98, 1.58e18). §6 and 7.1
  do not say the default is specific to the fundamental zero.
- `certify_M.py refine` ends on an H step and leaves g(p^) at 1e-11 to 1e-15, too large for h = 1e-17. A second
  `refine --p=<p^> --iters=2` is needed. Nothing in the notes says so.
- `startcheck 3` at r0 = 0.05 fails at the default 256 bits (rounding 8.7e-76 against rigorous radius 9.5e-95) and passes
  at 512 bits. A property of the check, not of the certificate.
- Added by me, each named in 7.2: `solver/proof/lemma6b1_cover_M3_rp.py` (sets `CONF[3]`, `START_R0[3]`, `--discs`),
  `CERTIFY_M_R0` in `certify_M.py` (default unchanged), `solver/proof/excited_echo_zeros_M3.py`. `make_doc_index.py
  write` changed SOFTWARE.md's folder count (193 to 195). README.md and the papers are untouched.

## Forecasts

In `/home/nathan/Source/out-360z/forecast.md`, scored at the end. The largest miss: the box. I forecast a pass at
(1e-12, 1e-13) for the second zero (65%) and Z1 (50%); all three fail there, and the records need 1e-17, 1e-17, 1e-23.
H1 at the default rp (75%) also missed. The H3 and frame-test forecasts hit.

## Proposed findings row

*certified*: Theorem A(3) at M = 3 holds at the zeros of the second, third and fourth echoing solutions (A 3.7706, 4.3242, 5.0036): boxes (1e-17, 1e-18), (1e-17, 1e-18), (1e-23, 1e-23), H0 to H3 and the frame test (6 of 6) pass; needs rp 0.08/0.07/0.07 for lemma S. Assuming Braaksma. Raw I360-dh170/echo_zeros.

## Proposed issue comment

Theorem A(3) is certified at M = 3 at the zeros of the second, third and fourth echoing solutions, assuming
Braaksma's theorem. Details in `proof/A_lemmas_M.md` 7.2 and `solver/proof/data/excited_echo_zeros_M3.csv`. The boxes
are much smaller than #1079's because the real leg amplifies a box by 1e5 to 1e6, and lemma S needs a smaller radius than
the default.

| zero | box (h, w) | Krawczyk margins | H0 | H1 | H2 | H3 rho_6a | frame test |
|---|---|---|---|---|---|---|---|
| second (A 3.7706) | (1e-17, 1e-18) | +0.892 +0.961 +1.000 +1.000 | N 98, 0.53 | 0.699, rp 0.08 | 476 discs | 0.0481 | 6 of 6 |
| Z1 (A 4.3242) | (1e-17, 1e-18) | +0.781 +0.899 +0.998 +0.998 | N 101, 0.67 | 0.614, rp 0.07 | 710 discs | 0.0426 | 6 of 6 |
| Z2 (A 5.0036) | (1e-23, 1e-23) | +0.904 +0.962 +1.000 +1.000 | N 213, 0.43 | 0.818, rp 0.07 | 747 discs | 0.0698 | 6 of 6 |

The M = 5 start data of the second zero verify at r0 = 0.0622 and fail at 0.05. The M = 5 box run and covering were not
started.
