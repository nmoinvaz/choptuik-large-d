# REPORT: a box of dimensions for the second echoing solution (#361)

## Verdict

**No box is certified here, so there is no D_0 yet.**

One dimension is certified: at D = 20002, the middle of [0, 1/10000] in e, `nk_point.py` closes with Z = 0.6614,
r = 2.23e-16, Δ = 1.4968676398979867 ± 8.9e-17 (the radius of the ball that holds the one zero). Its control exits 1.
The status is *certified* (computer-assisted: python-flint, FLINT, numpy's float64 products). No independent review.

The program, settings and commands for the box [0, 1/10000] (D ≥ 10002) are ready. Its 27 samples run on dh610 (t5).
t5 reports that sample 13 there gives the same Z, 0.6614.

## Constants of the first solution that were built in

Line numbers are at the base, fe1d615cd.

| where | constant | what it did at the second solution | option (default unchanged) |
|---|---|---|---|
| `nk_box.py:31` | ellipses 3 to 20 | too few for a short box | `--ell` |
| `nk_box.py:111` | rounding of X′, 20 K · 2.3e-16 · Σ‖X_k‖ | above 1 | `--xsum=small` |
| `nk_point.py:233` | `--tol` 2e-9 (already an option) | columns of 45 | `--tol=1e-14` |
| `nk_point.py:330` | V's rounding at e ≠ 0 as γ ‖X′A‖ Op | +1.8 on every column, Z = 2.44 | `--errv=weighted` |

`--rho`, the block and the start are taken from the command line.

## Forecast

| box | smallest D | K | Z | samples |
|---|---|---|---|---|
| [0, 1/10000] | 10002 | 9 | 0.94 | 27 |
| [0, 1/2000] | 2002 | 12 | 0.96 to 0.98 | 131 (99 with the smaller C) |

- Largest e_0 that should close with this block: about 7e-4 (D = 1430), with 131 samples (65 with the smaller C).
- One run at D = 20002 takes 5934 s on one thread and 5.55 GB here. A sample on another machine was not timed by me.
- These are forecasts. The node values come from single centers at D from ∞ to 502 (note, sections 4 and 10).

## Commits (branch wip/i361-second-box, base fe1d615cd)

| commit | title |
|---|---|
| e01cf0919 | nk_box: take the ellipse sizes of the middle sample from --ell |
| c877e4989 | nk_box_same: compare two box samples bit for bit |
| 434d0f467 | second_box_forecast_361: forecast the second solution's box |
| 5ed5402f0 | nk_box: add run, a box in one process with X' kept in memory |
| e098552f3 | nk_box: add --xsum=small, a sharper bound of the rounding of X' |
| 8d34348a6 | nk_box_join_point: join a box at e = 0 to a point certificate |
| 51dcde5f6 | nk_box: derive the bound of the rounding of X', and check it at K = 9 |
| 872e22a04 | nk_box: add --M2inv, the window the inverse is formed from |
| cfc66ad5d | second_box_plan_361: count the samples a box needs |
| 1e12c65c1 | second_box_reach_361: columns and ellipse bounds at loose centers |
| e323f028a | nk_box_join_point: also show the box's Delta apart from the first's |
| 1fa7e81da | nk_point: warn when --tol leaves too much of E's derivative |
| d5998020b | second_box_reach_361: solve E again at each center |
| 23acd2709 | A_all_second_box: the box's statement, settings and forecast |
| b58842676 | nk_point: add --errv=weighted, V's rounding by column at finite D |
| c0550ab92, 40933f462, 1b30b671c | t5's speedup of nk_point, rebased onto; the samples use 1b30b671c |
| 9e9f0211b to 1b94fe062 | A_all_second_box: rounding of V, samples' commit, forecasts, D = 20002 (5 commits) |
| b1c6f0733 | nk_box_join_curv: join with 1dde7ce1c's curvature, samples' tag kept |
| 7d357b604 | A_all_second_box: the join with the smaller bound of C |
| 60e15a4f9 | A_all_second_box: the control of the certificate at D = 20002 |

The note is `proof/A_all_second_box.md`. The raw output is folder `I361-361s2box` of the raw-data repository.

## Commands, exit codes, decisive lines

Run from `solver/inner_conv`. OPT is the samples' option line in `commands_box10002.md`.

### The certificate at D = 20002

| command | exit | decisive line |
|---|---|---|
| `nk_point.py c3_1.json 20002 90 41` + OPT's point options | 0 | CLOSES: one solution within 2.2e-16 of the centre; Z = 0.6614 |
| same + `--mutate=shift` | 1 | DOES NOT CLOSE: R = 2.94, Z = 0.6615 |
| same without `--errv=weighted` | 1 | Z = 2.4444 |
| same at `--tol` 2e-9 | 1 | Z = 45.0971 |
| `--M2=41`, `--M2=45` in place of 161 | 1 | cut terms dominate; no measure of the block |

### The program's checks

| command | exit | decisive line or control |
|---|---|---|
| `mem_check.sh` (first solution, one small sample: new, separate, origin/main) | 0 | 394 numbers bit for bit the same |
| same, `--mutate=ulp` | 1 | differ in z |
| `nk_box_xsum_check.py --xsum=small` | 0 | error 3.3e-6, bound 2.3e-5 |
| same, `--mutate=tight` | 1 | |
| `nk_point_errv_check.py` at D = 20002, small block | 0 | error 3.7e-4 of γ · weighted |
| same, `--mutate=short`, `small`, `tight` | 1 | |
| `nk_point_tol_check.py`; `--mutate=loose` | 0; 1 | the warning fires at 2e-9 only |
| `nk_box_join_point.py` on planted records | 0 | the point ball lies in the box ball |
| same, `--mutate=shift`, `same` | 1 | |
| `nk_box_join_curv.py join` on a planted box | 0 | Cauchy 1.293e13 CLOSES, new 1.957e12 CLOSES, check 0.991 |
| same, `--mutate=curv` | 1 | REFUSED: second difference 1.982 of the halved C |
| same, `--mutate=center`, `inverse0` | 1 | DOES NOT CLOSE |
| `second_box_reach_361.py --high0=0.6519`; `--mutate=noback` | 0; 1 | high 0.6518 against 0.6519 |

`python3 hp/delta_nodes.py 2 10002 20002 2002` (from the root) gives 1.4977121455, 1.4968676399, 1.5044555708.
The centers here have 1.4977121455464 at D = 10002 and 1.4968676398980 at D = 20002.

At the end: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`,
`check_csv_makers.py` and `solver/proof/check_la_sites.py` each exit 0. No CSV is added.

## Not done

- No `join` of the box. It is `nk_box_join_curv.py` on the samples of dh610.
- The box's controls `--mutate=center` and `inverse0` on real samples. Only on planted records.
- The e = 0 join and the separation from the first solution on the real box. `box.json` has to be written by hand from
  the `join`'s output, in the form of `data/nk_box1.json`.
- The note still says nothing is certified on a box. After `join`, its status, sections 4 and 7 need the box's numbers.
- D ≥ 2002: not run.
- The independent review.
- Disk: 252 MB in `out-361s2box` (104 MB of it old bit-test output in `trash/`, safe to delete), 198 MB worktree,
  58 MB raw worktree. That is at the 0.5 GB limit.

## Wrong in the notes, or in what I sent

- My first command list had no `--tol`: at the default 2e-9 no sample can close. Fixed (`--tol=1e-14`).
- My forecasts left out the rounding of V at e > 0 (1.8 on every column). Two D = 20002 runs of 1.6 h and 2.5 h and one
  4.4 h sample on dh610 were needed to see it. Fixed (`--errv=weighted`).
- My join command named `centre_36_m131.json` and `--r=1.3e-20`, a planted value. It takes `centre_36_big.json` and
  `--r=2.06e-16`.
- My first time estimate for an inverse (3 to 5 min, 1.5 GB) was wrong: 38 min and 6 GB at M2 = 161. `--M2=55` avoids
  it.
- `proof/A_all.md` section 7, "X′ in float64": right for the first solution; at the second its allowance is 1.39. Not
  edited.
- `proof/A_all_second.md`: nothing found wrong.

## Proposed findings row

Second echoing solution: certified at the one dimension D = 20002 (nk_point.py, Z 0.6614, r 2.2e-16,
Δ 1.49686763989799; control exits 1), no independent review. The box D ≥ 10002 is not yet certified: its samples are
running. It needs --xsum=small, --tol=1e-14 and --errv=weighted. [certified]

## Proposed issue comment

The second solution now has a certificate at one finite dimension, D = 20002: one solution within 2.2e-16 of the
center, Δ = 1.4968676398979867 ± 8.9e-17. Its control (ω moved by 1e-6) does not close. No independent review.

There is no D_0 yet. The box 0 ≤ 1/(D − 2) ≤ 1/10000 is being sampled. Three constants of the first solution's run had
to become options for it: the rounding of X′, the tolerance of E's derivative and the rounding of V. The first
solution's numbers are unchanged bit for bit on the sample tested.

| expected | result |
|---|---|
| D = 20002, `nk_point.py` with `--tol=1e-14 --errv=weighted` | closes, Z = 0.6614 |
| the same with `--mutate=shift` | does not close |
