# Triage of the next oldest open tasks, batch 4 (2026-12-18)

This is a triage note, not for main. Read-only; main at ea65c4a5; raw fetched 2026-12-18 17:38 UTC (origin/main
f810a49bb). Nothing posted, edited, labelled or closed. All 15 issues were opened by nmoinvaz and every comment on them
is by nmoinvaz, so there is no outside comment to treat as data.

## Runs

Desk checks only, each under a minute, on files of main, raw (read by `git show origin/main:...`, no pull) and GitHub.

| check | result |
|---|---|
| `python3` over `hp/data/delta_all.csv`, kinds in D 74–400 | 173 `direct` rows (largest err 9.9e-20) and 194 `ladder_fit` rows (largest err 3.6e-18); no other kind. Whole table: dd 1263, pinned 835, direct 195 (D 74–50000), ladder_fit 196 (D 217.13–5656.85), qd 56 |
| the same table at D 10⁴–5×10⁴ | the D 50000 row's state is `I1098-mm5/ladder/D50000/record/release_ls_h19_D50000.0000.npz`, err 2.2e-25; no D 10⁵ row yet |
| `python3` over `hp/data/delta_tilted_lowD.csv` | 113 rows, lowest D 3.00884375 (last change 77332426, 2026-12-17); 69 `best` rows below 3.01125, at D 3.00884375–3.011, all M 320, all `clean` |
| `git cherry -v origin/main origin/wip/i1135-prop3u` | 87bc1387 and 326a0674 merged as 5126efc9, 984c9926 as d3dc6a30 (both 2026-12-04); `lean.yml` (lake build and `review/ci_review.py`) passed on main b736fadb, which contains them, 2026-12-05 02:55 UTC |
| `grep` of `proof/FORMAL.md` rows 5, 6, 7, 21 | all four read "done (#1135)" |
| `gh pr view 216 217 --repo nmoinvaz/multidouble`, `gh release list` | both NTT PRs merged 2026-11-30 17:04 / 17:03 UTC; releases 5.3.0 (20:44 UTC) and 6.3.0 (21:01 UTC) |
| `gh run view --job 154759833031 --log` (multidouble, `Ubuntu x86_64 AVX-512`, 2026-12-18) | `cargo test --release` ran on an avx512f runner: 37 `test result: ok` lines, among them `series::ntt::tests::controls_are_caught ... ok` |
| raw `I1162-dh610/tailP/rls.log`, `job_rc.log` | last line: h13 outer 0 inner it 2, \|F\| 1.33e-22 → 1.29e-22 at λ 0.03125; `tailP rc 124 22:29` |
| raw `I1098-win2/ladder/D100000/d100000_resume2_win2.sh`, `tail_r2/rls.log` | D 10⁵'s resume pins `COMMIT=16166226`; h21 released, h23 outer 0 started 00:45:19 UTC (ad0f90a7d, 2026-12-17) |
| `grep HP_TEAM hp/src/form_s.rs` | still opt-in: `HP_TEAM=1`, "off otherwise" (lines 186–190) |

## Table

| # | class | evidence | what remains | h |
|---|---|---|---|---|
| 1109 | OWNER | stage 1 done: onset at D ≈ 11 in two k_c families (F302), the pair unpinned at D 16 (F308) and at k_c 127, D 23 (F159); stage 2 never started; the routes tried since all fail at k_c 127 (F305, F319, F325, F371) | decide the ℓ = 1 D 23 cluster (question 1) | 0 or days |
| 1111 | DONE | stage 1: F311; stage 2: F304 (k_c 55 passes), F305 (k_c 127 fails); code `solver/matter/ell_orth.py`, note `matter/ELL_ORTH.md` (f5cc0f47); follow-ups #1115, #1116 closed | nothing | 0 |
| 1112 | DONE | five cases ran (2026-11-28): δ +5.3e-4, +1.9e-3, −3.0e-4, −1.8e-5, and no sign change; F310; ELL_EIG.md tabulates them; source settled by #1115 (F319, F325) | nothing | 0 |
| 1121 | DONE | NTT merged (multidouble #216, #217) and released in 5.3.0 and 6.3.0 on Nathan's word (comment 7266091049); hp pins multidouble 10.4.0 (`hp/Cargo.toml:28`); the owed AVX-512 tests ran in multidouble's CI today | nothing; stale `running` label | 0 |
| 1128 | HELD | "For later (Nathan, 2026-11-30)" in the body; depends on #89 (open, last comment 2026-11-08); Q1's bound is sketched in notes/LIT_GAPS_DSS.md:417–419 | Nathan picking it up | — |
| 1135 | PAUSED | paused 2026-12-03 (comment 7383071889); its rows 5, 6, 21 are done (FORMAL.md); the pause branch is in main (5126efc9, d3dc6a30) | close for its scope, Prop. 3's uniformity stays paused (question 2) | 0 |
| 1138 | SUPERSEDED | cheaper squares shipped: the NTT (multidouble 5.3.0, PR #216), half-term squares (7.5.0, PR #284), kept transforms (8.2.0, PRs #293, #295); no far point is queued on a build that has them | nothing | 0 |
| 1139 | HELD | "speed work is paused" (body); item 1 not done, item 2 in part (multishoot PR #116, measured at low D only), item 3 still opt-in | a far point past D 10⁵ (question 3) | — |
| 1146 | DONE | rule, controls and scored predictions in raw `I1146-mac/`; F408, F410, F479; the D 50000 record took the h19 state (`delta_all.csv`, F451) | nothing; stale `running` label | 0 |
| 1147 | OWNER | premise failed (F371): hp has only the ℓ = 0 fields | part of question 1 | 0 or days |
| 1162 | DONE | steps 1–4 done (closing 7372157189, F413); the tail run from P stalled at the floor (raw `I1162-dh610/tailP`, rc 124); D 10⁵ resumed from its own chain | only if a far point past D 10⁵ is planned (question 3) | 0 |
| 1177 | DONE | every D 74–400 row is direct or ladder_fit (Runs); F444, F458, F460, F464, F480, F552; main 9fb024bb | nothing | 0 |
| 1196 | DONE | its result (raw `I1196-sprite/`, 7e22bb787) and its decisive next test, run as #1199 (closed 2026-12-05): F467, the pair belongs to the x chart | a findings row for #1196's own law (Mac item 3) | 0.2 |
| 1201 | MAC | verdict "finite", not validated (F466, F497, F498, F538); its open point (D ≈ 3.010) is now passed: 69 rows below 3.01125 | blind check of the 2026-12-11 fits on the new rows, then close (Mac item 1) | 1 |
| 1204 | DONE | steps 1–2: no collapse to ε 0.031 (F463); step 3 was conditional on a collapse | nothing; optional extension to ε 0.0088 (question 4) | 0 |

## #1109: where the ℓ = 1 selection pair stops being pinned (OWNER)

**State.** Stage 1 ran on mm5 and macm3 on 2026-11-28 (raw `I1109-mm5/`, `I1109-macm3/`).
- The control at D 7 passed (Gauss–Newton |dΔ| 7.96e-18), and D 16 reproduced #1105's U_w^T F to 0.07% and 0.03%.
- The onset is at D ≈ 11 in both k_c families that reach it: first |dΔ| above 1e-6 at D 11.0 for k_c 31 and 47 (F302).
- At k_c 127, D 23, λ₁ moves +0.785 per unit Δ along R0's weak vector (w01 0.787, w10 0.784; comment 7236068437). The
  nonlinear elimination stopped at outer 1 (|U_w^T F| fell 1.003×), and its iterate's λ₁ moved −5.27e-3, 2.75 times
  the linear estimate (comment 7236705763). F159 records the linear step (ΔΔ −0.020), F308 the D 16 reading.

**Stage 2 (a formulation that pins the pair) was never started.** What the cluster tried instead, mostly at k_c 127, D 23:
- #1111's near-solution drop works at k_c 55 (F304) and has no gap at k_c 127 (F305).
- #1115's double-double refinement leaves the roots ≥ 5.3e-3 apart (F318). The weak (9.9e-7) and null (2.3e-7)
  coordinates carry it (F319), and λ₁ moves 1e7 to 1e11 times a state change below 1e-12 (F325).
- #1116 puts the cause in the background's precision (F316); #1147 found hp cannot supply an ℓ = 1 background (F371).
- #1127: the two weakest directions are the centre datum d (F345), not the mass mode.

#1025 closed today (comment 7845946144, F718) and names #1109 as one of the questions that continue past D 20;
matter/ELL.md §9 (lines 468–484) does the same. λ₁ is not asymptotic by D 23, so a pinned λ₁ at D 23 would no longer
decide λ∞(ℓ = 1) either (batch 3, #1044).

**Options.** (a) #1147's route: the ℓ-multiplet in hp's `Dss` (a fifth field ψ, NF 5, NL 2, NR 3; checks: the ℓ = 0
reduction and the D = 4 ℓ = 1 value, ELL.md §5), then the pair's s/s_max and two re-solves at D 16 as stage 2's bar.
Days of kernel code, then runs sized by a pilot. (b) Close #1109 and #1147 as not planned, with ELL.md §9 and the
findings above as the record. (c) Leave both open, labelled blocked.

**Recommendation: (b),** together with the other ℓ = 1 D 23 issues (question 1). The `running` label is stale since
2026-11-28 08:37 UTC.

## #1111: the mode determinant in double-double, and a root without the ladder (DONE)

**Draft closing comment.** Closed as done. Stage 1 (mm5, raw `I1111-mm5/`): the double-double determinant at k_c 55,
D 16 gives ln|det M(2.238)| −1591.07158 for K35 and −1591.88364 for chord-all, 0.812 apart for states 2e-10 apart, with a
spread of 3e-12 over the five LU variants; the hionly control fired (comment 7231937181). So the sensitivity is the
discrete operator's, not float64's; at k_c 127 on macm3 the full double-double determinant agrees with the hybrid to
0.26% (raw `I1111-macm3/`, F311). Stage 2 (raw `I1111-mac-s2/`, code
`solver/matter/ell_orth.py`, note `matter/ELL_ORTH.md`, both in main since f5cc0f47): removing the 44 near-solutions gives
λ₁ 2.2449455100 and 2.2449455094 at k_c 55, D 16, 6.6e-10 apart (bar 1e-5; det M ≥ 3.4e-3), and the planted control
moved λ₁ by −5.9e-11 (bar 1e-6) (F304). At k_c 127, D 23 the near-solutions have no gap: ρ_next/ρ_at_cut 4.9–6.0 against
a bar of 100 (macm3, raw `I1111-macm3-s2/`; dh170, raw `I1111-dh170-s2/`, 1.56–1.68), and the root depends on the cut
(F305). The follow-ups #1115 and #1116 are closed (matter/ELL_EIG.md, ELL_COLL.md).

## #1112: chord re-solves at k_c 127, D 23 (DONE)

**Draft closing comment.** Closed as done. All five cases ran on 2026-11-28 (raw `I1112-macm3/`, `I1112-win/`,
`I1112-dh610/`). Each chord map had its target step count, and every control map gave another:

| case | state, map | δ |
|---|---|---|
| (i) self-control | R0 on its own 4179 steps | +5.31e-4 |
| (ii) | R0 on R1's 5847 steps | +1.94e-3 (against R1's own root) |
| (iii) reverse #1110 | R2 on R0's 4179 steps | −3.01e-4 (against R0's root) |
| (iv) self-control | R2 on its own 8351 steps (the chord kept R2 unchanged) | −1.81e-5 |
| (v) | R1 on R2's 8351 steps | no sign change in [0.08, 0.17] |

A chord step of 8.1e-13, all in the strong band, moved λ₁ by 5.3e-4 (i); with a map change, 2.1e-9 moved it by 0.07
(iii) (matter/ELL_EIG.md, its table of #1112's cases). The scatter's size is 3e-4 to 1e-2 (F310). Its source was
settled by #1115: after double-double refinement the strong band no longer differs and the roots stay ≥ 5.3e-3 apart,
so the free weak and null coordinates carry it (F318, F319, F325). The machine labels are stale.

## #1121: the 32-bit NTT in relaxed series products (DONE)

**State.** Checks 1 and 2 passed and checks 4 and 5 missed their bars (comments 7263260621, 7265963542). Nathan then
decided to merge with the scratch cut and the edge table: "13.6% faster at D 100000's gated state, at 1.057x the tiled
path's memory, with bits equal to N" (comment 7266091049, 2026-11-30 01:23 UTC). PRs #216 and #217 merged at 17:04 and
17:03 UTC, and 5.3.0 and 6.3.0 were released at 20:44 and 21:01 UTC. `hp/Cargo.toml:28` lists "5.3.0: ... products past
2^13 terms by a 32-bit NTT (PR #216)", and hp now pins multidouble 10.4.0.

**The one owed item is met by a later tree.** The decision left the AVX-512 runtime tests on the final tree to the
laptop. Raw `I1121-laptop/` holds runs at 818a29e, 17bd785 and 51c752a only, before the scratch cut. Today's multidouble
CI job 154759833031 ran the full test suite on an avx512f runner, NTT tests included (Runs).

**Draft closing comment.** Closed as done. The NTT for relaxed products longer than 2^13 terms is in multidouble since
5.3.0 and 6.3.0 (PRs #216, #217, 2026-11-30), on Nathan's decision of comment 7266091049. At D 100000's gated state its
wall time was −13.6% against the tiled path's (C/A 0.864 at ks 100600 on dh370), at 1.057× the peak memory, with bits
equal to the first NTT build (0 of 577 entries differ). The bars of checks 4 and 5 were missed as written (0.97 and 0.84 against
0.50 and 0.70; 1.057 against 1.05) and are not changed. Exactness against a big-integer convolution and the three
controls passed on NEON, portable, SSE2, AVX2 and AVX-512 (raw `I1121-laptop/`, `I1121-win2/`, `I1121-mac/`), and a
later tree's tests pass on an AVX-512 CI runner (multidouble job 154759833031, 2026-12-18). D 50000 was not restarted on
it, and D 100000's tail runs its earlier kernel (16166226). hp's main build has it.

## #1128: a D-uniform proof estimate from form S (HELD)

**Held by an owner decision:** the body opens "For later (Nathan, 2026-11-30)" and says "Not started. No machine and no
helper assigned." It depends on #1126 (closed 2026-11-30) and #89 (open, labelled `subagent`, last comment 2026-11-08).

**Premise, checked.** (n − 1)‖L⁻¹‖₂ is 0.9987–0.9998 at D 68.08, 0.9994–0.9999 at D 100 and 0.9999–1.0000 at D 226.13 and
263.60 (notes/LIT_GAPS_DSS.md:226–231, in main since 98a8b38d). #1126's factored form needs order 138 at D 10³ and 136 at
D 10⁵ (notes/FACTORED_FORM_S.md:15), close to the issue's "about 136 terms at every D".

**Question 1 has a route in the notes.** LIT_GAPS_DSS.md §5 lead 5 (lines 417–419): ‖L⁻¹‖ ≤ 1/(n − 1 − ‖q‖) in a
weighted ℓ¹ Fourier norm, since ω∂_θ − (n − 1) is diagonal there with |ikω − (n − 1)| ≥ n − 1. Two hypotheses are left
unstated there: the weight must be submultiplicative for "q acts with at most its own norm", and ‖q‖ < n − 1 must hold on
the solutions, which is the D-uniform statement still to be shown.

**What would end the hold:** Nathan assigning it, or the proof work (#89; the Lean lemmas paused under #1135) restarting.
No action now.

## #1135: Lean, Propositions 1 and 2 and route 3 (PAUSED)

**Paused by the owner:** "Paused (Nathan, via t5), 2026-12-03 15:24 UTC" (comment 7383071889).

**The issue's scope is done.** proof/FORMAL.md marks rows 5 (Proposition 2's connection formula), 6 (Proposition 1 and
Lemma B1(M)) and 21 (route 3's tail and head) "done (#1135)", and rows 7–9, 12–16 too.
Findings F344, F346–F356, F358–F362 and F390.

**The pause comment's "Nothing merged" is out of date.** Its three commits are in main: 87bc1387 and 326a0674 as
5126efc9 (the four breaks now fail in their proofs; the coverage sentence at proof/FORMAL.md:179–180), 984c9926 as
d3dc6a30 (`lean/wip/Proposition3Bdd.lean`). The full ci_review the pause stopped ran in CI on main b736fadb and passed
(Runs). Still unfinished: `control_unbounded_if` in that file (its last `ring` fails), its MustFail and Axioms files, the
independent check and the paper text. The file is not imported by `DSS.lean`, so `lake build` skips it.

**Options.** (a) Close #1135 as done for its scope and file Proposition 3's uniformity in n as its own issue, labelled
paused, pointing at `lean/wip/Proposition3Bdd.lean`. (b) Keep #1135 open and paused as it is.

**Recommendation: (a)** (question 2). Draft closing comment: Closed as done. Rows 5, 6 and 21 of proof/FORMAL.md, the
issue's scope, are proved in Lean, with rows 7–9 and 12–16 besides (F346–F353, F355, F359, F361, F362,
F390); the corrections found on the way are F344, F354, F356, F358 and F360. The ci_review coverage rule (every theorem printed and broken, or listed) is in main
(2b4a4457, 5126efc9), and Lean CI passed on b736fadb. Proposition 3 with tails that vary with n is in
`lean/wip/Proposition3Bdd.lean`, unbuilt and paused since 2026-12-03, and moves to #<new>.

## #1138: cheaper squares in the end-of-order relaxed steps (SUPERSEDED)

**State.** The body names two cuts: split the long tasks, or a cheaper product for the squares. The cheaper product
shipped three times since, by `hp/Cargo.toml:28`: the NTT past 2^13 terms (5.3.0, PR #216, #1121), the square of a
series from half its terms (7.5.0, PR #284), and the relaxed products' block transforms kept between squares (8.2.0,
PRs #293, #295; PR #293 measures −6.1% to −11.1% on whole octo-double relaxed products). The acceptance it asked for, a
D 100000 residual ratio against 437439bf, was never measured, and no far point runs a build with these: D 10⁵'s resume
pins 16166226 (Runs).

**Draft closing comment.** Closed as not planned: superseded. Cheaper squares for the relaxed products went into
multidouble as the NTT (5.3.0, #216; #1121), half-term squares (7.5.0, #284) and kept block transforms (8.2.0, #293,
#295), and hp's main build pins 10.4.0. The far-point measurement this issue asked for was not made: D 100000's tail runs
its 16166226 kernel, and no later far point is planned. A new far point would measure the residual on main's build.

## #1139: horizon block first, repeated work, the HP_TEAM default (HELD)

**Held by its own terms:** "Not scheduled: speed work is paused" (body, 2026-12-01).

**The three items today.**
- The horizon block first in the residual's task order: none of multishoot's last 200 merged PRs names it (titles
  searched for order, first, horizon, schedule).
- Work repeated between calls: in part. multishoot PR #116 keeps each thread's Taylor work between evaluations; its
  measurement is −6.3% of a block Newton call's time at 320 harmonics on AVX2, not at a far point.
- `HP_TEAM=1` as the default: still opt-in (`hp/src/form_s.rs:186–190`). #1124's timings predate the rebase onto #1137,
  and D 100000's qd rows were never run (comment 7302727782).

**What would end the hold:** a far point past D 10⁵, which would run main's build. None is planned in #1098's comments
(the last, 7443337741, gives predictions at D 10⁵ and 10⁶ only). Question 3. If none is planned, close as not planned.

## #1146: a stop rule for the far points' releases (DONE)

**State.** t5d built the rule (`stop_rule.py`, three controls fired) and scored it live at D 50000 (raw `I1146-mac/`,
README sections by date). The `running` label is stale: the last comment is 2026-12-05 02:26 UTC.

**Draft closing comment.** Closed as done. The rule and its controls are in raw `I1146-mac/` (live_0203 to live_0303c).
Verdicts: D 10000 and 20000 stop after h17; D 50000 stopped after h21 by rules (a)–(c) (F410), after h19's shift of
4.1e-26 had failed rule (b) (F408). h23 then rose 6.38 times h21 (comment 7388290368), and a hindcast across D is no safe rule
either (F479, #1223). The pending −4.11e-26 that the rule carried in Δ was h19's true step: taken by the h19 fix
(raw `I1146-mm5/h19fix2/`, next step 1.1e-38), while h21 and h23 made the state worse. The D 50000 record uses that h19
state: Δ 1.644101239472611795919200 with err_sum 2.2e-25 (`hp/data/delta_all.csv`, F451). The far points were not cut
short: D 10000 and 20000 had already run past their stop (at D 10000 the stages past it took 4.2 h and no step, comment
7350335338), and D 50000 ran to h23.

## #1147: λ₁ on hp's double-double background (OWNER)

**Premise failed** (comment 7350583761, F371). λ₁ at k_c 127, D 23 is a mode of the ℓ = 1 multiplet's own critical
solution (Δ 1.17432292, raw `I1115-macm3/in/l1kc127k035w2.jsonl`), not of the ℓ = 0 solution hp solves (Δ 2.05460417 at
D 23.043278, `hp/data/delta_all.csv`). hp's `model.rs` has four fields, no ψ. Steps 1–3 and the controls were not run.

The way to test the question needs a new hp kernel (#1109's option a). That is question 1. The machine labels
(macm3, mac, dh370) are stale.

## #1162: the far points' start from the state extrapolated in 1/n (DONE)

**State.** Steps 1–4 and the acceptance were reported (closing summary 7372157189). The follow-on, recommended task 1
(the D 20000 h13 stage from the extrapolated start P), ran on dh610 and stalled at the floor: |F| 1.33e-22 → 1.29e-22 at
λ 0.03125, then the 24 h cap (raw `I1162-dh610/tailP/`, rc 124). The floor fix (`--nk_floor_stop`, `wip/i1098-nk-floor`
1919358b) is not on the far points' branch, and moving it there "waits on Nathan's word" (#1098 comment 7421713100).
The decision the issue informs, how D 100000 starts, was made otherwise: D 100000 resumed from its own h13 state (Runs).

**Draft closing comment.** Closed as done. A degree-2 fit in 1/n through D 10000, 20000 and 32000 predicts D 50000's
released state to 7.1×10⁻¹¹ per block, relative to the block's largest value (p1 k15 and k17 not predicted); the error
follows c₃|ω| to 9%, which puts a D 100000 start at 1.2×10⁻⁸ or less per block except p1 k13 (3.8×10⁻⁸) (raw `I1162-mac/`,
code `hp/i1162/`, notes/FAR_D_SCRIPTS.md; F413). From that start one Newton step of the h13 system is 380 to 439 times
smaller (F413). The tail run from P at D 20000 (raw `I1162-dh610/tailP/`) stalled at the inner floor that
`--nk_floor_stop` ends, and was capped, so whether the h13 outer steps shrink is not measured. D 100000 resumed from its
own chain. Reopen with that run, on the floor fix, if a far point past D 10⁵ is planned.

## #1177: direct solves where the table had only fits (DONE)

**Premise, checked against today's table:** every row of `hp/data/delta_all.csv` in D 74–400 is a full solve (173) or
the ladder fit's value (194); no fit, series or chain row is left there (Runs).

**Draft closing comment.** Closed as done. Step 1 (comment 7425096288): the weak pivot is the order-130 formulation's, with
a fold of that truncated system at D* 259.9033; the full form S system has none (F458). Step 2: pilots in the band at
D 255.055, 258.068 and 259.8994 met the ladder's prediction to 1.6–2.0×10⁻²² (F444); below D 250 at D 245.64, 228.13 and
216.13 every bar was hit (raw `I1177-mm5/below250/`). Step 3: the band's 138 weak-pivot rows were replaced, 4 by full
solves and 134 by the ladder fit (F460, main 9fb024bb), then the rows of D 246.26–252.61, the series rows of D 260–390
and three held-bias rows (F464). Held-out solves at D 253.068, 256.5686 and 330 came 0.0009 E, 0.0019 E and 0.085 E
from the fit. The full solves at D 100–206 (F480) and #1220's M 64 points (F552) removed the last chain_fit rows. Today
D 74–400 holds 173 direct rows (err ≤ 9.9×10⁻²⁰) and 194 ladder_fit rows (E ≤ 3.6×10⁻¹⁸).

## #1196: Taylor discs about real points in the sonic valley band (DONE)

**State.** The sprite's result (comment 7439353009, raw `I1196-sprite/` 7e22bb787) answered steps 1–4 with the verdict
"undetermined" and named the decisive next test: discs in LOW_D_SONIC's warped chart at D 3.04
(`REPORT_full.md`:357). That test ran as #1199, closed 2026-12-05: "the pair of Taylor-disc singularities that reaches the
real axis at the sonic closing belongs to the x chart: in the warped chart the radius at the same points is 10x larger"
(F467, raw `I1199-sprite` b7c11e19d). F465 (#1200) adds that the family is smooth through the closing, and F436 that it
continues past it.

**Draft closing comment.** Closed as done. Raw `I1196-sprite/` (7e22bb787): the nearest singularity of a disc about a
real point from D 3.1 to 3.04 is a conjugate pair at x_a ± iR with R ≈ 0.11 g/ω, g = min c − x, at every x_a. At the
valley R shrinks with the gap, 1.3×10⁻⁴ (D 3.1), 1.5×10⁻⁵ (3.05) and 4.6×10⁻⁶ (3.045); z − c² has no zero where the data
can be evaluated. Those radii are estimators, floor-limited in float64. The test this left open, discs in the warped
chart, is #1199's: there the radius is 10 times larger and stays finite, so the pair is the x chart's wall, not a
singularity of the family (F467). The family is smooth through the closing (F465).

**Gap.** #1196's own law (R ≈ 0.11 g/ω) has no findings row; only F467 records the follow-up (Mac item 3).

## #1201: which law Δ follows as D → 3 (MAC)

**State.** Three readings by the registered rule; none validated:

| rows to D | verdict | power-law control | Δ(3), F family | finding |
|---|---|---|---|---|
| 3.031 | undecided (planted identification 65%) | — | 1.847–1.873 | F466 |
| 3.020 | finite (15 of 15 cells) | power in 1 of 3 seeds (bar 3 of 3) | 1.862–1.919 | F497, F498 |
| 3.01125 | finite (15 of 15) | power in 0 of 3 seeds | 1.862–1.956; 1.82–2.13 over families | F538 |

The ε^0.15 law (3.878 ε^0.15) is excluded at every reading (F466: χ² 5.6×10⁴ against 16.9). The power-law control,
run at the two later readings, failed both times for one reason: P and Q tie at window 0.2. F538 adds that window 0.05 identifies F, P and Q at 90% or more at every cut
from D 3.014 down, so a lower D buys Δ(3), not the verdict.

**The issue's open point is passed.** It stayed open for "the next decisive D, about 3.010" (comment 7441652028, then
3.0125 in 7537417102). The walk now has 69 best rows at D 3.00884375–3.011 below the last rerun's 3.01125
(`hp/data/delta_tilted_lowD.csv`, all M 320). D 3.011 entered main's table at 6bca7a59 (2026-12-11 09:10 UTC), after
the sprite's criteria (06:58 UTC) and its worktree at main 780432ea; the other 68 from 2026-12-13 on. The fits stored at
raw `I1201-sprite2` 671832dab saw none of them, so the rows are a blind test of those fits.

**Plan (Mac, about 1 h, one process at nice 10).** From `solver/lowd_law/`:
1. Write the criteria first in a raw folder `I1201-mac/`: the bar is the stored F fit's spread over fit choices at each
   new D, as in A1/A2 of `I1201-sprite2/CRITERIA.md`; the σ_R of M 320-only rows is the 1e-10 floor, as before.
2. `build_table.py --mode added` with the inputs of raw `I1201-sprite2/scripts` and today's
   `--tilted hp/data/delta_tilted_lowD.csv`, then `blind_check.py --fits <I1201-sprite2/R4/added> --table <that table>`. Its control `--mutate shift` must raise the largest |z|.
3. Post the result with the table, add a findings row, and close with F466, F497, F498, F538 as the record.

Checks that can fail: the blind check itself (F's misses beyond its spread), and `--mutate shift`. Do not rerun the full
rule (2 h on a sprite at 4 processes, raw `I1201-sprite2/REPORT.md`:3) unless Nathan wants the verdict word refreshed,
since F538 says more rows will not validate it.

## #1204: narrow pulses near D = 3 (DONE)

**Draft closing comment.** Closed as done. Steps 1–2 (dh170, raw `I1204-dh170/` e148d8adb): no scaling collapse from
ε = D − 3 = 0.2 to 0.031. After rescaling by its own height and half-maximum widths, |p|, a − 1 and e drift (r_k ≥ 0.54,
59 times the planted floor of 9.2×10⁻³) and |m| converges; the widths stay O(1). Heights grow like ε^−0.344 (|p|),
ε^−0.333 (|m|), ε^−0.787 (a − 1) and ε^−0.601 (e) on ε 0.045–0.033, with the exponents still moving (F463). The planted
collapse was found and the planted drift flagged. Step 3 was conditional on a collapse, so only its proposal exists
(`step3.md`: at the a − 1 peak e = ε(a² − 1) exactly). R3′ failed at five rows, a deterministic floor of the tilted reader
that the verdict does not depend on (comment 7441529515). The walk now reaches ε 0.0088 (`hp/data/delta_tilted_lowD.csv`);
a new issue would extend the measurement there.

## Questions for Nathan

1. **The ℓ = 1 cluster at D 23 (#1109, #1147; with batch 3's #1044 and the open #1101, #1103, #1104, #1105).** #1025
   closed today without λ∞ (F718), and at k_c 127, D 23 the converged states do not fix λ₁ (F325). Build the ℓ-multiplet
   into hp (days of code), close the cluster as not planned with ELL.md §9 as the record, or leave it blocked?
   Recommended: close.
2. **#1135.** Close it as done for rows 5, 6 and 21, with `lean/wip/Proposition3Bdd.lean` moved to a new paused issue,
   or keep #1135 open and paused? Recommended: close and file the new issue.
3. **Far points past D 10⁵.** Is one planned? It decides #1139 (measure HP_TEAM and the horizon order on main's build, or
   close), #1162's remaining test (a tail from the extrapolated start, on the floor fix of comment 7421713100), and the
   floor fix itself. Recommended: if none is planned, close #1139 as not planned and leave the floor-fix question with
   #1098.
4. **#1204's extension to ε 0.0088.** Worth a new issue on the walk's states (W2–W66, 22-node chart), or let the
   no-collapse result stand? Recommended: let it stand until the walk passes ε 0.003, an order below dh170's last ε, which
   is where step 3's proposal put a collapse if any.

## Mac items, in order

1. **#1201** (1 h): criteria in raw `I1201-mac/`; `build_table.py` on the rows to 3.00884375; `blind_check.py` with the
   2026-12-11 fits on the 69 new rows; findings row; close. Checks that can fail: the blind check against its spread, and
   `--mutate shift`.
2. **Closing comments** for #1111, #1112, #1121, #1146, #1162, #1177, #1196, #1204, and #1138 as superseded (0.3 h; text
   above). Drop the stale labels (table below).
3. **Findings rows** (0.3 h): #1196's law (R ≈ 0.11 g/ω, the pair at x_a ± iR, raw `I1196-sprite` 7e22bb787); #1162's
   stalled tail (raw `I1162-dh610/tailP`, baa957e07), and F413's "no tail run from it has been made" amended or
   superseded. Check: `make_findings.py`, then `check_numbers.py --selftest` (read the pass line).
4. **If question 1 is "close"** (0.3 h): ELL.md §9 (lines 468–484) to say the D 23 questions were closed and why, with
   F305, F319, F325, F371; close #1101, #1103, #1104, #1105, #1109, #1147 (and #1044). Check: `check_links.py`,
   `proof_status_lint.py`.
5. **If question 2 is (a)** (0.2 h): file the Proposition 3 issue, labelled paused; close #1135.
6. **README text to propose** (0.2 h, for whoever edits the README): Discrepancies item 1.

## Runner items

| # | machine kind | command or outline | cost |
|---|---|---|---|
| 1201 | Linux sprite, 4 processes, only if Nathan wants the verdict refreshed | mm5's pipeline as in raw `I1201-sprite2/scripts` (`run_all.sh`, `run_control.sh`) on the rows to 3.00884375, criteria first | about 2 h (sprite2's run, 2026-12-11 06:51 to about 08:30 UTC) |
| 1162 | Linux, dh610 (holds the 16166226 build), only if question 3 says a far point is planned and the floor fix is approved | `form_s.py release_ls` from raw `I1163-mm5/stageA/P20000.npz` with the D 20000 tail's flags plus `--nk_floor_stop`, on `wip/i1098-nk-floor` 1919358b; bars C1–C3 of comment 7389877563 | the first run reached its 24 h cap; T took 3 outers, 118 NK products |
| 1139 | Linux, dh370, only if a far point past D 10⁵ is planned | one od residual at D 100000's gated state on main's build, `HP_TEAM` 0 and 1 alternating, 3 pairs each, as in #1124 | about 1100–1600 s a residual (#1124's 1132–1134 s and 1588–1599 s), about 3 h |
| 1109, 1147 | none until code, only if question 1 says build | the ℓ-multiplet in hp's `Dss` (NF 5), its ℓ = 0 reduction and D = 4 checks on the Mac first, then stage 2 of #1109 at k_c 55, D 16 | days of code; runs unknown |

## Stale labels

| # | label | last evidence | days |
|---|---|---|---|
| 1109 | running, dh610, mm5, macm3 | last run posted 2026-11-28 08:37 UTC (comment 7236705586) | 20 |
| 1111 | subagent, mm5, macm3, win | stage 2's subagent closed 2026-11-28 16:54 UTC; last comment 21:02 UTC | 20 |
| 1112 | macm3, win, dh610 | last case posted 2026-11-28 22:21 UTC | 20 |
| 1121 | running, subagent | merged and released 2026-11-30 | 18 |
| 1146 | running, mac | last comment 2026-12-05 02:26 UTC | 13 |
| 1147 | macm3, mac, dh370 | stopped before any run 2026-12-02 15:35 UTC | 16 |
| 1162 | mac | closing summary 2026-12-03 08:21 UTC; tail run ended 2026-12-04 22:29 UTC | 14 |
| 1204 | dh170 | last comment 2026-12-05 16:42 UTC | 13 |
| 1135 | subagent, blocked | paused 2026-12-03 15:24 UTC; the label should read paused | 15 |

## Discrepancies found

1. **README:108, the finite Δ(3).** The summary row gives "a finite Δ(3) (1.72–1.80)". That range is the degree spread of
   the √(D − 3) interpolation fitted to Ecker et al.'s values at 3.046 ≤ D ≤ 4, which README:454–456 itself says does
   not determine Δ(3). Our own rows give 1.82–2.13 over families and 1.862–1.956 for the F family, down to D 3.01125
   (F538, #1201 comment 7617070888). The D → 3 section (README:396–487) cites none of F466, F497, F498 or F538, though
   F466 excludes the 3.878 ε^0.15 law that the section's two-readings paragraph puts against ours.
2. **F413**, "no tail run from it has been made". A tail run from the extrapolated start was made on 2026-12-03/04 (raw
   `I1162-dh610/tailP/`, rc 124 at the floor). F413 was true when written; the log has no row for the run.
3. **F316 and F371 name different causes** for the unpinned λ₁ at k_c 127, D 23: the background's precision (F316) and
   the formulation (F371: "more precision in dss_ell will not pin lambda_1"). matter/ELL.md §9 (lines 480–484) cites both
   with no verdict. F371's sentence goes beyond #1147's comment, which checked a premise and cited #1115's refined states
   (F319). Not a contradiction of data, but the note does not say which reading holds.
4. **F466**, "a point at D 3.010 to 1e-6 would decide", has no `superseded_by`. F538 found that rows to 3.01125 do not
   validate the verdict and that a lower D buys Δ(3), not the verdict.
5. **#1196's own result has no findings row.** The only note that cites #1196 is DIRECTION_REVIEW.md:390 ("#1196 and
   #1201 carry the D → 3 question", f32ba8c9, today), which reads as if #1196 were still open; its question was settled
   by F467 (#1199) on 2026-12-05.
6. **Numbers from scripts outside main.** F408 and F410 come from `stop_rule.py`, which exists only in raw `I1146-mac/live_*`
   folders, against AGENTS.md's rule that a quoted number has a script in the repository. They are quoted in
   findings only, not in the README. The same class as batch 3's item 5 (`hp/form_s_nk.py`).
7. **#1135's pause comment** (7383071889) says "Nothing merged". Its three commits are in main as 5126efc9 and d3dc6a30
   (2026-12-04). Issue text, not repository text.

## Progress

- 2026-12-18 17:40 UTC: issues and comments downloaded; raw fetched (f810a49bb).
- 2026-12-18 17:51 UTC: all fifteen read against main, raw and the crates; desk checks in Runs.
- 2026-12-18 17:56 UTC: file checked line by line against its sources; committed and backed up.
