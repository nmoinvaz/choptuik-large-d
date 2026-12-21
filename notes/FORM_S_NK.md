# Form S releases by Newton–Krylov with a reused Jacobian (#1117)

Form S's releases (`hp/form_s.py release_ls`) spend nearly all their time forming Jacobians. Each outer step forms
one quad-double Jacobian for the target system's step and one for every step of the inner held solve. At D 1291 that
is about 150 s per Jacobian on 6 threads, and at D 8000 about 900 s (raw `I1098-mm5/ladder/D1291/rls/rls.log` and
`I1098-mm5/ladder/D8000/rls/rls.log`). This note gives a Newton–Krylov step that forms one Jacobian and reuses it
across steps, outer iterations and harmonics. The step is behind `--inner nk` and `--target nk`, off by default.

## 1. The step

The Newton step d solves J d = −F, with F the octo-double residual of the held system, as now. It is found by an
inexact Newton method[^des] (the linear system solved only to a set relative residual) with a Krylov solver and no
fresh Jacobian[^kk]:

- **Krylov method:** GCR, the GCR form of right-preconditioned GMRES[^gmres] (`form_s_nk.gcr_q`). Its vectors w and r
  are quad-double, u and x octo-double, and its coefficients double-double, from the leading two parts. Because all
  four are updated with the same coefficients, r stays b − A x without being recomputed. u = M⁻¹ r reaches 10³⁰–10⁴⁰
  times |r| along the near-null directions while w = A u stays of order one, so u needs more digits than w.
- **Preconditioner:** the quad-double LU (multidouble's `QDLu`) of a quad-double Jacobian formed once
  (`form_s_nk.Pc`). The systems of one release differ from each other only in the horizon block's p rows. Raising
  kfreeze by 2 adds the projector onto one more harmonic there, a change of rank 2, which GCR absorbs in about 2 extra
  products. So one Jacobian serves every system of a stage: the inner system of harmonic k is the target system of
  harmonic k − 2.
- **jvp:** J u is a forward difference of octo-double residuals, (F(z + h u′) − F(z)) / h times 2^e, where
  u′ = u / 2^e has max |u′| in [1/2, 1) and h = 2^−hexp (`form_s_nk.Jvp`). Every scaling is a power of two. The
  error is the truncation, about h |F″|, plus the residual's rounding divided by h. Each product costs one octo-double
  residual. hp exposes no form-S jvp: `Solver.jvp` is form A's, in double-double. multishoot's `Shooting::jvp::<P>` is
  generic over the precision, so an exact form-S jvp is a short Rust change, but it needs a release build of hp. The
  difference jvp needs none, so the fastmul7 builds of the far points run it as they are. The exact product is
  `Solver.jvp_s` on the branch of PR #1118 (c21ba40d plus jvp_s only), used by `--nk_jvp exact` (`form_s_nk.JvpExact`,
  quad-double duals at the state's leading four parts). It costs one dual pass per block, K + 1 = 6 at M 32, where the
  Jacobian costs about 289 two-column passes. The PR was closed unmerged, so main's hp has no `jvp_s`: timed on dh610,
  it was neither cheaper nor more accurate than the difference product (#1118's closing comment).
- **Stopping rule of the linear solve:** |r| ≤ η |b|, together with an update |c u| ≤ 10⁻¹² |x| (the residual barely
  shows an error along a weak direction, notes/MIXED_PRECISION.md item 7). The forcing term is η = min(10⁻³, max(10⁻²⁶,
  0.1 tol / max |F|)). Products are capped at 25. There is no stall stop: the residual can sit on a plateau for as many
  products as the preconditioned operator has outlying eigenvalues before it falls.
- **Newton loop** (`form_s_nk.NK.newton`): newton_o_s's rules. The step is halved while max |F| does not fall, the
  solve has converged at max |F| ≤ tol, and a floor is an accepted full step that cuts max |F| by less than 10× with
  max |dz| ≤ 10⁻¹². Its records have the keys `release_ls` reads (`F_new`, `floor`), so the outer logic is unchanged.

## 2. When the preconditioner is refreshed

A fresh Jacobian is formed at the current state of the system in use, and the step is solved again, when a GCR solve
reaches its product cap or stagnates without meeting its stopping rule. A step is refreshed at most once. A Newton step
that is rejected (no halving lowers max |F|) or ends at a floor above tol is solved again with a more accurate
product instead, since the preconditioner changes only the speed of the solve and not its answer: the central
difference, or after the quad-double exact product the octo-double one. That product then stays on for the run. Each
refresh and each change of product is logged with its reason (`nk.jsonl`).

The exception is a step rejected after an accepted step of the same inner solve, and larger than it
(`--nk_floor_stop 1`, the default; #1098). A Newton step falls with max |F|, so that step is the residual's floor, noise
through the near-null directions, and the more accurate product returned the same step in every recorded run from
D 10⁴ to 10⁵. At D 10⁵ it cost 110212 of the 197364 s of h13's outer 0 (raw `I1098-win2/nkfloor/README.md`). The loop
ends there with floor set, and the more accurate product is switched on for the later solves without solving that step
again. `hp/form_s_nk_floor_test.py` checks the rule on a scripted stub, with no kernel. Its controls `--mutate=retry`
(the rule off), `--mutate=never` (no change of product) and `--nk_dir=DIR` with the file without the rule (raw
`I1098-win2/nkfloor/variants/unfixed_16166226/`) must each exit 1.

## 3. What is saved for restarts

When a new preconditioner has been formed since the last save, it is written beside the step state that release_ls
saves (`release_ls_h<k>_D<D>_step.npz` gets `release_ls_h<k>_D<D>_step_pc.npz`). The file holds the Jacobian's four
parts (577² × 4 × 8 bytes ≈ 10.7 MB at M 32, 24 MB at M 48), and its meta holds D, the layout's hash (M, D_str,
nodes, kt, kc, ks, segs and the Moebius a), the blob of the state it was formed at, its kfreeze and its seconds. On a
restart, `--nk_pc PATH`, or by default the `_pc.npz` beside the start state, is loaded and factored again (QDLu)
instead of formed. A file whose layout hash differs from the state's is refused. Saved files go into the run's
raw-data folder, never into main.

## 4. Pass criteria (written before the test runs, 2026-11-28 21:20 UTC)

Each is a check that can fail.

1. **jvp.** At D 1291's h5 start state (raw `I1098-mm5/ladder/D1291/jump/jump_s_D1291.0000.npz`), inner system
   (kfreeze 3, harmonics 5–13 held): for one column of each group (p1, c0, node 0's p, m and c, the last node's p, m
   and c, m_h, Δ), the difference jvp of e_j agrees with the quad-double Jacobian's column j to
   max |jvp − J e_j| ≤ 10⁻⁴⁵ max |J e_j| at the best of hexp 150, 180, 210, 240 (`form_s_nk.py jvpcheck`).
   Control: `--mutate delta` (u's Δ entry dropped) must fail.
2. **Release, h5.** At D 1291 from the same state, `--harm 5 --kmax 13 --res od --tol 1e-48 --tol_h 1e-60
   --ddelta 1e-42`, run A (`--jac qd --inner_chord 0`, the ladder's path) and run B (`--inner nk --target nk`) on the
   same machine, build and threads. These are stricter than the ladder's h5 options, so that each run's released Δ is
   fixed to about 10⁻⁴² by its own pending step and the comparison can pass. Pass:
   (a) B releases h5; (b) |Δ_B − Δ_A| ≤ 10⁻⁴⁰ (if A does not release, against A's last state, and A's pending dDelta
   is reported); (c) B's final target max |F| ≤ 10⁻⁴⁸; (d) B's mean seconds per inner solve are below A's, from the
   two logs.
3. **Release, h13.** The same at D 1291 from the ladder's h11 state (`release_ls_h11_D1291.0000.npz`), `--harm 13`.
   This is the case where the inner solves with the quad-double Jacobian and a double-double solve floor (D 2000,
   D 8000).
4. **Control.** Run B of 2 with `--nk_mutate delta` must fail (a), (b) or (c).
5. **D 8000.** On dh370 when it is free: run B at D 8000's h5 start (raw `I1098-mm5/ladder/D8000/jump/jump_ks8600.npz`)
   with criterion 2's options, against a run A there, or against the logged run with its pending dDelta named; time
   per inner solve against the logged seconds.

### 4b. Added before their runs (2026-11-28 22:00 UTC): the exact product

6. **Build.** The build of PR #1118 (`site_nk` on dh610) gives the same bits as `site_z` for the octo-double residual
   and the quad-double Jacobian of criterion 1's system at its state (`form_s_nk.py dump` by each kernel, then
   `bitcmp`). Control: a dump by `site_z` with `--mutate 51` (form_s.rs FS_MUT_FLUX) must differ.
7. **jvp_s.** `hp/jvp_s_check.py` at the same state passes, in double- (bar 10⁻²⁸) and quad-double (bar 10⁻⁵⁸).
   Control: `--mutate 58` must fail.
8. Criteria 2–4 again with `--nk_jvp exact`.

### 4c. Criterion 5 made exact before its run (2026-11-29 03:54 UTC)

Run A is the ladder's logged release (raw `I1098-mm5/ladder/D8000/rls`, mm5, 6 threads). It is not run again. It
released h5 at a looser `--ddelta`, leaving the step dΔ = +5.0966×10⁻³² untaken (`release_ls.jsonl`). Run B runs on
mm5, A's machine, at 2 threads (nice 10, beside D 20000), from the same start state (`jump/jump_ks8600.npz`, blob
af968b8c), with criterion 2's options (moved from win2 by t5, 2026-11-29 05:44 UTC, before the run). Pass:

- (a) B releases h5.
- (b) |Δ_B − (Δ_A + A's pending step)| ≤ 10⁻⁴⁰ (`compare --a_pending 1`). At D 1291 h13 this reads 9.5×10⁻⁴⁹,
  against 3.0×10⁻⁴⁴ without the step.
- (c) B's final target max |F| ≤ 10⁻⁴⁸.
- (d) B's mean seconds per inner solve are below A's. The two machines and A's three times as many threads are
  reported beside it.

Criteria 3 and 4 were not run again with the exact product (t5, 2026-11-29), since criterion 8 at h5 showed it no
cheaper and no more accurate than the difference.

## 5. Results

| Criterion | Run (raw folder) | Measured | Verdict |
|---|---|---|---|
| 1, jvp | `I1117-dh610/jvpcheck/jvp2.log`, `control_delta.log` | worst column 6.7×10⁻⁵⁴ at hexp 240, 8.0×10⁻⁵⁴ at 210 (bar 10⁻⁴⁵); `--mutate delta`: Δ column 1.0 | PASS, control fires |
| 2, release h5 | `I1117-mm5/h5_A`, `h5_B`, `compare.jsonl` | \|Δ_B − Δ_A\| 1.08×10⁻⁴⁸; B's target \|F\| 2.50×10⁻⁵⁰; inner solve 240 s against 908 s | PASS |
| 3, release h13 | `I1117-mm5/h13_A`, `h13_B`, `h13_compare.log` (raw a9302f74) | \|Δ_B − Δ_A\| 3.00×10⁻⁴⁴ (A's pending step); B's target \|F\| 1.61×10⁻⁷¹; inner solve 645 s against 873 s | PASS |
| 3 at M 48, release h15 | `I1117-mm5/h15M48_A`, `h15M48_B`, `h15M48_compare.log` (raw a0d88618) | \|Δ_B − Δ_A\| 4.57×10⁻⁵¹ (B's pending step); target \|F\| 4.12×10⁻⁵⁰; inner solve 848 s against 2153 s | PASS |
| 5, D 8000 | `I1117-mm5/D8000_h5_B`, `D8000_compare.log` (raw b89b2666), against the ladder's logged release | \|Δ_B − (Δ_A + A's pending step)\| 3.65×10⁻⁵⁰; B's target \|F\| 5.57×10⁻⁵²; inner solve 1111 s at 2 threads against 2292 s at 6 | PASS |
| 4, control | `I1117-mm5/h5_ctl`, `compare.jsonl` | not released; \|ΔΔ\| 8.9×10⁻⁹; target \|F\| 3.85×10⁻¹⁴ | fires (all of (a)–(d) fail) |
| 6, build | `I1117-dh610/bits/bitcmp.log` (raw 054f23a1d) | od residual and qd Jacobian: all 12 arrays bit for bit; `--mutate 51`: all 480 residual entries differ, part 0 by up to 5.0×10⁻⁶ | PASS, control fires |
| 7, jvp_s | `I1117-dh610/jvp_s/check.log`, `control58.log` (raw 5290a601b) | unit columns equal to `jacobian_s`'s (difference 0) at 2 and 4 parts; random v 1.4×10⁻²⁰ (bar 10⁻²⁸) and 5.0×10⁻⁵⁴ (bar 10⁻⁵⁸); `--mutate 58`: Δ column 1.0, random v 0.15 | FAIL as written; the bars were below what the reference resolves (below); control fires |
| 8, criterion 2 with `--nk_jvp exact` | `I1117-dh610/h5_Bexact`, `h5_Bdiff`, `h5_compare.log`, against `I1117-mm5/h5_A` | both release h5 with the same Δ to 50 digits, 1.08×10⁻⁴⁸ from A's (B's pending step); target \|F\| 2.50×10⁻⁵⁰; 54 products each; inner solve 479 s (exact) and 653 s (difference) on dh610 against A's 908 s on mm5 | (a)–(c) PASS; (d) PASS across machines only (dh610 the slower) |

At hexp 210 every column but m_h is within 10⁻⁶³ of the Jacobian's. The m_h column stays near 6×10⁻⁵⁴ from hexp 210 to
240, while the truncation falls by 2³⁰, so that level is the reference's, not the difference's. hexp 210 is the default.

Costs at D 1291 (h5's inner system, M 32, L 577), dh610, 2 threads, from the same log:

| Item | Seconds |
|---|---|
| quad-double Jacobian | 722.7 |
| octo-double residual, first call | 50.9 |
| octo-double residual, each difference | 15.7–16.7 |
| quad-double residual | 16.2 |
| double-double residual | 3.8 |

So a difference product costs about 1/45 of a Jacobian.

**Criterion 2 in detail** (D 1291, h5, mm5, 2 threads, from the two `rls.log`s):

| | A: qd Jacobians, chord-free | B: Newton–Krylov, difference jvp |
|---|---|---|
| outer steps to release | 4 | 4 |
| target steps (s) | 361, 432, 412, 374 | 498 (of which 449 the preconditioner), 115, 118, 88 |
| inner solves (s) | 1341, 899, 484 | 321, 269, 131 |
| inner Newton steps | 3, 2, 1 | 3, 2, 1 |
| products per solve | none | 2–7, 54 in all over 10 solves |
| wall time | 4303 s | 1540 s |
| released at | target \|F\| 1.12×10⁻⁵², pending dΔ 6.87×10⁻⁵² | target \|F\| 2.50×10⁻⁵⁰, pending dΔ 1.08×10⁻⁴⁸ |

One preconditioner, formed at the first target step (kfreeze 5), served every solve, including the inner system's
(kfreeze 3, the rank-2 change). No solve hit its cap. A's path is the ladder's: the same Δ after outer 0 to the 40
digits printed. The two released Δ differ by B's own pending step.

**Criterion 3 in detail** (D 1291, h13 from the ladder's h11 state, mm5, 2 threads, from the two `rls.log`s and
`compare`):

| | A: qd Jacobians, chord-free | B: Newton–Krylov, difference jvp |
|---|---|---|
| outer steps to release | 6 | 3 |
| target steps (s) | 472, 448, 407, 453, 452, 451 | 455 (of which 409 the preconditioner), 243, 274 |
| inner solves (s) | 1712, 885, 890, 437, 442 | 806, 484 |
| products | none | 101 over 9 Krylov solves (2–16 each), 16.2 s each |
| wall time | 7057 s | 2266 s |
| released at | target \|F\| 6.51×10⁻⁶³, pending dΔ 3.00×10⁻⁴⁴ | target \|F\| 1.61×10⁻⁷¹, pending dΔ 8.83×10⁻⁵² |

B released three outer steps sooner. A's last harmonic-13 steps shrink by 10⁻⁵ to 10⁻⁶ per outer step (3.45×10⁻²⁷,
8.65×10⁻³³, 3.94×10⁻³⁸), and B's shrink quadratically (1.65×10⁻¹⁰, 4.49×10⁻²⁴, 7.36×10⁻⁴⁶). The inner solves gain
less than at h5 (1.35× against 3.78×). After the first two, each Krylov solve took 11–16 products, against 2–7 at h5,
and each product costs one octo-double residual.

**At M 48** (D 1291, h15 from the M 48 h13 state, `--kmax 23 --jac_by 15:qq`, mm5, 2 threads, criterion 3's bars):

| | A: qq Jacobians, chord-free | B: Newton–Krylov, difference jvp |
|---|---|---|
| outer steps to release | 3 | 3 |
| target steps (s) | 1055, 1043, 976 | 1024 (of which 942 the preconditioner), 649, 661 |
| inner solves (s) | 3209, 1097 | 1182, 513 |
| products | none | 102 over 7 Krylov solves (2–23 each), 27.3 s each |
| wall time | 7380 s | 4030 s |
| released at | target \|F\| 4.12×10⁻⁵⁰, pending dΔ 8.07×10⁻⁵⁸ | target \|F\| 4.12×10⁻⁵⁰, pending dΔ 4.57×10⁻⁵¹ |

The two Δ agree to the 50 digits printed. At M 48 (L 865) a Jacobian costs 35 products, against 45 at M 32. The
solves after the first two took 17–23 products, and the last target steps 22 and 23, near the cap of 25.

**Criterion 5 in detail** (D 8000, h5 from `jump_ks8600.npz`, mm5; A is the ladder's logged release, B ran 2026-11-29):

| | A: the ladder, qd Jacobians, 6 threads | B: Newton–Krylov, difference jvp, 2 threads |
|---|---|---|
| outer steps to release | 3 (looser `--ddelta`) | 4 |
| target steps (s) | 1027, 874, 877 | 2821 (of which 2549 the preconditioner), 728, 618, 641 |
| inner solves (s) | 2733, 1851 | 1689, 1020, 623 |
| products | none | 52 over 10 Krylov solves (2–7 each), 82 s each |
| wall time | 7362 s | 8140 s |
| released at | target \|F\| 1.48×10⁻⁴², pending dΔ +5.10×10⁻³² | target \|F\| 5.57×10⁻⁵², pending dΔ −4.48×10⁻⁴⁸ |

B's Δ after outer 0 was 2.09×10⁻²⁹ from A's, and after outer 1 1.2×10⁻³⁶. The gap fell from step to step, so it was not
a fixed offset between the two codes. At release, B's Δ is A's plus A's pending step to 3.65×10⁻⁵⁰. With a third of
A's threads, B's inner solves took half of A's time. Its total was about A's, of which the one Jacobian took 2549 s.
Each B solve took 2–7 products, as at D 1291 h5.

**Restart and reuse across harmonics** (`I1117-mm5/h7_B`, raw bda7429d). h7 by Newton–Krylov from run B's released
h5 state loaded the preconditioner saved beside it (`--nk_pc auto`, layout hash checked, factored in 0.12 s) and formed
none. It released h7 at outer 3 (target \|F\| 1.49×10⁻⁵⁵, harmonic-7 step 6.6×10⁻⁶⁴, pending dΔ −9.5×10⁻⁵¹) in 1549 s,
with 79 products over 10 solves. The target steps took 11–12 products (186–203 s), against 2–6 within h5, since the
kfreeze 7 system is two rank-2 steps from the kfreeze 5 Jacobian, and the state has moved. The inner Newton steps took
5–6 products each. Its Δ differs from the ladder's released h7 (fastmul6, `--tol 1e-36`) by 7.24×10⁻³⁵, which is the
ladder's own pending step there.

The control (criterion 4, u's Δ entry dropped from the difference) took the target step with dΔ 1.4×10⁴⁵. The inner
Newton step had |dz| 3.5×10⁷⁰. Every halving failed (the slaving LU of a Taylor step met a NaN pivot), so the step
was rejected, and the central difference was rejected too. The inner solve did not converge and h5 was not released.

**Criterion 7's miss** (`I1117-dh610/jvp_s/jvpprec.log`, `form_s_nk.py jvpprec`). The check's reference for the random
v is J v, from the Jacobian at the same precision, summed at 80 digits, per row relative to s_i = Σ_j |J_ij v_j|.
Against jvp_s(v) at 8 parts instead:

| Product | 2 parts, per row | 2 parts, global | 4 parts, per row | 4 parts, global |
|---|---|---|---|---|
| jvp_s(v) | 3.1×10⁻²¹ | 3.1×10⁻²¹ | 2.3×10⁻⁵⁴ | 7.1×10⁻⁵⁵ |
| J v (the check's reference) | 1.2×10⁻²⁰ | 5.0×10⁻²¹ | 2.7×10⁻⁵⁴ | 6.2×10⁻⁵⁵ |

Global is max_i |error_i| / max_i s_i. So jvp_s is as accurate as the Jacobian it was checked against. The miss is
this system's rounding, about 10¹¹ times double-double's unit and 5×10⁹ times quad-double's, and the reference shares
it. Small rows are not the cause: the worst rows are within a factor 13–100 of their columns, and the global measure
gives the same. The bars of 4b were set below what that reference resolves. They stay as written, so criterion 7
fails. At 4 parts the exact product's error, 2×10⁻⁵⁴ per row, is the quad-double Jacobian's. That is above the
octo-double difference's, which agrees with the Jacobian's columns to 10⁻⁶³ except m_h, where the Jacobian is the one
off. The criterion 8 runs started on that ground (t5's condition), at 2 threads on dh610 beside D 32000.

**Criterion 8** (`I1117-dh610/h5_Bexact`, `h5_Bdiff`, raw 073a05b94). The exact and the difference product took the same
path: one preconditioner, 10 solves and 54 products, and the same Δ at every outer step to the 40 digits printed. The
solves' GCR residuals differ in their last digits (5.158625948826003×10⁻³⁰ against 5.158625948825994×10⁻³⁰ at outer 0's
second inner step), so the two products did differ. The load on dh610 was 18–22 during the exact run and 23–28 during
the difference run (uptime at 02:31, 03:04 and 03:38 UTC), so their times do not compare. The products' seconds
interleaved in one process (`cost/cost.log`, load 35, 2 threads, medians of 3):

| Product | Seconds |
|---|---|
| difference (one octo-double residual) | 34.6 |
| exact, quad-double, with its double-double remainder | 41.5 |
| exact, octo-double | 121.0 |

Section 1's count, K + 1 = 6 dual passes against the Jacobian's 289 two-column passes, put the exact product near
1/48 of a Jacobian, beside the difference's 1/45, and the measurement agrees: it saves nothing. It is also less
accurate. The difference product needs no new build, so it stays the default.

**Planted GCR** (`hp/form_s_nk_test.py`, on the Mac, seconds). A x = b with A = U diag(σ) Vᵀ, a bulk of σ from 1 to
10⁻³ and 4 (or 6) near-null σ down to 10⁻³⁰. The preconditioner is the QDLu of A with two rows changed by 10⁻³ (the
kfreeze change) and every entry drifted by a relative 10⁻⁸ (10⁻⁷, 10⁻¹⁰). The products are exact at 120 digits, and the
true residual is computed apart from GCR's own. Bar 10⁻²⁴.

| Case | Products | GCR's \|r\|/\|b\| | True \|b − A x\|/\|b\| |
|---|---|---|---|
| n 30, 4 weak, drift 10⁻⁸, u and x quad-double | 16 | 4.1×10⁻³² | 1.0×10⁻¹⁹ (FAIL) |
| n 30, 4 weak, drift 10⁻⁸ | 16 | 4.1×10⁻³² | 4.1×10⁻³² |
| n 40, 4 weak, drift 10⁻⁷ | 18 | 5.3×10⁻²⁸ | 5.3×10⁻²⁸ |
| n 40, 6 weak, drift 10⁻¹⁰ | 16 | 3.0×10⁻³² | 3.0×10⁻³² |
| n 30, 4 weak, rank-2 change only | 5 | 6.2×10⁻³³ | 6.2×10⁻³³ |
| control: one column of A u off by 10⁻⁶ | 16 | 1.0×10⁻³⁰ | 1.8×10²¹ (fires) |

The first row is why u and x are octo-double. The control shows that GCR's own residual cannot see a wrong product,
so Newton's next residual is the check. The residual stays near |b| for 11–13 products, then falls by about 10⁷ per
product. A stall stop after 10 products would have ended the drift 10⁻⁷ case, which converged at 18.

## 6. Recommendation

Each pair ran on mm5, beside D 20000, from the two `rls.log`s. B used 2 threads, and so did A, except at D 8000:

| Case | A: qd Jacobians | B: Newton–Krylov, difference product | A / B | \|Δ_B − Δ_A\| |
|---|---|---|---|---|
| D 1291, M 32, h5 | 4303 s | 1540 s | 2.8 | 1.08×10⁻⁴⁸ (B's pending step) |
| D 1291, M 32, h13 | 7057 s | 2266 s | 3.1 | 3.00×10⁻⁴⁴ (A's pending step) |
| D 1291, M 48, h15 | 7380 s | 4030 s | 1.8 | 4.57×10⁻⁵¹ (B's pending step) |
| D 8000, M 32, h5 | 7362 s (the ladder's, 6 threads) | 8140 s | 0.9 at a third of the threads | 3.65×10⁻⁵⁰ (against A plus its pending step) |

**Switch the far points to `--inner nk --target nk` at their next stage boundary.** Each B released the same Δ as A,
to within one run's own pending step. It took a third to a half of A's time at the same threads, and at D 8000 about
A's time with a third of A's threads. It needs no new kernel: the difference product runs on the fastmul7 builds. The
exact product (#1118) is no cheaper and less accurate, so it is not needed.

How:

- **Code:** branch `wip/i1117-nk-fastmul7` (16166226) is the far points' line (d40a9c62) with the hook. Its `form_s.py`
  is blob bedaed5b, the file every B run used, and it adds `form_s_nk.py` (blob dcb50c96). Main's `hp/form_s_nk.py` is
  that file with the floor rule of section 2 (blob 1086bb9d), and main's `release_ls` takes the same options. A point
  changes its `hp` folder between stages, never under a running stage.
- **Options:** add `--inner nk --target nk` to the stage's `release_ls` line, which keeps `--res od`. The defaults are
  the tested ones (`--nk_jvp diff`, hexp 210, cap 25 products).
- **Restarts:** the preconditioner saved beside each step state (`*_step_pc.npz`, 10.7 MB at M 32, 24 MB at M 48)
  goes into the raw folder with the states. A run started from a saved state loads the one beside it and forms no
  Jacobian (tested from a released state, h7; a restart from a step state takes the same path, untested).
- **What to watch:** each solve's product count in `nk.jsonl`. They grew with the harmonic and with M: 2–7 at M 32 h5,
  11–16 at h13, 17–23 at M 48 h15, against a cap of 25. A solve that reaches the cap forms a Jacobian again, and
  that step then costs A's plus up to 25 products. If that recurs at a point, go back to `--inner newton` at its next
  boundary.

Not tested: D above 8000, M above 48, and harmonics above 15. At D 8000 a product cost 82 s at 2 threads and a solve
2–7 products, as at D 1291 h5, so the counts did not grow with D there.

**Text for the README and the papers:** none. Neither the README nor ALGORITHM.md describes `release_ls`. If a sentence
is wanted where the far points' method is written up: "`release_ls --inner nk --target nk` takes each Newton step by
GCR on octo-double difference products, preconditioned by one quad-double Jacobian kept across steps and harmonics
(inexact Newton[^des], Jacobian-free Newton–Krylov[^kk]; notes/FORM_S_NK.md)."

## References

[^des]: R. S. Dembo, S. C. Eisenstat and T. Steihaug, Inexact Newton methods, SIAM J. Numer. Anal. 19 (1982) 400,
    doi:10.1137/0719025.
[^kk]: D. A. Knoll and D. E. Keyes, Jacobian-free Newton–Krylov methods: a survey of approaches and applications,
    J. Comput. Phys. 193 (2004) 357, doi:10.1016/j.jcp.2003.08.010.
[^gmres]: Y. Saad and M. H. Schultz, SIAM J. Sci. Stat. Comput. 7 (1986) 856, doi:10.1137/0907058; S. C. Eisenstat,
    H. C. Elman and M. H. Schultz, SIAM J. Numer. Anal. 20 (1983) 345, doi:10.1137/0720023 (as cited by
    multidouble's `gcr`).
