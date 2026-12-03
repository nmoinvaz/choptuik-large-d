# The Taylor series in octo-double (2026-11-06)

The large-D chain builds its Taylor series in D with the quad-double jet (`anm_run.py --jet_q 1`,
notes/QUAD_DOUBLE.md 13.20). That series errs by about the quad-double unit times G², where G ≈ 0.7^−(D−3) is the
mass mode's gain, and near D 170–185 this reaches the chain's tolerance. This note adds the same series one level up,
in octo-double (eight `f64` parts, about 127 digits), on multidouble 4.0.0's octo-double jet (`OJet<N>`), dual (`Ou`)
and LU (`ODLu`). It is not used by the chain until the quad-double series gives out.

## 1. What was added

- The octo-double entry points, the quad-double ones one level up (`model::residual_in`, `jacobian_in`, `newton_in`,
  `residual_jet_in` on multishoot's engine, #523). `residual_parts_o` and `residual_o` are the residual with `OV` lanes,
  `residual_jet_o` the jet in the dimension with `OJet<N>` lanes (its D-dependent constants in `OSeries<N>`),
  `jacobian_o` the exact Jacobian with `Ou` lanes, and `newton_o` the step through `ODLu`. States come in eight parts.
- `hp/src/model.rs` `psolve`: two branches for the octo-double lanes, ahead of the existing ones, which no existing lane
  reaches. An `OJet` is solved order by order through multidouble's `solve_lanes_jet_refine_od`. `OV` and `Ou` go
  through `solve_lanes_refine_t`. Each solve is refined to octo-double in `OD_REFINE` = 4 steps (5 with a tangent),
  twice the quad-double count, since each step gains about cond·2⁻¹⁰⁴.
- `hp/src/python.rs`: `Solver.residual_o`, `residual_jet_o`, `jacobian_o`, `newton_o` (keeps the LU) and `olu_solve`,
  each octo-double vector a sequence of eight part arrays. They are dispatched for M = 32 only (`Ctx<4>`) and
  `residual_jet_o` for N = 8, 24 and 32, to keep the release build's memory down.
- `hp/anm_run.py --jet_o 1`: the series z_1..z_N from `residual_jet_o` through the octo-double LU at the base, whose
  four quad-double parts are promoted to eight. The held rows are added in octo-double (`od_add_dd`), and the
  prediction is summed by Horner's rule in octo-double (`od_axpy`) and rounded to quad-double for the quad-double
  corrector. It needs `--corrector qd`, and with `--reseed` also `--reseed_q 1`. It replaces `--jet_q`, `--pred_q` and
  `--fix1`, and `--probe` does not apply.
- `hp/ojet_check.py`: the octo-double series against the quad-double one on a stored state.

## 2. Checks and their criteria (fixed before the first run)

**Rust tests**, `cargo test --release --lib osolve_` on the synthetic context of `qd_residual::synth`. Each test's doc
states its criterion and controls:

| test | pass | controls, which must fail |
|---|---|---|
| `osolve_agrees_with_quad_double` | residual, 24-order jet and Jacobian within 1e-58 of qsolve's, at a state exact in quad-double | |
| `osolve_jacobian_matches_differences` | Jacobian within 1e-78 of central differences of `residual_parts_o` at h = 2⁻¹⁴⁰ | horizon solves unrefined; the quad-double Jacobian (each > 1e3 × the error) |
| `osolve_refinement_converged` | `OD_REFINE` steps give the 8-step Jacobian to 1e-118 | |
| `osolve_newton_converges` | planted root from 1e-6: below 1e-100 after 5 steps, below 1e-118 after 6 | |
| `osolve_resolves_sub_quad_double_changes` | a change of 2⁻³⁰⁰: F(z* + d) − F(z*) = J d to 1e-6, one Newton step leaves < 2⁻²⁰ of it | the state read in its quad-double part (`OD_MUT_STATE_QD`) sees nothing (> 0.5) |
| `osolve_jet_sums_to_the_residual` | the 24-order jet summed against `residual_parts_o` at n + h: truncation order in [23, 25], error < 1e-28 at 2⁻⁷, 2⁻⁸ | the dimension frozen (`JET_MUT_FREEZE_N`, > 1e3 ×) |
| `osolve_jet_resolves_sub_quad_double_changes` | a change of 2⁻³⁰⁰ in v changes F_1 by J·2⁻³⁰⁰w to 1e-6 | v read in quad-double (> 0.5); solves unrefined (> 1e3 ×) |

The jet's sum check is limited by `residual_parts_o`'s D-dependent constants, which are formed in double-double where
the jet forms them in octo-double, as in qsolve's check.

**`hp/ojet_check.py` at D 128.56** (raw-data repository `anm-mac/pred_q/A2/anm_pin3_D128.5559.npz`, N = 8). The
quad-double series' own error is estimated independently of the octo-double code, by the same series built with the
horizon series in its alpha form (`horizon_alpha 1`, notes/LARGE_D_MIXED.md 10). That form is the same model with other
rounding. Per order k, d_oq(k) is the octo-double series' difference from the quad-double one, and d_qa(k) that of the
two quad-double forms. Pass: d_oq(k) ≤ 30 d_qa(k) for every k, and the median of d_oq / d_qa lies in [1/30, 30].
Controls, each must fail: the double-double series in place of the octo-double one (d_dq(k) > 30 d_qa(k) for some
k), and the octo-double z_1 with the dimension frozen (> 1e3 d_qa(1)).

**At T113's highest state** (`T113-win/chain/anm_pin3_D146.5559.npz`), `ojet_check.py --check 0 --N 24` records d_oq(k)
and d_qa(k) by order, which says where the quad-double series loses digits. There is no criterion.

**Bit identity of the existing paths**, with this build: `highm_check.py ref --compare=<raw>/anm-mac/md31/ref_old.json`,
`scaled --compare=<raw>/anm-mac/md31/scaled_old.json`, `jets --compare=<raw>/anm-mac/jets_inputs/jets_inputs.json`, and
`jets` with `--mutate=kappa`. Expected exits 0, 0, 0 and 1.

## 3. Results

**Rust tests: 7 of 7 pass** (raw-data repository `od-mac/osolve_tests.log`, with qsolve's 8 beside them, all on the
working tree of 2dcd7a5):

| test | measured | control |
|---|---|---|
| agreement with qsolve | residual 2.0e-64, jet 6.7e-63, Jacobian 3.9e-63 | |
| Jacobian vs central differences | 1.1e-83 | unrefined 6.6e-4, quad-double Jacobian 2.3e-63 |
| refinement converged | 4.3e-129 | |
| planted Newton from 1e-6 | 6.4e-8, 1.2e-14, 3.5e-28, 2.6e-55, 1.3e-109, 3.3e-128 | |
| change of 2⁻³⁰⁰ in the state | J d to 2.4e-40, Newton leaves 5.1e-38 of it | quad-double reading: 0.64, 2.6e25 |
| jet summed at n + h | 6.0e-27, 3.5e-34, 4.2e-39 at 2⁻⁶, 2⁻⁷, 2⁻⁸ (order 24.0) | frozen dimension 1.4e-3 |
| change of 2⁻³⁰⁰ in the jet's v | J d to 3.0e-38 | quad-double reading 0.94, unrefined 6.8e-2 |

On the first run the state control of `osolve_resolves_sub_quad_double_changes` did not fire (2.0e-33 where it must
exceed 0.5). Its planted root was the synthetic state itself, two parts per entry, so the change of 2⁻³⁰⁰ landed in the
third part, which quad-double holds. The root is now that state moved by 2⁻⁶⁰ along a direction with all eight parts in
use, which puts the change below the fourth part; the criteria are unchanged. The jet's version already used such a
direction, and its control fired on the first run.

**The release build** (`od-mac/build.log`, hp/build.sh under `/usr/bin/time -l`, the Mac at load 5–8): 31 min 11 s,
peak resident memory 12.7 GB. Two builds back to back from empty target directories at load 12–15, with
multidouble's octo-double branch: the build of main 37 min 0 s and 13.5 GB, the same with `residual_jet_o::<24, 4>` and
`jacobian_o::<4>` instantiated 42 min 7 s and 12.0 GB, and a dylib 1.7% larger. The octo-double code adds about a sixth
to the build's time on the Mac, and its peak memory did not rise measurably there.

**Bit identity of the existing paths** (`od-mac/highm_*.log`, this build against the stored references): `ref` 168 of
168 outputs bit-identical (exit 0), `scaled` PASS with its control firing (0), `jets` 28 of 28 (0), and the control
`jets --mutate=kappa` 28 of 28 different (1). The whole hp test suite passes (19 tests, the 2 benchmarks ignored).

**`hp/ojet_check.py` at D 128.56: PASS** (`od-mac/ojet_check_D128.log`, N = 8, `--alpha_o 1`, 2 threads at load
30–70). G = 2.8×10¹⁹, so eps_qd G² = 9.6×10⁻²⁵.

| k | \|z_k\| | d_oq | d_qa | d_dq | d_oa |
|---|---|---|---|---|---|
| 1 | 9.78e-4 | 2.14e-18 | 2.14e-18 | 8.56e2 | 1.14e-87 |
| 2 | 6.08e-6 | 5.19e-16 | 5.19e-16 | 2.40e5 | 3.65e-85 |
| 3 | 4.21e-8 | 5.48e-14 | 5.49e-14 | 4.71e7 | 3.16e-83 |
| 4 | 3.15e-10 | 3.68e-12 | 3.68e-12 | 1.38e10 | 2.74e-81 |
| 5 | 7.10e-12 | 5.98e-11 | 5.99e-11 | 2.01e12 | 3.71e-80 |
| 6 | 2.42e-12 | 5.30e-11 | 5.30e-11 | 3.41e13 | 4.18e-80 |
| 7 | 1.02e-12 | 3.07e-11 | 3.08e-11 | 1.49e14 | 2.05e-80 |
| 8 | 3.78e-13 | 1.79e-11 | 1.79e-11 | 4.90e14 | 1.49e-80 |

Every criterion holds: d_oq(k) ≤ 30 d_qa(k), the median ratio is 1.00, the double-double control fails by up to 10²⁵,
the frozen-dimension control by 1.0 against 2×10⁻¹⁸, and the octo-double series' two forms agree to 10⁻⁸⁰–10⁻⁸⁷. Times:
the octo-double Newton step (`newton_o`, which `ojet_check.py` logs as `lu_o`: the exact Jacobian and its LU) 414 s and
its 8-order series 676 s, against 36 s and 54 s in quad-double. The Jacobian is nearly all of the step: of one 360.4 s
`newton_o` on 3 threads, the residual took 2.0 s, the Jacobian 355.2 s, the LU of n = 769 3.2 s and the solve 0.04 s,
and of the quad-double step's 41.2 s, the Jacobian 40.0 s (raw `od-corrector-mac/probe_time.log`).

d_oq equals d_qa to three digits at every order. So nearly all of the two quad-double forms' difference is the default
form's error, and the alpha form's quad-double series lies much closer to the octo-double one. The chain runs the
default form (`horizon_alpha 0`, in `pred_q/A2` and T113). Its quad-double series is wrong by 2×10⁻¹⁸ relative at order
1 and by 6×10⁻¹¹ at order 5, 10⁶ to 10¹⁴ times eps_qd G². The horizon series' cancellation in a² − 1 and a − a³,
which the alpha form removes (notes/LARGE_D_MIXED.md 10), costs digits ahead of G². The model eps_qd G² therefore
understates the default form's error, and the octo-double series is needed sooner in that form. Version 2 of the
script also records d_oq1, the octo-double series against the alpha form's quad-double one.

**The `--jet_o` pilot** (`od-mac/pilot*_jet_*.log`), one step from T113's start (`pred_q/A2/anm_pin3_D128.5559.npz`)
with T113's options and `--jet_o 1` in place of `--jet_q 1 --pred_q 1`, N = 8 and 2 threads to keep within the thread
budget beside the T113 report. Pass, fixed before the run: the first attempt converges and the state is saved.

The first pilot failed. With `--eps 1e-14` the step was a_max = 0.2246, the prediction had |F| 2.23×10⁻³, and the
quad-double corrector could not start from it. The quad-double path (`--jet_q 1 --pred_q 1`) at the same options fails
with the same digits, 2.23×10⁻³, and at N = 24 with a = 0.225 it predicts 2.83×10⁻¹² and converges (`pilot_jet_q24`).
The series to N = 8 and to N = 12 agree bit for bit through order 8 (a separate script). So the failure is the
truncation at N = 8, not the octo-double code: the Jacobian's entries reach 1.9×10¹⁷ (the LU's pivot range), so a
prediction must be right to about 10⁻²⁹ for |F| near 10⁻¹², and |z_9| a⁹ ≈ 1.2×10⁻¹³ × 1.5×10⁻⁶ ≈ 2×10⁻¹⁹ there.
The chain's `--eps 1e-14` is set for N = 24, where the truncation at a = 1 is 6×10⁻²⁵. The second pilot keeps N = 8
and caps the step at 0.0125, where |z_9| a⁹ ≈ 10⁻³⁰.

The second pilot passes (`od-mac/pilot2_jet_o.log`). At a = 0.0125 the octo-double prediction has quad-double |F|
3.00×10⁻¹⁵, and the quad-double corrector converges in 4 steps to 1.2×10⁻⁴⁴ on its first attempt; the state
`pilot2_jet_o/anm_pin3_D128.5684.npz` is saved. Its series took 531 s on 2 threads. The quad-double path at the same
options (`pilot2_jet_q.log`, 53 s for its series) predicts the same |F|, 3.00×10⁻¹⁵, and converges to the same Δ to 17
digits. At D 128.56 and this step the quad-double series' rounding is not what limits the prediction.

**`hp/ojet_check.py --check 0` at T113's last state, D 148.74** (`od-mac/ojet_T113_D148.log`, N = 24, 2 threads). G =
3.8×10²², so eps_qd G² = 1.7×10⁻¹⁸. Relative errors of the quad-double series by order, taking the octo-double one as
the reference (d_oq the default form, d_oq1 the alpha form, d_qa the two forms' difference):

| k | \|z_k\| | d_oq | d_oq1 | d_qa |
|---|---|---|---|---|
| 1 | 7.75e-4 | 6.67e-13 | 3.00e-13 | 6.65e-13 |
| 2 | 4.13e-6 | 1.82e-10 | 3.11e-11 | 1.86e-10 |
| 3 | 2.45e-8 | 2.24e-8 | 1.13e-8 | 2.24e-8 |
| 4 | 1.58e-10 | 1.68e-6 | 2.75e-7 | 1.71e-6 |
| 5 | 8.02e-12 | 1.19e-5 | 6.80e-6 | 1.20e-5 |
| 6 | 3.29e-12 | 8.42e-6 | 1.29e-6 | 8.59e-6 |
| 8 | 4.75e-13 | 2.89e-6 | 4.04e-7 | 2.95e-6 |
| 10 | 4.29e-14 | 9.16e-7 | 1.14e-7 | 9.37e-7 |
| 12 | 2.65e-15 | 2.77e-7 | 2.93e-8 | 2.83e-7 |
| 16 | 4.01e-18 | 2.29e-8 | 2.55e-9 | 2.38e-8 |
| 20 | 2.26e-21 | 2.76e-9 | 3.05e-9 | 4.41e-9 |
| 24 | 5.91e-25 | 9.40e-9 | 1.75e-8 | 1.64e-8 |

The full table, all 24 orders and the double-double series' d_dq (above 10³ everywhere), is in the log. The quad-double
series keeps about 12 digits at order 1 and 5–6 at orders 4–9, the worst near order 5 (1.2×10⁻⁵). From D 128.56 to
148.74 its order-1 error grew 3.1×10⁵ times and its order-5 error 2×10⁵ times, where G² grew 1.8×10⁶, about G^1.7. The
alpha form is better by a factor 2–10 here, not by the margin D 128.56 suggested, so switching forms does not
postpone the need for octo-double by much. T113's last steps were 0.031 long (raw-data repository
`T113-win/README.md`); whether the series' lost digits set that step is not tested here. The octo-double series took
3108 s on 2 threads against 477 s for the quad-double one, and its LU 254 s against 31 s.

## 4. Running the chain with octo-double jets

With T113's options, `--jet_o 1` in place of `--jet_q 1 --pred_q 1` (M = 32; N up to 31):

    cd hp && python3 -u anm_run.py RAWDIR RAWDIR/TASK/chain --state STATE.npz --kfreeze 3 --N 24 --eps 1e-14
        --h_max 1 --steps 300 --D_max 200 --threads 4 --corrector qd --tol_qd 1e-28 --qd_it 12 --trend T75 --jet_o 1

Each base then costs about 7 times the quad-double series' time on this Mac, about 1 h on 2 threads at N = 24.

## 5. The corrector in octo-double (2026-11-06)

The chain's corrector was quad-double (`anm_run.py --corrector qd`: `newton_qd` on `pinning.PinnedQ`, inside
`reseed.ElimQ` under `--reseed 2`). It stopped T129's chain2 at D 193.77, where each of four halvings ended in "no trial
step accepted" at max |F| 1.0–1.1×10⁻²⁸ against `--tol_qd` 1e-28 (raw-data repository `T129-win2/chain2.log`). This
section finds why, and adds the same corrector one level up, `--corrector od`.

### 5.1 Why the quad-double Newton stops

Every test starts from stored converged chain states (`T129-win2/chain/` and `chain2/`), on the pinned system of
`reseed.pinned` (the state's own held values, the segments planned at the state). The scripts and logs are in the
raw-data repository's `od-corrector-mac/` (6b3a1a7).

**The residual is accurate.** `step0_res.py RAW PLAN_TOL STATES` evaluates the pinned residual in quad-double and in
octo-double at the state's four parts (`step0_res.log`). Their difference is the quad-double residual's own error.

| D | pinned max \|F\| | \|F_qd − F_od\| | with four refinement steps (mutate 8) |
|---|---|---|---|
| 180.52 | 2.83e-30 | 1.74e-36 | 1.74e-36 |
| 185.52 | 2.30e-29 | 1.20e-35 | 1.20e-35 |
| 188.02 | 9.75e-29 | 1.34e-35 | 1.34e-35 |
| 193.77 | 1.00e-28 | 9.69e-35 | 9.69e-35 |

The plan at 1e-40 (27–30 Taylor steps) and 1e-48 (44–48) gives the same values to three digits as the chain's 1e-32
(17–18). The octo-double residual with eight refinement steps differs from the default's by 1e-107 to 4e-105. So the
residual at these states is right to 10⁻³⁵ in quad-double, far below the floor, and the plan does not move it.

**A tighter plan does not lower the floor.** `step0_floor.py RAW PLAN_TOL STATES` is `qd_floor.py` (plain
`newton_qd`, tol 1e-45, it_max 5) with the plan's tolerance as an argument (`step0.log`; the 1e-32 column is
`qd_floor.log`, the same procedure). The entries are the start and the last max |F|. No step lowered max |F|
below the start in any run at D ≥ 185.

| D | plan 1e-32 | plan 1e-40 | plan 1e-48 |
|---|---|---|---|
| 175.52 | 6.57e-32 → 1.71e-37 | | |
| 180.52 | 2.83e-30 → 1.59e-36 | | |
| 185.52 | 2.30e-29 → 1.45e-22 | 2.30e-29 → 1.45e-24 | 2.30e-29 → 1.39e-24 |
| 188.02 | 9.75e-29 → 7.93e-16 | 9.75e-29 → 8.56e-16 | |
| 193.77 | 1.00e-28 → 3.07e-16 | 1.00e-28 → 1.92e-17 (stalled) | |

**The quad-double step is wrong in the weak direction.** `step0_step.py RAW 1e-32 anm_pin3_D188.0246.npz` takes one
Newton step from the state in quad-double (`PinnedQ.newton_q`), in quad-double with the horizon solves refined four
steps (mutate 8), and in octo-double (`PinnedO.newton_o`), and evaluates the octo-double residual after each full step:

| step | \|dz\| (all in Delta) | LU pivots | max \|F\| after the full step | \|dz − dz_od\| / \|dz_od\| |
|---|---|---|---|---|
| quad-double | 6.59e-20 | 6.4e-12 .. 1.8e26 | 5.14e-14 | 0.45 |
| quad-double, four refinements | 1.35e-19 | 2.4e-11 .. 1.8e26 | 3.76e-14 | 0.14 |
| octo-double | 1.19e-19 | 1.5e-10 .. 1.8e26 | 4.37e-14 | |

A full step raises max |F| by fourteen orders in all three, so that rise is the step's quadratic term (in the horizon
rows, below), not rounding; newton_qd's dz test is made for it. What differs is the step itself: the
quad-double LU's smallest pivot is 24 times the octo-double one's too small, and its step in Delta is wrong by 45%.
Four refinement steps of the horizon solves (QD_REFINE is 2) recover part of it. The quad-double LU's smallest pivot
falls from 3.7e-9 at D 175.52 to 1.0e-13 at 193.77 (`qd_floor.log`), 3.7×10⁴ times, while its largest grows
600 times. The octo-double LU's smallest pivot is 1.3e-9 at 180.52 (quad-double 1.2e-9), 1.5e-10 at 188.02 (6.4e-12)
and 2.5e-11 at 193.77 (1.0e-13; `check_a.log`, `step0.log`, `d_step.log`), so the two part ways between 180 and 188.
A reading consistent with this, not tested further, is that the quad-double Jacobian's error, of order eps_qd G²
(5×10⁻¹² at 188), approaches the weak direction's pivot (1.5×10⁻¹⁰ in octo-double), so the Newton iteration loses its
contraction in that direction. Neither the plan's truncation nor the held offset (formed exactly in
double-double, its rounding in the measured |F| about 10⁻³⁵) is the cause. In octo-double eps_od G² is about 10⁻⁷⁵.

**The octo-double step needs damping there too.** Plain `newton_od` from the same state (`step0_od.py`, stopped after
its first step, `step0_od188.log`) rejected the full and the half step by its dz test and took lam 1/4: |dz| 1.2e-19
→ 8.1e-20, max |F| 9.75e-29 → 2.73e-15, in 782 s (three octo-double Newton steps on 3 threads). So the state at D 188,
which the quad-double corrector left 1.2×10⁻¹⁹ off in Delta, lies outside the full step's basin in the weak direction
even with an exact step. At 175.52 and 180.52 the converged floor runs moved Delta by 2.3×10⁻²⁴ and 8.5×10⁻²² in all.
After the full octo-double step the residual sits in the horizon block's rows alone, 6.4e-15 to 4.4e-14 in its p, m, a
and c rows and at most 2.0e-41 in every other block (`rows188.py`, `rows188.log`; the quad-double step's is alike). It
is the horizon series' quadratic term, which the projection of ElimQ and ElimO removes, so the octo-double base polish
runs inside ElimO too.

**A quad-double LU under the octo-double residual does not contract at D 253 either** (#858, 2026-11-15). Branch
`hp/mixed-corrector` (not merged) solves each step through the quad-double LU, with F − c in octo-double
(`octo_corrector.py wall --lu qd`). From #608's prediction at D 253.338
(`I608-dh610/restart4_d6/pred_pin3_D253.3382.npz`) it took max |F| from 1.15e-34 to 1.55e-40 and then stayed there.
Every trial of its next step, lam 1 to 1/256, had theta 1.000. There eps_qd times the largest pivot, 1.5e-64 × 1.5e36
≈ 2×10⁻²⁸, is far above the octo-double LU's smallest pivot, 7.9e-32 (the chain's step 5,
`I608-dh610/restart4_d6.log`), and the quad-double LU's smallest pivot reads 3.0e-17.
The same run with the octo-double LU (`--lu od`) diverged at its first step, max |F| 2.0e32, although the chain's own
corrector converged from that prediction to 2.0e-76 in 20 steps. The wall check plans its system at the re-seeded
prediction with the prediction's own held values, not the chain's stored plan and fit, and the cause of the divergence
is not known. Raw: `I858-dh610/` at 07169c6f.

### 5.2 What was added

- `hp/octo_corrector.py`. `PinnedO` is PinnedQ's offset on the octo-double methods: `residual_o` returns F − c in eight
  parts (`od_add_dd`), and `newton_o` returns dz + J⁻¹c (`olu_solve`, added by `od_axpy`) with F − c formed from
  `residual_o`, since the kernel's F in `newton_o` is rounded to double-double, 2⁻¹⁰⁶|c| ≈ 10⁻³⁵ on the held rows.
  `newton_od` is newton_qd's mode 'full' on it (the dz test, eight halvings), returning (z, hist, converged) the same
  way. `ElimO` is ElimQ for eight-part iterates: above the switch (pinned quad-double max |F| > 1e-15 at the point's
  quad-double rounding) the point is projected by `Reseeder.project` and its horizon data put back with parts 4–7 zero
  (`with_horizon`); below it plain octo-double Newton runs. A start whose projection fails above `start_F` raises
  `reseed.StartNotProjected`, as ElimQ. `save_o` writes save_q's keys and z4..z7, so `load_q` reads the first four
  parts; `load_o` reads eight (four-part files get zeros), `has_o` tells them apart. The helpers `o8`, `o8_of_q` and
  `q4_of_o` moved here from anm_run.py, which imports them.
- `hp/anm_run.py --corrector od --tol_od 1e-40` (`--qd_it` steps). Under `--jet_o 1` the start is the octo-double
  prediction `horner_o(Zo, a)` in all eight parts, its horizon data replaced by the re-seed's when that succeeds. The
  base polish starts from all eight stored parts, inside ElimO at the base's D under `--reseed 2` (the quad-double
  polish has no projection). A converged state is saved by `save_o` (meta `parts` 8), and under
  `--jet_o 1` the next base's series is taken at the eight parts (also on a restart from an eight-part file). The qd,
  dd and other paths are unchanged; `--accept_stall_qd` does not apply to od. M = 32 only, and `--reseed` needs
  `--reseed_q 1`.
- The checks, `octo_corrector.py planted` and `wall` (their docstrings).

Step 0 found no dependence on the segment plan's tolerance, so the corrector has no `--plan_tol` of its own (anm_run's
`--plan_tol` still plans the first base only, and each prediction is replanned at 1e-32).

### 5.3 Checks and their criteria (fixed before the runs)

- (a) Planted truth, `octo_corrector.py planted RAW T129-win2/chain/anm_pin3_D180.5246.npz`. The start is the
  converged state with its centre data and its nodes but the last moved by 10⁻¹² relative (random signs, sizes 0.5–1,
  seed 1), on the state's own pinned system. Pass: the octo-double corrector (ElimO, newton_od, tol 1e-40) converges
  with the octo-double pinned max |F| below 1e-40, and its Delta agrees with the quad-double corrector's from the same
  start (ElimQ, newton_qd to tol 1e-45 in 12 steps) to 10⁻³⁰. The task as set moved every node. A last node moved by
  10⁻¹² leaves the regular family by about G·10⁻¹² at the horizon, and the start's projection then failed (`probe_a.py`,
  `probe_a_last.log`: max |F| 3.62e-12, projection 'failed' in 249 s), so the last node stays at the truth and the
  projection succeeds (`probe_a.log`: 3.39e-12, 'u0q' in 88 s); `--last 1` moves it too.
- (b) The wall, `octo_corrector.py wall RAW T129-win2/chain2/pred_pin3_D194.2746.npz`: the stored prediction where
  chain2's quad-double corrector stalled at 1.12e-28 (Delta 1.6965746586979402 in `chain2/anm_run.jsonl`), re-seeded
  with the quad-double polish, then the octo-double corrector. Pass: its octo-double pinned max |F| below 1e-36.
- (c) The control, `planted ... --qd 0 --mutate_offset qd --Delta_ref <(a)'s quad-double Delta>`: PinnedO's J⁻¹c taken
  through the quad-double LU at the point's quad-double rounding. It must fail (a).
- (d) One chain step, `anm_run.py --corrector od --jet_o 1 --reseed 2 --reseed_q 1 --h_max 0.5 --steps 1` from
  `T129-win2/chain2/anm_pin3_D193.7746.npz` with T129's other options (N 24, eps 1e-14, trend T75), then a run with
  `--steps 0` from the eight-part state it saved. Pass: the step converges, and the restart's base polish converges.
- (e) Unchanged paths: one `--corrector qd` step (`--jet_o 1 --reseed 2 --reseed_q 1`, N 8, h_max 0.0625) from
  `T129-win2/chain/anm_pin3_D180.5246.npz` by the code of fc636e7 and by this change. Pass: the logs equal line by line
  with the times removed, and the records' Delta, |F| and step counts equal (`compare_e.py`).
- (f) `python3 check_numbers.py --selftest` passes.

### 5.4 Results

**(a) Planted truth: PASS.** The octo-double run (`check_a.log`) and the quad-double one (`--od 0 --Delta_ref`,
`check_a_qd.log`; the first run's quad-double half stopped on a bug since fixed) from the same start, max |F| 3.39e-12:

| step | octo-double max \|F\| | \|dz\| | quad-double max \|F\| | \|dz\| |
|---|---|---|---|---|
| 0 | 3.39e-12 → 5.92e-16 | 1.0e-12 | 3.39e-12 → 5.92e-16 | 1.0e-12 |
| 1 | 5.92e-16 → 1.63e-31 | 7.7e-16 | 5.92e-16 → 1.30e-26 | 7.7e-16 |
| 2 | 1.63e-31 → 7.61e-22 | 6.8e-24 | 1.30e-26 → 5.46e-30 | 3.2e-19 |
| 3 | 7.61e-22 → 6.86e-42 | 6.4e-34 | 5.46e-30 → 1.32e-20 | 1.0e-21 |
| 4 | 6.86e-42, converged | 6.4e-34 | 1.32e-20 → 5.30e-27 | 3.4e-26 |
| 5 | | | 5.30e-27 → 1.59e-33 | 2.2e-28 |
| 6–11 | | | 1.59e-33 → 1.69e-36, then 1.4e-36 to 5.8e-37, stopped after 12 | 4.7e-32 to 1.5e-42 |

The octo-double corrector converged in 5 steps (1559 s on 3 threads, 3 projections, all u0q) to 6.86e-42, below 1e-40.
Its Delta is 1.700531269818162204386381037834122353007, the quad-double one's 1.700531269818162204386381037834122235155,
1.18×10⁻³⁴ apart (criterion 10⁻³⁰). Step 2's rise to 7.6e-22 is the horizon rows' quadratic term again; the next step
removes it. The quad-double step already differs at D 180.5: its Delta step at step 0 is −2.93e-17 against −3.09e-17,
and from step 2 on it converges linearly to its floor near 1e-36. The two LUs' smallest pivots agree here (1.2e-9 and
1.3e-9). The octo-double Delta lies 8.5×10⁻²² from the stored state's, the move the quad-double floor run
(`qd_floor.log`) made from it.

**(b) The wall: PASS** (`check_b.log`). The re-seed of `pred_pin3_D194.2746.npz` succeeded in 83 s and left pinned
max |F| 5.16e-20 in octo-double. The octo-double corrector then converged in 3 steps, all full:

| step | max \|F\| | \|dz\| | dDelta | projections |
|---|---|---|---|---|
| 0 | 5.16e-20 → 1.34e-34 | 6.7e-19 → 9.7e-35 | +6.69e-19 | the trial projected (u0q) |
| 1 | 1.34e-34 → 1.84e-41 | 9.7e-35 → 4.2e-57 | −4.24e-35 | skipped |
| 2 | 1.84e-41, converged | | | |

629 s on 3 threads from the prediction, the re-seed included. The LU's pivots are 1.7e-11 .. 1.6e27. Delta is
1.69657465869794019449316000856225522831, and the quad-double stall's recorded Delta is 1.6965746586979402 (17 digits,
float64 of its first two parts, `chain2/anm_run.jsonl`), the same to those digits. The first step's trial carried the
horizon rows' quadratic term above ElimO's switch, and its projection removed it, which is the mechanism the plain
octo-double Newton at D 188 lacked.

**(c) The control fails (a), as it must** (`check_c.log`, exit 1). With J⁻¹c through the quad-double LU the first
step is |dz| 2.2e-6 instead of 1.0e-12. No trial of its nine was accepted, so the corrector stopped at the start's
3.39e-12, and its Delta lies 8.5×10⁻²² from (a)'s quad-double one, against 1e-40 and 10⁻³⁰. It took 4340 s, the
trial points' projections mostly failing (2 u0q, 3 ladder, 6 failed).

**(d) One chain step and a restart: PASS** (`run_d.sh`, `d_step.log`, `d_restart.log`). The base polish, inside ElimO
from chain2's four-part state at D 193.77, took three full steps, 1.00e-28 → 2.37e-34 → 8.93e-42, its first moving
Delta by −9.19e-19 (its trial projected once). The octo-double series at the polished base (2991 s on 3 threads) has
the record of chain2's last base to the printed digits: a_max 2.058, |z_N| 3.18e-25, ratios 246.4 220.9 106.5 3.4. The
step at a = 0.5 re-seeded in 84 s, and the corrector converged in three full steps, 1.36e-19 → 7.52e-35 → 3.20e-51,
in 518 s; the state `anm_pin3_D194.2746.npz` holds eight parts (`load_q` reads its first four, `has_o` is true). Its
Delta, 1.69657465869794022 − 2.4348e-17, differs from (b)'s, 1.69657465869794022 − 2.4350e-17, by about 2×10⁻²¹.
(b) holds the harmonics at the prediction's own coefficients rounded to float64, the chain at the trend's, and the
two predictions come from different bases (chain2's and the polished one).
The restart (`--steps 0`) from that state started at 5.96e-36, since its segments are planned at the state rather than
at the step's re-seeded prediction, and converged in two steps to 2.85e-58, moving Delta by −6.25e-29. So a replanned
segment plan moves the root by about 10⁻²⁸ in Delta at D 194.

**(e) Unchanged paths: PASS** (`run_e.sh before|after`, `compare_e.py`, `compare_e.log`). The code of fc636e7 and
this change ran the same `--corrector qd --jet_o 1 --reseed 2 --reseed_q 1` step from D 180.52 (base polish 2.83e-30,
the octo-double series at N 8 in 660 s, a = 0.0625, the corrector 8.69e-20 → 9.96e-31 in two steps, Delta
1.700511940714). Their 12 log lines are equal with the times removed, the records' D, |F|, Delta, step counts and
moves are equal, and the saved states are equal bit for bit, meta included. The pre-change copy needed
`solver/data/formula_coefficients.json` beside it, which its first run lacked.

**(f) `check_numbers.py --selftest`: PASS**, 1043 of 1043 checks pass and each rejects a value shifted by one unit
(`check_f.log`).

## 6. Running the chain with the octo-double corrector

T129's options with `--corrector od --tol_od 1e-40` in place of `--corrector qd --tol_qd 1e-28` (M = 32, `--jet_o 1`):

    cd hp && python3 -u anm_run.py RAWDIR RAWDIR/TASK/chain --state STATE.npz --kfreeze 3 --N 24 --eps 1e-14
        --h_max 0.5 --steps 300 --D_max 1000 --threads 18 --corrector od --tol_od 1e-40 --qd_it 12 --trend T75
        --jet_o 1 --reseed 2 --reseed_q 1

A quad-double state (four parts) as the start is polished in octo-double first. An octo-double Newton step took
145–360 s on 3 threads of the Mac in these runs, against 19–41 s for a quad-double one, nearly all of it the Jacobian
(`newton_o`'s timing, 355 s of 360 s at D 188 under load, `probe_time.py`, `probe_time.log`). From a prediction the
corrector took three steps in (b) and (d), 518–629 s with the re-seed.

## 7. The mode matrix in octo-double and #542's Beyn residues (2026-12-03)

#542 asks whether the extra zeros of det M at D 54–61 (notes/MODE_COUNT.md 5) are modes, by reading each zero's null
vector from Beyn's contour residue. In double-double that residue carries a junk floor on p1's weak ladder of about
10⁻³² (max |S⁻¹ b|)², which reaches the signal unless the unit roundoff is at most about 1.7×10⁻⁵⁷, and the
double-double mode matrix itself carries build noise of 2.3×10⁻²⁰ in Ruiz-scaled units. This section builds the mode
matrix and its LU in octo-double at M 48 (#1157) and runs #542's Beyn residues at the three zeros known in advance on
the D 55, M 48, kf 23 state of #238. Raw `I1157-win2/` (b7983e51, e3d2ca8c, ca3da04b) and `I1157-mac/` (61ad54a0).

### 7.1 What was added

- multishoot 5.3.1, `Shooting::mode_matrix_c`: M(λ) at a complex rate on lanes with two tangents in quad- or
  octo-double (`Qun<2>`, `Oun<2>`), read as λ's real and imaginary parts. The horizon's two tangents are solved together
  at the complex rate.
- multishoot 5.3.2: each column of the Jacobians and mode matrices is its own rayon task. Under rayon's default split
  the run of centre-block columns (the centre series to order 420) fell to one thread, so an octo-double build took
  729–987 s on 15 threads of win2, 650–900 s of it on one core. With one task per column it takes 137–171 s, with
  bit-identical results (multishoot's suite on NEON and portable; hp's `highm_check.py` ref 72 of 72 and jets 28 of 28
  bit-identical, scaled passes, and the jets control `--mutate=kappa` differs in 28 of 28).
- hp `model.rs`, `python.rs`: `Solver.mode_matrix_o`, M(λ) in octo-double at M 32 and 48, and `Solver.mode_solve_o`,
  one LU with partial pivoting of the real form [[Re, −Im], [Im, Re]] (order 2304 at M 48).
- `hp/mode_o_check.py` checks the build on a stored state, `hp/beyn_o_planted.py` is #542's planted pre-check, and
  `hp/beyn_o_controls.py` the residue at one known zero.
- The contour sum. 67 nodes on a circle about c. The trapezoid weights (τ_j − c)/N are not exact at the nodes as
  rounded to f64, and miss by about 10⁻¹⁷ of the analytic part's amplitude (2.5×10²⁸ here). The weights used are exact
  on 1/(τ − c) and (τ − c)^m, m = 0..65, at the rounded nodes (a Vandermonde solve at 600 bits, moment defect below
  10⁻¹⁸⁰). M(conj λ) = conj M(λ) bit for bit, so with real probes 34 nodes are solved and their conjugates summed.

### 7.2 Checks of the build

Each check has a control that fires.

| check | result | control |
|---|---|---|
| hp tests, M 8: a real rate gives the real matrix bit for bit | bitwise | `JAC_MUT_TANGENT_ORDER` differs |
| hp tests: complex rate, quad- against octo-double | 2.3e-62 | 6.2e-2 and 1.08 |
| hp tests: Cauchy-Riemann at h = 2⁻⁶⁰ | 8.3e-38 | 0.18 |
| hp tests: the conjugate rate gives the conjugate matrix | 0 entries differ | one ulp: 5120 |
| D 55, M 48: octo-double's real part against double-double, relative | 1.95e-22 (≤ 1e-18), Im 0 | 1.0 |
| D 55: second differences along the real axis at h = 2⁻¹⁰⁰, 2⁻⁹⁹, 2⁻⁹⁸ | ratios 4.0000000000 | double-double: 1.13, 0.97 |
| D 55: solve at 0.25i, max \|M x − b\| / max \|b\| at 600 bits | 8.0e-104 (≤ 1e-90) | tangents swapped: 1.0e24 |

A build, LU and solve takes 153–163 s on win2 (15 threads), against 1.3 s for a double-double build.

### 7.3 Planted pre-check

S0 = S(1.7) in octo-double. The pencil is S0 with column k replaced by τy, which is #542's S0(I − x xᴴ) + τ y xᴴ at
x = e_k, exact in octo-double. Its one zero is τ = 0, and S_pl(τ)⁻¹ b = r e_k / τ + c with c the same at every node.
k = 988 is the component of S0⁻¹ b of least magnitude, so S0's near-null directions stay in the pencil. 225 s on win2.

| | value |
|---|---|
| max \|S⁻¹ b\| over the nodes | 3.9e24 (gate: at least 1e20) |
| r | −2.275e-4; x_k τ agrees over the 68 nodes to 2.1e-105 of \|r\| |
| c over the nodes | spread 1.3e-84 |
| circle \|τ − 0.3\| = 1: \|x_k − r\|, and max over i ≠ k of \|x_i\| | 1.3e-15 and 1.4e-82 of \|r\| (gate 1e-12, #542's floor) |
| circle \|τ − 3\| = 1, no zero: max \|x\| | 1.1e-32 of \|r\|, the outside pole's aliasing as predicted |
| control: double-double solves | floor 6.7e16 of \|r\|: fails, as it must |
| control: trapezoid weights at the rounded nodes | floor 5.9e11 of \|r\|: fails |
| control: weights 1/N (#542's mutant) | floor 1.7e28 of \|r\|: fails |

### 7.4 The three controls

Radius 0.2 about λ_phys = 2.04768412771239 and λ_g = 1 + ⟨c₁⟩ = 0.8903164674, and 0.1 about 0, so that the nearest
other zero of #238's count (0.1996 ± 0.2548i, then λ_g and λ_phys; the poles lie on Im λ = ±ω, ω = 3.44) is at least 3
radii away. Two random real probes. Gates, from #542: the probes' residues parallel, 1 − |cos| ≤ 1e-6; Beyn's first
moment puts λ* within 1e-3 of the known value; σ_true = |S(λ*) y| / |y| ≤ 1e-18 in the Ruiz-scaled unknowns y (the
product at 600 bits from S(λ*) built in octo-double); at 0, the residue parallel to ∂θz, 1 − |cos| ≤ 1e-6. The
trapezoid, 1/N and double-double variants must fail them. About 89 min a control on win2.

| | λ_phys | λ_g | 0 |
|---|---|---|---|
| λ* | 2.04768412771209 | 0.89031646753511 | −4.99e-9 |
| probes, 1 − \|cos\| | 4.1e-96 | 5.8e-53 | 1.7e-51 |
| σ_true, Ruiz-scaled | 6.2e-36 | 1.1e-28 | 1.1e-28 |
| 1 − \|cos(x, ∂θz)\| | | | 0.998: fails |
| m1, m2, k* (#542's measures, Ruiz-scaled) | 0.038, 1.3e-3, 1 | 0.78, 2.2e-3, 23 | 0.98, 2.2e-4, 23 |
| r(40), r(64) | 3.4e-10, 9.0e-12 | 3.7e-9, 6.3e-11 | 1.9e-8, 3.9e-10 |
| trapezoid control: probes, λ* off | 6.8e-4, 1.2e-3: fires | 1.3e-9, 1.2e-6: does not fire | 1.7e-16, 4.4e-9: does not fire |
| 1/N and double-double controls | fire | fire | fire |

At λ_phys the residue is smooth, with m1 0.038 and k* 1, where #542's double-double inverse iteration gave m1 0.96 and
k* 23. At 0 the contour holds one simple zero, at λ* = −5.0×10⁻⁹, and its residue is a rank-one null vector, but it
lies 98% on p1's weak ladder (k* 23) and nearly orthogonal to ∂θz, whose m1 #542 measured at 3×10⁻¹⁹. λ_g's residue
lies 78% on the weak ladder.

### 7.5 Whether ∂θz is a null vector of S(0)

`hp/beyn_o_dtheta.py` (raw `I1157-win2/diag/`) builds S(0) in octo-double and forms products with it at 600 bits from
the octo-double entries and f64 vectors, so it resolves residuals down to about 10⁻¹⁶. 3 min on win2.

| vector | \|S(0) y\| / \|y\|, Ruiz-scaled | m1 | k* |
|---|---|---|---|
| ∂θz | 3.3e-12 | 3.4e-19 | 1 |
| the 0 control's residue x | 2.7e-11 | 0.98 | 23 |

- ∂θz is not a null vector of the pinned S(0) at octo-double precision: its residual is 3.3×10⁻¹², where x reaches
  1.1×10⁻²⁸ at its λ\*. x's 2.7×10⁻¹¹ at λ = 0 is what its distance to λ\* = −5×10⁻⁹ leaves.
- S(0)∂θz lies in the rows of the last four of the 24 blocks (blocks 22, 23, 20 and 21: 31%, 29%, 24%, 15%; every
  other block below 3×10⁻⁶).
- With p1's harmonics 14..23 removed from both, which removes 97.7% of x (Ruiz-scaled), x and ∂θz still differ:
  1 − |cos| 0.49 Ruiz-scaled and 0.78 in the plain unknowns, against 0.92 and 0.998 with nothing removed. Removing
  14..48 gives the same. So x is not ∂θz plus a weak-ladder part.

So S(0) has two nearly orthogonal directions of small residual, ∂θz and x, and the contour holds the pole of only one
of them, x's. Not determined: which equations of blocks 20–23 break the translation symmetry (their discretization,
the pins, or ∂θz's form for those blocks), and whether S(λ)∂θz changes with λ, which a build at λ = ±0.05 would show.

### 7.6 Discrepancies (reported, not fixed)

1. **The 0 control fails its ∂θz gate**, so by #542's rule the extra zeros are not run. 7.5 has what it shows.
2. **The trapezoid control does not fire at λ_g and 0.** It leaks about 10⁻¹⁷ of max |S⁻¹ b| (7×10²⁴ to 8×10²⁵),
   which stays under #542's gates where the residue is large (6.8×10¹³ at λ_g, 3.8×10¹⁶ at 0) and only just exceeds
   them at λ_phys (5.1×10¹⁰). The 1/N and double-double controls fire at all three. The gates were not changed.
3. **#542's m1 bar loses its force.** Its bars are 10 and 100 times the controls' largest m1, here 0.98, so 9.8 and 98,
   which no share reaches.
4. **λ_g's λ\* lies 1.0×10⁻¹⁰ from 1 + ⟨c₁⟩**, inside the 10⁻³ gate, though `modecount_common` takes 1 + ⟨c₁⟩ as the
   zero itself.
5. **#542's floor law.** #542 measured the double-double floor at 1.29 times 10⁻³² (max |S⁻¹ b|)². In the planted
   pre-check the double-double floor is 8.3×10⁻⁵ of ε (max |S⁻¹ b|)² and the octo-double one 1.5×10⁻⁹ of it. The
   pencils differ (S0 Ruiz-scaled there, unscaled here; a band vector x there, e_988 here), so the law is a scale here,
   not a bound. #542's `law_check.py` also takes octo-double's unit roundoff as 10⁻⁶⁴, which is quad-double's;
   octo-double's is 2⁻⁴¹⁸ ≈ 1.5×10⁻¹²⁶.
6. **The solve check's first gate could not fire.** The backward error max |M x − b| / (max |M| max |x| n) stayed small
   for two wrong solutions (the LU at the conjugate rate, 4.7×10⁻¹⁶; the tangents swapped, 3.8×10⁻¹⁵), because x is
   dominated by directions M nearly annihilates (max |x| 3.7×10²⁷ for max |b| 3.4, pivots down to 1.3×10⁻¹⁴). The gate
   is now the residual against b (7.2), whose control fires. Its bound 1e-90 was set from a scale max |M| max |x| /
   max |b| estimated at 10³³; measured, it is 2.5×10³⁵.
7. **A first double-double control of the planted pre-check could not fire.** It cut the octo-double node solutions to
   two parts, but that pencil's analytic part is the same at every node and cancels exactly. Double-double node solves
   replaced it before the run.

### 7.7 Reproduction

From `hp/`, with RAW the raw-data repository and TASK its task folder:

    python3 -u mode_o_check.py STATE RAW/TASK --kf 23 --threads 15
    python3 -u beyn_o_planted.py STATE RAW/TASK --kf 23 --threads 15 --workers 15
    python3 -u beyn_o_controls.py STATE RAW/TASK NAME --inst542 RAW/I542-dh170/code --fine 40=F40,64=F64
        --kf 23 --threads 15
    python3 -u beyn_o_dtheta.py STATE . RAW/I542-dh170/code RAW/TASK/beyn_o_zero_x.npz

with STATE = `RAW/I238-macm3/D55/hp_data_after/modecount_state_D55.0351_M48_kf23.npz`,
F40 = `RAW/I231-macm3/D55_M40/hp_data_after/modecount_state_D55.0351_M40_kf23.npz`,
F64 = `RAW/I252-mac/states/modecount_state_D55.0351_M64_kf23.npz` and NAME one of phys, gauge and zero. On win2 with
15 threads: the build check 28 min, the planted pre-check 225 s, a control about 89 min.
