# Larger τ resolutions for the double-double solver (`hp/`), and how far toward D = 3 they get

Status: done (branch `wip/high-m`); stage 1 verified, the pilot stopped by its 10-hour rule at D = 3.15.

**Summary.**

- **Larger M.** The kernel runs at M = 160, 192, 256, 320 and 384 besides 8–128. Above M = 128 the mixed-precision
  Newton step builds and factors its f64 Jacobian in block storage (a staircase LU over the multiple-shooting blocks,
  `model::jacobian_block` on multishoot's `jacobian_staircase`), never as the dense n × n matrix: 8–12 times less
  memory. The dense paths (exact double-double Jacobian, Levenberg–Marquardt, γ's mode matrix) refuse above M = 128. No
  FFT derivative: the τ-derivative is 24–46% of the Jacobian's time at M = 160–192, not enough to pay for a rebuild
  (section 4).
- **Verification (section 2).** Everything at M ≤ 128 is bit-identical to main (17 + 168 outputs compared); `cargo
  test` passes; the block step equals the dense step to the dense f64 LU's own rounding at M = 16–128, and its two
  controls fire; Newton converges to the same solution (Δ to 1.3×10⁻³⁰).
- **D = 3.7, M = 80 to 256 (section 3).** Δ changes by −1.24×10⁻⁹, −3.4×10⁻¹¹, −3.2×10⁻¹⁵ and −1.6×10⁻¹⁸ from M = 80 to
  96, 128, 160 and 192, and −3.2×10⁻²¹ to M = 256 (|F| ≤ 3.4×10⁻²⁹ throughout), shrinking fast but not at one rate. The
  local machine's M = 96 value and M 80 → 96 change agree. M ≥ 192 needed a node set with the first node at 0.0025 and
  the last at 0.9 (section 1.4): its weakest directions are nonlinear there, which neither the f64 Jacobian nor exact
  Jacobian–vector products fix.
- **Time and memory (section 4).** One Newton step on the 2 cores with nothing else running: M = 160 90–100 s on
  230–280 Taylor steps (4.5 minutes on a 700-step pass-1 plan), M = 192 3.4 minutes on 327 steps (7 on 723), M = 256
  11 minutes on 564 steps (19–20 on 972); the Jacobian is 98–99% of it. The peak RSS of a solve is 0.4–0.8 GB up to
  M = 256. M320_SUMMARY
- **The pilot (section 5)** went from D = 3.7 to **D = 3.15: Δ = 2.9613196424560031 at M = 256, error estimate
  9.3×10⁻¹²** (the change from M = 192), in 10.5 hours, and stopped by its 10-hour rule. M = 80 sufficed to 10⁻⁸ down
  to D = 3.55, 96 to 3.4, 128 to 3.175 and 160 at 3.15. It matches the local machine where they overlap, and the
  README's formula to 7.6×10⁻⁶ (its stated accuracy is 10⁻⁵). On the way the node set had to follow D (first node
  0.0025 → 0.00125 → 0.000625; the last node is due next), most solves needed two passes, and the driver gained
  rules for starts, plans, failures and the budget (5.4).
- **Projection (section 6):** D = 3.1 about 2–3 more hours at M = 192 / 256; D = 3.05 about 9–25 more hours at
  M_w = 256–320 and M_n up to 384, on the 2 cores.
- **Discrepancies for the coordinator:** (1) `hp/lowD_cost.py` on main prints a time exponent of −1.29 "from
  M = 64" where `hp/data/lowD_logs/cost.log` has 3.03 (an 11-node M = 64 record at 180 s per iteration in
  `hp/data/lowD_dd.jsonl`); (2) `lowD_dd.py --auto_nodes` re-nodes with `driver.renode`'s default Taylor step 0.004,
  which blows up toward a node at 0.9 at M = 160 (0.001 works), and its rule cannot move the last node past 0.85,
  which D < 3.15 will need; (3) the earlier records (`hp/data/lowD_dd.jsonl`, the local machine's runs) planned from
  resampled starts, so their plans are 2–4 times finer than needed (time, not accuracy); (4) the local machine's
  "M = 80 does not resolve D ≤ 3.40" is right for Δ to 10⁻⁸, but its failing M 80 → 96 lifts are more likely the
  centre series of the resampled start at its first node 0.005 (5.4): here, with 0.0025, that lift converged at
  D = 3.40.

## 1. What changed

### 1.1 Sizes

The kernel's τ grid is M = 8B collocation points on the half period, with B a const generic (`Ctx<B>`, `Fl<T, B>`).
`hp/src/python.rs` now builds B = 20, 24, 32, 40 and 48 besides the old 1–16, so M = 160, 192, 256, 320 and 384 run.
Nothing else in the kernel assumed M ≤ 128: the fields, the τ-derivative matrix (`DMat`, M × M), the horizon LUs
(M × M, ks + 1 of them) and the Cauchy sums are all sized from B or allocated on the heap. On the Python side,
`driver.resample_z`, `dmat_odd` and `phase_weights` take any M.

Two things grow with M and were changed so they fit:

- **The horizon LUs** (ks + 1 double-double M × M factorizations, 0.6 GB at M = 384 and ks = 250) were cloned once per
  Jacobian when no mode-matrix shift was set (`lus_t = lus.clone()` in `model::jacobian_lanes`). They are now shared
  by reference; the shifted set is built only for a mode matrix (λ ≠ 0). This changes no number.
- **The worker threads' stacks**: the field arrays live on the stack (a state of `Dtn<8>` lanes at M = 384 is 120 kB),
  so the rayon pool is built with 256 MB stacks (`python.rs`; only the pages touched are used). This changes no
  number.

### 1.2 Block storage of the Newton system (`model::jacobian_block`, multishoot's `jacobian_staircase`)

The Jacobian of the multiple-shooting system (n = 4M(K + 1) + 1, K nodes) was built and factored as a dense n × n
array; `DDLu` skips its zero blocks in time, not in memory. At M = 256 and K = 13 (n = 14 337) a dense f64 Jacobian
is 1.6 GB and a double-double one 3.3 GB. The mixed-precision Newton step now has a block-storage path that never
forms the dense matrix:

- **Structure.** Residual block b (4M rows) depends on two neighbouring groups of unknowns and on Δ: block 0 on the
  centre data (p1, c0) and node 0, block b = 1…K−1 on nodes b−1 and b (whichever way its segment runs, so
  `match_node` layouts work), block K on node K−1 and the horizon data (m_h, a_h). The phase row depends on p1 only.
- **Δ.** Δ enters every block. The factorization works on an augmented system with one copy δ_b of Δ per residual
  block and link rows δ_{b−1} − δ_b = 0. With the column groups g_0 = (p1, c0), g_t = (δ_{t−1}, node t−1),
  g_{K+1} = (δ_K, m_h, a_h) and the row groups (phase, block 0), (link, block 1), …, (link, block K), row group s
  touches only g_s and g_{s+1}.
- **Staircase LU.** Gaussian elimination with partial pivoting then runs in steps: step s factors the columns of g_s
  (pivot candidates: the rows left over from step s−1, which are zero outside g_s, and row group s) and hands the
  rows it did not pivot on, now holding the Schur complement on g_{s+1}, to step s+1; the last step is square. This
  is exactly partial pivoting on the augmented matrix in this order (rows further down never hold a step's columns),
  so it has that algorithm's stability, and all fill stays inside the steps. Each step is the blocked right-looking
  LU of `DDLu::factor_f64`, restricted to the first np columns of a rectangular block (`block::lu_rect`).
- **Solves** are double-double with the f64 factors, as on the dense mixed path. With E the copy of Δ into every δ_b
  and S the selection of the non-link rows, J = S J_aug E, so J⁻¹ = P J_aug⁻¹ Sᵀ and J⁻ᵀ = S J_aug⁻ᵀ Pᵀ for any P
  with P E = I; P reads Δ from δ_0. `solve`, `solve_t` (the sensitivities ∂Δ/∂F) and `solve_many` are implemented.
- **The Jacobian** is built block by block (`model::jacobian_block`): for residual block b, the columns of its tasks
  come from the same `jac_columns_n` / `jac_column` as in `jacobian_lanes` (in parallel), so every entry equals the
  dense f64 Jacobian's; they are written with the −I of the target node, the Δ column (into δ_b) and, for block 0, the
  phase row straight into step b's array, and that step is factored before the next block is built. Peak memory is
  the factors so far plus one block.
- **Python.** `Solver.newton_mixed(..., block=None)` uses block storage when M > 128 and the dense path otherwise, so
  every result at M ≤ 128 is unchanged; `block=True` forces it at any M (tangents 1 or 4, `dd_base` with 4; f64 LU
  only). The stored LU (dense or block) serves `chord`, `lu_solve`, `lu_solve_t` and `lu_solve_many`.
  `Solver.lu_info()` gives the factors' size and, for block storage, the seconds of the staircase LU's fill and of its
  factorization. Since #523 the fill only copies the columns, which multishoot forms before the factorization (section
  4, #1040).
  `block_mutate` and `jac_mutate` are the controls and the timing hook of `hp/highm_check.py`.
- **Not supported in block storage:** the frozen-harmonics layout (`kfreeze` couples the horizon block to p1) and
  the mode matrix (γ). Above M = 128 the dense paths (`jacobian`, `jacobian_f64`, `newton`, `lm_steps`,
  `mode_matrix`, `mode_det`, `lu_factor`, `newton_mixed(block=False)`) refuse with a message: the dense
  double-double Jacobian at M = 160 would be 1.3 GB. So the exact double-double Jacobian, the Levenberg–Marquardt
  fallback and γ stop at M = 128. In `driver.newton_solve(jac="f64")`, a step without decrease is retried with the
  exact Jacobian at M ≤ 128 as before, and above it with the `dd4` f64 Jacobian (f64 tangents on a double-double base
  trajectory) in block storage.

For later work on the Jacobian (a double-double horizon block, a double-double Jacobian-vector product): the block
path calls the per-block column functions (`jac_columns_n`, `jac_column`) and needs nothing else from
`jacobian_lanes`; a new kind of column only has to produce, per residual block, the 4M rows of each column task
(`jac_tasks`) as `jac_columns_n` does, and `jacobian_block`'s `fill` closure places them (input fields by
`Ctx::block_inputs`, the target by `Ctx::block_target`, Δ into the block's δ copy). `jacobian_lanes` itself changed
only in not cloning the horizon LUs.

### 1.3 Taylor plans of resampled states

A state resampled to a larger M needs 3.5–4 times more Taylor steps than the converged solution at that M (plan
tolerance 10⁻³⁰, hmax 0.05, D = 3.7: converged states 56, 72, 86 steps at M = 48, 64, 80; M = 48 resampled to 64,
272; 64 to 80, 311; 80 to 96, 346; 80 to 128, 366). The resampled state's new top harmonics come out of the products
as aliasing terms that the τ-derivative amplifies; near the solution they are small. A coarser plan blows up on the
resampled state (|F| = NaN at M = 128 on the 86-step plan of the M = 80 state), while the converged states keep
|F| = 4–7×10⁻³⁰ on their own plans from 56 up to 311 steps. So the solves here use two passes when the resolution
goes up: pass 1 on the resampled state's own plan to |F| ≤ 10⁻¹⁴, pass 2 on the plan of the pass-1 state to
10⁻²⁸; the continuation reuses the plans of converged states (1.5). The earlier records
(`hp/data/lowD_dd.jsonl`; the local machine's runs) planned from the resampled starts, so their plans are finer than
needed: that costs time, not accuracy.

### 1.4 The weakest directions at M ≥ 192 (D = 3.7)

At D = 3.7 the lift to M = 192 (from the converged M = 160 state, pass 1 on its 511-step plan) did not converge
with plain f64-Jacobian Newton: |F| 5.7×10⁻¹⁰ → 5.0×10⁻¹⁰ → 3.8×10⁻¹⁰ with line-search factors 0.125 and 0.25, steps
|dz| ≈ 10⁻⁷ (200 times |F|), and the largest LU pivot up from about 10 (M ≤ 160) to 1.9×10³
(`hp/data/lowD_highM/logs/lift_M192_plain_newton.log`). `python3 highm_diag.py jac` at that state (three f64 Jacobians
that differ only in rounding, block storage; `hp/data/lowD_highM/logs/diag_jac_M192.log`, and `diag_jac_M128.log` for
M = 128) gave:

| | f64x4 | f64x1 | dd4 |
|---|---|---|---|
| Δ correction of the step | +6.9×10⁻¹³ | −3.6×10⁻¹³ | −1.1×10⁻¹³ |
| \|(J − J̃) dz\| (linear-model mismatch at t = 10⁻³) | 1.2×10⁻¹² | 1.2×10⁻¹² | 4.1×10⁻¹³ |
| \|F(z + dz)\| (\|F(z)\| = 3.75×10⁻¹⁰) | 1.8×10⁻⁸ | 3.7×10⁻⁹ | 2.2×10⁻⁹ |

The steps differ by 9–38% between the variants and the sensitivities ∂Δ/∂F by 6–50%, while at the converged M = 128
state the same comparison gives 2–3×10⁻⁷ and 10⁻⁵. Along each step the Jacobian is accurate to first order (the mismatch
is 0.1–0.3% of |F|); what differs is the component in the weakest directions, which only the rounding fixes. Those
components wreck the series (`python3 highm_diag.py radius`, `diag_radius.log`): at the M = 160 solution the horizon
series has radius 0.28–0.30 in u (u₀/r = 0.7, tail 2×10⁻⁴¹) and the centre series 0.017–0.020 (x₀/r = 0.3); at the
M = 192 state after the damped steps (|F| = 3.75×10⁻¹⁰; `hp/data/lowD_states/highm_p1_D3.7000_M192_stalled.npz`) they
are 0.21 (u₀/r = 0.93, tail 3.7×10⁻¹¹) and 0.007 (x₀/r = 0.6–0.8), for every τ-harmonic. These are the "junk" directions
of `driver.deflated_newton` (top centre and horizon harmonics, coupled to the matching point only exponentially weakly):
at D = 3.7 the M = 192 grid is far beyond what Δ needs (its top harmonics are 10⁻¹³–10⁻¹⁵), so they are weaker than the
f64 Jacobian's rounding can resolve. dd4 (double-double base trajectory) does not help, since its tangents are f64.

**Not only the rounding: the weak directions are nonlinear there.** The large-D agent ran its correction loop (GMRES
with exact double-double Jacobian–vector products, the f64 LU as preconditioner; `driver.newton_solve(jac="f64g")`,
branch `wip/largeD-mixed` at 127d606, notes/LARGE_D_MIXED.md §8) on the stalled state: the loop corrects the f64 step,
which was off by 0.3–4.7 of its own size, to 10⁻¹¹ in 12 products per step, but the exact steps are still cut back by
the line search (λ = 1/2, 1/4, 1, 1/8), and |F| stays at 1.4–2.0×10⁻¹⁰ over four Newton calls (stopped after
2 h 19 min under load 10–13). At |F| ≈ 2×10⁻¹⁰ an exact step of |dz| = 10⁻⁷–3×10⁻⁷ is already outside the range of
the quadratic model. So the stall comes from the nonlinearity of the weak directions, and only in part from the f64
Jacobian's rounding (which misplaces the step, and which the loop removes). That fits what cured it: on a node set
where both series are evaluated well inside their radii (below), the same lift took full steps and converged
quadratically.

**The cure was the node set, not the Newton step.** The start itself (the M = 160 solution resampled to 192, before any
step) already has series tails of 10⁻²⁰ (centre, first node 0.005) and 1.5×10⁻²² (horizon, last node 0.8), against
2×10⁻⁶⁰ and 2×10⁻⁴⁰ for the M = 160 solution it came from; filling the new harmonics by each field's geometric trend
(`lowD_dd.fill_tail`) changes that only to 2×10⁻²¹ (`python3 highm_diag.py start`, `diag_start.log`). With the first
node at 0.0025 the centre tail of that start is 3×10⁻⁵⁰ (8.5×10⁻⁵⁰ at M = 256), and with a node at 0.9 (u₀ = 0.1) the
horizon tail is 3×10⁻⁹⁷ (2×10⁻⁶⁸ at M = 256); with the last node at 0.8 the horizon series of the M = 256 start diverges
(tail 10⁷). On the 15 nodes 0.0025, 0.005, 0.01, …, 0.8, 0.9 the M = 192 lift took its first step at λ = 1 and converged
in two Newton calls (section 3). The node set has to follow M, as notes/LOW_D.md already found going from M = 48 to 64;
here the decisive quantity is u₀ against the horizon series' radius, which shrinks as the top harmonics fill in. The
deflated step with the junk directions frozen (`driver.deflated_newton(junk_only=True, jac="f64")`, now usable with the
mixed step and block storage) was started on the 13-node set and stopped unfinished once the node set was found to be
the cause.

`driver.renode`'s default Taylor step (0.004) blows up integrating toward a node at 0.9 at M = 160 (|F| 8×10⁹); with
0.001 the re-noded state has |F| 1.1×10⁻¹⁶ (the f64 evaluation of the centre series at the new first node). The scripts
here pass 0.001; `lowD_dd.py --auto_nodes` still uses the default (a discrepancy for the coordinator).

### 1.5 Plans for the continuation

The plan of a state is lean only if the state is a regular solution at the D of the equations it is planned with. A
state that is not (a predictor, a resampled state, even a converged state rounded to f64: the M = 48 state at D = 3.7
needs 56 steps with its lo parts and 115 without) is not regular at the sonic line x = c, where the p equation is
singular, and its Taylor coefficients there are large. `hp/lowD_highM.py` therefore reuses at each new D the plan of
the last converged double-double state at the same M, computed at that state's own D with the step tolerance times
--plan_margin (10⁻², about 14% more steps), and records, after convergence, how many steps the new solution's own plan
would have (steps_own_w / steps_own_n in the pair records). In the small-M dry runs (M = 48 / 64 / 80, D = 3.7 → 3.6)
this gave 63, 80, 78 and 94 steps where planning from the predictor gave 130–245; the values of Δ did not change.

### 1.6 The series orders (kc = 100, ks = 250) cost little and change nothing

The large-D agent found that a centre-series order of 420 made its double-double Jacobian 3 times slower for
bitwise-identical results. Here the orders are kc = 100 (centre) and ks = 250 (horizon), from the low-D states.
`python3 highm_diag.py orders STATE M --orders=... [--newton]` evaluates a converged state's residual on its own plan
with lower orders (`diag_orders_D3.3_M96.log`, `diag_orders_D3.3_M96_newton.log`; the pilot's D = 3.3, M = 96
state, 15 nodes):

| kc / ks | residual | centre / horizon tail | residual against 100 / 250 | Newton step |
|---|---|---|---|---|
| 100 / 250 | 0.51 s | 4×10⁻⁶⁴ / 2×10⁻⁹⁶ | | 77 s (load 3.2) |
| 80 / 200 | 0.46 s | 2×10⁻⁵¹ / 5×10⁻⁷⁷ | bitwise identical | |
| 60 / 150 | 0.43 s | 1.5×10⁻³⁸ / 6×10⁻⁵⁸ | bitwise identical | 75 s (load 3.6), bitwise identical step |
| 50 / 120 | 0.43 s | 3×10⁻³² / 4×10⁻⁴⁶ | differs by 3.9×10⁻³⁴ | |
| 40 / 100 | 0.38 s | 3×10⁻²⁵ / 6×10⁻³⁹ | differs by 8.8×10⁻²⁸ | |

So at low D the orders are above what the results need (60 / 150 gives the same bits at D = 3.3), but they cost
about 16% of a residual and 3% of a Newton step, whose time is in the Taylor steps; lowering them is not worth the
margin. The margin shrinks toward D = 3: the centre tail at kc = 100 grows from 10⁻¹¹⁰ (D = 3.7, M = 80) to 10⁻⁴⁹
(D = 3.25, M = 128) (section 5), and `--auto_nodes` moves the first node in when it passes --tail_max (10⁻³⁰).

## 2. Verification

All on the cloud machine (2 cores, AVX-512), private builds: main a1973f7 and this branch, both with
`RUSTFLAGS="-C target-cpu=native"` and the release profile of `hp/build.sh`. Logs in `hp/data/lowD_highM/logs/`.

### 2.1 Everything at M ≤ 128 is bit-identical to main

- `cd hp && python3 mixed_check.py ref --compare=REF.npz`, REF written by main's build (`ref --save`): the 17 outputs of
  the default double-double path at D = 3.7, M = 48 (residual, Jacobian, Newton step and pivots, chord, transpose
  solve, mode matrix at λ = 0.3, the frozen-harmonics and inward-matching Jacobians) are bit-identical
  (`ref_mixed_compare.log`).
- `cd hp && python3 highm_check.py ref --compare=data/lowD_highM/REF_highm_main_a1973f7.json` (the hashes written by
  main's build with `ref --save`, `ref_highm_save_main.log`): 24 outputs at each of M = 8, 16, 48, 64, 80, 96 and 128
  (the D = 3.7 state resampled to each M): residual, plan, centre and horizon series, the dense double-double Newton
  step with its pivots, the chord step and transpose solve after it, the dense f64 Jacobian, and `newton_mixed`'s
  step, residual, pivots, chord step and transpose solve. All 168 are bit-identical (`ref_highm_compare.log`). The
  outputs are compared as SHA-256 hashes of their float64 bytes, so the M = 128 Jacobians (0.4–0.8 GB) are not stored.

### 2.2 Rust tests

`cargo test --lib` (debug profile, `cargo_test_debug.log`): 5 pass, the 2 benches are ignored. The new
`block::tests::block_lu_matches_dense` builds random systems with the multiple-shooting structure (near-identity
propagators, outward and inward segments, a Δ column and a phase row; n = 101 to 1041) and compares the block LU's
solves (plain and transposed) with the double-double LU of the same f64 matrix, next to the dense f64 LU's error
(`cargo_test_block.log`):

| n (groups, chain) | block LU error | dense f64 LU error | pivot control | link control |
|---|---|---|---|---|
| 101 (10/20, 4) | 1.3×10⁻¹⁵ / 1.7×10⁻¹⁵ | 4.5×10⁻¹⁵ / 4.2×10⁻¹⁵ | 1.1×10⁻⁷ / 4.4×10⁻⁸ | 0.32 / 0.16 |
| 225 (16/32, 6) | 5.9×10⁻¹⁵ / 6.5×10⁻¹⁵ | 3.4×10⁻¹⁵ / 5.9×10⁻¹⁵ | 2.8×10⁻⁷ / 1.7×10⁻¹⁰ | 0.21 / 0.049 |
| 1041 (40/80, 12) | 1.4×10⁻¹³ / 1.1×10⁻¹³ | 1.9×10⁻¹⁴ / 1.2×10⁻¹⁴ | 2.5×10⁻⁹ / 1.4×10⁻⁹ | 1.7 / 0.91 |
| 673 (24/48, 13, inward from 8) | 5.3×10⁻¹⁵ / 3.5×10⁻¹⁵ | 3.9×10⁻¹⁵ / 5.0×10⁻¹⁵ | 4.5×10⁻⁷ / 1.1×10⁻⁷ | 0.65 / 0.41 |

(relative to the solution's max, solve / transposed solve). Pass: the block error at most 100 × the dense f64 error +
10⁻¹⁵; both controls (one pivot scaled by 1 + 10⁻⁶; the Δ copies untied) must fail that and do.
`block_solve_many_is_solve` checks that several right-hand sides give each row bitwise as single solves.

### 2.3 Block storage against the dense path (M ≤ 128)

`cd hp && python3 highm_check.py block --Ms=16,48 --variants=f64x4,f64x1,dd4` and `--Ms=80,128` (f64x4)
(`block_check_small.log`, `block_check_large.log`, JSON next to them): `newton_mixed` with block=True against
block=False at the D = 3.7 state resampled to each M, and at a perturbed state (Δ + 10⁻⁶, fields + 10⁻⁸). The residuals
are bit-identical (the same code). The step, the sensitivities ∂Δ/∂F (`lu_solve_t`) and a chord step after it are
compared relative to their max, next to the floor of the dense f64 LU itself (the same right-hand side solved with the
dense double-double LU of the same f64 Jacobian). Pass: every difference ≤ max(100 × floor, 10⁻¹²).

| M (N) | variants | step | ∂Δ/∂F | chord | floor (step, ∂Δ/∂F) | LU, block / dense |
|---|---|---|---|---|---|---|
| 16 (897) | f64x4, f64x1, dd4 | 4.6×10⁻¹⁵–1.5×10⁻¹⁴ | 1.6–4.9×10⁻¹⁵ | 7×10⁻¹⁵–1.8×10⁻¹⁴ | 2–10×10⁻¹⁴, 2–4×10⁻¹⁴ | 1.1 / 12 MB |
| 48 (2689) | f64x4, f64x1, dd4 | 4.1–8.2×10⁻¹⁴ | 1.9–3.7×10⁻¹⁴ | 5.1–7.9×10⁻¹⁴ | 3–7×10⁻¹⁴, 2–6×10⁻¹⁴ | 9.6 / 111 MB |
| 80 (4481) | f64x4 | 5.4×10⁻¹⁴, 1.2×10⁻¹³ | 1.1×10⁻¹³, 4.0×10⁻¹³ | 3.8×10⁻¹⁴, 4.1×10⁻¹³ | 4.8×10⁻¹⁴–1.1×10⁻¹³, 0.9–2.7×10⁻¹³ | 26 / 307 MB |
| 128 (7169) | f64x4 | 4.1×10⁻¹³, 1.2×10⁻¹¹ | 5.8×10⁻¹³, 1.6×10⁻¹¹ | 3.0–3.3×10⁻¹² | 2.8×10⁻¹³–7.7×10⁻¹², 1–12×10⁻¹² | 67 / 785 MB |

All pass, and the block path's steps agree with the dense path's as closely as the dense f64 LU agrees with an exact
solve of the same matrix. The block LU takes 8–12 times less memory and about the same time.

### 2.4 Controls

`python3 highm_check.py controls` (`block_controls.log`): at M = 48, one pivot of the middle step scaled by 1 + 10⁻⁶
changes the step by 4.8×10⁻⁸–1.5×10⁻⁷ (the limit is 4×10⁻¹²), and the Δ copies untied (each link row replaced by
δ_s = 0) by 0.21–0.44 and the sensitivities by 6.4×10²: both fire. The Rust test has the same two controls (2.2).

### 2.5 Convergence to the same solution

`python3 highm_check.py converge --M=80` (`converge_M80.log`): `driver.newton_solve(jac="f64")` from the D = 3.7 state
with Δ + 10⁻⁶ and fields + 10⁻⁸ (seed 1), with the dense and with the block path, 7 Newton calls each: Δ agrees to
1.3×10⁻³⁰ and max |z| to 5.0×10⁻²⁸ (relative), against 1.1×10⁻²⁷ between two dense solves from different starts (the
control); pass (≤ max(10⁻²⁷, 10 × the control)).

## 3. D = 3.7 from M = 80 to 256

From `hp/data/lowD_states/lowDv_D3.7000_M80.npz` (13 nodes 0.005…0.8, kc 100, ks 250, Taylor tolerance 10⁻³⁰,
hmax 0.05), each M lifted from the one below in two passes (`highm_check.py lift`; `stage1.sh`, `stage1_n15.sh`,
`pilot.sh`); f64-Jacobian Newton to |F| ≤ 10⁻²⁸ (2.5×10⁻³⁰ to 3.4×10⁻²⁹ reached). On the 15 nodes 0.0025…0.9 (section
1.4) the 80 and 96 states are the M = 80 state re-noded and lifted, the 128 and 160 states the 13-node ones re-noded.
`python3 lowD_highM_report.py --stage1`:

| M | nodes | Δ | change from the M before | Taylor steps (pass 1 → 2) | tails (centre, horizon) |
|---|---|---|---|---|---|
| 80 | 15 | 3.465200483544031475184929 | | 102 → 97 | 6×10⁻¹¹⁵, 9×10⁻¹⁴⁵ |
| 96 | 15 | 3.465200482305272998798531 | −1.24×10⁻⁹ | 395 → 123 | 2×10⁻¹¹¹, 3×10⁻¹³⁶ |
| 128 | 15 | 3.465200482271642183274714 | −3.36×10⁻¹¹ | 162 → 166 | 5×10⁻¹⁰⁰, 2×10⁻¹²³ |
| 160 | 15 | 3.465200482271638953641 | −3.23×10⁻¹⁵ | 203 → 256 | 1×10⁻⁸⁹, 5×10⁻¹¹⁵ |
| 192 | 15 | 3.465200482271638952016727 | −1.62×10⁻¹⁸ | 593 → 252 | 3×10⁻⁶⁶, 2×10⁻¹⁰⁸ |
| 256 | 15 | 3.465200482271638952013494 | −3.23×10⁻²¹ | 768 → 377 | 8×10⁻⁷⁰, 1×10⁻⁹⁹ |
| 128 | 13 | 3.465200482271642183274714 | | 366 → 191 | 1×10⁻⁶⁹, 9×10⁻⁴⁹ |
| 160 | 13 | 3.465200482271638953641 | −3.23×10⁻¹⁵ | 450 → 279 | 2×10⁻⁶⁰, 2×10⁻⁴⁰ |

- **The M differences shrink fast but not at one rate:** −1.24×10⁻⁹ (80 → 96, 16 modes), −3.36×10⁻¹¹, −3.23×10⁻¹⁵,
  −1.62×10⁻¹⁸ (32 modes each) and −3.23×10⁻²¹ (192 → 256, 64 modes); successive ratios 0.027, 9.6×10⁻⁵, 5.0×10⁻⁴ and
  2.0×10⁻³. So Δ(3.7) is converged in M to about 10⁻¹⁸ at M = 192, with the M = 256 value taken as Δ(3.7) =
  3.4652004822716389520 and the last difference as its error estimate (an estimator, not a bound; the last change is at
  the level at which a change of the Taylor plan moves Δ, 10⁻²⁴–7×10⁻²², below). The local machine's M = 96 value,
  3.4652004823053, agrees with the M = 96 here to all its digits (3.4652004823052730), and its M 80 → 96 difference,
  −1.2×10⁻⁹, with −1.24×10⁻⁹.
- **The node sets agree:** 13 against 15 nodes, 6.7×10⁻³¹ at M = 128 and 4.1×10⁻³⁰ at M = 160; the 15-node M = 80
  differs from the original 13-node M = 80 state by −5.4×10⁻³⁰.
- **The plans:** pass 1 runs on the resampled start's own plan (3–4 times the steps of the converged solution's),
  pass 2 on the plan of the pass-1 solution. Changing the plan moves Δ by 10⁻²⁴ (M = 128, 366 → 191 steps) to
  7×10⁻²² (M = 160, 450 → 279): the first Newton step of pass 2 corrects Δ by −1.5×10⁻²⁴ and +6.6×10⁻²² (logs).
- **The largest sensitivity |∂Δ/∂F|** (from the f64 LU) is 0.7–2.3 from M = 80 to 160 and 4.8×10² at M = 192, where
  the weakest directions are as weak as the f64 Jacobian's rounding (section 1.4): Δ is still fixed by |F| ≈ 10⁻²⁹ to
  about 5×10⁻²⁷.

## 4. Time and memory

**Load.** The cloud machine has 2 cores. During this work several other agents ran on it (load average 2–13); every
time below is wall time on 2 threads with the load average at the time recorded next to it, and times at load L > 2
are inflated by roughly L/2. They are measurements of this run, not of the kernel alone.

**One Newton step** (`newton_mixed`: double-double residual, f64 Jacobian, LU, solve) at converged D = 3.7 states
(`python3 lowD_highM_report.py --stage1`; dense storage at M ≤ 128, block above):

| M | nodes | Taylor steps | step | Jacobian | of which τ-derivative | LU | residual | LU MB | peak RSS MB | load |
|---|---|---|---|---|---|---|---|---|---|---|
| 128 | 13 | 191 | 76 s | | | (dense) | 0.5 s | 785 (dense) | 987 | 3.0 |
| 160 | 13 | 279 | 100 s | 99 s | 31 s (31%) | 0.46 s | 0.6 s | 105 | 435 | 2.3 |
| 160 | 15 | 256 | 350 s | 347 s | 143 s (41%) | 1.2 s | 1.4 s | 121 | 542 | 4.8 |
| 192 | 15 | 252 | 984 s | 973 s | 231 s (24%) | 3.3 s | 4.9 s | 173 | 721 | 13.2 |
| 256 | 15 | 377 | 817 s | 812 s | 467 s (57%) | 2.0 s | 2.1 s | 308 | 1080 | 2.2* |

The τ-derivative's share is the Jacobian's time minus the same Jacobian built without it (`jac_mutate=1`). A profile at
M = 192 on a 500-step plan (load about 4) gave 561 s for the Jacobian, 46% of it the τ-derivative, 1.1 s for the
LU, 2.5 s for the residual and 535 MB peak RSS (`highm_check.py profile`; before the plans were made lean).

**Memory.** Block storage holds the factors in 105–121 MB at M = 160 against 1.3 GB for the dense f64 matrix (and
2.6 GB for a dense double-double one); the peak RSS of a whole lift stays under 0.7 GB from M = 80 to 192. The
largest single items at large M are the ks + 1 double-double horizon LUs (0.26 GB at M = 256, 0.6 GB at M = 384),
built once per residual and once per Jacobian.

**Where the time goes, and the τ-derivative.** The Jacobian is 98–99% of a Newton step at M ≥ 160 (the LU about 0.5%,
the residual 0.4–0.6%). Within it the dense M × M τ-derivative (`DMat::apply`) is 24–46% at M = 160–192; the rest is the
Taylor recursions' Cauchy sums and field arithmetic, whose coefficient arrays (12 fields × 38 orders × M points × 5
lanes for f64x4) no longer fit the 2 MB L2 cache above M ≈ 128. A real-FFT or DCT derivative, O(M log M), would remove
at most that 24–46%: a step 1.3–1.85 times faster even if the derivative were free, about 1.2–1.5 times with a realistic
FFT. It was not done: it needs a new kernel build (35 minutes here under load, with the container restarting every 30–60
minutes during this work), and the measurements say the larger costs are elsewhere: the Taylor plans (section 1.3, 2–4
times), the Cauchy sums' memory traffic, and the number of Taylor steps, which grows faster than M (converged plans: 56,
72, 86 steps at M = 48, 64, 80; 191 at 128; 252–279 at 160–192).

**At M = 256 that changes:** the τ-derivative is 57% of the Jacobian (467 of 812 s; the dense M × M apply grows like
M² per field and Taylor order, the rest like M), so at M = 256 a free derivative would make a step 2.3 times faster and
a realistic FFT about 1.7 times, more at M = 384–512. For the continuation below D = 3.05 (section 6) an FFT or DCT
derivative is the first optimization I would make; it is not in this branch. (*At M = 256 a kernel build ran at lower
priority, nice 15, during the timed step; the load average was 2.2.)

**The Jacobian's time since #523.** The Jacobian column above was read from `Solver.lu_info`'s fill, which on these
builds formed the block columns. Since #523 multishoot forms every block's columns before the staircase LU, and the
fill, `lu_info`'s and `Solver.step_timing`'s second entry, only copies them. So the columns' time is in no entry. In the
low-D records of raw `I997-dh610/m256.jsonl` (M 256) and `I945-win2/leg/leg_points.jsonl` (M 384) that entry
(`t_jac_its`) is 0.0–0.2 s, in Newton iterations (`t_its`) of 260–273 s and 7137–9737 s. `driver.newton_step`
(`t_jac`), `highm_check.py` and `highm_check512.py` now read the Jacobian as the call's wall time less the residual,
factorization and solve, and `hp/step_timing_check.py` checks that reading (#1040).

The check's first form carried the Jacobian's seconds from the dense calls to the block calls at each call's ratio of
wall to CPU seconds. It failed on a loaded dh610 and on a quiet win2 (raw `I1040-dh610/`, `I1040-win2/`), and on macm3
(raw `I1040-macm3/`). Its premise was wrong: the same work's CPU seconds move with its wall time, by 60% over three
dense calls on win2 and by 18% over a run of 20 on macm3, a fanless laptop that slows under sustained load, where each
call's ratio of CPU to wall seconds stayed fixed. The carry was also biased by the two storages' mean parallelism, by
-4% to -5% on macm3 and -13% on win2. The check now compares each block call with the dense call next to it, in wall
seconds, and judges by its 5% bar only where two neighbouring calls of the same work differ by at most the bar. On macm3
the block call's wall less its entries then matches the dense call's Jacobian entry within 0.5% in the median over the
pairs (four runs at 4 threads), and its controls fire, `--mutate=tau` among them, which takes the τ derivative, about
22% of the columns at M 80, out of the block calls. A Newton call also frees the LU it replaces after its timers stop,
outside every entry, so `newton_step`'s `t_jac` holds that release. On macOS it takes microseconds. On win2 and dh610
the dense calls that freed a dense LU left 0.0475 s and 0.0098 s outside their entries, against 0.0018–0.0078 s for the
others; whether that is the release is untested there (check 7).

## 5. The pilot toward D = 3

### 5.1 How it runs

`hp/lowD_highM.py` (its docstring has the rules in full), started by `hp/data/lowD_highM/pilot.sh` under `nice -n 10`
on 2 threads; log `hp/data/lowD_highM/logs/pilot.log`, one record per pair in `pilot.jsonl`, one per solve in
`pilot_points.jsonl`, the continuation state in `pilot.jsonl.progress.json`; states `hp/data/lowD_states/lowDhm_*`
(15 nodes) and `lowDhm_x<first>-<last>_*` (after node changes). It resumes from the last converged point and from the
Newton checkpoints of an interrupted solve. It was resumed nine times: once after a container restart, once after a
crash on a bug in the re-noding (fixed), and seven times after I stopped it by hand, to stop a solve that was going
astray or to load a rule added on the way (5.4). The 10-hour budget counts the pilot's running time across restarts.
`python3 lowD_highM_report.py` prints the tables of this section.

- **Start:** D = 3.7 at M = 80 / 96 on the 15 nodes 0.0025, 0.005, 0.01, …, 0.8, 0.9 (section 1.4), the smallest pair
  that resolves D = 3.7 (80 → 96 is −1.24×10⁻⁹). A first attempt at 128 / 160 went astray in the weak directions
  from the first, constant predictor (`logs/pilot_attempt1_M128.log`).
- **Each D** (steps of 0.05, halved on failure): the working M_w and the next M_n, and after the first move up the
  previous working M as a helper M_c. The value is Δ(M_n), its error estimate |Δ(M_n) − Δ(M_w)| (an estimator from
  the next resolution, not a bound). f64-Jacobian Newton (`newton_mixed`, block storage above M = 128) to
  |F| ≤ 10⁻²⁸.
- **Starts:** the cubic predictor through the last four points at the same M gets worse as D falls (|F| 0.02–0.03 at
  D = 3.65–3.4, 0.15–0.7 at 3.25–3.15; its first Newton step is |dz| ≈ 3–30), and at M = 128 a predictor start went
  astray. So each resolution starts from the solution one rung below resampled (helper → M_w → M_n), with |F|
  10⁻⁴–10⁻⁶, and only the helper starts from its predictor. A failed helper fails the point (the step is halved).
- **Moving up:** when |Δ(M_n) − Δ(M_w)| > 10⁻⁸, or when a log-linear fit of the last three differences projects it
  above 10⁻⁸ two points ahead while it is already above 10⁻⁸ / 20; the new M_n is solved at that D in two passes
  (section 1.3).
- **Plans:** reused from the last converged state at the same M (section 1.5); a start that does not fit the reused
  plan (|F| not finite or above 10⁻³ on it) is solved in two passes, pass 1 on its own plan.
- **Nodes:** besides `--auto_nodes` (a solution's series tail above 10⁻³⁰), the node set changes when a series tail
  of the next point's M_n start (the M_w solution resampled to M_n) passes 10⁻²⁰ (5.4); every resolution is then
  re-noded and re-solved at that D, and the three earlier states per resolution re-noded for the predictors.
- **Giving up early:** a solve stops after two steps in a row with line-search factors ≤ 1/8 (`lowD_dd.solve_point`,
  optional `stop_lam`; off by default there). It also fails after three accepted steps that together do not halve
  max |F| (`lowD_highM.py --stall 3 --stall_factor 0.5`, `driver.newton_solve`'s `stall`, #925). Otherwise the line
  search's 1e-4·λ decrease test lets such a solve run to `--it_max` (D 3.04315, M 320, #343). Replayed on 379 stored
  solves, the rule fails one that converged within 14 steps (D 3.425, M 96, T39-win), at the cost of one halved step.
  `hp/test_stall.py` is its check.

### 5.2 The points

`python3 lowD_highM_report.py` (one line per recorded pair; "moved up" and "re-noded" are the same D solved again at
the new resolutions or nodes; Newton calls are those of the recorded solves, pass 2 for two-pass solves):

| D | M_c / M_w / M_n | Δ at M_n | M_w → M_n (error estimate) | M_c → M_w | \|F\| (M_n) | Newton calls (c + w + n) | nodes (first) | tails at M_n (centre, horizon) | formula − Δ | |
|---|---|---|---|---|---|---|---|---|---|---|
| 3.65 | – / 80 / 96 | 3.4607286363035200 | −3.34×10⁻⁹ |  | 4.7×10⁻³⁰ | 8 + 5 | 15 (0.0025) | 4×10⁻¹⁰⁷, 1×10⁻¹³² | −4.7×10⁻⁶ |  |
| 3.6 | – / 80 / 96 | 3.4527209746292183 | −4.30×10⁻⁹ |  | 3.4×10⁻³⁰ | 6 + 5 | 15 (0.0025) | 2×10⁻¹⁰³, 2×10⁻¹²⁹ | −4.7×10⁻⁶ |  |
| 3.55 | – / 80 / 96 | 3.4404023464863086 | −2.51×10⁻⁹ |  | 6.4×10⁻³⁰ | 6 + 3 | 15 (0.0025) | 4×10⁻⁹⁹, 2×10⁻¹²⁷ | −2.0×10⁻⁶ |  |
| 3.5 | – / 80 / 96 | 3.4227909343166796 | −1.27×10⁻⁸ |  | 8.5×10⁻³¹ | 6 + 5 | 15 (0.0025) | 5×10⁻⁹⁴, 3×10⁻¹²⁶ | +2.4×10⁻⁶ |  |
| 3.5 | – / 96 / 128 | 3.4227909330890940 | −1.23×10⁻⁹ |  | 2.4×10⁻²⁹ | 5 + 1 | 15 (0.0025) | 2×10⁻⁸⁶, 2×10⁻¹¹⁰ | +2.4×10⁻⁶ | moved up |
| 3.45 | 80 / 96 / 128 | 3.3986246505411713 | −1.45×10⁻⁹ | −6.65×10⁻⁸ | 7.6×10⁻³⁰ | 6 + 6 + 5 | 15 (0.0025) | 6×10⁻⁸¹, 2×10⁻¹⁰⁷ | +6.0×10⁻⁶ |  |
| 3.4 | 80 / 96 / 128 | 3.3662517880572863 | −2.07×10⁻⁹ | −1.28×10⁻⁷ | 2.3×10⁻²⁹ | 6 + 6 + 5 | 15 (0.0025) | 4×10⁻⁷⁶, 2×10⁻¹⁰⁰ | +6.5×10⁻⁶ |  |
| 3.35 | 80 / 96 / 128 | 3.3234620708043178 | −2.09×10⁻⁸ | −8.60×10⁻⁸ | 4.8×10⁻²⁹ | 6 + 7 + 5 | 15 (0.0025) | 6×10⁻⁷⁰, 3×10⁻⁹⁷ | +2.8×10⁻⁶ |  |
| 3.35 | – / 128 / 160 | 3.3234620707309534 | −7.34×10⁻¹¹ |  | 1.9×10⁻²⁹ | 5 + 1 | 15 (0.0025) | 1×10⁻⁶⁰, 8×10⁻⁸⁷ | +2.8×10⁻⁶ | moved up |
| 3.3 | 96 / 128 / 160 | 3.2672125673881937 | −1.86×10⁻¹⁰ | −4.40×10⁻⁸ | 8.6×10⁻²⁹ | 7 + 6 + 6 | 15 (0.0025) | 3×10⁻⁵⁴, 2×10⁻⁷⁸ | −3.5×10⁻⁶ |  |
| 3.3 | – / 128 / 160 | 3.2672125673881937 | −1.86×10⁻¹⁰ |  | 2.7×10⁻²⁹ | 2 + 2 | 16 (0.00125) | 8×10⁻⁸⁷, 2×10⁻⁷⁸ | −3.5×10⁻⁶ | re-noded |
| 3.25 | 96 / 128 / 160 | 3.1931538137859671 | −9.80×10⁻¹⁰ | −6.16×10⁻⁸ | 1.4×10⁻²⁹ | 7 + 3 + 1 | 16 (0.00125) | 4×10⁻⁷⁸, 1×10⁻⁷⁰ | −7.6×10⁻⁶ |  |
| 3.25 | – / 160 / 192 | 3.1931538137723118 | −1.37×10⁻¹¹ |  | 7.8×10⁻²⁹ | 1 + 1 | 16 (0.00125) | 3×10⁻⁷², 5×10⁻⁶⁶ | −7.6×10⁻⁶ | moved up |
| 3.2 | 128 / 160 / 192 | 3.0947374327019413 | −2.42×10⁻¹¹ | −6.31×10⁻⁹ | 7.6×10⁻²⁹ | 8 + 3 + 1 | 16 (0.00125) | 1×10⁻⁶³, 4×10⁻⁴⁸ | −4.9×10⁻⁶ |  |
| 3.2 | – / 160 / 192 | 3.0947374327019413 | −2.42×10⁻¹¹ |  | 7.0×10⁻²⁹ | 4 + 2 | 17 (0.000625) | 1×10⁻⁷⁹, 4×10⁻⁴⁸ | −4.9×10⁻⁶ | re-noded |
| 3.175 | 128 / 160 / 192 | 3.0333229496324002 | −3.30×10⁻¹⁰ | −6.38×10⁻⁹ | 3.1×10⁻²⁹ | 6 + 3 + 5 | 17 (0.000625) | 3×10⁻⁸⁷, 3×10⁻³⁶ | −1.3×10⁻⁶ |  |
| 3.15 | 128 / 160 / 192 | 2.9613196424652687 | −1.22×10⁻⁹ | −4.41×10⁻⁸ | 9.4×10⁻³⁰ | 8 + 3 + 5 | 17 (0.000625) | 1×10⁻⁷⁴, 1×10⁻²³ | +1.8×10⁻⁶ |  |
| 3.15 | – / 192 / 256 | 2.9613196424560031 | −9.27×10⁻¹² |  | 2.1×10⁻²⁸ | 5 + 1 | 17 (0.000625) | 4×10⁻⁵⁹, 2×10⁻¹⁷ | +1.8×10⁻⁶ | moved up |

So the pilot reached **D = 3.15: Δ = 2.9613196424560031 (M = 256), error estimate 9.3×10⁻¹² (the change from
M = 192)**, with Δ = 2.9613196424652687 at M = 192 (1.2×10⁻⁹ from M = 160). Every point from D = 3.65 down has an
error estimate below 10⁻⁸ at its larger M; the largest is 2.1×10⁻⁸ at D = 3.35 before the move up there
(7.3×10⁻¹¹ after it).

### 5.3 The M each D needed

The smallest M whose change of Δ to the next resolution is below 10⁻⁸ (all the resolutions solved at each D, helper
included; `python3 lowD_highM_report.py`, last table):

| D | M solved | changes of Δ between them | M needed for 10⁻⁸ |
|---|---|---|---|
| 3.7 | 80, 96, 128, 160, 192 | −1.24×10⁻⁹, −3.4×10⁻¹¹, −3.2×10⁻¹⁵, −1.6×10⁻¹⁸ | 80 |
| 3.65–3.55 | 80, 96 | −3.3×10⁻⁹, −4.3×10⁻⁹, −2.5×10⁻⁹ | 80 |
| 3.5 | 80, 96, 128 | −1.27×10⁻⁸, −1.2×10⁻⁹ | 96 |
| 3.45 | 80, 96, 128 | −6.6×10⁻⁸, −1.4×10⁻⁹ | 96 |
| 3.4 | 80, 96, 128 | −1.3×10⁻⁷, −2.1×10⁻⁹ | 96 |
| 3.35 | 80, 96, 128, 160 | −8.6×10⁻⁸, −2.1×10⁻⁸, −7.3×10⁻¹¹ | 128 |
| 3.3 | 96, 128, 160 | −4.4×10⁻⁸, −1.9×10⁻¹⁰ | 128 |
| 3.25 | 96, 128, 160, 192 | −6.2×10⁻⁸, −9.8×10⁻¹⁰, −1.4×10⁻¹¹ | 128 |
| 3.2 | 128, 160, 192 | −6.3×10⁻⁹, −2.4×10⁻¹¹ | 128 |
| 3.175 | 128, 160, 192 | −6.4×10⁻⁹, −3.3×10⁻¹⁰ | 128 |
| 3.15 | 128, 160, 192, 256 | −4.4×10⁻⁸, −1.2×10⁻⁹, −9.3×10⁻¹² | 160 |

The changes do not grow smoothly with D: 128 → 160 is −6.3×10⁻⁹ at D = 3.2, −6.4×10⁻⁹ at 3.175 and −4.4×10⁻⁸ at 3.15,
and at a fixed D the successive changes fall by factors of 19 to 290 from one rung to the next. At D = 3.7, M = 192 (and
the 256 of section 3) are far more than Δ needs, which is where the weak directions of section 1.4 came from. The pilot
raised M when the difference passed 10⁻⁸ (D = 3.5, 3.35) or neared it with a projection above it (3.25, 3.15; 5.4),
and used M = 256 only at D = 3.15, as M_n above the working 192.

### 5.4 What changed on the way down

- **Moving up: D = 3.5, 3.35, 3.25, 3.15.** 80 → 96 reached −1.27×10⁻⁸ at D = 3.5 and 96 → 128 −2.09×10⁻⁸ at 3.35; at
  3.25 128 → 160 was −9.8×10⁻¹⁰, but the last three differences (−7.3×10⁻¹¹, −1.9×10⁻¹⁰, −9.8×10⁻¹⁰) projected
  2.7×10⁻⁸ at 3.15, and the move up to 160 / 192 came then (128 → 160 was −4.4×10⁻⁸ at 3.15: the projection was right
  that 128 would not last). At D = 3.175 the fit of −1.4×10⁻¹¹, −2.4×10⁻¹¹, −3.3×10⁻¹⁰ (160 → 192) projected 1.1×10⁻⁵
  and moved up to 192 / 256 while the difference was 3.3×10⁻¹⁰; I stopped that (raise M only when the difference
  demands it) and added the condition that the difference be above 10⁻⁸ / 20 already (it was 9.8×10⁻¹⁰ at D = 3.25,
  so that move up stands). At D = 3.15 160 → 192 was −1.2×10⁻⁹ and the projection (3.8×10⁻⁶ at 3.05) moved up to
  192 / 256 under the amended rule; by the model of section 6 the working M has to be 192 by D = 3.1.
- **D = 3.25: the centre series of the lifted start, and the first node.** The M = 128 solution at D = 3.25,
  resampled to M = 160, had |F| = 3.5×10⁻³, all in the centre block (the next blocks 10⁻⁵): its centre series, summed
  at the first node x₀ = 0.0025, had a tail of 10⁻² (`highm_diag.py start`), against 1.2×10⁻⁴⁹ for the M = 128
  solution itself and 3.8×10⁻⁸ for the same lift at D = 3.3, where |F| was 7.6×10⁻⁶. Newton from it went astray in the
  weak directions twice: on the reused 257-step plan (line-search factors 1/4, 1/128, 1/16, Δ moving 10⁻⁵ away from the
  M = 128 value) and, after the two-pass rule was added, on the start's own 629-step plan (1/4, 1/2), whose |F| was
  the same 3.5×10⁻³: the residual was not Taylor error. Both runs were stopped by hand
  (`lowDhm_D3.2500_M160_ckpt_astray.npz`, `lowDhm_p1_D3.2500_M160_ckpt_astray.npz`, not committed). With a new first
  node at 0.00125 the same start has centre tail 3×10⁻³² and |F| = 1.9×10⁻⁵
  (`logs/diag_start_D3.25_M160_x0.00125.log`), and the pilot, resumed with that node change at D = 3.3, solved
  D = 3.25 at 128 and 160 from lifted starts in 3 Newton calls each. The rule now in the driver (a lifted start's
  tail above 10⁻²⁰) would have fired at D = 3.3; at D = 3.2 it fired by itself (tail 2.7×10⁻¹⁵ for the M = 160
  solution resampled to 192; first node 0.00125 → 0.000625). So the centre series of a resampled state converges far
  worse than the solution's, and more so as D falls (why was not established; section 1.4 found the same for the
  horizon series at D = 3.7, M = 192). The node set agrees with the old one to 3×10⁻³² (M = 96), 3×10⁻³¹ (128) and
  1.1×10⁻³⁰ (160) in Δ at D = 3.3.
- **The local machine's M 80 → 96 lifts** that "do not converge" below D = 3.45 (|F| 0.1 at D = 3.40 and 4×10⁴ at
  3.35 after resampling, comms.txt 2026-10-22 19:01) are, I think, the same effect on its 13 nodes with x₀ = 0.005:
  here, on x₀ = 0.0025, the M 80 → 96 lift at D = 3.40 started at |F| 1.5×10⁻⁴ and converged in 6 calls. At 3.35 it
  gave NaN on the reused plan and the predictor was used instead. The M = 80 solutions themselves agree with the local
  machine's to the 13 digits quoted (5.5); M = 80 does not resolve D ≤ 3.45 to 10⁻⁸ in Δ (80 → 96 = −6.6×10⁻⁸ at 3.45),
  as it says.
- **The horizon node.** The horizon series' radius in u = 1 − x shrinks as D falls: 0.29 at D = 3.7, 0.195 at 3.3 and
  0.155 at 3.2 (M = 160, all τ-harmonics alike; `logs/diag_radius_D3.3_D3.2_M160.log`), so with u₀ = 0.1 (last node 0.9)
  the solutions' horizon tails grew from 10⁻¹³² (D = 3.65) to 4×10⁻⁴⁸ (3.2), 3×10⁻³⁶ (3.175) and 10⁻²³ (3.15, M = 192;
  2×10⁻¹⁷ at M = 256). Extrapolated, the radius reaches u₀ near D = 3.05. These tails are truncation errors of the
  discrete problem, not of Δ beyond 10⁻¹⁷ (the sensitivities |∂Δ/∂F| are ≤ 0.7), but they say the last node has to move
  before D = 3.1. `lowD_dd.py`'s rule adds a node 0.1 further out only while the last is below 0.85; the pilot now adds
  one halfway to the horizon (0.95, then 0.975) when a solution's horizon tail passes 10⁻³⁰ or a lifted start's 10⁻²⁰
  (restart by hand at 06:26 to load it). It did not fire before D = 3.15, where the M = 256 tail asked for it and the
  budget (5.6) skipped it.
- **Two passes.** From D = 3.25 the reused plans mostly no longer fit the lifted starts (|F| not finite on them; the
  M = 192 lifts at D = 3.175 and 3.15 still fitted), so most solves at M_w and every move up were two-pass: pass 1 on
  the start's own plan (550–970 steps, 1.7–3.4 times the converged solution's 190–560), pass 2 on the pass-1 state's own
  plan. This roughly doubles the time of a solve.
- **Series orders** (kc = 100, ks = 250, section 1.6): the solutions' centre tails stayed below 10⁻⁴⁹ (10⁻⁶³ after
  the node changes); the horizon tails are the ones that grow (above).
- **D = 3.15 at the first try: the helper's predictor too far off.** The helper (M = 128) started from its cubic
  predictor with |F| = 0.74 on its own 698-step plan, and Newton went astray (|dz| 1.7×10³, 9×10², 6×10²; line-search
  factors 1/8, 1/8, 1/64; Δ at 2.923 against the formula's 2.961). Stopped by hand; the driver now gives up after two
  such steps and fails the point when the helper fails, and the step was halved: D = 3.175 from |F| = 0.22 converged
  in 6 calls, and then D = 3.15 from |F| = 0.15. The checkpoint is kept as
  `lowDhm_x0.000625-0.9_D3.1500_M128_ckpt_failed.npz` (not committed).
- **The residual floor at M = 256.** Pass 2 of the M = 256 solve at D = 3.15 stalled at |F| = 4.2×10⁻²⁸ and
  2.5×10⁻²⁸ (Δ changing by 10⁻³⁰, each call 12–20 minutes under load 4 from other agents), so its last call ran with
  --tol 5×10⁻²⁸ (|F| = 2.1×10⁻²⁸ recorded; every other solve of the pilot is at ≤ 10⁻²⁸). The |F| reached rises with
  M and the Taylor steps: ≤ 5×10⁻²⁹ at M ≤ 128, ≤ 9×10⁻²⁹ at 160–192, 2×10⁻²⁸ at 256.
- **A crash on a bug** in the new re-noding of the predictor states (they kept the old plan, one segment short; at
  D = 3.2, the second node change); fixed, resumed from the saved stage.

### 5.5 Against the local machine and the formula

- **The local machine** (comms.txt; 13 nodes 0.005…0.8 there, 15–17 nodes here): its M 80 → 96 changes of Δ,
  −1.2×10⁻⁹ (D = 3.70), −3.3×10⁻⁹ (3.65), −4.3×10⁻⁹ (3.60), −2.5×10⁻⁹ (3.55), −1.27×10⁻⁸ (3.50) and −6.6×10⁻⁸ (3.45),
  are −1.24×10⁻⁹, −3.34×10⁻⁹, −4.30×10⁻⁹, −2.51×10⁻⁹, −1.27×10⁻⁸ and −6.65×10⁻⁸ here. Its values agree to all the
  digits it quotes: M = 96 at D = 3.7 (3.4652004823053) and 3.55 (3.4404023464863), M = 80 at 3.40 (3.3662519179569)
  and 3.35 (3.3234621776975), within 3×10⁻¹⁴. Its M = 128 value at D = 3.6, 3.4527209746080, is 2.1×10⁻¹¹ below the
  M = 96 one here, its own M 96 → 128 change there. The node sets do not show at this level (section 3 and 5.4:
  10⁻³⁰).
- **The formula in s = √(D − 3)** (README, fitted to Ecker, Ecker, Grumiller & Jechtl's values, good to about
  10⁻⁵): formula − Δ is −4.7×10⁻⁶ to +6.5×10⁻⁶ over D = 3.65–3.35 and −7.6×10⁻⁶ to +1.8×10⁻⁶ over 3.3–3.15,
  changing sign along D as a fit's error does; the pilot's error estimates (≤ 2.1×10⁻⁸) are far below that, so these
  are the formula's own errors, within its stated accuracy.

### 5.6 Where and why it stopped

**Stop rule: 10 hours of wall time** (`STOP: 10.0 h of wall time used`, recorded in `pilot.jsonl`), after D = 3.15,
at 10.47 h of the pilot's running time. The last point, D = 3.15, had started at 7.50 h and was projected to fit (the
D = 3.175 point took 66 minutes), but a move up is not part of that projection: the move up to M = 256 it decided
took 2.2 hours (pass 1 on a 972-step plan, 20 minutes per Newton call; load 2–4 from other agents), and its last
calls stalled at the residual floor (5.4).
The rules apply between points, so the point was finished; the node change it asked for (the M = 256 horizon tail
2×10⁻¹⁷) was skipped, since the next point (projected at that point's 3 hours) could not end within the budget.

None of the other stop rules came near: the largest M used (256) is not the largest built (384); no point failed
after halving to 0.005 (one step was halved once, to D = 3.175); the projected time of a point stayed below 3 hours.

**Lowest D reached: 3.15, Δ = 2.9613196424560031 at M = 256, error estimate 9.3×10⁻¹²** (the change from M = 192;
an estimator, not a bound).

## 6. Projection: M and time for D = 3.2, 3.1 and 3.05

D = 3.2 was reached (5.2): at M = 128 / 160 / 192 a point took 46–80 minutes of wall time from D = 3.2 to 3.15 on the
2 cores (load 2–4), the move up to M = 256 at D = 3.15 2.2 hours, and the whole pilot from D = 3.7 to 3.15 10.5
hours. `python3 lowD_highM_report.py --project` estimates the rest:

- **Modes.** `hp/lowD_cost.py`'s model (four variants: the decay rate of the τ spectrum linear in D or a power of D − 3,
  the amplitude constant or growing like |F₁|²) against the pilot's 25 checks (each pair and helper difference: did
  K = M − 1 modes suffice for 10⁻⁸ or not). The higher variants need more modes than sufficed at D = 3.25–3.15; the
  lowest variant fits when scaled by 0.95 from D = 3.65 to 3.2 (bounds: above 0.951 and 0.952 from D = 3.5 and 3.35, at
  most 0.953 from 3.2), but D = 3.175, where 128 modes still sufficed, needs 0.889: the M differences do not grow
  smoothly with D (5.3). So K is projected with 0.889–0.952 times the lowest variant.
- **Time.** The points at M = 128 / 160 / 192 (46–80 minutes) scaled by the sum of M³ over the three resolutions, and
  each new M_n the measured move up to M = 256 (2.2 hours) scaled by M³. Not included: node changes (each about 10% of
  a point; the last node has to move before D = 3.1, 5.4), step halvings, and the growth of the Taylor plans toward
  D = 3. So these are lower estimates, for an idle 2-core machine.

| D | modes for 10⁻⁸ (model, 4 variants) | K projected | M_c / M_w / M_n | hours per point | moves up | hours from D = 3.15 |
|---|---|---|---|---|---|---|
| 3.2 | reached | 128 sufficed | 128 / 160 / 192 | 0.8–1.3 (measured) | | |
| 3.1 | 191–286 | 170–181 | 160 / 192 / 256 | 1.6–2.8 | none (256 is in place) | 1.6–2.8 |
| 3.05 | 273–377 | 243–260 | 192 / 256 / 320 or 256 / 320 / 384 | 3.3–10.7 | 320 (4.3 h), 384 (7.4 h) | 9–25 |

So on this machine D = 3.1 is about 2–3 more hours from where the pilot stopped (one point at M = 192 / 256 after
the node change), and D = 3.05 about 9–25 more hours, at M_w = 256–320 and M_n up to 384, the largest size built,
with steps of 0.05 (D = 3.15 already needed a halving, so likely more points). The memory fits: at M = 256 a pilot
process peaked at 0.78 GB (section 4 has the parts and M = 320–384). Below D = 3.05 the next rung, M = 512, is not
built.

## 7. Proposed README text (not applied)

**(a)** In "The double-double solver (`hp/`)", after the bullet "Mixed-precision Newton (opt-in)":

> - **Larger τ grids:** M = 160, 192, 256, 320 and 384 collocation points besides 8–128. Above M = 128 the
>   mixed-precision step builds and factors its f64 Jacobian in block storage (a staircase LU over the
>   multiple-shooting blocks, `hp/src/block.rs`): 8–12 times less memory than the dense matrix (173 MB at M = 192), and
>   the same steps as the dense path to that path's rounding at M ≤ 128, where every other result is unchanged bit for
>   bit. The exact double-double Jacobian, the Levenberg–Marquardt fallback and γ stay at M ≤ 128. At D = 3.7, Δ
>   changes by −3.4×10⁻¹¹, −3.2×10⁻¹⁵ and −1.6×10⁻¹⁸ from M = 96 to 128, 160 and 192
>   ([notes/HIGH_M.md](HIGH_M.md)).

**(b)** In the "Below D = 4" caption, replace "cross the double-double kernel's limit of 128 near D = 3.4, which is
where this computation stops; near D = 3 they run into the hundreds." by:

> pass 128 near D = 3.4 and run into the hundreds near D = 3. The kernel now runs to M = 384: a pilot continuation in
> double-double reached D = 3.15, Δ = 2.96131964246 (the change from M = 192 to 256 is 9×10⁻¹²), where M = 160
> gives Δ to 10⁻⁸; calibrated on it, the model puts D = 3.05 at M = 256–384 and 9–25 more hours on two cores
> ([notes/HIGH_M.md](HIGH_M.md)).

**(c)** In "A formula for 3 < D ≤ 4", replace "and match our own double-double values at D = 3.7–4, which the fit
never saw, to 4×10⁻⁶ and 10⁻⁷" by:

> and match our own double-double values at D = 3.15–4 (Δ; γ at 3.7–4), which the fit never saw, to 8×10⁻⁶ (Δ) and
> 10⁻⁷ (γ)

(the largest |formula − Δ| of the pilot is 7.6×10⁻⁶, at D = 3.25; section 5.5).

## 8. Files

The files as this work added them, at hp before #523 (9e63140). `block.rs` is now multishoot's `jacobian_staircase`.

- Kernel: `hp/src/block.rs` (new: block storage and staircase LU, tests), `hp/src/model.rs` (`jacobian_block`;
  `jacobian_lanes` without the clone), `hp/src/python.rs` (sizes, `Lu`, `newton_mixed(block=...)`, `lu_info`, the
  dense-path limit, the pool's stacks), `hp/src/lib.rs` (one line).
- Python: `hp/python/hpkernel/driver.py` (`DENSE_M_MAX`, the dd4 retry above it, `deflated_newton(jac="f64")`),
  `hp/lowD_dd.py` (checkpointed plans, peak RSS and per-iteration times in the records, optional `stop_lam`).
- Scripts: `hp/highm_check.py` (ref, block, controls, converge, lift, profile), `hp/highm_diag.py` (jac, radius,
  start, orders), `hp/lowD_highM.py` (the pilot), `hp/lowD_highM_report.py` (tables, --stage1, --project).
- Data: `hp/data/lowD_highM/` (the D = 3.7 lifts `lift_D3.7*.jsonl`, the pilot `pilot*.jsonl`, the check JSONs, the
  main build's reference hashes, the run scripts `checks.sh`, `stage1*.sh`, `pilot.sh`, and `logs/`);
  `hp/data/lowD_states/highm*_D3.7000_M*.npz` (D = 3.7, M = 80–256) and `lowDhm*_D*_M*.npz` (the pilot's converged
  states at every resolution, helper included; 0.1–0.4 MB each). Not committed: checkpoints, pass-1 states, failed
  and re-noded predictor states.

## 9. Stage 2: the merge, M = 512, and the pilot from D = 3.15 on

### 9.1 The merge

At the coordinator's request the branch merged origin/main (15fa7ec, the quad-double types; conflict only in the
module list of `hp/src/lib.rs`) and `wip/largeD-mixed` (127d606: `Solver.jvp`, the `horizon_dd` option, the GMRES
correction loop; no conflicts), then added M = 512 (B = 64) to the size list. The build of that tree (0a131fa) is
bit-identical to main at M ≤ 128: `mixed_check.py ref`, extended by the large-D agent with the mixed-precision defaults
and a D = 50.01 state with kfreeze 13, against a reference written by the main build (`ref_mixed_compare_merged.log`),
and the 168 hashes of `highm_check.py ref` (`ref_highm_compare_merged.log`). `cargo test --release --lib`: 13 passed,
7 benches ignored (`cargo_test_merged_release.log`). In a debug build main's `qd_residual::qv_lane_blocks_agree`
overflows the test thread's stack (`cargo_test_merged.log`); notes/QUAD_DOUBLE.md runs its tests with `--release`.

### 9.2 What M = 512 needs

Measured in the lifts and the pilot, on a coarse plan (`highm_check.py profile --plan_tol=1e-8 --hmax=0.5
--no_dtau_split`, the D = 3.7 M = 256 state resampled, 15 nodes; `profile_big.jsonl`, `logs/profile_big.log`), and as
a residual on the resampled state's own plan (`hp/highm_check512.py`, `check512.jsonl`, `logs/check512.log`):

| M | block LU (15 nodes) | peak RSS of the process | one Newton step | residual (own plan of the resampled M = 256 state) |
|---|---|---|---|---|
| 192 | 173 MB | 0.72 GB | 3.4 min on 327 steps (pilot, load 2) | |
| 256 | 308 MB | 0.78–1.08 GB | 11 min on 564 steps, 19–20 on 972 (pilot, load 2) | |
| 384 | 691 MB | 1.40 GB | 75 min on 450 steps (nice 15 beside the pilot, load 5) | 28 s, 1160 steps, \|F\| 2.6×10⁻¹³ |
| 512 | 1230 MB (scaled) | about 3 GB (estimate) | about 9–10 s per Taylor step (M³ from 256) | 82 s, 1561 steps, \|F\| 1.2×10⁶ (below) |

- **Memory.** The block LU grows exactly like M² (308 → 691 MB is 2.24 times for (384/256)² = 2.25; its size does not
  depend on the plan) and like the number of nodes: 1.23 GB at M = 512 on 15 nodes, 1.5 GB on the pilot's 18. The
  other large item is the ks + 1 = 251 double-double horizon LUs, 16 M² bytes each: 0.26 GB at M = 256, 0.59 GB at
  384, 1.05 GB at 512. With the workspace (about 0.4 GB at M = 256–384), an M = 512 solve needs about 3 GB.
- **The memory that is actually available is less than the machine's 8 GB:** all agents' processes share one memory
  cgroup capped at 6.27 GB, and at 15:05 its OOM killer killed two release builds of the kernel (rustc at 4.9 and 3.8
  GB, fat LTO) and a 1.1 GB check of mine. An M = 512 solve fits only when no kernel build runs beside it.
- **Time** by M³ scaling from M = 256 (1.2 s per Taylor step per Newton call on 2 threads at load 2): about 9.6 s per
  step at M = 512, so 1.5–4 hours per Newton call on the 560–1560-step plans seen at M = 256–512, and a solve of 5
  calls 8–20 hours on this machine. The τ-derivative's share grows with M (57% at M = 256), so an FFT derivative would
  cut that by about half (section 4).
- **A small check.** M = 384 and 512 build and run: the resampled D = 3.7 state at M = 384 has |F| = 2.6×10⁻¹³ on its
  own plan; at M = 512 the same state has |F| = 1.2×10⁶ because its horizon series diverges at u₀ = 0.1 (tail
  1.5×10⁶; centre tail 6×10⁻²¹): the node set must follow M (section 1.4). From the pilot's D = 3.15 state (18 nodes,
  0.000625…0.95) resampled to M = 512 the residual is right: |F| = 7.4×10⁻⁸ (the M 256 → 512 truncation) on its own
  1897-step plan, 45 s, horizon tail 3×10⁻⁵², process RSS 1.1 GB (`check512_D3.15.log`).
- **But the Newton step overflows (9.4).** At that state the f64 Jacobian fails in its first block with an infinite or
  zero pivot at M = 512, and at M = 384 too (B = 48, so not a problem of B = 64), on the state's own plan, while the
  double-double residual is finite. The centre series is computed in x with kc = 100 orders, and its coefficients
  grow like r^−k (r the series' radius, about x₀ / 0.4): max |c_k| is 3×10²⁴⁸ at D = 3.15, M = 256 and 1.5×10²⁹⁸ at
  M = 384 (2.8×10¹⁸⁹ at D = 3.7, x₀ = 0.0025). The tangent columns of the f64 Jacobian, with flatter spectra, pass
  the f64 range of 1.8×10³⁰⁸ first; the next halving of the first node multiplies c₁₀₀ by 2¹⁰⁰ = 10³⁰ and would
  overflow the residual itself. (Thinned or coarser plans fail earlier, for the same reason or by Taylor overflow.)
- **Rust tests:** `cargo test --release --lib` passes on the build with B = 64 (9.1); the tests do not run B = 64.

### 9.3 Projection to D = 3.02 and 3.01, and how close to D = 3

`python3 lowD_highM_report.py --project --Ds=3.1,3.05,3.04,3.03,3.02,3.01,3.005,3.001 --D_last=3.001` (the model of
section 6; hours for 2 cores at load about 2, from D = 3.15, lower estimates):

| D | modes for 10⁻⁸ (the 4 variants) | K, the variant that fits the pilot | M_c / M_w / M_n | hours from D = 3.15 |
|---|---|---|---|---|
| 3.1 | 191, 225, 242, 286 | 170–181 | 160 / 192 / 256 | 1.6–2.8 |
| 3.05 | 273, 279, 369, 377 | 243–260 | 192 / 256 / 320 – 256 / 320 / 384 | 9–25 |
| 3.02 | 326, 438, 476, 640 | 290–310 | 256 / 320 / 384 | 35–57 |
| 3.01 | 345, 533, 626, 967 | 307–329 | 256 / 320 / 384 – 320 / 384 / 512 | 41–98 |
| 3.001 | 365, 663, 2058, 3742 | 324–347 | 320 / 384 / 512 | 78–143 |

How close the model says we can get, honestly:

- **It cannot say for D < 3.05.** The variant that fits the pilot (decay rate of the τ spectrum linear in D, amplitude
  constant) keeps a finite decay rate at D = 3 (0.025 per mode), so its K stays near 300–350 all the way down; the
  three others, with the amplitude growing like |F₁|² ∝ (D − 3)^−2.2 or the decay rate vanishing like a power of
  D − 3, need 440–970 modes at D = 3.02–3.01 and diverge at D = 3. The pilot's data stop at D = 3.15, where the
  variants differ by less than the data's scatter in D (section 6); the points at D = 3.1 and 3.05 are the test.
- **So:** D = 3.05 is reachable here (M = 320–384, a day or more on these 2 cores under the present load). D = 3.02–3.01
  needs M = 384–512 if the fitted variant holds and M = 512–1024 if the amplitude growth enters; M = 512 is built,
  640–1024 are not, and above M = 512 neither the memory (block LU about 6 GB at M = 1024 on 18 nodes, horizon LUs 4
  GB) nor the time (a Newton call 8 times M = 512's) fits this machine.
- **D = 3 itself is out of reach** of this method in any variant that lets the amplitude grow: the needed M diverges,
  and so do the other costs, which grew faster than M³ on the way down (the first node halved at D = 3.3 and 3.2, the
  last node moved at 3.15, the plans grew from 190 to 560 steps, two passes for most solves, and the step in D halved
  at 3.15 since Δ(D) changes like √(D − 3)).
- **Hardware:** the Jacobian, 98–99% of a Newton call, is independent column work, and parallelizes nearly linearly; the
  block LU is 0.3% of a call. On a 64-core AVX-512 machine with 64 GB, an M = 512 Newton call would take minutes instead
  of hours, D = 3.01 at M = 384–512 hours to a day, and M = 768–1024 (for the amplitude-growth variants) would fit in
  memory. An FFT τ-derivative would roughly halve the time at M ≥ 256 on any hardware.

**Per-core time and peak memory**, for judging another machine (2 threads here, load about 2; the time of a Newton
call is the Taylor steps of its plan times the per-step cost; plans at D ≈ 3.15: 230–390 steps for a converged
state's own plan, 550–1900 for a resampled start's):

| M | core-seconds per Taylor step of a Newton call | one Newton call on 2 cores | peak RSS of one process |
|---|---|---|---|
| 192 | 1.2 (measured) | 3.4 min on 327 steps, 7 on 723 | 0.7 GB |
| 256 | 2.4 (measured) | 11 min on 564 steps, 20 on 972 | 0.8–1.1 GB |
| 384 | 8 (M³ from 256) | 0.5 h on 450 steps, 1.3 h on 1160 | 1.4 GB on 15 nodes (measured), about 1.7 GB on 18 |
| 512 | 19 (M³ from 256) | 1.5 h on 560 steps, 5 h on 1900 | about 3 GB (estimate from the parts above; not measured) |

The projection to D = 3.01–3.02 above, 40–100 hours on these 2 cores, is 80–200 core-hours at this per-core speed
(AVX-512, 2.x GHz cloud cores), a lower estimate, and needs about 3 GB for one process at M = 512 (one process at a
time; the pilot's helper, working and next resolutions are solved one after another). Scaling beyond 2 threads was not
measured here: the Jacobian's columns are independent tasks (rayon), the block LU and the residual are 1–2% of a call.

### 9.4 The series orders lowered: kc 100 → 60, ks 250 → 150

Two ways out of the overflow: fewer orders, or a scaled variable (9.5). Fewer orders need no rebuild. Evidence, as in
section 1.6 (`highm_diag.py orders`):

| state | kc / ks | residual against 100 / 250 | centre / horizon tail |
|---|---|---|---|
| D = 3.3, M = 96, 15 nodes (`diag_orders_D3.3_M96*.log`) | 60 / 150 | bitwise identical, and the Newton step | 1.5×10⁻³⁸ / 6×10⁻⁵⁸ |
| D = 3.15, M = 256, 18 nodes (`diag_orders_D3.15_M256.log`) | 80 / 200 | bitwise identical | 2.6×10⁻⁵⁵ / 5.6×10⁻⁷⁴ |
| | 60 / 150 | bitwise identical | 8.7×10⁻⁴² / 4.2×10⁻⁵⁶ |
| | 50 / 120 | bitwise identical | 3.6×10⁻³⁶ / 3.5×10⁻⁴⁴ |

With kc = 60 / ks = 150 the M = 384 Newton step at the D = 3.15 state runs (it failed at once with 100 / 250; stopped
after 10 minutes by the test's time limit, `logs/check_M384_D3.15_kc60.log`; the failure with 100 / 250:
`check_M384_D3.15_kc100.log`). The horizon tail, which the coordinator asked to watch (radius 0.1–0.15 in u at 150
orders), is 4×10⁻⁵⁶ at u₀ = 0.05 there.

The switch was prepared for the point boundary after D = 3.125 (`--kc 60 --ks 150`: a re-solve of every resolution
at D = 3.125 and the same nodes under the tag `..._kc60_ks150`, with `--tail_max 1e-33`, so that every pair records both
tails of both resolutions and `tails_ok`, and a tail above 10⁻³³ moves a node). It never ran: the pilot was stopped at
17:30 PDT on 2026-10-23, at the user's request, while D = 3.125 was solving at M = 192 (converged at M = 160,
Δ = 2.8759922399…), and the kernel fix of 9.5 replaces it.

### 9.5 The fix: the series in a power-of-two scaled variable

The centre series is now computed in x/σ and the horizon series in u/σ, with σ the power of two nearest to the first
node x₀ (to u₀ = 1 − the last node) (`hp/src/model.rs`, `series_scale`). Entry k is then c_kσ^k, which shrinks
roughly like (x₀/r)^k ≈ 0.4^k instead of growing like r^−k, so nothing approaches the f64 range at any order or node
set the pilot uses. In the recursions, a term built from order k − 1 alone gains one factor σ (the τ-derivative and
x p′ terms in the centre's order-k equation; in the horizon's, the coefficients of order kk + 1 made from order kk), a
Cauchy sum of index sum kk + 1 in an order-kk equation loses one, and the first-order coefficient that κ_kk takes is
unscaled; the evaluation is Horner's at x₀/σ (u₀/σ). Every scaling is multidouble's `mul_pwr2` (6e93c58), which
multiplies every part (value, low part, tangents) by the power of two and is exact barring overflow and underflow.
Since multiplying by a power of two commutes with every rounding, each intermediate value of the scaled recursion is
the unscaled one times a power of two, so the results are bitwise the same wherever the unscaled recursion stays in
range. The series tails (`lowD_dd.tails`) read the scaled coefficients; `Solver.series(..., scaled=False)` still
returns the coefficients in x (inf where they leave the f64 range) and `Solver.series_scale(which)` gives σ.

Checks, on a private build of this tree (AVX-512) against a build of main 93402cf (the unscaled series):

- **At D = 3.15, kc = 100, ks = 250, the pilot's 18 nodes (first node 0.000625), M = 192 and 256**
  (`highm_check.py scaled`; reference `data/lowD_highM/scaled_ref_main93402cf.json`, `logs/scaled_save.log`,
  `logs/scaled_compare.log`): the centre and horizon series in x, the residual, and one newton_mixed step in block
  storage with its pivots, 22 SHA-256 hashes, all bit-identical. The control, `Ctx::mutate` 6 (the scale doubled at
  order 7 of the f64 Jacobian's centre series), changes the Newton step, so the comparison can fail.
- **At M ≤ 128** (`highm_check.py ref --compare=REF_highm_main_a1973f7.json`, `logs/ref_compare_scaled.log`):
  all 168 outputs bit-identical. `cargo test --release --lib`: 5 passed.
- multidouble's `mul_pwr2` tests (equal to `mulf` bit for bit and the 2^k, 2^−k round trip on every lane type, with
  controls) pass on its SSE2, portable, AVX2 and AVX-512 backends.

An M = 384 Newton step with the scaled build ran on the local machine (T45 step 0, comms 2026-10-23 22:00): at the
D = 3.15 state resampled from M = 256 (N = 29185, 1452 Taylor steps, kc 100, ks 250, 2 threads) no non-finite pivot;
|F| from 7.0×10⁻⁸ to 6.7×10⁻¹⁴ in one step (ΔΔ = −4.9×10⁻¹⁵); the Jacobian 5262 s of the step's 5285 s, the block LU
826 MB, peak RSS 1554 MB. The same machine's ref check (old build against new, 168 of 168) and scaled check (against the
cloud file, 22 of 22, control fires) passed; the cloud ref file itself matches there only at M = 48, 64 and 80.
Those start from their own stored states, and every plan is computed. The other M start from a state resampled by
numpy (`resample_z`), whose bits differ between platforms, and the plan follows the state: at M = 32 the resampled
input differs in 827 of 1793 entries and 148 of 175 plan points differ (#1169, `I1169-dh170/libm`). The cause is the
resampled input, not libm: no `pow` result of `plan_path` differed in about 428 calls on three platforms, which
bounds a difference per call at 0.7% (95%).
Since #1179 `resample_z` evaluates the resampling in exact integer arithmetic and rounds each entry once, so the
resampled states and their plans are the same on every platform: `ref` at M = 8 to 128 against
`I1169-dh170/resample/ref_resample_exact.json` is 192 of 192 bit-identical on x86 Linux, ARM macOS and Windows, and
`--resample=numpy`, the control, differs in 120 of 192 (`I1169-mm5/resample`, `I1169-win2/side`).

Since #1169 `plan_path` forms the step's roots, (tol/e₁)^(1/(kt−1)) and (tol/e₂)^(1/kt), by multidouble 6.9.0's
`DD::powr` (the exact rational power in double-double, rounded once to f64), and no f64 libm call is left in the
planner. libm's `pow(x, fl(1/k))` is not that root: k·fl(1/k) − 1 is −3.1×10⁻¹⁷ (k = 35) and −5.6×10⁻¹⁷ (k = 36), so
it is the correctly rounded power of a slightly different exponent. At M = 48, segment 5, first step (e₁ =
6.782172672253357×10³⁸, tol = 10⁻³⁰) the exact root is 0.0107991472170611982… (mpmath, 40 digits), `powr`'s value is
0.47 ulp below it and libm's 0.53 ulp above; over 150 dithers of e₁ libm is more than 0.5 ulp from the root in 129,
at most 1.38 ulps (`I1169-dh370/plans/dither_fit_M48s5.log`). The new plan has the shape of the old one (12 segments)
and moves 1, 30, 75, 5, 6, 16, 116 and 9 of its 87, 113, 175, 68, 84, 98, 358 and 373 points at M = 8, 16, 32, 48, 64,
80, 96 and 128, by up to 5 ulps of the point at M = 8, 16, 32, 96 and 128 and up to 4.3×10⁸, 6.1×10⁶ and 1.7×10¹¹
ulps at M = 48, 64 and 80, where a 1-ulp difference of a point grows within its segment to 10⁻⁸ to 5×10⁻⁶ in x
(`I1169-dh370/plans/plan_moved.json`, `results_1169.md`). So `ref` against `ref_resample_exact.json` fails in 122 of
192 outputs (the `segs` hash at every M; the series and `newton_piv` hashes stay identical), and against
`T81/ref_main.json` at M = 48, 64 and 80 in 48 of 72 (`I1169-dh370/checks/bits_ref.log`, `bits_ref_T81_main.log`).
`scaled`, `lu` and `jets` stay bit-identical to their stored files (22, 31 and 28 outputs; `scaled` reads the stored
plan and the other two the stored plans and inputs), each with its control firing. The reference of the new plan is
`I1169-dh370/ref_md690/ref_md690.json` (192 hashes, made by x86 Linux and equal to a second run, 192 of 192; its
reproduction on other platforms is recorded in #1169).

### 9.6 Handover: the pilot continues on the local machine (T45)

At the user's request (2026-10-23) the push toward D = 3 moved to the local machine (4 cores, 8 threads, AVX-512), and
the cloud pilot was stopped. Where it stands:

- D = 3.15 is converged at M = 160, 192 and 256 (Δ(256) = 2.961319642456…, |Δ(256) − Δ(192)| = 9.3×10⁻¹²); D = 3.125 is
  converged at M = 160, the helper (Δ = 2.8759922399…), and was solving at M_w = 192 when stopped (M_n = 256). D = 3.1
  had failed once in the helper and the step was halved (5.4).
- 18 nodes, 0.000625 … 0.95; kc = 100, ks = 250 (no need to lower them with the scaled series).
- The progress file `data/lowD_highM/pilot.jsonl.progress.json` (repository-relative paths since the handover) has the
  remaining targets 3.125, 3.1, 3.05 and 13.6 hours used of the --hours budget (counted across restarts).
- Memory per process: about 1.1 GB at M = 256, 1.4–1.7 GB at 384, about 3 GB at 512 (estimate); time per Taylor step
  of a Newton call about M³-scaled from 2.4 core-seconds at M = 256 (9.3).

The commands, thread budget and stop conditions are in comms.txt (T45).


**T45's end (comms 2026-10-27 07:36 UTC win; wip/highm-local 002265f, merged).** D = 3.05 converged at M = 320 and 384
on the 21 nodes 0.000157 … 0.975 (kc 100, ks 250): Δ(384) = 2.484927163788103 (lo +9.5×10⁻¹⁷), |F| 9.3×10⁻²⁹, tails
9.9×10⁻⁶⁴ (centre) and 8.2×10⁻⁷⁵ (horizon). The step from M = 320 to 384 is −2.10×10⁻¹¹, 56 times smaller than the
step from 256 to 320 (−1.17×10⁻⁹); that step is the quoted ± of Δ at D = 3.05, a resolution step, not a bound. The
M = 384 point took 10.6 h (a lift, three Newton steps of 2.4–2.9 h, a second pass of two 62-minute steps) at a peak
RSS of 2.9 GB. That is the end of T45's grid.

### 9.7 The kernel on a third machine (T98, win2)

The hp build on the Windows desktop win2 (Core Ultra 7 265K, AVX2 without AVX-512; comms 2026-11-02 09:50–11:49 UTC;
raw T98-win2 868d38c, `hp_build/`) at main 0f0e20c, multidouble 1.8.0 and its package at 00c6dfd: `cargo test
--release --lib` 9 passed, 0 failed, 2 ignored; `highm_check.py controls` (both mutations fire), `block` and `converge`
pass (`controls.log`, `block.log`, `converge.log`). Bit identity across the three instruction sets, at the resolutions
that start from their own stored state (M = 48, 64, 80, `ref --compare --Ms=48,64,80`): all 72 outputs equal to win's
AVX-512 file (T45-win/scratch/t45/diag/ref_new.json) and to the Mac's NEON file (T81/ref_main.json), `ref_vs_win.log`,
`ref_vs_mac.log`. The full table (`ref_win2.json`, 168 hashes) equals win's at every one of the seven M and the Mac's
at 72 of 168, differing only at M = 8, 16, 96 and 128, which start from a state resampled by numpy (9.5), and not
between the two Windows machines. The scaled series at M = 192 and 256 against the Mac's T81/scaled_main.json: 22 of
22 bit-identical, the control fires (`scaled_vs_mac.log`). M = 128 of the `ref` table took
346 s on win2 against 1573 s on win's laptop (`ref_save.log`, T45's `ref_new.log`). So a build on a new machine
was checked against the stored reference files at M = 48, 64, 80 and the scaled M = 192, 256, with no reference build
on that machine. Since #1169 those two ref files hold the plans of libm's `pow` and no longer compare (9.5); a new
machine compares at every M against `I1169-dh370/ref_md690/ref_md690.json`.
At M = 320 (the D = 3.7 state resampled from M = 80, N = 17921, a coarse plan of 825 Taylor steps;
`profile_M320.jsonl`, `profile_M320_t4.log`, `profile_M320_t8.log`): the Jacobian build takes 382 s at 4 threads and
218 s at 8, the tau derivative about 45% of it, the block factorization 0.5 s with a 418 MB LU. Scaled to T82's
7640-step plan at D = 3.0425, a Newton step on win2 at 8 threads projects to about 2000 s against the 15044 s measured
on win (a projection from the coarse-plan profile, not a measured continuation step).
