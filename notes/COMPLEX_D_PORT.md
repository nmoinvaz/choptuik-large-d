# COMPLEX_D_PORT: hp's real-axis solver at complex D (#1232, step 3, candidate (b))

A desk proposal, written from reading code only. Nothing was built and no solver was run. Two small calls were made
outside the strict reading: `cut_scope.py` (3 s of mpmath, no solver) and its Gauss-Legendre node positions (§4). Every
line count and every cost below is an *estimate* and says so; every statement about complex D is *inferred* until the
pilots of §5 run.

Status words: *estimate* (a size or a time I did not measure), *inferred* (follows from a model or a read, not tested),
*read* (seen in the source at the version named).

## Answer

- The port is real but not small: about 2700 changed lines over hp, multishoot and the driver, 8-12 working days
  (*estimate*). No new number type is needed.
- **Recommended form: the doubled real system.** The unknowns and fields are held as (Re, Im) pairs, `Equations::NF`
  goes from 4 to 8, and the solvers see a real problem of twice the size. multidouble's `Lane` types, multishoot's
  engine and multisolver stay as they are. The one library change is a periodic LU with complex omega and kappa
  (multishoot).
- **The cost per point is 4-8 times the real one** (*estimate*), so 5-30 h at the real axis' own M (§4). The tilted
  chart is probably not needed at Im D of 1/16 or more (§3, *inferred*).
- **What it cannot do.** The Gauss-Legendre nodes that a Cauchy integral over the cut needs put 3 of 13 at Re D in [2.5,
  3) and 9 below D = 2 (§4). hp has never run below D = 3.04312, and below D = 2 the dimension n = D - 2 is negative. So
  the port can measure rho near 3 and test the formula's cut there. It cannot by itself give rho on the whole cut to
  2e-12.
- **First pilot** (§5): the complex residual at real D must equal the real one bit for bit, with every imaginary row
  exactly zero, and its complex derivative must pass a Cauchy-Riemann test. Two days, M 96, seconds per evaluation.

## 1. What in hp/src assumes real numbers

Counts are hp/src at HEAD 17ae55bf. "New" means a complex twin beside the real function, which stays as it is, so the
real bits do not move.

```
hp/src                                      lines   assumption                               change (estimate)
├─ lane.rs, field.rs, lib.rs               13+86+77  Lane, Fl<T,B>: values are real           none (Option P)
├─ model.rs                                  2177
│  ├─ Ctx (n: DD, d, de, dc, kt, kc, ks)       -    n real; ctx.phase real                   +60  n_im, complex phase
│  ├─ omega_of  (2 pi / Delta)                 -    Delta real, so omega real                +15  omega as a pair
│  ├─ taylor_coeffs_fields (761-826)          65    cs(a,b,k) real products; W = x(x-c)      +110 complex twin, 4 cs per product
│  ├─ centre_series, centre_state, _at        ~250   periodic LU of omega D + kappa, real      +220
│  ├─ horizon_lus, psolve, HPrep (1160-1240)   80   PeriodicLu real omega, real kappa         +80  complex LU (multishoot)
│  ├─ horizon_series (1245-1370)              125   same, kk = 0..ks                          +190
│  ├─ horizon_series_at (1406-1560)           155   jets and order-by-order                   0 first, +200 later
│  ├─ coef_norm, plan_path (1079-1128)         50   val().amax(); fields are O(1)            +40  modulus of the pair
│  ├─ Dss: Equations (1587-1675)               90   NF 4, NL 2, NR 2, NG 1                    +120 DssC: NF 8, NL 4, NR 4, NG 2
│  ├─ phase_row (1677)                         8    one real row                              +20  one complex row, two real
│  └─ residual, jacobian, jvp, newton entries ~250  call Dss                                  +200
├─ form_s.rs                                 1343   B = 1/a^2 slaved by a periodic solve      0 first; +900 if wanted
├─ series_split.rs                            553   horizon middle terms by fastmul            0 first
├─ plan_auto.rs                               610   step_cost model                          +10  4x factor
├─ python.rs                                 2336   bindings                                 +250 complex entry points
└─ tests (prec_tests, mode_tests, ...)                                                       +400 pilots P1-P3, mutations
```

Total in hp/src: about 1100 new lines for the pilot path (form A, double-double, no jets), plus 250 for the bindings and
400 for tests. Form S, the split series and jets in D are not needed for the first measurement (*estimate*).

Which parts of the real code are in fact real-only (*read*):

- **Fields and lanes.** `Fl<T, B>` holds one real value per collocation point. `DV`/`QV`/`OV`, the duals
  `Du`/`Qu`/`Ou`/`Dun`/`Dtn`/`Fun` and the jets `Jet`/`QJet`/`OJet` carry real values. Only `Dc` has a complex part, and
  that is a complex *tangent* on a real value, for the mode matrix at a complex rate.
- **The recursion.** `taylor_coeffs_fields` forms a2 = a*a, q2 = p*p + m*m, G, H, and the W = x(x-c), V = x(x+c)
  divisions with `cs` (Cauchy sums). Each real product becomes four real `cs` calls, or three with the Gauss trick,
  which gives up bit identity with the real code at real D (so use four).
- **The periodic solves.** (omega D + diag kappa) f = r with real omega = 2 pi / Delta and real kappa, one LU per order
  of the horizon series (ks about 250) and one per centre order (kc about 100). At complex D both are complex (§2).
- **The plan.** `plan_path` takes the step from the last two coefficients by `val().amax()`, and x and the step h are
  f64. The x axis stays real in the proposal, so only the norm changes.
- **Form A against form S.** `lowD_dd.py` does not mention form S, so the real low-D runs use model.rs, form A
  (*inferred* from the driver). Form S (`form_s.rs`) slaves B = 1/a^2 by an M x M periodic solve at every expansion
  point. At complex D that solve is a complex M x M system at every Taylor step. It is the larger port and is left out
  of the first one.
- **The tilted chart** does not exist in the code yet. It is the proposal of LOW_D_CONTINUE.md (3-5 days), and it is a
  per-segment option inside `taylor_coeffs`, so it comes after the complex twin.

## 2. What the libraries give at complex values, and what is missing

| Crate (version) | Gives | Missing for complex D |
|---|---|---|
| multidouble 6.9.0 | `Dc`: dd value, complex tangent. `clu_logdet`, `clu_pivots`: ln\|det\| and arg of a complex dd matrix (and `_control` forms) | A complex-valued `Lane` (none exists: 18 `Lane` impls, all real values). A complex dd/qd/od solve with refinement: `clu_*` forms the determinant only. Option L would add both, about 3000 lines. |
| multishoot 5.3.2 | `Rate` (complex shift of every t-derivative). `Shooting::mode_matrix_c` on `Qun<2>`, `Oun<2>`, and `mode_matrix` on `Dc`. `PeriodicLu::factor_complex`: the real 2M x 2M form [[L+re, -im], [im, L+re]] and `solve_complex`, with refinement on the two tangents of `Qun<2>`/`Oun<2>` | The form takes a real omega and a *scalar* complex shift. At complex D omega and kappa are complex fields, so the 2M x 2M form needs omega_i D and diag kappa_i in its off-diagonal blocks. About 250 lines in `series.rs` with tests. Real-direction-only tangent seeds, so that a holomorphic F gives its second column half from the first (about 80 lines in `jacobian.rs`; its `Seed` was not read in detail, *inferred*). |
| multisolver 0.3.1 | `Problem<P>`, `Family<P>`: real residual and Jacobian in P::Scalar. Newton, chord, GMRES-refined Newton, LM, ANM, predictors, `winding` | Nothing for the doubled real system: it is a real `Problem` of length 2L. `winding` counts roots of a complex function by its argument, which is not needed here. |
| hp (this repo) | `dd_op`, `dd_solve` from multidouble's Python package; `mode_matrix_c_in`, `mode_lu_o` | Everything of §1. |

The doubled system's Jacobian is [[A, -B], [B, A]] by Cauchy-Riemann, so multisolver's real LU works unchanged at 8
times the flops of the real one (4 times with a complex-structured LU, which needs the missing complex solve of
multidouble). A first version takes the 8.

The doubled system's layers (what changes is marked `*`):

```
┌────────────────────────────────────────────────────────────┐
│ driver (hpkernel, march, predictor in complex D)        *  │
├────────────────────────────────────────────────────────────┤
│ multisolver: Newton, chord, GMRES on a real Problem, 2L    │  unchanged
├────────────────────────────────────────────────────────────┤
│ multishoot: Shooting, Jacobian, jets   | periodic LU    *  │  LU takes complex omega, kappa
├────────────────────────────────────────────────────────────┤
│ hp/src: DssC, NF 8 = (p, m, a, c) x (Re, Im)            *  │  complex products, 4 cs each
├────────────────────────────────────────────────────────────┤
│ multidouble: DD, QD, OD lanes, Fl<T,B>, cs, duals          │  unchanged
└────────────────────────────────────────────────────────────┘
```

**Option L, rejected for the first version.** A complex `Lane` (`Cx<L>`: re, im) would let `model.rs` stay one generic
source. It needs `Cx` for dd, qd and od, each with the roughly 60 methods of `Lane`, `MatLane`, the accumulators, the
duals, the jets and the periodic solve's refinement. That is a multidouble release first (AGENTS.md: a change to the
arithmetic goes into its repository and a release), then multishoot and hp. I put it at 3000 lines and 3 weeks
(*estimate*), against 8-12 days for the doubled system.

## 3. The Taylor plan at complex D, and the tilted chart

**The model.** Near the valley (LOW_D_CONTINUE.md §1) the gap g(D) = min over theta of (c - x) is linear in D with slope
0.05695 and zero at D* = 3.043120 (the line through #926's three points, an extrapolation), and c - x is quadratic in x
about x_v = 0.01426, with x-curvature alpha = 179 (`valley_shape.csv`). The singularities of the p equation in x are the
zeros of c - x: x = x_v +- sqrt(-g / alpha).

| D | g | roots in x | distance to the real axis | the plan's step there |
|---|---|---|---|---|
| 3.04315 (real) | +1.69e-6 | x_v +- i 9.7e-5 | 9.7e-5 | the 13235 steps of the segment |
| 3.0 + i 0.0625 | -2.5e-3 + 3.6e-3 i | x_v +- (4.4e-3 - 2.3e-3 i) | 2.3e-3 | about 24 times the real edge's |
| 3.0 + i 0.5 | -2.5e-3 + 2.85e-2 i | x_v +- (9.3e-3 - 8.6e-3 i) | 8.6e-3 | about 90 times |

(*inferred*: g linear in D, the valley quadratic, the other singularities farther. The 3.0 rows are far outside
the 3.04315 fit: they size the problem, they do not prove it.)

- **The roots leave the real axis as Im D grows.** For Re D below D*, d = D* - Re D and eta = Im D, the nearest root's
  distance is about sqrt(0.05695 / alpha) * eta / (2 sqrt d) for eta much smaller than d. At eta = 1/16 and Re D = 3.0
  that is 2.3e-3 against the real edge's 9.7e-5.
- **Hence the pinch.** As eta goes to 0 the two roots x_v +- s approach the real axis from opposite sides and pinch it.
  That pinch is the cut. The steps shrink in proportion to eta in the two small windows near x_v +- s only, not at x_v.
  At Re D 3.0 the point Im D 1/16 has steps about 24 times the real edge's by the table.
- **The tilt is a real-D remedy.** On the real axis it is needed because the real oval makes x = const spacelike. At
  complex D the oval's boundary is not on the real (x, theta) domain: the set where x - c - omega x_theta = 0 has real
  codimension 2 and generically misses it, and the coefficient is complex and non-zero along the whole path. So the
  march in x is regular, and what is left is a step count that grows like 1/eta. The tilt's condition (the mean of c - x
  over theta is positive) is then replaced by a size: |x - c - omega x_theta| above the plan's tolerance floor at every
  point.
- **What the tilt would still buy.** Fewer steps at eta below about 1/32, where the step count is tilt-limited. That is
  a later option, 3-5 days (LOW_D_CONTINUE.md), not a first-version need.
- **The centre and horizon series.** Their coefficients are the same recursions with complex kappa. The centre series'
  convergence is set by the sonic point x = c at x_s (LOW_D.md), which moves by about Im c off the real x axis at
  complex D, and the horizon series by its Moebius variable (`mobius.rs`). Whether kc about 100 and ks about 250 still
  suffice is a measurement of the pilots, P3.

## 4. The accuracy rho needs, and what M, orders and precision reach it

`python3 solver/complexd/cut_scope.py <inputs>` (inputs: the directory with
`formula_cut_refit_ns-18.2_K48_allrows.json`) gives D_s = -16.2 and, for Delta to the stated tolerance:

| D | tol on Delta | L = ln((D - D_s)/(D - 3)) | uniform eps on rho | Gauss nodes predicted | Gauss nodes measured |
|---|---|---|---|---|---|
| 10 | 1e-12 | 1.320 | 2.38e-12 | 12 | 13 |
| 100 | 1e-20 | 0.1806 | 1.74e-19 | 11 | 11 |

- **What eps is.** A *bound* for an error of one sign on every node, not an estimator range and not an enclosure
  (AGENTS.md). Errors of mixed sign across the nodes would loosen it, by an amount I did not quantify.
- **Where the nodes sit.** Gauss-Legendre on s = sqrt(3 - x), run for N = 13 and 11 with `cut_scope.gauss_legendre`:

| N | Re D of the nodes, from 3 down | in [2.5, 3) | in [0, 3) | below 2 |
|---|---|---|---|---|
| 13 | 2.999, 2.967, 2.811, 2.386, 1.54, 0.158, -1.8, -4.27, -7.07, -9.95, -12.58, -14.65, -15.9 | 3 | 6 | 9 |
| 11 | 2.998, 2.939, 2.65, 1.89, 0.439, -1.8, -4.74, -8.08, -11.37, -14.09, -15.78 | 3 | 5 | 8 |

  Reproduce:
  `cd solver/complexd && python3 -c "import sys; sys.path.insert(0,'.'); import mpmath as mp, cut_scope as c; mp.mp.dps=50; S=mp.sqrt(19.2); ts,_=c.gauss_legendre(13); print(sorted(float(3-(S*(t+1)/2)**2) for t in ts))"`.
  Most of the nodes lie where n = D - 2 is small or negative. hp's series exponents
  (`kappa = (c1 + 1) k + c1 + 1 - n/2`, `horizon_series`) and the closing of the valley have never been run there
  (*read*, not tested).
- **What the real axis reaches** (`hp/data/delta_all.csv`, dd rows, `err` column, `err_kind` dM):

| D | M | seconds (that file) | err |
|---|---|---|---|
| 3.04315 | 384 | 54371 | 1.0e-10 |
| 3.05 | 384 | 7319 | 2.1e-11 |
| 3.056 | 320 | 2412 | 4.1e-10 |
| 3.1 | 320 | 2423 | 7.2e-13 |
| 3.15 | 256 | 7129 | 9.3e-12 |
| 3.25 | 192 | 1293 | 1.4e-11 |
| 3.5 | 160 | 1188 | 6.4e-13 |

  The seconds are the machine of each source row (LOW_D_CONTINUE.md's `cost.csv` says win2, 10 threads, for the 384
  rows). Precision is not the limit (dd is 1e-32): M is. The real runs use M 160 at 3.5, 256-320 at 3.06-3.15 and 384 at
  3.05, with kc about 100, ks about 250, to 1e-10-1e-12. The needed 2.4e-12 is above the real axis' own spread at
  3.043-3.06 (4e-10 to 1e-10), so a first target near 3 is 1e-9 on rho, not 2e-12.
- **M, orders and precision at complex D** (*inferred*): start at the real axis' M at the same Re D (256-384), kc 100,
  ks 250, dd throughout. The imaginary part makes the fields smoother in theta, so these may be generous, and at Re D
  3.0 they are the guide only. The Im D to 0 extrapolation adds its own error, which `rho_extrap.py` reports and the
  port does not change.

## 5. The work, the cost per point, and the pilots

| Stage | Work | Days (*estimate*) |
|---|---|---|
| multishoot: complex periodic LU (omega, kappa complex), real-direction seeds, tests | `series.rs`, `jacobian.rs`; release 5.4.0, bump `hp/Cargo.toml`, rerun the bit-identity checks (AGENTS.md) | 2 |
| hp: `DssC` (NF 8), complex `taylor_coeffs`, centre, horizon, phase row, plan modulus | §1 | 3-4 |
| hp: entry points, bindings, the driver's complex state, tangent predictor in D | python.rs, hpkernel | 2 |
| Pilots, controls, mutation runs | §5.1 | 2 |
| Optional later: complex-structured LU (x2), tilted chart (3-5 days), form S, jets in D | | 5-8 |

**Cost per point** (*estimate*, from the real seconds above): residual and Jacobian columns 4 times the real ones (a
complex product is four real ones), the LU 8 times (doubled system), so 4-8 times in all. At M 256-320 and the real
2.4e3-7.5e3 s that is 3-16 h; at M 384 and the 3.05-3.1 rows (5e3-1.4e4 s), 6-30 h. The 3.04315 edge, 54371 s, would be
60-120 h before any saving from longer steps. A cut run is 3-6 Re D values in reach, each with 5 Im D (1, 1/2, 1/4, 1/8,
1/16) and the marches between them: 15-40 solves, so 100-500 h of one 10-thread machine, 4-20 days. The longer steps at
complex D (§3) may cut the valley segment's share, which dominates the real edge's 54371 s.

### 5.1 Pilots, each of which can fail

| Pilot | What | Pass | Control that must fail | Cost |
|---|---|---|---|---|
| P1 | Complex residual at real D (Im D = 0, imaginary parts 0), M 96, D 3.5 and 3.1 | Real rows equal `residual` bit for bit (hi and lo); every imaginary row is exactly 0 | One product's imaginary part dropped (`--mutate`): the real rows must differ or the imaginary rows turn non-zero | seconds |
| P2 | Cauchy-Riemann on a fixed state at real z, D + i h: Im F(z, D + i h)/h against dF/dD from the existing jet in D (`residual_jet`), for h and h/2 | Agreement to the O(h^2) of the Richardson pair; and the same for `check_cr.py`'s test at a converged complex point (the existing script's logic, pointed at the new solver) | `n` replaced by its conjugate in one coupling term (`check_cr.py --mutate conj`'s idea): the test must exit 1 | minutes |
| P3 | Newton at D = 3.1 + i eta, eta = 0.01, 0.03, 0.0625 from the real state, M 256, then Delta against the real jets' series in i eta | Im Delta / eta goes to Delta'(3.1); Re Delta - Delta(3.1) goes as -eta^2 Delta''/2; plan step counts logged (tests §3's 1/eta law) | A plan from the real state held fixed while eta grows: the residual's floor must rise | 1-2 h per point |

P1 is the smallest first pilot. If it fails the cause is in the complex twin, not the physics. P3 is the first run that
says whether §3 and the M, kc, ks guide hold, at a Re D where the real answer is known and not on the cut.

## 6. Stop rules and open questions

- The port is not worth building if P3's step counts do not fall with eta as 1/eta (the roots of §3 are not where the
  model puts them), or if M must exceed the real axis' by more than a factor of 1.5 at the same Re D.
- Open, not answerable at a desk: hp below D = 2, the valley's complex gap structure at Re D below 3, whether the
  formula's rho law near 3 (sqrt(3 - x) times a power series, `cut_scope.py`) is the right shape at the nodes in [2.5,
  3).
- The decision for t5: build the doubled system for the Re D in [2.4, 3) validation of the formula's cut, or keep the
  cut's data to the Stage A collocation solver and the formula, and spend the days elsewhere.

## 7. What was built, and Δ at complex D (#1236)

*Numerical evidence.* The doubled real system runs on the branch `wip/i1236-main` (670e44259), and is not merged: it
solves at 32 and 40 harmonics, and its solves at 80 and 96 harmonics near D 3.5 do not converge. Its points are in
`hp/data/complexd_delta.csv`, its records in the raw folder `I1236-dh610/`.

**Verdict. Δ(D) continues off the real axis as the formulas say, to the error of the grid.** At D = 4 + iy (y ≤ 1/8) and
5 + iy (y ≤ 1/2) every solved Δ is within three times the grid's own error of the 57-coefficient formula's value.

| D | M | y up to | grid's error on the real axis | largest miss from the formula, real and imaginary |
|---|---|---|---|---|
| 4 | 32 | 1/8 | 3.8×10⁻⁵ | 3.8×10⁻⁵, 4.1×10⁻⁵ |
| 5 | 32 | 1/2 | 1.7×10⁻⁷ | 3.5×10⁻⁷, 2.1×10⁻⁷ |
| 5 | 40 | 1/4 | 2.0×10⁻⁹ | 2.7×10⁻⁹, 2.6×10⁻⁹ |

- **What it does not decide.** The formulas differ from each other by less than the grid's error here, so these points
  do not choose between them. That needs D 4 at M ≥ 40 and y ≥ 1/2, where the steps do not converge yet.
- **Checks.** Δ at the conjugate D is the conjugate Δ to 10⁻³⁰. The slope at y = 0 agrees with the real solver's to
  3×10⁻⁹ at D 4 and 4×10⁻⁹ at D 5. Each check has a control that fails (`complexd_delta.py report --mutate`, on the
  branch).
