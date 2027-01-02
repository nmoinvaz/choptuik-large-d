# Software: the Rust kernel

Moved verbatim from README.md (commit ea42b3e, lines 2359–2713) on 2026-11-04, in the reorganization of
[README_PLAN.md](notes/README_PLAN.md); the README keeps a pointer where each block stood.

## Software: the Rust kernel

Rust port of the multiple-shooting[^18] residual `F(z)` used to compute Choptuik's discretely self-similar critical
solution in D = n + 2 dimensions. It covers the centre series, the RK4 shooting segments and the horizon series on the
Python solver's spectral layout (941 unknowns in the production configuration; [`solver/`](solver/)), and is called from
Python through PyO3 as a drop-in for `S.residual`, the Python reference residual.

### Backends

<details>
<summary>Which backend runs where</summary>

The build targets the architecture's baseline, so one wheel runs on any CPU of that architecture. The instruction set is
detected at runtime, and each residual block runs inside a `#[target_feature]` entry point for it.

| Backend | Kernels | Instruction set | f64 lanes |
|---|---|---|---|
| `avx512` | explicit intrinsics | AVX-512F | 8 |
| `avx2` | explicit intrinsics | AVX2 + FMA | 4 |
| `neon` | explicit intrinsics | aarch64 Advanced SIMD | 2 |
| `auto` | plain loops, compiler-vectorised | best available | – |
| `baseline` | plain loops | SSE2 on x86_64 | – |

Every backend performs the same operations in the same order, so all of them give bitwise identical results. The tests
check this on each backend the CPU supports.

```
backend="simd" (default)
   │
   ├── AVX-512F ............ avx512
   ├── AVX2 + FMA .......... avx2
   ├── aarch64 ............. neon
   └── none ................ RustResidual falls back to "auto"
```

`available_backends()` lists what this CPU can run, and `auto:avx2` style names pick plain loops for a given instruction
set. Setting `RUSTKERNEL_ISA=avx2` (or `baseline`) caps the instruction set for the whole process, which turns AVX-512
off without a rebuild.

</details>

### Use

<details>
<summary>Calling the kernel from Python</summary>

```python
from spec_long import make_long
from spec_c import freeze_steps
from rustkernel import RustResidual

S = freeze_steps(make_long(23, D - 2, nodes=[0.02, 0.05, 0.1, 0.16, 0.23, 0.3, 0.4, 0.5, 0.6], Ks=60), z[-1])
R = RustResidual(S)                           # parity-folded layout, 2 threads, best SIMD backend
F = R(Zb)                                     # (B, 941) -> (B, 941), same as S.residual(Zb)
F = R(Zb, backend="avx2")                     # force a backend for this call
F = R(Zb, dedup=True)                         # block reuse for finite-difference batches
Fc = R.residual_complex(Zb.astype(complex))   # complex-step derivatives
Fh, Fl = R.residual_dd(z_hi, z_lo)            # double-double residual (~32 digits)
F0, J = R.jacobian(z)                         # exact Jacobian, (941, 941)
M = R.mode_matrix(z, lam)                     # growth-mode matrix, as DSSSpec.mode_matrix(z, lam)
R5 = RustResidual(S, match_node=5)            # segments beyond node 5 integrate inward (see below)
```

`match_node=m` moves the point where the centre and horizon integrations meet to node m: segments
b ≤ m integrate outward (node b−1 → b), segments b > m inward (node b → b−1), so the horizon data are
carried towards the centre instead of the centre data towards the horizon. The unknowns and the solution
are the same; only the conditioning of the matching rows changes. The default (`None`) is the last node,
identical to the Python reference.

</details>

### Double-double residual

<details>
<summary>The double-double residual</summary>

`residual_dd` evaluates the same residual in double-double arithmetic
(`scalar::DD`: hi + lo with two-sum / FMA two-product, about 32 digits) on plain loops. At D = 30 the
residual's rounding noise (the maximum over the residual's entries) drops from 1.3e-11 (f64) to about 1e-27, at 8–9×
the cost of the SIMD f64 residual in that measurement (15 ms per double-double evaluation; a different configuration
from the Performance table's synthetic one).

</details>

### Exact Jacobian and growth-mode matrix

<details>
<summary>How the Jacobian and the growth-mode matrix are computed</summary>

`jacobian` and `mode_matrix` differentiate the residual in forward mode with a dual-number scalar[^17]
(`scalar::Dual`): one evaluation of block b per unknown that block depends on, run on rayon threads.
The value part reproduces the f64 residual bit for bit; the tangent is the exact derivative, with no
finite-difference step.

`mode_matrix(z, lam)` is the linearisation for perturbations ~ exp(lam τ): every τ-derivative of the
perturbation gains `+ lam`, as in `DSS.D` and `DSS.solve_periodic` with `lam` set. Its determinant
changes sign at the growth rate of the unstable mode, and the critical exponent is γ = 1/λ.

Checked against the Python reference (`spec_c.jacobian_cs`, `spec_c.mode_matrix_cs`) at D = 24.235:

| | Python | Rust | Agreement |
|---|---|---|---|
| Jacobian | 3.5 s | 0.16 s | 1.7e-10 relative |
| M(λ) | 3.0 s | 0.25 s | 1e-10 relative |
| Growth rate λ (det root) | ~4 min per D | ~3.5 s per D | 5e-10 at D = 11.06, 13.98, 24.24 |

The double-double kernel (`hp/`) has the same construction: with the growth rate `Ctx::lam` set, `jacobian` returns the
exact mode matrix M(λ) in double-double (Δ held fixed, phase row dropped), and `Solver.mode_matrix` and
`Solver.mode_det` (sign and ln|det| from a double-double LU) expose it to Python; at λ = 0 the residual and Jacobian are
bit-identical to before. `hp/gamma_dd.py` brackets the root of det M(λ) around the formula's value and refines it with
brentq; above D = 35 it drops the weak directions with the kfreeze-13 cut, without which they bias λ by about 10⁻⁹ at D
= 60. `hp/gamma_batch.py` runs every saved state on N processes (resumable), and `hp/gamma_compare.py` (given both
`gamma_dd.jsonl` files as arguments) compares with the f64 values and the formula.

</details>


### Build and test

<details>
<summary>Dependencies, build and test commands</summary>

Python side: numpy, scipy, mpmath, sympy and python-flint (`pip install python-flint`; needed by `check_numbers.py`,
`solver/proof/`, `solver/inner_amp/` and `solver/inner_borel/`).

```sh
pip install .                     # maturin build, enables the python feature
cargo test --release              # backend equivalence tests, no Python needed
python tests/test_bindings.py     # bindings test, after pip install .
./build.sh main                   # wheel into dist/, plus ablation variants with ./build.sh all
hp/build.sh                       # double-double solver, built for this machine's instruction set
```

</details>

### Performance

<details>
<summary>Timings of the residual</summary>

One residual of a synthetic production-sized configuration (`tests/test_bindings.py --time`), single thread, on an
i7-1185G7.

| Build | Backend | ms per residual |
|---|---|---|
| runtime dispatch | `avx512` | 0.84 |
| runtime dispatch | `auto:avx512` | 0.83 |
| runtime dispatch | `avx2` | 1.05 |
| runtime dispatch | `auto:avx2` | 1.17 |
| runtime dispatch | `baseline` | 28.2 |
| `-C target-cpu=native` (earlier build, before runtime dispatch) | `simd` | 0.86 |
| `-C target-cpu=native` (earlier build, before runtime dispatch) | `auto` | 1.50 |

`baseline` is slow because x86_64 without FMA turns every fused multiply-add into a libm call, which keeps it bitwise
identical to the other backends. Only pre-2013 x86 CPUs land there.

The double-double solver's Newton step (`hp/`): a blocked LU[^19] that skips exact zeros (panels of 32 columns, parallel
trailing update; 18–34× faster than the dense LU on one thread) and batched solves (`Solver.lu_solve_many`) for the
deflation subspace bring one D-step from 15.4 to 9.5 s on one thread and from 10.1 to 5.5 s on two (D = 20, L = 1153),
with every output bitwise identical; on 8 threads the estimate is about 2.3 s against 6.5 s. The step is now almost all
Jacobian (its columns already run in parallel). The mixed-precision step computes the Jacobian in f64 instead, with
several columns sharing one pass over the base trajectory (1.2–1.35× on top of the f64 lanes); at D = 3.7 the Jacobian
goes from 7.5 to 0.72 s at M = 48 and from 31 to 3.3 s at M = 80 on two threads
([notes/MIXED_PRECISION.md](notes/MIXED_PRECISION.md), `hp/profile_newton.py --mixed --solve`). Continuation in D stays
sequential, since each step starts from the previous solution inside Newton's basin; past D = 61 it costs about 22 hours
per unit of D.

</details>

### Layout

<details>
<summary>The repository's files, folder by folder</summary>

```
src/
├── lib.rs          crate root: module list (the Python bindings come with the python feature)
├── model.rs        residual blocks, centre and horizon series, RK4, LU, plain-loop backend,
│                   forward-mode linearization (Jacobian, growth-mode matrix)
├── scalar.rs       f64 / Complex64 / Dual / DD scalar trait, 64-byte aligned field type
├── dispatch.rs     runtime instruction-set detection and target_feature entry points
├── avx512.rs       hand-written AVX-512 backend
├── simd/
│   ├── mod.rs      lane-generic kernels shared by AVX2 and NEON
│   ├── avx2.rs     4-lane AVX2 + FMA
│   └── neon.rs     2-lane NEON
├── python.rs       PyO3 bindings (python feature)
└── tests.rs        bitwise backend equivalence
python/rustkernel/  Python wrapper, RustResidual
tests/              bindings test
hp/                 double-double solver (crate hpkernel)
├── Cargo.toml      the arithmetic comes from the multidouble crate (crates.io, the version named there; on the
│                   compile-time backend): double-double and quad-double, scalar and 8-lane SIMD (AVX-512 / AVX2 /
│                   SSE2 / NEON / portable), dual lanes (with the complex tangent of modecount_cx), the double-double
│                   LU (and the complex determinant), the staircase LU and the tau-field kernels (with the early end
│                   of a series for the tangents); hp re-exports its modules (hpkernel::dd, ::dv, ...)
├── src/lane.rs     hp's Lane trait: every multidouble lane type on the compile-time backend
├── src/model.rs    the equations on multishoot's engine: centre series, Taylor steps, horizon series; residual,
│                   Jacobians (double-double, quad-, octo-double, f64, staircase storage), jets, mode matrix
├── python/hpkernel/driver.py   grid, seeds, Newton, deflated Newton, Levenberg-Marquardt, re-noding (its numpy
│                   double-double helpers come from multidouble's Python package, which build.sh installs)
├── src/field.rs    tau fields on the half grid (multidouble's field module: folded spectral derivative, Cauchy
│                   products, the many-right-hand-side LU solves)
├── src/lib.rs      crate root
├── src/python.rs   PyO3 bindings (Solver)
├── build.sh        builds the crate for this machine's instruction set
├── scan_hp.py      continuation in D (--kc_auto 30: the centre-series order the solution needs, bitwise safe)
├── kc_check.py     the centre-series order at large D: bitwise checks and timing
├── profile_newton.py   time of a Newton step by part; --mixed --solve for the mixed-precision step
├── mixed_check.py  checks of the mixed-precision Newton: Jacobian agreement, controls, convergence, bit-identity
├── mixed_diag.py   why the f64 Jacobian agrees only to 1e-7 at M >= 48 (step size, harmonics, M)
├── mixed_largeD*.py  the mixed-precision step at large D: where it fails (horizon block), the correction-loop prototype
├── bench_variants.py, plot_bench_variants.py  the Newton variants timed against D, and bench_variants.svg
├── plot_solve_times.py  solve_times.svg, how long each D took (--export writes data/solve_times.csv from the solve records)
├── plot_point_spacing.py  point_spacing.svg, the distance in D between our solved points
├── plot_newton_stall.py   newton_stall.svg, why the steps collapse (a model of one Newton step; reads the raw-data folder T73)
├── plot_stall_kappa.py    stall_kappa.svg, u*kappa against D and the residual floor (reads the raw-data folder T76)
├── plot_light_cone.py     light_cone.svg, the past light cone and the fast mode's size inside it
├── stall_margin.py   the stall detector: weakest directions, sigma_max and u*kappa at a state or a rebuilt seed
├── stall_summary.py  its results from the raw-data folder T76 (the power laws, the floor, the pinned systems)
├── highm_check.py, lowD_highM.py  checks of the larger tau grids, and the continuation toward D = 3 on them
├── lowD_highM_leg.py  a new leg of a finished lowD_highM.py run (its progress file, new targets)
├── step_test.py    the largest step in D that Newton tolerates at D = 45-60, for several solver variants (local task T43)
├── qd_check.py     checks of the quad-double arithmetic against mpmath, and across the SIMD backends
├── scan_qd.py, qd_planted.py  continuation in D with the quad-double Newton, and its planted-root check
├── export_dd.py    collects the runs' points into data/delta_dd.csv
├── t79_rows.py     T79's points (D 4-8.25, folder T79-win of the raw-data repository) into the low-D exporter's inputs
├── export_qd.py    the quad-double values of Delta at D 68.5-73 (folders T84-mac and T81 of the raw-data repository) into data/delta_qd.csv
├── export_pinned_qd.py  the quad-double Delta_full1 of the pinned solutions at D 71-73.27 (folder T84-mac), exact sums, into data/delta_pinned_qd.csv
├── qd_remainder.py  the quad-double points against the 1/D series fitted on the double-double data, and the bound on an e^(-aD) term
├── dd_fits_mp.py   large-D model fits at 60 digits, held-out errors, predictions (--dmax for a data snapshot)
├── short_forms.py  the shortest 1/D series per range of D with its error margin (README "The formula"; --selftest)
├── dd_candidates.py  candidate constants forced as the limit, held-out test (--dmax as above)
├── plot_heldout.py heldout.svg (python3 plot_heldout.py --dmax=60.1: the points up to D = 60.1)
├── fit_residuals.py  each point's distance from the degree-18 fit in 1/(D-1), into data/fit_residuals.csv
├── plot_errors.py  lowD_errors.svg and largeD_errors.svg, the error graphs (run fit_residuals.py first)
├── data_graphs.py  SVG graph primitives, vendored unchanged from github.com/nmoinvaz/speedy-gonzales (skills/graph-data)
├── data_stamp.py   the commit stamp in a graph's footer: the last commit that changed the data it draws, `+` if dirty (selftest)
├── data/delta_dd.csv   every double-double point: D, Delta (hi + lo; Delta_lo is the low word, not an error), |F|,
│                       max dDelta/dF, run, an error estimate and its kind (Delta_err, err_kind: the change from the next
│                       lower tau resolution at low D, or at a D solved at one M that M's departure from the best value
│                       at the neighbouring D, the size of the nearby checks elsewhere), and whether a published
│                       value at that D agrees within its stated uncertainty (published_ref, published_diff,
│                       published_match; data/published_delta.csv); the continuation points (857 for D = 8.25-61.03, 342 from
│                       the continuation toward 70 for 61.04-67.77, runs T48-pilotB and T48-up70) and the
│                       best low-D value per D (run lowD-M<M>, D = 3.045-4.0), which the large-D fits skip;
│                       dDelta_exact on T48-up70's rows (the remaining correction with a quad-double horizon residual)
├── data/delta_dd_lowD.csv   the low-D points at every M, with gamma and status (export_lowD.py)
├── data/gamma_tau_lowD.csv  gamma at D 3.044375 on the tau-mapped grid, at M' 96, 128 and 160, with Delta and the M' changes (export_lowD.py)
├── data/fit_residuals.csv   each continuation point from D = 10 up minus the degree-18 1/(D-1) fit (fit_residuals.py)
├── data/local/     the second machine's runs (scan_up*.jsonl), folded into delta_dd.csv by export_dd.py
└── data/seeds/     saved solver states to restart continuation from
hp/largeD_*.py      large-D scaling of the solutions (profiles, F(theta), harmonic content, light-cone exponent)
util_report.py      cpu and memory of a runner's machine for its posts
AGENTS.md           conventions for the AI sessions that run computations here (which scripts to use, how results
                    are checked, where raw output goes)
paper/physics/      the physics paper (main.tex, built as dss_physics.pdf with make)
paper/math/         the mathematics paper (main.tex, built as dss_math.pdf with make)
paper/echofree/     the paper on self-similar solutions without an echo (main.tex)
                    Each paper's figure scripts and check_paper.py, which compares its numbers with their files, are beside it
                    (make check in paper/).
PROOF.md            roadmap for a proof of the selection rule (computer-assisted inner zero; analytic selection theorem)
GAMMA.md            why gamma_inf = 1/2 (solver/inner_pert/heat_form.py: the heat-equation form; rw_map.py: it is Rozali-Way's
                    system; pert_check3.py: the exact lambda = 2 mode)
matter/             other matter models at large D (LITERATURE.md: survey; STRUCTURE.md: large-D structure and predictions;
                    scripts in solver/matter/)
notes/              audits and assessments: REF_CHECK.md (bibliography), LIT_REVIEW.md (novelty claims), REFEREE_SIM.md
                    (simulated referees), BOOTLOOPS.md (the BootLoops toolkit); proof/FORMAL.md (Lean formalization)
solver/proof/       feasibility numbers for the proof roadmap (feasibility.py: sigma ratios, conditioning, tail size;
                    entire_cert.py: S_1 as an entire function of A^2, the factored series and certificate margins;
                    exact_sigma.py: sigma_1 rigorously enclosed by an exact telescoped formula (no fit);
                    fast_eigenvalues.py: the outer system's fast eigenvalues, Lemma B2; certify_M1.py, lin_check.py,
                    series_arb.py, residual_poly.py, pm_dryrun.py, fixed_point.py, krawczyk.py, validated_int.py: the
                    M = 1 certificate in ball arithmetic (one jump component's zero certified in a 1e-9 box);
                    review/: the independent review's test scripts R1-R8 (proof/A_review.md);
                    capd_check/: the independent C++/CAPD re-check (build.sh pins CAPD; A_certify.md section 10);
                    mutation_controls.py: deliberately broken versions of the final test;
                    lemma6_*.py: lemma 6a, the start-value lemma near the real axis, the lower-path certificate,
                    and the tube sweep (superseded); lemma6b1_*.py: lemma 6b1 by validated Taylor discs and the
                    covering check (A_certify.md section 12);
                    tail_harmonics.py, reconcile.py, amp_trunc.py, family_amps.py: the harmonic-tail analysis;
                    outer_borel.py, inner_corrections.py, lightcone_exponents.py: checks for the selection theorem)
proof/              the proof roadmap's parts (A_certify.md: the computer-assisted certificate, prototyped at M = 1;
                    A_review.md: its independent review (both lemmas it asked for are since proved);
                    B_tail.md: gap (b), the harmonic tail;
                    C_selection.md: the selection theorem for M harmonics, lemma by lemma;
                    D_entire.md: the entire-function route to a certified inner zero)
solver/README.md    the Python solver, scans and fits; solver/CONTEXT.md (summary), solver/notes.md (lab notebook)
solver/formula_all.py  the rational formulas (README coefficient table): cd solver/data && python3 ../formula_all.py
solver/rational_fit.py the search over rational forms; solver/formula.py the 1/D power series
solver/candidates.py   the f64 candidate-constant test: cd solver/data && python3 ../candidates.py
solver/plot_delta.py, plot_extrapolation.py, plot_candidates.py  delta.svg, extrapolation.svg, candidates.svg
                       (cd solver/data && python3 ../plot_delta.py, and likewise)
reproduce.sh, reproduce.py    one-command check of the headline numbers (PASS/FAIL/SKIP; --full adds Proposition 4)
check_numbers.py              ties the numbers quoted in the README, paper and proof notes to their source files
                              (--selftest: every check must reject a one-unit shift; --full: the Delta_inf fit grid)
check_csv_makers.py           every tracked CSV is named by a script or covered by a row of data/csv_makers.csv, which says
                              what makes it (--mutate=plant|stale|gone: each must exit 1)
hp/nec_angle.py               the angle of the null-energy-condition lines at the centre of a stored state against
                              2 arccot(D - 1); reproduces hp/data/nec_angle.csv (--mutate=c0|flip3|formula|nodes: exit 1)
hp/states.py                  where saved solutions are read from (hp/data/states, else the runs' directory)
hp/planted_dinf.py            planted-truth test of the Delta_inf error bar (log in hp/data/planted_dinf.log)
hp/dd_fits.py                 an earlier version of the large-D fits (dd_fits_mp.py supersedes it); la.lstsq since #1167, its float64 fits had errors up to 1
hp/pinning.py                 pin-to-trend for the weak p1 harmonics (used by scan_hp.py --pin, --predictor lagrange_dd)
hp/compare_interp.py, hp/compare_old.py   the f64 data set against the double-double scans
hp/data/states/               53 double-double solutions, about one per unit of D from 8.25 to 60, for the profile scripts
hp/dinf_budget.py             error budget for Delta_inf: model x degree x fit range x cleaning x snapshot
hp/gamma_dd.py                gamma(D) in double-double: root of det M(lambda) (gamma_batch.py --procs N; gamma_compare.py;
                              results in hp/data/gamma_dd.jsonl, 28 points D = 10-61,
                              and hp/data/local/gamma_dd.jsonl, all 67 points D = 8.25-61)
solver/plot_physics.py        physics.svg: e^Delta, fine-tuning digits per echo, field and gravity strength vs D
solver/plot_echo.py           echo.svg: the echo at D = 4, 10, 20, 60 (data: solver/echo_data.py -> solver/data/echo_spectrum.npz)
solver/plot_spectrum.py       spectrum.svg: the echo's harmonic spectrum and decay rates against the D = infinity prediction
solver/plot_selection.py      selection.svg: the selection rule order by order (bracket, truncation sequence, exponent)
solver/plot_selection_zoom.py selection_zoom.svg: the same estimates as distance from 1 (log), with the order-14 projections
solver/plot_matter.py         matter.svg: gamma(D) across matter models, against 1/D
solver/plot_first_order.py    first_order.svg: the first 1/D corrections from the D = infinity theory against M
solver/supercrit/plot_supercrit.py  supercrit.svg: the supercritical front, the lapse behind it, finite-n CSS checks
hp/plot_modecount.py          modecount.svg: the unstable-mode count in the lambda plane, and the real rates against 1/D
hp/plot_lowD.py               lowD.svg: below D = 4: the maximum, the f64 bias, the tau modes needed
hp/plot_lowD_values.py        lowD_values.svg: every double-double Delta and gamma below D = 4, and the change with M
solver/plot_gamma.py          gamma.svg: lambda = 1/gamma against 1/n with the lambda = 2 limit, and the free fits
solver/simplify_math.py       converts trivial inline math in README.md to Unicode (GitHub renders at most ~1400 expressions)
solver/largeD_expand.py       the 1/n expansion symbolically (sympy, Proposition 1)
solver/largeD_formal_check.py the expansion substituted into the exact equations (residual ~ n^-3 for any omega)
solver/largeD_late_orders.py  the same recursion numerically to high order (divergence of the series)
solver/largeD_fast_transport.py  the fast WKB mode with gravity against direct integration (Proposition 3)
solver/largeD_linear_late.py  late orders of the exact leading-order 1/n series (singulant Phi - i pi/2)
solver/largeD_dingle_K.py     their Dingle constant against the inner 2F0 prediction
solver/largeD_stokes_C.py     C(n,s) as the 2F0 Stokes constant times n^(s+1/2) and a phase
solver/largeD_inner.py        the inner problem at x ~ sqrt(n): formal series, check against the outer top degrees
solver/inner_stokes/          the inner Stokes multiplier by lateral solutions (lateral_np.py check|scan, zero_M1.py, zero_M3.py);
                              the M-harmonic selection by nested solve (nested.py M = 3, full_M.py, fixedA.py) and, for
                              M >= 5, by hierarchical solve (hier.py M A wf [--fixA] [--procs 2]); conditioning (m3_diag.py)
solver/inner_borel/           the same by Borel-Darboux in ball arithmetic (python-flint): inner_stokes.py linear|grav, inner_zero.py
solver/eeg20/                 the comparison with Ecker-Ecker-Grumiller's Eq. (20) (window identity, tilt, max c, Delta -> 0 fits)
solver/inner_amp/             the inner multipliers by an amplitude expansion with every harmonic exact (amp_series.py check, stokes_amp2.py;
                              amp_flint.py wf K J in ball arithmetic; amp_flint_par.py, the same 26x faster with --procs N;
                              scan_omega.py for an N-process scan in omega; zero_selection.py; arg_crossing.py, where
                              across omega the zero becomes real, order by order)
solver/inner_pert/            growing modes of the inner problem (exact lambda = 0, 1 modes; one-harmonic root) and free gamma fits
hp/largeD_Fratios.py          harmonic ratios F_{nu+2}/F_nu of the double-double solutions, extrapolated to D = infinity
hp/compare/                   D = 5 by double-double (dd_D5.py) and the comparison with Ecker et al.'s published data (cmp_ecker.py)
solver/largeD_transport_sympy.py  Proposition 3 derived symbolically from the exact equations (b, c perturbed too)
solver/largeD_fast_transport_full.py  the transport check with the full O(1/n) background
solver/largeD_linear_poles.py  Proposition 4: the late orders as an exact sum over the poles in kappa
solver/largeD_linear_poisson.py  Proposition 4: Poisson summation of the pole sum (the singulant tower)
solver/largeD_prop4/          Proposition 4's proof checked: late-order prediction (euler_late.py), constant K (kcheck.py), switch near x = 1 (switch2.py)
solver/largeD_linear_truncation.py  optimally truncated series against the exact solution (no fast mode inside x < 1)
solver/largeD_late_structure.py  where the nonlinear late-order growth lives (x, harmonic, amplitude)
```

</details>

The tree above names the main files. The table below lists every folder that holds code, made by
`python3 make_doc_index.py write`.

<!-- folders: make_doc_index.py write -->

<details>
<summary>Every folder with code, and what its README or first docstring says</summary>

| folder | files | what it holds |
|---|---|---|
| `hp/` | 476 | #784: replay a refusal rule at Newton iteration 1 over anm_run.py logs of the octo-double corrector's natural test. |
| `hp/compare/` | 2 | Ecker et al. (CriticalSpacetimeCrystal repo, FortranData/dimX/{256,512}/Delta.out and DeltaList.dat) against our Delta(D) (README rational formula, fitted on … |
| `hp/data/` | 1 | How close an ingoing ray comes to closing, against D (ingoing_ray.csv, written by hp/ingoing_ray.py table), and each solution's extrapolation to D = 3. |
| `hp/data/loader_fix/` | 5 | Attribute the changes in the held-out table (dd_fits_mp.py 10 45 --clean --dmax=60.1) to (a) the values (exact vs decimal-parsed) and (b) the cleaning set (D … |
| `hp/data/multidouble/` | 1 | The driver's old numpy double-double helpers against multidouble's package: bitwise equal on random inputs (with signs, wide exponents, zeros and the edge of … |
| `hp/data/step_test/pilot/diag/` | 5 | T43 pilot diagnosis: why node06 fails every step from D 60.0020 while base converges. |
| `hp/gpu_probe/` | 1 | Instruction counts of the gpu_probe kernels (notes/GPU_FEASIBILITY.md), from an aarch64 disassembly. |
| `hp/gpu_probe/src/` | 2 | One lane operation per exported function, so that `count.py` can count its instructions in the disassembly of the cdylib (branch-free lane code: the static … |
| `hp/horizon_toy_nl/` | 5 | Task 1: the toy's radius law, by hp/pole_test.py's estimator. |
| `hp/i1067/` | 1 | Planted families for the ratio fit of Delta's Taylor series in D at D0 3.0475, and the M 512 and M 384 series read against them (#1067; the plan in … |
| `hp/i1080/` | 2 | #1080: a Newton walk's convergence as an SVG: the size of each iteration's step and the iterate's distance from a known target (panel 1), and \|R1\| at each … |
| `hp/i1087/` | 11 | data/ladder_fit_band.csv re-evaluated: the ladder fit's value at the D of each row, by predict.py's rule on the ladder records (#1219). |
| `hp/i1095/` | 2 | #1095: the tables of record from the output of run_probes.sh OUT, written beside this script: - probe_*.csv: copies of OUT's probe tables (ladder_fit.py … |
| `hp/i1107/` | 15 | Where each C5 solve of #1107 ended (notes/NEG_N.md 2.9), as rows of negn_c5.csv: n, max\|F\|, Delta, Delta - #1098's series, C5's bar, the series' last term … |
| `hp/i1108/` | 7 | hp/i1108: the ladder fit in a conformal variable (#1108) |
| `hp/i1153/` | 35 | #1153: step down in D at one M with the quadratic predictor, one pilot.py solve per D (the M 384 track). |
| `hp/i1162/` | 11 | Shared by #1162's scripts: the released form-S states, their blocks, and their scaled values at 160 digits. |
| `hp/i1163/` | 12 | Shared by #1162's scripts: the released form-S states, their blocks, and their scaled values at 160 digits. |
| `hp/i1231/` | 1 | Where a stalled lift's residual sits: for each state, its residual's largest entry per node block, the centre and horizon series' tails (lowD_dd.tails) and … |
| `hp/i1274/` | 3 | A mode's growth rate lam (gamma = 1 / lam) by residual inverse iteration on the mode matrix M(lam) (Neumaier, SIAM J. |
| `hp/i1295/` | 1 | One mixed Newton step (Solver.newton_mixed, as i1274/rii.py --newton runs it) on a state, timed, with the step's parts saved, so that two builds can be timed … |
| `hp/i1302/` | 11 | #1302 stage 2's control C failed: Delta(U320) - Delta(W56) = +3.38e-8 at M 320, where W56 is the walk's chart and U320 the same state on rechart.py's smooth … |
| `hp/modecount_cx/src/` | 2 | det M(lambda) of the double-double DSS kernel (hp/) at complex lambda, and the same for a test scalar field. |
| `hp/monitor/` | 1 | The chain monitor as one local HTML file: the dashboard's page (index.html) with its data embedded and a small stand-in for the dashboard runtime (dash.data, … |
| `hp/proto/` | 6 | f64 prototype of the high-precision solver's building blocks (checks the recursions before the Rust port). |
| `hp/python/hpkernel/` | 2 | Driver for the double-double solver: set-up (grid, d/dtheta, phase row), seeds from the f64 solutions, Newton. |
| `hp/review/` | 10 | Review RV2: audit of hp/data/delta_dd.csv against the run files it is built from. |
| `hp/src/` | 23 | Double-double DSS solver kernel. |
| `hp/trackb2/` | 45 | B2's real problem (no manufactured source) solved by plain Newton from a stored full solve resampled to M 8 (stored_start.py), #1154 step 0 … |
| `lean/review/` | 76 | Reads the output of `lean MustFail_*.lean` and reports each `wrong_` theorem without an error, and errors that are not from a wrong statement (unknown … |
| `lean/tools/` | 5 | Write a Krawczyk instance as a Lean file of exact rationals for DSS/Krawczyk.lean (#1077). |
| `matter/sigma_ms/` | 13 | A chain of run_eta.py runs in eps = 1/eta at one M: each coupling seeded by the secant through the two previous states (the first two from a given state and … |
| `matter/sigma_ms/python/sigmams/` | 1 | The sigma-model DSS kernel on multishoot (matter/sigma_ms): Solver and isa. |
| `matter/sigma_ms/review_922/` | 4 | Review of smdriver.newton_band (#922): the reviewer's mutations of the function, run through the author's planted test. |
| `matter/sigma_ms/src/` | 5 | The self-gravitating hedgehog sigma-model's DSS (echoing) critical solution on the multishoot engine. |
| `paper/` | 2 | check_floats.py [--mutate=uncited\|order\|label\|bare\|stale]: the figures and tables of the six papers and how the texts refer to them. |
| `paper/echofree/` | 4 | check_paper.py [--mutate=table\|modes\|bound\|quote\|real\|lean\|poly\|accuracy\|degree]: the numbers printed in main.tex against the files of solver/newmath. |
| `paper/family/` | 3 | check_paper.py [--mutate=NAME \| --selftest]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss. |
| `paper/family/anc/` | 1 | python3 example.py [--mutate=even\|cone\|radius\|period]: print and check the six solutions; exit 1 on a miss. |
| `paper/light/` | 4 | check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss. |
| `paper/lowd/` | 3 | check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss. |
| `paper/math/` | 4 | check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository. |
| `paper/physics/` | 3 | check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository. |
| `proof/` | 7 | check_series_cone.py: the series of an echoing solution at the light cone x = 1, from one periodic function (#1329; proof/A_series_cone.md). |
| `python/rustkernel/` | 1 | Rust port of the DSSSpec multiple-shooting residual F(z) (spec_long.make_long variant with spec_c.freeze_steps step counts). |
| `solver/` | 110 | DSS solver (Python side) |
| `solver/basics/` | 8 | Symbolic checks of the large-D structure of the DSS equations (#1086, notes/LARGE_D_BASICS.md). |
| `solver/beyond_lc/` | 7 | Where the double-double solver matches decides its conditioning: a test on the full equations. |
| `solver/cauchy/` | 14 | ball_slice.py: slices of constant time of a stored echoing solution, against the static ball of static_ball.py (#1326, notes/STATIC_BALL.md). |
| `solver/cauchy/outer_fast/src/` | 3 | The run of `outer_patch.py` from the past light cone to the Cauchy horizon, on multidouble's `Big<N>`. |
| `solver/cauchy/outer_fast/tests/` | 1 |  |
| `solver/complexd/` | 28 | Error of the real branch against N (#1232, criteria.md A22, I1232-dh370): e_N(D) = \|Delta_N - Delta_dd\| for N 32, 48, 64 on the real axis, against the stored … |
| `solver/eeg20/` | 7 | Ecker-Ecker-Grumiller Eq. |
| `solver/eeg_profile/` | 10 | The selection rule's amplitude against the gauge rate's 1/n coefficient (#638; notes/DIRECTION_REVIEW.md 2.4). |
| `solver/factored/` | 19 | How the horizon series amplifies rounding near the order sigma ~ n/2 (#1088, notes/LARGE_D_FACTORED.md section 4). |
| `solver/factored_s/` | 21 | Step 3 of #1126, band 0: the order the slow factor A_0 needs for --bar (1e-64) at form S's last node. |
| `solver/factored_s/connection/` | 4 | #1131 check X1: b_0(a) by the transform of the a = 1 series against the order-N coefficient of a series computed directly at that a (#1129's ampl.py), … |
| `solver/harmony/brownian/` | 32 | Nearest singularity of alpha_max(u) from the Taylor coefficients about u = c (series_center.py b_*.csv), by the differential approximants of sing.py; the … |
| `solver/harmony/dss_explosions/` | 7 | Tables: the kappa = 0 CSS oscillatory mode in D, and the Hopf points kappa_c(D), against Choptuik's Delta(D) (hp/data/delta_all.csv). |
| `solver/harmony/implosion/` | 21 | E_l(lam) for the polar (acoustic) sector, l >= 1, of the linearised self-similar Euler equations about HARMONY's gamma-law profile. |
| `solver/harmony/implosion/nr2/` | 26 | Chebyshev collocation of the polar non-radial system (derive.py) for l >= 1, float64. |
| `solver/harmony/larson_penston/` | 24 | Convert our values to Maeda-Harada's (Q0 = ln(4 pi G t^2 rho_c) = ln(2 rho0), z_s = -1/y*) and Shu's (A = 2C); Richardson-extrapolate the far-field constants … |
| `solver/harmony/magnetism/` | 14 | Symbolic checks for the magnetism/geometric-flow comparison (sympy). |
| `solver/harmony/nlw/` | 10 | Independent check of nlw_ss.py: the spectrum of the same radial problem by Chebyshev collocation (numpy, float64). |
| `solver/harmony/stokes/` | 12 | Homoclinic orbits of saddle-centers: the values eps_n where the oscillating tail of a localized wave vanishes. |
| `solver/independent_eeg_effect/` | 5 | Alternative reading of effect.py's measure: rms over tau in [0, Delta(D)) instead of one period of beta~. |
| `solver/independent_eeg_eq16/` | 2 | Independent check of a write-up on Eq. |
| `solver/independent_eeg_nnlo/` | 3 | Order-by-order check of the large-D series of C. |
| `solver/independent_second_zero/` | 19 | Planted family of issue #214: a Laplace integral over a curved arc, fitted to the data, with a known zero crossing. |
| `solver/inner_amp/` | 72 | Inner Stokes multipliers to high order in the amplitude, in ball arithmetic (python-flint), all harmonics exact. |
| `solver/inner_analytic/` | 5 | Two equivalent forms of the D = infinity inner problem (math paper Prop. |
| `solver/inner_borel/` | 8 | inner_Mconv.py with the late orders of each mode normalized by its exact linear (2F0) form, as agent C suggests: basis_{k,m}(j) = 2^j Gamma(j + a_k - delta/2 … |
| `solver/inner_conv/` | 328 | Independent check of Appendix "Test fields at infinite dimension" (paper/math/main.tex, app:test). |
| `solver/inner_conv/center_map/src/` | 1 | At D = infinity the field equations are a recursion in the powers of u: the harmonics of Y at the center and omega fix every later coefficient. |
| `solver/inner_conv/ladder/src/` | 8 | Newton's iteration for the convergent center series at finite D. |
| `solver/inner_large_d/` | 23 | Where the affine horizon series loses its digits: float64 against double-double, order by order (#1090). |
| `solver/inner_pert/` | 41 | The D = infinity amplitude of the finite-D states against the selection's (agent-comms#54, notes/EEG_PROFILE.md 3.5.1). |
| `solver/inner_stokes/` | 56 | Adaptive winding count of the zeros of the selection multiplier R_1(A, w/w_inf) (issue #995, notes/DIRECTION_REVIEW.md 2.3): excited echoing solutions at D = … |
| `solver/largeD_prop4/` | 3 | Rigorous route to Proposition 4: Euler integral -> Laplace transform in 1/eps -> Watson + Darboux. |
| `solver/lit/` | 8 | Compare bibliographic records against arXiv and INSPIRE (issue #1326). |
| `solver/lit_gaps/` | 5 | How well do Chebyshev polynomials of degree N contain the horizon branch (1 - xi)^sigma on [-1, 1]? (#1089) |
| `solver/lit_gaps_dss/` | 6 | How a constraint violation propagates in two first-order forms of the DSS equations (notes/LIT_GAPS_DSS.md, lead 1). |
| `solver/lowd_form/` | 5 | Is the top band of two solves of one D the solution's? (notes/LOW_D_FORM_S.md, section 4) |
| `solver/lowd_law/` | 11 | Float64 (numpy QR) against double-double (la.lstsq) on the pipeline's own fits, which fit_audit.py cannot see inside: it instruments numpy.linalg.lstsq, … |
| `solver/lowd_sonic/` | 5 | Sideways marching on warped curves through the sonic valley of the low-D states (notes/LOW_D_SONIC.md). |
| `solver/matter/` | 185 | aim_three.py: where a collapse goes that starts next to solution 3 at D = 12, strength and aim tuned together (#1331; notes/AIM_THREE.md). |
| `solver/matter/axi_collapse/src/` | 9 | Twist-free axisymmetric collapse of a massless scalar field on outgoing null cones, for real D = n + 2. |
| `solver/matter/border_second_dd/src/` | 1 | border_second_dd: the evolution of solver/newmath/family_referee.py in double-double, on the fixed schedule of solver/matter/border_second.py (Xe, core, dt … |
| `solver/matter/ellrs/src/` | 7 | ellrs: block 12 (horizon) of the l = 1 mode matrix in double-double, ell_ddm.DDEll's discrete operator in Rust (#1102). |
| `solver/newmath/` | 261 | aim_flow.py: the aim tuning in the flow program (notes/AIM_FLOW.md), built on cascade_dd.py and flow_cascade. |
| `solver/newmath/decay1/` | 3 | aim_fit.py: the approach of a tuned collapse at D 12 to solution 1, from the zeros of solver/matter/data/aim_tune_zeros.csv (#1331; notes/DECAY_SOLUTION1.md). |
| `solver/newmath/family_referee_kernel/src/` | 1 | The evolution of family_referee.py `solve`, in f64 or double-double: h = d_r(r phi) on outgoing cones at D = 4 (Christodoulou 1986) in X = r/R, s = -ln R, on … |
| `solver/newmath/flow_cascade/src/` | 4 | flow_cascade: a copy of flow_period (same solver) with commands that evolve a stored discretely self-similar solution plus modes along its frozen time steps, … |
| `solver/newmath/flow_period/src/` | 6 | flow_period: a discretely self-similar solution is a function H(X) that the flow of `flow.rs` turns into -H after half a period h. |
| `solver/newmath/flow_random/src/` | 3 | flow_random: Newton's method from random starts for a solution whose function H on the light ray returns as -H (or as +H) after a time h of the flow. |
| `solver/newmath/kinkrate/` | 3 | grid_rates.py: do the complex rates that move with the grid sit at one kink exponent per grid? (#1326; notes/KINK_RATE.md) |
| `solver/newmath/polar_period/` | 8 | polar_period: periods at D = 4 from polar slices, in double-double |
| `solver/newmath/polar_period/src/` | 6 | Periods of the spherical Einstein-scalar equations at D = 4 from polar slices. |
| `solver/newmath/review/front_slope/` | 7 | cert_scaled.py: front_slope_cert.py with the r1 term of its right side multiplied by a factor, to see whether the enclosure moves as the center does (#1326 … |
| `solver/proof/` | 258 | The amplitude expansion with the harmonics truncated at \|mu\| <= M (the analogue of the M-harmonic lateral model), to measure order by order how much the … |
| `solver/proof/capd_check/` | 3 | capd_check: an independent CAPD check of the M = 1 certificate |
| `solver/proof/capd_flow/` | 7 | Start sets of capd_flow for the point certificate's path at M harmonics, and the certified state further along the start ray that a run's first leg is … |
| `solver/proof/review/` | 8 | Review check R7 (agent RV): fixed_point.py's maxima over balls, monotonicity in R, and growth with the parameter box. |
| `solver/proof/review_1079/` | 10 | Review of #1079, check 3: every number quoted in the issue's result comments against the raw logs and JSON files. |
| `solver/proof/review_189/` | 6 | Compare capd_m5's enclosures with the stored certificate boxes (#189 review). |
| `solver/proof/review_354/` | 4 | Term-by-term comparison of b3_gevrey_certificate.py's Phi with this review's Phi' (issue #354, step 4). |
| `solver/proof/review_354/discs_m3/` | 4 | Lemma 6b1(3)'s discs: this review's records (disc_m3.py) against the stored rows (lemma6b1_runs_M3_cert), disc by disc (notes/P2_remaining.md 10, step D4). |
| `solver/proof/review_354/sector_m3/` | 7 | (P5) term audit and (P5b) group check of the M = 3 lemma S review (#354), in double precision (a test, not a proof). |
| `solver/proof/review_360/` | 9 | Recount of the covering verdicts of Theorem A(7) (#360, item 6) with its own readers: exact fractions, nothing from capd_flow/, flow_io.py, … |
| `solver/proof/review_365/` | 3 | The weight e^{pi \|mu\| omega / 2} at the arc to the anti-Stokes line (P6_scope.md 9.1, 9.3 item 4; #365). |
| `solver/proof/review_366/` | 5 | Issue #366 review of B8's arc mode (proof/B8_arc_review.md): its scripts and runner. |
| `solver/proof/review_39/` | 9 | A double-precision control of lemma 6a's stored backward enclosure B (#39 review; NOT rigorous). |
| `solver/proof/review_413/` | 1 | Review of #413: a second enclosure of G_slow^-1 that shares no code with lemma6_jump_M.inv_precond, and its comparison with inv_precond's on stored B files. |
| `solver/proof/review_867/` | 4 | Review of fixed_point_M_b.py (#867), check K4: the precision at which the command line reads its point. |
| `solver/proof/review_894/` | 1 | Review of lemma LC's matrix floor (#894): b8m_lc.lipschitz writes every entry of the Lipschitz matrix below --lipfloor (1e-50) as the floor (#891). |
| `solver/proof/review_a3/` | 4 | Review A3, check K3: the inclusions that Theorem A(3) (proof/A_lemmas_M.md sections 6-7) needs between the point certificate's parallelepiped P and the boxes … |
| `solver/proof/review_p2/` | 11 | P2 review: a bound algebra for the independent Lemma LC check (p2_lc.py), written from B8_constants.md sections 3-5 and B_chain.md section 13, not from … |
| `solver/proof/review_p2b/` | 7 | P2b review: the bound algebra used by p2b_lc.py and p2b_lcj.py, written from the statements (B8_constants.md 1.3, 3, 5; B_chain.md 13), not from … |
| `solver/proof/review_p2c/` | 13 | P2c review (#1019): Lemma B5(1) (B5_inner.md sections 1-4) recomputed independently (P2_remaining.md section 6). |
| `solver/proof/review_p6/` | 8 | PC1 of notes/P6_route3_review.md: the review's model against amp_flint.py's own passes and S_at. |
| `solver/quadform/` | 5 | Algebraic approximants of Delta(D) fitted to points: sum_k A_k(eps) Delta^k = 0, eps = 1 / (D - 2). |
| `solver/rt/` | 136 | Half period T of the D = 4 cone-data orbit against the step h of the Lawson-RK4 flow (cone_orbit.py), and the limit h -> 0 from the two smallest steps … |
| `solver/rt/review/` | 9 | d1_check4.py [--mutate]: my own warped-product reduction of Ric = 2 dphi dphi, box phi = 0 in the (tau, xi) gauge of Reiterer-Trubowitz (1203.3766), n = D-2 … |
| `solver/rt/shoot/examples/` | 3 |  |
| `solver/rt/shoot/src/` | 7 | Command line of the RT shooting solver (solver/rt/shoot, the equations in `eqs`). |
| `solver/rt/shoot/tests/` | 3 |  |
| `solver/supercrit/` | 24 | The full coordinate map from this repository's CSS solutions at D = 4 (n = 2) to Brady's homothetic family (P. |
| `src/` | 7 | Rust port of the DSSSpec multiple-shooting residual. |
| `src/simd/` | 3 | Explicit SIMD backends for AVX2 (4 f64 lanes) and NEON (2 lanes), written once over a lane type. |
| `tests/` | 1 | Bindings test: a synthetic production-sized configuration (36 folded tau points, 941 unknowns) must give bitwise the same residual on every backend this CPU … |
| `tests/gmpy2_backend/` | 3 | Run check_numbers.main() with the given arguments and log every value it evaluates. |
| `video/` | 3 | The harmonics of the centre field p1 at two full-system solutions, for the film's scenes on harmonics. |

</details>
<!-- /folders -->

### Limits

<details>
<summary>What the kernel does not do</summary>

- The Python solver, scans and fits live in `solver/` (see `solver/README.md`).
- `jacobian` and `mode_matrix` use plain loops (no explicit SIMD) and the parity-folded layout's
  generic path; the residual itself uses the SIMD backends.
- Only the long-horizon-series variant with frozen RK4 step counts is ported.
- Complex-step evaluation uses plain loops, without explicit SIMD.
- The kernel is compiled for three sizes of the parity-folded τ grid, nh ≤ 40, 72 and 96 lanes (`Ctx<40>`, `Ctx<72>`,
  `Ctx<96>`; nh = N/2 with N = 4⌈(3kc + 2)/4⌉), so kc ≤ 63; kc 49–63 run padded to 96 lanes. Larger kc needs another
  size (for example `Ctx<128>` with `MAXV = 16` in `src/avx512.rs`). Adding the 96-lane size left the 40- and
  72-lane results bitwise identical (residuals on all backends and thread counts, and the exact Jacobian).

</details>

[^17]: R. E. Wengert, Commun. ACM 7, 463 (1964) (forward-mode automatic differentiation).
[^18]: D. D. Morrison, J. D. Riley and J. F. Zancanaro, Commun. ACM 5, 613 (1962), doi:10.1145/355580.369128.
[^19]: E. Anderson et al., *LAPACK Users' Guide*, 3rd ed., SIAM (1999) (the getf2 and blocked getrf factorizations).
