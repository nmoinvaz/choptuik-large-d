# ℓ = 1 eigenvalues by global Chebyshev–Fourier collocation (#1116): design and results

The code is `solver/matter/ell_coll.py`. Raw output is in `I1116-mac/` and `I1116-macm3/` of the raw-data repository.
Sections 1–6 were written before the runs they plan; each criterion is dated where it was added. Section 7 has the
results, section 8 what this method shares with the shooting path, section 9 the issue's acceptance, and section 10
proposed text for `matter/ELL.md`.

## 1. The problem

The background is a DSS solution z of `DSSEll` (ℓ = 1, harmonics k ≤ k_c, parities p, m, ψ odd and a, c even). A
perturbation δy = e^{λτ} v(τ, x) with v periodic, of the background's parity and with Δ fixed, obeys the linearized
5-field system. The τ-derivative enters only the p and m equations, as ∂_τ → ∂_τ + λ. So λ enters linearly, and the
discrete problem is a generalized eigenproblem A v = λ B v. B is singular: it has no rows for a, c, ψ or for the
boundary rows.

**τ.** The τ discretization is `DSSEll`'s: Galerkin truncation to k ≤ k_c with the parity's harmonics, products formed
on its N-point grid (N = 4⌈(3k_c + 2)/4⌉) and truncated after every right-hand side. Per x point, the unknowns are
b = 3(k_c + 1) + 2k_c real coefficients. The transforms are written anew; they share no code with `spec.py`.

**x, interior.** E Chebyshev–Lobatto elements of degree P on [0, x_T], x_T = 1 − u_L, with shared interface values.
The equations are the divided form y_x = T f(x, y) of `DSSEll.rhs`, linearized analytically and collocated per field:
- p at each element's points 0 … P−1. Its information comes from the horizon.
- m, a, c, ψ at points 1 … P.

**x = 0** (multiplied forms; x = 0 is a regular singular point):
- The rows of x·E_a, x·E_p and x·E_m at x = 0 give δa(0) = 0 and δp(0) = δm(0) = 0. The second solution, x^(−n), is
  not a polynomial, so the basis excludes it.
- ψ's row at x = 0 is replaced by the constraint K = 0, which at the centre reads (δp − δm)_x(0) = 0. K is
  x-independent, so this one row imposes it everywhere. Without it the matrix is singular at every λ
  (`toy/flat_rows.log`, scheme `all`: σ_min/σ_max ≈ 1e-19).
- c has no row at x = 0. Its row there is a multiple of a's, and its condition is δc(1) = 0 (c = 1 on the horizon).

**x ∈ [x_T, 1], the horizon element.** This is the regular horizon series to order K. Its unknowns are the Taylor
coefficients in u = 1 − x, scaled by u_L^j. Its rows are the linearized recursion: p at orders 0 … K, and m, a, c, ψ at
orders 0 … K−1. Its free data are δm, δa, δψ at x = 1, with δc_0 = 0. Five continuity rows join it at x_T. The
background's own series coefficients enter the recursion. The rows are triangular in the order, so solves eliminate
the element by recursion. Only the map Y from free data to coefficients is stored. That is (K + 1) b × (2k_c + 2 +
k_c), at most 0.15 GB at k_c 127.

**Why the horizon element is needed** (toys, `I1116-mac/toy/`, raw 814868ff7). The second horizon solution is
p ~ u^μ, with μ = (n/2 − 1 − C₁ − λ − ikω)/(1 + C₁) and C₁ = −c_x(τ, 1). For non-integer μ with Re μ > 0 it is
bounded and C^⌊Re μ⌋. Polynomials approximate it, and plain collocation loses the horizon condition. On a flat
background, where the exact spectrum is λ = −(ℓ + j), plain collocation recovers none of −1 … −5, and at n = 14.3
σ_min/σ_max is 1e-18 at a non-eigenvalue. With the horizon element the errors are 1e-13 to 3e-8 at u_L 0.2. The
condition that separates the two solutions has strength about u_L^Re μ. At n = 21.3 it fails with u_L 0.05
(0.05^10.6 ≈ 1e-14) and works with u_L 0.2.

**Eigenvalues.** Shift-invert Arnoldi (ARPACK) is applied to C = (A − σB)^{-1}B, whose eigenvalues are 1/(λ − σ).
The solve uses a sparse LU of the Chebyshev part bordered by the horizon map (SuperLU), with the horizon element
eliminated by its recursion. For each eigenvalue the code reports:
- the residual ‖(A − λB)v‖ / (‖A‖‖v‖);
- the eigenvalue condition ‖w‖‖v‖/|wᵀBv|, with w from the transposed solve;
- the harmonic spectrum of v: the norm of each harmonic k over x, per field.

## 2. What this code shares with the shooting path

- the equations (`ell_equations.py`, checked symbolically);
- the background state z;
- `DSSEll`'s maps, which evaluate that state between its nodes: the centre series to x₀, its RK4 steps from the
  nodes, and its horizon series. This gives the background at the Chebyshev points and the background's Taylor
  coefficients at x = 1.

Nothing else: not the mode matrix, its blocks, the determinant, `ell_orth`'s matching or `ell_eigs`' contour. The
τ transforms, the operator, its boundary rows, the horizon recursion of the perturbation, the solver and the
eigensolver are new code.

## 3. Sizes

The x resolution is set by the outgoing (m) wave of the top harmonic, whose wavenumber is k_c ω/(x + c). Across
[0, 1] it makes 26, 41 and 80 wavelengths at k_c 31 (D 10.5), 55 (D 16) and 127 (D 23) (`I1116-mac/diag/phase.log`).
At 6 to 10 points per wavelength, that is N_x ≈ 200 to 300, 300 to 450 and 600 to 900. The memory below assumes
float64 and the banded fill of an LU in x order, 16 N_x P b² bytes.

| k_c | b | N_x | P | unknowns | local τ blocks (GB) | LU fill (GB) | horizon map Y (GB) |
|---|---|---|---|---|---|---|---|
| 31 | 158 | 200 | 8 | 31,600 | 0.04 | 0.6 | 0.01 |
| 31 | 158 | 300 | 12 | 47,400 | 0.06 | 1.3 | 0.01 |
| 55 | 278 | 300 | 8 | 83,400 | 0.17 | 2.8 | 0.02 |
| 55 | 278 | 450 | 12 | 125,100 | 0.26 | 6.2 | 0.02 |
| 127 | 638 | 600 | 8 | 382,800 | 1.82 | 29.1 | 0.15 |
| 127 | 638 | 900 | 12 | 574,200 | 2.73 | 65.5 | 0.15 |

So k_c 31 and 55 fit on macm3 (21 GB free). k_c 127 needs 30 to 65 GB in this layout. That is more than macm3 has,
and dh610's 62 GB at the upper end.

## 4. What limits the horizon at large D (measured on the states)

The background's horizon series converges to a radius R (`I1116-mac/diag/hradius.log`: the smallest |c_k|^(−1/k) over the five fields at k = 60). The
sign pattern of its coefficients (+ + − −, period 4 in k) puts the nearest singularities at u ≈ ±iR, off the real
axis (`hsing_d23.log`). So the horizon element must have u_L < R. The separation strength is u_L^Re μ, with Re μ at
λ near λ₁:

| state | R | 1 + C₁ (mean) | Re μ near λ₁ | u_L | u_L^Re μ |
|---|---|---|---|---|---|
| k_c 31, D 10.5 | 0.25 | 0.825 | 0.7 | 0.13 | 0.24 |
| k_c 55, D 16 | 0.17 | 0.835 | 4.7 | 0.09 | 1e-5 |
| k_c 127, D 23 | 0.087 | 0.984 | 9.6 | 0.06 | 2e-12 |

At D 23 the eigen-condition at the horizon is weak in float64, whatever the method. A shooting matching at u = 0.1
sees the same factor, 0.1^9.6 ≈ 3e-10. This collocation can at best match the shooting there, unless the horizon
element runs in higher precision.

## 5. Pass criteria (written before any real-state run)

1. **Planted, flat background** (a = 1, c = 1, p = m = ψ = 0), through the same assembly at k_c 7, n = 14.3 and 21.3.
   The eigenvalues in the box −5.5 < Re λ < 0.5, |Im λ| < 1.5ω are exactly −(1 + j) − ikω, for j = 0 … 4 and every
   odd |k| ≤ 1. Each is within 1e-8, and nothing else lies in the box.
   - Control `--mutate=plain`: the horizon element is replaced by collocation at x = 1. It must fail the bar.
   - Control `--mutate=noK`: ψ's x = 0 row is restored in place of K. It must fail the bar.
   - Added after the first planted runs, before any real-state run. The pencil must be regular: σ_min/σ_max of
     A − λB is at least 1e-10 at three non-eigenvalues (the same assembly at k_c 1, dense SVD). Without this bar
     `noK` passed at n = 14.3 (max error 2e-12). Its K-mode is a common null vector of A and B, so the pencil is
     singular (σ_min/σ_max 5e-18), but shift-invert still returns the planted values.
2. **Translation mode** on a real background. λ = 0 is an exact eigenvalue of the continuous problem
   (v = ∂_τ y). It is reported with its distance from 0. That distance measures how far the evaluated background is
   from a solution of this discretization. It is not judged.
3. **k_c 31, D 10.5** (`I1025-mac/out/sol_l1kc31r1025_D10.5000.npy`, κ 0.7):
   - λ₁ converges in N_x: two resolutions 1.5× apart agree to 1e-9. This is the Chebyshev convergence bar.
   - The difference from the shooting root of the same state, 2.873007316352 (`ell_orth.py`, double-double block 12;
     det M root), is reported. No κ series exists at k_c 31, so this compares a κ 0.7 shooting value with an
     x-converged one.
4. **k_c 55, D 16** (K35 and chord-all, κ 0.35):
   - λ₁ converges in N_x to 1e-9.
   - Against the κ-extrapolated shooting value r₀ = 2.24494752: PASS if |λ₁ − r₀| ≤ |root(K35) − r₀| = 2.0e-6, that
     is, if the x-converged value on K35's background is at least as close to r₀ as the shooting at κ 0.35. A larger
     difference is reported as a discrepancy.
   - **Two states:** |λ₁(K35) − λ₁(chord-all)| ≤ 1e-8. det M's roots differ by ≥ 3.4e-3 there, and `ell_orth`'s by
     6.6e-10. If this fails, the global eigenvalue carries the strong-band sensitivity itself.
5. **k_c 127, D 23** (R0): the eigenvalues in the disc |λ − 0.08| < 0.06, each with its residual, condition number and
   harmonic spectrum (decaying in k, or peaked near k_c). If the sizes block it, the blocking size with its memory
   figures.

## 6. The k_c 127 run: plan and pass criteria (written before it runs; t5 assigns the machine)

**Code.** The condensed horizon element (`eig --condensed=1`; classes `HorizonRec` and `Condensed`). The horizon rows
are solved order by order, and only the map Y from the free data is kept. The Chebyshev part is factored with Y as a
dense border. At k_c 31, 81 points it gives the explicit assembly's λ₁ to every printed digit, 2.873006899400, with
19 million nonzeros in the LU against 65 million and 0.68 GB peak against 2.4 GB. Its condition number is that of
the reduced problem M(λ)u = 0: z from transposed solves, M′ from a complex step in λ through the horizon recursion.
On the same k_c 31 eigenvalue it gives 7.9e4, against the full pencil's 8.2e4.

**Settings.**
- R0: `I1101-dh170/in/sol_l1kc127k070w2_D23.0000.npy` (90d3e655, record d1a3a641).
- u_L 0.06 and K 100, so (u_L/R)^K ≈ 7e-17; σ 0.08, nev 10, P 12.
- If time allows, R2 (25ba3a91, record 9111bfca) on the same settings.

**Memory model**, measured at k_c 31 (condensed): the LU holds 9.4 b² nonzeros per point and A about 1 b², at 12 bytes
each. At b = 638 that is about 51 MB per point: 13 GB at 250 points and 23 GB at 450.

**Pilot.** E 20, P 12 (241 points) on the assigned machine: nice 10, threads as t5 sets, a 3 h wall cap (perl alarm).
Its peak RSS per point replaces the model.

**Main run.** The largest E at P 12 whose predicted peak is at most 0.8 of the machine's free memory, with an 8 h cap.
The size is chosen before the run. Nothing watches memory and kills the process.

**Pass criteria.**
1. The pilot finishes inside its cap, with its assembly, LU and Arnoldi lines in the log. Otherwise the blocking
   stage and its memory are the result.
2. Every reported eigenvalue has relative residual ≤ 1e-10.
3. The translation mode appears near λ = 0, and its distance from 0 is reported.
4. Pilot and main run are compared eigenvalue by eigenvalue in the disc |λ − 0.08| < 0.06. The main run's λ₁ is
   quoted with max(|λ_main − λ_pilot|, the float64 bound) as its uncertainty, an estimate and not an enclosure. The
   float64 bound is stated in §7 from the k_c 55 condition numbers before the k_c 127 run.
5. For #1112: det M's roots are 0.0456 for R0 (κ 0.7) and 0.1178 for R2 (κ 0.35). #1112's cases (iii) and (iv)
   (t5, 22:18 UTC, added here before any k_c 127 run) show that the root follows the RK map, not the state. R2
   chord-re-solved onto R0's map has root 0.04529, and R2 on its own map 0.11781. This collocation does not use the
   map's operator: it evaluates each state between its nodes at 4 times the map's step density and discretizes the
   perturbation spectrally. So:
   - The collocation λ₁ on R0's background is compared with both roots, and a value good to 1e-3 is read against
     them.
   - If R2 also runs, |λ₁(R0) − λ₁(R2)| is the backgrounds' own effect. If it is under 1e-3 while det M's roots
     differ by 0.072, the shooting scatter belongs to the map's operator, and the collocation value is the candidate
     for the κ → 0 eigenvalue. If it is about 0.07, the backgrounds themselves differ by that much in effect, and
     the collocation inherits it.
6. Each eigenvalue's harmonic spectrum is reported: decaying in k, or peaked near k_c.

**Pilot on macm3** (t5, 2026-11-28, written before it runs). It runs after the k_c 55 series: 3 threads, nice 10, a 3 h
cap for the pair. It starts only when macm3 shows at least 17 GB free; `vm_stat` and `memory_pressure` are logged every
60 s beside it, and nothing watches memory to kill anything. Two runs on R0, condensed, P 12, u_L 0.06, K 100,
σ 0.08, nev 10: E 16 (193 points, about 12 GB by the model) and then E 20 (241 points, about 15 GB).

What 241 points can show:
- That the k_c 127 problem runs at this size: memory per point and time, to size the main run.
- Whether the two known eigenvalues appear: the translation mode at λ = 0 and the gauge mode at R0's mean of
  1 − c_x(1), 0.9836 (`I1116-mac/diag/hradius.log`). At k_c 31 the gauge mode came out at that mean (0.825080 against
  0.8250). At 25 points neither appeared.
- The eigenvalues in the disc |λ − 0.08| < 0.06, with residuals, the reduced-problem condition and harmonic spectra.
- How far λ₁ moves from 193 to 241 points.

What it cannot show: convergence in N_x. 241 points give about 3 points per wavelength of the top harmonic (80
wavelengths), and the convergence bar needs at least 450. Nor R2's value, nor a final reading for #1112.

Pass criteria:
- P-a: both runs finish inside the cap; peak RSS per point reported.
- P-b: every reported eigenvalue has relative residual ≤ 1e-10.
- P-c: the translation mode within 1e-3 of 0 and the gauge mode within 1e-3 of 0.9836. If either is missing, the
  pilot is under-resolved, and no eigenvalue is read against #1112.
- P-d: if P-c holds and |λ₁(241) − λ₁(193)| < 1e-3, λ₁ is compared with 0.0456 and 0.1178 as a provisional,
  unconverged reading. Otherwise the pilot reads nothing about #1112.

### 6.1 After the first k_c 55 results (each entry written before the runs it plans)

**The pilot is withdrawn** (t5, 2026-11-29 01:2x UTC), before it ran. At k_c 55 every run fits one model: λ₁ moves by
about (background mismatch at x_T) / (horizon strength u_L^Re μ). The state's horizon series and its RK continuation
meet at x_T with a mismatch that grows quickly with u_L (`series_vs_rk_k35.log`), and the strength is small. On R0's
background at D 23 the series is valid only to u 0.07 (`series_vs_rk_r0.log`), so the strength is at most 8e-12
against a mismatch of 5.6e-11. λ₁ would be uncertain at order 1, and the pilot could not settle #1112.

**The route instead.** Re-solve the background in this discretization (`resolve`), so that it is consistent across
x_T, and use the mapped horizon element, which allows U ≈ 0.2 at D 23 (strength about 2e-7). λ₁ then belongs to the
collocation's own background, not to the shooting state's. That is part of what makes it independent of the
shooting path: what is shared becomes the state as Newton's starting point only. The re-solve moves the background
along Δ's weak valley, and each re-solve reports that move.

**k_c 55 junction test** (written before it runs). K35 re-solved at 193 points (explicit), with the horizon element
in u at u_L 0.10 (K 60) and in ζ at U 0.16 (R_m 0.15, K 80). On the state's background the analogous pair differs by
5e-4 to 1.9e-3.
- J1: both re-solves converge, to max|R| ≤ 1e-11 or a stall below 1e-10.
- J2: |λ₁(u, 0.10) − λ₁(ζ, 0.16)| ≤ 1e-7. If this fails, the mismatch model is wrong or the re-solve does not
  remove the mismatch, and the route is not taken to k_c 127.
- Reported: each re-solve's Δ − Δ(K35), λ₁ − r₀, and λ₁ − λ₁ on the state's background at the same mesh.

**The k_c 127 run on win2** (plan and criteria written before it runs; it starts only if the junction test passes
J2, and only on t5's word after win2's hp build). Up to 10 threads at Normal priority and 50 GB, started by WMI
`Win32_Process.Create` from a `.cmd` with `OPENBLAS_CORETYPE=Haswell` (AGENTS.md's OpenBLAS pitfall), raw output in
`I1116-win2/`.
- States: R0 (90d3e655, κ 0.7) and R2 (25ba3a91, κ 0.35), each re-solved in this discretization (`resolve
  --condensed=1`) with the ζ-element: R_m 0.08, U 0.2, K 120. That gives ζ_U ≈ 0.68 against ζ ≈ 0.92 for the centre's
  singular point, a ratio of 0.73, and strength 0.2^9.6 ≈ 2e-7.
- Sizes: E 20 (241 points, about 13 GB by the measured 10 b² nonzeros per point), then E 37 (445 points, about 25 GB).
  P 12, σ 0.08, nev 10. Wall caps 4 h and 8 h.
- W1: each Newton converges (max|R| ≤ 1e-11, or a stall below 1e-10). Δ − Δ(state) is reported. It is a move along
  the weak valley, not an error.
- W2: R0 and R2 re-solved on one mesh are two starting points of one discrete problem. Their re-solved Δ and λ₁ are
  reported side by side. If they differ by more than the 241 → 445-point change, Newton has landed at different
  points of the weak valley, and that difference is λ₁'s valley uncertainty.
- W3: every reported eigenvalue has relative residual ≤ 1e-10. The translation mode appears within 1e-3 of 0. The
  eigenvalues in |λ − 0.08| < 0.06 are listed with their reduced condition and harmonic spectra.
- W4: λ₁ is quoted with max(|λ(445) − λ(241)|, |λ(R0) − λ(R2)|, 2e-14 × condition) as its uncertainty (an estimate,
  not an enclosure). The last term is the float64 rounding level measured at k_c 55.
- W5, for #1112: λ₁ is read against R0's det M root 0.0456 and R2's 0.1178 only if the W4 uncertainty is below 1e-3.

**N_x on a re-solved background** (k_c 55, written before it runs). On K35's own background at u_L 0.10, λ₁ steps by
−2.6e-8, +1.45e-7 and +5.0e-7 over 385, 577, 673 and 769 points. A second shift at 769 points changes λ₁ by only
8.3e-11, so the steps are deterministic and not rounding. K35 is re-solved (condensed Newton) at u_L 0.10 on 385,
577 and 769 points.
- J3: |λ₁(577) − λ₁(385)| and |λ₁(769) − λ₁(577)| ≤ 1e-8. If so, the drift was the junction mismatch, and a
  consistent background removes it. If not, the drift is intrinsic at strength 2e-5: the second horizon solution
  enters as N_x grows, and k_c 127 then needs U's strength well above that.

## 7. Results (numerical evidence)

Raw folders and commits: `I1116-mac/` (toys 814868ff7, planted f77eb76ec, checks 2b8d43787, diagnostics up to
7d0993446) and `I1116-macm3/` (`kc31/` 02862bb7a, `kc55/` 48aafc1ff, `kc55d/`, `kc55z/`, `psmin/`, `kc55r/` ee4a8472c).
Each number below is in a log there, with its table (`table.md`, from `tables.py`).

**Checks (§5.1).**
- Planted flat spectrum: PASS at n 14.3 and 21.3, both in u (max errors 5e-12 and 2.5e-9) and in the mapped
  variable ζ (8e-11 and 6e-10), with no extra eigenvalue and the pencil regular. Both controls fail, as they must:
  `plain` (errors about 4, 34–40 extra) and `noK` (singular pencil, σ_min/σ_max 5e-18 to 1e-18).
- The linearization agrees with complex steps of the nonlinear residual to 1e-14 in every row family, at k_c 31 and
  k_c 55. Its control `lin` fails (8.8e-7).
- The condensed path reproduces the explicit one: λ₁ to every printed digit at k_c 31, and the background re-solve's
  Newton iterates (Δ to 2e-11, λ₁ to 7e-11).

**k_c 31, D 10.5, on the state's background (§5.3): converged.**

| points | λ₁ | condition |
|---|---|---|
| 193 | 2.873006905372 | 3.6e5 |
| 289 | 2.873006904930 | 6.6e5 |
| 385 | 2.873006904952 | 1.0e6 |
| 385 (P 16) | 2.873006905112 | 1.4e6 |

- 289 → 385 points moves λ₁ by 2.2e-11, and P 12 against P 16 by 1.6e-10. PASS.
- The shooting root of the same state, 2.873007316352 (κ 0.7), is 4.11e-7 higher.
- The gauge mode lies at the state's mean of 1 − c_x(1) (0.825080 against 0.8250). The translation mode's residual is
  2e-8.
- u_L 0.08 to 0.16 moves λ₁ by 1.7e-8.

**k_c 55, D 16, on K35's and chord-all's backgrounds (§5.4).**

*The horizon junction decides it.* The horizon's second solution has Re μ ≈ 4.7, so the horizon element excludes it
with strength U^4.7. At the junction x_T the background's horizon series meets its RK continuation with a mismatch.
RK is converged to 1e-14, and the series agrees with it only to u ≈ 0.10 (5e-12 at 0.10, 6.8e-9 at 0.12;
`series_vs_rk_k35.log`). λ₁ moves by about mismatch/strength. At 385 points:

| horizon element | mismatch at x_T | strength | λ₁ | λ₁ − r₀ |
|---|---|---|---|---|
| u, u_L 0.06 | — | 2e-6 | 2.244881820143 | −6.6e-5 |
| u, u_L 0.08 | — | 7e-6 | 2.244916897683 | −3.1e-5 |
| u, u_L 0.10 | 5e-12 | 2e-5 | 2.244947355895 | −1.6e-7 |
| u, u_L 0.12 | 6.8e-9 | 5e-5 | 2.245255988693 | +3.1e-4 |
| ζ, U 0.10 | 3.4e-12 | 2e-5 | 2.244947355231 | −1.6e-7 |
| ζ, U 0.14 | 2.7e-8 | 1e-4 | 2.245451065637 | +5.0e-4 |
| ζ, U 0.18 | 2.8e-7 | 3.2e-4 | 2.246846248079 | +1.9e-3 |

At u_L 0.08, λ₁ also drifts with N_x: 2.2448814, 2.2448941, 2.2449169, 2.2449380, 2.2449536 over 193 to 769 points.
The eigenvector's top harmonic grows from 1e-4 to 1.4e-3.

*u_L 0.10, both states:*

| points (E, P) | λ₁ (K35) | λ₁ (chord-all) | chord-all − K35 | condition (reduced) |
|---|---|---|---|---|
| 385 (32, 12) | 2.244947355895 | 2.244947356268 | +3.7e-10 | 3.1e7 |
| 577 (48, 12) | 2.244947329871 | 2.244947323694 | −6.2e-9 | 2.8e8 |
| 673 (56, 12) | 2.244947474871 | — | — | 9.2e8 |
| 769 (64, 12) | 2.244947978074 | 2.244948009478 | +3.1e-8 | 2.7e9 |
| 769 (64, 12), σ 2.26 | 2.244947977991 | — | — | 2.7e9 |
| 769 (48, 16) | 2.244948169438 | — | — | 5.6e9 |

- The plateau at 385–577 points is **λ₁ = 2.24494734 ± 3e-8**, the full spread over N_x and the two states (mean
  2.2449473414, spread 3.3e-8).
- Beyond 577 points λ₁ rises again, by up to 6.5e-7 at 769 points. That rise is deterministic: another shift changes
  λ₁ by 8.3e-11. It has the size of mismatch/strength (1.7e-7). N_x convergence to 1e-9 is not reached.

*Beside the shooting values:*

| method, background | λ₁ | − r₀ |
|---|---|---|
| this collocation, K35 and chord-all, u_L 0.10, 385–577 points (spread over N_x and states) | 2.24494734 ± 3e-8 | −1.8e-7 |
| tail-drop matching (`ell_orth`), K35, κ 0.35 | 2.2449455100 | −2.0e-6 |
| tail-drop matching, chord-all (K35's map) | 2.2449455094 | −2.0e-6 |
| tail-drop κ extrapolation r₀ (#1111, κ 0.70–0.25) | 2.24494752 | 0 |
| det M (#1101 hybrid), K35 | 2.24897 | +4.0e-3 |
| det M, chord-all | in (2.2416, 2.2456) | |

The collocation on K35's own background lies 1.83e-6 above the shooting root of that state and 1.8e-7 below r₀. So
the spectral x-discretization of the perturbation removes most of the κ 0.35 shooting's error. The remaining
1.8e-7 includes K35's own κ 0.35 background error, which this method keeps.

*The ladder appears in the global discretization too.* The reduced problem's σ_min/σ_max (`psmin`; k_c 55: K35, 385
points, u_L 0.10; k_c 31: 289 points):

| z | 0 | 0.4 | 0.83 | 2.0 | 2.2449 | 2.5 | 2.873 |
|---|---|---|---|---|---|---|---|
| k_c 55 | 1.3e-15 | 4.1e-15 | 1.3e-14 | 2.7e-13 | 4.2e-13 | 8.5e-13 | — |
| k_c 31 | 4.5e-13 | 4.7e-10 | 4.3e-13 | 2.7e-8 | — | 6.7e-8 | 4.2e-14 |

At k_c 55 there are near-solutions at 1e-13 to 1e-15 for every real z. That is #1116's premise failing: the
decaying-mode ladder enters a global basis as well. Near λ₁ the smallest singular value is no smaller than away
from it, as for det M (ELL_ORTH). Shift-invert Arnoldi still separates λ₁, because it does not multiply every small
singular value into its answer the way the determinant does.

*A background re-solved in this discretization is out of reach at D 16.* Newton from K35 (u_L 0.10, 193 points)
diverges from its first step: |R| goes 3.9e-7, 14, 2e4, 5e37, NaN, and Δ jumps from 1.0017134 to 1.0587. This is Δ's
weak selection. ELL.md §6 measures |dΔ/dF| growing about fivefold per unit D from 3.8e5 at D 9. At k_c 31, D 10.5
the same re-solve converges, but its Δ moves by +1.07e-5 along the weak valley and λ₁ by −6.1e-5 (81 points;
`deltasplit` traces 96% of the shift to the 3e-11 residual of the continuity rows at x_T).

**k_c 127, D 23 (§5.5): blocked, by the horizon condition rather than by size.**
- R0's horizon series agrees with its RK continuation only to u 0.07 (5.6e-11; `series_vs_rk_r0.log`).
- Re μ ≈ 9.6 there, so the strength is at most 0.07^9.6 ≈ 8e-12, smaller than the mismatch. By the k_c 55 model λ₁
  would be uncertain at order 1, which is no answer to #1112 (R0 0.0456 against R2 0.1178).
- A stronger element (ζ, U ≈ 0.2, strength 2e-7; planted test passed) needs a background consistent beyond u 0.07,
  that is, one re-solved in this discretization. That fails already at D 16. The pilot was withdrawn before it ran.
- Memory is not the block. The measured LU fill at k_c 127 is 10 b² nonzeros per point (smoke test, 25 points), so
  241 points need about 13 GB and 445 points about 25 GB, within win2's 50 GB.

## 8. What the two methods share, and what they do not

Shared:
- the field equations (`ell_equations.py`, checked symbolically);
- the background state z (node states, centre and horizon data);
- `DSSEll`'s maps that continue z between its nodes: the centre series, its RK4 steps from each node (at 4 times the
  frozen density) and its horizon series. The horizon series supplies the background's Taylor coefficients in
  u-mode; in ζ-mode they come from this code's own Newton on the horizon rows.

Not shared: the τ transforms; the linearized operator; the x discretization (Chebyshev elements and an analytic
horizon element, against RK4 multiple shooting with series at both ends); the regularity and constraint rows (K at
the centre, the horizon recursion); the solver (sparse LU with shift-invert Arnoldi, against a determinant or the
tail-drop matching); and the diagnostics (eigenvalue condition, pseudospectrum, harmonic profiles).

The re-solve route would have reduced what is shared to the state as Newton's starting point, so that λ₁ would
belong to the collocation's own background. The weak selection rules that out at D 16 and above.

## 9. The issue's acceptance

| item | result | verdict |
|---|---|---|
| the planted spectrum recovered, its control fails | errors ≤ 2.5e-9 (u) and ≤ 6e-10 (ζ); `plain` and `noK` fail | PASS |
| k_c 55 within the Chebyshev convergence bar of the shooting value, or the discrepancy reported | plateau 2.24494734 ± 3e-8, 1.8e-7 from r₀ (§5.4 bar 2.0e-6: PASS); N_x convergence to 1e-9 not reached; beyond 577 points a deterministic rise up to 6.5e-7 from the horizon junction | discrepancy reported |
| a stated result at k_c 127, or the size that blocks it, with memory figures | blocked by the horizon condition's strength (≤ 8e-12) against the background's junction mismatch (5.6e-11), not by size (25 GB at 445 points) | the block stated |
| the two states at k_c 55 (§5.4) | 3.7e-10 and 6.2e-9 at 385 and 577 points (bar 1e-8); det M ≥ 3.4e-3 | PASS |

## 10. Proposed text for matter/ELL.md §6 (not applied)

**An independent check by global collocation (#1116, `ell_coll.py`, raw `I1116-mac/` and `I1116-macm3/`, numerical
evidence).** Chebyshev elements in x and DSSEll's Fourier truncation in τ discretize the linearized ℓ = 1 operator on
a shooting state's background. An analytic horizon element (the regular series) excludes the horizon's second
solution p ~ u^μ. At k_c 31, D 10.5 λ₁ converges in N_x to 2e-10 (2.8730069050), 4.1e-7 below the κ 0.7 shooting
root of the same state. At k_c 55, D 16 the horizon condition is weak (strength u^4.7), and λ₁ moves by about the
background's junction mismatch divided by that strength. With the element at u_L 0.10, where the state's float64
series is still valid, λ₁ = 2.24494734 ± 3e-8 (spread over 385–577 points and two states). That is 1.8e-7 below the
tail-drop κ extrapolation r₀ = 2.24494752 and 1.8e-6 above K35's own shooting root. K35 and chord-all agree to ≤
6.2e-9, against det M's ≥ 3.4e-3. Beyond 577 points λ₁ rises again by up to 6.5e-7 (deterministic), so it is not
converged in N_x to better than that. The global discretization has near-solutions at σ_min/σ_max 1e-13 to 1e-15
for every real z at k_c 55, the ladder of §6. An eigensolver separates λ₁ from them, and a determinant does not. At
k_c 127, D 23 the method is blocked: the state's horizon series is valid only to u 0.07, a strength of 8e-12
against a mismatch of 5.6e-11. Re-solving the background in the collocation's own discretization would remove the
mismatch, but its Newton diverges along Δ's weak valley already at D 16.
