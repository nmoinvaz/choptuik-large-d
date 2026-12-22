# Layer A beyond one harmonic: the point certificate for the M = 3 and M = 5 inner zeros

This note is the analogue of [A_certify.md](A_certify.md) §9–10 for the truncations with more than one harmonic:
validated integration plus one Krawczyk test, giving "exactly one simple zero of the jump function in an explicit
box". The analytic lemmas that turn the point certificate into the statement about the selection condition (the
analogues of lemmas S, 6a and 6b of A_certify.md §11–12) are not part of this note; the M-harmonic start-value fixed
point is being written separately (`solver/proof/fixed_point_M.py`, notes in `proof/A_lemmas_M.md`). Written by Claude
(Anthropic) under Nathan Moinvaziri's direction; its M = 3 certificate is reviewed independently in
[A_M_review.md](A_M_review.md).

**Status.** M = 1: this code path reproduces Theorem A(M = 1)'s box (§6.1). M = 3: **certified**, assuming Braaksma's
theorem, on a parallelepiped of outer half-width 10⁻¹⁰ (§6.2). Its start data are proved in the run by the M-harmonic
start-value lemma `fixed_point_M.start_data_M` (§6.2). M = 5: **not certified by this note's first-order code**. The
centre is refined (numerical evidence), but the four box runs of §7 on the local machine all failed: at h = 3×10⁻¹¹ and
10⁻¹² (twice) the derivative radius grew past order one on the arc, and the one run that finished (h = 10⁻¹³) fails the
Krawczyk test (margins −13.8, −12.3, +0.36, +0.37, −487, −483; `logs/A_M_krawczyk_M5_1e-13.log`). The design change of
§7, a second-order chart with C² enclosures, is [A_M2.md](A_M2.md): with it M = 5 is **certified** (given the same lemma
and Braaksma's theorem; the new code reviewed in [A_M2_review.md](A_M2_review.md)) on a curved parallelepiped of outer
half-width 10⁻¹⁰ (A_M2.md §6.4). An independent review ([A_M_review.md](A_M_review.md)) confirms the M = 3 certificate.
With lemma 6a run on this certificate's state box (ρ₆ₐ = 0.034) and the other lemmas of [A_lemmas_M.md](A_lemmas_M.md),
**Theorem A(3) is certified** (A_lemmas_M.md §7).

Code: [`solver/proof/certify_M.py`](../solver/proof/certify_M.py) (driver, the Krawczyk test, refinement, controls),
[`certify_M_lohner.py`](../solver/proof/certify_M_lohner.py) (the runs),
[`certify_M_sys.py`](../solver/proof/certify_M_sys.py) (the M-harmonic system, path legs, formal series with parameter
jets, placeholder start values, self-test). Data and logs: `solver/proof/data/A_M_*`, `solver/proof/logs/A_M_*`.

Contents

- [1. The function and what is certified](#1-the-function-and-what-is-certified)
- [2. Design: the Schur-corrected Krawczyk test in a tilted box](#2-design-the-schur-corrected-krawczyk-test-in-a-tilted-box)
- [3. The runs](#3-the-runs)
- [4. The M = 1 case as a special case](#4-the-m--1-case-as-a-special-case)
- [5. Controls, written down before the runs](#5-controls-written-down-before-the-runs)
- [6. Results](#6-results)
- [7. Cost, and a proposed task for the local machine](#7-cost-and-a-proposed-task-for-the-local-machine)
- [8. Reproduce](#8-reproduce)
- [9. Proposed text for README.md, PROOF.md and A_certify.md](#9-proposed-text-for-readmemd-proofmd-and-a_certifymd)

## 1. The function and what is certified

**System.** The truncated inner system of A_certify.md §2 with M harmonics, exactly as `solver/inner_stokes/inner_np.py`
and `lateral_np.py` integrate it: D, S on the odd harmonics |μ| ≤ M, C on the even harmonics |ν| ≤ M + 1, every product
projected onto its result's harmonics; n = 3M + 4 complex unknowns (7, 13, 19 for M = 1, 3, 5). The profile F = A sin θ
+ Σ_{ν ≥ 3}(B_ν sin νθ + C_ν cos νθ) enters only the start values; ω = wf·ω∞ enters the right-hand side, with ω∞ :=
2π/1.64389375 exactly (the codes' convention).

**Parameters and conditions.** p = (A, wf, B₃, C₃, …, B_M, C_M) ∈ ℝ^{M+1}, and

```math
g(p) = (\mathrm{Re}\,J_1, \mathrm{Im}\,J_1, \mathrm{Re}\,J_3, \mathrm{Im}\,J_3, \dots, \mathrm{Re}\,J_M, \mathrm{Im}\,J_M), \qquad
J_\nu = D^+_\nu(\xi_1) - \overline{D^+_{-\nu}(\xi_1)} ,
```

with y⁺ continued from the start ray along the path below. At M = 1 this is the function J_D of A_certify.md §11.2.

**Path.** A start ray arg ξ = φ₀ from r₀ to ρ = 0.2, the arc |ξ| = 0.2 down to the real axis, the real axis from 0.2 to
ξ₁ = 0.3 (the lower path of Theorem A(M = 1)).

| M | φ₀ | r₀ | why |
|---|---|---|---|
| 1 | 3π/8 | 0.1 | Theorem A(M = 1) exactly (fixed_point.py's ray) |
| 3 | 5π/16 | 0.0741 | hier.py's / inner_np.py's start ray and radius (r0_for); the M-harmonic start-value lemma holds there with derivative bounds 6×10⁻¹⁴ |
| 5 | 5π/16 | 0.0622 | the same; derivative bounds 4×10⁻²⁰, while on 3π/8 they are 5.3 (useless) |

The derivative bounds are those of `fixed_point_M.py`'s table (`solver/proof/lemmas_M_runs/fixed_point_M_table_M3.log`
and `_M5.log`, the Cauchy-box |η| divided by the Cauchy radius 10⁻³). Up to ρ = 0.2 the path is hier.py's; hier.py stops
at ξ₁ = 0.2 on the real axis, this certificate continues along the real axis to 0.3, where the outer signal is about
2×10⁴ times larger in absolute terms while the state stays of order one (as at M = 1, A_certify.md §5.1). The zero set
is the same as at 0.2 if lemma 6a holds at both radii; the real leg needs no analyticity beyond the real axis.

**What the code proves (the claim, kept separate from the theorem it serves).** Given enclosures of y⁺ and of its
parameter derivatives at the start point (the start-value lemma), the code proves:

> g has exactly one zero in the parallelepiped P = p̂ + T·X, and Dg is non-singular there,

for an explicit centre p̂, an explicit matrix T (§2) and an explicit box X. That is all. It does not prove that the
path continuation is the Borel sum (lemma 6b), that J_ν(ξ₁) = 0 for all ν forces the whole jump to vanish (lemma 6a),
or anything about M > 5 or the untruncated problem.

**Assumed facts.**

- Braaksma's 1-summability theorem, for the existence of y⁺ and its asymptotics on its sector (as in Theorem A(M = 1)).
- The start-value lemma for the M-harmonic system: at M = 1 this is `fixed_point.start_data` (proved, A_certify.md
  §4.4–4.5). At M ≥ 3 it is `fixed_point_M.start_data_M` (notes in `proof/A_lemmas_M.md` §2; reviewed at M = 3 in
  `proof/A_M_review.md` §4). certify_M.py imports it when it is importable (next to it after the merge, or from the
  directory in the environment variable `CERTIFY_M_FPM_DIR`) and records the file's path and SHA-256 in every run;
  otherwise it falls back to a **non-rigorous placeholder** (the series truncated at its smallest term plus an assumed
  error ball, `certify_M_sys.placeholder_start`), and a result obtained that way is numerical evidence produced by the
  certificate's code path, not a certificate. `python3 certify_M.py startcheck M` checks that the lemma's enclosure
  contains this file's own series (independent code; at M = 3 they agree to 4×10⁻⁷⁶).
- The correctness of the code: python-flint 0.9 (arb/acb), validated_int.py's Lohner step (reviewed,
  [A_review.md](A_review.md)), and the new files above (reviewed with the M = 3 certificate,
  [A_M_review.md](A_M_review.md)).

## 2. Design: the Schur-corrected Krawczyk test in a tilted box

**The difficulty** (A_certify.md §7, PROOF.md A.3–A.4). In the jumps the higher harmonics dominate everything. In
hier.py's de-mixed residuals at M = 5 (its docstring): ∂r₅/∂B₅ ≈ 4×10⁸, ∂r₃/∂B₅ ≈ 10¹³, ∂r₁/∂B₅ ≈ 10¹⁷, against
∂r₃/∂B₃ ≈ 5×10⁵ and ∂r₁/∂A ≈ 10⁴. So r₁ ≈ L·r_H + (intrinsic part), with a leakage L of the higher conditions into the
lower ones, and the outer derivative that matters is the Schur complement S, many orders of magnitude smaller than
the raw entries. The same in the raw jumps J_ν at ξ₁ = 0.3, from the Newton runs of the centre refinement
(`python3 certify_M.py plan --centre=data/A_M_refine_M3_c.json` for M = 3 and `--centre=data/A_M_refine_M5_a.json` for
M = 5, numerics; logs `logs/A_M_plan_M3.log`, `logs/A_M_plan_M5_it0.log`, and the table at the end of §8 on the M = 5
one):

| raw jump units at ξ₁ = 0.3 | M = 3 | M = 5 |
|---|---|---|
| outer Schur complement S, singular values | 0.443, 0.238 | 0.383, 0.204 |
| inner block ∂g_H/∂p_H, singular values | 1.05×10⁷, 1.04×10⁷ | 3.24×10¹⁴ (twice), 1.07×10⁷ (twice) |
| raw outer block ∂g_o/∂p_o, largest entry | 3.7×10⁵ | 6.9×10¹⁰ |
| ∂g_o/∂p_H, largest entry | 1.8×10⁶ | 6.5×10¹² |
| leakage L = ∂_H g_o (∂_H g_H)⁻¹, largest entry | 0.17 | 0.18 |
| condition of Dg | 4.7×10⁷ | 1.6×10¹⁵ |

Two things go wrong in a naive Krawczyk test on (A, wf, B₃, …, C_M) with an axis-aligned box:

1. **Interval hulls lose the cancellation.** The outer rows of the preconditioned Jacobian are S⁻¹(Dg₁ − L Dg_H).
   If Dg is first enclosed entrywise over the box, the radius of Dg_o (the true variation of the leakage-dominated
   entries, about 10⁶ times larger than S at M = 3) is not cancelled by L Dg_H.
2. **The higher-harmonic box is first order.** An axis-aligned box must contain x_H*(x_o) over the outer box, which
   moves by |C|·h ≈ 0.2h. Through the inner sensitivity (the norm of Dg_HH) that makes the state set over the box, and
   with it the enclosed step Jacobians, far wider than the outer directions alone would.

**The design.** One Krawczyk test on the full (M + 1)-dimensional system, posed so that both are avoided:

- **Chart (tilt).** Measure the higher-harmonic unknowns from the linearized zero manifold of g_H:

```math
p = \hat p + T x, \qquad T = \begin{pmatrix} I_2 & 0 \\ C & I_{M-1} \end{pmatrix}, \qquad C = -\big(\partial_{p_H} g_H\big)^{-1}\partial_{p_o} g_H\big|_{\hat p},
```

  and test g̃(x) = g(p̂ + Tx) on the box X = [−h, h]² × Π[−w_ν, w_ν]². This is hier.py's `--predict` linear predictor
  made into coordinates. Along the outer directions g_H now changes only at second order, so the inner widths w_ν need
  only contain the curvature of the manifold, about |d²x_H/dx_o²|·h², plus the enclosure's own width.
- **Preconditioner.** Y = (mid Dg̃(0))⁻¹, computed at 768 bits and then used as an exact matrix. Since the lower-left
  block of Dg̃(0) vanishes,

```math
Y = \begin{pmatrix} S^{-1} & -S^{-1}L \\ 0 & (\partial_{p_H} g_H)^{-1} \end{pmatrix}, \qquad
S = \partial_o g_o - L\,\partial_o g_H, \quad L = \partial_H g_o\,(\partial_H g_H)^{-1} ,
```

  so the outer rows of Y g are S⁻¹(g_o − L g_H), the Schur-corrected outer condition (hier.py's correction r_l − K_lH
  K_HH⁻¹ r_H), and the inner rows are the interval Newton step for the higher-harmonic unknowns. The de-mixing of
  hier.py (multiplication by e^{−Π} and the K′ normalizations) is a fixed invertible linear map of the conditions; the
  Krawczyk test is invariant under such maps (they are absorbed into Y), so posing the test on the raw J_ν with this Y
  is posing it on the de-mixed, Schur-corrected conditions.
- **No hull before the cancellation.** The validated integration delivers the final state and the derivative columns
  ∂y/∂x_k as Lohner sets c + Qq (Q an exact float matrix, q a ball vector). Y g(p̂) and Y Dg̃(X) are evaluated as
  (Yℓ)c + ((Yℓ)Q)q, where ℓ is the real matrix of the jump functionals: the leakage cancels in the point matrix Yℓ
  before any interval product. (CAPD's check of §10 did the same for one functional, "apply ℓ before the interval
  products".)

**The test.**

```math
K(X) = -\,Y\,\tilde g(0) + \big(I - Y\,D\tilde g(X)\big)\,X \subset \mathrm{int}\,X
\;\Rightarrow\; \tilde g \text{ has exactly one zero in } X, \text{ and } D\tilde g \text{ is non-singular there}
```

(Krawczyk 1969; Moore 1977; Neumaier, *Interval Methods for Systems of Equations*, 1990; as in A_certify.md §5.1), hence
g has exactly one zero in P = p̂ + T X, and it is simple (T is invertible). The zero is reported in p-coordinates as p̂
+ T·K(X).

**Why this is "inner interval Newton, then the outer 2×2".** The inner rows of K are the interval Newton operator for
the higher-harmonic unknowns over the whole box (they enclose x_H at the zeros of g_H for every outer point), the outer
rows are the 2×2 Krawczyk test of the Schur-corrected outer condition, and the theorem is applied once to the whole
block-triangular system, so no separate nested-existence lemma is needed. A literally nested version (first an inner
test parametrized by x_o ∈ X_o, then an outer test on G(x_o) = g_o(x_o, x_H*(x_o)) with DG enclosed as a Schur
complement) needs the same inputs and gives the same conclusion; it was not built.

**Scale estimates (double precision, not rigorous; to be replaced by the runs).** With the tilt, the outer rows lose
nothing to the leakage at first order. What limits the box:

- the inner widths must contain the manifold's curvature, w ≳ 0.1 h²;
- the state's sensitivity to the inner coordinates times w must stay below its sensitivity to the outer ones times h,
  about 10¹³·w ≲ h at M = 5 (10⁶·w ≲ h at M = 3), so h ≲ 10⁻¹¹–10⁻¹² at M = 5 and h ≲ 10⁻⁵ at M = 3 on this count;
- the excess of the derivative enclosures grows linearly in h, as at M = 1 (A_certify.md §9.3: about 7×10⁵ h), which
  limited M = 1 to 10⁻⁹ (10⁻⁸ in CAPD).

A larger box at M = 5 would need a second-order chart and second-order (C²) enclosures, so that the inner widths are
third order in h and the Jacobian is enclosed in mean value form; that is not attempted here. It is built in
[A_M2.md](A_M2.md).

**The centre.** The box must be centred within a fraction of its widths of the zero, in every coordinate:
|x_o − x_o*| ≪ h and the inner coordinates to ≪ w. hier.py's zeros are good to about 2×10⁻¹¹ (the spread between two
solves), far from the 10⁻¹⁶–10⁻²⁰ the inner coordinates need. The centre is refined by Newton steps from
`certify_M_lohner.numerics_run`, a plain Taylor integrator at 256 bits (order 30, steps from the Taylor coefficients and
‖A₀‖h ≤ 2, and from the Taylor coefficients of the derivative columns; non-rigorous, and it need not be: any centre is
allowed, the test is what is rigorous). (A first version took its steps from the trajectory alone, which is a slow
solution: 98 steps for the whole path at M = 3. Its Dg was then accurate to only about 10⁻⁹ relative, because the
derivative columns carry the large Stokes-switched fast components, and with the 10⁶-fold cancellation in the Schur
complement the outer Newton steps converged only linearly, by a factor of about 80 per step; `logs/A_M_refine_M3_a.log`.
A second version still accumulated t in double precision, so every step restarted the series about 10⁻¹⁶ off the true
time; the Stokes switching amplifies such slow-direction errors by about 10⁷ at M = 3, which left a noise floor of
1.4×10⁻¹⁰ in J₃ (10⁻¹⁷ in B₃) and stalled the Newton iteration at 3–4×10⁻¹³ in the outer coordinates;
`logs/A_M_refine_M3_b.log`. The steps now lie on the exact grid 2⁻⁴⁰ℤ, as the rigorous integrator's lie on 2⁻³⁰ℤ.) The
steps alternate: a Newton step in the higher harmonics alone at fixed (A, wf), then a full Newton step. (A full step
from an untuned centre would leak the inner quadratic error into the outer coordinates through L.) The last refinement
also gives the tilt C (from its Dg).

At M = 5 the higher-harmonic Newton step at ξ₁ = 0.3 converges only linearly at first: the harmonic-5 state at ξ₁
changes by about 3×10¹⁴ per unit of B₅ (the singular values of Dg_HH), so a step of 4.6×10⁻¹⁶ in B₅ is 15% of its
natural scale and J₅ is not linear on it (`logs/A_M_refine_M5_a.log`, `_b.log`: H steps 4.6×10⁻¹⁶, then 1.1×10⁻¹⁶).
The refinement therefore also has a *mixed* mode (`refine ... --mixed`): the outer conditions at ξ₁ = 0.3, the inner
ones at the end of the arc, ξ = ρ = 0.2, where the higher-harmonic jumps are smaller by the Stokes factor
e^{−1/(2ρ²)+1/(2ξ₁²)} and linear much farther out (hier.py's polish radius). Both systems vanish at the same point if
the vanishing D-jumps at one radius force the whole jump to vanish (lemma 6a(M)); the refinement is numerics either
way, and its record keeps g, Dg and the full Newton step of the ξ₁ system at every iterate, and the tilt C is taken
from the ξ₁ system.

**One rigorous run.** The certificate needs one box run only: its centre-trajectory set (the set of y⁺(·; p̂), started
from the point enclosure at p̂ and propagated with the step Jacobians enclosed over the box) gives g̃(0) = g(p̂), its
columns give Dg̃(X), and Y is the inverse of the midpoint of the columns (any Y is allowed). A separate C¹ point run at
p̂ can be supplied (`--point=`) but is not needed.

## 3. The runs

All runs use `validated_int.Lohner` (A_certify.md §9.1) through `certify_M_lohner.LohnerM`, which changes four things:

- the a-priori enclosures are lemma6_common's (a common inflation floor; containment still verified), as on the lower
  path of Theorem A(M = 1);
- the Taylor coefficients come from Picard iteration with growing series length (iteration k needs length k + 2; the
  coefficients 0..N are the same numbers);
- the columns of the linearization are computed by `SysM.lin_unit` (sparse: products with zero series skipped;
  self-tested against `lin` to 10⁻⁷¹);
- the step Jacobian may use a lower Taylor order NJ than the trajectory (order N). The enclosure
  J ∈ Σ_{k≤NJ} V_k(X)h^k + h^{NJ+1}Φ_{NJ+1}(Ỹ)Ṽ holds for any order (integral form of the remainder:
  V^{(NJ+1)}(s) = (NJ+1)! Φ_{NJ+1}(Y(s)) V(s) with Y(s) ∈ Ỹ, V(s) ∈ Ṽ), so a lower NJ only widens J, by about
  (λh)^{NJ+1}/(NJ+1)!, far below the width the parameter box gives it. M = 1 uses N = NJ = 24 (validated_int's
  choice); M ≥ 3 uses N = 20, NJ = 12.

**Checkpoints.** A box run saves its exact Lohner sets, the leg, t and the step size about every ten minutes and at the
end of each leg (`data/...json.ckpt`, written atomically) and resumes from them when restarted with the same parameters
(a key of M, p̂, C, h, w, the path, the orders and the start-data source must match). A resumed run continues from the
saved balls, so its result is an enclosure; on a test path it agreed with an uninterrupted run in every midpoint and
radius. Background commands on the cloud machine are stopped after two hours, so the long runs are relaunched until they
finish.

At M = 1 one step of LohnerM and one step of validated_int.Lohner from the same set give identical midpoints and radii
(`certify_M_sys.py selftest`). One step costs about 1.5 s at M = 5 on an idle core (python-flint; 4–13 s on the shared
machine at load 13–17). The steps are limited by the first-order a-priori enclosure, which fails beyond λh ≈ 0.2–0.3 for
the local fast rate λ (`|ξ′|/|ξ|³` on the ray), whatever MAXREL is; the trajectory and its parameter derivatives are
slow solutions and would allow λh of order one (the numerics integrator takes such steps). A higher-order a-priori
enclosure would cut the step count several-fold; it was not built.

**Point run** (C¹ along one trajectory): the set of y⁺(·; p̂) and the M + 1 columns ∂y⁺/∂p_k at p̂, each a Lohner set,
started from the start values and their derivatives at p̂. Gives g(p̂) and Dg(p̂) with small radii. Used for g̃(0) in
the test, for C and Y, and (its midpoints) for the Newton refinement of the centre.

**Box run** (C¹ over P): the centre trajectory's set and the M + 1 tilted columns ∂y⁺/∂x_k = (∂y⁺/∂p)T_k, started
from their enclosures over the hull of P (exact parameter jets of the series along the columns of T, so the tilted
combination is formed before any interval operation). At every step the state set over P is rebuilt as
y(t; p̂) + V(t; X)·x (mean value theorem, validated_int's centre_set mode). Gives Dg̃(X) as Lohner sets.

**Cross-check against independent code** (`python3 certify_M.py crosscheck M`). The jumps J_ν(0.2) at a point near
the zero (where they have their natural size; at the zero they vanish), on hier.py's own path (ray 5π/16 from inner_np's
r₀, arc at 0.2), from this code's Taylor integrator and from `inner_np.py` (scipy DOP853 at rtol 10⁻¹², its own series
start, shares no integration code): at M = 3 they agree to 8.5×10⁻¹⁴ of the state (J₁, J₃ at
p = (2.7, 1.0, 0.14, 0.01)); with inner_np at wf + 10⁻⁶ (`--mutate`) they must disagree. This checks the system, the
start values and the path against the double-precision solver the zeros came from; it is not a check of the enclosure
machinery (that is the Lohner step check above and A_review.md).

**Self-test** (`python3 certify_M_sys.py selftest`): SysM's right-hand side and linearization against
validated_int.Sys at M = 1 (to 10⁻⁷²) and against inner_np.Inner.rhs at M = 3, 5 (double precision, 5×10⁻¹⁶), the
linearization against a central difference, the series recursion against series_arb.SeriesArb, and the parameter jets
against central differences. Mutation: `--mutate=coupling` (one coupling sign flipped) must and does fail.

## 4. The M = 1 case as a special case

At M = 1 there is no inner block: T = I, Y = (mid Dg(p̂))⁻¹ and g = (Re J_D, Im J_D). That is krawczyk.py's test on
J_D without the constant factor κ, to which the test is invariant (A_certify.md §10.3 checked both forms in CAPD and got
the same margins to three digits). The start data are fixed_point.start_data's, the path is the lower path of §11.2,
and the step is validated_int's. `python3 certify_M.py m1` runs it and checks that the zero enclosure overlaps the one
of Theorem A(M = 1) (A_certify.md §12.6); `--mutate=m1ref` shifts the reference by 10⁻¹¹ and must fail.

## 5. Controls, written down before the runs

Every check below has a runnable mutation, with the verdict it must give. The Krawczyk controls follow A_certify.md
§9.5: they mutate the function or plant a zero, never an enclosure alone (a wrong J(X) can make the test pass or fail
either way), except C7, which widens g(p̂) and must make it fail.

| check | control | how to run | expected |
|---|---|---|---|
| system self-test | none | `python3 certify_M_sys.py selftest` | PASS |
| system self-test | one coupling sign flipped (`[(C E) D]` with the wrong sign) | `--mutate=coupling` | FAIL |
| Krawczyk test | C0 clean | `python3 certify_M.py controls --box=...` | pass |
| | C1 jump sign flipped, D_ν + conj D₋ν | (same command, all rows) | fail |
| | C2 conjugation dropped, D_ν − D₋ν | | fail |
| | C3 −conj J (null: same zeros) | | pass, enclosure overlapping C0's |
| | C4 J_ν → (ν + 1)J_ν (null: same zeros) | | pass, enclosure overlapping C0's |
| | C5 zero planted outside, moved by 2h in A | | fail |
| | C6 zero planted inside, moved by (h/2, −3h/10, w/4, …) | | pass |
| | C7 g(p̂) widened by 10³ h·σ_min(S) in the outer components | | fail |
| | C8 zero planted outside in B₃ (moved by 2w) — the inner interval Newton must reject it | (M ≥ 3) | fail |
| M = 1 reproduction | none | `python3 certify_M.py m1` | REPRODUCED |
| M = 1 reproduction | Theorem A(M = 1)'s A-interval shifted by 10⁻¹¹ | `--mutate=m1ref` | NOT REPRODUCED |
| hier.py agreement | none | `krawczyk ... --hier` | both statements hold |
| hier.py agreement | hier's zeros moved by 100× their spread (≥ 10⁻⁹) in A | `--hier --mutate=hier` | fails |
| independent assembly (mpmath intervals) | none | `python3 certify_M_recheck.py data/A_M_box_....json` | the same verdict, enclosure overlapping |
| independent assembly | jump sign flipped | `--mutate` | fail |
| start data | none | `python3 certify_M.py startcheck M` | contains |
| start data | this file's series shifted by 10⁻⁴⁰ | `--mutate` | does not contain |

A planted zero is g − L d with L the exact midpoint of Dg̃(X): it moves the zero by d up to second order and leaves
Dg̃(X) unchanged.

## 6. Results

### 6.1 M = 1: Theorem A(M = 1) reproduced through this code path

`python3 certify_M.py m1` (lower path, fixed_point.start_data, h = 10⁻⁹; data `data/A_M_point_M1.json`,
`data/A_M_box_M1_1e-9.json`, log `logs/A_M_m1.log`):

| | this code | Theorem A(M = 1), A_certify.md §11.2 |
|---|---|---|
| steps (ray, arc, real), point run | 303, 320, 46 | 303, 322, 47 |
| J_D(x̂) | 1.054739676292166×10⁻¹² − 3.490429414033870×10⁻¹²i, radius 7×10⁻¹⁷ | the same digits (§10.3), radius 5.6×10⁻¹⁷ |
| K(X) ⊂ int X at h = 10⁻⁹ | yes, relative margins 0.863, 0.976 | yes, 0.857, 0.971 |
| smallest passing sub-box | x̂ ± 1.22×10⁻¹⁰ | x̂ ± 1.2×10⁻¹⁰ |
| the zero, A | [2.54214804761406, 2.54214804761906] | [2.54214804761338, 2.54214804761975] |
| the zero, ω/ω∞ | [0.776994013607969, 0.776994013611479] | [0.776994013607438, 0.776994013612010] |

The enclosure lies inside Theorem A(M = 1)'s (endpoints rounded outward). The test here is posed on g = J_D without κ
and with Y from the box run's own column midpoints, so the agreement checks the generic assembly, the tilted-box code
with an empty inner block, and LohnerM against validated_int. The independent assembly `certify_M_recheck.py` (mpmath
interval arithmetic, its own jump functionals and its own preconditioner, sharing only the saved Lohner sets) gives the
same verdict and margins (0.863, 0.976) and the enclosure A ∈ [2.5421480475960, 2.5421480476371]. With Theorem A's
A-interval shifted by 10⁻¹¹ (`--mutate=m1ref`) the check reports NOT REPRODUCED. All M = 1 controls give their expected
verdict (`logs/A_M_controls_M1.log`); C1 and C2 have absolute margins −59, −22 and −2.0, −0.35, the same as A_certify.md
§9.5.

### 6.2 M = 3: certified (given the M-harmonic start-value lemma)

**The centre** (`data/A_M_refine_M3_c.json`, `p_out`; numerics): p̂ = (A, wf, B₃, C₃) =
(2.72647588563088004, 1.01560309485773330, 0.144419478470076894, 0.0110874258881167086) (the last Newton steps are
1.5×10⁻²⁵ outer and 4×10⁻²⁸ inner).

**Structure in raw jump units at ξ₁ = 0.3** (`logs/A_M_plan_M3.log`): outer Schur complement S with singular values
0.443 and 0.238; inner block Dg_HH with singular values 1.05×10⁷ (twice); raw outer block up to 3.7×10⁵ and Dg_oH up to
1.8×10⁶ (the leakage L = Dg_oH Dg_HH⁻¹ is at most 0.17); tilt C = [[0.142, −0.245], [0.004, −0.021]]; condition of Dg
4.7×10⁷.

**The run** (`data/A_M_box_M3_1e-10.json`, log `logs/A_M_box_M3_1e-10.log`): h = 10⁻¹⁰, w = 4×10⁻¹⁶, start data from
`fixed_point_M.start_data_M` (SHA-256 prefix 1f1945fa8089f4b1; the box is regenerated with that file, raw
`I1159-mm5/step5-MC`, 3f4e3a91e), 955 + 552 + 72 steps (the first run of this box took 55 minutes of run time at load
about 20, in one uninterrupted run; the regenerated run took 3.4 minutes on the Mac, its log).

**The test** (`python3 certify_M.py krawczyk --box=data/A_M_box_M3_1e-10.json --hier`,
`logs/A_M_krawczyk_M3_1e-10.log`): K(X) ⊂ int X on the run's whole box, relative margins 0.995, 0.997, 0.778, 0.778;
radius of g(p̂) 1.7×10⁻¹⁶, largest radius in Y Dg̃(X) 0.23.

> **Certified** (given the start-value lemma `fixed_point_M.start_data_M` and Braaksma's theorem; trusted code
> certify_M*.py, validated_int.py and python-flint 0.9; the new files reviewed in [A_M_review.md](A_M_review.md)): the
> D-jump function g of §1 at M = 3 has exactly one zero in the parallelepiped P = p̂ + T·([−10⁻¹⁰, 10⁻¹⁰]² × [−4×10⁻¹⁶,
> 4×10⁻¹⁶]²), and its Jacobian is non-singular there. The zero lies in (endpoints rounded outward):
>
> A ∈ [2.72647588563034, 2.72647588563142], ω/ω∞ ∈ [1.01560309485744, 1.01560309485803],
> B₃ ∈ [0.144419478469929, 0.144419478470225], C₃ ∈ [0.0110874258881082, 0.0110874258881252].

The axis-aligned hull of P has half-widths 1.0×10⁻¹⁰, 1.0×10⁻¹⁰, 3.9×10⁻¹¹, 2.5×10⁻¹² (the krawczyk log). The refined
numerical zero lies inside the enclosure in every coordinate.

**Independent assembly** (`python3 certify_M_recheck.py data/A_M_box_M3_1e-10.json`, `logs/A_M_recheck_M3_1e-10.log`;
mpmath intervals, its own jump functionals and preconditioner, sharing only the saved Lohner sets): the same verdict and
margins, and the zero near A ≈ [2.7264758856303402, 2.7264758856314199] (printed to nearest: a comparison, not an
enclosure). With the jump sign flipped (`--mutate`,
`logs/A_M_recheck_M3_1e-10_mutate.log`) it fails (exit status 1), as it must.

**Controls** (`python3 certify_M.py controls --box=data/A_M_box_M3_1e-10.json`, `logs/A_M_controls_M3_1e-10.log`,
exit status 0): all of C0–C8 and C6b give their expected verdicts. C1, C2 fail by relative margins of order −10⁹ (outer)
and −10⁵ to −10⁶ (inner); C5 by −1.01 in A; C7 by −10³; C8 by −1.22 in B₃; the null mutations C3, C4 pass with the clean
margins and overlapping enclosures; the planted interior zeros C6 and C6b pass with margins 0.49–0.70 and 0.39–0.50.

**hier.py's zeros** (same log as the test): both solves stored in certify_M.py (`HIER[3]`, hier.py's and nested.py's)
lie inside the axis-aligned hull of P, and agree with the certified zero to within their own spread in every
coordinate (|difference| ≤ 1.14×10⁻¹¹ in A, 1.09×10⁻¹¹ in ω/ω∞, 1.2×10⁻¹² in B₃, 1.8×10⁻¹³ in C₃; spread 1.7×10⁻¹¹,
1.7×10⁻¹¹, 1.8×10⁻¹², 2.8×10⁻¹³). Literal containment in P itself is not expected: P is 4×10⁻¹⁶ wide in the tilted
inner coordinates, far below hier.py's own accuracy there. With hier's zeros moved by 100 times their spread
(`--mutate=hier`, `logs/A_M_hier_M3_1e-10_mutate.log`) both statements fail, as they must.

**For lemma 6a(M) and the covering** (A_lemmas_M.md §6–7, hypotheses H1–H3): the state box at ξ₁ over the run's
whole parallelepiped is in `data/A_M_6a_M3_1e-10.json` (`python3 certify_M.py export6a --box=data/A_M_box_M3_1e-10.json
--out=data/A_M_6a_M3_1e-10.json`; keys M, h, xi1, yX_xi1, V, the format of `lemma6_path_box_1e-9.json` plus extras), max
radius 3.4×10⁻⁸. The hull of P lies within about 1.0×10⁻¹⁰ of the centre that the lemma agent's 6b₁ covering uses
(`data/A_M_refine_M3_a.json`, `p_out`, which differs from p̂ by less than 3×10⁻¹³), so inside its x̂ ± 10⁻⁹ box (H2,
if that covering completes) and inside x̂ ± 10⁻⁶ (H1). The path (ray 5π/16 from 0.0741, arc at 0.2, real axis to 0.3)
is of the kind A_lemmas_M.md §6 assumes, and all (M + 1)/2 complex D-jumps are taken at one radius.

**The first run** (h = 10⁻⁹, w = 10⁻¹⁶; `data/A_M_box_M3_1e-9.json`, `logs/A_M_krawczyk_M3_1e-9.log`,
`logs/A_M_controls_M3_1e-9.log`, `logs/A_M_hier_M3_1e-9.log`, `logs/A_M_recheck_M3_1e-9.log`). It was centred at
`data/A_M_refine_M3_a.json`'s `p_out` (step 5's `c1box_1e-9` rebuilds it with that centre). On its own box the outer
rows pass (0.946, 0.971) but the inner rows fail (|K_z| ≈ 89 w): the outer columns' enclosure excess in the J₃
components reaches 30–60 at ξ₁ (interval excess in slow harmonic-3 directions is amplified by the Stokes switching on
the real leg), so the inner rows of Y Dg̃(X) have radii 3–6×10⁻⁶ in the outer columns. Since Dg̃(X) encloses the
Jacobian on every sub-box, the test passes on outer half-widths up to 9.7×10⁻¹² (inner widths kept; margins 0.918,
0.966, 0.100, 0.057), a box contained in the one above. On that sub-box C6 did not give its expected verdict (its
planted inner shift w/4 exceeded the clean inner margins); this is recorded, not changed, and is why C6b (CAPD's rule,
half the clean margins) was added. The run at h = 10⁻¹⁰ removes the problem the way the scale estimate of §2 says it
should: the excess scales with the run's box (the derivative radius in the progress lines at step 50 of the real leg is
2.78×10¹ in the first run's log and 2.78 in this one's), while w is four times larger.

#### The start data against the stored runs of the start-value lemma

`certify_M.start_data` does not read the stored runs of lemma FP(3) (A_lemmas_M.md §2.4). It calls `start_data_M` at
p̂ and over the hull of P (certify_M.py:152, 154), and that call raises unless the fixed point holds on the set and on
its Cauchy box (fixed_point_M.py:462). So the lemma's hypothesis is checked in every run, on the sets that run uses.
The h = 10⁻¹⁰ run's sets against the stored runs (`python3 start_cover_M2.py --box=data/A_M_box_M3_1e-10.json --rerun`,
`logs/start_cover_M3.log`; #862):

| | lemma FP(3), stored runs | the certificate's start data |
|---|---|---|
| start ray and radius | arg ξ = 5π/16, r₀ = 0.0741 (also 3π/8, r₀ = 0.085, N = 72) | arg ξ = 5π/16, r₀ = 0.0741 |
| splitting, weight exponent k | diag, 40 | diag, 40 |
| truncation N | 94, the optimal order at x̂ | 95, the optimal order at p̂ (the run does not store it) |
| code | `fixed_point_M.py`, SHA-256 prefix 1f1945fa8089f4b1 (the lemma's stored runs and the certificate's boxes are regenerated with it, §6.2) | the same file |
| centre | x̂ = `fixed_point_M.ZEROS[3]` | p̂, within 3.69×10⁻¹⁰ of x̂ (the largest offset, in A) |
| real sets | x̂ ± 10⁻⁹ and x̂ ± 10⁻⁶ (the start-data rows) | p̂, and the hull of P with the half-widths above |
| complex sets | the Cauchy boxes of those rows, real parts x̂ ± (h + 10⁻³) and imaginary parts ± 10⁻³; the table's box x̂ ± 10⁻³(1 + i) | the Cauchy boxes of p̂ and of the hull: real parts 10⁻³ beyond each, imaginary parts ± 10⁻³ |
| contraction on the real set, on the complex set | 0.3159, 0.3168 (x̂ ± 10⁻⁶, N = 94) | 0.3159, 0.3168 (at p̂ and over the hull, N = 95) |
| sup\|η\| on the real set; Cauchy part of ∂η | 2.6×10⁻²⁰; 5.9133×10⁻¹⁴ (x̂ ± 10⁻⁶) | 4.1×10⁻⁶⁴ at p̂, 1.3×10⁻²⁴ over the hull; 7.1933×10⁻¹⁴ |

- The four sets lie in the start-data row over x̂ ± 10⁻⁹ with a slack of 5.3×10⁻¹⁰, and in the row over x̂ ± 10⁻⁶ with
  a slack of 9.995×10⁻⁷, both in A (ball in ball, arb's `contains`).
- They do not lie in the table's complex box x̂ ± 10⁻³(1 + i). The two Cauchy boxes are centred on p̂ and pass its
  edge by 3.7×10⁻¹⁰ and 4.7×10⁻¹⁰ in A.
- The truncation differs. The stored rows prove the fixed point for the series cut at N = 94, and the certificate uses
  the series cut at N = 95. So no stored row proves the certificate's own start data, and the script's verdict on the
  stored rows is NOT COVERED (exit 1). The h = 10⁻⁹ run, whose centre is less than 3×10⁻¹³ away, cuts at N = 94 and
  is covered by the row over x̂ ± 10⁻⁶, and its `--rerun` passes (`logs/start_cover_M3_1e-9.log`).
- The certificate's own run proves them. The rerun gives the contraction constants of the table and reproduces the
  stored bounds, 4.0902588391219×10⁻⁶⁴ at p̂ and 7.1932724881225×10⁻¹⁴ over the hull, exactly.
- With N = 95 the lemma also holds over x̂ ± 10⁻⁶ and its Cauchy box, which contain the four sets (the rerun:
  sup|η| ≤ 3.2×10⁻²⁰, Cauchy part 7.1973×10⁻¹⁴).
- Both truncations enclose y⁺(ξ₀; p̂), and their 13 start values at p̂ overlap: the midpoints are 3.5×10⁻⁶⁷ apart
  against radii of 3.3×10⁻⁶⁶. With the N = 94 values taken 10⁻³⁰ away in A they do not
  (`--rerun --mutate=overlap`, `logs/start_cover_M3_mut_overlap.log`, exit 1).
- The diag splitting on a complex box needs M W₀ sup|Im ω/ω∞| ≤ 3/2 (A_M_review.md F3). It is 0.0115 here.
- The controls give what they must (`--selftest`, `logs/start_cover_M3_selftest.log`). Five mutations put the sets
  outside: a box widened to h = 2×10⁻⁶, a hull that passes the edge of x̂ ± 10⁻⁶ by 9×10⁻¹¹, a centre moved by 2×10⁻⁶,
  and another Cauchy radius or ray. The truncation N − 1 = 94 changes the verdict to COVERED, and the null mutation, a
  hull 2×10⁻¹⁰ inside that edge, stays inside.

What the certificate still takes from the lemma is that its proof (A_lemmas_M.md §2.2) and `fixed_point_M.py` are
correct.

### 6.3 M = 5: not certified here; the centre is ready and the runs are a local-machine task

*Outcome (2026-10-22, T33):* the four runs of §7 were made and the certificate fails; see the summary at the top of this
note. What follows is the plan as it stood before them.

*Logs.* The logs of the three failed runs (`logs/A_M_box_M5_3e-11.log`, `_1e-12a.log`, `_1e-12b.log`) were
regenerated on 2026-12-04 at main 24430df0 by the three box commands of §7 (#1158, `I1158-win2/long-regen/` of the
raw-data repository). The T33 logs end where the runs were cut, at arc step 650 (h = 3×10⁻¹¹) and 800 (the two 10⁻¹²
runs) of 863; the regenerated ones run to the end of the arc and through the real leg (101 steps), and print each
leg's rejected steps (681 on the ray, 956 on the arc, 984 on the real leg, all "no a priori enclosure"). On the
progress lines that both share, t, h and the state radius are equal (one line each of two logs differs, by 0.16 %
and 0.77 %) and the derivative radius moves by up to 13 % (up to 4.9 % with `--la=numpy`, the arithmetic from before
#1159). The failure is the same: the derivative radius is past 1 by arc step 800 in all three (by 675 at 3×10⁻¹¹)
and ends the real leg at 1.8×10¹¹ (state radius 9.3×10⁻³) and 3.3×10⁹ (both 10⁻¹² runs; 2.0×10⁻⁴).

**The centre** (numerics). Two Newton iterations at ξ₁ (`data/A_M_refine_M5_a.json`, `_b.json`; logs of the same names)
took |g| from 3.9×10⁻³ to 2.7×10⁻⁸ but the higher-harmonic steps only from 4.6×10⁻¹⁶ to 1.1×10⁻¹⁶ (§2, "The centre").
The mixed system (`--mixed`; `data/A_M_refine_M5_c.json`, `logs/A_M_refine_M5_c.log`) then converged: full Newton steps
of 3.5×10⁻²⁰ (outer) and 1.5×10⁻²¹ (inner), then 1.3×10⁻²¹ and 4.4×10⁻²², with the inner residuals at ρ = 0.2 down to
3×10⁻³⁰ and |g| at ξ₁ = 5.2×10⁻²² in every component. At the second iterate the full Newton step of the ξ₁ system and
that of the mixed system agree to all ten printed digits, so the two systems have the same zero to this accuracy.
One more mixed iteration from that point (`data/A_M_refine_M5_d.json`, `logs/A_M_refine_M5_d.log`, 11 minutes at
low load) shows quadratic convergence: |g| at ξ₁ at most 2.5×10⁻²⁹, full Newton steps 1.6×10⁻⁴¹ (outer) and 5.4×10⁻⁴²
(inner). Its `p_out` is the centre for the M = 5 box runs; it is far closer to the zero of g than any box width a run
can use.

**Structure** (`logs/A_M_plan_M5_it0.log`): outer Schur complement S with singular values 0.383 and 0.204; Dg_HH with
singular values 3.2×10¹⁴ (twice, harmonic 5) and 1.07×10⁷ (twice, harmonic 3); raw outer block up to 6.9×10¹⁰; leakage
at most 0.18; condition of Dg 1.6×10¹⁵. `plan` forms S exactly, through `la.py` (arb): the float64 value this log held
before, 5.45 and 0.248, was rounding noise (S is a difference of numbers up to 7×10¹⁰ that comes out near 0.4) and
changed with the BLAS kernel.

**The pilot** (`logs/A_M_pilot_M5.log`, `data/A_M_pilot_M5.json`): the box run at h = 10⁻¹², w = (10⁻¹⁸, 10⁻²²),
stopped after 40 steps (ray t = 0.0059): 147 s including the start data at load about 4, state radius 5.9×10⁻¹⁴,
derivative radii per column 3×10⁻¹³ to 4×10⁻¹². A full run is about 2000 steps (M = 3 needed 955 + 552 + 72 from
r₀ = 0.0741; the ray from r₀ = 0.0622 is longer in step count by about (0.0741/0.0622)² ≈ 1.4), so 1.5–2 hours here at
low load and more at the usual load of 15–25. Following the coordinator's rule for runs of hours, the M = 5 box runs are
the local-machine task of §7; none was run here.

**What decides the box at M = 5** (scale estimates, not measured). The inner rows for (B₅, C₅) need w₅ > |(Y
Dg̃(X))_{z₅,o}|·h; that entry is the enclosure excess of the outer columns in the J₅ components divided by about 3×10¹⁴,
and at M = 3 the corresponding excess grew in proportion to the run's outer width (§6.2). Against that, the state's
width over the box is about 3×10¹⁴·w₅ from the harmonic-5 coordinates alone, which must stay well below the 0.1% a C¹
family integration tolerates (AGENTS.md). Since the M = 5 growth factors are unknown, §7 runs four (h, w) pairs in
parallel. hier.py's two M = 5 solves (`HIER[5]` in certify_M.py) lie 1.8×10⁻¹¹ and 9×10⁻¹³ from the refined centre in A,
so statement (a) of the hier.py check (inside the hull of P) can hold for both only on a box with h ≥ 2×10⁻¹¹; on the
smaller boxes only statement (b) (agreement within 3× hier's spread) is meaningful, and `krawczyk --hier` exits non-zero
there because of (a).

## 7. Cost, and a proposed task for the local machine

Wall-clock times on the shared 2-core cloud machine at load 17–25 (each process got a fifth to an eighth of a core),
one process each, under `nice -n 10`:

| run | n (complex) | steps (ray, arc, real) | time | per step |
|---|---|---|---|---|
| M = 1 point run (C¹, 2 columns), N = NJ = 24 | 7 + ω | 303, 320, 46 | 18 min | 1.6 s |
| M = 1 box run | 7 + ω | 303, 320, 46 | 21 min | 1.8 s |
| M = 3 box run, N = 20, NJ = 12 (h = 10⁻⁹) | 13 + ω | 955, 552, 72 | 72 min | 2.7 s |
| M = 3 box run (h = 10⁻¹⁰) | 13 + ω | 955, 552, 72 | 55 min | 2.1 s |
| M = 3 refinement, one Newton iteration (numerics, order 30) | 13 + ω | 193 in all | 11–13 min | 3.6 s |
| M = 5 refinement, one Newton iteration | 19 + ω | 307 in all | 41 min (11 min at load 2–4) | 8 s (2.2 s) |
| M = 5 box run, pilot (40 steps, start data included) | 19 + ω | 40 of about 2000 | 147 s at load 4 | 3.7 s |

The step counts are set by the first-order a-priori enclosure (§3), not by the accuracy needed.

**Proposed task for the local 8-thread machine** (for the coordinator to queue; about 3–4 hours on 4 threads). It ran
as T33 on 2026-10-22, and all four runs failed (§6.3).

- *What:* the M = 5 point certificate: four box runs at different (h, w) in parallel, then the Krawczyk test,
  the controls, the independent re-check and the 6a export on the one that passes with the largest box.
- *Prerequisites:* python-flint 0.9.0 and numpy; this branch merged with the lemma agent's (so that
  `solver/proof/fixed_point_M.py` sits next to `certify_M.py`), or `CERTIFY_M_FPM_DIR` pointing at it. Check first:
  `python3 certify_M_sys.py selftest` (PASS) and `python3 certify_M.py startcheck 5` (contains).
- *Threads:* 4, one process each, at below-normal priority. One M = 5 Lohner step costs about 1.5 s on an idle core,
  so a run of about 2000 steps takes about 1 hour alone and 3–4 hours with 4 busy threads (AGENTS.md: about 4× slower).
- *Commands* (from `solver/proof/`):

```
python3 certify_M_sys.py selftest                 # PASS
python3 certify_M.py startcheck 5                  # contains
# the four runs, one thread each (each resumes from its .ckpt if interrupted):
python3 certify_M.py box 5 --centre=data/A_M_refine_M5_d.json --use_out --h=3e-11 --w=3e-17,3e-21 --out=data/A_M_box_M5_3e-11.json --log=logs/A_M_box_M5_3e-11.log
python3 certify_M.py box 5 --centre=data/A_M_refine_M5_d.json --use_out --h=1e-12 --w=1e-18,1e-21 --out=data/A_M_box_M5_1e-12a.json --log=logs/A_M_box_M5_1e-12a.log
python3 certify_M.py box 5 --centre=data/A_M_refine_M5_d.json --use_out --h=1e-12 --w=1e-18,1e-22 --out=data/A_M_box_M5_1e-12b.json --log=logs/A_M_box_M5_1e-12b.log
python3 certify_M.py box 5 --centre=data/A_M_refine_M5_d.json --use_out --h=1e-13 --w=1e-19,1e-23 --out=data/A_M_box_M5_1e-13.json --log=logs/A_M_box_M5_1e-13.log
# then, for each finished run (seconds each); --best tries outer sub-boxes h' = h 0.9^k with the inner widths kept:
python3 certify_M.py krawczyk --box=data/A_M_box_M5_TAG.json --best --shrink --hier > logs/A_M_krawczyk_M5_TAG.log
# for the run that passes with the largest box (SUB = the printed outer half-width and the run's two inner widths,
# e.g. --sub=1e-12,1e-18,1e-22; leave --sub out if the whole box passes):
python3 certify_M.py controls --box=data/A_M_box_M5_TAG.json --sub=SUB > logs/A_M_controls_M5_TAG.log   # exit 0
python3 certify_M_recheck.py data/A_M_box_M5_TAG.json --sub=SUB > logs/A_M_recheck_M5_TAG.log           # same verdict
python3 certify_M_recheck.py data/A_M_box_M5_TAG.json --sub=SUB --mutate > logs/A_M_recheck_M5_TAG_mutate.log   # must fail
python3 certify_M.py export6a --box=data/A_M_box_M5_TAG.json --out=data/A_M_6a_M5_TAG.json
```

- *Stop conditions:* a run stops by itself with `step size underflow` or another exception (record it and do not
  restart that pair). A derivative radius of order one or more in the progress lines before the real leg means that
  run's box is too large (at M = 3, h = 10⁻¹⁰, it was 2×10⁻³ at the end of the arc); it may be stopped to free the
  thread. A run interrupted by a restart is relaunched with the same command and resumes from its `.ckpt` file. Each
  run is a few hours at most, so no other stop is needed. If no run passes even with `--best`, report the four
  krawczyk logs (their margins say which rows fail) and stop: the next step is a design change (second-order chart or
  C² enclosures, §2), not more runs.
- *Push:* `solver/proof/data/A_M_*M5*.json` (not the `.ckpt` or `.ckpt.done` files) and
  `solver/proof/logs/A_M_*M5*.log`, to a `wip/` branch the coordinator names.

## 8. Reproduce

All commands from `solver/proof/`. At M ≥ 3 the rigorous start data come from `fixed_point_M.py`: after the merge it
sits next to these files; before it, point `CERTIFY_M_FPM_DIR` at the directory that holds it. Times are on the shared
2-core cloud machine at load 17–20 (one process gets a fifth of a core).

```
python3 certify_M_sys.py selftest                       # system, series, jets, one Lohner step vs validated_int; seconds
python3 certify_M_sys.py selftest --mutate=coupling     # must FAIL
python3 certify_M.py m1                                 # M = 1 through this code path (point + box run, ~40 min)
python3 certify_M.py m1 --mutate=m1ref                  # must print NOT REPRODUCED (reuses the saved runs)
python3 certify_M.py startcheck 3                       # rigorous start data vs this file's series (~2 min)
python3 certify_M.py startcheck 3 --mutate              # must fail
python3 certify_M.py crosscheck 3                       # J_nu(0.2) vs inner_np.py (independent integrator)
python3 certify_M.py crosscheck 3 --mutate              # must DISAGREE
python3 certify_M.py refine 3 --iters=3 --tag=a         # centre (numerics) -> data/A_M_refine_M3_a.json
python3 certify_M.py plan --centre=data/A_M_refine_M3_a.json
# the M = 3 certificate of section 6.2 (the centre is data/A_M_refine_M3_c.json's p_out; ~1 hour at load 20):
python3 certify_M.py box 3 --centre=data/A_M_refine_M3_c.json --use_out --h=1e-10 --w=4e-16 \
    --out=data/A_M_box_M3_1e-10.json --log=logs/A_M_box_M3_1e-10.log          # the rigorous run
python3 certify_M.py krawczyk --box=data/A_M_box_M3_1e-10.json --hier       # the test (seconds), then hier.py's zeros
python3 certify_M.py controls --box=data/A_M_box_M3_1e-10.json              # C0-C8, exit 0 iff all as expected
python3 certify_M.py krawczyk --box=data/A_M_box_M3_1e-10.json --hier --mutate=hier   # must fail
python3 certify_M_recheck.py data/A_M_box_M3_1e-10.json                     # independent assembly (mpmath)
python3 certify_M_recheck.py data/A_M_box_M3_1e-10.json --mutate            # must fail
python3 certify_M.py export6a --box=data/A_M_box_M3_1e-10.json --out=data/A_M_6a_M3_1e-10.json   # for lemma 6a(M)
python3 start_cover_M2.py --box=data/A_M_box_M3_1e-10.json            # section 6.2: NOT COVERED by a stored row, exit 1
python3 start_cover_M2.py --box=data/A_M_box_M3_1e-10.json --rerun    # RERUN: PASS, exit 0; seconds
python3 start_cover_M2.py --box=data/A_M_box_M3_1e-10.json --rerun --mutate=overlap   # must fail
python3 start_cover_M2.py --box=data/A_M_box_M3_1e-10.json --selftest # exit 0
# M = 5 centre (numerics; 25-40 min per iteration): the mixed system, from refine b's p_out
python3 certify_M.py refine 5 --iters=2 --modes=full,full --mixed --tag=c \
    --p=2.7185791892117424130177654812835683278086250673336,0.99922840320656778344019660889181768356642428951284,0.14920357491144750568196056793271935041482093192331,0.014719052490251352879803044913775572795908602649635,0.0084053469057616610714063354028382829968062187683545,0.0014703451815915780266410531538042860832833504910601
```

These commands, without `refine` and `plan`, were rerun on aarch64 Linux (Raspberry Pi 5, python-flint 0.9.0, FLINT
3.6.0; #844, raw `I844-rpi5/` eed07c7e), with `m1 --rerun` recomputing the M = 1 runs. Every run exits 0, and every
control fails. The Pi's M = 3 box passes the Krawczyk test with relative margins +0.994, +0.997, +0.778 and +0.778, its
enclosures equal §6.2's, and it passes on the Mac with the same margins, as the stored x86 box does on the Pi. On
Windows x86-64 (a Surface laptop, Python 3.14, python-flint 0.9.0, FLINT 3.6.0; #860, raw `I860-winb/` e6b7c048), every
run exits 0 and every control fails, with the same margins. The stored and the Pi's boxes pass there, and its own box
passes on the Mac.

**The plan logs and the refine logs.** The audit read these nine logs as having no recorded command. Each command is
recoverable: `refine` takes its start from the first `p_in` of the file's `history` (`--p=`) with the recorded
`--iters`, `--modes` and `--mixed`, and `plan` takes the stored centre. A rerun uses a new `--tag`, so the centres,
which are inputs, stay as they are (`step5_inventory.py`'s `refine_test` runs the same commands under the tags
`s5a`–`s5d`). Rerun at main 640c3ee6 on x86-64 Linux (python-flint 0.9.0), one process each, and for the refine logs
also by the step-5 run F3 on a second machine (same text):

| file | command | rerun |
|---|---|---|
| `logs/A_M_plan_M3.log` | `plan --centre=data/A_M_refine_M3_c.json` | equal byte for byte; the other M = 3 centres do not give this log |
| `logs/A_M_plan_M5_it0.log` | `plan --centre=data/A_M_refine_M5_a.json` | regenerated: that centre's last history entry is iteration 0, with its `p_in` and `Dg` stored, so the whole log is rerun. Two lines changed, S (5.454, 0.248 → 0.383, 0.204) and the condition lines (1.61×10¹⁵, 1.33×10¹⁵ → 1.62×10¹⁵ twice); the other eight are equal to the stored ones. The new log is byte for byte the same under the OpenBLAS kernels Haswell, Prescott and Nehalem and by default. The old `plan` gave S = 1.621, 0.123 here, 4.99, 0.15 under Prescott and 2.916, 0.171 under Nehalem, from a float64 inverse of a block of condition 10¹⁵; S formed in arb from the same stored `Dg` is 0.38254597, 0.20364385 |
| `logs/A_M_refine_M3_b.log`, `_stdout.log` | `refine 3 --iters=2 --modes=full,full --p=<first p_in>` | differs: \|g\| at it 0 is 8.364×10⁻¹¹ (stored 1.474×10⁻¹⁰) and at it 1 4.4×10⁻²¹ (stored 1.384×10⁻¹⁰). A historical record of the second version of the stepper (§2: t accumulated in double precision, a noise floor of 1.4×10⁻¹⁰), which main no longer has |
| `logs/A_M_refine_M3_c.log` | `refine 3 --iters=3 --p=<first p_in>` | equal |
| `logs/A_M_refine_M5_a.log` | `refine 5 --iters=1` | equal |
| `logs/A_M_refine_M5_b.log` | `refine 5 --iters=1 --modes=full --p=<first p_in>` | equal |
| `logs/A_M_refine_M5_c.log` | `refine 5 --iters=2 --modes=full,full --mixed --p=<first p_in>` (above) | equal |
| `logs/A_M_refine_M5_d.log` | `refine 5 --iters=1 --modes=full --mixed --p=<first p_in>` | equal |

The `_stdout.log` files of M3_c and M5_a–d are equal too, and the reruns' JSON equals each stored centre except that
main writes three more keys (`mixed`, `g_mixed`, `full_step_xi1`) in the files made without `--mixed`; no shared value
differs. The two b3 logs of `B3_borel.md` are in the table at the end of its §5.3.

## 9. Proposed text for README.md, PROOF.md and A_certify.md

(For the coordinator; numbers to be checked against §6 before use.)

**PROOF.md §4, after the paragraph on Theorem A(M = 1):** "Beyond one harmonic ([proof/A_M.md](proof/A_M.md)). The point
certificate is posed on the full (M + 1)-dimensional system of D-jumps at ξ₁ = 0.3, in coordinates that follow the
higher harmonics' zero manifold to first order (hier.py's linear predictor), with a preconditioner whose outer rows are
the Schur-corrected outer condition and whose inner rows are the interval Newton step for the higher-harmonic
unknowns; the preconditioner is applied to the Lohner sets before any interval hull, so the leakage cancels in a point
matrix before any interval product. At M = 3 this certifies, given the M-harmonic start-value lemma
(`fixed_point_M.start_data_M`) and Braaksma's theorem, exactly one simple zero of the D-jump function in an explicit
parallelepiped of outer half-width 10⁻¹⁰, with A ∈ [2.72647588563034, 2.72647588563142] and
ω/ω∞ ∈ [1.01560309485744, 1.01560309485803]. Theorem A(3) follows as in [A_lemmas_M.md](proof/A_lemmas_M.md) §6 once
its hypotheses H2 (the 6b₁ covering) and H3 (lemma 6a(3) on this run's state box) are discharged. M = 5 is not
certified yet: its box runs are a queued local-machine task (A_M.md §7)."

**A_certify.md §7 ("From M = 1 to M = 5"), a closing line:** "Done at M = 3 in [A_M.md](A_M.md): the de-mixing and the
Schur correction are a choice of preconditioner, the inner unknowns are measured from the linearized zero manifold, and
one Krawczyk test on the whole system does what the nested test would. Multiprecision is needed for the preconditioner
(condition about 10⁷ at M = 3 in raw jump units) but not for the integration, which runs at 256 bits as at M = 1."

**README, where the M = 3 and M = 5 zeros are quoted (the selection-rule section):** "At M = 3 the zero is certified
(computer-assisted, given the M-harmonic start-value lemma; proof/A_M.md §6.2):
A ∈ [2.72647588563034, 2.72647588563142], ω/ω∞ ∈ [1.01560309485744, 1.01560309485803]. hier.py's and nested.py's zeros
agree with it to within their own spread (at most 1.2×10⁻¹¹). At M = 5 the zero is numerical evidence (hier.py, refined
by Newton steps in proof/A_M.md §6.3); its certificate runs are queued."

A log cited here as `logs/<name>.log` that is not in `solver/proof/logs/` is in the raw-data repository
(choptuik-large-d-raw) as `I1318-moved/solver/proof/logs/<name>.log`.
