# Theorem A with M harmonics: the start-value lemma and lemmas S, 6a, 6b₀, 6b₁

This note generalizes the parts of Theorem A(M = 1) ([A_certify.md](A_certify.md) §4.4–4.5, §11, §12) that turn a point
certificate into the theorem, from one harmonic to M harmonics (M = 3 and 5). The point certificate itself (validated
integration and a Krawczyk test at one radius, `solver/proof/certify_M*.py`, notes in `proof/A_M.md`) is built
separately and is not duplicated here. Everything is written so that it can be applied to that certificate's box and
path once they exist; §7 lists exactly what waits for them.

Status words as in AGENTS.md: *proved* (by hand), *certified* (computer-assisted, the trusted code named),
*conditional* (with the hypothesis named), *numerical evidence*. The one fact assumed throughout, as at M = 1, is
Braaksma's summability theorem for the existence of the lateral solutions y± and their asymptotics
([C_selection.md](C_selection.md) Lemma B4(M)). Lemma 6a(3) and the M = 3 assembly are reviewed independently in
[A_M_review.md](A_M_review.md), and the lemma 6a and 6b₁ code at M = 5 by #39 (the summary below); the majorant code
of lemmas S and 6b₀ was read in #189, and at M = 3 a second implementation confirms it
([notes/P2_remaining.md](../notes/P2_remaining.md) §9, #354; §6.1). Another confirms lemma 6b₁(3)'s 183 disc
certificates and its covering (§10 there).

Contents

- [Summary](#summary)
- [1. The M-harmonic setting](#1-the-m-harmonic-setting)
- [2. The start-value fixed point (step (i))](#2-the-start-value-fixed-point-step-i)
- [3. Lemma S and lemma 6b₀](#3-lemma-s-and-lemma-6b)
- [4. Lemma 6a](#4-lemma-6a)
- [5. Lemma 6b₁](#5-lemma-6b)
- [6. Theorem A(M), conditional on the point certificate](#6-theorem-am-conditional-on-the-point-certificate)
  - [6.1 Theorem A(M = 5), stated once](#61-theorem-am--5-stated-once-40)
- [7. What waits for the point certificate](#7-what-waits-for-the-point-certificate)
- [8. Mutation table](#8-mutation-table)
- [9. Cost, and a proposed task for the local machine](#9-cost-and-a-proposed-task-for-the-local-machine)
- [10. Reproduce](#10-reproduce)
- [11. Proposed text for A_certify.md and PROOF.md](#11-proposed-text-for-a_certifymd-and-proofmd)

## Summary

| item | M = 3 | M = 5 | where |
|---|---|---|---|
| step (i): the start-value fixed point with derivatives in all M + 1 parameters | **certified** at the `hier.py` zero x̂, at points and over real (±10⁻⁶) and complex (±10⁻³(1 + i)) boxes, on the rays 3π/8 and 5π/16. The start data over x̂ ± 10⁻⁹ and x̂ ± 10⁻⁶ are certified on their Cauchy boxes as well, real parts x̂ ± (h + 10⁻³) and imaginary parts ± 10⁻³ (§2.4). Those Cauchy boxes contain the point certificate's start sets, and the complex box ±10⁻³(1 + i) does not. The stored runs cut the series at N = 94 and the certificate at N = 95, for which the lemma holds over x̂ ± 10⁻⁶ by a rerun (#862) | **certified**, the same. The Cauchy boxes of the start-data rows contain the point certificate's start sets at its truncation N = 132, and the complex box ±10⁻³(1 + i) does not (#484) | §2 |
| M = 1 reproduces `fixed_point.py` | start values and start data bit for bit; constants to 10⁻¹⁶ | | §2.4 |
| lemma S, lemma 6b₀ | **certified** over x̂ ± 10⁻⁶, R₊ = 0.01 (the M = 1 domain) | **certified** over x̂ ± 10⁻⁶, R₊ = 0.0064 | §3 |
| lemma 6a | **certified** with the certificate's state box at ξ₁ = 0.3: ρ₆ₐ = 0.034 (`lemmas_M_runs/lemma6a_M3_cert.*`); the flat estimate Λ ≤ 0.29 | **certified** on the point certificate's Krawczyk sub-box p̂ ± (10⁻¹⁸, 10⁻²⁶, 10⁻²⁷) at ξ₁ = 0.3, R₊ = 0.08, k = 20: ρ₆ₐ = 0.0790 (`lemmas_M_runs/lemma6a_M5_cert.json`, #413), with the centre passed as `--x` = p̂; its controls partial, swap and coords fire. The runs below enclosed G_slow⁻¹ with `acb_mat.inv`, whose overestimate put ρ₆ₐ at 0.21 to 0.23 (§4.2). #184's gave ρ₆ₐ = 0.212 at p̂, and #39's float flow at p̂ lies within 5×10⁻⁸ of B's radius (raw `I184-macm3/`, 5866dd4; #184). Reproduced at p̂ on win2: ρ₆ₐ = 0.2081 from its own B (raw `I196-win2/`, 1bcd9da; #196). Cross-loaded under #111's rule, macm3's B gives 0.2121 on win2 (#196) and win2's B gives [0.2081327461 ± 2.7×10⁻¹¹] on macm3 (raw `I220-macm3/`, 21520ab; #220), so each enclosure gives ρ₆ₐ < 1 on the other machine. The last ball and win2's own, [0.2081327454 ± 8.8×10⁻¹²], are disjoint by 6.4×10⁻¹⁰, as #111 explains for bounds built from upper bounds. The first runs, below, were centred on the stored double-precision zero x̂, 7.9×10⁻¹⁰ from p̂, because `lemma6_jump_M.py` falls back to x̂ when the box file has no `x` key (#39); they are not proofs at p̂. On x̂ ± (10⁻¹⁸, 10⁻²⁶, 10⁻²⁷): ρ₆ₐ = 0.231 (0.088 on the sub-box 10⁻²⁰, 10⁻²⁷, 10⁻²⁸; at p̂ on that sub-box, 0.0873 on win2, #195); its controls partial, swap and coords fire (raw `I103-macm3/`, 684657c; #103). The whole 10⁻¹⁰ box does not pass: its start box makes B too wide (ρ₆ₐ = 39 at 10⁻¹⁶, #97). Reproduced on win2 (Windows, python-flint 0.9.0; raw `I104-win2/`, f71b04c; #104): ρ₆ₐ = 0.218 from its own B. Cross-loaded (#110), the two B have identical midpoints and radii that differ in the ninth digit, and win2 with macm3's B gives [0.2309898806 ± 4.0e-11] against macm3's [0.2309898799 ± 4.4e-13]: ρ₆ₐ is λ/(1 − λ) times a maximum of upper bounds, which move with every radius. Both machines run FLINT 3.6.0: most of the gap is the reload, which rounds each stored radius up to arb's 30-bit mag (macm3's own B reloaded gives [0.2309898805 ± 3.1e-11]), and the rest is the radii's ninth digit. So both are valid bounds (the criterion of #111) | §4 |
| lemma 6b₁ | **certified** on the point certificate's box p̂ ± 1.1×10⁻⁹ (C¹ mode, 183 discs, check C1–C8 passes); a second implementation certifies all 183 discs, its arc discs on boxes that contain the certificate's if its own non-rigorous values of y⁺ are right, and passes the covering's geometry (P2_remaining.md §10, #354; §5.3) | **certified** on p̂ ± 10⁻¹⁸ (C¹ mode, all 366 discs of rows 0–17, the covering check C1–C8 passes; its controls fire: a dropped tile (9, 5) fails the check and the wrong-sign mutation certifies 0 of 38 discs; the C¹ sets' planted-truth check passes at h = 10⁻⁹; raw `I37-macm3/`, `I113-macm3/`, `I38-macm3/` 6694698; #37, #112, #113, #38). Reproduced on win2 (Windows, python-flint 0.9.0 with FLINT 3.6.0; raw `I121-win2/`, 0547f83; #121): all 366 discs certify and the check passes, with the same disc counts and Lohner steps per row, max Λ equal to three digits and box radii 0.93–1.10 times macm3's. Reproduced on aarch64 Linux as well (#853, §10). Every disc's verdict rechecks from stored inputs alone, and C1–C8 pass over those verdicts (#415, §5.3) | §5 |
| Theorem A(M) | **certified** (H0–H3 of §6 hold, §7) | (H0)–(H3) of §6 hold with X_c the decimal box p(X), X = ±(9×10⁻¹⁹, 10⁻²⁶, 10⁻²⁷) in the chart around p̂, on which the certificate proves one simple zero (its Krawczyk test holds on the arb ball of radii (10⁻¹⁸, 10⁻²⁶, 10⁻²⁷), which contains X, and K(X) lies in X, §7): (H0) the stored start-data rows contain the run's start sets at its truncation (#484), (H1) p̂ lies within 10⁻⁹ of x̂ in every parameter (the certificate's `p` against `fixed_point_M.ZEROS[5]`), (H2) X_c ⊂ X_b, the covering's ball of radius 10⁻¹⁸ + 2.19×10⁻²⁷ around p̂ cut at 39 decimals, with slack 10⁻¹⁹, which does not rest on the rounding of that radius (§7, #871, #881), (H3) #184 (lemma 6a(5) at p̂, with its state box over the ball that contains X_c; #103's run was at x̂, #39). So Theorem A(5) follows as in §6, assuming Braaksma's theorem; the independent review (#39) confirmed lemma 6b₁(5) disc by disc and found the centre gap, closed by #184; a second validated integrator (CAPD 6.1.0, #189) contains the stored enclosures' flows (lemma 6b₁(5)'s ray and all 18 rows, rows 0, 9 and 17 in #189 and the other 15 in #208, raw `I189-mac/` 41823aa and `I208-mac/` 6dba590) and overlaps lemma 6a(5)'s X and B at x̂ and p̂ in every component, with 1470 of the 1482 real enclosures at p̂ inside I184's in 128-bit arithmetic (§4.4, #426) and found no error in `lipschitz_M` or the kmin check; its role is stated in §6.1 (#40) | §6–7 |

- **What carries over verbatim:** the inverse operators, domains and kernel bounds (the fast eigenvalue repeats across
  harmonics), the identification with y± (the same Stokes directions), lemma D, lemma G, the geometric gluing check (its
  code is reused unchanged) and the 6a argument.
- **What changes:** the labels s_μ = iμω.
  - On rays their weight cancels exactly, |(t/z)^{s_μ}| = 1, and the new "diag" splitting removes them from the
    contraction.
  - Elsewhere they are perturbations of size |s_μ|R₊. That forces R₊ ∝ 1/(Mω) in lemma S at M = 5, smaller start radii
    at M = 5, and more D-conditions in 6a: all (M + 1)/2 complex J_{D,μ}.
  - They make y⁺ about 30 times more sensitive to the parameters near |ξ| = 0.19. Together with the restart of each arc
    from a full box, that is why the M = 1 covering method fails on the innermost row at M = 3. The C¹ mean-value
    mode (§5.3) replaces it.
- **Found along the way:**
  - `fixed_point.py`'s weight exponent adapts to a wrong series, so a mutated coefficient yields a weaker but true
    lemma; `fixed_point_M.py` now checks the structural vanishing orders.
  - `hier.py` prints (B_ν, C_ν) only at intermediate iterates; `refine_zero_M.py` gives them at the final (A, ω).
  - The coords mutation of 6a is not caught at M = 1 (ρ₆ₐ = 0.12), on the pilot's state box at M = 3 (0.866), or on the
    certificate's own state box at M = 3 (0.928 since #413; 1.058 with `acb_mat.inv`'s looser inverse, A_M_review.md
    F8). It is caught at M = 5 (1.715). What guards the normalization is `lemma6_usys_M.py`'s test (c).

## 1. The M-harmonic setting

The truncated inner system is the one `solver/inner_stokes/lateral_np.py`, `inner_np.py` and `hier.py` integrate:
D, S on the odd harmonics |μ| ≤ M, C on the even harmonics |ν| ≤ M + 1, every product projected onto its result's
harmonics. That is 2(M + 1) + (M + 2) complex unknowns: 13 at M = 3, 19 at M = 5 (7 at M = 1). The profile and the
real parameters are those of `hier.py`:

```math
F = A\sin\theta + \sum_{\nu = 3, 5, \ldots, M}\big(B_\nu\sin\nu\theta + C_\nu\cos\nu\theta\big), \qquad x = (A,\ \omega/\omega_\infty,\ B_3, C_3, \ldots, B_M, C_M) \in \mathbb R^{M+1},
```

with $`F_{\pm1} = \mp iA/2`$ and $`F_{\pm\nu} = \mp iB_\nu/2 + C_\nu/2`$, holomorphic in x, so complex parameter boxes
make sense. In the variables of `fixed_point.py` (z = ξ², D = ξP, S = zQ, V = Q − (1 + s_μ)P, s_μ = iμω,
W = V + [(C − 1)Q], Ê = [P²/2]):

```math
P' = \frac{V + [(C-1)Q]}{2z}, \qquad
V' = \frac{V}{2z^2} + \frac{[(C-1)Q] + [(C-1)W]}{2z^2} + \frac{-(2+s_\mu)\,Q - (1+s_\mu)\,W + [[C\hat E]P]}{2z}, \qquad
C' = \tfrac12\,[C\hat E] .
```

Two structural facts organize everything below.

- **The fast eigenvalue repeats across harmonics.** The only rank-one singular term is V/(2z²), the same scalar on every
  V_μ. So the inverse operator of step (i), its domains, its kernel bounds and the rate a are exactly those of M = 1,
  and so are the Stokes directions: every label has the same exponential $`e^{-1/(2z)}`$, the Borel singularities sit at
  the same places, and y± are defined on the same sectors as at M = 1 ([C_selection.md](C_selection.md) Lemma B4(M)). It
  is also why Costin's rank-one theorems do not apply as stated and Braaksma's theorem is the one cited.
- **The labels enter only through s_μ = iμω in the O(1/z) terms.** The fast mode of label μ is
  $`e^{-1/(2z)}z^{-(3+2s_\mu)/2}`$ to leading order (times $`z^{\langle F^2\rangle}`$ with gravity), and
  $`\lvert z^{-s_\mu}\rvert = e^{\mu\omega\arg z}`$. On a ray from 0 this factor is the same at both ends of every
  integral, so it cancels; on any other path it does not, and its size, up to $`e^{3\pi\lvert\mu\rvert\omega/4}`$ over
  the sector, is the label weight (the $`e^{\pi\mu\omega/2}`$ of PROOF.md). Where the weights cannot be cancelled they
  are carried as perturbations of size |s_μ| |z|, which grow like Mω.

The selection condition is y⁺ ≡ y⁻, equivalently that the (M + 1)/2 complex Stokes multipliers S_1, S_3, …, S_M all
vanish: M + 1 real conditions on the M + 1 real parameters.

The system code is checked once, here, and then shared by every lemma (`lemma6_usys_M.py`, exit status 0 only if all
pass, run at M = 3 and 5; at M = 7 all pass too, the largest exact-arithmetic difference 1.7×10⁻⁵⁵, raw
`I360-sprite1/`):

| test | what is compared | M = 3 | M = 5 |
|---|---|---|---|
| (a) | M = 1: `SysXiM` = `validated_int.Sys`, `SysUM` = `lemma6_usys.SysU` (rhs and lin) | 1.4×10⁻⁵⁵ | 1.4×10⁻⁵⁵ |
| (b) | `SysXiM` against `inner_np.Inner.rhs` (numpy, the code `hier.py` integrates), relative | 3.5×10⁻¹⁶ | 1.4×10⁻¹⁵ |
| (c) | `SysUM` against `SysXiM` through the exact change of variables and the chain rule | 4.0×10⁻⁵⁸ | 6.4×10⁻⁵⁸ |
| (d) | `fixed_point.residual_numerators` (the system step (i) encodes) against `SysUM` | 9.2×10⁻⁵⁹ | 8.0×10⁻⁵⁹ |
| (e) | lin against the series derivative of rhs, both classes, ω direction included | 5.3×10⁻⁵⁶ | 5.7×10⁻⁵⁵ |
| (f) | `rhs_gen_M` (the disc lemma's right-hand side) against `SysUM.rhs` | 1.6×10⁻⁵⁸ | 2.5×10⁻⁵⁷ |

So the chain from the system `hier.py` solves, through the ξ-form of the integrators, to the (P, V, C) form of the
start-value lemma and the disc lemma, is closed. (b) is the only link to independent code, and it is in double
precision.

## 2. The start-value fixed point (step (i))

Code: `solver/proof/fixed_point_M.py`. It imports the majorant machinery of `fixed_point.py` unchanged (`Maj`, `MD`,
`conv`, `poly_maj`, `tail_maj`, `intbound`, `residual_numerators`) and adds the harmonic sets of M, the profile
parameters, a second splitting of the fast row, jets in all M + 1 parameters, and the start ray as a parameter.

### 2.1 Statement

**Lemma FP(M).** Let M be odd, θ ∈ (π/4, 3π/4) the argument of the start ray (so arg z = 2θ and the kernel rate
a = −cos(2θ)/2 is positive; θ = 3π/8 is the ray of `fixed_point.py`, θ = 5π/16 that of `inner_np.py`), r₀ > 0, and X a
parameter set (a point, a real box or a complex box in the M + 1 parameters). Let Y_N be the formal series truncated
at N terms, N optimal at the centre of X. Suppose the computation of `fixed_point_M.run_M` succeeds:

- every coefficient of the residual numerators below its structural first nonzero order is a ball containing 0;
- the integral operator T has weighted Lipschitz constant Λ < 1 on the ball of radius ρ, and ‖T(0)‖ + Λρ < ρ.

Then for every x ∈ X, on the ray arg ξ = θ, 0 < |ξ| ≤ r₀, the truncated M-harmonic system has a solution Y = Y_N + η
with ‖η‖ ≤ ρ, and it is the only one in that ball. Every solution with η = o(|z|^{k+1}) along the ray is this one, and
the same holds on the conjugate ray. So y⁺ is the solution on arg ξ = θ and y⁻ the one on arg ξ = −θ. With `--sector=d`
the same holds on every ray |arg ξ − θ| ≤ d, and the fixed points there form one analytic function.

### 2.2 Proof

**What carries over verbatim from §4.4.** None of the following uses M; the harmonic sets enter only as the index sets
of the convolutions.

- the integral equation for the slow components p and c, integrated from 0;
- the norms: r^{−k} on p and v, r^{−k−1} on c, and the weighted maximum over components with Perron weights;
- the majorant calculus: every function is bounded by K|t|^q, products and harmonic convolutions by the triangle
  inequality, derivative majorants by the product rule, and differences by the mean value inequality on the convex ball;
- the forcing: the residual numerators vanish identically below their first order, which is checked by containment of 0;
- the contraction check;
- the identification of the fixed point with y⁺: the operator is of Volterra type, every bound is non-decreasing in R,
  the regular ODE has unique solutions, and y⁺ − Y_N = O(z^N) on its sector by Braaksma's theorem. That sector does not
  depend on M (§1).

**What is new: the fast row.** Two splittings are proved.

*Plain* (the splitting of §4.4). The principal part is V/(2z²), the kernel is $`e^{1/(2t)-1/(2z)}`$, and on the ray
$`\lvert e^{1/(2t)-1/(2z)}\rvert = e^{-a(1/\lvert t\rvert - 1/\lvert z\rvert)}`$. The label terms −(3 + 2s_μ)V/(2z) stay
in Φ_v. Their Lipschitz entries are |3 + 2s_μ|/2 times the weighted bound of $`t^{k-1}`$, min(1/k, R/a). At M = 5, μ =
±5, |3 + 2s_μ|/2 = 19.1 and the entry is 0.48 at k = 40. That is why the plain contraction degrades with M (§2.4).

*Diag* (rays only). The principal part is V/(2z²) − (3 + 2s_μ)V/(2z). With

```math
(2+s)\,Q + (1+s)\,W = (3+2s)\,V + (2+s)(1+s)\,P + (1+s)\,[(C-1)Q],
```

the remainder is
$`\Phi_v = \frac{[(C-1)Q] + [(C-1)W]}{2z^2} + \frac{-(2+s)(1+s)P - (1+s)[(C-1)Q] + [C\hat EP]}{2z} + \rho_v`$. The
homogeneous solution is $`\varphi_\mu(z) = e^{-1/(2z)}z^{-(3+2s_\mu)/2}`$ (principal branch on the ray), and

```math
v(z) = \int_0^z K_\mu(t, z)\,\Phi_v(t)\,dt, \qquad K_\mu(t, z) = e^{\frac{1}{2t}-\frac{1}{2z}}\Big(\frac tz\Big)^{(3+2s_\mu)/2} .
```

On a ray t/z = ϱ/r ∈ (0, 1] is real and positive, so $`\lvert(t/z)^{s_\mu}\rvert = 1`$ for every label when ω is real.
(Over the complex Cauchy box that supplies the derivative columns,
$`\lvert(t/z)^{(3+2s_\mu)/2}\rvert = (t/z)^{3/2 - \mu\,\mathrm{Im}\,\omega} \le 1`$ needs
$`\lvert\mu\,\mathrm{Im}\,\omega\rvert \le 3/2`$; at M = 3 it is at most 0.0115, A_M_review.md F3.) Then

```math
\lvert K_\mu(t, z)\rvert = e^{-a\left(\frac1\varrho - \frac1r\right)}\Big(\frac\varrho r\Big)^{3/2} \le e^{-a\left(\frac1\varrho - \frac1r\right)} .
```

So both kernel bounds of §4.4 hold unchanged (∫ ≤ r^{m+2}/a for m ≥ −2, and ∫ ≤ r^{m+1}/(m+1) from |K| ≤ 1), and the
label-dependent diagonal entries leave the Lipschitz matrix.

- *Uniqueness.* A solution with η = o(r^k) satisfies the integral equation:
  $`\lvert\varphi_\mu(z)\rvert = e^{a/\lvert z\rvert}\lvert z\rvert^{-3/2}`$ grows faster than every power as z → 0
  along the ray, so the homogeneous component must vanish. This is the boundary-term argument of §4.4, with φ_μ in place
  of $`e^{-1/(2z)}`$.
- *Sector.* The ray integrals from 0 are path-independent in the sector: $`K_\mu(t, z)\Phi_v(t)`$ is analytic in t there
  (one continuous branch of the power), and it decays as t → 0 because Re(1/t) → −∞ uniformly in the sector. This is
  the argument of §11.3, last paragraph. ∎

The diag splitting is not valid on other paths. There $`\lvert(t/z)^{s_\mu}\rvert = e^{-\mu\omega(\arg t - \arg z)}`$,
the label weight, which reaches $`e^{3\pi\lvert\mu\rvert\omega/4}`$ on the paths of lemma S. The code refuses to combine
the diag splitting with lemma S's kernel bound (mutation `diagpath`, §8).

### 2.3 Start data with parameter derivatives

`start_data_M` is the interface `fixed_point.start_data` gives at M = 1 (§4.5), for M + 1 parameters:

- Y_N and its derivatives in all M + 1 parameters, exactly, by first-order jets carried through the same recursion over
  the real box X;
- η over X, from the fixed point over X;
- the derivatives of η by Cauchy's estimate, |∂η/∂x_i| ≤ sup|η|/c over the complex box X + c(1 + i). The polydisc of
  radius c around each point of X lies in that box, and η is holomorphic there (a uniform limit of holomorphic Picard
  iterates).

```
import fixed_point_M as FPM
xi0, vals, ders, (eta_bound, deta_bound) = FPM.start_data_M(x, M, r0, arg, theta_sign=+1, cauchy="1e-3", diag=True)
```

x is a list of M + 1 real arb balls (the box X, made at 320 bits or more from decimal strings), in the order
(A, ω/ω∞, B₃, C₃, …). `vals` is the state at ξ₀ = r₀e^{iθ} in `lateral_np.py`'s order
[D_μ (odd μ ascending), S_μ, C_ν (even ν ascending)], valid for every x ∈ X, and `ders[i]` is the list of ∂/∂x_i of
those components, valid over X. ω∞ = 2π/1.64389375, as in the solvers.

### 2.4 Results

**M = 1 reproduces fixed_point.py** (`python3 fixed_point_M.py --check-m1`, exit status 0,
`lemmas_M_runs/check_m1.log`):

| | fixed_point.py | fixed_point_M.py at M = 1 |
|---|---|---|
| at x̂, ray 3π/8, r₀ = 0.1: N, k, contraction, forcing, ρ | 53, 40, 0.291842, 1.315553×10⁴⁸, 7.430851×10⁴⁸ | the same; upper bounds equal to 8×10⁻¹⁷ relative |
| complex box ±10⁻³(1 + i): contraction, forcing, ρ | 0.292255, 8.569284×10⁶⁹, 4.843148×10⁷⁰ | the same, to 10⁻²¹ relative |
| start values on both rays (7 balls each) | e.g. D₊₁ = 0.23063658495062 − 0.12113752692877i, radius 2.4×10⁻³⁴ | bit for bit, midpoints and radii |
| `start_data` over x̂ ± 10⁻⁹, Cauchy radius 10⁻³ (7 values, 14 derivatives) | | bit for bit |

The constants differ at 10⁻¹⁶ only through how a ball's radius is counted. `fixed_point.py` makes its rate √2/4 at
import time, at 53 bits, and takes Python's `max` of balls, where an undecided comparison keeps the first ball; this
module takes the largest upper bound. That can understate `fixed_point.py`'s bound by one ball radius, about 10⁻¹⁶
relative, which is immaterial next to the margin (0.29 against 1).

**M = 3 at the hier.py zero** x̂ = (2.726475886, 1.015603095, 0.144419478488, 0.011087425887). (A, ω/ω∞) are as
`hier.py --schur` printed them; (B₃, C₃) are re-solved at that (A, ω) by `refine_zero_M.py`, which leaves
|r₁| = 3×10⁻⁶ and |r₃| = 1.4×10⁻¹⁰ (`lemmas_M_runs/zero_M3.json`). Double-precision numerics, not rigorous; x̂ is within
about 5×10⁻¹⁰ of the zero in (A, ω/ω∞). Rows of kind "lemma" are the recommended configurations, which must hold;
"limit" rows are measured and reported; "control" must fail. `python3 fixed_point_M.py --table --Ms=3`, exit status 0
(`lemmas_M_runs/fixed_point_M_table_M3.json`):

| M | kind | configuration | start ray, r₀ | splitting | parameters | N | contraction | sup\|η\| at \|z\| = R | holds |
|---|---|---|---|---|---|---|---|---|---|
| 3 | lemma | point | 3pi/8, 0.085 | diag | point | 72 | 0.2564 | 2.9×10⁻³⁶ | yes |
| 3 | lemma | point | 3pi/8, 0.085 | plain | point | 72 | 0.4160 | 3.7×10⁻³⁶ | yes |
| 3 | lemma | real box | 3pi/8, 0.085 | diag | real ±1e-6 | 72 | 0.2564 | 1.1×10⁻¹² | yes |
| 3 | lemma | complex (Cauchy) box | 3pi/8, 0.085 | diag | complex ±1e-3(1+i) | 72 | 0.2571 | 2.4×10⁻⁹ | yes |
| 3 | lemma | point | 5pi/16, 0.0741 | diag | point | 94 | 0.3159 | 5.5×10⁻⁴⁶ | yes |
| 3 | lemma | point | 5pi/16, 0.0741 | plain | point | 94 | 0.5501 | 8.4×10⁻⁴⁶ | yes |
| 3 | lemma | real box | 5pi/16, 0.0741 | diag | real ±1e-6 | 94 | 0.3159 | 2.6×10⁻²⁰ | yes |
| 3 | lemma | complex (Cauchy) box | 5pi/16, 0.0741 | diag | complex ±1e-3(1+i) | 94 | 0.3168 | 5.9×10⁻¹⁷ | yes |
| 3 | lemma | sector (old lemma) | 3pi/8 ± 0.2, 0.1 | diag | point | 53 | 0.5408 | 2.1×10⁻²⁷ | yes |
| 3 | limit | point | 3pi/8, 0.1 | diag | point | 53 | 0.3359 | 1.4×10⁻²⁷ | yes |
| 3 | limit | point | 3pi/8, 0.1 | plain | point | 53 | 0.5613 | 2.1×10⁻²⁷ | yes |
| 3 | limit | real box | 3pi/8, 0.1 | diag | real ±1e-6 | 53 | 0.3359 | 2.2×10⁻⁶ | yes |
| 3 | limit | complex (Cauchy) box | 3pi/8, 0.1 | diag | complex ±1e-3(1+i) | 53 | 0.3374 | 5.0×10⁻³ | yes |
| 3 | limit | sector (old lemma) | 3pi/8 ± 0.2, 0.1 | plain | point | 53 | 0.9888 | 8.2×10⁻²⁶ | yes |
| 3 | control | r0 too large | 3pi/8, 0.3 | diag | point | 3 | 16.3920 | — | **no** |

**M = 5 at the hier.py zero** (`--table --Ms=5`, `lemmas_M_runs/fixed_point_M_table_M5.json`):

| M | kind | configuration | start ray, r₀ | splitting | parameters | N | contraction | sup\|η\| at \|z\| = R | holds |
|---|---|---|---|---|---|---|---|---|---|
| 5 | lemma | point | 3pi/8, 0.07 | diag | point | 105 | 0.2500 | 3.2×10⁻⁴⁵ | yes |
| 5 | lemma | point | 3pi/8, 0.07 | plain | point | 105 | 0.4299 | 4.2×10⁻⁴⁵ | yes |
| 5 | lemma | real box | 3pi/8, 0.07 | diag | real ±1e-6 | 105 | 0.2500 | 5.1×10⁻¹⁷ | yes |
| 5 | lemma | complex (Cauchy) box | 3pi/8, 0.07 | diag | complex ±1e-3(1+i) | 105 | 0.2506 | 1.2×10⁻¹³ | yes |
| 5 | lemma | point | 5pi/16, 0.0622 | diag | point | 132 | 0.3095 | 3.4×10⁻⁵⁷ | yes |
| 5 | lemma | point | 5pi/16, 0.0622 | plain | point | 132 | 0.5838 | 5.6×10⁻⁵⁷ | yes |
| 5 | lemma | real box | 5pi/16, 0.0622 | diag | real ±1e-6 | 132 | 0.3095 | 1.6×10⁻²⁶ | yes |
| 5 | lemma | complex (Cauchy) box | 5pi/16, 0.0622 | diag | complex ±1e-3(1+i) | 132 | 0.3102 | 3.6×10⁻²³ | yes |
| 5 | lemma | sector (old lemma) | 3pi/8 ± 0.2, 0.1 | diag | point | 52 | 0.6384 | 6.8×10⁻²² | yes |
| 5 | limit | real box | 3pi/8, 0.085 | diag | real ±1e-6 | 72 | 0.3250 | 2.3×10⁻⁶ | yes |
| 5 | limit | complex (Cauchy) box | 3pi/8, 0.085 | diag | complex ±1e-3(1+i) | 72 | 0.3263 | 5.3×10⁻³ | yes |
| 5 | limit | point | 3pi/8, 0.1 | diag | point | 52 | 0.4142 | 4.2×10⁻²² | yes |
| 5 | limit | point | 3pi/8, 0.1 | plain | point | 52 | 0.8046 | 1.3×10⁻²¹ | yes |
| 5 | limit | real box | 3pi/8, 0.1 | diag | real ±1e-6 | 52 | 0.4222 | 5.2×10⁻¹ | yes |
| 5 | limit | complex (Cauchy) box | 3pi/8, 0.1 | diag | complex ±1e-3(1+i) | 52 | 44.8089 | — | **no** |
| 5 | limit | sector (old lemma) | 3pi/8 ± 0.2, 0.1 | plain | point | 52 | 1.4162 | — | **no** |
| 5 | control | r0 too large | 3pi/8, 0.3 | diag | point | 3 | 18.6888 | — | **no** |

**Start data with derivatives** (`--data-table`), real boxes around x̂, Cauchy radius 10⁻³, diag splitting. The value
and derivative radii are those of the balls handed to the integrator: the true variation over the box plus the
enclosure. The Cauchy part is the bound on |∂η/∂x| in the (p, v, c) variables:

| M | start ray, r₀ | real box | value radius | derivative radius | Cauchy part (p, v, c) | sup\|η\| over X |
|---|---|---|---|---|---|---|
| 3 | 3pi/8, 0.085 | ±1e-9 | 5.2×10⁻¹⁰ | 2.9×10⁻⁸ | 2.4×10⁻⁶ | 1.1×10⁻¹⁵ |
| 3 | 3pi/8, 0.085 | ±1e-6 | 5.2×10⁻⁷ | 1.3×10⁻⁶ | 2.4×10⁻⁶ | 1.1×10⁻¹² |
| 3 | 5pi/16, 0.0741 | ±1e-9 | 2.6×10⁻¹⁰ | 5.6×10⁻¹⁰ | 5.9×10⁻¹⁴ | 2.6×10⁻²³ |
| 3 | 5pi/16, 0.0741 | ±1e-6 | 2.6×10⁻⁷ | 5.6×10⁻⁷ | 5.9×10⁻¹⁴ | 2.6×10⁻²⁰ |
| 3 | 5pi/16, 0.0741, cut at N = 95 | ±1e-6 | 2.6×10⁻⁷ | 5.6×10⁻⁷ | 7.2×10⁻¹⁴ | 3.2×10⁻²⁰ |
| 5 | 3pi/8, 0.07 | ±1e-9 | 7.4×10⁻¹⁰ | 2.7×10⁻⁹ | 1.2×10⁻¹⁰ | 5.1×10⁻²⁰ |
| 5 | 3pi/8, 0.07 | ±1e-6 | 7.4×10⁻⁷ | 2.7×10⁻⁶ | 1.2×10⁻¹⁰ | 5.1×10⁻¹⁷ |
| 5 | 5pi/16, 0.0622 | ±1e-9 | 3.9×10⁻¹⁰ | 1.2×10⁻⁹ | 3.6×10⁻²⁰ | 1.6×10⁻²⁹ |
| 5 | 5pi/16, 0.0622 | ±1e-6 | 3.9×10⁻⁷ | 1.2×10⁻⁶ | 3.6×10⁻²⁰ | 1.6×10⁻²⁶ |

`start_data_M` runs the fixed point over the real box and over its Cauchy box, real parts x̂ ± (h + 10⁻³) and
imaginary parts ± 10⁻³, and it raises unless both hold. So each row above is certified on that complex box as well.
These Cauchy boxes are the sets that contain the point certificates' start sets (§7). The complex box x̂ ± 10⁻³(1 + i)
of the tables above does not: it is centred on x̂ with no margin, and a certificate's Cauchy box is centred on its own
p̂.

The truncation N is the optimal order at the centre of a run, and it is not a stable property of the zero. At M = 3
on the ray 5π/16 it is 94 at x̂ and at the centre of the certificate's h = 10⁻⁹ run, and 95 at the centre of its
h = 10⁻¹⁰ run, less than 3×10⁻¹³ away. With N = 95 the start data over x̂ ± 10⁻⁶ hold as well. That is the table's
row "cut at N = 95", with sup|η| ≤ 3.2×10⁻²⁰ over the box and a Cauchy part of 7.1973×10⁻¹⁴
(`python3 start_cover_M2.py --box=data/A_M_box_M3_1e-10.json --rerun`, `logs/start_cover_M3.log`; #862, #868). Its
value and derivative radii, 2.6476×10⁻⁷ and 5.5908×10⁻⁷, equal those of the row above to the five digits printed: the
variation over the box sets them, not the truncation. The other rows cut at the optimal order at x̂. At M = 5 the
order is 132 at x̂ and at the certificate's centre.

**Where the label weights show: the forcing over parameter boxes.** At a point, the forcing is the optimal truncation
error of the series, and it is far smaller near the zero than away from it. At the M = 3 zero, sup|η| at r₀ = 0.1 is
1.4×10⁻²⁷; at the cruder point (B₃, C₃ off by 6×10⁻¹⁰) it was 2.3×10⁻²⁴. That is expected: at a zero of the
multipliers the late orders lose their leading growth. Over a box they regain it at first order, because the zero is
simple. In ball arithmetic the residual's higher coefficients then lose all cancellation, and the forcing over a box of
half-width h grows like a constant times h:

- M = 1, r₀ = 0.1: about 10⁻⁷ h (§4.5);
- M = 3, r₀ = 0.1: about 2h;
- M = 5, r₀ = 0.1: about 5×10⁵ h. Over the complex box ±10⁻³ the contraction itself fails (Λ = 45), because the ball
  of η is no longer small.

A cruder estimate of the true variation (the jump of harmonic ν at the start point, ∝ h|∂S_ν|·|K′_ν|·e^{−1/(2R)},
with $`\lvert K'_\nu\rvert \sim e^{\pi\nu\omega/2}`$) is many orders smaller, so most of this is dependency loss in the
ball recursion. It is still a real cost. The label weights make the late orders of the higher harmonics large, and the
cure is a smaller start radius (a factor $`e^{-1/(2R)}`$): at r₀ = 0.0741 (M = 3) and 0.0622 (M = 5) on `inner_np.py`'s
ray, the complex box gives sup|η| = 5.9×10⁻¹⁷ and 3.6×10⁻²³. A mean-value form of the forcing (the residual at the
centre plus the box times its derivative from jets) would remove most of the loss; it is not implemented.

**Recommendation for the point certificate:**

- M = 3: the ray θ = 5π/16 at r₀ = 0.0741 (the start point of `inner_np.py`), diag splitting. Cauchy part of the
  derivatives 5.9×10⁻¹⁴, sup|η| over a 10⁻⁹ box 2.6×10⁻²³.
- M = 5: the same ray at r₀ = 0.0622, or θ = 3π/8 at r₀ ≤ 0.07.
- At M = 5, r₀ = 0.1 is too large for any box, and 0.085 gives Cauchy bounds too weak to use.

### 2.5 A second implementation of the contraction (#427)

Code: `solver/proof/fixed_point_M_b.py`. It imports python-flint and the standard library only, and shares no code with
`fixed_point.py`, `fixed_point_M.py`, `series_arb.py` or `validated_int.py`. `fixed_point_M_b_check.py` is a harness
that imports both implementations and compares them. Runs and logs: raw `I427-mac/`, b5d32f69.

**What it proves.** Lemma FP(M) with the diag splitting on a ray (or on every ray of a sector), at a point, on a real
box and on a complex box of parameters, with the conclusion in componentwise form: the fixed point η satisfies
$`\lvert\eta_i(z)\rvert \le w_i\lvert z\rvert^{k_i}`$ on 0 < |z| ≤ R for an explicit vector w. It then evaluates the
start set of lemma 6b₁ at s₀ in the variables of `SysUM`, with its derivative columns (jets of Y_N over the real box,
Cauchy's estimate for η over the complex box), and compares it with the stored one.

**What is done differently.**

- The system in z is re-derived from the equations of `inner_np.py`, and the series comes from a recursion written for
  it (the module's docstring has both).
- The residual of Y_N is computed by ball-polynomial arithmetic on the three equations.
- Majorants are polynomials in t = |z| with nonnegative coefficients, kept term by term together with their derivatives
  in the components of η. Q_N is bounded from its own coefficients.
- The fast kernel is bounded by one formula in place of the two of §4.4 (below).
- The contraction test is componentwise (below), and the weight exponent is k = N − 2, the largest for which
  y⁺ − Y_N = O(z^N) lies in the uniqueness class.

*Kernel bound.* With 1/ϱ = 1/r + τ, for a > 0, e ≥ 0 and m ≥ −2,

```math
\int_0^r e^{-a\left(\frac1\varrho - \frac1r\right)}\Big(\frac\varrho r\Big)^{e}\varrho^m\,d\varrho = r^{m+2} I_n, \qquad
I_n = \int_0^\infty \frac{e^{-a\tau}}{(1 + r\tau)^n}\,d\tau, \qquad n = m + 2 + e .
```

One integration by parts gives $`1 = a I_{n-1} + (n-1)\,r\,I_n`$, and $`I_{n-1} \ge I_n`$, so

```math
I_n \le \frac{1}{a + (m + 1 + e)\,r} .
```

It is below both bounds of §4.4, r^{m+2}/a and r^{m+1}/(m + 1). The exponent is e = 3/2 − μ Im ω, from the factor
(t/z)^{(3 + 2s_μ)/2} of the kernel (§2.2). The code uses its smallest value over the labels and the parameter set: 1.5
at real ω, and 1.4809 on the M = 5 Cauchy box.

*Componentwise test.* Let F_i ≥ ‖T(0)_i‖, and let L_ij(w) bound the norm of ∂(Tη)_i/∂η_j over the set
X_w = {‖η_i‖ ≤ w_i for every i}. If F + L(w)w < w in every component, then T maps X_w into itself, and it contracts in
the norm max_i ‖η_i‖/w_i with constant max_i (L(w)w)_i/w_i < 1. So T has exactly one fixed point in X_w (Banach). A
second vector w′ ≤ w with F + L(w)w′ ≤ w′ confines that fixed point to X_w′, because the Picard iterates from 0 stay
in the closed set X_w′. The code takes w along an approximate Perron vector of L and w′ ≈ (1 − L)⁻¹F, and checks both
inequalities in arb.

**M = 5 at the certificate's centre** p̂ (the `x` of the stored start set), r₀ = 0.07, N = 105, k = 103:

| parameters | rays | contraction constant | sup\|η\| at \|z\| = R (p, v, c) | holds |
|---|---|---|---|---|
| the point p̂ | arg ξ = 3π/8 | 0.1000 | 7.5×10⁻⁷⁵, 1.5×10⁻⁷², 1.5×10⁻⁷⁸ | yes |
| complex box p̂ ± (10⁻¹⁸ + 10⁻³)(1 + i) | arg ξ = 3π/8 | 0.1002 | 6.9×10⁻¹⁷, 1.4×10⁻¹⁴, 1.3×10⁻²⁰ | yes |
| the point p̂ | \|arg ξ − 3π/8\| ≤ 0.2 | 0.1135 | 9.3×10⁻⁷⁵, 1.8×10⁻⁷², 1.6×10⁻⁷⁸ | yes |
| complex box | \|arg ξ − 3π/8\| ≤ 0.2 | 0.1137 | 8.5×10⁻¹⁷, 1.7×10⁻¹⁴, 1.4×10⁻²⁰ | yes |
| the point p̂, k = 40 | \|arg ξ − 3π/8\| ≤ 0.2 | 0.2355 | 2.5×10⁻⁷⁴, 1.9×10⁻⁷², 6.4×10⁻⁷⁸ | yes |

The last row is the configuration of the stored data (`start_data_u`: sector 0.2, k = 40), for which `fixed_point_M.py`
gives 0.3671 with the kernel bounds of §4.4 and its own weights.

**The start set at s₀ = 405e^{−3iπ/4} against the stored one** (`I38-macm3/lemma6b1_runs_M5_cert/ray.json`,
`sets["0"]`, the C¹ start set that lemma 6b₁(5)'s ray and rows continue from):

- all 21 values (19 state components, w and A) overlap, and each of the second implementation's balls lies inside the
  stored one. The midpoints differ by 6×10⁻⁸⁰ to 5×10⁻⁷⁷; the stored radii are 2×10⁻⁷⁹ to 1.1×10⁻⁷⁶ (rounding at 256
  bits), the second implementation's at most 3.2×10⁻¹⁰³;
- all 126 derivative entries over X = p̂ ± 10⁻¹⁸ overlap, with radii 1 to 2 times the stored ones (at most 2.7×10⁻¹⁶
  against 1.9×10⁻¹⁶).

The same holds against win2's stored reproduction (`I121-win2/`, #121), and at M = 3 against the certificate's start
set at 262e^{−3iπ/4} (`lemma6b1_runs_M3_cert/ray.json`, p̂ ± 1.1×10⁻⁹, r₀ = 0.1, N = 53, k = 51): contraction constants
0.1674 at the point and 0.1681 on the complex box, 15 of 15 values and 60 of 60 derivative entries overlap.

**Planted truth and comparisons** (run before the M = 5 start set):

| check | what must hold | result |
|---|---|---|
| the linear problem (no gravity), M = 1, 3, 5 | the enclosure contains y⁺ = 2F_μ x^α U(α, ½, x), x = −1/(2z), α = (1 + s_μ)/2, with Kummer's U from arb | passes; the radius is 3.2 to 3.4 times the true distance at z₀ and 1.05 to 1.16 times near \|z\| = R |
| M = 1 with gravity | the enclosures of (D, S, C)(ξ₀) overlap `fixed_point.py`'s 7 start values | passes; midpoints equal to 6×10⁻⁹⁷ |
| the two Lipschitz matrices at the first implementation's N, k and ball, with the kernel bounds of §4.4 | every entry of the second is ≤ the first's and ≥ 0.8 of it; the same for the forcing | passes; ratios 0.88–1.00 (M = 1), 0.86–1.00 (M = 3), 0.81–1.00 (M = 5); forcing ratios 0.99995, 0.99985, 0.99998; contraction constants in the first's weights 0.2143 against 0.2145, 0.3354 against 0.3359, 0.25000 against 0.25004 |
| two truncations of the full M = 5 problem at p̂, N = 60 and 95 against 105 | the two enclosures of the one solution overlap at z₀ and at \|z\| = R | passes; the difference uses 0.83 and 0.68 of the summed radii at \|z\| = R |
| the fast kernel's bound (`--kernel`, #877): the 1417 cases that the module asks `fast_norm` for in five runs (M = 5 at x̂: the point, the complex box, the sector, k = 40; M = 3), at r = R, R/2, R/100, R/10⁴ and e = e_min, e_min + 0.05 | r^{pw} I_n lies at or below the bound, with I_n = U(1, 2 − n, a/r)/r enclosed by arb (Tricomi's U) | passes; 0 of 11336 values above, the largest 0.999815 of the bound. `review_867/rv_kernel.py` gives the same numbers by mpmath quadrature |

The lowest ratios of the third row are the entries p ← c and v ← c, where the second implementation's bound of Q_N is
the tighter one.

**Mutations** (each must fail, and does; exit status 3):

| mutation | what fires |
|---|---|
| `--mutate=radius` (r₀ = 0.3) | no contraction: weighted row sums 19.3 at the point |
| `--mutate=coef` (one series coefficient off by a relative 10⁻⁶) | the residual no longer vanishes below its structural orders |
| `--mutate=sign` (the sign of [G P], in the series, the residual and the jets) | a contraction for another system; none of the 19 state values and none of their 114 derivative entries overlaps the stored set |
| `--mutate=scale` ([G P] times 1 + 10⁻⁹) | the same: 0 of 19 and 0 of 114 |
| `--mutate=rho0` (the start point at \|u\| = 404) | 0 of 19 and 0 of 114 |
| `--planted --mutate=truth` (Kummer's α times 1 + 10⁻¹²) | the enclosure misses the mutated truth by 2.3×10⁻¹³ |
| `lip --mutate=drop` (the majorant without the [(C − 1)W] term) | the v rows fall to half of the first implementation's |
| `--two=60,105 --mutate=forcing` (the N = 60 forcing divided by 1000) | the N = 60 enclosure misses the N = 105 one by a factor 820 |
| `--kernel --mutate=offbyone` (the bound with a + (m + 2 + e)R, one integration by parts too many) | 2834 of the 11336 values exceed the bound, by up to 0.68% |

**What the two implementations share.**

- The hand-proved formulation of §4.4 and §2.2: the variables, the diag splitting, the integral operator and the
  component norms.
- The hand-proved steps that no code checks: the vanishing of the residual below its structural orders (both codes test
  only that those balls contain 0), the identification of the fixed point with y⁺ by Braaksma's theorem, and Cauchy's
  estimate.
- The centre p̂, the box and the Cauchy radius; the rule for N; python-flint 0.9.0 with FLINT 3.6.0.

Of `start_data_u`'s pipeline the second implementation replaces `run_M` at the point and on the Cauchy box,
`series_jet_M`, the evaluation at z₀ and the η discs. It does not replace `lohner_c1`, which turns the values and
columns into the stored Lohner set; the comparison is made with that set.

**The point certificates' start data (#866).** A certificate calls `start_data_M` at its centre p̂ and over the hull
of its box, and each call proves the fixed point on its real set and on that set's Cauchy box. `fixed_point_M_b.py`'s
`start_data` gives the same data, the state (D, S, C) at ξ₀ with its parameter derivatives, and
`fixed_point_M_b_check.py cert` compares the two on the four sets of a stored box file, which
`start_cover_M2.cert_data` rebuilds. The first implementation's side is a rerun of the certificate's own calls, since
the box files store only their η bounds (raw `I866-mac/`):

| | M = 3, `data/A_M_box_M3_1e-10.json` | M = 5, `data/A_M2_box_M5_1e-10.json` |
|---|---|---|
| start ray, r₀, N, k | 5π/16, 0.0741, 95, 93 | 5π/16, 0.0622, 132, 130 |
| contraction constant at p̂, on its Cauchy box, over the hull, on its Cauchy box | 0.0984, 0.0987, 0.0984, 0.0987 | 0.0886, 0.0888, 0.0886, 0.0888 |
| sup\|η\| at \|z\| = R (p, v, c): at p̂, over the hull, on the Cauchy boxes | 4.7×10⁻⁶⁵, 1.7×10⁻²⁵, 9.3×10⁻¹⁸ | 1.0×10⁻⁹⁶, 1.3×10⁻³², 4.6×10⁻²⁴ |
| start values at p̂ that overlap | 13 of 13, midpoints within 2.1×10⁻⁹⁵ | 19 of 19, midpoints within 3.0×10⁻⁹⁵ |
| derivative entries at p̂ that overlap | 52 of 52 | 114 of 114 |
| derivative entries over the hull that overlap | 52 of 52 | 114 of 114 |
| second-order jets of Y_N over the hull (against `certify_M2.series2`) | | 1197 of 1197 |
| `--mutate=sign` | 0 of 13 values, 0 of 104 derivative entries | 0 of 19 values, 0 of 228 derivative entries |
| `--mutate=radius` (r₀ = 0.3) | no contraction, row sums 18.8 | no contraction, row sums 21.5 |

The truncation N is the second implementation's own choice and equals the certificate's in both cases. The M = 5
boxes with h = 10⁻⁹ and 10⁻¹¹ (`data/A_M2_box_M5_1e-9.json`, `_1e-11.json`) give the same verdicts in every row, with
the same four contraction constants (#870, raw `I870-mac/`).

`fixed_point_M_b_check.py cert2` also assembles the C² start data of the M = 5 run a second time and compares them with
`certify_M2.start_data2`'s (#869, raw `I869-mac/`). The second-derivative column of a pair (j, k) is D²Y_N over the
hull along the chart's directions, from the second implementation's recursion on series of length 3, plus the Cauchy
bound e_q(2ν/(c − hw))² of D²η with e_q its own bound of η on the Cauchy box at p̂, plus the chart's Γ term from its own
derivatives over the hull. On each of the three boxes (h = 10⁻⁹, 10⁻¹⁰, 10⁻¹¹):

- all 19 values and all 114 entries of the first-derivative columns V0_k = Dy⁺(ξ₀; p̂)T_k overlap, each inside the
  first's ball;
- all 399 entries of the 21 second-derivative columns overlap. At h = 10⁻¹⁰ the radii are at most 3.9×10⁻¹⁰ against
  2.2×10⁻¹⁰, and the bound of D²η is 7.7×10⁻²⁰ against 9.96×10⁻¹⁹;
- with the second implementation's D²Y_N dropped (`--mutate=w0`) none of the 399 entries overlaps, and with the sign
  mutation nothing overlaps (exit 3).

The chart (T, Γ, the directions and the pair list) is the certificate's own.

The M = 5 box run was then repeated from the second implementation's start data, which are 1.7 times wider in the
second-derivative columns (`fixed_point_M_b_check.py box2`, which calls `certify_M2.box2_run` with `start_data2`
replaced; #880, raw `I880-mac/`). It takes the stored run's 2118 + 863 + 101 steps, and its Krawczyk test passes
(`kraw`):

| Krawczyk test | relative margins, from the second implementation's start data | stored run |
|---|---|---|
| the run's whole box, h = 10⁻¹⁰ | 0.996, 0.998, 0.889, 0.889, 0.912, 0.911 | 0.996, 0.998, 0.889, 0.889, 0.912, 0.911 |
| the sub-box ±(10⁻¹⁸, 10⁻²⁶, 10⁻²⁷) | 1.000, 1.000, 0.986, 0.986, 0.951, 0.951 | 1.000, 1.000, 0.980, 0.980, 0.932, 0.932 |

The two enclosures of the zero overlap in every parameter. Neither of two mutated runs reaches ξ₁, so neither
yields a certificate, and neither reaches a Krawczyk test:

- with the sign of [G P] flipped in the start data, the arc was stopped by hand after 52550 steps, against 863, with
  the step size down to 10⁻⁶;
- with [G P] times 1 + 10⁻⁹, the ray and the arc take the clean run's steps (2118 and 865), and the real axis was
  stopped by a step cap fixed beforehand, after 3217 steps against 101 (`box2 --mutate=scale --cap=6200`, exit 3).

Reproduce, from `solver/proof/` (python-flint 0.9.0; each command exits 0 only if its check passes, and takes under
15 s unless a time is given):

```
git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../../choptuik-large-d-raw    # once, beside the checkout
RAY=../../../choptuik-large-d-raw/I38-macm3/lemma6b1_runs_M5_cert/ray.json
python3 fixed_point_M_b.py --planted --M=5
python3 fixed_point_M_b_check.py m1
python3 fixed_point_M_b_check.py cli                # the plain command line against a 512-bit reading of --x
python3 fixed_point_M_b.py --kernel                 # the fast kernel's bound against its integral
python3 fixed_point_M_b_check.py lip --M=5
python3 fixed_point_M_b.py --M=5 --two=60,105 --compare=$RAY
python3 fixed_point_M_b.py --M=5 --start --rho0=405 --h=1e-18 --cauchy=1e-3 --compare=$RAY
python3 fixed_point_M_b.py --M=5 --start --rho0=405 --h=1e-18 --cauchy=1e-3 --compare=$RAY --mutate=sign    # exits 3
python3 fixed_point_M_b_check.py cert --box=data/A_M_box_M3_1e-10.json                # the M = 3 certificate, 15 s
python3 fixed_point_M_b_check.py cert --box=data/A_M2_box_M5_1e-10.json --second      # the M = 5 certificate, 3 min
python3 fixed_point_M_b_check.py cert2 --box=data/A_M2_box_M5_1e-10.json              # its C² start data, 3 min
python3 fixed_point_M_b_check.py box2 --box=data/A_M2_box_M5_1e-10.json --out=/tmp/b.json   # the box run again, 55 min
python3 fixed_point_M_b_check.py kraw --box=/tmp/b.json --stored=data/A_M2_box_M5_1e-10.json --sub=1e-18,1e-26,1e-27
```

`I427-mac/run_i427.sh` has all 32 runs of #427 and `I866-mac/run_i866.sh` the 6 of #866, with their exit statuses in
each folder's `exits.txt`.

The second implementation's runs were reproduced on aarch64 Linux (#901; Raspberry Pi 5; raw `I901-rpi5/` 2d3a07b8)
and on Windows (#908; winb, Python 3.14.10; raw `I908-winb/` c3445583), both with python-flint 0.9.0 and FLINT 3.6.0.
On each, all 53 runs gave their required exit status: 27 checks exit 0 and 26 mutations exit 3. Every printed number
and verdict equals the Mac's. That covers the contraction constants of the 33 logs that print one, the overlap counts
of all 53, and the midpoints and radii of the four JSON start sets. So the second implementation reproduces on all
three platforms, as the first does.

## 3. Lemma S and lemma 6b₀

Code: `solver/proof/lemma6_sector_M.py`.

### 3.1 Statement

**Lemma S(M).** Let R₊ > 0, U₀ = √2/R₊ and D = {z : 1/z ∈ U₀ + K}, K = {−3π/4 ≤ arg w ≤ 0}, as in §11.3. Suppose
the computation of `lemma_S_M` succeeds for X: plain splitting, the strict kernel bound with
a_eff = √2/4 − kR₊/2 (no slow-type alternative on fast rows), weights symmetric under μ ↦ −μ, Λ < 1 and
F + Λρ < ρ. Then for every x ∈ X the truncated M-harmonic system has a solution Y = Y_N + η on D, with η analytic in
the interior of D and in the weighted ball. It is unique in that ball, and it is y⁺.

**Lemma 6b₀(M).** If lemma S(M) holds with R₊ and the old sector lemma (Lemma FP(M) with `--sector=0.2` at θ = 3π/8 and
a radius r_O with r_O² ≥ R₊ sin 0.4: 0.1 up to M = 5, 0.07 at M = 7) holds for X, then for every x ∈ X, y⁺ extends
analytically to the interior of
Ω₀ = {0 < |ξ| ≤ (R₊ sin 0.4)^{1/2}, 0 ≤ arg ξ ≤ 3π/8}, continuously to its boundary, and to the real segment
0 < ξ ≤ (R₊/√2)^{1/2}.

### 3.2 Proof

**Verbatim from §11.3–11.4.** These parts do not use M:

- the domain D, its three geometric properties (radius and coverage, star shape, the path), and the fast operator
  along u + s e^{−3iπ/4};
- the kernel inequality, which gives the bound $`\lvert z\rvert^{m+2}/(a - (m+2)R_+/2)`$ and hence a_eff;
- the symmetric weights;
- the identification proof. It uses only that y⁺ − Y_N = O(|z|^N) on a sector containing D(U₀′) for large U₀′, and
  that sector is the same for every M (§1).

Lemma 6b₀(M) follows from lemma S(M) and the old sector lemma exactly as in §11.4: D contains the directions
0 ≤ arg z ≤ 3π/4 − 0.4 up to radius R₊ sin 0.4; the sector lemma covers 3π/4 − 0.4 ≤ arg z ≤ 3π/4 up to
|z| = r_O² ≥ R₊ sin 0.4; and the two overlap in a connected set where both are y⁺.

**What changes.** The path of lemma S is not a ray, so the splitting must be plain, and the label terms are
perturbations with Lipschitz entries |3 + 2s_μ|R₊/(2a_eff). These grow like |μ|ω, so lemma S needs R₊ roughly
proportional to 1/(Mω). The old sector lemma is on rays, so it can use the diag splitting, and the label weight drops
out there. ∎

### 3.3 Results

**Where lemma S closes** (`--scan`, at the point x̂; `lemmas_M_runs/lemmaS_scan_M3.json`, `lemmaS_scan_M5.json`). The
contraction constant, by r₊ (R₊ = r₊²) and weight exponent k:

| r₊ | M = 1 (§11.3) | M = 3, k = 10 / 20 / 30 | M = 5, k = 10 / 20 / 30 |
|---|---|---|---|
| 0.1 | 0.4903 (k = 30) | 0.829 / 0.825 / 0.945 | **1.186 / 1.183 / 1.354 (fails)** |
| 0.09 | | 0.682 / 0.644 / 0.690 | 0.980 / 0.927 / 0.993 |
| 0.08 | | 0.557 / 0.502 / 0.510 | 0.803 / 0.725 / 0.737 |
| 0.07 | | 0.450 / 0.388 / 0.378 | 0.650 / 0.563 / 0.549 |
| 0.06 | | 0.358 / 0.297 / 0.279 | 0.517 / 0.431 / 0.406 |
| 0.05 | | 0.278 / 0.223 / 0.203 | 0.402 / 0.324 / 0.295 |

The contraction at fixed R₊ grows with M through the label terms, as §3.2 predicts. At M = 3 the M = 1 domain
(R₊ = 0.01) still closes, so G₀ and the 6b₁ annulus are those of M = 1. At M = 5 it does not, and R₊ = 0.0064
(contraction 0.72 at k = 20) gives g₀ = 1/(R₊ sin 0.4) = 401.2.

**Over the box X₆ = x̂ ± 10⁻⁶** (`lemma6_sector_M.py --box=1e-6`, exit status 0):

| M | R₊ (r₊²) | k | parameters | lemma S contraction | old sector lemma (diag, k = 40) | Z | flat estimate Λ plain / diag | all |
|---|---|---|---|---|---|---|---|---|
| 3 | 0.1² | 20 | x̂ ± 1e-6 | 0.8252 | 0.5408 | 0.004489 | 0.2923 / 0.2199 | yes |
| 5 | 0.08² | 20 | x̂ ± 1e-6 | 0.7247 | 0.6493 | 0.004489 | 0.4233 / 0.2979 | yes |

**Lemma S(3), lemma 6b₀(3) and the flat estimate at M = 3: certified** over X₆ = x̂ ± 10⁻⁶ (trusted code:
`lemma6_sector_M.py`, `fixed_point_M.py` and `fixed_point.py`'s majorant helpers, python-flint). Lemma S(3) and lemma
6b₀(3) are confirmed by a second implementation in mpmath intervals that shares none of this code
([notes/P2_remaining.md](../notes/P2_remaining.md) §9, #354); the flat estimate is not.

- Lemma S: R₊ = 0.01, k = 20, a_eff = 0.2536, contraction ≤ 0.8252.
- Old sector lemma: diag splitting, k = 40, contraction ≤ 0.5408.
- Lemma 6b₀(3): y⁺ is analytic for 0 < |ξ| ≤ 0.0624, 0 ≤ arg ξ ≤ 3π/8, and on the real segment up to 0.0840, for every
  x ∈ X₆. These radii are exactly those of M = 1.
- Flat estimate at Z = 0.004489 (ξ_a = 0.067): Λ ≤ 0.2923 (plain) or 0.2199 (diag).

**Lemma S(5), lemma 6b₀(5) and the flat estimate at M = 5: certified** over X₆ = x̂ ± 10⁻⁶ at the M = 5 zero
x̂ = (2.718579189, 0.999228404, 0.149203574672, 0.014719052460, 0.008405346879, 0.001470345176). (A, ω/ω∞) are from
`hier.py --schur`; the B, C are re-solved at that (A, ω), with Schur-corrected |r₁| = 6.3×10⁻⁶ and r₃, r₅ at about
3×10⁻¹⁰ (`lemmas_M_runs/zero_M5.json`).

- Lemma S: R₊ = 0.0064 (r₊ = 0.08), k = 20, a_eff = 0.2896, contraction ≤ 0.7247.
- Old sector lemma: diag splitting, contraction ≤ 0.6493.
- Lemma 6b₀(5): y⁺ is analytic for 0 < |ξ| ≤ 0.0499 (|u| ≥ 401.2), 0 ≤ arg ξ ≤ 3π/8, and on the real segment up to
  0.0673, for every x ∈ X₆.
- Flat estimate at the same Z = 0.004489, which still lies in D's real reach R₊/√2 = 0.004525: Λ ≤ 0.4233 (plain) or
  0.2979 (diag).

So at M = 5, G₀ shrinks to |u| > 402, and the 6b₁ annulus grows to 25 ≤ |u| ≤ 402 (§5.1).

## 4. Lemma 6a

Code: `solver/proof/lemma6_jump_M.py` (the backward flow and ρ₆ₐ) and `lemma6_sector_M.py` (the flat estimate).

### 4.1 Statement

Let ψ = y⁺_ℝ − y⁻_ℝ = y⁺_ℝ − σ(y⁺_ℝ) on the real axis, where σ maps the label μ to −μ and conjugates. Its D-components
at ξ₁ are $`\psi_{D,\mu}(\xi_1) = J_{D,\mu}(\xi_1) = D^+_\mu(\xi_1) - \overline{D^+_{-\mu}(\xi_1)}`$, with
$`J_{D,-\mu} = -\overline{J_{D,\mu}}`$.

**Lemma 6a(M).** Let B₁ be a box that contains y⁺_ℝ(ξ₁; x) for every x ∈ X. Suppose:

- lemma S(M) holds for X with R₊ ≥ √2 Z, Z = ξ_a²;
- the flat estimate holds on (0, Z] with ‖T₀‖ ≤ Λ < 1;
- the backward computation of `lemma6_jump_M.py` from the hull of B₁ and σ(B₁) succeeds with ρ₆ₐ < 1.

Then for every x ∈ X:

```math
J_{D,\mu}(\xi_1; x) = 0 \ \text{ for } \mu = 1, 3, \ldots, M \iff \psi \equiv 0 \iff y^+ \equiv y^- \iff S_1(x) = S_3(x) = \cdots = S_M(x) = 0 .
```

### 4.2 Proof

The three steps of §11.5 carry over, with these dimensions.

- **Hypothesis.** If all J_{D,μ}(ξ₁) with μ > 0 vanish, then ψ_{D,μ}(ξ₁) = 0 for every μ of either sign, so
  ψ(ξ₁) = (0, u) with u = (ψ_S, ψ_C) ∈ ℂ^{2M+3}.
- **Step 1, the flat estimate.** On 0 < z ≤ Z, both y⁺ and y⁻ = σ(y⁺(z̄)) lie in the ball of lemma S, since σ maps the
  ball to itself under symmetric weights. So ψ = b + T₀ψ exactly, with b = (0, $`e^{1/(2Z)-1/(2z)}`$β, 0) and β = v_ψ(Z)
  ∈ ℂ^{M+1}, β_{−μ} = −conj(β_μ). The slow components are integrated from 0 and the fast ones backward from Z, with the
  kernel bound $`z^{n+2}/(\tfrac12 - (n+2)Z)`$ and a_r = ½ − kZ.
  - The real axis is a ray, so the diag splitting is also valid here. With the label terms in the principal part the
    kernel gains (t/z)^{(3+2s)/2}, whose modulus is (t/z)^{3/2} ≤ (Z/z)^{3/2} for z ≤ t ≤ Z; that shifts n by 3/2 and
    gives a_r = ½ − (k + 3/2)Z.
  - In either splitting, b's weighted norm is attained at z = Z, because $`z^{-k}e^{-1/(2z)}`$ (times (Z/z)^{3/2} in the
    diag case) increases on (0, Z] when (k + 3/2)Z < ½.
  - Hence ε := ‖ψ − b‖ ≤ Λ/(1 − Λ)‖b‖, |p_μ(Z)| ≤ Z^k ε/w_{p,μ} and |c_ν(Z)| ≤ Z^{k+1} ε/w_{c,ν}.
- **Step 2, the backward flow.** The C¹ Lohner integrator of `validated_int.py`, unchanged, on the ξ-form
  `lemma6_usys_M.SysXiM`, runs from the hull of B₁ and σ(B₁) along the real axis to ξ_a, with the identity as
  variational columns. The hull is convex and contains y⁺(ξ₁) and y⁻(ξ₁), hence the segment between them. So
  ψ(ξ_a) ∈ B ψ(ξ₁), where B encloses DΦ over the hull. With T_a the exact change of variables
  (p = D/ξ, v = S/ξ² − (1 + iμω)D/ξ, c = C) and G = T_a B restricted to the u-columns,
  (p, c)(Z) = G_slow u and β = G_fast u. G_slow is (2M + 3) × (2M + 3): M + 1 rows of p and M + 2 of c, against
  M + 1 S-columns and M + 2 C-columns.
- **Step 3, the contraction in β.** If G_slow is invertible over the whole ball, then β = H(p, c)(Z) with
  H = G_fast G_slow⁻¹, and

```math
\max_\mu w_{v,\mu}\lvert\beta_\mu\rvert \le \rho_{6a}\max_\mu w_{v,\mu}\lvert\beta_\mu\rvert, \qquad
\rho_{6a} = \frac{\Lambda}{1-\Lambda}\,\max_\mu w_{v,\mu}\sum_j \lvert H_{\mu j}\rvert\,\frac{Z^{k_j-k}}{w_j} .
```

ρ₆ₐ < 1 gives β = 0, then b = 0 and ψ = T₀ψ with ‖T₀‖ < 1, so ψ = 0 on (0, Z], and y⁺ ≡ y⁻ by uniqueness for the ODE.
The multipliers are the coefficients of the first exponential term of y⁺ − y⁻ (Lemma B4(M)), so they all vanish.
Conversely, y⁺ ≡ y⁻ gives ψ ≡ 0 and J = 0 trivially. That S₁ = … = S_M = 0 gives ψ ≡ 0 is Levinson's theorem for the
fast block, the step D3 ⇒ D1 of [A_stokes_link.md](A_stokes_link.md) section 1.2. The existence of the zero does not use
it; its uniqueness in the box does when it is stated for the S_ν and not for J. ∎

The code encloses G_slow⁻¹ by preconditioning (Krawczyk 1969; Rump 2010, §10). With R an approximate inverse of
mid G_slow, taken as a point matrix, it proves ‖I − R G_slow‖∞ ≤ δ < 1 over the whole ball. So every G_slow in the ball
is invertible, and X = (R G_slow)⁻¹ = I + E X lies within δ/(1 − δ) of I, so G_slow⁻¹ = X R lies in the enclosure the
iteration X ← I + E X builds from that start (`inv_precond`). This replaced `acb_mat.inv`'s interval elimination in
#413. On #103's B, δ = 4.97×10⁻⁴ and the largest radius of the enclosure is 1.10×10⁻⁴, against 4.11 before, and an
independent review with exact rational inverses found it sound (`review_413/`).

**What changes with M, and what does not.**

- *Unchanged: the fast decay along the real axis.* It is label-independent, since $`\lvert\xi^{-2s_\mu}\rvert = 1`$ for
  real ξ. The weights $`e^{\pi\mu\omega/2}`$ only relate β_μ to S_μ by non-zero factors, which does not matter for
  β = 0 ⇔ S = 0.
- *Changed: the number of conditions.* One complex D-component is the whole jump at M = 1. At M harmonics, all
  (M + 1)/2 complex components J_{D,μ}, μ > 0, are needed, because u must have as many entries as there are slow rows.
  If J_{D,3} is dropped, ψ_{D,±3}(ξ₁) joins u and G_slow becomes 9 × 11, which no argument of this kind can invert
  (mutation `partial`, §8). The de-mixed residuals r_ν of `hier.py` are an invertible linear image of the J_{D,μ}
  ([PROOF.md](../PROOF.md) §4; `inner_np.residual_demixed`), so a certificate of their simultaneous zero is a
  certificate of the hypothesis.

**Simplicity.** The argument of §11.7 carries over verbatim. At a zero x*, φ = ∂ψ/∂x_j solves the variational
equation along y⁺ = y⁻ and obeys the same flat estimate and backward inclusion, since its coefficients lie in the same
hulls. So the real-linear map 𝓛 : ∂Σ ↦ ∂J_D(ξ₁), now from ℝ^{M+1} to ℝ^{M+1}, is injective. Since
DJ_D(x*) = 𝓛 ∘ DΣ(x*), the Jacobian DΣ(x*) is non-singular whenever DJ_D(x*) is.

### 4.3 Results

**Flat estimate: certified** at M = 3 and 5 over X₆ = x̂ ± 10⁻⁶, at Z = 0.004489 (ξ_a = 0.067, the M = 1 value), §3.3:

| M | Λ plain | Λ diag | largest entries |
|---|---|---|---|
| 1 (§11.5) | 0.1513 | | |
| 3 | 0.2923 | 0.2199 | v±3 ← p±3: 1.16 |
| 5 | 0.4233 | 0.2979 | v±5 ← p±5: 2.6 |

The largest entries come from the (1 + s)(2 + s)P/(2z) coupling, which grows like (μω)².

**Backward flow and ρ₆ₐ: a pilot, not a proof** (`lemma6_jump_M.py --pilot`, `lemmas_M_runs/lemma6a_pilot_M3_xi0.2.*`).
B₁ is the double-precision y⁺(0.2) at x̂ (from `lateral_np.py`'s path, the ray 3π/8 from 0.085 to 0.2 and the arc at
0.2), inflated by 10⁻¹⁰. That is the role the point certificate's box plays; here it is not rigorous. Lemma S and the
flat estimate are over X₆, and ω is a ball over X₆.

| | M = 1 (§11.5, rigorous) | M = 3 (pilot) |
|---|---|---|
| ξ₁ → ξ_a | 0.3 → 0.067 | 0.2 → 0.067 |
| start hull radius | (box run, h = 10⁻⁹) | 3.9×10⁻¹⁰ |
| Lohner steps, time | 291, 61 s | 389, 3014 s |
| max radius of B | 2.1×10⁻⁶ | 1.1×10⁻³ |
| entries of G_slow⁻¹, of H = G_fast G_slow⁻¹ | ≤ 1.26, ≤ 7.7 | ≤ 1.13, ≤ 10.7 |
| ρ₆ₐ | 4.22×10⁻³ | **3.04×10⁻²** |

From the certificate's matching radius ξ₁ = 0.3, at its centre p̂, the same pilot gives **ρ₆ₐ = 0.050** (§7). From x̂
it fails, because x̂ is too far from the zero for a hull at 0.3 (§7).

The pilot is not platform-independent (#1158). At 43c8c104 (`LOHNER_ORDER=24`) the same unit gives on Linux
(`I1158-dh370/pilot_B_regen/`) and on Windows (`I1158-win2/long-regen/ctl_43c8c104/`) the same log and the same
`Gslow_inv_max` and `H_max` to the last digit, but ρ₆ₐ = [0.03043281131 ± 2.4×10⁻¹³] against [0.03043281120 ±
5.9×10⁻¹³], and a saved B that differs in 724 of its 733 leaves (relative change up to 0.39). A run at main 24430df0
on Windows gives the same as at 43c8c104 there. The table above agrees with both to the digits quoted. The stored
pilot files are not regenerated on a second platform: B is the Linux regeneration, and the `xi0.2`, `xi0.3` and
`xi0.3_phat` files are as first run.

So the 6a computation works at M = 3 with a margin of about 20–30, as numerical evidence. B is wider than at M = 1. One
plausible contributor, not separated out here: ω ranges over X₆ (10⁻⁶) in this pilot, against a 10⁻⁹ box at M = 1.
The run itself is the cost to plan for: about 50 minutes at load 15–19.

### 4.4 Lemma 6a(5)'s B in multiprecision CAPD (#426)

#189's double-precision CAPD run of 6a(5)'s backward flow overlaps all 1482 real enclosures of I184's X and B at p̂
(38 of X, four per complex entry of B by Cauchy–Riemann), but only 928 lie inside them. Code:
`solver/proof/review_189/capd_m5.cpp`, mode `c1mp` (CAPD 6.1.0's `MpC1Rect2Set` in MPFR intervals), and `compare.py`.
Raw: `I426-mac/`.

**Why the double run is not inside.** Every one of its 554 misses is a radius, not a position: its midpoints are within
9×10⁻⁴ stored radii of I184's, and its radius is up to 4.47 times the stored one (B entries of rows D±5, S±5
against columns D±1, S±1, C₀). The radius comes from the step's Jacobian evaluated over the whole state set, which does
not depend on the precision.

**Pilot** (the leg ξ 0.3 → 0.29, 4% of the path, from the same start box; one process at nice 10 on an Apple M5):

| run | steps | time | B's largest radius | radius / double's, worst block (median) |
|---|---|---|---|---|
| `c1`, double, order 20, tol 10⁻¹⁷ (#189's settings) | 3 | 5 s | 1.570×10⁻¹⁰ | 1 |
| `c1mp`, 128 bits, order 20, tol 10⁻¹⁷ | 3 | 34 s | 1.578×10⁻¹⁰ | 1.00 |
| `c1mp`, 128 bits, order 24, tol 10⁻³⁰ | 7 | 102 s | 8.50×10⁻¹¹ | 0.61 |
| `c1mp`, 160 bits, order 24, tol 10⁻⁴⁰ | 16 | 210 s | 6.43×10⁻¹¹ | 0.49 |
| `c1mp`, 128 bits, order 16, tol 10⁻³⁰ | 27 | 167 s | 5.97×10⁻¹¹ | 0.47 |

The worst block is the 80 real entries of the rows and columns above. At #189's settings the 128-bit run gives the
double run's radii (median ratio 0.9998). Smaller steps, which only the multiprecision run can take at its tolerance,
narrow B, and order 12 at 10⁻³⁰ (stopped at s = 0.3) gains only 8% more than order 16, at +290% time.

**Protocol** (fixed before the full run).

- Run: `capd_m5 c1mp` at 128 bits, order 16, tol 10⁻³⁰, from #189's start box (`I189-mac/inputs/start6a_I184_phat.txt`:
  the hull of y and σ(y) at ξ₁ = 0.3 from I103's box file, w over p̂ ± 10⁻¹⁸) along the real axis to ξ_a = 0.067,
  with a 4-hour cap on wall time.
- Comparison: `compare.py a --expect=inside` against `I184-macm3/B_M5_sub1e-18_phat.json`, exactly, in rationals.
- Acceptance (#426): all 1482 inside, and the coefficient mutation of #189 (`--eps=1e-5`: the 2 of −(2 + s)Q scaled by
  1 + 10⁻⁵), run with the same settings, misses I184's X or B in some component (`compare.py a --expect=miss`, exit 0).
- Forecast: 2.5 hours per run (about 1460 steps at 6.2 s). Scaling each entry of the double run's B by its pilot
  ratio puts 1388 of 1482 inside (1368 with the median ratio 0.51), so the acceptance is expected to fail.

**Results.** The run took 1440 steps in 9090 s, as forecast. All 1482 enclosures overlap I184's, and **1470 lie
inside**, against 928 for the double run:

| run | steps | time | inside: all, X, B | B's largest radius | worst radius / I184's |
|---|---|---|---|---|---|
| #189's, double, order 20, tol 10⁻¹⁷ | 155 | 433 s | 928, 36, 892 | 2.14×10⁻⁵ | 4.47 |
| `c1mp`, 128 bits, order 16, tol 10⁻³⁰ | 1440 | 9090 s | 1470, 38, 1432 | 8.78×10⁻⁶ | 1.05 |

I184's B has largest radius 3.03×10⁻⁵. The 12 not inside are the four real enclosures of each of the entries in rows
D₅, S₅ and D₋₅ of column C₀. Each is wider than I184's by at most 4.8%, sticks out by at most 7.1×10⁻⁸ (0.047 of
I184's radius), and has its midpoint within 2.9×10⁻¹⁰ of the summed radii. Over the whole path B's radii fall to 0.30
of the double run's (median; 0.23 in the worst block), more than on the pilot leg, so the forecast of 1368–1388 inside
missed on the low side. Every entry of this B lies inside the double run's.

**Mutation.** #189's coefficient mutation (`--eps=1e-5`) with the same settings took 1440 steps in 8936 s. Its
enclosures miss I184's in 421 of 1482 components (37 of X's 38, 384 of B's 1444; up to 3.9×10⁵ stored radii past X),
and `compare.py a --expect=miss` exits 0, so the check can fail.

**What is shared with the certificate.** The start box (the hull at ξ₁ = 0.3 from I103's box file, from which I184's
run also starts, with I184's range of w), the system as stated in §1, which #189 transcribed into `capd_m5.cpp`, and
the path 0.3 → 0.067. Not shared: the arithmetic (MPFR intervals, not arb balls), the Taylor and Lohner code (CAPD, not
`validated_int.py` and `lemma6_common.py`), the vector field's code (not `lemma6_usys_M.SysXiM`), and the readers
(`compare.py` and `stored.py` read the stored balls exactly, in rationals, without python-flint). The settings were
chosen after I184's B and #189's comparison were known, from the pilot alone, and fixed before the full run.

**Verdict.** #426's acceptance is not met: 1470 of 1482 inside. The second integrator still confirms B as
consistent (every component overlaps), and its enclosures now lie inside X and inside all of B but three entries of
column C₀, which they pass by under 5% of the stored radius. The summary's "contains the stored enclosures' flows"
holds for 6b₁(5)'s boxes, which #189 found to contain CAPD's; for B it is overlap, with 1470 of 1482 inside.
On the pilot leg, smaller steps still narrowed B: order 16 at 10⁻³⁴ takes +70% steps and time over 10⁻³⁰ and
narrows those 12 enclosures by 3–4% (`pilot_p128_o16_t1e-34`). Scaled from leg to path as the step from #189's settings
to 10⁻³⁰ scaled (exponents 1.5–2.1), that forecast all 1482 inside, with D₅'s entry at 0.98 of I184's radius, in about
4.2 hours: a thin margin on a rough forecast. Over the whole path the smaller steps did not narrow B (the finer run
below).

**Protocol of the finer run** (fixed before it, approved by the owner).

- Run: `capd_m5 c1mp` at 128 bits, order 16, tol 10⁻³⁴, from the same start box along the same path, with a 6-hour cap
  on wall time.
- Acceptance: the same, all 1482 inside, by `compare.py a --expect=inside`. Only if it passes, #189's coefficient
  mutation runs at the same settings (also capped at 6 hours) and must miss, by `--expect=miss`.
- Forecast: about 4.2 hours, all 1482 inside, with B[D₅][C₀] at 0.98 of I184's radius.
- This is the last setting tried; if it fails, the result stands at the better of the two runs.

**Results of the finer run.** It took 2474 steps (2450 forecast) in 22,654 s of wall time. The Mac was shared with
other sessions' jobs, which slowed the run to as much as 18 s a step. Unloaded it took 6.1–6.5 s a step, as the 10⁻³⁰
run did, or about 4.3 hours in all. One deviation: the 6 h cap was deferred by t5, 30 minutes before it would have
fired, when the run was forecast to reach the cap 2–6 minutes short of its end, near s = 0.996. t5 stopped the timeout
wrapper; capd_m5 itself was not touched, and its computation and settings are unchanged. The rc 124 in
`exits.txt` comes from the deferred alarm, not from a stopped run, and the log reaches the end of the path. All 1482
enclosures overlap I184's, and **1466 lie inside**, 4 fewer than at 10⁻³⁰. So the acceptance fails (`compare.py` exit
3), and the mutation was not run.

| run | steps | time | inside: all, X, B | B's largest radius | worst radius / I184's |
|---|---|---|---|---|---|
| `c1mp`, 128 bits, order 16, tol 10⁻³⁰ | 1440 | 9090 s | 1470, 38, 1432 | 8.78×10⁻⁶ | 1.05 |
| `c1mp`, 128 bits, order 16, tol 10⁻³⁴ | 2474 | 22,654 s | 1466, 38, 1428 | 8.07×10⁻⁶ | 1.10 |

The 16 not inside are the four real enclosures of each of the entries in rows D₅, D₋₅, S₅ and S₋₅ of column C₀. Each
is wider than I184's by at most 9.9%, sticks out by at most 1.48×10⁻⁷ (0.099 of I184's radius), and has its midpoint
within 2.8×10⁻¹⁰ of the summed radii. Entry by entry against the 10⁻³⁰ run, B's radii fall to 0.94 (median; 0.57–1.42),
but in the worst block they grow to 1.06 (median; 0.97–1.09), and the four entries of column C₀ widen by 5–9%. X's
radii do not change. So the pilot leg's narrowing of 3–4% did not carry over to the whole path, and the forecast missed:
D₅'s entry is at 1.10 of I184's radius, not 0.98. Why the smaller steps widen column C₀ over the whole path was not
studied. As registered, this was the last setting tried, so the result stands at the 10⁻³⁰ run's: 1470 of 1482 inside.

**Reproduce** from `solver/proof/review_189/`, with CAPD built with MPFR by `../capd_check/build.sh` and RAW a clone of
the raw-data repository (`I426-mac/scripts/a_c1mp.sh` runs both and writes the logs into its folder):

```
./build.sh
nice -n 10 build/capd_m5 c1mp $RAW/I426-mac/inputs/start6a_I184_phat.txt $RAW/I426-mac/inputs/path6a.txt \
  --prec=128 --order=16 --tol=1e-30 > a.log                                         # 2.5 h on an Apple M5
python3 compare.py a a.log $RAW/I184-macm3/B_M5_sub1e-18_phat.json --expect=inside  # 1470/1482 inside, exit 3
```

The mutation adds `--eps=1e-5` to the run (2.5 h) and compares with `--expect=miss` (1061/1482 overlap, exit 0). The
finer run sets `--tol=1e-34` (about 4.3 h unloaded) and compares as the first (1466/1482 inside, exit 3).

## 5. Lemma 6b₁

Code: `solver/proof/lemma6b1_cover_M.py` (design, runs, check), `lemma6b1_disc_M.py` (lemma D) and
`lemma6b1_estimate_M.py` (planning, double precision).

### 5.1 Statement

**Lemma 6b₁(M).** Suppose every run of the covering design of `lemma6b1_cover_M.py` for M and X succeeds (all discs
certified) and the check passes (C1–C7 of §12.3, and C8 with g₀ of §5.2). Then for every x ∈ X, y⁺ extends analytically
to an open set G = G₀ ∪ ⋃ T_jk that contains the annular sector A₁ = {u_in ≤ |u| ≤ u₁, −3π/4 ≤ arg u ≤ 0}, where
u₁ = max(260, g₀) and u_in is the design's inner radius (`CONF[M]`: 25 up to M = 5, 44 at M = 7). Here
G₀ = {|u| > g₀, −3π/4 − 0.4 < arg u < 0}, where y⁺ is analytic by lemma 6b₀(M).

- At M = 1 and 3, g₀ = 257 and u₁ = 260, so A₁ is 0.062 ≤ |ξ| ≤ 0.2, 0 ≤ arg ξ ≤ 3π/8.
- At M = 5, g₀ = 402 and u₁ = 402, so A₁ is 1/√402 ≤ |ξ| ≤ 0.2, 0 ≤ arg ξ ≤ 3π/8, where 1/√402 = 0.049875 to six
  decimals. It meets lemma 6b₀(5)'s region 0 < |ξ| ≤ 0.0499 (|u| ≥ 401.2, §3.3), so the two lemmas cover
  0 < |ξ| ≤ 0.2.
- At M = 7, u_in = 44, so the two lemmas cover only 0 < |ξ| ≤ 1/√44 = 0.15076 to five decimals: the point
  certificate's arc must lie inside, and at M = 7 it runs at ρ_arc = ξ₁ = 0.15 (|u| = 44.4). The rows inside
  |u| = 155 need discs smaller than r = 24 (`disc_params`; the probe of raw `I360-win2/m7_cert015/pilot6/`).

### 5.2 Proof

**Verbatim from §12.** None of the following depends on M:

- **Lemma D.** Its proof uses only that the system is polynomial in y and in z = 1/u. `lemma6b1_disc_M.certify` is the
  same computation with nd components; at M = 1 it reproduces `lemma6b1_disc.certify` exactly (§5.3).
- **Lemma G, the gluing.** It needs only the identity theorem and uniqueness for a regular ODE.
- **The geometric conditions C2–C8 and their check.** `lemma6b1_cover_M.py check` calls `lemma6b1_cover.check`
  unchanged, with its design, run directory and G₀ pointed at the M versions. C8's outer radius is u₁ (below).
- **The agreement points** on the arcs, on the ray, and at s₀ ∈ G₀.

**What changes.**

- The system: `SysUM` with nd = 2(M + 1) + (M + 2) components.
- The start box at s₀ = ρ₀e^{−3iπ/4}: the old sector lemma for M over X, with the diag splitting.
- The radius g₀ of G₀, which comes from lemma S(M): g₀ is the bound 1/(R₊ sin 0.4) rounded up to an integer. This
  gives 257 at M = 1 and 3 (R₊ = 0.01, bound 256.79) and 402 at M = 5 (R₊ = 0.0064, bound 401.24). The 0.4 is twice
  the sector lemma's half-width 0.2 in arg ξ, and R₊ sin 0.4 is how far lemma S's domain reaches in the other
  directions (A_certify.md §11.4).
- C8, with g₀. A₁ must reach G₀, so its outer radius is u₁ = max(260, g₀), which is g₀ = 402 at M = 5. C8 asserts
  that the bands of the rows run from b₀ > u₁ down to a_last < 25, each overlapping the next, so the tiles cover A₁.
  At M = 1 and 3 this is §12.3's C8 (b₀ > 260). At M = 5 it is b₀ > 402. A C8 that stopped at 260 would leave
  260 < |u| ≤ 402 covered by rows 0–5 but not asserted.
- The disc radii and orders at the inner rows. At M = 3, y⁺ is larger near |ξ| = 0.2 (max |V| 8.6 against 4.5 at
  M = 1 on |u| = 25), and its nearest singularity is closer: the root-test estimate at 25e^{−3iπ/4} is 12.7, against
  15.0 at M = 1, where the branch point located in §12.1 is 15.8 away. So the rows with ρ < 32 use r = 6 and n = 50.
- How the values reach the discs. The M = 1 method (one Lohner set over the box, arcs restarted from the ray's hull)
  fails on the innermost row at M = 3. The C¹ mean-value mode of §5.3 replaces it, and needs no change to lemma D,
  lemma G or the check.
- The cost per disc and per Lohner step, from the dimension.

With these, the proof is that of §12.4: lemma D for each disc (C1), then lemma G with C2–C7, then C8. ∎

### 5.3 Results

**Planning (double precision, not rigorous; `lemma6b1_estimate_M.py`).** On the arcs |u| = ρ, from the start ray to
the real axis:

| \|u\| | \|ξ\| | M = 1: max \|P\|, \|V\|, \|C₀ − 1\| | M = 3: max \|P\|, \|V\|, \|C₀ − 1\| | root-test singularity distance at ρe^{−3iπ/4}, M = 1 / M = 3 |
|---|---|---|---|---|
| 262 | 0.0618 | 2.63, 0.23, 0.013 | 2.86, 0.33, 0.015 | |
| 100 | 0.1000 | 2.79, 0.65, 0.034 | 3.11, 1.01, 0.040 | 63 / 52 |
| 60 | 0.1291 | 2.98, 1.22, 0.058 | 3.41, 1.97, 0.069 | 45 / 36 |
| 40 | 0.1581 | 3.24, 2.12, 0.090 | 3.87, 3.61, 0.110 | 30 / 24 |
| 25 | 0.2000 | 3.85, 4.53, 0.154 | 5.01, 8.62, 0.198 | 15.0 / 12.7 |

The M = 1 column reproduces §12.1's table. At M = 1 the root test at 25e^{−3iπ/4} (15.0) is close to the distance to
the branch point located there (15.8).

**Lemma D at M = 1 reproduces lemma6b1_disc** (`python3 lemma6b1_disc_M.py`, exit status 0). On the M = 1 data, at
|u| = 102.16 (r = 24, n = 70) and 24.94 (r = 10, n = 40), Λ is 0.184226 and 0.438972 in both codes, and Λ and F₀
agree exactly.

**Disc radii (probe, not rigorous).** Discs certified around double-precision values of y⁺ with inflated boxes
(`probe_M3*.log`):

- The M = 1 radii work at M = 3 down to row 10.
- The innermost row's start-ray disc needs r = 6 (r = 8 gives Λ = 1.34 with 10⁻⁷ boxes).
- How much box radius a disc tolerates depends on where it sits. With r = 6, the start-ray disc of row 11 passes with
  2×10⁻⁵ boxes (Λ = 0.28) and fails with 10⁻⁴; the real-axis disc passes with 10⁻³.

The M = 3 design (`design --M=3`) therefore has the 12 rows of M = 1, with r = 6 below |u| = 32: 183 discs.

**The ray run over x̂ ± 10⁻⁸** (rigorous; `lemma6b1_runs_M3/ray_h1e-8.json`). The start box from the old sector lemma
has radius 5.8×10⁻⁷. Across the 11 legs, 903 steps:

| \|u\| | 235 | 209 | 182 | 155 | 129 | 102 | 80 | 62 | 47 | 36 | 27 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| radius (×10⁻⁷) | 1.06 | 1.16 | 1.27 | 1.40 | 1.93 | 3.09 | 5.51 | 10.7 | 25.2 | 69.8 | 254 |

At M = 1 the same run grew from 2.9×10⁻⁸ to 7.9×10⁻⁸.

**Row 11 over x̂ ± 10⁻⁸ fails** (`cover_M3_row11_h1e-8_hullrestart.log`). Discs 0–3 are certified (Λ ≤ 0.34). Then
the Lohner box grows from 2.5×10⁻⁵ at the arc's start to 2.7×10⁻³ (t = 0.18) and 5.6×10⁻² (t = 0.36), and disc 4 fails
(Λ = 2.2).
The first log stops there; the regenerated `cover_M3_row11_h1e-8_hullrestart.log` (main 24430df0, #1158) goes on:
disc 5 fails too (Λ = 3×10¹⁸, box 0.37) and the run ends in a step-size underflow at t = 0.461.

The cause, from `lemma6b1_estimate_M.py --arc=26.98` (double precision; `arc_diagnostic_M3_row11.log`):

- **The box at the arc start is real parameter spread.** y⁺ near 27e^{−3iπ/4} moves by about 630·h over the box
  (6.3×10⁻⁶ at h = 10⁻⁸). The same diagnostic at M = 1, on row 11 at 24.94 (`arc_diagnostic_M1_row11.log`), gives
  22h. The higher harmonics make y⁺ about 30 times more sensitive to the parameters near |ξ| = 0.19.
- **The linear flow would grow a restarted box only moderately.** Its largest absolute row sum stays at or below 18
  up to t = 0.73 and reaches 691 only at the real axis (at M = 1 it stays at or below 18 to the axis). The Lohner run
  exceeds that hull by 10–170× from t = 0.18 on. That excess is the quadratic feedback diagnosed in §11.4: a wide set
  widens every step's Jacobian, which widens the set. At M = 1 the same excess was about 13×: row 11's boxes reached
  1.8×10⁻⁵ against a hull of 1.4×10⁻⁶.

**A smaller box does not cure it** (h = 10⁻⁹; `cover_M3_ray.log`, `cover_M3_row11_h1e-9_hullrestart.log`). The ray
run scales exactly: 5.8×10⁻⁸ at the start, 2.5×10⁻⁶ at |u| = 27. On the arc the boxes are 10× smaller than at 10⁻⁸ up
to disc 4 (3.8×10⁻³). They still jump by 10–15× at the same discs as at h = 10⁻⁸, about 10⁴ times the true spread, and
disc 6 fails (box 1.4×10⁻², Λ = 2.5).
The regenerated log goes on: disc 7 fails too (Λ = 19.5, box 4.4×10⁻²) and the run ends in a step-size underflow at
t = 0.694.
So the excess is mostly the Lohner set's own growth on this arc after a restart
from a full box; it is not quadratic feedback alone.

**The C¹ (mean-value) mode** (`--c1`). The set over X is y(t; x̂) + V(t; X)(x − x̂):

- the single trajectory from the box centre is a Lohner set;
- the M + 1 parameter-derivative columns are Lohner sets of their own (`validated_int.Lohner`'s `var` and `dx`, the
  machinery of the box runs of §9);
- the step Jacobian is enclosed over that set, which by the mean value theorem contains every trajectory from X;
- each arc continues from the ray's exact Lohner state (c, Q, q and the columns, saved at every row radius in
  `ray.json`), not from its hull.

The start data at s₀ = 262e^{−3iπ/4} come from the old sector lemma evaluated at z₀ = 1/s₀:

- the value at x̂, with |η_j(z₀)| ≤ (ρ/w_j)|z₀|^{k_j};
- the derivatives in all M + 1 parameters over X, by jets plus Cauchy's estimate over X + 10⁻³(1 + i).

At M = 3, with h = 10⁻⁹:

- the centre is enclosed to 4×10⁻⁴⁴;
- the derivative columns are enclosed to 8×10⁻⁸ (|∂y/∂x| ≤ 1.3);
- the set over X has radius 1.6×10⁻⁹, against 5.8×10⁻⁸ for the box start.

A save and restore of the Lohner state contains the original set.

**The C¹ runs on the point certificate's box** (`lemma6b1_runs_M3_cert/`). The centre is the certificate's p̂ (`p_out`
of its `data/A_M_refine_M3_a.json`); the box is p̂ ± 1.1×10⁻⁹ in all four parameters. It contains the axis-aligned hull
of the certificate's tilted box with h = 10⁻⁹, and the hull of the h = 10⁻¹⁰ box it was running at the time of writing
around its later centre (8×10⁻¹⁸ away).

The ray run (resumed once after a container restart, from the saved Lohner state at row 6) has these set radii over X:

| \|u\| | 262 | 235 | 209 | 182 | 155 | 129 | 102 | 80 | 62 | 47 | 36 | 27 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C¹ set radius (×10⁻⁹) | 1.75 | 1.89 | 2.24 | 2.75 | 3.52 | 4.83 | 7.42 | 12.7 | 23.9 | 54.1 | 144 | 503 |
| hull run at h = 10⁻⁹ (×10⁻⁹) | 58 | 10.6 | 11.6 | 12.7 | 14.0 | 19.3 | 30.9 | 55.1 | 107 | 252 | 698 | 2530 |

At |u| = 27 the C¹ set (5.0×10⁻⁷) is about the true spread over this box (about 7×10⁻⁷ by the double-precision
diagnostic).

**Row 11, the hardest row: certified** (`row_11.json`, `cover_M3_cert_row11.log`). All 12 discs pass with
r = 6, n = 50: Λ ≤ 0.179, box radius ≤ 3.4×10⁻⁵ (at the real axis; at most 1.1×10⁻⁶ before the last two discs),
sup|y − y(c)| ≤ 7.5, 834 Lohner steps, 148 s on win2 in the regenerated log (1566 s in the first run). The hull runs
failed at disc 4 (h = 10⁻⁸) and disc 6 (h = 10⁻⁹) of this row.

`cover_M3_cert_ray.log` and `cover_M3_cert_row11.log` were regenerated on 2026-12-04 at main 24430df0 in one
uninterrupted run each (#1158). The first ray log was resumed at row 6 from a stored set whose radius had been
rounded up (7.49×10⁻⁹ against 7.42×10⁻⁹), so its later radii were about 1 % larger (row 11's box radius at disc 0
was 5.1×10⁻⁷ against 5.0×10⁻⁷). The new logs equal dh370's step 5 F3 run on Fedora (`I1159-dh370/step5-F3`) line for
line, and its `ray.json` and `row_11.json` leaf for leaf but the run times.

**All rows, and the check: lemma 6b₁(3) certified on the certificate's box** (`lemma6b1_runs_M3_cert/row_JJ.json`;
`python3 lemma6b1_cover_M.py check ...`, exit status 0, `lemmas_M_runs/lemma6b1_check_M3_cert.json`). Trusted code:
`lemma6b1_cover_M.py`, `lemma6b1_disc_M.py`, `lemma6_usys_M.py`, `fixed_point_M.py`, and from M = 1, unchanged,
`validated_int.Lohner`, `lemma6_common.py` and `lemma6b1_cover.check`.

| row | ρ_j | r, n | discs | Lohner steps | max Λ | max box radius | max sup\|y − y(c)\| | time |
|---|---|---|---|---|---|---|---|---|
| 0 | 262 | 24, 70 | 25 | 1299 | 0.185 | 1.8×10⁻⁹ | 0.151 | 2144 s |
| 1 | 235.36 | 24, 70 | 23 | 1198 | 0.188 | 1.9×10⁻⁹ | 0.191 | 1919 s |
| 2 | 208.72 | 24, 70 | 20 | 1138 | 0.191 | 2.3×10⁻⁹ | 0.248 | 1486 s |
| 3 | 182.08 | 24, 70 | 18 | 1088 | 0.196 | 2.8×10⁻⁹ | 0.336 | 1422 s |
| 4 | 155.44 | 24, 70 | 16 | 1034 | 0.202 | 3.6×10⁻⁹ | 0.48 | 1055 s |
| 5 | 128.80 | 24, 70 | 13 | 946 | 0.212 | 4.9×10⁻⁹ | 0.743 | 975 s |
| 6 | 102.16 | 24, 70 | 11 | 891 | 0.231 | 7.5×10⁻⁹ | 6.16 | 491 s |
| 7 | 79.60 | 16, 60 | 13 | 835 | 0.191 | 1.3×10⁻⁸ | 1.42 | 495 s |
| 8 | 61.84 | 16, 60 | 10 | 803 | 0.221 | 2.4×10⁻⁸ | 2.72 | 380 s |
| 9 | 47.14 | 10, 50 | 12 | 811 | 0.182 | 5.4×10⁻⁸ | 2.97 | 424 s |
| 10 | 36.04 | 10, 50 | 10 | 799 | 0.245 | 1.5×10⁻⁷ | 6.41 | 208 s |
| 11 | 26.98 | 6, 50 | 12 | 834 | 0.179 | 3.4×10⁻⁵ | 7.54 | 1566 s |
| all | | | 183 | 11 676 (+ 903 on the ray) | 0.245 | 3.4×10⁻⁵ | 7.54 | 12 565 s of process time |

The check passes C1–C8: 183 tiles glued, with meeting sets of 579 polar rectangles joined by 461 proven links. The
row times are wall-clock at loads from 2 to 22, and the rows ran two at a time.

**Lemma 6b₁(3) (certified).** For every x in the box p̂ ± 1.1×10⁻⁹ (p̂ the certificate's centre above), y⁺ extends
analytically to an open set containing the annular sector 25 ≤ |u| ≤ 260, −3π/4 ≤ arg u ≤ 0, i.e. 0.062 ≤ |ξ| ≤ 0.2,
0 ≤ arg ξ ≤ 3π/8. Together with lemma 6b₀(3), which holds over x̂ ± 10⁻⁶ ⊃ p̂ ± 1.1×10⁻⁹, y⁺ is analytic on
Ω = {0 < |ξ| ≤ 0.2, 0 ≤ arg ξ ≤ 3π/8} for every such x.

**A second implementation** (#354, [notes/P2_remaining.md](../notes/P2_remaining.md) §10). Code that shares none of
the certificate's, in python-flint balls, certifies all 183 discs.
- The 12 start-ray discs take the stored start boxes of `ray.json`.
- The 171 arc discs take boxes of twice the stored box radius around the review's own values of y⁺ at p̂, from a
  non-rigorous integration. They contain the certificate's boxes if those values are right; on the ray they agree
  with the stored centres to 10⁻²³.
- Every verdict is the certificate's, and Λ agrees to 1 % at 182 discs. At (10, 1) the larger input gives 0.254
  against 0.245.
- Its covering check, in exact rationals and intervals, passes with the same 579 pieces and 461 links.
- A dropped tile, a gap, a dropped row, a too-large disc and the wrong-sign defect each make it fail.

**Controls for the C¹ mode** (`c1check`, double precision, not rigorous: numerical evidence). At rows 1, 6, 9 and 11,
y⁺ at p̂ and at the eight points p̂ ± h·e_i, computed independently of the Lohner code (series, then DOP853 along the
ray), lies in the saved sets inflated by `c1_tol(h)`: 10⁻¹¹ at h = 1.1×10⁻⁹, and 0.1 h from h = 10⁻¹³ to 10⁻¹⁰ (10⁻¹²
at the excited zeros' h = 10⁻¹¹). With the derivative columns dropped (`--mutate=nov`), the verdict is that every
off-centre point falls outside the centre set, the enclosure of the centre trajectory alone, inflated the same. At the
certificate's h = 1.1×10⁻⁹ all eight points fall outside at every row and the centre stays inside
(`lemmas_M_runs/c1check_M3_cert_nov.log`), so the control discriminates there. Whether it does at another h depends on
the radius r_c of the centre set. A moved point lies h·|∂y/∂xᵢ| from the set's midpoint, linear in h, and leaves the set
only if that exceeds r_c, which does not shrink with h: at the fundamental centre r_c is the same to six digits at
h = 1.1×10⁻⁹, 10⁻⁹, 10⁻¹¹ and 10⁻¹³ (raw `I1081-sprite/logs/scan2_fund_h1e-*.txt`). The printed set radius of
`c1check_M3_cert*.log` is r_c plus the inflation (row 11: 1.42×10⁻¹¹ = 4.2×10⁻¹² + 10⁻¹¹).

| centre | r_c, row 1 | row 6 | row 9 | row 11 | smallest ∣∂y/∂xᵢ∣ (row 1) | file (raw `I1081-sprite/logs/`, h = 10⁻⁹) |
|---|---|---|---|---|---|---|
| fundamental | 3.7×10⁻¹⁵ | 6.1×10⁻¹⁴ | 4.9×10⁻¹³ | 4.2×10⁻¹² | 0.335 | `scan2_fund_h1e-9.txt` |
| excited 1 | 3.2×10⁻¹⁴ | 7.0×10⁻¹³ | 3.1×10⁻¹² | 1.1×10⁻¹¹ | 0.309 | `scan2_exc1_h1e-9.txt` |
| excited 2 | 6.9×10⁻¹⁴ | 2.0×10⁻¹² | 9.6×10⁻¹² | 3.1×10⁻¹¹ | 0.213 | `scan2_exc2_h1e-9.txt` |

The `nov` control at the three centres, from C¹ rays of each centre at each h (the excited zeros' h = 10⁻¹¹ on the
stored rays of raw `I1079-macm3/h2`). The excess is that of the least displaced off-centre point over the centre set
before inflation; its ratio to h is from `scan2_<centre>_h1e-<h>.txt` of the same run.

| centre | h | inflation | `nov` | smallest excess | in units of h | log (raw `I1081-sprite/logs/`) |
|---|---|---|---|---|---|---|
| fundamental | 1.1×10⁻⁹ | 10⁻¹¹ | fires | 3.7×10⁻¹⁰ | 0.335 | `solver/proof/lemmas_M_runs/c1check_M3_cert_nov.log` (this repository) |
| fundamental | 10⁻¹¹ | 10⁻¹² | fires | 3.4×10⁻¹² | 0.335 | `c1_fund_h11_nov.log` |
| fundamental | 10⁻¹³ | 10⁻¹⁴ | fires | 3.2×10⁻¹⁴ | 0.322 | `c1_fund_h13_nov.log` |
| excited 1 | 10⁻⁹ | 10⁻¹¹ | fires | 3.1×10⁻¹⁰ | 0.309 | `c1_exc1_h9_nov.log` |
| excited 1 | 10⁻¹¹ | 10⁻¹² | fires | 3.1×10⁻¹² | 0.307 | `exc1_h11_new_nov.log` |
| excited 1 | 10⁻¹³ | 10⁻¹⁴ | **does not** (exit 3) | 0 | 0 | `c1_exc1_h13_nov.log` |
| excited 2 | 10⁻⁹ | 10⁻¹¹ | fires | 2.1×10⁻¹⁰ | 0.213 | `c1_exc2_h9_nov.log` |
| excited 2 | 10⁻¹¹ | 10⁻¹² | fires | 2.1×10⁻¹² | 0.207 | `exc2_h11_new_nov.log` |
| excited 2 | 10⁻¹² | 10⁻¹³ | **does not** (exit 3) | 0 | 0 | `c1_exc2_h12_nov.log` |
| excited 2 | 10⁻¹³ | 10⁻¹⁴ | **does not** (exit 3) | 0 | 0 | `c1_exc2_h13_nov.log` |

So the mutation fires at the fundamental centre for h = 10⁻⁹, 10⁻¹¹ and 10⁻¹³ (`step5_inventory.py`: `cover_M3_h11_*`
and `cover_M3_h13_*` run that centre), and at the excited centres for h = 10⁻⁹ and 10⁻¹¹ but not at 10⁻¹³ (excited 2:
not at 10⁻¹² either; excited 1 at 10⁻¹² was not run). There the excess is 0 against the set before inflation: every
off-centre point of rows 9 and 11 (and, at 10⁻¹³, of row 6) lies inside the centre set, where the smallest
displacements h·|∂y/∂xᵢ| (excited 2, rows 9 and 11, h = 10⁻¹²: 2.9×10⁻¹² and 1.0×10⁻¹¹) are below r_c (9.6×10⁻¹² and
3.1×10⁻¹¹). No inflation, zero included, makes the control fire there. The excited zeros' coverings of record are over
p̂ ± 10⁻¹¹ (§7.1), where it fires at both.

The smallest excess is 0.335 h at the fundamental centre, 0.31 h at excited 1 and 0.21 h at excited 2 for h = 10⁻⁹ and
10⁻¹¹ (0.322 h at the fundamental centre for 10⁻¹³), so 3.4, 3.1 and 2.1 times the inflation 0.1 h at h = 10⁻¹¹, and not
at least 0.3 h at every centre. With the fixed 10⁻¹¹ the mutation does not fire at h = 10⁻¹¹ at any of the three
centres (exit 3: `c1_fund_h11_nov_c1tol1e11.log`, `exc1_h11_new_nov_c1tol1e-11.log`, `exc2_h11_new_nov_c1tol1e-11.log`;
#1081).

The `nov` verdict is the outside test of the off-centre points alone: the run prints the centre's membership and does
not use it. At the fundamental centre, h = 10⁻¹³, the centre is outside the set at row 11 by 1.9×10⁻¹³, the
double-precision error of its path (`c1_fund_h13_nov.log`, "centre OUT"; `exC0` of row 11 in `scan2_fund_h1e-13.txt`).
That excess is 1.9×10⁻¹³ at every h run (1.1×10⁻⁹ to 10⁻¹³), and the inflation absorbs it from h = 10⁻¹¹ up
(`c1_fund_h11_nov.log`: centre in). The verdict rests on rows 1, 6 and 9, where the centre is inside and every moved
point outside (smallest excesses 3.2×10⁻¹⁴, 6.7×10⁻¹⁴ and 1.8×10⁻¹³); at row 11 the moved points are outside by at least
8.9×10⁻¹³. An open choice, not applied: `nov` could also require the centre inside at every row, which would make
`cover_M3_h13_c1check_nov` exit 3 and raise `C1_HMIN` to about 2×10⁻¹², where 0.1 h absorbs the centre's error.

**Lemma 6b₁(5)'s disc verdicts, rechecked from stored inputs** (#415; raw `I415-mac/` f9caf6db). A disc certificate is
`lemma6b1_disc_M.certify(M, c, Y0, w, r, n)` at 128 bits, with J = n + 8. Its inputs are the centre ball c, the state
box Y0 (the Lohner box at c over X, 19 balls at M = 5), the w ball, the disc radius r and the Taylor order n. The
stored M = 5 rows (`I38-macm3/lemma6b1_runs_M5_cert/row_JJ.json`) keep each disc's verdict and Λ, not these inputs, so
`check` reads the rows' ok flags. #39 recorded the inputs by rerunning `row_run` unchanged on the stored ray
(`review_39/dump_inputs.py`, raw `I39-mac/disc_inputs/`), and that directory is the record of the inputs:

- on rows 3–17 the largest radius of every box equals the stored row's bit for bit;
- on rows 0–2 it first differs at discs 4, 3 and 3, and differs on 92 discs in all. Those are other valid boxes from
  the same code and the same stored ray state, with largest radii 0.937 to 1.052 times the stored ones (numpy's QR on
  another machine). So the verdicts of those 92 discs are those of #39's arc runs, not of macm3's.

`lemma6b1_cover_M.py recheck` runs lemma D again at every disc from these files alone, with no Lohner step and no QR,
then runs `check` with its verdicts in place of the stored ok flags. Each ball is stored as the exact mantissa and
exponent of its midpoint and radius. On reload the midpoint is exact, and FLINT rounds the radius up by one unit in its
30th bit (at most 2⁻²⁹ of the radius), so each reloaded ball contains the stored one and the claim proved is at least
the stored one. Besides its certificate, a disc must pass these checks of its inputs:

- r and n are the design's;
- the centre ball contains the design's centre ρⱼe^{iφ(tₖ)}, enclosed at 512 bits;
- the w ball contains W₀(p̂₁ ± h), the w range of X;
- for disc 0 of each row, the box contains the box of the ray's stored Lohner set at ρⱼ, the set the row starts from;
- Λ agrees with the stored row's to 10⁻⁹, relative.

The boxes of the discs past the first of each row come from the arcs' Lohner runs, which `recheck` does not repeat
(CAPD's check of those flows: #189, #208).

With python-flint 0.9.0 and FLINT 3.6.0, all 366 discs pass, with Λ within 4.5×10⁻¹² (relative) of the stored values,
and the check passes over these verdicts with 366 tiles, 1188 polar rectangles and 957 links (`recheck_M5.log`, 984 s
of CPU on two processes). Each mutation below has its verdict written down before the run:

| mutation | what is broken | expected | outcome |
|---|---|---|---|
| `sign` | the fast term with the wrong sign (V_u = +V/2) in every disc's defect | no disc certified | 0 of 366 certified, the low coefficients of the defect are not 0 in any disc, and the check fails with 366 C1 failures (exit 0: caught) |
| `drop:9,5` | disc (9, 5)'s inputs left out | fails | no inputs (exit 3) |
| `centre:0,10` | disc (0, 10)'s centre ball replaced by disc 11's | fails | the centre is not in the ball (exit 3) |
| `w:17,3` | disc (17, 3)'s w ball shrunk to its midpoint, as in a run at one parameter point | fails | W₀(p̂₁ ± h) is not in the ball (exit 3) |
| `box0:0` | disc (0, 0)'s box shrunk to its midpoints | fails | the ray's set is not in the box (exit 3); Λ still matches, since the box radius there is 2.4×10⁻¹⁸ |
| `lam:17,3` | the stored Λ of disc (17, 3) times 1.01 | fails | Λ is not the stored one (exit 3) |

From #415 on, `row_run` writes these inputs to `row_JJ_inputs.json` before `row_JJ.json`, so a new run's verdicts
recheck from its own files. A pilot ran row 17 again this way (`I415-mac/pilot_row17/`, 1118 s of CPU):

- its 10 discs certify, with the stored row's 1838 Lohner steps;
- `recheck` from its own files passes, with Λ equal to the run's bit for bit on 8 discs and within 3.6×10⁻¹² on 2. The
  difference is the radius widening on reload: rebuilt with the exact stored radii, those discs give the run's Λ bit
  for bit (`exact_rad.py`);
- its boxes come from `la`'s QR in flint mode (#1159), not numpy's, so they differ from macm3's: the largest radius is
  equal on 3 of 10 discs, and Λ is within 8.9×10⁻¹⁰ of the stored row's, inside the 10⁻⁹ bound with little margin.

The M = 3 covering (`lemma6b1_runs_M3_cert/`) keeps no inputs, and `recheck` refuses it (`no stored inputs`, exit 3;
`I415-mac/m3_no_inputs.log`) until its rows are run again. Neither does M = 1's, made by `lemma6b1_cover.py`, which is
unchanged.

**C8 with g₀ on the stored coverings** (#414; raw `I414-mac/` ff60e568). C8 is checked as in §5.2: the bands of the rows
must run from past u₁ = max(260, g₀) down to below 25, each overlapping the next. With python-flint 0.9.0 and
FLINT 3.6.0, every stored covering passes:

| covering | u₁ | outermost band ends at | innermost band starts at | check | log |
|---|---|---|---|---|---|
| M = 5 (`I38-macm3/lemma6b1_runs_M5_cert/`) | 402 | b₀ = 419.40 | a₁₇ = 19.86 | PASS, exit 0 | `check_M5.log` |
| M = 5, verdicts from the stored inputs (`recheck`) | 402 | b₀ = 419.40 | a₁₇ = 19.86 | PASS, exit 0 | `recheck_M5.log` |
| M = 3 (`lemma6b1_runs_M3_cert/`) | 260 | b₀ = 276.40 | a₁₁ = 23.38 | PASS, exit 0 | `check_M3.log` |
| M = 1 (`lemma6b1_runs/`) | 260 | b₀ = 276.40 | a₁₁ = 18.94 | PASS, exit 0 | `check_M1.log` |

The recheck again passes all 366 discs, with Λ within 4.5×10⁻¹² of the stored values, and its check glues 366 tiles
with 1188 polar rectangles and 957 links (619 s of CPU on one process). Apart from the new C8 line, every line of these
runs and of the earlier mutations matches #415's logs or the code before this change, times aside: `--drop=9,5` and
`--mutate=g0` at M = 5, `--drop=5,6` at M = 3 and 1, recheck's `sign` (0 of 366 certified, 366 C1 failures, exit 0:
caught) and its five input mutations (raw `I414-mac/`).

`check --mutate=droprow:J` leaves out every tile of row J. Its verdicts were written down before the runs
(`c8_runs.cmd`):

| mutation | what is broken | expected | outcome |
|---|---|---|---|
| `droprow:0` at M = 5 | every tile of row 0 left out | C8 fails | fails, exit 3: the outermost band ends at b₁ = 392.76, not past 402; and tile (1, 0) fails to glue, since row 1's band (363.96, 392.76) does not meet G₀ |
| `droprow:0` at M = 3 | the same | C8 fails | fails, exit 3: b₁ = 249.76, not past 260; and tile (1, 0) as above |
| control: `droprow:0` at M = 5 with C8's outer radius set to u_out = 260 (`c8_old_bound.py`) | C8 without g₀ | C8 holds | C8 holds (b₁ = 392.76 > 260); only tile (1, 0) fails |

So at M = 5 the row-0 drop fails C8 only through g₀: without row 0, the band 392.76 ≤ |u| ≤ 402 lies in no tile and
not in G₀. Two more runs at M = 5, made after these to fire C8's other two parts, both fail (exit 3): `droprow:9`, at
"the bands of rows 8 and 10 do not overlap" (and at tile (10, 0)), and `droprow:17`, at C8 alone, since the innermost
band then starts at a₁₆ = 26.52, not below 25.

## 6. Theorem A(M), conditional on the point certificate

Let x̂ be a centre: the double-precision zero (§2.4), or the centre p̂ of another certificate (the excited zeros of
§7.1). Let X_c be the box of the point certificate, and ξ₁ and ρ_arc its matching radius and arc radius. Assume the
certificate passes along a path of the kind used in §11.2: the start ray at an angle θ ∈ [3π/8 − 0.2, 3π/8] from a
radius r₀ ≤ 0.1, that ray out to ρ_arc ≤ r_Ω, the arc |ξ| = ρ_arc to the real axis, and then (if ξ₁ > ρ_arc) the real
axis to ξ₁. Here r_Ω = u_in^{−1/2} is the inner edge of the 6b₁ covering (§5.1): 0.2 up to M = 5, 0.15076 at M = 7.

**Theorem A(M) (conditional).** Assume Braaksma's theorem (Lemma B4(M)). Suppose the point certificate proves that
x ↦ (J^path_{D,μ}(ξ₁; x))_{μ = 1, 3, …, M} has exactly one zero in X_c and that it is simple. Suppose further:

- (H0) the certificate's start data are those of step (i) (§2), and step (i) is proved, at the certificate's
  truncation N, on a set that contains its start sets: its centre p̂, the hull of its run box, and the Cauchy box of
  each (`start_cover_M2.py`);
- (H1) X_c ⊂ X₆ = x̂ ± 10⁻⁶, the box over which lemma S(M), and with it lemma 6b₀(M), is proved (§3.3,
  `lemma6_sector_M.py --box=1e-6`, with `--x` for another centre);
- (H2) X_c ⊂ X_b, the box of a complete 6b₁ covering run at its own centre (`lemma6b1_cover_M.py check`, with `--x` for
  another centre), whose own run proves its start set by the old sector lemma: at M = 3, X_b = p̂ ± 1.1×10⁻⁹ (§5.3),
  certified; at M = 5, X_b is the ball of radius 10⁻¹⁸ + 2.19×10⁻²⁷ around p̂ cut at 39 decimals (§7,
  `theorem_A_sets_M.py`);
- (H3) lemma 6a(M) holds with B₁ the certificate's state box at ξ₁ over X_c, or over a box that contains X_c
  (`lemma6_jump_M.py --box=`). Its run proves
  lemma S(M) and the flat estimate over its own box, x̂ ± 10⁻⁶ at M = 3 and p̂ ± 10⁻⁶ at M = 5, which contains X_c.

Then the M-harmonic selection condition y⁺ ≡ y⁻ (all of S_1, …, S_M vanish) holds at exactly one point x* of X_c, and
the real (M + 1) × (M + 1) Jacobian of (Re S_μ, Im S_μ)_μ is non-singular at x*.

*Proof.* The steps are those of §12.6 in order.

1. Lemma 6b₀(M) (from H1) and lemma 6b₁(M) (from H2) make y⁺ analytic on Ω = {0 < |ξ| ≤ r_Ω, 0 ≤ arg ξ ≤ 3π/8}. The
   certificate's path lies in Ω up to the real leg, and its start value on the 5π/16 ray is y⁺ by the start-value fixed
   point (step (i), §2, from H0). So the path continuation is the continuation along the real axis, and J^path = J.
2. The certificate gives one simple zero of J in X_c.
3. Lemma 6a(M) (H3, whose run supplies its own lemma S and flat estimate) gives J(ξ₁; x) = 0 ⇔ y⁺ ≡ y⁻.
4. Simplicity transfers to S by §4.2. ∎

At M = 1 the same assembly is Theorem A(M = 1) of §12.6.

(H0) holds for every certificate that ran. Its start-data call runs step (i) on its own four sets and raises unless
the fixed point holds on each (certify_M.py:152 and 154, certify_M2.py:166 and 193, fixed_point_M.py:462). §7 checks it
a second time, against runs stored with this note.

**The lemmas' own start sets need no hypothesis of their own (#864).** Lemmas 6a and 6b₁ use step (i) in three
places, the same at M = 3 and 5 (`python3 start_cover_lemmas_M.py`, which rebuilds each set from the stored runs; raw
`I864-mac/`):

| use | where it is proved | what must lie inside | M = 3 | M = 5 |
|---|---|---|---|---|
| 1. Lemma 6b₁'s start set at s₀: the old sector lemma at the covering's centre c and on the complex box c ± (h + 10⁻³), imaginary parts ± 10⁻³ | in the covering's run (`start_data_u` raises unless both hold) | X_b = c ± h in the complex box; the start point in the lemma's radius, 1/ρ₀ < r₀² | r₀ = 0.1, N = 53: contraction 0.5408 and 0.5431; 0.003817 < 0.01 | r₀ = 0.07, N = 105: contraction 0.3671 and 0.3681; 0.002469 < 0.0049 |
| 2. Lemma 6b₁'s check: the radius g₀ of G₀, from lemma S(M) | in a stored run of `lemma6_sector_M.py` over x̂ ± 10⁻⁶ (the covering takes g₀ as a constant) | g₀ ≥ 1/(R₊ sin 0.4), ρ₀ > g₀, and X_b in x̂ ± 10⁻⁶ | 257 ≥ 256.79, 262 > 257; slack 9.985×10⁻⁷ | 402 ≥ 401.24, 405 > 402; slack 9.992×10⁻⁷ |
| 3. Lemma 6a: lemma S and the flat estimate over its centre ± 10⁻⁶ | in the 6a run (`lemma6_jump_M.py` exits unless both hold and its input box lies inside) | the input box x ± h in centre ± 10⁻⁶ | centre x̂; the certificate's p ± 10⁻¹⁰: slack 9.995×10⁻⁷ | centre p̂ (`--x`); p̂ ± 10⁻¹⁸: slack 1.000×10⁻⁶ |

Uses 1 and 3 are part of what (H2) and (H3) assert, that the covering and the 6a run succeeded, in the way (H0) is part
of every certificate run. Use 2 is (H1) with X_b in place of X_c, and holds. A rerun of each use on its own sets
(`--rerun`) reproduces the stored start set of the covering in every component (13 of 13 values and 52 of 52
derivative entries at M = 3, 19 of 19 and 114 of 114 at M = 5), the stored contraction of lemma S (0.8252209105 and
0.7246665601) and the stored Λ of the 6a runs (0.2922808049 and 0.4233267068). Mutations of the box (h = 2×10⁻⁶, or
9×10⁻¹¹ past the edge), of the centre, of g₀ and of ρ₀ are each reported as not covered (`--selftest`).

So each hypothesis names a run that a step of the proof consumes: (H0) and (H2) feed step 1, with (H1) for
lemma 6b₀, and (H3) feeds step 3. The stored run of the old sector lemma over X₆ (§3.3) is not among them: the covering
runs its own, at its centre, with r₀ = 0.07 at M = 5 (#872). The inclusion in (H1) follows from two that the scripts
check, X_c ⊂ X_b (`theorem_A_sets_M.py`, §7) and X_b ⊂ X₆ (use 2 above).

### 6.1 Theorem A(M = 5), stated once (#40)

This subsection states the theorem at M = 5 with what its code proves, what it assumes and what is fixed only in code.
The proofs are §6's; the numbers are those the cited runs print.

**Setting.** The M = 5 truncation of the inner problem of `inner_np.py`: D and S on the odd harmonics |μ| ≤ 5, C on the
even |ν| ≤ 6, every binary product projected onto those harmonics (§1). The parameters are
x = (A, ω/ω∞, B₃, C₃, B₅, C₅), with F = A sin θ + Σ_{ν = 3, 5} (B_ν sin νθ + C_ν cos νθ). The selection condition
y⁺ ≡ y⁻ is S₁ = S₃ = S₅ = 0, the Stokes multipliers of the lateral solutions y± (§4). p̂ is the centre in
`data/A_M2_chart_M5.json`, and p(x) = p̂ + Tx + ½(0, Γ[x_o, x_o]) its chart ([A_M2.md](A_M2.md) §2).

**Theorem A(5)** (certified, assuming Braaksma's theorem). Let X_c = p(X) with X = [−9×10⁻¹⁹, 9×10⁻¹⁹]² ×
[−10⁻²⁶, 10⁻²⁶]² × [−10⁻²⁷, 10⁻²⁷]². Then S₁ = S₃ = S₅ = 0 holds at exactly one point x* of X_c, and the real 6 × 6
Jacobian of (Re S_μ, Im S_μ) is non-singular at x*. The point x* lies in

A ∈ [2.71857918921174, 2.71857918921175], ω/ω∞ ∈ [0.999228403206567, 0.999228403206568],
B₃ ∈ [0.149203574911447, 0.149203574911448], C₃ ∈ [0.0147190524902513, 0.0147190524902514],
B₅ ∈ [0.00840534690576166, 0.00840534690576167], C₅ ∈ [0.00147034518159157, 0.00147034518159158]

(endpoints rounded outward; the zero of the smallest passing box of the h = 10⁻¹⁰ run,
`logs/A_M2_krawczyk_M5_1e-10.log`, [A_M2.md](A_M2.md) §6.4). X_c lies inside that run's box, on which the zero of the
D-jump function g is unique, so x* is the zero enclosed above.

**What the code proves, apart from the theorem it serves** (each line is a run; the hypotheses are §6's):

| hypothesis | what is proved | code | where |
|---|---|---|---|
| H0, step (i) | the start-value fixed point, at N = 132 terms on the ray 5π/16 from r₀ = 0.0622 (diag splitting), on the certificate's four start sets and their Cauchy boxes; reproduced by a second implementation that shares none of its code | `fixed_point_M.py`, `start_cover_M2.py`; `fixed_point_M_b.py` | §2.4, §2.5 |
| point certificate, whole box | g has exactly one zero in the run's box, outer half-width 10⁻¹⁰ and inner 10⁻¹⁸, 10⁻¹⁹ (K(X) ⊂ int X, relative margins 0.996, 0.998, 0.889, 0.889, 0.912, 0.911), and Dg is non-singular there | `certify_M2.py`, `certify_M2_lohner.py` | [A_M2.md](A_M2.md) §6.4 |
| point certificate, sub-box | K(X) ⊂ int X on the ball of radii (10⁻¹⁸, 10⁻²⁶, 10⁻²⁷), relative margins 1.000, 1.000, 0.980, 0.980, 0.932, 0.932, and K(X) ⊂ p(X) | the same run, `theorem_A_sets_M.py` | §7 |
| H1, lemma S, 6b₀ | the contraction on D at R₊ = 0.0064 (rp = 0.08, k = 20), 0.7247, and the flat estimate Λ = 0.4233 at Z = 0.004489, over x̂ ± 10⁻⁶ (the stored run; lemma 6a's run proves them again over p̂ ± 10⁻⁶) | `lemma6_sector_M.py` | §3.3 |
| H3, lemma 6a | ρ₆ₐ < 1 (0.0790 at p̂; 0.212, and 0.208 on win2, with `acb_mat.inv`'s inverse) from the state box at ξ₁ = 0.3, backward flow 0.3 → 0.067 | `lemma6_jump_M.py` | §4.3, #184, #413 |
| H2, lemma 6b₁ | the 18 rows and 366 discs, and the covering check C1–C8 | `lemma6b1_cover_M.py`, `lemma6b1_disc_M.py` | §5.3 |
| X_c ⊂ X_b, X_b ⊂ p̂ ± 10⁻⁶ | the inclusions | `theorem_A_sets_M.py`, `start_cover_lemmas_M.py` | §7 |

**What it assumes.**

- Braaksma's summability theorem: the existence of the lateral solutions y± and their asymptotics (Lemma B4(M),
  [C_selection.md](C_selection.md)). The statement is about the truncated system, not about the full equations
  (Theorem A(∞), PROOF.md).
- The start-value lemma as proved in §2.2: a contraction on a weighted space gives the fixed point, and the fixed point
  is y⁺. The hand proof (§2.2) is assumed correct; its hypotheses are what `fixed_point_M.py` verifies on each set.
- The hand proofs of lemmas S, 6a, 6b₀, 6b₁ (§3.2, §4.2, §5.2) and of the assembly (§6, [A_certify.md](A_certify.md)
  §12.6), and the transcription of the system into code (`certify_M_sys.SysM`, `lemma6_usys_M.SysUM`, `SysXiM`),
  which was checked by an independent transcription (A_M2_review.md §5; CAPD in #189).
- The trusted code, with python-flint 0.9.0 and FLINT 3.6.0 (arb/acb balls): `fixed_point_M.py`, `fixed_point.py`,
  `series_arb.py`, `certify_M_sys.py`, `certify_M_lohner.py`, `certify_M2_lohner.py`, `certify_M2.py`,
  `validated_int.py`, `lemma6_common.py`, `lemma6_sector_M.py`, `lemma6_sector.py`, `lemma6_usys_M.py`,
  `lemma6_jump_M.py`, `lemma6b1_cover_M.py`, `lemma6b1_cover.py`, `lemma6b1_disc_M.py`, `lemma6b1_disc.py`,
  `theorem_A_sets_M.py`. Each run records the SHA-256 prefix of `fixed_point_M.py`.

**What was reviewed, and by what.** The point certificate: A_M2_review.md, with an independent computation of its
second derivatives that shares no integration code. Lemma 6a and the 6b₁ disc certificates: #39, which
confirmed 6b₁(5) disc by disc with its own mpmath interval code (`review_39/check_6b1.py`, which imports nothing
from the code under review), and found the centre gap that #184 closed.
The flows of 6b₁(5) (ray and all 18 rows) and of 6a(5): a second validated integrator, CAPD, in #189 and #208; for
6a(5)'s B at p̂ in 128 bits, 1470 of 1482 inside (§4.4, #426). The
step-(i) contraction at the certificate's start sets and at 6b₁(5)'s start: a second implementation (§2.5). The code
of lemma S and the flat estimate was read in #189 (`lipschitz_M` term by term against the system). At M = 3, lemmas S
and 6b₀ have a second implementation in mpmath intervals: it certifies both over X₆, and on the same series each of the
certificate's Lipschitz entries equals or exceeds its own ([notes/P2_remaining.md](../notes/P2_remaining.md) §9, #354).
Lemma 6b₁(3)'s 183 discs and its covering have one too (§10 there), with arc-disc inputs that rest on its own
non-rigorous values of y⁺ (§5.3). The flat estimate and lemma S(5) have none.

**Lemma 6b₁(5)'s start configuration, fixed only in code** (`lemma6b1_cover_M.py`, `CONF[5]`, `START_R0`; #189):

- the first row's radius ρ₀ = 405 (above g₀), so the start point is s₀ = 405 e^{−3iπ/4} in u = 1/ξ² (the ray
  arg ξ = 3π/8), and the sector covered is 25 ≤ |u| ≤ 402 (u_in = 25 to u₁ = max(u_out, g₀), u_out = 260; §5.2);
- the C¹ start data are the old sector lemma's (step (i), diag splitting) at r₀ = 0.07 on the rays |arg ξ − 3π/8| ≤ 0.2,
  with Cauchy radius 10⁻³, over p̂ ± h, h = 10⁻¹⁸ (the covering's centre is p̂ cut at 39 decimals);
- G₀ = {|u| > g₀, −3π/4 − 0.4 < arg u < 0} with g₀ = 402, which is at least 1/(R₊ sin 0.4) = 401.2 for R₊ = rp² = 0.0064
  (lemma S at rp = 0.08), rounded up; the 0.4 is twice the sector lemma's half-width 0.2 in arg ξ (§5.2);
- the Lohner order ORDER = 12 and the disc precision 128 bits.

**Settings that change the numbers but not the validity.** Every enclosure is valid for any value of these; they change
radii and margins, which is why a rerun on another machine agrees to the radii's last digits (§5.3, #121, #853).

- `LOHNER_ORDER` (lemma 6a's Taylor order, default 24, from the environment; recorded in the run's JSON),
  ORDER = 12 (6b₁) and the point certificate's orders N = 20, NJ = 12 (`CERTIFY_M_NTAY`, `CERTIFY_M_NJAC`; recorded in
  its JSON);
- `lemma6_common.MAXREL` = 0.05 (a step whose a-priori box grows by more than this is refused), the common floor of 10⁻²
  of the largest radius in the a-priori inflation, 30 Picard iterations, the step floor 10⁻⁹ (below it a run stops);
- the weight exponent cap k ≤ 40 of step (i), and numpy's `eig` (the Perron weights of `fixed_point_M.perron`) and QR
  pivoting (the Lohner basis), whose rounding depends on the BLAS library.

**Status: certified**, in the sense of AGENTS.md: computer-assisted, with the trusted code above, python-flint 0.9.0 and
FLINT 3.6.0, and Braaksma's theorem. Reproduce: §10 and [A_M2.md](A_M2.md) §7.

### 6.2 Theorem A(M = 7) on the path ρ_arc = ξ₁ = 0.15 (#360)

Every run below is in raw `I360-win2/` (Windows 11, x86-64, python-flint 0.9.0, FLINT 3.6.0); its README registers each
step, with its forecasts, before the run. The code of each run is on `wip/i360-cert015`: the covering and lemma 6a at
4f5b53c6, `c1check`'s controls at 4bfd2283, the kit at a825e563 and the sets check at 0e4f1dfd. Main's rigorous code is
the same ([A7_review.md](A7_review.md), finding 4). x = (A, ω/ω∞, B₃, C₃, B₅, C₅, B₇, C₇), and p̂ is the centre of
`data/A_M2_chart_M7_r0.15_x0.15.json`, which is also that of `data/A_M2_chart_M7.json`. The certificate's path is the
ray at 5π/16 from r₀ = 0.0545 to 0.15, then the arc |ξ| = 0.15 to the real axis, with ξ₁ = 0.15 and no real leg. It lies
in Ω = {0 < |ξ| ≤ 0.15076, 0 ≤ arg ξ ≤ 3π/8} (§5.1, §6). The box runs use Taylor orders 28/16.

**X_c** = p(X), with X = [−10⁻¹⁵, 10⁻¹⁵]² × [−10⁻³⁰, 10⁻³⁰]² × [−10⁻³², 10⁻³²]² × [−10⁻³³, 10⁻³³]², the kit's
fallback box. The kit's main box (all widths 10 times larger) fails its Krawczyk test on this path; see below.

| hypothesis | run (raw `I360-win2/`) | result |
|---|---|---|
| point certificate on X_c | `m7_cert015/kit/`, `krawczyk_fallback` | K(X) ⊂ int X; relative margins +1.000, +1.000, +0.990, +0.990, +0.916, +0.916, +0.931, +0.931; the mpmath recheck agrees |
| (H0) step (i) on the start sets | the box runs' start-data calls | each call raises unless the fixed point holds; all five box runs exit 0 |
| (H1) lemma S(7), 6b₀(7) on p̂ ± 10⁻⁶ | `m7_stage3/lemma6_sector_M7_rp0.07_1e-6.log` | ALL CHECKS PASS: R₊ = 0.07², contraction 0.7505, old sector lemma at r_O = 0.07, D reaches \|u\| ≥ 524.1 |
| (H2) a 6b₁(7) covering on p̂ ± 2×10⁻¹⁴ | `m7_cert015/cover/` (4f5b53c6) | LEMMA 6b_1 CHECK: PASS; 592 discs over 22 rows, A₁ = {44 ≤ \|u\| ≤ 525} covered, largest Λ 0.556 |
| (H2) X_c ⊂ p̂ ± 2×10⁻¹⁴ | `m7_cert015/xc/sets.log` (`theorem_A_sets_M.py --M=7`) | exit 0, HOLD: slack +1.9×10⁻¹⁴ in A |
| (H3) lemma 6a(7) on a state box over X ⊇ X_c | `m7_cert015/lemma6a/` | ρ₆ₐ = 0.14805 < 1 (arb ball, radius 2.6×10⁻⁹⁷), on the main box's export; 618 steps from 0.15 to 0.0625 |
| X_c inside lemma 6a's box | `m7_cert015/xc/sets.log` | the same chart and smaller half-widths, in exact fractions: True |

**Theorem A(7)** (certified, assuming Braaksma's theorem; see the open items). S₁ = S₃ = S₅ = S₇ = 0 holds at
exactly one point x* of X_c, and the real 8 × 8 Jacobian of (Re S_μ, Im S_μ) is non-singular at x*. The point x* lies
in (endpoints rounded outward)

A ∈ [2.71923774123696, 2.71923774123697], ω/ω∞ ∈ [1.00002556319903, 1.00002556319904],
B₃ ∈ [0.148980081765815, 0.148980081765816], C₃ ∈ [0.0147709109019161, 0.0147709109019162],
B₅ ∈ [0.00842441670924801, 0.00842441670924802], C₅ ∈ [0.00151122567855477, 0.00151122567855478],
B₇ ∈ [0.000474221876922253, 0.000474221876922254], C₇ ∈ [0.000121684325435763, 0.000121684325435764].

**Controls, each of which must fail and did** (exit code in brackets):
- the certificate: C1, C2, C5, C7 and C8 of `controls_fallback` (exit 0, CONTROLS ALL AS EXPECTED, with the null
  controls C0, C3, C4, C6 and C6b passing), `recheck_fallback_mutate` (1), and the hier mutations hier (1) and
  mpzero (1);
- the covering: `check --mutate=droprow:21` (3: the bands stop at 49.62) and `--mutate=g0` (3);
- the C¹ planted truth: `c1check --mutate=far` (0, fires). `--mutate=nov` does not fire (exit 3). Below h = 10⁻¹³ its
  inflation is 10⁻¹¹, and a step of h = 2×10⁻¹⁴ moves y⁺ by only about 2.8×10⁻¹⁵, so at this h c1check tests the sets to
  about 10⁻¹¹ and not the derivative columns. Those are tested at h = 10⁻⁹ on rows 0 to 11 (raw `I360-sprite1/`): the
  clean run passes, and `nov` fires with the centre inside;
- lemma 6a: `--mutate=swap` (0, the flow fails), `partial` (0, G_slow is 17 × 23) and `Bscale` (0, ρ₆ₐ = 5.44);
- the sets: `--mutate=centre` and `--mutate=six_a` of `theorem_A_sets_M.py --selftest` (exit 0: both fail).

**The main box fails on this path.** Its relative margins are +1.000, +1.000, +0.879, +0.875, −0.027, −0.065, +0.150,
+0.123 (`krawczyk_main.log`; the mpmath recheck gives the same). In the rows B₅ and C₅ the first-order term is 0.077 and
the outer-outer pair terms reach 0.51. On the path 0.2/0.3 they were 3.7×10⁻⁴ and 0.015. The pair terms are the radius
of Y l W(X). The corner points give the true (inner, outer-outer) entries of Y D²g̃ as about 10⁻²⁰, since the chart
cancels them, against a radius of 8.9×10⁻⁴. The raw radii at ξ₁ are smaller than on the old path, so the growth comes
from the matching at ξ₁ = 0.15, through Y. The widths rule uses the midpoints of Y D²g̃ only and could not see it: it
gave max P_i = 6.9×10⁻⁴. The search over sub-boxes of the main run finds one that passes, with outer half-width
5×10⁻¹⁵ (smallest margin +0.714).

`corner_d2`'s second bar was changed after this run, to |FD − mid| ≤ 10⁻⁶ rad (`review_360/corner_d2.py`). The former
bar, |FD − mid| ≤ 10⁻⁸ |FD|, failed the clean boxes here on rounding noise, since their true entries are about 10⁻²⁰.
For the fallback box its corner points are the main box's, ten times outside X_c. The check is not part of the proof.

*The lemmas' own start sets.* `start_cover_lemmas_M.py --M=7` rebuilds them from the stored runs, as at M = 3 and 5:
COVERED, and `--rerun` passes. Lemma S's centre is p̂ here, which its run's json does not record; that rests on
`stage3.sh`.

*Two domains for lemma S.* (H1) and the covering use lemma S at R₊ = 0.07², and lemma 6a proves its own at R₊ = 0.075²,
since it needs ξ_a² = 0.0625² ≤ R₊/√2. Both fixed points are y⁺ (§3.2).

**Review.** An independent review ([A7_review.md](A7_review.md)) finds no error. On x86-64 Linux it reruns lemma S,
lemma 6a (its ball is bit for bit win2's), the covering's check and all 592 disc certificates, and the checks on X_c. A
second implementation of the sets check agrees, and #39's independent disc check certifies 21 of the 592 discs.

**A second integrator, pilot.** `solver/proof/capd_flow/` integrates the system for any odd M with CAPD 6.1.0 (commit
37057e58, its `C0Rect2Set` and `C1Rect2Set`, in MPFR or double-precision intervals). The vector field is written from
§1's equations in log u and compared at random points with an evaluation in ξ that shares no code with it
(`field_check.py`, M = 1, 3, 5 and 7, relative difference at most 3×10⁻⁵⁰). Taken as given for the covering: the stored
set at the start of the leg, the parameter range, the path and the disc centers. For the box path: p̂, the tilt and
the path; its start values are those of the second implementation of step (i) (§2.5). Nothing else is shared
with `validated_int.py` or the covering's scripts.

Both runs enclose the same solutions, so a component whose two intervals are disjoint is an error in one of them. A stop
*agrees* when all 51 components (39 at M = 5) overlap and no radius of CAPD's is more than twice the stored one. It
*only overlaps* when a radius breaks that rule (`run_full.py`, 128 bits, order 24, tolerance 10⁻²⁰).

| flow at M = 7 | stops | agree | only overlap | disjoint | largest ratio of radii |
|---|---|---|---|---|---|
| the ray, \|u\| = 528 to 45.54 | 21 | 21 | 0 | 0 | 1.005 |
| rows 0 to 10 | 406 | 406 | 0 | 0 | 1.56 |
| rows 11 to 21 | 186 | 174 | 12 | 0 | 6.76 |
| all | 613 | 601 | 12 | 0 | 6.76 |

This is the whole covering of the stored certificate, every disc of every row, in 54 CPU hours on dh370 (raw
`I360-dh370/capd7/`). The 12 stops that only overlap are the last disc of rows 11 to 17 and 19, two discs near the end
of row 20 and two near the end of row 21. All other stops have ratios of at most 1.63. The flows ran with V/8 and 128 c
inside the integrator. Unscaled, row 21 agrees at 3 of its 14 discs and only overlaps at 11, with ratios up to 139.

*A miss at M = 5, and its cause.* Row 17 of 6b₁(5) (|u| = 23.46, 128 bits, order 28, tolerance 10⁻²⁴), started from
the stored set, first agreed at only 1 of its 10 discs. All 390 components overlapped, with ratios of radii up to 92.
The converter had handed CAPD the box around the stored set's error part, which is a needle, 8×10⁻¹³ long and as thin
as 10⁻²², so the box is a far larger set. Started from the same set in its own frame, the row agrees at all 10 discs,
with ratios of at most 1.20. So the miss came from the converter and not from the flow. The box remains as a control,
`start6b1 --mutate=box`: every component overlaps, and the rule on the radii still catches it.

At M = 7 no row starts from such a box. CAPD's ray starts from the stored set at |u| = 528, whose error part is 10⁻⁷⁶
wide, and each row from CAPD's own set on the ray, read back digit for digit. If the stored sets were boxed, the box
would be at most 3.2×10⁻⁵ of the parameter spread in every component, over all 22 rows. For row 21, whose stored error
part is the longest, this was run: the ray's last leg and the row's first disc from CAPD's own saved set agree, with
ratios of at most 1.005, and the saved set, loaded and saved again, is unchanged.

*The box path.* CAPD's box p̂ + T X′ is smaller than the stored certificate's box, which is the image of X under
p̂ + Tx + ½(0, Γ[x_o, x_o]). Both have the same center, and their tilts T agree to 50 decimals, but CAPD's chart has no
quadratic term. That p̂ + T X′ lies in the stored box is checked in exact fractions, with room of a factor of
about 1000 or more in every coordinate (`box_test.py inside`; `run_full.py` refuses to start otherwise):

| half-widths | A, ω | B₃, C₃ | B₅, C₅ | B₇, C₇ |
|---|---|---|---|---|
| M = 7, stored X | 10⁻¹⁵ | 10⁻³⁰ | 10⁻³² | 10⁻³³ |
| M = 7, CAPD's X′ | 10⁻²⁸ | 10⁻³⁴ | 10⁻³⁵ | 10⁻³⁶ |
| M = 3, stored X | 10⁻⁸ | 10⁻¹³ | | |
| M = 3, CAPD's X′ | 10⁻¹⁶ | 10⁻²² | | |

A Krawczyk test over X′ can prove that p̂ + T X′ holds a zero, exactly one, and that J is non-singular there.
Uniqueness in X rests on the stored certificate alone.

The two proofs share the truncated system of §1, the lemma behind the start values at |ξ| = 0.0545 (step (i),
N = 171), p̂, the tilt and the path. The start values themselves are computed twice, by `fixed_point_M.py` for the
certificate and by `fixed_point_M_b.py` for CAPD (§2.5). From there on the integrator is independent.

At M = 7 the whole path has run, from |ξ| = 0.0545 along the ray to 0.15 and along the arc to the real axis (the center
at 192 bits, the derivatives over X′ at 128 bits, 27 CPU hours with the controls; raw `I360-dh370/capd7/out_box/`). The
Krawczyk test passes: K(X′) lies in the interior of X′, and the two parts of its half-width are small shares of X′'s:

| share of X′'s half-width, largest of the two, rounded up | A, ω | B₃, C₃ | B₅, C₅ | B₇, C₇ |
|---|---|---|---|---|
| \|Y J(0)\|, the center's offset | 0.0034 | 0.0019 | 0.0015 | 0.0012 |
| \|1 − Y J′(X′)\| X′, the derivatives' spread | 3.7×10⁻⁵ | 2.2×10⁻⁵ | 1.7×10⁻⁵ | 1.3×10⁻⁵ |

So p̂ + T X′ holds a zero, exactly one, and J is non-singular there (**certified**, trusting CAPD, `capd_flow.cpp`,
`fixed_point_M_b.py` and `box_test.py`; not reviewed). By the stored certificate X_c holds only one zero, so this one is
x*, which therefore lies within 10⁻²⁸ of p̂ in A and in ω/ω∞.

At ξ₁ = 0.15 the state's 51 components lie inside the stored run's enclosures at p̂, and the 408 first derivatives
over X′ overlap the stored ones at p̂. At |ξ| = 0.056 all 459 overlap the enclosures that step (i)'s second
implementation gives there by a contraction of its own.

At M = 3, where the zero is known, the whole path ran from |ξ| = 0.0741 to ξ₁ = 0.3, the center and the derivatives at
128 bits. The Krawczyk test of `box_test.py` passes: there is a zero in p̂ + T X′, exactly one, and J is non-singular
on X′ (**certified**, trusting CAPD, `capd_flow.cpp`, `fixed_point_M_b.py` and `box_test.py`; not reviewed).
Uniqueness in X rests on the stored certificate alone. The state and the first derivatives at p̂ overlap the stored
run's in all 135 components.

Controls that must fail, and did: the sign of [[C E] P] flipped, and the 2 of (2 + s) Q changed to 2.000001, each
disjoint at row 21's first disc (50 and 43 of 51 components); the same two changes on the box path at |ξ| = 0.056 (450
of 459 each); the same sign and 2 + 10⁻¹² in the field check (exit 3); one stored number shifted by its own size (exit
3); one interval widened by 10⁶ (exit 5, only overlaps); X′ ten times as wide as X in A
(`box_test.py inside --mutate=wide`, exit 3). The Krawczyk test fails when J(0) is moved so that the zero lies two
half-widths away in A, and when one derivative's interval is widened by its own size (`box_test.py zero --mutate=shift`,
`--mutate=loose`, exit 3 at M = 3 and 7). It also fails when X′ is doubled but the runs are not (`--mutate=chart`), and
when the C¹ run's start is moved (`--mutate=start`). The comparison with the stored run at ξ₁ fails when one stored
component is moved (`box_test.py end --mutate=stored`, exit 3).

**Reviewed independently** ([A7_capd_review.md](A7_capd_review.md)): no error found. The reviewer's own code gives the
same field, the same path (a Taylor series at 60 digits, inside every stop's box), the same Krawczyk test (16 shares)
and the same count of the covering (613, 601, 12, 0). CAPD itself was not reviewed.

Double precision is not enough at M = 7. Row 21 then overlaps at all 14 discs and agrees at one, with radii up to 2166
times the stored ones, and the center of the box path ends at ξ₁ = 0.15 with radius 0.54.

*Lemma 6a(7)'s backward flow.* `jump.py` runs lemma 6a's flow from ξ₁ = 0.15 down to ξ_a = 0.0625 along the real axis
with `capd_flow` in C¹ mode (128 bits, order 24, tolerance 10⁻²⁰), from the hull of B₁ and σ(B₁) at ξ₁ (σ: μ → −μ with
complex conjugation) written in `capd_flow`'s variables. It then forms ρ_6a from CAPD's B with its own code (exact
rationals, its own inverse enclosure of G_slow by Krawczyk's and Rump's argument).

The flow needs one real direction per complex column: for a real path and a fixed real ω the field is holomorphic in y
(the labels μ and −μ are separate components, and the equations hold no conjugate), so ∂Φ/∂Re y_j = B_j and ∂Φ/∂Im y_j =
iB_j. That is 17 columns at M = 7 (8 of V, 9 of c) instead of 34. At M = 3, both directions of every column satisfy this
relation in 234 of 234 entries (`jump.py holo`). The start set is the linear image of the stored hull, with the Jacobian
of the change of variables kept as a parallelepiped and the only nonlinear part, −iμ δω δD/ξ, added as a remainder of
5.2×10⁻²⁸ (2.5×10⁻¹³ of the hull's radius 2.03×10⁻¹⁵), so it is wider than the image by that remainder alone. 400 of 400
points of the stored hull lie in it (`jump.py inside`).

| flow | components | overlap | disjoint | verdict | largest radius, CAPD / stored | worst ratio of radii |
|---|---|---|---|---|---|---|
| M = 5, ξ 0.3 → 0.067, #426's box (known case) | X 38, B 494 | 532 | 0 | X agree, B only overlap | 4.36×10⁻⁶ / 5.26×10⁻⁶ | 2.27 |
| M = 7, ξ 0.15 → 0.0625 | X 50, B 850 | 900 | 0 | agree | 1.23×10⁻¹⁰ / 9.29×10⁻¹¹ | 1.85 |

B is compared as the 25 × 17 block of the u-columns; the stored B has no D-columns. The M = 7 run took 80 steps and 9257
s on one process (raw `I360-dh370/capd6a/`).

| ρ_6a at M = 7 | value | what it is |
|---|---|---|
| from CAPD's B (`jump.py rho`) | 0.1480462065044 | upper bound, exact rationals |
| stored (`lemma6_jump_M.py`) | 0.1480462067328 | upper bound of an arb ball |
| relative difference | −1.5×10⁻⁹ | the two B's radii and the two inverse enclosures differ |

Both are upper bounds from different enclosures, so "the balls overlap" has no meaning here (the stored ball has radius
10⁻⁹⁷ around its own bound). The test is ρ_6a < 1 and a relative difference below 10⁻⁶. Fed the stored B, the same code
gives 0.148046206732722, which is 2.4×10⁻¹³ below the stored bound. |G_slow⁻¹| is at most 1.0662 and |H| at most 10.329.
The two proofs share Λ = 0.5001199614, the weights (lemma S and the flat estimate of `lemma6_jump_M.py`, run once by
`jump.py weights` in python-flint), the constant ω∞, and the stored hull. The flow, the change of variables, the blocks
G_slow and G_fast, the inverse and ρ_6a's arithmetic are independent. So ρ_6a < 1 here is **certified** from CAPD's B,
trusting CAPD, `capd_flow.cpp`, `jump.py` and the shared Λ and weights. A second script written blind (`jump_second.py`,
[A7_jump_review.md](A7_jump_review.md)) gets 0.148046206504446 from the same B, proves that the start set contains the
whole hull, and recomputes Λ from its formulas (0.50011999 against 0.50011996). It also gives ρ_6a(5) ≤ 0.078947991745
at M = 5.

Controls that must fail, and did (exit 0 means the control was caught, 3 means it was not): `capd_flow --mutate=sign`
and `--mutate=eps:2.000001` on the leg 0.15 → 0.14 (898 of 918 components disjoint, exit 0 each); the stored B's S rows
scaled by 5, as the stored `Bscale` control does (ρ_6a = 5.436 ≥ 1, exit 0); σ without the reflection μ → −μ (B's radius
is 283 at ξ = 0.14 and 2.7×10⁷ at step 52, and the inverse enclosure of G_slow is refused with ‖I − R G_slow‖ ≤ 41, exit
2); the M = 5 start with the sign flipped (`known --mutate=sign`, 762 of 1482 disjoint, exit 0); the holomorphy relation
with a flipped sign (0 of 234, exit 0); the planted inverse without its remainder E (`invtest --mutate=dropE`, exit 0).

If only J_{D,1} = 0 is assumed, six more columns join u and G_slow is 17 × 23, so β is not determined.
`--mutate=partial` prints that count and runs nothing, so it is no control.

One column of B scaled by 5 cannot give ρ_6a ≥ 1: scaling a whole column of B (slow and fast rows) multiplies G_fast and
G_slow by the same diagonal matrix on the right, which cancels in H = G_fast G_slow⁻¹. Scaling only the fast rows of one
column gives 0.14810 (`colscale:3`, exit 3), and scaling all V rows by 5 gives 0.740, both below 1, so neither is
caught. The stored `Bscale` control scales the S rows, which is the one above.

Reproduce, from `solver/proof/capd_flow/` with the raw-data repository cloned beside this one. This judges row 21's
stored output again, then the box path's Krawczyk test, and both exit 0; `build.sh` builds the integrator, and
`run_full.py` runs the covering and the box path:

```
R=../../../../choptuik-large-d-raw
python3 run_full.py replay $R/I360-win2/m7_cert015/cover/lemma6b1_runs_M7_cert015 21 $R/I360-mac-capd/m7/row21_mp_k.log
L=$R/I360-dh370/capd7/out_box/logs
python3 box_test.py zero $L/box_point.log $L/box_c1.log arc8 $R/I360-mac-capd/kit/box_1e-28/chart.json
```

Lemma 6a(7)'s flow, judged again from the run's log (both exit 0; the second prints ρ_6a = 0.148046206504445; `jump.py
start`, `path` and `weights` make the inputs, and `run_full.sh` in the raw folder runs `capd_flow`):

```
A=$R/I360-win2/m7_cert015/lemma6a; D=$R/I360-dh370/capd6a
python3 jump.py compare 7 $D/full/run.log x0.0625 $A/lemma6a_M7_cert015_B.json
python3 jump.py rho 7 $D/full/run.log x0.0625 $A/lemma6a_M7_cert015_B.json $A/lemma6a_M7_cert015.json $D/weights_M7.json
```

**Open items.**
- The box runs have run on one machine only. At M = 7 CAPD has repeated the covering's flows, over the smaller box
  X′ the box path, and lemma 6a(7)'s flow. The last shares Λ, the weights and the hull with the stored proof.
- Lemma S's ball radius, its weights and its truncation are read from the stored run by both jump scripts.
- Step (i) at M = 7 is checked only through the box runs, which raise when it fails.

## 7. What waits for the point certificate

**Result at M = 3 (added after the certificate).** The certificate's M = 3 run at h = 10⁻¹⁰ ([A_M.md](A_M.md) §6.2)
passes its Krawczyk test. Its state box at ξ₁ = 0.3 (`solver/proof/data/A_M_6a_M3_1e-10.json`, with x set to its centre
p in `A_M_6a_M3_1e-10_in.json`) gives lemma 6a: `lemma6_jump_M.py --M=3 --box=data/A_M_6a_M3_1e-10_in.json` runs the
backward flow 0.3 → 0.067 in 449 steps (B's largest radius 2.0×10⁻³, |G_slow⁻¹| ≤ 1.59, |H| ≤ 11.2) and proves
**ρ₆ₐ = 0.034 < 1** (`lemmas_M_runs/lemma6a_M3_cert.log`, `.json`). Its parallelepiped lies in p̂ ± 1.1×10⁻⁹: the
centre is within 2.7×10⁻¹³ of p̂ and the hull's half-widths are 10⁻¹⁰, 10⁻¹⁰, 3.9×10⁻¹¹ and 2.5×10⁻¹² in
(A, ω/ω∞, B₃, C₃). (H0) holds as well. The certificate's own run proves step (i) on its four start sets with N = 95,
and a rerun proves it with N = 95 over x̂ ± 10⁻⁶ and its Cauchy box, which contain those sets with a slack of
9.995×10⁻⁷. The stored rows of §2.4 contain them too, but they cut the series at N = 94
(`python3 start_cover_M2.py --box=data/A_M_box_M3_1e-10.json`: NOT COVERED by a stored row, exit 1, and with `--rerun`:
RERUN: PASS, exit 0; `logs/start_cover_M3.log`, [A_M.md](A_M.md) §6.2, #862).
So (H0)–(H3) hold, and **Theorem A(3) is certified**, assuming Braaksma's theorem: the three-harmonic
selection condition (S₁ = S₃ = 0, for the truncation of `inner_np.py`: b, c on |ν| ≤ 4, each binary product projected)
has exactly one zero in the certificate's box, and it is simple. An independent review ([A_M_review.md](A_M_review.md))
confirms the point certificate, H1–H3 and lemma 6a; the majorant code of lemma S, 6b₀ and the flat estimate, and the 6b₁
disc certificates, are not yet reviewed.

The rest of this section was written before the certificate finished.

The point certificate is built on the branch `wip/layer-a-cert-m` (`solver/proof/certify_M.py`, notes
`proof/A_M.md`). At the time of writing, its notes and data, read only, fix the following.

- *Path:* the start ray 5π/16 from r₀ = 0.0741, out to 0.2, the arc |ξ| = 0.2 to the real axis, then the real axis to
  ξ₁ = 0.3. This is the lower path of §11.2, with `inner_np.py`'s start ray.
- *Start data:* from `fixed_point_M.start_data_M`, with the configuration §2.4 recommends.
- *Box:* a tilted box p̂ + TX around a refined centre p̂, with h = 10⁻⁹ (a later run uses 10⁻¹⁰) in (A, ω/ω∞) and
  inner widths of order 10⁻¹⁶ in (B₃, C₃).
- *Status:* its M = 3 box runs were still in progress.

Against that, this note's status for M = 3:

| hypothesis of §6 | status here | what it needs from the certificate |
|---|---|---|
| (H0) step (i) at the certificate's truncation, on a set that contains its start sets | **certified** by the certificate's own run on its four sets, and over x̂ ± 10⁻⁶ with its Cauchy box at N = 95 (#862). The stored rows of §2.4 are for N = 94 | its centre, box and start ray; then `start_cover_M2.py --box= --rerun` (seconds) |
| (H1) X_c ⊂ x̂ ± 10⁻⁶ (lemma S, 6b₀) | **certified** over x̂ ± 10⁻⁶; p̂ is within 4×10⁻¹⁰ of x̂ | only the inclusion, which holds for any h ≤ 10⁻⁷ around p̂ |
| (H2) X_c ⊂ p̂ ± 1.1×10⁻⁹ (lemma 6b₁) | **certified** on that box (§5.3) | the inclusion: its final centre within about 10⁻¹⁰ of p̂ and h ≤ 10⁻⁹ (true of both of its runs) |
| the path lies in Ω | yes: arc 0.2, start ray 5π/16 within 0.2 of 3π/8, start point at 0.0741 < 0.1 | none |
| (H3) lemma 6a from its B₁ at ξ₁ = 0.3, with lemma S and the flat estimate proved in its run over x̂ ± 10⁻⁶ | **certified**: ρ₆ₐ = 0.034 (below) | its hull of y⁺(0.3; X_c), as JSON (keys M, h, x, xi1, yX_xi1); then `lemma6_jump_M.py --box=` (about 1 h) |
| the zero and its simplicity | — | its Krawczyk test on the (M + 1) real D-jump conditions at ξ₁ |

**The 6a pilots from ξ₁ = 0.3** (not rigorous). From x̂, the backward flow ran (450 steps), but G_slow was not
proved invertible: the start hull was 8.0×10⁻⁶ and B's entries reached radius 0.47. The hull is mostly the pilot's
own ψ(0.3) at x̂, which is about 4×10⁻¹⁰ from the zero in A, magnified by ∂J/∂x at 0.3. From the certificate's p̂,
which is closer to the zero, the start hull is 4.3×10⁻⁹ and the pilot passes: 449 steps, 564 s on dh170, max
radius of B 4.9×10⁻³, |G_slow⁻¹| ≤ 1.64, |H| ≤ 13.0, and **ρ₆ₐ = 0.050** (`lemma6a_pilot_M3_xi0.3_phat.*`). The
start-box radius 4.3×10⁻⁹ is flow-error scatter, not a converged number: the double-precision flow to ξ₁ = 0.3 is run
at rtol 10⁻¹³ (`pilot_start`), and at this centre rtol 10⁻¹¹, 10⁻¹², 10⁻¹⁴ and 10⁻¹⁵ give 1.5×10⁻⁷, 1.6×10⁻⁸,
1.6×10⁻⁹ and 5.6×10⁻⁹ (`I1164-dh370/f1/` of the raw-data repository). `det_ivp` makes the value reproducible, not
smaller, and B and ρ₆ₐ inherit it. The certificate's B₁ is a box over X_c around the zero, so its hull is its own width,
about |∂y/∂x|·h. That is comparable to this pilot's hull, so the run with the real B₁ is expected to pass with a similar
margin. It remains to be run.

If the certificate's final box or path differs from the above, these must be rerun:

- another centre, box or start radius: `start_cover_M2.py --box= --rerun` for (H0), seconds. The truncation follows
  the centre, so a stored row may not cover it;
- a larger or shifted box: `lemma6_sector_M.py --box=` for (H1), and the covering with `--x=` and `--h=` for (H2), about
  3.5 hours of process time at M = 3;
- an arc above 0.2: a covering with u_in = 1/ρ_arc², with the inner rows probed first, since they are where the cost and
  the singularity distance bite;
- a certificate of S₁ = 0 alone, at fixed higher harmonics: that would not satisfy 6a, which needs all (M + 1)/2
  complex J_{D,μ}(ξ₁), or an invertible linear image of them such as `hier.py`'s de-mixed residuals.

At M = 5 the point certificate is [A_M2.md](A_M2.md)'s, and the summary above gives the status of each lemma at it.
(H0) holds there by the certificate's own run and by the stored start-data rows over x̂ ± 10⁻⁹ and x̂ ± 10⁻⁶. They have
its truncation N = 132 and contain its four start sets, with slacks of 1.07×10⁻¹⁰ and 9.99×10⁻⁷ in ω/ω∞
(`python3 start_cover_M2.py`: COVERED, exit 0; `logs/start_cover_M2.log`, [A_M2.md](A_M2.md) §6.6, #484).

**The sets X_c and X_b at M = 5** (`python3 theorem_A_sets_M.py --M=5 --raw=…`: HOLD, exit 0; raw `I871-mac/` and
`I881-mac/`, #871, #881). X_c has half-width 9×10⁻¹⁹ in (A, ω/ω∞) and X_b has 10⁻¹⁸, around centres that differ.

- X_c is the decimal box: the chart image p(X) of X = [−9×10⁻¹⁹, 9×10⁻¹⁹]² × [−10⁻²⁶, 10⁻²⁶]² × [−10⁻²⁷, 10⁻²⁷]² around
  p̂ ([A_M2.md](A_M2.md)'s chart). Its outer half-width is 10⁻¹⁹ below the covering's, so that it lies strictly
  inside X_b.
- The ball is the arb ball of radii (10⁻¹⁸, 10⁻²⁶, 10⁻²⁷) rounded up around p̂, 10⁻¹⁸ + 2.19×10⁻²⁷ in the outer
  coordinates. It is the certificate's Krawczyk sub-box and the box of lemma 6a's state set, and it contains X.
  K(X) ⊂ int X on the ball gives uniqueness on X_c, with relative margins 1.000, 1.000, 0.980, 0.980, 0.932, 0.932.
  K(X) lies in X, which gives existence there: |K| is at most 6.1×10⁻²⁴ in the outer coordinates, against 9×10⁻¹⁹,
  and 2.0×10⁻²⁸ and 6.8×10⁻²⁹ in the inner ones. Lemma 6a's state box is the hull over the ball, so it covers X_c.
- X_b is the covering's ball. Its centre c (`ray.json`'s `x`) is p̂ cut at 39 decimals, 4.6×10⁻³⁹ from p̂ in A and
  8.5×10⁻⁴¹ in ω/ω∞. Its radius is 10⁻¹⁸ + 2.19×10⁻²⁷ in every parameter, the 30-bit number to which arb rounds 10⁻¹⁸
  up.
- X_c ⊂ X_b, with slack 10⁻¹⁹ in A and ω/ω∞ and at least 6.2×10⁻¹⁹ in the inner parameters. The inclusion does not
  rest on the rounding: with the covering's radius taken as the decimal 10⁻¹⁸ it still holds (`--mutate=decimal`,
  exit 0), 4.6×10⁻³⁹ short of that slack. The ball itself cannot serve as X_c. It passes X_b's edge by 4.6×10⁻³⁹ in A,
  and the box of #871, with the ball's decimal radii, fails by that amount against the decimal radius (`--mutate=old`,
  exit 1).

At M = 3 the same script checks the hull of the certificate's box against X_b = c ± 1.1×10⁻⁹: inside, with slack
9.997×10⁻¹⁰.

### 7.1 The two excited zeros at M = 3 (#1079)

Besides the fundamental zero, the M = 3 multiplier has two zeros in #1021's box, located in extended precision
(`zero_mp.py`, #1076). The hypotheses of §6 hold at both, so Theorem A(3) holds at each: in its box the three-harmonic
selection condition holds at exactly one point, and the zero is simple. Assuming Braaksma's theorem, as at the
fundamental zero, the status is *certified*. The trusted code is the fundamental zero's, with `certify_M.py` at
`CERTIFY_M_NTAY=28 CERTIFY_M_NJAC=16` (higher Taylor orders; the defaults leave every other result unchanged).

| | first zero | second zero |
|---|---|---|
| centre p̂ (A, ω/ω∞) | 3.446218246366727…, 0.347606965217407… | 3.526473056695715…, 0.211497981391215… |
| box (h, w) | (10⁻¹², 10⁻¹³) | (10⁻¹³, 10⁻¹³) |
| Krawczyk margins of the stored files | +0.702, +0.758, +0.997, +0.998 | +0.971, +0.953, +0.998, +0.999 |
| (H0) start data, a second call over p̂ ± 10⁻⁹ | N = 95, contraction 0.38 | N = 94, contraction 0.39 |
| (H1) lemma S; old sector lemma, over p̂ ± 10⁻⁶ | 0.6961; 0.6839 | 0.6782; 0.7008 |
| (H2) 6b₁ covering over p̂ ± 10⁻¹¹ | 183 discs, X_c's hull inside with slack 8.36×10⁻¹² | 183 discs, slack 9.83×10⁻¹² |
| (H3) ρ₆ₐ | 0.01365 | 0.01259 |

**The certificates are the stored files.** They are the box and point runs:
- first zero: raw `I1079-macm3/levers/data/`, `A_M_box_M3x1E2_h1e-12_w1e-13.json` (sha256 5a736fd2…) and
  `A_M_point_M3x1E2.json` (8d7337a8…);
- second zero: raw `I1081-dh610/record_c/`, `A_M_box_M3x2E2_h1e-13_w1e-13.json` (7cd7c809…) and
  `A_M_point_M3x2E2.json` (f060ecff…).

They pass where they are loaded (Linux and macOS). Each box run depends on the last bits of its Lohner frames, the
float64 matrices Q, and not on the working precision: at 384 bits the margins equal those at 256 to the printed digits
(#1081). At the first zero every rerun passed: three machines, and six runs with the frames moved by one unit in the
last place. The second zero's first certificate, on the box (10⁻¹², 10⁻¹²), passed on three machines but in only 2 of 6
runs with the frames moved (smallest margin −0.774). Its certificate of record, on (10⁻¹³, 10⁻¹³), passes in 6 of 6 such
runs with every margin above +0.82. So its reruns reproduce it, and its zero enclosure is narrower: A in
[3.52647305669571, 3.52647305669572], ω/ω∞ in [0.211497981391210, 0.211497981391221]. The review is
notes/EXCITED_REVIEW_1079.md, with its checks in `solver/proof/review_1079/`; the Linux rerun is raw `I1079-dh610/`.

Whether these zeros persist as M grows is not settled (#1080). The three earlier M = 3 candidates of #1020 did not
(#1026, #1027).

### 7.2 The zeros of the second, third and fourth echoing solutions at M = 3 (#360, #1326)

At D = ∞ the selection rule has zeros besides the three of §6 and 7.1. Each predicts another echoing solution at large
D. At M = 3 three of them are located (`solver/inner_stokes/data/second_zero_by_M.csv`, notes/HARMONY.md): the second
zero and two more, called Z1 (third) and Z2 (fourth). The second zero here is the one at A = 3.7706, not the second zero
of 7.1 (A = 3.5265). The hypotheses of §6 hold at all three, so Theorem A(3) holds at each: in its box the
three-harmonic selection condition holds at exactly one point, and the zero is simple. Assuming Braaksma's theorem, as
before, the status is *certified*. The trusted code is that of 7.1 (`certify_M.py` at
`CERTIFY_M_NTAY=28 CERTIFY_M_NJAC=16`, no `--hier`, whose comparison is with the fundamental zero), plus the changes
listed below. Every number in the table is read from a stored file by `excited_echo_zeros_M3.py`, which writes
`data/excited_echo_zeros_M3.csv`.

| | second zero | Z1 (third) | Z2 (fourth) |
|---|---|---|---|
| table value (A, ω/ω∞) | 3.770595, 1.128593 | 4.324200, 1.126256 | 5.003616, 1.403651 |
| `refine 3` moved it by (dA, dω/ω∞) | −4.2×10⁻⁷, −5.0×10⁻⁷ | −2.3×10⁻⁷, −4.5×10⁻⁷ | +3.5×10⁻⁷, +4.9×10⁻⁷ |
| centre p̂ (A, ω/ω∞) | 3.770594580505128…, 1.128592504486399… | 4.324199771304288…, 1.126255549468437… | 5.003616353609838…, 1.403651492060487… |
| centre p̂ (B₃, C₃) | 0.2803665463249334…, 0.01035351667408314… | 0.3905923125538842…, 0.00925936150529726… | 0.4025351887433958…, 0.00767167507625360… |
| start radius r₀ of the real-leg path | 0.0741 | 0.0741 | 0.05 |
| box (h, w) | (10⁻¹⁷, 10⁻¹⁸) | (10⁻¹⁷, 10⁻¹⁸) | (10⁻²³, 10⁻²³) |
| Krawczyk margins of the stored files | +0.892, +0.961, +1.000, +1.000 | +0.781, +0.899, +0.998, +0.998 | +0.904, +0.962, +1.000, +1.000 |
| radius of Y·Dgt(X) | 0.54 | 0.93 | 0.043 |
| radius of g(p̂) | 8.3×10⁻²⁵ | 1.3×10⁻²³ | 1.2×10⁻²⁰ |
| (H0) start data, a second call over p̂ ± 10⁻⁹ | N = 98, contraction 0.5286 | N = 101, 0.6699 | N = 213, 0.4336 |
| (H1) lemma S at rp; old sector lemma, over p̂ ± 10⁻⁶ | rp 0.08: 0.6993; 0.4824 | rp 0.07: 0.6138; 0.6076 | rp 0.07: 0.8179; 0.8411 |
| (H2) 6b₁ covering over p̂ ± 10⁻¹¹ | 22 rows, 476 discs, X_c's hull inside with slack 1.000×10⁻¹¹ | 27 rows, 710 discs, slack 9.992×10⁻¹² | 28 rows, 747 discs, slack 1.000×10⁻¹¹ |
| (H2) process time of the covering | 4.7 h | 6.9 h | 8.4 h |
| (H3) ρ₆ₐ (Λ) | 0.04807 (0.3857) | 0.04263 (0.3473) | 0.06982 (0.4524) |
| frame test (#1081): runs that pass, smallest margin | 6 of 6, +0.892 | 6 of 6, +0.781 | 6 of 6, +0.904 |

The frame test is robust at all three by #1081's criterion: 6 of 6 runs pass and the smallest margin is above +0.2. The
six runs of one zero print the same margins. Each run's perturbed content was confirmed to differ (its `sets` line).
A margin is the relative margin of one box run; the enclosure of a zero is its box, by the Krawczyk test (a rigorous
enclosure, Lohner and Krawczyk in arb).

**What had to change.** The three zeros need far smaller boxes than the zeros of 7.1: (10⁻¹⁷, 10⁻¹⁸) for the second
zero and Z1, and (10⁻²³, 10⁻²³) for Z2, against (10⁻¹², 10⁻¹³) and (10⁻¹³, 10⁻¹³). The real leg (ξ from 0.2 to 0.3)
amplifies the box's state radius by about 10⁵ to 10⁶, more at larger A, and the radius of Y·Dgt(X) grows about linearly
in h. At 7.1's boxes it is 5×10⁴ to 10⁵ here, and the Krawczyk margins are −10⁴ at the second zero and Z1. The runs
that failed:

| zero | box (h, w) | margins | radius of Y·Dgt(X) |
|---|---|---|---|
| second | (10⁻¹², 10⁻¹³) | −10118, −3986, +1.000, +1.000 | 5.1×10⁴ |
| second | (10⁻¹⁸, 10⁻¹⁸) | −0.080, +0.609, +1.000, +1.000 | 0.54 |
| Z1 | (10⁻¹², 10⁻¹³) | −19736, −8199, +0.998, +0.998 | 9.9×10⁴ |
| Z1 | (10⁻¹⁷, 10⁻¹⁸), on the first centre | −432, −801, +0.998, +0.998 | 0.93 |
| Z2 | (10⁻¹⁸, 10⁻¹⁸) | −8577, −3787, +1.000, +1.000 | 4.3×10³ |
| Z2 | (10⁻²²,10⁻²²) | +0.084, +0.651, +1.000, +1.000 | 0.46 |

The second zero's (10⁻¹⁸, 10⁻¹⁸) fails the first margin by 0.080 with the same radius of Y·Dgt, 0.54, as the record's
(10⁻¹⁷, 10⁻¹⁸), so the margin does not follow h alone; the cause was not pursued. Z2's (10⁻²², 10⁻²²) passes, by +0.084
in the first margin, which is too thin to take as the record; the record is the next decade down. The centre must also
have g(p̂) tiny. `certify_M.py refine 3` ends on a Newton step with H on, which leaves g(p̂) at 10⁻¹¹ to 10⁻¹⁵; it is
rerun with `--p=<p̂> --iters=2` (tags `e2b`, `ez1b`, `ez2b`). Z1's first (10⁻¹⁷, 10⁻¹⁸) box was on a centre from before
that rerun. Its covering (H2) was built there, at A = 4.32419977130429289, 4.3×10⁻¹⁵ from the record's centre, inside
the covering's 10⁻¹¹.

**Changes to the code, each with a check that fires.**
- `certify_M.py`: the environment variable `CERTIFY_M_R0` sets the start radius `R0[3]`. Z2's point run needs
  r₀ = 0.05 (the default 0.0741 leaves the radius of Dgt at the point too large for its box). Its default is unchanged.
- `lemma6b1_cover_M3_rp.py`: a wrapper around `lemma6b1_cover_M.py` that sets `CONF[3]` from `--rp` (g₀ = 1/(rp² sin
  0.4) rounded up, as `CONF[5]` has it), `START_R0[3]` from `--r0`, and `--discs=lo:r:n,...` for the disc radius and
  order by row, since y⁺ has nearer singularities here. It prints its settings. Without `--rp` it is the covering
  script.
- `excited_echo_zeros_M3.py`: the table's maker. `--check --mutate=margin|sha|frame|rho` each exit 1.

**H1.** Lemma S does not close at the default rp = 0.1 at any of the three zeros (contraction 1.2016, 21.98 and
1.58×10¹⁸ at the second zero, Z1 and Z2), so H1 and the covering use the rp in the table. Its mutation series gives
lemma S false, as it must. The old sector lemma's radius r₀, which starts the covering's ray run, is 0.07 at all three
zeros, and the covering's first row is at g₀ + 3.

**H2.** The covering's check C1–C8 passes at each zero, and the C¹ sets' planted-truth check holds (its mutation, the
wrong sign, certifies 0 of 12, 0 of 23 and 0 of 23 discs of row 11, as it must). Dropping the tile (5, 6) fails the
check (exit 3), and so does dropping the first row (`--mutate=droprow:0`, exit 3). `theorem_A_sets_M.py` holds at each
zero, fails with `--mutate=centre` (exit 1), and its `--selftest` passes. The discs' radius and order by row
(`--discs=lo:r:n,...`) are 115:24:70, 65:12:60, 45:8:50, 36:6:50, 27:4:50, 0:2:50 at the second zero, 115:24:70,
65:12:60, 45:8:50, 36:6:50, 28:4:50, 0:2:50 at Z1, and 115:24:70, 85:12:60, 60:10:60, 45:6:50, 28:4:50, 0:2:50 at Z2.

**H3.** Lemma 6a(3) holds with the certificate's state box at ξ₁ = 0.3. Its mutations fail as they must at each zero: a
G_slow of 9×11, which is not square, and a backward integration whose steps are swapped, which fails to integrate.

**The controls and the recheck.** The nine controls C0–C8 of `certify_M.py` give their expected results at all three
(exit 0). `certify_M_recheck.py` exits 0 with the same margins at each, and with `--mutate` it exits 1.
`certify_M_sys.py selftest` exits 0 (`--mutate=coupling` exits 1). `startcheck 3` exits 0 (`--mutate` exits 1), but at
r₀ = 0.05 it needs `CERTIFY_M_PREC=512`: at 256 bits the file series' rounding, 8.7×10⁻⁷⁶, is above the rigorous radius,
9.5×10⁻⁹⁵. This is a property of the check, not of the certificate. `crosscheck 3` agrees at the three centres
(7.1×10⁻¹³, 1.6×10⁻¹³ and 2.3×10⁻¹², and 8.2×10⁻¹² for Z2 at r₀ = 0.05, with `CERTIFY_M_R0=0.05`); its mutation exits 1.

**The certificates are the stored files.** They are in `solver/proof/data/`, with the runs of the hypotheses in
`solver/proof/lemmas_M_runs/echo_zeros_M3/`. The logs that the table's maker does not read are in raw
`I360-dh170/echo_zeros/main_logs/`:
- second zero: `A_M_box_M3_e2b_1e-17.json` (sha256 2a887537…) and `A_M_point_M3_e2b.json` (68a1e090…);
- Z1: `A_M_box_M3_ez1b_1e-17.json` (8551ad99…) and `A_M_point_M3_ez1b.json` (458b108f…);
- Z2: `A_M_box_M3_ez2b_1e-23.json` (7647e23e…) and `A_M_point_M3_ez2b.json` (ffc55905…).

The full hashes are in `data/excited_echo_zeros_M3.csv`. The large outputs (the covering's rows, the boxes of the failed
attempts and of the frame test, the lemma 6a exports) are in raw `I360-dh170/echo_zeros/`. The stored files were made
with python-flint 0.9.0 and FLINT 3.6.0 on x86-64 Linux; the `fpm` hash of the build is 24f385393086c3a8, where #1079's
was 589e5a810bc50289. The difference was not investigated. The zeros have not been rerun on another machine.

**What the same certificate needs at M = 5 for the second zero** (3.661910241, 1.102974183; harmonics from raw
`I1272-mac-mp/m5/zero.json`: B₃ 0.28063519733896712, C₃ 0.019459800934624459, B₅ 0.022433979886555779, C₅
0.0027982446310790795). Nothing here has been run beyond the start data. The pilot of the start data, a call over p ±
10⁻⁹ at the default r₀ = 0.0622, verifies: N = 138, contraction 0.4356 over the box and 0.4370 over the Cauchy box, sup
|η| 6.68×10⁻²⁴, the Cauchy part of the derivatives 1.65×10⁻¹⁴ (exit 0). At r₀ = 0.05 it fails ("fixed point not
verified", exit 1), so Z2's choice does not carry over. The rest is an estimate from M = 3, not a measurement:
- The box. The M = 5 certificate of the fundamental zero has boxes near 10⁻¹⁸ (§6.1). The second zero at M = 3 needs a
  box 5 decades smaller than the fundamental's (10⁻¹⁷ against 10⁻¹²), so M = 5 needs about 10⁻²³ or smaller, with the
  point's centre refined to a g(p̂) of that size (`refine` with `--iters=2`). The M = 5 certificate is the second-order
  chart (`certify_M2.py`, A_M2.md), whose box run costs more than M = 3's.
- Lemma S and 6b₀ at rp = 0.08 (`CONF[5]`) have not been run at this zero. They failed at the default rp at M = 3 at all
  three, so the `lemma6_sector_M.py --M=5 --x=<p̂>` run is the first thing to try, with a smaller rp if it fails.
- The covering has 366 discs at the fundamental zero, about 20 h of process time (§9). At M = 3 the excited zeros'
  coverings have 2.6 to 4.1 times the discs and 1.3 to 2.4 times the process time of the fundamental's 183 discs and
  3.5 h. That scales to about 1000 to 1500 discs and 25 to 50 h at M = 5, on 4 to 6 processes about 4 to 12 h.
- H3 and the frame test (6 runs at the record's box) cost minutes at M = 3.

### 7.3 The zero of the second echoing solution at M = 5 (#360, #1326)

The second zero of 7.2 has a five-harmonic version at (A, ω/ω∞) = (3.661910241, 1.102974183), with harmonics from raw
`I1272-mac-mp/m5/zero.json`. The hypotheses of §6 hold there, so Theorem A(5) holds at this zero: in its box the
five-harmonic selection condition holds at exactly one point, and the zero is simple. Assuming Braaksma's theorem, as
before, the status is *certified*. So the zero of 7.2 is not an artifact of the three-harmonic truncation. The trusted
code is that of 6.1 at M = 5, the second-order chart (`certify_M2.py`, A_M2.md), plus the changes listed below. Every
number in the table is read from a stored file by `excited_echo_zeros_M3.py --M=5`, which writes
`data/excited_echo_zeros_M5.csv`.

| | second zero, M = 5 |
|---|---|
| table value (A, ω/ω∞) | 3.661910241, 1.102974183 |
| `refine 5` moved it by (dA, dω/ω∞) | −4.0×10⁻¹⁰, −3.0×10⁻¹⁰ |
| centre p̂ (A, ω/ω∞) | 3.66191024059821195758756…, 1.10297418270146231910500… |
| centre p̂ (B₃, C₃) | 0.28063519733896711679484…, 0.01945980093462445907013… |
| centre p̂ (B₅, C₅) | 0.02243397988655577853939…, 0.00279824463107907946407… |
| start radius r₀ of the real-leg path | 0.0622 |
| box (h, w_A, w_B) | (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵) |
| Krawczyk margins of the box | +0.969, +0.985, +0.991, +0.991, +0.989, +0.990 |
| Krawczyk sub-box (h, w₃, w₅) | (10⁻²⁴, 10⁻³⁰, 10⁻³¹), margins +1.000 in all six |
| max \|Y g\| / width in the sub-box | 1.3×10⁻⁸ |
| (H0) start data over p̂ ± 10⁻⁹ | N = 135, contraction 0.4356 (Cauchy box 0.4370), sup \|η\| 3.14×10⁻²⁴ |
| (H1) lemma S at rp = 0.08, over p̂ ± 10⁻⁶ | 0.9155 |
| (H2) 6b₁ covering | 22 rows, 476 discs, X_c inside X_b with slack 1.000×10⁻¹⁶ |
| (H2) process time of the covering | 19.5 h (rows 18.4 h, the ray 1.1 h) |
| (H3) ρ₆ₐ (Λ) | 0.12675 (0.5263) |
| sets check (X_c ⊂ X_b, K(X) ⊂ X_c, X_c ⊂ ball) | HOLD |
| frame test: runs that pass, smallest margin | 6 of 6, +1.000 (the box runs print the box's margins above) |

The point certificate is the full box (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵). Lemma 6a runs from the state box of the sub-box, which
is the Krawczyk test's own ball; X_c, the decimal box the covering must cover, lies inside both (the sets check, its
inclusions (2) and (3)). The sub-box's image K(X) has radius at most 3.16×10⁻³⁰ in A and 1.56×10⁻³⁰ in ω/ω∞ (rigorous
upper bounds; the other four are in `sets_s2b.log`).
The frame test passes by #1081's criterion: 6 of 6 runs and a smallest margin above +0.2. Each run's perturbed
content differs from the record's box in 6249, 6249, 6254, 6253, 6252 and 6254 stored leaves, and all six make the
same 10356 perturbed `qr_pivot` calls, so the perturbation took effect and the margins did not move.

**What had to change.** The M = 3 recipe of 7.2 does not carry over unchanged:
- The box is (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵) in the second-order chart. The state box that lemma 6a takes is far smaller, see H3.
- `refine 5 --iters=2` is rerun from the first refine's output (tag `s2b`), as at M = 3, to bring g(p̂) down.
- Lemma S fails at the default rp = 0.1, so H1 and the covering use rp = 0.08 and the old sector lemma's r₀ = 0.07.
- The covering failed at h = 10⁻¹² and, at h = 10⁻¹⁶, with the default disc table. Its ray is run at h = 10⁻¹⁶ with the
  disc table of the M = 3 second zero.
- At r₀ = 0.05 the start data do not verify (7.2); r₀ = 0.0622 is kept.

**Changes to the code, each with a check that fires.**
- `lemma6b1_cover_M5_discs.py`: a wrapper around `lemma6b1_cover_M.py` that sets the disc radius and order by row
  (`--discs=lo:r:n,...`), as `lemma6b1_cover_M3_rp.py` does at M = 3. Without `--discs` it is the covering script.
  The table is 115:24:70, 65:12:60, 45:8:50, 36:6:50, 27:4:50, 0:2:50.
- `review_1079/perturb_box_M2.py`: runs `certify_M2.py` with `perturb_box.py`'s last-bit perturbation.
- `theorem_A_sets_M5_s2.py`: `theorem_A_sets_M.py`'s check with the second zero's inputs. `--mutate=centre` exits 1; its
  `--selftest` exits 0 (the null mutation `decimal` holds; `wide`, `centre`, `kbox` and `six_a` fail).
- `excited_echo_zeros_M3.py --M=5`: the table's maker. `--check --mutate=margin|sha|frame|rho` each exit 1. The M = 3
  table is byte for byte unchanged and its four mutations still exit 1.

**H0.** `h0M5.py` verifies the start data over p̂ ± 10⁻⁹ (exit 0). Its mutation `widen`, a real box of width 0.5, fails
with "fixed point not verified" (exit 1).

**H1.** Lemma S closes at rp = 0.08 (0.9155), and `lemma6_sector_M.py` at p̂ prints ALL CHECKS PASS. The series mutation
makes lemma S false, as it must.

**H2.** The covering's check C1–C8 passes (exit 0), and so does the C¹ sets' planted-truth check, whose largest excess
is 8.1×10⁻¹⁵. Its control `--mutate=far` fires; `--mutate=nov` does not at h = 10⁻¹⁶, because the smallest excess,
4.8×10⁻¹⁶, is below the inflation 10⁻¹¹, which the script's help states for h below 10⁻¹³. The mutation `mutate --j=11`
(the wrong sign) certifies 0 of 12 discs of row 11, as it must. Dropping the tile (5, 6) fails the check (exit 3), so
does dropping the first row (`--mutate=droprow:0`, exit 3: b₁ = 392.76 is below g₀ = 402), and so does a covering run
about the wrong centre (exit 3, "C1 centre: FAIL"; the right centre passes).

**H3.** Lemma 6a(3) needs a state box at ξ₁ = 0.3 much smaller than the point certificate's. It fails on the full box
(state radius 3.9×10⁻⁷: step size underflow, "no a priori enclosure") and on the sub-box (10⁻²⁰, 10⁻²⁶, 10⁻²⁷)
(‖I − R G_slow‖ ≤ 4.05). It holds at (10⁻²², 10⁻²⁸, 10⁻²⁹) with ρ₆ₐ = 0.1873 and at (10⁻²⁴, 10⁻³⁰, 10⁻³¹) with ρ₆ₐ =
0.12675 (708 steps, 2481 s, ‖I − R G_slow‖ ≤ 3.98×10⁻⁴), which is the record. Its mutations fail as they must: a G_slow
of 13×17, which is not square, and a backward integration whose steps are swapped, which underflows.

**The controls and the recheck.** The controls C0–C8 of `certify_M.py` give their expected results (exit 0).
`certify_M_recheck.py` exits 0 with the same margins, and with `--mutate` it exits 1. `certify_M_sys.py selftest` exits
0 (`--mutate=coupling` exits 1). `startcheck 5` and `startcheck_p.py` exit 0, and their mutations exit 1.

**Checks that did not give a result here.**
- `d2check` at M = 5 exits 1 on the stored finite differences (steps δ = 10⁻¹⁰ for k = 0, 1, 10⁻¹⁹ for k = 2, 3 and
  10⁻²² for k = 4, 5): the midpoint ratio is 122, with 24 of 126 entries above 1, all in directions k = 4 and 5. The 122
  is the same in the boxes with h = 10⁻²⁰, 10⁻¹⁸ and 10⁻¹⁶ (h is the box's, not the step). The finite difference is not
  the cause, and the cause is not found:
  - Re-differencing k = 4, 5 at δ = 10⁻²⁰ and at 10⁻¹⁸ gives exit 0 (worst midpoint ratio 0.080 and 0.067; with
    `--mutate=fd` exit 1 at both, ratio 61.7 and 54.9). They pass because the Richardson error grows as δ²: the worst
    err / |FD| is 1.9×10⁻⁹ at 10⁻²², 1.9×10⁻⁵ at 10⁻²⁰ and 0.19 at 10⁻¹⁸. The worst deviation of the FD from the box's
    midpoint does not move: 5.37×10⁻⁷ |FD| at 10⁻²² and 10⁻²⁰ and 1.06×10⁻⁶ at 10⁻¹⁸, at entry (i, j, k) = (1, 1, 5).
    Rounding noise ∝ 1/δ would have made it fall 10⁴-fold. A pass here is not agreement to 10⁻¹⁰.
  - The difference quotients at 10⁻²² and 10⁻²⁰ differ by 9.2×10⁻¹⁰ of their column's largest entry (δ² truncation).
    Tightening the numerics from tol 10⁻³² and order 30 to 10⁻⁴² and 36 changes the k = 5 quotient at δ = 10⁻²⁰ by
    2.4×10⁻³³. So the quotient is converged, and the deviation is not rounding in it.
  - The deviation of Y⊗W(X)'s midpoint from the quotient (3.5×10⁻⁸ to 5.4×10⁻⁷ |FD| at the worst entries of k = 4, 5;
    about 10⁻²³ of the largest entry and at most 10⁻¹² of the enclosure's radius) is the same to three digits in all
    three boxes, and the radius does not shrink with the box (2.0 to 2.8×10²⁰ at entry (0, 0, 5)). Entries with k ≤ 3
    deviate by about 5×10⁻⁹ |FD| and pass.
  - The rigorous enclosure contains FD at every step, by a radius of at least 2.7×10² |FD| in the entries examined.
    The Krawczyk test does not use this check. Candidates not tested: the numerics' start (series) against the
    rigorous start at the same p, and the second-order chart conversion in k = 4, 5. Other steps for k = 0, 1, 2, 3
    were not tried.
- `krawczyk --hier` exits 1: `HIER[5]` is the fundamental zero's point.
- `crosscheck 5`, the comparison of J against `inner_np`, prints DISAGREE at p̂ (1.3×10⁻⁵ of max |y|; M = 3 agreed to
  10⁻¹²). The disagreement is float64 rounding in `inner_np`, not an error of p̂. At the stored `XCHECK[5]` and at
  A + 10⁻³ this code's J did not finish (81 CPU-minutes and 3.6 h), so the bar's second part is run at A + 10⁻⁹.
  - `inner_np` at p̂, M = 5, ξ = 0.2: J₁, J₃, J₅ are 10⁻⁶ to 10⁻⁵ and change by their own size with rtol/atol 10× looser
    or tighter, with A moved by one ulp or by 10⁻¹³, and with the start radius moved by ±5%. They do not converge as
    the tolerances tighten (floor 10⁻⁶ to 10⁻⁵). All of them lie along one direction (J₁ : J₃ : J₅ about 1 : 5.5 : 14).
  - A second code, `inner_stokes/inner_mp.py` (mpmath Taylor integrator, no code shared with `certify_M.py`), gives at
    p̂
    |J| ≤ 3.7×10⁻²¹ of max(1, max |y|) at 30 digits and ≤ 5.4×10⁻³¹ at 40 digits (bar 10⁻²⁰ met). Its control at
    A + 10⁻⁶, 30 digits, gives 3.3×10⁻³ to 6.6×10⁻² and fails the bar, as it must.
  - At A + 10⁻⁹ this code's J and `inner_mp`'s (40 digits) agree to 3.5×10⁻¹², 4.2×10⁻¹³ and 1.9×10⁻¹² (J₁, J₃, J₅
    relative; limited by the 12 printed digits; bar 10⁻¹⁰ met).
  - Sensitivity: dJ/dA is 1.2×10⁸ (J₁) to 1.8×10⁹ (J₅). `inner_mp` run on `inner_np`'s own float64 inputs gives
    |J₅| 4.6×10⁻⁷ (the double representation of p̂ alone); `inner_np`'s own arithmetic adds about 33× that. Its noise
    equals a shift of A by 8×10⁻¹⁵ at ξ = 0.2 and by 4×10⁻¹⁴ to 2×10⁻¹³ at ξ = 0.25, so it does not fall as ξ grows.
    The size of the cancelling terms against the fundamental zero was not measured.
  - A separate certificate, `nk_point.py --cut=5 --chain=1` (convergent series, shares the equations and no code with
    this one; its `--chain` option is not yet reviewed), closes at the second solution with 5 harmonics at
    Δ = 1.490419064908381678 ± 9.34×10⁻¹⁹ (a rigorous enclosure), ω/ω∞ = 1.102974182701462319 ± 8.3×10⁻¹⁹. Our
    ω/ω∞ = 1.1029741827014623191050 lies inside. Its M = 3 run gives 1.128592504486398940 ± 7.7×10⁻¹⁹ against the stored
    1.12859250448639893999616.
- `start_cover_M2.py --rerun` and `theorem_A_sets_M.py --M=5` compare against the fundamental zero's stored runs, so
  they do not apply to this zero. `theorem_A_sets_M5_s2.py` does the same check on this zero's own files.

**The certificates are the stored files.** They are in `solver/proof/data/`, with the runs of the hypotheses in
`solver/proof/lemmas_M_runs/echo_zeros_M5/`, their logs and `solver/proof/logs/`: `A_M2_box_M5_s2b_1e-16.json` (sha256
983fb10c…), `A_M2_chart_M5_s2b.json` (23d68fd2…) and `A_M_refine_M5_s2b.json`. The full hashes are in
`data/excited_echo_zeros_M5.csv`. The large outputs (the covering's rows and ray, the boxes of the other h, the frame
test's boxes, the lemma 6a exports) are in raw `I360-dh170/echo_zeros_M5/`. The stored files were made with python-flint
0.9.0 and FLINT 3.6.0 on x86-64 Linux, `fpm` hash 24f385393086c3a8. The zero has not been rerun on another machine.

**Against M = 3.** The M = 3 second zero has a box of (10⁻¹⁷, 10⁻¹⁸), 476 discs and a covering of 4.7 h; at M = 5 the
box is (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵) in a different chart, the same table gives 476 discs, and the covering takes 19.5 h on this
machine. The disc count matches the M = 3 second zero's, not the 1000 to 1500 that 7.2 estimated, and the process time
is below its 25 to 50 h. The old estimate for the box (10⁻²³ or smaller) was also pessimistic: the box that passes is
10⁻¹⁶ in h, with the state box for lemma 6a at 10⁻²⁴.

## 8. Mutation table

Every check added here has a runnable mutation or control. Each verdict was written down before the run (the expected
column), and `mutations_M.py` compares it with the outcome; exit status 0 only if all match. Results are in
`solver/proof/lemmas_M_runs/mutations_M.json`.

| name | what is broken | expected | exit | as expected |
|---|---|---|---|---|
| `fp_series_M3` | step (i): one coefficient of the harmonic-3 D series off by a relative 1e-6 | caught | 0 | yes |
| `fp_series_M5` | step (i), M = 5 on inner_np's ray: one coefficient of the harmonic-5 D series off by 1e-6 | caught | 0 | yes |
| `fp_cdrop_M3` | step (i): the series built without the c harmonics +-4 (an inconsistent harmonic set) | caught | 0 | yes |
| `fp_diagpath_M3` | guard, not a mutation: the diag splitting with a non-ray kernel bound (invalid there) must be refused | caught | 0 | yes |
| `fp_control_r0` | control: start radius 0.3, the contraction must fail | fails | 2 | yes |
| `fp_m1` | control: M = 1 reproduces fixed_point.py (constants, start values, start data) | passes | 0 | yes |
| `usys_label` | system: s_mu = i abs(mu) w in the u-form (the label sign lost); the comparisons with the xi-form and with fixed_point's encoding must fire | caught | 0 | yes |
| `usys_clean` | control: the system self-tests at M = 3, 5 | passes | 0 | yes |
| `S_series_M3` | lemma S: one coefficient of the harmonic-3 series off by 1e-6 | caught | 0 | yes |
| `S_series_M3_box` | lemma S over the certificate's box 1e-6: the same mutation, caught by the centre's identity checks | caught | 0 | yes |
| `S_series_M5_box` | lemma S at M = 5 over the certificate's box 1e-6: the harmonic-5 series off by 1e-6 | caught | 0 | yes |
| `S_control_rp` | control: lemma S at R+ = 0.13^2, beyond the contraction (0.83 at 0.1, label terms grow like R+) | fails | 2 | yes |
| `disc_m1` | control: lemma D at M = 1 reproduces lemma6b1_disc.certify | passes | 0 | yes |
| `jump_partial_M3` | 6a: only J_D,1 = 0 assumed (J_D,3 dropped): G_slow is not square, 6a must not be established | caught | 0 | yes |
| `jump_swap_M3` | 6a: y- = conj(y+) without the reflection mu -> -mu: must fail | caught | 0 | yes |
| `jump_coords_M3` | 6a: (1 - i mu w) in the change of variables at xi_a; at M = 1 not caught (second order); reported only | report | 0 | yes |
| `cover_check_M3` | control: the 6b1 gluing and covering check C1-C8 on the M = 3 runs (C^1 mode, certificate's box): PASS | passes | 0 | yes |
| `cover_drop_M3` | 6b1 gluing check with tile (5, 6) left out: must print FAIL | fails | 3 | yes |
| `cover_droprow_M3` | 6b1 check with every tile of row 0 left out: C8 must fail, the bands reach b_1 = 249.76 < 260 | fails | 3 | yes |
| `cover_sign_M3` | 6b1: every disc of the innermost row with the fast term of the wrong sign: none may be certified | caught | 0 | yes |
| `c1_truth_M3` | control (double precision): y+ at x^ and x^ +- h e_i lies in the saved C^1 sets at rows 1, 6, 9, 11 | passes | 0 | yes |
| `c1_nov_M3` | C^1 sets with the derivative columns dropped: the off-centre points must fall outside | caught | 0 | yes |

Every verdict matches (`python3 mutations_M.py --all`; the verdicts are in `lemmas_M_runs/mutations_M.json`). The
console output of the 21 entries is in three logs: `lemmas_M_runs/mutations_cheap.log` (the 13 cheap entries, the output
of `python3 mutations_M.py`), `mutations_cover.log` (5) and `mutations_jump.log` (3). Notes:

- `cover_droprow_M3`, and with `--raw` the M = 5 pair `cover_check_M5` (passes) and `cover_droprow_M5` (fails at C8,
  b₁ = 392.76 < g₀ = 402), were added with C8's outer radius u₁ (§5.2) and run with `--only` (raw
  `I414-mac/mutations_c8.log`; §5.3).
- `fp_series_M3`, `fp_series_M5` and `fp_cdrop_M3` were first seen *not* to fire. Without the structural vanishing
  check, the harness lowered the weight exponent to fit the mutated polynomial and proved a weaker, true lemma about it.
  The check was added and the entry rerun (§2.2).
- `S_series_M3` fired only at a point until #865 (found on the Pi in #861). Over a box the residual numerators' lower
  coefficients need only contain 0, which wide balls always do, and the vanishing orders came from an unmutated centre
  run. `lemma_S_M` now runs the centre with the same series code and requires its identity checks over a box as well.
  `S_series_M3_box` and `S_series_M5_box` are caught, at 10⁻⁶ and at 10⁻⁹, and the certificate's two runs are
  bit-identical to the code before the change on the same machine. `lemma6_sector.py` (M = 1) has the same check, and
  its mutation over the box 10⁻⁹ is caught. On aarch64 Linux and on Windows (#912; raw `I912-rpi5/` 98587d7a and
  `I912-winb/` 2799f34e) every run has its required status, and the code before the fix misses the box mutation
  (exit 3). The two certificate JSONs differ from the Mac's only in the last digits of the f64 weights (up to
  1.2×10⁻¹² relative) and in four of M = 5's ball radii (up to 3%), with equal midpoints and verdicts.
- `jump_coords_M3` is reported, not caught on the pilot's box: ρ₆ₐ = 0.866 < 1 with the wrong mode normalization (0.12
  at M = 1). Since #413 it is not caught on the certificate's state box either (0.928; 1.058 with `acb_mat.inv`, whose
  overestimate made that catch; A_M_review.md F8). As at
  M = 1 (§11.6), the error enters at second order through the flat estimate. What guards the normalization is
  `lemma6_usys_M.py`'s test (c).
- The 6a mutations ran on the pilot's B₁, so they test the harness, not a proof.

## 9. Cost, and a proposed task for the local machine

**Measured on the cloud machine** (2 cores at load 15–19; each process got about a fifth of a core; wall-clock):

| piece | M = 3 | M = 5 |
|---|---|---|
| step (i), one run at a point / over a box (table rows) | 4–8 s / 6–17 s | 7–32 s / 15–56 s |
| start data with derivatives over a box | 32–59 s | 188–285 s |
| lemma S + old sector lemma + flat estimate over a box | minutes (not timed separately) | minutes |
| `hier.py` zero, then `refine_zero_M.py` | 9 min, then 76 s | (8-thread run, README), then 35 min |
| 6a backward flow (pilot), ξ₁ = 0.2 → 0.067 | 389 steps, 50 min | not run |
| 6b₁ ray run (11 legs), C¹ mode | 903 steps, about 30 min (resumed once) | not run |
| 6b₁ rows 0–11, C¹ mode, 183 discs | 11 676 Lohner steps, 12 565 s of process time (two processes, about 2 h wall) | not run |

Per Lohner step, M = 3 costs about 6 times M = 1 (2 s against 0.3 s at comparable load). That is consistent with the
dimension (15 against 9 states, cubic in the matrix work) and the number of harmonic products. The C¹ columns add
almost nothing per step: 100 s for the first ray leg, against 102 s without them.

**Estimate for M = 5 (not measured):** 18 rows and 366 discs, 2.2 times the arc length of M = 3, at about 3 times the
cost per step (19 against 13 states). That is roughly 6 times M = 3, about 20 hours of process time: 4–5 hours on
5 local threads with the rows in parallel. A pilot of its innermost row and its disc radii comes first.

**Proposed task for the local 8-thread machine** (for the coordinator to queue in comms.txt; nothing has been written
there). Below-normal priority, one process per thread, from `solver/proof/` on a checkout containing this branch.

*Part A, lemma 6a(3) with the certificate's state box: 1 thread, about 1 hour.* When the certificate's M = 3 box run is
final, write its hull of y⁺(0.3; X_c) as JSON with keys M, h, x (its p̂), xi1 = "0.3" and yX_xi1 (13 [re, im] arb
strings in `lateral_np.py`'s order). Then:

```
python3 lemma6_jump_M.py --M=3 --box=<that JSON> --json=lemmas_M_runs/lemma6a_M3_cert.json
```

- Pass: ρ₆ₐ < 1.
- Stop if the backward integration fails (step-size underflow) or G_slow is not proved invertible. B₁'s width is then
  the limit, as in the x̂ pilot of §7.
- Also check (H2): its final centre within about 10⁻¹⁰ of the p̂ used in §5.3, and h ≤ 10⁻⁹. Otherwise rerun the
  covering with `--x=` and `--h=` (Part B's commands with --M=3 and rows 0–11, about 3.5 hours of process time).
- Push the JSON and the log.

*Part B, lemma 6b₁(5), after the M = 5 certificate: 5 threads, about 5 hours.* With P the certificate's M = 5 centre
and H ≥ its h:

```
python3 lemma6b1_cover_M.py probe --M=5                                           # NOT rigorous: disc radii, ~15 min
python3 lemma6b1_cover_M.py ray --c1 --M=5 --h=$H --tag=_cert --x=$P              # ~1-2 h; --resume after a restart
python3 lemma6b1_cover_M.py row  --M=5 --h=$H --tag=_cert --x=$P --j=17          # the innermost row first (pilot)
python3 lemma6b1_cover_M.py rows --M=5 --h=$H --tag=_cert --x=$P --only=...      # the other 17 rows over 5 threads
python3 lemma6b1_cover_M.py check --M=5 --h=$H --tag=_cert --x=$P --json=lemmas_M_runs/lemma6b1_check_M5_cert.json
python3 lemma6b1_cover_M.py c1check --M=5 --h=$H --tag=_cert --x=$P                # control
python3 lemma6b1_cover_M.py c1check --mutate=nov --M=5 --h=$H --tag=_cert --x=$P   # mutation
```

- Stop if the probe shows the M = 3 radii failing at the inner rows. In that case set `disc_params` for M = 5, which
  changes the design, so the ray run must come after it.
- Stop if row 17 has a disc that is not certified.
- Stop if the ray run's start fails. The C¹ start data at M = 5 use the old sector lemma at r₀ = 0.07
  (`START_R0`), whose complex Cauchy box has not been run at M = 5 with `--sector`.
- Push `lemma6b1_runs_M5_cert/` and the logs.

## 10. Reproduce

From `solver/proof/`. Times are wall-clock on the shared 2-core machine at load 15–19, single process under
`nice -n 10`.

```
python3 lemma6_usys_M.py                                   # the system self-tests (a)-(f), M = 3 and 5, ~15 s
python3 fixed_point_M.py --check-m1                        # M = 1 reproduces fixed_point.py, ~20 s
python3 fixed_point_M.py --M=3                             # step (i) at the M = 3 zero, ray 3pi/8, r0 = 0.1, plain, seconds
python3 fixed_point_M.py --M=3 --diag --r0=0.0741 --arg=5pi/16 --cbox=1e-3   # over the complex box, seconds
python3 fixed_point_M.py --table --Ms=3 --json=lemmas_M_runs/fixed_point_M_table_M3.json        # section 2.4, ~3 min
python3 fixed_point_M.py --table --Ms=5 --json=lemmas_M_runs/fixed_point_M_table_M5.json        # ~6 min
python3 fixed_point_M.py --data-table --Ms=3 --json=lemmas_M_runs/fixed_point_M_data_M3.json    # start data, ~3 min
python3 fixed_point_M.py --M=3 --data --box=1e-9 --r0=0.0741 --arg=5pi/16 --diag    # start data, printed per component
python3 start_cover_M2.py --box=data/A_M_box_M3_1e-10.json --rerun   # (H0) at M = 3: RERUN: PASS, exit 0, seconds
python3 start_cover_M2.py                                  # (H0) at M = 5: COVERED, exit 0, seconds
python3 start_cover_lemmas_M.py --M=3 --rerun              # the lemmas' own start sets at M = 3: COVERED, RERUN: PASS
git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../../choptuik-large-d-raw    # once, beside the checkout
python3 start_cover_lemmas_M.py --M=5 --raw=../../../choptuik-large-d-raw --rerun     # the same at M = 5, 15 s
python3 start_cover_lemmas_M.py --M=5 --raw=../../../choptuik-large-d-raw --selftest  # 5 mutations not covered: PASS
python3 start_cover_lemmas_M.py --M=7 --raw=../../../choptuik-large-d-raw --rerun     # the same at M = 7, 40 s
python3 theorem_A_sets_M.py --M=5 --raw=../../../choptuik-large-d-raw             # X_c and X_b at M = 5: HOLD, exit 0
python3 theorem_A_sets_M.py --M=5 --raw=../../../choptuik-large-d-raw --selftest  # decimal holds, 4 fail: PASS
python3 lemma6_sector_M.py --M=3 --scan --json=lemmas_M_runs/lemmaS_scan_M3.json      # lemma S over (r+, k), ~10 min
python3 lemma6_sector_M.py --M=3 --rp=0.1 --k=20 --box=1e-6 --Z=0.004489 --json=lemmas_M_runs/lemma6_sector_M3_rp0.1_1e-6.json
                                                           # lemma S, old sector lemma, flat estimate over x^ +- 1e-6, ~1 min
python3 lemma6_sector_M.py --M=5 --rp=0.08 --k=20 --box=1e-6 --Z=0.004489 --json=lemmas_M_runs/lemma6_sector_M5_rp0.08_1e-6.json
python3 lemma6_jump_M.py --M=3 --pilot=1e-10 --xi1=0.2 --rho=0.2 --save-B=lemmas_M_runs/lemma6a_pilot_M3_B.json \
    --json=lemmas_M_runs/lemma6a_pilot_M3_xi0.2.json       # 6a pilot (NOT rigorous: double-precision B1), ~1 h
python3 lemma6_jump_M.py --M=3 --box=<certificate box JSON>   # 6a proper, once the point certificate exists
python3 lemma6b1_estimate_M.py --M=3                       # planning: sizes and singularity distances, ~2 min
python3 lemma6b1_disc_M.py                                 # lemma D at M = 1 reproduces lemma6b1_disc, ~15 s
python3 lemma6b1_cover_M.py design --M=3                   # the rows and tiles
python3 lemma6b1_cover_M.py probe --M=3                    # NOT rigorous: disc radii at double-precision centres, ~5 min
python3 lemma6b1_estimate_M.py --M=3 --arc=26.98 --h=1e-8 --box0=2.5e-5   # why the hull restart fails (row 11)
python3 lemma6b1_cover_M.py ray --M=3 --h=1e-8             # the hull method (fails on row 11, kept for the record)
P=2.7264758856311463335934955261561100705557331671411,1.0156030948577872100059533565790022881883333496973,0.14441947847010155933389143095194965903793037966287,0.011087425888116783540971263261694760868044985018780
python3 lemma6b1_cover_M.py ray --c1 --M=3 --h=1.1e-9 --tag=_cert --x=$P   # C^1 ray run on the certificate's box,
                                                           # ~30 min -> lemma6b1_runs_M3_cert/ray.json (--resume after a restart)
python3 lemma6b1_cover_M.py row  --M=3 --h=1.1e-9 --tag=_cert --x=$P --j=11            # the hardest row, ~26 min
python3 lemma6b1_cover_M.py rows --M=3 --h=1.1e-9 --tag=_cert --x=$P [--only=J1,J2,..] # the other rows, ~3 h
python3 lemma6b1_cover_M.py check --M=3 --h=1.1e-9 --tag=_cert --x=$P --json=lemmas_M_runs/lemma6b1_check_M3_cert.json
                                                           # C1-C8: must print PASS, 1 s
python3 lemma6b1_cover_M.py c1check --M=3 --h=1.1e-9 --tag=_cert --x=$P    # planted truth for the C^1 sets, ~5 min
P5=2.71857918921174241298383648012843280883,0.99922840320656778341382852244561290493,0.14920357491144750568385993252030607895,0.01471905249025135288037099322184756733,0.00840534690576166107173716067740959800,0.00147034518159157802673581431742815600
RAW=../../../choptuik-large-d-raw
python3 lemma6b1_cover_M.py recheck --M=5 --h=1e-18 --x=$P5 --runsdir=$RAW/I38-macm3/lemma6b1_runs_M5_cert --inputs=$RAW/I39-mac/disc_inputs --procs=2
                                                           # 6b1(5): 366 discs from stored inputs, then C1-C8: PASS, ~16 min CPU
python3 lemma6b1_cover_M.py recheck --M=5 --h=1e-18 --x=$P5 --runsdir=$RAW/I38-macm3/lemma6b1_runs_M5_cert --inputs=$RAW/I39-mac/disc_inputs --procs=2 --mutate=sign
                                                           # 0 of 366 certified, exit 0 (caught), ~16 min CPU
python3 lemma6b1_cover_M.py recheck --M=5 --h=1e-18 --x=$P5 --runsdir=$RAW/I38-macm3/lemma6b1_runs_M5_cert --inputs=$RAW/I39-mac/disc_inputs --mutate=drop:9,5 --only=9 --discs=5
                                                           # fails, exit 3; so do centre:0,10 (--only=0 --discs=10),
                                                           # w:17,3 and lam:17,3 (--only=17 --discs=3), box0:0 (--only=0
                                                           # --discs=0); §5.3
python3 lemma6b1_cover_M.py check --M=5 --h=1e-18 --x=$P5 --runsdir=$RAW/I38-macm3/lemma6b1_runs_M5_cert --mutate=droprow:0
                                                           # row 0's tiles left out: C8 fails, b_1 = 392.76 < g0 = 402,
                                                           # exit 3; without --mutate: PASS, exit 0, seconds; §5.3
python3 mutations_M.py [--all]                             # section 8; exit 0 only if every verdict matches
python3 prec_chain_check.py --raw=../../../choptuik-large-d-raw --selftest    # no decimal read before the precision, 5 min
python3 refine_zero_M.py --M=3 --A=2.726475886 --wf=1.015603095 --x=0.144419478,0.011087426   # the zero (double precision)
python3 lemmas_M_report.py all                             # the tables of this note, from the saved runs
```

The rigorous M = 3 commands above were rerun on aarch64 Linux (Raspberry Pi 5, python-flint 0.9.0, FLINT 3.6.0; #849,
raw `I849-rpi5/` d2f12fd1), with lemma 6b₁'s covering computed there under its own tag. Its check passes with the stored
covering's 183 tiles, 579 pieces and 461 links, and `c1check` and `mutations_M.py --all` pass. Every changed bound
moves by at most 2.1×10⁻¹² relative, except the lemma S scan. The scan's stored file came from an earlier run whose
|η| is 1681 to 1696 times this code's, whose contraction differs in the 11th digit, and whose N at r₊ = 0.045 is 250
instead of 251, with every row passing in both. The Mac and the Pi agree with each other to 1.4×10⁻¹³, so the
stored `lemmaS_scan_M3.json` and `.log` are now the Mac's run of this code. The cause of the old file's values was
not found. The table of §3.3 does not change.

Lemma 6b₁(5)'s covering on p̂ ± 10⁻¹⁸ was rerun there too, under its own tag (#853, raw `I853-rpi5/` fc6db14b). All 366
discs certify, with the same disc and Lohner step counts per row as win2's (#121). The check passes with the same 366
tiles, 1188 polar rectangles and 957 links. Dropping tile (9, 5) fails it with win2's three failures, and the
wrong-sign mutation certifies 0 of 38 discs. Per disc, Λ agrees with win2's to 1.1×10⁻⁸, except one disc of row 17
(1.1×10⁻⁵). The box radii are 0.924 to 1.088 times win2's, as ball radii differ between builds (AGENTS.md). The Pi's
enclosures pass the check on the Mac (python-flint 0.9.0, FLINT 3.6.0), with the same counts and the same failures
when the tile is dropped, and win2's pass on the Pi.

The rest of the M = 5 set was rerun there as well (#861, raw `I861-rpi5/` f3b02202): step (i)'s tables, lemma S with
the old sector lemma and the flat estimate over x̂ ± 10⁻⁶, lemma S's scan, and lemma 6a(5) at p̂ with #184's controls.
The tables and the sector run equal the stored ones in every printed digit. Lemma 6a(5) on the Pi's own B gives
ρ₆ₐ = [0.2124578258 ± 4.08×10⁻¹¹] < 1, against macm3's [0.2120798569 ± 1.46×10⁻¹¹] (#184). The two balls are 0.18%
apart and disjoint, since ρ₆ₐ is assembled from upper bounds and the two B differ in radius (3.248×10⁻⁵ against
3.030×10⁻⁵), as AGENTS.md describes. macm3's B gives [0.2120798571 ± 1.53×10⁻¹¹] on the Pi, and the Pi's B gives
[0.2124578262 ± 3.74×10⁻¹¹] on the Mac. The controls give #184's verdicts. Lemma S's series mutation is caught at a
point, as `mutations_M.py` runs it, but not over a parameter box (#865). The stored M = 5 scan log had 22 rows, with
|η| 491 to 530 times this code's at r₊ ≤ 0.09 and the same contraction constants. The Mac's and the Pi's runs agree in
all 27 rows to 2.6×10⁻¹¹ relative, so the stored `lemmaS_scan_M5.log` and `.json` are now the Mac's run. The table of
§3.3 keeps its values, and its r₊ = 0.05 row now gives all three k.

Both sets were also rerun on Windows x86-64 (a Surface laptop, Python 3.14, python-flint 0.9.0, FLINT 3.6.0; #876, raw
`I876-winb/` 8dddc5d6), with lemma 6b₁(3)'s covering under its own tag and lemma 6a(3) at the certificate's box. Every
run exits 0, and every control gives its stated verdict, `mutations_M.py --all` included. The 6b₁(3) check passes
with 183 tiles, 579 pieces and 461 links. Lemma 6a(3) gives ρ₆ₐ = 0.04128 against the stored 0.04135, and lemma 6a(5)
gives 0.2133 against the Pi's 0.2125 and macm3's 0.2121. The B of 6a(5) has the Pi's midpoints in all 722 strings and
radii up to 24% apart. macm3's and the Pi's B pass on Windows, and Windows's covering and B pass on the Mac (ρ₆ₐ =
[0.2133038160 ± 2.11×10⁻¹¹]). With #121 (6b₁(5) on win2), every lemma of A(M = 3) and A(M = 5) has a Windows run.
The stored 6a files are now the run of #413 on main ecf4904e, with G_slow⁻¹ enclosed by preconditioning (raw
`I413-mac/step5`, 56e25967e): `lemmas_M_runs/lemma6a_M3_cert.json` gives ρ₆ₐ = 0.03405363788 and `lemma6a_M5_cert.json`
(the sub-box p̂ ± (10⁻¹⁸, 10⁻²⁶, 10⁻²⁷) of `data/A_M2_6a_M5_sub1e-18.json`) gives 0.07900219374, each to ten digits
of a ball of radius below 10⁻⁹⁶. Their B equal those of #1159's run (raw `I1159-mm5/step5-MC`, 3f4e3a91e) in value,
on which `acb_mat.inv` gave [0.04121056093 ± 2.71×10⁻¹²] and [0.2105055979 ± 2.44×10⁻¹¹]. No second machine has
rerun them yet.

## 11. Proposed text for A_certify.md and PROOF.md

The coordinator edits those files; this is proposed text only.

**For A_certify.md §7 ("From M = 1 to M = 5"), a new last bullet:**

> - **The lemmas around the point certificate** ([A_lemmas_M.md](A_lemmas_M.md)). Step (i), lemma S, lemma 6b₀, the
>   flat estimate of 6a and the disc lemma of 6b₁ carry over to M harmonics with the same proofs. The fast eigenvalue
>   repeats across harmonics, so the inverse operator, its domains and the kernel bounds are those of M = 1. The labels
>   enter through s_μ = iμω in the O(1/z) terms. On rays their weight cancels exactly, since |(t/z)^{s_μ}| = 1, and a
>   second splitting of the fast row ("diag") removes them from the contraction. On lemma S's paths they remain
>   perturbations of size |s_μ|R₊. Step (i) is certified at M = 3 and 5 at `hier.py`'s zeros, at points and over boxes,
>   with start data in all M + 1 parameters (`fixed_point_M.py`); M = 1 reproduces `fixed_point.py` bit for bit.
>   At M = 3, lemma S, lemma 6b₀ and the flat estimate of 6a are certified over x̂ ± 10⁻⁶, and lemma 6b₁ is certified
>   on the point certificate's box p̂ ± 1.1×10⁻⁹ by a covering with 183 discs in a C¹ mean-value form. The M = 1
>   covering method fails on the innermost row at M = 3. The backward step of 6a waits for the certificate's state box
>   at ξ₁ = 0.3. At M = 5, lemma S, 6b₀ and the flat estimate are certified, and 6b₁ is a local-machine task.

**For PROOF.md §4, after "Prototype status at M = 1" (one paragraph):**

> *Toward M = 3 and 5* ([proof/A_lemmas_M.md](proof/A_lemmas_M.md)). The parts of Theorem A that turn a point
> certificate into the theorem have been generalized to M harmonics: the start-value fixed point with parameter
> derivatives, lemma S, and lemmas 6a, 6b₀ and 6b₁. At M = 3 all of them are certified on boxes that contain the
> point certificate's box, except the backward step of 6a, which needs that certificate's state box at ξ₁ = 0.3.
> At M = 5, 6b₁ remains to be run. Theorem A(3) then follows from a point
> certificate (validated integration and a Krawczyk test on the M + 1 real D-jump conditions at one radius) whose box
> lies in the boxes used there.

A log cited here as `logs/<name>.log` that is not in `solver/proof/logs/` is in the raw-data repository
(choptuik-large-d-raw) as `I1318-moved/solver/proof/logs/<name>.log`.
