# Theorem B(3) with constants: the script map (#364)

This is a scoping note that no second reader has checked. It maps each piece of Theorem B(1)'s certified chain
([B_chain.md](B_chain.md)) to the scripts that make its constants, says where the number of harmonics M enters, and
lists what exists and what is missing for M = 3. No M = 3 certificate was run for it, and no certificate code was
written. Section 10 estimates the fixed-sector form of B5(1) at M = 3 and 5 in double precision (*numerical evidence*
and *conjecture*, no bound). Status words follow [AGENTS.md](../AGENTS.md). Scripts are in `solver/proof/`. The raw
output of the checks and of the two desk scripts of §4 is in the raw-data repository, folder `I364-mac/` (commit
e6639b4e4).

Contents

- [1. Where the chain starts at M = 3](#1-where-the-chain-starts-at-m--3)
- [2. The map](#2-the-map)
- [3. Dependency order and the first runnable step](#3-dependency-order-and-the-first-runnable-step)
- [4. A forecast of ln n₀(3) (conjecture)](#4-a-forecast-of-ln-n3-conjecture)
- [5. Checks of the map: the M = 1 scripts rerun](#5-checks-of-the-map-the-m--1-scripts-rerun)
- [6. Discrepancies](#6-discrepancies)
- [7. Z_max(3) measured in double precision](#7-z_max3-measured-in-double-precision)
- [8. Z_max(5) and the growth of ln n₀(M)](#8-z_max5-and-the-growth-of-ln-nm)
- [9. Z_max(7) and the growth of ln n₀(M) with four points](#9-z_max7-and-the-growth-of-ln-nm-with-four-points)
- [10. The fixed-sector form of B5(1) at M = 3](#10-the-fixed-sector-form-of-b51-at-m--3-364)
- [Progress](#progress)

## 1. Where the chain starts at M = 3

- **Theorem B(1)** is *certified* for n ≥ e^{89.75}, assuming Braaksma's theorem, with |p_n − p*|_∞ ≤ e^{67.84}/n
  (B_chain.md §15).
- **Theorem B(M)** is *proved* for each fixed M given its lemmas, with no numerical n₀(M). B8(M) and (H8) are proved in
  B8_constants.md §10, B5(1) given (H8) in B5_inner.md §4, and B5(2) given B5(1) (notes/P6_scope.md §9.3, item 5).
- **Theorem A(3)** is *certified* on a tilted box around p̂ = (A, ω/ω∞, B₃, C₃) = (2.72647588563088004,
  1.01560309485773330, 0.144419478470076894, 0.0110874258881167086). Its half-widths are 10⁻¹⁰ in the two outer
  directions and 4×10⁻¹⁶ in the two inner ones (A_M.md §6.2).
- **Lemmas S, 6a, 6b₀, 6b₁ and the start-value lemma** are *certified* at M = 3 (A_lemmas_M.md). Lemma S(3) holds over
  the real box x̂ ± 10⁻⁶ at R₊ = 0.01, with contraction 0.8252 at k = 20 (§3.3 there).

So the M = 3 chain starts from A(3) and its lemmas. Every link from B5(1) on needs an M-harmonic port of its M = 1
script. The model is the one of B(1): p, m on the odd harmonics |μ| ≤ M, b and c on the even |ν| ≤ M + 1, every binary
product projected (B8_constants.md §11, item 1).

## 2. The map

Notation as in B_chain.md: 𝒦 is B5(1)'s complex parameter box (B5_inner.md §5.1), u* the matching point, d₀ the bound
on the gauge offset, |c(0) − c^K(0)|₁ ≤ d₀n⁻⁵. A *port* generalizes an M = 1 script to M harmonics. Costs are one
agent's working time, review not included. Commands run in `solver/proof/`. "Rerun" marks the commands of §5.

| Piece | What it proves | M = 1: command and stored constant | Where M enters | M = 3 today | Missing at M = 3; cost; new hypothesis? |
|---|---|---|---|---|---|
| A(M) | the zero p* of the inner multipliers, simple; the box X of B7 | A_certify.md §12.6 (not rerun); X = x̂ ± 10⁻⁹ | the whole model; 2 real parameters (A, ω/ω∞) become 4 (A, ω/ω∞, B₃, C₃) | *certified*, tilted box 10⁻¹⁰ / 4×10⁻¹⁶ (A_M.md §6.2) | nothing for A(3) itself; B7's box is a separate choice (B7 row). None; no new hypothesis |
| B1, Lemma F | the formal 1/n series to order K | `b8m_formal.py 1 4 --check` (rerun): decay exponents 5 and 4; top-degree coefficients agree with `series_arb.py` to 3.7×10⁻⁷⁵ (B8_constants.md §2; the rerun prints 1.35×10⁻⁷⁴, §6) | every order's harmonics; `formal(K, F, om, M)` takes M | *proved* for every odd M (Lemma F). `b8m_formal.py 3 4 --check` passes, but at the M = 1 zero with F₃ = 0 (the default of `params()`) | A(3)'s zero in `params()`; the inner-series check `check_inner` at M = 3 (M = 1 only now). Hours; no |
| B2 | the slow–fast structure | `fast_eigenvalues.py` (checked symbolically) | the fast eigenvalues per harmonic | *proved* (C_selection.md §13.1) | nothing specific to M = 3. P6_scope.md §9.3 item 2 leaves open whether the computation uses the truncation. No |
| B4, B4.P | the multipliers exist and are analytic in p | *cited* (Braaksma); B4.P's contraction certified on a box (A_certify.md §4.5) | M + 1 labels | *cited* for every M; the start-value lemma is certified at M = 3 over complex ±10⁻³(1 + i) boxes (A_lemmas_M.md §2.4) | none; no |
| B5.0, B5.1 | the inner limit and the n⁻¹𝓠₁ structure of the matching | `b5_system.py` (rerun; 6.42×10⁻⁶³, `b5_system.log`), `b5_formulas.py` (rerun) | `b5_system.py` sets `M = 1` at module level (its ODD and EVEN lists), and `b5_formulas.py` imports them | *proved* by hand for every M (B5_inner.md §8) | the symbolic checks at M = 3: M as a flag, then a rerun. Hours to a day (sympy with 2 + 3 more harmonics). No |
| B8 (Lemmas W, K, D, B8.a, B8.b) | continuation of the centre-regular solution to 𝒟′_n, remainder bounds h | `b8m_scan.py 4 73.89,70,66,62,58 --rA=2e-6 --rW=2e-6 --log=…` (rerun): closes at ln n₀ = 73.89 down to 62, fails at 58; h = (2.415×10⁶, 6.27×10⁶, 6.165×10⁵, 1.666×10⁵) at 73.89 (`b8m_scan_K4_box.log`) | ‖Ω‖ = M\|ω\| (`b8m_bounds.py` has \|ω\|); the atoms of the series (`b8m_atoms.py` hard-codes the 2×2 determinant); the kernel cells; the (M + 1)-dimensional odd space (B8_constants.md §10) | *proved* for every M, no numerical n₀(M). `b8m_model.py` checks the reduced system at M = 3 (3.18×10⁻⁴⁹, rerun) | M-generic `b8m_atoms.py` and `b8m_bounds.py`, the kernel cells of Lemma K with ‖Ω‖ = 3\|ω\|, on a box around A(3)'s zero. Weeks. No new hypothesis. B8(3)'s own threshold is unknown: B8(1)'s is set by the far-region gain γ_F (B8_constants.md §7.3) |
| Lemma R | the remainder equations, identities I1 to I4 | `b8m_identities.py` (rerun): ≤ 3×10⁻⁷⁷ (`b8m_identities.log`) | the products and their projections | *checked* at M = 3 with K = 2 (same script) | K = 4 at M = 3. Hours; no |
| Lemma D′ | B8 and (H8) on the fixed outer radius Z_B = κ₁/(cos κ ln n₀) | *proved* (B_chain.md §1); Z_B = 0.0085 | none in the proof (monotonicity in n); Z_B must match B5(1)'s Z | *proved* for every M | none. Z_B(3) is set by B5(1)'s Z(3). No |
| (H8) | B8's output on the inner arc in B5(1)'s form, with data δ | `b8m_h8.py 4 73.89 --log=b8m_scan_K4_box.log --rA=2e-6 --rW=2e-6` (rerun): δ = (8.3×10⁻⁵, 79.04, 3.232, 6.464) (B5_inner.md §8); at d₀ = 10⁷ δ = (8.23×10⁻⁵, 122.309, 3.2313, 6.4632) (`b8m_h8_K4_L73.89_d0_1e7.log`, rerun) | `SeriesArb` at M = 1; δ_Φ's leading part is the O(1/n) inner data, 76.56 (`b5_data.py`, rerun) | *proved* for every M (B8_constants.md §10) | port with B8(3); the M = 3 leading data from `solver/inner_pert/first_order_jet.py`, which is M-generic, against `b5_data.py` ported. Days after B8(3); no |
| B8's normalization (`--d0`) | B8 and (H8) for every offset with d₀ ≤ 10⁷ | `b8m_scan.py 4 73.89 --d0=1e7 --rA=2e-6 --rW=2e-6 --log=…` (rerun): closes, h = (9.706×10⁷, 1.196×10⁸, 1.129×10⁷, 1.28×10⁷); d₀ = 10⁸ and 10⁹ do not close (B_chain.md §4) | through B8 | nothing | with B8(3). d₀(3) must exceed Lemma LC(3)'s offset. Days; no |
| B5(1) | W = O(1/n) on the matching domain: a super-solution b + Lx < x on 𝒲⁺_n | `b5_bounds.py --kappa=0.3 --Z=0.0085 --json=…` (rerun): contraction 0.9664; lemma S over 𝒦 at R₊ = 0.14², contraction 0.9519 (`b5_bounds_k0.3_Z0.0085.log`) | the state on M + 1 odd and M + 2 even harmonics; lemma S over 𝒦; the fast-row coefficients, up to 5.8 times larger at μ = 3 (§4); the label terms 3 + 2s_μ | *proved* for every M given (H8) (B5_inner.md §4). Lemma S(3) is certified only over the real box x̂ ± 10⁻⁶ at R₊ = 0.01 | lemma S(3) over a complex 𝒦(3) (`lemma6_sector_M.xs_of` builds real boxes only); an M-generic `b5_bounds.py`; the working Z(3). Weeks. No new hypothesis, but Z(3) sets n₀(3) (§4) |
| Lemma L | the inner jump is a fast-type solution; its label k(p) | `b5_label.py --json=b5_label.json` (rerun): ε_L ≤ 0.3527 at Z_L = 0.0081, flat estimate 0.1794, ‖V‖ ≤ 1.243, ‖V⁻¹‖ ≤ 1.481, δ ≤ 4.1×10⁻⁵ (`b5_label.log`) | the transport generator 𝒢 is (M + 1)×(M + 1); `eigen` is a closed form for 2×2; the spread δ of Re λ is 1.94×10⁻² at A(3)'s centre (§4) | the flat estimate at M = 3: Λ ≤ 0.2923 plain, 0.2199 diag, over x̂ ± 10⁻⁶ (A_lemmas_M.md §3.3) | the eigen-decomposition of the 4×4 𝒢 over 𝒦(3) in ball arithmetic; the flat estimate over 𝒦(3); the factor z^{−δ} is about 1.1 instead of 1. Days after lemma S over 𝒦(3); no |
| B5(2) | the label of the outer jump: (I + R̃)V⁻¹k + Ẽ, ‖R̃‖ ≤ 0.3527, \|Ẽ\| ≤ C_E/n | `b5_jump.py --h8log=b8m_h8_K4_L73.89_d0_1e7.log --json=b5_jump_d0_1e7.json` (rerun): C_E = e^{76.942}; e^{76.916} at d₀ = 0 (`b5_jump.log`) | e^{1/(2u*)}, u*^{1−μ₊} with μ₊ = 2.237 at M = 3 against 1.7313; x_Φ for M + 1 Φ-components | *proved* for every M given B5(1) | port: the superposition of B5(1)'s super-solutions. Days after B5(1)(3); no |
| Lemma P | Theorem A's Jacobian J_D equals ℓ̃·(multiplier), ℓ̃ holomorphic and bounded | `b7_adjoint.py box --hr=1.1e-8 --hi=1e-8 --out=b7_box.json`, then `b7_adjoint.py adjoint --box=b7_box.json --out=b7_adjoint.json` (rerun): χ of order 10²⁵, relative radius 1.95×10⁻⁴; ‖ℓ̃‖ ≤ 1.626×10⁻⁶ (B_chain.md §8.2) | the secant flow of M + 1 labels; A(3)'s matching, done in tilted coordinates | nothing | a port of `b7_adjoint.py` to the M = 3 secant flow and to A(3)'s matching data. Weeks; no |
| B7 | exactly one zero of the outer selection condition in X, within C₇/n | `b7_ift.py --adj=b7_adjoint.json --jump=b5_jump_d0_1e7.json --json=b7_ift.json` (rerun): n₀ = e^{89.75}, C₇ = 2.8991×10²⁹ = e^{67.839}; ‖J(X)⁻¹‖ ≤ 44.4, min over ∂X of \|J_D\| ≥ 2.63×10⁻¹¹, ‖R‖ ≤ 0.649 (B_chain.md §8.3) | 4 real unknowns and 4 real equations (k₊₁, k₊₃) instead of 2 and 2; the shape of X | nothing | Krawczyk and the degree argument in ℝ⁴, on a box inside 𝒦(3). A(3)'s box has inner half-width 4×10⁻¹⁶, so X(3) is a new choice, and B7's margin depends on it. Days after Lemma P(3) and B5(2)(3); no |
| (E) | analytic at x = 1 if and only if Ψ_out ≡ 0 on the Stokes segment | proof only (B_chain.md §6) | none: a removable-singularity argument | *proved* for every M given (H-LC) | none |
| Lemma LC | the light-cone-gauge solution up to x = 1; gives (H-LC), (H-G) and the gauge offset | `b8m_lc.py 4 73.89 --rA=2e-6 --rW=2e-6 --lip --log=b8m_lc_K4.log` (rerun): θ = 0.7355, d₀ = 3.59×10⁶, N_L ≈ 5.76×10³¹ (B_chain.md §13) | B8's bound algebra; the light-cone exponents of μ = ±3 (`lightcone_exponents.py`); the Lipschitz matrix (1600 entries at M = 1) | nothing; non-resonance is *numerical evidence* for every M tested (P6_scope.md §9.3 item 6) | a port after B8(3). Weeks. Possibly a new hypothesis: whether the μ = ±3 exponents need a certified non-resonance condition is not settled here |
| Lemma J | the outer jump vanishes if its label does; gives (H-J) | `b8m_lcj.py --log=b8m_lc_K4.log --json=b8m_lcj.json` (rerun): θ = 0.17593, θ₀ = 5.8367×10⁻⁵ (`b8m_lcj.log`) | the norm weighted by half the fast exponent; M + 1 labels; lemma L's bounds near x* | nothing | a port after Lemma LC(3) and Lemma L(3). Days; no |

B6 is not needed (B_chain.md §8.4). The sum of the costs is several months of work, which agrees with #364's estimate.

## 3. Dependency order and the first runnable step

Each line needs the lines indented under it.

```
Theorem B(3)
├── B7(3): Krawczyk and degree in ℝ⁴ on a box X(3) inside 𝒦(3)
│   ├── Lemma P(3): backward adjoint of the M = 3 secant flow; J_D(3) = ℓ̃·k
│   │   └── A(3): certified (A_M.md §6.2)
│   └── B5(2)(3): C_E(3) at u*(3)
│       ├── Lemma L(3): 4×4 transport generator, ε_L at Z_L(3), flat estimate over 𝒦(3)
│       │   └── lemma S(3) over a complex 𝒦(3)
│       └── B5(1)(3): super-solution on 𝒲⁺_n; sets Z(3) and u*(3)
│           ├── lemma S(3) over 𝒦(3)
│           ├── B5.0 checks at M = 3 (b5_system.py, b5_formulas.py with M as a flag)
│           └── (H8)(3)
│               └── B8(3) with --d0
│                   ├── Lemma F at A(3)'s zero (b8m_formal.py params)
│                   ├── atoms and kernel cells at M = 3 (b8m_atoms.py, b8m_bounds.py)
│                   └── Lemma R at K = 4, M = 3 (b8m_identities.py)
├── (E): proved for every M given (H-LC)
├── Lemma LC(3): gives (H-LC), (H-G) and d₀(3); needs B8(3)'s bound algebra
│   └── light-cone exponents of μ = ±3
└── Lemma J(3): needs Lemma LC(3) and Lemma L(3)
```

**First runnable step.** Measure Z_max(3), the largest radius on which B5(1)'s fixed point closes at M = 3. It decides
n₀(3) (§4), and whether the M = 1 architecture is worth porting at all.
- (a) Lemma S(3)'s largest R₊ runs with existing code: `lemma6_sector_M.py --M=3 --rp=0.105 --k=20` and its neighbours,
  seconds each. It was not run here, since it is a certificate computation. Over a complex 𝒦(3) it needs a change to
  `xs_of`.
- (b) The fast-row limit needs code first: a double-precision port of `b5_numeric.py lip` (the sampled contraction of
  B5(1)'s fixed point, 0.937 at Z = 0.0085 for M = 1; B5_inner.md §5.2) to M = 3 at A(3)'s centre, scanning Z. It rests
  on `b5_system.py` with M as a flag. Days. Its result would be *numerical evidence*, not a certificate.

If Z_max(3) comes out near the forecast of §4, the lever of notes/P7_scope.md §4.2 comes first: B5(1) on a fixed
sector |z| ≤ Z_b with the exact inner variational flow. Lemma 6b₁(3)'s covering keeps M = 1's annulus (A_lemmas_M.md
§3.3), so its reach does not shrink with M as Z_max does.

## 4. A forecast of ln n₀(3) (conjecture)

**Method.** The same competition as notes/P7_scope.md §4.1, term by term. At M = 1 (B_chain.md §§3.2, 8.3),

```math
\ln n_0 = \frac{1}{2u_*} + (1 - \mu_+)\ln u_* + \ln\big(\lVert V^{-1}\rVert\,(x_{\Phi,-1} + x_{\Phi,+1})\big) + (\text{B7's margin}),
```

with 1/(2u*) = 61.728, (1 − μ₊) ln u* = 3.522, ln(1.481 · 78710) = 11.666 and B7's margin 89.75 − 76.942 = 12.81. The
sum is 89.72 against the certified 89.75 (`forecast_n0.log`). At M = 3, u* = Z cos κ is set by the smaller of two
limits on Z, nearly equal at M = 1 (B5_inner.md §5.4).
- (a) Lemma S's coverage, R₊ sin(π/4 − κ).
- (b) The loops of the inner variational operator through the fast row. Their gain is linear in Z times the fast-row
  coefficients, so Z_max scales as the inverse of those coefficients.

**Desk inputs** (`I364-mac/desk/coeffs_t0.py`, double precision at A(1)'s zero and at A(3)'s centre p̂; numerical
evidence, not certified). The script reproduces B_chain.md §2.1's eigenvalues 1.7313 ± 2.4918i and B5_inner.md §5.4's
coefficient ≈ 14 at M = 1.

| quantity at t = 0 | M = 1 | M = 3 | ratio |
|---|---|---|---|
| largest entry of \|∂(tG⁰)/∂P\| (the μ = M diagonal) | 13.840 | 79.911 | 5.774 |
| Perron root of \|∂(tG⁰)/∂P\| | 18.687 | 80.469 | 4.306 |
| largest \|3 + 2s_μ\|, lemma S's label term (A_lemmas_M.md §3.2) | 6.654 | 23.483 | 3.529 |
| μ₊ = max Re λ(𝒢) | 1.73126 | 2.23701 | |
| spread δ of Re λ(𝒢) | 2.2×10⁻¹⁶ | 1.94×10⁻² | |

The μ = 3 diagonal grows through D₂D = (2 + s)(1 + s), s = 3iω, which is quadratic in μω.

**Result** (`I364-mac/desk/forecast_n0.py`). The terms not known at M = 3, x_Φ, ‖V⁻¹‖ and B7's margin, are kept at
their M = 1 values.

| limit on u* | 1/(2u*) | ln n₀(3) |
|---|---|---|
| (a) lemma S(3)'s coverage at the certified R₊ = 0.01 | ≥ 112.2 | ≥ 143.3 |
| (a) the same at R₊ = 0.1077², extrapolated to contraction 1 from the k = 20 scan | ≥ 96.6 | ≥ 127.6 |
| (b) fast-row loop, scaled by \|3 + 2s_μ\| | ~217 | ~249 |
| (b) fast-row loop, scaled by the Perron root | ~265 | ~297 |
| (b) fast-row loop, scaled by the largest entry | ~356 | ~388 |

**Forecast (*conjecture*).** In the architecture of B(1), ln n₀(3) is about 250 to 390. Limit (b) binds before (a),
since it shrinks Z by a factor 3.5 to 5.8 against (a)'s 1.7 to 2.0. If the fast-row loop does not scale with these
coefficients, (a) gives a floor of about 128 to 143. Each factor 10 in x_Φ or in B7's degree margin adds 2.3.

**What it rests on.**
- The competition of P7_scope.md §4.1 carrying over unchanged to M = 3.
- Lemma S(3)'s certified scan over the real box. The coverage over a complex 𝒦(3) will be smaller.
- Hand-chosen scalings of the fast-row limit: Z_max(3)/Z_max(1) is the inverse ratio of the coefficients, with Z/Z_max
  as at M = 1. Which coefficient sets the loop is not known.
- x_Φ, ‖V⁻¹‖ and B7's margin at their M = 1 values. x_Φ will grow with the fast-row coefficients.

**What a real forecast needs.** The measurement of §3 (Z_max(3) in double precision). Then the M = 3 leading data δ(3)
from `first_order_jet.py`, x_Φ(3) from a double-precision B5(1) super-solution, and J_D(3) and ℓ̃(3) in double precision
for B7's margin. Those four give *numerical evidence* for n₀(3).

A second reading of the same scaling, also a *conjecture*: the μ = M diagonal grows like M²ω²/2, so in this
architecture ln n₀(M) grows like M². That is the reason to try the fixed-sector lever before M = 5.

## 5. Checks of the map: the M = 1 scripts rerun

On 2026-12-18 from 11:01 to 11:08 UTC, on a MacBook Air (Apple M5, macOS 27.0.1; Python 3.14.7, python-flint 0.9.0,
FLINT 3.6.0), under `nice -n 10`, at most two queues at once. Commands ran in `solver/proof/` at commit 5f1a6038, with
every output path redirected to `I364-mac/checks/`, so no stored file was touched. Times are wall seconds. "Equal" means
equal in every printed digit apart from timings.

| command | time | result |
|---|---|---|
| `b5_label.py --json=…` | 0 s | lemma S 0.9519, flat 0.1794, ε_L 0.35269, ‖V‖ 1.2426, ‖V⁻¹‖ 1.4810, δ ≤ 4.07×10⁻⁵; equal to `b5_label.log` |
| `b5_label.py check` | 1 s | equal to `b5_label_check.log` |
| `b5_bounds.py --kappa=0.3 --Z=0.0085 --json=…` | 1 s | contraction 0.9664, ln n₀ ≥ 73.89; equal to `b5_bounds_k0.3_Z0.0085.log` |
| `b5_bounds.py check` | 0 s | equal to `b5_bounds_check.log` |
| `b5_system.py` | 0 s | 6.42×10⁻⁶³; equal to `b5_system.log` |
| `b5_formulas.py` | 0 s | equal to `b5_formulas.log` |
| `b5_data.py` | 1 s | δ_Φ → 76.56, PASS; equal to `b5_data.log` |
| `b5_jump.py --json=…` | 0 s | C_E = e^{76.9164} |
| `b5_jump.py --h8log=b8m_h8_K4_L73.89_d0_1e7.log --json=…` | 0 s | C_E = e^{76.9417}, x_Φ = (40884.6, 39848.3) |
| `b8m_model.py` | 0 s | M = 1, 3, 5: 1.32×10⁻⁴⁸, 3.18×10⁻⁴⁹, 3.17×10⁻⁴⁹ |
| `b8m_formal.py 1 4 --check` | 0 s | exponents 5.000 and 4.000; top-degree agreement 1.35×10⁻⁷⁴ (§6); CHECKS OK |
| `b8m_formal.py 3 4 --check` | 0 s | CHECKS OK, at the M = 1 zero with F₃ = 0: a probe, not an M = 3 result |
| `b8m_atoms.py 4 0 0` | 0 s | equal to the centre half of `b8m_atoms_K4.log` |
| `b8m_identities.py` | 1 s | equal to `b8m_identities.log`, M = 3, K = 2 included |
| `b8m_scan.py 4 73.89 --rA=2e-6 --rW=2e-6 --log=…` | 2 s | record equal to the stored one in all 47 numbers; h = (2.415×10⁶, 6.27×10⁶, 6.165×10⁵, 1.666×10⁵) |
| `b8m_scan.py 4 73.89,70,66,62,58 --rA=2e-6 --rW=2e-6 --log=…` | 37 s | the five records equal to `b8m_scan_K4_box.log`'s; 73.89 to 62 close, 58 fails on the c lower bound |
| `b8m_scan.py 4 73.89 --d0=1e7 --rA=2e-6 --rW=2e-6 --log=…` | 8 s | record equal to the stored one; h = (9.706×10⁷, 1.196×10⁸, 1.129×10⁷, 1.28×10⁷) |
| `b8m_h8.py 4 73.89 --log=b8m_scan_K4_box.log --rA=2e-6 --rW=2e-6` | 1 s | (H8)(ii) PROVED; equal to `b8m_h8_K4_L73.89.log` |
| `b8m_h8.py 4 73.89 --log=…_d0_1e7.log --d0=1e7` | 1 s | δ = (8.23×10⁻⁵, 122.309, 3.2313, 6.4632); equal to `b8m_h8_K4_L73.89_d0_1e7.log` |
| `b7_adjoint.py box --hr=1.1e-8 --hi=1e-8 --out=…` | 64 s | equal to `b7_box.log`; `b7_box.json` equal apart from its time field |
| `b7_adjoint.py adjoint --box=b7_box.json --out=…` | 15 s | 196 steps, χ relative radius 1.95×10⁻⁴ |
| `b7_adjoint.py adjoint` on the rerun's own box | 15 s | equal to `b7_adjoint.json` apart from its time and box-path fields |
| `b7_ift.py --adj=b7_adjoint.json --jump=b5_jump_d0_1e7.json --json=…` | 0 s | n₀ = e^{89.75}, C₇ = 2.8991×10²⁹ = e^{67.839}; equal to `b7_ift.log` |
| `b7_ift.py` on the rerun's own adjoint (both adjoints) | 0 s | n₀ = e^{89.75}, C₇ = 2.8991×10²⁹ |
| `b8m_lc.py 4 73.89 --rA=2e-6 --rW=2e-6 --log=…` | 24 s | record equal to the stored one in all 121 numbers: d₀ 3.586×10⁶, N_L 5.758×10³¹, η_L 6.166 |
| `b8m_lc.py 4 73.89 --rA=2e-6 --rW=2e-6 --lip --lipout=… --log=…` | 56 s | θ = 0.7355 (Perron root 0.7051); Lipschitz matrix equal to `b8m_lc_lip.json` in all 1600 entries; record equal to `b8m_lc_K4.out` apart from two time fields |
| `b8m_lc.py --lipcheck=b8m_lc_lip.json` | 0 s | spectral radius 0.7051, θ = 0.7355 |
| `b8m_lc_liprep.py --out=…` | 179 s | LIPREP: PASS; 0 of 1600 entries differ by more than 10⁻⁹; θ = 0.7355 twice |
| `b8m_lc_numcheck.py 1000 --log=b8m_lc_K4.log` | 53 s | equal to `b8m_lc_numcheck_n1e3.log` |
| `b8m_lcj.py --log=b8m_lc_K4.log --json=…` | 1 s | θ = 0.17593, θ₀ = 5.8367×10⁻⁵; equal to `b8m_lcj.log` |

All 31 runs exit 0 (the last `b7_ift.py` row is two runs), and every stored constant of the map is reproduced. Skipped:
- `bash b8_chain_regen.sh`, which rewrites the stored files in place and takes about 20 minutes;
- the mutation controls of B_chain.md §11, B5_inner.md §10 and B8_constants.md §13, since this note adds no check;
- `b7_adjoint.py point` and its check (about 6 minutes each by B_chain.md §11; not needed for B7's constant);
- the Theorem A(1) certificate runs (A_certify.md), which are outside the B chain.

## 6. Discrepancies

1. **C₇ in B_chain.md §11.** Lines 602 and 613 say that the aarch64 and Windows reruns (#882, #893, 2026-11-15)
   reproduced C₇ = 2.8959×10²⁹, "the stored values". The stored `b7_ift.log` and `b7_ift.json`, and this rerun, give
   2.8991×10²⁹. The stored value was 2.8959×10²⁹ from 2026-11-04 (8447a826) until the regenerations of 2026-12-03
   (2cc3b919, d826ef2d, 1280a725). So the text was right when written and is stale now. §8.3's 2.90×10²⁹ = e^{67.84}
   holds. Proposed fix: after "C₇ = 2.8959×10²⁹" add "(the stored value then; 2.8991×10²⁹ since the regeneration of
   2026-12-03)".
2. **Lemma F's agreement number in B8_constants.md §2 and §9.** The text says the top-degree coefficients agree with
   `series_arb.py` to 3.7×10⁻⁷⁵. `b8m_formal.py 1 4 --check` now prints a worst relative difference of 1.35×10⁻⁷⁴. The
   text dates from 2026-10-22 (42fd139f), and `b8m_formal.py` or `series_arb.py` changed on 2026-12-03 (#1159). No log
   of this check is stored, and check_numbers.py does not pin it. The check's verdict is unchanged.

Not discrepancies: B8_constants.md quotes h_β = 6.166×10⁵ for the stored 616547.4, rounded up as a bound should be.
B_chain.md §11's times (b7_adjoint.py box "~6 min") are of the shared 2-core machine; it took 64 s here.

## 7. Z_max(3) measured in double precision

The first step of §3(b), done on 2026-12-21. Everything here is *numerical evidence* in double precision, and ln n₀(3)
is an estimate. Nothing is a bound. The command is `b5_numeric.py zmax` in `solver/proof/` (`--M=3` switches the model
through `b5_system.set_M`). The raw output is in the raw-data repository, folder `I364-mac/zmax3/` (commit 5ca173fb2),
whose README holds the forecast, written and pushed before the M = 3 run (502960fb0).

**What it computes.** It builds the matrix L of B5_inner.md §4 at the parameter point of Theorem A(M): A(1)'s zero, or
A(3)'s centre p̂ of §1. Each coefficient is the largest of its values at the points of a grid on the sector |z| ≤ Z,
0 ≤ arg z ≤ π/2 + κ. The grid is 6 radii × 9 angles, the grid of `b5_numeric.py lip`, with 12 × 25 as a check. The
Jacobians are finite differences of `b5_system.Model.f_0` along the formal inner series, truncated at its smallest
term. Z_max(M, κ) is the Z at which L's Perron root reaches 1, found by bisection to a relative 10⁻⁵. The root is
bracketed by Collatz–Wielandt bounds.

**What it does not compute.**
- No enclosures over cells, as `b5_bounds.py` makes them. At M = 1 the certified scan's last closing and first
  failing radii, 0.009 and 0.0091, lie 4.3 % and 3.3 % below the sampled Z_max(1).
- No ε-parts and no ϑ row. Both are below 10⁻¹³ at B(1)'s n₀ (B5_inner.md §5.2).
- No parameter box 𝒦: only its centre.
- Lemma S's coverage, limit (a) of §4, is not imposed. The estimates below apply it afterwards.

**Checks.** Each check runs at both M, except K1. All pass on the real data (`zmax_M1.out`, `zmax_M3.out`).

| check | M = 1 | M = 3 |
|---|---|---|
| K1, the planted check: `lip`'s stored 0.9371 at (Z, κ) = (0.0085, 0.3); below each of the 9 certified Λ of `b5_bounds_scan.log`; Z_max(1, 0.3) in [0.0090, 0.0100] | 0.937121; all 9; 0.0094060 | not run |
| K2: the sampled Φ ← P coefficients at \|z\| ≤ 10⁻⁷ against the closed form at t = 0 of `coeffs_t0.py`, bar 10⁻⁵ of the largest | ≤ 3.9×10⁻⁷ | ≤ 1.3×10⁻⁷ |
| K3: the truncated series in the inner system at \|z\| = Z_max, bar 10⁻⁹ | ≤ 9.5×10⁻¹⁵ | ≤ 2.5×10⁻¹⁴ |
| K4: the bisection's bracket; the root nondecreasing in Z over its 22 points | pass | pass |

The controls exit 0 when a check catches them and 3 when none does. An unknown name exits 2.
- `--mutate=jac` doubles the sampled Φ ← P coefficients. It is caught by K1 and K2 at M = 1 and by K2 at M = 3.
- `--mutate=drop` drops F_{±M} from the inner series. It is caught by K1, K2 and K4 at M = 1 and by K2 at M = 3.
- `--mutate=trunc` cuts the series to 4 terms. It is caught by K3 at both M.

All six exit 0 (`ctl_M1_*.out`, `ctl_M3_*.out`).

**Result** (`zmax_M1.out`, `zmax_M3.out`, grid 6 × 9). The 12 × 25 grid moves Z_max by at most a relative 1.1×10⁻⁵
at M = 3 and 1.7×10⁻⁴ at M = 1 (`summary.log`).

| κ | Z_max(1) | Z_max(3) | factor Z_max(1)/Z_max(3) |
|---|---|---|---|
| 0.2 | 0.0065166 | 0.0018749 | 3.476 |
| 0.25 | 0.0079943 | 0.0023286 | 3.433 |
| 0.3 | 0.0094060 | 0.0027738 | 3.391 |
| 0.35 | 0.0107501 | 0.0032096 | 3.349 |
| 0.4 | 0.0120263 | 0.0036348 | 3.309 |
| 0.5 | 0.0143761 | 0.0044497 | 3.231 |
| 0.6 | 0.0164649 | 0.0052114 | 3.159 |

**The forecast of §4, scored.** At κ = 0.3 the factor is 3.391, below the forecast's 3.529 to 5.774. That is a miss on
the mild side, by 3.9 % of the lower end. Z_max(3) = 0.0027738 lies above the forecast's 0.001629 to 0.002665.

**What sets Z_max** (`loops_compare.out`; the parts of L at κ = 0.3).
- The loop P → Φ → P through the Φ ← P coefficient, closed with Φ ← Φ, sets Z_max at both M. At M = 3 the μ = ±3 block
  of P and Φ alone gives a Z_max 1.9 % above the full one.
- Without Φ ← Φ and the C rows the factor is 4.035, close to the Perron-root scaling 4.306 of §4.
- The Φ ← Φ coefficient grows less, from 3.521 to 11.92, which brings the factor to 3.491.
- The C loops, which matter more at M = 1 (Z_max(1) 0.009742 without them), bring it to 3.391.

**ln n₀(3) in B(1)'s architecture** (an estimate). This is the competition of §4 (`forecast_n0.py`), with x_Φ, ‖V⁻¹‖
and B7's margin at their M = 1 values and μ₊ = 2.23701.
- At κ = 0.3, the working Z is 0.0025066 if it keeps B(1)'s fraction of Z_max (0.0085 of 0.009406). It is 0.0024756 if
  it keeps B(1)'s sampled root, 0.9371. ln n₀(3) is then 240.7 or 243.4, against 249 to 388 forecast and 89.75 at
  M = 1. Of the 240.7, 1/(2u*) is 208.8, and it scales as 1/Z.
- Lemma S(3)'s coverage over the real box (§4) is 0.00467 at κ = 0.3, 1.88 times the working Z. So limit (b) binds
  first, as §4 forecast.
- κ can be chosen anew at M = 3. With the working Z capped by that coverage, the smallest value on the scan is 192.9,
  at κ = 0.42 (`zmax_M3_kappa.out`). The coverage over a complex 𝒦(3) will be smaller, and B8's sector depends on κ.

The error bars differ in kind.
- Z_max: the bisection's bracket (10⁻⁵) and the grid spread above. The gap to a certified value is not measured at
  M = 3. At M = 1 it is 3 % to 4 %.
- ln n₀(3): the spread over the two choices of the working Z, 2.7. It also rests on three M = 1 terms, each of which
  adds 2.3 per factor 10.

**What this decides.** In the architecture of B(1), Z_max(3) puts ln n₀(3) near 240 at κ = 0.3, and near 190 with κ
chosen anew, against 89.75 at M = 1. This confirms §4's reading, though not its factor. So the fixed-sector form of
B5(1) (notes/P7_scope.md §4.2) should come before the port of the chain.

**Found on the way** (reported, not fixed).
1. `b5_system.py --M=3` passes its first three checks: 2.77×10⁻⁶², 1.47×10⁻³⁹ and 4.8×10⁻⁵¹. It exits 1 on the fourth,
   since |f_ε − f₀||z|²/ε = 127.7 is above that check's bound of 100, which was set at M = 1 (14.9 there). The value is
   the same at ε = 10⁻³⁰ and 10⁻⁴⁰ (`limit_scaling_M3.out`). So the difference is O(ε), and the limit does not depend
   on ϑ at M = 3 either. The bound needs to grow with M, or the check needs to compare two values of ε. The check
   now compares two values of ε (§8).
2. B5_inner.md's summary says that the contraction's constant is dominated by the loops through the fast row, Φ ← P
   and Φ ← C, and §5.4(b) names both coefficients, about 14 and 34. In the sampled L at M = 1, Φ ← C has the largest
   entries (243 at Z_max), but its loops carry shares of only 0.021 (Φ ← C) and 0.021 (C ← P) of the Perron root
   (`zmax_M1.out`). Removing the C rows raises Z_max(1) by 3.6 % (`loops_M1.out`, `summary.log`). The loop through
   Φ ← P, with Φ ← Φ, carries the rest.

## 8. Z_max(5) and the growth of ln n₀(M)

The test of §4's conjecture that ln n₀(M) grows like M², done on 2026-12-21 with a third point, M = 5. As in §7,
everything is *numerical evidence* in double precision, ln n₀ is an estimate, and nothing is a bound. The command is
`b5_numeric.py zmax --M=5`, at Theorem A(5)'s centre p̂ (`data/A_M2_chart_M5.json`, A_M2.md §6.4). The raw output is
in the raw-data repository, folder `I364-mac/zmax5/` (commit 8de1d6d06). Its README holds the forecast, written and
pushed before the M = 5 run (16fc5235c).

**The forecast.** At M = 3 the P → Φ → P loop of the top harmonic sets Z_max (§7). The forecast solved that 2 × 2
block of L for the Z at which its root is 1, with the t = 0 values of its two coefficients at each M: the Φ ← P
coefficient, the μ = M diagonal of |∂(tG⁰)/∂P| (79.911 at M = 3, 194.556 at M = 5), and the Φ ← Φ coefficient
|3 + 2s_M|/2 (11.742 and 19.155). The block was calibrated by the measured Z_max(3). The forecast at κ = 0.3 was a
factor Z_max(3)/Z_max(5) of 2.243, in a range of 2.192 to 3.236, and ln n₀(5) ≈ 501.

**Checks.**
- The planted M = 1 run, rerun with the M = 5 code, gives Z_max(1, κ) equal to §7's at every κ in every digit, and K1
  passes (`zmax_M1.out`).
- At M = 5, K2 to K4 pass at every κ: K2 ≤ 6.9×10⁻⁸, K3 ≤ 5.7×10⁻¹⁴ (`zmax_M5.out`). The 12 × 25 grid changes the
  sampled root at the bracket's lower end by at most 1.0×10⁻⁷ and leaves the bisection's bracket the same at every κ
  (`zmax_M5_fine.out`, `summary5.log`).
- The controls at M = 5 exit 0: `--mutate=jac` and `--mutate=drop` are caught by K2, `--mutate=trunc` by K3
  (`ctl_M5_*.out`).

**Result** (`zmax_M5.out`, grid 6 × 9; `summary5.log`).

| κ | Z_max(1) | Z_max(3) | Z_max(5) | Z_max(3)/Z_max(5) | Z_max(1)/Z_max(5) |
|---|---|---|---|---|---|
| 0.2 | 0.0065166 | 0.0018749 | 0.0008478 | 2.211 | 7.686 |
| 0.25 | 0.0079943 | 0.0023286 | 0.0010549 | 2.207 | 7.579 |
| 0.3 | 0.0094060 | 0.0027738 | 0.0012589 | 2.203 | 7.472 |
| 0.35 | 0.0107501 | 0.0032096 | 0.0014594 | 2.199 | 7.366 |
| 0.4 | 0.0120263 | 0.0036348 | 0.0016560 | 2.195 | 7.262 |
| 0.5 | 0.0143761 | 0.0044497 | 0.0020352 | 2.186 | 7.064 |
| 0.6 | 0.0164649 | 0.0052114 | 0.0023930 | 2.178 | 6.881 |

**The forecast, scored.** At κ = 0.3 the factor is 2.203, inside the forecast's range of 2.192 to 3.236, 0.5 % above
its lower end: OK. The central value 2.243 is 1.8 % above the measured one. The forecast's Z_max(5) is 1.8 % below
the measured one at κ = 0.3, and 1.5 % to 2.6 % below over the four κ. The forecast's ln n₀(5), 501.2, is 8.3 above
the estimate below.

**What sets Z_max(5)** (`loops_M5.out`, `loops_compare35.out`; κ = 0.3).
- The top harmonic sets it more strongly than at M = 3: the μ = ±5 block of P and Φ alone gives a Z_max 0.40 % above
  the full one (1.9 % at M = 3). The forecast's block, with the t = 0 coefficients, is 0.11 % above the sampled one.
- Without Φ ← Φ the P and Φ rows give a Z_max 20.1 % above the full one (31.1 % at M = 3).
- Without the C rows the Z_max is 0.17 % above the full one (0.62 % at M = 3).
- The shares of the Perron root are 0.454 (P ← Φ), 0.452 (Φ ← P at |μ| = 5) and 0.090 (Φ ← Φ at |μ| = 5).
- The Φ ← P coefficient grows from 80.07 to 194.7, and the Φ ← Φ coefficient from 11.92 to 19.25.

**ln n₀(5) in B(1)'s architecture** (the estimate of §7, with x_Φ, ‖V⁻¹‖ and B7's margin at their M = 1 values and
μ₊ = 2.21623).
- At κ = 0.3 the working Z is 0.0011377 at B(1)'s fraction of Z_max, or 0.0011178 at B(1)'s sampled root. ln n₀(5) is
  then 492.8 or 501.0, against 240.7 or 243.4 at M = 3. Of the 492.8, 1/(2u*) is 460.1.
- Lemma S(5)'s certified coverage over the real box (R₊ = 0.0064, A_lemmas_M.md §3.3) is 0.00299 at κ = 0.3, 2.67
  times the working Z. So limit (b) binds first, as at M = 3.
- With κ chosen anew and the working Z capped by that coverage, the smallest value on the scans is 348.5, at κ = 0.50,
  where the coverage just caps the working Z (`zmax_M5_kappa.out`, κ = 0.44 to 0.54 in steps of 0.02). At M = 3 it
  was 192.9, at κ = 0.42.

**The growth with M** (`n0_growth.py`; `growth.out`). The fit code ran first on synthetic data with known answers
(`n0_growth.py planted`): a + bM² recovers 70 + 20M², a·M^p recovers 90M^1.4, the three-point exponent recovers 2 and
1.5, and a + bM² shows its misfit on 50 + 10M^1.5. All five pass. The mutations `col`, `pow` and `ratio`, one per fit,
are each caught (exit 0). The fits use `la.lstsq`. ln n₀(1) is the same estimate at M = 1, 89.57, against the
certified 89.75.

| M | ln n₀ (B(1)'s fraction of Z_max) | ln n₀ (B(1)'s sampled root) | 1/Z_max |
|---|---|---|---|
| 1 | 89.57 | 89.57 | 106.3 |
| 3 | 240.7 | 243.4 | 360.5 |
| 5 | 492.8 | 501.0 | 794.3 |

| form | ln n₀ (fraction) | residuals |
|---|---|---|
| a + bM² | a = 80.09, b = 16.65 | −7.2, +10.8, −3.6 (2.2 % of the largest value) |
| a·M^p | a = 86.44, p = 1.034 | +0.036, −0.112, +0.076 in the logarithm of ln n₀ |
| a + bM^p through the three points | p = 1.728, a = 62.94, b = 26.62 | none (three parameters) |

The column of the sampled root gives the same picture: residuals of 2.1 % for a + bM², p = 1.044, and a three-point
exponent of 1.735. Three points fix two parameters loosely: one degree of freedom is left, and no error bar on a or b
is meaningful.

**Reading.**
- A pure power law does not fit: its residuals reach 0.11 in the logarithm, about 11 % of ln n₀, and the local
  exponent rises from 0.90 (M = 1 to 3) to 1.40 (M = 3 to 5).
- a + bM² fits to 2.2 %, with an offset of about 80. Its largest residual, 10.8, is larger than the spread over the
  two working Z (2.63 at M = 3, 8.20 at M = 5). With one degree of freedom the residuals are always in the ratio
  2 : −3 : 1, so only their size carries information.
- With the exponent free, the three points give 1.73. In the block model 1/Z_max ≈ (f + g/2)/a_κ, a_κ = sin(κ)/2,
  the Φ ← Φ term f = |3 + 2s_M|/2 grows like M and the Φ ← P term g like M². f's share falls from 32.5 % at M = 1 to
  22.7 % at M = 3 and 16.5 % at M = 5, so the exponent should rise toward 2 with M (a *conjecture*). ω also differs:
  2.970 at M = 1 against 3.882 and 3.819.
- So the conjecture survives as a *conjecture*: ln n₀(M) ≈ a + bM² describes M ≤ 5 to 2.2 %, and the leading part of
  the coefficient that sets Z_max, |(2 + s_M)(1 + s_M)|/2, grows like M². Three points do not fix the exponent, and
  the estimate rests on three M = 1 terms.

**b5_system.py's limit check** (§7, item 1). The check compared q = |f_ε − f₀||z|²/ε at ε = 10⁻³⁰ with a bound of 100
set at M = 1. It now asks that q agree at ε = 10⁻³⁰ and 10⁻⁴⁰ to a relative 10⁻¹⁰, which holds at every M if the
difference is O(ε). An O(1) part would change q by a factor 10¹⁰ between the two.
- q is 14.8772, 127.702 and 287.654 at M = 1, 3 and 5, with relative differences of 1.5×10⁻²⁸, 4.5×10⁻²⁹ and
  3.6×10⁻²⁹. All four checks of `b5_system.py` pass at the three M (`b5_system_M{1,3,5}.out`).
- The new control `--mutate=cvt` drops the [C ϑ]/2 part of f₀'s C′, an O(1) difference. It is caught at the three M,
  with a relative difference of 1.0×10¹⁰ (`b5_system_M{1,3,5}_cvt.out`). The old control `--mutate=t5` is still
  caught by this check. `b5_system.log` and the `b5_system.py` blocks of `b5_mutations.log` are regenerated.

**What this decides.** ln n₀(5) near 490 to 500 in the architecture of B(1), twice M = 3's, confirms §7: the
fixed-sector form of B5(1) (notes/P7_scope.md §4.2) comes before a port of the chain to any M > 1.

**Found on the way** (reported, not fixed).
1. The estimate's term ln(‖V⁻¹‖ x_Φ) (`b5_numeric.py`'s REST1, `forecast_n0.py`) takes x_Φ = (39861, 38849) of d₀ = 0
   (`b5_jump.log`), while B7's margin 89.75 − 76.942 takes C_E of d₀ = 10⁷. The x_Φ of d₀ = 10⁷ (`b5_jump_d0_1e7.log`)
   would add 0.0254 to every ln n₀ of §4, §7 and this section (`summary5.log`). The margin also holds `b7_ift.py`'s grid
   step, 0.118 (notes/P7_scope.md §4.4.1). Both are the same at every M, so they move only the offset a of the fits.
2. §2's row B5.0, B5.1 lists the symbolic checks at M = 3 as missing. `b5_system.py --M=3` and `--M=5` now pass all
   four of its checks. `b5_formulas.py` was not run at M > 1.
3. The 12 × 25 grid check cannot see a change of Z_max below the bisection's relative 10⁻⁵. At M = 5 the root moves by
   10⁻⁷ at most, so the grid's effect on Z_max is bounded by the bracket's width rather than measured.

**Reproduce** (in `solver/proof/`; `$OUT` is the raw folder `I364-mac/zmax5/`, `$OUT3` is `I364-mac/zmax3/`):

```
python3 b5_numeric.py zmax --M=1 --planted --kappas=0.2,0.25,0.3,0.35,0.4,0.5,0.6 --ref=$OUT3/zmax_M1.json --json=$OUT/zmax_M1.json
python3 b5_numeric.py zmax --M=5 --kappas=0.2,0.25,0.3,0.35,0.4,0.5,0.6 --ref=$OUT/zmax_M1.json --json=$OUT/zmax_M5.json   # ~5 min
python3 b5_numeric.py zmax --M=5 --kappas=0.2,0.25,0.3,0.35,0.4,0.5,0.6 --nr=12 --na=25 --json=$OUT/zmax_M5_fine.json    # ~5 min
python3 b5_numeric.py zmax --M=5 --kappas=0.3 --mutate=jac      # also drop, trunc: exit 0 when caught
python3 b5_numeric.py zmax --M=5 --kappas=0.44,0.46,0.48,0.5,0.52,0.54 --ref=$OUT/zmax_M1.json --json=$OUT/zmax_M5_kappa.json
python3 $OUT/loops.py 5 $OUT/loops_M5.json                      # the parts of L
python3 n0_growth.py planted                                    # exit 0; --mutate=col|pow|ratio: exit 0 when caught
python3 n0_growth.py fit $OUT/zmax_M1.json $OUT3/zmax_M3.json $OUT/zmax_M5.json --json=$OUT/growth.json
python3 b5_system.py --M=5                                      # and --M=1, --M=3; --mutate=cvt: exit 0 when caught
```

## 9. Z_max(7) and the growth of ln n₀(M) with four points

The test of §4's M² conjecture with a fourth point, M = 7, done on 2026-12-21. As in §7 and §8, everything is *numerical
evidence* in double precision, ln n₀ is an estimate, and nothing is a bound. The command is `b5_numeric.py zmax --M=7`.
Its parameter point is the chart centre p of `data/A_M2_chart_M7.json`, the zero of `data/M7_zero_mp.json` (Newton
residual max|g| 3.1×10⁻⁶⁰), rounded to 18 digits. **That point is not a certified zero**: Theorem A(7) is being
certified under #360. ZEROS[7] of `fixed_point_M.py` is the same point, rounded to 9 and 12 decimal places. The raw
output is in the raw-data repository, folder `I364-mac/zmax7/` (commit c0df1c7d4). Its README holds the forecast,
written and pushed before the M = 7 run (47e244918).

**The forecast** (`forecast_zmax7.py`). This is §8's block model, calibrated by the measured Z_max(5) (r₅ = 0.9949 at
κ = 0.3). The t = 0 coefficients at M = 7 are g = 370.228 for Φ ← P and f = 26.798 for Φ ← Φ. At κ = 0.3 the forecast
factor Z_max(5)/Z_max(7) was 1.8175, in a range of 1.8083 to 1.8503 (M = 3's calibration to the block alone). The
forecast ln n₀(7) was 870, and the forecast exponent of a least-squares a + bM^p through four points was 1.86.

**Checks.**
- `b5_system.py --M=7` passes its four checks: 5.99×10⁻⁶², 2.08×10⁻³⁹, 4.88×10⁻⁵¹, and q = 682.642 at ε = 10⁻³⁰ and
  10⁻⁴⁰ with a relative difference of 3.0×10⁻²⁹. Its control `--mutate=cvt` is caught, with a relative difference of
  1.0×10¹⁰ (`b5_system_M7.out`, `b5_system_M7_cvt.out`).
- The planted M = 1 run, rerun with the M = 7 code, gives §7's bisection brackets at every κ, bit for bit, and K1
  passes (`zmax_M1.out`).
- At M = 7, K2 to K4 pass at every κ: K2 ≤ 4.6×10⁻⁸ and K3 ≤ 8.3×10⁻¹⁴ (`zmax_M7.out`). The 12 × 25 grid leaves the
  bisection's bracket the same at every κ and changes the sampled root at its lower end by at most 1.6×10⁻⁸
  (`zmax_M7_fine.out`, `summary7.log`).

**Controls at M = 7.** By the script's convention they exit 0 when a check catches them and 3 when none does.

| control | what it changes | exit | caught by |
|---|---|---|---|
| `--mutate=jac` | doubles the sampled Φ ← P coefficients | 0 | K2 |
| `--mutate=drop` | drops F_{±7} from the inner series | **3** | none |
| `--mutate=trunc` | cuts the inner series to 4 terms | 0 | K3 |
| `--mutate=drop2` (new) | drops F_{±5} from the inner series | 0 | K2 |

`drop` is not caught at M = 7. It moves K2 from 4.1×10⁻⁸ to 5.39×10⁻⁶, below K2's bar of 10⁻⁵, and it leaves
Z_max's bisection bracket unchanged (`ctl_M7_drop.out`). The cause is the size of the top harmonic, not the check.
|F_M| is 7.2×10⁻², 4.3×10⁻³ and 2.4×10⁻⁴ at M = 3, 5 and 7. Dropping it changes the closed form of K2 by 7.4×10⁻³,
1.8×10⁻⁴ and 5.39×10⁻⁶ of the largest entry (`drop_desk.out`). At M = 7 that predicted change equals the control's
K2, which shows that the code uses F_{±7}. So at M = 7, dropping F_{±7} moves Z_max by less than the bisection's
relative 10⁻⁵. K2's bar was kept, since a bar set after seeing the data would be tuned to it. The new control
`drop2` drops F_{±(M−2)} instead. It is caught by K2 at
M = 3, 5 and 7, with K2 = 0.136, 3.14×10⁻³ and 9.43×10⁻⁵ (K4 also fails at M = 3), each exit 0. At M = 1 it
is not defined and exits 2 (`ctl_M{1,3,5,7}_drop2.out`).

**Result** (`zmax_M7.out`, grid 6 × 9; `summary7.log`).

| κ | Z_max(1) | Z_max(3) | Z_max(5) | Z_max(7) | Z_max(5)/Z_max(7) | Z_max(1)/Z_max(7) |
|---|---|---|---|---|---|---|
| 0.2 | 0.0065166 | 0.0018749 | 0.0008478 | 0.0004672 | 1.8148 | 13.949 |
| 0.25 | 0.0079943 | 0.0023286 | 0.0010549 | 0.0005817 | 1.8133 | 13.742 |
| 0.3 | 0.0094060 | 0.0027738 | 0.0012589 | 0.0006948 | 1.8120 | 13.539 |
| 0.35 | 0.0107501 | 0.0032095 | 0.0014594 | 0.0008058 | 1.8111 | 13.340 |
| 0.4 | 0.0120263 | 0.0036348 | 0.0016560 | 0.0009148 | 1.8102 | 13.146 |
| 0.5 | 0.0143761 | 0.0044497 | 0.0020352 | 0.0011253 | 1.8085 | 12.775 |
| 0.6 | 0.0164649 | 0.0052114 | 0.0023930 | 0.0013244 | 1.8069 | 12.432 |

**The forecast, scored.** At κ = 0.3 the factor is 1.8120, inside the forecast's range of 1.8083 to 1.8503 and
0.20 % above its lower end: OK. The central value 1.8175 is 0.30 % above the measured one. The forecast's Z_max(7)
is 0.20 % to 0.46 % below the measured one over the four κ. The calibration at M = 7 is r₇ = 0.9980, above r₅. The
forecast ln n₀(7), 869.7, is 2.5 above the estimate below. The forecast exponents, 1.858 by least squares and 1.991
through M = 3, 5, 7, are 0.009 and 0.017 above the measured ones.

**What sets Z_max(7)** (`loops_M7.out`, `loops_compare57.out`; κ = 0.3).
- The top harmonic sets it more strongly still: the μ = ±7 block of P and Φ alone gives a Z_max 0.16 % above the full
  one (0.40 % at M = 5, 1.9 % at M = 3). The forecast's block, with the t = 0 coefficients, is 0.04 % above the
  sampled one.
- Without Φ ← Φ the P and Φ rows give a Z_max 14.6 % above the full one (20.1 % at M = 5).
- Without the C rows the Z_max is 0.07 % above the full one (0.17 % at M = 5).
- The shares of the Perron root are 0.466 (P ← Φ), 0.465 (Φ ← P at |μ| = 7) and 0.068 (Φ ← Φ at |μ| = 7; 0.090 at
  M = 5). In the block model the Φ ← Φ term's share of 1/Z_max, f/(f + g/2), is 12.6 % (16.5 % at M = 5).
- The Φ ← P coefficient grows from 194.7 to 370.3, and the Φ ← Φ coefficient from 19.25 to 26.86.

**ln n₀(7) in B(1)'s architecture** (the estimate of §7, with x_Φ, ‖V⁻¹‖ and B7's margin at their M = 1 values and
μ₊ = 2.21797 at t = 0).
- At κ = 0.3 the working Z is 0.00062784 at B(1)'s fraction of Z_max, or 0.00061506 at B(1)'s sampled root. ln n₀(7)
  is then 867.1 or 884.5, against 492.8 or 501.0 at M = 5. Of the 867.1, 1/(2u*) is 833.6.
- No coverage of lemma S(7) is certified, so the working Z is not capped by limit (a), and no estimate with κ chosen
  anew is made. At M = 3 and 5 the certified coverage was 1.88 and 2.67 times the working Z.

**The growth with M** (`n0_growth.py`; `growth.out`). `n0_growth.py fit` now takes four runs. It adds a least-squares
a + bM^p (a and b by `la.lstsq` at each p, p by a scan and a golden-section search), the exponent of a + bM^p through
the last three points, and the local exponents ln(y₂/y₁)/ln(M₂/M₁). Its planted check (`growth_planted.out`) adds seven
cases, among them 60 + 15M^1.8 at M = 1, 3, 5, 7, whose least-squares p must be 1.8, and a least-squares fit through
three points, which must equal the three-point exponent. All twelve cases pass. The mutations
`col`, `pow`, `ratio` and the new `pcol`, which takes the M^p column as M² at every p, are each caught (exit 0); an
unknown name exits 2.

| M | ln n₀ (B(1)'s fraction of Z_max) | ln n₀ (B(1)'s sampled root) | 1/Z_max |
|---|---|---|---|
| 1 | 89.57 | 89.57 | 106.3 |
| 3 | 240.7 | 243.4 | 360.5 |
| 5 | 492.8 | 501.0 | 794.3 |
| 7 | 867.1 | 884.5 | 1439.4 |

| form | ln n₀ (fraction) | residuals |
|---|---|---|
| a + bM² | a = 85.52, b = 16.05 | −12.0, +10.8, +6.1, −4.8 (1.4 % of the largest value; two degrees of freedom) |
| a·M^p | a = 82.24, p = 1.140 | +0.085, −0.178, −0.044, +0.137 in the logarithm of ln n₀ |
| a + bM^p by least squares | p = 1.850, a = 69.76, b = 21.77 | −2.0, +4.9, −4.2, +1.3 (one degree of freedom) |
| a + bM^p through M = 3, 5, 7 | p = 1.975, a = 96.01, b = 16.54 | none (three parameters) |

The local exponents ln(y₂/y₁)/ln(M₂/M₁) are 0.900, 1.403 and 1.679. The column of the sampled root gives the same
picture: p = 1.856 by least squares and 1.980 through M = 3, 5, 7. So does 1/Z_max: 1.870 and 1.978.

**Reading.**
- A pure power law fails more clearly than with three points: its residuals reach 0.18 in the logarithm.
- a + bM² fits to 1.4 % with two degrees of freedom, but its residuals are not noise. Their signs, −, +, +, −, are
  those that a + bM^p with p below 2 leaves: on exact a + bM^1.85 data, a + bM² leaves −10.0, +5.9, +10.3, −6.1
  (`summary7.log`). They are also larger than the spread over the two working Z at M = 1 and 3 (0 and 2.6), though not
  at M = 5 and 7 (8.2 and 17.3).
- The least-squares a + bM^p has p = 1.85, and it still leaves residuals of alternating sign. One exponent does not
  fit all four points, because the local exponent keeps rising: 0.90, 1.40, 1.68. Through M = 3, 5 and 7 alone the
  exponent is 1.975. M = 1 is the outlier in kind: there the C loops and the Φ ← Φ term matter most (§7).
- The rise is the one §8 predicted from the block model. 1/Z_max ≈ (f + g/2)/a_κ, where the Φ ← Φ term f grows like
  M and the Φ ← P term g like M². f's share falls from 32.5 % at M = 1 to 22.7 %, 16.5 % and 12.6 %, so the exponent
  approaches 2 from below.
- So the M² conjecture survives as a *conjecture*, and four points support it more strongly than three. The exponent
  through the three largest M is 1.975 for ln n₀ and 1.978 for 1/Z_max, and every measure of it rose with M. Four
  points do not prove an asymptotic exponent. The estimate rests on three M = 1 terms, and the M = 7 point is not a
  certified zero.

**What this decides.** In the architecture of B(1), ln n₀(7) is near 870 to 885, against 492.8 at M = 5 and
89.57 at M = 1, and its growth is close to M². This confirms §7 and §8: the fixed-sector form of B5(1)
(notes/P7_scope.md §4.2) comes before a port of the chain to any M > 1.

**Found on the way** (reported, not fixed).
1. The control `drop` of §7 and §8 loses its power with M. §7 and §8 say that K2 catches it at M = 3 and 5, which holds
   because F_{±M} is large enough there. |F_M| falls by a factor of about 17 per step of 2 in M, so at M = 7 a missing
   top harmonic is below K2's bar (above, `drop_desk.out`). `drop2` still bites at M = 7: its K2 is 9.4 times the bar.
2. `n0_growth.py`'s `ratio` mutation set the last M to 4, which is "the last M less 1" only for M = 1, 3, 5. It now
   subtracts 1 from the last M, so it also applies to four runs.

**Reproduce** (in `solver/proof/`; `$OUT` is the raw folder `I364-mac/zmax7/`, `$OUT5` is `I364-mac/zmax5/`, `$OUT3` is
`I364-mac/zmax3/`):

```
python3 b5_system.py --M=7                                      # --mutate=cvt: exit 0 when caught
python3 b5_numeric.py zmax --M=1 --planted --kappas=0.2,0.25,0.3,0.35,0.4,0.5,0.6 --ref=$OUT3/zmax_M1.json --json=$OUT/zmax_M1.json
python3 b5_numeric.py zmax --M=7 --kappas=0.2,0.25,0.3,0.35,0.4,0.5,0.6 --ref=$OUT/zmax_M1.json --json=$OUT/zmax_M7.json   # ~5 min
python3 b5_numeric.py zmax --M=7 --kappas=0.2,0.25,0.3,0.35,0.4,0.5,0.6 --nr=12 --na=25 --json=$OUT/zmax_M7_fine.json    # ~10 min
python3 b5_numeric.py zmax --M=7 --kappas=0.3 --mutate=jac      # also trunc (exit 0) and drop (exit 3)
python3 b5_numeric.py zmax --M=7 --kappas=0.3 --mutate=drop2    # also --M=3 and --M=5: exit 0 when caught
python3 $OUT/drop_desk.py                                       # the drop control's effect on K2 at M = 3, 5, 7
python3 $OUT/loops.py 7 $OUT/loops_M7.json                      # the parts of L
python3 n0_growth.py planted                                    # exit 0; --mutate=col|pow|ratio|pcol: exit 0 when caught
python3 n0_growth.py fit $OUT/zmax_M1.json $OUT3/zmax_M3.json $OUT5/zmax_M5.json $OUT/zmax_M7.json --json=$OUT/growth.json
```

## 10. The fixed-sector form of B5(1) at M = 3 (#364)

Everything here is *numerical evidence* in double precision, or *conjecture*. Nothing is a bound. The lever is the one
of notes/P7_scope.md §4.2 and §4.4.4(a): B5(1) on a fixed sector |z| ≤ Z_b with the exact inner variational flow, the
jump at u* = Z_b, so κ₁ drops out. ln n₀ is then the competition of §4 with u* = Z_b, each term recomputed from the
inner solution along the lateral path (`n0_inner.py`, `n0_levers.py levers`).

### 10.1 The forecast, written before any M = 3 inner run (2026-12-22 03:10 UTC)

For each term of P7_scope.md §4.4.4(a): what it becomes at M = 3, and how it is obtained. Forecast ranges are my guess
from the M = 1 values of §4.4.3 and the coefficient ratios of §4 (Perron root 4.3, largest entry 5.8, |3 + 2s_μ| 3.5).

| term | at M = 1, Z_b = 0.0081 / 0.02 / 0.04 | at M = 3 | forecast at M = 3, Z_b = 0.0081 / 0.02 / 0.04 (range) |
|---|---|---|---|
| 1/(2u*) | 61.73 / 25.00 / 12.50 | computed (exact) | 61.73 / 25.00 / 12.50 |
| (1 − μ₊) ln u* | 3.52 / 2.86 / 2.35 (μ₊ = 1.7313) | computed, μ₊ of the 4 × 4 𝒢 at p̂ (2.23701 at t = 0, §4) | 5.96 / 4.84 / 3.98 |
| ln ‖V⁻¹‖ | 0.393 (1.481) | computed: eigenvectors of 𝒢 at z = 0, unit columns | 0.9 (0.4 to 1.8) |
| ln (x_Φ sum) | 5.11 / 5.22 / 5.18 (165.8 / 184.7 / 178.0 over 2 harmonics) | computed: Σ over the 4 harmonics of \|Z¹_Φ\|/u* | 6.0 / 6.1 / 6.2 (5.3 to 8.0): sum of ≈ 400 to 500, range 200 to 3000 |
| label distortion r(u*) | 0.054 / 0.116 / 0.190 | computed: 4 fast-type solutions along the Stokes line | 0.19 / 0.35 / 0.6 (0.10 to 0.35; 0.2 to 0.8; 0.3 to 1.5) |
| B7's margin | 12.69 at ‖R‖ = 0.649; with r(u*) in place of ‖R‖ the (a) column of §4.4.4 | held at M = 1: ‖ℓ̃‖, min\|J_D\|, J(X), h. ‖V‖ and ‖V⁻¹‖ of M = 3 and r(u*) enter | 12.4 / 12.8 / 13.3 (12 to 15) |
| B5(1)'s own condition, B8, lemma 6b₁'s discs | 4.3 to 6.3 (never binds); arc mode ≥ 14; discs to 0.04 | not available (held as at M = 1) | stated as a condition on Z_b only |
| f₁, certified x_Φ over the actual size | 487 (ln 6.19) at 0.0081 | held at M = 1 (no certified x_Φ at M = 3); its growth with M is a guess | column f = f₁ adds 6.19 |

**Forecast of ln n₀(3), lever (a), f = 1 and (f = f₁):**

| Z_b | forecast | range | M = 1 (§4.4.4) |
|---|---|---|---|
| 0.0081 | 86 (92) | 83 to 95 | 82.45 (88.64) |
| 0.02 | 50 (56) | 46 to 60 | 45.24 (51.43) |
| 0.04 | 37 (43) | 33 to 55 | 32.28 (38.47) |

**Forecast of the verdict.** The growth stays in the terms that scale with M, which are logarithms (μ₊, ‖V⁻¹‖, x_Φ, r)
and r(u*) through B7's 1/(1 − r). The term that gave M² in B(1)'s architecture, 1/(2u*), is now the free choice Z_b. So
at Z_b = 0.04 I expect ln n₀(3)/ln n₀(1) near 1.15 (1.05 to 1.6) against 2.68: the growth **shrinks**, and it does not
disappear. The risk is r(u*) near 1 at Z_b = 0.04, which would make the degree test fail and cap Z_b below it.

**The inner solution's reach at M = 3.** At M = 1 the branch point z* = 0.1034 e^{2.120i} sets the limit (x_Φ triples at
u* = 0.09, 0.027 from z*). Forecast: z*(3) at \|z*\| ≈ 0.10 (0.07 to 0.13); the path to u* = 0.04 is clear.

**What is held at M = 1 and how much it could move the answer.**
- ‖ℓ̃‖, min\|J_D\| on ∂X, J(X) and the box h: B7's margin. They are those of Theorem A(1), whose M = 3 versions need
  Lemma P(3). Each factor 10 in the margin moves ln n₀ by 2.3.
- f₁ = 487: the certified overestimate of x_Φ. At M = 3 the loops through the fast row are stronger, so f₁ is likely
  larger. The f = f₁ column moves by ln(f₁(3)/487).
- B5(1)'s own condition, B8 in arc mode (n₀ ≥ e^{14}, and e^{45} for (H8)(ii) in the light-cone gauge) and lemma 6b₁'s
  discs: stated as conditions, not added.

### 10.2 The M = 5 forecast, written after the M = 3 runs and before any M = 5 run (2026-12-22 03:36 UTC)

Measured at M = 3 first (10.4 below holds the tables): r(u*) = 0.578, 0.750, 0.923, 0.970 at u* = 0.0081, 0.0101, 0.012,
0.0125, so r reaches 1 at u* ≈ 0.0128; x_Φ at the end of the path stays near 500 up to u* = 0.02 and then explodes
(2.6×10⁴ at 0.03); `n0_branch.py` puts the branch point at 0.086 e^{2.18i}. The explosion fits a growth of the
harmonic-M fast mode along the arc: its amplitude e^{−cos θ/(2ρ) − Mωθ} changes by e^{−(1 − cos α)/(2ρ) + Mωα} from θ =
α = π/2 + κ to 0, which is 1 at ρ_S = (1 − cos α)/(2Mωα) = 0.1166, 0.0297, 0.0181 at M = 1, 3, 5.

| quantity at M = 5 | forecast | how |
|---|---|---|
| r(0.0081) | 1.6 (1.1 to 3.0) | M = 3's 0.578 times the growth of the coefficient that sets Z_max, 2.2, with a range to 5 |
| u* where r = 1 | 0.0045 (0.0030 to 0.0060) | r grows about linearly in u* (M = 3: 0.578 to 0.970 over 0.0081 to 0.0125) |
| Stokes limit ρ_S | 0.0181 (the formula; it fixed 0.0297 at M = 3 to 1 %) | above |
| z* | 0.075 e^{2.2i} (\|z*\| 0.05 to 0.09) | 0.1034 at M = 1, 0.086 at M = 3 |
| ln n₀(5), lever (a), f = 1, reading r | 135 (115 to 170), at u* ≈ 0.0045 | 1/(2u*) = 111 plus M = 3's other terms |
| ln n₀(5), lever (a), f = 1, reading inv | 58 (50 to 70), at u* ≈ 0.017 | 1/(2u*) = 29 plus M = 3's other terms, x_Φ near its explosion |

The two readings are those of 10.6. Forecast of the trend: ln n₀(M) of the fixed-sector form at the best Z_b grows like
1/(2u*_max(M)) with u*_max ∝ 1/M (reading inv) or ∝ 1/M^1.5 or faster (reading r), so it does not stop growing with M.

### 10.3 What was computed, and its checks

`n0_inner.py --M=3` is the M = 1 script of #366 with the harmonic count as a parameter (`b5_numeric.py --M=` sets
`b5_system.set_M`, and the centre is the one of §1). At M > 1 four things change.
- The 2 × 2 solves of the model are plain Gaussian elimination.
- The O(1/n) start data, P^{(1)} = (φ₁/2) z, Φ^{(1)} = φ₁ z and C^{(1)}(0) = −[F²], with the actual profile, come from
  `solver/inner_pert/first_order_jet.py`, as the cross-check of `b5_data.py` does at M = 1.
- The transport generator 𝒢 = [F² ·] − (3/2 + s) at z = 0 is diagonalized by mpmath. V has unit-length columns and the
  norms are the maximum row sums, as in `b5_label.py`.
- The label distortion r(u*) = ‖R̃(u*)‖ follows all M + 1 fast-type solutions, from z_s = 10⁻⁴.

The default output at M = 1 is the same bit for bit as before (below). One M = 3 point takes 85 to 97 s, one M = 1 point
33 s. Z² is 13 times dearer than Z¹ at M = 1 (452 s against 35 s at u* = 0.0081). The checks of `n0_inner.py check`, at
both M, in the bars set at M = 1 (`n0_inner_check_M1.log`, `n0_inner_check_M3.log`):

| check | bar | M = 1 | M = 3 |
|---|---|---|---|
| (1) Y_in by the path against the formal series at z = 0.004 and 0.0081 | 10⁻⁹ | 1.2×10⁻¹⁴, 4.5×10⁻¹⁵ | 8.9×10⁻¹⁵, 1.1×10⁻¹⁴ |
| (2) Z¹ at u* = 0.0081 against n (Y_out − Y_in) of the exact model at n = 10⁸ | 10⁻³ | 1.06×10⁻⁵ | 1.11×10⁻⁵ |
| (4) Y_in on the real axis, integrated back from 0.02, against the series at z = 0.006 and 0.008 | 10⁻⁸ | 2.4×10⁻¹⁴, 2.9×10⁻¹⁴ | 3.8×10⁻¹⁴, 4.9×10⁻¹⁴ |
| (3) r(0.0081) against `b5_label_check.log`'s 0.0541 | 15 % | 0.0541, relative 0.000 | not available: the log is M = 1's |
| (3) at M = 3: r from z_s = 10⁻⁴ against r from z_s = 3×10⁻⁴ | 5 % | | 0.5781 and 0.5591, relative 0.033 |
| (3b) μ₊ of the transport generator against `b5_numeric.t0_closed` (`np.linalg.eigvals` of its own t = 0 matrix) | 10⁻⁹ | | 2.237009 and 2.237009, 4.4×10⁻¹⁶ |

No bar set at M = 1 failed at M = 3. Check (3) has no M = 3 reference, so the two rows above replace it. They are
weaker: a start error would show in the first, an error in 𝒢 in the second, and an error in the integration of the
linearized system would show in neither. That integration is the code that matched `b5_label_check.log` at M = 1. The
3.3 % in the first is the part of r that z_s = 10⁻⁴ leaves out. The control `--mutate=sign` fails check (2) at M = 3,
with relative 0.254 and x_Φ = 281.6 against the exact model's 174.6, and `check` exits 1
(`n0_inner_check_M3_mut_sign.log`).

**Bit for bit at M = 1.** `n0_inner.py --ustar=0.0081,0.02,0.04 --z2 --out=…` before and after the edit, on this
machine: the two JSON files are identical byte for byte once the timing fields are removed (`cmp`, exit 0), and so are
the logs (steps included) and `check`'s log. The final code against the original on `--ustar=0.0081,0.0528` without Z²
again gives identical JSON and logs (`m1_identity/`). `jq 'del(.rows[].sec)'` removes the timings.

The independent facts the M = 3 run rests on are the closed-form coefficients of `b5_numeric.py zmax`'s check K2 (§7),
the model's own checks (`b5_system.py --M=3`, §8), and 𝒢's μ₊ above. The first-order data are from a jet recursion that
shares no code with `b5_system.py`.

### 10.4 The inner solution at M = 3

`n0_inner.py --M=3`, raw output in `I364-sprite/` (`inner_M3_u*.json`). x_Φ(μ) = |Z¹_{Φ,μ}(u*)|/u* and the sum is over
the four harmonics, the counterpart of the chain's x_Φ sum (the M = 1 sums are 166.1, 185.0 and 178.3 at u* = 0.0081,
0.02, 0.04). "Sup" is the largest of |Z¹_Φ|/|z| over the path. μ₊ = 2.237009, ‖V‖ = 1.3991, ‖V⁻¹‖ = 1.6602 (1.243, 1.481
at M = 1).

| u* | x_Phi per harmonic (mu = -3, -1, 1, 3) | sum | sup on path | r(u*) |
|---|---|---|---|---|
| 0.0081 | 90.53, 173.4, 174.6, 92.3 | 530.8 | 369.2 | 0.5781 |
| 0.0101 | 76.31, 174.2, 175.5, 77.88 | 503.9 | 448.8 | 0.7499 |
| 0.0111 | 70.16, 174.5, 175.7, 71.63 | 491.9 | 496.9 | 0.8399 |
| 0.012 | 65.11, 174.6, 175.7, 66.5 | 481.9 | 545.9 | 0.9230 |
| 0.0125 | 62.49, 174.6, 175.7, 63.84 | 476.6 | 575.8 | 0.9700 |
| 0.02 | 33.49, 170.5, 171.5, 36.46 | 412 | 1416 | 1.7491 |
| 0.025 | 517, 140, 155.2, 27.74 | 840 | 2816 | 2.3352 |
| 0.0275 | 3758, 895.5, 104.9, 24.25 | 4783 | 4023 | 2.6439 |
| 0.03 | 2.058e+04, 4547, 474.2, 20.35 | 2.562e+04 | 2.058e+04 | 2.9614 |
| 0.035 | 3.133e+05, 6.649e+04, 6849, 488.9 | 3.871e+05 | 3.133e+05 | 3.6181 |
| 0.04 | 2.519e+06, 5.316e+05, 5.291e+04, 3706 | 3.108e+06 | 2.519e+06 | 4.2949 |

- r(u*) rises about linearly: 0.578 at 0.0081, 0.970 at 0.0125, 1.749 at 0.02. It is 0.0541, 0.0789 and 0.1159 at M = 1,
  so 10.7, 12.3 and 15.1 times as large. It reaches 1 at u* = 0.0128 (a linear interpolation between the rows 0.0125 and
  0.02).
- x_Φ at the end of the path stays near 500 up to u* = 0.0125, as at M = 1 (166 to 185 over 0.0081 to 0.04), and then
  grows by a factor 2 to 15 per row: 2.6×10⁴ at 0.03 and 3.1×10⁶ at 0.04. Its largest part is the μ = −3 harmonic.
- The ±1 harmonics have x_Φ ≈ 175 each at M = 3, against 83 at M = 1.
- r(u*)/u* is smooth in u*. Below 0.006, where Y_in is the formal series, `n0_inner.py rscan` gives r/u* = 56.6, 60.9,
  65.1, 68.2 at u* = 0.001, 0.002, 0.004, 0.006 at M = 3, and 71.4 at 0.0081 from the table, so there is no jump where
  Y_in changes from the series to the backward integration. At M = 1 it is 6.7 to 7.1, and at M = 5 175, 201, 245, 293
  (`n0_inner_rscan.log`). The slope at small u* is 8 to 10 times M = 1's at M = 3, and 3 to 4 times M = 3's at M = 5.

### 10.5 How far the inner solution can be followed at M = 3

Three limits, from the nearest to the farthest.

**The label distortion.** r(u*) = 1 at u* ≈ 0.0128. The chain's B7 needs 1 − ‖R‖ > 0, and the stand-in of §4.4.4 is ‖R‖
= r. Past 0.0128 the M = 1 convention gives no crossing at all (`levers_M3_r.log`, "inf"). With ‖R‖ = ‖V‖‖V⁻¹‖r, the
strict reading of lemma L's ε_L, there is none at any row, since 2.32 r > 1 already at u* = 0.0081
(`levers_M3_strict.log`).

**The Stokes geometry of the path.** Along the arc |z| = ρ from arg z = α = π/2 + κ down to 0 the fast mode of harmonic
μ has amplitude e^{−cos θ/(2ρ)} z^{iμω}, which changes by exp(−(1 − cos α)/(2ρ) + |μ|ωα) over the arc. It decays only
for ρ below ρ_S = (1 − cos α)/(2Mωα): 0.1166, 0.0297 and 0.0181 at M = 1, 3 and 5, so about 1/M. Above ρ_S the
first-order correction carries that growing mode (table above: x_{Φ,−3} rises from 33 to 2.1×10⁴ between u* = 0.02 and
0.03). A direct test of the exponent: the growth of x_{Φ,−M} between consecutive u* ≥ 0.8ρ_S equals c(1/u₁ − 1/u₂), c =
(1 − cos α)/2, to a ratio of 0.84 to 0.90 at M = 3 (`n0_branch.py stokes`, `n0_branch_stokes_M3.log`; the missing 10 to
16 % is probably the power of ρ that the exponent leaves out). The control `--mutate=cossign`, with (1 + cos α)/2, gives
ratios 1.55 to 1.64 and fails the 25 % bar (exit 0, `…_mut_cossign.log`). The best α for this limit is 2.33, and it
lifts ρ_S by 5 % only.

**The branch point of Y_in.** `n0_branch.py` compares the value at (ρ, θ_t) reached by the ray at α and then the arc
with the one reached by the ray at θ_t: they differ by order 1 only if the sector between them holds a branch point. It
finds z* = 0.1034 e^{2.1198i} at M = 1 (the value 0.1034 e^{2.120i} of A_certify.md §12, within 0.1 %: the planted
check; the control `--mutate=thetaA` puts the ray past z*, finds nothing and exits 0), and **z*(3) = 0.0860
e^{2.1825i}**, **z*(5) = 0.0843 e^{2.2307i}** (to the 2⁻¹⁴ bisection of d ≷ 10⁻⁴). Y_in is bounded on the whole arc at
|z| = 0.04 and 0.07 at M = 3 (largest |P|, |Φ|, |C| over the arc, from 0.1 rad below its start: 3.7, 5.5, 1.11 at |z| = 0.04 and 4.3, 14.9, 1.16 at |z| = 0.07; `n0_branch_arc_M3_rho*.log`). So the profile's singularity is not what stops M = 3. Its
path passes at 0.027 from z* when |z| = 0.086 (as at M = 1 when |z| = 0.09, where x_Φ tripled). The two limits above
come first.

### 10.6 ln n₀(3) with lever (a) beside M = 1's

`n0_levers.py levers --M=3 --inner=… --inner1=inner_M1_withV.json --terms`, with the M = 1 rows rerun by the same code
(z₀ = 2×10⁻³, the default; the stored I366 rows have z₀ = 10⁻³ and differ in x_Φ by 0.2 to 0.6 %, 10.10. The table of
P7_scope.md §4.4.4 is reproduced to its digits, 32.28 and 38.47 at 0.04). Terms as in §4.4.4: ln n₀ = 1/(2u*) + (1 − μ₊)
ln u* + ln ‖V⁻¹‖ + ln(x_Φ sum) + (B7's margin), the margin by `b7_ift.py`'s degree test with the M = 1 values of ‖ℓ̃‖,
J_D and J(X), h = 10⁻⁹, and ‖V‖, ‖V⁻¹‖, ε_L and ‖R‖ of the row. Column f = 1 is x_Φ as computed, column f = f₁
multiplies it by f₁ = 486 (the M = 1 overestimate of the certified x_Φ, ln f₁ = 6.19, held). The x_Φ sum is over all M +
1 harmonics. Two readings of the factor 1/(1 − ‖R‖) of B7's degree test:
- **r**, the one of §4.4.4: ‖R‖ = r (the stand-in at M = 1).
- **inv**: the factor is the actual ‖(I + R)⁻¹‖_∞ of R = V R̃ V⁻¹, from the 4 × 4 matrix R̃ of the run. At M = 1 it
  makes no difference (‖(I + R)⁻¹‖ < 1 on every row, so 32.07 for 32.28). At M = 3 it matters, since r > 1 does not make
  I + R singular. It is a sensitivity of the estimate and not what lemma L proves.

| M, reading | Z_b | 1/(2u*) | (1 − μ₊) ln u* | ln‖V⁻¹‖ | ln x_Φ sum | r (R used) | B7's margin | ln n₀, f = 1 | f = f₁ |
|---|---|---|---|---|---|---|---|---|---|
| M = 1, r | 0.0081 | 61.73 | 3.52 | 0.39 | 5.11 | 0.054 | 11.70 | 82.45 | 88.64 |
| M = 1, r | 0.0125 | 40.00 | 3.20 | 0.39 | 5.16 | 0.079 | 11.72 | 60.49 | 66.68 |
| M = 1, r | 0.03 | 16.67 | 2.56 | 0.39 | 5.23 | 0.156 | 11.81 | 36.67 | 42.86 |
| M = 1, r | 0.04 | 12.50 | 2.35 | 0.39 | 5.18 | 0.190 | 11.85 | 32.28 | 38.47 |
| M = 3, r | 0.0081 | 61.73 | 5.96 | 0.51 | 6.27 | 0.578 | 12.74 | 87.21 | 93.40 |
| M = 3, r | 0.0101 | 49.51 | 5.68 | 0.51 | 6.22 | 0.750 | 13.26 | 75.18 | 81.37 |
| M = 3, r | 0.0125 | 40.00 | 5.42 | 0.51 | 6.17 | 0.970 | 15.38 | 67.48 | 73.67 |
| M = 3, r | 0.02 | 25.00 | 4.84 | 0.51 | 6.02 | 1.749 | none (r ≥ 1) | none (r ≥ 1) | none (r ≥ 1) |
| M = 3, r | 0.04 | 12.50 | 3.98 | 0.51 | 14.95 | 4.295 | none (r ≥ 1) | none (r ≥ 1) | none (r ≥ 1) |
| M = 3, inv | 0.0081 | 61.73 | 5.96 | 0.51 | 6.27 | 0.174 | 12.07 | 86.53 | 92.72 |
| M = 3, inv | 0.0125 | 40.00 | 5.42 | 0.51 | 6.17 | 0.254 | 12.17 | 64.26 | 70.45 |
| M = 3, inv | 0.02 | 25.00 | 4.84 | 0.51 | 6.02 | 0.338 | 12.29 | 48.66 | 54.85 |
| M = 3, inv | 0.025 | 20.00 | 4.56 | 0.51 | 6.73 | 0.388 | 12.37 | 44.17 | 50.36 |
| M = 3, inv | 0.0275 | 18.18 | 4.45 | 0.51 | 8.47 | 0.421 | 12.42 | 44.03 | 50.22 |
| M = 3, inv | 0.03 | 16.67 | 4.34 | 0.51 | 10.15 | 0.444 | 12.46 | 44.13 | 50.32 |
| M = 3, inv | 0.04 | 12.50 | 3.98 | 0.51 | 14.95 | 0.467 | 12.51 | 44.44 | 50.63 |
| M = 5, r | 0.003 | 166.67 | 7.07 | 0.52 | 6.59 | 0.667 | 13.00 | 193.85 | 200.04 |
| M = 5, r | 0.004 | 125.00 | 6.71 | 0.52 | 6.53 | 0.978 | 15.74 | 154.50 | 160.69 |
| M = 5, r | 0.0081 | 61.73 | 5.86 | 0.52 | 6.32 | 2.853 | none (r ≥ 1) | none (r ≥ 1) | none (r ≥ 1) |
| M = 5, inv | 0.0081 | 61.73 | 5.86 | 0.52 | 6.32 | 0.163 | 12.08 | 86.51 | 92.70 |
| M = 5, inv | 0.0125 | 40.00 | 5.33 | 0.52 | 6.16 | 0.268 | 12.22 | 64.23 | 70.42 |
| M = 5, inv | 0.015 | 33.33 | 5.11 | 0.52 | 6.43 | 0.312 | 12.28 | 57.67 | 63.86 |
| M = 5, inv | 0.0165 | 30.30 | 4.99 | 0.52 | 8.80 | 0.306 | 12.27 | 56.88 | 63.07 |
| M = 5, inv | 0.0181 | 27.62 | 4.88 | 0.52 | 11.75 | 0.285 | 12.24 | 57.01 | 63.20 |
| M = 5, inv | 0.02 | 25.00 | 4.76 | 0.52 | 14.71 | 0.276 | 12.23 | 57.21 | 63.40 |

In the column r, the last number of each row is the r(u*) of the run; for "inv" it is the R with 1/(1 − R) = ‖(I + R)⁻¹‖
that the reading uses. An x_Φ of 10⁴ or more, in the rows at and past ρ_S, is in the ln x_Φ column.

The best row of each reading, from the rows run (11 rows, u* = 0.0081 to 0.04):

| | lever (a), f = 1 | f = f₁ | at Z_b | what sets it |
|---|---|---|---|---|
| M = 1, reading r | 32.28 | 38.47 | 0.04 (lemma 6b₁'s discs) | 25.73 at 0.09 beyond the discs |
| M = 1, reading inv | 32.07 | 38.26 | 0.04 | |
| M = 3, reading r | 67.48 | 73.67 | 0.0125 | r = 0.97 against the cap r = 1 at 0.0128 |
| M = 3, reading inv | 44.03 | 50.22 | 0.0275 | x_Φ at ρ_S = 0.0297: flat from 0.025 to 0.04 (44.0 to 44.4) |

B5(1)'s own condition, ln(10 sup\|Z²_Φ\|/sup\|Z¹_Φ\|) from the Z² of `n0_inner.py --z2`, is 6.61 at u* = 0.0081 and 6.17
at 0.0125 at M = 3 (6.30 at M = 1 for u* = 0.0081 and 4.79 at 0.04), so it does not bind. Lever (b), the second order,
gains nothing: the zero's shift binds, as at M = 1 (the (a)+(c)+(b) column is 81.14 against 80.76 of (a)+(c) at 0.0081,
and 61.41 against 60.44 at 0.0125). Lever (c), the larger box, was not run at M = 3: its first step needs ‖ℓ̃‖ and J_D
of Theorem A(3).

### 10.7 The answer for M = 3

In B(1)'s architecture ln n₀ goes from 89.57 at M = 1 to 240.7 at M = 3 (§8): a factor 2.69 (2.68 on the certified
89.75). With lever (a) the factor is
- **2.09** in reading r (67.5 against 32.3, each at its best Z_b of the rows),
- **1.37** in reading inv (44.0 against 32.1).

So the growth **shrinks and does not disappear**. What the lever cures is the term that gave M² in B(1)'s architecture,
1/(2u*) with u* = Z cos κ tied to Z_max(M): in the chain it is 208.8 of 240.7 at M = 3, and here it is 18 to 40 of the
44 to 67. What it does not cure is the reach of the sector, which now has two M-dependent caps, 0.0128 (r = 1) and 0.030
(ρ_S) at M = 3, against none below 0.04 at M = 1. The r cap shrinks faster with M than ρ_S does (10.8).

**Held fixed, and what it could change.**
- B7's ‖ℓ̃‖, J_D, J(X) and the box h = 10⁻⁹ (the margin is 11.7 to 15.4 of the totals). Theorem A(3)'s certified box has
  half-widths 10⁻¹⁰ and 4×10⁻¹⁶ (§1), so an X(3) of that size would lower min_∂X \|J_D\| and could add up to
  ln(10⁻⁹/4×10⁻¹⁶) = 14.7 in the inner directions (*conjecture*; X(3) is a new choice). Each e-fold of the margin is one
  in ln n₀.
- f₁ = 486. Column f₁ moves by ln(f₁(3)/486). A factor 10 is 2.3. At M = 3 the loops through the fast row are stronger,
  so f₁(3) is more likely above 486 than below.
- B8, (H8) and lemma LC at M = 3. At M = 1 they need ln n₀ ≥ 45 (§4.4.7). Their M = 3 thresholds are unknown. If they
  need more than 44, they bind in reading inv.
- The path (ray at α = π/2 + 0.3, then the arc), the profile's start z₀ = 2×10⁻³ (z₀ = 10⁻³ moves the x_Φ sum by 0.4 %
  at M = 3 and r not at all, 10.10), the sum over harmonics for x_Φ, the stand-in for ‖R‖.
- Lemma 6b₁(3)'s discs reach 0.04 as at M = 1 (A_lemmas_M.md §3.3). No M = 3 lemma was rerun.

**The forecast of 10.1, scored.**

| term | forecast | measured | |
|---|---|---|---|
| μ₊ | 2.23701 | 2.237009 | OK |
| ln ‖V⁻¹‖ | 0.9 (0.4 to 1.8) | 0.507 | OK |
| x_Φ sum at 0.0081 | 400 to 500 (200 to 3000) | 531 | OK, 6 % above the central range |
| r at 0.0081 / 0.02 / 0.04 | 0.19 (0.10 to 0.35) / 0.35 (0.2 to 0.8) / 0.6 (0.3 to 1.5) | 0.578 / 1.749 / 4.29 | **miss**, above the range by 1.7, 2.2 and 2.9 times |
| B7's margin at 0.0081 | 12.4 (12 to 15) | 12.74 | OK |
| ln n₀(3) at 0.0081 (f = 1) | 86 (83 to 95) | 87.21 | OK |
| ln n₀(3) at 0.02 and 0.04 | 50 and 37 | no crossing: r > 1 | **miss** |
| \|z*\| | 0.10 (0.07 to 0.13) | 0.086 | OK |
| verdict | shrinks, ratio 1.15 at 0.04, "the risk is r near 1" | shrinks, ratio 2.09 or 1.37 at the best Z_b; the risk happened | partly |

The miss is in r: it grows 10.7 times from M = 1 to 3 at u* = 0.0081, where the coefficients of §4 grew 3.5 to 5.8 and
Z_max fell by 3.39 (§7). I did not find where the extra factor comes from.

### 10.8 M = 5 (step 5) and the trend

The same method at Theorem A(5)'s centre (`data/A_M2_chart_M5.json`). The forecast of 10.2 was written before the M = 5
runs, and the M = 3 results (10.4) before it. Every value that has a range is inside it:

| quantity at M = 5 | forecast | measured |
|---|---|---|
| r(0.0081) | 1.6 (1.1 to 3.0) | 2.854 |
| u* where r = 1 | 0.0045 (0.0030 to 0.0060) | 0.0041 (r = 0.978 at 0.004) |
| ρ_S | 0.0181 | x_{Φ,−5} grows from 6.7 (0.0125) to 179 (0.015), 5110 (0.0165), 1.0×10⁵ (0.0181), 1.9×10⁶ (0.02) and 4.7×10⁷ (0.0225); the exponent test of 10.5 gives ratios 0.85 to 0.89 (`n0_branch_stokes_M5.log`), and its control fails |
| \|z*\| | 0.075 (0.05 to 0.09) | 0.0843 e^{2.2307i} |
| ln n₀(5), reading r | 135 (115 to 170) | 154.5 at u* = 0.004 |
| ln n₀(5), reading inv | 58 (50 to 70) | 56.9 at u* = 0.0165 |

The checks of `n0_inner.py check --M=5` pass in the bars of M = 1 (`n0_inner_check_M5.log`): (1) 7.0×10⁻¹⁵ and
1.4×10⁻¹⁴, (2) 1.11×10⁻⁵, (4) 4.2×10⁻¹⁴ and 5.1×10⁻¹⁴, (3b) μ₊ = 2.216231 against `t0_closed`'s to 1.8×10⁻¹⁵. Check (3),
z_s = 10⁻⁴ against 3×10⁻⁴, gives relative 0.047 against its bar of 0.05: it passes with 6 % to spare, since r(0.0081) =
2.85 is large. `--mutate=sign` fails check (2) and `check` exits 1 (`…_mut_sign.log`). μ₊ = 2.216231, ‖V‖ = 1.4177,
‖V⁻¹‖ = 1.6846.

| u* | x_Phi per harmonic (mu = -5, -3, -1, 1, 3, 5) | sum | sup on path | r(u*) |
|---|---|---|---|---|
| 0.003 | 62.88, 137.5, 160.8, 162.2, 139.8, 67.06 | 730.2 | 226.3 | 0.6673 |
| 0.0035 | 56.4, 131.8, 161.3, 162.8, 134, 60.3 | 706.6 | 236.6 | 0.8169 |
| 0.004 | 50.54, 126.4, 161.8, 163.3, 128.5, 54.17 | 684.7 | 247.5 | 0.9784 |
| 0.0081 | 19.44, 89.06, 165.6, 166.8, 90.75, 21.68 | 553.3 | 444.7 | 2.8535 |
| 0.01 | 12.03, 75.79, 166.7, 167.9, 77.3, 13.9 | 513.6 | 672.4 | 4.1419 |
| 0.0125 | 6.652, 61.54, 167.4, 168.6, 62.83, 8.073 | 475.1 | 1284 | 6.3548 |
| 0.015 | 179.1, 41.71, 171.7, 168.6, 51.4, 6.095 | 618.6 | 2755 | 9.2609 |
| 0.0165 | 5110, 1123, 149.5, 176.1, 45.96, 6.031 | 6611 | 5110 | 11.3868 |
| 0.0181 | 1.009e+05, 2.286e+04, 2418, 133.5, 58.3, 7.43 | 1.263e+05 | 1.009e+05 | 14.0047 |
| 0.02 | 1.947e+06, 4.431e+05, 4.925e+04, 4283, 318.6, 28.49 | 2.444e+06 | 1.947e+06 | 17.6208 |
| 0.0225 | 4.708e+07, 1.078e+07, 1.191e+06, 1.035e+05, 7798, 521.2 | 5.916e+07 | 4.708e+07 | 23.2904 |

| | M = 1 | M = 3 | M = 5 | the M = 1 → 3 and 3 → 5 exponents ln(y₂/y₁)/ln(M₂/M₁) |
|---|---|---|---|---|
| \|z*\| | 0.1034 | 0.0860 | 0.0843 | |
| ρ_S (the formula) | 0.1166 | 0.0297 | 0.0181 | |
| u* where r = 1 | > 0.09 (r = 0.364 there) | 0.0128 | 0.0041 | |
| lever (a), reading r, f = 1 / f₁ | 32.28 / 38.47 (0.04) | 67.48 / 73.67 (0.0125) | 154.50 / 160.69 (0.004) | 0.67, 1.62 |
| lever (a), reading inv, f = 1 / f₁ | 32.07 / 38.26 (0.04) | 44.03 / 50.22 (0.0275) | 56.88 / 63.07 (0.0165) | 0.29, 0.50 |
| B(1)'s architecture (§7, §8), fraction of Z_max | 89.57 | 240.7 | 492.8 | 0.90, 1.40 |

The M = 1 row is at Z_b = 0.04, the radius of lemma 6b₁'s discs. At 0.09, beyond them, it is 25.73. Three points fix two
parameters loosely, and the M = 1 point sits on a chosen radius, not a limit of the method. What the rows show:
- In reading r the growth is the one of B(1)'s architecture, delayed. The cap on Z_b falls like 1/M² or faster (0.0128
  to 0.0041 over M = 3 to 5, a factor 3.1), so 1/(2u*) ≈ 40 to 125 carries the growth, and the exponent rises (0.67,
  1.62), as B(1)'s did (0.90, 1.40). *Conjecture*: it tends to 2.
- In reading inv the cap is the Stokes limit, which falls like 1/M, and the exponent is 0.29 and 0.50. The growth is
  about linear in M over the three points: +12 and +13 for each step of 2. *Conjecture*, from three points.
- Either way ln n₀ of the fixed-sector form is 3 to 9 times below B(1)'s architecture at M = 5 (154.5 or 56.9 against
  492.8).

### 10.9 What would have to be true for a port to M = 3 to be worth writing

The estimate is for lever (a) alone. B7's margin, B8 and f₁ are held at M = 1 (10.7). The best of it is ln n₀(3) ≈ 44
(reading inv) to 67 (reading r), against B(1)'s certified 89.75 and M = 1's 32 to 38 with the lever. Both are far above
ln(D − 2) = 10.8 (D = 5×10⁴), so no port brings the threshold into the range of the computed solutions (§4.4.5). What a
port to M = 3 would give is Theorem B(3) with an explicit n₀(3) of about e^{44} to e^{74}, which is less than B(1)'s
e^{89.75}, if the following hold.
1. **B5(1) on the fixed sector with the exact flow is proved at M = 3 up to u* ≈ 0.025 to 0.03**, with the label step
   bounded by the actual propagator of the linearized flow and not by 1 − ‖R‖. With ‖R‖ = r the sector ends at 0.0128
   and ln n₀(3) is 67 or more. With the strict ‖R‖ = ‖V‖‖V⁻¹‖r no sector works, since the factor is 1.34 at the
   certified radius. Lemma L's Grönwall bound ε_L, which exceeds r (0.353 against 0.054 at M = 1), makes it worse still.
2. **B7(3)'s margin is not far above M = 1's.** It is 11.7 to 15.4 of the total at the radii above. Theorem A(3)'s
   certified box is 10⁻¹⁰ and 4×10⁻¹⁶ wide, against 10⁻⁹ at M = 1. So X(3) must be a box of 10⁻⁹ in every direction,
   which needs Lemma P(3) on a larger complex box, or the margin may grow by up to 14.7. This is the largest term not
   computed.
3. **B8(3), (H8) and Lemma LC(3) hold from ln n ≈ 45 or lower.** At M = 1 they need 45 in the light-cone gauge (§4.4.7).
   At M = 3 their constants are unknown. In reading inv they would bind.
4. **f₁(3) is not much above 486.** A factor 10 on f₁ is 2.3.
5. **The discs cover the sector up to the Stokes limit 0.030.** Lemma 6b₁(3)'s annulus reaches 0.04 (A_lemmas_M.md
   §3.3); it was not rerun here.

The cheapest next step is not the port but the one item of the list that sets the margin: Lemma P(3) in double precision
(J_D(3), ‖ℓ̃‖(3), the box X(3)), which §4 listed among the four things a real forecast needs and which this task did not
do. At M = 5 the estimate is 57 to 155, and the caps are 0.0165 (Stokes) and 0.0041 (r). By then the conditions of the
list are harder, and the growth with M, though smaller than in B(1)'s architecture, has not stopped.

### 10.10 Found on the way (reported, not fixed)

1. `n0_inner.py`'s default start is z₀ = 2×10⁻³, but the stored M = 1 rows of #366 (`I366-mac/inner_numeric.json`, and
   P7_scope.md §4.4.3's table) have z₀ = 10⁻³: `--z0=1e-3` gives their x_Φ (165.76) to all digits, the default 166.07.
   The lever table of §4.4.4 follows to its digits either way. At M = 3 the same change moves the x_Φ sum by 0.4 %
   (530.8 to 528.5 at u* = 0.0081, 476.6 to 475.0 at 0.0125) and r not at all (`inner_M3_z0_1e-3.json`).
2. P7_scope.md §4.4.4 says r(u*) "stands in for both ‖R‖ and ε_L". B_chain.md's ‖R‖ is ‖V‖‖V⁻¹‖ε_L. At M = 1 the
   difference is a factor 1.84 and the table is not sensitive to it. At M = 3 it decides whether any sector works
   (10.5).
3. `n0_levers.py levers` printed a 0.00 in its B5own column for rows without Z²; it now prints "-" (no M = 1 row is
   affected). Its mutation `lever_ustar` did not bite at M > 1 until the control's rows were mutated too.
4. The exit codes of the controls differ by script, as before: `n0_inner.py` and `n0_levers.py` exit 1 when a mutated
   check fails (caught), `n0_branch.py` exits 0 when it is caught and 3 when not (the convention of
   `b5_numeric.py zmax`).

### 10.11 Reproduce

In `solver/proof/`, with `$OUT` the raw folder `I364-sprite/` (raw-data repository, written by this task and not yet
pushed):

```
python3 n0_inner.py check                                        # M = 1 (exit 0); --mutate=sign: exit 1
python3 n0_inner.py check --M=3                                  # also --M=5; ~5 and ~11 min; --mutate=sign: exit 1
python3 n0_inner.py rscan --M=3                                  # r(u*)/u* below 0.006, seconds
python3 n0_inner.py --M=3 --ustar=0.0125 --out=$OUT/inner_M3_u0.0125.json   # ~90 s each; --M=5 ~200 s; --z2 ~14 min
python3 n0_inner.py --M=1 --withV --ustar=0.0081,0.0101,0.0111,0.012,0.0125,0.02,0.03,0.04,0.0528,0.09 --out=$OUT/inner_M1_withV.json
python3 n0_levers.py levers --M=3 --terms [--rscale=inv|strict] --inner=$OUT/inner_M3_u0.0081.json,... --inner1=$OUT/inner_M1_withV.json
python3 n0_levers.py levers --M=3 --mutate=lever_ustar --inner=... --inner1=...      # exit 1 when caught
python3 n0_branch.py [--M=3|5]                                   # z*; M = 1 is the planted check; --mutate=thetaA: exit 0 when caught
python3 n0_branch.py stokes --M=3 --in=$OUT/inner_M3_u0.025.json,...   # --mutate=cossign: exit 0 when caught
python3 n0_branch.py arc --M=3 --rho=0.04
```

## Progress

- 2026-12-18 11:07 UTC. Read the chain notes; reran the M = 1 scripts that take under 5 minutes (raw `I364-mac/`).
- 2026-12-18 11:17 UTC. Map, dependency order, forecast (desk scripts `coeffs_t0.py`, `forecast_n0.py`), checks and
  discrepancies written.
- 2026-12-18 11:19 UTC. Raw folder `I364-mac/` pushed (e6639b4e4). Hand-back checks: `check_numbers.py --selftest`, 3190
  of 3190 checks pass; `wrap_prose.py`, 0 prose lines over 120.
- 2026-12-21 16:23 UTC. `b5_numeric.py zmax` written; the planted M = 1 run and its controls pass (raw
  `I364-mac/zmax3/`).
- 2026-12-21 16:25 UTC. Forecast of Z_max(3) pushed before the M = 3 run (raw 502960fb0).
- 2026-12-21 16:30 UTC. M = 3 measured: Z_max(3, 0.3) = 0.0027738, factor 3.391, a miss on the mild side. §7 written.
- 2026-12-21 18:43 UTC. Forecast of Z_max(5) pushed before the M = 5 run (raw 16fc5235c).
- 2026-12-21 18:50 UTC. M = 5 measured: Z_max(5, 0.3) = 0.0012589, factor 2.203, inside the forecast's range.
  `b5_system.py`'s limit check made M-independent.
- 2026-12-21 19:02 UTC. Controls, loop split, 12 × 25 grid, κ scan and the growth fits done. §8 written.
- 2026-12-21 19:33 UTC. `b5_system.py --M=7` passes; forecast of Z_max(7) pushed before the M = 7 run (raw 47e244918).
- 2026-12-21 19:39 UTC. M = 7 measured: Z_max(7, 0.3) = 0.0006948, factor 1.8120, inside the forecast's range.
- 2026-12-21 19:55 UTC. Controls (`drop` not caught at M = 7; the new `drop2` caught at M = 3, 5, 7), loop split,
  12 × 25 grid and the four-point growth fits done. §9 written.
- 2026-12-22 03:10 UTC. §10.1: the forecast for the fixed-sector form at M = 3, written before any M = 3 inner run.
- 2026-12-22 03:36 UTC. M = 3 inner runs and checks done (10.3); §10.2: the forecast for M = 5, written before any M = 5
  run.
- 2026-12-22 04:16 UTC. M = 3 and M = 5 inner runs (u* = 0.0081 to 0.04 and 0.003 to 0.0225), their checks and controls,
  the branch point and Stokes-limit scans, the lever table with two readings of 1 − ‖R‖, and the M = 1 identity of
  `n0_inner.py` done. §10.3 to 10.11 written (raw `I364-sprite/`, not yet pushed).
