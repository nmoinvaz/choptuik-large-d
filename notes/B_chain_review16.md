# Review of B_chain.md section 16, the exact-flow chain (#366)

An independent review of [B_chain.md](../proof/B_chain.md) section 16 and `solver/proof/b5_flow.py`, by a reviewer who
did not write them. Status words as in [AGENTS.md](../AGENTS.md).

## Verdict

**No step breaks the claim. n₀ = e^{84.75} and C₇ = e^{62.82} are certified conditional on Braaksma's theorem and on one
repair:** the outer-radius input **R** is proved at the wrong working radius (finding 1). B5(1) at Z′ = z₀ = 0.002
reaches the ray arg z = π/2 + κ only to |z| = Z′ cos κ = 0.00191, but the flow starts at |z| = z₀. The run at Z′ =
z₀/cos κ = 0.0020935 certifies as well. It raises the start data by up to 5.6 % (x_P) and my flow sum by 0.44 %, so ln
C_E by 0.004. The degree test's threshold moves from ln n = 84.689 to about 84.693, and the 0.25 grid still gives 84.75.

Everything I could rerun reproduces the stored records: B8 and (H8) at Z_B = 0.0089, B5(1), lemma LC, lemma J, lemma L,
lemma P, the flow, B5(2), B7. My second computation of the flow shares no code with `b5_flow.py` and gives smaller sums,
so the record's bound lies above it (table). The weak point is the controls of `b5_flow.py`, not its arithmetic (finding
3).

## Findings

1. **gap.** §16.2 (5) and `b5_flow.py:451`: B5′ is run with `--Z=z0`. In `b5_bounds.py` Z is the working radius, and
   𝒲⁺ built on the matching edge Z_n has boundary-ray points only to |z| = Z_n and others to Z_n/cos κ (Lemma 4.1). So
   |W(z₀e^{iα})| ≤ x′m/n needs Z′ = z₀/cos κ. Fix: run `b5_bounds.py` at Z = 0.0020935 and use its x′ (it certifies);
   or start the flow at z₀ cos κ. Effect, my flow with the new data: chain 8374.9 against 8338.4 (+0.44 %), exact flow
   5535.7 against 5525.6.
2. **gap.** **R** is asserted, not proved ("not rerun in B5_inner.md"). Uses of Z_n in B5(1)'s proof: (a) 𝒲⁺ and Lemma
   4.1, the shape: closed under both backward moves for any edge, holds; (b) Lemma 5's a − (q+2) sin κ Z > 0: only needs
   |z| ≤ Z, holds; (c) the suprema γ, ℓ, R_Φ, R_C, T_F over Σ_Z: smaller Z only lowers them, holds once Z is the radius
   of finding 1; (d) the Perron vector x: the run certifies it (Λ = 0.412 at Z′); (e) (H8)(i), analyticity on 𝒲⁺ ⊂ 𝒟′_n:
   𝒲⁺ ⊂ {|z| ≤ Z′} ⊂ {|z| ≤ Z_B}, holds; (f) n only through ε₀ = e^{−L₀} and τ₀ = n^{−2γ}, which enter as upper bounds
   (ε ∈ [0, ε₀] in the cells), so every n ≥ e^{L₀} is covered. All hold; what is missing is the statement with a fixed
   edge in B5_inner.md §4, with these six lines.
3. **gap (controls).** Three mutations of `b5_flow.py` that a correct check must reject exit 0 (§16.7's command with its
   comparisons on): dropping the C ← C block of
   the Jacobian in the series and the cell matrix (sum 9414.6, −1.7 %), dropping the P ← Φ coupling (8261.3,
   −13.8 %), and `--rcf=0.9`, a series disc inside the panel, which makes the tail allowance negative and radB = 0
   (9577.8). The path with a 0.1 % gap at the ray's end is rejected (exit 1). The bars (x ≥ actual |Z¹| at 1.17,
   forcing at 2.26) are wider than a wrong Jacobian block. Fix: check the Jacobian against a finite difference of the
   field, as `b5_flow_check.py` does, and refuse `--rcf` ≤ 1.
4. **nit.** The record's sum is loose by the quadrature envelope: with `--node=0.1 --nodearc=0.002` it is 8568.5, not
   9579.7 (−10.6 %), ln C_E −0.11, ln n₀ about 84.58 on a finer grid. Sound as it stands.
5. **nit.** `b8m_lcj.py:56`, `hj_probe.py:34` and `b5_label.py:377` fix u\* = 0.0081 (the last in its numerical check,
   which ignores `--ZL`). Lemma J reads its endpoint terms in the whole band F, so only u\* ≤ Z_B and u\* n₀ > x_F² see
   it. With 0.00850084 lemma J gives θ = 0.18783 (PROVED) and the label check passes (numerical 0.0565 ≤ certified
   0.3744).
6. **nit.** The lemma LC record at Z_B = 0.0089 (θ = 0.7870, closes 0.990, d₀ = 3.59×10⁶) is not in the branch, only the
   Lipschitz matrix and lemma J's record. §16.4 attributes it to `hj_probe.py`, a script that calls the certificate
   scripts. Rerun by me: `b8m_lc.py 4 73.89 --lip --zb=0.0089` closes at 0.990, θ = 0.78699, d₀ = 3.586×10⁶.
7. **nit.** B8 and (H8) ran with κ₁ = 0.6282493 (Z_B = 0.00889999947), lemma LC and J with `--zb=0.0089`
   (κ₁ = 0.62824934). The path needs only |z| ≤ u\*/cos κ = 0.008898, so nothing depends on it. Say so in §16.4.
8. **nit.** `b5_flow.py`: the header names `b5_bounds_k0.3_Z0.0085.json` as (B5) and defaults to it; defaults of `--rY`
   (0.5), `--L` (40) and `--rcf` (2) differ from §16.7's command (0.2, 80, 1.5). The record for B5′ is not stored.

## Numbers (reviewer's raw output `out366r/chk/final/`, 2026-12-22)

| u\* | record Σx_Φ/u\* | my panel recursion | my exact flow | record / recursion | step-halving change |
|---|---|---|---|---|---|
| 0.00850084 | 9579.66 | 8338.39 | 5525.56 | 1.149 | 2.7×10⁻⁹ |
| 0.0081 | 9348.82 | 8075.90 | 5331.75 | 1.158 | 3.2×10⁻¹⁰ |

The recursion is the record's (|T| of each of its 37 panels); the exact flow takes the absolute value once. The ± is a
step-halving difference of a 10-stage Gauss–Legendre run, a value and not an enclosure. Shared inputs: x₀ at z₀, R_tot,
R_C and the (H8) data, from the records. Not shared: series, vector field, Jacobian (central differences), path,
integrator. Controls: `fastsign`, `noforce`, `dropP`, `hole` exit 1; the unmutated run exits 0. Reruns (exit 0):
`b5_flow.py` 9579.66, `b5_label.py` ε_L = 0.37299, `b7_adjoint.py` (χ equal), `b5_jump.py` C_E = e^{71.8642},
`b7_ift.py` n₀ = e^{84.75}. Own assembly in arb: C_E = e^{71.8642}, C₇ = e^{62.8157}, degree threshold ln n = 84.689
(Krawczyk passes from 84.0). Of ln n₀ the term 1/(2u\*) = 58.82 is the largest, then ln Σx_Φ = 9.17 and ln u\*^{1−μ₊} =
3.49.

## Not done

A second computation of the forcing constants R_Φ, R_C, T_F; Lemma 3's residual was not rederived. Lean was not used.
