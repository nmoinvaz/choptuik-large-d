import DSS.NKCheb
import DSS.NKBern

/-!
# The step "from the nodes to the whole box", proved with the factor `1 − πd/(2N)` (proof/A_all.md §7; row 66; #1329)

`nodes_to_box_weak`: for `f` with values in a complex Banach space, analytic on the ellipse of parameter `ϱ` (the image of
`ϱ⁻¹ < |z| < ϱ` under `z ↦ (z + 1/z)/2`) and bounded by `B` there, with `‖f(x_j)‖ ≤ m` at the `N` zeros of `T_N`,
and `0 < c = 1 − πd/(2N)`, `ε = 2Bϱ^{-d}/(ϱ − 1)`:

    sup_{[−1,1]} ‖f‖ ≤ (m + ε)/c + ε.

No hypothesis is left except the analyticity and the bound. The note's program uses the factor `cos(πd/(2N)) > 1 − πd/(2N)`
(Ehlich–Zeller); the proof here is Bernstein's inequality (`NKBern.lean`, Riesz's interpolation formula) plus the mean value
theorem, so its constant is worse by `≈ πd/(2N)` to the first order. Whether the four stored boxes still close with it
depends on `(ϱ, d, B, τ)` of each box, which `nk_box.py` prints but no file stores.
-/

namespace DSS.NKBoxStep

open DSS.NKNodes DSS.NKCheb

/-- **The nodes bound the whole box** (weak Ehlich–Zeller constant; everything proved). -/
theorem nodes_to_box_weak {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {N d : ℕ} (hN : 0 < N)
    (hpos : 0 < 1 - Real.pi * d / (2 * N)) {f : ℂ → V} {ϱ B m : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) (hnode : ∀ j < N, ‖f (node N j : ℂ)‖ ≤ m) {x : ℝ} (hx : |x| ≤ 1) :
    ‖f (x : ℂ)‖ ≤ (m + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) / (1 - Real.pi * d / (2 * N)) + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) :=
  nodes_to_box_ellipse (DSS.NKBern.ehlichZellerWith_weak hN d) hpos hϱ hf hB hnode hx

end DSS.NKBoxStep
