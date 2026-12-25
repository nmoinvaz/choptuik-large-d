import DSS.NKCheb
import DSS.NKBern
import DSS.NKSzego

/-!
# The step "from the nodes to the whole box" (proof/A_all.md §7; row 66; #1329)

`nodes_to_box_sharp` (the note's constant `cos(πd/(2N))`, for `d < N`) and `nodes_to_box_weak` (the constant
`1 − πd/(2N)`): for `f` with values in a complex Banach space, analytic on the ellipse of parameter `ϱ` (the image of
`ϱ⁻¹ < |z| < ϱ` under `z ↦ (z + 1/z)/2`) and bounded by `B` there, with `‖f(x_j)‖ ≤ m` at the `N` zeros of `T_N`,
and `0 < c = 1 − πd/(2N)`, `ε = 2Bϱ^{-d}/(ϱ − 1)`:

    sup_{[−1,1]} ‖f‖ ≤ (m + ε)/c + ε.

No hypothesis is left except the analyticity and the bound. The sharp constant is Ehlich–Zeller's (`NKSzego.lean`: the
Riesz–Szegő formula, the van der Corput–Schaake inequality, and the Lipschitz bound of `arccos(t/(S(1+ε)))`); the weak one
needs only Bernstein's inequality (`NKBern.lean`). What the four stored boxes need is `(ϱ, d, B, τ)` of each, which
`nk_box.py` prints but no file stores.
-/

namespace DSS.NKBoxStep

open DSS.NKNodes DSS.NKCheb

/-- **The nodes bound the whole box** (weak Ehlich–Zeller constant; everything proved). -/
theorem nodes_to_box_weak {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {N d : ℕ} (hN : 0 < N)
    (hpos : 0 < 1 - Real.pi * d / (2 * N)) {f : ℂ → V} {ϱ B m : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) (hnode : ∀ j < N, ‖f (node N j : ℂ)‖ ≤ m) {x : ℝ} (hx : |x| ≤ 1) :
    ‖f (x : ℂ)‖ ≤ (m + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) / (1 - Real.pi * d / (2 * N)) + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) :=
  nodes_to_box_ellipse (DSS.NKBern.ehlichZellerWith_weak hN d) hpos hϱ hf hB hnode hx

/-- **The nodes bound the whole box, with the note's constant `cos(πd/(2N))`** (`d < N`; everything proved). -/
theorem nodes_to_box_sharp {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {N d : ℕ} (hN : 0 < N)
    (hd : d < N) {f : ℂ → V} {ϱ B m : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) (hnode : ∀ j < N, ‖f (node N j : ℂ)‖ ≤ m) {x : ℝ} (hx : |x| ≤ 1) :
    ‖f (x : ℂ)‖ ≤ (m + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) / ezFactor N d + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hdN : (d : ℝ) < N := by exact_mod_cast hd
  have hang : Real.pi * d / (2 * N) < Real.pi / 2 := by
    rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
    nlinarith [Real.pi_pos]
  have hcpos : 0 < ezFactor N d := Real.cos_pos_of_mem_Ioo ⟨by
    have : 0 ≤ Real.pi * d / (2 * N) := by positivity
    linarith [Real.pi_pos], hang⟩
  exact nodes_to_box_ellipse (DSS.NKSzego.ehlichZeller_sharp hN hd) hcpos hϱ hf hB hnode hx

end DSS.NKBoxStep
