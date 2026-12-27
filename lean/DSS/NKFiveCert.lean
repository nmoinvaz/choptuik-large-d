import DSS.NKFiveChain
import DSS.NKFinalSmooth

/-!
# The certificate for a chain of boxes, real and smooth solutions (proof/FORMAL.md row 106; #1329)

`NKFinalSmooth.certificate_real_smooth` and `certificate_poly_numbers_smooth` for any finite list of boxes, by
`NKFiveChain.chain_branch`. `n` boxes on `[a i, a (i+1)]`, the numbers `nums i`, the stored distances `δ i` of the centers at
the shared ends:

* `certificate_real_smooth_chain`: `BoxHypN` for each box, the continuity of the centers and inverses, the distance of the
  centers at each shared end at most `δ i`, the centers real, `r < |Re ω|`: one continuous branch on `[a 0, a n]`, the unique
  zero in the ball of box 0 at `a 0`, every `z e` a real solution and `C^∞` (`SmoothSol`).
* `certificate_poly_numbers_smooth_chain`: the same for centers `Σ_k cx_k T_k(s)` and inverses `Σ_k cX_k T_k(s)` with the ω
  list of each center stored (`ωs i`): the gap `r < |Re ω|` comes from `floor` and `r < 1`, the continuity from
  `continuous_chebPoly`, the ω part of each distance from `gap i` (`atRight`, `atLeft`); the `Y` part of each distance is the
  hypothesis `yGap` (`≤ δ i − gap i`, not stored).

What stays a hypothesis is that of `certificate_poly_numbers_smooth`, box by box: `BoxHypN`, the real coefficients, the ω lists,
the `Y` parts of the distances. The kernel facts of the list (`Nums.check`, `Joined`, `floor`, `r < 1`, the ω gaps) are hypotheses
here and are decided for the stored boxes in `NKFiveFinal.lean`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKFive

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **The certificate with smooth solutions for `n` boxes.** -/
theorem certificate_real_smooth_chain (n : ℕ) (a : ℕ → ℝ) (nums : ℕ → Nums) (δ : ℕ → ℚ)
    (x : ℕ → ℝ → EOdd ρ) (X : ℕ → ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (ha : ∀ i < n, a i ≤ a (i + 1))
    (hchk : ∀ i < n, (nums i).check)
    (hJ : ∀ i, i + 1 < n → Joined (nums i).r (nums (i + 1)).r (δ i))
    (h : ∀ i < n, BoxHypN (Icc (a i) (a (i + 1))) (x i) (X i) ((nums i).R : ℝ) (nums i).Z (nums i).C (nums i).r)
    (c : ∀ i < n, ContinuousOn (x i) (Icc (a i) (a (i + 1))) ∧ ContinuousOn (X i) (Icc (a i) (a (i + 1))))
    (j : ∀ i, i + 1 < n → dist (x i (a (i + 1))) (x (i + 1) (a (i + 1))) ≤ δ i)
    (r : ∀ i < n, ∀ e ∈ Icc (a i) (a (i + 1)), reflOdd (x i e) = x i e)
    (g : ∀ i < n, ∀ e ∈ Icc (a i) (a (i + 1)), ((nums i).r : ℝ) < |(thetaX ρ (x i e : XP ρ)).2.re|)
    (hn : 0 < n) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc (a 0) (a n)) ∧ IsPreconnected (z '' Icc (a 0) (a n)) ∧
      UniqueZero (Fodd ρ (a 0) (parityPres (a 0))) (x 0 (a 0)) ((nums 0).r : ℝ) (z (a 0)) ∧
      ∀ e ∈ Icc (a 0) (a n), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
  have hbh : ∀ i < n, BoxHyp (fun e => parityPres e) (Icc (a i) (a (i + 1))) (x i) (X i) ((nums i).R : ℝ) (nums i).Z
      (nums i).C (nums i).r := fun i hi => (h i hi).toBoxHyp (g i hi)
  obtain ⟨z, hzc, hpc, hz, -⟩ := chain_branch (𝕜 := ℂ) (E := EOdd ρ) (fun e => Fodd ρ e (parityPres e)) n a nums
    (fun i => ⟨x i, X i, dFodd (fun e => parityPres e)⟩) δ ha hchk (fun i hi => (hbh i hi).boxEncl)
    (fun i hi => c i hi) (fun i hi => (hbh i hi).local_cont) hJ j hn
  refine ⟨z, hzc, hpc, (hz 0 hn) (a 0) ⟨le_rfl, ha 0 hn⟩, fun e he => ?_⟩
  obtain ⟨i, hi, hie⟩ := exists_box ha hn e he
  exact boxHypN_smooth (h i hi) (hz i hi) (r i hi) (g i hi) e hie

/-- **The certificate with smooth solutions for `n` boxes, polynomial centers and inverses.** The center of box `i` is
`Σ_{k < (ωs i).length} cx i k T_k(s)` with the ω part of the coefficients the stored list `ωs i`, the inverse is
`Σ_{k < K i} cX i k T_k(s)`; `gap i` bounds the ω part of the distance of the centers of boxes `i` and `i+1` at `a (i+1)`
(`hgap`, decided by the kernel for the stored lists), and `yGap` bounds the `Y` part by `δ i − gap i` (a hypothesis, not stored). -/
theorem certificate_poly_numbers_smooth_chain (n : ℕ) (a : ℕ → ℝ) (nums : ℕ → Nums) (δ gap : ℕ → ℚ) (ωs : ℕ → List ℚ)
    (cx : ℕ → ℕ → EOdd ρ) (K : ℕ → ℕ) (cX : ℕ → ℕ → EOdd ρ →L[ℂ] EOdd ρ)
    (ha : ∀ i < n, a i < a (i + 1))
    (hchk : ∀ i < n, (nums i).check)
    (hJ : ∀ i, i + 1 < n → Joined (nums i).r (nums (i + 1)).r (δ i))
    (hr1 : ∀ i < n, (nums i).r < 1)
    (hfloor : ∀ i < n, 1 ≤ floor (ωs i))
    (hgap : ∀ i, i + 1 < n → -gap i ≤ atRight (ωs i) - atLeft (ωs (i + 1)) ∧
      atRight (ωs i) - atLeft (ωs (i + 1)) ≤ gap i)
    (hω : ∀ i < n, ∀ k < (ωs i).length, omegaR (cx i k) = (((ωs i).getD k 0 : ℚ) : ℂ))
    (hre : ∀ i < n, ∀ k, reflOdd (cx i k) = cx i k)
    (h : ∀ i < n, BoxHypN (Icc (a i) (a (i + 1))) (chebPoly (ωs i).length (cx i) (a i) (a (i + 1)))
      (chebPoly (K i) (cX i) (a i) (a (i + 1))) ((nums i).R : ℝ) (nums i).Z (nums i).C (nums i).r)
    (yGap : ∀ i, i + 1 < n →
      ‖(thetaX ρ ((chebPoly (ωs i).length (cx i) (a i) (a (i + 1)) (a (i + 1)) : EOdd ρ) : XP ρ)).1 -
        (thetaX ρ ((chebPoly (ωs (i + 1)).length (cx (i + 1)) (a (i + 1)) (a (i + 1 + 1)) (a (i + 1)) : EOdd ρ) : XP ρ)).1‖ ≤
        ((δ i - gap i : ℚ) : ℝ))
    (hn : 0 < n) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc (a 0) (a n)) ∧ IsPreconnected (z '' Icc (a 0) (a n)) ∧
      UniqueZero (Fodd ρ (a 0) (parityPres (a 0))) (chebPoly (ωs 0).length (cx 0) (a 0) (a 1) (a 0)) ((nums 0).r : ℝ)
        (z (a 0)) ∧
      ∀ e ∈ Icc (a 0) (a n), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
  refine certificate_real_smooth_chain n a nums δ (fun i => chebPoly (ωs i).length (cx i) (a i) (a (i + 1)))
    (fun i => chebPoly (K i) (cX i) (a i) (a (i + 1))) (fun i hi => (ha i hi).le) hchk hJ h
    (fun i _ => ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩) ?_
    (fun i hi e _ => reflOdd_chebPoly _ _ (hre i hi) _ _ _)
    (fun i hi => gap_of_floor (ωs i) (cx i) (hω i hi) (ha i hi) (hr1 i hi) (hfloor i hi)) hn
  intro i hi
  have := join_le _ _ (yGap i hi) (omega_join (ωs i) (ωs (i + 1)) (cx i) (cx (i + 1)) (hω i (by omega))
    (hω (i + 1) hi) (ha i (by omega)) (ha (i + 1) hi) (hgap i hi))
  have e : (((δ i - gap i : ℚ) : ℝ) + ((gap i : ℚ) : ℝ)) = (δ i : ℝ) := by push_cast; ring
  rwa [e] at this

end DSS.NKFive
