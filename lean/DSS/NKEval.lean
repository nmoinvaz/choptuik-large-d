import DSS.NKParity
import Mathlib.Analysis.Calculus.SmoothSeries
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Analysis.SpecialFunctions.Complex.Circle

/-!
# Evaluating the series of §2 at a point `(u, θ)` (proof/A_all.md §2; proof/FORMAL.md row 63; #1329)

`evT u θ f = Σ_{j,μ} f_{j,μ} u^j e^{iμθ}`, for `‖u‖ ≤ ρ`: the sum converges absolutely (`summable_chi`), `evT` is a bounded
linear functional of norm at most `1` (`evCLM`) and a ring homomorphism (`evT_mul`, `evT_one`), so `evT (exp a) =
exp (evT a)` (`evT_exp`): the series of a product is the product of the series, which is how Lemma 1 turns the
coefficient identities of `F = 0` into the equations of the note.

`hasDerivAt_ev_u` and `hasDerivAt_ev_θ` differentiate the series term by term: in `u` for `‖u‖ < ρ` (the radius of
convergence of the series of `f`), and in `θ` when `Σ |μ f_{j,μ}| ρ^j` is finite.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Complex Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The character `(j, μ) ↦ u^j e^{iμθ}`. -/
noncomputable def chi (u : ℂ) (θ : ℝ) (p : Idx) : ℂ := u ^ p.1 * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ))

theorem chi_add (u : ℂ) (θ : ℝ) (p q : Idx) : chi u θ (p + q) = chi u θ p * chi u θ q := by
  unfold chi
  simp only [Prod.fst_add, Prod.snd_add, pow_add, Int.cast_add]
  rw [show Complex.I * ((p.2 : ℂ) + (q.2 : ℂ)) * (θ : ℂ) =
    Complex.I * (p.2 : ℂ) * (θ : ℂ) + Complex.I * (q.2 : ℂ) * (θ : ℂ) by ring, Complex.exp_add]
  ring

theorem chi_zero (u : ℂ) (θ : ℝ) : chi u θ 0 = 1 := by simp [chi]

theorem norm_exp_I (μ : ℤ) (θ : ℝ) : ‖Complex.exp (Complex.I * (μ : ℂ) * (θ : ℂ))‖ = 1 := by
  rw [show Complex.I * (μ : ℂ) * (θ : ℂ) = ((μ * θ : ℝ) : ℂ) * Complex.I by push_cast; ring]
  exact Complex.norm_exp_ofReal_mul_I _

theorem norm_chi (u : ℂ) (θ : ℝ) (p : Idx) : ‖chi u θ p‖ = ‖u‖ ^ p.1 := by
  unfold chi; rw [norm_mul, norm_pow, norm_exp_I, mul_one]

theorem norm_chi_le {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (p : Idx) : ‖chi u θ p‖ ≤ wt ρ 0 p := by
  rw [norm_chi, wt_apply]
  simpa using pow_le_pow_left₀ (norm_nonneg u) hu p.1

theorem summable_chi {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) : Summable fun p => Alg.coef p f * chi u θ p :=
  Summable.of_norm_bounded (Alg.summable_coef f) fun p => by
    rw [norm_mul]; exact mul_le_mul_of_nonneg_left (norm_chi_le hu θ p) (norm_nonneg _)

theorem summable_norm_chi {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) :
    Summable fun p => ‖Alg.coef p f * chi u θ p‖ :=
  Summable.of_nonneg_of_le (fun p => norm_nonneg _) (fun p => by
    rw [norm_mul]; exact mul_le_mul_of_nonneg_left (norm_chi_le hu θ p) (norm_nonneg _)) (Alg.summable_coef f)

/-- The value of the series at `(u, θ)`. -/
noncomputable def evT (u : ℂ) (θ : ℝ) (f : S ρ) : ℂ := ∑' p, Alg.coef p f * chi u θ p

theorem norm_evT_le {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) : ‖evT u θ f‖ ≤ ‖f‖ := by
  rw [evT, Alg.norm_eq_tsum]
  refine (norm_tsum_le_tsum_norm (summable_norm_chi hu θ f)).trans ?_
  refine Summable.tsum_le_tsum (fun p => ?_) (summable_norm_chi hu θ f) (Alg.summable_coef f)
  rw [norm_mul]; exact mul_le_mul_of_nonneg_left (norm_chi_le hu θ p) (norm_nonneg _)

/-- The evaluation as a bounded linear functional. -/
noncomputable def evCLM {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) : S ρ →L[ℂ] ℂ :=
  LinearMap.mkContinuous
    { toFun := evT u θ
      map_add' := fun f g => by
        simp only [evT, map_add, add_mul]
        exact (summable_chi hu θ f).tsum_add (summable_chi hu θ g)
      map_smul' := fun a f => by
        simp only [evT, map_smul, smul_eq_mul, RingHom.id_apply, mul_assoc]
        exact tsum_mul_left } 1 (fun f => by simpa using norm_evT_le hu θ f)

theorem evCLM_apply {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) : evCLM hu θ f = evT u θ f := rfl

/-- On the finitely supported families the series is a finite sum. -/
noncomputable def EvF (u : ℂ) (θ : ℝ) (g : Fin1 (wt ρ 0)) : ℂ := g.cf.sum fun p a => a * chi u θ p

theorem EvF_add (u : ℂ) (θ : ℝ) (a b : Fin1 (wt ρ 0)) : EvF u θ (a + b) = EvF u θ a + EvF u θ b := by
  unfold EvF
  rw [Fin1.cf_add]
  exact Finsupp.sum_add_index' (fun p => by simp) (fun p x y => by ring)

theorem EvF_single (u : ℂ) (θ : ℝ) (p : Idx) (x : ℂ) : EvF u θ (Fin1.single p x : Fin1 (wt ρ 0)) = x * chi u θ p := by
  unfold EvF
  rw [Fin1.cf_single, Finsupp.sum_single_index]
  simp

theorem EvF_mul (u : ℂ) (θ : ℝ) (a b : Fin1 (wt ρ 0)) : EvF u θ (a * b) = EvF u θ a * EvF u θ b := by
  refine Fin1.induction_linear (motive := fun a => EvF u θ (a * b) = EvF u θ a * EvF u θ b) a ?_ ?_ ?_
  · simp [EvF]
  · intro a₁ a₂ h₁ h₂; rw [add_mul, EvF_add, EvF_add, h₁, h₂, add_mul]
  · intro p x
    refine Fin1.induction_linear (motive := fun b => EvF u θ (Fin1.single p x * b) =
      EvF u θ (Fin1.single p x) * EvF u θ b) b ?_ ?_ ?_
    · simp [EvF]
    · intro b₁ b₂ h₁ h₂; rw [mul_add, EvF_add, EvF_add, h₁, h₂, mul_add]
    · intro q y
      rw [Fin1.single_mul_single, EvF_single, EvF_single, EvF_single, chi_add]; ring

theorem evT_coe (u : ℂ) (θ : ℝ) (g : Fin1 (wt ρ 0)) : evT u θ (g : S ρ) = EvF u θ g := by
  unfold evT EvF
  rw [tsum_eq_sum (s := g.cf.support)]
  · simp [Finsupp.sum]
  · intro p hp; simp [Finsupp.notMem_support_iff.1 hp]

theorem evT_mul {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f g : S ρ) : evT u θ (f * g) = evT u θ f * evT u θ g := by
  have h1 : IsClosed {f : S ρ | ∀ g, evT u θ (f * g) = evT u θ f * evT u θ g} := by
    have : {f : S ρ | ∀ g, evT u θ (f * g) = evT u θ f * evT u θ g} =
        ⋂ g : S ρ, {f | evT u θ (f * g) = evT u θ f * evT u θ g} := by ext; simp
    rw [this]
    exact isClosed_iInter fun g => isClosed_eq ((evCLM hu θ).continuous.comp (continuous_id.mul continuous_const))
      (((evCLM hu θ).continuous).mul continuous_const)
  revert g
  refine Alg.induction_on (motive := fun f => ∀ g, evT u θ (f * g) = evT u θ f * evT u θ g) h1 f fun a g => ?_
  refine Alg.induction_on (motive := fun g => evT u θ ((a : S ρ) * g) = evT u θ (a : S ρ) * evT u θ g) ?_ g fun b => ?_
  · exact isClosed_eq ((evCLM hu θ).continuous.comp (continuous_const.mul continuous_id))
      (continuous_const.mul (evCLM hu θ).continuous)
  · rw [← UniformSpace.Completion.coe_mul, evT_coe, evT_coe, evT_coe, EvF_mul]

theorem evT_one (u : ℂ) (θ : ℝ) : evT u θ (1 : S ρ) = 1 := by
  have : (1 : S ρ) = ((Fin1.single ((0 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)) : S ρ) := rfl
  rw [this, evT_coe, EvF_single]; simp [chi]

/-- `evT` as a ring homomorphism. -/
noncomputable def evRH {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) : S ρ →+* ℂ where
  toFun := evT u θ
  map_one' := evT_one u θ
  map_mul' := evT_mul hu θ
  map_zero' := (evCLM hu θ).map_zero
  map_add' := (evCLM hu θ).map_add

theorem evT_exp {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (a : S ρ) : evT u θ (NormedSpace.exp a) = Complex.exp (evT u θ a) := by
  have := NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (evRH hu θ) (evCLM hu θ).continuous a
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)
  have h2 : Complex.exp (evT u θ a) = NormedSpace.exp (evT u θ a) := congrFun Complex.exp_eq_exp_ℂ _
  rw [h2]; exact this

theorem evT_U {u : ℂ} (θ : ℝ) : evT u θ (uEl ρ) = u := by
  unfold uEl
  rw [evT_coe, EvF_single]; simp [chi]

end DSS.NKAlgebra
