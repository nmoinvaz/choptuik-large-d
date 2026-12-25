import DSS.NKMap

/-!
# The fixed point `E = Φ(E)` of §6 is unique in the algebra (proof/A_all.md §6; proof/FORMAL.md row 62; #1329)

Note's remark (§6, "The weighted norms are enclosed"): the equation gives the coefficient of `u^j` in `E` from those of lower
powers, so it has one solution as a power series in `u`. Here this is proved in the algebra, with no norm estimate: if
`E − E'` vanishes below the power `n` then `Φ(E) − Φ(E')` vanishes below the power `n + 1`. `Van n f` says that the
coefficients `f_{j,μ}` with `j < n` are zero. The steps: the ideal property (`Van.mul`: `f = u^n h`), `∫` and `u·` raise
the order, `B` lowers it by one, `H` keeps it, and `exp a − exp b` is a multiple of `a − b`. So `Efix` of `NKMap.lean` is
well defined whenever a fixed point exists (`Phi_unique`), and `existsUnique_of_exists` turns an existence statement into
`∃!`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Complex

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The coefficients below the power `n` vanish. -/
def Van (n : ℕ) (f : S ρ) : Prop := ∀ j < n, ∀ μ : ℤ, Alg.coef (j, μ) f = 0

theorem Van.zero_order (f : S ρ) : Van 0 f := fun j hj => absurd hj (Nat.not_lt_zero j)

theorem Van.add {n : ℕ} {f g : S ρ} (hf : Van n f) (hg : Van n g) : Van n (f + g) := fun j hj μ => by
  simp [hf j hj μ, hg j hj μ]

theorem Van.sub {n : ℕ} {f g : S ρ} (hf : Van n f) (hg : Van n g) : Van n (f - g) := fun j hj μ => by
  simp [hf j hj μ, hg j hj μ]

theorem Van.smul {n : ℕ} {f : S ρ} (c : ℂ) (hf : Van n f) : Van n (c • f) := fun j hj μ => by
  simp [hf j hj μ]

theorem Van.mono {n m : ℕ} {f : S ρ} (h : m ≤ n) (hf : Van n f) : Van m f := fun j hj μ => hf j (lt_of_lt_of_le hj h) μ

theorem van_closed (n : ℕ) : IsClosed {f : S ρ | Van n f} := by
  have : {f : S ρ | Van n f} = ⋂ (j : ℕ) (_ : j < n) (μ : ℤ), {f | Alg.coef (j, μ) f = 0} := by
    ext f; simp [Van]
  rw [this]
  exact isClosed_iInter fun j => isClosed_iInter fun _ => isClosed_iInter fun μ =>
    isClosed_eq (Alg.coef (j, μ)).continuous continuous_const

/-! ### Multiplication by `u` -/

theorem tU_bound : ∀ p : Idx, ‖(1 : ℂ)‖ * wt ρ 0 ((fun p : Idx => (p.1 + 1, p.2)) p) ≤ ρ * wt ρ 0 p := fun p => by
  simp only [norm_one, one_mul]; rw [wt_succ]

/-- `u · f` as the monomial operator `p ↦ p + (1, 0)`. -/
noncomputable def uMul : S ρ →L[ℂ] S ρ := Alg.opA (fun p => (p.1 + 1, p.2)) (fun _ => 1) (C := ρ) tU_bound

theorem uEl_mul (f : S ρ) : uEl ρ * f = uMul f := by
  refine Alg.induction_on (motive := fun f => uEl ρ * f = uMul f) ?_ f fun g => ?_
  · exact isClosed_eq (continuous_const.mul continuous_id) uMul.continuous
  · unfold uMul
    rw [Alg.opA_coe, uEl, ← UniformSpace.Completion.coe_mul]
    congr 1
    refine Fin1.induction_linear (motive := fun g => (Fin1.single ((1 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)) * g =
      Fin1.opL (fun p : Idx => (p.1 + 1, p.2)) (fun _ => (1 : ℂ)) g) g ?_ (fun a b ha hb => ?_) (fun p a => ?_)
    · simp
    · rw [mul_add, map_add, ha, hb]
    · rw [Fin1.single_mul_single, Fin1.opL_single]
      simp [add_comm]
      congr 1
      exact Prod.ext rfl (add_zero _)

theorem coef_uMul_succ (f : S ρ) (j : ℕ) (μ : ℤ) : Alg.coef (j + 1, μ) (uMul f) = Alg.coef (j, μ) f := by
  have := Alg.coef_opA_of_unique (fun p : Idx => (p.1 + 1, p.2)) (fun _ => (1 : ℂ)) tU_bound (j, μ)
    (fun p' h _ => by simpa [Prod.ext_iff] using h) f
  simpa [uMul] using this

theorem coef_uMul_zero (f : S ρ) (μ : ℤ) : Alg.coef (0, μ) (uMul f) = 0 :=
  Alg.coef_opA_of_zero (fun p : Idx => (p.1 + 1, p.2)) (fun _ => (1 : ℂ)) tU_bound (0, μ)
    (fun p h => by simp [Prod.ext_iff] at h) f

theorem Van.uMul {n : ℕ} {f : S ρ} (hf : Van n f) : Van (n + 1) (uMul f) := fun j hj μ => by
  rcases j with _ | j
  · exact coef_uMul_zero f μ
  · rw [coef_uMul_succ]; exact hf j (by omega) μ

theorem Van.shiftDown {n : ℕ} {f : S ρ} (hf : Van (n + 1) f) : Van n (DSS.NKAlgebra.shiftDown ρ 0 f) := fun j hj μ => by
  rw [coef_shiftDown]; exact hf (j + 1) (by omega) μ

theorem Van.integ {n : ℕ} {f : S ρ} (hf : Van n f) : Van (n + 1) (DSS.NKAlgebra.integ ρ 0 f) := fun j hj μ => by
  rcases j with _ | j
  · exact coef_integ_zero ρ 0 f μ
  · rw [coef_integ]; simp [hf j (by omega) μ]

theorem Van.diagA {n : ℕ} {f : S ρ} (m : Bdd) (hf : Van n f) : Van n (DSS.NKAlgebra.diagA m f) := fun j hj μ => by
  rw [coef_diagA]; simp [hf j hj μ]

theorem Van.Bop {n : ℕ} {f : S ρ} (ω : ℂ) (hf : Van (n + 1) f) : Van n (DSS.NKAlgebra.Bop ρ 0 ω f) := fun j hj μ => by
  unfold DSS.NKAlgebra.Bop
  rw [ContinuousLinearMap.comp_apply, coef_shiftDown, coef_diagA]
  simp [hf (j + 1) (by omega) μ]

/-- `Van n f` means `f = u^n h` (so a multiple of anything is again of order `n`). -/
theorem Van.eq_mul {n : ℕ} {f : S ρ} (hf : Van n f) : ∃ h : S ρ, f = uEl ρ ^ n * h := by
  induction n generalizing f with
  | zero => exact ⟨f, by simp⟩
  | succ n ih =>
    have h1 : f = uEl ρ * DSS.NKAlgebra.shiftDown ρ 0 f := by
      rw [uEl_mul]
      refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
      rcases j with _ | j
      · rw [coef_uMul_zero]; exact (hf 0 (by omega) μ)
      · rw [coef_uMul_succ, coef_shiftDown]
    obtain ⟨h, hh⟩ := ih hf.shiftDown
    exact ⟨h, by rw [h1, hh, pow_succ]; ring⟩

theorem van_pow_mul (n : ℕ) (h : S ρ) : Van n (uEl ρ ^ n * h) := by
  induction n generalizing h with
  | zero => exact Van.zero_order _
  | succ n ih =>
    have : uEl ρ ^ (n + 1) * h = uMul (uEl ρ ^ n * h) := by rw [← uEl_mul]; ring
    rw [this]
    exact (ih h).uMul

theorem Van.mul {n : ℕ} {f : S ρ} (g : S ρ) (hf : Van n f) : Van n (g * f) := by
  obtain ⟨h, rfl⟩ := hf.eq_mul
  have : g * (uEl ρ ^ n * h) = uEl ρ ^ n * (g * h) := by ring
  rw [this]; exact van_pow_mul n _

theorem Van.uEl_mul {n : ℕ} {f : S ρ} (hf : Van n f) : Van (n + 1) (uEl ρ * f) := by
  rw [DSS.NKAlgebra.uEl_mul]; exact hf.uMul

theorem van_all {f : S ρ} (h : ∀ n, Van n f) : f = 0 :=
  Alg.ext_coef fun ⟨j, μ⟩ => by simpa using h (j + 1) j (by omega) μ

/-- `exp a − exp b` has the order of `a − b`. -/
theorem Van.exp_sub {n : ℕ} {a b : S ρ} (h : Van n (a - b)) :
    Van n (NormedSpace.exp a - NormedSpace.exp b) := by
  have hs := (NormedSpace.exp_series_hasSum_exp' (𝕂 := ℂ) a).sub (NormedSpace.exp_series_hasSum_exp' (𝕂 := ℂ) b)
  have hterm : ∀ N : ℕ, Van n (∑ i ∈ Finset.range N, ((i.factorial : ℂ)⁻¹ • a ^ i - (i.factorial : ℂ)⁻¹ • b ^ i)) := by
    intro N
    induction N with
    | zero => simp [Van]
    | succ N ih =>
      rw [Finset.sum_range_succ]
      refine ih.add ?_
      rw [← smul_sub]
      obtain ⟨q, hq⟩ := sub_dvd_pow_sub_pow a b N
      rw [hq]
      exact (h.mul q).smul _ |>.mono le_rfl |> fun h' => by simpa [mul_comm] using h'
  have hlim := hs.tendsto_sum_nat
  exact (van_closed (ρ := ρ) n).mem_of_tendsto hlim (Filter.Eventually.of_forall hterm)


theorem Van.Phi_sub (e : ℝ) (ω : ℂ) (Y : S ρ) {n : ℕ} {E E' : S ρ} (h : Van n (E - E')) :
    Van (n + 1) (Phi ρ e ω Y E - Phi ρ e ω Y E') := by
  have hI : Van (n + 1) ((1 / 2 : ℂ) • DSS.NKAlgebra.integ ρ 0 E - (1 / 2 : ℂ) • DSS.NKAlgebra.integ ρ 0 E') := by
    rw [← smul_sub, ← map_sub]; exact (h.integ).smul _
  have hc : Van (n + 1) (cOf ρ E - cOf ρ E') := Van.exp_sub hI
  have hW : Van (n + 1) (Wof ρ Y E - Wof ρ Y E') := by
    unfold Wof; rw [← sub_mul, mul_comm]; exact Van.mul Y hc
  have hZ : Van n (Zof ρ ω Y E - Zof ρ ω Y E') := by
    unfold Zof; rw [← map_sub]; exact Van.Bop ω hW
  have hZ2 : Van n (Zof ρ ω Y E * Zof ρ ω Y E - Zof ρ ω Y E' * Zof ρ ω Y E') := by
    have : Zof ρ ω Y E * Zof ρ ω Y E - Zof ρ ω Y E' * Zof ρ ω Y E' =
        (Zof ρ ω Y E + Zof ρ ω Y E') * (Zof ρ ω Y E - Zof ρ ω Y E') := by ring
    rw [this]; exact Van.mul _ hZ
  have hP : Van (n + 1) (Pof ρ e ω Y E - Pof ρ e ω Y E') := by
    have : Pof ρ e ω Y E - Pof ρ e ω Y E' = ((1 / 2 : ℂ) * e) • (uEl ρ * (Zof ρ ω Y E * Zof ρ ω Y E -
        Zof ρ ω Y E' * Zof ρ ω Y E')) := by
      unfold Pof; rw [mul_sub]; module
    rw [this]; exact (Van.uEl_mul hZ2).smul _
  have hQ : Van n (E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E')) := by
    have : E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E') =
        (Pof ρ e ω Y E - E - E') * (E - E') + E' * (Pof ρ e ω Y E - Pof ρ e ω Y E') := by ring
    rw [this]
    exact (Van.mul _ h).add ((Van.mul _ (hP.mono (Nat.le_succ n))))
  have hU : Van (n + 1) (uEl ρ * (E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E'))) := Van.uEl_mul hQ
  have : Phi ρ e ω Y E - Phi ρ e ω Y E' = DSS.NKAlgebra.Hop ρ 0 e ((Pof ρ e ω Y E - Pof ρ e ω Y E') +
      (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E')))) := by
    unfold Phi; rw [← map_sub]; congr 1; simp only [mul_sub, smul_sub]; abel
  rw [this]
  exact Van.diagA _ (hP.add (hU.smul _))

/-- **The fixed point is unique** (the note's remark in §6: the coefficient of `u^j` in `E` is given by those of lower
powers). -/
theorem Phi_unique (e : ℝ) (ω : ℂ) (Y : S ρ) {E E' : S ρ} (h : E = Phi ρ e ω Y E) (h' : E' = Phi ρ e ω Y E') :
    E = E' := by
  have : ∀ n, Van n (E - E') := by
    intro n
    induction n with
    | zero => exact Van.zero_order _
    | succ n ih => have := ih.Phi_sub e ω Y; rwa [← h, ← h'] at this
  exact sub_eq_zero.1 (van_all this)

theorem existsUnique_of_exists (e : ℝ) (ω : ℂ) (Y : S ρ) (h : ∃ E, E = Phi ρ e ω Y E) :
    ∃! E, E = Phi ρ e ω Y E := by
  obtain ⟨E, hE⟩ := h
  exact ⟨E, hE, fun E' hE' => Phi_unique e ω Y hE' hE⟩

end DSS.NKAlgebra
