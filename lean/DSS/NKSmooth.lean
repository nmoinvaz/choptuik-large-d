import DSS.NKReal

/-!
# Smoothness in `θ` of every zero at `D = ∞` (proof/A_all.md §2, Lemma 1; proof/FORMAL.md row 65; #1329)

`Alg.emb` is the inclusion `𝒜_w ⊂ 𝒜_{w'}` of the algebras of two weights `w' ≤ w`: a ring homomorphism that keeps every
coefficient. With `w = ρ^j (1+|μ|)^k`, `w' = ρ^j`, it says which elements of `𝒜` have `Σ |Y_{jμ}| ρ^j (1+|μ|)^k < ∞`.

The note's bootstrap (§2, Lemma 1): `Y = A(cZ)` with `A` gaining one power of `(1+|μ|)^{-1}`, and `c, W, Z` in the same
weight as `Y`. At `e = 0` (`E = Y²/2`) the multiplier of `A` is `1/(2j+1+iμω)`, so the bootstrap closes at the radius `ρ`
itself: `regAll_of_zero`: **for every zero of `F` at `D = ∞`, `Y` has finite norm with every weight `(1+|μ|)^k`**, with no
hypothesis (`ω` real, nonzero). `contDiff_evT_theta`: then `θ ↦ y(u, θ)` is `C^∞` for `‖u‖ ≤ ρ`.

At `e > 0` the multiplier of `A_e` is `(1+e(2j+1))/(2j+1+iμω)`, which has no gain uniform in `j`, so the same argument
needs the interior radii `ρ' < ρ` and `E` in the weighted algebra (the contraction of `Φ` in each weight): not done here.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open UniformSpace

/-- `C^∞`. -/
local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)

section Emb

variable {w w' : Idx → ℝ} [Weight w] [Weight w']

/-- The identity of the finitely supported families, as a ring homomorphism from the weight `w` to the weight `w'`. -/
noncomputable def Fin1.idRH (w w' : Idx → ℝ) : Fin1 w →+* Fin1 w' := RingHom.id (AddMonoidAlgebra ℂ Idx)

theorem Fin1.cf_idRH (f : Fin1 w) : (Fin1.idRH w w' f).cf = f.cf := rfl

theorem Fin1.norm_idRH_le (hle : ∀ p, w' p ≤ w p) (f : Fin1 w) : ‖Fin1.idRH w w' f‖ ≤ ‖f‖ := by
  rw [Fin1.norm_def, Fin1.norm_def, Fin1.cf_idRH]
  refine Finset.sum_le_sum fun p _ => ?_
  exact mul_le_mul_of_nonneg_left (hle p) (norm_nonneg _)

theorem Fin1.continuous_idRH (hle : ∀ p, w' p ≤ w p) : Continuous (Fin1.idRH w w') :=
  AddMonoidHomClass.continuous_of_bound (Fin1.idRH w w') 1 fun f => by
    simpa using Fin1.norm_idRH_le hle f

/-- **The inclusion of the algebra of the weight `w` in that of `w' ≤ w`**: a ring homomorphism keeping every coefficient. -/
noncomputable def Alg.emb (hle : ∀ p, w' p ≤ w p) : Alg w →+* Alg w' :=
  Completion.mapRingHom (Fin1.idRH w w') (Fin1.continuous_idRH hle)

theorem Alg.emb_coe (hle : ∀ p, w' p ≤ w p) (g : Fin1 w) : Alg.emb hle (g : Alg w) = ((Fin1.idRH w w' g : Fin1 w') : Alg w') :=
  Completion.mapRingHom_coe (Fin1.continuous_idRH hle) g

theorem Alg.continuous_emb (hle : ∀ p, w' p ≤ w p) : Continuous (Alg.emb hle) := Completion.continuous_map

theorem Alg.coef_emb (hle : ∀ p, w' p ≤ w p) (f : Alg w) (p : Idx) : Alg.coef p (Alg.emb hle f) = Alg.coef p f := by
  refine Alg.induction_on (motive := fun f => Alg.coef p (Alg.emb hle f) = Alg.coef p f) ?_ f fun g => ?_
  · exact isClosed_eq ((Alg.coef p).continuous.comp (Alg.continuous_emb hle)) (Alg.coef p).continuous
  · rw [Alg.emb_coe, Alg.coef_coe, Alg.coef_coe, Fin1.cf_idRH]

theorem Alg.norm_emb_le (hle : ∀ p, w' p ≤ w p) (f : Alg w) : ‖Alg.emb hle f‖ ≤ ‖f‖ := by
  refine Alg.induction_on (motive := fun f => ‖Alg.emb hle f‖ ≤ ‖f‖) ?_ f fun g => ?_
  · exact isClosed_le (continuous_norm.comp (Alg.continuous_emb hle)) continuous_norm
  · rw [Alg.emb_coe, Alg.norm_ofFin, Alg.norm_ofFin]
    exact Fin1.norm_idRH_le hle g

end Emb

section OfCoeff

variable {w : Idx → ℝ} [Weight w]

/-- **An element with given coefficients**: if `Σ |c_p| w_p < ∞` there is `f ∈ 𝒜_w` with `f_p = c_p`. -/
theorem Alg.exists_ofCoeff (c : Idx → ℂ) (hc : Summable fun p => ‖c p‖ * w p) : ∃ f : Alg w, ∀ p, Alg.coef p f = c p := by
  have hs : Summable fun p => ((Fin1.single p (c p) : Fin1 w) : Alg w) :=
    Summable.of_norm (by
      refine hc.congr fun p => ?_
      rw [Alg.norm_ofFin, Fin1.norm_single])
  refine ⟨∑' p, ((Fin1.single p (c p) : Fin1 w) : Alg w), fun q => ?_⟩
  rw [(Alg.coef q).map_tsum hs]
  simp only [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
  rw [tsum_eq_single q]
  · simp
  · intro p hp
    simp [hp]

end OfCoeff

section Reg

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem wt_le (k : ℕ) : ∀ p, wt ρ 0 p ≤ wt ρ k p := fun p => by
  have hρ := Fact.out (p := 0 < ρ)
  simp only [wt_apply, pow_zero, mul_one]
  have h1 : (1 : ℝ) ≤ (1 + |(p.2 : ℝ)|) ^ k := one_le_pow₀ (by linarith [abs_nonneg (p.2 : ℝ)])
  nlinarith [pow_pos hρ p.1]

/-- The inclusion of the algebra of weight `ρ^j (1+|μ|)^k` in the note's algebra. -/
noncomputable def embK (k : ℕ) : Sp ρ k →+* S ρ := Alg.emb (wt_le k)

theorem coef_embK (k : ℕ) (f : Sp ρ k) (p : Idx) : Alg.coef p (embK k f) = Alg.coef p f := Alg.coef_emb _ f p

theorem embK_smul (k : ℕ) (a : ℂ) (f : Sp ρ k) : embK k (a • f) = a • embK k f :=
  Alg.ext_coef fun p => by simp [coef_embK]

theorem embK_integ (k : ℕ) (f : Sp ρ k) : embK k (integ ρ k f) = integ ρ 0 (embK k f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rcases j with _ | j
  · rw [coef_embK, coef_integ_zero, coef_integ_zero]
  · rw [coef_embK, coef_integ, coef_integ, coef_embK]

theorem embK_Bop (k : ℕ) {ω : ℂ} (hω : ω.re ≠ 0) (f : Sp ρ k) : embK k (Bop ρ k ω f) = Bop ρ 0 ω (embK k f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_embK, coef_Bop ρ k ω hω, coef_Bop ρ 0 ω hω, coef_embK]

theorem embK_exp (k : ℕ) (a : Sp ρ k) : embK k (NormedSpace.exp a) = NormedSpace.exp (embK k a) :=
  NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (embK k) (Alg.continuous_emb _) a
    ((NormedSpace.expSeries_radius_eq_top ℂ (Sp ρ k)).symm ▸ edist_lt_top _ _)

/-- `c = exp(½∫E)` in the weight `k`. -/
noncomputable def cK (k : ℕ) (E : Sp ρ k) : Sp ρ k := NormedSpace.exp ((1 / 2 : ℂ) • integ ρ k E)

theorem embK_cK (k : ℕ) (E : Sp ρ k) : embK k (cK k E) = cOf ρ (embK k E) := by
  unfold cK cOf
  rw [embK_exp, embK_smul, embK_integ]

/-- Every power of `(1+|μ|)` is finite for `Y`: `Y` is in the image of each weighted algebra. -/
def RegAll (Y : S ρ) : Prop := ∀ k : ℕ, ∃ Yk : Sp ρ k, embK k Yk = Y

theorem gain_bound {ω : ℝ} (hω : ω ≠ 0) (j : ℕ) (μ : ℤ) :
    (1 + |(μ : ℝ)|) * ‖(1 : ℂ) / ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ))‖ ≤ 1 + 1 / |ω| := by
  have hω0 : 0 < |ω| := abs_pos.2 hω
  set D := ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)) with hD
  have h1 : (1 : ℝ) ≤ ‖D‖ := by
    have := Complex.abs_re_le_norm D
    have hre : D.re = 2 * (j : ℝ) + 1 := by simp [hD]
    rw [hre, abs_of_pos (by positivity)] at this
    linarith [(Nat.cast_nonneg j : (0 : ℝ) ≤ j)]
  have h2 : |(μ : ℝ)| * |ω| ≤ ‖D‖ := by
    have := Complex.abs_im_le_norm D
    have him : D.im = (μ : ℝ) * ω := by simp [hD]
    rwa [him, abs_mul] at this
  rw [norm_div, norm_one]
  have hpos : 0 < ‖D‖ := by linarith
  rw [mul_one_div, div_le_iff₀ hpos]
  have h3 : 1 / |ω| * ‖D‖ ≥ |(μ : ℝ)| := by
    rw [ge_iff_le, ← sub_nonneg]
    have : 1 / |ω| * ‖D‖ - |(μ : ℝ)| = (‖D‖ - |(μ : ℝ)| * |ω|) / |ω| := by field_simp
    rw [this]; exact div_nonneg (by linarith) hω0.le
  nlinarith

/-- **One step of the bootstrap at `e = 0`**: if `Y = A(cZ)` and `Y` has the weight `k`, it has the weight `k + 1`. -/
theorem reg_succ {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ}
    (hY : Y = Aop ρ 0 0 (ω : ℂ) (Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y))) (k : ℕ) (hk : ∃ Yk : Sp ρ k, embK k Yk = Y) :
    ∃ Yk' : Sp ρ (k + 1), embK (k + 1) Yk' = Y := by
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  obtain ⟨Yk, hYk⟩ := hk
  set Ek : Sp ρ k := (1 / 2 : ℂ) • (Yk * Yk) with hEk
  have hE : embK k Ek = Efix ρ 0 (ω : ℂ) Y := by
    rw [Efix_zero, hEk, embK_smul, map_mul, hYk]
  set Wk : Sp ρ k := cK k Ek * Yk with hWk
  set Zk : Sp ρ k := Bop ρ k (ω : ℂ) Wk with hZk
  set Gk : Sp ρ k := cK k Ek * Zk with hGk
  have hG : embK k Gk = Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y) := by
    unfold Gof Zof Wof
    rw [hGk, hZk, hWk, map_mul, embK_cK, embK_Bop k hωre, map_mul, embK_cK, hE, hYk]
  have hcoef : ∀ j μ, Alg.coef (j, μ) Y = 1 / ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)) * Alg.coef (j, μ) Gk := by
    intro j μ
    have h := congrArg (Alg.coef (j, μ)) hY
    rw [coef_Aop ρ 0 0 (ω : ℂ) hωre, ← hG, coef_embK] at h
    simpa using h
  set c : Idx → ℂ := fun p => 1 / ((2 * (p.1 : ℂ) + 1) + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p Gk with hc
  have hsum : Summable fun p : Idx => ‖c p‖ * wt ρ (k + 1) p := by
    refine Summable.of_nonneg_of_le (fun p => by have := (Weight.pos (w := wt ρ (k + 1)) p); positivity) (fun p => ?_)
      ((Alg.summable_coef Gk).mul_left (1 + 1 / |ω|))
    have hw : wt ρ (k + 1) p = wt ρ k p * (1 + |(p.2 : ℝ)|) := by
      simp only [wt_apply]; ring
    have hb := gain_bound hω p.1 p.2
    rw [hw, hc]
    simp only [norm_mul]
    have hw0 : 0 ≤ wt ρ k p := (Weight.pos (w := wt ρ k) p).le
    calc ‖(1 : ℂ) / ((2 * (p.1 : ℂ) + 1) + Complex.I * (p.2 : ℂ) * (ω : ℂ))‖ * ‖Alg.coef p Gk‖ * (wt ρ k p * (1 + |(p.2 : ℝ)|))
        = ((1 + |(p.2 : ℝ)|) * ‖(1 : ℂ) / ((2 * (p.1 : ℂ) + 1) + Complex.I * (p.2 : ℂ) * (ω : ℂ))‖) * (‖Alg.coef p Gk‖ * wt ρ k p) := by ring
      _ ≤ (1 + 1 / |ω|) * (‖Alg.coef p Gk‖ * wt ρ k p) :=
          mul_le_mul_of_nonneg_right hb (mul_nonneg (norm_nonneg _) hw0)
  obtain ⟨Yk', hYk'⟩ := Alg.exists_ofCoeff (w := wt ρ (k + 1)) c hsum
  refine ⟨Yk', Alg.ext_coef fun ⟨j, μ⟩ => ?_⟩
  rw [coef_embK, hYk', hcoef j μ]

/-- **For a zero of `F` at `D = ∞` (`e = 0`), `Y` has finite norm with every weight `(1+|μ|)^k`.** -/
theorem regAll_of_zero {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ 0 (Y, (ω : ℂ))).1 = 0) : RegAll Y := by
  have hY : Y = Aop ρ 0 0 (ω : ℂ) (Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y)) := sub_eq_zero.1 hz
  intro k
  induction k with
  | zero => exact ⟨Y, Alg.ext_coef fun p => coef_embK 0 Y p⟩
  | succ k ih => exact reg_succ hω hY k ih

theorem contDiff_ofReal' : ContDiff ℝ C∞ (fun t : ℝ => (t : ℂ)) := Complex.ofRealCLM.contDiff

theorem contDiff_cexp_real (c : ℂ) : ContDiff ℝ C∞ (fun t : ℝ => Complex.exp (c * (t : ℂ))) :=
  Complex.contDiff_exp.comp (contDiff_const.mul contDiff_ofReal')

theorem iteratedDeriv_cexp_real (c : ℂ) (n : ℕ) :
    iteratedDeriv n (fun t : ℝ => Complex.exp (c * (t : ℂ))) = fun t : ℝ => c ^ n * Complex.exp (c * (t : ℂ)) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [iteratedDeriv_succ, ih]
    funext t
    have h : HasDerivAt (fun t : ℝ => c ^ n * Complex.exp (c * (t : ℂ))) (c ^ n * (Complex.exp (c * (t : ℂ)) * c)) t := by
      have h1 : HasDerivAt (fun t : ℝ => c * (t : ℂ)) c t := by
        simpa using ((hasDerivAt_id (t : ℝ)).ofReal_comp).const_mul c
      exact (h1.cexp).const_mul (c ^ n)
    rw [h.deriv]; ring

theorem norm_cexp_I_mul (μ : ℤ) (t : ℝ) : ‖Complex.exp ((Complex.I * (μ : ℂ)) * (t : ℂ))‖ = 1 := by
  exact norm_exp_I μ t

/-- **`θ ↦ y(u, θ)` is `C^∞` for every zero at `D = ∞`** (`‖u‖ ≤ ρ`): from `RegAll` and the term-by-term derivatives. -/
theorem contDiff_evT_theta {Y : S ρ} (hY : RegAll Y) {u : ℂ} (hu : ‖u‖ ≤ ρ) :
    ContDiff ℝ C∞ (fun θ : ℝ => evT u θ Y) := by
  have hρ := Fact.out (p := 0 < ρ)
  have hform : ∀ p : Idx, (fun θ : ℝ => Alg.coef p Y * chi u θ p) =
      fun θ : ℝ => (Alg.coef p Y * u ^ p.1) * Complex.exp ((Complex.I * (p.2 : ℂ)) * (θ : ℂ)) := fun p => by
    funext θ; unfold chi; ring
  have hterm : ∀ p : Idx, ContDiff ℝ C∞ (fun θ : ℝ => Alg.coef p Y * chi u θ p) := fun p => by
    rw [hform p]
    exact contDiff_const.mul (contDiff_cexp_real _)
  have hb : ∀ (n : ℕ) (p : Idx) (θ : ℝ), ‖iteratedFDeriv ℝ n (fun θ : ℝ => Alg.coef p Y * chi u θ p) θ‖ ≤
      ‖Alg.coef p Y‖ * ‖u‖ ^ p.1 * (1 + |(p.2 : ℝ)|) ^ n := fun n p θ => by
    rw [hform p, norm_iteratedFDeriv_eq_norm_iteratedDeriv,
      iteratedDeriv_const_mul _ ((contDiff_cexp_real _).contDiffAt.of_le (by exact_mod_cast (le_top : (n : ℕ∞) ≤ ⊤))), iteratedDeriv_cexp_real]
    simp only [norm_mul, norm_pow, Complex.norm_I, one_mul, Complex.norm_intCast, norm_cexp_I_mul, mul_one]
    have h1 : |(p.2 : ℝ)| ^ n ≤ (1 + |(p.2 : ℝ)|) ^ n :=
      pow_le_pow_left₀ (abs_nonneg _) (by linarith) n
    exact mul_le_mul_of_nonneg_left h1 (by positivity)
  refine contDiff_tsum (v := fun n p => ‖Alg.coef p Y‖ * ρ ^ p.1 * (1 + |(p.2 : ℝ)|) ^ n) hterm (fun n _ => ?_)
    (fun n p θ _ => (hb n p θ).trans ?_)
  · obtain ⟨Yk, hYk⟩ := hY n
    have := Alg.summable_coef Yk
    refine this.congr fun p => ?_
    rw [← hYk, coef_embK]
    simp only [wt_apply]; ring
  · refine mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) hu _)
      (norm_nonneg _)) (by positivity)

theorem fields_emb {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (k : ℕ) (Yk : Sp ρ k) (hYk : embK k Yk = Y) :
    embK k ((1 / 2 : ℂ) • (Yk * Yk)) = Efix ρ 0 (ω : ℂ) Y ∧
    embK k (cK k ((1 / 2 : ℂ) • (Yk * Yk))) = cOf ρ (Efix ρ 0 (ω : ℂ) Y) ∧
    embK k (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Yk) = Wof ρ Y (Efix ρ 0 (ω : ℂ) Y) ∧
    embK k (Bop ρ k (ω : ℂ) (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Yk)) = Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y) ∧
    embK k (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Bop ρ k (ω : ℂ) (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Yk)) =
      Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y) := by
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hE : embK k ((1 / 2 : ℂ) • (Yk * Yk)) = Efix ρ 0 (ω : ℂ) Y := by
    rw [Efix_zero, embK_smul, map_mul, hYk]
  have hc : embK k (cK k ((1 / 2 : ℂ) • (Yk * Yk))) = cOf ρ (Efix ρ 0 (ω : ℂ) Y) := by rw [embK_cK, hE]
  have hW : embK k (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Yk) = Wof ρ Y (Efix ρ 0 (ω : ℂ) Y) := by
    unfold Wof; rw [map_mul, hc, hYk]
  have hZ : embK k (Bop ρ k (ω : ℂ) (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Yk)) =
      Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y) := by
    unfold Zof; rw [embK_Bop k hωre, hW]
  refine ⟨hE, hc, hW, hZ, ?_⟩
  unfold Gof; rw [map_mul, hc, hZ]

/-- At `e = 0`, with `Y` of every weight, so are `E = Y²/2`, `c`, `W = cY`, `Z = B(ω)W` and `G = cZ`. -/
theorem regAll_fields {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hY : RegAll Y) :
    RegAll (Efix ρ 0 (ω : ℂ) Y) ∧ RegAll (cOf ρ (Efix ρ 0 (ω : ℂ) Y)) ∧ RegAll (Wof ρ Y (Efix ρ 0 (ω : ℂ) Y)) ∧
      RegAll (Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y)) ∧ RegAll (Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y)) := by
  have key : ∀ k, ∃ Yk : Sp ρ k, embK k Yk = Y := hY
  refine ⟨fun k => ?_, fun k => ?_, fun k => ?_, fun k => ?_, fun k => ?_⟩ <;> obtain ⟨Yk, hYk⟩ := key k <;>
    obtain ⟨h1, h2, h3, h4, h5⟩ := fields_emb hω k Yk hYk
  exacts [⟨_, h1⟩, ⟨_, h2⟩, ⟨_, h3⟩, ⟨_, h4⟩, ⟨_, h5⟩]

/-- **Smoothness in `θ` of the solution at `D = ∞`**: for every zero `(Y, ω)` of `F` at `e = 0` (`ω` real, nonzero), `y(u, ·)`
and `z(u, ·)` are `C^∞` for `‖u‖ ≤ ρ`, with no hypothesis. -/
theorem smooth_of_zero_inf {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ 0 (Y, (ω : ℂ))).1 = 0) {u : ℂ} (hu : ‖u‖ ≤ ρ) :
    ContDiff ℝ C∞ (fun θ : ℝ => evT u θ Y) ∧ ContDiff ℝ C∞ (fun θ : ℝ => evT u θ (Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y))) :=
  have hY := regAll_of_zero hω hz
  ⟨contDiff_evT_theta hY hu, contDiff_evT_theta (regAll_fields hω hY).2.2.2.1 hu⟩

/-- **A real zero at `D = ∞` is smooth in `θ`**: a `RealSolution` at `e = 0` that is a zero of `F` has `y(u, ·)`, `z(u, ·)` of
class `C^∞` for `‖u‖ ≤ ρ`. -/
theorem smooth_of_realSolution_inf {x : EOdd ρ} (h : RealSolution ρ 0 x) (hz : Fodd ρ 0 (parityPres 0) x = 0) {u : ℂ}
    (hu : ‖u‖ ≤ ρ) :
    ∃ (ω : ℝ) (Y : S ρ), ω ≠ 0 ∧ thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) ∧
      ContDiff ℝ C∞ (fun θ : ℝ => evT u θ Y) ∧
      ContDiff ℝ C∞ (fun θ : ℝ => evT u θ (Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y))) := by
  obtain ⟨ω, Y, E, hω, hx, -⟩ := h
  refine ⟨ω, Y, hω, hx, ?_⟩
  have hF1 : (Fmap ρ 0 (Y, (ω : ℂ))).1 = 0 := by
    have h1 : (Fx ρ 0 (x : XP ρ)) = 0 := congrArg Subtype.val hz
    have h2 : thetaX ρ (Fx ρ 0 (x : XP ρ)) = Fmap ρ 0 (thetaX ρ (x : XP ρ)) := by simp [Fx]
    rw [h1, map_zero, hx] at h2
    simpa using congrArg Prod.fst h2.symm
  exact smooth_of_zero_inf hω hF1 hu

end Reg

end DSS.NKAlgebra
