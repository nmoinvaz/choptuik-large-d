import DSS.NKMajorantFix
import DSS.NKMajorantGrow
import DSS.NKMap
import DSS.NKField
import DSS.NKFieldWF
import DSS.NKHypCurv2

/-!
# The majorant of `X′K` at a node, from the field's majorant (`nk_point.py` `grow`, `slope`, `curvature`; #1329, leancurv3, proof/FORMAL.md rows 125 to 130)

`NKHypCurv2.hcurv_of_majorant` (row 122) takes the majorant of `gK = X′K` at the nodes as the hypothesis `hmaj`. This file builds it.

* **Rules (row 125).** `hasMaj_clm`, `hasMaj_clm_self` (a continuous linear map), `hasMaj_tight0` (the zeroth coefficient may be `‖f x₀‖`), `hasMaj_linear` (`L (x₀ + h) = L x₀ + L h`), `hasMaj_congr`,
  `hasMaj_opfam`: for operators `Tₖ` with `‖Tₖ‖ ≤ ϑᵏ` and `T(z) = Σ zᵏ Tₖ` (strongly), `h ↦ T(δ h)(U h)` has the majorant `Σ_{i+j=k} ϑⁱ uⱼ` when `U` has `u` (`δ` a linear form of norm `≤ 1`).
* **The factors `A(ω)` and `B(ω)` (row 126).** `Tk`, `Tfam`: the multiplier `1/(1 + z g)`, `g = iμ/(a + iμω₀)`, `|g| ≤ 1/|Re ω₀|` (`norm_Tk_le`, `coef_Tfam`). `Aop_split`: `A_e(ω₀ + z) = A_e(ω₀) ∘ T(z)` with
  `a = 2j + 1`; `Bop_split`: `B(ω₀ + z) = T′(z) ∘ B(ω₀)` with `a = 2(j + 1)` (the multiplier is on the output index of `B`, so that the zeroth coefficient of `Z` is the norm `‖Z₀‖` and not `‖B‖ ‖W₀‖`).
  `hasMaj_Tfam`: `h ↦ T(δ h)(U h)` has `Σ ϑⁱ uⱼ`, `ϑ ≥ 1/|Re ω₀|`.
* **The chain (row 127).** `cOf_add`, `hasMaj_cfun` (`c = c₀ exp(½ ∫ d)`: `cSer`), `hasMaj_yfun` (`Y₀ + hY`: `ySer`), `hasMaj_zfun` (`Z = B(ω₀ + δ h) W`: `zSer`), `hasMaj_gfun` (`G = c Z`, zeroth coefficient `G₀`: `gSer`),
  `hasMaj_kfun` (`X′K = L (A_e(ω₀ + δ h) G)`: `kSer`, `‖L ∘ A_e(ω₀)‖ ≤ XA`). The sums at `t` (`cSer_sum`, `ySer_sum`, `vSer_sum`, `zSer_sum`, `gSer_sum`, `kSer_sum`) and `curvSer_sum_le`: the sum of the majorant
  `curvSer` at `t` is at most `XA k(t) G(t)` with `G = n["G"] + c z − n["c"] n["Z"]` of `grow` (`growG`), `curvSer_zero`: its zeroth coefficient is `XA G₀`.
* **The field (row 128).** `fieldF`, `fieldD`, `BallContr` (a hypothesis: `Φ(·; ω₀ + δ h, Y₀ + L h)` maps `B(E₀, ε)` into itself and is `q`-Lipschitz there, `q < 1`, for every `‖h‖ < t`: the `contr` of `FieldContr` on the ball),
  `fieldD_fix`, `field_majorant`: with `FMaj` (`NKMajorantFix`) the increment of the field has the majorant `eStar = supS (iterE (stepPhi n))`, whose sum at `t` is at most `D` when `grow`'s test `step(D) ≤ D` holds.
* **Item 3 (rows 129, 130).** `hasMaj_gK`: `y ↦ X′K` has the majorant `curvSer` on `‖h‖ < t` and the sum bound. `hcurv_of_nodes3`: `hcurv_of_majorant` without `hmaj`, `sq = curvSer`.

**What stays a hypothesis** (each is a named argument): `FMaj` of `fieldF` with `stepPhi n` (that the field's equation `Φ` is built from the rules of row 120 with exactly the coefficients of `grow`'s `step`); `BallContr`; the norms of the
center's fields `‖Y₀‖ ≤ n["Y"]`, `‖c₀‖ ≤ n["c"]`, `‖Z₀‖ ≤ n["Z"]`, `‖G₀‖ ≤ n["G"]`; `‖L ∘ A_e(ω₀)‖ ≤ XA`; `s1 ≤ curvSer … 1` (`slope`); `Sup`, `s0`, `harith`. At every node `ω` is real, `ω ≠ 0`, `w₀ ≤ |ω|`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKHypCurv3

open DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKAlgebra Finset
open scoped ENNReal NNReal

section Rules

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]

/-- **Continuous linear maps.** -/
theorem hasMaj_clm {B : Type*} [NormedAddCommGroup B] [NormedSpace ℂ B] [CompleteSpace B] {f : V → A} {x₀ : V} {t : ℝ} {s : ℕ → ℝ} (L : A →L[ℂ] B)
    (hf : HasMaj f x₀ t s) :
    ∃ p : FormalMultilinearSeries ℂ V B, (∀ k, ‖p k‖ ≤ ‖L‖ * s k) ∧ ∀ h : V, ‖h‖ < t → HasSum (fun k => p k fun _ => h) (L (f (x₀ + h))) := by
  obtain ⟨p, hp, hpf⟩ := hf
  refine ⟨fun k => L.compContinuousMultilinearMap (p k), fun k => ?_, fun h hh => ?_⟩
  · refine (L.norm_compContinuousMultilinearMap_le (p k)).trans ?_
    exact mul_le_mul_of_nonneg_left (hp k) (norm_nonneg _)
  · exact (hpf h hh).mapL L

/-- A continuous linear map of the algebra applied to a function with a majorant. -/
theorem hasMaj_clm_self {f : V → A} {x₀ : V} {t : ℝ} {s : ℕ → ℝ} (L : A →L[ℂ] A) (hf : HasMaj f x₀ t s) :
    HasMaj (fun x => L (f x)) x₀ t (fun k => ‖L‖ * s k) := by
  obtain ⟨p, hp, hpf⟩ := hasMaj_clm L hf
  exact ⟨p, hp, hpf⟩

/-- The zeroth coefficient of a majorant can be the norm of the value at the center. -/
theorem hasMaj_tight0 {f : V → A} {x₀ : V} {t : ℝ} {s : ℕ → ℝ} (ht : 0 < t) (hf : HasMaj f x₀ t s) :
    HasMaj f x₀ t (fun k => if k = 0 then ‖f x₀‖ else s k) := by
  obtain ⟨p, hp, hpf⟩ := hf
  refine ⟨p, fun k => ?_, hpf⟩
  by_cases hk : k = 0
  · subst hk
    simp only [ite_true]
    have h0 := hpf 0 (by simpa using ht)
    have h1 : ∀ k : ℕ, k ≠ 0 → p k (fun _ => (0 : V)) = 0 := fun k hk =>
      (p k).map_coord_zero ⟨0, Nat.pos_of_ne_zero hk⟩ rfl
    have h2 := hasSum_single (f := fun k => p k (fun _ => (0 : V))) 0 h1
    rw [add_zero] at h0
    have h3 : f x₀ = p 0 (fun _ => (0 : V)) := h0.unique h2
    have h4 : ‖p 0‖ = ‖p 0 (fun _ => (0 : V))‖ := by
      have : p 0 = ContinuousMultilinearMap.constOfIsEmpty ℂ (fun _ : Fin 0 => V) (p 0 (fun _ => (0 : V))) := by
        ext m'
        simp [Subsingleton.elim m' (fun _ => (0 : V))]
      conv_lhs => rw [this]
      rw [ContinuousMultilinearMap.norm_constOfIsEmpty]
    rw [h4, h3]
  · simpa [hk] using hp k

/-- **The linear function.** `L (x₀ + h) = L x₀ + L h`. -/
theorem hasMaj_linear (L : V →L[ℂ] A) (x₀ : V) (t : ℝ) :
    HasMaj L x₀ t (fun k => if k = 0 then ‖L x₀‖ else if k = 1 then ‖L‖ else 0) := by
  refine ⟨L.fpowerSeries x₀, fun k => ?_, fun h hh => ?_⟩
  · rcases k with _ | _ | k
    · simp [L.fpowerSeries_apply_zero]
    · simp [L.fpowerSeries_apply_one]
    · simp
  · exact (L.hasFPowerSeriesOnBall x₀).hasSum (by simp)


theorem cpow_delta (k n : ℕ) : cpow (fun j => if j = 1 then (1 : ℝ) else 0) k n = if n = k then 1 else 0 := by
  induction k generalizing n with
  | zero => simp [cpow]
  | succ k ih =>
    show cauchy _ (cpow _ k) n = _
    unfold cauchy
    rcases n with _ | m
    · simp
    · rw [Finset.sum_eq_single (1, m)]
      · simp only [ite_true, one_mul, ih]
        by_cases hmk : m = k <;> simp [hmk]
      · intro x hx hne
        have := mem_antidiagonal.1 hx
        by_cases h1 : x.1 = 1
        · exfalso; apply hne; ext <;> simp <;> omega
        · simp [h1]
      · intro hn; exfalso; apply hn; rw [mem_antidiagonal]; simp [add_comm]

theorem cauchy_delta (k : ℕ) (v : ℕ → ℝ) (n : ℕ) : cauchy (fun j => if j = k then (1 : ℝ) else 0) v n = if k ≤ n then v (n - k) else 0 := by
  unfold cauchy
  by_cases hk : k ≤ n
  · rw [Finset.sum_eq_single (k, n - k)]
    · simp [hk]
    · intro x hx hne
      by_cases h1 : x.1 = k
      · exfalso; apply hne; have := mem_antidiagonal.1 hx; ext <;> simp <;> omega
      · simp [h1]
    · intro hn; exfalso; apply hn; rw [mem_antidiagonal]; simp; omega
  · simp only [hk, ite_false]
    refine Finset.sum_eq_zero fun x hx => ?_
    have := mem_antidiagonal.1 hx
    have : x.1 ≠ k := by omega
    simp [this]


/-- **A family of operators in the displacement.** `T(z) = Σ zᵏ Tₖ` with `‖Tₖ‖ ≤ ϑᵏ` (strongly) and `z = δ h`, `‖δ‖ ≤ 1`: if `U` has the majorant `u`, then `h ↦ T(δ h)(U h)` has the
majorant `Σ_{i + j = k} ϑⁱ uⱼ` (the Cauchy product with the geometric series `1/(1 − ϑ t)`). -/
theorem hasMaj_opfam [NormOneClass A] (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1) (Tk : ℕ → A →L[ℂ] A) {ϑ t : ℝ} (hϑ : 0 ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1)
    (hTk : ∀ k, ‖Tk k‖ ≤ ϑ ^ k) (Tf : ℂ → A →L[ℂ] A)
    (hTf : ∀ z : ℂ, ‖z‖ < t → ∀ a : A, HasSum (fun k => z ^ k • Tk k a) (Tf z a))
    {U : V → A} {u : ℕ → ℝ} (hU : HasMaj U 0 t u) (hus : Summable (fun k => u k * t ^ k)) :
    HasMaj (fun h => Tf (δ h) (U h)) 0 t (cauchy (fun k => ϑ ^ k) u) := by
  have hu0 : ∀ k, 0 ≤ u k := by
    obtain ⟨p, hp, -⟩ := hU
    exact fun k => (norm_nonneg _).trans (hp k)
  have hδmaj : HasMaj (A := ℂ) δ 0 t (fun j => if j = 1 then 1 else 0) := by
    refine hasMaj_mono (hasMaj_linear δ 0 t) fun k => ?_
    rcases k with _ | _ | k <;> simp [hδ]
  have hsδ : Summable (fun j : ℕ => (if j = 1 then (1 : ℝ) else 0) * t ^ j) :=
    summable_of_ne_finset_zero (s := {1}) fun j hj => by simp at hj; simp [hj]
  have hdel : ∀ k, Summable (fun j : ℕ => (if j = k then (1 : ℝ) else 0) * t ^ j) := fun k =>
    summable_of_ne_finset_zero (s := {k}) fun j hj => by simp at hj; simp [hj]
  have hpow : ∀ k, HasMaj (A := ℂ) (fun x => δ x ^ k) 0 t (fun n => if n = k then 1 else 0) := fun k => by
    have := hasMaj_pow hδmaj hsδ k
    have e : cpow (fun j => if j = 1 then (1 : ℝ) else 0) k = fun n => if n = k then 1 else 0 := funext fun n => cpow_delta k n
    rw [e] at this
    exact this
  have hscal : ∀ k, HasMaj (A := A) (fun x => algebraMap ℂ A (δ x ^ k)) 0 t (fun n => if n = k then 1 else 0) := fun k => hasMaj_algebraMap (hpow k)
  have hT : ∀ k, HasMaj (fun x => Tk k (U x)) 0 t (fun n => ϑ ^ k * u n) := fun k =>
    hasMaj_mono (hasMaj_clm_self (Tk k) hU) fun n => mul_le_mul_of_nonneg_right (hTk k) (hu0 n)
  have hsT : ∀ k, Summable (fun n : ℕ => ϑ ^ k * u n * t ^ n) := fun k => by
    simpa only [mul_assoc] using hus.mul_left (ϑ ^ k)
  have hg : ∀ k, HasMaj (fun x => algebraMap ℂ A (δ x ^ k) * Tk k (U x)) 0 t (fun n => cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n) :=
    fun k => hasMaj_mul (hscal k) (hT k) (hdel k) (hsT k)
  -- the double series of the majorants
  have hsd : ∀ k n, 0 ≤ cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n * t ^ n := fun k n => by
    rw [cauchy_delta]; split_ifs
    · exact mul_nonneg (mul_nonneg (pow_nonneg hϑ _) (hu0 _)) (pow_nonneg ht.le _)
    · simp
  have hrow : ∀ k, HasSum (fun n => cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n * t ^ n) (ϑ ^ k * t ^ k * ∑' j, u j * t ^ j) := fun k => by
    rw [← hasSum_nat_add_iff' k]
    have h0 : ∑ i ∈ range k, cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) i * t ^ i = 0 :=
      Finset.sum_eq_zero fun i hi => by
        rw [cauchy_delta]; simp only [show ¬ k ≤ i by simpa using hi, ite_false, zero_mul]
    rw [h0, sub_zero]
    have := hus.hasSum.mul_left (ϑ ^ k * t ^ k)
    convert this using 1
    funext j
    rw [cauchy_delta]; simp only [Nat.le_add_left k j, ite_true, Nat.add_sub_cancel, pow_add]
    ring
  have hsum2 : Summable (fun nk : ℕ × ℕ => cauchy (fun j => if j = nk.1 then (1 : ℝ) else 0) (fun n => ϑ ^ nk.1 * u n) nk.2 * t ^ nk.2) := by
    refine (summable_prod_of_nonneg (fun nk => hsd nk.1 nk.2)).2 ⟨fun k => (hrow k).summable, ?_⟩
    have hr : ∀ k : ℕ, ∑' n, cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n * t ^ n = ϑ ^ k * t ^ k * ∑' j, u j * t ^ j := fun k => (hrow k).tsum_eq
    simp only [hr]
    refine ((summable_geometric_of_lt_one (mul_nonneg hϑ ht.le) hϑt).mul_right (∑' j, u j * t ^ j)).congr fun k => ?_
    rw [mul_pow]
  have hTs := hasMaj_tsum ht (f := fun k x => algebraMap ℂ A (δ x ^ k) * Tk k (U x)) (x₀ := (0 : V)) hg hsum2
  obtain ⟨p, hp, hpf⟩ := hTs
  have hsumeq : ∀ h : V, ‖h‖ < t → ∑' k, algebraMap ℂ A (δ h ^ k) * Tk k (U h) = Tf (δ h) (U h) := fun h hh => by
    have hz : ‖δ h‖ < t := by
      have h1 : ‖δ h‖ ≤ ‖h‖ := by simpa using (δ.le_opNorm h).trans (mul_le_mul_of_nonneg_right hδ (norm_nonneg h))
      exact h1.trans_lt hh
    have := hTf (δ h) hz (U h)
    simp only [Algebra.smul_def] at this
    exact this.tsum_eq
  have hmaj : HasMaj (fun h => Tf (δ h) (U h)) 0 t (fun n => ∑' k, cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n) := by
    refine ⟨p, hp, fun h hh => ?_⟩
    have := hpf h hh
    simp only [zero_add] at this ⊢
    rwa [hsumeq h hh] at this
  refine hasMaj_mono hmaj fun n => le_of_eq ?_
  have hsupp : ∀ k ∉ range (n + 1), cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n = 0 := fun k hk => by
    rw [cauchy_delta, ite_eq_right_iff]
    intro h; exfalso; exact hk (by simp; omega)
  rw [tsum_eq_sum hsupp]
  have hc : cauchy (fun k => ϑ ^ k) u n = ∑ k ∈ range (n + 1), ϑ ^ k * u (n - k) := by
    unfold cauchy
    rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  rw [hc]
  refine Finset.sum_congr rfl fun k hk => ?_
  rw [cauchy_delta]; simp only [show k ≤ n by simpa [Nat.lt_succ_iff] using hk, ite_true]

end Rules


section Ops

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The `k`-th operator of the expansion of `1/(1 + z g)`: the multiplier `(−g)ᵏ`, `g = iμ/(a + iμω₀)`. -/
noncomputable def Tk (a : Idx → ℝ) (ω₀ : ℂ) (k : ℕ) : S ρ →L[ℂ] S ρ := diagA ((-gg a ω₀) ^ k)

theorem norm_Tk_le {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω₀ : ℂ} (hω : ω₀.re ≠ 0) (k : ℕ) : ‖(Tk (ρ := ρ) a ω₀ k)‖ ≤ (1 / |ω₀.re|) ^ k := by
  unfold Tk
  refine (norm_diagA_le _).trans ?_
  refine (norm_pow_le _ _).trans ?_
  rw [norm_neg]
  exact pow_le_pow_left₀ (norm_nonneg _) (norm_gg_le a ha ω₀ hω) k

/-- `Σ zᵏ Tₖ`, the multiplier `1/(1 + z g)`. -/
noncomputable def Tfam (a : Idx → ℝ) (ω₀ : ℂ) (z : ℂ) : S ρ →L[ℂ] S ρ := ∑' k, z ^ k • Tk a ω₀ k

theorem hasSum_Tfam {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω₀ : ℂ} (hω : ω₀.re ≠ 0) {z : ℂ} (hz : ‖z‖ * (1 / |ω₀.re|) < 1) (f : S ρ) :
    HasSum (fun k => z ^ k • Tk (ρ := ρ) a ω₀ k f) (Tfam a ω₀ z f) := by
  have hs : Summable (fun k => z ^ k • Tk (ρ := ρ) a ω₀ k) := by
    refine Summable.of_norm_bounded (g := fun k => (‖z‖ * (1 / |ω₀.re|)) ^ k) (summable_geometric_of_lt_one (by positivity) hz) fun k => ?_
    rw [norm_smul, norm_pow, mul_pow]
    exact mul_le_mul_of_nonneg_left (norm_Tk_le ha hω k) (by positivity)
  have := hs.hasSum.mapL (ContinuousLinearMap.apply ℂ (S ρ) f)
  simpa [Tfam] using this

theorem coef_Tfam {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω₀ : ℂ} (hω : ω₀.re ≠ 0) {z : ℂ} (hz : ‖z‖ * (1 / |ω₀.re|) < 1) (f : S ρ) (p : Idx) :
    Alg.coef p (Tfam a ω₀ z f) = (1 + z * ggf a ω₀ p)⁻¹ * Alg.coef p f := by
  have h1 := (hasSum_Tfam ha hω hz f).mapL (Alg.coef (w := wt ρ 0) p)
  have hg : ‖z * ggf a ω₀ p‖ < 1 := by
    rw [norm_mul]
    have := norm_ggf_le a ha ω₀ hω p
    calc ‖z‖ * ‖ggf a ω₀ p‖ ≤ ‖z‖ * (1 / |ω₀.re|) := mul_le_mul_of_nonneg_left this (norm_nonneg _)
      _ < 1 := hz
  have h2 := (hasSum_geometric_of_norm_lt_one (by rw [norm_neg]; exact hg : ‖-(z * ggf a ω₀ p)‖ < 1)).mul_right (Alg.coef p f)
  have h3 : (fun k => (Alg.coef p) (z ^ k • Tk (ρ := ρ) a ω₀ k f)) = fun k => (-(z * ggf a ω₀ p)) ^ k * Alg.coef p f := by
    funext k
    simp only [Tk, map_smul, smul_eq_mul, coef_diagA]
    rw [BoundedContinuousFunction.coe_pow, Pi.pow_apply, BoundedContinuousFunction.coe_neg, Pi.neg_apply, gg_apply a ha ω₀ hω, neg_mul_eq_neg_mul, mul_pow]
    ring
  rw [h3] at h1
  have := h1.unique h2
  rw [this]
  congr 1
  rw [sub_neg_eq_add]


theorem re_add_ne {ω₀ z : ℂ} (hω : ω₀.re ≠ 0) (hz : ‖z‖ * (1 / |ω₀.re|) < 1) : (ω₀ + z).re ≠ 0 := by
  have hα : 0 < |ω₀.re| := abs_pos.2 hω
  have h1 : ‖z‖ < |ω₀.re| := by
    calc ‖z‖ = ‖z‖ * (1 / |ω₀.re|) * |ω₀.re| := by field_simp
      _ < 1 * |ω₀.re| := mul_lt_mul_of_pos_right hz hα
      _ = |ω₀.re| := one_mul _
  intro h0
  have h2 : |ω₀.re| ≤ ‖z‖ := by
    have := Complex.abs_re_le_norm z
    simp only [Complex.add_re] at h0
    have : z.re = -ω₀.re := by linarith
    rw [← abs_neg, ← this]; exact Complex.abs_re_le_norm z
  linarith

/-- `a + iμω ≠ 0` for `a > 0`. -/
theorem den_ne {a : ℝ} (ha : 0 < a) (μ : ℤ) {ω : ℂ} (hω : ω.re ≠ 0) : (a : ℂ) + Complex.I * (μ : ℂ) * ω ≠ 0 := fun h =>
  ha.ne' ((den_eq_zero_iff a ha.le μ ω hω).1 h).1

/-- `A_e(ω₀ + z) = A_e(ω₀) ∘ T(z)`. -/
theorem Aop_split (e : ℝ) {ω₀ z : ℂ} (hω : ω₀.re ≠ 0) (hz : ‖z‖ * (1 / |ω₀.re|) < 1) (f : S ρ) :
    Aop ρ 0 e (ω₀ + z) f = Aop ρ 0 e ω₀ (Tfam aA ω₀ z f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  have hre := re_add_ne hω hz
  rw [coef_Aop ρ 0 e (ω₀ + z) hre, coef_Aop ρ 0 e ω₀ hω, coef_Tfam aA_nonneg hω hz f (j, μ)]
  have hj : (0 : ℝ) < 2 * (j : ℝ) + 1 := by positivity
  have d1 := den_ne hj μ hω
  have d2 := den_ne hj μ hre
  unfold ggf aA
  push_cast at d1 d2 ⊢
  have e1 : ((2 * (j : ℂ) + 1) + Complex.I * μ * (ω₀ + z)) = ((2 * (j : ℂ) + 1) + Complex.I * μ * ω₀) + z * (Complex.I * μ) := by ring
  rw [e1] at d2 ⊢
  field_simp

/-- `B(ω₀ + z) = T'(z) ∘ B(ω₀)`, `T'` with `a = 2(j + 1)`. -/
theorem Bop_split {ω₀ z : ℂ} (hω : ω₀.re ≠ 0) (hz : ‖z‖ * (1 / |ω₀.re|) < 1) (f : S ρ) :
    Bop ρ 0 (ω₀ + z) f = Tfam (fun p : Idx => 2 * ((p.1 : ℝ) + 1)) ω₀ z (Bop ρ 0 ω₀ f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  have hre := re_add_ne hω hz
  have hB : ∀ p : Idx, 0 ≤ (fun p : Idx => 2 * ((p.1 : ℝ) + 1)) p := fun p => by simp only; positivity
  rw [coef_Bop ρ 0 (ω₀ + z) hre, coef_Tfam hB hω hz _ (j, μ), coef_Bop ρ 0 ω₀ hω]
  have hj : (0 : ℝ) < 2 * ((j : ℝ) + 1) := by positivity
  have d1 := den_ne hj μ hω
  have d2 := den_ne hj μ hre
  unfold ggf
  push_cast at d1 d2 ⊢
  have e1 : ((2 * ((j : ℂ) + 1)) + Complex.I * μ * (ω₀ + z)) = ((2 * ((j : ℂ) + 1)) + Complex.I * μ * ω₀) + z * (Complex.I * μ) := by ring
  rw [e1] at d2 ⊢
  field_simp

end Ops


section Series

/-- The majorant `c₀ exp(½ρ Σ eₖ tᵏ)` of `c = c₀ exp(I d)`. -/
noncomputable def cSer (c0 ρ : ℝ) (e : ℕ → ℝ) : ℕ → ℝ :=
  cauchy (fun k => if k = 0 then c0 else 0) (expMaj (fun j => ρ / 2 * e j))

/-- The majorant of `Y₀ + hY`. -/
def ySer (Y0 : ℝ) : ℕ → ℝ := fun k => if k = 0 then Y0 else if k = 1 then 1 else 0

/-- The majorant of `Z = B(ω₀ + δ) W`: `Σ ϑⁱ` times `(Z₀, w₁/ρ, w₂/ρ, …)`. -/
noncomputable def zSer (Z0 ρ ϑ : ℝ) (w : ℕ → ℝ) : ℕ → ℝ := cauchy (fun k => ϑ ^ k) (fun k => if k = 0 then Z0 else 1 / ρ * w k)

/-- The majorant of `G = c Z` with the zeroth coefficient `G₀`. -/
noncomputable def gSer (G0 : ℝ) (c z : ℕ → ℝ) : ℕ → ℝ := fun k => if k = 0 then G0 else cauchy c z k

/-- The majorant of `X′K`: `XA` times `Σ ϑⁱ` times `G`. -/
noncomputable def kSer (XA ϑ : ℝ) (g : ℕ → ℝ) : ℕ → ℝ := fun k => XA * cauchy (fun k => ϑ ^ k) g k

variable {e : ℕ → ℝ} {t : ℝ}

theorem cSer_sum {c0 ρ : ℝ} (he : ∀ k, 0 ≤ e k) (hρ : 0 ≤ ρ) (ht : 0 < t) (hes : Summable (fun k => e k * t ^ k)) :
    HasSum (fun k => cSer c0 ρ e k * t ^ k) (c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k)) := by
  have hs : ∀ k, 0 ≤ ρ / 2 * e k := fun k => mul_nonneg (by positivity) (he k)
  have hsum : Summable (fun k => ρ / 2 * e k * t ^ k) := by simpa only [mul_assoc] using hes.mul_left (ρ / 2)
  have h1 := hasSum_expMaj hs ht.le hsum
  have hc : HasSum (fun k => (if k = 0 then c0 else 0) * t ^ k) c0 := by
    have := hasSum_single (f := fun k => (if k = 0 then c0 else 0) * t ^ k) 0 (fun k hk => by simp [hk])
    simpa using this
  have := hasSum_cauchy hc.summable h1.summable
  rw [hc.tsum_eq, h1.tsum_eq] at this
  have e2 : ∑' k, ρ / 2 * e k * t ^ k = ρ / 2 * ∑' k, e k * t ^ k := by
    rw [← tsum_mul_left]; exact tsum_congr fun k => by ring
  rw [e2] at this
  exact this

theorem cSer_zero_ge {c0 ρ : ℝ} (hc0 : 0 ≤ c0) (he : ∀ k, 0 ≤ e k) (hρ : 0 ≤ ρ) (ht : 0 < t) (hes : Summable (fun k => e k * t ^ k)) :
    c0 ≤ cSer c0 ρ e 0 := by
  have hs : ∀ k, 0 ≤ ρ / 2 * e k := fun k => mul_nonneg (by positivity) (he k)
  have hsum : Summable (fun k => ρ / 2 * e k * t ^ k) := by simpa only [mul_assoc] using hes.mul_left (ρ / 2)
  have h1 := expMaj_summable hs ht.le hsum
  have h2 : Summable (fun n : ℕ => ((n.factorial : ℝ))⁻¹ * cpow (fun j => ρ / 2 * e j) n 0) := by
    have := h1.comp_injective (i := fun n : ℕ => (n, (0 : ℕ))) (fun a b h => by simpa using congrArg Prod.fst h)
    exact this.congr fun n => by simp [Function.comp]
  have h3 : (1 : ℝ) ≤ expMaj (fun j => ρ / 2 * e j) 0 := by
    unfold expMaj
    have := h2.le_tsum 0 (fun n _ => mul_nonneg (by positivity) (cpow_nonneg hs n 0))
    simpa [cpow] using this
  unfold cSer cauchy
  simp only [Finset.Nat.antidiagonal_zero, Finset.sum_singleton, ite_true]
  nlinarith

theorem ySer_sum (Y0 : ℝ) : HasSum (fun k => ySer Y0 k * t ^ k) (Y0 + t) := by
  have h1 := hasSum_single (f := fun k : ℕ => (if k = 0 then Y0 else 0) * t ^ k) 0 (fun k hk => by simp [hk])
  have h2 := hasSum_single (f := fun k : ℕ => (if k = 1 then (1 : ℝ) else 0) * t ^ k) 1 (fun k hk => by simp [hk])
  have := h1.add h2
  convert this using 1
  · funext k; by_cases h0 : k = 0
    · subst h0; simp [ySer]
    · by_cases h1 : k = 1
      · subst h1; simp [ySer]
      · simp [ySer, h0, h1]
  · simp

theorem vSer_sum {Z0 ρ : ℝ} {w : ℕ → ℝ} (hws : Summable (fun k => w k * t ^ k)) :
    HasSum (fun k => (if k = 0 then Z0 else 1 / ρ * w k) * t ^ k) (Z0 + 1 / ρ * ((∑' k, w k * t ^ k) - w 0)) := by
  have h1 := (hws.hasSum.mul_left (1 / ρ))
  have h2 := hasSum_single (f := fun k : ℕ => (if k = 0 then Z0 - 1 / ρ * w 0 else 0) * t ^ k) 0 (fun k hk => by simp [hk])
  have := h1.add h2
  convert this using 1
  · funext k; by_cases hk : k = 0
    · subst hk; simp
    · simp [hk]; ring
  · simp; ring

theorem zSer_sum {Z0 ρ ϑ : ℝ} (hϑ : 0 ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1) {w : ℕ → ℝ} (hws : Summable (fun k => w k * t ^ k)) :
    HasSum (fun k => zSer Z0 ρ ϑ w k * t ^ k) ((1 - ϑ * t)⁻¹ * (Z0 + 1 / ρ * ((∑' k, w k * t ^ k) - w 0))) := by
  have hg : HasSum (fun k => ϑ ^ k * t ^ k) (1 - ϑ * t)⁻¹ := by
    have := hasSum_geometric_of_lt_one (mul_nonneg hϑ ht.le) hϑt
    simpa [mul_pow] using this
  have hv := vSer_sum (Z0 := Z0) (ρ := ρ) hws
  have := hasSum_cauchy hg.summable hv.summable
  rw [hg.tsum_eq, hv.tsum_eq] at this
  exact this

theorem gSer_sum {G0 : ℝ} {c z : ℕ → ℝ} (hcs : Summable (fun k => c k * t ^ k)) (hzs : Summable (fun k => z k * t ^ k)) :
    HasSum (fun k => gSer G0 c z k * t ^ k) (G0 + ((∑' k, c k * t ^ k) * (∑' k, z k * t ^ k) - c 0 * z 0)) := by
  have h1 := hasSum_cauchy hcs hzs
  have h2 := hasSum_single (f := fun k : ℕ => (if k = 0 then G0 - c 0 * z 0 else 0) * t ^ k) 0 (fun k hk => by simp [hk])
  have := h1.add h2
  convert this using 1
  · funext k; by_cases hk : k = 0
    · subst hk; simp [gSer, cauchy]
    · simp [gSer, hk]
  · simp; ring

theorem kSer_sum {XA ϑ : ℝ} (hϑ : 0 ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1) {g : ℕ → ℝ} (hgs : Summable (fun k => g k * t ^ k)) :
    HasSum (fun k => kSer XA ϑ g k * t ^ k) (XA * ((1 - ϑ * t)⁻¹ * ∑' k, g k * t ^ k)) := by
  have hg : HasSum (fun k => ϑ ^ k * t ^ k) (1 - ϑ * t)⁻¹ := by
    have := hasSum_geometric_of_lt_one (mul_nonneg hϑ ht.le) hϑt
    simpa [mul_pow] using this
  have := (hasSum_cauchy hg.summable hgs).mul_left XA
  rw [hg.tsum_eq] at this
  convert this using 1
  funext k; simp only [kSer]; ring

end Series

section Chain

variable {ρ : ℝ} [Fact (0 < ρ)] {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]

noncomputable instance instNormOneS : NormOneClass (S ρ) := ⟨by
  have : (1 : S ρ) = ((1 : Fin1 (wt ρ 0)) : UniformSpace.Completion (Fin1 (wt ρ 0))) := (UniformSpace.Completion.coe_one _).symm
  show ‖(1 : S ρ)‖ = 1
  rw [this]
  erw [UniformSpace.Completion.norm_coe]
  exact norm_one⟩

/-- **The family `T(δ h)` of `A` and `B`.** -/
theorem hasMaj_Tfam {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω₀ : ℂ} (hω : ω₀.re ≠ 0) {ϑ t : ℝ} (hϑ : 1 / |ω₀.re| ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1)
    (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1) {U : V → S ρ} {u : ℕ → ℝ} (hU : HasMaj U 0 t u) (hus : Summable (fun k => u k * t ^ k)) :
    HasMaj (fun h => Tfam a ω₀ (δ h) (U h)) 0 t (cauchy (fun k => ϑ ^ k) u) := by
  have hα : 0 < |ω₀.re| := abs_pos.2 hω
  have hϑ0 : 0 ≤ ϑ := (by positivity : (0 : ℝ) ≤ 1 / |ω₀.re|).trans hϑ
  refine hasMaj_opfam δ hδ (Tk a ω₀) hϑ0 ht hϑt (fun k => (norm_Tk_le ha hω k).trans (pow_le_pow_left₀ (by positivity) hϑ k)) (Tfam a ω₀) ?_ hU hus
  intro z hz f
  refine hasSum_Tfam ha hω ?_ f
  calc ‖z‖ * (1 / |ω₀.re|) ≤ ‖z‖ * ϑ := mul_le_mul_of_nonneg_left hϑ (norm_nonneg _)
    _ ≤ t * ϑ := mul_le_mul_of_nonneg_right hz.le hϑ0
    _ = ϑ * t := mul_comm _ _
    _ < 1 := hϑt

theorem cOf_add (E₀ d : S ρ) : cOf ρ (E₀ + d) = cOf ρ E₀ * NormedSpace.exp ((1 / 2 : ℂ) • integ ρ 0 d) := by
  have := cOf_sub (ρ := ρ) (E₀ + d) E₀
  rw [this, add_sub_cancel_left]

/-- The majorant of `c(h) = c(E₀ + d(h))`. -/
theorem hasMaj_cfun {E₀ : S ρ} {c0n : ℝ} (hc0n : ‖cOf ρ E₀‖ ≤ c0n) {d : V → S ρ} {e : ℕ → ℝ} {t : ℝ} (hd : HasMaj d 0 t e) (ht : 0 < t)
    (hes : Summable (fun k => e k * t ^ k)) :
    HasMaj (fun h => cOf ρ (E₀ + d h)) 0 t (cSer c0n ρ e) := by
  have hρ : 0 < ρ := Fact.out
  have he0 : ∀ k, 0 ≤ e k := by
    obtain ⟨p, hp, -⟩ := hd
    exact fun k => (norm_nonneg _).trans (hp k)
  have hLd : ‖((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ)‖ ≤ ρ / 2 := by
    have h1 : ‖((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ)‖ = ‖(1 / 2 : ℂ)‖ * ‖(integ ρ 0 : S ρ →L[ℂ] S ρ)‖ := norm_smul _ _
    have h2 : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by simp
    have h3 := norm_integ_le (ρ := ρ) (k := 0)
    rw [h1, h2]
    linarith
  have hx : HasMaj (fun h => ((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ) (d h)) 0 t (fun k => ρ / 2 * e k) :=
    hasMaj_mono (hasMaj_clm_self _ hd) fun k => mul_le_mul_of_nonneg_right hLd (he0 k)
  have hxs : Summable (fun k => ρ / 2 * e k * t ^ k) := by simpa only [mul_assoc] using hes.mul_left (ρ / 2)
  have hex := hasMaj_exp hx ht hxs
  have hs : ∀ k, 0 ≤ ρ / 2 * e k := fun k => mul_nonneg (by positivity) (he0 k)
  have hconst : HasMaj (fun _ : V => cOf ρ E₀) 0 t (fun k => if k = 0 then c0n else 0) :=
    hasMaj_mono (hasMaj_const _ 0 t) fun k => by
      by_cases hk : k = 0
      · simp [hk, hc0n]
      · simp [hk]
  have hcs : Summable (fun k => (if k = 0 then c0n else 0) * t ^ k) :=
    (hasSum_single (f := fun k => (if k = 0 then c0n else 0) * t ^ k) 0 (fun k hk => by simp [hk])).summable
  have hmul := hasMaj_mul hconst hex hcs (hasSum_expMaj hs ht.le hxs).summable
  have hfun : (fun h => cOf ρ (E₀ + d h)) = fun h => cOf ρ E₀ * NormedSpace.exp (((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ) (d h)) := by
    funext h
    rw [cOf_add]
    rfl
  rw [hfun]
  exact hmul

/-- A majorant of `f` on the ball is one of `g` when they agree there. -/
theorem hasMaj_congr {f g : V → S ρ} {t : ℝ} {s : ℕ → ℝ} (hf : HasMaj f 0 t s) (hfg : ∀ h : V, ‖h‖ < t → g h = f h) : HasMaj g 0 t s := by
  obtain ⟨p, hp, hpf⟩ := hf
  refine ⟨p, hp, fun h hh => ?_⟩
  have := hpf h hh
  rw [zero_add] at this ⊢
  rwa [hfg h hh]

/-- The majorant of `Y₀ + hY`. -/
theorem hasMaj_yfun {Y₀ : S ρ} {Y0n : ℝ} (hY : ‖Y₀‖ ≤ Y0n) (L : V →L[ℂ] S ρ) (hL : ‖L‖ ≤ 1) (t : ℝ) :
    HasMaj (fun h => Y₀ + L h) 0 t (ySer Y0n) := by
  have := hasMaj_add (hasMaj_const Y₀ 0 t) (hasMaj_linear L 0 t)
  refine hasMaj_mono this fun k => ?_
  rcases k with _ | _ | k <;> simp [ySer, hY, hL]

/-- The majorant of `Z = B(ω₀ + δ h) W`. -/
theorem hasMaj_zfun {ω : ℝ} (hω : ω ≠ 0) {ϑ t : ℝ} (hϑ : 1 / |ω| ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1) (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1)
    {W : V → S ρ} {w : ℕ → ℝ} (hW : HasMaj W 0 t w) (hws : Summable (fun k => w k * t ^ k)) {Z0n : ℝ} (hZ0 : ‖Bop ρ 0 (ω : ℂ) (W 0)‖ ≤ Z0n) :
    HasMaj (fun h => Bop ρ 0 ((ω : ℂ) + δ h) (W h)) 0 t (zSer Z0n ρ ϑ w) := by
  have hρ : 0 < ρ := Fact.out
  have hw0 : ∀ k, 0 ≤ w k := by
    obtain ⟨p, hp, -⟩ := hW
    exact fun k => (norm_nonneg _).trans (hp k)
  have hB := hasMaj_clm_self (Bop ρ 0 (ω : ℂ)) hW
  have ht0 := hasMaj_tight0 ht hB
  have hv : HasMaj (fun h => Bop ρ 0 (ω : ℂ) (W h)) 0 t (fun k => if k = 0 then Z0n else 1 / ρ * w k) := by
    refine hasMaj_mono ht0 fun k => ?_
    by_cases hk : k = 0
    · simp only [hk, ite_true]; exact hZ0
    · simp only [hk, ite_false]
      exact mul_le_mul_of_nonneg_right (norm_Bop_real_le (ρ := ρ) (k := 0) hω) (hw0 k)
  have hvs := (vSer_sum (Z0 := Z0n) (ρ := ρ) hws).summable
  have hre : ((ω : ℂ)).re ≠ 0 := by simpa using hω
  have hB' : ∀ p : Idx, 0 ≤ (fun p : Idx => 2 * ((p.1 : ℝ) + 1)) p := fun p => by simp only; positivity
  have hT := hasMaj_Tfam hB' hre (by simpa using hϑ) ht hϑt δ hδ hv hvs
  refine hasMaj_congr hT fun h hh => ?_
  have hz : ‖δ h‖ * (1 / |(ω : ℂ).re|) < 1 := by
    have h1 : ‖δ h‖ ≤ ‖h‖ := by simpa using (δ.le_opNorm h).trans (mul_le_mul_of_nonneg_right hδ (norm_nonneg h))
    have hϑ0 : 0 ≤ ϑ := (by positivity : (0 : ℝ) ≤ 1 / |ω|).trans hϑ
    calc ‖δ h‖ * (1 / |(ω : ℂ).re|) ≤ t * ϑ := mul_le_mul (h1.trans hh.le) (by simpa using hϑ) (by positivity) ht.le
      _ = ϑ * t := mul_comm _ _
      _ < 1 := hϑt
  exact Bop_split hre hz (W h)

/-- The majorant of `G = c Z` with the zeroth coefficient `G₀`. -/
theorem hasMaj_gfun {c z : V → S ρ} {t : ℝ} {sc sz : ℕ → ℝ} (ht : 0 < t) (hc : HasMaj c 0 t sc) (hz : HasMaj z 0 t sz)
    (hcs : Summable (fun k => sc k * t ^ k)) (hzs : Summable (fun k => sz k * t ^ k)) {G0n : ℝ} (hG : ‖c 0 * z 0‖ ≤ G0n) :
    HasMaj (fun h => c h * z h) 0 t (gSer G0n sc sz) := by
  have := hasMaj_tight0 ht (hasMaj_mul hc hz hcs hzs)
  refine hasMaj_mono this fun k => ?_
  by_cases hk : k = 0
  · simp only [gSer, hk, ite_true]; exact hG
  · simp [gSer, hk]

/-- The majorant of `X′K`: the multilinear parts of `L (A_e(ω₀ + δ h) G(h))`. -/
theorem hasMaj_kfun {B : Type*} [NormedAddCommGroup B] [NormedSpace ℂ B] [CompleteSpace B] (e : ℝ) {ω : ℝ} (hω : ω ≠ 0) {ϑ t : ℝ}
    (hϑ : 1 / |ω| ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1) (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1)
    {G : V → S ρ} {g : ℕ → ℝ} (hG : HasMaj G 0 t g) (hgs : Summable (fun k => g k * t ^ k)) (L : S ρ →L[ℂ] B) {XA : ℝ}
    (hXA : ‖L.comp (Aop ρ 0 e (ω : ℂ))‖ ≤ XA) :
    ∃ p : FormalMultilinearSeries ℂ V B, (∀ k, ‖p k‖ ≤ kSer XA ϑ g k) ∧
      ∀ h : V, ‖h‖ < t → HasSum (fun k => p k fun _ => h) (L (Aop ρ 0 e ((ω : ℂ) + δ h) (G h))) := by
  have hg0 : ∀ k, 0 ≤ g k := by
    obtain ⟨p, hp, -⟩ := hG
    exact fun k => (norm_nonneg _).trans (hp k)
  have hre : ((ω : ℂ)).re ≠ 0 := by simpa using hω
  have hT := hasMaj_Tfam aA_nonneg hre (by simpa using hϑ) ht hϑt δ hδ hG hgs
  obtain ⟨p, hp, hpf⟩ := hasMaj_clm (L.comp (Aop ρ 0 e (ω : ℂ))) hT
  refine ⟨p, fun k => (hp k).trans ?_, fun h hh => ?_⟩
  · simp only [kSer]
    exact mul_le_mul_of_nonneg_right hXA (cauchy_nonneg (fun j => pow_nonneg ((by positivity : (0 : ℝ) ≤ 1 / |ω|).trans hϑ) j) hg0 k)
  · have := hpf h hh
    rw [zero_add] at this
    have hz : ‖δ h‖ * (1 / |(ω : ℂ).re|) < 1 := by
      have h1 : ‖δ h‖ ≤ ‖h‖ := by simpa using (δ.le_opNorm h).trans (mul_le_mul_of_nonneg_right hδ (norm_nonneg h))
      have hϑ0 : 0 ≤ ϑ := (by positivity : (0 : ℝ) ≤ 1 / |ω|).trans hϑ
      calc ‖δ h‖ * (1 / |(ω : ℂ).re|) ≤ t * ϑ := mul_le_mul (h1.trans hh.le) (by simpa using hϑ) (by positivity) ht.le
        _ = ϑ * t := mul_comm _ _
        _ < 1 := hϑt
    rw [Aop_split e hre hz (G h)]
    simpa using this

end Chain

section Field

variable {ρ : ℝ} [Fact (0 < ρ)] {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]

/-- The field equation in the increments: `F(h, a) = Φ(E₀ + a; ω₀ + δ h, Y₀ + L h) − E₀`. -/
noncomputable def fieldF (e : ℝ) (ω₀ : ℂ) (Y₀ E₀ : S ρ) (δ : V →L[ℂ] ℂ) (L : V →L[ℂ] S ρ) (h : V) (a : S ρ) : S ρ :=
  Phi ρ e (ω₀ + δ h) (Y₀ + L h) (E₀ + a) - E₀

/-- The increment of the field: `d(h) = E(ω₀ + δ h, Y₀ + L h) − E₀`. -/
noncomputable def fieldD (e : ℝ) (ω₀ : ℂ) (Y₀ E₀ : S ρ) (δ : V →L[ℂ] ℂ) (L : V →L[ℂ] S ρ) (h : V) : S ρ :=
  Efix ρ e (ω₀ + δ h) (Y₀ + L h) - E₀

/-- **The contraction on the ball** (the hypothesis `contr` of `FieldContr`, at every point of the ball of radius `t` about the center): `Φ(·; ω₀ + δ h, Y₀ + L h)` maps
`B(E₀, ε)` into itself and is `q`-Lipschitz there, `q < 1`. -/
def BallContr (e : ℝ) (ω₀ : ℂ) (Y₀ E₀ : S ρ) (δ : V →L[ℂ] ℂ) (L : V →L[ℂ] S ρ) (t : ℝ) : Prop :=
  ∀ h : V, ‖h‖ < t → ∃ (ε : ℝ) (q : NNReal), 0 < ε ∧ q < 1 ∧
    Set.MapsTo (Phi ρ e (ω₀ + δ h) (Y₀ + L h)) (Metric.closedBall E₀ ε) (Metric.closedBall E₀ ε) ∧
    LipschitzOnWith q (Phi ρ e (ω₀ + δ h) (Y₀ + L h)) (Metric.closedBall E₀ ε)

theorem fieldD_fix {e : ℝ} {ω₀ : ℂ} {Y₀ E₀ : S ρ} {δ : V →L[ℂ] ℂ} {L : V →L[ℂ] S ρ} {t : ℝ} (hb : BallContr e ω₀ Y₀ E₀ δ L t) {h : V} (hh : ‖h‖ < t) :
    ∃ (ε : ℝ) (q : NNReal), q < 1 ∧ Set.MapsTo (fieldF e ω₀ Y₀ E₀ δ L h) (Metric.closedBall 0 ε) (Metric.closedBall 0 ε) ∧
      LipschitzOnWith q (fieldF e ω₀ Y₀ E₀ δ L h) (Metric.closedBall 0 ε) ∧ ‖fieldD e ω₀ Y₀ E₀ δ L h‖ ≤ ε ∧
      fieldD e ω₀ Y₀ E₀ δ L h = fieldF e ω₀ Y₀ E₀ δ L h (fieldD e ω₀ Y₀ E₀ δ L h) := by
  obtain ⟨ε, q, hε, hq, hmap, hlip⟩ := hb h hh
  obtain ⟨E, hE, hfix⟩ := exists_fix_of_contr (by exact_mod_cast hq) hε (ω₀ + δ h) (Y₀ + L h) hmap hlip
  have hu := existsUnique_of_exists (ρ := ρ) e (ω₀ + δ h) (Y₀ + L h) ⟨E, hfix⟩
  have hEf : Efix ρ e (ω₀ + δ h) (Y₀ + L h) = E := Efix_eq ρ e _ _ E hu hfix
  have hd : fieldD e ω₀ Y₀ E₀ δ L h = E - E₀ := by simp only [fieldD, hEf]
  refine ⟨ε, q, hq, ?_, ?_, ?_, ?_⟩
  · intro a ha
    have h1 : E₀ + a ∈ Metric.closedBall E₀ ε := by
      rw [mem_closedBall_iff_norm]; simpa using (mem_closedBall_zero_iff.1 ha)
    have h2 := hmap h1
    rw [mem_closedBall_zero_iff]
    have h3 := mem_closedBall_iff_norm.1 h2
    simpa [fieldF] using h3
  · refine LipschitzOnWith.of_dist_le_mul fun a ha b hb => ?_
    have h1 : E₀ + a ∈ Metric.closedBall E₀ ε := by
      rw [mem_closedBall_iff_norm]; simpa using (mem_closedBall_zero_iff.1 ha)
    have h2 : E₀ + b ∈ Metric.closedBall E₀ ε := by
      rw [mem_closedBall_iff_norm]; simpa using (mem_closedBall_zero_iff.1 hb)
    have := hlip.dist_le_mul _ h1 _ h2
    simpa [fieldF, dist_eq_norm] using this
  · rw [hd]; have := mem_closedBall_iff_norm.1 hE; simpa using this
  · rw [hd]
    simp only [fieldF, add_sub_cancel]
    rw [← hfix]

/-- The majorant `e*` of the increment of the field: the least series solution of `E = Φ(X, E)` for `grow`'s `Φ`. -/
noncomputable def eStar (n : GrowNums) : ℕ → ℝ := re (supS (iterE (stepPhi n)))

/-- **Item 3, the field.** The increment of the field has the majorant `e*` on `‖h‖ < t`, whose sum at `t` is at most `D`, when `grow`'s test `step(D) ≤ D` holds. `hF` (`FMaj`, the form of the field
equation: that `Φ` is built from the rules of row 120 with the coefficients of `stepPhi`) and `hb` (the contraction on the ball) are the hypotheses. -/
theorem field_majorant (n : GrowNums) {t D : ℝ≥0} (ht0 : 0 < t) (ht : t < n.w) (htest : growStep n t D ≤ D) {e : ℝ} {ω₀ : ℂ} {Y₀ E₀ : S ρ} {δ : V →L[ℂ] ℂ}
    {L : V →L[ℂ] S ρ} (hF : FMaj (fieldF e ω₀ Y₀ E₀ δ L) (stepPhi n) t) (hb : BallContr e ω₀ Y₀ E₀ δ L t) :
    HasMaj (fieldD e ω₀ Y₀ E₀ δ L) 0 t (eStar n) ∧ Summable (fun k => eStar n k * (t : ℝ) ^ k) ∧ ∑' k, eStar n k * (t : ℝ) ^ k ≤ (D : ℝ) := by
  have hstep := grow_test_hyp n ht htest
  simp only [← ENNReal.ofReal_coe_nnreal (p := t), ← ENNReal.ofReal_coe_nnreal (p := D)] at hstep
  have key := fixed_point_majorant (F := fieldF e ω₀ Y₀ E₀ δ L) (d := fieldD e ω₀ Y₀ E₀ δ L) (t := (t : ℝ)) (D := (D : ℝ)) (by exact_mod_cast ht0) D.coe_nonneg hF hstep
    (fun h hh => by
      obtain ⟨ε, q, hq, hmap, hlip, hdε, -⟩ := fieldD_fix hb hh
      exact ⟨ε, q, hq, hmap, hlip, hdε⟩)
    (fun h hh => (fieldD_fix hb hh).choose_spec.choose_spec.2.2.2.2)
  exact key

end Field

section Arith

/-- The majorant of `X′K`, from the numbers `c₀, Y₀, Z₀, G₀` (upper bounds of the norms at the center), `ρ`, `ϑ = 1/w₀`, `XA` and the majorant `e` of the increment of the field. -/
noncomputable def curvSer (c0 Y0 Z0 G0 ρ ϑ XA : ℝ) (e : ℕ → ℝ) : ℕ → ℝ :=
  kSer XA ϑ (gSer G0 (cSer c0 ρ e) (zSer Z0 ρ ϑ (cauchy (cSer c0 ρ e) (ySer Y0))))

/-- `grow`'s `G` (`nk_point.py` `grow`): `G₀ + c z − c₀ Z₀`, `c = c₀ exp(ρ d/2)`, `z = k (Z₀ + W(d)/ρ)`, `W(d) = c₀ (exp(ρ d/2) (Y₀ + t) − Y₀)`, `k = 1/(1 − ϑ t)`. -/
noncomputable def growG (c0 Y0 Z0 G0 ρ ϑ t D : ℝ) : ℝ :=
  G0 + (c0 * Real.exp (ρ * D / 2)) * ((1 - ϑ * t)⁻¹ * (Z0 + (c0 * (Real.exp (ρ * D / 2) * (Y0 + t) - Y0)) / ρ)) - c0 * Z0

theorem cauchy_zero (s s' : ℕ → ℝ) : cauchy s s' 0 = s 0 * s' 0 := by
  simp [cauchy]

theorem curvSer_zero (c0 Y0 Z0 G0 ρ ϑ XA : ℝ) (e : ℕ → ℝ) : curvSer c0 Y0 Z0 G0 ρ ϑ XA e 0 = XA * G0 := by
  simp [curvSer, kSer, gSer, cauchy_zero]

/-- **The sum of the majorant at `t`** is at most `XA k(t) G(t)`, the program's `sup(r₂)`. -/
theorem curvSer_sum_le {c0 Y0 Z0 G0 ρ ϑ XA t D : ℝ} {e : ℕ → ℝ} (hc0 : 0 ≤ c0) (hY0 : 0 ≤ Y0) (hZ0 : 0 ≤ Z0) (hρ : 0 < ρ) (hϑ : 0 ≤ ϑ) (hXA : 0 ≤ XA)
    (ht : 0 < t) (hϑt : ϑ * t < 1) (he : ∀ k, 0 ≤ e k) (hes : Summable (fun k => e k * t ^ k)) (hD : ∑' k, e k * t ^ k ≤ D) :
    Summable (fun k => curvSer c0 Y0 Z0 G0 ρ ϑ XA e k * t ^ k) ∧
      ∑' k, curvSer c0 Y0 Z0 G0 ρ ϑ XA e k * t ^ k ≤ XA * ((1 - ϑ * t)⁻¹ * growG c0 Y0 Z0 G0 ρ ϑ t D) := by
  have hk0 : 0 < 1 - ϑ * t := by linarith
  have hkk : 0 ≤ (1 - ϑ * t)⁻¹ := inv_nonneg.2 hk0.le
  have hC := cSer_sum (c0 := c0) (ρ := ρ) he hρ.le ht hes
  have hY := ySer_sum (t := t) Y0
  have hW := hasSum_cauchy hC.summable hY.summable
  rw [hC.tsum_eq, hY.tsum_eq] at hW
  have hZ := zSer_sum (Z0 := Z0) (ρ := ρ) hϑ ht hϑt hW.summable
  rw [hW.tsum_eq] at hZ
  have hG := gSer_sum (G0 := G0) hC.summable hZ.summable
  rw [hC.tsum_eq, hZ.tsum_eq] at hG
  have hK := kSer_sum (XA := XA) hϑ ht hϑt hG.summable
  rw [hG.tsum_eq] at hK
  refine ⟨hK.summable, ?_⟩
  unfold curvSer
  rw [hK.tsum_eq]
  -- the numbers
  have hc00 : c0 ≤ cSer c0 ρ e 0 := cSer_zero_ge hc0 he hρ.le ht hes
  have hw0 : cauchy (cSer c0 ρ e) (ySer Y0) 0 = cSer c0 ρ e 0 * Y0 := by rw [cauchy_zero]; simp [ySer]
  have hz0 : zSer Z0 ρ ϑ (cauchy (cSer c0 ρ e) (ySer Y0)) 0 = Z0 := by simp [zSer, cauchy_zero]
  rw [hw0] at hZ
  rw [hw0, hz0]
  have hSC : c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) ≤ c0 * Real.exp (ρ * D / 2) := by
    refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) hc0
    nlinarith
  have hSC0 : 0 ≤ c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) := by positivity
  have hcg : ∀ k, 0 ≤ cSer c0 ρ e k := fun k => by
    unfold cSer
    refine cauchy_nonneg (fun j => by split_ifs <;> simp [hc0]) (fun j => ?_) k
    unfold expMaj
    exact tsum_nonneg fun n => mul_nonneg (by positivity) (cpow_nonneg (fun i => mul_nonneg (by positivity) (he i)) n j)
  have hyg : ∀ k, 0 ≤ ySer Y0 k := fun k => by unfold ySer; split_ifs <;> simp [hY0]
  have hwg : ∀ k, 0 ≤ cauchy (cSer c0 ρ e) (ySer Y0) k := fun k => cauchy_nonneg hcg hyg k
  have hzg : ∀ k, 0 ≤ zSer Z0 ρ ϑ (cauchy (cSer c0 ρ e) (ySer Y0)) k := fun k => by
    unfold zSer
    refine cauchy_nonneg (fun j => pow_nonneg hϑ j) (fun j => ?_) k
    split_ifs
    · exact hZ0
    · exact mul_nonneg (by positivity) (hwg j)
  have hSZ0 : 0 ≤ (1 - ϑ * t)⁻¹ * (Z0 + 1 / ρ * (c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) * (Y0 + t) - cSer c0 ρ e 0 * Y0)) := by
    rw [← hZ.tsum_eq]
    exact tsum_nonneg fun k => mul_nonneg (hzg k) (by positivity)
  have hSZ : (1 - ϑ * t)⁻¹ * (Z0 + 1 / ρ * (c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) * (Y0 + t) - cSer c0 ρ e 0 * Y0)) ≤
      (1 - ϑ * t)⁻¹ * (Z0 + (c0 * (Real.exp (ρ * D / 2) * (Y0 + t) - Y0)) / ρ) := by
    refine mul_le_mul_of_nonneg_left ?_ hkk
    have h1 : c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) * (Y0 + t) - cSer c0 ρ e 0 * Y0 ≤ c0 * (Real.exp (ρ * D / 2) * (Y0 + t) - Y0) := by
      nlinarith [mul_le_mul_of_nonneg_right hSC (by positivity : 0 ≤ Y0 + t), mul_le_mul_of_nonneg_right hc00 hY0]
    have : (c0 * (Real.exp (ρ * D / 2) * (Y0 + t) - Y0)) / ρ = 1 / ρ * (c0 * (Real.exp (ρ * D / 2) * (Y0 + t) - Y0)) := by ring
    rw [this]
    have := mul_le_mul_of_nonneg_left h1 (by positivity : (0 : ℝ) ≤ 1 / ρ)
    linarith
  have hgg : G0 + (c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) * ((1 - ϑ * t)⁻¹ * (Z0 + 1 / ρ * (c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) * (Y0 + t) - cSer c0 ρ e 0 * Y0))) - cSer c0 ρ e 0 * Z0) ≤
      growG c0 Y0 Z0 G0 ρ ϑ t D := by
    unfold growG
    have h1 := mul_le_mul hSC hSZ hSZ0 (by positivity)
    nlinarith [mul_le_mul_of_nonneg_right hc00 hZ0]
  exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hgg hkk) hXA

end Arith

section Assembly

variable {ρ : ℝ} [Fact (0 < ρ)]

open DSS.NKHypCurv

/-- The `ω`-component of the displacement `h ∈ XP ρ` (a linear form of norm at most `1`). -/
noncomputable def omegaL (ρ : ℝ) [Fact (0 < ρ)] : XP ρ →L[ℂ] ℂ := (ContinuousLinearMap.snd ℂ (S ρ) ℂ).comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)

/-- The `Y`-component of the displacement. -/
noncomputable def yL (ρ : ℝ) [Fact (0 < ρ)] : XP ρ →L[ℂ] S ρ := (ContinuousLinearMap.fst ℂ (S ρ) ℂ).comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)

/-- `a ↦ X̂ (a, 0)`. -/
noncomputable def kInj (ρ : ℝ) [Fact (0 < ρ)] (Xs : XP ρ →L[ℂ] XP ρ) : S ρ →L[ℂ] XP ρ :=
  Xs.comp (((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp (ContinuousLinearMap.inl ℂ (S ρ) ℂ))

/-- `X′K` as a function of the point: `y ↦ X̂ (K(θ y), 0)` (`gK` of `NKHypCurv2`). -/
noncomputable def gKe (ρ : ℝ) [Fact (0 < ρ)] (e : ℝ) (Xs : XP ρ →L[ℂ] XP ρ) (y : XP ρ) : XP ρ := Xs ((thetaX ρ).symm (Kt ρ e (thetaX ρ y), 0))

theorem norm_omegaL_le : ‖omegaL ρ‖ ≤ 1 := by
  refine ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun h => ?_
  simp only [omegaL, ContinuousLinearMap.comp_apply, ContinuousLinearMap.coe_snd', ContinuousLinearEquiv.coe_coe, one_mul]
  rw [norm_XP]
  linarith [norm_nonneg (thetaX ρ h).1]

theorem norm_yL_le : ‖yL ρ‖ ≤ 1 := by
  refine ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun h => ?_
  simp only [yL, ContinuousLinearMap.comp_apply, ContinuousLinearMap.coe_fst', ContinuousLinearEquiv.coe_coe, one_mul]
  rw [norm_XP]
  linarith [norm_nonneg (thetaX ρ h).2]

end Assembly

section Main

variable {ρ : ℝ} [Fact (0 < ρ)]

open DSS.NKHypCurv

/-- **Item 3.** At a center `x₀` with `ω` real, the function `y ↦ X′K(y)` has the majorant `curvSer` on the ball of radius `t`, and the sum of the majorant at `t` is at most `XA k(t) G(t)` of `grow`.
Hypotheses, each named: `hF` (the field's equation is built from the rules of row 120 with the coefficients `stepPhi` of `grow`'s step: `FMaj`), `hb` (the contraction of `Φ` on the ball about `E₀`,
the content of `FieldContr` at every point of the ball), `htest` (`grow`'s test `step(D) ≤ D`), the norms of the center's fields `hY hc hZ hG` (the program's `n["Y"]`, `n["c"]`, `n["Z"]`, `n["G"]`
are upper bounds), `hXA` (`|X′A| ≤ XA`), `hwω` (`w₀ ≤ |ω|`). -/
theorem hasMaj_gK (n : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (ht0 : 0 < t) (ht : t < n.w) (htest : growStep n t D ≤ D) (e : ℝ) (Xs : XP ρ →L[ℂ] XP ρ) (x₀ : XP ρ) {ω : ℝ}
    (hω : ω ≠ 0) (hωc : (thetaX ρ x₀).2 = (ω : ℂ)) (hwω : (n.w : ℝ) ≤ |ω|) {Y₀ E₀ : S ρ} (hY₀ : (thetaX ρ x₀).1 = Y₀) (hE₀ : E₀ = Efix ρ e (ω : ℂ) Y₀)
    {XA : ℝ} (hXA0 : 0 ≤ XA) (hXA : ‖(kInj ρ Xs).comp (Aop ρ 0 e (ω : ℂ))‖ ≤ XA)
    (hF : FMaj (fieldF e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ)) (stepPhi n) t) (hb : BallContr e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t)
    (hY : ‖Y₀‖ ≤ n.Y) (hc : ‖cOf ρ E₀‖ ≤ n.c) (hZ : ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.Z) (hG : ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ (Gn : ℝ)) :
    (∃ p : FormalMultilinearSeries ℂ (XP ρ) (XP ρ), (∀ k, ‖p k‖ ≤ curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) k) ∧
      ∀ h : XP ρ, ‖h‖ < t → HasSum (fun k => p k fun _ => h) (gKe ρ e Xs (x₀ + h))) ∧
    Summable (fun k => curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) k * (t : ℝ) ^ k) ∧
    ∑' k, curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) k * (t : ℝ) ^ k ≤
      XA * ((1 - 1 / n.w * (t : ℝ))⁻¹ * growG n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) t D) ∧
    curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) 0 = XA * (Gn : ℝ) := by
  have hρ : 0 < ρ := Fact.out
  have hw0 : (0 : ℝ) < n.w := by exact_mod_cast n.hw
  have htw : (t : ℝ) < n.w := by exact_mod_cast ht
  have ht0' : (0 : ℝ) < t := by exact_mod_cast ht0
  have hϑ0 : (0 : ℝ) ≤ 1 / n.w := by positivity
  have hϑt : 1 / (n.w : ℝ) * t < 1 := by
    rw [one_div, inv_mul_lt_iff₀ hw0]; simpa using htw
  have hϑω : 1 / |ω| ≤ 1 / (n.w : ℝ) := one_div_le_one_div_of_le hw0 hwω
  have hcn0 : (0 : ℝ) ≤ n.c := n.c.coe_nonneg
  have hYn0 : (0 : ℝ) ≤ n.Y := n.Y.coe_nonneg
  have hZn0 : (0 : ℝ) ≤ n.Z := n.Z.coe_nonneg
  -- the field
  obtain ⟨hdm, hes, hesum⟩ := field_majorant n ht0 ht htest hF hb
  have he0 : ∀ k, 0 ≤ eStar n k := by
    obtain ⟨p, hp, -⟩ := hdm
    exact fun k => (norm_nonneg _).trans (hp k)
  have hd0 : fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0 = 0 := by
    simp [fieldD, hE₀]
  -- the pieces
  have hcM := hasMaj_cfun hc hdm ht0' hes
  have hYM := hasMaj_yfun hY (yL ρ) norm_yL_le (t : ℝ)
  have hCsum := cSer_sum (c0 := (n.c : ℝ)) (ρ := ρ) he0 hρ.le ht0' hes
  have hYsum := ySer_sum (t := (t : ℝ)) (n.Y : ℝ)
  have hWM := hasMaj_mul hcM hYM hCsum.summable hYsum.summable
  have hWsum := hasSum_cauchy hCsum.summable hYsum.summable
  have hZ0 : ‖Bop ρ 0 (ω : ℂ) (cOf ρ (E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0) * (Y₀ + yL ρ 0))‖ ≤ n.Z := by
    simpa [hd0, Zof, Wof] using hZ
  have hZM := hasMaj_zfun hω hϑω ht0' hϑt (omegaL ρ) norm_omegaL_le hWM hWsum.summable hZ0
  have hZsum := zSer_sum (Z0 := (n.Z : ℝ)) (ρ := ρ) hϑ0 ht0' hϑt hWsum.summable
  have hG0 : ‖cOf ρ (E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0) *
      Bop ρ 0 ((ω : ℂ) + omegaL ρ 0) (cOf ρ (E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0) * (Y₀ + yL ρ 0))‖ ≤ (Gn : ℝ) := by
    simpa [hd0, Gof, Zof, Wof] using hG
  have hGM := hasMaj_gfun ht0' hcM hZM hCsum.summable hZsum.summable hG0
  have hGsum := gSer_sum (G0 := ((Gn : ℝ) : ℝ)) hCsum.summable hZsum.summable
  obtain ⟨p, hp, hpf⟩ := hasMaj_kfun e hω hϑω ht0' hϑt (omegaL ρ) norm_omegaL_le hGM hGsum.summable (kInj ρ Xs) hXA
  have hsum := curvSer_sum_le (c0 := (n.c : ℝ)) (Y0 := (n.Y : ℝ)) (Z0 := (n.Z : ℝ)) (G0 := ((Gn : ℝ) : ℝ)) (ρ := ρ) (ϑ := 1 / (n.w : ℝ)) (XA := XA) (t := (t : ℝ)) (D := (D : ℝ))
    hcn0 hYn0 hZn0 hρ hϑ0 hXA0 ht0' hϑt he0 hes hesum
  refine ⟨⟨p, hp, fun h hh => ?_⟩, hsum.1, hsum.2, curvSer_zero _ _ _ _ _ _ _ _⟩
  have := hpf h hh
  have hθ : thetaX ρ (x₀ + h) = (Y₀ + yL ρ h, (ω : ℂ) + omegaL ρ h) := by
    rw [map_add, ← hY₀, ← hωc]; rfl
  have hE : Efix ρ e ((ω : ℂ) + omegaL ρ h) (Y₀ + yL ρ h) = E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) h := by
    simp [fieldD]
  convert this using 2
  simp only [gKe, hθ, Kt, Gof, Zof, Wof, hE, kInj, ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply, ContinuousLinearEquiv.coe_coe]

end Main

section Final

open Metric Set DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **`hcurv` without `hmaj`** (item 3). `hcurv_of_majorant` with the majorant of `gK` at each center built by `hasMaj_gK` from `grow`'s numbers: `sq = curvSer`, `Sup ≥ XA k(r₂) G(r₂)` (the program's `sup(r₂)`),
`s0 ≤ XA Gn`, `s1 ≤ sq 1`, and `harith`. What stays a hypothesis, `hnode`: at the center of each node `s`, with `Y₀ = Y`-part of the center, `E₀ = Efix`: `FMaj` of the field's equation
(the form of `Φ` with `grow`'s coefficients `stepPhi`), `BallContr` (the contraction about `E₀` on the ball of radius `r₂`), the norms of the center's fields `n["Y"], n["c"], n["Z"], n["G"]`, and
`|X′A| ≤ XA`. `reach_at` gives `ω ≠ 0` and `wlow ≤ |ω|` at each center; `grow`'s test is `htest`. -/
theorem hcurv_of_nodes3 (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    {r₂ : ℝ} (hr₂ : (n.r : ℝ) < r₂) (hr₂R : r₂ < n.R') (hr₂w : r₂ < n.fld.wlow)
    (g : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (htr : (t : ℝ) = r₂) (ht : t < g.w) (hgw : (g.w : ℝ) = n.fld.wlow) (htest : growStep g t D ≤ D)
    {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hnode : ∀ s : ℝ, |s| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      (g.w : ℝ) ≤ |ω| → ∃ Y₀ E₀ : S ρ, (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).1 = Y₀ ∧ E₀ = Efix ρ (n.c + n.h * s) (ω : ℂ) Y₀ ∧
        ‖(kInj ρ (XhP n.K' (blockCo n.J n.M) Mat (s : ℂ))).comp (Aop ρ 0 (n.c + n.h * s) (ω : ℂ))‖ ≤ XA ∧
        FMaj (fieldF (n.c + n.h * s) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ)) (stepPhi g) t ∧ BallContr (n.c + n.h * s) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t ∧
        ‖Y₀‖ ≤ g.Y ∧ ‖cOf ρ E₀‖ ≤ g.c ∧ ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ g.Z ∧ ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ Gn)
    {Sup s0 s1 : ℝ} (hSup : XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup) (hs0 : s0 ≤ XA * Gn)
    (hs1 : s1 ≤ curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) 1)
    (harith : 2 * (Sup - s0 - r₂ * s1) / (r₂ - n.r) ^ 2 ≤ n.C) :
    ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖ := by
  have hρ : 0 < ρ := Fact.out
  have ht0 : 0 < t := by
    have : (0 : ℝ) < t := by rw [htr]; exact lt_of_le_of_lt hr0 hr₂
    exact_mod_cast this
  have hdata : ∀ s : ℝ, |s| ≤ 1 → ∃ ω : ℝ, ω ≠ 0 ∧ (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) ∧ (g.w : ℝ) ≤ |ω| ∧
      (∃ p : FormalMultilinearSeries ℂ (XP ρ) (XP ρ), (∀ k, ‖p k‖ ≤ curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) k) ∧
        ∀ h : XP ρ, ‖h‖ < t → HasSum (fun k => p k fun _ => h) (gK n Mat s ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) + h))) ∧
      Summable (fun k => curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) k * (t : ℝ) ^ k) ∧
      ∑' k, curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) k * (t : ℝ) ^ k ≤ XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) := by
    intro s hs
    obtain ⟨ω, hω0, hωw, hωc, -⟩ := reach_at n hn hr0 cx nd homegas hynorm hwnorm hy hw hok hr₂R hr₂w s hs
    have hwω : (g.w : ℝ) ≤ |ω| := by rw [hgw]; exact hωw
    obtain ⟨Y₀, E₀, hY₀, hE₀, hXA, hF, hb, hY, hc, hZ, hG⟩ := hnode s hs ω hω0 hωc hwω
    have := hasMaj_gK g Gn ht0 ht htest (n.c + n.h * s) (XhP n.K' (blockCo n.J n.M) Mat (s : ℂ)) ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)
      hω0 hωc hwω hY₀ hE₀ hXA0 hXA hF hb hY hc hZ hG
    exact ⟨ω, hω0, hωc, hwω, this.1, this.2.1, this.2.2.1⟩
  obtain ⟨ω0, -, -, -, -, hsum0, hS0⟩ := hdata 0 (by simp)
  have hS1 := hS0.trans hSup
  rw [htr] at hsum0 hS1
  refine hcurv_of_majorant n hn hr0 cx Mat nd homegas hynorm hwnorm hy hw hok hr₂ hr₂R hr₂w (curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g)) hsum0
    hS1 (by rw [curvSer_zero]; exact hs0) hs1 (fun s hs => ?_) harith
  obtain ⟨ω, -, -, -, ⟨p, hp, hpf⟩, -, -⟩ := hdata s hs
  exact ⟨p, hp, fun h hh => hpf h (by rw [htr]; exact hh)⟩

end Final

end DSS.NKHypCurv3
