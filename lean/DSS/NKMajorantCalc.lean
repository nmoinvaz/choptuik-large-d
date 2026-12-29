import DSS.NKHypCurv3
import DSS.NKFieldWF
import Mathlib.Analysis.Analytic.Uniqueness
import Mathlib.Analysis.Analytic.OfScalars
import Mathlib.Analysis.Analytic.IsolatedZeros

/-!
# `FMaj` for the field's equation: `Φ` is built from the rules of row 120 with the coefficients of `grow`'s step (#1329, leancurv3, proof/FORMAL.md rows 131 to 134)

`NKMajorantFix.fixed_point_majorant` takes `FMaj F φ t` as a hypothesis. This file proves it for the field's `F h a = Φ(E₀ + a; ω₀ + δ h, Y₀ + L h) − E₀` and `φ = stepPhi n` (`fmaj_field`).

* **Blocks (row 131).** `Blk t X M`: for `a`, `b` with majorants `e' ≤ e` (coefficients of real power series) and `a − b` with `e − e'`, `X h (a h) − X 0 0` has `M e` (and the same for `b`, `e'`), and `X h (a h) − X h (b h)` has
  `M e − M e'`. Closure: `blk_const`, `blk_lin`, `blk_id`, `blk_add`, `blk_clm`, `blk_mul` (`(MX e) ȳ + x̄ (MY e) + (MX e)(MY e)`: the telescoped products), `blk_op` (the family `T(δ h)`: `(1 + K) M + K x̄`), `blk_exp`
  (`exp f − exp g` has `xmP S − xmP S'`, `xmP S = Σ_{n ≥ 1} Sⁿ/n!`: `hmP_exp_sub`, `hmP_pow_sub`), `hasMaj_drop0`.
* **The field (row 132).** `Ffun`: `H_e (P + e₁ u E (P − E))` with `E = E₀ + a`, `P = ½ (Y² + e u Z²)`, `Z = T′(δ h) B(ω₀) (c Y)`, `c = c₀ exp(½ ∫ a)`. `blk_Ffun`: `Ffun` is a block whose operator is `gH` times
  `stepPoly` of the series atoms (`C nY, C nZ, …, X, E′, kone ϑ, xmP (C (ρ/2) E′)`), without the constant `dE + eta`. `Phi_eq_Ffun`: `Φ(…) = Ffun` for `‖h‖ < t` (`Bop_split`, `cOf_add`).
* **The bridge (row 133).** `re (TE (stepPhi n) E)` is the coefficient sequence of `stepPoly` of the atoms with the constant `dE + eta` (`re_TE_eq`), for `E` with `wE t E < ∞`: both sides are power series with coefficients `≥ 0` whose values at every
  `s ∈ (0, t)` are `growStep n s (Σ Eₖ sᵏ)` (`re_TE_sum`, `grow_step_series`; `sum_tgt`, `sumHom`, a ring homomorphism on the series that converge at `s`, `sum_xmP`, `sum_kone`), and a power series with real coefficients is determined by its values on
  `(0, t)` (`ps_unique`, from the identity theorem for analytic functions).
* **`fmaj_field` (row 134).** The conclusion `FMaj (fieldF e ω₀ Y₀ E₀ δ L) (stepPhi n) t` from: `t < w₀ ≤ |ω₀|`, `n.r = ρ`, `0 ≤ e ≤ n.e < 1`, `gH ≥ 1`, `‖Y₀‖ ≤ n.Y`, `‖c₀‖ ≤ n.c`, `‖Z₀‖ ≤ n.Z`, `‖E₀‖ ≤ n.E`, and `E₀ = Φ(E₀)`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKMajorantCalc

open DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKHypCurv3 DSS.NKAlgebra PowerSeries Finset Filter Topology
open scoped ENNReal NNReal

section Basics

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]

/-- `f` has the majorant given by the coefficients of the real power series `m`. -/
def HasMajP (f : V → A) (t : ℝ) (m : PowerSeries ℝ) : Prop := HasMaj f 0 t (fun k => coeff k m)

/-- `m` has coefficients `≥ 0` and converges at `t`. -/
def OkP (t : ℝ) (m : PowerSeries ℝ) : Prop := (∀ k, 0 ≤ coeff k m) ∧ Summable (fun k => coeff k m * t ^ k)

theorem cauchy_coeff (m m' : PowerSeries ℝ) : cauchy (fun k => coeff k m) (fun k => coeff k m') = fun k => coeff k (m * m') := by
  funext k; rw [coeff_mul]; rfl

theorem OkP.add {t : ℝ} {m m' : PowerSeries ℝ} (h : OkP t m) (h' : OkP t m') : OkP t (m + m') :=
  ⟨fun k => by rw [map_add]; exact add_nonneg (h.1 k) (h'.1 k), by simpa [add_mul] using h.2.add h'.2⟩

theorem OkP.mul {t : ℝ} {m m' : PowerSeries ℝ} (h : OkP t m) (h' : OkP t m') : OkP t (m * m') :=
  ⟨fun k => by rw [coeff_mul]; exact Finset.sum_nonneg fun x _ => mul_nonneg (h.1 _) (h'.1 _), by
    have := (hasSum_cauchy h.2 h'.2).summable
    rw [cauchy_coeff] at this
    exact this⟩

end Basics

section Rules

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]

theorem HasMajP.nonneg {f : V → A} {t : ℝ} {m : PowerSeries ℝ} (h : HasMajP f t m) (k : ℕ) : 0 ≤ coeff k m := by
  obtain ⟨p, hp, -⟩ := h
  exact (norm_nonneg _).trans (hp k)

theorem hmP_mono {f : V → A} {t : ℝ} {m m' : PowerSeries ℝ} (h : HasMajP f t m) (hm : ∀ k, coeff k m ≤ coeff k m') : HasMajP f t m' :=
  hasMaj_mono h hm

theorem hmP_congr {f g : V → A} {t : ℝ} {m : PowerSeries ℝ} (h : HasMajP f t m) (hfg : ∀ h : V, g h = f h) : HasMajP g t m := by
  have : g = f := funext hfg
  rw [this]; exact h

theorem hmP_add {f g : V → A} {t : ℝ} {m m' : PowerSeries ℝ} (hf : HasMajP f t m) (hg : HasMajP g t m') : HasMajP (fun h => f h + g h) t (m + m') := by
  have := hasMaj_add hf hg
  exact hasMaj_mono this fun k => by simp [map_add]

theorem hmP_mul [NormOneClass A] {f g : V → A} {t : ℝ} {m m' : PowerSeries ℝ} (hf : HasMajP f t m) (hg : HasMajP g t m') (hm : OkP t m) (hm' : OkP t m') :
    HasMajP (fun h => f h * g h) t (m * m') := by
  have := hasMaj_mul hf hg hm.2 hm'.2
  rw [cauchy_coeff] at this
  exact this

theorem hmP_const (c : A) {c' : ℝ} (hc : ‖c‖ ≤ c') (t : ℝ) : HasMajP (fun _ : V => c) t (PowerSeries.C c') := by
  refine hasMaj_mono (hasMaj_const c 0 t) fun k => ?_
  by_cases hk : k = 0
  · subst hk; simpa using hc
  · simp [hk, coeff_C]

theorem hmP_clm {f : V → A} {t : ℝ} {m : PowerSeries ℝ} (L : A →L[ℂ] A) {c : ℝ} (hc : ‖L‖ ≤ c) (hf : HasMajP f t m) :
    HasMajP (fun h => L (f h)) t (PowerSeries.C c * m) := by
  have := hasMaj_clm_self L hf
  refine hasMaj_mono this fun k => ?_
  rw [coeff_C_mul]
  exact mul_le_mul_of_nonneg_right hc (hf.nonneg k)

theorem OkP.C {t : ℝ} {c : ℝ} (hc : 0 ≤ c) : OkP t (PowerSeries.C c) :=
  ⟨fun k => by by_cases hk : k = 0 <;> simp [coeff_C, hk, hc], (summable_of_ne_finset_zero (s := {0}) fun k hk => by simp at hk; simp [coeff_C, hk])⟩

theorem OkP.sub_le {t : ℝ} {m m' : PowerSeries ℝ} (h : OkP t m) (h' : OkP t m') (hle : ∀ k, coeff k m' ≤ coeff k m) : OkP t (m - m') :=
  ⟨fun k => by rw [map_sub]; linarith [hle k], by simpa [map_sub, sub_mul] using h.2.sub h'.2⟩

end Rules

section Blocks

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]

theorem okP_sub_of_hm {f : V → A} {t : ℝ} {m m' : PowerSeries ℝ} (h : OkP t m) (h' : OkP t m') (hd : HasMajP f t (m - m')) : OkP t (m - m') :=
  ⟨fun k => hd.nonneg k, by simpa [map_sub, sub_mul] using h.2.sub h'.2⟩

/-- **A block**: `X h a` with the majorant operator `M` of its increments. For `a`, `b` with majorants `e' ≤ e` and `a − b` with `e − e'`:
`X h (a h) − X 0 0` has `M e` (and the same for `b`, `e'`), and `X h (a h) − X h (b h)` has `M e − M e'`. -/
def Blk (t : ℝ) (X : V → A → A) (M : PowerSeries ℝ → PowerSeries ℝ) : Prop :=
  (∀ e, OkP t e → OkP t (M e)) ∧
  ∀ (a b : V → A) (e e' : PowerSeries ℝ), OkP t e → OkP t e' → (∀ k, coeff k e' ≤ coeff k e) → HasMajP a t e → HasMajP b t e' →
    HasMajP (fun h => a h - b h) t (e - e') →
    HasMajP (fun h => X h (a h) - X 0 0) t (M e) ∧ HasMajP (fun h => X h (b h) - X 0 0) t (M e') ∧
      HasMajP (fun h => X h (a h) - X h (b h)) t (M e - M e')

theorem blk_const (t : ℝ) (c : A) : Blk (V := V) t (fun _ _ => c) (fun _ => 0) := by
  have h0 : HasMajP (fun _ : V => (0 : A)) t 0 := by simpa using hmP_const (V := V) (A := A) (0 : A) (c' := 0) (by simp) t
  refine ⟨fun _ _ => ⟨fun k => by simp, by simp⟩, fun a b e e' _ _ _ _ _ _ => ?_⟩
  have : (fun h : V => c - c) = fun _ => (0 : A) := funext fun _ => sub_self _
  simp only [this]
  exact ⟨h0, h0, by simpa using h0⟩

theorem blk_lin (t : ℝ) (Y₀ : A) (L : V →L[ℂ] A) (hL : ‖L‖ ≤ 1) : Blk t (fun h _ => Y₀ + L h) (fun _ => PowerSeries.X) := by
  have hX : OkP t (PowerSeries.X : PowerSeries ℝ) :=
    ⟨fun k => by by_cases hk : k = 1 <;> simp [coeff_X, hk], summable_of_ne_finset_zero (s := {1}) fun k hk => by simp at hk; simp [coeff_X, hk]⟩
  have hl : HasMajP (fun h => L h) t PowerSeries.X := by
    refine hasMaj_mono (hasMaj_linear L 0 t) fun k => ?_
    rcases k with _ | _ | k <;> simp [coeff_X, hL]
  refine ⟨fun _ _ => hX, fun a b e e' _ _ _ _ _ _ => ?_⟩
  have h1 : HasMajP (fun h => Y₀ + L (h) - (Y₀ + L 0)) t PowerSeries.X := hmP_congr hl fun h => by simp
  refine ⟨h1, h1, ?_⟩
  have : (fun h : V => (Y₀ + L h) - (Y₀ + L h)) = fun _ => (0 : A) := funext fun _ => sub_self _
  simp only [this]
  simpa using (by simpa using hmP_const (V := V) (A := A) (0 : A) (c' := 0) (by simp) t : HasMajP (fun _ : V => (0 : A)) t 0)

theorem blk_id (t : ℝ) (E₀ : A) : Blk (V := V) t (fun _ a => E₀ + a) (fun e => e) := by
  refine ⟨fun _ h => h, fun a b e e' _ _ _ ha hb hab => ?_⟩
  refine ⟨hmP_congr ha fun h => by simp, hmP_congr hb fun h => by simp, hmP_congr hab fun h => by simp⟩

theorem blk_add {t : ℝ} {X Y : V → A → A} {MX MY : PowerSeries ℝ → PowerSeries ℝ} (hX : Blk t X MX) (hY : Blk t Y MY) :
    Blk t (fun h a => X h a + Y h a) (fun e => MX e + MY e) := by
  refine ⟨fun e he => (hX.1 e he).add (hY.1 e he), fun a b e e' he he' hle ha hb hab => ?_⟩
  obtain ⟨x1, x2, x3⟩ := hX.2 a b e e' he he' hle ha hb hab
  obtain ⟨y1, y2, y3⟩ := hY.2 a b e e' he he' hle ha hb hab
  refine ⟨hmP_congr (hmP_add x1 y1) fun h => by ring, hmP_congr (hmP_add x2 y2) fun h => by ring, ?_⟩
  have := hmP_add x3 y3
  refine hmP_mono (hmP_congr this fun h => by ring) fun k => ?_
  simp only [map_add, map_sub]; linarith

theorem blk_clm {t : ℝ} {X : V → A → A} {M : PowerSeries ℝ → PowerSeries ℝ} (hX : Blk t X M) (L : A →L[ℂ] A) {c : ℝ} (hc0 : 0 ≤ c) (hc : ‖L‖ ≤ c) :
    Blk t (fun h a => L (X h a)) (fun e => PowerSeries.C c * M e) := by
  refine ⟨fun e he => (OkP.C hc0).mul (hX.1 e he), fun a b e e' he he' hle ha hb hab => ?_⟩
  obtain ⟨x1, x2, x3⟩ := hX.2 a b e e' he he' hle ha hb hab
  refine ⟨hmP_congr (hmP_clm L hc x1) fun h => by simp, hmP_congr (hmP_clm L hc x2) fun h => by simp, ?_⟩
  have := hmP_clm L hc x3
  refine hmP_mono (hmP_congr this fun h => by simp) fun k => ?_
  simp [mul_sub]

end Blocks

section Mul

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]

theorem blk_mul {t : ℝ} {X Y : V → A → A} {MX MY : PowerSeries ℝ → PowerSeries ℝ} (hX : Blk t X MX) (hY : Blk t Y MY) {x' y' : ℝ} (hx0 : 0 ≤ x') (hy0 : 0 ≤ y')
    (hx : ‖X 0 0‖ ≤ x') (hy : ‖Y 0 0‖ ≤ y') :
    Blk t (fun h a => X h a * Y h a) (fun e => MX e * PowerSeries.C y' + PowerSeries.C x' * MY e + MX e * MY e) := by
  refine ⟨fun e he => (((hX.1 e he).mul (OkP.C hy0)).add ((OkP.C hx0).mul (hY.1 e he))).add ((hX.1 e he).mul (hY.1 e he)),
    fun a b e e' he he' hle ha hb hab => ?_⟩
  obtain ⟨x1, x2, x3⟩ := hX.2 a b e e' he he' hle ha hb hab
  obtain ⟨y1, y2, y3⟩ := hY.2 a b e e' he he' hle ha hb hab
  have cx := hmP_const (V := V) (X 0 0) hx t
  have cy := hmP_const (V := V) (Y 0 0) hy t
  have okx := hX.1 e he; have okx' := hX.1 e' he'; have oky := hY.1 e he; have oky' := hY.1 e' he'
  -- the value at a given function
  have val : ∀ (c : V → A) (e₁ : PowerSeries ℝ), OkP t e₁ → HasMajP (fun h => X h (c h) - X 0 0) t (MX e₁) → HasMajP (fun h => Y h (c h) - Y 0 0) t (MY e₁) →
      OkP t (MX e₁) → OkP t (MY e₁) →
      HasMajP (fun h => X h (c h) * Y h (c h) - X 0 0 * Y 0 0) t (MX e₁ * PowerSeries.C y' + PowerSeries.C x' * MY e₁ + MX e₁ * MY e₁) := by
    intro c e₁ _ hxc hyc ox oy
    have := hmP_add (hmP_add (hmP_mul hxc cy ox (OkP.C hy0)) (hmP_mul cx hyc (OkP.C hx0) oy)) (hmP_mul hxc hyc ox oy)
    exact hmP_congr this fun h => by ring
  refine ⟨val a e he x1 y1 okx oky, val b e' he' x2 y2 okx' oky', ?_⟩
  -- the difference
  have hYa : HasMajP (fun h => Y h (a h)) t (PowerSeries.C y' + MY e) :=
    hmP_congr (hmP_add cy y1) fun h => by ring
  have hXb : HasMajP (fun h => X h (b h)) t (PowerSeries.C x' + MX e') :=
    hmP_congr (hmP_add cx x2) fun h => by ring
  have oxd := okP_sub_of_hm okx okx' x3
  have oyd := okP_sub_of_hm oky oky' y3
  have := hmP_add (hmP_mul x3 hYa oxd ((OkP.C hy0).add oky)) (hmP_mul hXb y3 ((OkP.C hx0).add okx') oyd)
  refine hmP_mono (hmP_congr this fun h => by ring) fun k => ?_
  have e1 : (MX e - MX e') * (PowerSeries.C y' + MY e) + (PowerSeries.C x' + MX e') * (MY e - MY e') =
      (MX e * PowerSeries.C y' + PowerSeries.C x' * MY e + MX e * MY e) - (MX e' * PowerSeries.C y' + PowerSeries.C x' * MY e' + MX e' * MY e') := by ring
  rw [e1]

end Mul

section Op

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]

/-- `f h − f 0` has the majorant of `f` without its zeroth coefficient. -/
theorem hasMaj_drop0 {f : V → S ρ} {t : ℝ} {s : ℕ → ℝ} (ht : 0 < t) (hf : HasMaj f 0 t s) :
    HasMaj (fun h => f h - f 0) 0 t (fun k => if k = 0 then 0 else s k) := by
  obtain ⟨p, hp, hpf⟩ := hf
  refine ⟨fun k => if k = 0 then 0 else p k, fun k => ?_, fun h hh => ?_⟩
  · by_cases hk : k = 0
    · simp [hk]
    · simpa [hk] using hp k
  · have h0 := hpf 0 (by simpa using ht)
    have h1 : ∀ k : ℕ, k ≠ 0 → p k (fun _ => (0 : V)) = 0 := fun k hk => (p k).map_coord_zero ⟨0, Nat.pos_of_ne_zero hk⟩ rfl
    have h2 := hasSum_single (f := fun k => p k (fun _ => (0 : V))) 0 h1
    rw [add_zero] at h0
    have h3 : f 0 = p 0 (fun _ => (0 : V)) := by
      have := h0.unique h2
      simpa using this
    have hsub := (hpf h hh).sub (hasSum_ite_eq (0 : ℕ) (p 0 (fun _ => h)))
    convert hsub using 1
    · funext k
      by_cases hk : k = 0
      · subst hk; simp
      · simp [hk]
    · rw [zero_add, h3]
      have : (fun _ : Fin 0 => h) = (fun _ : Fin 0 => (0 : V)) := Subsingleton.elim _ _
      rw [this]

end Op

section Op2

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]

theorem Tfam_zero {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω₀ : ℂ} (hω : ω₀.re ≠ 0) (f : S ρ) : Tfam a ω₀ 0 f = f := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_Tfam ha hω (by simp) f p]
  simp

/-- The geometric series `Σ ϑᵏ Xᵏ` without its constant term. -/
noncomputable def kone (ϑ : ℝ) : PowerSeries ℝ := PowerSeries.mk fun k => if k = 0 then 0 else ϑ ^ k

theorem okP_kone {ϑ t : ℝ} (hϑ : 0 ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1) : OkP t (kone ϑ) := by
  refine ⟨fun k => by by_cases hk : k = 0 <;> simp [kone, hk, hϑ], ?_⟩
  have := (summable_geometric_of_lt_one (mul_nonneg hϑ ht.le) hϑt)
  refine (summable_nat_add_iff 1).1 ?_
  refine (this.mul_left (ϑ * t)).congr fun k => ?_
  simp [kone, mul_pow, pow_succ]
  ring

/-- **The operator family on a block.** `X ↦ T(δ h) X`, `T(z) = Σ zᵏ Tₖ`: the increments have `(1 + K) M + K x′`, `K = Σ_{k ≥ 1} ϑᵏ Xᵏ`. -/
theorem blk_op {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω₀ : ℂ} (hω : ω₀.re ≠ 0) {ϑ t : ℝ} (hϑ : 1 / |ω₀.re| ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1)
    (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1) {X : V → S ρ → S ρ} {M : PowerSeries ℝ → PowerSeries ℝ} (hX : Blk t X M) {x' : ℝ} (hx0 : 0 ≤ x') (hx : ‖X 0 0‖ ≤ x') :
    Blk t (fun h b => Tfam a ω₀ (δ h) (X h b)) (fun e => (1 + kone ϑ) * M e + kone ϑ * PowerSeries.C x') := by
  have hϑ0 : 0 ≤ ϑ := (by positivity : (0 : ℝ) ≤ 1 / |ω₀.re|).trans hϑ
  have ok1 : OkP t (1 + kone ϑ) := by
    have : (1 : PowerSeries ℝ) = PowerSeries.C 1 := by simp
    rw [this]; exact (OkP.C zero_le_one).add (okP_kone hϑ0 ht hϑt)
  have hid : ∀ b : S ρ, Tfam a ω₀ (δ 0) b = b := fun b => by rw [map_zero]; exact Tfam_zero ha hω b
  -- the coefficients of `1 + kone`
  have hk : ∀ k, coeff k (1 + kone ϑ) = ϑ ^ k := fun k => by
    by_cases h0 : k = 0 <;> simp [kone, h0, coeff_one]
  refine ⟨fun e he => (ok1.mul (hX.1 e he)).add ((okP_kone hϑ0 ht hϑt).mul (OkP.C hx0)), fun a₁ b₁ e e' he he' hle ha₁ hb₁ hab => ?_⟩
  obtain ⟨x1, x2, x3⟩ := hX.2 a₁ b₁ e e' he he' hle ha₁ hb₁ hab
  have tfam : ∀ {U : V → S ρ} {m : PowerSeries ℝ}, HasMajP U t m → OkP t m → HasMajP (fun h => Tfam a ω₀ (δ h) (U h)) t ((1 + kone ϑ) * m) := by
    intro U m hU om
    have := hasMaj_Tfam ha hω hϑ ht hϑt δ hδ hU om.2
    have e : (fun k => coeff k ((1 + kone ϑ) * m)) = cauchy (fun k => ϑ ^ k) (fun k => coeff k m) := by
      funext k; rw [coeff_mul]; simp [cauchy, hk]
    rw [HasMajP, e]; exact this
  have hconst : HasMajP (fun h => Tfam a ω₀ (δ h) (X 0 0) - X 0 0) t (kone ϑ * PowerSeries.C x') := by
    have h1 := tfam (U := fun _ => X 0 0) (hmP_const (V := V) (X 0 0) hx t) (OkP.C hx0)
    have h2 := hasMaj_drop0 ht h1
    refine hmP_congr (hasMaj_mono h2 fun k => ?_) fun h => by simp [Tfam_zero ha hω]
    by_cases h0 : k = 0
    · simp [h0, kone]
    · simp only [h0, ite_false, coeff_mul_C, kone]
      simp [h0]
  have key : ∀ (c : V → S ρ) (m : PowerSeries ℝ), HasMajP (fun h => X h (c h) - X 0 0) t m → OkP t m →
      HasMajP (fun h => Tfam a ω₀ (δ h) (X h (c h)) - Tfam a ω₀ (δ 0) (X 0 0)) t ((1 + kone ϑ) * m + kone ϑ * PowerSeries.C x') := by
    intro c m hc om
    have := hmP_add (tfam hc om) hconst
    refine hmP_congr this fun h => ?_
    simp only [hid, map_sub]; abel
  refine ⟨key a₁ (M e) x1 (hX.1 e he), key b₁ (M e') x2 (hX.1 e' he'), ?_⟩
  have oxd := okP_sub_of_hm (hX.1 e he) (hX.1 e' he') x3
  have := tfam x3 oxd
  refine hmP_mono (hmP_congr this fun h => by simp [map_sub]) fun k => ?_
  have e1 : (1 + kone ϑ) * (M e - M e') = ((1 + kone ϑ) * M e + kone ϑ * PowerSeries.C x') - ((1 + kone ϑ) * M e' + kone ϑ * PowerSeries.C x') := by ring
  rw [e1]

end Op2

section Exp

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]

theorem cpow_coeff (S : PowerSeries ℝ) (n : ℕ) : cpow (fun k => coeff k S) n = fun k => coeff k (S ^ n) := by
  induction n with
  | zero => funext k; simp [cpow, coeff_one]
  | succ n ih =>
    funext k
    show cauchy (fun k => coeff k S) (cpow (fun k => coeff k S) n) k = _
    rw [ih, cauchy_coeff, pow_succ']

theorem OkP.pow {t : ℝ} {S : PowerSeries ℝ} (h : OkP t S) (n : ℕ) : OkP t (S ^ n) := by
  induction n with
  | zero => rw [pow_zero]; simpa using OkP.C (t := t) zero_le_one
  | succ n ih => rw [pow_succ']; exact h.mul ih

theorem hmP_pow_sub {f g : V → A} {t : ℝ} {S S' : PowerSeries ℝ} (hS : OkP t S) (hS' : OkP t S') (hf : HasMajP f t S) (hg : HasMajP g t S')
    (hfg : HasMajP (fun h => f h - g h) t (S - S')) (n : ℕ) : HasMajP (fun h => f h ^ n - g h ^ n) t (S ^ n - S' ^ n) := by
  have hgn : ∀ n, HasMajP (fun h => g h ^ n) t (S' ^ n) := fun n => by
    have := hasMaj_pow hg hS'.2 n
    rw [HasMajP]
    rw [cpow_coeff] at this
    exact this
  induction n with
  | zero =>
    have h0 : HasMajP (fun _ : V => (0 : A)) t 0 := by simpa using hmP_const (V := V) (A := A) (0 : A) (c' := 0) (by simp) t
    simpa using h0
  | succ n ih =>
    have oS := okP_sub_of_hm (hS.pow n) (hS'.pow n) ih
    have oSS := okP_sub_of_hm hS hS' hfg
    have := hmP_add (hmP_mul hf ih hS oS) (hmP_mul hfg (hgn n) oSS (hS'.pow n))
    refine hmP_congr (hmP_mono this fun k => ?_) fun h => by ring
    have e1 : S * (S ^ n - S' ^ n) + (S - S') * S' ^ n = S ^ (n + 1) - S' ^ (n + 1) := by ring
    rw [e1]

end Exp

section Exp2

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]

/-- The majorant of `exp f − 1`: `Σ_{n ≥ 1} Sⁿ/n!`. -/
noncomputable def xmP (S : PowerSeries ℝ) : PowerSeries ℝ := PowerSeries.mk fun k => ∑' n : ℕ, (((n + 1).factorial : ℝ))⁻¹ * coeff k (S ^ (n + 1))

theorem exp_sub_one_hasSum (x : A) : HasSum (fun n : ℕ => (((n + 1).factorial : ℂ))⁻¹ • x ^ (n + 1)) (NormedSpace.exp x - 1) := by
  have hs := (NormedSpace.expSeries_summable' (𝕂 := ℂ) x).hasSum
  have h2 := (hasSum_nat_add_iff' 1).2 hs
  rw [NormedSpace.exp_eq_tsum ℂ]
  simpa [hs.tsum_eq] using h2

theorem xm_row {t : ℝ} {S : PowerSeries ℝ} (hS : OkP t S) (n : ℕ) :
    HasSum (fun k => (((n + 1).factorial : ℝ))⁻¹ * coeff k (S ^ (n + 1)) * t ^ k) ((((n + 1).factorial : ℝ))⁻¹ * (∑' k, coeff k S * t ^ k) ^ (n + 1)) := by
  have := (hasSum_cpow hS.2 (n + 1)).mul_left (((n + 1).factorial : ℝ))⁻¹
  rw [cpow_coeff] at this
  simpa only [mul_assoc] using this

theorem xm_double {t : ℝ} (ht : 0 ≤ t) {S : PowerSeries ℝ} (hS : OkP t S) :
    Summable (fun nk : ℕ × ℕ => (((nk.1 + 1).factorial : ℝ))⁻¹ * coeff nk.2 (S ^ (nk.1 + 1)) * t ^ nk.2) := by
  have hnn : 0 ≤ fun nk : ℕ × ℕ => (((nk.1 + 1).factorial : ℝ))⁻¹ * coeff nk.2 (S ^ (nk.1 + 1)) * t ^ nk.2 := fun nk =>
    mul_nonneg (mul_nonneg (by positivity) ((hS.pow _).1 _)) (pow_nonneg ht _)
  refine (summable_prod_of_nonneg hnn).2 ⟨fun n => (xm_row hS n).summable, ?_⟩
  have h2 := (summable_nat_add_iff 1).2 (Real.summable_pow_div_factorial (∑' k, coeff k S * t ^ k))
  refine h2.congr fun n => ?_
  simp only [(xm_row hS n).tsum_eq]
  rw [div_eq_inv_mul]

end Exp2

section Exp3

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]

theorem xm_col {t : ℝ} (ht : 0 < t) {S : PowerSeries ℝ} (hS : OkP t S) (k : ℕ) : Summable (fun n : ℕ => (((n + 1).factorial : ℝ))⁻¹ * coeff k (S ^ (n + 1))) := by
  have hsw : Summable (fun kn : ℕ × ℕ => (((kn.2 + 1).factorial : ℝ))⁻¹ * coeff kn.1 (S ^ (kn.2 + 1)) * t ^ kn.1) :=
    (Equiv.prodComm ℕ ℕ).summable_iff.2 (xm_double ht.le hS)
  have h2 := (hsw.prod_factor k).mul_right ((t ^ k)⁻¹)
  refine h2.congr fun n => ?_
  field_simp

theorem coeff_xmP (S : PowerSeries ℝ) (k : ℕ) : coeff k (xmP S) = ∑' n : ℕ, (((n + 1).factorial : ℝ))⁻¹ * coeff k (S ^ (n + 1)) := by
  simp [xmP]

theorem okP_xmP {t : ℝ} (ht : 0 < t) {S : PowerSeries ℝ} (hS : OkP t S) : OkP t (xmP S) := by
  refine ⟨fun k => ?_, ?_⟩
  · rw [coeff_xmP]; exact tsum_nonneg fun n => mul_nonneg (by positivity) ((hS.pow _).1 _)
  · have hsw : Summable (fun kn : ℕ × ℕ => (((kn.2 + 1).factorial : ℝ))⁻¹ * coeff kn.1 (S ^ (kn.2 + 1)) * t ^ kn.1) :=
      (Equiv.prodComm ℕ ℕ).summable_iff.2 (xm_double ht.le hS)
    refine hsw.prod.congr fun k => ?_
    simp only [coeff_xmP]
    rw [← tsum_mul_right]

/-- **`exp` on a difference.** -/
theorem hmP_exp_sub {f g : V → A} {t : ℝ} (ht : 0 < t) {S S' : PowerSeries ℝ} (hS : OkP t S) (hS' : OkP t S') (hf : HasMajP f t S) (hg : HasMajP g t S')
    (hfg : HasMajP (fun h => f h - g h) t (S - S')) :
    HasMajP (fun h => NormedSpace.exp (f h) - NormedSpace.exp (g h)) t (xmP S - xmP S') := by
  have hcn : ∀ n : ℕ, ‖(((n + 1).factorial : ℂ))⁻¹‖ = (((n + 1).factorial : ℝ))⁻¹ := fun n => by
    rw [norm_inv, Complex.norm_natCast]
  have hterm : ∀ n : ℕ, HasMaj (fun x => (((n + 1).factorial : ℂ))⁻¹ • (f x ^ (n + 1) - g x ^ (n + 1))) 0 t
      (fun k => (((n + 1).factorial : ℝ))⁻¹ * (coeff k (S ^ (n + 1)) - coeff k (S' ^ (n + 1)))) := fun n => by
    have := hasMaj_smul (((n + 1).factorial : ℂ))⁻¹ (hmP_pow_sub hS hS' hf hg hfg (n + 1))
    simpa only [hcn, map_sub] using this
  have hsum : Summable (fun nk : ℕ × ℕ => (((nk.1 + 1).factorial : ℝ))⁻¹ * (coeff nk.2 (S ^ (nk.1 + 1)) - coeff nk.2 (S' ^ (nk.1 + 1))) * t ^ nk.2) := by
    refine ((xm_double ht.le hS).sub (xm_double ht.le hS')).congr fun nk => ?_
    ring
  obtain ⟨p, hp, hpf⟩ := hasMaj_tsum ht hterm hsum
  have hsub : ∀ k, ∑' n : ℕ, (((n + 1).factorial : ℝ))⁻¹ * (coeff k (S ^ (n + 1)) - coeff k (S' ^ (n + 1))) = coeff k (xmP S - xmP S') := fun k => by
    rw [map_sub, coeff_xmP, coeff_xmP, ← (xm_col ht hS k).tsum_sub (xm_col ht hS' k)]
    exact tsum_congr fun n => by ring
  refine ⟨p, fun k => (hp k).trans (le_of_eq (hsub k)), fun h hh => ?_⟩
  have := hpf h hh
  have e : ∑' n : ℕ, (((n + 1).factorial : ℂ))⁻¹ • (f (0 + h) ^ (n + 1) - g (0 + h) ^ (n + 1)) = NormedSpace.exp (f (0 + h)) - NormedSpace.exp (g (0 + h)) := by
    have := (exp_sub_one_hasSum (f (0 + h))).sub (exp_sub_one_hasSum (g (0 + h)))
    rw [show NormedSpace.exp (f (0 + h)) - NormedSpace.exp (g (0 + h)) = NormedSpace.exp (f (0 + h)) - 1 - (NormedSpace.exp (g (0 + h)) - 1) by abel]
    rw [← this.tsum_eq]
    exact tsum_congr fun n => by rw [smul_sub]
  simp only at this
  rwa [e] at this

end Exp3

section BlkExp

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]

theorem xmP_zero : xmP 0 = 0 := by
  ext k; simp [coeff_xmP]

/-- **`exp` of a block** with `Y 0 0 = 0`: the increments have `Σ_{n ≥ 1} Mⁿ/n!`. -/
theorem blk_exp {t : ℝ} (ht : 0 < t) {Y : V → A → A} {M : PowerSeries ℝ → PowerSeries ℝ} (hY : Blk t Y M) (h0 : Y 0 0 = 0) :
    Blk t (fun h a => NormedSpace.exp (Y h a)) (fun e => xmP (M e)) := by
  refine ⟨fun e he => okP_xmP ht (hY.1 e he), fun a b e e' he he' hle ha hb hab => ?_⟩
  obtain ⟨y1, y2, y3⟩ := hY.2 a b e e' he he' hle ha hb hab
  have hzero : HasMajP (fun _ : V => (0 : A)) t 0 := by simpa using hmP_const (V := V) (A := A) (0 : A) (c' := 0) (by simp) t
  have hz : OkP t (0 : PowerSeries ℝ) := by simpa using OkP.C (t := t) le_rfl
  have val : ∀ (c : V → A) (m : PowerSeries ℝ), OkP t m → HasMajP (fun h => Y h (c h) - Y 0 0) t m →
      HasMajP (fun h => NormedSpace.exp (Y h (c h)) - NormedSpace.exp (Y 0 0)) t (xmP m) := by
    intro c m om hm
    have hm' : HasMajP (fun h => Y h (c h)) t m := hmP_congr hm fun h => by simp [h0]
    have hfg : HasMajP (fun h => Y h (c h) - (fun _ : V => (0 : A)) h) t (m - 0) := by simpa using hm'
    have := hmP_exp_sub ht om hz hm' hzero hfg
    rw [xmP_zero, sub_zero] at this
    refine hmP_congr this fun h => ?_
    simp [h0]
  exact ⟨val a _ (hY.1 e he) y1, val b _ (hY.1 e' he') y2, hmP_exp_sub ht (hY.1 e he) (hY.1 e' he') (hmP_congr y1 fun h => by simp [h0]) (hmP_congr y2 fun h => by simp [h0]) y3⟩

end BlkExp

section Field

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]

/-- `a ↦ ½ ∫ a`. -/
noncomputable def Ldop (ρ : ℝ) [Fact (0 < ρ)] : S ρ →L[ℂ] S ρ := (1 / 2 : ℂ) • integ ρ 0

/-- `x ↦ c u x`. -/
noncomputable def uMulC (ρ : ℝ) [Fact (0 < ρ)] (c : ℂ) : S ρ →L[ℂ] S ρ := c • ContinuousLinearMap.mul ℂ (S ρ) (uEl ρ)

theorem uMulC_apply (c : ℂ) (x : S ρ) : uMulC ρ c x = c • (uEl ρ * x) := rfl

theorem norm_uMulC_le (c : ℂ) : ‖uMulC ρ c‖ ≤ ‖c‖ * ρ := by
  unfold uMulC
  have h1 : ‖(c • ContinuousLinearMap.mul ℂ (S ρ) (uEl ρ) : S ρ →L[ℂ] S ρ)‖ = ‖c‖ * ‖ContinuousLinearMap.mul ℂ (S ρ) (uEl ρ)‖ := norm_smul _ _
  rw [h1]
  exact mul_le_mul_of_nonneg_left ((ContinuousLinearMap.opNorm_mul_apply_le ℂ (S ρ) (uEl ρ)).trans norm_uEl_le) (norm_nonneg _)

theorem norm_Ldop_le : ‖Ldop ρ‖ ≤ ρ / 2 := by
  have h1 : ‖Ldop ρ‖ = ‖(1 / 2 : ℂ)‖ * ‖(integ ρ 0 : S ρ →L[ℂ] S ρ)‖ := norm_smul _ _
  have h2 : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by simp
  have h3 := norm_integ_le (ρ := ρ) (k := 0)
  rw [h1, h2]; linarith

/-- The map `F` as a block: `h, a ↦ H_e(Q)` with `Q = P + e₁ u E (P − E)`, `E = E₀ + a`, `P = ½ (Y² + e u Z²)`, `Z = B(ω₀ + δ h) (c Y)`, `c = c₀ exp(½ ∫ a)`, `Y = Y₀ + L h`. -/
noncomputable def Ffun (e : ℝ) (ω : ℂ) (δ : V →L[ℂ] ℂ) (L : V →L[ℂ] S ρ) (Y₀ E₀ : S ρ) (h : V) (a : S ρ) : S ρ :=
  let c := cOf ρ E₀ * NormedSpace.exp (Ldop ρ (0 + a))
  let Y := Y₀ + L h
  let Z := Tfam (fun p : Idx => 2 * ((p.1 : ℝ) + 1)) ω (δ h) (Bop ρ 0 ω (c * Y))
  let P := (1 / 2 : ℂ) • (Y * Y + (e : ℂ) • (uEl ρ * (Z * Z)))
  let E := E₀ + a
  Hop ρ 0 e (P + (e1 e : ℂ) • (uEl ρ * (E * (P - E))))

end Field

section Tree

theorem norm_smul_id_le {ρ : ℝ} [Fact (0 < ρ)] (c : ℂ) : ‖(c • ContinuousLinearMap.id ℂ (S ρ) : S ρ →L[ℂ] S ρ)‖ ≤ ‖c‖ := by
  have h1 : ‖(c • ContinuousLinearMap.id ℂ (S ρ) : S ρ →L[ℂ] S ρ)‖ = ‖c‖ * ‖(ContinuousLinearMap.id ℂ (S ρ) : S ρ →L[ℂ] S ρ)‖ := norm_smul _ _
  rw [h1]; exact mul_le_of_le_one_right (norm_nonneg _) ContinuousLinearMap.norm_id_le

theorem blk_congr {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] {t : ℝ} {X X' : V → A → A}
    {M : PowerSeries ℝ → PowerSeries ℝ} (hh : ∀ h a, X h a = X' h a) (hX : Blk t X M) : Blk t X' M := by
  have : X = X' := funext fun h => funext fun a => hh h a
  rw [← this]; exact hX

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]

theorem blk_Ffun {t : ℝ} (ht : 0 < t) {e eb tb : ℝ} (he : 0 ≤ e) (he1 : e < 1) (heb : e ≤ eb) (htb : e1 e ≤ tb) {ω : ℝ} (hω : ω ≠ 0) {ϑ : ℝ} (hϑ : 1 / |ω| ≤ ϑ) (hϑt : ϑ * t < 1)
    (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1) (L : V →L[ℂ] S ρ) (hL : ‖L‖ ≤ 1) (Y₀ E₀ : S ρ)
    {nY nc nZ nE gH : ℝ} (hnY : 0 ≤ nY) (hnc : 0 ≤ nc) (hnZ : 0 ≤ nZ) (hnE : 0 ≤ nE) (hgH : 0 ≤ gH) (hH : ‖Hop ρ 0 e‖ ≤ gH)
    (hY : ‖Y₀‖ ≤ nY) (hc : ‖cOf ρ E₀‖ ≤ nc) (hZ : ‖Bop ρ 0 (ω : ℂ) (cOf ρ E₀ * Y₀)‖ ≤ nZ) (hE : ‖E₀‖ ≤ nE) (hP : ‖(1 / 2 : ℂ) • (Y₀ * Y₀ + (e : ℂ) • (uEl ρ * (Bop ρ 0 (ω : ℂ) (cOf ρ E₀ * Y₀) * Bop ρ 0 (ω : ℂ) (cOf ρ E₀ * Y₀))))‖ ≤ (nY * nY + eb * ρ * (nZ * nZ)) / 2) :
    ∃ M : PowerSeries ℝ → PowerSeries ℝ, Blk t (Ffun e (ω : ℂ) δ L Y₀ E₀) M ∧ ∀ E' : PowerSeries ℝ, M E' = stepPoly (PowerSeries.C nY) (PowerSeries.C nZ) (PowerSeries.C nE)
      (PowerSeries.C nc * PowerSeries.C (1 / ρ)) (PowerSeries.C (eb * ρ)) (PowerSeries.C (tb * ρ)) (PowerSeries.C gH) 0 (PowerSeries.C (1 / 2)) PowerSeries.X E' (kone ϑ)
      (xmP (PowerSeries.C (ρ / 2) * E')) := by
  have hρ : 0 < ρ := Fact.out
  have hre : ((ω : ℂ)).re ≠ 0 := by simpa using hω
  have hB' : ∀ p : Idx, 0 ≤ (fun p : Idx => 2 * ((p.1 : ℝ) + 1)) p := fun p => by simp only; positivity
  have e1nn : 0 ≤ e1 e := div_nonneg he (by linarith)
  -- the pieces
  have Yb := blk_lin t Y₀ L hL
  have Eb := blk_id (V := V) t E₀
  have Ldb := blk_clm (blk_id (V := V) t (0 : S ρ)) (Ldop ρ) (c := ρ / 2) (by positivity) norm_Ldop_le
  have Xib := blk_exp ht Ldb (by simp)
  have cb := blk_mul (blk_const (V := V) t (cOf ρ E₀)) Xib (x' := nc) (y' := 1) hnc zero_le_one hc (by simp)
  have Wb := blk_mul cb Yb (x' := nc) (y' := nY) hnc hnY (by simpa using hc) (by simpa using hY)
  have Z0b := blk_clm Wb (Bop ρ 0 (ω : ℂ)) (c := 1 / ρ) (by positivity) (norm_Bop_real_le (ρ := ρ) (k := 0) hω)
  have Zb := blk_op hB' hre (by simpa using hϑ) ht hϑt δ hδ Z0b (x' := nZ) hnZ (by simpa using hZ)
  have ZZb := blk_mul Zb Zb (x' := nZ) (y' := nZ) hnZ hnZ (by simpa [Tfam_zero hB' hre] using hZ) (by simpa [Tfam_zero hB' hre] using hZ)
  have heb0 : 0 ≤ eb := he.trans heb
  have e1nn' : 0 ≤ tb := e1nn.trans htb
  have Lz := blk_clm ZZb (uMulC ρ (e : ℂ)) (c := eb * ρ) (by positivity)
    ((norm_uMulC_le _).trans (by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg he]; exact mul_le_mul_of_nonneg_right heb hρ.le))
  have YYb := blk_mul Yb Yb (x' := nY) (y' := nY) hnY hnY (by simpa using hY) (by simpa using hY)
  have Pin := blk_add YYb Lz
  have Pb := blk_clm Pin ((1 / 2 : ℂ) • ContinuousLinearMap.id ℂ (S ρ)) (c := 1 / 2) (by norm_num) ((norm_smul_id_le _).trans (by simp))
  have nEb := blk_clm Eb ((-1 : ℂ) • ContinuousLinearMap.id ℂ (S ρ)) (c := 1) zero_le_one ((norm_smul_id_le _).trans (by simp))
  have PmE := blk_add Pb nEb
  have EPb := blk_mul Eb PmE (x' := nE) (y' := (nY * nY + eb * ρ * (nZ * nZ)) / 2 + nE) hnE (by positivity) (by simpa using hE) (by
    simp only [Tfam_zero hB' hre, uMulC_apply, map_zero, add_zero, smul_apply, ContinuousLinearMap.id_apply, NormedSpace.exp_zero, mul_one]
    refine (norm_add_le _ _).trans (add_le_add hP ?_)
    rw [norm_smul]; simpa using hE)
  have uEPb := blk_clm EPb (uMulC ρ (e1 e : ℂ)) (c := tb * ρ) (by positivity)
    ((norm_uMulC_le _).trans (by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg e1nn]; exact mul_le_mul_of_nonneg_right htb hρ.le))
  have Qb := blk_add Pb uEPb
  have Fb := blk_clm Qb (Hop ρ 0 e) hgH hH
  refine ⟨_, blk_congr (fun h a => ?_) Fb, fun E' => ?_⟩
  simp only [Ffun, uMulC_apply, smul_apply, ContinuousLinearMap.id_apply, neg_smul, one_smul, sub_eq_add_neg, neg_apply]
  have hy : PowerSeries.C ((nY * nY + eb * ρ * (nZ * nZ)) / 2 + nE) = PowerSeries.C (1 / 2) * (PowerSeries.C nY * PowerSeries.C nY + PowerSeries.C (eb * ρ) * (PowerSeries.C nZ * PowerSeries.C nZ)) + PowerSeries.C nE := by
    rw [show (nY * nY + eb * ρ * (nZ * nZ)) / 2 + nE = 1 / 2 * (nY * nY + eb * ρ * (nZ * nZ)) + nE by ring]
    simp only [map_add, map_mul]
  rw [hy]
  simp only [stepPoly, map_one]
  ring

end Tree

section Sums

/-- The series that converge at `s` with coefficients `≥ 0` form a subsemiring. -/
def OS (s : ℝ) : Subsemiring (PowerSeries ℝ) where
  carrier := {m | OkP s m}
  mul_mem' := fun {a b} ha hb => OkP.mul ha hb
  one_mem' := by
    show OkP s 1
    have : (1 : PowerSeries ℝ) = PowerSeries.C 1 := by simp
    rw [this]; exact OkP.C zero_le_one
  add_mem' := fun {a b} ha hb => OkP.add ha hb
  zero_mem' := by
    show OkP s 0
    simpa using OkP.C (t := s) le_rfl

/-- The value at `s`. -/
noncomputable def sumHom (s : ℝ) : OS s →+* ℝ where
  toFun m := ∑' k, coeff k (m : PowerSeries ℝ) * s ^ k
  map_one' := by
    show ∑' k, coeff k (1 : PowerSeries ℝ) * s ^ k = 1
    rw [tsum_eq_single 0 (fun k hk => by simp [coeff_one, hk])]
    simp
  map_mul' a b := by
    have := (hasSum_cauchy a.2.2 b.2.2).tsum_eq
    rw [cauchy_coeff] at this
    exact this
  map_zero' := by simp
  map_add' a b := by
    have e : ((a + b : OS s) : PowerSeries ℝ) = (a : PowerSeries ℝ) + (b : PowerSeries ℝ) := rfl
    show ∑' k, coeff k ((a + b : OS s) : PowerSeries ℝ) * s ^ k = (∑' k, coeff k (a : PowerSeries ℝ) * s ^ k) + ∑' k, coeff k (b : PowerSeries ℝ) * s ^ k
    rw [e]
    simp only [map_add, add_mul]
    exact Summable.tsum_add a.2.2 b.2.2

theorem sumHom_apply (s : ℝ) (m : OS s) : sumHom s m = ∑' k, coeff k (m : PowerSeries ℝ) * s ^ k := rfl

end Sums

section Atoms

theorem okP_C_mem {s c : ℝ} (hc : 0 ≤ c) : PowerSeries.C c ∈ OS s := OkP.C hc

theorem sum_C {s c : ℝ} (hc : 0 ≤ c) : sumHom s ⟨PowerSeries.C c, okP_C_mem hc⟩ = c := by
  rw [sumHom_apply]
  show ∑' k, coeff k (PowerSeries.C c) * s ^ k = c
  rw [tsum_eq_single 0 (fun k hk => by simp [coeff_C, hk])]
  simp

theorem okP_X {s : ℝ} (_hs : 0 ≤ s) : OkP s (PowerSeries.X : PowerSeries ℝ) :=
  ⟨fun k => by by_cases hk : k = 1 <;> simp [coeff_X, hk], summable_of_ne_finset_zero (s := {1}) fun k hk => by simp at hk; simp [coeff_X, hk]⟩

theorem sum_X {s : ℝ} (hs : 0 ≤ s) : sumHom s ⟨PowerSeries.X, okP_X hs⟩ = s := by
  rw [sumHom_apply]
  show ∑' k, coeff k (PowerSeries.X : PowerSeries ℝ) * s ^ k = s
  rw [tsum_eq_single 1 (fun k hk => by simp [coeff_X, hk])]
  simp

theorem sum_kone {ϑ s : ℝ} (hϑ : 0 ≤ ϑ) (hs : 0 < s) (hϑs : ϑ * s < 1) : sumHom s ⟨kone ϑ, okP_kone hϑ hs hϑs⟩ = (1 - ϑ * s)⁻¹ - 1 := by
  rw [sumHom_apply]
  show ∑' k, coeff k (kone ϑ) * s ^ k = _
  have hg : HasSum (fun k : ℕ => ϑ ^ k * s ^ k) (1 - ϑ * s)⁻¹ := by
    have := hasSum_geometric_of_lt_one (mul_nonneg hϑ hs.le) hϑs
    simpa [mul_pow] using this
  have h2 := hasSum_single (f := fun k : ℕ => (if k = 0 then (1 : ℝ) else 0) * s ^ k) 0 (fun k hk => by simp [hk])
  have h3 := hg.sub h2
  have : (fun k => coeff k (kone ϑ) * s ^ k) = fun k => ϑ ^ k * s ^ k - (if k = 0 then (1 : ℝ) else 0) * s ^ k := by
    funext k; by_cases hk : k = 0 <;> simp [kone, hk]
  rw [this, h3.tsum_eq]; simp

theorem sum_xmP {s : ℝ} (hs : 0 < s) {S : PowerSeries ℝ} (hS : OkP s S) :
    ∑' k, coeff k (xmP S) * s ^ k = Real.exp (∑' k, coeff k S * s ^ k) - 1 := by
  have hdouble := xm_double hs.le hS
  have hsw : Summable (fun kn : ℕ × ℕ => (((kn.2 + 1).factorial : ℝ))⁻¹ * coeff kn.1 (S ^ (kn.2 + 1)) * s ^ kn.1) := (Equiv.prodComm ℕ ℕ).summable_iff.2 hdouble
  have h1 : HasSum (fun k => ∑' n : ℕ, (((n + 1).factorial : ℝ))⁻¹ * coeff k (S ^ (n + 1)) * s ^ k) (∑' kn : ℕ × ℕ, (((kn.2 + 1).factorial : ℝ))⁻¹ * coeff kn.1 (S ^ (kn.2 + 1)) * s ^ kn.1) :=
    hsw.hasSum.prod_fiberwise (fun k => (hsw.prod_factor k).hasSum)
  have hT : ∑' kn : ℕ × ℕ, (((kn.2 + 1).factorial : ℝ))⁻¹ * coeff kn.1 (S ^ (kn.2 + 1)) * s ^ kn.1 = ∑' nk : ℕ × ℕ, (((nk.1 + 1).factorial : ℝ))⁻¹ * coeff nk.2 (S ^ (nk.1 + 1)) * s ^ nk.2 :=
    (Equiv.prodComm ℕ ℕ).tsum_eq (fun nk : ℕ × ℕ => (((nk.1 + 1).factorial : ℝ))⁻¹ * coeff nk.2 (S ^ (nk.1 + 1)) * s ^ nk.2)
  have h2 : HasSum (fun n : ℕ => (((n + 1).factorial : ℝ))⁻¹ * (∑' k, coeff k S * s ^ k) ^ (n + 1)) (∑' nk : ℕ × ℕ, (((nk.1 + 1).factorial : ℝ))⁻¹ * coeff nk.2 (S ^ (nk.1 + 1)) * s ^ nk.2) :=
    hdouble.hasSum.prod_fiberwise (fun n => xm_row hS n)
  have h3 : HasSum (fun n : ℕ => (((n + 1).factorial : ℝ))⁻¹ * (∑' k, coeff k S * s ^ k) ^ (n + 1)) (Real.exp (∑' k, coeff k S * s ^ k) - 1) := by
    have h := NormedSpace.expSeries_div_hasSum_exp (𝔸 := ℝ) (∑' k, coeff k S * s ^ k)
    rw [← Real.exp_eq_exp_ℝ] at h
    have h' := (hasSum_nat_add_iff' 1).2 h
    simp only [Finset.range_one, Finset.sum_singleton, pow_zero, Nat.factorial_zero, Nat.cast_one, div_one] at h'
    convert h' using 1
    funext n
    rw [div_eq_inv_mul]
  have h4 : ∑' k, coeff k (xmP S) * s ^ k = ∑' k, ∑' n : ℕ, (((n + 1).factorial : ℝ))⁻¹ * coeff k (S ^ (n + 1)) * s ^ k := by
    refine tsum_congr fun k => ?_
    rw [coeff_xmP, ← tsum_mul_right]
  rw [h4, h1.tsum_eq, hT]
  exact h2.unique h3

end Atoms

section SumTgt

variable {ρ : ℝ}

/-- The sum at `s` of `grow`'s step series, with the atoms of the majorant. -/
theorem sum_tgt {s ϑ e nY nc nZ nE gH de : ℝ} (hs : 0 < s) (hϑ : 0 ≤ ϑ) (hϑs : ϑ * s < 1) (hρ : 0 < ρ) (he : 0 ≤ e) (he1 : 0 ≤ e1 e)
    (hnY : 0 ≤ nY) (hnc : 0 ≤ nc) (hnZ : 0 ≤ nZ) (hnE : 0 ≤ nE) (hgH : 0 ≤ gH) (hde : 0 ≤ de) {E' : PowerSeries ℝ} (hE : OkP s E') :
    OkP s (stepPoly (PowerSeries.C nY) (PowerSeries.C nZ) (PowerSeries.C nE) (PowerSeries.C nc * PowerSeries.C (1 / ρ)) (PowerSeries.C (e * ρ)) (PowerSeries.C (e1 e * ρ))
      (PowerSeries.C gH) (PowerSeries.C de) (PowerSeries.C (1 / 2)) PowerSeries.X E' (kone ϑ) (xmP (PowerSeries.C (ρ / 2) * E'))) ∧
    ∑' k, coeff k (stepPoly (PowerSeries.C nY) (PowerSeries.C nZ) (PowerSeries.C nE) (PowerSeries.C nc * PowerSeries.C (1 / ρ)) (PowerSeries.C (e * ρ)) (PowerSeries.C (e1 e * ρ))
      (PowerSeries.C gH) (PowerSeries.C de) (PowerSeries.C (1 / 2)) PowerSeries.X E' (kone ϑ) (xmP (PowerSeries.C (ρ / 2) * E'))) * s ^ k =
    stepPoly nY nZ nE (nc * (1 / ρ)) (e * ρ) (e1 e * ρ) gH de (1 / 2) s (∑' k, coeff k E' * s ^ k) ((1 - ϑ * s)⁻¹ - 1)
      (Real.exp (ρ / 2 * ∑' k, coeff k E' * s ^ k) - 1) := by
  have hCe : OkP s (PowerSeries.C (ρ / 2) * E') := (OkP.C (by positivity)).mul hE
  have hsC : ∑' k, coeff k (PowerSeries.C (ρ / 2) * E') * s ^ k = ρ / 2 * ∑' k, coeff k E' * s ^ k := by
    rw [← tsum_mul_left]; exact tsum_congr fun k => by rw [coeff_C_mul]; ring
  let aY : OS s := ⟨PowerSeries.C nY, OkP.C hnY⟩
  let aZ : OS s := ⟨PowerSeries.C nZ, OkP.C hnZ⟩
  let aE : OS s := ⟨PowerSeries.C nE, OkP.C hnE⟩
  let aCr : OS s := ⟨PowerSeries.C nc * PowerSeries.C (1 / ρ), (OkP.C hnc).mul (OkP.C (by positivity))⟩
  let aEr : OS s := ⟨PowerSeries.C (e * ρ), OkP.C (by positivity)⟩
  let aTr : OS s := ⟨PowerSeries.C (e1 e * ρ), OkP.C (by positivity)⟩
  let aG : OS s := ⟨PowerSeries.C gH, OkP.C hgH⟩
  let aDe : OS s := ⟨PowerSeries.C de, OkP.C hde⟩
  let aHalf : OS s := ⟨PowerSeries.C (1 / 2), OkP.C (by norm_num)⟩
  let aT : OS s := ⟨PowerSeries.X, okP_X hs.le⟩
  let aD : OS s := ⟨E', hE⟩
  let aK : OS s := ⟨kone ϑ, okP_kone hϑ hs hϑs⟩
  let aX : OS s := ⟨xmP (PowerSeries.C (ρ / 2) * E'), okP_xmP hs hCe⟩
  have hc := stepPoly_map (OS s).subtype aY aZ aE aCr aEr aTr aG aDe aHalf aT aD aK aX
  have hv := stepPoly_map (sumHom s) aY aZ aE aCr aEr aTr aG aDe aHalf aT aD aK aX
  have hsY : sumHom s aY = nY := sum_C hnY
  have hsZ : sumHom s aZ = nZ := sum_C hnZ
  have hsE : sumHom s aE = nE := sum_C hnE
  have hsCr : sumHom s aCr = nc * (1 / ρ) := by
    have : aCr = ⟨PowerSeries.C nc, OkP.C hnc⟩ * ⟨PowerSeries.C (1 / ρ), OkP.C (by positivity)⟩ := rfl
    rw [this, map_mul, sum_C hnc, sum_C (by positivity)]
  have hsEr : sumHom s aEr = e * ρ := sum_C (by positivity)
  have hsTr : sumHom s aTr = e1 e * ρ := sum_C (by positivity)
  have hsG : sumHom s aG = gH := sum_C hgH
  have hsDe : sumHom s aDe = de := sum_C hde
  have hsHalf : sumHom s aHalf = 1 / 2 := sum_C (by norm_num)
  have hsT : sumHom s aT = s := sum_X hs.le
  have hsD : sumHom s aD = ∑' k, coeff k E' * s ^ k := rfl
  have hsK : sumHom s aK = (1 - ϑ * s)⁻¹ - 1 := sum_kone hϑ hs hϑs
  have hsX : sumHom s aX = Real.exp (ρ / 2 * ∑' k, coeff k E' * s ^ k) - 1 := by
    rw [sumHom_apply]
    show ∑' k, coeff k (xmP (PowerSeries.C (ρ / 2) * E')) * s ^ k = _
    rw [sum_xmP hs hCe, hsC]
  have ee : stepPoly (PowerSeries.C nY) (PowerSeries.C nZ) (PowerSeries.C nE) (PowerSeries.C nc * PowerSeries.C (1 / ρ)) (PowerSeries.C (e * ρ)) (PowerSeries.C (e1 e * ρ))
      (PowerSeries.C gH) (PowerSeries.C de) (PowerSeries.C (1 / 2)) PowerSeries.X E' (kone ϑ) (xmP (PowerSeries.C (ρ / 2) * E')) =
      ((stepPoly aY aZ aE aCr aEr aTr aG aDe aHalf aT aD aK aX : OS s) : PowerSeries ℝ) := hc.symm
  rw [ee]
  refine ⟨(stepPoly aY aZ aE aCr aEr aTr aG aDe aHalf aT aD aK aX).2, ?_⟩
  rw [hsY, hsZ, hsE, hsCr, hsEr, hsTr, hsG, hsDe, hsHalf, hsT, hsD, hsK, hsX] at hv
  rw [← hv, sumHom_apply]

end SumTgt

section Unique

open FormalMultilinearSeries
theorem ps_ball (a : ℕ → ℝ) {t : ℝ} (ht : 0 < t) (h : Summable fun k => |a k| * t ^ k) :
    HasFPowerSeriesOnBall (ofScalars ℝ a).sum (ofScalars ℝ a) 0 (ofScalars ℝ a).radius ∧ (∀ x : ℝ, (ofScalars ℝ a).sum x = ∑' k, a k * x ^ k) := by
  have hr : ENNReal.ofReal t ≤ (ofScalars ℝ a).radius :=
    (ofScalars ℝ a).le_radius_of_summable (r := t.toNNReal) (by simpa [ofScalars_norm, Real.coe_toNNReal t ht.le] using h)
  have hpos : (0 : ENNReal) < (ofScalars ℝ a).radius := lt_of_lt_of_le (ENNReal.ofReal_pos.2 ht) hr
  refine ⟨(ofScalars ℝ a).hasFPowerSeriesOnBall hpos, fun x => ?_⟩
  simp only [FormalMultilinearSeries.sum, ofScalars_apply_eq, smul_eq_mul]

theorem ps_unique {a b : ℕ → ℝ} {t : ℝ} (ht : 0 < t) (ha : Summable fun k => |a k| * t ^ k) (hb : Summable fun k => |b k| * t ^ k)
    (hsum : ∀ s : ℝ, 0 < s → s < t → ∑' k, a k * s ^ k = ∑' k, b k * s ^ k) : a = b := by
  obtain ⟨ha1, ha2⟩ := ps_ball a ht ha
  obtain ⟨hb1, hb2⟩ := ps_ball b ht hb
  have hev : ∃ᶠ z in 𝓝[≠] (0 : ℝ), (ofScalars ℝ a).sum z = (ofScalars ℝ b).sum z := by
    have h1 : ∀ᶠ z in 𝓝[>] (0 : ℝ), (ofScalars ℝ a).sum z = (ofScalars ℝ b).sum z := by
      filter_upwards [Ioo_mem_nhdsGT ht] with z hz
      rw [ha2, hb2]; exact hsum z hz.1 hz.2
    exact (h1.frequently).filter_mono (nhdsWithin_mono _ fun x hx => ne_of_gt hx)
  have hev2 := (AnalyticAt.frequently_eq_iff_eventually_eq ha1.hasFPowerSeriesAt.analyticAt hb1.hasFPowerSeriesAt.analyticAt).1 hev
  have := ha1.hasFPowerSeriesAt.eq_formalMultilinearSeries_of_eventually hb1.hasFPowerSeriesAt hev2
  funext n
  have h2 := congrArg (fun p : FormalMultilinearSeries ℝ ℝ ℝ => p n (fun _ => (1 : ℝ))) this
  simpa [ofScalars_apply_eq] using h2

end Unique

section Bridge

theorem wE_mono_t {s t : ℝ≥0∞} (hst : s ≤ t) (e : Sq) : wE s e ≤ wE t e :=
  ENNReal.tsum_le_tsum fun k => mul_le_mul' le_rfl (pow_le_pow_left' hst k)

end Bridge

section Bridge2

variable {ρ : ℝ}

theorem re_TE_sum (n : GrowNums) {t s : ℝ} (hs : 0 < s) (hst : s ≤ t) (htw : t < n.w) {E : Sq} (hE : wE (ENNReal.ofReal t) E ≠ ⊤) :
    Summable (fun k => re (TE (stepPhi n) E) k * s ^ k) ∧
      ∑' k, re (TE (stepPhi n) E) k * s ^ k = growStep n s (∑' k, re E k * s ^ k) := by
  have hEs : wE (ENNReal.ofReal s) E ≠ ⊤ := ne_top_of_le_ne_top hE (wE_mono_t (ENNReal.ofReal_le_ofReal hst) E)
  obtain ⟨-, hsum, htsum⟩ := re_summable hs hEs
  set D : ℝ := ∑' k, re E k * s ^ k with hD
  have hD0 : 0 ≤ D := tsum_nonneg fun k => mul_nonneg ENNReal.toReal_nonneg (pow_nonneg hs.le k)
  have hwE : wE (ENNReal.ofReal s) E = ENNReal.ofReal D := by
    rw [htsum]; exact (ENNReal.ofReal_toReal hEs).symm
  have hTE : wE (ENNReal.ofReal s) (TE (stepPhi n) E) = ENNReal.ofReal (growStep n s D) := by
    rw [wE_TE, hwE]
    have := grow_step_series n (t := s.toNNReal) (d := D.toNNReal) (by
      have : (s.toNNReal : ℝ) < n.w := by rw [Real.coe_toNNReal s hs.le]; linarith
      exact_mod_cast this)
    simpa [ENNReal.ofReal, Real.coe_toNNReal s hs.le, Real.coe_toNNReal D hD0] using this
  have hn0 : 0 ≤ growStep n s D := by
    have := growStep_eq n (t := s.toNNReal) (d := D.toNNReal) (by
      have : (s.toNNReal : ℝ) < n.w := by rw [Real.coe_toNNReal s hs.le]; linarith
      exact_mod_cast this)
    rw [Real.coe_toNNReal s hs.le, Real.coe_toNNReal D hD0] at this
    rw [this]; exact NNReal.coe_nonneg _
  have hfin : wE (ENNReal.ofReal s) (TE (stepPhi n) E) ≠ ⊤ := by rw [hTE]; exact ENNReal.ofReal_ne_top
  obtain ⟨-, hsum2, htsum2⟩ := re_summable hs hfin
  refine ⟨hsum2, ?_⟩
  rw [htsum2, hTE, ENNReal.toReal_ofReal hn0]

end Bridge2

section Bridge3

theorem re_TE_eq (n : GrowNums) {t : ℝ} (ht : 0 < t) (htw : t < n.w) {E : Sq} (hE : wE (ENNReal.ofReal t) E ≠ ⊤) {e ρ : ℝ} (hρ : 0 < ρ) (hr : (n.r : ℝ) = ρ)
    (he : (n.e : ℝ) = e) (he0 : 0 ≤ e) (he1 : e < 1) :
    re (TE (stepPhi n) E) = fun k => coeff k (stepPoly (PowerSeries.C (n.Y : ℝ)) (PowerSeries.C (n.Z : ℝ)) (PowerSeries.C (n.E : ℝ)) (PowerSeries.C (n.c : ℝ) * PowerSeries.C (1 / ρ))
      (PowerSeries.C (e * ρ)) (PowerSeries.C (e1 e * ρ)) (PowerSeries.C (n.gH : ℝ)) (PowerSeries.C ((n.dE : ℝ) + n.eta)) (PowerSeries.C (1 / 2)) PowerSeries.X
      (PowerSeries.mk (re E)) (kone (1 / (n.w : ℝ))) (xmP (PowerSeries.C (ρ / 2) * PowerSeries.mk (re E)))) := by
  have hw0 : (0 : ℝ) < n.w := by exact_mod_cast n.hw
  have hok : ∀ s : ℝ, 0 < s → s ≤ t → OkP s (PowerSeries.mk (re E)) := fun s hs hst => by
    have hEs : wE (ENNReal.ofReal s) E ≠ ⊤ := ne_top_of_le_ne_top hE (wE_mono_t (ENNReal.ofReal_le_ofReal hst) E)
    obtain ⟨-, hsum, -⟩ := re_summable hs hEs
    exact ⟨fun k => by simp [re], by simpa using hsum⟩
  have hτ : (n.τ : ℝ) = e1 e := by rw [n.hτ, he]; rfl
  have he1' : 0 ≤ e1 e := div_nonneg he0 (by linarith)
  have tgt : ∀ s : ℝ, 0 < s → s ≤ t → _ := fun s hs hst => sum_tgt (ρ := ρ) (s := s) (ϑ := 1 / (n.w : ℝ)) (e := e) (nY := n.Y) (nc := n.c) (nZ := n.Z) (nE := n.E) (gH := n.gH)
    (de := (n.dE : ℝ) + n.eta) hs (by positivity) (by
      rw [one_div, inv_mul_lt_iff₀ hw0]; simp only [mul_one]; linarith) hρ he0 he1' n.Y.coe_nonneg n.c.coe_nonneg n.Z.coe_nonneg n.E.coe_nonneg n.gH.coe_nonneg
    (add_nonneg n.dE.coe_nonneg n.eta.coe_nonneg) (hok s hs hst)
  refine ps_unique ht ((re_TE_sum n ht le_rfl htw hE).1.congr fun k => by rw [abs_of_nonneg (show 0 ≤ re (TE (stepPhi n) E) k from ENNReal.toReal_nonneg)]) ?_ fun s hs hst => ?_
  · refine (tgt t ht le_rfl).1.2.congr fun k => ?_
    rw [abs_of_nonneg ((tgt t ht le_rfl).1.1 k)]
  · have h1 := (re_TE_sum n hs hst.le htw hE).2
    have h2 := (tgt s hs hst.le).2
    simp only [coeff_mk] at h2
    rw [h1, h2, growStep_real]
    unfold stepPoly
    simp only [hr, he, hτ]
    ring_nf

end Bridge3

section Final

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]

theorem Phi_eq_Ffun {t : ℝ} {ω : ℝ} (hω : ω ≠ 0) {ϑ : ℝ} (hϑ : 1 / |ω| ≤ ϑ) (hϑt : ϑ * t < 1) (e : ℝ) (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1) (L : V →L[ℂ] S ρ) (Y₀ E₀ : S ρ)
    {h : V} (hh : ‖h‖ < t) (a : S ρ) : Phi ρ e ((ω : ℂ) + δ h) (Y₀ + L h) (E₀ + a) = Ffun e (ω : ℂ) δ L Y₀ E₀ h a := by
  have hre : ((ω : ℂ)).re ≠ 0 := by simpa using hω
  have hϑ0 : 0 ≤ ϑ := (by positivity : (0 : ℝ) ≤ 1 / |ω|).trans hϑ
  have hz : ‖δ h‖ * (1 / |(ω : ℂ).re|) < 1 := by
    have h1 : ‖δ h‖ ≤ ‖h‖ := by simpa using (δ.le_opNorm h).trans (mul_le_mul_of_nonneg_right hδ (norm_nonneg h))
    calc ‖δ h‖ * (1 / |(ω : ℂ).re|) ≤ t * ϑ := mul_le_mul (h1.trans hh.le) (by simpa using hϑ) (by positivity) (hh.le.trans' (norm_nonneg h))
      _ = ϑ * t := mul_comm _ _
      _ < 1 := hϑt
  unfold Phi Pof Zof Wof Ffun
  simp only [Bop_split hre hz, cOf_add, Ldop, smul_apply, zero_add]

end Final

section FMajField

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]

theorem norm_P0_le {nY nZ e eb : ℝ} {Y₀ Z : S ρ} (hY : ‖Y₀‖ ≤ nY) (hZ : ‖Z‖ ≤ nZ) (he : 0 ≤ e) (heb : e ≤ eb) :
    ‖(1 / 2 : ℂ) • (Y₀ * Y₀ + (e : ℂ) • (uEl ρ * (Z * Z)))‖ ≤ (nY * nY + eb * ρ * (nZ * nZ)) / 2 := by
  have hρ : 0 < ρ := Fact.out
  have h1 : ‖Y₀ * Y₀‖ ≤ nY * nY := (norm_mul_le _ _).trans (mul_le_mul hY hY (norm_nonneg _) ((norm_nonneg _).trans hY))
  have h2 : ‖(e : ℂ) • (uEl ρ * (Z * Z))‖ ≤ eb * ρ * (nZ * nZ) := by
    rw [norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg he]
    have h3 : ‖Z * Z‖ ≤ nZ * nZ := (norm_mul_le _ _).trans (mul_le_mul hZ hZ (norm_nonneg _) ((norm_nonneg _).trans hZ))
    calc e * ‖uEl ρ * (Z * Z)‖ ≤ e * (ρ * ‖Z * Z‖) := mul_le_mul_of_nonneg_left (norm_uEl_mul_le _) he
      _ ≤ eb * (ρ * (nZ * nZ)) := mul_le_mul heb (mul_le_mul_of_nonneg_left h3 hρ.le) (by positivity) (he.trans heb)
      _ = eb * ρ * (nZ * nZ) := by ring
  rw [norm_smul]
  have : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by simp
  rw [this]
  have := (norm_add_le _ _).trans (add_le_add h1 h2)
  linarith

/-- **`FMaj` for the field's equation** (`F h a = Φ(E₀ + a; ω₀ + δ h, Y₀ + L h) − E₀`, the numbers of `grow`): `Φ` is built from the rules of row 120 with the coefficients `stepPhi n`.
`e ≤ n.e` (so that one `n` serves every node), `gH ≥ 1`, `n.r = ρ`, and the numbers of `grow` bound the norms at the center. -/
theorem fmaj_field (n : GrowNums) {t : ℝ} (ht : 0 < t) (htw : t < n.w) {e : ℝ} (hr : (n.r : ℝ) = ρ) (he0 : 0 ≤ e) (hen : e ≤ n.e)
    {ω : ℝ} (hω : ω ≠ 0) (hwω : (n.w : ℝ) ≤ |ω|) (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1) (L : V →L[ℂ] S ρ) (hL : ‖L‖ ≤ 1) (Y₀ E₀ : S ρ)
    (hgH : 1 ≤ (n.gH : ℝ)) (hY : ‖Y₀‖ ≤ n.Y) (hc : ‖cOf ρ E₀‖ ≤ n.c) (hZ : ‖Bop ρ 0 (ω : ℂ) (cOf ρ E₀ * Y₀)‖ ≤ n.Z) (hE : ‖E₀‖ ≤ n.E)
    (hfix : E₀ = Phi ρ e (ω : ℂ) Y₀ E₀) : FMaj (fieldF e (ω : ℂ) Y₀ E₀ δ L) (stepPhi n) t := by
  have hρ : 0 < ρ := Fact.out
  have hw0 : (0 : ℝ) < n.w := by exact_mod_cast n.hw
  have hn1 : (n.e : ℝ) < 1 := by exact_mod_cast n.he
  have he1 : e < 1 := lt_of_le_of_lt hen hn1
  have hne : (n.e : ℝ) = n.e := rfl
  have htb : e1 e ≤ e1 (n.e : ℝ) := by
    unfold DSS.NKAlgebra.e1
    rw [div_le_div_iff₀ (by linarith) (by linarith)]
    nlinarith
  have hϑ : 1 / |ω| ≤ 1 / (n.w : ℝ) := one_div_le_one_div_of_le hw0 hwω
  have hϑt : 1 / (n.w : ℝ) * t < 1 := by rw [one_div, inv_mul_lt_iff₀ hw0]; simpa using htw
  have hHn : ‖Hop ρ 0 e‖ ≤ n.gH := (norm_Hop_le ρ 0 e).trans hgH
  obtain ⟨M, hM, hMeq⟩ := blk_Ffun ht he0 he1 hen htb hω hϑ hϑt δ hδ L hL Y₀ E₀ n.Y.coe_nonneg n.c.coe_nonneg n.Z.coe_nonneg n.E.coe_nonneg n.gH.coe_nonneg hHn hY hc hZ hE
    (norm_P0_le hY hZ he0 hen)
  have hF0 : Ffun e (ω : ℂ) δ L Y₀ E₀ 0 0 = E₀ := by
    have := Phi_eq_Ffun hω hϑ hϑt e δ hδ L Y₀ E₀ (h := (0 : V)) (by simpa using ht) (0 : S ρ)
    simp only [map_zero, add_zero] at this
    rw [← this, ← hfix]
  have hFeq : ∀ h : V, ‖h‖ < t → ∀ a : S ρ, fieldF e (ω : ℂ) Y₀ E₀ δ L h a = Ffun e (ω : ℂ) δ L Y₀ E₀ h a - Ffun e (ω : ℂ) δ L Y₀ E₀ 0 0 := fun h hh a => by
    rw [hF0, ← Phi_eq_Ffun hω hϑ hϑt e δ hδ L Y₀ E₀ hh a]; rfl
  have hTE : ∀ E : Sq, wE (ENNReal.ofReal t) E ≠ ⊤ →
      re (TE (stepPhi n) E) = fun k => coeff k (PowerSeries.C ((n.dE : ℝ) + n.eta) + M (PowerSeries.mk (re E))) := fun E hE => by
    rw [re_TE_eq n ht htw hE hρ hr hne (he0.trans hen) hn1]
    funext k
    congr 1
    rw [hMeq]
    unfold stepPoly
    simp only
    ring
  have hok : ∀ E : Sq, wE (ENNReal.ofReal t) E ≠ ⊤ → OkP t (PowerSeries.mk (re E)) := fun E hE => by
    obtain ⟨-, hsum, -⟩ := re_summable ht hE
    exact ⟨fun k => by simp [re], by simpa using hsum⟩
  have hHM : ∀ (a : V → S ρ) (E : Sq), HasMaj a 0 t (re E) → HasMajP a t (PowerSeries.mk (re E)) := fun a E ha => by
    simpa [HasMajP, coeff_mk] using ha
  have hde : ∀ k, 0 ≤ coeff k (PowerSeries.C ((n.dE : ℝ) + n.eta)) := fun k => by
    by_cases hk : k = 0 <;> simp [coeff_C, hk, add_nonneg n.dE.coe_nonneg n.eta.coe_nonneg]
  refine ⟨fun a E hfin ha => ?_, fun a b E E' hle hfin ha hb hab => ?_⟩
  · have h0 : HasMajP (fun h => a h - a h) t (PowerSeries.mk (re E) - PowerSeries.mk (re E)) := by
      rw [sub_self]
      have : (fun h => a h - a h) = fun _ : V => (0 : S ρ) := funext fun _ => sub_self _
      rw [this]; simpa using hmP_const (V := V) (A := S ρ) (0 : S ρ) (c' := 0) (by simp) t
    obtain ⟨v1, -, -⟩ := hM.2 a a _ _ (hok E hfin) (hok E hfin) (fun _ => le_rfl) (hHM a E ha) (hHM a E ha) h0
    refine hasMaj_congr (hasMaj_mono v1 fun k => ?_) fun h hh => ?_
    · rw [hTE E hfin]
      have := hde k
      show _ ≤ coeff k (PowerSeries.C ((n.dE : ℝ) + n.eta) + M (PowerSeries.mk (re E)))
      rw [(coeff k).map_add]; linarith
    · simp only [hFeq h hh]
  · have hfin' : wE (ENNReal.ofReal t) E' ≠ ⊤ := ne_top_of_le_ne_top hfin (ENNReal.tsum_le_tsum fun k => mul_le_mul' (hle k) le_rfl)
    have hord : ∀ k, coeff k (PowerSeries.mk (re E')) ≤ coeff k (PowerSeries.mk (re E)) := fun k => by
      simp only [coeff_mk, re]
      exact ENNReal.toReal_mono ((re_summable ht hfin).1 k) (hle k)
    have hab' : HasMajP (fun h => a h - b h) t (PowerSeries.mk (re E) - PowerSeries.mk (re E')) := by
      simpa [HasMajP, coeff_mk, map_sub] using hab
    obtain ⟨-, -, v3⟩ := hM.2 a b _ _ (hok E hfin) (hok E' hfin') hord (hHM a E ha) (hHM b E' hb) hab'
    refine hasMaj_congr (hasMaj_mono v3 fun k => ?_) fun h hh => ?_
    · show _ ≤ re (TE (stepPhi n) E) k - re (TE (stepPhi n) E') k
      rw [show re (TE (stepPhi n) E) k = coeff k (PowerSeries.C ((n.dE : ℝ) + n.eta) + M (PowerSeries.mk (re E))) from congrFun (hTE E hfin) k,
        show re (TE (stepPhi n) E') k = coeff k (PowerSeries.C ((n.dE : ℝ) + n.eta) + M (PowerSeries.mk (re E'))) from congrFun (hTE E' hfin') k,
        (coeff k).map_add, (coeff k).map_add, map_sub]
      linarith
    · simp only [hFeq h hh]; ring

end FMajField

end DSS.NKMajorantCalc
