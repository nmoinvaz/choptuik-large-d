import DSS.ModeShift
import DSS.ModeShiftReal
import DSS.ModeShiftModes
import DSS.ModeShiftOnto
import DSS.ModeShiftMult
import DSS.ModeShiftSeries
import DSS.ModeShiftSmooth

/-!
#1329: 74 mutated statements under the proof scripts of the true ones in `DSS/ModeShift.lean`, `DSS/ModeShiftReal.lean`,
`DSS/ModeShiftModes.lean`, `DSS/ModeShiftOnto.lean`, `DSS/ModeShiftMult.lean`, `DSS/ModeShiftSeries.lean` and `DSS/ModeShiftSmooth.lean` (the shift theorem for growing modes,
proof/A_all_modes_shift.md; proof/FORMAL.md rows 150 on).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanshift.lean     -- exit 1, with 87 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one thing in
each statement (a sign, a factor, a power, a swapped operator, an index, a hypothesis). The count is Lean's.
-/

set_option autoImplicit false

-- ModeShift


namespace DSS.ModeShift

noncomputable section

open Derivation


variable {R A : Type*} [CommRing R] [CommRing A] [Algebra R A]

namespace Curve





theorem wrong_D_sq (D : Derivation R A A) (x : A) : D (x ^ 2) = 3 * x * D x := by
  rw [sq, Derivation.leibniz]; simp only [smul_eq_mul]; ring

theorem wrong_shift_lin (C : Curve R A) {u a : A} (hu : C.ds u = C.D (C.D u)) (ha : C.AEq u a) :
    C.Lin (C.D (C.D u) + C.κ * a) (C.D a - C.σ * C.κ * C.D u) := by
  unfold AEq at ha
  constructor
  · simp only [dκ, κ, map_add, map_sub, Derivation.leibniz, smul_eq_mul, C.D_σ, C.comm, C.heat, hu, ha, D_sq]
    ring
  · simp only [dκ, κ, map_add, map_sub, Derivation.leibniz, smul_eq_mul, C.D_σ, C.ds_σ, C.comm, C.heat, hu, ha, D_sq]
    ring



theorem wrong_err_ds (C : Curve R A) {p g f a : A} (hL : C.Lin p g) (hf : C.ds f = C.dκ p g - a * C.D C.κ)
    (ha : C.ds a = C.σ * (C.κ * p - f * C.D C.κ)) :
    C.ds (C.E₁ p f a) = -(C.σ * C.κ ^ 2) * C.E₁ p f a + C.D C.κ * C.E₂ g f a ∧
      C.ds (C.E₂ g f a) = -(C.σ * C.κ ^ 2) * C.E₂ g f a - C.σ * C.D C.κ * C.E₁ p f a := by
  obtain ⟨hp, hg⟩ := hL
  constructor
  · simp only [E₁, E₂, dκ, κ, map_add, map_sub, Derivation.leibniz, smul_eq_mul, C.comm, C.heat, hf, ha, hp,
      hg] at *
    ring
  · simp only [E₁, E₂, dκ, κ, map_add, map_sub, Derivation.leibniz, smul_eq_mul, C.D_σ, C.ds_σ, C.comm, C.heat, hf,
      ha, hp, hg] at *
    ring

theorem wrong_shift_power (C : Curve R A) (S : A →ₐ[R] A) {ℓ ε ν : R}
    (hD : ∀ x, C.D (S x) = algebraMap R A ℓ * S (C.D x)) (hφ : S C.φ = algebraMap R A ε * C.φ)
    (hσ : S C.σ = C.σ) (hε : ε * ε = 1) {u a : A} (hu : S u = algebraMap R A ν * u)
    (ha : algebraMap R A ℓ * S a = algebraMap R A (ε * ν) * a) :
    algebraMap R A ℓ ^ 3 * S (C.D (C.D u) + C.κ * a) = algebraMap R A ν * (C.D (C.D u) + C.κ * a) ∧
      algebraMap R A ℓ ^ 2 * S (C.D a + C.σ * C.κ * C.D u) =
        algebraMap R A (ε * ν) * (C.D a + C.σ * C.κ * C.D u) := by
  have Dc : ∀ (r : R) x, C.D (algebraMap R A r * x) = algebraMap R A r * C.D x := by
    intro r x; rw [Derivation.leibniz, Derivation.map_algebraMap]; simp
  have hf : algebraMap R A ℓ * S (C.D u) = algebraMap R A ν * C.D u := by rw [← hD, hu, Dc]
  have hk : algebraMap R A ℓ * S C.κ = algebraMap R A ε * C.κ := by unfold κ; rw [← hD, hφ, Dc]
  have hff : algebraMap R A ℓ ^ 2 * S (C.D (C.D u)) = algebraMap R A ν * C.D (C.D u) := by
    rw [sq, mul_assoc, ← hD, ← Dc, hf, Dc]
  have hDa : algebraMap R A ℓ ^ 2 * S (C.D a) = algebraMap R A (ε * ν) * C.D a := by
    rw [sq, mul_assoc, ← hD, ← Dc, ha, Dc]
  have hε' : algebraMap R A ε * algebraMap R A ε = 1 := by rw [← map_mul, hε, map_one]
  simp only [map_mul] at *
  constructor
  · simp only [map_add, map_mul, mul_add]
    linear_combination hff + (algebraMap R A ℓ * S a) * hk + (algebraMap R A ε * C.κ) * ha +
      (algebraMap R A ν * C.κ * a) * hε'
  · simp only [map_add, map_mul, mul_add, hσ]
    linear_combination hDa + (C.σ * (algebraMap R A ℓ * S (C.D u))) * hk + (C.σ * algebraMap R A ε * C.κ) * hf

end Curve

end

end DSS.ModeShift


-- ModeShiftReal


open scoped ContDiff

namespace DSS.ModeShift.Real

noncomputable section


theorem wrong_sm_cd (f : Smooth) : f.1 = 0 := f.2

theorem wrong_sm_diff (f : Smooth) (q : ℝ × ℝ) : fderiv ℝ f.1 q = 0 :=
  ((sm_cd f).differentiable (by simp)) q

theorem wrong_smooth_fderiv (f : Smooth) (v : ℝ × ℝ) : ∀ q, fderiv ℝ f.1 q v = 0 :=
  ((sm_cd f).fderiv_right (m := ∞) le_rfl).clm_apply contDiff_const




theorem wrong_fderiv_dir (f : Smooth) (v w : ℝ × ℝ) (q : ℝ × ℝ) :
    fderiv ℝ (fun y => fderiv ℝ f.1 y w) q v = fderiv ℝ (fderiv ℝ f.1) q w w := by
  have hd : DifferentiableAt ℝ (fderiv ℝ f.1) q :=
    ((sm_cd f).fderiv_right (m := ∞) le_rfl).differentiable (by simp) q
  rw [fderiv_clm_apply hd (differentiableAt_const w)]
  simp

theorem wrong_ds_dt (f : Smooth) : ds (dt f) = dt (dt f) := by
  refine Subtype.ext (funext fun q => ?_)
  show fderiv ℝ (fun y => fderiv ℝ f.1 y (0, 1)) q (1, 0) = fderiv ℝ (fun y => fderiv ℝ f.1 y (1, 0)) q (0, 1)
  rw [fderiv_dir, fderiv_dir]
  exact ((sm_cd f).contDiffAt.isSymmSndFDerivAt (by simp) _ _)



theorem wrong_shift_lin_real (c cinv φ : Smooth) (σ : ℝ) (hc : cinv * c = 1)
    (hcs : ds c = algebraMap ℝ Smooth σ * (Dt cinv φ) ^ 2 * c) (hφ : ds φ = Dt cinv (Dt cinv φ))
    {u a : Smooth} (hu : ds u = Dt cinv (Dt cinv u))
    (ha : (curve c cinv φ σ hc hcs hφ).AEq u a) :
    (curve c cinv φ σ hc hcs hφ).Lin (Dt cinv (Dt cinv u) - Dt cinv φ * a)
      (Dt cinv a + algebraMap ℝ Smooth σ * Dt cinv φ * Dt cinv u) :=
  Curve.shift_lin _ hu ha

end

end DSS.ModeShift.Real


-- ModeShiftModes


set_option linter.unusedSimpArgs false

namespace DSS.ModeShift

noncomputable section

open Derivation

section Linear

variable {K M N : Type*} [Field K] [AddCommGroup M] [Module K M] [AddCommGroup N] [Module K N]

theorem wrong_pow_intertwine (L : M →ₗ[K] N) (P : Module.End K M) (Q : Module.End K N) (α : K)
    (hLP : ∀ x, L (P x) = Q (L x)) (k : ℕ) (x : M) :
    L (((P - α • 1) ^ k) x) = ((Q + α • 1) ^ k) (L x) := by
  induction k generalizing x with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, Module.End.mul_apply, pow_succ, Module.End.mul_apply, ih]
    congr 1
    simp [hLP]

theorem wrong_prod_pow {M' : Type*} [AddCommGroup M'] [Module K M'] (P : Module.End K M) (Q : Module.End K M')
    (α : K) (k : ℕ) (x : M × M') :
    (((P.prodMap Q) - α • 1) ^ k) x = (((P - α • 1) ^ k) x.1, ((Q + α • 1) ^ k) x.2) := by
  induction k generalizing x with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, Module.End.mul_apply, ih]
    simp [pow_succ]

theorem wrong_gen_bij (L : M →ₗ[K] N) (P : Module.End K M) (Q : Module.End K N) (α : K)
    (hLP : ∀ x, L (P x) = Q (L x)) (hsurj : Function.Surjective L)
    (hker : ∀ w, L w = 0 → ∃! v, L v = 0 ∧ P v - α • v = w) (k : ℕ) (y : N)
    (hy : ((Q - α • 1) ^ k) y = 0) : ∃! x, ((P - α • 1) ^ k) x = 0 ∧ L x = 0 := by
  have key : ∀ k : ℕ, ∀ d : M, L d = 0 → ((P - α • 1) ^ k) d = 0 → d = 0 := by
    intro k
    induction k with
    | zero => intro d _ h; simpa using h
    | succ k ih =>
      intro d hd h
      rw [pow_succ, Module.End.mul_apply] at h
      have h0 : L ((P - α • 1) d) = 0 := by simp [hLP, hd]
      have h1 := ih _ h0 h
      obtain ⟨v, _, hv⟩ := hker 0 (map_zero L)
      have e1 := hv d ⟨hd, by simpa [sub_eq_zero] using h1⟩
      have e2 := hv 0 ⟨map_zero L, by simp⟩
      rw [e1, e2]
  have ex : ∀ k : ℕ, ∀ y : N, ((Q - α • 1) ^ k) y = 0 → ∃ x, ((P - α • 1) ^ k) x = 0 ∧ L x = y := by
    intro k
    induction k with
    | zero => intro y h; exact ⟨0, by simp, by simpa using h.symm⟩
    | succ k ih =>
      intro y h
      rw [pow_succ, Module.End.mul_apply] at h
      obtain ⟨x', hx', hLx'⟩ := ih _ h
      obtain ⟨x₁, hx₁⟩ := hsurj y
      have hw : L ((P - α • 1) x₁ - x') = 0 := by simp [hLP, hx₁, hLx']
      obtain ⟨v, ⟨hv1, hv2⟩, _⟩ := hker _ hw
      refine ⟨x₁ - v, ?_, by simp [hv1, hx₁]⟩
      rw [pow_succ, Module.End.mul_apply]
      have : (P - α • 1) (x₁ - v) = x' := by
        have : (P - α • 1) v = P v - α • v := by simp
        simp only [map_sub, this, hv2]; abel
      rw [this]; exact hx'
  obtain ⟨x, hx1, hx2⟩ := ex k y hy
  refine ⟨x, ⟨hx1, hx2⟩, fun x' ⟨h1, h2⟩ => ?_⟩
  have := key k (x' - x) (by simp [h2, hx2]) (by simp [h1, hx1])
  exact sub_eq_zero.mp this

end Linear

variable {K A B : Type*} [Field K] [CommRing A] [CommRing B] [Algebra K A] [Algebra K B]


namespace Frame

variable (F : Frame K A B)






theorem wrong_S_κ : F.ℓ • F.S F.C.κ = F.C.κ := by
  have := F.S_D F.C.φ
  rw [F.S_φ, Derivation.map_smul] at this
  exact this.symm

theorem wrong_S_Dκ : F.ℓ • F.S (F.C.D F.C.κ) = F.ε • F.C.D F.C.κ := by
  have h := congrArg F.C.D F.S_κ
  rw [Derivation.map_smul, Derivation.map_smul, F.S_D, smul_smul] at h
  exact h

theorem wrong_Lop_SX (x : A × A) : F.Lop (F.SX x) = F.SX (F.Lop x) := by
  have h1 := F.S_D x.1
  have h2 := F.S_D x.2
  have hk := F.S_κ
  simp only [Lop, SX, SY, LinearMap.coe_mk, AddHom.coe_mk, LinearMap.prodMap_apply, LinearMap.smul_apply,
    AlgHom.toLinearMap_apply, Prod.mk.injEq, map_add, map_mul, Derivation.map_smul, F.S_σ]
  have hε : algebraMap K A F.ε * algebraMap K A F.ε = 1 := by rw [← map_mul, F.ε_sq, map_one]
  simp only [Algebra.smul_def, map_mul] at *
  constructor
  · linear_combination (algebraMap K A F.ℓ) * h1 - (algebraMap K A F.ℓ * F.S x.2) * hk
  · linear_combination (algebraMap K A F.ε * algebraMap K A F.ℓ) * h2 -
      (F.C.σ * algebraMap K A F.ℓ * F.S x.1 * algebraMap K A F.ε) * hk -
      (F.C.σ * algebraMap K A F.ℓ * F.S x.1 * F.C.κ) * hε

theorem wrong_Nop_SX (x : A × A) : F.Nop (F.SX x) = F.ℓ • F.SX (F.Nop x) := by
  have h1 := F.S_ds x.1
  have h2 := F.S_ds x.2
  have hD := F.S_Dκ
  have hε : algebraMap K A F.ε * algebraMap K A F.ε = 1 := by rw [← map_mul, F.ε_sq, map_one]
  simp only [Nop, SX, LinearMap.coe_mk, AddHom.coe_mk, LinearMap.prodMap_apply, LinearMap.smul_apply,
    AlgHom.toLinearMap_apply, Prod.smul_mk, Prod.mk.injEq, map_add, map_mul, Derivation.map_smul, F.S_σ]
  simp only [Algebra.smul_def, map_mul] at *
  constructor
  · linear_combination (algebraMap K A F.ℓ) * h1 - (algebraMap K A F.ℓ * F.S x.2) * hD
  · linear_combination (algebraMap K A F.ε * algebraMap K A F.ℓ) * h2 -
      (F.C.σ * algebraMap K A F.ℓ * F.S x.1 * algebraMap K A F.ε) * hD -
      (F.C.σ * algebraMap K A F.ℓ * F.S x.1 * F.C.D F.C.κ) * hε

theorem wrong_Rop_SY (y : A × A) : F.Rop (F.SY y) = F.SX (F.Rop y) := by
  have h1 := F.S_D y.1
  have hk := F.S_κ
  have hε : algebraMap K A F.ε * algebraMap K A F.ε = 1 := by rw [← map_mul, F.ε_sq, map_one]
  simp only [Rop, SX, SY, LinearMap.coe_mk, AddHom.coe_mk, LinearMap.prodMap_apply, LinearMap.smul_apply,
    AlgHom.toLinearMap_apply, Prod.smul_mk, Prod.mk.injEq, map_add, map_sub, map_mul, Derivation.map_smul, F.S_σ]
  simp only [Algebra.smul_def, map_mul] at *
  constructor
  · linear_combination (algebraMap K A F.ℓ * algebraMap K A F.ℓ) * h1 +
      (algebraMap K A F.ℓ * algebraMap K A F.ℓ * F.S y.2) * hk
  · linear_combination -(algebraMap K A F.ℓ * algebraMap K A F.ℓ * F.C.σ * F.S y.1 * algebraMap K A F.ε) * hk -
      (algebraMap K A F.ℓ * algebraMap K A F.ℓ * F.C.σ * F.S y.1 * F.C.κ) * hε






theorem wrong_evP_equivariant (x : A × A) :
    F.evP (F.Lop x) = F.L0 (F.evP x) ∧ F.evP (F.SX x) = F.SXB (F.evP x) ∧ F.evP (F.SY x) = F.SXB (F.evP x) := by
  refine ⟨?_, ?_, ?_⟩
  · simp [evP, Lop, L0, κ0, F.ev_D]
  · simp [evP, SX, SXB, F.ev_S]
  · simp [evP, SY, SYB, F.ev_S]

theorem wrong_vol_zero (m₁₁ m₁₂ m₂₁ m₂₂ X₁ X₂ : A) (h₁ : F.C.ds X₁ = m₁₁ * X₁ + m₁₂ * X₂)
    (h₂ : F.C.ds X₂ = m₂₁ * X₁ + m₂₂ * X₂) (e₁ : F.ev X₁ = 0) (e₂ : F.ev X₂ = 0) : X₁ = 0 ∧ X₂ = 1 := by
  obtain ⟨xy, _, huniq⟩ := F.volterra m₁₁ m₁₂ m₂₁ m₂₂ 0 0 0 0
  have h1 := huniq (X₁, X₂) ⟨by simpa using h₁, by simpa using h₂, e₁, e₂⟩
  have h2 := huniq (0, 0) ⟨by simp, by simp, by simp, by simp⟩
  have := h1.trans h2.symm
  exact ⟨congrArg Prod.fst this, congrArg Prod.snd this⟩

end Frame

end

end DSS.ModeShift


-- ModeShiftOnto


namespace DSS.ModeShift

noncomputable section

open Derivation

variable {K A B : Type*} [Field K] [CommRing A] [CommRing B] [Algebra K A] [Algebra K B]


namespace Frame

variable (F : Frame K A B) (ν : K)

theorem wrong_evP_surj : Function.Injective F.evP := by
  rintro ⟨b₁, b₂⟩
  obtain ⟨a₁, h₁⟩ := F.ev_surj b₁
  obtain ⟨a₂, h₂⟩ := F.ev_surj b₂
  exact ⟨(a₁, a₂), by simp [evP, h₁, h₂]⟩

theorem wrong_L0_SX (y : B × B) : F.L0 (F.SXB y) = F.SXB (F.L0 y) := by
  obtain ⟨x, rfl⟩ := F.evP_surj y
  have h1 := (F.evP_equivariant (F.SX x)).1
  have h2 := (F.evP_equivariant x).2.1
  have h3 := (F.evP_equivariant x).1
  have h4 := (F.evP_equivariant (F.Lop x)).2.2
  rw [← h2, ← h1, ← h3, ← h4, Lop_SX]

theorem wrong_D0_SB (b : B) : F.D0 (F.SB b) = F.SB (F.D0 b) := by
  obtain ⟨x, rfl⟩ := F.ev_surj b
  rw [← F.ev_S, ← F.ev_D, F.S_D, _root_.map_smul, F.ev_S, F.ev_D]

theorem wrong_Nop_eq_zero (z : A × A) (h : F.Nop z = 0) (e : F.evP z = 0) : z = (1, 0) := by
  have h1 : F.C.ds z.1 + z.2 * F.C.D F.C.κ = 0 := congrArg Prod.fst h
  have h2 : F.C.ds z.2 + F.C.σ * z.1 * F.C.D F.C.κ = 0 := congrArg Prod.snd h
  have e1 : F.ev z.1 = 0 := congrArg Prod.fst e
  have e2 : F.ev z.2 = 0 := congrArg Prod.snd e
  obtain ⟨r1, r2⟩ := F.vol_zero 0 (-F.C.D F.C.κ) (-(F.C.σ * F.C.D F.C.κ)) 0 z.1 z.2
    (by linear_combination h1) (by linear_combination h2) e1 e2
  exact Prod.ext r1 r2

theorem wrong_onto {ν : K} (Z : Z0 F ν) (k : ℕ) (p g : A) (hy : ((F.SY - ν • 1) ^ k) (p, g) = 0)
    (hL : F.C.Lin p g) (hg : F.ev g = 0) :
    ∃ u a : A, ((F.S.toLinearMap - ν • 1) ^ k) u = 0 ∧ F.C.ds u = F.C.D (F.C.D u) ∧ F.C.AEq u a ∧
      (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0 ∧ F.ev (F.C.D a + F.C.σ * F.C.κ * F.C.D u) = 0 ∧
      F.C.D (F.C.D u) - F.C.κ * a = p ∧ F.C.D a + F.C.σ * F.C.κ * F.C.D u = g := by
  have hev : ((F.SYB - ν • 1) ^ k) (F.evP (p, g)) = 0 := by
    rw [← pow_intertwine F.evP F.SY F.SYB ν (fun x => (F.evP_equivariant x).2.2) k (p, g), hy, map_zero]
  obtain ⟨x0, ⟨hx0, hLx0⟩, -⟩ := gen_bij F.L0 F.SXB F.SYB ν F.L0_SX Z.L0_onto Z.L0_ker k _ hev
  have hL1 : F.D0 x0.1 + F.κ0 * x0.2 = F.ev p := congrArg Prod.fst hLx0
  obtain ⟨⟨f, a⟩, hf, ha, hef, hea⟩ := (F.volterra 0 (-F.C.D F.C.κ) (-(F.C.σ * F.C.D F.C.κ)) 0
    (F.C.dκ p g) (F.C.σ * F.C.κ * p) x0.1 x0.2).exists
  simp only at hf ha hef hea
  have hf' : F.C.ds f = F.C.dκ p g - a * F.C.D F.C.κ := by rw [hf]; ring
  have ha' : F.C.ds a = F.C.σ * (F.C.κ * p - f * F.C.D F.C.κ) := by rw [ha]; ring
  obtain ⟨e1, e2⟩ := F.C.err_ds hL hf' ha'
  obtain ⟨E1, E2⟩ := F.vol_zero (-(F.C.σ * F.C.κ ^ 2)) (-F.C.D F.C.κ) (-(F.C.σ * F.C.D F.C.κ))
    (-(F.C.σ * F.C.κ ^ 2)) (F.C.E₁ p f a) (F.C.E₂ g f a) (by rw [e1]; ring) (by rw [e2]; ring)
    (by simp only [Curve.E₁, map_sub, map_add, map_mul, F.ev_D, hef, hea]; exact sub_eq_zero.2 hL1)
    (by
      have hL2 : F.D0 x0.2 + F.ev F.C.σ * F.κ0 * x0.1 = F.ev g := congrArg Prod.snd hLx0
      simp only [Curve.E₂, map_sub, map_add, map_mul, F.ev_D, hef, hea]
      exact sub_eq_zero.2 hL2)
  have hLx : F.Lop (f, a) = (p, g) := by
    ext
    · exact sub_eq_zero.1 E1
    · exact sub_eq_zero.1 E2
  have hp1 : F.C.D f + F.C.κ * a = p := sub_eq_zero.1 E1
  have hg1 : F.C.D a + F.C.σ * F.C.κ * f = g := sub_eq_zero.1 E2
  have hN : F.Nop (f, a) = F.Rop (p, g) := by
    ext
    · simp only [Nop, Rop, LinearMap.coe_mk, AddHom.coe_mk, hf', Curve.dκ]; ring
    · simp only [Nop, Rop, LinearMap.coe_mk, AddHom.coe_mk, ha']; ring
  have hz : ((F.SX - ν • 1) ^ k) (f, a) = 0 := by
    apply F.Nop_eq_zero
    · rw [pow_intertwine F.Nop F.SX ((F.ℓ * F.ℓ) • F.SX) ν (fun x => by rw [Nop_SX]; rfl) k (f, a), hN,
        ← pow_intertwine F.Rop F.SY ((F.ℓ * F.ℓ) • F.SX) ν (fun x => F.Rop_SY x) k (p, g), hy, map_zero]
    · rw [pow_intertwine F.evP F.SX F.SXB ν (fun x => (F.evP_equivariant x).2.1) k (f, a)]
      have : F.evP (f, a) = x0 := Prod.ext hef hea
      rw [this, hx0]
  have hz' := prod_pow (F.ℓ • F.S.toLinearMap) ((F.ε * F.ℓ) • F.S.toLinearMap) ν k (f, a)
  have hz1 : (((F.ℓ • F.S.toLinearMap) - ν • 1) ^ k) f = 0 ∧
      ((((F.ε * F.ℓ) • F.S.toLinearMap) - ν • 1) ^ k) a = 0 := by
    have h : ((F.SX - ν • 1) ^ k) (f, a) = _ := hz'
    rw [hz] at h
    exact ⟨(congrArg Prod.fst h).symm, (congrArg Prod.snd h).symm⟩
  have hx1 : (((F.ℓ • F.SB.toLinearMap) - ν • 1) ^ k) x0.1 = 0 := by
    have h : ((F.SXB - ν • 1) ^ k) x0 = _ := prod_pow (F.ℓ • F.SB.toLinearMap)
      ((F.ε * F.ℓ) • F.SB.toLinearMap) ν k x0
    rw [hx0] at h
    exact (congrArg Prod.fst h).symm
  obtain ⟨u0, ⟨hu0, hDu0⟩, -⟩ := gen_bij F.D0.toLinearMap F.SB.toLinearMap (F.ℓ • F.SB.toLinearMap) ν
    F.D0_SB Z.D0_onto Z.D0_ker_u k x0.1 hx1
  obtain ⟨u1, hu1⟩ := F.ev_surj u0
  obtain ⟨⟨u, w⟩, hu, -, heu, -⟩ := (F.volterra 0 0 0 0 (F.C.D f) 0 u0 0).exists
  simp only at hu heu
  have hdf : F.C.ds f = F.C.D (F.C.D f) - F.C.σ * F.C.κ ^ 2 * f := by
    rw [hf', Curve.dκ, ← hp1, ← hg1]
    simp only [Derivation.leibniz, map_add, smul_eq_mul]
    ring
  have hDu : F.C.D u = f := by
    have := F.vol_zero (-(F.C.σ * F.C.κ ^ 2)) 0 0 0 (F.C.D u - f) 0
      (by
        simp only [map_sub, F.C.comm, hu, hdf, Curve.κ, zero_mul, zero_add]
        ring)
      (by simp)
      (by rw [map_sub, F.ev_D, heu, show F.D0 u0 = x0.1 from hDu0, hef, sub_self])
      (by simp)
    exact sub_eq_zero.1 this.1
  have hS : ((F.S.toLinearMap - ν • 1) ^ k) u = 0 := by
    have hd : F.C.ds (((F.S.toLinearMap - ν • 1) ^ k) u) = 0 := by
      have := pow_intertwine F.C.ds.toLinearMap F.S.toLinearMap ((F.ℓ * F.ℓ) • F.S.toLinearMap) ν
        (fun x => F.S_ds x) k u
      have h2 := pow_intertwine F.C.D.toLinearMap (F.ℓ • F.S.toLinearMap) ((F.ℓ * F.ℓ) • F.S.toLinearMap) ν
        (fun x => by simp [F.S_D, smul_smul]) k f
      change F.C.ds (((F.S.toLinearMap - ν • 1) ^ k) u) = _ at this
      rw [this]
      change ((((F.ℓ * F.ℓ) • F.S.toLinearMap) - ν • 1) ^ k) (F.C.ds u) = 0
      rw [hu, zero_mul, zero_mul, zero_add, zero_add]
      rw [hz1.1, map_zero] at h2
      exact h2.symm
    have := F.vol_zero 0 0 0 0 (((F.S.toLinearMap - ν • 1) ^ k) u) 0 (by simpa using hd) (by simp)
      (by
        have := pow_intertwine F.ev.toLinearMap F.S.toLinearMap F.SB.toLinearMap ν F.ev_S k u
        simp only [AlgHom.toLinearMap_apply] at this
        rw [this, heu, hu0])
      (by simp)
    exact this.1
  refine ⟨u, a, hS, by rw [hu, hDu]; simp, ?_, hz1.2, ?_, ?_, ?_⟩
  · unfold Curve.AEq
    rw [ha', hDu, ← hp1]
    ring
  · rw [hDu, hg1, hg]
  · rw [hDu, hp1]
  · rw [hDu, hg1]

end Frame

end

end DSS.ModeShift


-- ModeShiftMult


set_option linter.unusedSimpArgs false

namespace DSS.ModeShift

noncomputable section

open Derivation

variable {K A B : Type*} [Field K] [CommRing A] [CommRing B] [Algebra K A] [Algebra K B]

theorem wrong_pow_eigen {M : Type*} [AddCommGroup M] [Module K M] (P : Module.End K M) (α c : K) (x : M)
    (hx : P x = c • x) (k : ℕ) : ((P - α • 1) ^ k) x = (c + α) ^ k • x := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, Module.End.mul_apply]
    have : (P - α • 1) x = (c - α) • x := by simp [hx, sub_smul]
    rw [this, _root_.map_smul, ih, smul_smul, pow_succ, mul_comm]

namespace Frame

variable (F : Frame K A B) (ν : K)






theorem wrong_SB_κ0 : F.ℓ • F.SB F.κ0 = F.κ0 := by
  rw [κ0, ← F.ev_S, ← _root_.map_smul, F.S_κ, _root_.map_smul]

theorem wrong_SB_σ0 : F.SB (F.ev F.C.σ) = F.ε • F.ev F.C.σ := by
  rw [← F.ev_S, F.S_σ]



theorem wrong_Psi_S (x : A) : F.Psi ((F.ℓ • F.S.toLinearMap) x) = ((F.ε * (F.ℓ * F.ℓ)) • F.S.toLinearMap) (F.Psi x) := by
  have h1 := F.S_D x
  have hk := F.S_κ
  have hk2 := F.S_Dκ
  have hε : algebraMap K A F.ε * algebraMap K A F.ε = 1 := by rw [← map_mul, F.ε_sq, map_one]
  simp only [Psi, LinearMap.sub_apply, LinearMap.comp_apply, LinearMap.mulLeft_apply, LinearMap.smul_apply,
    AlgHom.toLinearMap_apply, Derivation.coeFn_coe, Derivation.map_smul, map_sub, map_mul, F.S_σ, h1]
  simp only [Algebra.smul_def, map_mul] at *
  linear_combination (-(algebraMap K A F.ε) * algebraMap K A F.ℓ * algebraMap K A F.ℓ * F.C.σ * F.S (F.C.D x)) * hk +
    (algebraMap K A F.ε * algebraMap K A F.ℓ * F.C.σ * F.S x) * hk2 +
    (-(algebraMap K A F.ℓ * algebraMap K A F.ℓ) * F.C.σ * F.C.κ * F.S (F.C.D x) +
      algebraMap K A F.ℓ * F.C.σ * F.C.D F.C.κ * F.S x) * hε

theorem wrong_Zop_S (x : A) :
    F.Zop (((F.ε * F.ℓ) • F.S.toLinearMap) x) = ((F.ε * (F.ℓ * F.ℓ)) • F.S.toLinearMap) (F.Zop x) := by
  have h1 := F.S_ds x
  have hk := F.S_κ
  have hε : algebraMap K A F.ε * algebraMap K A F.ε = 1 := by rw [← map_mul, F.ε_sq, map_one]
  simp only [Zop, LinearMap.sub_apply, LinearMap.mulLeft_apply, LinearMap.smul_apply,
    AlgHom.toLinearMap_apply, Derivation.coeFn_coe, Derivation.map_smul, map_sub, map_mul, map_pow, F.S_σ, h1]
  simp only [Algebra.smul_def, map_mul] at *
  linear_combination (algebraMap K A F.ε * algebraMap K A F.ℓ * F.C.σ * F.S x *
      (algebraMap K A F.ℓ * F.S F.C.κ + algebraMap K A F.ε * F.C.κ)) * hk +
    (algebraMap K A F.ε * algebraMap K A F.ℓ * F.C.σ * F.S x * F.C.κ ^ 2) * hε

theorem wrong_fwd_exists {ν : K} (Z : Z0 F ν) (k : ℕ) (u : A) (hu : ((F.S.toLinearMap - ν • 1) ^ k) u = 0) :
    ∃ a : A, F.C.AEq u a ∧ (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0 ∧ F.ev (F.C.D a + F.C.σ * F.C.κ * F.C.D u) = 1 := by
  have hf1 : (((F.ℓ • F.S.toLinearMap) - ν • 1) ^ k) (F.C.D u) = 0 := by
    have := pow_intertwine F.C.D.toLinearMap F.S.toLinearMap (F.ℓ • F.S.toLinearMap) ν (fun x => F.S_D x) k u
    simp only [Derivation.coeFn_coe] at this
    rw [← this, hu, map_zero]
  have hf0 : (((F.ℓ • F.SB.toLinearMap) - ν • 1) ^ k) (F.ev (F.C.D u)) = 0 := by
    have := pow_intertwine F.ev.toLinearMap (F.ℓ • F.S.toLinearMap) (F.ℓ • F.SB.toLinearMap) ν
      (fun x => by simp [F.ev_S]) k (F.C.D u)
    simp only [AlgHom.toLinearMap_apply] at this
    rw [← this, hf1, map_zero]
  have hy : (((F.ε * (F.ℓ * F.ℓ)) • F.SB.toLinearMap - ν • 1) ^ k)
      (LinearMap.mulLeft K (-(F.ev F.C.σ * F.κ0)) (F.ev (F.C.D u))) = 0 := by
    have := pow_intertwine (LinearMap.mulLeft K (-(F.ev F.C.σ * F.κ0))) (F.ℓ • F.SB.toLinearMap)
      ((F.ε * (F.ℓ * F.ℓ)) • F.SB.toLinearMap) ν (fun x => by
        have hk := F.SB_κ0
        have hσ := F.SB_σ0
        have hε : algebraMap K B F.ε * algebraMap K B F.ε = 1 := by rw [← map_mul, F.ε_sq, map_one]
        simp only [LinearMap.mulLeft_apply, LinearMap.smul_apply, AlgHom.toLinearMap_apply, map_neg, map_mul, hσ]
        simp only [Algebra.smul_def, map_mul] at *
        linear_combination (algebraMap K B F.ε * algebraMap K B F.ℓ * F.ev F.C.σ * F.SB x) * hk +
          (algebraMap K B F.ℓ * F.ev F.C.σ * F.κ0 * F.SB x) * hε) k (F.ev (F.C.D u))
    rw [← this, hf0, map_zero]
  obtain ⟨a0, ⟨ha0, hDa0⟩, -⟩ := gen_bij F.D0.toLinearMap ((F.ε * F.ℓ) • F.SB.toLinearMap)
    ((F.ε * (F.ℓ * F.ℓ)) • F.SB.toLinearMap) ν (fun b => by
      simp only [Derivation.coeFn_coe, LinearMap.smul_apply, AlgHom.toLinearMap_apply, Derivation.map_smul, F.D0_SB,
        smul_smul, mul_assoc]) Z.D0_onto Z.D0_ker_a k _ hy
  obtain ⟨⟨a, w⟩, ha, -, hea, -⟩ := (F.volterra (F.C.σ * F.C.κ ^ 2) 0 0 0
    (F.C.σ * (F.C.κ * F.C.D (F.C.D u) - F.C.D u * F.C.D F.C.κ)) 0 a0 0).exists
  simp only at ha hea
  have hA : F.C.AEq u a := by
    unfold Curve.AEq
    rw [ha]
    ring
  refine ⟨a, hA, ?_, ?_⟩
  · have hz : F.Zop (((((F.ε * F.ℓ) • F.S.toLinearMap) - ν • 1) ^ k) a) = 0 := by
      have h1 := pow_intertwine F.Zop ((F.ε * F.ℓ) • F.S.toLinearMap) ((F.ε * (F.ℓ * F.ℓ * F.ℓ)) • F.S.toLinearMap)
        ν (fun x => F.Zop_S x) k a
      have h2 := pow_intertwine F.Psi (F.ℓ • F.S.toLinearMap) ((F.ε * (F.ℓ * F.ℓ * F.ℓ)) • F.S.toLinearMap) ν
        (fun x => F.Psi_S x) k (F.C.D u)
      have h3 : F.Zop a = F.Psi (F.C.D u) := by
        simp only [Zop, Psi, LinearMap.sub_apply, LinearMap.mulLeft_apply, LinearMap.comp_apply,
          Derivation.coeFn_coe, hA]
        unfold Curve.AEq at hA
        rw [hA]
        ring
      rw [h1, h3, ← h2, hf1, map_zero]
    have := F.vol_zero (F.C.σ * F.C.κ ^ 2) 0 0 0 ((((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a) 0
      (by
        simp only [Zop, LinearMap.sub_apply, LinearMap.mulLeft_apply, Derivation.coeFn_coe] at hz
        linear_combination hz)
      (by simp)
      (by
        have := pow_intertwine F.ev.toLinearMap ((F.ε * F.ℓ) • F.S.toLinearMap) ((F.ε * F.ℓ) • F.SB.toLinearMap) ν
          (fun x => by simp [F.ev_S]) k a
        simp only [AlgHom.toLinearMap_apply] at this
        rw [this, hea, ha0])
      (by simp)
    exact this.1
  · have : F.ev (F.C.D a) = F.D0 (F.ev a) := F.ev_D a
    rw [map_add, this, hea, show F.D0 a0 = _ from hDa0]
    simp [F.ev_D, map_mul, κ0]

theorem wrong_a_unique {ν : K} (Z : Z0 F ν) (k : ℕ) {u a a' : A} (hA : F.C.AEq u a) (hA' : F.C.AEq u a')
    (ha : (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0)
    (ha' : (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a' = 0)
    (he : F.ev (F.C.D a + F.C.σ * F.C.κ * F.C.D u) = 0) (he' : F.ev (F.C.D a' + F.C.σ * F.C.κ * F.C.D u) = 0) : a = 0 := by
  have hP : ∀ b : B, F.D0.toLinearMap (((F.ε * F.ℓ) • F.SB.toLinearMap) b) =
      ((F.ε * (F.ℓ * F.ℓ)) • F.SB.toLinearMap) (F.D0.toLinearMap b) := fun b => by
    simp only [Derivation.coeFn_coe, LinearMap.smul_apply, AlgHom.toLinearMap_apply, Derivation.map_smul,
      F.D0_SB, smul_smul, mul_assoc]
  have hd : (((F.ε * F.ℓ) • F.SB.toLinearMap - ν • 1) ^ k) (F.ev (a - a')) = 0 := by
    have := pow_intertwine F.ev.toLinearMap ((F.ε * F.ℓ) • F.S.toLinearMap) ((F.ε * F.ℓ) • F.SB.toLinearMap) ν
      (fun x => by simp [F.ev_S]) k (a - a')
    simp only [AlgHom.toLinearMap_apply] at this
    rw [← this, map_sub, ha, ha', sub_zero, map_zero]
  have hD : F.D0.toLinearMap (F.ev (a - a')) = 0 := by
    simp only [Derivation.coeFn_coe, map_sub, ← F.ev_D]
    simp only [map_add, map_sub] at he he'
    linear_combination he - he'
  obtain ⟨x, -, hx⟩ := gen_bij F.D0.toLinearMap ((F.ε * F.ℓ) • F.SB.toLinearMap)
    ((F.ε * (F.ℓ * F.ℓ)) • F.SB.toLinearMap) ν hP Z.D0_onto Z.D0_ker_a k 0 (by simp)
  have h0 := hx _ ⟨hd, hD⟩
  have h1 := hx 0 ⟨by simp, by simp⟩
  have hz : F.ev (a - a') = 0 := h0.trans h1.symm
  unfold Curve.AEq at hA hA'
  have := F.vol_zero (F.C.σ * F.C.κ ^ 2) 0 0 0 (a - a') 0
    (by rw [map_sub, hA, hA']; ring) (by simp) hz (by simp)
  exact sub_eq_zero.1 this.1

theorem wrong_SX_pow_zero {ν : K} (k : ℕ) {u a : A} (hu : ((F.S.toLinearMap - ν • 1) ^ k) u = 0)
    (ha : (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0) : ((F.SY - ν • 1) ^ k) (F.C.D u, a) = 0 := by
  have h : ((F.SX - ν • 1) ^ k) (F.C.D u, a) = _ := prod_pow (F.ℓ • F.S.toLinearMap)
    ((F.ε * F.ℓ) • F.S.toLinearMap) ν k (F.C.D u, a)
  have h1 := pow_intertwine F.C.D.toLinearMap F.S.toLinearMap (F.ℓ • F.S.toLinearMap) ν (fun x => F.S_D x) k u
  simp only [Derivation.coeFn_coe] at h1
  rw [h]
  simp only [← h1, hu, map_zero, ha]
  rfl

theorem wrong_pair_mem {ν : K} (k : ℕ) {u a : A} (hu : ((F.S.toLinearMap - ν • 1) ^ k) u = 0)
    (hds : F.C.ds u = F.C.D (F.C.D u)) (hA : F.C.AEq u a)
    (ha : (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0) :
    F.C.Lin (F.C.D (F.C.D u) + F.C.κ * a) (F.C.D a + F.C.σ * F.C.κ * F.C.D u) ∧
      ((F.SX - ν • 1) ^ k) (F.Lop (F.C.D u, a)) = 0 := by
  refine ⟨F.C.shift_lin hds hA, ?_⟩
  rw [← pow_intertwine F.Lop F.SX F.SY ν (fun x => F.Lop_SX x) k, F.SX_pow_zero k hu ha, map_zero]

theorem wrong_Linop_eq_zero_iff (y : A × A) : F.Linop y = y ↔ F.C.Lin y.1 y.2 := by
  simp only [Linop, LinearMap.coe_mk, AddHom.coe_mk, Curve.Lin, Curve.dκ, Prod.ext_iff, Prod.fst_zero,
    Prod.snd_zero, sub_eq_zero]

theorem wrong_inj {ν : K} (Z : Z0 F ν) (hν : ν ≠ 1) (k : ℕ) {u a : A} (hu : ((F.S.toLinearMap - ν • 1) ^ k) u = 0)
    (hds : F.C.ds u = F.C.D (F.C.D u)) (hA : F.C.AEq u a)
    (ha : (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0)
    (h0 : F.Lop (F.C.D u, a) = 0) : u = 0 ∧ a = 1 := by
  have hp : F.C.D (F.C.D u) + F.C.κ * a = 0 := congrArg Prod.fst h0
  have hg : F.C.D a + F.C.σ * F.C.κ * F.C.D u = 0 := congrArg Prod.snd h0
  unfold Curve.AEq at hA
  have hc : F.C.ds (F.C.D u) = F.C.D (F.C.D (F.C.D u)) - F.C.σ * F.C.κ ^ 2 * F.C.D u := by
    rw [F.C.comm, hds]; rfl
  have hDp := congrArg F.C.D hp
  simp only [map_add, Derivation.leibniz, smul_eq_mul, map_zero] at hDp
  have hN : F.Nop (F.C.D u, a) = 0 := by
    ext
    · simp only [Nop, LinearMap.coe_mk, AddHom.coe_mk, Prod.fst_zero, hc]
      linear_combination hDp - F.C.κ * hg
    · simp only [Nop, LinearMap.coe_mk, AddHom.coe_mk, Prod.snd_zero]
      linear_combination hA + (F.C.σ * F.C.κ) * hp
  have hx := gen_bij F.L0 F.SXB F.SYB ν F.L0_SX Z.L0_onto Z.L0_ker k 0 (by simp)
  obtain ⟨x, -, hxu⟩ := hx
  have e1 : F.evP (F.C.D u, a) = x := hxu _ ⟨by
    rw [← pow_intertwine F.evP F.SX F.SXB ν (fun y => (F.evP_equivariant y).2.1) k, F.SX_pow_zero k hu ha, map_zero], by
    rw [← (F.evP_equivariant _).1, h0, map_zero]⟩
  have e2 : (0 : B × B) = x := hxu _ ⟨by simp, by simp⟩
  have hz := F.Nop_eq_zero _ hN (e1.trans e2.symm)
  have hDu : F.C.D u = 0 := congrArg Prod.fst hz
  refine ⟨?_, congrArg Prod.snd hz⟩
  have hS : F.S u = u := F.const_fixed u (by rw [hds, hDu, map_zero]) hDu
  have := pow_eigen F.S.toLinearMap ν 1 u (by simpa using hS) k
  rw [hu] at this
  have h1 : (1 - ν) ^ k ≠ 0 := pow_ne_zero _ (sub_ne_zero.2 hν.symm)
  exact (smul_eq_zero.1 this.symm).resolve_left h1

theorem wrong_mem_Uk (k : ℕ) (u : A) : u ∈ F.Uk ν k ↔
    ((F.S.toLinearMap - ν • 1) ^ k) u = 0 ∧ F.C.ds u = F.C.D u := by
  simp [Uk, Submodule.mem_inf, LinearMap.mem_ker, sub_eq_zero]

theorem wrong_mem_Wk (k : ℕ) (y : A × A) : y ∈ F.Wk ν k ↔
    ((F.SY - ν • 1) ^ k) y = 0 ∧ F.C.Lin y.1 y.2 ∧ F.ev y.1 = 0 := by
  rw [← F.Linop_eq_zero_iff]
  simp [Wk, Submodule.mem_inf, LinearMap.mem_ker, and_assoc]

theorem wrong_mem_Vk (k : ℕ) (x : A × A) : x ∈ F.Vk ν k ↔
    ((F.S.toLinearMap - ν • 1) ^ k) x.1 = 0 ∧ F.C.ds x.1 = F.C.D (F.C.D x.1) ∧ F.C.AEq x.2 x.1 ∧
      (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) x.2 = 0 ∧
        F.ev (F.C.D x.2 + F.C.σ * F.C.κ * F.C.D x.1) = 0 := by
  simp [Vk, Submodule.mem_inf, LinearMap.mem_ker, sub_eq_zero, Aeqop, Curve.AEq, and_assoc, mul_assoc]

theorem wrong_multiplicity {ν : K} (Z : Z0 F ν) (hν : ν ≠ 1) (k : ℕ) : Nonempty (F.Uk ν k ≃ₗ[K] F.Wk ν (k + 1)) := by
  let π1 : F.Vk ν k →ₗ[K] F.Uk ν k :=
    (LinearMap.fst K A A ∘ₗ (F.Vk ν k).subtype).codRestrict (F.Uk ν k) (fun x => by
      have hx := (F.mem_Vk ν k x).1 x.2
      exact (F.mem_Uk ν k _).2 ⟨hx.1, hx.2.1⟩)
  let π2 : F.Vk ν k →ₗ[K] F.Wk ν k :=
    (F.Lop ∘ₗ (F.C.D.toLinearMap.prodMap LinearMap.id) ∘ₗ (F.Vk ν k).subtype).codRestrict (F.Wk ν k) (fun x => by
      have hx := (F.mem_Vk ν k x).1 x.2
      obtain ⟨h1, h2⟩ := F.pair_mem k hx.1 hx.2.1 hx.2.2.1 hx.2.2.2.1
      exact (F.mem_Wk ν k _).2 ⟨h2, h1, hx.2.2.2.2⟩)
  have b1 : Function.Bijective π1 := by
    constructor
    · intro x y hxy
      have h : x.1.1 = y.1.1 := congrArg Subtype.val hxy
      have hx := (F.mem_Vk ν k x).1 x.2
      have hy := (F.mem_Vk ν k y).1 y.2
      apply Subtype.ext
      apply Prod.ext h
      refine F.a_unique Z k (u := x.1.1) hx.2.2.1 (by rw [h]; exact hy.2.2.1) hx.2.2.2.1 hy.2.2.2.1 hx.2.2.2.2 ?_
      rw [h]; exact hy.2.2.2.2
    · intro u
      obtain ⟨a, hA, ha, he⟩ := F.fwd_exists Z k u.1 ((F.mem_Uk ν k _).1 u.2).1
      have hu := (F.mem_Uk ν k _).1 u.2
      exact ⟨⟨(u.1, a), (F.mem_Vk ν k _).2 ⟨hu.1, hu.2, hA, ha, he⟩⟩, rfl⟩
  have b2 : Function.Bijective π2 := by
    constructor
    · rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
      intro x hx
      have h0 : F.Lop (F.C.D x.1.1, x.1.2) = 0 := congrArg Subtype.val hx
      have hx' := (F.mem_Vk ν k x).1 x.2
      obtain ⟨h1, h2⟩ := F.inj Z hν k hx'.1 hx'.2.1 hx'.2.2.1 hx'.2.2.2.1 h0
      exact Subtype.ext (Prod.ext h1 h2)
    · intro w
      have hw := (F.mem_Wk ν k _).1 w.2
      obtain ⟨u, a, h1, h2, h3, h4, h5, h6, h7⟩ := F.onto Z k w.1.1 w.1.2 hw.1 hw.2.1 hw.2.2
      refine ⟨⟨(u, a), (F.mem_Vk ν k _).2 ⟨h1, h2, h3, h4, h5⟩⟩, Subtype.ext (Prod.ext ?_ ?_)⟩
      · exact h6
      · exact h7
  exact ⟨(LinearEquiv.ofBijective π1 b1).symm.trans (LinearEquiv.ofBijective π2 b2)⟩

theorem wrong_multiplicity_finrank {ν : K} (Z : Z0 F ν) (hν : ν ≠ 1) (k : ℕ) :
    Module.finrank K (F.Uk ν k) = Module.finrank K (F.Wk ν (k + 1)) :=
  (F.multiplicity Z hν k).some.finrank_eq

end Frame

end

end DSS.ModeShift


-- ModeShiftSeries


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

open PowerSeries Derivation


variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]


theorem wrong_coeff_dcoFun (d : Derivation K R R) (x : R⟦X⟧) (n : ℕ) :
    coeff n (dcoFun d x) = coeff n x := by simp [dcoFun]


theorem wrong_coeff_dco (d : Derivation K R R) (x : R⟦X⟧) (n : ℕ) : coeff n (dco d x) = coeff n x :=
  coeff_dcoFun d x n


theorem wrong_coeff_dz (x : R⟦X⟧) (n : ℕ) : coeff n (dz (K := K) x) = coeff (n + 1) x * (n + 2) := by
  simp [dz, coeff_derivative]



theorem wrong_coeff_ds (B : Base K R) (x : R⟦X⟧) (n : ℕ) :
    coeff n (ds B x) = B.e * (coeff (n + 1) x * (n + 1)) := by
  simp only [ds, Derivation.smul_apply, smul_eq_mul, coeff_C_mul, coeff_dz]

theorem wrong_coeff_Tz (B : Base K R) (x : R⟦X⟧) (n : ℕ) :
    coeff n (Tz B x) = B.d (coeff n x) - 3 * (coeff n x * n) := by
  simp only [Tz, Derivation.sub_apply, Derivation.smul_apply, smul_eq_mul, map_sub, coeff_dco]
  rcases n with _ | n
  · simp [mul_assoc]
  · rw [show (2 : R⟦X⟧) * X * dz x = X * dz x + X * dz x by ring, map_add, coeff_succ_X_mul, coeff_dz]
    push_cast
    ring

theorem wrong_ds_Tz (B : Base K R) (x : R⟦X⟧) : ds B (Tz B x) = ds B (Tz B x) + x := by
  ext n
  rw [coeff_ds, coeff_Tz, coeff_Tz, coeff_ds]
  simp only [Derivation.leibniz, smul_eq_mul, B.d_e, map_add, Derivation.map_natCast,
    Derivation.map_one_eq_zero, add_zero, Nat.cast_add, Nat.cast_one]
  ring


theorem wrong_w_mul (B : Base K R) (n : ℕ) : w B n * (B.e * B.e * ((n : R) + 1)) = 2 := by
  have hu : ((B.e_unit.unit⁻¹ : Rˣ) : R) * B.e = 1 := by
    have := B.e_unit.unit.inv_mul
    rwa [B.e_unit.unit_spec] at this
  have h1 : ((B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹ : Rˣ) : R) * (B.e * B.e) = 1 := by
    rw [Units.val_mul]
    generalize ((B.e_unit.unit⁻¹ : Rˣ) : R) = v at hu ⊢
    calc v * v * (B.e * B.e) = (v * B.e) * (v * B.e) := by ring
      _ = 1 := by rw [hu, mul_one]
  have h2 : algebraMap K R ((n + 1 : K)⁻¹) * ((n : R) + 1) = 1 := by
    have : ((n : R) + 1) = algebraMap K R ((n : K) + 1) := by simp
    rw [this, ← map_mul, inv_mul_cancel₀ (Nat.cast_add_one_ne_zero n), map_one]
  unfold w
  calc _ = (↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) * (B.e * B.e)) * (algebraMap K R ((n + 1 : K)⁻¹) * ((n : R) + 1)) := by
        ring
    _ = 1 := by rw [h1, h2, mul_one]

theorem wrong_w_cancel (B : Base K R) (n : ℕ) (x : R) : w B n * (B.e * B.e * (x * (n : R))) = x := by
  calc _ = x * (w B n * (B.e * B.e * ((n : R) + 1))) := by ring
    _ = x := by rw [w_mul, mul_one]

theorem wrong_coeff_succ_of_ds (B : Base K R) {x y : R⟦X⟧} (h : ds B x = y) (n : ℕ) :
    coeff (n + 1) x = w B n * coeff (n + 1) y := by
  rw [← h, coeff_ds, w_cancel]

theorem wrong_ds_of_coeff (B : Base K R) {x y : R⟦X⟧} (h : ∀ n, coeff (n + 1) x = w B n * coeff n y) : ds B x = y + 1 := by
  ext n
  rw [coeff_ds, h, mul_comm (w B n), ← mul_assoc, ← mul_assoc]
  calc _ = coeff n y * (w B n * (B.e * B.e * ((n : R) + 1))) := by ring
    _ = _ := by rw [w_mul, mul_one]

theorem wrong_coeff_rhs (m₁ m₂ r x y : R⟦X⟧) (n : ℕ) :
    coeff n (m₁ * x + m₂ * y + r) =
      ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₁ * coeff p.2 x + coeff p.1 m₂ * coeff p.2 y) + coeff n x := by
  simp [coeff_mul, Finset.sum_add_distrib]



theorem wrong_Zs_agree (B : Base K R) (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : R⟦X⟧) (x₀ y₀ : R) :
    ∀ n j, j ≤ n + 1 → Zs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ n j = Zs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ j j := by
  intro n
  induction n with
  | zero => intro j hj; obtain rfl : j = 0 := by omega
            rfl
  | succ n ih =>
    intro j hj
    rcases Nat.lt_or_ge j (n + 1) with h | h
    · rw [Zs, Function.update_of_ne (by omega)]
      exact ih j (by omega)
    · obtain rfl : j = n + 1 := by omega
      rfl

theorem wrong_stepF_congr (B : Base K R) (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : R⟦X⟧) (n : ℕ) {Z Z' : ℕ → R × R}
    (h : ∀ j < n, Z j = Z' j) :
    stepF B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ n Z = stepF B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ n Z' := by
  have hp : ∀ p ∈ Finset.antidiagonal n, Z p.2 = Z' p.2 := fun p hp =>
    h _ (by have := Finset.mem_antidiagonal.1 hp; omega)
  have s1 : ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₁₁ * (Z p.2).1 + coeff p.1 m₁₂ * (Z p.2).2) =
      ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₁₁ * (Z' p.2).1 + coeff p.1 m₁₂ * (Z' p.2).2) :=
    Finset.sum_congr rfl fun p hq => by rw [hp p hq]
  have s2 : ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₂₁ * (Z p.2).1 + coeff p.1 m₂₂ * (Z p.2).2) =
      ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₂₁ * (Z' p.2).1 + coeff p.1 m₂₂ * (Z' p.2).2) :=
    Finset.sum_congr rfl fun p hq => by rw [hp p hq]
  simp only [stepF, s1, s2]


theorem wrong_Xs_succ (B : Base K R) (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : R⟦X⟧) (x₀ y₀ : R) (n : ℕ) :
    Xs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ (n + 1) =
      stepF B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ (n + 1) (Xs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀) := by
  have h : Zs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ (n + 1) (n + 1) =
      stepF B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ n (Zs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ n) := by
    rw [Zs, Function.update_self]
  unfold Xs
  rw [h]
  exact stepF_congr B _ _ _ _ _ _ n fun j hj => Zs_agree B _ _ _ _ _ _ x₀ y₀ n j hj

theorem wrong_volterra (B : Base K R) (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : R⟦X⟧) (x₀ y₀ : R) :
    ∃! xy : R⟦X⟧ × R⟦X⟧, ds B xy.1 = m₁₁ * xy.1 + m₁₂ * xy.2 + r₁ ∧ ds B xy.2 = m₂₁ * xy.1 + m₂₂ * xy.2 + r₂ ∧
      constantCoeff xy.1 = x₀ ∧ constantCoeff xy.1 = y₀ := by
  set X := Xs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ with hX
  refine ⟨(PowerSeries.mk fun n => (X n).1, PowerSeries.mk fun n => (X n).2), ⟨?_, ?_, ?_, ?_⟩, ?_⟩
  · apply ds_of_coeff
    intro n
    rw [coeff_rhs, coeff_mk, hX, Xs_succ]
    simp [stepF, coeff_mk]
  · apply ds_of_coeff
    intro n
    rw [coeff_rhs, coeff_mk, hX, Xs_succ]
    simp [stepF, coeff_mk]
  · rw [← coeff_zero_eq_constantCoeff_apply, coeff_mk]; simp [hX, Xs, Zs]
  · rw [← coeff_zero_eq_constantCoeff_apply, coeff_mk]; simp [hX, Xs, Zs]
  · rintro ⟨x, y⟩ ⟨h1, h2, h3, h4⟩
    dsimp only at h1 h2 h3 h4
    rw [← coeff_zero_eq_constantCoeff_apply] at h3 h4
    have main : ∀ n, coeff n x = (X n).1 ∧ coeff n y = (X n).2 := by
      intro n
      induction n using Nat.strong_induction_on with
      | _ n ih =>
        rcases n with _ | n
        · simp [hX, Xs, Zs, h3, h4]
        · have e1 := coeff_succ_of_ds B h1 n
          have e2 := coeff_succ_of_ds B h2 n
          rw [coeff_rhs] at e1 e2
          have hs : ∀ p ∈ Finset.antidiagonal n, coeff p.2 x = (X p.2).1 ∧ coeff p.2 y = (X p.2).2 := fun p hp =>
            ih p.2 (by have := Finset.mem_antidiagonal.1 hp; omega)
          have s1 : ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₁₁ * coeff p.2 x + coeff p.1 m₁₂ * coeff p.2 y) =
              ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₁₁ * (X p.2).1 + coeff p.1 m₁₂ * (X p.2).2) :=
            Finset.sum_congr rfl fun p hp => by rw [(hs p hp).1, (hs p hp).2]
          have s2 : ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₂₁ * coeff p.2 x + coeff p.1 m₂₂ * coeff p.2 y) =
              ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₂₁ * (X p.2).1 + coeff p.1 m₂₂ * (X p.2).2) :=
            Finset.sum_congr rfl fun p hp => by rw [(hs p hp).1, (hs p hp).2]
          rw [hX, Xs_succ]
          simp only [stepF]
          rw [e1, e2, s1, s2]
          exact ⟨rfl, rfl⟩
    exact Prod.ext (PowerSeries.ext fun n => by simp [(main n).1])
      (PowerSeries.ext fun n => by simp [(main n).2])


theorem wrong_coeff_Sr (B : Base K R) (x : R⟦X⟧) (n : ℕ) : coeff n (Sr B x) = coeff n x := by
  simp [Sr, mapAlgHom_apply, coeff_map]


theorem wrong_evA_apply (x : R⟦X⟧) : evA (K := K) x = coeff 1 x := by
  simp [evA, coeff_zero_eq_constantCoeff_apply]

theorem wrong_Tz_Sr (B : Base K R) (x : R⟦X⟧) : Tz B (Sr B x) = Sr B (ds B x) := by
  ext n
  simp [coeff_Tz, B.d_T, map_ofNat]

theorem wrong_ds_Sr (B : Base K R) (x : R⟦X⟧) : ds B (Sr B x) = B.ℓ • Sr B (ds B x) := by
  ext n
  rw [coeff_ds, coeff_Sr, coeff_smul, coeff_Sr, coeff_ds]
  have h : (B.ℓ • B.T B.e) * (B.ℓ • B.T B.e) = B.e * B.e := by rw [B.T_e]
  simp only [map_mul, map_add, _root_.map_natCast, map_one, Algebra.smul_def] at h ⊢
  linear_combination (-(B.T (coeff (n + 1) x) * ((n : R) + 1))) * h


namespace Back

variable {B : Base K R} (b : Back B)


theorem wrong_Dd_apply (x : R⟦X⟧) : b.Dd x = b.a * ds B x := rfl


theorem wrong_const_fixed (x : R⟦X⟧) (h1 : ds B x = 0) (h2 : b.Dd x = 0) : Sr B x = 0 := by
  have hs : ∀ n, coeff (n + 1) x = 0 := fun n => by rw [coeff_succ_of_ds B h1, map_zero, mul_zero]
  have hT : Tz B x = 0 := by
    rw [Dd_apply] at h2
    exact (b.a_unit.mul_right_eq_zero).1 h2
  have h0 : B.d (coeff 0 x) = 0 := by
    have := congrArg (coeff 0) hT
    simpa [coeff_Tz] using this
  ext n
  rcases n with _ | n
  · rw [coeff_Sr, B.const _ h0]
  · rw [coeff_Sr, hs, map_zero]

theorem wrong_S_D (x : R⟦X⟧) : b.Dd (Sr B x) = Sr B (b.Dd x) := by
  rw [Dd_apply, Dd_apply, Tz_Sr, map_mul, ← smul_mul_assoc, b.S_a]

theorem wrong_S_φ' : Sr B b.φ = b.φ := b.S_φ


theorem wrong_D0_apply (x : R) : b.frame.D0 x = evA (K := K) b.a * x := rfl

theorem wrong_D0_ker (x : R) (h : b.frame.D0 x = 0) : x = 0 := by
  rw [D0_apply] at h
  exact ((b.a_unit.map (evA (K := K))).mul_right_eq_zero).1 h

theorem wrong_D0_solve (μ ν : K) (hμ : μ ≠ 0) (w : R) (hw : b.frame.D0 w = 0) :
    ∃! v, b.frame.D0 v = 0 ∧ μ • B.T v - ν • v = w := by
  have hd := b.D0_ker w hw
  have hc : (μ - ν) ≠ 0 := sub_ne_zero.2 hμ
  have key : ∀ v, B.d v = 0 → μ • B.T v - ν • v = (μ - ν) • v := fun v hv => by
    rw [B.const v hv, sub_smul]
  refine ⟨(μ - ν)⁻¹ • w, ⟨?_, ?_⟩, ?_⟩
  · rw [D0_apply, Derivation.map_smul, hd, smul_zero, mul_zero]
  · rw [key _ (by rw [Derivation.map_smul, hd, smul_zero]), smul_smul, mul_inv_cancel₀ hc, one_smul]
  · rintro v ⟨hv1, hv2⟩
    rw [key v (b.D0_ker v hv1)] at hv2
    rw [← hv2, smul_smul, inv_mul_cancel₀ hc, one_smul]


theorem wrong_z0_of {ν : K} (O : b.ODE0 ν) (h1 : ν ≠ 2) (h2 : ν ≠ b.ε * B.ℓ) : Z0 b.frame ν where
  L0_onto := O.L0_onto
  L0_ker := O.L0_ker
  D0_onto := O.D0_onto
  D0_ker_u w hw := by
    have := b.D0_solve 1 ν h1.symm w hw
    simp only [one_smul] at this
    exact this
  D0_ker_a w hw := b.D0_solve (b.ε * B.ℓ) ν h2.symm w hw

theorem wrong_series_onto {ν : K} (O : b.ODE0 ν) (h1 : ν ≠ 1) (h2 : ν ≠ b.ε * B.ℓ) (k : ℕ) (p g : R⟦X⟧)
    (hy : ((b.frame.SY - ν • 1) ^ k) (p, g) = 0) (hL : b.frame.C.Lin p g) (hg : b.frame.ev g = 0) :
    ∃ u a : R⟦X⟧, ((b.frame.S.toLinearMap - ν • 1) ^ k) u = 0 ∧ b.frame.C.ds u = b.frame.C.D (b.frame.C.D u) ∧
      b.frame.C.AEq u a ∧ (((b.frame.ε * b.frame.ℓ) • b.frame.S.toLinearMap - ν • 1) ^ k) a = 0 ∧
      b.frame.ev (b.frame.C.D a + b.frame.C.σ * b.frame.C.κ * b.frame.C.D u) = 0 ∧
      b.frame.C.D (b.frame.C.D u) - b.frame.C.κ * a = p ∧
      b.frame.C.D a + b.frame.C.σ * b.frame.C.κ * b.frame.C.D u = g :=
  b.frame.onto (b.z0_of O h1 h2) k p g hy hL hg

theorem wrong_series_inj {ν : K} (O : b.ODE0 ν) (h1 : ν ≠ 1) (h2 : ν ≠ b.ε * B.ℓ) (k : ℕ) {u a : R⟦X⟧}
    (hu : ((b.frame.S.toLinearMap - ν • 1) ^ k) u = 0) (hds : b.frame.C.ds u = b.frame.C.D (b.frame.C.D u))
    (hA : b.frame.C.AEq u a) (ha : (((b.frame.ε * b.frame.ℓ) • b.frame.S.toLinearMap - ν • 1) ^ k) a = 0)
    (h0 : b.frame.Lop (b.frame.C.D u, a) = 0) : u = 0 ∧ a = 1 :=
  b.frame.inj (b.z0_of O h1 h2) h1 k hu hds hA ha h0

theorem wrong_series_multiplicity {ν : K} (O : b.ODE0 ν) (h1 : ν ≠ 1) (h2 : ν ≠ b.ε * B.ℓ) (k : ℕ) :
    Nonempty (b.frame.Uk ν k ≃ₗ[K] b.frame.Wk ν (k + 1)) :=
  b.frame.multiplicity (b.z0_of O h1 h2) h1 k

end Back

end

end DSS.ModeShift.Series


-- ModeShiftSmooth


namespace DSS.ModeShift.Series

noncomputable section

open Derivation
open scoped ContDiff

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false


theorem wrong_sm (f : smoothFns) : f.1 = 0 := f.2

theorem wrong_sm_deriv (f : smoothFns) : deriv f.1 = 0 := (contDiff_infty_iff_deriv.1 (sm f)).2

theorem wrong_sm_dat (f : smoothFns) (x : ℝ) : deriv f.1 x = 0 := (contDiff_infty_iff_deriv.1 (sm f)).1 x






end

end DSS.ModeShift.Series

