import DSS.ModeShiftOnto

/-!
# Test-field modes and spherical modes have the same multiplicity (#1329 items 4 and 6)

Over a `Frame` and the conditions `Z0` at s = 0, for an eigenvalue ν of the change of scale by half an echo and a
length k of chains of generalized modes:
- `fwd_exists`, `a_unique`: a test field has one gauge field a with a = 0 at s = 0 in the sense of the note
  (D a + σ κ D u = 0 there) and the same generalized eigenvalue;
- `pair_mem`: the pair (D² u + κ a, D a + σ κ D u) is a generalized mode of the linearized equations;
- `inj`: the map is one to one;
- `multiplicity` (with `onto` of `ModeShiftOnto`): it is a linear isomorphism of the generalized modes of the
  test field onto those of the spherical field, so their dimensions agree.
-/

set_option linter.unusedSimpArgs false

namespace DSS.ModeShift

noncomputable section

open Derivation

variable {K A B : Type*} [Field K] [CommRing A] [CommRing B] [Algebra K A] [Algebra K B]

namespace Frame

variable (F : Frame K A B) (ν : K)

/-- (p, g) ↦ the two defects of the linearized equations of section 1. -/
def Linop : A × A →ₗ[K] A × A where
  toFun y := (F.C.ds y.1 - (F.C.D (F.C.D y.1 - y.2 * F.C.κ) - y.2 * F.C.D F.C.κ),
    F.C.ds y.2 - 2 * F.C.σ * F.C.κ * (F.C.D y.1 - y.2 * F.C.κ))
  map_add' x y := by
    simp only [Prod.fst_add, Prod.snd_add, map_add, map_sub, Derivation.leibniz, smul_eq_mul, Prod.mk_add_mk,
      Prod.mk.injEq]
    constructor <;> ring
  map_smul' r x := by
    simp only [Prod.smul_fst, Prod.smul_snd, Derivation.map_smul, map_sub, Derivation.leibniz, smul_eq_mul,
      RingHom.id_apply, Prod.smul_mk, Prod.mk.injEq]
    simp only [Algebra.smul_def]
    constructor <;> ring

/-- (u, a) ↦ a_s − σ (κ² a + κ D² u − D u D κ), the defect of the equation of a. -/
def Aeqop : A × A →ₗ[K] A where
  toFun x := F.C.ds x.2 - F.C.σ * (F.C.κ ^ 2 * x.2 + F.C.κ * F.C.D (F.C.D x.1) - F.C.D x.1 * F.C.D F.C.κ)
  map_add' x y := by
    simp only [Prod.fst_add, Prod.snd_add, map_add]
    ring
  map_smul' r x := by
    simp only [Prod.smul_fst, Prod.smul_snd, Derivation.map_smul, RingHom.id_apply]
    simp only [Algebra.smul_def]
    ring

/-- The generalized modes of the test field: (S − ν)^k u = 0 and u_s = D² u. -/
def Uk (k : ℕ) : Submodule K A :=
  LinearMap.ker ((F.S.toLinearMap - ν • 1) ^ k) ⊓
    LinearMap.ker (F.C.ds.toLinearMap - F.C.D.toLinearMap ∘ₗ F.C.D.toLinearMap)

/-- The generalized spherical modes: (Ŝ − ν)^k (p, g) = 0, the linearized equations, and g = 0 at s = 0. -/
def Wk (k : ℕ) : Submodule K (A × A) :=
  LinearMap.ker ((F.SY - ν • 1) ^ k) ⊓ LinearMap.ker F.Linop ⊓
    LinearMap.ker (F.ev.toLinearMap ∘ₗ LinearMap.snd K A A)

/-- The pairs (u, a) that the map takes from one space to the other. -/
def Vk (k : ℕ) : Submodule K (A × A) :=
  LinearMap.ker (((F.S.toLinearMap - ν • 1) ^ k) ∘ₗ LinearMap.fst K A A) ⊓
    LinearMap.ker ((F.C.ds.toLinearMap - F.C.D.toLinearMap ∘ₗ F.C.D.toLinearMap) ∘ₗ LinearMap.fst K A A) ⊓
    LinearMap.ker F.Aeqop ⊓
    LinearMap.ker ((((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) ∘ₗ LinearMap.snd K A A) ⊓
    LinearMap.ker (F.ev.toLinearMap ∘ₗ (F.C.D.toLinearMap ∘ₗ LinearMap.snd K A A +
      LinearMap.mulLeft K (F.C.σ * F.C.κ) ∘ₗ F.C.D.toLinearMap ∘ₗ LinearMap.fst K A A))

/-- ℓ S κ₀ = ε κ₀. -/
theorem SB_κ0 : F.ℓ • F.SB F.κ0 = F.ε • F.κ0 := by
  rw [κ0, ← F.ev_S, ← _root_.map_smul, F.S_κ, _root_.map_smul]

/-- σ is a constant of the change of scale at s = 0. -/
theorem SB_σ0 : F.SB (F.ev F.C.σ) = F.ev F.C.σ := by
  rw [← F.ev_S, F.S_σ]

/-- The source of the equation of a, as a map of f: f ↦ σ (κ D f − f D κ). -/
def Psi : A →ₗ[K] A :=
  LinearMap.mulLeft K (F.C.σ * F.C.κ) ∘ₗ F.C.D.toLinearMap - LinearMap.mulLeft K (F.C.σ * F.C.D F.C.κ)

/-- a ↦ a_s − σ κ² a. -/
def Zop : A →ₗ[K] A := F.C.ds.toLinearMap - LinearMap.mulLeft K (F.C.σ * F.C.κ ^ 2)

/-- The source of the equation of a is equivariant: Ψ (ℓ S f) = ε ℓ³ S (Ψ f). -/
theorem Psi_S (x : A) : F.Psi ((F.ℓ • F.S.toLinearMap) x) = ((F.ε * (F.ℓ * F.ℓ * F.ℓ)) • F.S.toLinearMap) (F.Psi x) := by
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

/-- The left side of the equation of a is equivariant: (a ↦ a_s − σ κ² a) (ε ℓ S a) = ε ℓ³ S (a_s − σ κ² a). -/
theorem Zop_S (x : A) :
    F.Zop (((F.ε * F.ℓ) • F.S.toLinearMap) x) = ((F.ε * (F.ℓ * F.ℓ * F.ℓ)) • F.S.toLinearMap) (F.Zop x) := by
  have h1 := F.S_ds x
  have hk := F.S_κ
  have hε : algebraMap K A F.ε * algebraMap K A F.ε = 1 := by rw [← map_mul, F.ε_sq, map_one]
  simp only [Zop, LinearMap.sub_apply, LinearMap.mulLeft_apply, LinearMap.smul_apply,
    AlgHom.toLinearMap_apply, Derivation.coeFn_coe, Derivation.map_smul, map_sub, map_mul, map_pow, F.S_σ, h1]
  simp only [Algebra.smul_def, map_mul] at *
  linear_combination (algebraMap K A F.ε * algebraMap K A F.ℓ * F.C.σ * F.S x *
      (algebraMap K A F.ℓ * F.S F.C.κ + algebraMap K A F.ε * F.C.κ)) * hk +
    (algebraMap K A F.ε * algebraMap K A F.ℓ * F.C.σ * F.S x * F.C.κ ^ 2) * hε

/-- **The gauge field exists** (the note's "From the test field to the spherical mode"). A generalized mode u of the
test field has a field a that solves the equation of a, has D a + σ κ D u = 0 at s = 0, and has the generalized
eigenvalue ν under ε ℓ S. -/
theorem fwd_exists {ν : K} (Z : Z0 F ν) (k : ℕ) (u : A) (hu : ((F.S.toLinearMap - ν • 1) ^ k) u = 0) :
    ∃ a : A, F.C.AEq u a ∧ (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0 ∧
      F.ev (F.C.D a + F.C.σ * F.C.κ * F.C.D u) = 0 := by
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

end Frame

end

end DSS.ModeShift
