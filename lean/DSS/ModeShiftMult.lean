import DSS.ModeShiftOnto
import Mathlib.LinearAlgebra.Dimension.Finrank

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

/-- On an eigenvector, a power of P − α is the power of its eigenvalue minus α. -/
theorem pow_eigen {M : Type*} [AddCommGroup M] [Module K M] (P : Module.End K M) (α c : K) (x : M)
    (hx : P x = c • x) (k : ℕ) : ((P - α • 1) ^ k) x = (c - α) ^ k • x := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, Module.End.mul_apply]
    have : (P - α • 1) x = (c - α) • x := by simp [hx, sub_smul]
    rw [this, _root_.map_smul, ih, smul_smul, pow_succ, mul_comm]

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

/-- **The gauge field is unique** (the note's "exactly one solution"; uses ν ≠ εℓ through `Z0`). Two fields a, a'
that solve the equation of a for u, have the generalized eigenvalue ν and satisfy D a + σ κ D u = 0 at s = 0 are
equal. -/
theorem a_unique {ν : K} (Z : Z0 F ν) (k : ℕ) {u a a' : A} (hA : F.C.AEq u a) (hA' : F.C.AEq u a')
    (ha : (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0)
    (ha' : (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a' = 0)
    (he : F.ev (F.C.D a + F.C.σ * F.C.κ * F.C.D u) = 0) (he' : F.ev (F.C.D a' + F.C.σ * F.C.κ * F.C.D u) = 0) :
    a = a' := by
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

/-- The pair (D u, a) of a generalized mode has the generalized eigenvalue ν under (ℓ S, ε ℓ S). -/
theorem SX_pow_zero {ν : K} (k : ℕ) {u a : A} (hu : ((F.S.toLinearMap - ν • 1) ^ k) u = 0)
    (ha : (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0) : ((F.SX - ν • 1) ^ k) (F.C.D u, a) = 0 := by
  have h : ((F.SX - ν • 1) ^ k) (F.C.D u, a) = _ := prod_pow (F.ℓ • F.S.toLinearMap)
    ((F.ε * F.ℓ) • F.S.toLinearMap) ν k (F.C.D u, a)
  have h1 := pow_intertwine F.C.D.toLinearMap F.S.toLinearMap (F.ℓ • F.S.toLinearMap) ν (fun x => F.S_D x) k u
  simp only [Derivation.coeFn_coe] at h1
  rw [h]
  simp only [← h1, hu, map_zero, ha]
  rfl

/-- **The image is a generalized mode of the linearized equations** (the Proposition with its powers, for chains). -/
theorem pair_mem {ν : K} (k : ℕ) {u a : A} (hu : ((F.S.toLinearMap - ν • 1) ^ k) u = 0)
    (hds : F.C.ds u = F.C.D (F.C.D u)) (hA : F.C.AEq u a)
    (ha : (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0) :
    F.C.Lin (F.C.D (F.C.D u) + F.C.κ * a) (F.C.D a + F.C.σ * F.C.κ * F.C.D u) ∧
      ((F.SY - ν • 1) ^ k) (F.Lop (F.C.D u, a)) = 0 := by
  refine ⟨F.C.shift_lin hds hA, ?_⟩
  rw [← pow_intertwine F.Lop F.SX F.SY ν (fun x => F.Lop_SX x) k, F.SX_pow_zero k hu ha, map_zero]

/-- A pair of the linearized equations as an element of the kernel of `Linop`. -/
theorem Linop_eq_zero_iff (y : A × A) : F.Linop y = 0 ↔ F.C.Lin y.1 y.2 := by
  simp only [Linop, LinearMap.coe_mk, AddHom.coe_mk, Curve.Lin, Curve.dκ, Prod.ext_iff, Prod.fst_zero,
    Prod.snd_zero, sub_eq_zero]

/-- **One to one** (the note's "One to one"; uses ν ≠ 1, that is λ ≢ 2 + iω, and `Z0`). If the image of (u, a) is 0,
then u = 0 and a = 0. -/
theorem inj {ν : K} (Z : Z0 F ν) (hν : ν ≠ 1) (k : ℕ) {u a : A} (hu : ((F.S.toLinearMap - ν • 1) ^ k) u = 0)
    (hds : F.C.ds u = F.C.D (F.C.D u)) (hA : F.C.AEq u a)
    (ha : (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0)
    (h0 : F.Lop (F.C.D u, a) = 0) : u = 0 ∧ a = 0 := by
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

/-- Membership in `Uk`. -/
theorem mem_Uk (k : ℕ) (u : A) : u ∈ F.Uk ν k ↔
    ((F.S.toLinearMap - ν • 1) ^ k) u = 0 ∧ F.C.ds u = F.C.D (F.C.D u) := by
  simp [Uk, Submodule.mem_inf, LinearMap.mem_ker, sub_eq_zero]

/-- Membership in `Wk`. -/
theorem mem_Wk (k : ℕ) (y : A × A) : y ∈ F.Wk ν k ↔
    ((F.SY - ν • 1) ^ k) y = 0 ∧ F.C.Lin y.1 y.2 ∧ F.ev y.2 = 0 := by
  rw [← F.Linop_eq_zero_iff]
  simp [Wk, Submodule.mem_inf, LinearMap.mem_ker, and_assoc]

/-- Membership in `Vk`. -/
theorem mem_Vk (k : ℕ) (x : A × A) : x ∈ F.Vk ν k ↔
    ((F.S.toLinearMap - ν • 1) ^ k) x.1 = 0 ∧ F.C.ds x.1 = F.C.D (F.C.D x.1) ∧ F.C.AEq x.1 x.2 ∧
      (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) x.2 = 0 ∧
        F.ev (F.C.D x.2 + F.C.σ * F.C.κ * F.C.D x.1) = 0 := by
  simp [Vk, Submodule.mem_inf, LinearMap.mem_ker, sub_eq_zero, Aeqop, Curve.AEq, and_assoc, mul_assoc]

/-- **Multiplicity** (the note's "Multiplicity", item 6 of #1329). With `Z0` and ν ≠ 1, the generalized modes of
length k of the test field and those of the spherical field are linearly isomorphic. -/
theorem multiplicity {ν : K} (Z : Z0 F ν) (hν : ν ≠ 1) (k : ℕ) : Nonempty (F.Uk ν k ≃ₗ[K] F.Wk ν k) := by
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

/-- The two multiplicities agree: the dimensions of the generalized modes of length k are equal. -/
theorem multiplicity_finrank {ν : K} (Z : Z0 F ν) (hν : ν ≠ 1) (k : ℕ) :
    Module.finrank K (F.Uk ν k) = Module.finrank K (F.Wk ν k) :=
  (F.multiplicity Z hν k).some.finrank_eq

end Frame

end

end DSS.ModeShift
