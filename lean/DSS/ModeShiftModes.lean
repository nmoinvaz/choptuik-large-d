import DSS.ModeShift
import Mathlib.Algebra.Module.LinearMap.End
import Mathlib.LinearAlgebra.Prod

/-!
# The shift theorem at D = ∞ for modes: the operators and their scaling (#1329 items 3 to 6)

`Frame` collects what the note's proof of the Theorem uses of the background, with the change of scale by half an
echo `S`: the commutation of `S` with `∂_s` and `D` (the power of s is −2, that of D is 1, `ℓ = e^h`), the sign
`ε = -1` of the odd field φ, and the restriction `ev` to s = 0. Two hypotheses stand for analysis, each a field
with its own sentence: `volterra` (a linear system in s has exactly one solution for each value at s = 0) and
`const_fixed` (what ∂_s and D both kill is fixed by `S`). `DSS/ModeShiftSeries.lean` proves both for formal power
series in z with smooth coefficients in τ.
-/

set_option linter.unusedSimpArgs false

namespace DSS.ModeShift

noncomputable section

open Derivation

section Linear

variable {K M N : Type*} [Field K] [AddCommGroup M] [Module K M] [AddCommGroup N] [Module K N]

/-- An intertwining map takes powers of P − α to powers of Q − α. -/
theorem pow_intertwine (L : M →ₗ[K] N) (P : Module.End K M) (Q : Module.End K N) (α : K)
    (hLP : ∀ x, L (P x) = Q (L x)) (k : ℕ) (x : M) :
    L (((P - α • 1) ^ k) x) = ((Q - α • 1) ^ k) (L x) := by
  induction k generalizing x with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, Module.End.mul_apply, pow_succ, Module.End.mul_apply, ih]
    congr 1
    simp [hLP]

/-- Powers of P × Q − α act on the two components. -/
theorem prod_pow {M' : Type*} [AddCommGroup M'] [Module K M'] (P : Module.End K M) (Q : Module.End K M')
    (α : K) (k : ℕ) (x : M × M') :
    (((P.prodMap Q) - α • 1) ^ k) x = (((P - α • 1) ^ k) x.1, ((Q - α • 1) ^ k) x.2) := by
  induction k generalizing x with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, Module.End.mul_apply, ih]
    simp [pow_succ]

/-- **Generalized eigenspaces correspond.** Let L be onto with L P = Q L, and let P − α be a bijection of the
kernel of L. Then each x of the kernel of (Q − α)^k has exactly one preimage in the kernel of (P − α)^k. -/
theorem gen_bij (L : M →ₗ[K] N) (P : Module.End K M) (Q : Module.End K N) (α : K)
    (hLP : ∀ x, L (P x) = Q (L x)) (hsurj : Function.Surjective L)
    (hker : ∀ w, L w = 0 → ∃! v, L v = 0 ∧ P v - α • v = w) (k : ℕ) (y : N)
    (hy : ((Q - α • 1) ^ k) y = 0) : ∃! x, ((P - α • 1) ^ k) x = 0 ∧ L x = y := by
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

/-- The background with its change of scale. -/
structure Frame (K A B : Type*) [Field K] [CommRing A] [CommRing B] [Algebra K A] [Algebra K B] where
  C : Curve K A
  /-- The restriction to s = 0. -/
  ev : A →ₐ[K] B
  /-- D at s = 0. -/
  D0 : Derivation K B B
  ev_D : ∀ x, ev (C.D x) = D0 (ev x)
  ev_surj : Function.Surjective ev
  /-- The change of scale by half an echo, on A and on B. -/
  S : A →ₐ[K] A
  SB : B →ₐ[K] B
  ev_S : ∀ x, ev (S x) = SB (ev x)
  /-- ℓ = e^h, the factor of D under `S`, and ε = ±1, the sign of φ under `S`. -/
  ℓ : K
  ε : K
  ℓ_ne : ℓ ≠ 0
  ε_sq : ε * ε = 1
  S_D : ∀ x, C.D (S x) = ℓ • S (C.D x)
  S_ds : ∀ x, C.ds (S x) = (ℓ * ℓ) • S (C.ds x)
  S_φ : S C.φ = ε • C.φ
  S_σ : S C.σ = C.σ
  /-- Hypothesis of analysis: a linear system in s, with coefficients in A, has exactly one solution for each
  value at s = 0. -/
  volterra : ∀ (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : A) (x₀ y₀ : B), ∃! xy : A × A,
    C.ds xy.1 = m₁₁ * xy.1 + m₁₂ * xy.2 + r₁ ∧ C.ds xy.2 = m₂₁ * xy.1 + m₂₂ * xy.2 + r₂ ∧
      ev xy.1 = x₀ ∧ ev xy.2 = y₀
  /-- Hypothesis of analysis: what ∂_s and D both kill (the constants) is fixed by `S`. -/
  const_fixed : ∀ x, C.ds x = 0 → C.D x = 0 → S x = x

namespace Frame

variable (F : Frame K A B)

/-- (f, a) ↦ (D f + κ a, D a + σ κ f), the map of the Proposition. -/
def Lop : A × A →ₗ[K] A × A where
  toFun x := (F.C.D x.1 + F.C.κ * x.2, F.C.D x.2 + F.C.σ * F.C.κ * x.1)
  map_add' x y := by
    simp only [Prod.fst_add, Prod.snd_add, map_add, Prod.mk_add_mk, Prod.mk.injEq]
    constructor <;> ring
  map_smul' r x := by
    simp only [Prod.smul_fst, Prod.smul_snd, Derivation.map_smul, RingHom.id_apply, Prod.smul_mk, Prod.mk.injEq]
    constructor <;> simp [smul_add, mul_smul_comm]

/-- (f, a) ↦ (f_s + a D κ, a_s + σ f D κ): the left side of the continuation of the converse. -/
def Nop : A × A →ₗ[K] A × A where
  toFun x := (F.C.ds x.1 + x.2 * F.C.D F.C.κ, F.C.ds x.2 + F.C.σ * x.1 * F.C.D F.C.κ)
  map_add' x y := by
    simp only [Prod.fst_add, Prod.snd_add, map_add, Prod.mk_add_mk, Prod.mk.injEq]
    constructor <;> ring
  map_smul' r x := by
    simp only [Prod.smul_fst, Prod.smul_snd, Derivation.map_smul, RingHom.id_apply, Prod.smul_mk, Prod.mk.injEq]
    constructor <;> simp [smul_add, mul_smul_comm, smul_mul_assoc]

/-- (p, g) ↦ (D p − g κ, σ κ p): the source of the continuation of the converse. -/
def Rop : A × A →ₗ[K] A × A where
  toFun y := (F.C.D y.1 - y.2 * F.C.κ, F.C.σ * F.C.κ * y.1)
  map_add' x y := by
    simp only [Prod.fst_add, Prod.snd_add, map_add, Prod.mk_add_mk, Prod.mk.injEq]
    constructor <;> ring
  map_smul' r x := by
    simp only [Prod.smul_fst, Prod.smul_snd, Derivation.map_smul, RingHom.id_apply, Prod.smul_mk, Prod.mk.injEq]
    constructor <;> simp [smul_sub, mul_smul_comm, smul_mul_assoc]

/-- The change of scale on pairs (f, a): f has the factor ℓ of D, a has ε ℓ. -/
def SX : A × A →ₗ[K] A × A := (F.ℓ • F.S.toLinearMap).prodMap ((F.ε * F.ℓ) • F.S.toLinearMap)

/-- The change of scale on pairs (p, g): p has ℓ², g has ε ℓ². -/
def SY : A × A →ₗ[K] A × A :=
  ((F.ℓ * F.ℓ) • F.S.toLinearMap).prodMap ((F.ε * (F.ℓ * F.ℓ)) • F.S.toLinearMap)

/-- ℓ S κ = ε κ. -/
theorem S_κ : F.ℓ • F.S F.C.κ = F.ε • F.C.κ := by
  have := F.S_D F.C.φ
  rw [F.S_φ, Derivation.map_smul] at this
  exact this.symm

/-- ℓ² S (D κ) = ε D κ. -/
theorem S_Dκ : (F.ℓ * F.ℓ) • F.S (F.C.D F.C.κ) = F.ε • F.C.D F.C.κ := by
  have h := congrArg F.C.D F.S_κ
  rw [Derivation.map_smul, Derivation.map_smul, F.S_D, smul_smul] at h
  exact h

/-- **The map of the Proposition is equivariant**: L (Ŝ x) = Ŝ (L x), with Ŝ = (ℓ S, ε ℓ S) on (f, a) and
(ℓ² S, ε ℓ² S) on (p, g). -/
theorem Lop_SX (x : A × A) : F.Lop (F.SX x) = F.SY (F.Lop x) := by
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

/-- **The continuation's left side is equivariant**: N (Ŝ x) = ℓ² Ŝ (N x). -/
theorem Nop_SX (x : A × A) : F.Nop (F.SX x) = (F.ℓ * F.ℓ) • F.SX (F.Nop x) := by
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

/-- **The continuation's source is equivariant**: R (Ŝ y) = ℓ² Ŝ (R y), with Ŝ on (p, g) as in `Lop_SX`. -/
theorem Rop_SY (y : A × A) : F.Rop (F.SY y) = (F.ℓ * F.ℓ) • F.SX (F.Rop y) := by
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

/-- The restriction to s = 0 on pairs. -/
def evP : A × A →ₗ[K] B × B := F.ev.toLinearMap.prodMap F.ev.toLinearMap

/-- κ and σ at s = 0. -/
def κ0 : B := F.ev F.C.κ

/-- (f, a) ↦ (D₀ f + κ₀ a, D₀ a + σ₀ κ₀ f), the map of the Proposition at s = 0. -/
def L0 : B × B →ₗ[K] B × B where
  toFun x := (F.D0 x.1 + F.κ0 * x.2, F.D0 x.2 + F.ev F.C.σ * F.κ0 * x.1)
  map_add' x y := by
    simp only [Prod.fst_add, Prod.snd_add, map_add, Prod.mk_add_mk, Prod.mk.injEq]
    constructor <;> ring
  map_smul' r x := by
    simp only [Prod.smul_fst, Prod.smul_snd, Derivation.map_smul, RingHom.id_apply, Prod.smul_mk, Prod.mk.injEq]
    constructor <;> simp [smul_add, mul_smul_comm]

/-- The change of scale on pairs at s = 0, as `SX` and `SY` are on A. -/
def SXB : B × B →ₗ[K] B × B := (F.ℓ • F.SB.toLinearMap).prodMap ((F.ε * F.ℓ) • F.SB.toLinearMap)

/-- See `SXB`. -/
def SYB : B × B →ₗ[K] B × B :=
  ((F.ℓ * F.ℓ) • F.SB.toLinearMap).prodMap ((F.ε * (F.ℓ * F.ℓ)) • F.SB.toLinearMap)

/-- The restriction to s = 0 carries the maps of A to those of B. -/
theorem evP_equivariant (x : A × A) :
    F.evP (F.Lop x) = F.L0 (F.evP x) ∧ F.evP (F.SX x) = F.SXB (F.evP x) ∧ F.evP (F.SY x) = F.SYB (F.evP x) := by
  refine ⟨?_, ?_, ?_⟩
  · simp [evP, Lop, L0, κ0, F.ev_D]
  · simp [evP, SX, SXB, F.ev_S]
  · simp [evP, SY, SYB, F.ev_S]

/-- A solution of a homogeneous linear system in s that is 0 at s = 0 is 0. -/
theorem vol_zero (m₁₁ m₁₂ m₂₁ m₂₂ X₁ X₂ : A) (h₁ : F.C.ds X₁ = m₁₁ * X₁ + m₁₂ * X₂)
    (h₂ : F.C.ds X₂ = m₂₁ * X₁ + m₂₂ * X₂) (e₁ : F.ev X₁ = 0) (e₂ : F.ev X₂ = 0) : X₁ = 0 ∧ X₂ = 0 := by
  obtain ⟨xy, _, huniq⟩ := F.volterra m₁₁ m₁₂ m₂₁ m₂₂ 0 0 0 0
  have h1 := huniq (X₁, X₂) ⟨by simpa using h₁, by simpa using h₂, e₁, e₂⟩
  have h2 := huniq (0, 0) ⟨by simp, by simp, by simp, by simp⟩
  have := h1.trans h2.symm
  exact ⟨congrArg Prod.fst this, congrArg Prod.snd this⟩

end Frame

end

end DSS.ModeShift
