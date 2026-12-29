import DSS.ModeShiftSurj2
import DSS.ModeShiftTri

/-!
# Every mode is the image of one u, level by level and on series (#1329, piece 5)

Φ is triangular with diagonal ξ_n ∘ ξ_n (`Phi_tri`). With `ξ_n` a bijection of the generalized eigenspaces
(`stage1`, `stage2`), `Phi_exists`, `Phi_unique` and `Phi_order` follow from the triangular solve of `ModeShiftTri`.
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

namespace FBack

variable {B : Base K R} (b : FBack B)

theorem Delta_surj (hd : ∀ y : R, ∃ x, B.d x = y) (n : ℕ) {ν : K} (h1 : B.ℓ ^ (2 * n) ≠ ν)
    (h2 : B.ℓ ^ (2 * n + 1) ≠ ν) (k : ℕ) (y : R) (hy : y ∈ Vk B (B.ℓ * B.ℓ) ν k) :
    ∃ x ∈ Uk B ν k, (b.ξ n ∘ₗ b.ξ n) x = y := by
  obtain ⟨z, ⟨hz, hzy⟩, _⟩ := b.stage2 hd n h2 k y (LinearMap.mem_ker.1 hy)
  obtain ⟨x, ⟨hx, hxz⟩, _⟩ := b.stage1 hd n h1 k z hz
  exact ⟨x, LinearMap.mem_ker.2 hx, by simp [hxz, hzy]⟩

theorem Delta_inj (hd : ∀ y : R, ∃ x, B.d x = y) (n : ℕ) {ν : K} (h1 : B.ℓ ^ (2 * n) ≠ ν)
    (h2 : B.ℓ ^ (2 * n + 1) ≠ ν) (k : ℕ) (x : R) (hx : x ∈ Uk B ν k) (h : (b.ξ n ∘ₗ b.ξ n) x = 0) :
    x = 0 := by
  have hx' := LinearMap.mem_ker.1 hx
  have hz : ((B.ℓ • Tl B - ν • 1) ^ k) (b.ξ n x) = 0 := by
    rw [← pow_intertwine (b.ξ n) (Tl B) (B.ℓ • Tl B) ν (fun x => b.ξ_T n x) k x, hx', map_zero]
  have hz0 : b.ξ n x = 0 :=
    ((b.stage2 hd n h2 k 0 (by simp)).unique ⟨hz, by simpa using h⟩ ⟨by simp, map_zero _⟩)
  exact ((b.stage1 hd n h1 k 0 (by simp)).unique ⟨hx', hz0⟩ ⟨by simp, map_zero _⟩)

/-- The change of scale on series times a scalar. -/
def Sop (B : Base K R) (c : K) : Module.End K R⟦X⟧ := c • (Sr B).toLinearMap

theorem coeff_pow_Sop (B : Base K R) (c ν : K) (k : ℕ) (x : R⟦X⟧) (n : ℕ) :
    coeff n (((Sop B c - ν • 1) ^ k) x) = ((c • Tl B - ν • 1) ^ k) (coeff n x) := by
  induction k generalizing x with
  | zero => simp
  | succ k ih =>
    rw [pow_succ', pow_succ', Module.End.mul_apply, Module.End.mul_apply, ← ih]
    simp [Sop, Tl, coeff_smul, coeff_Sr]

theorem Phi_mem {ν : K} {k : ℕ} {u : R⟦X⟧} (hu : ∀ n, coeff n u ∈ Uk B ν k) (n : ℕ) :
    coeff n (b.Phi u) ∈ Vk B (B.ℓ * B.ℓ) ν k := by
  have h0 : ((Sop B 1 - ν • 1) ^ k) u = 0 := by
    ext m
    rw [coeff_pow_Sop, one_smul]
    exact LinearMap.mem_ker.1 (hu m)
  have h1 := pow_intertwine b.Phi (Sop B 1) (Sop B (B.ℓ * B.ℓ)) ν
    (fun x => by simpa [Sop] using b.Phi_S x) k u
  rw [h0, map_zero] at h1
  refine LinearMap.mem_ker.2 ?_
  have h2 := congrArg (coeff n) h1.symm
  rwa [coeff_pow_Sop, map_zero] at h2

variable (hd : ∀ y : R, ∃ x, B.d x = y) {ν : K} (hν : ∀ n : ℕ, B.ℓ ^ (2 * n) ≠ ν ∧ B.ℓ ^ (2 * n + 1) ≠ ν)

include hd hν

/-- **Φ is onto the modes.** For each p with every coefficient in the (ℓ² T − ν)^k kernel there is a u with
every coefficient in the (T − ν)^k kernel and Φ u = p. -/
theorem Phi_exists (k : ℕ) {p : R⟦X⟧} (hp : ∀ n, coeff n p ∈ Vk B (B.ℓ * B.ℓ) ν k) :
    ∃ u : R⟦X⟧, (∀ n, coeff n u ∈ Uk B ν k) ∧ b.Phi u = p :=
  Tri.tri_exists (Φ := b.Phi) (Δ := fun n => b.ξ n ∘ₗ b.ξ n) (U := Uk B ν k) (W := Vk B (B.ℓ * B.ℓ) ν k)
    (fun n u hu => b.Phi_tri n u hu) (fun u hu n => b.Phi_mem hu n)
    (fun n y hy => b.Delta_surj hd n (hν n).1 (hν n).2 k y hy) hp

/-- **Φ is one to one on the modes.** -/
theorem Phi_unique (k : ℕ) {u u' : R⟦X⟧} (hu : ∀ n, coeff n u ∈ Uk B ν k)
    (hu' : ∀ n, coeff n u' ∈ Uk B ν k) (h : b.Phi u = b.Phi u') : u = u' :=
  Tri.tri_unique (Φ := b.Phi) (Δ := fun n => b.ξ n ∘ₗ b.ξ n) (U := Uk B ν k)
    (fun n u hu => b.Phi_tri n u hu) (fun n x hx h0 => b.Delta_inj hd n (hν n).1 (hν n).2 k x hx h0) hu hu' h

/-- **The order of u is that of Φ u.** -/
theorem Phi_order (k : ℕ) {u : R⟦X⟧} (hu : ∀ n, coeff n u ∈ Uk B ν k) {m : ℕ}
    (h : ∀ j < m, coeff j (b.Phi u) = 0) : ∀ j < m, coeff j u = 0 :=
  Tri.tri_order (Φ := b.Phi) (Δ := fun n => b.ξ n ∘ₗ b.ξ n) (U := Uk B ν k)
    (fun n u hu => b.Phi_tri n u hu) (fun n x hx h0 => b.Delta_inj hd n (hν n).1 (hν n).2 k x hx h0) hu h

end FBack

end

end DSS.ModeShift.Series
