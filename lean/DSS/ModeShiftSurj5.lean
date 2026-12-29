import DSS.ModeShiftSurj4

/-!
# Every mode (p, g) comes from exactly one u (#1329, piece 5)

For a background in the series frame (`FBack`) and a multiplier ν that is no power ℓ^m of the half-echo factor, with
∂_τ onto the ring (`hd`) and the diagonal 1 + 2 e₁ (n + 1) never zero (`Diag`):

* `gOf p` is the one g with g(0) = 0 and ρ₂(p, g) = 0;
* `Psi u` = ρ₁(Φ u, gOf (Φ u)) is the equation for u at finite e;
* `mode_of_u` and `u_of_mode` say that u ↦ (Φ u, gOf (Φ u)) is a bijection of the solutions of `Psi u = 0` whose
  coefficients lie in the (T − ν)^k kernel onto the modes (p, g), g(0) = 0, ρ₁ = ρ₂ = 0, whose coefficients lie in
  the (ℓ² T − ν)^k kernel.

All of it is for formal series in X over R: nothing here is about convergence, regularity at the center, or the
existence of a background.
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation DSS.ModeShiftReact

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

namespace FBack

variable {B : Base K R} (b : FBack B)

/-- The g of the mode (p, g): the one with g(0) = 0 and ρ₂(p, g) = 0. -/
def gOf (hg : b.Diag) (p : R⟦X⟧) : R⟦X⟧ := Classical.choose (b.g_exists hg p)

theorem gOf_spec (hg : b.Diag) (p : R⟦X⟧) : coeff 0 (b.gOf hg p) = 0 ∧ b.bg.ρ2 p (b.gOf hg p) = 0 :=
  Classical.choose_spec (b.g_exists hg p)

/-- The equation for u at finite e: ρ₁ at the momentum Φ u and its g. -/
def Psi (hg : b.Diag) (u : R⟦X⟧) : R⟦X⟧ := b.bg.ρ1 (b.Phi u) (b.gOf hg (b.Phi u))

variable (hd : ∀ y : R, ∃ x, B.d x = y) {ν : K} (hν : ∀ n : ℕ, B.ℓ ^ (2 * n) ≠ ν ∧ B.ℓ ^ (2 * n + 1) ≠ ν)

include hd hν

/-- A solution u of Ψ u = 0 gives a mode (Φ u, gOf (Φ u)). -/
theorem mode_of_u (hg : b.Diag) (k : ℕ) {u : R⟦X⟧} (hu : ∀ n, coeff n u ∈ Uk B ν k) (hΨ : b.Psi hg u = 0) :
    (∀ n, coeff n (b.Phi u) ∈ Vk B (B.ℓ * B.ℓ) ν k) ∧ coeff 0 (b.gOf hg (b.Phi u)) = 0 ∧
      b.bg.ρ1 (b.Phi u) (b.gOf hg (b.Phi u)) = 0 ∧ b.bg.ρ2 (b.Phi u) (b.gOf hg (b.Phi u)) = 0 :=
  ⟨fun n => b.Phi_mem hu n, (b.gOf_spec hg _).1, hΨ, (b.gOf_spec hg _).2⟩

/-- **Every mode comes from exactly one u.** A mode (p, g) with g(0) = 0 and ρ₂(p, g) = 0, p with coefficients in the
(ℓ² T − ν)^k kernel, is (Φ u, gOf (Φ u)) for exactly one u with coefficients in the (T − ν)^k kernel; and
Ψ u = 0 exactly when ρ₁(p, g) = 0. -/
theorem u_of_mode (hg : b.Diag) (k : ℕ) {p g : R⟦X⟧} (hp : ∀ n, coeff n p ∈ Vk B (B.ℓ * B.ℓ) ν k)
    (hg0 : coeff 0 g = 0) (hρ2 : b.bg.ρ2 p g = 0) :
    ∃! u : R⟦X⟧, (∀ n, coeff n u ∈ Uk B ν k) ∧ b.Phi u = p ∧ g = b.gOf hg p ∧
      (b.Psi hg u = 0 ↔ b.bg.ρ1 p g = 0) := by
  obtain ⟨u, hu, hpu⟩ := b.Phi_exists hd hν k hp
  have hgg : g = b.gOf hg p := b.g_unique hg hg0 hρ2 (b.gOf_spec hg p).1 (b.gOf_spec hg p).2
  refine ⟨u, ⟨hu, hpu, hgg, ?_⟩, ?_⟩
  · unfold Psi
    rw [hpu, ← hgg]
  · rintro v ⟨hv, hpv, -, -⟩
    exact b.Phi_unique hd hν k hv hu (hpv.trans hpu.symm)

end FBack

end

end DSS.ModeShift.Series
