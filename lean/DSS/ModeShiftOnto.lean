import DSS.ModeShiftModes

/-!
# The converse of the shift theorem, abstract part (proof/A_all_modes_shift.md, "Onto"; #1329 items 4 to 6)

Everything here is linear algebra over a `Frame` (`DSS/ModeShiftModes.lean`). The analysis enters only through
the two hypotheses of the `Frame` (`volterra`, `const_fixed`) and the five solvability conditions of `Z0`,
which are the note's statements at s = 0 for the rate λ (the exclusions λ ≢ 1, 1 + iω, 2 + iω).
-/

namespace DSS.ModeShift

noncomputable section

open Derivation

variable {K A B : Type*} [Field K] [CommRing A] [CommRing B] [Algebra K A] [Algebra K B]

/-- **The conditions at s = 0** for the eigenvalue ν of the change of scale by half an echo. They hold when the
ordinary differential equations in τ at z = 0 have smooth solutions (L₀ and D₀ onto, since an antiderivative of a
smooth function is smooth) and ν avoids the exclusions of the note:
- `L0_onto`: (f, a) ↦ (D₀ f + κ₀ a, D₀ a + σ₀ κ₀ f) is onto;
- `L0_ker`: on its kernel the shift minus ν is a bijection (ν ≠ ±ℓ, that is λ ≢ 1, 1 + iω);
- `D0_onto`: D₀ is onto;
- `D0_ker_u`: on the kernel of D₀ the shift minus ν is a bijection (ν ≠ 1, that is λ ≢ 2 + iω);
- `D0_ker_a`: on the kernel of D₀ the shift of a minus ν is a bijection (ν ≠ εℓ, that is λ ≢ 1). -/
structure Z0 (F : Frame K A B) (ν : K) : Prop where
  L0_onto : Function.Surjective F.L0
  L0_ker : ∀ w, F.L0 w = 0 → ∃! v, F.L0 v = 0 ∧ F.SXB v - ν • v = w
  D0_onto : Function.Surjective F.D0
  D0_ker_u : ∀ w, F.D0 w = 0 → ∃! v, F.D0 v = 0 ∧ F.SB v - ν • v = w
  D0_ker_a : ∀ w, F.D0 w = 0 → ∃! v, F.D0 v = 0 ∧ (F.ε * F.ℓ) • F.SB v - ν • v = w

namespace Frame

variable (F : Frame K A B) (ν : K)

/-- Restriction to s = 0 is onto on pairs. -/
theorem evP_surj : Function.Surjective F.evP := by
  rintro ⟨b₁, b₂⟩
  obtain ⟨a₁, h₁⟩ := F.ev_surj b₁
  obtain ⟨a₂, h₂⟩ := F.ev_surj b₂
  exact ⟨(a₁, a₂), by simp [evP, h₁, h₂]⟩

/-- L₀ intertwines the shifts at s = 0. -/
theorem L0_SX (y : B × B) : F.L0 (F.SXB y) = F.SYB (F.L0 y) := by
  obtain ⟨x, rfl⟩ := F.evP_surj y
  have h1 := (F.evP_equivariant (F.SX x)).1
  have h2 := (F.evP_equivariant x).2.1
  have h3 := (F.evP_equivariant x).1
  have h4 := (F.evP_equivariant (F.Lop x)).2.2
  rw [← h2, ← h1, ← h3, ← h4, Lop_SX]

/-- D₀ intertwines the shift of u with that of f = D u. -/
theorem D0_SB (b : B) : F.D0 (F.SB b) = F.ℓ • F.SB (F.D0 b) := by
  obtain ⟨x, rfl⟩ := F.ev_surj b
  rw [← F.ev_S, ← F.ev_D, F.S_D, _root_.map_smul, F.ev_S, F.ev_D]

/-- The continuation has one solution: Nop z = 0 and z = 0 at s = 0 give z = 0. -/
theorem Nop_eq_zero (z : A × A) (h : F.Nop z = 0) (e : F.evP z = 0) : z = 0 := by
  have h1 : F.C.ds z.1 + z.2 * F.C.D F.C.κ = 0 := congrArg Prod.fst h
  have h2 : F.C.ds z.2 + F.C.σ * z.1 * F.C.D F.C.κ = 0 := congrArg Prod.snd h
  have e1 : F.ev z.1 = 0 := congrArg Prod.fst e
  have e2 : F.ev z.2 = 0 := congrArg Prod.snd e
  obtain ⟨r1, r2⟩ := F.vol_zero 0 (-F.C.D F.C.κ) (-(F.C.σ * F.C.D F.C.κ)) 0 z.1 z.2
    (by linear_combination h1) (by linear_combination h2) e1 e2
  exact Prod.ext r1 r2

/-- **Onto** (the note's "Onto", steps 1 to 3; item 5 of #1329). Let (p, g) solve the linearized equations
with g = 0 at s = 0, and let (ŜY − ν)^k (p, g) = 0. Then there are a test field u and a gauge field a such that
(D u, a) has the same property for ŜX, u_s = D² u, a solves the equation of a, D a + σ κ D u = 0 at s = 0, and
(D² u + κ a, D a + σ κ D u) = (p, g). -/
theorem onto {ν : K} (Z : Z0 F ν) (k : ℕ) (p g : A) (hy : ((F.SY - ν • 1) ^ k) (p, g) = 0)
    (hL : F.C.Lin p g) (hg : F.ev g = 0) :
    ∃ u a : A, ((F.S.toLinearMap - ν • 1) ^ k) u = 0 ∧ F.C.ds u = F.C.D (F.C.D u) ∧ F.C.AEq u a ∧
      (((F.ε * F.ℓ) • F.S.toLinearMap - ν • 1) ^ k) a = 0 ∧ F.ev (F.C.D a + F.C.σ * F.C.κ * F.C.D u) = 0 ∧
      F.C.D (F.C.D u) + F.C.κ * a = p ∧ F.C.D a + F.C.σ * F.C.κ * F.C.D u = g := by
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
