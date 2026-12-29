import DSS.ModeShiftBgFix
import DSS.ModeShiftBgM

/-!
# The finite-e background from its data at s = 0 (#1329, piece 6)

On formal series in X = s e^{−2τ} the three relations of the background (the wave equation for φ, the metric
equation for E = c_s/c, and the commutator, [∂_s, D] = −E D, which with D = a (∂_τ − 2 X ∂_X) reads ∂_s a = −E a) give
the coefficient n of φ, a and E from lower ones, once φ₀(τ) and a₀(τ) are fixed:

* wave, coefficient n: (1 + e + 2 e n) e² (n + 1) φ_{n+1} = (D²φ − 2 e s E ∂_sφ)_n,
* commutator, coefficient n: e² (n + 1) a_{n+1} = −(E a)_n,
* metric, coefficient n: (1 + 2 e₁ (n + 1)) E_n = (h S + 2 e₁ s E (h S − E))_n, S = κ² + 2 e s ζ².

`Phi` collects the three; it raises the agreement of series by one, so it has one fixed point (`ModeShiftBgFix`).
The momentum constraint is not imposed: it follows (`theta_mom`) from the three relations, since the defect M obeys
s ∂_s M = β M with β = −(1 + e)/(2e) + O(s), and the diagonal 1 + e + 2 e n of this regular singular equation is the
one of the wave equation. Only φ₀, a₀ are free. The conditions are e ≠ 0 (e₁ ≠ 0), 1 + e + 2 e n ≠ 0 and
1 + 2 e₁ (n + 1) ≠ 0 for every n.
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

/-- The right side of the metric equation: h S + 2 e₁ s E (h S − E) with S = κ² + 2 e s ζ². -/
def mR {A : Type*} [CommRing A] (e h e1 s κ ζ E : A) : A :=
  h * (κ * κ + (2 * e) * (s * (ζ * ζ))) + (2 * e1) * (s * (E * (h * (κ * κ + (2 * e) * (s * (ζ * ζ))) - E)))

/-- 1 / (e² (n + 1) (1 + e + 2 e n)). -/
def fφ (B : Base K R) (e0 : K) (n : ℕ) : R := w B n * algebraMap K R ((1 + e0 + 2 * e0 * n)⁻¹)

/-- 1 / (1 + 2 e₁ (n + 1)). -/
def fE (e10 : K) (n : ℕ) : R := algebraMap K R ((1 + 2 * e10 * (n + 1))⁻¹)

def φnew (B : Base K R) (e0 : K) (φ0 : R) (φ a E : R⟦X⟧) : R⟦X⟧ :=
  C φ0 + sh (fφ B e0) (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ)))

def anew (B : Base K R) (a0 : R) (a E : R⟦X⟧) : R⟦X⟧ := C a0 + sh (w B) (0 - E * a)

def Enew (B : Base K R) (e0 h0 e10 : K) (φ a E : R⟦X⟧) : R⟦X⟧ :=
  sc (fE e10) (mR (algebraMap K R⟦X⟧ e0) (algebraMap K R⟦X⟧ h0) (algebraMap K R⟦X⟧ e10) (sEl B)
    (a * Tz B φ) (ds B φ) E)

def Phi (B : Base K R) (e0 h0 e10 : K) (φ0 a0 : R) (p : R⟦X⟧ × R⟦X⟧ × R⟦X⟧) : R⟦X⟧ × R⟦X⟧ × R⟦X⟧ :=
  (φnew B e0 φ0 p.1 p.2.1 p.2.2, anew B a0 p.2.1 p.2.2,
    Enew B e0 h0 e10 (φnew B e0 φ0 p.1 p.2.1 p.2.2) (anew B a0 p.2.1 p.2.2) p.2.2)

theorem phi_contr (B : Base K R) (e0 h0 e10 : K) (φ0 a0 : R) (n : ℕ) (p q : R⟦X⟧ × R⟦X⟧ × R⟦X⟧)
    (h : Cg3 n p q) : Cg3 (n + 1) (Phi B e0 h0 e10 φ0 a0 p) (Phi B e0 h0 e10 φ0 a0 q) := by
  obtain ⟨hφ, ha, hE⟩ := h
  have rfl' : ∀ {m} (x : R⟦X⟧), Cg m x x := fun x => by simp [Cg]
  have hφ' : Cg (n + 1) (φnew B e0 φ0 p.1 p.2.1 p.2.2) (φnew B e0 φ0 q.1 q.2.1 q.2.2) := by
    unfold φnew
    refine cg_add (rfl' _) (cg_sh _ (cg_sub (cg_mul ha (cg_Tz B (cg_mul ha (cg_Tz B hφ)))) (cg_mul (rfl' _) ?_)))
    rcases n with _ | m
    · simp [Cg]
    · exact cg_sEl B (cg_mul ((pow_dvd_pow _ (Nat.le_succ m)).trans hE) (cg_ds B hφ))
  have ha' : Cg (n + 1) (anew B a0 p.2.1 p.2.2) (anew B a0 q.2.1 q.2.2) := by
    unfold anew
    exact cg_add (rfl' _) (cg_sh _ (cg_sub (rfl' _) (cg_mul hE ha)))
  refine ⟨hφ', ha', ?_⟩
  unfold Phi Enew
  refine cg_sc _ ?_
  have hκ : Cg (n + 1) (anew B a0 p.2.1 p.2.2 * Tz B (φnew B e0 φ0 p.1 p.2.1 p.2.2))
      (anew B a0 q.2.1 q.2.2 * Tz B (φnew B e0 φ0 q.1 q.2.1 q.2.2)) := cg_mul ha' (cg_Tz B hφ')
  have hζ := cg_ds B hφ'
  have hS : Cg (n + 1) (anew B a0 p.2.1 p.2.2 * Tz B (φnew B e0 φ0 p.1 p.2.1 p.2.2) *
        (anew B a0 p.2.1 p.2.2 * Tz B (φnew B e0 φ0 p.1 p.2.1 p.2.2)) +
        (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (ds B (φnew B e0 φ0 p.1 p.2.1 p.2.2) * ds B (φnew B e0 φ0 p.1 p.2.1 p.2.2))))
      (anew B a0 q.2.1 q.2.2 * Tz B (φnew B e0 φ0 q.1 q.2.1 q.2.2) *
        (anew B a0 q.2.1 q.2.2 * Tz B (φnew B e0 φ0 q.1 q.2.1 q.2.2)) +
        (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (ds B (φnew B e0 φ0 q.1 q.2.1 q.2.2) * ds B (φnew B e0 φ0 q.1 q.2.1 q.2.2)))) :=
    cg_add (cg_mul hκ hκ) (cg_mul (rfl' _) (cg_sEl B (cg_mul hζ hζ)))
  have hSn : Cg n _ _ := (pow_dvd_pow (X : R⟦X⟧) (Nat.le_succ n)).trans hS
  unfold mR
  exact cg_add (cg_mul (rfl' _) hS)
    (cg_mul (rfl' _) (cg_sEl B (cg_mul hE (cg_sub (cg_mul (rfl' _) hSn) hE))))

theorem coeff_sEl_ds (B : Base K R) (x : R⟦X⟧) (n : ℕ) : coeff n (sEl B * ds B x) = coeff n x * n := by
  rcases n with _ | m
  · rw [coeff_zero_sEl_mul]; simp
  · rw [coeff_sEl_mul_succ, coeff_ds]
    simp only [Nat.cast_add, Nat.cast_one]
    linear_combination (coeff (m + 1) x * ((m : R) + 1)) * einv_sq B

/-- The five relations. -/
def Eqs (B : Base K R) (e0 h0 e10 : K) (φ0 a0 : R) (φ a E : R⟦X⟧) : Prop :=
  coeff 0 φ = φ0 ∧ coeff 0 a = a0 ∧
  a * Tz B (a * Tz B φ) = (1 + algebraMap K R⟦X⟧ e0) * ds B φ + 2 * algebraMap K R⟦X⟧ e0 * sEl B * ds B (ds B φ) +
    2 * algebraMap K R⟦X⟧ e0 * sEl B * E * ds B φ ∧
  ds B a = -(E * a) ∧
  E + 2 * algebraMap K R⟦X⟧ e10 * (E + sEl B * ds B E) =
    mR (algebraMap K R⟦X⟧ e0) (algebraMap K R⟦X⟧ h0) (algebraMap K R⟦X⟧ e10) (sEl B) (a * Tz B φ) (ds B φ) E

theorem phi_fix_iff (B : Base K R) (e0 h0 e10 : K) (φ0 a0 : R) (hd1 : ∀ n : ℕ, 1 + e0 + 2 * e0 * n ≠ 0)
    (hd2 : ∀ n : ℕ, 1 + 2 * e10 * (n + 1) ≠ 0) (p : R⟦X⟧ × R⟦X⟧ × R⟦X⟧) :
    Phi B e0 h0 e10 φ0 a0 p = p ↔ Eqs B e0 h0 e10 φ0 a0 p.1 p.2.1 p.2.2 := by
  obtain ⟨φ, a, E⟩ := p
  have w1 : ∀ n : ℕ, w B n * (B.e * B.e * ((n : R) + 1)) = 1 := w_mul B
  have w2 : ∀ n : ℕ, algebraMap K R ((1 + e0 + 2 * e0 * n)⁻¹) * algebraMap K R (1 + e0 + 2 * e0 * n) = 1 := fun n => by
    rw [← map_mul, inv_mul_cancel₀ (hd1 n), map_one]
  have w3 : ∀ n : ℕ, algebraMap K R ((1 + 2 * e10 * (n + 1))⁻¹) * algebraMap K R (1 + 2 * e10 * (n + 1)) = 1 :=
    fun n => by rw [← map_mul, inv_mul_cancel₀ (hd2 n), map_one]
  have cφ : ∀ n, coeff (n + 1) (φnew B e0 φ0 φ a E) = fφ B e0 n *
      coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))) := fun n => by
    simp [φnew, sh, sc, coeff_succ_X_mul, coeff_C]
  have cA : ∀ n, coeff (n + 1) (anew B a0 a E) = w B n * (0 - coeff n (E * a)) := fun n => by
    simp [anew, sh, sc, coeff_succ_X_mul, coeff_C]
  have cE : ∀ n, coeff n (Enew B e0 h0 e10 φ a E) = fE e10 n * coeff n (mR (algebraMap K R⟦X⟧ e0)
      (algebraMap K R⟦X⟧ h0) (algebraMap K R⟦X⟧ e10) (sEl B) (a * Tz B φ) (ds B φ) E) := fun n => by
    simp [Enew, sc]
  have lE : ∀ n, coeff n (E + 2 * algebraMap K R⟦X⟧ e10 * (E + sEl B * ds B E)) =
      algebraMap K R (1 + 2 * e10 * (n + 1)) * coeff n E := fun n => by
    have h2 : (2 : R⟦X⟧) * algebraMap K R⟦X⟧ e10 = algebraMap K R⟦X⟧ (2 * e10) := by rw [map_mul, map_ofNat]
    rw [h2, map_add, coeff_alg_mul, map_add, coeff_sEl_ds]
    simp only [Algebra.smul_def, map_add, map_mul, map_one, map_natCast, map_ofNat]
    ring
  have key : (1 + algebraMap K R⟦X⟧ e0) * ds B φ + 2 * algebraMap K R⟦X⟧ e0 * sEl B * ds B (ds B φ) +
      2 * algebraMap K R⟦X⟧ e0 * sEl B * E * ds B φ =
      ds B φ + algebraMap K R⟦X⟧ e0 * ds B φ + algebraMap K R⟦X⟧ (2 * e0) * (sEl B * ds B (ds B φ)) +
      algebraMap K R⟦X⟧ (2 * e0) * (sEl B * (E * ds B φ)) := by
    rw [map_mul, map_ofNat]; ring
  have h2e : (2 : R⟦X⟧) * algebraMap K R⟦X⟧ e0 = algebraMap K R⟦X⟧ (2 * e0) := by rw [map_mul, map_ofNat]
  have hcomb : ∀ n, coeff n (a * Tz B (a * Tz B φ)) - coeff n ((1 + algebraMap K R⟦X⟧ e0) * ds B φ +
      2 * algebraMap K R⟦X⟧ e0 * sEl B * ds B (ds B φ) + 2 * algebraMap K R⟦X⟧ e0 * sEl B * E * ds B φ) =
      coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))) -
        algebraMap K R (1 + e0 + 2 * e0 * n) * coeff n (ds B φ) := fun n => by
    rw [key, h2e]
    simp only [map_add, map_sub, coeff_alg_mul, coeff_sEl_ds]
    simp only [Algebra.smul_def, map_add, map_mul, map_one, map_natCast, map_ofNat]
    ring
  dsimp only
  constructor
  · intro h
    have h1 := congrArg Prod.fst h
    have h2 := congrArg (fun q => q.2.1) h
    have h3 := congrArg (fun q => q.2.2) h
    simp only [Phi] at h1 h2 h3
    rw [h1, h2] at h3
    have hY : ∀ n, coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))) =
        algebraMap K R (1 + e0 + 2 * e0 * n) * coeff n (ds B φ) := fun n => by
      have H := cφ n
      rw [h1] at H
      unfold fφ at H
      rw [coeff_ds]
      linear_combination (-(algebraMap K R (1 + e0 + 2 * e0 * n) * B.e * B.e * ((n : R) + 1))) * H +
        (-(coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))) *
          (algebraMap K R ((1 + e0 + 2 * e0 * n)⁻¹) * algebraMap K R (1 + e0 + 2 * e0 * n)))) * w1 n +
        (-(coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))))) * w2 n
    refine ⟨?_, ?_, ?_, ?_, ?_⟩
    · have := congrArg (coeff 0) h1
      simpa [φnew, sh] using this.symm
    · have := congrArg (coeff 0) h2
      simpa [anew, sh] using this.symm
    · ext n
      have := hcomb n
      rw [hY n, sub_self] at this
      exact sub_eq_zero.1 this
    · refine ds_of_coeff B fun n => ?_
      have := cA n
      rw [h2] at this
      rw [this]
      simp
    · ext n
      rw [lE n]
      have H := cE n
      rw [h3] at H
      unfold fE at H
      linear_combination (algebraMap K R (1 + 2 * e10 * (n + 1))) * H +
        (coeff n (mR (algebraMap K R⟦X⟧ e0) (algebraMap K R⟦X⟧ h0) (algebraMap K R⟦X⟧ e10) (sEl B)
          (a * Tz B φ) (ds B φ) E)) * w3 n
  · rintro ⟨c0, c1, hw, hA, hM⟩
    have hY : ∀ n, coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))) =
        algebraMap K R (1 + e0 + 2 * e0 * n) * coeff n (ds B φ) := fun n => by
      have := hcomb n
      have h0 : coeff n (a * Tz B (a * Tz B φ)) - coeff n ((1 + algebraMap K R⟦X⟧ e0) * ds B φ +
          2 * algebraMap K R⟦X⟧ e0 * sEl B * ds B (ds B φ) + 2 * algebraMap K R⟦X⟧ e0 * sEl B * E * ds B φ) = 0 := by
        rw [hw]; exact sub_self _
      rw [h0] at this
      exact (sub_eq_zero.1 this.symm)
    have hφ1 : φnew B e0 φ0 φ a E = φ := by
      ext n
      rcases n with _ | m
      · simp [φnew, sh, c0]
      · rw [cφ m, hY m, coeff_succ_of_ds B rfl m]
        unfold fφ
        linear_combination (coeff m (ds B φ) * w B m) * w2 m
    have ha1 : anew B a0 a E = a := by
      ext n
      rcases n with _ | m
      · simp [anew, sh, c1]
      · rw [cA m, coeff_succ_of_ds B hA m]
        simp
    refine Prod.ext hφ1 (Prod.ext ha1 ?_)
    show Enew B e0 h0 e10 (φnew B e0 φ0 φ a E) (anew B a0 a E) E = E
    rw [hφ1, ha1]
    ext n
    rw [cE n]
    have H := congrArg (coeff n) hM
    rw [lE n] at H
    unfold fE
    linear_combination (algebraMap K R ((1 + 2 * e10 * (n + 1))⁻¹)) * (-H) + (coeff n E) * w3 n

end

end DSS.ModeShift.Series
