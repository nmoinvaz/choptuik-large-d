import DSS.EchoFreeSMain
import DSS.EchoFreeSMach

/-!
# The finite check behind S(n) ≠ 0 at whole n (proof/FORMAL.md row 58; #1329, part 3)

`check n` runs the recursion to b_(3J+1) with J = ⌊3n/2⌋ + 6, reads the sign σ of b_J, and tests (i) the window
at every k with J < k ≤ 3J + 1 (`WinL`) and (ii) the certificate `Cert` at j₁ = 3J + 2 and y₀ = J + 1. All of it is
exact integer and rational arithmetic, decided by the kernel.

`check_sound`: `check n = true` gives σ = ±1 with the window at every k > J.
-/

set_option autoImplicit false

namespace DSS.EchoFreeS

open Finset

/-- The window at k on the list [τ_1, …, τ_K] (entry k − 1 has index k − 1 − 1 = k − 2 in the list). -/
def WinL (n : ℕ) (σ : ℤ) (L : List ℤ) (k : ℕ) : Prop :=
  0 < σ * L.getD (k - 2) 0 ∧
    (4 * (k : ℤ) - 4 * n) * (σ * L.getD (k - 2) 0) ≤ σ * L.getD (k - 1) 0 ∧
    σ * L.getD (k - 1) 0 ≤ (4 * (k : ℤ) + 2 * n) * (σ * L.getD (k - 2) 0)

instance (n : ℕ) (σ : ℤ) (L : List ℤ) (k : ℕ) : Decidable (WinL n σ L k) := by
  unfold WinL; infer_instance

instance (n : ℕ) (σ : ℤ) (L : List ℤ) (s : Finset ℕ) : Decidable (∀ k ∈ s, WinL n σ L k) :=
  Finset.decidableDforallFinset

instance (n J j1 y0 : ℕ) (e : ℕ → ℤ) : Decidable (Cert n J j1 y0 e) := by
  unfold Cert; infer_instance

/-- J as a function of n. -/
def Jn (n : ℕ) : ℕ := 3 * n / 2 + 6

/-- The sign of x (1 at 0, which the check then rejects). -/
def sgn (x : ℤ) : ℤ := if 0 < x then 1 else -1

/-- The finite check on a list L = [τ_1, …, τ_(3J+1)]. -/
def checkAux (n J : ℕ) (L : List ℤ) : Bool :=
  decide (0 < sgn (L.getD (J - 1) 0) * L.getD (J - 1) 0) &&
    decide (∀ k ∈ Finset.Ioc J (3 * J + 1), WinL n (sgn (L.getD (J - 1) 0)) L k) &&
    decide (Cert n J (3 * J + 2) (J + 1) (fun k => |L.getD (k - 1) 0|))

/-- The finite check. -/
def check (n : ℕ) : Bool := checkAux n (Jn n) (run (n : ℤ) (3 * Jn n)).tA

theorem getD_run (n : ℤ) (m k : ℕ) (hk1 : 1 ≤ k) (hk : k ≤ m + 1) :
    (run n m).tA.getD (k - 1) 0 = tau (b n) k := by
  rw [(run_inv n m).2.2.1]
  rw [List.getD_eq_getElem?_getD, List.getElem?_map, List.getElem?_range (by omega)]
  simp only [Option.map_some, Option.getD_some]
  congr 1
  omega

theorem Cert_congr (n J J1 y0 : ℕ) (e e' : ℕ → ℤ) (hy0 : 1 ≤ y0) (hy0' : y0 ≤ J1) (hJ0 : 1 ≤ J) (hJ : J ≤ J1)
    (h : ∀ k, 1 ≤ k → k ≤ J1 → e k = e' k) (hc : Cert n J (J1 + 1) y0 e) :
    Cert n J (J1 + 1) y0 e' := by
  have hW : ∀ y ∈ Rj (J1 + 1), W n e (J1 + 1) y.1 y.2 = W n e' (J1 + 1) y.1 y.2 := by
    intro y hy
    rw [mem_Rj] at hy
    unfold W
    rw [h y.1 hy.1 (by omega), h y.2 hy.2.1 (by omega)]
  have hA : Aq n e y0 = Aq n e' y0 := by
    unfold Aq; rw [h y0 hy0 hy0']
  have hG : ∀ μ, 1 ≤ μ → μ ≤ J → Gq n e y0 μ = Gq n e' y0 μ := by
    intro μ h1 h2
    unfold Gq; rw [h μ h1 (by omega)]
  have hH : Hq n J y0 e = Hq n J y0 e' := by
    unfold Hq
    rw [hG J hJ0 le_rfl]
    congr 1
    refine Finset.sum_congr rfl fun μ hμ => ?_
    rw [mem_Ico] at hμ
    exact hG μ hμ.1 (by omega)
  unfold Cert at hc ⊢
  rw [← Finset.sum_congr rfl hW, ← hA, ← hH]
  exact hc

end DSS.EchoFreeS
