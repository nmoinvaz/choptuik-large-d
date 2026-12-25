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

/-- Π_{t=1}^{d} ℓ_(j−t) as a recursion on d (so that the kernel shares the partial products). -/
def PIr (n j : ℕ) : ℕ → ℚ
  | 0 => 1
  | d + 1 => PIr n j d * ell n (j - (d + 1))

/-- Π_{k=a}^{a+m−1} ℓ_k as a recursion on m. -/
def PIf (n a : ℕ) : ℕ → ℚ
  | 0 => 1
  | m + 1 => PIf n a m * ell n (a + m)

theorem PIr_eq (n j d : ℕ) (hd : d ≤ j) : PIr n j d = PI n (j - d) j := by
  induction d with
  | zero => simp [PIr, PI_self]
  | succ d ih =>
    have h1 := ih (by omega)
    have h2 : PI n (j - (d + 1)) j = ell n (j - (d + 1)) * PI n (j - (d + 1) + 1) j :=
      PI_bot n _ _ (by omega)
    have h3 : j - (d + 1) + 1 = j - d := by omega
    rw [h3] at h2
    rw [PIr, h1, h2, mul_comm]

theorem PIf_eq (n a m : ℕ) : PIf n a m = PI n a (a + m) := by
  induction m with
  | zero => simp [PIf, PI_self]
  | succ m ih =>
    rw [PIf, ih, ← add_assoc, PI_succ n a (a + m) (by omega)]

/-- The certificate with the products shared (the same numbers as `Cert`; `CertT_imp`). -/
def CertT (n J j1 y0 : ℕ) (e : ℕ → ℤ) : Prop :=
  ∑ y ∈ Rj j1, ((j1 : ℚ) + 1 + y.1 - y.2) * ((e y.1 : ℚ) * e y.2) / PIr n j1 (y.1 + y.2 - 2) +
    12 * ((y0 : ℚ) * e y0 / PIr n (2 * y0) (y0 - 1)) *
      (∑ μ ∈ Ico 1 J, (e μ : ℚ) / PIf n (2 * y0) (μ - 1) + 4 * ((e J : ℚ) / PIf n (2 * y0) (J - 1))) ≤
    3 * (n : ℚ)

theorem CertT_imp (n J j1 y0 : ℕ) (e : ℕ → ℤ) (hy0 : 1 ≤ y0) (hJ : 1 ≤ J) (h : CertT n J j1 y0 e) :
    Cert n J j1 y0 e := by
  unfold CertT at h
  unfold Cert
  have hW : ∀ y ∈ Rj j1, W n e j1 y.1 y.2 =
      ((j1 : ℚ) + 1 + y.1 - y.2) * ((e y.1 : ℚ) * e y.2) / PIr n j1 (y.1 + y.2 - 2) := by
    intro y hy
    rw [mem_Rj] at hy
    unfold W
    rw [PIr_eq n j1 _ (by omega)]
    congr 2
    omega
  have hA : Aq n e y0 = (y0 : ℚ) * e y0 / PIr n (2 * y0) (y0 - 1) := by
    unfold Aq
    rw [PIr_eq n _ _ (by omega)]
    congr 2
    omega
  have hG : ∀ μ, 1 ≤ μ → Gq n e y0 μ = (e μ : ℚ) / PIf n (2 * y0) (μ - 1) := by
    intro μ hμ
    unfold Gq
    rw [PIf_eq]
    congr 2
    omega
  have hH : Hq n J y0 e = ∑ μ ∈ Ico 1 J, (e μ : ℚ) / PIf n (2 * y0) (μ - 1) +
      4 * ((e J : ℚ) / PIf n (2 * y0) (J - 1)) := by
    unfold Hq
    rw [hG J hJ]
    congr 1
    refine Finset.sum_congr rfl fun μ hμ => ?_
    rw [mem_Ico] at hμ
    exact hG μ hμ.1
  rw [Finset.sum_congr rfl hW, hA, hH]
  exact h

instance (n J j1 y0 : ℕ) (e : ℕ → ℤ) : Decidable (CertT n J j1 y0 e) := by
  unfold CertT; infer_instance

/-- J as a function of n. -/
def Jn (n : ℕ) : ℕ := 3 * n / 2 + 6

/-- The sign of x (1 at 0, which the check then rejects). -/
def sgn (x : ℤ) : ℤ := if 0 < x then 1 else -1

/-- The finite check on a list L = [τ_1, …, τ_(3J+1)]. -/
def checkAux (n J : ℕ) (L : List ℤ) : Bool :=
  decide (0 < sgn (L.getD (J - 1) 0) * L.getD (J - 1) 0) &&
    decide (∀ k ∈ Finset.Ioc J (3 * J + 1), WinL n (sgn (L.getD (J - 1) 0)) L k) &&
    decide (CertT n J (3 * J + 2) (J + 1) (fun k => |L.getD (k - 1) 0|))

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

theorem sgn_cases (x : ℤ) : sgn x = 1 ∨ sgn x = -1 := by
  unfold sgn; split_ifs <;> simp

/-- `check n = true` gives the window at every k > J = ⌊3n/2⌋ + 6, with σ = ±1. -/
theorem check_sound (n : ℕ) (h : check n = true) :
    ∃ σ : ℤ, (σ = 1 ∨ σ = -1) ∧ ∀ j, Jn n < j → Win n σ j := by
  unfold check checkAux at h
  simp only [Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨h0, hwin⟩, hcert⟩ := h
  set J := Jn n with hJdef
  have hJ : 3 * n + 8 ≤ 2 * J := by simp only [hJdef, Jn]; omega
  have hJ6 : 6 ≤ J := by simp only [hJdef, Jn]; omega
  set L := (run (n : ℤ) (3 * J)).tA with hL
  have hget : ∀ k, 1 ≤ k → k ≤ 3 * J + 1 → L.getD (k - 1) 0 = tau (b (n : ℤ)) k :=
    fun k h1 h2 => getD_run (n : ℤ) (3 * J) k h1 h2
  have hgetb : ∀ k, 2 ≤ k → k ≤ 3 * J + 1 → L.getD (k - 1) 0 = b (n : ℤ) k := fun k h1 h2 => by
    rw [hget k (by omega) h2, tau_of_ne_one _ _ (by omega)]
  refine ⟨sgn (L.getD (J - 1) 0), sgn_cases _, ?_⟩
  have h0' : 0 < sgn (L.getD (J - 1) 0) * b (n : ℤ) J := by
    rw [← hgetb J (by omega) (by omega)]; exact h0
  have hw' : ∀ k, J < k → k ≤ 3 * J + 1 → Win n (sgn (L.getD (J - 1) 0)) k := by
    intro k hk1 hk2
    have := hwin k (Finset.mem_Ioc.2 ⟨hk1, hk2⟩)
    unfold WinL at this
    have e1 : L.getD (k - 2) 0 = b (n : ℤ) (k - 1) := by
      have := hgetb (k - 1) (by omega) (by omega)
      rwa [show k - 1 - 1 = k - 2 by omega] at this
    rw [e1, hgetb k (by omega) hk2] at this
    exact this
  have hc' : Cert n J (3 * J + 1 + 1) (J + 1) (env n (3 * J + 1)) := by
    refine Cert_congr n J (3 * J + 1) (J + 1) (fun k => |L.getD (k - 1) 0|) _ (by omega) (by omega)
      (by omega) (by omega) ?_ (CertT_imp _ _ _ _ _ (by omega) (by omega) hcert)
    intro k hk1 hk2
    rw [hget k hk1 hk2, env_of_le n (3 * J + 1) k hk2]
  exact tail n J (3 * J + 1) (J + 1) _ (sgn_cases _) hJ le_rfl (by omega) (by omega) h0' hw' hc'

end DSS.EchoFreeS
