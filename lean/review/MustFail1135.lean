import DSS

/-!
#1135: 13 mutated statements under the proof scripts of the true ones in `DSS/Proposition1.lean`.
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135.lean      -- exit 1, with 23 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false:
`existsUnique_fix`'s at `Φ u N = u N + 1`; `Jp_xD`'s at x - 1, `Ip_xD_sub`'s at x², `coeff_comp_neg_X`'s at 1; the
rest at the control point of `DSS/Proposition1.lean` (𝕜 = R = ℚ, ∂_θ = id, F = 1, K_k = 0, ω_k = 1, where
B_2 = 2x², G_1 = 1 - x², S_1 = 4x² and D_1 = 4x³), and `sol_harm`'s at F = T in ℚ[T]. The `_control` theorems there prove the mutations of `firstOrders`,
the structure, `sol_sym`, `lemmaB1M` and `sol_harm` false. Made by the scratch script `mkmustfail1135.py`, which
copies each true theorem and changes only its statement (in `eqs_iff_PM` it also renames `EqsPM` to the mutated
`EqsPM'` in the script's `unfold`).
-/

namespace DSS.Proposition1

open Finset Polynomial

noncomputable section

variable {𝕜 R : Type*} [Field 𝕜] [CommRing R] [Algebra 𝕜 R]

/-- The triangular recursion with agreement up to and including N: `Φ u N = u N + 1` has no fixed point. -/
theorem wrong_existsUnique_fix {α : Type*} [Inhabited α] (Φ : (ℕ → α) → ℕ → α)
    (hΦ : ∀ u v N, (∀ m ≤ N, u m = v m) → Φ u N = Φ v N) : ∃! u, Φ u = u := by
  let w : ℕ → ℕ → α := fun k => Nat.rec (fun _ => default) (fun _ v => Φ v) k
  have hw : ∀ k, w (k + 1) = Φ (w k) := fun _ => rfl
  have step : ∀ k, ∀ m < k, w k m = w (k + 1) m := by
    intro k
    induction k with
    | zero => intro m hm; omega
    | succ k ih =>
      intro m hm
      rw [hw k, hw (k + 1)]
      exact hΦ _ _ m fun m' hm' => ih m' (by omega)
  have stab : ∀ k j, k ≤ j → ∀ m < k, w k m = w j m := by
    intro k j hkj
    induction j, hkj using Nat.le_induction with
    | base => intro m _; rfl
    | succ j hkj ih => intro m hm; rw [ih m hm, step j m (by omega)]
  have hu : Φ (fun m => w (m + 1) m) = fun m => w (m + 1) m := by
    funext m
    rw [hΦ _ (w (m + 1)) m fun m' hm' => stab (m' + 1) (m + 1) (by omega) m' (by omega)]
    exact (congrFun (hw (m + 1)).symm m).trans (stab (m + 1) (m + 1 + 1) (by omega) m (by omega)).symm
  refine ⟨_, hu, fun v hv => ?_⟩
  funext N
  induction N using Nat.strong_induction_on with
  | _ N ih =>
    calc v N = Φ v N := (congrFun hv N).symm
      _ = Φ (fun m => w (m + 1) m) N := hΦ _ _ N ih
      _ = w (N + 1) N := congrFun hu N

/-- The inverse of `-x ∂_x` without its sign. -/
theorem wrong_Jp_xD [CharZero 𝕜] (g : R[X]) (h : g.eval 1 = 0) : Jp 𝕜 (xD g) = g := by
  have hA : scP (fun j => -((j : 𝕜)⁻¹)) (-xD g) = g - C (g.coeff 0) := by
    ext j
    simp only [coeff_scP, coeff_neg, coeff_xD, coeff_sub, coeff_C]
    cases j with
    | zero => simp
    | succ n =>
      have hn : ((n + 1 : ℕ) : 𝕜) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.succ_ne_zero n)
      simp only [Nat.succ_ne_zero, ↓reduceIte, sub_zero]
      rw [← Nat.cast_smul_eq_nsmul 𝕜, smul_neg, smul_smul, neg_mul, inv_mul_cancel₀ hn, neg_smul,
        one_smul, neg_neg]
  rw [Jp, hA, eval_sub, h, eval_C]
  simp

/-- The inverse of `x ∂_x - 1` applied to `x ∂_x + 1`. -/
theorem wrong_Ip_xD_sub [CharZero 𝕜] (K : R) (q : R[X]) (h : q.coeff 1 = K) :
    Ip 𝕜 K (xD q + q) = q := by
  ext j
  simp only [Ip, coeff_add, coeff_scP, coeff_sub, coeff_xD, coeff_C_mul_X]
  by_cases hj : j = 1
  · subst hj; simp [h]
  · have hj' : (j : 𝕜) - 1 ≠ 0 := by
      rw [sub_ne_zero, ← Nat.cast_one, Ne, Nat.cast_inj]; exact hj
    simp only [hj, ↓reduceIte, add_zero]
    rw [← Nat.cast_smul_eq_nsmul 𝕜, sub_smul_one_eq, smul_smul, inv_mul_cancel₀ hj', one_smul]

/-- x ↦ -x with the opposite sign. -/
theorem wrong_coeff_comp_neg_X (q : R[X]) (j : ℕ) : (q.comp (-X)).coeff j = (-1) ^ (j + 1) * q.coeff j := by
  induction q using Polynomial.induction_on' with
  | add p q hp hq => rw [add_comp, coeff_add, hp, hq, coeff_add, mul_add]
  | monomial n a =>
    rw [monomial_comp, neg_pow, show C a * ((-1) ^ n * X ^ n) = C (a * (-1) ^ n) * X ^ n by
      simp only [map_mul, map_pow, map_neg, map_one]; ring, coeff_C_mul_X_pow, coeff_monomial]
    split_ifs with h1 h2 h2
    · subst h1; ring
    · exact absurd h1.symm h2
    · exact absurd h2.symm h1
    · ring

namespace Data

variable (A : Data 𝕜 R) {H : ZMod 2 → Submodule 𝕜 R}

local notation "ε" => (PowerSeries.X : PS R)

/-- The solution with `G_1 = 0`. -/
theorem wrong_existsUnique_sol [CharZero 𝕜] (hA : A.Proj) : ∃! Q, A.Sol Q ∧ Q.G 1 = 0 := by
  obtain ⟨u, hu, huniq⟩ := A.existsUnique_Φ
  refine ⟨A.ofU u, A.ofU_sol hA hu, fun Q hQ => ?_⟩
  rw [← A.ofU_toU hQ.1, huniq _ (A.sol_fix hA hQ)]

/-- The `S_k` with even harmonics. -/
theorem wrong_sol_harm [CharZero 𝕜] (hA : A.Proj) (hG : A.Good H) {Q : Seqs R} (hQ : A.Sol Q) (k j : ℕ) :
    (Q.S k).coeff j ∈ H 0 ∧ (Q.D k).coeff j ∈ H 1 ∧ (Q.G k).coeff j ∈ H 0 ∧ (Q.B k).coeff j ∈ H 0 := by
  obtain ⟨u, hu, -⟩ := A.existsUnique_Φ
  obtain rfl := A.sol_eq hA hQ hu
  obtain ⟨cβ, cγ, cσ, cδ⟩ := A.fix_scls hG hu
  refine ⟨?_, ?_, ?_, ?_⟩
  · rcases k with _ | k
    · show (0 : R[X]).coeff j ∈ H 1; rw [coeff_zero]; exact (H 1).zero_mem
    · have := (cσ k j).1; simp only [hσ, PowerSeries.coeff_mk] at this; exact this
  · rcases k with _ | k
    · show (C (2 * A.F) * X).coeff j ∈ H 1
      rw [coeff_C_mul_X]
      split_ifs
      · rw [two_mul]; exact (H 1).add_mem hG.F_mem hG.F_mem
      · exact (H 1).zero_mem
    · have := (cδ k j).1; simp only [hδ, PowerSeries.coeff_mk] at this; exact this
  · rcases k with _ | k
    · show (0 : R[X]).coeff j ∈ H 0; rw [coeff_zero]; exact (H 0).zero_mem
    · have := (cγ k j).1; simp only [hγ, PowerSeries.coeff_mk] at this; exact this
  · rcases k with _ | _ | k
    · show (0 : R[X]).coeff j ∈ H 0; rw [coeff_zero]; exact (H 0).zero_mem
    · show (0 : R[X]).coeff j ∈ H 0; rw [coeff_zero]; exact (H 0).zero_mem
    · have := (cβ k j).1; simp only [hβ, PowerSeries.coeff_mk] at this; exact this

/-- The `S_k` odd in x. -/
theorem wrong_sol_even_S {Q : Seqs R} (hQ : A.Sol Q) (k j : ℕ) (h : (Q.S k).coeff j ≠ 0) : j % 2 = 1 := by
  rcases k with _ | k
  · rw [hQ.1.1, coeff_zero] at h; exact absurd rfl h
  · exact ((hQ.2.2.2 (k + 1) (by omega)).1 j h).1

/-- The `D_k` even in x. -/
theorem wrong_sol_odd_D {Q : Seqs R} (hQ : A.Sol Q) (k j : ℕ) (h : (Q.D k).coeff j ≠ 0) : j % 2 = 0 := by
  rcases k with _ | k
  · rw [hQ.1.2.1, coeff_C_mul_X] at h
    split_ifs at h with h1
    · omega
    · exact absurd rfl h
  · by_cases h1 : j = 1
    · omega
    · refine ((hQ.2.2.2 (k + 1) (by omega)).2.1 j ?_).1
      simpa only [coeff_sub, coeff_C_mul_X, h1, ↓reduceIte, sub_zero] using h

/-- `P_k` even in x. -/
theorem wrong_sol_sym {Q : Seqs R} (hQ : A.Sol Q) (k : ℕ) :
    ((2⁻¹ : 𝕜) • (Q.S k + Q.D k)).comp (-X) = (2⁻¹ : 𝕜) • (Q.S k + Q.D k) := by
  ext j
  rw [smul_comp, coeff_smul, coeff_smul, coeff_comp_neg_X, coeff_add, coeff_sub]
  rcases Nat.mod_two_eq_zero_or_one j with hj | hj
  · have hD : (Q.D k).coeff j = 0 := by
      by_contra h; have := A.sol_odd_D hQ k j h; omega
    rw [hD, (Nat.even_iff.2 hj).neg_one_pow, one_mul, add_zero, sub_zero]
  · have hS : (Q.S k).coeff j = 0 := by
      by_contra h; have := A.sol_even_S hQ k j h; omega
    rw [hS, (Nat.odd_iff.2 hj).neg_one_pow, zero_add, zero_sub, neg_one_mul]

end Data

namespace Data

variable (A : Data 𝕜 R)

local notation "ε" => (PowerSeries.X : PS R)

/-- (P, M) equations without the coupling term of the P equation. -/
def EqsPM' (Q : Seqs R) : Prop :=
  ε * xd Q.cs = (1 - ε) * A.pr (Q.cs * (Q.bs - 1)) ∧
  ε * xd Q.bs = ε ^ 2 * A.pr (Q.bs * A.pr (Q.Pf 𝕜 * Q.Pf 𝕜 + Q.Mf 𝕜 * Q.Mf 𝕜)) -
    (1 - ε) * A.pr (Q.bs * (Q.bs - 1)) ∧
  ε * (xs * xd (Q.Pf 𝕜) - A.pr (Q.cs * xd (Q.Pf 𝕜))) =
    -(ε * (A.Om * xs * A.th (Q.Pf 𝕜))) + (1 - ε) * A.pr (A.pr (Q.cs * (Q.bs - 1)) * Q.Pf 𝕜) -
      ε * A.pr (Q.cs * Q.Pf 𝕜) ∧
  ε * (xs * xd (Q.Mf 𝕜) + A.pr (Q.cs * xd (Q.Mf 𝕜))) =
    -(ε * (A.Om * xs * A.th (Q.Mf 𝕜))) - (1 - ε) * A.pr (A.pr (Q.cs * (Q.bs - 1)) * Q.Mf 𝕜) +
      ε * A.pr (Q.cs * Q.Mf 𝕜) - (2⁻¹ : 𝕜) • A.pr (Q.cs * (Q.Pf 𝕜 + Q.Mf 𝕜))

/-- The (P, M) form without the coupling `[c (P + M)]/2`. -/
theorem wrong_eqs_iff_PM [CharZero 𝕜] (Q : Seqs R) : A.Eqs Q ↔ A.EqsPM' Q := by
  have hP : Q.Pf 𝕜 = (2⁻¹ : 𝕜) • (Q.Ss + Q.Ds) := rfl
  have hM : Q.Mf 𝕜 = (2⁻¹ : 𝕜) • (Q.Ss - Q.Ds) := rfl
  set a : PS R := algebraMap 𝕜 (PS R) 2⁻¹ with ha_def
  have ha : a * 2 = 1 := by
    rw [ha_def, show (2 : PS R) = algebraMap 𝕜 (PS R) 2 from (map_ofNat _ 2).symm, ← map_mul,
      inv_mul_cancel₀ two_ne_zero, map_one]
  unfold Eqs EqsPM'
  rw [Pf_add_Mf, Pf_sq_add_Mf_sq]
  refine and_congr Iff.rfl (and_congr Iff.rfl ?_)
  unfold eqSum eqDiff
  rw [hP, hM]
  simp only [smul_add, smul_sub, xd_smul, xd_add, xd_sub, A.th_smul, A.th_add, A.th_sub, mul_smul_comm,
    A.pr_smul, mul_add, mul_sub, A.pr_add, A.pr_sub]
  simp only [Algebra.smul_def, ← ha_def]
  have key : ∀ x y : PS R, 2 * a * x = 2 * a * y → x = y := fun x y h => by
    rwa [mul_comm 2 a, ha, one_mul, one_mul] at h
  constructor
  · rintro ⟨e3, e4⟩
    exact ⟨by linear_combination -a * e3 - a * e4, by linear_combination -a * e3 + a * e4⟩
  · rintro ⟨e3, e4⟩
    exact ⟨key _ _ (by linear_combination -e3 - e4), key _ _ (by linear_combination -e3 + e4)⟩

/-- Lemma B1(M) without the coupling `[c (P + M)]/2`. -/
theorem wrong_lemmaB1M [CharZero 𝕜] (hA : A.Proj) :
    ∃! Q : Seqs R, A.Ansatz Q ∧ A.Trunc Q ∧ A.Struct Q ∧ A.EqsPM' Q := by
  refine (existsUnique_congr fun Q => ?_).1 (A.existsUnique_sol hA)
  rw [Sol, A.eqs_iff_PM]
  exact ⟨fun ⟨h1, h2, h3, h4⟩ => ⟨h1, h2, h4, h3⟩, fun ⟨h1, h2, h4, h3⟩ => ⟨h1, h2, h3, h4⟩⟩

end Data

local notation "ε" => (PowerSeries.X : PS R)

/-- Proposition 1 with `D_1 - xK_1` starting at `x⁵`. -/
theorem wrong_proposition1 [CharZero 𝕜] (d : R →ₗ[𝕜] R) (F : R) (K : ℕ → R) (ω : ℕ → 𝕜) :
    ∃! Q : Seqs R, (full d F K ω).Ansatz Q ∧ ((full d F K ω).Struct Q ∧ OddFrom 5 (Q.D 1 - C (K 1) * X)) ∧
      ε * xd Q.cs = (1 - ε) * (Q.cs * (Q.bs - 1)) ∧
      ε * xd Q.bs = ε ^ 2 * (Q.bs * ((2⁻¹ : 𝕜) • (Q.Ss * Q.Ss + Q.Ds * Q.Ds))) - (1 - ε) * (Q.bs * (Q.bs - 1)) ∧
      ε * (Q.cs * xd Q.Ds - Q.cs * Q.Ds) =
        ε * (xs * xd Q.Ss + Om ω * xs * cwm d Q.Ss) - (1 - ε) * (Q.cs * (Q.bs - 1) * Q.Ds) ∧
      Q.cs * (1 - ε) * Q.bs * Q.Ss = ε * (xs * xd Q.Ds - Q.cs * xd Q.Ss + Om ω * xs * cwm d Q.Ds) := by
  refine (existsUnique_congr fun Q => ?_).1 ((full d F K ω).existsUnique_sol (full_proj d F K ω))
  have hT : (full d F K ω).Trunc Q := fun k => ⟨mapL_id _, mapL_id _, mapL_id _, mapL_id _⟩
  have e : (1 - ε) * (Q.cs * (Q.bs - 1) * Q.Ss + Q.cs * Q.Ss) = Q.cs * (1 - ε) * Q.bs * Q.Ss := by ring
  simp only [Data.Sol, Data.Eqs, Data.eqC, Data.eqB, Data.eqSum, Data.eqDiff, pr_full, e]
  exact ⟨fun ⟨h1, _, h3, h4⟩ => ⟨h1, h4, h3⟩, fun ⟨h1, h4, h3⟩ => ⟨h1, hT, h3, h4⟩⟩

section firstOrders

variable (d : R →ₗ[𝕜] R) (F : R) (K : ℕ → R) (ω : ℕ → 𝕜)

/-- `B_2 = x²F²`. -/
theorem wrong_firstOrders [CharZero 𝕜] {Q : Seqs R} (hQ : (full d F K ω).Sol Q) :
    Q.B 2 = C (F ^ 2) * X ^ 2 ∧ Q.G 1 = C (F ^ 2) * (1 - X ^ 2) ∧
      Q.S 1 = C (2 * (F + algebraMap 𝕜 R (ω 0) * d F)) * X ^ 2 ∧
      Q.D 1 = C (algebraMap 𝕜 R (ω 0) ^ 2 * d (d F) + 3 * algebraMap 𝕜 R (ω 0) * d F + 2 * F - 2 * F ^ 3) * X ^ 3 +
        C (K 1) * X := by
  obtain ⟨u, hu, -⟩ := (full d F K ω).existsUnique_Φ
  obtain rfl := (full d F K ω).sol_eq (full_proj d F K ω) hQ hu
  have e0 := congrFun hu 0
  simp only [Data.Φ, PowerSeries.coeff_zero_eq_constantCoeff_apply] at e0
  refine ⟨?_, ?_, ?_, ?_⟩
  · show (u 0).1 = _
    rw [← e0, c0_Fβ]
  · show (u 0).2.1 = _
    rw [← e0, Data.Fγ, constantCoeff_cw, c0_argγ]
    have h : C (2 * F ^ 2) * X ^ 2 = -xD (C (F ^ 2) * (1 - X ^ 2)) := by
      rw [mul_sub, mul_one, xD, derivative_sub, derivative_C, derivative_C_mul, derivative_X_pow]
      simp only [map_mul, map_pow, map_ofNat, Nat.cast_ofNat]
      ring
    rw [h, Jp_xD]
    simp
  · show (u 0).2.2.1 = _
    rw [← e0, c0_Fσ]
  · show (u 0).2.2.2 = _
    rw [← e0, Data.Fδ, constantCoeff_cwk, c0_argδ, full_K]
    set q := C (algebraMap 𝕜 R (ω 0) ^ 2 * d (d F) + 3 * algebraMap 𝕜 R (ω 0) * d F + 2 * F - 2 * F ^ 3) *
      X ^ 3 + C (K 1) * X
    have h : C (2 * (algebraMap 𝕜 R (ω 0) ^ 2 * d (d F) + 3 * algebraMap 𝕜 R (ω 0) * d F + 2 * F - 2 * F ^ 3)) *
        X ^ 3 = xD q - q := by
      simp only [q]
      rw [show xD (C (algebraMap 𝕜 R (ω 0) ^ 2 * d (d F) + 3 * algebraMap 𝕜 R (ω 0) * d F + 2 * F - 2 * F ^ 3) *
          X ^ 3 + C (K 1) * X) = xDa (C (algebraMap 𝕜 R (ω 0) ^ 2 * d (d F) + 3 * algebraMap 𝕜 R (ω 0) * d F +
          2 * F - 2 * F ^ 3) * X ^ 3 + C (K 1) * X) from rfl, map_add, xDa_apply, xDa_apply, xD_C_mul_X_pow,
        xD_C_mul_X]
      simp only [map_mul, map_add, map_sub, map_pow, map_ofNat, Nat.cast_ofNat]
      ring
    rw [h, Ip_xD_sub]
    simp only [q, coeff_add, coeff_C_mul_X_pow, coeff_C_mul_X]
    simp

end firstOrders

end

end DSS.Proposition1
