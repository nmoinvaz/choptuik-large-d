import DSS

/-!
#1135: 16 mutated statements under the proof scripts of the true ones in `DSS/Route3HeadKernel.lean` (the convolutions,
the de-mixing, ψ and the sums; FORMAL.md row 21). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zx.lean      -- exit 1, with 23 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135zv.py`, which copies each true theorem and changes only its statement.
-/

namespace DSS.Route3.HeadK

open DSS.Route3.Ball

section Sound

open Complex Finset DSS.Route3Split DSS.Route3Interior

open DSS.Route3Cancel (Inputs)

/-- false in place of true: false everywhere. -/
theorem wrong_adm_iff (nu : ℕ) (sh : ℤ) (p q r : Fin 3) :
    (Mh nu sh).adm nu p q r ↔ admB nu sh p q r = false := by
  have hg : ∀ s, (Mh nu sh).g s = ideg s := fun s => by fin_cases s <;> rfl
  have ho : ∀ n, (Mh nu sh).ok n = decide (n = 1) := fun n => rfl
  simp only [Inputs.adm, lam_cast, hg, ho, admB, Bool.and_eq_true, decide_eq_true_eq]
  constructor
  · rintro ⟨h1, h2⟩
    exact ⟨h1, by exact_mod_cast h2⟩
  · rintro ⟨h1, h2⟩
    exact ⟨h1, by exact_mod_cast h2⟩

/-- false in place of true: false everywhere. -/
theorem wrong_f2_iff (nu : ℕ) (sh : ℤ) (p q r : Fin 3) :
    ((Mh nu sh).ok ((Mh nu sh).g p + (Mh nu sh).g q + (Mh nu sh).g r) = true
      ∧ (Mh nu sh).lam p + (Mh nu sh).lam q = (nu : ℝ) - (Mh nu sh).lam r) ↔ f2B nu sh p q r = false := by
  have hg : ∀ s, (Mh nu sh).g s = ideg s := fun s => by fin_cases s <;> rfl
  have ho : ∀ n, (Mh nu sh).ok n = decide (n = 1) := fun n => rfl
  simp only [lam_cast, hg, ho, f2B, Bool.and_eq_true, decide_eq_true_eq]
  constructor
  · rintro ⟨h1, h2⟩
    exact ⟨h1, by exact_mod_cast h2⟩
  · rintro ⟨h1, h2⟩
    exact ⟨h1, by exact_mod_cast h2⟩

/-- 1 more: false at N = j = 0, G = [], U = [], where Ss = 0 and the ball is zero. -/
theorem wrong_SsB_mem (nu : ℕ) (sh : ℤ) (N : ℕ) (G : Fin 3 → Fin 3 → List Cb) (U : Fin 3 → List Cb)
    (hG : ∀ p q, LMem (fun k => lapG (xm nu sh p) (xm nu sh q) (k + 1)) (G p q) N)
    (hU : ∀ r, LMem (fun l => (2 * (l : ℂ) + 1 + ((Mh nu sh).lam r : ℂ) * (ω : ℂ) * I) * xm nu sh r l) (U r) N)
    (j : ℕ) (hj : j ≤ N) : Cb.mem (1 + Ss (Mh nu sh) ω nu j) (SsB nu sh G U j) := by
  unfold Ss SsB
  refine b3_mem _ _ fun p => b3_mem _ _ fun q => b3_mem _ _ fun r => ite_mem (adm_iff nu sh p q r) fun _ => ?_
  rw [sum_Icc_one]
  refine Cb.mem_congr ?_ (dot_rev_mem _ _ _ _ j ((hG p q).mono hj) ((hU r).mono hj))
  refine sum_congr rfl fun l hl => ?_
  rw [mem_range] at hl
  rw [show j - (l + 1) = j - 1 - l by omega]

/-- 1 more: false at ν = 3, sh = 100, N = 1, j = 0 with the kernel's own lists, where no triple is admissible, so Sd = 0
and the ball is zero. -/
theorem wrong_SdB_mem (nu : ℕ) (sh : ℤ) (N : ℕ) (G : Fin 3 → Fin 3 → List Cb) (X : Fin 3 → List Cb)
    (hG : ∀ p q, LMem (fun k => lapG (xm nu sh p) (xm nu sh q) (k + 1)) (G p q) N)
    (hX : ∀ r, LMem (xm nu sh r) (X r) N) (j : ℕ) (hj : j + 1 ≤ N) :
    Cb.mem (1 + Sd (Mh nu sh) ω nu j) (SdB nu sh G X j) := by
  unfold Sd SdB
  refine b3_mem _ _ fun p => b3_mem _ _ fun q => b3_mem _ _ fun r => ite_mem (adm_iff nu sh p q r) fun _ => ?_
  rw [sum_Icc_one]
  refine Cb.mem_congr ?_ (dot_rev_mem _ _ _ _ (j + 1) ((hG p q).mono hj) ((hX r).mono hj))
  refine sum_congr rfl fun l hl => ?_
  rw [mem_range] at hl
  rw [show j + 1 - (l + 1) = j + 1 - 1 - l by omega]

/-- N + 2 entries: false at N = 0, D3L has N + 1. -/
theorem wrong_D3L_mem (nu : ℕ) (sh : ℤ) (N : ℕ) (Ssl Sdl : List Cb)
    (hS : ∀ j < N, Cb.mem (Ss (Mh nu sh) ω nu j) (g Ssl j))
    (hD : ∀ j < N, Cb.mem (Sd (Mh nu sh) ω nu j) (g Sdl j)) :
    LMem (d3 (Mh nu sh) ω nu) (D3L nu Ssl Sdl N) (N + 2) := by
  refine ⟨by rw [D3L, orbit_length], fun k hk => ?_⟩
  have h := orbit_mem (fun j h => ((cjB nu j).mul (((uB nu j).mul h).sub (g Ssl j))).sub (g Sdl j))
    (d3 (Mh nu sh) ω nu) N 0 Cb.zero Cb.mem_zero
    (fun i y _ hi hy => Cb.mem_congr (by rw [d3]; push_cast; ring)
      (Cb.mem_sub (Cb.mem_mul (cjB_mem nu i) (Cb.mem_sub (Cb.mem_mul (uB_mem nu i) hy) (hS i (by omega))))
        (hD i (by omega)))) k (by omega)
  rw [zero_add] at h
  exact h

/-- 1 more: false at ν = 3, sh = 100, r = 0, where no pair with one of p, q equal to 2 has λ_p + λ_q = 2, so F2 = 0 and
the ball is zero. -/
theorem wrong_F2B_mem (nu : ℕ) (sh : ℤ) (r : Fin 3) : Cb.mem (1 + (Mh nu sh).F2 nu r) (F2B nu sh r) := by
  unfold Inputs.F2 F2B
  refine b3_mem _ _ fun p => b3_mem _ _ fun q => ite_mem (f2_iff nu sh p q r) fun _ => ?_
  exact Cb.mem_congr (by push_cast; ring) (Cb.mem_divNat 4 (Cb.mem_mul (d_mem nu sh p) (d_mem nu sh q)))

/-- 1 more: false at sh = 0, r = 2, F = F2B, where λ_r = ν, so E = 0 and the ball is zero. -/
theorem wrong_EB_mem (nu : ℕ) (sh : ℤ) (r : Fin 3) (F : Cb) (hF : Cb.mem ((Mh nu sh).F2 nu r) F) :
    Cb.mem (1 + E (Mh nu sh) ω nu r) (EB nu sh F r) := by
  unfold E EB
  rw [lam_cast]
  by_cases hk : (nu : ℤ) - ilab nu sh r = 0
  · have hk' : (nu : ℝ) - ((ilab nu sh r : ℤ) : ℝ) = 0 := by exact_mod_cast hk
    rw [ite_eq_left hk', ite_eq_left hk]
    exact Cb.mem_zero
  · have hk' : ¬ ((nu : ℝ) - ((ilab nu sh r : ℤ) : ℝ) = 0) := by exact_mod_cast hk
    rw [ite_eq_right hk', ite_eq_right hk]
    refine Cb.mem_congr ?_ (Cb.mem_div (Cb.mem_neg hF) (Cb.mem_mulI (Cb.mem_smul _ mem_Wb)))
    push_cast
    ring

/-- N + 2 entries: false at N = 0 with the kernel's own lists, RL has N + 1. -/
theorem wrong_RL_mem (nu : ℕ) (sh : ℤ) (N : ℕ) (D Tn : List Cb) (X : Fin 3 → List Cb) (Ev : Fin 3 → Cb)
    (hD : LMem (d3 (Mh nu sh) ω nu) D (N + 1)) (hT : LMem (T ω nu) Tn (N + 1))
    (hX : ∀ r, LMem (xm nu sh r) (X r) (N + 1)) (hE : ∀ r, Cb.mem (E (Mh nu sh) ω nu r) (Ev r)) :
    LMem (R (Mh nu sh) ω nu) (RL D Tn X Ev N) (N + 2) := by
  refine ⟨by simp [RL], fun j hj => ?_⟩
  rw [RL, g_map_range _ hj]
  refine Cb.mem_congr ?_ (Cb.mem_div (Cb.mem_add (hD.2 j hj)
    (b3_mem _ _ fun r => Cb.mem_mul (hE r) ((hX r).2 j hj))) (hT.2 j hj))
  rw [R, add_div, sum_div]

/-- 1 more: false at ν = 3, sh = 100, F = F2B, where no λ_r is ν, so ψ's term is 0 and the ball is zero. -/
theorem wrong_dpsiB_mem (nu : ℕ) (sh : ℤ) (F : Fin 3 → Cb) (hF : ∀ r, Cb.mem ((Mh nu sh).F2 nu r) (F r)) (j : ℕ) :
    Cb.mem (1 + dpsi (Mh nu sh) ω nu j) (dpsiB nu sh F j) := by
  have ha : Cb.mem (((j : ℂ) + alpha ω nu)⁻¹) ((Cb.ofInt 2 0).div (uB nu j)) := by
    refine Cb.mem_congr ?_ (Cb.mem_div (Cb.mem_ofInt_real 2) (uB_mem nu j))
    rw [alpha, show (j : ℂ) + (1 + ((nu : ℝ) : ℂ) * (ω : ℂ) * I) / 2
      = (2 * j + 1 + ((nu : ℝ) : ℂ) * (ω : ℂ) * I) / 2 by ring, inv_div]
    push_cast
    rfl
  have hb : Cb.mem (((j : ℂ) + beta ω nu)⁻¹) ((Cb.ofInt 2 0).div (vB nu j)) := by
    refine Cb.mem_congr ?_ (Cb.mem_div (Cb.mem_ofInt_real 2) (vB_mem nu j))
    rw [beta, show (j : ℂ) + (2 + ((nu : ℝ) : ℂ) * (ω : ℂ) * I) / 2
      = (2 * j + 2 + ((nu : ℝ) : ℂ) * (ω : ℂ) * I) / 2 by ring, inv_div]
    push_cast
    rfl
  unfold dpsi dpsiB
  refine b3_mem _ _ fun r => ite_mem ?_ fun _ => Cb.mem_congr (by push_cast; ring)
    (Cb.mem_mul (Cb.mem_divNat 2 (hF r)) (Cb.mem_mul (d_mem nu sh r) (Cb.mem_add ha hb)))
  rw [lam_cast]
  exact_mod_cast Iff.rfl

/-- N + 2 entries: false at N = 0 with the kernel's own lists, Rl has N + 1. -/
theorem wrong_Rl_mem (nu : ℕ) (sh : ℤ) (N : ℕ) (X U : Fin 3 → List Cb) (G : Fin 3 → Fin 3 → List Cb)
    (Tn : List Cb) (Ev : Fin 3 → Cb) (hX : ∀ r, LMem (xm nu sh r) (X r) (N + 1))
    (hU : ∀ r, LMem (fun l => (2 * (l : ℂ) + 1 + ((Mh nu sh).lam r : ℂ) * (ω : ℂ) * I) * xm nu sh r l) (U r)
      (N + 1))
    (hG : ∀ p q, LMem (fun k => lapG (xm nu sh p) (xm nu sh q) (k + 1)) (G p q) N)
    (hT : LMem (T ω nu) Tn (N + 1)) (hE : ∀ r, Cb.mem (E (Mh nu sh) ω nu r) (Ev r)) :
    LMem (R (Mh nu sh) ω nu) (Rl nu sh N X U G Tn Ev) (N + 2) := by
  unfold Rl
  refine RL_mem nu sh N _ Tn X Ev (D3L_mem nu sh N ((List.range N).map (SsB nu sh G U))
    ((List.range N).map (SdB nu sh G X)) (fun j hj => ?_) (fun j hj => ?_)) hT hX hE
  · rw [g_map_range _ hj]
    exact SsB_mem nu sh N G U hG (fun r => (hU r).mono (by omega)) j hj.le
  · rw [g_map_range _ hj]
    exact SdB_mem nu sh N G X hG (fun r => (hX r).mono (by omega)) j hj

/-- 2ν terms in place of max(2ν, 10): false at ν = 0, nf = fun _ => (1, true), 10 against 0. -/
theorem wrong_headAcc_eq (nf : Cb → ℕ × Bool) (nu : ℕ) (sh : ℤ) :
    headAcc nf nu sh = nsum (fun j => nf (headTerm nu sh j)) (2 * nu) := rfl

/-- 2ΔR in place of ΔR: false at ν = 3, sh = −2, j = 0, where |ΔR_0| is in [0.0857721, 0.0857722] and the ball's radius
is below 10⁻²¹ (the dump of `check_head_arb.py`). -/
theorem wrong_headTerm_mem (nu : ℕ) (sh : ℤ) (j : ℕ) (hj : j < max (2 * nu) 10) :
    Cb.mem (2 * dR (Mh nu sh) ω nu j) (headTerm nu sh j) := by
  simp only [headTerm, v3_eq]
  generalize max (2 * nu) 10 = N at hj ⊢
  have hX : ∀ r, LMem (xm nu sh r) (XL (ilab nu sh r) (damp r) N) (N + 1) := fun r =>
    (XL_mem (ilab nu sh r) (damp r) _ (d_mem nu sh r) N).congr fun k => by simp only [xm, Xf, lam_cast]
  have hT : LMem (T ω nu) (XL nu (Cb.ofInt 1 0) N) (N + 1) :=
    (XL_mem nu (Cb.ofInt 1 0) 1 (by simpa using Cb.mem_ofInt_real 1) N).congr fun k => by simp
  have hU : ∀ r, LMem (fun l => (2 * (l : ℂ) + 1 + ((Mh nu sh).lam r : ℂ) * (ω : ℂ) * I) * xm nu sh r l)
      (UL (ilab nu sh r) (XL (ilab nu sh r) (damp r) N) N) (N + 1) := fun r =>
    (UL_mem _ _ _ N (hX r)).congr fun l => by rw [lam_cast]
  have hG : ∀ p q, LMem (fun k => lapG (xm nu sh p) (xm nu sh q) (k + 1))
      (GLp (XL (ilab nu sh p) (damp p) N) (XL (ilab nu sh q) (damp q) N) N) N := fun p q =>
    GLp_mem _ _ _ _ N ((hX p).mono (by omega)) ((hX q).mono (by omega))
  have hF : ∀ r, Cb.mem ((Mh nu sh).F2 nu r) (F2B nu sh r) := F2B_mem nu sh
  have hE : ∀ r, Cb.mem (E (Mh nu sh) ω nu r) (EB nu sh (F2B nu sh r) r) := fun r => EB_mem nu sh r _ (hF r)
  have hR := Rl_mem nu sh N _ _ _ _ _ hX hU hG hT hE
  exact Cb.mem_add (Cb.mem_sub (hR.2 (j + 1) (by omega)) (hR.2 j (by omega))) (dpsiB_mem nu sh _ hF j)

/-- P more: false at ν = 3, sh = −2, where `chk_minus_3` gives (headSum 3 (−2)).1 ≤ 0.011013 L³ P < P. -/
theorem wrong_headSum_sound (nu : ℕ) (sh : ℤ) (h : (headSum nu sh).2 = true) :
    Hmu sh nu * P + P ≤ (headSum nu sh).1 := by
  rw [headSum, headAcc_eq] at h ⊢
  exact nsum_sound _ _ _ (fun j hj hb => normUp_sound (headTerm_mem nu sh j hj) hb) h

/-- P more: false at ν = 3, sh = −2, where the flag is set (`control_head_tenth`) and H ≤ 0.011013 L³ < 1
(`chk_minus_3`). -/
theorem wrong_headLo_sound (nu : ℕ) (sh : ℤ) (h : (headLo nu sh).2 = true) :
    ((headLo nu sh).1 : ℝ) + P ≤ Hmu sh nu * P := by
  rw [headLo, headAcc_eq] at h ⊢
  exact nsum_lo _ _ _ (fun j hj hb => normDown_sound (headTerm_mem nu sh j hj) hb) h

/-- half the bound: false at ν = 3, sh = −2, num/den = 11013/10⁶, where chk holds (`chk_minus_3`) and 0.0055065 L³ <
1/10 < H (`control_head_tenth`). -/
theorem wrong_chk_sound (nu : ℕ) (sh : ℤ) (num den : ℕ) (hden : 0 < den) (h : chk nu sh num den = true) :
    Hmu sh nu ≤ (num : ℝ) / den / 2 * (Lexp : ℝ) ^ nu := by
  simp only [chk, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨h2, hle⟩ := h
  have hs := headSum_sound nu sh h2
  set S := Hmu sh nu
  set h1 := (headSum nu sh).1
  have hle' : (h1 : ℝ) * den * (100000000000000 : ℝ) ^ nu ≤ num * (208756851758619 : ℝ) ^ nu * P := by
    exact_mod_cast hle
  have hP := P_posR
  have hd : (0 : ℝ) < den := by exact_mod_cast hden
  have hL : ((Lexp : ℚ) : ℝ) = (208756851758619 : ℝ) / 100000000000000 := by norm_num [Lexp]
  rw [hL, div_pow, show (num : ℝ) / den * ((208756851758619 : ℝ) ^ nu / (100000000000000 : ℝ) ^ nu)
    = num * (208756851758619 : ℝ) ^ nu / (den * (100000000000000 : ℝ) ^ nu) by field_simp,
    le_div_iff₀ (by positivity)]
  have h3 : S * (den * (100000000000000 : ℝ) ^ nu) * P ≤ num * (208756851758619 : ℝ) ^ nu * P :=
    calc S * (den * (100000000000000 : ℝ) ^ nu) * P = (S * P) * (den * (100000000000000 : ℝ) ^ nu) := by ring
      _ ≤ h1 * (den * (100000000000000 : ℝ) ^ nu) := mul_le_mul_of_nonneg_right hs (by positivity)
      _ = h1 * den * (100000000000000 : ℝ) ^ nu := by ring
      _ ≤ num * (208756851758619 : ℝ) ^ nu * P := hle'
  exact le_of_mul_le_mul_right h3 hP

/-- twice the bound: false at ν = 3, sh = −2, num/den = 1/10, where above holds (`control_head_tenth`) and H ≤ 0.011013
L³ < 1/5 (`chk_minus_3`). -/
theorem wrong_above_sound (nu : ℕ) (sh : ℤ) (num den : ℕ) (hden : 0 < den) (h : above nu sh num den = true) :
    (num : ℝ) / den * 2 < Hmu sh nu := by
  simp only [above, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨h2, hlt⟩ := h
  have hs := headLo_sound nu sh h2
  have hlt' : (num : ℝ) * P < ((headLo nu sh).1 : ℝ) * den := by exact_mod_cast hlt
  have hd : (0 : ℝ) < den := by exact_mod_cast hden
  have h3 : (num : ℝ) * P < (Hmu sh nu * den) * P :=
    calc (num : ℝ) * P < ((headLo nu sh).1 : ℝ) * den := hlt'
      _ ≤ (Hmu sh nu * P) * den := mul_le_mul_of_nonneg_right hs hd.le
      _ = (Hmu sh nu * den) * P := by ring
  rw [div_lt_iff₀ hd]
  exact lt_of_mul_lt_mul_right h3 P_posR.le

end Sound

end DSS.Route3.HeadK
