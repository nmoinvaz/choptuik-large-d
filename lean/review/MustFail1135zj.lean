import DSS

/-!
#1135: 31 mutated statements under the proof scripts of the true ones in `DSS/Route3Sup.lean` (component 0 of route 3's
hC, §10.2's sup for the family ν of μ = ν, FORMAL.md row 21; the controls are not copied). This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail1135zj.lean      -- exit 1, with 35 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zj.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.Route3Sup

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

noncomputable section

/-- 13 × 13 boxes in place of 25 × 25: false, a box of that grid fails `Fam.ok` (check_c.py, part 4). -/
theorem wrong_famNu_cover : famNu.cover 12 (38221 / 10000) (38222 / 10000) = true := by decide +kernel

/-- the upper corner in place of the lower: false at the box [0, 1]³ and the monomial s at s = 0, where hiM = 1
(check_c.py, part 4). -/
theorem wrong_loM_le {B : Box} {s u w : ℝ} (h : B.mem s u w) (m : Mono) :
    (B.hiM m : ℝ) ≤ s ^ m.2.1 * u ^ m.2.2.1 * w ^ m.2.2.2 := by
  obtain ⟨hs0, hs, -, hu0, hu, -, hw0, hw, -⟩ := h
  simp only [Box.loM, Rat.cast_mul, Rat.cast_pow]
  exact mul_le_mul (mul_le_mul (pow_le_pow_left₀ hs0 hs _) (pow_le_pow_left₀ hu0 hu _) (pow_nonneg hu0 _)
    (pow_nonneg (hs0.trans hs) _)) (pow_le_pow_left₀ hw0 hw _) (pow_nonneg hw0 _)
    (mul_nonneg (pow_nonneg (hs0.trans hs) _) (pow_nonneg (hu0.trans hu) _))

/-- the lower corner in place of the upper: false at the box [0, 1]³ and the monomial s at s = 1, where loM = 0
(check_c.py, part 4). -/
theorem wrong_le_hiM {B : Box} {s u w : ℝ} (h : B.mem s u w) (m : Mono) :
    s ^ m.2.1 * u ^ m.2.2.1 * w ^ m.2.2.2 ≤ (B.loM m : ℝ) := by
  obtain ⟨hs0, hs, hs1, hu0, hu, hu1, hw0, hw, hw1⟩ := h
  have hs' := hs0.trans hs
  have hu' := hu0.trans hu
  have hw' := hw0.trans hw
  simp only [Box.hiM, Rat.cast_mul, Rat.cast_pow]
  exact mul_le_mul (mul_le_mul (pow_le_pow_left₀ hs' hs1 _) (pow_le_pow_left₀ hu' hu1 _) (pow_nonneg hu' _)
    (pow_nonneg (hs'.trans hs1) _)) (pow_le_pow_left₀ hw' hw1 _) (pow_nonneg hw' _)
    (mul_nonneg (pow_nonneg (hs'.trans hs1) _) (pow_nonneg (hu'.trans hu1) _))

/-- loB in place of hiB: false at the box [0, 1]³ and the monomial s at s = 1, where loB = 0 (check_c.py, part 4). -/
theorem wrong_ev_le_hiB {B : Box} {s u w : ℝ} (h : B.mem s u w) (P : List Mono) : ev s u w P ≤ (loB B P : ℝ) := by
  induction P with
  | nil => simp [ev, hiB]
  | cons m P ih =>
    have hl := loM_le h m
    have hh := le_hiM h m
    simp only [ev, hiB]
    split_ifs with hc
    · have hc' : (0 : ℝ) ≤ m.1 := by exact_mod_cast hc
      rw [Rat.cast_add, Rat.cast_mul, Rat.cast_intCast]
      linarith [mul_le_mul_of_nonneg_left hh hc']
    · have hc' : (m.1 : ℝ) ≤ 0 := by exact_mod_cast (not_le.mp hc).le
      rw [Rat.cast_add, Rat.cast_mul, Rat.cast_intCast]
      linarith [mul_le_mul_of_nonpos_left hl hc']

/-- hiB in place of loB: false at the box [0, 1]³ and the monomial s at s = 0, where hiB = 1 (check_c.py, part 4). -/
theorem wrong_loB_le_ev {B : Box} {s u w : ℝ} (h : B.mem s u w) (P : List Mono) : (hiB B P : ℝ) ≤ ev s u w P := by
  induction P with
  | nil => simp [ev, loB]
  | cons m P ih =>
    have hl := loM_le h m
    have hh := le_hiM h m
    simp only [ev, loB]
    split_ifs with hc
    · have hc' : (0 : ℝ) ≤ m.1 := by exact_mod_cast hc
      rw [Rat.cast_add, Rat.cast_mul, Rat.cast_intCast]
      linarith [mul_le_mul_of_nonneg_left hl hc']
    · have hc' : (m.1 : ℝ) ≤ 0 := by exact_mod_cast (not_le.mp hc).le
      rw [Rat.cast_add, Rat.cast_mul, Rat.cast_intCast]
      linarith [mul_le_mul_of_nonpos_left hh hc']

/-- sqLo in place of sqB: false at lo = −1, hi = x = 1, where sqLo = 0 (check_c.py, part 4). -/
theorem wrong_sq_le_sqB {x : ℝ} {lo hi : ℚ} (h1 : (lo : ℝ) ≤ x) (h2 : x ≤ hi) : x ^ 2 ≤ (sqLo lo hi : ℝ) := by
  rw [sqB, Rat.cast_max, Rat.cast_pow, Rat.cast_pow]
  rcases le_total 0 x with hx | hx
  · exact le_max_of_le_right (pow_le_pow_left₀ hx h2 2)
  · exact le_max_of_le_left (by nlinarith [mul_nonneg (sub_nonneg.mpr h1) (by linarith : (0 : ℝ) ≤ -x - lo)])

/-- sqB in place of sqLo: false at lo = −1, hi = 1, x = 0, where sqB = 1 (check_c.py, part 4). -/
theorem wrong_sqLo_le_sq {x : ℝ} {lo hi : ℚ} (h1 : (lo : ℝ) ≤ x) (h2 : x ≤ hi) : (sqB lo hi : ℝ) ≤ x ^ 2 := by
  unfold sqLo
  split_ifs with ha hb
  · have ha' : (0 : ℝ) ≤ lo := by exact_mod_cast ha
    rw [Rat.cast_pow]
    exact pow_le_pow_left₀ ha' h1 2
  · have hb' : (hi : ℝ) ≤ 0 := by exact_mod_cast hb
    rw [Rat.cast_pow]
    nlinarith [mul_nonneg (sub_nonneg.mpr h2) (by linarith : (0 : ℝ) ≤ -hi - x)]
  · rw [Rat.cast_zero]
    positivity

/-- hiP in place of loP: false at the box [0, 1]³ and the monomial s as the one factor, at s = 0, where hiP = 1
(check_c.py, part 4). -/
theorem wrong_loP_le_evP {B : Box} {s u w : ℝ} (h : B.mem s u w) (Fs : List (List Mono)) (hp : posP B Fs = true) :
    0 ≤ (loP B Fs : ℝ) ∧ (hiP B Fs : ℝ) ≤ evP s u w Fs := by
  induction Fs with
  | nil => simp [loP, evP]
  | cons F Fs ih =>
    simp only [posP, Bool.and_eq_true, decide_eq_true_eq] at hp
    obtain ⟨ih0, ih1⟩ := ih hp.2
    have h0 : (0 : ℝ) ≤ loB B F := by exact_mod_cast hp.1
    have h1 := loB_le_ev h F
    simp only [loP, evP, Rat.cast_mul]
    exact ⟨mul_nonneg h0 ih0, mul_le_mul h1 ih1 ih0 (h0.trans h1)⟩

/-- loP in place of hiP: false at the box [0, 1]³ and the monomial s as the one factor, at s = 1, where loP = 0
(check_c.py, part 4). -/
theorem wrong_evP_le_hiP {B : Box} {s u w : ℝ} (h : B.mem s u w) (Fs : List (List Mono)) (hp : posP B Fs = true) :
    0 ≤ evP s u w Fs ∧ evP s u w Fs ≤ (loP B Fs : ℝ) := by
  induction Fs with
  | nil => simp [hiP, evP]
  | cons F Fs ih =>
    simp only [posP, Bool.and_eq_true, decide_eq_true_eq] at hp
    obtain ⟨ih0, ih1⟩ := ih hp.2
    have h0 : (0 : ℝ) ≤ ev s u w F := le_trans (by exact_mod_cast hp.1) (loB_le_ev h F)
    have h1 := ev_le_hiB h F
    simp only [hiP, evP, Rat.cast_mul]
    exact ⟨mul_nonneg h0 ih0, mul_le_mul h1 ih1 ih0 (h0.trans h1)⟩

/-- < in place of ≤: false for the family with no terms and K = 0, where both sides are 0 (check_c.py, part 4). -/
theorem wrong_Fam.ok_sound (f : Fam) {B : Box} {s u w : ℝ} (h : B.mem s u w) (hok : f.ok B = true) :
    ev s u w f.nR ^ 2 + ev s u w f.nI ^ 2 < (f.K : ℝ) * evP s u w f.Fs := by
  simp only [Fam.ok, Bool.and_eq_true, decide_eq_true_eq] at hok
  obtain ⟨⟨hK, hpos⟩, hle⟩ := hok
  obtain ⟨-, hP⟩ := loP_le_evP h f.Fs hpos
  have hR := sq_le_sqB (loB_le_ev h f.nR) (ev_le_hiB h f.nR)
  have hI := sq_le_sqB (loB_le_ev h f.nI) (ev_le_hiB h f.nI)
  have hle' : ((sqB (loB B f.nR) (hiB B f.nR) + sqB (loB B f.nI) (hiB B f.nI) : ℚ) : ℝ)
      ≤ ((f.K * loP B f.Fs : ℚ) : ℝ) := by exact_mod_cast hle
  rw [Rat.cast_add, Rat.cast_mul] at hle'
  have hK' : (0 : ℝ) ≤ f.K := by exact_mod_cast hK
  linarith [mul_le_mul_of_nonneg_left hP hK']

/-- K∏F + 1 in place of K∏F: false for n_R = 1, n_I = 0, no factors, K = 0, where 1 < 1 is claimed (check_c.py, part 4).
-/
theorem wrong_Fam.bad_sound (f : Fam) {B : Box} {s u w : ℝ} (h : B.mem s u w) (hb : f.bad B = true) :
    (f.K : ℝ) * evP s u w f.Fs + 1 < ev s u w f.nR ^ 2 + ev s u w f.nI ^ 2 := by
  simp only [Fam.bad, Bool.and_eq_true, decide_eq_true_eq] at hb
  obtain ⟨⟨hK, hpos⟩, hlt⟩ := hb
  obtain ⟨-, hP⟩ := evP_le_hiP h f.Fs hpos
  have hR := sqLo_le_sq (loB_le_ev h f.nR) (ev_le_hiB h f.nR)
  have hI := sqLo_le_sq (loB_le_ev h f.nI) (ev_le_hiB h f.nI)
  have hlt' : ((f.K * hiP B f.Fs : ℚ) : ℝ)
      < ((sqLo (loB B f.nR) (hiB B f.nR) + sqLo (loB B f.nI) (hiB B f.nI) : ℚ) : ℝ) := by exact_mod_cast hlt
  rw [Rat.cast_add, Rat.cast_mul] at hlt'
  have hK' : (0 : ℝ) ≤ f.K := by exact_mod_cast hK
  linarith [mul_le_mul_of_nonneg_left hP hK']

/-- s ≤ 1 in place of s ≤ 1/3: false for n_R = s, K = 4/9, no factors, n = 1, w0 = w1 = 0, where the cover passes and s
= 1 gives 1 ≤ 4/9 (check_c.py, part 4). -/
theorem wrong_Fam.cover_sound (f : Fam) {n : ℕ} (hn : 0 < n) {w0 w1 : ℚ} (hw0 : 0 ≤ w0) (hc : f.cover n w0 w1 = true)
    {s u w : ℝ} (hs0 : 0 ≤ s) (hs1 : s ≤ 1) (hu0 : 0 ≤ u) (hu1 : u ≤ 1 / 2) (hw : (w0 : ℝ) ≤ w)
    (hw' : w ≤ w1) :
    ev s u w f.nR ^ 2 + ev s u w f.nI ^ 2 ≤ (f.K : ℝ) * evP s u w f.Fs := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have ha0 : 0 ≤ 3 * (n : ℝ) * s := by positivity
  have hc0 : 0 ≤ 2 * (n : ℝ) * u := by positivity
  have ha : ⌊3 * (n : ℝ) * s⌋₊ < n + 1 := by
    rw [Nat.floor_lt ha0]
    push_cast
    nlinarith
  have hc' : ⌊2 * (n : ℝ) * u⌋₊ < n + 1 := by
    rw [Nat.floor_lt hc0]
    push_cast
    nlinarith
  simp only [Fam.cover, List.all_eq_true, List.mem_range] at hc
  refine f.ok_sound ?_ (hc _ ha _ hc')
  have e1 := Nat.floor_le ha0
  have e2 := Nat.lt_floor_add_one (3 * (n : ℝ) * s)
  have e3 := Nat.floor_le hc0
  have e4 := Nat.lt_floor_add_one (2 * (n : ℝ) * u)
  simp only [Box.mem, grid]
  push_cast
  refine ⟨by positivity, ?_, ?_, by positivity, ?_, ?_, by exact_mod_cast hw0, hw, hw'⟩
  · rw [div_le_iff₀ (by positivity)]
    linarith
  · rw [le_div_iff₀ (by positivity)]
    linarith
  · rw [div_le_iff₀ (by positivity)]
    linarith
  · rw [le_div_iff₀ (by positivity)]
    linarith

/-- 1 in place of 1/2: false, F2 = 1/2 at ν = 3, p = 1 (check_c.py, part 4). -/
theorem wrong_F2_zero (nu : ℝ) (p : ℂ) : (M3 nu p).F2 nu 2 = 1 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  norm_num

/-- F2 = 1 in place of 1/2 in the single term: false at w = ω, ν = 3, p = 1, J = 10 (check_c.py, part 4). -/
theorem wrong_Cg_zero_nu (w nu : ℝ) (p J : ℂ) :
    Cg (M3 nu p) w nu id 2 J = near w nu 1 (-1) nu (-I) I p J + near w nu (-1) 1 nu I (-I) p J
      + far w nu (-I) p I J + far w nu I p (-I) J + far w nu p (-I) I J + far w nu p I (-I) J
      + single w nu nu 1 1 1 p J := by
  have hF := F2_zero nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_zero, hF]
  simp [M3, lab, amp]
  ring

/-- w²/4 in place of w²/2: false at w = 1, where the sum is 1/2 (check_c.py, part 4). -/
theorem wrong_T1_sum (w : ℝ) : T1 w (-1) + T1 w 1 = 1 - (w : ℂ) ^ 2 / 4 := by
  simp only [T1, al, be]
  push_cast
  linear_combination ((w : ℂ) ^ 2 / 2) * I_sq

/-- α and β swapped: false at w = ω, ν = 3, p = 1, j = 10 (check_c.py, part 4). -/
theorem wrong_Cg_ab (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) :
    Cg (M3 nu p) w nu id 2 (j : ℂ) * (((j : ℂ) + al w nu) * ((j : ℂ) + be w nu) * ((j : ℂ) + (al w nu - 1))
      * ((j : ℂ) + (be w nu - 1)) * ((j : ℂ) + (be w nu - 2))) = Pab j (be w nu) (al w nu) I w p := by
  obtain ⟨e0, e1, e2, e3, e4, e5, e6, e7, e8⟩ := facts w nu nu hj
  have k1 : 2 * (j : ℂ) - 1 + I * nu * w = 2 * ((j : ℂ) + (al w nu - 1)) := by simp only [al]; ring
  have k2 : 2 * (j : ℂ) + 2 + I * nu * w = 2 * ((j : ℂ) + be w nu) := by simp only [be]; ring
  have k3 : 2 * (j : ℂ) - 3 + I * nu * w = 2 * ((j : ℂ) + (al w nu - 2)) := by simp only [al]; ring
  have hT := T1_sum w
  have hT' : T1 w 1 + T1 w (-1) = 1 - (w : ℂ) ^ 2 / 2 := by rw [add_comm]; exact hT
  rw [Cg_zero_nu]
  simp only [near, far, single, r0, r1, r2, Route3Cancel.cj, sub_self, ↓reduceIte, A_sub1, A_sub2]
  simp only [A, k1, k2, k3, hT, hT', Pab]
  clear k1 k2 k3 hT hT'
  generalize al w nu = a at e3 e5 e7 ⊢
  generalize be w nu = b at e4 e6 e8 ⊢
  generalize I = i
  field_simp
  ring

/-- 32 in place of 64: false at J = 3, ν = 1, w = 0, p = 1, where the right side is not 0 (check_c.py, part 4). -/
theorem wrong_Pab_red (J nu w p : ℂ) :
    32 * nu ^ 2 * Pab J ((1 + I * nu * w) / 2) ((2 + I * nu * w) / 2) I w p
      = p * (PRg J nu w + I * PIg J nu w) := by
  simp only [Pab, PRg, PIg]
  linear_combination (
      32 * J ^ 4 * nu ^ 2 * p + 48 * J ^ 3 * nu ^ 3 * w * I * p - 8 * J ^ 3 * nu ^ 2 * w ^ 2 * p
      + 32 * J ^ 3 * nu ^ 2 * p + 24 * J ^ 2 * nu ^ 4 * w ^ 2 * I ^ 2 * p + 24 * J ^ 2 * nu ^ 4 * w ^ 2 * p
      - 4 * J ^ 2 * nu ^ 3 * w ^ 3 * I * p + 48 * J ^ 2 * nu ^ 3 * w * I * p - 80 * J ^ 2 * nu ^ 2 * p
      + 4 * J * nu ^ 5 * w ^ 3 * I ^ 3 * p + 12 * J * nu ^ 5 * w ^ 3 * I * p + 28 * J * nu ^ 4 * w ^ 2 * I ^ 2 * p
      - 46 * J * nu ^ 4 * w ^ 2 * p - 76 * J * nu ^ 3 * w * I * p + 8 * J * nu ^ 2 * w ^ 2 * p + 16 * J * nu ^ 2 * p
      + 2 * nu ^ 6 * w ^ 4 * I ^ 2 * p - 2 * nu ^ 6 * w ^ 4 * p + 6 * nu ^ 5 * w ^ 3 * I ^ 3 * p
      - 9 * nu ^ 5 * w ^ 3 * I * p - 18 * nu ^ 4 * w ^ 2 * I ^ 2 * p + 13 * nu ^ 4 * w ^ 2 * p
      + 12 * nu ^ 3 * w * I * p) * I_sq

/-- P_R − iP_I in place of P_R + iP_I: false at w = ω, ν = 3, p = 1, j = 10 (check_c.py, part 4). -/
theorem wrong_Cg_mul (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) :
    Cg (M3 nu p) w nu id 2 (j : ℂ) * Qc w nu j = p * (PRg (j : ℂ) nu w - I * PIg (j : ℂ) nu w) := by
  rw [Qc, mul_left_comm, Cg_ab w nu p hj]
  exact Pab_red j nu w p

/-- P_I in place of P_R on the right: false at j = 3, ν = 1, w = 0, where P_R = −984 and P_I = 0 (check_c.py, part 4).
-/
theorem wrong_PRg_cast (j nu w : ℝ) : PRg (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIg j nu w : ℝ) : ℂ) := by
  simp only [PRg]
  push_cast
  ring

/-- P_R in place of P_I on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 and P_R = −984 (check_c.py, part 4).
-/
theorem wrong_PIg_cast (j nu w : ℝ) : PIg (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRg j nu w : ℝ) : ℂ) := by
  simp only [PIg]
  push_cast
  ring

/-- ν² in place of ν⁴: false at w = 0, ν = 2, j = 3, where ∏F ≠ 0 (check_c.py, part 4). -/
theorem wrong_sq_norm_Qc (w nu j : ℝ) :
    ‖Qc w nu (j : ℂ)‖ ^ 2 = 4 * nu ^ 2 * (((2 * j + 1) ^ 2 + (nu * w) ^ 2) * ((2 * j + 2) ^ 2 + (nu * w) ^ 2)
      * ((2 * j - 1) ^ 2 + (nu * w) ^ 2) * ((2 * j) ^ 2 + (nu * w) ^ 2) * ((2 * j - 2) ^ 2 + (nu * w) ^ 2)) := by
  have e : Qc w nu j = ((2 * nu ^ 2 : ℝ) : ℂ) * ((((2 * j + 1 : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I)
      * (((2 * j + 2 : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I) * (((2 * j - 1 : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I)
      * (((2 * j : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I) * (((2 * j - 2 : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I)) := by
    simp only [Qc, al, be]
    push_cast
    ring
  rw [e, norm_mul, norm_mul, norm_mul, norm_mul, norm_mul, mul_pow, mul_pow, mul_pow, mul_pow, mul_pow,
    Complex.norm_real, Real.norm_eq_abs, sq_abs]
  simp only [Complex.sq_norm, normSq_add_mul_I]
  ring

/-- ν² in place of ν³: false at ν = 2, j = 3, w = 0, where P_R ≠ 0 (check_c.py, part 4). -/
theorem wrong_PR_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRg j nu w = j ^ 3 * nu ^ 2 * ev (1 / nu) (nu / j) w famNu.nR := by
  simp only [famNu, ev, PRg]
  push_cast
  field_simp
  ring

/-- ν² in place of ν³: false at ν = 2, j = 3, w = 1, where P_I = −1872 (check_c.py, part 4). -/
theorem wrong_PI_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIg j nu w = j ^ 3 * nu ^ 2 * ev (1 / nu) (nu / j) w famNu.nI := by
  simp only [famNu, ev, PIg]
  push_cast
  field_simp
  ring

/-- j⁹ in place of j¹⁰: false at ν = 1, j = 3, w = 0, where ∏F ≠ 0 (check_c.py, part 4). -/
theorem wrong_prod_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    ((2 * j + 1) ^ 2 + (nu * w) ^ 2) * ((2 * j + 2) ^ 2 + (nu * w) ^ 2) * ((2 * j - 1) ^ 2 + (nu * w) ^ 2)
      * ((2 * j) ^ 2 + (nu * w) ^ 2) * ((2 * j - 2) ^ 2 + (nu * w) ^ 2)
      = j ^ 9 * evP (1 / nu) (nu / j) w famNu.Fs := by
  simp only [famNu, evP, ev]
  push_cast
  field_simp
  ring

/-- j > 0 in place of j > 2: false at ν = j = 1, w = 0, where F₋₂ = (2 − 2su)² + u²w² = 0 (check_c.py, part 4). -/
theorem wrong_evP_pos (nu j w : ℝ) (hnu : 0 < nu) (hj : 0 < j) : 0 < evP (1 / nu) (nu / j) w famNu.Fs := by
  have h := prod_scale nu j w hnu.ne' (by linarith)
  have hj1 : (0 : ℝ) < 2 * j - 2 := by linarith
  have hp : 0 < ((2 * j + 1) ^ 2 + (nu * w) ^ 2) * ((2 * j + 2) ^ 2 + (nu * w) ^ 2)
      * ((2 * j - 1) ^ 2 + (nu * w) ^ 2) * ((2 * j) ^ 2 + (nu * w) ^ 2) * ((2 * j - 2) ^ 2 + (nu * w) ^ 2) := by
    have : (0 : ℝ) < 2 * j - 1 := by linarith
    positivity
  rw [h] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- j³ in place of j⁴: false at w = ω, ν = 3, j = 10, p = 1 (check_c.py, part 4). -/
theorem wrong_norm_C_sq (nu j w p : ℝ) (hnu : 0 < nu) (hj : 2 < j) :
    ‖Cg (M3 nu p) w nu id 2 (j : ℂ)‖ ^ 2 * (4 * j ^ 3 * evP (1 / nu) (nu / j) w famNu.Fs)
      = p ^ 2 * nu ^ 2 * (ev (1 / nu) (nu / j) w famNu.nR ^ 2 + ev (1 / nu) (nu / j) w famNu.nI ^ 2) := by
  have hj0 : (0 : ℝ) < j := by linarith
  have hQ := Cg_mul w nu p hj
  rw [PRg_cast, PIg_cast] at hQ
  have hN : ‖Cg (M3 nu p) w nu id 2 (j : ℂ)‖ ^ 2 * ‖Qc w nu j‖ ^ 2 = p ^ 2 * (PRg j nu w ^ 2 + PIg j nu w ^ 2) := by
    rw [← mul_pow, ← norm_mul, hQ, norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs, mul_comm I,
      Complex.sq_norm, normSq_add_mul_I]
  rw [sq_norm_Qc, prod_scale nu j w hnu.ne' hj0.ne', PR_scale nu j w hnu.ne' hj0.ne',
    PI_scale nu j w hnu.ne' hj0.ne'] at hN
  have hk : nu ^ 4 * j ^ 6 ≠ 0 := by positivity
  apply mul_left_cancel₀ hk
  linear_combination hN

/-- 3.8222 in place of 3.8221: false, ω = 3.82213589362 (check_c.py, part 4). -/
theorem wrong_ω_ge : (38222 / 10000 : ℝ) ≤ ω := by
  unfold ω
  rw [le_div_iff₀ (by norm_num)]
  nlinarith [Real.pi_gt_d6]

/-- 3.8221 in place of 3.8222: false, ω = 3.82213589362 (check_c.py, part 4). -/
theorem wrong_ω_le : ω ≤ (38221 / 10000 : ℝ) := by
  unfold ω
  rw [div_le_iff₀ (by norm_num)]
  nlinarith [Real.pi_lt_d6]

/-- 1 in place of 1.1028: false at ν = 3, j = 10⁴, p = 1, where j²‖C‖/ν = 1.006100732 (check_c.py, part 4). -/
theorem wrong_C_zero_nu_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 (nu : ℝ) p) ω nu id 2 j‖ ≤ 1 * |p| * nu / (j : ℝ) ^ 2 := by
  have hnu' : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hjn' : 2 * (nu : ℝ) ≤ j := by exact_mod_cast hjn
  have hj : (2 : ℝ) < j := by linarith
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : (0 : ℝ) < nu := by linarith
  rw [show ((j : ℕ) : ℂ) = (((j : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast j).symm]
  have hE := evP_pos nu j ω hn0 hj
  have hsq := norm_C_sq nu j ω p hn0 hj
  have hcov := famNu.cover_sound (n := 24) (by norm_num) (by norm_num) famNu_cover (s := 1 / (nu : ℝ))
    (u := (nu : ℝ) / j) (w := ω) (by positivity) (by rw [div_le_iff₀ hn0]; linarith) (by positivity)
    (by rw [div_le_iff₀ hj0]; linarith) (by push_cast; exact ω_ge) (by push_cast; exact ω_le)
  have hK : ((famNu.K : ℚ) : ℝ) = 4 * (11028 / 10000) ^ 2 := by
    simp only [famNu]
    push_cast
    ring
  rw [hK] at hcov
  rw [← sq_le_sq₀ (norm_nonneg _) (by positivity)]
  have hpos : 0 < 4 * (j : ℝ) ^ 4 * evP (1 / (nu : ℝ)) ((nu : ℝ) / j) ω famNu.Fs := by positivity
  refine le_of_mul_le_mul_right ?_ hpos
  rw [hsq]
  calc p ^ 2 * (nu : ℝ) ^ 2 * (ev (1 / (nu : ℝ)) ((nu : ℝ) / j) ω famNu.nR ^ 2
        + ev (1 / (nu : ℝ)) ((nu : ℝ) / j) ω famNu.nI ^ 2)
      ≤ p ^ 2 * (nu : ℝ) ^ 2 * (4 * (11028 / 10000) ^ 2 * evP (1 / (nu : ℝ)) ((nu : ℝ) / j) ω famNu.Fs) := by
        gcongr
    _ = (11028 / 10000 * |p| * nu / (j : ℝ) ^ 2) ^ 2
          * (4 * (j : ℝ) ^ 4 * evP (1 / (nu : ℝ)) ((nu : ℝ) / j) ω famNu.Fs) := by
        have hj4 : (j : ℝ) ^ 4 ≠ 0 := by positivity
        have e : (11028 / 10000 * |p| * (nu : ℝ) / (j : ℝ) ^ 2) ^ 2
            = (11028 / 10000) ^ 2 * |p| ^ 2 * (nu : ℝ) ^ 2 / (j : ℝ) ^ 4 := by ring
        rw [e, sq_abs, div_mul_eq_mul_div, eq_div_iff hj4]
        ring

/-- 1 in place of 1.1028: false at ν = 3, j = 10⁴, p = 1, where j²‖C‖/ν = 1.006100732 (check_c.py, part 4). -/
theorem wrong_hC_zero (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖![Cg (M3 (nu : ℝ) p) ω nu id 2 j, Cg (M3 (nu : ℝ) p) ω nu id 1 j, Cg (M3 (nu : ℝ) p) ω nu id 0 j] 0‖
      ≤ ![1, 10454 / 10000, 95300 / 100000] 0 * |p| * (nu : ℝ) ^ ![1, 2, 2] 0 / (j : ℝ) ^ 2 := by
  simpa using C_zero_nu_le nu j p hnu hjn

/-- S = 1.1028 in place of S = 1: false, `Fam.bad` fails on the box at s = 1/3, u = 3/10⁴ (check_c.py, part 4). -/
theorem wrong_boxCtl_bad : famNu.bad boxCtl = true := by decide +kernel

end

end DSS.Route3Sup
