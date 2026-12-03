import DSS

/-!
#1135: 31 mutated statements under the proof scripts of the true ones in `DSS/Route3Ball.lean` (the dyadic balls, their
operations and ω; FORMAL.md row 21). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zv.lean      -- exit 1, with 41 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135zv.py`, which copies each true theorem and changes only its statement.
-/

namespace DSS.Route3.Ball

open Complex

/-- P < 0 in place of 0 < P: false, P = 2^256. -/
theorem wrong_P_pos : P < 0 := pow_pos (by norm_num) _

/-- P < 0 in place of 0 < P: false, P = 2^256. -/
theorem wrong_P_posR : (P : ℝ) < 0 := by exact_mod_cast P_pos

/-- 1/4 in place of 1: false at z = 1, n = 2, where 1/2 − 0 = 1/2. -/
theorem wrong_int_div_near (z : ℤ) (n : ℕ) (hn : 0 < n) : |(z : ℝ) / n - ((z / (n : ℤ) : ℤ) : ℝ)| ≤ 1 / 4 := by
  have hz : (0 : ℤ) < n := by exact_mod_cast hn
  have hr : (0 : ℝ) < n := by exact_mod_cast hn
  have h1 : ((z / (n : ℤ) : ℤ) : ℝ) * n ≤ z := by exact_mod_cast Int.ediv_mul_le z hz.ne'
  have h2 : (z : ℝ) < ((z / (n : ℤ) : ℤ) + 1) * n := by exact_mod_cast Int.lt_ediv_add_one_mul_self z hz
  have h3 : ((z / (n : ℤ) : ℤ) : ℝ) ≤ z / n := (le_div_iff₀ hr).2 h1
  have h4 : (z : ℝ) / n < (z / (n : ℤ) : ℤ) + 1 := (div_lt_iff₀ hr).2 h2
  rw [abs_le]
  constructor <;> linarith

/-- without the + 1: false at a = 1, n = 2, 1/2 against 0. -/
theorem wrong_nat_div_up (a n : ℕ) (hn : 0 < n) : (a : ℝ) / n ≤ ((a / n : ℕ) : ℝ) := by
  have hr : (0 : ℝ) < n := by exact_mod_cast hn
  have h : (a : ℝ) < (a / n : ℕ) * n + n := by exact_mod_cast Nat.lt_div_mul_add (a := a) hn
  rw [div_le_iff₀ hr]
  linarith

namespace Rb

variable {x y : ℝ} {a b : Rb}

/-- x − y in place of x + y: false at x = y = 1, a = b = ⟨P, 0⟩, where a.add b = ⟨2P, 0⟩ does not hold 0. -/
theorem wrong_mem_add (ha : Rb.mem x a) (hb : Rb.mem y b) : Rb.mem (x - y) (a.add b) := by
  unfold Rb.mem add at *
  push_cast
  calc |(x + y) * P - (a.m + b.m)| = |(x * P - a.m) + (y * P - b.m)| := by ring_nf
    _ ≤ |x * P - a.m| + |y * P - b.m| := abs_add_le _ _
    _ ≤ a.r + b.r := add_le_add ha hb

/-- x in place of −x: false at x = 1, a = ⟨P, 0⟩. -/
theorem wrong_mem_neg (ha : Rb.mem x a) : Rb.mem x a.neg := by
  unfold Rb.mem neg at *
  push_cast
  rw [show -x * P - -(a.m : ℝ) = -(x * P - a.m) by ring, abs_neg]
  exact ha

/-- x + y in place of x − y: false at x = y = 1, a = b = ⟨P, 0⟩. -/
theorem wrong_mem_sub (ha : Rb.mem x a) (hb : Rb.mem y b) : Rb.mem (x + y) (a.sub b) := by
  unfold Rb.mem sub at *
  push_cast
  calc |(x - y) * P - (a.m - b.m)| = |(x * P - a.m) - (y * P - b.m)| := by ring_nf
    _ ≤ |x * P - a.m| + |y * P - b.m| := abs_sub _ _
    _ ≤ a.r + b.r := add_le_add ha hb

/-- x in place of kx: false at k = 2, x = 1, a = ⟨P, 0⟩. -/
theorem wrong_mem_smul (k : ℤ) (ha : Rb.mem x a) : Rb.mem x (a.smul k) := by
  unfold Rb.mem smul at *
  push_cast
  rw [show (k : ℝ) * x * P - k * a.m = k * (x * P - a.m) by ring, abs_mul, Nat.cast_natAbs, Int.cast_abs]
  exact mul_le_mul_of_nonneg_left ha (abs_nonneg _)

/-- x + y in place of xy: false at x = y = 1, a = b = ⟨P, 0⟩, where a.mul b is ⟨P, 2⟩. -/
theorem wrong_mem_mul (ha : Rb.mem x a) (hb : Rb.mem y b) : Rb.mem (x + y) (a.mul b) := by
  unfold Rb.mem mul at *
  have hP := P_posR
  have hP0 : (P : ℝ) ≠ 0 := hP.ne'
  set N : ℕ := a.m.natAbs * b.r + b.m.natAbs * a.r + a.r * b.r with hNdef
  set Z : ℤ := a.m * b.m with hZ
  have hN : |x * P * (y * P) - (Z : ℝ)| ≤ (N : ℝ) := by
    have e : x * P * (y * P) - (Z : ℝ)
        = a.m * (y * P - b.m) + b.m * (x * P - a.m) + (x * P - a.m) * (y * P - b.m) := by
      rw [hZ]; push_cast; ring
    rw [e, hNdef]
    push_cast
    simp only [Nat.cast_natAbs, Int.cast_abs]
    refine (abs_add_three _ _ _).trans ?_
    rw [abs_mul, abs_mul, abs_mul]
    have h1 : |(a.m : ℝ)| * |y * P - b.m| ≤ |(a.m : ℝ)| * b.r := mul_le_mul_of_nonneg_left hb (abs_nonneg _)
    have h2 : |(b.m : ℝ)| * |x * P - a.m| ≤ |(b.m : ℝ)| * a.r := mul_le_mul_of_nonneg_left ha (abs_nonneg _)
    have h3 : |x * P - a.m| * |y * P - b.m| ≤ a.r * b.r :=
      mul_le_mul ha hb (abs_nonneg _) (Nat.cast_nonneg _)
    linarith
  have hq := int_div_near Z P P_pos
  have hd := nat_div_up N P P_pos
  have e3 : |x * y * P - (Z : ℝ) / P| ≤ (N : ℝ) / P := by
    rw [show x * y * P - (Z : ℝ) / P = (x * P * (y * P) - Z) / P by field_simp, abs_div, abs_of_pos hP]
    exact div_le_div_of_nonneg_right hN hP.le
  calc |x * y * P - ((Z / (P : ℤ) : ℤ) : ℝ)|
      ≤ |x * y * P - (Z : ℝ) / P| + |(Z : ℝ) / P - ((Z / (P : ℤ) : ℤ) : ℝ)| := abs_sub_le _ _ _
    _ ≤ ((N / P + 2 : ℕ) : ℝ) := by
      rw [Nat.cast_add, Nat.cast_ofNat]
      linarith

/-- xn in place of x/n: false at n = 2, x = 1, a = ⟨P, 0⟩. -/
theorem wrong_mem_divNat (n : ℕ) (ha : Rb.mem x a) : Rb.mem (x * n) (a.divNat n) := by
  unfold divNat
  split_ifs with hn
  · subst hn
    simp [Rb.mem]
  unfold Rb.mem at *
  have hn' : 0 < n := Nat.pos_of_ne_zero hn
  have hr : (0 : ℝ) < n := by exact_mod_cast hn'
  have hq := int_div_near a.m n hn'
  have hd := nat_div_up a.r n hn'
  have e : |x / n * P - (a.m : ℝ) / n| ≤ (a.r : ℝ) / n := by
    rw [show x / n * P - (a.m : ℝ) / n = (x * P - a.m) / n by ring, abs_div, abs_of_pos hr]
    exact div_le_div_of_nonneg_right ha hr.le
  calc |x / n * P - ((a.m / (n : ℤ) : ℤ) : ℝ)|
      ≤ |x / n * P - (a.m : ℝ) / n| + |(a.m : ℝ) / n - ((a.m / (n : ℤ) : ℤ) : ℝ)| := abs_sub_le _ _ _
    _ ≤ ((a.r / n + 2 : ℕ) : ℝ) := by
      push_cast at hd ⊢
      linarith

/-- the centre one unit off: false at every z. -/
theorem wrong_mem_exact (z : ℤ) : Rb.mem z ⟨z * P + 1, 0⟩ := by
  simp [Rb.mem]

/-- without the + 1: false at lo = 0, hi = 1, x = 1/P, the ball ⟨0, 0⟩. -/
theorem wrong_mem_bracket {lo hi : ℕ} (h1 : (lo : ℝ) ≤ x * P) (h2 : x * P ≤ hi) :
    Rb.mem x ⟨((lo + hi) / 2 : ℕ), (hi - lo) / 2⟩ := by
  unfold Rb.mem
  set mid := (lo + hi) / 2 with hmid
  set d := (hi - lo) / 2 with hd
  have hlh : lo ≤ hi := by exact_mod_cast h1.trans h2
  have n1 : hi ≤ mid + d + 1 := by omega
  have n2 : mid ≤ lo + d + 1 := by omega
  have r1 : (hi : ℝ) ≤ mid + d + 1 := by exact_mod_cast n1
  have r2 : (mid : ℝ) ≤ lo + d + 1 := by exact_mod_cast n2
  have n3 : lo ≤ mid := by omega
  have n4 : mid ≤ hi := by omega
  have r3 : (lo : ℝ) ≤ mid := by exact_mod_cast n3
  have r4 : (mid : ℝ) ≤ hi := by exact_mod_cast n4
  push_cast
  rw [abs_le]
  constructor <;> linarith

/-- |m| in place of |m| + r: false at b = ⟨0, 1⟩, x = 1/P. -/
theorem wrong_abs_le_absUp (h : Rb.mem x b) : |x| * P ≤ (b.m.natAbs : ℝ) := by
  unfold Rb.mem at h
  unfold absUp
  push_cast
  rw [Nat.cast_natAbs, Int.cast_abs, ← abs_of_pos P_posR, ← abs_mul]
  have := abs_sub_abs_le_abs_sub (x * P) (b.m : ℝ)
  linarith

/-- one more: false at b = ⟨0, 0⟩, x = 0. -/
theorem wrong_absLo_le_abs (h : Rb.mem x b) : (b.absLo : ℝ) + 1 ≤ |x| * P := by
  unfold Rb.mem at h
  unfold absLo
  push_cast
  rw [show |x| * (P : ℝ) = |x * P| by rw [abs_mul, abs_of_pos P_posR]]
  have := abs_sub_abs_le_abs_sub (b.m : ℝ) (x * P)
  rw [abs_sub_comm] at this
  linarith

end Rb

namespace Cb

variable {z w : ℂ} {a b : Cb}

/-- z′ + 1 in place of z′: false at z = z′ = 0, a = zero. -/
theorem wrong_mem_congr {z' : ℂ} (h : z = z') (ha : Cb.mem z a) : Cb.mem (z' + 1) a := h ▸ ha

/-- 1 in place of 0: false, zero is the exact ball of 0. -/
theorem wrong_mem_zero : Cb.mem 1 zero := fun _ => ⟨by simp [Rb.mem, zero], by simp [Rb.mem, zero]⟩

/-- x and y exchanged: false at x = 1, y = 0. -/
theorem wrong_mem_ofInt (x y : ℤ) : Cb.mem ((y : ℂ) + (x : ℂ) * I) (ofInt x y) := fun _ =>
  ⟨by simpa [ofInt] using Rb.mem_exact x, by simpa [ofInt] using Rb.mem_exact y⟩

/-- z − w in place of z + w: false at z = w = 1, a = b = ofInt 1 0. -/
theorem wrong_mem_add (ha : Cb.mem z a) (hb : Cb.mem w b) : Cb.mem (z - w) (a.add b) := fun h => by
  simp only [add, Bool.and_eq_true] at h
  exact ⟨by rw [add_re]; exact Rb.mem_add (ha h.1).1 (hb h.2).1,
    by rw [add_im]; exact Rb.mem_add (ha h.1).2 (hb h.2).2⟩

/-- z + w in place of z − w: false at z = w = 1, a = b = ofInt 1 0. -/
theorem wrong_mem_sub (ha : Cb.mem z a) (hb : Cb.mem w b) : Cb.mem (z + w) (a.sub b) := fun h => by
  simp only [sub, Bool.and_eq_true] at h
  exact ⟨by rw [sub_re]; exact Rb.mem_sub (ha h.1).1 (hb h.2).1,
    by rw [sub_im]; exact Rb.mem_sub (ha h.1).2 (hb h.2).2⟩

/-- z in place of −z: false at z = 1, a = ofInt 1 0. -/
theorem wrong_mem_neg (ha : Cb.mem z a) : Cb.mem z a.neg := fun h =>
  ⟨by rw [neg_re]; exact Rb.mem_neg (ha h).1, by rw [neg_im]; exact Rb.mem_neg (ha h).2⟩

/-- z + w in place of zw: false at z = w = 1, a = b = ofInt 1 0. -/
theorem wrong_mem_mul (ha : Cb.mem z a) (hb : Cb.mem w b) : Cb.mem (z + w) (a.mul b) := fun h => by
  simp only [mul, Bool.and_eq_true] at h
  obtain ⟨h1, h2⟩ := ha h.1
  obtain ⟨h3, h4⟩ := hb h.2
  exact ⟨by rw [mul_re]; exact Rb.mem_sub (Rb.mem_mul h1 h3) (Rb.mem_mul h2 h4),
    by rw [mul_im]; exact Rb.mem_add (Rb.mem_mul h1 h4) (Rb.mem_mul h2 h3)⟩

/-- z in place of iz: false at z = 1, a = ofInt 1 0. -/
theorem wrong_mem_mulI (ha : Cb.mem z a) : Cb.mem z a.mulI := fun h => by
  obtain ⟨h1, h2⟩ := ha h
  exact ⟨by rw [I_mul_re]; exact Rb.mem_neg h2, by rw [I_mul_im]; exact h1⟩

/-- z in place of kz: false at k = 2, z = 1, a = ofInt 1 0. -/
theorem wrong_mem_smul (k : ℤ) (ha : Cb.mem z a) : Cb.mem z (a.smul k) := fun h => by
  obtain ⟨h1, h2⟩ := ha h
  exact ⟨by rw [show ((k : ℂ) * z).re = k * z.re by simp]; exact Rb.mem_smul k h1,
    by rw [show ((k : ℂ) * z).im = k * z.im by simp]; exact Rb.mem_smul k h2⟩

/-- zn in place of z/n: false at n = 2, z = 1, a = ofInt 1 0. -/
theorem wrong_mem_divNat (n : ℕ) (ha : Cb.mem z a) : Cb.mem (z * n) (a.divNat n) := fun h => by
  obtain ⟨h1, h2⟩ := ha h
  exact ⟨by rw [div_natCast_re]; exact Rb.mem_divNat n h1, by rw [div_natCast_im]; exact Rb.mem_divNat n h2⟩

/-- zw in place of z/w: false at z = 1, w = 2, a = ofInt 1 0, b = ofInt 2 0, 2 against 1/2. -/
theorem wrong_mem_div (ha : Cb.mem z a) (hb : Cb.mem w b) : Cb.mem (z * w) (a.div b) := by
  intro h
  unfold div at h ⊢
  dsimp only at h ⊢
  split_ifs at h ⊢ with hB
  set qb := qcand a b with hqb
  set wb := a.sub (qb.mul b) with hwb
  set A : ℕ := wb.re.absUp + wb.im.absUp with hA
  set B : ℤ := max b.re.absLo b.im.absLo with hBdef
  have hP := P_posR
  have hP0 : (P : ℝ) ≠ 0 := hP.ne'
  set q : ℂ := ⟨qb.re.m / P, qb.im.m / P⟩ with hqdef
  have hq : Cb.mem q qb := fun _ =>
    ⟨by simp [Rb.mem, q, hqb, qcand, hP0], by simp [Rb.mem, q, hqb, qcand, hP0]⟩
  obtain ⟨hw1, hw2⟩ := mem_sub ha (mem_mul hq hb) h
  have hok : a.ok = true ∧ b.ok = true := by
    simpa [hwb, sub, mul, hqb, qcand] using h
  obtain ⟨hb1, hb2⟩ := hb hok.2
  set W := z - q * w with hW
  have hWn : ‖W‖ * P ≤ A := by
    have e1 := Rb.abs_le_absUp hw1
    have e2 := Rb.abs_le_absUp hw2
    have e3 : ‖W‖ * P ≤ (|W.re| + |W.im|) * P :=
      mul_le_mul_of_nonneg_right (norm_le_abs_re_add_abs_im W) hP.le
    rw [hA]
    push_cast
    linarith
  have hBpos : (0 : ℝ) < B := by exact_mod_cast hB
  have hwn : (B : ℝ) ≤ ‖w‖ * P := by
    have e1 := Rb.absLo_le_abs hb1
    have e2 := Rb.absLo_le_abs hb2
    have n1 := mul_le_mul_of_nonneg_right (abs_re_le_norm w) hP.le
    have n2 := mul_le_mul_of_nonneg_right (abs_im_le_norm w) hP.le
    rw [hBdef, Int.cast_max]
    exact max_le (by linarith) (by linarith)
  have hw0 : w ≠ 0 := by
    intro h0
    rw [h0, norm_zero, zero_mul] at hwn
    linarith
  have hd : ‖z / w - q‖ * P ≤ (A : ℝ) * P / B := by
    have e : z / w - q = W / w := by rw [hW]; field_simp
    have hn : 0 < ‖w‖ := norm_pos_iff.2 hw0
    rw [e, norm_div, le_div_iff₀ hBpos]
    calc ‖W‖ / ‖w‖ * P * B ≤ ‖W‖ / ‖w‖ * P * (‖w‖ * P) := by gcongr
      _ = ‖W‖ * P * P := by field_simp
      _ ≤ A * P := by gcongr
  have hBn : ((B.toNat : ℕ) : ℝ) = B := by
    rw [show ((B.toNat : ℕ) : ℝ) = ((B.toNat : ℤ) : ℝ) by norm_cast, Int.toNat_of_nonneg hB.le]
  have hup := nat_div_up (A * P) B.toNat (by omega)
  rw [hBn] at hup
  push_cast at hup
  have hre : |(z / w).re * P - qb.re.m| ≤ ‖z / w - q‖ * P := by
    rw [show (z / w).re * P - qb.re.m = (z / w - q).re * P by simp [q, sub_mul, hP0], abs_mul, abs_of_pos hP]
    exact mul_le_mul_of_nonneg_right (abs_re_le_norm _) hP.le
  have him : |(z / w).im * P - qb.im.m| ≤ ‖z / w - q‖ * P := by
    rw [show (z / w).im * P - qb.im.m = (z / w - q).im * P by simp [q, sub_mul, hP0], abs_mul, abs_of_pos hP]
    exact mul_le_mul_of_nonneg_right (abs_im_le_norm _) hP.le
  refine ⟨?_, ?_⟩
  · show |(z / w).re * P - qb.re.m| ≤ ((A * P / B.toNat + 1 : ℕ) : ℝ)
    push_cast
    linarith
  · show |(z / w).im * P - qb.im.m| ≤ ((A * P / B.toNat + 1 : ℕ) : ℝ)
    push_cast
    linarith

/-- ix in place of x: false at x = 1. -/
theorem wrong_mem_ofInt_real (x : ℤ) : Cb.mem (x : ℂ) (ofInt 0 x) := by
  simpa using mem_ofInt x 0

end Cb

/-- half of ω: false, ω > 0. -/
theorem wrong_ω_mul_P : ω * P = Real.pi * 100000000 * P / 164389375 := by
  unfold ω
  have h : (1.64389375 : ℝ) = 164389375 / 100000000 := by norm_num
  rw [h]
  field_simp

/-- the order reversed: false, Wlo is an integer and ωP is irrational. -/
theorem wrong_Wlo_le : ω * P ≤ (Wlo : ℝ) := by
  have h1 : Wlo * (164389375 * 10 ^ 20) ≤ 314159265358979323846 * 2 * 100000000 * P := Nat.div_mul_le_self _ _
  have h1' : (Wlo : ℝ) * (164389375 * 10 ^ 20) ≤ 314159265358979323846 * 2 * 100000000 * P := by
    exact_mod_cast h1
  have h2 := Real.pi_gt_d20
  have hP := P_posR
  rw [ω_mul_P, le_div_iff₀ (by norm_num)]
  nlinarith

/-- the order reversed: false, Whi is an integer and ωP is irrational. -/
theorem wrong_le_Whi : (Whi : ℝ) ≤ ω * P := by
  have hB : 0 < 164389375 * 10 ^ 20 := by norm_num
  have h1 := Nat.lt_div_mul_add (a := 314159265358979323847 * 2 * 100000000 * P + 164389375 * 10 ^ 20 - 1) hB
  have h1n : 314159265358979323847 * 2 * 100000000 * P ≤ Whi * (164389375 * 10 ^ 20) := by
    unfold Whi; omega
  have h1' : (314159265358979323847 * 2 * 100000000 * P : ℝ) ≤ Whi * (164389375 * 10 ^ 20) := by
    exact_mod_cast h1n
  have h2 := Real.pi_lt_d20
  have hP := P_posR
  rw [ω_mul_P, div_le_iff₀ (by norm_num)]
  nlinarith

/-- 2ω in place of ω: false, ω = 3.8221 and Wb's radius is 6.1·10⁻²¹. -/
theorem wrong_mem_Wb : Cb.mem (2 * ω : ℂ) Wb := fun _ =>
  ⟨by rw [ofReal_re]; exact Rb.mem_bracket Wlo_le le_Whi, by simp [Rb.mem, Wb]⟩

/-- P more: false at z = 0, b = zero, where normUp zero = (1, true). -/
theorem wrong_normUp_sound {z : ℂ} {b : Cb} (hz : Cb.mem z b) (h : (normUp b).2 = true) :
    ‖z‖ * P + P ≤ (normUp b).1 := by
  unfold normUp at h ⊢
  dsimp only at h ⊢
  simp only [Bool.and_eq_true, decide_eq_true_eq] at h
  set s := nwt (b.re.absUp * b.re.absUp + b.im.absUp * b.im.absUp) 40 (b.re.absUp + b.im.absUp) + 1
  obtain ⟨h1, h2⟩ := hz h.2
  have e1 := Rb.abs_le_absUp h1
  have e2 := Rb.abs_le_absUp h2
  have hN : ((b.re.absUp * b.re.absUp + b.im.absUp * b.im.absUp : ℕ) : ℝ) ≤ (s : ℝ) * s := by
    exact_mod_cast h.1
  push_cast at hN
  have hP := P_posR
  have hsq : (‖z‖ * P) ^ 2 = (|z.re| * P) ^ 2 + (|z.im| * P) ^ 2 := by
    rw [mul_pow, mul_pow, mul_pow, sq_abs, sq_abs, Complex.sq_norm, Complex.normSq_apply]
    ring
  have q1 : (|z.re| * P) ^ 2 ≤ (b.re.absUp : ℝ) ^ 2 := pow_le_pow_left₀ (by positivity) e1 2
  have q2 : (|z.im| * P) ^ 2 ≤ (b.im.absUp : ℝ) ^ 2 := pow_le_pow_left₀ (by positivity) e2 2
  have hs : (0 : ℝ) ≤ s := Nat.cast_nonneg _
  have hz0 : 0 ≤ ‖z‖ * P := by positivity
  nlinarith

end DSS.Route3.Ball
