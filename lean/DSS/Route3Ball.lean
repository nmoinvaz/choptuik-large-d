import DSS.Route3Tail

/-!
# Fixed-point complex balls for the kernel (#1135)

A real ball is an integer midpoint m and a natural radius r in units of 2⁻²⁵⁶ (`Rb`); it contains x when
|x·2²⁵⁶ − m| ≤ r (`Rb.mem`). A complex ball is two real balls and a flag (`Cb`), which a division clears when it
cannot bound its divisor away from 0; a ball whose flag is clear contains every number (`Cb.mem`). Each operation
rounds its midpoint by integer division and widens its radius to cover that rounding, so that the operations are
sound for every input (`mem_add`, `mem_mul`, `mem_divNat`, `mem_div`, ...), and `decide` can run them in the kernel
on integers alone. ω = 2π/1.64389375 enters as the ball `Wb` from Mathlib's twenty digits of π (`mem_Wb`), and
`normUp` bounds a ball's norm from above through a square checked by multiplication (`normUp_sound`).
-/

namespace DSS.Route3.Ball

open Complex

/-- The fractional bits. -/
def S : ℕ := 256

/-- The unit 2^S. -/
def P : ℕ := 2 ^ S

theorem P_pos : 0 < P := pow_pos (by norm_num) _

theorem P_posR : (0 : ℝ) < P := by exact_mod_cast P_pos

/-- |z/n − ⌊z/n⌋| ≤ 1 for integer division by a positive n. -/
theorem int_div_near (z : ℤ) (n : ℕ) (hn : 0 < n) : |(z : ℝ) / n - ((z / (n : ℤ) : ℤ) : ℝ)| ≤ 1 := by
  have hz : (0 : ℤ) < n := by exact_mod_cast hn
  have hr : (0 : ℝ) < n := by exact_mod_cast hn
  have h1 : ((z / (n : ℤ) : ℤ) : ℝ) * n ≤ z := by exact_mod_cast Int.ediv_mul_le z hz.ne'
  have h2 : (z : ℝ) < ((z / (n : ℤ) : ℤ) + 1) * n := by exact_mod_cast Int.lt_ediv_add_one_mul_self z hz
  have h3 : ((z / (n : ℤ) : ℤ) : ℝ) ≤ z / n := (le_div_iff₀ hr).2 h1
  have h4 : (z : ℝ) / n < (z / (n : ℤ) : ℤ) + 1 := (div_lt_iff₀ hr).2 h2
  rw [abs_le]
  constructor <;> linarith

/-- a/n ≤ ⌊a/n⌋ + 1 for natural division by a positive n. -/
theorem nat_div_up (a n : ℕ) (hn : 0 < n) : (a : ℝ) / n ≤ ((a / n : ℕ) : ℝ) + 1 := by
  have hr : (0 : ℝ) < n := by exact_mod_cast hn
  have h : (a : ℝ) < (a / n : ℕ) * n + n := by exact_mod_cast Nat.lt_div_mul_add (a := a) hn
  rw [div_le_iff₀ hr]
  linarith

/-! ## Real balls -/

/-- m·2⁻ˢ ± r·2⁻ˢ. -/
structure Rb where
  m : ℤ
  r : ℕ

/-- x lies in the ball. -/
def Rb.mem (x : ℝ) (b : Rb) : Prop := |x * P - b.m| ≤ b.r

namespace Rb

def add (x y : Rb) : Rb := ⟨x.m + y.m, x.r + y.r⟩
def neg (x : Rb) : Rb := ⟨-x.m, x.r⟩
def sub (x y : Rb) : Rb := ⟨x.m - y.m, x.r + y.r⟩
def smul (k : ℤ) (x : Rb) : Rb := ⟨k * x.m, k.natAbs * x.r⟩
def mul (x y : Rb) : Rb :=
  ⟨(x.m * y.m) / (P : ℤ), (x.m.natAbs * y.r + y.m.natAbs * x.r + x.r * y.r) / P + 2⟩
def divNat (x : Rb) (n : ℕ) : Rb := if n = 0 then ⟨0, 0⟩ else ⟨x.m / (n : ℤ), x.r / n + 2⟩
/-- An upper end of |x|·2ˢ over the ball. -/
def absUp (x : Rb) : ℕ := x.m.natAbs + x.r
/-- A lower end of |x|·2ˢ over the ball. -/
def absLo (x : Rb) : ℤ := (x.m.natAbs : ℤ) - x.r

variable {x y : ℝ} {a b : Rb}

theorem mem_add (ha : Rb.mem x a) (hb : Rb.mem y b) : Rb.mem (x + y) (a.add b) := by
  unfold Rb.mem add at *
  push_cast
  calc |(x + y) * P - (a.m + b.m)| = |(x * P - a.m) + (y * P - b.m)| := by ring_nf
    _ ≤ |x * P - a.m| + |y * P - b.m| := abs_add_le _ _
    _ ≤ a.r + b.r := add_le_add ha hb

theorem mem_neg (ha : Rb.mem x a) : Rb.mem (-x) a.neg := by
  unfold Rb.mem neg at *
  push_cast
  rw [show -x * P - -(a.m : ℝ) = -(x * P - a.m) by ring, abs_neg]
  exact ha

theorem mem_sub (ha : Rb.mem x a) (hb : Rb.mem y b) : Rb.mem (x - y) (a.sub b) := by
  unfold Rb.mem sub at *
  push_cast
  calc |(x - y) * P - (a.m - b.m)| = |(x * P - a.m) - (y * P - b.m)| := by ring_nf
    _ ≤ |x * P - a.m| + |y * P - b.m| := abs_sub _ _
    _ ≤ a.r + b.r := add_le_add ha hb

theorem mem_smul (k : ℤ) (ha : Rb.mem x a) : Rb.mem (k * x) (a.smul k) := by
  unfold Rb.mem smul at *
  push_cast
  rw [show (k : ℝ) * x * P - k * a.m = k * (x * P - a.m) by ring, abs_mul, Nat.cast_natAbs, Int.cast_abs]
  exact mul_le_mul_of_nonneg_left ha (abs_nonneg _)

theorem mem_mul (ha : Rb.mem x a) (hb : Rb.mem y b) : Rb.mem (x * y) (a.mul b) := by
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

theorem mem_divNat (n : ℕ) (ha : Rb.mem x a) : Rb.mem (x / n) (a.divNat n) := by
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

/-- An exact ball. -/
theorem mem_exact (z : ℤ) : Rb.mem z ⟨z * P, 0⟩ := by
  simp [Rb.mem]

/-- The ball of midpoint ⌊(lo + hi)/2⌋ and radius ⌊(hi − lo)/2⌋ + 1 holds every x with lo ≤ x·2ˢ ≤ hi. -/
theorem mem_bracket {lo hi : ℕ} (h1 : (lo : ℝ) ≤ x * P) (h2 : x * P ≤ hi) :
    Rb.mem x ⟨((lo + hi) / 2 : ℕ), (hi - lo) / 2 + 1⟩ := by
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

/-- |x|·2ˢ ≤ |m| + r for x in ⟨m, r⟩. -/
theorem abs_le_absUp (h : Rb.mem x b) : |x| * P ≤ b.absUp := by
  unfold Rb.mem at h
  unfold absUp
  push_cast
  rw [Nat.cast_natAbs, Int.cast_abs, ← abs_of_pos P_posR, ← abs_mul]
  have := abs_sub_abs_le_abs_sub (x * P) (b.m : ℝ)
  linarith

/-- |m| − r ≤ |x|·2ˢ for x in ⟨m, r⟩. -/
theorem absLo_le_abs (h : Rb.mem x b) : (b.absLo : ℝ) ≤ |x| * P := by
  unfold Rb.mem at h
  unfold absLo
  push_cast
  rw [show |x| * (P : ℝ) = |x * P| by rw [abs_mul, abs_of_pos P_posR]]
  have := abs_sub_abs_le_abs_sub (b.m : ℝ) (x * P)
  rw [abs_sub_comm] at this
  linarith

end Rb

/-! ## Complex balls -/

/-- Two real balls, and a flag that a failed division clears. -/
structure Cb where
  re : Rb
  im : Rb
  ok : Bool

/-- z lies in the ball, or the ball's flag is clear. -/
def Cb.mem (z : ℂ) (b : Cb) : Prop := b.ok = true → Rb.mem z.re b.re ∧ Rb.mem z.im b.im

namespace Cb

def zero : Cb := ⟨⟨0, 0⟩, ⟨0, 0⟩, true⟩
def ofInt (a b : ℤ) : Cb := ⟨⟨a * P, 0⟩, ⟨b * P, 0⟩, true⟩
def add (x y : Cb) : Cb := ⟨x.re.add y.re, x.im.add y.im, x.ok && y.ok⟩
def sub (x y : Cb) : Cb := ⟨x.re.sub y.re, x.im.sub y.im, x.ok && y.ok⟩
def neg (x : Cb) : Cb := ⟨x.re.neg, x.im.neg, x.ok⟩
def mul (x y : Cb) : Cb :=
  ⟨(x.re.mul y.re).sub (x.im.mul y.im), (x.re.mul y.im).add (x.im.mul y.re), x.ok && y.ok⟩
def mulI (x : Cb) : Cb := ⟨x.im.neg, x.re, x.ok⟩
def smul (k : ℤ) (x : Cb) : Cb := ⟨x.re.smul k, x.im.smul k, x.ok⟩
def divNat (x : Cb) (n : ℕ) : Cb := ⟨x.re.divNat n, x.im.divNat n, x.ok⟩

/-- The midpoints' quotient z ȳ/|y|², rounded, as an exact ball. -/
def qcand (z y : Cb) : Cb :=
  let den := y.re.m * y.re.m + y.im.m * y.im.m
  ⟨⟨(z.re.m * y.re.m + z.im.m * y.im.m) * P / den, 0⟩, ⟨(z.im.m * y.re.m - z.re.m * y.im.m) * P / den, 0⟩, true⟩

/-- z/y: the candidate q, the ball of z − q y, and |y| from below by its larger component; the flag clears when
that lower end is not positive. -/
def div (z y : Cb) : Cb :=
  let q := qcand z y
  let w := z.sub (q.mul y)
  let A : ℕ := w.re.absUp + w.im.absUp
  let B : ℤ := max y.re.absLo y.im.absLo
  if 0 < B then ⟨⟨q.re.m, A * P / B.toNat + 1⟩, ⟨q.im.m, A * P / B.toNat + 1⟩, w.ok⟩
  else ⟨⟨0, 0⟩, ⟨0, 0⟩, false⟩

variable {z w : ℂ} {a b : Cb}

theorem mem_congr {z' : ℂ} (h : z = z') (ha : Cb.mem z a) : Cb.mem z' a := h ▸ ha

theorem mem_zero : Cb.mem 0 zero := fun _ => ⟨by simp [Rb.mem, zero], by simp [Rb.mem, zero]⟩

theorem mem_ofInt (x y : ℤ) : Cb.mem ((x : ℂ) + (y : ℂ) * I) (ofInt x y) := fun _ =>
  ⟨by simpa [ofInt] using Rb.mem_exact x, by simpa [ofInt] using Rb.mem_exact y⟩

theorem mem_add (ha : Cb.mem z a) (hb : Cb.mem w b) : Cb.mem (z + w) (a.add b) := fun h => by
  simp only [add, Bool.and_eq_true] at h
  exact ⟨by rw [add_re]; exact Rb.mem_add (ha h.1).1 (hb h.2).1,
    by rw [add_im]; exact Rb.mem_add (ha h.1).2 (hb h.2).2⟩

theorem mem_sub (ha : Cb.mem z a) (hb : Cb.mem w b) : Cb.mem (z - w) (a.sub b) := fun h => by
  simp only [sub, Bool.and_eq_true] at h
  exact ⟨by rw [sub_re]; exact Rb.mem_sub (ha h.1).1 (hb h.2).1,
    by rw [sub_im]; exact Rb.mem_sub (ha h.1).2 (hb h.2).2⟩

theorem mem_neg (ha : Cb.mem z a) : Cb.mem (-z) a.neg := fun h =>
  ⟨by rw [neg_re]; exact Rb.mem_neg (ha h).1, by rw [neg_im]; exact Rb.mem_neg (ha h).2⟩

theorem mem_mul (ha : Cb.mem z a) (hb : Cb.mem w b) : Cb.mem (z * w) (a.mul b) := fun h => by
  simp only [mul, Bool.and_eq_true] at h
  obtain ⟨h1, h2⟩ := ha h.1
  obtain ⟨h3, h4⟩ := hb h.2
  exact ⟨by rw [mul_re]; exact Rb.mem_sub (Rb.mem_mul h1 h3) (Rb.mem_mul h2 h4),
    by rw [mul_im]; exact Rb.mem_add (Rb.mem_mul h1 h4) (Rb.mem_mul h2 h3)⟩

theorem mem_mulI (ha : Cb.mem z a) : Cb.mem (I * z) a.mulI := fun h => by
  obtain ⟨h1, h2⟩ := ha h
  exact ⟨by rw [I_mul_re]; exact Rb.mem_neg h2, by rw [I_mul_im]; exact h1⟩

theorem mem_smul (k : ℤ) (ha : Cb.mem z a) : Cb.mem (k * z) (a.smul k) := fun h => by
  obtain ⟨h1, h2⟩ := ha h
  exact ⟨by rw [show ((k : ℂ) * z).re = k * z.re by simp]; exact Rb.mem_smul k h1,
    by rw [show ((k : ℂ) * z).im = k * z.im by simp]; exact Rb.mem_smul k h2⟩

theorem mem_divNat (n : ℕ) (ha : Cb.mem z a) : Cb.mem (z / n) (a.divNat n) := fun h => by
  obtain ⟨h1, h2⟩ := ha h
  exact ⟨by rw [div_natCast_re]; exact Rb.mem_divNat n h1, by rw [div_natCast_im]; exact Rb.mem_divNat n h2⟩

theorem mem_div (ha : Cb.mem z a) (hb : Cb.mem w b) : Cb.mem (z / w) (a.div b) := by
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

/-- An exact complex ball of a real integer. -/
theorem mem_ofInt_real (x : ℤ) : Cb.mem (x : ℂ) (ofInt x 0) := by
  simpa using mem_ofInt x 0

end Cb

/-! ## ω and the norm -/

/-- ⌊2·10⁸·π₋·2ˢ/164389375⌋ with π₋ = 3.14159265358979323846. -/
def Wlo : ℕ := 314159265358979323846 * 2 * 100000000 * P / (164389375 * 10 ^ 20)

/-- ⌈2·10⁸·π₊·2ˢ/164389375⌉ with π₊ = 3.14159265358979323847. -/
def Whi : ℕ := (314159265358979323847 * 2 * 100000000 * P + 164389375 * 10 ^ 20 - 1) / (164389375 * 10 ^ 20)

/-- ω = 2π/1.64389375 as a ball, from `Real.pi_gt_d20` and `Real.pi_lt_d20`. -/
def Wb : Cb := ⟨⟨((Wlo + Whi) / 2 : ℕ), (Whi - Wlo) / 2 + 1⟩, ⟨0, 0⟩, true⟩

theorem ω_mul_P : ω * P = Real.pi * (2 * 100000000) * P / 164389375 := by
  unfold ω
  have h : (1.64389375 : ℝ) = 164389375 / 100000000 := by norm_num
  rw [h]
  field_simp

theorem Wlo_le : (Wlo : ℝ) ≤ ω * P := by
  have h1 : Wlo * (164389375 * 10 ^ 20) ≤ 314159265358979323846 * 2 * 100000000 * P := Nat.div_mul_le_self _ _
  have h1' : (Wlo : ℝ) * (164389375 * 10 ^ 20) ≤ 314159265358979323846 * 2 * 100000000 * P := by
    exact_mod_cast h1
  have h2 := Real.pi_gt_d20
  have hP := P_posR
  rw [ω_mul_P, le_div_iff₀ (by norm_num)]
  nlinarith

theorem le_Whi : ω * P ≤ Whi := by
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

theorem mem_Wb : Cb.mem (ω : ℂ) Wb := fun _ =>
  ⟨by rw [ofReal_re]; exact Rb.mem_bracket Wlo_le le_Whi, by simp [Rb.mem, Wb]⟩

/-- Newton's integer square root from above, k steps. -/
def nwt (N : ℕ) : ℕ → ℕ → ℕ
  | 0, s => s
  | k + 1, s => if s = 0 then 0 else
      let t := (s + N / s) / 2
      if t < s then nwt N k t else s

/-- An upper end s of ‖z‖·2ˢ over the ball, and whether s² covers the corners' squared norm. -/
def normUp (b : Cb) : ℕ × Bool :=
  let N := b.re.absUp * b.re.absUp + b.im.absUp * b.im.absUp
  let s := nwt N 40 (b.re.absUp + b.im.absUp) + 1
  (s, decide (N ≤ s * s) && b.ok)

theorem normUp_sound {z : ℂ} {b : Cb} (hz : Cb.mem z b) (h : (normUp b).2 = true) :
    ‖z‖ * P ≤ (normUp b).1 := by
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
