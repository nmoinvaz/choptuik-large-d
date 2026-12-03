import DSS

/-!
#1135: 26 mutated statements under the proof scripts of the true ones in `DSS/Route3HeadKernel.lean` (the lists of balls
and the factors of the recursion; FORMAL.md row 21). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zw.lean      -- exit 1, with 42 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135zv.py`, which copies each true theorem and changes only its statement.
-/

namespace DSS.Route3.HeadK

open DSS.Route3.Ball

section Sound

open Complex Finset DSS.Route3Split DSS.Route3Interior

open DSS.Route3Cancel (Inputs)

/-- m + 1 in place of m: false at L = [], n = m = 0. -/
theorem LMem.wrong_mono {v : ℕ → ℂ} {L : List Cb} {n m : ℕ} (h : LMem v L n) (hm : m ≤ n) : LMem v L (m + 1) :=
  ⟨hm.trans h.1, fun k hk => h.2 k (by omega)⟩

/-- n + 1 in place of n: false at L = [], n = 0. -/
theorem LMem.wrong_congr {v v' : ℕ → ℂ} {L : List Cb} {n : ℕ} (e : ∀ k, v k = v' k) (h : LMem v L n) :
    LMem v' L (n + 1) :=
  ⟨h.1, fun k hk => Cb.mem_congr (e k) (h.2 k hk)⟩

/-- the constant f 0: false at f = id on Fin 3. -/
theorem wrong_v3_eq {α : Type} (f : Fin 3 → α) : v3 f = fun _ => f 0 := by
  funext r
  fin_cases r <;> rfl

/-- n in place of n + 1: false at n = 0, [x] has length 1. -/
theorem wrong_orbit_length (f : ℕ → Cb → Cb) : ∀ (k : ℕ) (x : Cb) (n : ℕ), (orbit f k x n).length = n
  | _, _, 0 => rfl
  | k, x, n + 1 => by rw [orbit, List.length_cons, orbit_length f (k + 1) (f k x) n]

/-- the next index: false at n = k = i = 0, x = zero, v i = i, where 1 is not in zero. -/
theorem wrong_orbit_mem (f : ℕ → Cb → Cb) (v : ℕ → ℂ) : ∀ (n k : ℕ) (x : Cb), Cb.mem (v k) x →
    (∀ i y, k ≤ i → i < k + n → Cb.mem (v i) y → Cb.mem (v (i + 1)) (f i y)) →
    ∀ i ≤ n, Cb.mem (v (k + i + 1)) (g (orbit f k x n) i)
  | 0, k, x, hx, _, i, hi => by
    obtain rfl : i = 0 := by omega
    exact hx
  | n + 1, k, x, hx, hf, i, hi => by
    rcases i with _ | i
    · exact hx
    · have h := orbit_mem f v n (k + 1) (f k x) (hf k x le_rfl (by omega) hx)
        (fun i y h1 h2 hy => hf i y (by omega) (by omega) hy) i (by omega)
      rw [show k + (i + 1) = k + 1 + i by omega]
      exact h

/-- 1 in place of zero: false at every A. -/
theorem wrong_dot_nil (A : List Cb) : dot A [] = Cb.ofInt 1 0 := by cases A <;> rfl

/-- 1 more: false at A = B = [], where dot [] [] = zero. -/
theorem wrong_dot_mem : ∀ (B A : List Cb) (a b : ℕ → ℂ), B.length ≤ A.length →
    (∀ k < B.length, Cb.mem (a k) (g A k)) → (∀ k < B.length, Cb.mem (b k) (g B k)) →
    Cb.mem (1 + ∑ k ∈ range B.length, a k * b k) (dot A B)
  | [], A, a, b, _, _, _ => by rw [dot_nil]; simpa using Cb.mem_zero
  | _ :: _, [], _, _, hl, _, _ => by simp at hl
  | y :: ys, x :: xs, a, b, hl, ha, hb => by
    have h := dot_mem ys xs (fun k => a (k + 1)) (fun k => b (k + 1)) (by simpa using hl)
      (fun k hk => ha (k + 1) (by simpa using hk)) (fun k hk => hb (k + 1) (by simpa using hk))
    have h0 := Cb.mem_mul (ha 0 (by simp)) (hb 0 (by simp))
    refine Cb.mem_congr ?_ (Cb.mem_add h0 h)
    rw [List.length_cons, sum_range_succ']
    ring

/-- n − l in place of n − 1 − l: false at B = [zero, ofInt 1 0], n = 1, l = 0. -/
theorem wrong_g_rev_take (B : List Cb) {n l : ℕ} (hn : n ≤ B.length) (hl : l < n) :
    g (B.take n).reverse l = g B (n - l) := by
  have h1 : l < ((B.take n).reverse).length := by simp; omega
  have h2 : n - 1 - l < B.length := by omega
  rw [g, g, List.getD_eq_getElem _ _ h1, List.getD_eq_getElem _ _ h2, List.getElem_reverse,
    List.getElem_take]
  congr 1
  simp
  omega

/-- 1 more: false at n = 0, A = B = [], where the ball is zero. -/
theorem wrong_dot_rev_mem (A B : List Cb) (a b : ℕ → ℂ) (n : ℕ) (hA : LMem a A n) (hB : LMem b B n) :
    Cb.mem (1 + ∑ l ∈ range n, a l * b (n - 1 - l)) (dot A (B.take n).reverse) := by
  have hBn := hB.1
  have hlen : ((B.take n).reverse).length = n := by simp; omega
  have h := dot_mem (B.take n).reverse A a (fun l => b (n - 1 - l)) (by rw [hlen]; exact hA.1)
    (fun k hk => by rw [hlen] at hk; exact hA.2 k hk)
    (fun k hk => by
      rw [hlen] at hk
      rw [g_rev_take B hB.1 hk]
      exact hB.2 _ (by omega))
  rw [hlen] at h
  exact h

/-- f (l + 1) in place of f l: false at n = 2, l = 0, f k = ofInt k 0. -/
theorem wrong_g_map_range (f : ℕ → Cb) {n l : ℕ} (hl : l < n) : g ((List.range n).map f) l = f (l + 1) := by
  rw [g, List.getD_eq_getElem _ _ (by simpa using hl)]
  simp

/-- < in place of ≤: false at n = 0, 0 < 0. -/
theorem wrong_nsum_sound (f : ℕ → ℕ × Bool) (x : ℕ → ℝ) : ∀ n, (∀ j < n, (f j).2 = true → x j * P ≤ (f j).1) →
    (nsum f n).2 = true → (∑ j ∈ range n, x j) * P < (nsum f n).1
  | 0, _, _ => by simp [nsum]
  | n + 1, hf, h => by
    simp only [nsum, Bool.and_eq_true] at h ⊢
    rw [sum_range_succ, add_mul]
    push_cast
    exact add_le_add (nsum_sound f x n (fun j hj => hf j (by omega)) h.1) (hf n (by omega) h.2)

/-- < in place of ≤: false at n = 0, 0 < 0. -/
theorem wrong_nsum_lo (f : ℕ → ℕ × Bool) (x : ℕ → ℝ) : ∀ n, (∀ j < n, (f j).2 = true → ((f j).1 : ℝ) ≤ x j * P) →
    (nsum f n).2 = true → ((nsum f n).1 : ℝ) < (∑ j ∈ range n, x j) * P
  | 0, _, _ => by simp [nsum]
  | n + 1, hf, h => by
    simp only [nsum, Bool.and_eq_true] at h ⊢
    rw [sum_range_succ, add_mul]
    push_cast
    exact add_le_add (nsum_lo f x n (fun j hj => hf j (by omega)) h.1) (hf n (by omega) h.2)

/-- < in place of ≤: false at k = 0, y = 0. -/
theorem wrong_toNat_le {k : ℤ} {y : ℝ} (hy : 0 ≤ y) (h : (k : ℝ) ≤ y) : (k.toNat : ℝ) < y := by
  rcases le_total k 0 with h0 | h0
  · rw [Int.toNat_of_nonpos h0, Nat.cast_zero]
    exact hy
  · have e : ((k.toNat : ℤ) : ℝ) = k := by exact_mod_cast Int.toNat_of_nonneg h0
    rw [← e] at h
    exact_mod_cast h

/-- one more: false at z = 0, b = zero, where normDown zero = (0, true). -/
theorem wrong_normDown_sound {z : ℂ} {b : Cb} (hz : Cb.mem z b) (h : (normDown b).2 = true) :
    ((normDown b).1 : ℝ) + 1 ≤ ‖z‖ * P := by
  unfold normDown at h ⊢
  dsimp only at h ⊢
  simp only [Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨h1, h2⟩ := hz h.2
  have hP := P_posR
  have ea : (b.re.absLo.toNat : ℝ) ≤ |z.re| * P := toNat_le (by positivity) (Rb.absLo_le_abs h1)
  have ec : (b.im.absLo.toNat : ℝ) ≤ |z.im| * P := toNat_le (by positivity) (Rb.absLo_le_abs h2)
  have hN := h.1
  set t := nwt (b.re.absLo.toNat * b.re.absLo.toNat + b.im.absLo.toNat * b.im.absLo.toNat) 40
    (b.re.absLo.toNat + b.im.absLo.toNat)
  have hN' : (t : ℝ) * t ≤ (b.re.absLo.toNat : ℝ) * b.re.absLo.toNat + b.im.absLo.toNat * b.im.absLo.toNat := by
    exact_mod_cast hN
  have hsq : (‖z‖ * P) ^ 2 = (|z.re| * P) ^ 2 + (|z.im| * P) ^ 2 := by
    rw [mul_pow, mul_pow, mul_pow, sq_abs, sq_abs, Complex.sq_norm, Complex.normSq_apply]
    ring
  have q1 : (b.re.absLo.toNat : ℝ) ^ 2 ≤ (|z.re| * P) ^ 2 := pow_le_pow_left₀ (by positivity) ea 2
  have q2 : (b.im.absLo.toNat : ℝ) ^ 2 ≤ (|z.im| * P) ^ 2 := pow_le_pow_left₀ (by positivity) ec 2
  have ht : (0 : ℝ) ≤ t := Nat.cast_nonneg _
  have hz0 : 0 ≤ ‖z‖ * P := by positivity
  nlinarith

/-- 1 more: false at f = 0, B = zero, where b3 B = zero. -/
theorem wrong_b3_mem (f : Fin 3 → ℂ) (B : Fin 3 → Cb) (h : ∀ r, Cb.mem (f r) (B r)) :
    Cb.mem (1 + ∑ r, f r) (b3 B) := by
  rw [Fin.sum_univ_three]
  exact Cb.mem_add (Cb.mem_add (h 0) (h 1)) (h 2)

/-- 1 in place of 0: false at c = c′ = False, where the ball is zero. -/
theorem wrong_ite_mem {c c' : Prop} [Decidable c] [Decidable c'] (hc : c ↔ c') {z : ℂ} {B : Cb}
    (h : c → Cb.mem z B) : Cb.mem (if c then z else 1) (if c' then B else Cb.zero) := by
  by_cases h' : c
  · rw [ite_eq_left h', ite_eq_left (hc.1 h')]
    exact h h'
  · rw [ite_eq_right h', ite_eq_right (fun h'' => h' (hc.2 h''))]
    exact Cb.mem_zero

/-- F l in place of F (l + 1): false at j = 1, F i = i, 1 against 0. -/
theorem wrong_sum_Icc_one (j : ℕ) (F : ℕ → ℂ) : ∑ i ∈ Icc 1 j, F i = ∑ l ∈ range j, F l := by
  induction j with
  | zero => simp
  | succ j ih => rw [sum_Icc_succ_top (by omega), ih, sum_range_succ]

/-- one more: false everywhere. -/
theorem wrong_lam_cast (nu : ℕ) (sh : ℤ) (r : Fin 3) : (Mh nu sh).lam r = ((ilab nu sh r : ℤ) : ℝ) + 1 := by
  fin_cases r <;> simp [Mh, M3, lab, ilab]

/-- 2d in place of d: false at r = 2, d = 1 and the ball ofInt 1 0. -/
theorem wrong_d_mem (nu : ℕ) (sh : ℤ) (r : Fin 3) : Cb.mem (2 * (Mh nu sh).d r) (damp r) := by
  fin_cases r
  · exact Cb.mem_congr (by simp [Mh, M3, amp]) (Cb.mem_ofInt 0 (-1))
  · exact Cb.mem_congr (by simp [Mh, M3, amp]) (Cb.mem_ofInt 0 1)
  · exact Cb.mem_congr (by simp [Mh, M3, amp]) (Cb.mem_ofInt 1 0)

/-- 2l + 2 in place of 2l + 1: false at l = 0, λ = 0. -/
theorem wrong_uB_mem (lam : ℤ) (l : ℕ) : Cb.mem (2 * (l : ℂ) + 2 + ((lam : ℝ) : ℂ) * (ω : ℂ) * I) (uB lam l) :=
  Cb.mem_congr (by push_cast; ring) (Cb.mem_add (Cb.mem_ofInt (2 * l + 1) 0) (Cb.mem_mulI (Cb.mem_smul lam mem_Wb)))

/-- 2l + 1 in place of 2l + 2: false at l = 0, λ = 0. -/
theorem wrong_vB_mem (lam : ℤ) (l : ℕ) : Cb.mem (2 * (l : ℂ) + 1 + ((lam : ℝ) : ℂ) * (ω : ℂ) * I) (vB lam l) :=
  Cb.mem_congr (by push_cast; ring) (Cb.mem_add (Cb.mem_ofInt (2 * l + 2) 0) (Cb.mem_mulI (Cb.mem_smul lam mem_Wb)))

/-- 2a in place of a: false at λ = 0, m = 0, where a = 1/2 and the ball has radius 3/P. -/
theorem wrong_aB_mem (lam : ℤ) (m : ℕ) : Cb.mem (2 * a ω (lam : ℝ) m) (aB lam m) := by
  refine Cb.mem_congr ?_ (Cb.mem_divNat (4 * (m + 1)) (Cb.mem_mul (uB_mem lam m) (vB_mem lam m)))
  have h : (m : ℂ) + 1 ≠ 0 := by exact_mod_cast m.succ_ne_zero
  simp only [a, alpha, beta]
  push_cast
  field_simp
  ring

/-- 2c in place of c: false at ν = 0, j = 0, where c = 1/2. -/
theorem wrong_cjB_mem (nu j : ℕ) : Cb.mem (2 * cj ω nu j) (cjB nu j) := by
  refine Cb.mem_congr ?_ (Cb.mem_divNat (4 * (j + 1)) (vB_mem nu j))
  simp only [cj]
  push_cast
  ring

/-- N + 2 entries: false everywhere, XL has N + 1. -/
theorem wrong_XL_mem (lam : ℤ) (d : Cb) (dv : ℂ) (hd : Cb.mem dv d) (N : ℕ) :
    LMem (fun k => dv * T ω (lam : ℝ) k) (XL lam d N) (N + 2) := by
  refine ⟨by rw [XL, orbit_length], fun k hk => ?_⟩
  have h0 : Cb.mem ((fun k => dv * T ω (lam : ℝ) k) 0) d := by simpa [T_zero'] using hd
  have h := orbit_mem (fun i x => x.mul (aB lam i)) (fun k => dv * T ω (lam : ℝ) k) N 0 d h0
    (fun i y _ _ hy => Cb.mem_congr (by simp only [T_succ']; ring) (Cb.mem_mul hy (aB_mem lam i))) k (by omega)
  rw [zero_add] at h
  exact h

/-- N + 2 entries: false at N = 0, X = [zero], x = 0, UL has N + 1. -/
theorem wrong_UL_mem (lam : ℤ) (x : ℕ → ℂ) (X : List Cb) (N : ℕ) (hX : LMem x X (N + 1)) :
    LMem (fun l => (2 * (l : ℂ) + 1 + ((lam : ℝ) : ℂ) * (ω : ℂ) * I) * x l) (UL lam X N) (N + 2) := by
  refine ⟨by simp [UL], fun l hl => ?_⟩
  rw [UL, g_map_range _ hl]
  exact Cb.mem_mul (uB_mem lam l) (hX.2 l hl)

/-- N + 1 entries: false at N = 0, A = B = [], GLp has N. -/
theorem wrong_GLp_mem (x y : ℕ → ℂ) (A B : List Cb) (N : ℕ) (hA : LMem x A N) (hB : LMem y B N) :
    LMem (fun k => lapG x y (k + 1)) (GLp A B N) (N + 1) := by
  refine ⟨by simp [GLp], fun k hk => ?_⟩
  rw [GLp, g_map_range _ hk]
  refine Cb.mem_congr ?_ (Cb.mem_divNat (8 * (k + 1))
    (dot_rev_mem A B x y (k + 1) (hA.mono (by omega)) (hB.mono (by omega))))
  simp only [lapG]
  push_cast
  rfl

end Sound

end DSS.Route3.HeadK
