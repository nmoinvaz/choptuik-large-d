import DSS.Route3Ball
import DSS.Route3Split
import DSS.Route3Head

/-!
# P6 route 3: the head evaluated in the kernel (notes/P6_route3.md §11, #1135)

The head H_μ(ν) = Σ_{j<j₀} ‖ΔR_j/K_ν‖ of the model `M3 μ 1`, with μ = ν + sh and j₀ = max(2ν, 10) (`Hmu`), is a
finite sum that `Route3Ball`'s fixed-point balls enclose. The evaluator runs `Route3Split`'s recursion on balls: the
inputs X^r_l = d^r T^{λ_r}_l (`XL`), the lapse convolutions (`GLp`), the two sums Ss_j and Sd_j over the admissible
triples (`SsB`, `SdB`), d̃_j (`D3L`), F², E_r and R_j (`F2B`, `EB`, `RL`) and ψ_j (`dpsiB`). `headSum` adds upper
ends and `headLo` lower ends of the norms ‖R_{j+1} − R_j + ψ_j‖.

What is proved, for every ν and sh:

1. `headTerm_mem`: the j-th ball of the evaluator contains ΔR_j/K_ν of `Route3Split.dR`.
2. `headSum_sound`, `headLo_sound`: P·H_μ(ν) lies between the two sums when their flags hold, P = 2²⁵⁶.
3. `chk_sound`: `chk ν sh num den = true` gives H_μ(ν) ≤ (num/den) L^ν with L = `Lexp`, and `above_sound`:
   `above ν sh num den = true` gives num/den < H_μ(ν). The kernel decides both by evaluation (`decide +kernel`).
-/

namespace DSS.Route3.HeadK

open DSS.Route3.Ball

/-- Entry k of a list of balls, the zero ball past its end. -/
def g (L : List Cb) (k : ℕ) : Cb := L.getD k Cb.zero

/-- [x_k, x_{k+1}, ..., x_{k+n}] with x_{i+1} = f i x_i. -/
def orbit (f : ℕ → Cb → Cb) : ℕ → Cb → ℕ → List Cb
  | _, x, 0 => [x]
  | k, x, n + 1 => x :: orbit f (k + 1) (f k x) n

/-- Σ_k A_k B_k over the common length. -/
def dot : List Cb → List Cb → Cb
  | a :: as, b :: bs => (a.mul b).add (dot as bs)
  | _, _ => Cb.zero

def ilab (nu : ℕ) (sh : ℤ) : Fin 3 → ℤ := ![1, -1, nu + sh]
def damp : Fin 3 → Cb := ![Cb.ofInt 0 (-1), Cb.ofInt 0 1, Cb.ofInt 1 0]
def ideg : Fin 3 → ℕ := ![0, 0, 1]

def b3 (f : Fin 3 → Cb) : Cb := ((f 0).add (f 1)).add (f 2)

/-- 2l + 1 + iλω and 2l + 2 + iλω. -/
def uB (lam : ℤ) (l : ℕ) : Cb := (Cb.ofInt (2 * l + 1) 0).add (Wb.smul lam).mulI
def vB (lam : ℤ) (l : ℕ) : Cb := (Cb.ofInt (2 * l + 2) 0).add (Wb.smul lam).mulI

/-- a^λ_m = (2m + 1 + iλω)(2m + 2 + iλω)/(4(m + 1)) and c^ν_j = (2j + 2 + iνω)/(4(j + 1)). -/
def aB (lam : ℤ) (m : ℕ) : Cb := ((uB lam m).mul (vB lam m)).divNat (4 * (m + 1))
def cjB (nu : ℕ) (j : ℕ) : Cb := (vB nu j).divNat (4 * (j + 1))

/-- [d T^λ_0, ..., d T^λ_N]. -/
def XL (lam : ℤ) (d : Cb) (N : ℕ) : List Cb := orbit (fun i x => x.mul (aB lam i)) 0 d N

/-- [(2l + 1 + iλω) X_l]_{l ≤ N}. -/
def UL (lam : ℤ) (X : List Cb) (N : ℕ) : List Cb := (List.range (N + 1)).map fun l => (uB lam l).mul (g X l)

/-- [G_1, ..., G_N], G_m = (Σ_{l<m} A_l B_{m−1−l})/(8m). -/
def GLp (A B : List Cb) (N : ℕ) : List Cb :=
  (List.range N).map fun k => (dot A (B.take (k + 1)).reverse).divNat (8 * (k + 1))

def admB (nu : ℕ) (sh : ℤ) (p q r : Fin 3) : Bool :=
  decide (ideg p + ideg q + ideg r = 1) && decide (ilab nu sh p + ilab nu sh q + ilab nu sh r = nu)

def f2B (nu : ℕ) (sh : ℤ) (p q r : Fin 3) : Bool :=
  decide (ideg p + ideg q + ideg r = 1) && decide (ilab nu sh p + ilab nu sh q = nu - ilab nu sh r)

/-- The two convolutions at j, over the admissible triples. -/
def SsB (nu : ℕ) (sh : ℤ) (G : Fin 3 → Fin 3 → List Cb) (U : Fin 3 → List Cb) (j : ℕ) : Cb :=
  b3 fun p => b3 fun q => b3 fun r => if admB nu sh p q r then dot (G p q) ((U r).take j).reverse else Cb.zero

def SdB (nu : ℕ) (sh : ℤ) (G : Fin 3 → Fin 3 → List Cb) (X : Fin 3 → List Cb) (j : ℕ) : Cb :=
  b3 fun p => b3 fun q => b3 fun r => if admB nu sh p q r then dot (G p q) ((X r).take (j + 1)).reverse
    else Cb.zero

/-- [d̃_0, ..., d̃_N]. -/
def D3L (nu : ℕ) (Ss Sd : List Cb) (N : ℕ) : List Cb :=
  orbit (fun j h => ((cjB nu j).mul (((uB nu j).mul h).sub (g Ss j))).sub (g Sd j)) 0 Cb.zero N

def F2B (nu : ℕ) (sh : ℤ) (r : Fin 3) : Cb :=
  b3 fun p => b3 fun q => if f2B nu sh p q r then ((damp p).mul (damp q)).divNat 4 else Cb.zero

def EB (nu : ℕ) (sh : ℤ) (F : Cb) (r : Fin 3) : Cb :=
  if (nu : ℤ) - ilab nu sh r = 0 then Cb.zero else F.neg.div (Wb.smul (nu - ilab nu sh r)).mulI

/-- [R_0, ..., R_N]. -/
def RL (D Tn : List Cb) (X : Fin 3 → List Cb) (E : Fin 3 → Cb) (N : ℕ) : List Cb :=
  (List.range (N + 1)).map fun j => ((g D j).add (b3 fun r => (E r).mul (g (X r) j))).div (g Tn j)

def dpsiB (nu : ℕ) (sh : ℤ) (F : Fin 3 → Cb) (j : ℕ) : Cb :=
  let ia := (Cb.ofInt 2 0).div (uB nu j)
  let ib := (Cb.ofInt 2 0).div (vB nu j)
  b3 fun r => if ilab nu sh r = nu then ((F r).divNat 2).mul ((damp r).mul (ia.add ib)) else Cb.zero

/-- Σ_{j<n} of f j's first part, and whether every second part holds. -/
def nsum (f : ℕ → ℕ × Bool) : ℕ → ℕ × Bool
  | 0 => (0, true)
  | n + 1 => ((nsum f n).1 + (f n).1, (nsum f n).2 && (f n).2)

/-- [f 0, f 1, f 2] as a vector, so that each entry is formed once. -/
def v3 {α : Type} (f : Fin 3 → α) : Fin 3 → α := ![f 0, f 1, f 2]

/-- A lower end t of ‖z‖·2ˢ over the ball, and whether t² is at most the squared norm of the ball's nearest
corner. -/
def normDown (b : Cb) : ℕ × Bool :=
  let a := b.re.absLo.toNat
  let c := b.im.absLo.toNat
  let N := a * a + c * c
  let t := nwt N 40 (a + c)
  (t, decide (t * t ≤ N) && b.ok)

/-- The ball of ΔR_j/K_ν. -/
def headTerm (nu : ℕ) (sh : ℤ) (j : ℕ) : Cb :=
  let N := max (2 * nu) 10
  let X := v3 fun r => XL (ilab nu sh r) (damp r) N
  let Tn := XL nu (Cb.ofInt 1 0) N
  let U := v3 fun r => UL (ilab nu sh r) (X r) N
  let G := v3 fun p => v3 fun q => GLp (X p) (X q) N
  let Ss := (List.range N).map (SsB nu sh G U)
  let Sd := (List.range N).map (SdB nu sh G X)
  let D := D3L nu Ss Sd N
  let F := v3 (F2B nu sh)
  let E := v3 fun r => EB nu sh (F r) r
  let R := RL D Tn X E N
  ((g R (j + 1)).sub (g R j)).add (dpsiB nu sh F j)

/-- Σ_{j<j₀} nf(ball of ΔR_j/K_ν), with the lists formed once. -/
def headAcc (nf : Cb → ℕ × Bool) (nu : ℕ) (sh : ℤ) : ℕ × Bool :=
  let N := max (2 * nu) 10
  let X := v3 fun r => XL (ilab nu sh r) (damp r) N
  let Tn := XL nu (Cb.ofInt 1 0) N
  let U := v3 fun r => UL (ilab nu sh r) (X r) N
  let G := v3 fun p => v3 fun q => GLp (X p) (X q) N
  let Ss := (List.range N).map (SsB nu sh G U)
  let Sd := (List.range N).map (SdB nu sh G X)
  let D := D3L nu Ss Sd N
  let F := v3 (F2B nu sh)
  let E := v3 fun r => EB nu sh (F r) r
  let R := RL D Tn X E N
  nsum (fun j => nf (((g R (j + 1)).sub (g R j)).add (dpsiB nu sh F j))) N

def headSum (nu : ℕ) (sh : ℤ) : ℕ × Bool := headAcc normUp nu sh
def headLo (nu : ℕ) (sh : ℤ) : ℕ × Bool := headAcc normDown nu sh

/-- H ≤ (num/den) L^ν, L = 208756851758619/10¹⁴. -/
def chk (nu : ℕ) (sh : ℤ) (num den : ℕ) : Bool :=
  let h := headSum nu sh
  h.2 && decide (h.1 * den * 100000000000000 ^ nu ≤ num * 208756851758619 ^ nu * P)

/-- num/den < H. -/
def above (nu : ℕ) (sh : ℤ) (num den : ℕ) : Bool :=
  let h := headLo nu sh
  h.2 && decide (num * P < h.1 * den)

/-! ## Soundness -/

section Sound

open Complex Finset DSS.Route3Split DSS.Route3Interior
open DSS.Route3Cancel (Inputs)

/-- The first n entries of L enclose v_0, ..., v_{n−1}. -/
def LMem (v : ℕ → ℂ) (L : List Cb) (n : ℕ) : Prop := n ≤ L.length ∧ ∀ k < n, Cb.mem (v k) (g L k)

theorem LMem.mono {v : ℕ → ℂ} {L : List Cb} {n m : ℕ} (h : LMem v L n) (hm : m ≤ n) : LMem v L m :=
  ⟨hm.trans h.1, fun k hk => h.2 k (by omega)⟩

theorem LMem.congr {v v' : ℕ → ℂ} {L : List Cb} {n : ℕ} (e : ∀ k, v k = v' k) (h : LMem v L n) :
    LMem v' L n :=
  ⟨h.1, fun k hk => Cb.mem_congr (e k) (h.2 k hk)⟩

theorem v3_eq {α : Type} (f : Fin 3 → α) : v3 f = f := by
  funext r
  fin_cases r <;> rfl

theorem orbit_length (f : ℕ → Cb → Cb) : ∀ (k : ℕ) (x : Cb) (n : ℕ), (orbit f k x n).length = n + 1
  | _, _, 0 => rfl
  | k, x, n + 1 => by rw [orbit, List.length_cons, orbit_length f (k + 1) (f k x) n]

theorem orbit_mem (f : ℕ → Cb → Cb) (v : ℕ → ℂ) : ∀ (n k : ℕ) (x : Cb), Cb.mem (v k) x →
    (∀ i y, k ≤ i → i < k + n → Cb.mem (v i) y → Cb.mem (v (i + 1)) (f i y)) →
    ∀ i ≤ n, Cb.mem (v (k + i)) (g (orbit f k x n) i)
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

theorem dot_nil (A : List Cb) : dot A [] = Cb.zero := by cases A <;> rfl

theorem dot_mem : ∀ (B A : List Cb) (a b : ℕ → ℂ), B.length ≤ A.length →
    (∀ k < B.length, Cb.mem (a k) (g A k)) → (∀ k < B.length, Cb.mem (b k) (g B k)) →
    Cb.mem (∑ k ∈ range B.length, a k * b k) (dot A B)
  | [], A, a, b, _, _, _ => by rw [dot_nil]; simpa using Cb.mem_zero
  | _ :: _, [], _, _, hl, _, _ => by simp at hl
  | y :: ys, x :: xs, a, b, hl, ha, hb => by
    have h := dot_mem ys xs (fun k => a (k + 1)) (fun k => b (k + 1)) (by simpa using hl)
      (fun k hk => ha (k + 1) (by simpa using hk)) (fun k hk => hb (k + 1) (by simpa using hk))
    have h0 := Cb.mem_mul (ha 0 (by simp)) (hb 0 (by simp))
    refine Cb.mem_congr ?_ (Cb.mem_add h0 h)
    rw [List.length_cons, sum_range_succ']
    ring

theorem g_rev_take (B : List Cb) {n l : ℕ} (hn : n ≤ B.length) (hl : l < n) :
    g (B.take n).reverse l = g B (n - 1 - l) := by
  have h1 : l < ((B.take n).reverse).length := by simp; omega
  have h2 : n - 1 - l < B.length := by omega
  rw [g, g, List.getD_eq_getElem _ _ h1, List.getD_eq_getElem _ _ h2, List.getElem_reverse,
    List.getElem_take]
  congr 1
  simp
  omega

theorem dot_rev_mem (A B : List Cb) (a b : ℕ → ℂ) (n : ℕ) (hA : LMem a A n) (hB : LMem b B n) :
    Cb.mem (∑ l ∈ range n, a l * b (n - 1 - l)) (dot A (B.take n).reverse) := by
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

theorem g_map_range (f : ℕ → Cb) {n l : ℕ} (hl : l < n) : g ((List.range n).map f) l = f l := by
  rw [g, List.getD_eq_getElem _ _ (by simpa using hl)]
  simp

theorem nsum_sound (f : ℕ → ℕ × Bool) (x : ℕ → ℝ) : ∀ n, (∀ j < n, (f j).2 = true → x j * P ≤ (f j).1) →
    (nsum f n).2 = true → (∑ j ∈ range n, x j) * P ≤ (nsum f n).1
  | 0, _, _ => by simp [nsum]
  | n + 1, hf, h => by
    simp only [nsum, Bool.and_eq_true] at h ⊢
    rw [sum_range_succ, add_mul]
    push_cast
    exact add_le_add (nsum_sound f x n (fun j hj => hf j (by omega)) h.1) (hf n (by omega) h.2)

theorem nsum_lo (f : ℕ → ℕ × Bool) (x : ℕ → ℝ) : ∀ n, (∀ j < n, (f j).2 = true → ((f j).1 : ℝ) ≤ x j * P) →
    (nsum f n).2 = true → ((nsum f n).1 : ℝ) ≤ (∑ j ∈ range n, x j) * P
  | 0, _, _ => by simp [nsum]
  | n + 1, hf, h => by
    simp only [nsum, Bool.and_eq_true] at h ⊢
    rw [sum_range_succ, add_mul]
    push_cast
    exact add_le_add (nsum_lo f x n (fun j hj => hf j (by omega)) h.1) (hf n (by omega) h.2)

theorem toNat_le {k : ℤ} {y : ℝ} (hy : 0 ≤ y) (h : (k : ℝ) ≤ y) : (k.toNat : ℝ) ≤ y := by
  rcases le_total k 0 with h0 | h0
  · rw [Int.toNat_of_nonpos h0, Nat.cast_zero]
    exact hy
  · have e : ((k.toNat : ℤ) : ℝ) = k := by exact_mod_cast Int.toNat_of_nonneg h0
    rw [← e] at h
    exact_mod_cast h

theorem normDown_sound {z : ℂ} {b : Cb} (hz : Cb.mem z b) (h : (normDown b).2 = true) :
    ((normDown b).1 : ℝ) ≤ ‖z‖ * P := by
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

theorem b3_mem (f : Fin 3 → ℂ) (B : Fin 3 → Cb) (h : ∀ r, Cb.mem (f r) (B r)) :
    Cb.mem (∑ r, f r) (b3 B) := by
  rw [Fin.sum_univ_three]
  exact Cb.mem_add (Cb.mem_add (h 0) (h 1)) (h 2)

theorem ite_mem {c c' : Prop} [Decidable c] [Decidable c'] (hc : c ↔ c') {z : ℂ} {B : Cb}
    (h : c → Cb.mem z B) : Cb.mem (if c then z else 0) (if c' then B else Cb.zero) := by
  by_cases h' : c
  · rw [ite_eq_left h', ite_eq_left (hc.1 h')]
    exact h h'
  · rw [ite_eq_right h', ite_eq_right (fun h'' => h' (hc.2 h''))]
    exact Cb.mem_zero

theorem sum_Icc_one (j : ℕ) (F : ℕ → ℂ) : ∑ i ∈ Icc 1 j, F i = ∑ l ∈ range j, F (l + 1) := by
  induction j with
  | zero => simp
  | succ j ih => rw [sum_Icc_succ_top (by omega), ih, sum_range_succ]


/-! ### The model's terms -/

/-- The head's model with p = 1 and μ = ν + sh. -/
abbrev Mh (nu : ℕ) (sh : ℤ) : Inputs (Fin 3) := M3 ((nu : ℝ) + sh) 1

theorem lam_cast (nu : ℕ) (sh : ℤ) (r : Fin 3) : (Mh nu sh).lam r = ((ilab nu sh r : ℤ) : ℝ) := by
  fin_cases r <;> simp [Mh, M3, lab, ilab]

theorem d_mem (nu : ℕ) (sh : ℤ) (r : Fin 3) : Cb.mem ((Mh nu sh).d r) (damp r) := by
  fin_cases r
  · exact Cb.mem_congr (by simp [Mh, M3, amp]) (Cb.mem_ofInt 0 (-1))
  · exact Cb.mem_congr (by simp [Mh, M3, amp]) (Cb.mem_ofInt 0 1)
  · exact Cb.mem_congr (by simp [Mh, M3, amp]) (Cb.mem_ofInt 1 0)

theorem uB_mem (lam : ℤ) (l : ℕ) : Cb.mem (2 * (l : ℂ) + 1 + ((lam : ℝ) : ℂ) * (ω : ℂ) * I) (uB lam l) :=
  Cb.mem_congr (by push_cast; ring) (Cb.mem_add (Cb.mem_ofInt (2 * l + 1) 0) (Cb.mem_mulI (Cb.mem_smul lam mem_Wb)))

theorem vB_mem (lam : ℤ) (l : ℕ) : Cb.mem (2 * (l : ℂ) + 2 + ((lam : ℝ) : ℂ) * (ω : ℂ) * I) (vB lam l) :=
  Cb.mem_congr (by push_cast; ring) (Cb.mem_add (Cb.mem_ofInt (2 * l + 2) 0) (Cb.mem_mulI (Cb.mem_smul lam mem_Wb)))

theorem aB_mem (lam : ℤ) (m : ℕ) : Cb.mem (a ω (lam : ℝ) m) (aB lam m) := by
  refine Cb.mem_congr ?_ (Cb.mem_divNat (4 * (m + 1)) (Cb.mem_mul (uB_mem lam m) (vB_mem lam m)))
  have h : (m : ℂ) + 1 ≠ 0 := by exact_mod_cast m.succ_ne_zero
  simp only [a, alpha, beta]
  push_cast
  field_simp
  ring

theorem cjB_mem (nu j : ℕ) : Cb.mem (cj ω nu j) (cjB nu j) := by
  refine Cb.mem_congr ?_ (Cb.mem_divNat (4 * (j + 1)) (vB_mem nu j))
  simp only [cj]
  push_cast
  ring

theorem XL_mem (lam : ℤ) (d : Cb) (dv : ℂ) (hd : Cb.mem dv d) (N : ℕ) :
    LMem (fun k => dv * T ω (lam : ℝ) k) (XL lam d N) (N + 1) := by
  refine ⟨by rw [XL, orbit_length], fun k hk => ?_⟩
  have h0 : Cb.mem ((fun k => dv * T ω (lam : ℝ) k) 0) d := by simpa [T_zero'] using hd
  have h := orbit_mem (fun i x => x.mul (aB lam i)) (fun k => dv * T ω (lam : ℝ) k) N 0 d h0
    (fun i y _ _ hy => Cb.mem_congr (by simp only [T_succ']; ring) (Cb.mem_mul hy (aB_mem lam i))) k (by omega)
  rw [zero_add] at h
  exact h

theorem UL_mem (lam : ℤ) (x : ℕ → ℂ) (X : List Cb) (N : ℕ) (hX : LMem x X (N + 1)) :
    LMem (fun l => (2 * (l : ℂ) + 1 + ((lam : ℝ) : ℂ) * (ω : ℂ) * I) * x l) (UL lam X N) (N + 1) := by
  refine ⟨by simp [UL], fun l hl => ?_⟩
  rw [UL, g_map_range _ hl]
  exact Cb.mem_mul (uB_mem lam l) (hX.2 l hl)

theorem GLp_mem (x y : ℕ → ℂ) (A B : List Cb) (N : ℕ) (hA : LMem x A N) (hB : LMem y B N) :
    LMem (fun k => lapG x y (k + 1)) (GLp A B N) N := by
  refine ⟨by simp [GLp], fun k hk => ?_⟩
  rw [GLp, g_map_range _ hk]
  refine Cb.mem_congr ?_ (Cb.mem_divNat (8 * (k + 1))
    (dot_rev_mem A B x y (k + 1) (hA.mono (by omega)) (hB.mono (by omega))))
  simp only [lapG]
  push_cast
  rfl

theorem adm_iff (nu : ℕ) (sh : ℤ) (p q r : Fin 3) :
    (Mh nu sh).adm nu p q r ↔ admB nu sh p q r = true := by
  have hg : ∀ s, (Mh nu sh).g s = ideg s := fun s => by fin_cases s <;> rfl
  have ho : ∀ n, (Mh nu sh).ok n = decide (n = 1) := fun n => rfl
  simp only [Inputs.adm, lam_cast, hg, ho, admB, Bool.and_eq_true, decide_eq_true_eq]
  constructor
  · rintro ⟨h1, h2⟩
    exact ⟨h1, by exact_mod_cast h2⟩
  · rintro ⟨h1, h2⟩
    exact ⟨h1, by exact_mod_cast h2⟩

theorem f2_iff (nu : ℕ) (sh : ℤ) (p q r : Fin 3) :
    ((Mh nu sh).ok ((Mh nu sh).g p + (Mh nu sh).g q + (Mh nu sh).g r) = true
      ∧ (Mh nu sh).lam p + (Mh nu sh).lam q = (nu : ℝ) - (Mh nu sh).lam r) ↔ f2B nu sh p q r = true := by
  have hg : ∀ s, (Mh nu sh).g s = ideg s := fun s => by fin_cases s <;> rfl
  have ho : ∀ n, (Mh nu sh).ok n = decide (n = 1) := fun n => rfl
  simp only [lam_cast, hg, ho, f2B, Bool.and_eq_true, decide_eq_true_eq]
  constructor
  · rintro ⟨h1, h2⟩
    exact ⟨h1, by exact_mod_cast h2⟩
  · rintro ⟨h1, h2⟩
    exact ⟨h1, by exact_mod_cast h2⟩

/-- The inputs X^r. -/
noncomputable abbrev xm (nu : ℕ) (sh : ℤ) (r : Fin 3) : ℕ → ℂ := Xf ((Mh nu sh).d r) ω ((Mh nu sh).lam r)

theorem SsB_mem (nu : ℕ) (sh : ℤ) (N : ℕ) (G : Fin 3 → Fin 3 → List Cb) (U : Fin 3 → List Cb)
    (hG : ∀ p q, LMem (fun k => lapG (xm nu sh p) (xm nu sh q) (k + 1)) (G p q) N)
    (hU : ∀ r, LMem (fun l => (2 * (l : ℂ) + 1 + ((Mh nu sh).lam r : ℂ) * (ω : ℂ) * I) * xm nu sh r l) (U r) N)
    (j : ℕ) (hj : j ≤ N) : Cb.mem (Ss (Mh nu sh) ω nu j) (SsB nu sh G U j) := by
  unfold Ss SsB
  refine b3_mem _ _ fun p => b3_mem _ _ fun q => b3_mem _ _ fun r => ite_mem (adm_iff nu sh p q r) fun _ => ?_
  rw [sum_Icc_one]
  refine Cb.mem_congr ?_ (dot_rev_mem _ _ _ _ j ((hG p q).mono hj) ((hU r).mono hj))
  refine sum_congr rfl fun l hl => ?_
  rw [mem_range] at hl
  rw [show j - (l + 1) = j - 1 - l by omega]

theorem SdB_mem (nu : ℕ) (sh : ℤ) (N : ℕ) (G : Fin 3 → Fin 3 → List Cb) (X : Fin 3 → List Cb)
    (hG : ∀ p q, LMem (fun k => lapG (xm nu sh p) (xm nu sh q) (k + 1)) (G p q) N)
    (hX : ∀ r, LMem (xm nu sh r) (X r) N) (j : ℕ) (hj : j + 1 ≤ N) :
    Cb.mem (Sd (Mh nu sh) ω nu j) (SdB nu sh G X j) := by
  unfold Sd SdB
  refine b3_mem _ _ fun p => b3_mem _ _ fun q => b3_mem _ _ fun r => ite_mem (adm_iff nu sh p q r) fun _ => ?_
  rw [sum_Icc_one]
  refine Cb.mem_congr ?_ (dot_rev_mem _ _ _ _ (j + 1) ((hG p q).mono hj) ((hX r).mono hj))
  refine sum_congr rfl fun l hl => ?_
  rw [mem_range] at hl
  rw [show j + 1 - (l + 1) = j + 1 - 1 - l by omega]

theorem D3L_mem (nu : ℕ) (sh : ℤ) (N : ℕ) (Ssl Sdl : List Cb)
    (hS : ∀ j < N, Cb.mem (Ss (Mh nu sh) ω nu j) (g Ssl j))
    (hD : ∀ j < N, Cb.mem (Sd (Mh nu sh) ω nu j) (g Sdl j)) :
    LMem (d3 (Mh nu sh) ω nu) (D3L nu Ssl Sdl N) (N + 1) := by
  refine ⟨by rw [D3L, orbit_length], fun k hk => ?_⟩
  have h := orbit_mem (fun j h => ((cjB nu j).mul (((uB nu j).mul h).sub (g Ssl j))).sub (g Sdl j))
    (d3 (Mh nu sh) ω nu) N 0 Cb.zero Cb.mem_zero
    (fun i y _ hi hy => Cb.mem_congr (by rw [d3]; push_cast; ring)
      (Cb.mem_sub (Cb.mem_mul (cjB_mem nu i) (Cb.mem_sub (Cb.mem_mul (uB_mem nu i) hy) (hS i (by omega))))
        (hD i (by omega)))) k (by omega)
  rw [zero_add] at h
  exact h

theorem F2B_mem (nu : ℕ) (sh : ℤ) (r : Fin 3) : Cb.mem ((Mh nu sh).F2 nu r) (F2B nu sh r) := by
  unfold Inputs.F2 F2B
  refine b3_mem _ _ fun p => b3_mem _ _ fun q => ite_mem (f2_iff nu sh p q r) fun _ => ?_
  exact Cb.mem_congr (by push_cast; ring) (Cb.mem_divNat 4 (Cb.mem_mul (d_mem nu sh p) (d_mem nu sh q)))

theorem EB_mem (nu : ℕ) (sh : ℤ) (r : Fin 3) (F : Cb) (hF : Cb.mem ((Mh nu sh).F2 nu r) F) :
    Cb.mem (E (Mh nu sh) ω nu r) (EB nu sh F r) := by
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

theorem RL_mem (nu : ℕ) (sh : ℤ) (N : ℕ) (D Tn : List Cb) (X : Fin 3 → List Cb) (Ev : Fin 3 → Cb)
    (hD : LMem (d3 (Mh nu sh) ω nu) D (N + 1)) (hT : LMem (T ω nu) Tn (N + 1))
    (hX : ∀ r, LMem (xm nu sh r) (X r) (N + 1)) (hE : ∀ r, Cb.mem (E (Mh nu sh) ω nu r) (Ev r)) :
    LMem (R (Mh nu sh) ω nu) (RL D Tn X Ev N) (N + 1) := by
  refine ⟨by simp [RL], fun j hj => ?_⟩
  rw [RL, g_map_range _ hj]
  refine Cb.mem_congr ?_ (Cb.mem_div (Cb.mem_add (hD.2 j hj)
    (b3_mem _ _ fun r => Cb.mem_mul (hE r) ((hX r).2 j hj))) (hT.2 j hj))
  rw [R, add_div, sum_div]

theorem dpsiB_mem (nu : ℕ) (sh : ℤ) (F : Fin 3 → Cb) (hF : ∀ r, Cb.mem ((Mh nu sh).F2 nu r) (F r)) (j : ℕ) :
    Cb.mem (dpsi (Mh nu sh) ω nu j) (dpsiB nu sh F j) := by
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


/-! ### The whole head sum -/

/-- The list [R_0, ..., R_N] formed from the evaluator's input lists. -/
def Rl (nu : ℕ) (sh : ℤ) (N : ℕ) (X U : Fin 3 → List Cb) (G : Fin 3 → Fin 3 → List Cb) (Tn : List Cb)
    (Ev : Fin 3 → Cb) : List Cb :=
  RL (D3L nu ((List.range N).map (SsB nu sh G U)) ((List.range N).map (SdB nu sh G X)) N) Tn X Ev N

theorem Rl_mem (nu : ℕ) (sh : ℤ) (N : ℕ) (X U : Fin 3 → List Cb) (G : Fin 3 → Fin 3 → List Cb)
    (Tn : List Cb) (Ev : Fin 3 → Cb) (hX : ∀ r, LMem (xm nu sh r) (X r) (N + 1))
    (hU : ∀ r, LMem (fun l => (2 * (l : ℂ) + 1 + ((Mh nu sh).lam r : ℂ) * (ω : ℂ) * I) * xm nu sh r l) (U r)
      (N + 1))
    (hG : ∀ p q, LMem (fun k => lapG (xm nu sh p) (xm nu sh q) (k + 1)) (G p q) N)
    (hT : LMem (T ω nu) Tn (N + 1)) (hE : ∀ r, Cb.mem (E (Mh nu sh) ω nu r) (Ev r)) :
    LMem (R (Mh nu sh) ω nu) (Rl nu sh N X U G Tn Ev) (N + 1) := by
  unfold Rl
  refine RL_mem nu sh N _ Tn X Ev (D3L_mem nu sh N ((List.range N).map (SsB nu sh G U))
    ((List.range N).map (SdB nu sh G X)) (fun j hj => ?_) (fun j hj => ?_)) hT hX hE
  · rw [g_map_range _ hj]
    exact SsB_mem nu sh N G U hG (fun r => (hU r).mono (by omega)) j hj.le
  · rw [g_map_range _ hj]
    exact SdB_mem nu sh N G X hG (fun r => (hX r).mono (by omega)) j hj

/-- H_μ(ν) = Σ_{j<j₀} ‖ΔR_j/K_ν‖ for the model with μ = ν + sh and p = 1. -/
noncomputable def Hmu (sh : ℤ) (nu : ℕ) : ℝ := ∑ j ∈ range (max (2 * nu) 10), ‖dR (Mh nu sh) ω nu j‖

theorem headAcc_eq (nf : Cb → ℕ × Bool) (nu : ℕ) (sh : ℤ) :
    headAcc nf nu sh = nsum (fun j => nf (headTerm nu sh j)) (max (2 * nu) 10) := rfl

/-- **Each ball of the evaluator contains its term ΔR_j/K_ν.** -/
theorem headTerm_mem (nu : ℕ) (sh : ℤ) (j : ℕ) (hj : j < max (2 * nu) 10) :
    Cb.mem (dR (Mh nu sh) ω nu j) (headTerm nu sh j) := by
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

/-- **The upper sum is sound:** a true flag makes its first part at least P·H_μ(ν). -/
theorem headSum_sound (nu : ℕ) (sh : ℤ) (h : (headSum nu sh).2 = true) :
    Hmu sh nu * P ≤ (headSum nu sh).1 := by
  rw [headSum, headAcc_eq] at h ⊢
  exact nsum_sound _ _ _ (fun j hj hb => normUp_sound (headTerm_mem nu sh j hj) hb) h

/-- **The lower sum is sound:** a true flag makes its first part at most P·H_μ(ν). -/
theorem headLo_sound (nu : ℕ) (sh : ℤ) (h : (headLo nu sh).2 = true) :
    ((headLo nu sh).1 : ℝ) ≤ Hmu sh nu * P := by
  rw [headLo, headAcc_eq] at h ⊢
  exact nsum_lo _ _ _ (fun j hj hb => normDown_sound (headTerm_mem nu sh j hj) hb) h

/-- **The check is sound:** `chk ν sh num den = true` gives H_μ(ν) ≤ (num/den) L^ν. -/
theorem chk_sound (nu : ℕ) (sh : ℤ) (num den : ℕ) (hden : 0 < den) (h : chk nu sh num den = true) :
    Hmu sh nu ≤ (num : ℝ) / den * (Lexp : ℝ) ^ nu := by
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

/-- **The lower check is sound:** `above ν sh num den = true` gives num/den < H_μ(ν). -/
theorem above_sound (nu : ℕ) (sh : ℤ) (num den : ℕ) (hden : 0 < den) (h : above nu sh num den = true) :
    (num : ℝ) / den < Hmu sh nu := by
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
