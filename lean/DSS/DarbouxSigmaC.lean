import DSS.DarbouxSigma
import DSS.Route3Tail

/-!
# Row 16, part B: the two-pass summation-by-parts remainder of the ρG sum (D_entire.md §6.4)

§6.4 sums Σ_{j≥J} ρ_j G_j by parts twice: with Q = G/φ, G⁽¹⁾_j = Q_{j−1} − Q_j, Q⁽¹⁾ = G⁽¹⁾/φ and
G⁽²⁾_j = Q⁽¹⁾_{j−1} − Q⁽¹⁾_j (`exact_sigma.sum_rhoG`, nsbp = 2),
Σ_{j≥J} ρ_j G_j = −ρ_J Q_J − ρ_{J+1} Q⁽¹⁾_{J+1} + Σ_{j≥J+2} ρ_j G⁽²⁾_j,
and the last sum is at most C₂/(J+1) in norm with C₂ = 0.025. This file proves that identity for ω ≠ 0
(`sbp2_tail`) and the bound for 3.78 ≤ ω ≤ 3.87 and J ≥ 800 (`sum_rhoG`), an interval that holds
0.99 ω∞ to 1.01 ω∞ (`sum_rhoG_omega`).

In u = iω, G⁽²⁾ = (i/8) N⁽²⁾/D⁽²⁾ with D⁽²⁾ = −u²(4m−5)(4m−1)²(4m+3)² ∏_{c=0}^{6}(2m−u−c) and N⁽²⁾ of degree 10
in m with integer coefficients (`G2r_eq`, each pass an exact cancellation of linear factors). The bound takes
|N⁽²⁾| ≤ m¹⁰(16384·√(ω⁴+11ω²+49) + x Σ_{k,l}|n_{kl}| W^l X^{k−1}) with x = 1/m ≤ X = 1/802 and W = 3.87, and
|D⁽²⁾| ≥ 3.78² m¹² DL(X) from |2m − u − c| ≥ 2m − c and |4m + c| ≥ 4m + c.
-/

namespace DSS.DarbouxSigmaC

open Complex Filter Topology Finset DSS.Route3Cancel DSS.DarbouxSigma

noncomputable section

/-! ## Polynomials by coefficient lists -/

/-- Σ_l c_l u^l, by Horner. -/
def peval : List ℤ → ℂ → ℂ
  | [], _ => 0
  | c :: cs, u => c + u * peval cs u

/-- Σ_l |c_l| W^l. -/
def pabs : List ℤ → ℝ → ℝ
  | [], _ => 0
  | c :: cs, W => |(c : ℝ)| + W * pabs cs W

/-- Σ_k p_k(u) x^k with p_k = `peval` of row k. -/
def peval2 : List (List ℤ) → ℂ → ℂ → ℂ
  | [], _, _ => 0
  | r :: rs, u, x => peval r u + x * peval2 rs u x

/-- Σ_k `pabs` (row k) W · X^k. -/
def pabs2 : List (List ℤ) → ℝ → ℝ → ℝ
  | [], _, _ => 0
  | r :: rs, W, X => pabs r W + X * pabs2 rs W X

theorem pabs_nonneg (cs : List ℤ) {W : ℝ} (hW : 0 ≤ W) : 0 ≤ pabs cs W := by
  induction cs with
  | nil => simp [pabs]
  | cons c cs ih => simp only [pabs]; positivity

theorem norm_peval_le (cs : List ℤ) {u : ℂ} {W : ℝ} (hW : 0 ≤ W) (hu : ‖u‖ ≤ W) :
    ‖peval cs u‖ ≤ pabs cs W := by
  induction cs with
  | nil => simp [peval, pabs]
  | cons c cs ih =>
    simp only [peval, pabs]
    calc ‖(c : ℂ) + u * peval cs u‖ ≤ ‖(c : ℂ)‖ + ‖u‖ * ‖peval cs u‖ := by
          rw [← norm_mul]; exact norm_add_le _ _
      _ ≤ |(c : ℝ)| + W * pabs cs W := by
          rw [norm_intCast]; gcongr

theorem pabs2_nonneg (rs : List (List ℤ)) {W X : ℝ} (hW : 0 ≤ W) (hX : 0 ≤ X) : 0 ≤ pabs2 rs W X := by
  induction rs with
  | nil => simp [pabs2]
  | cons r rs ih => simp only [pabs2]; have := pabs_nonneg r hW; positivity

theorem norm_peval2_le (rs : List (List ℤ)) {u x : ℂ} {W X : ℝ} (hW : 0 ≤ W) (hX : 0 ≤ X) (hu : ‖u‖ ≤ W)
    (hx : ‖x‖ ≤ X) : ‖peval2 rs u x‖ ≤ pabs2 rs W X := by
  induction rs with
  | nil => simp [peval2, pabs2]
  | cons r rs ih =>
    simp only [peval2, pabs2]
    calc ‖peval r u + x * peval2 rs u x‖ ≤ ‖peval r u‖ + ‖x‖ * ‖peval2 rs u x‖ := by
          rw [← norm_mul]; exact norm_add_le _ _
      _ ≤ pabs r W + X * pabs2 rs W X := by
          have := pabs2_nonneg rs hW hX
          gcongr
          exact norm_peval_le r hW hu

/-! ## The two passes in u = iω, as rational functions of a complex m -/

/-- m³ times G's numerator NGx(1/m), in u = iω. -/
def NGu (u m : ℂ) : ℂ :=
  8 * (-u ^ 2 - 5 * u - 7) * m ^ 3 + 4 * (u + 1) * (4 * u + 15) * m ^ 2 + 2 * (-7 * u ^ 2 - 12 * u - 2) * m
    + 3 * u * (u + 1) * (u + 2)

/-- m⁵ times G's denominator DGx(1/m), in u = iω. -/
def DGu (u m : ℂ) : ℂ :=
  4 * I * (2 * m - u) * (2 * m + u + 2) * (2 * m + u + 1) * (2 * m - u - 2) * (2 * m - u - 1)

def dq (u m : ℂ) : ℂ := u * (4 * m + 3) * (2 * m - u) * (2 * m - u - 1) * (2 * m - u - 2)

/-- Q = G/φ is (i/8)·`Qr`. -/
def Qr (u m : ℂ) : ℂ := NGu u m / dq u m

def phN (u m : ℂ) : ℂ := -2 * u * (4 * m + 3)

def phD (u m : ℂ) : ℂ := (2 * m + 1 + u) * (2 * m + 2 + u)

/-- φ in u = iω. -/
def ph (u m : ℂ) : ℂ := phN u m / phD u m

/-- Q⁽¹⁾ is (i/8)·`Q1r`. -/
def Q1r (u m : ℂ) : ℂ := (Qr u (m - 1) - Qr u m) / ph u m

/-- G⁽²⁾ is (i/8)·`G2r`. -/
def G2r (u m : ℂ) : ℂ := Q1r u (m - 1) - Q1r u m

/-- The numerator of Qr(m − 1) − Qr(m) over `B1`. -/
def A1 (u m : ℂ) : ℂ :=
  NGu u (m - 1) * ((4 * m + 3) * (2 * m - u) * (2 * m - u - 1))
    - NGu u m * ((4 * m - 1) * (2 * m - u - 3) * (2 * m - u - 4))

def B1 (u m : ℂ) : ℂ :=
  u * (4 * m - 1) * (4 * m + 3) * (2 * m - u) * (2 * m - u - 1) * (2 * m - u - 2) * (2 * m - u - 3) * (2 * m - u - 4)

/-- The rows k = 1, …, 10 of x¹⁰N⁽²⁾(1/x) = Σ_k n_k(u) x^k (coefficients of u⁰, u¹, …). -/
def rowsR : List (List ℤ) :=
  [[864256, 372736, -184320, -73728],
    [-2246656, 210944, 1880064, 520192, -8192],
    [1908224, -3701760, -5422592, -977408, 285696, 45056],
    [1566464, 8506880, 7987968, 705280, -1031936, -202752, 3072],
    [-4205824, -9818816, -8766976, -2167104, 560896, 104704, -56576, -6656],
    [2617344, 4725152, 4775648, 2449696, 362912, 126912, 115456, 20480],
    [18688, 2140768, 4880576, 5008912, 3224896, 1221776, 196096, -224, -1344],
    [-523008, -3141232, -7503952, -8840952, -6089560, -2631720, -662488, -77792, -2256],
    [115200, 889200, 2743312, 3829696, 2890600, 1344784, 412336, 79648, 8088, 288],
    [0, -64800, -325368, -532524, -373200, -113424, -12192, 84, 120, 24]]

/-- n₀(u) = −16384(u² + 5u + 7). -/
def row0 : List ℤ := [-114688, -81920, -16384]

/-- x¹⁰ N⁽²⁾(1/x). -/
def N2x (u x : ℂ) : ℂ := peval2 (row0 :: rowsR) u x

def D2 (u m : ℂ) : ℂ :=
  -u ^ 2 * (4 * m - 5) * (4 * m - 1) ^ 2 * (4 * m + 3) ^ 2 * ((2 * m - u) * (2 * m - u - 1) * (2 * m - u - 2)
    * (2 * m - u - 3) * (2 * m - u - 4) * (2 * m - u - 5) * (2 * m - u - 6))

theorem ne_of_eq' {a b : ℂ} (h : a = b) (hb : b ≠ 0) : a ≠ 0 := h ▸ hb

/-- **First pass:** Q⁽¹⁾ = A₁φ_D/(B₁φ_N), cancelling the common factor 2m − u − 2 of dq(m − 1) and dq(m). -/
theorem Q1r_eq (u m : ℂ) (b3 : 4 * m + 3 ≠ 0) (b1 : 4 * m - 1 ≠ 0) (a0 : 2 * m - u ≠ 0)
    (a1 : 2 * m - u - 1 ≠ 0) (a3 : 2 * m - u - 3 ≠ 0) (a4 : 2 * m - u - 4 ≠ 0) :
    Q1r u m = A1 u m * phD u m / (B1 u m * phN u m) := by
  have e1 : dq u (m - 1) = u * (4 * m - 1) * (2 * m - u - 2) * (2 * m - u - 3) * (2 * m - u - 4) := by
    simp only [dq]; ring
  have k1 : (4 * m + 3) * (2 * m - u) * (2 * m - u - 1) ≠ 0 := mul_ne_zero (mul_ne_zero b3 a0) a1
  have k0 : (4 * m - 1) * (2 * m - u - 3) * (2 * m - u - 4) ≠ 0 := mul_ne_zero (mul_ne_zero b1 a3) a4
  have hB1a : dq u (m - 1) * ((4 * m + 3) * (2 * m - u) * (2 * m - u - 1)) = B1 u m := by
    rw [e1]; simp only [B1]; ring
  have hB1b : dq u m * ((4 * m - 1) * (2 * m - u - 3) * (2 * m - u - 4)) = B1 u m := by
    simp only [dq, B1]; ring
  have s : Qr u (m - 1) - Qr u m = A1 u m / B1 u m := by
    unfold Qr A1
    rw [← mul_div_mul_right (NGu u (m - 1)) (dq u (m - 1)) k1, hB1a, ← mul_div_mul_right (NGu u m) (dq u m) k0,
      hB1b, div_sub_div_same]
  rw [Q1r, s, ph, div_div_div_eq]

set_option maxHeartbeats 1600000 in
/-- **G⁽²⁾ = m¹⁰ N⁽²⁾(1/m)/D⁽²⁾**: the two summations by parts in closed form, wherever the linear factors that they
divide by are nonzero. -/
theorem G2r_eq (u m : ℂ) (hm : m ≠ 0) (b3 : 4 * m + 3 ≠ 0) (b1 : 4 * m - 1 ≠ 0)
    (b5 : 4 * m - 5 ≠ 0) (a0 : 2 * m - u ≠ 0) (a1 : 2 * m - u - 1 ≠ 0) (a2 : 2 * m - u - 2 ≠ 0)
    (a3 : 2 * m - u - 3 ≠ 0) (a4 : 2 * m - u - 4 ≠ 0) (a5 : 2 * m - u - 5 ≠ 0) (a6 : 2 * m - u - 6 ≠ 0) :
    G2r u m = m ^ 10 * N2x u m⁻¹ / D2 u m := by
  have q0 := Q1r_eq u m b3 b1 a0 a1 a3 a4
  have q1 := Q1r_eq u (m - 1) (ne_of_eq' (by ring) b1) (ne_of_eq' (by ring) b5) (ne_of_eq' (by ring) a2)
    (ne_of_eq' (by ring) a3) (ne_of_eq' (by ring) a5) (ne_of_eq' (by ring) a6)
  have hKa : (4 * m + 3) ^ 2 * (2 * m - u) * (2 * m - u - 1) / 2 ≠ 0 :=
    div_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 2 b3) a0) a1) two_ne_zero
  have hKb : (4 * m - 5) * (4 * m - 1) * (2 * m - u - 5) * (2 * m - u - 6) / 2 ≠ 0 :=
    div_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero b5 b1) a5) a6) two_ne_zero
  have eA : B1 u (m - 1) * phN u (m - 1) * ((4 * m + 3) ^ 2 * (2 * m - u) * (2 * m - u - 1) / 2) = D2 u m := by
    simp only [B1, phN, D2]; ring
  have eB : B1 u m * phN u m * ((4 * m - 5) * (4 * m - 1) * (2 * m - u - 5) * (2 * m - u - 6) / 2) = D2 u m := by
    simp only [B1, phN, D2]; ring
  rw [G2r, q1, q0, ← mul_div_mul_right (A1 u (m - 1) * phD u (m - 1)) (B1 u (m - 1) * phN u (m - 1)) hKa, eA,
    ← mul_div_mul_right (A1 u m * phD u m) (B1 u m * phN u m) hKb, eB, div_sub_div_same]
  congr 1
  simp only [N2x, peval2, peval, row0, rowsR, A1, NGu, phD]
  push_cast
  field_simp
  ring

/-! ## Part A's Q in u = iω -/

set_option maxHeartbeats 800000 in
theorem NGu_x (w : ℝ) (n : ℕ) :
    NGu (I * w) ((n + 2 : ℕ) : ℂ) = ((n + 2 : ℕ) : ℂ) ^ 3 * NGx w (1 / (n + 2 : ℕ)) := by
  have h : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  obtain ⟨i2, i3, -⟩ := I_pows
  simp only [NGu, NGx]
  push_cast
  field_simp
  ring_nf
  simp only [i2, i3]
  ring_nf

set_option maxHeartbeats 800000 in
theorem DGu_x (w : ℝ) (n : ℕ) :
    DGu (I * w) ((n + 2 : ℕ) : ℂ) = ((n + 2 : ℕ) : ℂ) ^ 5 * DGx w (1 / (n + 2 : ℕ)) := by
  have h : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  obtain ⟨i2, i3, i4, i5, i6, -⟩ := I_pows
  simp only [DGu, DGx]
  push_cast
  field_simp
  ring_nf
  simp only [i2, i3, i4, i5, i6]
  ring_nf

/-- G(j) = NGu/DGu at j ≥ 2, from part A's `symG_x`. -/
theorem symG_u (w : ℝ) (hw : w ≠ 0) (n : ℕ) :
    symG w ((n + 2 : ℕ) : ℂ) = NGu (I * w) ((n + 2 : ℕ) : ℂ) / DGu (I * w) ((n + 2 : ℕ) : ℂ) := by
  have h := symG_x w hw n
  have hx := DGx_ne w (x := 1 / (n + 2 : ℕ)) (by positivity) (x_lt n)
  have hj : ((n + 2 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  rw [NGu_x, DGu_x, ← h]
  field_simp

theorem phi_u (w : ℝ) (k : ℕ) : phi w k = ph (I * w) k := by
  have hk : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  have ha : (2 : ℂ) * k + 1 + I * w ≠ 0 := by intro h; have h' := congrArg re h; simp at h'; linarith
  have hb : (2 : ℂ) * k + 2 + I * w ≠ 0 := by intro h; have h' := congrArg re h; simp at h'; linarith
  have ea : (k : ℂ) + al w 1 = (2 * k + 1 + I * w) / 2 := by simp only [al]; push_cast; ring
  have eb : (k : ℂ) + be w 1 = (2 * k + 2 + I * w) / 2 := by simp only [be]; push_cast; ring
  rw [phi, ea, eb]
  simp only [ph, phN, phD]
  field_simp
  ring

/-- Q_k = (i/8) Qr(iω, k) for k ≥ 2. -/
theorem Q_u (w : ℝ) (hw : w ≠ 0) {k : ℕ} (hk : 2 ≤ k) : Q w k = I / 8 * Qr (I * w) k := by
  obtain ⟨n, rfl⟩ : ∃ n, k = n + 2 := ⟨k - 2, by omega⟩
  have hn : (2 : ℝ) ≤ ((n + 2 : ℕ) : ℝ) := by push_cast; linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]
  have hu : I * (w : ℂ) ≠ 0 := mul_ne_zero I_ne_zero (ofReal_ne_zero.2 hw)
  set m : ℂ := ((n + 2 : ℕ) : ℂ) with hm
  have hmr : m = (((n + 2 : ℕ) : ℝ) : ℂ) := by rw [hm]; push_cast; rfl
  have hd : dq (I * w) m ≠ 0 := by
    simp only [dq]
    refine mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero hu ?_) ?_) ?_) ?_ <;> rw [hmr] <;> (intro h; have h' := congrArg re h; simp at h'; linarith)
  have hD : phD (I * w) m ≠ 0 := by
    simp only [phD]
    refine mul_ne_zero ?_ ?_ <;> rw [hmr] <;> (intro h; have h' := congrArg re h; simp at h'; linarith)
  have e : DGu (I * w) m * phN (I * w) m = -8 * I * dq (I * w) m * phD (I * w) m := by
    simp only [DGu, phN, dq, phD]; ring
  rw [Q, symG_u w hw n, ← hm, phi_u, ← hm, ph, Qr, div_div_div_eq, e,
    show (I / 8 : ℂ) = (-8 * I)⁻¹ by rw [mul_inv, inv_I]; ring]
  field_simp

/-! ## The two passes on ℕ -/

/-- G⁽¹⁾_j = Q_{j−1} − Q_j. -/
def G1 (w : ℝ) (j : ℕ) : ℂ := Q w (j - 1) - Q w j

/-- Q⁽¹⁾_j = G⁽¹⁾_j/φ_j. -/
def Q1 (w : ℝ) (j : ℕ) : ℂ := G1 w j / phi w j

/-- G⁽²⁾_j = Q⁽¹⁾_{j−1} − Q⁽¹⁾_j, `exact_sigma.sum_rhoG`'s g after two passes. -/
def G2 (w : ℝ) (j : ℕ) : ℂ := Q1 w (j - 1) - Q1 w j

theorem cast_pred {k : ℕ} (hk : 1 ≤ k) : ((k - 1 : ℕ) : ℂ) = (k : ℂ) - 1 := by
  rw [Nat.cast_sub hk, Nat.cast_one]

theorem Q1_u (w : ℝ) (hw : w ≠ 0) {k : ℕ} (hk : 3 ≤ k) : Q1 w k = I / 8 * Q1r (I * w) k := by
  simp only [Q1, G1, Q1r]
  rw [Q_u w hw (by omega : 2 ≤ k - 1), Q_u w hw (by omega : 2 ≤ k), phi_u, cast_pred (by omega)]
  ring

theorem G2_u (w : ℝ) (hw : w ≠ 0) {k : ℕ} (hk : 4 ≤ k) : G2 w k = I / 8 * G2r (I * w) k := by
  simp only [G2, G2r]
  rw [Q1_u w hw (by omega : 3 ≤ k - 1), Q1_u w hw (by omega : 3 ≤ k), cast_pred (by omega)]
  ring

/-! ## The boundary terms vanish -/

theorem jphi_tendsto (w : ℝ) :
    Tendsto (fun n : ℕ => ((n + 2 : ℕ) : ℂ) * phi w (n + 2 : ℕ)) atTop (𝓝 (-2 * I * w)) := by
  have hc : ContinuousAt (phix w) 0 := by
    refine ContinuousAt.div (by fun_prop) (by fun_prop) ?_
    exact mul_ne_zero (one_add_ne (by simp) le_rfl) (one_add_ne (by simp) le_rfl)
  have h := hc.tendsto.comp x_tendsto
  rw [show phix w 0 = -2 * I * w by simp [phix]; ring] at h
  exact h.congr fun n => (phix_eq w n).symm

/-- jQ_j converges (j²G_j does and jφ_j → −2iω). -/
theorem jQ_tendsto (w : ℝ) (hw : w ≠ 0) :
    ∃ L, Tendsto (fun n : ℕ => ((n + 2 : ℕ) : ℂ) * Q w (n + 2)) atTop (𝓝 L) := by
  have hG := (lim_symG w hw).comp (tendsto_add_atTop_nat 2)
  have hne : (-2 * I * w : ℂ) ≠ 0 := by simp [hw]
  refine ⟨_, (hG.div (jphi_tendsto w) hne).congr fun n => ?_⟩
  have h2 : ((n + 2 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  have hp := phi_ne w hw (n + 2)
  simp only [Pi.div_apply, Function.comp_apply, Q]
  field_simp

/-- **Q⁽¹⁾_j → 0** for ω ≠ 0: jG⁽¹⁾_j = (j/(j−1))·(j−1)Q_{j−1} − jQ_j → 0 and jφ_j → −2iω. -/
theorem Q1_tendsto (w : ℝ) (hw : w ≠ 0) : Tendsto (Q1 w) atTop (𝓝 0) := by
  obtain ⟨L, hL⟩ := jQ_tendsto w hw
  have hL1 : Tendsto (fun n : ℕ => ((n + 3 : ℕ) : ℂ) * Q w (n + 3)) atTop (𝓝 L) :=
    (hL.comp (tendsto_add_atTop_nat 1)).congr fun n => rfl
  have hφ : Tendsto (fun n : ℕ => ((n + 3 : ℕ) : ℂ) * phi w (n + 3)) atTop (𝓝 (-2 * I * w)) :=
    ((jphi_tendsto w).comp (tendsto_add_atTop_nat 1)).congr fun n => rfl
  have hx : Tendsto (fun n : ℕ => ((1 / (n + 2 : ℕ) : ℝ) : ℂ)) atTop (𝓝 0) := by
    have := (continuous_ofReal.tendsto 0).comp x_tendsto
    rw [ofReal_zero] at this
    exact this
  have hr : Tendsto (fun n : ℕ => 1 + ((1 / (n + 2 : ℕ) : ℝ) : ℂ)) atTop (𝓝 1) := by
    simpa using tendsto_const_nhds.add hx
  have hG1 : Tendsto (fun n : ℕ => ((n + 3 : ℕ) : ℂ) * G1 w (n + 3)) atTop (𝓝 0) := by
    have h := (hr.mul hL).sub hL1
    rw [one_mul, sub_self] at h
    refine h.congr fun n => ?_
    have h2 : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
    rw [G1, show n + 3 - 1 = n + 2 by omega]
    push_cast
    field_simp
    ring
  have hne : (-2 * I * w : ℂ) ≠ 0 := by simp [hw]
  have h := hG1.div hφ hne
  rw [zero_div] at h
  rw [← tendsto_add_atTop_iff_nat 3]
  refine h.congr fun n => ?_
  have h3 : ((n + 3 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 2)
  rw [Pi.div_apply, Q1, mul_div_mul_left _ _ h3]

/-- **§6.4's two passes with both boundary terms gone:** for ω ≠ 0,
Σ_{i<n+2} ρ_{J+i}G_{J+i} − (−ρ_J Q_J − ρ_{J+1}Q⁽¹⁾_{J+1} + Σ_{i<n} ρ_{J+2+i}G⁽²⁾_{J+2+i}) → 0. -/
theorem sbp2_tail (w : ℝ) (hw : w ≠ 0) (J : ℕ) :
    Tendsto (fun n => ∑ i ∈ range (n + 2), rho w (J + i) * symG w ((J + i : ℕ) : ℂ)
      - (-(rho w J * Q w J) - rho w (J + 1) * Q1 w (J + 1)
        + ∑ i ∈ range n, rho w (J + 2 + i) * G2 w (J + 2 + i))) atTop (𝓝 0) := by
  have hA := (sbp_G_tail w hw J).comp (tendsto_add_atTop_nat 1)
  have hQ1 : Tendsto (fun n => Q1 w (J + 1 + n)) atTop (𝓝 0) :=
    (Q1_tendsto w hw).comp (tendsto_atTop_mono (fun n => Nat.le_add_left n (J + 1)) tendsto_id)
  have hB : Tendsto (fun n => rho w (J + 1 + n + 1) * Q1 w (J + 1 + n)) atTop (𝓝 0) := by
    rw [tendsto_zero_iff_norm_tendsto_zero] at hQ1 ⊢
    simpa only [norm_mul, norm_rho, one_mul] using hQ1
  have h := hA.add hB
  rw [add_zero] at h
  refine h.congr fun n => ?_
  have e := sbp (ρ := rho w) (φ := phi w) (Q := Q1 w) (G := G1 w) (fun j => by rw [rho_step, phi])
    (fun j => by rw [Q1, mul_div_cancel₀ _ (phi_ne w hw j)]) (J + 1) n
  have e1 : ∑ i ∈ range (n + 1), rho w (J + i + 1) * (Q w (J + i) - Q w (J + i + 1))
      = ∑ i ∈ range (n + 1), rho w (J + 1 + i) * G1 w (J + 1 + i) := by
    refine sum_congr rfl fun i _ => ?_
    rw [G1, show J + 1 + i - 1 = J + i by omega, show J + 1 + i = J + i + 1 by omega]
  have e2 : ∑ i ∈ range n, rho w (J + 1 + i + 1) * (Q1 w (J + 1 + i) - Q1 w (J + 1 + i + 1))
      = ∑ i ∈ range n, rho w (J + 2 + i) * G2 w (J + 2 + i) := by
    refine sum_congr rfl fun i _ => ?_
    rw [G2, show J + 2 + i - 1 = J + 1 + i by omega, show J + 1 + i + 1 = J + 2 + i by omega]
  simp only [Function.comp_apply]
  rw [e1, e, e2]
  ring

/-! ## The bound C₂ = 1/40 for 3.78 ≤ ω ≤ 3.87 and j ≥ 802 -/

/-- √(ω⁴ + 11ω² + 49) ≤ 20.93 at ω ≤ 3.87. -/
def S : ℝ := 2093 / 100

/-- An upper bound on Σ_{k≥1} pabs(row k)(3.87)·(1/802)^{k−1}. -/
def PB : ℝ := 94198211 / 10

/-- 16(4 − 5X)(4 − X)² ∏_{c=0}^{6}(2 − cX) at X = 1/802. -/
def DLX : ℝ := 16 * (4 - 5 / 802) * (4 - 1 / 802) ^ 2 * (2 * (2 - 1 / 802) * (2 - 2 / 802) * (2 - 3 / 802)
  * (2 - 4 / 802) * (2 - 5 / 802) * (2 - 6 / 802))

theorem DLX_pos : 0 < DLX := by norm_num [DLX]

theorem pabs2_le : pabs2 rowsR (387 / 100) (1 / 802) ≤ PB := by
  norm_num [pabs2, pabs, rowsR, PB]

theorem norm_row0 {w : ℝ} (h1 : 189 / 50 ≤ w) (h2 : w ≤ 387 / 100) : ‖peval row0 (I * w)‖ ≤ 16384 * S := by
  have e : peval row0 (I * w) = -16384 * (((7 - w ^ 2 : ℝ) : ℂ) + ((5 * w : ℝ) : ℂ) * I) := by
    simp only [peval, row0]
    push_cast
    ring_nf
    rw [I_sq]
    ring
  rw [e, norm_mul, norm_add_mul_I, show ‖(-16384 : ℂ)‖ = 16384 by norm_num]
  gcongr
  rw [Real.sqrt_le_iff]
  refine ⟨by norm_num [S], ?_⟩
  have hw2 : w ^ 2 ≤ (387 / 100) ^ 2 := by nlinarith
  have hw0 : 0 ≤ w ^ 2 := sq_nonneg w
  simp only [S]
  nlinarith

theorem norm_N2x {w : ℝ} (h1 : 189 / 50 ≤ w) (h2 : w ≤ 387 / 100) {x : ℂ} (hx : ‖x‖ ≤ 1 / 802) :
    ‖N2x (I * w) x‖ ≤ 16384 * S + 1 / 802 * PB := by
  have hu : ‖I * (w : ℂ)‖ ≤ 387 / 100 := by
    rw [norm_mul, norm_I, one_mul, norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]; exact h2
  have h := norm_peval2_le rowsR (by norm_num) (by norm_num) hu hx
  calc ‖N2x (I * w) x‖ ≤ ‖peval row0 (I * w)‖ + ‖x‖ * ‖peval2 rowsR (I * w) x‖ := by
        rw [← norm_mul]; exact norm_add_le _ _
    _ ≤ 16384 * S + 1 / 802 * PB := by
        have := pabs2_nonneg rowsR (W := 387 / 100) (X := 1 / 802) (by norm_num) (by norm_num)
        gcongr
        · exact norm_row0 h1 h2
        · exact h.trans pabs2_le

theorem re_le_norm' {z : ℂ} {a : ℝ} (h : a ≤ z.re) : a ≤ ‖z‖ := h.trans ((le_abs_self _).trans (abs_re_le_norm z))

/-- |D⁽²⁾| ≥ ω² j¹² DL(1/802) for j ≥ 802, from |2j − iω − c| ≥ 2j − c. -/
theorem D2_ge {w : ℝ} (h1 : 189 / 50 ≤ w) {j : ℕ} (hj : 802 ≤ j) :
    (189 / 50) ^ 2 * ((j : ℝ) ^ 12 * DLX) ≤ ‖D2 (I * w) j‖ := by
  have hj' : (802 : ℝ) ≤ j := by exact_mod_cast hj
  have hw : 189 / 50 ≤ ‖I * (w : ℂ)‖ := by
    rw [norm_mul, norm_I, one_mul, norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]; exact h1
  calc (189 / 50) ^ 2 * ((j : ℝ) ^ 12 * DLX)
      = (189 / 50) ^ 2 * ((j : ℝ) * (4 - 5 / 802)) * ((j : ℝ) * (4 - 1 / 802)) ^ 2 * ((j : ℝ) * 4) ^ 2
        * ((j : ℝ) * 2 * ((j : ℝ) * (2 - 1 / 802)) * ((j : ℝ) * (2 - 2 / 802)) * ((j : ℝ) * (2 - 3 / 802))
          * ((j : ℝ) * (2 - 4 / 802)) * ((j : ℝ) * (2 - 5 / 802)) * ((j : ℝ) * (2 - 6 / 802))) := by
        simp only [DLX]; ring
    _ ≤ ‖I * (w : ℂ)‖ ^ 2 * ‖4 * (j : ℂ) - 5‖ * ‖4 * (j : ℂ) - 1‖ ^ 2 * ‖4 * (j : ℂ) + 3‖ ^ 2
        * (‖2 * (j : ℂ) - I * w‖ * ‖2 * (j : ℂ) - I * w - 1‖ * ‖2 * (j : ℂ) - I * w - 2‖
          * ‖2 * (j : ℂ) - I * w - 3‖ * ‖2 * (j : ℂ) - I * w - 4‖ * ‖2 * (j : ℂ) - I * w - 5‖
          * ‖2 * (j : ℂ) - I * w - 6‖) := by
        gcongr <;> first | exact hw | (apply re_le_norm'; simp; linarith)
    _ = ‖D2 (I * w) j‖ := by
        simp only [D2, norm_mul, norm_neg, norm_pow]

/-- **C₂ = 1/40:** |G⁽²⁾_j| ≤ (1/40)/j² for 3.78 ≤ ω ≤ 3.87 and j ≥ 802. -/
theorem G2_le {w : ℝ} (h1 : 189 / 50 ≤ w) (h2 : w ≤ 387 / 100) {j : ℕ} (hj : 802 ≤ j) :
    ‖G2 w j‖ ≤ 1 / 40 / (j : ℝ) ^ 2 := by
  have hw : w ≠ 0 := by intro h; rw [h] at h1; norm_num at h1
  have hj' : (802 : ℝ) ≤ j := by exact_mod_cast hj
  have hm : (j : ℂ) ≠ 0 := by exact_mod_cast (show j ≠ 0 by omega)
  have hx : ‖((j : ℂ))⁻¹‖ ≤ 1 / 802 := by
    rw [norm_inv, norm_natCast, one_div]
    exact inv_anti₀ (by norm_num) hj'
  have hN := norm_N2x h1 h2 hx
  have hD := D2_ge h1 hj
  have hL : 0 < (189 / 50) ^ 2 * ((j : ℝ) ^ 12 * DLX) := by have := DLX_pos; positivity
  rw [G2_u w hw (by omega), G2r_eq (I * w) j hm (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith), norm_mul,
    show ‖(I / 8 : ℂ)‖ = 1 / 8 by simp, norm_div, norm_mul, norm_pow, norm_natCast]
  have hS : 0 ≤ 16384 * S + 1 / 802 * PB := by norm_num [S, PB]
  calc 1 / 8 * ((j : ℝ) ^ 10 * ‖N2x (I * w) (j : ℂ)⁻¹‖ / ‖D2 (I * w) j‖)
      ≤ 1 / 8 * ((j : ℝ) ^ 10 * (16384 * S + 1 / 802 * PB) / ((189 / 50) ^ 2 * ((j : ℝ) ^ 12 * DLX))) := by
        gcongr
    _ = (16384 * S + 1 / 802 * PB) / (8 * (189 / 50) ^ 2 * DLX) / (j : ℝ) ^ 2 := by
        have := DLX_pos.ne'
        have : (j : ℝ) ≠ 0 := by positivity
        field_simp
    _ ≤ 1 / 40 / (j : ℝ) ^ 2 := by
        gcongr ?_ / _
        norm_num [S, PB, DLX]

/-! ## The sum -/

theorem tele (J : ℕ) :
    HasSum (fun i : ℕ => 1 / ((J + 1 + i : ℕ) : ℝ) - 1 / ((J + 1 + (i + 1) : ℕ) : ℝ)) (1 / ((J + 1 : ℕ) : ℝ)) := by
  rw [hasSum_iff_tendsto_nat_of_nonneg]
  · have h0 : Tendsto (fun n : ℕ => 1 / ((J + 1 + n : ℕ) : ℝ)) atTop (𝓝 0) :=
      (tendsto_one_div_add_atTop_nhds_zero_nat.comp (tendsto_add_atTop_nat J)).congr fun n => by
        simp only [Function.comp_apply]; push_cast; ring_nf
    have h := tendsto_const_nhds (x := 1 / ((J + 1 : ℕ) : ℝ)) |>.sub h0
    rw [sub_zero] at h
    refine h.congr fun n => ?_
    rw [sum_range_sub' (fun i : ℕ => 1 / ((J + 1 + i : ℕ) : ℝ)) n]
  · intro i
    rw [sub_nonneg]
    gcongr
    omega

/-- **§6.4's remainder bound:** for 3.78 ≤ ω ≤ 3.87 and J ≥ 800, Σ_{j≥J+2} ρ_j G⁽²⁾_j converges with norm at most
C₂/(J+1), C₂ = 1/40. -/
theorem tail_le {w : ℝ} (h1 : 189 / 50 ≤ w) (h2 : w ≤ 387 / 100) {J : ℕ} (hJ : 800 ≤ J) :
    Summable (fun i => rho w (J + 2 + i) * G2 w (J + 2 + i))
      ∧ ‖∑' i, rho w (J + 2 + i) * G2 w (J + 2 + i)‖ ≤ 1 / 40 / (J + 1) := by
  have hg := (tele J).mul_left (1 / 40)
  have hb : ∀ i, ‖rho w (J + 2 + i) * G2 w (J + 2 + i)‖
      ≤ 1 / 40 * (1 / ((J + 1 + i : ℕ) : ℝ) - 1 / ((J + 1 + (i + 1) : ℕ) : ℝ)) := by
    intro i
    rw [norm_mul, norm_rho, one_mul]
    refine (G2_le h1 h2 (by omega)).trans ?_
    have ha : (0 : ℝ) < ((J + 1 + i : ℕ) : ℝ) := by positivity
    rw [show ((J + 1 + (i + 1) : ℕ) : ℝ) = ((J + 1 + i : ℕ) : ℝ) + 1 by push_cast; ring,
      show ((J + 2 + i : ℕ) : ℝ) = ((J + 1 + i : ℕ) : ℝ) + 1 by push_cast; ring]
    set a := ((J + 1 + i : ℕ) : ℝ)
    have key : 1 / (a + 1) ^ 2 ≤ 1 / a - 1 / (a + 1) := by
      rw [div_sub_div _ _ ha.ne' (by positivity), div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith
    calc 1 / 40 / (a + 1) ^ 2 = 1 / 40 * (1 / (a + 1) ^ 2) := by ring
      _ ≤ 1 / 40 * (1 / a - 1 / (a + 1)) := by gcongr
  have hs : Summable (fun i => rho w (J + 2 + i) * G2 w (J + 2 + i)) := Summable.of_norm_bounded hg.summable hb
  refine ⟨hs, ?_⟩
  calc ‖∑' i, rho w (J + 2 + i) * G2 w (J + 2 + i)‖ ≤ ∑' i, ‖rho w (J + 2 + i) * G2 w (J + 2 + i)‖ :=
        norm_tsum_le_tsum_norm (Summable.of_nonneg_of_le (fun _ => norm_nonneg _) hb hg.summable)
    _ ≤ ∑' i, 1 / 40 * (1 / ((J + 1 + i : ℕ) : ℝ) - 1 / ((J + 1 + (i + 1) : ℕ) : ℝ)) :=
        Summable.tsum_le_tsum hb (Summable.of_nonneg_of_le (fun _ => norm_nonneg _) hb hg.summable) hg.summable
    _ = 1 / 40 / (J + 1) := by rw [hg.tsum_eq]; push_cast; ring

/-- **§6.4's ρG sum with two passes:** for 3.78 ≤ ω ≤ 3.87 and J ≥ 800,
Σ_{j≥J} ρ_j G_j = −ρ_J Q_J − ρ_{J+1}Q⁽¹⁾_{J+1} + Σ_{j≥J+2} ρ_j G⁽²⁾_j, the last sum at most (1/40)/(J+1) in norm. -/
theorem sum_rhoG {w : ℝ} (h1 : 189 / 50 ≤ w) (h2 : w ≤ 387 / 100) {J : ℕ} (hJ : 800 ≤ J) :
    Tendsto (fun n => ∑ i ∈ range n, rho w (J + i) * symG w ((J + i : ℕ) : ℂ)) atTop
      (𝓝 (-(rho w J * Q w J) - rho w (J + 1) * Q1 w (J + 1) + ∑' i, rho w (J + 2 + i) * G2 w (J + 2 + i)))
    ∧ ‖∑' i, rho w (J + 2 + i) * G2 w (J + 2 + i)‖ ≤ 1 / 40 / (J + 1) := by
  have hw : w ≠ 0 := by intro h; rw [h] at h1; norm_num at h1
  obtain ⟨hs, hle⟩ := tail_le h1 h2 hJ
  refine ⟨?_, hle⟩
  rw [← tendsto_add_atTop_iff_nat 2]
  have h := (sbp2_tail w hw J).add
    (hs.hasSum.tendsto_sum_nat.const_add (-(rho w J * Q w J) - rho w (J + 1) * Q1 w (J + 1)))
  rw [zero_add] at h
  exact h.congr fun n => sub_add_cancel _ _

/-- At ω = c ω∞ with 0.99 ≤ c ≤ 1.01: the rows ω/ω∞ = 0.99, 1, 1.01 of §6.5 with J = 800 and 1600. -/
theorem sum_rhoG_omega {c : ℝ} (hc1 : 99 / 100 ≤ c) (hc2 : c ≤ 101 / 100) {J : ℕ} (hJ : 800 ≤ J) :
    Tendsto (fun n => ∑ i ∈ range n, rho (c * DSS.Route3.ω) (J + i) * symG (c * DSS.Route3.ω) ((J + i : ℕ) : ℂ))
      atTop (𝓝 (-(rho (c * DSS.Route3.ω) J * Q (c * DSS.Route3.ω) J)
        - rho (c * DSS.Route3.ω) (J + 1) * Q1 (c * DSS.Route3.ω) (J + 1)
        + ∑' i, rho (c * DSS.Route3.ω) (J + 2 + i) * G2 (c * DSS.Route3.ω) (J + 2 + i)))
    ∧ ‖∑' i, rho (c * DSS.Route3.ω) (J + 2 + i) * G2 (c * DSS.Route3.ω) (J + 2 + i)‖ ≤ 1 / 40 / (J + 1) := by
  have h1 := DSS.Route3.ω_ge
  have h2 := DSS.Route3.ω_le
  exact sum_rhoG (by nlinarith) (by nlinarith) hJ

/-! ## Controls -/

/-- Control: D⁽²⁾ needs its factor 4m − 5 (from Q⁽¹⁾(m − 1)): without it `G2r_eq` fails at u = 1, m = 10. -/
theorem control_D2_factor : ¬ G2r 1 10 = (10 : ℂ) ^ 10 * N2x 1 (10 : ℂ)⁻¹ / (D2 1 10 / (4 * 10 - 5)) := by
  rw [G2r_eq 1 10 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)]
  norm_num [N2x, peval2, peval, row0, rowsR, D2]

/-- Control: the second pass divides by ω twice, so no ω-free lower bound on |D⁽²⁾| holds: at ω = 0 it is 0. -/
theorem control_D2_w0 : ¬ ∀ w : ℝ, (189 / 50) ^ 2 * ((802 : ℝ) ^ 12 * DLX) ≤ ‖D2 (I * w) (802 : ℕ)‖ := by
  intro h
  have h0 := h 0
  have := DLX_pos
  simp [D2] at h0
  nlinarith

/-- Control: this file's bound does not give C₂ = 1/40 at J = 200 (it gives 0.0277), so `G2_le` needs j ≥ 802. -/
theorem control_J200 : ¬ (16384 * S + 1 / 202 * pabs2 rowsR (387 / 100) (1 / 202))
    / (8 * (189 / 50) ^ 2 * (16 * (4 - 5 / 202) * (4 - 1 / 202) ^ 2 * (2 * (2 - 1 / 202) * (2 - 2 / 202)
      * (2 - 3 / 202) * (2 - 4 / 202) * (2 - 5 / 202) * (2 - 6 / 202)))) ≤ 1 / 40 := by
  norm_num [pabs2, pabs, rowsR, S]

end

end DSS.DarbouxSigmaC
