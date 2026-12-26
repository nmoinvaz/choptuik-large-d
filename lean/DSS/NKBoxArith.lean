import DSS.NKBoxStep
import DSS.NKFieldWF
import Mathlib.Analysis.Real.Pi.Bounds

/-!
# The arithmetic the stored box numbers go through (proof/A_all.md §7; proof/FORMAL.md row 75; #1329)

Three statements that a generated file of numbers (`lean/tools/gen_nk_box_numbers.py`) instantiates:

* `ezFactor_ge`: a rational lower bound `cosLow θ k` of `cos(πd/(2N))`, by `cos` at the small angle `θ` (the seed
  `1 − θ²/2 − 5θ⁴/96` is `Real.cos_bound`) and `k` doublings `c ↦ 2c² − 1`.
* `box_bound`: **the nodes bound the box with rational constants**: `f` analytic on the ellipse `Ell ϱ`, bounded by `B`
  there, with `‖f(x_j)‖ ≤ m` at the zeros of `T_N`, and `c ≤ cos(πd/(2N))`, `2Bϱ^{-d}/(ϱ−1) ≤ ε` give
  `‖f(x)‖ ≤ (m + ε)/c + ε` on `[−1, 1]` (`d < N`).
* `qb_le_rat`: the Lipschitz constant `qb` of `NKFieldWF` is at most the same expression with `ν = exp(ρε₁)` replaced by
  `1/(1 − ρε₁)`, a rational when `ρ`, `ε₁` are.

What stays a hypothesis: the analyticity of the column in a complex `e` and its bound `B` on the ellipse; the values at the
nodes (the program's, at nodes rounded to `2⁻³⁰`, not the exact zeros of `T_N`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKBoxArith

open DSS.NKNodes DSS.NKCheb DSS.NKAlgebra

/-- One doubling of the angle: `cos 2θ = 2cos²θ − 1`. -/
def cosStep (c : ℚ) : ℚ := 2 * c ^ 2 - 1

/-- A lower bound of `cos θ` for `|θ| ≤ 1`. -/
def cosSeed (θ : ℚ) : ℚ := 1 - θ ^ 2 / 2 - 5 * θ ^ 4 / 96

/-- A lower bound of `cos(2^k θ)`. -/
def cosLow (θ : ℚ) : ℕ → ℚ
  | 0 => cosSeed θ
  | k + 1 => cosStep (cosLow θ k)

theorem cosSeed_le {θ : ℝ} (h : |θ| ≤ 1) : 1 - θ ^ 2 / 2 - 5 * θ ^ 4 / 96 ≤ Real.cos θ := by
  have h1 := (abs_le.1 (Real.cos_bound h)).1
  have h2 : |θ| ^ 4 = θ ^ 4 := by
    rw [show (4 : ℕ) = 2 * 2 from rfl, pow_mul, pow_mul, sq_abs]
  rw [h2] at h1
  linarith

theorem cosLow_le {θ : ℚ} (h1 : |(θ : ℝ)| ≤ 1) (k : ℕ) :
    (∀ j ≤ k, 0 ≤ cosLow θ j) → (cosLow θ k : ℝ) ≤ Real.cos (2 ^ k * (θ : ℝ)) := by
  induction k with
  | zero =>
    intro _
    have := cosSeed_le h1
    simpa [cosLow, cosSeed] using this
  | succ k ih =>
    intro h
    have ih' := ih (fun j hj => h j (by omega))
    have h0 : 0 ≤ (cosLow θ k : ℝ) := by exact_mod_cast h k (by omega)
    have e1 : (2 : ℝ) ^ (k + 1) * (θ : ℝ) = 2 * (2 ^ k * (θ : ℝ)) := by ring
    rw [e1, Real.cos_two_mul]
    have : (cosLow θ (k + 1) : ℝ) = 2 * (cosLow θ k : ℝ) ^ 2 - 1 := by
      simp [cosLow, cosStep]
    rw [this]
    nlinarith [mul_le_mul ih' ih' h0 (h0.trans ih')]

/-- **A rational lower bound of `ezFactor N d = cos(πd/(2N))`**, for `d < N`: `θ` is a rational with `π d/(2N) ≤ 2^k θ ≤ 3`
(checked with `π < 3.1416`) and `0 ≤ θ ≤ 1`. -/
theorem ezFactor_ge {N d k : ℕ} (hN : 0 < N) {θ : ℚ} (hθ0 : 0 ≤ θ) (hθ1 : θ ≤ 1)
    (hpi : (31416 / 10000 : ℚ) * d / (2 * N) ≤ 2 ^ k * θ) (hθ3 : (2 : ℚ) ^ k * θ ≤ 3)
    (hpos : ∀ j ≤ k, 0 ≤ cosLow θ j) : (cosLow θ k : ℝ) ≤ ezFactor N d := by
  have h1 : |(θ : ℝ)| ≤ 1 := by
    rw [abs_of_nonneg (by exact_mod_cast hθ0)]; exact_mod_cast hθ1
  have h2 := cosLow_le h1 k hpos
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hpi' : Real.pi * d / (2 * N) ≤ 2 ^ k * (θ : ℝ) := by
    have h3 : ((31416 / 10000 : ℚ) * d / (2 * N) : ℝ) ≤ 2 ^ k * (θ : ℝ) := by exact_mod_cast hpi
    refine le_trans ?_ h3
    push_cast
    rw [div_le_div_iff_of_pos_right (by positivity)]
    have := Real.pi_lt_d4
    have hd0 : (0 : ℝ) ≤ d := Nat.cast_nonneg d
    nlinarith
  have hθ3' : (2 : ℝ) ^ k * (θ : ℝ) ≤ 3 := by exact_mod_cast hθ3
  refine h2.trans ?_
  unfold ezFactor
  exact Real.cos_le_cos_of_nonneg_of_le_pi (by positivity) (by linarith [Real.pi_gt_three]) hpi'

/-- **The nodes bound the box with rational constants** (`d < N`, `c ≤ cos(πd/(2N))`, `ε` above `2Bϱ^{-d}/(ϱ−1)`). -/
theorem box_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {N d : ℕ} (hN : 0 < N)
    (hd : d < N) {f : ℂ → V} {ϱ B m c ε : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) (hnode : ∀ j < N, ‖f (node N j : ℂ)‖ ≤ m) (hc0 : 0 < c) (hc : c ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) : ‖f (x : ℂ)‖ ≤ (m + ε) / c + ε := by
  have hEZ : EhlichZellerWith N d c := fun cf M hM y hy => by
    have := DSS.NKSzego.ehlichZeller_sharp hN hd cf M hM y hy
    exact le_trans (mul_le_mul_of_nonneg_left hc (abs_nonneg _)) this
  have h := DSS.NKCheb.nodes_to_box_ellipse hEZ hc0 hϱ hf hB hnode hx
  refine h.trans ?_
  have h1 : (m + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) / c ≤ (m + ε) / c :=
    div_le_div_of_nonneg_right (by linarith) hc0.le
  linarith

theorem exp_le_inv {x : ℝ} (h0 : 0 ≤ x) (h1 : x < 1) : Real.exp x ≤ 1 / (1 - x) :=
  Real.exp_bound_div_one_sub_of_interval h0 h1

/-- `qb` with `exp(ρε)` replaced by `1/(1 − ρε)`. -/
def qbRat (ρ e K Wb Zb Pb Eb ε : ℚ) : ℚ :=
  (1 + e / (1 - e) * ρ * Eb) * (1 / 2 * e * ρ * K * (1 / (1 - ρ * ε)) * Zb * Wb) + e / (1 - e) * ρ * (Pb + 2 * Eb)

/-- **`qb` is at most its rational majorant** (all constants nonnegative, `0 ≤ e < 1`, `ρε < 1`). -/
theorem qb_le_rat {ρ : ℚ} [Fact (0 < (ρ : ℝ))] {e K Wb Zb Pb Eb ε : ℚ} (he : 0 ≤ e) (he1 : e < 1) (hK : 0 ≤ K) (hW : 0 ≤ Wb)
    (hZ : 0 ≤ Zb) (_hP : 0 ≤ Pb) (hE : 0 ≤ Eb) (hε : 0 ≤ ε) (hρε : ρ * ε < 1) :
    qb (ρ : ℝ) (e : ℝ) (K : ℝ) (Wb : ℝ) (Zb : ℝ) (Pb : ℝ) (Eb : ℝ) (ε : ℝ) ≤ (qbRat ρ e K Wb Zb Pb Eb ε : ℝ) := by
  have hρ : (0 : ℝ) < ρ := Fact.out
  have he0 : (0 : ℝ) ≤ e := by exact_mod_cast he
  have he1' : (e : ℝ) < 1 := by exact_mod_cast he1
  have hρε' : (ρ : ℝ) * ε < 1 := by exact_mod_cast hρε
  have hx0 : (0 : ℝ) ≤ ρ * ε := by positivity
  have hexp := exp_le_inv hx0 hρε'
  have h1 : (0 : ℝ) ≤ e1 (e : ℝ) := e1_nonneg ⟨he0, he1'⟩
  have hK' : (0 : ℝ) ≤ K := by exact_mod_cast hK
  have hW' : (0 : ℝ) ≤ Wb := by exact_mod_cast hW
  have hZ' : (0 : ℝ) ≤ Zb := by exact_mod_cast hZ
  have hE' : (0 : ℝ) ≤ Eb := by exact_mod_cast hE
  unfold qb
  have : (qbRat ρ e K Wb Zb Pb Eb ε : ℝ) =
      (1 + e1 (e : ℝ) * ρ * Eb) * (1 / 2 * (e : ℝ) * ρ * K * (1 / (1 - (ρ : ℝ) * ε)) * Zb * Wb) +
        e1 (e : ℝ) * ρ * (Pb + 2 * Eb) := by
    unfold qbRat e1
    push_cast
    ring
  rw [this]
  gcongr

/-- **`qb ≤ q` at every `e'` of a box**, from the rational check at the right end `b`: this is the clause
`∀ e' ∈ P, qb ρ e' K Wb Zb Pb Eb ε₁ ≤ q` of `FieldNumsAt`. -/
theorem qb_le_box {ρ : ℝ} [Fact (0 < ρ)] {ρq b K Wb Zb Pb Eb ε q : ℚ} (hρ : ρ = ρq) (hb : b < 1) (hb0 : 0 ≤ b)
    (hK : 0 ≤ K) (hW : 0 ≤ Wb) (hZ : 0 ≤ Zb) (hP : 0 ≤ Pb) (hE : 0 ≤ Eb) (hε : 0 ≤ ε) (hρε : ρq * ε < 1)
    (hq : qbRat ρq b K Wb Zb Pb Eb ε ≤ q) {e' : ℝ} (he0 : 0 ≤ e') (he : e' ≤ (b : ℝ)) :
    qb ρ e' (K : ℝ) (Wb : ℝ) (Zb : ℝ) (Pb : ℝ) (Eb : ℝ) (ε : ℝ) ≤ (q : ℝ) := by
  subst hρ
  have hρpos : (0 : ℝ) < ρq := Fact.out
  have hρq : (0 : ℚ) < ρq := by exact_mod_cast hρpos
  have hb' : (b : ℝ) < 1 := by exact_mod_cast hb
  have h1 := qb_mono (ρ := (ρq : ℝ)) (e := e') (b := (b : ℝ)) (K := (K : ℝ)) (Wb := (Wb : ℝ)) (Zb := (Zb : ℝ))
    (Pb := (Pb : ℝ)) (Eb := (Eb : ℝ)) (ε := (ε : ℝ)) he0 he hb' (by exact_mod_cast hK) (by exact_mod_cast hW)
    (by exact_mod_cast hZ) (by exact_mod_cast hP) (by exact_mod_cast hE)
  have : Fact (0 < (ρq : ℝ)) := ⟨hρpos⟩
  have h2 := qb_le_rat (ρ := ρq) hb0 hb hK hW hZ hP hE hε hρε
  have h3 : (qbRat ρq b K Wb Zb Pb Eb ε : ℝ) ≤ q := by exact_mod_cast hq
  exact h1.trans (h2.trans h3)

end DSS.NKBoxArith
