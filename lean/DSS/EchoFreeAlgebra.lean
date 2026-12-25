import Mathlib
import DSS.CssConstraint
import DSS.EchoFreeSigns

/-!
# Theorem 1 of notes/NEW_MATH.md: the identities (S1) to (S7) (proof/FORMAL.md row 55; #1329)

Fields c, p, m of x (and b) obey E1–E4 (`DSS/CssConstraint.lean`, `Eqs`) with the momentum constraint M = 0
(`Mc`); there G = (n − 1)(b − 1) is q = ((x − c) p² + (x + c) m²)/x. With W = c/x − 1 (the note's w), the constant
β = ((c − x) p − (c + x) m)/(2x) (the note's b), ψ = W p/β, Q = 2β², κ = Q/(1 − Q) and N = n/(2 (1 − Q)):

* `S1`: β is constant along E1–E4 (from `jet_K`; `hasDerivAt_beta` for fields).
* `S2`: x q′ = (n − 1 + q)(p² + m² − q), with q′ the derivative of q = ((x − c) p² + (x + c) m²)/x.
* `S3`: (W(W + 2) + κ (W + ψ)²) ψ′ = 2N ((1 + W) ψ − W) W′, with W′ and ψ′ the derivatives along the flow, so that
  the plane system is dψ/dW = 2N ((1 + W) ψ − W)/(W(W + 2) + κ (W + ψ)²) where W′ ≠ 0 (`S3`). For fields differentiable
  at x, `S3_fields` says W and ψ have the derivatives `dW` and `dpsi` (`hasDerivAt_W`, and `hasDerivAt_beta`: β is
  constant) and gives the same identity.
* `S4`: q W (W + 2) = 2β² (2W (1 − ψ) − ψ²) and (1 − q) W (W + 2) = (1 − Q)(W (W + 2) + κ (W + ψ)²) (`S4a`, `S4b`);
  with q > 0, W > 0 the first gives ψ² < 2W (1 − ψ) (`S4_ineq`).
* `S5`: the fast curve w = g s²: the s² coefficient of F − 2 g s G is 2g + κ − 4N g, so g = κ/(4N − 2), and
  κ/(4N − 2) < 1/2 (`S5_expand`, `S5_root`, `S5_lt_half`).
* `S7`: the formal series ψ = Σ a_j w^j solves the plane system to the order j exactly when a_1 = N/(N − 1) and
  2 (N − j) a_j = R_j (`coeff_ser`, `coeff_ser_echoA`), R_j of `DSS/EchoFreeSigns.lean`.
* S6 is `DSS.EchoFreeSigns.S6`.

Identities of the real numbers at a point (jets: values and derivatives as independent numbers, E1–E4 as hypotheses),
as in `DSS/CssConstraint.lean`. Not in Lean: that E1–E4 are the Einstein–scalar equations. Controls, false at a point
that satisfies E1–E4 and M = 0 (`point_eqs`, `point_M`): S3 with N in place of 2N, S2 with q in place of n − 1 + q, and S7
with the sign of 2N flipped in the a_(j−1) term (`S3_control`, `S2_control`, `S7_control`).
-/

namespace DSS.EchoFreeAlgebra

open DSS.CssConstraint PowerSeries

noncomputable section

/-- q = ((x − c) p² + (x + c) m²)/x. -/
def qq (x c p m : ℝ) : ℝ := ((x - c) * p ^ 2 + (x + c) * m ^ 2) / x

/-- The derivative of q along fields with derivatives c′, p′, m′. -/
def dqq (x c p m c' p' m' : ℝ) : ℝ :=
  ((1 - c') * p ^ 2 + 2 * (x - c) * p * p' + (1 + c') * m ^ 2 + 2 * (x + c) * m * m') / x
    - ((x - c) * p ^ 2 + (x + c) * m ^ 2) / x ^ 2

/-- β = ((c − x) p − (c + x) m)/(2x). -/
def beta (x c p m : ℝ) : ℝ := ((c - x) * p - (c + x) * m) / (2 * x)

/-- W = c/x − 1. -/
def W (x c : ℝ) : ℝ := c / x - 1

/-- The derivative of W. -/
def dW (x c c' : ℝ) : ℝ := (c' * x - c) / x ^ 2

/-- ψ = W p/β. -/
def psi (x c p m : ℝ) : ℝ := W x c * p / beta x c p m

/-- The derivative of ψ with β constant. -/
def dpsi (x c p m c' p' : ℝ) : ℝ := (dW x c c' * p + W x c * p') / beta x c p m

/-- Q = 2β². -/
def QQ (x c p m : ℝ) : ℝ := 2 * beta x c p m ^ 2

/-- κ = Q/(1 − Q). -/
def kappa (x c p m : ℝ) : ℝ := QQ x c p m / (1 - QQ x c p m)

/-- N = n/(2 (1 − Q)). -/
def NN (n x c p m : ℝ) : ℝ := n / (2 * (1 - QQ x c p m))

/-- β is K/2. -/
theorem beta_eq (x c p m : ℝ) (hx : x ≠ 0) : beta x c p m = Kc x c p m / 2 := by
  unfold beta Kc; field_simp; ring

/-- **S1.** β has derivative 0 along E1–E4 (`jet_K` for K = 2β). -/
theorem S1 {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0) (h1 : x - c ≠ 0)
    (h2 : x + c ≠ 0) : dKc x c p m c' p' m' / 2 = 0 := by
  rw [jet_K h hx h1 h2]; simp

/-- The constraint M = 0 says G = (n − 1)(b − 1) is q. -/
theorem G_eq {n x b c p m : ℝ} (hx : x ≠ 0) (hM : Mc n x b c p m = 0) : (n - 1) * (b - 1) = qq x c p m := by
  unfold Mc at hM; unfold qq; field_simp at hM ⊢; linarith [hM]

/-- E1, E3, E4 with the constraint, solved for the derivatives. -/
theorem derivs {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0) (h1 : x - c ≠ 0)
    (h2 : x + c ≠ 0) (hM : Mc n x b c p m = 0) :
    c' = c * qq x c p m / x ∧
    p' = (c * qq x c p m * p - c * p + n / 2 * c * (p + m)) / (x * (x - c)) ∧
    m' = (-(c * qq x c p m) * m + c * m - n / 2 * c * (p + m)) / (x * (x + c)) := by
  have hG := G_eq hx hM
  refine ⟨?_, ?_, ?_⟩
  · have := h.e1
    rw [show (n - 1) * c * (b - 1) = c * ((n - 1) * (b - 1)) by ring, hG] at this
    field_simp; linarith
  · have := h.e3
    rw [show (n - 1) * c * (b - 1) * p = c * ((n - 1) * (b - 1)) * p by ring, hG] at this
    field_simp; linarith
  · have := h.e4
    rw [show -((n - 1) * c * (b - 1)) * m = -(c * ((n - 1) * (b - 1))) * m by ring, hG] at this
    field_simp; linarith

/-- **S2.** x q′ = (n − 1 + q)(p² + m² − q), q′ the derivative of q = ((x − c) p² + (x + c) m²)/x. -/
theorem S2 {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0) (h1 : x - c ≠ 0)
    (h2 : x + c ≠ 0) (hM : Mc n x b c p m = 0) :
    x * dqq x c p m c' p' m' = (n - 1 + qq x c p m) * (p ^ 2 + m ^ 2 - qq x c p m) := by
  obtain ⟨hc, hp, hm⟩ := derivs h hx h1 h2 hM
  subst hc hp hm
  unfold dqq qq
  field_simp
  ring

/-- **S3.** The plane system: along E1–E4 with M = 0, (W (W + 2) + κ (W + ψ)²) ψ′ = 2N ((1 + W) ψ − W) W′. -/
theorem S3 {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0) (h1 : x - c ≠ 0)
    (h2 : x + c ≠ 0) (hM : Mc n x b c p m = 0) (hβ : beta x c p m ≠ 0) (hQ : 1 - QQ x c p m ≠ 0) :
    (W x c * (W x c + 2) + kappa x c p m * (W x c + psi x c p m) ^ 2) * dpsi x c p m c' p' =
      2 * NN n x c p m * ((1 + W x c) * psi x c p m - W x c) * dW x c c' := by
  obtain ⟨hc, hp, hm'⟩ := derivs h hx h1 h2 hM
  subst hc hp hm'
  clear h hM
  simp only [kappa, NN, dpsi, dW, psi, QQ] at *
  have hbdef : beta x c p m = ((c - x) * p - (c + x) * m) / (2 * x) := rfl
  generalize beta x c p m = β at *
  have h2' : c + x ≠ 0 := by rwa [add_comm]
  have hm : m = ((c - x) * p - 2 * x * β) / (c + x) := by rw [hbdef]; field_simp; ring
  subst hm
  unfold qq W
  field_simp
  ring

/-- **S4 (a).** q W (W + 2) = 2β² (2W (1 − ψ) − ψ²), an identity of x, c, p, m with β ≠ 0. -/
theorem S4a {x c p m : ℝ} (hx : x ≠ 0) (hβ : beta x c p m ≠ 0) :
    qq x c p m * (W x c * (W x c + 2)) =
      2 * beta x c p m ^ 2 * (2 * W x c * (1 - psi x c p m) - psi x c p m ^ 2) := by
  have hpsi : psi x c p m * beta x c p m = W x c * p := by unfold psi; field_simp
  have key : qq x c p m * (W x c * (W x c + 2)) =
      4 * beta x c p m ^ 2 * W x c - 4 * beta x c p m * W x c ^ 2 * p - 2 * W x c ^ 2 * p ^ 2 := by
    unfold qq W beta; field_simp; ring
  have e : 2 * beta x c p m ^ 2 * (2 * W x c * (1 - psi x c p m) - psi x c p m ^ 2) =
      4 * beta x c p m ^ 2 * W x c - 4 * beta x c p m * W x c * (psi x c p m * beta x c p m)
        - 2 * (psi x c p m * beta x c p m) ^ 2 := by ring
  rw [key, e, hpsi]; ring

/-- **S4 (b).** (1 − q) W (W + 2) = (1 − Q)(W (W + 2) + κ (W + ψ)²), with Q = 2β² ≠ 1. -/
theorem S4b {x c p m : ℝ} (hx : x ≠ 0) (hβ : beta x c p m ≠ 0) (hQ : 1 - QQ x c p m ≠ 0) :
    (1 - qq x c p m) * (W x c * (W x c + 2)) =
      (1 - QQ x c p m) * (W x c * (W x c + 2) + kappa x c p m * (W x c + psi x c p m) ^ 2) := by
  have h := S4a hx hβ
  have hk : (1 - QQ x c p m) * kappa x c p m = QQ x c p m := by unfold kappa; field_simp
  have e : (1 - QQ x c p m) * (W x c * (W x c + 2) + kappa x c p m * (W x c + psi x c p m) ^ 2) =
      (1 - QQ x c p m) * (W x c * (W x c + 2)) + QQ x c p m * (W x c + psi x c p m) ^ 2 := by
    rw [show (1 - QQ x c p m) * (W x c * (W x c + 2) + kappa x c p m * (W x c + psi x c p m) ^ 2) =
      (1 - QQ x c p m) * (W x c * (W x c + 2)) + ((1 - QQ x c p m) * kappa x c p m) *
        (W x c + psi x c p m) ^ 2 by ring, hk]
  rw [e]
  unfold QQ at *
  nlinarith [h]

/-- **S4's inequality.** If q > 0 and W > 0, then ψ² < 2W (1 − ψ). -/
theorem S4_ineq {x c p m : ℝ} (hx : x ≠ 0) (hβ : beta x c p m ≠ 0) (hq : 0 < qq x c p m)
    (hW : 0 < W x c) : psi x c p m ^ 2 < 2 * W x c * (1 - psi x c p m) := by
  have h := S4a hx hβ
  have hb : 0 < 2 * beta x c p m ^ 2 := by positivity
  have hl : 0 < qq x c p m * (W x c * (W x c + 2)) := by
    apply mul_pos hq; apply mul_pos hW; linarith
  rw [h] at hl
  have := (pos_of_mul_pos_right hl hb.le)
  linarith

/-- **S5.** The fast curve w = g s²: F(g s², s) − 2 g s G(g s², s) with F = w(w + 2) + κ (w + s)² and
G = 2N ((1 + w) s − w) has the s² coefficient 2g + κ − 4N g and the s³ and s⁴ terms below. -/
theorem S5_expand (g s κ N : ℝ) :
    ((g * s ^ 2) * (g * s ^ 2 + 2) + κ * (g * s ^ 2 + s) ^ 2) -
        2 * g * s * (2 * N * ((1 + g * s ^ 2) * s - g * s ^ 2)) =
      (2 * g + κ - 4 * N * g) * s ^ 2 + (2 * κ * g + 4 * N * g ^ 2) * s ^ 3 +
        (g ^ 2 + κ * g ^ 2 - 4 * N * g ^ 2) * s ^ 4 := by
  ring

/-- The s² coefficient vanishes exactly at g = κ/(4N − 2). -/
theorem S5_root {κ N g : ℝ} (hN : 4 * N - 2 ≠ 0) : 2 * g + κ - 4 * N * g = 0 ↔ g = κ / (4 * N - 2) := by
  rw [eq_div_iff hN]; constructor <;> intro h <;> linarith

/-- κ/(4N − 2) < 1/2 for κ = 2N/n − 1, n > 1, N > 1/2: 1/2 − κ/(4N − 2) = N (n − 1)/(n (2N − 1)). -/
theorem S5_lt_half {n N : ℝ} (hn : 1 < n) (hN : 1 / 2 < N) :
    EchoFreeSigns.kap n N / (4 * N - 2) < 1 / 2 ∧
      1 / 2 - EchoFreeSigns.kap n N / (4 * N - 2) = N * (n - 1) / (n * (2 * N - 1)) := by
  have h1 : 0 < n := by linarith
  have h2 : 0 < 2 * N - 1 := by linarith
  have h3 : 4 * N - 2 ≠ 0 := by linarith
  have e : 1 / 2 - EchoFreeSigns.kap n N / (4 * N - 2) = N * (n - 1) / (n * (2 * N - 1)) := by
    have h4 : 4 * N - 2 = 2 * (2 * N - 1) := by ring
    unfold EchoFreeSigns.kap; rw [h4]; field_simp; ring
  refine ⟨?_, e⟩
  have : 0 < N * (n - 1) / (n * (2 * N - 1)) := by
    have : 0 < N := by linarith
    have : 0 < n - 1 := by linarith
    positivity
  linarith

/-! ### The plane system for differentiable fields -/

theorem hasDerivAt_W {x : ℝ} {c : ℝ → ℝ} {c' : ℝ} (hc : HasDerivAt c c' x) (hx : x ≠ 0) :
    HasDerivAt (fun y => W y (c y)) (dW x (c x) c') x := by
  have h := (hc.div (hasDerivAt_id' x) hx).sub_const 1
  exact h.congr_deriv (by unfold dW; ring)

/-- β is constant along E1–E4: its derivative is 0 (S1, for fields). -/
theorem hasDerivAt_beta {n x : ℝ} {b c p m : ℝ → ℝ} {b' c' p' m' : ℝ}
    (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x)
    (h : Eqs n x (b x) (c x) (p x) (m x) b' c' p' m') (hx : x ≠ 0) (h1 : x - c x ≠ 0) (h2 : x + c x ≠ 0) :
    HasDerivAt (fun y => beta y (c y) (p y) (m y)) 0 x := by
  have hK := hasDerivAt_Kc (n := n) (b := b) hc hp hm h hx h1 h2
  have h3 := hK.div_const 2
  rw [zero_div] at h3
  refine h3.congr_of_eventuallyEq ?_
  filter_upwards [eventually_ne_nhds hx] with y hy
  exact beta_eq y (c y) (p y) (m y) hy

/-- **S3 for fields.** If b, c, p, m are differentiable at x ≠ 0 with E1–E4 and M = 0 there (and x ± c, β, 1 − Q
non-zero), then W and ψ have the derivatives `dW`, `dpsi`, and (W (W + 2) + κ (W + ψ)²) ψ′ = 2N ((1 + W) ψ − W) W′. -/
theorem S3_fields {n x : ℝ} {b c p m : ℝ → ℝ} {b' c' p' m' : ℝ}
    (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x)
    (h : Eqs n x (b x) (c x) (p x) (m x) b' c' p' m') (hx : x ≠ 0) (h1 : x - c x ≠ 0) (h2 : x + c x ≠ 0)
    (hM : Mc n x (b x) (c x) (p x) (m x) = 0) (hβ : beta x (c x) (p x) (m x) ≠ 0)
    (hQ : 1 - QQ x (c x) (p x) (m x) ≠ 0) :
    HasDerivAt (fun y => W y (c y)) (dW x (c x) c') x ∧
    HasDerivAt (fun y => psi y (c y) (p y) (m y)) (dpsi x (c x) (p x) (m x) c' p') x ∧
    (W x (c x) * (W x (c x) + 2) + kappa x (c x) (p x) (m x) * (W x (c x) + psi x (c x) (p x) (m x)) ^ 2) *
        dpsi x (c x) (p x) (m x) c' p' =
      2 * NN n x (c x) (p x) (m x) * ((1 + W x (c x)) * psi x (c x) (p x) (m x) - W x (c x)) * dW x (c x) c' := by
  have hW := hasDerivAt_W hc hx
  have hbeta := hasDerivAt_beta hc hp hm h hx h1 h2
  refine ⟨hW, ?_, S3 h hx h1 h2 hM hβ hQ⟩
  have h3 := ((hW.mul hp).div hbeta hβ)
  exact h3.congr_deriv (by unfold dpsi; field_simp; ring)

/-! ### S7: the series -/

open PowerSeries in
/-- The series ψ = Σ a_j w^j. -/
def ser (a : ℕ → ℝ) : PowerSeries ℝ := PowerSeries.mk a

open PowerSeries in
/-- The plane system's residual (w(w + 2) + κ (w + ψ)²) ψ′ − 2N ((1 + w) ψ − w) as a formal series. -/
def Eser (n N : ℝ) (a : ℕ → ℝ) : PowerSeries ℝ :=
  (X * (X + 2) + C (EchoFreeSigns.kap n N) * (X + ser a) ^ 2) * d⁄dX (ser a)
    - C (2 * N) * ((1 + X) * ser a - X)

open PowerSeries in
theorem coeff_ser_eq (a : ℕ → ℝ) (n : ℕ) : coeff n (ser a) = a n := coeff_mk n a

open PowerSeries in
theorem coeff_X_add_ser (a : ℕ → ℝ) (i : ℕ) : coeff i (X + ser a : PowerSeries ℝ) = EchoFreeSigns.tt a i := by
  simp [ser, EchoFreeSigns.tt, coeff_X, add_comm]

open PowerSeries in
theorem coeff_sq {a : ℕ → ℝ} (ha0 : a 0 = 0) (m : ℕ) :
    coeff m ((X + ser a) ^ 2) = EchoFreeSigns.sq2 a m := by
  rw [pow_two, coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  simp only [coeff_X_add_ser]
  unfold EchoFreeSigns.sq2
  symm
  apply Finset.sum_subset
  · intro i hi
    simp only [Finset.mem_Ioo, Finset.mem_range] at hi ⊢
    omega
  · intro i hi hni
    simp only [Finset.mem_range, Finset.mem_Ioo] at hi hni
    have : i = 0 ∨ i = m := by omega
    rcases this with rfl | rfl <;> simp [EchoFreeSigns.tt, ha0]

open PowerSeries in
theorem coeff_cub {a : ℕ → ℝ} (ha0 : a 0 = 0) (j : ℕ) :
    coeff j ((X + ser a) ^ 2 * d⁄dX (ser a)) = EchoFreeSigns.cub a j := by
  rw [coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  simp only [coeff_sq ha0, coeff_derivative, coeff_ser_eq]
  unfold EchoFreeSigns.cub
  symm
  rw [← Finset.sum_subset (s₁ := Finset.Icc 2 j) (s₂ := Finset.range (j.succ)) ?_ ?_]
  · refine Finset.sum_congr rfl fun m hm => ?_
    rw [Finset.mem_Icc] at hm
    have : ((j - m : ℕ) : ℝ) + 1 = ((j - m + 1 : ℕ) : ℝ) := by push_cast; ring
    rw [this]; ring
  · intro m hm
    simp only [Finset.mem_Icc, Finset.mem_range] at hm ⊢
    omega
  · intro m hm hnm
    simp only [Finset.mem_range, Finset.mem_Icc] at hm hnm
    have : m = 0 ∨ m = 1 := by omega
    have e1 : Finset.Ioo 0 1 = ∅ := by decide
    rcases this with rfl | rfl <;> simp [EchoFreeSigns.sq2, e1]

open PowerSeries in
theorem Eser_eq (n N : ℝ) (a : ℕ → ℝ) :
    Eser n N a = X * (X * d⁄dX (ser a)) + 2 * (X * d⁄dX (ser a))
      + C (EchoFreeSigns.kap n N) * ((X + ser a) ^ 2 * d⁄dX (ser a))
      - C (2 * N) * ser a - C (2 * N) * (X * ser a) + C (2 * N) * X := by
  unfold Eser; ring

open PowerSeries in
/-- **S7.** The coefficients of the residual: order 0 vanishes, order 1 is 2 (1 − N) a_1 + 2N and order j ≥ 2 is
2 (j − N) a_j + (j − 1 − 2N) a_(j−1) + κ [w^j] (w + ψ)² ψ′. -/
theorem coeff_ser {n N : ℝ} {a : ℕ → ℝ} (ha0 : a 0 = 0) :
    coeff 0 (Eser n N a) = 0 ∧ coeff 1 (Eser n N a) = 2 * (1 - N) * a 1 + 2 * N ∧
      ∀ j : ℕ, 2 ≤ j → coeff j (Eser n N a) =
        2 * ((j : ℝ) - N) * a j + ((j : ℝ) - 1 - 2 * N) * a (j - 1) +
          EchoFreeSigns.kap n N * EchoFreeSigns.cub a j := by
  have hc : ∀ j, coeff j ((X + ser a) ^ 2 * d⁄dX (ser a)) = EchoFreeSigns.cub a j := coeff_cub ha0
  refine ⟨?_, ?_, ?_⟩
  · rw [Eser_eq]
    have h0 : EchoFreeSigns.cub a 0 = 0 := by simp [EchoFreeSigns.cub]
    simp only [map_add, map_sub, coeff_C_mul, coeff_ofNat_mul, hc, coeff_zero_X_mul,
      coeff_ser_eq, coeff_zero_X, h0, ha0]
    ring
  · rw [Eser_eq]
    have h1 : EchoFreeSigns.cub a 1 = 0 := by simp [EchoFreeSigns.cub]
    simp only [map_add, map_sub, coeff_C_mul, coeff_ofNat_mul, hc, coeff_succ_X_mul, coeff_zero_X_mul,
      coeff_derivative, coeff_ser_eq, coeff_X, h1, ha0]
    norm_num
    ring
  · intro j hj
    obtain ⟨i, rfl⟩ : ∃ i, j = i + 2 := ⟨j - 2, by omega⟩
    rw [Eser_eq]
    simp only [map_add, map_sub, coeff_C_mul, coeff_ofNat_mul, hc, coeff_succ_X_mul, coeff_derivative,
      coeff_ser_eq, coeff_X]
    norm_num
    ring

open PowerSeries in
/-- The sequence `echoA` solves the plane system formally at every order other than N. -/
theorem coeff_ser_echoA {n N : ℝ} (hN : N ≠ 1) (j : ℕ) (hj : (j : ℝ) ≠ N) :
    coeff j (Eser n N (EchoFreeSigns.echoA n N)) = 0 := by
  obtain ⟨h0, h1, hg⟩ := coeff_ser (n := n) (N := N) (EchoFreeSigns.echoA_zero n N)
  match j with
  | 0 => exact h0
  | 1 =>
    rw [h1, EchoFreeSigns.echoA_one]
    have : N - 1 ≠ 0 := sub_ne_zero.2 hN
    field_simp; ring
  | j + 2 =>
    rw [hg _ (by omega)]
    have := EchoFreeSigns.echoA_spec n N (j := j + 2) (by omega) (Ne.symm hj)
    unfold EchoFreeSigns.Rj at this
    push_cast at this ⊢
    linarith

/-! ### Controls -/

/-- The point x = 1, c = 2, p = 1, m = 0, b = 1/2 at n = 3 satisfies E1–E4 with M = 0 (derivatives b′ = 1, c′ = −2,
p′ = 1, m′ = −1), with β = 1/2 and Q = 1/2. -/
theorem point_eqs : Eqs 3 1 (1 / 2) 2 1 0 1 (-2) 1 (-1) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

theorem point_M : Mc 3 1 (1 / 2) 2 1 0 = 0 := by norm_num [Mc]

/-- Control (`no_echo_proof.py --mutate=eq` in spirit): S3 with N in place of 2N is false at that point. -/
theorem S3_control : ¬ ∀ {n x b c p m b' c' p' m' : ℝ}, Eqs n x b c p m b' c' p' m' → x ≠ 0 → x - c ≠ 0 →
    x + c ≠ 0 → Mc n x b c p m = 0 → beta x c p m ≠ 0 → 1 - QQ x c p m ≠ 0 →
    (W x c * (W x c + 2) + kappa x c p m * (W x c + psi x c p m) ^ 2) * dpsi x c p m c' p' =
      NN n x c p m * ((1 + W x c) * psi x c p m - W x c) * dW x c c' := by
  intro h
  have := h point_eqs (by norm_num) (by norm_num) (by norm_num) point_M
    (by norm_num [beta]) (by norm_num [QQ, beta])
  norm_num [W, kappa, QQ, beta, psi, dpsi, dW, NN] at this

/-- Control: S2 with q in place of n − 1 + q is false at that point. -/
theorem S2_control : ¬ ∀ {n x b c p m b' c' p' m' : ℝ}, Eqs n x b c p m b' c' p' m' → x ≠ 0 → x - c ≠ 0 →
    x + c ≠ 0 → Mc n x b c p m = 0 →
    x * dqq x c p m c' p' m' = qq x c p m * (p ^ 2 + m ^ 2 - qq x c p m) := by
  intro h
  have := h point_eqs (by norm_num) (by norm_num) (by norm_num) point_M
  norm_num [dqq, qq] at this

/-- Control: S7 with the sign of 2N flipped in the (j − 1 − 2N) a_(j−1) term is false for ψ = w, N = 1, n = 2. -/
theorem S7_control : ¬ ∀ {n N : ℝ} {a : ℕ → ℝ}, a 0 = 0 → coeff 2 (Eser n N a) =
    2 * (((2 : ℕ) : ℝ) - N) * a 2 + (((2 : ℕ) : ℝ) - 1 + 2 * N) * a (2 - 1) +
      EchoFreeSigns.kap n N * EchoFreeSigns.cub a 2 := by
  intro h
  have ha : (fun j : ℕ => if j = 1 then (1 : ℝ) else 0) 0 = 0 := by simp
  have h1 := h (n := 2) (N := 1) (a := fun j : ℕ => if j = 1 then (1 : ℝ) else 0) ha
  have h2 := (coeff_ser (n := 2) (N := 1) (a := fun j : ℕ => if j = 1 then (1 : ℝ) else 0) ha).2.2 2 le_rfl
  rw [h1] at h2
  norm_num [EchoFreeSigns.kap] at h2

end

end DSS.EchoFreeAlgebra
