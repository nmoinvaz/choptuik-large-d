import Mathlib

/-!
# Proposition 1 and Lemma B1(M) of the math paper (#1135)

The outer 1/n expansion of paper/math, section "The 1/n expansion is unobstructed", with ε = 1/n, p = ε^(1/2) P,
m = ε^(1/2) M, S = P + M and Δ_P = P − M. The fields are formal series in ε whose coefficients are polynomials in x
over a commutative algebra R over a field 𝕜 of characteristic 0: R stands for the smooth periodic functions of θ, a
𝕜-linear map `d` of R for ∂_θ, and a 𝕜-linear map `P` of R for the projection P_M. Each equation is multiplied by ε
(and eq:diff by its denominator), so that n − 1 = (1 − ε)/ε appears as 1 − ε. This file proves:

1. existence and uniqueness of the formal solution with the structure of Proposition 1 (S_k even from x², D_k − xK_k
   odd from x³, G_k even with G_k(1) = 0, B_(k+1) even from x²) and every order fixed by `P`, for any `P` that is
   idempotent, commutes with `d` and fixes F and the K_k (`Data.existsUnique_sol`), by the triangular recursion of
   steps (1)–(4) of the paper's proof (`Data.Φ`, `existsUnique_fix`);
2. the harmonic content, step (6): for a ℤ/2 grading of R that `d` and `P` preserve, with F and the K_k odd, the S_k
   and D_k are odd and the G_k and B_k even (`Data.sol_harm`);
3. the symmetry, step (5): P(−x) = M(x) at every order (`Data.sol_sym`);
4. Lemma B1(M): the M-harmonic model of def:Mmodel, written in P and M as the paper writes it, has exactly one such
   solution (`Data.lemmaB1M`, with `Data.eqs_iff_PM` for the passage between (P, M) and (S, Δ_P));
5. Proposition 1: with `P` the identity, eq:sum, eq:diff and eq:E12 have exactly one such solution (`proposition1`);
6. the first orders eq:firstorders: B_2 = 2x²F², G_1 = F²(1 − x²), S_1 = 2x²(F + ω_0 F') and
   D_1 = x³(ω_0² F'' + 3ω_0 F' + 2F − 2F³) + xK_1 (`firstOrders`; D_0 = 2xF, so P_0 = xF, is the ansatz).

Every order is a polynomial in x, so it is regular at the centre and analytic at the light cone, as the paper says.
Nothing constrains F, the ω_k or the K_k, and ω_0 ≠ 0 is not used. Smoothness and periodicity in θ are not used either:
only the linearity of ∂_θ and P_M, and in item 2 the grading.

def:Mmodel projects each product onto the harmonics of its result; here one linear map `P` projects every product.
For odd M take P = P_M on all harmonics (odd |μ| ≤ M and even |μ| ≤ M + 1). On a product of definite harmonic parity
it is the paper's projection, and every product of the model has definite parity once p, m are odd and b, c even.
So the paper's truncated solutions are solutions here, and item 2 shows that the solution here has that parity: the
two uniqueness statements are the same.

Each lemma has a control: a mutated statement proved false at one point.
-/

namespace DSS.Proposition1

open Finset Polynomial

noncomputable section

variable {𝕜 R : Type*} [Field 𝕜] [CommRing R] [Algebra 𝕜 R]

/-! ## 1. Operators on x-polynomials -/

/-- The x-polynomial with coefficients `f j (q_j)`. -/
def mapC (f : ℕ → R → R) (q : R[X]) : R[X] := q.sum fun j a => monomial j (f j a)

theorem coeff_mapC (f : ℕ → R → R) (hf : ∀ j, f j 0 = 0) (q : R[X]) (j : ℕ) :
    (mapC f q).coeff j = f j (q.coeff j) := by
  unfold mapC
  rw [Polynomial.sum_def, Polynomial.finsetSum_coeff]
  simp only [Polynomial.coeff_monomial]
  rw [Finset.sum_ite_eq']
  split_ifs with h
  · rfl
  · rw [Polynomial.notMem_support_iff.mp h, hf]

/-- x ∂_x. -/
def xD (q : R[X]) : R[X] := X * derivative q

theorem coeff_xD (q : R[X]) (j : ℕ) : (xD q).coeff j = j • q.coeff j := by
  unfold xD
  cases j with
  | zero => simp
  | succ n => rw [coeff_X_mul, coeff_derivative, nsmul_eq_mul]; push_cast; ring

/-- A linear map of the coefficient ring applied to every coefficient (∂_θ, the projection P_M). -/
def mapL (L : R →ₗ[𝕜] R) (q : R[X]) : R[X] := mapC (fun _ a => L a) q

@[simp] theorem coeff_mapL (L : R →ₗ[𝕜] R) (q : R[X]) (j : ℕ) :
    (mapL L q).coeff j = L (q.coeff j) :=
  coeff_mapC _ (fun _ => map_zero L) q j

/-- The coefficient `q_j` scaled by `c j ∈ 𝕜`. -/
def scP (c : ℕ → 𝕜) (q : R[X]) : R[X] := mapC (fun j a => c j • a) q

@[simp] theorem coeff_scP (c : ℕ → 𝕜) (q : R[X]) (j : ℕ) :
    (scP c q).coeff j = c j • q.coeff j :=
  coeff_mapC _ (fun _ => smul_zero _) q j

/-- x ∂_x as an additive map. -/
def xDa : R[X] →+ R[X] := AddMonoidHom.mk' xD fun p q => by simp [xD, mul_add]

/-- `mapL L` as an additive map. -/
def mapA (L : R →ₗ[𝕜] R) : R[X] →+ R[X] :=
  AddMonoidHom.mk' (mapL L) fun p q => by ext j; simp

@[simp] theorem xDa_apply (q : R[X]) : xDa q = xD q := rfl

@[simp] theorem mapA_apply (L : R →ₗ[𝕜] R) (q : R[X]) : mapA L q = mapL L q := rfl

variable (𝕜) in
/-- The inverse of `-x ∂_x` on polynomials without constant term, normalized to vanish at x = 1. -/
def Jp (r : R[X]) : R[X] :=
  scP (fun j => -((j : 𝕜)⁻¹)) r - C ((scP (fun j => -((j : 𝕜)⁻¹)) r).eval 1)

variable (𝕜) in
/-- The inverse of `x ∂_x - 1` on polynomials without x¹ term, with x¹ coefficient `K`. -/
def Ip (K : R) (r : R[X]) : R[X] := scP (fun j => ((j : 𝕜) - 1)⁻¹) r + C K * X

theorem eval_Jp (r : R[X]) : (Jp 𝕜 r).eval 1 = 0 := by simp [Jp]

theorem coeff_Ip_one (K : R) (r : R[X]) : (Ip 𝕜 K r).coeff 1 = K := by
  simp [Ip]

theorem xD_Jp [CharZero 𝕜] (r : R[X]) (h : r.coeff 0 = 0) : -xD (Jp 𝕜 r) = r := by
  ext j
  simp only [coeff_neg, coeff_xD, Jp, coeff_sub, coeff_C, coeff_scP]
  cases j with
  | zero => simp [h]
  | succ n =>
    have hn : ((n + 1 : ℕ) : 𝕜) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.succ_ne_zero n)
    simp only [Nat.succ_ne_zero, ↓reduceIte, sub_zero]
    rw [← Nat.cast_smul_eq_nsmul 𝕜, smul_smul, mul_neg, mul_inv_cancel₀ hn, neg_smul, one_smul,
      neg_neg]

theorem Jp_xD [CharZero 𝕜] (g : R[X]) (h : g.eval 1 = 0) : Jp 𝕜 (-xD g) = g := by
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

theorem sub_smul_one_eq (a : 𝕜) (y : R) : a • y - y = (a - 1) • y := by rw [sub_smul, one_smul]

theorem xD_sub_Ip [CharZero 𝕜] (K : R) (r : R[X]) (h : r.coeff 1 = 0) :
    xD (Ip 𝕜 K r) - Ip 𝕜 K r = r := by
  ext j
  simp only [coeff_sub, coeff_xD, Ip, coeff_add, coeff_scP, coeff_C_mul_X]
  by_cases hj : j = 1
  · subst hj; simp [h]
  · have hj' : (j : 𝕜) - 1 ≠ 0 := by
      rw [sub_ne_zero, ← Nat.cast_one, Ne, Nat.cast_inj]; exact hj
    simp only [hj, ↓reduceIte, add_zero]
    rw [← Nat.cast_smul_eq_nsmul 𝕜, sub_smul_one_eq, smul_smul, mul_inv_cancel₀ hj', one_smul]

theorem Ip_xD_sub [CharZero 𝕜] (K : R) (q : R[X]) (h : q.coeff 1 = K) :
    Ip 𝕜 K (xD q - q) = q := by
  ext j
  simp only [Ip, coeff_add, coeff_scP, coeff_sub, coeff_xD, coeff_C_mul_X]
  by_cases hj : j = 1
  · subst hj; simp [h]
  · have hj' : (j : 𝕜) - 1 ≠ 0 := by
      rw [sub_ne_zero, ← Nat.cast_one, Ne, Nat.cast_inj]; exact hj
    simp only [hj, ↓reduceIte, add_zero]
    rw [← Nat.cast_smul_eq_nsmul 𝕜, sub_smul_one_eq, smul_smul, inv_mul_cancel₀ hj', one_smul]

/-! ## 2. Series in ε with x-polynomial coefficients -/

/-- `R[x][[ε]]`: formal series in ε whose coefficients are x-polynomials over the coefficient ring. -/
abbrev PS (R : Type*) [CommRing R] := PowerSeries R[X]

/-- A map of x-polynomials applied at every order in ε. -/
def cw (L : R[X] → R[X]) (f : PS R) : PS R := PowerSeries.mk fun k => L (PowerSeries.coeff k f)

/-- The same with a map that depends on the order. -/
def cwk (L : ℕ → R[X] → R[X]) (f : PS R) : PS R :=
  PowerSeries.mk fun k => L k (PowerSeries.coeff k f)

@[simp] theorem coeff_cw (L : R[X] → R[X]) (f : PS R) (k : ℕ) :
    PowerSeries.coeff k (cw L f) = L (PowerSeries.coeff k f) := PowerSeries.coeff_mk _ _

@[simp] theorem coeff_cwk (L : ℕ → R[X] → R[X]) (f : PS R) (k : ℕ) :
    PowerSeries.coeff k (cwk L f) = L k (PowerSeries.coeff k f) := PowerSeries.coeff_mk _ _

section cwLemmas

variable (L : R[X] →+ R[X])

theorem cw_add (f g : PS R) : cw L (f + g) = cw L f + cw L g := by ext k; simp
theorem cw_sub (f g : PS R) : cw L (f - g) = cw L f - cw L g := by ext k; simp
theorem cw_neg (f : PS R) : cw L (-f) = -cw L f := by ext k; simp
theorem cw_zero : cw L (0 : PS R) = 0 := by ext k; simp

theorem cw_X_mul (f : PS R) : cw L (PowerSeries.X * f) = PowerSeries.X * cw L f := by
  ext k
  cases k with
  | zero => simp
  | succ n => simp [PowerSeries.coeff_succ_X_mul]

theorem cw_X_pow_mul (n : ℕ) (f : PS R) :
    cw L (PowerSeries.X ^ n * f) = PowerSeries.X ^ n * cw L f := by
  induction n with
  | zero => simp
  | succ n ih => rw [pow_succ', mul_assoc, cw_X_mul, ih, ← mul_assoc, ← pow_succ']

theorem cw_C (q : R[X]) : cw L (PowerSeries.C q) = PowerSeries.C (L q) := by
  ext k; simp only [coeff_cw, PowerSeries.coeff_C]; split_ifs <;> simp

theorem cw_one_sub_X_mul (f : PS R) :
    cw L ((1 - PowerSeries.X) * f) = (1 - PowerSeries.X) * cw L f := by
  rw [sub_mul, one_mul, cw_sub, cw_X_mul, sub_mul, one_mul]

theorem cw_smul (hL : ∀ (a : 𝕜) q, L (a • q) = a • L q) (a : 𝕜) (f : PS R) :
    cw L (a • f) = a • cw L f := by
  ext k; simp [hL]

end cwLemmas

/-! ## 3. Agreement below an order, and recursions that only look below -/

/-- `f` and `g` agree at the orders ε^m, m < n. -/
def Agree (n : ℕ) (f g : PS R) : Prop := ∀ m < n, PowerSeries.coeff m f = PowerSeries.coeff m g

theorem Agree.refl (n : ℕ) (f : PS R) : Agree n f f := fun _ _ => rfl

theorem Agree.add {n : ℕ} {f f' g g' : PS R} (hf : Agree n f f') (hg : Agree n g g') :
    Agree n (f + g) (f' + g') := fun m hm => by simp [hf m hm, hg m hm]

theorem Agree.sub {n : ℕ} {f f' g g' : PS R} (hf : Agree n f f') (hg : Agree n g g') :
    Agree n (f - g) (f' - g') := fun m hm => by simp [hf m hm, hg m hm]

theorem Agree.mul {n : ℕ} {f f' g g' : PS R} (hf : Agree n f f') (hg : Agree n g g') :
    Agree n (f * g) (f' * g') := fun m hm => by
  rw [PowerSeries.coeff_mul, PowerSeries.coeff_mul]
  refine Finset.sum_congr rfl fun p hp => ?_
  have h := Finset.HasAntidiagonal.mem_antidiagonal.mp hp
  rw [hf p.1 (by omega), hg p.2 (by omega)]

theorem Agree.X_mul {n : ℕ} {f f' : PS R} (hf : Agree n f f') :
    Agree (n + 1) (PowerSeries.X * f) (PowerSeries.X * f') := fun m hm => by
  cases m with
  | zero => simp
  | succ m => rw [PowerSeries.coeff_succ_X_mul, PowerSeries.coeff_succ_X_mul, hf m (by omega)]

theorem Agree.cw {n : ℕ} {f f' : PS R} (L : R[X] → R[X]) (hf : Agree n f f') :
    Agree n (cw L f) (cw L f') := fun m hm => by simp [hf m hm]

theorem Agree.cwk {n : ℕ} {f f' : PS R} (L : ℕ → R[X] → R[X]) (hf : Agree n f f') :
    Agree n (cwk L f) (cwk L f') := fun m hm => by simp [hf m hm]

theorem Agree.mono {n m : ℕ} {f f' : PS R} (h : m ≤ n) (hf : Agree n f f') : Agree m f f' :=
  fun k hk => hf k (by omega)

/-- **Triangular recursion.** A map of sequences whose N-th output depends only on the inputs below
N has exactly one fixed point. -/
theorem existsUnique_fix {α : Type*} [Inhabited α] (Φ : (ℕ → α) → ℕ → α)
    (hΦ : ∀ u v N, (∀ m < N, u m = v m) → Φ u N = Φ v N) : ∃! u, Φ u = u := by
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

/-! ## 4. The operators of the equations on series -/

/-- `x ∂_x` at every order in ε. -/
def xd (f : PS R) : PS R := cw xDa f

/-- A linear map of the coefficient ring (∂_θ, or the projection) at every coefficient. -/
def cwm (L : R →ₗ[𝕜] R) (f : PS R) : PS R := cw (mapA L) f

/-- The variable `x` as a series. -/
def xs : PS R := PowerSeries.C X

/-- `ω = Σ_k ω_k ε^k`. -/
def Om (ω : ℕ → 𝕜) : PS R := PowerSeries.mk fun k => C (algebraMap 𝕜 R (ω k))

@[simp] theorem mapL_zero (L : R →ₗ[𝕜] R) : mapL L (0 : R[X]) = 0 := by ext j; simp

theorem mapL_add (L : R →ₗ[𝕜] R) (p q : R[X]) : mapL L (p + q) = mapL L p + mapL L q := by
  ext j; simp

theorem mapL_neg (L : R →ₗ[𝕜] R) (p : R[X]) : mapL L (-p) = -mapL L p := by ext j; simp

theorem mapL_sum (L : R →ₗ[𝕜] R) {ι : Type*} (s : Finset ι) (f : ι → R[X]) :
    mapL L (∑ i ∈ s, f i) = ∑ i ∈ s, mapL L (f i) := map_sum (mapA L) f s

theorem mapL_smul (L : R →ₗ[𝕜] R) (a : 𝕜) (q : R[X]) : mapL L (a • q) = a • mapL L q := by
  ext j; simp

theorem mapL_X_mul (L : R →ₗ[𝕜] R) (q : R[X]) : mapL L (X * q) = X * mapL L q := by
  ext j; cases j with
  | zero => simp
  | succ n => simp [coeff_X_mul]

theorem mapL_C_mul (L : R →ₗ[𝕜] R) (a : 𝕜) (q : R[X]) :
    mapL L (C (algebraMap 𝕜 R a) * q) = C (algebraMap 𝕜 R a) * mapL L q := by
  ext j; simp [← Algebra.smul_def]

theorem mapL_xD (L : R →ₗ[𝕜] R) (q : R[X]) : mapL L (xD q) = xD (mapL L q) := by
  ext j; simp only [coeff_mapL, coeff_xD, map_nsmul]

theorem mapL_mapL (L L' : R →ₗ[𝕜] R) (q : R[X]) : mapL L (mapL L' q) = mapL (L ∘ₗ L') q := by
  ext j; simp

theorem xD_smul (a : 𝕜) (q : R[X]) : xD (a • q) = a • xD q := by
  ext j; simp [coeff_xD, smul_comm]

theorem xD_C (r : R) : xD (C r) = 0 := by simp [xD]

theorem xD_C_mul_X (r : R) : xD (C r * X) = C r * X := by
  unfold xD; rw [derivative_C_mul_X, mul_comm]

section series

theorem xd_add (f g : PS R) : xd (f + g) = xd f + xd g := cw_add _ f g
theorem xd_sub (f g : PS R) : xd (f - g) = xd f - xd g := cw_sub _ f g
theorem xd_neg (f : PS R) : xd (-f) = -xd f := cw_neg _ f
theorem xd_X_mul (f : PS R) : xd (PowerSeries.X * f) = PowerSeries.X * xd f := cw_X_mul _ f
theorem xd_X_pow_mul (n : ℕ) (f : PS R) : xd (PowerSeries.X ^ n * f) = PowerSeries.X ^ n * xd f :=
  cw_X_pow_mul _ n f
theorem xd_C (q : R[X]) : xd (PowerSeries.C q) = PowerSeries.C (xD q) := cw_C _ q
theorem xd_one : xd (1 : PS R) = 0 := by
  rw [← map_one PowerSeries.C, xd_C, ← map_one C, xD_C, map_zero]
theorem xd_smul (a : 𝕜) (f : PS R) : xd (a • f) = a • xd f := cw_smul _ (fun a q => xD_smul a q) a f

variable (L : R →ₗ[𝕜] R)

theorem cwm_add (f g : PS R) : cwm L (f + g) = cwm L f + cwm L g := cw_add _ f g
theorem cwm_sub (f g : PS R) : cwm L (f - g) = cwm L f - cwm L g := cw_sub _ f g
theorem cwm_neg (f : PS R) : cwm L (-f) = -cwm L f := cw_neg _ f
theorem cwm_X_mul (f : PS R) : cwm L (PowerSeries.X * f) = PowerSeries.X * cwm L f := cw_X_mul _ f
theorem cwm_X_pow_mul (n : ℕ) (f : PS R) :
    cwm L (PowerSeries.X ^ n * f) = PowerSeries.X ^ n * cwm L f := cw_X_pow_mul _ n f
theorem cwm_C (q : R[X]) : cwm L (PowerSeries.C q) = PowerSeries.C (mapL L q) := cw_C _ q
theorem cwm_smul (a : 𝕜) (f : PS R) : cwm L (a • f) = a • cwm L f :=
  cw_smul _ (fun a q => mapL_smul L a q) a f

theorem cwm_cwm (L' : R →ₗ[𝕜] R) (f : PS R) : cwm L (cwm L' f) = cwm (L ∘ₗ L') f := by
  ext k; simp [cwm, mapL_mapL]

theorem cwm_xd (f : PS R) : cwm L (xd f) = xd (cwm L f) := by
  ext k; simp [cwm, xd, mapL_xD]

end series

variable (𝕜) in
/-- Series whose coefficients commute with every coefficientwise linear map: polynomials in x and ε
with coefficients in 𝕜, such as `x`, `ω` and `1 - ε`. -/
def Comm (g : PS R) : Prop :=
  ∀ (L : R →ₗ[𝕜] R) (k : ℕ) (q : R[X]),
    mapL L (PowerSeries.coeff k g * q) = PowerSeries.coeff k g * mapL L q

theorem cwm_mul {g : PS R} (hg : Comm 𝕜 g) (L : R →ₗ[𝕜] R) (f : PS R) :
    cwm L (g * f) = g * cwm L f := by
  refine PowerSeries.ext fun k => ?_
  simp only [cwm, coeff_cw, mapA_apply, PowerSeries.coeff_mul]
  rw [← mapA_apply, map_sum]
  exact Finset.sum_congr rfl fun (p : ℕ × ℕ) _ => hg L p.1 _

namespace Comm

theorem one : Comm 𝕜 (1 : PS R) := fun L k q => by
  rw [PowerSeries.coeff_one]; split_ifs <;> simp

theorem X : Comm 𝕜 (PowerSeries.X : PS R) := fun L k q => by
  rw [PowerSeries.coeff_X]; split_ifs <;> simp

theorem xs : Comm 𝕜 (xs : PS R) := fun L k q => by
  simp only [DSS.Proposition1.xs, PowerSeries.coeff_C]; split_ifs
  · exact mapL_X_mul L q
  · simp

theorem Om (ω : ℕ → 𝕜) : Comm 𝕜 (Om ω : PS R) := fun L k q => by
  simp only [DSS.Proposition1.Om, PowerSeries.coeff_mk]; exact mapL_C_mul L _ q

theorem add {g h : PS R} (hg : Comm 𝕜 g) (hh : Comm 𝕜 h) : Comm 𝕜 (g + h) := fun L k q => by
  simp only [map_add, add_mul]
  rw [mapL_add, hg, hh]

theorem neg {g : PS R} (hg : Comm 𝕜 g) : Comm 𝕜 (-g) := fun L k q => by
  simp only [map_neg, neg_mul]
  rw [mapL_neg, hg]

theorem sub {g h : PS R} (hg : Comm 𝕜 g) (hh : Comm 𝕜 h) : Comm 𝕜 (g - h) := by
  rw [sub_eq_add_neg]; exact hg.add hh.neg

theorem mul {g h : PS R} (hg : Comm 𝕜 g) (hh : Comm 𝕜 h) : Comm 𝕜 (g * h) := fun L k q => by
  simp only [PowerSeries.coeff_mul, Finset.sum_mul]
  rw [mapL_sum]
  refine Finset.sum_congr rfl fun (p : ℕ × ℕ) _ => ?_
  rw [mul_assoc, hg, hh, mul_assoc]

end Comm

/-! ## 5. Parity and harmonic classes -/

/-- A grading of the coefficient ring by harmonic parity (even and odd harmonics of θ). -/
structure Grading (H : ZMod 2 → Submodule 𝕜 R) : Prop where
  one_mem : (1 : R) ∈ H 0
  mul_mem : ∀ a b : ZMod 2, ∀ r s : R, r ∈ H a → s ∈ H b → r * s ∈ H (a + b)

/-- Class of an x-polynomial: powers `x^j` with `j % 2 = par` and `j ≥ lo` only, and every coefficient
in the harmonic class `H h`. -/
def Cls (H : ZMod 2 → Submodule 𝕜 R) (par lo : ℕ) (h : ZMod 2) (q : R[X]) : Prop :=
  ∀ j, q.coeff j ∈ H h ∧ (q.coeff j ≠ 0 → j % 2 = par ∧ lo ≤ j)

namespace Cls

variable {H : ZMod 2 → Submodule 𝕜 R} {par lo : ℕ} {h : ZMod 2}

theorem zero : Cls H par lo h (0 : R[X]) := fun j => by simp

theorem add {p q : R[X]} (hp : Cls H par lo h p) (hq : Cls H par lo h q) :
    Cls H par lo h (p + q) := fun j => by
  refine ⟨by rw [coeff_add]; exact add_mem (hp j).1 (hq j).1, fun hne => ?_⟩
  rw [coeff_add] at hne
  by_cases hpj : p.coeff j = 0
  · rw [hpj, zero_add] at hne; exact (hq j).2 hne
  · exact (hp j).2 hpj

theorem neg {p : R[X]} (hp : Cls H par lo h p) : Cls H par lo h (-p) := fun j => by
  simp only [coeff_neg, neg_ne_zero]; exact ⟨neg_mem (hp j).1, (hp j).2⟩

theorem sub {p q : R[X]} (hp : Cls H par lo h p) (hq : Cls H par lo h q) :
    Cls H par lo h (p - q) := by
  rw [sub_eq_add_neg]; exact hp.add hq.neg

theorem mono {lo' : ℕ} {p : R[X]} (hp : Cls H par lo h p) (hl : lo' ≤ lo) : Cls H par lo' h p :=
  fun j => ⟨(hp j).1, fun hne => ⟨((hp j).2 hne).1, le_trans hl ((hp j).2 hne).2⟩⟩

theorem sum {ι : Type*} {s : Finset ι} {f : ι → R[X]} (hf : ∀ i ∈ s, Cls H par lo h (f i)) :
    Cls H par lo h (∑ i ∈ s, f i) :=
  Finset.sum_induction f (Cls H par lo h) (fun _ _ ha hb => ha.add hb) zero hf

theorem mul (hG : Grading H) {p₁ p₂ l₁ l₂ : ℕ} {h₁ h₂ : ZMod 2} {p q : R[X]}
    (hp : Cls H p₁ l₁ h₁ p) (hq : Cls H p₂ l₂ h₂ q) {par lo : ℕ} {h : ZMod 2}
    (e1 : (p₁ + p₂) % 2 = par % 2) (e2 : lo ≤ l₁ + l₂) (e3 : h₁ + h₂ = h) (hpar : par < 2) :
    Cls H par lo h (p * q) := fun j => by
  rw [coeff_mul]
  refine ⟨Submodule.sum_mem _ fun x _ => e3 ▸ hG.mul_mem _ _ _ _ (hp x.1).1 (hq x.2).1,
    fun hne => ?_⟩
  obtain ⟨x, hx, hx0⟩ := Finset.exists_ne_zero_of_sum_ne_zero hne
  have hxj := Finset.HasAntidiagonal.mem_antidiagonal.mp hx
  have h1 := (hp x.1).2 (left_ne_zero_of_mul hx0)
  have h2 := (hq x.2).2 (right_ne_zero_of_mul hx0)
  omega

theorem smul {p : R[X]} (hp : Cls H par lo h p) (a : 𝕜) : Cls H par lo h (a • p) := fun j => by
  simp only [coeff_smul]
  exact ⟨Submodule.smul_mem _ a (hp j).1, fun hne => (hp j).2 (right_ne_zero_of_smul hne)⟩

theorem scP {p : R[X]} (hp : Cls H par lo h p) (c : ℕ → 𝕜) : Cls H par lo h (scP c p) := fun j => by
  simp only [coeff_scP]
  exact ⟨Submodule.smul_mem _ _ (hp j).1, fun hne => (hp j).2 (right_ne_zero_of_smul hne)⟩

theorem xD {p : R[X]} (hp : Cls H par lo h p) : Cls H par lo h (xD p) := fun j => by
  simp only [coeff_xD]
  exact ⟨Submodule.smul_of_tower_mem _ j (hp j).1, fun hne => (hp j).2 (right_ne_zero_of_smul hne)⟩

theorem mapL {L : R →ₗ[𝕜] R} (hL : ∀ a, ∀ r ∈ H a, L r ∈ H a) {p : R[X]} (hp : Cls H par lo h p) :
    Cls H par lo h (mapL L p) := fun j => by
  simp only [coeff_mapL]
  refine ⟨hL _ _ (hp j).1, fun hne => (hp j).2 fun h0 => hne (by rw [h0, map_zero])⟩

/-- `x ∂_x - 1` removes the x¹ term of an odd polynomial. -/
theorem xD_sub {p : R[X]} (hp : Cls H 1 1 h p) : Cls H 1 3 h (DSS.Proposition1.xD p - p) :=
  fun j => by
  have := (hp.xD.sub hp) j
  refine ⟨this.1, fun hne => ?_⟩
  have hj := this.2 hne
  have hj1 : j ≠ 1 := by
    rintro rfl; apply hne; simp [coeff_xD]
  omega

theorem C_mem {r : R} (hr : r ∈ H h) : Cls H 0 0 h (C r) := fun j => by
  rw [coeff_C]; split_ifs with hj
  · exact ⟨hr, fun _ => by omega⟩
  · simp

theorem C_mul_X {r : R} (hr : r ∈ H h) : Cls H 1 1 h (C r * X) := fun j => by
  rw [coeff_C_mul_X]; split_ifs with hj
  · exact ⟨hr, fun _ => by omega⟩
  · simp

theorem _root_.DSS.Proposition1.eval_one_mem {V : Submodule 𝕜 R} {q : R[X]} (hq : ∀ j, q.coeff j ∈ V) :
    q.eval 1 ∈ V := by
  rw [eval_eq_sum_range]
  exact Submodule.sum_mem _ fun j _ => by rw [one_pow, mul_one]; exact hq j

/-- `J` maps even polynomials from x² to even polynomials. -/
theorem jp {r : R[X]} (hr : Cls H 0 2 h r) : Cls H 0 0 h (Jp 𝕜 r) := by
  unfold Jp
  exact ((hr.scP _).mono (Nat.zero_le _)).sub
    (C_mem (eval_one_mem fun j => ((hr.scP _) j).1))

/-- `I_K` maps odd polynomials from x³ to odd polynomials from x. -/
theorem ip {r : R[X]} {K : R} (hr : Cls H 1 3 h r) (hK : K ∈ H h) : Cls H 1 1 h (Ip 𝕜 K r) :=
  ((hr.scP _).mono (by norm_num)).add (C_mul_X hK)

end Cls

/-! ## 6. Classes of series, and agreement under the operations -/

/-- Every order in ε of the series is in the class `Cls H par lo h`. -/
def SCls (H : ZMod 2 → Submodule 𝕜 R) (par lo : ℕ) (h : ZMod 2) (f : PS R) : Prop :=
  ∀ k, Cls H par lo h (PowerSeries.coeff k f)

namespace SCls

variable {H : ZMod 2 → Submodule 𝕜 R} {par lo : ℕ} {h : ZMod 2}

theorem add {f g : PS R} (hf : SCls H par lo h f) (hg : SCls H par lo h g) :
    SCls H par lo h (f + g) := fun k => by rw [map_add]; exact (hf k).add (hg k)

theorem sub {f g : PS R} (hf : SCls H par lo h f) (hg : SCls H par lo h g) :
    SCls H par lo h (f - g) := fun k => by rw [map_sub]; exact (hf k).sub (hg k)

theorem neg {f : PS R} (hf : SCls H par lo h f) : SCls H par lo h (-f) :=
  fun k => by rw [map_neg]; exact (hf k).neg

theorem smul {f : PS R} (hf : SCls H par lo h f) (a : 𝕜) : SCls H par lo h (a • f) :=
  fun k => by rw [PowerSeries.coeff_smul]; exact (hf k).smul a

theorem mono {lo' : ℕ} {f : PS R} (hf : SCls H par lo h f) (hl : lo' ≤ lo) : SCls H par lo' h f :=
  fun k => (hf k).mono hl

theorem mul (hG : Grading H) {p₁ p₂ l₁ l₂ : ℕ} {h₁ h₂ : ZMod 2} {f g : PS R}
    (hf : SCls H p₁ l₁ h₁ f) (hg : SCls H p₂ l₂ h₂ g)
    (e1 : (p₁ + p₂) % 2 = par % 2 := by decide) (e2 : lo ≤ l₁ + l₂ := by decide)
    (e3 : h₁ + h₂ = h := by decide) (hpar : par < 2 := by decide) :
    SCls H par lo h (f * g) := fun k => by
  rw [PowerSeries.coeff_mul]
  exact Cls.sum fun x _ => (hf x.1).mul hG (hg x.2) e1 e2 e3 hpar

theorem X_mul {f : PS R} (hf : SCls H par lo h f) : SCls H par lo h (PowerSeries.X * f) := fun k => by
  cases k with
  | zero => rw [PowerSeries.coeff_zero_X_mul]; exact Cls.zero
  | succ k => rw [PowerSeries.coeff_succ_X_mul]; exact hf k

theorem cw {L : R[X] → R[X]} {par' lo' : ℕ} {h' : ZMod 2}
    (hL : ∀ q, Cls H par lo h q → Cls H par' lo' h' (L q)) {f : PS R} (hf : SCls H par lo h f) :
    SCls H par' lo' h' (cw L f) := fun k => by rw [coeff_cw]; exact hL _ (hf k)

theorem cwk {L : ℕ → R[X] → R[X]} {par' lo' : ℕ} {h' : ZMod 2}
    (hL : ∀ k q, Cls H par lo h q → Cls H par' lo' h' (L k q)) {f : PS R} (hf : SCls H par lo h f) :
    SCls H par' lo' h' (cwk L f) := fun k => by rw [coeff_cwk]; exact hL _ _ (hf k)

theorem xd {f : PS R} (hf : SCls H par lo h f) : SCls H par lo h (xd f) :=
  cw (fun _ hq => hq.xD) hf

theorem cwm {L : R →ₗ[𝕜] R} (hL : ∀ a, ∀ r ∈ H a, L r ∈ H a) {f : PS R} (hf : SCls H par lo h f) :
    SCls H par lo h (cwm L f) := cw (fun _ hq => hq.mapL hL) hf

theorem C {q : R[X]} (hq : Cls H par lo h q) : SCls H par lo h (PowerSeries.C q) := fun k => by
  rw [PowerSeries.coeff_C]; split_ifs
  · exact hq
  · exact Cls.zero

theorem one (hG : Grading H) : SCls H 0 0 0 (1 : PS R) := by
  rw [← map_one PowerSeries.C, ← map_one Polynomial.C]; exact C (Cls.C_mem hG.one_mem)

theorem xs (hG : Grading H) : SCls H 1 1 0 (xs : PS R) := by
  refine C fun j => ?_
  rw [coeff_X]; split_ifs with hj
  · subst hj
    exact ⟨hG.one_mem, fun _ => ⟨rfl, le_rfl⟩⟩
  · simp

theorem eps (hG : Grading H) : SCls H 0 0 0 (PowerSeries.X : PS R) := by
  have := (one hG).X_mul (R := R); rwa [mul_one] at this

theorem Om (hG : Grading H) (ω : ℕ → 𝕜) : SCls H 0 0 0 (Om ω : PS R) := fun k => by
  simp only [DSS.Proposition1.Om, PowerSeries.coeff_mk]
  exact Cls.C_mem (by rw [Algebra.algebraMap_eq_smul_one]; exact Submodule.smul_mem _ _ hG.one_mem)

theorem xd_sub {f : PS R} (hf : SCls H 1 1 h f) : SCls H 1 3 h (DSS.Proposition1.xd f - f) :=
  fun k => by
  rw [map_sub, DSS.Proposition1.xd, coeff_cw, xDa_apply]; exact (hf k).xD_sub

end SCls

theorem Agree.neg {n : ℕ} {f f' : PS R} (hf : Agree n f f') : Agree n (-f) (-f') :=
  fun m hm => by simp [hf m hm]

theorem Agree.smul {n : ℕ} {f f' : PS R} (a : 𝕜) (hf : Agree n f f') : Agree n (a • f) (a • f') :=
  fun m hm => by simp [hf m hm]

/-- Agreement of two expressions built from agreeing pieces; a factor ε raises the order by one. -/
syntax "agree" : tactic
macro_rules
  | `(tactic| agree) => `(tactic| first
      | with_reducible assumption
      | with_reducible exact Agree.refl _ _
      | (with_reducible apply Agree.X_mul); agree
      | (with_reducible apply Agree.add) <;> agree
      | (with_reducible apply Agree.sub) <;> agree
      | (with_reducible apply Agree.mul) <;> agree
      | (with_reducible apply Agree.neg); agree
      | (with_reducible apply Agree.smul); agree
      | (with_reducible apply Agree.cw); agree
      | (with_reducible apply Agree.cwk); agree)

/-! ## 7. The recursion for the orders -/

/-- The data: `d = ∂_θ`, the projection `P` (the identity for Proposition 1), the profile `F`, the constants `K_k`
and the frequencies `ω_k`. -/
structure Data (𝕜 R : Type*) [Field 𝕜] [CommRing R] [Algebra 𝕜 R] where
  d : R →ₗ[𝕜] R
  P : R →ₗ[𝕜] R
  F : R
  K : ℕ → R
  ω : ℕ → 𝕜

/-- `c = 1 - εγ`. -/
def cF (γ : PS R) : PS R := 1 - PowerSeries.X * γ

/-- `b = 1 + ε²β`. -/
def bF (β : PS R) : PS R := 1 + PowerSeries.X * (PowerSeries.X * β)

/-- `S = εσ`. -/
def SF (σ : PS R) : PS R := PowerSeries.X * σ

namespace Data

variable (A : Data 𝕜 R)

/-- `∂_θ` at every order. -/
def th (f : PS R) : PS R := cwm A.d f

/-- The projection at every order. -/
def pr (f : PS R) : PS R := cwm A.P f

/-- `ω` as a series. -/
def Om : PS R := DSS.Proposition1.Om A.ω

/-- `D_0 = 2xF`. -/
def D0 : PS R := PowerSeries.C (C (2 * A.F) * X)

/-- `Δ = D_0 + εδ`. -/
def ΔF (δ : PS R) : PS R := A.D0 + PowerSeries.X * δ

/-- `P² + M² = (S² + Δ²)/2`. -/
def PMF (σ δ : PS R) : PS R := (2⁻¹ : 𝕜) • (SF σ * SF σ + A.ΔF δ * A.ΔF δ)

/-- The new `β` (the `b` equation solved for its highest order). -/
def Fβ (β σ δ : PS R) : PS R :=
  A.pr (bF β * A.pr (A.PMF σ δ) - PowerSeries.X * xd β + PowerSeries.X * β -
    (1 - PowerSeries.X) * ((PowerSeries.X * β) * (PowerSeries.X * β)))

/-- The right side of `-x ∂_x γ = …` (the `c` equation). -/
def argγ (β γ σ δ : PS R) : PS R := A.pr ((1 - PowerSeries.X) * (cF γ * A.Fβ β σ δ))

/-- The new `γ`, normalized by `γ(1) = 0`. -/
def Fγ (β γ σ δ : PS R) : PS R := cw (Jp 𝕜) (A.argγ β γ σ δ)

/-- The new `σ` (the difference equation solved for `S`). -/
def Fσ (β γ σ δ : PS R) : PS R :=
  A.pr (xs * xd (A.ΔF δ) - PowerSeries.X * (cF γ * xd σ) + A.Om * xs * A.th (A.ΔF δ) +
    PowerSeries.X * σ - (1 - PowerSeries.X) * (PowerSeries.X * (PowerSeries.X * (A.pr (cF γ * β) * σ))) +
    (1 - PowerSeries.X) * (PowerSeries.X * (γ * σ)))

/-- The right side of `(x ∂_x - 1) δ = …` (the sum equation). -/
def argδ (β γ σ δ : PS R) : PS R :=
  A.pr (xs * xd (A.Fσ β γ σ δ) + A.Om * xs * A.th (A.Fσ β γ σ δ) -
    (1 - PowerSeries.X) * (A.pr (cF γ * A.Fβ β σ δ) * A.ΔF δ) +
    PowerSeries.X * (γ * (xd δ - δ)))

/-- The new `δ`, with x¹ coefficient `K_{k+1}` at order `k`. -/
def Fδ (β γ σ δ : PS R) : PS R := cwk (fun k => Ip 𝕜 (A.K (k + 1))) (A.argδ β γ σ δ)

section agree

variable {N : ℕ} {β β' γ γ' σ σ' δ δ' : PS R}

theorem agree_Fβ (hβ : Agree N β β') (hσ : Agree N σ σ') (hδ : Agree N δ δ') :
    Agree (N + 1) (A.Fβ β σ δ) (A.Fβ β' σ' δ') := by
  unfold Fβ pr PMF ΔF SF bF cwm xd; agree

theorem agree_Fγ (hβ : Agree N β β') (hγ : Agree N γ γ') (hσ : Agree N σ σ') (hδ : Agree N δ δ') :
    Agree (N + 1) (A.Fγ β γ σ δ) (A.Fγ β' γ' σ' δ') := by
  have := A.agree_Fβ hβ hσ hδ
  unfold Fγ argγ pr cF cwm; agree

theorem agree_Fσ (hβ : Agree N β β') (hγ : Agree N γ γ') (hσ : Agree N σ σ') (hδ : Agree N δ δ') :
    Agree (N + 1) (A.Fσ β γ σ δ) (A.Fσ β' γ' σ' δ') := by
  unfold Fσ pr th ΔF cF cwm xd; agree

theorem agree_Fδ (hβ : Agree N β β') (hγ : Agree N γ γ') (hσ : Agree N σ σ') (hδ : Agree N δ δ') :
    Agree (N + 1) (A.Fδ β γ σ δ) (A.Fδ β' γ' σ' δ') := by
  have := A.agree_Fβ hβ hσ hδ
  have := A.agree_Fσ hβ hγ hσ hδ
  unfold Fδ argδ pr th ΔF cF cwm xd; agree

end agree

/-- The four unknowns of one order: `(B_{k+2}, G_{k+1}, S_{k+1}, D_{k+1})`. -/
abbrev U (R : Type*) [CommRing R] := R[X] × R[X] × R[X] × R[X]

/-- The series of the four unknowns. -/
def hβ (u : ℕ → U R) : PS R := PowerSeries.mk fun k => (u k).1
def hγ (u : ℕ → U R) : PS R := PowerSeries.mk fun k => (u k).2.1
def hσ (u : ℕ → U R) : PS R := PowerSeries.mk fun k => (u k).2.2.1
def hδ (u : ℕ → U R) : PS R := PowerSeries.mk fun k => (u k).2.2.2

/-- The recursion: order `N` of the new unknowns. -/
def Φ (u : ℕ → U R) (N : ℕ) : U R :=
  (PowerSeries.coeff N (A.Fβ (hβ u) (hσ u) (hδ u)),
   PowerSeries.coeff N (A.Fγ (hβ u) (hγ u) (hσ u) (hδ u)),
   PowerSeries.coeff N (A.Fσ (hβ u) (hγ u) (hσ u) (hδ u)),
   PowerSeries.coeff N (A.Fδ (hβ u) (hγ u) (hσ u) (hδ u)))

/-- Order `N` of the recursion reads only the orders below `N`. -/
theorem Φ_local (u v : ℕ → U R) (N : ℕ) (h : ∀ m < N, u m = v m) : A.Φ u N = A.Φ v N := by
  have hb : Agree N (hβ u) (hβ v) := fun m hm => by simp [hβ, h m hm]
  have hg : Agree N (hγ u) (hγ v) := fun m hm => by simp [hγ, h m hm]
  have hs : Agree N (hσ u) (hσ v) := fun m hm => by simp [hσ, h m hm]
  have hd : Agree N (hδ u) (hδ v) := fun m hm => by simp [hδ, h m hm]
  simp only [Φ]
  rw [A.agree_Fβ hb hs hd N (Nat.lt_succ_self N), A.agree_Fγ hb hg hs hd N (Nat.lt_succ_self N),
    A.agree_Fσ hb hg hs hd N (Nat.lt_succ_self N), A.agree_Fδ hb hg hs hd N (Nat.lt_succ_self N)]

theorem existsUnique_Φ : ∃! u, A.Φ u = u := existsUnique_fix A.Φ A.Φ_local

/-! ## 8. The recursion keeps the parity and harmonic classes -/

/-- The harmonic hypotheses: `F` and the `K_k` have odd harmonics, and `∂_θ` and the projection keep the class. -/
structure Good (H : ZMod 2 → Submodule 𝕜 R) : Prop where
  grading : Grading H
  d_mem : ∀ a, ∀ r ∈ H a, A.d r ∈ H a
  P_mem : ∀ a, ∀ r ∈ H a, A.P r ∈ H a
  F_mem : A.F ∈ H 1
  K_mem : ∀ k, A.K (k + 1) ∈ H 1

variable {H : ZMod 2 → Submodule 𝕜 R}

theorem cls_F (hA : A.Good H) {β γ σ δ : PS R} (hβ : SCls H 0 2 0 β) (hγ : SCls H 0 0 0 γ)
    (hσ : SCls H 0 2 1 σ) (hδ : SCls H 1 1 1 δ) :
    SCls H 0 2 0 (A.Fβ β σ δ) ∧ SCls H 0 2 0 (A.argγ β γ σ δ) ∧
      SCls H 0 2 1 (A.Fσ β γ σ δ) ∧ SCls H 1 3 1 (A.argδ β γ σ δ) := by
  have hG := hA.grading
  have h1 : SCls H 0 0 0 (1 : PS R) := SCls.one hG
  have hX : SCls H 0 0 0 (PowerSeries.X : PS R) := SCls.eps hG
  have h1X : SCls H 0 0 0 (1 - PowerSeries.X : PS R) := h1.sub hX
  have hxs : SCls H 1 1 0 (xs : PS R) := SCls.xs hG
  have hOm : SCls H 0 0 0 A.Om := SCls.Om hG A.ω
  have hc : SCls H 0 0 0 (cF γ) := h1.sub hγ.X_mul
  have hb : SCls H 0 0 0 (bF β) := h1.add (hβ.X_mul.X_mul.mono (Nat.zero_le _))
  have hS : SCls H 0 2 1 (SF σ) := hσ.X_mul
  have hD0 : SCls H 1 1 1 A.D0 :=
    SCls.C (Cls.C_mul_X (by rw [two_mul]; exact add_mem hA.F_mem hA.F_mem))
  have hΔ : SCls H 1 1 1 (A.ΔF δ) := hD0.add hδ.X_mul
  have pr_ : ∀ {par lo : ℕ} {h : ZMod 2} {f : PS R}, SCls H par lo h f → SCls H par lo h (A.pr f) :=
    fun hf => hf.cwm hA.P_mem
  have th_ : ∀ {par lo : ℕ} {h : ZMod 2} {f : PS R}, SCls H par lo h f → SCls H par lo h (A.th f) :=
    fun hf => hf.cwm hA.d_mem
  have hSS : SCls H 0 2 0 (SF σ * SF σ) := hS.mul hG hS
  have hΔΔ : SCls H 0 2 0 (A.ΔF δ * A.ΔF δ) := hΔ.mul hG hΔ
  have hPM : SCls H 0 2 0 (A.PMF σ δ) := (hSS.add hΔΔ).smul _
  have hbPM : SCls H 0 2 0 (bF β * A.pr (A.PMF σ δ)) := hb.mul hG (pr_ hPM)
  have hββ : SCls H 0 2 0 ((PowerSeries.X * β) * (PowerSeries.X * β)) := hβ.X_mul.mul hG hβ.X_mul
  have h1Xββ : SCls H 0 2 0 ((1 - PowerSeries.X) * ((PowerSeries.X * β) * (PowerSeries.X * β))) :=
    h1X.mul hG hββ
  have hFβ : SCls H 0 2 0 (A.Fβ β σ δ) := pr_ (((hbPM.sub hβ.xd.X_mul).add hβ.X_mul).sub h1Xββ)
  have hcFβ : SCls H 0 2 0 (cF γ * A.Fβ β σ δ) := hc.mul hG hFβ
  have hargγ : SCls H 0 2 0 (A.argγ β γ σ δ) := pr_ (h1X.mul hG hcFβ)
  have t1 : SCls H 0 2 1 (xs * xd (A.ΔF δ)) := hxs.mul hG hΔ.xd
  have t2 : SCls H 0 2 1 (cF γ * xd σ) := hc.mul hG hσ.xd
  have hOmxs : SCls H 1 1 0 (A.Om * xs) := hOm.mul hG hxs
  have t3 : SCls H 0 2 1 (A.Om * xs * A.th (A.ΔF δ)) := hOmxs.mul hG (th_ hΔ)
  have hcβ : SCls H 0 2 0 (cF γ * β) := hc.mul hG hβ
  have t5a : SCls H 0 2 1 (A.pr (cF γ * β) * σ) := (pr_ hcβ).mul hG hσ
  have t5 : SCls H 0 2 1
      ((1 - PowerSeries.X) * (PowerSeries.X * (PowerSeries.X * (A.pr (cF γ * β) * σ)))) :=
    h1X.mul hG t5a.X_mul.X_mul
  have t6a : SCls H 0 2 1 (γ * σ) := hγ.mul hG hσ
  have t6 : SCls H 0 2 1 ((1 - PowerSeries.X) * (PowerSeries.X * (γ * σ))) := h1X.mul hG t6a.X_mul
  have hFσ : SCls H 0 2 1 (A.Fσ β γ σ δ) :=
    pr_ (((((t1.sub t2.X_mul).add t3).add hσ.X_mul).sub t5).add t6)
  have u1 : SCls H 1 3 1 (xs * xd (A.Fσ β γ σ δ)) := hxs.mul hG hFσ.xd
  have u2 : SCls H 1 3 1 (A.Om * xs * A.th (A.Fσ β γ σ δ)) := hOmxs.mul hG (th_ hFσ)
  have u3a : SCls H 1 3 1 (A.pr (cF γ * A.Fβ β σ δ) * A.ΔF δ) := (pr_ hcFβ).mul hG hΔ
  have u3 : SCls H 1 3 1 ((1 - PowerSeries.X) * (A.pr (cF γ * A.Fβ β σ δ) * A.ΔF δ)) :=
    h1X.mul hG u3a
  have u4 : SCls H 1 3 1 (γ * (xd δ - δ)) := hγ.mul hG hδ.xd_sub
  have hargδ : SCls H 1 3 1 (A.argδ β γ σ δ) := pr_ (((u1.add u2).sub u3).add u4.X_mul)
  exact ⟨hFβ, hargγ, hFσ, hargδ⟩

/-- Every order of the fixed point is in its class: by strong induction, with the orders above `N` cut off. -/
theorem fix_cls (hA : A.Good H) {u : ℕ → U R} (hu : A.Φ u = u) (N : ℕ) :
    Cls H 0 2 0 (u N).1 ∧ Cls H 0 0 0 (u N).2.1 ∧ Cls H 0 2 1 (u N).2.2.1 ∧
      Cls H 1 1 1 (u N).2.2.2 := by
  induction N using Nat.strong_induction_on with
  | _ N ih =>
    let v : ℕ → U R := fun m => if m < N then u m else 0
    have hv : ∀ m < N, u m = v m := fun m hm => by simp [v, hm]
    have cβ : SCls H 0 2 0 (hβ v) := fun m => by
      simp only [hβ, PowerSeries.coeff_mk, v]; split_ifs with hm
      · exact (ih m hm).1
      · exact Cls.zero
    have cγ : SCls H 0 0 0 (hγ v) := fun m => by
      simp only [hγ, PowerSeries.coeff_mk, v]; split_ifs with hm
      · exact (ih m hm).2.1
      · exact Cls.zero
    have cσ : SCls H 0 2 1 (hσ v) := fun m => by
      simp only [hσ, PowerSeries.coeff_mk, v]; split_ifs with hm
      · exact (ih m hm).2.2.1
      · exact Cls.zero
    have cδ : SCls H 1 1 1 (hδ v) := fun m => by
      simp only [hδ, PowerSeries.coeff_mk, v]; split_ifs with hm
      · exact (ih m hm).2.2.2
      · exact Cls.zero
    obtain ⟨h1, h2, h3, h4⟩ := A.cls_F hA cβ cγ cσ cδ
    rw [← hu, A.Φ_local u v N hv]
    refine ⟨h1 N, ?_, h3 N, ?_⟩
    · simp only [Φ, Fγ, coeff_cw]; exact (h2 N).jp
    · simp only [Φ, Fδ, coeff_cwk]; exact (h4 N).ip (hA.K_mem N)

theorem fix_scls (hA : A.Good H) {u : ℕ → U R} (hu : A.Φ u = u) :
    SCls H 0 2 0 (hβ u) ∧ SCls H 0 0 0 (hγ u) ∧ SCls H 0 2 1 (hσ u) ∧ SCls H 1 1 1 (hδ u) :=
  ⟨fun k => by simp only [hβ, PowerSeries.coeff_mk]; exact (A.fix_cls hA hu k).1,
   fun k => by simp only [hγ, PowerSeries.coeff_mk]; exact (A.fix_cls hA hu k).2.1,
   fun k => by simp only [hσ, PowerSeries.coeff_mk]; exact (A.fix_cls hA hu k).2.2.1,
   fun k => by simp only [hδ, PowerSeries.coeff_mk]; exact (A.fix_cls hA hu k).2.2.2⟩

/-! ## 9. The model equations and the recursion -/

/-- The projection is idempotent, commutes with `∂_θ` and fixes `F` and the `K_k`. -/
structure Proj : Prop where
  idem : A.P ∘ₗ A.P = A.P
  comm : A.P ∘ₗ A.d = A.d ∘ₗ A.P
  F_fix : A.P A.F = A.F
  K_fix : ∀ k, A.P (A.K (k + 1)) = A.K (k + 1)

local notation "ε" => (PowerSeries.X : PS R)

theorem comm_Om : Comm 𝕜 A.Om := Comm.Om A.ω

theorem pr_add (f g : PS R) : A.pr (f + g) = A.pr f + A.pr g := cwm_add _ f g
theorem pr_sub (f g : PS R) : A.pr (f - g) = A.pr f - A.pr g := cwm_sub _ f g
theorem pr_X_mul (f : PS R) : A.pr (ε * f) = ε * A.pr f := cwm_X_mul _ f
theorem pr_mul {g : PS R} (hg : Comm 𝕜 g) (f : PS R) : A.pr (g * f) = g * A.pr f := cwm_mul hg _ f
theorem pr_xd (f : PS R) : A.pr (xd f) = xd (A.pr f) := cwm_xd _ f
theorem pr_one_sub_X_mul (f : PS R) : A.pr ((1 - ε) * f) = (1 - ε) * A.pr f :=
  A.pr_mul (Comm.sub Comm.one Comm.X) f

theorem pr_pr (hA : A.Proj) (f : PS R) : A.pr (A.pr f) = A.pr f := by
  unfold pr; rw [cwm_cwm, hA.idem]

theorem pr_th (hA : A.Proj) (f : PS R) : A.pr (A.th f) = A.th (A.pr f) := by
  unfold pr th; rw [cwm_cwm, cwm_cwm, hA.comm]

theorem pr_D0 (hA : A.Proj) : A.pr A.D0 = A.D0 := by
  unfold pr D0; rw [cwm_C]; congr 1
  ext j; rw [coeff_mapL, coeff_C_mul_X]
  split_ifs
  · rw [two_mul, map_add, hA.F_fix, ← two_mul]
  · exact map_zero _

theorem pr_ΔF (hA : A.Proj) {δ : PS R} (hδ : A.pr δ = δ) : A.pr (A.ΔF δ) = A.ΔF δ := by
  unfold ΔF; rw [A.pr_add, A.pr_D0 hA, A.pr_X_mul, hδ]

theorem xd_D0 : xd A.D0 = A.D0 := by unfold D0; rw [xd_C, xD_C_mul_X]

theorem xd_cF (γ : PS R) : xd (cF γ) = -(ε * xd γ) := by
  unfold cF; rw [xd_sub, xd_one, xd_X_mul, zero_sub]

theorem xd_bF (β : PS R) : xd (bF β) = ε * (ε * xd β) := by
  unfold bF; rw [xd_add, xd_one, xd_X_mul, xd_X_mul, zero_add]

theorem xd_ΔF (δ : PS R) : xd (A.ΔF δ) = A.D0 + ε * xd δ := by
  unfold ΔF; rw [xd_add, A.xd_D0, xd_X_mul]

/-- The `c` equation `x c_x = (n-1)[c(b-1)]`, multiplied by `ε`. -/
def eqC (c b : PS R) : Prop := ε * xd c = (1 - ε) * A.pr (c * (b - 1))

/-- The `b` equation `x b_x = [b[p²+m²]] - (n-1)[b(b-1)]`, multiplied by `ε`, with `p² + m² = ε(S² + Δ²)/2`. -/
def eqB (b S Δ : PS R) : Prop :=
  ε * xd b = ε ^ 2 * A.pr (b * A.pr ((2⁻¹ : 𝕜) • (S * S + Δ * Δ))) - (1 - ε) * A.pr (b * (b - 1))

/-- The sum of the `p` and `m` equations, multiplied by `ε`. -/
def eqSum (c b S Δ : PS R) : Prop :=
  ε * (A.pr (c * xd Δ) - A.pr (c * Δ)) =
    ε * (xs * xd S + A.Om * xs * A.th S) - (1 - ε) * A.pr (A.pr (c * (b - 1)) * Δ)

/-- The difference of the `p` and `m` equations, multiplied by `ε`. -/
def eqDiff (c b S Δ : PS R) : Prop :=
  (1 - ε) * (A.pr (A.pr (c * (b - 1)) * S) + A.pr (c * S)) =
    ε * (xs * xd Δ - A.pr (c * xd S) + A.Om * xs * A.th Δ)

section defect

variable {β γ σ δ : PS R}

theorem pr_cb1 (γ β : PS R) : A.pr (cF γ * (bF β - 1)) = ε * (ε * A.pr (cF γ * β)) := by
  rw [show cF γ * (bF β - 1) = ε * (ε * (cF γ * β)) by unfold bF; ring, A.pr_X_mul, A.pr_X_mul]

/-- The `b` equation is `β = F_β` times `ε²`. -/
theorem defect_B (hβ : A.pr β = β) :
    ε * xd (bF β) - (ε ^ 2 * A.pr (bF β * A.pr (A.PMF σ δ)) - (1 - ε) * A.pr (bF β * (bF β - 1))) =
      ε ^ 2 * (β - A.Fβ β σ δ) := by
  have e1 : A.pr (bF β * (bF β - 1)) = ε * (ε * (β + ε * (ε * A.pr (β * β)))) := by
    rw [show bF β * (bF β - 1) = ε * (ε * (β + ε * (ε * (β * β)))) by unfold bF; ring,
      A.pr_X_mul, A.pr_X_mul, A.pr_add, hβ, A.pr_X_mul, A.pr_X_mul]
  have e2 : A.pr ((ε * β) * (ε * β)) = ε * (ε * A.pr (β * β)) := by
    rw [show (ε * β) * (ε * β) = ε * (ε * (β * β)) by ring, A.pr_X_mul, A.pr_X_mul]
  unfold Fβ
  rw [A.pr_sub, A.pr_add, A.pr_sub, A.pr_X_mul, A.pr_xd, hβ, A.pr_X_mul, hβ, A.pr_one_sub_X_mul, e2,
    e1, xd_bF]
  ring

/-- With `β = F_β`, the `c` equation is `-x ∂_x γ = argγ` times `ε²`. -/
theorem defect_C (hβ : A.Fβ β σ δ = β) :
    ε * xd (cF γ) - (1 - ε) * A.pr (cF γ * (bF β - 1)) = ε ^ 2 * (-xd γ - A.argγ β γ σ δ) := by
  unfold argγ; rw [hβ, A.pr_one_sub_X_mul, A.pr_cb1, xd_cF]; ring

/-- The difference equation is `σ = F_σ` times `ε`. -/
theorem defect_Diff (hA : A.Proj) (hσ : A.pr σ = σ) (hδ : A.pr δ = δ) :
    (1 - ε) * (A.pr (A.pr (cF γ * (bF β - 1)) * SF σ) + A.pr (cF γ * SF σ)) -
      ε * (xs * xd (A.ΔF δ) - A.pr (cF γ * xd (SF σ)) + A.Om * xs * A.th (A.ΔF δ)) =
      ε * (σ - A.Fσ β γ σ δ) := by
  have e1 : A.pr (A.pr (cF γ * (bF β - 1)) * SF σ) = ε * (ε * (ε * A.pr (A.pr (cF γ * β) * σ))) := by
    rw [A.pr_cb1, show ε * (ε * A.pr (cF γ * β)) * SF σ = ε * (ε * (ε * (A.pr (cF γ * β) * σ))) by
      unfold SF; ring, A.pr_X_mul, A.pr_X_mul, A.pr_X_mul]
  have e2 : A.pr (cF γ * SF σ) = ε * (σ - ε * A.pr (γ * σ)) := by
    rw [show cF γ * SF σ = ε * (σ - ε * (γ * σ)) by unfold cF SF; ring, A.pr_X_mul, A.pr_sub, hσ,
      A.pr_X_mul]
  have e3 : A.pr (cF γ * xd (SF σ)) = ε * A.pr (cF γ * xd σ) := by
    rw [SF, xd_X_mul, show cF γ * (ε * xd σ) = ε * (cF γ * xd σ) by ring, A.pr_X_mul]
  have e4 : A.pr (xs * xd (A.ΔF δ)) = xs * xd (A.ΔF δ) := by
    rw [A.pr_mul Comm.xs, A.pr_xd, A.pr_ΔF hA hδ]
  have e5 : A.pr (A.Om * xs * A.th (A.ΔF δ)) = A.Om * xs * A.th (A.ΔF δ) := by
    rw [A.pr_mul (Comm.mul A.comm_Om Comm.xs), A.pr_th hA, A.pr_ΔF hA hδ]
  have e6 : A.pr ((1 - ε) * (ε * (ε * (A.pr (cF γ * β) * σ)))) =
      (1 - ε) * (ε * (ε * A.pr (A.pr (cF γ * β) * σ))) := by
    rw [A.pr_one_sub_X_mul, A.pr_X_mul, A.pr_X_mul]
  have e7 : A.pr ((1 - ε) * (ε * (γ * σ))) = (1 - ε) * (ε * A.pr (γ * σ)) := by
    rw [A.pr_one_sub_X_mul, A.pr_X_mul]
  unfold Fσ
  rw [A.pr_add, A.pr_sub, A.pr_add, A.pr_add, A.pr_sub, e4, A.pr_X_mul, e5, A.pr_X_mul, hσ, e6, e7, e1,
    e2, e3]
  ring

/-- With `β = F_β` and `σ = F_σ`, the sum equation is `(x ∂_x - 1) δ = argδ` times `ε²`. -/
theorem defect_Sum (hA : A.Proj) (hβ : A.Fβ β σ δ = β) (hσF : A.Fσ β γ σ δ = σ) (hσ : A.pr σ = σ)
    (hδ : A.pr δ = δ) :
    ε * (A.pr (cF γ * xd (A.ΔF δ)) - A.pr (cF γ * A.ΔF δ)) -
      (ε * (xs * xd (SF σ) + A.Om * xs * A.th (SF σ)) -
        (1 - ε) * A.pr (A.pr (cF γ * (bF β - 1)) * A.ΔF δ)) =
      ε ^ 2 * ((xd δ - δ) - A.argδ β γ σ δ) := by
  have e1 : A.pr (cF γ * xd (A.ΔF δ)) - A.pr (cF γ * A.ΔF δ) =
      ε * ((xd δ - δ) - ε * A.pr (γ * (xd δ - δ))) := by
    rw [← A.pr_sub, A.xd_ΔF, show cF γ * (A.D0 + ε * xd δ) - cF γ * A.ΔF δ =
      ε * ((xd δ - δ) - ε * (γ * (xd δ - δ))) by unfold cF ΔF; ring, A.pr_X_mul, A.pr_sub, A.pr_sub,
      A.pr_xd, hδ, A.pr_X_mul]
  have e2 : A.pr (A.pr (cF γ * (bF β - 1)) * A.ΔF δ) = ε * (ε * A.pr (A.pr (cF γ * β) * A.ΔF δ)) := by
    rw [A.pr_cb1, mul_assoc, mul_assoc, A.pr_X_mul, A.pr_X_mul]
  have e3 : A.pr (xs * xd σ) = xs * xd σ := by rw [A.pr_mul Comm.xs, A.pr_xd, hσ]
  have e4 : A.pr (A.Om * xs * A.th σ) = A.Om * xs * A.th σ := by
    rw [A.pr_mul (Comm.mul A.comm_Om Comm.xs), A.pr_th hA, hσ]
  have e5 : A.th (ε * σ) = ε * A.th σ := cwm_X_mul _ σ
  unfold argδ
  rw [hσF, hβ, A.pr_add, A.pr_sub, A.pr_add, e3, e4, A.pr_one_sub_X_mul, A.pr_X_mul, e1, e2, SF,
    xd_X_mul, e5]
  ring

end defect

end Data

/-! ## 10. Formal solutions: existence and uniqueness -/

theorem mapL_sub (L : R →ₗ[𝕜] R) (p q : R[X]) : mapL L (p - q) = mapL L p - mapL L q := by
  ext j; simp

theorem mapL_C (L : R →ₗ[𝕜] R) (a : R) : mapL L (C a) = C (L a) := by
  ext j; rw [coeff_mapL, coeff_C, coeff_C]; split_ifs <;> simp

theorem mapL_C_mul_X (L : R →ₗ[𝕜] R) (a : R) : mapL L (C a * X) = C (L a) * X := by
  ext j; rw [coeff_mapL, coeff_C_mul_X, coeff_C_mul_X]; split_ifs <;> simp

theorem mapL_scP (L : R →ₗ[𝕜] R) (c : ℕ → 𝕜) (q : R[X]) : mapL L (scP c q) = scP c (mapL L q) := by
  ext j; simp

theorem eval_one_mapL (L : R →ₗ[𝕜] R) (q : R[X]) : (mapL L q).eval 1 = L (q.eval 1) := by
  have hn : (mapL L q).natDegree < q.natDegree + 1 := by
    rw [Nat.lt_succ_iff, natDegree_le_iff_coeff_eq_zero]
    intro N hN; rw [coeff_mapL, coeff_eq_zero_of_natDegree_lt hN, map_zero]
  rw [eval_eq_sum_range' hn, eval_eq_sum_range, map_sum]
  simp

theorem mapL_Jp (L : R →ₗ[𝕜] R) (r : R[X]) : mapL L (Jp 𝕜 r) = Jp 𝕜 (mapL L r) := by
  unfold Jp; rw [mapL_sub, mapL_C, ← eval_one_mapL, mapL_scP]

theorem mapL_Ip (L : R →ₗ[𝕜] R) (K : R) (r : R[X]) : mapL L (Ip 𝕜 K r) = Ip 𝕜 (L K) (mapL L r) := by
  unfold Ip; rw [mapL_add, mapL_scP, mapL_C_mul_X]

/-- The orders of a formal solution: `S = Σ ε^k S_k`, `Δ_P = Σ ε^k D_k`, `c = 1 - Σ ε^k G_k` and
`b = 1 + Σ ε^k B_k`, each order an x-polynomial with coefficients in `R`. -/
@[ext] structure Seqs (R : Type*) [CommRing R] where
  S : ℕ → R[X]
  D : ℕ → R[X]
  G : ℕ → R[X]
  B : ℕ → R[X]

namespace Seqs

variable (Q : Seqs R)

/-- `S` as a series in `ε`. -/
def Ss : PS R := PowerSeries.mk Q.S

/-- `Δ_P` as a series in `ε`. -/
def Ds : PS R := PowerSeries.mk Q.D

/-- `c` as a series in `ε`. -/
def cs : PS R := 1 - PowerSeries.mk Q.G

/-- `b` as a series in `ε`. -/
def bs : PS R := 1 + PowerSeries.mk Q.B

/-- The unknowns of the recursion: `(B_{k+2}, G_{k+1}, S_{k+1}, D_{k+1})` at `k`. -/
def toU : ℕ → Data.U R := fun k => (Q.B (k + 2), Q.G (k + 1), Q.S (k + 1), Q.D (k + 1))

end Seqs

/-- An even polynomial in `x` that starts at `x^lo`. -/
def EvenFrom (lo : ℕ) (q : R[X]) : Prop := ∀ j, q.coeff j ≠ 0 → j % 2 = 0 ∧ lo ≤ j

/-- An odd polynomial in `x` that starts at `x^lo`. -/
def OddFrom (lo : ℕ) (q : R[X]) : Prop := ∀ j, q.coeff j ≠ 0 → j % 2 = 1 ∧ lo ≤ j

theorem mk_eq_C_add (f : ℕ → R[X]) :
    PowerSeries.mk f = PowerSeries.C (f 0) + PowerSeries.X * PowerSeries.mk fun k => f (k + 1) := by
  refine PowerSeries.ext fun n => ?_
  cases n with
  | zero => simp
  | succ n => simp [PowerSeries.coeff_succ_X_mul]

theorem X_mul_eq_zero {f : PS R} : PowerSeries.X * f = 0 ↔ f = 0 :=
  ⟨fun h => PowerSeries.X_mul_cancel (by rw [h, mul_zero]), fun h => by rw [h, mul_zero]⟩

theorem X_pow_mul_eq_zero {n : ℕ} {f : PS R} : PowerSeries.X ^ n * f = 0 ↔ f = 0 :=
  ⟨fun h => PowerSeries.X_pow_mul_cancel (by rw [h, mul_zero]), fun h => by rw [h, mul_zero]⟩

namespace Data

variable (A : Data 𝕜 R)

local notation "ε" => (PowerSeries.X : PS R)

/-- The ansatz: `S_0 = 0`, `D_0 = 2xF`, `G_0 = 0` and `B_0 = B_1 = 0`. -/
def Ansatz (Q : Seqs R) : Prop :=
  Q.S 0 = 0 ∧ Q.D 0 = C (2 * A.F) * X ∧ Q.G 0 = 0 ∧ Q.B 0 = 0 ∧ Q.B 1 = 0

/-- Every order truncated: the projection fixes each coefficient. -/
def Trunc (Q : Seqs R) : Prop :=
  ∀ k, mapL A.P (Q.S k) = Q.S k ∧ mapL A.P (Q.D k) = Q.D k ∧ mapL A.P (Q.G k) = Q.G k ∧
    mapL A.P (Q.B k) = Q.B k

/-- The four model equations. -/
def Eqs (Q : Seqs R) : Prop :=
  A.eqC Q.cs Q.bs ∧ A.eqB Q.bs Q.Ss Q.Ds ∧ A.eqSum Q.cs Q.bs Q.Ss Q.Ds ∧ A.eqDiff Q.cs Q.bs Q.Ss Q.Ds

/-- The structure of Proposition 1 at every order `k ≥ 1`. -/
def Struct (Q : Seqs R) : Prop :=
  ∀ k, 1 ≤ k → EvenFrom 2 (Q.S k) ∧ OddFrom 3 (Q.D k - C (A.K k) * X) ∧ EvenFrom 0 (Q.G k) ∧
    (Q.G k).eval 1 = 0 ∧ EvenFrom 2 (Q.B (k + 1))

/-- A formal solution with the structure of Proposition 1, every order truncated. -/
def Sol (Q : Seqs R) : Prop := A.Ansatz Q ∧ A.Trunc Q ∧ A.Eqs Q ∧ A.Struct Q

/-- The orders built from the recursion's unknowns. -/
def ofU (u : ℕ → U R) : Seqs R where
  S := fun | 0 => 0 | k + 1 => (u k).2.2.1
  D := fun | 0 => C (2 * A.F) * X | k + 1 => (u k).2.2.2
  G := fun | 0 => 0 | k + 1 => (u k).2.1
  B := fun | 0 => 0 | 1 => 0 | k + 2 => (u k).1

theorem toU_ofU (u : ℕ → U R) : (A.ofU u).toU = u := rfl

theorem ofU_toU {Q : Seqs R} (hQ : A.Ansatz Q) : A.ofU Q.toU = Q := by
  obtain ⟨h1, h2, h3, h4, h5⟩ := hQ
  refine Seqs.ext (funext fun k => ?_) (funext fun k => ?_) (funext fun k => ?_) (funext fun k => ?_)
  · cases k
    · exact h1.symm
    · rfl
  · cases k
    · exact h2.symm
    · rfl
  · cases k
    · exact h3.symm
    · rfl
  · rcases k with _ | _ | k
    · exact h4.symm
    · exact h5.symm
    · rfl

theorem ansatz_ofU (u : ℕ → U R) : A.Ansatz (A.ofU u) := ⟨rfl, rfl, rfl, rfl, rfl⟩

theorem series {Q : Seqs R} (hQ : A.Ansatz Q) :
    Q.cs = cF (hγ Q.toU) ∧ Q.bs = bF (hβ Q.toU) ∧ Q.Ss = SF (hσ Q.toU) ∧ Q.Ds = A.ΔF (hδ Q.toU) := by
  obtain ⟨h1, h2, h3, h4, h5⟩ := hQ
  refine ⟨PowerSeries.ext fun n => ?_, PowerSeries.ext fun n => ?_, PowerSeries.ext fun n => ?_,
    PowerSeries.ext fun n => ?_⟩
  · rcases n with _ | n
    · simp [Seqs.cs, cF, h3]
    · simp [Seqs.cs, cF, PowerSeries.coeff_succ_X_mul, hγ, Seqs.toU, PowerSeries.coeff_one]
  · rcases n with _ | _ | n
    · simp [Seqs.bs, bF, h4]
    · simp [Seqs.bs, bF, h5, PowerSeries.coeff_succ_X_mul, PowerSeries.coeff_one]
    · simp [Seqs.bs, bF, PowerSeries.coeff_succ_X_mul, hβ, Seqs.toU, PowerSeries.coeff_one]
  · rcases n with _ | n
    · simp [Seqs.Ss, SF, h1]
    · simp [Seqs.Ss, SF, PowerSeries.coeff_succ_X_mul, hσ, Seqs.toU]
  · rcases n with _ | n
    · simp [Seqs.Ds, ΔF, D0, h2]
    · simp [Seqs.Ds, ΔF, D0, PowerSeries.coeff_succ_X_mul, hδ, Seqs.toU]

theorem pr_mk (f : ℕ → R[X]) : A.pr (PowerSeries.mk f) = PowerSeries.mk fun k => mapL A.P (f k) := by
  refine PowerSeries.ext fun k => ?_
  simp [pr, cwm]

theorem eqB_iff {β σ δ : PS R} (hb : A.pr β = β) :
    A.eqB (bF β) (SF σ) (A.ΔF δ) ↔ A.Fβ β σ δ = β := by
  have := A.defect_B (σ := σ) (δ := δ) hb
  unfold PMF at this
  rw [eqB, ← sub_eq_zero, this, X_pow_mul_eq_zero, sub_eq_zero, eq_comm]

theorem eqC_iff {β γ σ δ : PS R} (hb : A.Fβ β σ δ = β) :
    A.eqC (cF γ) (bF β) ↔ -xd γ = A.argγ β γ σ δ := by
  rw [eqC, ← sub_eq_zero, A.defect_C hb, X_pow_mul_eq_zero, sub_eq_zero]

theorem eqDiff_iff (hA : A.Proj) {β γ σ δ : PS R} (hs : A.pr σ = σ) (hd : A.pr δ = δ) :
    A.eqDiff (cF γ) (bF β) (SF σ) (A.ΔF δ) ↔ A.Fσ β γ σ δ = σ := by
  rw [eqDiff, ← sub_eq_zero, A.defect_Diff hA hs hd, X_mul_eq_zero, sub_eq_zero, eq_comm]

theorem eqSum_iff (hA : A.Proj) {β γ σ δ : PS R} (hb : A.Fβ β σ δ = β) (hsF : A.Fσ β γ σ δ = σ)
    (hs : A.pr σ = σ) (hd : A.pr δ = δ) :
    A.eqSum (cF γ) (bF β) (SF σ) (A.ΔF δ) ↔ xd δ - δ = A.argδ β γ σ δ := by
  rw [eqSum, ← sub_eq_zero, A.defect_Sum hA hb hsF hs hd, X_pow_mul_eq_zero, sub_eq_zero]

theorem Φ_eq_self_iff (u : ℕ → U R) :
    A.Φ u = u ↔ A.Fβ (hβ u) (hσ u) (hδ u) = hβ u ∧ A.Fγ (hβ u) (hγ u) (hσ u) (hδ u) = hγ u ∧
      A.Fσ (hβ u) (hγ u) (hσ u) (hδ u) = hσ u ∧ A.Fδ (hβ u) (hγ u) (hσ u) (hδ u) = hδ u := by
  constructor
  · intro h
    have e : ∀ k, A.Φ u k = u k := fun k => congrFun h k
    refine ⟨PowerSeries.ext fun k => ?_, PowerSeries.ext fun k => ?_, PowerSeries.ext fun k => ?_,
      PowerSeries.ext fun k => ?_⟩
    · have := congrArg Prod.fst (e k); simpa [Φ, hβ] using this
    · have := congrArg (fun p => p.2.1) (e k); simpa [Φ, hγ] using this
    · have := congrArg (fun p => p.2.2.1) (e k); simpa [Φ, hσ] using this
    · have := congrArg (fun p => p.2.2.2) (e k); simpa [Φ, hδ] using this
  · rintro ⟨h1, h2, h3, h4⟩
    funext k
    simp only [Φ, h1, h2, h3, h4]
    simp [hβ, hγ, hσ, hδ]

/-- The trivial grading: no harmonic condition. -/
theorem good_top : A.Good (fun _ => (⊤ : Submodule 𝕜 R)) :=
  ⟨⟨Submodule.mem_top, fun _ _ _ _ _ _ => Submodule.mem_top⟩, fun _ _ _ => Submodule.mem_top,
    fun _ _ _ => Submodule.mem_top, Submodule.mem_top, fun _ => Submodule.mem_top⟩

theorem coeff_one_of_oddFrom {q : R[X]} {K : R} (h : OddFrom 3 (q - C K * X)) : q.coeff 1 = K := by
  by_contra hne
  have := (h 1 (by simp only [coeff_sub, coeff_C_mul_X, ↓reduceIte]; exact sub_ne_zero.2 hne)).2
  omega

/-- **Uniqueness.** The unknowns of a solution are a fixed point of the recursion. -/
theorem sol_fix [CharZero 𝕜] (hA : A.Proj) {Q : Seqs R} (hQ : A.Sol Q) : A.Φ Q.toU = Q.toU := by
  obtain ⟨hAn, hTr, ⟨eC, eB, eS, eD⟩, hSt⟩ := hQ
  obtain ⟨sc, sb, sS, sD⟩ := A.series hAn
  rw [sc, sb] at eC
  rw [sb, sS, sD] at eB
  rw [sc, sb, sS, sD] at eS eD
  have pb : A.pr (hβ Q.toU) = hβ Q.toU := by
    rw [hβ, A.pr_mk]; congr 1; funext k; exact (hTr (k + 2)).2.2.2
  have ps : A.pr (hσ Q.toU) = hσ Q.toU := by
    rw [hσ, A.pr_mk]; congr 1; funext k; exact (hTr (k + 1)).1
  have pd : A.pr (hδ Q.toU) = hδ Q.toU := by
    rw [hδ, A.pr_mk]; congr 1; funext k; exact (hTr (k + 1)).2.1
  have fb := (A.eqB_iff pb).1 eB
  have fs := (A.eqDiff_iff hA ps pd).1 eD
  have gC := (A.eqC_iff fb).1 eC
  have gS := (A.eqSum_iff hA fb fs ps pd).1 eS
  refine (A.Φ_eq_self_iff _).2 ⟨fb, ?_, fs, ?_⟩
  · unfold Fγ; rw [← gC]
    refine PowerSeries.ext fun k => ?_
    simp only [coeff_cw, xd, map_neg, xDa_apply, hγ, PowerSeries.coeff_mk, Seqs.toU]
    exact Jp_xD _ ((hSt (k + 1) (by omega)).2.2.2.1)
  · unfold Fδ; rw [← gS]
    refine PowerSeries.ext fun k => ?_
    simp only [coeff_cwk, xd, map_sub, coeff_cw, xDa_apply, hδ, PowerSeries.coeff_mk, Seqs.toU]
    exact Ip_xD_sub _ _ (coeff_one_of_oddFrom (hSt (k + 1) (by omega)).2.1)

theorem mapL_D0 (hA : A.Proj) : mapL A.P (C (2 * A.F) * X) = C (2 * A.F) * X := by
  rw [mapL_C_mul_X, two_mul, map_add, hA.F_fix]

/-- **Existence.** The orders built from the fixed point solve the model with the structure of
Proposition 1. -/
theorem ofU_sol [CharZero 𝕜] (hA : A.Proj) {u : ℕ → U R} (hu : A.Φ u = u) : A.Sol (A.ofU u) := by
  obtain ⟨fb, fg, fs, fd⟩ := (A.Φ_eq_self_iff u).1 hu
  have hT := A.good_top
  obtain ⟨cβ, cγ, cσ, cδ⟩ := A.fix_scls hT hu
  obtain ⟨-, aγ, -, aδ⟩ := A.cls_F hT cβ cγ cσ cδ
  have pb : A.pr (hβ u) = hβ u := by rw [← fb, Fβ, A.pr_pr hA]
  have ps : A.pr (hσ u) = hσ u := by rw [← fs, Fσ, A.pr_pr hA]
  have pg : A.pr (hγ u) = hγ u := by
    rw [← fg, Fγ, argγ]
    refine PowerSeries.ext fun k => ?_
    simp only [pr, cwm, coeff_cw, mapA_apply]
    rw [mapL_Jp, mapL_mapL, hA.idem]
  have pd : A.pr (hδ u) = hδ u := by
    rw [← fd, Fδ, argδ]
    refine PowerSeries.ext fun k => ?_
    simp only [pr, cwm, coeff_cw, coeff_cwk, mapA_apply]
    rw [mapL_Ip, mapL_mapL, hA.idem, hA.K_fix]
  have tr : ∀ {f : PS R}, A.pr f = f → ∀ k, mapL A.P (PowerSeries.coeff k f) = PowerSeries.coeff k f :=
    fun {f} h k => by
      conv_rhs => rw [← h]
      simp [pr, cwm]
  refine ⟨A.ansatz_ofU u, fun k => ?_, ?_, fun k hk => ?_⟩
  · refine ⟨?_, ?_, ?_, ?_⟩
    · cases k with
      | zero => exact mapL_zero _
      | succ k => have := tr ps k; simp only [hσ, PowerSeries.coeff_mk] at this; exact this
    · cases k with
      | zero => exact A.mapL_D0 hA
      | succ k => have := tr pd k; simp only [hδ, PowerSeries.coeff_mk] at this; exact this
    · cases k with
      | zero => exact mapL_zero _
      | succ k => have := tr pg k; simp only [hγ, PowerSeries.coeff_mk] at this; exact this
    · rcases k with _ | _ | k
      · exact mapL_zero _
      · exact mapL_zero _
      · have := tr pb k; simp only [hβ, PowerSeries.coeff_mk] at this; exact this
  · obtain ⟨sc, sb, sS, sD⟩ := A.series (A.ansatz_ofU u)
    rw [A.toU_ofU] at sc sb sS sD
    refine ⟨?_, ?_, ?_, ?_⟩
    · rw [sc, sb, A.eqC_iff fb]
      conv_lhs => rw [← fg]
      unfold Fγ
      refine PowerSeries.ext fun k => ?_
      simp only [map_neg, xd, coeff_cw, xDa_apply]
      exact xD_Jp _ (by
        by_contra h
        exact absurd ((aγ k 0).2 h).2 (by omega))
    · rw [sb, sS, sD, A.eqB_iff pb]; exact fb
    · rw [sc, sb, sS, sD, A.eqSum_iff hA fb fs ps pd]
      conv_lhs => rw [← fd]
      unfold Fδ
      refine PowerSeries.ext fun k => ?_
      simp only [map_sub, xd, coeff_cw, coeff_cwk, xDa_apply]
      exact xD_sub_Ip _ _ (by
        by_contra h
        exact absurd ((aδ k 1).2 h).2 (by omega))
    · rw [sc, sb, sS, sD, A.eqDiff_iff hA ps pd]; exact fs
  · obtain ⟨k, rfl⟩ : ∃ k', k = k' + 1 := ⟨k - 1, by omega⟩
    have eD : (u k).2.2.2 = Ip 𝕜 (A.K (k + 1)) (PowerSeries.coeff k (A.argδ (hβ u) (hγ u) (hσ u) (hδ u))) := by
      have := congrArg (PowerSeries.coeff k) fd
      simpa [Fδ, hδ] using this.symm
    have eG : (u k).2.1 = Jp 𝕜 (PowerSeries.coeff k (A.argγ (hβ u) (hγ u) (hσ u) (hδ u))) := by
      have := congrArg (PowerSeries.coeff k) fg
      simpa [Fγ, hγ] using this.symm
    refine ⟨fun j hj => ?_, fun j hj => ?_, fun j hj => ?_, ?_, fun j hj => ?_⟩
    · have := (cσ k j).2; simp only [hσ, PowerSeries.coeff_mk] at this; exact this hj
    · show j % 2 = 1 ∧ 3 ≤ j
      change ((u k).2.2.2 - C (A.K (k + 1)) * X).coeff j ≠ 0 at hj
      have c1 : ((u k).2.2.2).coeff 1 = A.K (k + 1) := by rw [eD, coeff_Ip_one]
      rw [coeff_sub, coeff_C_mul_X] at hj
      by_cases h1 : j = 1
      · subst h1; simp [c1] at hj
      · simp only [h1, ↓reduceIte, sub_zero] at hj
        have := (cδ k j).2; simp only [hδ, PowerSeries.coeff_mk] at this
        obtain ⟨h2, h3⟩ := this hj
        omega
    · have := (cγ k j).2; simp only [hγ, PowerSeries.coeff_mk] at this; exact this hj
    · show ((u k).2.1).eval 1 = 0
      rw [eG, eval_Jp]
    · have := (cβ k j).2; simp only [hβ, PowerSeries.coeff_mk] at this; exact this hj

/-- **Proposition 1 and Lemma B1(M) in the abstract.** For any projection that is idempotent,
commutes with `∂_θ` and fixes `F` and the `K_k`, the model has exactly one formal solution with the
structure of Proposition 1 and every order truncated. -/
theorem existsUnique_sol [CharZero 𝕜] (hA : A.Proj) : ∃! Q, A.Sol Q := by
  obtain ⟨u, hu, huniq⟩ := A.existsUnique_Φ
  refine ⟨A.ofU u, A.ofU_sol hA hu, fun Q hQ => ?_⟩
  rw [← A.ofU_toU hQ.1, huniq _ (A.sol_fix hA hQ)]

end Data

/-! ## 11. Harmonic content, symmetry, and the statements of the paper -/

theorem coeff_comp_neg_X (q : R[X]) (j : ℕ) : (q.comp (-X)).coeff j = (-1) ^ j * q.coeff j := by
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

theorem sol_eq [CharZero 𝕜] (hA : A.Proj) {Q : Seqs R} (hQ : A.Sol Q) {u : ℕ → U R} (hu : A.Φ u = u) :
    Q = A.ofU u := by
  obtain ⟨v, -, hv⟩ := A.existsUnique_Φ
  rw [← A.ofU_toU hQ.1, hv _ (A.sol_fix hA hQ), hv u hu]

/-- **Harmonic content (step 6).** If `F` and the `K_k` have odd harmonics and `∂_θ` and the projection keep the
parity classes, the `S_k` and `D_k` have odd harmonics and the `G_k` and `B_k` even ones. -/
theorem sol_harm [CharZero 𝕜] (hA : A.Proj) (hG : A.Good H) {Q : Seqs R} (hQ : A.Sol Q) (k j : ℕ) :
    (Q.S k).coeff j ∈ H 1 ∧ (Q.D k).coeff j ∈ H 1 ∧ (Q.G k).coeff j ∈ H 0 ∧ (Q.B k).coeff j ∈ H 0 := by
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

theorem sol_even_S {Q : Seqs R} (hQ : A.Sol Q) (k j : ℕ) (h : (Q.S k).coeff j ≠ 0) : j % 2 = 0 := by
  rcases k with _ | k
  · rw [hQ.1.1, coeff_zero] at h; exact absurd rfl h
  · exact ((hQ.2.2.2 (k + 1) (by omega)).1 j h).1

theorem sol_odd_D {Q : Seqs R} (hQ : A.Sol Q) (k j : ℕ) (h : (Q.D k).coeff j ≠ 0) : j % 2 = 1 := by
  rcases k with _ | k
  · rw [hQ.1.2.1, coeff_C_mul_X] at h
    split_ifs at h with h1
    · omega
    · exact absurd rfl h
  · by_cases h1 : j = 1
    · omega
    · refine ((hQ.2.2.2 (k + 1) (by omega)).2.1 j ?_).1
      simpa only [coeff_sub, coeff_C_mul_X, h1, ↓reduceIte, sub_zero] using h

/-- **Symmetry (step 5).** With `P_k = (S_k + D_k)/2` and `M_k = (S_k - D_k)/2`, `M_k(x) = P_k(-x)` at every
order. -/
theorem sol_sym {Q : Seqs R} (hQ : A.Sol Q) (k : ℕ) :
    ((2⁻¹ : 𝕜) • (Q.S k + Q.D k)).comp (-X) = (2⁻¹ : 𝕜) • (Q.S k - Q.D k) := by
  ext j
  rw [smul_comp, coeff_smul, coeff_smul, coeff_comp_neg_X, coeff_add, coeff_sub]
  rcases Nat.mod_two_eq_zero_or_one j with hj | hj
  · have hD : (Q.D k).coeff j = 0 := by
      by_contra h; have := A.sol_odd_D hQ k j h; omega
    rw [hD, (Nat.even_iff.2 hj).neg_one_pow, one_mul, add_zero, sub_zero]
  · have hS : (Q.S k).coeff j = 0 := by
      by_contra h; have := A.sol_even_S hQ k j h; omega
    rw [hS, (Nat.odd_iff.2 hj).neg_one_pow, zero_add, zero_sub, neg_one_mul]

/-! ### Lemma B1(M) in the paper's variables `p`, `m` -/

end Data

/-- `P = (S + Δ_P)/2`. -/
def Seqs.Pf (𝕜 : Type*) [Field 𝕜] [Algebra 𝕜 R] (Q : Seqs R) : PS R := (2⁻¹ : 𝕜) • (Q.Ss + Q.Ds)

/-- `M = (S - Δ_P)/2`. -/
def Seqs.Mf (𝕜 : Type*) [Field 𝕜] [Algebra 𝕜 R] (Q : Seqs R) : PS R := (2⁻¹ : 𝕜) • (Q.Ss - Q.Ds)

namespace Data

variable (A : Data 𝕜 R)

local notation "ε" => (PowerSeries.X : PS R)

/-- The four equations of the M-harmonic model (def:Mmodel) for `c`, `b`, `P = p/√ε` and `M = m/√ε`, multiplied
through by `ε = 1/n`, with `[·]` the projection `pr`. -/
def EqsPM (Q : Seqs R) : Prop :=
  ε * xd Q.cs = (1 - ε) * A.pr (Q.cs * (Q.bs - 1)) ∧
  ε * xd Q.bs = ε ^ 2 * A.pr (Q.bs * A.pr (Q.Pf 𝕜 * Q.Pf 𝕜 + Q.Mf 𝕜 * Q.Mf 𝕜)) -
    (1 - ε) * A.pr (Q.bs * (Q.bs - 1)) ∧
  ε * (xs * xd (Q.Pf 𝕜) - A.pr (Q.cs * xd (Q.Pf 𝕜))) =
    -(ε * (A.Om * xs * A.th (Q.Pf 𝕜))) + (1 - ε) * A.pr (A.pr (Q.cs * (Q.bs - 1)) * Q.Pf 𝕜) -
      ε * A.pr (Q.cs * Q.Pf 𝕜) + (2⁻¹ : 𝕜) • A.pr (Q.cs * (Q.Pf 𝕜 + Q.Mf 𝕜)) ∧
  ε * (xs * xd (Q.Mf 𝕜) + A.pr (Q.cs * xd (Q.Mf 𝕜))) =
    -(ε * (A.Om * xs * A.th (Q.Mf 𝕜))) - (1 - ε) * A.pr (A.pr (Q.cs * (Q.bs - 1)) * Q.Mf 𝕜) +
      ε * A.pr (Q.cs * Q.Mf 𝕜) - (2⁻¹ : 𝕜) • A.pr (Q.cs * (Q.Pf 𝕜 + Q.Mf 𝕜))

theorem pr_smul (a : 𝕜) (f : PS R) : A.pr (a • f) = a • A.pr f := cwm_smul _ a f
theorem th_smul (a : 𝕜) (f : PS R) : A.th (a • f) = a • A.th f := cwm_smul _ a f
theorem th_add (f g : PS R) : A.th (f + g) = A.th f + A.th g := cwm_add _ f g
theorem th_sub (f g : PS R) : A.th (f - g) = A.th f - A.th g := cwm_sub _ f g

theorem two_inv_smul_two [CharZero 𝕜] (f : PS R) : (2⁻¹ : 𝕜) • (2 * f) = f := by
  rw [two_mul, ← two_smul 𝕜 f, smul_smul, inv_mul_cancel₀ two_ne_zero, one_smul]

theorem Pf_add_Mf [CharZero 𝕜] (Q : Seqs R) : Q.Pf 𝕜 + Q.Mf 𝕜 = Q.Ss := by
  rw [Seqs.Pf, Seqs.Mf, ← smul_add, show Q.Ss + Q.Ds + (Q.Ss - Q.Ds) = 2 * Q.Ss by ring, two_inv_smul_two]

theorem Pf_sub_Mf [CharZero 𝕜] (Q : Seqs R) : Q.Pf 𝕜 - Q.Mf 𝕜 = Q.Ds := by
  rw [Seqs.Pf, Seqs.Mf, ← smul_sub, show Q.Ss + Q.Ds - (Q.Ss - Q.Ds) = 2 * Q.Ds by ring, two_inv_smul_two]

theorem Pf_sq_add_Mf_sq [CharZero 𝕜] (Q : Seqs R) :
    Q.Pf 𝕜 * Q.Pf 𝕜 + Q.Mf 𝕜 * Q.Mf 𝕜 = (2⁻¹ : 𝕜) • (Q.Ss * Q.Ss + Q.Ds * Q.Ds) := by
  rw [Seqs.Pf, Seqs.Mf, smul_mul_smul_comm, smul_mul_smul_comm, ← smul_add,
    show (Q.Ss + Q.Ds) * (Q.Ss + Q.Ds) + (Q.Ss - Q.Ds) * (Q.Ss - Q.Ds) = 2 * (Q.Ss * Q.Ss + Q.Ds * Q.Ds) by ring,
    ← smul_smul, two_inv_smul_two]

/-- The model in `p`, `m` is the model in `S`, `Δ_P`: `E3 + E4` is the sum equation and `E3 - E4` the
difference equation. -/
theorem eqs_iff_PM [CharZero 𝕜] (Q : Seqs R) : A.Eqs Q ↔ A.EqsPM Q := by
  have hP : Q.Pf 𝕜 = (2⁻¹ : 𝕜) • (Q.Ss + Q.Ds) := rfl
  have hM : Q.Mf 𝕜 = (2⁻¹ : 𝕜) • (Q.Ss - Q.Ds) := rfl
  set a : PS R := algebraMap 𝕜 (PS R) 2⁻¹ with ha_def
  have ha : a * 2 = 1 := by
    rw [ha_def, show (2 : PS R) = algebraMap 𝕜 (PS R) 2 from (map_ofNat _ 2).symm, ← map_mul,
      inv_mul_cancel₀ two_ne_zero, map_one]
  unfold Eqs EqsPM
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

/-- **Lemma B1(M).** For a projection that is idempotent, commutes with `∂_θ` and fixes `F` and the `K_k`, the
M-harmonic model in `c`, `b`, `p`, `m` has exactly one formal solution with the structure of Proposition 1 and every
order truncated. -/
theorem lemmaB1M [CharZero 𝕜] (hA : A.Proj) :
    ∃! Q : Seqs R, A.Ansatz Q ∧ A.Trunc Q ∧ A.Struct Q ∧ A.EqsPM Q := by
  refine (existsUnique_congr fun Q => ?_).1 (A.existsUnique_sol hA)
  rw [Sol, A.eqs_iff_PM]
  exact ⟨fun ⟨h1, h2, h3, h4⟩ => ⟨h1, h2, h4, h3⟩, fun ⟨h1, h2, h4, h3⟩ => ⟨h1, h2, h3, h4⟩⟩

end Data

/-! ### Proposition 1: no truncation -/

/-- The data of Proposition 1: the projection is the identity. -/
def full (d : R →ₗ[𝕜] R) (F : R) (K : ℕ → R) (ω : ℕ → 𝕜) : Data 𝕜 R := ⟨d, LinearMap.id, F, K, ω⟩

theorem full_proj (d : R →ₗ[𝕜] R) (F : R) (K : ℕ → R) (ω : ℕ → 𝕜) : (full d F K ω).Proj :=
  ⟨LinearMap.id_comp _, by
    show LinearMap.id ∘ₗ d = d ∘ₗ LinearMap.id; rw [LinearMap.id_comp, LinearMap.comp_id], rfl,
    fun _ => rfl⟩

theorem mapL_id (q : R[X]) : mapL (LinearMap.id : R →ₗ[𝕜] R) q = q := by ext j; simp

theorem pr_full (d : R →ₗ[𝕜] R) (F : R) (K : ℕ → R) (ω : ℕ → 𝕜) (f : PS R) : (full d F K ω).pr f = f := by
  refine PowerSeries.ext fun k => ?_
  simp only [Data.pr, cwm, coeff_cw, mapA_apply]
  exact mapL_id _

local notation "ε" => (PowerSeries.X : PS R)

/-- **Proposition 1.** For every `F`, every `ω_k` and every `K_k` (in any coefficient ring, with `∂_θ` any linear
map), the sum and difference equations with (E12), multiplied through by `ε = 1/n` (and the difference equation by its
denominator), have exactly one formal solution with `D_0 = 2xF` and the structure of the proposition. -/
theorem proposition1 [CharZero 𝕜] (d : R →ₗ[𝕜] R) (F : R) (K : ℕ → R) (ω : ℕ → 𝕜) :
    ∃! Q : Seqs R, (full d F K ω).Ansatz Q ∧ (full d F K ω).Struct Q ∧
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

/-! ### The first orders (eq:firstorders) -/

theorem constantCoeff_cw (L : R[X] → R[X]) (f : PS R) :
    PowerSeries.constantCoeff (cw L f) = L (PowerSeries.constantCoeff f) := by
  rw [← PowerSeries.coeff_zero_eq_constantCoeff_apply, coeff_cw,
    PowerSeries.coeff_zero_eq_constantCoeff_apply]

theorem constantCoeff_cwk (L : ℕ → R[X] → R[X]) (f : PS R) :
    PowerSeries.constantCoeff (cwk L f) = L 0 (PowerSeries.constantCoeff f) := by
  rw [← PowerSeries.coeff_zero_eq_constantCoeff_apply, coeff_cwk,
    PowerSeries.coeff_zero_eq_constantCoeff_apply]

theorem xD_C_mul_X_pow (a : R) (n : ℕ) : xD (C a * X ^ n) = C (n * a) * X ^ n := by
  ext j
  rw [coeff_xD, coeff_C_mul_X_pow, coeff_C_mul_X_pow]
  split_ifs with h
  · subst h; rw [nsmul_eq_mul]
  · simp

theorem mapL_C_mul_X_pow (L : R →ₗ[𝕜] R) (a : R) (n : ℕ) : mapL L (C a * X ^ n) = C (L a) * X ^ n := by
  ext j
  rw [coeff_mapL, coeff_C_mul_X_pow, coeff_C_mul_X_pow]
  split_ifs <;> simp

section firstOrders

variable (d : R →ₗ[𝕜] R) (F : R) (K : ℕ → R) (ω : ℕ → 𝕜)

@[simp] theorem full_d : (full d F K ω).d = d := rfl
@[simp] theorem full_P : (full d F K ω).P = LinearMap.id := rfl
@[simp] theorem full_F : (full d F K ω).F = F := rfl
@[simp] theorem full_K : (full d F K ω).K = K := rfl
@[simp] theorem full_ω : (full d F K ω).ω = ω := rfl

theorem half_C [CharZero 𝕜] : (C (algebraMap 𝕜 R 2⁻¹) : R[X]) * 2 = 1 := by
  rw [← map_ofNat (C : R →+* R[X]) 2, ← C_mul, ← map_ofNat (algebraMap 𝕜 R) 2, ← map_mul,
    inv_mul_cancel₀ two_ne_zero, map_one, C_1]

theorem map_algebraMap_mul (c : 𝕜) (y : R) : d (algebraMap 𝕜 R c * y) = algebraMap 𝕜 R c * d y := by
  rw [← Algebra.smul_def, map_smul, Algebra.smul_def]

theorem c0_ΔF (δ : PS R) : PowerSeries.constantCoeff ((full d F K ω).ΔF δ) = C (2 * F) * X := by
  simp [Data.ΔF, Data.D0]

theorem c0_Fβ [CharZero 𝕜] (β σ δ : PS R) :
    PowerSeries.constantCoeff ((full d F K ω).Fβ β σ δ) = C (2 * F ^ 2) * X ^ 2 := by
  simp only [Data.Fβ, Data.pr, cwm, constantCoeff_cw, Data.PMF, SF, bF, c0_ΔF, xd, map_sub, map_add, map_mul,
    map_one, PowerSeries.constantCoeff_X, PowerSeries.constantCoeff_smul, mapA_apply, full_P, mapL_id,
    zero_mul, sub_zero, add_zero, zero_add, one_mul]
  simp only [Algebra.smul_def, Polynomial.algebraMap_apply, map_pow, map_ofNat]
  linear_combination (2 * C F ^ 2 * X ^ 2) * half_C (𝕜 := 𝕜) (R := R)

theorem c0_argγ [CharZero 𝕜] (β γ σ δ : PS R) :
    PowerSeries.constantCoeff ((full d F K ω).argγ β γ σ δ) = C (2 * F ^ 2) * X ^ 2 := by
  simp only [Data.argγ, Data.pr, cwm, constantCoeff_cw, cF, c0_Fβ, map_sub, map_mul, map_one,
    PowerSeries.constantCoeff_X, mapA_apply, full_P, mapL_id, zero_mul, sub_zero, one_mul]

theorem c0_Om : PowerSeries.constantCoeff (full d F K ω).Om = C (algebraMap 𝕜 R (ω 0)) := rfl

theorem c0_xd (f : PS R) : PowerSeries.constantCoeff (xd f) = xD (PowerSeries.constantCoeff f) :=
  constantCoeff_cw _ f

theorem c0_th (f : PS R) :
    PowerSeries.constantCoeff ((full d F K ω).th f) = mapL d (PowerSeries.constantCoeff f) :=
  constantCoeff_cw _ f

theorem c0_pr (f : PS R) : PowerSeries.constantCoeff ((full d F K ω).pr f) = PowerSeries.constantCoeff f := by
  rw [Data.pr, cwm, constantCoeff_cw, mapA_apply, full_P, mapL_id]

theorem c0_Fσ (β γ σ δ : PS R) :
    PowerSeries.constantCoeff ((full d F K ω).Fσ β γ σ δ) =
      C (2 * (F + algebraMap 𝕜 R (ω 0) * d F)) * X ^ 2 := by
  rw [Data.Fσ, c0_pr]
  simp only [map_sub, map_add, map_mul, c0_xd, c0_th, c0_Om, xs, PowerSeries.constantCoeff_C,
    PowerSeries.constantCoeff_X, zero_mul, mul_zero, sub_zero, add_zero]
  rw [c0_ΔF, xD_C_mul_X, mapL_C_mul_X, two_mul F, map_add]
  simp only [map_add, map_ofNat]
  ring

theorem c0_argδ [CharZero 𝕜] (β γ σ δ : PS R) :
    PowerSeries.constantCoeff ((full d F K ω).argδ β γ σ δ) =
      C (2 * (algebraMap 𝕜 R (ω 0) ^ 2 * d (d F) + 3 * algebraMap 𝕜 R (ω 0) * d F + 2 * F - 2 * F ^ 3)) *
        X ^ 3 := by
  rw [Data.argδ, c0_pr]
  simp only [map_sub, map_add, map_mul, map_one, c0_xd, c0_th, c0_Om, c0_pr, xs, cF, PowerSeries.constantCoeff_C,
    PowerSeries.constantCoeff_X, zero_mul, sub_zero, add_zero, one_mul]
  have hd : d (2 * (F + algebraMap 𝕜 R (ω 0) * d F)) = 2 * (d F + algebraMap 𝕜 R (ω 0) * d (d F)) := by
    rw [two_mul, map_add, map_add, map_algebraMap_mul]; ring
  rw [c0_Fσ, c0_Fβ, c0_ΔF, xD_C_mul_X_pow, mapL_C_mul_X_pow, hd]
  simp only [map_mul, map_add, map_pow, map_ofNat, Nat.cast_ofNat]
  ring

/-- **The first orders (eq:firstorders).** With `ω_0 = a`, `F' = ∂_θ F` and `F'' = ∂_θ² F`, the solution of
Proposition 1 has `B_2 = 2x²F²`, `G_1 = F²(1 - x²)`, `S_1 = 2x²(F + aF')` and
`D_1 = x³(a²F'' + 3aF' + 2F - 2F³) + xK_1`. -/
theorem firstOrders [CharZero 𝕜] {Q : Seqs R} (hQ : (full d F K ω).Sol Q) :
    Q.B 2 = C (2 * F ^ 2) * X ^ 2 ∧ Q.G 1 = C (F ^ 2) * (1 - X ^ 2) ∧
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

/-! ### Controls: mutated statements proved false at one point

The point: `𝕜 = R = ℚ`, `∂_θ = id`, `F = 1`, `K_k = 0`, `ω_k = 1`, where `S_1 = 4x²`, `B_2 = 2x²`, `G_1 = 1 - x²`
and `D_1 = 4x³`. -/

/-- The data of the controls. -/
abbrev ctl : Data ℚ ℚ := full LinearMap.id 1 0 1

theorem ctl_orders {Q : Seqs ℚ} (hQ : ctl.Sol Q) :
    Q.B 2 = C 2 * X ^ 2 ∧ Q.G 1 = 1 - X ^ 2 ∧ Q.S 1 = C 4 * X ^ 2 ∧ Q.D 1 = C 4 * X ^ 3 := by
  obtain ⟨h1, h2, h3, h4⟩ := firstOrders LinearMap.id 1 0 1 hQ
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [h1]; norm_num
  · rw [h2]; norm_num
  · rw [h3]; norm_num
  · rw [h4]; norm_num

theorem ctl_sol : ∃ Q, ctl.Sol Q := (ctl.existsUnique_sol (full_proj _ _ _ _)).exists

/-- Control of `firstOrders` (B₂): `B_2 = x²F²` is false. -/
theorem firstOrders_control_B : ¬ ∀ Q : Seqs ℚ, ctl.Sol Q → Q.B 2 = C 1 * X ^ 2 := by
  intro h
  obtain ⟨Q, hQ⟩ := ctl_sol
  have := congrArg (coeff · 2) ((ctl_orders hQ).1.symm.trans (h Q hQ))
  simp at this

/-- Control of `firstOrders` (G₁): `G_1 = F²(1 + x²)` is false. -/
theorem firstOrders_control_G : ¬ ∀ Q : Seqs ℚ, ctl.Sol Q → Q.G 1 = 1 + X ^ 2 := by
  intro h
  obtain ⟨Q, hQ⟩ := ctl_sol
  have := congrArg (coeff · 2) ((ctl_orders hQ).2.1.symm.trans (h Q hQ))
  simp [coeff_one] at this
  norm_num at this

/-- Control of `firstOrders` (S₁): `S_1 = 2x²(F - ω_0 F')` is false. -/
theorem firstOrders_control_S : ¬ ∀ Q : Seqs ℚ, ctl.Sol Q → Q.S 1 = 0 := by
  intro h
  obtain ⟨Q, hQ⟩ := ctl_sol
  have := congrArg (coeff · 2) ((ctl_orders hQ).2.2.1.symm.trans (h Q hQ))
  simp at this

/-- Control of `firstOrders` (D₁): `-F³` in place of `-2F³` is false. -/
theorem firstOrders_control_D : ¬ ∀ Q : Seqs ℚ, ctl.Sol Q → Q.D 1 = C 5 * X ^ 3 := by
  intro h
  obtain ⟨Q, hQ⟩ := ctl_sol
  have := congrArg (coeff · 3) ((ctl_orders hQ).2.2.2.symm.trans (h Q hQ))
  simp at this

/-- Control of `proposition1`'s structure: `D_1 - K_1 x` does not start at `x⁵`. -/
theorem struct_control : ¬ ∃ Q : Seqs ℚ, ctl.Sol Q ∧ OddFrom 5 (Q.D 1 - C (ctl.K 1) * X) := by
  rintro ⟨Q, hQ, h⟩
  have := (h 3 (by rw [(ctl_orders hQ).2.2.2]; simp)).2
  omega

/-- Control of `sol_sym`: `P_0` is not even in `x`. -/
theorem sol_sym_control :
    ¬ ∀ Q : Seqs ℚ, ctl.Sol Q → ((2⁻¹ : ℚ) • (Q.S 0 + Q.D 0)).comp (-X) = (2⁻¹ : ℚ) • (Q.S 0 + Q.D 0) := by
  intro h
  obtain ⟨Q, hQ⟩ := ctl_sol
  have := congrArg (coeff · 1) (h Q hQ)
  rw [hQ.1.1, hQ.1.2.1] at this
  simp at this
  norm_num at this

/-- Control of `lemmaB1M`: without the coupling `[c (P + M)]/2`, the `P` equation fails. -/
theorem lemmaB1M_control :
    ¬ ∀ Q : Seqs ℚ, ctl.Sol Q →
      (PowerSeries.X : PS ℚ) * (xs * xd (Q.Pf ℚ) - ctl.pr (Q.cs * xd (Q.Pf ℚ))) =
        -((PowerSeries.X : PS ℚ) * (ctl.Om * xs * ctl.th (Q.Pf ℚ))) +
          (1 - PowerSeries.X) * ctl.pr (ctl.pr (Q.cs * (Q.bs - 1)) * Q.Pf ℚ) -
          PowerSeries.X * ctl.pr (Q.cs * Q.Pf ℚ) := by
  intro h
  obtain ⟨Q, hQ⟩ := ctl_sol
  have e3 := (((ctl.eqs_iff_PM Q).1 hQ.2.2.1).2.2.1)
  rw [h Q hQ, Data.Pf_add_Mf] at e3
  simp only [pr_full] at e3
  have e : (2⁻¹ : ℚ) • (Q.cs * Q.Ss) = 0 := by linear_combination -e3
  have := congrArg (PowerSeries.coeff 1) e
  rw [PowerSeries.coeff_smul, PowerSeries.coeff_mul, Finset.Nat.sum_antidiagonal_succ] at this
  simp [Seqs.cs, Seqs.Ss, hQ.1.1, hQ.1.2.2.1, (ctl_orders hQ).2.2.1] at this

/-- The sign of the shift `θ ↦ θ + π` on the harmonic class `a`. -/
def sgn (a : ZMod 2) : ℚ := if a = 0 then 1 else -1

@[simp] theorem sgn_zero : sgn 0 = 1 := by simp [sgn]

@[simp] theorem sgn_one : sgn 1 = -1 := by simp [sgn]

theorem sgn_add (a b : ZMod 2) : sgn (a + b) = sgn a * sgn b := by
  fin_cases a <;> fin_cases b <;> norm_num [sgn] <;> rfl

/-- The parity classes of `ℚ[T]` under `T ↦ -T` (`T = cos θ` under `θ ↦ θ + π`): `H 0` even, `H 1` odd. -/
def parH (a : ZMod 2) : Submodule ℚ ℚ[X] :=
  LinearMap.ker ((aeval (-X : ℚ[X])).toLinearMap - sgn a • LinearMap.id)

theorem mem_parH (a : ZMod 2) (p : ℚ[X]) : p ∈ parH a ↔ aeval (-X : ℚ[X]) p = sgn a • p := by
  rw [parH, LinearMap.mem_ker, LinearMap.sub_apply, sub_eq_zero, LinearMap.smul_apply, LinearMap.id_apply]
  rfl

/-- The data of the harmonic control: `∂_θ = 0`, `F = T`, `K_k = 0`, `ω_k = 1`. -/
abbrev ctlH : Data ℚ ℚ[X] := full 0 X 0 1

theorem ctlH_good : ctlH.Good parH := by
  refine ⟨⟨?_, ?_⟩, ?_, ?_, ?_, ?_⟩
  · rw [mem_parH, map_one, sgn_zero, one_smul]
  · intro a b r s hr hs
    rw [mem_parH] at hr hs ⊢
    rw [map_mul, hr, hs, smul_mul_smul_comm, sgn_add]
  · intro a r _; exact (parH a).zero_mem
  · intro a r hr; exact hr
  · show X ∈ parH 1
    rw [mem_parH, aeval_X, sgn_one, neg_one_smul]
  · intro k; exact (parH 1).zero_mem

/-- Control of `sol_harm`: at `F = T`, `S_1 = 2Tx²` has an odd harmonic, so the `S_k` are not all even. -/
theorem sol_harm_control : ¬ ∀ Q : Seqs ℚ[X], ctlH.Sol Q → ∀ k j, (Q.S k).coeff j ∈ parH 0 := by
  intro h
  obtain ⟨Q, hQ⟩ := (ctlH.existsUnique_sol (full_proj _ _ _ _)).exists
  have hS : Q.S 1 = C (2 * X) * X ^ 2 := by rw [(firstOrders 0 X 0 1 hQ).2.2.1]; simp
  have := h Q hQ 1 2
  rw [hS, coeff_C_mul_X_pow] at this
  simp only [↓reduceIte, mem_parH, map_mul, map_ofNat, aeval_X, sgn_zero, one_smul] at this
  have := congrArg (coeff · 1) this
  norm_num at this

end

end DSS.Proposition1
