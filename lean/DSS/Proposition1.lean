import Mathlib

/-!
# Proposition 1 and Lemma B1(M) of the math paper (#1135)

WORK IN PROGRESS.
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

end

end DSS.Proposition1
