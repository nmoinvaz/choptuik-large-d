import Mathlib
import DSS.B5Geometry

/-!
# B5(1), Lemma 5: the three kernel integrals (proof/B5_inner.md §3; proof/FORMAL.md row 45; #1314)

The setting of `DSS/B5Geometry.lean`: κ ∈ (0, π/4], d = e^{−iα_z}, U = 1/z. The note's Lemma 5 bounds three arc-length
integrals along the backward paths of the working domain. Each path is parametrized and its |dt| is `‖deriv path‖ ds`.

* **Fast** (`fast_kernel`). γ_Φ(U) = {t_s = 1/(U + s d) : 0 ≤ s ≤ s_e}. If |g(t)| ≤ G|t|^q on it (q ≥ −2),
  |z| = |1/U| ≤ Z and a − (q + 2) sin κ Z > 0 with a = sin κ/2, then
  ∫ |e^{1/(2t) − 1/(2z)}| |g(t)| |dt| ≤ G |z|^{q+2}/(a − (q + 2) sin κ Z).
  The proof is the note's: |dt| = ds/|U_s|² (`norm_deriv_pathF`), |e^{(U_s − U)/2}| = e^{−as} and the ratio bound of
  Lemma 4.3 give the integrand ≤ G|z|^{q+2} e^{−(a − (q+2) sin κ Z) s}.
* **Slow, radial** (`slow_kernel`). γ_r(z) = {t_ρ = (ρ/|z|) z : r ≤ ρ ≤ |z|} (the modulus of t_ρ is ρ). If
  |g(t)| ≤ G|t|^q with q > −1, then ∫ |g| |dt| ≤ G |z|^{q+1}/(q + 1).
* **b-mode, radial** (`bmode_kernel`). For ε > 0 (the note's ε = 1/n, so (1 + ε)/(2ε) = (n + 1)/2 and 2ε/(1 + ε)
  = 2/(n + 1)), ∫ |(t/z)^{(1+ε)/(2ε)}| |g(t)| |dt| ≤ (2ε/(1 + ε)) S for any S ≥ |t g(t)| on the path
  (S = sup is the note's bound).

The hypotheses are the note's. In the fast and slow bounds a constant G ≥ 0 is not assumed: it follows from the
bound at the start of the path. Here g is any ℂ-valued function; the note's g is a norm of a vector, which only enters
through `‖g t‖`. Integrals are interval integrals of Lean, which are 0 for a non-integrable integrand, so integrability
of g is not needed (the bound shows the integrand is dominated by an integrable function).

Not in Lean: that the integrands of B5(1) (the differences W, the rates G⁰, Δ_ε, r_Φ, Ξ) satisfy |g(t)| ≤ G|t|^q,
and the numbers a, κ, Z, q of the lemma.

Each theorem that is not a control has a mutation in `review/MustFail1314c.lean`; the controls are statements proved
false: `fast_control` (the fast bound without the hypothesis b > 0, at q = −2 and a = 0 the integral of 1 is s_e) and
`slow_control` (the slow bound with the exponent q instead of q + 1).
-/

namespace DSS.B5Kernels

open Complex Set MeasureTheory intervalIntegral Filter Topology DSS.B5Geometry
open scoped Real

noncomputable section

/-- The fast path t_s = 1/(U + s d). -/
def pathF (κ : ℝ) (U : ℂ) (s : ℝ) : ℂ := (U + (s : ℂ) * dd κ)⁻¹

theorem hasDerivAt_pathF (κ : ℝ) (U : ℂ) (s : ℝ) (h : U + (s : ℂ) * dd κ ≠ 0) :
    HasDerivAt (pathF κ U) (-(dd κ) / (U + (s : ℂ) * dd κ) ^ 2) s := by
  have h1 : HasDerivAt (fun s : ℝ => U + (s : ℂ) * dd κ) (dd κ) s := by
    simpa using ((hasDerivAt_id s).ofReal_comp.mul_const (dd κ)).const_add U
  exact h1.inv h

/-- |dt| = ds/|U_s|². -/
theorem norm_deriv_pathF (κ : ℝ) (U : ℂ) (s : ℝ) (h : U + (s : ℂ) * dd κ ≠ 0) :
    ‖deriv (pathF κ U) s‖ = (‖U + (s : ℂ) * dd κ‖ ^ 2)⁻¹ := by
  rw [(hasDerivAt_pathF κ U s h).deriv, norm_div, norm_neg, norm_dd, norm_pow]
  simp

theorem norm_pathF (κ : ℝ) (U : ℂ) (s : ℝ) : ‖pathF κ U s‖ = ‖U + (s : ℂ) * dd κ‖⁻¹ := by
  simp [pathF]

/-- The integrand of the fast kernel is bounded by G |z|^{q+2} e^{−b s}, pointwise on s ≥ 0. -/
theorem fast_pointwise {κ : ℝ} (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) (hU0 : U ≠ 0)
    {Z : ℝ} (hZ : ‖U⁻¹‖ ≤ Z) {q G : ℝ} (hq : -2 ≤ q) {g : ℂ → ℂ} {s : ℝ} (hs : 0 ≤ s)
    (hG : 0 ≤ G) (hg : ‖g (pathF κ U s)‖ ≤ G * ‖pathF κ U s‖ ^ q) :
    ‖Complex.exp (1 / (2 * pathF κ U s) - 1 / (2 * U⁻¹))‖ * ‖g (pathF κ U s)‖ * ‖deriv (pathF κ U) s‖ ≤
      G * ‖U⁻¹‖ ^ (q + 2) *
        Real.exp (-(Real.sin κ / 2 - (q + 2) * Real.sin κ * Z) * s) := by
  have hρ : 0 < ‖U‖ := norm_pos_iff.2 hU0
  have hc := cos_pos_κ hκ0 hκ1
  have hR : 0 < ‖U + (s : ℂ) * dd κ‖ :=
    lt_of_lt_of_le (mul_pos hc hρ) (cos_mul_le_norm_move hκ0 hκ1 hU hs)
  have hne : U + (s : ℂ) * dd κ ≠ 0 := norm_pos_iff.1 hR
  set R := ‖U + (s : ℂ) * dd κ‖ with hRdef
  set ρ := ‖U‖ with hρdef
  set p : ℝ := q + 2 with hp
  have hp0 : 0 ≤ p := by linarith
  -- the three factors
  have e1 : ‖Complex.exp (1 / (2 * pathF κ U s) - 1 / (2 * U⁻¹))‖ = Real.exp (-(Real.sin κ / 2) * s) := by
    rw [← norm_exp_move κ U s]
    congr 2
    simp only [pathF, one_div, mul_inv, inv_inv]
    have : (2 : ℂ) ≠ 0 := two_ne_zero
    field_simp
    try ring
  have e2 := norm_deriv_pathF κ U s hne
  have e3 := norm_pathF κ U s
  rw [e1, e2]
  -- the power of R
  have hRp : (R⁻¹) ^ q * (R ^ 2)⁻¹ = R ^ (-p) := by
    rw [Real.inv_rpow hR.le, ← Real.rpow_neg hR.le, hp, show (R ^ 2)⁻¹ = R ^ (-(2 : ℝ)) by
      rw [Real.rpow_neg hR.le]; norm_cast, ← Real.rpow_add hR]
    congr 1; ring
  -- ratio bound
  have hratio := ratio_le hκ0 hκ1 hU hU0 hs
  set y := max (cc κ U) 0 * s / ρ with hy
  have hy0 : 0 ≤ y := by
    have : 0 ≤ max (cc κ U) 0 := le_max_right _ _
    positivity
  have hsq : (ρ / R) ^ 2 ≤ (Real.exp y) ^ 2 := by
    rw [div_pow, ← Real.exp_nat_mul]
    convert hratio using 2
    rw [hy]
    push_cast; ring
  have h1 : ρ / R ≤ Real.exp y := (pow_le_pow_iff_left₀ (by positivity) (Real.exp_pos y).le (by norm_num)).1 hsq
  have h2 : (ρ / R) ^ p ≤ Real.exp (y * p) := by
    rw [Real.exp_mul]
    exact Real.rpow_le_rpow (by positivity) h1 hp0
  have h3 : R ^ (-p) ≤ ‖U⁻¹‖ ^ p * Real.exp (y * p) := by
    have : R ^ (-p) = ‖U⁻¹‖ ^ p * (ρ / R) ^ p := by
      have hρp : 0 < ρ ^ p := Real.rpow_pos_of_pos hρ p
      have hRp' : 0 < R ^ p := Real.rpow_pos_of_pos hR p
      rw [norm_inv, Real.inv_rpow hρ.le, Real.div_rpow hρ.le hR.le, Real.rpow_neg hR.le]
      field_simp
    rw [this]
    exact mul_le_mul_of_nonneg_left h2 (by positivity)
  have hexp : y * p ≤ p * Real.sin κ * Z * s := by
    have hcs := ccplus_le_sin hκ0 hκ1 hU
    have hinv : ρ⁻¹ ≤ Z := by rwa [norm_inv] at hZ
    have : y = max (cc κ U) 0 * s * ρ⁻¹ := by rw [hy]; ring
    rw [this]
    have h0 : 0 ≤ max (cc κ U) 0 := le_max_right _ _
    have hsin := sin_pos_κ hκ0 hκ1
    calc max (cc κ U) 0 * s * ρ⁻¹ * p ≤ Real.sin κ * s * Z * p := by
          gcongr
      _ = p * Real.sin κ * Z * s := by ring
  -- assemble
  have hbound : ‖g (pathF κ U s)‖ ≤ G * (R⁻¹) ^ q := by rwa [e3] at hg
  calc Real.exp (-(Real.sin κ / 2) * s) * ‖g (pathF κ U s)‖ * (R ^ 2)⁻¹
      ≤ Real.exp (-(Real.sin κ / 2) * s) * (G * (R⁻¹) ^ q) * (R ^ 2)⁻¹ := by
        gcongr
    _ = G * (Real.exp (-(Real.sin κ / 2) * s) * R ^ (-p)) := by
        rw [← hRp]; ring
    _ ≤ G * (Real.exp (-(Real.sin κ / 2) * s) * (‖U⁻¹‖ ^ p * Real.exp (y * p))) := by
        gcongr
    _ ≤ G * (Real.exp (-(Real.sin κ / 2) * s) * (‖U⁻¹‖ ^ p * Real.exp (p * Real.sin κ * Z * s))) := by
        gcongr
    _ = G * ‖U⁻¹‖ ^ p * Real.exp (-(Real.sin κ / 2 - p * Real.sin κ * Z) * s) := by
        have : Real.exp (-(Real.sin κ / 2 - p * Real.sin κ * Z) * s) =
            Real.exp (-(Real.sin κ / 2) * s) * Real.exp (p * Real.sin κ * Z * s) := by
          rw [← Real.exp_add]; congr 1; ring
        rw [this]; ring

theorem integral_exp_neg_le {b C se : ℝ} (hb : 0 < b) (hC : 0 ≤ C) (_hse : 0 ≤ se) :
    ∫ x in (0 : ℝ)..se, C * Real.exp (-(b * x)) ≤ C / b := by
  have hd : ∀ x ∈ uIcc (0 : ℝ) se, HasDerivAt (fun x : ℝ => -(C / b) * Real.exp (-(b * x)))
      (C * Real.exp (-(b * x))) x := by
    intro x _
    have h1 : HasDerivAt (fun x : ℝ => Real.exp (-(b * x))) (Real.exp (-(b * x)) * -(b * 1)) x :=
      (((hasDerivAt_id x).const_mul b).neg).exp
    have h2 := h1.const_mul (-(C / b))
    convert h2 using 1
    field_simp
    try ring
  have := integral_eq_sub_of_hasDerivAt hd
    ((by fun_prop : Continuous fun x : ℝ => C * Real.exp (-(b * x))).intervalIntegrable _ _)
  rw [this]
  simp only [mul_zero, neg_zero, Real.exp_zero, mul_one]
  have : 0 < Real.exp (-(b * se)) := Real.exp_pos _
  have hCb : 0 ≤ C / b := by positivity
  nlinarith

/-- **Lemma 5, fast.** -/
theorem fast_kernel {κ : ℝ} (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) (hU0 : U ≠ 0)
    {Z : ℝ} (hZ : ‖U⁻¹‖ ≤ Z) {q G : ℝ} (hq : -2 ≤ q) {se : ℝ} (hse : 0 ≤ se) {g : ℂ → ℂ}
    (hg : ∀ s ∈ Icc 0 se, ‖g (pathF κ U s)‖ ≤ G * ‖pathF κ U s‖ ^ q)
    (hb : 0 < Real.sin κ / 2 - (q + 2) * Real.sin κ * Z) :
    ∫ s in (0 : ℝ)..se, ‖Complex.exp (1 / (2 * pathF κ U s) - 1 / (2 * U⁻¹))‖ * ‖g (pathF κ U s)‖ *
        ‖deriv (pathF κ U) s‖ ≤
      G * ‖U⁻¹‖ ^ (q + 2) / (Real.sin κ / 2 - (q + 2) * Real.sin κ * Z) := by
  set b := Real.sin κ / 2 - (q + 2) * Real.sin κ * Z with hbdef
  -- G is non-negative: the bound at s = 0
  have hG : 0 ≤ G := by
    have h0 := hg 0 ⟨le_rfl, hse⟩
    have hne : pathF κ U 0 ≠ 0 := by simp [pathF, hU0]
    have hpos : 0 < ‖pathF κ U 0‖ ^ q := Real.rpow_pos_of_pos (norm_pos_iff.2 hne) q
    have := (norm_nonneg _).trans h0
    exact (mul_nonneg_iff_of_pos_right hpos).1 this
  set C := G * ‖U⁻¹‖ ^ (q + 2) with hCdef
  have hC : 0 ≤ C := by positivity
  rw [intervalIntegral.integral_of_le hse]
  calc ∫ s in Ioc (0 : ℝ) se, ‖Complex.exp (1 / (2 * pathF κ U s) - 1 / (2 * U⁻¹))‖ * ‖g (pathF κ U s)‖ *
          ‖deriv (pathF κ U) s‖
      ≤ ∫ s in Ioc (0 : ℝ) se, C * Real.exp (-(b * s)) := by
        refine integral_mono_of_nonneg (ae_of_all _ fun s => by show (0 : ℝ) ≤ _; positivity)
          ((by fun_prop : Continuous fun x : ℝ => C * Real.exp (-(b * x))).integrableOn_Ioc) ?_
        refine (ae_restrict_iff' measurableSet_Ioc).2 (ae_of_all _ fun s hs => ?_)
        have := fast_pointwise hκ0 hκ1 hU hU0 hZ hq hs.1.le hG (hg s ⟨hs.1.le, hs.2⟩)
        refine this.trans (le_of_eq ?_)
        rw [hCdef, hbdef, neg_mul]
    _ = ∫ s in (0 : ℝ)..se, C * Real.exp (-(b * s)) := (intervalIntegral.integral_of_le hse).symm
    _ ≤ C / b := integral_exp_neg_le hb hC hse

/-- The radial path γ_r(z): t_ρ = (ρ/|z|) z, of modulus ρ. -/
def pathR (z : ℂ) (ρ : ℝ) : ℂ := ((ρ / ‖z‖ : ℝ) : ℂ) * z

theorem norm_pathR {z : ℂ} (hz : z ≠ 0) {ρ : ℝ} (hρ : 0 ≤ ρ) : ‖pathR z ρ‖ = ρ := by
  have hz0 : 0 < ‖z‖ := norm_pos_iff.2 hz
  rw [pathR, norm_mul, Complex.norm_real, Real.norm_of_nonneg (by positivity)]
  field_simp

theorem hasDerivAt_pathR (z : ℂ) (ρ : ℝ) : HasDerivAt (pathR z) (((1 / ‖z‖ : ℝ) : ℂ) * z) ρ := by
  have h1 : HasDerivAt (fun ρ : ℝ => ρ / ‖z‖) (1 / ‖z‖) ρ := (hasDerivAt_id ρ).div_const ‖z‖
  exact (h1.ofReal_comp).mul_const z

theorem norm_deriv_pathR {z : ℂ} (hz : z ≠ 0) (ρ : ℝ) : ‖deriv (pathR z) ρ‖ = 1 := by
  have hz0 : 0 < ‖z‖ := norm_pos_iff.2 hz
  rw [(hasDerivAt_pathR z ρ).deriv, norm_mul, Complex.norm_real, Real.norm_of_nonneg (by positivity)]
  field_simp

theorem pathR_end {z : ℂ} (hz : z ≠ 0) : pathR z ‖z‖ = z := by
  have hz0 : 0 < ‖z‖ := norm_pos_iff.2 hz
  simp [pathR, div_self hz0.ne']

/-- **Lemma 5, slow (radial).** -/
theorem slow_kernel {z : ℂ} (hz : z ≠ 0) {r : ℝ} (hr : 0 < r) (hrz : r ≤ ‖z‖) {q G : ℝ} (hq : -1 < q)
    {g : ℂ → ℂ} (hg : ∀ ρ ∈ Icc r ‖z‖, ‖g (pathR z ρ)‖ ≤ G * ‖pathR z ρ‖ ^ q) :
    ∫ ρ in r..‖z‖, ‖g (pathR z ρ)‖ * ‖deriv (pathR z) ρ‖ ≤ G * ‖z‖ ^ (q + 1) / (q + 1) := by
  have hG : 0 ≤ G := by
    have h0 := hg r ⟨le_rfl, hrz⟩
    rw [norm_pathR hz hr.le] at h0
    exact (mul_nonneg_iff_of_pos_right (Real.rpow_pos_of_pos hr q)).1 ((norm_nonneg _).trans h0)
  have hq1 : 0 < q + 1 := by linarith
  rw [intervalIntegral.integral_of_le hrz]
  calc ∫ ρ in Ioc r ‖z‖, ‖g (pathR z ρ)‖ * ‖deriv (pathR z) ρ‖
      ≤ ∫ ρ in Ioc r ‖z‖, G * ρ ^ q := by
        refine integral_mono_of_nonneg (ae_of_all _ fun ρ => by show (0 : ℝ) ≤ _; positivity) ?_ ?_
        · have : IntervalIntegrable (fun ρ : ℝ => G * ρ ^ q) volume r ‖z‖ :=
            (intervalIntegral.intervalIntegrable_rpow' hq).const_mul G
          exact (intervalIntegrable_iff_integrableOn_Ioc_of_le hrz).1 this
        · refine (ae_restrict_iff' measurableSet_Ioc).2 (ae_of_all _ fun ρ hρ => ?_)
          beta_reduce
          have hρ0 : 0 < ρ := hr.trans hρ.1
          have := hg ρ ⟨hρ.1.le, hρ.2⟩
          rw [norm_pathR hz hρ0.le] at this
          rw [norm_deriv_pathR hz, mul_one]
          exact this
    _ = ∫ ρ in r..‖z‖, G * ρ ^ q := (intervalIntegral.integral_of_le hrz).symm
    _ = G * ((‖z‖ ^ (q + 1) - r ^ (q + 1)) / (q + 1)) := by
        rw [intervalIntegral.integral_const_mul, integral_rpow (Or.inl hq)]
    _ ≤ G * ‖z‖ ^ (q + 1) / (q + 1) := by
        have : 0 ≤ r ^ (q + 1) := Real.rpow_nonneg hr.le _
        rw [mul_div_assoc']
        gcongr
        linarith

/-- **Lemma 5, b-mode (radial).** With P = (1 + ε)/(2ε). -/
theorem bmode_kernel {z : ℂ} (hz : z ≠ 0) {r : ℝ} (hr : 0 < r) (hrz : r ≤ ‖z‖) {ε : ℝ} (hε : 0 < ε)
    {g : ℂ → ℂ} {S : ℝ} (hS : ∀ ρ ∈ Icc r ‖z‖, ‖pathR z ρ * g (pathR z ρ)‖ ≤ S) :
    ∫ ρ in r..‖z‖, ‖(pathR z ρ / z) ^ (((1 + ε) / (2 * ε) : ℝ) : ℂ)‖ * ‖g (pathR z ρ)‖ *
        ‖deriv (pathR z) ρ‖ ≤ 2 * ε / (1 + ε) * S := by
  have hz0 : 0 < ‖z‖ := norm_pos_iff.2 hz
  set P : ℝ := (1 + ε) / (2 * ε) with hP
  have hP0 : 0 < P := by positivity
  have hS0 : 0 ≤ S := by
    have := hS r ⟨le_rfl, hrz⟩
    exact (norm_nonneg _).trans this
  have hzP : 0 < ‖z‖ ^ P := Real.rpow_pos_of_pos hz0 P
  have hε0 : ε ≠ 0 := hε.ne'
  have h1ε : 1 + ε ≠ 0 := by positivity
  rw [intervalIntegral.integral_of_le hrz]
  calc ∫ ρ in Ioc r ‖z‖, ‖(pathR z ρ / z) ^ ((P : ℝ) : ℂ)‖ * ‖g (pathR z ρ)‖ * ‖deriv (pathR z) ρ‖
      ≤ ∫ ρ in Ioc r ‖z‖, (S / ‖z‖ ^ P) * ρ ^ (P - 1) := by
        refine integral_mono_of_nonneg (ae_of_all _ fun ρ => by show (0 : ℝ) ≤ _; positivity) ?_ ?_
        · have : IntervalIntegrable (fun ρ : ℝ => (S / ‖z‖ ^ P) * ρ ^ (P - 1)) volume r ‖z‖ :=
            (intervalIntegral.intervalIntegrable_rpow' (by linarith : -1 < P - 1)).const_mul _
          exact (intervalIntegrable_iff_integrableOn_Ioc_of_le hrz).1 this
        · refine (ae_restrict_iff' measurableSet_Ioc).2 (ae_of_all _ fun ρ hρ => ?_)
          beta_reduce
          have hρ0 : 0 < ρ := hr.trans hρ.1
          have hS' := hS ρ ⟨hρ.1.le, hρ.2⟩
          have hn := norm_pathR hz hρ0.le
          rw [norm_mul, hn] at hS'
          have hq : pathR z ρ / z = ((ρ / ‖z‖ : ℝ) : ℂ) := by
            unfold pathR; field_simp
          rw [hq, Complex.norm_cpow_eq_rpow_re_of_pos (by positivity), Complex.ofReal_re, norm_deriv_pathR hz,
            mul_one, Real.div_rpow hρ0.le hz0.le]
          have hg : ‖g (pathR z ρ)‖ ≤ S / ρ := by rw [le_div_iff₀ hρ0]; linarith
          have hrp : ρ ^ (P - 1) = ρ ^ P / ρ := by
            rw [Real.rpow_sub_one hρ0.ne']
          rw [hrp]
          calc ρ ^ P / ‖z‖ ^ P * ‖g (pathR z ρ)‖ ≤ ρ ^ P / ‖z‖ ^ P * (S / ρ) := by gcongr
            _ = S / ‖z‖ ^ P * (ρ ^ P / ρ) := by ring
    _ = ∫ ρ in r..‖z‖, (S / ‖z‖ ^ P) * ρ ^ (P - 1) := (intervalIntegral.integral_of_le hrz).symm
    _ = (S / ‖z‖ ^ P) * ((‖z‖ ^ (P - 1 + 1) - r ^ (P - 1 + 1)) / (P - 1 + 1)) := by
        rw [intervalIntegral.integral_const_mul, integral_rpow (Or.inl (by linarith))]
    _ ≤ 2 * ε / (1 + ε) * S := by
        have h1 : P - 1 + 1 = P := by ring
        rw [h1]
        have hrP : 0 ≤ r ^ P := Real.rpow_nonneg hr.le _
        have h2 : 2 * ε / (1 + ε) = 1 / P := by
          rw [hP]; field_simp
        rw [h2]
        have : (S / ‖z‖ ^ P) * ((‖z‖ ^ P - r ^ P) / P) = S / P * (1 - r ^ P / ‖z‖ ^ P) := by
          field_simp
        rw [this]
        have h3 : 0 ≤ r ^ P / ‖z‖ ^ P := by positivity
        have h4 : 0 ≤ S / P := by positivity
        calc S / P * (1 - r ^ P / ‖z‖ ^ P) ≤ S / P * 1 := by gcongr; linarith
          _ = 1 / P * S := by ring

/-! ### Controls -/

/-- **Control.** The hypothesis b > 0 of the fast bound cannot be dropped: at κ = π/4, U = 1, Z = 1, q = 0 the
denominator is negative while the integral is not. -/
theorem fast_control :
    ¬ ∀ (κ : ℝ), 0 < κ → κ ≤ π / 4 → ∀ U : ℂ, InSector κ U → U ≠ 0 → ∀ Z : ℝ, ‖U⁻¹‖ ≤ Z → ∀ q G : ℝ,
      -2 ≤ q → ∀ se : ℝ, 0 ≤ se → ∀ g : ℂ → ℂ,
      (∀ s ∈ Icc 0 se, ‖g (pathF κ U s)‖ ≤ G * ‖pathF κ U s‖ ^ q) →
      ∫ s in (0 : ℝ)..se, ‖Complex.exp (1 / (2 * pathF κ U s) - 1 / (2 * U⁻¹))‖ * ‖g (pathF κ U s)‖ *
          ‖deriv (pathF κ U) s‖ ≤
        G * ‖U⁻¹‖ ^ (q + 2) / (Real.sin κ / 2 - (q + 2) * Real.sin κ * Z) := by
  intro h
  have hκ0 : 0 < π / 4 := by positivity
  have hsec : InSector (π / 4) 1 := by
    unfold InSector alpha
    simp
    linarith [Real.pi_pos]
  have := h (π / 4) hκ0 le_rfl 1 hsec one_ne_zero 1 (by simp) 0 1 (by norm_num) 1 zero_le_one (fun _ => 1)
    (fun s _ => by simp)
  have hnn : 0 ≤ ∫ s in (0 : ℝ)..1, ‖Complex.exp (1 / (2 * pathF (π / 4) 1 s) - 1 / (2 * (1 : ℂ)⁻¹))‖ *
      ‖(fun _ : ℂ => (1 : ℂ)) (pathF (π / 4) 1 s)‖ * ‖deriv (pathF (π / 4) 1) s‖ :=
    intervalIntegral.integral_nonneg zero_le_one (fun s _ => by positivity)
  have hsin : 0 < Real.sin (π / 4) := Real.sin_pos_of_pos_of_lt_pi hκ0 (by linarith [Real.pi_pos])
  have hneg : (1 : ℝ) * ‖(1 : ℂ)⁻¹‖ ^ ((0 : ℝ) + 2) /
      (Real.sin (π / 4) / 2 - ((0 : ℝ) + 2) * Real.sin (π / 4) * 1) < 0 := by
    apply div_neg_of_pos_of_neg
    · simp
    · nlinarith
  linarith

/-- **Control.** The slow bound with q + 2 in the denominator is false: at z = 1, r = 1/4, q = 0, G = 1 the integral is
3/4 and the bound 1/2. -/
theorem slow_control :
    ¬ ∀ {z : ℂ}, z ≠ 0 → ∀ {r : ℝ}, 0 < r → r ≤ ‖z‖ → ∀ {q G : ℝ}, -1 < q → ∀ {g : ℂ → ℂ},
      (∀ ρ ∈ Icc r ‖z‖, ‖g (pathR z ρ)‖ ≤ G * ‖pathR z ρ‖ ^ q) →
      ∫ ρ in r..‖z‖, ‖g (pathR z ρ)‖ * ‖deriv (pathR z) ρ‖ ≤ G * ‖z‖ ^ (q + 1) / (q + 2) := by
  intro h
  have := @h 1 one_ne_zero (1 / 4) (by norm_num) (by simp; norm_num) 0 1 (by norm_num) (fun _ => 1)
    (fun ρ hρ => by
      rw [norm_pathR one_ne_zero (by simp at hρ ⊢; linarith [hρ.1])]
      simp)
  simp only [norm_one, norm_deriv_pathR one_ne_zero, mul_one, intervalIntegral.integral_const, smul_eq_mul,
    Real.one_rpow, zero_add] at this
  norm_num at this

end

end DSS.B5Kernels
