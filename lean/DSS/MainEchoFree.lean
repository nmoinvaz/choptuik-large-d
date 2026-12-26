import DSS.MainEchoFreeLemmas

/-!
# Smooth echo-free solutions of the Einstein–scalar equations (#1329): the statements, to be read with nothing but Mathlib
Not said: that these are all of them (`theorem1` gives one for each interval (k, k + 1) of N, more are seen; solutions for n ≥ 4 exist and are not here);
that the center r = 0 is in the region (it is not, t < 0 < r; the profiles of a, α, φ are analytic at x = 0 and a = α = 1 there);
anything on uniqueness, on stability, or on D = n + 2 ≥ 6.
-/

namespace DSS.MainEchoFree

open Set Real
open scoped ContDiff

noncomputable section

/-- The partial derivative of f(t, r) in t. -/
def Dt (f : ℝ → ℝ → ℝ) (t r : ℝ) : ℝ := deriv (fun s => f s r) t

/-- The partial derivative of f(t, r) in r. -/
def Dr (f : ℝ → ℝ → ℝ) (t r : ℝ) : ℝ := deriv (fun ρ => f t ρ) r

/-- The points (t, r) with t < 0 < r and x = r/(−t) < X. -/
def Region (X : ℝ) : Set (ℝ × ℝ) := {q | q.1 < 0 ∧ 0 < q.2 ∧ q.2 < X * -q.1}

/-- **The Einstein equations with a massless scalar field**, Ric = dφ ⊗ dφ, in D = n + 2 dimensions (n real, n > 1), for the
spherically symmetric metric ds² = −α² dt² + a² dr² + r² dΩ_n² and a field φ, all functions of (t, r) on an open set U inside
t < 0 < r. With Φ = ∂_r φ and Π = a ∂_t φ / α the four equations, each from one component of the covariant system:
* `hamiltonian`: G^t_t = T^t_t (the constraint on t = const), solved for ∂_r a;
* `slicing`: G^r_r = T^r_r (polar slicing), solved for ∂_r α;
* `momentum`: the momentum constraint R_tr = ∂_t φ ∂_r φ, that is n ∂_t a/(r a) = ∂_t φ ∂_r φ;
* `wave`: □φ = 0, that is ∂_t (a ∂_t φ / α) = r⁻ⁿ ∂_r (rⁿ α ∂_r φ / a).
With T_μν = ∂_μ φ ∂_ν φ − ½ g_μν (∂φ)², the angular components follow (Bianchi identity). Not in Lean: that these four are the
covariant system. `lean/review/check_leanmain.py` checks it with sympy, on the metric written out for n = 2, 3, 4 and for a symbolic n
with the warped-product Ricci tensor (equal to the written-out one at n = 2, 3, 4): the four imply every component of Ric − dφ ⊗ dφ,
and they are G^t_t − T^t_t, G^r_r − T^r_r, R_tr − ∂_t φ ∂_r φ and □φ up to the factors −n/(r a³), n/(r a² α), n/(r a) and −1/(a α).
The solutions are C² (so that `deriv` is the partial derivative) with a, α > 0. -/
structure EinsteinScalar (n : ℝ) (U : Set (ℝ × ℝ)) (a α φ : ℝ → ℝ → ℝ) : Prop where
  isOpen : IsOpen U
  domain : ∀ q ∈ U, q.1 < 0 ∧ 0 < q.2
  smooth_a : ContDiffOn ℝ 2 (fun q : ℝ × ℝ => a q.1 q.2) U
  smooth_α : ContDiffOn ℝ 2 (fun q : ℝ × ℝ => α q.1 q.2) U
  smooth_φ : ContDiffOn ℝ 2 (fun q : ℝ × ℝ => φ q.1 q.2) U
  pos : ∀ q ∈ U, 0 < a q.1 q.2 ∧ 0 < α q.1 q.2
  hamiltonian : ∀ q ∈ U, Dr a q.1 q.2 = a q.1 q.2 * (-(n - 1) * (a q.1 q.2 ^ 2 - 1) / (2 * q.2) +
    q.2 * (Dr φ q.1 q.2 ^ 2 + (a q.1 q.2 * Dt φ q.1 q.2 / α q.1 q.2) ^ 2) / (2 * n))
  slicing : ∀ q ∈ U, Dr α q.1 q.2 = α q.1 q.2 * ((n - 1) * (a q.1 q.2 ^ 2 - 1) / (2 * q.2) +
    q.2 * (Dr φ q.1 q.2 ^ 2 + (a q.1 q.2 * Dt φ q.1 q.2 / α q.1 q.2) ^ 2) / (2 * n))
  momentum : ∀ q ∈ U, Dt a q.1 q.2 = q.2 * a q.1 q.2 * Dt φ q.1 q.2 * Dr φ q.1 q.2 / n
  wave : ∀ q ∈ U, Dt (fun t r => a t r * Dt φ t r / α t r) q.1 q.2 =
    (q.2 ^ n)⁻¹ * Dr (fun t r => r ^ n * α t r * Dr φ t r / a t r) q.1 q.2

/-- **An echo-free solution** with drift δ on the region 0 < x < xc + d, x = r/(−t): a and α are functions of x alone,
φ = δ log(−t) + F(x) (self-similar up to the drift); a, α, φ are C^∞ on the region, which contains the light cone x = xc,
where the speed of radial light α/a equals x, with α/a > x inside and α/a < x outside; and at the center, x → 0, the
profiles of a, α and F are analytic at 0, with a = α = 1 there. -/
def EchoFree (δ : ℝ) (a α φ : ℝ → ℝ → ℝ) (xc d : ℝ) : Prop :=
  0 < xc ∧ 0 < d ∧ ∃ A L F : ℝ → ℝ,
    (∀ q ∈ Region (xc + d), a q.1 q.2 = A (q.2 / -q.1) ∧ α q.1 q.2 = L (q.2 / -q.1) ∧
      φ q.1 q.2 = δ * log (-q.1) + F (q.2 / -q.1)) ∧
    ContDiffOn ℝ ∞ (fun q : ℝ × ℝ => a q.1 q.2) (Region (xc + d)) ∧
    ContDiffOn ℝ ∞ (fun q : ℝ × ℝ => α q.1 q.2) (Region (xc + d)) ∧
    ContDiffOn ℝ ∞ (fun q : ℝ × ℝ => φ q.1 q.2) (Region (xc + d)) ∧
    (∀ q ∈ Region (xc + d), (q.2 < xc * -q.1 → q.2 / -q.1 < α q.1 q.2 / a q.1 q.2) ∧
      (q.2 = xc * -q.1 → α q.1 q.2 / a q.1 q.2 = q.2 / -q.1) ∧
      (xc * -q.1 < q.2 → α q.1 q.2 / a q.1 q.2 < q.2 / -q.1)) ∧
    ∃ ρ > 0, ∃ A₀ L₀ F₀ : ℝ → ℝ, AnalyticAt ℝ A₀ 0 ∧ AnalyticAt ℝ L₀ 0 ∧ AnalyticAt ℝ F₀ 0 ∧ A₀ 0 = 1 ∧ L₀ 0 = 1 ∧
      ∀ x ∈ Ioo 0 ρ, A x = A₀ x ∧ L x = L₀ x ∧ F x = F₀ x

/-- **Theorem 1.** For 1 < n < 4 (3 < D < 6) there are infinitely many echo-free solutions of the Einstein–scalar equations
with strictly increasing drifts 0 < δ_j < √n, each one a solution through its light cone. -/
theorem theorem1 {n : ℝ} (h1 : 1 < n) (h4 : n < 4) :
    ∃ δ : ℕ → ℝ, StrictMono δ ∧ (∀ j, 0 < δ j ∧ δ j < √n) ∧
      ∀ j, ∃ (a α φ : ℝ → ℝ → ℝ) (xc d : ℝ),
        EchoFree (δ j) a α φ xc d ∧ EinsteinScalar n (Region (xc + d)) a α φ := by
  open DSS.MainEchoFreeLemmas in
  obtain ⟨k₀, hk1, hk⟩ : ∃ k₀ : ℕ, 1 < k₀ ∧ 2 / (4 - n) < k₀ :=
    ⟨⌈2 / (4 - n)⌉₊ + 2, by omega, by have := Nat.le_ceil (2 / (4 - n)); push_cast; linarith⟩
  obtain ⟨N, hmono, -, hN⟩ := DSS.EchoFreeLiftThm.theorem1_in_x h1 h4 hk1 hk
  have hN2 : ∀ j, 2 < N j := fun j => by
    have hlo := (hN j).1
    have : (2 : ℝ) ≤ k₀ := by exact_mod_cast hk1
    have : (0 : ℝ) ≤ j := Nat.cast_nonneg j
    push_cast at hlo; linarith
  have hq : ∀ j, 0 < n / (2 * N j) ∧ n / (2 * N j) < 1 := fun j => by
    have := hN2 j
    exact ⟨by apply div_pos <;> linarith, by rw [div_lt_one (by linarith)]; linarith⟩
  refine ⟨fun j => √(n * (1 - n / (2 * N j))), ?_, ?_, ?_⟩
  · intro i j hij
    have hlt : n / (2 * N j) < n / (2 * N i) :=
      div_lt_div_of_pos_left (by linarith) (by linarith [hN2 i]) (by linarith [hmono hij])
    exact Real.sqrt_lt_sqrt (mul_nonneg (by linarith : (0 : ℝ) ≤ n) (by linarith [(hq i).2]))
      (by nlinarith [mul_pos (by linarith : (0 : ℝ) < n) (sub_pos.mpr hlt)])
  · intro j
    exact ⟨Real.sqrt_pos.mpr (mul_pos (by linarith : (0 : ℝ) < n) (by linarith [(hq j).2])),
      Real.sqrt_lt_sqrt (mul_nonneg (by linarith : (0 : ℝ) ≤ n) (by linarith [(hq j).2]))
        (by nlinarith [mul_pos (by linarith : (0 : ℝ) < n) (hq j).1])⟩
  · intro j
    obtain ⟨-, -, hcone⟩ := hN j
    obtain ⟨a, xc, d, δ, b, c, p, m, F, ha, ha2, hxc, hd, hδ, hδ2, G, hF, hbS, hcS, hFS, hcxc, hcin, hcout,
      hcenter⟩ := good_of_cone h1 hcone
    have hδeq : √(n * (1 - n / (2 * N j))) = δ := by rw [← hδ2]; exact Real.sqrt_sq hδ.le
    show ∃ (a α φ : ℝ → ℝ → ℝ) (xc d : ℝ),
      EchoFree (√(n * (1 - n / (2 * N j)))) a α φ xc d ∧ EinsteinScalar n (Region (xc + d)) a α φ
    rw [hδeq]
    have hsm : ContDiffOn ℝ ∞ (fun x => √(b x)) (Ioo 0 (xc + d)) :=
      hbS.sqrt fun x hx => (G.bpos x hx).ne'
    have hsc := hsm.mul hcS
    have hpos : ∀ x ∈ Ioo 0 (xc + d), 0 < √(b x) := fun x hx => Real.sqrt_pos.mpr (G.bpos x hx)
    have h2 : (2 : WithTop ℕ∞) ≤ ∞ := by simp
    refine ⟨fa b, fal b c, fphi δ F, xc, d, ⟨hxc, hd, fun x => √(b x), fun x => √(b x) * c x, F,
      fun q _ => ⟨rfl, rfl, rfl⟩, contDiffOn_prof hsm, contDiffOn_prof hsc, contDiffOn_phi hFS, ?_, hcenter⟩,
      ⟨isOpen_reg _, fun q hq => ⟨hq.1, hq.2.1⟩, (contDiffOn_prof hsm).of_le h2, (contDiffOn_prof hsc).of_le h2,
        (contDiffOn_phi hFS).of_le h2, fun q hq => ⟨hpos _ (mem_prof' hq), mul_pos (hpos _ (mem_prof' hq))
          (G.cpos _ (mem_prof' hq))⟩, fun q hq => hamiltonian_eq G hF hq.1 hq.2.1 hq.2.2,
        fun q hq => slicing_eq G hF hq.1 hq.2.1 hq.2.2, fun q hq => momentum_eq G hF hq.1 hq.2.1 hq.2.2,
        fun q hq => wave_eq G hF hq.1 hq.2.1 hq.2.2⟩⟩
    intro q hq
    have hx := mem_prof' hq
    have hT : 0 < -q.1 := neg_pos.mpr hq.1
    have hdiv : fal b c q.1 q.2 / fa b q.1 q.2 = c (q.2 / -q.1) :=
      mul_div_cancel_left₀ _ (hpos _ hx).ne'
    show _ ∧ _ ∧ _
    simp only [fal, fa] at hdiv ⊢
    rw [hdiv]
    refine ⟨fun h => hcin _ ⟨hx.1, (div_lt_iff₀ hT).mpr h⟩, fun h => ?_,
      fun h => hcout _ ⟨(lt_div_iff₀ hT).mpr h, hx.2⟩⟩
    have : q.2 / -q.1 = xc := by rw [div_eq_iff hT.ne']; exact h
    rw [this, hcxc]

/-! ### Controls: the statements are not empty, and not satisfied by anything -/

/-- Flat space with φ = 0 solves the equations. -/
theorem flat_einsteinScalar {n : ℝ} (X : ℝ) :
    EinsteinScalar n (Region X) (fun _ _ => 1) (fun _ _ => 1) (fun _ _ => 0) where
  isOpen := DSS.MainEchoFreeLemmas.isOpen_reg X
  domain q hq := ⟨hq.1, hq.2.1⟩
  smooth_a := contDiffOn_const
  smooth_α := contDiffOn_const
  smooth_φ := contDiffOn_const
  pos _ _ := ⟨one_pos, one_pos⟩
  hamiltonian _ _ := by simp [Dr, Dt]
  slicing _ _ := by simp [Dr, Dt]
  momentum _ _ := by simp [Dr, Dt]
  wave _ _ := by simp [Dr, Dt]

/-- Flat space with φ = 0 is echo-free with drift 0 (xc = d = 1). -/
theorem flat_echoFree : EchoFree 0 (fun _ _ => 1) (fun _ _ => 1) (fun _ _ => 0) 1 1 := by
  refine ⟨one_pos, one_pos, fun _ => 1, fun _ => 1, fun _ => 0, fun q _ => by simp, contDiffOn_const,
    contDiffOn_const, contDiffOn_const, fun q hq => ?_, 1, one_pos, fun _ => 1, fun _ => 1, fun _ => 0,
    analyticAt_const, analyticAt_const, analyticAt_const, rfl, rfl, fun x _ => ⟨rfl, rfl, rfl⟩⟩
  have hT : 0 < -q.1 := neg_pos.mpr hq.1
  refine ⟨fun h => ?_, fun h => ?_, fun h => ?_⟩
  · simpa [div_lt_iff₀ hT] using h
  · show (1 : ℝ) / 1 = q.2 / -q.1
    rw [h, one_mul, div_self hT.ne']; norm_num
  · simpa [lt_div_iff₀ hT] using h

/-- (a) Flat space with a constant scalar is not echo-free with a nonzero drift. -/
theorem flat_not_echoFree {δ : ℝ} (hδ : δ ≠ 0) (xc d : ℝ) :
    ¬ EchoFree δ (fun _ _ => 1) (fun _ _ => 1) (fun _ _ => 0) xc d := by
  rintro ⟨hxc, hd, A, L, F, hprof, -⟩
  have h1 := (hprof (-1, (xc + d) / 2) ⟨by norm_num, by simp; linarith, by simp; linarith⟩).2.2
  have h2 := (hprof (-2, (xc + d)) ⟨by norm_num, by simp; linarith, by simp; linarith⟩).2.2
  simp at h1 h2
  have h3 : δ * Real.log 2 = 0 := by linarith
  have := Real.log_pos (by norm_num : (1 : ℝ) < 2)
  rcases mul_eq_zero.mp h3 with h | h
  · exact hδ h
  · linarith

/-- (b) The flat metric with φ = r is not a solution on any nonempty open set. -/
theorem planted_not_einsteinScalar {n : ℝ} (hn : n ≠ 0) {U : Set (ℝ × ℝ)} (hU : U.Nonempty) :
    ¬ EinsteinScalar n U (fun _ _ => 1) (fun _ _ => 1) (fun _ r => r) := by
  intro h
  obtain ⟨q, hq⟩ := hU
  have hw := h.wave q hq
  have hr := (h.domain q hq).2
  have hd : deriv (fun ρ : ℝ => ρ ^ n) q.2 = n * q.2 ^ (n - 1) := (Real.hasDerivAt_rpow_const (Or.inl hr.ne')).deriv
  simp [Dt, Dr, hd] at hw
  rcases hw with h | h | h
  · exact (Real.rpow_pos_of_pos hr n).ne' h
  · exact hn h
  · exact (Real.rpow_pos_of_pos hr (n - 1)).ne' h

end

end DSS.MainEchoFree
