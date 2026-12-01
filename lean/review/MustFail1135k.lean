import DSS

/-!
#1135: 42 mutated statements under the proof scripts of the true ones in `DSS/Proposition3.lean` (row 7 of
proof/FORMAL.md, Proposition 3 of the math paper, the fast mode and its transport; the controls are not copied, the
jet J₀ of the controls is). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135k.lean      -- exit 1, with 51 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names; J₀ is the jet x = ½, ω = 1, Φ′ = 8/3, A = 1, Aₓ = 16/3, A_θ = 1, B = ⅓, Bₓ = 8/9, B_θ = ⅓, the
rest 0, which satisfies eq:transport with G₁ = 0. Made by the scratch script `mkmustfail1135k.py`, which copies each
true theorem and changes only its statement.
-/

namespace DSS.Proposition3

open Filter Topology Set

noncomputable section

/-- Derivative 2b: false for b = 1. -/
theorem wrong_hasDerivAt_line (a b : ℝ) : HasDerivAt (fun t : ℝ => a + t * b) (2 * b) 0 := by
  simpa using ((hasDerivAt_id (0 : ℝ)).mul_const b).const_add a

/-- lin4 as the derivative of E3: false for x = 1, u = 0, δ with pₓ = 1 and the rest 0, 1 against 0. -/
theorem wrong_hasDerivAt_E3 (n x w : ℝ) (u d : Pt) :
    HasDerivAt (fun t => E3 n x w (line u d t)) (lin4 n x w u d) 0 := by
  have L := hasDerivAt_line
  have h1 := (((L u.c d.c).const_sub x).const_mul x).mul (L u.px d.px)
  have h2 := (L u.pt d.pt).const_mul (w * x)
  have h3 := (((L u.c d.c).const_mul (n - 1)).mul ((L u.b d.b).sub_const 1)).mul (L u.p d.p)
  have h4 := (L u.c d.c).mul (L u.p d.p)
  have h5 := ((L u.c d.c).const_mul (n / 2)).mul ((L u.p d.p).add (L u.m d.m))
  convert (((h1.add h2).sub h3).add h4).sub h5 using 1
  · funext t; simp only [E3, line, Pi.mul_apply, Pi.add_apply, Pi.sub_apply]
  · simp only [lin3, Pi.mul_apply, Pi.add_apply]; ring

/-- lin3 as the derivative of E4: false for x = 1, u = 0, δ with mₓ = 1 and the rest 0, 1 against 0. -/
theorem wrong_hasDerivAt_E4 (n x w : ℝ) (u d : Pt) :
    HasDerivAt (fun t => E4 n x w (line u d t)) (lin3 n x w u d) 0 := by
  have L := hasDerivAt_line
  have h1 := (((L u.c d.c).const_add x).const_mul x).mul (L u.mx d.mx)
  have h2 := (L u.mt d.mt).const_mul (w * x)
  have h3 := (((L u.c d.c).const_mul (n - 1)).mul ((L u.b d.b).sub_const 1)).mul (L u.m d.m)
  have h4 := (L u.c d.c).mul (L u.m d.m)
  have h5 := ((L u.c d.c).const_mul (n / 2)).mul ((L u.p d.p).add (L u.m d.m))
  convert (((h1.add h2).add h3).sub h4).add h5 using 1
  · funext t; simp only [E4, line, Pi.mul_apply, Pi.add_apply, Pi.sub_apply]
  · simp only [lin4, Pi.mul_apply, Pi.add_apply]; ring

/-- E² in place of E: false for E = 2, x = 1, u = 0, δ with pₓ = 1 and the rest 0, 2 against 4. -/
theorem wrong_lin3_smul (n x w E : ℝ) (u d : Pt) : lin3 n x w u (smul E d) = E ^ 2 * lin3 n x w u d := by
  simp only [lin3, smul]; ring

/-- E² in place of E: false for E = 2, x = 1, u = 0, δ with mₓ = 1 and the rest 0, 2 against 4. -/
theorem wrong_lin4_smul (n x w E : ℝ) (u d : Pt) : lin4 n x w u (smul E d) = E ^ 2 * lin4 n x w u d := by
  simp only [lin4, smul]; ring

/-- Φ′ = 1/(x(1 + x²)): false at x = ½, 8/3 against 8/5. -/
theorem wrong_hasDerivAt_Phi {x : ℝ} (h0 : 0 < x) (h1 : x < 1) : HasDerivAt Phi (1 / (x * (1 + x ^ 2))) x := by
  have hq : 1 - x ^ 2 ≠ 0 := by nlinarith
  have := (Real.hasDerivAt_log h0.ne').sub ((((hasDerivAt_pow 2 x).const_sub 1).log hq).div_const 2)
  convert this using 1
  · funext y; simp only [Phi, Pi.sub_apply]
  · norm_num
    field_simp
    ring

/-- −u′ in place of u′: false for Φ = 0, u = id, n = 0 at x = 0, 1 against −1. -/
theorem wrong_hasDerivAt_fast {Φ u : ℝ → ℝ} {Φ' u' n x : ℝ} (hΦ : HasDerivAt Φ Φ' x) (hu : HasDerivAt u u' x) :
    HasDerivAt (fun y => Real.exp (-(n * Φ y)) * u y) (Real.exp (-(n * Φ x)) * (-(n * Φ') * u x - u')) x := by
  have := ((hΦ.const_mul n).neg.exp).mul hu
  convert this using 1
  simp only [Pi.neg_apply]
  ring

/-- The term of A with the sign flipped: false for A = 1 at x = 1, −½ against ½. -/
theorem wrong_hasDerivAt_B {A : ℝ → ℝ} {Ax x : ℝ} (hA : HasDerivAt A Ax x) (hx : 0 < x) :
    HasDerivAt (fun y => A y * (1 - y) / (1 + y)) (Ax * (1 - x) / (1 + x) + 2 * A x / (1 + x) ^ 2) x := by
  have h1 : (1 : ℝ) + x ≠ 0 := by linarith
  have := (hA.mul ((hasDerivAt_id x).const_sub 1)).div ((hasDerivAt_id x).const_add 1) h1
  convert this using 1
  · funext y; simp only [Pi.mul_apply, Pi.div_apply, id]
  · simp only [Pi.mul_apply, id]
    field_simp
    ring

/-- T40 in place of T30: false for J with A = 1 and the rest 0, −½ against ½. -/
theorem wrong_expand3 (J : FastJet) {h : ℝ} (hh : h ≠ 0) :
    h ^ 2 * res3 J h = T40 J + h ^ 2 * T31 J + h ^ 4 * Q3 J h := by
  simp only [res3, lin3, bg, pert, T30, T31, Q3]
  field_simp
  ring

/-- T30 in place of T40: false for J with A = 1 and the rest 0, ½ against −½. -/
theorem wrong_expand4 (J : FastJet) {h : ℝ} (hh : h ≠ 0) :
    h ^ 2 * res4 J h = T30 J + h ^ 2 * T41 J + h ^ 4 * Q4 J h := by
  simp only [res4, lin4, bg, pert, T40, T41, Q4]
  field_simp
  ring

/-- T1 = 1 in place of T1 = 0: false for f = 0, Q = 0, T0 = T1 = 0, l = 𝓝[>] 0 and g = id, where f ∘ g → 0. -/
theorem wrong_orders_vanish {f Q : ℝ → ℝ} {T0 T1 : ℝ} (hQ : Continuous Q)
    (hf : ∀ h, h ≠ 0 → h ^ 2 * f h = T0 + h ^ 2 * T1 + h ^ 4 * Q h)
    {α : Type*} {l : Filter α} [l.NeBot] {g : α → ℝ} (hg : Tendsto g l (𝓝[>] 0)) :
    Tendsto (f ∘ g) l (𝓝 0) ↔ T0 = 0 ∧ T1 = 1 := by
  have g0 : Tendsto g l (𝓝 0) := tendsto_nhdsWithin_iff.1 hg |>.1
  have gne : ∀ᶠ a in l, g a ≠ 0 :=
    (tendsto_nhdsWithin_iff.1 hg).2.mono fun a ha => (Set.mem_Ioi.1 ha).ne'
  have hc : ∀ c : ℝ, Tendsto (fun a => c + g a ^ 2 * Q (g a)) l (𝓝 c) := fun c => by
    have hcont : Continuous fun h : ℝ => c + h ^ 2 * Q h := by fun_prop
    have := (hcont.tendsto 0).comp g0
    rw [show c + (0 : ℝ) ^ 2 * Q 0 = c by ring] at this
    exact this
  have hT1 : T0 = 0 → ∀ h, h ≠ 0 → f h = T1 + h ^ 2 * Q h := fun h0 h hh =>
    mul_left_cancel₀ (pow_ne_zero 2 hh) (by rw [hf h hh, h0]; ring)
  constructor
  · intro H
    have e1 : Tendsto (fun a => g a ^ 2 * f (g a)) l (𝓝 0) := by simpa using (g0.pow 2).mul H
    have e2 : Tendsto (fun a => g a ^ 2 * f (g a)) l (𝓝 T0) := by
      have hcont : Continuous fun h : ℝ => T0 + h ^ 2 * T1 + h ^ 4 * Q h := by fun_prop
      have := (hcont.tendsto 0).comp g0
      rw [show T0 + (0 : ℝ) ^ 2 * T1 + 0 ^ 4 * Q 0 = T0 by ring] at this
      refine this.congr' ?_
      filter_upwards [gne] with a ha
      simp [hf _ ha]
    have h0 : T0 = 0 := tendsto_nhds_unique e2 e1
    refine ⟨h0, tendsto_nhds_unique ((hc T1).congr' ?_) H⟩
    filter_upwards [gne] with a ha
    simp [hT1 h0 _ ha]
  · rintro ⟨h0, h1⟩
    have := hc T1
    rw [h1] at this
    refine this.congr' ?_
    filter_upwards [gne] with a ha
    simp [hT1 h0 _ ha, h1]

/-- Q3 + 1/h continuous: false for every J, 1/h being unbounded near 0. -/
theorem wrong_continuous_Q3 (J : FastJet) : Continuous (fun h => Q3 J h + 1 / h) := by unfold Q3; fun_prop

/-- Q4 + 1/h continuous: false for every J, 1/h being unbounded near 0. -/
theorem wrong_continuous_Q4 (J : FastJet) : Continuous (fun h => Q4 J h + 1 / h) := by unfold Q4; fun_prop

/-- Only the order-n part: false for J with x = ½, Aₓ = 1 and the rest 0, l = 𝓝[>] 0 and g = id, where T30 = 0 and
e^(nΦ)δE3 → T31 = −¼. -/
theorem wrong_res3_tendsto_iff (J : FastJet) {α : Type*} {l : Filter α} [l.NeBot] {g : α → ℝ}
    (hg : Tendsto g l (𝓝[>] 0)) : Tendsto (res3 J ∘ g) l (𝓝 0) ↔ T30 J = 0 :=
  orders_vanish (continuous_Q3 J) (fun _ hh => expand3 J hh) hg

/-- Only the order-n part: false for J with x = ½, Bₓ = 1 and the rest 0, l = 𝓝[>] 0 and g = id, where T40 = 0 and
e^(nΦ)δE4 → T41 = ¾. -/
theorem wrong_res4_tendsto_iff (J : FastJet) {α : Type*} {l : Filter α} [l.NeBot] {g : α → ℝ}
    (hg : Tendsto g l (𝓝[>] 0)) : Tendsto (res4 J ∘ g) l (𝓝 0) ↔ T40 J = 0 :=
  orders_vanish (continuous_Q4 J) (fun _ hh => expand4 J hh) hg

/-- From below: false, (√n)⁻¹ > 0 for n > 0. -/
theorem wrong_tendsto_h : Tendsto (fun n : ℝ => (√n)⁻¹) atTop (𝓝[<] 0) :=
  tendsto_inv_atTop_nhdsGT_zero.comp Real.tendsto_sqrt_atTop

/-- ω + 1 in place of ω: false for J with x = A_θ = 1 and the rest 0 at n = 1, 0 against 1. -/
theorem wrong_res3_sqrt (J : FastJet) {n : ℝ} (hn : 0 < n) :
    res3 J (√n)⁻¹ = lin3 n J.x (J.w + 1) (bg J (√n)⁻¹) (pert J (√n)⁻¹) := by
  rw [res3, inv_pow, Real.sq_sqrt hn.le, one_div, inv_inv]

/-- ω + 1 in place of ω: false for J with x = B_θ = 1 and the rest 0 at n = 1, 0 against 1. -/
theorem wrong_res4_sqrt (J : FastJet) {n : ℝ} (hn : 0 < n) :
    res4 J (√n)⁻¹ = lin4 n J.x (J.w + 1) (bg J (√n)⁻¹) (pert J (√n)⁻¹) := by
  rw [res4, inv_pow, Real.sq_sqrt hn.le, one_div, inv_inv]

/-- x(1 + x²)Φ′ = 1: false at x = ½, Φ′ = 8/3, where (A, B) = (3, 1) solves the system and x(1 + x²)Φ′ = 5/3. -/
theorem wrong_leading_iff {x d : ℝ} (h0 : 0 < x) (h1 : x < 1) (hd : d ≠ 0) :
    (∃ A B : ℝ, (A ≠ 0 ∨ B ≠ 0) ∧ -x * (x - 1) * d * A - (A + B) / 2 = 0 ∧
      -x * (x + 1) * d * B + (A + B) / 2 = 0) ↔ x * (1 + x ^ 2) * d = 1 := by
  constructor
  · rintro ⟨A, B, hAB, e1, e2⟩
    have dA : x * d * (1 - x * (1 - x ^ 2) * d) * A = 0 := by
      linear_combination (-x * (x + 1) * d + 1 / 2) * e1 + (1 / 2) * e2
    have dB : x * d * (1 - x * (1 - x ^ 2) * d) * B = 0 := by
      linear_combination (-x * (x - 1) * d - 1 / 2) * e2 - (1 / 2) * e1
    have det : x * d * (1 - x * (1 - x ^ 2) * d) = 0 := by
      rcases hAB with hA | hB
      · exact (mul_eq_zero.1 dA).resolve_right hA
      · exact (mul_eq_zero.1 dB).resolve_right hB
    have hxd : x * d ≠ 0 := mul_ne_zero h0.ne' hd
    linarith [(mul_eq_zero.1 det).resolve_left hxd]
  · intro hd1
    refine ⟨1 + x, 1 - x, Or.inl (by linarith), ?_, ?_⟩
    · linear_combination hd1
    · linear_combination -hd1

/-- The ratio inverted: false at x = ½, Φ′ = 8/3, (A, B) = (3, 1), 1 against 9. -/
theorem wrong_leading_B {x d A B : ℝ} (h0 : 0 < x) (hd : x * (1 - x ^ 2) * d = 1) :
    (-x * (x - 1) * d * A - (A + B) / 2 = 0 ∧ -x * (x + 1) * d * B + (A + B) / 2 = 0) ↔
      B = A * (1 + x) / (1 - x) := by
  have hx : (1 : ℝ) + x ≠ 0 := by linarith
  constructor
  · rintro ⟨e1, -⟩
    rw [eq_div_iff hx]
    linear_combination (-2 * (1 + x)) * e1 + (2 * A) * hd
  · intro hB
    have hB' : B * (1 + x) = A * (1 - x) := by rw [hB]; field_simp
    have hx1 : (1 : ℝ) - x ≠ 0 := fun h => by
      rw [show x = 1 by linarith] at hd
      norm_num at hd
    constructor
    · have e : (1 + x) * (-x * (x - 1) * d * A - (A + B) / 2) = 0 := by
        linear_combination A * hd - (1 / 2 : ℝ) * hB'
      exact (mul_eq_zero.1 e).resolve_left hx
    · have e : (1 - x) * (-x * (x + 1) * d * B + (A + B) / 2) = 0 := by
        linear_combination -B * hd - (1 / 2 : ℝ) * hB'
      exact (mul_eq_zero.1 e).resolve_left hx1

/-- Ψ = 2Φ + k: false for Ψ = Φ, which is not constant. -/
theorem wrong_Phi_unique {Ψ : ℝ → ℝ} (hΨ : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt Ψ (1 / (x * (1 - x ^ 2))) x) :
    ∃ k, ∀ x ∈ Ioo (0 : ℝ) 1, Ψ x = 2 * Phi x + k := by
  have hd : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt (Ψ - Phi) 0 x := fun x hx => by
    have := (hΨ x hx).sub (hasDerivAt_Phi hx.1 hx.2)
    rwa [sub_self] at this
  obtain ⟨a, ha⟩ := isOpen_Ioo.exists_is_const_of_deriv_eq_zero isPreconnected_Ioo
    (fun x hx => (hd x hx).differentiableAt.differentiableWithinAt) (fun x hx => (hd x hx).deriv)
  refine ⟨a, fun x hx => ?_⟩
  have := ha x hx
  rw [Pi.sub_apply] at this
  linarith

/-- x(1 + x²)Φ′ = 1: false for J₀ (x = ½, ω = 1, Φ′ = 8/3, A = 1, Aₓ = 16/3, A_θ = 1, B = ⅓, Bₓ = 8/9, B_θ = ⅓, the rest
0), 5/3. -/
theorem wrong_Fast_dPhi_mul {J : FastJet} (hF : Fast J) : J.x * (1 + J.x ^ 2) * J.dPhi = 1 := by
  have h0 := hF.x0
  have e3 : (1 : ℝ) - J.x ^ 2 ≠ 0 := by nlinarith [hF.x1]
  have e4 : J.x ≠ 0 := h0.ne'
  rw [hF.dPhi]
  field_simp

/-- A replaced by a₁: false for J₀ and a₁ = 2, where B = ⅓ against 2/3. -/
theorem wrong_Fast_with {J : FastJet} (hF : Fast J) (a1 b1 : ℝ) : Fast { J with A := a1, b1 := b1 } :=
  ⟨hF.x0, hF.x1, hF.dPhi, hF.B, hF.Bx, hF.Bt⟩

/-- Defect 1: false for J₀, where eq:transport holds. -/
theorem wrong_transport_iff_defect (J : FastJet) : Transport J ↔ defect J = 1 := sub_eq_zero.symm

/-- Gravity's term with the sign flipped: false at x = ½, F = 1, G₁ = ¾, A = 1, Aₓ = 8/3, A_θ = 0, where eq:transport
holds, 1 against 2. -/
theorem wrong_transport_F {J : FastJet} {F : ℝ} (h0 : 0 < J.x) (h1 : J.x < 1) (hG : J.G1 = F ^ 2 * (1 - J.x ^ 2)) :
    Transport J ↔
      J.x * (1 - J.x ^ 2) * J.Ax - 2 * J.w * J.x ^ 2 * J.At = (1 + J.x + 2 * J.x ^ 2 * F ^ 2) * J.A := by
  have e : (1 : ℝ) - J.x ^ 2 ≠ 0 := by nlinarith
  have : 2 * J.x ^ 2 * (F ^ 2 * (1 - J.x ^ 2)) / (1 - J.x ^ 2) = 2 * J.x ^ 2 * F ^ 2 := by field_simp
  rw [Transport, hG, this]

/-- The opposite sign: false for J₀ with A_θ = B_θ = 0, where the defect is ½, −2/3 against 2/3. -/
theorem wrong_solv_identity {J : FastJet} (hF : Fast J) :
    (1 + J.x) * T31 J - (1 - J.x) * T41 J = (2 / (1 + J.x)) * defect J := by
  have h0 := hF.x0
  have h1 := hF.x1
  have e1 : (1 : ℝ) + J.x ≠ 0 := by linarith
  have e2 : (1 : ℝ) - J.x ≠ 0 := by linarith
  have e3 : (1 : ℝ) - J.x ^ 2 ≠ 0 := by nlinarith
  have e4 : J.x ≠ 0 := h0.ne'
  simp only [T31, T41, defect, hF.dPhi, hF.B, hF.Bx, hF.Bt]
  field_simp
  ring

/-- T41 = 1 in place of 0: false for J₀, where eq:transport holds and the left null vector then forces (1 − x)T41 = 0.
-/
theorem wrong_solvable_iff {J : FastJet} (hF : Fast J) :
    (∃ a1 b1 : ℝ, T31 { J with a1 := a1, b1 := b1 } = 0 ∧ T41 { J with a1 := a1, b1 := b1 } = 1) ↔ Transport J := by
  have h0 := hF.x0
  have h1 := hF.x1
  have e1 : (1 : ℝ) + J.x ≠ 0 := by linarith
  have e2 : (1 : ℝ) - J.x ≠ 0 := by linarith
  rw [transport_iff_defect]
  constructor
  · rintro ⟨a1, b1, t3, t4⟩
    have := solv_identity (hF.with a1 b1)
    rw [t3, t4] at this
    change (1 + J.x) * 0 - (1 - J.x) * 0 = -(2 / (1 + J.x)) * defect J at this
    have hm : -(2 / (1 + J.x)) * defect J = 0 := by linear_combination -this
    exact (mul_eq_zero.1 hm).resolve_left (neg_ne_zero.2 (div_ne_zero two_ne_zero e1))
  · intro hT
    have hc : -J.x * (J.x - 1) * J.dPhi - 1 / 2 = (1 - J.x) / (2 * (1 + J.x)) := by
      have e3 : (1 : ℝ) - J.x ^ 2 ≠ 0 := by nlinarith
      have e4 : J.x ≠ 0 := h0.ne'
      rw [hF.dPhi]
      field_simp
      ring
    have hc0 : -J.x * (J.x - 1) * J.dPhi - 1 / 2 ≠ 0 := by
      rw [hc]
      exact div_ne_zero e2 (mul_ne_zero two_ne_zero e1)
    have aff : ∀ a, T31 { J with a1 := a, b1 := 0 } =
        T31 { J with a1 := 0, b1 := 0 } + (-J.x * (J.x - 1) * J.dPhi - 1 / 2) * a := by
      intro a
      simp only [T31]
      ring
    obtain ⟨a, ha⟩ : ∃ a, a = -T31 { J with a1 := 0, b1 := 0 } / (-J.x * (J.x - 1) * J.dPhi - 1 / 2) := ⟨_, rfl⟩
    have h3 : T31 { J with a1 := a, b1 := 0 } = 0 := by
      have key : ∀ r c : ℝ, c ≠ 0 → r + c * (-r / c) = 0 := fun r c hc => by
        field_simp
        try ring
      rw [aff, ha]
      exact key _ _ hc0
    refine ⟨a, 0, h3, ?_⟩
    have := solv_identity (hF.with a 0)
    rw [h3] at this
    change _ = -(2 / (1 + J.x)) * defect J at this
    rw [hT] at this
    have hm : (1 - J.x) * T41 { J with a1 := a, b1 := 0 } = 0 := by linear_combination -this
    exact (mul_eq_zero.1 hm).resolve_left e2

/-- e^(nΦ)δE4 → 1 in place of 0: false for J₀, where eq:transport holds and the limit would be T41 = 1 with T31 = 0. -/
theorem wrong_proposition3 {J : FastJet} (hF : Fast J) :
    (∃ a1 b1 : ℝ,
      Tendsto (fun n => lin3 n J.x J.w (bg J (√n)⁻¹) (pert { J with a1 := a1, b1 := b1 } (√n)⁻¹)) atTop (𝓝 0) ∧
      Tendsto (fun n => lin4 n J.x J.w (bg J (√n)⁻¹) (pert { J with a1 := a1, b1 := b1 } (√n)⁻¹)) atTop (𝓝 1))
      ↔ Transport J := by
  have key3 : ∀ J' : FastJet, Tendsto (fun n => lin3 n J'.x J'.w (bg J' (√n)⁻¹) (pert J' (√n)⁻¹)) atTop (𝓝 0) ↔
      T30 J' = 0 ∧ T31 J' = 0 := fun J' => by
    rw [← res3_tendsto_iff J' tendsto_h]
    refine tendsto_congr' ?_
    filter_upwards [eventually_gt_atTop 0] with n hn
    rw [Function.comp_apply, res3_sqrt J' hn]
  have key4 : ∀ J' : FastJet, Tendsto (fun n => lin4 n J'.x J'.w (bg J' (√n)⁻¹) (pert J' (√n)⁻¹)) atTop (𝓝 0) ↔
      T40 J' = 0 ∧ T41 J' = 0 := fun J' => by
    rw [← res4_tendsto_iff J' tendsto_h]
    refine tendsto_congr' ?_
    filter_upwards [eventually_gt_atTop 0] with n hn
    rw [Function.comp_apply, res4_sqrt J' hn]
  have lead := (leading_B (A := J.A) (B := J.B) hF.x0 hF.dPhi_mul).2 hF.B
  rw [← solvable_iff hF]
  refine exists_congr fun a1 => exists_congr fun b1 => ?_
  refine (and_congr (key3 { J with a1 := a1, b1 := b1 }) (key4 { J with a1 := a1, b1 := b1 })).trans ?_
  constructor
  · rintro ⟨⟨-, h3⟩, -, h4⟩
    exact ⟨h3, h4⟩
  · rintro ⟨h3, h4⟩
    exact ⟨⟨lead.1, h3⟩, lead.2, h4⟩

/-- The sign flipped: false for ω = 1 at x = ½, −4/3 against 4/3. -/
theorem wrong_hasDerivAt_chr (w θ0 : ℝ) {x : ℝ} (hx : x ∈ Ioo (-1 : ℝ) 1) :
    HasDerivAt (chr w θ0) ((2 * w * x) / (1 - x ^ 2)) x := by
  have h1 : 1 - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  have := ((((hasDerivAt_pow 2 x).const_sub 1).log h1).const_mul w).const_add θ0
  convert this using 1
  · rfl
  · norm_num
    ring

/-- ∂_θ in place of ∂ₓ: false for A = Prod.fst, 1 against 0. -/
theorem wrong_hasDerivAt_dx {A : ℝ × ℝ → ℝ} {x θ : ℝ} (hA : DifferentiableAt ℝ A (x, θ)) :
    HasDerivAt (fun y => A (y, θ)) (dθ A (x, θ)) x :=
  hA.hasFDerivAt.comp_hasDerivAt x ((hasDerivAt_id x).prodMk (hasDerivAt_const x θ))

/-- ∂ₓ in place of ∂_θ: false for A = Prod.snd, 1 against 0. -/
theorem wrong_hasDerivAt_dθ {A : ℝ × ℝ → ℝ} {x θ : ℝ} (hA : DifferentiableAt ℝ A (x, θ)) :
    HasDerivAt (fun φ => A (x, φ)) (dx A (x, θ)) θ :=
  hA.hasFDerivAt.comp_hasDerivAt θ ((hasDerivAt_const θ x).prodMk (hasDerivAt_id θ))

/-- The slope of the characteristic with the sign flipped: false for A = Prod.snd, ω = 1, θ₀ = 0 at x = ½, −4/3 against
4/3. -/
theorem wrong_hasDerivAt_along {A : ℝ × ℝ → ℝ} {w θ0 x : ℝ} (hx : x ∈ Ioo (-1 : ℝ) 1)
    (hA : DifferentiableAt ℝ A (x, chr w θ0 x)) :
    HasDerivAt (fun y => A (y, chr w θ0 y))
      (dx A (x, chr w θ0 x) + (2 * w * x) / (1 - x ^ 2) * dθ A (x, chr w θ0 x)) x := by
  have := hA.hasFDerivAt.comp_hasDerivAt x ((hasDerivAt_id x).prodMk (hasDerivAt_chr w θ0 hx))
  have e : ((1 : ℝ), -(2 * w * x) / (1 - x ^ 2)) =
      ((1 : ℝ), (0 : ℝ)) + (-(2 * w * x) / (1 - x ^ 2)) • ((0 : ℝ), (1 : ℝ)) := by
    ext <;> simp
  convert this using 1
  · rfl
  · rw [e, map_add, map_smul, smul_eq_mul, dx, dθ]

/-- −k in place of k: false for F = 0, ω = 0, A = x/(1 − x), which solves eq:transport. -/
theorem wrong_transport_iff_char {F : ℝ → ℝ} {w : ℝ} {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ A (x, θ)) :
    TransportEq F w A ↔ ∀ θ0, ∀ x ∈ Ioo (0 : ℝ) 1,
      deriv (fun y => A (y, chr w θ0 y)) x = -kc F w θ0 x * A (x, chr w θ0 x) := by
  have hI : ∀ x ∈ Ioo (0 : ℝ) 1, x ∈ Ioo (-1 : ℝ) 1 := fun x hx => ⟨by linarith [hx.1], hx.2⟩
  constructor
  · intro H θ0 x hx
    have e3 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
    have e4 : x ≠ 0 := hx.1.ne'
    rw [(hasDerivAt_along (hI x hx) (hA x hx _)).deriv, kc]
    have := H x hx (chr w θ0 x)
    field_simp
    linear_combination this
  · intro H x hx θ
    have e3 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
    have e4 : x ≠ 0 := hx.1.ne'
    have hc : chr w (θ - w * Real.log (1 - x ^ 2)) x = θ := by simp [chr]
    have := H (θ - w * Real.log (1 - x ^ 2)) x hx
    rw [(hasDerivAt_along (hI x hx) (hA x hx _)).deriv, kc, hc] at this
    field_simp at this
    linear_combination this

/-- On the closed interval: false for F = 1, ω = 0, where 2t/(1 − t²) is unbounded near t = 1. -/
theorem wrong_continuousOn_kern {F : ℝ → ℝ} (hF : Continuous F) (w θ0 : ℝ) :
    ContinuousOn (kern F w θ0) (Icc (-1) 1) := by
  intro t ht
  have h1 : 1 - t ^ 2 ≠ 0 := by nlinarith [ht.1, ht.2]
  have hl : ContinuousAt (fun t : ℝ => Real.log (1 - t ^ 2)) t :=
    (continuousAt_const.sub (continuousAt_id.pow 2)).log h1
  have hc : ContinuousAt (chr w θ0) t := continuousAt_const.add (continuousAt_const.mul hl)
  have : ContinuousAt (kern F w θ0) t :=
    ((continuousAt_const.mul continuousAt_id).mul ((hF.continuousAt.comp hc).pow 2)).div
      (continuousAt_const.sub (continuousAt_id.pow 2)) h1
  exact this.continuousWithinAt

/-- Twice the integrand: false for F = 1, ω = 0 at x = ½, 4/3 against 8/3. -/
theorem wrong_hasDerivAt_int_kern {F : ℝ → ℝ} (hF : Continuous F) (w θ0 : ℝ) {x : ℝ} (hx : x ∈ Ioo (-1 : ℝ) 1) :
    HasDerivAt (fun y => ∫ t in (0 : ℝ)..y, kern F w θ0 t) (2 * kern F w θ0 x) x := by
  have hc := continuousOn_kern hF w θ0
  have hsub : uIcc 0 x ⊆ Ioo (-1) 1 := by
    intro t ht
    rw [mem_uIcc] at ht
    rcases ht with ⟨a, b⟩ | ⟨a, b⟩ <;> constructor <;> linarith [hx.1, hx.2]
  exact intervalIntegral.integral_hasDerivAt_right (hc.mono hsub).intervalIntegrable
    (hc.stronglyMeasurableAtFilter isOpen_Ioo x hx) (hc.continuousAt (isOpen_Ioo.mem_nhds hx))

/-- −k in place of k: false for F = 0 at x = ½, 4 against −4. -/
theorem wrong_g_ode {F : ℝ → ℝ} (hF : Continuous F) (w θ0 : ℝ) {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) :
    HasDerivAt (g F w θ0) (-kc F w θ0 x * g F w θ0 x) x := by
  have hI : x ∈ Ioo (-1 : ℝ) 1 := ⟨by linarith [hx.1], hx.2⟩
  have e1 : (1 : ℝ) - x ≠ 0 := by linarith [hx.2]
  have e2 : (1 : ℝ) + x ≠ 0 := by linarith [hx.1]
  have e3 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  have e4 : x ≠ 0 := hx.1.ne'
  have := ((hasDerivAt_id x).div ((hasDerivAt_id x).const_sub 1) e1).mul
    (hasDerivAt_int_kern hF w θ0 hI).neg.exp
  convert this using 1
  · funext y
    simp only [g, kern, Pi.mul_apply, Pi.div_apply, Pi.neg_apply, id]
  · simp only [kc, g, kern, Pi.div_apply, Pi.neg_apply, id]
    field_simp
    ring

/-- g > 1: false for F = 0 at x = ¼, where g = ⅓. -/
theorem wrong_g_pos (F : ℝ → ℝ) (w θ0 : ℝ) {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : 1 < g F w θ0 x :=
  mul_pos (div_pos hx.1 (by linarith [hx.2])) (Real.exp_pos _)

/-- a′ = 2ka: false for s = (0, 1), k = 1, g = a = exp. -/
theorem wrong_ode_multiples {a g k : ℝ → ℝ} {s : Set ℝ} (hs : IsOpen s) (hs' : IsPreconnected s)
    (ha : ∀ x ∈ s, DifferentiableAt ℝ a x) (hg : ∀ x ∈ s, HasDerivAt g (k x * g x) x) (hg0 : ∀ x ∈ s, g x ≠ 0) :
    (∀ x ∈ s, deriv a x = 2 * k x * a x) ↔ ∃ K, ∀ x ∈ s, a x = K * g x := by
  constructor
  · intro H
    have hd : ∀ x ∈ s, HasDerivAt (fun y => a y / g y) 0 x := fun x hx => by
      have := ((ha x hx).hasDerivAt).div (hg x hx) (hg0 x hx)
      rw [H x hx] at this
      convert this using 1
      ring
    obtain ⟨K, hK⟩ := hs.exists_is_const_of_deriv_eq_zero hs'
      (fun x hx => (hd x hx).differentiableAt.differentiableWithinAt) (fun x hx => (hd x hx).deriv)
    refine ⟨K, fun x hx => ?_⟩
    have := hK x hx
    rw [← this]
    field_simp [hg0 x hx]
  · rintro ⟨K, hK⟩ x hx
    have e : a =ᶠ[𝓝 x] fun y => K * g y := by
      filter_upwards [hs.mem_nhds hx] with y hy
      exact hK y hy
    rw [((hg x hx).const_mul K).congr_of_eventuallyEq e |>.deriv, hK x hx]
    ring

/-- g² in place of g: false for F = 0, ω = 0, A = x/(1 − x), which solves eq:transport. -/
theorem wrong_transport_iff_formula {F : ℝ → ℝ} (hF : Continuous F) (w : ℝ) {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ A (x, θ)) :
    TransportEq F w A ↔ ∃ A0 : ℝ → ℝ, ∀ θ0, ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = A0 θ0 * g F w θ0 x ^ 2 := by
  have hI : ∀ x ∈ Ioo (0 : ℝ) 1, x ∈ Ioo (-1 : ℝ) 1 := fun x hx => ⟨by linarith [hx.1], hx.2⟩
  have M : ∀ θ0, (∀ x ∈ Ioo (0 : ℝ) 1, deriv (fun y => A (y, chr w θ0 y)) x = kc F w θ0 x * A (x, chr w θ0 x)) ↔
      ∃ K, ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = K * g F w θ0 x := fun θ0 =>
    ode_multiples (a := fun y => A (y, chr w θ0 y)) isOpen_Ioo isPreconnected_Ioo
      (fun x hx => (hasDerivAt_along (hI x hx) (hA x hx _)).differentiableAt) (fun x hx => g_ode hF w θ0 hx)
      (fun x hx => (g_pos F w θ0 hx).ne')
  rw [transport_iff_char hA]
  constructor
  · intro H
    choose A0 hA0 using fun θ0 => (M θ0).1 (H θ0)
    exact ⟨A0, hA0⟩
  · rintro ⟨A0, hA0⟩ θ0
    exact (M θ0).2 ⟨A0 θ0, hA0 θ0⟩

/-- B = A: false for A = 1 and 0 < x < 1, where B must be (1 − x)/(1 + x). -/
theorem wrong_fast_jet {F : ℝ → ℝ} {w : ℝ} {A : ℝ × ℝ → ℝ} {T : FastJet} {x θ : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1)
    (hA : DifferentiableAt ℝ A (x, θ)) : Fast { jet F w A T x θ with B := A (x, θ) } := by
  have e1 : (1 : ℝ) + x ≠ 0 := by linarith [hx.1]
  have hB : DifferentiableAt ℝ (Bof A) (x, θ) := by
    unfold Bof
    fun_prop (disch := exact e1)
  refine ⟨hx.1, hx.2, rfl, rfl, ?_, ?_⟩
  · exact (hasDerivAt_dx hB).unique (hasDerivAt_B (A := fun y => A (y, θ)) (hasDerivAt_dx hA) hx.1)
  · exact (hasDerivAt_dθ hB).unique (((hasDerivAt_dθ hA).mul_const (1 - x)).div_const (1 + x))

/-- A = A₀(θ₀)x: false for F = 0, ω = 0, A = x/(1 − x), which solves eq:transport (any T). -/
theorem wrong_proposition3_full {F : ℝ → ℝ} (hF : Continuous F) (w : ℝ) {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ A (x, θ)) (T : ℝ → ℝ → FastJet) :
    (∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, ∃ a1 b1 : ℝ,
      Tendsto (fun n => lin3 n x w (bg (jet F w A (T x θ) x θ) (√n)⁻¹)
        (pert { jet F w A (T x θ) x θ with a1 := a1, b1 := b1 } (√n)⁻¹)) atTop (𝓝 0) ∧
      Tendsto (fun n => lin4 n x w (bg (jet F w A (T x θ) x θ) (√n)⁻¹)
        (pert { jet F w A (T x θ) x θ with a1 := a1, b1 := b1 } (√n)⁻¹)) atTop (𝓝 0)) ↔
    ∃ A0 : ℝ → ℝ, ∀ θ0, ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = A0 θ0 * x := by
  rw [← transport_iff_formula hF w hA]
  refine forall₂_congr fun x hx => forall_congr' fun θ => ?_
  exact (proposition3 (fast_jet hx (hA x hx θ))).trans
    (transport_F (J := jet F w A (T x θ) x θ) (F := F θ) hx.1 hx.2 rfl)

/-- A = 2 in J₀: false, B = ⅓ against 2/3. -/
theorem wrong_fast_J0 :
    Fast { J0 with A := 2 } := ⟨by norm_num [J0], by norm_num [J0], by norm_num [J0], by norm_num [J0],
  by norm_num [J0], by norm_num [J0]⟩

end

end DSS.Proposition3
