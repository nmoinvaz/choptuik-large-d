import DSS.StripDiagInst
import DSS.StripDiagDecay
import DSS.StripDiagUniq
import DSS.StripDiagInst1
import DSS.StripDiagBdry
import DSS.StripCone

/-!
# Step 3 of Theorem A without a hypothesis on `f_c` (#1329, leandiag)

`cone_solution`: the center's solution `f_c` of the note's step 2 on the whole of Ω_c: continuous there, `|f_c| ≤ 1/2`,
holomorphic in the open core `OiC`, solving `E' = E + b(a(ζ(ω)), E)` there, real on the bottom line.  It is the
conjugate of the fixed point of `StripDiagHolo.lean` on `OmD R (Lπ) (Mπ)`.

`step3_closed`: with `X = Lπ + 4R` and `ω_t = −X + iLπ` on the top line, `f_c ∘ ω` extends analytically to a disc
around the cone `ζ = −κ` exactly if `f_c(ω_t)` is real, and exactly if `f_c(ω_t) − f_1(ω_t)` is real, `f_1` being the
solution of `step2_upper` (real on the top line).  The ODE on the top line is a consequence of the ODE inside
(`boundary_ode`); real values spread along the top line by `real_of_ode` in the variable `ω`, where the Lipschitz constant
`79/64` is uniform.
-/

set_option autoImplicit false

namespace DSS.Strip

open Real Set Filter Topology Metric
open scoped ComplexConjugate
open BoundedContinuousFunction
open DSS.EchoFreeContract (bfun)

theorem cone_solution (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∃ E : ℂ → ℂ, ContinuousOn E (OcD R M L) ∧ (∀ ω ∈ OcD R M L, ‖E ω‖ ≤ 1 / 2) ∧
      DifferentiableOn ℂ E (OiC R M L) ∧
      (∀ ω ∈ OiC R M L, HasDerivAt E (E ω + DSS.EchoFreeContract.bfun (aOne M L (ZcR M L R ω))
        (aTwo M L (ZcR M L R ω)) (aThree L (ZcR M L R ω)) (E ω)) ω) ∧
      (∀ ω ∈ OcD R M L, ω.im = -(M * π) → (E ω).im = 0) ∧
      (∀ x : ℝ, x < -(L * π) - 2 * R →
        HasDerivAt (fun t : ℝ => E ((t : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))
          (E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) + DSS.EchoFreeContract.bfun
            (aOne M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (aTwo M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (aThree L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))) x) ∧
      (∀ ω ∈ OcD R M L, ω.re ≤ -2 * R → |ω.im| ≤ |ω.re| → ‖E ω‖ ≤ 200 / min ‖ω‖ ((M + L) * π / 2)) ∧
      (∀ E' : ℂ → ℂ, ContinuousOn E' (OcD R M L) → (∀ ω ∈ OcD R M L, ‖E' ω‖ ≤ 1 / 2) →
        (∀ ω ∈ OiC R M L, HasDerivAt E' (E' ω + DSS.EchoFreeContract.bfun (aOne M L (ZcR M L R ω))
          (aTwo M L (ZcR M L R ω)) (aThree L (ZcR M L R ω)) (E' ω)) ω) → ∀ ω ∈ OcD R M L, E' ω = E ω) := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hMπ : 2 * R ≤ M * π := by nlinarith
  have hLπ : 2 * R ≤ L * π := by nlinarith
  obtain ⟨hW, e, hn, hf, hu, hdiff, hode, hreal⟩ := cone_solution_data M L R hM hL hR hRL hRM
  have hbe : ∀ x, ‖(e : (OmD R (L * π) (M * π)) → ℂ) x‖ ≤ 1 / 2 := fun x => (norm_coe_le_norm e x).trans hn
  set E : ℂ → ℂ := fun ω => conj (extW (OmD R (L * π) (M * π)) e (conj ω)) with hE
  have hmaps : MapsTo conj (OcD R M L) (OmD R (L * π) (M * π)) := fun ω hω => by
    rw [OmD_conj]; simpa using hω
  have hcj : ContinuousOn conj (OcD R M L) := Complex.continuous_conj.continuousOn
  refine ⟨E, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact Complex.continuous_conj.comp_continuousOn
      ((extW_continuousOn (OmD R (L * π) (M * π)) e e.continuous).comp hcj hmaps)
  · intro ω hω
    simp only [hE, RCLike.norm_conj]
    exact extW_norm (OmD R (L * π) (M * π)) e (1 / 2) hbe (by norm_num) _
  · intro ω hω
    have hcω : conj ω ∈ OiD R (L * π) (M * π) := by
      rw [OiD_conj]; simpa using hω
    have hat : DifferentiableAt ℂ (extW (OmD R (L * π) (M * π)) e) (conj ω) :=
      hdiff.differentiableAt ((OiD_isOpen R (L * π) (M * π)).mem_nhds hcω)
    have h2 := hat.conj_conj
    rw [Complex.conj_conj] at h2
    exact h2.differentiableWithinAt
  · intro ω hω
    have hcω : conj ω ∈ OiD R (L * π) (M * π) := by
      rw [OiD_conj]; simpa using hω
    have h1 := (hode (conj ω) hcω).conj_conj
    rw [Complex.conj_conj] at h1
    refine h1.congr_deriv ?_
    simp only [hE, Function.comp_apply, map_add, bfun_conj, aC1, aC2, aC3, Complex.conj_conj]
  · intro ω hω him
    have hcω : conj ω ∈ (OmD R (L * π) (M * π)) := hmaps hω
    have him' : (conj ω).im = M * π := by simp [him]
    have := hreal ⟨conj ω, hcω⟩ him'
    simp only [hE]
    have hext : extW (OmD R (L * π) (M * π)) e (conj ω) = e ⟨conj ω, hcω⟩ := by simp [extW, hcω]
    rw [hext]
    simpa using this

  · intro x hx
    obtain ⟨hc1, hc2, hc3⟩ := aC_continuousOn M L R hM hL hR0
    have hb : ∀ ω ∈ (OmD R (L * π) (M * π)), ‖aC1 M L R ω‖ ≤ 1 / 32 ∧ ‖aC2 M L R ω‖ ≤ 1 / 32 ∧ ‖aC3 M L R ω‖ ≤ 1 / 32 :=
      aC_bound M L R hM hL hR hRL hRM
    set f : ℂ → ℂ := extW (OmD R (L * π) (M * π)) e with hf'
    set Φ : ℂ → ℂ := fun z => f z + DSS.EchoFreeContract.bfun (aC1 M L R z) (aC2 M L R z) (aC3 M L R z) (f z) with hΦ
    set y₀ : ℝ := -(L * π) with hy₀
    set S : Set ℂ := {z : ℂ | y₀ ≤ z.im ∧ z.im ≤ y₀ + 1 ∧ x - 1 ≤ z.re ∧ z.re ≤ -(L * π) - 2 * R} with hS
    have hSW : S ⊆ (OmD R (L * π) (M * π)) := by
      rintro z ⟨h1, h2, h3, h4⟩
      refine ⟨by rw [hy₀] at h1; linarith, by rw [hy₀] at h2; linarith, Or.inr (Or.inl ?_)⟩
      rw [hy₀] at h1; linarith
    have hfc : ContinuousOn f S := (extW_continuousOn (OmD R (L * π) (M * π)) e e.continuous).mono hSW
    have hBc := Bf_continuousOn R (L * π) (M * π) (aC1 M L R) (aC2 M L R) (aC3 M L R) hc1 hc2 hc3
      (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.2) e e.continuous hbe
    have hΦc : ContinuousOn Φ S := ((extW_continuousOn (OmD R (L * π) (M * π)) e e.continuous).mono hSW).add (hBc.mono hSW)
    have hd : ∀ z : ℂ, y₀ < z.im → z.im ≤ y₀ + 1 → x - 1 < z.re → z.re < -(L * π) - 2 * R →
        HasDerivAt f (Φ z) z := by
      intro z h1 h2 h3 h4
      refine hode z ⟨by rw [hy₀] at h1; linarith, by rw [hy₀] at h2; linarith, Or.inr (Or.inl ?_)⟩
      rw [hy₀] at h1; linarith
    have hbd := boundary_ode f Φ y₀ 1 (x - 1) (-(L * π) - 2 * R) one_pos hfc hΦc hd x (by linarith) hx
    have h2 := hbd.star
    have hfun : (fun t : ℝ => E ((t : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)) =
        fun t : ℝ => star (f ((t : ℂ) + (y₀ : ℂ) * Complex.I)) := by
      funext t
      simp only [hE, hf', hy₀]
      congr 2
      apply Complex.ext <;> simp
    rw [hfun]
    refine h2.congr_deriv ?_
    have hz : conj ((x : ℂ) + (y₀ : ℂ) * Complex.I) = (x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I := by
      apply Complex.ext <;> simp [hy₀]
    have hz' : conj ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) = (x : ℂ) + (y₀ : ℂ) * Complex.I := by
      apply Complex.ext <;> simp [hy₀]
    have hE0 : E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) = conj (f ((x : ℂ) + (y₀ : ℂ) * Complex.I)) := by
      simp only [hE, hf', hz']
    rw [hE0, Complex.star_def]
    simp only [hΦ, map_add, bfun_conj, aC1, aC2, aC3, Complex.conj_conj, hz]

  · intro ω hω hx hy
    obtain ⟨hc1, hc2, hc3⟩ := aC_continuousOn M L R hM hL hR0
    have hb : ∀ ω ∈ (OmD R (L * π) (M * π)), ‖aC1 M L R ω‖ ≤ 1 / 32 ∧ ‖aC2 M L R ω‖ ≤ 1 / 32 ∧ ‖aC3 M L R ω‖ ≤ 1 / 32 :=
      aC_bound M L R hM hL hR hRL hRM
    have hcω : conj ω ∈ (OmD R (L * π) (M * π)) := hmaps hω
    have hA : ∀ s ∈ (OmD R (L * π) (M * π)), s.re ≤ -R → ‖aC1 M L R s‖ ≤ 4 / min (-s.re) ((M + L) * π / 2) ∧
        ‖aC2 M L R s‖ ≤ 4 / min (-s.re) ((M + L) * π / 2) ∧ ‖aC3 M L R s‖ ≤ 4 / min (-s.re) ((M + L) * π / 2) := by
      intro s hs hre
      have hcs : conj s ∈ OcD R M L := (OmD_conj R M L s).1 hs
      have hre' : (conj s).re ≤ -R := by simpa using hre
      obtain ⟨c1, c2, c3⟩ := st_ai_bound_cone M L R hM hL hR hRL hRM (conj s) hcs hre'
      have hz : ZcR M L R (conj s) = Zst M L (conj s) := by simp only [ZcR, if_pos hre']
      simp only [aC1, aC2, aC3, hz, RCLike.norm_conj, Complex.conj_re]
      exact ⟨c1, c2, c3⟩
    have hD0 : (128 : ℝ) ≤ (M + L) * π / 2 := by nlinarith
    have := diag_decay R (L * π) (M * π) hR hW (aC1 M L R) (aC2 M L R) (aC3 M L R) hc1 hc2 hc3
      (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2) ((M + L) * π / 2) hD0
      hA e hn hf ⟨conj ω, hcω⟩ (by simpa using hx) (by simpa using hy)
    have hext : extW (OmD R (L * π) (M * π)) e (conj ω) = e ⟨conj ω, hcω⟩ := by simp [extW, hcω]
    simpa [hE, hext] using this

  · intro E' hc hb hd ω hω
    obtain ⟨hc1, hc2, hc3⟩ := aC_continuousOn M L R hM hL hR0
    have hbb : ∀ ω ∈ (OmD R (L * π) (M * π)), ‖aC1 M L R ω‖ ≤ 1 / 32 ∧ ‖aC2 M L R ω‖ ≤ 1 / 32 ∧ ‖aC3 M L R ω‖ ≤ 1 / 32 :=
      aC_bound M L R hM hL hR hRL hRM
    have hcω : conj ω ∈ (OmD R (L * π) (M * π)) := hmaps hω
    have hmaps' : MapsTo conj (OmD R (L * π) (M * π)) (OcD R M L) := fun z hz => (OmD_conj R M L z).1 hz
    have hcont : ContinuousOn (fun z => conj (E' (conj z))) (OmD R (L * π) (M * π)) :=
      Complex.continuous_conj.comp_continuousOn (hc.comp Complex.continuous_conj.continuousOn hmaps')
    have hbd : ∀ z ∈ (OmD R (L * π) (M * π)), ‖conj (E' (conj z))‖ ≤ 1 / 2 := fun z hz => by
      rw [RCLike.norm_conj]; exact hb _ (hmaps' hz)
    have hode' : ∀ z ∈ OiD R (L * π) (M * π), HasDerivAt (fun z => conj (E' (conj z)))
        (conj (E' (conj z)) + DSS.EchoFreeContract.bfun (aC1 M L R z) (aC2 M L R z) (aC3 M L R z)
          (conj (E' (conj z)))) z := by
      intro z hz
      have hcz : conj z ∈ OiC R M L := (OiD_conj R M L z).1 hz
      have h1 := (hd (conj z) hcz).conj_conj
      rw [Complex.conj_conj] at h1
      refine h1.congr_deriv ?_
      simp only [Function.comp_apply, map_add, bfun_conj, aC1, aC2, aC3, Complex.conj_conj]
    have key := diag_unique R (L * π) (M * π) hR0 (by linarith) (by positivity) hW (aC1 M L R) (aC2 M L R)
      (aC3 M L R) hc1 hc2 hc3 (fun ω hω => (hbb ω hω).1) (fun ω hω => (hbb ω hω).2.1)
      (fun ω hω => (hbb ω hω).2.2) e hn hf _ hcont hbd hode' (conj ω) hcω
    have h2 : conj (E' ω) = extW (OmD R (L * π) (M * π)) e (conj ω) := by simpa using key
    have h3 : E' ω = conj (extW (OmD R (L * π) (M * π)) e (conj ω)) := by rw [← h2]; simp
    exact h3

theorem top_real_spread (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M)
    (E : ℂ → ℂ) (hEb : ∀ ω ∈ OcD R M L, ‖E ω‖ ≤ 1 / 2)
    (hode : ∀ x : ℝ, x < -(L * π) - 2 * R →
        HasDerivAt (fun t : ℝ => E ((t : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))
          (E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) + DSS.EchoFreeContract.bfun
            (aOne M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (aTwo M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (aThree L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))) x)
    {α β x₁ : ℝ} (hβ : β ≤ -(L * π) - 2 * R) (hx₁ : x₁ ∈ Ioo α β)
    (h0 : (E ((x₁ : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)).im = 0) :
    ∀ x ∈ Ioo α β, (E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)).im = 0 := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hLπ : 2 * R ≤ L * π := by nlinarith
  have hmem : ∀ x : ℝ, x ≤ -(L * π) - 2 * R → ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) ∈ OcD R M L := by
    intro x hx
    have hMπ : 0 < M * π := by positivity
    refine ⟨by simp; linarith, by simp, Or.inr (Or.inl ?_)⟩
    simp; linarith
  set Φ : ℝ → ℂ → ℂ := fun x z => z + DSS.EchoFreeContract.bfun
    (aOne M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
    (aTwo M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
    (aThree L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))) z with hΦ
  set K : NNReal := ⟨79 / 64, by norm_num⟩ with hK
  have hKc : (K : ℝ) = 79 / 64 := rfl
  have hAreal : ∀ x : ℝ, x ≤ -(L * π) - 2 * R →
      (aOne M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))).im = 0 ∧
      (aTwo M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))).im = 0 ∧
      (aThree L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))).im = 0 := by
    intro x hx
    have hc := hmem x hx
    have hre : ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I).re ≤ -R := by simp; linarith
    have hY := OcD_re_le R M L hR0 hc hre
    obtain ⟨x', -, hx'⟩ := (boundary_values M L hM hL).1 _ hY (by simp)
    have : ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) = (x' : ℂ) := by
      simp only [ZcR, if_pos hre]; exact hx'
    rw [this]
    exact ai_real M L (by simp)
  refine DSS.Koebe.real_of_ode (α := α) (β := β) (t₀ := x₁) (Φ := Φ) (s := fun _ => Metric.closedBall (0 : ℂ) (1 / 2))
    (K := K) (u := fun x : ℝ => E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)) hx₁ ?_ ?_ ?_ ?_ h0
  · intro x hx z
    obtain ⟨r1, r2, r3⟩ := hAreal x (by linarith [hx.2])
    have c1 := Complex.conj_eq_iff_im.2 r1
    have c2 := Complex.conj_eq_iff_im.2 r2
    have c3 := Complex.conj_eq_iff_im.2 r3
    simp only [hΦ, map_add, bfun_conj, c1, c2, c3]
  · intro x hx
    obtain ⟨a1, a2, a3⟩ := ZcR_ai_bound M L R hM hL hR hRL hRM _ (hmem x (by linarith [hx.2]))
    generalize aOne M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)) = A1 at *
    generalize aTwo M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)) = A2 at *
    generalize aThree L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)) = A3 at *
    refine LipschitzOnWith.of_dist_le_mul (fun z hz z' hz' => ?_)
    have hz1 : ‖z‖ ≤ 1 / 2 := mem_closedBall_zero_iff.1 hz
    have hz2 : ‖z'‖ ≤ 1 / 2 := mem_closedBall_zero_iff.1 hz'
    have hb := DSS.EchoFreeContract.bfun_lip (1 / 32) (by norm_num) le_rfl A1 A2 A3 z z' a1 a2 a3 hz1 hz2
    rw [dist_eq_norm, dist_eq_norm, hKc]
    have e : Φ x z - Φ x z' = (z - z') + (DSS.EchoFreeContract.bfun A1 A2 A3 z - DSS.EchoFreeContract.bfun A1 A2 A3 z') := by
      simp only [hΦ]; ring
    rw [e]
    calc _ ≤ ‖z - z'‖ + ‖DSS.EchoFreeContract.bfun A1 A2 A3 z - DSS.EchoFreeContract.bfun A1 A2 A3 z'‖ := norm_add_le _ _
      _ ≤ ‖z - z'‖ + 15 / 2 * (1 / 32) * ‖z - z'‖ := by linarith
      _ = 79 / 64 * ‖z - z'‖ := by ring
  · intro x hx
    exact hode x (by linarith [hx.2])
  · intro x hx
    have := hEb _ (hmem x (by linarith [hx.2]))
    exact ⟨mem_closedBall_zero_iff.2 this, mem_closedBall_zero_iff.2 (by simpa using this)⟩

theorem step3_closed (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∃ E : ℂ → ℂ, ContinuousOn E (OcD R M L) ∧ (∀ ω ∈ OcD R M L, ‖E ω‖ ≤ 1 / 2) ∧
      DifferentiableOn ℂ E (OiC R M L) ∧
      (∀ ω ∈ OiC R M L, HasDerivAt E (E ω + DSS.EchoFreeContract.bfun (aOne M L (ZcR M L R ω))
        (aTwo M L (ZcR M L R ω)) (aThree L (ZcR M L R ω)) (E ω)) ω) ∧
      (∀ ω ∈ OcD R M L, ω.im = -(M * π) → (E ω).im = 0) ∧
      ∀ {ρ : ℝ}, 0 < ρ → ρ ≤ coneRadius M L (L * π + 4 * R + 1) →
        ((∃ h : ℂ → ℂ, DifferentiableOn ℂ h (ball (((-(L / M) : ℝ)) : ℂ) ρ) ∧
            ∀ w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ, 0 < w.im → h w = E (omegaML M L w)) ↔
          (E (((-(L * π + 4 * R) : ℝ) : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)).im = 0) := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hLπ : 2 * R ≤ L * π := by nlinarith
  have hMπ : 0 < M * π := by positivity
  obtain ⟨E, hEc, hEb, hEd, hEode, hEr, htop, -, -⟩ := cone_solution M L R hM hL hR hRL hRM
  refine ⟨E, hEc, hEb, hEd, hEode, hEr, ?_⟩
  intro ρ hρ0 hρ
  set X : ℝ := L * π + 4 * R with hX
  have hk : 0 < L / M := div_pos hL hM
  have hΣ : ∀ w : ℂ, w.re ≤ -X → -(M * π) ≤ w.im → w.im ≤ L * π → w ∈ OcD R M L := fun w h1 h2 h3 =>
    ⟨h2, h3, Or.inr (Or.inl (by linarith))⟩
  have hΣo : ∀ w : ℂ, w.re < -X → -(M * π) < w.im → w.im < L * π → w ∈ OiC R M L := fun w h1 h2 h3 =>
    ⟨h2, h3, Or.inr (Or.inl (by linarith))⟩
  obtain ⟨hc, hd, hb, hr⟩ := cone_transport M L X (1 / 2) hM hL E
    (hEc.mono (fun w hw => hΣ w hw.1 hw.2.1 hw.2.2))
    (hEd.mono (fun w hw => hΣo w hw.1 hw.2.1 hw.2.2))
    (fun w h1 h2 h3 => hEb w (hΣ w h1 h2 h3)) (fun w h1 h2 => hEr w (hΣ w h1 (le_of_eq h2.symm) (by
      rw [h2]; linarith)) h2) hρ0 hρ
  have hline : ∀ s : ℝ, -(L / M) - ρ < s → s < -(L / M) →
      omegaML M L (s : ℂ) = ((Fre M L s : ℝ) : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I ∧ Fre M L s ≤ -(X + 1) := by
    intro s hs1 hs2
    have hne : (s : ℂ) + ((L / M : ℝ) : ℂ) ≠ 0 := by
      have : (s : ℂ) + ((L / M : ℝ) : ℂ) = ((s + L / M : ℝ) : ℂ) := by push_cast; ring
      rw [this]; exact_mod_cast (by linarith : s + L / M ≠ 0)
    have hnorm : ‖(s : ℂ) + ((L / M : ℝ) : ℂ)‖ < ρ := by
      have : (s : ℂ) + ((L / M : ℝ) : ℂ) = ((s + L / M : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_eq_abs, abs_lt]
      constructor <;> linarith
    have hre := cone_re_le M L (X + 1) hM hL hρ0 hρ hnorm hne
    rw [omegaML_re_real] at hre
    refine ⟨Complex.ext ?_ ?_, hre⟩
    · simp [omegaML_re_real]
    · rw [omegaML_im_top M L s hM hL hs2]; simp
  set u : ℝ → ℂ := fun x => E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) with hu
  have hg : ∀ s : ℝ, -(L / M) - ρ < s → s < -(L / M) → E (omegaML M L (s : ℂ)) = u (Fre M L s) := by
    intro s h1 h2
    rw [(hline s h1 h2).1]
  have hspread : ∀ {α x₁ : ℝ}, x₁ ∈ Ioo α (-X + R) → (u x₁).im = 0 → ∀ x ∈ Ioo α (-X + R), (u x).im = 0 := by
    intro α x₁ hx₁ h0
    exact top_real_spread M L R hM hL hR hRL hRM E hEb htop (α := α) (β := -X + R) (x₁ := x₁)
      (by rw [hX]; linarith) hx₁ h0
  set t₀ : ℝ := -(L / M) - ρ / 2 with ht₀
  have ht₀' : -(L / M) - ρ < t₀ ∧ t₀ < -(L / M) := ⟨by rw [ht₀]; linarith, by rw [ht₀]; linarith⟩
  have hx₀ : Fre M L t₀ ≤ -(X + 1) := (hline t₀ ht₀'.1 ht₀'.2).2
  have hmain := DSS.Koebe.cone_smooth_iff (-(L / M)) hρ0 (g := fun ζ => E (omegaML M L ζ)) hc hd hb hr
    (t₀ := t₀) ⟨by linarith [ht₀'.1], ht₀'.2⟩ (by
      intro h0 t ht1 ht2
      have h1 := hline t (by linarith) ht2
      have h2 := hline t₀ ht₀'.1 ht₀'.2
      have hx₀' : Fre M L t₀ ∈ Ioo (min (Fre M L t) (Fre M L t₀) - 1) (-X + R) :=
        ⟨by linarith [min_le_right (Fre M L t) (Fre M L t₀)], by linarith⟩
      have hxt : Fre M L t ∈ Ioo (min (Fre M L t) (Fre M L t₀) - 1) (-X + R) :=
        ⟨by linarith [min_le_left (Fre M L t) (Fre M L t₀)], by linarith⟩
      rw [hg t₀ ht₀'.1 ht₀'.2] at h0
      rw [hg t ht1 ht2]
      exact hspread hx₀' h0 _ hxt)
  rw [hmain, hg t₀ ht₀'.1 ht₀'.2]
  have hxm : -X ∈ Ioo (min (Fre M L t₀) (-X) - 1) (-X + R) :=
    ⟨by linarith [min_le_right (Fre M L t₀) (-X)], by linarith⟩
  have hxt₀ : Fre M L t₀ ∈ Ioo (min (Fre M L t₀) (-X) - 1) (-X + R) :=
    ⟨by linarith [min_le_left (Fre M L t₀) (-X)], by linarith⟩
  constructor
  · intro h
    have := hspread hxt₀ h (-X) hxm
    simpa [hu] using this
  · intro h
    exact hspread hxm (by simpa [hu] using h) _ hxt₀

/-- `f_1` is real on the top line, so `f_c(ω_t)` is real exactly if `f_c(ω_t) − f_1(ω_t)` is. -/
theorem step3_difference (L R : ℝ) (hR : 128 ≤ R) (hRL : R ≤ L) (E : ℂ → ℂ) (e₁ : Wup R L →ᵇ ℂ)
    (he₁ : ∀ ω : Wup R L, ω.1.im = L * π → (e₁ ω).im = 0) :
    (E (((-(L * π + 4 * R) : ℝ) : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)).im = 0 ↔
      (E (((-(L * π + 4 * R) : ℝ) : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) -
        extW (Wup R L) e₁ (((-(L * π + 4 * R) : ℝ) : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)).im = 0 := by
  have hπ := Real.pi_gt_three
  have hRLπ : R ≤ L * π := by nlinarith
  have hmem : (((-(L * π + 4 * R) : ℝ) : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) ∈ Wup R L :=
    Or.inl ⟨by simpa using hRLπ, by simp⟩
  have h0 := he₁ ⟨_, hmem⟩ (by simp)
  have hext : extW (Wup R L) e₁ (((-(L * π + 4 * R) : ℝ) : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) =
      e₁ ⟨_, hmem⟩ := by simp [extW, hmem]
  rw [hext, Complex.sub_im, h0, sub_zero]

theorem Wlo_subset_OcD (R M L : ℝ) (hR : 0 < R) (hRM : R ≤ M * π) (hLπ : 2 * R ≤ L * π) :
    Wlo R M ⊆ OcD R M L := by
  rintro ω (h | h)
  · exact ⟨h.1, by linarith [h.2], Or.inl h.2⟩
  · exact ⟨by linarith [h.1], by linarith [h.2.1], Or.inr (Or.inr ⟨h.2.1, h.2.2⟩)⟩

theorem Wlo_interior_subset (R M L : ℝ) (hR : 0 < R) (hRM : R ≤ M * π) (hL : 0 < L) {ω : ℂ}
    (hω : ω ∈ interior (Wlo R M)) : ω ∈ OiC R M L := by
  obtain ⟨h1, h2⟩ := Wlo_interior R M hR hRM hω
  have hLπ : 0 < L * π := by positivity
  refine ⟨h1, by linarith, ?_⟩
  by_cases hy : ω.im < -R
  · exact Or.inl hy
  · push Not at hy
    obtain ⟨ε, hε, hball⟩ := Metric.mem_nhds_iff.1 (mem_interior_iff_mem_nhds.1 hω)
    have hp : ω + ((-(ε / 2) : ℝ) : ℂ) + ((ε / 2 : ℝ) : ℂ) * Complex.I ∈ Wlo R M := by
      apply hball
      rw [Metric.mem_ball, dist_eq_norm]
      have : ω + ((-(ε / 2) : ℝ) : ℂ) + ((ε / 2 : ℝ) : ℂ) * Complex.I - ω =
          ((-(ε / 2) : ℝ) : ℂ) + ((ε / 2 : ℝ) : ℂ) * Complex.I := by ring
      rw [this]
      refine lt_of_le_of_lt (Complex.norm_le_abs_re_add_abs_im _) ?_
      simp only [Complex.add_re, Complex.ofReal_re, Complex.mul_re, Complex.I_re, Complex.ofReal_im, Complex.I_im,
        mul_zero, zero_mul, sub_zero, add_zero, Complex.add_im, Complex.mul_im, mul_one, zero_add]
      rw [abs_neg, abs_of_pos (by positivity : 0 < ε / 2)]
      linarith
    rcases hp with hp | hp
    · simp only [Complex.add_im, Complex.ofReal_im, Complex.mul_im, Complex.ofReal_re, Complex.I_re,
        Complex.I_im, mul_one, mul_zero, zero_add, add_zero] at hp
      linarith [hp.2]
    · simp only [Complex.add_re, Complex.ofReal_re, Complex.mul_re, Complex.I_re, Complex.ofReal_im, Complex.I_im,
        mul_zero, zero_mul, sub_zero, add_zero] at hp
      exact Or.inr (Or.inr ⟨h2, by linarith [hp.2.2]⟩)

/-- On the part of Ω_c that horizontal rays reach, `f_c` is the solution of `step2_lower`. -/
theorem cone_agrees_lower (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M)
    (E : ℂ → ℂ) (hc : ContinuousOn E (OcD R M L)) (hb : ∀ ω ∈ OcD R M L, ‖E ω‖ ≤ 1 / 2)
    (hd : ∀ ω ∈ OiC R M L, HasDerivAt E (E ω + DSS.EchoFreeContract.bfun (aOne M L (ZcR M L R ω))
      (aTwo M L (ZcR M L R ω)) (aThree L (ZcR M L R ω)) (E ω)) ω) :
    ∃ e : Wlo R M →ᵇ ℂ, ‖e‖ ≤ 1 / 2 ∧
      (∀ ω, e ω = Top (Wlo R M) (Wlo_invariant R M) (fun z => aOne M L (Zlo M L z))
        (fun z => aTwo M L (Zlo M L z)) (fun z => aThree L (Zlo M L z)) e ω) ∧
      ∀ ω ∈ Wlo R M, E ω = extW (Wlo R M) e ω := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hRMπ : R ≤ M * π := by nlinarith
  have hLπ : 2 * R ≤ L * π := by nlinarith
  obtain ⟨e, hn, hf, -, -, -, huniq, -⟩ := step2_lower M L R hM hL hR hRL hRM
  refine ⟨e, hn, hf, huniq E (hc.mono (Wlo_subset_OcD R M L hR0 hRMπ hLπ))
    (fun ω hω => hb ω (Wlo_subset_OcD R M L hR0 hRMπ hLπ hω)) (fun ω hω => ?_)⟩
  have hO := Wlo_interior_subset R M L hR0 hRMπ hL hω
  have hZ : ZcR M L R ω = Zlo M L ω := by
    by_cases h : ω.re ≤ -R
    · simp only [ZcR, if_pos h]
      have hm := Wlo_mem R M hR0 hRMπ (interior_subset hω)
      have hYlo : ω ∈ Ylo M := ⟨hm.2.1, hm.2.2, fun h0 => by rw [h0] at hm; simp at hm; linarith [hm.1]⟩
      exact (Zlo_eq_Zst M L hM hL hYlo (OiC_Yst R M L hR0 hO)).symm
    · simp [ZcR, h]
  have := hd ω hO
  rwa [hZ] at this

end DSS.Strip
