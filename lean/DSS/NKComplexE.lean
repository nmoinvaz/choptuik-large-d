import DSS.NKEfixIFT
import DSS.NKBoxLocal
import Mathlib.Analysis.Complex.CauchyIntegral

/-!
# `A_e`, `Φ`, `E` and `F` for a complex `e` (proof/A_all.md §7, "H has poles"; proof/FORMAL.md row 78; #1329)

The columns of `1 − X′F′` are analytic in `e` only for the map `F̃` whose `H_e` is frozen above the power `N₀`: `H` has the
poles `e = −1/(2j+1)` for every `j`, and they accumulate at `0`. Here, for a complex `e`:

* `nuBC e`, `AopC e ω`: `A_e(ω)` (entire in `e`); `AopC (e : ℝ) = Aop` (`AopC_real`).
* `HopT N₀ e = Σ_{m ≤ N₀} 1/(1 + e₁(2m+2)) · diag(1_{min(j,N₀) = m})`, `e₁ = e/(1−e)`: the power `j` is multiplied by
  `1/(1 + e₁(2 min(j, N₀) + 2))` (`coef_HopT`). It equals `Hop` on the powers `≤ N₀` and differs above (`τ` of the note).
* `PhiT N₀ e ω Y E` (`Φ` with `HopT`), `FgenC e E y` (`F` for the field `E`; `Fgen` at real `e`, `FgenC_real`).
* `contDiffAt_PhiT`, `contDiffAt_FgenC`: both are `C^∞` jointly in `(E, Y, ω, e)` where `Re ω ≠ 0`, `e ≠ 1` and
  `1 + e₁(2m+2) ≠ 0` for `m ≤ N₀` (the note's `Re e > −1/(2N₀+1)`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKComplexE

open Filter Topology Metric Set DSS.NKAlgebra

local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)

variable (ρ : ℝ) [Fact (0 < ρ)]

/-- `1/(2j+1) + e` for a complex `e`. -/
noncomputable def nuBC (e : ℂ) : Bdd :=
  BoundedContinuousFunction.ofNormedAddCommGroupDiscrete (fun p : Idx => (((1 / (2 * (p.1 : ℝ) + 1) : ℝ) : ℂ) + e))
    (1 + ‖e‖) (fun p => by
      have h1 : 0 < 2 * (p.1 : ℝ) + 1 := by positivity
      have h2 : 1 / (2 * (p.1 : ℝ) + 1) ≤ 1 := by
        rw [div_le_one h1]; linarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
      have h3 : 0 ≤ 1 / (2 * (p.1 : ℝ) + 1) := by positivity
      calc ‖(((1 / (2 * (p.1 : ℝ) + 1) : ℝ) : ℂ) + e)‖ ≤ ‖(((1 / (2 * (p.1 : ℝ) + 1) : ℝ) : ℂ))‖ + ‖e‖ := norm_add_le _ _
        _ ≤ 1 + ‖e‖ := by
          rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg h3]; linarith)

theorem nuBC_real (e : ℝ) : nuBC (e : ℂ) = nuB e := by
  ext p
  simp only [nuBC, nuB_apply, BoundedContinuousFunction.coe_ofNormedAddCommGroupDiscrete]
  push_cast; rfl

/-- `A_e(ω)` for a complex `e`. -/
noncomputable def AopC (e ω : ℂ) : S ρ →L[ℂ] S ρ := diagA (nuBC e * rr aA ω)

theorem AopC_real (e : ℝ) (ω : ℂ) : AopC ρ (e : ℂ) ω = Aop ρ 0 e ω := by
  simp [AopC, Aop, nuBC_real]

/-- The indicator of the powers `j` with `min(j, N₀) = m`. -/
noncomputable def indB (N₀ m : ℕ) : Bdd :=
  BoundedContinuousFunction.ofNormedAddCommGroupDiscrete (fun p : Idx => if min p.1 N₀ = m then (1 : ℂ) else 0) 1
    (fun p => by split_ifs <;> simp)

/-- The multiplier `1/(1 + e₁(2m+2))` of `H_e` at the power `m`, `e₁ = e/(1−e)`. -/
noncomputable def hc (e : ℂ) (m : ℕ) : ℂ := 1 / (1 + e / (1 - e) * (2 * (m : ℂ) + 2))

/-- **`H̃_e`**: `H_e` with the powers above `N₀` frozen at the value of the power `N₀`; analytic in `e` where no
`1 + e₁(2m+2)`, `m ≤ N₀`, vanishes. -/
noncomputable def HopT (N₀ : ℕ) (e : ℂ) : S ρ →L[ℂ] S ρ :=
  ∑ m ∈ Finset.range (N₀ + 1), hc e m • diagA (indB N₀ m)

theorem coef_HopT (N₀ : ℕ) (e : ℂ) (f : S ρ) (j : ℕ) (μ : ℤ) :
    Alg.coef (j, μ) (HopT ρ N₀ e f) = hc e (min j N₀) * Alg.coef (j, μ) f := by
  unfold HopT
  rw [FunLike.coe_sum, Finset.sum_apply, map_sum]
  simp only [FunLike.coe_smul, Pi.smul_apply, map_smul, coef_diagA, smul_eq_mul, indB,
    BoundedContinuousFunction.coe_ofNormedAddCommGroupDiscrete]
  rw [Finset.sum_eq_single (min j N₀)]
  · simp
  · intro m _ hm
    have : ¬ (min j N₀ = m) := fun h => hm h.symm
    simp [this]
  · intro h
    exfalso; exact h (Finset.mem_range.2 (by omega))

/-- `P = ½(Y² + e u Z²)` for a complex `e`. -/
noncomputable def PofC (e ω : ℂ) (Y E : S ρ) : S ρ :=
  (1 / 2 : ℂ) • (Y * Y + e • (uEl ρ * (Zof ρ ω Y E * Zof ρ ω Y E)))

theorem PofC_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : PofC ρ (e : ℂ) ω Y E = Pof ρ e ω Y E := rfl

/-- **`Φ̃`**: `Φ(E) = H̃(P + e₁ u E (P − E))` for a complex `e`. -/
noncomputable def PhiT (N₀ : ℕ) (e ω : ℂ) (Y E : S ρ) : S ρ :=
  HopT ρ N₀ e (PofC ρ e ω Y E + (e / (1 - e)) • (uEl ρ * (E * (PofC ρ e ω Y E - E))))

/-- **`F`** of the note for a complex `e` and a given field `E`: `(Y − A_e(ω)(cZ), Y_{0,1} + Y_{0,−1})`. -/
noncomputable def FgenC (e : ℂ) (E : S ρ × ℂ → S ρ) (y : S ρ × ℂ) : S ρ × ℂ :=
  (y.1 - AopC ρ e y.2 (Gof ρ y.2 y.1 (E y)),
    Alg.coef ((0 : ℕ), (1 : ℤ)) y.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) y.1)

theorem FgenC_real (e : ℝ) (E : S ρ × ℂ → S ρ) (y : S ρ × ℂ) : FgenC ρ (e : ℂ) E y = Fgen ρ e E y := by
  simp [FgenC, Fgen, AopC_real]

/-- The points where `Φ̃` is analytic. -/
def Good (N₀ : ℕ) (e ω : ℂ) : Prop :=
  ω.re ≠ 0 ∧ 1 - e ≠ 0 ∧ ∀ m ≤ N₀, 1 + e / (1 - e) * (2 * (m : ℂ) + 2) ≠ 0

section Smooth

variable {ρ}

theorem isOpen_re_ne : IsOpen {ω : ℂ | ω.re ≠ 0} := isOpen_ne_fun Complex.continuous_re continuous_const

theorem isBLM_diag : IsBoundedLinearMap ℂ (fun m : Bdd => (diagA m : S ρ →L[ℂ] S ρ)) :=
  { map_add := fun x y => diagA_add x y
    map_smul := fun c x => diagA_smul c x
    bound := ⟨1, one_pos, fun m => by simpa using norm_diagA_le (w := wt ρ 0) m⟩ }

theorem contDiff_diag : ContDiff ℂ C∞ (fun m : Bdd => (diagA m : S ρ →L[ℂ] S ρ)) := isBLM_diag.contDiff

theorem differentiableAt_Bop (ω : ℂ) (hω : ω.re ≠ 0) : DifferentiableAt ℂ (fun ω => Bop ρ 0 ω) ω := by
  have := DifferentiableAt.comp (𝕜 := ℂ) (g := fun ω => Bop ρ 0 ω) ω (hasDerivAt_Bop ρ 0 ω hω).differentiableAt
    (differentiableAt_id (x := ω))
  exact this

theorem contDiffAt_Bop {ω₀ : ℂ} (h : ω₀.re ≠ 0) : ContDiffAt ℂ C∞ (fun ω => Bop ρ 0 ω) ω₀ := by
  have hd : DifferentiableOn ℂ (fun ω => Bop ρ 0 ω) {ω : ℂ | ω.re ≠ 0} := fun ω hω =>
    (differentiableAt_Bop ω hω).differentiableWithinAt
  exact (DifferentiableOn.analyticOnNhd hd isOpen_re_ne ω₀ h).contDiffAt

theorem contDiffAt_rrA {ω₀ : ℂ} (h : ω₀.re ≠ 0) : ContDiffAt ℂ C∞ (fun ω => rr aA ω) ω₀ := by
  have hd : DifferentiableOn ℂ (fun ω => rr aA ω) {ω : ℂ | ω.re ≠ 0} := fun ω hω =>
    (hasDerivAt_rr aA aA_nonneg ω hω).differentiableAt.differentiableWithinAt
  exact (DifferentiableOn.analyticOnNhd hd isOpen_re_ne ω₀ h).contDiffAt

theorem nuBC_eq (e : ℂ) : nuBC e = nuBC 0 + e • (1 : Bdd) := by
  ext p
  simp [nuBC]

theorem contDiff_nuBC : ContDiff ℂ C∞ nuBC := by
  have : nuBC = fun e : ℂ => nuBC 0 + e • (1 : Bdd) := funext nuBC_eq
  rw [this]
  exact contDiff_const.add (contDiff_id.smul contDiff_const)

theorem contDiffAt_AopC {p₀ : ℂ × ℂ} (h : p₀.2.re ≠ 0) :
    ContDiffAt ℂ C∞ (fun p : ℂ × ℂ => AopC ρ p.1 p.2) p₀ := by
  unfold AopC
  have h1 : ContDiffAt ℂ C∞ (fun p : ℂ × ℂ => rr aA p.2) p₀ := (contDiffAt_rrA h).comp p₀ contDiffAt_snd
  have h2 : ContDiff ℂ C∞ (fun p : ℂ × ℂ => nuBC p.1) := contDiff_nuBC.comp contDiff_fst
  exact (contDiff_diag (ρ := ρ)).contDiffAt.comp p₀ (h2.contDiffAt.mul h1)

theorem contDiff_hc (m : ℕ) {e₀ : ℂ} (h1 : 1 - e₀ ≠ 0) (h2 : 1 + e₀ / (1 - e₀) * (2 * (m : ℂ) + 2) ≠ 0) :
    ContDiffAt ℂ C∞ (fun e => hc e m) e₀ := by
  unfold hc
  have h3 : ContDiffAt ℂ C∞ (fun e : ℂ => e / (1 - e)) e₀ := contDiffAt_id.div (contDiffAt_const.sub contDiffAt_id) h1
  exact contDiffAt_const.div (contDiffAt_const.add (h3.mul contDiffAt_const)) h2

theorem contDiffAt_HopT {N₀ : ℕ} {e₀ : ℂ} (h : Good N₀ e₀ 1) : ContDiffAt ℂ C∞ (fun e => HopT ρ N₀ e) e₀ := by
  unfold HopT
  refine ContDiffAt.sum fun m hm => ?_
  exact (contDiff_hc m h.2.1 (h.2.2 m (by simpa [Nat.lt_succ_iff] using hm))).smul contDiffAt_const

end Smooth

section Fields

variable {ρ}

/-- The fields `c, W, Z, P` as `C^∞` functions of `(E, (Y, ω), e)`, at a point with `Re ω ≠ 0`. -/
theorem contDiffAt_ZP {t₀ : S ρ × (S ρ × ℂ) × ℂ} (h : t₀.2.1.2.re ≠ 0) :
    ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Zof ρ t.2.1.2 t.2.1.1 t.1) t₀ ∧
    ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => PofC ρ t.2.2 t.2.1.2 t.2.1.1 t.1) t₀ := by
  have hY : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.1) := contDiff_fst.comp (contDiff_fst.comp contDiff_snd)
  have hω : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.2) := contDiff_snd.comp (contDiff_fst.comp contDiff_snd)
  have he : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.2) := contDiff_snd.comp contDiff_snd
  have hE : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.1) := contDiff_fst
  have hc : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => cOf ρ t.1) := by
    unfold cOf
    exact contDiff_exp_S.comp (((1 / 2 : ℂ) • integ ρ 0).contDiff.comp hE)
  have hW : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Wof ρ t.2.1.1 t.1) := hc.mul hY
  have hB : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Bop ρ 0 t.2.1.2) t₀ :=
    ContDiffAt.comp (g := fun ω => Bop ρ 0 ω) t₀ (contDiffAt_Bop h) hω.contDiffAt
  have hZ : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Zof ρ t.2.1.2 t.2.1.1 t.1) t₀ := hB.clm_apply hW.contDiffAt
  refine ⟨hZ, ?_⟩
  unfold PofC
  exact ((hY.contDiffAt.mul hY.contDiffAt).add (he.contDiffAt.smul (contDiffAt_const.mul (hZ.mul hZ)))).const_smul (1 / 2 : ℂ)

theorem contDiffAt_PhiT {N₀ : ℕ} {t₀ : S ρ × (S ρ × ℂ) × ℂ} (h : Good N₀ t₀.2.2 t₀.2.1.2) :
    ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => PhiT ρ N₀ t.2.2 t.2.1.2 t.2.1.1 t.1) t₀ := by
  obtain ⟨-, hP⟩ := contDiffAt_ZP (t₀ := t₀) h.1
  have he : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.2) := contDiff_snd.comp contDiff_snd
  have hE : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.1) := contDiff_fst
  have he1 : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.2 / (1 - t.2.2)) t₀ :=
    he.contDiffAt.div (contDiffAt_const.sub he.contDiffAt) h.2.1
  have hH : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => HopT ρ N₀ t.2.2) t₀ :=
    ContDiffAt.comp (g := fun e => HopT ρ N₀ e) t₀ (contDiffAt_HopT (ρ := ρ) (N₀ := N₀) (e₀ := t₀.2.2) (show Good N₀ t₀.2.2 1 from ⟨by simp, h.2.1, h.2.2⟩)) he.contDiffAt
  unfold PhiT
  exact hH.clm_apply (hP.add (he1.smul (contDiffAt_const.mul (hE.contDiffAt.mul (hP.sub hE.contDiffAt)))))

theorem contDiffAt_FgenC_fst {t₀ : S ρ × (S ρ × ℂ) × ℂ} (h : t₀.2.1.2.re ≠ 0) :
    ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.1 - AopC ρ t.2.2 t.2.1.2 (Gof ρ t.2.1.2 t.2.1.1 t.1)) t₀ := by
  obtain ⟨hZ, -⟩ := contDiffAt_ZP (t₀ := t₀) h
  have hY : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.1) := contDiff_fst.comp (contDiff_fst.comp contDiff_snd)
  have hω : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.2) := contDiff_snd.comp (contDiff_fst.comp contDiff_snd)
  have he : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.2) := contDiff_snd.comp contDiff_snd
  have hE : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.1) := contDiff_fst
  have hc : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => cOf ρ t.1) := by
    unfold cOf
    exact contDiff_exp_S.comp (((1 / 2 : ℂ) • integ ρ 0).contDiff.comp hE)
  have hG : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Gof ρ t.2.1.2 t.2.1.1 t.1) t₀ := hc.contDiffAt.mul hZ
  have hA : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => AopC ρ t.2.2 t.2.1.2) t₀ := by
    unfold AopC
    have h1 : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => rr aA t.2.1.2) t₀ :=
      ContDiffAt.comp (g := fun ω => rr aA ω) t₀ (contDiffAt_rrA h) hω.contDiffAt
    have h2 : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => nuBC t.2.2) := contDiff_nuBC.comp he
    exact (contDiff_diag (ρ := ρ)).contDiffAt.comp t₀ (h2.contDiffAt.mul h1)
  exact hY.contDiffAt.sub (hA.clm_apply hG)

theorem contDiffAt_FgenC_snd (t₀ : S ρ × (S ρ × ℂ) × ℂ) :
    ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ =>
      Alg.coef ((0 : ℕ), (1 : ℤ)) t.2.1.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) t.2.1.1) t₀ := by
  have hY : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.1) := contDiff_fst.comp (contDiff_fst.comp contDiff_snd)
  have h1 : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Alg.coef ((0 : ℕ), (1 : ℤ)) t.2.1.1) :=
    (Alg.coef ((0 : ℕ), (1 : ℤ))).contDiff.comp hY
  have h2 : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Alg.coef ((0 : ℕ), (-1 : ℤ)) t.2.1.1) :=
    (Alg.coef ((0 : ℕ), (-1 : ℤ))).contDiff.comp hY
  exact (h1.add h2).contDiffAt

theorem contDiffAt_FgenC {t₀ : S ρ × (S ρ × ℂ) × ℂ} (h : t₀.2.1.2.re ≠ 0) :
    ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => FgenC ρ t.2.2 (fun _ => t.1) t.2.1) t₀ :=
  (contDiffAt_FgenC_fst h).prodMk (contDiffAt_FgenC_snd t₀)

end Fields

/-- **The note's checks on the ellipse give `Good`**: `|e| < 1`, `Re e > −1/(2N₀+1)` and `Re ω ≠ 0` (the program's
`|ω(e′) − ω(e_c)| < ω(e_c)`). -/
theorem good_of_re {N₀ : ℕ} {e ω : ℂ} (hω : ω.re ≠ 0) (he1 : ‖e‖ < 1) (hre : -(1 / (2 * (N₀ : ℝ) + 1)) < e.re) :
    Good N₀ e ω := by
  have h1 : 1 - e ≠ 0 := by
    intro h
    have : e = 1 := by linear_combination -h
    rw [this] at he1; simp at he1
  refine ⟨hω, h1, fun m hm => ?_⟩
  intro h0
  have h2 : 1 + e * (2 * (m : ℂ) + 1) = 0 := by
    have : (1 + e / (1 - e) * (2 * (m : ℂ) + 2)) * (1 - e) = 1 + e * (2 * (m : ℂ) + 1) := by
      field_simp; ring
    rw [← this, h0, zero_mul]
  have h3 := congrArg Complex.re h2
  simp at h3
  have hm' : (m : ℝ) ≤ N₀ := by exact_mod_cast hm
  have hpos : (0 : ℝ) < 2 * (N₀ : ℝ) + 1 := by positivity
  have hmpos : (0 : ℝ) < 2 * (m : ℝ) + 1 := by positivity
  have h4 : -(1 / (2 * (m : ℝ) + 1)) ≤ -(1 / (2 * (N₀ : ℝ) + 1)) := by
    rw [neg_le_neg_iff]
    exact one_div_le_one_div_of_le hmpos (by linarith)
  have h5 : -(1 / (2 * (m : ℝ) + 1)) < e.re := lt_of_le_of_lt h4 hre
  have h6 : e.re * (2 * (m : ℝ) + 1) > -1 := by
    have := mul_lt_mul_of_pos_right h5 hmpos
    rw [neg_mul, one_div, inv_mul_cancel₀ hmpos.ne'] at this
    linarith
  nlinarith

section HopReal

/-- **`H̃` and `H` at real `e`**: the same multiplier `1/(1 + e₁(2j+2))` for `j ≤ N₀`, and `H̃` repeats the value at `N₀` above. -/
theorem coef_Hop_sub_HopT {e : ℝ} (he : 0 ≤ e ∧ e < 1) (N₀ : ℕ) (f : S ρ) (j : ℕ) (μ : ℤ) :
    Alg.coef (j, μ) (Hop ρ 0 e f - HopT ρ N₀ (e : ℂ) f) =
      (1 / (1 + (e1 e : ℂ) * (2 * j + 2)) - hc (e : ℂ) (min j N₀)) * Alg.coef (j, μ) f := by
  rw [map_sub, coef_Hop ρ 0 e he, coef_HopT]
  ring

/-- Below the power `N₀ + 1` they agree: `H f = H̃ f` when `f` has no coefficient above the power `N₀`. -/
theorem Hop_eq_HopT_low {e : ℝ} (he : 0 ≤ e ∧ e < 1) (N₀ : ℕ) {f : S ρ} (hf : ∀ j μ, N₀ < j → Alg.coef (j, μ) f = 0) :
    Hop ρ 0 e f = HopT ρ N₀ (e : ℂ) f := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  have := coef_Hop_sub_HopT ρ he N₀ f j μ
  rw [map_sub] at this
  by_cases hj : j ≤ N₀
  · have h1 : hc (e : ℂ) (min j N₀) = 1 / (1 + (e1 e : ℂ) * (2 * j + 2)) := by
      unfold hc; rw [min_eq_left hj]; unfold e1; push_cast; ring_nf
    rw [h1] at this
    exact sub_eq_zero.1 (by rw [this]; ring)
  · rw [coef_Hop ρ 0 e he, coef_HopT, hf j μ (by omega)]; simp

end HopReal

end DSS.NKComplexE
