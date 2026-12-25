import DSS.NKCertLocal
import DSS.NKSpace

/-!
# The certificate for every real D ≥ 200 with the concrete map `F` (proof/A_all.md §7; proof/FORMAL.md row 62; #1329)

`NKCertificate.certificate` takes an abstract `F`. Here `F = Fodd` of `NKSpace.lean`: the map of §2, §3 and §6 on the
space `𝒜₁ × ℂ` with the sum norm `‖Y‖ + |ω|`, with `F′ = fderiv`. What it proves is the differentiability part of
`Encl` (every ball point is a point of differentiability, `FieldWF`) and the continuity in `e` of `F e x` at the zeros
(`box_branch'`). What stays a hypothesis, each named:

* `FieldWF P x₀ r`: for every `e ∈ P` and every `x` in the closed ball of radius `r` about `x₀ e`, the field equation
  `E = Φ(E)` of §6 has a fixed point `E₀`, and `Φ(·; x)` contracts a closed ball about it, for `x` near `x` and for `e'`
  near `e` in `P` (`FieldContrE`). The note checks this with `q < 0.9` ("E is well defined"). Not proved in Lean.
* the three inequalities of Lemma 2 and `X = 1 + finite rank`, for every `e` of the box (`‖X F‖ ≤ R`,
  `‖1 − X F′‖ ≤ Z`, `‖X (F′(x) − F′(x₀))‖ ≤ C ‖x − x₀‖`): the stored numbers `R, Z, C` of `nk_box.py`.
* `hp : ∀ e, ParityPres e`: `F` maps `𝒜₁ × ℂ` into itself (not proved in Lean).
* the centers `x₀` and inverses `X` are continuous in `e` (they are Chebyshev polynomials), and the three center
  distances of `NKCertificate`.
-/

namespace DSS.NKConcrete

open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- `F′`: the Fréchet derivative of the concrete map. -/
noncomputable def dFodd (hp : ∀ e, ParityPres ρ e) (e : ℝ) (x : EOdd ρ) : EOdd ρ →L[ℂ] EOdd ρ :=
  fderiv ℂ (Fodd ρ e (hp e)) x

/-- The contraction hypothesis on a ball: at every `e ∈ P` and `x` in the ball. -/
def FieldWF (P : Set ℝ) (x₀ : ℝ → EOdd ρ) (r : ℝ) : Prop :=
  ∀ e ∈ P, ∀ x ∈ closedBall (x₀ e) r, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal), FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q

theorem hasFDerivAt_Fodd (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} {e : ℝ} {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ}
    {q : NNReal} (h : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) :
    HasFDerivAt (Fodd ρ e (hp e)) (dFodd hp e x) x := by
  obtain ⟨L, dE, hL, -⟩ := hasFDerivAt_Fmap h.toFieldContr
  have h1 := hasFDerivAt_Fx ρ hL
  have h2 := hasFDerivAt_subtype (V := Xodd ρ) (isClosed_Xodd ρ) x.2 h1 (hp e)
  obtain ⟨LV, hLV, -⟩ := h2
  exact hLV.differentiableAt.hasFDerivAt

theorem continuousWithinAt_Fodd (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} (hP : P ⊆ Set.Ico 0 1) {e : ℝ} (he : e ∈ P)
    {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) :
    ContinuousWithinAt (fun e' => Fodd ρ e' (hp e') x) P e := by
  have h1 := continuousWithinAt_Fmap_e hP he h
  have h2 : ContinuousWithinAt (fun e' => Fx ρ e' (x : XP ρ)) P e :=
    (thetaX ρ).symm.continuous.continuousAt.comp_continuousWithinAt h1
  exact (Topology.IsInducing.subtypeVal.continuousWithinAt_iff).2 h2


/-- The hypotheses of one box that stay (all numbers of the note, none about the form of `F`): the contraction of the
field on the ball (`FieldWF`), `X = 1 + finite rank`, and the three inequalities of Lemma 2 for the concrete `F`. -/
structure BoxHyp (hp : ∀ e, ParityPres ρ e) (P : Set ℝ) (x₀ : ℝ → EOdd ρ) (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (R Z C r : ℝ) : Prop where
  sub : P ⊆ Set.Ico 0 1
  wf : FieldWF P x₀ r
  idfin : ∀ e ∈ P, IdPlusFinRank (X e)
  res : ∀ e ∈ P, ‖X e (Fodd ρ e (hp e) (x₀ e))‖ ≤ R
  contr : ∀ e ∈ P, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd hp e (x₀ e)‖ ≤ Z
  curv : ∀ e ∈ P, ∀ x ∈ closedBall (x₀ e) r, ‖X e ∘L (dFodd hp e x - dFodd hp e (x₀ e))‖ ≤ C * ‖x - x₀ e‖

theorem BoxHyp.boxEncl {hp : ∀ e, ParityPres ρ e} {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ}
    {R Z C r : ℝ} (h : BoxHyp hp P x₀ X R Z C r) :
    BoxEncl (fun e => Fodd ρ e (hp e)) P x₀ X (dFodd hp) R Z C r := fun e he =>
  { idfin := h.idfin e he
    diff := fun x hx => by
      obtain ⟨E₀, ε, q, hq⟩ := h.wf e he x hx
      exact (hasFDerivAt_Fodd hp hq).hasFDerivWithinAt
    res := h.res e he
    contr := h.contr e he
    curv := h.curv e he }

theorem BoxHyp.local_cont {hp : ∀ e, ParityPres ρ e} {P : Set ℝ} {x₀ : ℝ → EOdd ρ}
    {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ} (h : BoxHyp hp P x₀ X R Z C r) :
    ∀ e ∈ P, ∀ x, UniqueZero (Fodd ρ e (hp e)) (x₀ e) r x →
      ContinuousWithinAt (fun e' => Fodd ρ e' (hp e') x) P e := fun e he x hx => by
  obtain ⟨E₀, ε, q, hq⟩ := h.wf e he x hx.1
  exact continuousWithinAt_Fodd hp h.sub he hq

/-- **The certificate for every real D ≥ 200 and D = ∞, with the concrete map `F` of §2, §3 and §6.** There is a
continuous `z` on `[0, 1/198]` (`e = 1/(D − 2)`), with connected image, `F e (z e) = 0`, for `e = 0` and every `D ≥ 200`.
The hypotheses are named in the file's docstring; the form of `F` and its differentiability are no longer among them. -/
theorem certificate_concrete (hp : ∀ e, ParityPres ρ e)
    (x₁ x₂ x₃ x₄ : ℝ → EOdd ρ) (X₁ X₂ X₃ X₄ : ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (h₁ : BoxHyp hp (Icc 0 (1 / 2000)) x₁ X₁ (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHyp hp (Icc (1 / 2000) (13 / 10000)) x₂ X₂ (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHyp hp (Icc (13 / 10000) (21 / 6250)) x₃ X₃ (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHyp hp (Icc (21 / 6250) (1 / 198)) x₄ X₄ (box4.R : ℝ) box4.Z box4.C box4.r)
    (c₁ : ContinuousOn x₁ (Icc 0 (1 / 2000)) ∧ ContinuousOn X₁ (Icc 0 (1 / 2000)))
    (c₂ : ContinuousOn x₂ (Icc (1 / 2000) (13 / 10000)) ∧ ContinuousOn X₂ (Icc (1 / 2000) (13 / 10000)))
    (c₃ : ContinuousOn x₃ (Icc (13 / 10000) (21 / 6250)) ∧ ContinuousOn X₃ (Icc (13 / 10000) (21 / 6250)))
    (c₄ : ContinuousOn x₄ (Icc (21 / 6250) (1 / 198)) ∧ ContinuousOn X₄ (Icc (21 / 6250) (1 / 198)))
    (j₁₂ : dist (x₁ (1 / 2000)) (x₂ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (x₂ (13 / 10000)) (x₃ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (x₃ (21 / 6250)) (x₄ (21 / 6250)) ≤ delta34) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc 0 (1 / 2000)) x₁ box1.r z ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc (1 / 2000) (13 / 10000)) x₂ box2.r z ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc (13 / 10000) (21 / 6250)) x₃ box3.r z ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc (21 / 6250) (1 / 198)) x₄ box4.r z ∧
      Fodd ρ 0 (hp 0) (z 0) = 0 ∧
        ∀ D : ℝ, 200 ≤ D → Fodd ρ (1 / (D - 2)) (hp _) (z (1 / (D - 2))) = 0 := by
  have := certificate' (𝕜 := ℂ) (E := EOdd ρ) (fun e => Fodd ρ e (hp e))
    ⟨x₁, X₁, dFodd hp⟩ ⟨x₂, X₂, dFodd hp⟩ ⟨x₃, X₃, dFodd hp⟩ ⟨x₄, X₄, dFodd hp⟩
    h₁.boxEncl h₂.boxEncl h₃.boxEncl h₄.boxEncl c₁ c₂ c₃ c₄
    h₁.local_cont h₂.local_cont h₃.local_cont h₄.local_cont j₁₂ j₂₃ j₃₄
  exact this

end DSS.NKConcrete
