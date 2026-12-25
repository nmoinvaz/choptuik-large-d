import DSS.NKEfixIFT
import DSS.NKIdFin
import DSS.NKColumns

/-!
#1329 (leansmooth, rows 73 to 75): the hypotheses of the new theorems can all hold. At `Y = 0` the field `E = 0` solves `E = Φ(E)`, and
`q = qb ρ e 1 ‖W‖ ‖Z‖ ‖P‖ ‖E‖ 0 = 0 < 1`, so `efixReg_of_contraction` applies (the regularity is trivial there, the point is that the
statement is not empty); the identity is `1 + 0` for `idPlusFinRank_chebPoly`; the zero operator has the columns bound `0`.

    lake env lean review/NonVacuous_leansmooth.lean     -- exit 0
-/

open DSS.NKAlgebra

namespace NonVacuousSmooth

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem phi_zero (e : ℝ) (ω : ℂ) : Phi ρ e ω 0 0 = 0 := by
  unfold Phi Pof Zof Wof
  simp

theorem fixed_zero (e : ℝ) (ω : ℂ) : Efix ρ e ω 0 = 0 := by
  have hex : ∃ E, E = Phi ρ e ω (0 : S ρ) E := ⟨0, (phi_zero e ω).symm⟩
  exact Efix_eq ρ e ω 0 0 (existsUnique_of_exists e ω 0 hex) (phi_zero e ω).symm

theorem Wof_zero (E : S ρ) : Wof ρ 0 E = 0 := by simp [Wof]

theorem Zof_zero (ω : ℂ) (E : S ρ) : Zof ρ ω 0 E = 0 := by simp [Zof, Wof_zero]

theorem Pof_zero (e : ℝ) (ω : ℂ) (E : S ρ) : Pof ρ e ω 0 E = 0 := by simp [Pof, Zof_zero]

theorem q_zero {e : ℝ} (_he : 0 ≤ e ∧ e < 1) {ω : ℝ} :
    qb ρ e 1 ‖Wof ρ (0 : S ρ) (Efix ρ e (ω : ℂ) 0)‖ ‖Zof ρ (ω : ℂ) (0 : S ρ) (Efix ρ e (ω : ℂ) 0)‖
      ‖Pof ρ e (ω : ℂ) (0 : S ρ) (Efix ρ e (ω : ℂ) 0)‖ ‖Efix ρ e (ω : ℂ) (0 : S ρ)‖ 0 < 1 := by
  rw [fixed_zero, Wof_zero, Zof_zero, Pof_zero]
  simp [qb]

/-- `EfixReg` at `Y = 0` from the contraction: the hypotheses hold. -/
theorem efixReg_toy {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) : EfixReg e (ω : ℂ) (0 : S ρ) :=
  efixReg_of_contraction he hω ⟨0, (phi_zero e _).symm⟩ (q_zero he)

theorem idfin_toy {K : ℕ} (hK : 0 < K) (a b e : ℝ) :
    DSS.NKCert.IdPlusFinRank (DSS.NKCenters.chebPoly K (fun k : ℕ => if k = 0 then (1 : EOdd ρ →L[ℂ] EOdd ρ) else 0) a b e) :=
  DSS.NKIdFin.idPlusFinRank_chebPoly hK _ a b e (by simpa using DSS.NKIdFin.finRank_zero) (fun k hk => by
    simpa [Nat.pos_iff_ne_zero.1 hk] using DSS.NKIdFin.finRank_zero)

theorem columns_toy : ‖(0 : EOdd ρ →L[ℂ] EOdd ρ)‖ ≤ 0 :=
  opNorm_le_columns 0 le_rfl (fun p hp => by simp) (by simp)

end NonVacuousSmooth
