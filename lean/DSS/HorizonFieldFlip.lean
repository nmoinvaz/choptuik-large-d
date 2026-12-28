import DSS.HorizonField
import DSS.HorizonFlip

/-!
# The capstone with the symmetry, the constants uniform in `τ`, and an instance (#1329; proof/FORMAL.md rows 116, 117)

`HorizonField.horizon_field` takes the periodic solution `mP τ` of the limit equation and its bound `Bm` as hypotheses, and one
constant for all `τ` for `B` (bound of `Pf T (γ τ)`), `Bm`, `W₀` (the data on the cone), `hgrow` and `hrate`. This file removes
`mP`, `Bm` and `W₀` from the hypotheses, and shows which of the others follow from continuity and periodicity.

**Item 3, `horizon_field_flip`.** `γ τ` is `h`-periodic, `pP τ` is `h`-antiperiodic, `T = 2h`. `mP τ` is the explicit antiperiodic
solution `HorizonFlip.mA h (D − 2) (γ τ) (pP τ)` (item 1): it exists for every `D`, `D = 4 − 2x` (`ε = 0`) included, and
`|mP| ≤ Bm := |D − 2| P h exp (2 Ag h)`, where `P`, `Ag` bound `|pP|` and `|1 − γ − (D−2)/2|` for all `τ`. There is no `ε` in `Bm`.
Named hypotheses that are not proved here: those of `horizon_field` (`hx`, `hε1`, `hgrow`, `hrate`, `hratep`, `hA`, `hAlim`, `hℓlo`, …)
and `hAg`, `hP`, `hW` (uniform bounds: item 4 gives them from continuity and periodicity, `Ag_uniform`, `P_uniform`, `W_uniform`).

**Item 4.** `F(τ, s)` jointly continuous.
* `uniform_bound_ps`: `|F|` periodic in `τ` (period `Θ`) and in `s` (period `T`): `F` is bounded on `ℝ × ℝ`. Compactness of `[0, Θ] × [0, T]`.
* `uniform_bound`: `F` continuous on `ℝ × [0, ∞)`, `|F|` periodic in `τ`, and a TAIL estimate uniform in `τ`
  (`|F τ s| ≤ M` for `s ≥ S`, all `τ`): `F` is bounded on `ℝ × [0, ∞)`. A bound for each `τ` separately is NOT enough: see the control in
  `review/check_leanhorizon3.py`, `F = √s · (s sin² τ) exp (−s sin² τ)`, bounded in `s` for each `τ`, `sup_τ F(τ, s) ≥ √s/e`.
* From continuity and periodicity alone (`Pf_uniform`, `P_uniform`, `Ag_uniform`, `W_uniform`): `hB`, the bounds `P` and `Ag` that give
  `hBm`, and `hW₀`. Their data are periodic in `s` or are a number per `τ`, so no tail is involved.
* NOT from them: `hgrow` and `hrate`. They are statements about `s → ∞` uniformly in `τ`, and `uniform_bound` needs the uniform tail
  as a hypothesis; the counterexample above is continuous and `2π`-periodic in `τ` and fails it.
-/

namespace DSS.HorizonFieldFlip

open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent DSS.HorizonPerturbed DSS.HorizonRate
  DSS.HorizonField DSS.HorizonFlip

noncomputable section

/-! ### Item 4: uniform constants -/

/-- `F` jointly continuous, `|F|` periodic in `τ` (period `Θ`) and in `s` (period `T`): `F` is bounded on `ℝ × ℝ`. -/
theorem uniform_bound_ps {F : ℝ → ℝ → ℝ} {Θ T : ℝ} (hΘ : 0 < Θ) (hT : 0 < T)
    (hF : Continuous fun x : ℝ × ℝ => F x.1 x.2) (hτ : ∀ τ s, |F (τ + Θ) s| = |F τ s|)
    (hs : ∀ τ s, |F τ (s + T)| = |F τ s|) : ∃ B : ℝ, ∀ τ s, |F τ s| ≤ B := by
  obtain ⟨C, hC⟩ := (isCompact_Icc.prod isCompact_Icc : IsCompact (Icc 0 Θ ×ˢ Icc 0 T)).exists_bound_of_continuousOn
    hF.continuousOn
  refine ⟨C, fun τ s => ?_⟩
  obtain ⟨y, hy, hyτ⟩ := (show Function.Periodic (fun τ => |F τ s|) Θ from fun τ => hτ τ s).exists_mem_Ico₀ hΘ τ
  obtain ⟨z, hz, hzs⟩ := (show Function.Periodic (fun s => |F y s|) T from fun s => hs y s).exists_mem_Ico₀ hT s
  have := hC (y, z) ⟨Ico_subset_Icc_self hy, Ico_subset_Icc_self hz⟩
  simp only [Real.norm_eq_abs] at this hyτ hzs
  exact hyτ.trans_le (hzs.trans_le this)

/-- Item 4: `F` continuous on `ℝ × [0, ∞)`, `|F|` periodic in `τ`, and a tail estimate uniform in `τ`: `F` is bounded on `ℝ × [0, ∞)`. -/
theorem uniform_bound {F : ℝ → ℝ → ℝ} {Θ S M : ℝ} (hΘ : 0 < Θ)
    (hF : ContinuousOn (fun x : ℝ × ℝ => F x.1 x.2) (univ ×ˢ Ici 0)) (hτ : ∀ τ s, |F (τ + Θ) s| = |F τ s|)
    (htail : ∀ τ s, S ≤ s → |F τ s| ≤ M) : ∃ B : ℝ, ∀ τ s, 0 ≤ s → |F τ s| ≤ B := by
  have hK : Icc 0 Θ ×ˢ Icc 0 (max S 0) ⊆ univ ×ˢ Ici 0 := fun x hx => ⟨mem_univ _, hx.2.1⟩
  obtain ⟨C, hC⟩ := (isCompact_Icc.prod isCompact_Icc : IsCompact (Icc 0 Θ ×ˢ Icc 0 (max S 0))).exists_bound_of_continuousOn
    (hF.mono hK)
  refine ⟨max C M, fun τ s hs0 => ?_⟩
  by_cases hS : S ≤ s
  · exact (htail τ s hS).trans (le_max_right _ _)
  · push Not at hS
    obtain ⟨y, hy, hyτ⟩ := (show Function.Periodic (fun τ => |F τ s|) Θ from fun τ => hτ τ s).exists_mem_Ico₀ hΘ τ
    have := hC (y, s) ⟨Ico_subset_Icc_self hy, hs0, le_max_of_le_left hS.le⟩
    simp only [Real.norm_eq_abs] at this hyτ
    exact (hyτ.trans_le this).trans (le_max_left _ _)

/-- A number per `τ`, continuous with `|·|` periodic: bounded (the cone data, `hW₀`). -/
theorem W_uniform {c : ℝ → ℝ} {Θ : ℝ} (hΘ : 0 < Θ) (hc : Continuous c) (hper : ∀ τ, |c (τ + Θ)| = |c τ|) :
    ∃ W : ℝ, ∀ τ, |c τ| ≤ W :=
  (uniform_bound_ps (F := fun τ _ => c τ) hΘ one_pos (hc.comp continuous_fst) (fun τ _ => hper τ)
    (fun _ _ => rfl)).imp fun _ hB τ => hB τ 0

/-- The coefficient `pP` (continuous in `(τ, s)`, `|pP|` periodic in `τ` and in `s`): `|pP| ≤ P` for all `τ`, `s` (`hP`). -/
theorem P_uniform {pP : ℝ → ℝ → ℝ} {Θ h : ℝ} (hΘ : 0 < Θ) (hh : 0 < h)
    (hc : Continuous fun x : ℝ × ℝ => pP x.1 x.2) (hτ : ∀ τ s, pP (τ + Θ) s = pP τ s ∨ pP (τ + Θ) s = -pP τ s)
    (hs : ∀ τ s, pP τ (s + h) = -pP τ s) : ∃ P : ℝ, ∀ τ s, |pP τ s| ≤ P :=
  uniform_bound_ps hΘ hh hc
    (fun τ s => by rcases hτ τ s with h1 | h1 <;> simp [h1])
    (fun τ s => by simp [hs τ s])

/-- The coefficient `1 − γ − n/2`: `|1 − γ − n/2| ≤ Ag` for all `τ`, `s` (`hAg`). `γ` is periodic in `τ` and in `s`. -/
theorem Ag_uniform {γ : ℝ → ℝ → ℝ} {n Θ h : ℝ} (hΘ : 0 < Θ) (hh : 0 < h)
    (hc : Continuous fun x : ℝ × ℝ => γ x.1 x.2) (hτ : ∀ τ s, γ (τ + Θ) s = γ τ s)
    (hs : ∀ τ s, γ τ (s + h) = γ τ s) : ∃ Ag : ℝ, ∀ τ s, |1 - γ τ s - n / 2| ≤ Ag :=
  uniform_bound_ps (F := fun τ s => 1 - γ τ s - n / 2) hΘ hh (by fun_prop)
    (fun τ s => by simp [hτ τ s]) (fun τ s => by simp [hs τ s])

/-- `hB`: `|Pf T (γ τ) s| ≤ B` for all `τ`, `s`, from joint continuity and periodicity of `γ` in `s` (period `T`) and `τ`. -/
theorem Pf_uniform {γ : ℝ → ℝ → ℝ} {Θ T : ℝ} (hΘ : 0 < Θ) (hT : 0 < T)
    (hc : Continuous fun x : ℝ × ℝ => γ x.1 x.2) (hτ : ∀ τ s, γ (τ + Θ) s = γ τ s)
    (hs : ∀ τ s, γ τ (s + T) = γ τ s) : ∃ B : ℝ, ∀ τ s, |Pf T (γ τ) s| ≤ B := by
  have hγτ : ∀ τ, Continuous (γ τ) := fun τ => hc.comp (Continuous.prodMk_right τ)
  have h1 : Continuous fun x : ℝ × ℝ => ∫ t in (0 : ℝ)..x.2, γ x.1 t :=
    continuous_parametric_intervalIntegral_of_continuous (f := fun (x : ℝ × ℝ) t => γ x.1 t) (a₀ := 0)
      (by exact hc.comp ((continuous_fst.comp continuous_fst).prodMk continuous_snd)) continuous_snd
  have h2 : Continuous fun τ : ℝ => ∫ t in (0 : ℝ)..T, γ τ t :=
    continuous_parametric_intervalIntegral_of_continuous' (f := fun (τ : ℝ) t => γ τ t) (by exact hc) 0 T
  refine uniform_bound_ps (F := fun τ s => Pf T (γ τ) s) hΘ hT ?_ ?_ ?_
  · unfold Pf Phi mean
    exact h1.sub ((h2.comp continuous_fst).div_const T |>.mul continuous_snd)
  · intro τ s
    have : γ (τ + Θ) = γ τ := funext fun s => hτ τ s
    simp only [this]
  · intro τ s
    have := Pf_periodic hT (hγτ τ) (fun t => hs τ t) s
    simp only [this]

/-! ### Item 3: the capstone with the symmetry -/

/-- Item 3. The capstone of `horizon_field` with the periodic part given by the symmetry: `γ τ` is `h`-periodic, `pP τ` is
`h`-antiperiodic, `T = 2h`; `mP τ` is the antiperiodic solution `mA h (D − 2) (γ τ) (pP τ)` of item 1, `Bm = |D − 2| P h exp (2 Ag h)`.
No hypothesis excludes `ε = 0` (`D = 4 − 2x`); `Bm` does not grow as `ε → 0`.
Hypotheses `hAg`, `hP`, `hW` are the uniform bounds of item 4; the rest are those of `horizon_field` (see its docstring). -/
theorem horizon_field_flip {D h x τ₀ B C c a P Ag W A₀ : ℝ} {γ pP b g p K m : ℝ → ℝ → ℝ} {A Kr μr ℓ ph : ℝ → ℝ}
    (hh : 0 < h) (hD : 2 < D) (hx : x < 1)
    (hγc : ∀ τ, τ₀ ≤ τ → Continuous (γ τ)) (hγp : ∀ τ, τ₀ ≤ τ → Function.Periodic (γ τ) h)
    (hpPc : ∀ τ, τ₀ ≤ τ → Continuous (pP τ)) (hpPa : ∀ τ, τ₀ ≤ τ → ∀ s, pP τ (s + h) = -pP τ s)
    (hbpos : ∀ τ, τ₀ ≤ τ → ∀ s, 0 < b τ s) (hbper : ∀ τ, τ₀ ≤ τ → Function.Periodic (b τ) (2 * h))
    (hbd : ∀ τ, τ₀ ≤ τ → ∀ s, HasDerivAt (b τ) (b τ s * (2 * pP τ s ^ 2 - γ τ s)) s)
    (hxdef : ∀ τ, τ₀ ≤ τ → x = mean (2 * h) (fun s => 2 * pP τ s ^ 2))
    (hAg : ∀ τ, τ₀ ≤ τ → ∀ s, |1 - γ τ s - (D - 2) / 2| ≤ Ag) (hP : ∀ τ, τ₀ ≤ τ → ∀ s, |pP τ s| ≤ P)
    (hW : ∀ τ, τ₀ ≤ τ → |m τ 0| ≤ W)
    (hgc : ∀ τ, τ₀ ≤ τ → Continuous (g τ)) (hpc : ∀ τ, τ₀ ≤ τ → Continuous (p τ))
    (hK : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → HasDerivWithinAt (K τ) (K τ s * (1 - g τ s)) (Ici 0) s)
    (hKcone : ∀ τ, τ₀ ≤ τ → K τ 0 = 1) (hc : 0 < c) (ha : 0 < a)
    (hB : ∀ τ, τ₀ ≤ τ → ∀ s, |Pf (2 * h) (γ τ) s| ≤ B)
    (hgrow : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K τ s)
    (hrate : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → |g τ s - γ τ s| ≤ C / K τ s)
    (hratep : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → |p τ s - pP τ s| ≤ C / K τ s)
    (hm : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s →
      HasDerivWithinAt (m τ) ((1 - g τ s - (D - 2) / 2) * m τ s - (D - 2) / 2 * p τ s) (Ici 0) s)
    (hε1 : eps (D - 2) x < 1) (hA₀ : 0 < A₀)
    (hAlim : ∀ τ, τ₀ ≤ τ →
      Tendsto (fun s => (m τ s - mA h (D - 2) (γ τ) (pP τ) s) / Eg (D - 2) (g τ) s) atTop (𝓝 (A τ)))
    (hA : ∀ τ, τ₀ ≤ τ → A₀ ≤ |A τ|)
    (hKr : ∀ τ, τ₀ ≤ τ → Kr τ = K τ (τ + ℓ τ))
    (hμr : ∀ τ, τ₀ ≤ τ → μr τ = m τ (τ + ℓ τ) - mA h (D - 2) (γ τ) (pP τ) (τ + ℓ τ))
    (hℓ : ∀ τ, τ₀ ≤ τ → HasDerivAt ℓ (-(1 / Kr τ)) τ) (hray : ∀ τ, τ₀ ≤ τ → 0 ≤ τ + ℓ τ)
    (hℓlo : ∃ ℓlo : ℝ, ∀ τ, τ₀ ≤ τ → ℓlo ≤ ℓ τ)
    (hKrc : ContinuousOn Kr (Ici τ₀)) (hμc : ContinuousOn μr (Ici τ₀))
    (hph : ∀ τ, τ₀ ≤ τ → HasDerivAt ph (-(μr τ / Kr τ)) τ) :
    (∃ ℓinf : ℝ, Tendsto ℓ atTop (𝓝 ℓinf) ∧ ∀ τ, τ₀ ≤ τ → ℓ τ - ℓinf = ∫ t in Ioi τ, 1 / Kr t) ∧
    ∃ c' C' τ₁ phI : ℝ, 0 < c' ∧ τ₀ ≤ τ₁ ∧ Tendsto ph atTop (𝓝 phI) ∧ ∀ τ, τ₁ ≤ τ →
      c' * (∫ t in Ioi τ, 1 / Kr t) ^ ((D - 2) / (2 * (1 - x))) ≤ |ph τ - phI| ∧
      |ph τ - phI| ≤ C' * (∫ t in Ioi τ, 1 / Kr t) ^ ((D - 2) / (2 * (1 - x))) := by
  have hp2 : ∀ τ, τ₀ ≤ τ → ∀ s, pP τ (s + 2 * h) = pP τ s := fun τ hτ s => by
    rw [show s + 2 * h = s + h + h by ring, hpPa τ hτ, hpPa τ hτ]; ring
  have hg2 : ∀ τ, τ₀ ≤ τ → Function.Periodic (γ τ) (2 * h) := fun τ hτ s => by
    rw [show s + 2 * h = s + h + h by ring, hγp τ hτ, hγp τ hτ]
  have hBm : ∀ τ, τ₀ ≤ τ → ∀ s, |mA h (D - 2) (γ τ) (pP τ) s| ≤ |D - 2| * P * h * Real.exp (2 * Ag * h) :=
    fun τ hτ s => mA_bound hh (hγc τ hτ) (hγp τ hτ) (hpPc τ hτ) (hpPa τ hτ) (hAg τ hτ) (hP τ hτ) s
  refine horizon_field (T := 2 * h) (mP := fun τ => mA h (D - 2) (γ τ) (pP τ))
    (Bm := |D - 2| * P * h * Real.exp (2 * Ag * h)) (W₀ := W + |D - 2| * P * h * Real.exp (2 * Ag * h))
    (by positivity) hD hx hγc hg2 hpPc (fun τ hτ => hp2 τ hτ) hbpos hbper hbd hxdef hgc hpc hK hKcone hc ha hB hgrow
    hrate hratep (fun τ hτ s => mA_hasDerivAt (hγc τ hτ) (hpPc τ hτ) s) hBm hm
    (fun τ hτ => ?_) hε1 hA₀ hAlim hA hKr hμr hℓ hray hℓlo hKrc hμc hph
  have := hW τ hτ
  have h2 := hBm τ hτ 0
  calc |m τ 0 - mA h (D - 2) (γ τ) (pP τ) 0| ≤ |m τ 0| + |mA h (D - 2) (γ τ) (pP τ) 0| := abs_sub _ _
    _ ≤ _ := add_le_add this h2

end

end DSS.HorizonFieldFlip
