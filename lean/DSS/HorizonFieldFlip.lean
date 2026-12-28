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

/-- Items 3 and 4 together. The uniform constants of `horizon_field_flip` (`B` of `hB`, `P`, `Ag` of `hBm`, `W` of `hW₀`) are not
hypotheses here: they come from `Pf_uniform`, `P_uniform`, `Ag_uniform`, `W_uniform` and so from joint continuity in `(τ, s)`,
periodicity in `s` (`h`), periodicity of `γ` in `τ` (period `Θ`), `pP (τ + Θ) = ± pP τ`, and `|m τ 0|` periodic in `τ`
(these are for all `τ`, since the data are defined for every `τ`). Still hypotheses, because they are statements as `s → ∞`:
`hgrow`, `hrate`, `hratep`, `hAlim`, `hA` (see the docstring of this file for the counterexample to getting them from continuity). -/
theorem horizon_field_flip_uniform {D h Θ x τ₀ C c a A₀ : ℝ} {γ pP b g p K m : ℝ → ℝ → ℝ} {A Kr μr ℓ ph : ℝ → ℝ}
    (hh : 0 < h) (hΘ : 0 < Θ) (hD : 2 < D) (hx : x < 1)
    (hγj : Continuous fun y : ℝ × ℝ => γ y.1 y.2) (hγτ : ∀ τ s, γ (τ + Θ) s = γ τ s) (hγs : ∀ τ s, γ τ (s + h) = γ τ s)
    (hpPj : Continuous fun y : ℝ × ℝ => pP y.1 y.2)
    (hpPτ : ∀ τ s, pP (τ + Θ) s = pP τ s ∨ pP (τ + Θ) s = -pP τ s) (hpPa : ∀ τ s, pP τ (s + h) = -pP τ s)
    (hmc : Continuous fun τ => m τ 0) (hmτ : ∀ τ, |m (τ + Θ) 0| = |m τ 0|)
    (hbpos : ∀ τ, τ₀ ≤ τ → ∀ s, 0 < b τ s) (hbper : ∀ τ, τ₀ ≤ τ → Function.Periodic (b τ) (2 * h))
    (hbd : ∀ τ, τ₀ ≤ τ → ∀ s, HasDerivAt (b τ) (b τ s * (2 * pP τ s ^ 2 - γ τ s)) s)
    (hxdef : ∀ τ, τ₀ ≤ τ → x = mean (2 * h) (fun s => 2 * pP τ s ^ 2))
    (hgc : ∀ τ, τ₀ ≤ τ → Continuous (g τ)) (hpc : ∀ τ, τ₀ ≤ τ → Continuous (p τ))
    (hK : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → HasDerivWithinAt (K τ) (K τ s * (1 - g τ s)) (Ici 0) s)
    (hKcone : ∀ τ, τ₀ ≤ τ → K τ 0 = 1) (hc : 0 < c) (ha : 0 < a)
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
  obtain ⟨Ag, hAg⟩ := Ag_uniform (n := D - 2) hΘ hh hγj hγτ hγs
  obtain ⟨P, hP⟩ := P_uniform hΘ hh hpPj hpPτ hpPa
  obtain ⟨W, hW⟩ := W_uniform hΘ hmc hmτ
  have hγ2 : ∀ τ s, γ τ (s + 2 * h) = γ τ s := fun τ s => by
    rw [show s + 2 * h = s + h + h by ring, hγs, hγs]
  obtain ⟨B, hB⟩ := Pf_uniform (T := 2 * h) hΘ (by positivity) hγj hγτ hγ2
  exact horizon_field_flip hh hD hx (hγc := fun τ _ => hγj.comp (Continuous.prodMk_right τ))
    (hγp := fun τ _ s => hγs τ s) (hpPc := fun τ _ => hpPj.comp (Continuous.prodMk_right τ))
    (hpPa := fun τ _ => hpPa τ) (hAg := fun τ _ => hAg τ) (hP := fun τ _ => hP τ) (hW := fun τ _ => hW τ)
    (hB := fun τ _ => hB τ) hbpos hbper hbd hxdef hgc hpc hK hKcone hc ha hgrow hrate hratep hm hε1 hA₀ hAlim hA hKr hμr hℓ
    hray hℓlo hKrc hμc hph

/-- The counterexample of item 4: `F τ s = √|s| (|s| sin² τ) exp (−|s| sin² τ)`. -/
def counterF (τ s : ℝ) : ℝ := Real.sqrt |s| * (|s| * Real.sin τ ^ 2) * Real.exp (-(|s| * Real.sin τ ^ 2))

theorem counterF_bound_pos (v : ℝ) (hv : 0 ≤ v) : Real.sqrt v * v * Real.exp (-v) ≤ 3 / 2 := by
  have he := Real.exp_pos v
  have h1 : v ≤ Real.exp v := by linarith [Real.add_one_le_exp v]
  have h2 : v ^ 2 ≤ 2 * Real.exp v := by nlinarith [Real.quadratic_le_exp_of_nonneg hv]
  have h3 : Real.sqrt v ≤ (1 + v) / 2 := by
    nlinarith [Real.sq_sqrt hv, sq_nonneg (Real.sqrt v - 1), Real.sqrt_nonneg v]
  have h4 : Real.exp (-v) * Real.exp v = 1 := by rw [← Real.exp_add]; simp
  have hn := Real.exp_pos (-v)
  calc Real.sqrt v * v * Real.exp (-v) ≤ (1 + v) / 2 * v * Real.exp (-v) := by gcongr
    _ = (v * Real.exp (-v) + v ^ 2 * Real.exp (-v)) / 2 := by ring
    _ ≤ (1 + 2) / 2 := by
        have a1 : v * Real.exp (-v) ≤ 1 := by nlinarith [mul_le_mul_of_nonneg_right h1 hn.le]
        have a2 : v ^ 2 * Real.exp (-v) ≤ 2 := by nlinarith [mul_le_mul_of_nonneg_right h2 hn.le]
        linarith
    _ = 3 / 2 := by norm_num

/-- Item 4, why a tail estimate is needed: `F` is continuous on `ℝ × ℝ` and `2π`-periodic in `τ`, bounded in `s ≥ 0` for each `τ`, but
not bounded on `ℝ × [0, ∞)`. -/
theorem pointwise_bound_not_enough :
    Continuous (fun x : ℝ × ℝ => counterF x.1 x.2) ∧ (∀ τ s, counterF (τ + 2 * Real.pi) s = counterF τ s) ∧
    (∀ τ, ∃ B : ℝ, ∀ s, 0 ≤ s → |counterF τ s| ≤ B) ∧ ¬ ∃ B : ℝ, ∀ τ s, 0 ≤ s → |counterF τ s| ≤ B := by
  refine ⟨?_, fun τ s => by simp [counterF, Real.sin_add_two_pi], fun τ => ?_, ?_⟩
  · unfold counterF
    fun_prop
  · by_cases hu : Real.sin τ ^ 2 = 0
    · exact ⟨0, fun s _ => by simp [counterF, hu]⟩
    · have hu' : 0 < Real.sin τ ^ 2 := lt_of_le_of_ne (sq_nonneg _) (Ne.symm hu)
      have hsq : 0 < Real.sqrt (Real.sin τ ^ 2) := Real.sqrt_pos.2 hu'
      refine ⟨3 / 2 / Real.sqrt (Real.sin τ ^ 2), fun s hs => ?_⟩
      have hv : 0 ≤ s * Real.sin τ ^ 2 := by positivity
      have hk := counterF_bound_pos _ hv
      have e1 : Real.sqrt s = Real.sqrt (s * Real.sin τ ^ 2) / Real.sqrt (Real.sin τ ^ 2) := by
        rw [Real.sqrt_mul hs, mul_div_assoc, div_self hsq.ne', mul_one]
      unfold counterF
      rw [abs_of_nonneg hs, e1, abs_of_nonneg (by positivity), div_mul_eq_mul_div, div_mul_eq_mul_div,
        div_le_div_iff_of_pos_right hsq]
      linarith
  · rintro ⟨B, hB⟩
    set s : ℝ := (4 * (|B| + 1)) ^ 2 with hs
    have hs1 : 0 < s := by positivity
    have hsq : Real.sqrt s = 4 * (|B| + 1) := by rw [hs]; exact Real.sqrt_sq (by positivity)
    have hr : 0 < Real.sqrt s := Real.sqrt_pos.2 hs1
    set τ : ℝ := Real.arcsin (1 / Real.sqrt s) with hτ
    have hle : 1 / Real.sqrt s ≤ 1 := by
      rw [div_le_one hr, hsq]; nlinarith [abs_nonneg B]
    have hge : -1 ≤ 1 / Real.sqrt s := by have : 0 < 1 / Real.sqrt s := by positivity
                                          linarith
    have hsin : Real.sin τ = 1 / Real.sqrt s := Real.sin_arcsin hge hle
    have hv : s * Real.sin τ ^ 2 = 1 := by
      rw [hsin, div_pow, Real.sq_sqrt hs1.le]; field_simp
    have h1 := hB τ s hs1.le
    unfold counterF at h1
    rw [abs_of_pos hs1, hv, hsq, abs_of_nonneg (by positivity)] at h1
    have he : 1 / 4 ≤ Real.exp (-1) := by
      have h2 := Real.add_one_le_exp (-1 / 2 : ℝ)
      have h3 : Real.exp (-1) = Real.exp (-1 / 2) * Real.exp (-1 / 2) := by rw [← Real.exp_add]; norm_num
      rw [h3]; nlinarith
    nlinarith [abs_nonneg B, le_abs_self B, mul_le_mul_of_nonneg_left he (by positivity : (0 : ℝ) ≤ 4 * (|B| + 1))]

/-! ### Item 5: an instance, with the free part not zero -/

/-- The ray of the instance, `ℓ(τ) = ln (1 + e^{−τ})`: with `K = e^s` it solves `ℓ' = −1/K(τ + ℓ)`, and `τ + ℓ = ln (e^τ + 1)`. -/
def rayℓ (τ : ℝ) : ℝ := Real.log (1 + Real.exp (-τ))

/-- The free part of the instance along the ray, `μr = e^{(1 − n/2)(τ + ℓ)}` (`m = e^{(1 − n/2) s}`, `mP = 0`). -/
def instμ (D τ : ℝ) : ℝ := Real.exp ((1 - (D - 2) / 2) * (τ + rayℓ τ))

/-- The field's free part along the ray, `ph(τ) = −∫₀^τ μr/Kr`. -/
def instPh (D τ : ℝ) : ℝ := -∫ t in (0 : ℝ)..τ, instμ D t / Real.exp (t + rayℓ t)

theorem rayℓ_continuous : Continuous rayℓ :=
  Continuous.log (by fun_prop) (fun τ => (by positivity : (0 : ℝ) < 1 + Real.exp (-τ)).ne')

theorem rayℓ_nonneg (τ : ℝ) : 0 ≤ rayℓ τ :=
  Real.log_nonneg (by linarith [Real.exp_pos (-τ)])

theorem exp_ray (τ : ℝ) : Real.exp (τ + rayℓ τ) = Real.exp τ + 1 := by
  unfold rayℓ
  rw [Real.exp_add, Real.exp_log (by positivity), mul_add, mul_one, ← Real.exp_add]
  simp

theorem ray_nonneg (τ : ℝ) : 0 ≤ τ + rayℓ τ := by
  have h1 : 1 ≤ Real.exp (τ + rayℓ τ) := by rw [exp_ray]; linarith [Real.exp_pos τ]
  have := Real.log_le_log one_pos h1
  rw [Real.log_one, Real.log_exp] at this
  exact this

theorem rayℓ_hasDerivAt (τ : ℝ) : HasDerivAt rayℓ (-(1 / Real.exp (τ + rayℓ τ))) τ := by
  have h1 : HasDerivAt (fun τ => 1 + Real.exp (-τ)) (-Real.exp (-τ)) τ := by
    have := ((hasDerivAt_id τ).neg.exp).const_add 1
    simpa using this
  have h2 := h1.log (by positivity : (1 + Real.exp (-τ)) ≠ 0)
  refine h2.congr_deriv ?_
  rw [exp_ray]
  have h3 : Real.exp (-τ) * Real.exp τ = 1 := by rw [← Real.exp_add]; simp
  have := Real.exp_pos τ
  have := Real.exp_pos (-τ)
  field_simp
  nlinarith [h3]

theorem instμ_continuous (D : ℝ) : Continuous (instμ D) := by
  unfold instμ
  have := rayℓ_continuous
  fun_prop

theorem instPh_hasDerivAt (D τ : ℝ) : HasDerivAt (instPh D) (-(instμ D τ / Real.exp (τ + rayℓ τ))) τ := by
  have hc : Continuous fun t => instμ D t / Real.exp (t + rayℓ t) :=
    (instμ_continuous D).div (by have := rayℓ_continuous; fun_prop) (fun t => (Real.exp_pos _).ne')
  exact ((hc.integral_hasStrictDerivAt 0 τ).hasDerivAt).neg

/-- With constant data (`γ = pP = p = 0`, `b = 1`, `K = e^s`, `x = 0`) the antiperiodic solution is `0`. -/
theorem mA_zero_data (h n s : ℝ) : mA h n (fun _ => 0) (fun _ => 0) s = 0 := by
  simp [mA, Jint]

/-- Item 5. All hypotheses of `horizon_field_flip` hold for explicit data, for every `2 < D < 6` (`ε = (D − 4)/2 < 1`; `D = 4` is
`ε = 0`): `γ = pP = g = p = 0`, `b = 1`, `K = e^s`, `c = a = 1`, `C = 0`, `x = 0`, `m = e^{(1 − n/2) s}` (free part `A = 1 ≠ 0`),
the ray `ℓ = ln (1 + e^{−τ})`, `Kr = e^τ + 1`. The conclusion is the capstone's for these data: `ln r − ln r∞ = ∫_τ^∞ 1/Kr` and
`c' y^e ≤ |ph − ph∞| ≤ C' y^e` with `e = (D − 2)/2`. The periodic part of the field is `0` here (`pP = 0`): the instance tests the
free part, the rate, the ray and the constants, not the forced part. -/
theorem capstone_instance {D : ℝ} (hD : 2 < D) (hD6 : D < 6) :
    (∃ ℓinf : ℝ, Tendsto rayℓ atTop (𝓝 ℓinf) ∧
      ∀ τ, 0 ≤ τ → rayℓ τ - ℓinf = ∫ t in Ioi τ, 1 / Real.exp (t + rayℓ t)) ∧
    ∃ c' C' τ₁ phI : ℝ, 0 < c' ∧ 0 ≤ τ₁ ∧ Tendsto (instPh D) atTop (𝓝 phI) ∧ ∀ τ, τ₁ ≤ τ →
      c' * (∫ t in Ioi τ, 1 / Real.exp (t + rayℓ t)) ^ ((D - 2) / (2 * (1 - 0))) ≤ |instPh D τ - phI| ∧
      |instPh D τ - phI| ≤ C' * (∫ t in Ioi τ, 1 / Real.exp (t + rayℓ t)) ^ ((D - 2) / (2 * (1 - 0))) := by
  refine horizon_field_flip (D := D) (h := 1) (x := 0) (τ₀ := 0) (B := 0) (C := 0) (c := 1) (a := 1) (P := 0)
    (Ag := |1 - (D - 2) / 2|) (W := 1) (A₀ := 1)
    (γ := fun _ _ => 0) (pP := fun _ _ => 0) (b := fun _ _ => 1) (g := fun _ _ => 0) (p := fun _ _ => 0)
    (K := fun _ s => Real.exp s) (m := fun _ s => Real.exp ((1 - (D - 2) / 2) * s)) (A := fun _ => 1)
    (Kr := fun τ => Real.exp (τ + rayℓ τ)) (μr := instμ D) (ℓ := rayℓ) (ph := instPh D)
    one_pos hD (by norm_num) (fun _ _ => continuous_const) (fun _ _ => fun _ => rfl)
    (fun _ _ => continuous_const) (fun _ _ _ => by simp) (fun _ _ _ => one_pos)
    (fun _ _ => fun _ => rfl) (fun _ _ s => by simpa using hasDerivAt_const s (1 : ℝ))
    (fun _ _ => by simp [mean]) (fun _ _ s => by simp) (fun _ _ s => by simp) (fun _ _ => by simp)
    (fun _ _ => continuous_const) (fun _ _ => continuous_const)
    (fun _ _ s _ => by simpa using (Real.hasDerivAt_exp s).hasDerivWithinAt) (fun _ _ => by simp)
    one_pos one_pos (fun _ _ s => by simp [Pf, Phi, mean])
    (fun _ _ s _ => by simp) (fun _ _ s hs => by simp) (fun _ _ s hs => by simp)
    (fun _ _ s _ => ?_) ?_ one_pos ?_ (fun _ _ => by simp) (fun _ _ => rfl)
    (fun τ _ => by simp [instμ, mA_zero_data]) (fun τ _ => rayℓ_hasDerivAt τ)
    (fun τ _ => ray_nonneg τ) ⟨0, fun τ _ => rayℓ_nonneg τ⟩ ?_ (instμ_continuous D).continuousOn
    (fun τ _ => instPh_hasDerivAt D τ)
  · have h1 := ((hasDerivAt_id s).const_mul (1 - (D - 2) / 2)).exp
    refine h1.hasDerivWithinAt.congr_deriv ?_
    simp only [id]; ring
  · unfold eps
    rw [div_lt_one (by norm_num)]
    linarith
  · intro τ _
    refine tendsto_const_nhds.congr (fun s => ?_)
    simp only [mA_zero_data, sub_zero, Eg, Eint]
    rw [intervalIntegral.integral_const, smul_eq_mul]
    rw [← Real.exp_sub]
    simp only [sub_zero, mul_comm s]
    simp
  · have := rayℓ_continuous
    exact (by fun_prop : Continuous fun τ => Real.exp (τ + rayℓ τ)).continuousOn

/-- Item 5, for the capstone with the uniform constants `horizon_field_flip_uniform`: the same data, and `B`, `P`, `Ag`, `W` are not given
(they come from item 4: continuity in `(τ, s)`, periodicity in `s` and `τ` with `Θ = 1`). All its hypotheses hold for explicit data, for every `2 < D < 6` (`ε = (D − 4)/2 < 1`; `D = 4` is
`ε = 0`): `γ = pP = g = p = 0`, `b = 1`, `K = e^s`, `c = a = 1`, `C = 0`, `x = 0`, `m = e^{(1 − n/2) s}` (free part `A = 1 ≠ 0`),
the ray `ℓ = ln (1 + e^{−τ})`, `Kr = e^τ + 1`. The conclusion is the capstone's for these data: `ln r − ln r∞ = ∫_τ^∞ 1/Kr` and
`c' y^e ≤ |ph − ph∞| ≤ C' y^e` with `e = (D − 2)/2`. The periodic part of the field is `0` here (`pP = 0`): the instance tests the
free part, the rate, the ray and the constants, not the forced part. -/
theorem capstone_instance_uniform {D : ℝ} (hD : 2 < D) (hD6 : D < 6) :
    (∃ ℓinf : ℝ, Tendsto rayℓ atTop (𝓝 ℓinf) ∧
      ∀ τ, 0 ≤ τ → rayℓ τ - ℓinf = ∫ t in Ioi τ, 1 / Real.exp (t + rayℓ t)) ∧
    ∃ c' C' τ₁ phI : ℝ, 0 < c' ∧ 0 ≤ τ₁ ∧ Tendsto (instPh D) atTop (𝓝 phI) ∧ ∀ τ, τ₁ ≤ τ →
      c' * (∫ t in Ioi τ, 1 / Real.exp (t + rayℓ t)) ^ ((D - 2) / (2 * (1 - 0))) ≤ |instPh D τ - phI| ∧
      |instPh D τ - phI| ≤ C' * (∫ t in Ioi τ, 1 / Real.exp (t + rayℓ t)) ^ ((D - 2) / (2 * (1 - 0))) := by
  refine horizon_field_flip_uniform (D := D) (h := 1) (Θ := 1) (x := 0) (τ₀ := 0) (C := 0) (c := 1) (a := 1) (A₀ := 1)
    (γ := fun _ _ => 0) (pP := fun _ _ => 0) (b := fun _ _ => 1) (g := fun _ _ => 0) (p := fun _ _ => 0)
    (K := fun _ s => Real.exp s) (m := fun _ s => Real.exp ((1 - (D - 2) / 2) * s)) (A := fun _ => 1)
    (Kr := fun τ => Real.exp (τ + rayℓ τ)) (μr := instμ D) (ℓ := rayℓ) (ph := instPh D)
    one_pos one_pos hD (by norm_num) continuous_const (fun _ _ => rfl) (fun _ _ => rfl) continuous_const
    (fun _ _ => Or.inl rfl) (fun _ _ => by simp) continuous_const (fun _ => rfl)
    (fun _ _ _ => one_pos) (fun _ _ => fun _ => rfl) (fun _ _ s => by simpa using hasDerivAt_const s (1 : ℝ))
    (fun _ _ => by simp [mean]) (fun _ _ => continuous_const) (fun _ _ => continuous_const)
    (fun _ _ s _ => by simpa using (Real.hasDerivAt_exp s).hasDerivWithinAt) (fun _ _ => by simp)
    one_pos one_pos
    (fun _ _ s _ => by simp) (fun _ _ s hs => by simp) (fun _ _ s hs => by simp)
    (fun _ _ s _ => ?_) ?_ one_pos ?_ (fun _ _ => by simp) (fun _ _ => rfl)
    (fun τ _ => by simp [instμ, mA_zero_data]) (fun τ _ => rayℓ_hasDerivAt τ)
    (fun τ _ => ray_nonneg τ) ⟨0, fun τ _ => rayℓ_nonneg τ⟩ ?_ (instμ_continuous D).continuousOn
    (fun τ _ => instPh_hasDerivAt D τ)
  · have h1 := ((hasDerivAt_id s).const_mul (1 - (D - 2) / 2)).exp
    refine h1.hasDerivWithinAt.congr_deriv ?_
    simp only [id]; ring
  · unfold eps
    rw [div_lt_one (by norm_num)]
    linarith
  · intro τ _
    refine tendsto_const_nhds.congr (fun s => ?_)
    simp only [mA_zero_data, sub_zero, Eg, Eint]
    rw [intervalIntegral.integral_const, smul_eq_mul]
    rw [← Real.exp_sub]
    simp only [sub_zero, mul_comm s]
    simp
  · have := rayℓ_continuous
    exact (by fun_prop : Continuous fun τ => Real.exp (τ + rayℓ τ)).continuousOn

/-! ### Item 5, second instance: `pP ≠ 0`, so `mP ≠ 0` -/

/-- `pP = cos (π s)/2`, `h = 1`: antiperiodic, `x = mean (2 pP²) = 1/4`. -/
def forcedP (s : ℝ) : ℝ := Real.cos (Real.pi * s) / 2

/-- `b = exp (sin (2π s)/(8π))`: `b' = b (2 pP² − 1/4)`, periodic. -/
def forcedB (s : ℝ) : ℝ := Real.exp (Real.sin (2 * Real.pi * s) / (8 * Real.pi))

/-- The ray of the second instance: `K = e^{3s/4}`, `u = τ + ℓ = (4/3) ln (1 + e^{3τ/4})`. -/
def forcedU (τ : ℝ) : ℝ := Real.log (1 + Real.exp (3 / 4 * τ)) / (3 / 4)

theorem forcedP_continuous : Continuous forcedP := by unfold forcedP; fun_prop

theorem forcedP_anti (s : ℝ) : forcedP (s + 1) = -forcedP s := by
  unfold forcedP
  rw [mul_add, mul_one, Real.cos_add_pi]; ring

theorem forced_mean : mean (2 * 1) (fun s => 2 * forcedP s ^ 2) = 1 / 4 := by
  have h1 : ∀ t, 2 * forcedP t ^ 2 = 1 / 4 + Real.cos (2 * Real.pi * t) / 4 := by
    intro t
    unfold forcedP
    have := Real.cos_sq (Real.pi * t)
    rw [show 2 * Real.pi * t = 2 * (Real.pi * t) by ring]
    nlinarith [this]
  have hc : Continuous fun t : ℝ => Real.cos (2 * Real.pi * t) / 4 := by fun_prop
  unfold mean
  simp only [h1]
  have h2 : Real.sin (2 * Real.pi * (2 * 1)) = 0 := by
    rw [show 2 * Real.pi * (2 * 1) = ((4 : ℕ) : ℝ) * Real.pi by push_cast; ring]; exact Real.sin_nat_mul_pi 4
  have h3 : ∫ x in (0 : ℝ)..2 * 1, Real.cos (2 * Real.pi * x) = 0 := by
    have := intervalIntegral.integral_comp_mul_left (a := 0) (b := 2 * 1) (fun x => Real.cos x)
      (by positivity : 2 * Real.pi ≠ 0)
    rw [this, integral_cos]
    simp only [mul_zero, Real.sin_zero, h2, sub_zero, smul_zero]
  rw [intervalIntegral.integral_add intervalIntegrable_const (hc.intervalIntegrable _ _)]
  simp only [intervalIntegral.integral_const, intervalIntegral.integral_div, h3, smul_eq_mul]
  ring

theorem forcedB_pos (s : ℝ) : 0 < forcedB s := Real.exp_pos _

theorem forcedB_hasDerivAt (s : ℝ) :
    HasDerivAt forcedB (forcedB s * (2 * forcedP s ^ 2 - 1 / 4)) s := by
  have h1 := (((Real.hasDerivAt_sin (2 * Real.pi * s)).comp s ((hasDerivAt_id s).const_mul (2 * Real.pi))).div_const
    (8 * Real.pi)).exp
  refine h1.congr_deriv ?_
  have hpi := Real.pi_pos.ne'
  have hc := Real.cos_two_mul (Real.pi * s)
  rw [show 2 * (Real.pi * s) = 2 * Real.pi * s by ring] at hc
  unfold forcedB forcedP
  simp only [mul_one, Function.comp_apply]
  rw [hc]
  field_simp
  ring

theorem forcedB_periodic : Function.Periodic forcedB (2 * 1) := fun s => by
  unfold forcedB
  rw [show 2 * Real.pi * (s + 2 * 1) = 2 * Real.pi * s + ((2 : ℕ) : ℝ) * (2 * Real.pi) by push_cast; ring,
    Real.sin_add_nat_mul_two_pi]

theorem forcedU_hasDerivAt (τ : ℝ) :
    HasDerivAt forcedU (Real.exp (3 / 4 * τ) / (1 + Real.exp (3 / 4 * τ))) τ := by
  have h1 := ((((hasDerivAt_id τ).const_mul (3 / 4)).exp).const_add 1).log (by positivity)
  have := h1.div_const (3 / 4)
  refine this.congr_deriv ?_
  have := Real.exp_pos (3 / 4 * τ)
  simp only [mul_one, id]
  field_simp

theorem exp_forcedU (τ : ℝ) : Real.exp (3 / 4 * forcedU τ) = 1 + Real.exp (3 / 4 * τ) := by
  unfold forcedU
  rw [show 3 / 4 * (Real.log (1 + Real.exp (3 / 4 * τ)) / (3 / 4)) = Real.log (1 + Real.exp (3 / 4 * τ)) by field_simp,
    Real.exp_log (by positivity)]

/-- The ray's `ℓ = ln r` in the second instance. -/
def forcedℓ (τ : ℝ) : ℝ := forcedU τ - τ

/-- `Kr = K (τ + ℓ) = e^{3 (τ + ℓ)/4} = 1 + e^{3τ/4}`. -/
def forcedKr (τ : ℝ) : ℝ := Real.exp (3 / 4 * (τ + forcedℓ τ))

/-- The free part along the ray, `E (τ + ℓ)` with `E = Ea (D − 2) (1/4)`, `m = mA + E`. -/
def forcedμ (D τ : ℝ) : ℝ := Ea (D - 2) (fun _ => (1 / 4 : ℝ)) (τ + forcedℓ τ)

/-- The field's free part along the ray, `ph(τ) = −∫₀^τ μr/Kr`. -/
def forcedPh (D τ : ℝ) : ℝ := -∫ t in (0 : ℝ)..τ, forcedμ D t / forcedKr t

theorem forcedU_continuous : Continuous forcedU :=
  continuous_iff_continuousAt.2 fun τ => (forcedU_hasDerivAt τ).continuousAt

theorem forcedKr_eq (τ : ℝ) : forcedKr τ = 1 + Real.exp (3 / 4 * τ) := by
  unfold forcedKr forcedℓ
  rw [add_sub_cancel, exp_forcedU]

theorem forcedℓ_nonneg (τ : ℝ) : 0 ≤ forcedℓ τ := by
  unfold forcedℓ forcedU
  have h1 : 3 / 4 * τ ≤ Real.log (1 + Real.exp (3 / 4 * τ)) := by
    rw [Real.le_log_iff_exp_le (by positivity)]; linarith
  rw [sub_nonneg, le_div_iff₀ (by norm_num)]
  linarith

theorem forced_ray_nonneg (τ : ℝ) : 0 ≤ τ + forcedℓ τ := by
  unfold forcedℓ forcedU
  rw [add_sub_cancel]
  exact div_nonneg (Real.log_nonneg (by linarith [Real.exp_pos (3 / 4 * τ)])) (by norm_num)

theorem forcedℓ_hasDerivAt (τ : ℝ) : HasDerivAt forcedℓ (-(1 / forcedKr τ)) τ := by
  have := (forcedU_hasDerivAt τ).sub (hasDerivAt_id τ)
  refine this.congr_deriv ?_
  rw [forcedKr_eq]
  have := Real.exp_pos (3 / 4 * τ)
  field_simp
  ring

theorem forcedKr_continuous : Continuous forcedKr := by
  unfold forcedKr forcedℓ
  have := forcedU_continuous
  fun_prop

theorem Ea_const_continuous (D : ℝ) : Continuous (Ea (D - 2) (fun _ => (1 / 4 : ℝ))) :=
  Ea_continuous continuous_const

theorem forcedμ_continuous (D : ℝ) : Continuous (forcedμ D) := by
  unfold forcedμ forcedℓ
  have := forcedU_continuous
  exact (Ea_const_continuous D).comp (by fun_prop)

theorem forcedPh_hasDerivAt (D τ : ℝ) :
    HasDerivAt (forcedPh D) (-(forcedμ D τ / forcedKr τ)) τ := by
  have hc : Continuous fun t => forcedμ D t / forcedKr t :=
    (forcedμ_continuous D).div forcedKr_continuous (fun t => by rw [forcedKr_eq]; positivity)
  exact ((hc.integral_hasStrictDerivAt 0 τ).hasDerivAt).neg

/-- In the second instance the forced part is not zero: `mA ≠ 0` for `n ≠ 0`, since `pP 0 = 1/2 ≠ 0`. -/
theorem forced_mP_ne_zero {n : ℝ} (hn : n ≠ 0) : ∃ s, mA 1 n (fun _ => (1 / 4 : ℝ)) forcedP s ≠ 0 := by
  by_contra hcon
  push Not at hcon
  have h1 := mA_hasDerivAt (h := 1) (n := n) (g := fun _ => (1 / 4 : ℝ)) (p := forcedP) continuous_const
    forcedP_continuous 0
  have h2 : mA 1 n (fun _ => (1 / 4 : ℝ)) forcedP = fun _ => 0 := funext hcon
  rw [h2] at h1
  have h3 := h1.unique (hasDerivAt_const 0 (0 : ℝ))
  simp only [mul_zero, zero_sub, neg_eq_zero] at h3
  have : forcedP 0 = 1 / 2 := by simp [forcedP]
  rw [this] at h3
  have h4 : n / 2 * (1 / 2) = 0 := by linarith
  apply hn; linarith

/-- Item 5, an instance with `pP ≠ 0`, for every `2 < D < 5` (`x = 1/4`, `ε = ((D − 2)/2 − 3/4)/(3/4) < 1`; `D = 4 − 2x = 7/2`
is `ε = 0`). `h = 1`, `pP = cos (π s)/2`, `γ = g = 1/4` (a constant: `b' = b (2 pP² − γ)` with `b = exp (sin (2π s)/(8π))`),
`p = pP`, `K = e^{3s/4}`, `m = mA + E` (`mA` the antiperiodic solution of item 1, `forced_mP_ne_zero`: `≠ 0`), `A = 1`, the ray
`τ + ℓ = (4/3) ln (1 + e^{3τ/4})`, `Kr = 1 + e^{3τ/4}`. All hypotheses of `horizon_field_flip_uniform` hold. -/
theorem capstone_instance_forced {D : ℝ} (hD : 2 < D) (hD5 : D < 5) :
    (∃ ℓinf : ℝ, Tendsto forcedℓ atTop (𝓝 ℓinf) ∧
      ∀ τ, 0 ≤ τ → forcedℓ τ - ℓinf = ∫ t in Ioi τ, 1 / forcedKr t) ∧
    ∃ c' C' τ₁ phI : ℝ, 0 < c' ∧ 0 ≤ τ₁ ∧ Tendsto (forcedPh D) atTop (𝓝 phI) ∧ ∀ τ, τ₁ ≤ τ →
      c' * (∫ t in Ioi τ, 1 / forcedKr t) ^ ((D - 2) / (2 * (1 - 1 / 4))) ≤ |forcedPh D τ - phI| ∧
      |forcedPh D τ - phI| ≤ C' * (∫ t in Ioi τ, 1 / forcedKr t) ^ ((D - 2) / (2 * (1 - 1 / 4))) := by
  have hm' : ∀ s, HasDerivAt (fun s => mA 1 (D - 2) (fun _ => (1 / 4 : ℝ)) forcedP s + Ea (D - 2) (fun _ => (1 / 4 : ℝ)) s)
      ((1 - 1 / 4 - (D - 2) / 2) * (mA 1 (D - 2) (fun _ => (1 / 4 : ℝ)) forcedP s + Ea (D - 2) (fun _ => (1 / 4 : ℝ)) s)
        - (D - 2) / 2 * forcedP s) s := by
    intro s
    have := (mA_hasDerivAt (h := 1) (n := D - 2) (g := fun _ => (1 / 4 : ℝ)) (p := forcedP) continuous_const
      forcedP_continuous s).add (Ea_hasDerivAt (n := D - 2) (g := fun _ => (1 / 4 : ℝ)) continuous_const s)
    refine this.congr_deriv ?_
    ring
  refine horizon_field_flip_uniform (D := D) (h := 1) (Θ := 1) (x := 1 / 4) (τ₀ := 0) (C := 0) (c := 1) (a := 3 / 4)
    (A₀ := 1) (γ := fun _ _ => 1 / 4) (pP := fun _ s => forcedP s) (b := fun _ s => forcedB s)
    (g := fun _ _ => 1 / 4) (p := fun _ s => forcedP s) (K := fun _ s => Real.exp (3 / 4 * s))
    (m := fun _ s => mA 1 (D - 2) (fun _ => (1 / 4 : ℝ)) forcedP s + Ea (D - 2) (fun _ => (1 / 4 : ℝ)) s)
    (A := fun _ => 1) (Kr := forcedKr) (μr := forcedμ D) (ℓ := forcedℓ) (ph := forcedPh D)
    one_pos one_pos hD (by norm_num) continuous_const (fun _ _ => rfl) (fun _ _ => rfl)
    (forcedP_continuous.comp continuous_snd) (fun _ _ => Or.inl rfl) (fun _ s => forcedP_anti s)
    continuous_const (fun _ => rfl) (fun _ _ s => forcedB_pos s) (fun _ _ => forcedB_periodic)
    (fun _ _ s => forcedB_hasDerivAt s) (fun _ _ => forced_mean.symm) (fun _ _ => continuous_const)
    (fun _ _ => forcedP_continuous) (fun _ _ s _ => ?_) (fun _ _ => by simp) (by norm_num) (by norm_num)
    (fun _ _ s _ => by simp) (fun _ _ s _ => by simp) (fun _ _ s _ => by simp)
    (fun _ _ s _ => (hm' s).hasDerivWithinAt) ?_ one_pos ?_ (fun _ _ => by simp)
    (fun τ _ => rfl) (fun τ _ => by simp [forcedμ]) (fun τ _ => forcedℓ_hasDerivAt τ)
    (fun τ _ => forced_ray_nonneg τ) ⟨0, fun τ _ => forcedℓ_nonneg τ⟩ forcedKr_continuous.continuousOn
    (forcedμ_continuous D).continuousOn (fun τ _ => forcedPh_hasDerivAt D τ)
  · have := (((hasDerivAt_id s).const_mul (3 / 4)).exp).hasDerivWithinAt (s := Set.Ici 0)
    refine this.congr_deriv ?_
    simp only [id]; ring
  · unfold eps
    rw [div_lt_one (by norm_num)]
    linarith
  · intro τ _
    refine tendsto_const_nhds.congr (fun s => ?_)
    simp only [add_sub_cancel_left, Eg, Eint, Ea, Aint]
    rw [div_self (Real.exp_pos _).ne']

end

end DSS.HorizonFieldFlip
