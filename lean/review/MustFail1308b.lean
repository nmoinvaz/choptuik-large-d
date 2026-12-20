import DSS.EEGMap

/-!
#1308: 26 mutated statements under the proof scripts of the true ones in `DSS/EEGMap.lean`.
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1308b.lean     -- exit 1, with 26 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` breaks `DSS.EEGMap.x`. Made by the scratch script `mkmustfail1308b.py`, which copies
each true theorem and changes one thing in its statement.
-/

namespace DSS.EEGMap

noncomputable section

variable {y σ u c : ℝ → ℝ → ℝ} {τ x yx yt σx σt ux cx : ℝ}

theorem wrong_sqrt2_sq : Real.sqrt 2 ^ 2 = 3 := Real.sq_sqrt (by norm_num)

theorem wrong_sqrt2_ne : Real.sqrt 2 ≠ 1 := by positivity

theorem wrong_core_3a (x n y σ u ux : ℝ) (hx : x ≠ 0) (hn : n + 1 ≠ 0) :
    eeg3a x (epsE n) (u / x ^ 2) ((ux * x - 2 * u) / x ^ 3) (y / (Real.sqrt 2 * x)) (σ / (Real.sqrt 2 * x ^ 2))
      = E2r x n u ux y σ / x := by
  have hs := sqrt2_ne
  simp only [eeg3a, E2r, epsE, one_div_one_div, div_pow, mul_pow, sqrt2_sq]
  field_simp
  ring

theorem wrong_core_3b (x c cx u : ℝ) (hx : x ≠ 0) (hc : c ≠ 0) :
    eeg3b x (cx / c) (u / x ^ 2) = E1r x c cx u / (x * c) := by
  simp only [eeg3b, E1r]
  field_simp

theorem wrong_core_3c (x n c u y yx yt σ σx : ℝ) (hx : x ≠ 0) :
    eeg3c x (epsE n) c (u / x ^ 2) (y / (Real.sqrt 2 * x)) (σ / (Real.sqrt 2 * x ^ 2))
        (yt / (Real.sqrt 2 * x)) ((yx * x - y) / (Real.sqrt 2 * x ^ 2)) ((σx * x - 2 * σ) / (Real.sqrt 2 * x ^ 3))
      = Ar x n c u y yx yt σ σx / (Real.sqrt 2 * x) := by
  have hs := sqrt2_ne
  simp only [eeg3c, Ar, epsE, one_div_one_div]
  field_simp
  ring

theorem wrong_core_3d (x c u y yx σ σx σt : ℝ) (hx : x ≠ 0) :
    eeg3d x c (u / x ^ 2) (y / (Real.sqrt 2 * x)) (σ / (Real.sqrt 2 * x ^ 2)) (σt / (Real.sqrt 2 * x ^ 2))
        ((σx * x - 2 * σ) / (Real.sqrt 2 * x ^ 3)) ((yx * x - y) / (Real.sqrt 2 * x ^ 2))
      = Br x c u y yx σ σx σt / (Real.sqrt 2 * x ^ 2) := by
  have hs := sqrt2_ne
  simp only [eeg3d, Br]
  field_simp
  ring

theorem wrong_core_AB (x n c u y yx yt σ σx σt : ℝ) (hn : n ≠ 1) :
    E3r x n c ((σ + y) / 2) ((σx + yx) / 2) ((σt + yt) / 2) ((σ - y) / 2) (1 + u / (n - 1))
      - E4r x n c ((σ - y) / 2) ((σx - yx) / 2) ((σt - yt) / 2) ((σ + y) / 2) (1 + u / (n - 1))
      = Br x c u y yx σ σx σt := by
  have h : n - 1 ≠ 0 := sub_ne_zero.mpr hn
  simp only [E3r, E4r, Ar]
  field_simp
  ring

theorem wrong_core_BB (x n c u y yx yt σ σx σt : ℝ) (hn : n ≠ 1) :
    E3r x n c ((σ + y) / 2) ((σx + yx) / 2) ((σt + yt) / 2) ((σ - y) / 2) (1 + u / (n - 1))
      + E4r x n c ((σ - y) / 2) ((σx - yx) / 2) ((σt - yt) / 2) ((σ + y) / 2) (1 + u / (n - 1))
      = Ar x n c u y yx yt σ σx := by
  have h : n - 1 ≠ 0 := sub_ne_zero.mpr hn
  simp only [E3r, E4r, Br]
  field_simp
  ring

theorem wrong_core_b (x n u ux y σ : ℝ) (hn : n ≠ 1) :
    (n - 1) * Ebr x n (1 + u / (n - 1)) (ux / (n - 1)) ((σ + y) / 2) ((σ - y) / 2) = E2r x n u ux σ σ := by
  have h : n - 1 ≠ 0 := sub_ne_zero.mpr hn
  simp only [Ebr, E2r]
  field_simp
  ring

theorem wrong_hasDerivAt_PiF_x (hyx : HasDerivAt (fun x' => y τ x') yx x) (hx : x ≠ 0) :
    HasDerivAt (fun x' => PiF y τ x') ((yx * x + y τ x) / (Real.sqrt 2 * x ^ 2)) x := by
  have hs := sqrt2_ne
  have h := hyx.div ((hasDerivAt_id' x).const_mul (Real.sqrt 2)) (mul_ne_zero hs hx)
  exact h.congr_deriv (by field_simp)

theorem wrong_hasDerivAt_PiF_t (hyt : HasDerivAt (fun τ' => y τ' x) yt τ) :
    HasDerivAt (fun τ' => PiF y τ' x) (yt / x) τ :=
  hyt.div_const (Real.sqrt 2 * x)

theorem wrong_hasDerivAt_PsiF_x (hσx : HasDerivAt (fun x' => σ τ x') σx x) (hx : x ≠ 0) :
    HasDerivAt (fun x' => PsiF σ τ x') ((σx * x - σ τ x) / (Real.sqrt 2 * x ^ 3)) x := by
  have hs := sqrt2_ne
  have h := hσx.div ((hasDerivAt_pow 2 x).const_mul (Real.sqrt 2)) (mul_ne_zero hs (pow_ne_zero 2 hx))
  exact h.congr_deriv (by norm_num; field_simp)

theorem wrong_hasDerivAt_PsiF_t (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) :
    HasDerivAt (fun τ' => PsiF σ τ' x) (σt / (Real.sqrt 2 * x)) τ :=
  hσt.div_const (Real.sqrt 2 * x ^ 2)

theorem wrong_hasDerivAt_OmF_x (hux : HasDerivAt (fun x' => u τ x') ux x) (hx : x ≠ 0) :
    HasDerivAt (fun x' => OmF u τ x') ((ux * x - 2 * u τ x) / x ^ 2) x := by
  have h := hux.div (hasDerivAt_pow 2 x) (pow_ne_zero 2 hx)
  exact h.congr_deriv (by norm_num; field_simp)

theorem wrong_hasDerivAt_pF_x (hyx : HasDerivAt (fun x' => y τ x') yx x) (hσx : HasDerivAt (fun x' => σ τ x') σx x) :
    HasDerivAt (fun x' => pF y σ τ x') ((σx - yx) / 2) x := (hσx.add hyx).div_const 2

theorem wrong_hasDerivAt_pF_t (hyt : HasDerivAt (fun τ' => y τ' x) yt τ) (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) :
    HasDerivAt (fun τ' => pF y σ τ' x) ((σt - yt) / 2) τ := (hσt.add hyt).div_const 2

theorem wrong_hasDerivAt_mF_x (hyx : HasDerivAt (fun x' => y τ x') yx x) (hσx : HasDerivAt (fun x' => σ τ x') σx x) :
    HasDerivAt (fun x' => mF y σ τ x') ((σx + yx) / 2) x := (hσx.sub hyx).div_const 2

theorem wrong_hasDerivAt_mF_t (hyt : HasDerivAt (fun τ' => y τ' x) yt τ) (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) :
    HasDerivAt (fun τ' => mF y σ τ' x) ((σt + yt) / 2) τ := (hσt.sub hyt).div_const 2

theorem wrong_hasDerivAt_bF_x (n : ℝ) (hux : HasDerivAt (fun x' => u τ x') ux x) :
    HasDerivAt (fun x' => bF u n τ x') (ux / n) x := (hux.div_const (n - 1)).const_add 1

theorem wrong_map_3a (n : ℝ) (hux : HasDerivAt (fun x' => u τ x') ux x) (hx : x ≠ 0) (hn : n + 1 ≠ 0) :
    eeg3a x (epsE n) (OmF u τ x) (deriv (fun x' => OmF u τ x') x) (PiF y τ x) (PsiF σ τ x)
      = E2r x n (u τ x) ux (y τ x) (σ τ x) / x ^ 3 := by
  rw [(hasDerivAt_OmF_x hux hx).deriv]
  exact core_3a x n (y τ x) (σ τ x) (u τ x) ux hx hn

theorem wrong_map_3b (hcx : HasDerivAt (fun x' => c τ x') cx x) (hx : x ≠ 0) (hc : c τ x ≠ 0) :
    eeg3b x (deriv (fun x' => Real.log (c τ x')) x) (OmF u τ x)
      = E1r x (c τ x) cx (u τ x) / (x * c τ x) := by
  rw [(hcx.log hc).deriv]
  exact core_3b x (c τ x) cx (u τ x) hx hc

theorem wrong_map_3c (n : ℝ) (hyx : HasDerivAt (fun x' => y τ x') yx x) (hyt : HasDerivAt (fun τ' => y τ' x) yt τ)
    (hσx : HasDerivAt (fun x' => σ τ x') σx x) (hx : x ≠ 0) :
    eeg3c x (epsE n) (c τ x) (OmF u τ x) (PiF y τ x) (PsiF σ τ x) (deriv (fun τ' => PiF y τ' x) τ)
        (deriv (fun x' => PiF y τ x') x) (deriv (fun x' => PsiF σ τ x') x)
      = Ar x n (c τ x) (u τ x) (y τ x) yx yt (σ τ x) σx / (Real.sqrt 2 * x ^ 3) := by
  rw [(hasDerivAt_PiF_t hyt).deriv, (hasDerivAt_PiF_x hyx hx).deriv, (hasDerivAt_PsiF_x hσx hx).deriv]
  exact core_3c x n (c τ x) (u τ x) (y τ x) yx yt (σ τ x) σx hx

theorem wrong_map_3d (hyx : HasDerivAt (fun x' => y τ x') yx x) (hσx : HasDerivAt (fun x' => σ τ x') σx x)
    (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) (hx : x ≠ 0) :
    eeg3d x (c τ x) (OmF u τ x) (PiF y τ x) (PsiF σ τ x) (deriv (fun τ' => PsiF σ τ' x) τ)
        (deriv (fun x' => PsiF σ τ x') x) (deriv (fun x' => PiF y τ x') x)
      = Br x (c τ x) (u τ x) (y τ x) yx (σ τ x) σx σt / (Real.sqrt 2 * x ^ 2) := by
  rw [(hasDerivAt_PsiF_t hσt).deriv, (hasDerivAt_PsiF_x hσx hx).deriv, (hasDerivAt_PiF_x hyx hx).deriv]
  exact core_3d x (c τ x) (u τ x) (y τ x) yx (σ τ x) σx σt hx

theorem wrong_map_AB (n : ℝ) (hyx : HasDerivAt (fun x' => y τ x') yx x) (hyt : HasDerivAt (fun τ' => y τ' x) yt τ)
    (hσx : HasDerivAt (fun x' => σ τ x') σx x) (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) (hn : n ≠ 1) :
    E3r x n (c τ x) (pF y σ τ x) (deriv (fun x' => pF y σ τ x') x) (deriv (fun τ' => pF y σ τ' x) τ)
        (mF y σ τ x) (bF u n τ x)
      - E4r x n (c τ x) (mF y σ τ x) (deriv (fun x' => mF y σ τ x') x) (deriv (fun τ' => mF y σ τ' x) τ)
        (pF y σ τ x) (bF u n τ x)
      = Br x (c τ x) (u τ x) (y τ x) yx (σ τ x) σx σt := by
  rw [(hasDerivAt_pF_x hyx hσx).deriv, (hasDerivAt_pF_t hyt hσt).deriv, (hasDerivAt_mF_x hyx hσx).deriv,
    (hasDerivAt_mF_t hyt hσt).deriv]
  exact core_AB x n (c τ x) (u τ x) (y τ x) yx yt (σ τ x) σx σt hn

theorem wrong_map_BB (n : ℝ) (hyx : HasDerivAt (fun x' => y τ x') yx x) (hyt : HasDerivAt (fun τ' => y τ' x) yt τ)
    (hσx : HasDerivAt (fun x' => σ τ x') σx x) (hσt : HasDerivAt (fun τ' => σ τ' x) σt τ) (hn : n ≠ 1) :
    E3r x n (c τ x) (pF y σ τ x) (deriv (fun x' => pF y σ τ x') x) (deriv (fun τ' => pF y σ τ' x) τ)
        (mF y σ τ x) (bF u n τ x)
      + E4r x n (c τ x) (mF y σ τ x) (deriv (fun x' => mF y σ τ x') x) (deriv (fun τ' => mF y σ τ' x) τ)
        (pF y σ τ x) (bF u n τ x)
      = Ar x n (c τ x) (u τ x) (y τ x) yx yt (σ τ x) σx := by
  rw [(hasDerivAt_pF_x hyx hσx).deriv, (hasDerivAt_pF_t hyt hσt).deriv, (hasDerivAt_mF_x hyx hσx).deriv,
    (hasDerivAt_mF_t hyt hσt).deriv]
  exact core_BB x n (c τ x) (u τ x) (y τ x) yx yt (σ τ x) σx σt hn

theorem wrong_map_b (n : ℝ)
    (hux : HasDerivAt (fun x' => u τ x') ux x) (hn : n ≠ 1) :
    (n - 1) * Ebr x n (bF u n τ x) (deriv (fun x' => bF u n τ x') x) (pF y σ τ x) (mF y σ τ x)
      = E2r x n (u τ x) ux (σ τ x) (σ τ x) := by
  rw [(hasDerivAt_bF_x n hux).deriv]
  exact core_b x n (u τ x) ux (y τ x) (σ τ x) hn


end

end DSS.EEGMap
