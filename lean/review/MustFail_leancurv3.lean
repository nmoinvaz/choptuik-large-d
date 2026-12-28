import DSS.NKMajorantFix
import DSS.NKMajorantGrow

/-!
#1329 (leancurv3, proof/FORMAL.md rows 123 to 130): for every theorem of `DSS/NKMajorantFix.lean`, `DSS/NKMajorantGrow.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leancurv3.lean     -- exit 1, with 0 errors

Made by `review/make_mustfail_leancurv3.py` from the sources.
-/

-- NKMajorantFix
set_option linter.unusedSectionVars false
namespace DSS.NKMajorantFix
open Finset DSS.NKMajorant
open scoped ENNReal
section Main
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
theorem wrong_re_summable {e : Sq} {t : ℝ} (ht : 0 < t) (he : wE (ENNReal.ofReal t) e ≠ ⊤) : ¬ ((∀ k, e k ≠ ⊤) ∧ Summable (fun k => re e k * t ^ k) ∧ ∑' k, re e k * t ^ k = (wE (ENNReal.ofReal t) e).toReal) := by
  have hpos : ∀ k, ENNReal.ofReal t ^ k ≠ 0 := fun k => pow_ne_zero _ (by simpa using ht)
  have hle : ∀ k, e k * ENNReal.ofReal t ^ k ≤ wE (ENNReal.ofReal t) e := fun k => ENNReal.le_tsum (f := fun k => e k * ENNReal.ofReal t ^ k) k
  have hfin : ∀ k, e k ≠ ⊤ := fun k hk => by
    have := hle k
    rw [hk, ENNReal.top_mul (hpos k)] at this
    exact he (top_le_iff.1 this)
  have hf : ∀ k, e k * ENNReal.ofReal t ^ k ≠ ⊤ := fun k => ne_top_of_le_ne_top he (hle k)
  have hre : ∀ k, (e k * ENNReal.ofReal t ^ k).toReal = re e k * t ^ k := fun k => by
    simp [re, ENNReal.toReal_mul, ENNReal.toReal_pow, ENNReal.toReal_ofReal ht.le]
  refine ⟨hfin, ?_, ?_⟩
  · have := ENNReal.summable_toReal (f := fun k => e k * ENNReal.ofReal t ^ k) he
    simpa only [hre] using this
  · have := ENNReal.tsum_toReal_eq hf
    simp only [hre] at this
    exact this.symm
theorem wrong_norm_le_of_hasMaj {g : V → A} {t : ℝ} {s : ℕ → ℝ} (hg : HasMaj g 0 t s) (hs : Summable (fun k => s k * t ^ k)) {h : V} (hh : ‖h‖ < t) : ¬ (‖g h‖ ≤ ∑' k, s k * t ^ k) := by
  obtain ⟨p, hp, hpf⟩ := hg
  have h1 := hpf h hh
  rw [zero_add] at h1
  have ht0 : 0 ≤ t := (norm_nonneg h).trans hh.le
  refine h1.norm_le_of_bounded hs.hasSum fun k => ?_
  have := norm_diag_le (p k) h
  refine this.trans ?_
  have hsk : 0 ≤ ‖p k‖ := norm_nonneg _
  calc ‖p k‖ * ‖h‖ ^ k ≤ s k * t ^ k := mul_le_mul (hp k) (pow_le_pow_left₀ (norm_nonneg h) hh.le k) (pow_nonneg (norm_nonneg h) k) ((norm_nonneg _).trans (hp k))
theorem wrong_fixed_point_majorant {F : V → A → A} {φ : ℕ × ℕ → ℝ≥0∞} {t D : ℝ} (ht : 0 < t) (hD : 0 ≤ D) (hF : FMaj F φ t)
    (hstep : ∑' ij : ℕ × ℕ, φ ij * (ENNReal.ofReal t ^ ij.1 * ENNReal.ofReal D ^ ij.2) ≤ ENNReal.ofReal D)
    {d : V → A}
    (hcon : ∀ h : V, ‖h‖ < t → ∃ (ε : ℝ) (q : NNReal), q < 1 ∧ Set.MapsTo (F h) (Metric.closedBall 0 ε) (Metric.closedBall 0 ε) ∧
      LipschitzOnWith q (F h) (Metric.closedBall 0 ε) ∧ ‖d h‖ ≤ ε)
    (hfix : ∀ h : V, ‖h‖ < t → d h = F h (d h)) : ¬ (HasMaj d 0 t (re (supS (iterE φ))) ∧ Summable (fun k => re (supS (iterE φ)) k * t ^ k) ∧ ∑' k, re (supS (iterE φ)) k * t ^ k ≤ D) := by
  have ht' : (0 : ℝ≥0∞) < ENNReal.ofReal t := ENNReal.ofReal_pos.2 ht
  have hbound : ∀ n, wE (ENNReal.ofReal t) (iterE φ n) ≤ ENNReal.ofReal D := by
    intro n
    induction n with
    | zero => simp [iterE, wE_zero]
    | succ n ih =>
      rw [iterE, wE_TE]
      exact le_trans (ENNReal.tsum_le_tsum fun ij => mul_le_mul' le_rfl (mul_le_mul' le_rfl (pow_le_pow_left' ih _))) hstep
  have hfinN : ∀ n, wE (ENNReal.ofReal t) (iterE φ n) ≠ ⊤ := fun n => ne_top_of_le_ne_top ENNReal.ofReal_ne_top (hbound n)
  have hsupB : wE (ENNReal.ofReal t) (supS (iterE φ)) ≤ ENNReal.ofReal D := wE_supS_le _ _ (iterE_mono φ) hbound
  have hsupF : wE (ENNReal.ofReal t) (supS (iterE φ)) ≠ ⊤ := ne_top_of_le_ne_top ENNReal.ofReal_ne_top hsupB
  obtain ⟨hsupfin, hsupsum, hsuptsum⟩ := re_summable ht hsupF
  have hDt : (ENNReal.ofReal D).toReal = D := ENNReal.toReal_ofReal hD
  have hsupD : ∑' k, re (supS (iterE φ)) k * t ^ k ≤ D := by
    rw [hsuptsum, ← hDt]; exact ENNReal.toReal_mono ENNReal.ofReal_ne_top hsupB
  refine ⟨?_, hsupsum, hsupD⟩
  -- the real parts of the iterates
  obtain ⟨eR, heR⟩ : ∃ eR : ℕ → ℕ → ℝ, ∀ m, eR m = re (iterE φ m) := ⟨fun m => re (iterE φ m), fun m => rfl⟩
  have hfin : ∀ m k, iterE φ m k ≠ ⊤ := fun m k => (re_summable ht (hfinN m)).1 k
  have hmono : ∀ m k, eR m k ≤ eR (m + 1) k := fun m k => by
    rw [heR, heR]; exact ENNReal.toReal_mono (hfin (m + 1) k) (iterE_mono φ (Nat.le_succ m) k)
  have hsup : ∀ m k, eR m k ≤ re (supS (iterE φ)) k := fun m k => by
    rw [heR]; exact ENNReal.toReal_mono (hsupfin k) (le_iSup (fun n => iterE φ n k) m)
  have he0 : ∀ k, eR 0 k = 0 := fun k => by simp [heR, re, iterE]
  obtain ⟨δ, hδ⟩ : ∃ δ : ℕ → ℕ → ℝ, ∀ m k, δ m k = eR (m + 1) k - eR m k := ⟨fun m k => eR (m + 1) k - eR m k, fun m k => rfl⟩
  have hδnn : ∀ m k, 0 ≤ δ m k := fun m k => by rw [hδ]; exact sub_nonneg.2 (hmono m k)
  have hδsum : ∀ n k, ∑ i ∈ range n, δ i k = eR n k := fun n k => by
    simp only [hδ]
    rw [Finset.sum_range_sub (fun i => eR i k), he0, sub_zero]
  -- the majorants of the iterates and of their differences
  have hP : ∀ m, HasMaj (dIt F m) 0 t (re (iterE φ m)) ∧ HasMaj (fun h => dIt F (m + 1) h - dIt F m h) 0 t (δ m) := by
    intro m
    induction m with
    | zero =>
      have h0 : HasMaj (dIt F 0) 0 t (re (iterE φ 0)) := by
        refine hasMaj_mono (hasMaj_const (0 : A) 0 t) fun k => ?_
        have := he0 k
        rw [heR] at this
        simp only [norm_zero, ite_self]
        exact this.ge
      refine ⟨h0, ?_⟩
      have := hF.val (dIt F 0) (iterE φ 0) (hfinN 0) h0
      have e2 : (fun h => dIt F (0 + 1) h - dIt F 0 h) = fun h => F h (dIt F 0 h) := by
        funext h; simp [dIt]
      have h1 : HasMaj (fun h => dIt F (0 + 1) h - dIt F 0 h) 0 t (re (iterE φ 1)) := by
        have e1 : iterE φ 1 = TE φ (iterE φ 0) := rfl
        rw [e1, e2]
        exact this
      refine hasMaj_mono h1 fun k => ?_
      rw [hδ, heR, heR]
      have := he0 k
      rw [heR] at this
      rw [this, sub_zero]
    | succ m ih =>
      obtain ⟨h1, h2⟩ := ih
      have hnext : HasMaj (dIt F (m + 1)) 0 t (re (iterE φ (m + 1))) := hF.val (dIt F m) (iterE φ m) (hfinN m) h1
      refine ⟨hnext, ?_⟩
      have := hF.diff (dIt F (m + 1)) (dIt F m) (iterE φ (m + 1)) (iterE φ m) (iterE_mono φ (Nat.le_succ m)) (hfinN (m + 1)) hnext h1
        (hasMaj_mono h2 fun k => by rw [hδ, heR, heR])
      refine hasMaj_mono this fun k => ?_
      rw [hδ, heR, heR]
      exact le_rfl
  have hsumδk : ∀ k, Summable (fun m => δ m k) := fun k =>
    summable_of_sum_range_le (fun m => hδnn m k) (c := re (supS (iterE φ)) k) (fun n => by rw [hδsum]; exact hsup n k)
  have htsumδ : ∀ k, ∑' m, δ m k ≤ re (supS (iterE φ)) k := fun k =>
    Real.tsum_le_of_sum_range_le (fun m => hδnn m k) (fun n => by rw [hδsum]; exact hsup n k)
  have hsum2 : Summable (fun mk : ℕ × ℕ => δ mk.1 mk.2 * t ^ mk.2) := by
    have hswap : Summable (fun km : ℕ × ℕ => δ km.2 km.1 * t ^ km.1) := by
      have hnn2 : 0 ≤ (fun km : ℕ × ℕ => δ km.2 km.1 * t ^ km.1) := fun km => mul_nonneg (hδnn _ _) (pow_nonneg ht.le _)
      have h1' : ∀ k : ℕ, Summable (fun m : ℕ => δ m k * t ^ k) := fun k => (hsumδk k).mul_right (t ^ k)
      have h2' : Summable (fun k : ℕ => ∑' m : ℕ, δ m k * t ^ k) := by
        refine Summable.of_nonneg_of_le (fun k => tsum_nonneg fun m => mul_nonneg (hδnn _ _) (pow_nonneg ht.le _)) (fun k => ?_) hsupsum
        rw [tsum_mul_right]
        exact mul_le_mul_of_nonneg_right (htsumδ k) (pow_nonneg ht.le _)
      exact (summable_prod_of_nonneg hnn2).2 ⟨h1', h2'⟩
    exact (Equiv.prodComm ℕ ℕ).summable_iff.1 hswap
  have hrowsum : ∀ m, Summable (fun k => δ m k * t ^ k) := fun m => hsum2.prod_factor m
  have hrows : Summable (fun m => ∑' k, δ m k * t ^ k) := hsum2.prod
  -- pointwise: the sum of the differences is `d h`
  have hlim : ∀ h : V, ‖h‖ < t → ∑' m, (dIt F (m + 1) h - dIt F m h) = d h ∧ Summable (fun m => dIt F (m + 1) h - dIt F m h) := by
    intro h hh
    have hbd : ∀ m, ‖dIt F (m + 1) h - dIt F m h‖ ≤ ∑' k, δ m k * t ^ k := fun m => norm_le_of_hasMaj (hP m).2 (hrowsum m) hh
    have hsm : Summable (fun m => dIt F (m + 1) h - dIt F m h) := Summable.of_norm_bounded hrows hbd
    refine ⟨?_, hsm⟩
    have h1 : Filter.Tendsto (fun M => ∑ i ∈ range M, (dIt F (i + 1) h - dIt F i h)) Filter.atTop (nhds (∑' m, (dIt F (m + 1) h - dIt F m h))) :=
      hsm.hasSum.tendsto_sum_nat
    have h2 : (fun M => ∑ i ∈ range M, (dIt F (i + 1) h - dIt F i h)) = fun M => dIt F M h := by
      funext M
      rw [Finset.sum_range_sub (fun i => dIt F i h)]
      simp [dIt]
    rw [h2] at h1
    obtain ⟨ε, q, hq, hmap, hlip, hdε⟩ := hcon h hh
    have hmem : ∀ M, dIt F M h ∈ Metric.closedBall (0 : A) ε := by
      intro M
      induction M with
      | zero => simp only [dIt]; exact Metric.mem_closedBall_self ((norm_nonneg _).trans hdε)
      | succ M ih => exact hmap ih
    have hc : ∀ M, ‖dIt F M h - d h‖ ≤ (q : ℝ) ^ M * ‖d h‖ := by
      intro M
      induction M with
      | zero => simp [dIt]
      | succ M ih =>
        have hm1 := hmem M
        have hm2 : d h ∈ Metric.closedBall (0 : A) ε := by
          rw [mem_closedBall_zero_iff]; exact hdε
        have := hlip.dist_le_mul _ hm1 _ hm2
        rw [dist_eq_norm, dist_eq_norm] at this
        rw [← hfix h hh] at this
        calc ‖dIt F (M + 1) h - d h‖ ≤ q * ‖dIt F M h - d h‖ := this
          _ ≤ q * ((q : ℝ) ^ M * ‖d h‖) := mul_le_mul_of_nonneg_left ih q.coe_nonneg
          _ = (q : ℝ) ^ (M + 1) * ‖d h‖ := by ring
    have h3 : Filter.Tendsto (fun M => dIt F M h) Filter.atTop (nhds (d h)) := by
      rw [tendsto_iff_norm_sub_tendsto_zero]
      refine squeeze_zero (fun _ => norm_nonneg _) hc ?_
      have := (tendsto_pow_atTop_nhds_zero_of_lt_one q.coe_nonneg (by exact_mod_cast hq : (q : ℝ) < 1)).mul_const ‖d h‖
      simpa using this
    exact tendsto_nhds_unique h1 h3
  have hT := hasMaj_tsum ht (f := fun m h => dIt F (m + 1) h - dIt F m h) (x₀ := (0 : V)) (s := δ) (fun m => (hP m).2) hsum2
  obtain ⟨p, hp, hpf⟩ := hT
  refine hasMaj_mono (s := fun k => ∑' m, δ m k) ⟨p, hp, fun h hh => ?_⟩ fun k => htsumδ k
  have := hpf h hh
  rw [zero_add] at this ⊢
  have e := (hlim h hh).1
  simp only at this
  rwa [e] at this
end Main
end DSS.NKMajorantFix

-- NKMajorantGrow
set_option linter.unusedSectionVars false
namespace DSS.NKMajorantGrow
open DSS.NKMajorant PowerSeries
open scoped ENNReal NNReal
section Ev
variable {R : Type*} [CommSemiring R]
end Ev
theorem wrong_ev2_eq (t d : ℝ≥0∞) (φ : Ser) : ¬ (ev2 t d φ = ∑' ij : ℕ × ℕ, coeff ij.2 (coeff ij.1 φ) * (t ^ ij.1 * d ^ ij.2)) := by
  show ∑' i, (∑' j, coeff j (coeff i φ) * d ^ j) * t ^ i = _
  rw [ENNReal.tsum_prod (f := fun i j => coeff j (coeff i φ) * (t ^ i * d ^ j))]
  refine tsum_congr fun i => ?_
  rw [← ENNReal.tsum_mul_right]
  refine tsum_congr fun j => ?_
  ring
theorem wrong_ev2_cs (t d : ℝ≥0∞) (a : ℝ≥0) : ¬ (ev2 t d (cs a) = a) := by
  show ∑' i, (∑' j, coeff j (coeff i (cs a)) * d ^ j) * t ^ i = _
  rw [tsum_eq_single 0 (fun i hi => by simp [cs, coeff_C, hi])]
  rw [tsum_eq_single 0 (fun j hj => by simp [cs, coeff_C, hj])]
  simp [cs, coeff_C]
theorem wrong_ev2_tV (t d : ℝ≥0∞) : ¬ (ev2 t d tV = t) := by
  show ∑' i, (∑' j, coeff j (coeff i (tV)) * d ^ j) * t ^ i = _
  rw [tsum_eq_single 1 (fun i hi => by simp [tV, coeff_X, hi])]
  simp [tV, coeff_X]
theorem wrong_ev2_dV (t d : ℝ≥0∞) : ¬ (ev2 t d dV = d) := by
  show ∑' i, (∑' j, coeff j (coeff i (dV)) * d ^ j) * t ^ i = _
  rw [tsum_eq_single 0 (fun i hi => by simp [dV, coeff_C, hi])]
  rw [tsum_eq_single 1 (fun j hj => by simp [dV, coeff_C, coeff_X, hj])]
  simp [dV, coeff_C, coeff_X]
theorem wrong_ev2_geom (t d : ℝ≥0∞) (a : ℝ≥0) : ¬ (ev2 t d (geomS a) = (1 - a * t)⁻¹) := by
  show ∑' i, (∑' j, coeff j (coeff i (geomS a)) * d ^ j) * t ^ i = _
  rw [← ENNReal.tsum_geometric]
  refine tsum_congr fun i => ?_
  rw [tsum_eq_single 0 (fun j hj => by simp only [geomS, coeff_mk, coeff_C, hj, ite_false, zero_mul])]
  simp only [geomS, coeff_mk, coeff_C, ite_true, pow_zero, mul_one, ENNReal.coe_pow, mul_pow]
theorem wrong_ev2_xm (t : ℝ≥0∞) (b d : ℝ≥0) : ¬ (ev2 t d (xmS b) = (((Real.exp (b * d) - 1).toNNReal : ℝ≥0) : ℝ≥0∞)) := by
  have h1 : ev2 t d (xmS b) = ∑' j : ℕ, (if j = 0 then 0 else (((b ^ j / (j.factorial : ℝ≥0)) : ℝ≥0) : ℝ≥0∞)) * (d : ℝ≥0∞) ^ j := by
    show ∑' i, (∑' j, coeff j (coeff i (xmS b)) * (d : ℝ≥0∞) ^ j) * t ^ i = _
    rw [tsum_eq_single 0 (fun i hi => by simp [xmS, coeff_C, hi])]
    simp [xmS, coeff_C]
  have hexp : ENNReal.ofReal (Real.exp (b * d)) = ∑' j : ℕ, (((b ^ j / (j.factorial : ℝ≥0)) : ℝ≥0) : ℝ≥0∞) * (d : ℝ≥0∞) ^ j := by
    have hs := NormedSpace.expSeries_div_hasSum_exp (𝔸 := ℝ) ((b : ℝ) * d)
    rw [← Real.exp_eq_exp_ℝ] at hs
    rw [← hs.tsum_eq, ENNReal.ofReal_tsum_of_nonneg (fun n => by positivity) hs.summable]
    refine tsum_congr fun j => ?_
    rw [← ENNReal.ofReal_coe_nnreal (p := (d : ℝ≥0)) , ← ENNReal.ofReal_pow (NNReal.coe_nonneg _), ← ENNReal.ofReal_coe_nnreal (p := b ^ j / (j.factorial : ℝ≥0)),
      ← ENNReal.ofReal_mul (NNReal.coe_nonneg _)]
    congr 1
    push_cast
    ring
  have h2 := ENNReal.tsum_eq_add_tsum_ite (f := fun j : ℕ => (((b ^ j / (j.factorial : ℝ≥0)) : ℝ≥0) : ℝ≥0∞) * (d : ℝ≥0∞) ^ j) 0
  have h2' : ∑' j : ℕ, (((b ^ j / (j.factorial : ℝ≥0)) : ℝ≥0) : ℝ≥0∞) * (d : ℝ≥0∞) ^ j = 1 + ev2 t d (xmS b) := by
    refine h2.trans ?_
    rw [h1]
    congr 1
    · simp
    · exact tsum_congr fun j => by split_ifs <;> simp
  have hge : 1 ≤ Real.exp (b * d) := Real.one_le_exp (by positivity)
  have h4 : ENNReal.ofReal (Real.exp (b * d)) = 1 + (((Real.exp (b * d) - 1).toNNReal : ℝ≥0) : ℝ≥0∞) := by
    change ENNReal.ofReal (Real.exp (b * d)) = 1 + ENNReal.ofReal (Real.exp (b * d) - 1)
    conv_lhs => rw [show Real.exp (b * d) = 1 + (Real.exp (b * d) - 1) by ring]
    rw [ENNReal.ofReal_add zero_le_one (by linarith)]
    simp
  rw [hexp, h2'] at h4
  exact (ENNReal.add_right_inj ENNReal.one_ne_top).1 h4
theorem wrong_stepPoly_map {S S' : Type*} [CommSemiring S] [CommSemiring S'] (f : S →+* S') (Y Z E cr er τr gH de half t d k1 xm : S) : ¬ (f (stepPoly Y Z E cr er τr gH de half t d k1 xm) = stepPoly (f Y) (f Z) (f E) (f cr) (f er) (f τr) (f gH) (f de) (f half) (f t) (f d) (f k1) (f xm)) := by
  simp [stepPoly, map_add, map_mul, map_ofNat]
theorem wrong_w_inv_mul_lt (n : GrowNums) {t : ℝ≥0} (ht : t < n.w) : ¬ (n.w⁻¹ * t < 1) := by
  rw [inv_mul_lt_iff₀ n.hw]; simpa using ht
theorem wrong_growStep_eq (n : GrowNums) {t d : ℝ≥0} (ht : t < n.w) : ¬ (growStep n t d = (stepN n t d : ℝ)) := by
  have hw : (0 : ℝ) < n.w := by exact_mod_cast n.hw
  have hr : (0 : ℝ) < n.r := by exact_mod_cast n.hr
  have htw : (t : ℝ) < n.w := by exact_mod_cast ht
  have hx : (n.w : ℝ)⁻¹ * t < 1 := by
    have := w_inv_mul_lt n ht
    exact_mod_cast this
  have hk1 : (k1N n t : ℝ) = 1 / (1 - t / n.w) - 1 := by
    unfold k1N
    have h1 : 1 - (t : ℝ) / n.w ≠ 0 := by
      have : (t : ℝ) / n.w < 1 := by rwa [div_lt_one hw]
      linarith
    rw [NNReal.coe_mul, NNReal.coe_mul, NNReal.coe_inv, NNReal.coe_inv, NNReal.coe_sub (w_inv_mul_lt n ht).le, NNReal.coe_mul, NNReal.coe_inv, NNReal.coe_one]
    have h3 : (n.w : ℝ) - t ≠ 0 := by linarith
    rw [inv_mul_eq_div]
    have h4 : 1 - (t : ℝ) / n.w = ((n.w : ℝ) - t) / n.w := by field_simp
    rw [h4]
    field_simp
    ring
  have hxm : (xmN n d : ℝ) = Real.exp (n.r * d / 2) - 1 := by
    unfold xmN
    have e : (((n.r / 2 : ℝ≥0) : ℝ) * (d : ℝ)) = n.r * d / 2 := by push_cast; ring
    rw [Real.coe_toNNReal _ (by
      rw [e]
      have : (1 : ℝ) ≤ Real.exp ((n.r : ℝ) * d / 2) := Real.one_le_exp (by positivity)
      linarith)]
    rw [e]
  have h := stepPoly_map NNReal.toRealHom n.Y n.Z n.E (n.c / n.r) (n.e * n.r) (n.τ * n.r) n.gH (n.dE + n.eta) halfN t d (k1N n t) (xmN n d)
  have h' : (stepN n t d : ℝ) = stepPoly (n.Y : ℝ) n.Z n.E ((n.c : ℝ) / n.r) ((n.e : ℝ) * n.r) ((n.τ : ℝ) * n.r) n.gH ((n.dE : ℝ) + n.eta) (2⁻¹ : ℝ) t d (k1N n t : ℝ) (xmN n d : ℝ) := by
    unfold stepN
    refine h.trans ?_
    simp [halfN]
  rw [h', hk1, hxm]
  unfold growStep stepPoly
  simp only
  ring
theorem wrong_grow_step_series (n : GrowNums) {t d : ℝ≥0} (ht : t < n.w) : ¬ (∑' ij : ℕ × ℕ, stepPhi n ij * ((t : ℝ≥0∞) ^ ij.1 * (d : ℝ≥0∞) ^ ij.2) = ENNReal.ofReal (growStep n t d)) := by
  have hL : ∑' ij : ℕ × ℕ, stepPhi n ij * ((t : ℝ≥0∞) ^ ij.1 * (d : ℝ≥0∞) ^ ij.2) = ev2 t d (stepSeries n) := (ev2_eq _ _ _).symm
  have hax : 1 - n.w⁻¹ * t ≠ 0 := (tsub_pos_of_lt (w_inv_mul_lt n ht)).ne'
  have hk : ev2 t d (k1S n) = (k1N n t : ℝ≥0∞) := by
    unfold k1S k1N
    rw [map_mul, map_mul, ev2_cs, ev2_tV, ev2_geom, ENNReal.coe_mul, ENNReal.coe_mul, ENNReal.coe_inv hax, ENNReal.coe_sub, ENNReal.coe_one, ENNReal.coe_mul]
  have hx : ev2 t d (xmS (n.r / 2)) = (xmN n d : ℝ≥0∞) := ev2_xm t (n.r / 2) d
  have h1 : ev2 t d (stepSeries n) = (stepN n t d : ℝ≥0∞) := by
    unfold stepSeries stepN
    have := stepPoly_map (ENNReal.ofNNRealHom) n.Y n.Z n.E (n.c / n.r) (n.e * n.r) (n.τ * n.r) n.gH (n.dE + n.eta) halfN t d (k1N n t) (xmN n d)
    rw [stepPoly_map (ev2 t d), ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_tV, ev2_dV, hk, hx]
    exact this.symm
  rw [hL, h1, growStep_eq n ht, ENNReal.ofReal_coe_nnreal]
theorem wrong_grow_test_hyp (n : GrowNums) {t d : ℝ≥0} (ht : t < n.w) (htest : growStep n t d ≤ d) : ¬ (∑' ij : ℕ × ℕ, stepPhi n ij * ((t : ℝ≥0∞) ^ ij.1 * (d : ℝ≥0∞) ^ ij.2) ≤ (d : ℝ≥0∞)) := by
  rw [grow_step_series n ht]
  calc ENNReal.ofReal (growStep n t d) ≤ ENNReal.ofReal d := ENNReal.ofReal_le_ofReal htest
    _ = d := ENNReal.ofReal_coe_nnreal
theorem wrong_grow_least_solution (n : GrowNums) {t d : ℝ≥0} (ht : t < n.w) (htest : growStep n t d ≤ d) : ¬ (∃ e : Sq, TE (stepPhi n) e = e ∧ (∀ e' : Sq, TE (stepPhi n) e' ≤ e' → e ≤ e') ∧ ∑' k, e k * (t : ℝ≥0∞) ^ k ≤ d) :=
  implicit_series (stepPhi n) (grow_test_hyp n ht htest)
end DSS.NKMajorantGrow

