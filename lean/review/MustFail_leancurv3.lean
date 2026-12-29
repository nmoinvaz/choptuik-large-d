import DSS.NKMajorantFix
import DSS.NKMajorantGrow
import DSS.NKHypCurv3
import DSS.NKMajorantCalc
import DSS.NKMajorantSlope
import DSS.NKHypCurv4

/-!
#1329 (leancurv3, proof/FORMAL.md rows 123 to 136): for every theorem of `DSS/NKMajorantFix.lean`, `DSS/NKMajorantGrow.lean`, `DSS/NKHypCurv3.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leancurv3.lean     -- exit 1, with 73 errors

Made by `review/make_mustfail_leancurv3.py` from the sources.
-/

-- NKMajorantFix
set_option linter.unusedSectionVars false
namespace DSS.NKMajorantFix
open Finset DSS.NKMajorant
open scoped ENNReal
section Main
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
theorem wrong_fmaj_id (t : ℝ) : ¬ (FMaj (fun (_ : V) (a : A) => a) phiId t) := by
  have hTE : ∀ e : Sq, TE phiId e = e := fun e => by
    funext k
    unfold TE phiId
    rw [tsum_eq_single (0, 1)]
    · simp only [ite_true, one_mul]
      show shE 0 (cpE e 1) k = e k
      simp only [shE, zero_le, ite_true, Nat.sub_zero, cpE, cE]
      rw [Finset.sum_eq_single (k, 0)]
      · simp [oneS]
      · intro x hx hne
        have := Finset.mem_antidiagonal.1 hx
        have h2 : x.2 ≠ 0 := fun h0 => hne (Prod.ext (by omega) h0)
        simp [oneS, h2]
      · intro hn; exfalso; exact hn (by simp)
    · intro ij hij
      simp [hij]
  refine ⟨fun a e _ ha => ?_, fun a b e e' _ _ ha hb hab => ?_⟩
  · rw [hTE]; exact ha
  · rw [hTE, hTE]; exact hab
theorem wrong_fmaj_const {g : V → A} {t : ℝ} {s : ℕ → ℝ} (hg : HasMaj g 0 t s) : ¬ (FMaj (fun (h : V) (_ : A) => g h) (phiConst s) t) := by
  have hs : ∀ k, 0 ≤ s k := by
    obtain ⟨p, hp, -⟩ := hg
    exact fun k => (norm_nonneg _).trans (hp k)
  have hTE : ∀ e : Sq, re (TE (phiConst s) e) = s := fun e => by
    funext k
    unfold re TE phiConst
    rw [tsum_eq_single (k, 0)]
    · simp only [ite_true]
      have : shE k (cpE e 0) k = 1 := by simp [shE, cpE, oneS]
      rw [this, mul_one, ENNReal.toReal_ofReal (hs k)]
    · intro ij hij
      by_cases hj : ij.2 = 0
      · have hi : ij.1 ≠ k := fun h => hij (Prod.ext h hj)
        have : shE ij.1 (cpE e 0) k = 0 := by
          simp only [shE, cpE, oneS]
          split_ifs with h1 h2
          · omega
          · rfl
          · rfl
        simp [hj, this]
      · simp [hj]
  refine ⟨fun a e _ _ => ?_, fun a b e e' _ _ _ _ _ => ?_⟩
  · rw [hTE]; exact hg
  · rw [hTE, hTE]
    have e0 : (fun h : V => g h - g h) = fun _ => (0 : A) := funext fun h => sub_self _
    rw [e0]
    refine hasMaj_mono (hasMaj_const (0 : A) (0 : V) t) fun k => ?_
    simp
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
theorem wrong_growStep_real (n : GrowNums) (t d : ℝ) : ¬ (growStep n t d = stepPoly (n.Y : ℝ) n.Z n.E ((n.c : ℝ) / n.r) ((n.e : ℝ) * n.r) ((n.τ : ℝ) * n.r) n.gH ((n.dE : ℝ) + n.eta)
    (2⁻¹ : ℝ) t d (1 / (1 - t / n.w) - 1) (Real.exp (n.r * d / 2) - 1)) := by
  unfold growStep stepPoly
  simp only
  ring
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
  exact growStep_real n t d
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

-- NKHypCurv3
set_option linter.unusedSectionVars false
namespace DSS.NKHypCurv3
open DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKAlgebra Finset
open scoped ENNReal NNReal
section Rules
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
theorem wrong_hasMaj_clm {B : Type*} [NormedAddCommGroup B] [NormedSpace ℂ B] [CompleteSpace B] {f : V → A} {x₀ : V} {t : ℝ} {s : ℕ → ℝ} (L : A →L[ℂ] B)
    (hf : HasMaj f x₀ t s) : ¬ (∃ p : FormalMultilinearSeries ℂ V B, (∀ k, ‖p k‖ ≤ ‖L‖ * s k) ∧ ∀ h : V, ‖h‖ < t → HasSum (fun k => p k fun _ => h) (L (f (x₀ + h)))) := by
  obtain ⟨p, hp, hpf⟩ := hf
  refine ⟨fun k => L.compContinuousMultilinearMap (p k), fun k => ?_, fun h hh => ?_⟩
  · refine (L.norm_compContinuousMultilinearMap_le (p k)).trans ?_
    exact mul_le_mul_of_nonneg_left (hp k) (norm_nonneg _)
  · exact (hpf h hh).mapL L
theorem wrong_hasMaj_clm_self {f : V → A} {x₀ : V} {t : ℝ} {s : ℕ → ℝ} (L : A →L[ℂ] A) (hf : HasMaj f x₀ t s) : ¬ (HasMaj (fun x => L (f x)) x₀ t (fun k => ‖L‖ * s k)) := by
  obtain ⟨p, hp, hpf⟩ := hasMaj_clm L hf
  exact ⟨p, hp, hpf⟩
theorem wrong_hasMaj_tight0 {f : V → A} {x₀ : V} {t : ℝ} {s : ℕ → ℝ} (ht : 0 < t) (hf : HasMaj f x₀ t s) : ¬ (HasMaj f x₀ t (fun k => if k = 0 then ‖f x₀‖ else s k)) := by
  obtain ⟨p, hp, hpf⟩ := hf
  refine ⟨p, fun k => ?_, hpf⟩
  by_cases hk : k = 0
  · subst hk
    simp only [ite_true]
    have h0 := hpf 0 (by simpa using ht)
    have h1 : ∀ k : ℕ, k ≠ 0 → p k (fun _ => (0 : V)) = 0 := fun k hk =>
      (p k).map_coord_zero ⟨0, Nat.pos_of_ne_zero hk⟩ rfl
    have h2 := hasSum_single (f := fun k => p k (fun _ => (0 : V))) 0 h1
    rw [add_zero] at h0
    have h3 : f x₀ = p 0 (fun _ => (0 : V)) := h0.unique h2
    have h4 : ‖p 0‖ = ‖p 0 (fun _ => (0 : V))‖ := by
      have : p 0 = ContinuousMultilinearMap.constOfIsEmpty ℂ (fun _ : Fin 0 => V) (p 0 (fun _ => (0 : V))) := by
        ext m'
        simp [Subsingleton.elim m' (fun _ => (0 : V))]
      conv_lhs => rw [this]
      rw [ContinuousMultilinearMap.norm_constOfIsEmpty]
    rw [h4, h3]
  · simpa [hk] using hp k
theorem wrong_hasMaj_linear (L : V →L[ℂ] A) (x₀ : V) (t : ℝ) : ¬ (HasMaj L x₀ t (fun k => if k = 0 then ‖L x₀‖ else if k = 1 then ‖L‖ else 0)) := by
  refine ⟨L.fpowerSeries x₀, fun k => ?_, fun h hh => ?_⟩
  · rcases k with _ | _ | k
    · simp [L.fpowerSeries_apply_zero]
    · simp [L.fpowerSeries_apply_one]
    · simp
  · exact (L.hasFPowerSeriesOnBall x₀).hasSum (by simp)
theorem wrong_cpow_delta (k n : ℕ) : ¬ (cpow (fun j => if j = 1 then (1 : ℝ) else 0) k n = if n = k then 1 else 0) := by
  induction k generalizing n with
  | zero => simp [cpow]
  | succ k ih =>
    show cauchy _ (cpow _ k) n = _
    unfold cauchy
    rcases n with _ | m
    · simp
    · rw [Finset.sum_eq_single (1, m)]
      · simp only [ite_true, one_mul, ih]
        by_cases hmk : m = k <;> simp [hmk]
      · intro x hx hne
        have := mem_antidiagonal.1 hx
        by_cases h1 : x.1 = 1
        · exfalso; apply hne; ext <;> simp <;> omega
        · simp [h1]
      · intro hn; exfalso; apply hn; rw [mem_antidiagonal]; simp [add_comm]
theorem wrong_cauchy_delta (k : ℕ) (v : ℕ → ℝ) (n : ℕ) : ¬ (cauchy (fun j => if j = k then (1 : ℝ) else 0) v n = if k ≤ n then v (n - k) else 0) := by
  unfold cauchy
  by_cases hk : k ≤ n
  · rw [Finset.sum_eq_single (k, n - k)]
    · simp [hk]
    · intro x hx hne
      by_cases h1 : x.1 = k
      · exfalso; apply hne; have := mem_antidiagonal.1 hx; ext <;> simp <;> omega
      · simp [h1]
    · intro hn; exfalso; apply hn; rw [mem_antidiagonal]; simp; omega
  · simp only [hk, ite_false]
    refine Finset.sum_eq_zero fun x hx => ?_
    have := mem_antidiagonal.1 hx
    have : x.1 ≠ k := by omega
    simp [this]
theorem wrong_hasMaj_opfam [NormOneClass A] (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1) (Tk : ℕ → A →L[ℂ] A) {ϑ t : ℝ} (hϑ : 0 ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1)
    (hTk : ∀ k, ‖Tk k‖ ≤ ϑ ^ k) (Tf : ℂ → A →L[ℂ] A)
    (hTf : ∀ z : ℂ, ‖z‖ < t → ∀ a : A, HasSum (fun k => z ^ k • Tk k a) (Tf z a))
    {U : V → A} {u : ℕ → ℝ} (hU : HasMaj U 0 t u) (hus : Summable (fun k => u k * t ^ k)) : ¬ (HasMaj (fun h => Tf (δ h) (U h)) 0 t (cauchy (fun k => ϑ ^ k) u)) := by
  have hu0 : ∀ k, 0 ≤ u k := by
    obtain ⟨p, hp, -⟩ := hU
    exact fun k => (norm_nonneg _).trans (hp k)
  have hδmaj : HasMaj (A := ℂ) δ 0 t (fun j => if j = 1 then 1 else 0) := by
    refine hasMaj_mono (hasMaj_linear δ 0 t) fun k => ?_
    rcases k with _ | _ | k <;> simp [hδ]
  have hsδ : Summable (fun j : ℕ => (if j = 1 then (1 : ℝ) else 0) * t ^ j) :=
    summable_of_ne_finset_zero (s := {1}) fun j hj => by simp at hj; simp [hj]
  have hdel : ∀ k, Summable (fun j : ℕ => (if j = k then (1 : ℝ) else 0) * t ^ j) := fun k =>
    summable_of_ne_finset_zero (s := {k}) fun j hj => by simp at hj; simp [hj]
  have hpow : ∀ k, HasMaj (A := ℂ) (fun x => δ x ^ k) 0 t (fun n => if n = k then 1 else 0) := fun k => by
    have := hasMaj_pow hδmaj hsδ k
    have e : cpow (fun j => if j = 1 then (1 : ℝ) else 0) k = fun n => if n = k then 1 else 0 := funext fun n => cpow_delta k n
    rw [e] at this
    exact this
  have hscal : ∀ k, HasMaj (A := A) (fun x => algebraMap ℂ A (δ x ^ k)) 0 t (fun n => if n = k then 1 else 0) := fun k => hasMaj_algebraMap (hpow k)
  have hT : ∀ k, HasMaj (fun x => Tk k (U x)) 0 t (fun n => ϑ ^ k * u n) := fun k =>
    hasMaj_mono (hasMaj_clm_self (Tk k) hU) fun n => mul_le_mul_of_nonneg_right (hTk k) (hu0 n)
  have hsT : ∀ k, Summable (fun n : ℕ => ϑ ^ k * u n * t ^ n) := fun k => by
    simpa only [mul_assoc] using hus.mul_left (ϑ ^ k)
  have hg : ∀ k, HasMaj (fun x => algebraMap ℂ A (δ x ^ k) * Tk k (U x)) 0 t (fun n => cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n) :=
    fun k => hasMaj_mul (hscal k) (hT k) (hdel k) (hsT k)
  -- the double series of the majorants
  have hsd : ∀ k n, 0 ≤ cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n * t ^ n := fun k n => by
    rw [cauchy_delta]; split_ifs
    · exact mul_nonneg (mul_nonneg (pow_nonneg hϑ _) (hu0 _)) (pow_nonneg ht.le _)
    · simp
  have hrow : ∀ k, HasSum (fun n => cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n * t ^ n) (ϑ ^ k * t ^ k * ∑' j, u j * t ^ j) := fun k => by
    rw [← hasSum_nat_add_iff' k]
    have h0 : ∑ i ∈ range k, cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) i * t ^ i = 0 :=
      Finset.sum_eq_zero fun i hi => by
        rw [cauchy_delta]; simp only [show ¬ k ≤ i by simpa using hi, ite_false, zero_mul]
    rw [h0, sub_zero]
    have := hus.hasSum.mul_left (ϑ ^ k * t ^ k)
    convert this using 1
    funext j
    rw [cauchy_delta]; simp only [Nat.le_add_left k j, ite_true, Nat.add_sub_cancel, pow_add]
    ring
  have hsum2 : Summable (fun nk : ℕ × ℕ => cauchy (fun j => if j = nk.1 then (1 : ℝ) else 0) (fun n => ϑ ^ nk.1 * u n) nk.2 * t ^ nk.2) := by
    refine (summable_prod_of_nonneg (fun nk => hsd nk.1 nk.2)).2 ⟨fun k => (hrow k).summable, ?_⟩
    have hr : ∀ k : ℕ, ∑' n, cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n * t ^ n = ϑ ^ k * t ^ k * ∑' j, u j * t ^ j := fun k => (hrow k).tsum_eq
    simp only [hr]
    refine ((summable_geometric_of_lt_one (mul_nonneg hϑ ht.le) hϑt).mul_right (∑' j, u j * t ^ j)).congr fun k => ?_
    rw [mul_pow]
  have hTs := hasMaj_tsum ht (f := fun k x => algebraMap ℂ A (δ x ^ k) * Tk k (U x)) (x₀ := (0 : V)) hg hsum2
  obtain ⟨p, hp, hpf⟩ := hTs
  have hsumeq : ∀ h : V, ‖h‖ < t → ∑' k, algebraMap ℂ A (δ h ^ k) * Tk k (U h) = Tf (δ h) (U h) := fun h hh => by
    have hz : ‖δ h‖ < t := by
      have h1 : ‖δ h‖ ≤ ‖h‖ := by simpa using (δ.le_opNorm h).trans (mul_le_mul_of_nonneg_right hδ (norm_nonneg h))
      exact h1.trans_lt hh
    have := hTf (δ h) hz (U h)
    simp only [Algebra.smul_def] at this
    exact this.tsum_eq
  have hmaj : HasMaj (fun h => Tf (δ h) (U h)) 0 t (fun n => ∑' k, cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n) := by
    refine ⟨p, hp, fun h hh => ?_⟩
    have := hpf h hh
    simp only [zero_add] at this ⊢
    rwa [hsumeq h hh] at this
  refine hasMaj_mono hmaj fun n => le_of_eq ?_
  have hsupp : ∀ k ∉ range (n + 1), cauchy (fun j => if j = k then (1 : ℝ) else 0) (fun n => ϑ ^ k * u n) n = 0 := fun k hk => by
    rw [cauchy_delta, ite_eq_right_iff]
    intro h; exfalso; exact hk (by simp; omega)
  rw [tsum_eq_sum hsupp]
  have hc : cauchy (fun k => ϑ ^ k) u n = ∑ k ∈ range (n + 1), ϑ ^ k * u (n - k) := by
    unfold cauchy
    rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  rw [hc]
  refine Finset.sum_congr rfl fun k hk => ?_
  rw [cauchy_delta]; simp only [show k ≤ n by simpa [Nat.lt_succ_iff] using hk, ite_true]
end Rules
section Ops
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_norm_Tk_le {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω₀ : ℂ} (hω : ω₀.re ≠ 0) (k : ℕ) : ¬ (‖(Tk (ρ := ρ) a ω₀ k)‖ ≤ (1 / |ω₀.re|) ^ k) := by
  unfold Tk
  refine (norm_diagA_le _).trans ?_
  refine (norm_pow_le _ _).trans ?_
  rw [norm_neg]
  exact pow_le_pow_left₀ (norm_nonneg _) (norm_gg_le a ha ω₀ hω) k
theorem wrong_hasSum_Tfam {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω₀ : ℂ} (hω : ω₀.re ≠ 0) {z : ℂ} (hz : ‖z‖ * (1 / |ω₀.re|) < 1) (f : S ρ) : ¬ (HasSum (fun k => z ^ k • Tk (ρ := ρ) a ω₀ k f) (Tfam a ω₀ z f)) := by
  have hs : Summable (fun k => z ^ k • Tk (ρ := ρ) a ω₀ k) := by
    refine Summable.of_norm_bounded (g := fun k => (‖z‖ * (1 / |ω₀.re|)) ^ k) (summable_geometric_of_lt_one (by positivity) hz) fun k => ?_
    rw [norm_smul, norm_pow, mul_pow]
    exact mul_le_mul_of_nonneg_left (norm_Tk_le ha hω k) (by positivity)
  have := hs.hasSum.mapL (ContinuousLinearMap.apply ℂ (S ρ) f)
  simpa [Tfam] using this
theorem wrong_coef_Tfam {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω₀ : ℂ} (hω : ω₀.re ≠ 0) {z : ℂ} (hz : ‖z‖ * (1 / |ω₀.re|) < 1) (f : S ρ) (p : Idx) : ¬ (Alg.coef p (Tfam a ω₀ z f) = (1 + z * ggf a ω₀ p)⁻¹ * Alg.coef p f) := by
  have h1 := (hasSum_Tfam ha hω hz f).mapL (Alg.coef (w := wt ρ 0) p)
  have hg : ‖z * ggf a ω₀ p‖ < 1 := by
    rw [norm_mul]
    have := norm_ggf_le a ha ω₀ hω p
    calc ‖z‖ * ‖ggf a ω₀ p‖ ≤ ‖z‖ * (1 / |ω₀.re|) := mul_le_mul_of_nonneg_left this (norm_nonneg _)
      _ < 1 := hz
  have h2 := (hasSum_geometric_of_norm_lt_one (by rw [norm_neg]; exact hg : ‖-(z * ggf a ω₀ p)‖ < 1)).mul_right (Alg.coef p f)
  have h3 : (fun k => (Alg.coef p) (z ^ k • Tk (ρ := ρ) a ω₀ k f)) = fun k => (-(z * ggf a ω₀ p)) ^ k * Alg.coef p f := by
    funext k
    simp only [Tk, map_smul, smul_eq_mul, coef_diagA]
    rw [BoundedContinuousFunction.coe_pow, Pi.pow_apply, BoundedContinuousFunction.coe_neg, Pi.neg_apply, gg_apply a ha ω₀ hω, neg_mul_eq_neg_mul, mul_pow]
    ring
  rw [h3] at h1
  have := h1.unique h2
  rw [this]
  congr 1
  rw [sub_neg_eq_add]
theorem wrong_re_add_ne {ω₀ z : ℂ} (hω : ω₀.re ≠ 0) (hz : ‖z‖ * (1 / |ω₀.re|) < 1) : ¬ ((ω₀ + z).re ≠ 0) := by
  have hα : 0 < |ω₀.re| := abs_pos.2 hω
  have h1 : ‖z‖ < |ω₀.re| := by
    calc ‖z‖ = ‖z‖ * (1 / |ω₀.re|) * |ω₀.re| := by field_simp
      _ < 1 * |ω₀.re| := mul_lt_mul_of_pos_right hz hα
      _ = |ω₀.re| := one_mul _
  intro h0
  have h2 : |ω₀.re| ≤ ‖z‖ := by
    have := Complex.abs_re_le_norm z
    simp only [Complex.add_re] at h0
    have : z.re = -ω₀.re := by linarith
    rw [← abs_neg, ← this]; exact Complex.abs_re_le_norm z
  linarith
theorem wrong_den_ne {a : ℝ} (ha : 0 < a) (μ : ℤ) {ω : ℂ} (hω : ω.re ≠ 0) : ¬ ((a : ℂ) + Complex.I * (μ : ℂ) * ω ≠ 0) := fun h =>
  ha.ne' ((den_eq_zero_iff a ha.le μ ω hω).1 h).1
theorem wrong_Aop_split (e : ℝ) {ω₀ z : ℂ} (hω : ω₀.re ≠ 0) (hz : ‖z‖ * (1 / |ω₀.re|) < 1) (f : S ρ) : ¬ (Aop ρ 0 e (ω₀ + z) f = Aop ρ 0 e ω₀ (Tfam aA ω₀ z f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  have hre := re_add_ne hω hz
  rw [coef_Aop ρ 0 e (ω₀ + z) hre, coef_Aop ρ 0 e ω₀ hω, coef_Tfam aA_nonneg hω hz f (j, μ)]
  have hj : (0 : ℝ) < 2 * (j : ℝ) + 1 := by positivity
  have d1 := den_ne hj μ hω
  have d2 := den_ne hj μ hre
  unfold ggf aA
  push_cast at d1 d2 ⊢
  have e1 : ((2 * (j : ℂ) + 1) + Complex.I * μ * (ω₀ + z)) = ((2 * (j : ℂ) + 1) + Complex.I * μ * ω₀) + z * (Complex.I * μ) := by ring
  rw [e1] at d2 ⊢
  field_simp
theorem wrong_Bop_split {ω₀ z : ℂ} (hω : ω₀.re ≠ 0) (hz : ‖z‖ * (1 / |ω₀.re|) < 1) (f : S ρ) : ¬ (Bop ρ 0 (ω₀ + z) f = Tfam (fun p : Idx => 2 * ((p.1 : ℝ) + 1)) ω₀ z (Bop ρ 0 ω₀ f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  have hre := re_add_ne hω hz
  have hB : ∀ p : Idx, 0 ≤ (fun p : Idx => 2 * ((p.1 : ℝ) + 1)) p := fun p => by simp only; positivity
  rw [coef_Bop ρ 0 (ω₀ + z) hre, coef_Tfam hB hω hz _ (j, μ), coef_Bop ρ 0 ω₀ hω]
  have hj : (0 : ℝ) < 2 * ((j : ℝ) + 1) := by positivity
  have d1 := den_ne hj μ hω
  have d2 := den_ne hj μ hre
  unfold ggf
  push_cast at d1 d2 ⊢
  have e1 : ((2 * ((j : ℂ) + 1)) + Complex.I * μ * (ω₀ + z)) = ((2 * ((j : ℂ) + 1)) + Complex.I * μ * ω₀) + z * (Complex.I * μ) := by ring
  rw [e1] at d2 ⊢
  field_simp
end Ops
section Series
variable {e : ℕ → ℝ} {t : ℝ}
theorem wrong_cSer_sum {c0 ρ : ℝ} (he : ∀ k, 0 ≤ e k) (hρ : 0 ≤ ρ) (ht : 0 < t) (hes : Summable (fun k => e k * t ^ k)) : ¬ (HasSum (fun k => cSer c0 ρ e k * t ^ k) (c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k))) := by
  have hs : ∀ k, 0 ≤ ρ / 2 * e k := fun k => mul_nonneg (by positivity) (he k)
  have hsum : Summable (fun k => ρ / 2 * e k * t ^ k) := by simpa only [mul_assoc] using hes.mul_left (ρ / 2)
  have h1 := hasSum_expMaj hs ht.le hsum
  have hc : HasSum (fun k => (if k = 0 then c0 else 0) * t ^ k) c0 := by
    have := hasSum_single (f := fun k => (if k = 0 then c0 else 0) * t ^ k) 0 (fun k hk => by simp [hk])
    simpa using this
  have := hasSum_cauchy hc.summable h1.summable
  rw [hc.tsum_eq, h1.tsum_eq] at this
  have e2 : ∑' k, ρ / 2 * e k * t ^ k = ρ / 2 * ∑' k, e k * t ^ k := by
    rw [← tsum_mul_left]; exact tsum_congr fun k => by ring
  rw [e2] at this
  exact this
theorem wrong_cSer_zero_ge {c0 ρ : ℝ} (hc0 : 0 ≤ c0) (he : ∀ k, 0 ≤ e k) (hρ : 0 ≤ ρ) (ht : 0 < t) (hes : Summable (fun k => e k * t ^ k)) : ¬ (c0 ≤ cSer c0 ρ e 0) := by
  have hs : ∀ k, 0 ≤ ρ / 2 * e k := fun k => mul_nonneg (by positivity) (he k)
  have hsum : Summable (fun k => ρ / 2 * e k * t ^ k) := by simpa only [mul_assoc] using hes.mul_left (ρ / 2)
  have h1 := expMaj_summable hs ht.le hsum
  have h2 : Summable (fun n : ℕ => ((n.factorial : ℝ))⁻¹ * cpow (fun j => ρ / 2 * e j) n 0) := by
    have := h1.comp_injective (i := fun n : ℕ => (n, (0 : ℕ))) (fun a b h => by simpa using congrArg Prod.fst h)
    exact this.congr fun n => by simp [Function.comp]
  have h3 : (1 : ℝ) ≤ expMaj (fun j => ρ / 2 * e j) 0 := by
    unfold expMaj
    have := h2.le_tsum 0 (fun n _ => mul_nonneg (by positivity) (cpow_nonneg hs n 0))
    simpa [cpow] using this
  unfold cSer cauchy
  simp only [Finset.Nat.antidiagonal_zero, Finset.sum_singleton, ite_true]
  nlinarith
theorem wrong_ySer_sum (Y0 : ℝ) : ¬ (HasSum (fun k => ySer Y0 k * t ^ k) (Y0 + t)) := by
  have h1 := hasSum_single (f := fun k : ℕ => (if k = 0 then Y0 else 0) * t ^ k) 0 (fun k hk => by simp [hk])
  have h2 := hasSum_single (f := fun k : ℕ => (if k = 1 then (1 : ℝ) else 0) * t ^ k) 1 (fun k hk => by simp [hk])
  have := h1.add h2
  convert this using 1
  · funext k; by_cases h0 : k = 0
    · subst h0; simp [ySer]
    · by_cases h1 : k = 1
      · subst h1; simp [ySer]
      · simp [ySer, h0, h1]
  · simp
theorem wrong_vSer_sum {Z0 ρ : ℝ} {w : ℕ → ℝ} (hws : Summable (fun k => w k * t ^ k)) : ¬ (HasSum (fun k => (if k = 0 then Z0 else 1 / ρ * w k) * t ^ k) (Z0 + 1 / ρ * ((∑' k, w k * t ^ k) - w 0))) := by
  have h1 := (hws.hasSum.mul_left (1 / ρ))
  have h2 := hasSum_single (f := fun k : ℕ => (if k = 0 then Z0 - 1 / ρ * w 0 else 0) * t ^ k) 0 (fun k hk => by simp [hk])
  have := h1.add h2
  convert this using 1
  · funext k; by_cases hk : k = 0
    · subst hk; simp
    · simp [hk]; ring
  · simp; ring
theorem wrong_zSer_sum {Z0 ρ ϑ : ℝ} (hϑ : 0 ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1) {w : ℕ → ℝ} (hws : Summable (fun k => w k * t ^ k)) : ¬ (HasSum (fun k => zSer Z0 ρ ϑ w k * t ^ k) ((1 - ϑ * t)⁻¹ * (Z0 + 1 / ρ * ((∑' k, w k * t ^ k) - w 0)))) := by
  have hg : HasSum (fun k => ϑ ^ k * t ^ k) (1 - ϑ * t)⁻¹ := by
    have := hasSum_geometric_of_lt_one (mul_nonneg hϑ ht.le) hϑt
    simpa [mul_pow] using this
  have hv := vSer_sum (Z0 := Z0) (ρ := ρ) hws
  have := hasSum_cauchy hg.summable hv.summable
  rw [hg.tsum_eq, hv.tsum_eq] at this
  exact this
theorem wrong_gSer_sum {G0 : ℝ} {c z : ℕ → ℝ} (hcs : Summable (fun k => c k * t ^ k)) (hzs : Summable (fun k => z k * t ^ k)) : ¬ (HasSum (fun k => gSer G0 c z k * t ^ k) (G0 + ((∑' k, c k * t ^ k) * (∑' k, z k * t ^ k) - c 0 * z 0))) := by
  have h1 := hasSum_cauchy hcs hzs
  have h2 := hasSum_single (f := fun k : ℕ => (if k = 0 then G0 - c 0 * z 0 else 0) * t ^ k) 0 (fun k hk => by simp [hk])
  have := h1.add h2
  convert this using 1
  · funext k; by_cases hk : k = 0
    · subst hk; simp [gSer, cauchy]
    · simp [gSer, hk]
  · simp; ring
theorem wrong_kSer_sum {XA ϑ : ℝ} (hϑ : 0 ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1) {g : ℕ → ℝ} (hgs : Summable (fun k => g k * t ^ k)) : ¬ (HasSum (fun k => kSer XA ϑ g k * t ^ k) (XA * ((1 - ϑ * t)⁻¹ * ∑' k, g k * t ^ k))) := by
  have hg : HasSum (fun k => ϑ ^ k * t ^ k) (1 - ϑ * t)⁻¹ := by
    have := hasSum_geometric_of_lt_one (mul_nonneg hϑ ht.le) hϑt
    simpa [mul_pow] using this
  have := (hasSum_cauchy hg.summable hgs).mul_left XA
  rw [hg.tsum_eq] at this
  convert this using 1
  funext k; simp only [kSer]; ring
end Series
section Chain
variable {ρ : ℝ} [Fact (0 < ρ)] {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
theorem wrong_hasMaj_Tfam {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω₀ : ℂ} (hω : ω₀.re ≠ 0) {ϑ t : ℝ} (hϑ : 1 / |ω₀.re| ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1)
    (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1) {U : V → S ρ} {u : ℕ → ℝ} (hU : HasMaj U 0 t u) (hus : Summable (fun k => u k * t ^ k)) : ¬ (HasMaj (fun h => Tfam a ω₀ (δ h) (U h)) 0 t (cauchy (fun k => ϑ ^ k) u)) := by
  have hα : 0 < |ω₀.re| := abs_pos.2 hω
  have hϑ0 : 0 ≤ ϑ := (by positivity : (0 : ℝ) ≤ 1 / |ω₀.re|).trans hϑ
  refine hasMaj_opfam δ hδ (Tk a ω₀) hϑ0 ht hϑt (fun k => (norm_Tk_le ha hω k).trans (pow_le_pow_left₀ (by positivity) hϑ k)) (Tfam a ω₀) ?_ hU hus
  intro z hz f
  refine hasSum_Tfam ha hω ?_ f
  calc ‖z‖ * (1 / |ω₀.re|) ≤ ‖z‖ * ϑ := mul_le_mul_of_nonneg_left hϑ (norm_nonneg _)
    _ ≤ t * ϑ := mul_le_mul_of_nonneg_right hz.le hϑ0
    _ = ϑ * t := mul_comm _ _
    _ < 1 := hϑt
theorem wrong_cOf_add (E₀ d : S ρ) : ¬ (cOf ρ (E₀ + d) = cOf ρ E₀ * NormedSpace.exp ((1 / 2 : ℂ) • integ ρ 0 d)) := by
  have := cOf_sub (ρ := ρ) (E₀ + d) E₀
  rw [this, add_sub_cancel_left]
theorem wrong_hasMaj_cfun {E₀ : S ρ} {c0n : ℝ} (hc0n : ‖cOf ρ E₀‖ ≤ c0n) {d : V → S ρ} {e : ℕ → ℝ} {t : ℝ} (hd : HasMaj d 0 t e) (ht : 0 < t)
    (hes : Summable (fun k => e k * t ^ k)) : ¬ (HasMaj (fun h => cOf ρ (E₀ + d h)) 0 t (cSer c0n ρ e)) := by
  have hρ : 0 < ρ := Fact.out
  have he0 : ∀ k, 0 ≤ e k := by
    obtain ⟨p, hp, -⟩ := hd
    exact fun k => (norm_nonneg _).trans (hp k)
  have hLd : ‖((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ)‖ ≤ ρ / 2 := by
    have h1 : ‖((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ)‖ = ‖(1 / 2 : ℂ)‖ * ‖(integ ρ 0 : S ρ →L[ℂ] S ρ)‖ := norm_smul _ _
    have h2 : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by simp
    have h3 := norm_integ_le (ρ := ρ) (k := 0)
    rw [h1, h2]
    linarith
  have hx : HasMaj (fun h => ((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ) (d h)) 0 t (fun k => ρ / 2 * e k) :=
    hasMaj_mono (hasMaj_clm_self _ hd) fun k => mul_le_mul_of_nonneg_right hLd (he0 k)
  have hxs : Summable (fun k => ρ / 2 * e k * t ^ k) := by simpa only [mul_assoc] using hes.mul_left (ρ / 2)
  have hex := hasMaj_exp hx ht hxs
  have hs : ∀ k, 0 ≤ ρ / 2 * e k := fun k => mul_nonneg (by positivity) (he0 k)
  have hconst : HasMaj (fun _ : V => cOf ρ E₀) 0 t (fun k => if k = 0 then c0n else 0) :=
    hasMaj_mono (hasMaj_const _ 0 t) fun k => by
      by_cases hk : k = 0
      · simp [hk, hc0n]
      · simp [hk]
  have hcs : Summable (fun k => (if k = 0 then c0n else 0) * t ^ k) :=
    (hasSum_single (f := fun k => (if k = 0 then c0n else 0) * t ^ k) 0 (fun k hk => by simp [hk])).summable
  have hmul := hasMaj_mul hconst hex hcs (hasSum_expMaj hs ht.le hxs).summable
  have hfun : (fun h => cOf ρ (E₀ + d h)) = fun h => cOf ρ E₀ * NormedSpace.exp (((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ) (d h)) := by
    funext h
    rw [cOf_add]
    rfl
  rw [hfun]
  exact hmul
theorem wrong_hasMaj_congr {f g : V → S ρ} {t : ℝ} {s : ℕ → ℝ} (hf : HasMaj f 0 t s) (hfg : ∀ h : V, ‖h‖ < t → g h = f h) : ¬ (HasMaj g 0 t s) := by
  obtain ⟨p, hp, hpf⟩ := hf
  refine ⟨p, hp, fun h hh => ?_⟩
  have := hpf h hh
  rw [zero_add] at this ⊢
  rwa [hfg h hh]
theorem wrong_hasMaj_yfun {Y₀ : S ρ} {Y0n : ℝ} (hY : ‖Y₀‖ ≤ Y0n) (L : V →L[ℂ] S ρ) (hL : ‖L‖ ≤ 1) (t : ℝ) : ¬ (HasMaj (fun h => Y₀ + L h) 0 t (ySer Y0n)) := by
  have := hasMaj_add (hasMaj_const Y₀ 0 t) (hasMaj_linear L 0 t)
  refine hasMaj_mono this fun k => ?_
  rcases k with _ | _ | k <;> simp [ySer, hY, hL]
theorem wrong_hasMaj_zfun {ω : ℝ} (hω : ω ≠ 0) {ϑ t : ℝ} (hϑ : 1 / |ω| ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1) (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1)
    {W : V → S ρ} {w : ℕ → ℝ} (hW : HasMaj W 0 t w) (hws : Summable (fun k => w k * t ^ k)) {Z0n : ℝ} (hZ0 : ‖Bop ρ 0 (ω : ℂ) (W 0)‖ ≤ Z0n) : ¬ (HasMaj (fun h => Bop ρ 0 ((ω : ℂ) + δ h) (W h)) 0 t (zSer Z0n ρ ϑ w)) := by
  have hρ : 0 < ρ := Fact.out
  have hw0 : ∀ k, 0 ≤ w k := by
    obtain ⟨p, hp, -⟩ := hW
    exact fun k => (norm_nonneg _).trans (hp k)
  have hB := hasMaj_clm_self (Bop ρ 0 (ω : ℂ)) hW
  have ht0 := hasMaj_tight0 ht hB
  have hv : HasMaj (fun h => Bop ρ 0 (ω : ℂ) (W h)) 0 t (fun k => if k = 0 then Z0n else 1 / ρ * w k) := by
    refine hasMaj_mono ht0 fun k => ?_
    by_cases hk : k = 0
    · simp only [hk, ite_true]; exact hZ0
    · simp only [hk, ite_false]
      exact mul_le_mul_of_nonneg_right (norm_Bop_real_le (ρ := ρ) (k := 0) hω) (hw0 k)
  have hvs := (vSer_sum (Z0 := Z0n) (ρ := ρ) hws).summable
  have hre : ((ω : ℂ)).re ≠ 0 := by simpa using hω
  have hB' : ∀ p : Idx, 0 ≤ (fun p : Idx => 2 * ((p.1 : ℝ) + 1)) p := fun p => by simp only; positivity
  have hT := hasMaj_Tfam hB' hre (by simpa using hϑ) ht hϑt δ hδ hv hvs
  refine hasMaj_congr hT fun h hh => ?_
  have hz : ‖δ h‖ * (1 / |(ω : ℂ).re|) < 1 := by
    have h1 : ‖δ h‖ ≤ ‖h‖ := by simpa using (δ.le_opNorm h).trans (mul_le_mul_of_nonneg_right hδ (norm_nonneg h))
    have hϑ0 : 0 ≤ ϑ := (by positivity : (0 : ℝ) ≤ 1 / |ω|).trans hϑ
    calc ‖δ h‖ * (1 / |(ω : ℂ).re|) ≤ t * ϑ := mul_le_mul (h1.trans hh.le) (by simpa using hϑ) (by positivity) ht.le
      _ = ϑ * t := mul_comm _ _
      _ < 1 := hϑt
  exact Bop_split hre hz (W h)
theorem wrong_hasMaj_gfun {c z : V → S ρ} {t : ℝ} {sc sz : ℕ → ℝ} (ht : 0 < t) (hc : HasMaj c 0 t sc) (hz : HasMaj z 0 t sz)
    (hcs : Summable (fun k => sc k * t ^ k)) (hzs : Summable (fun k => sz k * t ^ k)) {G0n : ℝ} (hG : ‖c 0 * z 0‖ ≤ G0n) : ¬ (HasMaj (fun h => c h * z h) 0 t (gSer G0n sc sz)) := by
  have := hasMaj_tight0 ht (hasMaj_mul hc hz hcs hzs)
  refine hasMaj_mono this fun k => ?_
  by_cases hk : k = 0
  · simp only [gSer, hk, ite_true]; exact hG
  · simp [gSer, hk]
theorem wrong_hasMaj_kfun {B : Type*} [NormedAddCommGroup B] [NormedSpace ℂ B] [CompleteSpace B] (e : ℝ) {ω : ℝ} (hω : ω ≠ 0) {ϑ t : ℝ}
    (hϑ : 1 / |ω| ≤ ϑ) (ht : 0 < t) (hϑt : ϑ * t < 1) (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1)
    {G : V → S ρ} {g : ℕ → ℝ} (hG : HasMaj G 0 t g) (hgs : Summable (fun k => g k * t ^ k)) (L : S ρ →L[ℂ] B) {XA : ℝ}
    (hXA : ‖L.comp (Aop ρ 0 e (ω : ℂ))‖ ≤ XA) : ¬ (∃ p : FormalMultilinearSeries ℂ V B, (∀ k, ‖p k‖ ≤ kSer XA ϑ g k) ∧
      ∀ h : V, ‖h‖ < t → HasSum (fun k => p k fun _ => h) (L (Aop ρ 0 e ((ω : ℂ) + δ h) (G h)))) := by
  have hg0 : ∀ k, 0 ≤ g k := by
    obtain ⟨p, hp, -⟩ := hG
    exact fun k => (norm_nonneg _).trans (hp k)
  have hre : ((ω : ℂ)).re ≠ 0 := by simpa using hω
  have hT := hasMaj_Tfam aA_nonneg hre (by simpa using hϑ) ht hϑt δ hδ hG hgs
  obtain ⟨p, hp, hpf⟩ := hasMaj_clm (L.comp (Aop ρ 0 e (ω : ℂ))) hT
  refine ⟨p, fun k => (hp k).trans ?_, fun h hh => ?_⟩
  · simp only [kSer]
    exact mul_le_mul_of_nonneg_right hXA (cauchy_nonneg (fun j => pow_nonneg ((by positivity : (0 : ℝ) ≤ 1 / |ω|).trans hϑ) j) hg0 k)
  · have := hpf h hh
    rw [zero_add] at this
    have hz : ‖δ h‖ * (1 / |(ω : ℂ).re|) < 1 := by
      have h1 : ‖δ h‖ ≤ ‖h‖ := by simpa using (δ.le_opNorm h).trans (mul_le_mul_of_nonneg_right hδ (norm_nonneg h))
      have hϑ0 : 0 ≤ ϑ := (by positivity : (0 : ℝ) ≤ 1 / |ω|).trans hϑ
      calc ‖δ h‖ * (1 / |(ω : ℂ).re|) ≤ t * ϑ := mul_le_mul (h1.trans hh.le) (by simpa using hϑ) (by positivity) ht.le
        _ = ϑ * t := mul_comm _ _
        _ < 1 := hϑt
    rw [Aop_split e hre hz (G h)]
    simpa using this
end Chain
section Field
variable {ρ : ℝ} [Fact (0 < ρ)] {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
theorem wrong_fieldD_fix {e : ℝ} {ω₀ : ℂ} {Y₀ E₀ : S ρ} {δ : V →L[ℂ] ℂ} {L : V →L[ℂ] S ρ} {t : ℝ} (hb : BallContr e ω₀ Y₀ E₀ δ L t) {h : V} (hh : ‖h‖ < t) : ¬ (∃ (ε : ℝ) (q : NNReal), q < 1 ∧ Set.MapsTo (fieldF e ω₀ Y₀ E₀ δ L h) (Metric.closedBall 0 ε) (Metric.closedBall 0 ε) ∧
      LipschitzOnWith q (fieldF e ω₀ Y₀ E₀ δ L h) (Metric.closedBall 0 ε) ∧ ‖fieldD e ω₀ Y₀ E₀ δ L h‖ ≤ ε ∧
      fieldD e ω₀ Y₀ E₀ δ L h = fieldF e ω₀ Y₀ E₀ δ L h (fieldD e ω₀ Y₀ E₀ δ L h)) := by
  obtain ⟨ε, q, hε, hq, hmap, hlip⟩ := hb h hh
  obtain ⟨E, hE, hfix⟩ := exists_fix_of_contr (by exact_mod_cast hq) hε (ω₀ + δ h) (Y₀ + L h) hmap hlip
  have hu := existsUnique_of_exists (ρ := ρ) e (ω₀ + δ h) (Y₀ + L h) ⟨E, hfix⟩
  have hEf : Efix ρ e (ω₀ + δ h) (Y₀ + L h) = E := Efix_eq ρ e _ _ E hu hfix
  have hd : fieldD e ω₀ Y₀ E₀ δ L h = E - E₀ := by simp only [fieldD, hEf]
  refine ⟨ε, q, hq, ?_, ?_, ?_, ?_⟩
  · intro a ha
    have h1 : E₀ + a ∈ Metric.closedBall E₀ ε := by
      rw [mem_closedBall_iff_norm]; simpa using (mem_closedBall_zero_iff.1 ha)
    have h2 := hmap h1
    rw [mem_closedBall_zero_iff]
    have h3 := mem_closedBall_iff_norm.1 h2
    simpa [fieldF] using h3
  · refine LipschitzOnWith.of_dist_le_mul fun a ha b hb => ?_
    have h1 : E₀ + a ∈ Metric.closedBall E₀ ε := by
      rw [mem_closedBall_iff_norm]; simpa using (mem_closedBall_zero_iff.1 ha)
    have h2 : E₀ + b ∈ Metric.closedBall E₀ ε := by
      rw [mem_closedBall_iff_norm]; simpa using (mem_closedBall_zero_iff.1 hb)
    have := hlip.dist_le_mul _ h1 _ h2
    simpa [fieldF, dist_eq_norm] using this
  · rw [hd]; have := mem_closedBall_iff_norm.1 hE; simpa using this
  · rw [hd]
    simp only [fieldF, add_sub_cancel]
    rw [← hfix]
theorem wrong_field_majorant (n : GrowNums) {t D : ℝ≥0} (ht0 : 0 < t) (ht : t < n.w) (htest : growStep n t D ≤ D) {e : ℝ} {ω₀ : ℂ} {Y₀ E₀ : S ρ} {δ : V →L[ℂ] ℂ}
    {L : V →L[ℂ] S ρ} (hF : FMaj (fieldF e ω₀ Y₀ E₀ δ L) (stepPhi n) t) (hb : BallContr e ω₀ Y₀ E₀ δ L t) : ¬ (HasMaj (fieldD e ω₀ Y₀ E₀ δ L) 0 t (eStar n) ∧ Summable (fun k => eStar n k * (t : ℝ) ^ k) ∧ ∑' k, eStar n k * (t : ℝ) ^ k ≤ (D : ℝ)) := by
  have hstep := grow_test_hyp n ht htest
  simp only [← ENNReal.ofReal_coe_nnreal (p := t), ← ENNReal.ofReal_coe_nnreal (p := D)] at hstep
  have key := fixed_point_majorant (F := fieldF e ω₀ Y₀ E₀ δ L) (d := fieldD e ω₀ Y₀ E₀ δ L) (t := (t : ℝ)) (D := (D : ℝ)) (by exact_mod_cast ht0) D.coe_nonneg hF hstep
    (fun h hh => by
      obtain ⟨ε, q, hq, hmap, hlip, hdε, -⟩ := fieldD_fix hb hh
      exact ⟨ε, q, hq, hmap, hlip, hdε⟩)
    (fun h hh => (fieldD_fix hb hh).choose_spec.choose_spec.2.2.2.2)
  exact key
end Field
section Arith
theorem wrong_cauchy_zero (s s' : ℕ → ℝ) : ¬ (cauchy s s' 0 = s 0 * s' 0) := by
  simp [cauchy]
theorem wrong_curvSer_zero (c0 Y0 Z0 G0 ρ ϑ XA : ℝ) (e : ℕ → ℝ) : ¬ (curvSer c0 Y0 Z0 G0 ρ ϑ XA e 0 = XA * G0) := by
  simp [curvSer, kSer, gSer, cauchy_zero]
theorem wrong_curvSer_sum_le {c0 Y0 Z0 G0 ρ ϑ XA t D : ℝ} {e : ℕ → ℝ} (hc0 : 0 ≤ c0) (hY0 : 0 ≤ Y0) (hZ0 : 0 ≤ Z0) (hρ : 0 < ρ) (hϑ : 0 ≤ ϑ) (hXA : 0 ≤ XA)
    (ht : 0 < t) (hϑt : ϑ * t < 1) (he : ∀ k, 0 ≤ e k) (hes : Summable (fun k => e k * t ^ k)) (hD : ∑' k, e k * t ^ k ≤ D) : ¬ (Summable (fun k => curvSer c0 Y0 Z0 G0 ρ ϑ XA e k * t ^ k) ∧
      ∑' k, curvSer c0 Y0 Z0 G0 ρ ϑ XA e k * t ^ k ≤ XA * ((1 - ϑ * t)⁻¹ * growG c0 Y0 Z0 G0 ρ ϑ t D)) := by
  have hk0 : 0 < 1 - ϑ * t := by linarith
  have hkk : 0 ≤ (1 - ϑ * t)⁻¹ := inv_nonneg.2 hk0.le
  have hC := cSer_sum (c0 := c0) (ρ := ρ) he hρ.le ht hes
  have hY := ySer_sum (t := t) Y0
  have hW := hasSum_cauchy hC.summable hY.summable
  rw [hC.tsum_eq, hY.tsum_eq] at hW
  have hZ := zSer_sum (Z0 := Z0) (ρ := ρ) hϑ ht hϑt hW.summable
  rw [hW.tsum_eq] at hZ
  have hG := gSer_sum (G0 := G0) hC.summable hZ.summable
  rw [hC.tsum_eq, hZ.tsum_eq] at hG
  have hK := kSer_sum (XA := XA) hϑ ht hϑt hG.summable
  rw [hG.tsum_eq] at hK
  refine ⟨hK.summable, ?_⟩
  unfold curvSer
  rw [hK.tsum_eq]
  -- the numbers
  have hc00 : c0 ≤ cSer c0 ρ e 0 := cSer_zero_ge hc0 he hρ.le ht hes
  have hw0 : cauchy (cSer c0 ρ e) (ySer Y0) 0 = cSer c0 ρ e 0 * Y0 := by rw [cauchy_zero]; simp [ySer]
  have hz0 : zSer Z0 ρ ϑ (cauchy (cSer c0 ρ e) (ySer Y0)) 0 = Z0 := by simp [zSer, cauchy_zero]
  rw [hw0] at hZ
  rw [hw0, hz0]
  have hSC : c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) ≤ c0 * Real.exp (ρ * D / 2) := by
    refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) hc0
    nlinarith
  have hSC0 : 0 ≤ c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) := by positivity
  have hcg : ∀ k, 0 ≤ cSer c0 ρ e k := fun k => by
    unfold cSer
    refine cauchy_nonneg (fun j => by split_ifs <;> simp [hc0]) (fun j => ?_) k
    unfold expMaj
    exact tsum_nonneg fun n => mul_nonneg (by positivity) (cpow_nonneg (fun i => mul_nonneg (by positivity) (he i)) n j)
  have hyg : ∀ k, 0 ≤ ySer Y0 k := fun k => by unfold ySer; split_ifs <;> simp [hY0]
  have hwg : ∀ k, 0 ≤ cauchy (cSer c0 ρ e) (ySer Y0) k := fun k => cauchy_nonneg hcg hyg k
  have hzg : ∀ k, 0 ≤ zSer Z0 ρ ϑ (cauchy (cSer c0 ρ e) (ySer Y0)) k := fun k => by
    unfold zSer
    refine cauchy_nonneg (fun j => pow_nonneg hϑ j) (fun j => ?_) k
    split_ifs
    · exact hZ0
    · exact mul_nonneg (by positivity) (hwg j)
  have hSZ0 : 0 ≤ (1 - ϑ * t)⁻¹ * (Z0 + 1 / ρ * (c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) * (Y0 + t) - cSer c0 ρ e 0 * Y0)) := by
    rw [← hZ.tsum_eq]
    exact tsum_nonneg fun k => mul_nonneg (hzg k) (by positivity)
  have hSZ : (1 - ϑ * t)⁻¹ * (Z0 + 1 / ρ * (c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) * (Y0 + t) - cSer c0 ρ e 0 * Y0)) ≤
      (1 - ϑ * t)⁻¹ * (Z0 + (c0 * (Real.exp (ρ * D / 2) * (Y0 + t) - Y0)) / ρ) := by
    refine mul_le_mul_of_nonneg_left ?_ hkk
    have h1 : c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) * (Y0 + t) - cSer c0 ρ e 0 * Y0 ≤ c0 * (Real.exp (ρ * D / 2) * (Y0 + t) - Y0) := by
      nlinarith [mul_le_mul_of_nonneg_right hSC (by positivity : 0 ≤ Y0 + t), mul_le_mul_of_nonneg_right hc00 hY0]
    have : (c0 * (Real.exp (ρ * D / 2) * (Y0 + t) - Y0)) / ρ = 1 / ρ * (c0 * (Real.exp (ρ * D / 2) * (Y0 + t) - Y0)) := by ring
    rw [this]
    have := mul_le_mul_of_nonneg_left h1 (by positivity : (0 : ℝ) ≤ 1 / ρ)
    linarith
  have hgg : G0 + (c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) * ((1 - ϑ * t)⁻¹ * (Z0 + 1 / ρ * (c0 * Real.exp (ρ / 2 * ∑' k, e k * t ^ k) * (Y0 + t) - cSer c0 ρ e 0 * Y0))) - cSer c0 ρ e 0 * Z0) ≤
      growG c0 Y0 Z0 G0 ρ ϑ t D := by
    unfold growG
    have h1 := mul_le_mul hSC hSZ hSZ0 (by positivity)
    nlinarith [mul_le_mul_of_nonneg_right hc00 hZ0]
  exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hgg hkk) hXA
end Arith
section Assembly
variable {ρ : ℝ} [Fact (0 < ρ)]
open DSS.NKHypCurv
theorem wrong_norm_omegaL_le : ¬ (‖omegaL ρ‖ ≤ 1) := by
  refine ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun h => ?_
  simp only [omegaL, ContinuousLinearMap.comp_apply, ContinuousLinearMap.coe_snd', ContinuousLinearEquiv.coe_coe, one_mul]
  rw [norm_XP]
  linarith [norm_nonneg (thetaX ρ h).1]
theorem wrong_norm_yL_le : ¬ (‖yL ρ‖ ≤ 1) := by
  refine ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun h => ?_
  simp only [yL, ContinuousLinearMap.comp_apply, ContinuousLinearMap.coe_fst', ContinuousLinearEquiv.coe_coe, one_mul]
  rw [norm_XP]
  linarith [norm_nonneg (thetaX ρ h).2]
end Assembly
section Main
variable {ρ : ℝ} [Fact (0 < ρ)]
open DSS.NKHypCurv
theorem wrong_hasMaj_gK (n : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (ht0 : 0 < t) (ht : t < n.w) (htest : growStep n t D ≤ D) (e : ℝ) (Xs : XP ρ →L[ℂ] XP ρ) (x₀ : XP ρ) {ω : ℝ}
    (hω : ω ≠ 0) (hωc : (thetaX ρ x₀).2 = (ω : ℂ)) (hwω : (n.w : ℝ) ≤ |ω|) {Y₀ E₀ : S ρ} (hY₀ : (thetaX ρ x₀).1 = Y₀) (hE₀ : E₀ = Efix ρ e (ω : ℂ) Y₀)
    {XA : ℝ} (hXA0 : 0 ≤ XA) (hXA : ‖(kInj ρ Xs).comp (Aop ρ 0 e (ω : ℂ))‖ ≤ XA)
    (hF : FMaj (fieldF e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ)) (stepPhi n) t) (hb : BallContr e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t)
    (hY : ‖Y₀‖ ≤ n.Y) (hc : ‖cOf ρ E₀‖ ≤ n.c) (hZ : ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.Z) (hG : ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ (Gn : ℝ)) : ¬ ((∃ p : FormalMultilinearSeries ℂ (XP ρ) (XP ρ), (∀ k, ‖p k‖ ≤ curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) k) ∧
      ∀ h : XP ρ, ‖h‖ < t → HasSum (fun k => p k fun _ => h) (gKe ρ e Xs (x₀ + h))) ∧
    Summable (fun k => curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) k * (t : ℝ) ^ k) ∧
    ∑' k, curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) k * (t : ℝ) ^ k ≤
      XA * ((1 - 1 / n.w * (t : ℝ))⁻¹ * growG n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) t D) ∧
    curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) 0 = XA * (Gn : ℝ)) := by
  have hρ : 0 < ρ := Fact.out
  have hw0 : (0 : ℝ) < n.w := by exact_mod_cast n.hw
  have htw : (t : ℝ) < n.w := by exact_mod_cast ht
  have ht0' : (0 : ℝ) < t := by exact_mod_cast ht0
  have hϑ0 : (0 : ℝ) ≤ 1 / n.w := by positivity
  have hϑt : 1 / (n.w : ℝ) * t < 1 := by
    rw [one_div, inv_mul_lt_iff₀ hw0]; simpa using htw
  have hϑω : 1 / |ω| ≤ 1 / (n.w : ℝ) := one_div_le_one_div_of_le hw0 hwω
  have hcn0 : (0 : ℝ) ≤ n.c := n.c.coe_nonneg
  have hYn0 : (0 : ℝ) ≤ n.Y := n.Y.coe_nonneg
  have hZn0 : (0 : ℝ) ≤ n.Z := n.Z.coe_nonneg
  -- the field
  obtain ⟨hdm, hes, hesum⟩ := field_majorant n ht0 ht htest hF hb
  have he0 : ∀ k, 0 ≤ eStar n k := by
    obtain ⟨p, hp, -⟩ := hdm
    exact fun k => (norm_nonneg _).trans (hp k)
  have hd0 : fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0 = 0 := by
    simp [fieldD, hE₀]
  -- the pieces
  have hcM := hasMaj_cfun hc hdm ht0' hes
  have hYM := hasMaj_yfun hY (yL ρ) norm_yL_le (t : ℝ)
  have hCsum := cSer_sum (c0 := (n.c : ℝ)) (ρ := ρ) he0 hρ.le ht0' hes
  have hYsum := ySer_sum (t := (t : ℝ)) (n.Y : ℝ)
  have hWM := hasMaj_mul hcM hYM hCsum.summable hYsum.summable
  have hWsum := hasSum_cauchy hCsum.summable hYsum.summable
  have hZ0 : ‖Bop ρ 0 (ω : ℂ) (cOf ρ (E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0) * (Y₀ + yL ρ 0))‖ ≤ n.Z := by
    simpa [hd0, Zof, Wof] using hZ
  have hZM := hasMaj_zfun hω hϑω ht0' hϑt (omegaL ρ) norm_omegaL_le hWM hWsum.summable hZ0
  have hZsum := zSer_sum (Z0 := (n.Z : ℝ)) (ρ := ρ) hϑ0 ht0' hϑt hWsum.summable
  have hG0 : ‖cOf ρ (E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0) *
      Bop ρ 0 ((ω : ℂ) + omegaL ρ 0) (cOf ρ (E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0) * (Y₀ + yL ρ 0))‖ ≤ (Gn : ℝ) := by
    simpa [hd0, Gof, Zof, Wof] using hG
  have hGM := hasMaj_gfun ht0' hcM hZM hCsum.summable hZsum.summable hG0
  have hGsum := gSer_sum (G0 := ((Gn : ℝ) : ℝ)) hCsum.summable hZsum.summable
  obtain ⟨p, hp, hpf⟩ := hasMaj_kfun e hω hϑω ht0' hϑt (omegaL ρ) norm_omegaL_le hGM hGsum.summable (kInj ρ Xs) hXA
  have hsum := curvSer_sum_le (c0 := (n.c : ℝ)) (Y0 := (n.Y : ℝ)) (Z0 := (n.Z : ℝ)) (G0 := ((Gn : ℝ) : ℝ)) (ρ := ρ) (ϑ := 1 / (n.w : ℝ)) (XA := XA) (t := (t : ℝ)) (D := (D : ℝ))
    hcn0 hYn0 hZn0 hρ hϑ0 hXA0 ht0' hϑt he0 hes hesum
  refine ⟨⟨p, hp, fun h hh => ?_⟩, hsum.1, hsum.2, curvSer_zero _ _ _ _ _ _ _ _⟩
  have := hpf h hh
  have hθ : thetaX ρ (x₀ + h) = (Y₀ + yL ρ h, (ω : ℂ) + omegaL ρ h) := by
    rw [map_add, ← hY₀, ← hωc]; rfl
  have hE : Efix ρ e ((ω : ℂ) + omegaL ρ h) (Y₀ + yL ρ h) = E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) h := by
    simp [fieldD]
  convert this using 2
  simp only [gKe, hθ, Kt, Gof, Zof, Wof, hE, kInj, ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply, ContinuousLinearEquiv.coe_coe]
end Main
section Final
open Metric Set DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_hcurv_of_nodes3 (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    {r₂ : ℝ} (hr₂ : (n.r : ℝ) < r₂) (hr₂R : r₂ < n.R') (hr₂w : r₂ < n.fld.wlow)
    (g : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (htr : (t : ℝ) = r₂) (ht : t < g.w) (hgw : (g.w : ℝ) = n.fld.wlow) (htest : growStep g t D ≤ D)
    {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hnode : ∀ s : ℝ, |s| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      (g.w : ℝ) ≤ |ω| → ∃ Y₀ E₀ : S ρ, (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).1 = Y₀ ∧ E₀ = Efix ρ (n.c + n.h * s) (ω : ℂ) Y₀ ∧
        ‖(kInj ρ (XhP n.K' (blockCo n.J n.M) Mat (s : ℂ))).comp (Aop ρ 0 (n.c + n.h * s) (ω : ℂ))‖ ≤ XA ∧
        FMaj (fieldF (n.c + n.h * s) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ)) (stepPhi g) t ∧ BallContr (n.c + n.h * s) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t ∧
        ‖Y₀‖ ≤ g.Y ∧ ‖cOf ρ E₀‖ ≤ g.c ∧ ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ g.Z ∧ ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ Gn)
    {Sup s0 s1 : ℝ} (hSup : XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup) (hs0 : s0 ≤ XA * Gn)
    (hs1 : s1 ≤ curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) 1)
    (harith : 2 * (Sup - s0 - r₂ * s1) / (r₂ - n.r) ^ 2 ≤ n.C) : ¬ (∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖) := by
  have hρ : 0 < ρ := Fact.out
  have ht0 : 0 < t := by
    have : (0 : ℝ) < t := by rw [htr]; exact lt_of_le_of_lt hr0 hr₂
    exact_mod_cast this
  have hdata : ∀ s : ℝ, |s| ≤ 1 → ∃ ω : ℝ, ω ≠ 0 ∧ (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) ∧ (g.w : ℝ) ≤ |ω| ∧
      (∃ p : FormalMultilinearSeries ℂ (XP ρ) (XP ρ), (∀ k, ‖p k‖ ≤ curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) k) ∧
        ∀ h : XP ρ, ‖h‖ < t → HasSum (fun k => p k fun _ => h) (gK n Mat s ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) + h))) ∧
      Summable (fun k => curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) k * (t : ℝ) ^ k) ∧
      ∑' k, curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) k * (t : ℝ) ^ k ≤ XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) := by
    intro s hs
    obtain ⟨ω, hω0, hωw, hωc, -⟩ := reach_at n hn hr0 cx nd homegas hynorm hwnorm hy hw hok hr₂R hr₂w s hs
    have hwω : (g.w : ℝ) ≤ |ω| := by rw [hgw]; exact hωw
    obtain ⟨Y₀, E₀, hY₀, hE₀, hXA, hF, hb, hY, hc, hZ, hG⟩ := hnode s hs ω hω0 hωc hwω
    have := hasMaj_gK g Gn ht0 ht htest (n.c + n.h * s) (XhP n.K' (blockCo n.J n.M) Mat (s : ℂ)) ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)
      hω0 hωc hwω hY₀ hE₀ hXA0 hXA hF hb hY hc hZ hG
    exact ⟨ω, hω0, hωc, hwω, this.1, this.2.1, this.2.2.1⟩
  obtain ⟨ω0, -, -, -, -, hsum0, hS0⟩ := hdata 0 (by simp)
  have hS1 := hS0.trans hSup
  rw [htr] at hsum0 hS1
  refine hcurv_of_majorant n hn hr0 cx Mat nd homegas hynorm hwnorm hy hw hok hr₂ hr₂R hr₂w (curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g)) hsum0
    hS1 (by rw [curvSer_zero]; exact hs0) hs1 (fun s hs => ?_) harith
  obtain ⟨ω, -, -, -, ⟨p, hp, hpf⟩, -, -⟩ := hdata s hs
  exact ⟨p, hp, fun h hh => hpf h (by rw [htr]; exact hh)⟩
end Final
end DSS.NKHypCurv3

