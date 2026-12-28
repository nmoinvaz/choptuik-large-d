import DSS.NKMajorant

/-!
# The fixed point of `E = Φ(X, E)` has the majorant of the series (`nk_point.py` `grow`; #1329, leancurv3, proof/FORMAL.md row 123)

`NKMajorant.implicit_series` (row 121) gives the least power series solution `e = supS (iterE φ)` of `E = Φ(X, E)` with `Φ(t, d) = Σ φᵢⱼ tⁱ dʲ`, `φᵢⱼ ∈ [0, ∞]`, and `Σ eₖ tᵏ ≤ D` when `Φ(t, D) ≤ D`.
This file shows that the FIELD, the fixed point of a contraction in a complete normed commutative algebra `A`, has that series as a majorant (`HasMaj`, row 120).

* `FMaj F φ t` (**hypothesis, a definition of what "`F` is built from the rules of row 120 with the majorant `Φ`" means**): for functions `a`, `b : V → A` that have majorants `e'  ≤ e` on `‖h‖ < t`
  (`HasMaj`, at the center `0` of the increments `h`), and with `a − b` majorized by `e − e'`, `h ↦ F h (a h)` has the majorant `TE φ e`, and `h ↦ F h (a h) − F h (b h)` has `TE φ e − TE φ e'`
  (for `F h a = a * a` this is `a² − b² = (a − b)(a + b)`, with `e² − e'² = (e − e')(e + e')`; the sums, products, powers, exp and the linear maps of row 120 all have this form). `FMaj` is not proved
  here for the field's `F`: item 3 names it as a hypothesis.
* `fixed_point_majorant`: let `d` satisfy `d h = F h (d h)` for `‖h‖ < t`, `‖d h‖ ≤ ε`, and let `F h` map the ball `‖a‖ ≤ ε` into itself and be `q`-Lipschitz there (`q < 1`, `ε` and `q` may depend on `h`; the
  contraction of `FieldContr`; the iterates stay in the ball, so `D ≤ ε` is not needed), and `Φ(t, D) ≤ D`. Then `d` has the majorant `supS (iterE φ)` on `‖h‖ < t`, whose sum at `t` is at most `D`. The iterates `d₀ = 0`, `d_{m+1}(h) = F h (d_m h)` have the majorants `iterE φ m`
  and the differences `d_{m+1} − d_m` have `iterE φ (m+1) − iterE φ m` (the sums telescope, so the `k`-linear parts are Cauchy: `hasMaj_tsum` over `m`), and the limit is `d` by the contraction.
  What the file does not show: that the field's `F` has `FMaj` (the form of `grow`'s step: `NKMajorantGrow.lean` for the scalar series).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKMajorantFix

open Finset DSS.NKMajorant
open scoped ENNReal

/-- The real parts of the coefficients of a sequence in `[0, ∞]`. -/
noncomputable def re (e : Sq) : ℕ → ℝ := fun k => (e k).toReal

section Main

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]

/-- **`F` is majorized by `Φ`** (a hypothesis on `F`, see the file's docstring): the rules of row 120 applied to `F h (a h)` and to `F h (a h) − F h (b h)`. -/
structure FMaj (F : V → A → A) (φ : ℕ × ℕ → ℝ≥0∞) (t : ℝ) : Prop where
  val : ∀ (a : V → A) (e : Sq), wE (ENNReal.ofReal t) e ≠ ⊤ → HasMaj a 0 t (re e) → HasMaj (fun h => F h (a h)) 0 t (re (TE φ e))
  diff : ∀ (a b : V → A) (e e' : Sq), e' ≤ e → wE (ENNReal.ofReal t) e ≠ ⊤ → HasMaj a 0 t (re e) → HasMaj b 0 t (re e') →
    HasMaj (fun h => a h - b h) 0 t (fun k => re e k - re e' k) →
    HasMaj (fun h => F h (a h) - F h (b h)) 0 t (fun k => re (TE φ e) k - re (TE φ e') k)


/-- The coefficients of `Φ(t, d) = d`. -/
noncomputable def phiId : ℕ × ℕ → ℝ≥0∞ := fun ij => if ij = (0, 1) then 1 else 0

/-- The coefficients of `Φ(t, d) = Σᵢ sᵢ tⁱ` (no `d`). -/
noncomputable def phiConst (s : ℕ → ℝ) : ℕ × ℕ → ℝ≥0∞ := fun ij => if ij.2 = 0 then ENNReal.ofReal (s ij.1) else 0

/-- **`FMaj` is not empty (1).** `F h a = a` is majorized by `Φ(t, d) = d`. -/
theorem fmaj_id (t : ℝ) : FMaj (fun (_ : V) (a : A) => a) phiId t := by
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

/-- **`FMaj` is not empty (2).** `F h a = g h` with `HasMaj g 0 t s` is majorized by `Φ(t, d) = Σ sᵢ tⁱ`. -/
theorem fmaj_const {g : V → A} {t : ℝ} {s : ℕ → ℝ} (hg : HasMaj g 0 t s) : FMaj (fun (h : V) (_ : A) => g h) (phiConst s) t := by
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

/-- The iterates `d₀ = 0`, `d_{m+1}(h) = F h (d_m h)`. -/
def dIt (F : V → A → A) : ℕ → V → A
  | 0 => fun _ => 0
  | m + 1 => fun h => F h (dIt F m h)

/-- A sequence in `[0, ∞]` whose sum at `t > 0` is finite has finite entries, and its real parts are summable with the sum of the real parts. -/
theorem re_summable {e : Sq} {t : ℝ} (ht : 0 < t) (he : wE (ENNReal.ofReal t) e ≠ ⊤) :
    (∀ k, e k ≠ ⊤) ∧ Summable (fun k => re e k * t ^ k) ∧ ∑' k, re e k * t ^ k = (wE (ENNReal.ofReal t) e).toReal := by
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

/-- A function with the majorant `s` on `‖h‖ < t` has `‖g h‖ ≤ Σ sₖ tᵏ` there. -/
theorem norm_le_of_hasMaj {g : V → A} {t : ℝ} {s : ℕ → ℝ} (hg : HasMaj g 0 t s) (hs : Summable (fun k => s k * t ^ k)) {h : V} (hh : ‖h‖ < t) :
    ‖g h‖ ≤ ∑' k, s k * t ^ k := by
  obtain ⟨p, hp, hpf⟩ := hg
  have h1 := hpf h hh
  rw [zero_add] at h1
  have ht0 : 0 ≤ t := (norm_nonneg h).trans hh.le
  refine h1.norm_le_of_bounded hs.hasSum fun k => ?_
  have := norm_diag_le (p k) h
  refine this.trans ?_
  have hsk : 0 ≤ ‖p k‖ := norm_nonneg _
  calc ‖p k‖ * ‖h‖ ^ k ≤ s k * t ^ k := mul_le_mul (hp k) (pow_le_pow_left₀ (norm_nonneg h) hh.le k) (pow_nonneg (norm_nonneg h) k) ((norm_nonneg _).trans (hp k))

/-- **Item 1.** The fixed point of the contraction `F h` has the majorant of the least series solution of `E = Φ(X, E)`. -/
theorem fixed_point_majorant {F : V → A → A} {φ : ℕ × ℕ → ℝ≥0∞} {t D : ℝ} (ht : 0 < t) (hD : 0 ≤ D) (hF : FMaj F φ t)
    (hstep : ∑' ij : ℕ × ℕ, φ ij * (ENNReal.ofReal t ^ ij.1 * ENNReal.ofReal D ^ ij.2) ≤ ENNReal.ofReal D)
    {d : V → A}
    (hcon : ∀ h : V, ‖h‖ < t → ∃ (ε : ℝ) (q : NNReal), q < 1 ∧ Set.MapsTo (F h) (Metric.closedBall 0 ε) (Metric.closedBall 0 ε) ∧
      LipschitzOnWith q (F h) (Metric.closedBall 0 ε) ∧ ‖d h‖ ≤ ε)
    (hfix : ∀ h : V, ‖h‖ < t → d h = F h (d h)) :
    HasMaj d 0 t (re (supS (iterE φ))) ∧ Summable (fun k => re (supS (iterE φ)) k * t ^ k) ∧ ∑' k, re (supS (iterE φ)) k * t ^ k ≤ D := by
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
