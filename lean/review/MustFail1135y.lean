import DSS

/-!
#1135: 31 mutated statements under the proof scripts of the true ones in `DSS/Proposition1Proj.lean` (row 6 of
proof/FORMAL.md: def:Mmodel's per-product projection; the controls are not copied). This file must NOT compile. From
`lean/`:

    lake env lean review/MustFail1135y.lean      -- exit 1, with 48 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names (e^{iθ} = `AddMonoidAlgebra.single 1 1`, TP = `AddMonoidAlgebra ℂ ℤ`). Made by the scratch script
`mkmustfail1135y.py`, which copies each true theorem and changes only its statement.
-/

namespace DSS.Proposition1.HS

open Finset Polynomial

noncomputable section

variable {𝕜 R : Type*} [Field 𝕜] [CommRing R] [Algebra 𝕜 R]
variable {H : ZMod 2 → Submodule 𝕜 R} {h : ZMod 2}


/-- Class h + 1 in place of h: false at 𝕜 = ℂ, R = TP, H = Htp, h = 1, f the constant series e^{iθ} and g = 0, whose
coefficient e^{iθ} is odd. -/
theorem wrong_add {f g : PS R} (hf : HS H h f) (hg : HS H h g) : HS H (h + 1) (f + g) := fun k j => by
  rw [map_add, coeff_add]; exact (H h).add_mem (hf k j) (hg k j)

/-- Class h + 1 in place of h: false at R = TP, H = Htp, h = 1, f = e^{iθ} and g = 0. -/
theorem wrong_sub {f g : PS R} (hf : HS H h f) (hg : HS H h g) : HS H (h + 1) (f - g) := fun k j => by
  rw [map_sub, coeff_sub]; exact (H h).sub_mem (hf k j) (hg k j)

/-- Class h + 1 in place of h: false at R = TP, H = Htp, h = 1, a = 1 and f = e^{iθ}. -/
theorem wrong_smul {f : PS R} (hf : HS H h f) (a : 𝕜) : HS H (h + 1) (a • f) := fun k j => by
  rw [PowerSeries.coeff_smul, coeff_smul]; exact (H h).smul_mem a (hf k j)

/-- Class a in place of a + b: false at R = TP, H = Htp, a = b = h = 1 and f = g = e^{iθ}, whose product e^{2iθ} is
even. -/
theorem wrong_mul (hG : Grading H) {a b : ZMod 2} {f g : PS R} (hf : HS H a f) (hg : HS H b g)
    (e : a = h := by decide) : HS H h (f * g) := fun k j => by
  rw [PowerSeries.coeff_mul, Polynomial.finsetSum_coeff]
  refine Submodule.sum_mem _ fun x _ => ?_
  rw [Polynomial.coeff_mul]
  refine Submodule.sum_mem _ fun y _ => ?_
  rw [← e]; exact hG.mul_mem a b _ _ (hf x.1 y.1) (hg x.2 y.2)

/-- Class h + 1 in place of h: false at R = TP, H = Htp, h = 1 and f the constant series x e^{iθ}, which x∂_x fixes. -/
theorem wrong_xd {f : PS R} (hf : HS H h f) : HS H (h + 1) (DSS.Proposition1.xd f) := fun k j => by
  rw [DSS.Proposition1.xd, coeff_cw, xDa_apply, coeff_xD]; exact nsmul_mem (hf k j) j

/-- Class 1 in place of 0: false at R = TP, H = Htp, where 1 = e^{0iθ} is even. -/
theorem wrong_one (hG : Grading H) : HS H 1 (1 : PS R) := fun k j => by
  rw [PowerSeries.coeff_one]
  split_ifs
  · rw [Polynomial.coeff_one]
    split_ifs
    · exact hG.one_mem
    · exact (H 0).zero_mem
  · rw [Polynomial.coeff_zero]; exact (H 0).zero_mem

/-- Class h + 1 in place of h: false at R = TP, H = Htp, h = 1 and g_k = e^{iθ} for every k. -/
theorem wrong_mk {g : ℕ → R[X]} (hg : ∀ k j, (g k).coeff j ∈ H h) : HS H (h + 1) (PowerSeries.mk g) := fun k j => by
  rw [PowerSeries.coeff_mk]; exact hg k j

/-- Class h + 1 in place of h: false at R = TP, H = Htp, h = 1, L = PM1 1 and f = e^{iθ}, which PM1 1 fixes. -/
theorem wrong_cwm_into {L : R →ₗ[𝕜] R} (hL : ∀ r, L r ∈ H h) (f : PS R) : HS H (h + 1) (cwm L f) := fun k j => by
  rw [cwm, coeff_cw, mapA_apply, coeff_mapL]; exact hL _

end

end DSS.Proposition1.HS

namespace DSS.Proposition1

open Finset Polynomial

noncomputable section

variable {𝕜 R : Type*} [Field 𝕜] [CommRing R] [Algebra 𝕜 R]


/-- f in the other class: false at R = TP, H = Htp, h = 0, L = PM 1 and L' = PM0 1 (equal on the even harmonics) and the
odd f = e^{iθ}, where PM 1 gives e^{iθ} and PM0 1 gives 0. -/
theorem wrong_cwm_congr {H : ZMod 2 → Submodule 𝕜 R} {h : ZMod 2} {L L' : R →ₗ[𝕜] R} (hL : ∀ r ∈ H h, L r = L' r)
    {f : PS R} (hf : HS H (h + 1) f) : cwm L f = cwm L' f := by
  ext k j
  rw [cwm, cwm, coeff_cw, coeff_cw, mapA_apply, mapA_apply, coeff_mapL, coeff_mapL]
  exact hL _ (hf k j)

end

end DSS.Proposition1

namespace DSS.Proposition1.Data

open Finset Polynomial

noncomputable section


/-- 2 in place of 1: false at z = 1, since 2 = 0 in ℤ/2. -/
theorem wrong_zmod2_cases (z : ZMod 2) : z = 0 ∨ z = 2 := by
  revert z; decide

end

end DSS.Proposition1.Data

namespace DSS.Proposition1.Data.Split

open Finset Polynomial

noncomputable section

variable {𝕜 R : Type*} [Field 𝕜] [CommRing R] [Algebra 𝕜 R]
variable {A : Data 𝕜 R} {H : ZMod 2 → Submodule 𝕜 R} {P0 P1 : R →ₗ[𝕜] R}


/-- Class a + 1 in place of a: false at `tp_split`'s data with M = 1, F = K = 0, a = 1 and r = e^{iθ}, which P_1 fixes.
-/
theorem wrong_P_mem (hS : A.Split H P0 P1) (a : ZMod 2) (r : R) (hr : r ∈ H a) : A.P r ∈ H (a + 1) := by
  rcases zmod2_cases a with rfl | rfl
  · rw [hS.P_eq0 r hr]; exact hS.P0_mem r
  · rw [hS.P_eq1 r hr]; exact hS.P1_mem r

/-- Class 0 in place of 1: false at `tp_split`'s data with M = 1, F = e^{iθ}. -/
theorem wrong_F_mem (hS : A.Split H P0 P1) : A.F ∈ H 0 := by
  have := hS.P1_mem A.F; rwa [hS.F_fix] at this

/-- Class 0 in place of 1: false at `tp_split`'s data with M = 1, K_k = e^{iθ} for every k, at k = 0. -/
theorem wrong_K_mem (hS : A.Split H P0 P1) (k : ℕ) : A.K (k + 1) ∈ H 0 := by
  have := hS.P1_mem (A.K (k + 1)); rwa [hS.K_fix] at this

/-- The classes exchanged: false at `tp_split`'s data with M = 1, F = K = 0, since 1 = e^{0iθ} is not odd. -/
theorem wrong_good (hS : A.Split H P0 P1) : A.Good (fun z => H (z + 1)) :=
  ⟨hS.grading, hS.d_mem, hS.P_mem, hS.F_mem, hS.K_mem⟩

/-- P0 and P1 exchanged: false at `tp_split`'s data with M = 1, F = K = 0, r0 = 1 and r1 = e^{iθ}, where P_1(1 + e^{iθ})
= 1 + e^{iθ} and P1 1 + P0 e^{iθ} = 0. -/
theorem wrong_P_add (hS : A.Split H P0 P1) {r0 r1 : R} (h0 : r0 ∈ H 0) (h1 : r1 ∈ H 1) :
    A.P (r0 + r1) = P1 r0 + P0 r1 := by
  rw [map_add, hS.P_eq0 r0 h0, hS.P_eq1 r1 h1]

/-- The even part P0 in place of P: false at `tp_split`'s data with M = 1, F = e^{iθ}, K = 0, since P0 e^{iθ} = 0 is not
F. -/
theorem wrong_proj (hS : A.Split H P0 P1) : ({ A with P := P0 } : Data 𝕜 R).Proj where
  idem := LinearMap.ext fun r => by
    obtain ⟨r0, h0, r1, h1, rfl⟩ := hS.decomp r
    rw [LinearMap.comp_apply, hS.P_add h0 h1, hS.P_add (hS.P0_mem r0) (hS.P1_mem r1), hS.P0_idem,
      hS.P1_idem]
  comm := LinearMap.ext fun r => by
    obtain ⟨r0, h0, r1, h1, rfl⟩ := hS.decomp r
    rw [LinearMap.comp_apply, LinearMap.comp_apply, map_add, hS.P_add (hS.d_mem 0 r0 h0) (hS.d_mem 1 r1 h1),
      hS.P_add h0 h1, map_add, hS.P0_comm, hS.P1_comm]
  F_fix := by rw [hS.P_eq1 _ hS.F_mem, hS.F_fix]
  K_fix k := by rw [hS.P_eq1 _ (hS.K_mem k), hS.K_fix]

end

end DSS.Proposition1.Data.Split

namespace DSS.Proposition1.Data

open Finset Polynomial

noncomputable section

variable {𝕜 R : Type*} [Field 𝕜] [CommRing R] [Algebra 𝕜 R]
variable {A : Data 𝕜 R} {H : ZMod 2 → Submodule 𝕜 R} {P0 P1 : R →ₗ[𝕜] R}


/-- P0 and P1 exchanged in the hypothesis: false at A = mdata 1 0 0 0, H = Htp, P0 = PM1 1, P1 = PM0 1 (so the
hypothesis is `tp_split`) and Q with S_0 = e^{iθ} and every other order 0. Each product of EqsMM is then 0 or killed by
its projection, so EqsMM holds; EqsPM's second equation fails, since ε² P_1(P_1(p² + m²)) = ε² e^{2iθ}/2. -/
theorem wrong_eqsMM_iff (hS : A.Split H P1 P0) {Q : Seqs R} (hQ : Par H Q) : A.EqsMM P0 P1 Q ↔ A.EqsPM Q := by
  have hG := hS.grading
  have h1 : HS H 0 (1 : PS R) := HS.one hG
  have hc : HS H 0 Q.cs := h1.sub (HS.mk fun k j => (hQ k j).2.2.1)
  have hb : HS H 0 Q.bs := h1.add (HS.mk fun k j => (hQ k j).2.2.2)
  have hSs : HS H 1 Q.Ss := HS.mk fun k j => (hQ k j).1
  have hDs : HS H 1 Q.Ds := HS.mk fun k j => (hQ k j).2.1
  have hp : HS H 1 (Q.Pf 𝕜) := (hSs.add hDs).smul _
  have hm : HS H 1 (Q.Mf 𝕜) := (hSs.sub hDs).smul _
  have q0 : ∀ {f : PS R}, HS H 0 f → A.pr f = cwm P0 f := fun hf => cwm_congr hS.P_eq0 hf
  have q1 : ∀ {f : PS R}, HS H 1 f → A.pr f = cwm P1 f := fun hf => cwm_congr hS.P_eq1 hf
  have i0 : ∀ f : PS R, HS H 0 (cwm P0 f) := HS.cwm_into hS.P0_mem
  have e1 := q0 (hc.mul hG (hb.sub h1))
  have e2 := q0 ((hp.mul hG hp).add (hm.mul hG hm))
  have e3 := q0 (hb.mul hG (i0 (Q.Pf 𝕜 * Q.Pf 𝕜 + Q.Mf 𝕜 * Q.Mf 𝕜)))
  have e4 := q0 (hb.mul hG (hb.sub h1))
  have e5 := q1 (hc.mul hG hp.xd)
  have e6 := q1 ((i0 (Q.cs * (Q.bs - 1))).mul hG hp)
  have e7 := q1 (hc.mul hG hp)
  have e8 := q1 (hc.mul hG (hp.add hm))
  have e9 := q1 (hc.mul hG hm.xd)
  have e10 := q1 ((i0 (Q.cs * (Q.bs - 1))).mul hG hm)
  have e11 := q1 (hc.mul hG hm)
  unfold EqsPM EqsMM
  rw [e1, e2, e3, e4, e5, e6, e7, e8, e9, e10, e11]

/-- The classes exchanged: false at `tp_split`'s data with M = 1, F = K = 0 and Q with S_0 = e^{iθ} and every other
order 0, which TruncMM's projections fix. -/
theorem wrong_par_of_truncMM (hS : A.Split H P0 P1) {Q : Seqs R} (hT : TruncMM P0 P1 Q) : Par (fun z => H (z + 1)) Q :=
  fun k j => by
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [← (hT k).1, coeff_mapL]; exact hS.P1_mem _
  · rw [← (hT k).2.1, coeff_mapL]; exact hS.P1_mem _
  · rw [← (hT k).2.2.1, coeff_mapL]; exact hS.P0_mem _
  · rw [← (hT k).2.2.2, coeff_mapL]; exact hS.P0_mem _

/-- P0 and P1 exchanged: false at `tp_split`'s data with M = 1, F = K = 0 and Q with S_0 = e^{iθ} and every other order
0: P_1 fixes S_0, PM0 1 does not. -/
theorem wrong_truncMM_iff (hS : A.Split H P0 P1) {Q : Seqs R} (hQ : Par H Q) : TruncMM P1 P0 Q ↔ A.Trunc Q := by
  have key : ∀ (a : ZMod 2) (L : R →ₗ[𝕜] R), (∀ r ∈ H a, A.P r = L r) → ∀ q : R[X],
      (∀ j, q.coeff j ∈ H a) → mapL L q = mapL A.P q := by
    intro a L hL q hq; ext j; rw [coeff_mapL, coeff_mapL, hL _ (hq j)]
  have eS : ∀ k, mapL P1 (Q.S k) = mapL A.P (Q.S k) := fun k => key 1 P1 hS.P_eq1 _ fun j => (hQ k j).1
  have eD : ∀ k, mapL P1 (Q.D k) = mapL A.P (Q.D k) := fun k => key 1 P1 hS.P_eq1 _ fun j => (hQ k j).2.1
  have eG : ∀ k, mapL P0 (Q.G k) = mapL A.P (Q.G k) := fun k => key 0 P0 hS.P_eq0 _ fun j => (hQ k j).2.2.1
  have eB : ∀ k, mapL P0 (Q.B k) = mapL A.P (Q.B k) := fun k => key 0 P0 hS.P_eq0 _ fun j => (hQ k j).2.2.2
  unfold TruncMM Trunc
  simp only [eS, eD, eG, eB]

/-- ¬EqsPM in place of EqsPM: false at `tp_split`'s data with M = 1, F = e^{iθ}, K = 0, ω = 0 and Q the bare ansatz (D_0
= 2xe^{iθ}, every other order 0): it is truncated and has the structure, and its p equation's residual εxe^{iθ} is not
zero, so the right side holds and the left does not. -/
theorem wrong_solMM_iff [CharZero 𝕜] (hS : A.Split H P0 P1) (Q : Seqs R) :
    A.SolMM P0 P1 Q ↔ A.Ansatz Q ∧ A.Trunc Q ∧ A.Struct Q ∧ ¬ A.EqsPM Q := by
  constructor
  · rintro ⟨h1, h2, h3, h4⟩
    have hQ := par_of_truncMM hS h2
    exact ⟨h1, (truncMM_iff hS hQ).1 h2, h3, (eqsMM_iff hS hQ).1 h4⟩
  · rintro ⟨h1, h2, h3, h4⟩
    have hsol : A.Sol Q := ⟨h1, h2, (A.eqs_iff_PM Q).2 h4, h3⟩
    have hQ : Par H Q := fun k j => A.sol_harm hS.proj hS.good hsol k j
    exact ⟨h1, (truncMM_iff hS hQ).2 h2, h3, (eqsMM_iff hS hQ).2 h4⟩

/-- P0 and P1 exchanged: false at `tp_split`'s data with M = 1, F = e^{iθ}, K = 0, ω = 0 and Q the solution of
`lemmaB1M`, whose D_0 = 2xe^{iθ} PM0 1 does not fix. -/
theorem wrong_solMM_iff_sol [CharZero 𝕜] (hS : A.Split H P0 P1) (Q : Seqs R) : A.SolMM P1 P0 Q ↔ A.Sol Q := by
  rw [solMM_iff hS, Sol, A.eqs_iff_PM]
  exact ⟨fun ⟨h1, h2, h3, h4⟩ => ⟨h1, h2, h4, h3⟩, fun ⟨h1, h2, h4, h3⟩ => ⟨h1, h2, h3, h4⟩⟩

/-- P0 and P1 exchanged: false at `tp_split`'s data with M = 1, F = e^{iθ}, K = 0, ω = 0, where no Q solves it: the
ansatz D_0 = 2xe^{iθ} is odd, and PM0 1 does not fix it. -/
theorem wrong_lemmaB1M_MM [CharZero 𝕜] (hS : A.Split H P0 P1) : ∃! Q : Seqs R, A.SolMM P1 P0 Q :=
  (existsUnique_congr (solMM_iff hS)).2 (A.lemmaB1M hS.proj)

end

end DSS.Proposition1.Data

namespace DSS.Proposition1

open Finset Polynomial

noncomputable section


/-- c(ν + 1) in place of c(ν): false at c(ν) = ν, f = e^{iθ}, ν = 1, where the coefficient is 1, not 2. -/
theorem wrong_coeff_fmul (c : ℤ → ℂ) (f : TP) (ν : ℤ) : (fmul c f).coeff ν = c (ν + 1) * f.coeff ν := rfl

/-- −ν in place of ν: false at f = e^{iθ} and g = e^{−iθ}. -/
theorem wrong_tp_ext {f g : TP} (h : ∀ ν, f.coeff ν = g.coeff (-ν)) : f = g :=
  AddMonoidAlgebra.ext (Finsupp.ext h)

/-- Class a + 1 in place of a: false at a = 1 and r = e^{iθ}. -/
theorem wrong_mem_Htp {a : ZMod 2} {r : TP} : r ∈ Htp a ↔ ∀ ν, r.coeff ν ≠ 0 → par ν = a + 1 :=
  forall_congr' fun _ => imp_congr_left Finsupp.mem_support_iff

/-- The classes exchanged: false, since 1 = e^{0iθ} is not odd. -/
theorem wrong_tp_grading : Grading (fun z => Htp (z + 1)) where
  one_mem := SetLike.one_mem_graded Htp
  mul_mem _ _ _ _ hr hs := SetLike.mul_mem_graded hr hs

/-- Class a + 1 in place of a: false at a = 1, c(ν) = 1 for odd ν and 0 for even ν, and r = e^{iθ}. -/
theorem wrong_fmul_mem {c : ℤ → ℂ} {a : ZMod 2} (hc : ∀ ν, c ν ≠ 0 → par ν = a) (r : TP) : fmul c r ∈ Htp (a + 1) :=
  mem_Htp.2 fun ν h => hc ν (left_ne_zero_of_mul (by rwa [coeff_fmul] at h))

/-- 2 in place of 1: false, since 2 = 0 in ℤ/2. -/
theorem wrong_zmod2_ne : (0 : ZMod 2) ≠ 2 := by decide

/-- PM1 (M + 2) in place of PM1 M: false at M = 1, F = K = 0, since P_1 e^{3iθ} = 0 and PM1 3 e^{3iθ} = e^{3iθ}. -/
theorem wrong_tp_split (M : ℕ) {F : TP} {K : ℕ → TP} (ω : ℕ → ℂ) (hF : PM1 M F = F)
    (hK : ∀ k, PM1 M (K (k + 1)) = K (k + 1)) : (mdata M F K ω).Split Htp (PM0 M) (PM1 (M + 2)) where
  grading := tp_grading
  d_mem a r hr := mem_Htp.2 fun ν h => mem_Htp.1 hr ν (right_ne_zero_of_mul (by
    rwa [mdata, dθ, coeff_fmul] at h))
  decomp r := by
    refine ⟨fmul (fun ν => if par ν = 0 then 1 else 0) r, fmul_mem (fun ν h => ?_) r,
      fmul (fun ν => if par ν = 1 then 1 else 0) r, fmul_mem (fun ν h => ?_) r, tp_ext fun ν => ?_⟩
    · by_contra h'; exact h (ite_eq_right h')
    · by_contra h'; exact h (ite_eq_right h')
    · rw [AddMonoidAlgebra.coeff_add, Finsupp.add_apply, coeff_fmul, coeff_fmul]
      rcases Data.zmod2_cases (par ν) with h | h
      · simp [h]
      · simp [h, zmod2_ne.symm]
  P0_mem := fmul_mem fun ν h => by
    by_contra h'; exact h (ite_eq_right fun h'' => h' h''.1)
  P1_mem := fmul_mem fun ν h => by
    by_contra h'; exact h (ite_eq_right fun h'' => h' h''.1)
  P_eq0 r hr := tp_ext fun ν => by
    simp only [mdata, PM, PM0, coeff_fmul]
    by_cases h : r.coeff ν = 0
    · simp [h]
    · simp [mem_Htp.1 hr ν h]
  P_eq1 r hr := tp_ext fun ν => by
    simp only [mdata, PM, PM1, coeff_fmul]
    by_cases h : r.coeff ν = 0
    · simp [h]
    · simp [mem_Htp.1 hr ν h]
  P0_idem r := tp_ext fun ν => by
    simp only [PM0, coeff_fmul]; split_ifs <;> simp
  P1_idem r := tp_ext fun ν => by
    simp only [PM1, coeff_fmul]; split_ifs <;> simp
  P0_comm r := tp_ext fun ν => by simp only [mdata, dθ, PM0, coeff_fmul]; ring
  P1_comm r := tp_ext fun ν => by simp only [mdata, dθ, PM1, coeff_fmul]; ring
  F_fix := hF
  K_fix := hK

/-- PM0 and PM1 exchanged: false at M = 1, F = e^{iθ}, K = 0, ω = 0, where no Q solves it: the ansatz D_0 = 2xe^{iθ} is
odd, and PM0 1 does not fix it. -/
theorem wrong_mmodel_existsUnique (M : ℕ) {F : TP} {K : ℕ → TP} (ω : ℕ → ℂ) (hF : PM1 M F = F)
    (hK : ∀ k, PM1 M (K (k + 1)) = K (k + 1)) : ∃! Q : Seqs TP, (mdata M F K ω).SolMM (PM1 M) (PM0 M) Q :=
  Data.lemmaB1M_MM (tp_split M ω hF hK)

/-- PM0 and PM1 exchanged: false at M = 1, F = e^{iθ}, K = 0, ω = 0 and Q the solution of `lemmaB1M`, whose D_0 =
2xe^{iθ} PM0 1 does not fix. -/
theorem wrong_mmodel_sol_iff (M : ℕ) {F : TP} {K : ℕ → TP} (ω : ℕ → ℂ) (hF : PM1 M F = F)
    (hK : ∀ k, PM1 M (K (k + 1)) = K (k + 1)) (Q : Seqs TP) :
    (mdata M F K ω).SolMM (PM1 M) (PM0 M) Q ↔ (mdata M F K ω).Sol Q :=
  Data.solMM_iff_sol (tp_split M ω hF hK) Q

end

end DSS.Proposition1
