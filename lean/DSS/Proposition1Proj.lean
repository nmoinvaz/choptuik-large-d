import DSS.Proposition1

/-!
# Proposition 1: the per-product projection of def:Mmodel (#1135)

def:Mmodel of paper/math projects each product onto the harmonics of its result: an even product (c(b − 1),
p² + m², b[p² + m²], b(b − 1)) onto the even harmonics |μ| ≤ M + 1, an odd one (c p_x, [c(b − 1)] p, c p, c(p + m)
and their m counterparts) onto the odd harmonics |μ| ≤ M. `DSS/Proposition1.lean` projects every product with one
linear map `P`. This file proves that the two models have the same solutions:

1. `Data.Split`: a ℤ/2 grading `H` of R that `d` keeps and that splits every element into an even and an odd part,
   and maps `P0` into `H 0` and `P1` into `H 1` that agree with `P` there, are idempotent and commute with `d`, with
   `P1` fixing `F` and the `K_k`. Then `P` satisfies `Data.Proj` and `Data.Good` (`Data.Split.proj`,
   `Data.Split.good`).
2. `Data.EqsMM`: def:Mmodel's equations with `P0` on each even product and `P1` on each odd one; `TruncMM`: `P1` fixes
   the S_k and D_k (so p and m) and `P0` the G_k and B_k; `Data.SolMM`: with the ansatz and the structure of
   Proposition 1.
3. `Data.solMM_iff`: under `Split`, the solutions of the per-product model are those of `Data.lemmaB1M`'s
   single-projection model, and so the per-product model has exactly one solution (`Data.lemmaB1M_MM`). The step is
   `cwm_congr`: two maps that agree on a class give the same projection of a series in that class; the harmonic
   content (`Data.sol_harm`) puts every product of a solution in the class of its result.
4. The trigonometric polynomials Σ a_ν e^{iνθ} (`TP = AddMonoidAlgebra ℂ ℤ`), with ∂_θ and P_M as Fourier multipliers
   (`dθ`, `PM`, its even part `PM0` and odd part `PM1`), satisfy `Split` for every `F` and `K_k` with odd harmonics
   |μ| ≤ M (`tp_split`). So def:Mmodel's model, as the paper writes it, has exactly one formal solution with the
   structure of Proposition 1 (`mmodel_existsUnique`), and it is the solution of the single-projection model
   (`mmodel_sol_iff`). No hypothesis on M is used; the paper takes M odd.

Controls, each a mutated statement proved false at one point: `control_cwm_congr` (step 3), `control_grading` and
`control_split` (steps 1 and 4).
-/

namespace DSS.Proposition1

open Finset Polynomial

noncomputable section

variable {𝕜 R : Type*} [Field 𝕜] [CommRing R] [Algebra 𝕜 R]

/-! ## 1. Series whose coefficients lie in one harmonic class -/

/-- Every θ-coefficient of the series (each `x^j` of each order in ε) is in the class `H h`. -/
def HS (H : ZMod 2 → Submodule 𝕜 R) (h : ZMod 2) (f : PS R) : Prop :=
  ∀ k j, (PowerSeries.coeff k f).coeff j ∈ H h

namespace HS

variable {H : ZMod 2 → Submodule 𝕜 R} {h : ZMod 2}

theorem add {f g : PS R} (hf : HS H h f) (hg : HS H h g) : HS H h (f + g) := fun k j => by
  rw [map_add, coeff_add]; exact (H h).add_mem (hf k j) (hg k j)

theorem sub {f g : PS R} (hf : HS H h f) (hg : HS H h g) : HS H h (f - g) := fun k j => by
  rw [map_sub, coeff_sub]; exact (H h).sub_mem (hf k j) (hg k j)

theorem smul {f : PS R} (hf : HS H h f) (a : 𝕜) : HS H h (a • f) := fun k j => by
  rw [PowerSeries.coeff_smul, coeff_smul]; exact (H h).smul_mem a (hf k j)

/-- The class of a product is the sum of the classes. -/
theorem mul (hG : Grading H) {a b : ZMod 2} {f g : PS R} (hf : HS H a f) (hg : HS H b g)
    (e : a + b = h := by decide) : HS H h (f * g) := fun k j => by
  rw [PowerSeries.coeff_mul, Polynomial.finsetSum_coeff]
  refine Submodule.sum_mem _ fun x _ => ?_
  rw [Polynomial.coeff_mul]
  refine Submodule.sum_mem _ fun y _ => ?_
  rw [← e]; exact hG.mul_mem a b _ _ (hf x.1 y.1) (hg x.2 y.2)

theorem xd {f : PS R} (hf : HS H h f) : HS H h (xd f) := fun k j => by
  rw [DSS.Proposition1.xd, coeff_cw, xDa_apply, coeff_xD]; exact nsmul_mem (hf k j) j

theorem one (hG : Grading H) : HS H 0 (1 : PS R) := fun k j => by
  rw [PowerSeries.coeff_one]
  split_ifs
  · rw [Polynomial.coeff_one]
    split_ifs
    · exact hG.one_mem
    · exact (H 0).zero_mem
  · rw [Polynomial.coeff_zero]; exact (H 0).zero_mem

theorem mk {g : ℕ → R[X]} (hg : ∀ k j, (g k).coeff j ∈ H h) : HS H h (PowerSeries.mk g) := fun k j => by
  rw [PowerSeries.coeff_mk]; exact hg k j

/-- A map into the class `H h` projects every series into it. -/
theorem cwm_into {L : R →ₗ[𝕜] R} (hL : ∀ r, L r ∈ H h) (f : PS R) : HS H h (cwm L f) := fun k j => by
  rw [cwm, coeff_cw, mapA_apply, coeff_mapL]; exact hL _

end HS

/-- Two maps that agree on the class `H h` project a series in that class alike. -/
theorem cwm_congr {H : ZMod 2 → Submodule 𝕜 R} {h : ZMod 2} {L L' : R →ₗ[𝕜] R} (hL : ∀ r ∈ H h, L r = L' r)
    {f : PS R} (hf : HS H h f) : cwm L f = cwm L' f := by
  ext k j
  rw [cwm, cwm, coeff_cw, coeff_cw, mapA_apply, mapA_apply, coeff_mapL, coeff_mapL]
  exact hL _ (hf k j)

/-- The harmonic content of the orders: S_k, D_k odd and G_k, B_k even (the conclusion of `Data.sol_harm`). -/
def Par (H : ZMod 2 → Submodule 𝕜 R) (Q : Seqs R) : Prop :=
  ∀ k j, (Q.S k).coeff j ∈ H 1 ∧ (Q.D k).coeff j ∈ H 1 ∧ (Q.G k).coeff j ∈ H 0 ∧ (Q.B k).coeff j ∈ H 0

/-- def:Mmodel's truncation: `P1` (the odd harmonics |μ| ≤ M) fixes the S_k and D_k, so p and m, and `P0` (the even
harmonics |μ| ≤ M + 1) fixes the G_k and B_k, so c and b. -/
def TruncMM (P0 P1 : R →ₗ[𝕜] R) (Q : Seqs R) : Prop :=
  ∀ k, mapL P1 (Q.S k) = Q.S k ∧ mapL P1 (Q.D k) = Q.D k ∧ mapL P0 (Q.G k) = Q.G k ∧ mapL P0 (Q.B k) = Q.B k

/-! ## 2. Even and odd projections -/

namespace Data

/-- The projection `P` splits into an even part `P0` and an odd part `P1`. -/
structure Split (A : Data 𝕜 R) (H : ZMod 2 → Submodule 𝕜 R) (P0 P1 : R →ₗ[𝕜] R) : Prop where
  grading : Grading H
  d_mem : ∀ a, ∀ r ∈ H a, A.d r ∈ H a
  decomp : ∀ r, ∃ r0 ∈ H 0, ∃ r1 ∈ H 1, r = r0 + r1
  P0_mem : ∀ r, P0 r ∈ H 0
  P1_mem : ∀ r, P1 r ∈ H 1
  P_eq0 : ∀ r ∈ H 0, A.P r = P0 r
  P_eq1 : ∀ r ∈ H 1, A.P r = P1 r
  P0_idem : ∀ r, P0 (P0 r) = P0 r
  P1_idem : ∀ r, P1 (P1 r) = P1 r
  P0_comm : ∀ r, P0 (A.d r) = A.d (P0 r)
  P1_comm : ∀ r, P1 (A.d r) = A.d (P1 r)
  F_fix : P1 A.F = A.F
  K_fix : ∀ k, P1 (A.K (k + 1)) = A.K (k + 1)

theorem zmod2_cases (z : ZMod 2) : z = 0 ∨ z = 1 := by
  revert z; decide

namespace Split

variable {A : Data 𝕜 R} {H : ZMod 2 → Submodule 𝕜 R} {P0 P1 : R →ₗ[𝕜] R}

theorem P_mem (hS : A.Split H P0 P1) (a : ZMod 2) (r : R) (hr : r ∈ H a) : A.P r ∈ H a := by
  rcases zmod2_cases a with rfl | rfl
  · rw [hS.P_eq0 r hr]; exact hS.P0_mem r
  · rw [hS.P_eq1 r hr]; exact hS.P1_mem r

theorem F_mem (hS : A.Split H P0 P1) : A.F ∈ H 1 := by
  have := hS.P1_mem A.F; rwa [hS.F_fix] at this

theorem K_mem (hS : A.Split H P0 P1) (k : ℕ) : A.K (k + 1) ∈ H 1 := by
  have := hS.P1_mem (A.K (k + 1)); rwa [hS.K_fix] at this

theorem good (hS : A.Split H P0 P1) : A.Good H :=
  ⟨hS.grading, hS.d_mem, hS.P_mem, hS.F_mem, hS.K_mem⟩

theorem P_add (hS : A.Split H P0 P1) {r0 r1 : R} (h0 : r0 ∈ H 0) (h1 : r1 ∈ H 1) :
    A.P (r0 + r1) = P0 r0 + P1 r1 := by
  rw [map_add, hS.P_eq0 r0 h0, hS.P_eq1 r1 h1]

/-- The single projection is idempotent, commutes with `∂_θ` and fixes `F` and the `K_k`. -/
theorem proj (hS : A.Split H P0 P1) : A.Proj where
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

end Split

/-! ## 3. The per-product model -/

variable (A : Data 𝕜 R)

local notation "ε" => (PowerSeries.X : PS R)

/-- The four equations of def:Mmodel with each product projected onto the harmonics of its result: `P0` on
c(b − 1), p² + m², b[p² + m²] and b(b − 1), `P1` on c p_x, [c(b − 1)] p, c p, c(p + m) and their m counterparts.
`Data.EqsPM` is the same with `pr` (the single projection `P`) on every product. -/
def EqsMM (P0 P1 : R →ₗ[𝕜] R) (Q : Seqs R) : Prop :=
  ε * xd Q.cs = (1 - ε) * cwm P0 (Q.cs * (Q.bs - 1)) ∧
  ε * xd Q.bs = ε ^ 2 * cwm P0 (Q.bs * cwm P0 (Q.Pf 𝕜 * Q.Pf 𝕜 + Q.Mf 𝕜 * Q.Mf 𝕜)) -
    (1 - ε) * cwm P0 (Q.bs * (Q.bs - 1)) ∧
  ε * (xs * xd (Q.Pf 𝕜) - cwm P1 (Q.cs * xd (Q.Pf 𝕜))) =
    -(ε * (A.Om * xs * A.th (Q.Pf 𝕜))) + (1 - ε) * cwm P1 (cwm P0 (Q.cs * (Q.bs - 1)) * Q.Pf 𝕜) -
      ε * cwm P1 (Q.cs * Q.Pf 𝕜) + (2⁻¹ : 𝕜) • cwm P1 (Q.cs * (Q.Pf 𝕜 + Q.Mf 𝕜)) ∧
  ε * (xs * xd (Q.Mf 𝕜) + cwm P1 (Q.cs * xd (Q.Mf 𝕜))) =
    -(ε * (A.Om * xs * A.th (Q.Mf 𝕜))) - (1 - ε) * cwm P1 (cwm P0 (Q.cs * (Q.bs - 1)) * Q.Mf 𝕜) +
      ε * cwm P1 (Q.cs * Q.Mf 𝕜) - (2⁻¹ : 𝕜) • cwm P1 (Q.cs * (Q.Pf 𝕜 + Q.Mf 𝕜))

/-- A formal solution of def:Mmodel's model with the structure of Proposition 1. -/
def SolMM (P0 P1 : R →ₗ[𝕜] R) (Q : Seqs R) : Prop :=
  A.Ansatz Q ∧ TruncMM P0 P1 Q ∧ A.Struct Q ∧ A.EqsMM P0 P1 Q

variable {A} {H : ZMod 2 → Submodule 𝕜 R} {P0 P1 : R →ₗ[𝕜] R}

/-- For orders of definite harmonic parity, the per-product model is the single-projection model. -/
theorem eqsMM_iff (hS : A.Split H P0 P1) {Q : Seqs R} (hQ : Par H Q) : A.EqsMM P0 P1 Q ↔ A.EqsPM Q := by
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

/-- def:Mmodel's truncation puts the orders in their harmonic classes. -/
theorem par_of_truncMM (hS : A.Split H P0 P1) {Q : Seqs R} (hT : TruncMM P0 P1 Q) : Par H Q := fun k j => by
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [← (hT k).1, coeff_mapL]; exact hS.P1_mem _
  · rw [← (hT k).2.1, coeff_mapL]; exact hS.P1_mem _
  · rw [← (hT k).2.2.1, coeff_mapL]; exact hS.P0_mem _
  · rw [← (hT k).2.2.2, coeff_mapL]; exact hS.P0_mem _

/-- For orders of definite harmonic parity, def:Mmodel's truncation is truncation by the single projection. -/
theorem truncMM_iff (hS : A.Split H P0 P1) {Q : Seqs R} (hQ : Par H Q) : TruncMM P0 P1 Q ↔ A.Trunc Q := by
  have key : ∀ (a : ZMod 2) (L : R →ₗ[𝕜] R), (∀ r ∈ H a, A.P r = L r) → ∀ q : R[X],
      (∀ j, q.coeff j ∈ H a) → mapL L q = mapL A.P q := by
    intro a L hL q hq; ext j; rw [coeff_mapL, coeff_mapL, hL _ (hq j)]
  have eS : ∀ k, mapL P1 (Q.S k) = mapL A.P (Q.S k) := fun k => key 1 P1 hS.P_eq1 _ fun j => (hQ k j).1
  have eD : ∀ k, mapL P1 (Q.D k) = mapL A.P (Q.D k) := fun k => key 1 P1 hS.P_eq1 _ fun j => (hQ k j).2.1
  have eG : ∀ k, mapL P0 (Q.G k) = mapL A.P (Q.G k) := fun k => key 0 P0 hS.P_eq0 _ fun j => (hQ k j).2.2.1
  have eB : ∀ k, mapL P0 (Q.B k) = mapL A.P (Q.B k) := fun k => key 0 P0 hS.P_eq0 _ fun j => (hQ k j).2.2.2
  unfold TruncMM Trunc
  simp only [eS, eD, eG, eB]

/-- **The per-product projection.** Under `Split`, the solutions of def:Mmodel's model with the structure of
Proposition 1 are the solutions of the single-projection model of `Data.lemmaB1M`. -/
theorem solMM_iff [CharZero 𝕜] (hS : A.Split H P0 P1) (Q : Seqs R) :
    A.SolMM P0 P1 Q ↔ A.Ansatz Q ∧ A.Trunc Q ∧ A.Struct Q ∧ A.EqsPM Q := by
  constructor
  · rintro ⟨h1, h2, h3, h4⟩
    have hQ := par_of_truncMM hS h2
    exact ⟨h1, (truncMM_iff hS hQ).1 h2, h3, (eqsMM_iff hS hQ).1 h4⟩
  · rintro ⟨h1, h2, h3, h4⟩
    have hsol : A.Sol Q := ⟨h1, h2, (A.eqs_iff_PM Q).2 h4, h3⟩
    have hQ : Par H Q := fun k j => A.sol_harm hS.proj hS.good hsol k j
    exact ⟨h1, (truncMM_iff hS hQ).2 h2, h3, (eqsMM_iff hS hQ).2 h4⟩

/-- The same in the variables S, Δ_P of `Data.Sol`. -/
theorem solMM_iff_sol [CharZero 𝕜] (hS : A.Split H P0 P1) (Q : Seqs R) : A.SolMM P0 P1 Q ↔ A.Sol Q := by
  rw [solMM_iff hS, Sol, A.eqs_iff_PM]
  exact ⟨fun ⟨h1, h2, h3, h4⟩ => ⟨h1, h2, h4, h3⟩, fun ⟨h1, h2, h4, h3⟩ => ⟨h1, h2, h3, h4⟩⟩

/-- **Lemma B1(M) for def:Mmodel's projection.** Under `Split`, the per-product model has exactly one formal
solution with the structure of Proposition 1. -/
theorem lemmaB1M_MM [CharZero 𝕜] (hS : A.Split H P0 P1) : ∃! Q : Seqs R, A.SolMM P0 P1 Q :=
  (existsUnique_congr (solMM_iff hS)).2 (A.lemmaB1M hS.proj)

end Data

/-! ## 4. Trigonometric polynomials -/

/-- The trigonometric polynomials Σ_ν a_ν e^{iνθ}, finite sums with complex coefficients. -/
abbrev TP := AddMonoidAlgebra ℂ ℤ

/-- The Fourier multiplier e^{iνθ} ↦ c(ν) e^{iνθ}. -/
def fmul (c : ℤ → ℂ) : TP →ₗ[ℂ] TP where
  toFun f := AddMonoidAlgebra.ofCoeff
    (Finsupp.onFinset f.coeff.support (fun ν => c ν * f.coeff ν)
      fun ν h => Finsupp.mem_support_iff.2 (right_ne_zero_of_mul h))
  map_add' f g := by
    refine AddMonoidAlgebra.ext (Finsupp.ext fun ν => ?_)
    simp only [AddMonoidAlgebra.coeff_add, Finsupp.onFinset_apply, Finsupp.add_apply, mul_add]
  map_smul' a f := by
    refine AddMonoidAlgebra.ext (Finsupp.ext fun ν => ?_)
    simp only [AddMonoidAlgebra.coeff_smul, Finsupp.onFinset_apply, Finsupp.smul_apply, smul_eq_mul,
      RingHom.id_apply]
    ring

@[simp] theorem coeff_fmul (c : ℤ → ℂ) (f : TP) (ν : ℤ) : (fmul c f).coeff ν = c ν * f.coeff ν := rfl

theorem tp_ext {f g : TP} (h : ∀ ν, f.coeff ν = g.coeff ν) : f = g :=
  AddMonoidAlgebra.ext (Finsupp.ext h)

/-- The parity of a harmonic ν, in ℤ/2. -/
def par : ℤ →+ ZMod 2 := Int.castAddHom (ZMod 2)

/-- The harmonic classes: `Htp 0` the even harmonics, `Htp 1` the odd ones. -/
abbrev Htp : ZMod 2 → Submodule ℂ TP := AddMonoidAlgebra.gradeBy ℂ par

theorem mem_Htp {a : ZMod 2} {r : TP} : r ∈ Htp a ↔ ∀ ν, r.coeff ν ≠ 0 → par ν = a :=
  forall_congr' fun _ => imp_congr_left Finsupp.mem_support_iff

theorem tp_grading : Grading Htp where
  one_mem := SetLike.one_mem_graded Htp
  mul_mem _ _ _ _ hr hs := SetLike.mul_mem_graded hr hs

theorem fmul_mem {c : ℤ → ℂ} {a : ZMod 2} (hc : ∀ ν, c ν ≠ 0 → par ν = a) (r : TP) : fmul c r ∈ Htp a :=
  mem_Htp.2 fun ν h => hc ν (left_ne_zero_of_mul (by rwa [coeff_fmul] at h))

/-- ∂_θ: e^{iνθ} ↦ iν e^{iνθ}. -/
def dθ : TP →ₗ[ℂ] TP := fmul fun ν => Complex.I * ν

/-- P_M on the even harmonics: keeps e^{iνθ} for even ν with |ν| ≤ M + 1. -/
def PM0 (M : ℕ) : TP →ₗ[ℂ] TP := fmul fun ν => if par ν = 0 ∧ |ν| ≤ (M : ℤ) + 1 then 1 else 0

/-- P_M on the odd harmonics: keeps e^{iνθ} for odd ν with |ν| ≤ M. -/
def PM1 (M : ℕ) : TP →ₗ[ℂ] TP := fmul fun ν => if par ν = 1 ∧ |ν| ≤ (M : ℤ) then 1 else 0

/-- P_M on all harmonics, the single projection of `DSS/Proposition1.lean`. -/
def PM (M : ℕ) : TP →ₗ[ℂ] TP :=
  fmul fun ν => if (par ν = 0 ∧ |ν| ≤ (M : ℤ) + 1) ∨ (par ν = 1 ∧ |ν| ≤ (M : ℤ)) then 1 else 0

/-- The data of def:Mmodel: ∂_θ, P_M, the profile `F`, the constants `K_k` and the frequencies `ω_k`. -/
def mdata (M : ℕ) (F : TP) (K : ℕ → TP) (ω : ℕ → ℂ) : Data ℂ TP := ⟨dθ, PM M, F, K, ω⟩

theorem zmod2_ne : (0 : ZMod 2) ≠ 1 := by decide

/-- P_M splits into its even and odd parts, for `F` and `K_k` with odd harmonics |μ| ≤ M. -/
theorem tp_split (M : ℕ) {F : TP} {K : ℕ → TP} (ω : ℕ → ℂ) (hF : PM1 M F = F)
    (hK : ∀ k, PM1 M (K (k + 1)) = K (k + 1)) : (mdata M F K ω).Split Htp (PM0 M) (PM1 M) where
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

/-- **def:Mmodel's model has exactly one formal solution** with the structure of Proposition 1, for every `F` and
`K_k` with odd harmonics |μ| ≤ M: each product projected onto the harmonics of its result, p, m, b, c truncated by
P_M. -/
theorem mmodel_existsUnique (M : ℕ) {F : TP} {K : ℕ → TP} (ω : ℕ → ℂ) (hF : PM1 M F = F)
    (hK : ∀ k, PM1 M (K (k + 1)) = K (k + 1)) : ∃! Q : Seqs TP, (mdata M F K ω).SolMM (PM0 M) (PM1 M) Q :=
  Data.lemmaB1M_MM (tp_split M ω hF hK)

/-- That solution is the solution of the single-projection model with P = P_M on all harmonics. -/
theorem mmodel_sol_iff (M : ℕ) {F : TP} {K : ℕ → TP} (ω : ℕ → ℂ) (hF : PM1 M F = F)
    (hK : ∀ k, PM1 M (K (k + 1)) = K (k + 1)) (Q : Seqs TP) :
    (mdata M F K ω).SolMM (PM0 M) (PM1 M) Q ↔ (mdata M F K ω).Sol Q :=
  Data.solMM_iff_sol (tp_split M ω hF hK) Q

/-! ## 5. Controls -/

/-- e^{iθ}. -/
def e1 : TP := AddMonoidAlgebra.single 1 1

/-- Control of `cwm_congr`: without the class hypothesis, P_M and its even part differ on the odd series e^{iθ}. -/
theorem control_cwm_congr : ¬ ∀ f : PS TP, cwm (PM 1) f = cwm (PM0 1) f := by
  intro h
  have := congrArg (fun f : PS TP => ((PowerSeries.coeff 0 f).coeff 0).coeff 1) (h (PowerSeries.C (C e1)))
  simp [cwm, coeff_cw, PM, PM0, e1, par] at this

/-- Control of `tp_grading`: the product of two odd harmonics is not odd (e^{iθ} e^{iθ} = e^{2iθ}). -/
theorem control_grading : ¬ ∀ r s : TP, r ∈ Htp 1 → s ∈ Htp 1 → r * s ∈ Htp 1 := by
  intro h
  have he : e1 ∈ Htp 1 := mem_Htp.2 fun ν hν => by
    simp only [e1, AddMonoidAlgebra.coeff_single, Finsupp.single_apply] at hν
    split_ifs at hν with h1
    · subst h1; simp [par]
    · exact absurd rfl hν
  have hsq : e1 * e1 = AddMonoidAlgebra.single 2 1 := by
    rw [e1, AddMonoidAlgebra.single_mul_single, one_mul]; rfl
  have := mem_Htp.1 (h e1 e1 he he) 2 (by
    rw [hsq, AddMonoidAlgebra.coeff_single, Finsupp.single_eq_same]; exact one_ne_zero)
  revert this; decide

/-- Control of `tp_split`: with P_M's even part `PM0` as the single projection, the odd part does not agree with it
(at e^{iθ}), so that data does not split. -/
theorem control_split : ¬ (⟨dθ, PM0 1, 0, 0, 0⟩ : Data ℂ TP).Split Htp (PM0 1) (PM1 1) := by
  intro hS
  have he : e1 ∈ Htp 1 := mem_Htp.2 fun ν hν => by
    simp only [e1, AddMonoidAlgebra.coeff_single, Finsupp.single_apply] at hν
    split_ifs at hν with h1
    · subst h1; simp [par]
    · exact absurd rfl hν
  have := congrArg (fun f : TP => f.coeff 1) (hS.P_eq1 e1 he)
  simp [PM0, PM1, e1, par] at this

end

end DSS.Proposition1
