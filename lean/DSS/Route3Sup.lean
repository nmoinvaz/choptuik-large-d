import DSS.Route3W

/-!
# P6 route 3: §10.2's sup for the family ν of the perturbation μ = ν (notes/P6_route3.md §10.2; #1135)

§10.2 bounds j²‖C_λ‖/ν^d over s = 1/ν ∈ [0, 1/3] and u = ν/j ∈ [0, 1/2] by an arb evaluation on a grid of (s, u)
boxes. `Route3Split.lean` and `Route3W.lean` take those sups as the hypothesis `hC`. Here the first of them, the
family ν of μ = ν (`Cg (M3 ν p) ω ν id 2 j`, sup 1.1028 with d = 1), is proved in Lean for every natural ν ≥ 3 and
j ≥ 2ν, at the physical ω = 2π/1.64389375.

With α = (1 + iνω)/2 and β = (2 + iνω)/2, C·Q = p(P_R + iP_I) for
Q = 64ν²(j + α)(j + β)(j + α − 1)(j + β − 1)(j + β − 2) and real polynomials P_R, P_I of degree 3 in j
(`Cg_mul`). In s and u, P_R = j³ν³n_R(s, u, ω), P_I = j³ν³n_I(s, u, ω) and ‖Q‖² = 4ν⁴j¹⁰∏_c F_c(s, u, ω), with
F_c = (2 + csu)² + u²ω² for c = 0, ±1, ±2. So ‖C‖²·4j⁴∏F = p²ν²(n_R² + n_I²) (`norm_C_sq`), and the bound is
n_R² + n_I² ≤ 4·1.1028²·∏F on the region.

The region is covered by 25 × 25 boxes, s ∈ [a/72, (a + 1)/72], u ∈ [c/48, (c + 1)/48], with ω ∈ [3.8221, 3.8222]. On
a box with nonnegative ends each monomial lies between its values at the two corners, so a polynomial lies between
the sums `loB` and `hiB` (`loB_le_ev`, `ev_le_hiB`). `Fam.ok` checks the inequality on one box in exact rationals, and
`decide +kernel` checks all 625 boxes (`famNu_cover`).

What is proved:

1. `Cg_ab`, `Pab_red`, `Cg_mul`: the identity C·Q = p(P_R + iP_I), from the near-end and far-end terms of
   `Route3Cancel` with formal i reduced by i² = −1.
2. `loB_le_ev`, `ev_le_hiB`, `loP_le_evP`, `Fam.ok_sound`, `Fam.cover_sound`: the box evaluator is sound for every
   (s, u, w) with 0 ≤ s ≤ 1/3, 0 ≤ u ≤ 1/2 and w in the box's ω range.
3. `norm_C_sq`, `evP_pos`, `ω_ge`, `ω_le`: the norm identity, ∏F > 0 for j > 2, and 3.8221 ≤ ω ≤ 3.8222.
4. `C_zero_nu_le`: ‖C_ν‖ ≤ 1.1028|p|ν/j² for every natural ν ≥ 3 and j ≥ 2ν, component 0 of `hC`.

Controls: `control_cover12`, the same check on 13 × 13 boxes, evaluates to false; `control_S_one`, the bound with
1 in place of 1.1028, is false at ν = 3, j = 10⁴, p = 1 (there j²‖C‖/ν ≥ 1.006), from the lower side of the evaluator
(`Fam.bad_sound`).
-/

namespace DSS.Route3Sup

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

/-! ## The rational box evaluator -/

/-- A monomial c s^a u^b w^e, as (c, a, b, e). -/
abbrev Mono := ℤ × ℕ × ℕ × ℕ

/-- A box [s0, s1] × [u0, u1] × [w0, w1] with rational ends. -/
structure Box where
  s0 : ℚ
  s1 : ℚ
  u0 : ℚ
  u1 : ℚ
  w0 : ℚ
  w1 : ℚ

/-- A monomial's value at the lower corner. -/
def Box.loM (B : Box) (m : Mono) : ℚ := B.s0 ^ m.2.1 * B.u0 ^ m.2.2.1 * B.w0 ^ m.2.2.2

/-- A monomial's value at the upper corner. -/
def Box.hiM (B : Box) (m : Mono) : ℚ := B.s1 ^ m.2.1 * B.u1 ^ m.2.2.1 * B.w1 ^ m.2.2.2

/-- An upper bound of a polynomial on a box with nonnegative ends. -/
def hiB (B : Box) : List Mono → ℚ
  | [] => 0
  | m :: P => (if 0 ≤ m.1 then (m.1 : ℚ) * B.hiM m else (m.1 : ℚ) * B.loM m) + hiB B P

/-- A lower bound of a polynomial on a box with nonnegative ends. -/
def loB (B : Box) : List Mono → ℚ
  | [] => 0
  | m :: P => (if 0 ≤ m.1 then (m.1 : ℚ) * B.loM m else (m.1 : ℚ) * B.hiM m) + loB B P

/-- The product of the factors' lower bounds. -/
def loP (B : Box) : List (List Mono) → ℚ
  | [] => 1
  | F :: Fs => loB B F * loP B Fs

/-- The product of the factors' upper bounds. -/
def hiP (B : Box) : List (List Mono) → ℚ
  | [] => 1
  | F :: Fs => hiB B F * hiP B Fs

/-- Every factor's lower bound is nonnegative. -/
def posP (B : Box) : List (List Mono) → Bool
  | [] => true
  | F :: Fs => decide (0 ≤ loB B F) && posP B Fs

/-- An upper bound of x² for x ∈ [lo, hi]. -/
def sqB (lo hi : ℚ) : ℚ := max (lo ^ 2) (hi ^ 2)

/-- A lower bound of x² for x ∈ [lo, hi]. -/
def sqLo (lo hi : ℚ) : ℚ := if 0 ≤ lo then lo ^ 2 else if hi ≤ 0 then hi ^ 2 else 0

/-- A family's numerator n_R + i n_I, the factors F_c of its denominator, and the constant K = 4S². -/
structure Fam where
  nR : List Mono
  nI : List Mono
  Fs : List (List Mono)
  K : ℚ

/-- n_R² + n_I² ≤ K∏F holds on the box. -/
def Fam.ok (f : Fam) (B : Box) : Bool :=
  decide (0 ≤ f.K) && posP B f.Fs &&
    decide (sqB (loB B f.nR) (hiB B f.nR) + sqB (loB B f.nI) (hiB B f.nI) ≤ f.K * loP B f.Fs)

/-- n_R² + n_I² > K∏F holds on the box. -/
def Fam.bad (f : Fam) (B : Box) : Bool :=
  decide (0 ≤ f.K) && posP B f.Fs &&
    decide (f.K * hiP B f.Fs < sqLo (loB B f.nR) (hiB B f.nR) + sqLo (loB B f.nI) (hiB B f.nI))

/-- The box (a, c) of the n-grid: s ∈ [a/(3n), (a + 1)/(3n)], u ∈ [c/(2n), (c + 1)/(2n)]. -/
def grid (n : ℕ) (w0 w1 : ℚ) (a c : ℕ) : Box :=
  ⟨a / (3 * n), (a + 1) / (3 * n), c / (2 * n), (c + 1) / (2 * n), w0, w1⟩

/-- `Fam.ok` on every box (a, c) with a, c ≤ n. -/
def Fam.cover (f : Fam) (n : ℕ) (w0 w1 : ℚ) : Bool :=
  (List.range (n + 1)).all fun a => (List.range (n + 1)).all fun c => f.ok (grid n w0 w1 a c)

/-- The family ν of μ = ν: n_R, n_I and the five factors F_c, c = 0, −1, 1, −2, 2, with S = 1.1028. -/
def famNu : Fam where
  nR := [(-8, 3, 2, 2), (-4, 3, 2, 0), (-13, 2, 3, 2), (60, 2, 1, 0), (46, 1, 2, 2), (8, 1, 0, 2), (-56, 1, 0, 0),
    (2, 0, 3, 4), (-24, 0, 1, 2)]
  nI := [(-6, 3, 3, 1), (56, 2, 2, 1), (9, 1, 3, 3), (4, 1, 1, 3), (-84, 1, 1, 1), (-12, 0, 2, 3), (16, 0, 0, 1)]
  Fs := [[(1, 0, 2, 2), (4, 0, 0, 0)], [(1, 2, 2, 0), (-4, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)],
    [(1, 2, 2, 0), (4, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)], [(4, 2, 2, 0), (-8, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)],
    [(4, 2, 2, 0), (8, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)]]
  K := 4 * (11028 / 10000) ^ 2

/-- The 625 boxes of the 25 × 25 grid pass, in the kernel. -/
theorem famNu_cover : famNu.cover 24 (38221 / 10000) (38222 / 10000) = true := by decide +kernel

noncomputable section

/-! ## Soundness of the evaluator -/

/-- The value of a polynomial at (s, u, w). -/
def ev (s u w : ℝ) : List Mono → ℝ
  | [] => 0
  | m :: P => (m.1 : ℝ) * (s ^ m.2.1 * u ^ m.2.2.1 * w ^ m.2.2.2) + ev s u w P

/-- The value of a product of polynomials at (s, u, w). -/
def evP (s u w : ℝ) : List (List Mono) → ℝ
  | [] => 1
  | F :: Fs => ev s u w F * evP s u w Fs

/-- (s, u, w) lies in B, and B's lower ends are nonnegative. -/
def Box.mem (B : Box) (s u w : ℝ) : Prop :=
  0 ≤ (B.s0 : ℝ) ∧ (B.s0 : ℝ) ≤ s ∧ s ≤ B.s1 ∧ 0 ≤ (B.u0 : ℝ) ∧ (B.u0 : ℝ) ≤ u ∧ u ≤ B.u1 ∧
    0 ≤ (B.w0 : ℝ) ∧ (B.w0 : ℝ) ≤ w ∧ w ≤ B.w1

theorem loM_le {B : Box} {s u w : ℝ} (h : B.mem s u w) (m : Mono) :
    (B.loM m : ℝ) ≤ s ^ m.2.1 * u ^ m.2.2.1 * w ^ m.2.2.2 := by
  obtain ⟨hs0, hs, -, hu0, hu, -, hw0, hw, -⟩ := h
  simp only [Box.loM, Rat.cast_mul, Rat.cast_pow]
  exact mul_le_mul (mul_le_mul (pow_le_pow_left₀ hs0 hs _) (pow_le_pow_left₀ hu0 hu _) (pow_nonneg hu0 _)
    (pow_nonneg (hs0.trans hs) _)) (pow_le_pow_left₀ hw0 hw _) (pow_nonneg hw0 _)
    (mul_nonneg (pow_nonneg (hs0.trans hs) _) (pow_nonneg (hu0.trans hu) _))

theorem le_hiM {B : Box} {s u w : ℝ} (h : B.mem s u w) (m : Mono) :
    s ^ m.2.1 * u ^ m.2.2.1 * w ^ m.2.2.2 ≤ (B.hiM m : ℝ) := by
  obtain ⟨hs0, hs, hs1, hu0, hu, hu1, hw0, hw, hw1⟩ := h
  have hs' := hs0.trans hs
  have hu' := hu0.trans hu
  have hw' := hw0.trans hw
  simp only [Box.hiM, Rat.cast_mul, Rat.cast_pow]
  exact mul_le_mul (mul_le_mul (pow_le_pow_left₀ hs' hs1 _) (pow_le_pow_left₀ hu' hu1 _) (pow_nonneg hu' _)
    (pow_nonneg (hs'.trans hs1) _)) (pow_le_pow_left₀ hw' hw1 _) (pow_nonneg hw' _)
    (mul_nonneg (pow_nonneg (hs'.trans hs1) _) (pow_nonneg (hu'.trans hu1) _))

theorem ev_le_hiB {B : Box} {s u w : ℝ} (h : B.mem s u w) (P : List Mono) : ev s u w P ≤ (hiB B P : ℝ) := by
  induction P with
  | nil => simp [ev, hiB]
  | cons m P ih =>
    have hl := loM_le h m
    have hh := le_hiM h m
    simp only [ev, hiB]
    split_ifs with hc
    · have hc' : (0 : ℝ) ≤ m.1 := by exact_mod_cast hc
      rw [Rat.cast_add, Rat.cast_mul, Rat.cast_intCast]
      linarith [mul_le_mul_of_nonneg_left hh hc']
    · have hc' : (m.1 : ℝ) ≤ 0 := by exact_mod_cast (not_le.mp hc).le
      rw [Rat.cast_add, Rat.cast_mul, Rat.cast_intCast]
      linarith [mul_le_mul_of_nonpos_left hl hc']

theorem loB_le_ev {B : Box} {s u w : ℝ} (h : B.mem s u w) (P : List Mono) : (loB B P : ℝ) ≤ ev s u w P := by
  induction P with
  | nil => simp [ev, loB]
  | cons m P ih =>
    have hl := loM_le h m
    have hh := le_hiM h m
    simp only [ev, loB]
    split_ifs with hc
    · have hc' : (0 : ℝ) ≤ m.1 := by exact_mod_cast hc
      rw [Rat.cast_add, Rat.cast_mul, Rat.cast_intCast]
      linarith [mul_le_mul_of_nonneg_left hl hc']
    · have hc' : (m.1 : ℝ) ≤ 0 := by exact_mod_cast (not_le.mp hc).le
      rw [Rat.cast_add, Rat.cast_mul, Rat.cast_intCast]
      linarith [mul_le_mul_of_nonpos_left hh hc']

theorem sq_le_sqB {x : ℝ} {lo hi : ℚ} (h1 : (lo : ℝ) ≤ x) (h2 : x ≤ hi) : x ^ 2 ≤ (sqB lo hi : ℝ) := by
  rw [sqB, Rat.cast_max, Rat.cast_pow, Rat.cast_pow]
  rcases le_total 0 x with hx | hx
  · exact le_max_of_le_right (pow_le_pow_left₀ hx h2 2)
  · exact le_max_of_le_left (by nlinarith [mul_nonneg (sub_nonneg.mpr h1) (by linarith : (0 : ℝ) ≤ -x - lo)])

theorem sqLo_le_sq {x : ℝ} {lo hi : ℚ} (h1 : (lo : ℝ) ≤ x) (h2 : x ≤ hi) : (sqLo lo hi : ℝ) ≤ x ^ 2 := by
  unfold sqLo
  split_ifs with ha hb
  · have ha' : (0 : ℝ) ≤ lo := by exact_mod_cast ha
    rw [Rat.cast_pow]
    exact pow_le_pow_left₀ ha' h1 2
  · have hb' : (hi : ℝ) ≤ 0 := by exact_mod_cast hb
    rw [Rat.cast_pow]
    nlinarith [mul_nonneg (sub_nonneg.mpr h2) (by linarith : (0 : ℝ) ≤ -hi - x)]
  · rw [Rat.cast_zero]
    positivity

theorem loP_le_evP {B : Box} {s u w : ℝ} (h : B.mem s u w) (Fs : List (List Mono)) (hp : posP B Fs = true) :
    0 ≤ (loP B Fs : ℝ) ∧ (loP B Fs : ℝ) ≤ evP s u w Fs := by
  induction Fs with
  | nil => simp [loP, evP]
  | cons F Fs ih =>
    simp only [posP, Bool.and_eq_true, decide_eq_true_eq] at hp
    obtain ⟨ih0, ih1⟩ := ih hp.2
    have h0 : (0 : ℝ) ≤ loB B F := by exact_mod_cast hp.1
    have h1 := loB_le_ev h F
    simp only [loP, evP, Rat.cast_mul]
    exact ⟨mul_nonneg h0 ih0, mul_le_mul h1 ih1 ih0 (h0.trans h1)⟩

theorem evP_le_hiP {B : Box} {s u w : ℝ} (h : B.mem s u w) (Fs : List (List Mono)) (hp : posP B Fs = true) :
    0 ≤ evP s u w Fs ∧ evP s u w Fs ≤ (hiP B Fs : ℝ) := by
  induction Fs with
  | nil => simp [hiP, evP]
  | cons F Fs ih =>
    simp only [posP, Bool.and_eq_true, decide_eq_true_eq] at hp
    obtain ⟨ih0, ih1⟩ := ih hp.2
    have h0 : (0 : ℝ) ≤ ev s u w F := le_trans (by exact_mod_cast hp.1) (loB_le_ev h F)
    have h1 := ev_le_hiB h F
    simp only [hiP, evP, Rat.cast_mul]
    exact ⟨mul_nonneg h0 ih0, mul_le_mul h1 ih1 ih0 (h0.trans h1)⟩

/-- A passing box bounds n_R² + n_I² by K∏F at each of its points. -/
theorem Fam.ok_sound (f : Fam) {B : Box} {s u w : ℝ} (h : B.mem s u w) (hok : f.ok B = true) :
    ev s u w f.nR ^ 2 + ev s u w f.nI ^ 2 ≤ (f.K : ℝ) * evP s u w f.Fs := by
  simp only [Fam.ok, Bool.and_eq_true, decide_eq_true_eq] at hok
  obtain ⟨⟨hK, hpos⟩, hle⟩ := hok
  obtain ⟨-, hP⟩ := loP_le_evP h f.Fs hpos
  have hR := sq_le_sqB (loB_le_ev h f.nR) (ev_le_hiB h f.nR)
  have hI := sq_le_sqB (loB_le_ev h f.nI) (ev_le_hiB h f.nI)
  have hle' : ((sqB (loB B f.nR) (hiB B f.nR) + sqB (loB B f.nI) (hiB B f.nI) : ℚ) : ℝ)
      ≤ ((f.K * loP B f.Fs : ℚ) : ℝ) := by exact_mod_cast hle
  rw [Rat.cast_add, Rat.cast_mul] at hle'
  have hK' : (0 : ℝ) ≤ f.K := by exact_mod_cast hK
  linarith [mul_le_mul_of_nonneg_left hP hK']

/-- A failing box: n_R² + n_I² > K∏F at each of its points. -/
theorem Fam.bad_sound (f : Fam) {B : Box} {s u w : ℝ} (h : B.mem s u w) (hb : f.bad B = true) :
    (f.K : ℝ) * evP s u w f.Fs < ev s u w f.nR ^ 2 + ev s u w f.nI ^ 2 := by
  simp only [Fam.bad, Bool.and_eq_true, decide_eq_true_eq] at hb
  obtain ⟨⟨hK, hpos⟩, hlt⟩ := hb
  obtain ⟨-, hP⟩ := evP_le_hiP h f.Fs hpos
  have hR := sqLo_le_sq (loB_le_ev h f.nR) (ev_le_hiB h f.nR)
  have hI := sqLo_le_sq (loB_le_ev h f.nI) (ev_le_hiB h f.nI)
  have hlt' : ((f.K * hiP B f.Fs : ℚ) : ℝ)
      < ((sqLo (loB B f.nR) (hiB B f.nR) + sqLo (loB B f.nI) (hiB B f.nI) : ℚ) : ℝ) := by exact_mod_cast hlt
  rw [Rat.cast_add, Rat.cast_mul] at hlt'
  have hK' : (0 : ℝ) ≤ f.K := by exact_mod_cast hK
  linarith [mul_le_mul_of_nonneg_left hP hK']

/-- A passing cover bounds n_R² + n_I² by K∏F for 0 ≤ s ≤ 1/3, 0 ≤ u ≤ 1/2 and w ∈ [w0, w1]. -/
theorem Fam.cover_sound (f : Fam) {n : ℕ} (hn : 0 < n) {w0 w1 : ℚ} (hw0 : 0 ≤ w0) (hc : f.cover n w0 w1 = true)
    {s u w : ℝ} (hs0 : 0 ≤ s) (hs1 : s ≤ 1 / 3) (hu0 : 0 ≤ u) (hu1 : u ≤ 1 / 2) (hw : (w0 : ℝ) ≤ w)
    (hw' : w ≤ w1) :
    ev s u w f.nR ^ 2 + ev s u w f.nI ^ 2 ≤ (f.K : ℝ) * evP s u w f.Fs := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have ha0 : 0 ≤ 3 * (n : ℝ) * s := by positivity
  have hc0 : 0 ≤ 2 * (n : ℝ) * u := by positivity
  have ha : ⌊3 * (n : ℝ) * s⌋₊ < n + 1 := by
    rw [Nat.floor_lt ha0]
    push_cast
    nlinarith
  have hc' : ⌊2 * (n : ℝ) * u⌋₊ < n + 1 := by
    rw [Nat.floor_lt hc0]
    push_cast
    nlinarith
  simp only [Fam.cover, List.all_eq_true, List.mem_range] at hc
  refine f.ok_sound ?_ (hc _ ha _ hc')
  have e1 := Nat.floor_le ha0
  have e2 := Nat.lt_floor_add_one (3 * (n : ℝ) * s)
  have e3 := Nat.floor_le hc0
  have e4 := Nat.lt_floor_add_one (2 * (n : ℝ) * u)
  simp only [Box.mem, grid]
  push_cast
  refine ⟨by positivity, ?_, ?_, by positivity, ?_, ?_, by exact_mod_cast hw0, hw, hw'⟩
  · rw [div_le_iff₀ (by positivity)]
    linarith
  · rw [le_div_iff₀ (by positivity)]
    linarith
  · rw [div_le_iff₀ (by positivity)]
    linarith
  · rw [le_div_iff₀ (by positivity)]
    linarith

/-! ## The identity C·Q = p(P_R + iP_I) -/

theorem F2_zero (nu : ℝ) (p : ℂ) : (M3 nu p).F2 nu 2 = 1 / 2 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  norm_num

/-- The family ν of μ = ν: the two near-end terms, four far-end terms and the single term. -/
theorem Cg_zero_nu (w nu : ℝ) (p J : ℂ) :
    Cg (M3 nu p) w nu id 2 J = near w nu 1 (-1) nu (-I) I p J + near w nu (-1) 1 nu I (-I) p J
      + far w nu (-I) p I J + far w nu I p (-I) J + far w nu p (-I) I J + far w nu p I (-I) J
      + single w nu nu 1 1 (1 / 2) p J := by
  have hF := F2_zero nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_zero, hF]
  simp [M3, lab, amp]
  ring

/-- C·(J + α)(J + β)(J + α − 1)(J + β − 1)(J + β − 2) with α, β and i kept as atoms. -/
def Pab (J a b i w p : ℂ) : ℂ :=
    (1 / 2) * J ^ 4 * i ^ 2 * p + (1 / 2) * J ^ 4 * p + (1 / 2) * J ^ 3 * a * i ^ 2 * p + (3 / 4) * J ^ 3 * a * p
    + J ^ 3 * b * i ^ 2 * p + (5 / 4) * J ^ 3 * b * p - (1 / 8) * J ^ 3 * i ^ 2 * w ^ 2 * p
    - (3 / 4) * J ^ 3 * i ^ 2 * p - 2 * J ^ 3 * p + (1 / 4) * J ^ 2 * a ^ 2 * p + J ^ 2 * a * b * i ^ 2 * p
    + (7 / 4) * J ^ 2 * a * b * p - (1 / 2) * J ^ 2 * a * i ^ 2 * p - (5 / 2) * J ^ 2 * a * p
    + (1 / 2) * J ^ 2 * b ^ 2 * i ^ 2 * p + J ^ 2 * b ^ 2 * p - (1 / 8) * J ^ 2 * b * i ^ 2 * w ^ 2 * p
    - (1 / 2) * J ^ 2 * b * i ^ 2 * p - (7 / 2) * J ^ 2 * b * p + (1 / 8) * J ^ 2 * i ^ 2 * w ^ 2 * p
    - (3 / 2) * J ^ 2 * i ^ 2 * p + (5 / 2) * J ^ 2 * p + (1 / 2) * J * a ^ 2 * b * p - (3 / 4) * J * a ^ 2 * p
    + (1 / 2) * J * a * b ^ 2 * i ^ 2 * p + (5 / 4) * J * a * b ^ 2 * p + (1 / 4) * J * a * b * i ^ 2 * p
    - (7 / 2) * J * a * b * p - (7 / 4) * J * a * i ^ 2 * p + (9 / 4) * J * a * p + (1 / 4) * J * b ^ 3 * p
    + (1 / 4) * J * b ^ 2 * i ^ 2 * p - (7 / 4) * J * b ^ 2 * p - (5 / 2) * J * b * i ^ 2 * p + (11 / 4) * J * b * p
    + (1 / 8) * J * i ^ 2 * w ^ 2 * p + 3 * J * i ^ 2 * p - J * p + (1 / 4) * a ^ 2 * b ^ 2 * p
    - (3 / 4) * a ^ 2 * b * p + (1 / 2) * a ^ 2 * p + (1 / 4) * a * b ^ 3 * p + (3 / 4) * a * b ^ 2 * i ^ 2 * p
    - a * b ^ 2 * p - (9 / 4) * a * b * i ^ 2 * p + (5 / 4) * a * b * p + (3 / 2) * a * i ^ 2 * p - (1 / 2) * a * p
    - (1 / 4) * b ^ 3 * p - (3 / 4) * b ^ 2 * i ^ 2 * p + (3 / 4) * b ^ 2 * p + (9 / 4) * b * i ^ 2 * p
    - (1 / 2) * b * p - (3 / 2) * i ^ 2 * p

/-- P_R, the real part of C·Q/p. -/
def PRg {R : Type*} [CommRing R] (j nu w : R) : R :=
    8 * j ^ 3 * nu ^ 2 * w ^ 2 - 56 * j ^ 3 * nu ^ 2 - 24 * j ^ 2 * nu ^ 4 * w ^ 2 + 60 * j ^ 2 * nu ^ 2
    + 46 * j * nu ^ 4 * w ^ 2 - 8 * j * nu ^ 2 * w ^ 2 - 4 * j * nu ^ 2 + 2 * nu ^ 6 * w ^ 4 - 13 * nu ^ 4 * w ^ 2

/-- P_I, the imaginary part of C·Q/p. -/
def PIg {R : Type*} [CommRing R] (j nu w : R) : R :=
    16 * j ^ 3 * nu ^ 3 * w + 4 * j ^ 2 * nu ^ 3 * w ^ 3 - 84 * j ^ 2 * nu ^ 3 * w - 12 * j * nu ^ 5 * w ^ 3
    + 56 * j * nu ^ 3 * w + 9 * nu ^ 5 * w ^ 3 - 6 * nu ^ 3 * w

theorem T1_sum (w : ℝ) : T1 w (-1) + T1 w 1 = 1 - (w : ℂ) ^ 2 / 2 := by
  simp only [T1, al, be]
  push_cast
  linear_combination ((w : ℂ) ^ 2 / 2) * I_sq

/-- C·(j + α)(j + β)(j + α − 1)(j + β − 1)(j + β − 2) = Pab, for real j > 2. -/
theorem Cg_ab (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) :
    Cg (M3 nu p) w nu id 2 (j : ℂ) * (((j : ℂ) + al w nu) * ((j : ℂ) + be w nu) * ((j : ℂ) + (al w nu - 1))
      * ((j : ℂ) + (be w nu - 1)) * ((j : ℂ) + (be w nu - 2))) = Pab j (al w nu) (be w nu) I w p := by
  obtain ⟨e0, e1, e2, e3, e4, e5, e6, e7, e8⟩ := facts w nu nu hj
  have k1 : 2 * (j : ℂ) - 1 + I * nu * w = 2 * ((j : ℂ) + (al w nu - 1)) := by simp only [al]; ring
  have k2 : 2 * (j : ℂ) + 2 + I * nu * w = 2 * ((j : ℂ) + be w nu) := by simp only [be]; ring
  have k3 : 2 * (j : ℂ) - 3 + I * nu * w = 2 * ((j : ℂ) + (al w nu - 2)) := by simp only [al]; ring
  have hT := T1_sum w
  have hT' : T1 w 1 + T1 w (-1) = 1 - (w : ℂ) ^ 2 / 2 := by rw [add_comm]; exact hT
  rw [Cg_zero_nu]
  simp only [near, far, single, r0, r1, r2, Route3Cancel.cj, sub_self, ↓reduceIte, A_sub1, A_sub2]
  simp only [A, k1, k2, k3, hT, hT', Pab]
  clear k1 k2 k3 hT hT'
  generalize al w nu = a at e3 e5 e7 ⊢
  generalize be w nu = b at e4 e6 e8 ⊢
  generalize I = i
  field_simp
  ring

/-- Pab at α = (1 + iνw)/2, β = (2 + iνw)/2, reduced by i² = −1. -/
theorem Pab_red (J nu w p : ℂ) :
    64 * nu ^ 2 * Pab J ((1 + I * nu * w) / 2) ((2 + I * nu * w) / 2) I w p
      = p * (PRg J nu w + I * PIg J nu w) := by
  simp only [Pab, PRg, PIg]
  linear_combination (
      32 * J ^ 4 * nu ^ 2 * p + 48 * J ^ 3 * nu ^ 3 * w * I * p - 8 * J ^ 3 * nu ^ 2 * w ^ 2 * p
      + 32 * J ^ 3 * nu ^ 2 * p + 24 * J ^ 2 * nu ^ 4 * w ^ 2 * I ^ 2 * p + 24 * J ^ 2 * nu ^ 4 * w ^ 2 * p
      - 4 * J ^ 2 * nu ^ 3 * w ^ 3 * I * p + 48 * J ^ 2 * nu ^ 3 * w * I * p - 80 * J ^ 2 * nu ^ 2 * p
      + 4 * J * nu ^ 5 * w ^ 3 * I ^ 3 * p + 12 * J * nu ^ 5 * w ^ 3 * I * p + 28 * J * nu ^ 4 * w ^ 2 * I ^ 2 * p
      - 46 * J * nu ^ 4 * w ^ 2 * p - 76 * J * nu ^ 3 * w * I * p + 8 * J * nu ^ 2 * w ^ 2 * p + 16 * J * nu ^ 2 * p
      + 2 * nu ^ 6 * w ^ 4 * I ^ 2 * p - 2 * nu ^ 6 * w ^ 4 * p + 6 * nu ^ 5 * w ^ 3 * I ^ 3 * p
      - 9 * nu ^ 5 * w ^ 3 * I * p - 18 * nu ^ 4 * w ^ 2 * I ^ 2 * p + 13 * nu ^ 4 * w ^ 2 * p
      + 12 * nu ^ 3 * w * I * p) * I_sq

/-- Q = 64ν²(J + α)(J + β)(J + α − 1)(J + β − 1)(J + β − 2). -/
def Qc (w nu : ℝ) (J : ℂ) : ℂ :=
  64 * (nu : ℂ) ^ 2 * ((J + al w nu) * (J + be w nu) * (J + (al w nu - 1)) * (J + (be w nu - 1)) * (J + (be w nu - 2)))

/-- **C·Q = p(P_R + iP_I)** for real j > 2. -/
theorem Cg_mul (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) :
    Cg (M3 nu p) w nu id 2 (j : ℂ) * Qc w nu j = p * (PRg (j : ℂ) nu w + I * PIg (j : ℂ) nu w) := by
  rw [Qc, mul_left_comm, Cg_ab w nu p hj]
  exact Pab_red j nu w p

/-! ## Norms and the scaling to (s, u) -/

theorem PRg_cast (j nu w : ℝ) : PRg (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRg j nu w : ℝ) : ℂ) := by
  simp only [PRg]
  push_cast
  ring

theorem PIg_cast (j nu w : ℝ) : PIg (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIg j nu w : ℝ) : ℂ) := by
  simp only [PIg]
  push_cast
  ring

/-- ‖Q‖² = 4ν⁴∏_c ((2j + c)² + ν²w²). -/
theorem sq_norm_Qc (w nu j : ℝ) :
    ‖Qc w nu (j : ℂ)‖ ^ 2 = 4 * nu ^ 4 * (((2 * j + 1) ^ 2 + (nu * w) ^ 2) * ((2 * j + 2) ^ 2 + (nu * w) ^ 2)
      * ((2 * j - 1) ^ 2 + (nu * w) ^ 2) * ((2 * j) ^ 2 + (nu * w) ^ 2) * ((2 * j - 2) ^ 2 + (nu * w) ^ 2)) := by
  have e : Qc w nu j = ((2 * nu ^ 2 : ℝ) : ℂ) * ((((2 * j + 1 : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I)
      * (((2 * j + 2 : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I) * (((2 * j - 1 : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I)
      * (((2 * j : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I) * (((2 * j - 2 : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I)) := by
    simp only [Qc, al, be]
    push_cast
    ring
  rw [e, norm_mul, norm_mul, norm_mul, norm_mul, norm_mul, mul_pow, mul_pow, mul_pow, mul_pow, mul_pow,
    Complex.norm_real, Real.norm_eq_abs, sq_abs]
  simp only [Complex.sq_norm, normSq_add_mul_I]
  ring

theorem PR_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRg j nu w = j ^ 3 * nu ^ 3 * ev (1 / nu) (nu / j) w famNu.nR := by
  simp only [famNu, ev, PRg]
  push_cast
  field_simp
  ring

theorem PI_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIg j nu w = j ^ 3 * nu ^ 3 * ev (1 / nu) (nu / j) w famNu.nI := by
  simp only [famNu, ev, PIg]
  push_cast
  field_simp
  ring

theorem prod_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    ((2 * j + 1) ^ 2 + (nu * w) ^ 2) * ((2 * j + 2) ^ 2 + (nu * w) ^ 2) * ((2 * j - 1) ^ 2 + (nu * w) ^ 2)
      * ((2 * j) ^ 2 + (nu * w) ^ 2) * ((2 * j - 2) ^ 2 + (nu * w) ^ 2)
      = j ^ 10 * evP (1 / nu) (nu / j) w famNu.Fs := by
  simp only [famNu, evP, ev]
  push_cast
  field_simp
  ring

/-- ∏F > 0 for j > 2. -/
theorem evP_pos (nu j w : ℝ) (hnu : 0 < nu) (hj : 2 < j) : 0 < evP (1 / nu) (nu / j) w famNu.Fs := by
  have h := prod_scale nu j w hnu.ne' (by linarith)
  have hj1 : (0 : ℝ) < 2 * j - 2 := by linarith
  have hp : 0 < ((2 * j + 1) ^ 2 + (nu * w) ^ 2) * ((2 * j + 2) ^ 2 + (nu * w) ^ 2)
      * ((2 * j - 1) ^ 2 + (nu * w) ^ 2) * ((2 * j) ^ 2 + (nu * w) ^ 2) * ((2 * j - 2) ^ 2 + (nu * w) ^ 2) := by
    have : (0 : ℝ) < 2 * j - 1 := by linarith
    positivity
  rw [h] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- **‖C‖²·4j⁴∏F = p²ν²(n_R² + n_I²)** at s = 1/ν, u = ν/j, for ν > 0 and j > 2. -/
theorem norm_C_sq (nu j w p : ℝ) (hnu : 0 < nu) (hj : 2 < j) :
    ‖Cg (M3 nu p) w nu id 2 (j : ℂ)‖ ^ 2 * (4 * j ^ 4 * evP (1 / nu) (nu / j) w famNu.Fs)
      = p ^ 2 * nu ^ 2 * (ev (1 / nu) (nu / j) w famNu.nR ^ 2 + ev (1 / nu) (nu / j) w famNu.nI ^ 2) := by
  have hj0 : (0 : ℝ) < j := by linarith
  have hQ := Cg_mul w nu p hj
  rw [PRg_cast, PIg_cast] at hQ
  have hN : ‖Cg (M3 nu p) w nu id 2 (j : ℂ)‖ ^ 2 * ‖Qc w nu j‖ ^ 2 = p ^ 2 * (PRg j nu w ^ 2 + PIg j nu w ^ 2) := by
    rw [← mul_pow, ← norm_mul, hQ, norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs, mul_comm I,
      Complex.sq_norm, normSq_add_mul_I]
  rw [sq_norm_Qc, prod_scale nu j w hnu.ne' hj0.ne', PR_scale nu j w hnu.ne' hj0.ne',
    PI_scale nu j w hnu.ne' hj0.ne'] at hN
  have hk : nu ^ 4 * j ^ 6 ≠ 0 := by positivity
  apply mul_left_cancel₀ hk
  linear_combination hN

theorem ω_ge : (38221 / 10000 : ℝ) ≤ ω := by
  unfold ω
  rw [le_div_iff₀ (by norm_num)]
  nlinarith [Real.pi_gt_d6]

theorem ω_le : ω ≤ (38222 / 10000 : ℝ) := by
  unfold ω
  rw [div_le_iff₀ (by norm_num)]
  nlinarith [Real.pi_lt_d6]

/-! ## The bound -/

/-- **§10.2's sup for the family ν of μ = ν:** j²‖C_ν‖ ≤ 1.1028|p|ν for every natural ν ≥ 3 and j ≥ 2ν, component 0
of `hC` in `Route3Split.lean`. -/
theorem C_zero_nu_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 (nu : ℝ) p) ω nu id 2 j‖ ≤ 11028 / 10000 * |p| * nu / (j : ℝ) ^ 2 := by
  have hnu' : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hjn' : 2 * (nu : ℝ) ≤ j := by exact_mod_cast hjn
  have hj : (2 : ℝ) < j := by linarith
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : (0 : ℝ) < nu := by linarith
  rw [show ((j : ℕ) : ℂ) = (((j : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast j).symm]
  have hE := evP_pos nu j ω hn0 hj
  have hsq := norm_C_sq nu j ω p hn0 hj
  have hcov := famNu.cover_sound (n := 24) (by norm_num) (by norm_num) famNu_cover (s := 1 / (nu : ℝ))
    (u := (nu : ℝ) / j) (w := ω) (by positivity) (by rw [div_le_iff₀ hn0]; linarith) (by positivity)
    (by rw [div_le_iff₀ hj0]; linarith) (by push_cast; exact ω_ge) (by push_cast; exact ω_le)
  have hK : ((famNu.K : ℚ) : ℝ) = 4 * (11028 / 10000) ^ 2 := by
    simp only [famNu]
    push_cast
    ring
  rw [hK] at hcov
  rw [← sq_le_sq₀ (norm_nonneg _) (by positivity)]
  have hpos : 0 < 4 * (j : ℝ) ^ 4 * evP (1 / (nu : ℝ)) ((nu : ℝ) / j) ω famNu.Fs := by positivity
  refine le_of_mul_le_mul_right ?_ hpos
  rw [hsq]
  calc p ^ 2 * (nu : ℝ) ^ 2 * (ev (1 / (nu : ℝ)) ((nu : ℝ) / j) ω famNu.nR ^ 2
        + ev (1 / (nu : ℝ)) ((nu : ℝ) / j) ω famNu.nI ^ 2)
      ≤ p ^ 2 * (nu : ℝ) ^ 2 * (4 * (11028 / 10000) ^ 2 * evP (1 / (nu : ℝ)) ((nu : ℝ) / j) ω famNu.Fs) := by
        gcongr
    _ = (11028 / 10000 * |p| * nu / (j : ℝ) ^ 2) ^ 2
          * (4 * (j : ℝ) ^ 4 * evP (1 / (nu : ℝ)) ((nu : ℝ) / j) ω famNu.Fs) := by
        have hj4 : (j : ℝ) ^ 4 ≠ 0 := by positivity
        have e : (11028 / 10000 * |p| * (nu : ℝ) / (j : ℝ) ^ 2) ^ 2
            = (11028 / 10000) ^ 2 * |p| ^ 2 * (nu : ℝ) ^ 2 / (j : ℝ) ^ 4 := by ring
        rw [e, sq_abs, div_mul_eq_mul_div, eq_div_iff hj4]
        ring

/-- `hC`'s component 0 in the form `tail_split_zero_W` takes. -/
theorem hC_zero (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖![Cg (M3 (nu : ℝ) p) ω nu id 2 j, Cg (M3 (nu : ℝ) p) ω nu id 1 j, Cg (M3 (nu : ℝ) p) ω nu id 0 j] 0‖
      ≤ ![11028 / 10000, 10454 / 10000, 95300 / 100000] 0 * |p| * (nu : ℝ) ^ ![1, 2, 2] 0 / (j : ℝ) ^ 2 := by
  simpa using C_zero_nu_le nu j p hnu hjn

/-! ## Controls -/

/-- The check fails on the 13 × 13 grid. -/
theorem control_cover12 : famNu.cover 12 (38221 / 10000) (38222 / 10000) = false := by decide +kernel

/-- The family with S = 1. -/
def famNu1 : Fam := { famNu with K := 4 }

/-- The point s = 1/3, u = 3·10⁻⁴ (ν = 3, j = 10⁴) as a box in s and u. -/
def boxCtl : Box := ⟨1 / 3, 1 / 3, 3 / 10000, 3 / 10000, 38221 / 10000, 38222 / 10000⟩

theorem boxCtl_bad : famNu1.bad boxCtl = true := by decide +kernel

/-- **Control:** j²‖C_ν‖ ≤ |p|ν fails at ν = 3, j = 10⁴, p = 1, so 1.1028 cannot be replaced by 1. -/
theorem control_S_one :
    ¬ ‖Cg (M3 ((3 : ℕ) : ℝ) (1 : ℝ)) ω (3 : ℕ) id 2 (10000 : ℕ)‖ ≤ 1 * |(1 : ℝ)| * (3 : ℕ) / ((10000 : ℕ) : ℝ) ^ 2 := by
  intro hle
  rw [show ((10000 : ℕ) : ℂ) = (((10000 : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast _).symm] at hle
  have hn0 : (0 : ℝ) < ((3 : ℕ) : ℝ) := by norm_num
  have hj : (2 : ℝ) < ((10000 : ℕ) : ℝ) := by norm_num
  have hE := evP_pos _ _ ω hn0 hj
  have hsq := norm_C_sq _ _ ω 1 hn0 hj
  have hmem : boxCtl.mem (1 / ((3 : ℕ) : ℝ)) (((3 : ℕ) : ℝ) / ((10000 : ℕ) : ℝ)) ω := by
    simp only [Box.mem, boxCtl]
    norm_num
    exact ⟨by linarith [ω_ge], by linarith [ω_le]⟩
  have hbad := famNu1.bad_sound hmem boxCtl_bad
  have hK : ((famNu1.K : ℚ) : ℝ) = 4 := by simp [famNu1]
  have e1 : famNu1.Fs = famNu.Fs := rfl
  have e2 : famNu1.nR = famNu.nR := rfl
  have e3 : famNu1.nI = famNu.nI := rfl
  rw [hK, e1, e2, e3] at hbad
  have h0 := norm_nonneg (Cg (M3 ((3 : ℕ) : ℝ) ((1 : ℝ) : ℂ)) ω ((3 : ℕ) : ℝ) id 2 (((10000 : ℕ) : ℝ) : ℂ))
  have hsq' := pow_le_pow_left₀ h0 hle 2
  norm_num at hsq hsq' hbad hE
  nlinarith [mul_le_mul_of_nonneg_right hsq' (le_of_lt (mul_pos (by norm_num : (0 : ℝ) < 40000000000000000) hE))]

end

end DSS.Route3Sup
