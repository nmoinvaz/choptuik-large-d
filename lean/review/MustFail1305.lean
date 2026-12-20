import DSS

/-!
#1305: 22 mutated statements under the proof scripts of the true ones in `DSS/Proposition3Bdd.lean` (row 7 of
proof/FORMAL.md: Proposition 3 with tails that vary with n and stay bounded; the two controls are not copied). This
file must NOT compile. From `lean/`:

    lake env lean review/MustFail1305.lean      -- exit 1, with 28 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkmustfail1305.py`, which copies each true theorem and changes only its statement.
-/

namespace DSS.Proposition3

open Filter Topology Set

noncomputable section

section Bd

variable {α : Type*} {l : Filter α} {f g : α → ℝ}

/-- c·a in place of c, along atTop on ℝ: false at c = 1, since a is unbounded. -/
theorem Bd.wrong_const (c : ℝ) : Bd (atTop : Filter ℝ) fun a => c * a := ⟨|c|, Eventually.of_forall fun _ => le_rfl⟩

/-- f + g⁻¹ in place of f + g: false for g = id along 𝓝[>] 0. -/
theorem Bd.wrong_add (hf : Bd l f) (hg : Bd l g) : Bd l fun a => f a + (g a)⁻¹ := by
  obtain ⟨C, hC⟩ := hf
  obtain ⟨D, hD⟩ := hg
  exact ⟨C + D, (hC.and hD).mono fun a h => (abs_add_le _ _).trans (add_le_add h.1 h.2)⟩

/-- f⁻¹ in place of −f: false for f = id along 𝓝[>] 0. -/
theorem Bd.wrong_neg (hf : Bd l f) : Bd l fun a => (f a)⁻¹ := by
  obtain ⟨C, hC⟩ := hf
  exact ⟨C, hC.mono fun a h => by rwa [abs_neg]⟩

/-- f − g⁻¹ in place of f − g: false for g = id along 𝓝[>] 0. -/
theorem Bd.wrong_sub (hf : Bd l f) (hg : Bd l g) : Bd l fun a => f a - (g a)⁻¹ := by
  simpa only [sub_eq_add_neg] using hf.add hg.neg

/-- f/g in place of f·g: false for f = 1, g = id along 𝓝[>] 0. -/
theorem Bd.wrong_mul (hf : Bd l f) (hg : Bd l g) : Bd l fun a => f a / g a := by
  obtain ⟨C, hC⟩ := hf
  obtain ⟨D, hD⟩ := hg
  refine ⟨C * D, (hC.and hD).mono fun a h => ?_⟩
  rw [abs_mul]
  exact mul_le_mul h.1 h.2 (abs_nonneg _) ((abs_nonneg _).trans h.1)

/-- (f⁻¹)^k in place of f^k: false for f = id along 𝓝[>] 0 and k = 1. -/
theorem Bd.wrong_pow (hf : Bd l f) (k : ℕ) : Bd l fun a => (f a)⁻¹ ^ k := by
  obtain ⟨C, hC⟩ := hf
  exact ⟨C ^ k, hC.mono fun a h => by rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) h k⟩

end Bd

/-- T1 = 1 in place of T1 = 0: false at T0 = T1 = 0, f = Q = 0, since f → 0 and T1 ≠ 1. -/
theorem wrong_orders_vanish_bdd {α : Type*} {l : Filter α} [l.NeBot] {g f Q : α → ℝ} {T0 T1 : ℝ}
    (hg : Tendsto g l (𝓝[>] 0)) (hQ : Bd l Q)
    (hf : ∀ᶠ a in l, g a ^ 2 * f a = T0 + g a ^ 2 * T1 + g a ^ 4 * Q a) :
    Tendsto f l (𝓝 0) ↔ T0 = 0 ∧ T1 = 1 := by
  have g0 : Tendsto g l (𝓝 0) := tendsto_nhdsWithin_iff.1 hg |>.1
  have gne : ∀ᶠ a in l, g a ≠ 0 :=
    (tendsto_nhdsWithin_iff.1 hg).2.mono fun a ha => (Set.mem_Ioi.1 ha).ne'
  obtain ⟨C, hC⟩ := hQ
  have g2 : Tendsto (fun a => g a ^ 2) l (𝓝 0) := by simpa using g0.pow 2
  have hR : Tendsto (fun a => g a ^ 2 * Q a) l (𝓝 0) := by
    refine squeeze_zero_norm' (hC.mono fun a h => ?_) (by simpa using g2.mul_const C)
    rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (sq_nonneg _)]
    exact mul_le_mul_of_nonneg_left h (sq_nonneg _)
  have hT1 : T0 = 0 → ∀ᶠ a in l, f a = T1 + g a ^ 2 * Q a := fun h0 =>
    (hf.and gne).mono fun a h => mul_left_cancel₀ (pow_ne_zero 2 h.2) (by rw [h.1, h0]; ring)
  constructor
  · intro H
    have e1 : Tendsto (fun a => g a ^ 2 * f a) l (𝓝 0) := by simpa using g2.mul H
    have e2 : Tendsto (fun a => g a ^ 2 * f a) l (𝓝 T0) := by
      have := (tendsto_const_nhds (x := T0)).add (g2.mul ((tendsto_const_nhds (x := T1)).add hR))
      rw [zero_mul, add_zero] at this
      refine this.congr' (hf.mono fun a h => ?_)
      dsimp only
      rw [h]; ring
    have h0 : T0 = 0 := tendsto_nhds_unique e2 e1
    refine ⟨h0, tendsto_nhds_unique (?_ : Tendsto f l (𝓝 T1)) H⟩
    have := (tendsto_const_nhds (x := T1)).add hR
    rw [add_zero] at this
    exact this.congr' ((hT1 h0).mono fun a h => h.symm)
  · rintro ⟨h0, h1⟩
    subst h1
    have := (tendsto_const_nhds (x := (0 : ℝ))).add hR
    rw [add_zero] at this
    exact this.congr' ((hT1 h0).mono fun a h => h.symm)

/-- g → +∞ in place of g → 0⁺: false for g = id. -/
theorem wrong_bd_of_tendsto_zero {α : Type*} {l : Filter α} {g : α → ℝ} (hg : Tendsto g l atTop) : Bd l g := by
  refine ⟨1, ?_⟩
  have g0 : Tendsto g l (𝓝 0) := tendsto_nhdsWithin_iff.1 hg |>.1
  filter_upwards [g0.eventually (Metric.closedBall_mem_nhds 0 one_pos)] with a ha
  simpa [Real.dist_eq] using ha

/-- Q3 at 1/g in place of g: false for the tail with Bb = Cb = a2 = 1 and g = n⁻¹, since h¹⁰ Bb Cb a2 is unbounded. -/
theorem wrong_bd_Q3 (J : FastJet) {α : Type*} {l : Filter α} {T : α → FastJet} (hT : TailBd l T) {g : α → ℝ}
    (hg : Tendsto g l (𝓝[>] 0)) : Bd l fun a => Q3 (withTail J (T a)) (g a)⁻¹ := by
  have := bd_of_tendsto_zero hg
  obtain ⟨_, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _⟩ := hT
  simp only [Q3, withTail]
  bd

/-- Q4 at 1/g in place of g: false for Bb = Cb = b2 = 1, g = n⁻¹, since h¹⁰ Bb Cb b2 is unbounded. -/
theorem wrong_bd_Q4 (J : FastJet) {α : Type*} {l : Filter α} {T : α → FastJet} (hT : TailBd l T) {g : α → ℝ}
    (hg : Tendsto g l (𝓝[>] 0)) : Bd l fun a => Q4 (withTail J (T a)) (g a)⁻¹ := by
  have := bd_of_tendsto_zero hg
  obtain ⟨_, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _⟩ := hT
  simp only [Q4, withTail]
  bd

/-- T30 of the tail in place of T30 of J: false with J the zero jet and T the jet with A = 1 and the rest 0: 0 against −1/2. -/
theorem wrong_T30_withTail (J T : FastJet) : T30 (withTail J T) = T30 T := rfl

/-- T31 of the tail in place of T31 of J: false with J the zero jet and T the jet with a1 = 1 and the rest 0: 0 against −1/2. -/
theorem wrong_T31_withTail (J T : FastJet) : T31 (withTail J T) = T31 T := rfl

/-- T40 of the tail in place of T40 of J: false with J the zero jet and T the jet with B = 1 and the rest 0: 0 against 1/2. -/
theorem wrong_T40_withTail (J T : FastJet) : T40 (withTail J T) = T40 T := rfl

/-- T41 of the tail in place of T41 of J: false with J the zero jet and T the jet with b1 = 1 and the rest 0: 0 against 1/2. -/
theorem wrong_T41_withTail (J T : FastJet) : T41 (withTail J T) = T41 T := rfl

/-- only T30 = 0 in place of T30 = 0 ∧ T31 = 0: false for J₀ with a1 = b1 = 0 and zero tails: T30 = 0 and T31 = 1/6. -/
theorem wrong_res3_tendsto_iff_bdd (J : FastJet) {α : Type*} {l : Filter α} [l.NeBot] {T : α → FastJet}
    (hT : TailBd l T) {g : α → ℝ} (hg : Tendsto g l (𝓝[>] 0)) :
    Tendsto (fun a => res3 (withTail J (T a)) (g a)) l (𝓝 0) ↔ T30 J = 0 := by
  have gne : ∀ᶠ a in l, g a ≠ 0 :=
    (tendsto_nhdsWithin_iff.1 hg).2.mono fun a ha => (Set.mem_Ioi.1 ha).ne'
  refine orders_vanish_bdd hg (bd_Q3 J hT hg) (gne.mono fun a ha => ?_)
  rw [expand3 _ ha, T30_withTail, T31_withTail]

/-- only T40 = 0 in place of T40 = 0 ∧ T41 = 0: false for J₀ with a1 = b1 = 0 and zero tails: T40 = 0 and T41 = 1/2. -/
theorem wrong_res4_tendsto_iff_bdd (J : FastJet) {α : Type*} {l : Filter α} [l.NeBot] {T : α → FastJet}
    (hT : TailBd l T) {g : α → ℝ} (hg : Tendsto g l (𝓝[>] 0)) :
    Tendsto (fun a => res4 (withTail J (T a)) (g a)) l (𝓝 0) ↔ T40 J = 0 := by
  have gne : ∀ᶠ a in l, g a ≠ 0 :=
    (tendsto_nhdsWithin_iff.1 hg).2.mono fun a ha => (Set.mem_Ioi.1 ha).ne'
  refine orders_vanish_bdd hg (bd_Q4 J hT hg) (gne.mono fun a ha => ?_)
  rw [expand4 _ ha, T40_withTail, T41_withTail]

/-- ¬Transport J in place of Transport J: false for every Fast J with zero tails, since the true statement makes the two sides agree. -/
theorem wrong_proposition3_bdd {J : FastJet} (hF : Fast J) {T : ℝ → FastJet} (hT : TailBd atTop T) :
    (∃ a1 b1 : ℝ,
      Tendsto (fun n => lin3 n J.x J.w (bg (withTail J (T n)) (√n)⁻¹)
        (pert (withTail { J with a1 := a1, b1 := b1 } (T n)) (√n)⁻¹)) atTop (𝓝 0) ∧
      Tendsto (fun n => lin4 n J.x J.w (bg (withTail J (T n)) (√n)⁻¹)
        (pert (withTail { J with a1 := a1, b1 := b1 } (T n)) (√n)⁻¹)) atTop (𝓝 0))
      ↔ ¬ Transport J := by
  have key3 : ∀ J' : FastJet, Tendsto (fun n => lin3 n J'.x J'.w (bg (withTail J' (T n)) (√n)⁻¹)
      (pert (withTail J' (T n)) (√n)⁻¹)) atTop (𝓝 0) ↔ T30 J' = 0 ∧ T31 J' = 0 := fun J' => by
    rw [← res3_tendsto_iff_bdd J' hT tendsto_h]
    refine tendsto_congr' ?_
    filter_upwards [eventually_gt_atTop 0] with n hn
    exact (res3_sqrt (withTail J' (T n)) hn).symm
  have key4 : ∀ J' : FastJet, Tendsto (fun n => lin4 n J'.x J'.w (bg (withTail J' (T n)) (√n)⁻¹)
      (pert (withTail J' (T n)) (√n)⁻¹)) atTop (𝓝 0) ↔ T40 J' = 0 ∧ T41 J' = 0 := fun J' => by
    rw [← res4_tendsto_iff_bdd J' hT tendsto_h]
    refine tendsto_congr' ?_
    filter_upwards [eventually_gt_atTop 0] with n hn
    exact (res4_sqrt (withTail J' (T n)) hn).symm
  have lead := (leading_B (A := J.A) (B := J.B) hF.x0 hF.dPhi_mul).2 hF.B
  rw [← solvable_iff hF]
  refine exists_congr fun a1 => exists_congr fun b1 => ?_
  refine (and_congr (key3 { J with a1 := a1, b1 := b1 }) (key4 { J with a1 := a1, b1 := b1 })).trans ?_
  constructor
  · rintro ⟨⟨-, h3⟩, -, h4⟩
    exact ⟨h3, h4⟩
  · rintro ⟨h3, h4⟩
    exact ⟨⟨lead.1, h3⟩, lead.2, h4⟩

/-- A = 2 in J₁: false, B = 1/3 against 2/3. -/
theorem wrong_fast_J1 : Fast { J1 with A := 2 } := ⟨by norm_num [J1], by norm_num [J1], by norm_num [J1], by norm_num [J1],
  by norm_num [J1], by norm_num [J1]⟩

/-- n in place of n⁻¹: false at n = 2: 1/2 against 2. -/
theorem wrong_h_sq {n : ℝ} (hn : 0 < n) : ((√n)⁻¹) ^ 2 = n := by rw [inv_pow, Real.sq_sqrt hn.le]

/-- n⁻¹ ^ (k + 1) in place of n⁻¹ ^ k: false at n = 2, k = 0: 1 against 1/2. -/
theorem wrong_h_pow {n : ℝ} (hn : 0 < n) (k : ℕ) : ((√n)⁻¹) ^ (2 * k) = n⁻¹ ^ (k + 1) := by rw [pow_mul, h_sq hn]

/-- a1 = b1 = 0 in the perturbation on the right: false at x = 1/2, Φ′ = 1, a1 = 1, the rest 0: 1/4 + h² − 1/2 against 0. -/
theorem wrong_lin3_withTail (J T : FastJet) (a1 b1 : ℝ) {n : ℝ} (hn : 0 < n) :
    lin3 n J.x J.w (bg (withTail J T) (√n)⁻¹) (pert (withTail { J with a1 := a1, b1 := b1 } T) (√n)⁻¹) =
      res3 (withTail J T) (√n)⁻¹ :=
  (res3_sqrt (withTail { J with a1 := a1, b1 := b1 } T) hn).symm

/-- res3 in place of res4: false at x = 1/2, Φ′ = 1, a1 = 1, the rest 0: lin4 gives 1/2, lin3 gives 1/4 + h² − 1/2. -/
theorem wrong_lin4_withTail (J T : FastJet) (a1 b1 : ℝ) {n : ℝ} (hn : 0 < n) :
    lin4 n J.x J.w (bg (withTail J T) (√n)⁻¹) (pert (withTail { J with a1 := a1, b1 := b1 } T) (√n)⁻¹) =
      res3 (withTail { J with a1 := a1, b1 := b1 } T) (√n)⁻¹ :=
  (res4_sqrt (withTail { J with a1 := a1, b1 := b1 } T) hn).symm

end

end DSS.Proposition3
