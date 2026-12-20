/-
Proposition 3 with tails that vary with n (#1305, row 7 of proof/FORMAL.md): `proposition3_bdd`. The leading data of a
jet J are fixed, the tails T n (the background p and m, the O(ε²) parts of b and c, a₂, b₂, the derivatives of a₁ and
b₁, and β, γ) change with n and stay bounded as n → ∞. Then a₁, b₁ can be chosen so that e^(nΦ)·δE3 and e^(nΦ)·δE4
tend to 0 exactly when A satisfies eq:transport at the point. Two controls show that boundedness cannot be dropped in
either direction: a tail of size n² (`control_unbounded_if`) and tails of size n (`control_unbounded_onlyif`).
-/
import DSS.Proposition3

namespace DSS.Proposition3

open Filter Topology Set

/-- f is bounded along l: |f| ≤ C eventually. -/
def Bd {α : Type*} (l : Filter α) (f : α → ℝ) : Prop := ∃ C, ∀ᶠ a in l, |f a| ≤ C

section Bd

variable {α : Type*} {l : Filter α} {f g : α → ℝ}

theorem Bd.const (c : ℝ) : Bd l fun _ => c := ⟨|c|, Eventually.of_forall fun _ => le_rfl⟩

theorem Bd.add (hf : Bd l f) (hg : Bd l g) : Bd l fun a => f a + g a := by
  obtain ⟨C, hC⟩ := hf
  obtain ⟨D, hD⟩ := hg
  exact ⟨C + D, (hC.and hD).mono fun a h => (abs_add_le _ _).trans (add_le_add h.1 h.2)⟩

theorem Bd.neg (hf : Bd l f) : Bd l fun a => -f a := by
  obtain ⟨C, hC⟩ := hf
  exact ⟨C, hC.mono fun a h => by rwa [abs_neg]⟩

theorem Bd.sub (hf : Bd l f) (hg : Bd l g) : Bd l fun a => f a - g a := by
  simpa only [sub_eq_add_neg] using hf.add hg.neg

theorem Bd.mul (hf : Bd l f) (hg : Bd l g) : Bd l fun a => f a * g a := by
  obtain ⟨C, hC⟩ := hf
  obtain ⟨D, hD⟩ := hg
  refine ⟨C * D, (hC.and hD).mono fun a h => ?_⟩
  rw [abs_mul]
  exact mul_le_mul h.1 h.2 (abs_nonneg _) ((abs_nonneg _).trans h.1)

theorem Bd.pow (hf : Bd l f) (k : ℕ) : Bd l fun a => f a ^ k := by
  obtain ⟨C, hC⟩ := hf
  exact ⟨C ^ k, hC.mono fun a h => by rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) h k⟩

end Bd

/-- Closes `Bd l f` for f a polynomial in bounded families and constants. -/
macro "bd" : tactic => `(tactic| with_reducible repeat (first
    | exact Bd.const _ | assumption | apply Bd.add | apply Bd.sub
    | apply Bd.mul | apply Bd.neg | apply Bd.pow))

/-- `orders_vanish` with a remainder Q that depends on the point of the filter and is only bounded. -/
theorem orders_vanish_bdd {α : Type*} {l : Filter α} [l.NeBot] {g f Q : α → ℝ} {T0 T1 : ℝ}
    (hg : Tendsto g l (𝓝[>] 0)) (hQ : Bd l Q)
    (hf : ∀ᶠ a in l, g a ^ 2 * f a = T0 + g a ^ 2 * T1 + g a ^ 4 * Q a) :
    Tendsto f l (𝓝 0) ↔ T0 = 0 ∧ T1 = 0 := by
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

/-- The jet with J's leading data (the point, ω, Φ′, G₁, the amplitudes A, B with their derivatives and the
corrections a1, b1) and T's tails. -/
def withTail (J T : FastJet) : FastJet :=
  { T with
    x := J.x, w := J.w, dPhi := J.dPhi, G1 := J.G1, A := J.A, Ax := J.Ax, At := J.At, B := J.B, Bx := J.Bx
    Bt := J.Bt, a1 := J.a1, b1 := J.b1 }

/-- The tails of a family of jets are bounded along l. -/
structure TailBd {α : Type*} (l : Filter α) (T : α → FastJet) : Prop where
  Pb : Bd l fun a => (T a).Pb
  Pbx : Bd l fun a => (T a).Pbx
  Pbt : Bd l fun a => (T a).Pbt
  Mb : Bd l fun a => (T a).Mb
  Mbx : Bd l fun a => (T a).Mbx
  Mbt : Bd l fun a => (T a).Mbt
  Bb : Bd l fun a => (T a).Bb
  Cb : Bd l fun a => (T a).Cb
  a1x : Bd l fun a => (T a).a1x
  a1t : Bd l fun a => (T a).a1t
  b1x : Bd l fun a => (T a).b1x
  b1t : Bd l fun a => (T a).b1t
  a2 : Bd l fun a => (T a).a2
  a2x : Bd l fun a => (T a).a2x
  a2t : Bd l fun a => (T a).a2t
  b2 : Bd l fun a => (T a).b2
  b2x : Bd l fun a => (T a).b2x
  b2t : Bd l fun a => (T a).b2t
  be : Bd l fun a => (T a).be
  ga : Bd l fun a => (T a).ga

theorem bd_of_tendsto_zero {α : Type*} {l : Filter α} {g : α → ℝ} (hg : Tendsto g l (𝓝[>] 0)) : Bd l g := by
  refine ⟨1, ?_⟩
  have g0 : Tendsto g l (𝓝 0) := tendsto_nhdsWithin_iff.1 hg |>.1
  filter_upwards [g0.eventually (Metric.closedBall_mem_nhds 0 one_pos)] with a ha
  simpa [Real.dist_eq] using ha

theorem bd_Q3 (J : FastJet) {α : Type*} {l : Filter α} {T : α → FastJet} (hT : TailBd l T) {g : α → ℝ}
    (hg : Tendsto g l (𝓝[>] 0)) : Bd l fun a => Q3 (withTail J (T a)) (g a) := by
  have := bd_of_tendsto_zero hg
  obtain ⟨_, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _⟩ := hT
  simp only [Q3, withTail]
  bd

theorem bd_Q4 (J : FastJet) {α : Type*} {l : Filter α} {T : α → FastJet} (hT : TailBd l T) {g : α → ℝ}
    (hg : Tendsto g l (𝓝[>] 0)) : Bd l fun a => Q4 (withTail J (T a)) (g a) := by
  have := bd_of_tendsto_zero hg
  obtain ⟨_, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _, _⟩ := hT
  simp only [Q4, withTail]
  bd

theorem T30_withTail (J T : FastJet) : T30 (withTail J T) = T30 J := rfl

theorem T31_withTail (J T : FastJet) : T31 (withTail J T) = T31 J := rfl

theorem T40_withTail (J T : FastJet) : T40 (withTail J T) = T40 J := rfl

theorem T41_withTail (J T : FastJet) : T41 (withTail J T) = T41 J := rfl

/-- `res3_tendsto_iff` with tails that vary along l and stay bounded. -/
theorem res3_tendsto_iff_bdd (J : FastJet) {α : Type*} {l : Filter α} [l.NeBot] {T : α → FastJet}
    (hT : TailBd l T) {g : α → ℝ} (hg : Tendsto g l (𝓝[>] 0)) :
    Tendsto (fun a => res3 (withTail J (T a)) (g a)) l (𝓝 0) ↔ T30 J = 0 ∧ T31 J = 0 := by
  have gne : ∀ᶠ a in l, g a ≠ 0 :=
    (tendsto_nhdsWithin_iff.1 hg).2.mono fun a ha => (Set.mem_Ioi.1 ha).ne'
  refine orders_vanish_bdd hg (bd_Q3 J hT hg) (gne.mono fun a ha => ?_)
  rw [expand3 _ ha, T30_withTail, T31_withTail]

theorem res4_tendsto_iff_bdd (J : FastJet) {α : Type*} {l : Filter α} [l.NeBot] {T : α → FastJet}
    (hT : TailBd l T) {g : α → ℝ} (hg : Tendsto g l (𝓝[>] 0)) :
    Tendsto (fun a => res4 (withTail J (T a)) (g a)) l (𝓝 0) ↔ T40 J = 0 ∧ T41 J = 0 := by
  have gne : ∀ᶠ a in l, g a ≠ 0 :=
    (tendsto_nhdsWithin_iff.1 hg).2.mono fun a ha => (Set.mem_Ioi.1 ha).ne'
  refine orders_vanish_bdd hg (bd_Q4 J hT hg) (gne.mono fun a ha => ?_)
  rw [expand4 _ ha, T40_withTail, T41_withTail]

/-- **Proposition 3 with tails that vary with n.** The leading data of J are fixed and the tails T n (the background
p, m, the O(ε²) parts of b and c, a₂, b₂, the derivatives of a₁, b₁, and β, γ) are bounded as n → ∞. Then a₁, b₁ can
be chosen so that e^(nΦ)·δE3 and e^(nΦ)·δE4 tend to 0 exactly when A satisfies eq:transport at the point. -/
theorem proposition3_bdd {J : FastJet} (hF : Fast J) {T : ℝ → FastJet} (hT : TailBd atTop T) :
    (∃ a1 b1 : ℝ,
      Tendsto (fun n => lin3 n J.x J.w (bg (withTail J (T n)) (√n)⁻¹)
        (pert (withTail { J with a1 := a1, b1 := b1 } (T n)) (√n)⁻¹)) atTop (𝓝 0) ∧
      Tendsto (fun n => lin4 n J.x J.w (bg (withTail J (T n)) (√n)⁻¹)
        (pert (withTail { J with a1 := a1, b1 := b1 } (T n)) (√n)⁻¹)) atTop (𝓝 0))
      ↔ Transport J := by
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

/-! ## Controls -/

/-- A jet at x = 1/2 with ω = 0, G₁ = 0, A = 1, Aₓ = 0, A_θ = 0 and the B of a fast mode, which does not satisfy
eq:transport. -/
noncomputable def J1 : FastJet :=
  ⟨1 / 2, 0, 8 / 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1 / 3, -8 / 9, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0⟩

theorem fast_J1 : Fast J1 := ⟨by norm_num [J1], by norm_num [J1], by norm_num [J1], by norm_num [J1],
  by norm_num [J1], by norm_num [J1]⟩

theorem h_sq {n : ℝ} (hn : 0 < n) : ((√n)⁻¹) ^ 2 = n⁻¹ := by rw [inv_pow, Real.sq_sqrt hn.le]

theorem h_pow {n : ℝ} (hn : 0 < n) (k : ℕ) : ((√n)⁻¹) ^ (2 * k) = n⁻¹ ^ k := by rw [pow_mul, h_sq hn]

theorem lin3_withTail (J T : FastJet) (a1 b1 : ℝ) {n : ℝ} (hn : 0 < n) :
    lin3 n J.x J.w (bg (withTail J T) (√n)⁻¹) (pert (withTail { J with a1 := a1, b1 := b1 } T) (√n)⁻¹) =
      res3 (withTail { J with a1 := a1, b1 := b1 } T) (√n)⁻¹ :=
  (res3_sqrt (withTail { J with a1 := a1, b1 := b1 } T) hn).symm

theorem lin4_withTail (J T : FastJet) (a1 b1 : ℝ) {n : ℝ} (hn : 0 < n) :
    lin4 n J.x J.w (bg (withTail J T) (√n)⁻¹) (pert (withTail { J with a1 := a1, b1 := b1 } T) (√n)⁻¹) =
      res4 (withTail { J with a1 := a1, b1 := b1 } T) (√n)⁻¹ :=
  (res4_sqrt (withTail { J with a1 := a1, b1 := b1 } T) hn).symm

/-- **Control.** A tail Bb of size n², so that δb = ε²·Bb is of order 1, breaks the "if" direction of
`proposition3_bdd`: J0 satisfies eq:transport, but h²·e^(nΦ)·δE3 tends to −A = −1 whatever a1 and b1 are. -/
theorem control_unbounded_if : ¬ ∀ (J : FastJet) (T : ℝ → FastJet), Fast J → Transport J →
    ∃ a1 b1 : ℝ,
      Tendsto (fun n => lin3 n J.x J.w (bg (withTail J (T n)) (√n)⁻¹)
        (pert (withTail { J with a1 := a1, b1 := b1 } (T n)) (√n)⁻¹)) atTop (𝓝 0) ∧
      Tendsto (fun n => lin4 n J.x J.w (bg (withTail J (T n)) (√n)⁻¹)
        (pert (withTail { J with a1 := a1, b1 := b1 } (T n)) (√n)⁻¹)) atTop (𝓝 0) := by
  intro H
  obtain ⟨a1, b1, h3, -⟩ := H J0 (fun n => { J0 with Bb := n ^ 2 }) fast_J0 (by norm_num [Transport, J0])
  have g0 : Tendsto (fun n : ℝ => (√n)⁻¹) atTop (𝓝 0) := (tendsto_nhdsWithin_iff.1 tendsto_h).1
  have e1 := (g0.pow 2).mul h3
  rw [zero_pow two_ne_zero, zero_mul] at e1
  set J' : FastJet := { J0 with a1 := a1, b1 := b1 }
  have v : Continuous fun h : ℝ => h ^ 2 * T31 J' - 1 + h ^ 2 * (1 - a1) + 2 * h ^ 4 * a1 := by fun_prop
  have e2 := (v.tendsto 0).comp g0
  norm_num at e2
  refine absurd (tendsto_nhds_unique (e2.congr' ?_) e1) (by norm_num)
  filter_upwards [eventually_gt_atTop 0] with n hn
  have hh : (√n)⁻¹ ≠ 0 := inv_ne_zero (Real.sqrt_pos.2 hn).ne'
  rw [Function.comp_apply, lin3_withTail _ _ _ _ hn, expand3 _ hh, T30_withTail, T31_withTail]
  have h4 := h_pow hn 2
  have h6 := h_pow hn 3
  have h8 := h_pow hn 4
  have h10 := h_pow hn 5
  norm_num only at h4 h6 h8 h10
  simp only [T30, Q3, withTail, J', J0, h_sq hn, h4, h6, h8, h10]
  field_simp
  ring

/-- **Control.** Tails a1x = 4n and b1x = 4n/3, of size n, break the "only if" direction of `proposition3_bdd`: J1
does not satisfy eq:transport, but with a1 = b1 = 0 these tails cancel the order-1 parts, and e^(nΦ)·δE3 and
e^(nΦ)·δE4 vanish for every n > 0. -/
theorem control_unbounded_onlyif : ¬ ∀ (J : FastJet) (T : ℝ → FastJet), Fast J →
    (∃ a1 b1 : ℝ,
      Tendsto (fun n => lin3 n J.x J.w (bg (withTail J (T n)) (√n)⁻¹)
        (pert (withTail { J with a1 := a1, b1 := b1 } (T n)) (√n)⁻¹)) atTop (𝓝 0) ∧
      Tendsto (fun n => lin4 n J.x J.w (bg (withTail J (T n)) (√n)⁻¹)
        (pert (withTail { J with a1 := a1, b1 := b1 } (T n)) (√n)⁻¹)) atTop (𝓝 0)) → Transport J := by
  intro H
  have hT : ¬ Transport J1 := by norm_num [Transport, J1]
  refine hT (H J1 (fun n => { J1 with a1x := 4 * n, b1x := 4 / 3 * n }) fast_J1 ⟨0, 0, ?_, ?_⟩)
  · refine tendsto_const_nhds.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with n hn
    have hh : (√n)⁻¹ ≠ 0 := inv_ne_zero (Real.sqrt_pos.2 hn).ne'
    rw [lin3_withTail _ _ _ _ hn]
    refine mul_left_cancel₀ (pow_ne_zero 2 hh) ?_
    rw [expand3 _ hh, T30_withTail, T31_withTail]
    have h4 := h_pow hn 2
    have h6 := h_pow hn 3
    have h8 := h_pow hn 4
    have h10 := h_pow hn 5
    norm_num only at h4 h6 h8 h10
    simp only [T30, T31, Q3, withTail, J1, h_sq hn, h4, h6, h8, h10]
    field_simp
    ring
  · refine tendsto_const_nhds.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with n hn
    have hh : (√n)⁻¹ ≠ 0 := inv_ne_zero (Real.sqrt_pos.2 hn).ne'
    rw [lin4_withTail _ _ _ _ hn]
    refine mul_left_cancel₀ (pow_ne_zero 2 hh) ?_
    rw [expand4 _ hh, T40_withTail, T41_withTail]
    have h4 := h_pow hn 2
    have h6 := h_pow hn 3
    have h8 := h_pow hn 4
    have h10 := h_pow hn 5
    norm_num only at h4 h6 h8 h10
    simp only [T40, T41, Q4, withTail, J1, h_sq hn, h4, h6, h8, h10]
    field_simp
    ring

end DSS.Proposition3
