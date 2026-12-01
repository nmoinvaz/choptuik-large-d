import Mathlib

/-!
# The hooked series' defect is affine in κ below order 2N (#1129, H3)

The hook (`ampl.py run` with `B0K=κ`) sets order N of every field to κ times its value and recomputes the orders above
it. A family of series `a κ : ℕ → R` is *hooked-affine* (N, M) when its orders below N do not depend on κ and its
orders below M are affine in κ. A Cauchy product keeps the property below min(M, 2N), since a term a_i b_j with
i + j < 2N has i < N or j < N (`cauchy_hookedAffine`); sums and κ-free multiples keep it too. An affine defect that
vanishes at κ = 1, where the hooked series is the unhooked one, equals (1 − κ) times its value at κ = 0
(`defect_eq`): the identity H3's T0 (b) checks, 1e-383.0 at D 1e3 (raw I1129-mac, `planted/carry/h3_D1000.log`).

Controls: the bound 2N is sharp (`cauchy_not_affine_at_two_mul`: order 2N of a square is κ²), and `defect_eq` needs
its vanishing hypothesis (`defect_eq_needs_vanishing`).

Outside Lean: that the code's recurrence and residuals are such expressions (sums of products of the fields' series
with κ-free coefficients, and division by κ-free order-0 pivots), and that the κ = 1 defect vanishes: at κ = 1 the
hook changes nothing, and the base series solves its recurrence by construction.
-/

namespace DSS.HookDefect

open Finset

variable {R : Type*} [CommRing R]

/-- `f` is affine in κ. -/
def Affine (f : R → R) : Prop := ∃ p q : R, ∀ κ, f κ = p + κ * q

/-- Orders below `N` do not depend on κ, and orders below `M` are affine in κ. -/
structure HookedAffine (N M : ℕ) (a : R → ℕ → R) : Prop where
  const : ∀ k < N, ∀ κ, a κ k = a 0 k
  aff : ∀ k < M, Affine fun κ => a κ k

/-- Coefficient `k` of the product of two series. -/
def cauchy (a b : ℕ → R) (k : ℕ) : R := ∑ ij ∈ antidiagonal k, a ij.1 * b ij.2

theorem affine_const (c : R) : Affine fun _ : R => c := ⟨c, 0, fun κ => by ring⟩

theorem affine_add {f g : R → R} (hf : Affine f) (hg : Affine g) : Affine (f + g) := by
  obtain ⟨p, q, h⟩ := hf
  obtain ⟨p', q', h'⟩ := hg
  exact ⟨p + p', q + q', fun κ => by simp only [Pi.add_apply, h, h']; ring⟩

theorem affine_const_mul (c : R) {f : R → R} (hf : Affine f) : Affine fun κ => c * f κ := by
  obtain ⟨p, q, h⟩ := hf
  exact ⟨c * p, c * q, fun κ => by simp only [h]; ring⟩

theorem affine_mul_const (c : R) {f : R → R} (hf : Affine f) : Affine fun κ => f κ * c := by
  obtain ⟨p, q, h⟩ := hf
  exact ⟨p * c, q * c, fun κ => by simp only [h]; ring⟩

theorem affine_sum {ι : Type*} (s : Finset ι) (f : ι → R → R) (hf : ∀ i ∈ s, Affine (f i)) :
    Affine fun κ => ∑ i ∈ s, f i κ := by
  have : (fun κ => ∑ i ∈ s, f i κ) = ∑ i ∈ s, f i := by
    funext κ
    rw [Finset.sum_apply]
  rw [this]
  exact Finset.sum_induction _ Affine (fun _ _ => affine_add) ⟨0, 0, fun _ => by simp⟩ hf

/-- The hook itself: orders below `N` are the base series', order `N` is κ times it. -/
theorem hook_start (y : ℕ → R) (N : ℕ) :
    HookedAffine N (N + 1) fun κ k => if k < N then y k else κ * y k := by
  refine ⟨fun k hk κ => by simp [hk], fun k _ => ?_⟩
  by_cases hk : k < N
  · simpa [hk] using affine_const (y k)
  · exact ⟨0, y k, fun κ => by simp [hk]⟩

/-- A recomputed order: a κ-free multiple of an affine right-hand side. -/
theorem recomputed (c : R) {r : R → R} (hr : Affine r) : Affine fun κ => c * r κ := affine_const_mul c hr

/-- A term a_i b_j with i + j < 2N has i < N or j < N. -/
theorem lt_or_lt_of_add_lt_two_mul {i j N : ℕ} (h : i + j < 2 * N) : i < N ∨ j < N := by omega

/-- Cauchy products keep the property below min(M, 2N). -/
theorem cauchy_hookedAffine {N M : ℕ} {a b : R → ℕ → R} (ha : HookedAffine N M a) (hb : HookedAffine N M b) :
    HookedAffine N (min M (2 * N)) fun κ => cauchy (a κ) (b κ) := by
  refine ⟨fun k hk κ => ?_, fun k hk => ?_⟩
  · unfold cauchy
    refine Finset.sum_congr rfl fun ij hij => ?_
    have hs : ij.1 + ij.2 = k := Finset.HasAntidiagonal.mem_antidiagonal.mp hij
    rw [ha.const ij.1 (by omega) κ, hb.const ij.2 (by omega) κ]
  · unfold cauchy
    refine affine_sum _ (fun (ij : ℕ × ℕ) κ => a κ ij.1 * b κ ij.2) fun ij hij => ?_
    have hs : ij.1 + ij.2 = k := Finset.HasAntidiagonal.mem_antidiagonal.mp hij
    have hkM : k < M := lt_of_lt_of_le hk (min_le_left _ _)
    have hk2 : k < 2 * N := lt_of_lt_of_le hk (min_le_right _ _)
    rcases lt_or_lt_of_add_lt_two_mul (hs ▸ hk2) with hi | hj
    · have e : (fun κ => a κ ij.1 * b κ ij.2) = fun κ => a 0 ij.1 * b κ ij.2 := by
        funext κ
        rw [ha.const ij.1 hi κ]
      rw [e]
      exact affine_const_mul _ (hb.aff ij.2 (by omega))
    · have e : (fun κ => a κ ij.1 * b κ ij.2) = fun κ => a κ ij.1 * b 0 ij.2 := by
        funext κ
        rw [hb.const ij.2 hj κ]
      rw [e]
      exact affine_mul_const _ (ha.aff ij.1 (by omega))

/-- A product of three series, as in the fields' cubic terms: still affine below 2N. -/
theorem cauchy3_hookedAffine {N M : ℕ} {a b c : R → ℕ → R} (ha : HookedAffine N M a) (hb : HookedAffine N M b)
    (hc : HookedAffine N M c) :
    HookedAffine N (min M (2 * N)) fun κ => cauchy (cauchy (a κ) (b κ)) (c κ) := by
  have hab := cauchy_hookedAffine ha hb
  have hc' : HookedAffine N (min M (2 * N)) c :=
    ⟨hc.const, fun k hk => hc.aff k (lt_of_lt_of_le hk (min_le_left _ _))⟩
  have h := cauchy_hookedAffine hab hc'
  rwa [min_assoc, min_self] at h

/-- H3's T0 (b): an affine defect that vanishes at κ = 1 is (1 − κ) times its value at κ = 0. -/
theorem defect_eq {f : R → R} (hf : Affine f) (h1 : f 1 = 0) (κ : R) : f κ = (1 - κ) * f 0 := by
  obtain ⟨p, q, h⟩ := hf
  have h1' : p + 1 * q = 0 := by rw [← h]; exact h1
  rw [h κ, h 0]
  linear_combination κ * h1'

/-! ## Controls -/

/-- κ² is not affine (over ℚ). -/
theorem not_affine_sq : ¬ Affine fun κ : ℚ => κ ^ 2 := by
  rintro ⟨p, q, h⟩
  have h0 := h 0
  have h1 := h 1
  have h2 := h 2
  norm_num at h0 h1 h2
  linarith

/-- The bound 2N is sharp: with order N equal to κ and the rest 0, order 2N of the square is κ². -/
theorem cauchy_not_affine_at_two_mul (N : ℕ) :
    ¬ Affine fun κ : ℚ => cauchy (fun k => if k = N then κ else 0) (fun k => if k = N then κ else 0) (2 * N) := by
  have e : (fun κ : ℚ => cauchy (fun k => if k = N then κ else 0) (fun k => if k = N then κ else 0) (2 * N)) =
      fun κ => κ ^ 2 := by
    funext κ
    unfold cauchy
    rw [Finset.sum_eq_single (N, N)]
    · simp [sq]
    · intro ij hij hne
      have hs : ij.1 + ij.2 = 2 * N := Finset.HasAntidiagonal.mem_antidiagonal.mp hij
      by_cases h1 : ij.1 = N
      · have h2 : ij.2 = N := by omega
        exact absurd (Prod.ext h1 h2) hne
      · simp [h1]
    · intro h
      exact absurd (Finset.HasAntidiagonal.mem_antidiagonal.mpr (by show N + N = 2 * N; omega)) h
  rw [e]
  exact not_affine_sq

/-- `defect_eq` needs the defect to vanish at κ = 1: a constant defect 1 is not (1 − κ) times itself at κ = 1. -/
theorem defect_eq_needs_vanishing :
    ¬ ∀ κ : ℚ, (fun _ : ℚ => (1 : ℚ)) κ = (1 - κ) * (fun _ : ℚ => (1 : ℚ)) 0 := by
  intro h
  have := h 1
  norm_num at this

end DSS.HookDefect
