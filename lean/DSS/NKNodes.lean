import Mathlib.Analysis.Normed.Module.HahnBanach
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Chebyshev.RootsExtrema
import Mathlib.Analysis.SpecificLimits.Basic

/-!
# From the nodes to the whole box (proof/A_all.md §7, "From nodes to the box"; proof/FORMAL.md row 66; #1329)

The note turns bounds of a Banach-space valued function `f(e)` at the `N` Chebyshev nodes `x_j = cos((2j+1)π/(2N))` of the
box into a bound on the whole box: with `p = Σ_{k≤d} a_k T_k` and `‖f − p‖ ≤ ε` on `[−1, 1]` (the tail of the Chebyshev
series, Trefethen's Theorem 8.2), `‖p‖ ≤ max_j ‖p(x_j)‖ / cos(πd/(2N))` (Ehlich and Zeller 1964, `d < N`), so that

    sup ‖f‖ ≤ (max_j ‖f(x_j)‖ + ε) / cos(πd/(2N)) + ε.            (`nodes_to_box`)

This file proves the assembly, with the two classical inputs as named hypotheses (a factor `c` replaces `cos(πd/(2N))`):

* `EhlichZellerWith N d c` (scalar, real polynomials). With `c = cos(πd/(2N))` (the note's, `EhlichZeller N d`) it is
  proved in `NKSzego.lean` for `d < N` (`ehlichZeller_sharp`: the Riesz–Szegő formula gives the van der Corput–Schaake
  inequality, hence a Lipschitz bound of `arccos(t/(S(1+ε)))`); with `c = 1 − πd/(2N)` in `NKBern.lean`
  (`ehlichZellerWith_weak`, from Bernstein's inequality by Riesz's interpolation formula). `ez_banach` derives the
  Banach-valued case by Hahn–Banach: apply a norm-one functional that attains `‖p(x)‖`, which gives a real polynomial
  of the same degree.
* `ChebCoeffs f a B ϱ`: the Chebyshev coefficients of `f` are `a_k` with `‖a_k‖ ≤ 2 B ϱ^{-k}` (`k ≥ 1`) and the series
  converges to `f`. It is proved for a function analytic in the ellipse in `NKCheb.lean` (`chebCoeffs_of_ellipse`), by
  Cauchy's theorem on the annulus and Mathlib's theorem on absolutely summable Fourier series. `tail_bound` gives the
  note's `ε = 2 B ϱ^{-d}/(ϱ − 1)` from it by a geometric series.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKNodes

open Polynomial.Chebyshev Finset

/-- The `j`-th zero of `T_N`. -/
noncomputable def node (N j : ℕ) : ℝ := Real.cos ((2 * j + 1) / (2 * N) * Real.pi)

/-- The Ehlich–Zeller factor `cos(πd/(2N))`. -/
noncomputable def ezFactor (N d : ℕ) : ℝ := Real.cos (Real.pi * d / (2 * N))

/-- `Σ_{k≤d} c_k T_k(x)`. -/
noncomputable def cpoly (d : ℕ) (c : ℕ → ℝ) (x : ℝ) : ℝ := ∑ k ∈ range (d + 1), c k * (T ℝ (k : ℤ)).eval x

/-- **Ehlich–Zeller with a factor `c`** (scalar): a real polynomial of degree `≤ d` bounded by `M` at the zeros of `T_N`
is at most `M / c` on `[−1, 1]`. -/
def EhlichZellerWith (N d : ℕ) (c : ℝ) : Prop :=
  ∀ (cf : ℕ → ℝ) (M : ℝ), (∀ j < N, |cpoly d cf (node N j)| ≤ M) → ∀ x : ℝ, |x| ≤ 1 → |cpoly d cf x| * c ≤ M

/-- **Ehlich–Zeller (1964), scalar**: the factor `cos(πd/(2N))`. Proved for `d < N` in `NKSzego.lean`
(`ehlichZeller_sharp`); false for `d ≥ N` in general (`T_N` vanishes at the nodes). -/
def EhlichZeller (N d : ℕ) : Prop := EhlichZellerWith N d (ezFactor N d)

section Banach

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- `Σ_{k≤d} T_k(x) • a_k` with coefficients in `V`. -/
noncomputable def vpoly (d : ℕ) (a : ℕ → V) (x : ℝ) : V := ∑ k ∈ range (d + 1), (T ℝ (k : ℤ)).eval x • a k

/-- **Ehlich–Zeller for polynomials with values in a Banach space** (the note's "by applying a functional"). -/
theorem ez_banach {N d : ℕ} {c : ℝ} (hEZ : EhlichZellerWith N d c) (a : ℕ → V) {M : ℝ} (hM : ∀ j < N, ‖vpoly d a (node N j)‖ ≤ M)
    {x : ℝ} (hx : |x| ≤ 1) : ‖vpoly d a x‖ * c ≤ M := by
  obtain ⟨g, hg1, hgx⟩ := exists_dual_vector'' ℝ (vpoly d a x)
  have hc : ∀ y, cpoly d (fun k => g (a k)) y = g (vpoly d a y) := fun y => by
    unfold cpoly vpoly
    rw [map_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [map_smul, smul_eq_mul, mul_comm]
  have h := hEZ (fun k => g (a k)) M (fun j hj => by
    rw [hc]
    exact ((g.le_opNorm _).trans (mul_le_of_le_one_left (norm_nonneg _) hg1)).trans (hM j hj) |>.trans' (by
      rw [Real.norm_eq_abs])) x hx
  rw [hc, hgx] at h
  simpa [abs_of_nonneg (norm_nonneg _)] using h

/-- **The nodes bound the box**: if `f` is within `ε` of a polynomial of degree `≤ d < N` on `[−1, 1]` and `‖f(x_j)‖ ≤ m` at
the nodes, then `‖f(x)‖ ≤ (m + ε)/cos(πd/(2N)) + ε` on the whole interval. This is the formula `val` of `nk_box.py`'s `join`
(the nodes rounded by `2⁻³⁰` and `τ` aside). -/
theorem nodes_to_box {N d : ℕ} {c : ℝ} (hEZ : EhlichZellerWith N d c) (hpos : 0 < c) (f : ℝ → V) (a : ℕ → V) {ε m : ℝ}
    (happ : ∀ x : ℝ, |x| ≤ 1 → ‖f x - vpoly d a x‖ ≤ ε) (hnode : ∀ j < N, ‖f (node N j)‖ ≤ m) {x : ℝ} (hx : |x| ≤ 1) :
    ‖f x‖ ≤ (m + ε) / c + ε := by
  have hnodes : ∀ j < N, |node N j| ≤ 1 := fun j _ => by
    unfold node; exact Real.abs_cos_le_one _
  have hp : ‖vpoly d a x‖ ≤ (m + ε) / c := by
    rw [le_div_iff₀ hpos]
    exact ez_banach hEZ a (M := m + ε) (fun j hj => by
      have h1 := happ (node N j) (hnodes j hj)
      calc ‖vpoly d a (node N j)‖ ≤ ‖f (node N j)‖ + ‖f (node N j) - vpoly d a (node N j)‖ := by
            calc ‖vpoly d a (node N j)‖ = ‖f (node N j) - (f (node N j) - vpoly d a (node N j))‖ := by congr 1; abel
              _ ≤ _ := norm_sub_le _ _
        _ ≤ m + ε := add_le_add (hnode j hj) h1) hx
  calc ‖f x‖ ≤ ‖vpoly d a x‖ + ‖f x - vpoly d a x‖ := by
        calc ‖f x‖ = ‖vpoly d a x + (f x - vpoly d a x)‖ := by congr 1; abel
          _ ≤ _ := norm_add_le _ _
    _ ≤ (m + ε) / c + ε := add_le_add hp (happ x hx)

/-- **The Chebyshev coefficients of `f`** (hypothesis, not proved here: Cauchy's integral on the ellipse of parameter `ϱ`
where `‖f‖ ≤ B`, Trefethen's Theorem 8.2): `f = Σ a_k T_k` on `[−1, 1]` and `‖a_k‖ ≤ 2 B ϱ⁻ᵏ` for `k ≥ 1`. -/
def ChebCoeffs (f : ℝ → V) (a : ℕ → V) (B ϱ : ℝ) : Prop :=
  (∀ x : ℝ, |x| ≤ 1 → HasSum (fun k : ℕ => (T ℝ (k : ℤ)).eval x • a k) (f x)) ∧ ∀ k : ℕ, 1 ≤ k → ‖a k‖ ≤ 2 * B * (ϱ⁻¹) ^ k

/-- **The tail of a Chebyshev series**: `‖f − Σ_{k≤d} a_k T_k‖ ≤ 2 B ϱ^{-d}/(ϱ − 1)` on `[−1, 1]`. -/
theorem tail_bound {f : ℝ → V} {a : ℕ → V} {B ϱ : ℝ} (h : ChebCoeffs f a B ϱ) (hϱ : 1 < ϱ) (d : ℕ)
    {x : ℝ} (hx : |x| ≤ 1) : ‖f x - vpoly d a x‖ ≤ 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) := by
  have hr0 : 0 < ϱ⁻¹ := inv_pos.2 (by linarith)
  have hr1 : ϱ⁻¹ < 1 := inv_lt_one_of_one_lt₀ hϱ
  have hu := (hasSum_nat_add_iff' (d + 1)).2 (h.1 x hx)
  have hg : HasSum (fun k : ℕ => 2 * B * (ϱ⁻¹) ^ (k + (d + 1))) (2 * B * (ϱ⁻¹) ^ (d + 1) * (1 - ϱ⁻¹)⁻¹) := by
    have := (hasSum_geometric_of_lt_one hr0.le hr1).mul_left (2 * B * (ϱ⁻¹) ^ (d + 1))
    convert this using 1
    funext k; ring
  have hbd := hu.norm_le_of_bounded hg (fun k => by
    calc ‖(T ℝ ((k + (d + 1) : ℕ) : ℤ)).eval x • a (k + (d + 1))‖ ≤ ‖a (k + (d + 1))‖ := by
          rw [norm_smul, Real.norm_eq_abs]
          exact mul_le_of_le_one_left (norm_nonneg _) (abs_eval_T_real_le_one _ hx)
      _ ≤ 2 * B * (ϱ⁻¹) ^ (k + (d + 1)) := h.2 _ (by omega))
  have hsum : f x - ∑ i ∈ range (d + 1), (T ℝ (i : ℤ)).eval x • a i = f x - vpoly d a x := rfl
  rw [hsum] at hbd
  refine hbd.trans (le_of_eq ?_)
  have hϱ0 : ϱ ≠ 0 := by positivity
  have h1 : 1 - ϱ⁻¹ = (ϱ - 1) / ϱ := by field_simp
  rw [h1, pow_succ]
  field_simp

/-- **The note's formula**: `sup_{[−1,1]} ‖f‖ ≤ (m + ε)/cos(πd/(2N)) + ε`, `ε = 2 B ϱ^{-d}/(ϱ − 1)`, from the node bounds
`‖f(x_j)‖ ≤ m`. -/
theorem nodes_to_box_series {N d : ℕ} {c : ℝ} (hEZ : EhlichZellerWith N d c) (hpos : 0 < c) {f : ℝ → V} {a : ℕ → V}
    {B ϱ m : ℝ} (hc : ChebCoeffs f a B ϱ) (hϱ : 1 < ϱ) (hnode : ∀ j < N, ‖f (node N j)‖ ≤ m) {x : ℝ} (hx : |x| ≤ 1) :
    ‖f x‖ ≤ (m + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) / c + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) :=
  nodes_to_box hEZ hpos f a (fun _ hy => tail_bound hc hϱ d hy) hnode hx

end Banach

end DSS.NKNodes
