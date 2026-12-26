import Mathlib
import DSS.CentreExist
import DSS.CssConstraint

/-!
# Theorem 1 of notes/NEW_MATH.md, step 1: the center's solution (proof/FORMAL.md row 67; #1329)

E1–E4 are the equations of `DSS/CssConstraint.lean` (`Eqs`). For every real n > 1 and every real a, the formal
solution of `DSS/CentreExist.lean` (b₀ = c₀ = 1, b₁ = c₁ = 0, p₀ = m₀ = 0, p₁ = a, m₁ = −a, `bS`, `cS`, `pS`, `mS`)
has a positive radius of convergence, and its sums solve E1–E4, with the constraint M = 0, for 0 < |x| < ρ.

The recursion has a unique denominator that grows like the index: at order j = k + 2 the coefficients obey
(n + k + 1) b_j = …, (k + 2) c_j = …, and the 2 × 2 system with determinant −(k + 1)(n + k + 1) for p_j, m_j. The
indices are whole, so no power x^n enters, for n whole or not. The convergence is by majorants, in the weighted sums
`nm ρ K f = Σ_{i<K} |f_i| ρ^i` (a Banach algebra up to the truncation): with
`tt ρ K b c p m` the sum of the four sums of b − 1, c − 1, p, m,

* `step`: tt (L + 2) ≤ 2 |a| ρ + 2 ρ tt (L + 1) + 20 (n + 1)² tt (L + 1)² when tt (L + 1) ≤ 1 (the products carry a
  factor of the antidiagonal sum `midW`, bounded by `midW_sum`; the factor j of X p′ is absorbed by the denominator);
* `tt_bound`: with X₀ = 1/(40 (n + 1)²) and ρ = `rho0 n a` = X₀/(4 (|a| + 1)), tt (L + 2) ≤ X₀ for all L;
* `coeff_bound`: |b_i| ρ^i ≤ 2, |c_i| ρ^i ≤ 2, |p_i| ρ^i ≤ 1, |m_i| ρ^i ≤ 1 for all i.

The sums as functions of x: `Ok ρ f` (absolute convergence for |x| < ρ), `ev f x = Σ f_i x^i`, with `ev_mul` (Cauchy
product), `ev_add`, `ev_sub`, `ev_C_mul`, `ev_X` and `hasDerivAt_ev` (termwise derivative, by `hasDerivAt_tsum`).

* `ok_built`: the four series are `Ok (rho0 n a)`.
* `center_eqs`: `Eqs n x (ev b x) (ev c x) (ev p x) (ev m x)` with the derivatives `ev (d⁄dX b) x`, …, for |x| < ρ;
  `center_hasDerivAt` says these are the derivatives of the functions.
* `center_M`: M = (n − 1)(b − 1) − p² − m² + (c/x)(p² − m²) = 0, from the series identity `Mhat_zero`
  (X M̂′ = (1 − (n − 1) b) M̂ for M̂ = X M, `Mhat_diff`, and the order-by-order recursion `zero_of_diff`).
* `center_beta`: (c − x) p − (c + x) m = 2 a x, so β = ((c − x) p − (c + x) m)/(2x) = a for every x ≠ 0
  (`Hhat_diff`, `Hhat_eq`: X Ĥ′ = Ĥ for Ĥ = (c − X) p − (c + X) m).

Uniqueness: the formal solution with b₀ = c₀ = 1 and p₁ = a is unique (`DSS.CentreSeries.centre_unique`, row 43);
`DSS/EchoFreeStart.lean` carries it to the functions (`center_unique`).

Not in Lean here: that E1–E4 are the Einstein–scalar equations (the note's transcription). Controls: none needed;
the constants of `step` are checked by `review/check_leancenter.py` on exact coefficients (`--mutate=rho`).
-/

open PowerSeries Finset
open scoped PowerSeries

namespace DSS.EchoFreeCenter

noncomputable section


/-- Σ_{i<K} |f_i| ρ^i, the weighted sum of the first K coefficients. -/
def nm (ρ : ℝ) (K : ℕ) (f : ℝ⟦X⟧) : ℝ := ∑ i ∈ range K, |coeff i f| * ρ ^ i

theorem conv_le {F G : ℕ → ℝ} (hF : ∀ i, 0 ≤ F i) (hG : ∀ i, 0 ≤ G i) (K : ℕ) :
    ∑ k ∈ range K, ∑ q ∈ antidiagonal k, F q.1 * G q.2 ≤ (∑ i ∈ range K, F i) * ∑ j ∈ range K, G j := by
  rw [Finset.sum_mul_sum, ← Finset.sum_product']
  have h1 : ∑ k ∈ range K, ∑ q ∈ antidiagonal k, F q.1 * G q.2 =
      ∑ q ∈ (range K ×ˢ range K).filter (fun q => q.1 + q.2 < K), F q.1 * G q.2 := by
    rw [← Finset.sum_fiberwise_of_maps_to (s := (range K ×ˢ range K).filter (fun q => q.1 + q.2 < K))
      (t := range K) (g := fun q => q.1 + q.2)]
    · refine Finset.sum_congr rfl fun k hk => ?_
      refine Finset.sum_congr ?_ fun _ _ => rfl
      ext q
      simp only [Finset.HasAntidiagonal.mem_antidiagonal, mem_filter, mem_product, mem_range]
      constructor
      · intro h
        have hk' := mem_range.mp hk
        exact ⟨⟨⟨by omega, by omega⟩, by omega⟩, h⟩
      · intro h; exact h.2
    · intro q hq
      simp only [mem_filter, mem_product, mem_range] at hq
      simpa using hq.2
  rw [h1]
  exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _) fun q _ _ => mul_nonneg (hF _) (hG _)

theorem nm_mul {ρ : ℝ} (hρ : 0 ≤ ρ) (K : ℕ) (f g : ℝ⟦X⟧) : nm ρ K (f * g) ≤ nm ρ K f * nm ρ K g := by
  unfold nm
  have h1 : ∀ k, |coeff k (f * g)| * ρ ^ k ≤
      ∑ q ∈ antidiagonal k, (|coeff q.1 f| * ρ ^ q.1) * (|coeff q.2 g| * ρ ^ q.2) := by
    intro k
    rw [coeff_mul]
    have h2 : |∑ q ∈ antidiagonal k, coeff q.1 f * coeff q.2 g| ≤
        ∑ q ∈ antidiagonal k, |coeff q.1 f| * |coeff q.2 g| := by
      refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
      exact le_of_eq (Finset.sum_congr rfl fun q _ => abs_mul _ _)
    calc |∑ q ∈ antidiagonal k, coeff q.1 f * coeff q.2 g| * ρ ^ k
        ≤ (∑ q ∈ antidiagonal k, |coeff q.1 f| * |coeff q.2 g|) * ρ ^ k :=
          mul_le_mul_of_nonneg_right h2 (pow_nonneg hρ k)
      _ = ∑ q ∈ antidiagonal k, (|coeff q.1 f| * ρ ^ q.1) * (|coeff q.2 g| * ρ ^ q.2) := by
          rw [Finset.sum_mul]
          refine Finset.sum_congr rfl fun q hq => ?_
          have := Finset.HasAntidiagonal.mem_antidiagonal.mp hq
          rw [← this, pow_add]; ring
  refine (Finset.sum_le_sum fun k _ => h1 k).trans ?_
  exact conv_le (F := fun i => |coeff i f| * ρ ^ i) (G := fun i => |coeff i g| * ρ ^ i)
    (fun i => by positivity) (fun i => by positivity) K

theorem nm_nonneg {ρ : ℝ} (hρ : 0 ≤ ρ) (K : ℕ) (f : ℝ⟦X⟧) : 0 ≤ nm ρ K f :=
  Finset.sum_nonneg fun i _ => by positivity

theorem nm_add (ρ : ℝ) (K : ℕ) (f g : ℝ⟦X⟧) (hρ : 0 ≤ ρ) : nm ρ K (f + g) ≤ nm ρ K f + nm ρ K g := by
  unfold nm
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun i _ => ?_
  rw [map_add, ← add_mul]
  gcongr
  exact abs_add_le _ _

theorem nm_C_mul (ρ : ℝ) (K : ℕ) (x : ℝ) (f : ℝ⟦X⟧) : nm ρ K (C x * f) = |x| * nm ρ K f := by
  unfold nm
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [coeff_C_mul, abs_mul]; ring

theorem nm_one_le (ρ : ℝ) (K : ℕ) : nm ρ K (1 : ℝ⟦X⟧) ≤ 1 := by
  unfold nm
  rcases K with _ | K
  · simp
  · rw [Finset.sum_range_succ', Finset.sum_eq_zero]
    · simp
    · intro i _; simp [coeff_one]

theorem nm_split (ρ : ℝ) (L : ℕ) (f : ℝ⟦X⟧) :
    nm ρ (L + 2) f = |coeff 0 f| + |coeff 1 f| * ρ + ∑ k ∈ range L, |coeff (k + 2) f| * ρ ^ (k + 2) := by
  unfold nm
  rw [Finset.sum_range_succ', Finset.sum_range_succ']
  simp only [pow_zero, mul_one]
  ring

/-- The middle terms of the coefficient k + 2 of a product, with weights. -/
def midW (ρ : ℝ) (k : ℕ) (f g : ℝ⟦X⟧) : ℝ :=
  ∑ q ∈ antidiagonal k, (|coeff (q.1 + 1) f| * ρ ^ (q.1 + 1)) * (|coeff (q.2 + 1) g| * ρ ^ (q.2 + 1))

theorem midW_sum {ρ : ℝ} (hρ : 0 ≤ ρ) (L : ℕ) (f g : ℝ⟦X⟧) :
    ∑ k ∈ range L, midW ρ k f g ≤ nm ρ (L + 1) f * nm ρ (L + 1) g := by
  have h := conv_le (F := fun i => |coeff (i + 1) f| * ρ ^ (i + 1)) (G := fun i => |coeff (i + 1) g| * ρ ^ (i + 1))
    (fun i => by positivity) (fun i => by positivity) L
  have e1 : ∑ i ∈ range L, |coeff (i + 1) f| * ρ ^ (i + 1) ≤ nm ρ (L + 1) f := by
    unfold nm
    rw [Finset.sum_range_succ' (fun i => |coeff i f| * ρ ^ i) L]
    have : 0 ≤ |coeff 0 f| * ρ ^ 0 := by positivity
    linarith
  have e2 : ∑ i ∈ range L, |coeff (i + 1) g| * ρ ^ (i + 1) ≤ nm ρ (L + 1) g := by
    unfold nm
    rw [Finset.sum_range_succ' (fun i => |coeff i g| * ρ ^ i) L]
    have : 0 ≤ |coeff 0 g| * ρ ^ 0 := by positivity
    linarith
  calc ∑ k ∈ range L, midW ρ k f g ≤ _ := h
    _ ≤ _ := mul_le_mul e1 e2 (Finset.sum_nonneg fun i _ => by positivity) (nm_nonneg hρ _ _)


open DSS.CentreSeries

/-- The first terms and the recursion of the centre series (`built_vals`, `coeff_zero_built`, `coeff_one_built`). -/
structure Rec (n a : ℝ) (b c p m : ℝ⟦X⟧) : Prop where
  b0 : coeff 0 b = 1
  b1 : coeff 1 b = 0
  c0 : coeff 0 c = 1
  c1 : coeff 1 c = 0
  p0 : coeff 0 p = 0
  p1 : coeff 1 p = a
  m0 : coeff 0 m = 0
  m1 : coeff 1 m = -a
  vb : ∀ k, coeff (k + 2) b = bval n k b p m
  vc : ∀ k, coeff (k + 2) c = cval n k b c p m
  vp : ∀ k, coeff (k + 2) p = pval n k b c p m
  vm : ∀ k, coeff (k + 2) m = mval n k b c p m

theorem built_rec (n a : ℝ) : Rec n a (bS n a) (cS n a) (pS n a) (mS n a) := by
  obtain ⟨b0, c0, p0, m0⟩ := coeff_zero_built n a
  obtain ⟨b1, c1, p1, m1⟩ := coeff_one_built n a
  exact ⟨b0, b1, c0, c1, p0, p1, m0, m1, fun k => (built_vals n a k).1, fun k => (built_vals n a k).2.1,
    fun k => (built_vals n a k).2.2.1, fun k => (built_vals n a k).2.2.2⟩

theorem mid_sub_one (f g : ℝ⟦X⟧) (k : ℕ) : mid k (f - 1) g = mid k f g := by
  unfold mid
  refine Finset.sum_congr rfl fun q _ => ?_
  rw [map_sub, coeff_one]; simp

theorem midW_sub_one (ρ : ℝ) (f g : ℝ⟦X⟧) (k : ℕ) : midW ρ k (f - 1) g = midW ρ k f g := by
  unfold midW
  refine Finset.sum_congr rfl fun q _ => ?_
  rw [map_sub, coeff_one]; simp

theorem rho_mid_le {ρ : ℝ} (hρ : 0 ≤ ρ) (k : ℕ) (f g : ℝ⟦X⟧) : ρ ^ (k + 2) * |mid k f g| ≤ midW ρ k f g := by
  unfold mid midW
  calc ρ ^ (k + 2) * |∑ q ∈ antidiagonal k, coeff (q.1 + 1) f * coeff (q.2 + 1) g|
      ≤ ρ ^ (k + 2) * ∑ q ∈ antidiagonal k, |coeff (q.1 + 1) f * coeff (q.2 + 1) g| := by
        gcongr; exact Finset.abs_sum_le_sum_abs _ _
    _ = ∑ q ∈ antidiagonal k, (|coeff (q.1 + 1) f| * ρ ^ (q.1 + 1)) * (|coeff (q.2 + 1) g| * ρ ^ (q.2 + 1)) := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun q hq => ?_
        have := Finset.HasAntidiagonal.mem_antidiagonal.mp hq
        have e : ρ ^ (k + 2) = ρ ^ (q.1 + 1) * ρ ^ (q.2 + 1) := by rw [← pow_add]; congr 1; omega
        rw [abs_mul, e]; ring

theorem rho_sumd_le {ρ : ℝ} (hρ : 0 ≤ ρ) (k : ℕ) (c f : ℝ⟦X⟧) :
    ρ ^ (k + 2) * |sumd k c f| ≤ ((k : ℝ) + 1) * midW ρ k c f := by
  unfold sumd midW
  calc ρ ^ (k + 2) * |∑ q ∈ antidiagonal k, coeff (q.1 + 1) c * (coeff (q.2 + 1) f * ((q.2 : ℝ) + 1))|
      ≤ ρ ^ (k + 2) * ∑ q ∈ antidiagonal k, |coeff (q.1 + 1) c * (coeff (q.2 + 1) f * ((q.2 : ℝ) + 1))| := by
        gcongr; exact Finset.abs_sum_le_sum_abs _ _
    _ ≤ ((k : ℝ) + 1) * ∑ q ∈ antidiagonal k,
          (|coeff (q.1 + 1) c| * ρ ^ (q.1 + 1)) * (|coeff (q.2 + 1) f| * ρ ^ (q.2 + 1)) := by
        rw [Finset.mul_sum, Finset.mul_sum]
        refine Finset.sum_le_sum fun q hq => ?_
        have hq' := Finset.HasAntidiagonal.mem_antidiagonal.mp hq
        have e : ρ ^ (k + 2) = ρ ^ (q.1 + 1) * ρ ^ (q.2 + 1) := by rw [← pow_add]; congr 1; omega
        have hq2 : ((q.2 : ℝ) + 1) ≤ (k : ℝ) + 1 := by
          have : q.2 ≤ k := by omega
          exact_mod_cast Nat.succ_le_succ this
        rw [abs_mul, abs_mul, e, abs_of_nonneg (by positivity : (0 : ℝ) ≤ (q.2 : ℝ) + 1)]
        have h0 : 0 ≤ |coeff (q.1 + 1) c| * ρ ^ (q.1 + 1) * (|coeff (q.2 + 1) f| * ρ ^ (q.2 + 1)) := by positivity
        calc ρ ^ (q.1 + 1) * ρ ^ (q.2 + 1) * (|coeff (q.1 + 1) c| * (|coeff (q.2 + 1) f| * ((q.2 : ℝ) + 1)))
            = (|coeff (q.1 + 1) c| * ρ ^ (q.1 + 1) * (|coeff (q.2 + 1) f| * ρ ^ (q.2 + 1))) * ((q.2 : ℝ) + 1) := by ring
          _ ≤ (|coeff (q.1 + 1) c| * ρ ^ (q.1 + 1) * (|coeff (q.2 + 1) f| * ρ ^ (q.2 + 1))) * ((k : ℝ) + 1) :=
              mul_le_mul_of_nonneg_left hq2 h0
          _ = _ := by ring

theorem abs_inv_le_one {n : ℝ} (hn : 1 < n) (k : ℕ) : |(n + ((k : ℝ) + 1))⁻¹| ≤ 1 := by
  have : 0 < n + ((k : ℝ) + 1) := by positivity
  rw [abs_of_pos (inv_pos.mpr this)]
  apply inv_le_one_of_one_le₀
  have : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  linarith

/-- The term of b at order k + 2, weighted. -/
theorem b_le {n ρ : ℝ} (hn : 1 < n) (hρ : 0 ≤ ρ) (k : ℕ) (b p m : ℝ⟦X⟧) :
    ρ ^ (k + 2) * |bval n k b p m| ≤ midW ρ k p p + midW ρ k m m + midW ρ k (b - 1) (p ^ 2 + m ^ 2) +
      (n - 1) * midW ρ k (b - 1) (b - 1) := by
  unfold bval Zb
  have e1 : mid k b (p ^ 2 + m ^ 2) = mid k (b - 1) (p ^ 2 + m ^ 2) := (mid_sub_one b _ k).symm
  have e2 : mid k b (b - 1) = mid k (b - 1) (b - 1) := (mid_sub_one b _ k).symm
  rw [e1, e2, abs_mul]
  have h1 := abs_inv_le_one hn k
  have a1 := rho_mid_le hρ k p p
  have a2 := rho_mid_le hρ k m m
  have a3 := rho_mid_le hρ k (b - 1) (p ^ 2 + m ^ 2)
  have a4 := rho_mid_le hρ k (b - 1) (b - 1)
  have a4' := mul_le_mul_of_nonneg_left a4 (by linarith : (0 : ℝ) ≤ n - 1)
  have h5 : |mid k p p + mid k m m + mid k (b - 1) (p ^ 2 + m ^ 2) - (n - 1) * mid k (b - 1) (b - 1)| ≤
      |mid k p p| + |mid k m m| + |mid k (b - 1) (p ^ 2 + m ^ 2)| + (n - 1) * |mid k (b - 1) (b - 1)| := by
    have : |(n - 1) * mid k (b - 1) (b - 1)| = (n - 1) * |mid k (b - 1) (b - 1)| := by
      rw [abs_mul, abs_of_nonneg (by linarith)]
    calc _ ≤ |mid k p p + mid k m m + mid k (b - 1) (p ^ 2 + m ^ 2)| + |(n - 1) * mid k (b - 1) (b - 1)| :=
          abs_sub _ _
      _ ≤ |mid k p p + mid k m m| + |mid k (b - 1) (p ^ 2 + m ^ 2)| + |(n - 1) * mid k (b - 1) (b - 1)| := by
          gcongr; exact abs_add_le _ _
      _ ≤ |mid k p p| + |mid k m m| + |mid k (b - 1) (p ^ 2 + m ^ 2)| + |(n - 1) * mid k (b - 1) (b - 1)| := by
          gcongr; exact abs_add_le _ _
      _ = _ := by rw [this]
  have hpos : 0 ≤ ρ ^ (k + 2) := pow_nonneg hρ _
  calc ρ ^ (k + 2) * (|(n + ((k : ℝ) + 1))⁻¹| * |mid k p p + mid k m m + mid k (b - 1) (p ^ 2 + m ^ 2) -
        (n - 1) * mid k (b - 1) (b - 1)|)
      ≤ ρ ^ (k + 2) * (1 * (|mid k p p| + |mid k m m| + |mid k (b - 1) (p ^ 2 + m ^ 2)| +
        (n - 1) * |mid k (b - 1) (b - 1)|)) := by
        gcongr
    _ = ρ ^ (k + 2) * |mid k p p| + ρ ^ (k + 2) * |mid k m m| + ρ ^ (k + 2) * |mid k (b - 1) (p ^ 2 + m ^ 2)| +
          (n - 1) * (ρ ^ (k + 2) * |mid k (b - 1) (b - 1)|) := by ring
    _ ≤ _ := by linarith


theorem c_le {n ρ : ℝ} (hn : 1 < n) (hρ : 0 ≤ ρ) (k : ℕ) (b c p m : ℝ⟦X⟧) :
    ρ ^ (k + 2) * |cval n k b c p m| ≤
      (n - 1) / 2 * (ρ ^ (k + 2) * |bval n k b p m| + midW ρ k (c - 1) (b - 1)) := by
  unfold cval
  have h2 : |((k : ℝ) + 2)⁻¹| ≤ 1 / 2 := by
    have : (2 : ℝ) ≤ (k : ℝ) + 2 := by have : (0 : ℝ) ≤ k := Nat.cast_nonneg k; linarith
    rw [abs_of_pos (by positivity), one_div]
    exact inv_anti₀ (by norm_num) this
  have a1 := rho_mid_le hρ k c (b - 1)
  rw [← midW_sub_one ρ c (b - 1), ← mid_sub_one c (b - 1)] at a1
  have h3 : |(n - 1) * (bval n k b p m + mid k c (b - 1))| ≤
      (n - 1) * (|bval n k b p m| + |mid k c (b - 1)|) := by
    rw [abs_mul, abs_of_nonneg (by linarith : (0 : ℝ) ≤ n - 1)]
    gcongr; exact abs_add_le _ _
  rw [abs_mul]
  calc ρ ^ (k + 2) * (|((k : ℝ) + 2)⁻¹| * |(n - 1) * (bval n k b p m + mid k c (b - 1))|)
      ≤ ρ ^ (k + 2) * (1 / 2 * ((n - 1) * (|bval n k b p m| + |mid k c (b - 1)|))) := by
        gcongr
    _ = (n - 1) / 2 * (ρ ^ (k + 2) * |bval n k b p m| + ρ ^ (k + 2) * |mid k (c - 1) (b - 1)|) := by
        rw [mid_sub_one]; ring
    _ ≤ _ := by gcongr

theorem abs_pval_le {n : ℝ} (hn : 1 < n) (k : ℕ) (R3 R4 : ℝ) :
    |(mD n k * R3 - mB n * R4) * (dt n k)⁻¹| ≤ (|R3| + |R4|) / ((k : ℝ) + 1) := by
  rw [dt_eq, abs_mul, abs_inv, abs_neg]
  have hk : (0 : ℝ) < (k : ℝ) + 1 := by positivity
  have hn' : (0 : ℝ) < n + ((k : ℝ) + 1) := by positivity
  rw [abs_of_pos (mul_pos hk hn')]
  have hD : mD n k = (k : ℝ) + 1 + n / 2 := by unfold mD; ring
  have hB : mB n = -(n / 2) := rfl
  rw [hD, hB]
  rw [← div_eq_mul_inv, div_le_div_iff₀ (mul_pos hk hn') hk]
  have e1 : |((k : ℝ) + 1 + n / 2) * R3 - -(n / 2) * R4| ≤ ((k : ℝ) + 1 + n / 2) * |R3| + n / 2 * |R4| := by
    calc _ ≤ |((k : ℝ) + 1 + n / 2) * R3| + |-(n / 2) * R4| := abs_sub _ _
      _ = _ := by
        rw [abs_mul, abs_mul, abs_of_pos (by positivity : (0 : ℝ) < (k : ℝ) + 1 + n / 2),
          abs_neg, abs_of_pos (by positivity : (0 : ℝ) < n / 2)]
  have e2 : ((k : ℝ) + 1 + n / 2) * |R3| + n / 2 * |R4| ≤ (n + ((k : ℝ) + 1)) * (|R3| + |R4|) := by
    nlinarith [abs_nonneg R3, abs_nonneg R4]
  calc |((k : ℝ) + 1 + n / 2) * R3 - -(n / 2) * R4| * ((k : ℝ) + 1)
      ≤ (n + ((k : ℝ) + 1)) * (|R3| + |R4|) * ((k : ℝ) + 1) := by gcongr; exact e1.trans e2
    _ = (|R3| + |R4|) * (((k : ℝ) + 1) * (n + ((k : ℝ) + 1))) := by ring

theorem abs_mval_le {n : ℝ} (hn : 1 < n) (k : ℕ) (R3 R4 : ℝ) :
    |(mA n k * R4 - mC n * R3) * (dt n k)⁻¹| ≤ (|R3| + |R4|) / ((k : ℝ) + 1) := by
  rw [dt_eq, abs_mul, abs_inv, abs_neg]
  have hk : (0 : ℝ) < (k : ℝ) + 1 := by positivity
  have hn' : (0 : ℝ) < n + ((k : ℝ) + 1) := by positivity
  rw [abs_of_pos (mul_pos hk hn')]
  have hA : mA n k = -((k : ℝ) + 1 + n / 2) := by unfold mA; ring
  have hC : mC n = n / 2 := rfl
  rw [hA, hC]
  rw [← div_eq_mul_inv, div_le_div_iff₀ (mul_pos hk hn') hk]
  have e1 : |-((k : ℝ) + 1 + n / 2) * R4 - n / 2 * R3| ≤ ((k : ℝ) + 1 + n / 2) * |R4| + n / 2 * |R3| := by
    calc _ ≤ |-((k : ℝ) + 1 + n / 2) * R4| + |n / 2 * R3| := abs_sub _ _
      _ = _ := by
        rw [abs_mul, abs_mul, abs_neg, abs_of_pos (by positivity : (0 : ℝ) < (k : ℝ) + 1 + n / 2),
          abs_of_pos (by positivity : (0 : ℝ) < n / 2)]
  have e2 : ((k : ℝ) + 1 + n / 2) * |R4| + n / 2 * |R3| ≤ (n + ((k : ℝ) + 1)) * (|R3| + |R4|) := by
    nlinarith [abs_nonneg R3, abs_nonneg R4]
  calc |-((k : ℝ) + 1 + n / 2) * R4 - n / 2 * R3| * ((k : ℝ) + 1)
      ≤ (n + ((k : ℝ) + 1)) * (|R3| + |R4|) * ((k : ℝ) + 1) := by gcongr; exact e1.trans e2
    _ = (|R3| + |R4|) * (((k : ℝ) + 1) * (n + ((k : ℝ) + 1))) := by ring

theorem sumd_sub_one (f g : ℝ⟦X⟧) (k : ℕ) : sumd k (f - 1) g = sumd k f g := by
  unfold sumd
  refine Finset.sum_congr rfl fun q _ => ?_
  rw [map_sub, coeff_one]; simp

theorem R3_le {n ρ : ℝ} (hn : 1 < n) (hρ : 0 ≤ ρ) (k : ℕ) (b c p m : ℝ⟦X⟧) :
    ρ ^ (k + 2) * |R3 n k b c p m| / ((k : ℝ) + 1) ≤
      midW ρ k (Gs n b c) p + 2 * midW ρ k (c - 1) p + n / 2 * midW ρ k (c - 1) (p + m) +
        ρ * (|coeff (k + 1) p| * ρ ^ (k + 1)) := by
  have hk : (0 : ℝ) < (k : ℝ) + 1 := by positivity
  have hk1 : 1 ≤ (k : ℝ) + 1 := by have : (0 : ℝ) ≤ k := Nat.cast_nonneg k; linarith
  have a1 := rho_mid_le hρ k (Gs n b c) p
  have a2 := rho_mid_le hρ k c p
  have a3 := rho_mid_le hρ k c (p + m)
  have a5 := rho_sumd_le hρ k c p
  rw [← midW_sub_one ρ c p, ← mid_sub_one c p] at a2
  rw [← midW_sub_one ρ c (p + m), ← mid_sub_one c (p + m)] at a3
  rw [← midW_sub_one ρ c p, ← sumd_sub_one c p] at a5
  have hn2 : 0 ≤ n / 2 := by linarith
  have hR : |R3 n k b c p m| ≤ |mid k (Gs n b c) p| + |mid k (c - 1) p| + n / 2 * |mid k (c - 1) (p + m)| +
      |coeff (k + 1) p| * ((k : ℝ) + 1) + |sumd k (c - 1) p| := by
    unfold R3
    rw [mid_sub_one, mid_sub_one, sumd_sub_one]
    have e1 : |n / 2 * mid k c (p + m)| = n / 2 * |mid k c (p + m)| := by rw [abs_mul, abs_of_nonneg hn2]
    have e2 : |coeff (k + 1) p * ((k : ℝ) + 1)| = |coeff (k + 1) p| * ((k : ℝ) + 1) := by
      rw [abs_mul, abs_of_pos hk]
    calc _ ≤ |mid k (Gs n b c) p - mid k c p + n / 2 * mid k c (p + m) - coeff (k + 1) p * ((k : ℝ) + 1)| +
          |sumd k c p| := abs_add_le _ _
      _ ≤ |mid k (Gs n b c) p - mid k c p + n / 2 * mid k c (p + m)| + |coeff (k + 1) p * ((k : ℝ) + 1)| +
          |sumd k c p| := by gcongr; exact abs_sub _ _
      _ ≤ |mid k (Gs n b c) p - mid k c p| + |n / 2 * mid k c (p + m)| + |coeff (k + 1) p * ((k : ℝ) + 1)| +
          |sumd k c p| := by gcongr; exact abs_add_le _ _
      _ ≤ |mid k (Gs n b c) p| + |mid k c p| + |n / 2 * mid k c (p + m)| + |coeff (k + 1) p * ((k : ℝ) + 1)| +
          |sumd k c p| := by gcongr; exact abs_sub _ _
      _ = _ := by rw [e1, e2]
  have hb : ∀ x : ℝ, 0 ≤ x → x / ((k : ℝ) + 1) ≤ x := fun x hx => div_le_self hx hk1
  have s1 : ρ ^ (k + 2) * |mid k (Gs n b c) p| / ((k : ℝ) + 1) ≤ midW ρ k (Gs n b c) p :=
    (hb _ (by positivity)).trans a1
  have s2 : ρ ^ (k + 2) * |mid k (c - 1) p| / ((k : ℝ) + 1) ≤ midW ρ k (c - 1) p := by
    exact (hb _ (by positivity)).trans a2
  have s3 : ρ ^ (k + 2) * (n / 2 * |mid k (c - 1) (p + m)|) / ((k : ℝ) + 1) ≤ n / 2 * midW ρ k (c - 1) (p + m) := by
    have : ρ ^ (k + 2) * (n / 2 * |mid k (c - 1) (p + m)|) = n / 2 * (ρ ^ (k + 2) * |mid k (c - 1) (p + m)|) := by ring
    rw [this]
    refine (hb _ (by positivity)).trans ?_
    exact mul_le_mul_of_nonneg_left a3 hn2
  have s4 : ρ ^ (k + 2) * (|coeff (k + 1) p| * ((k : ℝ) + 1)) / ((k : ℝ) + 1) =
      ρ * (|coeff (k + 1) p| * ρ ^ (k + 1)) := by
    field_simp
    ring
  have s5 : ρ ^ (k + 2) * |sumd k (c - 1) p| / ((k : ℝ) + 1) ≤ midW ρ k (c - 1) p := by
    rw [div_le_iff₀ hk]
    linarith [a5]
  calc ρ ^ (k + 2) * |R3 n k b c p m| / ((k : ℝ) + 1)
      ≤ ρ ^ (k + 2) * (|mid k (Gs n b c) p| + |mid k (c - 1) p| + n / 2 * |mid k (c - 1) (p + m)| +
      |coeff (k + 1) p| * ((k : ℝ) + 1) + |sumd k (c - 1) p|) / ((k : ℝ) + 1) := by gcongr
    _ = ρ ^ (k + 2) * |mid k (Gs n b c) p| / ((k : ℝ) + 1) + ρ ^ (k + 2) * |mid k (c - 1) p| / ((k : ℝ) + 1) +
        ρ ^ (k + 2) * (n / 2 * |mid k (c - 1) (p + m)|) / ((k : ℝ) + 1) +
        ρ ^ (k + 2) * (|coeff (k + 1) p| * ((k : ℝ) + 1)) / ((k : ℝ) + 1) +
        ρ ^ (k + 2) * |sumd k (c - 1) p| / ((k : ℝ) + 1) := by ring
    _ ≤ _ := by rw [s4]; linarith

theorem R4_le {n ρ : ℝ} (hn : 1 < n) (hρ : 0 ≤ ρ) (k : ℕ) (b c p m : ℝ⟦X⟧) :
    ρ ^ (k + 2) * |R4 n k b c p m| / ((k : ℝ) + 1) ≤
      midW ρ k (Gs n b c) m + 2 * midW ρ k (c - 1) m + n / 2 * midW ρ k (c - 1) (p + m) +
        ρ * (|coeff (k + 1) m| * ρ ^ (k + 1)) := by
  have hk : (0 : ℝ) < (k : ℝ) + 1 := by positivity
  have hk1 : 1 ≤ (k : ℝ) + 1 := by have : (0 : ℝ) ≤ k := Nat.cast_nonneg k; linarith
  have a1 := rho_mid_le hρ k (Gs n b c) m
  have a2 := rho_mid_le hρ k c m
  have a3 := rho_mid_le hρ k c (p + m)
  have a5 := rho_sumd_le hρ k c m
  rw [← midW_sub_one ρ c m, ← mid_sub_one c m] at a2
  rw [← midW_sub_one ρ c (p + m), ← mid_sub_one c (p + m)] at a3
  rw [← midW_sub_one ρ c m, ← sumd_sub_one c m] at a5
  have hn2 : 0 ≤ n / 2 := by linarith
  have hR : |R4 n k b c p m| ≤ |mid k (Gs n b c) m| + |mid k (c - 1) m| + n / 2 * |mid k (c - 1) (p + m)| +
      |coeff (k + 1) m| * ((k : ℝ) + 1) + |sumd k (c - 1) m| := by
    unfold R4
    rw [mid_sub_one, mid_sub_one, sumd_sub_one]
    have e1 : |n / 2 * mid k c (p + m)| = n / 2 * |mid k c (p + m)| := by rw [abs_mul, abs_of_nonneg hn2]
    have e2 : |coeff (k + 1) m * ((k : ℝ) + 1)| = |coeff (k + 1) m| * ((k : ℝ) + 1) := by
      rw [abs_mul, abs_of_pos hk]
    calc _ ≤ |-mid k (Gs n b c) m + mid k c m - n / 2 * mid k c (p + m) - coeff (k + 1) m * ((k : ℝ) + 1)| +
          |sumd k c m| := abs_sub _ _
      _ ≤ |-mid k (Gs n b c) m + mid k c m - n / 2 * mid k c (p + m)| + |coeff (k + 1) m * ((k : ℝ) + 1)| +
          |sumd k c m| := by gcongr; exact abs_sub _ _
      _ ≤ |-mid k (Gs n b c) m + mid k c m| + |n / 2 * mid k c (p + m)| + |coeff (k + 1) m * ((k : ℝ) + 1)| +
          |sumd k c m| := by gcongr; exact abs_sub _ _
      _ ≤ |mid k (Gs n b c) m| + |mid k c m| + |n / 2 * mid k c (p + m)| + |coeff (k + 1) m * ((k : ℝ) + 1)| +
          |sumd k c m| := by gcongr; rw [← abs_neg (mid k (Gs n b c) m)]; exact abs_add_le _ _
      _ = _ := by rw [e1, e2]
  have hb : ∀ x : ℝ, 0 ≤ x → x / ((k : ℝ) + 1) ≤ x := fun x hx => div_le_self hx hk1
  have s1 : ρ ^ (k + 2) * |mid k (Gs n b c) m| / ((k : ℝ) + 1) ≤ midW ρ k (Gs n b c) m :=
    (hb _ (by positivity)).trans a1
  have s2 : ρ ^ (k + 2) * |mid k (c - 1) m| / ((k : ℝ) + 1) ≤ midW ρ k (c - 1) m := by
    exact (hb _ (by positivity)).trans a2
  have s3 : ρ ^ (k + 2) * (n / 2 * |mid k (c - 1) (p + m)|) / ((k : ℝ) + 1) ≤ n / 2 * midW ρ k (c - 1) (p + m) := by
    have : ρ ^ (k + 2) * (n / 2 * |mid k (c - 1) (p + m)|) = n / 2 * (ρ ^ (k + 2) * |mid k (c - 1) (p + m)|) := by ring
    rw [this]
    refine (hb _ (by positivity)).trans ?_
    exact mul_le_mul_of_nonneg_left a3 hn2
  have s4 : ρ ^ (k + 2) * (|coeff (k + 1) m| * ((k : ℝ) + 1)) / ((k : ℝ) + 1) =
      ρ * (|coeff (k + 1) m| * ρ ^ (k + 1)) := by
    field_simp
    ring
  have s5 : ρ ^ (k + 2) * |sumd k (c - 1) m| / ((k : ℝ) + 1) ≤ midW ρ k (c - 1) m := by
    rw [div_le_iff₀ hk]
    linarith [a5]
  calc ρ ^ (k + 2) * |R4 n k b c p m| / ((k : ℝ) + 1)
      ≤ ρ ^ (k + 2) * (|mid k (Gs n b c) m| + |mid k (c - 1) m| + n / 2 * |mid k (c - 1) (p + m)| +
      |coeff (k + 1) m| * ((k : ℝ) + 1) + |sumd k (c - 1) m|) / ((k : ℝ) + 1) := by gcongr
    _ = ρ ^ (k + 2) * |mid k (Gs n b c) m| / ((k : ℝ) + 1) + ρ ^ (k + 2) * |mid k (c - 1) m| / ((k : ℝ) + 1) +
        ρ ^ (k + 2) * (n / 2 * |mid k (c - 1) (p + m)|) / ((k : ℝ) + 1) +
        ρ ^ (k + 2) * (|coeff (k + 1) m| * ((k : ℝ) + 1)) / ((k : ℝ) + 1) +
        ρ ^ (k + 2) * |sumd k (c - 1) m| / ((k : ℝ) + 1) := by ring
    _ ≤ _ := by rw [s4]; linarith


theorem shift_sum_le (ρ : ℝ) (L : ℕ) (f : ℝ⟦X⟧) :
    ∑ k ∈ range L, |coeff (k + 1) f| * ρ ^ (k + 1) ≤ nm ρ (L + 1) f := by
  unfold nm
  rw [Finset.sum_range_succ' (fun i => |coeff i f| * ρ ^ i) L]
  have : 0 ≤ |coeff 0 f| * ρ ^ 0 := by positivity
  linarith

/-- The four weighted sums of the series b − 1, c − 1, p, m. -/
def tt (ρ : ℝ) (K : ℕ) (b c p m : ℝ⟦X⟧) : ℝ := nm ρ K (b - 1) + nm ρ K (c - 1) + nm ρ K p + nm ρ K m

theorem nm_Gs {n ρ : ℝ} (hn : 1 < n) (hρ : 0 ≤ ρ) (K : ℕ) (b c : ℝ⟦X⟧) :
    nm ρ K (Gs n b c) ≤ (n - 1) * ((1 + nm ρ K (c - 1)) * nm ρ K (b - 1)) := by
  unfold Gs
  rw [nm_C_mul, abs_of_nonneg (by linarith : (0 : ℝ) ≤ n - 1)]
  apply mul_le_mul_of_nonneg_left _ (by linarith)
  refine (nm_mul hρ K c (b - 1)).trans ?_
  apply mul_le_mul_of_nonneg_right _ (nm_nonneg hρ _ _)
  have : c = (c - 1) + 1 := by ring
  calc nm ρ K c = nm ρ K ((c - 1) + 1) := by rw [← this]
    _ ≤ nm ρ K (c - 1) + nm ρ K 1 := nm_add ρ K _ _ hρ
    _ ≤ 1 + nm ρ K (c - 1) := by linarith [nm_one_le ρ K]

theorem arith_b {n β γ π μ t : ℝ} (hn : 1 < n) (hβ0 : 0 ≤ β) (hγ0 : 0 ≤ γ) (hπ0 : 0 ≤ π) (hμ0 : 0 ≤ μ)
    (ht' : t = β + γ + π + μ) (ht : t ≤ 1) :
    π * π + μ * μ + β * (π * π + μ * μ) + (n - 1) * (β * β) ≤ (n + 1) * (t * t) := by
  have hn1 : (0 : ℝ) ≤ n - 1 := by linarith
  have ht0 : 0 ≤ t := by rw [ht']; positivity
  have hpp : π * π + μ * μ ≤ t * t := by nlinarith
  have hb1 : β * (π * π + μ * μ) ≤ t * t := by
    calc β * (π * π + μ * μ) ≤ 1 * (t * t) := by
          apply mul_le_mul (by linarith) hpp (by positivity) (by norm_num)
      _ = t * t := one_mul _
  have hbb : β * β ≤ t * t := by nlinarith
  have : (n - 1) * (β * β) ≤ (n - 1) * (t * t) := mul_le_mul_of_nonneg_left hbb hn1
  nlinarith

theorem arith_y {n ρ β γ π μ t g : ℝ} (hn : 1 < n) (hρ : 0 ≤ ρ) (hβ0 : 0 ≤ β) (hγ0 : 0 ≤ γ) (hπ0 : 0 ≤ π)
    (hμ0 : 0 ≤ μ) (ht' : t = β + γ + π + μ) (ht : t ≤ 1) (hg : g ≤ (n - 1) * ((1 + γ) * β)) :
    g * π + g * μ + 2 * (γ * π) + 2 * (γ * μ) + n / 2 * (γ * (π + μ)) + n / 2 * (γ * (π + μ)) + ρ * π + ρ * μ ≤
      3 * n * (t * t) + ρ * t := by
  have hn1 : (0 : ℝ) ≤ n - 1 := by linarith
  have ht0 : 0 ≤ t := by rw [ht']; positivity
  have hg2 : g ≤ 2 * (n - 1) * t := by
    refine hg.trans ?_
    have : (1 + γ) * β ≤ 2 * t := by nlinarith
    nlinarith
  have hpm : π + μ ≤ t := by linarith
  have e1 : g * (π + μ) ≤ 2 * (n - 1) * (t * t) := by
    calc g * (π + μ) ≤ (2 * (n - 1) * t) * t := mul_le_mul hg2 hpm (by positivity) (by positivity)
      _ = _ := by ring
  have e2 : γ * (π + μ) ≤ t * t := mul_le_mul (by linarith) hpm (by positivity) ht0
  have e3 : ρ * (π + μ) ≤ ρ * t := mul_le_mul_of_nonneg_left hpm hρ
  have e4 : n * (γ * (π + μ)) ≤ n * (t * t) := mul_le_mul_of_nonneg_left e2 (by linarith)
  nlinarith

theorem arith_final {n ρ a β γ π μ t Sb Sc Sp Sm : ℝ} (hn : 1 < n) (hβ0 : 0 ≤ β) (hγ0 : 0 ≤ γ)
    (hπ0 : 0 ≤ π) (hμ0 : 0 ≤ μ) (ht' : t = β + γ + π + μ)
    (hSb : Sb ≤ (n + 1) * (t * t)) (hSc : Sc ≤ (n - 1) / 2 * (Sb + γ * β))
    (hSp : Sp ≤ 3 * n * (t * t) + ρ * t) (hSm : Sm ≤ 3 * n * (t * t) + ρ * t) :
    Sb + Sc + (|a| * ρ + Sp) + (|a| * ρ + Sm) ≤ 2 * |a| * ρ + 2 * ρ * t + 20 * (n + 1) ^ 2 * t ^ 2 := by
  have ht0 : 0 ≤ t := by rw [ht']; positivity
  have htt : 0 ≤ t * t := by positivity
  have hgb : γ * β ≤ t * t := by nlinarith
  have hSc' : Sc ≤ (n - 1) / 2 * ((n + 2) * (t * t)) :=
    hSc.trans (mul_le_mul_of_nonneg_left (by nlinarith) (by linarith))
  have hn2 : (n - 1) / 2 * ((n + 2) * (t * t)) + (n + 1) * (t * t) + 6 * n * (t * t) ≤ 20 * (n + 1) ^ 2 * t ^ 2 := by
    have : 0 ≤ ((n + 1) ^ 2 * 20 - ((n - 1) / 2 * (n + 2) + (n + 1) + 6 * n)) * (t * t) := by
      apply mul_nonneg _ htt
      nlinarith
    nlinarith
  nlinarith

theorem sum_b {n ρ : ℝ} {b c p m : ℝ⟦X⟧} (hn : 1 < n) (hρ : 0 ≤ ρ) {a : ℝ} (h : Rec n a b c p m) (L : ℕ) :
    ∑ k ∈ range L, |coeff (k + 2) b| * ρ ^ (k + 2) ≤
      nm ρ (L + 1) p * nm ρ (L + 1) p + nm ρ (L + 1) m * nm ρ (L + 1) m +
        nm ρ (L + 1) (b - 1) * (nm ρ (L + 1) p * nm ρ (L + 1) p + nm ρ (L + 1) m * nm ρ (L + 1) m) +
        (n - 1) * (nm ρ (L + 1) (b - 1) * nm ρ (L + 1) (b - 1)) := by
  have hn1 : (0 : ℝ) ≤ n - 1 := by linarith
  have nP : nm ρ (L + 1) (p ^ 2 + m ^ 2) ≤ nm ρ (L + 1) p * nm ρ (L + 1) p + nm ρ (L + 1) m * nm ρ (L + 1) m := by
    refine (nm_add ρ _ _ _ hρ).trans ?_
    rw [pow_two, pow_two]
    exact add_le_add (nm_mul hρ _ _ _) (nm_mul hρ _ _ _)
  calc ∑ k ∈ range L, |coeff (k + 2) b| * ρ ^ (k + 2)
      ≤ ∑ k ∈ range L, (midW ρ k p p + midW ρ k m m + midW ρ k (b - 1) (p ^ 2 + m ^ 2) +
          (n - 1) * midW ρ k (b - 1) (b - 1)) := by
        refine Finset.sum_le_sum fun k _ => ?_
        have := b_le hn hρ k b p m
        rw [← h.vb k] at this
        linarith [mul_comm (|coeff (k + 2) b|) (ρ ^ (k + 2))]
    _ = ∑ k ∈ range L, midW ρ k p p + ∑ k ∈ range L, midW ρ k m m +
          ∑ k ∈ range L, midW ρ k (b - 1) (p ^ 2 + m ^ 2) + (n - 1) * ∑ k ∈ range L, midW ρ k (b - 1) (b - 1) := by
        simp only [Finset.sum_add_distrib, Finset.mul_sum]
    _ ≤ _ := by
        have s1 := midW_sum hρ L p p
        have s2 := midW_sum hρ L m m
        have s3 := midW_sum hρ L (b - 1) (p ^ 2 + m ^ 2)
        have s4 := mul_le_mul_of_nonneg_left (midW_sum hρ L (b - 1) (b - 1)) hn1
        have s3' := s3.trans (mul_le_mul_of_nonneg_left nP (nm_nonneg hρ _ _))
        linarith

theorem sum_c {n ρ : ℝ} {b c p m : ℝ⟦X⟧} (hn : 1 < n) (hρ : 0 ≤ ρ) {a : ℝ} (h : Rec n a b c p m) (L : ℕ) :
    ∑ k ∈ range L, |coeff (k + 2) c| * ρ ^ (k + 2) ≤
      (n - 1) / 2 * (∑ k ∈ range L, |coeff (k + 2) b| * ρ ^ (k + 2) +
        nm ρ (L + 1) (c - 1) * nm ρ (L + 1) (b - 1)) := by
  calc ∑ k ∈ range L, |coeff (k + 2) c| * ρ ^ (k + 2)
      ≤ ∑ k ∈ range L, (n - 1) / 2 * (|coeff (k + 2) b| * ρ ^ (k + 2) + midW ρ k (c - 1) (b - 1)) := by
        refine Finset.sum_le_sum fun k _ => ?_
        have := c_le hn hρ k b c p m
        rw [← h.vc k, ← h.vb k] at this
        linarith [mul_comm (|coeff (k + 2) c|) (ρ ^ (k + 2)), mul_comm (|coeff (k + 2) b|) (ρ ^ (k + 2))]
    _ = (n - 1) / 2 * (∑ k ∈ range L, |coeff (k + 2) b| * ρ ^ (k + 2) + ∑ k ∈ range L, midW ρ k (c - 1) (b - 1)) := by
        rw [← Finset.mul_sum, Finset.sum_add_distrib]
    _ ≤ _ := by
        have s := midW_sum hρ L (c - 1) (b - 1)
        apply mul_le_mul_of_nonneg_left _ (by linarith)
        linarith

/-- The common bound for p and m at order k + 2. -/
def Yk (n ρ : ℝ) (k : ℕ) (b c p m : ℝ⟦X⟧) : ℝ :=
  (midW ρ k (Gs n b c) p + 2 * midW ρ k (c - 1) p + n / 2 * midW ρ k (c - 1) (p + m) +
        ρ * (|coeff (k + 1) p| * ρ ^ (k + 1))) +
      (midW ρ k (Gs n b c) m + 2 * midW ρ k (c - 1) m + n / 2 * midW ρ k (c - 1) (p + m) +
        ρ * (|coeff (k + 1) m| * ρ ^ (k + 1)))

theorem pm_le {n ρ : ℝ} (hn : 1 < n) (hρ : 0 ≤ ρ) (k : ℕ) (b c p m : ℝ⟦X⟧) :
    ρ ^ (k + 2) * |pval n k b c p m| ≤ Yk n ρ k b c p m ∧ ρ ^ (k + 2) * |mval n k b c p m| ≤ Yk n ρ k b c p m := by
  have r3 := R3_le hn hρ k b c p m
  have r4 := R4_le hn hρ k b c p m
  have hpow : 0 ≤ ρ ^ (k + 2) := pow_nonneg hρ _
  refine ⟨?_, ?_⟩
  · have := abs_pval_le hn k (R3 n k b c p m) (R4 n k b c p m)
    unfold pval Yk
    calc ρ ^ (k + 2) * |(mD n k * R3 n k b c p m - mB n * R4 n k b c p m) * (dt n k)⁻¹|
        ≤ ρ ^ (k + 2) * ((|R3 n k b c p m| + |R4 n k b c p m|) / ((k : ℝ) + 1)) :=
          mul_le_mul_of_nonneg_left this hpow
      _ = ρ ^ (k + 2) * |R3 n k b c p m| / ((k : ℝ) + 1) + ρ ^ (k + 2) * |R4 n k b c p m| / ((k : ℝ) + 1) := by
          ring
      _ ≤ _ := add_le_add r3 r4
  · have := abs_mval_le hn k (R3 n k b c p m) (R4 n k b c p m)
    unfold mval Yk
    calc ρ ^ (k + 2) * |(mA n k * R4 n k b c p m - mC n * R3 n k b c p m) * (dt n k)⁻¹|
        ≤ ρ ^ (k + 2) * ((|R3 n k b c p m| + |R4 n k b c p m|) / ((k : ℝ) + 1)) :=
          mul_le_mul_of_nonneg_left this hpow
      _ = ρ ^ (k + 2) * |R3 n k b c p m| / ((k : ℝ) + 1) + ρ ^ (k + 2) * |R4 n k b c p m| / ((k : ℝ) + 1) := by
          ring
      _ ≤ _ := add_le_add r3 r4

theorem sum_Y {n ρ : ℝ} (hn : 1 < n) (hρ : 0 ≤ ρ) (L : ℕ) (b c p m : ℝ⟦X⟧) :
    ∑ k ∈ range L, Yk n ρ k b c p m ≤
      nm ρ (L + 1) (Gs n b c) * nm ρ (L + 1) p + nm ρ (L + 1) (Gs n b c) * nm ρ (L + 1) m +
      2 * (nm ρ (L + 1) (c - 1) * nm ρ (L + 1) p) + 2 * (nm ρ (L + 1) (c - 1) * nm ρ (L + 1) m) +
      n / 2 * (nm ρ (L + 1) (c - 1) * (nm ρ (L + 1) p + nm ρ (L + 1) m)) +
      n / 2 * (nm ρ (L + 1) (c - 1) * (nm ρ (L + 1) p + nm ρ (L + 1) m)) +
      ρ * nm ρ (L + 1) p + ρ * nm ρ (L + 1) m := by
  have s1 := midW_sum hρ L (Gs n b c) p
  have s2 := midW_sum hρ L (c - 1) p
  have s3 := midW_sum hρ L (Gs n b c) m
  have s4 := midW_sum hρ L (c - 1) m
  have s5 := midW_sum hρ L (c - 1) (p + m)
  have s6 := shift_sum_le ρ L p
  have s7 := shift_sum_le ρ L m
  have nPM : nm ρ (L + 1) (p + m) ≤ nm ρ (L + 1) p + nm ρ (L + 1) m := nm_add ρ _ _ _ hρ
  have hγ0 : 0 ≤ nm ρ (L + 1) (c - 1) := nm_nonneg hρ _ _
  have h4 : n / 2 * ∑ k ∈ range L, midW ρ k (c - 1) (p + m) ≤
      n / 2 * (nm ρ (L + 1) (c - 1) * (nm ρ (L + 1) p + nm ρ (L + 1) m)) :=
    mul_le_mul_of_nonneg_left (s5.trans (mul_le_mul_of_nonneg_left nPM hγ0)) (by linarith)
  have h8 := mul_le_mul_of_nonneg_left s6 hρ
  have h9 := mul_le_mul_of_nonneg_left s7 hρ
  unfold Yk
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum]
  linarith

theorem step {n a ρ : ℝ} {b c p m : ℝ⟦X⟧} (hn : 1 < n) (hρ : 0 ≤ ρ) (h : Rec n a b c p m) (L : ℕ)
    (ht : tt ρ (L + 1) b c p m ≤ 1) :
    tt ρ (L + 2) b c p m ≤ 2 * |a| * ρ + 2 * ρ * tt ρ (L + 1) b c p m +
      20 * (n + 1) ^ 2 * tt ρ (L + 1) b c p m ^ 2 := by
  have hβ0 : 0 ≤ nm ρ (L + 1) (b - 1) := nm_nonneg hρ _ _
  have hγ0 : 0 ≤ nm ρ (L + 1) (c - 1) := nm_nonneg hρ _ _
  have hπ0 : 0 ≤ nm ρ (L + 1) p := nm_nonneg hρ _ _
  have hμ0 : 0 ≤ nm ρ (L + 1) m := nm_nonneg hρ _ _
  have ht' : tt ρ (L + 1) b c p m = nm ρ (L + 1) (b - 1) + nm ρ (L + 1) (c - 1) + nm ρ (L + 1) p + nm ρ (L + 1) m :=
    rfl
  have e0 : ∀ f : ℝ⟦X⟧, coeff 0 f = 1 → coeff 0 (f - 1) = 0 := fun f hf => by
    rw [map_sub, hf, coeff_one]; simp
  have e1 : ∀ f : ℝ⟦X⟧, coeff 1 f = 0 → coeff 1 (f - 1) = 0 := fun f hf => by
    rw [map_sub, hf, coeff_one]; simp
  have e2 : ∀ (f : ℝ⟦X⟧) (i : ℕ), i ≠ 0 → coeff i (f - 1) = coeff i f := fun f i hi => by
    rw [map_sub, coeff_one]; simp [hi]
  have splitb : nm ρ (L + 2) (b - 1) = ∑ k ∈ range L, |coeff (k + 2) b| * ρ ^ (k + 2) := by
    rw [nm_split, e0 b h.b0, e1 b h.b1]
    simp only [abs_zero, zero_mul, zero_add]
    exact Finset.sum_congr rfl fun k _ => by rw [e2 b _ (by omega)]
  have splitc : nm ρ (L + 2) (c - 1) = ∑ k ∈ range L, |coeff (k + 2) c| * ρ ^ (k + 2) := by
    rw [nm_split, e0 c h.c0, e1 c h.c1]
    simp only [abs_zero, zero_mul, zero_add]
    exact Finset.sum_congr rfl fun k _ => by rw [e2 c _ (by omega)]
  have splitp : nm ρ (L + 2) p = |a| * ρ + ∑ k ∈ range L, |coeff (k + 2) p| * ρ ^ (k + 2) := by
    rw [nm_split, h.p0, h.p1]; simp
  have splitm : nm ρ (L + 2) m = |a| * ρ + ∑ k ∈ range L, |coeff (k + 2) m| * ρ ^ (k + 2) := by
    rw [nm_split, h.m0, h.m1]; simp
  have hSb := (sum_b hn hρ h L).trans (arith_b hn hβ0 hγ0 hπ0 hμ0 ht' ht)
  have hSc := sum_c hn hρ h L
  have hY := (sum_Y hn hρ L b c p m).trans
    (arith_y hn hρ hβ0 hγ0 hπ0 hμ0 ht' ht (nm_Gs hn hρ (L + 1) b c))
  have Sp : ∑ k ∈ range L, |coeff (k + 2) p| * ρ ^ (k + 2) ≤ 3 * n * (tt ρ (L + 1) b c p m * tt ρ (L + 1) b c p m) +
      ρ * tt ρ (L + 1) b c p m := by
    refine le_trans (Finset.sum_le_sum fun k _ => ?_) hY
    have := (pm_le hn hρ k b c p m).1
    rw [← h.vp k] at this
    linarith [mul_comm (|coeff (k + 2) p|) (ρ ^ (k + 2))]
  have Sm : ∑ k ∈ range L, |coeff (k + 2) m| * ρ ^ (k + 2) ≤ 3 * n * (tt ρ (L + 1) b c p m * tt ρ (L + 1) b c p m) +
      ρ * tt ρ (L + 1) b c p m := by
    refine le_trans (Finset.sum_le_sum fun k _ => ?_) hY
    have := (pm_le hn hρ k b c p m).2
    rw [← h.vm k] at this
    linarith [mul_comm (|coeff (k + 2) m|) (ρ ^ (k + 2))]
  show nm ρ (L + 2) (b - 1) + nm ρ (L + 2) (c - 1) + nm ρ (L + 2) p + nm ρ (L + 2) m ≤ _
  rw [splitb, splitc, splitp, splitm]
  exact arith_final hn hβ0 hγ0 hπ0 hμ0 ht' hSb hSc Sp Sm

/-- The radius and the size: X0 = 1/(2Λ), ρ = X0/(4 (|a| + 1)), Λ = 20 (n + 1)². -/
def X0 (n : ℝ) : ℝ := 1 / (2 * (20 * (n + 1) ^ 2))

def rho0 (n a : ℝ) : ℝ := X0 n / (4 * (|a| + 1))

theorem X0_pos {n : ℝ} (hn : 1 < n) : 0 < X0 n := by unfold X0; positivity

theorem X0_le {n : ℝ} (hn : 1 < n) : X0 n ≤ 1 := by
  unfold X0
  rw [div_le_one (by positivity)]
  nlinarith

theorem rho0_pos {n : ℝ} (a : ℝ) (hn : 1 < n) : 0 < rho0 n a := by
  unfold rho0; have := X0_pos hn; positivity

theorem tt_bound {n a : ℝ} {b c p m : ℝ⟦X⟧} (hn : 1 < n) (h : Rec n a b c p m) :
    ∀ L : ℕ, tt (rho0 n a) (L + 2) b c p m ≤ X0 n := by
  have hρ := (rho0_pos a hn).le
  have hX := X0_pos hn
  have hX1 := X0_le hn
  have hρX : 2 * |a| * rho0 n a + 2 * rho0 n a * X0 n ≤ X0 n / 2 := by
    have e : rho0 n a * (4 * (|a| + 1)) = X0 n := by
      unfold rho0; field_simp
    have h1 : 2 * rho0 n a * (|a| + X0 n) ≤ 2 * rho0 n a * (|a| + 1) :=
      mul_le_mul_of_nonneg_left (by linarith) (by positivity)
    nlinarith
  have hΛ : 20 * (n + 1) ^ 2 * X0 n ^ 2 = X0 n / 2 := by
    unfold X0; field_simp
  have h1 : tt (rho0 n a) 1 b c p m = 0 := by
    unfold tt nm
    simp [h.p0, h.m0, coeff_one, h.b0, h.c0]
  intro L
  induction L with
  | zero =>
    have := step hn hρ h 0 (by simp only [zero_add]; rw [h1]; norm_num)
    simp only [zero_add] at this ⊢
    rw [h1] at this
    nlinarith
  | succ L ih =>
    have := step hn hρ h (L + 1) (by linarith [ih])
    have hT0 : 0 ≤ tt (rho0 n a) (L + 2) b c p m := by
      unfold tt; have := nm_nonneg hρ (L + 2) (b - 1); have := nm_nonneg hρ (L + 2) (c - 1)
      have := nm_nonneg hρ (L + 2) p; have := nm_nonneg hρ (L + 2) m; linarith
    have e1 : 2 * rho0 n a * tt (rho0 n a) (L + 2) b c p m ≤ 2 * rho0 n a * X0 n :=
      mul_le_mul_of_nonneg_left ih (by positivity)
    have e2 : tt (rho0 n a) (L + 2) b c p m ^ 2 ≤ X0 n ^ 2 := pow_le_pow_left₀ hT0 ih 2
    have e3 : 20 * (n + 1) ^ 2 * tt (rho0 n a) (L + 2) b c p m ^ 2 ≤ 20 * (n + 1) ^ 2 * X0 n ^ 2 :=
      mul_le_mul_of_nonneg_left e2 (by positivity)
    linarith

theorem term_le_tt {ρ : ℝ} (hρ : 0 ≤ ρ) (b c p m : ℝ⟦X⟧) (i : ℕ) :
    |coeff i (b - 1)| * ρ ^ i ≤ tt ρ (i + 2) b c p m ∧ |coeff i (c - 1)| * ρ ^ i ≤ tt ρ (i + 2) b c p m ∧
    |coeff i p| * ρ ^ i ≤ tt ρ (i + 2) b c p m ∧ |coeff i m| * ρ ^ i ≤ tt ρ (i + 2) b c p m := by
  have single : ∀ f : ℝ⟦X⟧, |coeff i f| * ρ ^ i ≤ nm ρ (i + 2) f := fun f => by
    unfold nm
    exact Finset.single_le_sum (f := fun j => |coeff j f| * ρ ^ j) (fun j _ => by positivity)
      (mem_range.mpr (by omega))
  have := nm_nonneg hρ (i + 2) (b - 1)
  have := nm_nonneg hρ (i + 2) (c - 1)
  have := nm_nonneg hρ (i + 2) p
  have := nm_nonneg hρ (i + 2) m
  have s1 := single (b - 1)
  have s2 := single (c - 1)
  have s3 := single p
  have s4 := single m
  unfold tt
  refine ⟨by linarith, by linarith, by linarith, by linarith⟩

/-- **Convergence by majorants.** For n > 1 and every a, the coefficients of b, c, p, m of a solution of the
recursion satisfy |b_i| ρ^i ≤ 2, |c_i| ρ^i ≤ 2, |p_i| ρ^i ≤ 1, |m_i| ρ^i ≤ 1 with ρ = `rho0 n a` > 0. -/
theorem coeff_bound {n a : ℝ} {b c p m : ℝ⟦X⟧} (hn : 1 < n) (h : Rec n a b c p m) (i : ℕ) :
    |coeff i b| * rho0 n a ^ i ≤ 2 ∧ |coeff i c| * rho0 n a ^ i ≤ 2 ∧ |coeff i p| * rho0 n a ^ i ≤ 1 ∧
      |coeff i m| * rho0 n a ^ i ≤ 1 := by
  have hρ := (rho0_pos a hn).le
  have hX1 := X0_le hn
  have hT := tt_bound hn h i
  obtain ⟨s1, s2, s3, s4⟩ := term_le_tt hρ b c p m i
  have hpow : 0 ≤ rho0 n a ^ i := pow_nonneg hρ i
  have hb : |coeff i b| ≤ |coeff i (b - 1)| + |coeff i 1| := by
    have : b = (b - 1) + 1 := by ring
    calc |coeff i b| = |coeff i ((b - 1) + 1)| := by rw [← this]
      _ ≤ _ := by rw [map_add]; exact abs_add_le _ _
  have hc : |coeff i c| ≤ |coeff i (c - 1)| + |coeff i 1| := by
    have : c = (c - 1) + 1 := by ring
    calc |coeff i c| = |coeff i ((c - 1) + 1)| := by rw [← this]
      _ ≤ _ := by rw [map_add]; exact abs_add_le _ _
  have h1 : |coeff i (1 : ℝ⟦X⟧)| * rho0 n a ^ i ≤ 1 := by
    rw [coeff_one]
    split_ifs with hi
    · subst hi; simp
    · simp
  refine ⟨?_, ?_, by linarith, by linarith⟩
  · calc |coeff i b| * rho0 n a ^ i ≤ (|coeff i (b - 1)| + |coeff i 1|) * rho0 n a ^ i :=
          mul_le_mul_of_nonneg_right hb hpow
      _ ≤ 2 := by nlinarith
  · calc |coeff i c| * rho0 n a ^ i ≤ (|coeff i (c - 1)| + |coeff i 1|) * rho0 n a ^ i :=
          mul_le_mul_of_nonneg_right hc hpow
      _ ≤ 2 := by nlinarith


/-- f converges absolutely at every |x| < ρ. -/
def Ok (ρ : ℝ) (f : ℝ⟦X⟧) : Prop := ∀ r : ℝ, 0 ≤ r → r < ρ → Summable fun i => |coeff i f| * r ^ i

/-- The value of the series f at x. -/
def ev (f : ℝ⟦X⟧) (x : ℝ) : ℝ := ∑' i, coeff i f * x ^ i

theorem Ok.norm_summable {ρ : ℝ} {f : ℝ⟦X⟧} (h : Ok ρ f) {x : ℝ} (hx : |x| < ρ) :
    Summable fun i => ‖coeff i f * x ^ i‖ := by
  have := h |x| (abs_nonneg x) hx
  refine this.congr fun i => ?_
  rw [norm_mul, norm_pow, Real.norm_eq_abs, Real.norm_eq_abs]

theorem Ok.summable {ρ : ℝ} {f : ℝ⟦X⟧} (h : Ok ρ f) {x : ℝ} (hx : |x| < ρ) :
    Summable fun i => coeff i f * x ^ i := (h.norm_summable hx).of_norm

theorem ok_of_bound {ρ M : ℝ} (hρ : 0 < ρ) {f : ℝ⟦X⟧} (h : ∀ i, |coeff i f| * ρ ^ i ≤ M) : Ok ρ f := by
  intro r hr0 hr
  have hq : r / ρ < 1 := (div_lt_one hρ).mpr hr
  refine Summable.of_nonneg_of_le (fun i => by positivity) (fun i => ?_)
    ((summable_geometric_of_lt_one (div_nonneg hr0 hρ.le) hq).mul_left M)
  calc |coeff i f| * r ^ i = (|coeff i f| * ρ ^ i) * (r / ρ) ^ i := by rw [div_pow]; field_simp
    _ ≤ M * (r / ρ) ^ i := by gcongr; exact h i

theorem Ok.add {ρ : ℝ} {f g : ℝ⟦X⟧} (hf : Ok ρ f) (hg : Ok ρ g) : Ok ρ (f + g) := fun r h0 h1 =>
  Summable.of_nonneg_of_le (fun i => by positivity)
    (fun i => by rw [map_add, ← add_mul]; gcongr; exact abs_add_le _ _) ((hf r h0 h1).add (hg r h0 h1))

theorem Ok.neg {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) : Ok ρ (-f) := fun r h0 h1 => by
  simpa using hf r h0 h1

theorem Ok.sub {ρ : ℝ} {f g : ℝ⟦X⟧} (hf : Ok ρ f) (hg : Ok ρ g) : Ok ρ (f - g) := by
  rw [sub_eq_add_neg]; exact hf.add hg.neg

theorem Ok.C_mul {ρ : ℝ} (c : ℝ) {f : ℝ⟦X⟧} (hf : Ok ρ f) : Ok ρ (C c * f) := fun r h0 h1 => by
  refine ((hf r h0 h1).mul_left |c|).congr fun i => ?_
  rw [coeff_C_mul, abs_mul]; ring

theorem Ok.const (ρ : ℝ) (c : ℝ) : Ok ρ (C c : ℝ⟦X⟧) := fun r h0 h1 => by
  refine summable_of_ne_finset_zero (s := {0}) fun i hi => ?_
  have : i ≠ 0 := by simpa using hi
  simp [coeff_C, this]

theorem Ok.one (ρ : ℝ) : Ok ρ (1 : ℝ⟦X⟧) := by
  simpa using Ok.const ρ 1

theorem Ok.X (ρ : ℝ) : Ok ρ (X : ℝ⟦X⟧) := fun r h0 h1 => by
  refine summable_of_ne_finset_zero (s := {1}) fun i hi => ?_
  have : i ≠ 1 := by simpa using hi
  simp [coeff_X, this]

theorem Ok.mul {ρ : ℝ} {f g : ℝ⟦X⟧} (hf : Ok ρ f) (hg : Ok ρ g) : Ok ρ (f * g) := by
  intro r h0 h1
  have h := summable_norm_sum_mul_antidiagonal_of_summable_norm (f := fun i => coeff i f * r ^ i)
    (g := fun i => coeff i g * r ^ i) (hf.norm_summable (by rwa [abs_of_nonneg h0]))
    (hg.norm_summable (by rwa [abs_of_nonneg h0]))
  refine h.congr fun n => ?_
  have e : ∑ kl ∈ antidiagonal n, coeff kl.1 f * r ^ kl.1 * (coeff kl.2 g * r ^ kl.2) =
      coeff n (f * g) * r ^ n := by
    rw [coeff_mul, Finset.sum_mul]
    refine Finset.sum_congr rfl fun kl hkl => ?_
    have := Finset.HasAntidiagonal.mem_antidiagonal.mp hkl
    rw [← this, pow_add]; ring
  rw [e, norm_mul, norm_pow, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg h0]

theorem Ok.pow2 {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) : Ok ρ (f ^ 2) := by
  rw [pow_two]; exact hf.mul hf

theorem Ok.deriv {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) : Ok ρ (d⁄dX f) := by
  intro r h0 h1
  set s := (r + ρ) / 2 with hs
  have hrs : r < s := by simp only [hs]; linarith
  have hsρ : s < ρ := by simp only [hs]; linarith
  have hs0 : 0 < s := by linarith
  have hsum := hf s hs0.le hsρ
  set M := ∑' i, |coeff i f| * s ^ i
  have hM : ∀ i, |coeff i f| * s ^ i ≤ M := fun i => hsum.le_tsum i fun j _ => by positivity
  have hq : r / s < 1 := (div_lt_one hs0).mpr hrs
  have hq' : ‖r / s‖ < 1 := by rw [Real.norm_eq_abs, abs_of_nonneg (div_nonneg h0 hs0.le)]; exact hq
  have hsm : Summable fun i : ℕ => (M / s) * (((i : ℝ) + 1) * (r / s) ^ i) := by
    refine Summable.mul_left _ ?_
    have h1 := (summable_pow_mul_geometric_of_norm_lt_one 1 hq')
    have h2 := summable_geometric_of_lt_one (div_nonneg h0 hs0.le) hq
    simpa [add_mul] using h1.add h2
  refine Summable.of_nonneg_of_le (fun i => by positivity) (fun i => ?_) hsm
  rw [coeff_derivative, abs_mul, abs_of_nonneg (by positivity : (0 : ℝ) ≤ (i : ℝ) + 1)]
  have e : r ^ i = (r / s) ^ i * s ^ i := by rw [← mul_pow]; field_simp
  have hi := hM (i + 1)
  rw [e]
  calc |coeff (i + 1) f| * ((i : ℝ) + 1) * ((r / s) ^ i * s ^ i)
      = (|coeff (i + 1) f| * s ^ (i + 1)) / s * (((i : ℝ) + 1) * (r / s) ^ i) := by
        rw [pow_succ]; field_simp
    _ ≤ M / s * (((i : ℝ) + 1) * (r / s) ^ i) := by gcongr

theorem ev_add {ρ : ℝ} {f g : ℝ⟦X⟧} (hf : Ok ρ f) (hg : Ok ρ g) {x : ℝ} (hx : |x| < ρ) :
    ev (f + g) x = ev f x + ev g x := by
  unfold ev
  rw [← (hf.summable hx).tsum_add (hg.summable hx)]
  refine tsum_congr fun i => ?_
  rw [map_add]; ring

theorem ev_neg {f : ℝ⟦X⟧} (x : ℝ) : ev (-f) x = -ev f x := by
  unfold ev
  rw [← tsum_neg]
  refine tsum_congr fun i => ?_
  rw [map_neg]; ring

theorem ev_sub {ρ : ℝ} {f g : ℝ⟦X⟧} (hf : Ok ρ f) (hg : Ok ρ g) {x : ℝ} (hx : |x| < ρ) :
    ev (f - g) x = ev f x - ev g x := by
  rw [sub_eq_add_neg, ev_add hf hg.neg hx, ev_neg]; ring

theorem ev_C_mul (c : ℝ) (f : ℝ⟦X⟧) (x : ℝ) : ev (C c * f) x = c * ev f x := by
  unfold ev
  rw [← tsum_mul_left]
  refine tsum_congr fun i => ?_
  rw [coeff_C_mul]; ring

theorem ev_const (c : ℝ) (x : ℝ) : ev (C c : ℝ⟦X⟧) x = c := by
  unfold ev
  rw [tsum_eq_single 0]
  · simp
  · intro i hi; simp [coeff_C, hi]

theorem ev_one (x : ℝ) : ev (1 : ℝ⟦X⟧) x = 1 := by
  simpa using ev_const 1 x

theorem ev_X (x : ℝ) : ev (X : ℝ⟦X⟧) x = x := by
  unfold ev
  rw [tsum_eq_single 1]
  · simp
  · intro i hi; simp [coeff_X, hi]

theorem ev_mul {ρ : ℝ} {f g : ℝ⟦X⟧} (hf : Ok ρ f) (hg : Ok ρ g) {x : ℝ} (hx : |x| < ρ) :
    ev (f * g) x = ev f x * ev g x := by
  unfold ev
  rw [tsum_mul_tsum_eq_tsum_sum_antidiagonal_of_summable_norm (hf.norm_summable hx) (hg.norm_summable hx)]
  refine tsum_congr fun n => ?_
  rw [coeff_mul, Finset.sum_mul]
  refine Finset.sum_congr rfl fun kl hkl => ?_
  have := Finset.HasAntidiagonal.mem_antidiagonal.mp hkl
  rw [← this, pow_add]; ring

theorem ev_pow2 {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) {x : ℝ} (hx : |x| < ρ) : ev (f ^ 2) x = ev f x ^ 2 := by
  rw [pow_two, ev_mul hf hf hx]; ring

theorem hasDerivAt_ev {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) {x : ℝ} (hx : |x| < ρ) :
    HasDerivAt (ev f) (ev (d⁄dX f) x) x := by
  set r' := (|x| + ρ) / 2 with hr'
  have hxr : |x| < r' := by simp only [hr']; linarith
  have hr'ρ : r' < ρ := by simp only [hr']; linarith
  set s := (r' + ρ) / 2 with hs
  have hr's : r' < s := by simp only [hs]; linarith
  have hsρ : s < ρ := by simp only [hs]; linarith
  have hs0 : 0 < s := by have := abs_nonneg x; simp only [hs, hr']; linarith
  have hr'0 : 0 < r' := by have := abs_nonneg x; simp only [hr']; linarith
  have hsum := hf s hs0.le hsρ
  set M := ∑' i, |coeff i f| * s ^ i
  have hM : ∀ i, |coeff i f| * s ^ i ≤ M := fun i => hsum.le_tsum i fun j _ => by positivity
  have hq : r' / s < 1 := (div_lt_one hs0).mpr hr's
  have hq' : ‖r' / s‖ < 1 := by rw [Real.norm_eq_abs, abs_of_nonneg (div_nonneg hr'0.le hs0.le)]; exact hq
  have hsm : Summable fun i : ℕ => (M / r') * ((i : ℝ) * (r' / s) ^ i) := by
    refine Summable.mul_left _ ?_
    simpa using summable_pow_mul_geometric_of_norm_lt_one 1 hq'
  have hd : ∀ (i : ℕ) (y : ℝ), HasDerivAt (fun z : ℝ => coeff i f * z ^ i) (coeff i f * ((i : ℝ) * y ^ (i - 1))) y :=
    fun i y => (hasDerivAt_pow i y).const_mul _
  have hbound : ∀ (i : ℕ) (y : ℝ), |y| ≤ r' →
      ‖coeff i f * ((i : ℝ) * y ^ (i - 1))‖ ≤ (M / r') * ((i : ℝ) * (r' / s) ^ i) := by
    intro i y hy
    rcases i with _ | i
    · simp
    · simp only [Nat.add_sub_cancel, Nat.cast_add, Nat.cast_one]
      rw [norm_mul, norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, norm_pow, Real.norm_eq_abs,
        abs_of_nonneg (by positivity : (0 : ℝ) ≤ (i : ℝ) + 1)]
      have h1 : |y| ^ i ≤ r' ^ i := pow_le_pow_left₀ (abs_nonneg y) hy i
      have hi := hM (i + 1)
      have e : r' ^ i = (r' / s) ^ (i + 1) * s ^ (i + 1) / r' := by
        rw [← mul_pow]; field_simp; ring
      calc |coeff (i + 1) f| * (((i : ℝ) + 1) * |y| ^ i) ≤ |coeff (i + 1) f| * (((i : ℝ) + 1) * r' ^ i) := by gcongr
        _ = (|coeff (i + 1) f| * s ^ (i + 1)) / r' * (((i : ℝ) + 1) * (r' / s) ^ (i + 1)) := by
            rw [e]; field_simp
        _ ≤ M / r' * (((i : ℝ) + 1) * (r' / s) ^ (i + 1)) := by gcongr
  have hmain := hasDerivAt_tsum_of_isPreconnected (g := fun (i : ℕ) (z : ℝ) => coeff i f * z ^ i)
    (g' := fun (i : ℕ) (y : ℝ) => coeff i f * ((i : ℝ) * y ^ (i - 1))) (u := fun i : ℕ => (M / r') * ((i : ℝ) * (r' / s) ^ i))
    (t := Metric.ball (0 : ℝ) r') (y₀ := 0) hsm Metric.isOpen_ball (convex_ball _ _).isPreconnected
    (fun i y _ => hd i y)
    (fun i y hy => hbound i y (by rw [Metric.mem_ball, dist_zero_right, Real.norm_eq_abs] at hy; exact hy.le))
    (Metric.mem_ball_self hr'0) (hf.summable (by rw [abs_zero]; linarith [abs_nonneg x]))
    (by rw [Metric.mem_ball, dist_zero_right, Real.norm_eq_abs]; exact hxr)
  have hsx : Summable fun i : ℕ => coeff i f * ((i : ℝ) * x ^ (i - 1)) :=
    Summable.of_norm_bounded hsm fun i => hbound i x hxr.le
  have e : ∑' i : ℕ, coeff i f * ((i : ℝ) * x ^ (i - 1)) = ev (d⁄dX f) x := by
    rw [hsx.tsum_eq_zero_add]
    simp only [ev, Nat.cast_zero, zero_mul, mul_zero, zero_add, Nat.add_sub_cancel, coeff_derivative]
    refine tsum_congr fun i => ?_
    push_cast; ring
  rw [e] at hmain
  exact hmain


open DSS.CssConstraint

/-- The series identity X M̂′ = (1 − (n − 1) b) M̂ for M̂ = X ((n − 1)(b − 1) − p² − m²) + c (p² − m²). -/
theorem Mhat_diff {n : ℝ} {b c p m : ℝ⟦X⟧} (h : Sol n b c p m) :
    X * d⁄dX (X * (C (n - 1) * (b - 1) - (p ^ 2 + m ^ 2)) + c * (p ^ 2 - m ^ 2)) =
      (1 - C (n - 1) * b) * (X * (C (n - 1) * (b - 1) - (p ^ 2 + m ^ 2)) + c * (p ^ 2 - m ^ 2)) := by
  have e1 := h.e1
  have e2 := h.e2
  have e3 := h.e3
  have e4 := h.e4
  unfold Gs at e1 e3 e4
  have hnn : d⁄dX (C (n - 1) : ℝ⟦X⟧) = 0 := derivative_C
  have hrel : (C (n / 2) : ℝ⟦X⟧) * 2 = C (n - 1) + 1 := by
    rw [show (2 : ℝ⟦X⟧) = C 2 from (map_ofNat C 2).symm, ← map_mul, show (1 : ℝ⟦X⟧) = C 1 from (map_one C).symm,
      ← map_add]
    congr 1; ring
  generalize (C (n - 1) : ℝ⟦X⟧) = nn at e1 e2 e3 e4 hnn hrel ⊢
  generalize (C (n / 2) : ℝ⟦X⟧) = hh at e1 e2 e3 e4 hnn hrel ⊢
  simp only [Derivation.leibniz, Derivation.leibniz_pow, map_sub, map_add, derivative_X, hnn,
    derivative_one, smul_eq_mul, nsmul_eq_mul]
  push_cast
  linear_combination (X * nn) * e2 + (p ^ 2 - m ^ 2) * e1 + (-2 * p) * e3 + (-2 * m) * e4 + (-(p ^ 2 - m ^ 2) * c) * hrel


theorem coeff_X_diff (f : ℝ⟦X⟧) (k : ℕ) : coeff k (X * d⁄dX f) = k * coeff k f := by
  cases k with
  | zero => simp
  | succ j => rw [coeff_succ_X_mul, coeff_derivative]; push_cast; ring

/-- A series with X f′ = (α − β u) f, f₀ = 0, u₀ = 1 and k + β − α ≠ 0 for k ≥ 1 is zero. -/
theorem zero_of_diff {α β : ℝ} {u f : ℝ⟦X⟧} (hu : coeff 0 u = 1) (hf0 : coeff 0 f = 0)
    (hk : ∀ k : ℕ, 1 ≤ k → (k : ℝ) + β - α ≠ 0)
    (h : X * d⁄dX f = (C α - C β * u) * f) : f = 0 := by
  ext k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    rcases Nat.eq_zero_or_pos k with rfl | hk0
    · simpa using hf0
    · have e := congrArg (coeff k) h
      have hs : coeff k (u * f) = coeff k f := by
        rw [coeff_mul, Finset.sum_eq_single (0, k)]
        · simp [hu]
        · intro q hq hne
          have hq' := Finset.HasAntidiagonal.mem_antidiagonal.mp hq
          have : q.2 < k := by
            rcases q with ⟨q1, q2⟩
            simp only at hq' hne ⊢
            by_contra hcon
            apply hne
            have : q2 = k := by omega
            have : q1 = 0 := by omega
            simp [*]
          rw [ih q.2 this]; simp
        · intro hh; exact absurd (Finset.HasAntidiagonal.mem_antidiagonal.mpr (by simp)) hh
      rw [coeff_X_diff, sub_mul, map_sub, coeff_C_mul, mul_assoc, coeff_C_mul, hs] at e
      have h2 : ((k : ℝ) + β - α) * coeff k f = 0 := by linarith
      rcases mul_eq_zero.mp h2 with h3 | h3
      · exact absurd h3 (hk k hk0)
      · simpa using h3


open DSS.CssConstraint

theorem Mhat_zero {n : ℝ} (hn : 1 < n) {b c p m : ℝ⟦X⟧} (h : Sol n b c p m) (hb0 : coeff 0 b = 1)
    (hp0 : coeff 0 p = 0) (hm0 : coeff 0 m = 0) :
    X * (C (n - 1) * (b - 1) - (p ^ 2 + m ^ 2)) + c * (p ^ 2 - m ^ 2) = 0 := by
  refine zero_of_diff (α := 1) (β := n - 1) (u := b) hb0 ?_ ?_ ?_
  · rw [map_add, coeff_zero_X_mul, coeff_zero_mul', pow_two, pow_two, map_sub, coeff_zero_mul', coeff_zero_mul',
      hp0, hm0]
    ring
  · intro k hk
    have : (1 : ℝ) ≤ k := by exact_mod_cast hk
    intro h0; linarith
  · rw [Mhat_diff h, map_one]

/-- X Ĥ′ = Ĥ for Ĥ = (c − X) p − (c + X) m, from E1, E3, E4. -/
theorem Hhat_diff {n : ℝ} {b c p m : ℝ⟦X⟧} (h : Sol n b c p m) :
    X * d⁄dX ((c - X) * p - (c + X) * m) = (c - X) * p - (c + X) * m := by
  have e1 := h.e1
  have e3 := h.e3
  have e4 := h.e4
  unfold Gs at e1 e3 e4
  simp only [Derivation.leibniz, map_sub, map_add, derivative_X, smul_eq_mul]
  linear_combination (p - m) * e1 - e3 - e4


theorem Hhat_eq {n a : ℝ} {b c p m : ℝ⟦X⟧} (h : Sol n b c p m) (hc0 : coeff 0 c = 1) (hp0 : coeff 0 p = 0)
    (hm0 : coeff 0 m = 0) (hp1 : coeff 1 p = a) (hm1 : coeff 1 m = -a) :
    (c - X) * p - (c + X) * m = C (2 * a) * X := by
  have hd := Hhat_diff h
  ext k
  have hk := congrArg (coeff k) hd
  rw [coeff_X_diff] at hk
  rcases k with _ | _ | k
  · rw [map_sub, coeff_zero_mul', coeff_zero_mul', map_sub, map_add, hp0, hm0]
    simp
  · simp only [zero_add]
    rw [map_sub, DSS.CentreSeries.coeff_one_mul, DSS.CentreSeries.coeff_one_mul, map_sub, map_add, map_add]
    simp [hc0, hp0, hm0, hp1, hm1, coeff_X]
    ring
  · have h2 : ((k + 2 : ℕ) : ℝ) * coeff (k + 2) ((c - X) * p - (c + X) * m) = coeff (k + 2) ((c - X) * p - (c + X) * m) := hk
    have h3 : coeff (k + 2) ((c - X) * p - (c + X) * m) = 0 := by
      have : (((k + 2 : ℕ) : ℝ) - 1) * coeff (k + 2) ((c - X) * p - (c + X) * m) = 0 := by linarith
      rcases mul_eq_zero.mp this with h4 | h4
      · exfalso; push_cast at h4; linarith [(Nat.cast_nonneg k : (0 : ℝ) ≤ k)]
      · exact h4
    rw [h3, coeff_C_mul, coeff_X]
    simp


open DSS.CssConstraint

theorem ev_eqs {n ρ : ℝ} {b c p m : ℝ⟦X⟧} (h : Sol n b c p m) (hb : Ok ρ b) (hc : Ok ρ c) (hp : Ok ρ p)
    (hm : Ok ρ m) {x : ℝ} (hx : |x| < ρ) :
    Eqs n x (ev b x) (ev c x) (ev p x) (ev m x) (ev (d⁄dX b) x) (ev (d⁄dX c) x) (ev (d⁄dX p) x)
      (ev (d⁄dX m) x) := by
  have o1 := Ok.one ρ
  have oX := Ok.X ρ
  have hb1 : Ok ρ (b - 1) := hb.sub o1
  have hP : Ok ρ (p ^ 2 + m ^ 2) := hp.pow2.add hm.pow2
  have hpm : Ok ρ (p + m) := hp.add hm
  have hG : Ok ρ (Gs n b c) := (hc.mul hb1).C_mul (n - 1)
  have eG : ev (Gs n b c) x = (n - 1) * (ev c x * (ev b x - 1)) := by
    unfold Gs
    rw [ev_C_mul, ev_mul hc hb1 hx, ev_sub hb o1 hx, ev_one]
  have eXc : ev (X - c) x = x - ev c x := by rw [ev_sub oX hc hx, ev_X]
  have eXc' : ev (X + c) x = x + ev c x := by rw [ev_add oX hc hx, ev_X]
  have ePM : ev (p + m) x = ev p x + ev m x := ev_add hp hm hx
  have hGp : Ok ρ (Gs n b c * p) := hG.mul hp
  have hcp : Ok ρ (c * p) := hc.mul hp
  have hcm : Ok ρ (c * m) := hc.mul hm
  have hcpm : Ok ρ (C (n / 2) * (c * (p + m))) := (hc.mul hpm).C_mul (n / 2)
  have hGm : Ok ρ (Gs n b c * m) := hG.mul hm
  refine ⟨?_, ?_, ?_, ?_⟩
  · have := congrArg (fun f => ev f x) h.e1
    rw [ev_mul oX hc.deriv hx, ev_X, eG] at this
    linarith
  · have := congrArg (fun f => ev f x) h.e2
    rw [ev_mul oX hb.deriv hx, ev_X, ev_sub (hb.mul hP) ((hb.mul hb1).C_mul (n - 1)) hx, ev_mul hb hP hx,
      ev_add hp.pow2 hm.pow2 hx, ev_pow2 hp hx, ev_pow2 hm hx, ev_C_mul, ev_mul hb hb1 hx,
      ev_sub hb o1 hx, ev_one] at this
    linarith
  · have := congrArg (fun f => ev f x) h.e3
    rw [ev_mul (oX.mul (oX.sub hc)) hp.deriv hx, ev_mul oX (oX.sub hc) hx, ev_X, eXc,
      ev_add (hGp.sub hcp) hcpm hx, ev_sub hGp hcp hx, ev_mul hG hp hx, ev_mul hc hp hx, ev_C_mul,
      ev_mul hc hpm hx, ePM, eG] at this
    linarith
  · have := congrArg (fun f => ev f x) h.e4
    rw [ev_mul (oX.mul (oX.add hc)) hm.deriv hx, ev_mul oX (oX.add hc) hx, ev_X, eXc',
      ev_sub ((hGm.neg).add hcm) hcpm hx, ev_add hGm.neg hcm hx, ev_neg, ev_mul hG hm hx, ev_mul hc hm hx,
      ev_C_mul, ev_mul hc hpm hx, ePM, eG] at this
    linarith


open DSS.CssConstraint

/-- The built series converge in |x| < `rho0 n a`. -/
theorem ok_built {n a : ℝ} (hn : 1 < n) :
    Ok (rho0 n a) (bS n a) ∧ Ok (rho0 n a) (cS n a) ∧ Ok (rho0 n a) (pS n a) ∧ Ok (rho0 n a) (mS n a) := by
  have hρ := rho0_pos a hn
  have h := built_rec n a
  refine ⟨ok_of_bound hρ (M := 2) fun i => (coeff_bound hn h i).1, ok_of_bound hρ (M := 2) fun i => (coeff_bound hn h i).2.1,
    ok_of_bound hρ (M := 1) fun i => (coeff_bound hn h i).2.2.1, ok_of_bound hρ (M := 1) fun i => (coeff_bound hn h i).2.2.2⟩

theorem center_sol_ne {n : ℝ} (hn : 1 < n) : ∀ k : ℕ, n + ((k : ℝ) + 1) ≠ 0 := fun k => by
  have : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  intro h; linarith

/-- **The center's solution, as functions.** For n > 1 and every a, with ρ = `rho0 n a` > 0, the sums b, c, p, m of the
built series satisfy E1–E4 (`Eqs`) at every |x| < ρ, with the derivatives of the series. -/
theorem center_eqs {n a : ℝ} (hn : 1 < n) {x : ℝ} (hx : |x| < rho0 n a) :
    Eqs n x (ev (bS n a) x) (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) (ev (d⁄dX (bS n a)) x)
      (ev (d⁄dX (cS n a)) x) (ev (d⁄dX (pS n a)) x) (ev (d⁄dX (mS n a)) x) := by
  obtain ⟨hb, hc, hp, hm⟩ := ok_built (a := a) hn
  exact ev_eqs (centre_sol n a (center_sol_ne hn)) hb hc hp hm hx

theorem center_M {n a : ℝ} (hn : 1 < n) {x : ℝ} (hx : |x| < rho0 n a) (hx0 : x ≠ 0) :
    Mc n x (ev (bS n a) x) (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) = 0 := by
  obtain ⟨hb, hc, hp, hm⟩ := ok_built (a := a) hn
  obtain ⟨b0, c0, p0, m0⟩ := coeff_zero_built n a
  have hz := Mhat_zero hn (centre_sol n a (center_sol_ne hn)) b0 p0 m0
  have := congrArg (fun f => ev f x) hz
  have o1 := Ok.one (rho0 n a)
  have oX := Ok.X (rho0 n a)
  have hb1 := hb.sub o1
  have hP := hp.pow2.add hm.pow2
  have hQ := hp.pow2.sub hm.pow2
  rw [ev_add (oX.mul ((hb1.C_mul (n - 1)).sub hP)) (hc.mul hQ) hx, ev_mul oX ((hb1.C_mul (n - 1)).sub hP) hx,
    ev_X, ev_sub (hb1.C_mul (n - 1)) hP hx, ev_C_mul, ev_sub hb o1 hx, ev_one, ev_add hp.pow2 hm.pow2 hx,
    ev_pow2 hp hx, ev_pow2 hm hx, ev_mul hc hQ hx, ev_sub hp.pow2 hm.pow2 hx, ev_pow2 hp hx, ev_pow2 hm hx] at this
  have h0 : ev (0 : ℝ⟦X⟧) x = 0 := by simp [ev]
  rw [h0] at this
  unfold Mc
  field_simp
  linarith

theorem center_beta {n a : ℝ} (hn : 1 < n) {x : ℝ} (hx : |x| < rho0 n a) :
    (ev (cS n a) x - x) * ev (pS n a) x - (ev (cS n a) x + x) * ev (mS n a) x = 2 * a * x := by
  obtain ⟨hb, hc, hp, hm⟩ := ok_built (a := a) hn
  obtain ⟨b0, c0, p0, m0⟩ := coeff_zero_built n a
  obtain ⟨b1, c1, p1, m1⟩ := coeff_one_built n a
  have hz := Hhat_eq (centre_sol n a (center_sol_ne hn)) c0 p0 m0 p1 m1
  have := congrArg (fun f => ev f x) hz
  have oX := Ok.X (rho0 n a)
  rw [ev_sub ((hc.sub oX).mul hp) ((hc.add oX).mul hm) hx, ev_mul (hc.sub oX) hp hx, ev_mul (hc.add oX) hm hx,
    ev_sub hc oX hx, ev_add hc oX hx, ev_X, ev_C_mul, ev_X] at this
  linarith

theorem center_hasDerivAt {n a : ℝ} (hn : 1 < n) {x : ℝ} (hx : |x| < rho0 n a) :
    HasDerivAt (ev (bS n a)) (ev (d⁄dX (bS n a)) x) x ∧ HasDerivAt (ev (cS n a)) (ev (d⁄dX (cS n a)) x) x ∧
    HasDerivAt (ev (pS n a)) (ev (d⁄dX (pS n a)) x) x ∧ HasDerivAt (ev (mS n a)) (ev (d⁄dX (mS n a)) x) x := by
  obtain ⟨hb, hc, hp, hm⟩ := ok_built (a := a) hn
  exact ⟨hasDerivAt_ev hb hx, hasDerivAt_ev hc hx, hasDerivAt_ev hp hx, hasDerivAt_ev hm hx⟩


end

end DSS.EchoFreeCenter
