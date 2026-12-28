import DSS.HookDefect

/-!
Review of #1129's H3 lemma: three false claims. This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1129.lean      -- exit 1, with three errors

(1) the product affine one order past 2N; (2) `defect_eq` without its vanishing hypothesis; (3) κ² affine.
-/

namespace DSS.HookDefect

theorem wrong_cauchy_hookedAffine {N M : ℕ} {a b : ℚ → ℕ → ℚ} (ha : HookedAffine N M a) (hb : HookedAffine N M b) :
    HookedAffine N (min M (2 * N + 1)) fun κ => cauchy (a κ) (b κ) := cauchy_hookedAffine ha hb

theorem wrong_defect_eq {f : ℚ → ℚ} (hf : Affine f) (κ : ℚ) : f κ = (1 - κ) * f 0 := by
  obtain ⟨p, q, h⟩ := hf
  rw [h κ, h 0]
  ring

theorem wrong_not_affine_sq : Affine fun κ : ℚ => κ ^ 2 := ⟨0, 0, fun κ => by ring⟩

end DSS.HookDefect
