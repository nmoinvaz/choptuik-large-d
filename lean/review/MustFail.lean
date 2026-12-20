import DSS

/-!
Review of #1077 (notes/LEAN_REVIEW_1077.md): seven false verdicts. This file must NOT compile. From `lean/`:

    lake env lean review/MustFail.lean      -- exit 1, with seven errors "Tactic `decide` failed"

It shows that a verdict stated in `review/Mutations.lean` or in an instance file can fail.
-/

namespace DSS.Krawczyk.Review

theorem wrong1 : Data.check { M1capd with Y := fun i j => M1capd.Y j i } = true := by decide +kernel
theorem wrong2 : BoxData.check { M3cert with YJ := fun i j => M3cert.YJ j i } = true := by decide +kernel
theorem wrong3 : M5cert.check = false := by decide +kernel
-- the excited M = 3 zeros (#1081): each instance's verdict and its Wide control's, reversed
theorem wrong4 : M3exc1.check = false := by decide +kernel
theorem wrong5 : M3exc2.check = false := by decide +kernel
theorem wrong6 : M3exc1Wide.check = true := by decide +kernel
theorem wrong7 : M3exc2Wide.check = true := by decide +kernel

end DSS.Krawczyk.Review
