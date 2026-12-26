import DSS.NKBoxNumbers

open Set DSS.NKStored DSS.NKCenterData DSS.NKBoxArith DSS.NKNumbers DSS.NKNodes DSS.NKCheb DSS.NKAlgebra DSS.NKBoxCover DSS.NKBoxAllow DSS.NKBindNums

/-!
#1329 (leansmooth, row 75): for theorems of `DSS/NKBoxNumbers.lean` a copy `wrong_<name>` whose conclusion is replaced by `¬ P`.
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leansmoothnum_4.lean     -- exit 1, with 2 errors

Made by `tools/gen_nk_box_numbers.py --review`.
-/

namespace DSS.NKBoxNumbers

theorem wrong_yDist34_le : ¬ (yDist34 ≤ yBudget34) := by decide +kernel
theorem wrong_recDist_le : ¬ (recDist ≤ box1.r - inf.r) := by decide +kernel

end DSS.NKBoxNumbers
