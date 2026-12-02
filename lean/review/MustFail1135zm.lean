import DSS

/-!
#1135: 42 mutated statements under the proof scripts of the true ones in the rows of `DSS/Route3SupMinus.lean` (the rows
of route 3's hC covers for the group Minus, FORMAL.md row 21; the controls are not copied). This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail1135zm.lean      -- exit 1, with 42 errors

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zk.py`, which copies each true theorem and changes only
its statement. Each row's `decide +kernel` evaluates the row in full and finds it true.
-/

namespace DSS.Route3SupMinus

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup DSS.Route3SupG
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row0 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 0 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row1 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 1 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row2 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 2 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row3 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 3 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row4 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 4 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row5 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 5 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row6 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 6 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row7 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 7 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row8 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 8 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row9 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 9 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row10 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 10 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row11 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 11 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row12 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 12 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row13 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 13 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row14 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 14 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row15 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 15 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row16 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 16 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row17 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 17 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row18 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 18 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row19 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 19 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row20 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 20 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row21 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 21 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row22 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 22 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row23 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 23 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row24 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 24 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row25 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 25 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row26 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 26 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row27 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 27 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM2_row28 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 28 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row0 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 0 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row1 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 1 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row2 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 2 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row3 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 3 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row4 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 4 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row5 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 5 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row6 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 6 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row7 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 7 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row8 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 8 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row9 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 9 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row10 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 10 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row11 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 11 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famM0_row12 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 12 = false := by decide +kernel

end DSS.Route3SupMinus
