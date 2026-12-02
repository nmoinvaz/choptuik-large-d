import DSS

/-!
#1135: 54 mutated statements under the proof scripts of the true ones in the rows of `DSS/Route3SupZero.lean` (the rows
of route 3's hC covers for the group Zero, FORMAL.md row 21; the controls are not copied). This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail1135zn.lean      -- exit 1, with 54 errors

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zk.py`, which copies each true theorem and changes only
its statement. Each row's `decide +kernel` evaluates the row in full and finds it true.
-/

namespace DSS.Route3SupZero

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup DSS.Route3SupG
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row0 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 0 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row1 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 1 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row2 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 2 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row3 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 3 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row4 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 4 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row5 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 5 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row6 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 6 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row7 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 7 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row8 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 8 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row9 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 9 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row10 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 10 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row11 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 11 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row12 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 12 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row13 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 13 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row14 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 14 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row15 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 15 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row16 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 16 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row17 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 17 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row18 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 18 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row19 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 19 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row20 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 20 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row21 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 21 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row22 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 22 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row23 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 23 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row24 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 24 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row25 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 25 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row26 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 26 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row27 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 27 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row28 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 28 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row29 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 29 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row30 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 30 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row31 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 31 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ1_row32 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 32 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row0 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 0 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row1 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 1 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row2 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 2 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row3 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 3 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row4 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 4 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row5 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 5 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row6 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 6 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row7 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 7 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row8 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 8 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row9 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 9 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row10 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 10 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row11 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 11 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row12 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 12 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row13 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 13 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row14 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 14 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row15 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 15 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row16 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 16 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row17 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 17 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row18 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 18 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row19 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 19 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famZ0_row20 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 20 = false := by decide +kernel

end DSS.Route3SupZero
