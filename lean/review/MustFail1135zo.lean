import DSS

/-!
#1135: 78 mutated statements under the proof scripts of the true ones in the rows of `DSS/Route3SupPlus.lean` (the rows
of route 3's hC covers for the group Plus, FORMAL.md row 21; the controls are not copied). This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail1135zo.lean      -- exit 1, with 78 errors

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zk.py`, which copies each true theorem and changes only
its statement. Each row's `decide +kernel` evaluates the row in full and finds it true.
-/

namespace DSS.Route3SupPlus

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup DSS.Route3SupG
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row0 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 0 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row1 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 1 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row2 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 2 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row3 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 3 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row4 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 4 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row5 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 5 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row6 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 6 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row7 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 7 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row8 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 8 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row9 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 9 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row10 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 10 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row11 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 11 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row12 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 12 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row13 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 13 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row14 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 14 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row15 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 15 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP2_row16 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 16 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row0 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 0 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row1 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 1 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row2 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 2 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row3 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 3 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row4 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 4 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row5 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 5 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row6 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 6 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row7 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 7 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row8 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 8 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row9 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 9 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row10 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 10 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row11 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 11 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row12 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 12 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row13 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 13 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row14 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 14 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row15 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 15 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row16 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 16 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row17 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 17 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row18 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 18 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row19 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 19 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row20 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 20 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row21 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 21 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row22 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 22 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row23 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 23 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row24 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 24 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row25 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 25 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row26 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 26 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row27 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 27 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row28 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 28 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row29 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 29 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row30 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 30 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row31 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 31 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row32 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 32 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row33 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 33 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row34 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 34 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row35 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 35 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row36 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 36 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row37 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 37 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row38 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 38 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row39 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 39 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row40 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 40 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row41 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 41 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row42 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 42 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row43 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 43 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row44 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 44 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row45 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 45 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row46 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 46 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row47 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 47 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row48 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 48 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row49 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 49 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row50 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 50 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row51 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 51 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row52 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 52 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row53 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 53 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row54 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 54 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row55 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 55 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row56 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 56 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row57 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 57 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row58 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 58 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row59 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 59 = false := by decide +kernel

/-- `false` in place of `true`: false, the row passes (check_d.py, part 3). -/
theorem wrong_famP1_row60 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 60 = false := by decide +kernel

end DSS.Route3SupPlus
