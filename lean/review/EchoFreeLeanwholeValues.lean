import DSS.EchoFreeSMach

/-!
Values of the integer sequence b_j(n) = n^(j-1) a_j(n) of `DSS/EchoFreeSRec.lean`, decided by the kernel from the
executable run, and the same values printed by `python3 review/check_leanwhole.py --values` (exact Fractions, the
script's cubic form of the recursion). They must agree. From `lean/`:

    lake env lean review/EchoFreeLeanwholeValues.lean     -- exit 0
-/

open DSS.EchoFreeS

example : (run (5 : ℤ) 0).last = 1 := by decide +kernel
example : (run (5 : ℤ) 1).last = (-1) := by decide +kernel
example : (run (5 : ℤ) 2).last = (-7) := by decide +kernel
example : (run (5 : ℤ) 3).last = (-68) := by decide +kernel
example : (run (5 : ℤ) 4).last = (-868) := by decide +kernel
example : (run (5 : ℤ) 5).last = (-14136) := by decide +kernel
example : (run (5 : ℤ) 6).last = (-285744) := by decide +kernel
example : (run (5 : ℤ) 7).last = (-6966681) := by decide +kernel
example : (run (6 : ℤ) 0).last = 1 := by decide +kernel
example : (run (6 : ℤ) 1).last = (-2) := by decide +kernel
example : (run (6 : ℤ) 2).last = (-12) := by decide +kernel
example : (run (6 : ℤ) 3).last = (-84) := by decide +kernel
example : (run (6 : ℤ) 4).last = (-664) := by decide +kernel
example : (run (6 : ℤ) 5).last = (-6048) := by decide +kernel
example : (run (6 : ℤ) 6).last = (-67968) := by decide +kernel
example : (run (6 : ℤ) 7).last = (-1030416) := by decide +kernel
example : (run (7 : ℤ) 0).last = 1 := by decide +kernel
example : (run (7 : ℤ) 1).last = (-3) := by decide +kernel
example : (run (7 : ℤ) 2).last = (-15) := by decide +kernel
example : (run (7 : ℤ) 3).last = (-54) := by decide +kernel
example : (run (7 : ℤ) 4).last = 234 := by decide +kernel
example : (run (7 : ℤ) 5).last = 10170 := by decide +kernel
example : (run (7 : ℤ) 6).last = 207522 := by decide +kernel
example : (run (7 : ℤ) 7).last = 4046031 := by decide +kernel
