#!/usr/bin/env python3
"""Delta of the third echoing solution, and of the control that repeats the second, after each stage, from the saved states of #1326.

The columns, the stages and the two options are second_solution_csv.py's. second_control is the second solution solved again
by the same route as the third, third the solution at the zero Z1 of the M = 7 selection rule (third_solution_slopes.py).
At D 1291 harmonic 13 of third is not released: its first step would move Delta by about 1e-9.
Its harmonics 9 and 11 were released under --ddelta 1, so their last steps (dDelta -5.3e-13 and -5.2e-11) are not taken.
From D 896 down harmonic 13 is not released: its first step (3.97e-8 at D 896, 2.93e-6 at D 300) is above the walk's limit of
1e-8, and would move Delta by 1.5e-10 to 3.1e-9. At D 250 harmonic 3 is released too, from the guess, with no held solve. D 425.1 is the point between 519 and 360 that the walk added when D 360
did not release. At D 896
harmonic 11 was released in its own run at --tol 1e-44 (walk_own.sh).

    python3 third_solution_csv.py RAW/I1326-mm5/third --csv=data/third_solution.csv
    python3 third_solution_csv.py RAW/I1326-mm5/third --check=data/third_solution.csv [--mutate=low]

--check exits 1 when a row of the raw states differs from the table's; --mutate=low drops the lowest-order parts and must fail.
"""
import second_solution_csv as s

ALL = (3, 5, 7, 9, 11, 13)
s.SOURCES = [
    ("second_control", "1291", [("second_D1291", ALL)]),
    ("third", "1291", [("z1_D1291", ALL[:-1])]),
    ("third", "896", [("walk_z1/D896", ALL[:-2]), ("walk_z1/D896_h11tol", (11,))]),
    ("third", "747", [("walk_z1/D747", ALL[:-1])]),
    ("third", "519", [("walk_z1/D519", ALL[:-1])]),
    ("third", "425.1", [("walk_z1/D425.1", ALL[:-1])]),
    ("third", "360", [("walk_z1/D360", ALL[:-1])]),
    ("third", "300", [("walk_z1/D300", ALL[:-1])]),
    ("third", "250", [("walk_z1/D250", ALL[:-1])]),
]
s.__doc__ = __doc__

if __name__ == "__main__":
    s.main()
