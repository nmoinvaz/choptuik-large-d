import DSS.NKMajorantFix
import DSS.NKMajorantGrow

/-!
Axioms of the theorems of `DSS/NKMajorantFix.lean`, `DSS/NKMajorantGrow.lean` (#1329, leancurv3, proof/FORMAL.md rows 123 to 130). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leancurv3.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leancurv3.py` from the sources.
-/

-- NKMajorantFix
set_option linter.unusedSectionVars false
namespace DSS.NKMajorantFix
open Finset DSS.NKMajorant
open scoped ENNReal
section Main
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
#print axioms re_summable
#print axioms norm_le_of_hasMaj
#print axioms fixed_point_majorant
end Main
end DSS.NKMajorantFix

-- NKMajorantGrow
set_option linter.unusedSectionVars false
namespace DSS.NKMajorantGrow
open DSS.NKMajorant PowerSeries
open scoped ENNReal NNReal
section Ev
variable {R : Type*} [CommSemiring R]
end Ev
#print axioms ev2_eq
#print axioms ev2_cs
#print axioms ev2_tV
#print axioms ev2_dV
#print axioms ev2_geom
#print axioms ev2_xm
#print axioms stepPoly_map
#print axioms w_inv_mul_lt
#print axioms growStep_eq
#print axioms grow_step_series
#print axioms grow_test_hyp
#print axioms grow_least_solution
end DSS.NKMajorantGrow

