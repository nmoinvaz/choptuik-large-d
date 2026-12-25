import DSS.NKCert

/-!
# The numbers of a certificate: rational R, Z, C, r and a decidable check (proof/FORMAL.md row 54; #1329)

`Nums` holds the four rationals of a certificate. `Nums.check` is the two inequalities of Lemma 2 (with `0 < r` and
`0 ≤ C`) over `ℚ`, decidable, so `decide +kernel` settles it. `Nums.check_iff` says that it is the same as
`NKCert.Closes` of the real numbers, so a control that `check` decides false is a statement that Lemma 2's inequalities
fail for those numbers.

`NKStored.lean` (made by `lean/tools/gen_nk_numbers.py`) has one `Nums` for D = ∞ and one for each stored box, rounded
outward from the JSON files: R, Z and C up by one unit of their last printed digit, r down by one.
-/

namespace DSS.NKNumbers

open DSS.NKCert

/-- The four numbers of a certificate. -/
structure Nums where
  R : ℚ
  Z : ℚ
  C : ℚ
  r : ℚ

/-- The inequalities of Lemma 2 over `ℚ`. -/
def Nums.check (n : Nums) : Prop :=
  0 < n.r ∧ 0 ≤ n.C ∧ n.R + (n.Z - 1) * n.r + n.C * n.r ^ 2 / 2 < 0 ∧ n.Z + n.C * n.r < 1

instance (n : Nums) : Decidable n.check := by unfold Nums.check; infer_instance

/-- The same check on the real numbers is `Closes`. -/
theorem Nums.check_iff (n : Nums) : n.check ↔ Closes (n.R : ℝ) n.Z n.C n.r := by
  unfold Nums.check Closes
  constructor
  · rintro ⟨h1, h2, h3, h4⟩
    exact ⟨by exact_mod_cast h1, by exact_mod_cast h2, by exact_mod_cast h3, by exact_mod_cast h4⟩
  · rintro ⟨h1, h2, h3, h4⟩
    exact ⟨by exact_mod_cast h1, by exact_mod_cast h2, by exact_mod_cast h3, by exact_mod_cast h4⟩

/-- Two boxes that share the end `e*`, with the stored distance `δ` of their centers there (in the norm of §2) and
radii `r₁, r₂`, are *joined* when one ball lies in the other: `δ + r₁ ≤ r₂` or `δ + r₂ ≤ r₁`. -/
def Joined (r₁ r₂ δ : ℚ) : Prop := 0 ≤ δ ∧ (δ + r₁ ≤ r₂ ∨ δ + r₂ ≤ r₁)

instance (r₁ r₂ δ : ℚ) : Decidable (Joined r₁ r₂ δ) := by unfold Joined; infer_instance

end DSS.NKNumbers
