#!/usr/bin/env python3
"""#1329: writes lean/review/MustFail_leannk.lean from the sources of the library: for each new theorem, a copy under
the name `wrong_<name>` with one change to its statement (listed below) and the proof script of the true theorem. Each
copy must fail at once. A replacement that does not match the source is an error here, so the file cannot drift.

    python3 review/make_mustfail_leannk.py            write review/MustFail_leannk.lean
    python3 review/make_mustfail_leannk.py --check    exit 1 if the file differs from what the sources give
"""
import re
import sys
from pathlib import Path

LEAN = Path(__file__).resolve().parents[1]
OUT = LEAN / "review" / "MustFail_leannk.lean"
SRC = {f: (LEAN / "DSS" / f"{f}.lean").read_text() for f in ["NKCert", "NKBox", "NKNumbers", "NKCertificate", "NKWeighted"]}

V0 = "variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]"
VF = "variable {F : E → E} {F' : E → E →L[𝕜] E} {X : E →L[𝕜] E} {x₀ : E} {R Z C r : ℝ}"
VC = "variable [CompleteSpace E]"
VAL = "variable {α : Type*} [TopologicalSpace α]"
VBOX = ("variable {F : α → E → E} {P : Set α} {x₀ : α → E} {X : α → E →L[𝕜] E} {F' : α → E → E →L[𝕜] E} "
        "{R Z C r : ℝ}")
VGLUE = ("variable {F : α → E → E} {P₁ P₂ : Set α} {x₁ x₂ : α → E} {X₁ X₂ : α → E →L[𝕜] E}\n"
         "  {F₁ F₂ : α → E → E →L[𝕜] E} {R₁ Z₁ C₁ r₁ R₂ Z₂ C₂ r₂ : ℝ}")
OPEN = "open Metric Set Filter Topology"

# group: (file, namespace, opens, variable lines, [(theorem as written in the source, [(old, new), ...]), ...])
GROUPS = [
    ("NKCert", "DSS.NKCert", OPEN, [V0], [
        ("injective_of_surjective", [("(hX : IdPlusFinRank X)", "(hX : True)")]),
        ("surjective_of_norm_lt", [("‖ContinuousLinearMap.id 𝕜 E - X ∘L A‖ < 1", "‖ContinuousLinearMap.id 𝕜 E - X ∘L A‖ < 2")]),
        ("injective_of_close", [("X ∘L A‖ < 1)", "X ∘L A‖ < 2)")]),
    ]),
    ("NKCert", "DSS.NKCert", OPEN, [V0, VF], [
        ("Encl.Z_nonneg", [("0 ≤ Z :=", "0 < Z :=")]),
        ("Encl.R_nonneg", [("0 ≤ R :=", "0 < R :=")]),
        ("Encl.hasFDerivWithinAt_newton", [("(ContinuousLinearMap.id 𝕜 E - X ∘L F' x) (closedBall x₀ r) x :=",
                                            "(ContinuousLinearMap.id 𝕜 E + X ∘L F' x) (closedBall x₀ r) x :=")]),
        ("Encl.norm_newton'", [("≤ Z + C * ‖x - x₀‖ := by", "≤ Z + C * ‖x - x₀‖ / 2 := by")]),
        ("Encl.lipschitz", [("≤ (Z + C * r) * ‖y - x‖ := by", "≤ Z * ‖y - x‖ := by")]),
        ("Encl.newton_self", [("C * ‖x - x₀‖ ^ 2 / 2 := by", "C * ‖x - x₀‖ ^ 2 / 4 := by")]),
        ("Encl.maps", [("newton X F x ∈ closedBall x₀ r := by", "newton X F x ∈ closedBall x₀ (r / 2) := by")]),
        ("Encl.fixed_unique", [("    x = y := by", "    x = x₀ := by")]),
        ("curv_of_second", [("(hC0 : 0 ≤ C)", "(hC0 : True)")]),
    ]),
    ("NKCert", "DSS.NKCert", OPEN, [V0, VF, VC], [
        ("Encl.exists_fixed", [("∃ x ∈ closedBall x₀ r, newton X F x = x := by", "∃ x ∈ closedBall x₀ r, newton X F x = x₀ := by")]),
        ("Encl.injective", [("Function.Injective X := by", "Function.Injective (X - ContinuousLinearMap.id 𝕜 E) := by")]),
        ("Encl.fixed_iff_zero", [("newton X F x = x ↔ F x = 0 := by", "newton X F x = x ↔ F x = x := by")]),
        ("lemma2", [("(h₂ : Z + C * r < 1) :\n    ∃! x, x ∈ closedBall x₀ r ∧ F x = 0 := by", "(h₂ : Z + C * r < 2) :\n    ∃! x, x ∈ closedBall x₀ r ∧ F x = 0 := by"),
                    ]),
        ("lemma2_real", [("(hσ : ∀ x, ‖σ x‖ = ‖x‖)", "(hσ : ∀ x, ‖σ x‖ = 2 * ‖x‖)")]),
        ("lemma2_second", [("(h₂ : Z + C * r < 1) :\n    ∃! x, x ∈ closedBall x₀ r ∧ F x = 0 :=\n  lemma2 hX hr hC hF hR hZ (curv_of_second", "(h₂ : Z + C * r < 2) :\n    ∃! x, x ∈ closedBall x₀ r ∧ F x = 0 :=\n  lemma2 hX hr hC hF hR hZ (curv_of_second")]),
    ]),
    ("NKBox", "DSS.NKBox", OPEN + "\nopen DSS.NKCert", [V0, VF], [
        ("margin_pos", [("0 < 1 - Z - C * r / 2 := by", "0 < 1 - Z - 2 * C * r := by")]),
        ("R_lt", [("R < (1 - Z - C * r / 2) * r := by", "R < (1 - Z - C * r) * r := by")]),
        ("UniqueZero.eq", [("    z' = z := hz.2.2", "    z' = x₀ := hz.2.2")]),
        ("UniqueZero.fixed_of_sym", [("(hσx : σ x₀ = x₀)", "(hσx : σ x₀ = 0)")]),
    ]),
    ("NKBox", "DSS.NKCert", OPEN + "\nopen DSS.NKBox", [V0, VF], [
        ("_root_.DSS.NKCert.Encl.zero_norm_le", [("(1 - Z - C * r / 2) ≤ R := by", "(1 - Z - C * r / 2) ≤ R / 2 := by")]),
    ]),
    ("NKBox", "DSS.NKCert", OPEN + "\nopen DSS.NKBox", [V0, VF, VC], [
        ("_root_.DSS.NKCert.Encl.dist_le", [("(1 - (Z + C * r)) * ‖z' - z‖", "(1 - (Z + C * r) / 2) * ‖z' - z‖")]),
        ("_root_.DSS.NKCert.Encl.existsUnique", [("∃ z, UniqueZero F x₀ r z := by", "∃ z, UniqueZero F x₀ (r / 2) z := by")]),
    ]),
    ("NKBox", "DSS.NKBox", OPEN + "\nopen DSS.NKCert", [V0, VC, VAL, VBOX], [
        ("box_existsUnique", [("∀ e ∈ P, ∃! x, x ∈ closedBall (x₀ e) r ∧ F e x = 0 := fun e he => by",
                               "∀ e, ∃! x, x ∈ closedBall (x₀ e) r ∧ F e x = 0 := fun e he => by")]),
        ("box_branch", [("(hx₀ : ContinuousOn x₀ P) (hX : ContinuousOn X P) (hF", "(hx₀ : True) (hX : ContinuousOn X P) (hF")]),
        ("box_branch_of_jointly_continuous", [("(hJ : ContinuousOn (fun p : α × E => F p.1 p.2) (P ×ˢ univ))", "(hJ : True)")]),
        ("box_branch_connected", [("(hP : IsPreconnected P)", "(hP : True)")]),
        ("IsBranch.fixed_of_sym", [("(hσ : ∀ x, ‖σ x‖ = ‖x‖)", "(hσ : ∀ x, ‖σ x‖ = 2 * ‖x‖)")]),
    ]),
    ("NKBox", "DSS.NKBox", OPEN + "\nopen DSS.NKCert", [V0, VAL], [
        ("paste", [("(hP₁ : IsClosed P₁)", "(hP₁ : True)")]),
        ("paste_Icc", [("(hb : z₁ b = z₂ b)", "(hb : True)")]),
        ("subset_of_dist", [("(h : dist x₁ x₂ + r₁ ≤ r₂)", "(h : dist x₁ x₂ ≤ r₂)")]),
        ("UniqueZero.eq_of_subset", [("(hsub : closedBall x₁ r₁ ⊆ closedBall x₂ r₂) :\n    z₁ = z₂ :=", "(hsub : closedBall x₂ r₂ ⊆ closedBall x₁ r₁) :\n    z₁ = z₂ :=")]),
        ("UniqueZero.eq_of_subset_or", [("z₁ = z₂ :=\n  hsub.elim", "z₁ = x₁ :=\n  hsub.elim")]),
    ]),
    ("NKBox", "DSS.NKBox", OPEN + "\nopen DSS.NKCert", [V0, VAL, VGLUE], [
        ("box_glue", [("(hjoin : ∀ e ∈ P₁ ∩ P₂, closedBall (x₁ e) r₁ ⊆ closedBall (x₂ e) r₂ ∨\n      closedBall (x₂ e) r₂ ⊆ closedBall (x₁ e) r₁)", "(hjoin : True)")]),
    ]),
    ("NKNumbers", "DSS.NKNumbers", "open DSS.NKCert", [], [
        ("Nums.check_iff", [("n.check ↔ Closes (n.R : ℝ) n.Z n.C n.r :=", "n.check ↔ Closes (n.R : ℝ) n.Z n.C (n.r + 1) :=")]),
    ]),
    ("NKCertificate", "DSS.NKCertificate", "open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored", [V0, VC], [
        ("joined_nested", [("(hd : dist x₁ x₂ ≤ δ)", "(hd : dist x₁ x₂ ≤ δ + 1)")]),
        ("certificate", [("(j₁₂ : dist (d₁.x₀ (1 / 2000)) (d₂.x₀ (1 / 2000)) ≤ delta12)", "(j₁₂ : dist (d₁.x₀ (1 / 2000)) (d₂.x₀ (1 / 2000)) ≤ 1)")]),
        ("certificate_inf", [("closedBall x₀ (inf.r : ℝ) ∧ F x = 0 := by", "closedBall x₀ (2 * (inf.r : ℝ)) ∧ F x = 0 := by")]),
    ]),
]

IMPORTS = ("import DSS.NKCert\nimport DSS.NKBox\nimport DSS.NKNumbers\nimport DSS.NKStored\n"
           "import DSS.NKCertificate\nimport DSS.NKWeighted\n")

VCOL = "variable {ι : Type*} [DecidableEq ι]"
WGROUPS = [
    ("NKWeighted", "DSS.NKWeighted", "open Complex", [], [
        ("norm_den_ge", [("|a| ≤ ‖(a : ℂ) + b * I‖", "|a| + 1 ≤ ‖(a : ℂ) + b * I‖")]),
        ("A_coeff_le", [("I)‖ ≤ 1 := by", "I)‖ ≤ 1 / 2 := by")]),
        ("B_coeff_le", [("I)‖ ≤ 1 := by", "I)‖ ≤ 1 / 2 := by")]),
        ("Aop_norm_le", [("wnorm ρ (Aop ω f) ≤ wnorm ρ f := by", "wnorm ρ (Aop ω f) ≤ wnorm ρ f / 2 := by")]),
        ("Bop_norm_le", [("wnorm ρ (Bop ω f) ≤ wnorm ρ f / ρ := by", "wnorm ρ (Bop ω f) ≤ wnorm ρ f / (2 * ρ) := by")]),
    ]),
    ("NKWeighted", "DSS.NKWeighted", "open Complex", [VCOL], [
        ("norm_column_le", [("‖column T k‖ ≤ ‖T‖ := by", "‖column T k‖ ≤ ‖T‖ / 2 := by")]),
        ("opNorm_le_iff_columns", [("{M : ℝ} (hM : 0 ≤ M)", "{M : ℝ} (hM : True)")]),
        ("opNorm_eq_sup_columns", [("‖T‖ = ⨆ k, ‖column T k‖ := by", "‖T‖ = ⨆ k, 2 * ‖column T k‖ := by")]),
    ]),
]
GROUPS += WGROUPS

STORED = """namespace DSS.NKStored

open DSS.NKNumbers

theorem wrong_inf_check : ({ inf with Z := 1 } : Nums).check := by decide +kernel
theorem wrong_box1_check : ({ box1 with C := 10 ^ 12 } : Nums).check := by decide +kernel
theorem wrong_box2_check : ({ box2 with R := 1 } : Nums).check := by decide +kernel
theorem wrong_box3_check : ({ box3 with r := 1 } : Nums).check := by decide +kernel
theorem wrong_box4_check : ({ box4 with Z := 9965 / 10000 } : Nums).check := by decide +kernel
theorem wrong_delta12_joined : Joined box1.r box2.r (1 / 10 ^ 10) := by decide +kernel
theorem wrong_delta23_joined : Joined box2.r box3.r (1 / 10 ^ 10) := by decide +kernel
theorem wrong_delta34_joined : Joined box3.r box4.r (1 / 10 ^ 10) := by decide +kernel
"""
CONTROLS = ["box1_center", "box1_inverse0", "box2_center", "box2_inverse0", "box3_center", "box3_inverse0",
            "box4_center", "box4_inverse0", "box4_Z_edge", "box4_R_big", "box4_r_big", "inf_Z_big"]


def decl(file, name):
    lines = SRC[file].split("\n")
    pat = re.compile(r"^theorem " + re.escape(name) + r"(?=[\s(\[{:])")
    i = next(k for k, l in enumerate(lines) if pat.match(l))
    j = i + 1
    while j < len(lines) and (lines[j] == "" or lines[j][0] == " "):
        j += 1
    return "\n".join(lines[i:j]).rstrip() + "\n"


def wrong_name(name):
    name = name.replace("_root_.DSS.NKCert.", "")
    parts = name.rsplit(".", 1)
    return (parts[0] + "." if len(parts) == 2 else "") + "wrong_" + parts[-1]


def build():
    out = [IMPORTS]
    count = 0
    for file, ns, opens, vars_, thms in GROUPS:
        out.append(f"namespace {ns}\n\n{opens}\n\nnoncomputable section\n")
        out.extend(v + "\n" for v in vars_)
        for name, muts in thms:
            t = decl(file, name)
            for old, new in muts:
                assert t.count(old) == 1, f"{name}: {old!r} matches {t.count(old)} times"
                t = t.replace(old, new)
            t = re.sub(r"^theorem " + re.escape(name), "theorem " + wrong_name(name), t, count=1)
            out.append(t)
            count += 1
        out.append(f"end\n\nend {ns}\n")
    out.append(STORED)
    for c in CONTROLS:
        out.append(f"theorem wrong_control_{c}_not : control_{c}.check := by decide +kernel")
    out.append("\nend DSS.NKStored\n")
    return count + 8 + len(CONTROLS), "\n".join(out)


ERRORS = 82

HEADER = """/-!
#1329: {n} mutated statements under the proof scripts of the true ones in `DSS/NKCert.lean`, `NKBox.lean`,
`NKNumbers.lean`, `NKStored.lean`, `NKCertificate.lean` and `NKWeighted.lean` (proof/FORMAL.md rows 52 to 54). This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leannk.lean     -- exit 1, with {errors} errors

It shows that those proof scripts do not close a false goal. Each `wrong_x` is `x` with one change to its statement (a
hypothesis dropped or weakened, a constant or an inequality changed, a conclusion strengthened), made by
`review/make_mustfail_leannk.py` from the sources; the stored numbers and joins are broken by a larger Z, R, C or r or a
larger distance, and each control of `NKStored.lean` is asserted true instead of false.
-/
"""


def main():
    n, body = build()
    errs = ERRORS
    text = body.replace(IMPORTS, IMPORTS + "\n" + HEADER.format(n=n, errors=errs), 1)
    if "--check" in sys.argv:
        ok = OUT.exists() and OUT.read_text() == text
        print("ok" if ok else "FAIL: MustFail_leannk.lean differs from what the sources give")
        sys.exit(0 if ok else 1)
    OUT.write_text(text)
    print(f"wrote {OUT.relative_to(LEAN.parent)}: {n} theorems")


if __name__ == "__main__":
    main()
