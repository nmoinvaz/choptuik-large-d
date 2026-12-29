import DSS.ModeShiftReact

/-!
# The momentum constraint propagates (#1329, piece 6)

For the data `ds`, `D`, `φ`, `e`, `e₁`, `h`, `s`, `E` with the relations of `Bg` except `mom` (the wave and metric
equations, the commutator, `ds s = 1`, `D s = 0`, constants `e`, `e₁`, `h`, `2 h = 1`, `(1 − e) e₁ = e`), the
momentum defect `M = D E − κ ζ (1 − e + 2 e s E)` (κ = D φ, ζ = ∂_s φ) obeys

  e₁ · 2 e · s ∂_s M = e₁ · (−(1 + e) + 2 e (e s² ζ² − 3 s E + h s κ²)) · M.

The proof is a linear combination of the metric equation, its `D`, the wave equation, the commutator on `φ` and the
two constant relations (the certificate comes from a Groebner reduction, `bg/cert2.py`).
-/

namespace DSS.ModeShiftReact

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open Derivation

variable {R A : Type*} [CommRing R] [CommRing A] [Algebra R A]

theorem theta_mom (ds D : Derivation R A A) (φ e e1 h s E : A)
    (ds_e : ds e = 0) (D_e : D e = 0) (ds_e1 : ds e1 = 0) (D_e1 : D e1 = 0) (ds_h : ds h = 0) (D_h : D h = 0)
    (ds_s : ds s = 1) (D_s : D s = 0) (two : 2 * h = 1) (e1_def : (1 - e) * e1 = e)
    (comm : ∀ x, ds (D x) = D (ds x) - E * D x)
    (wave : D (D φ) = (1 + e) * ds φ + 2 * e * s * ds (ds φ) + 2 * e * s * E * ds φ)
    (metric : E + 2 * e1 * (E + s * ds E) =
      h * (D φ ^ 2 + 2 * e * s * ds φ ^ 2) + 2 * e1 * s * E * (h * (D φ ^ 2 + 2 * e * s * ds φ ^ 2) - E)) :
    e1 * (2 * e) * (s * ds (D E - D φ * ds φ * (1 - e + 2 * e * s * E))) =
      e1 * (-(1 + e) + 2 * e * (e * s ^ 2 * ds φ ^ 2 - 3 * s * E + h * s * D φ ^ 2)) *
        (D E - D φ * ds φ * (1 - e + 2 * e * s * E)) := by
  have mD := congrArg D metric
  simp only [map_add, map_sub, Derivation.leibniz, smul_eq_mul, D_e, D_e1, D_h, D_s, pow_two, map_mul,
    D_ofNat, mul_zero, zero_add, add_zero, Derivation.map_one_eq_zero] at mD
  have cE := comm E
  have cφ := comm φ
  simp only [map_add, map_sub, Derivation.leibniz, smul_eq_mul, ds_e, ds_s, ds_e1, ds_h, D_ofNat, pow_two,
    Derivation.map_one_eq_zero, map_mul, mul_zero, zero_add, add_zero, cE]
  linear_combination (-2*e^2*(D φ)*s*(ds φ)) * metric + (e) * mD + (4*E*e*e1*h*(D φ)*s + 2*e*h*(D φ)) * wave - (8*E*e^2*e1*h*s^2*(ds φ) + 4*e^2*h*s*(ds φ)) * cφ + (-16*E^2*e*h*(D φ)*s^2*(ds φ) + 8*E^2*e*(D φ)*s^2*(ds φ) - 16*E^2*h*(D φ)*s^2*(ds φ) + 8*E^2*(D φ)*s^2*(ds φ) - 8*E*(s * ds (ds φ))*e*h*(D φ)*s + 4*E*(s * ds (ds φ))*e*(D φ)*s - 8*E*(s * ds (ds φ))*h*(D φ)*s + 4*E*(s * ds (ds φ))*(D φ)*s - 8*E*(ds (D φ))*e*h*s^2*(ds φ) + 4*E*(ds (D φ))*e*s^2*(ds φ) - 8*E*(ds (D φ))*h*s^2*(ds φ) + 4*E*(ds (D φ))*s^2*(ds φ) + 8*E*e^2*h*(D φ)*s^3*(ds φ)^3 - 4*E*e^2*(D φ)*s^3*(ds φ)^3 + 8*E*e*h*(D φ)*s^3*(ds φ)^3 - 4*E*e*h*(D φ)*s*(ds φ) - 4*E*e*(D φ)*s^3*(ds φ)^3 - 4*E*e*(D φ)*s*(ds φ) + 8*E*h*(D φ)*s^3*(ds φ)^3 - 8*E*h*(D φ)*s*(ds φ) - 4*E*(D φ)*s^3*(ds φ)^3 + 4*E*(D φ)*s*(ds φ) - 4*(D E)*e*h*s^2*(ds φ)^2 + 2*(D E)*e*s^2*(ds φ)^2 - 4*(D E)*h*s^2*(ds φ)^2 + 2*(D E)*s^2*(ds φ)^2 + (D E) - 2*(s * ds (ds φ))*e*(D φ) - 2*(ds (D φ))*e*s*(ds φ) + 2*e^2*(D φ)*s^2*(ds φ)^3 + 2*e*h*(D φ)^3*s*(ds φ) - e*(D φ)*(ds φ) - (D φ)*(ds φ)) * e1_def + (-8*E^2*e^2*(D φ)*s^2*(ds φ) - 8*E^2*e*(D φ)*s^2*(ds φ) + 8*E^2*e1*(D φ)*s^2*(ds φ) - 4*E*(s * ds (ds φ))*e^2*(D φ)*s - 4*E*(s * ds (ds φ))*e*(D φ)*s + 4*E*(s * ds (ds φ))*e1*(D φ)*s - 4*E*(ds (D φ))*e^2*s^2*(ds φ) - 4*E*(ds (D φ))*e*s^2*(ds φ) + 4*E*(ds (D φ))*e1*s^2*(ds φ) + 4*E*e^3*(D φ)*s^3*(ds φ)^3 + 4*E*e^2*(D φ)*s^3*(ds φ)^3 + 2*E*e^2*(D φ)*s*(ds φ) + 4*E*e*(D φ)*s^3*(ds φ)^3 - 4*E*e*(D φ)*s*(ds φ) - 4*E*e1*(D φ)*s^3*(ds φ)^3 + 4*E*e1*(D φ)*s*(ds φ) - 2*(D E)*e^2*s^2*(ds φ)^2 - 2*(D E)*e*s^2*(ds φ)^2 + 2*(D E)*e1*s^2*(ds φ)^2 + 2*(s * ds (ds φ))*e^2*(D φ) + 2*(ds (D φ))*e^2*s*(ds φ) - 2*e^3*(D φ)*s^2*(ds φ)^3 + e^2*(D φ)*(ds φ) + e*(D φ)*(ds φ)) * two

end

end DSS.ModeShiftReact
