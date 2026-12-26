import DSS.MainEchoFree

/-!
#1329, the constants rule for `DSS/MainEchoFree.lean`: every constant in the TYPE of `DSS.MainEchoFree.theorem1` must come
from Lean or Mathlib (any module that is not a `DSS` module), or be defined in `DSS/MainEchoFree.lean`. The check collects the
constants of the type, and for each constant of `DSS/MainEchoFree.lean` (a definition, a structure, a projection, a
constructor) collects those of its type and value too, until nothing new appears. A constant declared in another `DSS`
module fails the check. From `lean/`, after `lake build DSS.MainEchoFree`:

    lake env lean review/ConstantsMain.lean     -- exit 0, prints the count of constants it visited

The file also plants three theorems that must fail the check, and fails (exit 1) if any of them passes:
a type that names a constant of another DSS file, one that names a constant of `DSS/MainEchoFreeLemmas.lean`, and one
that reaches such a constant only through the value of a local definition (so that following definitions is tested).
-/

open Lean Elab Command Meta

namespace ConstantsMain

/-- The module that declares `c`, `none` for a constant of the file being elaborated. -/
def moduleOf? (env : Environment) (c : Name) : Option Name :=
  (env.getModuleIdxFor? c).map fun i => env.header.moduleNames[i.toNat]!

/-- A constant of a `DSS` module other than `DSS.MainEchoFree`. -/
def isForeign (env : Environment) (c : Name) : Bool :=
  match moduleOf? env c with
  | none => false
  | some m => m.getRoot == `DSS && m != `DSS.MainEchoFree

/-- Whether the check follows the definition of `c`: it is declared in `DSS.MainEchoFree` or in the file being elaborated. -/
def isOurs (env : Environment) (c : Name) : Bool :=
  match moduleOf? env c with
  | none => true
  | some m => m == `DSS.MainEchoFree

def constantsOf (ci : ConstantInfo) : Array Name :=
  let fromExpr (e : Expr) := e.getUsedConstants
  let extra : Array Name := match ci with
    | .inductInfo v => v.ctors.toArray
    | _ => #[]
  fromExpr ci.type ++ (match ci.value? with | some v => fromExpr v | none => #[]) ++ extra

/-- All constants reached from `start`, following the definitions of the constants that are ours. -/
partial def reach (env : Environment) (start : Array Name) : NameSet × Array Name := Id.run do
  let mut seen : NameSet := {}
  let mut todo := start.toList
  let mut foreign : Array Name := #[]
  while true do
    match todo with
    | [] => break
    | c :: rest =>
      todo := rest
      if seen.contains c then continue
      seen := seen.insert c
      if isForeign env c then foreign := foreign.push c
      if isOurs env c then
        if let some ci := env.find? c then
          todo := (constantsOf ci).toList ++ todo
  return (seen, foreign)

/-- The constants of the type of `name`, followed through our definitions. -/
def check (name : Name) : CoreM (NameSet × Array Name) := do
  let env ← getEnv
  let some ci := env.find? name | throwError "unknown constant {name}"
  return reach env ci.type.getUsedConstants

elab "#constants_main " id:ident : command => do
  let name ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo id
  let (seen, foreign) ← liftCoreM <| check name
  if foreign.size > 0 then
    throwError "{name}: constants of other DSS files in its type: {foreign}"
  for c in [`DSS.MainEchoFree.EchoFree, `DSS.MainEchoFree.EinsteinScalar, `DSS.MainEchoFree.Dt, `deriv, `AnalyticAt] do
    unless seen.contains c do
      throwError "{name}: the walk did not reach {c}, it does not follow the definitions"
  logInfo m!"{name}: {seen.size} constants, all from Lean, Mathlib or DSS.MainEchoFree"

elab "#constants_must_fail " id:ident : command => do
  let name ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo id
  let (_, foreign) ← liftCoreM <| check name
  if foreign.size == 0 then
    throwError "{name} was meant to name a constant of another DSS file, and the check let it pass"
  logInfo m!"{name}: rejected as it must be, for {foreign}"

end ConstantsMain

#constants_main DSS.MainEchoFree.theorem1

-- planted: a constant of another DSS file in the type
theorem planted_other_file : DSS.EchoFreeCenter.ev 0 0 = DSS.EchoFreeCenter.ev 0 0 := rfl

-- planted: a constant of DSS/MainEchoFreeLemmas.lean in the type
theorem planted_lemmas_file : DSS.MainEchoFreeLemmas.reg 1 = DSS.MainEchoFreeLemmas.reg 1 := rfl

-- planted: reached only through the value of a definition of this file
noncomputable def plantedDef : ℝ := DSS.EchoFreeCenter.ev 0 0

theorem planted_through_def : plantedDef = plantedDef := rfl

#constants_must_fail planted_other_file
#constants_must_fail planted_lemmas_file
#constants_must_fail planted_through_def
