import DSS

/-!
The library's theorems, as Lean lists them, for the coverage rule of `review/ci_review.py`. This file must compile.
From `lean/`:

    lake env lean review/Theorems.lean

It prints one line `theorem <name> <module> <line>` for each theorem of a `DSS` module that has a source range and is
neither an internal detail nor a structure field, so the declarations that Lean generates (`mk.inj`, `eq_def`,
`sizeOf_spec`, ...) and the Prop fields of a structure are left out. A private theorem prints as `private`, since no
review file can name it.
-/

open Lean in
#eval show CoreM Unit from do
  let env ← getEnv
  let mut out : Array String := #[]
  for i in [0:env.header.moduleNames.size] do
    let m := env.header.moduleNames[i]!
    unless (`DSS).isPrefixOf m do continue
    for n in env.header.moduleData[i]!.constNames do
      let some (.thmInfo _) := env.find? n | continue
      let some r ← findDeclarationRanges? n | continue
      if env.isProjectionFn n then continue
      let kind := if isPrivateName n then "private" else if n.isInternalDetail then "" else "theorem"
      if kind != "" then
        out := out.push s!"{kind} {n.toString (escape := false)} {m} {r.range.pos.line}"
  IO.println (String.intercalate "\n" (out.qsort (· < ·)).toList)
