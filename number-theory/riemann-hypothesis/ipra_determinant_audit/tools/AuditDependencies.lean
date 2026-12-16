import New.Reduction.MainInequality
import Lean

/-! Reference-only dependency extractor (proposed; not run in this environment).
Run under the reference project's toolchain, not in iPRA. The JSON-lines files
record constant references in types and available bodies. References to
unexposed values are marked, so completeness is relative to the environment. -/
open Lean Elab Command

private partial def collect (e : Expr) (acc : Std.HashSet Name) : Std.HashSet Name :=
  match e with
  | .const n _ => acc.insert n
  | .app f a => collect a (collect f acc)
  | .lam _ t b _ => collect b (collect t acc)
  | .forallE _ t b _ => collect b (collect t acc)
  | .letE _ t v b _ => collect b (collect v (collect t acc))
  | .mdata _ b => collect b acc
  | .proj n _ b => collect b (acc.insert n)
  | _ => acc

run_cmd do
  let env ← getEnv
  let mut seen : Std.HashSet Name := {}
  let mut todo : Array Name := #[`New.star_inequality]
  let mut cursor := 0
  let nodes ← IO.FS.Handle.mk "determinant_nodes.jsonl" IO.FS.Mode.write
  let edges ← IO.FS.Handle.mk "determinant_edges.jsonl" IO.FS.Mode.write
  while cursor < todo.size do
    let n := todo[cursor]!
    cursor := cursor + 1
    if !seen.contains n then
      seen := seen.insert n
      if let some ci := env.find? n then
        let typeDeps := collect ci.type {}
        let val := ci.value?
        let bodyDeps := match val with
          | some v => collect v {}
          | none => ({} : Std.HashSet Name)
        let obj := Json.mkObj [("name", Json.str n.toString),
          ("type_expr", Json.str (reprStr ci.type)),
          ("body_exposed", Json.bool val.isSome)]
        nodes.putStrLn obj.compress
        for dep in typeDeps.toArray do
          edges.putStrLn (Json.mkObj [("from", Json.str n.toString),
            ("to", Json.str dep.toString), ("kind", Json.str "type")]).compress
          if !seen.contains dep then todo := todo.push dep
        for dep in bodyDeps.toArray do
          edges.putStrLn (Json.mkObj [("from", Json.str n.toString),
            ("to", Json.str dep.toString), ("kind", Json.str "body")]).compress
          if !seen.contains dep then todo := todo.push dep
      else
        nodes.putStrLn (Json.mkObj [("name", Json.str n.toString),
          ("unresolved", Json.bool true)]).compress
  logInfo m!"Audited {seen.size} names (including types and exposed bodies)."

#print axioms New.star_inequality
