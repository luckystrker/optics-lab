import Optics

open Optics

private def fraction (s : String) : IO Rat := do
  let [n, d] := s.splitOn "/" | throw (IO.userError "expected n/d")
  let some i := n.toInt? | throw (IO.userError "invalid numerator")
  let some j := d.toNat? | throw (IO.userError "invalid denominator")
  if j == 0 then throw (IO.userError "zero denominator")
  return mkRat i j

private def fmt (x : Rat) : String := s!"{x.num}/{x.den}"

private def query (kind : String) (values : List Rat) : IO String := do
  match kind, values with
  | "ray", [e,h,x,z,radius] =>
    let valid := decide (mkRat 0 1 ≤ z ∧ z < h)
    if !valid then return "0"
    let p := project e h x z
    let ok := decide (-radius ≤ p ∧ p ≤ radius)
    return if ok then "1" else "0"
  | "rgb", [a,b,c,x,y,z] =>
    let t := mask (RGB.mk a b c) (RGB.mk x y z)
    return String.intercalate " " ([t, x-t*a, y-t*b, z-t*c,
        excess a x, excess b y, excess c z].map fmt)
  | "mirror", [x,y,z,i,j,k] =>
    let v := bounce (Vec.mk x y z) (Vec.mk i j k)
    return String.intercalate " " ([v.x,v.y,v.z].map fmt)
  | "snell", [a,b,s] =>
    let delta := discriminant a b s
    let zero := mkRat 0 1
    if delta < zero then return "-1 0/1 0/1"
    let sign := if delta == zero then "0" else "1"
    return s!"{sign} {fmt (transmittedSin a b s)} {fmt (delta / (b*b))}"
  | "plate", [n] =>
    let one := mkRat 1 1
    let t := plateTotal (powerT one n)
    return String.intercalate " " ([t,one-t].map fmt)
  | "eye", [e,s,d,u,f] =>
    return String.intercalate " " ([pixel e s d, displacement u d f, displacement u s f].map fmt)
  | _, _ => throw (IO.userError "unknown request or wrong arity")

def main : IO Unit := do
  let input ← IO.getStdin
  repeat
    let line ← input.getLine
    if line.isEmpty then break
    let k :: fields := line.trimAscii.toString.splitOn " " | throw (IO.userError "empty input")
    IO.println (← query k (← fields.mapM fraction))
