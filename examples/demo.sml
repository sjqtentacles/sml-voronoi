(* demo.sml - brute-force half-plane-intersection Voronoi diagrams for a
   triangle and a square of sites. Deterministic: identical output on every
   run and both compilers. *)

structure V = Voronoi

fun fmtR x =
  let val x = if Real.== (x, 0.0) then 0.0 else x
  in Real.fmt (StringCvt.FIX (SOME 3)) x end

fun fmtPt (x, y) = "(" ^ fmtR x ^ ", " ^ fmtR y ^ ")"

(* Shoelace-formula polygon area, for illustration. *)
fun area pts =
  let
    val n = length pts
    fun go (i, acc) =
      if i >= n then acc
      else
        let
          val (x1, y1) = List.nth (pts, i)
          val (x2, y2) = List.nth (pts, (i + 1) mod n)
        in go (i + 1, acc + (x1 * y2 - x2 * y1)) end
  in Real.abs (go (0, 0.0)) / 2.0 end

val () = print "Voronoi diagram of a triangle (3 sites):\n"
val tri = [(0.0, 0.0), (4.0, 0.0), (2.0, 4.0)]
val triCells = V.fromPoints tri
val () =
  List.app
    (fn { site, polygon } =>
       print ("  site " ^ Int.toString site ^ " " ^ fmtPt (List.nth (tri, site))
              ^ ": " ^ Int.toString (length polygon) ^ " vertices, area "
              ^ fmtR (area polygon) ^ "\n"))
    triCells

val () = print "\nVoronoi diagram of a square of sites (4 sites):\n"
val sq = [(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]
val sqCells = V.fromPoints sq
val () =
  List.app
    (fn { site, polygon } =>
       print ("  site " ^ Int.toString site ^ ": " ^ Int.toString (length polygon)
              ^ " vertices, area " ^ fmtR (area polygon) ^ "\n"))
    sqCells

val () = print "\nFirst triangle cell's polygon vertices:\n"
val firstCell = List.hd triCells
val () = List.app (fn p => print ("  " ^ fmtPt p ^ "\n")) (#polygon firstCell)

val () = print "\nSum of cell areas over the square case: "
val total = List.foldl (fn ({ polygon, ... }, acc) => acc + area polygon) 0.0 sqCells
val () = print (fmtR total ^ "\n")
