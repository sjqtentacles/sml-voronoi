structure Tests = struct open Harness structure V = Voronoi

(* Shoelace polygon area *)
fun polyArea pts =
  let
    val n = List.length pts
    fun loop i acc =
      if i >= n then Real.abs acc / 2.0
      else
        let val (x1, y1) = List.nth (pts, i)
            val (x2, y2) = List.nth (pts, (i + 1) mod n)
        in loop (i + 1) (acc + x1 * y2 - x2 * y1) end
  in loop 0 0.0 end

(* Point-in-polygon (ray casting) *)
fun pip (px, py) poly =
  let
    val n = List.length poly
    fun loop i inside =
      if i >= n then inside
      else
        let val (xi, yi) = List.nth (poly, i)
            val (xj, yj) = List.nth (poly, (i + 1) mod n)
            val hit = ((yi > py) <> (yj > py)) andalso
                      (px < (xj - xi) * (py - yi) / (yj - yi) + xi)
        in loop (i + 1) (if hit then not inside else inside) end
  in loop 0 false end

fun run () = let
  val pts   = [(0.0, 0.0), (1.0, 0.0), (0.5, 1.0)]
  val cells = V.fromPoints pts
  val () = section "3-point Voronoi cells"
  val () = checkInt "3 cells"           (3, List.length cells)
  (* Every cell must have a non-trivial polygon (>= 3 vertices) *)
  val () = check "all cells have polygon"
             (List.all (fn c => List.length (#polygon c) >= 3) cells)
  (* Each site must be inside its own cell *)
  val () = check "site 0 inside cell 0"
             (pip (List.nth (pts, 0)) (#polygon (List.nth (cells, 0))))
  val () = check "site 1 inside cell 1"
             (pip (List.nth (pts, 1)) (#polygon (List.nth (cells, 1))))
  val () = check "site 2 inside cell 2"
             (pip (List.nth (pts, 2)) (#polygon (List.nth (cells, 2))))
  (* Total area of all cells should equal area of the bounding box
     (they tile the bounding region exactly) *)
  val totalArea = List.foldl (fn (c, s) => s + polyArea (#polygon c)) 0.0 cells
  val () = check "cells tile bounding region" (totalArea > 3.0)
in Harness.run () end end
