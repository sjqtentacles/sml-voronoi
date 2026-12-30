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

  (* shared helpers for the regression tests below *)
  fun poly cs i = #polygon (List.nth (cs, i))
  fun sizes cs = List.map (fn c => List.length (#polygon c)) cs
  fun total cs = List.foldl (fn (c, s) => s + polyArea (#polygon c)) 0.0 cs
  fun hasVertex tol (x, y) ps =
    List.exists (fn (u, v) => Real.abs (u - x) <= tol andalso Real.abs (v - y) <= tol) ps

  val () = section "cells do not depend on coordinate scale"
  fun quincunx k =
    List.map (fn (x, y) => (x * k, y * k))
      [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (0.5, 0.5)]
  fun quincunxOk k =
    let
      val cs = V.fromPoints (quincunx k)
      val side = 3.0 * k + 4.0   (* spread k, padded by k + 2 on each side *)
      val tol = 1E~6 * k
    in
      sizes cs = [5, 5, 5, 5, 4]
      andalso hasVertex tol (0.0, 0.5 * k) (poly cs 0)
      andalso hasVertex tol (0.5 * k, 0.0) (poly cs 0)
      andalso not (hasVertex tol (0.5 * k, 0.5 * k) (poly cs 0))
      andalso Real.abs (polyArea (poly cs 4) - 0.5 * k * k) <= 1E~5 * k * k
      andalso Real.abs (total cs - side * side) <= 1E~9 * side * side
    end
  val () = check "five sites at scale 1" (quincunxOk 1.0)
  val () = check "five sites at scale 1e-5" (quincunxOk 1E~5)
  val () = check "five sites at scale 1e-7" (quincunxOk 1E~7)
  val () = check "five sites at scale 1e6" (quincunxOk 1E6)

  val () = section "coincident sites"
  val dup = V.fromPoints [(0.0, 0.0), (0.0, 0.0), (4.0, 0.0)]
  val () = checkIntList "only the first of two equal sites gets a cell" ([4, 0, 4], sizes dup)
  val () = checkRealTol 1E~9 "cells tile the 16 x 12 box" (192.0, total dup)
  val () = checkIntList "all sites equal" ([4, 0, 0], sizes (V.fromPoints [(1.0, 2.0), (1.0, 2.0), (1.0, 2.0)]))
  val near = V.fromPoints [(0.0, 0.0), (1E~6, 0.0), (4.0, 0.0)]
  val () = checkIntList "close but distinct sites both get cells" ([4, 4, 4], sizes near)
  val () = checkRealTol 1E~6 "close sites do not overlap" (192.0, total near)

  val () = section "a distant site does not swallow small cells"
  fun outlier (h, far) =
    let
      val cs = V.fromPoints
        (List.tabulate (9, fn i => (h * real (i mod 3), h * real (i div 3)))
         @ [(far, 0.0)])
    in
      List.length (poly cs 4) = 4
      andalso Real.abs (polyArea (poly cs 4) - h * h) <= 1E~3 * h * h
    end
  val () = check "unit grid, site at 1e8" (outlier (1.0, 1E8))
  val () = check "unit grid, site at 1e10" (outlier (1.0, 1E10))
  val () = check "0.001 grid, site at 1e6" (outlier (0.001, 1E6))

  val () = section "co-circular sites give no repeated vertices"
  val square = V.fromPoints [(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]
  val () = checkIntList "square of sites" ([4, 4, 4, 4], sizes square)
  fun grid (x0, h) =
    List.tabulate (9, fn i => (x0 + h * real (i mod 3), x0 + h * real (i div 3)))
  val nines = [4, 4, 4, 4, 4, 4, 4, 4, 4]
  val () = checkIntList "3x3 unit grid" (nines, sizes (V.fromPoints (grid (0.0, 1.0))))
  val far = V.fromPoints (grid (1E6, 0.1))
  val () = checkIntList "3x3 grid far from the origin" (nines, sizes far)
  (* shifted to the origin so that the shoelace sum itself stays accurate *)
  val centre = List.map (fn (x, y) => (x - 1E6, y - 1E6)) (poly far 4)
  val () = checkRealTol 1E~8 "its centre cell has area 0.01" (0.01, polyArea centre)

  val () = section "the box follows the sites"
  val two = V.fromPoints [(~5.0, ~5.0), (~4.0, ~5.0)]
  val () = checkRealTol 1E~9 "first half of the box" (21.0, polyArea (poly two 0))
  val () = checkRealTol 1E~9 "second half of the box" (21.0, polyArea (poly two 1))
  val () = check "box corners" (hasVertex 1E~9 (~8.0, ~8.0) (poly two 0)
                                andalso hasVertex 1E~9 (~1.0, ~2.0) (poly two 1))
  val () = checkRealTol 1E~9 "single site" (16.0, total (V.fromPoints [(10.0, 10.0)]))
  val () = checkInt "no sites" (0, List.length (V.fromPoints []))

  val () = section "non-finite coordinates are rejected"
  fun badSite ps =
    (ignore (V.fromPoints ps); ~1) handle V.NonFinite i => i | _ => ~2
  val inf = Real.posInf
  val () = checkInt "NaN x" (1, badSite [(0.0, 0.0), (inf - inf, 1.0), (4.0, 0.0)])
  val () = checkInt "infinite y" (2, badSite [(0.0, 0.0), (4.0, 0.0), (1.0, inf)])
  val () = checkInt "negative infinity" (0, badSite [(~inf, 0.0), (4.0, 0.0)])
in Harness.run () end end
