structure Voronoi :> VORONOI =
struct
  type point = real * real
  type cell  = { site : int, polygon : point list }

  val eps = 1E~9

  (* Is point p inside (left of) directed edge a → b? *)
  fun insideHP (px, py) (ax, ay) (bx, by) =
    (bx - ax) * (py - ay) - (by - ay) * (px - ax) >= ~eps

  (* Intersection of line through s-e with line through a-b *)
  fun intersectLines (sx, sy) (ex, ey) (ax, ay) (bx, by) =
    let
      val dx1 = ex - sx  val dy1 = ey - sy
      val dx2 = bx - ax  val dy2 = by - ay
      val den = dx1 * dy2 - dy1 * dx2
    in
      if Real.abs den < 1E~12 then ((sx + ex) / 2.0, (sy + ey) / 2.0)
      else
        let val t = ((ax - sx) * dy2 - (ay - sy) * dx2) / den
        in (sx + t * dx1, sy + t * dy1) end
    end

  (* Sutherland-Hodgman clip of `poly` against half-plane left of a → b *)
  fun clipHP poly a b =
    let
      val n = List.length poly
    in
      if n = 0 then []
      else
        let
          fun loop i acc =
            if i >= n then List.rev acc
            else
              let
                val s    = List.nth (poly, (i + n - 1) mod n)
                val e    = List.nth (poly, i)
                val eIn  = insideHP e a b
                val sIn  = insideHP s a b
                val acc' =
                  if eIn then
                    if sIn then e :: acc
                    else e :: intersectLines s e a b :: acc
                  else
                    if sIn then intersectLines s e a b :: acc
                    else acc
              in loop (i + 1) acc' end
        in
          loop 0 []
        end
    end

  (* Compute Voronoi cells for a set of 2-D sites via half-plane intersection.
     Each cell is the intersection of all half-planes {p : |p-si| <= |p-sj|}.
     Cells are bounded by an axis-aligned padding box. *)
  fun fromPoints pts =
    let
      val n = List.length pts

      (* Build a padded bounding box *)
      fun bounds [] = (0.0, 0.0, 1.0, 1.0)
        | bounds ((x, y) :: rest) =
            let
              val (x0, y0, x1, y1) = bounds rest
            in (Real.min (x, x0), Real.min (y, y0), Real.max (x, x1), Real.max (y, y1)) end
      val (x0, y0, x1, y1) = bounds pts
      val pad = Real.max (x1 - x0, y1 - y0) + 2.0
      val bx0 = x0 - pad  val by0 = y0 - pad
      val bx1 = x1 + pad  val by1 = y1 + pad
      (* CCW bounding box *)
      val bbox = [(bx0, by0), (bx1, by0), (bx1, by1), (bx0, by1)]

      fun computeCell i =
        let
          val (xi, yi) = List.nth (pts, i)
          (* Clip by perpendicular bisectors with every other site *)
          fun clipAll poly j =
            if j >= n then poly
            else if j = i then clipAll poly (j + 1)
            else
              let
                val (xj, yj) = List.nth (pts, j)
                val mx = (xi + xj) / 2.0
                val my = (yi + yj) / 2.0
                (* Directed edge: midpoint→(midpoint + perp),
                   oriented so that site i is on the inside (left) side.
                   Perp direction = (yi-yj, xj-xi). *)
                val a = (mx, my)
                val b = (mx + (yi - yj), my + (xj - xi))
                val clipped = clipHP poly a b
              in
                clipAll clipped (j + 1)
              end
        in
          { site = i, polygon = clipAll bbox 0 }
        end
    in
      List.tabulate (n, computeCell)
    end
end
