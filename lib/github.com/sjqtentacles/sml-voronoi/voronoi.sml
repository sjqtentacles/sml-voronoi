structure Voronoi :> VORONOI =
struct
  type point = real * real
  type cell  = { site : int, polygon : point list }

  exception NonFinite of int

  (* Signed distance of p from the line through a with unit direction d;
     positive on the left. *)
  fun side (ax, ay) (dx, dy) (px, py) = dx * (py - ay) - dy * (px - ax)

  (* Point where segment s-e crosses a line, given the signed distances ds and
     de of its ends. The ends are on different sides, so ds <> de; the clamp
     keeps the point on the segment when an end is only within tolerance. *)
  fun crossing ((sx, sy), ds) ((ex, ey), de) =
    let val t = Real.max (0.0, Real.min (1.0, ds / (ds - de)))
    in (sx + t * (ex - sx), sy + t * (ey - sy)) end

  (* Sutherland-Hodgman clip of `poly` against the half-plane left of the line
     through a with unit direction d. A vertex within tol of the line is kept. *)
  fun clipHP tol poly a d =
    let
      val sided = List.map (fn p => (p, side a d p)) poly
      fun isIn (_, dist) = dist >= ~tol
      fun loop (_, [], acc) = List.rev acc
        | loop (s, e :: rest, acc) =
            let
              val acc' =
                case (isIn s, isIn e) of
                    (true,  true)  => #1 e :: acc
                  | (false, true)  => #1 e :: crossing s e :: acc
                  | (true,  false) => crossing s e :: acc
                  | (false, false) => acc
            in loop (e, rest, acc') end
    in
      if List.null sided then [] else loop (List.last sided, sided, [])
    end

  (* Drop every vertex within tol of its predecessor, cyclically; what is left
     of a cell with fewer than 3 distinct vertices is no polygon at all. *)
  fun dedupe tol poly =
    let
      fun same ((ax, ay), (bx, by)) =
        Real.abs (ax - bx) <= tol andalso Real.abs (ay - by) <= tol
      fun go ([], acc) = acc
        | go (p :: rest, []) = go (rest, [p])
        | go (p :: rest, acc as q :: _) =
            go (rest, if same (p, q) then acc else p :: acc)
      fun trimLast (first, last :: acc) =
            if same (first, last) then trimLast (first, acc) else last :: acc
        | trimLast (_, []) = []
      val kept =
        case List.rev (go (poly, [])) of
            [] => []
          | first :: rest => first :: List.rev (trimLast (first, List.rev rest))
    in
      if List.length kept < 3 then [] else kept
    end

  (* Compute Voronoi cells for a set of 2-D sites via half-plane intersection.
     Each cell is the intersection of all half-planes {p : |p-si| <= |p-sj|}.
     Cells are bounded by an axis-aligned padding box. Of several sites at the
     same point only the first gets a cell; the others get an empty polygon. *)
  fun fromPoints pts =
    let
      val n = List.length pts

      fun checkFinite (_, []) = ()
        | checkFinite (i, (x, y) :: rest) =
            if Real.isFinite x andalso Real.isFinite y
            then checkFinite (i + 1, rest)
            else raise NonFinite i
      val () = checkFinite (0, pts)

      (* Build a padded bounding box *)
      fun bounds [] = (0.0, 0.0, 1.0, 1.0)
        | bounds ((x, y) :: rest) =
            List.foldl
              (fn ((x, y), (x0, y0, x1, y1)) =>
                 (Real.min (x, x0), Real.min (y, y0),
                  Real.max (x, x1), Real.max (y, y1)))
              (x, y, x, y) rest
      val (x0, y0, x1, y1) = bounds pts
      val spread = Real.max (x1 - x0, y1 - y0)
      val pad = spread + 2.0
      val bx0 = x0 - pad  val by0 = y0 - pad
      val bx1 = x1 + pad  val by1 = y1 + pad
      (* Rounding error of the box coordinates *)
      val rounding =
        1E~15 * List.foldl Real.max 0.0 (List.map Real.abs [bx0, by0, bx1, by1])
      (* CCW bounding box *)
      val bbox = [(bx0, by0), (bx1, by0), (bx1, by1), (bx0, by1)]

      fun computeCell i =
        let
          val (xi, yi) = List.nth (pts, i)
          fun coincident (xj, yj) = Real.== (xi, xj) andalso Real.== (yi, yj)
          (* Distances up to tol count as zero. It is a small fraction of the
             distance to the nearest other site, hence of the cell's own size:
             a fraction of the whole spread could exceed a small cell. *)
          fun nearer (p as (xj, yj), d) =
            if coincident p then d
            else Real.min (d, Real.max (Real.abs (xi - xj), Real.abs (yi - yj)))
          val tol = 1E~9 * List.foldl nearer spread pts + rounding
          (* Clip by the perpendicular bisector with every other site. Empty
             when an earlier site is at the same point and owns the cell. *)
          fun clipAll (_, [], poly) = poly
            | clipAll (j, (xj, yj) :: rest, poly) =
                if j = i then clipAll (j + 1, rest, poly)
                else if coincident (xj, yj) then
                  if j < i then [] else clipAll (j + 1, rest, poly)
                else
                  let
                    val mid = ((xi + xj) / 2.0, (yi + yj) / 2.0)
                    (* Unit direction of the bisector, oriented so that site i
                       is on its left: (yi-yj, xj-xi), scaled by the larger
                       component first so that squaring cannot over/underflow. *)
                    val dx = yi - yj
                    val dy = xj - xi
                    val big = Real.max (Real.abs dx, Real.abs dy)
                    val ux = dx / big
                    val uy = dy / big
                    val len = Math.sqrt (ux * ux + uy * uy)
                  in
                    clipAll (j + 1, rest, clipHP tol poly mid (ux / len, uy / len))
                  end
        in
          { site = i, polygon = dedupe tol (clipAll (0, pts, bbox)) }
        end
    in
      List.tabulate (n, computeCell)
    end
end
