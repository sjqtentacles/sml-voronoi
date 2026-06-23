(* geom2d.sml -- constructive 2D computational geometry.

   Points are `Glm.Vec2.t`; internally we drop to `real * real` tuples for the
   arithmetic and lift back with `pt` at the boundaries. Predicates use a single
   `eps`; combinatorial output (hulls, triangles, clip rings) is produced in a
   canonical order via a stable merge sort, so results are byte-identical on
   MLton and Poly/ML. *)

structure Geom2D :> GEOM2D =
struct
  structure V = Glm.Vec2
  type point = V.t

  val eps = 1E~9

  fun pt (x, y) = V.v (x, y)
  val px = V.x
  val py = V.y
  fun xy p = (V.x p, V.y p)

  (* ---- generic stable merge sort (portable across compilers) ---------- *)
  fun msort cmp xs =
    let
      fun merge ([], ys) = ys
        | merge (xs, []) = xs
        | merge (x :: xs, y :: ys) =
            if cmp (x, y) <> GREATER then x :: merge (xs, y :: ys)
            else y :: merge (x :: xs, ys)
      fun split (x :: y :: rest) =
            let val (a, b) = split rest in (x :: a, y :: b) end
        | split l = (l, [])
      fun go [] = []
        | go [x] = [x]
        | go xs = let val (a, b) = split xs in merge (go a, go b) end
    in
      go xs
    end

  (* ---- orientation primitive ------------------------------------------ *)

  (* (b - a) x (c - a) on plain tuples. *)
  fun crossT ((ax, ay), (bx, by), (cx, cy)) =
    (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)

  fun cross (a, b, c) = crossT (xy a, xy b, xy c)

  datatype turn = CounterClockwise | Clockwise | Collinear

  fun orientation (a, b, c) =
    let val v = cross (a, b, c)
    in if v > eps then CounterClockwise
       else if v < ~eps then Clockwise
       else Collinear
    end

  (* ---- segments ------------------------------------------------------- *)

  fun signOf v = if v > eps then 1 else if v < ~eps then ~1 else 0

  (* q on segment p-r, assuming the three are (near) collinear. *)
  fun onSeg ((px, py), (qx, qy), (rx, ry)) =
    qx <= Real.max (px, rx) + eps andalso qx >= Real.min (px, rx) - eps
    andalso qy <= Real.max (py, ry) + eps andalso qy >= Real.min (py, ry) - eps

  fun segmentsIntersect ((p1, p2), (p3, p4)) =
    let
      val a = xy p1 and b = xy p2 and c = xy p3 and d = xy p4
      val d1 = signOf (crossT (c, d, a))
      val d2 = signOf (crossT (c, d, b))
      val d3 = signOf (crossT (a, b, c))
      val d4 = signOf (crossT (a, b, d))
    in
      if d1 <> d2 andalso d3 <> d4 then true
      else (d1 = 0 andalso onSeg (c, a, d))
        orelse (d2 = 0 andalso onSeg (c, b, d))
        orelse (d3 = 0 andalso onSeg (a, c, b))
        orelse (d4 = 0 andalso onSeg (a, d, b))
    end

  fun segmentIntersection ((p1, p2), (p3, p4)) =
    let
      val (x1, y1) = xy p1 and (x2, y2) = xy p2
      val (x3, y3) = xy p3 and (x4, y4) = xy p4
      val rx = x2 - x1 and ry = y2 - y1
      val sx = x4 - x3 and sy = y4 - y3
      val denom = rx * sy - ry * sx
    in
      if Real.abs denom <= eps then NONE   (* parallel or collinear *)
      else
        let
          val qpx = x3 - x1 and qpy = y3 - y1
          val t = (qpx * sy - qpy * sx) / denom
          val u = (qpx * ry - qpy * rx) / denom
        in
          if t >= ~eps andalso t <= 1.0 + eps
             andalso u >= ~eps andalso u <= 1.0 + eps
          then SOME (pt (x1 + t * rx, y1 + t * ry))
          else NONE
        end
    end

  (* ---- polygons ------------------------------------------------------- *)

  fun signedArea poly =
    case map xy poly of
      [] => 0.0
    | vs =>
        let
          val n = length vs
          val arr = Vector.fromList vs
          fun term i =
            let
              val (x0, y0) = Vector.sub (arr, i)
              val (x1, y1) = Vector.sub (arr, (i + 1) mod n)
            in x0 * y1 - x1 * y0 end
          fun loop (i, acc) = if i = n then acc else loop (i + 1, acc + term i)
        in 0.5 * loop (0, 0.0) end

  fun area poly = Real.abs (signedArea poly)

  fun centroid poly =
    case map xy poly of
      [] => raise Empty
    | vs =>
        let
          val n = length vs
          val arr = Vector.fromList vs
          val a = signedArea poly
        in
          if Real.abs a <= eps then
            let
              val (sx, sy) =
                foldl (fn ((x, y), (ax, ay)) => (ax + x, ay + y)) (0.0, 0.0) vs
            in pt (sx / real n, sy / real n) end
          else
            let
              fun term i =
                let
                  val (x0, y0) = Vector.sub (arr, i)
                  val (x1, y1) = Vector.sub (arr, (i + 1) mod n)
                  val c = x0 * y1 - x1 * y0
                in ((x0 + x1) * c, (y0 + y1) * c) end
              fun loop (i, (cx, cy)) =
                if i = n then (cx, cy)
                else let val (tx, ty) = term i in loop (i + 1, (cx + tx, cy + ty)) end
              val (cx, cy) = loop (0, (0.0, 0.0))
            in pt (cx / (6.0 * a), cy / (6.0 * a)) end
        end

  datatype region = Inside | Outside | OnBoundary

  fun pointInPolygon poly q =
    case map xy poly of
      [] => Outside
    | vs =>
        let
          val n = length vs
          val arr = Vector.fromList vs
          val (qx, qy) = xy q
          fun onEdge i =
            let
              val a = Vector.sub (arr, i)
              val b = Vector.sub (arr, (i + 1) mod n)
            in
              Real.abs (crossT (a, (qx, qy), b)) <= eps
              andalso onSeg (a, (qx, qy), b)
            end
          fun anyEdge i =
            if i = n then false
            else if onEdge i then true else anyEdge (i + 1)
          fun ray (i, inside) =
            if i = n then inside
            else
              let
                val (xi, yi) = Vector.sub (arr, i)
                val (xj, yj) = Vector.sub (arr, (i + 1) mod n)
                val cond =
                  ((yi > qy) <> (yj > qy))
                  andalso (qx < (xj - xi) * (qy - yi) / (yj - yi) + xi)
              in ray (i + 1, if cond then not inside else inside) end
        in
          if n < 3 then Outside
          else if anyEdge 0 then OnBoundary
          else if ray (0, false) then Inside
          else Outside
        end

  fun containsPoint poly q =
    case pointInPolygon poly q of Outside => false | _ => true

  (* ---- convex hull: Andrew's monotone chain ---------------------------- *)

  fun lexLess ((x1, y1), (x2, y2)) =
    case Real.compare (x1, x2) of
      EQUAL => Real.compare (y1, y2)
    | ord => ord

  fun nearEq ((x1, y1), (x2, y2)) =
    Real.abs (x1 - x2) <= eps andalso Real.abs (y1 - y2) <= eps

  fun dedup [] = []
    | dedup [x] = [x]
    | dedup (x :: (rest as y :: _)) =
        if nearEq (x, y) then dedup rest else x :: dedup rest

  (* Build one chain from points already sorted lexicographically. *)
  fun chain sorted =
    let
      fun go (p, stk) =
        let
          fun pop (a :: b :: rest) =
                if crossT (b, a, p) <= eps then pop (b :: rest)
                else a :: b :: rest
            | pop s = s
        in p :: pop stk end
      val stk = foldl go [] sorted
    in List.rev stk end

  fun allButLast [] = []
    | allButLast [_] = []
    | allButLast (x :: xs) = x :: allButLast xs

  fun convexHull points =
    let
      val sorted = dedup (msort lexLess (map xy points))
    in
      if length sorted <= 2 then map pt sorted
      else
        let
          val lower = chain sorted
          val upper = chain (List.rev sorted)
        in map pt (allButLast lower @ allButLast upper) end
    end

  (* ---- Delaunay triangulation: Bowyer-Watson --------------------------- *)

  (* d strictly inside the circumcircle of triangle (ai,bi,ci) under accessor P. *)
  fun inCircleP P (ai, bi, ci) di =
    let
      val a = P ai and b = P bi and c = P ci and d = P di
      val (ax, ay) = a and (bx, by) = b and (cx, cy) = c and (dx, dy) = d
      val ori = crossT (a, b, c)
      val a1 = ax - dx and a2 = ay - dy
      val b1 = bx - dx and b2 = by - dy
      val c1 = cx - dx and c2 = cy - dy
      val det =
        (a1 * a1 + a2 * a2) * (b1 * c2 - c1 * b2)
        - (b1 * b1 + b2 * b2) * (a1 * c2 - c1 * a2)
        + (c1 * c1 + c2 * c2) * (a1 * b2 - b1 * a2)
      val signed = if ori >= 0.0 then det else ~det
    in signed > eps end

  fun sort3 (a, b, c) =
    let
      val lo = Int.min (a, Int.min (b, c))
      val hi = Int.max (a, Int.max (b, c))
      val mid = a + b + c - lo - hi
    in (lo, mid, hi) end

  fun cmp3 ((a1, b1, c1), (a2, b2, c2)) =
    case Int.compare (a1, a2) of
      EQUAL =>
        (case Int.compare (b1, b2) of
           EQUAL => Int.compare (c1, c2)
         | ord => ord)
    | ord => ord

  fun delaunay points =
    let
      val base = map xy points
      val n = length base
    in
      if n < 3 then []
      else
        let
          val xs = map #1 base and ys = map #2 base
          val minx = foldl Real.min (hd xs) xs
          val maxx = foldl Real.max (hd xs) xs
          val miny = foldl Real.min (hd ys) ys
          val maxy = foldl Real.max (hd ys) ys
          val dmax = Real.max (maxx - minx, maxy - miny) + 1.0
          val midx = (minx + maxx) / 2.0 and midy = (miny + maxy) / 2.0
          val s0 = (midx - 20.0 * dmax, midy - dmax)
          val s1 = (midx, midy + 20.0 * dmax)
          val s2 = (midx + 20.0 * dmax, midy - dmax)
          val allPts = Vector.fromList (base @ [s0, s1, s2])
          fun P i = Vector.sub (allPts, i)
          val inC = inCircleP P

          fun addPoint (i, tris) =
            let
              val (bad, good) = List.partition (fn t => inC t i) tris
              val edges =
                List.concat
                  (map (fn (a, b, c) => [(a, b), (b, c), (c, a)]) bad)
              fun matches (u, v) (x, y) =
                (x = u andalso y = v) orelse (x = v andalso y = u)
              fun shared e = length (List.filter (matches e) edges) > 1
              val boundary = List.filter (fn e => not (shared e)) edges
              val fresh = map (fn (u, v) => (u, v, i)) boundary
            in good @ fresh end

          fun build (i, tris) =
            if i = n then tris else build (i + 1, addPoint (i, tris))

          val tris = build (0, [(n, n + 1, n + 2)])
          (* drop triangles touching the super-triangle, canonicalise. *)
          fun touchesSuper (a, b, c) = a >= n orelse b >= n orelse c >= n
          val kept = List.filter (fn t => not (touchesSuper t)) tris
          val canon = msort cmp3 (map sort3 kept)
          fun uniq [] = []
            | uniq [x] = [x]
            | uniq (x :: (rest as y :: _)) =
                if cmp3 (x, y) = EQUAL then uniq rest else x :: uniq rest
        in uniq canon end
    end

  fun isDelaunay points =
    let
      val tris = delaunay points
      val pv = Vector.fromList (map xy points)
      fun P i = Vector.sub (pv, i)
      val inC = inCircleP P
      val n = Vector.length pv
      fun okTri (a, b, c) =
        let
          fun loop k =
            if k = n then true
            else if k = a orelse k = b orelse k = c then loop (k + 1)
            else if inC (a, b, c) k then false
            else loop (k + 1)
        in loop 0 end
    in List.all okTri tris end

  (* ---- clipping: Sutherland-Hodgman ----------------------------------- *)

  (* Generic single half-plane clip over real tuples. `inside`/`inter` are
     supplied by the caller; vertices are treated as a closed ring. *)
  fun shClip inside inter vs =
    case vs of
      [] => []
    | _ =>
        let
          val n = length vs
          val arr = Vector.fromList vs
          fun step (i, acc) =
            if i = n then List.rev acc
            else
              let
                val cur = Vector.sub (arr, i)
                val prev = Vector.sub (arr, (i + n - 1) mod n)
                val ci = inside cur and pi = inside prev
                val acc' =
                  if ci then
                    (if pi then cur :: acc else cur :: inter (prev, cur) :: acc)
                  else
                    (if pi then inter (prev, cur) :: acc else acc)
              in step (i + 1, acc') end
        in step (0, []) end

  fun halfPlaneTools ((ax, ay), (bx, by)) =
    let
      fun side (px, py) = (bx - ax) * (py - ay) - (by - ay) * (px - ax)
      fun inside p = side p >= ~eps
      fun inter ((x1, y1), (x2, y2)) =
        let
          val s1 = side (x1, y1) and s2 = side (x2, y2)
          val t = s1 / (s1 - s2)
        in (x1 + t * (x2 - x1), y1 + t * (y2 - y1)) end
    in (inside, inter) end

  fun clipHalfPlane (a, b) subject =
    let
      val (inside, inter) = halfPlaneTools (xy a, xy b)
    in map pt (shClip inside inter (map xy subject)) end

  fun clipPolygon { subject, clip } =
    let
      val clipT = map xy clip
      val n = length clipT
      val carr = Vector.fromList clipT
      fun edge i = (Vector.sub (carr, i), Vector.sub (carr, (i + 1) mod n))
      fun clipBy e vs =
        let val (inside, inter) = halfPlaneTools e
        in shClip inside inter vs end
      fun loop (i, vs) = if i = n then vs else loop (i + 1, clipBy (edge i) vs)
    in
      if n < 3 then map pt (map xy subject)
      else map pt (loop (0, map xy subject))
    end

  (* ---- ASCII rendering ------------------------------------------------- *)

  fun renderHull { points, cols, rows } =
    let
      val tuples = map xy points
    in
      if null tuples orelse cols < 1 orelse rows < 1 then ""
      else
        let
          val hull = map xy (convexHull points)
          val xs = map #1 tuples and ys = map #2 tuples
          val minx = foldl Real.min (hd xs) xs
          val maxx = foldl Real.max (hd xs) xs
          val miny = foldl Real.min (hd ys) ys
          val maxy = foldl Real.max (hd ys) ys
          (* Deterministic round-half-up; avoids the round-half-to-even tie
             handling of `Real.round`, which differs between MLton and Poly/ML. *)
          fun iround x = Real.floor (x + 0.5)
          fun clampI (lo, hi, v) = if v < lo then lo else if v > hi then hi else v
          fun toCell (x, y) =
            let
              val c =
                if maxx - minx <= eps then 0
                else iround ((x - minx) / (maxx - minx) * real (cols - 1))
              val r =
                if maxy - miny <= eps then 0
                else iround ((maxy - y) / (maxy - miny) * real (rows - 1))
            in (clampI (0, cols - 1, c), clampI (0, rows - 1, r)) end
          val grid = Array.array (rows * cols, #".")
          fun idx (c, r) = r * cols + c
          fun get (c, r) = Array.sub (grid, idx (c, r))
          fun set (c, r, ch) = Array.update (grid, idx (c, r), ch)
          fun drawEdge (p1, p2) =
            let
              val (c1, r1) = toCell p1 and (c2, r2) = toCell p2
              val steps = Int.max (abs (c2 - c1), abs (r2 - r1))
              fun loop k =
                if k > steps then ()
                else
                  let
                    val t = if steps = 0 then 0.0 else real k / real steps
                    val c = iround (real c1 + t * real (c2 - c1))
                    val r = iround (real r1 + t * real (r2 - r1))
                  in
                    (if get (c, r) = #"." then set (c, r, #"*") else ());
                    loop (k + 1)
                  end
            in loop 0 end
          (* hull edges *)
          val hv = Vector.fromList hull
          val hn = Vector.length hv
          val () =
            if hn >= 2 then
              let
                fun loop i =
                  if i = hn then ()
                  else
                    (drawEdge (Vector.sub (hv, i), Vector.sub (hv, (i + 1) mod hn));
                     loop (i + 1))
              in loop 0 end
            else ()
          (* input points then hull vertices on top *)
          val () = List.app (fn p => let val (c, r) = toCell p in set (c, r, #"o") end) tuples
          val () = List.app (fn p => let val (c, r) = toCell p in set (c, r, #"#") end) hull
          val border = "+" ^ CharVector.tabulate (cols, fn _ => #"-") ^ "+\n"
          fun rowStr r =
            "|" ^ CharVector.tabulate (cols, fn c => get (c, r)) ^ "|\n"
          fun rows' r = if r = rows then "" else rowStr r ^ rows' (r + 1)
        in border ^ rows' 0 ^ border end
    end
end
