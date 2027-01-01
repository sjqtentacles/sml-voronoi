(* geom2d.sml -- constructive 2D computational geometry.

   Points are `Glm.Vec2.t`; internally we drop to `real * real` tuples for the
   arithmetic and lift back with `pt` at the boundaries. Predicates compare
   against a bound on their own rounding error, so they give the same answer at
   any scale; combinatorial output (hulls, triangles, clip rings) is produced in a
   canonical order via a stable merge sort, so results are byte-identical on
   MLton and Poly/ML. *)

structure Geom2D :> GEOM2D =
struct
  structure V = Glm.Vec2
  type point = V.t

  exception NonFinite

  val eps = 1E~9

  fun pt (x, y) = V.v (x, y)
  val px = V.x
  val py = V.y
  fun xy p = (V.x p, V.y p)

  fun finite (x, y) = Real.isFinite x andalso Real.isFinite y

  (* `xy` over a list, refusing NaN and infinite coordinates. *)
  fun finiteXys ps =
    let
      val ts = map xy ps
    in
      if List.all finite ts then ts
      else raise NonFinite
    end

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

  (* ---- tolerances ----------------------------------------------------- *)

  (* Coordinates are taken to be correct to one rounding, i.e. to a relative
     2^-53, so a difference of two of them is off by a few times 2^-53 * m,
     where m is the largest magnitude involved. Each predicate treats a result
     as zero when it is no larger than what such errors can produce.

     Whether `a * b - c * d` is computed with one rounding or three depends on
     the compiler and the processor (fused multiply-add), so a result close to
     the tolerance is decided again in integers. That keeps every predicate the
     same everywhere. *)
  val roundoff = 1.0 / 9007199254740992.0   (* 2^-53; Poly/ML misreads the decimal *)

  fun maxAbs2 ((x, y), m) =
    Real.max (Real.abs x, Real.max (Real.abs y, m))

  (* Slack for comparing two coordinates of magnitude up to m. *)
  fun coordTol m = 8.0 * roundoff * m

  (* The points as exact integer pairs, all scaled by the same power of two. *)
  fun exactPoints ps =
    let
      (* the product is an integer; TO_ZERO because Poly/ML 5.9.2 turns odd
         ones above 2^52 into their even neighbour under TO_NEAREST *)
      fun parts r =
        let val {man, exp} = Real.toManExp r
        in (Real.toLargeInt IEEEReal.TO_ZERO (man * 9007199254740992.0), exp) end
      val ps = map (fn (x, y) => (parts x, parts y)) ps
      fun lower ((m, e : int), lo) = if m = 0 orelse e >= lo then lo else e
      val lo = foldl (fn ((x, y), lo) => lower (x, lower (y, lo))) 2000 ps
      fun scale (m, e) =
        if m = 0 then m else IntInf.<< (m, Word.fromInt (e - lo))
    in map (fn (x, y) => (scale x, scale y)) ps end

  (* crossT on exact points. *)
  fun crossI ((ax, ay), (bx, by), (cx, cy)) : IntInf.int =
    (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)

  fun maxAbsI ((x, y), m) = IntInf.max (IntInf.abs x, IntInf.max (IntInf.abs y, m))

  (* The sign of v, or 0 if it is within tol. A call too close to make in
     floating point, or one where products overflow or underflow, is left to
     `exact`. *)
  fun signBeyond (v, tol, exact) =
    if not (tol > 1E~280 andalso tol < 1E290) then exact ()
    else if v > 2.0 * tol then 1
    else if v < ~2.0 * tol then ~1
    else if Real.abs v <= 0.25 * tol then 0
    else exact ()

  (* Sign of an exact v, or 0 if it is within 2^-50 * m, i.e. coordTol m. *)
  fun signBeyondI (v, m) =
    if IntInf.<< (IntInf.abs v, 0w50) > m then IntInf.sign v else 0

  fun spread ((ax, ay), (bx, by), (cx, cy)) =
    Real.abs (bx - ax) + Real.abs (cy - ay) + Real.abs (by - ay) + Real.abs (cx - ax)

  (* Sign of crossT: 1 counter-clockwise, ~1 clockwise, 0 collinear. *)
  fun turnSign (a, b, c) =
    let
      val m = maxAbs2 (a, maxAbs2 (b, maxAbs2 (c, 0.0)))
      fun exact () =
        case if List.all finite [a, b, c] then exactPoints [a, b, c] else [] of
          [a, b, c] =>
            let
              val m = maxAbsI (a, maxAbsI (b, maxAbsI (c, 0)))
              fun dist ((px, py), (qx, qy)) = IntInf.abs (qx - px) + IntInf.abs (qy - py)
            in signBeyondI (crossI (a, b, c), m * (dist (a, b) + dist (a, c))) end
        | _ => 0
    in signBeyond (crossT (a, b, c), coordTol m * spread (a, b, c), exact) end

  datatype turn = CounterClockwise | Clockwise | Collinear

  fun orientation (a, b, c) =
    case turnSign (xy a, xy b, xy c) of
      1 => CounterClockwise
    | 0 => Collinear
    | _ => Clockwise

  (* ---- segments ------------------------------------------------------- *)

  (* q on segment p-r, assuming the three are (near) collinear. *)
  fun onSeg (p, q, r) =
    let
      val (px, py) = p and (qx, qy) = q and (rx, ry) = r
      val tol = coordTol (maxAbs2 (p, maxAbs2 (q, maxAbs2 (r, 0.0))))
    in
      qx <= Real.max (px, rx) + tol andalso qx >= Real.min (px, rx) - tol
      andalso qy <= Real.max (py, ry) + tol andalso qy >= Real.min (py, ry) - tol
    end

  fun segmentsIntersect ((p1, p2), (p3, p4)) =
    let
      val a = xy p1 and b = xy p2 and c = xy p3 and d = xy p4
      val d1 = turnSign (c, d, a)
      val d2 = turnSign (c, d, b)
      val d3 = turnSign (a, b, c)
      val d4 = turnSign (a, b, d)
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
      val m = maxAbs2 ((x1, y1), maxAbs2 ((x2, y2),
                maxAbs2 ((x3, y3), maxAbs2 ((x4, y4), 0.0))))
      val tol =
        coordTol m * (Real.abs rx + Real.abs ry + Real.abs sx + Real.abs sy)
    in
      if Real.abs denom <= tol then NONE   (* parallel or collinear *)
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

  (* Sums run over coordinates relative to the first vertex: far from the
     origin the raw products would cancel almost completely. *)
  fun relativeTo (ox, oy) vs =
    Vector.fromList (map (fn (x, y) => (x - ox, y - oy)) vs)

  (* Twice the signed area of a ring of vertices relative to its first one. *)
  fun twiceArea arr =
    let
      val n = Vector.length arr
      fun loop (i, acc) =
        if i = n then acc
        else
          let
            val (x0, y0) = Vector.sub (arr, i)
            val (x1, y1) = Vector.sub (arr, (i + 1) mod n)
          in loop (i + 1, acc + (x0 * (y1 - y0) - y0 * (x1 - x0))) end
    in loop (0, 0.0) end

  fun signedArea poly =
    case map xy poly of
      [] => 0.0
    | vs as (v0 :: _) => 0.5 * twiceArea (relativeTo v0 vs)

  fun area poly = Real.abs (signedArea poly)

  fun centroid poly =
    case map xy poly of
      [] => raise Empty
    | vs as ((v0 as (ox, oy)) :: _) =>
        let
          val n = length vs
          val arr = relativeTo v0 vs
          val a2 = twiceArea arr
          (* the area is zero if rounding the vertices could account for it *)
          fun perim (i, acc) =
            if i = n then acc
            else
              let
                val (x0, y0) = Vector.sub (arr, i)
                val (x1, y1) = Vector.sub (arr, (i + 1) mod n)
              in perim (i + 1, acc + (Real.abs (x1 - x0) + Real.abs (y1 - y0))) end
          val tol = coordTol (foldl maxAbs2 0.0 vs) * perim (0, 0.0)
        in
          if Real.abs a2 <= tol then
            let
              val (sx, sy) =
                Vector.foldl (fn ((x, y), (ax, ay)) => (ax + x, ay + y)) (0.0, 0.0) arr
            in pt (ox + sx / real n, oy + sy / real n) end
          else
            let
              fun term i =
                let
                  val (x0, y0) = Vector.sub (arr, i)
                  val (x1, y1) = Vector.sub (arr, (i + 1) mod n)
                  val c = x0 * (y1 - y0) - y0 * (x1 - x0)
                in ((x0 + x1) * c, (y0 + y1) * c) end
              fun loop (i, (cx, cy)) =
                if i = n then (cx, cy)
                else let val (tx, ty) = term i in loop (i + 1, (cx + tx, cy + ty)) end
              val (cx, cy) = loop (0, (0.0, 0.0))
            in pt (ox + cx / (3.0 * a2), oy + cy / (3.0 * a2)) end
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
              turnSign (a, (qx, qy), b) = 0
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

  fun nearEq (p as (x1, y1), q as (x2, y2)) =
    let val tol = coordTol (maxAbs2 (p, maxAbs2 (q, 0.0)))
    in Real.abs (x1 - x2) <= tol andalso Real.abs (y1 - y2) <= tol end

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
                if turnSign (b, a, p) <= 0 then pop (b :: rest)
                else a :: b :: rest
            | pop s = s
        in p :: pop stk end
      val stk = foldl go [] sorted
    in List.rev stk end

  fun allButLast [] = []
    | allButLast [_] = []
    | allButLast (x :: xs) = x :: allButLast xs

  fun hullOf ts =
    let
      val sorted = dedup (msort lexLess ts)
    in
      if length sorted <= 2 then sorted
      else
        let
          val lower = chain sorted
          val upper = chain (List.rev sorted)
        in allButLast lower @ allButLast upper end
    end

  fun convexHull points = map pt (hullOf (finiteXys points))

  (* ---- Delaunay triangulation: Bowyer-Watson --------------------------- *)

  fun lift (x, y) : real = x * x + y * y
  fun det2 ((px, py), (qx, qy)) : real = px * qy - qx * py

  (* Terms of the in-circle determinant of rows p, q, r (triangle corners
     relative to the query point) that have lift p as a factor: the value, and
     the same with every product made positive. *)
  fun inCircleTerm (p, q, r) = lift p * det2 (q, r)
  fun inCircleMagnitude (p, (qx, qy), (rx, ry)) =
    lift p * (Real.abs (qx * ry) + Real.abs (rx * qy))

  (* Gradient of the determinant with respect to p. *)
  fun inCircleGrad (p as (px, py), q as (qx, qy), r as (rx, ry)) =
    let val m = 2.0 * det2 (q, r) and lq = lift q and lr = lift r
    in (px * m + (lr * qy - lq * ry), py * m + (lq * rx - lr * qx)) end

  (* The determinant and its tolerance (see inCircleSign) times 2^50, on exact
     points. *)
  fun inCircleI (a, b, c, d as (dx, dy)) =
    let
      fun rel (x, y) : IntInf.int * IntInf.int = (x - dx, y - dy)
      val p = rel a and q = rel b and r = rel c
      fun lift (x, y) = x * x + y * y : IntInf.int
      fun term (p, (qx, qy), (rx, ry)) = lift p * (qx * ry - rx * qy)
      fun magnitude (p, (qx, qy), (rx, ry)) =
        lift p * (IntInf.abs (qx * ry) + IntInf.abs (rx * qy))
      fun grad ((px, py), q as (qx, qy), r as (rx, ry)) =
        let val m = 2 * (qx * ry - rx * qy) and lq = lift q and lr = lift r
        in (px * m + (lr * qy - lq * ry), py * m + (lq * rx - lr * qx)) end
      val rows = [(p, q, r), (q, r, p), (r, p, q)]
      fun sum f = foldl (fn (row, acc) => acc + f row) 0 rows
      val grads = map grad rows
      val total = foldl (fn ((x, y), (sx, sy)) => (sx + x, sy + y)) (0, 0) grads
      val slope = foldl (fn ((x, y), acc) => acc + IntInf.abs x + IntInf.abs y)
                        0 (total :: grads)
      val m = foldl maxAbsI 0 [a, b, c, d]
    in (sum term, 2 * sum magnitude + m * slope) end

  (* Tolerance for the determinant, for triangle corners and query point with
     coordinates up to m: its own rounding error, plus the effect of an error in
     each coordinate. *)
  fun inCircleTol (p, q, r, m) =
    let
      val rows = [(p, q, r), (q, r, p), (r, p, q)]
      val magnitude =
        foldl (fn (row, acc) => acc + inCircleMagnitude row) 0.0 rows
      val grads = map inCircleGrad rows
      val (gx, gy) = foldl (fn ((x, y), (sx, sy)) => (sx + x, sy + y)) (0.0, 0.0) grads
      (* moving d moves all three rows, hence the summed gradient *)
      val slope = foldl (fn ((x, y), acc) => acc + (Real.abs x + Real.abs y))
                        (Real.abs gx + Real.abs gy) grads
    in 2.0 * coordTol magnitude + coordTol m * slope end

  (* With no coordinate above 1, twice inCircleTol is less than this bound for
     corners within s of the query point. *)
  fun clearOf s = s * s * s / 2199023255552.0     (* 2^-41 * s^3; see roundoff *)

  (* Where d lies relative to the circumcircle of the counter-clockwise triangle
     (ai,bi,ci) under accessors P (floating point, scaled by unitScaled) and E
     (exact): 1 strictly inside, ~1 strictly outside, 0 if rounding could
     account for the difference, either here or in the coordinates themselves. *)
  fun inCircleSign (P, E) (ai, bi, ci) di =
    let
      val a = P ai and b = P bi and c = P ci and d = P di
      val (dx, dy) = d
      fun rel (x, y) = (x - dx, y - dy)
      val p = rel a and q = rel b and r = rel c
      (* cyclic order, so that every term has a plus sign *)
      val det = foldl (fn (row, acc) => acc + inCircleTerm row) 0.0
                      [(p, q, r), (q, r, p), (r, p, q)]
    in
      (* settles nearly every call *)
      if Real.abs det > clearOf (maxAbs2 (p, maxAbs2 (q, maxAbs2 (r, 0.0))))
      then (if det > 0.0 then 1 else ~1)
      else
        signBeyond
          (det, inCircleTol (p, q, r, foldl maxAbs2 0.0 [a, b, c, d]),
           fn () => signBeyondI (inCircleI (E ai, E bi, E ci, E di)))
    end

  (* Scale by a power of two so that the largest coordinate is about 1: the
     in-circle determinant is of degree 4 and would underflow or overflow for
     coordinates around 1e-80 or 1e80. No coordinate exceeds 1 afterwards. *)
  fun unitScaled ts =
    let
      val e = #exp (Real.toManExp (foldl maxAbs2 0.0 ts))
      fun scale r =
        if Real.== (r, 0.0) then r
        else let val {man, exp} = Real.toManExp r
             in Real.fromManExp {man = man, exp = exp - e} end
    in Vector.fromList (map (fn (x, y) => (scale x, scale y)) ts) end

  (* Centre, relative to the first corner, of the circumcircle of a triangle
     whose other corners are at v and w from there. *)
  fun centre (v as (vx, vy), w as (wx, wy)) =
    let
      val lv = lift v and lw = lift w
      val d = 2.0 * det2 (v, w)
    in (det2 ((lv, vy), (lw, wy)) / d, det2 ((vx, lv), (wx, lw)) / d) end

  (* Neither too thin nor too small for `centre` to be off by more than 1e-8 of
     the radius. *)
  fun wellShaped (v, w) =
    let val size = maxAbs2 (v, maxAbs2 (w, 0.0))
    in size > 1E~60 andalso Real.abs (det2 (v, w)) > 1E~5 * size * size end

  (* Centre and squared radius of a disc sure to hold the circumcircle of a
     triangle with coordinates up to 1. *)
  fun discAround (ux, uy) (x, y) =
    let val r = Math.sqrt (lift (x, y)) * 1.000001 + 1E~15
    in (ux + x, uy + y, r * r) end
  fun discOf (u as (ux, uy), v, w) =
    let
      fun rel (x, y) = (x - ux, y - uy)
      val v = rel v and w = rel w
    in
      if wellShaped (v, w) then discAround u (centre (v, w))
      else (0.0, 0.0, Real.posInf)
    end
  fun beyond ((cx, cy, rr) : real * real * real, (x, y)) = lift (x - cx, y - cy) > rr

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

  (* Triangles are counter-clockwise index triples. Index n stands for a single
     vertex at infinity, always kept last: (u, v, n) is the region outside hull
     edge v-u, to the left of u -> v. Together they cover the whole plane, so
     every new point falls in some triangle and none is lost along the hull, as
     happens with a finite super-triangle.

     Orientation is decided exactly, falling back to integers where rounding
     leaves it open, which keeps the triangulation well formed whatever the
     input. In-circle ties are left as ties: a cocircular point never flips an
     edge, so the result does not hang on the last bit of a coordinate. Only
     triangles too thin to have a well-defined circumcircle are settled exactly. *)
  fun delaunay points =
    let
      val pv = unitScaled (finiteXys points)
      val n = Vector.length pv
      val ev = Vector.fromList (exactPoints (Vector.foldr (op ::) [] pv))
      fun P i = Vector.sub (pv, i)
      fun E i = Vector.sub (ev, i)

      (* exact orientation; no coordinate exceeds 1, so 2^-50 * spread bounds
         the rounding error *)
      fun turn (i, j, k) =
        let
          val a = P i and b = P j and c = P k
          val v = crossT (a, b, c)
          val tol = coordTol 1.0 * spread (a, b, c)
        in
          if v > tol then 1
          else if v < ~tol then ~1
          else IntInf.sign (crossI (E i, E j, E k))
        end

      (* q in the bounding box of p and r; exact, for collinear points *)
      fun between ((px, py), (qx, qy), (rx, ry)) =
        Real.min (px, rx) <= qx andalso qx <= Real.max (px, rx)
        andalso Real.min (py, ry) <= qy andalso qy <= Real.max (py, ry)

      (* point i beyond the hull edge of an outer region, or on that edge *)
      fun outside i (u, v, _) =
        case turn (u, v, i) of
          0 => between (P u, P i, P v)
        | s => s = 1

      (* point i in the closed triangle *)
      fun covers i (u, v, w) =
        turn (u, v, i) >= 0 andalso turn (v, w, i) >= 0 andalso turn (w, u, i) >= 0

      fun flat (u, v, w) = turnSign (P u, P v, P w) = 0

      (* so thin that its circumcircle is mostly rounding error *)
      fun thin (u, v, w) =
        let
          fun dist ((px, py), (qx, qy)) = Real.abs (qx - px) + Real.abs (qy - py)
          fun distI ((px, py), (qx, qy)) = IntInf.abs (qx - px) + IntInf.abs (qy - py)
          val size = Real.max (dist (P u, P v), dist (P u, P w))
          val area2 = Real.abs (crossT (P u, P v, P w))
        in
          if area2 > 2E~6 * size * size then false
          else
            let val size = IntInf.max (distI (E u, E v), distI (E u, E w))
            in IntInf.abs (crossI (E u, E v, E w)) * 1000000 <= size * size end
        end

      (* exact in-circle test for a counter-clockwise triangle *)
      fun insideExact i (u, v, w) = #1 (inCircleI (E u, E v, E w, E i)) > 0

      fun edgesOf (a, b, c) = [(a, b), (b, c), (c, a)]
      fun hasEdge (u : int, v : int) (a, b, c) =
        (a = u andalso b = v) orelse (b = u andalso c = v) orelse (c = u andalso a = v)
      fun unpaired tris (u, v) = not (List.exists (hasEdge (v, u)) tris)

      fun fan i (u, v) =
        if u = n then (v, i, n) else if v = n then (i, u, n) else (u, v, i)

      fun withDisc (t as (u, v, w)) =
        (t, if w = n then (0.0, 0.0, 0.0) else discOf (P u, P v, P w))

      (* Replace the triangles in conflict with point i by a fan around it. They
         are the ones it lies in, or the hull edges it lies beyond, and from
         there every neighbour whose circumcircle it is in. A neighbour is taken
         only if i sees its far edges from the inside, so the cavity stays
         star-shaped and the fan never folds over. The disc kept with each
         triangle rules out most of them at the cost of one distance. *)
      fun addPoint (i, tris) =
        let
          fun sort ([], bad, near, good) = (bad, near, good)
            | sort ((td as (t as (_, _, w), disc)) :: ts, bad, near, good) =
                if w = n then
                  if outside i t then sort (ts, t :: bad, near, good)
                  else sort (ts, bad, near, td :: good)
                else if beyond (disc, P i) then sort (ts, bad, near, td :: good)
                else
                  let val s = inCircleSign (P, E) t i
                  in
                    if s >= 0 andalso covers i t then sort (ts, t :: bad, near, good)
                    else if s = 1 orelse (s = 0 andalso thin t andalso insideExact i t)
                    then sort (ts, bad, td :: near, good)
                    else sort (ts, bad, near, td :: good)
                  end
          fun boundaryOf bad =
            List.filter (unpaired bad) (List.concat (map edgesOf bad))
          (* t lies across boundary edge (x, y), and i sees its other edges *)
          fun joins t (x, y) =
            hasEdge (y, x) t
            andalso List.all (fn (u, v) => (u = y andalso v = x) orelse turn (u, v, i) = 1)
                             (edgesOf t)
          fun grow (bad, near) =
            let
              val boundary = boundaryOf bad
            in
              case List.partition (fn (t, _) => List.exists (joins t) boundary) near of
                ([], _) => (boundary, near)
              | ((t, _) :: ts, rest) => grow (t :: bad, ts @ rest)
            end
          val (bad, near, good) = sort (tris, [], [], [])
          val (boundary, left) = grow (bad, near)
        in map (withDisc o fan i) boundary @ left @ good end

      fun isDup i =
        let fun loop k = k < i andalso (nearEq (P k, P i) orelse loop (k + 1))
        in loop 0 end

      fun build (seed as (a, b, c)) =
        let
          fun loop (i, tris) =
            if i = n then map #1 tris
            else if i = a orelse i = b orelse i = c orelse isDup i
            then loop (i + 1, tris)
            else loop (i + 1, addPoint (i, tris))
        in loop (0, map withDisc [seed, (b, a, n), (c, b, n), (a, c, n)]) end

      (* Points meant to be collinear are seldom exactly so. Drop the flat
         triangles this leaves along the hull: those with one hull edge and the
         third corner on it up to rounding. Their other two edges belong to
         triangles that stay, so no point is lost. *)
      fun peel tris =
        let
          fun onHullEdge all (t as (a, b, c)) =
            case List.filter (unpaired all) (edgesOf t) of
              [(u, v)] => between (P u, P (if a <> u andalso a <> v then a
                                           else if b <> u andalso b <> v then b
                                           else c), P v)
            | _ => false
          val (flats, solid) = List.partition flat tris
          fun pass ([], kept, dropped) = if dropped then pass (kept, [], false) else kept @ solid
            | pass (t :: ts, kept, dropped) =
                if onHullEdge (ts @ kept @ solid) t then pass (ts, kept, true)
                else pass (ts, t :: kept, dropped)
        in pass (flats, [], false) end

      fun finish tris =
        msort cmp3 (map sort3 (peel (List.filter (fn (_, _, w) => w <> n) tris)))

      fun firstFrom ok i =
        if i >= n then NONE else if ok i then SOME i else firstFrom ok (i + 1)
    in
      if n < 3 orelse length (hullOf (Vector.foldr (op ::) [] pv)) < 3 then []
      else
        case firstFrom (fn i => not (nearEq (P 0, P i))) 1 of
          NONE => []
        | SOME b =>
            (case firstFrom (fn i => not (isDup i) andalso turn (0, b, i) <> 0) (b + 1) of
               NONE => []
             | SOME c =>
                 finish (build (if turn (0, b, c) > 0 then (0, b, c) else (0, c, b))))
    end

  fun isDelaunay points =
    let
      val tris = delaunay points
      val pv = unitScaled (map xy points)
      val ev = Vector.fromList (exactPoints (Vector.foldr (op ::) [] pv))
      fun P i = Vector.sub (pv, i)
      fun E i = Vector.sub (ev, i)
      val n = Vector.length pv
      fun okTri (a, b, c) =
        let
          val ccw = if crossI (E a, E b, E c) >= 0 then (a, b, c) else (a, c, b)
          fun loop k =
            if k = n then true
            else if k = a orelse k = b orelse k = c then loop (k + 1)
            else if inCircleSign (P, E) ccw k = 1 then false
            else loop (k + 1)
        in loop 0 end
    in List.all okTri tris end

  (* ---- clipping: Sutherland-Hodgman ----------------------------------- *)

  (* Clip a closed ring by the half-plane to the left of a -> b. A crossing
     point is added only between vertices strictly on opposite sides: a vertex
     on the line is its own crossing point. *)
  fun shClip (a, b) vs =
    let
      val arr = Vector.fromList (map (fn v => (v, turnSign (a, b, v))) vs)
      val n = Vector.length arr
      fun anySide s = Vector.foldl (fn ((_, t), found) => found orelse t = s) false arr
      fun inter (p as (x1, y1), q as (x2, y2)) =
        let
          val s1 = crossT (a, b, p) and s2 = crossT (a, b, q)
          val t = s1 / (s1 - s2)
        in (x1 + t * (x2 - x1), y1 + t * (y2 - y1)) end
      fun step (i, acc) =
        if i = n then List.rev acc
        else
          let
            val (cur, sc) = Vector.sub (arr, i)
            val (prev, sp) = Vector.sub (arr, (i + n - 1) mod n)
            val acc = if sc * sp < 0 then inter (prev, cur) :: acc else acc
          in step (i + 1, if sc >= 0 then cur :: acc else acc) end
    in
      if not (anySide ~1) then vs          (* nothing to cut off *)
      else if not (anySide 1) then []      (* outside, or only touching *)
      else step (0, [])
    end

  fun clipHalfPlane (a, b) subject =
    (case finiteXys [a, b] of
       [ta, tb] => map pt (shClip (ta, tb) (finiteXys subject))
     | _ => [])

  fun clipPolygon { subject, clip } =
    let
      val subjectT = finiteXys subject
      val clipT = finiteXys clip
      val n = length clipT
      val carr = Vector.fromList clipT
      fun edge i = (Vector.sub (carr, i), Vector.sub (carr, (i + 1) mod n))
      fun loop (i, vs) = if i = n then vs else loop (i + 1, shClip (edge i) vs)
    in
      if n < 3 then subject
      else map pt (loop (0, subjectT))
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
          fun flat (lo, hi) =
            hi - lo <= coordTol (Real.max (Real.abs lo, Real.abs hi))
          (* Deterministic round-half-up; avoids the round-half-to-even tie
             handling of `Real.round`, which differs between MLton and Poly/ML. *)
          fun iround x = Real.floor (x + 0.5)
          fun clampI (lo, hi, v) = if v < lo then lo else if v > hi then hi else v
          fun toCell (x, y) =
            let
              val c =
                if flat (minx, maxx) then 0
                else iround ((x - minx) / (maxx - minx) * real (cols - 1))
              val r =
                if flat (miny, maxy) then 0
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

  (* ==================================================================== *)
  (* Additions: exact predicates, polygon queries, segment hits and the
     triangulation tools. Nothing above this line calls anything below it. *)

  (* Stable merge sort that never recurses deeper than log n: `msort` above
     builds each merge on the stack. *)
  fun sortTR cmp xs =
    let
      fun merge (xs, ys) =
        let
          fun go ([], ys, acc) = List.revAppend (acc, ys)
            | go (xs, [], acc) = List.revAppend (acc, xs)
            | go (xl as x :: xs, yl as y :: ys, acc) =
                if cmp (x, y) <> GREATER then go (xs, yl, x :: acc)
                else go (xl, ys, y :: acc)
        in go (xs, ys, []) end
      fun pairs (a :: b :: rest, acc) = pairs (rest, merge (a, b) :: acc)
        | pairs ([a], acc) = List.rev (a :: acc)
        | pairs ([], acc) = List.rev acc
      fun loop [] = []
        | loop [r] = r
        | loop rs = loop (pairs (rs, []))
    in loop (map (fn x => [x]) xs) end

  (* ---- exact predicates ------------------------------------------------ *)

  (* Shewchuk's bounds for the plain floating-point evaluation are
     (3 + 16u)u and (10 + 96u)u times the sum of the magnitudes of the
     products, u = 2^-53. Rounded up to 8u and 16u here, which also covers a
     compiler that fuses a multiply into an add. The bounds assume no product
     overflows or underflows, hence `plain2` and `plain4`: every factor is zero
     or of a size whose products of two (or four) stay normal. *)
  val orientSlack = 8.0 * roundoff
  val inCircleSlack = 16.0 * roundoff

  fun plain2 d =
    let val a = Real.abs d
    in (a > 1E~140 andalso a < 1E140) orelse Real.== (a, 0.0) end
  fun plain4 d =
    let val a = Real.abs d
    in (a > 1E~70 andalso a < 1E70) orelse Real.== (a, 0.0) end

  (* Sign of crossT if floating point is sure of it, otherwise 2. Anything
     not finite gives 2. *)
  fun orientFilter ((ax, ay), (bx, by), (cx, cy)) =
    let
      val acx = ax - cx and bcx = bx - cx
      val acy = ay - cy and bcy = by - cy
      val l = acx * bcy and r = acy * bcx
      val det = l - r
      val bound = orientSlack * (Real.abs l + Real.abs r)
    in
      if plain2 acx andalso plain2 bcx andalso plain2 acy andalso plain2 bcy
      then (if det > bound then 1 else if det < ~bound then ~1 else 2)
      else 2
    end

  fun plainPair (x, y) = plain4 x andalso plain4 y

  (* The sign of the in-circle determinant of the rows p, q, r, or 2. The
     three terms are added one call at a time, with the rows going round, and
     not in one expression: a recursive function is never inlined, and with all
     of this inlined into a caller Poly/ML's ARM code generator runs out of
     registers ("asFPReg raised while compiling"). *)
  fun inCircleSum (terms, p, q as (qx, qy), r as (rx, ry), det, size) =
    if terms = 0 then
      let val bound = inCircleSlack * size
      in if det > bound then 1 else if det < ~bound then ~1 else 2 end
    else
      let
        val h = lift p
        val u = qx * ry and v = rx * qy
      in
        inCircleSum (terms - 1, q, r, p, det + h * (u - v),
                     size + h * (Real.abs u + Real.abs v))
      end

  (* The same as orientFilter for the in-circle determinant of a, b, c, d. *)
  fun inCircleFilter (a, b, c, (dx, dy) : real * real) =
    let
      fun rel (x, y) = (x - dx, y - dy)
      val p = rel a and q = rel b and r = rel c
    in
      if plainPair p andalso plainPair q andalso plainPair r
      then inCircleSum (3, p, q, r, 0.0, 0.0)
      else 2
    end

  (* The in-circle determinant on exact points. *)
  fun inCircleDetI (a, b, c, (dx, dy)) : IntInf.int =
    let
      fun rel (x, y) : IntInf.int * IntInf.int = (x - dx, y - dy)
      val (ax, ay) = rel a and (bx, by) = rel b and (cx, cy) = rel c
      val al = ax * ax + ay * ay
      val bl = bx * bx + by * by
      val cl = cx * cx + cy * cy
    in
      al * (bx * cy - cx * by) + bl * (cx * ay - ax * cy) + cl * (ax * by - bx * ay)
    end

  (* Exact sign of crossT for finite tuples. *)
  fun orientT (a, b, c) =
    case orientFilter (a, b, c) of
      2 => (case exactPoints [a, b, c] of
              [a, b, c] => IntInf.sign (crossI (a, b, c))
            | _ => 0)
    | s => s

  fun inCircleT (a, b, c, d) =
    case inCircleFilter (a, b, c, d) of
      2 => (case exactPoints [a, b, c, d] of
              [a, b, c, d] => IntInf.sign (inCircleDetI (a, b, c, d))
            | _ => 0)
    | s => s

  fun finiteOrRaise ts = if List.all finite ts then () else raise NonFinite

  (* ---- exact values, rounded once -------------------------------------- *)

  (* The power of two that one unit of `exactPoints ps` stands for. *)
  fun exactUnit ps =
    let
      fun lower (r, lo) =
        if Real.== (r, 0.0) then lo else Int.min (#exp (Real.toManExp r), lo)
    in foldl (fn ((x, y), lo) => lower (x, lower (y, lo))) 2000 ps - 53 end

  (* floor (log2 (n / d)) for positive n and d *)
  fun log2Ratio (n, d) =
    let
      val k = IntInf.log2 n - IntInf.log2 d
      val big =
        if k >= 0 then n >= IntInf.<< (d, Word.fromInt k)
        else IntInf.<< (n, Word.fromInt (~k)) >= d
    in if big then k else k - 1 end

  (* The real nearest to num / den * 2^e, ties to even; den is not 0. Infinite
     if that is out of range; a zero result is always 0.0, never ~0.0. *)
  fun nearestReal (num, den, e) =
    if num = 0 then 0.0
    else
      let
        val n = IntInf.abs num and d = IntInf.abs den
        (* 2^sh is the last place of the result, before the factor 2^e: 53
           bits, or fewer in the subnormal range *)
        val sh = Int.max (log2Ratio (n, d) - 52, ~1074 - e)
        val (n, d) =
          if sh >= 0 then (n, IntInf.<< (d, Word.fromInt sh))
          else (IntInf.<< (n, Word.fromInt (~sh)), d)
        val (q, r) = IntInf.quotRem (n, d)
        val up =
          case IntInf.compare (2 * r, d) of
            LESS => false
          | EQUAL => IntInf.andb (q, 1) = 1
          | GREATER => true
        val q = if up then q + 1 else q
        val q = if IntInf.sameSign (num, den) then q else ~q
      in Real.fromManExp {man = Real.fromLargeInt q, exp = sh + e} end

  (* sqrt (num / den * 2^(2e)) for num >= 0 and den > 0, good to one unit in
     the last place: the quotient is brought into [1, 4) by an even power of
     two and rounded there. *)
  fun nearestRoot (num, den, e) =
    if num = 0 then 0.0
    else
      let
        val half = log2Ratio (num, den) div 2
        val root = Math.sqrt (nearestReal (num, den, ~2 * half))
      in Real.fromManExp {man = root, exp = half + e} end

  fun orient2d (a, b, c) =
    let val a = xy a and b = xy b and c = xy c
    in finiteOrRaise [a, b, c]; orientT (a, b, c) end

  fun inCircle (a, b, c, d) =
    let val a = xy a and b = xy b and c = xy c and d = xy d
    in finiteOrRaise [a, b, c, d]; inCircleT (a, b, c, d) end

  (* ---- points ---------------------------------------------------------- *)

  fun sameT ((x1, y1) : real * real, (x2, y2)) =
    Real.== (x1, x2) andalso Real.== (y1, y2)

  fun pointEq (p, q) = sameT (xy p, xy q)

  (* r with k decimals: the exact value m * 2^e, times 10^k, rounded half to
     even in integers. *)
  fun fixedDecimals k r =
    if Real.isNan r then "nan"
    else if not (Real.isFinite r) then (if r > 0.0 then "inf" else "-inf")
    else
      let
        (* no double has more than 1074 decimals *)
        val k = if k < 0 then 0 else if k > 1100 then 1100 else k
        val {man, exp} = Real.toManExp r
        val m = Real.toLargeInt IEEEReal.TO_ZERO (man * 9007199254740992.0)
        val e = exp - 53
        val neg = m < 0
        val num = IntInf.abs m * IntInf.pow (10, k)
        val q =
          if e >= 0 then IntInf.<< (num, Word.fromInt e)
          else
            let
              val sh = Word.fromInt (~e)
              val fl = IntInf.~>> (num, sh)
              val rem = num - IntInf.<< (fl, sh)
              val half = IntInf.<< (1, sh - 0w1)
            in
              if rem > half orelse (rem = half andalso IntInf.andb (fl, 1) = 1)
              then fl + 1 else fl
            end
        val digits = IntInf.toString q
        val len = size digits
        val digits =
          if len > k then digits
          else CharVector.tabulate (k + 1 - len, fn _ => #"0") ^ digits
        val cut = size digits - k
        val body =
          if k = 0 then digits
          else String.substring (digits, 0, cut) ^ "." ^ String.extract (digits, cut, NONE)
      in if neg andalso q <> 0 then "-" ^ body else body end

  fun pointToStringFix k p =
    "(" ^ fixedDecimals k (px p) ^ ", " ^ fixedDecimals k (py p) ^ ")"

  fun pointToString p = pointToStringFix 6 p

  (* ---- polygon queries ------------------------------------------------- *)

  (* f over the edges of the closed ring, in order; a one-vertex ring has the
     single edge from the vertex to itself. *)
  fun foldEdges f init [] = init
    | foldEdges f init (vs as first :: _) =
        let
          fun loop ([last], acc) = f (last, first, acc)
            | loop (a :: (rest as b :: _), acc) = loop (rest, f (a, b, acc))
            | loop ([], acc) = acc
        in loop (vs, init) end

  fun minus ((x1, y1), (x2, y2)) : real * real = (x1 - x2, y1 - y2)
  fun norm v = Math.sqrt (lift v)
  fun plainVec (x, y) = plain2 x andalso plain2 y

  fun squareI (x, y) : IntInf.int = x * x + y * y
  fun minusI ((x1, y1), (x2, y2)) : IntInf.int * IntInf.int = (x1 - x2, y1 - y2)

  (* Distance of two points. In integers when a square could overflow or
     underflow; NaN or infinite when a coordinate is. *)
  fun distT (p, q) =
    let val v = minus (p, q)
    in
      if plainVec v orelse not (finite p andalso finite q) then norm v
      else
        case exactPoints [p, q] of
          [p', q'] => nearestRoot (squareI (minusI (p', q')), 1, exactUnit [p, q])
        | _ => 0.0
    end

  fun perimeter poly =
    case map xy poly of
      [] => 0.0
    | [_] => 0.0
    | vs => foldEdges (fn (a, b, acc) => acc + distT (a, b)) 0.0 vs

  fun boundingBox poly =
    let
      (* a comparison with NaN is false, so NaN changes neither bound *)
      fun widen (v : real, (lo, hi)) =
        (if v < lo then v else lo, if v > hi then v else hi)
      fun step ((x, y), (bx, by)) = (widen (x, bx), widen (y, by))
      val none = (Real.posInf, Real.negInf)
      val ((lx, hx), (ly, hy)) = foldl step (none, none) (map xy poly)
    in
      (* still the wrong way round: there was no number at all *)
      if lx > hx orelse ly > hy then NONE
      else SOME (pt (lx, ly), pt (hx, hy))
    end

  (* Sign of the exact signed area of a ring of finite tuples. *)
  fun areaSignT vs =
    case exactPoints vs of
      [] => 0
    | (es as e0 :: _) =>
        IntInf.sign (foldEdges (fn (a, b, acc) => acc + crossI (e0, a, b)) 0 es)

  fun isCCW poly =
    let val vs = map xy poly in finiteOrRaise vs; areaSignT vs > 0 end

  fun ensureCCW poly =
    let val vs = map xy poly
    in
      finiteOrRaise vs;
      if areaSignT vs >= 0 then poly
      else (case poly of [] => [] | first :: rest => first :: List.rev rest)
    end

  (* drop vertices equal to the one before them, around the ring *)
  fun dropRepeats [] = []
    | dropRepeats (first :: rest) =
        let
          fun go ([], _, acc) = acc
            | go (v :: vs, prev, acc) =
                if sameT (v, prev) then go (vs, prev, acc) else go (vs, v, v :: acc)
        in
          case go (rest, first, [first]) of
            (acc as last :: (more as _ :: _)) =>
              List.rev (if sameT (last, first) then more else acc)
          | acc => acc
        end

  (* See the signature. The turns all go one way, at least one of them is a
     real turn, and the edge directions change between "rightwards" and
     "leftwards" (x, then y) exactly twice, which is what going round once
     means for a ring that only ever turns one way. *)
  fun isConvexT vs =
    case dropRepeats vs of
      ring as (_ :: _ :: _ :: _) =>
        let
          val arr = Vector.fromList ring
          val n = Vector.length arr
          fun v i = Vector.sub (arr, i mod n)
          fun forward i =
            case lexLess (v i, v (i + 1)) of LESS => true | _ => false
          fun loop (i, pos, neg, flips) =
            if i = n then
              (pos = 0 orelse neg = 0) andalso pos + neg > 0 andalso flips = 2
            else
              let
                val s = orientT (v i, v (i + 1), v (i + 2))
                val flip = if forward i <> forward (i + 1) then 1 else 0
              in
                loop (i + 1, if s > 0 then pos + 1 else pos,
                      if s < 0 then neg + 1 else neg, flips + flip)
              end
        in loop (0, 0, 0, 0) end
    | _ => false

  fun isConvex poly =
    let val vs = map xy poly in finiteOrRaise vs; isConvexT vs end

  (* q in the bounding box of p and r *)
  fun inBox ((px, py) : real * real, (qx, qy), (rx, ry)) =
    Real.min (px, rx) <= qx andalso qx <= Real.max (px, rx)
    andalso Real.min (py, ry) <= qy andalso qy <= Real.max (py, ry)

  (* closed segments a-b and c-d share a point; exact *)
  fun touchT (a, b, c, d) =
    let
      val (ax, ay) = a and (bx, by) = b and (cx, cy) = c and (dx, dy) = d
    in
      if Real.max (ax, bx) < Real.min (cx, dx) orelse Real.max (cx, dx) < Real.min (ax, bx)
         orelse Real.max (ay, by) < Real.min (cy, dy) orelse Real.max (cy, dy) < Real.min (ay, by)
      then false
      else
        let
          val d1 = orientT (c, d, a) and d2 = orientT (c, d, b)
          val d3 = orientT (a, b, c) and d4 = orientT (a, b, d)
        in
          (d1 * d2 < 0 andalso d3 * d4 < 0)
          orelse (d1 = 0 andalso inBox (c, a, d))
          orelse (d2 = 0 andalso inBox (c, b, d))
          orelse (d3 = 0 andalso inBox (a, c, b))
          orelse (d4 = 0 andalso inBox (a, d, b))
        end
    end

  fun isSimple poly =
    let
      val vs = map xy poly
      val () = finiteOrRaise vs
      val arr = Vector.fromList vs
      val n = Vector.length arr
      fun v i = Vector.sub (arr, i mod n)
      (* edges a-b and b-c meet only at b *)
      fun corner (a, b, c) =
        not (sameT (a, b)) andalso not (sameT (b, c))
        andalso (orientT (a, b, c) <> 0
                 orelse (inBox (a, b, c) andalso not (sameT (a, c))))
      fun cornersOk i = i = n orelse (corner (v i, v (i + 1), v (i + 2)) andalso cornersOk (i + 1))
      fun apart (i, j) =
        if j = n then true
        else if i = 0 andalso j = n - 1 then true          (* neighbours *)
        else not (touchT (v i, v (i + 1), v j, v (j + 1))) andalso apart (i, j + 1)
      fun rows i = i >= n - 2 orelse (apart (i, i + 2) andalso rows (i + 1))
    in
      n >= 3 andalso cornersOk 0 andalso rows 0
    end

  (* Crossing count with signs (Sunday, "Inclusion of a Point in a Polygon",
     2001), the side of each crossing edge decided exactly. *)
  fun windingNumber poly q =
    let
      val vs = map xy poly
      val q as (_, qy) = xy q
      val () = finiteOrRaise (q :: vs)
      fun step (a as (_, ay : real), b as (_, by : real), w) =
        if ay <= qy then
          (if by > qy andalso orientT (a, b, q) > 0 then w + 1 else w)
        else
          (if by <= qy andalso orientT (a, b, q) < 0 then w - 1 else w)
    in foldEdges step 0 vs end

  (* Distance from p to the segment a-b, all finite, in integers. *)
  fun segmentDistExact (p, a, b) =
    case exactPoints [p, a, b] of
      [p', a', b'] =>
        let
          val (dx, dy) = minusI (b', a')
          val r as (rx, ry) = minusI (p', a')
          val q as (qx, qy) = minusI (p', b')
          val e = exactUnit [p, a, b]
        in
          if dx * rx + dy * ry <= 0 then nearestRoot (squareI r, 1, e)
          else if dx * qx + dy * qy >= 0 then nearestRoot (squareI q, 1, e)
          else
            let val c = dx * ry - dy * rx
            in nearestRoot (c * c, squareI (dx, dy), e) end
        end
    | _ => 0.0

  (* Distance from the line along d to the point r, both relative to the same
     point of it; ~1 when cancellation leaves fewer than about 40 good bits. *)
  fun lineDist ((dx, dy), (rx, ry)) =
    let
      val l = dx * ry and m = dy * rx
      val c = Real.abs (l - m)
    in
      if c * 1024.0 >= Real.abs l + Real.abs m then c / norm (dx, dy) else ~1.0
    end

  fun dot ((ax, ay), (bx, by)) : real = ax * bx + ay * by

  (* The same as segmentDistExact in floating point where that is accurate. *)
  fun segmentDist (p, a, b) =
    let
      val d = minus (b, a) and r = minus (p, a) and q = minus (p, b)
    in
      if not (plainVec d andalso plainVec r andalso plainVec q)
      then segmentDistExact (p, a, b)
      else if dot (d, r) <= 0.0 then norm r
      else if dot (d, q) >= 0.0 then norm q
      else
        let val h = lineDist (d, r)
        in if h >= 0.0 then h else segmentDistExact (p, a, b) end
    end

  val notANumber = Real.posInf - Real.posInf

  fun distPointSegment p (a, b) =
    let val p = xy p and a = xy a and b = xy b
    in if List.all finite [p, a, b] then segmentDist (p, a, b) else notANumber end

  fun distPointPolygon poly p =
    let
      val q = xy p and vs = map xy poly
      fun step (a, b, best) =
        let val d = segmentDist (q, a, b)
        in if d < best then d else best end
    in
      if null vs then Real.posInf
      else if finite q andalso List.all finite vs then foldEdges step Real.posInf vs
      else notANumber
    end

  (* ---- segment hits ---------------------------------------------------- *)

  datatype hit = NoHit | Point of point | Overlap of point * point

  fun lexMin (p, q) = if lexLess (p, q) = GREATER then q else p
  fun lexMax (p, q) = if lexLess (p, q) = LESS then q else p

  (* Two segments on one line: intersect the stretches in (x, y) order. *)
  fun collinearHit (a, b, c, d) =
    let
      val lo = lexMax (lexMin (a, b), lexMin (c, d))
      val hi = lexMin (lexMax (a, b), lexMax (c, d))
    in
      case lexLess (lo, hi) of
        GREATER => NoHit
      | EQUAL => Point (pt lo)
      | LESS => Overlap (pt lo, pt hi)
    end

  (* Where a-b crosses the line c-d, known to lie strictly between a and b and
     between c and d. Each coordinate is the exact one rounded once, and
     rounding is monotone, so the point cannot leave either bounding box. *)
  fun crossingPoint (a, b, c, d) =
    case exactPoints [a, b, c, d] of
      [a' as (ax, ay), b' as (bx, by), c', d'] =>
        let
          val s1 = crossI (c', d', a') and s2 = crossI (c', d', b')
          val e = exactUnit [a, b, c, d]
          fun coord (u, v) = nearestReal (v * s1 - u * s2, s1 - s2, e)
        in pt (coord (ax, bx), coord (ay, by)) end
    | _ => pt a

  fun segmentHit ((p1, p2), (p3, p4)) =
    let
      val a = xy p1 and b = xy p2 and c = xy p3 and d = xy p4
      val () = finiteOrRaise [a, b, c, d]
      val d1 = orientT (c, d, a) and d2 = orientT (c, d, b)
      val d3 = orientT (a, b, c) and d4 = orientT (a, b, d)
    in
      if d1 = 0 andalso d2 = 0 andalso d3 = 0 andalso d4 = 0 then collinearHit (a, b, c, d)
      else if d1 = 0 andalso inBox (c, a, d) then Point (pt a)
      else if d2 = 0 andalso inBox (c, b, d) then Point (pt b)
      else if d3 = 0 andalso inBox (a, c, b) then Point (pt c)
      else if d4 = 0 andalso inBox (a, d, b) then Point (pt d)
      else if d1 * d2 < 0 andalso d3 * d4 < 0 then Point (crossingPoint (a, b, c, d))
      else NoHit
    end

  (* ---- exact clipping -------------------------------------------------- *)

  (* Sutherland-Hodgman as in `shClip`, in integers and without a tolerance.
     Points and lines are homogeneous triples: (x, y, w) with w > 0 is the
     point (x/w, y/w), and lies on the line (l, m, k) when lx + my + kw = 0.
     A ring is a list of (corner, line of the edge that leaves it). A new
     corner is always the meeting point of two lines of the input, so the
     numbers do not grow from one cut to the next. *)
  type triple = IntInf.int * IntInf.int * IntInf.int

  (* positive on the left of a -> b *)
  fun lineI ((ax, ay), (bx, by)) : triple =
    (ay - by, bx - ax, ax * by - ay * bx)

  fun sideI ((l, m, k) : triple, (x, y, w)) = IntInf.sign (l * x + m * y + k * w)

  fun meetI ((l1, m1, k1) : triple, (l2, m2, k2)) : triple =
    let
      val x = m1 * k2 - k1 * m2 and y = k1 * l2 - l1 * k2 and w = l1 * m2 - m1 * l2
    in if w < 0 then (~x, ~y, ~w) else (x, y, w) end

  fun cutExact (line, ring) =
    let
      val arr = Vector.fromList (map (fn (v, edge) => (v, edge, sideI (line, v))) ring)
      val n = Vector.length arr
      fun anySide s = Vector.exists (fn (_, _, t) => t = s) arr
      (* corner i, then the crossing on the edge from it to the next one *)
      fun step (i, acc) =
        if i = n then List.rev acc
        else
          let
            val (v, edge, s) = Vector.sub (arr, i)
            val (_, _, next) = Vector.sub (arr, if i + 1 = n then 0 else i + 1)
            val acc =
              if s < 0 then acc
              else (v, if s = 0 andalso next < 0 then line else edge) :: acc
            val acc =
              if s * next >= 0 then acc
              else (meetI (edge, line), if next < 0 then line else edge) :: acc
          in step (i + 1, acc) end
      (* `shClip` puts the crossing on the closing edge first *)
      fun rotate ring =
        let
          val (_, _, first) = Vector.sub (arr, 0) and (_, _, last) = Vector.sub (arr, n - 1)
        in
          if first * last >= 0 then ring
          else (case List.rev ring of [] => [] | x :: rest => x :: List.rev rest)
        end
    in
      if not (anySide ~1) then ring
      else if not (anySide 1) then []
      else rotate (step (0, []))
    end

  (* `f (a, b)` for every edge of the closed ring, in order *)
  fun mapEdges f vs = List.rev (foldEdges (fn (a, b, acc) => f (a, b) :: acc) [] vs)

  fun clipExact (subject, clip) =
    let
      val both = subject @ clip
      val e = exactUnit both
      val exact = exactPoints both
      val n = length subject
      val ring =
        mapEdges (fn (a as (x, y), b) => ((x, y, 1), lineI (a, b))) (List.take (exact, n))
      val lines = mapEdges lineI (List.drop (exact, n))
      fun back ((x, y, w), _) = pt (nearestReal (x, w, e), nearestReal (y, w, e))
    in map back (foldl cutExact ring lines) end

  fun clipPolygonChecked { subject, clip } =
    let val st = map xy subject and ct = map xy clip
    in
      if not (List.all finite st andalso List.all finite ct) then NONE
      else if not (isConvexT ct) then NONE
      else SOME (clipExact (st, map xy (ensureCCW clip)))
    end

  (* ---- circumcircle ---------------------------------------------------- *)

  (* Twice the centre relative to corner a, times `det`, and `det` itself, in
     integers; NONE for collinear corners. *)
  fun circumI (a, b, c) =
    let
      val v as (vx, vy) = minusI (b, a) and w as (wx, wy) = minusI (c, a)
      val det = vx * wy - vy * wx
      val lv = squareI v and lw = squareI w
    in
      if det = 0 then NONE else SOME ((lv * wy - lw * vy, lw * vx - lv * wx), det)
    end

  (* `f` applied to the exact corners, what circumI makes of them, and their
     unit; NONE if there is no circle. *)
  fun onCircle f (a, b, c) =
    let val ts = [xy a, xy b, xy c]
    in
      if not (List.all finite ts) then NONE
      else
        case exactPoints ts of
          [a, b, c] =>
            Option.map (fn (u, det) => f (a, u, det, exactUnit ts)) (circumI (a, b, c))
        | _ => NONE
    end

  fun circumcenter corners =
    let
      fun centreAt ((ax, ay), (ux, uy), det, e) =
        let val d = 2 * det
        in (nearestReal (ax * d + ux, d, e), nearestReal (ay * d + uy, d, e)) end
    in
      case onCircle centreAt corners of
        SOME c => if finite c then SOME (pt c) else NONE
      | NONE => NONE
    end

  fun circumradius corners =
    let fun radius (_, u, det, e) = nearestRoot (squareI u, 4 * det * det, e)
    in
      case onCircle radius corners of
        SOME r => if Real.isFinite r then SOME r else NONE
      | NONE => NONE
    end

  (* ---- fast exact Delaunay --------------------------------------------- *)

  (* unitScaled when that is exact, i.e. when no scaled coordinate would be
     subnormal; otherwise the coordinates as they are. Scaling by a power of
     two changes no predicate, it only keeps the floating-point filters in
     range. *)
  fun scaledLossless ts =
    let
      val big = foldl maxAbs2 0.0 ts
      fun smaller (v, m) =
        let val a = Real.abs v in if a > 0.0 andalso a < m then a else m end
      val small = foldl (fn ((x, y), m) => smaller (x, smaller (y, m))) big ts
    in
      if not (big > 0.0) then Vector.fromList ts
      else if #exp (Real.toManExp small) - #exp (Real.toManExp big) < ~900
      then Vector.fromList ts
      else unitScaled ts
    end

  (* Position of cell (x, y) of a 2^15 by 2^15 grid along the Hilbert curve
     (Hilbert, "Ueber die stetige Abbildung einer Linie auf ein Flaechenstueck",
     1891); below 2^30, so it fits a 32-bit int. *)
  fun hilbertIndex (x, y) =
    let
      fun go (s, x, y, d) =
        if s = 0 then d
        else
          let
            val rx = (x div s) mod 2 and ry = (y div s) mod 2
            val d = d + s * s * (if rx = 1 then 3 - ry else ry)
            val (x, y) =
              if ry = 1 then (x, y)
              else if rx = 1 then (32767 - y, 32767 - x)
              else (y, x)
          in go (s div 2, x, y, d) end
    in go (16384, x, y, 0) end

  (* The indices of pv in Hilbert order of their grid cells, ties by index. *)
  fun hilbertOrder pv =
    let
      fun fold f init = Vector.foldl (fn ((x, y), (a, b)) => (f (x, a), f (y, b))) (init, init) pv
      val (minx, miny) = fold Real.min Real.posInf
      val (maxx, maxy) = fold Real.max Real.negInf
      (* halves, so that the width cannot overflow *)
      val w = Real.max (maxx * 0.5 - minx * 0.5, maxy * 0.5 - miny * 0.5)
      fun cell (v, lo) =
        let val r = (v * 0.5 - lo * 0.5) / w
        in if r >= 0.0 andalso r <= 1.0 then Real.floor (r * 32767.0) else 0 end
      val keyed =
        Vector.foldri
          (fn (i, (x, y), acc) => (hilbertIndex (cell (x, minx), cell (y, miny)), i) :: acc)
          [] pv
      fun cmp ((k1, i1), (k2, i2)) =
        case Int.compare (k1, k2) of
          EQUAL => Int.compare (i1 : int, i2)
        | ord => ord
    in Vector.fromList (map #2 (sortTR cmp keyed)) end

  (* The two exact predicates on points named by index, over the same points as
     reals and as integers. `exactAt` is only called when floating point cannot
     decide. *)
  fun orientAt (P, exactAt) (i : int, j : int, k : int) =
    case orientFilter (P i, P j, P k) of
      2 => IntInf.sign (crossI (exactAt i, exactAt j, exactAt k))
    | s => s
  fun inCircleAt (P, exactAt) (i : int, j : int, k : int, l : int) =
    case inCircleFilter (P i, P j, P k, P l) of
      2 => IntInf.sign (inCircleDetI (exactAt i, exactAt j, exactAt k, exactAt l))
    | s => s

  (* A triangulation under construction, on arrays. Triangle t has corners
     tv[3t..3t+2], counter-clockwise, and across the edge opposite corner k
     lies triangle tn[3t+k]. Vertex `ghost` is the point at infinity: a
     triangle (u, v, ghost), in any rotation, is the outside of hull edge u-v,
     lying to the left of u -> v. *)
  type mesh =
    { ghost : int
    , tv : int array, tn : int array
    , alive : bool array
    , mark : int array                      (* used by digCavity *)
    , startAt : int array, endAt : int array  (* used by fillCavity *)
    , free : int list ref, top : int ref    (* unused triangles; first never used *)
    , orient : int * int * int -> int
    , inCirc : int * int * int * int -> int
    , same : int * int -> bool              (* equal coordinates *)
    , between : int * int * int -> bool }   (* the second in the box of the others *)

  fun newMesh pv : mesh =
    let
      val n = Vector.length pv
      val cap = 2 * n + 8
      fun P i = Vector.sub (pv, i)
      val exact : (IntInf.int * IntInf.int) vector option ref = ref NONE
      fun exactAt i =
        case !exact of
          SOME ev => Vector.sub (ev, i)
        | NONE =>
            let val ev = Vector.fromList (exactPoints (Vector.foldr (op ::) [] pv))
            in exact := SOME ev; Vector.sub (ev, i) end
    in
      { ghost = n
      , tv = Array.array (3 * cap, 0), tn = Array.array (3 * cap, ~1)
      , alive = Array.array (cap, false), mark = Array.array (cap, 0)
      , startAt = Array.array (n + 1, ~1), endAt = Array.array (n + 1, ~1)
      , free = ref [], top = ref 0
      , orient = orientAt (P, exactAt), inCirc = inCircleAt (P, exactAt)
      , same = fn (i, j) => sameT (P i, P j)
      , between = fn (u, i, v) => inBox (P u, P i, P v) }
    end

  fun corner (m : mesh) (t, k) = Array.sub (#tv m, 3 * t + k)
  fun across (m : mesh) (t, k) = Array.sub (#tn m, 3 * t + k)
  fun setAcross (m : mesh) (t, k, u) = Array.update (#tn m, 3 * t + k, u)

  (* a new live triangle *)
  fun addTriangle (m : mesh) (a, b, c) =
    let
      val t =
        case !(#free m) of
          t :: rest => (#free m := rest; t)
        | [] => (#top m := !(#top m) + 1; !(#top m) - 1)
      val tv = #tv m
    in
      Array.update (tv, 3 * t, a); Array.update (tv, 3 * t + 1, b);
      Array.update (tv, 3 * t + 2, c); Array.update (#alive m, t, true);
      t
    end

  (* which corner of t is the point at infinity; ~1 if none *)
  fun ghostSlot (m : mesh) t =
    let val g = #ghost m
    in
      if corner m (t, 0) = g then 0 else if corner m (t, 1) = g then 1
      else if corner m (t, 2) = g then 2 else ~1
    end

  (* point i is strictly inside the circumcircle of t, or strictly beyond the
     hull edge t is the outside of, or on that edge between its ends *)
  fun conflicts (m : mesh) (t, i) =
    case ghostSlot m t of
      ~1 => #inCirc m (corner m (t, 0), corner m (t, 1), corner m (t, 2), i) > 0
    | g =>
        let
          val u = corner m (t, (g + 1) mod 3) and v = corner m (t, (g + 2) mod 3)
        in
          case #orient m (u, v, i) of
            1 => true
          | 0 => #between m (u, i, v)
                 andalso not (#same m (i, u)) andalso not (#same m (i, v))
          | _ => false
        end

  (* The corner of t whose opposite edge has point i strictly on its far side,
     or ~1 if t, not a ghost, holds i. *)
  fun wayOut (m : mesh) (t, i) =
    let val a = corner m (t, 0) and b = corner m (t, 1) and c = corner m (t, 2)
    in
      if #orient m (b, c, i) < 0 then 0
      else if #orient m (c, a, i) < 0 then 1
      else if #orient m (a, b, i) < 0 then 2
      else ~1
    end

  (* The slow way to do what `locate` does. *)
  fun scanFor (m : mesh) (i, t) =
    if t >= !(#top m) then ~1
    else if Array.sub (#alive m, t)
            andalso (if ghostSlot m t < 0 then wayOut m (t, i) < 0 else conflicts m (t, i))
    then t
    else scanFor m (i, t + 1)

  (* A triangle in conflict with point i: the one it lies in, or the outside of
     a hull edge it lies beyond. The walk cannot cycle in a Delaunay
     triangulation; the step limit and the scan behind it are there only so
     that a mistake could not turn into an endless loop. *)
  fun locate (m : mesh) (i, start) =
    let
      val limit = 3 * !(#top m) + 16
      fun walk (t, steps) =
        if steps > limit then scanFor m (i, 0)
        else
          case ghostSlot m t of
            ~1 =>
              (case wayOut m (t, i) of
                 ~1 => t
               | k => walk (across m (t, k), steps + 1))
          | g => if conflicts m (t, i) then t else walk (across m (t, g), steps + 1)
    in walk (start, 0) end

  (* The triangles in conflict with point i, gathered outwards from t0, and the
     rim of the hole they leave as (a, b, triangle beyond a-b). *)
  fun digCavity (m : mesh) (i, t0, stamp) =
    let
      val mark = #mark m
      val inM = 2 * stamp and outM = 2 * stamp + 1
      fun edge (t, k, stack, rim) =
        if k = 3 then (stack, rim)
        else
          let
            val nb = across m (t, k)
            val seen = Array.sub (mark, nb)
            fun onRim () =
              (corner m (t, (k + 1) mod 3), corner m (t, (k + 2) mod 3), nb) :: rim
          in
            if seen = inM then edge (t, k + 1, stack, rim)
            else if seen = outM then edge (t, k + 1, stack, onRim ())
            else if conflicts m (nb, i) then
              (Array.update (mark, nb, inM); edge (t, k + 1, nb :: stack, rim))
            else (Array.update (mark, nb, outM); edge (t, k + 1, stack, onRim ()))
          end
      fun dig ([], cav, rim) = (cav, rim)
        | dig (t :: stack, cav, rim) =
            let val (stack, rim) = edge (t, 0, stack, rim)
            in dig (stack, t :: cav, rim) end
    in
      Array.update (mark, t0, inM);
      dig ([t0], [], [])
    end

  (* Replace the cavity by the fan of triangles from its rim to point i. *)
  fun fillCavity (m : mesh) (i, cav, rim) =
    let
      val { alive, free, startAt, endAt, ... } = m
      val () = List.app (fn t => (Array.update (alive, t, false); free := t :: !free)) cav
      fun make (a, b, outer) =
        let
          val t = addTriangle m (a, b, i)
          val k = if corner m (outer, 1) = b andalso corner m (outer, 2) = a then 0
                  else if corner m (outer, 2) = b andalso corner m (outer, 0) = a then 1
                  else 2
        in
          setAcross m (t, 2, outer); setAcross m (outer, k, t);
          Array.update (startAt, a, t); Array.update (endAt, b, t);
          t
        end
      val made = map make rim
      (* (a, b, i): beyond b-i is the fan triangle starting at b, and beyond
         i-a the one ending at a *)
      fun join t =
        ( setAcross m (t, 0, Array.sub (startAt, corner m (t, 1)))
        ; setAcross m (t, 1, Array.sub (endAt, corner m (t, 0))) )
    in List.app join made; made end

  (* Insert point i; returns a triangle to start the next walk from. *)
  fun insertPoint (m : mesh) (i, start, stamp) =
    let
      val t0 = locate m (i, start)
      fun isCorner k = #same m (i, corner m (t0, k))
    in
      if t0 < 0 then start
      else if ghostSlot m t0 < 0 andalso (isCorner 0 orelse isCorner 1 orelse isCorner 2)
      then start                                   (* a repeated point *)
      else
        let val (cav, rim) = digCavity m (i, t0, stamp)
        in case fillCavity m (i, cav, rim) of t :: _ => t | [] => start end
    end

  (* The triangle a, b, c, counter-clockwise, and the three outsides. *)
  fun firstTriangle (m : mesh) (a, b, c) =
    let
      val n = #ghost m
      val t = addTriangle m (a, b, c)
      val g0 = addTriangle m (b, a, n)
      val g1 = addTriangle m (c, b, n)
      val g2 = addTriangle m (a, c, n)
      fun link (t, x, y, z) =
        (setAcross m (t, 0, x); setAcross m (t, 1, y); setAcross m (t, 2, z))
    in
      link (t, g1, g2, g0); link (g0, g2, g1, t);
      link (g1, g0, g2, t); link (g2, g1, g0, t);
      t
    end

  (* Bowyer-Watson. A point is placed by walking from the triangle made last
     (the Hilbert order keeps that close), then the triangles whose
     circumcircle holds it are gathered outwards from there and replaced by a
     fan. All predicates are exact, so the cavity is always star-shaped; points
     exactly on a circle are left out of it, which is what makes ties come out
     the same way on every compiler. *)
  fun delaunayFast points =
    let
      val pv = scaledLossless (finiteXys points)
      val n = Vector.length pv
      val order = hilbertOrder pv
      fun at k = Vector.sub (order, k)
      fun firstFrom (ok, k) =
        if k >= n then ~1 else if ok (at k) then k else firstFrom (ok, k + 1)

      fun build (m : mesh, k1, k2) =
        let
          val i0 = at 0 and i1 = at k1 and i2 = at k2
          val first =
            firstTriangle m (if #orient m (i0, i1, i2) > 0 then (i0, i1, i2) else (i0, i2, i1))
          fun loop (k, start) =
            if k = n then ()
            else if k = 0 orelse k = k1 orelse k = k2 then loop (k + 1, start)
            else loop (k + 1, insertPoint m (at k, start, k + 1))
          val () = loop (0, first)
          fun collect (t, acc) =
            if t < 0 then acc
            else if Array.sub (#alive m, t) andalso ghostSlot m t < 0
            then collect (t - 1, sort3 (corner m (t, 0), corner m (t, 1), corner m (t, 2)) :: acc)
            else collect (t - 1, acc)
        in sortTR cmp3 (collect (!(#top m) - 1, [])) end
    in
      if n < 3 then []
      else
        let val m = newMesh pv and i0 = at 0
        in
          case firstFrom (fn j => not (#same m (i0, j)), 1) of
            ~1 => []
          | k1 =>
              (case firstFrom (fn j => #orient m (i0, at k1, j) <> 0, k1 + 1) of
                 ~1 => []
               | k2 => build (m, k1, k2))
        end
    end

  (* ---- triangulation tools --------------------------------------------- *)

  fun cmp2 ((a1, b1) : int * int, (a2, b2)) =
    case Int.compare (a1, a2) of
      EQUAL => Int.compare (b1, b2)
    | ord => ord

  fun delaunayEdges tris =
    let
      fun pair (a : int, b) = if a <= b then (a, b) else (b, a)
      val all =
        foldl (fn ((a, b, c), acc) => pair (a, b) :: pair (b, c) :: pair (c, a) :: acc) [] tris
      val all = List.filter (fn (a, b) => a <> b) all
      fun uniq ([], acc) = List.rev acc
        | uniq (x :: xs, acc as y :: _) =
            if x = y then uniq (xs, acc) else uniq (xs, x :: acc)
        | uniq (x :: xs, []) = uniq (xs, [x])
    in uniq (sortTR cmp2 all, []) end

  fun triangleNeighbours tris =
    let
      val count = length tris
      val out = Array.array (3 * count, ~1)
      fun pair (a : int, b) = if a <= b then (a, b) else (b, a)
      (* (edge, triangle, which of its edges), in triangle order *)
      val (_, recs) =
        foldl (fn ((a, b, c), (t, acc)) =>
                 (t + 1, (pair (c, a), t, 2) :: (pair (b, c), t, 1) :: (pair (a, b), t, 0) :: acc))
              (0, []) tris
      fun cmp ((e1, t1 : int, _ : int), (e2, t2, _ : int)) =
        case cmp2 (e1, e2) of EQUAL => Int.compare (t1, t2) | ord => ord
      val sorted = sortTR cmp recs
      (* one edge's records, ascending by triangle: the first triangle gets the
         first different one, every other gets the first *)
      fun settle group =
        case group of
          [] => ()
        | (_, t0, _) :: _ =>
            let
              val other =
                case List.find (fn (_, t, _) => t <> t0) group of
                  SOME (_, t, _) => t
                | NONE => ~1
            in
              List.app (fn (_, t, k) =>
                          Array.update (out, 3 * t + k, if t = t0 then other else t0))
                       group
            end
      fun groups ([], cur) = settle (List.rev cur)
        | groups (r :: rs, []) = groups (rs, [r])
        | groups ((r as (e, _, _)) :: rs, cur as (e', _, _) :: _) =
            if e = e' then groups (rs, r :: cur)
            else (settle (List.rev cur); groups (rs, [r]))
      val () = groups (sorted, [])
    in
      List.tabulate (count, fn t =>
        (Array.sub (out, 3 * t), Array.sub (out, 3 * t + 1), Array.sub (out, 3 * t + 2)))
    end

  fun isDelaunayTriangulation points tris =
    let
      val ts = finiteXys points
      val pv = Vector.fromList ts
      val n = Vector.length pv
      fun inRange i = i >= 0 andalso i < n
      fun P i = Vector.sub (pv, i)
    in
      if not (List.all (fn (a, b, c) => inRange a andalso inRange b andalso inRange c) tris)
      then false
      else
        let
          val ev = Vector.fromList (exactPoints ts)
          fun E i = Vector.sub (ev, i)
          val orient = orientAt (P, E)
          val inCirc = inCircleAt (P, E)

          (* the first index of each group of equal points stands for all *)
          fun byPlace (i, j) =
            case lexLess (P i, P j) of EQUAL => Int.compare (i, j) | ord => ord
          val sorted = sortTR byPlace (List.tabulate (n, fn i => i))
          val repOf = Array.array (n, 0)
          fun assign ([], _) = ()
            | assign (i :: rest, r) =
                if r >= 0 andalso lexLess (P r, P i) = EQUAL
                then (Array.update (repOf, i, r); assign (rest, r))
                else (Array.update (repOf, i, i); assign (rest, i))
          val () = assign (sorted, ~1)
          fun rep i = Array.sub (repOf, i)
          val distinct = List.filter (fn i => rep i = i) sorted

          val flatInput =
            case distinct of
              a :: b :: rest => List.all (fn c => orient (a, b, c) = 0) rest
            | _ => true
        in
          if flatInput then null tris
          else
            let
              (* the hull boundary with every point on it, counter-clockwise:
                 monotone chain that keeps collinear points *)
              fun chain pts =
                let
                  fun go (p, stk) =
                    let
                      fun pop (a :: b :: rest) =
                            if orient (b, a, p) < 0 then pop (b :: rest)
                            else a :: b :: rest
                        | pop s = s
                    in p :: pop stk end
                in foldl go [] pts end          (* last point first *)
              fun body stk = List.rev (case stk of [] => [] | _ :: rest => rest)
              val ring = body (chain distinct) @ body (chain (List.rev distinct))
              val m = length ring
              val place = Array.array (n, ~1)
              val _ = foldl (fn (i, k) => (Array.update (place, i, k); k + 1)) 0 ring
              val hullArea =
                case ring of
                  [] => 0
                | h0 :: _ =>
                    foldEdges (fn (a, b, acc) => acc + crossI (E h0, E a, E b)) 0 ring

              (* triangles on representatives, counter-clockwise *)
              val used = Array.array (n, false)
              val flat = ref false
              fun turned (a, b, c) =
                let val a = rep a and b = rep b and c = rep c
                in
                  Array.update (used, a, true); Array.update (used, b, true);
                  Array.update (used, c, true);
                  case orient (a, b, c) of
                    1 => (a, b, c)
                  | ~1 => (a, c, b)
                  | _ => (flat := true; (a, b, c))
                end
              val ccw = map turned tris
              val area =
                foldl (fn ((a, b, c), acc) => acc + crossI (E a, E b, E c)) 0 ccw
              (* directed edges u -> v with the corner w opposite *)
              fun key (u : int, v, _ : int) = if u <= v then (u, v) else (v, u)
              val edges =
                foldl (fn ((a, b, c), acc) => (a, b, c) :: (b, c, a) :: (c, a, b) :: acc) [] ccw
              val edges = sortTR (fn (x, y) => cmp2 (key x, key y)) edges
              fun onHull (u, v, _) =
                let val k = Array.sub (place, u)
                in k >= 0 andalso Array.sub (place, v) = (k + 1) mod m end
              fun check [] = true
                | check [e] = onHull e
                | check ((e1 as (u1, v1, w1)) :: (rest as (e2 as (u2, v2, w2)) :: more)) =
                    if key e1 <> key e2 then onHull e1 andalso check rest
                    else
                      (* the same edge twice: once each way, no third time, and
                         neither far corner inside the other's circumcircle *)
                      u1 = v2 andalso v1 = u2
                      andalso (case more of e3 :: _ => key e3 <> key e1 | [] => true)
                      andalso inCirc (u1, v1, w1, w2) <= 0
                      andalso check more
            in
              not (!flat)
              andalso area = hullArea
              andalso List.all (fn i => Array.sub (used, i)) distinct
              andalso check edges
            end
        end
    end
end
