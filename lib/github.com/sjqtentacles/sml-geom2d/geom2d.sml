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
end
