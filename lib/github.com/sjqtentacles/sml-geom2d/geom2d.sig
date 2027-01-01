(* geom2d.sig

   Constructive 2D computational geometry in pure Standard ML.

   Points are `Glm.Vec2.t` values from the vendored
   [`sml-glm`](https://github.com/sjqtentacles/sml-glm) library; `pt`/`px`/`py`
   are thin constructors/accessors so callers never need to open Glm.

   Everything is pure (no FFI, no ambient state). Predicates treat a result as
   zero when it is within the rounding error of the coordinates it came from, so
   they do not depend on the scale of the input; combinatorial results (hull vertices,
   triangle index triples, clipped vertex counts) are exact and returned in a
   canonical, deterministic order so output is byte-identical on MLton and
   Poly/ML. *)

signature GEOM2D =
sig
  type point = Glm.Vec2.t

  (* Construction / accessors over the Glm point type. *)
  val pt : real * real -> point
  val px : point -> real
  val py : point -> real

  (* 1e-9, the slack `segmentIntersection` allows in the position along each
     segment, as a fraction of its length. Also handy for comparing results of
     about unit size. The other predicates scale their own tolerance. *)
  val eps : real

  (* Raised by `convexHull`, `delaunay`, `isDelaunay`, `clipHalfPlane`,
     `clipPolygon` and `renderHull` when a coordinate is NaN or infinite. *)
  exception NonFinite

  (* ---- orientation primitive ------------------------------------------ *)

  (* Twice the signed area of triangle (a, b, c) = (b-a) x (c-a).
     > 0 : c is left of a->b (counter-clockwise turn)
     < 0 : c is right        (clockwise turn)
     = 0 : collinear *)
  val cross : point * point * point -> real

  datatype turn = CounterClockwise | Clockwise | Collinear
  val orientation : point * point * point -> turn

  (* ---- segments ------------------------------------------------------- *)

  (* True when closed segments p1p2 and p3p4 intersect (endpoints/collinear
     overlap count as intersecting). *)
  val segmentsIntersect : (point * point) * (point * point) -> bool

  (* The point where two segments that are not parallel meet, if they do; a
     touch at an endpoint counts. NONE when they miss and also when they are
     parallel or collinear, overlapping or not: `segmentHit` below tells those
     apart. *)
  val segmentIntersection : (point * point) * (point * point) -> point option

  (* ---- polygons (vertex list, implicitly closed) ---------------------- *)

  (* Signed area via the shoelace formula: positive when the vertices wind
     counter-clockwise, negative when clockwise. *)
  val signedArea : point list -> real
  val area       : point list -> real      (* abs (signedArea) *)
  val centroid   : point list -> point      (* area-weighted; raises Empty on [] *)

  datatype region = Inside | Outside | OnBoundary
  val pointInPolygon : point list -> point -> region
  (* Convenience: Inside or OnBoundary. *)
  val containsPoint  : point list -> point -> bool

  (* ---- convex hull (Andrew's monotone chain) -------------------------- *)

  (* Counter-clockwise hull starting at the lexicographically smallest vertex
     (x, then y). Collinear interior points on an edge are dropped. Fewer than
     three distinct points return the deduplicated input. *)
  val convexHull : point list -> point list

  (* ---- Delaunay triangulation (Bowyer-Watson) ------------------------- *)

  (* Triangles as index triples into the input list, each triple sorted
     ascending and the list sorted lexicographically (canonical order).
     The triangles cover the convex hull. Duplicate input points are ignored
     (the first index is used); needs >= 3 non-collinear points. *)
  val delaunay : point list -> (int * int * int) list

  (* True when no input point lies strictly inside the circumcircle of any
     triangle `delaunay` returns for these points (the defining Delaunay
     property). It can only check that function's own output, and is true when
     that is []; `isDelaunayTriangulation` below checks any triangle list. *)
  val isDelaunay : point list -> bool

  (* ---- polygon clipping (Sutherland-Hodgman) -------------------------- *)

  (* Clip `subject` against the half-plane to the LEFT of directed line a->b
     (the side with positive `cross`). Returns the clipped vertex ring; a vertex
     on the line appears once, and a subject that only touches the half-plane
     from outside gives []. *)
  val clipHalfPlane : point * point -> point list -> point list

  (* Clip the `subject` polygon by the CONVEX `clip` polygon (given
     counter-clockwise). Sutherland-Hodgman; `subject` may be non-convex, but
     the result is always one ring: where the clip cuts a non-convex subject
     into several pieces they come back joined by edges that run along the
     clip line on top of each other. A clockwise clip gives []; a clip of
     fewer than three vertices returns the subject. `clipPolygonChecked` below
     takes the clip in either direction and refuses one that is not convex. *)
  val clipPolygon : { subject : point list, clip : point list } -> point list

  (* ---- rendering ------------------------------------------------------ *)

  (* Deterministic ASCII scatter of `points` with the hull vertices marked,
     drawn into a grid `cols` wide and `rows` tall. Byte-identical anywhere. *)
  val renderHull : { points : point list, cols : int, rows : int } -> string

  (* ==== exact predicates =============================================== *)

  (* Everything from here down that takes a decision does so on the
     coordinates exactly as given: a floating-point evaluation with an error
     bound (Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast
     Robust Geometric Predicates", 1997, section 4), and integer arithmetic on
     the mantissas when the bound does not settle it. There is no tolerance,
     so three points are collinear only if they are exactly so. Unless a
     function says otherwise it raises `NonFinite` on a NaN or infinite
     coordinate, or returns NONE if its result is an option. *)

  (* Sign of `cross (a, b, c)`: 1 counter-clockwise, ~1 clockwise, 0 exactly
     collinear. *)
  val orient2d : point * point * point -> int

  (* Sign of the in-circle determinant: for a, b, c counter-clockwise, 1 when d
     is strictly inside their circumcircle, ~1 strictly outside, 0 exactly on
     it. The sign is reversed when a, b, c are clockwise, and is 0 when they
     are collinear and d is on their line. *)
  val inCircle : point * point * point * point -> int

  (* ==== points ========================================================== *)

  (* Both coordinates equal as reals (so 0.0 equals ~0.0, and a NaN equals
     nothing). Never raises. *)
  val pointEq : point * point -> bool

  (* "(x, y)" with six decimals, e.g. "(1.500000, -0.250000)". The digits are
     the exact binary value rounded half to even, so the text is the same on
     every compiler. A value that rounds to zero has no minus sign; NaN and
     the infinities print as "nan", "inf" and "-inf". Never raises. *)
  val pointToString : point -> string

  (* The same with a chosen number of decimals, from 0 to 1100: fewer counts
     as 0 and more as 1100, which is past the last digit of any double. *)
  val pointToStringFix : int -> point -> string

  (* ==== polygon queries ================================================= *)

  (* Sum of the edge lengths of the closed ring; 0 for fewer than two
     vertices. Good to rounding at any scale, and infinite if too large for a
     real. Never raises; a NaN coordinate gives NaN, and an infinite one gives
     infinity or NaN. *)
  val perimeter : point list -> real

  (* SOME (lower-left corner, upper-right corner). A NaN coordinate is skipped,
     the other coordinate of its point still counts. NONE for [], and when all
     the x or all the y coordinates are NaN. Never raises. *)
  val boundingBox : point list -> (point * point) option

  (* True when the exact signed area is positive. *)
  val isCCW : point list -> bool

  (* The ring itself when its exact signed area is zero or positive, otherwise
     the same ring run backwards from the same first vertex. *)
  val ensureCCW : point list -> point list

  (* True for a convex polygon of non-zero area, in either direction:
     every turn goes the same way (vertices in the middle of a straight edge
     and repeated consecutive vertices are allowed) and the ring goes round
     once. *)
  val isConvex : point list -> bool

  (* True when the ring has at least three vertices, no two edges that are not
     neighbours share a point, and neighbouring edges share only their common
     vertex. A repeated vertex makes a ring not simple. Tests every pair of
     edges, so O(n^2). *)
  val isSimple : point list -> bool

  (* How many times the ring goes round the point, counter-clockwise positive.
     For a point on the ring itself the result follows the half-open rule of
     the crossing count and is not meaningful; ask `pointInPolygon` first if
     that matters. *)
  val windingNumber : point list -> point -> int

  (* Euclidean distance from a point to a closed segment, with a relative error
     below 1e-12 at any scale (above the subnormal range): computed in floating
     point, or in integers where that would overflow, underflow or cancel. So
     it is 0 for a point exactly on the segment, and for no other unless the
     distance is too small for a real; infinite if it is too large for one.
     NaN if any coordinate is NaN or infinite. Never raises. *)
  val distPointSegment : point -> point * point -> real

  (* Distance from a point to the nearest edge of the closed ring (0 on the
     boundary, positive both inside and outside), as accurate as
     `distPointSegment`; the distance to the vertex of a one-vertex ring, and
     positive infinity for []. NaN if any coordinate of the point or of a
     non-empty ring is NaN or infinite. Never raises. *)
  val distPointPolygon : point list -> point -> real

  (* ==== segment intersection with overlap ================================ *)

  (* How two closed segments meet. `Point` carries an endpoint exactly when the
     segments touch at one, and otherwise the crossing point with each
     coordinate the real nearest to the exact one, however close to parallel
     the segments are; it always lies in both bounding boxes. `Overlap (p, q)` is the shared stretch of two
     collinear segments, p before q in (x, then y) order, both of them
     endpoints of the inputs. Decided exactly, unlike `segmentIntersection`. *)
  datatype hit = NoHit | Point of point | Overlap of point * point
  val segmentHit : (point * point) * (point * point) -> hit

  (* `clipPolygon` without a tolerance, for a convex clip polygon given in
     either direction: NONE when `clip` is not convex (see `isConvex`) or a
     coordinate is not finite. The corners of the ring are worked out in
     integers and then rounded once to the nearest real, so the size of the
     coordinates does not matter and a very thin clip is not lost; two corners
     closer than rounding can come out equal. Of a subject that the clip cuts
     into pieces the ring is joined up as by `clipPolygon`. Several times
     slower than `clipPolygon`, some 30 times for a long subject and a short
     clip. *)
  val clipPolygonChecked :
    { subject : point list, clip : point list } -> point list option

  (* ==== triangles and triangulations ===================================== *)

  (* Centre and radius of the circle through three points; NONE when they are
     exactly collinear, a coordinate is not finite, or the result is too large
     for a real. Computed in integers and rounded at the end, so thin, tiny and
     huge triangles are no exception: the coordinates of the centre are the
     nearest reals, the radius is within one unit in the last place. A few
     microseconds a call. *)
  val circumcenter : point * point * point -> point option
  val circumradius : point * point * point -> real option

  (* The Delaunay triangulation of the points exactly as given, by incremental
     insertion along a Hilbert curve with point location by walking: expected
     O(n log n) for points that are not adversarially placed, where `delaunay`
     is quadratic. The bad case to know: the curve runs over a 2^15 by 2^15 grid
     on the bounding box, so one far outlier can put all other points into one
     cell, where they are inserted in input order. That does little harm to a
     spread-out cluster, but if they are also collinear and in scattered order
     the time is quadratic or worse (seconds for 20,000 points); leave the
     outlier out or sort the points first. Same output form as `delaunay`: index triples sorted
     ascending, list sorted lexicographically. Of several points with equal
     coordinates only the first is used. [] when there are no three points
     that are not collinear.

     This is not `delaunay` made faster. `delaunay` treats near-collinear and
     near-cocircular points as exactly so; this function does not, so a hull
     that is straight only up to rounding gets its sliver triangles, and the
     two can pick different diagonals for four points on a circle. For points
     in general position the two agree. *)
  val delaunayFast : point list -> (int * int * int) list

  (* True when `tris` is a Delaunay triangulation of the points: indices in
     range, no degenerate triangle, the triangles tile the convex hull exactly
     with every distinct point as a vertex, and no point is strictly inside a
     circumcircle. Indices of points with equal coordinates are
     interchangeable. For points that are all collinear only [] is valid.
     O(n log n). The output of `delaunayFast` always passes; that of
     `delaunay` passes unless rounding made it drop or keep a sliver. *)
  val isDelaunayTriangulation : point list -> (int * int * int) list -> bool

  (* The edges of a triangle list as pairs (i, j) with i < j, sorted, each
     once. Never raises. *)
  val delaunayEdges : (int * int * int) list -> (int * int) list

  (* For each triangle (a, b, c), in order, the positions in the list of the
     triangles across its edges a-b, b-c and c-a, or ~1 where there is none
     (a hull edge). If more than two triangles share an edge, the first other
     one in the list is reported. Never raises. *)
  val triangleNeighbours : (int * int * int) list -> (int * int * int) list
end
