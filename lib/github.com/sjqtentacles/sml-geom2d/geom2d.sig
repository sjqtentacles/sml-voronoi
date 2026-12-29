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

  (* The unique proper intersection point of two segments, if one exists and
     the segments are not parallel/collinear; NONE otherwise. *)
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
     returned triangle (the defining Delaunay property). *)
  val isDelaunay : point list -> bool

  (* ---- polygon clipping (Sutherland-Hodgman) -------------------------- *)

  (* Clip `subject` against the half-plane to the LEFT of directed line a->b
     (the side with positive `cross`). Returns the clipped vertex ring; a vertex
     on the line appears once, and a subject that only touches the half-plane
     from outside gives []. *)
  val clipHalfPlane : point * point -> point list -> point list

  (* Clip the `subject` polygon by the CONVEX `clip` polygon (given
     counter-clockwise). Sutherland-Hodgman; `subject` may be non-convex. *)
  val clipPolygon : { subject : point list, clip : point list } -> point list

  (* ---- rendering ------------------------------------------------------ *)

  (* Deterministic ASCII scatter of `points` with the hull vertices marked,
     drawn into a grid `cols` wide and `rows` tall. Byte-identical anywhere. *)
  val renderHull : { points : point list, cols : int, rows : int } -> string
end
