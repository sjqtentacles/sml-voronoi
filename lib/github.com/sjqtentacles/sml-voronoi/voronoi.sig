signature VORONOI =
sig
  type point = real * real
  type cell = { site : int, polygon : point list }

  (* A site has a NaN or infinite coordinate; carries the site's index. *)
  exception NonFinite of int

  (* One cell per site, in site order: a counter-clockwise polygon with no
     repeated vertices, clipped to the sites' bounding box padded on each side
     by its larger dimension plus 2. Of several sites at the same point only the
     first gets a cell; the later ones get `polygon = []`. Raises `NonFinite`. *)
  val fromPoints : point list -> cell list
end
