signature VORONOI =
sig
  type point = real * real
  type cell = { site : int, polygon : point list }
  val fromPoints : point list -> cell list
end
