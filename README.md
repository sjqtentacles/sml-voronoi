# sml-voronoi

[![CI](https://github.com/sjqtentacles/sml-voronoi/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-voronoi/actions/workflows/ci.yml)

2D Voronoi diagram generator for Standard ML. Given a set of sites (points),
returns each site's Voronoi cell as a clipped convex polygon.

## Algorithm

Uses a **brute-force half-plane intersection** approach:

1. Compute a padded axis-aligned bounding box around all sites.
2. For each site *i*, start with the bounding box as the initial cell.
3. For each other site *j*, clip the cell against the perpendicular bisector
   half-plane of *i* and *j* (using Sutherland-Hodgman).
4. The result is the Voronoi cell for site *i*.

Time complexity: O(n² · v) where v is the average vertex count per cell.
Suitable for small to medium n (up to a few hundred sites).

## API sketch

```sml
(* Three sites forming a triangle *)
val sites = [(0.0, 0.0), (4.0, 0.0), (2.0, 4.0)]
val cells : Voronoi.cell list = Voronoi.fromPoints sites

(* Each cell records the site index and its polygon vertices *)
val { site = i, polygon = poly } = List.nth (cells, 0)
(* i = 0, poly has ≥ 3 vertices clipped to the bounding box *)
```

## Types

```sml
type point = real * real
type cell  = { site : int, polygon : point list }
```

## Known limitations

- **Brute-force O(n²)**: not suitable for thousands of sites. For large inputs,
  use Fortune's sweep-line algorithm (O(n log n)) — not yet implemented.
- **Bounded cells only**: all cells are clipped to a bounding box (padded by
  50% of the point spread). Cells on the convex hull are not truly unbounded.
- **Numerical precision**: near-collinear or coincident sites may produce
  degenerate cells with very few vertices; no special handling is applied.
- **No Delaunay triangulation**: the dual graph is not computed or exposed.

## Installing with smlpkg

```sh
smlpkg add github.com/sjqtentacles/sml-voronoi
smlpkg sync
```

Reference from your `.mlb`:

```
lib/github.com/sjqtentacles/sml-voronoi/voronoi.mlb
```

## Building and testing

```sh
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make clean
```

## Project layout

```
sml.pkg
Makefile
lib/github.com/sjqtentacles/sml-voronoi/
  voronoi.sig     VORONOI signature
  voronoi.sml     brute-force half-plane intersection
  voronoi.mlb
test/
  test.sml        3-site cell structure, site-in-own-cell, tiling area tests
```

## License

MIT. See [LICENSE](LICENSE).
