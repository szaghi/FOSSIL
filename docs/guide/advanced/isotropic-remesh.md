---
title: Isotropic remeshing
---

# Isotropic remeshing

## What it does

Equalizes **edge length** across a triangulated surface while preserving
its geometry. CAD-exported STL routinely mixes 0.01 mm and 10 mm
triangles on the same body — perfectly fine for visualization, **fatal**
for AABB-tree query balance and for cut-cell quality near refinement
bands. Isotropic remeshing rewrites the tessellation driving every edge
towards the band `(4L/5, 4L/3)` about a target length `L`, producing a
mesh whose facets have roughly the same shape and size (the band is a
goal, not a bound: on the dragon below, after 3 iterations at `L = 0.46`,
90 % of the edges lie in 0.30–0.57).

Complementary to [decimation (§1.3)](https://github.com/szaghi/FOSSIL/issues/18):
decimation reduces facet *count* while preserving the silhouette;
isotropic remeshing equalizes edge *length* without preferring either
direction. Use decimation to make a million-facet model tractable; use
isotropic remeshing to make any model's tessellation regular.

A torus by marching cubes on cells 2.75 times flatter than wide, so its
triangles are stretched (edges 0.001 to 0.137, 5280 facets), remeshed
with `L = 0.08`, 3 iterations (edges 0.040 to 0.115, 3088 facets):

![left, the torus by marching cubes, its facets coloured by their longest edge over L, a patchwork of dark long triangles and light small ones; right, the torus after isotropic_remesh, an even light colour: every facet's longest edge close to L](../../examples/images/ref-isotropic-remesh-torus.svg){.fossil-figure}

## Pipeline

Each outer iteration runs four passes (Botsch & Kobbelt 2004):

1. **Split** edges longer than `4L/3`, in rounds until none is left (at
   most 8: one pass skips the edges whose facets an earlier split of the
   pass consumed). New vertex at the midpoint;
   incident triangles re-triangulated.
2. **Collapse** edges shorter than `4L/5`, into the midpoint (or into
   the endpoint that is locked, see feature preservation). A collapse
   is rejected if it would break the topology: a non-manifold edge, an
   interior edge between two boundary vertices, a tetrahedron, or two
   endpoints that share a neighbour other than the apexes of the edge's
   two facets (the link condition); or if it would create an edge
   longer than `4L/3` (which the next split would undo), flip a
   triangle's normal or duplicate a vertex. A vertex takes part in one
   collapse per pass.
3. **Flip** interior edges to drive vertex valence toward 6 (the
   regular-triangulation ideal). Rejects flips that would create a
   duplicate edge or a degenerate triangle.
4. **Tangential relaxation**: move each vertex toward the area-weighted
   centroid of its one-ring, keeping only the part of the move in the
   vertex's tangent plane (`(I - n nᵀ)` applied to it, n the vertex
   normal), then **project** back onto the original surface via the AABB
   tree's closest-point query. Before
   [issue #91](https://github.com/szaghi/FOSSIL/issues/91) the whole move
   was applied, and on a coarse mesh it pulled the vertices inward.

**Error bound.** Collapse, flip and relaxation refuse a change when a
facet it creates (sampled at its centroid and edge midpoints) lies
farther than `REMESH_ERROR_TOL · L` from the input surface, with
`REMESH_ERROR_TOL = 0.07` (issue #91, after Dunyach et al. 2013). A flip
or a move whose facets are already that far is not held back. Without
the bound a target near the size of the body ate it: the collapses merged
the corners of the cube away, the flips cut across its edges, the
relaxation slid the vertices off them, and `cube-01.stl` at `L = 1` ended
as a flat tetrahedron of volume 4e-4. The constant comes from a sweep of
0.03 to 0.3 on the cube, the sphere, the torus and the dragon below:

| `REMESH_ERROR_TOL` | cube `L = 1`, volume | cube `L = 0.2`, volume | sphere `L = 0.4`, facets | dragon `L = 1.5`, facets |
|---|---|---|---|---|
| none | 0.137 | 0.947 | 298 | 1398 |
| 0.2 | 0.480 | 0.969 | 298 | 1418 |
| 0.1 | 0.833 | 0.981 | 296 | 1778 |
| **0.07** | **0.949** | **0.980** | **332** | **2302** |
| 0.05 | 0.955 | 0.986 | 412 | 2884 |
| 0.03 | 0.990 (no collapse) | 0.995 | 642 | 3968 |

(features off, 3 iterations, 5 on the cube at `L = 0.2`; the sphere of the
[Example](#example), whose chords at `L = 0.4` already sag 0.02 = 0.05 L.)
Below 0.07 the cube keeps little more and the curved bodies stop
coarsening; above it the cube loses its corners.

Three to five outer iterations is typical. Connectivity is rebuilt from
scratch between passes — chosen after the first attempt's packed-array
incremental design produced uncatchable heap corruption; the
"rebuild every pass" approach trades speed for debuggability.

What the first iteration acts on, on the sphere of the [Example](#example)
(marching cubes on 25³ samples, `L = 0.1`): 1424 edges longer than
`4L/3` to split, 696 shorter than `4L/5` to collapse, 508 of the 1158
vertices with a valence other than 6 for the flips:

![a zoom on the marching-cubes sphere with its edges coloured by the pass that acts on them: long edges to split in ember, short edges to collapse in teal, the others grey; the vertices of valence other than 6 as gold points, about half of them](../../examples/images/ref-isotropic-remesh-passes.svg){.fossil-figure}

The same classes after each of five calls of one iteration. The long
edges go: 1424, 37, 19, 6, 9, 0. The short ones rise first, 696 to
1626, because the splits halve edges just above `4L/3` into edges just
below `4L/5` and a vertex collapses once per pass; then the collapses
take them: 327, 77, 38, 19. The facet count rises from 2312 to 3762
and falls back to 2778; 4148 of the 4167 edges end in the band:

![an animation of the sphere after 0 to 5 iterations of isotropic_remesh at L = 0.1, edges coloured as above: the ember edges disappear in the first two iterations, the teal ones multiply after the first and then fade, the facets settle at 2778](../../examples/images/anim-ref-isotropic-remesh-iterations.svg){.fossil-figure}

**Feature preservation** is optional and off by default. When enabled,
edges with dihedral angle > 30° are flagged as **sharp**, and their
endpoint vertices are **locked**: collapse skips them, flip skips any
edge with a locked vertex, relaxation skips them entirely. The features
are detected again after every split pass, so the midpoints inserted on a
sharp edge are locked like its endpoints (before issue #42 they were not,
and relaxation chamfered every edge: a unit cube remeshed to edge 0.17
lost 10 % of its volume). This is what keeps the 12 edges of a cube sharp
through remeshing, with volume and area unchanged to round-off; without
it, the cube rounds out into a ball over a few iterations.

Since [roadmap #92](https://github.com/szaghi/FOSSIL/issues/92) WP5, a
crease is no longer frozen at the spacing of its splits. With
`preserve_features`:

- **Straight crease runs move along their line.** The feature lines
  (sharp, boundary and non-manifold edges) are cut into runs between
  fixed vertices: the corners, the ends of non-manifold edges and, on a
  surface with [patches](/guide/advanced/patches), the patch-boundary
  vertices. A run is straight when its interior vertices lie within
  `1e-9` of its length from its chord and it has no non-manifold edge.
  Its edges collapse in the usual window (shorter than `4L/5`, no edge
  above `4L/3` made, with every check of the collapse pass and the error
  bound): onto the fixed end when one end is fixed, else into the
  midpoint, which lies on the line. Its interior vertices then relax along
  the chord, towards the midpoint of their two run neighbours, clamped
  between them: on an axis-aligned edge the fixed coordinates stay bit for
  bit. The run ends stay where they are, and so do the vertices of curved
  feature lines and of patch boundaries.
- **No slivers.** A collapse or a crease move is refused if a facet would
  keep less than 10 % of its area vector. The flip test alone accepted a
  facet folded flat onto three collinear crease vertices: the bracket of
  [tutorial 12](/manual/tutorial/12-geometry) had two facets of area
  5e-12, its smallest is now 1.96e-4.

Without `preserve_features` none of this runs.

**Split rounds** (both paths since
[#128](https://github.com/szaghi/FOSSIL/issues/128); with
`preserve_features` since #92 WP5). Up to v3.4.0 the default path made one
split pass per iteration. A pass skips every edge whose facets an earlier
split of the same pass consumed, in the same order each time, so a coarse
mesh was barely refined: `cube-01.stl` (48 facets) at `L = 0.1` had 340
facets and edges of 5.7 L after 3 iterations, and now has 1420 and edges
up to 1.5 L. On finer inputs the gain is in the first iterations: the
dragon (fine) after 3 at its median edge keeps 0.67 % of its edges above
`4L/3` (4.97 % before) and has 73 % in the band (62 % before). Default
remeshes therefore differ from those of v3.4.0.

## Open surfaces

The boundary of an open surface stays where it is. Without
`preserve_features` its vertices move along the input rim only
([#129](https://github.com/szaghi/FOSSIL/issues/129)):

- **Fixed vertices.** The corners: the rim turns by more than 30° and the
  vertex stands off the chord between the points `L/2` before and after
  it by more than `0.07 L` (a smaller jag is noise). Also the vertices
  where the number of boundary edges is not 2, those on a non-manifold
  edge and the ends of [patch](/guide/advanced/patches) boundaries.
- **The others slide.** A rim edge splits at the point of the input rim
  halfway between its ends, and collapses to it; the relaxation moves a
  rim vertex halfway between its two neighbours along the rim. An edge
  from the rim to the interior collapses onto its rim end.
- **The bound works both ways.** A change is refused when an input rim
  vertex would end farther than `0.07 L` from the new rim.
- **Good facets along the rim.** The flips aim at valence 4 there and
  never join two rim vertices across the surface, and no collapse may
  leave a facet less than 10 % of its area vector.

A flat plate with a round hole, remeshed about three times coarser:

<<< @/examples/snippets/fig_ref_isotropic_remesh_open-open.f90

<<< @/examples/output/figref-isotropic-remesh-open.ansi{ansi}

![left, a square plate with a round hole, its facets thin and crowded around the hole; right, the same plate after isotropic_remesh with even triangles about three times larger; the rims, drawn in ember, are the same square and the same circle, now a polygon of 17 chords](../../examples/images/ref-isotropic-remesh-open.svg){.fossil-figure}

The sides and the corners are exact. The hole becomes a polygon with its
vertices on the input circle, so its area is the circle's less the sag of
the chords.

Up to v3.4.0 the boundary retreated at every iteration, with
`REM_STATUS_OK`: the relaxation pulled a rim vertex towards its facets,
all on one side, and the collapse merged it with an interior vertex at
their midpoint. The error bound did not see it, because it measures the
result against the input and not the reverse. A flat unit square of 800
facets kept 0.77 of its area after 2 iterations at its own spacing and
0.18 after 10; at three times its spacing, 0.004 after 10. The bunny's
input lay up to 3.2 L from the result after 5 iterations, and lies within
0.23 L now. Closed surfaces are not affected, and `preserve_features`
gives the same remesh as before.

## API

```fortran
call surface%isotropic_remesh(target_length, iterations, preserve_features, status)
   real(R8P),    intent(in), optional :: target_length     ! ≤ 0 → median input edge
   integer(I4P), intent(in), optional :: iterations        ! default 5
   logical,      intent(in), optional :: preserve_features ! default .false.
   integer(I4P), intent(out), optional :: status
```

- **`target_length`**: desired uniform edge length. Pass `≤ 0` (or
  omit) to use the input's *median* edge length — a remesh at the
  input's scale that evens the distribution (on an input with a long
  tail of long edges, such as the dragon below, the splits outnumber
  the collapses and the facet count grows). Pass a smaller
  value to densify, larger to coarsen (on the sphere of the
  [Example](#example), `L = 0.4` takes 2312 facets to 332 in 3
  iterations; the error bound stops a coarsening the curvature cannot
  carry: `L = 0.8` and `L = 1.2` stop at 296 facets, edges up to 0.60
  and 0.69, volume 3.94 and 3.93 of 4.15).
- **`iterations`**: outer-loop count. Default `5`. Convergence is
  typically visible after 3 passes; further iterations smooth the edge-
  length distribution further and cost a little volume each on curved
  bodies (see Limitations).
- **`preserve_features`**: lock vertices on edges with dihedral > 30°
  (straight runs of them move along their line, see feature preservation).
  **Essential for mechanical CAD inputs**; should usually be `.true.`
  on anything that isn't an organic shape.

Mutates `self` in place.

## Example

The cookbook's
[Remesh to a uniform edge length](/manual/cookbook#remesh-to-a-uniform-edge-length)
remeshes the cube once. Here, what `preserve_features` changes on it,
then a curved body watched one iteration at a time.

The unit cube (`cube-01.stl`, edges 0.5 and 0.71) remeshed to
`L = 0.2`, without and with feature preservation:

<<< @/examples/snippets/ref_isotropic_remesh-cube.f90

A unit sphere by [marching cubes](/guide/advanced/marching-cubes) on 25³
samples, whose edges range over an order of magnitude, remeshed to
`L = 0.1` by three calls of one iteration each (the state carries over
from call to call), then measured against the input by the certified
[Hausdorff distance](/guide/advanced/surface-deviation):

<<< @/examples/snippets/ref_isotropic_remesh-sphere.f90

<<< @/examples/output/ref_isotropic_remesh.ansi{ansi}

- **Features off.** Nothing locks the vertices of the cube's edges and
  corners, but the error bound refuses the changes that move a facet more
  than 0.07 L = 0.014 off the cube: the edges are chamfered only that
  much. Area 5.734 and volume 0.980 instead of 6 and 1 (4.833 and 0.872
  before [issue #91](https://github.com/szaghi/FOSSIL/issues/91)).
- **Features on.** The 12 edges (dihedral 90°, above 30°) are locked
  to their lines and the 8 corners fixed: area and volume stay 6 and 1 to
  the printed digits. The edges are straight runs, so their vertices
  collapse and slide along them: 338 facets, edges 0.146 to 0.264 for a
  window of 0.16 to 0.267 (406 facets, edges 0.095 to 0.335, when every
  crease vertex was frozen at the spacing of its splits, before roadmap
  #92 WP5).
- **Sphere.** The splits raise the facet count from 2312 to 3762, then
  the collapses bring it down to 2842; the shortest edge rises from
  0.0173 to 0.058, the longest falls from 0.20 to 0.14. Each iteration
  costs volume: 0.27 %, 0.24 %, 0.14 % (see
  [Known limitations](#known-limitations)). The remeshed surface is
  within 0.0103 of the input.

## Dragon remesh — visual reference

Input dragon (`dragon.stl`, 6588 facets; the 69k-facet bunny is too heavy
for an inline figure), its tessellation mixing long slivers and small
triangles:

![the dragon as loaded, 6588 facets, a mix of long slivers and small triangles: per-facet edge median 0.462, standard deviation 0.389](../../examples/images/ref-remesh-dragon-input.svg){.fossil-figure}

After 3 iterations of `isotropic_remesh` at the default target (the
median input edge):

![the same dragon after 3 iterations of isotropic_remesh at the default target: 11036 facets, edge median 0.409, standard deviation 0.102](../../examples/images/ref-remesh-dragon-output.svg){.fossil-figure}

The silhouette is preserved; the per-facet edge-length distribution
tightens (standard deviation 0.389 → 0.102, 3.8×) and its median stays
near `L` (0.462 → 0.409). Remeshing isn't decimation, but neither does
it keep the facet count: the dragon's edges have a long tail above the
median (5 % are longer than 1.32, 2.9× the median), every edge above
`4L/3` is split, and the count grows (6588 → 11036), while the edges
below `4L/5` collapse where the error bound allows it. The thin features
(horns, claws) keep their short edges: a collapse there would move the
surface more than 0.07 L. The area falls by 4.9 % (742 → 706), the
volume by 0.3 % (before
[issue #91](https://github.com/szaghi/FOSSIL/issues/91): 7730 facets,
standard deviation 0.091, area −14 %, volume −2.1 %).

## Known limitations

- **Volume loss on curved bodies.** The vertices lie on the input, the
  facets between them are chords: on a convex region they lie inside, by
  about `L² / (8 R)` along an edge of a region of radius `R`. The
  marching-cubes sphere of the [Example](#example) loses 0.27 %, 0.24 %
  and 0.14 % of its volume in its first three iterations at `L = 0.1`.
  The relaxation is tangential, so this is the chords' share, not an
  inward pull (the full Laplacian of the releases before
  [issue #91](https://github.com/szaghi/FOSSIL/issues/91) lost 0.30 %,
  0.25 % and 0.15 % on this sphere, so it was the chords there too).
- **Feature preservation uses a hard 30° dihedral cutoff.** Edges below
  the threshold get smoothed even if they were intended as features
  (subtle creases on a fillet). The cutoff isn't user-tunable in the
  current API; if your input has sub-30° features that must survive,
  pre-sharpen them by inserting a tiny fillet before remeshing.
- **`target_length` is a guideline, not a contract.** The split (`>
  4L/3`) and collapse (`< 4L/5`) thresholds let edges in `[0.8L,
  1.33L]` survive untouched. Ratio fixed in the literature; not a
  parameter.
- **Connectivity is rebuilt every pass**, not incrementally maintained.
  Per-pass cost is `O(N log N)` instead of `O(δ_changed)`. Five
  iterations at the median edge take 1.7 s on the dragon (6588 facets),
  7.9 s on the fine dragon (24 318) and 15 s on the bunny (69 451), on
  one core of a Core i9-13900KF. For million-facet meshes consider
  fewer iterations.
- **Corners and jags of an open rim keep their edges.** Two corners of
  a rim are never merged, so a rim with teeth larger than about the
  error bound keeps them, short edges included: on the ragged scan holes
  of the bunny 48 % of the rim edges are in the band after 5 iterations,
  94 % of all edges. With `preserve_features` a curved rim keeps every
  vertex (only its straight runs coarsen).
- **Volume drift compounds across iterations and calls.** It shrinks per
  iteration (see the first item) but does not stop: verify it with
  `surface%get_volume()` before and after. Do not use the remesh in
  volume-critical pipelines without an explicit post-remesh
  volume-restoration pass.
- **A target near the size of the body.** The error bound keeps the
  body, not the target: `cube-01.stl` at `L = 1` without
  `preserve_features` keeps its 48 facets in one call of 3 iterations,
  area 5.503 and volume 0.949 (the collapses that would merge its corners
  are refused); the sphere above stops at 296 facets for any `L` from 0.8
  up. Each call bounds the error against its own input, so repeated calls
  add up: three calls of one iteration leave the cube at 40 facets, volume
  0.823. Before [issue #91](https://github.com/szaghi/FOSSIL/issues/91)
  the cube collapsed to a flat tetrahedron (volume 4e-4). With
  `preserve_features` the corners are fixed and the edges keep their
  lines: the edge midpoints collapse onto the corners, one segment per
  cube edge, 20 facets, area 6, volume 1 (36 before roadmap #92 WP5).
- **The error bound trades coarsening for fidelity.** Where the
  curvature radius is below about `1.8 L` (the sagitta of an edge `L` is
  then above `0.07 L`) the collapses stop short of the target: the dragon
  at its median edge keeps 11036 facets, at `L = 1.5` 2302 (1398 without
  the bound). `REMESH_ERROR_TOL` is a named constant of `fossil_remesh`,
  not an argument.
- **Locked vertices do not collapse into each other.** Edges between two
  locked vertices (on a curved crease or a patch boundary) keep their
  length: the bracket of [tutorial 12](/manual/tutorial/12-geometry)
  keeps its 0.0038 edges at the rims. Only the straight crease runs
  coarsen, and their ends (corners) stay. A dirty input keeps short edges where its
  non-manifold edges block the collapses: the dragon at `L = 1.5`
  goes from 6588 to 2302 facets, with edges of 2e-4 left.
- Before [issue #79](https://github.com/szaghi/FOSSIL/issues/79) the
  collapse pass did not coarsen: its 1-ring check counted the apexes of
  the edge's own facets, so it rejected almost every collapse on a
  closed mesh. `fossil_test_remesh_coarsen` guards the fix.

## See also

- [`decimate`](/guide/api/surface-stl-object) (facet count
  reduction; complementary primitive).
- [`statistics`](/guide/api/surface-stl-object#statistics) — print
  edge-length distribution before and after to verify the remesh
  worked.
- The [§1.7 implementation issue](https://github.com/szaghi/FOSSIL/issues/18)
  has the full multi-commit history and design notes (rectangular vs.
  packed connectivity, the heap-corruption pivot, the relax-bias
  diagnosis).

## References

- Botsch & Kobbelt, *A Remeshing Approach to Multiresolution Modeling*,
  Symposium on Geometry Processing 2004. The four-pass pipeline and the
  tangential relaxation.
- Dunyach, Vanderhaeghe, Barthe & Botsch, *Adaptive Remeshing for
  Real-Time Mesh Deformation*, Eurographics 2013 short papers. Remeshing
  operations bounded by the approximation error.
- Botsch et al., *Polygon Mesh Processing*, AK Peters 2010, Chapter 6.
  Textbook treatment with implementation guidance.
- Alliez, Cohen-Steiner, Devillers, Lévy, & Desbrun, *Anisotropic
  Polygonal Remeshing*, SIGGRAPH 2003. The anisotropic
  generalization (out of FOSSIL scope; for surfaces with directional
  feature preservation requirements).
