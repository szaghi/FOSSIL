---
layout: home

hero:
  name: FOSSIL
  text: The geometry of complex bodies for simulation codes, in pure Fortran
  tagline: "FOrtran Surfaces, Solids, Immersed boundaries and Level sets: Surfaces and 2-D curves read, repaired, processed and measured; signed distances and level sets; immersed-boundary queries and AMR tagging; exact cut cells and their solver support; curvilinear blocks, overset assembly and body-fitted grids; moving bodies and collision; on the CPU or bit-exact on the GPU."
  image:
    light: /logo.svg
    dark: /logo-dark.svg
    alt: FOSSIL (FOrtran Surfaces, Solids, Immersed boundaries and Level sets), an ammonite in one brush stroke with its septa, on an AMR ground
  actions:
    - theme: brand
      text: Quick start
      link: /guide/
    - theme: alt
      text: Tutorial
      link: /manual/tutorial/01-first-surface
    - theme: alt
      text: Cookbook
      link: /manual/cookbook
    - theme: alt
      text: Reference
      link: /guide/features
    - theme: alt
      text: API
      link: /api/
    - theme: alt
      text: View on GitHub
      link: https://github.com/szaghi/FOSSIL

features:
  - icon:
      light: /icons/repair.svg
      dark: /icons/repair-dark.svg
      width: 44
      height: 44
      alt: "a bowl mended along its crack in the seal colour (kintsugi)"
    title: Read and repair
    details: "STL in ASCII or binary, the format detected, NaN and Inf rejected with a status; analyze gives the box, volume, centroid, connectivity, shells and bodies. sanitize removes slivers and duplicates, closes gaps and orients the normals outward; fill_holes patches and fairs the holes left."
    link: /manual/tutorial/01-first-surface
    linkText: First surface
  - icon:
      light: /icons/processing.svg
      dark: /icons/processing-dark.svg
      width: 44
      height: 44
      alt: "a square and a circle overlapping, as in a boolean"
    title: Geometry processing and analysis
    details: "Exact booleans and self-intersections, decimation, isotropic remeshing, smoothing, alpha wrapping, marching cubes, segmentation; mass properties, certified deviation and Hausdorff distance, feature edges, local thickness and gaps, curvature, named patches."
    link: /manual/tutorial/12-geometry
    linkText: Processing and analysis
  - icon:
      light: /icons/distance.svg
      dark: /icons/distance-dark.svg
      width: 44
      height: 44
      alt: "a query point as a ring, the perpendicular stroke to its closest point on a curved wall, and the right-angle mark at the foot"
    title: Signed distance and level sets
    details: "The closest facet on a SAH BVH, bit-exact against brute force; four sign algorithms, the fast winding number for surfaces with holes. A signed-distance field on a stretched grid: exact narrow band, flood-fill signs, fast sweeping, an eikonal diagnostic."
    link: /manual/tutorial/04-distance
    linkText: Distance
  - icon:
      light: /icons/curves.svg
      dark: /icons/curves-dark.svg
      width: 44
      height: 44
      alt: "one closed brush loop, an aerofoil section"
    title: 2-D curves
    details: "Closed and open polylines for quadtree solvers, with the same queries as the surfaces; sections of any STL by a grid plane."
    link: /manual/tutorial/07-curves
    linkText: Curves
  - icon:
      light: /icons/ib.svg
      dark: /icons/ib-dark.svg
      width: 44
      height: 44
      alt: "layered strata cut by the boundary of a body, one point marked on it"
    title: Immersed boundaries and AMR tagging
    details: "Per point: closest point, feature, pseudo-normal and body; image points and probes; wall distance with cutoff; wall curvature. Blocks and cells classified as cut, near, inside or outside from the tree alone; signed tag bands on a block."
    link: /manual/tutorial/08-ib-queries
    linkText: IB queries
  - icon:
      light: /icons/cut-cells.svg
      dark: /icons/cut-cells-dark.svg
      width: 44
      height: 44
      alt: "a grid cell cut by a curve, its solid side hatched"
    title: Exact cut cells
    details: "Grid-line crossings decided by exact predicates; 2-D and 3-D fluid fractions, apertures and fluid pieces with their own volumes; for the solver, links between pieces, state- and flux-redistribution neighbourhoods, merge targets, moments, quadrature rules and coarse levels."
    link: /manual/tutorial/10-cut-cells
    linkText: Cut cells
  - icon:
      light: /icons/moving.svg
      dark: /icons/moving-dark.svg
      width: 44
      height: 44
      alt: "a round body with the trail of its motion"
    title: Moving bodies and collision
    details: "Body-frame queries without a rebuild, an O(N) tree refit, the exact swept volumes of a time step; body-body distance with the closest pair, the time of first contact by conservative advancement, with no tunnelling, the first impact among many bodies."
    link: /manual/tutorial/11-moving-bodies
    linkText: Moving bodies
  - icon:
      light: /icons/overset.svg
      dark: /icons/overset-dark.svg
      width: 44
      height: 44
      alt: "two square grids overlapping, one turned"
    title: Blocks, overset and body-fitted grids
    details: "Curvilinear blocks: topology detection, certified cell validity, point location by tree or stencil walk, interpolation stencils, quality. Overset holes by winding number, hole map or X-rays; donors with their quality; explicit or implicit classification, orphans by cause. Projection constrained to patches, feature curves and corners; 2-D hyperbolic extrusion; a wall-spacing report with y1+."
    link: /manual/tutorial/13-blocks-overset
    linkText: Blocks and overset
  - icon:
      light: /icons/gpu.svg
      dark: /icons/gpu-dark.svg
      width: 44
      height: 44
      alt: "a chip with its pins, the die in the seal colour"
    title: On the GPU, bit for bit
    details: "OpenACC kernels shared with the CPU path: distances, rich queries, tagging and posed queries equal the CPU results bit for bit."
    link: /manual/tutorial/16-gpu
    linkText: GPU
  - icon:
      light: /icons/portable.svg
      dark: /icons/portable-dark.svg
      width: 44
      height: 44
      alt: "a ginkgo leaf, its blade fanned brush presses with a notch"
    title: Free and portable
    details: "Pure Fortran 2003+, no C; gfortran, ifx, nvfortran; FoBiS or fpm; GPLv3, BSD or MIT."
    link: /guide/installation
    linkText: Installation
---

<script setup>
import { VPTeamMembers } from 'vitepress/theme-without-fonts'

const authors = [
  {
    avatar: 'https://github.com/szaghi.png',
    name: 'Stefano Zaghi',
    title: 'Chief Yak Shaver & Serial Library Resurrector',
    desc: 'Wanted a solver to ask an STL file where the wall is, and learned that first the STL file has to be repaired.',
    links: [{ icon: 'github', link: 'https://github.com/szaghi' }],
  },
  {
    avatar: 'https://github.com/anthropics.png',
    name: 'Claude',
    org: 'Anthropic',
    orgLink: 'https://claude.ai',
    title: 'Omniscient Code Oracle & Tireless Rubber Duck',
    desc: "AI pair programmer, responsible for the corner cases of the exact predicates and for running the tests all night so humans don't have to.",
  },
]
</script>

## In a nutshell

Load a body, read what FOSSIL computed about it, save it (the first chapter of the
[tutorial](/manual/tutorial/01-first-surface)):

<<< @/examples/snippets/tut01_first_surface.f90

<<< @/examples/output/tut01.ansi{ansi}

The dragon is neither watertight nor manifold as loaded: [chapter 2](/manual/tutorial/02-repair) repairs it.

## Quick start

Build it from the sources, install the latest release, or add it to the dependencies of your project:

::: code-group

```bash [From the sources]
git clone https://github.com/szaghi/FOSSIL && cd FOSSIL
fobis fetch                    # BeFoR64, FACE, FLAP, FoXy, PENF, StringiFor, VTKFortran, VecFor
fobis build --mode static-gnu  # static/libfossil.a, its modules in static/mod
fobis build --mode tests-gnu && bash scripts/run_tests.sh   # the test programs, in exe/
```

```bash [One-line installer]
# the latest release into ~/.local, usable through pkg-config
curl -fsSL https://github.com/szaghi/FOSSIL/releases/latest/download/install.sh | bash
```

```ini [FoBiS dependency]
[dependencies]
deps_dir   = src/third_party
BeFoR64    = https://github.com/szaghi/BeFoR64 :: branch=master     # FOSSIL's own dependencies:
FACE       = https://github.com/szaghi/FACE :: branch=master        # fobis fetch is not transitive
FLAP       = https://github.com/szaghi/FLAP :: branch=master
FoXy       = https://github.com/szaghi/FoXy :: branch=master
PENF       = https://github.com/szaghi/PENF :: branch=master
StringiFor = https://github.com/szaghi/StringiFor :: branch=master
VTKFortran = https://github.com/szaghi/VTKFortran :: branch=master
VecFor     = https://github.com/szaghi/VecFor :: branch=master
FOSSIL     = https://github.com/szaghi/FOSSIL :: branch=master
```

```toml [fpm dependency]
[dependencies]
FOSSIL = { git = "https://github.com/szaghi/FOSSIL", branch = "master" }
```

:::

Load a body, repair it, ask the signed distance of a point, save it (the first runs of the tutorial's chapters
[2](/manual/tutorial/02-repair) and [4](/manual/tutorial/04-distance)):

```fortran
use fossil, only : surface_stl_object, SIGN_FAST_WINDING_NUMBER
use penf,   only : R8P
use vecfor, only : ez_R8P
type(surface_stl_object) :: surface
real(R8P)                :: d

call surface%load_from_file(file_name='dragon.stl', guess_format=.true.) ! ASCII or binary; analyze runs inside
call surface%sanitize(fill_holes=.true.)                                 ! slivers, duplicates, gaps, normals, holes
d = surface%distance(point=10._R8P * ez_R8P, is_signed=.true., is_square_root=.true., &
                     sign_algorithm=SIGN_FAST_WINDING_NUMBER)            ! negative inside the body
call surface%save_into_file(file_name='dragon-clean.stl')
```

The [tutorial](/manual/) puts a body into a simulation grid, chapter by chapter, from the first surface to the GPU; the
[cookbook](/manual/cookbook) has a recipe for each "how do I ...?"; the [reference](/guide/features) maps every feature
to its page and its entry points; the [installation](/guide/installation) page has the installer's options and the fpm
build. The `fossilizer` command line (`src/app/fossilizer.f90`) wraps the library for STL analysis and manipulation
without writing Fortran.

## Gallery

<!-- gallery:start -->

<div class="fossil-casts">
<img src="./examples/images/airfoil-cut-cells.svg" alt="animation: the exact cut cells of a NACA 0012 section pitching and translating through a 48 by 24 grid, each cell shaded by its solid fraction">
<img src="./examples/images/airfoil-level-sets.svg" alt="animation: iso-distance contours from 0.05 to 0.6 around the same pitching section">
</div>

<p class="fossil-gallery-caption">A NACA 0012 section pitching and translating through a Cartesian grid, every frame computed by FOSSIL: its exact cut cells and the level sets of its signed distance, with the pose passed to the query instead of rebuilding the tree.</p>

<div class="fossil-casts">
<img src="./examples/images/anim-overset.svg" alt="animation: an O-grid around a cylinder crossing a Cartesian background, its holes, receptors and orphans recomputed in every frame">
<img src="./examples/images/anim-hyperbolic.svg" alt="animation: an O-grid marched out of a NACA 0012 section, three layers per frame, up to 24 layers">
</div>

<p class="fossil-gallery-caption">Grids around bodies: an overset assembly recomputed as the cylinder's O-grid moves through the background, with the orphans that appear where it leaves it, and a body-fitted O-grid marched out of the section by hyperbolic extrusion.</p>

<div class="fossil-gallery">
<a class="fossil-card" href="/FOSSIL/manual/tutorial/01-first-surface"><img src="./examples/images/tut01-dragon.svg" alt="STL in, STL out: the dragon loaded, 6588 facets, and the box analyze computes" loading="lazy"><strong>STL in, STL out</strong><span>the dragon loaded, 6588 facets, and the box analyze computes</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/02-repair"><img src="./examples/images/anim-holes.svg" alt="Repair dirty meshes: holes closed one by one by fill_holes, refined and faired" loading="lazy"><strong>Repair dirty meshes</strong><span>holes closed one by one by fill_holes, refined and faired</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/12-geometry"><img src="./examples/images/anim-boolean-csg.svg" alt="Geometry processing: a block drilled nine times, each step checked by an independent boolean" loading="lazy"><strong>Geometry processing</strong><span>a block drilled nine times, each step checked by an independent boolean</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/12-geometry"><img src="./examples/images/anim-deviation.svg" alt="Geometry analysis: a decimation sweep coloured by its certified distance from the original" loading="lazy"><strong>Geometry analysis</strong><span>a decimation sweep coloured by its certified distance from the original</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/04-distance"><img src="./examples/images/tut04-probes.svg" alt="Signed distance: probes and their closest points on the dragon" loading="lazy"><strong>Signed distance</strong><span>probes and their closest points on the dragon</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/06-distance-field"><img src="./examples/images/tut06-field.svg" alt="Level sets: the signed-distance field on a stretched grid" loading="lazy"><strong>Level sets</strong><span>the signed-distance field on a stretched grid</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/07-curves"><img src="./examples/images/tut07-field.svg" alt="2-D curves: a section of the dragon and its 2-D signed distance" loading="lazy"><strong>2-D curves</strong><span>a section of the dragon and its 2-D signed distance</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/08-ib-queries"><img src="./examples/images/tut08-features.svg" alt="Immersed-boundary queries: closest points on a face, an edge or a vertex" loading="lazy"><strong>Immersed-boundary queries</strong><span>closest points on a face, an edge or a vertex</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/09-amr-tagging"><img src="./examples/images/tut09-tags.svg" alt="AMR tagging: cut, inside and outside cells of a block, in signed bands" loading="lazy"><strong>AMR tagging</strong><span>cut, inside and outside cells of a block, in signed bands</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/10-cut-cells"><img src="./examples/images/tut10-cells2d.svg" alt="Exact cut cells: the fluid fraction of the cut cells of a section" loading="lazy"><strong>Exact cut cells</strong><span>the fluid fraction of the cut cells of a section</span></a>
<a class="fossil-card" href="/FOSSIL/guide/advanced/cut-solver"><img src="./examples/images/anim-cut-solver.svg" alt="Cut-cell solver support: the small pieces of a moving ellipse and their merge targets, every frame" loading="lazy"><strong>Cut-cell solver support</strong><span>the small pieces of a moving ellipse and their merge targets, every frame</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/11-moving-bodies"><img src="./examples/images/tut11-swept.svg" alt="Moving bodies: the area a moving section sweeps in a time step" loading="lazy"><strong>Moving bodies</strong><span>the area a moving section sweeps in a time step</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/14-contact"><img src="./examples/images/anim-ccd.svg" alt="Collision detection: conservative advancement to the time of impact: plain bound, 25 steps; directional, 5" loading="lazy"><strong>Collision detection</strong><span>conservative advancement to the time of impact: plain bound, 25 steps; directional, 5</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/13-blocks-overset"><img src="./examples/images/anim-block-walk.svg" alt="Structured blocks: points tracked through an O-grid by stencil walks, across its seam" loading="lazy"><strong>Structured blocks</strong><span>points tracked through an O-grid by stencil walks, across its seam</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/13-blocks-overset"><img src="./examples/images/ck-overset.svg" alt="Overset assembly: an O-grid over a background: the holes, the receptors around them, the O-grid's receptors" loading="lazy"><strong>Overset assembly</strong><span>an O-grid over a background: the holes, the receptors around them, the O-grid's receptors</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/15-body-fitted"><img src="./examples/images/ck-wall-spacing.svg" alt="Body-fitted grids: an O-grid marched out of a NACA 0012 section by hyperbolic extrusion" loading="lazy"><strong>Body-fitted grids</strong><span>an O-grid marched out of a NACA 0012 section by hyperbolic extrusion</span></a>
<a class="fossil-card" href="/FOSSIL/manual/tutorial/16-gpu"><img src="./examples/images/tut16-slice.svg" alt="On the GPU, bit for bit: the device code path on a slice: 0 differences from the host" loading="lazy"><strong>On the GPU, bit for bit</strong><span>the device code path on a slice: 0 differences from the host</span></a>
<a class="fossil-card" href="/FOSSIL/guide/installation"><img src="./examples/images/tour.svg" alt="Free and portable: the tutorial programs, run one after the other" loading="lazy"><strong>Free and portable</strong><span>the tutorial programs, run one after the other</span></a>
</div>

<!-- gallery:end -->

Every figure and every program of the tutorial and of the cookbook is computed and run by
[`scripts/docs_examples.sh`](https://github.com/szaghi/FOSSIL/blob/master/scripts/docs_examples.sh): the outputs above
are captured, not typed.

## Authors

<VPTeamMembers size="medium" :members="authors" />

Contributions are welcome: see the [Contributing](/guide/contributing) page.

## License

FOSSIL is available under your choice of license:

| License | SPDX | File |
|---|---|---|
| GNU General Public License v3 | `GPL-3.0-or-later` | [LICENSE.gpl3.md](https://github.com/szaghi/FOSSIL/blob/master/LICENSE.gpl3.md) |
| BSD 2-Clause | `BSD-2-Clause` | [LICENSE.bsd-2.md](https://github.com/szaghi/FOSSIL/blob/master/LICENSE.bsd-2.md) |
| BSD 3-Clause | `BSD-3-Clause` | [LICENSE.bsd-3.md](https://github.com/szaghi/FOSSIL/blob/master/LICENSE.bsd-3.md) |
| MIT | `MIT` | [LICENSE.mit.md](https://github.com/szaghi/FOSSIL/blob/master/LICENSE.mit.md) |

© [Stefano Zaghi](https://github.com/szaghi)
