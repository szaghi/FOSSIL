<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)"  srcset="docs/public/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="docs/public/logo.svg">
  <img src="docs/public/logo.svg" alt="FOSSIL, an ammonite in one brush stroke with its septa, on an AMR ground" width="320">
</picture>

#### *The geometry of complex bodies for simulation codes, in pure Fortran*

### **FO**rtran **S**urfaces, **S**olids, **I**mmersed boundaries and **L**evel sets

> Surfaces and 2-D curves read, repaired, processed and measured; signed distances and level sets; immersed-boundary
> queries and AMR tagging; exact cut cells and their solver support; curvilinear blocks, overset assembly and
> body-fitted grids; moving bodies and collision; on the CPU or bit-exact on the GPU.

[![Version](https://img.shields.io/github/v/release/szaghi/FOSSIL?label=version)](https://github.com/szaghi/FOSSIL/releases)
[![CI](https://github.com/szaghi/FOSSIL/actions/workflows/ci.yml/badge.svg)](https://github.com/szaghi/FOSSIL/actions/workflows/ci.yml)
[![Fortran](https://img.shields.io/badge/Fortran-modern-734f96?logo=fortran&logoColor=white)](https://fortran-lang.org/)
[![License: GPL v3](https://img.shields.io/badge/license-GPL%20v3-blue)](LICENSE.gpl3.md)
[![License: BSD-2](https://img.shields.io/badge/license-BSD--2--Clause-blue)](LICENSE.bsd-2.md)
[![License: BSD-3](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE.bsd-3.md)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE.mit.md)

<div>
<table>
<tr>
<td><b>🩹 Read and repair</b><br><sub>STL in ASCII or binary, the format detected, NaN and Inf rejected with a status; <code>analyze</code> gives the box, volume, centroid, connectivity, shells and bodies. <code>sanitize</code> removes slivers and duplicates, closes gaps and orients the normals outward; <code>fill_holes</code> patches and fairs the holes left. <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/01-first-surface">First surface</a> · <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/02-repair">Repair</a></sub></td>
<td><b>🛠️ Geometry processing and analysis</b><br><sub>Exact booleans and self-intersections, decimation, isotropic remeshing, smoothing, alpha wrapping, marching cubes, segmentation; mass properties, certified deviation and Hausdorff distance, feature edges, local thickness and gaps, curvature, named patches. <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/12-geometry">Processing and analysis</a></sub></td>
</tr>
<tr>
<td><b>📏 Signed distance and level sets</b><br><sub>The closest facet on a SAH BVH, bit-exact against brute force; four sign algorithms, the fast winding number for surfaces with holes. A signed-distance field on a stretched grid: exact narrow band, flood-fill signs, fast sweeping, an eikonal diagnostic. <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/04-distance">Distance</a> · <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/06-distance-field">Distance fields</a></sub></td>
<td><b>〰️ 2-D curves</b><br><sub>Closed and open polylines for quadtree solvers, with the same queries as the surfaces; sections of any STL by a grid plane. <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/07-curves">Curves</a></sub></td>
</tr>
<tr>
<td><b>🎯 Immersed boundaries and AMR tagging</b><br><sub>Per point: closest point, feature, pseudo-normal and body; image points and probes; wall distance with cutoff; wall curvature. Blocks and cells classified as cut, near, inside or outside from the tree alone; signed tag bands on a block. <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/08-ib-queries">IB queries</a> · <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/09-amr-tagging">AMR tagging</a></sub></td>
<td><b>🧱 Exact cut cells</b><br><sub>Grid-line crossings decided by exact predicates; 2-D and 3-D fluid fractions, apertures and fluid pieces with their own volumes; for the solver, links between pieces, state- and flux-redistribution neighbourhoods, merge targets, moments, quadrature rules and coarse levels. <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/10-cut-cells">Cut cells</a> · <a href="https://szaghi.github.io/FOSSIL/guide/advanced/cut-solver">Solver support</a></sub></td>
</tr>
<tr>
<td><b>🔄 Moving bodies and collision</b><br><sub>Body-frame queries without a rebuild, an O(N) tree refit, the exact swept volumes of a time step; body-body distance with the closest pair, the time of first contact by conservative advancement, with no tunnelling, the first impact among many bodies. <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/11-moving-bodies">Moving bodies</a> · <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/14-contact">Contact</a></sub></td>
<td><b>🔗 Blocks, overset and body-fitted grids</b><br><sub>Curvilinear blocks: topology detection, certified cell validity, point location by tree or stencil walk, interpolation stencils, quality. Overset holes by winding number, hole map or X-rays; donors with their quality; explicit or implicit classification, orphans by cause. Projection constrained to patches, feature curves and corners; 2-D hyperbolic extrusion; a wall-spacing report with y1+. <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/13-blocks-overset">Blocks and overset</a> · <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/15-body-fitted">Body-fitted grids</a></sub></td>
</tr>
<tr>
<td><b>🚀 On the GPU, bit for bit</b><br><sub>OpenACC kernels shared with the CPU path: distances, rich queries, tagging and posed queries equal the CPU results bit for bit. <a href="https://szaghi.github.io/FOSSIL/manual/tutorial/16-gpu">GPU</a></sub></td>
<td><b>🆓 Free and portable</b><br><sub>Pure Fortran 2003+, no C; gfortran, ifx, nvfortran; FoBiS or fpm; GPLv3, BSD or MIT. <a href="https://szaghi.github.io/FOSSIL/guide/installation">Installation</a></sub></td>
</tr>
</table>
</div>

<!-- gallery:start -->

<table>
<tr>
<td width="33%"><a href="https://szaghi.github.io/FOSSIL/manual/tutorial/11-moving-bodies"><img src="docs/examples/images/airfoil-cut-cells.svg" alt="animation: the exact cut cells of a NACA 0012 section pitching and translating through a 48 by 24 grid, each cell shaded by its solid fraction"></a><br><sub><b>Moving cut cells</b>: a pitching NACA 0012 section, its exact cut cells in every frame</sub></td>
<td width="33%"><a href="https://szaghi.github.io/FOSSIL/manual/tutorial/02-repair"><img src="docs/examples/images/anim-holes.svg" alt="Repair dirty meshes: holes closed one by one by fill_holes, refined and faired"></a><br><sub><b>Repair dirty meshes</b>: holes closed one by one by fill_holes, refined and faired</sub></td>
<td width="33%"><a href="https://szaghi.github.io/FOSSIL/guide/advanced/overset"><img src="docs/examples/images/anim-overset.svg" alt="animation: an O-grid around a cylinder crossing a Cartesian background, its holes, receptors and orphans recomputed in every frame"></a><br><sub><b>Overset assembly</b>: a moving O-grid's holes, receptors and orphans, every frame</sub></td>
</tr>
</table>

<!-- gallery:end -->

**[Full documentation](https://szaghi.github.io/FOSSIL/)**: [start](https://szaghi.github.io/FOSSIL/guide/) · [tutorial](https://szaghi.github.io/FOSSIL/manual/) · [cookbook](https://szaghi.github.io/FOSSIL/manual/cookbook) · [reference](https://szaghi.github.io/FOSSIL/guide/features) · [API](https://szaghi.github.io/FOSSIL/api/)

</div>

---

## Quick start

```bash
git clone https://github.com/szaghi/FOSSIL && cd FOSSIL
fobis fetch                    # BeFoR64, FACE, FLAP, FoXy, PENF, StringiFor, VTKFortran, VecFor
fobis build --mode static-gnu  # static/libfossil.a, its modules in static/mod
fobis build --mode tests-gnu && bash scripts/run_tests.sh   # the test programs, in exe/
```

or install the latest release into `~/.local`, usable through pkg-config, in one line (the
[installation page](https://szaghi.github.io/FOSSIL/guide/installation) has its options and the fpm build):

```bash
curl -fsSL https://github.com/szaghi/FOSSIL/releases/latest/download/install.sh | bash
```

as a FoBiS dependency, in the `fobos` of your project (then `fobis fetch && fobis build`):

```ini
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

or as an fpm dependency, in your `fpm.toml`:

```toml
[dependencies]
FOSSIL = { git = "https://github.com/szaghi/FOSSIL", branch = "master" }
```

Load a body, repair it, ask the signed distance of a point, save it (the first runs of the tutorial's chapters 2
and 4):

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

The [tutorial](https://szaghi.github.io/FOSSIL/manual/) puts a body into a simulation grid, chapter by chapter, from
the first surface to the GPU; the [cookbook](https://szaghi.github.io/FOSSIL/manual/cookbook) has a recipe for each "how
do I ...?"; the [reference](https://szaghi.github.io/FOSSIL/guide/features) maps every feature to its page and its
entry points. Every code sample there is part of a program compiled and run to produce the output shown.

## The fossilizer command line

`fossilizer` (`src/app/fossilizer.f90`) wraps the library for the command line: STL analysis and manipulation without
writing Fortran. The library's tests, `src/tests/`, are short programs too: clipping, distance queries, the validity
predicates (`is_watertight`, `is_manifold`, `is_volume`) and the rest.

## Authors

**[Stefano Zaghi](https://github.com/szaghi)** · stefano.zaghi@cnr.it
> *Chief Yak Shaver & Serial Library Resurrector* — wanted a solver to ask an STL file where the wall is, and learned that first the STL file has to be repaired

**[Claude](https://claude.ai)** (Anthropic)
> *Omniscient Code Oracle & Tireless Rubber Duck* — AI pair programmer, responsible for the corner cases of the exact predicates and for running the tests all night so humans don't have to

## License

FOSSIL is available under your choice of license:

| License | SPDX | File |
|---|---|---|
| GNU General Public License v3 | `GPL-3.0-or-later` | [LICENSE.gpl3.md](LICENSE.gpl3.md) |
| BSD 2-Clause | `BSD-2-Clause` | [LICENSE.bsd-2.md](LICENSE.bsd-2.md) |
| BSD 3-Clause | `BSD-3-Clause` | [LICENSE.bsd-3.md](LICENSE.bsd-3.md) |
| MIT | `MIT` | [LICENSE.mit.md](LICENSE.mit.md) |

© [Stefano Zaghi](https://github.com/szaghi)
