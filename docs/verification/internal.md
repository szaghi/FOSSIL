# Internal Analytical & Validation Suite

Alongside the external [AMOS Oracles](./amos), FOSSIL ships **48 standalone Tier-2 multi-grid validation suites** in `src/tests/validation/` (`fobis build --mode validation-gnu && ./scripts/run_validation.sh`). These suites verify geometric, topological, conservation, and overset operators that have no counterpart in PDE manufactured-solution libraries.

## Programmatic Internal Reference Series

Four canonical internal analytical testbeds are sampled alongside `AMOS` in `scripts/run_vv_report.sh` (`internal-vv.csv`) and processed through `vv_metrics.py`:

<!--@include: ./_tables/internal-vv.md-->

## Catalogue of Tier-2 Validation Suites (`src/tests/validation/`)

### 1. Signed Distance, Winding Numbers & Differential Geometry

| Validation Suite | Primary Verification Target |
| :--- | :--- |
| `fossil_val_sdf` | Multi-grid 2-D/3-D signed-distance and closest-point convergence across spheres, tori, and non-convex bodies |
| `fossil_val_curvature` | 2-ring cubic-jet mean, Gaussian, and shape-operator principal curvatures $(\kappa_1, \kappa_2)$ (`build_curvature`) |
| `fossil_val_winding` | Generalized winding-number sign discrimination on dirty/non-watertight triangle soups |
| `fossil_val_band_queries` | Narrow-band radius-pruned BVH query exactness (`max_distance`, `beyond`) vs unrestricted queries |
| `fossil_val_ties` | Medial-axis and thin-gap secondary foot detection (`ambiguous`, `second_foot_points`) |
| `fossil_val_projection` | Feature-aware point/face/side projection onto CAD-like patch/curve/corner hierarchies |
| `fossil_val_ray` / `fossil_val_probe` | Exact ray–surface intersections and segment-visibility BVH occlusion (`probe_many`) |
| `fossil_val_deviation` / `fossil_val_thickness` | Branch-and-bound Hausdorff surface deviation and ray/medial wall-thickness envelopes |
| `fossil_val_boolean` / `fossil_val_mesh_ops` | Exact-predicate CSG booleans, hole filling, decimation, isotropic remeshing, and Taubin smoothing |

### 2. Cut-Cell Geometry, Moments & Small-Cell Solver Support

| Validation Suite | Primary Verification Target |
| :--- | :--- |
| `fossil_val_cut` / `fossil_val_cut_moments` | 2-D/3-D Sutherland–Hodgman cut-cell volume/face fractions, divergence-theorem closure, and high-order polynomial moments |
| `fossil_val_cut_solver` | Small-cell state/flux redistribution neighborhoods (`SRD`, `FRD`) and acyclic cell-merging graphs (`merge_targets`) |
| `fossil_val_cut_coarsen` | Exact multigrid agglomeration of cut-cell volumes, apertures, and piece graphs (`cut_coarsen_3d/_2d`) |
| `fossil_val_cut_bodies` / `fossil_val_multi_body` | Multi-body posed cut-cell assembly and piece-to-body attribution (`cut_cells_3d_bodies`) |
| `fossil_val_amr_tag` | Hierarchical octree/block AMR box classification (`BOX_CUT`, `BOX_NEAR`, `BOX_INSIDE`, `BOX_OUTSIDE`) |

### 3. Finite-Difference IB Closures, Surface Loads & Field Transfer

| Validation Suite | Primary Verification Target |
| :--- | :--- |
| `fossil_val_fd_closure` | 2-D/3-D image-line Dirichlet & Neumann closures (`exact geometry` $O(h^{m+1})$, `h_s = c h` $O(h^2)$, `h_s frozen` sag floor, rigid wall velocity) |
| `fossil_val_deforming_closure` | Deforming-body per-vertex kinematics and non-rigid wall-velocity interpolation |
| `fossil_val_several_closures` / `fossil_val_several_loads` | Thin-gap multi-body shared-ghost detection, inter-body probe occlusion, and per-body force decomposition |
| `fossil_val_surface_loads` | Machine-precision hydrostatic buoyancy (`cut_walls_gyration`), Kutta–Joukowski lift, and 3-D d'Alembert potential drag |
| `fossil_val_field_transfer` | Conservative and high-order field transfer between background grids, closure probes, load samples, and surface vertices |
| `fossil_val_amos` | External `AMOS` level-set, curved 3-D Navier–Stokes MMS, rotated $M_\infty = 2.0$ Clenshaw BL, 4-grid Roache GCI, and OpenACC parity ([AMOS Suite](./amos)) |

### 4. Moving Bodies, Swept Volumes & Continuous Collision Detection

| Validation Suite | Primary Verification Target |
| :--- | :--- |
| `fossil_val_swept` / `fossil_val_moving_conservation` | Discrete Reynolds transport theorem: space–time swept-face volumes match $\Delta \alpha_{ijk}$ to machine precision under rigid motion |
| `fossil_val_swept_bodies` / `fossil_val_piece_map` | Multi-body swept volumes and topological piece-lineage classification (`TRACK_CONTINUING`, `SPLIT`, `MERGE`, `FRESH`, `DEAD`) |
| `fossil_val_ccd` | Conservative time-of-impact continuous collision detection (`ccd_advance`) with zero missed tunnelling contacts |

### 5. Curvilinear Blocks, Body-Fitted Grids & Overset Assembly

| Validation Suite | Primary Verification Target |
| :--- | :--- |
| `fossil_val_blocks` / `fossil_val_block_report` | Curvilinear block topology detection (`ABUT`, `PERIODIC`, `SINGULAR`), Newton–Raphson donor location, and $y^+$ quality metrics |
| `fossil_val_hyperbolic` | 2-D hyperbolic normal marching grid generation and geometric stretching |
| `fossil_val_overset` / `fossil_val_overset_patch` / `fossil_val_overset_conservative` | Hole cutting (wall cutter, X-ray, flood fill), fringe/orphan classification, and conservative overset patch weights |

## Reproducing the Internal Validation Suite

```bash
# Build all Tier-2 validation programs at -O2 into exe-validation/
fobis build --mode validation-gnu

# Execute the full validation runner
./scripts/run_validation.sh

# Or run targeted benchmarks directly
./exe-validation/fossil_val_fd_closure
./exe-validation/fossil_val_surface_loads
./exe-validation/fossil_val_amos
```
