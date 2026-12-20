# AMOS External-Oracle Suite Overview

[AMOS](https://github.com/szaghi/AMOS) (*Analytical and Manufactured Oracles for Solvers*) provides external, machine-precision Fortran 2018 / OpenACC PDE and differential-geometry truth generators authored independently of FOSSIL's surface, BVH, cut-cell, and immersed-boundary implementations.

## Architectural Separation (`libfossil` Purity)

> [!IMPORTANT]
> `AMOS` is wired **exclusively as a test and validation dependency** (`[dependencies]` + `$EXDIRS` in `fobos`, `[dev-dependencies]` in `fpm.toml`). Zero `src/lib/` modules `use amos`, and `nm -A static/libfossil.a | grep -i amos` verifies **0 `AMOS` symbols** inside `libfossil.{a,so}`. Downstream applications linking FOSSIL incur zero transitive build or link coupling to `AMOS`.

```mermaid
flowchart TD
  subgraph AMOS["AMOS External Oracles (Test-Only)"]
    L1["amos_levelsets (Sphere & Triaxial Ellipsoid phi, grad_phi, n)"]
    L2["amos_mms_ns_ib (3-D Curved Compressible Navier-Stokes MMS & Exact Sphere Loads)"]
    L3["amos_ode_bl (15 Clenshaw-Embedded 3-D-Tilted Supersonic Boundary-Layer BVPs)"]
    L4["amos_clenshaw (4-pt Gauss-Legendre Panel Quadrature)"]
  end
  subgraph FOSSIL["FOSSIL Library Operators (Pure Geometry)"]
    F1["query_many / query_many_device + build_curvature"]
    F2["cut_cells_3d / cut_cells_3d_device (alpha, walls)"]
    F3["fd_closure_3d (image-line probes, stencils, ILW)"]
    F4["load_samples_3d + integrate_loads (Dunavant q=1..3)"]
    F5["cut_loads_3d + cut_walls_gyration (Sutherland-Hodgman FV walls)"]
  end
  L1 --> F1
  L1 --> F2
  L4 --> F2
  L2 --> F3
  L3 --> F3
  L2 --> F4
  L2 --> F5
```

## Two-Tier Execution Architecture

To honor FOSSIL's strict `<= 2.0 s` debug-coverage budget per Tier-1 test while still running multi-grid asymptotic convergence and 4-grid Roache GCI studies up to $20\,480$ facets and $64^3$ cut-cell blocks, the integration is split across two programs:

1. **Tier-1 Fast CI Regression (`src/tests/fossil_test_amos.f90`):**
   - Runs on every push under `fobis build --mode tests-gnu-debug --coverage` (`-O0 -g3 -fcheck=all -finit-real=nan -std=f2018 --coverage`);
   - Completes all 52 assertions in **`~0.48 s`** (less than a quarter of the `2.0 s` budget enforced by `scripts/check_test_budgets.sh`);
   - Checks sphere and posed triaxial-ellipsoid SDF/foot/normal/Weingarten curvatures, cut-cell volume and wetted area, 2-level `fd_closure_3d` convergence on `amos_mms_ns_ib` plus rotated $M_\infty = 2.0$ `amos_ode_bl` wall/probe states, FD and FV sphere viscous/heat surface loads, bitwise host-vs-device twin parity, and `device_map_size() == 0` leak freedom.
2. **Tier-2 Multi-Grid V&V & OpenACC GPU Suite (`src/tests/validation/fossil_val_amos.f90`):**
   - Runs on CPU via `fobis build --mode validation-gnu -t fossil_val_amos.f90` and on NVIDIA GPUs via `fobis build --mode tests-nvidia-amos --varset local_nvf`;
   - Emits the CSV datasets consumed by `docs/scripts/make_vv_tables.py` and `docs/scripts/make_vv_figures.py`.

## Summary of `FOSSIL x AMOS` Benchmarks

<!--@include: ./_tables/amos-overview.md-->

## RTX 4070 OpenACC Host-vs-Device & Fused-Kernel Parity (`AM3`)

Every `AMOS` oracle procedure carries `!$acc routine seq`, enabling fused OpenACC GPU verification where FOSSIL computes device-resident wall feet, load sample coordinates, and normal probes (`query_many_device`, `load_samples_3d(device=.true.)`, `fd_closure_3d(device=.true.)`) and hands them directly to `!$acc parallel loop gang vector` device kernels evaluating `amos_levelset_ellipsoid`, `amos_mms_ns_ib_surface_traction`, and `amos_ode_bl_primitive` on an NVIDIA RTX 4070 (`cc89`, `nvfortran 26.9`, `-gpu=cc89,nofma -Mnofma`):

<!--@include: ./_tables/amos-gpu-parity.md-->
