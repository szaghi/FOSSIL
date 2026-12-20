# V&V Executive Ledger

FOSSIL's Verification & Validation documentation separates **oracle provenance** from **epistemological regime** so every observed order of accuracy, discretization uncertainty, and software invariant can be audited at first glance ([Methodology & V&V Scope](./methodology)):

1. **Oracle provenance — External `AMOS` Oracles vs Internal Suite:**
   - **[V&V: AMOS Oracles](./amos) (`AM1`, `AM2`, `AM3`)** cross-verify FOSSIL's 3-D signed-distance, closest-foot, outward-normal, shape-operator principal-curvature (`build_curvature` + `query_many`), 3-D cut-cell (`cut_cells_3d`), finite-difference ghost-closure (`fd_closure_3d`), surface-load (`load_samples_3d` / `integrate_loads` and `cut_loads_3d`), and OpenACC device pipelines against an independent multi-physics analytical and Clenshaw-embedded reference library ([AMOS](https://github.com/szaghi/AMOS)), while keeping `libfossil.{a,so}` completely free of `AMOS` link coupling.
   - **[V&V: Internal Suite](./internal)** synthesizes FOSSIL's 48 standalone Tier-2 analytical and multi-grid validation suites (`src/tests/validation/fossil_val_*.f90`) covering 2-D curves, 3-D SDF/winding numbers, cut-cell moments/SRD/FRD/merging, moving-body Reynolds swept-volume conservation, and curvilinear overset assembly.
2. **V&V epistemology — Code Verification vs Solution Verification vs Validation vs Contracts:**
   - **Code Verification** measures exact discretization error $E(h) = \|q_h - q_{\mathrm{exact}}\|$, log-log ordinary least-squares order $\hat{p} \pm \sigma_{\hat{p}}$, asymptotic-range consistency $R_{\mathrm{asymp}} \to 1$, and clearance above the combined reference/round-off floor $U_{\mathrm{floor}} = U_{\mathrm{ref}} + U_{\mathrm{ro}}(h)$ (`docs/scripts/vv_metrics.py`).
   - **Solution Verification** withholds $q_{\mathrm{exact}}$ and quantifies fine-grid discretization uncertainty via Roache's 4-grid Grid Convergence Index $\mathrm{GCI}_{21}$ ($F_s = 1.25$) on posed triaxial-ellipsoid surface loads where no closed-form surface integral exists, cross-checked between independent finite-difference Dunavant and finite-volume Sutherland–Hodgman paths ([AM2](./amos-ib-loads)).
   - **Physical Validation** (comparing continuum Navier–Stokes/turbulence/ multiphase models against experimental wind-tunnel or flight uncertainty $U_{\mathrm{exp}}$) belongs to full PDE applications consuming FOSSIL, never to a pure computational-geometry library ([scope matrix](./methodology)).
   - **[Software Contracts & Regression](./contracts)** enforce exact Shewchuk/expansion predicates, implicit-point golden signs, certified Hausdorff/CCD branch-and-bound bounds, 64-case piece-map and 28-kernel performance bitwise hashes, `0`-mismatch CPU-vs-OpenACC twin parity, and the `<= 2.0 s` debug-coverage CI gate across 276 Tier-1 programs.

## Quantitative Order & Uncertainty Dashboard

Every point and table entry below is generated programmatically from `fossil_val_amos` CSV outputs by `scripts/run_vv_report.sh` (`vv_metrics.py`, `make_vv_tables.py`, `make_vv_figures.py`):

<img class="light-only" src="/verification/vv-ledger-light.png" alt="Executive V&V ledger comparing observed vs design order of accuracy across AMOS external oracles and internal verification benchmarks, alongside 4-grid Roache GCI uncertainty coverage"><img class="dark-only" src="/verification/vv-ledger-dark.png" alt="Executive V&V ledger comparing observed vs design order of accuracy across AMOS external oracles and internal verification benchmarks, alongside 4-grid Roache GCI uncertainty coverage">

<!--@include: ./_tables/vv-ledger.md-->

## Practical Implications for Solver Integrators

- **Planar-facet geometry caps curved Dirichlet ghost closures at $O(h_s^2)$, whereas the closure machinery itself reaches $O(h^{m+1})$ up to fourth order.** When `fd_closure_3d` is fed exact analytical wall projections on `amos_mms_ns_ib` or exact planar walls on the 3-D-tilted $M_\infty = 2.0$ Sutherland Clenshaw boundary layer (`amos_ode_bl`), $m \in \{1, 2, 3\}$ probes achieve $\hat{p} \approx 2.0, 3.0, 4.0$ down to $10^{-11}$. On a triangulated curved surface refined alongside the grid ($h_s = c\,h$), planar facet sag $s = O(h_s^2 / R)$ caps no-slip and isothermal Dirichlet closures at second order ($\hat{p} \approx 1.81\text{--}2.00$), while quadratic-adiabatic fields ($T - T_w \propto \phi^2$) cancel the leading sag term and superconverge at $\hat{p} = 2.92 \pm 0.01$ ([AM1](./amos-geometry-closure)).
- **Independent FD (`integrate_loads`) and FV (`cut_loads_3d`) surface-load paths cross-validate well inside Roache $\mathrm{GCI}_{21}$.** On the posed triaxial ellipsoid (`0.55 x 0.42 x 0.33`), 6-point Dunavant facet quadrature and Sutherland–Hodgman cut-cell wall centroids agree to $|\Delta_{\text{FD-FV}}| \le 4.4 \times 10^{-5}$ ($C_{dp}$) and $1.4 \times 10^{-7}$ ($C_{dv}$), an order of magnitude tighter than the 4-grid discretization uncertainty $\mathrm{GCI}_{21} \approx 3.8\text{--}4.5 \times 10^{-4}$ ([AM2](./amos-ib-loads)).
- **Host and OpenACC GPU paths agree bit-for-bit (`0` mismatches, `0` ULP) when FMA contraction is disabled symmetrically.** Compiling `gfortran` with `-ffp-contract=off` and `nvfortran 26.9` with `-gpu=cc89,nofma -Mnofma` preserves exact IEEE-754 parity across `query_many_device`, `fd_closure_3d(device=.true.)`, `cut_cells_3d_device(walls=)`, `load_samples_3d(device=.true.)`, `integrate_loads(device=.true.)`, and fused `!$acc parallel loop` evaluation of `AMOS` `!$acc routine seq` kernels ([Contracts & GPU Parity](./contracts)).

## Navigation Across the Four V&V Pillars

| Pillar | Scope | Pages |
| :--- | :--- | :--- |
| **1. Executive Ledger** | Global order/uncertainty dashboard, epistemological boundaries, OLS & Roache GCI formulas | [Executive Ledger](./) · [Methodology & Scope](./methodology) |
| **2. AMOS Oracles** | External multi-physics level-set, curved Navier–Stokes MMS, and supersonic Clenshaw BL verification | [AMOS Overview](./amos) · [AM1 Geometry & Closures](./amos-geometry-closure) · [AM2 IB Loads & Roache GCI](./amos-ib-loads) |
| **3. Internal Suite** | Standalone 2-D/3-D analytical convergence and conservation suites (`48` Tier-2 programs) | [Internal Analytical & Validation Suite](./internal) |
| **4. Contracts & Regression** | Exact predicates, golden signs, certified Hausdorff/CCD bounds, bitwise hashes, GPU twins, CI budgets | [Contracts, Goldens, GPU & CI Gates](./contracts) |
