# AM2: 3-D Viscous/Heat IB Surface Loads & Roache GCI

Case `AM2` verifies FOSSIL's two independent 3-D wall-integration architectures — the **finite-difference facet-sample path** (`load_samples_3d` + `integrate_loads`, Neumaier-compensated barycentric rules of orders $q \in \{1, 2, 3\}$ up to 6-point degree-4 Dunavant quadrature) and the **finite-volume cut-cell wall path** (`cut_cells_3d(walls=)` + `cut_loads_3d`, Neumaier-compensated Sutherland–Hodgman clipped cell–facet polygons) — under full 3-D compressible viscous, bulk-viscous, and heat-transfer tractions from `amos_mms_ns_ib_surface_traction`:

$$
\mathbf{F} = \int_\Gamma \left(-p\,\mathbf{n} + \boldsymbol{\tau}\cdot\mathbf{n}\right)\,\mathrm{d}A, \qquad \boldsymbol{\tau} = \mu(T)\!\left(\nabla\mathbf{u} + \nabla\mathbf{u}^T - \frac{2}{3}(\nabla\cdot\mathbf{u})\mathbf{I}\right) + \zeta_b(\nabla\cdot\mathbf{u})\mathbf{I},
$$

with Sutherland dynamic viscosity $\mu(T)$, bulk viscosity $\zeta_b = 4 \times 10^{-3}$, isothermal wall $T_w = 1.25$, and dimensionless coefficients

$$
C_{dp} = \frac{F_{p,x}}{\tfrac{1}{2}\pi R_{\text{eff}}^2}, \qquad C_{dv} = \frac{F_{v,x}}{\tfrac{1}{2}\pi R_{\text{eff}}^2}, \qquad \mathrm{Nu}_{\text{surf}} = \frac{1}{2\pi R_{\text{eff}} T_w}\int_\Gamma (\nabla T \cdot \mathbf{n})\,\mathrm{d}A.
$$

<img class="light-only" src="/verification/amos-ib-loads-light.png" alt="Code Verification of 3-D sphere compressible viscous and heat-transfer surface loads against AMOS exact sphere loads alongside 4-grid non-tautological Roache GCI Solution Verification on a posed triaxial ellipsoid"><img class="dark-only" src="/verification/amos-ib-loads-dark.png" alt="Code Verification of 3-D sphere compressible viscous and heat-transfer surface loads against AMOS exact sphere loads alongside 4-grid non-tautological Roache GCI Solution Verification on a posed triaxial ellipsoid">

## `AM2a`: Code Verification on the Sphere (`amos_mms_ns_ib_exact_sphere_loads`)

On a sphere ($a = b = c = R = 0.45$), `AMOS` provides exact analytical surface integrals (`amos_mms_ns_ib_exact_sphere_loads`): at $t = 0.37$, $C_{dp,\text{AMOS}} = 0.1527725$, $C_{dv,\text{AMOS}} = 0.2618756$, and $\mathrm{Nu}_{\text{AMOS}} = 0.1629573$. Refining icosphere subdivisions $2 \dots 5$ ($320 \dots 20\,480$ facets) paired with $8^3 \dots 64^3$ cut-cell grids ($1\,106 \dots 72\,938$ clipped wall polygons) confirms clean second-order planar-facet convergence ($\hat{p} = 2.01 \pm 0.00$, $R_{\text{asymp}} \approx 1.003$) across every rule order and both FD/FV pipelines:

<!--@include: ./_tables/amos-loads-codevv.md-->

## `AM2b`: 4-Grid Non-Tautological Solution Verification (`solution_vv`)

On an arbitrarily posed triaxial ellipsoid (`a = 0.55, b = 0.42, c = 0.33`, rotated by `0.38 rad` about `[0.7, -1.1, 0.9]` and translated by `[0.06, -0.05, 0.03]`), `amos_mms_ns_ib_exact_sphere_loads` has **no closed-form algebraic expression**. We therefore execute a 4-grid ($r = 2$) reference-free Solution-Verification study (`docs/scripts/vv_metrics.py:solution_vv`):

1. **Reference-free Roache $\mathrm{GCI}_{21}$ on the posed ellipsoid:** Across 4 refinement levels ($320 \to 1\,280 \to 5\,120 \to 20\,480$ facets paired with $8^3 \to 16^3 \to 32^3 \to 64^3$ cut-cell grids), both FD (`integrate_loads`, $q = 3$) and FV (`cut_loads_3d`) independently yield $\hat{p}_{\text{sol}} = 1.99 \pm 0.01$ and $R_{\text{asymp}} \in [0.988, 0.999]$, bounding finest-grid discretization uncertainty at $\mathrm{GCI}_{21} \approx 3.8 \times 10^{-4}\text{--}4.5 \times 10^{-4}$.
2. **Independent FD-vs-FV cross-discrepancy check:** On the finest level, the discrepancy $|\Delta_{\text{FD-FV}}| / |Q_{\text{FD}}|$ between Dunavant facet quadrature and Sutherland–Hodgman cut-cell wall integration is `4.37e-05` ($C_{dp}$), `1.44e-07` ($C_{dv}$), and `9.30e-07` ($\mathrm{Nu}_{\text{surf}}$) — strictly inside the conservative Roache $\mathrm{GCI}_{21}$ band by $1\text{--}3$ orders of magnitude.
3. ***A posteriori* exact coverage audit on the sphere:** Running the identical reference-free 4-grid estimator on the sphere and comparing $\mathrm{GCI}_{21}$ against the withheld `AMOS` analytical truth yields $\mathrm{GCI}_{21} / E_{\text{true}} = 1.25\text{--}1.26$, matching Roache's safety factor $F_s = 1.25$ to two decimal places.

<!--@include: ./_tables/amos-loads-solvv.md-->
