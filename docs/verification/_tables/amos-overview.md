| ID | AMOS Module -> FOSSIL Operator | V&V Class | Key Quantitative Result |
| :---: | :--- | :---: | :--- |
| `AM1a` | `amos_levelsets` -> `query_many` + `build_curvature` | Code VV | Posed ellipsoid sag $\hat{p} = $ $2.04 \pm 0.01$, Weingarten $(\kappa_1, \kappa_2)$ $\hat{p} = $ $2.08 \pm 0.04$ |
| `AM1b` | `amos_levelsets` + `amos_gl4` -> `cut_cells_3d(walls=)` | Code VV | Posed ellipsoid solid volume $\hat{p} = $ $1.96 \pm 0.01$ ($E_{\text{fine}} = $ `2.16e-03`) |
| `AM1c` | `amos_mms_ns_ib` + `amos_ode_bl` -> `fd_closure_3d` | Code VV | Exact sphere $m=3$ $\hat{p} = $ $3.74 \pm 0.20$; $M_\infty=2$ Clenshaw BL $m=3$ $\hat{p} = $ $3.99 \pm 0.00$ |
| `AM2a` | `amos_mms_ns_ib_exact_sphere_loads` -> `integrate_loads` / `cut_loads_3d` | Code VV | FD $C_{dv}$ $\hat{p} = $ $2.01 \pm 0.00$, FV $C_{dp}$ $\hat{p} = $ $2.00 \pm 0.00$ |
| `AM2b` | `amos_mms_ns_ib_surface_traction` -> 4-grid posed ellipsoid & sphere | Solution VV | Ellipsoid $C_{dv}$ $\hat{p}_{\text{sol}} = $ $1.99 \pm 0.01$, $\mathrm{GCI}_{21} = $ `3.76e-04` |
| `AM3` | Fused `!$acc parallel loop` + FOSSIL `*_device` (`openacc_cc89`) | GPU Contract | `0` bit mismatches, `0` max ULP across `21271` device items |
