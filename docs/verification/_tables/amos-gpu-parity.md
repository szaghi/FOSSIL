| Backend | Device Kernel / Twin Stage | Items | Bit Mismatches | $\max |\Delta|$ | Max ULP |
| :---: | :--- | ---: | ---: | :---: | ---: |
| `openacc_cc89` | FOSSIL `query_many_device` (posed ellipsoid SDF, foot, normal, $(\kappa_1, \kappa_2)$) | `512` | `0` | `0.00e+00` | `0` |
| `openacc_cc89` | FOSSIL `fd_closure_3d(..., ilw=.true., device=.true.)` (`ib_closure_mismatches`) | `394` | `0` | `0.00e+00` | `0` |
| `openacc_cc89` | FOSSIL `cut_cells_3d_device(..., walls=)` (`alpha`, `wet_area`, `area`, `centroid`) | `4009` | `0` | `0.00e+00` | `0` |
| `openacc_cc89` | FOSSIL `load_samples_3d(device)` + `integrate_loads(device)` (`order = 3`) | `7680` | `0` | `0.00e+00` | `0` |
| `openacc_cc89` | Fused `!$acc parallel loop` + `amos_levelset_ellipsoid` at device feet | `512` | `0` | `0.00e+00` | `0` |
| `openacc_cc89` | Fused `!$acc parallel loop` + `amos_mms_ns_ib_surface_traction` at device samples | `7680` | `0` | `0.00e+00` | `0` |
| `openacc_cc89` | Fused `!$acc parallel loop` + `amos_ode_bl_primitive` ($M_\infty = 2.0$ Clenshaw) | `484` | `0` | `0.00e+00` | `0` |
