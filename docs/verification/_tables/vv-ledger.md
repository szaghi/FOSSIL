| Pillar | Benchmark & Oracle | Regime | $p_{\text{th}}$ | $\hat{p} \pm \sigma_{\hat{p}}$ | $R_{\text{asymp}}$ | Finest Error / $\mathrm{GCI}_{21}$ | Floor / Coverage |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| AMOS `AM1a` | Posed ellipsoid foot sag vs `amos_levelset_ellipsoid` | Code VV | $2.0$ | $2.04 \pm 0.01$ | $1.001$ | `5.90e-04` | $U_{\text{floor}} = $ `2.66e-15` |
| AMOS `AM1a` | Posed ellipsoid Weingarten $(\kappa_1, \kappa_2)$ (`build_curvature`) | Code VV | $2.0$ | $2.08 \pm 0.04$ | $1.056$ | `5.86e-03` | $U_{\text{floor}} = $ `2.66e-15` |
| AMOS `AM1b` | Posed ellipsoid 3-D `cut_cells_3d` solid volume | Code VV | $2.0$ | $1.96 \pm 0.01$ | $0.987$ | `2.16e-03` | $U_{\text{floor}} = $ `2.66e-15` |
| AMOS `AM1c` | `fd_closure_3d` exact-sphere `amos_mms_ns_ib` no-slip ($m = 3$) | Code VV | $4.0$ | $3.74 \pm 0.20$ | $0.754$ | `5.42e-06` | $U_{\text{floor}} = $ `1.15e-14` |
| AMOS `AM1c` | `fd_closure_3d` faceted $h_s = c\,h$ no-slip vs adiabatic ($m = 3$) | Code VV | $2.0 / 3.0$ | $1.81 \pm 0.10$ / $2.92 \pm 0.01$ | $0.869$ | `1.34e-03` | Planar sag cap / $\phi^2$ cancel |
| AMOS `AM1c` | `fd_closure_3d` tilted $M_\infty=2.0$ Sutherland Clenshaw BL ($m = 3$) | Code VV | $4.0$ | $3.99 \pm 0.00$ | $0.997$ | `8.21e-11` | $U_{\text{ref}} = $ `2.50e-14` |
| AMOS `AM2a` | Sphere viscous+bulk drag $C_{dv}$ (`integrate_loads` $q = 3$) | Code VV | $2.0$ | $2.01 \pm 0.00$ | $1.003$ | `2.99e-04` | Exact closed-form $S^2$ load |
| AMOS `AM2b` | Posed ellipsoid 4-grid Roache GCI ($C_{dv}$, FD Dunavant $q = 3$) | Solution VV | $2.0$ | $1.99 \pm 0.01$ | $0.988$ | $\mathrm{GCI}_{21} = $ `3.76e-04` | Reference-free FD/FV cross-check |
| AMOS `AM2b` | Sphere 4-grid Roache GCI ($C_{dp}$, FV `cut_loads_3d`) | Solution VV | $2.0$ | $1.98 \pm 0.03$ | $0.972$ | $\mathrm{GCI}_{21} = $ `4.05e-04` | $\mathrm{GCI}_{21} / E_{\text{true}} = 1.25$ |
| Internal | 2-D exact-geometry trigonometric `fd_closure_2d` ($m = 3$) | Code VV | $4.0$ | $3.91 \pm 0.18$ | $1.279$ | `1.02e-07` | $U_{\text{floor}} = $ `6.00e-15` |
| Internal | 3-D `cut_loads_3d` + `cut_walls_gyration` hydrostatic moment | Contract | exact | machine floor | - | `7.33e-15` | Neumaier + exact fan 2nd moments |
| AMOS `AM3` | RTX 4070 OpenACC (`openacc_cc89`) device twins + fused AMOS kernels | Contract | bitwise | `0` mismatches | - | `0` ULP | `21271` items (`-Mnofma`) |
