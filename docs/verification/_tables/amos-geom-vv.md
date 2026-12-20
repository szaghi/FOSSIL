| Benchmark & Oracle | Norm | Finest $N_f$ | $p_{\text{th}}$ | $\hat{p} \pm \sigma_{\hat{p}}$ | $R_{\text{asymp}}$ | $E(h_{\text{fine}})$ | $U_{\text{floor}}$ |
| :--- | :---: | ---: | :---: | :---: | :---: | :---: | :---: |
| Sphere (`R = 0.45`) signed-distance sag vs `amos_levelset_sphere` | `Linf` | `5120` | $2.0$ | $2.02 \pm 0.01$ | $1.001$ | `5.00e-04` | `2.66e-15` |
| Sphere (`R = 0.45`) outward normal tilt vs `amos_levelset_sphere` | `Linf` | `5120` | $1.0$ | $1.05 \pm 0.02$ | $0.967$ | `4.01e-02` | `2.66e-15` |
| Sphere (`R = 0.45`) principal curvatures $(\kappa_1, \kappa_2)$ vs $1/R$ | `L2` | `5120` | $2.0$ | $2.05 \pm 0.04$ | $1.064$ | `4.71e-03` | `2.66e-15` |
| Posed triaxial ellipsoid (`0.55 x 0.42 x 0.33`) foot sag $|\phi|/|\nabla\phi|$ | `Linf` | `5120` | $2.0$ | $2.04 \pm 0.01$ | $1.001$ | `5.90e-04` | `2.66e-15` |
| Posed triaxial ellipsoid outward normal tilt vs `rotate(pose, n_amos)` | `Linf` | `5120` | $1.0$ | $1.02 \pm 0.19$ | $1.308$ | `6.05e-02` | `2.66e-15` |
| Posed triaxial ellipsoid Weingarten principal curvatures $(\kappa_1, \kappa_2)$ | `L2` | `5120` | $2.0$ | $2.08 \pm 0.04$ | $1.056$ | `5.86e-03` | `2.66e-15` |
| 3-D `cut_cells_3d` posed ellipsoid solid volume vs $\frac{4}{3}\pi a b c$ | `rel_err` | `5120` | $2.0$ | $1.96 \pm 0.01$ | $0.987$ | `2.16e-03` | `2.66e-15` |
| 3-D `cut_cells_3d` posed ellipsoid wetted wall area vs AMOS GL4 integral | `rel_err` | `5120` | $2.0$ | $1.97 \pm 0.01$ | $0.991$ | `1.20e-03` | `2.66e-15` |
