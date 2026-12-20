| FOSSIL Quadrature Path | Load Integral | Finest Elements | $p_{\text{th}}$ | $\hat{p} \pm \sigma_{\hat{p}}$ | $R_{\text{asymp}}$ | $Q(h_{\text{fine}})$ | $Q_{\text{AMOS}}$ | Rel. Error |
| :--- | :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| FD `integrate_loads` (`order = 1`, centroid) | Pressure drag $C_{dp}$ | `20480` | $2.0$ | $2.01 \pm 0.00$ | $1.003$ | `0.1527266` | `0.1527725` | `3.00e-04` |
| FD `integrate_loads` (`order = 2`, 3-pt rule) | Pressure drag $C_{dp}$ | `20480` | $2.0$ | $2.01 \pm 0.00$ | $1.003$ | `0.1527174` | `0.1527725` | `3.61e-04` |
| FD `integrate_loads` (`order = 3`, Dunavant 6-pt) | Pressure drag $C_{dp}$ | `20480` | $2.0$ | $2.01 \pm 0.00$ | $1.003$ | `0.1527174` | `0.1527725` | `3.61e-04` |
| FD `integrate_loads` (`order = 3`, Dunavant 6-pt) | Viscous + bulk drag $C_{dv}$ | `20480` | $2.0$ | $2.01 \pm 0.00$ | $1.003$ | `0.2617973` | `0.2618756` | `2.99e-04` |
| FD `integrate_loads` (`order = 3`, Dunavant 6-pt) | Surface Nusselt $\mathrm{Nu}_{\text{surf}}$ | `20480` | $2.0$ | $2.01 \pm 0.00$ | $1.003$ | `0.1629086` | `0.1629573` | `2.99e-04` |
| FV `cut_cells_3d(walls=)` + `cut_loads_3d` | Pressure drag $C_{dp}$ | `72938` | $2.0$ | $2.00 \pm 0.00$ | $1.004$ | `0.1527231` | `0.1527725` | `3.24e-04` |
| FV `cut_cells_3d(walls=)` + `cut_loads_3d` | Viscous + bulk drag $C_{dv}$ | `72938` | $2.0$ | $2.01 \pm 0.00$ | $1.003$ | `0.2617973` | `0.2618756` | `2.99e-04` |
| FV `cut_cells_3d(walls=)` + `cut_loads_3d` | Surface Nusselt $\mathrm{Nu}_{\text{surf}}$ | `72938` | $2.0$ | $2.01 \pm 0.00$ | $1.003$ | `0.1629086` | `0.1629573` | `2.99e-04` |
