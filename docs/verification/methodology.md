# Methodology & V&V Scope

Verification and Validation (V&V) are distinct scientific obligations (Roache, 1998; ASME V&V 20-2009). Conflating mathematical discretization checks with physical model validation obscures whether a discrepancy originates in a geometric kernel, a mesh-sag floor, or continuum physics.

## Epistemological Scope Matrix

| Regime | Question Answered | Reference Required | FOSSIL Ownership |
| :--- | :--- | :--- | :--- |
| **Code Verification** | *Does the discrete geometric/closure operator solve its mathematical specification at the theoretical asymptotic rate?* | Closed-form analytical expression, manufactured PDE field (`amos_mms_ns_ib`), or certified Chebyshev/GL quadrature (`amos_ode_bl`, `amos_gl4`) with known $U_{\text{ref}}$ | **Owned by FOSSIL** ([AM1](./amos-geometry-closure), [AM2](./amos-ib-loads), [Internal](./internal)) |
| **Solution Verification** | *What is the discretization uncertainty $\mathrm{GCI}_{21}$ of a computed quantity of interest on a specific finite mesh when no exact integral exists?* | **None** — self-convergence across $M \ge 4$ systematically refined grids ($r = h_{k-1}/h_k = 2$) | **Owned by FOSSIL** ([AM2 4-Grid Roache GCI](./amos-ib-loads)) |
| **Physical Validation** | *Do the governing PDEs, constitutive laws, and turbulence/wall models reproduce physical reality within experimental uncertainty $U_{\text{exp}}$?* | Experimental wind-tunnel, shock-tube, or flight datasets with quantified $U_{\text{exp}}$ | **Out of scope for FOSSIL** — owned by downstream PDE solvers consuming `libfossil` |
| **Software Contracts & Regression** | *Are exact topological signs, certified Hausdorff envelopes, bitwise CPU/GPU twins, memory residency, and CI runtime budgets preserved invariant?* | Exact expansion arithmetic, pinned golden hashes, IEEE-754 bit patterns, and `device_map_size() == 0` invariants | **Owned by FOSSIL** ([Contracts & Regression](./contracts)) |

## Programmatic Measurement Pipeline

```mermaid
flowchart LR
  A["AMOS + Internal Oracles"] --> B["fossil_val_amos (CPU & RTX 4070 OpenACC)"]
  B --> C["CSV Datasets (exe-validation/report/*.csv)"]
  C --> D["vv_metrics.py (OLS p_obs, R_asymp, Roache GCI_21)"]
  D --> E["make_vv_tables.py (_tables/*.md)"]
  D --> F["make_vv_figures.py (Limestone & Shale PNGs)"]
```

Every table and figure in this portal is produced deterministically without manual transcription by `scripts/run_vv_report.sh`:

```bash
# CPU multi-grid V&V + tables + light/dark figures
bash scripts/run_vv_report.sh

# Include RTX 4070 OpenACC (cc89, nvfortran 26.9) bitwise parity CSV
CUDA_VISIBLE_DEVICES=0 bash scripts/run_vv_report.sh --gpu
```

## Quantitative Metrics (`docs/scripts/vv_metrics.py`)

### 1. Code Verification (`code_vv`)

Given $M \ge 3$ refinement levels $h_1 > h_2 > \dots > h_M > 0$ and measured error norms $E_k = \|q_{h_k} - q_{\text{ref}}\|$ strictly above three times the combined reference and round-off floor

$$
U_{\text{floor}}(h_k) = U_{\text{ref}} + U_{\text{ro}}(h_k),
$$

`code_vv` fits the ordinary least-squares (OLS) slope on $(\ln h_k, \ln E_k)$:

$$
\hat{p} = \frac{\sum_{k=1}^{M} (\ln h_k - \overline{\ln h})(\ln E_k - \overline{\ln E})}{\sum_{k=1}^{M} (\ln h_k - \overline{\ln h})^2}.
$$

To prevent optimistic uncertainty estimates when pre-asymptotic curvature is larger than random scatter, the reported order uncertainty combines the OLS standard error with half the spread of the two finest pair slopes $p_{M-2}, p_{M-1}$:

$$
\sigma_{\hat{p}} = \max\!\left(\sqrt{\frac{\sum_k (\ln E_k - \widehat{\ln E}_k)^2}{(M - 2)\sum_k (\ln h_k - \overline{\ln h})^2}},\; \frac{|p_{M-1} - p_{M-2}|}{2}\right), \qquad p_j = \frac{\ln(E_j / E_{j+1})}{\ln(h_j / h_{j+1})}.
$$

Asymptotic-range entry is monitored by the non-tautological ratio

$$
R_{\text{asymp}} = r_{\text{fine}}^{\,p_{M-2} - p_{M-1}}, \qquad r_{\text{fine}} = \frac{h_{M-1}}{h_M},
$$

which approaches $1.000$ as leading-order truncation dominates higher-order terms.

### 2. Non-Tautological 4-Grid Solution Verification (`solution_vv`)

When the exact value of a surface functional $Q$ is unknown (for example, compressible viscous + pressure loads over an arbitrarily posed triaxial ellipsoid $a \ne b \ne c$), `solution_vv` requires $M = 4$ grids with constant refinement ratio $r = h_1/h_2 = h_2/h_3 = h_3/h_4 = 2$ and forms the normalized inter-grid increments

$$
\Delta_{43} = \frac{|Q_2 - Q_1|}{|Q_4|}, \qquad \Delta_{32} = \frac{|Q_3 - Q_2|}{|Q_4|}, \qquad \Delta_{21} = \frac{|Q_4 - Q_3|}{|Q_4|}.
$$

Two independent three-grid observed orders are extracted without touching any reference truth:

$$
p_{32} = \frac{\ln(\Delta_{43} / \Delta_{32})}{\ln r}, \qquad p_{21} = \frac{\ln(\Delta_{32} / \Delta_{21})}{\ln r},
$$

yielding the Solution-Verification order $\hat{p}_{\text{sol}} = \frac{1}{2}(p_{32} + p_{21})$, uncertainty $\sigma_{\hat{p}} = |p_{21} - p_{32}| / \sqrt{2}$, asymptotic consistency ratio $R_{\text{asymp}} = r^{p_{32} - p_{21}}$, and fine-grid Roache Grid Convergence Index ($F_s = 1.25$ for $\ge 3$-grid studies):

$$
\mathrm{GCI}_{21} = \frac{F_s\,|\Delta_{21}|}{r^{p_{21}} - 1}.
$$

Whenever an analytical closed form *does* exist (such as the sphere $a = b = c = R$), `solution_vv` withholds it during the entire GCI computation and evaluates the *a posteriori* coverage ratio $\mathrm{GCI}_{21} / E_{\text{true}}$ only afterward (expecting $\approx F_s = 1.25$ in the asymptotic range).
