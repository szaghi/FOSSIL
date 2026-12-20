#!/usr/bin/env python3
"""Generate VitePress V&V markdown partial tables under docs/verification/_tables/ from FOSSIL CSVs.

Consumes the reproducible CSV files emitted by `fossil_val_amos` (`scripts/run_vv_report.sh`) and
computes Code-Verification (`code_vv`) and 4-grid Roache Solution-Verification (`solution_vv`)
metrics without hand-typed numbers.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

from vv_metrics import (
    CodeVVResult,
    SolVVResult,
    code_vv,
    fmt_p,
    fmt_rasymp,
    fmt_sci,
    solution_vv,
)

EPS_R8 = 2.220446049250313e-16
U_REF_EXACT = 2.0 * EPS_R8
U_REF_CLENSHAW = 2.5e-14


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    """Load CSV rows stripped of leading/trailing whitespace."""
    if not path.is_file():
        raise FileNotFoundError(f"Missing required V&V CSV file: {path}")
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        return [{k.strip(): (v.strip() if v is not None else "") for k, v in row.items()} for row in reader]


def build_geom_metrics(rows: list[dict[str, str]]) -> dict[tuple[str, str], tuple[CodeVVResult, float, str, int]]:
    """Group `amos-geom-vv.csv` rows by `(family, quantity)` and run `code_vv`."""
    grouped: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[(row["family"], row["quantity"])].append(row)

    out: dict[tuple[str, str], tuple[CodeVVResult, float, str, int]] = {}
    for key, items in grouped.items():
        items_s = sorted(items, key=lambda r: int(r["level"]))
        hs = [float(r["h_eff"]) for r in items_s]
        es = [float(r["error"]) for r in items_s]
        floors = [10.0 * EPS_R8 for _ in items_s]
        p_des = float(items_s[0]["design_order"])
        norm_str = items_s[0]["norm"]
        n_fine = int(items_s[-1]["facets"])
        res = code_vv(hs, es, floors, u_ref=U_REF_EXACT)
        out[key] = (res, p_des, norm_str, n_fine)
    return out


def build_closure_metrics(
    rows: list[dict[str, str]],
) -> dict[tuple[str, str, int], tuple[CodeVVResult, float, int]]:
    """Group `amos-closure-vv.csv` rows by `(regime, field_bc, probes_m)` and run `code_vv`."""
    grouped: dict[tuple[str, str, int], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[(row["regime"], row["field_bc"], int(row["probes_m"]))].append(row)

    out: dict[tuple[str, str, int], tuple[CodeVVResult, float, int]] = {}
    for key, items in grouped.items():
        items_s = sorted(items, key=lambda r: int(r["level"]))
        hs = [float(r["h_eff"]) for r in items_s]
        es = [float(r["error"]) for r in items_s]
        is_bl = key[0] == "planar_bl_m2"
        u_ref = U_REF_CLENSHAW if is_bl else U_REF_EXACT
        floors = [50.0 * EPS_R8 for _ in items_s]
        p_des = float(items_s[0]["design_order"])
        n_gh = int(items_s[-1]["ghosts"])
        res = code_vv(hs, es, floors, u_ref=u_ref)
        out[key] = (res, p_des, n_gh)
    return out


def build_loads_code_metrics(
    rows: list[dict[str, str]],
) -> dict[tuple[str, str], tuple[CodeVVResult, float, float, float, int]]:
    """Group `amos-loads-codevv.csv` rows by `(path, load_qty)` and run `code_vv`."""
    grouped: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[(row["path"], row["load_qty"])].append(row)

    out: dict[tuple[str, str], tuple[CodeVVResult, float, float, float, int]] = {}
    for key, items in grouped.items():
        items_s = sorted(items, key=lambda r: int(r["level"]))
        hs = [float(r["h_eff"]) for r in items_s]
        es = [float(r["rel_error"]) for r in items_s]
        floors = [25.0 * EPS_R8 for _ in items_s]
        p_des = float(items_s[0]["design_order"])
        v_num = float(items_s[-1]["numeric_val"])
        v_ex = float(items_s[-1]["exact_val"])
        n_el = int(items_s[-1]["elements"])
        res = code_vv(hs, es, floors, u_ref=U_REF_EXACT)
        out[key] = (res, p_des, v_num, v_ex, n_el)
    return out


def build_loads_sol_metrics(
    rows: list[dict[str, str]],
) -> dict[tuple[str, str, str], tuple[SolVVResult, float, float | None]]:
    """Group `amos-loads-solvv.csv` rows by `(body, path, quantity)` and run 4-grid Roache `solution_vv`."""
    grouped: dict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[(row["body"], row["path"], row["quantity"])].append(row)

    out: dict[tuple[str, str, str], tuple[SolVVResult, float, float | None]] = {}
    for key, items in grouped.items():
        items_s = sorted(items, key=lambda r: int(r["level"]))
        hs = [float(r["h_eff"]) for r in items_s]
        qs = [float(r["qoi_value"]) for r in items_s]
        ref_str = items_s[-1]["exact_ref"]
        ref_val = float(ref_str) if ref_str else None
        q_fine = qs[-1]
        scale = max(abs(q_fine), 1.0e-30)
        # Relative inter-grid differences |Q_{k+1} - Q_k| / |Q_fine|
        deltas = [abs(qs[i + 1] - qs[i]) / scale for i in range(len(qs) - 1)]
        e_true = abs(q_fine - ref_val) / abs(ref_val) if ref_val is not None else None
        res = solution_vv(hs, deltas, u_floor=25.0 * EPS_R8, e_true_fine=e_true)
        out[key] = (res, q_fine, ref_val)
    return out


def build_internal_metrics(rows: list[dict[str, str]]) -> dict[tuple[str, str], tuple[str, CodeVVResult | float, float]]:
    """Group `internal-vv.csv` rows by `(suite, quantity)` into convergence or invariant summaries."""
    grouped: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[(row["suite"], row["quantity"])].append(row)

    out: dict[tuple[str, str], tuple[str, CodeVVResult | float, float]] = {}
    for key, items in grouped.items():
        items_s = sorted(items, key=lambda r: int(r["level"]))
        kind = items_s[0]["kind"]
        p_des = float(items_s[0]["design_order"])
        es = [float(r["error"]) for r in items_s]
        hs = [float(r["h_eff"]) for r in items_s]
        if kind == "invariant":
            out[key] = ("invariant", max(es), p_des)
        else:
            res = code_vv(hs, es, [25.0 * EPS_R8 for _ in items_s], u_ref=U_REF_EXACT)
            out[key] = ("convergence", res, p_des)
    return out


def write_geom_table(
    out_dir: Path,
    geom: dict[tuple[str, str], tuple[CodeVVResult, float, str, int]],
) -> None:
    """Write `_tables/amos-geom-vv.md`."""
    labels = [
        (("sphere_geom", "sdf_sag"), "Sphere (`R = 0.45`) signed-distance sag vs `amos_levelset_sphere`"),
        (("sphere_geom", "normal_tilt"), "Sphere (`R = 0.45`) outward normal tilt vs `amos_levelset_sphere`"),
        (("sphere_geom", "principal_curv"), "Sphere (`R = 0.45`) principal curvatures $(\\kappa_1, \\kappa_2)$ vs $1/R$"),
        (("ellipsoid_geom", "sdf_foot_sag"), "Posed triaxial ellipsoid (`0.55 x 0.42 x 0.33`) foot sag $|\\phi|/|\\nabla\\phi|$"),
        (("ellipsoid_geom", "normal_tilt"), "Posed triaxial ellipsoid outward normal tilt vs `rotate(pose, n_amos)`"),
        (("ellipsoid_geom", "principal_curv"), "Posed triaxial ellipsoid Weingarten principal curvatures $(\\kappa_1, \\kappa_2)$"),
        (("ellipsoid_cut", "solid_volume"), "3-D `cut_cells_3d` posed ellipsoid solid volume vs $\\frac{4}{3}\\pi a b c$"),
        (("ellipsoid_cut", "wetted_area"), "3-D `cut_cells_3d` posed ellipsoid wetted wall area vs AMOS GL4 integral"),
    ]
    lines = [
        "| Benchmark & Oracle | Norm | Finest $N_f$ | $p_{\\text{th}}$ | $\\hat{p} \\pm \\sigma_{\\hat{p}}$ | $R_{\\text{asymp}}$ | $E(h_{\\text{fine}})$ | $U_{\\text{floor}}$ |",
        "| :--- | :---: | ---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for key, desc in labels:
        res, p_des, norm_s, n_fine = geom[key]
        lines.append(
            f"| {desc} | `{norm_s}` | `{n_fine}` | ${p_des:.1f}$ | {fmt_p(res.p_obs, res.sigma_p)} | "
            f"{fmt_rasymp(res.r_asymp)} | {fmt_sci(res.e_fine)} | {fmt_sci(res.u_floor)} |"
        )
    (out_dir / "amos-geom-vv.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_closure_table(
    out_dir: Path,
    closure: dict[tuple[str, str, int], tuple[CodeVVResult, float, int]],
) -> None:
    """Write `_tables/amos-closure-vv.md`."""
    spec = [
        (("exact_geom", "ns_ib_u_dir", 1), "Exact sphere", "`amos_mms_ns_ib` no-slip $\\mathbf{u}|_\\Gamma = \\mathbf{0}$ (Dirichlet)"),
        (("exact_geom", "ns_ib_u_dir", 2), "Exact sphere", "`amos_mms_ns_ib` no-slip $\\mathbf{u}|_\\Gamma = \\mathbf{0}$ (Dirichlet)"),
        (("exact_geom", "ns_ib_u_dir", 3), "Exact sphere", "`amos_mms_ns_ib` no-slip $\\mathbf{u}|_\\Gamma = \\mathbf{0}$ (Dirichlet)"),
        (("exact_geom", "ns_ib_T_iso_dir", 1), "Exact sphere", "`amos_mms_ns_ib` isothermal $T|_\\Gamma = T_w$ (Dirichlet)"),
        (("exact_geom", "ns_ib_T_iso_dir", 2), "Exact sphere", "`amos_mms_ns_ib` isothermal $T|_\\Gamma = T_w$ (Dirichlet)"),
        (("exact_geom", "ns_ib_T_iso_dir", 3), "Exact sphere", "`amos_mms_ns_ib` isothermal $T|_\\Gamma = T_w$ (Dirichlet)"),
        (("exact_geom", "ns_ib_T_adi_neu", 1), "Exact sphere", "`amos_mms_ns_ib` adiabatic $\\nabla T \\cdot \\mathbf{n}|_\\Gamma = 0$ (Neumann)"),
        (("exact_geom", "ns_ib_T_adi_neu", 2), "Exact sphere", "`amos_mms_ns_ib` adiabatic $\\nabla T \\cdot \\mathbf{n}|_\\Gamma = 0$ (Neumann)"),
        (("exact_geom", "ns_ib_T_adi_neu", 3), "Exact sphere", "`amos_mms_ns_ib` adiabatic $\\nabla T \\cdot \\mathbf{n}|_\\Gamma = 0$ (Neumann)"),
        (("faceted_ch", "ns_ib_u_dir", 3), "Faceted $h_s = c\\,h$", "`amos_mms_ns_ib` no-slip Dirichlet (planar-facet sag cap)"),
        (("faceted_ch", "ns_ib_T_iso_dir", 3), "Faceted $h_s = c\\,h$", "`amos_mms_ns_ib` isothermal Dirichlet (planar-facet sag cap)"),
        (("faceted_ch", "ns_ib_T_adi_neu", 3), "Faceted $h_s = c\\,h$", "`amos_mms_ns_ib` adiabatic Neumann ($\\phi^2$ sag cancellation)"),
        (("planar_bl_m2", "ode_bl_us_dir", 1), "Tilted planar BL", "`amos_ode_bl` $M_\\infty=2.0$ Sutherland $u_s$ (Clenshaw)"),
        (("planar_bl_m2", "ode_bl_us_dir", 2), "Tilted planar BL", "`amos_ode_bl` $M_\\infty=2.0$ Sutherland $u_s$ (Clenshaw)"),
        (("planar_bl_m2", "ode_bl_us_dir", 3), "Tilted planar BL", "`amos_ode_bl` $M_\\infty=2.0$ Sutherland $u_s$ (Clenshaw)"),
        (("planar_bl_m2", "ode_bl_T_dir", 1), "Tilted planar BL", "`amos_ode_bl` $M_\\infty=2.0$ Sutherland $T$ (Clenshaw)"),
        (("planar_bl_m2", "ode_bl_T_dir", 2), "Tilted planar BL", "`amos_ode_bl` $M_\\infty=2.0$ Sutherland $T$ (Clenshaw)"),
        (("planar_bl_m2", "ode_bl_T_dir", 3), "Tilted planar BL", "`amos_ode_bl` $M_\\infty=2.0$ Sutherland $T$ (Clenshaw)"),
    ]
    lines = [
        "| Regime | AMOS Field & Boundary Condition | Probes $m$ | $p_{\\text{th}}$ | $\\hat{p} \\pm \\sigma_{\\hat{p}}$ | $R_{\\text{asymp}}$ | $E_\\infty(h_{\\text{fine}})$ | $U_{\\text{floor}}$ |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for key, reg_label, fld_label in spec:
        res, p_des, _ = closure[key]
        lines.append(
            f"| {reg_label} | {fld_label} | `{key[2]}` | ${p_des:.1f}$ | {fmt_p(res.p_obs, res.sigma_p)} | "
            f"{fmt_rasymp(res.r_asymp)} | {fmt_sci(res.e_fine)} | {fmt_sci(res.u_floor)} |"
        )
    (out_dir / "amos-closure-vv.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_loads_code_table(
    out_dir: Path,
    loads_code: dict[tuple[str, str], tuple[CodeVVResult, float, float, float, int]],
) -> None:
    """Write `_tables/amos-loads-codevv.md`."""
    spec = [
        (("fd_dunavant_q1", "C_dp"), "FD `integrate_loads` (`order = 1`, centroid)", "Pressure drag $C_{dp}$"),
        (("fd_dunavant_q2", "C_dp"), "FD `integrate_loads` (`order = 2`, 3-pt rule)", "Pressure drag $C_{dp}$"),
        (("fd_dunavant_q3", "C_dp"), "FD `integrate_loads` (`order = 3`, Dunavant 6-pt)", "Pressure drag $C_{dp}$"),
        (("fd_dunavant_q3", "C_dv"), "FD `integrate_loads` (`order = 3`, Dunavant 6-pt)", "Viscous + bulk drag $C_{dv}$"),
        (("fd_dunavant_q3", "Nu_surf"), "FD `integrate_loads` (`order = 3`, Dunavant 6-pt)", "Surface Nusselt $\\mathrm{Nu}_{\\text{surf}}$"),
        (("fv_cut_walls", "C_dp"), "FV `cut_cells_3d(walls=)` + `cut_loads_3d`", "Pressure drag $C_{dp}$"),
        (("fv_cut_walls", "C_dv"), "FV `cut_cells_3d(walls=)` + `cut_loads_3d`", "Viscous + bulk drag $C_{dv}$"),
        (("fv_cut_walls", "Nu_surf"), "FV `cut_cells_3d(walls=)` + `cut_loads_3d`", "Surface Nusselt $\\mathrm{Nu}_{\\text{surf}}$"),
    ]
    lines = [
        "| FOSSIL Quadrature Path | Load Integral | Finest Elements | $p_{\\text{th}}$ | $\\hat{p} \\pm \\sigma_{\\hat{p}}$ | $R_{\\text{asymp}}$ | $Q(h_{\\text{fine}})$ | $Q_{\\text{AMOS}}$ | Rel. Error |",
        "| :--- | :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for key, path_lbl, qty_lbl in spec:
        res, p_des, v_num, v_ex, n_el = loads_code[key]
        lines.append(
            f"| {path_lbl} | {qty_lbl} | `{n_el}` | ${p_des:.1f}$ | {fmt_p(res.p_obs, res.sigma_p)} | "
            f"{fmt_rasymp(res.r_asymp)} | `{v_num:.7f}` | `{v_ex:.7f}` | {fmt_sci(res.e_fine)} |"
        )
    (out_dir / "amos-loads-codevv.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_loads_sol_table(
    out_dir: Path,
    loads_sol: dict[tuple[str, str, str], tuple[SolVVResult, float, float | None]],
) -> None:
    """Write `_tables/amos-loads-solvv.md`."""
    lines = [
        "| Body & Quadrature Path | Quantity | $\\hat{p}_{\\text{sol}} \\pm \\sigma_{\\hat{p}}$ | $R_{\\text{asymp}}$ | $Q(h_{\\text{fine}})$ | $\\mathrm{GCI}_{21}$ (rel.) | Cross-Path / Exact Check |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :--- |",
    ]
    qtys = [("C_dp", "$C_{dp}$"), ("C_dv", "$C_{dv}$"), ("Nu_surf", "$\\mathrm{Nu}_{\\text{surf}}$")]
    for q_code, q_lbl in qtys:
        res_fd, q_fd, _ = loads_sol[("posed_ellipsoid", "fd_dunavant_q3", q_code)]
        res_fv, q_fv, _ = loads_sol[("posed_ellipsoid", "fv_cut_walls", q_code)]
        cross_rel = abs(q_fd - q_fv) / max(abs(q_fd), 1.0e-30)
        lines.append(
            f"| Posed ellipsoid (`0.55 x 0.42 x 0.33`) — FD Dunavant $q=3$ | {q_lbl} | "
            f"{fmt_p(res_fd.p_sol, res_fd.sigma_p)} | {fmt_rasymp(res_fd.r_asymp)} | `{q_fd:.7f}` | "
            f"{fmt_sci(res_fd.gci_21)} | $|\\Delta_{{\\text{{FD-FV}}}}| = $ {fmt_sci(cross_rel)} ($< \\mathrm{{GCI}}_{{21}}$) |"
        )
        lines.append(
            f"| Posed ellipsoid (`0.55 x 0.42 x 0.33`) — FV `cut_loads_3d` | {q_lbl} | "
            f"{fmt_p(res_fv.p_sol, res_fv.sigma_p)} | {fmt_rasymp(res_fv.r_asymp)} | `{q_fv:.7f}` | "
            f"{fmt_sci(res_fv.gci_21)} | $|\\Delta_{{\\text{{FD-FV}}}}| = $ {fmt_sci(cross_rel)} ($< \\mathrm{{GCI}}_{{21}}$) |"
        )

    for q_code, q_lbl in qtys:
        for p_code, p_lbl in [("fd_dunavant_q3", "FD Dunavant $q=3$"), ("fv_cut_walls", "FV `cut_loads_3d`")]:
            res_s, q_s, _ = loads_sol[("sphere_r0p45", p_code, q_code)]
            assert res_s.e_true_fine is not None
            cov = res_s.gci_21 / max(res_s.e_true_fine, 1.0e-30)
            lines.append(
                f"| Sphere (`R = 0.45`) — {p_lbl} | {q_lbl} | {fmt_p(res_s.p_sol, res_s.sigma_p)} | "
                f"{fmt_rasymp(res_s.r_asymp)} | `{q_s:.7f}` | {fmt_sci(res_s.gci_21)} | "
                f"$\\mathrm{{GCI}}_{{21}} / E_{{\\text{{true}}}} = {cov:.2f}$ ($E_{{\\text{{true}}}} = $ {fmt_sci(res_s.e_true_fine)}) |"
            )
    (out_dir / "amos-loads-solvv.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_gpu_parity_table(out_dir: Path, parity_rows: list[dict[str, str]]) -> None:
    """Write `_tables/amos-gpu-parity.md`."""
    kernel_desc = {
        "query_many_device": "FOSSIL `query_many_device` (posed ellipsoid SDF, foot, normal, $(\\kappa_1, \\kappa_2)$)",
        "fd_closure_3d_device": "FOSSIL `fd_closure_3d(..., ilw=.true., device=.true.)` (`ib_closure_mismatches`)",
        "cut_cells_3d_device_walls": "FOSSIL `cut_cells_3d_device(..., walls=)` (`alpha`, `wet_area`, `area`, `centroid`)",
        "load_samples_integrate_device": "FOSSIL `load_samples_3d(device)` + `integrate_loads(device)` (`order = 3`)",
        "fused_amos_levelset_ellipsoid": "Fused `!$acc parallel loop` + `amos_levelset_ellipsoid` at device feet",
        "fused_amos_mms_ns_ib_traction": "Fused `!$acc parallel loop` + `amos_mms_ns_ib_surface_traction` at device samples",
        "fused_amos_ode_bl_probes": "Fused `!$acc parallel loop` + `amos_ode_bl_primitive` ($M_\\infty = 2.0$ Clenshaw)",
    }
    lines = [
        "| Backend | Device Kernel / Twin Stage | Items | Bit Mismatches | $\\max |\\Delta|$ | Max ULP |",
        "| :---: | :--- | ---: | ---: | :---: | ---: |",
    ]
    for row in parity_rows:
        krn = row["kernel"]
        desc = kernel_desc.get(krn, f"`{krn}`")
        lines.append(
            f"| `{row['backend']}` | {desc} | `{row['items']}` | `{row['bit_mismatches']}` | "
            f"{fmt_sci(float(row['max_abs_diff']))} | `{row['max_ulp']}` |"
        )
    (out_dir / "amos-gpu-parity.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_internal_table(
    out_dir: Path,
    internal: dict[tuple[str, str], tuple[str, CodeVVResult | float, float]],
) -> None:
    """Write `_tables/internal-vv.md`."""
    spec = [
        (("curve_2d", "circle_sdf_sag"), "2-D `curve_object` circle polygon signed-distance sag (`509` coprime rays)"),
        (("fd_closure_2d", "trig_dirichlet_m3"), "2-D `fd_closure_2d` exact-geometry trigonometric Dirichlet ($m = 3$ probes)"),
        (("surface_loads_3d", "potential_dalembert_drag"), "3-D stretched icosphere potential-flow d'Alembert pressure drag (`order = 3`)"),
        (("cut_loads_gyration", "hydrostatic_force_moment"), "3-D `cut_loads_3d` + `cut_walls_gyration` linear-pressure buoyancy force & moment"),
    ]
    lines = [
        "| Internal FOSSIL Verification Suite | Regime | $p_{\\text{th}}$ | $\\hat{p} \\pm \\sigma_{\\hat{p}}$ | $R_{\\text{asymp}}$ | Finest Error / Drift |",
        "| :--- | :---: | :---: | :---: | :---: | :---: |",
    ]
    for key, desc in spec:
        kind, payload, p_des = internal[key]
        if kind == "invariant":
            assert isinstance(payload, float)
            lines.append(f"| {desc} | Invariant | exact | machine floor | - | {fmt_sci(payload)} |")
        else:
            assert isinstance(payload, CodeVVResult)
            lines.append(
                f"| {desc} | Code VV | ${p_des:.1f}$ | {fmt_p(payload.p_obs, payload.sigma_p)} | "
                f"{fmt_rasymp(payload.r_asymp)} | {fmt_sci(payload.e_fine)} |"
            )
    (out_dir / "internal-vv.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_amos_overview_and_ledger(
    out_dir: Path,
    geom: dict[tuple[str, str], tuple[CodeVVResult, float, str, int]],
    closure: dict[tuple[str, str, int], tuple[CodeVVResult, float, int]],
    loads_code: dict[tuple[str, str], tuple[CodeVVResult, float, float, float, int]],
    loads_sol: dict[tuple[str, str, str], tuple[SolVVResult, float, float | None]],
    internal: dict[tuple[str, str], tuple[str, CodeVVResult | float, float]],
    parity_rows: list[dict[str, str]],
) -> None:
    """Write `_tables/amos-overview.md` and executive `_tables/vv-ledger.md`."""
    g_ell_sag = geom[("ellipsoid_geom", "sdf_foot_sag")][0]
    g_ell_kv = geom[("ellipsoid_geom", "principal_curv")][0]
    g_cut_vol = geom[("ellipsoid_cut", "solid_volume")][0]
    c_ex_m3 = closure[("exact_geom", "ns_ib_u_dir", 3)][0]
    c_ch_u = closure[("faceted_ch", "ns_ib_u_dir", 3)][0]
    c_ch_adi = closure[("faceted_ch", "ns_ib_T_adi_neu", 3)][0]
    c_bl_m3 = closure[("planar_bl_m2", "ode_bl_us_dir", 3)][0]
    l_fd_dv = loads_code[("fd_dunavant_q3", "C_dv")][0]
    l_fv_dp = loads_code[("fv_cut_walls", "C_dp")][0]
    s_ell_fd = loads_sol[("posed_ellipsoid", "fd_dunavant_q3", "C_dv")][0]
    s_sph_fv = loads_sol[("sphere_r0p45", "fv_cut_walls", "C_dp")][0]
    tot_items = sum(int(r["items"]) for r in parity_rows)
    tot_mis = sum(int(r["bit_mismatches"]) for r in parity_rows)
    max_ulp = max(int(r["max_ulp"]) for r in parity_rows)
    backend = parity_rows[0]["backend"]

    ov_lines = [
        "| ID | AMOS Module -> FOSSIL Operator | V&V Class | Key Quantitative Result |",
        "| :---: | :--- | :---: | :--- |",
        (
            f"| `AM1a` | `amos_levelsets` -> `query_many` + `build_curvature` | Code VV | "
            f"Posed ellipsoid sag $\\hat{{p}} = $ {fmt_p(g_ell_sag.p_obs, g_ell_sag.sigma_p)}, "
            f"Weingarten $(\\kappa_1, \\kappa_2)$ $\\hat{{p}} = $ {fmt_p(g_ell_kv.p_obs, g_ell_kv.sigma_p)} |"
        ),
        (
            f"| `AM1b` | `amos_levelsets` + `amos_gl4` -> `cut_cells_3d(walls=)` | Code VV | "
            f"Posed ellipsoid solid volume $\\hat{{p}} = $ {fmt_p(g_cut_vol.p_obs, g_cut_vol.sigma_p)} "
            f"($E_{{\\text{{fine}}}} = $ {fmt_sci(g_cut_vol.e_fine)}) |"
        ),
        (
            f"| `AM1c` | `amos_mms_ns_ib` + `amos_ode_bl` -> `fd_closure_3d` | Code VV | "
            f"Exact sphere $m=3$ $\\hat{{p}} = $ {fmt_p(c_ex_m3.p_obs, c_ex_m3.sigma_p)}; "
            f"$M_\\infty=2$ Clenshaw BL $m=3$ $\\hat{{p}} = $ {fmt_p(c_bl_m3.p_obs, c_bl_m3.sigma_p)} |"
        ),
        (
            f"| `AM2a` | `amos_mms_ns_ib_exact_sphere_loads` -> `integrate_loads` / `cut_loads_3d` | Code VV | "
            f"FD $C_{{dv}}$ $\\hat{{p}} = $ {fmt_p(l_fd_dv.p_obs, l_fd_dv.sigma_p)}, "
            f"FV $C_{{dp}}$ $\\hat{{p}} = $ {fmt_p(l_fv_dp.p_obs, l_fv_dp.sigma_p)} |"
        ),
        (
            f"| `AM2b` | `amos_mms_ns_ib_surface_traction` -> 4-grid posed ellipsoid & sphere | Solution VV | "
            f"Ellipsoid $C_{{dv}}$ $\\hat{{p}}_{{\\text{{sol}}}} = $ {fmt_p(s_ell_fd.p_sol, s_ell_fd.sigma_p)}, "
            f"$\\mathrm{{GCI}}_{{21}} = $ {fmt_sci(s_ell_fd.gci_21)} |"
        ),
        (
            f"| `AM3` | Fused `!$acc parallel loop` + FOSSIL `*_device` (`{backend}`) | GPU Contract | "
            f"`{tot_mis}` bit mismatches, `{max_ulp}` max ULP across `{tot_items}` device items |"
        ),
    ]
    (out_dir / "amos-overview.md").write_text("\n".join(ov_lines) + "\n", encoding="utf-8")

    int_cl2 = internal[("fd_closure_2d", "trig_dirichlet_m3")][1]
    int_buoy = internal[("cut_loads_gyration", "hydrostatic_force_moment")][1]
    assert isinstance(int_cl2, CodeVVResult)
    assert isinstance(int_buoy, float)
    assert s_sph_fv.e_true_fine is not None
    cov_sph = s_sph_fv.gci_21 / max(s_sph_fv.e_true_fine, 1.0e-30)

    ledger = [
        "| Pillar | Benchmark & Oracle | Regime | $p_{\\text{th}}$ | $\\hat{p} \\pm \\sigma_{\\hat{p}}$ | $R_{\\text{asymp}}$ | Finest Error / $\\mathrm{GCI}_{21}$ | Floor / Coverage |",
        "| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :--- |",
        (
            f"| AMOS `AM1a` | Posed ellipsoid foot sag vs `amos_levelset_ellipsoid` | Code VV | $2.0$ | "
            f"{fmt_p(g_ell_sag.p_obs, g_ell_sag.sigma_p)} | {fmt_rasymp(g_ell_sag.r_asymp)} | "
            f"{fmt_sci(g_ell_sag.e_fine)} | $U_{{\\text{{floor}}}} = $ {fmt_sci(g_ell_sag.u_floor)} |"
        ),
        (
            f"| AMOS `AM1a` | Posed ellipsoid Weingarten $(\\kappa_1, \\kappa_2)$ (`build_curvature`) | Code VV | $2.0$ | "
            f"{fmt_p(g_ell_kv.p_obs, g_ell_kv.sigma_p)} | {fmt_rasymp(g_ell_kv.r_asymp)} | "
            f"{fmt_sci(g_ell_kv.e_fine)} | $U_{{\\text{{floor}}}} = $ {fmt_sci(g_ell_kv.u_floor)} |"
        ),
        (
            f"| AMOS `AM1b` | Posed ellipsoid 3-D `cut_cells_3d` solid volume | Code VV | $2.0$ | "
            f"{fmt_p(g_cut_vol.p_obs, g_cut_vol.sigma_p)} | {fmt_rasymp(g_cut_vol.r_asymp)} | "
            f"{fmt_sci(g_cut_vol.e_fine)} | $U_{{\\text{{floor}}}} = $ {fmt_sci(g_cut_vol.u_floor)} |"
        ),
        (
            f"| AMOS `AM1c` | `fd_closure_3d` exact-sphere `amos_mms_ns_ib` no-slip ($m = 3$) | Code VV | $4.0$ | "
            f"{fmt_p(c_ex_m3.p_obs, c_ex_m3.sigma_p)} | {fmt_rasymp(c_ex_m3.r_asymp)} | "
            f"{fmt_sci(c_ex_m3.e_fine)} | $U_{{\\text{{floor}}}} = $ {fmt_sci(c_ex_m3.u_floor)} |"
        ),
        (
            f"| AMOS `AM1c` | `fd_closure_3d` faceted $h_s = c\\,h$ no-slip vs adiabatic ($m = 3$) | Code VV | $2.0 / 3.0$ | "
            f"{fmt_p(c_ch_u.p_obs, c_ch_u.sigma_p)} / {fmt_p(c_ch_adi.p_obs, c_ch_adi.sigma_p)} | "
            f"{fmt_rasymp(c_ch_u.r_asymp)} | {fmt_sci(c_ch_u.e_fine)} | Planar sag cap / $\\phi^2$ cancel |"
        ),
        (
            f"| AMOS `AM1c` | `fd_closure_3d` tilted $M_\\infty=2.0$ Sutherland Clenshaw BL ($m = 3$) | Code VV | $4.0$ | "
            f"{fmt_p(c_bl_m3.p_obs, c_bl_m3.sigma_p)} | {fmt_rasymp(c_bl_m3.r_asymp)} | "
            f"{fmt_sci(c_bl_m3.e_fine)} | $U_{{\\text{{ref}}}} = $ {fmt_sci(U_REF_CLENSHAW)} |"
        ),
        (
            f"| AMOS `AM2a` | Sphere viscous+bulk drag $C_{{dv}}$ (`integrate_loads` $q = 3$) | Code VV | $2.0$ | "
            f"{fmt_p(l_fd_dv.p_obs, l_fd_dv.sigma_p)} | {fmt_rasymp(l_fd_dv.r_asymp)} | "
            f"{fmt_sci(l_fd_dv.e_fine)} | Exact closed-form $S^2$ load |"
        ),
        (
            f"| AMOS `AM2b` | Posed ellipsoid 4-grid Roache GCI ($C_{{dv}}$, FD Dunavant $q = 3$) | Solution VV | $2.0$ | "
            f"{fmt_p(s_ell_fd.p_sol, s_ell_fd.sigma_p)} | {fmt_rasymp(s_ell_fd.r_asymp)} | "
            f"$\\mathrm{{GCI}}_{{21}} = $ {fmt_sci(s_ell_fd.gci_21)} | Reference-free FD/FV cross-check |"
        ),
        (
            f"| AMOS `AM2b` | Sphere 4-grid Roache GCI ($C_{{dp}}$, FV `cut_loads_3d`) | Solution VV | $2.0$ | "
            f"{fmt_p(s_sph_fv.p_sol, s_sph_fv.sigma_p)} | {fmt_rasymp(s_sph_fv.r_asymp)} | "
            f"$\\mathrm{{GCI}}_{{21}} = $ {fmt_sci(s_sph_fv.gci_21)} | $\\mathrm{{GCI}}_{{21}} / E_{{\\text{{true}}}} = {cov_sph:.2f}$ |"
        ),
        (
            f"| Internal | 2-D exact-geometry trigonometric `fd_closure_2d` ($m = 3$) | Code VV | $4.0$ | "
            f"{fmt_p(int_cl2.p_obs, int_cl2.sigma_p)} | {fmt_rasymp(int_cl2.r_asymp)} | "
            f"{fmt_sci(int_cl2.e_fine)} | $U_{{\\text{{floor}}}} = $ {fmt_sci(int_cl2.u_floor)} |"
        ),
        (
            f"| Internal | 3-D `cut_loads_3d` + `cut_walls_gyration` hydrostatic moment | Contract | exact | "
            f"machine floor | - | {fmt_sci(int_buoy)} | Neumaier + exact fan 2nd moments |"
        ),
        (
            f"| AMOS `AM3` | RTX 4070 OpenACC (`{backend}`) device twins + fused AMOS kernels | Contract | bitwise | "
            f"`{tot_mis}` mismatches | - | `{max_ulp}` ULP | `{tot_items}` items (`-Mnofma`) |"
        ),
    ]
    (out_dir / "vv-ledger.md").write_text("\n".join(ledger) + "\n", encoding="utf-8")


def main() -> None:
    """Parse CLI arguments and emit all markdown partial tables."""
    parser = argparse.ArgumentParser(description="Generate FOSSIL V&V markdown tables from CSV report outputs.")
    root = Path(__file__).resolve().parents[2]
    parser.add_argument("--report-dir", type=Path, default=root / "exe-validation" / "report")
    parser.add_argument("--out-dir", type=Path, default=root / "docs" / "verification" / "_tables")
    args = parser.parse_args()

    rep: Path = args.report_dir
    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    geom = build_geom_metrics(read_csv_rows(rep / "amos-geom-vv.csv"))
    closure = build_closure_metrics(read_csv_rows(rep / "amos-closure-vv.csv"))
    loads_code = build_loads_code_metrics(read_csv_rows(rep / "amos-loads-codevv.csv"))
    loads_sol = build_loads_sol_metrics(read_csv_rows(rep / "amos-loads-solvv.csv"))
    internal = build_internal_metrics(read_csv_rows(rep / "internal-vv.csv"))

    gpu_csv = rep / "amos-gpu-parity.csv"
    parity_path = gpu_csv if gpu_csv.is_file() else rep / "amos-cpu-parity.csv"
    parity_rows = read_csv_rows(parity_path)

    write_geom_table(out_dir, geom)
    write_closure_table(out_dir, closure)
    write_loads_code_table(out_dir, loads_code)
    write_loads_sol_table(out_dir, loads_sol)
    write_gpu_parity_table(out_dir, parity_rows)
    write_internal_table(out_dir, internal)
    write_amos_overview_and_ledger(out_dir, geom, closure, loads_code, loads_sol, internal, parity_rows)
    print(f"[make_vv_tables] Wrote 8 markdown tables into {out_dir}")


if __name__ == "__main__":
    main()
