#!/usr/bin/env python3
"""Generate theme-matched Limestone/Shale light and dark V&V figures for FOSSIL VitePress docs.

Reads the CSV datasets in `--report-dir` and renders three 2-panel figures in both `-light.png`
and `-dark.png` variants under `docs/public/verification/`:
1. `vv-ledger-{light,dark}.png` — Executive observed-order audit + 4-grid Roache GCI uncertainty bars;
2. `amos-geometry-closure-{light,dark}.png` — 3-D level-set geometry/cut-cell + ghost-closure convergence;
3. `amos-ib-loads-{light,dark}.png` — 3-D compressible viscous/heat surface loads (Code VV + 4-grid Sol VV).
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from make_vv_tables import (
    build_closure_metrics,
    build_geom_metrics,
    build_internal_metrics,
    build_loads_code_metrics,
    build_loads_sol_metrics,
    read_csv_rows,
)

mpl.use("Agg")


@dataclass(frozen=True)
class ThemePalette:
    """FOSSIL Sumi Limestone (light) and Shale (dark) figure palette."""

    name: str
    bg: str
    panel_bg: str
    grid: str
    ink: str
    muted: str
    brand: str
    teal: str
    vermilion: str
    olive: str
    violet: str


LIMESTONE = ThemePalette(
    name="light",
    bg="#fdfaf5",
    panel_bg="#f6efe4",
    grid="#dfd2be",
    ink="#3b2414",
    muted="#6b5644",
    brand="#8a5a33",
    teal="#246a73",
    vermilion="#b0412e",
    olive="#4a6b35",
    violet="#6b4c7a",
)

SHALE = ThemePalette(
    name="dark",
    bg="#1b1714",
    panel_bg="#231e1a",
    grid="#3a312a",
    ink="#f2ede6",
    muted="#b8a894",
    brand="#e2c29b",
    teal="#72cbd4",
    vermilion="#ee8b78",
    olive="#a4d084",
    violet="#c9a7db",
)


def style_axes(ax: plt.Axes, pal: ThemePalette) -> None:
    """Apply clean Sumi Limestone/Shale styling to one Matplotlib Axes."""
    ax.set_facecolor(pal.panel_bg)
    ax.grid(True, which="major", color=pal.grid, linestyle="-", linewidth=0.8, alpha=0.85)
    ax.grid(True, which="minor", color=pal.grid, linestyle=":", linewidth=0.5, alpha=0.5)
    for spine in ax.spines.values():
        spine.set_color(pal.muted)
        spine.set_linewidth(0.9)
    ax.tick_params(colors=pal.ink, which="both", labelsize=9.0)
    ax.xaxis.label.set_color(pal.ink)
    ax.yaxis.label.set_color(pal.ink)
    ax.title.set_color(pal.ink)


def plot_vv_ledger(rep: Path, out_dir: Path, pal: ThemePalette) -> None:
    """Render 2-panel executive summary `vv-ledger-{light,dark}.png`."""
    geom = build_geom_metrics(read_csv_rows(rep / "amos-geom-vv.csv"))
    closure = build_closure_metrics(read_csv_rows(rep / "amos-closure-vv.csv"))
    loads_code = build_loads_code_metrics(read_csv_rows(rep / "amos-loads-codevv.csv"))
    loads_sol = build_loads_sol_metrics(read_csv_rows(rep / "amos-loads-solvv.csv"))
    internal = build_internal_metrics(read_csv_rows(rep / "internal-vv.csv"))

    items: list[tuple[str, float, float, float, str]] = []
    entries = [
        ("Ellipsoid normal tilt", geom[("ellipsoid_geom", "normal_tilt")][0], 1.0, pal.muted),
        ("Ellipsoid foot sag", geom[("ellipsoid_geom", "sdf_foot_sag")][0], 2.0, pal.brand),
        ("Ellipsoid Weingarten (k1,k2)", geom[("ellipsoid_geom", "principal_curv")][0], 2.0, pal.brand),
        ("Cut-cell 3-D volume", geom[("ellipsoid_cut", "solid_volume")][0], 2.0, pal.teal),
        ("Sphere NS-IB C_dv (FD q=3)", loads_code[("fd_dunavant_q3", "C_dv")][0], 2.0, pal.vermilion),
        ("Faceted closure u (m=3 cap)", closure[("faceted_ch", "ns_ib_u_dir", 3)][0], 2.0, pal.olive),
        ("Faceted adiabatic T (phi^2)", closure[("faceted_ch", "ns_ib_T_adi_neu", 3)][0], 3.0, pal.olive),
        ("Exact NS-IB closure (m=2)", closure[("exact_geom", "ns_ib_u_dir", 2)][0], 3.0, pal.teal),
        ("Exact NS-IB closure (m=3)", closure[("exact_geom", "ns_ib_u_dir", 3)][0], 4.0, pal.vermilion),
        ("M=2 Clenshaw BL u_s (m=3)", closure[("planar_bl_m2", "ode_bl_us_dir", 3)][0], 4.0, pal.violet),
    ]
    int_cl2 = internal[("fd_closure_2d", "trig_dirichlet_m3")][1]
    from vv_metrics import CodeVVResult

    assert isinstance(int_cl2, CodeVVResult)
    entries.append(("Internal 2-D closure (m=3)", int_cl2, 4.0, pal.muted))

    for label, res, p_th, col in entries:
        assert res.p_obs is not None
        items.append((label, p_th, res.p_obs, res.sigma_p or 0.0, col))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.4), dpi=220)
    fig.patch.set_facecolor(pal.bg)
    style_axes(ax1, pal)
    style_axes(ax2, pal)

    y_pos = np.arange(len(items))
    for idx, (label, p_th, p_obs, sig, col) in enumerate(items):
        ax1.plot([p_th, p_th], [idx - 0.28, idx + 0.28], color=pal.ink, linestyle="--", linewidth=1.3, zorder=2)
        ax1.errorbar(
            p_obs,
            idx,
            xerr=sig,
            fmt="o",
            color=col,
            ecolor=col,
            elinewidth=1.8,
            capsize=3.5,
            markersize=6.2,
            zorder=4,
        )
    ax1.plot([], [], color=pal.ink, linestyle="--", linewidth=1.3, label="Design order $p_{\\mathrm{th}}$")
    ax1.errorbar([], [], xerr=[], fmt="o", color=pal.brand, label="OLS $\\hat{p} \\pm \\sigma_{\\hat{p}}$")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([it[0] for it in items], fontsize=8.6, color=pal.ink)
    ax1.set_ylim(len(items) + 1.35, -0.65)
    ax1.set_xlabel("Order of accuracy $p$", fontsize=9.8)
    ax1.set_xlim(0.4, 4.65)
    ax1.set_title("Code Verification: Observed vs Design Order", fontsize=10.6, fontweight="bold", pad=8)
    leg1 = ax1.legend(loc="lower right", fontsize=8.3, framealpha=0.92, facecolor=pal.bg, edgecolor=pal.muted)
    for txt in leg1.get_texts():
        txt.set_color(pal.ink)

    # Panel 2: 4-grid Roache GCI_21 vs FD-FV discrepancy & exact sphere true error
    q_codes = [("C_dp", "$C_{dp}$"), ("C_dv", "$C_{dv}$"), ("Nu_surf", "$\\mathrm{Nu}_{\\mathrm{surf}}$")]
    x_idx = np.arange(6)
    x_labels: list[str] = []
    gci_vals: list[float] = []
    cmp_vals: list[float] = []
    cmp_kinds: list[str] = []

    for q_c, q_l in q_codes:
        r_fd, q_fd, _ = loads_sol[("posed_ellipsoid", "fd_dunavant_q3", q_c)]
        _, q_fv, _ = loads_sol[("posed_ellipsoid", "fv_cut_walls", q_c)]
        x_labels.append(f"Ellip. {q_l}")
        gci_vals.append(r_fd.gci_21)
        cmp_vals.append(max(abs(q_fd - q_fv) / abs(q_fd), 1.0e-16))
        cmp_kinds.append("ell")

    for q_c, q_l in q_codes:
        r_sf, _, _ = loads_sol[("sphere_r0p45", "fv_cut_walls", q_c)]
        assert r_sf.e_true_fine is not None
        x_labels.append(f"Sphere {q_l}")
        gci_vals.append(r_sf.gci_21)
        cmp_vals.append(r_sf.e_true_fine)
        cmp_kinds.append("sph")

    w_bar = 0.34
    ax2.bar(
        x_idx - 0.5 * w_bar,
        gci_vals,
        width=w_bar,
        color=pal.brand,
        alpha=0.88,
        label="4-grid Roache $\\mathrm{GCI}_{21}$ ($F_s = 1.25$)",
        zorder=3,
    )
    ell_mask = [i for i, k in enumerate(cmp_kinds) if k == "ell"]
    sph_mask = [i for i, k in enumerate(cmp_kinds) if k == "sph"]
    ax2.bar(
        [x_idx[i] + 0.5 * w_bar for i in ell_mask],
        [cmp_vals[i] for i in ell_mask],
        width=w_bar,
        color=pal.teal,
        alpha=0.88,
        label="Ellipsoid $|Q_{\\mathrm{FD}} - Q_{\\mathrm{FV}}| / |Q_{\\mathrm{FD}}|$",
        zorder=3,
    )
    ax2.bar(
        [x_idx[i] + 0.5 * w_bar for i in sph_mask],
        [cmp_vals[i] for i in sph_mask],
        width=w_bar,
        color=pal.vermilion,
        alpha=0.88,
        label="Sphere true error $|Q - Q_{\\mathrm{AMOS}}| / |Q_{\\mathrm{AMOS}}|$",
        zorder=3,
    )
    ax2.set_yscale("log")
    ax2.set_xticks(x_idx)
    ax2.set_xticklabels(x_labels, rotation=18, ha="right", fontsize=8.6, color=pal.ink)
    ax2.set_ylabel("Relative uncertainty / discrepancy", fontsize=9.8)
    ax2.set_ylim(1.0e-10, 1.0e-2)
    ax2.set_title("Solution Verification: 4-Grid Roache GCI Coverage", fontsize=10.6, fontweight="bold", pad=8)
    leg2 = ax2.legend(loc="lower left", fontsize=8.0, framealpha=0.92, facecolor=pal.bg, edgecolor=pal.muted)
    for txt in leg2.get_texts():
        txt.set_color(pal.ink)

    fig.tight_layout(pad=1.4)
    fig.savefig(out_dir / f"vv-ledger-{pal.name}.png", facecolor=pal.bg, dpi=220)
    plt.close(fig)


def plot_amos_geometry_closure(rep: Path, out_dir: Path, pal: ThemePalette) -> None:
    """Render 2-panel technical figure `amos-geometry-closure-{light,dark}.png`."""
    g_rows = read_csv_rows(rep / "amos-geom-vv.csv")
    c_rows = read_csv_rows(rep / "amos-closure-vv.csv")

    g_map: dict[tuple[str, str], list[tuple[float, float]]] = defaultdict(list)
    for row in g_rows:
        g_map[(row["family"], row["quantity"])].append((float(row["h_eff"]), float(row["error"])))
    for pts in g_map.values():
        pts.sort(key=lambda t: t[0], reverse=True)

    c_map: dict[tuple[str, str, int], list[tuple[float, float]]] = defaultdict(list)
    for row in c_rows:
        c_map[(row["regime"], row["field_bc"], int(row["probes_m"]))].append((float(row["h_eff"]), float(row["error"])))
    for pts in c_map.values():
        pts.sort(key=lambda t: t[0], reverse=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.2), dpi=220)
    fig.patch.set_facecolor(pal.bg)
    style_axes(ax1, pal)
    style_axes(ax2, pal)

    series_g = [
        (("ellipsoid_geom", "normal_tilt"), "Ellipsoid normal tilt ($O(h_s)$)", pal.muted, "s", "-"),
        (("ellipsoid_geom", "principal_curv"), "Ellipsoid Weingarten $(\\kappa_1, \\kappa_2)$", pal.vermilion, "^", "-"),
        (("ellipsoid_cut", "solid_volume"), "Cut-cell 3-D volume ($O(h^2)$)", pal.teal, "D", "-"),
        (("ellipsoid_cut", "wetted_area"), "Cut-cell 3-D wet area ($O(h^2)$)", pal.olive, "v", "--"),
        (("ellipsoid_geom", "sdf_foot_sag"), "Ellipsoid foot sag $|\\phi|/|\\nabla\\phi|$", pal.brand, "o", "-"),
    ]
    for key, lbl, col, mk, ls in series_g:
        pts = g_map[key]
        ax1.loglog([p[0] for p in pts], [p[1] for p in pts], marker=mk, linestyle=ls, color=col, linewidth=1.8, label=lbl)

    h_ref = np.array([0.32, 0.04])
    ax1.loglog(h_ref, 1.35 * h_ref, linestyle=":", color=pal.ink, linewidth=1.1, label="Ref. slopes $O(h^1), O(h^2)$")
    ax1.loglog(h_ref, 0.25 * (h_ref**2), linestyle=":", color=pal.ink, linewidth=1.1)
    ax1.set_xlabel("Effective facet / cell spacing $h_{\\mathrm{eff}}$", fontsize=9.8)
    ax1.set_ylabel("Error norm", fontsize=9.8)
    ax1.set_ylim(1.5e-4, 1.5e0)
    ax1.set_title("Posed Triaxial Ellipsoid Geometry & Cut-Cell V&V", fontsize=10.5, fontweight="bold", pad=8)
    leg1 = ax1.legend(loc="lower right", fontsize=7.9, framealpha=0.92, facecolor=pal.bg, edgecolor=pal.muted)
    for txt in leg1.get_texts():
        txt.set_color(pal.ink)

    series_c = [
        (("exact_geom", "ns_ib_u_dir", 1), "Exact NS-IB $u$ ($m=1, O(h^2)$)", pal.muted, "o", "-"),
        (("exact_geom", "ns_ib_u_dir", 2), "Exact NS-IB $u$ ($m=2, O(h^3)$)", pal.teal, "s", "-"),
        (("exact_geom", "ns_ib_u_dir", 3), "Exact NS-IB $u$ ($m=3, O(h^4)$)", pal.brand, "^", "-"),
        (("faceted_ch", "ns_ib_u_dir", 3), "Faceted $h_s=c h$ $u$ ($m=3 \\to O(h^2)$)", pal.vermilion, "v", "--"),
        (("faceted_ch", "ns_ib_T_adi_neu", 3), "Faceted $h_s=c h$ adiab. $T$ ($\\phi^2 \\to O(h^3)$)", pal.olive, "D", "--"),
        (("planar_bl_m2", "ode_bl_us_dir", 3), "Tilted $M_\\infty=2$ Clenshaw BL $u_s$ ($m=3, O(h^4)$)", pal.violet, "P", "-"),
    ]
    for key, lbl, col, mk, ls in series_c:
        pts = c_map[key]
        h0 = pts[0][0]
        ax2.loglog(
            [p[0] / h0 for p in pts],
            [p[1] for p in pts],
            marker=mk,
            linestyle=ls,
            color=col,
            linewidth=1.8,
            label=lbl,
        )
    r_ref = np.array([1.0, 0.125])
    ax2.loglog(r_ref, 3.0e-9 * (r_ref / 0.125) ** 4, linestyle=":", color=pal.ink, linewidth=1.1, label="Ref. slope $O(h^4)$")
    ax2.set_xlabel("Normalized grid spacing $h / h_1$", fontsize=9.8)
    ax2.set_ylabel("Ghost reconstruction $L_\\infty$ error", fontsize=9.8)
    ax2.set_ylim(2.0e-13, 4.0e-1)
    ax2.set_title("3-D Ghost Closure (fd_closure_3d): NS-IB & Clenshaw BL", fontsize=10.5, fontweight="bold", pad=8)
    leg2 = ax2.legend(loc="lower right", fontsize=7.6, framealpha=0.92, facecolor=pal.bg, edgecolor=pal.muted)
    for txt in leg2.get_texts():
        txt.set_color(pal.ink)

    fig.tight_layout(pad=1.4)
    fig.savefig(out_dir / f"amos-geometry-closure-{pal.name}.png", facecolor=pal.bg, dpi=220)
    plt.close(fig)


def plot_amos_ib_loads(rep: Path, out_dir: Path, pal: ThemePalette) -> None:
    """Render 2-panel technical figure `amos-ib-loads-{light,dark}.png`."""
    code_rows = read_csv_rows(rep / "amos-loads-codevv.csv")
    sol_rows = read_csv_rows(rep / "amos-loads-solvv.csv")

    code_map: dict[tuple[str, str], list[tuple[float, float]]] = defaultdict(list)
    for row in code_rows:
        code_map[(row["path"], row["load_qty"])].append((float(row["h_eff"]), float(row["rel_error"])))
    for pts in code_map.values():
        pts.sort(key=lambda t: t[0], reverse=True)

    sol_map: dict[tuple[str, str, str], list[tuple[float, float]]] = defaultdict(list)
    for row in sol_rows:
        sol_map[(row["body"], row["path"], row["quantity"])].append((float(row["h_eff"]), float(row["qoi_value"])))
    for pts in sol_map.values():
        pts.sort(key=lambda t: t[0], reverse=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.2), dpi=220)
    fig.patch.set_facecolor(pal.bg)
    style_axes(ax1, pal)
    style_axes(ax2, pal)

    series_l = [
        (("fd_dunavant_q3", "C_dp"), "FD Dunavant $q=3$: $C_{dp}$", pal.brand, "o", "-"),
        (("fd_dunavant_q3", "C_dv"), "FD Dunavant $q=3$: $C_{dv}$", pal.teal, "s", "-"),
        (("fd_dunavant_q3", "Nu_surf"), "FD Dunavant $q=3$: $\\mathrm{Nu}_{\\mathrm{surf}}$", pal.olive, "^", "-"),
        (("fv_cut_walls", "C_dp"), "FV cut_loads_3d: $C_{dp}$", pal.vermilion, "o", "--"),
        (("fv_cut_walls", "C_dv"), "FV cut_loads_3d: $C_{dv}$", pal.violet, "s", "--"),
    ]
    for key, lbl, col, mk, ls in series_l:
        pts = code_map[key]
        ax1.loglog([p[0] for p in pts], [p[1] for p in pts], marker=mk, linestyle=ls, color=col, linewidth=1.8, label=lbl)

    h_ref = np.array([0.15, 0.018])
    ax1.loglog(h_ref, 0.8 * (h_ref**2), linestyle=":", color=pal.ink, linewidth=1.2, label="Ref. slope $O(h_s^2)$")
    ax1.set_xlabel("Facet edge length $h_s$", fontsize=9.8)
    ax1.set_ylabel("Relative error vs AMOS exact sphere loads", fontsize=9.8)
    ax1.set_ylim(1.2e-4, 6.0e-2)
    ax1.set_title("Code Verification: Sphere Viscous & Heat Surface Loads", fontsize=10.5, fontweight="bold", pad=8)
    leg1 = ax1.legend(loc="lower right", fontsize=8.0, framealpha=0.92, facecolor=pal.bg, edgecolor=pal.muted)
    for txt in leg1.get_texts():
        txt.set_color(pal.ink)

    # Panel 2: Posed triaxial ellipsoid 4-grid self-convergence increments |Q_{k+1} - Q_k| / |Q_fine|
    loads_sol = build_loads_sol_metrics(sol_rows)
    series_s = [
        (("posed_ellipsoid", "fd_dunavant_q3", "C_dp"), "Ellipsoid $C_{dp}$ (FD $q=3$)", pal.brand, "o", "-"),
        (("posed_ellipsoid", "fv_cut_walls", "C_dp"), "Ellipsoid $C_{dp}$ (FV walls)", pal.vermilion, "o", "--"),
        (("posed_ellipsoid", "fd_dunavant_q3", "C_dv"), "Ellipsoid $C_{dv}$ (FD $q=3$)", pal.teal, "s", "-"),
        (("posed_ellipsoid", "fv_cut_walls", "C_dv"), "Ellipsoid $C_{dv}$ (FV walls)", pal.violet, "s", "--"),
        (("posed_ellipsoid", "fd_dunavant_q3", "Nu_surf"), "Ellipsoid $\\mathrm{Nu}_{\\mathrm{surf}}$ (FD $q=3$)", pal.olive, "^", "-"),
    ]
    for key, lbl, col, mk, ls in series_s:
        pts = sol_map[key]
        q_fine = pts[-1][1]
        hs_pair = [pts[i + 1][0] for i in range(len(pts) - 1)]
        d_pair = [abs(pts[i + 1][1] - pts[i][1]) / abs(q_fine) for i in range(len(pts) - 1)]
        ax2.loglog(hs_pair, d_pair, marker=mk, linestyle=ls, color=col, linewidth=1.8, label=lbl)

    # Mark Roache GCI_21 at finest h = 0.125 for C_dp and C_dv
    gci_dp = loads_sol[("posed_ellipsoid", "fd_dunavant_q3", "C_dp")][0].gci_21
    gci_dv = loads_sol[("posed_ellipsoid", "fd_dunavant_q3", "C_dv")][0].gci_21
    ax2.scatter([0.125, 0.125], [gci_dp, gci_dv], marker="*", s=110, color=pal.ink, zorder=6, label="Finest Roache $\\mathrm{GCI}_{21}$")
    h_r2 = np.array([0.5, 0.125])
    ax2.loglog(h_r2, 0.045 * (h_r2**2), linestyle=":", color=pal.ink, linewidth=1.1, label="Ref. slope $O(h^2)$")
    ax2.set_xlabel("Normalized refinement step $h / h_1$ ($r = 2$)", fontsize=9.8)
    ax2.set_ylabel("Relative grid increment $|Q_k - Q_{k-1}| / |Q_4|$", fontsize=9.8)
    ax2.set_ylim(2.0e-4, 4.0e-2)
    ax2.set_title("Solution Verification: 4-Grid Posed Ellipsoid Self-Convergence", fontsize=10.5, fontweight="bold", pad=8)
    leg2 = ax2.legend(loc="lower right", fontsize=7.8, framealpha=0.92, facecolor=pal.bg, edgecolor=pal.muted)
    for txt in leg2.get_texts():
        txt.set_color(pal.ink)

    fig.tight_layout(pad=1.4)
    fig.savefig(out_dir / f"amos-ib-loads-{pal.name}.png", facecolor=pal.bg, dpi=220)
    plt.close(fig)


def main() -> None:
    """Parse CLI arguments and render all 6 light/dark V&V figures."""
    parser = argparse.ArgumentParser(description="Generate FOSSIL Limestone/Shale V&V figures.")
    root = Path(__file__).resolve().parents[2]
    parser.add_argument("--report-dir", type=Path, default=root / "exe-validation" / "report")
    parser.add_argument("--out-dir", type=Path, default=root / "docs" / "public" / "verification")
    args = parser.parse_args()

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    for pal in (LIMESTONE, SHALE):
        plot_vv_ledger(args.report_dir, out_dir, pal)
        plot_amos_geometry_closure(args.report_dir, out_dir, pal)
        plot_amos_ib_loads(args.report_dir, out_dir, pal)
    print(f"[make_vv_figures] Wrote 6 PNG figures into {out_dir}")


if __name__ == "__main__":
    main()
