#!/usr/bin/env python3
"""Standardized Code-Verification and Solution-Verification (Roache GCI) metrics for FOSSIL V&V.

Implements the dual-regime quantitative V&V reporting standard shared across GIDEON, SETH, RUTH, and FOSSIL:
1. Code Verification (exact / manufactured / Clenshaw reference truth known):
   - Multi-grid log-log ordinary least-squares observed order p_obs and conservative uncertainty sigma_p;
   - Asymptotic-range consistency ratio R_asymp = r_21^(p_{M-2} - p_{M-1}) (-> 1.000 in asymptotic range);
   - Exact finest-level error E(h_fine) and measurement floor budget U_floor = U_ref + U_ro(h_fine).
2. Solution Verification (ASME V&V 20-2009 / Roache 1998, reference truth withheld):
   - 4-grid self-convergence observed order p_sol +- sigma_p from [Delta_43, Delta_32, Delta_21];
   - Fine-grid Grid Convergence Index GCI_21 = F_s * |Delta_21| / (r^p_21 - 1) (F_s = 1.25);
   - Non-tautological asymptotic ratio R_asymp = r^(p_32 - p_21) and optional a-posteriori coverage GCI_21 / E_true.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class CodeVVResult:
    """Quantitative Code-Verification summary on one multi-grid convergence series."""

    resolved: bool
    n_grids: int
    r_fine: float
    h_fine: float
    e_fine: float
    p_obs: float | None
    sigma_p: float | None
    r_asymp: float | None
    u_ref: float
    u_ro: float
    u_floor: float


@dataclass(frozen=True)
class SolVVResult:
    """Quantitative Solution-Verification (Roache 1998 GCI) summary on a 3- or 4-grid refinement series."""

    n_grids: int
    r_ratio: float
    h_fine: float
    delta_32: float
    delta_21: float
    p_sol: float
    sigma_p: float | None
    gci_21: float
    gci_32: float
    r_asymp: float | None
    u_floor: float
    e_true_fine: float | None = None


def code_vv(
    hs: list[float],
    es: list[float],
    floors: list[float],
    *,
    u_ref: float = 0.0,
    resolved_flags: list[bool] | None = None,
    plateau_tol: float = 0.30,
    floor_mult: float = 3.0,
) -> CodeVVResult:
    """Compute Code-Verification order, uncertainty, asymptotic consistency, and floor budget."""
    tot_floors = [u_ref + max(fl, 0.0) for fl in floors]
    n_tot = len(hs)
    if n_tot == 0:
        raise ValueError("code_vv: empty grid series")

    if resolved_flags is not None:
        ok = list(resolved_flags)
    else:
        ok = [e > floor_mult * fl and e > 0.0 for e, fl in zip(es, tot_floors, strict=True)]

    win_idx: list[int] = []
    if n_tot >= 3:
        pair_p: dict[int, float] = {}
        for k in range(n_tot - 1):
            if ok[k] and ok[k + 1] and hs[k] > hs[k + 1] > 0.0 and es[k] > 0.0 and es[k + 1] > 0.0:
                pair_p[k] = float(np.log(es[k] / es[k + 1]) / np.log(hs[k] / hs[k + 1]))
        if resolved_flags is not None or n_tot > 4:
            kbest = -1
            for k in range(n_tot - 2):
                if k in pair_p and (k + 1) in pair_p and abs(pair_p[k] - pair_p[k + 1]) <= plateau_tol:
                    kbest = k
            if kbest >= 0:
                win_idx = [kbest, kbest + 1, kbest + 2]
        else:
            win_idx = [k for k in range(n_tot) if ok[k]]
            if len(win_idx) > 4:
                win_idx = win_idx[-4:]
            if (
                len(win_idx) == 4
                and win_idx[0] in pair_p
                and win_idx[2] in pair_p
                and abs(pair_p[win_idx[0]] - pair_p[win_idx[2]]) > plateau_tol
            ):
                win_idx = win_idx[1:]
    else:
        win_idx = [k for k in range(n_tot) if ok[k]]

    if len(win_idx) < 2:
        k_last = n_tot - 1
        return CodeVVResult(
            resolved=False,
            n_grids=len(win_idx),
            r_fine=hs[-2] / hs[-1] if n_tot >= 2 and hs[-1] > 0 else 2.0,
            h_fine=hs[k_last],
            e_fine=es[k_last],
            p_obs=None,
            sigma_p=None,
            r_asymp=None,
            u_ref=u_ref,
            u_ro=floors[k_last],
            u_floor=tot_floors[k_last],
        )

    h_w = np.array([hs[i] for i in win_idx], dtype=float)
    e_w = np.array([es[i] for i in win_idx], dtype=float)
    m = len(win_idx)
    lx = np.log(h_w)
    ly = np.log(e_w)
    xm = float(np.mean(lx))
    ym = float(np.mean(ly))
    sxx = float(np.sum((lx - xm) ** 2))
    p_ols = float(np.sum((lx - xm) * (ly - ym)) / sxx)

    slopes = [float(np.log(e_w[i] / e_w[i + 1]) / np.log(h_w[i] / h_w[i + 1])) for i in range(m - 1)]
    r_fine = float(h_w[-2] / h_w[-1])

    if m >= 3:
        fit = ym + p_ols * (lx - xm)
        resid_ss = float(np.sum((ly - fit) ** 2))
        se_ols = float(np.sqrt(max(resid_ss / (m - 2), 0.0) / sxx))
        half_spread = 0.5 * abs(slopes[-1] - slopes[-2])
        sigma_p: float | None = max(se_ols, half_spread)
        r_asymp: float | None = float(r_fine ** (slopes[-2] - slopes[-1]))
    else:
        sigma_p = None
        r_asymp = None

    k_fine = win_idx[-1]
    return CodeVVResult(
        resolved=True,
        n_grids=m,
        r_fine=r_fine,
        h_fine=hs[k_fine],
        e_fine=es[k_fine],
        p_obs=p_ols,
        sigma_p=sigma_p,
        r_asymp=r_asymp,
        u_ref=u_ref,
        u_ro=floors[k_fine],
        u_floor=tot_floors[k_fine],
    )


def solution_vv(
    hs: list[float],
    deltas: list[float],
    *,
    u_floor: float = 0.0,
    e_true_fine: float | None = None,
    safety_factor: float = 1.25,
) -> SolVVResult:
    """Compute Roache (1998) / ASME V&V 20 Solution-Verification order, GCI_21, and non-tautological R_asymp."""
    if len(hs) < 3 or len(deltas) != len(hs) - 1:
        raise ValueError("solution_vv requires len(hs) >= 3 and len(deltas) == len(hs) - 1")
    r_21 = hs[-2] / hs[-1]
    r_32 = hs[-3] / hs[-2]
    d21 = deltas[-1]
    d32 = deltas[-2]
    p_21 = float(np.log(max(d32, 1e-300) / max(d21, 1e-300)) / np.log(r_21))
    if len(deltas) >= 3:
        r_43 = hs[-4] / hs[-3]
        d43 = deltas[-3]
        p_32 = float(np.log(max(d43, 1e-300) / max(d32, 1e-300)) / np.log(r_43))
        p_sol = 0.5 * (p_32 + p_21)
        sigma_p: float | None = abs(p_21 - p_32) / float(np.sqrt(2.0))
        r_asymp: float | None = float(r_21 ** (p_32 - p_21))
    else:
        p_sol = p_21
        sigma_p = None
        r_asymp = None
    p_eff = max(p_21, 0.25)
    gci_21 = float(safety_factor * abs(d21) / (r_21**p_eff - 1.0))
    gci_32 = float(safety_factor * abs(d32) / (r_32**p_eff - 1.0))
    return SolVVResult(
        n_grids=len(hs),
        r_ratio=r_21,
        h_fine=hs[-1],
        delta_32=d32,
        delta_21=d21,
        p_sol=p_sol,
        sigma_p=sigma_p,
        gci_21=gci_21,
        gci_32=gci_32,
        r_asymp=r_asymp,
        u_floor=u_floor,
        e_true_fine=e_true_fine,
    )


def fmt_p(p_obs: float | None, sigma_p: float | None, digits: int = 2) -> str:
    """Format observed order with uncertainty as LaTeX '$p \\pm \\sigma$'."""
    if p_obs is None:
        return "unresolved"
    if sigma_p is None:
        return f"${p_obs:.{digits}f}$"
    return f"${p_obs:.{digits}f} \\pm {sigma_p:.{digits}f}$"


def fmt_rasymp(r_asymp: float | None, digits: int = 3) -> str:
    """Format asymptotic-range consistency ratio R_asymp."""
    if r_asymp is None:
        return "-"
    return f"${r_asymp:.{digits}f}$"


def fmt_sci(val: float, digits: int = 2) -> str:
    """Format floating-point scalar in compact scientific notation for Markdown tables."""
    if val == 0.0:
        return "`0.00e+00`"
    return f"`{val:.{digits}e}`"
