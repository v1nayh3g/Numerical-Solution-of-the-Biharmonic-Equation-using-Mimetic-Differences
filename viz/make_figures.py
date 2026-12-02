#!/usr/bin/env python3
"""
Generate publication-grade static figures (300 DPI PNG + vector SVG) and a
seamless hero GIF from the verified MATLAB/Octave experiment outputs in ./results/.

Design rules (informed by scientific-visualization & matplotlib-skill standards):
  - Perceptually uniform colormaps (viridis / RdBu_r centered at 0; never jet)
  - Colorblind-safe Okabe-Ito accents (#0072B2, #D55E00, #009E73, #E69F00)
  - Despined axes, subtle gridlines behind data, direct annotations
  - Raw numerical data preserved verbatim from ./results/
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.colors import LightSource, TwoSlopeNorm
from matplotlib.patches import FancyArrowPatch, Rectangle
import numpy as np
from PIL import Image
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
FIGURES.mkdir(exist_ok=True)

# ── Editorial Color Palette (Okabe-Ito + Slate) ───────────────────────────────
COBALT    = "#0072B2"
VERMILION = "#D55E00"
EMERALD   = "#009E73"
AMBER     = "#E69F00"
CORAL     = "#E11D48"
CHARCOAL  = "#1E293B"
SLATE     = "#475569"
MUTED     = "#94A3B8"
GRID_COL  = "#CBD5E1"
BG_SOFT   = "#F8FAFC"

plt.rcParams.update({
    "font.family":        "sans-serif",
    "font.sans-serif":    ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.edgecolor":     "#334155",
    "axes.linewidth":     0.9,
    "axes.labelcolor":    CHARCOAL,
    "axes.titlecolor":    CHARCOAL,
    "xtick.color":        SLATE,
    "ytick.color":        SLATE,
    "text.color":         CHARCOAL,
    "figure.facecolor":   "white",
    "axes.facecolor":     "white",
    "savefig.facecolor":  "white",
    "mathtext.fontset":   "dejavusans",
})


def despine(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def save_fig(fig, stem: str):
    png = FIGURES / f"{stem}.png"
    svg = FIGURES / f"{stem}.svg"
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(svg, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"  wrote {png.name} and {svg.name}")


def load_csv(path: Path) -> list[dict]:
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def plot_sculpted_plate(ax, x, y, U, title: str, badge: str | None = None,
                        elev: float = 28, azim: float = -42, cmap_name: str = "viridis"):
    """Render a hillshaded 3D clamped plate with a floor contour & clamped rim."""
    # U has shape (nx, ny) matching ndgrid(x, y) -> transpose for meshgrid(x, y)
    X, Y = np.meshgrid(x, y)
    Z = U.T
    zmax = float(np.max(Z))
    if zmax <= 0:
        zmax = 1.0

    ls = LightSource(azdeg=315, altdeg=42)
    cmap = plt.get_cmap(cmap_name)
    norm = mcolors.Normalize(vmin=0.0, vmax=zmax)
    rgb = ls.shade(Z, cmap=cmap, norm=norm, vert_exag=1.6, blend_mode="soft")

    ax.plot_surface(
        X, Y, Z,
        facecolors=rgb,
        rstride=2, cstride=2,
        linewidth=0, antialiased=True, shade=False,
    )

    # Subtle floor contour projection at z = 0
    levels = np.linspace(0.08 * zmax, 0.92 * zmax, 7)
    ax.contour(X, Y, Z, levels=levels, zdir="z", offset=0.0,
               colors=[SLATE], linewidths=0.55, alpha=0.38)

    # Highlight the clamped perimeter u = 0
    rim = np.linspace(0, 1, 80)
    z0 = np.zeros_like(rim)
    for rx, ry in [(rim, z0), (rim, np.ones_like(rim)), (z0, rim), (np.ones_like(rim), rim)]:
        ax.plot(rx, ry, z0, color=CORAL, linewidth=1.6, alpha=0.85, zorder=10)

    # Peak marker
    idx_max = np.unravel_index(np.argmax(Z), Z.shape)
    xp, yp, zp = X[idx_max], Y[idx_max], Z[idx_max]
    ax.scatter([xp], [yp], [zp], color="white", edgecolor=CHARCOAL, s=36, linewidth=1.2, zorder=20)

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_zlim(0, zmax * 1.15)
    ax.view_init(elev=elev, azim=azim)
    ax.set_xlabel("x", fontsize=9.5, labelpad=4)
    ax.set_ylabel("y", fontsize=9.5, labelpad=4)
    ax.set_zlabel("Deflection u", fontsize=9.5, labelpad=6)
    ax.tick_params(labelsize=8, pad=2)
    ax.xaxis.pane.fill = False
    ax.yaxis.pane.fill = False
    ax.zaxis.pane.fill = False
    ax.xaxis.pane.set_edgecolor("#E2E8F0")
    ax.yaxis.pane.set_edgecolor("#E2E8F0")
    ax.zaxis.pane.set_edgecolor("#E2E8F0")
    ax.grid(True, color="#E2E8F0", linewidth=0.5)
    ax.set_title(title, fontsize=11.5, fontweight="bold", pad=8)

    if badge:
        ax.text2D(
            0.04, 0.91, badge, transform=ax.transAxes,
            fontsize=8.3, color=CHARCOAL,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                      edgecolor="#CBD5E1", alpha=0.92),
        )


# ── FIGURE 1: Hero Clamped Plate & Signed Error Anatomy ───────────────────────
def make_fig1_solution_and_error(exp1_mat):
    x = exp1_mat["xS_M100"].ravel()
    y = exp1_mat["yS_M100"].ravel()
    U_num = exp1_mat["U_num_M100"]
    U_ex  = exp1_mat["U_exact_M100"]
    err_signed = (U_num - U_ex).T  # shape (ny, nx) for meshgrid(x, y)
    X, Y = np.meshgrid(x, y)

    fig = plt.figure(figsize=(13.2, 5.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.22)

    ax1 = fig.add_subplot(gs[0, 0], projection="3d")
    plot_sculpted_plate(
        ax1, x, y, U_num,
        title="(a) Clamped Plate Deflection  u_num  (M = 100)",
        badge=f"Peak at (2/3, 2/3): u_max = {np.max(U_num):.3e}\nRed rim: clamped (u = 0, ∂ₙu = 0)",
        elev=27, azim=-44,
    )

    ax2 = fig.add_subplot(gs[0, 1])
    emax = float(np.max(np.abs(err_signed)))
    norm = TwoSlopeNorm(vmin=-emax, vcenter=0.0, vmax=emax)
    cf = ax2.contourf(X, Y, err_signed, levels=32, cmap="RdBu_r", norm=norm)
    ax2.contour(X, Y, err_signed, levels=[0.0], colors=[CHARCOAL],
                linewidths=1.4, linestyles="--")

    # Mark max positive & max negative error points
    i_pos = np.unravel_index(np.argmax(err_signed), err_signed.shape)
    i_neg = np.unravel_index(np.argmin(err_signed), err_signed.shape)
    ax2.scatter([X[i_pos]], [Y[i_pos]], color=CHARCOAL, marker="+", s=70, linewidths=1.6, zorder=6)
    ax2.scatter([X[i_neg]], [Y[i_neg]], color=CHARCOAL, marker="_", s=70, linewidths=1.6, zorder=6)
    ax2.annotate(
        f"+{err_signed[i_pos]:.2e}",
        xy=(X[i_pos], Y[i_pos]), xytext=(X[i_pos] - 0.27, Y[i_pos] + 0.08),
        fontsize=8.3, fontweight="bold", color="#7F1D1D",
        arrowprops=dict(arrowstyle="->", color="#7F1D1D", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#FCA5A5", alpha=0.9),
    )
    ax2.annotate(
        f"{err_signed[i_neg]:.2e}",
        xy=(X[i_neg], Y[i_neg]), xytext=(X[i_neg] - 0.14, Y[i_neg] - 0.21),
        fontsize=8.3, fontweight="bold", color="#1E3A8A",
        arrowprops=dict(arrowstyle="->", color="#1E3A8A", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#93C5FD", alpha=0.9),
    )

    cbar = fig.colorbar(cf, ax=ax2, fraction=0.046, pad=0.035)
    cbar.set_label("Signed error  u_num − u_exact", fontsize=9.2, color=CHARCOAL)
    cbar.ax.tick_params(labelsize=8.2)
    cbar.formatter.set_powerlimits((-2, 2))
    cbar.ax.yaxis.get_offset_text().set_fontsize(8.0)
    cbar.update_ticks()

    ax2.set_aspect("equal")
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.set_xlabel("x", fontsize=9.8)
    ax2.set_ylabel("y", fontsize=9.8)
    ax2.set_title("(b) Signed Pointwise Error (e = 0 dashed)", fontsize=11.3, fontweight="bold", pad=14)
    ax2.tick_params(labelsize=8.5)
    ax2.text(
        0.03, 0.04, "Dashed line: e(x, y) = 0  (sign flip between lobes)",
        transform=ax2.transAxes, fontsize=8.0, color=CHARCOAL,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#CBD5E1", alpha=0.9),
    )

    fig.suptitle(
        "Mimetic Biharmonic Clamped Plate: Sculpted Deflection & Signed Error Structure",
        fontsize=13.2, fontweight="bold", y=1.01,
    )
    save_fig(fig, "solution_and_error")


# ── FIGURE 2: The "Aha!" Method Anatomy (Staggered Grid + Matrix Surgery) ─────
def make_fig2_method_anatomy(exp1_mat):
    xS5 = exp1_mat["xS5"].ravel()
    idx_dir = set(exp1_mat["idx_dir5"].ravel().astype(int))
    idx_neu = set(exp1_mat["idx_neu5"].ravel().astype(int))
    neu_map = exp1_mat["neu_bdy_map5"].astype(int)

    A5_r, A5_c       = exp1_mat["A5_r"].ravel(), exp1_mat["A5_c"].ravel()
    Amod_r, Amod_c   = exp1_mat["Amod5_r"].ravel(), exp1_mat["Amod5_c"].ravel()
    AFF_r, AFF_c     = exp1_mat["AFF5_r"].ravel(), exp1_mat["AFF5_c"].ravel()
    nnz_A    = int(exp1_mat["A5_nnz"].ravel()[0])
    nnz_Amod = int(exp1_mat["Amod5_nnz"].ravel()[0])
    nnz_AFF  = int(exp1_mat["AFF5_nnz"].ravel()[0])

    fig, axes = plt.subplots(1, 4, figsize=(16.5, 4.55), gridspec_kw={"wspace": 0.28})

    # Panel (a): M = 5 staggered grid & 3-ring classification
    ax = axes[0]
    edges = np.linspace(0, 1, 6)
    for e in edges:
        ax.axhline(e, color="#E2E8F0", lw=0.8, zorder=1)
        ax.axvline(e, color="#E2E8F0", lw=0.8, zorder=1)

    nx = 7
    dir_xy, neu_xy, int_xy = [], [], []
    for j in range(1, nx + 1):
        for i in range(1, nx + 1):
            lin = (j - 1) * nx + i
            pt = (xS5[i - 1], xS5[j - 1])
            if lin in idx_dir:
                dir_xy.append(pt)
            elif lin in idx_neu:
                neu_xy.append(pt)
            else:
                int_xy.append(pt)

    dir_xy = np.array(dir_xy)
    neu_xy = np.array(neu_xy)
    int_xy = np.array(int_xy)

    # Arrows from boundary -> inner ring for 4 representative walls
    rep_rows = [0, 3, 6, 15]
    for q in range(len(neu_map)):
        i_n, j_n, i_b, j_b = neu_map[q]
        if (i_n, j_n) in [(2, 4), (6, 4), (4, 2), (4, 6)]:
            arr = FancyArrowPatch(
                (xS5[i_b - 1], xS5[j_b - 1]),
                (xS5[i_n - 1], xS5[j_n - 1]),
                arrowstyle="-|>", mutation_scale=10,
                color=AMBER, lw=1.5, shrinkA=5, shrinkB=5, zorder=4,
            )
            ax.add_patch(arr)

    ax.scatter(dir_xy[:, 0], dir_xy[:, 1], s=48, color=CORAL, edgecolor="white", lw=0.7,
               label="Outer Dirichlet (24): u = 0", zorder=5)
    ax.scatter(neu_xy[:, 0], neu_xy[:, 1], s=44, marker="s", color=COBALT, edgecolor="white", lw=0.7,
               label="Inner Neumann (16): ∂ₙu = 0", zorder=5)
    ax.scatter(int_xy[:, 0], int_xy[:, 1], s=46, marker="D", color=CHARCOAL, edgecolor="white", lw=0.7,
               label="Free interior (9): Δ²u = f", zorder=5)

    ax.set_aspect("equal")
    ax.set_xlim(-0.06, 1.06)
    ax.set_ylim(-0.06, 1.06)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("x", fontsize=9.2)
    ax.set_ylabel("y", fontsize=9.2)
    ax.set_title("(a) 3-Ring Node Map (M = 5)", fontsize=10.8, fontweight="bold", pad=8)
    ax.tick_params(labelsize=8)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=1,
              frameon=False, fontsize=8.0, handletextpad=0.4)

    # Panel (b): Raw A = L_2D^2
    ax = axes[1]
    ax.scatter(A5_c, A5_r, s=10, color=COBALT, linewidths=0, zorder=3)
    ax.set_xlim(0, 50)
    ax.set_ylim(50, 0)
    ax.set_aspect("equal")
    ax.set_xlabel(f"column index   (nnz = {nnz_A})", fontsize=9.0)
    ax.set_ylabel("row index", fontsize=9.0)
    ax.set_title("(b) Raw  A = L²₂D  (49×49)", fontsize=10.8, fontweight="bold", pad=8)
    ax.tick_params(labelsize=8)
    ax.grid(True, color="#F1F5F9", lw=0.6)

    # Panel (c): After Neumann row replacement (fixed contrast!)
    ax = axes[2]
    for r in sorted(idx_neu):
        ax.axhspan(r - 0.45, r + 0.45, color="#FEF3C7", alpha=0.95, zorder=1)
        ax.axhline(r, color=AMBER, lw=0.45, alpha=0.45, zorder=2)
    is_neu_entry = np.isin(Amod_r, list(idx_neu))
    ax.scatter(Amod_c[~is_neu_entry], Amod_r[~is_neu_entry], s=10, color=SLATE, linewidths=0,
               label="Interior Δ² rows", zorder=3)
    ax.scatter(Amod_c[is_neu_entry], Amod_r[is_neu_entry], s=14, color=VERMILION, linewidths=0,
               label="16 replaced Neumann rows", zorder=4)
    ax.set_xlim(0, 50)
    ax.set_ylim(50, 0)
    ax.set_aspect("equal")
    ax.set_xlabel(f"column index   (nnz = {nnz_Amod})", fontsize=9.0)
    ax.set_title("(c) Neumann Rows Replaced", fontsize=10.8, fontweight="bold", pad=8)
    ax.tick_params(labelsize=8)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=1,
              frameon=False, fontsize=8.0, markerscale=1.4)

    # Panel (d): After Dirichlet elimination -> A_FF (25x25)
    ax = axes[3]
    ax.scatter(AFF_c, AFF_r, s=16, color=EMERALD, linewidths=0, zorder=3)
    ax.set_xlim(0, 26)
    ax.set_ylim(26, 0)
    ax.set_aspect("equal")
    ax.set_xlabel(f"column index   (nnz = {nnz_AFF})", fontsize=9.0)
    ax.set_title("(d) Reduced  A_FF  (25×25)", fontsize=10.8, fontweight="bold", pad=8)
    ax.tick_params(labelsize=8)
    ax.grid(True, color="#F1F5F9", lw=0.6)
    ax.text(
        0.5, -0.24, "24 Dirichlet rows & cols eliminated\n49×49  →  25×25 sparse solve",
        transform=ax.transAxes, ha="center", va="top", fontsize=8.1, color=SLATE,
    )

    fig.suptitle(
        "How Clamped Boundary Conditions Transform the Mimetic Bilaplacian (M = 5)",
        fontsize=13.0, fontweight="bold", y=1.02,
    )
    save_fig(fig, "method_anatomy")


# ── FIGURE 3: Publication Convergence & Conditioning/Runtime Dashboard ────────
def make_fig3_convergence_and_scaling(exp1_rows, exp1_sum, exp2_rows):
    M = np.array([int(r["M"]) for r in exp1_rows])
    h = np.array([float(r["h"]) for r in exp1_rows])
    eInf = np.array([float(r["L_inf"]) for r in exp1_rows])
    eL2  = np.array([float(r["L_2"]) for r in exp1_rows])
    tSol = np.array([float(r["solve_s"]) for r in exp1_rows])
    nDof = np.array([int(r["n_dof"]) for r in exp1_rows])
    kappa = np.array([float(r["condest_AFF"]) if r["condest_AFF"] != "NaN" else np.nan for r in exp1_rows])

    sin_rows = [r for r in exp2_rows if r["case"] == "sin2_mms"]
    h_sin = np.array([float(r["h"]) for r in sin_rows])
    eL2_sin = np.array([float(r["err_L2"]) for r in sin_rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.15), gridspec_kw={"wspace": 0.30})

    # Panel (a): Convergence (x-axis inverted so M increases left -> right!)
    ax1.loglog(h, eInf, "o-", color=COBALT, lw=2.1, ms=6.2,
               markerfacecolor="white", markeredgewidth=1.8, zorder=4)
    ax1.loglog(h, eL2, "s-", color=VERMILION, lw=2.1, ms=5.8,
               markerfacecolor="white", markeredgewidth=1.8, zorder=4)
    # Rescale sin2 curve by 1e-4? No — keep raw data truthful! Instead plot raw or show on clean scale?
    # Wait: sin^2 has u_max = 1 while paper polynomial has u_max = 4.82e-4 -> plotting RELATIVE error
    # OR keeping paper absolute error clean without mixing scales! Let's keep Panel (a) 100% pure
    # absolute error matching CSRCR2026-13 Table 1 (no distortion!), plus O(h^2) slope triangle!
    ref_line = (h ** 2) * (eInf[0] / (h[0] ** 2)) * 1.32
    ax1.loglog(h, ref_line, "--", color=MUTED, lw=1.35, zorder=2)

    # Geometric slope-2 triangle positioned cleanly above the GCI badge
    h_a, h_b = 0.032, 0.011
    y_a = 1.65e-7
    y_b = y_a * (h_b / h_a) ** 2
    ax1.plot([h_a, h_b, h_b, h_a], [y_a, y_a, y_b, y_a], color=CHARCOAL, lw=1.15, zorder=5)
    ax1.text(np.sqrt(h_a * h_b), y_a * 1.18, "1", ha="center", va="bottom", fontsize=8.5, color=CHARCOAL)
    ax1.text(h_b * 0.88, np.sqrt(y_a * y_b), "2", ha="left", va="center", fontsize=8.5, fontweight="bold", color=CHARCOAL)
    ax1.text(h_a * 0.62, y_b * 1.9, "slope 2", fontsize=8.8, fontweight="bold", color=CHARCOAL, ha="center")

    # Direct curve labels at the fine end (M = 400)
    ax1.text(h[-1] * 0.88, eInf[-1] * 1.04, f"L∞  (p = {exp1_sum['slope_Linf_asym']:.2f})",
             fontsize=9.2, fontweight="bold", color=COBALT, va="center", ha="left")
    ax1.text(h[-1] * 0.88, eL2[-1] * 0.96, f"L₂  (p = {exp1_sum['slope_L2_asym']:.2f})",
             fontsize=9.2, fontweight="bold", color=VERMILION, va="center", ha="left")
    ax1.text(h[2] * 0.92, ref_line[2] * 1.48, "O(h²) reference",
             fontsize=8.4, color=SLATE, rotation=-27, ha="center")

    ax1.invert_xaxis()
    ax1.set_xlim(0.14, 0.00075)
    ax1.set_ylim(2.0e-9, 1.4e-4)
    ax1.grid(True, which="major", color=GRID_COL, lw=0.75, alpha=0.75)
    ax1.grid(True, which="minor", color="#E2E8F0", lw=0.45, alpha=0.6)
    ax1.set_xlabel("Grid spacing  h = 1/M   (finer →)", fontsize=10.0)
    ax1.set_ylabel("Absolute error norm", fontsize=10.0)
    despine(ax1)

    # Top twin axis showing grid size M directly!
    ax1_top = ax1.twiny()
    ax1_top.set_xscale("log")
    ax1_top.set_xlim(ax1.get_xlim())
    M_ticks = [10, 20, 50, 100, 200, 400]
    ax1_top.set_xticks([1.0 / m for m in M_ticks])
    ax1_top.set_xticklabels([str(m) for m in M_ticks], fontsize=8.4, color=SLATE)
    ax1_top.set_xlabel("Grid resolution  M  (cells per side)", fontsize=8.8, color=SLATE, labelpad=5)
    ax1_top.spines["right"].set_visible(False)
    ax1_top.spines["bottom"].set_visible(False)
    ax1_top.spines["left"].set_visible(False)
    ax1_top.spines["top"].set_color("#94A3B8")
    ax1_top.set_title("(a) Second-Order Convergence (CSRCR2026-13)", fontsize=11.3, fontweight="bold", pad=12)

    # V&V badge
    ax1.text(
        0.04, 0.06,
        f"ASME V&V 20 GCI (plate volume, M=400): {exp1_sum['gci_fine_rel']*100:.4f}%\n"
        f"Observed GCI order p = {exp1_sum['gci_p_volume']:.2f}  |  Asym. ratio = {exp1_sum['gci_asymptotic_ratio']:.3f}",
        transform=ax1.transAxes, fontsize=8.0, color=CHARCOAL,
        bbox=dict(boxstyle="round,pad=0.35", facecolor=BG_SOFT, edgecolor=GRID_COL),
    )

    # Panel (b): Conditioning O(h^-5) (unscaled Neumann rows) & Sparse Direct Solve Time
    valid_k = ~np.isnan(kappa)
    ax2.loglog(M[valid_k], kappa[valid_k], "o-", color=VERMILION, lw=2.1, ms=6.0,
               markerfacecolor="white", markeredgewidth=1.8, zorder=4)
    # O(M^5) reference matching empirical scaling
    k_ref = kappa[valid_k][1] * (M[valid_k] / M[valid_k][1]) ** 5
    ax2.loglog(M[valid_k], k_ref * 1.55, "--", color="#FDBA74", lw=1.35, zorder=2)
    ax2.text(M[valid_k][-1] * 0.42, k_ref[-1] * 2.2,
             f"κ₁(A_FF) ~ h^({exp1_sum['cond_exponent']:.2f})\n(unscaled ∂ₙ rows)",
             fontsize=8.5, fontweight="bold", color=VERMILION, ha="center")

    ax2.set_xlabel("Grid resolution  M  (DOFs = M²)", fontsize=10.0)
    ax2.set_ylabel("Condition number  κ₁(A_FF)", fontsize=10.0, color=VERMILION)
    ax2.tick_params(axis="y", colors=VERMILION)
    ax2.grid(True, which="major", color=GRID_COL, lw=0.75, alpha=0.75)
    ax2.set_xlim(8, 520)
    ax2.spines["top"].set_visible(False)

    ax2_r = ax2.twinx()
    ax2_r.loglog(M, np.maximum(tSol, 3e-4), "s-", color=COBALT, lw=2.1, ms=5.8,
                 markerfacecolor="white", markeredgewidth=1.8, zorder=4)
    ax2_r.set_ylabel("Sparse direct solve time  (seconds)", fontsize=10.0, color=COBALT)
    ax2_r.tick_params(axis="y", colors=COBALT)
    ax2_r.spines["top"].set_visible(False)
    ax2_r.set_ylim(2e-4, 20)

    ax2_r.annotate(
        f"M = 400 (160k DOFs)\n{tSol[-1]:.2f} s  |  12.9 nnz/row",
        xy=(M[-1], tSol[-1]), xytext=(115, tSol[-1] * 1.65),
        fontsize=8.4, fontweight="bold", color=COBALT,
        arrowprops=dict(arrowstyle="->", color=COBALT, lw=1.1),
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#93C5FD", alpha=0.95),
    )
    ax2.set_title("(b) Biharmonic Conditioning & Sparse Solve Cost", fontsize=11.3, fontweight="bold", pad=32)

    fig.suptitle(
        "Verification & Computational Scaling: O(h²) Accuracy with Sparse Banded Cost",
        fontsize=13.0, fontweight="bold", y=1.10,
    )
    save_fig(fig, "convergence_and_scaling")


# ── FIGURE 4: Macro + Micro Sparsity Anatomy (M = 400) ────────────────────────
def make_fig4_sparsity_zoom(exp1_mat, exp1_sum):
    bins = exp1_mat["spy400_bins"]
    ir = exp1_mat["intblock400_r"].ravel().astype(int)
    ic = exp1_mat["intblock400_c"].ravel().astype(int)
    i0 = int(exp1_mat["intblock400_start"].ravel()[0])
    iW = int(exp1_mat["intblock400_size"].ravel()[0])
    n_dof = int(exp1_sum["M400_n_dof"])
    nnz   = int(exp1_sum["M400_nnz"])
    dens  = float(exp1_sum["M400_density_pct"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 5.0), gridspec_kw={"wspace": 0.25})

    # Panel (a): Full 160k x 160k banded structure
    mask = np.log1p(bins)
    cmap_spy = mcolors.LinearSegmentedColormap.from_list("spy_blue", ["white", "#93C5FD", COBALT, "#0C4A6E"])
    ax1.imshow(mask, cmap=cmap_spy, interpolation="nearest", extent=[0, n_dof, n_dof, 0])
    rect = Rectangle((0, 0), 14000, 14000, linewidth=1.6, edgecolor=VERMILION, facecolor="none", zorder=5)
    ax1.add_patch(rect)
    ax1.annotate(
        f"Zoomed {iW}×{iW}\ninterior stencil →",
        xy=(14000, 7000), xytext=(40000, 28000),
        fontsize=8.6, fontweight="bold", color=VERMILION,
        arrowprops=dict(arrowstyle="->", color=VERMILION, lw=1.2),
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#FDBA74"),
    )
    ax1.text(
        0.05, 0.06,
        f"Size: {n_dof:,} × {n_dof:,}\n"
        f"Nonzeros: {nnz:,}  ({nnz/n_dof:.2f} / row)\n"
        f"Density: {dens:.4f}%",
        transform=ax1.transAxes, fontsize=8.5, color=CHARCOAL,
        bbox=dict(boxstyle="round,pad=0.35", facecolor=BG_SOFT, edgecolor=GRID_COL),
    )
    ax1.set_xlabel("column index", fontsize=9.5)
    ax1.set_ylabel("row index", fontsize=9.5)
    ax1.set_title("(a) Global Banded Sparsity  A_FF  (M = 400)", fontsize=11.0, fontweight="bold", pad=10)
    ax1.tick_params(labelsize=8.4)

    # Panel (b): Magnified interior 45 x 45 micro-block showing pentadiagonal x-stencil + Neumann wall rows
    row_counts = np.bincount(ir, minlength=iW + 1)
    is_neu_row = row_counts[ir] <= 3
    ax2.scatter(ic[~is_neu_row] + i0 - 1, ir[~is_neu_row] + i0 - 1, s=22, color=COBALT, linewidths=0,
                label="Interior 5-wide Δ² main band", zorder=3)
    if np.any(is_neu_row):
        ax2.scatter(ic[is_neu_row] + i0 - 1, ir[is_neu_row] + i0 - 1, s=28, color=VERMILION, linewidths=0,
                    label="Inner-ring Neumann rows (x = h/2, 1−h/2)", zorder=4)
    ax2.set_xlim(i0 - 1, i0 + iW)
    ax2.set_ylim(i0 + iW, i0 - 1)
    ax2.set_aspect("equal")
    ax2.grid(True, color="#F1F5F9", lw=0.6)
    ax2.set_xlabel(f"column index ({i0} .. {i0 + iW - 1})", fontsize=9.5)
    ax2.set_ylabel(f"row index ({i0} .. {i0 + iW - 1})", fontsize=9.5)
    ax2.set_title(f"(b) Magnified {iW}×{iW} Interior & Wall Micro-Block", fontsize=11.0, fontweight="bold", pad=10)
    ax2.tick_params(labelsize=8.4)
    ax2.legend(loc="lower left", frameon=True, facecolor="white", edgecolor=GRID_COL, fontsize=8.2)

    fig.suptitle(
        "Inside the 160,000 × 160,000 Reduced System: Global Bandedness & Stencil Anatomy",
        fontsize=12.8, fontweight="bold", y=1.01,
    )
    save_fig(fig, "sparsity_zoom")


# ── FIGURE 5: Real-World Clamped Plate Gallery (Deflection + Bending Moment) ─
def make_fig5_physics_gallery(exp2_mat, exp2_rows):
    x = exp2_mat["xS_100"].ravel()
    y = exp2_mat["yS_100"].ravel()
    X, Y = np.meshgrid(x, y)

    timo_rows = [r for r in exp2_rows if r["case"] == "timoshenko_uniform"]
    t_best = timo_rows[-1]
    t_rel_pct = 100.0 * float(t_best["err_Linf"]) / float(t_best["ref_val"])

    cases = [
        (
            "Paper Manufactured Plate",
            exp2_mat["U_paper_100"],
            exp2_mat["Lap_paper_100"],
            "u = x⁴(x−1)² y⁴(y−1)²\nL∞ err = 2.32e-7 (M=100)",
        ),
        (
            "Timoshenko Uniform Load (f = 1)",
            exp2_mat["U_timo_100"],
            exp2_mat["Lap_timo_100"],
            f"u_center = {float(t_best['metric_val']):.6f}\nTimoshenko ref: 0.001265 ({t_rel_pct:.3f}% err)",
        ),
        (
            "Localized Off-Center Load",
            exp2_mat["U_gauss_100"],
            exp2_mat["Lap_gauss_100"],
            "Gaussian 'thumb press' at (0.34, 0.66)\nAsymmetric deflection & edge hogging",
        ),
    ]

    fig = plt.figure(figsize=(15.4, 8.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1.0], hspace=0.26, wspace=0.22)

    for col, (title, U, Lap, badge) in enumerate(cases):
        # Top: sculpted 3D deflection
        ax3d = fig.add_subplot(gs[0, col], projection="3d")
        plot_sculpted_plate(ax3d, x, y, U, title=title, badge=badge, elev=28, azim=-44)

        # Bottom: bending-moment proxy M_bend ~ -Δu (interior nodes to avoid boundary zero-row artifact)
        ax2d = fig.add_subplot(gs[1, col])
        L_int = Lap[1:-1, 1:-1].T
        Xi, Yi = np.meshgrid(x[1:-1], y[1:-1])
        vmax = float(np.percentile(np.abs(L_int), 99.5))
        norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
        cf = ax2d.contourf(Xi, Yi, L_int, levels=28, cmap="RdBu_r", norm=norm, extend="both")
        ax2d.contour(Xi, Yi, L_int, levels=[0.0], colors=[CHARCOAL], linewidths=1.2, linestyles="--")
        cbar = fig.colorbar(cf, ax=ax2d, fraction=0.046, pad=0.03)
        cbar.ax.tick_params(labelsize=7.6)
        cbar.formatter.set_powerlimits((-2, 2))
        cbar.ax.yaxis.get_offset_text().set_fontsize(7.4)
        cbar.update_ticks()
        if col == 2:
            cbar.set_label("Bending moment proxy  −Δu", fontsize=8.8)

        ax2d.set_aspect("equal")
        ax2d.set_xlim(0, 1)
        ax2d.set_ylim(0, 1)
        ax2d.set_xlabel("x", fontsize=9.0)
        if col == 0:
            ax2d.set_ylabel("y", fontsize=9.0)
        ax2d.set_title("Bending Moment  (−Δu)", fontsize=10.2, fontweight="bold", pad=12)
        ax2d.tick_params(labelsize=8.0)

    fig.suptitle(
        "Beyond One Formula: Clamped Plate Deflection & Bending Stress Across Three Regimes (M = 100)",
        fontsize=13.5, fontweight="bold", y=0.99,
    )
    save_fig(fig, "physics_gallery")


# ── HERO ANIMATION: figures/plate_hero.gif ────────────────────────────────────
def make_hero_gif(exp1_mat, exp1_rows):
    """Seamless 40-frame GIF: orbiting sculpted plate + live grid-refinement error decay."""
    x100 = exp1_mat["xS_M100"].ravel()
    y100 = exp1_mat["yS_M100"].ravel()
    U100 = exp1_mat["U_num_M100"].T
    X100, Y100 = np.meshgrid(x100, y100)
    zmax = float(np.max(U100))

    grids = [10, 20, 40, 50, 100]
    err_by_M = {}
    xy_by_M = {}
    linf_by_M = {}
    for m in grids:
        xm = exp1_mat[f"xS_M{m}"].ravel()
        ym = exp1_mat[f"yS_M{m}"].ravel()
        e_m = (exp1_mat[f"U_num_M{m}"] - exp1_mat[f"U_exact_M{m}"]).T
        xy_by_M[m] = np.meshgrid(xm, ym)
        err_by_M[m] = e_m
        linf_by_M[m] = float(np.max(np.abs(e_m)))

    n_frames = 40
    frames: list[Image.Image] = []
    ls = LightSource(azdeg=315, altdeg=42)
    cmap = plt.get_cmap("viridis")

    for f in range(n_frames):
        phase = f / n_frames
        # Smooth load ramp on first 25% of frames, then hold at full deflection while gently orbiting
        if phase < 0.22:
            scale = 0.5 * (1.0 - np.cos(np.pi * phase / 0.22))
        else:
            scale = 1.0
        azim = -50 + 36 * np.sin(2 * np.pi * phase)

        # Pick active refinement grid across frames
        g_idx = min(len(grids) - 1, int(phase * len(grids)))
        m_cur = grids[g_idx]
        Xm, Ym = xy_by_M[m_cur]
        Em = err_by_M[m_cur]
        emax_m = linf_by_M[m_cur]

        fig = plt.figure(figsize=(10.2, 4.3), dpi=115)
        gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.22)

        # Left: animated 3D plate
        ax1 = fig.add_subplot(gs[0, 0], projection="3d")
        Z = U100 * scale
        norm = mcolors.Normalize(vmin=0.0, vmax=zmax)
        rgb = ls.shade(Z, cmap=cmap, norm=norm, vert_exag=1.6, blend_mode="soft")
        ax1.plot_surface(X100, Y100, Z, facecolors=rgb, rstride=3, cstride=3,
                         linewidth=0, antialiased=True, shade=False)
        rim = np.linspace(0, 1, 50)
        z0 = np.zeros_like(rim)
        for rx, ry in [(rim, z0), (rim, np.ones_like(rim)), (z0, rim), (np.ones_like(rim), rim)]:
            ax1.plot(rx, ry, z0, color=CORAL, lw=1.4, alpha=0.85)
        ax1.set_xlim(0, 1); ax1.set_ylim(0, 1); ax1.set_zlim(0, zmax * 1.15)
        ax1.view_init(elev=27, azim=azim)
        ax1.set_xlabel("x", fontsize=8.5, labelpad=2)
        ax1.set_ylabel("y", fontsize=8.5, labelpad=2)
        ax1.set_zlabel("u", fontsize=8.5, labelpad=3)
        ax1.tick_params(labelsize=7.2, pad=1)
        ax1.xaxis.pane.fill = False; ax1.yaxis.pane.fill = False; ax1.zaxis.pane.fill = False
        ax1.set_title("Clamped Elastic Plate  (Δ²u = f)", fontsize=10.5, fontweight="bold", pad=4)

        # Right: signed error refining M = 10 -> 100
        ax2 = fig.add_subplot(gs[0, 1])
        norm_e = TwoSlopeNorm(vmin=-emax_m, vcenter=0.0, vmax=emax_m)
        ax2.contourf(Xm, Ym, Em, levels=22, cmap="RdBu_r", norm=norm_e)
        ax2.contour(Xm, Ym, Em, levels=[0.0], colors=[CHARCOAL], linewidths=1.1, linestyles="--")
        ax2.set_aspect("equal")
        ax2.set_xlim(0, 1); ax2.set_ylim(0, 1)
        ax2.set_xlabel("x", fontsize=8.8)
        ax2.set_ylabel("y", fontsize=8.8)
        ax2.tick_params(labelsize=7.6)
        ax2.set_title(f"Signed Error at  M = {m_cur}   (L∞ = {emax_m:.2e})",
                      fontsize=10.5, fontweight="bold", pad=8)

        # Progress pill bar showing error drop factor relative to M=10
        drop = linf_by_M[10] / emax_m
        ax2.text(
            0.04, 0.05,
            f"Grid: {m_cur}×{m_cur}  |  Error reduced {drop:.0f}×  (O(h²))",
            transform=ax2.transAxes, fontsize=8.2, fontweight="bold", color=CHARCOAL,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#CBD5E1", alpha=0.92),
        )

        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())
        frames.append(Image.fromarray(buf).convert("P", palette=Image.ADAPTIVE, colors=192))
        plt.close(fig)

    out_gif = FIGURES / "plate_hero.gif"
    frames[0].save(
        out_gif,
        save_all=True,
        append_images=frames[1:],
        duration=100,  # 10 fps -> 4.0s smooth loop
        loop=0,
        optimize=True,
    )
    size_kb = out_gif.stat().st_size / 1024
    print(f"  wrote {out_gif.name} ({size_kb:.0f} KB, {n_frames} frames)")


def main():
    print("Generating publication-grade figures from ./results/ ...")
    exp1_mat  = loadmat(RESULTS / "exp1_fields.mat")
    exp2_mat  = loadmat(RESULTS / "exp2_fields.mat")
    exp1_rows = load_csv(RESULTS / "exp1_convergence.csv")
    exp2_rows = load_csv(RESULTS / "exp2_physics.csv")
    exp1_sum  = json.loads((RESULTS / "exp1_summary.json").read_text(encoding="utf-8"))

    make_fig1_solution_and_error(exp1_mat)
    make_fig2_method_anatomy(exp1_mat)
    make_fig3_convergence_and_scaling(exp1_rows, exp1_sum, exp2_rows)
    make_fig4_sparsity_zoom(exp1_mat, exp1_sum)
    make_fig5_physics_gallery(exp2_mat, exp2_rows)
    make_hero_gif(exp1_mat, exp1_rows)
    print("Done!")


if __name__ == "__main__":
    main()
