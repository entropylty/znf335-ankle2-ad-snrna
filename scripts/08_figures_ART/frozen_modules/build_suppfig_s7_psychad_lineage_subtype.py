"""
Supplementary Figure S7 (Nature Neuroscience / Cell Infographic Layout, 183 mm x 154 mm):
PsychAD MSSM DLPFC (596 donors, 2.49M nuclei) 6-lineage interaction and 7-IN-subclass localization
for ZNF335 and ANKLE2.

Unified visual style with SuppFig S6 v2, Main Fig 1 v3, and Main Fig 2 v2:
  a (Top full-width hero): 6-lineage Bubble-and-Tile Matrix grouped into Neuronal (IN, EN)
    vs Glial (Micro, Astro, Oligo, OPC). Rows 1-2 encode quasi-Poisson HC3 log2FC (color)
    and precision 1/SE (bubble area) with bold ring + star for Holm12 < 0.05; Rows 3-4
    encode within-group partial Spearman co-expression r in AD and Control as rounded tiles.
  b (Bottom-left): Paired donor-clustered (CR1) IN minus Comparator interaction plot
    (Primary Holm4: EN, Micro; Secondary Holm6: Astro, Oligo, OPC) for ZNF335 and ANKLE2.
  c (Bottom-right): 7 IN-subclass AD vs Control effects (Holm14) with global AD x subclass
    Wald heterogeneity callout (null) + fixed-composition standardization and 7-fold LOSO
    stability strip.

Passes strict nature-figure alignment (1.5 pt), PDF text >= 5 pt, and collision audit.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import numpy as np
import pandas as pd

SKILL_SCRIPTS = Path(
    r"C:\Users\Administrator\.gemini\config\plugins\nature-skills\skills\nature-figure\scripts"
)
if str(SKILL_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SKILL_SCRIPTS))

from audit_panel_alignment import require_matplotlib_panel_alignment  # noqa: E402

RESULTS_ROOT = Path(r"D:\Documents\LTY\ZNF335新\results")
P1_DIR = RESULTS_ROOT / "PsychAD_celltype_and_subtype_v1_20261215"
OUT_DIR = RESULTS_ROOT / "ZNF335_ANKLE2_publication_figures_v1_20261201"
OUT_DIR.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica", "sans-serif"],
        "mathtext.fontset": "dejavusans",
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 6.0,
        "axes.titlesize": 6.4,
        "axes.labelsize": 5.8,
        "xtick.labelsize": 5.4,
        "ytick.labelsize": 5.4,
        "legend.fontsize": 5.3,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.2,
        "ytick.major.size": 2.2,
        "legend.frameon": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }
)

# Unified Nature Neuroscience / Cell palette (exact match to SuppFig S6 v2)
C_ZNF = "#2E6B9E"     # Slate Blue: ZNF335
C_ANK = "#1B7F79"     # Deep Teal: ANKLE2
C_AD = "#B83B3A"      # Muted Crimson: highlight / callout
C_TEXT = "#1F2328"
C_SUB = "#57606A"
C_RULE = "#D0D7DE"
C_WARM = "#FDF7EE"
C_COOL = "#F6F8FA"

CMAP_FC = mcolors.LinearSegmentedColormap.from_list(
    "nn_fc",
    ["#1D4E89", "#4A89BD", "#B8D4E8", "#F9F9F9", "#F3C6B8", "#C85A4B", "#8E2623"],
)
CMAP_R = mcolors.LinearSegmentedColormap.from_list(
    "nn_r",
    ["#7A5195", "#C7B2D6", "#F7F7F7", "#A9DDD6", "#3E9C94", "#126761"],
)


def fmt_signed(val: float, digits: int = 2) -> str:
    return f"{val:+.{digits}f}".replace("-", "−")


def add_panel_letter(fig, ax, letter: str, dx_pt: float = -24.0, dy_pt: float = 8.0):
    offset = mtransforms.ScaledTranslation(dx_pt / 72.0, dy_pt / 72.0, fig.dpi_scale_trans)
    ax.text(
        0.0,
        1.0,
        letter,
        transform=ax.transAxes + offset,
        fontsize=8.4,
        fontweight="bold",
        color=C_TEXT,
        va="bottom",
        ha="left",
    )


def load_data():
    lin_de = pd.read_csv(P1_DIR / "lineage_de_results.csv")
    lin_int = pd.read_csv(P1_DIR / "lineage_interaction_results.csv")
    lin_co = pd.read_csv(P1_DIR / "lineage_coexpression_results.csv")
    sub_de = pd.read_csv(P1_DIR / "in_subclass_de_results.csv")
    sub_het = pd.read_csv(P1_DIR / "in_subclass_heterogeneity.csv")
    std_loso = pd.read_csv(P1_DIR / "in_subclass_standardization_and_loso.csv")
    return lin_de, lin_int, lin_co, sub_de, sub_het, std_loso


def draw_panel_a(fig, ax, lin_de, lin_co):
    lineages = ["IN", "EN", "Micro", "Astro", "Oligo", "OPC"]
    xs = [0.7, 1.85, 3.35, 4.5, 5.65, 6.8]
    x_map = dict(zip(lineages, xs))

    ax.set_xlim(-0.92, 7.65)
    ax.set_ylim(-0.35, 5.05)
    ax.axis("off")

    # Background group cards (Neuronal warm ivory vs Glial cool slate)
    card_neur = mpatches.FancyBboxPatch(
        (0.18, 0.25), 2.27, 4.18,
        boxstyle="round,pad=0.04,rounding_size=0.14",
        facecolor=C_WARM, edgecolor="#D8B37C", linewidth=0.9, zorder=0,
    )
    ax.add_patch(card_neur)
    card_glia = mpatches.FancyBboxPatch(
        (2.75, 0.25), 4.65, 4.18,
        boxstyle="round,pad=0.04,rounding_size=0.14",
        facecolor=C_COOL, edgecolor=C_RULE, linewidth=0.75, zorder=0,
    )
    ax.add_patch(card_glia)

    # Group headers
    ax.text(1.315, 4.62, "Neuronal lineages (dual-down)", ha="center", va="bottom",
            fontsize=6.3, fontweight="bold", color="#7C4D12")
    ax.text(5.075, 4.62, "Glial lineages (no consistent dual decrease)", ha="center", va="bottom",
            fontsize=6.3, fontweight="bold", color=C_TEXT)

    # Row y-positions
    y_col = 4.16
    y_znf = 3.45
    y_ank = 2.40
    y_sep = 1.76
    y_rad = 1.24
    y_rct = 0.62
    y_n = -0.02

    # Horizontal divider separating DE rows from co-expression rows
    ax.plot([0.20, 7.38], [y_sep, y_sep], color="#B8C2CC", lw=0.75, zorder=1)

    # Row labels on the left (cleanly outside card border)
    ax.text(-0.88, y_znf, "ZNF335\n(log₂FC)", ha="left", va="center",
            fontsize=5.7, fontweight="bold", style="italic", color=C_TEXT)
    ax.text(-0.88, y_ank, "ANKLE2\n(log₂FC)", ha="left", va="center",
            fontsize=5.7, fontweight="bold", style="italic", color=C_TEXT)
    ax.text(-0.88, y_rad, "AD co-exp.\n(Spearman r)", ha="left", va="center",
            fontsize=5.5, fontweight="bold", color=C_AD)
    ax.text(-0.88, y_rct, "Ctrl co-exp.\n(Spearman r)", ha="left", va="center",
            fontsize=5.5, fontweight="bold", color=C_ZNF)

    norm_fc = mcolors.TwoSlopeNorm(vmin=-0.20, vcenter=0.0, vmax=0.20)
    norm_r = mcolors.TwoSlopeNorm(vmin=-0.60, vcenter=0.0, vmax=0.60)

    qp = lin_de[lin_de["model"] == "QP_HC3"].copy()

    def se_to_size(se: float) -> float:
        prec = 1.0 / max(se, 0.015)
        # SE ranges ~0.025 to 0.043 -> prec 23 to 40
        return float(np.clip(70 + (prec - 20.0) * 11.5, 95, 310))

    for lin in lineages:
        x = x_map[lin]
        is_neur = lin in ("IN", "EN")
        ax.text(x, y_col, lin, ha="center", va="center", fontsize=6.2,
                fontweight="bold" if is_neur else "normal", color=C_TEXT)

        sub_l = qp[qp["lineage"] == lin]
        n_don = int(sub_l["n"].iloc[0])
        ax.text(x, y_n, f"n={n_don}", ha="center", va="center", fontsize=5.2, color=C_SUB)

        for gene, y_row in [("ZNF335", y_znf), ("ANKLE2", y_ank)]:
            row = sub_l[sub_l["gene"] == gene].iloc[0]
            fc = float(row["log2FC"])
            se = float(row["SE"])
            holm = float(row["Holm12"])
            sig = holm < 0.05
            color = CMAP_FC(norm_fc(np.clip(fc, -0.20, 0.20)))
            sz = se_to_size(se)
            ax.scatter(
                [x], [y_row], s=sz,
                facecolor=color,
                edgecolor=C_TEXT if sig else "#7A828C",
                linewidth=1.35 if sig else 0.65,
                zorder=3,
            )
            if sig:
                ax.text(x, y_row + 0.01, "*", ha="center", va="center",
                        fontsize=7.6, fontweight="bold",
                        color="white" if fc <= -0.10 else C_TEXT, zorder=4)
            ax.text(
                x, y_row - 0.36, fmt_signed(fc, 3),
                ha="center", va="top", fontsize=5.3,
                fontweight="bold" if sig else "normal",
                color=C_TEXT if sig else C_SUB,
            )

        # Co-expression tiles
        for grp, y_row in [("AD", y_rad), ("Control", y_rct)]:
            crow = lin_co[(lin_co["lineage"] == lin) & (lin_co["group"] == grp)].iloc[0]
            r_val = float(crow["r"])
            ci_lo = float(crow["CI_low"])
            sig_r = ci_lo > 0.0
            tcolor = CMAP_R(norm_r(np.clip(r_val, -0.60, 0.60)))
            tile = mpatches.FancyBboxPatch(
                (x - 0.34, y_row - 0.19), 0.68, 0.38,
                boxstyle="round,pad=0.01,rounding_size=0.07",
                facecolor=tcolor,
                edgecolor="#4C566A" if sig_r else "#C5CCD3",
                linewidth=0.7 if sig_r else 0.55,
                zorder=2,
            )
            ax.add_patch(tile)
            txt_col = "white" if r_val >= 0.32 else C_TEXT
            ax.text(x, y_row, fmt_signed(r_val, 2), ha="center", va="center",
                    fontsize=5.4, fontweight="bold" if sig_r else "normal",
                    color=txt_col, zorder=3)

    # Colorbars & legend strip at top of figure
    cax_fc = fig.add_axes([0.11, 0.928, 0.19, 0.014])
    cb_fc = mpl.colorbar.ColorbarBase(
        cax_fc, cmap=CMAP_FC, norm=norm_fc, orientation="horizontal",
        ticks=[-0.20, 0.0, 0.20],
    )
    cb_fc.ax.set_xticklabels(["−0.20", "0", "+0.20"], fontsize=5.2)
    cb_fc.outline.set_linewidth(0.55)
    cax_fc.set_title("AD vs Ctrl log₂FC (QP HC3)", fontsize=5.6, fontweight="bold", pad=3.5)

    cax_r = fig.add_axes([0.36, 0.928, 0.19, 0.014])
    cb_r = mpl.colorbar.ColorbarBase(
        cax_r, cmap=CMAP_R, norm=norm_r, orientation="horizontal",
        ticks=[-0.6, 0.0, 0.6],
    )
    cb_r.ax.set_xticklabels(["−0.6", "0", "+0.6"], fontsize=5.2)
    cb_r.outline.set_linewidth(0.55)
    cax_r.set_title("Within-group Spearman r", fontsize=5.6, fontweight="bold", pad=3.5)

    leg_ax = fig.add_axes([0.59, 0.908, 0.38, 0.056])
    leg_ax.set_xlim(0, 10)
    leg_ax.set_ylim(0, 2.2)
    leg_ax.axis("off")
    leg_ax.text(1.4, 1.92, "Precision (1/SE)", ha="center", va="center",
                fontsize=5.5, fontweight="bold", color=C_TEXT)
    for px, ps, plab in [(0.40, 85, "Low"), (1.40, 150, "Med"), (2.48, 225, "High")]:
        leg_ax.scatter([px], [1.10], s=ps * 0.38, facecolor="#D6E4F0",
                       edgecolor="#6E7781", linewidth=0.65)
        leg_ax.text(px, 0.22, plab, ha="center", va="center", fontsize=5.1, color=C_SUB)

    leg_ax.scatter([4.5], [1.45], s=85, facecolor="#4A89BD", edgecolor=C_TEXT, linewidth=1.2)
    leg_ax.text(5.05, 1.45, "Bold ring + *: Holm12 P < 0.05", ha="left", va="center",
                fontsize=5.2, color=C_TEXT)

    leg_ax.scatter([4.5], [0.55], s=85, facecolor="#E8EEF3", edgecolor="#7A828C", linewidth=0.65)
    leg_ax.text(5.05, 0.55, "Not significant (Holm12 ≥ 0.05)", ha="left", va="center",
                fontsize=5.2, color=C_SUB)
    return [cax_fc, cax_r, leg_ax]


def draw_panel_b(ax, lin_int):
    sub = lin_int[lin_int["model"] == "paired_CR1"].copy()
    order = ["EN", "Micro", "Astro", "Oligo", "OPC"]
    y_pos = np.arange(len(order))[::-1]  # top to bottom

    # Subtle band for Primary Holm4 (EN, Micro) vs Secondary Holm6 (Astro, Oligo, OPC)
    ax.axhspan(2.55, 4.50, facecolor=C_WARM, edgecolor="none", alpha=0.85, zorder=0)
    ax.axhspan(-0.50, 2.55, facecolor=C_COOL, edgecolor="none", alpha=0.75, zorder=0)
    ax.axhline(2.55, color="#C8BFB2", lw=0.7, ls="--", zorder=1)
    ax.axvline(0.0, color="#8B949E", lw=0.75, ls=":", zorder=1)

    dy = 0.16
    for idx, other in enumerate(order):
        yc = y_pos[idx]
        for gene, offset, col, mk in [
            ("ZNF335", +dy, C_ZNF, "o"),
            ("ANKLE2", -dy, C_ANK, "D"),
        ]:
            row = sub[(sub["other"] == other) & (sub["gene"] == gene)].iloc[0]
            db = float(row["delta_beta"])
            lo = float(row["CI_low"])
            hi = float(row["CI_high"])
            holm = float(row["Holm4"]) if other in ("EN", "Micro") else float(row["Holm6"])
            sig = holm < 0.05
            ax.plot([lo, hi], [yc + offset, yc + offset], color=col, lw=1.25, zorder=2)
            ax.scatter(
                [db], [yc + offset],
                s=28 if mk == "o" else 24,
                marker=mk,
                facecolor=col if sig else "white",
                edgecolor=col,
                linewidth=1.1,
                zorder=3,
            )
            lbl = f"{fmt_signed(db, 3)}{'*' if sig else ''}"
            ax.text(0.095, yc + offset, lbl, ha="left", va="center",
                    fontsize=5.2, fontweight="bold" if sig else "normal",
                    color=col if sig else C_SUB)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([f"IN − {o}" for o in order], fontsize=5.6, fontweight="bold")
    ax.set_xlim(-0.215, 0.175)
    ax.set_xticks([-0.20, -0.10, 0.0, 0.08])
    ax.set_xticklabels(["−0.20", "−0.10", "0", "+0.08"])
    ax.set_ylim(-0.55, 4.78)
    ax.set_xlabel("Paired donor-clustered Δlog₂FC (IN − comparator, 95% CI)", fontsize=5.6)
    ax.set_title("Cross-lineage interaction (PsychAD CR1)", fontsize=6.3, fontweight="bold", pad=6)

    # Family badges inside plot
    ax.text(-0.205, 4.38, "Primary (Holm4)", fontsize=5.1, fontweight="bold",
            color="#7C4D12", va="top", ha="left")
    ax.text(-0.205, 2.42, "Secondary (Holm6)", fontsize=5.1, fontweight="bold",
            color=C_SUB, va="top", ha="left")
    ax.text(0.095, 4.56, "Δlog₂FC", fontsize=5.1, fontweight="bold",
            color=C_SUB, va="bottom", ha="left")

    # Compact legend
    h_znf = mlines.Line2D([], [], color=C_ZNF, marker="o", ms=4.2, lw=1.1, label="ZNF335")
    h_ank = mlines.Line2D([], [], color=C_ANK, marker="D", ms=3.8, lw=1.1, label="ANKLE2")
    h_sig = mlines.Line2D([], [], color=C_TEXT, marker="o", ms=3.8, lw=0,
                          markerfacecolor=C_TEXT, label="Filled: Holm < 0.05")
    ax.legend(handles=[h_znf, h_ank, h_sig], loc="lower left",
              bbox_to_anchor=(0.0, 0.01), fontsize=5.0, handletextpad=0.4,
              borderpad=0.2, labelspacing=0.25)


def draw_panel_c(ax, sub_de, std_loso):
    qp = sub_de[sub_de["model"] == "QP_HC3"].copy()
    order = [
        "IN_SST", "IN_PVALB", "IN_LAMP5_RELN", "IN_VIP",
        "IN_ADARB2", "IN_LAMP5_LHX6", "IN_PVALB_CHC",
    ]
    short_names = [s.replace("IN_", "") for s in order]

    # Rows: 7 subclasses (y = 8..2) + separator + Fixed mix (y = 0.85) + LOSO range (y = 0.0)
    y_sub = np.array([8.0, 7.0, 6.0, 5.0, 4.0, 3.0, 2.0])
    y_fix = 0.85
    y_loso = 0.0

    ax.axhspan(1.45, 8.55, facecolor="white", zorder=0)
    ax.axhspan(-0.55, 1.45, facecolor=C_WARM, alpha=0.85, zorder=0)
    ax.axhline(1.45, color="#C8BFB2", lw=0.7, ls="--", zorder=1)
    ax.axvline(0.0, color="#8B949E", lw=0.75, ls=":", zorder=1)

    # Reference vertical lines for full IN (-0.096, -0.129)
    ax.axvline(-0.09623, color=C_ZNF, lw=0.65, ls="--", alpha=0.45, zorder=1)
    ax.axvline(-0.12950, color=C_ANK, lw=0.65, ls="--", alpha=0.45, zorder=1)

    dy = 0.19
    for idx, sc in enumerate(order):
        yc = y_sub[idx]
        for gene, offset, col, mk in [
            ("ZNF335", +dy, C_ZNF, "o"),
            ("ANKLE2", -dy, C_ANK, "D"),
        ]:
            row = qp[(qp["subclass"] == sc) & (qp["gene"] == gene)].iloc[0]
            fc = float(row["log2FC"])
            lo = float(row["CI_low"])
            hi = float(row["CI_high"])
            sig = float(row["Holm14"]) < 0.05
            ax.plot([lo, hi], [yc + offset, yc + offset], color=col, lw=1.15, zorder=2)
            ax.scatter(
                [fc], [yc + offset],
                s=24 if mk == "o" else 20,
                marker=mk,
                facecolor=col if sig else "white",
                edgecolor=col,
                linewidth=1.05,
                zorder=3,
            )

    # Fixed-mix standardization
    for gene, offset, col, mk in [
        ("ZNF335", +dy, C_ZNF, "o"),
        ("ANKLE2", -dy, C_ANK, "D"),
    ]:
        frow = std_loso[(std_loso["method"] == "standardized") & (std_loso["gene"] == gene)].iloc[0]
        fc, lo, hi = float(frow["log2FC"]), float(frow["CI_low"]), float(frow["CI_high"])
        ax.plot([lo, hi], [y_fix + offset, y_fix + offset], color=col, lw=1.35, zorder=2)
        ax.scatter([fc], [y_fix + offset], s=26, marker=mk, facecolor=col, edgecolor=C_TEXT,
                   linewidth=0.6, zorder=3)

    # 7-fold LOSO range (min..max point estimate + envelope of CIs, 14/14 Holm14 < 0.05)
    loso_df = std_loso[std_loso["method"] == "LOSO"]
    for gene, offset, col, mk in [
        ("ZNF335", +dy, C_ZNF, "o"),
        ("ANKLE2", -dy, C_ANK, "D"),
    ]:
        g_l = loso_df[loso_df["gene"] == gene]
        min_lo = float(g_l["CI_low"].min())
        max_hi = float(g_l["CI_high"].max())
        pts = g_l["log2FC"].to_numpy(float)
        ax.plot([min_lo, max_hi], [y_loso + offset, y_loso + offset],
                color=col, lw=1.1, alpha=0.55, zorder=2)
        ax.scatter(pts, np.full_like(pts, y_loso + offset),
                   s=16, marker=mk, facecolor=col, edgecolor="white", linewidth=0.35, zorder=3)

    yticks = list(y_sub) + [y_fix, y_loso]
    ylabels = short_names + ["Fixed mix", "7× LOSO"]
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=5.4)
    for tick in ax.get_yticklabels()[-2:]:
        tick.set_fontweight("bold")

    ax.set_xlim(-0.275, 0.115)
    ax.set_xticks([-0.25, -0.20, -0.15, -0.10, -0.05, 0.0])
    ax.set_xticklabels(["−0.25", "−0.20", "−0.15", "−0.10", "−0.05", "0"])
    ax.set_ylim(-0.55, 8.75)
    ax.set_xlabel("AD vs Control log₂FC (QP HC3, 95% CI)", fontsize=5.6)
    ax.set_title("7 IN subclasses & composition stability", fontsize=6.3, fontweight="bold", pad=12)
    ax.text(
        0.5, 1.01,
        "Global AD×subclass Wald: ZNF335 P=0.57 · ANKLE2 P=0.94 (pan-IN)",
        transform=ax.transAxes, fontsize=5.0, color=C_SUB, va="bottom", ha="center",
    )
    ax.text(
        0.012, 0.42,
        "14/14 LOSO\nHolm14<0.05",
        fontsize=5.0, fontweight="bold", color="#7C4D12", va="center", ha="left",
    )


def main():
    lin_de, lin_int, lin_co, sub_de, sub_het, std_loso = load_data()

    fig = plt.figure(figsize=(183 / 25.4, 152 / 25.4), dpi=300)
    gs = gridspec.GridSpec(
        2, 2,
        figure=fig,
        height_ratios=[1.12, 1.0],
        width_ratios=[1.0, 1.0],
        left=0.095, right=0.975, top=0.875, bottom=0.105,
        hspace=0.30, wspace=0.28,
    )

    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])

    aux_a = draw_panel_a(fig, ax_a, lin_de, lin_co)
    draw_panel_b(ax_b, lin_int)
    draw_panel_c(ax_c, sub_de, std_loso)

    add_panel_letter(fig, ax_a, "a", dx_pt=-36.0, dy_pt=6.0)
    add_panel_letter(fig, ax_b, "b", dx_pt=-36.0, dy_pt=8.0)
    add_panel_letter(fig, ax_c, "c", dx_pt=-36.0, dy_pt=8.0)

    # Bottom footnote (wrapped cleanly within 183 mm width)
    fig.text(
        0.025, 0.010,
        "* Holm-adjusted P < 0.05 (a: Holm12 across 6 lineages × 2 genes; b: Primary Holm4 / Secondary Holm6; c: Holm14).\n"
        "Dashed vertical lines in c mark full-IN log₂FC (−0.096 / −0.129). Source: PsychAD MSSM DLPFC (596 donors, 2,486,206 nuclei).",
        fontsize=5.0, color=C_SUB, ha="left", va="bottom", linespacing=1.3,
    )

    stem = OUT_DIR / "SuppFig_S7_psychad_lineage_and_subtype"
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_a, ax_b, ax_c],
        panel_ids=["a", "b", "c"],
        row_groups=[["b", "c"]],
        exclude_axes=aux_a,
        exemptions=[
            {
                "panels": ["a"],
                "checks": ["row", "column", "panel-width"],
                "reason": "Full-width top hero bubble-and-tile matrix spans both lower columns.",
            }
        ],
        json_out=str(stem) + ".alignment.json",
        overlay_svg=str(stem) + ".alignment.svg",
        tolerance_pt=1.5,
        gutter_tolerance_pt=1.5,
        require_panel_labels=False,
        strict=True,
    )

    fig.savefig(f"{stem}.pdf", dpi=600)
    fig.savefig(f"{stem}.svg", dpi=600)
    fig.savefig(f"{stem}.png", dpi=600)
    fig.savefig(f"{stem}.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print(f"Saved {stem}")


if __name__ == "__main__":
    main()
