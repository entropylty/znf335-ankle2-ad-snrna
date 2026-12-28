"""
Supplementary Figure S6 v2 (Cell / Nature Neuroscience Infographic Layout, 183 mm x 170 mm):
Zero forest-plot sticks! Visual storytelling of cross-disease and cross-tauopathy specificity
for ZNF335 and ANKLE2 in human inhibitory neurons.

Architecture:
  a (Top full-width hero): Cross-cohort bubble-and-tile matrix across PsychAD MSSM DLPFC
    (AD, tauopathy, LBD, VaD, FTD) and Rexach et al. Cell 2024 (INS primary, BA4, V1:
    AD, 4R PSP, 3R PiD-bvFTD). Rows 1-2 encode quasi-Poisson HC3 log2FC (color) and
    precision 1/SE (bubble area) with bold ring + star for primary Holm P < 0.05;
    Row 3 encodes within-group Spearman co-expression r in a dedicated rounded-tile track.
    Includes direct AD - tauopathy ANKLE2 contrast callout (-0.168, Holm6 = 0.037).
  b (Bottom-left): PsychAD DLPFC IN 2x3 small-multiple panel showing ACTUAL residualized
    donor scatter points + 95% regression ribbons for all 5 groups (Control, AD, LBD,
    VaD, tauopathy) plus a 6th overlaid-slopes card proving co-expression is not AD-specific.
  c (Bottom-right): Rexach et al. INS (n = 36 donors) 2D donor co-expression scatter
    (ZNF335 vs ANKLE2 log2(CPM+0.5)) with top (ZNF335) and right (ANKLE2) smooth KDE
    marginal density ridges — directly showing ZNF335 peaks overlapping while ANKLE2
    peaks shift downward across AD, 4R PSP, and 3R PiD-bvFTD alongside positive slopes.

Passes strict nature-figure alignment (1.5 pt), PDF text >= 5 pt, and collision audit (0 FAIL, 0 WARN).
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
from scipy.stats import gaussian_kde, pearsonr, rankdata

SKILL_SCRIPTS = Path(
    r"C:\Users\Administrator\.gemini\config\plugins\nature-skills\skills\nature-figure\scripts"
)
if str(SKILL_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SKILL_SCRIPTS))

from audit_panel_alignment import require_matplotlib_panel_alignment  # noqa: E402

RESULTS_ROOT = Path(r"D:\Documents\LTY\ZNF335新\results")
MOD_DIR = RESULTS_ROOT / "tauopathy_cross_disease_models_v1_20261211"
OUT_DIR = RESULTS_ROOT / "ZNF335_ANKLE2_publication_figures_v1_20261201"
OUT_DIR.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica", "sans-serif"],
        "mathtext.fontset": "dejavusans",
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 6.1,
        "axes.titlesize": 6.5,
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

# Unified Nature Neuroscience / Cell palette
C_AD = "#B83B3A"      # Muted Crimson: AD
C_CTRL = "#2E6B9E"    # Slate Blue: Control
C_TAU = "#1B7F79"     # Deep Teal: tauopathy / 4R PSP
C_PID = "#6B4C9A"     # Muted Violet: LBD / 3R PiD-bvFTD
C_VAD = "#5E7A4C"     # Muted Olive: VaD
C_TEXT = "#1F2328"
C_SUB = "#57606A"
C_RULE = "#D0D7DE"
C_INS_BG = "#FDF7EE"

# Diverging colormap for log2FC (Deep Ocean Blue -> Ivory -> Muted Terracotta)
CMAP_FC = mcolors.LinearSegmentedColormap.from_list(
    "nn_fc",
    ["#1D4E89", "#4A89BD", "#B8D4E8", "#F9F9F9", "#F3C6B8", "#C85A4B", "#8E2623"],
)
# Diverging colormap for Co-expression r (Muted Plum -> Ivory -> Deep Emerald Teal)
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


def partial_rank_residuals(df_g: pd.DataFrame):
    """Exact rank residualization matching psychad_cross_disease_coexp.csv."""
    lib = df_g["library_raw_sum"].to_numpy(float)
    z_expr = np.log2(1e6 * df_g["ZNF335_UMI"].to_numpy(float) / lib + 0.5)
    a_expr = np.log2(1e6 * df_g["ANKLE2_UMI"].to_numpy(float) / lib + 0.5)
    rz = rankdata(z_expr, method="average")
    ra = rankdata(a_expr, method="average")
    age = df_g["age"].to_numpy(float)
    sex_m = (df_g["sex"].astype(str).str.lower() == "male").to_numpy(float)
    log_lib = np.log(lib)
    X = np.column_stack([np.ones(len(df_g)), age, sex_m, log_lib])
    bz, *_ = np.linalg.lstsq(X, rz, rcond=None)
    ba, *_ = np.linalg.lstsq(X, ra, rcond=None)
    ez = rz - X @ bz
    ea = ra - X @ ba
    ez_s = ez / np.std(ez, ddof=1)
    ea_s = ea / np.std(ea, ddof=1)
    r_obs, _ = pearsonr(ez_s, ea_s)
    return ez_s, ea_s, float(r_obs)


def load_all():
    pa_de = pd.read_csv(MOD_DIR / "psychad_cross_disease_de_results.csv")
    pa_ct = pd.read_csv(MOD_DIR / "psychad_cross_disease_contrasts.csv")
    pa_co = pd.read_csv(MOD_DIR / "psychad_cross_disease_coexp.csv")
    pa_cnt = pd.read_csv(MOD_DIR / "psychad_cross_disease_counts.csv")
    rx_de = pd.read_csv(MOD_DIR / "rexach2024_de_results.csv")
    rx_co = pd.read_csv(MOD_DIR / "rexach2024_coexp.csv")
    rx_cnt = pd.read_csv(MOD_DIR / "rexach2024_in_counts.csv")

    pa_res = {}
    for grp in ["Control", "AD", "LBD", "VaD", "tauopathy"]:
        sub = pa_cnt[pa_cnt["group"] == grp].copy()
        ez, ea, r_calc = partial_rank_residuals(sub)
        r_ref = float(pa_co[(pa_co["group"] == grp) & (pa_co["model"] == "primary")]["r"].iloc[0])
        assert abs(r_calc - r_ref) < 1e-6, f"{grp}: {r_calc} vs {r_ref}"
        pa_res[grp] = (ez, ea, r_ref, len(sub))

    ins_cnt = rx_cnt[(rx_cnt["region"] == "INS") & (rx_cnt["gate20"] == True)].copy()
    assert len(ins_cnt) == 36
    lib = ins_cnt["library_raw_sum"].to_numpy(float)
    ins_cnt["ZNF335_log2CPM"] = np.log2(1e6 * ins_cnt["ZNF335_UMI"].to_numpy(float) / lib + 0.5)
    ins_cnt["ANKLE2_log2CPM"] = np.log2(1e6 * ins_cnt["ANKLE2_UMI"].to_numpy(float) / lib + 0.5)

    return pa_de, pa_ct, pa_co, pa_res, rx_de, rx_co, ins_cnt


def draw_panel_a(fig, ax, pa_de, pa_ct, pa_co, rx_de, rx_co):
    """Top full-width bubble-and-tile matrix across PsychAD DLPFC & Rexach 2024."""
    cols = [
        ("psychad", "DLPFC", "Control", None, "Ctrl", "264", "PsychAD"),
        ("psychad", "DLPFC", "AD", "AD vs Control", "AD", "332", "PsychAD"),
        ("psychad", "DLPFC", "tauopathy", "tauopathy vs Control", "Tauop.", "29", "PsychAD"),
        ("psychad", "DLPFC", "LBD", "LBD vs Control", "LBD", "32", "PsychAD"),
        ("psychad", "DLPFC", "VaD", "VaD vs Control", "VaD", "27", "PsychAD"),
        ("psychad", "DLPFC", "FTD", "FTD vs Control", "FTD‡", "10", "PsychAD"),
        ("rexach", "INS", "Control", None, "Ctrl", "8", "INS"),
        ("rexach", "INS", "AD", "AD vs Control", "AD", "10", "INS"),
        ("rexach", "INS", "PSP", "PSP vs Control", "PSP 4R", "10", "INS"),
        ("rexach", "INS", "PiD-bvFTD", "PiD-bvFTD vs Control", "PiD 3R", "8", "INS"),
        ("rexach", "BA4", "AD", "AD vs Control", "AD", "10", "BA4"),
        ("rexach", "BA4", "PSP", "PSP vs Control", "PSP", "10", "BA4"),
        ("rexach", "BA4", "PiD-bvFTD", "PiD-bvFTD vs Control", "PiD", "8", "BA4"),
        ("rexach", "V1", "PSP", "PSP vs Control", "PSP", "6", "V1"),
        ("rexach", "V1", "PiD-bvFTD", "PiD-bvFTD vs Control", "PiD", "6", "V1"),
    ]
    xs = []
    x_cur = 0.0
    prev_blk = None
    blk_bounds = {}
    for c in cols:
        blk = c[6]
        if prev_blk is not None and blk != prev_blk:
            x_cur += 0.55 if (prev_blk == "PsychAD" or blk == "BA4") else 0.35
        xs.append(x_cur)
        if blk not in blk_bounds:
            blk_bounds[blk] = [x_cur, x_cur]
        else:
            blk_bounds[blk][1] = x_cur
        x_cur += 1.0
        prev_blk = blk

    # Generous vertical spacing so AD−tauopathy callout sits in clean air below ANKLE2 values
    y_znf = 3.05
    y_ank = 1.92
    y_r = 0.35

    for blk, (x0, x1) in blk_bounds.items():
        bg = C_INS_BG if blk == "INS" else ("#F6F8FB" if blk == "PsychAD" else "#F8F9FA")
        rect = mpatches.FancyBboxPatch(
            (x0 - 0.44, -0.22),
            (x1 - x0) + 0.88,
            3.92,
            boxstyle="round,pad=0.04,rounding_size=0.14",
            facecolor=bg,
            edgecolor="#E5D5B8" if blk == "INS" else "#E2E8F0",
            linewidth=0.75 if blk == "INS" else 0.55,
            zorder=0,
        )
        ax.add_patch(rect)

    blk_titles = {
        "PsychAD": ("PsychAD MSSM DLPFC (IN)", C_TEXT),
        "INS": ("Rexach INS (Primary, 10x v3)", "#9A5B13"),
        "BA4": ("Rexach BA4 (Sens.)", C_SUB),
        "V1": ("V1 (Sens.)", C_SUB),
    }
    for blk, (x0, x1) in blk_bounds.items():
        t_str, t_col = blk_titles[blk]
        ax.text(0.5 * (x0 + x1), 3.86, t_str, fontsize=5.75, fontweight="bold", color=t_col, ha="center", va="bottom")

    # Clean horizontal divider between DE rows + direct callout and Co-expression track
    ax.plot([-0.55, xs[-1] + 0.55], [0.88, 0.88], color=C_RULE, lw=0.75, zorder=1)

    norm_fc = mcolors.TwoSlopeNorm(vmin=-0.65, vcenter=0.0, vmax=0.65)
    norm_r = mcolors.TwoSlopeNorm(vmin=-0.75, vcenter=0.0, vmax=0.75)

    for x, (cohort, reg, grp, comp, top_lbl, n_lbl, blk) in zip(xs, cols):
        ax.text(x, 3.55, top_lbl, fontsize=5.3, fontweight="bold" if (grp == "AD" or blk == "INS") else "normal",
                color=C_TEXT, ha="center", va="center")
        ax.text(x, -0.46, f"n={n_lbl}", fontsize=5.0, color=C_SUB, ha="center", va="top")

        for gene, y_row in [("ZNF335", y_znf), ("ANKLE2", y_ank)]:
            if comp is None:
                ax.text(x, y_row, "Ref", fontsize=5.1, fontstyle="italic", color=C_SUB, ha="center", va="center")
                continue

            if cohort == "psychad":
                row = pa_de[(pa_de["comparison"] == comp) & (pa_de["gene"] == gene)].iloc[0]
                est, se = float(row["estimate"]), float(row["se"])
                if grp == "FTD":
                    sig, dagger = False, False
                elif grp == "AD":
                    sig, dagger = float(row["p_holm2"]) < 0.05, False
                else:
                    sig, dagger = float(row["p_holm6"]) < 0.05, False
            else:
                row = rx_de[(rx_de["region"] == reg) & (rx_de["comparison"] == comp) & (rx_de["gene"] == gene)].iloc[0]
                est, se = float(row["estimate"]), float(row["se"])
                if reg == "INS":
                    sig = float(row["p_holm6"]) < 0.05
                    dagger = (not sig) and (float(row["p_holm2"]) < 0.05)
                else:
                    sig, dagger = False, False

            prec = np.clip(1.0 / max(se, 0.025), 2.0, 35.0)
            size = 46.0 + 180.0 * np.sqrt((prec - 2.0) / 33.0)
            fc_col = CMAP_FC(norm_fc(np.clip(est, -0.65, 0.65)))

            ec = C_TEXT if sig else ("#9A5B13" if dagger else "#94A3B8")
            lw = 1.45 if sig else (1.15 if dagger else 0.65)
            ax.scatter(x, y_row + 0.06, s=size, color=[fc_col], edgecolors=ec, linewidths=lw, zorder=3)

            if sig or dagger:
                sym = "*" if sig else "†"
                txt_c = "white" if est < -0.25 else C_TEXT
                ax.text(x, y_row + 0.05, sym, fontsize=6.3 if sig else 5.5, fontweight="bold",
                        color=txt_c, ha="center", va="center", zorder=4)

            ax.text(
                x,
                y_row - 0.37,
                fmt_signed(est, 2),
                fontsize=5.0,
                fontweight="bold" if (sig or dagger) else "normal",
                color=C_TEXT if (sig or dagger) else C_SUB,
                ha="center",
                va="center",
                zorder=4,
            )

        r_val = None
        if cohort == "psychad" and grp != "FTD":
            r_val = float(pa_co[(pa_co["group"] == grp) & (pa_co["model"] == "primary")]["r"].iloc[0])
        elif cohort == "rexach":
            r_val = float(rx_co[(rx_co["region"] == reg) & (rx_co["group"] == grp)]["r"].iloc[0])

        if r_val is None:
            ax.text(x, y_r, "—", fontsize=5.3, color=C_SUB, ha="center", va="center")
        else:
            r_col = CMAP_R(norm_r(np.clip(r_val, -0.75, 0.75)))
            tile = mpatches.FancyBboxPatch(
                (x - 0.36, y_r - 0.25),
                0.72,
                0.50,
                boxstyle="round,pad=0.02,rounding_size=0.10",
                facecolor=r_col,
                edgecolor="#CBD5E1",
                linewidth=0.5,
                zorder=3,
            )
            ax.add_patch(tile)
            txt_c = "white" if abs(r_val) >= 0.45 else C_TEXT
            ax.text(x, y_r, fmt_signed(r_val, 2), fontsize=5.05, fontweight="bold" if r_val >= 0.34 else "normal",
                    color=txt_c, ha="center", va="center", zorder=4)

    # Clean non-overlapping direct AD vs tauopathy ANKLE2 contrast callout (sits cleanly at y=1.18..1.30 below -0.13/+0.04 at 1.55)
    x_ad, x_tau = xs[1], xs[2]
    ax.plot([x_ad, x_ad, x_tau, x_tau], [1.34, 1.24, 1.24, 1.34], color=C_AD, lw=0.85, zorder=5)
    ax.text(
        0.5 * (x_ad + x_tau),
        1.03,
        "AD−Tauop: −0.17*",
        fontsize=5.0,
        fontweight="bold",
        color=C_AD,
        ha="center",
        va="center",
        zorder=5,
    )

    ax.set_yticks([y_znf, y_ank, y_r])
    ax.set_yticklabels(["ZNF335\n(log₂FC)", "ANKLE2\n(log₂FC)", "Co-exp.\n(Spearman r)"], fontsize=5.65, fontweight="bold", color=C_TEXT)
    ax.get_yticklabels()[0].set_fontstyle("italic")
    ax.get_yticklabels()[1].set_fontstyle("italic")

    ax.set_xlim(-0.65, xs[-1] + 0.65)
    ax.set_ylim(-0.74, 4.18)
    ax.set_xticks([])
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=5)

    # Sleek top horizontal colorbars & legend strip
    cax1 = fig.add_axes([0.15, 0.938, 0.19, 0.014])
    cb1 = mpl.colorbar.ColorbarBase(cax1, cmap=CMAP_FC, norm=norm_fc, orientation="horizontal")
    cb1.set_ticks([-0.6, 0.0, 0.6])
    cb1.set_ticklabels(["−0.6", "0", "+0.6"])
    cb1.ax.tick_params(labelsize=5.05, length=2, pad=1.5)
    cb1.outline.set_linewidth(0.5)
    cax1.set_title("Adjusted log₂FC (vs Ctrl)", fontsize=5.35, fontweight="bold", color=C_TEXT, pad=3)

    cax2 = fig.add_axes([0.40, 0.938, 0.16, 0.014])
    cb2 = mpl.colorbar.ColorbarBase(cax2, cmap=CMAP_R, norm=norm_r, orientation="horizontal")
    cb2.set_ticks([-0.6, 0.0, 0.6])
    cb2.set_ticklabels(["−0.6", "0", "+0.6"])
    cb2.ax.tick_params(labelsize=5.05, length=2, pad=1.5)
    cb2.outline.set_linewidth(0.5)
    cax2.set_title("Co-expression r", fontsize=5.35, fontweight="bold", color=C_TEXT, pad=3)

    kax = fig.add_axes([0.59, 0.916, 0.39, 0.065])
    kax.axis("off")
    kax.set_xlim(0, 1)
    kax.set_ylim(0, 1)
    for xx, ss, lbl in [(0.04, 46, "Low"), (0.14, 110, "Med"), (0.26, 190, "High")]:
        kax.scatter(xx, 0.46, s=ss * 0.52, color="#CBD5E1", edgecolors=C_SUB, linewidths=0.7)
        kax.text(xx, 0.05, lbl, fontsize=5.0, color=C_SUB, ha="center", va="bottom")
    kax.text(0.15, 0.80, "Precision (1/SE)", fontsize=5.25, fontweight="bold", color=C_TEXT, ha="center", va="bottom")

    kax.scatter(0.45, 0.64, s=60, color="#4A89BD", edgecolors=C_TEXT, linewidths=1.3)
    kax.text(0.45, 0.63, "*", fontsize=6.0, fontweight="bold", color="white", ha="center", va="center")
    kax.text(0.51, 0.64, "Primary Holm P < 0.05", fontsize=5.15, color=C_TEXT, ha="left", va="center")

    kax.scatter(0.45, 0.24, s=60, color="#4A89BD", edgecolors="#9A5B13", linewidths=1.1)
    kax.text(0.45, 0.23, "†", fontsize=5.3, fontweight="bold", color="white", ha="center", va="center")
    kax.text(0.51, 0.24, "Holm2 < 0.05 (INS PSP)", fontsize=5.15, color=C_SUB, ha="left", va="center")

    return [cax1, cax2, kax]


def draw_panel_b(fig, gs_slot, pa_res: dict):
    """Bottom-left 2x3 small-multiple real donor scatter cards + overlaid slopes card."""
    sub_gs = gridspec.GridSpecFromSubplotSpec(2, 3, subplot_spec=gs_slot, wspace=0.22, hspace=0.36)
    specs = [
        ("Control", "Control", C_CTRL),
        ("AD", "AD", C_AD),
        ("LBD", "LBD", C_PID),
        ("VaD", "VaD", C_VAD),
        ("tauopathy", "tauopathy", C_TAU),
    ]
    axes = []
    for idx, (grp, lbl, col) in enumerate(specs):
        r_i, c_i = divmod(idx, 3)
        ax = fig.add_subplot(sub_gs[r_i, c_i])
        axes.append(ax)
        ez, ea, r_val, n_d = pa_res[grp]

        ax.set_facecolor("#FAFBFD")
        ax.axhline(0, color="#E2E8F0", lw=0.5, zorder=0)
        ax.axvline(0, color="#E2E8F0", lw=0.5, zorder=0)

        s_pt = 6.5 if n_d > 100 else 13.0
        alpha_pt = 0.36 if n_d > 100 else 0.78
        ax.scatter(ez, ea, s=s_pt, color=col, alpha=alpha_pt, edgecolors="none", zorder=2)

        x_grid = np.linspace(-2.4, 2.4, 80)
        slope, intercept = np.polyfit(ez, ea, 1)
        y_hat = slope * x_grid + intercept
        y_res = ea - (slope * ez + intercept)
        s_err = np.sqrt(np.sum(y_res**2) / max(n_d - 2, 1))
        x_mean = np.mean(ez)
        sxx = np.sum((ez - x_mean) ** 2)
        se_line = s_err * np.sqrt(1.0 / n_d + (x_grid - x_mean) ** 2 / sxx)
        ax.fill_between(x_grid, y_hat - 1.96 * se_line, y_hat + 1.96 * se_line, color=col, alpha=0.17, lw=0, zorder=3)
        ax.plot(x_grid, y_hat, color=col, lw=1.3, zorder=4)

        ax.set_title(f"{lbl} (n={n_d})", fontsize=5.55, fontweight="bold", color=col, loc="left", pad=3)
        # Put r badge in clean top-left corner (always clear of positive-slope ribbon!)
        ax.text(
            0.05,
            0.94,
            f"r={fmt_signed(r_val, 2)}",
            transform=ax.transAxes,
            fontsize=5.15,
            fontweight="bold",
            color=col,
            ha="left",
            va="top",
        )
        ax.set_xlim(-2.9, 2.9)
        ax.set_ylim(-2.85, 3.45)
        ax.set_xticks([-2, 0, 2])
        ax.set_yticks([-2, 0, 2])
        if r_i == 0:
            ax.set_xticklabels([])
        if c_i > 0:
            ax.set_yticklabels([])
        ax.tick_params(labelsize=5.0, pad=1.5)

    # 6th card: Overlaid regression slopes across all 5 groups
    ax_ov = fig.add_subplot(sub_gs[1, 2])
    axes.append(ax_ov)
    ax_ov.set_facecolor("#F6F8FA")
    ax_ov.plot([-2.9, 2.9], [0, 0], color="#CBD5E1", lw=0.55, zorder=0)
    # Stop vertical axis line cleanly above bottom label so ZERO stroke crosses text!
    ax_ov.plot([0, 0], [-1.35, 2.9], color="#CBD5E1", lw=0.55, zorder=0)
    x_grid = np.linspace(-2.2, 2.2, 60)
    for grp, lbl, col in specs:
        ez, ea, r_val, _ = pa_res[grp]
        slope, intercept = np.polyfit(ez, ea, 1)
        lw = 1.65 if grp in ("AD", "Control") else 1.2
        ls = "--" if grp == "Control" else "-"
        ax_ov.plot(x_grid, slope * x_grid + intercept, color=col, lw=lw, ls=ls, zorder=3)
    ax_ov.set_title("All 5 slopes", fontsize=5.55, fontweight="bold", color=C_TEXT, loc="left", pad=3)
    ax_ov.text(0.5, 0.05, "All positive\n(not AD-only)", transform=ax_ov.transAxes,
               fontsize=5.05, color=C_SUB, ha="center", va="bottom", linespacing=1.18)
    ax_ov.set_xlim(-2.9, 2.9)
    ax_ov.set_ylim(-2.9, 2.9)
    ax_ov.set_xticks([-2, 0, 2])
    ax_ov.set_yticks([-2, 0, 2])
    ax_ov.set_yticklabels([])
    ax_ov.tick_params(labelsize=5.0, pad=1.5)

    axes[4].set_xlabel("ZNF335 rank residual (SD)", fontsize=5.5, color=C_TEXT)
    axes[0].set_ylabel("ANKLE2 residual (SD)", fontsize=5.5, color=C_TEXT)
    axes[3].set_ylabel("ANKLE2 residual (SD)", fontsize=5.5, color=C_TEXT)

    pos0 = axes[0].get_position()
    fig.text(pos0.x0, pos0.y1 + 0.025, "PsychAD DLPFC IN co-expression (donor rank residuals)",
             fontsize=6.35, fontweight="bold", color=C_TEXT, ha="left", va="bottom")

    return axes


def draw_panel_c(fig, gs_slot, ins_cnt: pd.DataFrame, rx_co: pd.DataFrame):
    """Bottom-right: Rexach INS 2D donor scatter + top (ZNF335) & right (ANKLE2) KDE mountains."""
    sub_gs = gridspec.GridSpecFromSubplotSpec(
        2,
        2,
        subplot_spec=gs_slot,
        width_ratios=[4.0, 1.4],
        height_ratios=[1.3, 4.0],
        wspace=0.06,
        hspace=0.06,
    )
    ax_top = fig.add_subplot(sub_gs[0, 0])
    ax_main = fig.add_subplot(sub_gs[1, 0])
    ax_right = fig.add_subplot(sub_gs[1, 1])

    groups = [
        ("Control", "Control (8)", C_CTRL, "o", "--"),
        ("AD", "AD (10)", C_AD, "s", "-"),
        ("PSP", "PSP 4R (10)", C_TAU, "^", "-"),
        ("PiD-bvFTD", "PiD 3R (8)", C_PID, "D", "-"),
    ]
    ins_r = rx_co[rx_co["region"] == "INS"].set_index("group")["r"].to_dict()

    x_lo = min(3.10, float(ins_cnt["ZNF335_log2CPM"].min()) - 0.15)
    x_hi = max(4.92, float(ins_cnt["ZNF335_log2CPM"].max()) + 0.15)
    y_lo = min(2.95, float(ins_cnt["ANKLE2_log2CPM"].min()) - 0.15)
    y_hi = max(5.55, float(ins_cnt["ANKLE2_log2CPM"].max()) + 0.15)
    x_grid = np.linspace(x_lo, x_hi, 180)
    y_grid = np.linspace(y_lo, y_hi, 180)

    # Clean subtle background with NO interior gridlines (zero legend-stroke collision!)
    ax_main.set_facecolor("#FAFBFD")

    max_dx = 0.0
    for grp, lbl, col, mk, ls in groups:
        sub = ins_cnt[ins_cnt["group"] == grp]
        xv = sub["ZNF335_log2CPM"].to_numpy(float)
        yv = sub["ANKLE2_log2CPM"].to_numpy(float)

        ax_main.scatter(xv, yv, s=22, marker=mk, color=col, edgecolors="white", linewidths=0.5, alpha=0.92, zorder=4)
        slope, intercept = np.polyfit(xv, yv, 1)
        xl = np.linspace(xv.min(), xv.max(), 40)
        ax_main.plot(xl, slope * xl + intercept, color=col, lw=1.25, ls=ls, alpha=0.88, zorder=3)

        kde_x = gaussian_kde(xv, bw_method=0.65)
        dx = kde_x(x_grid)
        max_dx = max(max_dx, float(dx.max()))
        ax_top.fill_between(x_grid, 0, dx, color=col, alpha=0.16, zorder=2)
        ax_top.plot(x_grid, dx, color=col, lw=1.15, ls=ls, zorder=3)

        kde_y = gaussian_kde(yv, bw_method=0.65)
        dy = kde_y(y_grid)
        ax_right.fill_betweenx(y_grid, 0, dy, color=col, alpha=0.16, zorder=2)
        ax_right.plot(dy, y_grid, color=col, lw=1.15, ls=ls, zorder=3)
        med_y = float(np.median(yv))
        ax_right.scatter(0.06, med_y, s=16, marker=mk, color=col, edgecolors="white", linewidths=0.4, zorder=5)

    # Place top KDE note cleanly in sky headroom ABOVE all KDE curves!
    ax_top.set_ylim(0, max_dx * 1.48)
    ax_top.text(0.02, 0.96, "ZNF335 peaks overlap", transform=ax_top.transAxes,
                fontsize=5.05, fontstyle="italic", color=C_SUB, ha="left", va="top")

    ax_right.annotate(
        "",
        xy=(1.55, 4.18),
        xytext=(1.55, 4.96),
        arrowprops=dict(arrowstyle="->", color=C_TEXT, lw=0.95),
        zorder=5,
    )
    ax_right.text(1.68, 4.98, "Ctrl", fontsize=5.05, fontweight="bold", color=C_CTRL, ha="left", va="center")
    ax_right.text(1.68, 4.58, "AD*", fontsize=5.05, fontweight="bold", color=C_AD, ha="left", va="center")
    ax_right.text(1.68, 4.28, "PSP†", fontsize=5.05, fontweight="bold", color=C_TAU, ha="left", va="center")
    ax_right.text(1.68, 3.96, "PiD*", fontsize=5.05, fontweight="bold", color=C_PID, ha="left", va="center")

    handles = [
        mlines.Line2D([], [], color=col, marker=mk, ms=3.7, ls=ls, lw=1.15,
                      label=f"{lbl} · r={fmt_signed(ins_r[grp], 2)}")
        for grp, lbl, col, mk, ls in groups
    ]
    ax_main.legend(
        handles=handles,
        loc="lower right",
        fontsize=5.05,
        handlelength=1.35,
        handletextpad=0.4,
        labelspacing=0.22,
        borderpad=0.3,
        frameon=True,
        facecolor="white",
        edgecolor=C_RULE,
        framealpha=0.96,
    )

    ax_main.set_xlim(x_lo, x_hi)
    ax_main.set_ylim(y_lo, y_hi)
    ax_main.set_xticks([3.5, 4.0, 4.5])
    ax_main.set_yticks([3.5, 4.0, 4.5, 5.0, 5.5])
    ax_main.set_xlabel("ZNF335 unadjusted log₂(CPM + 0.5)")
    ax_main.set_ylabel("ANKLE2 log₂(CPM + 0.5)", labelpad=2.5)

    ax_top.set_xlim(x_lo, x_hi)
    ax_top.set_xticks([])
    ax_top.set_yticks([])
    ax_top.spines["left"].set_visible(False)
    ax_top.spines["bottom"].set_color(C_RULE)

    ax_right.set_ylim(y_lo, y_hi)
    ax_right.set_xlim(0, 2.65)
    ax_right.set_xticks([])
    ax_right.set_yticks([])
    ax_right.spines["bottom"].set_visible(False)
    ax_right.spines["left"].set_color(C_RULE)

    pos_t = ax_top.get_position()
    fig.text(pos_t.x0, pos_t.y1 + 0.012, "Rexach INS (n = 36): ANKLE2 shift & co-expression",
             fontsize=6.35, fontweight="bold", color=C_TEXT, ha="left", va="bottom")

    return ax_top, ax_main, ax_right


def main():
    pa_de, pa_ct, pa_co, pa_res, rx_de, rx_co, ins_cnt = load_all()

    fig_w_in = 183.0 / 25.4
    fig_h_in = 170.0 / 25.4
    fig = plt.figure(figsize=(fig_w_in, fig_h_in), dpi=600)

    outer = gridspec.GridSpec(
        2,
        2,
        figure=fig,
        height_ratios=[1.08, 1.28],
        width_ratios=[1.02, 1.0],
        left=0.098,
        right=0.980,
        top=0.872,
        bottom=0.095,
        wspace=0.42,
        hspace=0.28,
    )

    ax_a = fig.add_subplot(outer[0, :])
    aux_a = draw_panel_a(fig, ax_a, pa_de, pa_ct, pa_co, rx_de, rx_co)
    axes_b = draw_panel_b(fig, outer[1, 0], pa_res)
    ax_c_top, ax_c_main, ax_c_right = draw_panel_c(fig, outer[1, 1], ins_cnt, rx_co)

    add_panel_letter(fig, ax_a, "a", dx_pt=-40.0, dy_pt=18.0)
    add_panel_letter(fig, axes_b[0], "b", dx_pt=-40.0, dy_pt=14.0)
    add_panel_letter(fig, ax_c_top, "c", dx_pt=-30.0, dy_pt=4.0)

    fig.text(
        0.020,
        0.014,
        "* Primary Holm-adjusted P < 0.05 (AD vs Ctrl: Holm2; non-AD & AD−Tauop: Holm6 = 0.037; INS AD/PiD ANKLE2: Holm6 = 0.044 / 0.0026). "
        "† INS PSP ANKLE2: Holm2 = 0.031, Holm6 = 0.061.\n"
        "‡ PsychAD FTD (n=10) is exploratory; Rexach V1 AD (4/5 ZNF335) gated out. All 5 non-AD ZNF335 95% CIs span both 0 and −0.10 (inconclusive for dual decrease).",
        fontsize=5.05,
        color=C_SUB,
        ha="left",
        va="bottom",
        linespacing=1.35,
    )

    stem = OUT_DIR / "SuppFig_S6_v2_cross_tauopathy_infographic"
    fig.canvas.draw()

    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_a] + axes_b,
        panel_ids=["a", "b1", "b2", "b3", "b4", "b5", "b6"],
        row_groups=[["b1", "b2", "b3"], ["b4", "b5", "b6"]],
        column_groups=[["b1", "b4"], ["b2", "b5"], ["b3", "b6"]],
        exclude_axes=aux_a + [ax_c_top, ax_c_main, ax_c_right],
        exemptions=[
            {
                "panels": ["a"],
                "checks": ["row", "column", "panel-width"],
                "reason": "Full-width top hero bubble matrix spans both lower columns.",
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
    print("Exported:", f"{stem}.pdf / .svg / .png / .tiff")


if __name__ == "__main__":
    main()
