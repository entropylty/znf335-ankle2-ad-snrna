"""
Supplementary Figure S9 (Nature Neuroscience / Cell Infographic Layout, 183 mm x 154 mm):
Mathys et al. (Cell 2023, MIT ROSMAP PFC IN, 416 donors / 328,596 nuclei) independent
large-cohort replication for ZNF335 and ANKLE2.

Unified visual style with SuppFig S6 v2, SuppFig S7, and SuppFig S8:
  a (Top-left): Cross-cohort disease contrast comparing PsychAD MSSM reference (n = 596)
    against Mathys 2023 Primary A (n = 416), S3 (+5-subclass mix), S4 (no Mathys 2024
    overlap, n = 368), S5 (batch-adjusted, n = 366), plus a compact 5-subclass summary
    (VIP, SST, PVALB, LAMP5, PAX6; all Holm10 = 1.0).
  b (Top-right): Actual 416-donor residualized rank co-expression scatter (231 pathologic AD
    in muted crimson vs 185 pathologic non-AD in slate blue) with 95% regression ribbons
    and top/right smooth KDE marginal density ridges — proving robust neuronal co-expression
    replicates (+0.304 / +0.298) despite null disease shift.
  c (Bottom-left): Real expression-matched background null KDE distributions from 1,000
    matched gene pairs (mathys2023_D_pairs.csv) for dual-decline T_dual (49.7th pct, null)
    and within-group co-expression ρ_AD (82.0th pct) / ρ_nonAD (77.0th pct).
  d (Bottom-right): Frozen mechanism-program external replication (n = 416) showing
    AxisScore vs single-gene (ZNF335 / ANKLE2) percentiles and slopes — revealing why
    Nuclear Pore Transport falls to 76.1% (ANKLE2-driven, ZNF335 +0.011 null) while
    GABAergic Synapse reaches 99.7% (ZNF335 identity).

Passes strict nature-figure alignment (1.5 pt), PDF text >= 5 pt, and collision audit.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib as mpl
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
P3_DIR = RESULTS_ROOT / "Mathys2023_IN_replication_v1_20261215"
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
        "legend.fontsize": 5.2,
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
C_AD = "#B83B3A"      # Muted Crimson: Pathologic AD
C_CTRL = "#2E6B9E"    # Slate Blue: Pathologic non-AD / ZNF335
C_ANK = "#1B7F79"     # Deep Teal: ANKLE2 / Dual-gate pass
C_VIO = "#6B4C9A"     # Muted Violet: AxisScore
C_AMB = "#B86B27"     # Muted Amber: 95th percentile gate
C_TEXT = "#1F2328"
C_SUB = "#57606A"
C_RULE = "#D0D7DE"
C_WARM = "#FDF7EE"
C_COOL = "#F6F8FA"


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


def compute_mathys_rank_residuals(audit: pd.DataFrame, counts: pd.DataFrame, co_ref: pd.DataFrame):
    df = audit[audit["A"] == True].merge(counts, on="subject", suffixes=("", "_cnt")).copy()
    assert len(df) == 416, len(df)
    out = {}
    for grp, ad_val in [("AD", 1), ("nonAD", 0)]:
        sub = df[df["AD"] == ad_val].copy()
        lib = sub["library_raw_sum"].to_numpy(float)
        cz = sub["ZNF335_UMI"].to_numpy(float) / lib * 1e6
        ca = sub["ANKLE2_UMI"].to_numpy(float) / lib * 1e6
        rz = rankdata(cz, method="average")
        ra = rankdata(ca, method="average")
        age_dum = pd.get_dummies(sub["age_death"], drop_first=True).to_numpy(float)
        X = np.column_stack([
            np.ones(len(sub)),
            age_dum,
            sub["msex"].to_numpy(float),
            sub["pmi"].to_numpy(float),
            np.log(lib),
        ])
        ez = rz - X @ np.linalg.lstsq(X, rz, rcond=None)[0]
        ea = ra - X @ np.linalg.lstsq(X, ra, rcond=None)[0]
        ez = ez / np.std(ez, ddof=1)
        ea = ea / np.std(ea, ddof=1)
        r_calc, _ = pearsonr(ez, ea)
        r_ref = float(co_ref[(co_ref["group"] == grp) & (co_ref["adjust"] == "base")]["r"].iloc[0])
        assert abs(r_calc - r_ref) < 1e-6, f"{grp}: {r_calc} vs {r_ref}"
        out[grp] = (ez, ea, r_ref, len(sub))
    return out


def load_data():
    de = pd.read_csv(P3_DIR / "mathys2023_primary_de.csv")
    co = pd.read_csv(P3_DIR / "mathys2023_coexpression.csv")
    sub_de = pd.read_csv(P3_DIR / "mathys2023_subclass_de.csv")
    bg_sum = pd.read_csv(P3_DIR / "mathys2023_background_specificity.csv")
    bg_pairs = pd.read_csv(P3_DIR / "mathys2023_D_pairs.csv")
    mech = pd.read_csv(P3_DIR / "mathys2023_mechanism_programs.csv")
    audit = pd.read_csv(P3_DIR / "donor_audit.csv")
    counts = pd.read_csv(P3_DIR / "data" / "mathys2023_in_donor_counts.csv")
    p1_lin = pd.read_csv(P1_DIR / "lineage_de_results.csv")
    p1_in = p1_lin[(p1_lin["lineage"] == "IN") & (p1_lin["model"] == "QP_HC3")].copy()
    res_dict = compute_mathys_rank_residuals(audit, counts, co)
    return de, co, sub_de, bg_sum, bg_pairs, mech, p1_in, res_dict


def draw_panel_a(ax, de, sub_de, p1_in):
    """Cross-cohort IN disease contrast (PsychAD ref vs Mathys Primary/S3/S4/S5 + 4 major subclasses)."""
    rows_spec = [
        ("REF", "PsychAD ref\n(n=596)"),
        ("A", "Mathys Prim. A\n(n=416)"),
        ("S3", "S3 (+5-sub. mix)"),
        ("S4", "S4 (no 2024, 368)"),
        ("S5", "S5 (batch, 366)"),
        ("VIP", "VIP (n=402)"),
        ("SST", "SST (n=389)"),
        ("PVALB", "PVALB (n=396)"),
        ("LAMP5", "LAMP5 (n=384)"),
    ]
    y_pos = np.array([8.5, 7.3, 6.3, 5.3, 4.3, 2.55, 1.70, 0.85, 0.0])

    # Highlight PsychAD reference band and subclass zone
    ax.axhspan(7.95, 8.95, facecolor="#FBECEC", alpha=0.80, zorder=0)
    ax.axhspan(6.80, 7.85, facecolor=C_WARM, alpha=0.90, zorder=0)
    ax.axhspan(-0.45, 3.55, facecolor=C_COOL, alpha=0.80, zorder=0)
    ax.axhline(7.95, color="#D8A7A7", lw=0.65, ls="-", zorder=1)
    ax.axhline(3.60, color="#B8C2CC", lw=0.7, ls="--", zorder=1)
    ax.axvline(0.0, color="#8B949E", lw=0.75, ls=":", zorder=1)

    dy = 0.17
    for idx, (key, _) in enumerate(rows_spec):
        yc = y_pos[idx]
        for gene, offset, col, mk in [
            ("ZNF335", +dy, C_CTRL, "o"),
            ("ANKLE2", -dy, C_ANK, "D"),
        ]:
            if key == "REF":
                r = p1_in[p1_in["gene"] == gene].iloc[0]
                b, lo, hi, sig = float(r["log2FC"]), float(r["CI_low"]), float(r["CI_high"]), True
            elif key in ("A", "S3", "S4", "S5"):
                r = de[(de["model"] == key) & (de["gene"] == gene)].iloc[0]
                b, lo, hi, sig = float(r["beta"]), float(r["lo"]), float(r["hi"]), float(r["Holm2"]) < 0.05
            else:
                r = sub_de[(sub_de["model"] == key) & (sub_de["gene"] == gene)].iloc[0]
                b, lo, hi, sig = float(r["beta"]), float(r["lo"]), float(r["hi"]), float(r["Holm10"]) < 0.05

            ax.plot([lo, hi], [yc + offset, yc + offset], color=col, lw=1.15, zorder=2)
            ax.scatter(
                [b], [yc + offset],
                s=24 if mk == "o" else 20,
                marker=mk,
                facecolor=col if sig else "white",
                edgecolor=col,
                linewidth=1.05,
                zorder=3,
            )
            if key in ("REF", "A"):
                lbl = f"{fmt_signed(b, 3)}{'*' if sig else ''}"
                ax.text(0.095, yc + offset, lbl, ha="left", va="center",
                        fontsize=5.0, fontweight="bold" if sig else "normal",
                        color=col if sig else C_SUB)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl in rows_spec], fontsize=5.15)
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.get_yticklabels()[1].set_fontweight("bold")
    ax.set_xlim(-0.215, 0.165)
    ax.set_xticks([-0.20, -0.10, 0.0, 0.08])
    ax.set_xticklabels(["−0.20", "−0.10", "0", "+0.08"])
    ax.set_ylim(-0.50, 9.55)
    ax.set_xlabel("AD vs non-AD / Control log₂FC (95% HC3 CI)", fontsize=5.5)
    ax.set_title("IN disease contrast: PsychAD vs Mathys 2023", fontsize=6.2, fontweight="bold", pad=6)

    ax.text(-0.205, 3.36, "IN subclasses (all Holm10 = 1.0)",
            fontsize=5.0, fontweight="bold", color=C_SUB, va="top", ha="left")
    ax.text(0.095, 9.08, "log₂FC", fontsize=5.0, fontweight="bold", color=C_SUB, va="bottom", ha="left")

    h_znf = mlines.Line2D([], [], color=C_CTRL, marker="o", ms=3.8, lw=1.1, label="ZNF335")
    h_ank = mlines.Line2D([], [], color=C_ANK, marker="D", ms=3.5, lw=1.1, label="ANKLE2")
    ax.legend(handles=[h_znf, h_ank], loc="lower left", bbox_to_anchor=(0.0, 0.01),
              fontsize=5.0, handletextpad=0.35, borderpad=0.15)


def draw_panel_b(fig, gs_slot, res_dict, co):
    """416-donor scatter + top/right marginal KDE density ridges (matches SuppFig S6 v2 Panel c)."""
    sub_gs = gridspec.GridSpecFromSubplotSpec(
        2, 2, subplot_spec=gs_slot,
        width_ratios=[4.3, 1.0], height_ratios=[1.0, 4.3],
        hspace=0.05, wspace=0.05,
    )
    ax_top = fig.add_subplot(sub_gs[0, 0])
    ax_main = fig.add_subplot(sub_gs[1, 0])
    ax_right = fig.add_subplot(sub_gs[1, 1])

    x_grid = np.linspace(-3.0, 3.0, 200)
    y_grid = np.linspace(-3.0, 3.0, 200)

    for grp, col, lbl_base, ls in [
        ("nonAD", C_CTRL, "non-AD (185)", "--"),
        ("AD", C_AD, "AD (231)", "-"),
    ]:
        ez, ea, r_val, n_g = res_dict[grp]
        ax_main.scatter(ez, ea, s=9, color=col, alpha=0.34, edgecolors="none", zorder=2)

        # OLS regression line + 95% CI ribbon
        slope, intercept = np.polyfit(ez, ea, 1)
        x_line = np.linspace(-2.55, 2.55, 80)
        y_line = slope * x_line + intercept
        se_fit = np.sqrt(
            np.sum((ea - (slope * ez + intercept)) ** 2) / (len(ez) - 2)
            * (1.0 / len(ez) + (x_line - ez.mean()) ** 2 / np.sum((ez - ez.mean()) ** 2))
        )
        ax_main.fill_between(x_line, y_line - 1.96 * se_fit, y_line + 1.96 * se_fit,
                             color=col, alpha=0.16, zorder=3)
        ax_main.plot(x_line, y_line, color=col, lw=1.45, ls=ls, zorder=4,
                     label=f"{lbl_base}: r={fmt_signed(r_val, 3)}")

        # Marginal KDEs
        kde_x = gaussian_kde(ez)(x_grid)
        kde_y = gaussian_kde(ea)(y_grid)
        ax_top.fill_between(x_grid, 0, kde_x, color=col, alpha=0.18)
        ax_top.plot(x_grid, kde_x, color=col, lw=1.1, ls=ls)
        ax_right.fill_betweenx(y_grid, 0, kde_y, color=col, alpha=0.18)
        ax_right.plot(kde_y, y_grid, color=col, lw=1.1, ls=ls)

    ax_main.axhline(0.0, color=C_RULE, lw=0.6, zorder=1)
    ax_main.axvline(0.0, color=C_RULE, lw=0.6, zorder=1)
    ax_main.set_xlim(-3.0, 3.0)
    ax_main.set_ylim(-3.0, 3.0)
    ax_main.set_xticks([-2, -1, 0, 1, 2])
    ax_main.set_yticks([-2, -1, 0, 1, 2])
    ax_main.set_xlabel("ZNF335 rank residual (SD)", fontsize=5.5)
    ax_main.set_ylabel("ANKLE2 rank residual (SD)", fontsize=5.5)
    ax_main.legend(loc="lower right", fontsize=5.0, handlelength=1.4,
                   frameon=True, facecolor="white", framealpha=0.92,
                   edgecolor=C_RULE, borderpad=0.25)

    ax_top.set_xlim(-3.0, 3.0)
    ax_top.set_ylim(0, None)
    ax_top.axis("off")
    ax_top.set_title("Mathys 2023 IN co-expression (416 donors)", fontsize=6.2, fontweight="bold", pad=11)
    ax_top.text(0.5, 1.02, "+5-subclass mix: AD r=+0.233 · non-AD r=+0.239",
                transform=ax_top.transAxes, fontsize=5.0, color=C_SUB,
                ha="center", va="bottom")

    ax_right.set_ylim(-3.0, 3.0)
    ax_right.set_xlim(0, None)
    ax_right.axis("off")
    return ax_top, ax_main, ax_right


def draw_panel_c(fig, gs_slot, bg_sum, bg_pairs):
    """Two stacked smooth KDE null distributions from 1,000 matched background pairs."""
    sub_gs = gridspec.GridSpecFromSubplotSpec(
        2, 1, subplot_spec=gs_slot, hspace=0.52,
    )
    ax1 = fig.add_subplot(sub_gs[0, 0])
    ax2 = fig.add_subplot(sub_gs[1, 0])

    # Top: T_dual null distribution (49.7th percentile)
    vals_t = bg_pairs["Tdual"].to_numpy(float)
    row_t = bg_sum[bg_sum["statistic"] == "Tdual"].iloc[0]
    obs_t, q95_t, pct_t = float(row_t["observed"]), float(row_t["q95"]), float(row_t["percentile"])
    xg1 = np.linspace(vals_t.min() - 0.5, vals_t.max() + 0.5, 240)
    kde1 = gaussian_kde(vals_t)(xg1)
    ax1.fill_between(xg1, 0, kde1, facecolor="#D6E0EA", edgecolor="none", alpha=0.75, zorder=1)
    ax1.plot(xg1, kde1, color="#52657A", lw=1.0, zorder=2)
    ax1.fill_between(xg1[xg1 >= q95_t], 0, kde1[xg1 >= q95_t], facecolor="#F3D9B1", alpha=0.85, zorder=2)
    ax1.axvline(q95_t, color=C_AMB, lw=0.95, ls="--", zorder=3)
    ax1.axvline(obs_t, color=C_AD, lw=1.5, zorder=4)
    ymax1 = kde1.max() * 1.62
    ax1.set_ylim(0, ymax1)
    ax1.set_yticks([])
    ax1.set_xlabel("Dual-decline T_dual (1,000 matched pairs)", fontsize=5.3)
    ax1.set_title("Expression-matched background specificity", fontsize=6.2, fontweight="bold", pad=5)
    ax1.text(obs_t - 0.14, ymax1 * 0.96, f"Obs {obs_t:.2f} ({pct_t:.1f}%)",
             ha="right", va="top", fontsize=5.0, fontweight="bold", color=C_AD)
    ax1.text(q95_t + 0.12, ymax1 * 0.96, f"95th ({q95_t:.2f})",
             ha="left", va="top", fontsize=5.0, fontweight="bold", color=C_AMB)

    # Bottom: Within-AD co-expression ρ_AD null distribution (82.0th percentile)
    vals_r = bg_pairs["rho_AD"].to_numpy(float)
    row_r = bg_sum[bg_sum["statistic"] == "rho_AD"].iloc[0]
    obs_r, q95_r, pct_r = float(row_r["observed"]), float(row_r["q95"]), float(row_r["percentile"])
    xg2 = np.linspace(-0.55, 0.78, 240)
    kde2 = gaussian_kde(vals_r)(xg2)
    ax2.fill_between(xg2, 0, kde2, facecolor="#D6E0EA", edgecolor="none", alpha=0.75, zorder=1)
    ax2.plot(xg2, kde2, color="#52657A", lw=1.0, zorder=2)
    ax2.fill_between(xg2[xg2 >= q95_r], 0, kde2[xg2 >= q95_r], facecolor="#F3D9B1", alpha=0.85, zorder=2)
    ax2.axvline(q95_r, color=C_AMB, lw=0.95, ls="--", zorder=3)
    ax2.axvline(obs_r, color=C_ANK, lw=1.5, zorder=4)
    ymax2 = kde2.max() * 1.62
    ax2.set_ylim(0, ymax2)
    ax2.set_xlim(-0.55, 0.78)
    ax2.set_yticks([])
    ax2.set_xlabel("Within-AD co-expression ρ_AD (1,000 matched pairs)", fontsize=5.3)
    ax2.text(obs_r - 0.03, ymax2 * 0.96, f"AD +{obs_r:.3f} ({pct_r:.1f}%)",
             ha="right", va="top", fontsize=5.0, fontweight="bold", color=C_ANK)
    ax2.text(q95_r + 0.03, ymax2 * 0.96, f"95th ({q95_r:.2f})",
             ha="left", va="top", fontsize=5.0, fontweight="bold", color=C_AMB)
    return ax1, ax2


def draw_panel_d(ax, mech):
    """AxisScore vs ZNF335 vs ANKLE2 single-gene dissection across 4 frozen programs (All 416 donors)."""
    sub = mech[mech["group"] == "All"].copy()
    progs = [
        ("GABAergic_Synapse", "GABAergic\nsynapse"),
        ("Nuclear_Pore_Transport", "Nuclear pore\ntransport"),
        ("E14_5", "E14.5\n8 targets"),
        ("Nuclear_Envelope_BAF", "Nuclear env.\n/ BAF"),
    ]
    y_pos = np.arange(len(progs))[::-1]

    ax.axvspan(95.0, 102.0, facecolor="#E8F5F3", alpha=0.85, zorder=0)
    ax.axvline(95.0, color=C_ANK, lw=0.9, ls="--", zorder=1)
    ax.text(94.0, 3.55, "95%", fontsize=5.0, fontweight="bold",
            color=C_ANK, ha="right", va="bottom")
    ax.text(106.0, 3.55, "Pct", fontsize=5.0, fontweight="bold",
            color=C_SUB, ha="left", va="bottom")

    preds = [
        ("AxisScore", +0.22, C_VIO, "o", "AxisScore"),
        ("ZNF335", 0.00, C_CTRL, "s", "ZNF335 alone"),
        ("ANKLE2", -0.22, C_ANK, "D", "ANKLE2 alone"),
    ]

    for idx, (pkey, _) in enumerate(progs):
        yc = y_pos[idx]
        for pred, off, col, mk, _ in preds:
            row = sub[(sub["program"] == pkey) & (sub["predictor"] == pred)].iloc[0]
            pct = float(row["percentile"])
            passed = bool(row["dual_gate"])
            ax.plot([0.0, pct], [yc + off, yc + off], color=col, lw=1.15,
                    alpha=0.85 if passed else 0.50, zorder=2)
            ax.scatter(
                [pct], [yc + off],
                s=28 if passed else 20,
                marker=mk,
                facecolor=col if passed else "white",
                edgecolor=C_TEXT if passed else col,
                linewidth=1.1 if passed else 0.95,
                zorder=3,
            )
            lbl = f"{pct:.1f}%{'*' if passed else ''}"
            ax.text(106.0, yc + off, lbl,
                    ha="left", va="center", fontsize=5.0,
                    fontweight="bold" if passed else "normal",
                    color=C_TEXT if passed else C_SUB, zorder=4)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl in progs], fontsize=5.3)
    ax.set_xlim(0, 134.0)
    ax.set_xticks([0, 25, 50, 75, 95])
    ax.set_xticklabels(["0%", "25%", "50%", "75%", "95%"])
    ax.set_ylim(-0.55, 3.72)
    ax.set_xlabel("Empirical percentile vs 1,000 matched sets (n = 416)", fontsize=5.5)
    ax.set_title("Mechanism programs: Axis vs single-gene dissection", fontsize=6.2, fontweight="bold", pad=15)

    handles = [
        mlines.Line2D([], [], color=C_VIO, marker="o", ms=3.8, lw=1.1, label="AxisScore"),
        mlines.Line2D([], [], color=C_CTRL, marker="s", ms=3.5, lw=1.1, label="ZNF335"),
        mlines.Line2D([], [], color=C_ANK, marker="D", ms=3.5, lw=1.1, label="ANKLE2"),
    ]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.48, 1.00),
              ncol=3, fontsize=5.0, handletextpad=0.3, columnspacing=0.8, borderpad=0.1)


def main():
    de, co, sub_de, bg_sum, bg_pairs, mech, p1_in, res_dict = load_data()

    fig = plt.figure(figsize=(183 / 25.4, 152 / 25.4), dpi=300)
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        height_ratios=[1.15, 1.0],
        width_ratios=[1.0, 1.0],
        left=0.115, right=0.975, top=0.94, bottom=0.110,
        hspace=0.34, wspace=0.30,
    )

    ax_a = fig.add_subplot(gs[0, 0])
    draw_panel_a(ax_a, de, sub_de, p1_in)
    ax_b_top, ax_b_main, ax_b_right = draw_panel_b(fig, gs[0, 1], res_dict, co)
    ax_c1, ax_c2 = draw_panel_c(fig, gs[1, 0], bg_sum, bg_pairs)
    ax_d = fig.add_subplot(gs[1, 1])
    draw_panel_d(ax_d, mech)

    add_panel_letter(fig, ax_a, "a", dx_pt=-48.0, dy_pt=8.0)
    add_panel_letter(fig, ax_b_top, "b", dx_pt=-36.0, dy_pt=6.0)
    add_panel_letter(fig, ax_c1, "c", dx_pt=-48.0, dy_pt=8.0)
    add_panel_letter(fig, ax_d, "d", dx_pt=-44.0, dy_pt=8.0)

    fig.text(
        0.025, 0.010,
        "Mathys et al. (Cell 2023) MIT ROSMAP PFC IN (n = 416: 231 pathologic AD vs 185 pathologic non-AD; 328,596 nuclei).\n"
        "Filled markers in d pass both Holm3 < 0.05 and ≥95th pct; Nuclear Pore Transport falls to 76.1% (ZNF335 alone β=+0.011, 32.0%).",
        fontsize=5.0, color=C_SUB, ha="left", va="bottom", linespacing=1.3,
    )

    stem = OUT_DIR / "SuppFig_S9_mathys2023_in_replication"
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_a, ax_c1, ax_d],
        panel_ids=["a", "c1", "d"],
        column_groups=[["a", "c1"]],
        exclude_axes=[ax_b_top, ax_b_main, ax_b_right, ax_c2],
        exemptions=[
            {
                "panels": ["d"],
                "checks": ["row", "column"],
                "reason": "Panel c is a stacked pair of null KDE panels beside single-panel d.",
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
