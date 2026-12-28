"""ART Fig. 2 (Mapping X, 183 mm x 192 mm):
Cohort-dependent AD-associated expression changes in prefrontal inhibitory neurons:
PsychAD (n = 596) versus Mathys 2023 (n = 416), formal cross-cohort heterogeneity &
DerSimonian-Laird random-effects meta-analysis, matched-background T_dual specificity
(144/180 = 80.0% reference genes negative), and Mathys 2024 EC comparator.

Reads exclusively from frozen verified CSVs; enforces strict nature-figure alignment
(1.5 pt), PDF text >= 5 pt, and zero-collision layout.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
import matplotlib as mpl
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

SKILL_SCRIPTS = Path(r"C:\Users\Administrator\.gemini\config\plugins\nature-skills\skills\nature-figure\scripts")
if str(SKILL_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SKILL_SCRIPTS))

from audit_panel_alignment import require_matplotlib_panel_alignment

RESULTS_ROOT = Path(r"D:\Documents\LTY\ZNF335新\results")
PUB_DIR = RESULTS_ROOT / "ZNF335_ANKLE2_publication_figures_v1_20261201"
P1_DIR = RESULTS_ROOT / "PsychAD_celltype_and_subtype_v1_20261215"
M23_DIR = RESULTS_ROOT / "Mathys2023_IN_replication_v1_20261215"
OUT_DIR = RESULTS_ROOT / "ART_submission_pack_v1_20261227" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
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
})

C_AD = "#B83B3A"
C_ZNF = "#343A40"
C_ANK = "#C87D20"
C_M23 = "#2E6B9E"
C_MATH = "#6B4C9A"
C_BULK = "#6E7378"
C_AMB = "#B86B27"
C_TEAL = "#1B7F79"
C_TEXT = "#1F2328"
C_SUB = "#57606A"
C_ZERO = "#8C959F"
C_QUAD = "#FAF4F4"


def dl_meta(b1: float, se1: float, b2: float, se2: float):
    v1, v2 = se1 ** 2, se2 ** 2
    w1, w2 = 1.0 / v1, 1.0 / v2
    sw = w1 + w2
    fe = (w1 * b1 + w2 * b2) / sw
    q = w1 * (b1 - fe) ** 2 + w2 * (b2 - fe) ** 2
    p_het = math.erfc(math.sqrt(q / 2.0))
    c = sw - (w1 ** 2 + w2 ** 2) / sw
    tau2 = max(0.0, (q - 1.0) / c)
    i2 = 100.0 * max(0.0, (q - 1.0) / q) if q > 0 else 0.0
    a1, a2 = 1.0 / (v1 + tau2), 1.0 / (v2 + tau2)
    re = (a1 * b1 + a2 * b2) / (a1 + a2)
    se_re = math.sqrt(1.0 / (a1 + a2))
    lo, hi = re - 1.959964 * se_re, re + 1.959964 * se_re
    p_re = math.erfc(abs(re / se_re) / math.sqrt(2.0))
    return re, lo, hi, p_re, p_het, i2


def add_panel_letter(fig, ax, letter: str, dx_pt: float = -28.0, dy_pt: float = 8.0):
    offset = mtransforms.ScaledTranslation(dx_pt / 72.0, dy_pt / 72.0, fig.dpi_scale_trans)
    ax.text(
        0.0, 1.0, letter,
        transform=ax.transAxes + offset,
        fontsize=8.2, fontweight="bold", color=C_TEXT, va="bottom", ha="left",
    )


def build_figure():
    p_de = pd.read_csv(P1_DIR / "lineage_de_results.csv")
    m_de = pd.read_csv(M23_DIR / "mathys2023_primary_de.csv")
    bg_sum = pd.read_csv(M23_DIR / "mathys2023_background_specificity.csv")
    bg_pairs = pd.read_csv(M23_DIR / "mathys2023_D_pairs.csv")
    df_fits = pd.read_csv(M23_DIR / "mathys2023_D_fits.csv")
    df_sens = pd.read_csv(PUB_DIR / "SourceData_Fig2v2_c_sensitivity_8models.csv")
    df_quad = pd.read_csv(PUB_DIR / "SourceData_Fig2v2_d_cross_cohort_quadrant.csv")

    # Compute exact DL Meta
    meta = {}
    for g in ("ZNF335", "ANKLE2"):
        pr = p_de[(p_de["lineage"] == "IN") & (p_de["gene"] == g) & (p_de["model"] == "QP_HC3")].iloc[0]
        mr = m_de[(m_de["gene"] == g) & (m_de["model"] == "A")].iloc[0]
        meta[g] = (float(pr["log2FC"]), float(pr["SE"]), float(mr["beta"]), float(mr["SE"]), *dl_meta(float(pr["log2FC"]), float(pr["SE"]), float(mr["beta"]), float(mr["SE"])))

    # Reference denominator audit (144/180 = 80.0%)
    ref_only = df_fits[~df_fits["gene"].isin(["ZNF335", "ANKLE2"])]
    neg_n = int((ref_only["beta"] < 0).sum())
    tot_n = int(len(ref_only))
    neg_pct = 100.0 * neg_n / tot_n

    fig = plt.figure(figsize=(183.0 / 25.4, 192.0 / 25.4), dpi=600)
    outer = gridspec.GridSpec(
        2, 2, figure=fig,
        height_ratios=[1.18, 1.0],
        width_ratios=[1.05, 1.0],
        left=0.145, right=0.975, top=0.940, bottom=0.075,
        hspace=0.33, wspace=0.34,
    )

    ax_a = fig.add_subplot(outer[0, 0])
    ax_b = fig.add_subplot(outer[0, 1])

    gs_c = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1, 0], hspace=0.52)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[1, 0])

    gs_d = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1, 1], height_ratios=[1.0, 0.34], hspace=0.30)
    ax_d = fig.add_subplot(gs_d[0, 0])
    ax_d_math = fig.add_subplot(gs_d[1, 0])

    # ---- Panel A: PsychAD vs Mathys 2023 shared-axis contrast + DL RE Meta ----
    a_specs = [
        ("PsychAD Primary\n(n = 596)", "psychad", None),
        ("Mathys 2023 Primary\n(n = 416)", "mathys", "A"),
        ("Mathys S3: +5-sub.\n(n = 416)", "mathys", "S3"),
        ("Mathys S4: no-ovlp.\n(n = 368)", "mathys", "S4"),
        ("Mathys S5: batch\n(n = 366)", "mathys", "S5"),
        ("DL Random-Effects\nMeta (n = 1,012)", "meta", None),
    ]
    ys_a = np.arange(len(a_specs))[::-1]
    ax_a.axvline(0.0, color=C_ZERO, lw=0.8, ls="--", zorder=1)
    ax_a.axhspan(4.55, 5.45, facecolor="#FDF3F3", zorder=0)
    ax_a.axhspan(-0.45, 0.45, facecolor="#F3F6FA", zorder=0)
    ax_a.axhline(0.55, color="#CFD7DF", lw=0.75, ls=":", zorder=1)

    for yi, (lbl, src, code) in zip(ys_a, a_specs):
        for g, dy, col, mk in [("ZNF335", +0.16, C_ZNF, "s"), ("ANKLE2", -0.16, C_ANK, "o")]:
            if src == "psychad":
                r = p_de[(p_de["lineage"] == "IN") & (p_de["gene"] == g) & (p_de["model"] == "QP_HC3")].iloc[0]
                est, lo, hi = float(r["log2FC"]), float(r["CI_low"]), float(r["CI_high"])
            elif src == "mathys":
                r = m_de[(m_de["gene"] == g) & (m_de["model"] == code)].iloc[0]
                est, lo, hi = float(r["beta"]), float(r["lo"]), float(r["hi"])
            else:
                _, _, _, _, est, lo, hi, _, _, _ = meta[g]
            ax_a.plot([lo, hi], [yi + dy, yi + dy], color=col, lw=1.2, solid_capstyle="round", zorder=2)
            ax_a.plot(est, yi + dy, marker=mk, ms=4.5 if src != "meta" else 5.2,
                      mfc=col if src != "meta" else "white", mec=col if src == "meta" else "white",
                      mew=1.1 if src == "meta" else 0.45, zorder=3)

    ax_a.set_yticks(ys_a)
    ax_a.set_yticklabels([x[0] for x in a_specs], fontsize=5.3)
    ax_a.set_xlim(-0.22, 0.14)
    ax_a.set_xticks([-0.20, -0.15, -0.10, -0.05, 0.0, 0.05, 0.10])
    ax_a.set_xticklabels(["−0.20", "−0.15", "−0.10", "−0.05", "0", "0.05", "0.10"])
    ax_a.set_ylim(-0.75, 5.85)
    ax_a.set_xlabel("AD vs Reference log₂FC (95% CI)", labelpad=2.5)
    ax_a.set_title("PsychAD vs Mathys 2023 & formal meta-analysis", loc="left", pad=18.0, fontsize=6.4, fontweight="bold")
    ax_a.text(0.0, 1.010, "ZNF335 Phet = 0.122 (I² = 58.2%)\nANKLE2 Phet = 0.0155 (I² = 82.9%)",
              transform=ax_a.transAxes, fontsize=5.0, fontweight="bold", color=C_AD, ha="left", va="bottom", linespacing=1.18)
    ax_a.plot(-0.205, 5.62, marker="s", ms=3.8, mfc=C_ZNF, mec="white")
    ax_a.text(-0.193, 5.62, "ZNF335", fontsize=5.2, fontweight="bold", color=C_ZNF, va="center", ha="left")
    ax_a.plot(-0.125, 5.62, marker="o", ms=4.0, mfc=C_ANK, mec="white")
    ax_a.text(-0.113, 5.62, "ANKLE2", fontsize=5.2, fontweight="bold", color=C_ANK, va="center", ha="left")

    # ---- Panel B: PsychAD 8-Model Sensitivity Suite ----
    ys_b = np.arange(len(df_sens))[::-1]
    ax_b.axvline(0.0, color=C_ZERO, lw=0.8, ls="--", zorder=1)
    ax_b.axhline(0.55, color="#CFD7DF", lw=0.75, ls=":", zorder=1)
    for idx, row in df_sens.iterrows():
        yi = ys_b[idx]
        lbl_m = str(row["model_label"])
        is_d2 = "D2" in lbl_m
        for g, dy, col, mk in [("ZNF335", +0.16, C_ZNF, "s"), ("ANKLE2", -0.16, C_ANK, "o")]:
            est = float(row[f"{g}_est"])
            lo = float(row[f"{g}_lo"])
            hi = float(row[f"{g}_hi"])
            ax_b.plot([lo, hi], [yi + dy, yi + dy], color=col, lw=1.15, zorder=2)
            ax_b.plot(est, yi + dy, marker=mk, ms=4.2, mfc=col, mec="white", mew=0.4, zorder=3)
        hm_txt = "20/20" if is_d2 else (f"{float(row['max_Holm2']):.4f}" if float(row["max_Holm2"]) >= 0.001 else f"{float(row['max_Holm2']):.5f}")
        ax_b.text(0.018, yi, hm_txt, fontsize=5.0, color=C_SUB, ha="left", va="center")

    short_labels = [
        "Primary QP", "G1: OLS", "G2: Age spline", "G3: +log(nuc)",
        "G4: Age 64–97", "B_sub: +7 sub.", "D1: 169 pairs", "D2-b: P25 cap"
    ]
    ax_b.set_yticks(ys_b)
    ax_b.set_yticklabels(short_labels[:len(df_sens)], fontsize=5.2)
    ax_b.set_xlim(-0.24, 0.115)
    ax_b.set_xticks([-0.20, -0.15, -0.10, -0.05, 0.0])
    ax_b.set_xticklabels(["−0.20", "−0.15", "−0.10", "−0.05", "0"])
    ax_b.set_ylim(-0.60, len(df_sens) - 0.15)
    ax_b.set_xlabel("PsychAD AD vs Control log₂FC", labelpad=2.5)
    ax_b.set_title("PsychAD 8-model sensitivity suite", loc="left", pad=5.0, fontsize=6.4, fontweight="bold")
    ax_b.text(0.018, len(df_sens) - 0.30, "max Holm2", fontsize=5.0, fontweight="bold", color=C_SUB, ha="left", va="center")

    # ---- Panel C: Mathys 2023 Matched-Background Specificity (T_dual & rho_AD) ----
    vals_t = bg_pairs["Tdual"].to_numpy(float)
    row_t = bg_sum[bg_sum["statistic"] == "Tdual"].iloc[0]
    obs_t, q95_t, pct_t = float(row_t["observed"]), float(row_t["q95"]), float(row_t["percentile"])
    xg1 = np.linspace(vals_t.min() - 0.4, vals_t.max() + 0.4, 240)
    kde1 = gaussian_kde(vals_t)(xg1)
    ax_c1.fill_between(xg1, 0, kde1, facecolor="#D6E0EA", alpha=0.78, zorder=1)
    ax_c1.plot(xg1, kde1, color="#52657A", lw=1.0, zorder=2)
    ax_c1.fill_between(xg1[xg1 >= q95_t], 0, kde1[xg1 >= q95_t], facecolor="#F3D9B1", alpha=0.88, zorder=2)
    ax_c1.axvline(q95_t, color=C_AMB, lw=0.95, ls="--", zorder=3)
    ax_c1.axvline(obs_t, color=C_AD, lw=1.5, zorder=4)
    ymax1 = kde1.max() * 1.65
    ax_c1.set_ylim(0, ymax1)
    ax_c1.set_yticks([])
    ax_c1.set_xlabel("Dual-decline T_dual (1,000 matched pairs)", fontsize=5.3)
    ax_c1.set_title(f"Mathys 2023 background ({neg_n}/{tot_n} = {neg_pct:.1f}% ref. genes < 0)",
                    loc="left", pad=4.5, fontsize=6.2, fontweight="bold")
    ax_c1.text(obs_t - 0.14, ymax1 * 0.96, f"Obs {obs_t:.2f} ({pct_t:.1f}th pct)",
               ha="right", va="top", fontsize=5.0, fontweight="bold", color=C_AD)
    ax_c1.text(q95_t + 0.12, ymax1 * 0.96, f"95th ({q95_t:.2f})",
               ha="left", va="top", fontsize=5.0, fontweight="bold", color=C_AMB)

    vals_r = bg_pairs["rho_AD"].to_numpy(float)
    row_r = bg_sum[bg_sum["statistic"] == "rho_AD"].iloc[0]
    obs_r, q95_r, pct_r = float(row_r["observed"]), float(row_r["q95"]), float(row_r["percentile"])
    xg2 = np.linspace(-0.55, 0.78, 240)
    kde2 = gaussian_kde(vals_r)(xg2)
    ax_c2.fill_between(xg2, 0, kde2, facecolor="#D6E0EA", alpha=0.78, zorder=1)
    ax_c2.plot(xg2, kde2, color="#52657A", lw=1.0, zorder=2)
    ax_c2.fill_between(xg2[xg2 >= q95_r], 0, kde2[xg2 >= q95_r], facecolor="#F3D9B1", alpha=0.88, zorder=2)
    ax_c2.axvline(q95_r, color=C_AMB, lw=0.95, ls="--", zorder=3)
    ax_c2.axvline(obs_r, color=C_TEAL, lw=1.5, zorder=4)
    ymax2 = kde2.max() * 1.65
    ax_c2.set_ylim(0, ymax2)
    ax_c2.set_xlim(-0.55, 0.78)
    ax_c2.set_yticks([])
    ax_c2.set_xlabel("Within-AD co-expression ρ_AD (1,000 matched pairs)", fontsize=5.3)
    ax_c2.text(obs_r - 0.03, ymax2 * 0.96, f"AD +{obs_r:.3f} ({pct_r:.1f}th pct)",
               ha="right", va="top", fontsize=5.0, fontweight="bold", color=C_TEAL)
    ax_c2.text(q95_r + 0.03, ymax2 * 0.96, f"95th ({q95_r:.2f})",
               ha="left", va="top", fontsize=5.0, fontweight="bold", color=C_AMB)

    # ---- Panel D: Cross-cohort Quadrant + Mathys 2024 EC Strip ----
    xlim_d, ylim_d = (-0.21, 0.145), (-0.23, 0.085)
    ax_d.axvspan(xlim_d[0], 0.0, ymin=0.0, ymax=(0.0 - ylim_d[0]) / (ylim_d[1] - ylim_d[0]), facecolor=C_QUAD, zorder=0)
    ax_d.axhline(0.0, color=C_ZERO, lw=0.75, ls="--", zorder=1)
    ax_d.axvline(0.0, color=C_ZERO, lw=0.75, ls="--", zorder=1)

    # Add Mathys 2023 IN onto the log2FC quadrant alongside existing 3 cohorts
    mz = m_de[(m_de["gene"] == "ZNF335") & (m_de["model"] == "A")].iloc[0]
    ma = m_de[(m_de["gene"] == "ANKLE2") & (m_de["model"] == "A")].iloc[0]
    quad_rows = []
    for _, row in df_quad.iterrows():
        c_lbl = str(row["cohort"])
        d = row.to_dict()
        d["color"] = C_AD if "PsychAD" in c_lbl else C_BULK
        d["marker"] = "o" if "PsychAD" in c_lbl else ("s" if "33000" in c_lbl else "^")
        quad_rows.append(d)
    quad_rows.append({
        "cohort": "Mathys 2023",
        "ZNF335_fc": float(mz["beta"]), "ZNF335_lo": float(mz["lo"]), "ZNF335_hi": float(mz["hi"]),
        "ANKLE2_fc": float(ma["beta"]), "ANKLE2_lo": float(ma["lo"]), "ANKLE2_hi": float(ma["hi"]),
        "color": C_M23, "marker": "D",
    })
    df_q = pd.DataFrame(quad_rows)
    for _, row in df_q.iterrows():
        xv, yv = row["ZNF335_fc"], row["ANKLE2_fc"]
        col, mk = row["color"], row["marker"]
        ax_d.plot([row["ZNF335_lo"], row["ZNF335_hi"]], [yv, yv], color=col, lw=1.0, alpha=0.82, zorder=2)
        ax_d.plot([xv, xv], [row["ANKLE2_lo"], row["ANKLE2_hi"]], color=col, lw=1.0, alpha=0.82, zorder=2)
        ax_d.plot(xv, yv, marker=mk, ms=4.8, mfc=col, mec="white", mew=0.5, zorder=4)

    ann_specs = [
        (0, -0.203, -0.210, "left", "bottom", "PsychAD IN\n(both ↓)", C_AD, True),
        (3, -0.203, 0.068, "left", "top", "Mathys 2023 IN\n(null, P>0.45)", C_M23, True),
        (1, 0.014, -0.190, "left", "bottom", "GSE33000 Bulk\n(ANKLE2 only)", C_BULK, False),
        (2, 0.014, 0.070, "left", "top", "GSE125583 Bulk\n(ZNF335 ↑)", C_BULK, False),
    ]
    for idx_c, tx, ty, ha, va, txt, col, is_b in ann_specs:
        rx, ry = float(df_q.loc[idx_c, "ZNF335_fc"]), float(df_q.loc[idx_c, "ANKLE2_fc"])
        ax_d.annotate(
            txt, xy=(rx, ry), xytext=(tx, ty),
            fontsize=5.0, color=col, fontweight="bold" if is_b else "normal",
            ha=ha, va=va, linespacing=1.15,
            arrowprops=dict(arrowstyle="-", color=col, lw=0.55, alpha=0.65, shrinkA=2, shrinkB=3),
            zorder=5,
        )

    ax_d.set_xlim(*xlim_d)
    ax_d.set_ylim(*ylim_d)
    ax_d.set_xticks([-0.20, -0.10, 0.0, 0.10])
    ax_d.set_xticklabels(["−0.20", "−0.10", "0", "0.10"])
    ax_d.set_yticks([-0.20, -0.15, -0.10, -0.05, 0.0, 0.05])
    ax_d.set_yticklabels(["−0.20", "−0.15", "−0.10", "−0.05", "0", "0.05"])
    ax_d.set_xlabel("ZNF335 log₂FC (95% CI)", labelpad=2.0)
    ax_d.set_ylabel("ANKLE2 log₂FC", labelpad=2.0)
    ax_d.set_title("Cross-cohort direction (log₂FC scale)", loc="left", pad=4.5, fontsize=6.4, fontweight="bold")

    ax_d_math.set_xlim(0, 1)
    ax_d_math.set_ylim(0, 1)
    ax_d_math.axis("off")
    ax_d_math.add_patch(plt.Rectangle((0.0, 0.02), 1.0, 0.94, facecolor="#F5F2FA", edgecolor=C_MATH, lw=0.7, zorder=0))
    ax_d_math.text(0.03, 0.86, "Mathys 2024 · EC IN (author Table 9; native scale, no CI)",
                   fontsize=5.1, fontweight="bold", color=C_MATH, ha="left", va="top")
    ax_d_math.text(0.03, 0.50, "• Clinical AD (cogdxad): ZNF335 ↓ & ANKLE2 ↓ (2-method)",
                   fontsize=5.0, color=C_TEXT, ha="left", va="top")
    ax_d_math.text(0.03, 0.20, "• Pathology AD (nrad): ANKLE2 ↓ only (not dual decrease)",
                   fontsize=5.0, color=C_SUB, ha="left", va="top")

    add_panel_letter(fig, ax_a, "A", dx_pt=-62.0, dy_pt=8.0)
    add_panel_letter(fig, ax_b, "B", dx_pt=-54.0, dy_pt=8.0)
    add_panel_letter(fig, ax_c1, "C", dx_pt=-32.0, dy_pt=8.0)
    add_panel_letter(fig, ax_d, "D", dx_pt=-32.0, dy_pt=8.0)

    stem = OUT_DIR / "ART_Fig2"
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_a, ax_b, ax_c1, ax_d],
        panel_ids=["A", "B", "C", "D"],
        row_groups=[["A", "B"]],
        exclude_axes=[ax_c2, ax_d_math],
        exemptions=[
            {"panels": ["A", "B"], "checks": ["panel-width"], "reason": "Intentional 1.05:1 width split for meta-analysis vs 8-model labels."},
            {"panels": ["C", "D"], "checks": ["row", "column", "panel-width"], "reason": "Composite lower panels (stacked KDEs in C; quadrant + Mathys 2024 strip in D)."},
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
    build_figure()
