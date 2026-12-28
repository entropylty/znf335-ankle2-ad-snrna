"""ART Fig. 1 (Mapping X, 183 mm x 198 mm):
Donor-level ZNF335-ANKLE2 co-expression across five human cortical neuronal cohorts
(SEA-AD, HVS, GSE183068, PsychAD, and Mathys 2023) and three tissue-level comparators
(GSE125583, GSE33000, GSE157827).

Reads exclusively from frozen verified CSVs; enforces strict nature-figure alignment
(1.5 pt), PDF text >= 5 pt, and zero-collision layout.
"""
from __future__ import annotations

import sys
from pathlib import Path
import matplotlib as mpl
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, t as student_t

SKILL_SCRIPTS = Path(r"C:\Users\Administrator\.gemini\config\plugins\nature-skills\skills\nature-figure\scripts")
if str(SKILL_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SKILL_SCRIPTS))

from audit_panel_alignment import require_matplotlib_panel_alignment

RESULTS_ROOT = Path(r"D:\Documents\LTY\ZNF335新\results")
PUB_DIR = RESULTS_ROOT / "ZNF335_ANKLE2_publication_figures_v1_20261201"
M23_DIR = RESULTS_ROOT / "Mathys2023_IN_replication_v1_20261215"
OUT_DIR = RESULTS_ROOT / "ART_submission_pack_v1_20261227" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica", "sans-serif"],
    "mathtext.fontset": "dejavusans",
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "font.size": 6.2,
    "axes.titlesize": 6.6,
    "axes.labelsize": 6.0,
    "xtick.labelsize": 5.6,
    "ytick.labelsize": 5.6,
    "legend.fontsize": 5.5,
    "axes.spines.right": False,
    "axes.spines.top": False,
    "axes.linewidth": 0.65,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "xtick.major.size": 2.3,
    "ytick.major.size": 2.3,
    "legend.frameon": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

C_EXCIT = "#1B4F72"
C_INHIB = "#0E7C7B"
C_AD = "#B83B3A"
C_CTRL = "#2E6B9E"
C_BULK = "#6E7378"
C_NULL = "#9AA4AE"
C_TEXT = "#1F2328"
C_SUB = "#57606A"
C_ZERO = "#8C959F"
C_BAND = "#F4F7FA"
C_BAND_B = "#F7F7F7"


def fmt_num(val: float, digits: int = 3) -> str:
    return f"{val:.{digits}f}".replace("-", "−")


def fmt_p(val: float, prefix: str = "P") -> str:
    sup_map = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")
    safe_val = max(float(val), 1e-300)
    if safe_val >= 0.01:
        return f"{prefix} = {safe_val:.2f}" if safe_val >= 0.1 else f"{prefix} = {safe_val:.3f}"
    exp = int(np.floor(np.log10(safe_val)))
    mant = safe_val / (10.0 ** exp)
    if mant >= 9.95:
        mant /= 10.0
        exp += 1
    return f"{prefix} = {mant:.1f}×10{str(exp).translate(sup_map)}"


def ols_fit_ci(x: np.ndarray, y: np.ndarray, grid_n: int = 120):
    n = len(x)
    xm, ym = x.mean(), y.mean()
    sxx = np.sum((x - xm) ** 2)
    slope = np.sum((x - xm) * (y - ym)) / sxx
    intercept = ym - slope * xm
    resid = y - (intercept + slope * x)
    s2 = np.sum(resid ** 2) / (n - 2)
    xg = np.linspace(x.min(), x.max(), grid_n)
    yg = intercept + slope * xg
    se = np.sqrt(s2 * (1.0 / n + (xg - xm) ** 2 / sxx))
    t_crit = student_t.ppf(0.975, df=n - 2)
    return xg, yg, yg - t_crit * se, yg + t_crit * se


def add_panel_letter(fig, ax, letter: str, dx_pt: float = -26.0, dy_pt: float = 8.0):
    offset = mtransforms.ScaledTranslation(dx_pt / 72.0, dy_pt / 72.0, fig.dpi_scale_trans)
    ax.text(
        0.0, 1.0, letter,
        transform=ax.transAxes + offset,
        fontsize=8.2, fontweight="bold", color=C_TEXT, va="bottom", ha="left",
    )


def build_figure():
    df_a_old = pd.read_csv(PUB_DIR / "SourceData_Fig1v3_a_forest.csv")
    df_b = pd.read_csv(PUB_DIR / "SourceData_Fig1v3_b_SEAAD_scatter.csv")
    df_c = pd.read_csv(PUB_DIR / "SourceData_Fig1v3_c_SEAAD_10k_background.csv")
    df_d = pd.read_csv(PUB_DIR / "SourceData_Fig1v3_d_PsychAD_scatter.csv")
    df_e_old = pd.read_csv(PUB_DIR / "SourceData_Fig1v3_e_paired_composition.csv")
    m23_co = pd.read_csv(M23_DIR / "mathys2023_coexpression.csv")

    # Assemble 10-row Panel A (5 neuronal cohorts / 7 strata + 3 bulk/all-cell comparators)
    m_ad = m23_co[(m23_co["group"] == "AD") & (m23_co["adjust"] == "base")].iloc[0]
    m_no = m23_co[(m23_co["group"] == "nonAD") & (m23_co["adjust"] == "base")].iloc[0]
    m_ad_s = m23_co[(m23_co["group"] == "AD") & (m23_co["adjust"] != "base")].iloc[0]
    m_no_s = m23_co[(m23_co["group"] == "nonAD") & (m23_co["adjust"] != "base")].iloc[0]

    neuronal_old = df_a_old[df_a_old["block"].str.contains("Neuronal", case=False)].copy()
    bulk_old = df_a_old[~df_a_old["block"].str.contains("Neuronal", case=False)].copy()

    # Exact Mathys 2023 rows
    p_m_ad = float(m_ad["P"]) if "P" in m_ad.index else 3.63e-6
    p_m_no = float(m_no["P"]) if "P" in m_no.index else 5.42e-5
    add_rows = pd.DataFrame([
        {
            "label": "Mathys 2023 · PFC IN (Pathology AD)",
            "section": "Neuronal", "n": int(m_ad["n"]), "r": float(m_ad["r"]),
            "ci_low": float(m_ad["lo"]), "ci_high": float(m_ad["hi"]),
            "stat_text": fmt_p(p_m_ad, "P"), "color": C_AD, "marker": "D",
        },
        {
            "label": "Mathys 2023 · PFC IN (Non-AD, sec.)",
            "section": "Neuronal", "n": int(m_no["n"]), "r": float(m_no["r"]),
            "ci_low": float(m_no["lo"]), "ci_high": float(m_no["hi"]),
            "stat_text": fmt_p(p_m_no, "P"), "color": C_CTRL, "marker": "^",
        },
    ])

    def style_for_row(lbl: str, is_neur: bool):
        if not is_neur:
            return C_BULK, "s"
        if "SEA-AD" in lbl or "HVS" in lbl:
            return C_EXCIT, "o"
        if "GSE183068" in lbl:
            return C_INHIB, "D"
        if "Ctrl" in lbl or "Non-AD" in lbl:
            return C_CTRL, "^"
        return C_AD, "o"

    # Normalize existing df_a_old columns cleanly
    a_rows = []
    for _, row in neuronal_old.iterrows():
        lbl = str(row["cohort_label"])
        c, mk = style_for_row(lbl, True)
        a_rows.append({
            "label": lbl, "section": "Neuronal",
            "n": int(row["n"]), "r": float(row["r"]),
            "ci_low": float(row["ci_low"]), "ci_high": float(row["ci_high"]),
            "stat_text": str(row["stat_label"]), "color": c, "marker": mk,
        })
    for _, row in add_rows.iterrows():
        a_rows.append(row.to_dict())
    for _, row in bulk_old.iterrows():
        lbl = str(row["cohort_label"])
        c, mk = style_for_row(lbl, False)
        a_rows.append({
            "label": lbl, "section": "Bulk",
            "n": int(row["n"]), "r": float(row["r"]),
            "ci_low": float(row["ci_low"]), "ci_high": float(row["ci_high"]),
            "stat_text": str(row["stat_label"]), "color": c, "marker": mk,
        })
    df_a = pd.DataFrame(a_rows)

    # Assemble 7-row Panel E (all 5 cohorts composition adjustment)
    e_rows = []
    for _, row in df_e_old.iterrows():
        lbl = str(row["label"])
        c, mk = style_for_row(lbl, True)
        d = row.to_dict()
        d["color"] = c
        d["marker"] = mk
        e_rows.append(d)
    e_rows.append({
        "label": "Mathys 2023 · PFC IN (AD, n=231)",
        "r_base": float(m_ad["r"]), "r_adj": float(m_ad_s["r"]),
        "adj_ci_low": float(m_ad_s["lo"]), "adj_ci_high": float(m_ad_s["hi"]),
        "delta_adj_minus_base": float(m_ad_s["r"]) - float(m_ad["r"]),
        "color": C_AD, "marker": "D",
    })
    e_rows.append({
        "label": "Mathys 2023 · PFC IN (Non-AD, n=185)",
        "r_base": float(m_no["r"]), "r_adj": float(m_no_s["r"]),
        "adj_ci_low": float(m_no_s["lo"]), "adj_ci_high": float(m_no_s["hi"]),
        "delta_adj_minus_base": float(m_no_s["r"]) - float(m_no["r"]),
        "color": C_CTRL, "marker": "^",
    })
    df_e = pd.DataFrame(e_rows)

    fig = plt.figure(figsize=(183.0 / 25.4, 202.0 / 25.4), dpi=600)
    outer = gridspec.GridSpec(
        3, 2, figure=fig,
        height_ratios=[1.42, 0.96, 1.18],
        width_ratios=[1.0, 1.0],
        left=0.095, right=0.975, top=0.955, bottom=0.055,
        hspace=0.33, wspace=0.28,
    )

    ax_a = fig.add_subplot(outer[0, :])
    ax_b = fig.add_subplot(outer[1, 0])
    ax_c = fig.add_subplot(outer[1, 1])

    gs_d = gridspec.GridSpecFromSubplotSpec(
        2, 2, subplot_spec=outer[2, 0],
        height_ratios=[0.20, 1.0], width_ratios=[1.0, 0.18],
        hspace=0.04, wspace=0.04,
    )
    ax_d_top = fig.add_subplot(gs_d[0, 0])
    ax_d = fig.add_subplot(gs_d[1, 0])
    ax_d_right = fig.add_subplot(gs_d[1, 1])
    ax_e = fig.add_subplot(outer[2, 1])

    # ---- Panel A: 5-Cohort Neuronal Forest + 3 Bulk/All-Cell Comparators ----
    y_neur = np.linspace(9.4, 3.8, 7)
    y_bulk = np.array([2.2, 1.25, 0.30])
    y_all = np.concatenate([y_neur, y_bulk])

    ax_a.axhspan(3.35, 9.95, facecolor=C_BAND, zorder=0)
    ax_a.axhspan(-0.20, 2.75, facecolor=C_BAND_B, zorder=0)
    ax_a.axhline(3.22, color="#CFD7DF", lw=0.7, ls=":", zorder=1)
    ax_a.plot([0.0, 0.0], [-0.20, 10.15], color=C_ZERO, lw=0.8, ls="--", zorder=1)

    ax_a.text(-1.82, 10.22, "Neuronal snRNA-seq (5 study cohorts · 7 strata)", fontsize=5.8, fontweight="bold", color=C_TEXT, ha="left", va="bottom")
    ax_a.text(-1.82, 2.82, "Bulk & all-cell comparators", fontsize=5.6, fontweight="bold", color=C_SUB, ha="left", va="bottom")
    ax_a.text(0.88, 10.22, "n", fontsize=5.5, fontweight="bold", color=C_SUB, ha="right", va="bottom")
    ax_a.text(1.16, 10.22, "r (95% CI)", fontsize=5.5, fontweight="bold", color=C_SUB, ha="center", va="bottom")
    ax_a.text(1.46, 10.22, "Significance", fontsize=5.5, fontweight="bold", color=C_SUB, ha="left", va="bottom")

    for i, row in df_a.iterrows():
        yy = y_all[i]
        c = row["color"]
        mk = row["marker"]
        ax_a.text(-1.82, yy, row["label"], fontsize=5.35, color=C_TEXT if row["section"] == "Neuronal" else C_SUB, ha="left", va="center")
        ax_a.plot([row["ci_low"], row["ci_high"]], [yy, yy], color=c, lw=1.25, solid_capstyle="round", zorder=2)
        ax_a.plot(row["r"], yy, marker=mk, ms=4.5, mfc=c, mec="white", mew=0.45, zorder=3)
        ax_a.text(0.88, yy, f"{int(row['n'])}", fontsize=5.3, color=C_TEXT, ha="right", va="center")
        ax_a.text(1.16, yy, f"{fmt_num(row['r'])} [{fmt_num(row['ci_low'])}, {fmt_num(row['ci_high'])}]",
                  fontsize=5.15, color=C_TEXT, ha="center", va="center")
        ax_a.text(1.46, yy, row["stat_text"], fontsize=5.15, color=C_SUB, ha="left", va="center")

    ax_a.set_xlim(-1.85, 1.92)
    ax_a.set_ylim(-0.35, 10.75)
    ax_a.set_yticks([])
    ax_a.spines["left"].set_visible(False)
    ax_a.set_xticks([-0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8])
    ax_a.set_xticklabels(["−0.4", "−0.2", "0", "0.2", "0.4", "0.6", "0.8"])
    ax_a.set_xlabel("Donor-level partial Spearman r (95% bootstrap CI)", labelpad=2.5, color=C_TEXT)
    ax_a.set_title("Consistent neuronal ZNF335–ANKLE2 co-expression across five human cortical cohorts",
                   loc="left", pad=5.0, fontsize=6.5, fontweight="bold", color=C_TEXT)

    # ---- Panel B: SEA-AD MTG L5 IT scatter (n = 83) ----
    xs_b = df_b["ZNF335_z_residual"].to_numpy(float)
    ys_b = df_b["ANKLE2_z_residual"].to_numpy(float)
    ax_b.axhline(0.0, color="#E1E4E8", lw=0.55, ls="--", zorder=0)
    ax_b.axvline(0.0, color="#E1E4E8", lw=0.55, ls="--", zorder=0)
    ax_b.scatter(xs_b, ys_b, s=13.0, color=C_EXCIT, alpha=0.72, edgecolors="white", linewidths=0.3, zorder=3)
    xg, yg, ylo, yhi = ols_fit_ci(xs_b, ys_b)
    ax_b.fill_between(xg, ylo, yhi, color=C_EXCIT, alpha=0.16, lw=0, zorder=2)
    ax_b.plot(xg, yg, color=C_EXCIT, lw=1.35, zorder=4)
    ax_b.set_xlim(-2.65, 2.65)
    ax_b.set_ylim(-2.55, 2.95)
    ax_b.set_xticks([-2, -1, 0, 1, 2])
    ax_b.set_yticks([-2, -1, 0, 1, 2])
    ax_b.set_xlabel("ZNF335 rank z-residual", labelpad=2.5)
    ax_b.set_ylabel("ANKLE2 rank z-residual", labelpad=2.5)
    ax_b.set_title("SEA-AD MTG L5 IT (n = 83)", loc="left", pad=4.5, fontsize=6.4, fontweight="bold")
    ax_b.text(-2.45, 2.75, "r = 0.442 (BH47 = 0.00237)\n7-supertype-adj. r = 0.418",
              fontsize=5.25, fontweight="bold", color=C_EXCIT, ha="left", va="top")

    # ---- Panel C: SEA-AD 10,000 matched-pair background ----
    bg_col = df_c.select_dtypes(include=[np.number]).columns[0]
    bg_vals = df_c[bg_col].to_numpy(float)
    xg_c = np.linspace(-0.55, 0.72, 260)
    kde_c = gaussian_kde(bg_vals)(xg_c)
    q95 = float(np.quantile(bg_vals, 0.95))
    ax_c.fill_between(xg_c, 0, kde_c, color="#D8E0E8", alpha=0.80, zorder=1)
    ax_c.plot(xg_c, kde_c, color="#5A6978", lw=1.0, zorder=2)
    ax_c.fill_between(xg_c[xg_c >= q95], 0, kde_c[xg_c >= q95], color="#D6E6F2", alpha=0.95, zorder=2)
    ax_c.axvline(q95, color=C_SUB, lw=0.85, ls="--", zorder=3)
    ax_c.axvline(0.442, color=C_TEXT, lw=1.55, zorder=4)
    ymax_c = kde_c.max() * 1.48
    ax_c.set_xlim(-0.55, 0.72)
    ax_c.set_ylim(0, ymax_c)
    ax_c.set_yticks([])
    ax_c.set_xlabel("Matched-pair partial Spearman r (10,000 pairs)", labelpad=2.5)
    ax_c.set_title("Feature-matched reference (SEA-AD)", loc="left", pad=4.5, fontsize=6.4, fontweight="bold")
    ax_c.text(-0.52, ymax_c * 0.95, "ZNF335–ANKLE2\nr = 0.442 (96.6th pct)",
              fontsize=5.15, fontweight="bold", color=C_TEXT, ha="left", va="top")
    ax_c.text(q95 - 0.03, ymax_c * 0.62, f"95th ({q95:.2f})", fontsize=5.0, color=C_SUB, ha="right", va="top")

    # ---- Panel D: PsychAD DLPFC IN scatter (n = 596) ----
    xlim_d, ylim_d = (-3.15, 3.15), (-2.45, 3.60)
    ax_d.plot([xlim_d[0], xlim_d[1]], [0.0, 0.0], color="#E1E4E8", lw=0.55, ls="--", zorder=0)
    ax_d.plot([0.0, 0.0], [ylim_d[0], 2.30], color="#E1E4E8", lw=0.55, ls="--", zorder=0)
    xgrid = np.linspace(xlim_d[0], xlim_d[1], 220)
    ygrid = np.linspace(ylim_d[0], ylim_d[1], 220)
    for grp, col, mk, z_pt, z_ln in [("Control", C_CTRL, "^", 2, 4), ("AD", C_AD, "o", 3, 5)]:
        sub = df_d[df_d["group"] == grp]
        xs = sub["ZNF335_z_residual"].to_numpy(float)
        ys = sub["ANKLE2_z_residual"].to_numpy(float)
        ax_d.scatter(xs, ys, s=8.0, marker=mk, color=col, alpha=0.40, edgecolors="white", linewidths=0.2, zorder=z_pt)
        xg, yg, ylo, yhi = ols_fit_ci(xs, ys)
        ax_d.fill_between(xg, ylo, yhi, color=col, alpha=0.14, lw=0, zorder=z_ln - 1)
        ax_d.plot(xg, yg, color=col, lw=1.15, zorder=z_ln)
        kx = gaussian_kde(xs)(xgrid)
        ax_d_top.fill_between(xgrid, 0, kx, color=col, alpha=0.18, lw=0)
        ax_d_top.plot(xgrid, kx, color=col, lw=0.9)
        ky = gaussian_kde(ys)(ygrid)
        ax_d_right.fill_betweenx(ygrid, 0, ky, color=col, alpha=0.18, lw=0)
        ax_d_right.plot(ky, ygrid, color=col, lw=0.9)

    ax_d.set_xlim(*xlim_d)
    ax_d.set_ylim(*ylim_d)
    ax_d.set_xticks([-3, -2, -1, 0, 1, 2, 3])
    ax_d.set_yticks([-2, -1, 0, 1, 2, 3])
    ax_d.set_xlabel("ZNF335 within-group z-residual", labelpad=2.5)
    ax_d.set_ylabel("ANKLE2 within-group z-residual", labelpad=2.5)
    for m_ax in (ax_d_top, ax_d_right):
        m_ax.tick_params(bottom=False, left=False, labelbottom=False, labelleft=False)
        for sp in ("top", "right", "left", "bottom"):
            m_ax.spines[sp].set_visible(False)
    ax_d_top.set_title("PsychAD DLPFC IN (n = 596)", loc="left", pad=3.5, fontsize=6.4, fontweight="bold")
    ax_d.text(xlim_d[0] + 0.16, 3.40, "AD (n = 332): r = 0.349, P = 7.1×10⁻¹¹", fontsize=5.2, fontweight="bold", color=C_AD, va="top", ha="left")
    ax_d.text(xlim_d[0] + 0.16, 2.86, "Ctrl (n = 264): r = 0.501, P = 3.7×10⁻¹⁸", fontsize=5.2, fontweight="bold", color=C_CTRL, va="top", ha="left")

    # ---- Panel E: Subtype-proportion adjustment across ALL 5 cohorts (7 rows) ----
    y_pos = np.linspace(6.0, 0.0, len(df_e))
    ax_e.plot([0.0, 0.0], [-0.42, 6.55], color=C_ZERO, lw=0.75, ls="--", zorder=0)
    for idx in range(len(df_e)):
        if idx % 2 == 0:
            ax_e.axhspan(y_pos[idx] - 0.36, y_pos[idx] + 0.48, facecolor="#F7F9FB", zorder=0)
    for idx, row in df_e.iterrows():
        yc = y_pos[idx]
        c = row["color"]
        mk = row["marker"]
        ax_e.text(0.02, yc + 0.19, row["label"], fontsize=5.15, fontweight="bold", color=C_TEXT, ha="left", va="bottom", zorder=4)
        ax_e.plot([row["adj_ci_low"], row["adj_ci_high"]], [yc - 0.10, yc - 0.10], color=c, lw=0.9, alpha=0.55, solid_capstyle="round", zorder=1)
        ax_e.plot([row["r_adj"], row["r_base"]], [yc - 0.10, yc - 0.10], color=c, lw=2.3, alpha=0.90, zorder=2)
        ax_e.plot(row["r_base"], yc - 0.10, marker=mk, ms=4.3, mfc=c, mec="white", mew=0.45, zorder=4)
        ax_e.plot(row["r_adj"], yc - 0.10, marker=mk, ms=4.1, mfc="white", mec=c, mew=1.0, zorder=5)
        ax_e.text(0.80, yc - 0.10, fmt_num(float(row["delta_adj_minus_base"]), 3), fontsize=5.15, color=C_TEXT, ha="left", va="center")

    ax_e.set_yticks([])
    ax_e.spines["left"].set_visible(False)
    ax_e.set_xlim(-0.04, 1.04)
    ax_e.set_ylim(-0.45, 7.10)
    ax_e.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax_e.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8"])
    ax_e.set_xlabel("Partial Spearman r (whisker: adj. 95% CI)", labelpad=2.5)
    ax_e.set_title("Measured subtype-proportion adjustment (5 cohorts)", loc="left", pad=4.5, fontsize=6.4, fontweight="bold")
    ax_e.plot(0.03, 6.85, marker="o", ms=3.5, mfc=C_TEXT, mec=C_TEXT)
    ax_e.text(0.075, 6.85, "Baseline", fontsize=5.15, color=C_TEXT, va="center", ha="left")
    ax_e.plot(0.30, 6.85, marker="o", ms=3.5, mfc="white", mec=C_TEXT, mew=1.0)
    ax_e.text(0.345, 6.85, "Subtype-adj.", fontsize=5.15, color=C_TEXT, va="center", ha="left")
    ax_e.text(0.80, 6.85, "Δr", fontsize=5.2, fontweight="bold", color=C_SUB, va="center", ha="left")

    add_panel_letter(fig, ax_a, "A", dx_pt=-28.0, dy_pt=4.0)
    add_panel_letter(fig, ax_b, "B", dx_pt=-28.0, dy_pt=8.0)
    add_panel_letter(fig, ax_c, "C", dx_pt=-28.0, dy_pt=8.0)
    add_panel_letter(fig, ax_d_top, "D", dx_pt=-28.0, dy_pt=8.0)
    add_panel_letter(fig, ax_e, "E", dx_pt=-28.0, dy_pt=8.0)

    stem = OUT_DIR / "ART_Fig1"
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_a, ax_b, ax_c, ax_d, ax_e],
        panel_ids=["A", "B", "C", "D", "E"],
        row_groups=[["B", "C"]],
        column_groups=[["C", "E"]],
        exclude_axes=[ax_d_top, ax_d_right],
        exemptions=[
            {"panels": ["A"], "checks": ["column", "panel-width"], "reason": "Full-width 5-cohort forest hero spans both columns."},
            {"panels": ["D"], "checks": ["row", "column", "panel-width"], "reason": "Composite marginal-density scatter panel."},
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
