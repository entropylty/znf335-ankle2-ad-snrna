"""
Main Figure 2 v2 (Nature Neuroscience double-column, 183 mm x 168 mm):
Lower ZNF335 and ANKLE2 transcript abundance in PsychAD prefrontal inhibitory
neurons in pathology-defined AD.

Incorporates all P0 & P1 audit revisions from Fig1_Fig2_Astra_Joint_Analysis_20261201.md:
  - Panel a: Explicit "Unadjusted donor expression" y-axis, shared top header
    "Adjusted count-model effect (AD vs author control)", programmatic % change,
    explicit "same double-zero AD donor" callout at -1.0.
  - Panel b: Expanded common x-axis 0-70% (asserting 0 clipped donors; both ECDFs
    reach 1.0), solid AD vs dashed Control lines for non-color accessibility.
  - Panel c: Distinct gene palette (Graphite ZNF335 / Ochre ANKLE2, zero collision
    with Fig 1), exact max Holm2 values printed (fixing G2/G3/D1 <= 0.001 bug!),
    explicit G1 estimand label, D2-b separated below divider rule with capped
    20-seed [min, max] range bars and programmatic 20/20 count from D2_seed_B.csv.
  - Panel d: Only log2FC-scale cohorts with 95% CIs on the 2D axes; neutral
    "Both point estimates < 0" lower-left label; Mathys 2024 EC IN (native
    Nebula logFC_nb, no CI) placed in a dedicated directional-concordance strip
    below the quadrant axes showing both clinical AD (↓/↓) and pathology nrad (ANKLE2 ↓ only).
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
from scipy.stats import gaussian_kde

SKILL_SCRIPTS = Path(
    r"C:\Users\Administrator\.gemini\config\plugins\nature-skills\skills\nature-figure\scripts"
)
if str(SKILL_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SKILL_SCRIPTS))

from audit_panel_alignment import require_matplotlib_panel_alignment  # noqa: E402

RESULTS_ROOT = Path(r"D:\Documents\LTY\ZNF335新\results")
OUT_DIR = RESULTS_ROOT / "ZNF335_ANKLE2_publication_figures_v1_20261201"
OUT_DIR.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica", "sans-serif"],
        "mathtext.fontset": "dejavusans",
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 6.4,
        "axes.titlesize": 6.8,
        "axes.labelsize": 6.3,
        "xtick.labelsize": 5.9,
        "ytick.labelsize": 5.9,
        "legend.fontsize": 5.8,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "legend.frameon": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }
)

# Unified cross-figure color system (zero collision with Fig 1 v3)
C_AD = "#B83B3A"      # Muted Crimson: Strictly Pathology AD
C_CTRL = "#2E6B9E"    # Slate Blue: Strictly Author Control
C_ZNF = "#343A40"     # Dark Graphite: ZNF335 (distinct from Fig 1 Navy!)
C_ANK = "#C87D20"     # Warm Ochre: ANKLE2 (distinct from Fig 1 Teal!)
C_MATH = "#6B4C9A"    # Muted Violet: Mathys 2024 EC IN directional strip
C_BULK = "#6E7378"    # Neutral Slate Gray: Bulk comparators
C_TEXT = "#1F2328"
C_SUB = "#57606A"
C_ZERO = "#8C959F"
C_QUAD = "#FAF4F4"    # Ultra-faint warm tint


def fmt_p(val: float, prefix: str = "Holm2") -> str:
    sup_map = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")
    safe_val = max(float(val), 1e-300)
    if safe_val >= 0.01:
        return f"{prefix} = {safe_val:.2f}" if safe_val >= 0.1 else f"{prefix} = {safe_val:.3f}"
    exp = int(np.floor(np.log10(safe_val)))
    mant = safe_val / (10.0**exp)
    if mant >= 9.95:
        mant /= 10.0
        exp += 1
    return f"{prefix} = {mant:.1f}×10{str(exp).translate(sup_map)}"


def fmt_p_compact(val: float) -> str:
    """Compact exact numeric display for max Holm2 column (never wrong inequality!)."""
    if val < 0.001:
        return f"{val:.5f}"
    return f"{val:.4f}"


def fmt_num(val: float, digits: int = 3) -> str:
    return f"{val:.{digits}f}".replace("-", "−")


def add_panel_letter(fig, ax, letter: str, dx_pt: float = -26.0, dy_pt: float = 8.0):
    offset = mtransforms.ScaledTranslation(
        dx_pt / 72.0, dy_pt / 72.0, fig.dpi_scale_trans
    )
    ax.text(
        0.0,
        1.0,
        letter,
        transform=ax.transAxes + offset,
        fontsize=8.0,
        fontweight="bold",
        color=C_TEXT,
        va="bottom",
        ha="left",
    )


def load_all_data():
    dc = pd.read_csv(RESULTS_ROOT / "PsychAD_two_gene_counts_v1_20261125/donor_counts.csv")
    assert len(dc) == 596
    lib_safe = np.maximum(dc["library_raw_sum"].to_numpy(float), 1.0)
    dc["ZNF335_log2CPM"] = np.log2(1e6 * dc["ZNF335_UMI"].to_numpy(float) / lib_safe + 0.5)
    dc["ANKLE2_log2CPM"] = np.log2(1e6 * dc["ANKLE2_UMI"].to_numpy(float) / lib_safe + 0.5)
    dc["ZNF335_det_pct"] = 100.0 * dc["ZNF335_positive_nuclei"].to_numpy(float) / dc["n_inhibitory"].to_numpy(float)
    dc["ANKLE2_det_pct"] = 100.0 * dc["ANKLE2_positive_nuclei"].to_numpy(float) / dc["n_inhibitory"].to_numpy(float)

    sens27 = pd.read_csv(RESULTS_ROOT / "PsychAD_two_gene_models_v1_20261127/sensitivity_results.csv")
    g5_z = sens27.loc[(sens27["model"] == "G5") & (sens27["gene"] == "ZNF335")].iloc[0]
    g5_a = sens27.loc[(sens27["model"] == "G5") & (sens27["gene"] == "ANKLE2")].iloc[0]

    df_a = dc[["donor", "group", "age", "sex", "n_inhibitory", "ZNF335_log2CPM", "ANKLE2_log2CPM"]].copy()
    df_b = dc[["donor", "group", "n_inhibitory", "ZNF335_det_pct", "ANKLE2_det_pct"]].copy()

    # --- Panel c: All 8 prespecified specifications + programmatic D2-b 20/20 count ---
    pri27 = pd.read_csv(RESULTS_ROOT / "PsychAD_two_gene_models_v1_20261127/primary_results.csv")
    sub28 = pd.read_csv(RESULTS_ROOT / "PsychAD_subclass_and_depth_sensitivity_v1_20261128/sensitivity_summary.csv")
    d2_seeds = pd.read_csv(RESULTS_ROOT / "PsychAD_subclass_and_depth_sensitivity_v1_20261128/D2_seed_B.csv")
    # Programmatically verify both genes < 0 and Holm2 < 0.05 across all 20 seeds
    d2_z = d2_seeds.loc[d2_seeds["gene"] == "ZNF335"].sort_values("seed")
    d2_a = d2_seeds.loc[d2_seeds["gene"] == "ANKLE2"].sort_values("seed")
    n_seeds_total = len(d2_z)
    n_seeds_pass = int(
        np.sum(
            (d2_z["estimate"].to_numpy(float) < 0)
            & (d2_z["Holm2"].to_numpy(float) < 0.05)
            & (d2_a["estimate"].to_numpy(float) < 0)
            & (d2_a["Holm2"].to_numpy(float) < 0.05)
        )
    )
    assert n_seeds_total == 20 and n_seeds_pass == 20

    def get_row27(df, mod, gene):
        r = df.loc[(df["model"] == mod) & (df["gene"] == gene)].iloc[0]
        return float(r["estimate"]), float(r["CI_low"]), float(r["CI_high"]), float(r["Holm2"])

    def get_row28(mod, gene):
        r = sub28.loc[(sub28["model"] == mod) & (sub28["stat"] == gene)].iloc[0]
        holm = float(r["Holm2"]) if pd.notna(r["Holm2"]) else np.nan
        return float(r["estimate"]), float(r["CI_low_or_min"]), float(r["CI_high_or_max"]), holm

    models_spec = [
        ("Primary · quasi-Poisson\n(n = 332 vs 264; log₂FC)", get_row27(pri27, "B_primary", "ZNF335"), get_row27(pri27, "B_primary", "ANKLE2"), "log2FC", "95% CI", np.nan),
        ("G1 · log₂(CPM+0.5) OLS\n(n = 332 vs 264; Δlog₂CPM)", get_row27(sens27, "G1", "ZNF335"), get_row27(sens27, "G1", "ANKLE2"), "adj_delta_log2CPM", "95% CI", np.nan),
        ("G2 · Nonlinear age spline\n(n = 332 vs 264; log₂FC)", get_row27(sens27, "G2", "ZNF335"), get_row27(sens27, "G2", "ANKLE2"), "log2FC", "95% CI", np.nan),
        ("G3 · + log(nuclei) cov.\n(n = 332 vs 264; log₂FC)", get_row27(sens27, "G3", "ZNF335"), get_row27(sens27, "G3", "ANKLE2"), "log2FC", "95% CI", np.nan),
        ("G4 · Age 64.55–96.85 yr\n(n = 286 vs 171; log₂FC)", get_row27(sens27, "G4", "ZNF335"), get_row27(sens27, "G4", "ANKLE2"), "log2FC", "95% CI", np.nan),
        ("B_sub · 7-IN-subclass adj.\n(n = 332 vs 264; log₂FC)", get_row28("B_subclass", "ZNF335"), get_row28("B_subclass", "ANKLE2"), "log2FC", "95% CI", np.nan),
        ("D1 · 1:1 matched pairs\n(n = 169 vs 169; log₂FC)", get_row28("D1_matched_B", "ZNF335"), get_row28("D1_matched_B", "ANKLE2"), "log2FC", "95% CI", np.nan),
        ("D2-b · P25 depth cap\n(20 seeds: med. [min, max])", get_row28("D2b_B", "ZNF335"), get_row28("D2b_B", "ANKLE2"), "log2FC", "20-seed range", n_seeds_pass),
    ]
    df_c = pd.DataFrame(
        [
            {
                "model_label": lbl,
                "estimand": estm,
                "interval_type": itype,
                "ZNF335_est": zt[0],
                "ZNF335_lo": zt[1],
                "ZNF335_hi": zt[2],
                "ZNF335_Holm2": zt[3],
                "ANKLE2_est": at[0],
                "ANKLE2_lo": at[1],
                "ANKLE2_hi": at[2],
                "ANKLE2_Holm2": at[3],
                "max_Holm2": max(zt[3], at[3]) if pd.notna(zt[3]) else np.nan,
                "n_seeds_passing": nsp,
            }
            for lbl, zt, at, estm, itype, nsp in models_spec
        ]
    )

    # --- Panel d: ONLY log2FC-scale cohorts with 95% CI on 2D axes ---
    g125 = pd.read_csv(RESULTS_ROOT / "GSE125583_validation/diagnosis_Braak_models.csv")
    g125_z = g125.loc[(g125["gene"] == "ZNF335") & (g125["model"] == "primary_AD_vs_Control")].iloc[0]
    g125_a = g125.loc[(g125["gene"] == "ANKLE2") & (g125["model"] == "primary_AD_vs_Control")].iloc[0]

    g330 = pd.read_csv(RESULTS_ROOT / "GSE33000_validation/AD_differential_results.csv")
    g330_z = g330.loc[(g330["gene"] == "ZNF335") & (g330["model"] == "author_processed_primary")].iloc[0]
    g330_a = g330.loc[(g330["gene"] == "ANKLE2") & (g330["model"] == "author_processed_primary")].iloc[0]

    pz = get_row27(pri27, "B_primary", "ZNF335")
    pa = get_row27(pri27, "B_primary", "ANKLE2")

    df_d = pd.DataFrame(
        [
            {
                "cohort": "PsychAD · DLPFC IN",
                "diagnosis_definition": "Pathology AD vs author Control",
                "effect_scale": "log2FC",
                "CI_available": True,
                "ZNF335_fc": pz[0],
                "ZNF335_lo": pz[1],
                "ZNF335_hi": pz[2],
                "ANKLE2_fc": pa[0],
                "ANKLE2_lo": pa[1],
                "ANKLE2_hi": pa[2],
                "color": C_AD,
                "marker": "o",
            },
            {
                "cohort": "GSE33000 · Bulk PFC",
                "diagnosis_definition": "AD vs non-demented Control",
                "effect_scale": "log2FC",
                "CI_available": True,
                "ZNF335_fc": float(g330_z["log2FC"]),
                "ZNF335_lo": float(g330_z["CI_L"]),
                "ZNF335_hi": float(g330_z["CI_R"]),
                "ANKLE2_fc": float(g330_a["log2FC"]),
                "ANKLE2_lo": float(g330_a["CI_L"]),
                "ANKLE2_hi": float(g330_a["CI_R"]),
                "color": C_BULK,
                "marker": "s",
            },
            {
                "cohort": "GSE125583 · Bulk FFG",
                "diagnosis_definition": "AD vs Control",
                "effect_scale": "log2FC",
                "CI_available": True,
                "ZNF335_fc": float(g125_z["log2FC"]),
                "ZNF335_lo": float(g125_z["CI_L"]),
                "ZNF335_hi": float(g125_z["CI_R"]),
                "ANKLE2_fc": float(g125_a["log2FC"]),
                "ANKLE2_lo": float(g125_a["CI_L"]),
                "ANKLE2_hi": float(g125_a["CI_R"]),
                "color": C_BULK,
                "marker": "^",
            },
        ]
    )

    df_a.to_csv(OUT_DIR / "SourceData_Fig2v2_a_expression.csv", index=False)
    df_b.to_csv(OUT_DIR / "SourceData_Fig2v2_b_detection.csv", index=False)
    df_c.to_csv(OUT_DIR / "SourceData_Fig2v2_c_sensitivity_8models.csv", index=False)
    df_d.drop(columns=["color", "marker"]).to_csv(OUT_DIR / "SourceData_Fig2v2_d_cross_cohort_quadrant.csv", index=False)

    meta = {
        "pz": pz,
        "pa": pa,
        "pct_z": 100.0 * (2.0 ** pz[0] - 1.0),
        "pct_a": 100.0 * (2.0 ** pa[0] - 1.0),
        "g5_z_ad": float(g5_z["AD_median"]) * 100.0,
        "g5_z_ct": float(g5_z["Control_median"]) * 100.0,
        "g5_a_ad": float(g5_a["AD_median"]) * 100.0,
        "g5_a_ct": float(g5_a["Control_median"]) * 100.0,
        "n_seeds_pass": n_seeds_pass,
        "n_seeds_total": n_seeds_total,
    }
    return df_a, df_b, df_c, df_d, meta


def draw_half_violin(ax, vals: np.ndarray, x0: float, color: str, width: float = 0.23, side: int = 1):
    q01, q99 = np.percentile(vals, [0.5, 99.5])
    lo = min(q01, np.percentile(vals, 1)) - 0.15
    hi = max(q99, np.max(vals)) + 0.15
    yg = np.linspace(lo, hi, 180)
    kde = gaussian_kde(vals, bw_method="scott")(yg)
    kde_scaled = (kde / kde.max()) * width
    ax.fill_betweenx(yg, x0, x0 + side * kde_scaled, facecolor=color, alpha=0.22, edgecolor="none", zorder=1)
    ax.plot(x0 + side * kde_scaled, yg, color=color, lw=0.85, zorder=2)


def build_figure():
    df_a, df_b, df_c, df_d, meta = load_all_data()

    # Nature Neuroscience double-column: 183 mm x 168 mm
    fig = plt.figure(figsize=(183.0 / 25.4, 168.0 / 25.4), dpi=300)

    gs = gridspec.GridSpec(
        2,
        2,
        figure=fig,
        height_ratios=[1.0, 1.38],
        width_ratios=[1.26, 1.0],
        left=0.075,
        right=0.985,
        top=0.952,
        bottom=0.062,
        hspace=0.33,
        wspace=0.24,
    )

    ax_a = fig.add_subplot(gs[0, 0])
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], hspace=0.22)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[1, 0], sharex=ax_b1)

    ax_c = fig.add_subplot(gs[1, 0])

    # Panel d: 2D log2FC Quadrant (top) + Dedicated Mathys 2024 Directional Strip (bottom)
    gs_d = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 1], height_ratios=[1.0, 0.24], hspace=0.34)
    ax_d = fig.add_subplot(gs_d[0, 0])
    ax_d_math = fig.add_subplot(gs_d[1, 0])

    # -----------------------------------------------------------------------
    # Panel a: PsychAD Raincloud (explicit Unadjusted vs Adjusted separation)
    # -----------------------------------------------------------------------
    rng = np.random.default_rng(20261201)
    ad_df = df_a.loc[df_a["group"] == "AD"]
    ct_df = df_a.loc[df_a["group"] == "Control"]

    specs_a = [
        ("ZNF335", ct_df["ZNF335_log2CPM"].to_numpy(), -0.22, C_CTRL, -1),
        ("ZNF335", ad_df["ZNF335_log2CPM"].to_numpy(), +0.22, C_AD, +1),
        ("ANKLE2", ct_df["ANKLE2_log2CPM"].to_numpy(), 1.13, C_CTRL, -1),
        ("ANKLE2", ad_df["ANKLE2_log2CPM"].to_numpy(), 1.57, C_AD, +1),
    ]

    for _, vals, x0, col, side in specs_a:
        draw_half_violin(ax_a, vals, x0 + side * 0.055, col, width=0.22, side=side)
        jit = rng.uniform(-0.042, 0.042, size=len(vals))
        ax_a.scatter(x0 - side * 0.04 + jit, vals, s=4.2, color=col, alpha=0.24, edgecolors="none", rasterized=True, zorder=2)
        q25, med, q75 = np.percentile(vals, [25, 50, 75])
        w_lo, w_hi = np.percentile(vals, [5, 95])
        ax_a.plot([x0, x0], [w_lo, w_hi], color=col, lw=0.95, zorder=3)
        ax_a.add_patch(plt.Rectangle((x0 - 0.045, q25), 0.09, q75 - q25, facecolor="white", edgecolor=col, lw=0.95, zorder=4))
        ax_a.plot([x0 - 0.045, x0 + 0.045], [med, med], color=col, lw=1.45, zorder=5)

    # Shared top header clearly distinguishing adjusted count-model brackets from unadjusted distributions
    ax_a.text(0.675, 7.52, "Adjusted count-model effect (AD vs author control)", fontsize=5.6, fontweight="bold", color=C_SUB, ha="center", va="bottom")

    pz, pa = meta["pz"], meta["pa"]
    pct_z_str = f"{fmt_num(meta['pct_z'], 1)}%"
    pct_a_str = f"{fmt_num(meta['pct_a'], 1)}%"
    for x_l, x_r, y_br, fc_val, holm_val, pct_txt in [
        (-0.22, 0.22, 6.12, pz[0], pz[3], pct_z_str),
        (1.13, 1.57, 6.12, pa[0], pa[3], pct_a_str),
    ]:
        ax_a.plot([x_l, x_l, x_r, x_r], [y_br - 0.14, y_br, y_br, y_br - 0.14], color=C_TEXT, lw=0.65)
        ax_a.text(
            0.5 * (x_l + x_r),
            y_br + 0.10,
            f"log₂FC = {fmt_num(fc_val)} ({pct_txt})\n{fmt_p(holm_val, 'Holm2')}",
            fontsize=5.4,
            color=C_TEXT,
            ha="center",
            va="bottom",
            linespacing=1.20,
        )

    # Explicit shared note for the single double-zero AD donor at -1.0
    ax_a.text(0.86, -1.00, "same double-zero AD donor", fontsize=5.3, style="italic", color=C_SUB, ha="center", va="center")

    ax_a.set_xlim(-0.68, 2.05)
    ax_a.set_ylim(-1.45, 7.95)
    ax_a.set_xticks([0.0, 1.35])
    ax_a.set_xticklabels(["ZNF335", "ANKLE2"], fontsize=6.4, fontweight="bold")
    ax_a.set_yticks([-1, 0, 2, 4, 6])
    ax_a.set_yticklabels(["−1", "0", "2", "4", "6"])
    ax_a.set_ylabel("Unadjusted expression, log₂(CPM + 0.5)", labelpad=3.0, color=C_TEXT)
    ax_a.set_title("PsychAD MSSM DLPFC IN (n = 596 donors)", loc="left", pad=5.0, fontsize=6.6, fontweight="bold", color=C_TEXT)

    ax_a.scatter([-0.58], [0.68], s=13, color=C_CTRL, zorder=6)
    ax_a.text(-0.50, 0.68, "Control (n = 264)", fontsize=5.5, color=C_CTRL, va="center", ha="left")
    ax_a.scatter([0.46], [0.68], s=13, color=C_AD, zorder=6)
    ax_a.text(0.54, 0.68, "Pathology AD (n = 332)", fontsize=5.5, color=C_AD, va="center", ha="left")

    # -----------------------------------------------------------------------
    # Panel b: Stacked ECDF Curves — 0-70% (0 clipped donors!) + solid/dashed
    # -----------------------------------------------------------------------
    ad_b = df_b.loc[df_b["group"] == "AD"]
    ct_b = df_b.loc[df_b["group"] == "Control"]
    assert float(df_b["ZNF335_det_pct"].max()) < 70.0 and float(df_b["ANKLE2_det_pct"].max()) < 70.0

    for ax_sub, col_name, gene_lbl, med_ad, med_ct, show_x in [
        (ax_b1, "ZNF335_det_pct", "ZNF335⁺ nuclei", meta["g5_z_ad"], meta["g5_z_ct"], False),
        (ax_b2, "ANKLE2_det_pct", "ANKLE2⁺ nuclei", meta["g5_a_ad"], meta["g5_a_ct"], True),
    ]:
        v_ct = np.sort(ct_b[col_name].to_numpy())
        v_ad = np.sort(ad_b[col_name].to_numpy())
        y_ct = np.arange(1, len(v_ct) + 1) / len(v_ct)
        y_ad = np.arange(1, len(v_ad) + 1) / len(v_ad)

        ax_sub.plot([0.0, 70.0], [0.5, 0.5], color="#E1E4E8", lw=0.6, ls=":", zorder=0)
        ax_sub.step(v_ct, y_ct, where="post", color=C_CTRL, lw=1.15, ls="--", zorder=3)
        ax_sub.step(v_ad, y_ad, where="post", color=C_AD, lw=1.20, ls="-", zorder=4)
        ax_sub.scatter([med_ct, med_ad], [0.5, 0.5], s=13, color=[C_CTRL, C_AD], edgecolors="white", linewidths=0.4, zorder=5)

        ax_sub.set_xlim(0.0, 70.0)
        ax_sub.set_ylim(-0.02, 1.06)
        ax_sub.set_yticks([0.0, 0.5, 1.0])
        ax_sub.set_yticklabels(["0", "0.5", "1.0"])
        ax_sub.set_ylabel("ECDF", labelpad=2.5, color=C_TEXT)

        diff_pp = med_ad - med_ct
        ax_sub.text(
            68.5,
            0.06,
            f"{gene_lbl}\nAD {med_ad:.1f}% vs Ctrl {med_ct:.1f}%\n(Δ = {fmt_num(diff_pp, 1)} pp)",
            fontsize=5.4,
            color=C_TEXT,
            ha="right",
            va="bottom",
            linespacing=1.20,
        )
        if not show_x:
            ax_sub.tick_params(labelbottom=False)
            ax_sub.set_title("Single-nucleus detection (G5 descriptive)", loc="left", pad=5.0, fontsize=6.6, fontweight="bold", color=C_TEXT)
            # Mini line-style key in upper-left of b1
            ax_sub.plot([2.0, 8.5], [0.90, 0.90], color=C_AD, lw=1.2, ls="-")
            ax_sub.text(10.0, 0.90, "AD", fontsize=5.3, color=C_AD, va="center", ha="left")
            ax_sub.plot([2.0, 8.5], [0.74, 0.74], color=C_CTRL, lw=1.15, ls="--")
            ax_sub.text(10.0, 0.74, "Ctrl", fontsize=5.3, color=C_CTRL, va="center", ha="left")
        else:
            ax_sub.set_xticks([0, 10, 20, 30, 40, 50, 60, 70])
            ax_sub.set_xlabel("Positive IN nuclei per donor (%)", labelpad=3.0, color=C_TEXT)

    # -----------------------------------------------------------------------
    # Panel c: Hero 8-Specification Forest (exact max Holm2 + separated D2-b)
    # -----------------------------------------------------------------------
    # 7 parametric models at y = 7.4, 6.4, ..., 1.4; divider at y = 0.72; D2-b at y = 0.0
    y_rows = np.array([7.4, 6.4, 5.4, 4.4, 3.4, 2.4, 1.4, 0.0])
    dodge = 0.17

    for i in range(7):
        if i % 2 == 0:
            ax_c.axhspan(y_rows[i] - 0.44, y_rows[i] + 0.44, facecolor="#F6F8FA", zorder=0)
    # Subtle distinct band for D2-b seed block
    ax_c.axhspan(-0.48, 0.48, facecolor="#FBF8F3", zorder=0)
    ax_c.plot([-0.48, 0.11], [0.72, 0.72], color="#D0D7DE", lw=0.65, ls="-", zorder=1)

    # Vertical zero reference line
    ax_c.plot([0.0, 0.0], [-0.52, 7.92], color=C_ZERO, lw=0.8, ls="--", zorder=1)

    for i, row in df_c.iterrows():
        yb = y_rows[i]
        is_seed = row["interval_type"] == "20-seed range"
        lines_lbl = row["model_label"].split("\n")

        ax_c.text(-0.478, yb + 0.15, lines_lbl[0], fontsize=5.4, fontweight="bold" if i == 0 else "normal", color=C_TEXT, ha="left", va="center")
        ax_c.text(-0.478, yb - 0.18, lines_lbl[1], fontsize=5.2, color=C_SUB, ha="left", va="center")

        if not is_seed:
            # Parametric 95% CI whiskers
            ax_c.plot([row["ZNF335_lo"], row["ZNF335_hi"]], [yb + dodge, yb + dodge], color=C_ZNF, lw=1.15, solid_capstyle="round", zorder=2)
            ax_c.plot(row["ZNF335_est"], yb + dodge, marker="o", ms=4.0, mfc=C_ZNF, mec="white", mew=0.4, zorder=4)

            ax_c.plot([row["ANKLE2_lo"], row["ANKLE2_hi"]], [yb - dodge, yb - dodge], color=C_ANK, lw=1.15, solid_capstyle="round", zorder=2)
            ax_c.plot(row["ANKLE2_est"], yb - dodge, marker="D", ms=3.7, mfc=C_ANK, mec="white", mew=0.4, zorder=4)

            # Exact numeric max Holm2 (ZERO rounded <= 0.001 bugs!)
            ax_c.text(0.014, yb, fmt_p_compact(float(row["max_Holm2"])), fontsize=5.4, color=C_TEXT, ha="left", va="center")
        else:
            # D2-b 20-seed [min, max] capped range bars (visibly distinct from 95% CI!)
            for lo, hi, est, yc_s, col, mk in [
                (row["ZNF335_lo"], row["ZNF335_hi"], row["ZNF335_est"], yb + dodge, C_ZNF, "o"),
                (row["ANKLE2_lo"], row["ANKLE2_hi"], row["ANKLE2_est"], yb - dodge, C_ANK, "D"),
            ]:
                ax_c.plot([lo, hi], [yc_s, yc_s], color=col, lw=1.55, zorder=2)
                ax_c.plot([lo, lo], [yc_s - 0.08, yc_s + 0.08], color=col, lw=1.0, zorder=2)
                ax_c.plot([hi, hi], [yc_s - 0.08, yc_s + 0.08], color=col, lw=1.0, zorder=2)
                ax_c.plot(est, yc_s, marker=mk, ms=3.8, mfc=col, mec="white", mew=0.4, zorder=4)

            ax_c.text(0.014, yb + 0.14, f"{meta['n_seeds_pass']}/{meta['n_seeds_total']} seeds", fontsize=5.3, fontweight="bold", color=C_TEXT, ha="left", va="center")
            ax_c.text(0.014, yb - 0.16, "both Holm2<0.05", fontsize=5.1, color=C_SUB, ha="left", va="center")

    ax_c.set_yticks([])
    ax_c.spines["left"].set_visible(False)
    ax_c.set_xlim(-0.485, 0.138)
    ax_c.set_ylim(-0.56, 8.58)
    ax_c.set_xticks([-0.20, -0.15, -0.10, -0.05, 0.0])
    ax_c.set_xticklabels(["−0.20", "−0.15", "−0.10", "−0.05", "0"])
    ax_c.set_xlabel("AD vs Control effect (95% CI; D2-b: 20-seed range)", labelpad=3.0, color=C_TEXT)
    ax_c.set_title("Primary & 7 prespecified sensitivity specifications", loc="left", pad=5.0, fontsize=6.6, fontweight="bold", color=C_TEXT)

    ax_c.text(-0.478, 8.26, "Specification (estimand)", fontsize=5.5, fontweight="bold", color=C_TEXT, va="center", ha="left")
    ax_c.plot(-0.228, 8.26, marker="o", ms=3.7, mfc=C_ZNF, mec=C_ZNF)
    ax_c.text(-0.214, 8.26, "ZNF335", fontsize=5.5, color=C_ZNF, fontweight="bold", va="center", ha="left")
    ax_c.plot(-0.128, 8.26, marker="D", ms=3.5, mfc=C_ANK, mec=C_ANK)
    ax_c.text(-0.114, 8.26, "ANKLE2", fontsize=5.5, color=C_ANK, fontweight="bold", va="center", ha="left")
    ax_c.text(0.014, 8.26, "max Holm2", fontsize=5.4, fontweight="bold", color=C_TEXT, va="center", ha="left")

    # -----------------------------------------------------------------------
    # Panel d (top): 2D log2FC Quadrant — ONLY log2FC-scale cohorts with 95% CI
    # -----------------------------------------------------------------------
    xlim_d = (-0.205, 0.185)
    ylim_d = (-0.245, 0.085)

    ax_d.add_patch(plt.Rectangle((xlim_d[0], ylim_d[0]), 0.0 - xlim_d[0], 0.0 - ylim_d[0], facecolor=C_QUAD, edgecolor="none", zorder=0))
    ax_d.plot([xlim_d[0], xlim_d[1]], [0.0, 0.0], color=C_ZERO, lw=0.75, ls="--", zorder=1)
    ax_d.plot([0.0, 0.0], [ylim_d[0], ylim_d[1]], color=C_ZERO, lw=0.75, ls="--", zorder=1)

    ax_d.text(xlim_d[0] + 0.008, -0.010, "Both point estimates < 0", fontsize=5.3, style="italic", color=C_SUB, ha="left", va="top")

    for _, row in df_d.iterrows():
        x_v, y_v = row["ZNF335_fc"], row["ANKLE2_fc"]
        col, mk = row["color"], row["marker"]
        ax_d.plot([row["ZNF335_lo"], row["ZNF335_hi"]], [y_v, y_v], color=col, lw=1.0, alpha=0.82, zorder=2)
        ax_d.plot([x_v, x_v], [row["ANKLE2_lo"], row["ANKLE2_hi"]], color=col, lw=1.0, alpha=0.82, zorder=2)
        ax_d.plot(x_v, y_v, marker=mk, ms=5.0, mfc=col, mec="white", mew=0.55, zorder=4)

    labels_d = [
        (0, -0.198, -0.205, "left", "top", "PsychAD · DLPFC IN\n(pathology AD; both ↓)", C_AD, True),
        (1, 0.016, -0.180, "left", "top", "GSE33000 · Bulk PFC\n(both < 0; ANKLE2 only)", C_BULK, False),
        (2, 0.016, 0.062, "left", "top", "GSE125583 · Bulk FFG\n(ZNF335 up, FDR = 0.0053)", C_BULK, False),
    ]
    for idx_c, tx, ty, ha, va, txt, col, is_b in labels_d:
        rx, ry = float(df_d.loc[idx_c, "ZNF335_fc"]), float(df_d.loc[idx_c, "ANKLE2_fc"])
        ax_d.annotate(
            txt,
            xy=(rx, ry),
            xytext=(tx, ty),
            fontsize=5.3,
            color=col,
            fontweight="bold" if is_b else "normal",
            ha=ha,
            va=va,
            linespacing=1.18,
            arrowprops=dict(arrowstyle="-", color=col, lw=0.55, alpha=0.65, shrinkA=2, shrinkB=4),
            zorder=5,
        )

    ax_d.set_xlim(*xlim_d)
    ax_d.set_ylim(*ylim_d)
    ax_d.set_xticks([-0.20, -0.10, 0.0, 0.10])
    ax_d.set_xticklabels(["−0.20", "−0.10", "0", "0.10"])
    ax_d.set_yticks([-0.20, -0.15, -0.10, -0.05, 0.0, 0.05])
    ax_d.set_yticklabels(["−0.20", "−0.15", "−0.10", "−0.05", "0", "0.05"])
    ax_d.set_xlabel("ZNF335 AD vs Control log₂FC (marginal 95% CI)", labelpad=2.5, color=C_TEXT)
    ax_d.set_ylabel("ANKLE2 log₂FC", labelpad=2.5, color=C_TEXT)
    ax_d.set_title("Cross-cohort direction (log₂FC scale)", loc="left", pad=5.0, fontsize=6.6, fontweight="bold", color=C_TEXT)

    # -----------------------------------------------------------------------
    # Panel d (bottom strip): Dedicated Mathys 2024 EC IN Directional Box
    # (native Nebula logFC_nb, no CI — NOT placed on log2FC axis!)
    # -----------------------------------------------------------------------
    ax_d_math.set_xlim(0.0, 1.0)
    ax_d_math.set_ylim(0.0, 1.0)
    ax_d_math.axis("off")
    ax_d_math.add_patch(
        plt.Rectangle((0.0, 0.04), 1.0, 0.92, facecolor="#F5F2FA", edgecolor=C_MATH, lw=0.7, zorder=0)
    )
    ax_d_math.text(
        0.03,
        0.84,
        "Mathys 2024 · EC IN (author Table 9; native scale, no CI)",
        fontsize=5.4,
        fontweight="bold",
        color=C_MATH,
        ha="left",
        va="top",
    )
    ax_d_math.text(
        0.03,
        0.48,
        "• Clinical AD (cogdxad): ZNF335 ↓ & ANKLE2 ↓ (2-method)",
        fontsize=5.2,
        color=C_TEXT,
        ha="left",
        va="top",
    )
    ax_d_math.text(
        0.03,
        0.22,
        "• Pathology AD (nrad): ANKLE2 ↓ only (not dual decrease)",
        fontsize=5.2,
        color=C_SUB,
        ha="left",
        va="top",
    )

    add_panel_letter(fig, ax_a, "a", dx_pt=-26.0, dy_pt=8.0)
    add_panel_letter(fig, ax_b1, "b", dx_pt=-26.0, dy_pt=8.0)
    add_panel_letter(fig, ax_c, "c", dx_pt=-26.0, dy_pt=8.0)
    add_panel_letter(fig, ax_d, "d", dx_pt=-26.0, dy_pt=8.0)

    base = OUT_DIR / "Fig2_v2_ad_dual_decrease"
    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_a, ax_b1, ax_c, ax_d],
        panel_ids=["a", "b", "c", "d"],
        row_groups=[],
        column_groups=[["a", "c"], ["b", "d"]],
        exclude_axes=[ax_b2, ax_d_math],
        exemptions=[
            {"panels": ["b", "d"], "checks": ["row", "column", "panel-width"], "reason": "Composite right-column panels (stacked ECDF in b; quadrant + directional strip in d)."},
        ],
        json_out=str(base) + ".alignment.json",
        overlay_svg=str(base) + ".alignment.svg",
        tolerance_pt=1.5,
        gutter_tolerance_pt=1.5,
        require_panel_labels=True,
        strict=True,
    )

    fig.savefig(str(base) + ".pdf")
    fig.savefig(str(base) + ".svg")
    fig.savefig(str(base) + ".png", dpi=600)
    fig.savefig(str(base) + ".tiff", dpi=600)
    plt.close(fig)
    print("SUCCESS: Exported Main Figure 2 v2 and passed alignment gate.")


if __name__ == "__main__":
    build_figure()
