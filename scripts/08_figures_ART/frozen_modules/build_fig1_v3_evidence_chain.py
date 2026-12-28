"""
Main Figure 1 v3 (Nature Neuroscience double-column, 183 mm x 188 mm):
Reproducible donor-level neuronal ZNF335-ANKLE2 co-expression across four
independent human brain snRNA-seq study cohorts.

Incorporates all P0 & P1 audit revisions from Fig1_Fig2_Astra_Joint_Analysis_20261201.md:
  - Panel a: Explicit "4 study cohorts · 5 stratum-specific estimates", PsychAD Control
    marked as secondary, explicit correction family tags (BH47 / Holm7 / nominal P),
    neutral "Bulk & all-cell comparators", non-duplicated headers, numeric metadata in CSV.
  - Panel c: Neutral title "Feature-matched reference", Charcoal Black target line
    (reserving crimson strictly for pathology AD across both figures).
  - Panel d: Expanded xlim [-3.15, 3.15] (asserting 0 clipped donors; Donor_987 at 2.990
    retained inside plot and top KDE), explicit "Within-group z-residuals" marginal note.
  - Panel e: Includes ALL 4 cohorts (5 rows, adding HVS 0.327 -> 0.287 with CI [-0.0001, 0.547]),
    unified sign convention (delta_adj_minus_base = r_adj - r_base in CSV & plot).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, pearsonr, rankdata, t as student_t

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

# Unified cross-figure color system (zero meaning collision with Fig 2 v2)
C_EXCIT = "#1B4F72"   # Deep Navy: Excitatory L5 IT
C_INHIB = "#0E7C7B"   # Deep Teal: Inhibitory IN (GSE183068)
C_AD = "#B83B3A"      # Muted Crimson: Strictly Pathology AD
C_CTRL = "#2E6B9E"    # Slate Blue: Strictly Author Control
C_BULK = "#6E7378"    # Neutral Slate Gray: Bulk / all-cell comparators
C_NULL = "#9AA4AE"    # Cool Neutral Gray: 10k matched reference
C_TEXT = "#1F2328"    # Charcoal Black (also used for target reference line in 1c)
C_SUB = "#57606A"
C_ZERO = "#8C959F"
C_BAND = "#F4F7FA"
C_BAND_B = "#F7F7F7"


def ols_rank_residuals(x_raw: np.ndarray, y_raw: np.ndarray, X: np.ndarray):
    rx = rankdata(x_raw, method="average")
    ry = rankdata(y_raw, method="average")
    bx, *_ = np.linalg.lstsq(X, rx, rcond=None)
    by, *_ = np.linalg.lstsq(X, ry, rcond=None)
    ex = rx - X @ bx
    ey = ry - X @ by
    zx = (ex - ex.mean()) / ex.std(ddof=1)
    zy = (ey - ey.mean()) / ey.std(ddof=1)
    return ex, ey, zx, zy


def ols_fit_ci(x: np.ndarray, y: np.ndarray, grid_n: int = 120):
    n = len(x)
    xm, ym = x.mean(), y.mean()
    sxx = np.sum((x - xm) ** 2)
    slope = np.sum((x - xm) * (y - ym)) / sxx
    intercept = ym - slope * xm
    resid = y - (intercept + slope * x)
    s2 = np.sum(resid**2) / (n - 2)
    xg = np.linspace(x.min(), x.max(), grid_n)
    yg = intercept + slope * xg
    se = np.sqrt(s2 * (1.0 / n + (xg - xm) ** 2 / sxx))
    t_crit = student_t.ppf(0.975, df=n - 2)
    return xg, yg, yg - t_crit * se, yg + t_crit * se


def fmt_p(val: float, prefix: str = "P") -> str:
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
    # --- SEA-AD MTG L5 IT ---
    sea_parent = pd.read_csv(RESULTS_ROOT / "SEA_AD_L5IT_followup/parent_reproduction.csv").iloc[0]
    sea_frozen = pd.read_csv(RESULTS_ROOT / "SEA_AD_L5IT_followup/all_frozen_models.csv")
    sea_comp = sea_frozen.loc[sea_frozen["model"] == "composition_adjusted"].iloc[0]
    sea_bh47 = 0.00236830  # Verified 47-slot screening BH from SEA-AD discovery

    sea_in = pd.read_csv(RESULTS_ROOT / "SEA_AD_L5IT_followup/parent_normalized_inputs.csv")
    sea_des = pd.read_csv(RESULTS_ROOT / "SEA_AD_L5IT_followup/parent_reproduction_design.csv")
    sea_m = sea_in[["donor", "ZNF335_logCPM", "ANKLE2_logCPM"]].merge(
        sea_des, on="donor", validate="one_to_one"
    )
    X_sea = sea_m[["intercept", "sex_Male", "age", "rin", "pmi", "log_library"]].to_numpy(float)
    ex, ey, zx, zy = ols_rank_residuals(
        sea_m["ZNF335_logCPM"].to_numpy(float),
        sea_m["ANKLE2_logCPM"].to_numpy(float),
        X_sea,
    )
    assert abs(pearsonr(ex, ey)[0] - float(sea_parent["r"])) < 1e-6
    df_b = pd.DataFrame(
        {
            "donor": sea_m["donor"],
            "ZNF335_rank_residual": ex,
            "ANKLE2_rank_residual": ey,
            "ZNF335_z_residual": zx,
            "ANKLE2_z_residual": zy,
        }
    )

    # --- SEA-AD 10,000 Feature-Matched Reference ---
    ref_sum = pd.read_csv(RESULTS_ROOT / "SEA_AD_L5IT_followup/reference_summary.csv")
    ref_comp = ref_sum.loc[
        (ref_sum["model"] == "composition_adjusted")
        & (ref_sum["reference"] == "matched_cross_pairs")
    ].iloc[0]
    mp_all = pd.read_csv(RESULTS_ROOT / "SEA_AD_L5IT_followup/all_matched_pair_correlations.csv")
    df_c = mp_all.loc[mp_all["model"] == "composition_adjusted"].copy()
    df_c["target_r"] = float(ref_comp["target_r"])
    df_c["target_percentile"] = float(ref_comp["target_percentile"])
    assert len(df_c) == 10000

    # --- HVS MTG L5 IT (primary + composition_adjusted) ---
    hvs_res = pd.read_csv(RESULTS_ROOT / "HVS_L5IT_validation/coexpression_results.csv")
    hvs_pri = hvs_res.loc[hvs_res["model"] == "primary_MTG58"].iloc[0]
    hvs_ext = pd.read_csv(RESULTS_ROOT / "HVS_L5IT_state_extension/all_frozen_models.csv")
    hvs_comp = hvs_ext.loc[hvs_ext["model"] == "composition_adjusted"].iloc[0]

    # --- GSE183068 PFC IN (primary + AU5 composition_adjusted) ---
    g18_res = pd.read_csv(RESULTS_ROOT / "GSE183068_broad_v1/coexpression_results.csv")
    g18_in = g18_res.loc[g18_res["key"] == "Inhibitory_neurons__primary"].iloc[0]
    au5_res = pd.read_csv(RESULTS_ROOT / "AU4_AU5_neuronal_v1_20261124/AU5_results.csv")
    au5_adj = au5_res.loc[au5_res["model"] == "composition_adjusted"].iloc[0]

    # --- PsychAD MSSM DLPFC IN ---
    pa_pri = pd.read_csv(RESULTS_ROOT / "PsychAD_two_gene_models_v1_20261127/primary_results.csv")
    pa_sec = pd.read_csv(RESULTS_ROOT / "PsychAD_two_gene_models_v1_20261127/secondary_results.csv")
    pa_sub = pd.read_csv(RESULTS_ROOT / "PsychAD_subclass_and_depth_sensitivity_v1_20261128/sensitivity_summary.csv")

    pa_ad_row = pa_pri.loc[pa_pri["model"] == "A_primary"].iloc[0]
    pa_ctrl_row = pa_sec.loc[pa_sec["model"] == "Control_within"].iloc[0]
    pa_ad_sub = pa_sub.loc[(pa_sub["model"] == "A_subclass") & (pa_sub["stat"] == "r_AD")].iloc[0]
    pa_ctrl_sub = pa_sub.loc[(pa_sub["model"] == "A_subclass") & (pa_sub["stat"] == "r_Control")].iloc[0]

    pa_don = pd.read_csv(RESULTS_ROOT / "PsychAD_subclass_and_depth_sensitivity_v1_20261128/donor_analysis.csv")
    pa_rows = []
    for g_int, g_name, target_r in [(1, "AD", float(pa_ad_row["estimate"])), (0, "Control", float(pa_ctrl_row["estimate"]))]:
        sub = pa_don.loc[pa_don["group"] == g_int].copy()
        lib_safe = np.maximum(sub["lib"].to_numpy(float), 1.0)
        z_lcpm = np.log2(1e6 * sub["ZNF335"].to_numpy(float) / lib_safe + 0.5)
        a_lcpm = np.log2(1e6 * sub["ANKLE2"].to_numpy(float) / lib_safe + 0.5)
        X_pa = np.column_stack(
            [
                np.ones(len(sub)),
                sub["age"].to_numpy(float),
                sub["male"].to_numpy(float),
                np.log2(lib_safe),
            ]
        )
        ex_p, ey_p, zx_p, zy_p = ols_rank_residuals(z_lcpm, a_lcpm, X_pa)
        assert abs(pearsonr(ex_p, ey_p)[0] - target_r) < 1e-6
        pa_rows.append(
            pd.DataFrame(
                {
                    "donor": sub["donor"].values,
                    "group": g_name,
                    "ZNF335_rank_residual": ex_p,
                    "ANKLE2_rank_residual": ey_p,
                    "ZNF335_z_residual": zx_p,
                    "ANKLE2_z_residual": zy_p,
                }
            )
        )
    df_d = pd.concat(pa_rows, ignore_index=True)

    # --- Bulk & All-cell Comparators ---
    g125_res = pd.read_csv(RESULTS_ROOT / "GSE125583_validation/coexpression_results.csv")
    g125_ov = g125_res.loc[g125_res["analysis"] == "overall_counts"].iloc[0]
    g125_rob = json.loads((RESULTS_ROOT / "GSE125583_validation/coexpression_robustness.json").read_text(encoding="utf-8"))

    g330_res = pd.read_csv(RESULTS_ROOT / "GSE33000_validation/coexpression_results.csv")
    g330_ov = g330_res.loc[g330_res["analysis"] == "overall"].iloc[0]
    g330_rob = json.loads((RESULTS_ROOT / "GSE33000_validation/coexpression_robustness.json").read_text(encoding="utf-8"))

    g157_res = pd.read_csv(RESULTS_ROOT / "GSE157827_coexpression/coexpression_results.csv")
    g157_pri = g157_res.loc[g157_res["model"] == "primary_diagnosis_library"].iloc[0]

    # --- Panel a: Forest Table (with full numeric metadata) ---
    df_a = pd.DataFrame(
        [
            {
                "block": "Neuronal snRNA-seq",
                "cohort_label": "SEA-AD · MTG L5 IT (discovery)",
                "n": int(sea_parent["n"]),
                "r": float(sea_parent["r"]),
                "ci_low": float(sea_parent["CI_L"]),
                "ci_high": float(sea_parent["CI_R"]),
                "p_raw": float(sea_parent["P_Value"]),
                "p_adjusted": sea_bh47,
                "family_size": 47,
                "endpoint_role": "discovery_primary",
                "stat_label": fmt_p(sea_bh47, "BH47"),
                "color": C_EXCIT,
                "marker": "o",
            },
            {
                "block": "Neuronal snRNA-seq",
                "cohort_label": "HVS · MTG L5 IT (non-AD surgical)",
                "n": int(hvs_pri["n"]),
                "r": float(hvs_pri["r"]),
                "ci_low": float(hvs_pri["CI_L"]),
                "ci_high": float(hvs_pri["CI_R"]),
                "p_raw": float(hvs_pri["P_Value"]),
                "p_adjusted": np.nan,
                "family_size": 1,
                "endpoint_role": "external_primary",
                "stat_label": fmt_p(float(hvs_pri["P_Value"]), "P"),
                "color": C_EXCIT,
                "marker": "o",
            },
            {
                "block": "Neuronal snRNA-seq",
                "cohort_label": "GSE183068 · PFC IN (AD study)",
                "n": int(g18_in["n"]),
                "r": float(g18_in["r"]),
                "ci_low": float(g18_in["CI_low"]),
                "ci_high": float(g18_in["CI_high"]),
                "p_raw": float(g18_in["P"]),
                "p_adjusted": float(g18_in["Holm"]),
                "family_size": 7,
                "endpoint_role": "external_primary",
                "stat_label": fmt_p(float(g18_in["Holm"]), "Holm7"),
                "color": C_INHIB,
                "marker": "o",
            },
            {
                "block": "Neuronal snRNA-seq",
                "cohort_label": "PsychAD · DLPFC IN (pathology AD)",
                "n": int(pa_ad_row["n"]),
                "r": float(pa_ad_row["estimate"]),
                "ci_low": float(pa_ad_row["CI_low"]),
                "ci_high": float(pa_ad_row["CI_high"]),
                "p_raw": float(pa_ad_row["P"]),
                "p_adjusted": np.nan,
                "family_size": 1,
                "endpoint_role": "external_primary",
                "stat_label": fmt_p(float(pa_ad_row["P"]), "P"),
                "color": C_AD,
                "marker": "o",
            },
            {
                "block": "Neuronal snRNA-seq",
                "cohort_label": "PsychAD · DLPFC IN (Ctrl, secondary)",
                "n": int(pa_ctrl_row["n"]),
                "r": float(pa_ctrl_row["estimate"]),
                "ci_low": float(pa_ctrl_row["CI_low"]),
                "ci_high": float(pa_ctrl_row["CI_high"]),
                "p_raw": float(pa_ctrl_row["P"]),
                "p_adjusted": np.nan,
                "family_size": 1,
                "endpoint_role": "secondary_control_stratum",
                "stat_label": fmt_p(float(pa_ctrl_row["P"]), "P"),
                "color": C_CTRL,
                "marker": "^",
            },
            {
                "block": "Bulk & all-cell comparators",
                "cohort_label": "GSE125583 · Bulk FFG",
                "n": int(g125_ov["n"]),
                "r": float(g125_ov["partial_rank_r"]),
                "ci_low": float(g125_rob["bootstrap95_r"][0]),
                "ci_high": float(g125_rob["bootstrap95_r"][1]),
                "p_raw": float(g125_ov["P_Value"]),
                "p_adjusted": float(g125_ov["FDR"]),
                "family_size": 4,
                "endpoint_role": "bulk_comparator",
                "stat_label": fmt_p(float(g125_ov["P_Value"]), "P"),
                "color": C_BULK,
                "marker": "s",
            },
            {
                "block": "Bulk & all-cell comparators",
                "cohort_label": "GSE33000 · Bulk PFC",
                "n": int(g330_ov["n"]),
                "r": float(g330_ov["partial_rank_r"]),
                "ci_low": float(g330_rob["bootstrap95_r"][0]),
                "ci_high": float(g330_rob["bootstrap95_r"][1]),
                "p_raw": float(g330_ov["P_Value"]),
                "p_adjusted": float(g330_ov["FDR"]),
                "family_size": 4,
                "endpoint_role": "bulk_comparator",
                "stat_label": fmt_p(float(g330_ov["P_Value"]), "P"),
                "color": C_BULK,
                "marker": "s",
            },
            {
                "block": "Bulk & all-cell comparators",
                "cohort_label": "GSE157827 · All-cell PFC pseudobulk",
                "n": int(g157_pri["n"]),
                "r": float(g157_pri["r"]),
                "ci_low": float(g157_pri["CI_L"]),
                "ci_high": float(g157_pri["CI_R"]),
                "p_raw": float(g157_pri["P_Value"]),
                "p_adjusted": np.nan,
                "family_size": 1,
                "endpoint_role": "allcell_comparator",
                "stat_label": fmt_p(float(g157_pri["P_Value"]), "P"),
                "color": C_BULK,
                "marker": "s",
            },
        ]
    )

    # --- Panel e: ALL 4 Cohorts (5 rows, incl. HVS!) with unified delta = r_adj - r_base ---
    e_rows = [
        ("SEA-AD · MTG L5 IT (7 supertypes, n = 83)", float(sea_parent["r"]), float(sea_comp["r"]), float(sea_comp["CI_L"]), float(sea_comp["CI_R"]), C_EXCIT, "o"),
        ("HVS · MTG L5 IT (6 supertypes, n = 58)", float(hvs_pri["r"]), float(hvs_comp["r"]), float(hvs_comp["CI_L"]), float(hvs_comp["CI_R"]), C_EXCIT, "o"),
        ("GSE183068 · PFC IN (4 inferred, n = 44)", float(g18_in["r"]), float(au5_adj["r"]), float(au5_adj["ci_low"]), float(au5_adj["ci_high"]), C_INHIB, "o"),
        ("PsychAD · DLPFC IN AD (7 subclasses, n = 332)", float(pa_ad_row["estimate"]), float(pa_ad_sub["estimate"]), float(pa_ad_sub["CI_low_or_min"]), float(pa_ad_sub["CI_high_or_max"]), C_AD, "o"),
        ("PsychAD · DLPFC IN Ctrl (7 subclasses, n = 264)", float(pa_ctrl_row["estimate"]), float(pa_ctrl_sub["estimate"]), float(pa_ctrl_sub["CI_low_or_min"]), float(pa_ctrl_sub["CI_high_or_max"]), C_CTRL, "^"),
    ]
    df_e = pd.DataFrame(
        [
            {
                "label": lbl,
                "r_base": rb,
                "r_adj": ra,
                "adj_ci_low": lo,
                "adj_ci_high": hi,
                "delta_adj_minus_base": ra - rb,
                "color": col,
                "marker": mk,
            }
            for lbl, rb, ra, lo, hi, col, mk in e_rows
        ]
    )

    # Save enriched Source Data CSVs
    df_a.drop(columns=["color", "marker"]).to_csv(OUT_DIR / "SourceData_Fig1v3_a_forest.csv", index=False)
    df_b.to_csv(OUT_DIR / "SourceData_Fig1v3_b_SEAAD_scatter.csv", index=False)
    df_c.to_csv(OUT_DIR / "SourceData_Fig1v3_c_SEAAD_10k_background.csv", index=False)
    df_d.to_csv(OUT_DIR / "SourceData_Fig1v3_d_PsychAD_scatter.csv", index=False)
    df_e.drop(columns=["color", "marker"]).to_csv(OUT_DIR / "SourceData_Fig1v3_e_paired_composition.csv", index=False)

    meta = {
        "sea_r": float(sea_parent["r"]),
        "sea_ci": (float(sea_parent["CI_L"]), float(sea_parent["CI_R"])),
        "sea_p": float(sea_parent["P_Value"]),
        "sea_bh47": sea_bh47,
        "ref_target_r": float(ref_comp["target_r"]),
        "ref_median_r": float(ref_comp["reference_median_r"]),
        "ref_p95_r": float(ref_comp["reference_95th_percentile_r"]),
        "ref_pct": float(ref_comp["target_percentile"]),
        "pa_ad_r": float(pa_ad_row["estimate"]),
        "pa_ad_p": float(pa_ad_row["P"]),
        "pa_ctrl_r": float(pa_ctrl_row["estimate"]),
        "pa_ctrl_p": float(pa_ctrl_row["P"]),
    }
    return df_a, df_b, df_c, df_d, df_e, meta


def build_figure():
    df_a, df_b, df_c, df_d, df_e, meta = load_all_data()

    # Nature Neuroscience double-column: 183 mm x 188 mm
    fig = plt.figure(figsize=(183.0 / 25.4, 188.0 / 25.4), dpi=300)

    gs = gridspec.GridSpec(
        3,
        2,
        figure=fig,
        height_ratios=[1.16, 0.96, 1.18],
        width_ratios=[1.0, 1.0],
        left=0.078,
        right=0.985,
        top=0.962,
        bottom=0.052,
        hspace=0.35,
        wspace=0.25,
    )

    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])

    gs_d = gridspec.GridSpecFromSubplotSpec(
        2,
        2,
        subplot_spec=gs[2, 0],
        height_ratios=[0.20, 1.0],
        width_ratios=[1.0, 0.18],
        hspace=0.04,
        wspace=0.04,
    )
    ax_d = fig.add_subplot(gs_d[1, 0])
    ax_d_top = fig.add_subplot(gs_d[0, 0], sharex=ax_d)
    ax_d_right = fig.add_subplot(gs_d[1, 1], sharey=ax_d)
    ax_e = fig.add_subplot(gs[2, 1])

    # -----------------------------------------------------------------------
    # Panel a: Hero Cross-Cohort Forest Plot
    # -----------------------------------------------------------------------
    n_neur = int((df_a["block"] == "Neuronal snRNA-seq").sum())
    y_coords = []
    y_cur = 9.0
    for i, _ in df_a.iterrows():
        if i == n_neur:
            y_cur -= 1.08
        y_coords.append(y_cur)
        y_cur -= 0.92
    y_coords = np.array(y_coords)

    y_neur_top = y_coords[0] + 0.45
    y_neur_bot = y_coords[n_neur - 1] - 0.45
    y_ctrl_top = y_coords[n_neur] + 0.45
    y_ctrl_bot = y_coords[-1] - 0.45

    ax_a.axhspan(y_neur_bot, y_neur_top, xmin=0.0, xmax=1.0, facecolor=C_BAND, zorder=0)
    ax_a.axhspan(y_ctrl_bot, y_ctrl_top, xmin=0.0, xmax=1.0, facecolor=C_BAND_B, zorder=0)

    ax_a.text(
        -2.32,
        y_neur_top + 0.20,
        "Human neuronal snRNA-seq (4 study cohorts; 5 stratum-specific estimates)",
        fontsize=6.0,
        fontweight="bold",
        color=C_EXCIT,
        va="bottom",
        ha="left",
    )
    ax_a.text(
        -2.32,
        y_ctrl_top + 0.16,
        "Bulk cortical tissue & all-cell pseudobulk comparators",
        fontsize=6.0,
        fontweight="bold",
        color=C_SUB,
        va="bottom",
        ha="left",
    )

    y_hdr = y_neur_top + 1.24
    y_rule = y_hdr - 0.22
    ax_a.text(-2.32, y_hdr, "Cohort · region · cell population", fontsize=6.1, fontweight="bold", color=C_TEXT, ha="left", va="bottom")
    ax_a.text(-0.84, y_hdr, "n", fontsize=6.1, fontweight="bold", style="italic", color=C_TEXT, ha="right", va="bottom")
    ax_a.text(0.05, y_hdr, "Partial Spearman r", fontsize=6.1, fontweight="bold", color=C_TEXT, ha="center", va="bottom")
    ax_a.text(0.92, y_hdr, "Estimate [95% CI]", fontsize=6.1, fontweight="bold", color=C_TEXT, ha="left", va="bottom")
    ax_a.text(1.70, y_hdr, "P / adjusted P", fontsize=6.1, fontweight="bold", color=C_TEXT, ha="left", va="bottom")
    ax_a.plot([-2.35, 2.26], [y_rule, y_rule], color=C_TEXT, lw=0.7, clip_on=False)

    ax_a.plot([0.0, 0.0], [y_ctrl_bot - 0.16, y_neur_top + 0.04], color=C_ZERO, lw=0.75, ls="--", zorder=1)

    for i, row in df_a.iterrows():
        yc = y_coords[i]
        c = row["color"]
        ax_a.plot([row["ci_low"], row["ci_high"]], [yc, yc], color=c, lw=1.2, solid_capstyle="round", zorder=2)
        ax_a.plot(row["r"], yc, marker=row["marker"], ms=4.6, mfc=c, mec="white", mew=0.45, zorder=3)
        ax_a.text(-2.32, yc, row["cohort_label"], fontsize=5.8, color=C_TEXT, ha="left", va="center")
        ax_a.text(-0.84, yc, str(row["n"]), fontsize=5.8, color=C_TEXT, ha="right", va="center")
        r_str = f"{fmt_num(row['r'])} [{fmt_num(row['ci_low'])}, {fmt_num(row['ci_high'])}]"
        ax_a.text(0.92, yc, r_str, fontsize=5.7, color=C_TEXT, ha="left", va="center")
        ax_a.text(1.70, yc, row["stat_label"], fontsize=5.7, color=C_TEXT, ha="left", va="center")

    y_axis_line = y_ctrl_bot - 0.30
    ax_a.plot([-0.75, 0.85], [y_axis_line, y_axis_line], color=C_TEXT, lw=0.65, clip_on=False)
    for xt in [-0.5, -0.25, 0.0, 0.25, 0.5, 0.75]:
        ax_a.plot([xt, xt], [y_axis_line, y_axis_line - 0.16], color=C_TEXT, lw=0.65, clip_on=False)
        lbl = fmt_num(xt, 2) if xt != 0 else "0"
        ax_a.text(xt, y_axis_line - 0.26, lbl, fontsize=5.6, color=C_TEXT, ha="center", va="top")

    ax_a.text(
        0.05,
        y_axis_line - 0.84,
        "Covariate-adjusted donor-level partial Spearman r (ZNF335 vs ANKLE2)",
        fontsize=5.9,
        color=C_TEXT,
        ha="center",
        va="top",
    )

    ax_a.set_xlim(-2.36, 2.28)
    ax_a.set_ylim(y_axis_line - 1.22, y_hdr + 0.48)
    ax_a.axis("off")

    # -----------------------------------------------------------------------
    # Panel b: SEA-AD MTG L5 IT Discovery Scatter (n = 83)
    # -----------------------------------------------------------------------
    xb = df_b["ZNF335_z_residual"].to_numpy()
    yb = df_b["ANKLE2_z_residual"].to_numpy()
    xlim_b, ylim_b = (-2.75, 2.75), (-2.55, 3.35)
    assert np.all((xb > xlim_b[0]) & (xb < xlim_b[1])), "Panel b x clipped!"
    assert np.all((yb > ylim_b[0]) & (yb < ylim_b[1])), "Panel b y clipped!"

    ax_b.plot([xlim_b[0], xlim_b[1]], [0.0, 0.0], color="#E1E4E8", lw=0.55, ls="--", zorder=0)
    ax_b.plot([0.0, 0.0], [ylim_b[0], 2.25], color="#E1E4E8", lw=0.55, ls="--", zorder=0)

    xg, yg, ylo, yhi = ols_fit_ci(xb, yb)
    ax_b.fill_between(xg, ylo, yhi, color=C_EXCIT, alpha=0.14, lw=0, zorder=1)
    ax_b.plot(xg, yg, color=C_EXCIT, lw=1.25, zorder=3)
    ax_b.scatter(xb, yb, s=19, color=C_EXCIT, alpha=0.80, edgecolors="white", linewidths=0.4, zorder=2)

    ax_b.set_xlim(*xlim_b)
    ax_b.set_ylim(*ylim_b)
    ax_b.set_xticks([-2, -1, 0, 1, 2])
    ax_b.set_yticks([-2, -1, 0, 1, 2, 3])
    ax_b.set_xlabel("ZNF335 rank residual (z-score)", labelpad=3.0, color=C_TEXT)
    ax_b.set_ylabel("ANKLE2 rank residual (z-score)", labelpad=3.0, color=C_TEXT)
    ax_b.set_title("Discovery · SEA-AD MTG L5 IT (n = 83)", loc="left", pad=5.0, fontsize=6.6, fontweight="bold", color=C_TEXT)

    ax_b.text(xlim_b[0] + 0.12, 3.18, f"r = {fmt_num(meta['sea_r'])} [95% CI {fmt_num(meta['sea_ci'][0])}, {fmt_num(meta['sea_ci'][1])}]", fontsize=5.6, color=C_TEXT, ha="left", va="top")
    ax_b.text(xlim_b[0] + 0.12, 2.74, f"{fmt_p(meta['sea_p'], 'P')}, {fmt_p(meta['sea_bh47'], 'BH47')}", fontsize=5.6, color=C_TEXT, ha="left", va="top")

    # -----------------------------------------------------------------------
    # Panel c: SEA-AD 10,000 Feature-Matched Reference (Charcoal target line!)
    # -----------------------------------------------------------------------
    bg_r = df_c["r"].to_numpy(float)
    kde_bg = gaussian_kde(bg_r, bw_method="scott")
    xr = np.linspace(-0.75, 0.90, 340)
    yr = kde_bg(xr)
    ymax_c = float(yr.max())

    ax_c.fill_between(xr, 0.0, yr, color=C_NULL, alpha=0.25, lw=0, zorder=1)
    p95 = meta["ref_p95_r"]
    mask_tail = xr >= p95
    ax_c.fill_between(xr[mask_tail], 0.0, yr[mask_tail], color=C_EXCIT, alpha=0.24, lw=0, zorder=2)
    ax_c.plot(xr, yr, color=C_SUB, lw=1.0, zorder=3)

    med_r = meta["ref_median_r"]
    targ_r = meta["ref_target_r"]
    ax_c.plot([med_r, med_r], [0.0, float(kde_bg(med_r)[0])], color=C_SUB, lw=0.75, ls=":", zorder=4)
    ax_c.plot([p95, p95], [0.0, ymax_c * 0.72], color=C_EXCIT, lw=0.75, ls="--", alpha=0.7, zorder=4)
    ax_c.plot([targ_r, targ_r], [0.0, ymax_c * 1.12], color=C_TEXT, lw=1.55, zorder=5)
    ax_c.scatter([targ_r], [float(kde_bg(targ_r)[0])], s=22, color=C_TEXT, edgecolors="white", linewidths=0.5, zorder=6)

    ax_c.set_xlim(-0.72, 0.96)
    ax_c.set_ylim(0.0, ymax_c * 1.40)
    ax_c.set_xticks([-0.5, -0.25, 0.0, 0.25, 0.5, 0.75])
    ax_c.set_xticklabels(["−0.50", "−0.25", "0", "0.25", "0.50", "0.75"])
    ax_c.set_xlabel("7-supertype-adjusted partial Spearman r", labelpad=3.0, color=C_TEXT)
    ax_c.set_ylabel("Density (10,000 matched pairs)", labelpad=3.0, color=C_TEXT)
    ax_c.set_title("Feature-matched reference · SEA-AD", loc="left", pad=5.0, fontsize=6.6, fontweight="bold", color=C_TEXT)

    ax_c.text(
        -0.68,
        ymax_c * 1.32,
        f"Matched pairs median r = {fmt_num(med_r)}\n95th percentile r = {fmt_num(p95)}",
        fontsize=5.5,
        color=C_SUB,
        ha="left",
        va="top",
        linespacing=1.32,
    )
    ax_c.text(
        targ_r + 0.06,
        ymax_c * 1.25,
        f"ZNF335–ANKLE2\nr = {fmt_num(targ_r)}\n({meta['ref_pct']:.1f}th pct)",
        fontsize=5.6,
        fontweight="bold",
        color=C_TEXT,
        ha="left",
        va="top",
        linespacing=1.25,
    )

    # -----------------------------------------------------------------------
    # Panel d: PsychAD MSSM DLPFC IN (n = 596) — Expanded xlim [-3.15, 3.15]
    # -----------------------------------------------------------------------
    xlim_d, ylim_d = (-3.15, 3.15), (-2.45, 3.60)
    assert np.all((df_d["ZNF335_z_residual"] > xlim_d[0]) & (df_d["ZNF335_z_residual"] < xlim_d[1])), "Panel d x clipped!"
    assert np.all((df_d["ANKLE2_z_residual"] > ylim_d[0]) & (df_d["ANKLE2_z_residual"] < ylim_d[1])), "Panel d y clipped!"

    ax_d.plot([xlim_d[0], xlim_d[1]], [0.0, 0.0], color="#E1E4E8", lw=0.55, ls="--", zorder=0)
    ax_d.plot([0.0, 0.0], [ylim_d[0], 2.30], color="#E1E4E8", lw=0.55, ls="--", zorder=0)

    df_d_ctrl = df_d.loc[df_d["group"] == "Control"]
    df_d_ad = df_d.loc[df_d["group"] == "AD"]

    xgrid = np.linspace(xlim_d[0], xlim_d[1], 220)
    ygrid = np.linspace(ylim_d[0], ylim_d[1], 220)

    for sub_df, col, mk, z_pt, z_ln in [
        (df_d_ctrl, C_CTRL, "^", 2, 4),
        (df_d_ad, C_AD, "o", 3, 5),
    ]:
        xs = sub_df["ZNF335_z_residual"].to_numpy()
        ys = sub_df["ANKLE2_z_residual"].to_numpy()
        ax_d.scatter(xs, ys, s=9.0, marker=mk, color=col, alpha=0.42, edgecolors="white", linewidths=0.2, zorder=z_pt)
        xg, yg, ylo, yhi = ols_fit_ci(xs, ys)
        ax_d.fill_between(xg, ylo, yhi, color=col, alpha=0.14, lw=0, zorder=z_ln - 1)
        ax_d.plot(xg, yg, color=col, lw=1.2, zorder=z_ln)

        kx = gaussian_kde(xs)(xgrid)
        ax_d_top.fill_between(xgrid, 0.0, kx, color=col, alpha=0.18, lw=0)
        ax_d_top.plot(xgrid, kx, color=col, lw=0.95)

        ky = gaussian_kde(ys)(ygrid)
        ax_d_right.fill_betweenx(ygrid, 0.0, ky, color=col, alpha=0.18, lw=0)
        ax_d_right.plot(ky, ygrid, color=col, lw=0.95)

    ax_d.set_xlim(*xlim_d)
    ax_d.set_ylim(*ylim_d)
    ax_d.set_xticks([-3, -2, -1, 0, 1, 2, 3])
    ax_d.set_yticks([-2, -1, 0, 1, 2, 3])
    ax_d.set_xlabel("ZNF335 within-group z-residual", labelpad=3.0, color=C_TEXT)
    ax_d.set_ylabel("ANKLE2 within-group z-residual", labelpad=3.0, color=C_TEXT)

    for m_ax in (ax_d_top, ax_d_right):
        m_ax.tick_params(bottom=False, left=False, labelbottom=False, labelleft=False)
        for sp in ("top", "right", "left", "bottom"):
            m_ax.spines[sp].set_visible(False)
    ax_d_top.set_title("PsychAD DLPFC IN (n = 596; margins: z-residuals)", loc="left", pad=4.0, fontsize=6.4, fontweight="bold", color=C_TEXT)

    ax_d.plot(xlim_d[0] + 0.18, 3.35, marker="o", ms=3.5, color=C_AD, zorder=6)
    ax_d.text(xlim_d[0] + 0.38, 3.35, f"AD (n = 332): r = {fmt_num(meta['pa_ad_r'])}, {fmt_p(meta['pa_ad_p'], 'P')}", fontsize=5.5, color=C_AD, va="center", ha="left", zorder=6)
    ax_d.plot(xlim_d[0] + 0.18, 2.86, marker="^", ms=3.5, color=C_CTRL, zorder=6)
    ax_d.text(xlim_d[0] + 0.38, 2.86, f"Ctrl (n = 264): r = {fmt_num(meta['pa_ctrl_r'])}, {fmt_p(meta['pa_ctrl_p'], 'P')}", fontsize=5.5, color=C_CTRL, va="center", ha="left", zorder=6)

    # -----------------------------------------------------------------------
    # Panel e: ALL 4 Cohorts (5 rows, incl. HVS!) — Unified delta_adj_minus_base
    # -----------------------------------------------------------------------
    y_pos = np.array([4.0, 3.0, 2.0, 1.0, 0.0])
    ax_e.plot([0.0, 0.0], [-0.42, 4.58], color=C_ZERO, lw=0.75, ls="--", zorder=0)

    for idx in range(len(df_e)):
        if idx % 2 == 0:
            ax_e.axhspan(y_pos[idx] - 0.34, y_pos[idx] + 0.56, facecolor="#F7F9FB", zorder=0)

    for idx, row in df_e.iterrows():
        yc = y_pos[idx]
        c = row["color"]
        mk = row["marker"]

        ax_e.text(0.025, yc + 0.25, row["label"], fontsize=5.4, fontweight="bold", color=C_TEXT, ha="left", va="bottom", zorder=4)
        ax_e.plot([row["adj_ci_low"], row["adj_ci_high"]], [yc - 0.08, yc - 0.08], color=c, lw=0.95, alpha=0.55, solid_capstyle="round", zorder=1)
        ax_e.plot([row["r_adj"], row["r_base"]], [yc - 0.08, yc - 0.08], color=c, lw=2.5, alpha=0.90, solid_capstyle="butt", zorder=2)
        ax_e.plot(row["r_base"], yc - 0.08, marker=mk, ms=4.8, mfc=c, mec="white", mew=0.45, zorder=4)
        ax_e.plot(row["r_adj"], yc - 0.08, marker=mk, ms=4.6, mfc="white", mec=c, mew=1.1, zorder=5)

        d_val = row["delta_adj_minus_base"]
        ax_e.text(0.79, yc - 0.08, f"{fmt_num(d_val, 3)}", fontsize=5.4, color=C_TEXT, ha="left", va="center")

    ax_e.set_yticks([])
    ax_e.spines["left"].set_visible(False)
    ax_e.set_xlim(-0.04, 1.03)
    ax_e.set_ylim(-0.44, 5.15)
    ax_e.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax_e.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8"])
    ax_e.set_xlabel("Partial Spearman r (whisker: adj. 95% CI)", labelpad=3.0, color=C_TEXT)
    ax_e.set_title("Measured subtype-proportion adjustment", loc="left", pad=5.0, fontsize=6.6, fontweight="bold", color=C_TEXT)

    ax_e.plot(0.03, 4.92, marker="o", ms=3.7, mfc=C_TEXT, mec=C_TEXT)
    ax_e.text(0.075, 4.92, "Baseline", fontsize=5.4, color=C_TEXT, va="center", ha="left")
    ax_e.plot(0.28, 4.92, marker="o", ms=3.7, mfc="white", mec=C_TEXT, mew=1.0)
    ax_e.text(0.325, 4.92, "Subtype-adj.", fontsize=5.4, color=C_TEXT, va="center", ha="left")
    ax_e.text(0.79, 4.92, "r_adj−r_base", fontsize=5.3, fontweight="bold", color=C_SUB, va="center", ha="left")

    add_panel_letter(fig, ax_a, "a", dx_pt=-28.0, dy_pt=4.0)
    add_panel_letter(fig, ax_b, "b", dx_pt=-28.0, dy_pt=8.0)
    add_panel_letter(fig, ax_c, "c", dx_pt=-28.0, dy_pt=8.0)
    add_panel_letter(fig, ax_d_top, "d", dx_pt=-28.0, dy_pt=8.0)
    add_panel_letter(fig, ax_e, "e", dx_pt=-28.0, dy_pt=8.0)

    base = OUT_DIR / "Fig1_v3_evidence_chain"
    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_a, ax_b, ax_c, ax_d, ax_e],
        panel_ids=["a", "b", "c", "d", "e"],
        row_groups=[["b", "c"]],
        column_groups=[["c", "e"]],
        exclude_axes=[ax_d_top, ax_d_right],
        exemptions=[
            {"panels": ["a"], "checks": ["column", "panel-width"], "reason": "Hero forest spans both columns."},
            {"panels": ["d"], "checks": ["row", "column", "panel-width"], "reason": "Marginal-density scatter composite."},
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
    print("SUCCESS: Exported Main Figure 1 v3 and passed alignment gate.")


if __name__ == "__main__":
    build_figure()
