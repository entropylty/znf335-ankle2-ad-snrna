"""
Supplementary Figure — Archived Human ChIP-seq Promoter Candidate & Public Mouse Prior
(Nature Neuroscience double-column, 183 mm x 154 mm).

Strictly grounded in local archived ChIP-seq annotation tables
(data/source/user_chip_annotation/Peak_Annotation.xlsx & Peak_Promoter_Annotation.xlsx)
and verified public mouse E14.5 dual-antibody ChIP-seq (AU0b_macs3_v2_20261124).
Does NOT fabricate IP/Input signal waveforms.

Panels:
  a : Genomic feature breakdown of all 365,046 annotated peaks (3-IP_vs_3-input)
  b : Promoter fold-enrichment rank curve across all 41,717 promoter peaks
      highlighting ANKLE2 (FE = 75.48, rank #725, 98.3rd pct) and ZNF335 (FE = 530.12)
  c : Promoter peak-to-TSS distance distribution (-2 to +2 kb) marking ANKLE2 (-204 bp)
      and ZNF335 (+571 bp)
  d : Coordinate-only locus schematic of human ANKLE2 candidate promoter interval (hg19)
      and public mouse E14.5 dual-antibody Ankle2 consensus peak (mm9, GSE36385),
      with explicit provenance & non-causal boundary note.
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

PROJECT_ROOT = Path(r"D:\Documents\LTY\ZNF335新")
OUT_DIR = PROJECT_ROOT / "results/ZNF335_ANKLE2_publication_figures_v1_20261201"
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

# Unified palette with Main Fig 1 v3 & Main Fig 2 v2
C_PROM = "#1B4F72"    # Deep Navy: Promoter highlight
C_ZNF = "#343A40"     # Dark Graphite: ZNF335 (matches Fig 2 v2)
C_ANK = "#C87D20"     # Warm Ochre: ANKLE2 (matches Fig 2 v2)
C_MOUSE = "#0E7C7B"   # Deep Teal: Mouse E14.5 dual-antibody prior
C_NEUT = "#B8C1CC"    # Soft Neutral Gray: Other genomic classes / background
C_TEXT = "#1F2328"
C_SUB = "#57606A"
C_ZERO = "#8C959F"


def fmt_num(val: float, digits: int = 1) -> str:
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
    # --- Panel a: Exact genomic class counts verified from Peak_Annotation.xlsx (365,046 peaks) ---
    df_a = pd.DataFrame(
        [
            {"classification": "Intron", "peaks": 167548},
            {"classification": "Intergenic", "peaks": 94705},
            {"classification": "Upstream", "peaks": 54910},
            {"classification": "Promoter", "peaks": 41717},
            {"classification": "Exon", "peaks": 6166},
        ]
    )
    df_a["pct"] = 100.0 * df_a["peaks"] / df_a["peaks"].sum()

    # --- Panel b & c: Full 41,717 promoter peaks from Peak_Promoter_Annotation.xlsx ---
    prom = pd.read_excel(
        PROJECT_ROOT / "data/source/user_chip_annotation/Peak_Promoter_Annotation.xlsx",
        sheet_name="3-IP_vs_3-input",
        skiprows=17,
    )
    prom["Fold_enrichment"] = pd.to_numeric(prom["Fold_enrichment"], errors="coerce")
    prom["TagCounts_in_peak"] = pd.to_numeric(prom["TagCounts_in_peak"], errors="coerce")
    prom["Peak_to_TSS"] = pd.to_numeric(prom["Peak_to_TSS"], errors="coerce")
    prom = prom.dropna(subset=["Fold_enrichment", "Peak_to_TSS"]).copy()
    assert len(prom) == 41717

    prom = prom.sort_values("Fold_enrichment", ascending=False).reset_index(drop=True)
    prom["row_rank"] = np.arange(1, len(prom) + 1)
    prom["comp_rank"] = prom["Fold_enrichment"].rank(method="min", ascending=False).astype(int)
    prom["emp_percentile"] = 100.0 * prom["Fold_enrichment"].rank(method="max", pct=True)

    ank_row = prom.loc[prom["Symbol"].astype(str).str.upper() == "ANKLE2"].iloc[0]
    znf_row = prom.loc[prom["Symbol"].astype(str).str.upper() == "ZNF335"].iloc[0]
    ank_fe_val = float(ank_row["Fold_enrichment"])
    ank_ties = prom.loc[prom["Fold_enrichment"] == ank_fe_val]
    ank_tie_lo = int(ank_ties["row_rank"].min())
    ank_tie_hi = int(ank_ties["row_rank"].max())
    ank_tie_n = int(len(ank_ties))

    # --- Panel d: Public mouse E14.5 dual-antibody consensus + mm9 RefSeq TSS/strand ---
    cons = pd.read_csv(
        PROJECT_ROOT / "results/AU0b_macs3_v2_20261124/macs3_consensus.tsv", sep="\t"
    )
    m_ank = cons.loc[cons["id"] == "MACS3_DUAL_000019"].iloc[0]
    m_znf = cons.loc[cons["id"] == "MACS3_DUAL_000010"].iloc[0]

    mm9_prom = pd.read_csv(
        PROJECT_ROOT / "results/AU0b_mouse_chip_v1_20261124/promoters_refseq_mm9.tsv", sep="\t"
    )
    m_ank_tx = mm9_prom.loc[mm9_prom["gene"] == "Ankle2"].copy()
    assert len(m_ank_tx) >= 1 and set(m_ank_tx["strand"]) == {"+"}
    m_ank_tss = int(m_ank_tx["tss"].iloc[0])
    m_ank_strand = str(m_ank_tx["strand"].iloc[0])
    m_ank_refseq = "/".join(m_ank_tx["transcript"].astype(str).tolist())

    # Save clean Source Data CSVs
    df_a.to_csv(OUT_DIR / "SourceData_SuppFig_ChIP_a_genomic_classes.csv", index=False)
    prom[["row_rank", "comp_rank", "emp_percentile", "Symbol", "Refseq_name", "Chr:Start-End", "Fold_enrichment", "TagCounts_in_peak", "Peak_to_TSS"]].to_csv(
        OUT_DIR / "SourceData_SuppFig_ChIP_bc_promoter_peaks.csv", index=False
    )
    df_d = pd.DataFrame(
        [
            {
                "species": "Human (archived table)",
                "assembly": "hg19-compatible",
                "coord_system": "1-based inclusive (archived XLSX)",
                "gene": "ANKLE2",
                "transcript": str(ank_row["Refseq_name"]),
                "consensus_id": "3-IP_vs_3-input",
                "locus": str(ank_row["Chr:Start-End"]),
                "length_bp": int(ank_row["Length"]),
                "tss": int(ank_row["TSS"]),
                "strand": str(ank_row["Strand"]),
                "peak_to_tss_bp": int(ank_row["Peak_to_TSS"]),
                "fold_enrichment": float(ank_row["Fold_enrichment"]),
                "tags": int(ank_row["TagCounts_in_peak"]),
                "provenance_status": "Archived XLSX candidate only; no raw BAM/bigWig or sample/antibody manifest",
            },
            {
                "species": "Mouse E14.5 (GSE36385)",
                "assembly": "mm9",
                "coord_system": "0-based half-open BED",
                "gene": "Ankle2",
                "transcript": m_ank_refseq,
                "consensus_id": "MACS3_DUAL_000019",
                "locus": f"{m_ank['chrom']}:{int(m_ank['left'])}-{int(m_ank['right'])}",
                "length_bp": int(m_ank["right"]) - int(m_ank["left"]),
                "tss": m_ank_tss,
                "strand": m_ank_strand,
                "peak_to_tss_bp": int(0.5 * (int(m_ank["left"]) + int(m_ank["right"])) - m_ank_tss),
                "fold_enrichment": np.nan,
                "tags": np.nan,
                "provenance_status": "Dual-antibody (797A+798A) MACS3 v2 consensus; Rest had 0 calls in 797A/798A/consensus",
            },
        ]
    )
    df_d.to_csv(OUT_DIR / "SourceData_SuppFig_ChIP_d_locus_summary.csv", index=False)

    meta = {
        "ank_tie_lo": ank_tie_lo,
        "ank_tie_hi": ank_tie_hi,
        "ank_tie_n": ank_tie_n,
        "m_ank_tss": m_ank_tss,
        "m_ank_strand": m_ank_strand,
        "m_ank_refseq": m_ank_refseq,
    }
    return df_a, prom, ank_row, znf_row, m_ank, m_znf, meta


def build_figure():
    df_a, prom, ank_row, znf_row, m_ank, m_znf, meta = load_all_data()

    # Nature Neuroscience double-column: 183 mm x 154 mm
    fig = plt.figure(figsize=(183.0 / 25.4, 154.0 / 25.4), dpi=300)

    gs = gridspec.GridSpec(
        2,
        2,
        figure=fig,
        height_ratios=[1.0, 1.05],
        width_ratios=[1.0, 1.12],
        left=0.095,
        right=0.985,
        top=0.945,
        bottom=0.072,
        hspace=0.38,
        wspace=0.28,
    )

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # -----------------------------------------------------------------------
    # Panel a: Genomic Classification Breakdown (365,046 peaks)
    # -----------------------------------------------------------------------
    y_pos = np.arange(len(df_a))[::-1]
    colors_a = [C_PROM if c == "Promoter" else C_NEUT for c in df_a["classification"]]
    ax_a.barh(y_pos, df_a["pct"], height=0.60, color=colors_a, edgecolor="none", zorder=2)

    for idx, row in df_a.iterrows():
        yc = y_pos[idx]
        is_prom = row["classification"] == "Promoter"
        ax_a.text(
            row["pct"] + 1.1,
            yc,
            f"{row['pct']:.1f}% ({int(row['peaks']):,})",
            fontsize=5.6,
            fontweight="bold" if is_prom else "normal",
            color=C_PROM if is_prom else C_SUB,
            va="center",
            ha="left",
        )

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(df_a["classification"].tolist(), fontsize=6.0, color=C_TEXT)
    ax_a.set_xlim(0, 68)
    ax_a.set_xticks([0, 10, 20, 30, 40, 50])
    ax_a.set_xlabel("Share of annotated peaks (%)", labelpad=3.0, color=C_TEXT)
    ax_a.set_title("Archived table · Genomic classes (n = 365,046)", loc="left", pad=5.0, fontsize=6.5, fontweight="bold", color=C_TEXT)

    # -----------------------------------------------------------------------
    # Panel b: Promoter Fold-Enrichment Rank Curve (all 41,717 peaks)
    # -----------------------------------------------------------------------
    ranks = prom["row_rank"].to_numpy(float)
    fes = prom["Fold_enrichment"].to_numpy(float)
    assert float(fes.min()) > 3.0, f"Tail FE clipped: min={fes.min()}"
    med_fe = float(np.median(fes))
    p95_fe = float(np.percentile(fes, 95))

    # Plot full 41,717-point rank curve (0 points dropped or clipped!)
    ax_b.plot(ranks, fes, color=C_PROM, lw=1.25, rasterized=True, zorder=2)
    ax_b.fill_between(ranks, 3.0, fes, color=C_PROM, alpha=0.09, lw=0, rasterized=True, zorder=1)

    ax_b.axhline(med_fe, color=C_ZERO, lw=0.65, ls=":", zorder=1)
    ax_b.axhline(p95_fe, color=C_ZERO, lw=0.65, ls="--", zorder=1)
    ax_b.text(40500, med_fe * 0.88, f"Median = {med_fe:.1f}×", fontsize=5.3, color=C_SUB, ha="right", va="top")
    ax_b.text(40500, p95_fe * 1.08, f"95th pct = {p95_fe:.1f}×", fontsize=5.3, color=C_SUB, ha="right", va="bottom")

    # Highlight ZNF335 & ANKLE2 (tie-aware rank label!)
    ank_rk, ank_fe, ank_pct = float(ank_row["comp_rank"]), float(ank_row["Fold_enrichment"]), float(ank_row["emp_percentile"])
    znf_rk, znf_fe = float(znf_row["comp_rank"]), float(znf_row["Fold_enrichment"])

    ax_b.scatter([znf_rk], [znf_fe], s=26, marker="o", color=C_ZNF, edgecolors="white", linewidths=0.5, zorder=5)
    ax_b.scatter([ank_rk], [ank_fe], s=28, marker="D", color=C_ANK, edgecolors="white", linewidths=0.5, zorder=6)

    ax_b.annotate(
        f"ZNF335 (#{int(znf_rk)}, {znf_fe:.1f}×)",
        xy=(znf_rk, znf_fe),
        xytext=(6800, 460),
        fontsize=5.5,
        fontweight="bold",
        color=C_ZNF,
        ha="left",
        va="center",
        arrowprops=dict(arrowstyle="-", color=C_ZNF, lw=0.6, shrinkA=2, shrinkB=4),
        zorder=6,
    )
    ax_b.annotate(
        f"ANKLE2 (tied #{meta['ank_tie_lo']}–{meta['ank_tie_hi']}, {ank_fe:.1f}×, {ank_pct:.1f}th pct)",
        xy=(ank_rk, ank_fe),
        xytext=(6800, 155),
        fontsize=5.4,
        fontweight="bold",
        color=C_ANK,
        ha="left",
        va="center",
        arrowprops=dict(arrowstyle="-", color=C_ANK, lw=0.65, shrinkA=2, shrinkB=4),
        zorder=6,
    )

    ax_b.set_yscale("log")
    ax_b.set_xlim(-1200, 42500)
    ax_b.set_ylim(3.0, 1800.0)
    ax_b.set_xticks([1, 10000, 20000, 30000, 40000])
    ax_b.set_xticklabels(["1", "10k", "20k", "30k", "40k"])
    ax_b.set_yticks([3, 10, 50, 100, 500, 1000])
    ax_b.set_yticklabels(["3", "10", "50", "100", "500", "1000"])
    ax_b.set_xlabel("Promoter peak rank (n = 41,717; sorted by FE)", labelpad=3.0, color=C_TEXT)
    ax_b.set_ylabel("Table Fold Enrichment (×)", labelpad=3.0, color=C_TEXT)
    ax_b.set_title("Promoter enrichment rank (3-IP_vs_3-input)", loc="left", pad=5.0, fontsize=6.5, fontweight="bold", color=C_TEXT)

    # -----------------------------------------------------------------------
    # Panel c: Peak-to-TSS Distance Distribution (-2 to +2 kb)
    # -----------------------------------------------------------------------
    tss_vals = prom["Peak_to_TSS"].to_numpy(float)
    xg_tss = np.linspace(-2050, 2050, 300)
    kde_tss = gaussian_kde(tss_vals, bw_method="scott")(xg_tss) * 1000.0  # per kb
    ymax_c = float(kde_tss.max())

    ax_c.fill_between(xg_tss, 0.0, kde_tss, color=C_NEUT, alpha=0.35, lw=0, zorder=1)
    ax_c.plot(xg_tss, kde_tss, color=C_SUB, lw=1.0, zorder=2)
    ax_c.plot([0.0, 0.0], [0.0, ymax_c * 1.06], color=C_ZERO, lw=0.75, ls="--", zorder=1)

    ank_tss = float(ank_row["Peak_to_TSS"])
    znf_tss = float(znf_row["Peak_to_TSS"])
    y_ank = float(gaussian_kde(tss_vals, bw_method="scott")(ank_tss)[0]) * 1000.0
    y_znf = float(gaussian_kde(tss_vals, bw_method="scott")(znf_tss)[0]) * 1000.0

    ax_c.plot([ank_tss, ank_tss], [0.0, ymax_c * 1.16], color=C_ANK, lw=1.25, zorder=4)
    ax_c.scatter([ank_tss], [y_ank], s=24, marker="D", color=C_ANK, edgecolors="white", linewidths=0.5, zorder=5)
    ax_c.plot([znf_tss, znf_tss], [0.0, ymax_c * 0.92], color=C_ZNF, lw=1.1, ls=":", zorder=4)
    ax_c.scatter([znf_tss], [y_znf], s=22, marker="o", color=C_ZNF, edgecolors="white", linewidths=0.5, zorder=5)

    ax_c.text(ank_tss - 90, ymax_c * 1.24, f"ANKLE2\n({int(ank_tss)} bp)", fontsize=5.5, fontweight="bold", color=C_ANK, ha="right", va="top", linespacing=1.18)
    ax_c.text(znf_tss + 110, ymax_c * 1.18, f"ZNF335\n(+{int(znf_tss)} bp)", fontsize=5.4, fontweight="bold", color=C_ZNF, ha="left", va="top", linespacing=1.18)

    ax_c.set_xlim(-2050, 2050)
    ax_c.set_ylim(0.0, ymax_c * 1.38)
    ax_c.set_xticks([-2000, -1000, 0, 1000, 2000])
    ax_c.set_xticklabels(["−2 kb", "−1 kb", "TSS", "+1 kb", "+2 kb"])
    ax_c.set_xlabel("Peak center relative to TSS (bp)", labelpad=3.0, color=C_TEXT)
    ax_c.set_ylabel("Density (×10⁻³ bp⁻¹)", labelpad=3.0, color=C_TEXT)
    ax_c.set_title("Promoter peak proximity to TSS", loc="left", pad=5.0, fontsize=6.5, fontweight="bold", color=C_TEXT)

    # -----------------------------------------------------------------------
    # Panel d: Coordinate-Only Promoter Interval Schematic + Mouse E14.5 Prior
    # (NO fabricated signal tracks!)
    # -----------------------------------------------------------------------
    ax_d.set_xlim(-2.2, 2.2)
    ax_d.set_ylim(-0.48, 3.32)
    ax_d.set_yticks([])
    ax_d.spines["left"].set_visible(False)
    ax_d.set_xticks([-2.0, -1.0, 0.0, 1.0, 2.0])
    ax_d.set_xticklabels(["−2 kb", "−1 kb", "TSS (0)", "+1 kb", "+2 kb"])
    ax_d.set_xlabel("Relative genomic position around TSS (5′ → 3′ oriented)", labelpad=3.0, color=C_TEXT)
    ax_d.set_title("Candidate intervals only (no raw signal tracks)", loc="left", pad=5.0, fontsize=6.5, fontweight="bold", color=C_TEXT)

    # --- Track 1 (Human ANKLE2, NM_015114, minus strand, hg19-compatible) ---
    y_h = 2.48
    ax_d.plot([0.0, 0.0], [y_h - 0.16, y_h + 0.24], color=C_ZERO, lw=0.75, ls="--", zorder=0)
    ax_d.text(-2.15, y_h + 0.36, "Human archived · ANKLE2 (NM_015114, hg19-compatible, − strand)", fontsize=5.2, fontweight="bold", color=C_TEXT, ha="left", va="bottom")
    ax_d.plot([-2.1, 2.1], [y_h, y_h], color="#D0D7DE", lw=1.0, zorder=1)
    ax_d.annotate("", xy=(0.65, y_h + 0.14), xytext=(0.0, y_h + 0.14), arrowprops=dict(arrowstyle="->", color=C_TEXT, lw=0.85))
    ax_d.plot([0.0, 0.0], [y_h, y_h + 0.14], color=C_TEXT, lw=0.85)
    ax_d.add_patch(plt.Rectangle((-1.434, y_h - 0.14), 1.434 + 1.024, 0.28, facecolor=C_ANK, alpha=0.28, edgecolor=C_ANK, lw=1.0, zorder=2))
    ax_d.plot([-0.426, -0.426], [y_h - 0.14, y_h + 0.14], color=C_ANK, lw=1.5, zorder=3)
    ax_d.text(-2.15, y_h - 0.24, "Peak: 2,459 bp (FE = 75.5×, tags = 120, center −204 bp; tick = summit)", fontsize=5.05, color=C_SUB, ha="left", va="top")

    # --- Track 2 (Mouse E14.5 GSE36385 / AU0b MACS3 v2, + strand, computed from frozen mm9 TSS) ---
    m_rel_left = (int(m_ank["left"]) - meta["m_ank_tss"]) / 1000.0
    m_rel_width = (int(m_ank["right"]) - int(m_ank["left"])) / 1000.0
    y_m = 1.24
    ax_d.plot([0.0, 0.0], [y_m - 0.16, y_m + 0.20], color=C_ZERO, lw=0.75, ls="--", zorder=0)
    ax_d.text(-2.15, y_m + 0.32, f"Mouse E14.5 prior (GSE36385) · Ankle2 (mm9 chr5, {meta['m_ank_strand']} strand)", fontsize=5.2, fontweight="bold", color=C_MOUSE, ha="left", va="bottom")
    ax_d.plot([-2.1, 2.1], [y_m, y_m], color="#D0D7DE", lw=1.0, zorder=1)
    ax_d.annotate("", xy=(0.55, y_m + 0.14), xytext=(0.0, y_m + 0.14), arrowprops=dict(arrowstyle="->", color=C_MOUSE, lw=0.80))
    ax_d.plot([0.0, 0.0], [y_m, y_m + 0.14], color=C_MOUSE, lw=0.80)
    ax_d.add_patch(plt.Rectangle((m_rel_left, y_m - 0.13), m_rel_width, 0.26, facecolor=C_MOUSE, alpha=0.30, edgecolor=C_MOUSE, lw=1.0, zorder=2))
    ax_d.text(-2.15, y_m - 0.22, f"Dual-Ab (797A+798A): 371 bp [{int(m_ank['left']):,}–{int(m_ank['right']):,}), TSS {meta['m_ank_tss']:,}", fontsize=5.05, color=C_SUB, ha="left", va="top")

    # Provenance & scientific boundary box
    ax_d.add_patch(plt.Rectangle((-2.16, -0.40), 4.32, 1.02, facecolor="#F7F8FA", edgecolor="#D0D7DE", lw=0.65, zorder=1))
    ax_d.text(-2.06, 0.52, "Provenance & scope boundary:", fontsize=5.2, fontweight="bold", color=C_TEXT, ha="left", va="top")
    ax_d.text(-2.06, 0.24, "• Human table lacks raw BAM/bigWig & sample/antibody manifest.", fontsize=5.05, color=C_SUB, ha="left", va="top")
    ax_d.text(-2.06, -0.04, "• Mouse Rest had 0 calls (797A/798A); not AD/causal proof.", fontsize=5.05, color=C_SUB, ha="left", va="top")

    add_panel_letter(fig, ax_a, "a", dx_pt=-36.0, dy_pt=8.0)
    add_panel_letter(fig, ax_b, "b", dx_pt=-28.0, dy_pt=8.0)
    add_panel_letter(fig, ax_c, "c", dx_pt=-36.0, dy_pt=8.0)
    add_panel_letter(fig, ax_d, "d", dx_pt=-28.0, dy_pt=8.0)

    base = OUT_DIR / "SuppFig_ChIP_promoter_candidate"
    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_a, ax_b, ax_c, ax_d],
        panel_ids=["a", "b", "c", "d"],
        row_groups=[["a", "b"], ["c", "d"]],
        column_groups=[["a", "c"], ["b", "d"]],
        exemptions=[
            {"panels": ["a", "b", "c", "d"], "checks": ["panel-width"], "reason": "Right column intentionally wider (1.12 vs 1.0) for 41k rank curve and genomic locus schematic."},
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
    print("SUCCESS: Exported SuppFig_ChIP_promoter_candidate and passed alignment gate.")


if __name__ == "__main__":
    build_figure()
