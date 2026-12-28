"""
Supplementary Figure S8 (Nature Neuroscience / Cell Infographic Layout, 183 mm x 154 mm):
Conserved human ZNF335 binding at the ANKLE2 promoter, adult human PFC IN chromatin
accessibility, SEA-AD MTG continuous pathology (CPS), and local mechanism-program specificity.

Unified visual style with SuppFig S6 v2 and SuppFig S7:
  a (Top full-width hero): Conserved ANKLE2 promoter locus track (hg38 chr12:132,760.5–132,763.5 kb)
    combining GSE83116 Jurkat WT vs R1092W/Ctrl ChIP peaks, ENCODE HEK293 rep 2 peaks,
    syntenic E14.5 mouse dual-Ab TSS marker, and Xiong et al. (Cell 2023) adult human PFC
    IN-subtype ATAC peaks + right-hand QC & control tile strip + K562 CRISPRi QC note.
  b (Bottom-left): SEA-AD MTG continuous pathology score (CPS, n = 83) across 4 frozen
    models (Primary QP, OLS, QP + 9-subclass mix, OLS + 9-subclass mix), showing non-support
    of primary QP and collapse to zero after subclass composition adjustment.
  c (Bottom-right): Local mechanism programs & E14.5 8-target specificity across SEA-AD MTG
    (n = 83) and GSE183068 PFC (n = 44), plotting empirical matched-set percentile vs axis
    slope β with 95th-percentile specificity gate.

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

SKILL_SCRIPTS = Path(
    r"C:\Users\Administrator\.gemini\config\plugins\nature-skills\skills\nature-figure\scripts"
)
if str(SKILL_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SKILL_SCRIPTS))

from audit_panel_alignment import require_matplotlib_panel_alignment  # noqa: E402

RESULTS_ROOT = Path(r"D:\Documents\LTY\ZNF335新\results")
P2_DIR = RESULTS_ROOT / "drylab_light_recon_v1_20261215"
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

# Unified Nature Neuroscience / Cell palette
C_AD = "#B83B3A"      # Muted Crimson: Jurkat WT ChIP / MTG highlight
C_ZNF = "#2E6B9E"     # Slate Blue: ZNF335 / HEK293 / PFC
C_ANK = "#1B7F79"     # Deep Teal: ANKLE2 / Adult IN ATAC / Dual-gate pass
C_VIO = "#6B4C9A"     # Muted Violet: E14.5 syntenic / secondary
C_AMB = "#B86B27"     # Muted Amber: threshold / QC warning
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


def load_data():
    m2 = pd.read_csv(P2_DIR / "module2_human_chip_ankle2.csv")
    m4 = pd.read_csv(P2_DIR / "module4_adult_in_atac_promoter.csv")
    m5 = pd.read_csv(P2_DIR / "module5_seaad_cps_results.csv")
    m6 = pd.read_csv(P2_DIR / "module6_programs.csv")
    return m2, m4, m5, m6


def draw_panel_a(ax_track, ax_qc, m2, m4):
    """Left: hg38 ANKLE2 promoter genomic browser track; Right: Adult PFC ATAC QC & overlap tiles."""
    # Coordinate transform: kb relative to ANKLE2 hg38 TSS (132,761,832, negative strand)
    tss = 132761832.0
    x_min, x_max = -1.35, 1.72  # kb around TSS

    # Subtle full-width promoter background (avoids text-fill-edge warnings on internal text)
    ax_track.set_facecolor("#FCFBF8")
    wt_rows = m2[m2["sample"] == "WT"].reset_index(drop=True)
    wt1_s = (float(wt_rows.loc[0, "hg38start0"]) - tss) / 1000.0
    wt1_e = (float(wt_rows.loc[0, "hg38end0"]) - tss) / 1000.0
    ax_track.axvspan(wt1_s, wt1_e, facecolor="#F5D7D7", alpha=0.50, zorder=1)
    ax_track.axvline(0.0, color=C_TEXT, lw=0.75, ls=":", zorder=2)

    # Track y positions (top to bottom)
    # 7: ANKLE2 TSS & gene
    # 6: Jurkat WT ChIP (GSE83116)
    # 5: Jurkat R1092W / Ctrl
    # 4: HEK293 rep2 ChIP (ENCODE)
    # 3: E14.5 mouse dual-Ab (syntenic)
    # 2: Inh.L6.SST.NPY ATAC
    # 1: Inh.PVALB.HTR4 ATAC
    # 0: Inh.VIP.TSHZ2 ATAC
    y_gene = 7.05
    y_wt = 5.95
    y_mut = 5.10
    y_hek = 4.25
    y_e14 = 3.40
    y_sst = 2.15
    y_pv = 1.25
    y_vip = 0.35

    # Horizontal track baselines
    for yy in [y_wt, y_mut, y_hek, y_e14, y_sst, y_pv, y_vip]:
        ax_track.axhline(yy - 0.16, color="#E1E6EC", lw=0.6, zorder=1)

    # Divider between ChIP tracks and Adult PFC IN ATAC tracks
    ax_track.axhline(2.78, color="#B8C2CC", lw=0.8, ls="--", zorder=2)
    ax_track.text(x_min + 0.04, 2.86, "ChIP-seq tracks",
                  fontsize=5.0, fontweight="bold", color=C_SUB, va="bottom", ha="left")
    ax_track.text(x_min + 0.04, 2.66, "Adult PFC IN ATAC",
                  fontsize=5.0, fontweight="bold", color=C_ANK, va="top", ha="left")

    # Track 7: ANKLE2 negative-strand TSS arrow & exon1 schematic
    ax_track.plot([-1.25, 0.0], [y_gene, y_gene], color=C_TEXT, lw=1.2, zorder=3)
    ax_track.add_patch(mpatches.Rectangle((-0.38, y_gene - 0.14), 0.38, 0.28,
                                          facecolor=C_TEXT, edgecolor="none", zorder=4))
    ax_track.annotate(
        "", xy=(-0.55, y_gene + 0.26), xytext=(0.0, y_gene + 0.26),
        arrowprops=dict(arrowstyle="-|>", color=C_TEXT, lw=0.9, mutation_scale=7),
        zorder=4,
    )
    ax_track.plot([0.0, 0.0], [y_gene, y_gene + 0.26], color=C_TEXT, lw=0.9, zorder=4)
    ax_track.text(wt1_e + 0.14, y_gene + 0.06, "ANKLE2 TSS (− strand)",
                  fontsize=5.0, fontweight="bold", color=C_TEXT, va="center", ha="left")

    # Helper to draw smooth peak mound
    def draw_peak(ax, s_kb, e_kb, y0, height, col, alpha=0.88, edge=None):
        xs_p = np.linspace(s_kb, e_kb, 60)
        ys_p = y0 - 0.16 + height * np.sin(np.pi * (xs_p - s_kb) / max(e_kb - s_kb, 1e-4)) ** 1.3
        ax.fill_between(xs_p, y0 - 0.16, ys_p, facecolor=col, alpha=alpha,
                        edgecolor=edge or col, linewidth=0.7, zorder=4)

    # Track 6: Jurkat WT ChIP (2 peaks)
    for i, r in wt_rows.iterrows():
        s_kb = (float(r["hg38start0"]) - tss) / 1000.0
        e_kb = (float(r["hg38end0"]) - tss) / 1000.0
        h = 0.56 if i == 0 else 0.32
        draw_peak(ax_track, s_kb, e_kb, y_wt, h, C_AD, alpha=0.88)
    ax_track.text(wt1_e + 0.08, y_wt + 0.08,
                  "WT_1 (q=2.2e−20, #95/634)", fontsize=5.0, fontweight="bold",
                  color=C_AD, va="center", ha="left")

    # Track 5: Jurkat R1092W (bloto) & Ctrl -> flat zero
    ax_track.text(wt1_e + 0.08, y_mut + 0.02, "0 peaks (R1092W & Ctrl)",
                  fontsize=5.0, style="italic", color=C_SUB, va="center", ha="left")

    # Track 4: ENCODE HEK293 rep 2 (4 peaks)
    hek = m2[m2["sample"] == "HEK293_rep2"]
    for _, r in hek.iterrows():
        s_kb = (float(r["hg38start0"]) - tss) / 1000.0
        e_kb = (float(r["hg38end0"]) - tss) / 1000.0
        draw_peak(ax_track, s_kb, e_kb, y_hek, 0.44, C_ZNF, alpha=0.72)

    # Track 3: Mouse E14.5 dual-Ab syntenic TSS anchor
    draw_peak(ax_track, -0.187, 0.184, y_e14, 0.44, C_VIO, alpha=0.78)
    ax_track.text(wt1_e + 0.08, y_e14 + 0.04, "mm9 Ankle2 TSS (797A+798A)",
                  fontsize=5.0, color=C_VIO, va="center", ha="left")

    # Tracks 2, 1, 0: Adult PFC IN ATAC peaks
    atac_specs = [
        ("Inh.L6.SST.NPY", y_sst, 190),
        ("Inh.PVALB.HTR4", y_pv, 162),
        ("Inh.VIP.TSHZ2", y_vip, 153),
    ]
    for st, yy, ov_bp in atac_specs:
        row = m4[(m4["subtype"] == st) & (m4["region"] == "ANKLE2")].iloc[0]
        s_str, e_str = str(row["hits1"]).split("-")
        s_kb = (float(s_str) - tss) / 1000.0
        e_kb = (float(e_str) - tss) / 1000.0
        draw_peak(ax_track, s_kb, e_kb, yy, 0.50, C_ANK, alpha=0.82)
        ax_track.text(e_kb + 0.08, yy + 0.05, f"∩ WT_1: {ov_bp} bp",
                      fontsize=5.0, fontweight="bold", color=C_ANK, va="center", ha="left")

    ax_track.set_xlim(x_min, x_max)
    ax_track.set_ylim(-0.05, 7.65)
    ax_track.set_yticks([y_vip, y_pv, y_sst, y_e14, y_hek, y_mut, y_wt, y_gene])
    ax_track.set_yticklabels([
        "VIP.TSHZ2 ATAC",
        "PVALB.HTR4 ATAC",
        "L6.SST.NPY ATAC",
        "Mouse E14.5 ChIP",
        "HEK293 rep2 ChIP",
        "Jurkat R1092W/Ctrl",
        "Jurkat WT ChIP",
        "ANKLE2 locus",
    ], fontsize=5.3)
    ax_track.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    ax_track.set_xticklabels(["−1.0", "−0.5", "TSS (0)", "+0.5", "+1.0"])
    ax_track.set_xlabel("Distance from ANKLE2 hg38 TSS (kb)", fontsize=5.6)
    ax_track.set_title("Conserved ZNF335 binding & adult human PFC IN chromatin openness at ANKLE2 promoter",
                       fontsize=6.2, fontweight="bold", pad=5)

    # Right-hand QC tile matrix (ax_qc)
    ax_qc.set_xlim(-0.2, 4.4)
    ax_qc.set_ylim(-0.7, 4.9)
    ax_qc.axis("off")
    ax_qc.set_title("Adult PFC ATAC QC & controls", fontsize=6.1, fontweight="bold", pad=5)

    cols = ["GAD1", "GAD2", "+20kb\nNeg", "WT_1\npeak"]
    col_keys = ["GAD1", "GAD2", "negative", "WT_1"]
    subtypes = ["Inh.L6.SST.NPY", "Inh.PVALB.HTR4", "Inh.VIP.TSHZ2", "Inh.LAMP5.RELN"]
    st_labels = ["L6.SST.NPY", "PVALB.HTR4", "VIP.TSHZ2", "LAMP5.RELN*"]

    for ci, cname in enumerate(cols):
        ax_qc.text(ci + 0.5, 4.25, cname, ha="center", va="bottom",
                   fontsize=5.1, fontweight="bold", color=C_TEXT)

    for ri, (st, slabel) in enumerate(zip(subtypes, st_labels)):
        yy = 3.55 - ri * 0.85
        qc_ok = st != "Inh.LAMP5.RELN"
        ax_qc.text(-0.15, yy, slabel, ha="right", va="center",
                   fontsize=5.2, fontweight="bold" if qc_ok else "normal",
                   color=C_TEXT if qc_ok else "#8B949E")
        for ci, ckey in enumerate(col_keys):
            val = int(m4[(m4["subtype"] == st) & (m4["region"] == ckey)]["n"].iloc[0])
            if not qc_ok:
                fc, tc = "#EEF1F4", "#8B949E"
            elif ckey == "negative":
                fc, tc = "#EEF4F8", C_SUB
            elif ckey in ("GAD1", "GAD2"):
                fc, tc = (C_ZNF, "white") if val > 0 else ("#EEF1F4", C_SUB)
            else:
                fc, tc = (C_ANK, "white") if val > 0 else ("#EEF1F4", C_SUB)
            tile = mpatches.FancyBboxPatch(
                (ci + 0.08, yy - 0.28), 0.84, 0.56,
                boxstyle="round,pad=0.01,rounding_size=0.08",
                facecolor=fc, edgecolor="white", linewidth=0.8,
            )
            ax_qc.add_patch(tile)
            ax_qc.text(ci + 0.5, yy, str(val), ha="center", va="center",
                       fontsize=5.4, fontweight="bold" if val > 0 else "normal", color=tc)

    # Compact status callout box below QC tiles (replaces GPT's plain-text Panel A)
    note_box = mpatches.FancyBboxPatch(
        (-0.20, -0.58), 4.60, 1.05,
        boxstyle="round,pad=0.05,rounding_size=0.10",
        facecolor=C_WARM, edgecolor="#D8B37C", linewidth=0.75,
    )
    ax_qc.add_patch(note_box)
    ax_qc.text(
        -0.02, 0.26,
        "*LAMP5.RELN failed GAD1/2 QC.",
        fontsize=5.0, color=C_SUB, va="center", ha="left",
    )
    ax_qc.text(
        -0.02, -0.06,
        "K562 CRISPRi (ENCSR650GNB): QC fail",
        fontsize=5.0, fontweight="bold", color=C_AMB, va="center", ha="left",
    )
    ax_qc.text(
        -0.02, -0.36,
        "(ZNF335 TPM +0.039; non-diagnostic).",
        fontsize=5.0, color=C_SUB, va="center", ha="left",
    )


def draw_panel_b(ax, m5):
    models = [
        ("QP", "Primary QP\n(no mix)"),
        ("OLS", "OLS\n(no mix)"),
        ("QP_comp", "QP + 9-sub.\nmix"),
        ("OLS_comp", "OLS + 9-sub.\nmix"),
    ]
    y_pos = np.arange(len(models))[::-1]

    # Highlight primary model band
    ax.axhspan(2.55, 3.50, facecolor=C_WARM, alpha=0.90, zorder=0)
    ax.axhspan(-0.50, 1.50, facecolor=C_COOL, alpha=0.80, zorder=0)
    ax.axvline(0.0, color="#8B949E", lw=0.75, ls=":", zorder=1)

    dy = 0.16
    for idx, (mkey, _) in enumerate(models):
        yc = y_pos[idx]
        for gene, offset, col, mk in [
            ("ZNF335", +dy, C_ZNF, "o"),
            ("ANKLE2", -dy, C_ANK, "D"),
        ]:
            row = m5[(m5["model"] == mkey) & (m5["outcome"] == gene)].iloc[0]
            b, lo, hi = float(row["beta"]), float(row["low"]), float(row["high"])
            holm = float(row["holm"])
            sig = holm < 0.05
            ax.plot([lo, hi], [yc + offset, yc + offset], color=col, lw=1.25, zorder=2)
            ax.scatter(
                [b], [yc + offset],
                s=26 if mk == "o" else 22,
                marker=mk,
                facecolor=col if sig else "white",
                edgecolor=col,
                linewidth=1.1,
                zorder=3,
            )
            ax.text(0.41, yc + offset, f"{holm:.3f}", ha="left", va="center",
                    fontsize=5.1, fontweight="bold" if sig else "normal",
                    color=col if sig else C_SUB)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl in models], fontsize=5.3)
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.set_xlim(-0.63, 0.56)
    ax.set_xticks([-0.6, -0.3, 0.0, 0.3])
    ax.set_xticklabels(["−0.6", "−0.3", "0", "+0.3"])
    ax.set_ylim(-0.55, 3.92)
    ax.set_xlabel("Slope per CPS unit (SEA-AD MTG n = 83, 95% HC3 CI)", fontsize=5.5)
    ax.set_title("SEA-AD MTG continuous pathology (CPS)", fontsize=6.2, fontweight="bold", pad=12)
    ax.text(0.5, 1.01, "Primary QP non-support; collapses after 9-subclass mix",
            transform=ax.transAxes, fontsize=5.0, color=C_AMB, fontweight="bold",
            va="bottom", ha="center")
    ax.text(0.41, 3.62, "Holm2", fontsize=5.1, fontweight="bold", color=C_SUB, va="bottom", ha="left")

    h_znf = mlines.Line2D([], [], color=C_ZNF, marker="o", ms=4.0, lw=1.1, label="ZNF335")
    h_ank = mlines.Line2D([], [], color=C_ANK, marker="D", ms=3.7, lw=1.1, label="ANKLE2")
    ax.legend(handles=[h_znf, h_ank], loc="lower left", bbox_to_anchor=(0.01, 0.30),
              fontsize=5.0, handletextpad=0.35, borderpad=0.15)


def draw_panel_c(ax, m6):
    """Lollipop / bubble-and-interval chart of AxisScore (and E14.5 ZNF335) specificity in MTG vs PFC."""
    specs = [
        ("Nuclear_Pore_Transport", "AxisScore", "Nuclear pore\ntransport"),
        ("GABAergic_Synapse", "AxisScore", "GABAergic\nsynapse"),
        ("Nuclear_Envelope_BAF", "AxisScore", "Nuclear env.\n/ BAF"),
        ("E14_5", "ZNF335", "E14.5 8 targets\n(ZNF335)"),
    ]
    y_pos = np.arange(len(specs))[::-1]

    # 95th percentile gate zone (95..102), dedicated clean right column (106..158) for values
    ax.axvspan(95.0, 102.0, facecolor="#E8F5F3", alpha=0.85, zorder=0)
    ax.axvline(95.0, color=C_ANK, lw=0.9, ls="--", zorder=1)
    ax.text(93.5, 3.62, "95%", fontsize=5.0, fontweight="bold",
            color=C_ANK, ha="right", va="bottom")
    ax.text(106.0, 3.62, "Pct (β)", fontsize=5.0, fontweight="bold",
            color=C_SUB, ha="left", va="bottom")

    dy = 0.17
    for idx, (prog, pred, _) in enumerate(specs):
        yc = y_pos[idx]
        for coh, offset, col, mk in [
            ("MTG", +dy, C_AD, "o"),
            ("PFC", -dy, C_ZNF, "s"),
        ]:
            row = m6[(m6["cohort"] == coh) & (m6["outcome"] == prog) & (m6["model"] == pred)].iloc[0]
            pct = float(row["percentile"])
            beta = float(row["beta"])
            holm = float(row["holm"])
            passed = bool(row["support"])
            ax.plot([0.0, pct], [yc + offset, yc + offset],
                    color=C_ANK if passed else col, lw=1.35, alpha=0.85 if passed else 0.55, zorder=2)
            ax.scatter(
                [pct], [yc + offset],
                s=32 if passed else 22,
                marker=mk,
                facecolor=C_ANK if passed else ("white" if holm >= 0.05 else col),
                edgecolor=C_TEXT if passed else col,
                linewidth=1.1 if passed else 0.95,
                zorder=3,
            )
            star = "*" if passed else ""
            ax.text(
                106.0, yc + offset,
                f"{pct:.1f}% ({fmt_signed(beta, 2)}){star}",
                ha="left", va="center",
                fontsize=5.0,
                fontweight="bold" if passed else "normal",
                color=C_ANK if passed else C_TEXT,
                zorder=4,
            )

    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, _, lbl in specs], fontsize=5.3)
    ax.set_xlim(0, 158.0)
    ax.set_xticks([0, 25, 50, 75, 95])
    ax.set_xticklabels(["0%", "25%", "50%", "75%", "95%"])
    ax.set_ylim(-0.55, 3.92)
    ax.set_xlabel("Empirical percentile vs 1,000 matched sets", fontsize=5.5)
    ax.set_title("Local mechanism programs (MTG vs PFC)", fontsize=6.2, fontweight="bold", pad=15)

    h_mtg = mlines.Line2D([], [], color=C_AD, marker="o", ms=3.8, lw=1.1, label="MTG (n=83)")
    h_pfc = mlines.Line2D([], [], color=C_ZNF, marker="s", ms=3.6, lw=1.1, label="PFC (n=44)")
    h_pass = mlines.Line2D([], [], color=C_ANK, marker="o", ms=4.0, lw=0,
                           markeredgecolor=C_TEXT, label="Teal*: pass")
    ax.legend(handles=[h_mtg, h_pfc, h_pass], loc="lower center",
              bbox_to_anchor=(0.48, 1.00), ncol=3, fontsize=5.0,
              handletextpad=0.3, columnspacing=0.8, borderpad=0.1)


def main():
    m2, m4, m5, m6 = load_data()

    fig = plt.figure(figsize=(183 / 25.4, 152 / 25.4), dpi=300)
    gs_top = gridspec.GridSpec(
        1, 2, figure=fig,
        width_ratios=[1.62, 1.0],
        left=0.145, right=0.975, top=0.94, bottom=0.51,
        wspace=0.33,
    )
    gs_bot = gridspec.GridSpec(
        1, 2, figure=fig,
        width_ratios=[1.0, 1.15],
        left=0.105, right=0.975, top=0.405, bottom=0.110,
        wspace=0.28,
    )

    ax_track = fig.add_subplot(gs_top[0, 0])
    ax_qc = fig.add_subplot(gs_top[0, 1])
    ax_b = fig.add_subplot(gs_bot[0, 0])
    ax_c = fig.add_subplot(gs_bot[0, 1])

    draw_panel_a(ax_track, ax_qc, m2, m4)
    draw_panel_b(ax_b, m5)
    draw_panel_c(ax_c, m6)

    add_panel_letter(fig, ax_track, "a", dx_pt=-64.0, dy_pt=6.0)
    add_panel_letter(fig, ax_b, "b", dx_pt=-42.0, dy_pt=8.0)
    add_panel_letter(fig, ax_c, "c", dx_pt=-42.0, dy_pt=8.0)

    fig.text(
        0.025, 0.010,
        "Panel a lifts GSE83116 Jurkat hg19 peaks to hg38 (WT_1 chr12:132,761,722–132,762,087) and overlays ENCODE HEK293 (ENCFF046OPM), mouse E14.5 synteny,\n"
        "and Xiong 2023 adult PFC IN ATAC peaks. No mechanism program passes both Holm < 0.05 and ≥95th percentile across both MTG and PFC.",
        fontsize=5.0, color=C_SUB, ha="left", va="bottom", linespacing=1.3,
    )

    stem = OUT_DIR / "SuppFig_S8_human_chip_atac_and_programs"
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_track, ax_b, ax_c],
        panel_ids=["a", "b", "c"],
        row_groups=[["b", "c"]],
        exclude_axes=[ax_qc],
        exemptions=[
            {
                "panels": ["a"],
                "checks": ["row", "column", "panel-width"],
                "reason": "Top hero locus browser sits alongside QC tile strip.",
            },
            {
                "panels": ["b", "c"],
                "checks": ["panel-width"],
                "reason": "Panel c requires slightly wider horizontal axis for 0-100% percentile labels.",
            },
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
