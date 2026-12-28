"""ART Fig. 5 A-B (Dry-Lab Ready Core, 183 mm x 84 mm):
Public chromatin correspondence at orthologous ANKLE2/Ankle2 promoters (A) and adult human
PFC inhibitory-neuron ATAC accessibility & QC controls (B).

Directly reuses verified draw_panel_a from build_suppfig_s8_human_chip_atac_programs.py,
split cleanly into BMC uppercase Panels A and B. Designed as a standalone dry-lab vector
hero ready for C-F wet-lab panel extension after V01-V04 / L01 verification.
"""
from __future__ import annotations

import sys
from pathlib import Path
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt

PUB_DIR = Path(r"D:\Documents\LTY\ZNF335新\results\ZNF335_ANKLE2_publication_figures_v1_20261201")
SKILL_SCRIPTS = Path(r"C:\Users\Administrator\.gemini\config\plugins\nature-skills\skills\nature-figure\scripts")
for p in (PUB_DIR, SKILL_SCRIPTS):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import build_suppfig_s8_human_chip_atac_programs as s8
from audit_panel_alignment import require_matplotlib_panel_alignment

OUT_DIR = Path(r"D:\Documents\LTY\ZNF335新\results\ART_submission_pack_v1_20261227\figures")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def main():
    m2, m4, _, _ = s8.load_data()

    fig = plt.figure(figsize=(183.0 / 25.4, 84.0 / 25.4), dpi=600)
    gs = gridspec.GridSpec(
        1, 2,
        figure=fig,
        width_ratios=[1.85, 1.0],
        left=0.145, right=0.985, top=0.865, bottom=0.175,
        wspace=0.25,
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])

    s8.draw_panel_a(ax_a, ax_b, m2, m4)
    ax_a.set_title("Conserved ZNF335 ChIP & adult PFC IN ATAC at ANKLE2 promoter",
                   fontsize=6.1, fontweight="bold", pad=5)

    s8.add_panel_letter(fig, ax_a, "A", dx_pt=-64.0, dy_pt=6.0)
    s8.add_panel_letter(fig, ax_b, "B", dx_pt=-22.0, dy_pt=6.0)

    fig.text(
        0.020, 0.018,
        "A, hg38 ANKLE2 promoter (TSS chr12:132,761,832, − strand): Jurkat WT (GSE83116; R1092W & Ctrl = 0 peaks), ENCODE HEK293, syntenic E14.5 mouse dual-Ab anchor,\n"
        "and Xiong et al. (2023) adult PFC IN ATAC overlap (153–190 bp). B, Positive (GAD1/GAD2) & +20 kb negative controls; LAMP5.RELN failed QC (uninterpretable, not closed).",
        fontsize=5.0, color=s8.C_SUB, ha="left", va="bottom", linespacing=1.32,
    )

    stem = OUT_DIR / "ART_Fig5_AB_drylab"
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_a, ax_b],
        panel_ids=["A", "B"],
        row_groups=[["A", "B"]],
        exemptions=[{
            "panels": ["A", "B"],
            "checks": ["panel-width"],
            "reason": "Intentional 1.85:1 width ratio pairing genomic browser track (A) with compact QC tile matrix (B).",
        }],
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
