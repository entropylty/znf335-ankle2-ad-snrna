"""ART Fig. 4 (Mapping X, 183 mm x 170 mm):
Expression differences across Alzheimer's disease, primary tauopathies, and other dementias
(PsychAD MSSM DLPFC n = 694; Rexach et al. Cell 2024 INS n = 36, BA4, V1).

Directly reuses the verified, nature-figure-audited drawing modules from frozen
build_suppfig_s6_v2_infographic.py with BMC uppercase panel letters (A, B, C) and
explicit INS n = 8-10/group (AD 10, PSP 10, PiD 8, Ctrl 8) and PSP Holm6 = 0.0614 / Holm2 = 0.0307
reconciliation. Never modifies frozen directories.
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

import build_suppfig_s6_v2_infographic as s6
from audit_panel_alignment import require_matplotlib_panel_alignment

OUT_DIR = Path(r"D:\Documents\LTY\ZNF335新\results\ART_submission_pack_v1_20261227\figures")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def main():
    pa_de, pa_ct, pa_co, pa_res, rx_de, rx_co, ins_cnt = s6.load_all()

    fig = plt.figure(figsize=(183.0 / 25.4, 170.0 / 25.4), dpi=600)
    outer = gridspec.GridSpec(
        2, 2,
        figure=fig,
        height_ratios=[1.08, 1.28],
        width_ratios=[1.02, 1.0],
        left=0.098, right=0.980, top=0.872, bottom=0.095,
        wspace=0.42, hspace=0.28,
    )

    ax_a = fig.add_subplot(outer[0, :])
    aux_a = s6.draw_panel_a(fig, ax_a, pa_de, pa_ct, pa_co, rx_de, rx_co)
    axes_b = s6.draw_panel_b(fig, outer[1, 0], pa_res)
    ax_c_top, ax_c_main, ax_c_right = s6.draw_panel_c(fig, outer[1, 1], ins_cnt, rx_co)

    # Uppercase BMC panel labels (A, B, C)
    s6.add_panel_letter(fig, ax_a, "A", dx_pt=-40.0, dy_pt=18.0)
    s6.add_panel_letter(fig, axes_b[0], "B", dx_pt=-40.0, dy_pt=14.0)
    s6.add_panel_letter(fig, ax_c_top, "C", dx_pt=-30.0, dy_pt=4.0)

    fig.text(
        0.020, 0.012,
        "* Primary Holm-adjusted P < 0.05 (AD vs Ctrl: Holm2; non-AD & AD−tauopathy ANKLE2: Holm6 = 0.0369; INS AD/PiD-bvFTD ANKLE2: Holm6 = 0.0442 / 0.00260).\n"
        "† INS PSP ANKLE2: Holm6 = 0.0614 (Holm2 = 0.0307); INS group sizes n = 8–10 (AD 10, PSP 10, PiD-bvFTD 8, Control 8). ‡ PsychAD FTD (n = 10) exploratory; V1 AD gated out.",
        fontsize=5.0, color=s6.C_SUB, ha="left", va="bottom", linespacing=1.35,
    )

    stem = OUT_DIR / "ART_Fig4"
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_a] + axes_b,
        panel_ids=["A", "B1", "B2", "B3", "B4", "B5", "B6"],
        row_groups=[["B1", "B2", "B3"], ["B4", "B5", "B6"]],
        column_groups=[["B1", "B4"], ["B2", "B5"], ["B3", "B6"]],
        exclude_axes=aux_a + [ax_c_top, ax_c_main, ax_c_right],
        exemptions=[{
            "panels": ["A"],
            "checks": ["row", "column", "panel-width"],
            "reason": "Full-width top hero cross-disorder bubble matrix spans both lower columns.",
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
