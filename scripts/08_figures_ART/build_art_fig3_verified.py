"""ART Fig. 3 (Mapping X, 183 mm x 198 mm):
Cell-lineage interactions, inhibitory-neuron subclasses, and per-nucleus RNA-depth
diagnostics in PsychAD (596 donors, 2,486,206 nuclei) contrasted with Mathys 2023 (416 donors).

Directly reuses verified Panels A, B, C from build_suppfig_s7_psychad_lineage_subtype.py
(re-labeled BMC uppercase A, B, C) and adds Panel D: per-nucleus UMI depth AD-vs-Control
percentage shift across PsychAD 6 major lineages (IN -10.5%, EN -14.3%, Micro +4.9%,
Astro +3.8%, Oligo -1.7%, OPC +2.6%) alongside balanced Mathys 2023 PFC IN depth.
"""
from __future__ import annotations

import sys
from pathlib import Path
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

PUB_DIR = Path(r"D:\Documents\LTY\ZNF335新\results\ZNF335_ANKLE2_publication_figures_v1_20261201")
SKILL_SCRIPTS = Path(r"C:\Users\Administrator\.gemini\config\plugins\nature-skills\skills\nature-figure\scripts")
for p in (PUB_DIR, SKILL_SCRIPTS):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import build_suppfig_s7_psychad_lineage_subtype as s7
from audit_panel_alignment import require_matplotlib_panel_alignment

RESULTS_ROOT = Path(r"D:\Documents\LTY\ZNF335新\results")
OUT_DIR = RESULTS_ROOT / "ART_submission_pack_v1_20261227" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def compute_umi_depth_table() -> pd.DataFrame:
    pl = pd.read_csv(RESULTS_ROOT / "PsychAD_celltype_and_subtype_v1_20261215/data/psychad_596_donor_lineage_counts.csv")
    pl["umi_per_nuc"] = pl["library_raw_sum"] / pl["n_nuclei"]
    rows = []
    for lin, label in [
        ("IN", "PsychAD IN"),
        ("EN", "PsychAD EN"),
        ("Micro", "PsychAD Micro"),
        ("Astro", "PsychAD Astro"),
        ("Oligo", "PsychAD Oligo"),
        ("OPC", "PsychAD OPC"),
    ]:
        sub = pl[(pl["lineage"] == lin) & (pl["n_nuclei"] >= 20)]
        a = sub[sub["group"] == "AD"]["umi_per_nuc"]
        c = sub[sub["group"] != "AD"]["umi_per_nuc"]
        pct = 100.0 * (a.median() / c.median() - 1.0)
        _, p = mannwhitneyu(a, c, alternative="two-sided")
        rows.append({
            "stratum": label, "cohort": "PsychAD", "is_neuron": lin in ("IN", "EN"),
            "ad_med": float(a.median()), "ctrl_med": float(c.median()),
            "pct_diff": float(pct), "p_mw": float(p),
        })

    ma = pd.read_csv(RESULTS_ROOT / "Mathys2023_IN_replication_v1_20261215/donor_audit.csv")
    mc = pd.read_csv(RESULTS_ROOT / "Mathys2023_IN_replication_v1_20261215/data/mathys2023_in_donor_counts.csv")
    m = ma[ma["A"] == True].merge(mc, on="subject", suffixes=("", "_c"))
    m["umi_per_nuc"] = m["library_raw_sum"] / m["n_nuclei"]
    a = m[m["AD"] == 1]["umi_per_nuc"]
    c = m[m["AD"] == 0]["umi_per_nuc"]
    pct = 100.0 * (a.median() / c.median() - 1.0)
    _, p = mannwhitneyu(a, c, alternative="two-sided")
    rows.append({
        "stratum": "Mathys 2023 IN", "cohort": "Mathys2023", "is_neuron": True,
        "ad_med": float(a.median()), "ctrl_med": float(c.median()),
        "pct_diff": float(pct), "p_mw": float(p),
    })
    return pd.DataFrame(rows)


def draw_panel_d(ax, df: pd.DataFrame):
    x = np.arange(len(df))
    vals = df["pct_diff"].to_numpy(float)
    colors = []
    for _, r in df.iterrows():
        if r["cohort"] == "Mathys2023":
            colors.append("#6E7378")
        elif r["is_neuron"]:
            colors.append(s7.C_AD)
        else:
            colors.append(s7.C_ANK if r["pct_diff"] > 0 else "#7B8C9D")

    ax.axhline(0.0, color=s7.C_TEXT, lw=0.75, zorder=2)
    ax.axvline(5.5, color=s7.C_RULE, lw=0.8, ls="--", zorder=1)
    ax.axvspan(-0.48, 1.48, facecolor="#FDF3F3", alpha=0.85, zorder=0)

    bars = ax.bar(x, vals, width=0.56, color=colors, edgecolor="white", linewidth=0.6, zorder=3)
    for xi, r in enumerate(df.itertuples()):
        v = r.pct_diff
        p_txt = (
            f"P={r.p_mw:.1e}".replace("e-0", "×10⁻")
            if r.p_mw < 0.001
            else (f"P={r.p_mw:.3f}" if r.p_mw < 0.05 else f"P={r.p_mw:.2f}")
        )
        v_str = f"{v:+.1f}%".replace("-", "−")
        if v < 0:
            ax.text(xi, v - 0.7, f"{v_str}\n({p_txt})", ha="center", va="top",
                    fontsize=5.0, fontweight="bold" if r.p_mw < 0.01 else "normal",
                    color=s7.C_AD if (r.cohort == "PsychAD" and r.is_neuron) else s7.C_SUB)
        else:
            ax.text(xi, v + 0.6, f"{v_str}\n({p_txt})", ha="center", va="bottom",
                    fontsize=5.0, fontweight="bold" if r.p_mw < 0.05 else "normal",
                    color=s7.C_ANK if r.p_mw < 0.05 else s7.C_SUB)

    ax.set_xticks(x)
    ax.set_xticklabels(
        [f"{r.stratum}\n({r.ad_med/1000:.1f}k vs {r.ctrl_med/1000:.1f}k)" for r in df.itertuples()],
        fontsize=5.15,
    )
    ax.set_xlim(-0.55, len(df) - 0.45)
    ax.set_ylim(-21.0, 12.0)
    ax.set_yticks([-15, -10, -5, 0, 5, 10])
    ax.set_yticklabels(["−15%", "−10%", "−5%", "0%", "+5%", "+10%"])
    ax.set_ylabel("AD vs Control median\nUMI / nucleus (%)", fontsize=5.5)
    ax.set_title(
        "Per-nucleus RNA-depth asymmetry in PsychAD neurons versus balanced depth in Mathys 2023",
        fontsize=6.25, fontweight="bold", pad=6,
    )
    ax.text(0.48, 9.8, "PsychAD neuronal UMI deficit\n(IN −10.5%, EN −14.3%)",
            fontsize=5.1, fontweight="bold", color=s7.C_AD, ha="center", va="top")
    ax.text(6.0, 9.8, "Balanced\n(n = 416)", fontsize=5.1, color=s7.C_SUB, ha="center", va="top")


def main():
    lin_de, lin_int, lin_co, sub_de, sub_het, std_loso = s7.load_data()
    df_umi = compute_umi_depth_table()

    fig = plt.figure(figsize=(183.0 / 25.4, 200.0 / 25.4), dpi=600)
    gs = gridspec.GridSpec(
        3, 2,
        figure=fig,
        height_ratios=[1.12, 1.05, 0.72],
        width_ratios=[1.0, 1.0],
        left=0.095, right=0.975, top=0.905, bottom=0.088,
        hspace=0.35, wspace=0.28,
    )

    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])
    ax_d = fig.add_subplot(gs[2, :])

    aux_a = s7.draw_panel_a(fig, ax_a, lin_de, lin_co)
    s7.draw_panel_b(ax_b, lin_int)
    s7.draw_panel_c(ax_c, sub_de, std_loso)
    draw_panel_d(ax_d, df_umi)

    s7.add_panel_letter(fig, ax_a, "A", dx_pt=-36.0, dy_pt=6.0)
    s7.add_panel_letter(fig, ax_b, "B", dx_pt=-36.0, dy_pt=8.0)
    s7.add_panel_letter(fig, ax_c, "C", dx_pt=-36.0, dy_pt=8.0)
    s7.add_panel_letter(fig, ax_d, "D", dx_pt=-36.0, dy_pt=8.0)

    fig.text(
        0.025, 0.008,
        "* Holm-adjusted P < 0.05 (A: Holm12 across 6 lineages × 2 genes; B: Primary Holm4 / Secondary Holm6; C: Holm14).\n"
        "6 major lineages total 2,432,174 nuclei (2,431,841 in ≥20-nucleus donors; 2,486,206 across all 10 lineages). D: Mann–Whitney U test of donor library UMI/nucleus.",
        fontsize=5.0, color=s7.C_SUB, ha="left", va="bottom", linespacing=1.3,
    )

    stem = OUT_DIR / "ART_Fig3"
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig,
        axes=[ax_a, ax_b, ax_c, ax_d],
        panel_ids=["A", "B", "C", "D"],
        row_groups=[["B", "C"]],
        exclude_axes=aux_a,
        exemptions=[{
            "panels": ["A", "D"],
            "checks": ["row", "column", "panel-width"],
            "reason": "Full-width top matrix (A) and full-width bottom RNA-depth diagnostic (D) intentionally span both middle columns.",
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
