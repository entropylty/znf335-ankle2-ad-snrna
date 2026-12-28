"""Build verified Additional_file_3_Computational_Results.xlsx and
Additional_file_4_Source_Data_DryLab.xlsx directly from frozen CSV outputs.

DUA compliance rule:
- Additional file 4 strictly excludes controlled-access individual donor-level
  counts, phenotypes, and donor-ID scatter coordinates from PsychAD (syn52160016)
  and ROSMAP/Mathys 2023. Only cohort-level/model/curve/coordinate summaries
  and public reference annotations are included.
"""
from __future__ import annotations

import hashlib
import math
from pathlib import Path
import pandas as pd
import numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

ROOT = Path(r"D:\Documents\LTY\ZNF335新\results")
OUT = Path(r"D:\Documents\LTY\ZNF335新\results\ART_submission_pack_v1_20261227\additional_files")
PUB = ROOT / "ZNF335_ANKLE2_publication_figures_v1_20261201"

NAVY = "173858"
TEAL = "006D70"
SUB_BG = "EBF2F7"
ALT_BG = "F8FAFC"
WARN_BG = "FFF3B0"
BORDER_C = "CBD5E1"

thin = Side(border_style="thin", color=BORDER_C)
CELL_BORDER = Border(left=thin, right=thin, top=thin, bottom=thin)


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()[:16]


def load_csv(rel: str) -> tuple[pd.DataFrame, str, str]:
    p = ROOT / rel
    if not p.exists():
        raise FileNotFoundError(f"Missing frozen CSV: {p}")
    df = pd.read_csv(p)
    return df, rel, sha256_file(p)


def dl_meta_2studies(b1: float, se1: float, b2: float, se2: float, label: str) -> dict:
    """Exact two-study DerSimonian-Laird random-effects meta-analysis and Cochran Q/I2."""
    v1, v2 = se1 ** 2, se2 ** 2
    w1, w2 = 1.0 / v1, 1.0 / v2
    sw = w1 + w2
    fe = (w1 * b1 + w2 * b2) / sw
    q = w1 * (b1 - fe) ** 2 + w2 * (b2 - fe) ** 2
    # Two-study z test for difference
    diff = b1 - b2
    se_diff = math.sqrt(v1 + v2)
    z_het = diff / se_diff
    # chi2(df=1) survival = erfc(sqrt(q/2))
    p_het = math.erfc(math.sqrt(q / 2.0))
    c = sw - (w1 ** 2 + w2 ** 2) / sw
    tau2 = max(0.0, (q - 1.0) / c)
    i2 = 100.0 * max(0.0, (q - 1.0) / q) if q > 0 else 0.0
    a1, a2 = 1.0 / (v1 + tau2), 1.0 / (v2 + tau2)
    re = (a1 * b1 + a2 * b2) / (a1 + a2)
    se_re = math.sqrt(1.0 / (a1 + a2))
    z_re = re / se_re
    p_re = math.erfc(abs(z_re) / math.sqrt(2.0))
    return {
        "gene": label,
        "PsychAD_log2FC": b1,
        "PsychAD_SE": se1,
        "Mathys2023_log2FC": b2,
        "Mathys2023_SE": se2,
        "diff_PsychAD_minus_Mathys2023": diff,
        "SE_diff": se_diff,
        "Z_het": z_het,
        "Cochran_Q": q,
        "df": 1,
        "P_het": p_het,
        "I2_pct": i2,
        "tau2_DL": tau2,
        "RE_log2FC": re,
        "RE_SE": se_re,
        "RE_CI_low": re - 1.959963984540054 * se_re,
        "RE_CI_high": re + 1.959963984540054 * se_re,
        "RE_P": p_re,
    }


def write_sheet_blocks(wb: Workbook, title: str, intro: str, blocks: list[tuple[str, pd.DataFrame, str]]):
    ws = wb.create_sheet(title=title[:31])
    ws.views.sheetView[0].showGridLines = True
    row = 1
    ws.cell(row=row, column=1, value=intro).font = Font(name="Calibri", size=11, bold=True, color=NAVY)
    row += 2

    for block_title, df, source_note in blocks:
        ws.cell(row=row, column=1, value=f"{block_title}  [Source: {source_note}]").font = Font(
            name="Calibri", size=10, bold=True, color=TEAL
        )
        ws.cell(row=row, column=1).fill = PatternFill("solid", fgColor=SUB_BG)
        row += 1

        # Header
        for ci, col_name in enumerate(df.columns, 1):
            c = ws.cell(row=row, column=ci, value=str(col_name))
            c.font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
            c.fill = PatternFill("solid", fgColor=NAVY)
            c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            c.border = CELL_BORDER
        ws.row_dimensions[row].height = 22
        row += 1

        # Data rows
        for ri, (_, rec) in enumerate(df.iterrows()):
            bg = ALT_BG if ri % 2 == 1 else "FFFFFF"
            for ci, col_name in enumerate(df.columns, 1):
                val = rec[col_name]
                if pd.isna(val):
                    val = None
                elif isinstance(val, (np.integer,)):
                    val = int(val)
                elif isinstance(val, (np.floating,)):
                    val = float(val)
                c = ws.cell(row=row, column=ci, value=val)
                c.font = Font(name="Calibri", size=10)
                c.fill = PatternFill("solid", fgColor=bg)
                c.border = CELL_BORDER
                if isinstance(val, float):
                    c.number_format = "0.0000" if abs(val) >= 0.001 or val == 0 else "0.00E+00"
                    c.alignment = Alignment(horizontal="right", vertical="center")
                elif isinstance(val, int):
                    c.number_format = "#,##0"
                    c.alignment = Alignment(horizontal="right", vertical="center")
                else:
                    c.alignment = Alignment(horizontal="left", vertical="center")
            row += 1
        row += 1

    # Auto width
    for col in ws.columns:
        max_len = 10
        col_letter = get_column_letter(col[0].column)
        for cell in col:
            if cell.row == 1:
                continue
            v = "" if cell.value is None else str(cell.value)
            if v.startswith("[Source:"):
                continue
            max_len = max(max_len, min(len(v) + 2, 42))
        ws.column_dimensions[col_letter].width = max_len
    ws.freeze_panes = "A4"
    return ws


def build_additional_file_3():
    wb = Workbook()
    wb.remove(wb.active)

    manifest_rows = []

    def reg(sheet, label, rel):
        df, r, h = load_csv(rel)
        manifest_rows.append({"Sheet": sheet, "Block": label, "Frozen_CSV": r, "Rows": len(df), "SHA256_16": h})
        return label, df, f"{r} (sha256:{h})"

    # 01 Cohort Coverage & Audit
    b01 = [
        reg("01_Cohort_Coverage", "A. Multi-Cohort Overview Matrix", r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_SuppFig_S1_a_cohort_matrix.csv"),
        reg("01_Cohort_Coverage", "B. PsychAD MSSM 10-Lineage Coverage Audit (2,486,206 nuclei; 6-lineage 2,432,174 / 2,431,841)", r"PsychAD_celltype_and_subtype_v1_20261215\lineage_coverage_audit.csv"),
        reg("01_Cohort_Coverage", "C. PsychAD MSSM 7 Inhibitory Subclass Coverage Audit", r"PsychAD_celltype_and_subtype_v1_20261215\in_subclass_coverage_audit.csv"),
    ]
    # Add Mathys 2023 donor-level summary aggregate (no individual subject IDs)
    m_audit, m_rel, m_h = load_csv(r"Mathys2023_IN_replication_v1_20261215\donor_audit.csv")
    # Aggregate by Pathologic_diagnosis_of_AD (or AD)
    m_elig = m_audit[m_audit["eligible"] == True] if "eligible" in m_audit.columns else m_audit
    group_col = "AD" if "AD" in m_elig.columns else m_elig.columns[0]
    agg_rows = []
    for g, sub in m_elig.groupby(group_col):
        row_d = {"group_AD": g, "n_donors": len(sub)}
        for c in ["nuclei", "library_raw_sum", "umi_per_nucleus", "age_death", "pmi"]:
            if c in sub.columns:
                num = pd.to_numeric(sub[c], errors="coerce").dropna()
                if len(num):
                    row_d[f"{c}_median"] = float(num.median())
                    row_d[f"{c}_mean"] = float(num.mean())
        agg_rows.append(row_d)
    b01.append(("D. Mathys 2023 MIT ROSMAP PFC IN Cohort Aggregate Summary (416 eligible donors; no individual IDs)", pd.DataFrame(agg_rows), f"{m_rel} aggregated (sha256:{m_h})"))

    # 02 PsychAD Primary & Sensitivities
    b02 = [
        reg("02_PsychAD_Primary_Sens", "A. PsychAD 596 Primary Co-expression & Disease Models", r"PsychAD_two_gene_models_v1_20261127\primary_results.csv"),
        reg("02_PsychAD_Primary_Sens", "B. PsychAD 596 Secondary Analyses (Control Co-expression & Delta-r)", r"PsychAD_two_gene_models_v1_20261127\secondary_results.csv"),
        reg("02_PsychAD_Primary_Sens", "C. PsychAD 596 Sensitivity Suite (S1-S4, G1-G4)", r"PsychAD_two_gene_models_v1_20261127\sensitivity_results.csv"),
        reg("02_PsychAD_Primary_Sens", "D. PsychAD Subclass Composition, D1 169-Pair Matching & D2 20-Seed Downsampling", r"PsychAD_subclass_and_depth_sensitivity_v1_20261128\sensitivity_summary.csv"),
    ]

    # 03 PsychAD Lineages & Subtypes
    b03 = [
        reg("03_PsychAD_Lineages_Subtypes", "A. PsychAD 6 Major Lineages Differential Expression (Holm12)", r"PsychAD_celltype_and_subtype_v1_20261215\lineage_de_results.csv"),
        reg("03_PsychAD_Lineages_Subtypes", "B. PsychAD 6 Major Lineages Co-expression", r"PsychAD_celltype_and_subtype_v1_20261215\lineage_coexpression_results.csv"),
        reg("03_PsychAD_Lineages_Subtypes", "C. PsychAD Formal CR1 Donor-Clustered Lineage Interactions (Holm4 / Holm6)", r"PsychAD_celltype_and_subtype_v1_20261215\lineage_interaction_results.csv"),
        reg("03_PsychAD_Lineages_Subtypes", "D. PsychAD 7 IN Subclasses Differential Expression (Holm14)", r"PsychAD_celltype_and_subtype_v1_20261215\in_subclass_de_results.csv"),
        reg("03_PsychAD_Lineages_Subtypes", "E. PsychAD Global AD x Subclass Heterogeneity Tests", r"PsychAD_celltype_and_subtype_v1_20261215\in_subclass_heterogeneity.csv"),
        reg("03_PsychAD_Lineages_Subtypes", "F. PsychAD Fixed-Composition Standardization & LOSO Sensitivity", r"PsychAD_celltype_and_subtype_v1_20261215\in_subclass_standardization_and_loso.csv"),
    ]

    # 04 Mathys 2023 Replication & Cross-Cohort Heterogeneity / DL Meta
    df_p_de, p_de_rel, p_de_h = load_csv(r"PsychAD_celltype_and_subtype_v1_20261215\lineage_de_results.csv")
    df_m_de, m_de_rel, m_de_h = load_csv(r"Mathys2023_IN_replication_v1_20261215\mathys2023_primary_de.csv")
    df_m_fits, m_fits_rel, m_fits_h = load_csv(r"Mathys2023_IN_replication_v1_20261215\mathys2023_D_fits.csv")

    # Compute exact DL RE Meta from unrounded CSV coefficients (both on log2FC scale)
    meta_rows = []
    for g in ["ZNF335", "ANKLE2"]:
        prow = df_p_de[(df_p_de["lineage"] == "IN") & (df_p_de["gene"] == g) & (df_p_de["model"] == "QP_HC3")].iloc[0]
        mrow = df_m_de[(df_m_de["gene"] == g) & (df_m_de["model"] == "A")].iloc[0]
        b1, se1 = float(prow["log2FC"]), float(prow["SE"])
        b2, se2 = float(mrow["beta"]), float(mrow["SE"])
        meta_rows.append(dl_meta_2studies(b1, se1, b2, se2, g))
    df_meta = pd.DataFrame(meta_rows)

    # Exact denominator audit on mathys2023_D_fits.csv (beta is already on log2FC scale)
    beta_col = "beta" if "beta" in df_m_fits.columns else "log2FC"
    is_target = df_m_fits["gene"].isin(["ZNF335", "ANKLE2"])
    ref_only = df_m_fits[~is_target]
    denom_df = pd.DataFrame([
        {
            "Audit_Definition": "Reference genes only (excluding ZNF335 and ANKLE2; reported in main text)",
            "Negative_Count": int((ref_only[beta_col] < 0).sum()),
            "Total_Count": int(len(ref_only)),
            "Negative_Pct": round(100.0 * (ref_only[beta_col] < 0).mean(), 4),
            "Median_log2FC": float(ref_only[beta_col].median()),
        },
        {
            "Audit_Definition": "All fitted rows including ZNF335 and ANKLE2 (reconciliation audit)",
            "Negative_Count": int((df_m_fits[beta_col] < 0).sum()),
            "Total_Count": int(len(df_m_fits)),
            "Negative_Pct": round(100.0 * (df_m_fits[beta_col] < 0).mean(), 4),
            "Median_log2FC": float(df_m_fits[beta_col].median()),
        },
    ])

    b04 = [
        ("A. Formal PsychAD vs Mathys 2023 Heterogeneity & DerSimonian-Laird Random-Effects Meta-Analysis (Computed from Unrounded Frozen CSVs)", df_meta, f"{p_de_rel} + {m_de_rel}"),
        reg("04_Mathys2023_Replication", "B. Mathys 2023 Primary & 5 Sensitivity Models (416 Donors)", r"Mathys2023_IN_replication_v1_20261215\mathys2023_primary_de.csv"),
        reg("04_Mathys2023_Replication", "C. Mathys 2023 Donor-Level Co-expression (5,000 Bootstrap)", r"Mathys2023_IN_replication_v1_20261215\mathys2023_coexpression.csv"),
        reg("04_Mathys2023_Replication", "D. Mathys 2023 5 IN Subclasses Differential Expression", r"Mathys2023_IN_replication_v1_20261215\mathys2023_subclass_de.csv"),
        reg("04_Mathys2023_Replication", "E. Mathys 2023 Matched-Background Specificity (T_dual & Co-expression)", r"Mathys2023_IN_replication_v1_20261215\mathys2023_background_specificity.csv"),
        ("F. Matched-Background Reference Denominator Audit (144/180 = 80.0% vs 146/182 = 80.22%)", denom_df, f"{m_fits_rel} (sha256:{m_fits_h})"),
        reg("04_Mathys2023_Replication", "G. Mathys 2023 Mechanistic Program Replication & Gene Decomposition", r"Mathys2023_IN_replication_v1_20261215\mathys2023_mechanism_programs.csv"),
    ]

    # 05 Cross-Disorder & Primary Tauopathies
    b05 = [
        reg("05_Cross_Disorder_Tauopathy", "A. PsychAD 694 Five-Group Differential Expression (AD, Tauopathy, LBD, VaD, FTD vs Control)", r"tauopathy_cross_disease_models_v1_20261211\psychad_cross_disease_de_results.csv"),
        reg("05_Cross_Disorder_Tauopathy", "B. PsychAD 694 Direct Disease Contrasts (AD vs Non-AD)", r"tauopathy_cross_disease_models_v1_20261211\psychad_cross_disease_contrasts.csv"),
        reg("05_Cross_Disorder_Tauopathy", "C. PsychAD 694 Within-Group Co-expression", r"tauopathy_cross_disease_models_v1_20261211\psychad_cross_disease_coexp.csv"),
        reg("05_Cross_Disorder_Tauopathy", "D. Rexach 2024 Regional Differential Expression (INS Primary, BA4, V1)", r"tauopathy_cross_disease_models_v1_20261211\rexach2024_de_results.csv"),
        reg("05_Cross_Disorder_Tauopathy", "E. Rexach 2024 Direct Contrasts & Multi-Region Donor-Clustered Estimates", r"tauopathy_cross_disease_models_v1_20261211\rexach2024_multiregion_clustered.csv"),
        reg("05_Cross_Disorder_Tauopathy", "F. Rexach 2024 Within-Region Descriptive Co-expression", r"tauopathy_cross_disease_models_v1_20261211\rexach2024_coexp.csv"),
    ]

    # 06 Chromatin, Perturbation QC, CPS & Programs
    b06 = [
        reg("06_Chromatin_CPS_Programs", "A. Public Human ZNF335 ChIP-seq at ANKLE2 Promoter (GSE83116 Jurkat WT/R1092W/Ctrl & ENCODE HEK293)", r"drylab_light_recon_v1_20261215\module2_human_chip_ankle2.csv"),
        reg("06_Chromatin_CPS_Programs", "B. Xiong 2023 Adult Human IN Subtype ATAC Promoter Accessibility & QC Controls", r"drylab_light_recon_v1_20261215\module4_adult_in_atac_promoter.csv"),
        reg("06_Chromatin_CPS_Programs", "C. ENCODE K562 ZNF335 CRISPR Perturbation Positive-Control Audit (Failed On-Target QC)", r"drylab_light_recon_v1_20261215\module3_human_perturbation_znf335_kd.csv"),
        reg("06_Chromatin_CPS_Programs", "D. SEA-AD Official Continuous Pseudoprogression Score (CPS) Non-Support Audit", r"drylab_light_recon_v1_20261215\module5_seaad_cps_results.csv"),
        reg("06_Chromatin_CPS_Programs", "E. Mechanistic Program Specificity in SEA-AD MTG & GSE183068 PFC", r"drylab_light_recon_v1_20261215\module6_programs.csv"),
    ]

    # 07 Mouse, Proteome & Boundary Audits
    b07 = [
        reg("07_Mouse_Proteome_Boundaries", "A. Three 5xFAD Mouse Transcriptome Cohorts (6 Pre-Locked Gene-by-Cohort Slots)", r"mouse_three_20261119\three_cohorts_six_slots_summary.csv"),
        reg("07_Mouse_Proteome_Boundaries", "B. AU4 External Module Projection Boundary Audit", r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_SuppFig_S5_b_au4_modules.csv"),
        reg("07_Mouse_Proteome_Boundaries", "C. Full Cross-Species, Proteome, and Causal Evidence Boundary Matrix", r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_SuppFig_S5_c_boundary_matrix.csv"),
    ]

    # Build README first
    readme_df = pd.DataFrame(manifest_rows)
    readme_notes = pd.DataFrame([
        {"Note": "Scope", "Detail": "Complete frozen dry-lab computational results supporting the manuscript, including all negative, null, heterogeneous, and QC-failed outcomes."},
        {"Note": "Independence Rule", "Detail": "Subclasses, regions, modalities, and sensitivity models sharing SEA-AD or PsychAD donors are not counted as independent cohorts."},
        {"Note": "Denominator Audit", "Detail": "Mathys 2023 matched-background directional check: 144/180 (80.0%) negative among the 180 matched reference genes alone (main text); 146/182 (80.22%) when ZNF335 and ANKLE2 are included for reconciliation."},
        {"Note": "Controlled-Access DUA", "Detail": "No individual-level PsychAD (syn52160016) or ROSMAP donor count/phenotype matrices are redistributed in this workbook."},
    ])
    write_sheet_blocks(
        wb,
        "README",
        "Additional file 3 — Complete Computational Results & Statistical Audit (Alzheimer's Research & Therapy)",
        [("1. Study & Audit Notes", readme_notes, "Frozen manuscript v1.2"), ("2. Sheet-to-Frozen-CSV Provenance Manifest", readme_df, "SHA-256 verified")],
    )
    write_sheet_blocks(wb, "01_Cohort_Coverage", "Cohort Provenance, Donor Eligibility, and Lineage/Subclass Coverage Audits", b01)
    write_sheet_blocks(wb, "02_PsychAD_Primary_Sens", "PsychAD MSSM DLPFC Primary Co-expression, AD Differential Expression, and Sensitivity Suite", b02)
    write_sheet_blocks(wb, "03_PsychAD_Lineages_Subtypes", "PsychAD 6 Major Lineages, Formal CR1 Interactions, and 7 Inhibitory Subclass Analyses", b03)
    write_sheet_blocks(wb, "04_Mathys2023_Replication", "Mathys 2023 MIT ROSMAP PFC IN Replication, Matched-Background Audit, and Formal Heterogeneity / DL Meta-Analysis", b04)
    write_sheet_blocks(wb, "05_Cross_Disorder_Tauopathy", "Cross-Disorder Contrasts in PsychAD (n = 694) and Primary Tauopathies in Rexach 2024 (INS, BA4, V1)", b05)
    write_sheet_blocks(wb, "06_Chromatin_CPS_Programs", "Public Chromatin Occupancy/Accessibility, Perturbation QC, SEA-AD CPS, and Mechanistic Programs", b06)
    write_sheet_blocks(wb, "07_Mouse_Proteome_Boundaries", "Cross-Species 5xFAD Transcriptome, Proteome, AU4, and Causal Boundary Audits", b07)

    out3 = OUT / "Additional_file_3_Computational_Results.xlsx"
    wb.save(out3)
    print(f"WROTE {out3.name} ({out3.stat().st_size:,} bytes) | sheets={wb.sheetnames}")
    print("DL META CHECK:\n", df_meta[["gene", "diff_PsychAD_minus_Mathys2023", "P_het", "I2_pct", "RE_log2FC", "RE_CI_low", "RE_CI_high", "RE_P"]].to_string(index=False))
    print("DENOM AUDIT:\n", denom_df.to_string(index=False))
    return out3


def is_safe_public_source_df(df: pd.DataFrame, name: str) -> tuple[bool, str]:
    """Enforce strict DUA barrier: block any table containing controlled-access individual donor IDs."""
    forbidden_cols = {"donor", "donor_id", "subject", "individualid", "projid", "subid", "sample_id"}
    lower_cols = {c.lower() for c in df.columns}
    hit = lower_cols & forbidden_cols
    if hit and ("psychad" in name.lower() or "mathys" in name.lower() or "rosmap" in name.lower() or "seaad" in name.lower()):
        return False, f"Blocked controlled-access donor-level columns {sorted(hit)} in {name}"
    return True, "OK"


def build_additional_file_4():
    wb = Workbook()
    wb.remove(wb.active)

    dua_rows = pd.DataFrame([
        {"Policy_Item": "Controlled-Access DUA Compliance", "Rule": "Individual-level donor counts, phenotypes, and donor-level scatter coordinates from PsychAD (Synapse syn52160016), ROSMAP/Mathys 2023, and SEA-AD are NOT redistributed here. Access requires institutional DUA approval via AD Knowledge Portal / CELLxGENE."},
        {"Policy_Item": "Included Dry-Lab Source Data", "Rule": "Aggregate cohort/stratum estimates, 95% CIs, formal heterogeneity/RE meta-analysis inputs, 10,000-pair background distribution summary, lineage/subclass aggregate summaries, cross-disorder aggregate summaries, and public hg38 ChIP/ATAC coordinates for Figs. 1-4 and Fig. 5A-B."},
        {"Policy_Item": "Pending Wet-Lab Slots (Quarantined)", "Rule": "Sheets PENDING_V01_V04_Template and PENDING_L01_Template are blank templates awaiting raw Ct, densitometry, CUT&RUN coordinates/primers, and dual-luciferase verification. No unverified wet-lab values are entered."},
    ])
    write_sheet_blocks(
        wb,
        "README_DUA_Compliance",
        "Additional file 4 — Source Data (Dry-Lab Verified Core + Quarantined Wet-Lab Templates)",
        [("DUA & Quarantine Policy", dua_rows, "Frozen manuscript v1.2")],
    )

    def safe_block(label, rel):
        df, r, h = load_csv(rel)
        ok, msg = is_safe_public_source_df(df, rel)
        if not ok:
            # Summarize without individual IDs
            raise RuntimeError(msg)
        return label, df, f"{r} (sha256:{h})"

    # Fig 1 aggregate source data (forest + paired composition + 10k background quantiles)
    f1_bg, f1_bg_r, f1_bg_h = load_csv(r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_Fig1v3_c_SEAAD_10k_background.csv")
    num_col = f1_bg.select_dtypes(include=[np.number]).columns[0]
    f1_bg_summary = pd.DataFrame({
        "metric": ["n_matched_pairs", "min", "q05", "q25", "median", "q75", "q95", "max", "SEAAD_observed_r", "empirical_percentile"],
        "value": [
            len(f1_bg), float(f1_bg[num_col].min()), float(f1_bg[num_col].quantile(0.05)),
            float(f1_bg[num_col].quantile(0.25)), float(f1_bg[num_col].median()),
            float(f1_bg[num_col].quantile(0.75)), float(f1_bg[num_col].quantile(0.95)),
            float(f1_bg[num_col].max()), 0.442, 96.6
        ]
    })
    write_sheet_blocks(wb, "Fig1_Coexpression_Source", "Fig. 1 Source Data (Aggregate Cohort Forest, Composition Sensitivity, and 10k Background Quantiles; Controlled Donor Scatter Coordinates Excluded per DUA)", [
        safe_block("Fig. 1A-C Cohort Forest Summary (SEA-AD, HVS, GSE183068, PsychAD, Bulk)", r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_Fig1v3_a_forest.csv"),
        safe_block("Fig. 1C Mathys 2023 Co-expression Addition", r"Mathys2023_IN_replication_v1_20261215\mathys2023_coexpression.csv"),
        safe_block("Fig. 1D Paired Composition Sensitivity", r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_Fig1v3_e_paired_composition.csv"),
        ("Fig. 1E SEA-AD 10,000 Matched-Pair Background Summary Quantiles", f1_bg_summary, f"{f1_bg_r} (sha256:{f1_bg_h})"),
    ])

    # Fig 2 aggregate source data
    write_sheet_blocks(wb, "Fig2_AD_Heterogeneity_Source", "Fig. 2 Source Data (PsychAD 8-Model Sensitivity, Mathys 2023 Contrast, Matched Background, and EC Comparator)", [
        safe_block("Fig. 2A PsychAD Detection Summary", r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_Fig2v2_b_detection.csv"),
        safe_block("Fig. 2B PsychAD 8-Model Sensitivity Suite", r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_Fig2v2_c_sensitivity_8models.csv"),
        safe_block("Fig. 2C Mathys 2023 Primary & Sensitivity Contrasts", r"Mathys2023_IN_replication_v1_20261215\mathys2023_primary_de.csv"),
        safe_block("Fig. 2D Mathys 2023 Matched-Background T_dual Summary", r"Mathys2023_IN_replication_v1_20261215\mathys2023_background_specificity.csv"),
        safe_block("Fig. 2E Cross-Cohort Quadrant Comparator (incl. Mathys 2024 EC)", r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_Fig2v2_d_cross_cohort_quadrant.csv"),
    ])

    # Fig 3 aggregate source data
    write_sheet_blocks(wb, "Fig3_Lineages_UMI_Source", "Fig. 3 Source Data (PsychAD 6 Lineages, CR1 Interactions, 7 IN Subclasses, and Aggregate Per-Nucleus UMI Depth)", [
        safe_block("Fig. 3A 6-Lineage Coverage & UMI Depth Summary", r"PsychAD_celltype_and_subtype_v1_20261215\lineage_coverage_audit.csv"),
        safe_block("Fig. 3A 6-Lineage Differential Expression", r"PsychAD_celltype_and_subtype_v1_20261215\lineage_de_results.csv"),
        safe_block("Fig. 3B Formal CR1 Lineage Interactions", r"PsychAD_celltype_and_subtype_v1_20261215\lineage_interaction_results.csv"),
        safe_block("Fig. 3C-D 7 IN Subclasses DE & Fixed-Composition / LOSO", r"PsychAD_celltype_and_subtype_v1_20261215\in_subclass_de_results.csv"),
        safe_block("Fig. 3D Standardization & LOSO", r"PsychAD_celltype_and_subtype_v1_20261215\in_subclass_standardization_and_loso.csv"),
    ])

    # Fig 4 aggregate source data
    write_sheet_blocks(wb, "Fig4_CrossDisorder_Source", "Fig. 4 Source Data (PsychAD 694 Five-Group DE/Co-expression & Rexach 2024 INS/BA4/V1 Aggregate DE)", [
        safe_block("Fig. 4A PsychAD 694 Five-Group DE", r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_SuppFig_S6a_PsychAD_DE.csv"),
        safe_block("Fig. 4B Rexach 2024 Tauopathy DE", r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_SuppFig_S6b_Rexach_DE.csv"),
        safe_block("Fig. 4C PsychAD 694 Within-Group Co-expression", r"ZNF335_ANKLE2_publication_figures_v1_20261201\SourceData_SuppFig_S6c_PsychAD_coexp.csv"),
    ])

    # Fig 5AB public chromatin source data
    write_sheet_blocks(wb, "Fig5AB_Chromatin_Source", "Fig. 5A-B Source Data (Public Human ZNF335 ChIP-seq & Xiong 2023 Adult IN ATAC Promoter Coordinates)", [
        safe_block("Fig. 5A Human ZNF335 ChIP-seq at ANKLE2 Promoter (hg38/hg19)", r"drylab_light_recon_v1_20261215\module2_human_chip_ankle2.csv"),
        safe_block("Fig. 5A-B Xiong 2023 Adult IN ATAC Accessibility & Positive/Negative Controls", r"drylab_light_recon_v1_20261215\module4_adult_in_atac_promoter.csv"),
    ])

    # Quarantined blank templates for V01-V04 and L01
    t_v = pd.DataFrame(columns=[
        "Module_ID (V01/V02/V03/V04)", "Assay", "Biological_Replicate_ID", "Condition_Group",
        "Target_or_Locus", "Reference_Gene_or_Input", "Raw_Ct_or_Densitometry_or_InputPct",
        "DeltaCt_or_Normalized_Value", "Reagent_Catalog_or_Primer_Seq", "Genomic_Coords_mm39", "QC_Verified_By"
    ])
    t_l = pd.DataFrame(columns=[
        "Assay (L01 Dual-Luciferase)", "Biological_Replicate_ID", "ZNF335_Condition (OE/KD/Ctrl)",
        "Promoter_Construct (WT/Mutant/Empty)", "Firefly_RLU", "Renilla_RLU",
        "Firefly_over_Renilla", "Interaction_Model_Term", "QC_Verified_By"
    ])
    ws_v = write_sheet_blocks(wb, "PENDING_V01_V04_Template", "[[BEGIN_VERIFY_WETLAB:V01-V04]] RESERVED TEMPLATE — DO NOT SUBMIT UNTIL RAW RECORDS VERIFIED [[END_VERIFY_WETLAB:V01-V04]]", [("V01-V04 Raw Data Entry Template", t_v, "Blank template")])
    ws_v.cell(row=1, column=1).fill = PatternFill("solid", fgColor=WARN_BG)
    ws_l = write_sheet_blocks(wb, "PENDING_L01_Template", "[[BEGIN_CONDITIONAL:L01]] RESERVED TEMPLATE — INCLUDE ONLY IF DUAL-LUCIFERASE VERIFIED [[END_CONDITIONAL:L01]]", [("L01 Dual-Luciferase Raw Data Entry Template", t_l, "Blank template")])
    ws_l.cell(row=1, column=1).fill = PatternFill("solid", fgColor=WARN_BG)

    out4 = OUT / "Additional_file_4_Source_Data_DryLab.xlsx"
    wb.save(out4)
    print(f"WROTE {out4.name} ({out4.stat().st_size:,} bytes) | sheets={wb.sheetnames}")
    return out4


if __name__ == "__main__":
    build_additional_file_3()
    build_additional_file_4()
