# ZNF335–ANKLE2 Cortical Neuronal Co-Expression & Dementia Heterogeneity Analysis

Reproducible Python and R analysis scripts accompanying the manuscript:

> **Recurrent neuronal co-expression of *ZNF335* and *ANKLE2* and cohort-dependent expression changes in Alzheimer's disease and primary tauopathies**

## Overview

This repository contains the frozen analysis plans (`plans/`), statistical modeling scripts, independent R cross-verification scripts, and publication figure generation code for donor-level analyses of human *ZNF335* (`ENSG00000198026`) and *ANKLE2* (`ENSG00000176915`) across:

1. **Five human cortical snRNA-seq cohorts (1,197 donor observations)** and **three bulk / all-cell comparators**:
   - SEA-AD MTG L5 IT (`n = 83`)
   - Human Variation Study (HVS) non-AD neurosurgical MTG L5 IT (`n = 58`)
   - GSE183068 PFC inhibitory neurons (`n = 44`)
   - PsychAD MSSM DLPFC (`n = 596` primary AD vs. Control; `n = 694` five-group cross-disorder; `2,486,206` nuclei across 10 lineages)
   - Mathys et al. (2023) MIT ROSMAP PFC inhibitory neurons (`n = 416`, `328,596` nuclei)
   - Bulk / all-cell comparators: GSE125583 (`n = 288`), GSE33000 (`n = 467`), GSE157827 (`n = 21`)
2. **Primary tauopathies & regional comparators**:
   - PsychAD DLPFC five-group analysis (`AD`, `tauopathy`, `LBD`, `VaD`, `FTD`, `Control`)
   - Rexach et al. (2024) insular (`INS`, `n = 36`), `BA4`, and `V1` inhibitory neurons (`AD`, `4R PSP`, `3R PiD-bvFTD`, `Control`)
   - Mathys et al. (2024) entorhinal cortex (author Table 9 reference)
3. **Public chromatin occupancy, adult accessibility, and boundary audits**:
   - Jurkat ZNF335 ChIP-seq (`GSE83116`), ENCODE HEK293 (`ENCSR328SUD`), embryonic mouse E14.5 dual-antibody ChIP-seq (`GSE36385`), and Xiong et al. (2023) adult human PFC inhibitory-neuron ATAC-seq
   - Boundary and negative-result audits: three 5xFAD mouse transcriptome cohorts (`GSE168137`, `GSE143758`, `GSE233208`), ENCODE K562 CRISPRi QC audit, SEA-AD continuous pseudoprogression score (CPS), and Zhang et al. (2026) *Neuron* mass-spectrometry proteome audit

## Repository Layout

| Directory | Contents |
|---|---|
| `plans/` | Pre-specified statistical analysis plans (`PLAN_*.md`) for each major module |
| `scripts/01_psychad_primary_596/` | PsychAD primary donor-level co-expression and quasi-Poisson HC3 models + R verification |
| `scripts/02_psychad_sensitivities/` | 7-subclass composition adjustment, D1 1:1 matching (`169` pairs), and D2 20-seed equal-depth downsampling |
| `scripts/03_psychad_lineages_subtypes/` | 6-lineage CR1 donor-clustered interactions, 7 IN subclasses, fixed-composition standardization, and LOSO |
| `scripts/04_mathys2023_replication/` | Independent 416-donor replication, 33,538-gene matched-background `T_dual`, and mechanism-program decomposition |
| `scripts/05_cross_disorder_tauopathy/` | PsychAD 694 five-group contrasts and Rexach 2024 `INS`/`BA4`/`V1` + donor-clustered models |
| `scripts/06_chromatin_atac_cps_programs/` | `hg38` ChIP/ATAC overlap, ENCODE K562 QC check, SEA-AD CPS, and matched-set program specificity |
| `scripts/07_mouse_proteome_boundaries/` | Three 5xFAD mouse cohorts, *Neuron* 2026 proteome audit, and E14.5 MACS3 ChIP-seq scripts |
| `scripts/08_figures_ART/` | Vector figure scripts for manuscript Figures 1–4 and Figure 5A–B (`PDF`/`SVG`/`600 DPI PNG`/`TIFF`) |
| `scripts/09_additional_files/` | Generators for Additional files 2, 3, and 4 (strictly DUA-compliant, non-identifiable outputs) |

## Data Access & Compliance Notice

**No controlled-access individual-level donor counts, phenotypes, or raw sequencing files are redistributed in this repository.**

To reproduce analyses from source matrices, obtain originating data under their respective terms of use:
- **PsychAD (MSSM DLPFC)**: AD Knowledge Portal / Synapse [`syn52160016`](https://www.synapse.org/Synapse:syn52160016) and CZ CELLxGENE Census (release `2025-11-17`).
- **MIT ROSMAP (Mathys 2023)**: Broad Institute processed atlas portal and AD Knowledge Portal / Rush Alzheimer's Disease Center (RADC).
- **SEA-AD & HVS**: Allen Brain Map / CZ CELLxGENE portals.
- **Rexach et al. (2024)**: CZ CELLxGENE single-nucleus tauopathy atlas.
- **GEO / ENCODE public datasets**: `GSE183068`, `GSE125583`, `GSE33000`, `GSE157827`, `GSE83116`, `GSE36385`, `GSE168137`, `GSE143758`, `GSE233208`, `GSE218728`, `ENCSR328SUD`.

Note: Scripts retain their original workspace path constants for audit traceability; update `ROOT` / `RESULTS_ROOT` at the top of each script to point to your local download directory before execution.

## Computational Environment

- **Python**: `3.14.7` (see `requirements.txt`)
- **R**: `4.6.1` (see `environment_R.md`)

## License

Released under the [MIT License](LICENSE).
