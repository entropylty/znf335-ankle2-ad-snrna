# R Independent Cross-Verification Environment

All core Python statistical models (donor-level partial Spearman co-expression,
quasi-Poisson HC3 differential expression, CR1 donor-clustered lineage interactions,
matched-background specificity, and cross-disorder contrasts) were independently
re-computed in **R 4.6.1** (2026-06-24).

Required CRAN / Bioconductor packages:
- `sandwich` (HC3 and CR1 cluster-robust variance estimators)
- `lmtest` (Wald and coefficient tests)
- `splines` (natural age splines)
- `edgeR` / `limma` (TMM–limma-voom mouse comparisons)
- `dplyr`, `tidyr`, `readr`
