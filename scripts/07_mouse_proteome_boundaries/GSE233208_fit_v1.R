suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(edgeR)
  library(limma)
})

out_dir <- "results/mouse_three_20261119"
rds_path <- "data/source/GSE233208/GSE233208_5XFAD_seurat_processed_annotated.rds"

cat("=== GSE233208 8-Month Hippocampus Primary Fit ===\n")
cat("1. Loading Seurat object...\n")
t0 <- proc.time()
obj <- readRDS(rds_path)
cat(sprintf("Loaded in %.2f s\n", (proc.time() - t0)[3]))

meta <- obj@meta.data
hip_annots <- c("hippocampus", "hippocampus-pyramidal")
hip_spots <- rownames(meta)[meta$Age == "8mo" & meta$annotation %in% hip_annots]
cat(sprintf("Identified %d 8mo hippocampal spots.\n", length(hip_spots)))

# Metadata subset
sub_meta <- meta[hip_spots, ]
animals <- sort(unique(sub_meta$SAMPLE))
cat(sprintf("Identified %d unique animals (SAMPLE).\n", length(animals)))

# Build animal design dataframe
design_df <- do.call(rbind, lapply(animals, function(a) {
  idx <- which(sub_meta$SAMPLE == a)
  data.frame(
    SAMPLE = a,
    Condition = unique(sub_meta$Condition[idx])[1],
    Sex = unique(sub_meta$Sex[idx])[1],
    Slide = unique(sub_meta$Slide[idx])[1],
    SlideSerial = unique(sub_meta$SlideSerial[idx])[1],
    CaptureArea = unique(sub_meta$CaptureArea[idx])[1],
    spots = length(idx),
    stringsAsFactors = FALSE
  )
}))

design_df$Condition <- factor(design_df$Condition, levels = c("WT", "5X"))
design_df$Sex <- factor(design_df$Sex, levels = c("F", "M"))

cat("Design summary:\n")
print(table(design_df$Condition, design_df$Sex))
stopifnot(nrow(design_df) == 20L,
          all(table(design_df$Condition, design_df$Sex) == 5L))

# 2. Extract counts and aggregate to animal pseudobulk
cat("2. Extracting raw counts...\n")
counts <- GetAssayData(obj, assay = "Spatial", layer = "counts")
hip_counts <- counts[, hip_spots]
rm(counts, obj) # free memory
gc()

# Build spot to animal indicator matrix
spot_animal <- factor(sub_meta$SAMPLE, levels = animals)
indicator_mat <- sparse.model.matrix(~ 0 + spot_animal)
colnames(indicator_mat) <- animals

cat("3. Aggregating spots to animal-level counts...\n")
pb_counts <- hip_counts %*% indicator_mat
pb_counts <- as.matrix(pb_counts)
stopifnot(ncol(pb_counts) == 20L, nrow(pb_counts) == nrow(hip_counts))
stopifnot(all(pb_counts >= 0), all(pb_counts == floor(pb_counts)))

cat(sprintf("Pseudobulk matrix: %d genes x %d animals.\n", nrow(pb_counts), ncol(pb_counts)))

# Verify target genes
targets <- c("Zfp335", "Ankle2")
stopifnot(all(targets %in% rownames(pb_counts)))
cat("Target raw counts across 20 animals:\n")
print(pb_counts[targets, ])

# 4. edgeR and limma-voom pipeline
cat("4. Running edgeR filterByExpr and limma-voom...\n")
X <- model.matrix(~ Sex + Condition, data = design_df)
colnames(X) <- make.names(colnames(X))
cat("Design matrix columns:", paste(colnames(X), collapse = ", "), "\n")
stopifnot(qr(X)$rank == ncol(X), nrow(X) - ncol(X) == 17L)

y <- DGEList(counts = pb_counts, group = design_df$Condition)
keep <- filterByExpr(y, design = X)
cat(sprintf("Genes passing filterByExpr: %d / %d (%.2f%%)\n", sum(keep), length(keep), 100 * mean(keep)))
stopifnot(all(keep[targets])) # Assert both target genes pass expression filter!

y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
v <- voom(y, X, plot = FALSE)
fit <- eBayes(lmFit(v, X), robust = TRUE)

coef_name <- "Condition5X"
stopifnot(coef_name %in% colnames(X))

tt <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none", confint = TRUE)

# 5. Extract target gene results
res_df <- data.frame(
  gene = targets,
  retained = targets %in% rownames(tt),
  raw_umi_WT = rowSums(pb_counts[targets, design_df$Condition == "WT"]),
  raw_umi_5xFAD = rowSums(pb_counts[targets, design_df$Condition == "5X"]),
  log2FC = tt[targets, "logFC"],
  CI_low = tt[targets, "CI.L"],
  CI_high = tt[targets, "CI.R"],
  P = tt[targets, "P.Value"],
  t_stat = tt[targets, "t"],
  stringsAsFactors = FALSE
)

# Individual cohort Holm2 (within GSE233208)
res_df$Holm2 <- p.adjust(res_df$P, method = "holm", n = 2)

# Multi-cohort 6-slot Holm correction (GSE168137, GSE143758, GSE233208)
# GSE168137 P values: Zfp335 = 0.662328770895099, Ankle2 = 0.153844214671628
# GSE143758 P values: NA, NA
# GSE233208 P values: res_df$P[1], res_df$P[2]
all_six_p <- c(
  "GSE168137_Zfp335" = 0.662328770895099,
  "GSE168137_Ankle2" = 0.153844214671628,
  "GSE143758_Zfp335" = NA_real_,
  "GSE143758_Ankle2" = NA_real_,
  "GSE233208_Zfp335" = res_df$P[res_df$gene == "Zfp335"],
  "GSE233208_Ankle2" = res_df$P[res_df$gene == "Ankle2"]
)

# Compute Holm over m=6 slots (missing values remain NA, ranked among 6)
# Standard Holm adjustment with m=6:
valid_idx <- which(!is.na(all_six_p))
p_valid <- all_six_p[valid_idx]
# Sort valid p-values: rank r from 1 to length, adjusted as min(1, max(cummax((6 - r + 1) * p_sorted)))
ord <- order(p_valid)
p_sorted <- p_valid[ord]
m_total <- 6L
adj_sorted <- numeric(length(p_sorted))
running_max <- 0
for (i in seq_along(p_sorted)) {
  multiplier <- (m_total - i + 1L)
  val <- min(1, multiplier * p_sorted[i])
  running_max <- max(running_max, val)
  adj_sorted[i] <- running_max
}
holm6_vals <- rep(NA_real_, 6L)
names(holm6_vals) <- names(all_six_p)
holm6_vals[valid_idx[ord]] <- adj_sorted

res_df$Holm6 <- holm6_vals[c("GSE233208_Zfp335", "GSE233208_Ankle2")]

cat("\n=== Primary Results for Zfp335 and Ankle2 ===\n")
print(res_df)

# 6. Model-only descriptive correlation in 5xFAD mice (n=10)
expr_logCPM <- v$E[targets, ]
design_df$Zfp335_logCPM <- expr_logCPM["Zfp335", ]
design_df$Ankle2_logCPM <- expr_logCPM["Ankle2", ]

fad_df <- design_df[design_df$Condition == "5X", ]
spearman_fad <- cor(fad_df$Zfp335_logCPM, fad_df$Ankle2_logCPM, method = "spearman")
cat(sprintf("\nDescriptive 5xFAD-only Spearman correlation (n=10): rho = %.4f\n", spearman_fad))

# 7. Write output files
dest_res <- file.path(out_dir, "GSE233208_results.csv")
dest_design <- file.path(out_dir, "GSE233208_design.csv")
dest_expr <- file.path(out_dir, "GSE233208_pseudobulk_expression.csv")
dest_six <- file.path(out_dir, "three_cohorts_six_slots_summary.csv")

write.csv(res_df, dest_res, row.names = FALSE)
write.csv(design_df, dest_design, row.names = FALSE)

# Build full six slots summary table
six_summary <- data.frame(
  cohort = c("GSE168137", "GSE168137", "GSE143758", "GSE143758", "GSE233208", "GSE233208"),
  tissue_cell = c("8mo cortex bulk", "8mo cortex bulk", "7mo hippocampus GABAergic", "7mo hippocampus GABAergic", "8mo hippocampus Visium", "8mo hippocampus Visium"),
  n_animals = c("10 vs 10", "10 vs 10", "4 vs 4 (unverified)", "4 vs 4 (unverified)", "10 vs 10", "10 vs 10"),
  gene = c("Zfp335", "Ankle2", "Zfp335", "Ankle2", "Zfp335", "Ankle2"),
  log2FC = c(-0.0668, -0.1835, NA, NA, res_df$log2FC[1], res_df$log2FC[2]),
  CI_low = c(-0.3810, -0.4416, NA, NA, res_df$CI_low[1], res_df$CI_low[2]),
  CI_high = c(0.2474, 0.0747, NA, NA, res_df$CI_high[1], res_df$CI_high[2]),
  P = all_six_p,
  Holm6 = holm6_vals,
  status = c("tested_not_significant", "tested_not_significant", 
             "not_tested_missing_author_labels", "not_tested_missing_author_labels",
             ifelse(res_df$Holm6 < 0.05, "tested_significant", "tested_not_significant")),
  stringsAsFactors = FALSE
)
write.csv(six_summary, dest_six, row.names = FALSE)

cat("\nSaved all results to disk successfully.\n")
