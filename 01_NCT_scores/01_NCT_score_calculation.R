# =============================================================================
# 01_NCT_score_calculation.R
# =============================================================================
# Author: Xiayan Li, tinaxli@umich.edu
# Purpose : Calculate nucleocytoplasmic transport (NCT) pathway activity
#           scores and the TARDBP activity score for the internal cohort.
#
# Scores produced
#   NTC_score   – nuclear transport complex (35 shuttling-machinery genes)
#   NPC_score   – nuclear pore complex      (45 structural-pore genes)
#   NC_score    – full KEGG NCT pathway (hsa03013)
#   TDP43_score – TARDBP activity score (371 ChIP-seq target genes)
#
# Inputs (set paths in the CONFIG section below)
#   META_PATH          – CSV file with sample metadata
#   RNA_PATH           – CSV file with log2CPM gene-expression matrix
#                        (rows = Entrez gene IDs, cols = sample IDs)
#   NPC_NTC_GENES_PATH – RDS with NPC_gene and NTC_gene vectors
#   TDP43_GENES_PATH   – RDS with gene_id column (Entrez IDs)
#
# Outputs
#   data/NCT_scores.csv – metadata with four score columns appended
#   results/matrix_PCs.rds – cached RNA PCs (re-used in downstream scripts)
#
# Figures : Fig. 2a, 2b; Supp. Figs. S2, S3, S4a, S4c; Table S6
#
# Methods reference
#   "NCT pathway dysfunction score" section in Methods.
#   Score = rank-sum of residualised expression across gene set, then
#   standardised (mean = 0, SD = 1) across samples.
#
# ⚠  Reproducibility flags
#   • RNA_PATH / META_PATH must be deposited on GEO before publication.
#   • NPC_NTC_GENES_PATH / TDP43_GENES_PATH will be provided as data/reference/
#     files in this repository.
# =============================================================================

# ── CONFIG ────────────────────────────────────────────────────────────────────
# Edit these paths to point to your local data files before running.
META_PATH          <- "data/metadata.csv"
RNA_PATH           <- "data/lcpm_matrix.csv"
NPC_NTC_GENES_PATH <- "data/reference/NPC_NTC_genes.rds"
TDP43_GENES_PATH   <- "data/reference/TARDBP_target_genes.rds"

PARALLEL_CORES     <- 3L   # set to NULL for single-threaded
OUTPUT_DIR         <- "results"
PLOTS_DIR          <- "results/PC_plots/"
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(dplyr)
  library(missMethyl)
})

source("utils/matrix_pc_utils.R")

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOTS_DIR,  showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. Load data
# =============================================================================
message("Loading metadata and expression matrix …")
metadata <- read.csv(META_PATH, row.names = 1, check.names = FALSE)
lcpm     <- read.csv(RNA_PATH,  row.names = 1, check.names = FALSE)

NPC_NTC_genes <- readRDS(NPC_NTC_GENES_PATH)
TDP43_genes   <- readRDS(TDP43_GENES_PATH)

# Ensure sample order matches between matrix and metadata
stopifnot(all(colnames(lcpm) %in% rownames(metadata)))
lcpm <- lcpm[, rownames(metadata)]

# =============================================================================
# 2. Generate RNA principal components (matrix PCs)
#    PCs capture unknown technical variance and are used as covariates.
# =============================================================================
metadata$caseControl <- factor(metadata$caseControl) %>% relevel(ref = "Control")

bio_covariates  <- metadata[, c("Age_at_collection", "Sex", "caseControl"), drop = FALSE]
tech_covariates <- metadata[, c("Batch", "RIN", "log2_library_size"), drop = FALSE]
colnames(tech_covariates) <- c("Batch", "RIN", "log2_library_size")

pc_cache <- file.path(OUTPUT_DIR, "matrix_PCs.rds")
if (file.exists(pc_cache)) {
  message("Loading cached matrix PCs from ", pc_cache)
  matrix_PCs <- readRDS(pc_cache)
} else {
  message("Computing matrix PCs …")
  matrix_PCs <- generate_matrix_PCs(
    logCPM          = lcpm,
    group           = NA,        # no group-based filtering (unsupervised)
    bio_covariates  = bio_covariates,
    tech_covariates = tech_covariates,
    diff_mode       = FALSE,
    parallel_cores  = PARALLEL_CORES,
    LR              = FALSE,
    generate_plots  = TRUE,
    plots_dir       = PLOTS_DIR
  )
  saveRDS(matrix_PCs, pc_cache)
}
colnames(matrix_PCs) <- paste0("RNA_", colnames(matrix_PCs))
message("Matrix PCs retained: ", paste(colnames(matrix_PCs), collapse = ", "))

# Merge PCs into metadata
metadata <- merge(metadata, matrix_PCs, by = "row.names") %>%
  tibble::column_to_rownames("Row.names")

# =============================================================================
# 3. Residualise log2CPM
#    Remove batch, RIN, library size, and RNA PCs before scoring.
#    Formula: ~ 1 + Batch + RIN + Age_at_collection + Sex + RNA_PC…
# =============================================================================
message("Residualising log2CPM …")

pc_names   <- colnames(matrix_PCs)
cov_formula <- as.formula(
  paste("~ 1 + Batch + RIN + Age_at_collection + Sex +",
        paste(pc_names, collapse = " + "))
)
cov_model <- model.matrix(cov_formula, data = metadata)
cov_model <- cov_model[colnames(lcpm), , drop = FALSE]   # align samples

residualised_lcpm <- apply(lcpm, 1, function(gene_expr) {
  residuals(lm.fit(cov_model, gene_expr))
}) %>% t() %>% as.data.frame()

# =============================================================================
# 4. Define gene sets
# =============================================================================
NTC_genes <- NPC_NTC_genes$NTC_gene          # 35 nuclear transport complex genes
NPC_genes <- NPC_NTC_genes$NPC_gene          # 45 nuclear pore complex genes

# Full KEGG NCT pathway (hsa03013)
kegg_nct  <- missMethyl:::.getKEGG()$idList[["hsa03013"]]
NC_genes  <- kegg_nct[!is.na(kegg_nct)]

TDP43_gene_ids <- TDP43_genes$gene_id        # 371 ChIP-seq target genes

score_sets <- list(
  NTC   = NTC_genes,
  NPC   = NPC_genes,
  NC    = NC_genes,
  TDP43 = TDP43_gene_ids
)

# Report overlap with the expression matrix
message("Gene-set overlaps with expression matrix:")
lapply(names(score_sets), function(nm) {
  n_overlap <- length(intersect(score_sets[[nm]], rownames(residualised_lcpm)))
  message("  ", nm, ": ", n_overlap, " / ", length(score_sets[[nm]]))
})

# =============================================================================
# 5. Score calculation
#    For each gene set:
#      (a) Subset residualised expression to overlapping genes.
#      (b) Rank each gene across samples (low → high).
#      (c) Sum ranks per sample → raw score.
#      (d) Standardise (scale) across samples.
# =============================================================================
calculate_score <- function(residualised_mat, gene_ids) {
  overlap <- intersect(gene_ids, rownames(residualised_mat))
  if (length(overlap) == 0) stop("No overlapping genes found.")
  mat     <- residualised_mat[overlap, , drop = FALSE]
  ranks   <- apply(mat, 1, rank)        # rank each gene across samples
  raw     <- rowSums(ranks[, overlap])  # sum ranks per sample
  scale(raw)                            # standardise
}

message("Calculating scores …")
for (score_nm in names(score_sets)) {
  sc <- calculate_score(residualised_lcpm, score_sets[[score_nm]])
  metadata[[paste0(score_nm, "_score")]] <- sc[match(rownames(metadata), rownames(sc))]
  message("  ", score_nm, "_score: done")
}

# =============================================================================
# 6. Save output
# =============================================================================
out_path <- file.path(OUTPUT_DIR, "NCT_scores.csv")
write.csv(metadata, out_path, row.names = TRUE)
message("Scores saved to: ", out_path)
