# =============================================================================
# 02_external_cohort_NCT_scores.R
# =============================================================================
# Author: Xiayan Li, tinaxli@umich.edu
# Purpose : Apply NCT / TARDBP scores to two external microarray cohorts:
#             • GSE112676 – van Rheenen / Swindell, n = 741 (ALS vs Control)
#             • GSE112680 – Swindell ALS-mimic,    n = 301 (ALS vs CON vs MIM)
#
#           Data are downloaded from GEO, preprocessed (log2 transform,
#           duplicate-gene resolution, expression filter), and scored using
#           the same rank-sum approach as the internal cohort.
#
# Inputs
#   • GEO accessions fetched via GEOquery (requires internet access)
#   • data/reference/NPC_NTC_genes.rds  – NPC and NTC gene vectors
#   • data/reference/TARDBP_target_genes.rds
#
# Outputs
#   results/GSE112676_NCT_scores.csv
#   results/GSE112680_NCT_scores.csv
#
# Figures : Fig. 2a, 2b (external cohorts); Supp. Figs. S3, S4a
#
# ⚠  Reproducibility flags
#   • Requires internet access to download GEO data on first run.
#   • GSM3077426 is excluded from GSE112676 (outlier – see original paper).
#   • Expression filter: ≥ 20 % of samples must have expression ≥ 6.77
#     (equivalent to the log2 background threshold used in the original study).
# =============================================================================

# ── CONFIG ────────────────────────────────────────────────────────────────────
NPC_NTC_GENES_PATH <- "data/reference/NPC_NTC_genes.rds"
TDP43_GENES_PATH   <- "data/reference/TARDBP_target_genes.rds"
OUTPUT_DIR         <- "results"
EXPR_THRESHOLD     <- 6.7679   # log2 expression background threshold
EXPR_SAMPLE_FRAC   <- 0.20     # minimum fraction of samples above threshold
OUTLIER_SAMPLE     <- "GSM3077426"   # known outlier in GSE112676
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(dplyr)
  library(tibble)
  library(missMethyl)
})

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# Helper: score calculation (same logic as internal cohort)
# =============================================================================
calculate_score <- function(expr_mat, gene_ids) {
  overlap <- intersect(gene_ids, rownames(expr_mat))
  if (length(overlap) == 0) stop("No overlapping genes.")
  mat   <- expr_mat[overlap, , drop = FALSE]
  ranks <- apply(mat, 1, rank)
  raw   <- rowSums(ranks[, overlap])
  scale(raw)
}

# =============================================================================
# Helper: resolve duplicate gene symbols
#   Keep the probe with the highest row-sum (most expressed overall).
# =============================================================================
dedup_by_rowsum <- function(df_with_symbol) {
  df_with_symbol %>%
    mutate(.rowsum = rowSums(dplyr::select(., -Symbol))) %>%
    group_by(Symbol) %>%
    slice_max(.rowsum, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    dplyr::select(-.rowsum) %>%
    column_to_rownames("Symbol")
}

# =============================================================================
# Helper: fix Excel-mangled gene symbols (date-formatted entries)
# =============================================================================
fix_gene_symbols <- c(
  `1-Dec` = "DEC1",  `1-Mar` = "MARCH1", `2-Mar` = "MARCH2",
  `3-Mar` = "MARCH3", `4-Mar` = "MARCH4", `5-Mar` = "MARCH5",
  `6-Mar` = "MARCH6", `7-Mar` = "MARCH7", `8-Mar` = "MARCH8",
  `9-Mar` = "MARCH9"
)

fix_symbols <- function(symbols) {
  ifelse(symbols %in% names(fix_gene_symbols),
         fix_gene_symbols[symbols], symbols)
}

# =============================================================================
# Load gene sets
# =============================================================================
NPC_NTC_genes  <- readRDS(NPC_NTC_GENES_PATH)
TDP43_genes    <- readRDS(TDP43_GENES_PATH)

NTC_genes  <- NPC_NTC_genes$NTC_gene
NPC_genes  <- NPC_NTC_genes$NPC_gene
kegg_nct   <- missMethyl:::.getKEGG()$idList[["hsa03013"]]
NC_genes   <- kegg_nct[!is.na(kegg_nct)]
TDP43_ids  <- TDP43_genes$gene_id

score_sets <- list(NTC = NTC_genes, NPC = NPC_genes, NC = NC_genes, TDP43 = TDP43_ids)

# =============================================================================
# Section A: GSE112676 (van Rheenen / Swindell, ALS vs Control)
# =============================================================================
message("\n── Processing GSE112676 ──────────────────────────────────────────────")

# Note: data were originally downloaded and saved as
#   GSE112676_HT12_V3_preQC_nonnormalized.txt
# Here we fetch and process directly from GEO.
gset_676 <- getGEO("GSE112676", GSEMatrix = TRUE, AnnotGPL = TRUE)[[1]]
meta_676  <- pData(gset_676)
expr_676  <- exprs(gset_676)

# Log2 transform if not already done
qx <- quantile(expr_676, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE)
if (qx[5] > 100 || (qx[6] - qx[1] > 50 && qx[2] > 0)) {
  expr_676[expr_676 <= 0] <- NA
  expr_676 <- log2(expr_676)
  message("GSE112676: log2 transform applied")
}

# Attach gene symbols via feature annotation
feat_676  <- fData(gset_676)
# Build symbol → probe table
sym_col   <- grep("symbol", colnames(feat_676), ignore.case = TRUE, value = TRUE)[1]
probe_sym <- data.frame(
  probe  = rownames(feat_676),
  Symbol = fix_symbols(as.character(feat_676[[sym_col]])),
  stringsAsFactors = FALSE
)
expr_df_676 <- as.data.frame(expr_676) %>%
  rownames_to_column("probe") %>%
  left_join(probe_sym, by = "probe") %>%
  filter(Symbol != "" & !is.na(Symbol)) %>%
  dplyr::select(-probe)

expr_mat_676 <- dedup_by_rowsum(expr_df_676)

# Remove known outlier
expr_mat_676 <- expr_mat_676[, colnames(expr_mat_676) != OUTLIER_SAMPLE, drop = FALSE]
meta_676     <- meta_676[colnames(expr_mat_676), , drop = FALSE]

# Expression filter: keep genes expressed in ≥ 20 % of samples
thr_676      <- ceiling(EXPR_SAMPLE_FRAC * ncol(expr_mat_676))
keep_676     <- rowSums(expr_mat_676 >= EXPR_THRESHOLD) >= thr_676
expr_mat_676 <- expr_mat_676[keep_676, ]
message("GSE112676: ", nrow(expr_mat_676), " genes after filter; ",
        ncol(expr_mat_676), " samples (", OUTLIER_SAMPLE, " removed)")

# Score
scores_676 <- lapply(names(score_sets), function(nm) {
  sc <- calculate_score(as.matrix(expr_mat_676), score_sets[[nm]])
  setNames(as.vector(sc), rownames(sc))
}) %>% setNames(paste0(names(score_sets), "_score")) %>% as.data.frame()
scores_676$sample <- rownames(scores_676)

out_676 <- merge(meta_676[, c("geo_accession",
                               grep("diagnosis|disease|group|title",
                                    colnames(meta_676), ignore.case = TRUE,
                                    value = TRUE)[1:3])],
                 scores_676, by.x = "geo_accession", by.y = "sample",
                 all.x = TRUE)
write.csv(out_676, file.path(OUTPUT_DIR, "GSE112676_NCT_scores.csv"),
          row.names = FALSE)
message("GSE112676 scores saved.")

# =============================================================================
# Section B: GSE112680 (Swindell ALS-mimic cohort)
# =============================================================================
message("\n── Processing GSE112680 ──────────────────────────────────────────────")

gset_680  <- getGEO("GSE112680", GSEMatrix = TRUE, AnnotGPL = TRUE)[[1]]
meta_680  <- pData(gset_680)
expr_680  <- exprs(gset_680)

# Log2 transform if needed
qx <- quantile(expr_680, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE)
if (qx[5] > 100 || (qx[6] - qx[1] > 50 && qx[2] > 0)) {
  expr_680[expr_680 <= 0] <- NA
  expr_680 <- log2(expr_680)
  message("GSE112680: log2 transform applied")
}

# Attach symbols
feat_680  <- fData(gset_680)
sym_col   <- grep("symbol", colnames(feat_680), ignore.case = TRUE, value = TRUE)[1]
probe_sym <- data.frame(
  probe  = rownames(feat_680),
  Symbol = fix_symbols(as.character(feat_680[[sym_col]])),
  stringsAsFactors = FALSE
)
expr_df_680 <- as.data.frame(expr_680) %>%
  rownames_to_column("probe") %>%
  left_join(probe_sym, by = "probe") %>%
  filter(Symbol != "" & !is.na(Symbol)) %>%
  dplyr::select(-probe)

expr_mat_680 <- dedup_by_rowsum(expr_df_680)

# Restrict to ALS and CON samples only (excluding ALS-mimics for scoring)
diag_col  <- grep("diagnosis", colnames(meta_680), ignore.case = TRUE, value = TRUE)[1]
keep_samp <- meta_680$geo_accession[meta_680[[diag_col]] %in% c("ALS", "CON")]
expr_mat_als_con <- expr_mat_680[, keep_samp, drop = FALSE]
meta_als_con     <- meta_680[keep_samp, , drop = FALSE]

# Expression filter
thr_680  <- ceiling(EXPR_SAMPLE_FRAC * ncol(expr_mat_als_con))
keep_680 <- rowSums(expr_mat_als_con >= EXPR_THRESHOLD) >= thr_680
expr_mat_als_con <- expr_mat_als_con[keep_680, ]
message("GSE112680: ", nrow(expr_mat_als_con), " genes after filter; ",
        ncol(expr_mat_als_con), " ALS+CON samples")

# Score (all samples including mimics, using gene filter from ALS+CON)
expr_mat_all_680 <- expr_mat_680[rownames(expr_mat_als_con), , drop = FALSE]
scores_680 <- lapply(names(score_sets), function(nm) {
  sc <- calculate_score(as.matrix(expr_mat_all_680), score_sets[[nm]])
  setNames(as.vector(sc), rownames(sc))
}) %>% setNames(paste0(names(score_sets), "_score")) %>% as.data.frame()
scores_680$sample <- rownames(scores_680)

out_680 <- merge(meta_680[, c("geo_accession", diag_col,
                               grep("title", colnames(meta_680), value = TRUE)[1])],
                 scores_680, by.x = "geo_accession", by.y = "sample",
                 all.x = TRUE)
write.csv(out_680, file.path(OUTPUT_DIR, "GSE112680_NCT_scores.csv"),
          row.names = FALSE)
message("GSE112680 scores saved.")

message("\nDone. Outputs written to: ", OUTPUT_DIR)
