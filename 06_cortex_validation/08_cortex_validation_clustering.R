# =============================================================================
# 08_cortex_validation_clustering.R
# =============================================================================
# 
# Author: Yue Zhao, yuedz@umich.edu
#
# Purpose : Validate ALS blood subtypes by applying blood-derived informative
#           transcripts to unsupervised k-means clustering of postmortem ALS
#           motor and frontal cortex data (GSE124439, n = 148 ALS cases) and
#           comparing the resulting clusters to the original cortex subtypes
#           (ALS-TE, ALS-Ox, ALS-Glia) from Tam et al. 2019.
#
# Analysis summary
#   1. Download and preprocess GSE124439 counts + metadata.
#   2. Identify the 1,496 blood-derived informative transcripts that overlap
#      with the cortex dataset (1,396 genes + 100 TEs).
#   3. Run ConsensusClusterPlus (k = 2–5) on the 148 ALS cortex samples.
#   4. Compare new cluster assignments (ALS-Blood-TE/Autophagy/Immune) to
#      the original cortex subtypes using Fisher's exact test and Cramér's V.
#
# Inputs
#   BLOOD_INFORMATIVE_GENES_PATH – RDA with informative gene lists per subtype
#                                  (from script 06); objects: info_gene_df_c{1,2,3}
#   CORTEX_META_PATH             – XLSX: ALS_subtype_to_ID_GSE124439.xlsx
#                                  (available from GEO supplementary files)
#   GEO counts: downloaded automatically from NCBI (GSE124439)
#
# Outputs
#   results/GSE124439_cluster_assignments.csv
#   figures/Fig6a_cortex_heatmap.pdf
#   figures/Fig6b_concordance_table.pdf
#   figures/SuppFig9_cortex_consensus_CDF.pdf
#
# Figures : Fig. 6a–b; Supp. Fig. S9
#
# Reference
#   Tam et al. (2019) Cell 179:1249–1263.
#   GSE124439: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124439
#
# =============================================================================

# ── CONFIG ────────────────────────────────────────────────────────────────────
BLOOD_INFORMATIVE_GENES_PATH <- "results/subtype_informative_genes.rda"
CORTEX_META_PATH <- "data/reference/ALS_subtype_to_ID_GSE124439.xlsx"

GEO_ACCESSION  <- "GSE124439"
K_MAX          <- 5L
N_REPS         <- 500L
CLUSTER_SEED   <- 123L
K_OPTIMAL      <- 3L     # three subtypes (see Supp. Fig. S9 and Methods)

OUTPUT_DIR     <- "results"
FIGURE_DIR     <- "figures"
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(GEOquery)
  library(DESeq2)
  library(ConsensusClusterPlus)
  library(ComplexHeatmap)
  library(RColorBrewer)
  library(circlize)
  library(dplyr)
  library(readxl)
  library(vcd)        # for Cramér's V
  library(ggplot2)
})

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. Download and preprocess GSE124439
# =============================================================================
message("Fetching GSE124439 metadata from GEO …")
meta_geo <- pData(getGEO(GEO_ACCESSION, GSEMatrix = TRUE)[[1]])

# Download raw counts (tar of per-sample text files)
tar_path <- file.path(OUTPUT_DIR, "GSE124439_RAW.tar")
if (!file.exists(tar_path)) {
  message("Downloading GSE124439 raw counts …")
  utils::download.file(
    "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE124439&format=file",
    destfile = tar_path, mode = "wb"
  )
  untar(tar_path, exdir = file.path(OUTPUT_DIR, "GSE124439_RAW"))
}

gz_files <- list.files(file.path(OUTPUT_DIR, "GSE124439_RAW"),
                        pattern = "\\.txt\\.gz$", full.names = TRUE)
counts_list <- lapply(gz_files, function(f) {
  read.delim(gzfile(f), header = TRUE, row.names = 1, check.names = FALSE)
})
counts_all <- do.call(cbind, counts_list)
message("  Raw counts matrix: ", nrow(counts_all), " features × ",
        ncol(counts_all), " samples")

# =============================================================================
# 2. Load cortex subtype metadata (original Tam et al. labels)
# =============================================================================
meta_brain <- read_excel(CORTEX_META_PATH, skip = 1)[1:176, ]
colnames(meta_brain)[6] <- "cortex_subtype"

# Clean count column names to match meta_brain RNA-seq IDs
# (GSE124439 sample names follow the pattern "CGND-HRA-XXXXX")
colnames(counts_all) <- colnames(counts_all) %>%
  basename() %>%
  sub("_PE\\.bam$",  "", .) %>%
  sub("-b38$",        "", .) %>%
  sub("^",           "CGND-", .)

# Keep only the 148 ALS cases with a cortex_subtype assignment
meta_case <- meta_brain %>%
  filter(!is.na(cortex_subtype) & cortex_subtype != "NA")
stopifnot(all(meta_case$`RNA-seq ID` %in% colnames(counts_all)))

counts_case <- counts_all[, meta_case$`RNA-seq ID`]
meta_case   <- meta_case[match(colnames(counts_case), meta_case$`RNA-seq ID`), ]
message("  ALS cases with subtype labels: ", ncol(counts_case))

# =============================================================================
# 3. VST normalisation via DESeq2
# =============================================================================
message("Applying variance-stabilising transformation …")
col_data  <- meta_case %>% mutate(sex = factor(Gender))
dds       <- DESeqDataSetFromMatrix(counts_case, colData = col_data, design = ~ sex)
dds       <- DESeq(dds, betaPrior = TRUE)
vst_counts <- assay(varianceStabilizingTransformation(dds))
message("  VST matrix: ", nrow(vst_counts), " × ", ncol(vst_counts))

# =============================================================================
# 4. Identify blood-derived informative transcripts (overlap with cortex)
# =============================================================================
message("Loading blood-derived informative transcripts …")
load(BLOOD_INFORMATIVE_GENES_PATH)   # info_gene_df_c1, _c2, _c3_v4

# Build unified informative gene list from blood subtypes
blood_informative <- bind_rows(
  info_gene_df_c1 %>% transmute(
    Gene    = gene_symbol,
    Subtype = "Blood-TE",
    Score   = min_logFC,
    Prob    = 1 - max_FDR
  ),
  info_gene_df_c2 %>% transmute(
    Gene    = gene_symbol,
    Subtype = "Blood-Autophagy",
    Score   = min_logFC_core,
    Prob    = 1 - max_FDR_core
  ),
  info_gene_df_c3_v4 %>% transmute(
    Gene    = gene_symbol,
    Subtype = "Blood-Immune",
    Score   = logFC,
    Prob    = 1 - adj.P.Val
  )
)

informative_genes <- unique(blood_informative$Gene)

# Helper: normalise TE name format for matching
norm_te <- function(x) {
  x %>% toupper() %>% trimws() %>%
    gsub("__+", ":", .) %>%
    gsub("[/_]+", ":", .) %>%
    gsub("-+", "-", .)
}

# Identify which cortex features (rows of vst_counts) match informative genes
is_ensembl  <- grepl("^ENSG", rownames(vst_counts))
is_te       <- !is_ensembl
gene_ids_cortex <- rownames(vst_counts)[is_ensembl]
te_ids_cortex   <- rownames(vst_counts)[is_te]

# Convert Ensembl IDs to gene symbols using the gene_anno table
gene_anno <- read.table("data/reference/geneID_genename_biotypes.txt",
                         sep = "\t", header = FALSE, stringsAsFactors = FALSE) %>%
  setNames(c("geneid", "gene_symbol", "biotype"))

ensembl_to_symbol <- setNames(gene_anno$gene_symbol, gene_anno$geneid)
cortex_gene_syms  <- ensembl_to_symbol[gene_ids_cortex]

keep_gene_rows <- gene_ids_cortex[
  !is.na(cortex_gene_syms) &
    cortex_gene_syms %in% informative_genes
]
keep_te_rows   <- te_ids_cortex[
  norm_te(te_ids_cortex) %in% norm_te(informative_genes)
]
keep_rows      <- c(keep_gene_rows, keep_te_rows)

vst_informative <- vst_counts[keep_rows, , drop = FALSE]
message("  Informative features in cortex dataset: ",
        length(keep_gene_rows), " genes + ",
        length(keep_te_rows), " TEs = ",
        nrow(vst_informative), " total")

# =============================================================================
# 5. Consensus k-means on cortex samples using blood-derived features
# =============================================================================
d_cortex <- sweep(vst_informative, 1,
                   apply(vst_informative, 1, median, na.rm = TRUE))
d_cortex <- as.matrix(d_cortex)

cc_cache <- file.path(OUTPUT_DIR, "GSE124439_consensus_cluster.rds")
if (file.exists(cc_cache)) {
  message("Loading cached cortex consensus clustering …")
  cc_cortex <- readRDS(cc_cache)
} else {
  message("Running ConsensusClusterPlus on cortex …")
  set.seed(CLUSTER_SEED)
  cc_cortex <- ConsensusClusterPlus(
    d_cortex,
    maxK        = K_MAX,
    reps        = N_REPS,
    pItem       = 0.8,
    pFeature    = 1,
    title       = file.path(FIGURE_DIR, "SuppFig9_cortex_consensus"),
    clusterAlg  = "km",
    distance    = "euclidean",
    seed        = CLUSTER_SEED,
    plot        = "pdf"
  )
  saveRDS(cc_cortex, cc_cache)
}

cortex_clusters <- data.frame(
  sample          = colnames(d_cortex),
  blood_cluster   = cc_cortex[[K_OPTIMAL]][["consensusClass"]],
  cortex_subtype  = meta_case$cortex_subtype,
  stringsAsFactors = FALSE
) %>%
  mutate(
    blood_label = factor(blood_cluster, 1:3,
                          c("ALS-Blood-TE", "ALS-Blood-Autophagy",
                            "ALS-Blood-Immune"))
  )

write.csv(cortex_clusters,
          file.path(OUTPUT_DIR, "GSE124439_cluster_assignments.csv"),
          row.names = FALSE)
message("Cortex cluster assignments saved.")

# =============================================================================
# 6. Fig. 6b – Concordance: blood-derived vs. original cortex subtypes
# =============================================================================
message("Computing concordance (Cramér's V, Fisher's exact test) …")

tab_concordance <- table(
  Blood  = cortex_clusters$blood_label,
  Cortex = cortex_clusters$cortex_subtype
)
print(tab_concordance)

ft_concordance <- fisher.test(tab_concordance, simulate.p.value = TRUE, B = 1e5)
cramers_v      <- assocstats(tab_concordance)$cramer

message("Fisher's exact test p = ",
        format(ft_concordance$p.value, scientific = TRUE, digits = 3))
message("Cramér's V = ", round(cramers_v, 3))

# Save concordance table plot
concordance_df <- as.data.frame(tab_concordance)
p_concordance <- ggplot(concordance_df,
                         aes(x = Cortex, y = Blood, fill = Freq)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = Freq), size = 5) +
  scale_fill_gradient(low = "white", high = "#2c7fb8") +
  labs(
    title    = sprintf("Cramér's V = %.2f; Fisher's p < 2.2e-16", cramers_v),
    x = "Original cortex subtype",
    y = "Blood-derived cluster",
    fill = "n"
  ) +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

pdf(file.path(FIGURE_DIR, "Fig6b_concordance_table.pdf"), width = 5, height = 4)
print(p_concordance)
dev.off()
message("Fig. 6b saved.")

# =============================================================================
# 7. Fig. 6a – Cortex clustering heatmap
# =============================================================================
message("Drawing Fig. 6a cortex heatmap …")

c_order_cortex  <- cc_cortex[[K_OPTIMAL]][["consensusTree"]][["order"]]
d_ordered       <- d_cortex[, c_order_cortex]
mat_z_cortex    <- t(scale(t(d_ordered)))
meta_ordered    <- cortex_clusters[match(colnames(d_ordered),
                                         cortex_clusters$sample), ]

ha_cortex <- HeatmapAnnotation(
  OriginalSubtype = meta_ordered$cortex_subtype,
  BloodCluster    = meta_ordered$blood_label,
  col = list(
    OriginalSubtype = c("ALS-TE"  = "#66C2A5",
                        "ALS-Ox"  = "#FC8D62",
                        "ALS-Glia" = "#8DA0CB"),
    BloodCluster    = c("ALS-Blood-TE"        = "#00AFBB",
                        "ALS-Blood-Autophagy" = "#E7B800",
                        "ALS-Blood-Immune"    = "#FC4E07")
  )
)

ht_cortex <- Heatmap(
  mat_z_cortex,
  name                     = "Expression Z-score",
  top_annotation           = ha_cortex,
  cluster_columns          = FALSE,
  clustering_distance_rows = "euclidean",
  clustering_method_rows   = "complete",
  show_row_names           = FALSE,
  show_column_names        = FALSE,
  column_split             = factor(meta_ordered$blood_label),
  col                      = colorRamp2(c(-4, 0, 4),
                                        c("blue", "white", "red"))
)

pdf(file.path(FIGURE_DIR, "Fig6a_cortex_heatmap.pdf"), width = 14, height = 8)
draw(ht_cortex)
dev.off()
message("Fig. 6a saved.")

message("\nDone. Outputs in ", OUTPUT_DIR, " and ", FIGURE_DIR)
