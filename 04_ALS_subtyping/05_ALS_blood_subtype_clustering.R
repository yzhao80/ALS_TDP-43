# =============================================================================
# 05_ALS_blood_subtype_clustering.R
# =============================================================================
# Author: Yue Zhao, yuedz@umich.edu
#
# Purpose : Unsupervised k-means clustering of ALS blood transcriptomics data
#           (n = 422 ALS cases) using the 1,800 most variable transcripts
#           (genes + transposable elements) to identify three molecular subtypes:
#             • ALS-Blood-TE       (Cluster 1, n = 159)
#             • ALS-Blood-Autophagy (Cluster 2, n = 168)
#             • ALS-Blood-Immune   (Cluster 3, n = 95)
#
# Inputs (set paths in CONFIG below)
#   FILTDATA_PATH  – RDA: filtered, normalised count matrix (gene + TE rows,
#                    sample columns); object name: filtdata
#   META_PATH      – RDA: clinical metadata; object name: meta9_knn
#   TARDBP_PATH    – RDA: TARDBP expression vector; object name: TARDBP
#   GENE_ANNO_PATH – TSV: gene ID / symbol / biotype table
#
# Outputs
#   results/cluster_assignments_k3.csv   – sample cluster memberships
#   figures/Fig5a_heatmap_subtypes.pdf   – main clustering heatmap
#   figures/Fig5b_TARDBP_violin.pdf      – TARDBP expression by subtype
#   figures/Fig5c_TE_enrichment.pdf      – TE enrichment bar/mosaic
#   figures/SuppFig5_consensus_CDF.pdf   – consensus CDF / tracking plots
#
# Figures : Fig. 5a–c; Supp. Fig. S5
#
# ⚠  Reproducibility flags
#   • set.seed() is called before ConsensusClusterPlus (seed = 123); this
#     matches the analysis reported in the paper.
#   • FILTDATA_PATH / META_PATH will be made available upon accession of the
#     GEO dataset. Do not distribute raw patient data.
# =============================================================================

# ── CONFIG ────────────────────────────────────────────────────────────────────
FILTDATA_PATH  <- "data/filtdata.rda"          # object: filtdata (gene×sample)
META_PATH      <- "data/meta9_knn.rda"          # object: meta9_knn
TARDBP_PATH    <- "data/TARDBP.rda"             # object: TARDBP
GENE_ANNO_PATH <- "data/reference/geneID_genename_biotypes.txt"

N_TOP_FEATURES <- 1800L    # number of most-variable transcripts to use
K_MAX          <- 5L       # maximum k for consensus clustering
N_REPS         <- 500L     # consensus clustering bootstrap reps
CLUSTER_SEED   <- 123L     # random seed for reproducibility
K_OPTIMAL      <- 3L       # optimal k selected (see Supp. Fig. S5 and Methods)

OUTPUT_DIR     <- "results"
FIGURE_DIR     <- "figures"
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(ConsensusClusterPlus)
  library(ComplexHeatmap)
  library(RColorBrewer)
  library(circlize)
  library(ggplot2)
  library(ggpubr)
  library(ggsci)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. Load data
# =============================================================================
message("Loading data …")
load(FILTDATA_PATH)    # → filtdata  (genes + TEs × samples)
load(META_PATH)        # → meta9_knn
load(TARDBP_PATH)      # → TARDBP

gene_anno <- read.table(GENE_ANNO_PATH, sep = "\t", header = FALSE,
                         stringsAsFactors = FALSE) %>%
  setNames(c("geneid", "gene_symbol", "biotype"))

# Clean batch labels
meta9_knn$Batch <- factor(meta9_knn$Batch,
                           levels = c("Run5","pilot","Run1","Run2","Run3",
                                      "Run4","Run6","Run789"))
meta9_knn$Batch <- dplyr::recode(meta9_knn$Batch,
                                  pilot  = "Run0", Run789 = "Run7")
meta9_knn$Batch <- factor(meta9_knn$Batch,
                           levels = paste0("Run", 0:7))

meta9_case <- filter(meta9_knn, subject_type == "case")

# =============================================================================
# 2. Select the 1,800 most variable transcripts (MAD)
# =============================================================================
message("Selecting ", N_TOP_FEATURES, " most variable features by MAD …")
mad_vals <- apply(as.matrix(filtdata), 1, mad)
mad_vals <- sort(mad_vals, decreasing = TRUE)
mad_top  <- filtdata[names(mad_vals)[seq_len(N_TOP_FEATURES)], ]

# Median-centre each row before clustering
d <- as.matrix(mad_top)
d <- sweep(d, 1, apply(d, 1, median, na.rm = TRUE))

# =============================================================================
# 3. Consensus k-means clustering
# =============================================================================
cc_cache <- file.path(OUTPUT_DIR, "consensus_cluster_k3.rds")

if (file.exists(cc_cache)) {
  message("Loading cached ConsensusClusterPlus results …")
  results_km <- readRDS(cc_cache)
} else {
  message("Running ConsensusClusterPlus (k = 2–", K_MAX, ", reps = ", N_REPS, ") …")
  set.seed(CLUSTER_SEED)
  results_km <- ConsensusClusterPlus(
    d,
    maxK        = K_MAX,
    reps        = N_REPS,
    pItem       = 0.8,
    pFeature    = 1,
    title       = file.path(FIGURE_DIR, "SuppFig5_consensus"),
    clusterAlg  = "km",
    distance    = "euclidean",
    seed        = CLUSTER_SEED,
    plot        = "pdf"
  )
  saveRDS(results_km, cc_cache)
}

# Extract k = 3 assignments
cluster_info <- data.frame(
  sample  = colnames(mad_top),
  cluster = results_km[[K_OPTIMAL]][["consensusClass"]],
  order   = results_km[[K_OPTIMAL]][["consensusTree"]][["order"]]
)
# Fix sample name formatting (handles X-prefix and dot-as-dash from R)
cluster_info$sample <- gsub("^X", "",  cluster_info$sample)
cluster_info$sample <- gsub("\\.", "-", cluster_info$sample)

message("Cluster sizes (k = ", K_OPTIMAL, "):")
print(table(cluster_info$cluster))

# Re-order columns by hierarchical clustering tree for heatmap
c_order     <- cluster_info$sample[order(cluster_info$order)]
d_ordered   <- d[, match(c_order, gsub("^X", "", gsub("\\.", "-", colnames(d))))]

# Z-score rows for display
mat_z <- t(scale(t(d_ordered)))

# =============================================================================
# 4. Save cluster assignments
# =============================================================================
write.csv(cluster_info,
          file = file.path(OUTPUT_DIR, "cluster_assignments_k3.csv"),
          row.names = FALSE)
message("Cluster assignments saved.")

# =============================================================================
# 5. Merge cluster assignments with clinical metadata and TARDBP
# =============================================================================
# Add TARDBP expression to cluster_info
tardbp_df <- as.data.frame(t(TARDBP)) %>%
  tibble::rownames_to_column("sample") %>%
  mutate(sample = gsub("^X", "", gsub("\\.", "-", sample))) %>%
  dplyr::rename(TARDBP = 2)

clin_clust <- cluster_info %>%
  left_join(meta9_case, by = c("sample" = "Sample")) %>%
  left_join(tardbp_df,  by = "sample")

# =============================================================================
# 6. Fig. 5a – Main clustering heatmap
# =============================================================================
message("Drawing Fig. 5a heatmap …")

# Annotation tracks
ha_top <- HeatmapAnnotation(
  TARDBP = anno_points(
    clin_clust$TARDBP,
    ylim = range(clin_clust$TARDBP, na.rm = TRUE),
    axis = TRUE,
    gp   = gpar(col = ifelse(clin_clust$TARDBP >
                               mean(clin_clust$TARDBP, na.rm = TRUE),
                             "red", "black"))
  ),
  SubjectType = clin_clust$subject_type,
  Sex         = clin_clust$sex,
  Batch       = clin_clust$Batch,
  annotation_name_side = "left"
)

# Row colour annotation: Gene vs. TE class
row_class <- ifelse(
  grepl("^ENSG", rownames(mat_z)), "Gene",
  sub("^.*?__+([^/]+).*", "\\1", rownames(mat_z))
)
te_levels  <- sort(setdiff(unique(row_class), "Gene"))
pal_te     <- brewer.pal(max(length(te_levels), 3), "Set3")[seq_along(te_levels)]
class_cols <- c(Gene = "grey60", setNames(pal_te, te_levels))
row_class  <- factor(row_class,
                     levels = c("Gene", te_levels))

ha_row <- rowAnnotation(
  Type = row_class,
  col  = list(Type = class_cols),
  show_annotation_name = TRUE
)

ht <- Heatmap(
  mat_z,
  name                     = "Expression Z-score",
  top_annotation           = ha_top,
  left_annotation          = ha_row,
  cluster_columns          = FALSE,
  clustering_distance_rows = "euclidean",
  clustering_method_rows   = "complete",
  show_row_names           = FALSE,
  show_column_names        = FALSE,
  column_split             = factor(clin_clust$cluster),
  col                      = colorRamp2(c(-4, 0, 4),
                                        c("blue", "white", "red"))
)

pdf(file.path(FIGURE_DIR, "Fig5a_heatmap_subtypes.pdf"),
    width = 16, height = 8)
draw(ht)
dev.off()
message("Fig. 5a saved.")

# =============================================================================
# 7. Fig. 5b – TARDBP violin plot by subtype
# =============================================================================
message("Drawing Fig. 5b TARDBP violin …")

df_violin <- clin_clust %>%
  mutate(
    Subtype = factor(cluster,
                     levels = 1:3,
                     labels = c("ALS-Blood-TE", "ALS-Blood-Autophagy",
                                "ALS-Blood-Immune"))
  ) %>%
  filter(!is.na(TARDBP), !is.na(Subtype))

kw <- kruskal.test(TARDBP ~ Subtype, data = df_violin)
pw <- pairwise.wilcox.test(df_violin$TARDBP, df_violin$Subtype,
                            p.adjust.method = "BH", exact = FALSE)
message("Kruskal-Wallis p = ", signif(kw$p.value, 3))
print(pw)

comparisons_list <- list(
  c("ALS-Blood-TE", "ALS-Blood-Autophagy"),
  c("ALS-Blood-TE", "ALS-Blood-Immune"),
  c("ALS-Blood-Autophagy", "ALS-Blood-Immune")
)
subtype_pal <- c(
  "ALS-Blood-TE"       = "#00AFBB",
  "ALS-Blood-Autophagy" = "#E7B800",
  "ALS-Blood-Immune"   = "#FC4E07"
)

set.seed(42)
p_violin <- ggplot(df_violin, aes(x = Subtype, y = TARDBP)) +
  geom_violin(aes(fill = Subtype), trim = FALSE, alpha = 0.35, colour = NA) +
  geom_boxplot(aes(colour = Subtype), width = 0.2, outlier.shape = NA,
               fill = NA, linewidth = 0.7) +
  geom_jitter(colour = "black", alpha = 0.4, width = 0.12, size = 0.7) +
  scale_fill_manual(values = subtype_pal) +
  scale_colour_manual(values = subtype_pal) +
  stat_compare_means(comparisons    = comparisons_list,
                     method         = "wilcox.test",
                     p.adjust.method = "BH",
                     label          = "p.format") +
  labs(x = NULL, y = "TARDBP expression",
       subtitle = paste0("Kruskal-Wallis p = ", signif(kw$p.value, 3))) +
  theme_classic(base_size = 13) +
  theme(legend.position = "none")

pdf(file.path(FIGURE_DIR, "Fig5b_TARDBP_violin.pdf"), width = 6, height = 5)
print(p_violin)
dev.off()
message("Fig. 5b saved.")

# =============================================================================
# 8. Fig. 5c – TE enrichment among top 1,800 features
# =============================================================================
message("Computing TE enrichment (Fig. 5c) …")

n_features <- nrow(mad_top)
n_te_all   <- sum(!grepl("^ENSG", rownames(filtdata)))
n_gene_all <- sum( grepl("^ENSG", rownames(filtdata)))

n_te_top   <- sum(!grepl("^ENSG", rownames(mad_top)))
n_gene_top <- sum( grepl("^ENSG", rownames(mad_top)))

# 2 × 2 table: rows = TE/Gene; cols = in/not-in top 1800
tab_enrichment <- matrix(
  c(n_te_top,    n_te_all   - n_te_top,
    n_gene_top,  n_gene_all - n_gene_top),
  nrow = 2, byrow = TRUE,
  dimnames = list(c("TE", "Gene"),
                  c("Top_1800", "Not_top_1800"))
)
ft_te <- fisher.test(tab_enrichment)
message("TE enrichment in top 1800 – OR = ", round(ft_te$estimate, 3),
        "; p = ", signif(ft_te$p.value, 3))

# Bar chart summary
enrich_df <- data.frame(
  Feature = c("TE", "Gene"),
  InTop   = c(n_te_top, n_gene_top),
  Total   = c(n_te_all, n_gene_all)
) %>%
  mutate(Fraction = InTop / Total)

p_enrich <- ggplot(enrich_df, aes(x = Feature, y = Fraction, fill = Feature)) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = c(TE = "#E69F00", Gene = "grey60")) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(x = NULL, y = "Fraction in top 1,800",
       title = sprintf("TE enrichment: OR = %.2f, p = %.2e",
                       ft_te$estimate, ft_te$p.value)) +
  theme_classic(base_size = 13) +
  theme(legend.position = "none")

pdf(file.path(FIGURE_DIR, "Fig5c_TE_enrichment.pdf"), width = 4, height = 4)
print(p_enrich)
dev.off()
message("Fig. 5c saved.")

message("\nDone. Cluster assignments and figures written to ", OUTPUT_DIR,
        " and ", FIGURE_DIR)
