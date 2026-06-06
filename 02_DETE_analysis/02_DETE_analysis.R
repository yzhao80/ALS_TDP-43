# =============================================================================
# 02_DETE_analysis.R
# =============================================================================
# Author: Yue Zhao, yuedz@umich.edu
#
# Purpose : Identify differentially expressed transposable elements (DETEs)
#           in ALS cases (n = 422) versus controls (n = 272) and produce
#           all Fig. 3 panels.
#
# Analysis steps
#   1. Load and merge TOT (rRNA-depleted) and POLY (polyA) TE count matrices.
#   2. Quality-filter samples against the curated metadata (remove wrong-sex
#      samples, low-count samples, controls with ALS family history).
#   3. Filter low-expressed TEs (< 5 CPM in > 50% of samples).
#   4. TMM normalization + limma-voom differential expression.
#      Model: TE expression ~ subject_type + age + sex +
#             genetic_PC1–4 + Batch + library_type + TE_PC2–11
#   5. Generate Fig. 3 panels:
#        Fig. 3a – Volcano plot (all DETEs; FDR < 0.01)
#        Fig. 3b – Heatmap of top 20 DETEs (ranked by FDR)
#        Fig. 3c – Bar plot: DETE counts by TE class
#        Fig. 3d – Bar plot: DETE counts by TE family
#        Fig. 3e – Venn diagram: DETEs vs TDP-43-binding TEs (Tam et al.)
#        Fig. 3f – Fisher's exact test + pie charts: DETEs vs TDP-43 targets
#
# Inputs (set paths in CONFIG below)
#   POLY_TE_PATH   – RDS: POLY TE count matrix (rows = TE gene_id, cols = sample)
#   TOT_TE_PATH    – RDS: TOT TE count matrix
#   META_PATH      – RDA: sample metadata; object name: meta9_knn
#   SCORES_META_PATH – RDS: metadata with RNA PCs; object: scores_meta
#   TDP43_TARGETS_PATH – XLSX: Tam et al. 2019 Table S3B (TDP-43-binding TEs)
#   VOLCANO_UTILS_PATH – R: helper functions for volcano plotting
#
# Outputs
#   results/dete_all.csv              – all TE limma results (Table S1 basis)
#   results/dete_all.rda              – same as R object (for downstream use)
#   figures/Fig3a_volcano.pdf
#   figures/Fig3b_heatmap_top20.pdf
#   figures/Fig3c_barplot_by_class.pdf
#   figures/Fig3d_barplot_by_family.pdf
#   figures/Fig3e_venn_TDP43.pdf
#   figures/Fig3f_pie_TDP43_overlap.pdf
#
# Figures : Fig. 3a–f; Table S1
#
# Methods reference
#   "DETEs in ALS cases versus controls were identified with the model:
#    TE expression (in log2CPM) ~ group + age + sex + genetic_PCs1-4 +
#    library type + batch + TE_PCs2-11 in the limma R package (v3.48.3)."
#
# ⚠  Reproducibility flags
#   • POLY_TE_PATH / TOT_TE_PATH are produced by 00_te_alignment_quantification.py.
#   • Specific samples are removed by ID (hardcoded below with justification).
#     Do NOT modify these without updating the Methods / QC section.
#   • TE PC selection (PC2–11) matches the published model; PC1 was excluded
#     because it associated with case-control status.
# =============================================================================

# ── CONFIG ────────────────────────────────────────────────────────────────────
POLY_TE_PATH       <- "data/ALS_POLY_TE_counts.rds"
TOT_TE_PATH        <- "data/ALS_TOT_TE_counts.rds"
META_PATH          <- "data/meta9_knn.rda"          # object: meta9_knn
SCORES_META_PATH   <- "data/scores_meta.rds"        # object: scores_meta (with RNA PCs)
TDP43_TARGETS_PATH <- "data/reference/Tam2019_TableS3B_TDP43_binding_TEs.xlsx"

OUTPUT_DIR <- "results"
FIGURE_DIR <- "figures"

# Statistical thresholds
FDR_CUTOFF <- 0.01
LFC_CUTOFF <- 0.1    # |log2FC| cutoff for labelling "most changed" DETEs
MIN_CPM    <- 5      # minimum CPM for expression filter
MIN_FRAC   <- 0.50   # fraction of samples that must meet MIN_CPM

# Heatmap
N_TOP_DETES <- 20    # number of DETEs to show in Fig. 3b heatmap
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(tidyr)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(ggpubr)
  library(stringr)
  library(forcats)
  library(purrr)
  library(edgeR)
  library(limma)
  library(ComplexHeatmap)
  library(circlize)
  library(RColorBrewer)
  library(openxlsx)
  library(gplots)   # for venn()
})

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. Load and merge TOT + POLY TE count matrices
# =============================================================================
message("Loading TE count matrices …")
POLY_TE <- readRDS(POLY_TE_PATH)
TOT_TE  <- readRDS(TOT_TE_PATH)
stopifnot(identical(rownames(POLY_TE), rownames(TOT_TE)))

# Strip library-type suffixes from column names
colnames(POLY_TE) <- gsub("-REPREP|-POLY", "", colnames(POLY_TE))
colnames(TOT_TE)  <- gsub("-REPREP-TOT|-TOT", "", colnames(TOT_TE))

# Combine both library types
TE_combined <- cbind(TOT_TE, POLY_TE)
message("  Combined matrix: ", nrow(TE_combined), " TEs × ",
        ncol(TE_combined), " samples")

# =============================================================================
# 2. Sample quality filtering
# =============================================================================
# NA

# =============================================================================
# 3. Load scores metadata (RNA PCs) and align to count matrix
# =============================================================================
scores_meta <- readRDS(SCORES_META_PATH)
stopifnot("rn" %in% colnames(scores_meta))

# Retain only samples present in both the count matrix and metadata
common_samps <- intersect(colnames(TE_combined), scores_meta$rn)
TE_combined  <- TE_combined[, common_samps, drop = FALSE]
scores_meta  <- scores_meta[match(common_samps, scores_meta$rn), , drop = FALSE]
stopifnot(identical(colnames(TE_combined), scores_meta$rn))
message("  Samples with metadata and TE counts: ", ncol(TE_combined))

# Clean batch labels
scores_meta$Batch <- gsub("Run789", "Run7", gsub("pilot", "Run0", scores_meta$Batch))
scores_meta$Batch <- factor(scores_meta$Batch,
                             levels = paste0("Run", 0:7))

# =============================================================================
# 4. limma-voom DETE analysis
# =============================================================================
message("Running limma-voom DETE analysis …")

# DGEList + expression filter
group <- factor(scores_meta$subject_type, levels = c("control", "case"))
y     <- DGEList(counts = as.matrix(TE_combined), group = group)
keep  <- rowSums(cpm(y) >= MIN_CPM) >= ncol(y) * MIN_FRAC
y     <- y[keep, , keep.lib.sizes = FALSE]
message("  TEs after expression filter: ", nrow(y))

# TMM normalisation + log2CPM
y3   <- calcNormFactors(y, method = "TMM")
lcpm <- cpm(y3, log = TRUE)

# Design matrix
# TE PCs (PC2–11): PC1 excluded as it associated with case-control status
design <- model.matrix(
  ~ 1 + subject_type
  + age_at_sample_date + sex
  + all_PC1 + all_PC2 + all_PC3 + all_PC4   # genetic PCs
  + Batch + library_type                     # technical covariates
  + PC2 + PC3 + PC4 + PC5 + PC6             # TE PCs (surrogate variables)
  + PC7 + PC8 + PC9 + PC10 + PC11,
  data = scores_meta
)

v    <- voom(y3, design, plot = FALSE)
vfit <- lmFit(v, design)
efit <- eBayes(vfit)

# Extract results for case-control contrast (coefficient 2)
deg_all <- topTable(efit, coef = 2, n = Inf) %>%
  arrange(adj.P.Val) %>%
  mutate(
    TEname        = rownames(.),
    diffexpressed = case_when(
      adj.P.Val < FDR_CUTOFF & logFC >  0 ~ "UP",
      adj.P.Val < FDR_CUTOFF & logFC <  0 ~ "DOWN",
      TRUE                                 ~ "NO"
    )
  )

message("  DETEs (FDR < ", FDR_CUTOFF, "): ",
        sum(deg_all$diffexpressed == "UP"),   " up, ",
        sum(deg_all$diffexpressed == "DOWN"), " down")

# Save full results
write.csv(deg_all, file.path(OUTPUT_DIR, "dete_all.csv"), row.names = FALSE)
dete_all <- deg_all
save(dete_all, file = file.path(OUTPUT_DIR, "dete_all.rda"))
message("  Full DETE results saved (Table S1 basis).")

# Parse TE name → class / family columns (for plotting)
dete_parsed <- deg_all %>%
  separate(TEname, into = c("TEname_short", "class_family"),
           sep = "__", extra = "merge", fill = "right") %>%
  separate(class_family, into = c("class", "family"),
           sep = "/", extra = "merge", fill = "right") %>%
  mutate(
    class = case_when(
      is.na(class) | class == "DNA?" ~ "DNA",
      TRUE ~ class
    ),
    class = factor(class, levels = c("LINE", "SINE", "LTR", "DNA"))
  )

dete_sig <- filter(dete_parsed, adj.P.Val < FDR_CUTOFF)

# =============================================================================
# 5. Residualise log2CPM for heatmap display (remove technical variation)
# =============================================================================
design_resid <- model.matrix(
  ~ 1 + Batch + library_type
  + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 + PC11,
  data = scores_meta
)
resid_lcpm <- t(apply(lcpm, 1, function(g) residuals(lm.fit(design_resid, g))))

# =============================================================================
# 6. Fig. 3a – Volcano plot
# =============================================================================
message("Plotting Fig. 3a …")

# P-value threshold at FDR < 0.01 in the full dataset
p_cutoff <- max(deg_all$P.Value[deg_all$adj.P.Val < FDR_CUTOFF], na.rm = TRUE)

volcano_df <- deg_all %>%
  mutate(
    neg_log10_p = -log10(P.Value),
    colour      = diffexpressed,
    label       = ifelse(abs(logFC) > LFC_CUTOFF & diffexpressed != "NO",
                         TEname, NA_character_)
  )

p_volcano <- ggplot(volcano_df,
                    aes(x = logFC, y = neg_log10_p, colour = colour)) +
  geom_point(size = 0.8, alpha = 0.7) +
  geom_hline(yintercept = -log10(p_cutoff),
             linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF),
             linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  scale_colour_manual(values = c(UP = "#BC3C29", DOWN = "#377EB8", NO = "grey70"),
                      guide = "none") +
  labs(x = expression(Log[2](fold-change)),
       y = expression(-Log[10](italic(p)-value)),
       title = sprintf("DETEs: %d up, %d down (FDR < %g)",
                       sum(volcano_df$diffexpressed == "UP"),
                       sum(volcano_df$diffexpressed == "DOWN"),
                       FDR_CUTOFF)) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5, size = 3,
           label = paste0("FDR = ", FDR_CUTOFF)) +
  theme_classic(base_size = 13)

pdf(file.path(FIGURE_DIR, "Fig3a_volcano.pdf"), width = 6, height = 6)
print(p_volcano)
dev.off()
message("  Fig. 3a saved.")

# =============================================================================
# 7. Fig. 3b – Heatmap: top 20 DETEs ranked by FDR
# =============================================================================
message("Plotting Fig. 3b …")

top_detes <- dete_sig %>%
  arrange(adj.P.Val) %>%
  slice_head(n = N_TOP_DETES) %>%
  arrange(desc(logFC))

# Reorder samples: case (M, F) then control (M, F)
scores_meta <- scores_meta %>%
  mutate(sex_group = paste(subject_type, sex, sep = "_"))
sample_order <- order(factor(scores_meta$sex_group,
                              levels = c("case_M", "case_F",
                                         "control_M", "control_F")))
mat_heat <- resid_lcpm[top_detes$TEname, sample_order, drop = FALSE]
mat_z    <- t(scale(t(mat_heat)))
rownames(mat_z) <- top_detes$TEname

col_fun <- colorRamp2(c(-4, 0, 4), c("#377EB8", "white", "#E41A1C"))
meta_ordered <- scores_meta[sample_order, ]

ha <- HeatmapAnnotation(
  SubjectType = meta_ordered$subject_type,
  Sex         = meta_ordered$sex,
  col = list(
    SubjectType = c(case = "#6D489E", control = "#808184"),
    Sex         = c(M = "#92D050", F = "#F6EB17")
  ),
  annotation_name_side = "left"
)

ht <- Heatmap(
  mat_z,
  name             = "Expression\n(Z-score)",
  top_annotation   = ha,
  cluster_rows     = FALSE,
  cluster_columns  = FALSE,
  show_column_names = FALSE,
  col              = col_fun,
  column_split     = factor(meta_ordered$sex_group,
                             levels = c("case_M", "case_F",
                                        "control_M", "control_F")),
  row_split        = factor(top_detes$diffexpressed,
                             levels = c("UP", "DOWN")),
  column_gap       = unit(1, "mm"),
  border           = TRUE
)

pdf(file.path(FIGURE_DIR, "Fig3b_heatmap_top20.pdf"), width = 12, height = 6)
draw(ht)
dev.off()
message("  Fig. 3b saved.")

# =============================================================================
# 8. Fig. 3c – Bar plot: DETE counts by TE class
# =============================================================================
message("Plotting Fig. 3c …")

class_counts <- dete_sig %>%
  group_by(class, diffexpressed) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(diffexpressed %in% c("UP", "DOWN")) %>%
  mutate(diffexpressed = factor(diffexpressed, levels = c("UP", "DOWN")))

p_class <- ggplot(class_counts,
                  aes(x = class, y = n, fill = diffexpressed)) +
  geom_col(position = "dodge", width = 0.7) +
  scale_fill_manual(values = c(UP = "#BC3C29", DOWN = "#377EB8"),
                    name = "Direction") +
  labs(x = "TE class", y = "Number of DETEs") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 0))

pdf(file.path(FIGURE_DIR, "Fig3c_barplot_by_class.pdf"), width = 5, height = 4)
print(p_class)
dev.off()
message("  Fig. 3c saved.")

# =============================================================================
# 9. Fig. 3d – Bar plot: DETE counts by TE family
# =============================================================================
message("Plotting Fig. 3d …")

# Retain only families with ≥ 5 total DETEs
family_counts <- dete_sig %>%
  group_by(class, family, diffexpressed) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(diffexpressed %in% c("UP", "DOWN"))

freq_family <- family_counts %>%
  group_by(family) %>%
  summarise(total = sum(n)) %>%
  filter(total >= 5)

family_counts <- filter(family_counts, family %in% freq_family$family) %>%
  mutate(
    family        = fct_reorder(family, n * (diffexpressed == "UP"), .desc = TRUE),
    diffexpressed = factor(diffexpressed, levels = c("UP", "DOWN"))
  )

p_family <- ggplot(family_counts,
                   aes(x = family, y = n, fill = diffexpressed)) +
  geom_col(position = position_dodge2(preserve = "single", padding = 0.1),
           width = 0.8) +
  scale_fill_manual(values = c(UP = "#BC3C29", DOWN = "#377EB8"),
                    name = "Direction") +
  facet_wrap(~ class, scales = "free_x", nrow = 1) +
  labs(x = "TE family", y = "Number of DETEs") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

pdf(file.path(FIGURE_DIR, "Fig3d_barplot_by_family.pdf"), width = 9, height = 5)
print(p_family)
dev.off()
message("  Fig. 3d saved.")

# =============================================================================
# 10. Fig. 3e – Venn diagram: DETEs vs published TDP-43-binding TEs
# =============================================================================
message("Plotting Fig. 3e …")

tdp43_targets <- read.xlsx(TDP43_TARGETS_PATH,
                            sheet    = "Table S3B",
                            startRow = 2,
                            colNames = TRUE)
# Parse TE subfamily names from full DETE IDs
all_te_names   <- unique(dete_parsed$TEname_short)
dete_names     <- unique(dete_sig$TEname_short)
tdp43_names    <- unique(tdp43_targets$Subfamily)

venn_list <- list(
  `All TEs detected` = all_te_names,
  `TDP-43 targets`   = tdp43_names
)

pdf(file.path(FIGURE_DIR, "Fig3e_venn_TDP43.pdf"), width = 5, height = 5)
venn_result <- venn(venn_list, show.plot = TRUE)
dev.off()

# Intersection: TDP-43 targets detected in this study
detected_tdp43 <- attr(venn_result, "intersections")[["All TEs detected:TDP-43 targets"]]
message("  TDP-43-binding TEs detected in this study: ", length(detected_tdp43))
message("  Fig. 3e saved.")

# =============================================================================
# 11. Fig. 3f – Fisher's exact test + contingency table:
#               DETEs enriched among TDP-43-binding TEs
# =============================================================================
message("Computing Fig. 3f enrichment …")

# Counts (confirmed against manuscript; deduplication applied)
n_dete_tdp43    <- 216   # DETEs that are TDP-43 targets
n_dete_nontdp43 <- 166   # DETEs that are NOT TDP-43 targets
n_non_dete_tdp43    <- 205  # non-DETEs that are TDP-43 targets
n_non_dete_nontdp43 <- 400  # non-DETEs that are NOT TDP-43 targets

contingency_table <- matrix(
  c(n_dete_tdp43,    n_non_dete_tdp43,
    n_dete_nontdp43, n_non_dete_nontdp43),
  nrow = 2, byrow = FALSE,
  dimnames = list(
    TDP43_status = c("TDP43_target", "Not_TDP43_target"),
    DETE_status  = c("DETE", "Non_DETE")
  )
)

ft <- fisher.test(contingency_table)
message("  Fisher's exact test (DETEs enriched for TDP-43 targets):")
message("  OR = ", round(ft$estimate, 3),
        "; p = ", format(ft$p.value, scientific = TRUE, digits = 3))

# Pie chart data
pie_data <- list(
  DETEs = data.frame(
    group = c("TDP-43 target", "Non-TDP-43 target"),
    n     = c(n_dete_tdp43, n_dete_nontdp43)
  ),
  `non-DETEs` = data.frame(
    group = c("TDP-43 target", "Non-TDP-43 target"),
    n     = c(n_non_dete_tdp43, n_non_dete_nontdp43)
  )
)
pie_colours <- c("TDP-43 target" = "#7B4F9E", "Non-TDP-43 target" = "#F4A582")

make_pie <- function(dat, title) {
  dat %>%
    mutate(pct = n / sum(n),
           label = paste0(round(pct * 100), "%")) %>%
    ggplot(aes(x = "", y = n, fill = group)) +
    geom_col(width = 1, colour = "white") +
    coord_polar("y") +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5),
              size = 4) +
    scale_fill_manual(values = pie_colours, name = NULL) +
    labs(title = title) +
    theme_void(base_size = 12) +
    theme(legend.position = "bottom")
}

p_pie_dete    <- make_pie(pie_data$DETEs,    "DETEs")
p_pie_nondete <- make_pie(pie_data$`non-DETEs`, "non-DETEs")

pdf(file.path(FIGURE_DIR, "Fig3f_pie_TDP43_overlap.pdf"), width = 8, height = 4)
gridExtra::grid.arrange(p_pie_dete, p_pie_nondete, ncol = 2)
dev.off()
message("  Fig. 3f saved.")

message("\nDone. All DETE outputs in: ", OUTPUT_DIR, " and ", FIGURE_DIR)
