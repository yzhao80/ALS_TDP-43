# =============================================================================
# 06_subtype_DEG_pathway_coreGenes.R
# =============================================================================
# Author: Yue Zhao, yuedz@umich.edu
#
# Purpose : For each of the three ALS blood subtypes, this script:
#
#   PART A – Subtype vs. control DEG analysis
#     Identifies differentially expressed genes (DEGs) by comparing each
#     subtype (ALS cases) against ALL controls using limma-voom.
#     Model: gene expression ~ group (subtype vs control) + age + sex +
#            cell-type proportions (CD8T, Monocyte, NK, BCells, Neutrophil)
#            + genetic PCs 1–4 + Batch + library_type + RNA PCs 2,4,5–10
#
#   PART B – Pathway enrichment analysis
#     Over-representation of DEGs in KEGG pathways and MSigDB Hallmark gene
#     sets using clusterProfiler (one-sided Fisher's exact test). Bar plots
#     of top significant pathways per subtype (Fig. 5d; Table S4).
#
#   PART C – Core gene identification
#     Finds genes shared across: (i) blood subtype DEGs, (ii) iPSC-derived
#     neuron DEGs from TARDBP knockdown (GSE308462), and (iii) post-mortem
#     spinal cord DEGs. Three-way Venn diagrams and log2FC bar plots per
#     subtype. Outputs core gene tables per subtype (Supp. Figs. S10–S12).
#
#   PART D – PCA of top 1,800 features coloured by subtype (Supp. Fig. S5h)
#
# NOTE ON DEG COMPARISON
#   This script uses SUBTYPE vs. CONTROL (not one-vs-rest).
#   Each cluster's cases are compared against all controls in a separate
#   limma-voom model. This differs from the approach originally sketched in
#   earlier pipeline notes; "cluster_vs_rest" is NOT used here.
#
# Inputs (set paths in CONFIG below)
#   ALL_LIST_PATH        – RDA: gene count matrix + metadata; objects: all.list
#   META_PATH            – RDA: full sample metadata; object: meta9_knn
#   GENE_ANNO_PATH       – TSV: Ensembl gene ID / symbol / biotype
#   GENE_LEN_PATH        – TSV: featureCounts gene lengths (for gene_anno join)
#   CLUSTER_ASSIGN_PATH  – CSV: cluster assignments from script 05
#   FILTDATA_PATH        – RDA: filtered VST count matrix; object: filtdata
#   IPSC_DEG_PATH        – CSV: iPSC TDP-43 KD vs. control DEGs (GSE308462)
#   SPINAL_CORD_DEG_PATH – CSV: post-mortem spinal cord DEGs
#   TDP43_TARGETS_PATH   – XLSX: Tam et al. 2019 Table S3B (for TE zoom plot)
#
# Outputs
#   results/DEG_cluster{1,2,3}_vs_control.csv  – DEG tables
#   results/deg_list_subtype.rda               – DEG list (used by script 07)
#   results/Table_S4_pathway_enrichment.xlsx   – Table S4
#   results/core_genes_cluster{1,2,3}.txt      – core gene tables per subtype
#   figures/Fig5d_pathway_barplots.pdf
#   figures/SuppFig5h_PCA_by_subtype.pdf
#   figures/SuppFig_VennDiagram_cluster{1,2,3}_3way.pdf
#   figures/SuppFig_CoreGenes_cluster{1,2,3}_log2FC.pdf
#
# Figures  : Fig. 5d; Supp. Figs. S5h, S10–S12; Table S4
#
# Methods reference
#   "DEGs were identified with the model: gene expression ~ group (ALS subtype
#    versus control) + age + sex + CD8T + Mono + NK + BCell + Neu +
#    genetic_PCs1-4 + library type + batch + RNA_PCs2,4-10
#    using limma (v3.48.3)."
#
# ⚠  Reproducibility flags
#   • Cell-type proportions (CD8T, Monocyte, NK, BCells, Neutrophil) must be
#     present in all.list$meta; they are deconvoluted from DNAm data.
#   • RNA PCs in model (PC2, PC4–PC10) were selected in script 01; do not
#     change without re-running PC selection.
#   • IPSC_DEG_PATH / SPINAL_CORD_DEG_PATH are NOT publicly deposited; contact
#     the corresponding author for access.
#   • set.seed(1) is used for jitter in the TARDBP violin (Fig. 5b replica).
# =============================================================================

# ── CONFIG ────────────────────────────────────────────────────────────────────
ALL_LIST_PATH        <- "data/all_list.rda"               # objects: all.list
META_PATH            <- "data/meta9_knn.rda"              # object:  meta9_knn
GENE_ANNO_PATH       <- "data/reference/geneID_genename_biotypes.txt"
GENE_LEN_PATH        <- "data/reference/featurecounts_length.txt"
CLUSTER_ASSIGN_PATH  <- "results/cluster_assignments_k3.csv"
FILTDATA_PATH        <- "data/filtdata.rda"               # object: filtdata

IPSC_DEG_PATH        <- "data/reference/iPSC_TDP43KD_DEGs.csv"
SPINAL_CORD_DEG_PATH <- "data/reference/PostMortem_SpinalCord_DEGs.csv"
TDP43_TARGETS_PATH   <- "data/reference/Tam2019_TableS3B_TDP43_binding_TEs.xlsx"

# Thresholds
FDR_CUTOFF  <- 0.01
LFC_CUTOFF  <- 0.1
IPSC_FDR    <- 0.01   # iPSC DEG significance threshold
SC_FDR      <- 0.01   # spinal cord DEG significance threshold

OUTPUT_DIR  <- "results"
FIGURE_DIR  <- "figures"
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(ggplot2)
  library(ggpubr)
  library(ggvenn)
  library(ggsci)
  library(gplots)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(msigdbr)
  library(openxlsx)
  library(ComplexHeatmap)
  library(RColorBrewer)
  library(circlize)
})

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. Load shared data
# =============================================================================
message("Loading data …")
load(ALL_LIST_PATH)   # → all.list (elements: "df" = counts, "meta" = metadata)
load(META_PATH)       # → meta9_knn

counts_mat <- all.list[["df"]]    # gene × all samples (cases + controls)
meta_all   <- all.list[["meta"]]  # sample metadata with RNA PCs and cell props

# Gene annotation (Ensembl ID → symbol → biotype) + gene lengths
gene_anno <- read.table(GENE_ANNO_PATH, sep = "\t", header = FALSE,
                         stringsAsFactors = FALSE) %>%
  setNames(c("geneid", "gene_symbol", "biotype")) %>%
  slice(-16313) %>%   # remove one malformed row (see original data note)
  left_join(
    read.table(GENE_LEN_PATH, sep = "\t", header = TRUE,
               stringsAsFactors = FALSE),
    by = c("geneid" = "gene_id")
  )

cluster_info <- read.csv(CLUSTER_ASSIGN_PATH)   # from script 05

# Clean batch labels for consistency
meta_all$Batch <- gsub("Run789", "Run7", gsub("pilot", "Run0", meta_all$Batch))
meta_all$Batch <- factor(meta_all$Batch, levels = paste0("Run", 0:7))

# =============================================================================
# PART A – Subtype vs. control DEG analysis
# =============================================================================
# Each cluster's ALS cases are compared against ALL controls in a separate
# limma-voom model.  Controls are never relabelled; the comparison is always
# "this subtype vs. all controls".
# =============================================================================

# ── A1. Helper: run limma-voom for one cluster vs. all controls ──────────────
run_limma_vs_control <- function(target_cluster, counts_mat, meta_all,
                                  cluster_info, gene_anno,
                                  lfc_cutoff = LFC_CUTOFF,
                                  fdr_cutoff = FDR_CUTOFF) {

  # Case samples for this cluster
  case_samps <- cluster_info %>%
    filter(cluster == target_cluster) %>%
    pull(sample)

  # Build comparison metadata: target subtype cases + all controls
  meta_cc <- meta_all %>%
    filter(subject_type == "control" | Sample %in% case_samps) %>%
    mutate(group = factor(
      if_else(Sample %in% case_samps, "case", "control"),
      levels = c("control", "case")
    ))

  counts_cc <- counts_mat[, meta_cc$Sample, drop = FALSE]

  # Attach gene annotation
  genes_df <- gene_anno %>% filter(geneid %in% rownames(counts_cc))
  genes_df <- genes_df[match(rownames(counts_cc), genes_df$geneid), ]

  # DGEList + TMM normalisation
  y <- DGEList(counts = counts_cc, genes = genes_df, group = meta_cc$group)
  y <- calcNormFactors(y, method = "TMM")

  # Design matrix
  # Cell-type covariates: CD8T, Monocyte, NK, BCells, Neutrophil (from DNAm)
  # RNA PCs: PC2, PC4–PC10 (PC1 excluded; associated with case-control status)
  design <- model.matrix(
    ~ group
    + age_at_sample_date + sex
    + CD8T + Monocyte + NK + BCells + Neutrophil
    + all_PC1 + all_PC2 + all_PC3 + all_PC4
    + Batch + library_type
    + PC2 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10,
    data = meta_cc
  )

  v   <- voom(y, design, plot = FALSE)
  fit <- lmFit(v, design) %>% eBayes()
  tt  <- topTable(fit, coef = 2, number = Inf, adjust.method = "fdr") %>%
    mutate(
      FC            = 2^logFC,
      diffexpressed = case_when(
        logFC >  lfc_cutoff & adj.P.Val < fdr_cutoff ~ "UP",
        logFC < -lfc_cutoff & adj.P.Val < fdr_cutoff ~ "DOWN",
        TRUE ~ "NO"
      ),
      target_cluster = target_cluster,
      comparison     = paste0("cluster", target_cluster, "_vs_control")
    ) %>%
    arrange(adj.P.Val)
  tt
}

# ── A2. Run for clusters 1, 2, 3 ─────────────────────────────────────────────
message("Running subtype vs. control DEG analysis …")
deg_list <- setNames(
  lapply(1:3, function(cl) {
    run_limma_vs_control(
      target_cluster = cl,
      counts_mat     = counts_mat,
      meta_all       = meta_all,
      cluster_info   = cluster_info,
      gene_anno      = gene_anno
    )
  }),
  paste0("cluster", 1:3)
)

# Save full DEG tables
for (nm in names(deg_list)) {
  sig <- deg_list[[nm]] %>% filter(adj.P.Val < FDR_CUTOFF)
  write.csv(sig,
            file.path(OUTPUT_DIR, paste0("DEG_", nm, "_vs_control.csv")),
            row.names = FALSE)
  message("  ", nm, ": ", sum(sig$diffexpressed == "UP"),   " up, ",
          sum(sig$diffexpressed == "DOWN"), " down")
}

# Save full deg_list for downstream use (script 07 PROGENy)
save(deg_list, file = file.path(OUTPUT_DIR, "deg_list_subtype.rda"))
message("deg_list saved.")

# =============================================================================
# PART B – Pathway enrichment analysis (KEGG + MSigDB Hallmark)
# =============================================================================
message("Running pathway enrichment (KEGG + Hallmark) …")

# Helper: clean Hallmark pathway names for plotting
clean_hallmark_name <- function(x) {
  x %>% tolower() %>%
    str_remove("hallmark_") %>%
    str_replace_all("_", " ") %>%
    str_to_sentence()
}

# Helper: run over-representation test for one DEG set
run_enrichment <- function(deg_df, universe, gs_df, p_cutoff = 0.05) {
  sig_genes <- deg_df$gene_symbol[deg_df$diffexpressed != "NO"]
  if (length(sig_genes) == 0) return(NULL)
  res <- enricher(
    gene          = sig_genes,
    TERM2GENE     = gs_df,
    universe      = universe,
    pvalueCutoff  = p_cutoff,
    pAdjustMethod = "BH"
  )
  if (is.null(res)) return(NULL)
  as.data.frame(res)
}

# Gene sets
hallmark_gs <- msigdbr(species = "Homo sapiens", category = "H") %>%
  dplyr::select(gs_name, gene_symbol)

kegg_gs <- msigdbr(species = "Homo sapiens", category = "C2",
                    subcategory = "CP:KEGG") %>%
  dplyr::select(gs_name, gene_symbol)

universe_genes <- deg_list[[1]]$gene_symbol   # all tested genes as background

# Run enrichment for each cluster (Hallmark + KEGG; all significant DEGs)
enrich_all <- lapply(names(deg_list), function(nm) {
  df  <- deg_list[[nm]]

  hm  <- run_enrichment(df, universe_genes, hallmark_gs) %>%
    { if (!is.null(.)) mutate(., source = "Hallmark") else NULL }

  kk  <- run_enrichment(df, universe_genes, kegg_gs) %>%
    { if (!is.null(.)) mutate(., source = "KEGG") else NULL }

  bind_rows(hm, kk) %>% mutate(cluster = nm)
}) %>% bind_rows()

# ── Save Table S4 ─────────────────────────────────────────────────────────────
wb <- createWorkbook()
addWorksheet(wb, "All pathways")
writeData(wb, "All pathways", enrich_all)

for (src in c("Hallmark", "KEGG")) {
  addWorksheet(wb, src)
  writeData(wb, src, filter(enrich_all, source == src))
}
saveWorkbook(wb, file.path(OUTPUT_DIR, "Table_S4_pathway_enrichment.xlsx"),
             overwrite = TRUE)
message("Table S4 saved.")

# ── Fig. 5d: top 5 pathways per subtype ──────────────────────────────────────
top_paths <- enrich_all %>%
  filter(source == "Hallmark") %>%
  group_by(cluster) %>%
  slice_min(order_by = p.adjust, n = 5, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    log10p      = -log10(p.adjust),
    cluster     = factor(cluster,
                         levels = paste0("cluster", 1:3),
                         labels = c("ALS-Blood-TE",
                                    "ALS-Blood-Autophagy",
                                    "ALS-Blood-Immune")),
    Description = clean_hallmark_name(Description)
  )

p_pathway <- ggplot(top_paths,
                    aes(x = log10p,
                        y = reorder(Description, log10p),
                        fill = cluster)) +
  geom_col() +
  scale_fill_npg() +
  facet_wrap(~ cluster, scales = "free_y", ncol = 3) +
  labs(x = expression(-log[10](italic(p)[adj])), y = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.position  = "none",
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"))

pdf(file.path(FIGURE_DIR, "Fig5d_pathway_barplots.pdf"), width = 14, height = 5)
print(p_pathway)
dev.off()
message("Fig. 5d saved.")

# =============================================================================
# PART C – Core gene identification
#   Three-way overlap: blood subtype DEGs ∩ iPSC TDP-43 KD DEGs ∩ spinal cord
# =============================================================================
message("Loading external DEG datasets for core gene analysis …")

# ── C1. iPSC-derived neuron DEGs (TARDBP KD vs. control, GSE308462) ─────────
ipsc_raw <- read.csv(IPSC_DEG_PATH, stringsAsFactors = FALSE)
# Filter: FDR < 0.01, |log2FC| > 0.1
ipsc_sig <- ipsc_raw %>%
  filter(padj < IPSC_FDR & abs(log2FoldChange) > LFC_CUTOFF)

# ── C2. Post-mortem spinal cord DEGs (ALS vs. control) ───────────────────────
sc_raw  <- read.csv(SPINAL_CORD_DEG_PATH, stringsAsFactors = FALSE)
sc_raw$FDR <- p.adjust(sc_raw$pvalue, method = "fdr")
# Filter: FDR < 0.01, |log2FC| > 0.1
sc_sig <- sc_raw %>%
  filter(FDR < SC_FDR & abs(log2FoldChange) > LFC_CUTOFF)

# ── C3. Helper: keep one row per gene symbol (highest AveExpr / baseMean) ────
dedup_max <- function(df, gene_col, rank_col) {
  df %>%
    group_by(across(all_of(gene_col))) %>%
    slice_max(order_by = .data[[rank_col]], n = 1, with_ties = FALSE) %>%
    ungroup()
}

ipsc_dedu <- dedup_max(ipsc_sig, "gene_name", "baseMean")
sc_dedu   <- dedup_max(sc_sig,  "gene_name", "log2FoldChange")

# ── C4. Three-way Venn diagrams and core gene extraction per subtype ─────────
subtype_labels <- c(
  cluster1 = "ALS-Blood-TE",
  cluster2 = "ALS-Blood-Autophagy",
  cluster3 = "ALS-Blood-Immune"
)
subtype_colours <- c(
  cluster1 = "#523D73",
  cluster2 = "#8D74B5",
  cluster3 = "#D6C9F7"
)
ipsc_colour <- "#4DAF4A"
sc_colour   <- "#FF7F00"

core_gene_list <- list()

for (cl in paste0("cluster", 1:3)) {
  blood_sig  <- deg_list[[cl]] %>%
    filter(adj.P.Val < FDR_CUTOFF & abs(logFC) > LFC_CUTOFF) %>%
    dedup_max("gene_symbol", "AveExpr")

  blood_genes <- unique(blood_sig$gene_symbol)
  ipsc_genes  <- unique(ipsc_dedu$gene_name)
  sc_genes    <- unique(sc_dedu$gene_name)

  # Three-way Venn
  venn_data <- list(
    Blood      = blood_genes,
    iPSC_neuron = ipsc_genes,
    Spinal_cord = sc_genes
  )
  names(venn_data)[1] <- subtype_labels[cl]

  pdf(file.path(FIGURE_DIR,
                paste0("SuppFig_VennDiagram_", cl, "_3way.pdf")),
      width = 5, height = 5)
  print(ggvenn(
    venn_data,
    fill_color  = c(subtype_colours[cl], ipsc_colour, sc_colour),
    stroke_size = 0.8,
    set_name_size = 4,
    text_size   = 4
  ))
  dev.off()

  # Core genes: present in all three
  core_genes <- Reduce(intersect, list(blood_genes, ipsc_genes, sc_genes))
  message("  ", subtype_labels[cl], ": ", length(core_genes), " core genes")

  core_gene_list[[cl]] <- core_genes
}

# ── C5. Merge log2FC across tissues for each subtype's core genes ─────────────
merge_core_data <- function(gene_names, blood_df, ipsc_df, sc_df) {
  # Standardise the gene name column to "gene_name" in all three
  blood_df <- blood_df %>%
    rename(gene_name = gene_symbol) %>%
    rename_with(~ paste0(.x, "_blood"),  .cols = -gene_name)
  ipsc_df  <- ipsc_df  %>%
    rename_with(~ paste0(.x, "_neurons"), .cols = -gene_name)
  sc_df    <- sc_df    %>%
    rename_with(~ paste0(.x, "_spinal"), .cols = -gene_name)

  data.frame(gene_name = gene_names) %>%
    left_join(blood_df, by = "gene_name") %>%
    left_join(ipsc_df,  by = "gene_name") %>%
    left_join(sc_df,    by = "gene_name")
}

generate_lfc_barplot <- function(merged_df, subtype_label, out_path) {
  # Select the three log2FC columns + gene name
  lfc_df <- merged_df %>%
    dplyr::select(gene_name,
                  log2FC_blood   = logFC_blood,
                  log2FC_neurons = log2FoldChange_neurons,
                  log2FC_spinal  = log2FoldChange_spinal) %>%
    mutate(
      mean_lfc = rowMeans(across(starts_with("log2FC_")), na.rm = TRUE)
    ) %>%
    arrange(desc(mean_lfc)) %>%
    mutate(gene_name = factor(gene_name, levels = gene_name)) %>%
    pivot_longer(cols = starts_with("log2FC_"),
                 names_to  = "Tissue",
                 values_to = "log2FC") %>%
    mutate(Tissue = recode(Tissue,
                           log2FC_blood   = "Blood",
                           log2FC_neurons = "iPSC neurons",
                           log2FC_spinal  = "Spinal cord"))

  tissue_cols <- c(
    Blood        = "#E41A1C",
    `iPSC neurons` = "#377EB8",
    `Spinal cord` = "#4DAF4A"
  )

  p <- ggplot(lfc_df, aes(x = gene_name, y = log2FC, fill = Tissue)) +
    geom_col(position = "dodge") +
    scale_fill_manual(values = tissue_cols) +
    labs(title  = paste0(subtype_label, " core genes"),
         x = NULL, y = expression(log[2](fold-change))) +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          legend.position = "bottom")

  ggsave(out_path, plot = p, width = max(12, length(unique(lfc_df$gene_name)) / 3),
         height = 5, limitsize = FALSE)
  message("  Log2FC plot saved: ", out_path)
}

# Process each subtype
for (cl in paste0("cluster", 1:3)) {
  core_genes <- core_gene_list[[cl]]
  blood_sig  <- deg_list[[cl]] %>%
    filter(adj.P.Val < FDR_CUTOFF & abs(logFC) > LFC_CUTOFF) %>%
    dedup_max("gene_symbol", "AveExpr")

  merged <- merge_core_data(
    gene_names = core_genes,
    blood_df   = blood_sig,
    ipsc_df    = ipsc_dedu,
    sc_df      = sc_dedu
  )

  # Save core gene table
  out_tbl <- file.path(OUTPUT_DIR, paste0("core_genes_", cl, ".txt"))
  write.table(merged, out_tbl, sep = "\t", quote = FALSE, row.names = FALSE)
  message("  Core gene table saved: ", out_tbl)

  # Save log2FC bar plot
  generate_lfc_barplot(
    merged_df    = merged,
    subtype_label = subtype_labels[cl],
    out_path     = file.path(FIGURE_DIR,
                              paste0("SuppFig_CoreGenes_", cl, "_log2FC.pdf"))
  )
}

# Venn of core genes across all three subtypes
pdf(file.path(FIGURE_DIR, "SuppFig_CoreGenes_allSubtypes_Venn.pdf"),
    width = 5, height = 5)
ggvenn(
  lapply(core_gene_list, function(x) x),
  fill_color  = unname(subtype_colours),
  stroke_size = 0.8, set_name_size = 4, text_size = 4
)
dev.off()
message("Core gene Venn (all subtypes) saved.")

# =============================================================================
# PART D – Supp. Fig. S5h: PCA of top 1,800 features coloured by subtype
# =============================================================================
message("Computing PCA for Supp. Fig. S5h …")

load(FILTDATA_PATH)   # → filtdata (gene + TE × all ALS cases)
mad_vals <- apply(as.matrix(filtdata), 1, mad)
mad_top  <- filtdata[names(sort(mad_vals, decreasing = TRUE))[1:1800], ]

# Restrict to ALS cases with cluster assignments
meta_cases <- meta_all %>%
  filter(subject_type == "case") %>%
  inner_join(cluster_info[, c("sample", "cluster")],
             by = c("Sample" = "sample"))

mad_top_cases <- mad_top[, meta_cases$Sample, drop = FALSE]

# Residualise technical covariates before PCA
design_pca <- model.matrix(
  ~ age_at_sample_date + sex
  + CD8T + Monocyte + NK + BCells + Neutrophil
  + all_PC1 + all_PC2 + all_PC3 + all_PC4
  + Batch + library_type,
  data = meta_cases[match(colnames(mad_top_cases), meta_cases$Sample), ]
)
resid_mat <- t(apply(mad_top_cases, 1, function(g) residuals(lm.fit(design_pca, g))))

pca_res <- prcomp(t(resid_mat), center = TRUE, scale. = TRUE)
pca_df  <- as.data.frame(pca_res$x[, 1:2]) %>%
  rownames_to_column("Sample") %>%
  left_join(cluster_info[, c("sample", "cluster")],
            by = c("Sample" = "sample")) %>%
  mutate(Subtype = factor(cluster, 1:3,
                           c("ALS-Blood-TE",
                             "ALS-Blood-Autophagy",
                             "ALS-Blood-Immune")))

var_exp <- summary(pca_res)$importance[2, 1:2] * 100

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, colour = Subtype)) +
  geom_point(size = 1.2, alpha = 0.75) +
  scale_colour_npg() +
  labs(x = sprintf("PC1 (%.1f%%)", var_exp[1]),
       y = sprintf("PC2 (%.1f%%)", var_exp[2])) +
  theme_classic(base_size = 13)

pdf(file.path(FIGURE_DIR, "SuppFig5h_PCA_by_subtype.pdf"), width = 5, height = 4)
print(p_pca)
dev.off()
message("Supp. Fig. S5h saved.")

message("\nDone. All outputs in: ", OUTPUT_DIR, " and ", FIGURE_DIR)
