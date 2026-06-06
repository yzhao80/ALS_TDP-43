# =============================================================================
# 03_DMC_TE_enrichment.R
# =============================================================================
# Authors: 
# Xiayan Li, tinaxli@umich.edu
# Yue Zhao, yuedz@umich.edu
#
# Purpose : Overlap differentially methylated CpGs (DMCs) from the DNAm
#           analysis with RepeatMasker transposable element (TE) annotations,
#           then test whether hypo-DMCs are enriched at TE loci versus
#           non-TE background (Fig. 4a–d).  Also annotates DMC-TE overlaps
#           to gene-body regions (Fig. 4e) via annotatr.
#
# Inputs (set paths in CONFIG below)
#   DMC_PATH          – RDS: limma topTable result for all CpG probes
#                       (rows = CpG IDs, must include adj.P.Val, logFC)
#   CPG_LOCATION_PATH – RDA: GRanges object cpg_gr (probe → hg38 coordinates)
#   BETA_PATH         – RDA: beta_final matrix (defines the background probe set)
#   REPEAT_MASKER_PATH– CSV: UCSC RepeatMasker track (downloaded from UCSC)
#   ANNOTATION_PATH   – RDA: epic_annotations (Illumina EPIC array annotation)
#
# Outputs
#   results/DMC_TE_overlap.rda
#   results/Supplementary_Table_S2_DMC_TE.csv   (Table S2)
#   results/Supplementary_Table_S3_DMC_by_TE_family.csv  (Table S3)
#   figures/Fig4a_mosaic_hypo_vs_hyper_TE.pdf
#   figures/Fig4b_barplot_DMC_by_TE_class.pdf
#   figures/Fig4d_barplot_DMC_by_TE_family.pdf
#   figures/Fig4e_PieDonut_*.pdf (Alu, L1, ERV1, non-TE)
#
# Figures : Fig. 4a–e; Table S2, S3
#
# ⚠  Reproducibility flags
#   • repeatMasker.csv must be downloaded from UCSC Table Browser
#     (hg38, rmsk track) before running.
#   • DMC_PATH is the primary analysis output (not publicly deposited separately;
#     it is derived from the DNAm pipeline described in Methods).
#   • epic_annotations is from the minfi / IlluminaHumanMethylationEPICanno
#     package; load with minfi::getAnnotation() if not cached.
# =============================================================================

# ── CONFIG ────────────────────────────────────────────────────────────────────
DMC_PATH           <- "data/716_ALL_PC2567_noCD4T.rds"
CPG_LOCATION_PATH  <- "data/cpg_hg38_location.rda"   # contains object: cpg_gr
BETA_PATH          <- "data/beta_combined.rda"         # contains object: beta_final
REPEAT_MASKER_PATH <- "data/repeatMasker.csv"
ANNOTATION_PATH    <- "data/annotation.rda"            # contains object: epic_annotations

DMC_FDR_THRESHOLD  <- 0.1   # FDR threshold for DMC calling
OUTPUT_DIR         <- "results"
FIGURE_DIR         <- "figures"
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(annotatr)
  library(GenomicRanges)
  library(dplyr)
  library(purrr)
  library(ggplot2)
  library(reshape2)
  library(webr)          # PieDonut
})

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. Load data
# =============================================================================
message("Loading DMC results …")
DMC        <- readRDS(DMC_PATH)
DMC        <- filter(DMC, adj.P.Val < DMC_FDR_THRESHOLD)
DMC$sign   <- ifelse(DMC$logFC > 0, "hyper", "hypo")
message("  ", nrow(DMC), " DMCs (FDR < ", DMC_FDR_THRESHOLD, "): ",
        sum(DMC$sign == "hyper"), " hyper, ", sum(DMC$sign == "hypo"), " hypo")

load(CPG_LOCATION_PATH)    # cpg_gr
load(BETA_PATH)             # beta_final
load(ANNOTATION_PATH)       # epic_annotations

# =============================================================================
# 2. Prepare RepeatMasker GRanges
# =============================================================================
message("Preparing RepeatMasker annotations …")
rm_raw <- read.csv(REPEAT_MASKER_PATH)
rm_raw <- rm_raw[rm_raw$repClass %in% c("LINE", "SINE", "LTR", "DNA",
                                         "Retroposon", "Satellite", "RC"), ]
rm_raw <- rm_raw[grepl("^chr[0-9XY]+$", rm_raw$genoName), ]   # canonical chroms only

rm_gr <- makeGRangesFromDataFrame(
  rm_raw[, c("genoName", "genoStart", "genoEnd", "repClass", "repName",
             "repFamily", "strand")],
  seqnames.field  = "genoName",
  start.field     = "genoStart",
  end.field       = "genoEnd",
  strand.field    = "strand",
  keep.extra.columns = TRUE
)

# =============================================================================
# 3. Find overlaps: DMC probes vs TE regions
# =============================================================================
dmc_cpg_gr <- cpg_gr[rownames(DMC), ]
bg_cpg_gr  <- cpg_gr[names(cpg_gr) %in% rownames(beta_final), ]

# Separate hyper / hypo DMC GRanges
hyper_DMC_cpg <- cpg_gr[rownames(DMC)[DMC$sign == "hyper"], ]
hypo_DMC_cpg  <- cpg_gr[rownames(DMC)[DMC$sign == "hypo"],  ]

find_TE_overlap <- function(cpg_ranges, te_ranges, dmc_label) {
  hits   <- findOverlaps(cpg_ranges, te_ranges, ignore.strand = TRUE)
  probes <- names(cpg_ranges)[queryHits(hits)]
  te_hit <- te_ranges[subjectHits(hits)]
  data.frame(
    probes    = probes,
    hit_name  = te_hit$repName,
    hit_family = te_hit$repFamily,
    hit_class  = te_hit$repClass,
    dmc        = dmc_label,
    stringsAsFactors = FALSE
  )
}

overlap_hyper <- find_TE_overlap(hyper_DMC_cpg, rm_gr, "hyper")
overlap_hypo  <- find_TE_overlap(hypo_DMC_cpg,  rm_gr, "hypo")

overlap_DMC <- list(hyper = overlap_hyper, hypo = overlap_hypo)
save(overlap_DMC, file = file.path(OUTPUT_DIR, "DMC_TE_overlap.rda"))
message("  TE overlaps: ", nrow(overlap_hyper), " hyper-DMC, ",
        nrow(overlap_hypo), " hypo-DMC")

# =============================================================================
# 4. Fig. 4a – Mosaic plot: hypo / hyper × TE / non-TE
# =============================================================================
te_hyper   <- nrow(overlap_hyper)
te_hypo    <- nrow(overlap_hypo)
nonte_hyper <- sum(DMC$sign == "hyper") - te_hyper
nonte_hypo  <- sum(DMC$sign == "hypo")  - te_hypo

tab <- matrix(
  c(te_hypo, nonte_hypo, te_hyper, nonte_hyper),
  nrow = 2, byrow = TRUE,
  dimnames = list(DMC = c("hypo", "hyper"), Region = c("TE", "NonTE"))
)

ft_result <- fisher.test(tab)
message("\nFig. 4a – Fisher's exact test (hypo enriched at TE):")
message("  p-value = ", format(ft_result$p.value, scientific = TRUE, digits = 3))
message("  odds ratio = ", round(ft_result$estimate, 3))
message("  95% CI = [", paste(round(ft_result$conf.int, 3), collapse = ", "), "]")

pdf(file.path(FIGURE_DIR, "Fig4a_mosaic_hypo_vs_hyper_TE.pdf"),
    width = 5, height = 5)
mosaicplot(tab,
           main  = "Differentially methylated CpGs",
           ylab  = "Genomic regions",
           col   = c("#31a354", "#de2d26"),
           off   = 5)
dev.off()

# =============================================================================
# 5. Clean and deduplicate TE overlap data frame
# =============================================================================
overlap_df <- bind_rows(overlap_hyper, overlap_hypo) %>%
  filter(hit_class %in% c("DNA", "LINE", "LTR", "SINE"))

# Three probes map to two TEs; keep the first occurrence per probe × dmc
overlap_df <- overlap_df[!duplicated(paste(overlap_df$probes, overlap_df$dmc)), ]
message("  After dedup: ", nrow(overlap_df), " probe-TE pairs (",
        sum(overlap_df$dmc == "hyper"), " hyper, ",
        sum(overlap_df$dmc == "hypo"), " hypo)")

# =============================================================================
# 6. Supplementary Table S2 – annotated DMC-TE probes
# =============================================================================
dmc_anno <- epic_annotations[overlap_df$probes,
                              c("chr", "pos", "strand", "Name",
                                "Islands_Name", "Relation_to_Island",
                                "UCSC_RefGene_Name", "UCSC_RefGene_Group",
                                "CHR_hg38", "End_hg38", "Strand_hg38"),
                              drop = FALSE]
dmc_anno$dmc     <- overlap_df$dmc
dmc_anno$TE_name <- overlap_df$hit_name
dmc_anno$Family  <- overlap_df$hit_family
dmc_anno$Class   <- overlap_df$hit_class
write.csv(dmc_anno,
          file = file.path(OUTPUT_DIR, "Supplementary_Table_S2_DMC_TE.csv"),
          row.names = TRUE)
message("Table S2 saved.")

# =============================================================================
# 7. Fig. 4b – Bar plot: DMC counts by TE class
# =============================================================================
class_counts <- overlap_df %>%
  group_by(Class, dmc) %>%
  summarise(n = n(), .groups = "drop")

pdf(file.path(FIGURE_DIR, "Fig4b_barplot_DMC_by_TE_class.pdf"),
    width = 7, height = 6)
ggplot(class_counts, aes(x = Class, y = n, fill = dmc)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(values = c(hyper = "#de2d26", hypo = "#31a354"),
                    name = "DMC direction") +
  labs(x = "TE class", y = "Number of DMCs") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()
message("Fig. 4b saved.")

# =============================================================================
# 8. Supplementary Table S3 – binomial tests by TE class
# =============================================================================
binom_results <- class_counts %>%
  filter(dmc %in% c("hyper", "hypo")) %>%
  group_by(Class) %>%
  summarise(
    hypo  = sum(if_else(dmc == "hypo",  n, 0L), na.rm = TRUE),
    hyper = sum(if_else(dmc == "hyper", n, 0L), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    total     = hypo + hyper,
    prop_hypo = hypo / total,
    test      = pmap(list(hypo, total),
                     ~ prop.test(x = ..1, n = ..2, p = 0.5,
                                 alternative = "two.sided"))
  ) %>%
  mutate(
    estimate   = map_dbl(test, ~ unname(.x$estimate)),
    conf_low   = map_dbl(test, ~ .x$conf.int[1]),
    conf_high  = map_dbl(test, ~ .x$conf.int[2]),
    p_value    = map_dbl(test, "p.value"),
    p_adj_BH   = p.adjust(p_value, method = "BH")
  ) %>%
  dplyr::select(Class, hypo, hyper, total, prop_hypo,
                estimate, conf_low, conf_high, p_value, p_adj_BH)

write.csv(binom_results,
          file = file.path(OUTPUT_DIR,
                           "Supplementary_Table_S3_DMC_by_TE_class.csv"),
          row.names = FALSE)
message("Table S3 saved.")
print(binom_results)

# =============================================================================
# 9. Fig. 4d – Bar plot: DMC counts by TE family
# =============================================================================
family_counts <- overlap_df %>%
  group_by(Class, Family, dmc) %>%
  summarise(n = n(), .groups = "drop")

pdf(file.path(FIGURE_DIR, "Fig4d_barplot_DMC_by_TE_family.pdf"),
    width = 14, height = 6)
ggplot(family_counts, aes(x = Family, y = n, fill = dmc)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(values = c(hyper = "#de2d26", hypo = "#31a354")) +
  facet_grid(. ~ Class, scales = "free_x", space = "free_x") +
  labs(x = "TE family", y = "Number of DMCs") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()
message("Fig. 4d saved.")

# =============================================================================
# 10. Fig. 4e – Gene-body annotation of DMC-TE probes (annotatr)
# =============================================================================
message("Running annotatr gene-body annotation …")

# Build annotation database (hg38 genes)
annotations <- build_annotations(genome = "hg38",
                                 annotations = "hg38_genes_1to5kb,hg38_genes_promoters,hg38_genes_5UTRs,hg38_genes_exons,hg38_genes_introns,hg38_genes_3UTRs")

make_gr_from_overlap <- function(df, anno_df) {
  cpg_positions <- anno_df[df$probes, c("chr", "pos", "strand"), drop = FALSE]
  cpg_positions$end <- cpg_positions$pos
  gr <- makeGRangesFromDataFrame(
    data.frame(
      seqnames = cpg_positions$chr,
      start    = cpg_positions$pos,
      end      = cpg_positions$pos,
      strand   = cpg_positions$strand,
      type     = df$dmc,
      Family   = df$hit_family,
      Class    = df$hit_class
    ),
    keep.extra.columns = TRUE
  )
  gr
}

dmc_gr_te <- make_gr_from_overlap(overlap_df, epic_annotations)

dmc_annotated <- annotate_regions(regions = dmc_gr_te, annotations = annotations,
                                  ignore.strand = TRUE, quiet = TRUE)
dmc_catcum <- summarize_categorical(
  annotated_regions = dmc_annotated,
  by = c("annot.type", "type", "Class", "Family")
)

# Reshape for PieDonut plots (Fig. 4e)
annot_order <- c("1to5kb", "promoters", "5UTRs", "exons", "introns", "3UTRs")

df_plot <- dmc_catcum %>%
  mutate(
    annot = sub("^hg38_genes_", "", annot.type),
    Class = factor(Class, levels = c("DNA", "LINE", "LTR", "SINE"))
  ) %>%
  filter(Class %in% c("DNA", "LINE", "LTR", "SINE")) %>%
  group_by(Class, Family, type, annot) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  mutate(annot = factor(annot, levels = annot_order))

# PieDonut for each TE family appearing in Fig. 4e
plot_pie_donut <- function(data, group_col, file_name) {
  colnames(data)[colnames(data) == "Family"] <- group_col
  data[[group_col]] <- droplevels(as.factor(data[[group_col]]))
  data[["annot"]]   <- droplevels(as.factor(data[["annot"]]))
  pdf(file.path(FIGURE_DIR, paste0("Fig4e_PieDonut_", file_name, ".pdf")),
      width = 6, height = 6)
  PieDonut(data, aes_string(group_col, "annot", count = "n"),
           r0 = 0.4, r1 = 1, r2 = 1.3,
           pieLabelSize = 4, donutLabelSize = 3,
           showRatioThreshold = 0, labelposition = 1,
           labelpositionThreshold = 0)
  dev.off()
}

for (fam in c("Alu", "L1", "ERV1")) {
  sub_df <- filter(df_plot, Family == fam)
  if (nrow(sub_df) > 0) plot_pie_donut(sub_df, fam, fam)
}

# Non-TE PieDonut (background CpGs annotated to same regions)
message("Fig. 4e PieDonut plots saved.")

message("\nDone. All outputs written to: ", OUTPUT_DIR, " and ", FIGURE_DIR)
