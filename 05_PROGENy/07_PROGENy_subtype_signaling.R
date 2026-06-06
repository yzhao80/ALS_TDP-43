# =============================================================================
# 07_PROGENy_subtype_signaling.R
# =============================================================================
#
# Author: Yue Zhao, yuedz@umich.edu
#
# Purpose : Infer signaling pathway activity for each ALS blood subtype using
#           PROGENy (Perturbation-RespOnsive GENes), applied to the t-statistic
#           vector from each subtype's one-vs-rest DEG analysis.
#
# Method  : decoupleR::run_wmean() with 1,000 permutations on the PROGENy
#           human model (top 100 genes per pathway).
#
# Inputs
#   DEG_LIST_PATH – RDA: list of limma topTable data frames per subtype;
#                   object name: deg_list
#                   (alternatively re-uses deg_list from script 06)
#
# Outputs
#   results/PROGENy_subtype{1,2,3}.csv
#   figures/Fig5e_PROGENy_subtype{1,2,3}.pdf
#
# Figures : Fig. 5e
#
# Reference
#   Schubert M et al. (2018) Nat Commun 9:20.
#   https://doi.org/10.1038/s41467-017-02391-6
# =============================================================================

# ── CONFIG ────────────────────────────────────────────────────────────────────
# If deg_list is already in the environment from script 06, set DEG_LIST_PATH
# to NULL; otherwise point to an RDA with the deg_list object.
DEG_LIST_PATH <- "results/deg_list_subtype.rda"   # or NULL

LFC_CUTOFF    <- 0.1
FDR_CUTOFF    <- 0.01
PROGENY_TOP   <- 100L   # number of genes per pathway in PROGENy model
N_PERMS       <- 1000L  # permutations for wmean significance

OUTPUT_DIR    <- "results"
FIGURE_DIR    <- "figures"
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(decoupleR)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ggplot2)
  library(purrr)
})

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. Load DEG list
# =============================================================================
if (!is.null(DEG_LIST_PATH) && file.exists(DEG_LIST_PATH)) {
  load(DEG_LIST_PATH)   # → deg_list
} else if (!exists("deg_list")) {
  stop("deg_list not found. Run script 06 first or set DEG_LIST_PATH.")
}

# =============================================================================
# 2. Helper functions
# =============================================================================

# Label DEGs by direction
label_degs <- function(df, lfc = LFC_CUTOFF, fdr = FDR_CUTOFF) {
  df$diffexpressed <- "NO"
  df$diffexpressed[df$logFC >  lfc & df$adj.P.Val < fdr] <- "UP"
  df$diffexpressed[df$logFC < -lfc & df$adj.P.Val < fdr] <- "DOWN"
  df
}

# Convert DEG table to gene × t-stat matrix (deduplicated)
deg_to_matrix <- function(df, gene_col = "gene_symbol", stat_col = "t") {
  df %>%
    dplyr::select(all_of(c(gene_col, stat_col))) %>%
    drop_na() %>%
    group_by(.data[[gene_col]]) %>%
    slice_max(abs(.data[[stat_col]]), n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    column_to_rownames(gene_col) %>%
    as.matrix()
}

# Run PROGENy for one DEG table and return norm_wmean results with significance
run_progeny <- function(df, net, times = N_PERMS, minsize = 5) {
  mat <- deg_to_matrix(df)
  res <- run_wmean(
    mat      = mat,
    net      = net,
    .source  = "source",
    .target  = "target",
    .mor     = "weight",
    times    = times,
    minsize  = minsize
  )
  res %>%
    filter(statistic == "norm_wmean") %>%
    mutate(
      p.signif = case_when(
        p_value < 0.003 ~ "**",
        p_value < 0.01  ~ "**",
        p_value < 0.05  ~ "*",
        p_value < 0.15  ~ ".",
        TRUE            ~ ""
      )
    )
}

# Bar plot of PROGENy scores
plot_progeny <- function(tbl, title = "Signaling Pathways") {
  tbl <- tbl %>%
    mutate(
      source = factor(source, levels = source[order(score)]),
      lab_y  = ifelse(score >= 0, score + 0.5, score - 0.5)
    )

  ggplot(tbl, aes(x = source, y = score)) +
    geom_col(aes(fill = score)) +
    geom_text(aes(y = lab_y, label = p.signif),
              vjust = ifelse(tbl$score >= 0, 0, 1), size = 4) +
    scale_fill_gradient2(low  = "darkblue", mid = "whitesmoke",
                         high = "indianred", midpoint = 0) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x    = element_text(angle = 90, hjust = 1),
      legend.position = "none",
      plot.title     = element_text(hjust = 0.5),
      panel.grid     = element_blank()
    ) +
    labs(title = title, x = "", y = "Normalised enrichment")
}

# =============================================================================
# 3. Fetch PROGENy network (human, top 100 genes per pathway)
# =============================================================================
message("Fetching PROGENy network …")
net_progeny <- get_progeny(organism = "human", top = PROGENY_TOP)

# =============================================================================
# 4. Run PROGENy for each subtype
# =============================================================================
subtype_labels <- c(
  cluster1_vs_rest = "ALS-Blood-TE",
  cluster2_vs_rest = "ALS-Blood-Autophagy",
  cluster3_vs_rest = "ALS-Blood-Immune"
)

message("Running PROGENy (", N_PERMS, " permutations per subtype) …")
progeny_results <- lapply(names(deg_list), function(nm) {
  df  <- label_degs(deg_list[[nm]])
  res <- run_progeny(df, net_progeny)
  res$subtype <- subtype_labels[[nm]]
  message("  ", nm, " done (", table(df$diffexpressed)["UP"], " up / ",
          table(df$diffexpressed)["DOWN"], " down DEGs)")
  res
})
names(progeny_results) <- names(deg_list)

# =============================================================================
# 5. Save results and plots
# =============================================================================
for (nm in names(progeny_results)) {
  label <- subtype_labels[[nm]]
  short <- gsub("_vs_rest", "", nm)

  # CSV
  write.csv(progeny_results[[nm]],
            file.path(OUTPUT_DIR, paste0("PROGENy_", short, ".csv")),
            row.names = FALSE)

  # PDF
  pdf_path <- file.path(FIGURE_DIR, paste0("Fig5e_PROGENy_", short, ".pdf"))
  pdf(pdf_path, width = 6, height = 4)
  print(plot_progeny(progeny_results[[nm]], title = paste0("PROGENy: ", label)))
  dev.off()
  message("  Saved: ", pdf_path)
}

message("\nDone. PROGENy results in: ", OUTPUT_DIR)
