# =============================================================================
# matrix_pc_utils.R
# =============================================================================
# Purpose : Utility functions for two-step matrix PC generation used across
#           the ALS TDP-43 analysis pipeline.
#
# Key functions
#   runElbow()             – select optimal number of PCs by elbow method
#   convert_categorical_col_2_numeric() – encode factor columns as 0/1
#   plot_cor_matrix()      – heatmap of a correlation / p-value matrix
#   generate_matrix_PCs()  – full two-step pipeline: residualise → PCA →
#                            select non-confounding PCs
#
# Usage
#   source("utils/matrix_pc_utils.R")
#
# Reference
#   Zhou HJ (2022). Capturing hidden covariates with linear factor models.
#   https://doi.org/10.7302/3772
#
# Figures   : shared utility (not plotted directly); supports Figs 2
# =============================================================================

suppressPackageStartupMessages({
  library(parallel)
  library(dplyr)
  library(RColorBrewer)
  library(pheatmap)
})

# -----------------------------------------------------------------------------
# runElbow
# -----------------------------------------------------------------------------
# Select the number of PCs by maximising the perpendicular distance from each
# point on the scree curve to the diagonal line connecting the first and last
# points (the "elbow" heuristic).
#
# Args:
#   X            – data matrix (observations × features); ignored when
#                  prcompResult is supplied
#   prcompResult – a prcomp object; preferred input (faster)
#   max_PCs      – maximum number of PCs to consider (default: all)
#
# Returns: integer, the chosen number of PCs
# -----------------------------------------------------------------------------
runElbow <- function(X = NULL, prcompResult = NULL, max_PCs = NULL) {

  if (is.null(prcompResult)) {
    if (is.null(X)) stop("Provide X or prcompResult.")
    message("Running PCA …")
    prcompResult <- prcomp(X, center = TRUE, scale. = TRUE)
  } else {
    if (!inherits(prcompResult, "prcomp"))
      stop("prcompResult must be a prcomp object.")
  }

  if (is.null(max_PCs)) max_PCs <- ncol(prcompResult$x)

  importance  <- summary(prcompResult)$importance[, 1:max_PCs]
  x <- seq_len(ncol(importance))
  y <- importance[2, ]          # proportion of variance explained

  # Perpendicular distance from point (x0, y0) to the line (x1,y1)–(x2,y2)
  x1 <- x[1];     y1 <- y[1]
  x2 <- x[length(x)]; y2 <- y[length(y)]

  denom <- sqrt((x2 - x1)^2 + (y2 - y1)^2)
  numer <- abs((x2 - x1) * (y1 - y) - (x1 - x) * (y2 - y1))
  distances <- numer / denom

  n_pcs <- which.max(distances)
  names(n_pcs) <- NULL
  n_pcs
}

# -----------------------------------------------------------------------------
# convert_categorical_col_2_numeric
# -----------------------------------------------------------------------------
# Convert every factor column in a data frame to integer (0-based).
# Used internally before lm.fit() which requires a numeric matrix.
# -----------------------------------------------------------------------------
convert_categorical_col_2_numeric <- function(df) {
  for (col in colnames(df)) {
    if (is.factor(df[[col]])) df[[col]] <- as.numeric(df[[col]]) - 1L
  }
  df
}

# -----------------------------------------------------------------------------
# plot_cor_matrix
# -----------------------------------------------------------------------------
# Save a heatmap of a p-value (or correlation) matrix to a PNG file, with a
# colour scale that highlights values below 0.05.
#
# Args:
#   plots_dir   – output directory (must end with "/")
#   cor_matrix  – numeric matrix to display
#   method_name – filename suffix (e.g. "PCA_M1_kruskal_wallis")
# -----------------------------------------------------------------------------
plot_cor_matrix <- function(plots_dir, cor_matrix, method_name) {
  value_range     <- range(cor_matrix, na.rm = TRUE)
  gradient_colors <- colorRampPalette(brewer.pal(7, "RdYlBu"))(100)
  special_colors  <- c("darkred", "red")
  combined_colors <- c(special_colors, gradient_colors)
  breaks <- c(
    min(value_range), 0.01, 0.04999999,
    seq(0.05, max(value_range), length.out = length(gradient_colors) + 1)
  )
  png(file.path(plots_dir, paste0(method_name, "_cor_heatmap.png")))
  pheatmap(
    cor_matrix,
    cluster_rows   = FALSE,
    cluster_cols   = FALSE,
    color          = combined_colors,
    breaks         = breaks,
    main           = paste0("Correlation heatmap: ", method_name),
    display_numbers = TRUE,
    number_color   = "black"
  )
  dev.off()
}

# -----------------------------------------------------------------------------
# generate_matrix_PCs
# -----------------------------------------------------------------------------
# Two-step pipeline that:
#   Step 1 (M1) – residualise logCPM against main variable (and optionally
#                 biological) covariates, then run PCA on the residuals.
#   Step 2       – filter PCs that correlate with the main variable
#                 of interest by (i) Kruskal-Wallis and (ii) logistic
#                 regression (LR) with all other covariates.
#
# Args:
#   logCPM         – gene × sample log2CPM matrix
#   group          – biological variable vector (factor for case-control)
#   bio_covariates – data frame of biological covariates (age, sex, …)
#   tech_covariates – data frame of technical covariates (batch, RIN, …)
#   diff_mode      – if TRUE use group for KW filtering; default TRUE
#   cell_props     – optional data frame of cell-type proportions
#   parallel_cores – integer; use mclapply if provided
#   generate_plots – save diagnostic PNGs to plots_dir
#   plots_dir      – directory for diagnostic plots
#   elbow_max_n_PCs – cap for elbow selection (default: all PCs)
#   LR             – perform logistic/linear regression PC selection
#   output_all_PCs – if TRUE return list(PCs=…, selected_PCs=…)
#
# Returns: data frame of selected PCs (rows = samples), or a list when
#          output_all_PCs = TRUE
# -----------------------------------------------------------------------------
generate_matrix_PCs <- function(
    logCPM,
    group           = NA,
    bio_covariates,
    tech_covariates,
    diff_mode       = TRUE,
    cell_props      = NULL,
    parallel_cores  = NULL,
    generate_plots  = FALSE,
    plots_dir       = "",
    elbow_max_n_PCs = NULL,
    LR              = TRUE,
    output_all_PCs  = FALSE
) {

  if (is.null(elbow_max_n_PCs)) elbow_max_n_PCs <- ncol(logCPM)

  # ── Encode covariates ──────────────────────────────────────────────────────
  bio_covariates_mm    <- model.matrix(~., data = bio_covariates)[, -1, drop = FALSE]
  tech_covariates_num  <- convert_categorical_col_2_numeric(tech_covariates)

  if (is.factor(group)) {
    group_numeric <- as.numeric(group) - 1L
  } else if (anyNA(group)) {
    group_numeric <- NA
  } else {
    group_numeric <- group
  }
  names(group_numeric) <- names(group)
  group_numeric <- as.data.frame(group_numeric)

  # ── Build covariate model matrix ──────────────────────────────────────────
  if (anyNA(group)) {
    cov.mod <- bio_covariates_mm
  } else {
    cov.mod <- merge(group_numeric, bio_covariates_mm, by = "row.names")
    rownames(cov.mod) <- cov.mod$Row.names
    cov.mod <- model.matrix(~., data = cov.mod[, -1, drop = FALSE])
  }
  cov.mod <- cov.mod[match(colnames(logCPM), rownames(cov.mod)), , drop = FALSE]

  # ── Handle NAs ────────────────────────────────────────────────────────────
  if (anyNA(logCPM))  { message("NAs in logCPM → replaced with 0"); logCPM[is.na(logCPM)] <- 0 }
  if (anyNA(cov.mod)) { message("NAs in cov.mod → replaced with 0"); cov.mod[is.na(cov.mod)] <- 0 }

  cov.mod <- as.matrix(cov.mod)
  logCPM  <- as.matrix(logCPM)

  # ── Step 1: residualise (M1) ───────────────────────────────────────────────
  m1_cache <- file.path(plots_dir, "M1.rds")
  if (file.exists(m1_cache)) {
    message("Loading cached M1 residuals from ", m1_cache)
    M1 <- readRDS(m1_cache)
  } else {
    message("Computing M1 residuals …")
    if (is.null(parallel_cores)) {
      M1 <- lapply(rownames(logCPM), function(gene) {
        tryCatch(residuals(lm.fit(cov.mod, logCPM[gene, ])),
                 error = function(e) { message("Error in gene: ", gene); stop(e) })
      }) %>% do.call(rbind, .)
    } else {
      M1 <- mclapply(rownames(logCPM), function(gene) {
        residuals(lm.fit(cov.mod, logCPM[gene, ]))
      }, mc.cores = parallel_cores) %>% do.call(rbind, .)
    }
    rownames(M1) <- rownames(logCPM)
    saveRDS(M1, m1_cache)
  }

  # ── PCA on residuals ───────────────────────────────────────────────────────
  pca_M1     <- prcomp(t(M1), center = TRUE, scale. = TRUE)
  knee_pc    <- runElbow(prcompResult = pca_M1, max_PCs = elbow_max_n_PCs)
  message("Elbow PC selection: ", knee_pc, " PCs retained")

  if (generate_plots) {
    png(file.path(plots_dir, "PCA_M1_screeplot.png"))
    stats::screeplot(pca_M1, type = "lines", npcs = 20,
                     main = paste0("Scree plot (elbow = PC", knee_pc, ")"))
    abline(v = knee_pc, col = "red", lty = 2)
    dev.off()
  }
  pca_M1 <- pca_M1$x[, 1:knee_pc, drop = FALSE]

  # Remove intercept column from cov.mod if present
  if ("(Intercept)" %in% colnames(cov.mod)) cov.mod <- cov.mod[, -1, drop = FALSE]

  # ── Kruskal-Wallis: identify PCs associated with group ────────────────────
  if (diff_mode && !all(is.na(group))) {
    gn <- group_numeric[rownames(pca_M1), , drop = TRUE]
    names(gn) <- rownames(pca_M1)
    kruskal_wallis_bio <- apply(pca_M1, 2, function(pc)
      kruskal.test(pc ~ gn)$p.value) %>%
      as.data.frame() %>% t()
    colnames(kruskal_wallis_bio) <- colnames(pca_M1)
  } else {
    kruskal_wallis_bio <- apply(pca_M1, 2, function(pc) {
      apply(cov.mod, 2, function(cov) kruskal.test(pc ~ cov)$p.value)
    })
  }

  # ── Optional: diagnostic plots ─────────────────────────────────────────────
  if (generate_plots) {
    cov_full <- merge(cov.mod, tech_covariates_num, by = "row.names")
    rownames(cov_full) <- cov_full$Row.names; cov_full$Row.names <- NULL
    cov_full <- cov_full[rownames(pca_M1), , drop = FALSE]

    kw_full <- apply(pca_M1, 2, function(pc) {
      apply(cov_full, 2, function(cov) kruskal.test(pc ~ cov)$p.value)
    })
    plot_cor_matrix(plots_dir, kw_full, "PCA_M1_kruskal_wallis")

    pb_full <- apply(pca_M1, 2, function(pc) {
      apply(cov_full, 2, function(cov)
        cor.test(pc, as.numeric(cov), method = "pearson")$p.value)
    })
    plot_cor_matrix(plots_dir, pb_full, "PCA_M1_pearson")
  }

  # ── Rebuild full cov.mod for LR step ──────────────────────────────────────
  PCs_colnames <- paste0("PC", seq_len(knee_pc))

  if (!anyNA(group) || is.numeric(group)) {
    cov.mod <- merge(data.frame(group = group_numeric), bio_covariates_mm,
                     by = "row.names") %>%
      merge(tech_covariates_num, by.x = "Row.names", by.y = "row.names") %>%
      merge(pca_M1, by.x = "Row.names", by.y = "row.names")
    rownames(cov.mod) <- cov.mod$Row.names; cov.mod$Row.names <- NULL
  } else {
    cov.mod <- merge(bio_covariates_mm, tech_covariates_num,
                     by.x = "row.names", by.y = "row.names") %>%
      merge(pca_M1, by.x = "Row.names", by.y = "row.names")
    rownames(cov.mod) <- cov.mod$Row.names; cov.mod$Row.names <- NULL
  }

  if (!is.null(cell_props)) {
    cov.mod <- merge(cov.mod, cell_props, by = "row.names")
    rownames(cov.mod) <- cov.mod$Row.names; cov.mod$Row.names <- NULL
  }
  cov.mod <- as.data.frame(lapply(cov.mod, as.numeric))

  # ── Optional LR selection ──────────────────────────────────────────────────
  result <- NULL
  if (is.factor(group) && LR) {
    result <- lapply(PCs_colnames, function(pc) {
      f <- as.formula(paste0(
        "group ~ ", pc, " + ",
        paste(colnames(bio_covariates_mm), collapse = "+"), " + ",
        paste(colnames(tech_covariates_num), collapse = "+"),
        if (!is.null(cell_props)) paste0(" + ", paste(colnames(cell_props), collapse = "+")) else ""
      ))
      coef(summary(glm(f, data = cov.mod, family = binomial)))[, "Pr(>|z|)"]
    }) %>% do.call(rbind, .) %>% as.data.frame()
    result[, 2] <- p.adjust(result[, 2], method = "BH")
    colnames(result)[2] <- "PC"
    rownames(result) <- PCs_colnames

  } else if (LR && !anyNA(group)) {
    message("LR: treating group as continuous")
    result <- lapply(PCs_colnames, function(pc) {
      cov.mod$group_log <- log(as.numeric(cov.mod$group) + 2)
      f <- as.formula(paste0(
        "group_log ~ ", pc, " + ",
        paste(colnames(bio_covariates_mm), collapse = "+"), " + ",
        paste(colnames(tech_covariates_num), collapse = "+"), " + ",
        paste(colnames(cell_props), collapse = "+")
      ))
      coef(summary(lm(f, data = cov.mod)))[, "Pr(>|t|)"]
    }) %>% do.call(rbind, .) %>% as.data.frame()
    result[, 2] <- p.adjust(result[, 2], method = "BH")
    colnames(result)[2] <- "PC"
    rownames(result) <- PCs_colnames
  }

  if (generate_plots && LR && !is.null(result))
    plot_cor_matrix(plots_dir, result, "PCA_M1_LR")

  # Remove M1 cache to save disk space
  if (file.exists(m1_cache)) file.remove(m1_cache)

  # ── Select PCs that do NOT associate with group (KW) ──────────────────────
  selected_PCs <- names(which(colSums(kruskal_wallis_bio < 0.05) == 0))

  if (LR && !anyNA(group) && !is.null(result)) {
    lr_keep    <- rownames(result)[result[, 2] > 0.05]
    selected_PCs <- intersect(selected_PCs, lr_keep)
    message("PCs retained after LR filter: ", paste(lr_keep, collapse = ", "))
  }
  message("Final selected PCs: ", paste(selected_PCs, collapse = ", "))

  # ── Return ─────────────────────────────────────────────────────────────────
  if (output_all_PCs) {
    return(list(PCs = pca_M1, selected_PCs = selected_PCs))
  }
  out <- pca_M1[, selected_PCs, drop = FALSE] %>% as.data.frame()
  rownames(out) <- rownames(pca_M1)
  colnames(out) <- selected_PCs
  out
}
