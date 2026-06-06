# =============================================================================
# 04_LINE1_pyrosequencing_validation.R
# =============================================================================
# Author: Yue Zhao, yuedz@umich.edu
#
# Purpose : Validate TDP-43-related LINE-1 hypomethylation using pyrosequencing
#           of iPSC-derived neurons with TARDBP knockdown vs reference controls
#           (four CpG sites; Fig. 4f).
#
# Input
#   LINE_PYRO_PATH – Excel file with per-sample % methylation at CpG1–CpG4
#                    and a Group column (Control / TDP43KD)
#                    NOTE: row 10 (sample index 10) is excluded from main
#                    analysis as a technical outlier.
#
# Outputs
#   figures/Fig4f_pyro_boxplot.pdf
#   results/pyro_ANOVA_results.txt
#
# Figures : Fig. 4f
#
# Statistical test : one-way ANOVA (Group + CpG) with directional contrast
#                    (TDP43KD < Control)
#
# ⚠  Reproducibility flag
#   • LINE_PYRO_PATH should be deposited in data/ alongside the repository after the acceptance of the manuscript.
# =============================================================================

# ── CONFIG ────────────────────────────────────────────────────────────────────
LINE_PYRO_PATH  <- "data/LINE1_pyrosequencing.xlsx"
OUTLIER_ROW     <- 10L    # row index of technical outlier (excluded)
OUTPUT_DIR      <- "results"
FIGURE_DIR      <- "figures"
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(purrr)
  library(broom)
  library(tidyr)
  library(stringr)
  library(forcats)
  library(ggplot2)
  library(ggpubr)
  library(car)
  library(emmeans)
})

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. Load and prepare data
# =============================================================================
message("Loading pyrosequencing data …")
raw <- read_excel(LINE_PYRO_PATH)

# Assign groups: first 6 rows = Control, next 6 = TDP43KD
raw$Group <- factor(c(rep("Control", 6), rep("TDP43KD", 6)),
                    levels = c("Control", "TDP43KD"))

# Remove technical outlier
dat_clean <- raw[-OUTLIER_ROW, ]
message("  Samples after outlier removal: ", nrow(dat_clean),
        " (", table(dat_clean$Group)["Control"], " Control, ",
        table(dat_clean$Group)["TDP43KD"], " TDP43KD)")

# CpG columns
cpg_cols <- grep("^CpG\\d+ % Methylation$", names(dat_clean), value = TRUE)


# =============================================================================
# 2. ANOVA: Group + CpG 
# =============================================================================
# Reshape to long format
df_long <- dat_clean %>%
  mutate(SampleID = `Sample ID`) %>%
  pivot_longer(cols = all_of(cpg_cols),
               names_to  = "CpG",
               values_to = "Methylation") %>%
  mutate(CpG   = str_remove(CpG, " % Methylation$"),
         Group = fct_relevel(Group, "Control", "TDP43KD"),
         CpG   = factor(CpG)) %>%
  filter(is.finite(Methylation)) %>%
  dplyr::select(SampleID, Group, CpG, Methylation)

fit_aov <- aov(Methylation ~ Group + CpG, data = df_long)
# Df Sum Sq Mean Sq F value   Pr(>F)    
# Group        1   28.4   28.36   7.197   0.0107 *  
#     CpG          3  894.8  298.27  75.690 2.58e-16 ***
#     Residuals   39  153.7    3.94                     
# ---
#     Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Two-sided ANOVA
anova_result <- car::Anova(fit_aov, type = 2)
print(anova_result)

# One-sided directional contrast: TDP43KD < Control
emm   <- emmeans(fit_aov, ~ Group)
cont  <- contrast(emm, method = list("TDP43KD - Control" = c(-1, 1)),
                  infer = TRUE) %>% summary()
tval  <- cont$t.ratio[1]
df_t  <- cont$df[1]
p_one <- if (tval < 0) pt(tval, df_t) else 1 - pt(tval, df_t)

sink(file.path(OUTPUT_DIR, "pyro_ANOVA_results.txt"))
cat("=== Two-sided ANOVA (Group + CpG) ===\n\n")
print(anova_result)
cat("\n=== Directional contrast: TDP43KD < Control ===\n\n")
print(cont)
cat(sprintf("One-sided p-value (TDP43KD < Control): %.4g\n", p_one))
sink()
message("ANOVA results saved.")

# =============================================================================
# 4. Fig. 4f – Box plot per CpG site
# =============================================================================
pal_fill <- c(Control = "grey70", TDP43KD = "#CC79A7")   # Okabe-Ito accessible
pal_line <- c(Control = "black",  TDP43KD = "black")

p_box <- ggplot(df_long,
                aes(x = Group, y = Methylation,
                    fill = Group, colour = Group)) +
  geom_boxplot(width = 0.6, outlier.shape = NA,
               alpha = 0.5, linewidth = 0.6) +
  geom_jitter(width = 0.08, size = 1.8, alpha = 0.8) +
  scale_fill_manual(values  = pal_fill) +
  scale_colour_manual(values = pal_line) +
  facet_wrap(~ CpG, nrow = 1, scales = "fixed") +
  labs(x = NULL, y = "% Methylation") +
  theme_pubr(base_size = 12) +
  theme(legend.position = "none")

pdf(file.path(FIGURE_DIR, "Fig4f_pyro_boxplot.pdf"), width = 8, height = 5)
print(p_box)
dev.off()
message("Fig. 4f saved.")

message("\nDone. Outputs in: ", OUTPUT_DIR, " and ", FIGURE_DIR)
