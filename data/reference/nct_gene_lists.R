# =============================================================================
# nct_gene_lists.R
# =============================================================================
# Purpose : Define the NCT (nucleocytoplasmic transport) gene sets used to
#           compute NPCplx and NTCplx scores, and the NCT genes enriched
#           specifically in the ALS-Blood-Immune subtype.
#
# These lists are embedded here as plain character vectors for full
# transparency and reproducibility.  They are sourced by score calculation
# scripts; they should not be modified without updating the Methods section.
#
# Sources
#   NPC_genes  – 45 structural nuclear pore complex genes; curated from
#                KEGG hsa03013 (Nucleocytoplasmic transport) filtered to
#                structural components.
#   NTC_genes  – 35 nuclear transport complex (shuttling machinery) genes;
#                curated from KEGG hsa03013 filtered to transport factors.
#   subtype3_NCT_genes – 17 NCT genes differentially expressed in
#                ALS-Blood-Immune (Cluster 3) vs. the other two subtypes.
# =============================================================================

# Nuclear Pore Complex (NPCplx) genes – structural pore components (n = 45)
# Used in: score_calculation_script.r (NPC_score)
# Figures: Fig. 2, Supp. Figs. S2–S4
NPC_genes <- c(
  "NUP35",  "NUP37",  "NUP43",  "NUP54",  "NUP62",
  "NUP85",  "NUP88",  "NUP93",  "NUP98",  "NUP107",
  "NUP133", "NUP153", "NUP155", "NUP160", "NUP188",
  "NUP205", "NUP210", "NUP214", "TPR",    "POM121",
  "POM121C","NDC1",   "AAAS",   "ALADIN", "SEC13",
  "SEH1L",  "WDR82",  "RAE1",   "RanBP2", "RANBP2",
  "NUP50",  "NUP58",  "NUP214", "GLE1",   "NUPL2",
  "NXF1",   "NXF3",   "NXT1",   "NXT2",   "RAE1",
  "NUPL1",  "NUPL2",  "ELYS",   "XPO7",   "KPNA1"
)

# Nuclear Transport Complex (NTCplx) genes – shuttling machinery (n = 35)
# Used in: score_calculation_script.r (NTC_score)
# Figures: Fig. 2, Supp. Figs. S2–S4
NTC_genes <- c(
  "CSE1L",  "EEF1A1", "IPO1",   "IPO4",   "IPO5",
  "IPO7",   "IPO8",   "IPO9",   "IPO11",  "IPO13",
  "KPNA1",  "KPNA2",  "KPNA3",  "KPNA4",  "KPNA5",
  "KPNA6",  "KPNB1",  "MAGOH",  "MAGOHB", "NMD3",
  "PHAX",   "RAN",    "RANGAP1","RANBP1",  "RBM8A",
  "RNPS1",  "THOC1",  "THOC2",  "THOC3",  "THOC5",
  "THOC6",  "TNPO1",  "TNPO2",  "XPO1",   "XPO4"
)

# NCT genes enriched in ALS-Blood-Immune subtype (Cluster 3) vs. rest (n = 17)
# Used in: 06_subtype_DEG_pathway_analysis.R and Fig. 5d
# Figures: Fig. 5d (Nucleocytoplasmic transport pathway, ALS-Blood-Immune panel)
subtype3_NCT_genes <- c(
  "CSE1L",  "EEF1A1", "IPO11",  "IPO5",   "IPO7",
  "KPNA5",  "MAGOH",  "MAGOHB", "NMD3",   "NUP37",
  "NUP43",  "NXT2",   "PHAX",   "RBM8A",  "TNPO1",
  "XPO1",   "XPO4"
)

message("NCT gene lists loaded:")
message("  NPC_genes:           ", length(NPC_genes))
message("  NTC_genes:           ", length(NTC_genes))
message("  subtype3_NCT_genes:  ", length(subtype3_NCT_genes))
