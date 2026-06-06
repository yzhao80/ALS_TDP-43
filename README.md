# ALS_TDP-43
**Reproducible analysis code**
### Zhao et al.
### Author: Yue Zhao, yuedz@umich.edu
### Author: Xiayan Li, tinaxli@umich.edu
### Author: Kai Wang, kwa2@iu.edu
---

## Overview

This repository contains scripts to produce the analyses and figures reported in the manuscript.  The study integrates bulk RNA-seq and
DNA methylation (DNAm) data from blood samples of ALS cases (n = 422 / 428) and controls (n = 272 / 288) to demonstrate that:

1. **NCT pathway dysfunction** (impaired nucleocytoplasmic transport) is detectable in blood and correlates with *TARDBP* activity score.
2. **Differential expressed transposable element (TE)** in ALS vs. control blood is enriched in TDP-43-binding TEs.
3. **DNA hypomethylation** at TE loci is overrepresented in ALS vs. controls.
4. **Three molecular ALS blood subtypes** (ALS-Blood-TE, ALS-Blood-Autophagy, ALS-Blood-Immune).

---

## Repository Structure

```
ALS_TDP43/
│
├── 00_TE_preprocessing/                      # Upstream STAR / featureCounts pipelines
│   ├── 00_te_alignment_quantification.py     # TE pipeline: STAR (hg38 + TE GTF) → featureCounts -M -O --fraction
│   └── 00c_gene_alignment_quantification.sh  # Gene pipeline: STAR (hg38 + Ensembl GTF) → featureCounts
│
├── 01_NCT_scores/
│   ├── 01_NCT_score_calculation.R        # Internal cohort NCT / TARDBP scores
│   └── 02_external_cohort_NCT_scores.R   # External cohorts GSE112676, GSE112680
│
├── 02_DETE_analysis/                    
│   └── 02_DETE_analysis.R               # DETEs; all Fig. 3 panels
│
├── 03_DMC_methylation/
│   ├── 03_DMC_TE_enrichment.R           # TE overlap, Fisher tests (Fig. 4a–e)
│   └── 04_LINE1_pyrosequencing.R        # iPSC validation (Fig. 4f)
│
├── 04_ALS_subtyping/
│   ├── 05_ALS_blood_subtype_clustering.R   # k-means clustering (Fig. 5a–c)
│   └── 06_subtype_DEG_pathway_analysis.R   # DEGs, pathways, PCA (Fig. 5d; Supp. S5h)
│
├── 05_PROGENy/
│   └── 07_PROGENy_subtype_signaling.R   # Signaling pathway activity (Fig. 5e)
│
├── 06_cortex_validation/
│   └── 08_cortex_validation_clustering.R  # GSE124439 cortex validation (Fig. 6)
│
├── utils/
│   └── matrix_pc_utils.R               # Shared: two-step matrix PC generation
│
├── data/
│   ├── sample_lists/
│   │   ├── TOT_samples.txt              # One sample path per line (rRNA-depleted)
│   │   └── POLY_samples.txt             # One sample path per line (polyA)
│   └── reference/
│       ├── nct_gene_lists.R             # NPC / NTC gene vectors
│       ├── NPC_NTC_genes.rds
│       ├── TARDBP_target_genes.rds      # 371 TDP-43 ChIP-seq target genes
│       ├── geneID_genename_biotypes.txt
│       ├── ALS_subtype_to_ID_GSE124439.xlsx
│       ├── Tam2019_TableS3B_TDP43_binding_TEs.xlsx
│       ├── iPSC_TDP43KD_DEGs.csv            # iPSC neuron TDP-43 KD DEGs
│       └── PostMortem_SpinalCord_DEGs.csv    # post-mortem spinal cord DEGs
└── README.md
```

---

## Figure → Script Cross-Reference

| Figure | Panel | Script |
|--------|-------|--------|
| Fig. 2a–b | NCT scores vs TARDBP; NTCplx − NPCplx difference | `01_NCT_score_calculation.R`, `02_external_cohort_NCT_scores.R` |
| Fig. 3a | Volcano plot (DETEs) | `02_DETE_analysis.R` |
| Fig. 3b | Heatmap: top 20 DETEs | `02_DETE_analysis.R` |
| Fig. 3c | Bar: DETE counts by TE class | `02_DETE_analysis.R` |
| Fig. 3d | Bar: DETE counts by TE family | `02_DETE_analysis.R` |
| Fig. 3e | Venn: DETEs vs TDP-43-binding TEs | `02_DETE_analysis.R` |
| Fig. 3f | Fisher test + pie: DETEs vs TDP-43 targets | `02_DETE_analysis.R` |
| Fig. 4a | Mosaic: hypo-DMC enrichment at TE | `03_DMC_TE_enrichment.R` |
| Fig. 4b | Bar: DMC counts by TE class | `03_DMC_TE_enrichment.R` |
| Fig. 4d | Bar: DMC counts by TE family | `03_DMC_TE_enrichment.R` |
| Fig. 4e | Donut: gene-body annotation per TE family | `03_DMC_TE_enrichment.R` |
| Fig. 4f | Boxplot: LINE-1 pyrosequencing (iPSC) | `04_LINE1_pyrosequencing.R` |
| Fig. 5a | Heatmap: ALS blood subtypes | `05_ALS_blood_subtype_clustering.R` |
| Fig. 5b | Violin: TARDBP by subtype | `05_ALS_blood_subtype_clustering.R` |
| Fig. 5c | TE enrichment in top 1,800 features | `05_ALS_blood_subtype_clustering.R` |
| Fig. 5d | Pathway enrichment bar plots | `06_subtype_DEG_pathway_coreGenes.R` |
| Fig. 5e | PROGENy signaling by subtype | `07_PROGENy_subtype_signaling.R` |
| Fig. 6a | Cortex heatmap (blood-derived genes) | `08_cortex_validation_clustering.R` |
| Fig. 6b | Concordance table (Cramér's V) | `08_cortex_validation_clustering.R` |
| Supp. Fig. S2 | NCT score calculation schematic | `01_NCT_score_calculation.R` |
| Supp. Fig. S3 | NPCplx / NTCplx scores, all cohorts | `01/02_NCT_score_*.R` |
| Supp. Fig. S4 | NCT correlations; LASSO AUC | `01/02_NCT_score_*.R` |
| Supp. Fig. S5a–g | Consensus CDF / tracking, k = 2–5 | `05_ALS_blood_subtype_clustering.R` |
| Supp. Fig. S5h | PCA by subtype | `06_subtype_DEG_pathway_coreGenes.R` |
| Supp. Fig. S9 | Cortex consensus CDF / tracking | `08_cortex_validation_clustering.R` |
| Table S1 | All DETEs | `02_DETE_analysis.R` |
| Table S2 | DMC-TE annotated table | `03_DMC_TE_enrichment.R` |
| Table S3 | Hypo/Hyper DMC by TE family | `03_DMC_TE_enrichment.R` |
| Table S4 | Pathway enrichment by subtype | `06_subtype_DEG_pathway_coreGenes.R` |

---

## Data Availability

All primary data are available from public repositories:

| Dataset | GEO Accession | Description |
|---------|--------------|-------------|
| Internal cohort RNA-seq | [dbGaP phs004288.v1.p1] and [EGAS50000001019] | ALS blood bulk RNA-seq (n = 388. Of the 694 study participants, 388 consented to share their individual-level data.) |
| Internal cohort DNAm | [dbGaP pending] | ALS blood EPIC methylation array (n = 716) |
| Grima et al. | [GSE234297](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234297) | ALS blood RNA-seq validation |
| van Rheenen / Swindell | [GSE112676](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112676) | ALS blood microarray |
| Swindell ALS-mimic | [GSE112680](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112680) | ALS vs ALS-mimic microarray |
| Tam et al. cortex | [GSE124439](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124439) | ALS motor/frontal cortex RNA-seq |
| iPSC-neuron TDP-43 KD | [GSE308462](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308462) | TDP-43 knockdown neurons |

---

## How to Run

### Prerequisites

**R packages** (R ≥ 4.3 recommended):

```r
# CRAN
install.packages(c(
  "dplyr", "tidyr", "tibble", "purrr", "ggplot2", "ggpubr", "ggrepel",
  "RColorBrewer", "readxl", "openxlsx", "scales", "forcats",
  "stringr", "car", "emmeans", "broom", "survival", "gridExtra"
))

# Bioconductor
if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install(c(
  "limma", "edgeR", "DESeq2", "GEOquery", "Biobase",
  "ConsensusClusterPlus", "ComplexHeatmap", "annotatr",
  "GenomicRanges", "clusterProfiler", "org.Hs.eg.db",
  "msigdbr", "progeny", "decoupleR", "OmnipathR",
  "minfi", "missMethyl",
  "TxDb.Hsapiens.UCSC.hg38.knownGene"
))
```

**Python packages** (Python ≥ 3.6; for preprocessing scripts only):

```bash
pip install openpyxl
```

**External bioinformatics tools** (HPC cluster; for `00_TE_preprocessing/` only):

```
STAR          >= 2.7.1a   (https://github.com/alexdobin/STAR)
featureCounts >= 2.0.3    (Subread package; https://subread.sourceforge.net)
bash          >= 4.0      (for 00c_gene_alignment_quantification.sh)
```

> **Two separate alignment pipelines** are used in this study — one for gene
> expression and one for TE expression — because they require different genome
> indices and featureCounts options (see table below and Methods).

| | Gene expression | TE expression |
|---|---|---|
| Script | `00c_gene_alignment_quantification.sh` | `00_te_alignment_quantification.py` |
| Genome index | hg38 + Ensembl GTF | hg38 + RepeatMasker TE GTF |
| featureCounts options | standard (`-s 2`) | `-M -O --fraction -s 2` |
| Downstream | `01_NCT_score_calculation.R` | `02_DETE_analysis.R` |

---

### Step-by-step execution

```bash
# ── 0a. Gene expression alignment (HPC) ───────────────────────────────────
#    Edit FASTQ_DIR, GENOME_INDEX_DIR, GTF_FILE in the CONFIG block first.
#    Uses Ensembl hg38 GTF; standard featureCounts (no multi-mapping flags).

bash 00_TE_preprocessing/00c_gene_alignment_quantification.sh

# ── 0b. TE expression alignment (HPC; run once per library type) ──────────
#    Edit LIBRARY_TYPE and all paths in the CONFIG block first.
#    Uses RepeatMasker TE GTF; featureCounts with -M -O --fraction.

LIBRARY_TYPE=TOT  python 00_TE_preprocessing/00_te_alignment_quantification.py
LIBRARY_TYPE=POLY python 00_TE_preprocessing/00_te_alignment_quantification.py

# ── 1. NCT scores ─────────────────────────────────────────────────────────
#    Depends on: output of step 0a (gene count matrix)
Rscript 01_NCT_scores/01_NCT_score_calculation.R
Rscript 01_NCT_scores/02_external_cohort_NCT_scores.R 

# ── 2. DETE analysis ──────────────────────────────────────────────────────
#    Depends on: output of step 0b (TE count matrices, TOT and POLY)
Rscript 02_DETE_analysis/02_DETE_analysis.R

# ── 3. DMC methylation ────────────────────────────────────────────────────
Rscript 03_DMC_methylation/03_DMC_TE_enrichment.R
Rscript 03_DMC_methylation/04_LINE1_pyrosequencing.R

# ── 4. ALS subtype clustering ─────────────────────────────────────────────
Rscript 04_ALS_subtyping/05_ALS_blood_subtype_clustering.R
Rscript 04_ALS_subtyping/06_subtype_DEG_pathway_coreGenes.R

# ── 5. PROGENy signaling ─────────────────────────────────────────────────
Rscript 05_PROGENy/07_PROGENy_subtype_signaling.R

# ── 6. Cortex validation ─────────────────────────────────────────────────
Rscript 06_cortex_validation/08_cortex_validation_clustering.R
```

---

## Contact

Yue Zhao · University of Michigan · yzhao80@umich.edu  

