#!/usr/bin/env bash
# =============================================================================
# 00c_gene_alignment_quantification.sh
# =============================================================================
# Author : Kai Wang
# Purpose : Align blood RNA-seq reads to the human reference genome (hg38)
#           using STAR and quantify gene-level read counts with featureCounts
#           for the GENE EXPRESSION analysis.
#
#           NOTE: This script is for gene expression quantification only.
#           For transposable element (TE) expression, use the companion script
#           00_te_alignment_quantification.py, which uses a RepeatMasker-
#           derived TE GTF and TE-specific featureCounts options (-M -O
#           --fraction).
#
# Pipeline steps
# --------------
# 1. STAR alignment (paired-end, hg38 + Ensembl GTF)
#    – Iterates over all trimmed FASTQ pairs in FASTQ_DIR
#    – Outputs coordinate-sorted BAM files
# 2. featureCounts quantification
#    – Counts reads per gene_id (Ensembl) from each BAM
#    – Uses -s 2 (reverse strand; NEBNext library protocol)
# 3. Count matrix extraction
#    – Strips featureCounts header lines and retains gene_id + count columns
#
# Inputs  (edit CONFIG section below)
# ------------------------------------
#   FASTQ_DIR          – directory of trimmed paired-end FASTQ.gz files
#                        Expected filename pattern: <sampleID>_R1_trimmed.fastq.gz
#                                                   <sampleID>_R2_trimmed.fastq.gz
#   GENOME_INDEX_DIR   – STAR genome index directory (built from hg38 +
#                        Homo_sapiens.GRCh38.105.gtf; see Methods)
#   GTF_FILE           – Ensembl GTF annotation file used for both STAR
#                        sjdbGTF and featureCounts
#
# Outputs
# -------
#   ALIGNMENT_DIR/     – per-sample STAR BAMs
#                        (<sampleID>_mapping.bamAligned.sortedByCoord.out.bam)
#   COUNTS_DIR/        – per-sample featureCounts output (<sampleID>.counts)
#   COUNTS_DIR/        – *.counts.final  (gene_id + count, 2-column)
#
# Usage
# -----
#   bash 00c_gene_alignment_quantification.sh
#   (or submit as a job array on your HPC scheduler)
#
# Software requirements (must be on PATH)
# ----------------------------------------
#   STAR           >= 2.7.1a
#   featureCounts  >= 2.0.3  (Subread package)
#   bash           >= 4.0
#
# Methods reference
# -----------------
#   "For gene expression, trimmed reads were aligned to the human reference
#    genome hg38 (in STAR v2.7.1a) and quantified in featureCounts (v2.0.3;
#    using -s 2 for reverse strand reads)."
#   — Methods, RNA-seq data processing section
#
# ⚠  Reproducibility flags
#   • GENOME_INDEX_DIR must be pre-built with the same GTF_FILE (see
#     the commented genomeGenerate command at the bottom of this script).
#   • -s 2 (reverse strand) is specific to the NEBNext library protocol used
#     in this study. Do NOT change without updating the Methods section.
#   • STAR_THREADS and FC_THREADS should be set to match your HPC allocation.
#   • Raw FASTQ files are not deposited here; paths must be adapted locally.
# =============================================================================

set -euo pipefail   # exit on error, unset variable, or pipe failure

# =============================================================================
# CONFIG – edit all paths before running
# =============================================================================
FASTQ_DIR="/path/to/trimmed_reads"

GENOME_INDEX_DIR="/path/to/hg38_ensembl_STAR_index"
GTF_FILE="/path/to/Homo_sapiens.GRCh38.105.gtf"

ALIGNMENT_DIR="data/gene_counts/alignment"
COUNTS_DIR="data/gene_counts/featureCounts"

STAR_THREADS=8
FC_THREADS=6
FC_STRAND=2     # 2 = reverse strand (NEBNext; do not change without updating Methods)
# =============================================================================

mkdir -p "${ALIGNMENT_DIR}" "${COUNTS_DIR}"

# =============================================================================
# Step 1: STAR alignment (paired-end)
# =============================================================================
# Enumerate unique sample IDs by taking the R1 filenames, splitting on "_R1_",
# and de-duplicating.
echo "=== Step 1: STAR alignment ==="

for R1 in "${FASTQ_DIR}"/*_R1_trimmed.fastq.gz; do
    # Derive the matching R2 and a clean sample prefix
    R2="${R1/_R1_trimmed.fastq.gz/_R2_trimmed.fastq.gz}"
    SAMPLE_ID=$(basename "${R1}" | cut -d '_' -f1)
    BAM_PREFIX="${ALIGNMENT_DIR}/${SAMPLE_ID}_mapping.bam"

    # Skip if BAM already exists (allows safe re-run after partial failure)
    if [[ -f "${BAM_PREFIX}Aligned.sortedByCoord.out.bam" ]]; then
        echo "  Skipping ${SAMPLE_ID} (BAM already exists)"
        continue
    fi

    if [[ ! -f "${R2}" ]]; then
        echo "  WARNING: R2 not found for ${SAMPLE_ID}; skipping." >&2
        continue
    fi

    echo "  Aligning: ${SAMPLE_ID}"
    STAR \
        --runThreadN    "${STAR_THREADS}" \
        --genomeDir     "${GENOME_INDEX_DIR}" \
        --sjdbGTFfile   "${GTF_FILE}" \
        --readFilesIn   "${R1}" "${R2}" \
        --readFilesCommand zcat \
        --outSAMtype    BAM SortedByCoordinate \
        --outFileNamePrefix "${BAM_PREFIX}"
done

echo "  STAR alignment complete."

# =============================================================================
# Step 2: featureCounts quantification
# =============================================================================
# Key options:
#   -p          paired-end mode
#   -s 2        reverse-strand library (NEBNext)
#   -t exon     count exon features
#   -T          number of threads
# NOTE: -M, -O, and --fraction are intentionally OMITTED here (gene expression).
#       Those options are used only for the TE expression pipeline.
echo ""
echo "=== Step 2: featureCounts ==="

for BAM in "${ALIGNMENT_DIR}"/*.bam; do
    [[ -f "${BAM}" ]] || continue

    SAMPLE_ID=$(basename "${BAM}" | sed 's/_mapping\.bam.*//')
    OUT="${COUNTS_DIR}/${SAMPLE_ID}.counts"

    if [[ -f "${OUT}" ]]; then
        echo "  Skipping ${SAMPLE_ID} (counts file already exists)"
        continue
    fi

    echo "  Counting: ${SAMPLE_ID}"
    featureCounts \
        -a "${GTF_FILE}" \
        -o "${OUT}" \
        -p \
        -s "${FC_STRAND}" \
        -t exon \
        -T "${FC_THREADS}" \
        "${BAM}"
done

echo "  featureCounts complete."

# =============================================================================
# Step 3: Extract two-column count tables (gene_id + count)
# =============================================================================
# featureCounts output format:
#   Line 1 : comment (# command used)
#   Line 2 : column header
#   Line 3+: gene_id (col 1) … count (col 7)
echo ""
echo "=== Step 3: Extract count columns ==="

for COUNTS_FILE in "${COUNTS_DIR}"/*.counts; do
    [[ -f "${COUNTS_FILE}" ]] || continue
    # Skip files that are already processed
    [[ "${COUNTS_FILE}" == *.final ]] && continue

    OUT_FINAL="${COUNTS_FILE}.final"

    if [[ -f "${OUT_FINAL}" ]]; then
        echo "  Skipping $(basename "${COUNTS_FILE}") (already extracted)"
        continue
    fi

    tail -n +3 "${COUNTS_FILE}" | cut -f1,7 > "${OUT_FINAL}"
    echo "  Extracted: $(basename "${OUT_FINAL}")"
done

echo ""
echo "Done. Gene counts written to: ${COUNTS_DIR}/"
echo "Downstream: load *.counts.final files into R (01_NCT_score_calculation.R)"

# =============================================================================
# Reference: STAR genome index generation command
# =============================================================================
# Run this ONCE before alignment if the index does not already exist.
# Requires ~30 GB RAM and ~2 hours on a modern server.
#
# STAR \
#   --runThreadN 6 \
#   --runMode genomeGenerate \
#   --genomeDir "${GENOME_INDEX_DIR}" \
#   --genomeFastaFiles /path/to/Homo_sapiens.GRCh38.dna.primary_assembly.fa \
#   --sjdbGTFfile "${GTF_FILE}"
