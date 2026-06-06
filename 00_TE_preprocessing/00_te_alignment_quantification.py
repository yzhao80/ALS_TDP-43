#!/usr/bin/env python3
"""
te_alignment_quantification.py
===============================
Author: Kai Wang

Purpose
-------
Align blood RNA-seq reads to the hg38 genome (augmented with RepeatMasker-
derived TE annotations) using STAR, then quantify TE fragment counts with
featureCounts.  Handles two library preparation types separately:

    TOT  – rRNA-depleted (total RNA; ribosomal depletion)
    POLY – polyA-selected (mRNA selection)

The script is run once per library type (set LIBRARY_TYPE below).  Each run
produces per-sample BAM files (STAR) and per-sample count files (featureCounts)
that are merged in 02_DETE_analysis.R.

Pipeline steps
--------------
1. mapping_to_ref_with_star()   – paired-end STAR alignment to hg38 + TE GTF
2. feature_counts()             – featureCounts with multi-mapping options
3. generate_count_matrix()      – extract gene_id + count columns
4. aggregate_by_TE_gene()       – sum fractional counts per TE gene_id,
                                   collapse isoform-level fragments

Inputs
------
    SAMPLE_FILE   – one sample path per line; basename = sample ID
    GENOME_DIR    – STAR genome index (built with hg38.TE.gtf; see Methods)
    TE_GTF        – hg38 RepeatMasker TE GTF (gene_id = TE name__class/family)
    FASTQ_DIR     – directory containing paired FASTQ.gz files

Outputs
-------
    MAPPING_DIR/          – per-sample STAR BAM files
    FEATURE_COUNTS_DIR/   – per-sample raw featureCounts output
    FEATURE_COUNTS_DIR/   – *.final   (gene_id + count, 2-column)
                          – *.nonzero (aggregated per TE gene, non-zero only)

Software requirements (on PATH)
---------------------------------
    STAR           >= 2.7.1a
    featureCounts  >= 2.0.3  (Subread package)
    Python         >= 3.6

Methods reference
-----------------
    "For transposable element (TE) expression, trimmed reads were aligned to the
    human reference genome hg38 in STAR (v2.7.1a). A genome index was built
    using UCSC RepeatMasker-derived TE annotations supplied as a Gene Transfer
    Format (GTF) file … TE fragments were quantified with featureCounts (v2.0.3)
    against the TE GTF, using TE-appropriate options (-M -O --fraction) …"
    — Methods, DETE analysis section

Figures : Fig. 3a–d (used to generate DETE results fed into downstream R script)

⚠  Reproducibility flags
    • GENOME_DIR must be built with identical hg38.TE.gtf before running.
    • STAR --limitBAMsortRAM is set to 90 GB; adjust for your HPC.
    • featureCounts options (-M -O --fraction -s 2) are essential for TEs.
    • Run on an HPC cluster; not suitable for a laptop (≥ 8 cores, ≥ 32 GB RAM).
"""

import subprocess
import os
import sys
import argparse

# =============================================================================
# CONFIG – edit these paths before running
# =============================================================================
LIBRARY_TYPE = "TOT"        # "TOT" (rRNA-depleted) or "POLY" (polyA)

# Genome resources (shared for both library types)
GENOME_DIR = "/path/to/hg38_repeat_STAR_index"
TE_GTF     = "/path/to/hg38.TE.gtf"

# Input sample list (one sample path per line; basename = sample ID)
SAMPLE_FILE = f"data/sample_lists/{LIBRARY_TYPE}_samples.txt"

# Output directories (created automatically)
BASE_DIR           = f"data/TE_counts/{LIBRARY_TYPE}"
MAPPING_DIR        = f"{BASE_DIR}/mapping/"
FEATURE_COUNTS_DIR = f"{BASE_DIR}/featureCounts/"

# STAR parameters
STAR_THREADS      = 8
STAR_RAM_LIMIT    = 90_000_000_000   # 90 GB; adjust to your system

# featureCounts parameters
FC_THREADS = 6
FC_STRAND  = 2   # 2 = reverse strand (standard for NEBNext libraries)
# =============================================================================


def main():
    os.makedirs(MAPPING_DIR,        exist_ok=True)
    os.makedirs(FEATURE_COUNTS_DIR, exist_ok=True)

    print(f"Library type : {LIBRARY_TYPE}")
    print(f"Sample file  : {SAMPLE_FILE}")
    print(f"Mapping dir  : {MAPPING_DIR}")
    print(f"FC dir       : {FEATURE_COUNTS_DIR}")

    mapping_to_ref_with_star(SAMPLE_FILE)
    feature_counts()
    generate_count_matrix()
    aggregate_by_TE_gene()

    print("\nDone.")


# =============================================================================
# Step 1 – STAR alignment
# =============================================================================
def mapping_to_ref_with_star(sample_file: str) -> None:
    """Align paired-end FASTQ files to hg38 + TE index using STAR."""
    samples = get_sample_paths(sample_file)
    for sample_id, fastq_paths in samples.items():
        r1 = next((p for p in fastq_paths if "_R1_" in p), None)
        r2 = next((p for p in fastq_paths if "_R2_" in p), None)
        if r1 is None or r2 is None:
            print(f"  WARNING: could not find R1/R2 for {sample_id}; skipping.")
            continue

        prefix = os.path.join(MAPPING_DIR, f"STAR_sortedByCoord_{sample_id}.")
        cmd = (
            f"STAR"
            f" --runThreadN {STAR_THREADS}"
            f" --limitBAMsortRAM {STAR_RAM_LIMIT}"
            f" --genomeDir {GENOME_DIR}"
            f" --sjdbGTFfile {TE_GTF}"
            f" --readFilesIn {r1} {r2}"
            f" --readFilesCommand zcat"
            f" --outSAMtype BAM SortedByCoordinate"
            f" --outFileNamePrefix {prefix}"
        )
        print(f"  Aligning {sample_id} …")
        subprocess.run(cmd, shell=True, check=True)


# =============================================================================
# Step 2 – featureCounts quantification
# =============================================================================
def feature_counts() -> None:
    """Quantify TE fragment counts from STAR BAM files using featureCounts.

    Key options:
        --fraction  apportion multi-mapped reads fractionally
        -O          count reads overlapping multiple features
        -M          include multi-mapping reads
        -s 2        reverse-strand library (NEBNext)
        -t exon     use exon features (each TE fragment = one exon in GTF)
        -p          paired-end mode
    """
    for bam in sorted(os.listdir(MAPPING_DIR)):
        if not bam.endswith(".bam"):
            continue
        sample_id  = bam.split(".")[0].replace("STAR_sortedByCoord_", "")
        out_prefix = os.path.join(FEATURE_COUNTS_DIR, sample_id)
        # Skip if already done
        if os.path.exists(out_prefix):
            print(f"  featureCounts: {sample_id} already exists, skipping.")
            continue

        cmd = (
            f"featureCounts"
            f" --fraction -O -M"
            f" -a {TE_GTF}"
            f" -o {out_prefix}"
            f" -p -s {FC_STRAND}"
            f" -t exon"
            f" -T {FC_THREADS}"
            f" {os.path.join(MAPPING_DIR, bam)}"
        )
        print(f"  featureCounts: {sample_id} …")
        subprocess.run(cmd, shell=True, check=True)


# =============================================================================
# Step 3 – Extract two-column count tables
# =============================================================================
def generate_count_matrix() -> None:
    """Extract gene_id (col 1) and count (col 7) from featureCounts output.

    featureCounts output format:
        Lines 1–2  : comment / header  → skip with tail -n+3
        Column 1   : gene_id (TE name)
        Column 7   : count for this sample
    """
    for fname in os.listdir(FEATURE_COUNTS_DIR):
        fpath = os.path.join(FEATURE_COUNTS_DIR, fname)
        # Skip summary files, already-processed files, and directories
        if fname.endswith((".summary", ".final", ".nonzero")) or os.path.isdir(fpath):
            continue
        out_path = fpath + ".final"
        cmd = f"tail -n+3 {fpath} | cut -f1,7 > {out_path}"
        subprocess.run(cmd, shell=True, check=True)


# =============================================================================
# Step 4 – Aggregate fractional counts per TE gene_id
# =============================================================================
def aggregate_by_TE_gene() -> None:
    """Sum fractional counts across all isoform-level features per TE gene_id.

    featureCounts assigns counts at the exon (fragment) level; each TE element
    may have multiple fragments annotated under the same gene_id prefix.  This
    step sums those fragments so each gene_id has a single count value, then
    writes a non-zero-only file for compactness.

    Input  : *.final   (two-column: gene_id<TAB>fractional_count)
    Output : *.nonzero (same format, gene_id aggregated, zero counts dropped)
    """
    for fname in os.listdir(FEATURE_COUNTS_DIR):
        if not fname.endswith(".final"):
            continue
        in_path  = os.path.join(FEATURE_COUNTS_DIR, fname)
        out_path = in_path + ".nonzero"

        gene_counts: dict[str, float] = {}
        with open(in_path) as fh:
            for line in fh:
                parts = line.strip().split("\t")
                if len(parts) < 2:
                    continue
                gene_id = parts[0].split(".")[0]          # strip isoform suffix
                try:
                    count = float(parts[1])
                except ValueError:
                    continue
                gene_counts[gene_id] = gene_counts.get(gene_id, 0.0) + count

        with open(out_path, "w") as out_fh:
            for gene_id, total in gene_counts.items():
                if total > 0:
                    out_fh.write(f"{gene_id}\t{round(total, 2)}\n")

        print(f"  Aggregated: {fname} → {os.path.basename(out_path)}")


# =============================================================================
# Helper – parse sample file into {sample_id: [fastq_paths]}
# =============================================================================
def get_sample_paths(sample_file: str) -> dict:
    """Read a sample list file and return a dict of sample_id → [fastq paths].

    Expected format: one FASTQ path per line (or one sample directory per line).
    Paired R1/R2 files are matched by '_R1_' / '_R2_' in the filename.
    """
    samples: dict[str, list] = {}
    with open(sample_file) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parent  = os.path.dirname(line) + "/"
            sample_id = os.path.basename(line)
            if not os.path.isdir(parent):
                print(f"  WARNING: directory not found: {parent}")
                continue
            for fname in os.listdir(parent):
                if fname.startswith(sample_id + "_"):
                    samples.setdefault(sample_id, []).append(parent + fname)
    return samples


if __name__ == "__main__":
    main()
