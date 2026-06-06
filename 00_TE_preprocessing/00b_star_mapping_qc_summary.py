#!/usr/bin/env python3
"""
star_mapping_qc_summary.py
===========================
Author: Kai Wang

Purpose
-------
Parse STAR *Log.final.out files from all samples in a directory and
write a consolidated QC summary to an Excel workbook.

This is a quality-control step that documents alignment rates before
downstream TE quantification.  It corresponds to the QC described in
the Methods section:

    "Comprehensive RNA-seq quality control was performed in FastQC (v0.11.9),
    RSeQC (v5.01), and FastQ Screen (v0.15.2), summarized in MultiQC (v1.7).
    RNA-seq was performed again for mRNA samples with <10 million reads aligned
    to non-globin genes."

Usage
-----
    python star_mapping_qc_summary.py <log_directory> [output_tag]

    log_directory  – path to directory containing *Log.final.out files
    output_tag     – (optional) prefix for the output Excel file;
                     defaults to "Notag"

Output
------
    <log_directory>/<output_tag>.Star.summary.xlsx

Columns in output workbook
--------------------------
    Sample | Total reads | Avg read length | # Unique mapped | % Unique mapped
    # Multi-loci | % Multi-loci | # Too-many-loci | % Too-many-loci
    # Unmapped (mismatches) | % Unmapped (mismatches)
    # Unmapped (too short)  | % Unmapped (too short)
    # Unmapped (other)      | % Unmapped (other)

Software requirements
---------------------
    Python  >= 3.6
    openpyxl (pip install openpyxl)

"""

import os
import sys
import openpyxl


# ---------------------------------------------------------------------------
# Column headers (order matches the output workbook)
# ---------------------------------------------------------------------------
COLUMN_HEADERS = [
    "Sample",
    "Total reads for mapping",
    "Average read length",
    "# Uniquely mapped reads",
    "% Uniquely mapped reads",
    "# Reads mapped to multiple loci",
    "% Reads mapped to multiple loci",
    "# Reads mapped to too many loci",
    "% Reads mapped to too many loci",
    "# Unmapped: too many mismatches",
    "% Unmapped: too many mismatches",
    "# Unmapped: too short",
    "% Unmapped: too short",
    "# Unmapped: other",
    "% Unmapped: other",
]


def main() -> None:
    if len(sys.argv) >= 3:
        log_dir = sys.argv[1]
        tag     = sys.argv[2]
    elif len(sys.argv) == 2:
        log_dir = sys.argv[1]
        tag     = "Notag"
    else:
        print(__doc__)
        sys.exit(1)

    if not log_dir.endswith("/"):
        log_dir += "/"

    excel_path = log_dir + tag + ".Star.summary.xlsx"
    print(f"Parsing STAR logs in : {log_dir}")
    print(f"Summary will be saved: {excel_path}")

    summary = generate_star_mapping_summary(log_dir)
    if not summary:
        print("ERROR: no *Log.final.out files found in", log_dir)
        sys.exit(1)

    write_to_excel(summary, excel_path)
    print(f"Done. {len(summary)} samples processed.")


# ---------------------------------------------------------------------------
# Parse all Log.final.out files in a directory
# ---------------------------------------------------------------------------
def generate_star_mapping_summary(log_dir: str) -> dict:
    """Return {sample_id: {metric: value}} for every *Log.final.out file."""
    summary = {}
    for fname in os.listdir(log_dir):
        if not fname.endswith("Log.final.out"):
            continue
        # Expected filename pattern: <prefix>_<batch>_<sampleID>.Log.final.out
        # Adjust the index below if your naming convention differs.
        parts     = fname.split(".")[0].split("_")
        sample_id = parts[2] if len(parts) > 2 else parts[0]
        summary[sample_id] = parse_star_log(os.path.join(log_dir, fname))
    return summary


def parse_star_log(filepath: str) -> dict:
    """Extract key mapping statistics from a single STAR Log.final.out file."""
    metrics = {}
    parsers = {
        "Number of input reads":                       "total_reads",
        "Average input read length":                   "avg_read_length",
        "Uniquely mapped reads number":                "uniq_mapped_n",
        "Uniquely mapped reads %":                     "uniq_mapped_pct",
        "Number of reads mapped to multiple loci":     "multi_loci_n",
        "% of reads mapped to multiple loci":          "multi_loci_pct",
        "Number of reads mapped to too many loci":     "too_many_loci_n",
        "% of reads mapped to too many loci":          "too_many_loci_pct",
        "Number of reads unmapped: too many mismatches": "unmapped_mismatch_n",
        "% of reads unmapped: too many mismatches":    "unmapped_mismatch_pct",
        "Number of reads unmapped: too short":         "unmapped_short_n",
        "% of reads unmapped: too short":              "unmapped_short_pct",
        "Number of reads unmapped: other":             "unmapped_other_n",
        "% of reads unmapped: other":                  "unmapped_other_pct",
    }
    with open(filepath) as fh:
        for line in fh:
            line = line.strip()
            for pattern, key in parsers.items():
                if line.startswith(pattern):
                    metrics[key] = line.split("|")[1].strip()
                    break
    return metrics


# ---------------------------------------------------------------------------
# Write summary dictionary to Excel
# ---------------------------------------------------------------------------
def write_to_excel(summary: dict, excel_path: str,
                   sheet_name: str = "Summary") -> None:
    """Write the parsed summary to a single-sheet Excel workbook."""
    workbook = openpyxl.Workbook()
    sheet    = workbook.active
    sheet.title = sheet_name

    # Header row
    for col_idx, header in enumerate(COLUMN_HEADERS, start=1):
        sheet.cell(row=1, column=col_idx, value=header)

    # Data rows
    metric_keys = [
        "total_reads", "avg_read_length",
        "uniq_mapped_n",       "uniq_mapped_pct",
        "multi_loci_n",        "multi_loci_pct",
        "too_many_loci_n",     "too_many_loci_pct",
        "unmapped_mismatch_n", "unmapped_mismatch_pct",
        "unmapped_short_n",    "unmapped_short_pct",
        "unmapped_other_n",    "unmapped_other_pct",
    ]
    for row_idx, (sample_id, metrics) in enumerate(sorted(summary.items()),
                                                    start=2):
        sheet.cell(row=row_idx, column=1, value=sample_id)
        for col_idx, key in enumerate(metric_keys, start=2):
            sheet.cell(row=row_idx, column=col_idx,
                       value=metrics.get(key, ""))

    workbook.save(excel_path)


if __name__ == "__main__":
    main()
