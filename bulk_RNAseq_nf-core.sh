#!/usr/bin/env bash
# ==============================================================================
# Bulk RNA-seq Quantification (nf-core/rnaseq) and Downstream Analysis
# Usage: bash 01_run_nfcore_rnaseq.sh [samplesheet.csv] [outdir] [profile]
# ==============================================================================
set -euo pipefail

SAMPLESHEET="${1:-samplesheet.csv}"
OUTDIR="${2:-results/nfcore_rnaseq}"
PROFILE="${3:-docker}"

if [[ ! -f "${SAMPLESHEET}" ]]; then
  echo "Error: Samplesheet not found: ${SAMPLESHEET}" >&2
  exit 1
fi

# 1. Run nf-core/rnaseq pipeline (GRCm38, STAR-Salmon)
nextflow run nf-core/rnaseq \
  -r 3.28.0 \
  -profile "${PROFILE}" \
  --input "${SAMPLESHEET}" \
  --outdir "${OUTDIR}" \
  --genome GRCm38 \
  -resume

# 2. Run downstream differential expression (edgeR) and GSEA
COUNTS_TSV="${OUTDIR}/star_salmon/salmon.merged.gene_counts.tsv"
Rscript 02_edgeR_DEG_and_GSEA.R "${COUNTS_TSV}" "output"

# Optional: Remove Nextflow work directory after verifying outputs
# rm -rf work
