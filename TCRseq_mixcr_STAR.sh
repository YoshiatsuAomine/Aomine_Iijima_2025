#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Sequencing Data Preprocessing Pipeline
# 1. TCR clonotype assembly: fastp -> MiXCR
# 2. Transcriptome alignment & quantification: Trimmomatic -> FastQC -> STAR -> RSEM
# ==============================================================================

THREADS=18

# ------------------------------------------------------------------------------
# Part 1: TCR Clonotype Assembly (fastp + MiXCR)
# ------------------------------------------------------------------------------
# Activate MiXCR license before running (set MIXCR_LICENSE in your environment)
# mixcr activate-license "${MIXCR_LICENSE}"

namelist=(
  "CD4_Br_S6" "CD4_SK_S8" "CD4_SP_S1" "CD4_Stem_S7" "CD4_TG_S10"
  "CD8_Br_S1" "CD8_SK_S4" "CD8_SP_S5" "CD8_Stem_S3" "CD8_TG_S2"
  "Na_SP_CD4_S32" "Na_SP_CD8_S33" "Na_TG_CD4_S30" "Na_TG_CD8_S31"
  "Tet_TG+Br_CD8_S1_L001" "CD4_Br_TG_S6_L001"
)

mkdir -p 02fastp/report 03mixcr_SMARTer

for ID in "${namelist[@]}"; do
  fastp \
    -i "01fastq/${ID}_R1_001.fastq.gz" \
    -I "01fastq/${ID}_R2_001.fastq.gz" \
    -o "02fastp/${ID}_1.fq.gz" \
    -O "02fastp/${ID}_2.fq.gz" \
    --detect_adapter_for_pe \
    --length_required 30 \
    -j "02fastp/report/${ID}.json" \
    -h "02fastp/report/${ID}.html"

  mixcr analyze takara-mouse-rna-tcr-smarter \
    "02fastp/${ID}_1.fq.gz" \
    "02fastp/${ID}_2.fq.gz" \
    "03mixcr_SMARTer/${ID}_output"
done

# ------------------------------------------------------------------------------
# Part 2: Reference Preparation (GRCm39, NCBI RefSeq GCF_000001635.27)
# ------------------------------------------------------------------------------
mkdir -p 00_ref/star_rsem

if [ -f "00_ref/GCF_000001635.27_GRCm39_genomic.fna.gz" ]; then
  gunzip -f 00_ref/GCF_000001635.27_GRCm39_genomic.fna.gz
fi
if [ -f "00_ref/GCF_000001635.27_GRCm39_genomic.gtf.gz" ]; then
  zcat 00_ref/GCF_000001635.27_GRCm39_genomic.gtf.gz | grep -v "_PAR_Y" > 00_ref/GCF_000001635.27_GRCm39_genomic.gtf
fi

STAR \
  --runMode genomeGenerate \
  --genomeDir 00_ref/star_rsem \
  --runThreadN "${THREADS}" \
  --sjdbOverhang 99 \
  --genomeFastaFiles 00_ref/GCF_000001635.27_GRCm39_genomic.fna \
  --sjdbGTFfile 00_ref/GCF_000001635.27_GRCm39_genomic.gtf

rsem-prepare-reference \
  --gtf 00_ref/GCF_000001635.27_GRCm39_genomic.gtf \
  -p "${THREADS}" \
  00_ref/GCF_000001635.27_GRCm39_genomic.fna \
  00_ref/star_rsem/mg

# ------------------------------------------------------------------------------
# Part 3: Trimming, QC, Mapping, and Expression Quantification (STAR + RSEM)
# ------------------------------------------------------------------------------
mkdir -p 02_trimmed 03_FastQC 04_mapping 05_rsem

for fq in 01_rawdata/*.fastq.gz; do
  ID=$(basename "${fq}")

  trimmomatic SE -threads "${THREADS}" -phred33 \
    -trimlog "02_trimmed/${ID}_log.txt" \
    -summary "02_trimmed/${ID}_sum.txt" \
    "${fq}" \
    "02_trimmed/trim_${ID}" \
    ILLUMINACLIP:Trimmomatic-0.39/adapters/TruSeq3-SE.fa:2:30:10 LEADING:20 TRAILING:20 SLIDINGWINDOW:4:15 MINLEN:50

  fastqc -t "${THREADS}" --nogroup -o 03_FastQC -f fastq "02_trimmed/trim_${ID}"

  mkdir -p "04_mapping/${ID}"
  STAR \
    --genomeDir 00_ref/star_rsem \
    --runThreadN "${THREADS}" \
    --outFileNamePrefix "04_mapping/${ID}/" \
    --quantMode TranscriptomeSAM \
    --outSAMtype BAM SortedByCoordinate \
    --readFilesIn "02_trimmed/trim_${ID}" \
    --readFilesCommand gunzip -c

  rsem-calculate-expression \
    --alignments \
    -p "${THREADS}" \
    --forward-prob=0 \
    --append-names \
    --estimate-rspd \
    "04_mapping/${ID}/Aligned.toTranscriptome.out.bam" \
    00_ref/star_rsem/mg \
    "05_rsem/${ID}"
done

rsem-generate-data-matrix 05_rsem/*.genes.results > 05_rsem/STAR_RSEM_genes_count_matrix.tsv
rsem-generate-data-matrix 05_rsem/*.isoforms.results > 05_rsem/STAR_RSEM_isoforms_count_matrix.tsv
