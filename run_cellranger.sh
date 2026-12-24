#!/usr/bin/env bash
set -euo pipefail

# Cell Ranger multi wrapper for Control_SP and Control_TG (paired GEX + TCR, GRCm39).
# Usage: FASTQ_DIR=/path/to/fastq GEX_REF=/path/to/refdata-gex-GRCm39 VDJ_REF=/path/to/refdata-cellranger-vdj-GRCm39 bash run_cellranger_control.sh

FASTQ_DIR="${FASTQ_DIR:-/path/to/fastq}"
GEX_REF="${GEX_REF:-/path/to/refdata-gex-GRCm39}"
VDJ_REF="${VDJ_REF:-/path/to/refdata-cellranger-vdj-GRCm39}"
OUT_DIR="${OUT_DIR:-./cellranger_out}"
CORES="${CORES:-16}"
MEM="${MEM:-64}"
VDJ_FEATURE_TYPE="${VDJ_FEATURE_TYPE:-VDJ-T}"
CREATE_BAM="${CREATE_BAM:-true}"

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TMP_DIR}"' EXIT
mkdir -p "${OUT_DIR}/_provenance"

{
  date -Iseconds
  cellranger --version
  uname -srmo
  echo "ref=GRCm39"
} > "${OUT_DIR}/_provenance/run_metadata.txt"

run_sample() {
  local sample="$1" gex_id="$2" tcr_id="$3" cfg="${TMP_DIR}/config_${sample}.csv"
  cat <<EOF > "${cfg}"
[gene-expression]
reference,${GEX_REF}
create-bam,${CREATE_BAM}
[vdj]
reference,${VDJ_REF}
[libraries]
fastq_id,fastqs,feature_types
${gex_id},${FASTQ_DIR},Gene Expression
${tcr_id},${FASTQ_DIR},${VDJ_FEATURE_TYPE}
EOF
  cp "${cfg}" "${OUT_DIR}/_provenance/config_${sample}.csv"
  cellranger multi --id="${sample}" --csv="${cfg}" --output-dir="${OUT_DIR}/${sample}" --localcores="${CORES}" --localmem="${MEM}"
}

run_sample "Control_SP" "Control_SP_GEX" "Control_SP_TCR"
run_sample "Control_TG" "Control_TG_GEX" "Control_TG_TCR"
