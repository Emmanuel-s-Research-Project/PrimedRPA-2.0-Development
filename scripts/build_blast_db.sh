#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

usage() {
  echo "Usage: $(basename "$0") -o <db_prefix> [-t <db_title>] <fasta1> [fasta2 ...]"
  echo "Example:"
  echo "  $(basename "$0") -o background_db -t background_db \\"
  echo "    GCF_000742135.1_ASM74213v1_genomic.fna \\"
  echo "    GCF_031316975.1_ASM3131697v1_genomic.fna \\"
  echo "    Pseudomonas_genomic"
}

DB_TITLE=""
DB_PREFIX=""
FASTA_INPUTS=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    -o|--out)
      DB_PREFIX="$2"
      shift 2
      ;;
    -t|--title)
      DB_TITLE="$2"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      FASTA_INPUTS+=("$1")
      shift
      ;;
  esac
done

if [[ -z "${DB_PREFIX}" || "${#FASTA_INPUTS[@]}" -lt 1 ]]; then
  usage
  exit 1
fi

if [[ "${DB_PREFIX}" != /* ]]; then
  DB_PREFIX="${PROJECT_ROOT}/${DB_PREFIX}"
fi

DB_DIR="$(dirname "${DB_PREFIX}")"
DB_NAME="$(basename "${DB_PREFIX}")"

if [[ "${DB_DIR}" == "${PROJECT_ROOT}" ]]; then
  DB_DIR="${PROJECT_ROOT}/${DB_NAME}"
  DB_PREFIX="${DB_DIR}/${DB_NAME}"
fi

mkdir -p "${DB_DIR}"

if [[ -z "${DB_TITLE}" ]]; then
  DB_TITLE="$(basename "${DB_PREFIX}")"
fi

DB_FASTA="${DB_PREFIX}.fna"

if ! command -v makeblastdb >/dev/null 2>&1; then
  echo "Error: makeblastdb not found in PATH."
  exit 1
fi

if ! command -v samtools >/dev/null 2>&1; then
  echo "Error: samtools not found in PATH."
  exit 1
fi

for f in "${FASTA_INPUTS[@]}"; do
  if [[ ! -f "${f}" ]]; then
    echo "Error: FASTA file not found: ${f}"
    exit 1
  fi
done

echo "Combining FASTA inputs into ${DB_FASTA}"
cat "${FASTA_INPUTS[@]}" > "${DB_FASTA}"

echo "Building BLAST nucleotide database from ${DB_FASTA}"
makeblastdb -in "${DB_FASTA}" -dbtype nucl -parse_seqids -out "${DB_PREFIX}" -title "${DB_TITLE}"

echo "Building FASTA index for samtools"
samtools faidx "${DB_FASTA}"

echo "Done. BLAST DB prefix: ${DB_PREFIX}"
echo "FASTA used for samtools/background: ${DB_FASTA}"
