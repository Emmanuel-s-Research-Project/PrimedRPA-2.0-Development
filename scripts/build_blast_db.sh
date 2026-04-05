#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DB_FASTA="${PROJECT_ROOT}/LentivirusDB.txt"
DB_PREFIX="${PROJECT_ROOT}/LentivirusDB"

if ! command -v makeblastdb >/dev/null 2>&1; then
  echo "Error: makeblastdb not found in PATH."
  exit 1
fi

if ! command -v samtools >/dev/null 2>&1; then
  echo "Error: samtools not found in PATH."
  exit 1
fi

echo "Building BLAST nucleotide database from ${DB_FASTA}"
makeblastdb -in "${DB_FASTA}" -dbtype nucl -parse_seqids -out "${DB_PREFIX}" -title LentivirusDB

echo "Building FASTA index for samtools"
samtools faidx "${DB_FASTA}"

echo "Done. BLAST DB prefix: ${DB_PREFIX}"
