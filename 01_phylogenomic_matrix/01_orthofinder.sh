#!/usr/bin/env bash
# Infer orthogroups from one proteome FASTA per sample.
# Usage: 01_orthofinder.sh PROTEOME_DIR OUTPUT_DIR [THREADS]
set -euo pipefail
orthofinder -f "$1" -o "$2" -t "${3:-24}" -a "${3:-24}"
