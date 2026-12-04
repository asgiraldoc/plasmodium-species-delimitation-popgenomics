#!/usr/bin/env bash
# Align every single-copy orthologue (protein) with MAFFT: X.fa -> X.fas
# Usage (inside Single_Copy_Orthologue_Sequences): 02_align_proteins.sh [JOBS]
set -euo pipefail
parallel -j "${1:-30}" 'mafft --reorder --auto --thread 1 {} > {}s' ::: *.fa
# Next step, per alignment (CDS_FASTA holds the coding sequences of all samples):
#   parallel -j 24 'python 03_back_translate.py {} CDS_FASTA > {}ta' ::: *.fas
