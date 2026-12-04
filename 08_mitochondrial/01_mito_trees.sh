#!/usr/bin/env bash
# IQ-TREE 2 on mitochondrial alignments, one independent run per file.
# Usage: 01_mito_trees.sh ALIGNMENT...
set -euo pipefail
mkdir -p iqtree_results
for f in "$@"; do
  iqtree2 -s "$f" -m MFP -T AUTO -B 1000 --alrt 1000 --prefix "iqtree_results/$(basename "${f%.*}")"
done
