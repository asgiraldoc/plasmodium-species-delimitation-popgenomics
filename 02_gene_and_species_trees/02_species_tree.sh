#!/usr/bin/env bash
# Summary species tree with weighted ASTRAL (ASTER).
# Usage (inside the gene-tree directory): 02_species_tree.sh [IMAP]
# IMAP (optional): sample-to-species table for a species-level tree.
set -euo pipefail
cat ./*.contree > all_gene_trees.tree
wastral -i all_gene_trees.tree -o species_tree_samples.tree
if [[ $# -ge 1 ]]; then
  wastral -i all_gene_trees.tree -o species_tree_mapped.tree -a "$1"
fi
