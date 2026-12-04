#!/usr/bin/env python3
"""Unrooted Robinson-Foulds and normalised RF of each gene tree against a species tree."""
import argparse
import csv

from ete3 import Tree


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("species_tree")
    ap.add_argument("gene_trees", help="one Newick per line")
    ap.add_argument("output_csv")
    args = ap.parse_args()
    reference = Tree(args.species_tree, format=1)
    with open(args.gene_trees) as trees, open(args.output_csv, "w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["gene_index", "rf", "max_rf", "nrf", "status"])
        for i, line in enumerate(trees, 1):
            if not line.strip():
                continue
            try:
                result = reference.robinson_foulds(Tree(line.strip(), format=1),
                                                   unrooted_trees=True)
                rf, max_rf = result[0], result[1]
                writer.writerow([i, rf, max_rf, round(rf / max_rf, 4) if max_rf else 0, "ok"])
            except Exception as error:
                writer.writerow([i, "NA", "NA", "NA", f"error: {error}"])


if __name__ == "__main__":
    main()
