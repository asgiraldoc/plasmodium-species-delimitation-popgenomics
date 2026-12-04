#!/usr/bin/env python3
"""PCA of a nucleotide alignment (fractional IUPAC encoding), optionally with K-means.

--kmeans reduces to --components axes and picks k (2..--max-k) by silhouette score.
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler

# Order: A, C, G, T. Ambiguity codes are split among their bases; gaps are zero.
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "R": "AG", "Y": "CT",
         "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
         "H": "ACT", "V": "ACG"}


def encode(sequence, n_value):
    out = np.zeros((len(sequence), 4), dtype=np.float32)
    for i, base in enumerate(sequence.upper()):
        if base == "N":
            out[i] = n_value
        for b in IUPAC.get(base, ""):
            out[i, "ACGT".index(b)] = 1 / len(IUPAC[base])
    return out.ravel()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("alignment")
    ap.add_argument("prefix", help="output prefix")
    ap.add_argument("--focus", help="comma-separated ID substrings to keep")
    ap.add_argument("--kmeans", action="store_true")
    ap.add_argument("--components", type=int, default=10)
    ap.add_argument("--max-k", type=int, default=10)
    ap.add_argument("--n-value", type=float, default=0.25,
                    help="weight per base for N (0.25 or 0 were used)")
    args = ap.parse_args()
    focus = args.focus.split(",") if args.focus else None
    records = [r for r in SeqIO.parse(args.alignment, "fasta")
               if not focus or any(s in r.id for s in focus)]
    matrix = StandardScaler().fit_transform(
        np.array([encode(str(r.seq), args.n_value) for r in records]))
    n = min(args.components if args.kmeans else 2, len(records) - 1)
    coords = PCA(n_components=n, random_state=42).fit_transform(matrix)
    table = pd.DataFrame({"sample": [r.id for r in records],
                          "PC1": coords[:, 0], "PC2": coords[:, 1]})
    if args.kmeans:
        fits = {}
        for k in range(2, min(args.max_k, len(records) - 1) + 1):
            labels = KMeans(n_clusters=k, random_state=42, n_init=10).fit_predict(coords)
            fits[k] = (silhouette_score(coords, labels), labels)
        table["cluster"] = max(fits.values(), key=lambda f: f[0])[1]
    table.to_csv(f"{args.prefix}_components.csv", index=False)
    plt.scatter(table.PC1, table.PC2, c=table.get("cluster"))
    for row in table.itertuples():
        plt.annotate(row.sample, (row.PC1, row.PC2), fontsize=7)
    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.savefig(f"{args.prefix}.png", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
