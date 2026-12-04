#!/usr/bin/env python3
"""Paired locus rarefaction: how many loci recover the full-data species tree?

For each (k, replicate) one random locus set is used by both arms:
  astral : weighted ASTRAL on the gene trees, with a sample-to-species map
  concat : IQ-TREE 2 on a locus-partitioned supermatrix, one sequence per species
           (the sample with fewest ambiguous characters over all loci)
Distances are unrooted RF on shared taxa, normalised by 2n-6. The reference tree is
itself estimated from all loci, so this measures convergence, not accuracy.
"""
import argparse
import csv
import hashlib
import os
import random
import subprocess

import dendropy
from Bio import SeqIO

K_GRID = [5, 10, 20, 30, 40, 50, 100]
REPLICATES = 10
MASTER_SEED = 20260729
ASTER_SEED = 233


def derived_seed(k, rep):
    key = f"{MASTER_SEED}|k={k}|rep={rep}".encode()
    return int(hashlib.sha256(key).hexdigest()[:8], 16) % (2**31 - 1)


def read_fasta(path):
    return {r.id: str(r.seq) for r in SeqIO.parse(path, "fasta")}


def representatives(seqs, loci, imap):
    ambiguous = {}
    for locus in loci:
        for name, seq in read_fasta(os.path.join(seqs, locus)).items():
            ambiguous[name] = ambiguous.get(name, 0) + sum(c in "-?NXnx" for c in seq)
    chosen = {}
    for species in sorted(set(imap.values())):
        samples = sorted(s for s in imap if imap[s] == species)
        chosen[min(samples, key=lambda s: (ambiguous.get(s, float("inf")), s))] = species
    return chosen


def rf(reference, estimate):
    taxa = dendropy.TaxonNamespace()
    trees = [dendropy.Tree.get(path=p, schema="newick", taxon_namespace=taxa,
                               preserve_underscores=True, rooting="force-unrooted")
             for p in (reference, estimate)]
    shared = set.intersection(*[{n.taxon.label for n in t.leaf_node_iter()} for t in trees])
    for tree in trees:
        tree.retain_taxa_with_labels(shared)
        tree.suppress_unifurcations()
        tree.encode_bipartitions()
    distance = dendropy.calculate.treecompare.symmetric_difference(*trees)
    return distance, distance / (2 * len(shared) - 6)


def concat(loci, args, reps, folder):
    blocks, matrix, pos = [], {s: [] for s in reps.values()}, 1
    for locus in loci:
        records = read_fasta(os.path.join(args.seqs, locus))
        length = len(next(iter(records.values())))
        present = {reps[n]: s for n, s in records.items() if n in reps}
        for species in matrix:
            matrix[species].append(present.get(species, "-" * length))
        blocks.append(f"  charset {locus.split('.')[0]} = {pos}-{pos + length - 1};")
        pos += length
    with open(f"{folder}/concat.fasta", "w") as out:
        out.writelines(f">{s}\n{''.join(v)}\n" for s, v in sorted(matrix.items()))
    with open(f"{folder}/partition.nex", "w") as out:
        out.write("#nexus\nbegin sets;\n" + "\n".join(blocks) + "\nend;\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("seqs", "trees", "imap", "reference", "outdir"):
        ap.add_argument(f"--{name}", required=True)
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()
    with open(args.imap) as handle:
        imap = dict(line.split()[:2] for line in handle if line.strip())
    all_loci = sorted(os.listdir(args.seqs))
    reps = representatives(args.seqs, all_loci, imap)
    os.makedirs(args.outdir, exist_ok=True)
    with open(f"{args.outdir}/replicates.csv", "w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["arm", "k", "replicate", "seed", "loci", "rf", "nrf"])
        for k in K_GRID:
            for rep in range(1, REPLICATES + 1):
                seed = derived_seed(k, rep)
                loci = sorted(random.Random(seed).sample(all_loci, k))
                folder = f"{args.outdir}/k{k}_rep{rep}"
                os.makedirs(folder, exist_ok=True)
                with open(f"{folder}/genetrees.nwk", "w") as trees:
                    for locus in loci:
                        with open(f"{args.trees}/{locus.split('.')[0]}.contree") as tree:
                            trees.write(tree.read().strip() + "\n")
                subprocess.run(["wastral", "-a", args.imap, "-t", str(args.threads),
                                "--seed", str(ASTER_SEED), "-o", f"{folder}/astral.nwk",
                                f"{folder}/genetrees.nwk"], check=True)
                concat(loci, args, reps, folder)
                subprocess.run(["iqtree2", "-s", f"{folder}/concat.fasta",
                                "-p", f"{folder}/partition.nex", "-m", "MFP+MERGE",
                                "-T", "AUTO", "--threads-max", str(args.threads),
                                "--prefix", f"{folder}/iqtree", "--seed", str(seed),
                                "-redo"], check=True)
                for arm, tree in (("astral", "astral.nwk"), ("concat", "iqtree.treefile")):
                    writer.writerow([arm, k, rep, seed, ";".join(loci),
                                     *rf(args.reference, f"{folder}/{tree}")])
                out.flush()


if __name__ == "__main__":
    main()
