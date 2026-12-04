#!/usr/bin/env python3
"""Delete alignments shorter than --min-length or with fewer than --min-seqs sequences.

WARNING: deletes files in place; run on a copy.
"""
import argparse
import os

from Bio import SeqIO


def remove_small_alignments(folder, min_length, min_seqs):
    for name in os.listdir(folder):
        if not name.endswith((".fasta", ".fa")):
            continue
        path = os.path.join(folder, name)
        records = list(SeqIO.parse(path, "fasta"))
        if not records:
            print(f"Removing {name}: no sequences")
            os.remove(path)
            continue
        length = len(records[0].seq)
        # Remove unless BOTH requirements are met
        if length < min_length or len(records) < min_seqs:
            print(f"Removing {name}: length={length}, sequences={len(records)}")
            os.remove(path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder")
    parser.add_argument("--min-length", type=int, default=250)
    parser.add_argument("--min-seqs", type=int, default=84)
    args = parser.parse_args()
    remove_small_alignments(args.folder, args.min_length, args.min_seqs)
